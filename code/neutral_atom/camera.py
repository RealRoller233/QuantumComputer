"""Pixel-resolved fluorescence. The classifier receives only digitized frames."""
import math

import numpy as np
from scipy.special import j0, j1, gammainc

from .io import write
from .layers.l2_preparation.levels import D2, saturation_intensity, recoil_temperature

SHAPE = (24,32)
BASIS = ("00","01","10","11")


def fit_threshold(amplitudes, manual):
    """Each frame is correct for a single interval (max dark, min bright]."""
    truth = np.array([[int(bit) for bit in state] for state in BASIS], bool)[:,None,:]
    low = np.where(truth, -np.inf, amplitudes).max(axis=-1).ravel()
    high = np.where(truth, amplitudes, np.inf).min(axis=-1).ravel()
    valid = high > low
    # Only a crossing of a dark amplitude can increase the number correct.
    grid = np.unique(np.r_[manual, .1, (np.floor(low[np.isfinite(low)]*10)+1)/10])
    grid = grid[grid > 0]
    scores = (np.searchsorted(np.sort(low[valid]), grid) -
              np.searchsorted(np.sort(high[valid]), grid))
    best = grid[scores == scores.max()]
    return float(best[np.argmin(abs(best-manual))])


def psf(center, pitch, na, defocus, wavelength=D2.wavelength_m):
    """Pixel-integrated circular pupil. Unit flux on the infinite image plane."""
    scale = 2*np.pi*na/wavelength
    n = max(4, math.ceil(pitch*scale*2))
    if n > 12 or abs(defocus)*na**2/wavelength > 15:
        raise ValueError("camera sampling outside validated quadrature range")
    y,x = [((np.arange(size*n)+.5)/n-size/2)*pitch for size in SHAPE]
    u = scale*np.hypot(x[None,:]-center[0], y[:,None]-center[1])
    if defocus == 0:
        amp = np.divide(2*j1(u),u,out=np.ones_like(u),where=u!=0)
    else:
        # Fresnel defocus phase at normalized pupil radius r. Integrate in r².
        nodes,weights = np.polynomial.legendre.leggauss(96)
        r2 = (nodes+1)/2
        phase = np.exp(1j*np.pi*defocus*na**2/wavelength*r2)
        grid = np.linspace(0,u.max(),4096)
        radial = j0(np.outer(grid,np.sqrt(r2))) @ (weights*phase/2)
        amp = np.interp(u,grid,radial)
    sub = abs(amp)**2 * (pitch*scale/n)**2/(4*np.pi)
    return sub.reshape(SHAPE[0],n,SHAPE[1],n).sum(axis=(1,3))


class Camera:
    def __init__(self, config, geometry, fields, ids, seed, depths, temperature):
        self.cfg = cfg = config
        exposure = cfg["exposure_us"]*1e-6
        parts = {p["label"]:p for p in geometry["components"]}
        lens = parts["Imaging objective"]
        origin = np.array(lens["xyz_m"])
        sensor = np.asarray(parts["CMOS camera"]["xyz_m"])
        if sensor[2] <= origin[2] or np.linalg.norm(sensor[:2]-origin[:2])>1e-9:
            raise ValueError("camera requires coaxial +z collection")
        # Longitudinal magnification M² in air about the nominal sensor plane.
        focus = cfg["defocus_um"]*1e-6 + (sensor[2]-.074)/cfg["magnification"]**2
        pitch = cfg["pixel_um"]*1e-6/cfg["magnification"]
        self.background = exposure*(cfg["background_photons_px_s"]*cfg["qe"]+cfg["dark_e_px_s"])
        self.frames, self.attempts = [], []
        self.seed = seed
        self.shapes, self.signal, self.retention = [], [], []
        sites = {}
        for atom in ids:
            field = fields["gate_site_fields"][atom]
            point = np.array([field[f"{a}_m"] for a in "xyz"])
            dz = origin[2]-point[2]
            xy = point[:2]-origin[:2]
            if dz <= 0 or np.any(abs(xy) >= np.array(SHAPE[::-1])*pitch/2):
                raise ValueError("atom outside camera ROI or behind objective")
            na = lens["clear_radius_m"]/math.hypot(dz,lens["clear_radius_m"])
            collection = (1-math.sqrt(1-na**2))/2
            s = field["local_imaging"]/saturation_intensity(D2)
            rate = D2.linewidth_rad_s/2*s/(1+s+(2*cfg["detuning_mhz"]/D2.linewidth_MHz)**2)
            signal = rate*exposure*collection*cfg["transmission"]*cfg["qe"]
            image = psf(xy,pitch,na,focus-point[2])
            # Energy-budget estimate for a rethermalized 3D harmonic well. No cooling.
            heat_k = 2*recoil_temperature(D2)*rate*exposure
            initial = gammainc(3,depths[atom]/temperature)
            p_keep = gammainc(3,depths[atom]/(temperature+heat_k/3))/initial
            self.retention.append([1.,float(p_keep)])
            self.shapes.append(image)
            self.signal.append(signal)
            sites[atom] = dict(recoil_energy_uk=heat_k*1e6, bright_recoil_retention=float(p_keep),
                               na=na, airy_radius_um=.61*D2.wavelength_m/na*1e6,
                               xy_px=(xy/pitch+(np.array(SHAPE[::-1])-1)/2).tolist(),
                               scattered_photons=rate*exposure, bright_signal_e=signal,
                               fraction_in_roi=float(image.sum()), rate_s=rate)
        self.shapes = np.asarray(self.shapes)
        templates = self.shapes.reshape(2,-1).T
        if np.linalg.cond(templates)>1e4:
            raise ValueError("camera cannot resolve degenerate site templates")
        self.fit = np.linalg.pinv(templates)
        manual = cfg["threshold_e"]
        self.threshold = manual
        auto = cfg.get("auto_threshold", False)
        if auto:
            training = np.random.default_rng([seed,733])
            self.training = np.stack([self.amplitudes(self.expose(s,training,1024)) for s in BASIS])
            self.threshold = fit_threshold(self.training, manual)
        self.report = dict(effective_defocus_um=focus*1e6, sites=sites, exposure_s=exposure, object_pitch_um=pitch*1e6,
                           threshold_e=self.threshold, manual_threshold_e=manual,
                           threshold_mode="auto" if auto else "manual", training_per_state=1024 if auto else 0, background_e_px=self.background,
                           basis=BASIS, atom_ids=ids, validation="physical_validation_pending")
        # Balanced calibration independent of the Bell circuit and of the run RNG.
        calibration = np.random.default_rng([seed,732])
        self.validation, self.examples = [], []
        for state in BASIS:
            raw = self.expose(state,calibration,512)
            self.examples.append(raw[0])
            self.validation.append(self.amplitudes(raw))
        self.validation = np.stack(self.validation)

        def confusion(threshold):
            predicted = (self.validation >= threshold) @ [2,1]
            return np.array([np.bincount(row,minlength=4) for row in predicted])

        counts = confusion(self.threshold)
        baseline = confusion(manual)
        self.report.update(manual_counts=baseline.tolist(),
                           manual_pair_accuracy=float(np.trace(baseline)/baseline.sum()))
        retention = np.array(self.retention)*np.exp(-exposure/cfg["survival_lifetime_s"])
        pair_keep = np.outer(retention[0],retention[1]).ravel()
        self.report.update(pair_retention_by_state=pair_keep.tolist(),
                           balanced_retained_correct=float(pair_keep @ counts.diagonal()/counts.sum()),
                           calibration_unresolved_states=[BASIS[i] for i,row in enumerate(counts)
                                                          if row[i] <= np.max(np.delete(row,i))],
                           calibration_counts=counts.tolist(), calibration_per_state=512,
                           balanced_pair_accuracy=float(np.trace(counts)/counts.sum()))

    def expose(self, state, rng, n):
        cfg = self.cfg
        levels = np.array([int(v) for v in state])*self.signal
        mean = self.background + (self.shapes*levels[:,None,None]).sum(axis=0)
        electrons = rng.poisson(mean,(n,*SHAPE)).clip(max=cfg["full_well_e"])
        noisy = electrons + rng.normal(0,cfg["read_noise_e"],electrons.shape)
        return np.rint(noisy*cfg["adu_per_e"]+cfg["bias_adu"]).clip(0,65535).astype(np.uint16)

    def amplitudes(self, raw):
        cfg = self.cfg
        e = (raw.astype(float)-cfg["bias_adu"])/cfg["adu_per_e"] - self.background
        return e.reshape(-1,np.prod(SHAPE)) @ self.fit.T

    def classify(self, raw):
        return (self.amplitudes(raw) >= self.threshold).astype(int)

    def observe(self, attempt, state):
        raw = self.expose(state,np.random.default_rng([self.seed,731,attempt]),1)
        self.frames.append(raw[0])
        self.attempts.append(attempt)
        return "".join(map(str,self.classify(raw)[0]))

    def save(self, out):
        frames = np.asarray(self.frames,dtype=np.uint16).reshape(-1,*SHAPE)
        np.savez_compressed(out/"camera.npz", raw_adu=frames,
                            attempt=np.asarray(self.attempts,dtype=int), psf=self.shapes,
                            examples_adu=self.examples, decoder=self.fit,
                            validation_e=self.validation, training_e=getattr(self,"training",np.empty((4,0,2))))
        self.report["frame_count"] = len(frames)
        write(out/"camera.json",self.report)
