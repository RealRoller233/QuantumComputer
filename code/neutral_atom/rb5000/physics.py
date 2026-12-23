"""Mixed rate / Monte Carlo model. SI except where names specify units."""
import math
import numpy as np
from scipy.special import gammainc, ndtr


def budget(c):
    n, m = c["sites_side"], c["main_side"]
    if not (7 <= m <= n <= 250 and (n-m)%2 == 0):
        raise ValueError("Use concentric arrays of matching parity")
    span = n*c["pitch_um"]  # includes a half-pitch lane at each edge
    watts = (n*n+1)*c["power_mw"]/1000/c["throughput"]
    if min(c["scan_um"], c["fov_um"]) < span or watts > c["source_W"]:
        raise ValueError("insufficient scan, field or source power")
    if c["pitch_um"]/2 < c["min_clearance_um"]:
        raise ValueError("lane too narrow")
    return dict(traps=n*n, target=m*m, required_W=watts, field_um=span)


def prepare(c, rng):
    """Sample counts without reloading. Each exposed trap receives 0..N atoms."""
    log_sd = math.sqrt(math.log1p(c["flux_cv"]**2))
    flux = c["flux_s"]*rng.lognormal(-log_sd**2/2, log_sd)
    incoming = rng.poisson(flux*c["load_s"])
    # Rayleigh speed cutoff, then ballistic transmission through a circular stop.
    cap = -math.expm1(-0.5*(c["capture_2d_ms"]/c["source_sigma_ms"])**2)
    width = c["beam_sigma_ms"]*c["flight_ms"]
    trans = -math.expm1(-0.5*(c["aperture_mm"]/width)**2)
    beam = rng.binomial(incoming, cap*trans)
    mu, sd = c["longitudinal_ms"], c["spread_ms"]
    slow = (ndtr((c["capture_3d_ms"]-mu)/sd)-ndtr(-mu/sd))/ndtr(mu/sd)
    x = c["load_s"]/c["mot_lifetime_s"]
    mot = rng.binomial(beam, slow*(-math.expm1(-x)/x if x else 1))
    cold = rng.binomial(mot, c["pgc_survival"])
    t = c["pgc_floor_uK"] + (c["mot_uK"]-c["pgc_floor_uK"])*math.exp(
        -c["pgc_time_ms"]/c["pgc_tau_ms"])
    # Projected Gaussian cloud, 3D Maxwell energy CDF, extra category = uncaptured.
    n, sigma = c["sites_side"], c["mot_sigma_um"]
    axis = (np.arange(n)-(n-1)/2)*c["pitch_um"]/sigma
    w = np.exp(-axis**2/2)
    p = np.outer(w,w).ravel()*c["capture_area_um2"]*gammainc(1.5,c["depth_uK"]/t)
    p /= 2*math.pi*sigma**2
    if p.sum() > 1:
        raise ValueError("capture probabilities exceed cloud")
    load = rng.multinomial(cold, np.r_[p,1-p.sum()])[:-1].astype(np.int32)
    odd = load%2 == 1
    single = odd & (rng.random(n*n) < c["single_survival"])
    stages = [
        dict(count=incoming, flux_s=flux, transverse_sigma_ms=c["source_sigma_ms"]),
        dict(count=beam, beam_sigma_mm=width, transverse_sigma_ms=c["beam_sigma_ms"]),
        dict(count=mot, sigma_um=sigma, temperature_uK=c["mot_uK"]),
        dict(count=cold, temperature_uK=t),
        dict(count=int(load.sum()), empty=int(np.sum(load==0)), one=int(np.sum(load==1)),
             multi=int(np.sum(load>1))),
        dict(count=int(single.sum()), pair_loss=int(load.sum()-odd.sum()),
             residual_loss=int(odd.sum()-single.sum()))]
    return stages, load, single


def path(source, target, n):
    """Row,col waypoints. Each serial move uses the half-pitch corridors."""
    a = np.stack(np.divmod(source,n), axis=-1).astype(float)
    b = np.stack(np.divmod(target,n), axis=-1).astype(float)
    bend = np.stack((b[...,0]+.5,a[...,1]+.5),axis=-1)
    return np.stack((a,a+[0,.5],bend,b+[.5,0],b),axis=-2)


def legs(waypoints,c):
    dist = np.abs(np.diff(waypoints,axis=-2)).sum(axis=-1)*c["pitch_um"]
    # Each minimum-jerk leg starts and ends at rest.
    seconds = c["leg_us"]*1e-6*np.sqrt(dist/100)
    return dist,seconds


def tilt(c, dist, seconds):
    # Peak inertial work over one waist, expressed as microkelvin.
    accel = (10/math.sqrt(3))*dist*1e-6/seconds**2
    return accel*1.443160648e-25*c["waist_um"]/1.380649e-23


def rearrange(c, single, temp, rng):
    n,m = c["sites_side"],c["main_side"]
    idx = np.arange(n*n)
    row,col = np.divmod(idx,n)
    half = (n-1)/2
    radius = np.maximum(abs(row-half),abs(col-half))
    target = radius < m/2
    angle = np.arctan2(row-half,col-half)
    ids = np.where(single,idx,-1).astype(np.int32)
    logs, passes, deaths = [], [], []
    moved = np.zeros_like(single)
    for turn in range(c["refills"]+1):
        holes = idx[target & (ids<0)]
        pool = idx[~target & (ids>=0)]
        k = min(len(pool),len(holes))
        if not k:
            break
        # Prefer nearer reservoir shells. Match in angular order to limit crossings.
        src = pool[np.argsort(radius[pool],kind="stable")[:k]]
        dst = holes[np.argsort(radius[holes],kind="stable")[:k]]
        src = src[np.argsort(angle[src],kind="stable")]
        dst = dst[np.argsort(angle[dst],kind="stable")]
        dist,sec = legs(path(src,dst,n),c)
        penalty = tilt(c,dist,sec).max(axis=1)
        thermal = rng.gamma(2,temp,k)
        bound = thermal + penalty < c["depth_uK"]
        ok = bound & (rng.random(k) >= c["handoff_loss"])
        ids[dst[ok]] = ids[src[ok]]
        ids[src] = -1
        moved[dst[ok]] = True
        logs.append(np.column_stack((np.full(k,turn),src,dst,bound,ok)))
        # One serial sweep; apply background exposure at sweep end.
        elapsed = float(sec.sum())
        dead = idx[(ids>=0)&(rng.random(len(ids)) < -math.expm1(-elapsed/c["lifetime_s"]))]
        deaths.append(np.column_stack((np.full(len(dead),turn),dead)))
        ids[dead] = -1
        passes.append(dict(moves=k,seconds=elapsed,thermal_loss=int((~bound).sum()),
                           transport_loss=int((~ok).sum()),background=int(len(dead))))
    def merge(rows,cols):
        return np.concatenate(rows).astype(np.int32) if rows else np.empty((0,cols),np.int32)
    full = int((target & (ids>=0)).sum())
    stats = dict(main=full,reserve=int(((~target)&(ids>=0)).sum()),passes=passes,
                 shortage=max(0,int(target.sum()-single.sum())),
                 planned=min(int(single.sum()),m*m), filled=full==m*m)
    return stats,dict(ids=ids,moved=moved & (ids>=0),moves=merge(logs,5),deaths=merge(deaths,2))
