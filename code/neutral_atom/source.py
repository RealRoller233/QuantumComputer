"""Ballistic acceptance of the cold source and rate-equation loading."""
import numpy as np

from .io import table, write


def evaluate_source(root, config, geometry, schedule, seed):
    source = np.asarray(config["source_xyz_m"])
    receiver = np.asarray(config["science_xyz_m"])
    delta = receiver-source
    length = float(np.linalg.norm(delta))
    if length <= 0 or not np.allclose(delta,[0,length,0],atol=1e-12,rtol=0):
        raise ValueError("source reference requires transfer along lab +y")
    entry, exit = config["tube_faces_y_m"]
    if not source[1] < entry < exit < receiver[1]:
        raise ValueError("differential tube must lie between source and science cell")
    bench = geometry["table"]
    lower = np.array(bench["center_m"])-np.array(bench["size_m"])/2
    upper = np.array(bench["center_m"])+np.array(bench["size_m"])/2
    for origin in (source,receiver):
        if np.any(origin[:2] < lower[:2]) or np.any(origin[:2] > upper[:2]) or origin[2] <= upper[2]:
            raise ValueError("source/science center lies outside usable bench")
    hardware = config["hardware"]
    if config["tube_radius_m"] >= hardware["tube_outer_radius_m"]:
        raise ValueError("differential tube bore must fit inside its outer housing")
    for origin,key in ((source,"source_cell_m"),(receiver,"science_cell_m")):
        half = np.array(hardware[key])/2
        if np.any((origin-half)[:2] < lower[:2]) or np.any((origin+half)[:2] > upper[:2]) or origin[2]-half[2] <= upper[2]:
            raise ValueError(f"{key} package exceeds table clearance")
    n = config["samples"]
    rng = np.random.default_rng(seed)
    vy = rng.normal(config["speed_y_m_s"],config["speed_sigma_m_s"],n)
    points = rng.normal(0,config["source_sigma_m"],(n,2))
    drift = rng.normal(0,config["transverse_sigma_m_s"],(n,2))
    positive = vy > 0
    safe = np.where(positive,vy,1)
    gravity = 9.80665

    def transverse(y):
        time = (y-source[1])/safe
        offsets = points+drift*time[:,None]
        offsets[:,1] -= .5*gravity*time*time
        return offsets,time

    tube_ok = positive.copy()
    # The interior trajectory curves under gravity. Sample the full bore.
    for y in np.linspace(entry,exit,config["bore_samples"]):
        position,_ = transverse(y)
        tube_ok &= np.linalg.norm(position,axis=1) <= config["tube_radius_m"]
    position,tof = transverse(receiver[1])
    speed = np.sqrt(vy**2+drift[:,0]**2+(drift[:,1]-gravity*tof)**2)
    offset = position-(receiver-source)[[0,2]]
    accepted = (tube_ok & (np.linalg.norm(offset,axis=1) <= config["mot_radius_m"])
                & (speed <= config["capture_speed_m_s"]))
    duration = schedule[0]["duration_s"]
    arrival_time = tof[accepted]
    aged = np.maximum(duration-arrival_time,0)
    loss = config["mot_loss_hz"]
    # Constant emission starts at load time; each trajectory supplies its own delay.
    loaded = config["source_flux_s"]*(-np.expm1(-loss*aged)).sum()/(n*loss)
    p = .5*(-np.expm1(-config["per_mot_atom_capture"]*loaded))
    summary = dict(source_to_science_m=length,tube_length_m=exit-entry,
                   tube_radius_m=config["tube_radius_m"], samples=n,
                   forward=int(positive.sum()), passed_bore=int(tube_ok.sum()),
                   accepted_by_mot=int(accepted.sum()), captured_before_end=int((aged>0).sum()),
                   accepted_mean_tof_s=float(arrival_time.mean()) if len(arrival_time) else None,
                   model_mot_population=float(loaded), applied_load_per_atom=float(p),
                   load_duration_s=duration, assumptions=config["source"])
    write(root/"L2"/"source_loading.json",summary)
    outcomes = ("backward","tube_clipped","mot_rejected","mot_accepted")
    codes = positive.astype(int)+tube_ok.astype(int)+accepted.astype(int)
    rows = (dict(draw=i,outcome=outcomes[codes[i]],vy_m_s=vy[i],tof_s=tof[i] if positive[i] else "")
            for i in range(n))
    table(root/"L2"/"source_trials.csv",["draw","outcome","vy_m_s","tof_s"],rows)
    return summary
