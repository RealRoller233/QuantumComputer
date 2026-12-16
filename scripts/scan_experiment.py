"""C/E comparisons from the same settings and seed, without editing the source."""
import argparse
from pathlib import Path
from math import degrees

from neutral_atom.io import read, write, table
from neutral_atom.runner import execute

CASES = {
    "reference": None,
    "moving_5mW": ("lasers.moving_aod.power_mw",5),
    "static_5mW": ("lasers.static_slm.power_mw",5),
    "weak_mot": ("lasers.mot_each.power_mw",2),
    "coil_1A": ("coil.current_a",1),
    "raman_95pct_waist": ("matched_waist",.95),
    "raman_90pct_waist": ("matched_waist",.90),
    "combined_95pct_100us": ("matched_waist",.95,100),
    "raman_half": ("lasers.local_raman.power_mw",.20),
    "dim_probe": ("lasers.local_imaging.power_mw",.0004),
    "low_qe": ("camera.qe",.001),
    "defocus": ("camera.defocus_um",12),
    "high_noise": ("camera.read_noise_e",2.),
    **{f"exposure_{t}us":("camera.exposure_us",t) for t in (50,100,200,250,350,500)}
}


def run(root):
    root = Path(root).resolve()
    root.mkdir(parents=True,exist_ok=False)
    source = Path(__file__).resolve().parents[1]/"configs"
    refs = {k:str(source/v) for k,v in read(source/"experiment.json").items()}
    rows = []
    for case,change in CASES.items():
        folder = root/case
        cfg = read(Path(refs["experiment"]))
        if change and change[0] == "matched_waist":
            laser = cfg["lasers"]["local_raman"]
            laser["waist_um"] *= change[1]
            laser["power_mw"] *= change[1]**2
            if len(change) == 3:
                cfg["camera"]["exposure_us"] = change[2]
        elif change:
            keys = change[0].split(".")
            target = cfg
            for key in keys[:-1]:
                target = target[key]
            target[keys[-1]] = change[1]
        write(folder/"settings.json",cfg)
        write(folder/"output.json",dict(plot=False))
        write(folder/"bundle.json",dict(refs,experiment="settings.json",output="output.json"))
        r = execute(folder/"bundle.json",folder/"run",validate=True)
        cam, bell = r["camera"], r["bell"]
        loading = r["source_loading"]["applied_load_per_atom"]
        wells = r["transport"]["atoms"]
        pulses = [e for e in r["optics"]["events"] if e["kind"] == "h"]
        margin = min(s["margin_m"] for e in pulses for s in e["relay"]["surfaces"] if "margin_m" in s)
        def angle(target):
            return [degrees(site["mean_angle_rad"]) for e in pulses for i,site in e["sites"].items()
                    if (i in e["atom_ids"]) == target]
        rows.append(dict(case=case,raman_margin_mm=margin*1e3,
                         max_spectator_deg=max(angle(False)),min_target_deg=min(angle(True)),
                         depth0_uk=wells["a0"]["depth_k"]*1e6,
                         depth1_uk=wells["a1"]["depth_k"]*1e6,
                         load0=loading[0],load1=loading[1],fidelity=bell["fidelity"],
                         exposure_us=cfg["camera"]["exposure_us"],readable=cam["frame_count"],
                         threshold_e=cam["threshold_e"],manual_accuracy=cam["manual_pair_accuracy"],
                         unresolved=" ".join(cam["calibration_unresolved_states"]),
                         balanced_accuracy=cam["balanced_pair_accuracy"],
                         balanced_retained_correct=cam["balanced_retained_correct"],
                         bright_keep=cam["sites"]["a0"]["bright_recoil_retention"],
                         parity_count=bell["terminal_counts"]["correct_parity"]))
        table(root/"summary.csv",list(rows[0]),rows)
    return rows


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    run(parser.parse_args().out)
