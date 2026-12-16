"""Single-factor end-to-end sensitivity checks for the C bench."""
import argparse
from pathlib import Path
from neutral_atom.io import read, write
from neutral_atom.runner import execute


def run(root):
    root = Path(root).resolve()
    root.mkdir(parents=True,exist_ok=False)
    source = Path(__file__).resolve().parents[1]/"configs"
    refs = {k:str(source/v) for k,v in read(source/"c_bench.json").items()}
    results = {}
    for case in ("reference","raman","mot","imaging","static_slm","moving_aod","relay_f1","power_compensated"):
        folder = root/case
        g = read(Path(refs["geometry"]))
        for b in g["beams"]:
            if case in (b["role"], b["id"]):
                b["power_w"] *= .1
        if case=="power_compensated":
            eta = read(Path(refs["optics"]))["relay"]["efficiency"]
            next(b for b in g["beams"] if b["id"]=="local_raman")["power_w"] /= eta
        if case=="relay_f1":
            next(c for c in g["components"] if c["label"]=="Raman L1")["effective_focal_length_m"] *= 1.001
        write(folder/"geometry.json",g)
        write(folder/"output.json",dict(plot=False))
        write(folder/"bundle.json",dict(refs,geometry="geometry.json",output="output.json"))
        r = execute(folder/"bundle.json",folder/"run",validate=True)
        results[case] = dict(
            depth_uK=[v["depth_k"]*1e6 for v in r["transport"]["atoms"].values()],
            capture_m_s=r["mot_response"]["capture_speed_m_s"],
            load=r["source_loading"]["applied_load_per_atom"],
            focus_um=[v*1e6 for v in r["optics"]["events"][3]["waist_xyz_m"]],
            fidelity=r["bell"]["fidelity"], observed_z=r["bell"]["observed_z"],
            false_dark=r["detector"]["sites"]["a0"]["error_given_bit"][1])
        write(root/"summary.json",results)
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    run(parser.parse_args().out)
