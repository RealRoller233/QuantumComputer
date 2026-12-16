"""Run one reference and two single-factor perturbations in a new directory."""
import argparse
from pathlib import Path

from neutral_atom.io import read, write
from neutral_atom.runner import execute


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    root = parser.parse_args().out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = Path(__file__).resolve().parents[1]/"configs"
    refs = {k:str(source/v) for k,v in read(source/"c_optics.json").items()}
    summary = {}
    for case in ("reference", "raman_10pct", "mount_y_2um"):
        folder = root/case
        geometry = read(Path(refs["geometry"]))
        if case == "raman_10pct":
            for beam in geometry["beams"]:
                if beam["role"] == "raman":
                    beam["power_w"] *= .1
        elif case == "mount_y_2um":
            mount = next(c for c in geometry["components"] if c["label"] == "Local Raman AOD")
            mount["xyz_m"][1] += 2e-6
        write(folder/"geometry.json", geometry)
        write(folder/"bundle.json", dict(refs, geometry="geometry.json"))
        report = execute(folder/"bundle.json", folder/"run", validate=True)
        pulse = next(e for e in report["optics"]["events"] if e["kind"] == "h")
        summary[case] = dict(angle_rad={a:v["angle_rad"] for a,v in pulse["sites"].items()},
                             fidelity=report["bell"]["fidelity"], observed_z=report["bell"]["observed_z"])
    write(root/"summary.json", summary)
    print(root/"summary.json")


if __name__ == "__main__":
    main()
