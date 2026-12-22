"""Pack raw pixel data and the fitted PSF decoder into a standalone offline viewer."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def resolve_experiment_config(root):
    for rel in ("inputs/experiment.json", "inputs/ce/experiment.json"):
        candidate = root / rel
        if candidate.is_file():
            return json.loads(candidate.read_text(encoding="utf-8"))["camera"]
    raise FileNotFoundError(f"Camera experiment config not found under {root / 'inputs'}")


def build(root, circuit="bell", out_path=None):
    root = Path(root)
    if circuit not in ("bell", "grover"):
        raise ValueError(f"Unsupported circuit: {circuit}")
    l5 = root / ("L5/grover" if circuit == "grover" else "L5")
    cam = json.loads((l5 / "camera.json").read_text(encoding="utf-8"))
    cfg = resolve_experiment_config(root)
    with (l5 / "attempts.csv").open(encoding="utf-8", newline="") as f:
        valid = [r for r in csv.DictReader(f) if r["observed_z"]]
    cfg["threshold_e"] = cam["threshold_e"]
    with np.load(l5 / "camera.npz") as z:
        if list(z["attempt"]) != [int(r["attempt"]) for r in valid]:
            raise ValueError("Frame and attempt IDs disagree")
        payload = dict(raw=z["raw_adu"].tolist(), fit=z["decoder"].tolist(),
                       ids=z["attempt"].tolist(), truth=[r["true_z"] for r in valid],
                       original=[r["observed_z"] for r in valid],
                       cfg=cfg, background=cam["background_e_px"],
                       circuit=circuit, atom_ids=cam.get("atom_ids", ["a0", "a1"]))
    template = Path(__file__).with_name("camera_viewer.html").read_text(encoding="utf-8")
    target = Path(out_path) if out_path is not None else root / (
        "grover_camera.html" if circuit == "grover" else "camera.html"
    )
    target.write_text(
        template.replace("__PAYLOAD__", json.dumps(payload).replace("<", "\\u003c")),
        encoding="utf-8",
    )
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--circuit", choices=("bell", "grover"), default="bell")
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()
    build(args.run, circuit=args.circuit, out_path=args.out)
