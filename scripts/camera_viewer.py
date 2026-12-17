"""Pack raw pixel data and the fitted PSF decoder into a standalone offline viewer."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def build(root):
    cam = json.loads((root/"L5/camera.json").read_text())
    cfg = json.loads((root/"inputs/experiment.json").read_text())["camera"]
    with (root/"L5/attempts.csv").open() as f:
        valid = [r for r in csv.DictReader(f) if r["observed_z"]]
    cfg["threshold_e"] = cam["threshold_e"]
    with np.load(root/"L5/camera.npz") as z:
        if list(z["attempt"]) != [int(r["attempt"]) for r in valid]:
            raise ValueError("Frame and attempt IDs disagree")
        payload = dict(raw=z["raw_adu"].tolist(), fit=z["decoder"].tolist(),
                       ids=z["attempt"].tolist(), truth=[r["true_z"] for r in valid],
                       original=[r["observed_z"] for r in valid],
                       cfg=cfg, background=cam["background_e_px"])
    template = Path(__file__).with_name("camera_viewer.html").read_text()
    (root/"camera.html").write_text(template.replace("__PAYLOAD__",json.dumps(payload).replace("<","\\u003c")))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("run",type=Path)
    build(parser.parse_args().run)
