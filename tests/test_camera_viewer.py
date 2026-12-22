"""Tests for offline camera viewer across 53S and 70S-CE (Bell & Grover)."""
import csv
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("camera_viewer", ROOT / "scripts/camera_viewer.py")
VIEWER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(VIEWER)


def write_synthetic_camera_run(root: Path, *, ce_nested: bool, circuit: str):
    exp_rel = Path("inputs/ce/experiment.json") if ce_nested else Path("inputs/experiment.json")
    exp_path = root / exp_rel
    exp_path.parent.mkdir(parents=True, exist_ok=True)
    cfg = {
        "camera": {
            "exposure_us": 150,
            "bias_adu": 100,
            "adu_per_e": 8,
            "threshold_e": 7.0,
        }
    }
    exp_path.write_text(json.dumps(cfg), encoding="utf-8")

    l5 = root / ("L5/grover" if circuit == "grover" else "L5")
    l5.mkdir(parents=True, exist_ok=True)
    decoder = np.zeros((2, 24 * 32), dtype=float)
    decoder[0, 0] = 1.0
    decoder[1, 1] = 1.0
    frames = np.full((2, 24, 32), 100, dtype=np.uint16)
    # Frame 0 -> 00 (signals 0, 0); Frame 1 -> 11 (signals 10, 10)
    frames[1, 0, 0] = 180
    frames[1, 0, 1] = 180
    np.savez_compressed(
        l5 / "camera.npz",
        raw_adu=frames,
        decoder=decoder,
        attempt=np.array([2, 5], dtype=int),
    )
    cam_json = {
        "threshold_e": 5.5,
        "background_e_px": 0.0,
        "atom_ids": ["p04_t0000_A0000", "p04_t0000_A0004"] if ce_nested else ["a0", "a1"],
    }
    (l5 / "camera.json").write_text(json.dumps(cam_json), encoding="utf-8")

    with (l5 / "attempts.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["attempt", "true_z", "observed_z", "terminal_status"])
        writer.writerow([1, "", "", "readout_loss"])
        writer.writerow([2, "00", "00", "correct_parity" if circuit == "bell" else "unmarked"])
        writer.writerow([5, "11", "11", "correct_parity" if circuit == "bell" else "marked"])


def extract_payload(html_path: Path):
    html = html_path.read_text(encoding="utf-8")
    match = re.search(r"const d=(\{.*?\}), \$=id=>", html)
    assert match is not None
    return json.loads(match.group(1))


def test_camera_viewer_53s_layout(tmp_path):
    write_synthetic_camera_run(tmp_path, ce_nested=False, circuit="bell")
    out = VIEWER.build(tmp_path)
    assert out == tmp_path / "camera.html"
    payload = extract_payload(out)
    assert payload["circuit"] == "bell"
    assert payload["atom_ids"] == ["a0", "a1"]
    assert payload["ids"] == [2, 5]
    assert payload["original"] == ["00", "11"]
    assert payload["cfg"]["threshold_e"] == 5.5


def test_camera_viewer_70s_ce_bell_and_grover(tmp_path):
    write_synthetic_camera_run(tmp_path, ce_nested=True, circuit="bell")
    write_synthetic_camera_run(tmp_path, ce_nested=True, circuit="grover")
    bell_html = VIEWER.build(tmp_path, circuit="bell")
    grover_html = VIEWER.build(tmp_path, circuit="grover")
    assert bell_html == tmp_path / "camera.html"
    assert grover_html == tmp_path / "grover_camera.html"
    bell_payload = extract_payload(bell_html)
    grover_payload = extract_payload(grover_html)
    assert bell_payload["circuit"] == "bell"
    assert grover_payload["circuit"] == "grover"
    assert grover_payload["atom_ids"] == ["p04_t0000_A0000", "p04_t0000_A0004"]


def test_camera_viewer_rejects_mismatched_attempts_or_missing_config(tmp_path):
    write_synthetic_camera_run(tmp_path, ce_nested=True, circuit="bell")
    with (tmp_path / "L5/attempts.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["attempt", "true_z", "observed_z", "terminal_status"])
        writer.writerow([99, "00", "00", "correct_parity"])
    with pytest.raises(ValueError, match="disagree"):
        VIEWER.build(tmp_path)

    empty = tmp_path / "empty"
    (empty / "L5").mkdir(parents=True)
    (empty / "L5/camera.json").write_text(json.dumps({"threshold_e": 5.0, "background_e_px": 0.0}))
    with pytest.raises(FileNotFoundError):
        VIEWER.build(empty)
