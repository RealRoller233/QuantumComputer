"""Compare a continuous moving trap with ideal frame-stepped SLM transport."""

from copy import deepcopy
import json

from .a_demo import ROOT, plan_input
from .json_interface import build_output_json
from .transport import evaluate_transport


def main():
    source = ROOT / "examples/contracts/d_rearrangement_input_v1.json"
    report, metadata, _ = plan_input(None, input_json=source)
    report["run_id"] = "slm-transport-demo"
    geometry = build_output_json(report, metadata)
    config = json.loads((ROOT / "configs/knobs/d_transport.json").read_text(encoding="utf-8"))
    config["precision"].update(config["independent_validation"])
    print("Geometry:", geometry["geometry_success"], "/ moves:", len(geometry["moves"]))
    if not geometry["geometry_success"]:
        raise SystemExit(geometry["failure_reason"])

    cases = [(None, 205e-6), (1, 205e-6), (8, 205e-6), (32, 205e-6),
             (128, 205e-6), (256, 205e-6), (32, 1e-3)]
    print("mode          updates    frame_us    total_us   all_targets    bell_pair")
    for frames, move_time in cases:
        case = deepcopy(config)
        case["schedule"]["move_duration_s"] = move_time
        result = evaluate_transport(geometry, case, include_samples=False, slm_frames_per_move=frames)
        mode = "continuous" if frames is None else "SLM (ideal)"
        frame_us = "-" if frames is None else f"{1e6 * move_time / frames:.2f}"
        total_us = 1e6 * result["metrics"]["transport_duration_s"]
        targets, pair = (result["retention"][key] for key in ("targets", "pair"))
        print(f"{mode:12} {frames or '-':>8} {frame_us:>11} {total_us:11.0f}"
              f" {targets['retained']:6}/{targets['initially_bound']:<5}"
              f" {pair['retained']:6}/{pair['initially_bound']:<5}")


if __name__ == "__main__":
    main()
