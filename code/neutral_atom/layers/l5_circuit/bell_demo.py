"""运行：python code/neutral_atom/layers/l5_circuit/bell_demo.py"""

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
from uuid import uuid4

if __package__:
    from .bell import build_bell_report
    from .bell_plot import plot_bell_report
else:
    from bell import build_bell_report
    from bell_plot import plot_bell_report

ROOT = Path(__file__).resolve().parents[4]


def main():
    parser = argparse.ArgumentParser(description="D 的理想 Bell 线路与相干性验证")
    parser.add_argument("--output-root", type=Path, default=ROOT / "runs")
    args = parser.parse_args()
    report = build_bell_report()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_d_bell_" + uuid4().hex[:8]
    directory = args.output_root / run_id / "l5_circuit" / "bell"
    directory.mkdir(parents=True, exist_ok=False)
    report["run_id"] = run_id
    report_path = directory / "report.json"
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    with (directory / "probabilities.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["model", "measurement_basis", "outcome", "probability"])
        writer.writeheader()
        for name, diagnostics in [("ideal_bell", report["diagnostics"]),
                                  ("classical_mixture", report["classical_mixture_reference"]["diagnostics"])]:
            for basis, labels in [("z", report["basis_order"]), ("x", ["++", "+-", "-+", "--"])]:
                for label, probability in zip(labels, diagnostics[f"probabilities_{basis}"]):
                    writer.writerow({"model": name, "measurement_basis": basis.upper(),
                                     "outcome": label, "probability": probability})
    plot_bell_report(report_path, directory / "bell_verification.png")
    for name, diagnostics in [("Ideal Bell", report["diagnostics"]),
                              ("Classical mixture", report["classical_mixture_reference"]["diagnostics"])]:
        print(f"{name}: F={diagnostics['phi_plus_fidelity']:.6f}; XX={diagnostics['xx']:.6f}; "
              f"YY={diagnostics['yy']:.6f}; ZZ={diagnostics['zz']:.6f}")
    print(f"Ideal checks passed: {report['ideal_reference_passed']}")
    print(f"Output: {directory}")
    if not report["ideal_reference_passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
