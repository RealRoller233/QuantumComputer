"""Command-line entry point from the foundation, including the D Bell replay."""

import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("demo", "validate"):
        sub = commands.add_parser(name)
        default = "baseline" if name == "demo" else "validation"
        sub.add_argument("--config", type=Path, default=Path(f"configs/{default}.json"))
        sub.add_argument("--out", type=Path, required=True)
    commands.add_parser("plot").add_argument("--run", type=Path, required=True)
    bell = commands.add_parser("bell-replay", help="Replay a D handoff through the foundation CZ and Bell circuit")
    bell.add_argument("--handoff", type=Path, required=True)
    bell.add_argument("--reference-bundle", type=Path, required=True)
    bell.add_argument("--out", type=Path, required=True)
    grover = commands.add_parser("grover", help="Run the ideal two-qubit Grover reference")
    grover.add_argument("--out", type=Path, required=True)
    shor = commands.add_parser("shor", help="Run the analytic ideal-QPE Shor demonstration")
    shor.add_argument("--number", type=int, default=1003)
    shor.add_argument("--base", type=int, default=2)
    shor.add_argument("--counting-bits", type=int, default=20)
    shor.add_argument("--shots", type=int, default=4096)
    shor.add_argument("--seed", type=int, default=20261215)
    shor.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "plot":
        from .plot import render

        render(args.run)
    elif args.command == "bell-replay":
        from .layers.l5_circuit.bell_replay import replay

        report = replay(args.handoff, args.reference_bundle, args.out)
        print(f"{report['status']}: {report['retained_pairs']}/{report['initially_bound_pairs']} retained")
    elif args.command == "grover":
        from .io import write
        from .layers.l5_circuit.grover import ideal_report

        report = ideal_report()
        args.out.mkdir(parents=True, exist_ok=False)
        write(args.out / "report.json", report)
        print(report["status"], args.out)
    elif args.command == "shor":
        from .io import write
        from .shor import run_shor_demo

        report = run_shor_demo(args.number, args.base, args.counting_bits, args.shots, args.seed)
        args.out.mkdir(parents=True, exist_ok=False)
        write(args.out / "report.json", report)
        print(report["status"], report.get("factors", []), args.out)
    else:
        from .runner import execute

        report = execute(args.config, args.out, args.command == "validate")
        print(report["status"], args.out)


if __name__ == "__main__":
    main()
