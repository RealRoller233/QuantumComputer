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
    shor = commands.add_parser("shor", help="Run RSA5 (N=21) Shor factoring simulation")
    shor.add_argument("--config", type=Path, default=Path("configs/shor_rsa5.json"))
    shor.add_argument("--out", type=Path, required=True)
    shor.add_argument("--ideal-only", action="store_true", help="Run ideal statevector Shor benchmark only")
    shor.add_argument("--base", type=int, default=None, help="Override coprime base a")
    shor.add_argument("--shots", type=int, default=None, help="Override measurement shots")
    shor.add_argument("--seed", type=int, default=None, help="Override RNG seed")
    shor.add_argument("--physics-run", type=Path, default=None, help="Source run directory for L3/L4/L5 noise")
    shor.add_argument(
        "--noise-scope",
        choices=("ideal", "qft_only", "beauregard_gate_budget_surrogate", "full_compiled_gate_budget"),
        default=None,
        help="Noise injection scope when --physics-run is provided",
    )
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
        from .layers.l5_circuit.shor.noise import execute_shor

        report = execute_shor(
            args.config,
            args.out,
            ideal_only=args.ideal_only,
            physics_run=args.physics_run,
            noise_scope=args.noise_scope,
            base_override=args.base,
            shots_override=args.shots,
            seed_override=args.seed,
        )
        gl = report["shor"].get("given_layout_factor_success_direct")
        rate_str = f"{gl['rate']:.4f}" if gl is not None else "N/A"
        print(
            f"{report['status']} scope={report['scope']} N={report['shor']['modulus']} "
            f"a={report['shor']['base']} direct_factor={rate_str} {args.out}"
        )
    else:
        from .runner import execute

        report = execute(args.config, args.out, args.command == "validate")
        print(report["status"], args.out)


if __name__ == "__main__":
    main()
