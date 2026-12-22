"""RSA5 (N=21) Shor benchmark comparisons and physical-parameter sensitivity scans."""
import argparse
import csv
from pathlib import Path

from neutral_atom.io import write
from neutral_atom.layers.l5_circuit.shor.arithmetic import (
    compile_shor_gate_budget,
    estimate_shor_resources,
)
from neutral_atom.layers.l5_circuit.shor.circuit import run_ideal_shor
from neutral_atom.layers.l5_circuit.shor.noise import (
    apply_noise_overrides,
    load_l1_l5_noise_profile,
    run_noisy_shor,
)
from neutral_atom.layers.l5_circuit.shor.report import plot_shor_scan

ROOT = Path(__file__).resolve().parents[1]


def _extract_row(sweep: str, param_name: str, param_value: float, noise_scope: str, res: dict) -> dict:
    cond_p = res["conditional_period_extraction"]
    cond_d = res["conditional_factor_success_direct"]
    e2e_d = res["given_layout_factor_success_direct"]
    e2e_e = res["given_layout_factor_success_extended"]
    tc = res["terminal_counts"]
    return dict(
        sweep=sweep,
        noise_scope=noise_scope,
        param_name=param_name,
        param_value=float(param_value),
        attempts=res["attempts"],
        readable_shots=res.get("readable_shots", res["attempts"]),
        cond_period_rate=(cond_p["rate"] if cond_p else None),
        cond_direct_rate=(cond_d["rate"] if cond_d else None),
        e2e_direct_rate=e2e_d["rate"],
        e2e_direct_wilson_low=e2e_d["wilson95"][0],
        e2e_direct_wilson_high=e2e_d["wilson95"][1],
        e2e_extended_rate=e2e_e["rate"],
        expected_attempts_direct=res["expected_attempts_to_factor_direct"],
        gate_leakage=tc["gate_leakage"],
        readout_loss=tc["readout_loss"],
        transport_loss=tc["transport_loss"] + tc["transport_initially_unbound"],
    )


def run_shor_scan(
    out_dir: Path,
    *,
    ce_run: Path = ROOT / "results/week2/d_handoff/ce",
    cold_run: Path = ROOT / "results/week2/d_handoff/ce_cold",
    modulus: int = 21,
    base: int = 2,
    counting_qubits: int = 10,
    shots: int = 1000,
    seed: int = 42,
    cz_grid=(0.0, 1e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 1e-2),
    retention_grid=(0.50, 0.70, 0.84, 0.95, 0.99, 1.00),
    flip_grid=(0.0, 0.005, 0.01, 0.02, 0.04, 0.06, 0.10),
    plot: bool = True,
) -> dict:
    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh output directory: {out_dir}")
    out_dir.mkdir(parents=True)

    ce_profile = load_l1_l5_noise_profile(ce_run)
    cold_profile = load_l1_l5_noise_profile(cold_run)
    gate_budget = compile_shor_gate_budget(modulus, base, counting_qubits)

    # 1. Headline benchmarks: Ideal vs 70S-CE vs 70S-Cold (full & qft_only)
    ideal_res = run_ideal_shor(modulus, base, counting_qubits, shots=shots, seed=seed)["result"]
    benchmarks = [
        _extract_row("benchmark", "ideal", 0.0, "ideal", ideal_res),
    ]
    for label, profile, scope in [
        ("70S_ce_201uK_full", ce_profile, "full_compiled_gate_budget"),
        ("70S_cold_5uK_full", cold_profile, "full_compiled_gate_budget"),
        ("70S_ce_201uK_qft_only", ce_profile, "qft_only"),
        ("70S_cold_5uK_qft_only", cold_profile, "qft_only"),
    ]:
        res = run_noisy_shor(
            modulus, base, counting_qubits, profile,
            noise_scope=scope, shots=shots, seed=seed, gate_budget=gate_budget,
        )["result"]
        benchmarks.append(_extract_row("benchmark", label, 1.0, scope, res))

    # Build a clean template profile derived from cold_profile for single-factor sensitivity scans
    clean_base = apply_noise_overrides(
        cold_profile,
        dict(
            cz_error_scale=0.0,
            leakage_scale=0.0,
            single_qubit_scale=0.0,
            transport_retention_override=1.0,
            readout_bright_retention_override=1.0,
            readout_flip_override=0.0,
        ),
    )
    clean_base["readout"]["dark_survival_per_atom"] = 1.0

    scan_rows = []
    # 2. CZ total error rate threshold scan (preserving 70S-Cold Pauli/leakage ratio)
    for scope, sweep_name in [
        ("full_compiled_gate_budget", "cz_error_full"),
        ("qft_only", "cz_error_qft_only"),
    ]:
        for p_cz in cz_grid:
            prof = apply_noise_overrides(
                cold_profile,
                dict(
                    cz_total_error_override=p_cz,
                    single_qubit_scale=0.0,
                    transport_retention_override=1.0,
                    readout_bright_retention_override=1.0,
                    readout_flip_override=0.0,
                ),
            )
            prof["readout"]["dark_survival_per_atom"] = 1.0
            res = run_noisy_shor(
                modulus, base, counting_qubits, prof,
                noise_scope=scope, shots=shots, seed=seed, gate_budget=gate_budget,
            )["result"]
            scan_rows.append(_extract_row(sweep_name, "cz_total_error", p_cz, scope, res))

    # 3. Per-atom bright-state readout retention scan (ideal gates & zero flip)
    for ret in retention_grid:
        prof = apply_noise_overrides(clean_base, dict(readout_bright_retention_override=ret))
        prof["readout"]["dark_survival_per_atom"] = 0.997
        res = run_noisy_shor(
            modulus, base, counting_qubits, prof,
            noise_scope="qft_only", shots=shots, seed=seed, gate_budget=gate_budget,
        )["result"]
        scan_rows.append(_extract_row("readout_bright_retention", "bright_retention", ret, "qft_only", res))

    # 4. Per-atom readout bit-flip rate scan (ideal gates & unit retention)
    for flip in flip_grid:
        prof = apply_noise_overrides(clean_base, dict(readout_flip_override=flip))
        res = run_noisy_shor(
            modulus, base, counting_qubits, prof,
            noise_scope="qft_only", shots=shots, seed=seed, gate_budget=gate_budget,
        )["result"]
        scan_rows.append(_extract_row("readout_flip", "readout_flip_rate", flip, "qft_only", res))

    all_rows = benchmarks + scan_rows
    with (out_dir / "shor_scan.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(all_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)

    summary = dict(
        schema="neutral_atom/shor-scan-v1",
        validation="physical_validation_pending",
        modulus=modulus,
        base=base,
        counting_qubits=counting_qubits,
        shots=shots,
        seed=seed,
        ideal_direct_factor_probability=ideal_res["exact_theory"]["direct_factor_probability"],
        random_direct_factor_probability=ideal_res["random_baseline"]["direct_factor_probability"],
        sources=dict(ce_run=Path(ce_run).as_posix(), cold_run=Path(cold_run).as_posix()),
        rsa5_compiled_totals=gate_budget["full_circuit_totals"],
        decimal_5digit_estimate=estimate_shor_resources(10403),
        benchmarks=benchmarks,
        scan_rows=scan_rows,
        notes=[
            "Model-only RSA5 (N=21) Shor benchmark and single-factor sensitivity scan; physical validation pending.",
            "Full circuit budget uses exact Beauregard (2003) 13-qubit native 1Q+CZ compilation (25,765 CZ for N=21, a=2).",
            "5 uK cold reference is an extra cooling assumption; readout and transport are independent-site extrapolations.",
        ],
    )
    write(out_dir / "shor_scan.json", summary)
    if plot:
        plot_shor_scan(summary, out_dir / "shor_scan.png")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Fresh output directory under runs/")
    parser.add_argument("--ce-run", type=Path, default=ROOT / "results/week2/d_handoff/ce")
    parser.add_argument("--cold-run", type=Path, default=ROOT / "results/week2/d_handoff/ce_cold")
    parser.add_argument("--base", type=int, default=2)
    parser.add_argument("--shots", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    summary = run_shor_scan(
        args.out,
        ce_run=args.ce_run,
        cold_run=args.cold_run,
        base=args.base,
        shots=args.shots,
        seed=args.seed,
        plot=not args.no_plot,
    )
    print(f"completed RSA5 Shor scan ({len(summary['benchmarks']) + len(summary['scan_rows'])} rows) -> {args.out}")


if __name__ == "__main__":
    main()
