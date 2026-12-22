"""L1-L5 physics parameter adapter and Monte Carlo trajectory engine for RSA5 Shor."""
from __future__ import annotations

import math
import tempfile
import time
from pathlib import Path

import numpy as np

from ....io import check, read, table, write
from ....qec import interval
from ....qec_mapping import camera_readout_flip_rate, raman_single_qubit_error
from .arithmetic import compile_shor_gate_budget, estimate_shor_resources
from .circuit import (
    H_MAT,
    apply_1q,
    apply_cz,
    continued_fraction_factor,
    controlled_modmul_permutation,
    distribution_metrics,
    inverse_qft_native_ops,
    phase_gate,
    random_baseline_stats,
    run_ideal_shor,
    rz_gate,
    validate_shor_inputs,
)

I_MAT = np.eye(2, dtype=np.complex128)
X_MAT = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y_MAT = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
Z_MAT = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
PAULI_1Q = {"I": I_MAT, "X": X_MAT, "Y": Y_MAT, "Z": Z_MAT}
NONIDENTITY_2Q = [a + b for a in "IXYZ" for b in "IXYZ" if a + b != "II"]


def _asymmetric_bit_flip_from_calibration(calibration_counts) -> tuple[float, float]:
    """Compute marginal per-bit P(obs=1|true=0) and P(obs=0|true=1) from 4x4 counts."""
    counts = np.asarray(calibration_counts, dtype=float)
    if counts.shape != (4, 4) or np.any(counts < 0) or counts.sum() <= 0:
        raise ValueError("invalid 4x4 camera calibration_counts")
    n0 = n1 = f01 = f10 = 0.0
    for i in range(4):
        for j in range(4):
            c = counts[i, j]
            if c == 0:
                continue
            for bit in (0, 1):
                t_bit = (i >> (1 - bit)) & 1
                o_bit = (j >> (1 - bit)) & 1
                if t_bit == 0:
                    n0 += c
                    if o_bit == 1:
                        f01 += c
                else:
                    n1 += c
                    if o_bit == 0:
                        f10 += c
    p01 = f01 / n0 if n0 > 0 else 0.0
    p10 = f10 / n1 if n1 > 0 else 0.0
    return float(np.clip(p01, 0.0, 1.0)), float(np.clip(p10, 0.0, 1.0))


def load_l1_l5_noise_profile(run_dir: Path) -> dict:
    """Read-only extraction of L3/L4/L5 parameters from an existing simulation run directory."""
    run_dir = Path(run_dir)
    report_path = run_dir / "report.json"
    mapping_path = run_dir / "L4/mapping.json"
    if not mapping_path.is_file():
        raise FileNotFoundError(f"L4/mapping.json not found under {run_dir}")
    mapping = read(mapping_path)
    report = read(report_path) if report_path.is_file() else {}

    # --- L3 transport ---
    transport_path = run_dir / "L3/transport.json"
    if transport_path.is_file():
        t_data = read(transport_path)
        if "atoms" in t_data and isinstance(t_data["atoms"], list):
            # 70S D 2D transport format
            bound_rates = []
            cond_ret_rates = []
            for atom in t_data["atoms"]:
                th = atom.get("thermal", {})
                draws = t_data["retention"]["pair"]["draws"]
                if th.get("initially_bound") is not None and draws:
                    bound_rates.append(th["initially_bound"] / draws)
                cr = th.get("conditional_retention", {}).get("rate")
                if cr is not None:
                    cond_ret_rates.append(cr)
            p_bound_1 = float(np.mean(bound_rates)) if bound_rates else 1.0
            p_ret_1 = float(np.mean(cond_ret_rates)) if cond_ret_rates else 1.0
            transport_source = "L3/transport.json per-atom thermal mean"
        else:
            # 53S 1D transport format
            bound_rates, cond_ret_rates = [], []
            for atom_info in t_data.get("atoms", {}).values():
                th = atom_info.get("thermal_reference", {})
                if th.get("samples"):
                    bound_rates.append(th["initially_bound"] / th["samples"])
                    if th["initially_bound"]:
                        cond_ret_rates.append(th["retained"] / th["initially_bound"])
            p_bound_1 = float(np.mean(bound_rates)) if bound_rates else 1.0
            p_ret_1 = float(np.mean(cond_ret_rates)) if cond_ret_rates else 1.0
            transport_source = "L3/transport.json 53S thermal_reference mean"
    elif "thermal_counts" in report and report["thermal_counts"]:
        tc = report["thermal_counts"]
        p_bound_pair = tc["initially_bound_pairs"] / tc["draws"] if tc["draws"] else 1.0
        p_ret_pair = tc["retained_pairs"] / tc["initially_bound_pairs"] if tc["initially_bound_pairs"] else 1.0
        p_bound_1 = float(math.sqrt(max(0.0, p_bound_pair)))
        p_ret_1 = float(math.sqrt(max(0.0, p_ret_pair)))
        transport_source = "report.json thermal_counts sqrt(pair_rate)"
    else:
        p_bound_1 = 1.0
        p_ret_1 = 1.0
        transport_source = "not_provided_assumed_unit"

    # --- L4 CZ gate ---
    cz_pauli_dict = mapping["cz_conditional_pauli_probabilities"]
    cz_pauli_15 = [float(cz_pauli_dict[label]) for label in NONIDENTITY_2Q]
    cz_cond_err = float(sum(cz_pauli_15))
    cz_leak = float(mapping["leakage_probability_excluded"])
    cz_duration_s = 302.417633892e-9
    rydberg_path = run_dir / "L4/rydberg_gate.json"
    if rydberg_path.is_file():
        rg = read(rydberg_path)
        if rg.get("pulse_durations_s"):
            cz_duration_s = float(sum(rg["pulse_durations_s"]))

    # --- L1/L4 Raman 1Q ---
    optics = None
    for cand in (run_dir / "L4/raman_schedule.json", run_dir / "L1/optical_schedule.json"):
        if cand.is_file():
            optics = read(cand)
            break
    raman_npz = None
    npz_path = run_dir / "L4/raman_thermal.npz"
    if npz_path.is_file():
        with np.load(npz_path, allow_pickle=False) as z:
            raman_npz = {k: z[k].copy() for k in z.files}
    raman_info = raman_single_qubit_error(optics, raman_npz)

    # --- L5 Readout ---
    cam_path = run_dir / "L5/camera.json"
    camera = read(cam_path) if cam_path.is_file() else report.get("camera")
    if camera is not None and "sites" in camera:
        base_surv = float(
            report.get("readout", {}).get(
                "survival_before_imaging_heat",
                math.sqrt(max(0.0, camera["pair_retention_by_state"][0])),
            )
        )
        bright_recoil = float(np.mean([s["bright_recoil_retention"] for s in camera["sites"].values()]))
        r0 = float(np.clip(base_surv, 0.0, 1.0))
        r1 = float(np.clip(base_surv * bright_recoil, 0.0, 1.0))
        p01, p10 = _asymmetric_bit_flip_from_calibration(camera["calibration_counts"])
        sym_flip = camera_readout_flip_rate(camera)["probability"]
        exposure_s = float(camera.get("exposure_s", 150e-6))
        readout_source = "L5/camera.json single-site recoil retention and calibration_counts"
    else:
        ro = report.get("readout", {})
        r0 = r1 = float(ro.get("survival_per_atom", 0.99))
        p01 = p10 = sym_flip = float(ro.get("flip_per_atom", 0.02))
        exposure_s = 150e-6
        readout_source = "report.json independent parametric readout"

    excluded = list(mapping.get("excluded", []))
    assumptions = [
        "L3 transport survival is extrapolated independently per qubit from 2-4 atom transport statistics (independent_site_extrapolation).",
        "L4 CZ noise uses conditional 15-Pauli twirling from L4/mapping.json plus absorbing leakage_probability_excluded.",
        "In full_compiled_gate_budget mode, each controlled-U_{a^(2^k)} stage injects aggregate leakage and Pauli noise scaled by its exact Beauregard 1Q+CZ gate count.",
        "L5 readout applies per-qubit dark/bright survival and marginal flip rates independently across counting qubits (independent_site_readout_approximation).",
    ]
    return dict(
        schema="neutral_atom/shor-noise-profile-v1",
        validation="physical_validation_pending",
        source_run=run_dir.as_posix(),
        transport=dict(
            per_atom_initially_bound=p_bound_1,
            per_atom_conditional_retention=p_ret_1,
            source=transport_source,
        ),
        cz_gate=dict(
            conditional_pauli_labels=NONIDENTITY_2Q,
            conditional_pauli_15=cz_pauli_15,
            conditional_error_probability=cz_cond_err,
            leakage_probability=cz_leak,
            total_error_plus_leakage=min(1.0, cz_cond_err + cz_leak),
            duration_s=cz_duration_s,
            source=mapping.get("source", "L4/mapping.json"),
        ),
        single_qubit_gate=dict(
            y_error_probability=float(raman_info["probability"]),
            duration_s=100e-9,
            source=raman_info["source"],
            status=raman_info["status"],
        ),
        readout=dict(
            dark_survival_per_atom=r0,
            bright_survival_per_atom=r1,
            flip_0_to_1=p01,
            flip_1_to_0=p10,
            symmetric_flip_rate=sym_flip,
            exposure_s=exposure_s,
            source=readout_source,
        ),
        assumptions=assumptions,
        excluded=excluded,
    )


def apply_noise_overrides(profile: dict, overrides: dict | None = None) -> dict:
    """Return a modified copy of a noise profile for controlled sensitivity sweeps."""
    import copy

    p = copy.deepcopy(profile)
    if not overrides:
        return p
    if "cz_error_scale" in overrides:
        scale = float(overrides["cz_error_scale"])
        if scale < 0:
            raise ValueError("cz_error_scale must be non-negative")
        arr = np.asarray(p["cz_gate"]["conditional_pauli_15"], dtype=float) * scale
        total = float(arr.sum())
        if total > 1.0:
            arr = arr / total
            total = 1.0
        p["cz_gate"]["conditional_pauli_15"] = arr.tolist()
        p["cz_gate"]["conditional_error_probability"] = total
    if "leakage_scale" in overrides:
        scale = float(overrides["leakage_scale"])
        if scale < 0:
            raise ValueError("leakage_scale must be non-negative")
        p["cz_gate"]["leakage_probability"] = float(np.clip(p["cz_gate"]["leakage_probability"] * scale, 0.0, 1.0))
    if "cz_total_error_override" in overrides:
        target = float(overrides["cz_total_error_override"])
        if not 0.0 <= target <= 1.0:
            raise ValueError("cz_total_error_override must be in [0, 1]")
        base_cond = p["cz_gate"]["conditional_error_probability"]
        base_leak = p["cz_gate"]["leakage_probability"]
        base_sum = base_cond + base_leak
        if base_sum > 0:
            ratio = target / base_sum
            arr = np.asarray(p["cz_gate"]["conditional_pauli_15"], dtype=float) * ratio
            p["cz_gate"]["conditional_pauli_15"] = arr.tolist()
            p["cz_gate"]["conditional_error_probability"] = float(arr.sum())
            p["cz_gate"]["leakage_probability"] = float(np.clip(base_leak * ratio, 0.0, 1.0))
        else:
            p["cz_gate"]["conditional_pauli_15"] = [target / 15.0] * 15
            p["cz_gate"]["conditional_error_probability"] = target
            p["cz_gate"]["leakage_probability"] = 0.0
    p["cz_gate"]["total_error_plus_leakage"] = min(
        1.0, p["cz_gate"]["conditional_error_probability"] + p["cz_gate"]["leakage_probability"]
    )
    if "single_qubit_scale" in overrides:
        scale = float(overrides["single_qubit_scale"])
        p["single_qubit_gate"]["y_error_probability"] = float(
            np.clip(p["single_qubit_gate"]["y_error_probability"] * scale, 0.0, 1.0)
        )
    if "transport_retention_override" in overrides:
        val = float(overrides["transport_retention_override"])
        p["transport"]["per_atom_initially_bound"] = 1.0
        p["transport"]["per_atom_conditional_retention"] = float(np.clip(val, 0.0, 1.0))
    if "readout_bright_retention_override" in overrides:
        val = float(overrides["readout_bright_retention_override"])
        p["readout"]["bright_survival_per_atom"] = float(np.clip(val, 0.0, 1.0))
        p["readout"]["dark_survival_per_atom"] = max(p["readout"]["dark_survival_per_atom"], float(np.clip(val, 0.0, 1.0)))
    if "readout_flip_override" in overrides:
        val = float(overrides["readout_flip_override"])
        p["readout"]["flip_0_to_1"] = p["readout"]["flip_1_to_0"] = p["readout"]["symmetric_flip_rate"] = float(
            np.clip(val, 0.0, 0.5)
        )
    return p


def _pre_iqft_branches(N: int, a: int, m_count: int, n_work: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """Exact post-modexp counting-register pure branches indexed by work-register remainder b.

    By deferred measurement, measuring the work register before inverse QFT produces an exact
    convex mixture of m-qubit pure states |phi_b> with weights p_b (zero approximation).
    """
    Q = 1 << m_count
    # Compute remainder a^x mod N via exact modular multiplication permutations (no shortcut)
    w_dim = 1 << n_work
    state_idx = np.ones(Q, dtype=np.int64)
    for k in range(m_count):
        exponent = 1 << (m_count - 1 - k)
        a_pow = pow(a, exponent, N)
        if a_pow == 1:
            continue
        perm = controlled_modmul_permutation(a_pow, N, n_work)
        bit_pos = m_count - 1 - k
        ctrl_mask = ((np.arange(Q) >> bit_pos) & 1) == 1
        state_idx[ctrl_mask] = perm[state_idx[ctrl_mask]]
    unique_b = np.unique(state_idx)
    weights = []
    branches = []
    for b in unique_b:
        mask = state_idx == b
        count = int(mask.sum())
        vec = np.zeros(Q, dtype=np.complex128)
        vec[mask] = 1.0 / math.sqrt(count)
        weights.append(count / Q)
        branches.append(vec)
    weights_arr = np.asarray(weights, dtype=float)
    weights_arr /= weights_arr.sum()
    return weights_arr, branches


def _rate_record(successes: int, total: int) -> dict | None:
    if total == 0:
        return None
    stat = interval(successes, total)
    return dict(successes=successes, total=total, rate=stat["rate"], wilson95=stat["wilson95"])


def run_noisy_shor(
    N: int,
    a: int,
    m: int | None,
    noise_profile: dict,
    *,
    noise_scope: str = "full_compiled_gate_budget",
    shots: int = 1000,
    seed: int = 42,
    max_multiplier: int = 4,
    gate_budget: dict | None = None,
) -> dict:
    """Run Monte Carlo quantum-trajectory RSA5 Shor under L3/L4/L5 physics noise."""
    if noise_scope == "ideal":
        return run_ideal_shor(N, a, m, shots=shots, seed=seed, max_multiplier=max_multiplier)
    if noise_scope not in ("qft_only", "full_compiled_gate_budget"):
        raise ValueError(f"unsupported noise_scope: {noise_scope}")

    n_work, m_count = validate_shor_inputs(N, a, m)
    Q = 1 << m_count
    if gate_budget is None:
        gate_budget = compile_shor_gate_budget(
            N,
            a,
            m_count,
            cz_duration_s=noise_profile["cz_gate"]["duration_s"],
            one_q_duration_s=noise_profile["single_qubit_gate"]["duration_s"],
            readout_duration_s=noise_profile["readout"]["exposure_s"],
        )

    # Number of physical atoms participating in this noise scope
    active_atoms = (
        gate_budget["beauregard_total_qubits"]
        if noise_scope == "full_compiled_gate_budget"
        else m_count + n_work
    )

    # Precompute exact pre-IQFT branches and exact ideal reference
    weights, branches = _pre_iqft_branches(N, a, m_count, n_work)
    branch_cdf = np.cumsum(weights)
    branch_cdf[-1] = 1.0
    iqft_ops = inverse_qft_native_ops(m_count, start_qubit=0)

    # Ideal distribution for exact reference comparison
    ideal_probs = np.zeros(Q, dtype=float)
    for w, vec in zip(weights, branches, strict=True):
        ideal_probs += w * (np.abs(np.fft.fft(vec) / math.sqrt(Q)) ** 2)
    exact_ideal = distribution_metrics(ideal_probs, N, a, max_multiplier=max_multiplier)
    baseline = random_baseline_stats(N, a, m_count, max_multiplier=max_multiplier)

    # Unpack noise parameters
    p_bound_1 = noise_profile["transport"]["per_atom_initially_bound"]
    p_ret_1 = noise_profile["transport"]["per_atom_conditional_retention"]
    cz_leak = noise_profile["cz_gate"]["leakage_probability"]
    cz_pauli_15 = np.asarray(noise_profile["cz_gate"]["conditional_pauli_15"], dtype=float)
    cz_cond_err = float(cz_pauli_15.sum())
    cz_cdf = np.cumsum(cz_pauli_15) / cz_cond_err if cz_cond_err > 0 else None
    if cz_cdf is not None:
        cz_cdf[-1] = 1.0
    p_1q_y = noise_profile["single_qubit_gate"]["y_error_probability"]
    r0 = noise_profile["readout"]["dark_survival_per_atom"]
    r1 = noise_profile["readout"]["bright_survival_per_atom"]
    p01 = noise_profile["readout"]["flip_0_to_1"]
    p10 = noise_profile["readout"]["flip_1_to_0"]

    # Stage budgets for full_compiled_gate_budget
    modexp_cz_total = gate_budget["modexp_totals"]["cz_count"]
    modexp_1q_total = gate_budget["modexp_totals"]["single_qubit_count"]
    modexp_stage_surv = math.exp(modexp_cz_total * math.log1p(-cz_leak)) if cz_leak < 1.0 else (1.0 if modexp_cz_total == 0 else 0.0)
    modexp_clean_prob = (
        math.exp(
            modexp_cz_total * math.log1p(-min(cz_cond_err, 1.0 - 1e-15))
            + modexp_1q_total * math.log1p(-min(p_1q_y, 1.0 - 1e-15))
        )
        if (cz_cond_err < 1.0 and p_1q_y < 1.0)
        else (1.0 if (modexp_cz_total == 0 and modexp_1q_total == 0) else 0.0)
    )

    rng = np.random.default_rng(seed)
    counts = dict(
        transport_initially_unbound=0,
        transport_loss=0,
        gate_leakage=0,
        readout_loss=0,
        factor_found=0,
        factor_failed=0,
    )
    observed_hist = np.zeros(Q, dtype=int)
    post_cache: dict[int, dict] = {}
    attempts_rows = []
    readable = 0
    direct_order_hits = 0
    direct_factor_hits = 0
    ext_factor_hits = 0

    for shot_idx in range(1, shots + 1):
        # 1. L3 transport binding & retention across active_atoms
        if p_bound_1 < 1.0 and np.any(rng.random(active_atoms) >= p_bound_1):
            status = "transport_initially_unbound"
            counts[status] += 1
            attempts_rows.append(
                dict(attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                     direct_order_valid=0, direct_factors="", extended_factors="", terminal_status=status)
            )
            continue
        if p_ret_1 < 1.0 and np.any(rng.random(active_atoms) >= p_ret_1):
            status = "transport_loss"
            counts[status] += 1
            attempts_rows.append(
                dict(attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                     direct_order_valid=0, direct_factors="", extended_factors="", terminal_status=status)
            )
            continue

        # 2. Sample exact post-modexp branch (deferred measurement on work register)
        b_idx = int(np.searchsorted(branch_cdf, rng.random(), side="right"))
        psi = branches[b_idx].copy()

        # 3. Initial Hadamard 1Q errors on m_count qubits
        if p_1q_y > 0.0:
            flips = rng.random(m_count) < p_1q_y
            for q in np.flatnonzero(flips):
                psi = apply_1q(psi, m_count, int(q), Y_MAT)

        # 4. Modexp compiled gate-budget noise (when noise_scope == full_compiled_gate_budget)
        leaked = False
        depolarized_to_uniform = False
        if noise_scope == "full_compiled_gate_budget":
            if cz_leak > 0.0 and rng.random() >= modexp_stage_surv:
                leaked = True
            elif modexp_clean_prob < 1.0:
                if modexp_clean_prob < 1e-6:
                    # Deep circuit thoroughly scrambled into maximally mixed state
                    depolarized_to_uniform = True
                elif rng.random() >= modexp_clean_prob:
                    # Apply random Pauli faults proportional to expected fault count
                    expected_faults = max(1, int(round(modexp_cz_total * cz_cond_err + modexp_1q_total * p_1q_y)))
                    if expected_faults >= 2 * m_count:
                        depolarized_to_uniform = True
                    else:
                        for _ in range(expected_faults):
                            q = int(rng.integers(0, m_count))
                            pauli_key = ("X", "Y", "Z")[int(rng.integers(0, 3))]
                            psi = apply_1q(psi, m_count, q, PAULI_1Q[pauli_key])

        if leaked:
            status = "gate_leakage"
            counts[status] += 1
            attempts_rows.append(
                dict(attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                     direct_order_valid=0, direct_factors="", extended_factors="", terminal_status=status)
            )
            continue

        # 5. Native 1Q+CZ inverse QFT with per-gate Pauli + absorbing leakage
        if depolarized_to_uniform:
            # Still account for IQFT leakage probability across its CZ gates
            iqft_cz = gate_budget["iqft_totals"]["cz_count"]
            iqft_surv = math.exp(iqft_cz * math.log1p(-cz_leak)) if cz_leak < 1.0 else 0.0
            if cz_leak > 0.0 and rng.random() >= iqft_surv:
                leaked = True
        else:
            for op in iqft_ops:
                kind = op[0]
                if kind == "h":
                    psi = apply_1q(psi, m_count, op[1], H_MAT)
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "p":
                    psi = apply_1q(psi, m_count, op[1], phase_gate(op[2]))
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "rz":
                    psi = apply_1q(psi, m_count, op[1], rz_gate(op[2]))
                    if p_1q_y > 0.0 and rng.random() < p_1q_y:
                        psi = apply_1q(psi, m_count, op[1], Y_MAT)
                elif kind == "cz":
                    q0, q1 = op[1], op[2]
                    if cz_leak > 0.0 and rng.random() < cz_leak:
                        leaked = True
                        break
                    psi = apply_cz(psi, m_count, q0, q1)
                    if cz_cond_err > 0.0 and rng.random() < cz_cond_err:
                        p_idx = int(np.searchsorted(cz_cdf, rng.random(), side="right"))
                        label = NONIDENTITY_2Q[p_idx]
                        if label[0] != "I":
                            psi = apply_1q(psi, m_count, q0, PAULI_1Q[label[0]])
                        if label[1] != "I":
                            psi = apply_1q(psi, m_count, q1, PAULI_1Q[label[1]])
                elif kind == "gphase":
                    psi *= np.exp(1j * op[1])

        if leaked:
            status = "gate_leakage"
            counts[status] += 1
            attempts_rows.append(
                dict(attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                     direct_order_valid=0, direct_factors="", extended_factors="", terminal_status=status)
            )
            continue

        # 6. Born measurement on m_count qubits
        if depolarized_to_uniform:
            true_y = int(rng.integers(0, Q))
        else:
            probs = np.abs(psi) ** 2
            probs /= probs.sum()
            cdf = np.cumsum(probs)
            cdf[-1] = 1.0
            true_y = int(np.searchsorted(cdf, rng.random(), side="right"))

        # 7. L5 per-qubit dark/bright readout survival & asymmetric misclassification
        true_bits = [(true_y >> (m_count - 1 - q)) & 1 for q in range(m_count)]
        surv_probs = np.array([r1 if b else r0 for b in true_bits], dtype=float)
        if np.any(rng.random(m_count) >= surv_probs):
            status = "readout_loss"
            counts[status] += 1
            attempts_rows.append(
                dict(attempt=shot_idx, measured_bits="", measured_y="", convergent_r="",
                     direct_order_valid=0, direct_factors="", extended_factors="", terminal_status=status)
            )
            continue

        flip_probs = np.array([p10 if b else p01 for b in true_bits], dtype=float)
        flips = rng.random(m_count) < flip_probs
        obs_y = 0
        for b, fl in zip(true_bits, flips, strict=True):
            obs_y = (obs_y << 1) | (b ^ int(fl))

        readable += 1
        observed_hist[obs_y] += 1
        if obs_y not in post_cache:
            post_cache[obs_y] = continued_fraction_factor(obs_y, Q, N, a, max_multiplier=max_multiplier)
        post = post_cache[obs_y]
        if post["direct_order_valid"]:
            direct_order_hits += 1
        if post["direct_factors"] is not None:
            direct_factor_hits += 1
        found = post["extended_factors"] is not None
        if found:
            ext_factor_hits += 1
            status = "factor_found"
        else:
            status = "factor_failed"
        counts[status] += 1
        attempts_rows.append(
            dict(
                attempt=shot_idx,
                measured_bits=format(obs_y, f"0{m_count}b"),
                measured_y=obs_y,
                convergent_r=post["convergent_denominator"],
                direct_order_valid=int(post["direct_order_valid"]),
                direct_factors="x".join(map(str, post["direct_factors"])) if post["direct_factors"] else "",
                extended_factors="x".join(map(str, post["extended_factors"])) if post["extended_factors"] else "",
                terminal_status=status,
            )
        )

    cond_period = _rate_record(direct_order_hits, readable)
    cond_direct = _rate_record(direct_factor_hits, readable)
    cond_ext = _rate_record(ext_factor_hits, readable)
    e2e_direct = _rate_record(direct_factor_hits, shots)
    e2e_ext = _rate_record(ext_factor_hits, shots)
    est_runtime_per_attempt = (
        gate_budget["full_circuit_totals"]["estimated_beauregard_runtime_s"]
        if noise_scope == "full_compiled_gate_budget"
        else (
            gate_budget["iqft_totals"]["cz_count"] * noise_profile["cz_gate"]["duration_s"]
            + noise_profile["readout"]["exposure_s"]
        )
    )
    exp_attempts_direct = (1.0 / e2e_direct["rate"]) if e2e_direct["rate"] > 0 else None
    exp_attempts_ext = (1.0 / e2e_ext["rate"]) if e2e_ext["rate"] > 0 else None

    result = dict(
        schema="neutral_atom/shor-result-v1",
        validation="physical_validation_pending",
        scope=f"noisy_shor_{noise_scope}",
        noise_scope=noise_scope,
        modulus=N,
        base=a,
        counting_qubits=m_count,
        work_qubits=n_work,
        total_qubits=m_count + n_work,
        active_atoms_for_transport=active_atoms,
        attempts=shots,
        readable_shots=readable,
        seed=seed,
        max_multiplier=max_multiplier,
        gate_budget_summary=gate_budget["full_circuit_totals"],
        exact_ideal_theory=exact_ideal,
        random_baseline=baseline,
        terminal_counts=counts,
        conditional_period_extraction=cond_period,
        conditional_factor_success_direct=cond_direct,
        conditional_factor_success_extended=cond_ext,
        given_layout_factor_success_direct=e2e_direct,
        given_layout_factor_success_extended=e2e_ext,
        expected_attempts_to_factor_direct=exp_attempts_direct,
        expected_attempts_to_factor_extended=exp_attempts_ext,
        estimated_wall_time_per_attempt_s=est_runtime_per_attempt,
        estimated_expected_wall_time_direct_s=(
            exp_attempts_direct * est_runtime_per_attempt if exp_attempts_direct is not None else None
        ),
        assumptions=noise_profile["assumptions"],
        excluded=noise_profile["excluded"],
    )
    distribution = dict(
        schema="neutral_atom/shor-noisy-distribution-v1",
        modulus=N,
        base=a,
        counting_qubits=m_count,
        Q=Q,
        ideal_probabilities=[float(p) for p in ideal_probs],
        observed_counts=observed_hist.tolist(),
        readable_shots=readable,
    )
    return dict(
        result=result,
        distribution=distribution,
        attempts=attempts_rows,
        noise_profile=noise_profile,
        gate_budget=gate_budget,
    )


def execute_shor(
    config_path: Path | None,
    out_dir: Path,
    *,
    ideal_only: bool = False,
    physics_run: Path | None = None,
    noise_scope: str | None = None,
    base_override: int | None = None,
    shots_override: int | None = None,
    seed_override: int | None = None,
    noise_overrides: dict | None = None,
) -> dict:
    """Unified entry point for ideal or L1-L5 noisy RSA5 Shor into a fresh run directory."""
    from ....runner import atomic_publish, write_run_metadata

    cfg = (
        read(Path(config_path))
        if config_path is not None
        else dict(
            schema="neutral_atom/shor-config-v1",
            modulus=21,
            base=2,
            counting_qubits=10,
            shots=2000,
            seed=42,
            max_multiplier=4,
            noise_scope="ideal",
            physics_run=None,
            decimal_resource_modulus=10403,
        )
    )
    if base_override is not None:
        cfg["base"] = int(base_override)
    if shots_override is not None:
        cfg["shots"] = int(shots_override)
    if seed_override is not None:
        cfg["seed"] = int(seed_override)
    if physics_run is not None:
        cfg["physics_run"] = str(Path(physics_run).resolve())
    if ideal_only:
        cfg["noise_scope"] = "ideal"
        cfg["physics_run"] = None
    elif noise_scope is not None:
        cfg["noise_scope"] = noise_scope
    elif cfg.get("physics_run") and cfg.get("noise_scope", "ideal") == "ideal":
        cfg["noise_scope"] = "full_compiled_gate_budget"

    check("shor_config", cfg)
    scope = cfg.get("noise_scope", "ideal")
    if scope != "ideal" and not cfg.get("physics_run"):
        raise ValueError(f"noise_scope={scope} requires --physics-run or physics_run in config")

    out_dir = Path(out_dir)
    if out_dir.exists():
        raise FileExistsError(f"choose a fresh run directory: {out_dir}")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()

    with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
        root = Path(tmp) / "run"
        write(root / "inputs/shor_config.json", cfg)
        shor_dir = root / "L5/shor"

        decimal_n = cfg.get("decimal_resource_modulus", 10403)
        if scope == "ideal":
            payload = run_ideal_shor(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = compile_shor_gate_budget(cfg["modulus"], cfg["base"], cfg.get("counting_qubits"))
            write(shor_dir / "ideal_distribution.json", payload["distribution"])
            noise_profile = None
        else:
            source_path = Path(cfg["physics_run"])
            if not source_path.is_absolute() and config_path is not None:
                source_path = (Path(config_path).parent / source_path).resolve()
            profile = apply_noise_overrides(load_l1_l5_noise_profile(source_path), noise_overrides)
            payload = run_noisy_shor(
                N=cfg["modulus"],
                a=cfg["base"],
                m=cfg.get("counting_qubits"),
                noise_profile=profile,
                noise_scope=scope,
                shots=cfg["shots"],
                seed=cfg["seed"],
                max_multiplier=cfg.get("max_multiplier", 4),
            )
            gate_budget = payload["gate_budget"]
            noise_profile = payload["noise_profile"]
            write(shor_dir / "noise_profile.json", noise_profile)
            write(shor_dir / "noisy_distribution.json", payload["distribution"])

        resources = dict(
            rsa5_compiled=gate_budget,
            decimal_5digit_estimate=estimate_shor_resources(decimal_n),
        )
        write(root / "resource_estimate.json", resources)
        write(shor_dir / "result.json", payload["result"])
        table(shor_dir / "attempts.csv", list(payload["attempts"][0]), payload["attempts"])

        report = dict(
            status="completed",
            validation="physical_validation_pending",
            scope=payload["result"]["scope"],
            shor=payload["result"],
            resource_estimate=dict(
                rsa5_full_cz=gate_budget["full_circuit_totals"]["cz_count"],
                rsa5_beauregard_qubits=gate_budget["beauregard_total_qubits"],
                decimal_5digit_modulus=decimal_n,
                decimal_5digit_beauregard_qubits=resources["decimal_5digit_estimate"]["beauregard_qubits"],
                decimal_5digit_estimated_cz=resources["decimal_5digit_estimate"]["estimated_native_cz_upper_bound"],
            ),
        )
        if noise_profile is not None:
            report["noise_profile"] = noise_profile
        write(root / "report.json", report)
        write_run_metadata(root, start, cfg["seed"])
        atomic_publish(root, out_dir)
    return report
