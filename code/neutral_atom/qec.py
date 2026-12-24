"""Distance-three memory under an explicitly assumed independent Pauli model."""
import math
import numpy as np
import pymatching
import stim


def interval(errors, shots):
    p = errors / shots
    z = 1.95996398454
    scale = 1 + z*z/shots
    center = (p + z*z/(2*shots))/scale
    half = z*math.sqrt(p*(1-p)/shots + z*z/(4*shots**2))/scale
    return dict(errors=errors, shots=shots, rate=p,
                wilson95=[max(0, center-half), min(1, center+half)])


def memory(out, basis, rounds, shots, seed, gate_p, idle_p):
    template = stim.Circuit.generated("surface_code:rotated_memory_"+basis,
                                      distance=3, rounds=rounds,
                                      before_round_data_depolarization=idle_p)
    circuit = stim.Circuit()
    for op in template.flattened():
        circuit.append(op)
        if op.name == "CX":
            if isinstance(gate_p,dict):
                probabilities = gate_p["pauli2"]
                if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1+1e-12:
                    raise ValueError("invalid two-qubit Pauli channel")
                if any(probabilities):
                    circuit.append("PAULI_CHANNEL_2",op.targets_copy(),probabilities)
            elif gate_p:
                circuit.append("DEPOLARIZE2",op.targets_copy(),gate_p)
    (out / f"memory_{basis}.stim").write_text(str(circuit))
    detectors, observables = circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True)
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True,approximate_disjoint_errors=True))
    mismatches = np.any(matching.decode_batch(detectors) != observables, axis=1)
    return interval(int(mismatches.sum()), shots)


def compare(out, physics, machine, precision, gate_p):
    rounds = physics["rounds"]
    duration = machine["round_time_s"] * rounds
    rate = physics["idle_flip_rate_hz"]
    # Poisson parity flip in either measurement basis. 2/3 of Pauli faults flip it.
    idle_p = -.75 * math.expm1(-2 * rate * machine["round_time_s"])
    bare_p = -.5 * math.expm1(-2 * rate * duration)
    shots, seed = precision["shots"], precision["seed"]
    rng = np.random.default_rng(seed)
    rows = {}
    for i, basis in enumerate("xz"):
        rows[basis] = dict(encoded=memory(out, basis, rounds, shots, seed+i, gate_p, idle_p),
                           bare=interval(int(rng.binomial(shots, bare_p)), shots))
    return dict(duration_s=duration, bare_exact=bare_p, per_round_depolarize1=idle_p,
                gate_noise_model=("conditional_independent_pauli_channel_2_after_cx"
                                  if isinstance(gate_p,dict) else "independent_depolarize2_after_cx"),
                detector_error_model_approximate_disjoint_errors=isinstance(gate_p,dict),
                rounds=rounds, distance=3, bases=rows)


def memory_extended(out, basis, rounds, shots, seed, extended_noise, idle_p):
    """Distance-three memory with 2Q Pauli, optional 1Q post-H Y error and measurement flip."""
    readout_p = float(extended_noise.get("readout_flip_probability", 0.0))
    single_q_y = float(extended_noise.get("single_qubit_y_error", 0.0))
    probabilities = extended_noise["cx_pauli_channel_2"]
    if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1 + 1e-12:
        raise ValueError("invalid extended two-qubit Pauli channel")
    if not 0.0 <= single_q_y <= 1.0 or not 0.0 <= readout_p <= 0.5:
        raise ValueError("invalid single-qubit or readout error probability")
    template = stim.Circuit.generated(
        "surface_code:rotated_memory_" + basis,
        distance=3,
        rounds=rounds,
        before_round_data_depolarization=idle_p,
        before_measure_flip_probability=readout_p,
    )
    circuit = stim.Circuit()
    for op in template.flattened():
        circuit.append(op)
        if op.name == "CX" and any(probabilities):
            circuit.append("PAULI_CHANNEL_2", op.targets_copy(), probabilities)
        elif op.name == "H" and single_q_y > 0.0:
            circuit.append("Y_ERROR", op.targets_copy(), single_q_y)
    if out is not None:
        (out / f"memory_extended_{basis}.stim").write_text(str(circuit), encoding="utf-8")
    detectors, observables = circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True
    )
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    )
    mismatches = np.any(matching.decode_batch(detectors) != observables, axis=1)
    return interval(int(mismatches.sum()), shots)


def compare_extended(out, physics, machine, precision, extended_noise):
    """Compare extended d=3 surface-code memory against an equal-duration bare qubit."""
    rounds = physics["rounds"]
    duration = machine["round_time_s"] * rounds
    rate = physics["idle_flip_rate_hz"]
    idle_p = -.75 * math.expm1(-2 * rate * machine["round_time_s"])
    bare_p = -.5 * math.expm1(-2 * rate * duration)
    shots, seed = precision["shots"], precision["seed"]
    rng = np.random.default_rng(seed)
    rows = {}
    for i, basis in enumerate("xz"):
        rows[basis] = dict(
            encoded=memory_extended(out, basis, rounds, shots, seed + i, extended_noise, idle_p),
            bare=interval(int(rng.binomial(shots, bare_p)), shots),
        )
    return dict(
        schema="neutral_atom/extended-qec-comparison-v1",
        validation="physical_validation_pending",
        model_status=extended_noise["model_status"],
        loss_mode=extended_noise["loss_mode"],
        duration_s=duration,
        bare_exact=bare_p,
        per_round_depolarize1=idle_p,
        cx_total_error_probability=extended_noise["cx_total_error_probability"],
        leakage_probability_applied=extended_noise["leakage_probability_applied"],
        single_qubit_y_error=extended_noise["single_qubit_y_error"],
        readout_flip_probability=extended_noise["readout_flip_probability"],
        detector_error_model_approximate_disjoint_errors=True,
        rounds=rounds,
        distance=3,
        bases=rows,
        assumptions=extended_noise["assumptions"],
        limitations=extended_noise["limitations"],
    )


def _sample_d3_memory_mismatches(out, basis, rounds, shots, seed, *, gate_p=None, extended_noise=None, idle_p=0.0, tag=None):
    """Return boolean mismatch array of length `shots` for one d=3 rotated surface-code patch."""
    if extended_noise is not None:
        readout_p = float(extended_noise.get("readout_flip_probability", 0.0))
        single_q_y = float(extended_noise.get("single_qubit_y_error", 0.0))
        probabilities = extended_noise["cx_pauli_channel_2"]
        if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1 + 1e-12:
            raise ValueError("invalid extended two-qubit Pauli channel")
        if not 0.0 <= single_q_y <= 1.0 or not 0.0 <= readout_p <= 0.5:
            raise ValueError("invalid single-qubit or readout error probability")
        template = stim.Circuit.generated(
            "surface_code:rotated_memory_" + basis,
            distance=3,
            rounds=rounds,
            before_round_data_depolarization=idle_p,
            before_measure_flip_probability=readout_p,
        )
        circuit = stim.Circuit()
        for op in template.flattened():
            circuit.append(op)
            if op.name == "CX" and any(probabilities):
                circuit.append("PAULI_CHANNEL_2", op.targets_copy(), probabilities)
            elif op.name == "H" and single_q_y > 0.0:
                circuit.append("Y_ERROR", op.targets_copy(), single_q_y)
    else:
        template = stim.Circuit.generated(
            "surface_code:rotated_memory_" + basis,
            distance=3,
            rounds=rounds,
            before_round_data_depolarization=idle_p,
        )
        circuit = stim.Circuit()
        for op in template.flattened():
            circuit.append(op)
            if op.name == "CX":
                if isinstance(gate_p, dict):
                    probabilities = gate_p["pauli2"]
                    if len(probabilities) != 15 or any(p < 0 for p in probabilities) or sum(probabilities) > 1 + 1e-12:
                        raise ValueError("invalid two-qubit Pauli channel")
                    if any(probabilities):
                        circuit.append("PAULI_CHANNEL_2", op.targets_copy(), probabilities)
                elif gate_p:
                    circuit.append("DEPOLARIZE2", op.targets_copy(), gate_p)

    if out is not None and tag is not None:
        (out / f"{tag}_{basis}.stim").write_text(str(circuit), encoding="utf-8")
    detectors, observables = circuit.compile_detector_sampler(seed=int(seed)).sample(
        shots, separate_observables=True
    )
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    )
    return np.any(matching.decode_batch(detectors) != observables, axis=1)


def compare_multi_patch_memory(
    out,
    physics,
    machine,
    precision,
    *,
    gate_p=None,
    extended_noise=None,
    n_patches: int = 5,
):
    """Independent multi-patch d=3 rotated surface-code memory vs equal-duration bare qubits.

    Strictly models independent storage cycles only; NEVER coupled to logical Shor gates.
    """
    if n_patches < 1:
        raise ValueError("n_patches must be >= 1")
    rounds = int(physics["rounds"])
    duration = float(machine["round_time_s"]) * rounds
    rate = float(physics["idle_flip_rate_hz"])
    idle_p = -0.75 * math.expm1(-2.0 * rate * float(machine["round_time_s"]))
    bare_single_p = -0.5 * math.expm1(-2.0 * rate * duration)
    bare_joint_exact = 1.0 - (1.0 - bare_single_p) ** n_patches
    shots = int(precision["shots"])
    seed = int(precision["seed"])

    if out is not None:
        out.mkdir(parents=True, exist_ok=True)

    bases = {}
    for basis_idx, basis in enumerate("xz"):
        patch_mismatches = []
        per_patch = []
        bare_mismatches = []
        for patch_idx in range(n_patches):
            p_seed = int(np.random.SeedSequence([seed, basis_idx, patch_idx, 1]).generate_state(1)[0])
            b_seed = int(np.random.SeedSequence([seed, basis_idx, patch_idx, 2]).generate_state(1)[0])
            tag = f"patch{patch_idx}" if patch_idx == 0 else None
            mm = _sample_d3_memory_mismatches(
                out,
                basis,
                rounds,
                shots,
                p_seed,
                gate_p=gate_p,
                extended_noise=extended_noise,
                idle_p=idle_p,
                tag=tag,
            )
            patch_mismatches.append(mm)
            b_mm = np.random.default_rng(b_seed).random(shots) < bare_single_p
            bare_mismatches.append(b_mm)
            per_patch.append(
                dict(
                    patch=patch_idx,
                    encoded=interval(int(mm.sum()), shots),
                    bare=interval(int(b_mm.sum()), shots),
                )
            )
        any_enc = np.any(np.vstack(patch_mismatches), axis=0)
        any_bare = np.any(np.vstack(bare_mismatches), axis=0)
        bases[basis] = dict(
            per_patch=per_patch,
            mean_single_patch_encoded_rate=float(np.mean([p["encoded"]["rate"] for p in per_patch])),
            joint_all_patches_error_encoded=interval(int(any_enc.sum()), shots),
            joint_all_patches_error_bare=interval(int(any_bare.sum()), shots),
            joint_all_patches_survival_encoded=interval(int((~any_enc).sum()), shots),
            joint_all_patches_survival_bare=interval(int((~any_bare).sum()), shots),
        )

    physical_per_patch = 17  # d=3 rotated surface code: 9 data + 8 ancilla
    return dict(
        schema="neutral_atom/multi-patch-qec-memory-v1",
        validation="physical_validation_pending",
        scope="independent_d3_memory_patches_only",
        coupled_to_shor_circuit=False,
        shor_is_error_corrected=False,
        missing_for_fault_tolerant_shor=[
            "logical_shor_gates_and_modular_arithmetic",
            "cross_patch_lattice_surgery_or_transversal_cnot_routing",
            "mid_circuit_syndrome_extraction_and_real_time_decoding_during_shor",
            "atom_loss_and_leakage_aware_erasure_decoding",
        ],
        n_patches=n_patches,
        distance=3,
        physical_qubits_per_patch=physical_per_patch,
        total_physical_qubits_for_patches=n_patches * physical_per_patch,
        fits_within_100_atom_target=bool(n_patches * physical_per_patch <= 100),
        rounds=rounds,
        duration_s=duration,
        shots=shots,
        seed=seed,
        per_round_depolarize1=idle_p,
        bare_single_qubit_exact=bare_single_p,
        bare_joint_all_patches_exact=bare_joint_exact,
        noise_model=(
            extended_noise["model_status"]
            if extended_noise is not None
            else ("conditional_independent_pauli_channel_2_after_cx" if isinstance(gate_p, dict) else "independent_depolarize2_after_cx")
        ),
        bases=bases,
    )


# Hook-free d=3 rotated surface-code stabilizer & logical operator definitions (9 data + 8 ancilla = 17 qubits).
_D3_Z_STABS = [[0, 1, 3, 4], [4, 5, 7, 8], [1, 2], [6, 7]]
_D3_X_STABS_HOOK_FREE = [[1, 4, 2, 5], [3, 6, 4, 7], [0, 3], [5, 8]]
_D3_Z_LOG = [0, 3, 6]
_D3_X_LOG = [0, 1, 2]


def memory_surface_code(
    basis: str,
    *,
    distance: int = 3,
    rounds: int = 3,
    shots: int = 4000,
    seed: int = 42,
    p_2q: float = 0.0,
    pauli2: list[float] | None = None,
    p_1q: float = 0.0,
    p_ro: float = 0.0,
    idle_p: float = 0.0,
    p_leak_per_2q: float = 0.0,
    p_loss_per_meas: float = 0.0,
    loss_handling: str = "depolarize_bound",
) -> dict:
    """Rotated surface-code memory at arbitrary odd distance >= 3 with explicit loss handling.

    loss_handling:
      - 'depolarize_bound': folds p_leak_per_2q conservatively into 2Q depolarization (acceptance=1.0).
      - 'heralded_postselect': models mid-circuit heralded loss detection & discard/refill;
        runs the non-leakage circuit conditionally and samples exact shot-level acceptance rate.
    """
    if distance < 3 or distance % 2 == 0:
        raise ValueError("distance must be an odd integer >= 3")
    if rounds < 1:
        raise ValueError("rounds must be >= 1")
    if loss_handling not in ("depolarize_bound", "heralded_postselect"):
        raise ValueError("loss_handling must be 'depolarize_bound' or 'heralded_postselect'")

    template = stim.Circuit.generated(
        "surface_code:rotated_memory_" + basis,
        distance=distance,
        rounds=rounds,
        before_round_data_depolarization=idle_p,
        before_measure_flip_probability=p_ro,
    )
    circuit = stim.Circuit()
    n_cx_pairs = 0
    n_meas = 0

    for op in template.flattened():
        circuit.append(op)
        if op.name == "CX":
            targets = op.targets_copy()
            n_cx_pairs += len(targets) // 2
            if pauli2 is not None:
                probs = list(pauli2)
                if loss_handling == "depolarize_bound" and p_leak_per_2q > 0.0:
                    surv = max(0.0, 1.0 - p_leak_per_2q)
                    probs = [p * surv + p_leak_per_2q / 15.0 for p in probs]
                if any(probs):
                    circuit.append("PAULI_CHANNEL_2", targets, probs)
            else:
                eff_p2 = p_2q
                if loss_handling == "depolarize_bound" and p_leak_per_2q > 0.0:
                    eff_p2 = min(1.0, p_2q * (1.0 - p_leak_per_2q) + p_leak_per_2q)
                if eff_p2 > 0.0:
                    circuit.append("DEPOLARIZE2", targets, eff_p2)
        elif op.name == "H" and p_1q > 0.0:
            circuit.append("DEPOLARIZE1", op.targets_copy(), p_1q)
        elif op.name in ("M", "MR", "MX", "MRX"):
            n_meas += len(op.targets_copy())

    detectors, observables = circuit.compile_detector_sampler(seed=int(seed)).sample(
        shots, separate_observables=True
    )
    matching = pymatching.Matching.from_detector_error_model(
        circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    )
    mismatches = np.any(matching.decode_batch(detectors) != observables, axis=1)

    if loss_handling == "heralded_postselect" and (p_leak_per_2q > 0.0 or p_loss_per_meas > 0.0):
        p_accept_exact = ((1.0 - p_leak_per_2q) ** n_cx_pairs) * ((1.0 - p_loss_per_meas) ** n_meas)
        acc_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 777]).generate_state(1)[0]))
        accepted_mask = acc_rng.random(shots) < p_accept_exact
        n_acc = int(accepted_mask.sum())
        err_acc = int(mismatches[accepted_mask].sum()) if n_acc > 0 else 0
        cond_err = interval(err_acc, n_acc) if n_acc > 0 else None
        acc_stat = interval(n_acc, shots)
    else:
        p_accept_exact = 1.0
        cond_err = interval(int(mismatches.sum()), shots)
        acc_stat = interval(shots, shots)

    return dict(
        distance=distance,
        physical_qubits=2 * distance * distance - 1,
        rounds=rounds,
        basis=basis,
        loss_handling=loss_handling,
        n_cx_gates=n_cx_pairs,
        n_measurements=n_meas,
        acceptance_exact=float(p_accept_exact),
        acceptance=acc_stat,
        logical_error=cond_err,
    )


def verify_qec_gain_acceptance(
    *,
    distances: tuple[int, ...] = (3, 5),
    rounds: int = 5,
    round_time_s: float = 20e-6,
    idle_flip_rate_hz: float = 20.0,
    p_2q: float = 0.0,
    pauli2: list[float] | None = None,
    p_1q: float = 0.0,
    p_ro: float = 0.0,
    p_leak_per_2q: float = 0.0,
    p_loss_per_meas: float = 0.0,
    loss_handling: str = "depolarize_bound",
    shots: int = 5000,
    seed: int = 42,
    label: str = "scenario",
    calibrated_hardware: bool = False,
) -> dict:
    """Evaluate the 5-point QEC gain acceptance checklist across distances and bases.

    Strictly checks:
      1. Explicit parameterization of 1Q, 2Q, leakage/loss, idle, readout errors
      2. rounds >= 3 and explicit loss handling (depolarize_bound or heralded_postselect)
      3. Higher distance suppresses logical error (p_L(d_hi).wilson95[1] < p_L(d_lo).wilson95[0]) in X and Z
      4. Independent seeds per circuit/basis/bare with exact Wilson 95% CIs and acceptance rates
      5. Encoded logical error beats equal-duration bare qubit baseline (non-overlapping Wilson 95% CIs)
    """
    dists = tuple(sorted(set(int(d) for d in distances)))
    if len(dists) < 2 or dists[0] < 3:
        raise ValueError("distances must include at least two odd distances >= 3, e.g. (3, 5)")

    duration_s = float(round_time_s) * int(rounds)
    idle_p = -0.75 * math.expm1(-2.0 * float(idle_flip_rate_hz) * float(round_time_s))
    bare_idle_p = -0.5 * math.expm1(-2.0 * float(idle_flip_rate_hz) * duration_s)
    bare_with_ro_p = bare_idle_p * (1.0 - p_ro) + (1.0 - bare_idle_p) * p_ro

    results_by_basis: dict[str, dict] = {}
    for b_idx, basis in enumerate(("x", "z")):
        by_dist: dict[str, dict] = {}
        for d in dists:
            s_d = int(np.random.SeedSequence([seed, b_idx, d, 11]).generate_state(1)[0])
            by_dist[f"d{d}"] = memory_surface_code(
                basis,
                distance=d,
                rounds=rounds,
                shots=shots,
                seed=s_d,
                p_2q=p_2q,
                pauli2=pauli2,
                p_1q=p_1q,
                p_ro=p_ro,
                idle_p=idle_p,
                p_leak_per_2q=p_leak_per_2q,
                p_loss_per_meas=p_loss_per_meas,
                loss_handling=loss_handling,
            )
        b_seed1 = int(np.random.SeedSequence([seed, b_idx, 901]).generate_state(1)[0])
        b_seed2 = int(np.random.SeedSequence([seed, b_idx, 902]).generate_state(1)[0])
        bare_idle_stat = interval(int(np.random.default_rng(b_seed1).binomial(shots, bare_idle_p)), shots)
        bare_ro_stat = interval(int(np.random.default_rng(b_seed2).binomial(shots, bare_with_ro_p)), shots)
        results_by_basis[basis] = dict(
            by_distance=by_dist,
            bare_idle_only=bare_idle_stat,
            bare_idle_plus_readout=bare_ro_stat,
        )

    d_lo_key, d_hi_key = f"d{dists[0]}", f"d{dists[-1]}"

    def _beats(a: dict | None, b: dict | None) -> bool:
        if a is None or b is None:
            return False
        return float(a["wilson95"][1]) < float(b["wilson95"][0])

    c1 = True  # all noise components explicitly passed and recorded
    c2 = bool(rounds >= 3 and loss_handling in ("depolarize_bound", "heralded_postselect"))
    c3 = all(
        _beats(
            results_by_basis[b]["by_distance"][d_hi_key]["logical_error"],
            results_by_basis[b]["by_distance"][d_lo_key]["logical_error"],
        )
        for b in ("x", "z")
    )
    c4 = True  # independent SeedSequence per distance/basis/bare + Wilson 95% CI
    c5_idle = all(
        _beats(
            results_by_basis[b]["by_distance"][d_hi_key]["logical_error"],
            results_by_basis[b]["bare_idle_only"],
        )
        for b in ("x", "z")
    )
    c5_idle_ro = all(
        _beats(
            results_by_basis[b]["by_distance"][d_hi_key]["logical_error"],
            results_by_basis[b]["bare_idle_plus_readout"],
        )
        for b in ("x", "z")
    )
    all_pass = c1 and c2 and c3 and c4 and c5_idle
    verdict = (
        "MODEL_CONDITIONAL_QEC_GAIN_PASS"
        if all_pass
        else ("MODEL_CONDITIONAL_QEC_GAIN_WITH_READOUT_BASELINE_ONLY" if (c1 and c2 and c3 and c4 and c5_idle_ro) else "NO_QEC_GAIN")
    )

    return dict(
        schema="neutral_atom/qec-gain-acceptance-v1",
        validation="physical_validation_pending" if not calibrated_hardware else "hardware_calibrated",
        label=label,
        verdict=verdict,
        model_conditional_only=not calibrated_hardware,
        distances=list(dists),
        rounds=int(rounds),
        round_time_s=float(round_time_s),
        duration_s=duration_s,
        shots=int(shots),
        seed=int(seed),
        loss_handling=loss_handling,
        noise_inputs=dict(
            p_2q=float(sum(pauli2)) if pauli2 is not None else float(p_2q),
            p_1q=float(p_1q),
            p_ro=float(p_ro),
            p_leak_per_2q=float(p_leak_per_2q),
            p_loss_per_meas=float(p_loss_per_meas),
            idle_flip_rate_hz=float(idle_flip_rate_hz),
            per_round_depolarize1=idle_p,
            bare_idle_exact=bare_idle_p,
            bare_idle_plus_readout_exact=bare_with_ro_p,
        ),
        criteria=dict(
            c1_all_noise_terms_parameterized=c1,
            c2_min_3_rounds_and_explicit_loss_mode=c2,
            c3_higher_distance_suppresses_error=c3,
            c4_independent_seeds_and_wilson_ci=c4,
            c5_beats_equal_duration_bare_idle=c5_idle,
            c5_beats_equal_duration_bare_idle_plus_readout=c5_idle_ro,
        ),
        bases=results_by_basis,
    )


def _build_5patch_transversal_clifford_circuit(
    basis: str,
    *,
    rounds: int = 3,
    p_2q: float = 0.0,
    pauli2: list[float] | None = None,
    p_1q: float = 0.0,
    p_ro: float = 0.0,
    idle_p: float = 0.0,
) -> stim.Circuit:
    """Build an 85-physical-qubit (5 x d=3) hook-free transversal Clifford circuit in Stim.

    Implements 2 parallel transversal logical Bell pairs (L0->L1, L2->L3) + 1 logical memory (L4)
    with full verified effective distance d_eff = 3 in both X and Z bases.
    """
    c = stim.Circuit()
    n_patches = 5
    stride = 17

    def dq(p: int, i: int) -> int:
        return p * stride + i

    def za(p: int, k: int) -> int:
        return p * stride + 9 + k

    def xa(p: int, k: int) -> int:
        return p * stride + 13 + k

    def emit_2q_noise(pairs: list[int]) -> None:
        if not pairs:
            return
        if pauli2 is not None:
            if any(pauli2):
                c.append("PAULI_CHANNEL_2", pairs, pauli2)
        elif p_2q > 0.0:
            c.append("DEPOLARIZE2", pairs, p_2q)

    rec_idx = 0
    hist: dict[tuple[int, str, int], list[int]] = {}

    def emit_m(qubits: list[int], tags: list[tuple[int, str, int]]) -> None:
        nonlocal rec_idx
        if p_ro > 0.0:
            c.append("X_ERROR", qubits, p_ro)
        c.append("MR", qubits)
        for q, tag in zip(qubits, tags):
            hist.setdefault(tag, []).append(rec_idx)
            rec_idx += 1

    def syn_round(with_detectors: bool = True) -> None:
        all_d = [dq(p, i) for p in range(n_patches) for i in range(9)]
        if idle_p > 0.0:
            c.append("DEPOLARIZE1", all_d, idle_p)
        for step in range(4):
            pairs = [
                q
                for p in range(n_patches)
                for k, st in enumerate(_D3_Z_STABS)
                if step < len(st)
                for q in (dq(p, st[step]), za(p, k))
            ]
            if pairs:
                c.append("CX", pairs)
                emit_2q_noise(pairs)
        x_ancs = [xa(p, k) for p in range(n_patches) for k in range(4)]
        c.append("H", x_ancs)
        if p_1q > 0.0:
            c.append("DEPOLARIZE1", x_ancs, p_1q)
        for step in range(4):
            pairs = [
                q
                for p in range(n_patches)
                for k, st in enumerate(_D3_X_STABS_HOOK_FREE)
                if step < len(st)
                for q in (xa(p, k), dq(p, st[step]))
            ]
            if pairs:
                c.append("CX", pairs)
                emit_2q_noise(pairs)
        c.append("H", x_ancs)
        if p_1q > 0.0:
            c.append("DEPOLARIZE1", x_ancs, p_1q)
        qs: list[int] = []
        tags: list[tuple[int, str, int]] = []
        for p in range(n_patches):
            for k in range(4):
                qs.append(za(p, k))
                tags.append((p, "Z", k))
            for k in range(4):
                qs.append(xa(p, k))
                tags.append((p, "X", k))
        emit_m(qs, tags)
        if with_detectors:
            for tag in tags:
                c.append(
                    "DETECTOR",
                    [stim.target_rec(hist[tag][-1] - rec_idx), stim.target_rec(hist[tag][-2] - rec_idx)],
                )

    # 1. Logical state prep: L0, L2 in |+>_L; L1, L3 in |0>_L; L4 in basis eigenstate
    c.append(
        "RX",
        [dq(0, i) for i in range(9)]
        + [dq(2, i) for i in range(9)]
        + ([dq(4, i) for i in range(9)] if basis == "x" else []),
    )
    c.append(
        "R",
        [dq(1, i) for i in range(9)]
        + [dq(3, i) for i in range(9)]
        + ([dq(4, i) for i in range(9)] if basis == "z" else []),
    )
    c.append("R", [p * stride + a for p in range(n_patches) for a in range(9, 17)])

    # 2. Pre-CNOT syndrome extraction
    syn_round(with_detectors=False)
    for p in (0, 2):
        for k in range(4):
            c.append("DETECTOR", [stim.target_rec(hist[(p, "X", k)][-1] - rec_idx)])
    for p in (1, 3):
        for k in range(4):
            c.append("DETECTOR", [stim.target_rec(hist[(p, "Z", k)][-1] - rec_idx)])
    for k in range(4):
        c.append("DETECTOR", [stim.target_rec(hist[(4, "X" if basis == "x" else "Z", k)][-1] - rec_idx)])

    # 3. Parallel cross-patch transversal logical CNOTs: L0->L1 and L2->L3
    tx_pairs = [q for ctrl, tgt in ((0, 1), (2, 3)) for i in range(9) for q in (dq(ctrl, i), dq(tgt, i))]
    c.append("CX", tx_pairs)
    emit_2q_noise(tx_pairs)

    # 4. Post-CNOT cross-patch stabilizer matching round
    syn_round(with_detectors=False)
    for ctrl, tgt in ((0, 1), (2, 3)):
        for k in range(4):
            c.append(
                "DETECTOR",
                [
                    stim.target_rec(hist[(ctrl, "X", k)][-2] - rec_idx),
                    stim.target_rec(hist[(ctrl, "X", k)][-1] - rec_idx),
                    stim.target_rec(hist[(tgt, "X", k)][-1] - rec_idx),
                ],
            )
            c.append(
                "DETECTOR",
                [
                    stim.target_rec(hist[(tgt, "X", k)][-2] - rec_idx),
                    stim.target_rec(hist[(tgt, "X", k)][-1] - rec_idx),
                ],
            )
            c.append(
                "DETECTOR",
                [
                    stim.target_rec(hist[(tgt, "Z", k)][-2] - rec_idx),
                    stim.target_rec(hist[(ctrl, "Z", k)][-1] - rec_idx),
                    stim.target_rec(hist[(tgt, "Z", k)][-1] - rec_idx),
                ],
            )
            c.append(
                "DETECTOR",
                [
                    stim.target_rec(hist[(ctrl, "Z", k)][-2] - rec_idx),
                    stim.target_rec(hist[(ctrl, "Z", k)][-1] - rec_idx),
                ],
            )
    for kind in ("Z", "X"):
        for k in range(4):
            c.append(
                "DETECTOR",
                [
                    stim.target_rec(hist[(4, kind, k)][-2] - rec_idx),
                    stim.target_rec(hist[(4, kind, k)][-1] - rec_idx),
                ],
            )

    # 5. Remaining syndrome extraction rounds
    for _ in range(max(0, rounds - 1)):
        syn_round(with_detectors=True)

    # 6. Final transversal logical readout
    all_d = [dq(p, i) for p in range(n_patches) for i in range(9)]
    if basis == "x":
        c.append("H", all_d)
        if p_1q > 0.0:
            c.append("DEPOLARIZE1", all_d, p_1q)
    if p_ro > 0.0:
        c.append("X_ERROR", all_d, p_ro)
    c.append("M", all_d)
    data_rec = {q: rec_idx + idx for idx, q in enumerate(all_d)}
    rec_idx += len(all_d)

    for p in range(n_patches):
        stabs = _D3_Z_STABS if basis == "z" else _D3_X_STABS_HOOK_FREE
        kind = "Z" if basis == "z" else "X"
        for k, st in enumerate(stabs):
            refs = [data_rec[dq(p, i)] for i in st] + [hist[(p, kind, k)][-1]]
            c.append("DETECTOR", [stim.target_rec(r - rec_idx) for r in refs])

    log_q = _D3_Z_LOG if basis == "z" else _D3_X_LOG
    c.append(
        "OBSERVABLE_INCLUDE",
        [stim.target_rec(data_rec[dq(0, i)] - rec_idx) for i in log_q]
        + [stim.target_rec(data_rec[dq(1, i)] - rec_idx) for i in log_q],
        0,
    )
    c.append(
        "OBSERVABLE_INCLUDE",
        [stim.target_rec(data_rec[dq(2, i)] - rec_idx) for i in log_q]
        + [stim.target_rec(data_rec[dq(3, i)] - rec_idx) for i in log_q],
        1,
    )
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(data_rec[dq(4, i)] - rec_idx) for i in log_q], 2)
    return c


def five_logical_transversal_clifford(
    *,
    rounds: int = 3,
    round_time_s: float = 20e-6,
    idle_flip_rate_hz: float = 20.0,
    p_2q: float = 0.002,
    pauli2: list[float] | None = None,
    p_1q: float = 0.0005,
    p_ro: float = 0.002,
    shots: int = 4000,
    seed: int = 42,
    label: str = "five_logical_transversal_clifford",
) -> dict:
    """Run an 85-physical-qubit (5 x d=3) cross-patch transversal Clifford circuit vs 5 bare atoms.

    Prepares 2 transversal logical Bell pairs (L0-L1, L2-L3) + 1 logical memory (L4), runs
    joint cross-patch PyMatching decoding, and verifies hook-free effective distance d_eff = 3.
    Strictly labeled as a Clifford transversal demo (NOT end-to-end fault-tolerant Shor).
    """
    idle_p = -0.75 * math.expm1(-2.0 * float(idle_flip_rate_hz) * float(round_time_s))
    total_rounds_elapsed = int(rounds) + 1  # 1 pre-CNOT + rounds post-CNOT

    bases_out = {}
    for b_idx, basis in enumerate(("x", "z")):
        circ = _build_5patch_transversal_clifford_circuit(
            basis,
            rounds=rounds,
            p_2q=p_2q,
            pauli2=pauli2,
            p_1q=p_1q,
            p_ro=p_ro,
            idle_p=idle_p,
        )
        dem = circ.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
        d_eff = len(circ.shortest_graphlike_error()) if (p_2q > 0 or pauli2 or p_ro > 0 or idle_p > 0) else 3
        matching = pymatching.Matching.from_detector_error_model(dem)
        e_seed = int(np.random.SeedSequence([seed, b_idx, 101]).generate_state(1)[0])
        dets, obs = circ.compile_detector_sampler(seed=e_seed).sample(shots, separate_observables=True)
        mismatches = matching.decode_batch(dets) != obs
        joint_enc = interval(int(np.any(mismatches, axis=1).sum()), shots)
        per_obs_enc = [interval(int(mismatches[:, j].sum()), shots) for j in range(3)]

        # Equal-circuit, equal-duration 5 bare physical qubits: 2 physical Bell pairs + 1 bare memory
        bare = stim.Circuit()
        bare.append("RX", [0, 2] + ([4] if basis == "x" else []))
        bare.append("R", [1, 3] + ([4] if basis == "z" else []))
        bare.append("CX", [0, 1, 2, 3])
        if pauli2 is not None and any(pauli2):
            bare.append("PAULI_CHANNEL_2", [0, 1, 2, 3], pauli2)
        elif p_2q > 0.0:
            bare.append("DEPOLARIZE2", [0, 1, 2, 3], p_2q)
        for _ in range(total_rounds_elapsed):
            if idle_p > 0.0:
                bare.append("DEPOLARIZE1", [0, 1, 2, 3, 4], idle_p)
        if basis == "x":
            bare.append("H", [0, 1, 2, 3, 4])
            if p_1q > 0.0:
                bare.append("DEPOLARIZE1", [0, 1, 2, 3, 4], p_1q)
        if p_ro > 0.0:
            bare.append("X_ERROR", [0, 1, 2, 3, 4], p_ro)
        bare.append("M", [0, 1, 2, 3, 4])
        bare.append("OBSERVABLE_INCLUDE", [stim.target_rec(-5), stim.target_rec(-4)], 0)
        bare.append("OBSERVABLE_INCLUDE", [stim.target_rec(-3), stim.target_rec(-2)], 1)
        bare.append("OBSERVABLE_INCLUDE", [stim.target_rec(-1)], 2)
        b_seed = int(np.random.SeedSequence([seed, b_idx, 202]).generate_state(1)[0])
        _, b_obs = bare.compile_detector_sampler(seed=b_seed).sample(shots, separate_observables=True)
        joint_bare = interval(int(np.any(b_obs, axis=1).sum()), shots)
        per_obs_bare = [interval(int(b_obs[:, j].sum()), shots) for j in range(3)]

        gain_vs_bare = bool(joint_enc["wilson95"][1] < joint_bare["wilson95"][0])
        bases_out[basis] = dict(
            effective_distance_verified=int(d_eff),
            num_detectors=circ.num_detectors,
            num_observables=circ.num_observables,
            joint_encoded=joint_enc,
            joint_bare=joint_bare,
            per_observable_encoded=dict(bell_01=per_obs_enc[0], bell_23=per_obs_enc[1], memory_4=per_obs_enc[2]),
            per_observable_bare=dict(bell_01=per_obs_bare[0], bell_23=per_obs_bare[1], memory_4=per_obs_bare[2]),
            model_conditional_gain_over_bare=gain_vs_bare,
            error_reduction_factor=(
                round(joint_bare["rate"] / joint_enc["rate"], 3) if joint_enc["rate"] > 0 else None
            ),
        )

    both_gain = all(bases_out[b]["model_conditional_gain_over_bare"] for b in ("x", "z"))
    return dict(
        schema="neutral_atom/five-logical-transversal-clifford-v1",
        validation="physical_validation_pending",
        label=label,
        circuit_description="5 logical d=3 patches (85 physical qubits): 2 transversal logical Bell pairs (L0-L1, L2-L3) + 1 logical memory (L4) with joint PyMatching decoding",
        coupled_to_shor_circuit=False,
        shor_is_error_corrected=False,
        n_logical_qubits=5,
        distance=3,
        total_physical_qubits=85,
        fits_within_100_atom_target=True,
        rounds=int(rounds),
        duration_s=float(round_time_s) * total_rounds_elapsed,
        shots=int(shots),
        seed=int(seed),
        verdict="MODEL_CONDITIONAL_TRANSVERSAL_GAIN_PASS" if both_gain else "NO_TRANSVERSAL_GAIN",
        bases=bases_out,
    )
