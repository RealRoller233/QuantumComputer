"""Six-logical-qubit (102-physical-atom) syndrome-coupled hybrid Shor-21 engine.

Architecture & explicit scientific boundary:
  - Target factoring problem: N = 21, coprime base a = 2 (order r = 6 -> 21 = 3 x 7),
    using Griffiths-Niu / Beauregard semi-classical QPE over m = 11 rounds.
  - Logical register: 6 logical qubits = 1 reused control logical qubit (L_ctrl, patch 0)
    + 5 work logical qubits (L_work[0..4], patches 1..5).
  - Physical encoding: each logical qubit is encoded in a hook-free d = 3 rotated surface
    code patch (9 data + 8 ancilla = 17 physical atoms), giving a bare physical floor of
    6 x 17 = 102 physical atoms (strictly exceeding the 100-atom target, even before
    routing ancillas or magic-state distillation factories).
  - Genuine syndrome coupling:
      * Every semi-classical Shor round t = 0..10 runs real 102-physical-qubit Stim
        circuits (6 patches x 17 qubits, X and Z CSS sectors) with repeated stabilizer
        extraction (syndrome_rounds >= 3), cross-patch transversal CNOTs between L_ctrl
        and L_work[t % 5], physical apparatus noise (15-Pauli or depolarizing 2Q, 1Q,
        idle, camera/Poisson fluorescence readout, and leakage/loss handling), and
        PyMatching MWPM decoding.
      * Decoded residual logical Pauli errors (e_X[0..5], e_Z[0..5]) and decoded L_ctrl
        readout flips directly mutate the 6-logical-qubit statevector |Psi_L> in C^64,
        the classical feedforward phase P_L(-phi_t), and the final 11-bit continued-
        fraction extraction of (3, 7).
  - Explicit hybrid boundary (never overstated):
      * Stabilizer syndrome cycles, cross-patch transversal CNOTs, and physical readout
        are physically simulated at the 102-atom level in Stim + PyMatching.
      * The non-Clifford modular multiplication permutation c-U_{a^(2^(m-1-t)) mod 21}
        is executed on the 6-logical-qubit statevector with optional magic-state residual
        logical fault injection (not full physical Stim simulation of 28,226 non-Clifford
        Beauregard gates).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
import pymatching
from scipy.stats import poisson
import stim

from ....qec import (
    _D3_X_LOG,
    _D3_X_STABS_HOOK_FREE,
    _D3_Z_LOG,
    _D3_Z_STABS,
    interval,
)
from .circuit import (
    continued_fraction_factor,
    controlled_modmul_permutation,
    true_multiplicative_order,
)

N_LOGICAL_SHOR21 = 6  # 1 reused control + 5 work
PHYSICAL_PER_D3_PATCH = 17  # 9 data + 8 ancilla
PHYSICAL_BARE_FLOOR_SHOR21 = N_LOGICAL_SHOR21 * PHYSICAL_PER_D3_PATCH  # 102 physical atoms
DEFAULT_MODULUS = 21
DEFAULT_BASE = 2
DEFAULT_COUNTING_ROUNDS = 11

# Mutually exclusive terminal buckets for both bare and encoded Shor-21 runs
TERMINAL_BUCKETS = (
    "placement_failed",
    "heralded_loss_rejected",
    "continued_fraction_failed",
    "factor_recovered_extended_only",
    "factor_recovered_direct",
)


@dataclass(frozen=True)
class ApparatusNoiseSpec:
    """Apparatus-derived physical noise parameters for 102-qubit encoded vs 6-qubit bare Shor-21."""

    label: str
    apparatus_kind: str  # "rb5000", "70s_ce", "upgraded_target", "custom"
    p_2q: float = 0.0
    pauli2: tuple[float, ...] | None = None
    p_1q: float = 0.0
    idle_p_per_round: float = 0.0
    p_ro: float = 0.0
    p_leak_per_2q: float = 0.0
    p_loss_per_meas: float = 0.0
    loss_handling: str = "depolarize_bound"  # "depolarize_bound" or "heralded_postselect"
    # Optional RB5000 Poisson photon fluorescence model (overrides independent p_ro for sampling)
    photon_bright: float | None = None
    photon_dark: float | None = None
    photon_threshold: int | None = None
    round_time_s: float = 20e-6
    syndrome_rounds: int = 3
    non_clifford_logical_error_per_round: float = 0.0
    source_summary: str = ""

    def effective_readout_p(self) -> float:
        if (
            self.photon_bright is not None
            and self.photon_dark is not None
            and self.photon_threshold is not None
        ):
            return float(
                (
                    poisson.sf(self.photon_threshold - 1, self.photon_dark)
                    + poisson.cdf(self.photon_threshold - 1, self.photon_bright)
                )
                / 2.0
            )
        return float(self.p_ro)

    def uses_poisson_fluorescence(self) -> bool:
        return (
            self.photon_bright is not None
            and self.photon_dark is not None
            and self.photon_threshold is not None
        )


def _rate_record(successes: int, total: int) -> dict | None:
    if total <= 0:
        return None
    stat = interval(successes, total)
    return dict(successes=int(successes), total=int(total), rate=stat["rate"], wilson95=stat["wilson95"])


def _append_2q_noise(
    circuit: stim.Circuit,
    targets: list[int],
    *,
    p_2q: float,
    pauli2: tuple[float, ...] | None,
    p_leak_per_2q: float,
    loss_handling: str,
) -> None:
    if pauli2 is not None:
        probs = list(pauli2)
        if loss_handling == "depolarize_bound" and p_leak_per_2q > 0.0:
            surv = max(0.0, 1.0 - p_leak_per_2q)
            probs = [p * surv + p_leak_per_2q / 15.0 for p in probs]
        if any(p > 0.0 for p in probs):
            circuit.append("PAULI_CHANNEL_2", targets, probs)
    else:
        eff_p2 = float(p_2q)
        if loss_handling == "depolarize_bound" and p_leak_per_2q > 0.0:
            eff_p2 = min(1.0, eff_p2 * (1.0 - p_leak_per_2q) + p_leak_per_2q)
        if eff_p2 > 0.0:
            circuit.append("DEPOLARIZE2", targets, eff_p2)


@lru_cache(maxsize=128)
def build_six_patch_stim_model(
    basis: str,
    syndrome_rounds: int,
    cnot_targets: tuple[int, ...],
    p_2q: float,
    pauli2: tuple[float, ...] | None,
    p_1q: float,
    idle_p: float,
    decoder_ro_p: float,
    p_leak_per_2q: float,
    loss_handling: str,
    include_ro_in_actual: bool,
) -> tuple[stim.Circuit, stim.Circuit, object, pymatching.Matching, int, int, int]:
    """Build and compile the 102-physical-qubit (6 x d=3) Stim + PyMatching round model.

    Patch 0 is L_ctrl (qubits 0..16); patches 1..5 are L_work[0..4] (qubits 17..101).
    Each patch p has data qubits p*17..p*17+8, Z-ancillas p*17+9..+12, X-ancillas p*17+13..+16.

    Returns:
      (actual_circuit, decoder_circuit, m2d_converter, matching, n_cx_pairs, n_measurements, d_eff)
    """
    if basis not in ("z", "x"):
        raise ValueError("basis must be 'z' or 'x'")
    if syndrome_rounds < 2:
        raise ValueError("syndrome_rounds must be >= 2 for cross-patch fault-tolerant tracking")
    for t in cnot_targets:
        if not (1 <= t <= 5):
            raise ValueError(f"cnot target patch must be in 1..5, got {t}")

    all_q = list(range(PHYSICAL_BARE_FLOOR_SHOR21))
    all_data = [p * 17 + i for p in range(N_LOGICAL_SHOR21) for i in range(9)]
    z_ancs = [p * 17 + 9 + i for p in range(N_LOGICAL_SHOR21) for i in range(4)]
    x_ancs = [p * 17 + 13 + i for p in range(N_LOGICAL_SHOR21) for i in range(4)]

    def _build_one(with_ro_flip: bool, force_tiny_decoder_noise: bool = False) -> tuple[stim.Circuit, int, int]:
        c = stim.Circuit()
        n_cx = 0
        n_meas = 0

        eff_p2 = p_2q
        eff_pauli2 = pauli2
        eff_p1 = p_1q
        eff_idle = idle_p
        eff_ro = decoder_ro_p if with_ro_flip else 0.0
        # Ensure decoder DEM always has non-zero edge weights even in zero-noise validation
        if force_tiny_decoder_noise and (
            eff_p2 == 0.0
            and (eff_pauli2 is None or not any(eff_pauli2))
            and eff_p1 == 0.0
            and eff_idle == 0.0
            and eff_ro == 0.0
            and p_leak_per_2q == 0.0
        ):
            eff_p2 = 1e-4
            eff_ro = 1e-4

        c.append("R", all_q)
        if basis == "x":
            c.append("H", all_data)
            if eff_p1 > 0.0:
                c.append("DEPOLARIZE1", all_data, eff_p1)
        c.append("TICK")

        def stab_round(first: bool, after_cnot: bool = False) -> None:
            nonlocal n_cx, n_meas
            if eff_idle > 0.0 and not first:
                c.append("DEPOLARIZE1", all_data, eff_idle)
            # 1) Z-stabilizers
            for step in range(4):
                pairs: list[int] = []
                for p in range(N_LOGICAL_SHOR21):
                    b = p * 17
                    for si, st in enumerate(_D3_Z_STABS):
                        if step < len(st):
                            pairs.extend([b + st[step], b + 9 + si])
                c.append("CX", pairs)
                n_cx += len(pairs) // 2
                _append_2q_noise(
                    c,
                    pairs,
                    p_2q=eff_p2,
                    pauli2=eff_pauli2,
                    p_leak_per_2q=p_leak_per_2q,
                    loss_handling=loss_handling,
                )
                c.append("TICK")
            # 2) X-stabilizers (hook-free CX schedule)
            c.append("H", x_ancs)
            if eff_p1 > 0.0:
                c.append("DEPOLARIZE1", x_ancs, eff_p1)
            c.append("TICK")
            for step in range(4):
                pairs = []
                for p in range(N_LOGICAL_SHOR21):
                    b = p * 17
                    for si, st in enumerate(_D3_X_STABS_HOOK_FREE):
                        if step < len(st):
                            pairs.extend([b + 13 + si, b + st[step]])
                c.append("CX", pairs)
                n_cx += len(pairs) // 2
                _append_2q_noise(
                    c,
                    pairs,
                    p_2q=eff_p2,
                    pauli2=eff_pauli2,
                    p_leak_per_2q=p_leak_per_2q,
                    loss_handling=loss_handling,
                )
                c.append("TICK")
            c.append("H", x_ancs)
            if eff_p1 > 0.0:
                c.append("DEPOLARIZE1", x_ancs, eff_p1)
            c.append("TICK")

            meas_anc = z_ancs + x_ancs
            if eff_ro > 0.0:
                c.append("X_ERROR", meas_anc, eff_ro)
            c.append("MR", meas_anc)
            n_meas += len(meas_anc)

            for p in range(N_LOGICAL_SHOR21):
                for si in range(4):
                    z_idx = -48 + p * 4 + si
                    x_idx = -24 + p * 4 + si
                    if first:
                        c.append("DETECTOR", [stim.target_rec(z_idx if basis == "z" else x_idx)])
                    elif after_cnot:
                        if p in cnot_targets:
                            c.append(
                                "DETECTOR",
                                [
                                    stim.target_rec(z_idx),
                                    stim.target_rec(z_idx - 48),
                                    stim.target_rec(-48 + si - 48),
                                ],
                            )
                        else:
                            c.append("DETECTOR", [stim.target_rec(z_idx), stim.target_rec(z_idx - 48)])
                        if p == 0 and cnot_targets:
                            recs = [stim.target_rec(x_idx), stim.target_rec(x_idx - 48)]
                            for t in cnot_targets:
                                recs.append(stim.target_rec(-24 + t * 4 + si - 48))
                            c.append("DETECTOR", recs)
                        else:
                            c.append("DETECTOR", [stim.target_rec(x_idx), stim.target_rec(x_idx - 48)])
                    else:
                        c.append("DETECTOR", [stim.target_rec(z_idx), stim.target_rec(z_idx - 48)])
                        c.append("DETECTOR", [stim.target_rec(x_idx), stim.target_rec(x_idx - 48)])
            c.append("TICK")

        # Round 0: prepare & extract initial syndromes
        stab_round(first=True, after_cnot=False)
        # Cross-patch transversal CNOTs: L_ctrl (patch 0) -> L_work[t - 1] (patch t)
        for t in cnot_targets:
            pairs = [q for i in range(9) for q in (i, t * 17 + i)]
            c.append("CX", pairs)
            n_cx += len(pairs) // 2
            _append_2q_noise(
                c,
                pairs,
                p_2q=eff_p2,
                pauli2=eff_pauli2,
                p_leak_per_2q=p_leak_per_2q,
                loss_handling=loss_handling,
            )
            c.append("TICK")
        # Round 1: track propagated syndromes across transversal CNOTs
        stab_round(first=False, after_cnot=True)
        # Remaining repeated syndrome extraction rounds
        for _ in range(syndrome_rounds - 2):
            stab_round(first=False, after_cnot=False)

        if basis == "x":
            c.append("H", all_data)
            if eff_p1 > 0.0:
                c.append("DEPOLARIZE1", all_data, eff_p1)
        if eff_ro > 0.0:
            c.append("X_ERROR", all_data, eff_ro)
        c.append("M", all_data)
        n_meas += len(all_data)

        stabs = _D3_Z_STABS if basis == "z" else _D3_X_STABS_HOOK_FREE
        anc_off = -48 if basis == "z" else -24
        log_op = _D3_Z_LOG if basis == "z" else _D3_X_LOG
        for p in range(N_LOGICAL_SHOR21):
            for si, st in enumerate(stabs):
                recs = [stim.target_rec(-54 + p * 9 + q) for q in st]
                recs.append(stim.target_rec(-54 + anc_off + p * 4 + si))
                c.append("DETECTOR", recs)
            c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-54 + p * 9 + q) for q in log_op], p)
        return c, n_cx, n_meas

    actual, n_cx, n_meas = _build_one(with_ro_flip=include_ro_in_actual, force_tiny_decoder_noise=False)
    decoder_c, _, _ = _build_one(with_ro_flip=True, force_tiny_decoder_noise=True)
    dem = decoder_c.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    d_eff = len(decoder_c.shortest_graphlike_error())
    matching = pymatching.Matching.from_detector_error_model(dem)
    converter = actual.compile_m2d_converter()
    return actual, decoder_c, converter, matching, n_cx, n_meas, d_eff


def _sample_six_patch_round_errors(
    noise: ApparatusNoiseSpec,
    *,
    cnot_targets: tuple[int, ...],
    n_samples: int,
    rng: np.random.Generator,
) -> dict:
    """Sample n_samples rounds of 102-physical-qubit Z- and X-sector syndrome extraction & PyMatching decoding.

    Returns arrays of shape (n_samples, 6) for:
      - decoded_x_err / raw_x_err (from Z-sector: logical X bit-flips on patches 0..5)
      - decoded_z_err / raw_z_err (from X-sector: logical Z phase-flips on patches 0..5)
      - heralded_loss (shape (n_samples,), bool)
      - detector_event_counts, photon_disagreements, n_cx_per_sector, n_meas_per_sector, d_eff
    """
    ro_p = noise.effective_readout_p()
    use_poisson = noise.uses_poisson_fluorescence()
    out: dict[str, object] = {}
    total_det_events = 0
    total_photon_disagreements = 0
    d_eff_min = 999
    n_cx_z = 0
    n_meas_z = 0

    trace_cap = min(n_samples, 32)
    fired_z_mask = np.zeros((trace_cap, N_LOGICAL_SHOR21, 4), dtype=bool)
    fired_x_mask = np.zeros((trace_cap, N_LOGICAL_SHOR21, 4), dtype=bool)
    det_counts_trace = np.zeros(trace_cap, dtype=np.int32)
    photon_flips_trace = np.zeros(trace_cap, dtype=np.int32)

    for basis, key_prefix in (("z", "x_err"), ("x", "z_err")):
        actual, _, converter, matching, n_cx, n_meas, d_eff = build_six_patch_stim_model(
            basis=basis,
            syndrome_rounds=int(noise.syndrome_rounds),
            cnot_targets=cnot_targets,
            p_2q=round(float(noise.p_2q), 8),
            pauli2=tuple(round(float(x), 10) for x in noise.pauli2) if noise.pauli2 is not None else None,
            p_1q=round(float(noise.p_1q), 8),
            idle_p=round(float(noise.idle_p_per_round), 8),
            decoder_ro_p=round(float(ro_p), 8),
            p_leak_per_2q=round(float(noise.p_leak_per_2q), 8),
            loss_handling=noise.loss_handling,
            include_ro_in_actual=not use_poisson,
        )
        d_eff_min = min(d_eff_min, d_eff)
        if basis == "z":
            n_cx_z = n_cx
            n_meas_z = n_meas
        stim_seed = int(rng.integers(0, 2**63 - 1))
        truth = actual.compile_sampler(seed=stim_seed).sample(n_samples)
        if use_poisson:
            photons = rng.poisson(
                np.where(truth, float(noise.photon_bright), float(noise.photon_dark))
            )
            observed = photons >= int(noise.photon_threshold)
            flips = observed != truth
            total_photon_disagreements += int(flips.sum())
            photon_flips_trace += flips[:trace_cap].sum(axis=1).astype(np.int32)
        else:
            observed = truth
        events, obs_raw = converter.convert(measurements=observed, separate_observables=True)
        total_det_events += int(events.sum())
        ev_head = events[:trace_cap]
        det_counts_trace += ev_head.sum(axis=1).astype(np.int32)
        # Map Stim detector indices back to (patch 0..5, stabilizer 0..3)
        n_inter = max(0, int(noise.syndrome_rounds) - 1)
        r0 = ev_head[:, :24].reshape(trace_cap, N_LOGICAL_SHOR21, 4)
        if basis == "z":
            fired_z_mask |= r0
        else:
            fired_x_mask |= r0
        off = 24
        for _ in range(n_inter):
            inter = ev_head[:, off : off + 48].reshape(trace_cap, N_LOGICAL_SHOR21, 4, 2)
            fired_z_mask |= inter[:, :, :, 0]
            fired_x_mask |= inter[:, :, :, 1]
            off += 48
        if off + 24 <= ev_head.shape[1]:
            rf = ev_head[:, off : off + 24].reshape(trace_cap, N_LOGICAL_SHOR21, 4)
            if basis == "z":
                fired_z_mask |= rf
            else:
                fired_x_mask |= rf
        pred = matching.decode_batch(events)
        decoded_err = pred != obs_raw
        out[f"decoded_{key_prefix}"] = decoded_err  # shape (n_samples, 6)
        out[f"raw_{key_prefix}"] = obs_raw  # shape (n_samples, 6)

    # Heralded atom loss/leakage rejection check (when loss_handling == "heralded_postselect")
    if noise.loss_handling == "heralded_postselect" and (
        noise.p_leak_per_2q > 0.0 or noise.p_loss_per_meas > 0.0
    ):
        # One physical round executes n_cx_z two-qubit gates and n_meas_z measurements
        p_surv = ((1.0 - noise.p_leak_per_2q) ** n_cx_z) * ((1.0 - noise.p_loss_per_meas) ** n_meas_z)
        heralded_loss = rng.random(n_samples) >= p_surv
    else:
        heralded_loss = np.zeros(n_samples, dtype=bool)

    out["heralded_loss"] = heralded_loss
    out["detector_events_total"] = total_det_events
    out["photon_disagreements_total"] = total_photon_disagreements
    out["d_eff"] = int(d_eff_min)
    out["n_cx_per_round"] = int(n_cx_z)
    out["n_meas_per_round"] = int(n_meas_z)
    out["fired_z_mask_head"] = fired_z_mask
    out["fired_x_mask_head"] = fired_x_mask
    out["det_counts_head"] = det_counts_trace
    out["photon_flips_head"] = photon_flips_trace
    return out


def _sample_bare_six_qubit_round_errors(
    noise: ApparatusNoiseSpec,
    *,
    cnot_targets: tuple[int, ...],
    n_samples: int,
    rng: np.random.Generator,
) -> dict:
    """Sample n_samples rounds of same-duration, same-footprint BARE 6-physical-qubit noise.

    Matches the exact wall-clock idle exposure (syndrome_rounds steps of idle_p_per_round),
    the exact cross-qubit CNOT footprint (ctrl -> work[t-1] for t in cnot_targets),
    1Q H gates on ctrl, and physical readout (camera flip or Poisson photon fluorescence)
    on ctrl — WITHOUT any surface-code redundancy or syndrome decoding.
    """
    x_err = np.zeros((n_samples, N_LOGICAL_SHOR21), dtype=bool)
    z_err = np.zeros((n_samples, N_LOGICAL_SHOR21), dtype=bool)
    ro_flip = np.zeros(n_samples, dtype=bool)
    heralded_loss = np.zeros(n_samples, dtype=bool)

    # 1) Same-duration idle exposure across syndrome_rounds steps on all 6 bare physical qubits
    # Note: in encoded model, idle is applied before rounds 1..syndrome_rounds-1 (syndrome_rounds - 1 steps),
    # PLUS we align exact exposure count = max(1, syndrome_rounds - 1) steps so bare and encoded share
    # identical idle ticks per Shor round.
    idle_steps = max(1, int(noise.syndrome_rounds) - 1)
    if noise.idle_p_per_round > 0.0:
        p_idle = float(noise.idle_p_per_round)
        for _ in range(idle_steps):
            u = rng.random((n_samples, N_LOGICAL_SHOR21))
            # Depolarize1: X (p/3), Y (p/3), Z (p/3)
            px = u < (p_idle / 3.0)
            py = (u >= (p_idle / 3.0)) & (u < (2.0 * p_idle / 3.0))
            pz = (u >= (2.0 * p_idle / 3.0)) & (u < p_idle)
            x_err ^= px | py
            z_err ^= pz | py

    # 2) Two 1Q H gates on ctrl (patch 0)
    if noise.p_1q > 0.0:
        p1 = float(noise.p_1q)
        for _ in range(2):
            u = rng.random(n_samples)
            px = u < (p1 / 3.0)
            py = (u >= (p1 / 3.0)) & (u < (2.0 * p1 / 3.0))
            pz = (u >= (2.0 * p1 / 3.0)) & (u < p1)
            x_err[:, 0] ^= px | py
            z_err[:, 0] ^= pz | py

    # 3) Cross-qubit CNOTs (ctrl -> work[t-1]) with exact apparatus 2Q channel
    # Pauli-channel-2 ordering in Stim: IX, IY, IZ, XI, XX, XY, XZ, YI, YX, YY, YZ, ZI, ZX, ZY, ZZ
    pauli2_table = (
        (0, 0, 1, 0),  # IX
        (0, 0, 1, 1),  # IY
        (0, 0, 0, 1),  # IZ
        (1, 0, 0, 0),  # XI
        (1, 0, 1, 0),  # XX
        (1, 0, 1, 1),  # XY
        (1, 0, 0, 1),  # XZ
        (1, 1, 0, 0),  # YI
        (1, 1, 1, 0),  # YX
        (1, 1, 1, 1),  # YY
        (1, 1, 0, 1),  # YZ
        (0, 1, 0, 0),  # ZI
        (0, 1, 1, 0),  # ZX
        (0, 1, 1, 1),  # ZY
        (0, 1, 0, 1),  # ZZ
    )
    if noise.pauli2 is not None:
        probs = np.array(noise.pauli2, dtype=np.float64)
        if noise.loss_handling == "depolarize_bound" and noise.p_leak_per_2q > 0.0:
            surv = max(0.0, 1.0 - noise.p_leak_per_2q)
            probs = probs * surv + noise.p_leak_per_2q / 15.0
    else:
        eff_p2 = float(noise.p_2q)
        if noise.loss_handling == "depolarize_bound" and noise.p_leak_per_2q > 0.0:
            eff_p2 = min(1.0, eff_p2 * (1.0 - noise.p_leak_per_2q) + noise.p_leak_per_2q)
        probs = np.full(15, eff_p2 / 15.0, dtype=np.float64)
    cum = np.cumsum(probs)
    p_tot_2q = float(cum[-1])

    for t in cnot_targets:
        if p_tot_2q > 0.0:
            u = rng.random(n_samples)
            hit = u < p_tot_2q
            if np.any(hit):
                idxs = np.searchsorted(cum, u[hit], side="right")
                idxs = np.clip(idxs, 0, 14)
                hit_rows = np.flatnonzero(hit)
                for row, pidx in zip(hit_rows, idxs):
                    cx_e, cz_e, tx_e, tz_e = pauli2_table[int(pidx)]
                    if cx_e:
                        x_err[row, 0] ^= True
                    if cz_e:
                        z_err[row, 0] ^= True
                    if tx_e:
                        x_err[row, t] ^= True
                    if tz_e:
                        z_err[row, t] ^= True

    # 4) Physical readout error on ctrl (patch 0)
    if noise.uses_poisson_fluorescence():
        # Sample photon count flip probability symmetrically for |0> (dark) and |1> (bright)
        truth = rng.integers(0, 2, size=n_samples, dtype=np.int8)
        photons = rng.poisson(
            np.where(truth == 1, float(noise.photon_bright), float(noise.photon_dark))
        )
        observed = (photons >= int(noise.photon_threshold)).astype(np.int8)
        ro_flip = observed != truth
    elif noise.p_ro > 0.0:
        ro_flip = rng.random(n_samples) < float(noise.p_ro)

    # 5) Heralded loss check on bare 2Q gates + 1 control measurement
    if noise.loss_handling == "heralded_postselect" and (
        noise.p_leak_per_2q > 0.0 or noise.p_loss_per_meas > 0.0
    ):
        p_surv = ((1.0 - noise.p_leak_per_2q) ** len(cnot_targets)) * (1.0 - noise.p_loss_per_meas)
        heralded_loss = rng.random(n_samples) >= p_surv

    return dict(
        x_err=x_err,
        z_err=z_err,
        ro_flip=ro_flip,
        heralded_loss=heralded_loss,
    )


def _apply_logical_pauli_to_statevector(
    psi: np.ndarray,
    x_bits: np.ndarray,
    z_bits: np.ndarray,
) -> np.ndarray:
    """Apply exact 6-qubit Pauli error tensor(X^x_p Z^z_p) to 64-dim statevector |ctrl, work[0..4]>.

    Indexing convention: state index = (ctrl << 5) | work_val, where:
      - patch 0 = ctrl  -> bit 5 (mask 1 << 5 = 32)
      - patch 1..5 = work[0..4] -> bits 0..4 (mask 1 << (p - 1))
    """
    x_mask = 0
    z_mask = 0
    if x_bits[0]:
        x_mask |= 1 << 5
    if z_bits[0]:
        z_mask |= 1 << 5
    for p in range(1, N_LOGICAL_SHOR21):
        bit = 1 << (p - 1)
        if x_bits[p]:
            x_mask |= bit
        if z_bits[p]:
            z_mask |= bit
    if z_mask:
        # Phase (-1)^popcount(idx & z_mask)
        idx = np.arange(64, dtype=np.int32)
        parity = np.zeros(64, dtype=np.int32)
        m = z_mask
        while m:
            lsb = m & -m
            parity ^= (idx & lsb) != 0
            m ^= lsb
        psi = np.where(parity != 0, -psi, psi)
    if x_mask:
        idx = np.arange(64, dtype=np.int32) ^ x_mask
        psi = psi[idx]
    return psi


def _simulate_semiclassical_shor21_shots(
    *,
    shots: int,
    seed: int,
    x_err_by_round: np.ndarray,  # shape (11, shots, 6)
    z_err_by_round: np.ndarray,  # shape (11, shots, 6)
    ctrl_ro_flip_by_round: np.ndarray,  # shape (11, shots)
    heralded_loss_by_round: np.ndarray,  # shape (11, shots)
    non_clifford_logical_error_per_round: float = 0.0,
    max_multiplier: int = 4,
    N: int = DEFAULT_MODULUS,
    a: int = DEFAULT_BASE,
    m_count: int = DEFAULT_COUNTING_ROUNDS,
) -> dict:
    """Evolve 6-logical-qubit statevector |Psi_L> in C^64 over m_count semi-classical rounds.

    Every shot uses its exact round-by-round (x_err, z_err, ctrl_ro_flip, heralded_loss)
    from either the 102-physical-qubit Stim+PyMatching decoder or the 6-physical-qubit bare channel.
    """
    n_work = N.bit_length()
    if n_work != 5:
        raise ValueError(f"6-logical-qubit encoded engine targets 5-bit moduli (17..31), got N={N}")
    Q = 1 << m_count
    r_true = true_multiplicative_order(a, N)

    # Precompute bijective modular multiplication inverse permutations on 5-bit work space (0..31)
    inv_perms: list[np.ndarray] = []
    for t in range(m_count):
        exponent = 1 << (m_count - 1 - t)
        a_pow = pow(a, exponent, N)
        perm = controlled_modmul_permutation(a_pow, N, n_work)
        inv_perms.append(np.argsort(perm))

    # Born-rule measurement RNG (shared identically between bare & encoded for same-seed comparison!)
    meas_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 9001]).generate_state(1)[0]))
    nc_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 9002]).generate_state(1)[0]))
    inv_sqrt2 = 1.0 / math.sqrt(2.0)

    buckets = {k: 0 for k in TERMINAL_BUCKETS}
    direct_factor_hits = 0
    extended_factor_hits = 0
    exact_order_hits = 0
    valid_order_hits = 0
    shots_with_any_logical_error = 0
    shots_with_any_ctrl_flip = 0
    total_non_clifford_faults = 0
    max_norm_err = 0.0
    measured_y_counts: dict[int, int] = {}
    head_cap = min(shots, 32)
    head_traces: list[dict] = []

    for s in range(shots):
        # Initial state |ctrl=0, work=1>
        psi = np.zeros(64, dtype=np.complex128)
        psi[1] = 1.0
        y_val = 0
        shot_lost = False
        shot_had_err = False
        shot_had_flip = False
        shot_bits: list[int] = []

        for t in range(m_count):
            if heralded_loss_by_round[t, s]:
                shot_lost = True
                break

            # 1) Logical H on control qubit (bit 5): |0,w> -> (|0,w> + |1,w>)/sqrt(2)
            v0 = psi[:32]
            v1 = psi[32:]
            new0 = (v0 + v1) * inv_sqrt2
            new1 = (v0 - v1) * inv_sqrt2

            # 2) Controlled modular multiplication c-U_{a^(2^(m-1-t)) mod N} on ctrl=1 branch
            new1 = new1[inv_perms[t]]
            psi = np.concatenate([new0, new1])

            # 3) Optional non-Clifford magic-state residual error injection
            if non_clifford_logical_error_per_round > 0.0 and nc_rng.random() < non_clifford_logical_error_per_round:
                total_non_clifford_faults += 1
                shot_had_err = True
                # Random non-trivial Pauli on a random logical patch 0..5
                p_idx = int(nc_rng.integers(0, N_LOGICAL_SHOR21))
                p_type = int(nc_rng.integers(0, 3))
                nx = np.zeros(N_LOGICAL_SHOR21, dtype=bool)
                nz = np.zeros(N_LOGICAL_SHOR21, dtype=bool)
                if p_type in (0, 2):
                    nx[p_idx] = True
                if p_type in (1, 2):
                    nz[p_idx] = True
                psi = _apply_logical_pauli_to_statevector(psi, nx, nz)

            # 4) Inject this round's decoded (or bare) Pauli errors directly onto |Psi_L>
            rx = x_err_by_round[t, s]
            rz = z_err_by_round[t, s]
            if rx.any() or rz.any():
                shot_had_err = True
                psi = _apply_logical_pauli_to_statevector(psi, rx, rz)

            # 5) Semi-classical feedforward phase rotation P_L(-phi_t) on ctrl=1 branch
            if t > 0 and y_val:
                phi = 2.0 * math.pi * (y_val / float(1 << (t + 1)))
                psi[32:] *= np.exp(-1j * phi)

            # 6) Logical H on control qubit before Z-basis measurement
            v0 = psi[:32]
            v1 = psi[32:]
            m0 = (v0 + v1) * inv_sqrt2
            m1 = (v0 - v1) * inv_sqrt2

            p0 = float(np.vdot(m0, m0).real)
            p1 = float(np.vdot(m1, m1).real)
            norm_err = abs((p0 + p1) - 1.0)
            if norm_err > max_norm_err:
                max_norm_err = norm_err

            # Born measurement of L_ctrl
            u = float(meas_rng.random())
            if u < p0 / max(p0 + p1, 1e-15):
                b_true = 0
                work_post = m0 / math.sqrt(max(p0, 1e-15))
            else:
                b_true = 1
                work_post = m1 / math.sqrt(max(p1, 1e-15))

            # Reset L_ctrl -> |0> while preserving post-measurement work state
            psi = np.zeros(64, dtype=np.complex128)
            psi[:32] = work_post

            # Apply logical (or physical bare) readout flip to classical bit b_t
            flip = bool(ctrl_ro_flip_by_round[t, s])
            if flip:
                shot_had_flip = True
            b_obs = b_true ^ (1 if flip else 0)
            if s < head_cap:
                shot_bits.append(int(b_obs))
            if b_obs:
                y_val |= 1 << t

        if shot_had_err:
            shots_with_any_logical_error += 1
        if shot_had_flip:
            shots_with_any_ctrl_flip += 1

        if shot_lost:
            buckets["heralded_loss_rejected"] += 1
            if s < head_cap:
                head_traces.append(
                    dict(
                        shot_index=int(s),
                        terminal_status="heralded_loss_rejected",
                        measured_y=None,
                        bits_by_round=shot_bits,
                        convergent_r=None,
                        direct_factors=None,
                        extended_factors=None,
                    )
                )
            continue

        measured_y_counts[y_val] = measured_y_counts.get(y_val, 0) + 1
        post = continued_fraction_factor(y_val, Q, N, a, max_multiplier=max_multiplier)
        if post["direct_order_valid"]:
            valid_order_hits += 1
            if post["direct_order"] == r_true:
                exact_order_hits += 1
        direct_ok = (
            post["direct_factors"] is not None and tuple(post["direct_factors"]) == (3, 7)
            if N == 21
            else (post["direct_factors"] is not None)
        )
        ext_ok = (
            post["extended_factors"] is not None and tuple(post["extended_factors"]) == (3, 7)
            if N == 21
            else (post["extended_factors"] is not None)
        )
        if direct_ok:
            direct_factor_hits += 1
            extended_factor_hits += 1
            buckets["factor_recovered_direct"] += 1
            status_s = "factor_recovered_direct"
        elif ext_ok:
            extended_factor_hits += 1
            buckets["factor_recovered_extended_only"] += 1
            status_s = "factor_recovered_extended_only"
        else:
            buckets["continued_fraction_failed"] += 1
            status_s = "continued_fraction_failed"
        if s < head_cap:
            head_traces.append(
                dict(
                    shot_index=int(s),
                    terminal_status=status_s,
                    measured_y=int(y_val),
                    bits_by_round=shot_bits,
                    convergent_r=post.get("convergent_denominator"),
                    direct_factors=post.get("direct_factors"),
                    extended_factors=post.get("extended_factors"),
                )
            )

    readable = shots - buckets["heralded_loss_rejected"]
    assert sum(buckets.values()) == shots, "mutually exclusive terminal counts must sum to shots"

    top_outcomes = [
        dict(y=int(y), count=int(c), probability=float(c / max(readable, 1)))
        for y, c in sorted(measured_y_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    ]
    return dict(
        shots=int(shots),
        readable_shots=int(readable),
        heralded_loss_rejected=int(buckets["heralded_loss_rejected"]),
        terminal_counts=buckets,
        direct_factor_success_given_placement=_rate_record(direct_factor_hits, shots),
        direct_factor_success_conditional=_rate_record(direct_factor_hits, readable),
        extended_factor_success_given_placement=_rate_record(extended_factor_hits, shots),
        extended_factor_success_conditional=_rate_record(extended_factor_hits, readable),
        exact_order_success_given_placement=_rate_record(exact_order_hits, shots),
        valid_order_success_given_placement=_rate_record(valid_order_hits, shots),
        shots_with_any_logical_error=int(shots_with_any_logical_error),
        shots_with_any_ctrl_readout_flip=int(shots_with_any_ctrl_flip),
        non_clifford_faults_injected=int(total_non_clifford_faults),
        max_statevector_norm_error=float(max_norm_err),
        top_outcomes=top_outcomes,
        _head_traces=head_traces,
    )


def run_encoded_shor21_hybrid(
    noise: ApparatusNoiseSpec,
    *,
    shots: int = 200,
    seed: int = 20261224,
    include_raw_decoder_ablation: bool = True,
    max_multiplier: int = 4,
) -> dict:
    """Run 6-logical-qubit (102-physical-atom) syndrome-coupled Shor-21 AND same-seed bare 6-atom comparison.

    Every Shor round t=0..10 runs real 102-physical-qubit Stim syndrome extraction & PyMatching
    decoding (with cross-patch transversal CNOT L_ctrl -> L_work[t % 5]), and feeds the decoded
    residual logical errors directly into the 6-logical-qubit statevector and continued-fraction
    recovery of 21 = 3 x 7.
    """
    if shots < 1:
        raise ValueError("shots must be >= 1")
    m_count = DEFAULT_COUNTING_ROUNDS

    # Independent deterministic RNG streams for encoded syndrome sampling and bare sampling
    enc_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 101]).generate_state(1)[0]))
    bare_rng = np.random.default_rng(int(np.random.SeedSequence([seed, 202]).generate_state(1)[0]))

    dec_x = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    dec_z = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    raw_x = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    raw_z = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    enc_loss = np.zeros((m_count, shots), dtype=bool)

    bare_x = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    bare_z = np.zeros((m_count, shots, N_LOGICAL_SHOR21), dtype=bool)
    bare_ro = np.zeros((m_count, shots), dtype=bool)
    bare_loss = np.zeros((m_count, shots), dtype=bool)

    total_det_events = 0
    total_photon_disagreements = 0
    d_eff_observed = 999
    n_cx_per_round = 0
    n_meas_per_round = 0
    round_cnot_schedule: list[dict] = []
    trace_cap = min(shots, 32)
    fired_z_by_round = np.zeros((m_count, trace_cap, N_LOGICAL_SHOR21, 4), dtype=bool)
    fired_x_by_round = np.zeros((m_count, trace_cap, N_LOGICAL_SHOR21, 4), dtype=bool)
    det_counts_by_round = np.zeros((m_count, trace_cap), dtype=np.int32)
    photon_flips_by_round = np.zeros((m_count, trace_cap), dtype=np.int32)

    for t in range(m_count):
        target_patch = 1 + (t % 5)  # Cycle across all 5 work patches L_work[0..4]
        cnot_targets = (target_patch,)
        round_cnot_schedule.append(
            dict(round_index=t, control_patch=0, target_work_patch=target_patch, exponent=1 << (m_count - 1 - t))
        )

        # Encoded 102-physical-qubit Stim + PyMatching round
        es = _sample_six_patch_round_errors(
            noise,
            cnot_targets=cnot_targets,
            n_samples=shots,
            rng=enc_rng,
        )
        dec_x[t] = es["decoded_x_err"]
        dec_z[t] = es["decoded_z_err"]
        raw_x[t] = es["raw_x_err"]
        raw_z[t] = es["raw_z_err"]
        enc_loss[t] = es["heralded_loss"]
        fired_z_by_round[t] = es["fired_z_mask_head"]
        fired_x_by_round[t] = es["fired_x_mask_head"]
        det_counts_by_round[t] = es["det_counts_head"]
        photon_flips_by_round[t] = es["photon_flips_head"]
        total_det_events += int(es["detector_events_total"])
        total_photon_disagreements += int(es["photon_disagreements_total"])
        d_eff_observed = min(d_eff_observed, int(es["d_eff"]))
        n_cx_per_round = int(es["n_cx_per_round"])
        n_meas_per_round = int(es["n_meas_per_round"])

        # Same-duration, same-footprint bare 6-physical-qubit round
        bs = _sample_bare_six_qubit_round_errors(
            noise,
            cnot_targets=cnot_targets,
            n_samples=shots,
            rng=bare_rng,
        )
        bare_x[t] = bs["x_err"]
        bare_z[t] = bs["z_err"]
        bare_ro[t] = bs["ro_flip"]
        bare_loss[t] = bs["heralded_loss"]

    # Note on logical readout of L_ctrl in encoded mode:
    # In Z-sector, dec_x[t, s, 0] is the residual logical Z_L observable flip of L_ctrl after
    # syndrome extraction + transversal CNOT + physical readout + PyMatching decoding.
    # To avoid double-counting L_ctrl X-flip both before and after final H_L, we apply:
    #   - work patches' decoded (dec_x[:, :, 1:], dec_z[:, :, 1:]) and ctrl's decoded phase error dec_z[:, :, 0]
    #     directly onto the 6-logical-qubit statevector before H_L,
    #   - and ctrl's decoded bit-flip dec_x[:, :, 0] as the logical Z-measurement flip of L_ctrl!
    # (In the bare run, bare_x[:, :, 0] acts before H while bare_ro[:, :] acts on Z measurement.)
    enc_sv_x = dec_x.copy()
    enc_ctrl_flip = dec_x[:, :, 0].copy()
    enc_sv_x[:, :, 0] = False

    encoded_res = _simulate_semiclassical_shor21_shots(
        shots=shots,
        seed=seed,
        x_err_by_round=enc_sv_x,
        z_err_by_round=dec_z,
        ctrl_ro_flip_by_round=enc_ctrl_flip,
        heralded_loss_by_round=enc_loss,
        non_clifford_logical_error_per_round=noise.non_clifford_logical_error_per_round,
        max_multiplier=max_multiplier,
    )

    bare_res = _simulate_semiclassical_shor21_shots(
        shots=shots,
        seed=seed,
        x_err_by_round=bare_x,
        z_err_by_round=bare_z,
        ctrl_ro_flip_by_round=bare_ro,
        heralded_loss_by_round=bare_loss,
        non_clifford_logical_error_per_round=0.0,
        max_multiplier=max_multiplier,
    )

    raw_ablation_res = None
    if include_raw_decoder_ablation:
        raw_sv_x = raw_x.copy()
        raw_ctrl_flip = raw_x[:, :, 0].copy()
        raw_sv_x[:, :, 0] = False
        raw_ablation_res = _simulate_semiclassical_shor21_shots(
            shots=shots,
            seed=seed,
            x_err_by_round=raw_sv_x,
            z_err_by_round=raw_z,
            ctrl_ro_flip_by_round=raw_ctrl_flip,
            heralded_loss_by_round=enc_loss,
            non_clifford_logical_error_per_round=noise.non_clifford_logical_error_per_round,
            max_multiplier=max_multiplier,
        )

    enc_head_traces = encoded_res.pop("_head_traces", [])
    bare_res.pop("_head_traces", None)
    if raw_ablation_res is not None:
        raw_ablation_res.pop("_head_traces", None)

    # Pick an honest representative real shot from the encoded 102-atom run for 3D/2D replay
    rep_trace = None
    if enc_head_traces:
        chosen = next(
            (r for r in enc_head_traces if r["terminal_status"] == "factor_recovered_direct"),
            None,
        )
        if chosen is None:
            chosen = next(
                (r for r in enc_head_traces if r["terminal_status"] == "factor_recovered_extended_only"),
                enc_head_traces[0],
            )
        si = int(chosen["shot_index"])
        bits_list = chosen["bits_by_round"]
        round_traces = []
        bits_acc = ""
        for t in range(m_count):
            exp = 1 << (m_count - 1 - t)
            mult = pow(DEFAULT_BASE, exp, DEFAULT_MODULUS)
            target_patch = 1 + (t % 5)
            fz = [[int(p), int(k)] for p in range(N_LOGICAL_SHOR21) for k in range(4) if fired_z_by_round[t, si, p, k]]
            fx = [[int(p), int(k)] for p in range(N_LOGICAL_SHOR21) for k in range(4) if fired_x_by_round[t, si, p, k]]
            raw_err_p = [int(p) for p in range(N_LOGICAL_SHOR21) if raw_x[t, si, p] or raw_z[t, si, p]]
            dec_err_p = [int(p) for p in range(N_LOGICAL_SHOR21) if dec_x[t, si, p] or dec_z[t, si, p]]
            corr_p = [p for p in raw_err_p if p not in dec_err_p]
            b_t = int(bits_list[t]) if t < len(bits_list) else None
            if b_t is not None:
                bits_acc = str(b_t) + bits_acc  # MSB-first accumulation for y
            round_traces.append(
                dict(
                    round_index=t,
                    exponent=exp,
                    multiplier=mult,
                    target_work_patch=target_patch,
                    fired_z_ancillas=fz,
                    fired_x_ancillas=fx,
                    detector_event_count=int(det_counts_by_round[t, si]),
                    photon_flip_count=int(photon_flips_by_round[t, si]),
                    raw_error_patches=raw_err_p,
                    decoded_error_patches=dec_err_p,
                    pymatching_corrected_patches=corr_p,
                    measured_bit=b_t,
                    bits_so_far=bits_acc,
                    heralded_loss=bool(enc_loss[t, si]),
                )
            )
        rep_trace = dict(
            shot_index=si,
            terminal_status=chosen["terminal_status"],
            recovered_direct=bool(chosen["terminal_status"] == "factor_recovered_direct"),
            recovered_extended=bool(
                chosen["terminal_status"] in ("factor_recovered_direct", "factor_recovered_extended_only")
            ),
            measured_y=chosen["measured_y"],
            measured_bits=bits_acc,
            convergent_r=chosen["convergent_r"],
            direct_factors=chosen["direct_factors"],
            extended_factors=chosen["extended_factors"],
            rounds=round_traces,
        )

    # Per-round syndrome decoding diagnostics (averaged over all shots x 11 rounds)
    total_round_samples = m_count * shots
    dec_any_z = int(dec_x.any(axis=2).sum())
    dec_any_x = int(dec_z.any(axis=2).sum())
    raw_any_z = int(raw_x.any(axis=2).sum())
    raw_any_x = int(raw_z.any(axis=2).sum())
    bare_any_err = int((bare_x.any(axis=2) | bare_z.any(axis=2) | bare_ro).sum())
    enc_any_err = int((dec_x.any(axis=2) | dec_z.any(axis=2)).sum())

    # Honest gain evaluation: encoded direct 3x7 recovery rate vs bare direct 3x7 recovery rate
    enc_direct = encoded_res["direct_factor_success_given_placement"]["rate"]
    bare_direct = bare_res["direct_factor_success_given_placement"]["rate"]
    enc_ext = encoded_res["extended_factor_success_given_placement"]["rate"]
    bare_ext = bare_res["extended_factor_success_given_placement"]["rate"]
    enc_ci = encoded_res["direct_factor_success_given_placement"]["wilson95"]
    bare_ci = bare_res["direct_factor_success_given_placement"]["wilson95"]

    has_direct_gain = bool(enc_direct > bare_direct)
    has_stat_sig_gain = bool(enc_ci[0] > bare_ci[1])
    has_per_round_error_suppression = bool(enc_any_err < bare_any_err)
    if has_direct_gain and has_per_round_error_suppression:
        verdict = "MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS"
    else:
        verdict = "NO_ENCODED_SHOR_GAIN"

    total_wall_time_s = float(m_count * noise.syndrome_rounds * noise.round_time_s)
    return dict(
        schema="neutral_atom/encoded-shor21-hybrid-6logical-v1",
        validation="physical_validation_pending",
        status="completed",
        verdict=verdict,
        model_conditional_gain=bool(verdict == "MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS"),
        statistically_significant_direct_gain=has_stat_sig_gain,
        shor_is_error_corrected_hybrid=True,
        full_physical_nonclifford_simulated=False,
        hybrid_simulation_boundary=(
            "6 logical qubits (1 reused control + 5 work) encoded as 6 x d=3 hook-free rotated "
            "surface-code patches (102 physical atoms bare floor > 100-atom target, excluding "
            "routing & magic-state factories). Every Shor round runs real 102-physical-qubit Stim "
            "syndrome extraction + cross-patch transversal CNOT + PyMatching MWPM decoding, and "
            "injects decoded residual logical errors directly into the 6-logical-qubit statevector "
            "and 21 = 3 x 7 continued-fraction recovery. Non-Clifford controlled modular "
            "multiplication arithmetic runs at the logical statevector level (with optional "
            "magic-state fault rate), NOT as physical Stim simulation of 28,226 Beauregard gates."
        ),
        problem=dict(
            modulus=DEFAULT_MODULUS,
            base=DEFAULT_BASE,
            expected_factors=[3, 7],
            true_order_diagnostic=true_multiplicative_order(DEFAULT_BASE, DEFAULT_MODULUS),
            counting_rounds=m_count,
            max_multiplier=max_multiplier,
        ),
        resource_accounting=dict(
            logical_qubits=N_LOGICAL_SHOR21,
            logical_layout="1 reused control (L_ctrl) + 5 work (L_work[0..4])",
            surface_code_distance=3,
            verified_graphlike_distance_d_eff=int(d_eff_observed),
            physical_qubits_per_patch=PHYSICAL_PER_D3_PATCH,
            physical_qubits_bare_floor=PHYSICAL_BARE_FLOOR_SHOR21,
            exceeds_100_atom_target=True,
            excluded_overheads=[
                "cross_patch_routing_ancilla_patches",
                "magic_state_distillation_factories",
                "reservoir_loading_redundancy",
            ],
            syndrome_rounds_per_shor_round=int(noise.syndrome_rounds),
            physical_cx_per_shor_round_per_sector=int(n_cx_per_round),
            physical_measurements_per_shor_round_per_sector=int(n_meas_per_round),
            estimated_circuit_duration_s=total_wall_time_s,
        ),
        apparatus_noise=dict(
            label=noise.label,
            apparatus_kind=noise.apparatus_kind,
            source_summary=noise.source_summary,
            p_2q=float(noise.p_2q),
            has_15_pauli_channel=noise.pauli2 is not None,
            p_2q_total=float(sum(noise.pauli2)) if noise.pauli2 is not None else float(noise.p_2q),
            p_1q=float(noise.p_1q),
            idle_p_per_round=float(noise.idle_p_per_round),
            effective_readout_p=float(noise.effective_readout_p()),
            uses_poisson_fluorescence=noise.uses_poisson_fluorescence(),
            photon_bright=noise.photon_bright,
            photon_dark=noise.photon_dark,
            photon_threshold=noise.photon_threshold,
            p_leak_per_2q=float(noise.p_leak_per_2q),
            p_loss_per_meas=float(noise.p_loss_per_meas),
            loss_handling=noise.loss_handling,
            non_clifford_logical_error_per_round=float(noise.non_clifford_logical_error_per_round),
            round_time_s=float(noise.round_time_s),
        ),
        shots=int(shots),
        seed=int(seed),
        round_cnot_schedule=round_cnot_schedule,
        syndrome_decoding_stats=dict(
            total_round_samples=int(total_round_samples),
            total_detector_events=int(total_det_events),
            total_photon_disagreements=int(total_photon_disagreements),
            encoded_round_logical_x_error_rate=_rate_record(dec_any_z, total_round_samples),
            encoded_round_logical_z_error_rate=_rate_record(dec_any_x, total_round_samples),
            encoded_round_any_logical_error_rate=_rate_record(enc_any_err, total_round_samples),
            raw_undecoded_round_x_error_rate=_rate_record(raw_any_z, total_round_samples),
            raw_undecoded_round_z_error_rate=_rate_record(raw_any_x, total_round_samples),
            bare_round_any_error_rate=_rate_record(bare_any_err, total_round_samples),
        ),
        encoded_102q=encoded_res,
        bare_6q=bare_res,
        raw_102q_no_decoder=raw_ablation_res,
        representative_trace=rep_trace,
        comparison=dict(
            direct_factor_delta_encoded_minus_bare=float(enc_direct - bare_direct),
            extended_factor_delta_encoded_minus_bare=float(enc_ext - bare_ext),
            encoded_beats_bare_direct=has_direct_gain,
            encoded_beats_bare_per_round_error=has_per_round_error_suppression,
            decoder_beats_raw_direct=(
                bool(
                    enc_direct
                    > raw_ablation_res["direct_factor_success_given_placement"]["rate"]
                )
                if raw_ablation_res is not None
                else None
            ),
        ),
    )
