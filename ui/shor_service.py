"""Shor factoring backend service & isolated worker for AtomLab UI."""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

UI = Path(__file__).resolve().parent
ROOT = UI.parent
if str(ROOT / "code") not in sys.path:
    sys.path.insert(0, str(ROOT / "code"))

SHOR_PRESETS = {
    "rsa5_21_5plus11": dict(
        label="N=21 · 5+11 审计基准 (16q 标准 QPE)",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="standard_qpe",
        noise_scope="ideal",
        physics_source="ref:ce",
        shots=2000,
        seed=20261223,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
    "rsa4_15": dict(
        label="N=15 · 4+8 快速基准 (12q 标准 QPE)",
        modulus=15,
        base=7,
        counting_qubits=8,
        qft_architecture="standard_qpe",
        noise_scope="ideal",
        physics_source="ref:ce_cold",
        shots=1000,
        seed=42,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
    "rsa6_35": dict(
        label="N=35 · 6+12 扩展基准 (18q 标准 QPE)",
        modulus=35,
        base=2,
        counting_qubits=12,
        qft_architecture="standard_qpe",
        noise_scope="ideal",
        physics_source="ref:ce_cold",
        shots=1000,
        seed=42,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
    "rsa8_143_sc": dict(
        label="N=143 · 8+16 半经典 QFT (9q 态矢量)",
        modulus=143,
        base=2,
        counting_qubits=16,
        qft_architecture="semiclassical_qft",
        noise_scope="ideal",
        physics_source="ref:ce_cold",
        shots=600,
        seed=42,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
    "rsa10_1003_sc": dict(
        label="N=1003 · 10+20 半经典 QFT (11q 态矢量)",
        modulus=1003,
        base=2,
        counting_qubits=20,
        qft_architecture="semiclassical_qft",
        noise_scope="ideal",
        physics_source="ref:ce_cold",
        shots=400,
        seed=42,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
}

REF_SOURCE_LABELS = {
    "ce": "参考 · 70S-CE (201.98 μK · 相机)",
    "ce_cold": "参考 · 70S-CE-Cold (5 μK 假设 · 相机)",
    "thermal": "参考 · 70S-Thermal (201.98 μK · 独立读出)",
    "cold": "参考 · 70S-Cold (5 μK 假设 · 独立读出)",
}


def _is_odd_composite(n: int) -> bool:
    if type(n) is not int or n < 15 or n % 2 == 0:
        return False
    limit = math.isqrt(n)
    for d in range(3, limit + 1, 2):
        if n % d == 0:
            return True
    return False


def _suggested_bases(n: int, limit: int = 8) -> list[int]:
    bases = []
    for a in range(2, min(n, 200)):
        if math.gcd(a, n) == 1:
            bases.append(a)
            if len(bases) >= limit:
                break
    return bases


def list_physics_sources(root: Path = ROOT, reference_dir: Path | None = None, runs_dir: Path | None = None) -> list[dict]:
    """List available upstream L1-L5 physics runs for Shor noise injection."""
    ref_dir = reference_dir or (root / "results/week2")
    r_dir = runs_dir or (root / "runs/ui")
    sources = []
    for name, label in REF_SOURCE_LABELS.items():
        path = ref_dir / "d_handoff" / name
        if (path / "L4/mapping.json").is_file():
            sources.append(dict(id=f"ref:{name}", label=label, kind="reference", path=path.as_posix()))

    # Include full local L1-L5 70S-CE run if present (contains L1/L2/L3/L4/L5 artifacts)
    for local_name, label in (
        ("phase4-70s-ce", "本机完整 L1–L5 · phase4-70s-ce (70S-CE)"),
        ("shor21-physics-ce", "本机完整 L1–L5 · shor21-physics-ce (70S-CE)"),
    ):
        cand = root / "runs" / local_name
        if (cand / "L4/mapping.json").is_file():
            sources.append(dict(id=f"local:{local_name}", label=label, kind="local_full", path=cand.as_posix()))

    if r_dir.is_dir():
        for ready in sorted(r_dir.glob("*/ready"), reverse=True):
            key = ready.parent.name
            if key.startswith("shor-"):
                continue
            out = ready.parent / "output"
            if (out / "L4/mapping.json").is_file():
                sources.append(dict(id=f"ui:{key}", label=f"本机光学台 · {key}", kind="ui_run", path=out.as_posix()))
    return sources


def resolve_physics_source(source_id: str, root: Path = ROOT, reference_dir: Path | None = None, runs_dir: Path | None = None) -> Path:
    for item in list_physics_sources(root, reference_dir, runs_dir):
        if item["id"] == source_id:
            return Path(item["path"])
    raise ValueError(f"无效的上游物理运行源：{source_id}")


def estimate_payload(payload: dict) -> dict:
    """Fast synchronous resource & input feasibility check for arbitrary odd composite N."""
    from neutral_atom.layers.l5_circuit.shor.arithmetic import compile_shor_gate_budget, estimate_shor_resources
    from neutral_atom.layers.l5_circuit.shor.circuit import true_multiplicative_order

    if not isinstance(payload, dict):
        raise ValueError("参数格式错误")
    raw_n = payload.get("modulus", 21)
    if type(raw_n) is not int or raw_n < 15 or raw_n > 10**9:
        return dict(valid=False, error="模数 N 需为 15 至 10^9 之间的奇合数。")
    if raw_n % 2 == 0:
        return dict(valid=False, error=f"N={raw_n} 为偶数（可直接除以 2），请输入奇合数（如 15, 21, 35, 143, 1003）。")
    if not _is_odd_composite(raw_n):
        return dict(valid=False, error=f"N={raw_n} 为素数，请输入奇合数（如 15, 21, 35, 143, 1003, 10403）。")

    n_work = raw_n.bit_length()
    raw_m = payload.get("counting_qubits")
    m_count = 2 * n_work if raw_m is None else raw_m
    if type(m_count) is not int or m_count < 4 or m_count > 64:
        return dict(valid=False, error="控制位数 m 需为 4 至 64 的整数。")

    suggested = _suggested_bases(raw_n)
    raw_a = payload.get("base", suggested[0] if suggested else 2)
    base_error = None
    gcd_val = None
    order_diag = None
    if type(raw_a) is not int or not (2 <= raw_a < raw_n):
        base_error = f"底数 a 需满足 2 ≤ a < {raw_n}。"
    else:
        gcd_val = math.gcd(raw_a, raw_n)
        if gcd_val != 1:
            base_error = f"a={raw_a} 与 N={raw_n} 不互素，gcd({raw_a}, {raw_n}) = {gcd_val}（直接得到因子，无需量子寻阶）。"
        elif raw_n <= 4095:
            order_diag = true_multiplicative_order(raw_a, raw_n)

    arch = payload.get("qft_architecture", "standard_qpe")
    if arch not in ("standard_qpe", "semiclassical_qft"):
        arch = "standard_qpe"

    std_feasible = raw_n <= 63 and (m_count + n_work) <= 20
    sc_feasible = raw_n <= 4095 and 4 <= m_count <= 24
    alg_qubits = m_count + n_work
    beau_qubits = 2 * n_work + 3

    est = estimate_shor_resources(raw_n)
    compiled_cz = None
    compiled_1q = None
    iqft_cz = None
    if std_feasible and base_error is None:
        gb = compile_shor_gate_budget(raw_n, raw_a, m_count)
        compiled_cz = gb["full_circuit_totals"]["cz_count"]
        compiled_1q = gb["full_circuit_totals"]["single_qubit_count"]
        iqft_cz = gb["iqft_totals"]["cz_count"]

    if arch == "standard_qpe":
        sim_qubits = alg_qubits if std_feasible else None
        sim_ram_mib = ((1 << alg_qubits) * 16 / (1024**2)) if alg_qubits <= 40 else None
        can_run = std_feasible and base_error is None
    else:
        sim_qubits = (n_work + 1) if sc_feasible else None
        sim_ram_mib = ((1 << (n_work + 1)) * 16 / (1024**2)) if n_work <= 30 else None
        can_run = sc_feasible and base_error is None

    return dict(
        valid=base_error is None,
        error=base_error,
        modulus=raw_n,
        base=raw_a,
        gcd=gcd_val,
        suggested_bases=suggested,
        order_diagnostic=order_diag,
        work_qubits=n_work,
        counting_qubits=m_count,
        algorithm_circuit_qubits=alg_qubits,
        compiler_resource_qubits=beau_qubits,
        qft_architecture=arch,
        actually_simulated_statevector_qubits=sim_qubits,
        simulated_statevector_ram_mib=sim_ram_mib,
        standard_qpe_feasible=std_feasible,
        semiclassical_feasible=sc_feasible,
        can_run_simulation=can_run,
        compiled_beauregard_cz=compiled_cz,
        compiled_beauregard_1q=compiled_1q,
        iqft_native_cz=iqft_cz,
        analytic_estimate=est,
    )


def check_shor(p: dict, root: Path = ROOT, reference_dir: Path | None = None, runs_dir: Path | None = None) -> dict:
    """Validate and normalize a Shor run request from AtomLab UI."""
    if not isinstance(p, dict):
        raise ValueError("参数格式错误")
    allowed_keys = {
        "modulus",
        "base",
        "counting_qubits",
        "qft_architecture",
        "noise_scope",
        "physics_source",
        "shots",
        "seed",
        "max_multiplier",
        "loading_mode",
        "reservoir_sites",
        "rearrangement_mode",
        "include_five_logical",
        "qec_shots",
        "noise_overrides",
        "scan",
    }
    extra = set(p) - allowed_keys
    if extra:
        raise ValueError(f"包含未知参数字段：{sorted(extra)}")

    modulus = p.get("modulus", 21)
    base = p.get("base", 2)
    arch = p.get("qft_architecture", "standard_qpe")
    if arch not in ("standard_qpe", "semiclassical_qft"):
        raise ValueError("qft_architecture 必须为 standard_qpe 或 semiclassical_qft")
    if not _is_odd_composite(modulus):
        raise ValueError("模数 N 必须为 ≥ 15 的奇合数")
    if type(base) is not int or not (2 <= base < modulus) or math.gcd(base, modulus) != 1:
        raise ValueError("底数 a 必须满足 2 ≤ a < N 且与 N 互素")

    n_work = modulus.bit_length()
    m_count = p.get("counting_qubits", 2 * n_work)
    if type(m_count) is not int:
        raise ValueError("控制位数 m 必须为整数")
    if arch == "standard_qpe":
        if modulus > 63 or m_count < 4 or m_count + n_work > 20:
            raise ValueError("标准 QPE 模式要求 N ≤ 63 且 m + n ≤ 20（更大模数请切换半经典 QFT）")
    else:
        if modulus > 4095 or not (4 <= m_count <= 24):
            raise ValueError("半经典 QFT 模式要求 N ≤ 4095 且 4 ≤ m ≤ 24")

    noise_scope = p.get("noise_scope", "ideal")
    if noise_scope not in ("ideal", "qft_only", "beauregard_gate_budget_surrogate"):
        raise ValueError("无效的噪声模式")

    shots = p.get("shots", 1000)
    seed = p.get("seed", 20261223)
    max_mult = p.get("max_multiplier", 4)
    if type(shots) is not int or not (50 <= shots <= 20000):
        raise ValueError("shots 需在 50 至 20,000 之间")
    if type(seed) is not int or not (0 <= seed <= 2147483647):
        raise ValueError("seed 需为 0 至 2,147,483,647 的整数")
    if type(max_mult) is not int or not (1 <= max_mult <= 16):
        raise ValueError("max_multiplier 需为 1 至 16 的整数")

    physics_source = p.get("physics_source")
    if noise_scope != "ideal" or p.get("include_five_logical") or p.get("scan"):
        if not physics_source:
            raise ValueError("物理噪声、扫描或五逻辑存储对照需要指定上游物理运行源")
        resolve_physics_source(physics_source, root, reference_dir, runs_dir)

    loading_mode = p.get("loading_mode", "not_connected")
    if loading_mode not in ("not_connected", "bernoulli_from_l2"):
        raise ValueError("无效的 loading_mode")
    reservoir_sites = p.get("reservoir_sites")
    if loading_mode == "bernoulli_from_l2":
        if type(reservoir_sites) is not int or not (1 <= reservoir_sites <= 10000):
            raise ValueError("启用 L2 装载时需提供 1 至 10,000 的储备位点数 reservoir_sites")
    else:
        reservoir_sites = None

    rearr_mode = p.get("rearrangement_mode", "not_connected")
    if rearr_mode not in ("not_connected", "d100_p50_extrapolation"):
        raise ValueError("无效的 rearrangement_mode")

    include_five_logical = p.get("include_five_logical", False)
    if type(include_five_logical) is not bool:
        raise ValueError("include_five_logical 必须为布尔值")
    qec_shots = p.get("qec_shots", 5000)
    if type(qec_shots) is not int or not (200 <= qec_shots <= 20000):
        raise ValueError("qec_shots 需在 200 至 20,000 之间")

    overrides = p.get("noise_overrides") or {}
    if not isinstance(overrides, dict):
        raise ValueError("noise_overrides 格式错误")
    clean_overrides = {}
    override_bounds = {
        "cz_error_scale": (0.0, 10.0),
        "leakage_scale": (0.0, 10.0),
        "single_qubit_scale": (0.0, 10.0),
        "cz_total_error_override": (0.0, 1.0),
        "transport_retention_override": (0.0, 1.0),
        "readout_bright_retention_override": (0.0, 1.0),
        "readout_flip_override": (0.0, 0.5),
    }
    for k, v in overrides.items():
        if k not in override_bounds:
            raise ValueError(f"不支持的噪声覆盖项：{k}")
        if type(v) not in (int, float) or not math.isfinite(float(v)):
            raise ValueError(f"噪声覆盖项 {k} 必须为有限数值")
        lo, hi = override_bounds[k]
        if not (lo <= float(v) <= hi):
            raise ValueError(f"噪声覆盖项 {k} 超出范围 [{lo}, {hi}]")
        clean_overrides[k] = float(v)

    scan = p.get("scan")
    clean_scan = None
    if scan is not None:
        if not isinstance(scan, dict):
            raise ValueError("scan 参数格式错误")
        axis = scan.get("axis")
        if axis not in ("cz_total_error", "readout_bright_retention", "readout_flip"):
            raise ValueError("不支持的 Shor 扫描变量")
        points = scan.get("points")
        if not isinstance(points, list) or not (2 <= len(points) <= 12):
            raise ValueError("扫描点数需在 2 至 12 之间")
        clean_pts = []
        for x in points:
            if type(x) not in (int, float) or not math.isfinite(float(x)) or not (0.0 <= float(x) <= 1.0):
                raise ValueError("扫描点数值无效")
            clean_pts.append(float(x))
        if axis == "readout_flip" and any(x > 0.5 for x in clean_pts):
            raise ValueError("读出翻转扫描点不得超过 0.5")
        clean_scan = dict(axis=axis, points=clean_pts)

    return dict(
        modulus=modulus,
        base=base,
        counting_qubits=m_count,
        qft_architecture=arch,
        noise_scope=noise_scope,
        physics_source=physics_source,
        shots=shots,
        seed=seed,
        max_multiplier=max_mult,
        loading_mode=loading_mode,
        reservoir_sites=reservoir_sites,
        rearrangement_mode=rearr_mode,
        include_five_logical=include_five_logical,
        qec_shots=qec_shots,
        noise_overrides=clean_overrides,
        scan=clean_scan,
    )


def _run_worker(work_dir: Path) -> None:
    """Isolated subprocess worker executing Shor simulation, optional scan, and optional 5-patch QEC."""
    import numpy as np

    from neutral_atom.io import read, write
    from neutral_atom.layers.l5_circuit.shor.noise import (
        apply_noise_overrides,
        execute_shor,
        load_l1_l5_noise_profile,
        run_noisy_shor,
    )
    from neutral_atom.layers.l5_circuit.shor.semiclassical import run_semiclassical_shor
    from neutral_atom.qec import compare_multi_patch_memory
    from neutral_atom.qec_mapping import build_extended_noise

    spec = read(work_dir / "job_spec.json")
    p = spec["params"]
    physics_dir = Path(spec["physics_path"]) if spec.get("physics_path") else None
    out_dir = work_dir / "output"

    rearr_mode = "external_batch_report" if p["rearrangement_mode"] == "d100_p50_extrapolation" else "not_connected"
    rearr_report = str((ROOT / "results/d100_pr22/500us/report.json").resolve()) if rearr_mode == "external_batch_report" else None
    rearr_scenario = "p50" if rearr_mode == "external_batch_report" else None

    shor_cfg = dict(
        schema="neutral_atom/shor-config-v1",
        modulus=p["modulus"],
        base=p["base"],
        counting_qubits=p["counting_qubits"],
        qft_architecture=p["qft_architecture"],
        shots=p["shots"],
        seed=p["seed"],
        max_multiplier=p["max_multiplier"],
        noise_scope=p["noise_scope"],
        physics_run=str(physics_dir) if (physics_dir and p["noise_scope"] != "ideal") else None,
        loading_mode=p["loading_mode"],
        reservoir_sites=p["reservoir_sites"],
        rearrangement_mode=rearr_mode,
        rearrangement_report=rearr_report,
        rearrangement_scenario=rearr_scenario,
        decimal_resource_modulus=10403,
    )
    cfg_path = work_dir / "shor_config.json"
    write(cfg_path, shor_cfg)

    execute_shor(
        cfg_path,
        out_dir,
        ideal_only=(p["noise_scope"] == "ideal"),
        physics_run=physics_dir if p["noise_scope"] != "ideal" else None,
        noise_scope=p["noise_scope"],
        noise_overrides=p["noise_overrides"] or None,
    )

    # Optional independent 5-patch d=3 logical storage verification (explicitly decoupled from Shor)
    if p["include_five_logical"] and physics_dir is not None:
        mapping = read(physics_dir / "L4/mapping.json")
        comp_path = physics_dir / "L5/comparison.json"
        comp_ref = read(comp_path) if comp_path.is_file() else read(physics_dir / "report.json").get("comparison", {})
        rounds = int(comp_ref.get("rounds", 3))
        duration_s = float(comp_ref.get("duration_s", 60e-6))
        round_time_s = duration_s / rounds if rounds > 0 else 20e-6
        bare_exact = comp_ref.get("bare_exact")
        if bare_exact is not None and 0.0 < float(bare_exact) < 0.5 and duration_s > 0:
            idle_rate = -math.log1p(-2.0 * float(bare_exact)) / (2.0 * duration_s)
        else:
            idle_rate = 20.0
        phys_q = dict(rounds=rounds, idle_flip_rate_hz=idle_rate)
        mach_q = dict(round_time_s=round_time_s)
        prec_q = dict(shots=p["qec_shots"], seed=p["seed"])
        mem_dir = out_dir / "five_logical_memory"
        cond_rep = compare_multi_patch_memory(
            mem_dir / "conditional_pauli",
            phys_q,
            mach_q,
            prec_q,
            gate_p=dict(pauli2=mapping["cx_pauli_channel_2"]),
            n_patches=5,
        )
        optics = None
        for cand in (physics_dir / "L4/raman_schedule.json", physics_dir / "L1/optical_schedule.json"):
            if cand.is_file():
                optics = read(cand)
                break
        raman_npz = None
        npz_path = physics_dir / "L4/raman_thermal.npz"
        if npz_path.is_file():
            with np.load(npz_path, allow_pickle=False) as z:
                raman_npz = {k: z[k].copy() for k in z.files}
        cam_path = physics_dir / "L5/camera.json"
        camera = read(cam_path) if cam_path.is_file() else read(physics_dir / "report.json").get("camera")
        ext_noise = build_extended_noise(mapping, optics=optics, raman_npz=raman_npz, camera=camera, loss_mode="depolarize_bound")
        ext_rep = compare_multi_patch_memory(
            mem_dir / "extended_leakage_bound",
            phys_q,
            mach_q,
            prec_q,
            extended_noise=ext_noise,
            n_patches=5,
        )
        write(
            mem_dir / "summary.json",
            dict(
                schema="neutral_atom/five-logical-memory-audit-v1",
                validation="physical_validation_pending",
                source_physics_run=physics_dir.as_posix(),
                coupled_to_shor_circuit=False,
                shor_is_error_corrected=False,
                n_patches=5,
                distance=3,
                total_physical_qubits=85,
                fits_within_100_atom_target=True,
                conditional_pauli=cond_rep,
                extended_leakage_bound=ext_rep,
            ),
        )

    # Optional 1D sensitivity sweep
    if p["scan"] is not None and physics_dir is not None:
        axis = p["scan"]["axis"]
        points = p["scan"]["points"]
        base_prof = load_l1_l5_noise_profile(physics_dir)
        rows = []
        scan_scope = "qft_only" if p["noise_scope"] == "ideal" else p["noise_scope"]
        for idx, val in enumerate(points):
            ov = dict(
                transport_retention_override=1.0,
                single_qubit_scale=0.0,
            )
            if axis == "cz_total_error":
                ov.update(
                    cz_total_error_override=val,
                    readout_bright_retention_override=1.0,
                    readout_flip_override=0.0,
                )
                prof = apply_noise_overrides(base_prof, ov)
                prof["readout"]["dark_survival_per_atom"] = 1.0
            elif axis == "readout_bright_retention":
                ov.update(
                    cz_error_scale=0.0,
                    leakage_scale=0.0,
                    readout_bright_retention_override=val,
                    readout_flip_override=0.0,
                )
                prof = apply_noise_overrides(base_prof, ov)
                prof["readout"]["dark_survival_per_atom"] = 1.0
            else:
                ov.update(
                    cz_error_scale=0.0,
                    leakage_scale=0.0,
                    readout_bright_retention_override=1.0,
                    readout_flip_override=val,
                )
                prof = apply_noise_overrides(base_prof, ov)
                prof["readout"]["dark_survival_per_atom"] = 1.0

            if p["qft_architecture"] == "semiclassical_qft":
                out_pt = run_semiclassical_shor(
                    p["modulus"],
                    p["base"],
                    p["counting_qubits"],
                    noise_profile=prof,
                    noise_scope=scan_scope,
                    shots=p["shots"],
                    seed=p["seed"] + idx,
                    max_multiplier=p["max_multiplier"],
                )["result"]
            else:
                out_pt = run_noisy_shor(
                    p["modulus"],
                    p["base"],
                    p["counting_qubits"],
                    prof,
                    noise_scope=scan_scope,
                    shots=p["shots"],
                    seed=p["seed"] + idx,
                    max_multiplier=p["max_multiplier"],
                )["result"]
            gl_d = out_pt["given_layout_factor_success_direct"]
            gl_e = out_pt["given_layout_factor_success_extended"]
            rows.append(
                dict(
                    param_value=val,
                    readable_shots=out_pt["readable_shots"],
                    attempts=out_pt["attempts"],
                    direct_rate=gl_d["rate"] if gl_d else 0.0,
                    direct_wilson95=gl_d["wilson95"] if gl_d else [0.0, 0.0],
                    extended_rate=gl_e["rate"] if gl_e else 0.0,
                    extended_wilson95=gl_e["wilson95"] if gl_e else [0.0, 0.0],
                )
            )
        write(
            out_dir / "shor_scan.json",
            dict(
                schema="neutral_atom/shor-ui-scan-v1",
                validation="physical_validation_pending",
                axis=axis,
                noise_scope=scan_scope,
                qft_architecture=p["qft_architecture"],
                shots_per_point=p["shots"],
                rows=rows,
            ),
        )


def simulate_shor(
    key: str,
    raw_params: dict,
    *,
    root: Path = ROOT,
    reference_dir: Path | None = None,
    runs_dir: Path | None = None,
    cancel_event=None,
    set_phase=None,
) -> Path:
    """Launch an isolated Shor worker subprocess into runs/ui/<key>/."""
    p = check_shor(raw_params, root, reference_dir, runs_dir)
    r_dir = runs_dir or (root / "runs/ui")
    work = r_dir / key
    work.mkdir(parents=True)
    physics_path = (
        str(resolve_physics_source(p["physics_source"], root, reference_dir, runs_dir))
        if p.get("physics_source")
        else None
    )
    (work / "params.json").write_text(json.dumps(p, indent=2), encoding="utf-8")
    (work / "job_spec.json").write_text(json.dumps(dict(params=p, physics_path=physics_path), indent=2), encoding="utf-8")

    env = dict(os.environ, MPLBACKEND="Agg", PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1")
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(root / "code"), str(root), env.get("PYTHONPATH")]))
    if set_phase:
        set_phase("计算 Shor 线路")
    with (work / "run.log").open("w", encoding="utf-8") as log:
        with subprocess.Popen(
            [sys.executable, str(UI / "shor_service.py"), "--worker", str(work)],
            cwd=root,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
        ) as proc:
            deadline = time.monotonic() + 900
            while proc.poll() is None:
                if (cancel_event is not None and cancel_event.wait(0.2)) or time.monotonic() >= deadline:
                    proc.kill()
                    raise RuntimeError("Shor 仿真中止或超时")
                if cancel_event is None:
                    time.sleep(0.2)
            if proc.returncode:
                raise subprocess.CalledProcessError(proc.returncode, ["shor_service.py", "--worker"])
    load_shor_result(work)
    (work / "ready").touch()
    return work


def _compact_spectrum(shor_dir: Path) -> dict:
    """Build a compact UI-friendly spectrum payload (<= 512 bins + exact top peaks)."""
    for fname in ("noisy_distribution.json", "ideal_distribution.json", "semiclassical_distribution.json"):
        path = shor_dir / fname
        if not path.is_file():
            continue
        dist = json.loads(path.read_text(encoding="utf-8"))
        Q = int(dist["Q"])
        ideal_arr = dist.get("ideal_probabilities") or dist.get("probabilities")
        obs_arr = dist.get("observed_counts")
        readable = int(dist.get("readable_shots", sum(obs_arr) if obs_arr else 0))

        bins_ideal = None
        bins_obs = None
        if ideal_arr is not None:
            step = max(1, math.ceil(len(ideal_arr) / 512))
            bins_ideal = [
                [i, float(sum(ideal_arr[i : i + step]))]
                for i in range(0, len(ideal_arr), step)
            ]
        if obs_arr is not None and readable > 0:
            step = max(1, math.ceil(len(obs_arr) / 512))
            bins_obs = [
                [i, float(sum(obs_arr[i : i + step])) / readable]
                for i in range(0, len(obs_arr), step)
            ]
        elif dist.get("observed_sparse") and readable > 0:
            # Sparse distribution for large Q (semiclassical_qft with m > 12)
            n_bins = 256
            bucket_w = Q / n_bins
            agg = [0.0] * n_bins
            for y_val, cnt in dist["observed_sparse"]:
                b_idx = min(n_bins - 1, int(y_val / bucket_w))
                agg[b_idx] += cnt / readable
            bins_obs = [[int(i * bucket_w), v] for i, v in enumerate(agg)]
        return dict(
            source_file=fname,
            Q=Q,
            readable_shots=readable,
            bins_ideal=bins_ideal,
            bins_obs=bins_obs,
            top_peaks=dist.get("top_peaks") or dist.get("exact_theory", {}).get("top_peaks") or [],
        )
    return dict(source_file=None, Q=0, readable_shots=0, bins_ideal=None, bins_obs=None, top_peaks=[])


def load_shor_result(work_dir: Path) -> dict:
    """Load persisted Shor run outputs into a compact JSON response for AtomLab UI."""
    work_dir = Path(work_dir)
    out_dir = work_dir / "output"
    report = json.loads((out_dir / "report.json").read_text(encoding="utf-8"))
    params = json.loads((work_dir / "params.json").read_text(encoding="utf-8"))
    res_est_path = out_dir / "resource_estimate.json"
    res_est = json.loads(res_est_path.read_text(encoding="utf-8")) if res_est_path.is_file() else {}
    shor_dir = out_dir / "L5/shor"
    spectrum = _compact_spectrum(shor_dir)

    sample_attempts = []
    attempts_path = shor_dir / "attempts.csv"
    if attempts_path.is_file():
        with attempts_path.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            for idx, row in enumerate(reader):
                if idx >= 40:
                    break
                sample_attempts.append(row)

    five_mem_path = out_dir / "five_logical_memory/summary.json"
    five_mem = json.loads(five_mem_path.read_text(encoding="utf-8")) if five_mem_path.is_file() else None
    scan_path = out_dir / "shor_scan.json"
    scan = json.loads(scan_path.read_text(encoding="utf-8")) if scan_path.is_file() else None

    return dict(
        key=work_dir.name,
        params=params,
        validation=report.get("validation", "physical_validation_pending"),
        scope=report.get("scope"),
        shor=report["shor"],
        noise_profile=report.get("noise_profile"),
        resource_estimate=res_est,
        spectrum=spectrum,
        sample_attempts=sample_attempts,
        five_logical_memory=five_mem,
        scan=scan,
        has_csv=attempts_path.is_file(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", type=Path, required=True)
    args = parser.parse_args()
    _run_worker(args.worker)
