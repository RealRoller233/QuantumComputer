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
    "rsa5_21_beauregard_exact": dict(
        label="N=21 · 13q Beauregard 真实逐门原生 1Q+CZ (20 shots)",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="beauregard_gate_by_gate",
        noise_scope="ideal",
        physics_source="ref:ce",
        shots=20,
        seed=42,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
    ),
    "rsa5_21_full_l1_l5_native": dict(
        label="N=21 · 全流程 L1–L5 + 原生 16q 重排 (qft_only)",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="standard_qpe",
        noise_scope="qft_only",
        physics_source="ref:ce",
        shots=600,
        seed=20261223,
        max_multiplier=4,
        loading_mode="bernoulli_from_l2",
        reservoir_sites=44,
        rearrangement_mode="native_shor_planner",
        include_five_logical=True,
    ),
    "rsa5_21_upgraded_100atom": dict(
        label="N=21 · 升级目标假设：100 原子课程改造版 (L1–L5 + 五逻辑验收)",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="standard_qpe",
        noise_scope="qft_only",
        physics_source="target:course_100atom",
        shots=600,
        seed=20261224,
        max_multiplier=4,
        loading_mode="bernoulli_from_l2",
        reservoir_sites=240,
        rearrangement_mode="native_shor_planner",
        include_five_logical=True,
    ),
    "rsa5_21_rb5000_encoded_6logical": dict(
        label="N=21 · RB5000 装置耦合 6 逻辑位(102 原子)逐轮纠错 Shor-21",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="semiclassical_qft",
        noise_scope="ideal",
        physics_source="apparatus:rb5000",
        shots=200,
        seed=20261224,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
        include_encoded_6logical=True,
    ),
    "rsa5_21_ce_encoded_6logical": dict(
        label="N=21 · 70S-CE 装置噪声耦合 6 逻辑位(102 原子)编码 Shor-21 对照",
        modulus=21,
        base=2,
        counting_qubits=11,
        qft_architecture="semiclassical_qft",
        noise_scope="qft_only",
        physics_source="ref:ce",
        shots=200,
        seed=20261224,
        max_multiplier=4,
        loading_mode="not_connected",
        reservoir_sites=None,
        rearrangement_mode="not_connected",
        include_five_logical=False,
        include_encoded_6logical=True,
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

    # Real RB5000 5000-atom apparatus config (for 6-logical-qubit 102-atom encoded Shor-21)
    rb5000_cfg = root / "configs/machine/rb5000.json"
    if rb5000_cfg.is_file():
        sources.append(dict(
            id="apparatus:rb5000",
            label="装置 · RB5000 五千原子阵列 (64×64 主阵列 · 实装 6×17=102 原子 · 泊松荧光)",
            kind="rb5000_apparatus",
            path=rb5000_cfg.as_posix(),
        ))

    # Upgraded hardware target assumption profiles (strictly tagged non-calibrated targets)
    for tid, fname, label in (
        ("target:course_100atom", "course_100atom_subthreshold.json", "目标假设 · 100 原子课程改造版 (240 阱 · 2 W · 0.2% 2Q/读出 · 非实测)"),
        ("target:ft_shor21", "ft_shor21_target.json", "目标假设 · 容错 Shor-21 远期包络 (0.1% 2Q/读出 · 非实测)"),
    ):
        cand = root / "configs/upgraded" / fname
        if cand.is_file():
            sources.append(dict(id=tid, label=label, kind="upgraded_target", path=cand.as_posix()))

    # Include full local L1-L5 70S-CE & short-range candidate runs if present (with L4 Raman 1Q + L1/ce)
    local_candidates = [
        ("phase4-70s-ce", "本机完整 L1–L5（含 L4 Raman 1Q）· phase4-70s-ce"),
        ("shor21-physics-ce", "本机完整 L1–L5（含 L4 Raman 1Q）· shor21-physics-ce"),
        ("short-range-70s", "本机短距候选 70S（PR #27）· short-range-70s"),
    ]
    runs_root = root / "runs"
    if runs_root.is_dir():
        for extra_dir in sorted(runs_root.glob("*short*")):
            if extra_dir.is_dir() and extra_dir.name not in {n for n, _ in local_candidates}:
                local_candidates.append((extra_dir.name, f"本机短距候选 70S · {extra_dir.name}"))
    for local_name, label in local_candidates:
        cand = runs_root / local_name
        if (cand / "L4/mapping.json").is_file():
            has_raman = (cand / "L4/raman_thermal.npz").is_file()
            sources.append(dict(
                id=f"local:{local_name}",
                label=label,
                kind="local_full",
                has_l4_raman=has_raman,
                path=cand.as_posix(),
            ))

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
    if arch not in ("standard_qpe", "semiclassical_qft", "beauregard_gate_by_gate"):
        arch = "standard_qpe"

    std_feasible = raw_n <= 63 and (m_count + n_work) <= 20
    sc_feasible = raw_n <= 4095 and 4 <= m_count <= 24
    bg_feasible = raw_n <= 63 and (2 * n_work + 3) <= 15 and 4 <= m_count <= 16
    alg_qubits = m_count + n_work
    beau_qubits = 2 * n_work + 3

    est = estimate_shor_resources(raw_n)
    compiled_cz = None
    compiled_1q = None
    iqft_cz = None
    if (std_feasible or bg_feasible) and base_error is None:
        gb = compile_shor_gate_budget(raw_n, raw_a, m_count)
        compiled_cz = gb["full_circuit_totals"]["cz_count"]
        compiled_1q = gb["full_circuit_totals"]["single_qubit_count"]
        iqft_cz = gb["iqft_totals"]["cz_count"]

    if arch == "standard_qpe":
        sim_qubits = alg_qubits if std_feasible else None
        sim_ram_mib = ((1 << alg_qubits) * 16 / (1024**2)) if alg_qubits <= 40 else None
        can_run = std_feasible and base_error is None
    elif arch == "beauregard_gate_by_gate":
        sim_qubits = beau_qubits if bg_feasible else None
        sim_ram_mib = ((1 << beau_qubits) * 16 / (1024**2)) if beau_qubits <= 30 else None
        can_run = bg_feasible and base_error is None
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
        "include_encoded_6logical",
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
    if arch not in ("standard_qpe", "semiclassical_qft", "beauregard_gate_by_gate"):
        raise ValueError("qft_architecture 必须为 standard_qpe、semiclassical_qft 或 beauregard_gate_by_gate")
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
    elif arch == "beauregard_gate_by_gate":
        if modulus > 63 or (2 * n_work + 3) > 15 or not (4 <= m_count <= 16):
            raise ValueError("Beauregard 逐门原生 1Q+CZ 模式要求 N ≤ 63、2n+3 ≤ 15 且 4 ≤ m ≤ 16")
    else:
        if modulus > 4095 or not (4 <= m_count <= 24):
            raise ValueError("半经典 QFT 模式要求 N ≤ 4095 且 4 ≤ m ≤ 24")

    noise_scope = p.get("noise_scope", "ideal")
    if noise_scope not in ("ideal", "qft_only", "beauregard_gate_budget_surrogate", "full_compiled_gate_budget"):
        raise ValueError("无效的噪声模式")

    shots = p.get("shots", 20 if arch == "beauregard_gate_by_gate" else 1000)
    seed = p.get("seed", 20261223)
    max_mult = p.get("max_multiplier", 4)
    if arch == "beauregard_gate_by_gate":
        if type(shots) is not int or not (5 <= shots <= 200):
            raise ValueError("Beauregard 逐门原生模式每次执行数万物理门，shots 需在 5 至 200 之间")
    else:
        if type(shots) is not int or not (50 <= shots <= 20000):
            raise ValueError("shots 需在 50 至 20,000 之间")
    if type(seed) is not int or not (0 <= seed <= 2147483647):
        raise ValueError("seed 需为 0 至 2,147,483,647 的整数")
    if type(max_mult) is not int or not (1 <= max_mult <= 16):
        raise ValueError("max_multiplier 需为 1 至 16 的整数")

    physics_source = p.get("physics_source")
    include_encoded_6logical = p.get("include_encoded_6logical", False)
    if type(include_encoded_6logical) is not bool:
        raise ValueError("include_encoded_6logical 必须为布尔值")
    if noise_scope != "ideal" or p.get("include_five_logical") or include_encoded_6logical or p.get("scan"):
        if not physics_source:
            raise ValueError("物理噪声、扫描或纠错对照需要指定上游装置/物理运行源")
        resolve_physics_source(physics_source, root, reference_dir, runs_dir)
    if physics_source == "apparatus:rb5000" and (noise_scope != "ideal" or p.get("include_five_logical") or p.get("scan")):
        raise ValueError("RB5000 装置源请配合「理想基准 + 6 逻辑位编码 Shor-21 装置耦合」使用（无 70S L4/mapping.json）")
    if include_encoded_6logical and (modulus != 21 or base != 2):
        raise ValueError("6 逻辑位 (102 物理原子) 装置耦合逐轮纠错当前面向 N=21, a=2")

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
    if rearr_mode not in ("not_connected", "d100_p50_extrapolation", "rb5000_extrapolation", "native_shor_planner"):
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
        include_encoded_6logical=include_encoded_6logical,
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
    from neutral_atom.qec import (
        compare_multi_patch_memory,
        five_logical_transversal_clifford,
        verify_qec_gain_acceptance,
    )
    from neutral_atom.qec_mapping import build_extended_noise

    spec = read(work_dir / "job_spec.json")
    p = spec["params"]
    physics_dir = Path(spec["physics_path"]) if spec.get("physics_path") else None
    out_dir = work_dir / "output"

    if p["rearrangement_mode"] == "d100_p50_extrapolation":
        rearr_mode = "external_batch_report"
        rearr_report = str((ROOT / "results/d100_pr22/500us/report.json").resolve())
        rearr_scenario = "p50"
    elif p["rearrangement_mode"] == "rb5000_extrapolation":
        rearr_mode = "external_batch_report"
        rearr_report = str((ROOT / "results/rb5000/summary.json").resolve())
        rearr_scenario = None
    elif p["rearrangement_mode"] == "native_shor_planner":
        rearr_mode = "native_shor_planner"
        rearr_report = None
        rearr_scenario = None
    else:
        rearr_mode = "not_connected"
        rearr_report = None
        rearr_scenario = None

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
        rearrangement_trials=60 if rearr_mode == "native_shor_planner" else None,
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

    # Optional 6-logical-qubit (102-physical-atom) apparatus-coupled syndrome-decoded Shor-21
    if p.get("include_encoded_6logical") and physics_dir is not None:
        from neutral_atom.layers.l5_circuit.shor.apparatus_bridge import (
            run_70s_ce_encoded_shor21,
            run_rb5000_encoded_shor21,
            run_upgraded_target_encoded_shor21,
        )

        enc_dir = out_dir / "encoded_6logical"
        enc_dir.mkdir(exist_ok=True)
        enc_shots = min(int(p["shots"]), 400)
        src_id = str(p.get("physics_source") or "")
        if src_id == "apparatus:rb5000":
            n_trials = 6
            per_trial = max(1, (enc_shots + n_trials - 1) // n_trials)
            enc_summary = run_rb5000_encoded_shor21(
                physics_dir,
                n_apparatus_trials=n_trials,
                shots_per_trial=per_trial,
                seed=int(p["seed"]),
            )
        elif src_id.startswith("target:") or (physics_dir.is_file() and physics_dir.suffix == ".json"):
            enc_summary = run_upgraded_target_encoded_shor21(
                physics_dir,
                shots=enc_shots,
                seed=int(p["seed"]),
            )
        else:
            enc_summary = run_70s_ce_encoded_shor21(
                physics_dir,
                shots=enc_shots,
                seed=int(p["seed"]),
            )
        write(enc_dir / "summary.json", enc_summary)

    # Optional independent 5-patch d=3 logical storage verification (explicitly decoupled from Shor)
    if p["include_five_logical"] and physics_dir is not None:
        from neutral_atom.layers.l5_circuit.shor.ft_architecture import estimate_ft_shor21_full_architecture
        from neutral_atom.layers.l5_circuit.shor.qec_bridge import (
            compare_qec_memory_candidates,
            estimate_ft_shor_bridge,
            simulate_logical_extrapolated_shor,
        )

        is_upgraded_target = physics_dir.is_file() and physics_dir.suffix == ".json"
        if is_upgraded_target:
            up_prof = load_l1_l5_noise_profile(physics_dir)
            qec_t = up_prof.get("qec_target") or {}
            rounds = int(qec_t.get("rounds", 5))
            round_time_s = float(qec_t.get("round_time_s", 200e-6))
            idle_rate = float(qec_t.get("idle_flip_rate_hz", 25.0))
            p_leak_u = float(up_prof["cz_gate"]["leakage_probability"])
            pauli_cond = list(up_prof["cz_gate"]["conditional_pauli_15"])
            surv_u = max(0.0, 1.0 - p_leak_u)
            pauli_ext = [v * surv_u + p_leak_u / 15.0 for v in pauli_cond]
            ext_noise = dict(
                cx_pauli_channel_2=pauli_ext,
                cx_total_error_probability=float(sum(pauli_ext)),
                leakage_probability_applied=p_leak_u,
                single_qubit_y_error=float(up_prof["single_qubit_gate"]["y_error_probability"]),
                readout_flip_probability=float(up_prof["readout"]["symmetric_flip_rate"]),
                loss_mode="depolarize_bound",
                model_status="upgraded_hardware_target_assumption",
                assumptions=up_prof["assumptions"],
                limitations=["Upgraded hardware target assumption; uncalibrated."],
            )
            p_cz_tot = float(up_prof["cz_gate"]["total_error_plus_leakage"])
            cond_pauli_gate = dict(pauli2=pauli_cond)
        else:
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
            p_cz_tot = float(
                sum(mapping["cz_conditional_pauli_probabilities"].values())
                - mapping["cz_conditional_pauli_probabilities"]["II"]
            ) + float(mapping["leakage_probability_excluded"])
            cond_pauli_gate = dict(pauli2=mapping["cx_pauli_channel_2"])

        phys_q = dict(rounds=rounds, idle_flip_rate_hz=idle_rate)
        mach_q = dict(round_time_s=round_time_s)
        prec_q = dict(shots=p["qec_shots"], seed=p["seed"])
        mem_dir = out_dir / "five_logical_memory"
        cond_rep = compare_multi_patch_memory(
            mem_dir / "conditional_pauli",
            phys_q,
            mach_q,
            prec_q,
            gate_p=cond_pauli_gate,
            n_patches=5,
        )
        ext_rep = compare_multi_patch_memory(
            mem_dir / "extended_leakage_bound",
            phys_q,
            mach_q,
            prec_q,
            extended_noise=ext_noise,
            n_patches=5,
        )
        res_est_out = read(out_dir / "resource_estimate.json") if (out_dir / "resource_estimate.json").is_file() else {}
        gb_for_bridge = res_est_out.get("rsa5_compiled") or {}
        mean_d3_ext = 0.5 * (
            float(ext_rep["bases"]["x"]["mean_single_patch_encoded_rate"])
            + float(ext_rep["bases"]["z"]["mean_single_patch_encoded_rate"])
        )
        ft_bridge = estimate_ft_shor_bridge(
            gb_for_bridge,
            observed_d3_logical_error_per_cycle=mean_d3_ext,
            observed_physical_2q_error=min(1.0, p_cz_tot),
        )
        cand_map: dict[str, Path] = {}
        for cname, cpath in (
            ("70S-CE", ROOT / "results/week2/d_handoff/ce"),
            ("70S-Cold-5uK", ROOT / "results/week2/d_handoff/ce_cold"),
        ):
            if (cpath / "L4/mapping.json").is_file():
                cand_map[cname] = cpath
        if not is_upgraded_target and physics_dir not in cand_map.values():
            cand_map["selected_source"] = physics_dir
        cand_cmp = compare_qec_memory_candidates(
            cand_map,
            gate_budget=gb_for_bridge,
            shots=min(p["qec_shots"], 2000),
            seed=p["seed"],
            n_patches=5,
            work_dir=mem_dir / "candidates",
        )
        # Track A: 5-point QEC gain acceptance check on selected source (d=3 vs d=5 vs bare)
        qec_accept = verify_qec_gain_acceptance(
            distances=(3, 5),
            rounds=max(3, rounds),
            round_time_s=round_time_s,
            idle_flip_rate_hz=idle_rate,
            pauli2=ext_noise["cx_pauli_channel_2"],
            p_1q=float(ext_noise["single_qubit_y_error"]),
            p_ro=float(ext_noise["readout_flip_probability"]),
            loss_handling="depolarize_bound",
            shots=min(p["qec_shots"], 4000 if is_upgraded_target else 2000),
            seed=p["seed"] + 50,
            label=f"selected_source:{physics_dir.stem if is_upgraded_target else physics_dir.name}",
            calibrated_hardware=False,
        )
        # Track B: 5-logical (85 physical qubits) cross-patch transversal Clifford (selected vs 0.1% target)
        tx_cur = five_logical_transversal_clifford(
            rounds=3,
            round_time_s=round_time_s,
            idle_flip_rate_hz=idle_rate,
            pauli2=ext_noise["cx_pauli_channel_2"],
            p_1q=float(ext_noise["single_qubit_y_error"]),
            p_ro=float(ext_noise["readout_flip_probability"]),
            shots=min(p["qec_shots"], 2500),
            seed=p["seed"] + 60,
            label=f"selected:{physics_dir.stem if is_upgraded_target else physics_dir.name}",
        )
        tx_tgt = five_logical_transversal_clifford(
            rounds=3,
            round_time_s=200e-6,
            idle_flip_rate_hz=25.0,
            p_2q=0.001,
            p_1q=0.0002,
            p_ro=0.001,
            shots=min(p["qec_shots"], 2500),
            seed=p["seed"] + 70,
            label="model_conditional_target_0.1pct_2Q",
        )
        # Track C: Logical-level Shor QEC extrapolation
        logical_shor_ext = simulate_logical_extrapolated_shor(
            N=p["modulus"] if p["modulus"] <= 63 else 21,
            a=p["base"] if p["modulus"] <= 63 else 2,
            m=p["counting_qubits"] if p["modulus"] <= 63 else 11,
            physical_2q_error=min(1.0, p_cz_tot) if (is_upgraded_target and p_cz_tot < 0.01) else 1e-3,
            distances=(1, 3, 5, 7, 9),
            shots_per_distance=120,
            seed=p["seed"] + 80,
        )
        # Deep FT Shor-21 full architecture ledger (Stim d=3..7 + T-count + 15-to-1 factory + 1055 nm budget)
        ft_full_arch = estimate_ft_shor21_full_architecture(
            N=p["modulus"] if p["modulus"] <= 63 else 21,
            a=p["base"] if p["modulus"] <= 63 else 2,
            m=p["counting_qubits"] if p["modulus"] <= 63 else 11,
            p_2q=min(0.002, p_cz_tot) if (is_upgraded_target and p_cz_tot < 0.01) else 0.001,
            p_1q=float(ext_noise["single_qubit_y_error"]) if is_upgraded_target else 0.0002,
            p_ro=float(ext_noise["readout_flip_probability"]) if is_upgraded_target else 0.001,
            p_leak_per_2q=0.0001,
            stim_shots=min(p["qec_shots"], 1500),
            seed=p["seed"] + 90,
        )
        write(
            mem_dir / "summary.json",
            dict(
                schema="neutral_atom/five-logical-memory-audit-v1",
                validation="physical_validation_pending",
                model_conditional_upgraded_target=is_upgraded_target,
                source_physics_run=physics_dir.as_posix(),
                coupled_to_shor_circuit=False,
                shor_is_error_corrected=False,
                n_patches=5,
                distance=3,
                total_physical_qubits=85,
                fits_within_100_atom_target=True,
                conditional_pauli=cond_rep,
                extended_leakage_bound=ext_rep,
                ft_bridge=ft_bridge,
                candidate_comparison=cand_cmp,
                qec_acceptance=qec_accept,
                transversal_clifford=dict(current=tx_cur, model_conditional_target=tx_tgt),
                logical_shor_extrapolation=logical_shor_ext,
                ft_full_architecture=ft_full_arch,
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
    for fname in (
        "beauregard_distribution.json",
        "noisy_distribution.json",
        "ideal_distribution.json",
        "semiclassical_distribution.json",
    ):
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


SHOR_REPLAY_DISCLAIMER = (
    "整机为 Blender 53S 参考装置示意；门区 3D/2D 为阶段级架构回放"
    "（非 28,351 门逐门动画，亦非经物理标定的多原子光学硬件设计；"
    "validation: physical_validation_pending；非纠错执行）。"
)


def _select_representative_shot(sample_attempts: list[dict] | None) -> dict | None:
    """Pick an honest representative shot: first factor recovery if any, else first observed/failed attempt."""
    if not sample_attempts:
        return None
    chosen = None
    for row in sample_attempts:
        if row.get("terminal_status") == "factor_recovered":
            chosen = row
            break
    if chosen is None:
        for row in sample_attempts:
            if row.get("measured_bits"):
                chosen = row
                break
    if chosen is None:
        chosen = sample_attempts[0]

    bits = str(chosen.get("measured_bits") or "").strip()
    raw_y = chosen.get("measured_y")
    raw_r = chosen.get("convergent_r")
    ext_f = str(chosen.get("extended_factors") or "").strip()
    dir_f = str(chosen.get("direct_factors") or "").strip()
    status = str(chosen.get("terminal_status") or "unknown")
    return dict(
        attempt=int(chosen["attempt"]) if str(chosen.get("attempt", "")).isdigit() else 0,
        terminal_status=status,
        readable=bool(bits),
        recovered=(status == "factor_recovered"),
        measured_bits=bits,
        measured_y=int(raw_y) if str(raw_y or "").isdigit() else None,
        convergent_r=int(raw_r) if str(raw_r or "").isdigit() else None,
        direct_factors=dir_f or None,
        extended_factors=ext_f or None,
    )


def build_shor_replay(
    shor_data: dict,
    res_est: dict | None = None,
    sample_attempts: list[dict] | None = None,
    *,
    is_preview: bool = False,
) -> dict:
    """Build a stage-level 3D/2D schematic replay timeline for AtomLab Shor workspace."""
    modulus = int(shor_data["modulus"])
    base = int(shor_data["base"])
    n_work = int(shor_data.get("work_qubits") or modulus.bit_length())
    m_count = int(shor_data.get("counting_qubits") or (2 * n_work))
    arch = str(shor_data.get("qft_architecture") or "standard_qpe")
    Q = 1 << m_count
    is_semi = arch in ("semiclassical_qft", "beauregard_gate_by_gate")
    is_beauregard = arch == "beauregard_gate_by_gate"

    # Schematic register coordinates in micrometres (centered around origin).
    ctrl_pitch = 4.2 if m_count <= 12 else max(3.0, 48.0 / max(1, m_count - 1))
    work_pitch = 4.6 if n_work <= 8 else max(3.2, 40.0 / max(1, n_work - 1))
    y_ctrl_start, y_ctrl_gate = 14.5, 4.8
    y_work_start, y_work_gate = -14.5, -4.8

    sites: list[dict] = []
    control_ids: list[str] = []
    work_ids: list[str] = []
    batch_moves: list[dict] = []

    if is_beauregard:
        cid = "c_reuse"
        control_ids.append(cid)
        sites.append(dict(
            atom_id=cid, label="c*", role="reuse_ctrl", register="control", qubit_index=0,
            x_um=0.0, y_um=y_ctrl_start, target_x_um=0.0, target_y_um=5.8,
        ))
        batch_moves.append(dict(atom_id=cid, start_xyz_m=[0.0, y_ctrl_start * 1e-6, 0.0], end_xyz_m=[0.0, 5.8e-6, 0.0]))
        # Work (n) + Fourier accumulator b (n+1) + carry ancilla (1) = 2n+2 lower-register atoms
        n_lower = 2 * n_work + 2
        low_pitch = 3.8 if n_lower <= 12 else max(2.8, 46.0 / max(1, n_lower - 1))
        x0_low = -0.5 * (n_lower - 1) * low_pitch
        for j in range(n_lower):
            if j < n_work:
                aid, lbl, role = f"w{j}", f"w{j}", "work"
            elif j < 2 * n_work + 1:
                bi = j - n_work
                aid, lbl, role = f"b{bi}", f"b{bi}", "control"
            else:
                aid, lbl, role = "anc", "anc", "reuse_ctrl"
            wx = round(x0_low + j * low_pitch, 4)
            work_ids.append(aid)
            sites.append(dict(
                atom_id=aid, label=lbl, role=role, register="work", qubit_index=j,
                x_um=wx, y_um=y_work_start, target_x_um=wx, target_y_um=-4.8,
            ))
            batch_moves.append(dict(atom_id=aid, start_xyz_m=[wx * 1e-6, y_work_start * 1e-6, 0.0], end_xyz_m=[wx * 1e-6, -4.8e-6, 0.0]))
    elif is_semi:
        cid = "c_reuse"
        control_ids.append(cid)
        sites.append(
            dict(
                atom_id=cid,
                label="c*",
                role="reuse_ctrl",
                register="control",
                qubit_index=0,
                x_um=0.0,
                y_um=y_ctrl_start,
                target_x_um=0.0,
                target_y_um=y_ctrl_gate,
            )
        )
        batch_moves.append(
            dict(
                atom_id=cid,
                start_xyz_m=[0.0, y_ctrl_start * 1e-6, 0.0],
                end_xyz_m=[0.0, y_ctrl_gate * 1e-6, 0.0],
            )
        )
    else:
        x0_ctrl = -0.5 * (m_count - 1) * ctrl_pitch
        for k in range(m_count):
            cid = f"c{k}"
            cx = round(x0_ctrl + k * ctrl_pitch, 4)
            control_ids.append(cid)
            sites.append(
                dict(
                    atom_id=cid,
                    label=cid,
                    role="control",
                    register="control",
                    qubit_index=k,
                    x_um=cx,
                    y_um=y_ctrl_start,
                    target_x_um=cx,
                    target_y_um=y_ctrl_gate,
                )
            )
            batch_moves.append(
                dict(
                    atom_id=cid,
                    start_xyz_m=[cx * 1e-6, y_ctrl_start * 1e-6, 0.0],
                    end_xyz_m=[cx * 1e-6, y_ctrl_gate * 1e-6, 0.0],
                )
            )

    if not is_beauregard:
        x0_work = -0.5 * (n_work - 1) * work_pitch
        for j in range(n_work):
            wid = f"w{j}"
            wx = round(x0_work + j * work_pitch, 4)
            work_ids.append(wid)
            sites.append(
                dict(
                    atom_id=wid,
                    label=wid,
                    role="work",
                    register="work",
                    qubit_index=j,
                    x_um=wx,
                    y_um=y_work_start,
                    target_x_um=wx,
                    target_y_um=y_work_gate,
                )
            )
            batch_moves.append(
                dict(
                    atom_id=wid,
                    start_xyz_m=[wx * 1e-6, y_work_start * 1e-6, 0.0],
                    end_xyz_m=[wx * 1e-6, y_work_gate * 1e-6, 0.0],
                )
            )

    all_ids = control_ids + work_ids
    compiled_stages: dict[int, dict] = {}
    iqft_native_cz = None
    total_compiled_cz = None
    if isinstance(res_est, dict):
        rsa_c = res_est.get("rsa5_compiled")
        if isinstance(rsa_c, dict) and rsa_c.get("counting_qubits") == m_count and rsa_c.get("modulus") == modulus:
            for st in rsa_c.get("stages") or []:
                compiled_stages[int(st["stage_index"])] = st
            iqft_native_cz = rsa_c.get("iqft_totals", {}).get("cz_count")
            total_compiled_cz = rsa_c.get("full_circuit_totals", {}).get("cz_count")

    audit_stages = (shor_data.get("order_and_bit_order_audit") or {}).get("stage_multipliers") or []
    rep_shot = None if is_preview else _select_representative_shot(sample_attempts)
    bits_str = rep_shot["measured_bits"] if (rep_shot and rep_shot["readable"] and len(rep_shot["measured_bits"]) == m_count) else ""

    events: list[dict] = []
    t_s = 0.0

    def push(
        event_id: str,
        kind: str,
        title: str,
        detail: str,
        atom_ids: list[str],
        duration_s: float,
        *,
        links: list[list[str]] | None = None,
        moves: list[dict] | None = None,
        measured_map: dict[str, int] | None = None,
        stage_meta: dict | None = None,
    ) -> None:
        nonlocal t_s
        ev = dict(
            event_id=event_id,
            kind=kind,
            title=title,
            detail=detail,
            atom_ids=atom_ids,
            start_s=round(t_s, 9),
            duration_s=duration_s,
            links=links or [],
        )
        if moves is not None:
            ev["moves"] = moves
        if measured_map is not None:
            ev["measured_map"] = measured_map
        if stage_meta is not None:
            ev["stage_meta"] = stage_meta
        events.append(ev)
        t_s += duration_s

    # 1. Load & register arrangement
    arch_desc = (
        f"1 复用控制 + {n_work} 工作 + {n_work + 1} 累加 + 1 辅助（Beauregard {2 * n_work + 3}q 原生 1Q+CZ）"
        if is_beauregard
        else (f"1 复用控制 + {n_work} 工作（半经典 QFT）" if is_semi else f"{m_count} 控制 + {n_work} 工作（标准 QPE）")
    )
    push(
        "shor-load",
        "load",
        "MOT 装载与阵列初态",
        f"装载 {len(all_ids)} 个示意原子（{arch_desc}），待搬运至门区。",
        all_ids,
        100e-3,
        stage_meta=dict(phase="load", rendered_atoms=len(all_ids)),
    )
    push(
        "shor-move",
        "move",
        "光镊排布至控制/工作寄存器",
        f"将 {len(control_ids)} 个控制位与 {len(work_ids)} 个工作位平滑移入双行门区（示意布局）。",
        all_ids,
        205e-6,
        moves=batch_moves,
        stage_meta=dict(phase="move"),
    )
    init_work_target = f"w{n_work - 1}" if f"w{n_work - 1}" in work_ids else work_ids[-1]
    push(
        "shor-init-x",
        "x",
        f"工作寄存器置 |1⟩（X 作用于 {init_work_target}）",
        f"准备初始本征叠加输入态 |0…01⟩（N={modulus}, a={base}）。",
        [init_work_target],
        1.0e-6,
        stage_meta=dict(phase="init_work"),
    )
    if not is_semi:
        push(
            "shor-h-ctrl",
            "h",
            f"控制寄存器全局叠加 H^⊗{m_count}",
            f"将全部 {m_count} 个控制原子置为均匀叠加态，准备受控模乘。",
            control_ids,
            1.0e-6,
            stage_meta=dict(phase="hadamard"),
        )

    # 2. m controlled modular multiplication stages
    for k in range(m_count):
        bit_weight = m_count - 1 - k
        if k < len(audit_stages):
            exponent = int(audit_stages[k].get("exponent", 1 << bit_weight))
            mult = int(audit_stages[k].get("multiplier_mod_N", pow(base, exponent, modulus)))
        else:
            exponent = 1 << bit_weight
            mult = pow(base, exponent, modulus)
        c_stage = compiled_stages.get(k)
        st_cz = int(c_stage["cz_count"]) if c_stage else None
        st_1q = int(c_stage["single_qubit_count"]) if c_stage else None
        active_ctrl = control_ids[0] if is_semi else control_ids[k]
        links = [[active_ctrl, wid] for wid in work_ids]
        cz_note = f" · Beauregard 编译本阶段 {st_cz:,} CZ / {st_1q:,} 1Q" if st_cz is not None else ""
        if is_semi:
            round_bit = int(bits_str[k]) if bits_str else None
            bits_so_far = bits_str[: k + 1] if bits_str else ""
            bit_note = f" → 中间测量 b{k}={round_bit}（累计 {bits_so_far}）" if round_bit is not None else " → 相位前馈 + 中间测量与重置"
            detail = f"第 {k + 1}/{m_count} 轮半经典迭代：H → 受控 ×{mult} (mod {modulus}) → Rz(φ_{k}) → H{bit_note}{cz_note}"
            meas_map = {active_ctrl: round_bit} if round_bit is not None else None
        else:
            bits_so_far = ""
            round_bit = None
            detail = f"控制位 {active_ctrl}（位权 2^{bit_weight}）驱动受控模乘 U_{{a^(2^{bit_weight})}} = ×{mult} (mod {modulus}){cz_note}"
            meas_map = None
        dur_s = (st_cz * 302.4e-9) if st_cz else 20e-6
        push(
            f"shor-modmul-{k}",
            "modmul",
            f"受控模乘 {k + 1}/{m_count} · ×{mult} mod {modulus}",
            detail,
            [active_ctrl, *work_ids],
            round(max(dur_s, 1e-6), 9),
            links=links,
            measured_map=meas_map,
            stage_meta=dict(
                phase="modmul",
                stage_index=k,
                bit_weight=bit_weight,
                exponent=exponent,
                multiplier_mod_N=mult,
                compiled_cz=st_cz,
                compiled_1q=st_1q,
                round_bit=round_bit,
                bits_so_far=bits_so_far,
            ),
        )

    # 3. Inverse QFT (standard QPE only; semi-classical folds iQFT into per-round feed-forward)
    if not is_semi:
        for j in range(m_count):
            target = control_ids[j]
            prev_ctrls = control_ids[:j]
            links = [[target, p] for p in prev_ctrls]
            pair_note = f"{len(prev_ctrls)} 组受控相位 + H" if prev_ctrls else "首比特 H 门"
            iqft_total_note = f"（全逆 QFT 原生 {iqft_native_cz} CZ）" if iqft_native_cz is not None else ""
            push(
                f"shor-iqft-{j}",
                "iqft",
                f"逆 QFT 层 {j + 1}/{m_count} · {target}",
                f"对控制位 {target} 执行 {pair_note}{iqft_total_note}，将周期相位映射为频率峰值。",
                [target, *prev_ctrls],
                round((2 * len(prev_ctrls) * 302.4e-9) + 1e-6, 9),
                links=links,
                stage_meta=dict(
                    phase="iqft",
                    layer_index=j,
                    controlled_phase_pairs=len(prev_ctrls),
                    iqft_native_cz=iqft_native_cz,
                ),
            )

    # 4. Fluorescence readout
    readout_map: dict[str, int] | None = None
    if is_preview:
        ro_title = "荧光读出（预览示意）"
        ro_detail = "预设预览尚未执行抽样；点击「运行 Shor 仿真」后将载入真实代表性抽样的亮/暗荧光态。"
    elif rep_shot is None:
        ro_title = "荧光读出（无抽样记录）"
        ro_detail = "当前结果未包含逐次抽样 CSV。"
    elif rep_shot["readable"] and bits_str:
        if is_semi:
            readout_map = {control_ids[0]: int(bits_str[-1])}
        else:
            readout_map = {control_ids[k]: int(bits_str[k]) for k in range(m_count)}
        ro_title = f"荧光读出 · y = {rep_shot['measured_y']} ({bits_str})"
        ro_detail = (
            f"样本 #{rep_shot['attempt']} 读出控制位串 {bits_str}（y={rep_shot['measured_y']} / Q={Q}）；"
            "亮色原子表示态 |1⟩，暗色原子表示态 |0⟩。"
        )
    else:
        readout_map = {cid: -1 for cid in control_ids}
        ro_title = f"荧光读出未完成 · {rep_shot['terminal_status']}"
        ro_detail = (
            f"本次运行无因子恢复样本；代表性尝试 #{rep_shot['attempt']} 在读出前终止于 "
            f"{rep_shot['terminal_status']}（诚实反映当前噪声条件，不伪造成功样本）。"
        )

    push(
        "shor-readout",
        "readout",
        ro_title,
        ro_detail,
        control_ids,
        150e-6,
        measured_map=readout_map,
        stage_meta=dict(phase="readout", measured_bits=bits_str, Q=Q),
    )

    # 5. Classical continued-fraction post-processing
    if is_preview:
        pp_title = "经典连分数后处理（预览）"
        pp_detail = f"运行后将对测得的 y/{Q} 执行连分数展开与 gcd(a^(r/2) ± 1, {modulus}) 因子提取。"
    elif rep_shot and rep_shot["recovered"]:
        fac = rep_shot["extended_factors"] or rep_shot["direct_factors"] or "已恢复"
        pp_title = f"连分数分解成功 · {modulus} = {fac}"
        pp_detail = (
            f"样本 #{rep_shot['attempt']}：y/Q = {rep_shot['measured_y']}/{Q} → 渐近分母 r₀={rep_shot['convergent_r']} "
            f"→ 非平凡因子 ({fac})。"
        )
    elif rep_shot and rep_shot["readable"]:
        pp_title = f"连分数未分解 · {rep_shot['terminal_status']}"
        pp_detail = (
            f"样本 #{rep_shot['attempt']}：y={rep_shot['measured_y']}，渐近分母 r₀={rep_shot['convergent_r']}，"
            f"终态 {rep_shot['terminal_status']}。"
        )
    else:
        pp_title = "无可读样本进入后处理"
        pp_detail = "本次重噪声运行所有抽样均在读出前损失或泄漏，0 次进入连分数分解。"

    push(
        "shor-postprocess",
        "postprocess",
        pp_title,
        pp_detail,
        control_ids,
        10e-6,
        measured_map=readout_map,
        stage_meta=dict(phase="postprocess", representative_shot=rep_shot),
    )

    return dict(
        schema="neutral_atom/shor-stage-replay-v1",
        shor_layout=True,
        is_preview=is_preview,
        validation="physical_validation_pending",
        shor_is_error_corrected=False,
        modulus=modulus,
        base=base,
        work_qubits=n_work,
        counting_qubits=m_count,
        qft_architecture=arch,
        Q=Q,
        rendered_atoms=len(all_ids),
        total_compiled_cz=total_compiled_cz,
        iqft_native_cz=iqft_native_cz,
        schematic_disclaimer=SHOR_REPLAY_DISCLAIMER,
        representative_shot=rep_shot,
        sites=sites,
        events=events,
    )


def build_encoded_6logical_replay(
    enc6: dict | None = None,
    *,
    is_preview: bool = False,
) -> dict:
    """Build a 102-physical-atom (6 x d=3 rotated surface-code patch) 3D/2D execution replay.

    Driven directly by real Stim + PyMatching round traces (fired Z/X stabilizer ancillas,
    cross-patch transversal CNOTs, PyMatching corrections, residual logical errors, and
    measured control bits) when enc6 is provided; provides an interactive 102-atom preview
    when is_preview=True.
    """
    from neutral_atom.qec import _D3_X_STABS_HOOK_FREE, _D3_Z_STABS

    # 6 patches: L_ctrl centered at top (0, +11.5 um), L_work[0..4] across bottom row (y = -10.5 um)
    patch_centers = [
        (0.0, 11.5),
        (-28.0, -10.5),
        (-14.0, -10.5),
        (0.0, -10.5),
        (14.0, -10.5),
        (28.0, -10.5),
    ]
    patch_names = ["L_ctrl", "L_w0", "L_w1", "L_w2", "L_w3", "L_w4"]
    pitch = 2.6

    # Local offsets inside one 17-atom d=3 rotated surface-code patch
    data_xy = [(((i % 3) - 1) * pitch, (1 - (i // 3)) * pitch) for i in range(9)]

    def _anc_xy(st: list[int], kind: str, si: int) -> tuple[float, float]:
        mx = sum(data_xy[q][0] for q in st) / len(st)
        my = sum(data_xy[q][1] for q in st) / len(st)
        if len(st) == 2:
            # Push weight-2 boundary ancillas outward so they sit cleanly outside the 3x3 square
            if kind == "z":
                my += 1.05 if si == 2 else -1.05
            else:
                mx += -1.05 if si == 2 else 1.05
        return (round(mx, 3), round(my, 3))

    z_anc_xy = [_anc_xy(st, "z", si) for si, st in enumerate(_D3_Z_STABS)]
    x_anc_xy = [_anc_xy(st, "x", si) for si, st in enumerate(_D3_X_STABS_HOOK_FREE)]

    rep_patches = (enc6 or {}).get("representative_patches") or None
    sites: list[dict] = []
    batch_moves: list[dict] = []
    patch_boxes: list[dict] = []
    all_ids: list[str] = []
    patch_data_ids: list[list[str]] = []
    patch_z_ids: list[list[str]] = []
    patch_x_ids: list[list[str]] = []

    for p in range(6):
        cx, cy = patch_centers[p]
        is_ctrl = p == 0
        patch_boxes.append(
            dict(
                patch_index=p,
                label=patch_names[p],
                is_control=is_ctrl,
                cx_um=cx,
                cy_um=cy,
                half_w_um=pitch * 1.65,
                half_h_um=pitch * 1.65,
            )
        )
        moved_flags = (
            rep_patches[p]["moved_flags"]
            if (rep_patches and p < len(rep_patches) and len(rep_patches[p].get("moved_flags", [])) == 17)
            else None
        )
        p_data: list[str] = []
        p_z: list[str] = []
        p_x: list[str] = []

        # 9 data atoms + 4 Z-ancilla + 4 X-ancilla = 17 physical atoms per patch
        local_specs = (
            [(f"p{p}_d{i}", f"{patch_names[p]}.d{i}", "reuse_ctrl" if is_ctrl else "work", "data", i, *data_xy[i]) for i in range(9)]
            + [(f"p{p}_z{i}", f"{patch_names[p]}.z{i}", "z_anc", "z_anc", i, *z_anc_xy[i]) for i in range(4)]
            + [(f"p{p}_x{i}", f"{patch_names[p]}.x{i}", "x_anc", "x_anc", i, *x_anc_xy[i]) for i in range(4)]
        )
        for idx17, (aid, lbl, role, subrole, qidx, dx, dy) in enumerate(local_specs):
            tx = round(cx + dx, 4)
            ty = round(cy + dy, 4)
            was_moved = True if moved_flags is None else bool(moved_flags[idx17])
            if was_moved:
                # Start outside the patch along the loading reservoir edge so movement is clearly visible
                sx = round(tx + (0.0 if is_ctrl else (tx * 0.12)), 4)
                sy = round(ty + (7.5 if is_ctrl else -8.0), 4)
            else:
                sx, sy = tx, ty
            sites.append(
                dict(
                    atom_id=aid,
                    label=lbl,
                    role=role,
                    subrole=subrole,
                    patch_index=p,
                    register="control" if is_ctrl else "work",
                    qubit_index=qidx,
                    x_um=sx,
                    y_um=sy,
                    target_x_um=tx,
                    target_y_um=ty,
                    moved_from_reservoir=was_moved,
                )
            )
            all_ids.append(aid)
            if subrole == "data":
                p_data.append(aid)
            elif subrole == "z_anc":
                p_z.append(aid)
            else:
                p_x.append(aid)
            if was_moved:
                batch_moves.append(
                    dict(
                        atom_id=aid,
                        start_xyz_m=[sx * 1e-6, sy * 1e-6, 0.0],
                        end_xyz_m=[tx * 1e-6, ty * 1e-6, 0.0],
                    )
                )
        patch_data_ids.append(p_data)
        patch_z_ids.append(p_z)
        patch_x_ids.append(p_x)

    # Precompute stabilizer plaquette links for syndrome extraction steps
    all_stab_links: list[list[str]] = []
    for p in range(6):
        for si, st in enumerate(_D3_Z_STABS):
            za = patch_z_ids[p][si]
            for dq in st:
                all_stab_links.append([za, patch_data_ids[p][dq]])
        for si, st in enumerate(_D3_X_STABS_HOOK_FREE):
            xa = patch_x_ids[p][si]
            for dq in st:
                all_stab_links.append([xa, patch_data_ids[p][dq]])

    apparatus_name = (enc6 or {}).get("label") or "6 逻辑位 (102 物理原子) 装置预览"
    apparatus_kind = (enc6 or {}).get("apparatus") or "rb5000"
    trace = (enc6 or {}).get("representative_trace")
    events: list[dict] = []
    t_s = 0.0

    def push(
        event_id: str,
        kind: str,
        title: str,
        detail: str,
        atom_ids: list[str],
        duration_s: float,
        *,
        links: list[list[str]] | None = None,
        moves: list[dict] | None = None,
        measured_map: dict[str, int] | None = None,
        fired_ancillas: list[str] | None = None,
        corrected_patches: list[int] | None = None,
        error_patches: list[int] | None = None,
        stage_meta: dict | None = None,
    ) -> None:
        nonlocal t_s
        ev = dict(
            event_id=event_id,
            kind=kind,
            title=title,
            detail=detail,
            atom_ids=atom_ids,
            start_s=round(t_s, 9),
            duration_s=duration_s,
            links=links or [],
        )
        if moves is not None:
            ev["moves"] = moves
        if measured_map is not None:
            ev["measured_map"] = measured_map
        if fired_ancillas:
            ev["fired_ancillas"] = fired_ancillas
        if corrected_patches:
            ev["corrected_patches"] = corrected_patches
        if error_patches:
            ev["error_patches"] = error_patches
        if stage_meta is not None:
            ev["stage_meta"] = stage_meta
        events.append(ev)
        t_s += duration_s

    # 1. Load & Rearrangement into 6 x d=3 patches (102 physical atoms)
    n_moved = len(batch_moves)
    push(
        "enc-load",
        "load",
        "102 原子装载（6 × d=3 表面码初态）",
        f"{apparatus_name}：准备 6 块无 hook 误差 d=3 旋转表面码 patch（1 复用控制 L_ctrl + 5 工作 L_w0..L_w4，共 102 个物理原子；{n_moved} 个需从储备区搬运补位）。",
        all_ids,
        200e-3 if apparatus_kind == "rb5000" else 100e-3,
        stage_meta=dict(phase="load", rendered_atoms=102),
    )
    push(
        "enc-move",
        "move",
        f"光镊搬运重排至 6 块 d=3 表面码 Patch（搬运 {n_moved} 原子）",
        "通过声光偏转器（AOD）沿半节距通道将储备区存活原子搬运至 6 块 17 原子表面码阵列位点（上方 L_ctrl，下方 L_w0–L_w4）。",
        all_ids,
        500e-6,
        moves=batch_moves,
        stage_meta=dict(phase="move", moved_atoms=n_moved),
    )
    push(
        "enc-init",
        "x",
        "逻辑初态制备 |0_L⟩_ctrl ⊗ |1_L⟩_work",
        "对工作寄存器首块逻辑位 L_w0 施加横向逻辑 X_L，将 6 逻辑位初始化为 |0_L⟩ ⊗ |00001_L⟩。",
        patch_data_ids[1],
        20e-6,
        stage_meta=dict(phase="init_x"),
    )

    # 2. All 11 real semi-classical rounds (syndrome -> transversal CNOT/modmul -> PyMatching decode & readout)
    round_list = trace["rounds"] if (trace and trace.get("rounds")) else [
        dict(
            round_index=t,
            exponent=1 << (10 - t),
            multiplier=pow(2, 1 << (10 - t), 21),
            target_work_patch=1 + (t % 5),
            fired_z_ancillas=[],
            fired_x_ancillas=[],
            detector_event_count=0,
            photon_flip_count=0,
            raw_error_patches=[],
            decoded_error_patches=[],
            pymatching_corrected_patches=[],
            measured_bit=None,
            bits_so_far="",
            heralded_loss=False,
        )
        for t in range(11)
    ]

    for rd in round_list:
        t = int(rd["round_index"])
        tp = int(rd["target_work_patch"])
        mult = int(rd["multiplier"])
        exp = int(rd["exponent"])
        fired = [f"p{p}_z{k}" for p, k in rd.get("fired_z_ancillas", [])] + [
            f"p{p}_x{k}" for p, k in rd.get("fired_x_ancillas", [])
        ]
        det_n = int(rd.get("detector_event_count", 0))
        ph_n = int(rd.get("photon_flip_count", 0))
        corr_p = [int(p) for p in rd.get("pymatching_corrected_patches", [])]
        err_p = [int(p) for p in rd.get("decoded_error_patches", [])]
        b_t = rd.get("measured_bit")
        bits_so_far = str(rd.get("bits_so_far") or "")

        # 2a) Stabilizer Syndrome Extraction across all 102 atoms
        anc_all = [a for p in range(6) for a in (patch_z_ids[p] + patch_x_ids[p])]
        # Keep links visual & clean: highlight stabilizer links around fired ancillas + active patches (0 & tp)
        active_stab_links: list[list[str]] = []
        fired_set = set(fired)
        for p in range(6):
            for si, st in enumerate(_D3_Z_STABS):
                za = patch_z_ids[p][si]
                if p in (0, tp) or za in fired_set:
                    for dq in st:
                        active_stab_links.append([za, patch_data_ids[p][dq]])
            for si, st in enumerate(_D3_X_STABS_HOOK_FREE):
                xa = patch_x_ids[p][si]
                if p in (0, tp) or xa in fired_set:
                    for dq in st:
                        active_stab_links.append([xa, patch_data_ids[p][dq]])
        syn_detail = (
            f"102 物理原子同步执行 Z/X 稳定子循环（Stim 实采）。本轮触发探测子 {det_n} 次"
            + (f"，泊松光子判读翻转 {ph_n} 次" if ph_n else "")
            + (f"（橙红高亮 {len(fired)} 个触发辅助原子）" if fired else "（本轮 0 探测子触发，无物理检出误差）")
            + "。"
        )
        push(
            f"enc-r{t}-syn",
            "syndrome",
            f"第 {t + 1}/11 轮 · 102 原子稳定子综合征提取",
            syn_detail,
            anc_all if not fired else list(dict.fromkeys(fired + patch_z_ids[0] + patch_x_ids[0] + patch_z_ids[tp] + patch_x_ids[tp])),
            20e-6,
            links=active_stab_links,
            fired_ancillas=fired,
            stage_meta=dict(phase="syndrome", round_index=t, detector_events=det_n, photon_flips=ph_n, bits_so_far=bits_so_far),
        )

        # 2b) Cross-patch Transversal CNOT (9 parallel Rydberg bridges L_ctrl -> L_work[tp-1]) + c-U_{mult}
        cnot_links = [[patch_data_ids[0][i], patch_data_ids[tp][i]] for i in range(9)]
        push(
            f"enc-r{t}-cnot",
            "modmul",
            f"第 {t + 1}/11 轮 · 横向 CNOT (L_ctrl → {patch_names[tp]}) & 模乘 ×{mult} (mod 21)",
            f"9 组并行里德堡横向 CNOT 耦合控制块 L_ctrl 与工作块 {patch_names[tp]}，并在 6 逻辑位态矢量执行受控模乘 ×2^{exp} ≡ ×{mult} (mod 21) 与相位前馈 P(-φ_{t})。",
            patch_data_ids[0] + patch_data_ids[tp],
            20e-6,
            links=cnot_links,
            stage_meta=dict(phase="modmul", round_index=t, target_patch=tp, multiplier=mult, exponent=exp, bits_so_far=bits_so_far),
        )

        # 2c) PyMatching MWPM Decoding + L_ctrl Logical Readout
        ro_map: dict[str, int] | None = None
        if b_t is not None:
            ro_map = {aid: int(b_t) for aid in patch_data_ids[0]}
        elif rd.get("heralded_loss"):
            ro_map = {aid: -1 for aid in patch_data_ids[0]}

        corr_txt = (
            f"PyMatching 成功纠正块 {', '.join(patch_names[p] for p in corr_p)}（绿框高亮）"
            if corr_p
            else "无需纠正或未检出逻辑翻转"
        )
        err_txt = (
            f"；残余逻辑误差块：{', '.join(patch_names[p] for p in err_p)}（红框告警）"
            if err_p
            else "；本轮解码后 0 残余逻辑误差"
        )
        bit_txt = f"L_ctrl 逻辑读出 b_{t} = {b_t}" if b_t is not None else "（预览模式 / 丢弃）"
        push(
            f"enc-r{t}-dec",
            "readout",
            f"第 {t + 1}/11 轮 · PyMatching 解码 & {bit_txt}",
            f"{corr_txt}{err_txt}。已将解码残余 Pauli 误差注入 6 逻辑位态矢量并复位 L_ctrl 供下一轮复用。",
            patch_data_ids[0] + [aid for p in set(corr_p + err_p) for aid in patch_data_ids[p]],
            20e-6,
            measured_map=ro_map,
            corrected_patches=corr_p,
            error_patches=err_p,
            stage_meta=dict(phase="readout", round_index=t, measured_bit=b_t, bits_so_far=bits_so_far),
        )

    # 3. Classical Continued-Fraction Post-processing
    rep_shot_summary = None
    if is_preview or trace is None:
        pp_title = "连分数后处理（102 原子架构预览）"
        pp_detail = "点击「▶ 运行 Shor 仿真」后，将载入真实 Stim + PyMatching 单次样本的 11 轮探测子触发、纠错修正与 21 = 3 × 7 分解结果。"
    else:
        fac = trace.get("direct_factors") or trace.get("extended_factors")
        fac_str = " × ".join(str(x) for x in fac) if fac else None
        recovered = bool(trace.get("recovered_direct") or trace.get("recovered_extended"))
        rep_shot_summary = dict(
            attempt=int(trace.get("shot_index", 0)),
            terminal_status=str(trace.get("terminal_status", "unknown")),
            readable=trace.get("measured_y") is not None,
            recovered=recovered,
            measured_bits=str(trace.get("measured_bits") or ""),
            measured_y=trace.get("measured_y"),
            convergent_r=trace.get("convergent_r"),
            direct_factors=fac_str if trace.get("recovered_direct") else None,
            extended_factors=fac_str if recovered else None,
        )
        if recovered:
            pp_title = f"连分数分解成功 · 21 = {fac_str}（y = {trace.get('measured_y')}）"
            pp_detail = (
                f"实测编码样本 #{trace.get('shot_index')}：11 轮耦合读出 y = {trace.get('measured_y')}/2048 "
                f"({trace.get('measured_bits')}) → 渐近分母 r = {trace.get('convergent_r')} → 恢复非平凡因子 21 = {fac_str}。"
            )
        else:
            pp_title = f"样本 #{trace.get('shot_index')} 未分解 · {trace.get('terminal_status')}"
            pp_detail = (
                f"实测编码样本 #{trace.get('shot_index')}：y = {trace.get('measured_y')} ({trace.get('measured_bits')})，"
                f"终态 {trace.get('terminal_status')}（诚实展示噪声下的单次抽样结果）。"
            )

    push(
        "enc-postprocess",
        "postprocess",
        pp_title,
        pp_detail,
        patch_data_ids[0],
        10e-6,
        stage_meta=dict(phase="postprocess", measured_bits=(trace or {}).get("measured_bits", ""), representative_shot=rep_shot_summary),
    )

    return dict(
        schema="neutral_atom/shor-encoded-6logical-replay-v1",
        shor_layout=True,
        encoded_6logical_layout=True,
        is_preview=is_preview,
        validation="physical_validation_pending",
        shor_is_error_corrected=True,
        modulus=21,
        base=2,
        work_qubits=5,
        counting_qubits=11,
        qft_architecture="encoded_6logical_d3",
        apparatus=apparatus_kind,
        apparatus_label=apparatus_name,
        Q=2048,
        rendered_atoms=102,
        total_compiled_cz=None,
        iqft_native_cz=None,
        schematic_disclaimer=(
            "门区 3D/2D 展示真实 6 逻辑位 × 17 原子（102 物理原子）d=3 旋转表面码回放："
            "稳定子探测子触发、跨 Patch 横向 CNOT、PyMatching 解码修正与 L_ctrl 读出均来自本机真实 Stim + PyMatching 单次样本；"
            "非 Clifford 受控模乘算术在 6 逻辑位态矢量层执行（validation: physical_validation_pending）。"
        ),
        representative_shot=rep_shot_summary,
        patch_boxes=patch_boxes,
        sites=sites,
        events=events,
    )


def preview_shor_replay(payload: dict) -> dict:
    """Fast schematic replay preview for the currently configured Shor preset/form."""
    from neutral_atom.layers.l5_circuit.shor.arithmetic import compile_shor_gate_budget

    if isinstance(payload, dict) and payload.get("include_encoded_6logical") and payload.get("modulus", 21) == 21:
        return build_encoded_6logical_replay(None, is_preview=True)

    est = estimate_payload(payload)
    if not est.get("valid") or not est.get("work_qubits"):
        raise ValueError(est.get("error") or "无法为无效输入生成 Shor 回放预览")
    modulus = int(est["modulus"])
    base = int(est["base"])
    n_work = int(est["work_qubits"])
    m_count = int(est["counting_qubits"])
    arch = str(est["qft_architecture"])
    if arch == "standard_qpe" and m_count > 20:
        raise ValueError("标准 QPE 预览控制位数过多，请切换半经典 QFT 或减小控制位数 m")
    if arch == "beauregard_gate_by_gate" and (modulus > 63 or m_count > 16):
        raise ValueError("Beauregard 逐门原生预览支持 N ≤ 63 且 4 ≤ m ≤ 16")
    if arch == "semiclassical_qft" and m_count > 24:
        raise ValueError("半经典 QFT 预览支持 4 ≤ m ≤ 24")

    res_est: dict = {}
    if est.get("standard_qpe_feasible") or (arch == "beauregard_gate_by_gate" and modulus <= 63):
        res_est["rsa5_compiled"] = compile_shor_gate_budget(modulus, base, m_count)
    shor_stub = dict(
        modulus=modulus,
        base=base,
        work_qubits=n_work,
        counting_qubits=m_count,
        qft_architecture=arch,
    )
    return build_shor_replay(shor_stub, res_est, None, is_preview=True)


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
    enc6_path = out_dir / "encoded_6logical/summary.json"
    enc6 = json.loads(enc6_path.read_text(encoding="utf-8")) if enc6_path.is_file() else None
    scan_path = out_dir / "shor_scan.json"
    scan = json.loads(scan_path.read_text(encoding="utf-8")) if scan_path.is_file() else None
    if enc6 is not None:
        replay = build_encoded_6logical_replay(enc6, is_preview=False)
    else:
        replay = build_shor_replay(report["shor"], res_est, sample_attempts, is_preview=False)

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
        encoded_6logical=enc6,
        scan=scan,
        replay=replay,
        has_csv=attempts_path.is_file(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", type=Path, required=True)
    args = parser.parse_args()
    _run_worker(args.worker)
