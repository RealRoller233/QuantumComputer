# 项目工程与科学口径决策台账（Decisions）

> 按 `PLAN_v2.md` 与 `PLAN-REVISION.md` 要求建立，集中记录跨模块接口、统计口径与物理模型边界的显式决策。
> 所有物理模型结论仍保持 `physical_validation_pending`，未声称实验标定或整机容错。

---

## DEC-01 · 70S-CE 场景中 Bell 与 Grover 相机随机种子解耦

- **日期**：2026-12-22
- **问题**：原 `code/neutral_atom/layers/l5_circuit/d_optics.py` 对 Bell 与 Grover 两个 `Camera` 实例传入相同的 `seed`，导致两条独立线路共享完全相同的校准帧与同编号尝试底噪。
- **决策**：Bell 相机保留原始 `seed`（保证 `bell.*` 全部指标与冻结基准 `results/week2/d_handoff/ce/report.json` 逐位一致）；Grover 相机使用 `np.random.SeedSequence([seed, 2]).generate_state(1)[0]` 派生独立确定性整数种子。
- **影响**：Grover 读出前目标态概率（`grover.marked_probability`）不变，Grover 含相机读出成功率产生正常蒙特卡洛抽样涨落；同目录快照复跑（`inputs/bundle.json`）保持逐值一致。

---

## DEC-02 · 53S 与 70S 热样本抽样分母口径显式标注

- **日期**：2026-12-22
- **问题**：53S（`code/neutral_atom/bell.py`）仅在 `initially_bound` 热样本中抽样（不含 `transport_initially_unbound`），而 70S（`code/neutral_atom/layers/l5_circuit/d_measure.py`）在全部热样本中抽样并将初始未束缚单列计数。
- **决策**：为避免破坏已冻结的 53S 历史对照基线，不静默修改 `bell.py` 的抽样逻辑，改为在两者的 `bell` / `grover` 报告中统一显式写入 `thermal_sampling_denominator` 字段：
  - 53S 热输运：`"initially_bound_pairs_only"`
  - 70S 热输运：`"all_thermal_draws_with_unbound_terminal"`
  - 非热样本参数化路径：`"parametric_survival"`
- **影响**：跨场景比较搬运损失与成功率时，可直接通过 `report.json` 程序化校验分母口径，杜绝误比。

---

## DEC-03 · 短距离（`< 2.25 μm`）70S ARC 势能面覆盖缺口处理规则

- **日期**：2026-12-22
- **问题**：70S `201.983 μK` 1,000 布局批量运行中，有 14 个布局抽到 `2.064–2.235 μm`；在 A 提供的 ARC 原始能谱中，`2.0 μm` 处最大权重态能量为负，无法对 rank-1 正支做跨符号 log-log 外推。
- **决策**：维持 `code/neutral_atom/layers/l5_circuit/d_thermal.py` 的零臆测策略——单次运行遇越界显式抛出 `CoverageError`，批量运行在 `week2_batch.py` 中对未解布局以全失败 / 全成功给出保守上下界（`full_success_bounds`），明确区分于统计置信区间；待 A+B 补齐短距多通道哈密顿量与耦合矩阵元后再解除限制。

---

## DEC-04 · 跨平台 BLAS 数值复现与测试容差标准

- **日期**：2026-12-22
- **问题**：Windows 与 Linux OpenBLAS 在 `np.linalg.eigh` 及 `scipy.optimize.least_squares` 极平坦极小值（`cost ~ 8e-19`）处存在 float64 ULP（$10^{-16}\sim 10^{-17}$）与参数收敛步差（$\sim 10^{-7}$），导致原 `tests/test_rydberg_70s.py` 的逐比特相等断言在 Linux 锁定环境下误报失败。
- **决策**：`tests/test_rydberg_70s.py` 同时校验同机严格确定性（重复拟合完全相等）、独立 `expm` 交叉核验、逻辑块与理想 CZ 偏差 `< 2e-9`、以及与历史冻结产物在 `1e-12`（矩阵/统计）和 `1e-6`（平坦极小值优化参数）容差内一致；保留对历史冻结 `manifest.json` 的 SHA-256 完整性检查。

---

## DEC-05 · d=3 表面码 QEC 双口径并行（条件基线 + 扩展误差与现象学泄漏上界）

- **日期**：2026-12-22
- **问题**：既有 `L4/mapping.json` 与 `L5/comparison.json` 仅映射无泄漏条件下的 CZ Pauli-twirl 通道，未计入单比特 Raman H 误差、相机读出翻转及每门逻辑泄漏。
- **决策**：
  1. **保留原基线不动**：`L4/mapping.json`（`neutral_atom/physical-to-stim-mapping-v1`）与 `L5/comparison.json` 保持无泄漏条件 CZ Pauli-twirl 口径，受 `foundation.json` schema 约束。
  2. **新增扩展对照通道**：在 `qec_mapping.py` / `qec.py` 与 `scripts/qec_threshold_scan.py` 中新增 `build_extended_noise()` 与 `compare_extended()`，支持叠加 Raman 1Q 旋转偏差（$p_Y = \langle\sin^2(\delta\theta/2)\rangle$）、相机校准边际读出翻转率，以及可选的**现象学泄漏退极化上界**（`loss_mode="depolarize_bound"`，以 `leakage_probability_excluded` 权重替换为两比特最大混态）。
  3. **严格边界声明**：扩展对照显式标注 `model_status: "phenomenological_loss_bound"`（或 `"conditional_extended_pauli"`）与 `validation: "physical_validation_pending"`，仍不含门间关联泄漏、中间态散射、里德堡自发衰减与激光相位噪声，严禁据此得出“整机已实现容错纠错收益”的结论。

---

## DEC-06 · RSA5（N=21）Shor 因子分解混合架构、无作弊准则与三层统计口径

- **日期**：2026-12-22
- **问题**：如何在零新增第三方依赖、不破坏现有 53S/70S Bell/Grover 基线的前提下，将真实、无作弊的 Shor 因子分解接入 L1–L5 物理噪声仿真。
- **决策**：
  1. **目标模数与大模数边界**：仿真主体为 5-bit RSA5（$N = 21 = 3 \times 7$，默认底数 $a=2$，$r=6$，兼容任意与 21 互素底数如 $a=10, 11$ 与反例 $a=4, 5$）；5 位十进制 RSA（如 $N=10403, n=14$）严禁态矢量模拟，仅由 `estimate_shor_resources(N)` 输出解析资源估算附录。
  2. **无作弊混合架构**：受控模乘按通用规则构造双射置换，逆 QFT 按原生 `1Q + CZ` 执行，同时由真实的 13 比特 Beauregard (2003) 通用算术编译器（经单轨 13 比特真值表 `< 1e-10` 校验）编译出全部 $25,765$ 个原生 CZ 门数预算，并采用延迟测量降维至 10 比特以实现秒级量子轨迹蒙特卡洛；同时输出 `qft_only` 与 `full_compiled_gate_budget` 两档口径。
  3. **诚实近似声明与三层统计口径**：L3 搬运与 L5 相机读出由现有 2–4 原子产物做独立站点外推（显式标注 `independent_site_extrapolation` / `independent_site_readout_approximation`）；报告严格分列条件周期提取率、条件/给定布局分解率（区分直接连分数与小倍数扩展）及期望物理尝试成本，并与均匀随机猜测基线对照。

