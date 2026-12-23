# 70S 短距离相互作用补充数据包（供 A / 上传者与 B 联合评审）

> **本分支文件范围**：本目录在评审分支上只提交 3 个 CSV、6 个测试草案和本说明（`theta90_short_range_spectrum.csv`、`candidate_short_positive_branch.csv`、`convergence_comparison.csv`、`test_70s_short_range_guards.py`、`README.md`）。下文提到的本机 `.npz` / 扩展 JSON / 脚本路径不在本分支内，仅作口径与数据格式参考；如需这些扩展数据可向 B 索取，或按本文参数用 ARC 3.10.2 复算。
>
> 测试草案运行方式（从仓库根目录）：`$env:PYTHONPATH="code;tests"` 后执行 `pytest review/short-range-70s-handoff/test_70s_short_range_guards.py`。


- **状态**：评审候选数据，`physical_validation_pending`。本包**未修改 PR #22 的任何受跟踪文件**，未解除 DEC-03 的 `CoverageError` / 保守上下界保护。
- **目标**：为 PR #22 提到的“70S 短距势能面”与 `results/week2/d_handoff/arc_missing.csv` 中 14 个未解抽样（`2.0639–2.2350 μm`）提供可复核的 ARC 细网格谱、分支追踪、多通道基底投影/偶极耦合数据，以及解除缺口后的量化对照。
- **关联基线**：PR #22 head `b177290`，base `2e485e8`；首周 `results/week1/l2_preparation` 的 `arc_theta90`。

## 1. 计算口径与数值校验

| 项目 | 设置 |
|---|---|
| 原子与对态 | Rb87 `70S1/2, mJ=+1/2` + `70S1/2, mJ=+1/2`（与首周 `PairStateInteractions` 完全一致） |
| 几何与磁场 | `theta = pi/2`（90°），`phi = 0`，`Bz = 0`（未含 9 G 偏置场 Zeeman 项，与现有模型一致） |
| 基组（基线） | `n_range=3, l_range=3, energy_delta_Hz=25e9`（基组维度 3364） |
| 多极相互作用（基线） | `interactionsUpTo=1`（仅偶极-偶极 `R^-3`；`getLeRoyRadius()` 计算值约 **1.4966 μm**） |
| 本征态数与精度 | 每点半径取最接近 0（未微扰对态能量）的 **300** 个本征态，`eigsh(sigma=0, tol=1e-9)` |
| 软件版本 | ARC `3.10.2`（与 `requirements-lock.txt` 一致），NumPy `2.4.6`，SciPy `1.17.1` |
| 半径网格 | 共 **87** 个半径：`1.90–2.60 μm` 基础 0.025 μm 网格 + `1.95–2.10 μm` **0.005 μm（5 nm）加密网格** + 14 个缺失样本的精确半径 + 至 `3.60 μm` 的桥接点 |
| 能量单位约定 | 所有 `V_over_h_GHz` / `energy_GHz` 均为 **能量除以 h**、相对未微扰 `|70S,70S>` 的频移（与 ARC `exportData` 的 `energyLevels` 完全一致）；角频率 `V_over_hbar_rad_s = 2π·10⁹·(V/h in GHz)` |

**与首周冻结谱的一致性**：在 7 个公共粗网格半径上，首周 `arc_theta90` 的 200 个本征值全部在本包的 300 个本征值中找到对应，最大近邻差为 **7.99×10⁻¹⁴ GHz**（机器精度级）。

> 数值复现注意：ARC 的角向缓存（`~/.arc-data/angularMatrix.npy` + `precalculated_pair.db`）非原子写入，**不可并发跑多个 ARC 进程**，否则会互相覆盖。且其 `Wigner3j/Wigner6j` 纯 Python 实现无缓存，首次计算新角向通道极慢；本包复现脚本使用了 `lru_cache` 记忆化（不改变数值结果）与隔离的 `dataFolder`，请勿与 A 的其他 ARC 任务并发运行。

## 2. 关键物理发现（为什么现有 2.25 μm 分支会截断）

1. **14 个缺失半径本身都有正能支，而且就是最大重叠正支**：
   - 在全部 14 个缺失精确半径上，最大对态重叠本征态 `top1` 都是正能量支（`top1` 与 `topPos` 完全相同）。
   - `V/h` 范围：**2.8464 GHz（R=2.235 μm）至 3.7660 GHz（R=2.0639 μm）**，对应 `V/Ω` 约 **631–835**（Ω/2π=4.51 MHz，远阻塞区）。单本征态对态重叠 `w1` 为 **0.1207–0.1540**。
2. **现有代码在 2.25 μm 截断是粗网格 `argmax` 跳支造成的伪影，不是正支消失**：
   - `d_thermal.py` 的 `models()` 从 `core` 下界 `2.5 μm` 沿首周 **0.25 μm 粗网格**向下接正支；下一个粗点是 `2.0 μm`。
   - 在 `R=2.0 μm` 精确点上，一个负能量态（`-3.5505 GHz`）的单本征态权重 **0.1096** 略微超过正支（`+4.0806 GHz`）的 **0.0981**，`argmax(weight)` 选中负支并触发 `if extra[r] <= 0: break`，使 `extended` 下界停在 `2.25 μm`。
3. **短距存在多通道近简并/混区，逐点 `argmax` 或单本征态权重本身不稳定**：
   - 谱中存在成对的近简并态：`3.6 μm` 处前两个高权重态间隔 **5.36 MHz**，权重 `0.3623` 和 `0.3582`（合计 **0.7205**，单态只有 0.362）；在 14 个缺失点处前两个高权重态间隔 **0.35–1.76 MHz**，合计重叠 **0.240–0.308**（均值 0.277）。这正是 B 已声明的 `rank-1 ... no branch sum` 标量近似的固有近似来源。
   - 在 **`R ≈ 2.06–2.09 μm`** 一带存在密集多通道 avoided crossing / 混区：例如 `2.070 μm` 处，主正支重叠碎裂到约 4 个间隔 ~16 MHz 的能级（`3.724–3.741 GHz`，单态最大权重降至 ~0.080），导致逐点 `argmax` 跳到远处 `+0.583 GHz`（权重 0.092）的无关支；`2.085 μm` 处同样如此。从 `3.6 μm` 做绝热特征向量重叠延拓时，支路在 ~2.085 μm 也发生特征互换，其单态对态权重向 `<2.085 μm` 降到 `~0.001–0.05`。
   - **结论**：不能靠“把粗网格加密后直接 `argmax` 取正支”机械外推；若走标量路线，必须显式定义连续的候选替代支（见第 4 节），若走物理多通道路线，应使用扩展哈密顿量（见第 5 节）。

## 3. 14 个真实缺失抽样的 B 侧门模型敏感性

为精确评估模型选择对门结果的影响，B 用与 D 批处理完全相同的输入种子与 `recover_trial` / 输运参数，恢复了 14 个未解抽样所在的 `bell_handoff.json`，提取出每个抽样的**真实三维位置与速度**（`R_um` 与 `arc_missing.csv` 核对误差 `<1e-10 μm`），在 B 的九态模型 `propagate_sample` 下比较不同候选标量 `V`：

| 候选标量 `V` | 平均 `V/h`（MHz） | 平均 `V/Ω` | 14 抽样平均门失保真 | 单样本最大失保真 |
|---|---:|---:|---:|---:|
| 标称 `3.6 μm` V（参照） | 335.91 | 74.48 | **0.006567** | 0.027602 |
| 候选平滑正支 / `top1` 正支 | 3317.44 | 735.57 | **0.006665** | 0.027833 |
| `3.6 μm` 绝热延拓支 | 3288.42 | 729.14 | **0.006665** | 0.027833 |
| 局部 `C6/R^6` 估计 | 8893.57 | 1971.97 | **0.006679** | 0.027856 |

- `top1` 正支与绝热延拓支的逐样本失保真**最大绝对差仅 `1.00×10⁻⁶`**（均值差 `1.26×10⁻⁷`）；即使把 V 换成标称 0.336 GHz（小 10 倍），逐样本失保真最大差也只有 **`3.77×10⁻⁴`**。
- **物理含义**：对这批短距抽样，门误差主要由热运动导致的 **Doppler 失谐与光强偏离**（原子偏离 3.6 μm 标称阱中心约 1.4 μm 以上）主导；在标量九态模型内部，V 取哪条正支对门通道几乎无影响。但请注意模型边界：在 `w1~0.12–0.15`（双峰合计 0.24–0.31）处，`rank-1` 标量近似本身的物理代表性弱于标称点，且未包含对负能支与多能级的多通道相干激发。

### 对 p04 全批次保守上下界的解除效果（候选对照）

仅对 14 个未解布局重跑 D→B 全链路（每个布局 64 个热抽样、512 次线路尝试），其余 986 个布局直接采用已冻结的 `thermal_p04/layouts.csv` 数值，用原版 `week2_batch.aggregate` 汇总：

| 指标 | PR 当前保守覆盖上下界（全失败 / 全成功） | 候选标量替代模型点估计（layout bootstrap 95% CI） |
|---|---:|---:|
| Bell 全尝试成功率 | 86.42% – 87.82% | **87.66%**（87.01% – 88.27%） |
| Grover 全尝试成功率 | 84.27% – 85.67% | **85.47%**（84.83% – 86.07%） |

- 候选支定义：在 `[2.04, 2.5) μm` 用高斯核（`σ=30 MHz`）围绕能量预测值做对态重叠加权质心追踪的连续正支，在细网格节点上做 log-log PCHIP，`R=2.5 μm` 节点严格锚定 A 原值；`[2.5, 8.0] μm` 与原 `d_thermal` 完全一致；`<2.04 μm` 仍抛 `CoverageError` 保留保守保护。该曲线在 `[2.04, 2.5] μm` **严格单调、无跳点**（见 `candidate_short_positive_branch.csv`）。
- 14 个补跑布局自身的平均全尝试成功率：Bell `6351/7168 = 88.60%`，Grover `85.99%`（略高于其余已完成布局的平均，因此整体点估计靠近原保守区间上端）。
- 统计口径提醒：`layout_bootstrap95` 是布局重抽样的统计置信区间，与“未解布局全失败/全成功”的模型覆盖上下界**不是同一个量**（置信区间上端略超出覆盖上端 0.45 个百分点属正常现象）。
- 本组点估计仅用于向 A 展示解除覆盖缺口后的量级；在 A+B 正式确认模型并更新 DEC-03 前，**不得替代 PR 正文与文档中的保守区间结论**。

## 4. 文件清单

本目录（`short_range_handoff_for_A/`）内：

- `theta90_short_range_spectrum.csv`：细网格短距谱（仅列出 `pair_overlap_sq >= 1e-3` 的本征态，共 1692 行），列：`R_um, eigen_col_zero_based, V_over_h_GHz, V_over_h_MHz, V_over_hbar_rad_s, pair_overlap_sq, cluster_id`。`cluster_id` 为按 `<1e-5 GHz` 间隔分组的编号（注意：上述近简并双峰间隔 0.35–5.8 MHz，不会被该阈值合并，若需合并双峰建议用能量窗口如 10 MHz 显式定义）。
- `candidate_short_positive_branch.csv`：43 个细网格节点的候选连续正支（`R_um, V_over_h_MHz, V_over_hbar_rad_s, branch_definition`），范围 `[2.04, 2.50] μm`。
- `missing14_branch_and_gate_summary.csv`：14 个缺失抽样的 `R`、各候选支 `V` 与重叠、以及对应门失保真对照。
- `missing14_gate_eval.json`、`p04_14_layout_resolution_candidate.json`：14 抽样与 14 布局的完整机器可读结果（含 `candidate_full_success_rate` 与 `baseline_coverage_bounds`）。
- 多通道与耦合矩阵元原始数据（以下为原始评审产物目录说明，未提交到本分支，仅供理解字段格式与复算口径）：
  - `baseline_n200raw_eigensystem.npz`（87 半径 × 300 本征态）：`r_um`、`energies_GHz`、`pair_overlaps_sq`、`pair_amplitudes_signed`、`cluster_id`、`basis_states_json`（全部 3364 个基底状态 `(n1,l1,j1,m1,n2,l2,j2,m2)`）、`mat_diagonal_GHz`。
  - `baseline_basis_projections.npz`：`projections` 形状 `(87, 176, 300)`，元素为 `<basis_state | psi_i>`（带符号振幅；本征矢规范固定为最大模基底分量为正），以及 `proj_basis_idx`（在 `basisStates` 中的下标）、`proj_basis_states_json`、`proj_basis_unperturbed_GHz`（`matDiagonal` 对角元，单位 GHz）、`top_basis_idx`/`top_basis_amp`（每个本征态 top-10 基底分量）。
  - `projection_basis_dipoles.json`：对上述 176 个基底状态，若其中一条腿为 `(70S, mJ=+1/2)`，给出另一条腿与基态 `5S1/2 (mJ=±1/2)` 的非零偶极矩阵元（ARC `getDipoleMatrixElement` 输出，原子单位 `e a0`），含 `q` 与初态 `m_ground`。
  - `tracked_branches.json`、`missing14_branch_comparison.json`：绝热分支追踪与 14 个缺失半径的多支路对照。
- 本分支根下另有 `convergence_comparison.csv`（4 组定点变体全部节点的能量、权重、MHz 与百分比偏差明细）。多极/`n_range4` 势能曲线对 14 个真实抽样失保真影响的结论已直接写在第 6 节表格下方的文字结论中（`5.37×10⁻⁶` 与 `2.74×10⁻⁶`）。

## 5. 建议的 A / B 分工与接口方案

### 方案 A：显式标量替代模型（工作量小，先消除 14 个布局的覆盖缺口）

适用前提：A 认可“短距先用连续正支标量替代并显式标注模型边界”，B 继续使用现有九态 `thermal_candidate`，不改哈密顿量维度。

1. **A（上传者，`wwk9527`）负责**：
   - 复核本包原始谱与正支选择规则（或提出 A 侧正式的分支连续性规则，如相邻半径能量连续追踪 + 最小对态重叠阈值），确认网格覆盖下限（本包候选为 `2.04 μm`，物理硬下限参考 Le Roy 半径 `1.497 μm`，`<2.04 μm` 继续抛 `CoverageError`）。
   - 以 A 的正式命名与 `manifest.json` SHA-256 导出一张带版本的短距势能 CSV（建议列：`R_um, theta_deg, V_over_h_MHz, V_over_hbar_rad_s, branch_overlap_weight, branch_rule, model_status`），而不是直接把 `V1_over_hbar_rad_s` 混进无区分的旧列。`source` 建议显式写 `A_short_positive_surrogate`（与 `A_direct`、`A_n200_extension` 区分）。
2. **B 负责**：
   - 在 `d_thermal.py` 中接入该显式表，保留 `2.04 μm` 以下的 `CoverageError` 与批处理 `full_success_bounds` 兜底；`thermal_candidate` 继续执行 `V>0` 与有限值检查。
   - 在 `rydberg_70s.py` 的 `interaction_model` / `limitations` 中记录“短距为标量正支替代，存在多通道混合与双峰分支权重，未含负能支相干激发与 Zeeman 项”。
   - 加入回归测试：14 个原缺失抽样全部解析（无 `CoverageError`）、`<2.04 μm` 仍抛 `CoverageError`、短距通道与独立 `expm` 一致，并更新 DEC-03 状态后重跑 p04 批处理给出正式点估计。

### 方案 B：短距多通道哈密顿量 + 激光耦合矩阵元（物理更严格）

DEC-03 原文要求“补齐短距多通道哈密顿量与耦合矩阵元后再解除限制”。若 A+B 决定走物理多通道路线：

1. **建议的数据导出（A 侧）**：选一个截断的裸对态子空间 `S`（例如 `projection_basis_dipoles.json` 中靠近 `|70S,70S>` 的若干主耦合态，或直接由 A 按能量窗口选取）。在选定 `S` 下，A 用 ARC 内部矩阵**直接导出矩阵子块**而非靠 300 个本征态反投影：
   `H_pair(R) = calc.matDiagonal + Σ_k calc.matR[k] / (R·1e-6)^(3+k)` 限制到 `S×S`（单位 GHz，乘 `2π·10⁹` 转 `rad/s`）。直接导矩阵子块是精确的；若只用 300 个本征态投影回裸基底，对一般基底分量的完备度中位数约 0.85，会有截断误差。
2. **激光耦合矩阵元**：光学驱动从 `|5S>` 激发 `|70S>`（双光子有效 Rabi `Ω` 标定于 `3.6 μm` 裸 `70S`），在基底对态基或本征态基下的耦合向量/矩阵由单原子偶极矩阵元（本包 `projection_basis_dipoles.json` 已给出所需形式，亦可在 `dipole_list` 中对任意基底索引生成）与 `70S` 分量振幅相乘得到，并在标称 `R=3.6 μm` 回归标称 `Ω=2π×4.51 MHz`。
3. **B 侧改动**：将双原子里德堡流形从单一 `|r>` 扩展为多个赝能级（或直接在选定 `S` 基底构造双原子传播子），同时保留 Rabi 光强比与 Doppler 失谐接口；用标称 `3.6 μm` 单通道极限做零误差回归，再替换短距样本。

## 6. B 侧 70S 门测试补强（已本地验证通过）

在复核 PR #22 的 `tests/test_rydberg_70s.py` 时（PR 改动本身仅加断言路径、通过复核），B 发现两个非阻塞测试缺口并已写好 6 个测试草案（`test_70s_short_range_guards.py`，本机 `.venv` 下 **6 passed in 2.58 s**）：

1. `test_thermal_candidate_rejects_nonpositive_or_nonfinite_v1`：参数化测试 `V1 = -1e9, 0, nan, inf` 时 `thermal_candidate` 必须抛 `ValueError`（当前 `test_rydberg_70s.py` 未测 B 侧对负/非法 V1 的防线）。
2. `test_thermal_candidate_outer_extension_branch`：现有热门测试只用 A 的 512 对包（存活距离 `2.722–4.672 μm`），完全没覆盖 `A_n200_extension`（`2.25–2.5` 与 `5–8 μm`）。测试草案验证 `R=2.4 μm`（强阻塞，失保真 `<1e-3`）和 `R=5.15 μm`（`V/Ω≈10`，失保真 `>1e-3`，实测约 `0.50%`）并做独立 `expm` 交叉核验。

若方案 A 被采纳，建议再把“14 个抽样可解析 + `<2.04 μm` 仍抛 `CoverageError`”加入回归测试。

### 基组与多极收敛对照（定点 `sigma` 移位对角化）

为避免零能附近密集能级导致固定 `k=200` 窗口把 `+1.8–3.8 GHz` 支路挤出窗外，四组变体统一用定点 `eigsh(sigma=E_branch_baseline, k=250)`（正支）和 `sigma=E_neg_baseline, k=120`（负支）求目标支。每组参数均已用属性与维度核对（其中 `n_range4` 严格断言了 `c.nRange=4, c.lrange=3` 且基组维度 = 官方 `6140`）：

- 能窗 `25→35 GHz`：`nRange=3, lrange=3, energyDelta=35e9, interactionsUpTo=1`（维度 5784）。
- `n_range 3→4`：`nRange=4, lrange=3, energyDelta=25e9, interactionsUpTo=1`（维度 6140）。
- `l_range 3→4`：`nRange=3, lrange=4, energyDelta=25e9, interactionsUpTo=1`（维度 6640；即本包早期脚本里误标为 n_range4 的数据，已按官方维度改名保留为有效对照）。
- 多极项 `interactionsUpTo 1→2`：在 ARC 中开启四极耦合不仅加入 `R^-4`/`R^-5` 项，还会把与对态耦合的基底从 3364 维扩展到 **7308** 维，因此下表反映的是“多极项 + 耦合基底扩展”的共同效果。

| 半径 (μm) | 基线 V/h (GHz) | 能窗 25→35 GHz | n_range 3→4 | l_range 3→4 | 多极 interactionsUpTo 1→2 |
|---:|---:|---:|---:|---:|---:|
| 3.6000 | 0.33591 | +0.01% (+0.0 MHz) | +0.02% (+0.1 MHz) | +0.00% (+0.0 MHz) | +0.64% (+2.2 MHz) |
| 2.5000 | 1.82966 | -0.16% (-2.9 MHz) | +0.19% (+3.5 MHz) | -0.11% (-2.0 MHz) | -1.39% (-25.5 MHz) |
| 2.2500 | 2.77564 | +0.06% (+1.8 MHz) | +0.36% (+9.9 MHz) | +0.86% (+24.0 MHz) | -4.79% (-132.9 MHz) |
| 2.2350 | 2.84643 | +0.08% (+2.3 MHz) | +0.30% (+8.4 MHz) | +0.65% (+18.4 MHz) | -5.21% (-148.2 MHz) |
| 2.1000 | 3.55626 | +0.17% (+5.9 MHz) | +7.80% (+277.3 MHz) | +1.41% (+50.1 MHz) | -11.43% (-406.3 MHz) |
| 2.0639 | 3.76604 | +0.12% (+4.6 MHz) | +6.51% (+245.0 MHz) | +1.65% (+62.2 MHz) | -12.63% (-475.7 MHz) |
| 2.0000 | 4.08058 | -0.72% (-29.5 MHz) | -1.35% (-54.9 MHz) | +4.18% (+170.6 MHz) | -17.26% (-704.1 MHz) |

在 14 个缺失样本所在距离带（`2.0639–2.235 μm` 内 5 个节点）上的汇总：

| 变体（定点窗口核对通过） | 基组维度 | 14 缺失点所在带（2.0639–2.235 μm 内 5 个节点）正支 V/h 相对基线偏移 | 单态权重相对变化 |
|---|---:|---:|---:|
| 能窗 25→35 GHz | 5784 | +0.08% ~ +0.21%（最大 \|偏移\| 0.21%） | -6.9% ~ -1.4% |
| n_range 3→4 | 6140 | -0.54% ~ +7.80%（最大 \|偏移\| 7.80%） | -50.3% ~ -4.2% |
| l_range 3→4 | 6640 | +0.51% ~ +1.65%（最大 \|偏移\| 1.65%） | -21.3% ~ +4.1% |
| 多极 interactionsUpTo 1→2 | 7308 | -12.63% ~ -5.21%（最大 \|偏移\| 12.63%） | -66.8% ~ -14.6% |

**收敛结论与物理边界**：
1. **能量窗口收敛良好，但短距混区对基组扩展与 `argmax` 单态指标敏感**：
   - `energy_delta 25→35 GHz`（基组不变）在带内偏移仅 **`+0.08% ~ +0.21%`**（绝对偏差 `<8 MHz`），能量窗口收敛良好。
   - `l_range 3→4` 偏移为 **`+0.51% ~ +1.65%`**（绝对偏差 `8–62 MHz`）。
   - **`n_range 3→4` 在带内偏移达 `-0.54% ~ +7.80%`**（在 `R=2.10 μm` 为 `+277 MHz`，单态权重相对变化最大达 `-50%`）。这说明在主量子数基组扩大后，`2.06–2.10 μm` 附近的能级混合/近简并支排序发生明显变化，**逐点 `argmax(weight)` 的单态能量并不是 1% 收敛的势能曲线**。
2. **标称门距 `3.6 μm` 对多极项也稳定**：`interactionsUpTo=2` 在 `3.6 μm` 只使 V/h 偏移 **+0.64%（+2.16 MHz）**。
3. **短距 `V` 本身未达 1% 收敛，但门误差对所有这些 `V` 偏移都不敏感**：在 14 个缺失点带内，`interactionsUpTo=2` 使正支 V/h 下降 **约 5.2%–12.6%**（单态权重相对变化 `-67% ~ -15%`），`n_range=4` 也可上移最高 **7.8%**——因此**不能声称短距 `V` 曲线本身达到 1% 精度**。但是把 `n_range4` 曲线（正向上偏）和多极曲线（负向下偏）分别插值到 14 个真实抽样位置代入 B 的 `propagate_sample` 后，**两组相对基线正支的逐样本门失保真最大变化分别只有 `2.74×10⁻⁶` 和 `5.37×10⁻⁶`（平均分别为 `4.62×10⁻⁷` 和 `2.07×10⁻⁶`）**（见 `multipole_vs_baseline_14draw_infidelity.json`）。深阻塞饱和使标量门指标对 ±10% 量级的短距 V 偏差几乎免疫；真正需要如实标注的是标量 rank-1 近似在多通道混合区的物理边界，以及短距 V 曲线自身的多极/基组不确定度。

`convergence_comparison.csv` 保存了全部 11 个节点 × 4 组变体的正支/负支能量、权重和偏差明细。


## 7. 复现脚本说明

本目录附带的脚本（评审过程中使用，非仓库正式代码）：
- `arc_short_range.py` / `arc_short_range_v2.py`：ARC 基线/变体基组构建、并行 `eigsh`（worker 单线程 BLAS 避免过度订阅）、分支追踪、投影与偶极导出。**注意**：`v2` 里的 `run_variants()` 是首轮脚本，其 `n_range4` 存在位置元组误写为 `lrange=4` 且使用 `sigma=0` 固定 200 本征态窗口的问题，**请勿用它复现收敛表**；正式收敛结果请使用下面的两个定点脚本。
- `resume_short_range_variants.py`（`energy35_targeted`、四极 `multipole_up_to_2_targeted`）和 `fix_and_run_n_range4.py`（真正 `n_range=4, l_range=3`，带 `c.nRange`/`c.lrange`/维度断言）：产出本文收敛表所用的定点 `sigma` 移位对角化脚本。
- `arc_eig_worker.py`：并行对角化 worker（含 `solve_radius` 与 `solve_targeted`）。
- `analyze_missing14.py`、`recompute_14_layouts.py`：读取本地恢复的 14 个真实抽样（在 worktree `runs/pr22-review-worktree/runs/pr22-review/missing_handoffs/` 下）做门通道和布局聚合评估。
- `test_70s_short_range_guards.py`：上述 6 个测试草案。
