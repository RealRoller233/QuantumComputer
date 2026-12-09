# ARC 基组收敛与局部拟合：专项交接说明

> 负责人：A / L2 原子制备。计算日期：2026-12-08。
> 本文是 B/E 使用里德堡参数时的优先说明。当前数值状态为 `numerically_converged_within_10pct`，物理状态仍为 `physical_validation_pending`。

## 1. 为什么修改了原先的 C₆

原先的 638.695920 GHz·μm⁶ 来自 2–8 μm 全程拟合。补齐能级跟踪后发现，该区间包含明显的配对态混合或简并跟踪：θ=90° 最小原初配对态权重为 0.1080，全程 RMS 残差为 1.3648 GHz。因此该标量不适合作为默认的纯 $R^{-6}$ 参数。

本次改进不是“换了一个更大的基组得到 638→855”。**主要变化来自弃用短程混合区并改用局部拟合；基组扫描本身显示结果非常稳定。** 原始记录仍保留，未删除或改写历史证据。

## 2. 复核方法

- 真实几何：θ=90°。
- 固定距离网格：3.5、3.6、4.0、4.5、5.0、5.5、6.0、6.5、7.0、7.5、8.0 μm。
- 基准：nRange=3、lRange=3、能量截断 25 GHz、400 个本征矢。
- 单参数对照：本征矢 200、nRange=4、lRange=4、能量截断 35 GHz。
- 预先固定的收敛判据：相对 `baseline_n400` 的局部 C₆ 和 3.6/4.5/6 μm 直接失谐变化均 <10%。
- 局部拟合模型：$|E(R)|=C_6/R^6+A$，独立重拟合与 ARC 返回值逐点核对。
- 拟合器与收敛分析器均使用已知好例、已知坏例做过合成标定。

## 3. 基组与本征矢结果

| 配置 | 基组维数 | 本征矢数 | 6–8 μm C₆/h（GHz·μm⁶） | 最大相对变化 | 判定 |
|---|---:|---:|---:|---:|---|
| baseline_n400 | 3364 | 400 | 854.808141831 | 基准 | 通过 |
| baseline_n200 | 3364 | 200 | 854.808137639 | 4.90×10⁻⁷% | 通过 |
| nRange=4 | 6140 | 400 | 854.808673609 | 0.017189% | 通过 |
| lRange=4 | 6640 | 400 | 854.808136241 | 0.000213% | 通过 |
| 能量截断 35 GHz | 5784 | 400 | 854.822463682 | 0.014760% | 通过 |

五组实际计算共耗时 3624.37 s。最大变化出现在 nRange=4 的 3.6 μm 直接失谐，为 0.017189%，远低于 10% 阈值。

## 4. 当前应使用的两组参数

### 4.1 局部有效 C₆

```text
C6/h = 854.8081418313144 GHz·μm^6
fit range = 6–8 μm
offset = 2.8137247448329126e-05 GHz
RMS residual = 1.7433999218906565e-05 GHz
standard error of C6 = 1.3147937840094233 GHz·μm^6
status = numerically_converged_within_10pct
```

拟合区间从 3.5–8 μm 改到 6–8 μm 时仍表现出约 **7.22%** 的区间敏感性。因此它是当前有效模型参数，不是无系统误差的精密常数，也不能无标记外推到短程强混合区。

### 4.2 实际距离的 ARC 直接失谐

| 距离 | 直接失谐 | 直接 V/Ω | 原初配对态权重 |
|---:|---:|---:|---:|
| 3.6 μm | 0.335908274 GHz | **74.480770** | 0.362304 |
| 4.5 μm | 0.098706652 GHz | **21.886176** | 0.447644 |
| 6.0 μm | 0.018313589 GHz | **4.060663** | 0.489274 |

若把局部 C₆ 代入 $R^{-6}$ 模型，3.6 μm 会得到 87.071716，而直接失谐给出 74.480770。两者已分字段保存；**门位判断优先使用直接失谐**。

## 5. 特别值得注意的交接事项

### 给 B：量子门

1. 不要再把旧全程拟合的 638.695920 当作默认 C₆。
2. 优先读取 `preparation.json` 的 `rydberg.direct_blockade`，使用 L3 提供的实际原子坐标计算或插值直接失谐。
3. 若 Hamiltonian 只能接收单一 C₆，可使用 6–8 μm 局部候选，但必须说明拟合区间和约 7.22% 的区间敏感性。
4. **配对态权重是本征矢组成，不是原子损失率、布居损失或门误差。** θ=90° 时权重接近 0.5 还涉及简并跟踪，不能直接当作 50% 失败。
5. **V/Ω 是相互作用与驱动强度之比，不是 CZ 保真度。** 仍需实际脉冲、失谐、相位和逻辑子空间演化验证。

### 给 E：误差与集成

1. 保留 `validation=physical_validation_pending` 和报告中的 `warnings`，不要把数值收敛改写成实验验证。
2. 原有 `gate_v_over_omega_ARC` 字段仍是局部 C₆ 换算值；新增 `gate_v_over_omega_ARC_direct` 才是直接失谐结果。
3. 展示 `blockade_vs_spacing.png` 时，橙线只画在 6–8 μm 拟合区间，绿色方点是实际距离的直接失谐，不得把橙线延伸到门区后再称为直接计算。
4. `arc_assessment.json` 是下游首选摘要；`rydberg_c6.json` 是原始两角度记录，二者角色不同。

### 给 C / D：几何与重排

- 当前几何候选不变：储备区 6 μm、门区 3.0–3.6 μm。
- 3.6 μm 的直接 V/Ω 仍显著高于参考线 20；6 μm 仅为 4.06。该结论支持分区，但不替代门演化。
- D 继续传递实际到达坐标；不要只传名义区间距。

## 6. 产物索引

| 文件 | 用途 |
|---|---|
| `results/week1/l2_preparation/arc_assessment.json` | 最终候选、收敛比较、直接失谐和警告 |
| `results/week1/l2_preparation/arc_convergence.json` | 五组完整计算记录与逐区间拟合 |
| `results/week1/l2_preparation/arc_convergence.csv` | 可表格化审查的扁平数据 |
| `results/week1/l2_preparation/arc_basis_convergence.png` | 对数坐标的相对变化图 |
| `results/week1/l2_preparation/arc_local_fit_ranges.png` | 局部拟合区间敏感性 |
| `results/week1/l2_preparation/arc_convergence_<label>_fit.csv` | 每个基组的逐点失谐、拟合、残差和权重 |
| `results/week1/l2_preparation/rydberg_c6.json` | 原始 θ=0/90° 记录与全程拟合证据 |
| `results/week1/l2_preparation/blockade_vs_spacing.csv` | 锚定、局部 C₆ 与直接失谐分列数据 |

完整对角化运行留在 `runs/week1-a-arc-convergence/l2_preparation/`；最终第一周发布运行是 `runs/week1-a-preparation-pr/l2_preparation/`。

## 7. 复现

```bash
py -3 -m pip install -r requirements-lock.txt

# 可选：重算原始两角度记录，约 11.85 min
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.arc_c6

# 五组 θ=90° 收敛扫描，本次约 60.41 min；自动导出评估
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.arc_convergence

# 已有运行仅重画/重导出，不重新对角化
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.arc_convergence --finalize-from runs/week1-a-arc-convergence/l2_preparation

# 第一周发布流程与测试
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.week1
PYTHONPATH=code py -3 -m pytest tests/test_l2_preparation_week1.py -q
```

当前最终验收为 **34 passed**，发布运行十一项检查全部通过。尚未完成的是实验校准、B 的实际物理门验证、E 的统一执行器接入和跨电脑复现。
