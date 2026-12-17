# A 第二周参数交接

交付目录为 [results/week2/a_thermal_handoff](../results/week2/a_thermal_handoff/)。以下数据路径相对于该目录。此交付配合 D 的提交 571e1ec、B 的 70S 标称门和 A 的第二周制备结果使用。全部数值为模型输出，物理状态为 `physical_validation_pending`。

## 给 B：70S 相互作用

1. 用 `70S_direct.csv` 核对标称输入。12 个直接能谱点覆盖 2.5–5.0 μm。半径 3.6 μm 取自保存的 n400 对角化原始能谱，其余点取自 n200 距离扫描。列中的 n200/n400 指求出的本征矢数量。每行的列号从零开始，限于该距离和对应矩阵。
2. `V1_over_h_MHz` 给出相对于未相互作用原子对的**带符号**能量位移除以 h，单位 MHz。`V1_over_hbar_rad_s` 可直接与现有哈密顿量的 `interaction_rad_s` 对齐，换算为 2π × 10⁶ × MHz 数值。3.6 μm 处为 +335.908274 MHz，即 +2.1105739304 × 10⁹ rad/s；与已发布门文件一致。第二个本征态为 +341.264387 MHz。原始配对态在两态中的权重分别为 0.362304 和 0.358205。
3. 两组列按该距离下对原始 |70S₁/₂, mⱼ=+1/2; 70S₁/₂, mⱼ=+1/2⟩ 的权重排序。第一列组供复现 B 现有标量模型，第二列组供检查态混合。避免直接相加、按权重平均或跨距离用列号认定绝热分支。n400 原始矩阵位于 `inputs`，n200 原始矩阵位于 `results/week1/l2_preparation`，多通道驱动仍需 B 确认耦合矩阵元与偏振。
4. `70S_by_draw.csv` 用 `draw_id` 与 `inputs/bell_handoff.json` 中的两原子顺序一一对应。512 次热抽样中 487 对初始均束缚，482 对在门前均保留，后者的距离为 2.722369–4.672001 μm。丢失的 30 对保留原始记录，门作用列留空。速度和逐原子存活掩码见原始 JSON。计算门间距对比请使用同一次抽样内的两个原子。
5. 样本来自一个代表布局，初温 201.983002 μK，种子 20261211，门前取样时刻 870 μs。模拟在 xy 平面内运动，A 配置的偏置轴沿 z，所以这批存活原子对与 z 轴夹角均为 90°。表使用 ARC 的 θ=90°、φ=0° 参考能谱，在当前轴对称标量近似下用于平面内的方位角。实际方位角保存在 `phi_lab_deg`。该能谱计算未显式纳入 9 G 偏置的 Zeeman 位移、实际偏振驱动或轴向热分布。
6. 逐抽样位移采用 log(R)–log(正频移) 单调分段三次插值（PCHIP），超出范围停用。逐个留出内部直接能谱点时，两列最大相对偏差约为 0.209% 和 0.202%。这项数值检查覆盖网格插值，无法给出完整物理模型的误差上界。改变门距、偏置轴或搬运模型后，先核对新的角度和距离范围。
7. B 下一步可固定同一脉冲，先在标称位置、零速度下回归原通道，再对存活样本加入局部光强与速度失谐，计算含泄漏的热门通道。D 的残余相位字段仍为空。

## 给 D：16 位装载输入

| 工作点 | 所用索引 | 至少装到 4 个 | Wilson 95% 区间 | 独立二项理论值 |
|---|---|---:|---:|---:|
| A 基线 p=0.50 | `loading/index_p04.csv` | 988 / 1000 | 97.91%–99.31% | 98.936% |
| 源模型 p=0.0672802434048984 | `loading/index_p11.csv` | 21 / 1000 | 1.38%–3.19% | 1.938% |

均使用 4×4 储备阵列、6 μm 间距，每位点独立装载，资源门槛为 4。沿用 A 的根种子 20261215 与按工作点派生种子的规则。保留原 p04 的试验编号、种子、占据和全部索引字段；p11 在原有 11 个工作点后追加，使用独立的派生种子。模型概率来自 B 的 `results/aod-bench/L2/source_loading.json`；在 16 个位点上使用同一概率是本次架构对照的假设。按文末构建步骤可在输出目录的 `loading/trials` 下重建全部占据 CSV。每一行都是一次初始装载尝试，包含空阵列与资源不足试验。重复下游采样时保留布局编号，勿重复抽装载。

在含 D 提交 571e1ec 的检出根目录执行，`$packet` 指本 PR 检出中的交付目录。分别指定单工作点索引；输出使用新目录。命令启动 D 的批量下游模拟，本包已执行的核验范围见下节。

```powershell
$env:PYTHONPATH = 'code'
$packet = 'C:\path\to\PR-checkout\results\week2\a_thermal_handoff'
$pythonExe = '.\.venv\Scripts\python.exe'
& $pythonExe -m neutral_atom.layers.l5_circuit.week2_batch --config configs/week2/d_a5_70s.json --index "$packet\loading\index_p04.csv" --out "runs/check-70s-p04"
& $pythonExe -m neutral_atom.layers.l5_circuit.week2_batch --config configs/week2/d_a5_70s.json --index "$packet\loading\index_p11.csv" --out "runs/check-70s-p11"
```

## 温度和阱深

- A 的现象学冷却平衡温度为 200 μK，从 1 mK 经 30 ms 后的输出为 201.983002 μK。将后者作为输运初温。当前门前样本已经包含输运后的坐标和速度；计算门时直接使用样本。
- 5 μK 是额外冷却的对照输入。要跑这一档，D 需以新初温重算输运和保留掩码，B 再据此评估门。当前文件只包含 201.983002 μK 的代表布局。
- 温度对照固定 1.0 mK 阱深、1 μm 束腰和 3.6 μm 标称门距。若要求冷热深比 kBT/U₀ ≤ 0.20，201.983002 μK 在 1.0 mK 时为 0.201983；A 现有离散候选中第一个达标的是 1.25 mK，比值为 0.161586。改变阱深时单开一组对照并重算输运。实验最低必要冷却温度要等 70S 热门误差与存活率结果。

## 核验与复现

在本 PR 检出根目录运行。构建阶段只需要仓库内文件和项目 Python 环境。输出目录须使用新路径。全量逐次占据在运行时生成，两个已发布索引中的 SHA-256 可供独立核对。

```powershell
python -m scripts.a_week2_handoff --out runs/a-week2-handoff
```

D 接口核验还需本地 Git 对象库可读取 D 的提交 `571e1ec9b88ab30687817eb2fff0eb4bdf733eb9`。新克隆可用以下命令取得该分支，然后回放。校验脚本逐一比对六份已发布数据，核验 512 次热抽样，使用 D 原版读取器重建 2000 份占据并校验哈希，最后用标称 70S 模型验证资源充足和不足两个布局。

```powershell
git fetch origin feature/xxy-d-week2
python -m scripts.verify_a_week2_handoff --run runs/a-week2-handoff
```

n200 能谱来自 `results/week1/l2_preparation/arc_theta90_*.csv`。本目录保留 n400 原始矩阵，来自 A 首周收敛运行 `week1-a-arc-convergence`。B 标称门读取 `results/week2/l4_70s_candidate/rydberg_gate.json`。D 的到达表取自同一 D 提交的 `configs/week2/d_a5_70s.json` 验证运行生成的 `L3/bell_handoff.json`。
