# D 第二周补充实验：为什么 B 和 D 的结果差这么多

基于 D 分支 2d85dc7 和已合入主线的 A #9、B #10。本次只调整 D 的输入、交接、验证和实验脚本。物理验证状态保持 `physical_validation_pending`。

**结论**　Bell 全过程成功率的巨大差异首先来自装载概率与储备位数量。53S 条件纠错结果对温度和脉冲拟合距离十分敏感。在试验布局下，取消四步搬运、保留等时长热运动后，逻辑错误率依旧接近 40%。当前证据不支持把这个差距主要归咎于规划路径。

![53S 对照实验](../results/week2/d_alignment/comparison.png)

## 1. 先统一分母

| 模型 | 单站概率 | 资源门槛 | 通过率 |
|---|---:|---|---:|
| B 参考 | 0.067280 | 两个指定位点都装载 | 0.453% |
| 同样两站，只改为 A 的概率 | 0.50 | 两个指定位点都装载 | 25.0% |
| A/D 资源检查 | 0.50 | 16 站至少 4 个原子 | 98.936% |

以上是独立装载的解析概率。最后一项仅表示资源足够，仍可能有重排或后续失败。B 的概率来自源模型，A 的概率为外生场景。现在没有依据把其中一个覆盖另一个。

复跑 B 得到 81/20,000 全过程正确，81/89 双可读条件下正确。以 B 记录的热通道和独立读出误判计算，装载成功后预计有 93.94% 的尝试读到偶宇称，从装载前计为 0.425%，与有限抽样的 0.405% 相容。保持其余项固定，只改为 p=0.5，预计为 23.49%。

D 采用 A 的前 64 个 p=0.5 布局，63 个排满。每个布局分别做 512 次下游抽样，不重复计算装载概率。Bell 25,661/32,768 = 78.31%，双可读条件下 25,661/28,628 = 89.64%。两组成功率不能直接解释成算法提升倍数。B 从初始双束缚对再抽样，D 把初始未束缚也计入分母，另有 1D/2D、阱深、束腰与路径差别。

## 2. 用同一套 53S 脉冲做控制实验

B 的原始 5 μK、3.4 μm 场景复现 X/Z 错误数 14/9，每基 20,000 次。只改温度为 A 冷却终温，错误数增至 5,458/5,388，门前间距标准差从 0.054 增到 0.383 μm。

D 取 A 的 p04_t0000，同一原子对、1 mK 阱深和 1 μm 束腰，热种子 20261211 至 20261213，每组 512 个样本。每基每组 20,000 次，使用相同的 QEC 种子和 3 轮 60 μs 时长。以下为三个热种子的算术平均，不能当作三组独立的装载试验。表面码条件于无泄漏，裸原子 X/Z 抽样对照为 0.275% / 0.175%。

| D 的对照 | X 错误率 | Z 错误率 | 读出前条件 Bell 保真度 |
|---|---:|---:|---:|
| 201.983 μK，3.6 μm，四步搬运 | 38.86% | 40.71% | 0.8928 |
| 在终点静止 870 μs，保留热运动 | 39.13% | 40.81% | 0.8933 |
| 仅关闭门内多普勒项 | 36.50% | 38.22% | 0.9082 |
| 仅把门前位置固定到阱中心 | 8.55% | 7.50% | 0.9689 |
| 只改门中心距至 3.4 μm | 25.87% | 27.62% | 0.9318 |
| 只降低温度至 5 μK | 3.90% | 4.03% | 0.9819 |
| 同时改为 5 μK 与 3.4 μm | 0.043% | 0.042% | 0.9987 |

静止对照在最终站点重新积分相同时间。改门距只平移进入门模型的样本，保留相对于各自阱中心的偏移、速度与存活掩码，不改变真实路径。固定位置会同时改变光强和相互作用，不能单独归为某一项。多普勒关闭仅在门模型计算中进行，原始速度不改。各效应互相影响，不能相加。温度指输运初始温度，尚未测定实验门区温度。

在这套 53S 模型里，门距通过 R 的负六次方影响阻塞项。D 的热间距标准差约 0.357 μm，降温后约 0.050 μm。对齐温度和距离后，B 与 D 的结果进入同一数量级。现有试验无法排除其他布局、其他器件或快搬运条件下的运动损失。

## 3. 70S 是独立标称对照

`configs/week2/d_a5_70s.json` 读取 B 的 fit、rydberg_gate 和 9×4 gate_channel。与 A 的 70S、3.6 μm、4.51 MHz、直接失谐 0.335908 GHz、V/Ω = 74.48077 做一致性校验。使用直接 ARC 点，不取局部 C6 拟合外推值。CZ 和 Grover 两次 CZ 的单门时长均为 302.418 ns。快照包含 B 的三个文件，复跑无需回读原候选目录。

同样 64 份占据和输运结果已逐文件核对。只在保留原子对上复用 B 的标称通道，得到 [Bell 87.79%、Grover 87.77%](../results/week2/d_alignment/batch64_70s/report.json) 的全过程模拟值。原 53S 热通道结果是 [78.31%、69.54%](../results/week2/d_integration/batch64/report.json)。两个分支包含的误差项不同，不能据此断言换成 70S 的实际收益。70S 的热样本只决定是否到门，未把位置、速度或光强波动转为门误差。它的 QEC 只用于检查接口，即使抽到零次错误也不代表真实误差为零。

**留给 A、B 确认**　A 的 200 μK 工程筛选与 201.983 μK 冷却终温是否使用同一 ≤0.20 判据，当前保持 1 mK 和 0.201983 的实际比值。B 需要给出 70S 在门位分布范围内的相互作用随距离变化、局部驱动和失谐模型。未把 53S 的半径或 70S 单点值外推。

## 4. 交接与复跑

从仓库根目录运行，输出目录需为空缺路径。使用完整项目环境或本地已有的 `code;runs/pr7-deps`。本次本地 Python 3.14.7、NumPy 2.5.5、SciPy 1.18.1、Stim 1.16.0、PyMatching 2.4.0，未验证仓库锁定环境。

```powershell
$env:PYTHONPATH = "code"
python -m neutral_atom validate --config configs/week2/d_a5.json --out runs/check53
python -m neutral_atom validate --config configs/week2/d_a5_70s.json --out runs/check70
python -m neutral_atom.layers.l5_circuit.week2_batch --config configs/week2/d_a5_70s.json --out runs/check70batch
python scripts/d_compare.py --out runs/check-bd --repeats 3
python scripts/d_compare_plot.py runs/check-bd
python -m neutral_atom.layers.l3_rearrangement.d_to_b results/week2/l2_preparation/d_artifacts/representative/success.json --out runs/check-geometry.json
python -m unittest discover -s tests -p "test_d_alignment.py" -v
```

几何文件经 D 的 `d_to_b` 入口交给 B，兼容 A 批量出处和 D 的单次 JSON，分别保留 JSON 与上游 CSV 的摘要。运行目录下 `L3/b_geometry.json` 只代表几何，`L3/bell_handoff.json` 才是含逐次位置速度的到达信息。不要将 transport.json 直接传给 B 的旧几何入口。残余相位仍为 null。

[逐种子对照 CSV](../results/week2/d_alignment/summary.csv) · [装载概率与实验设置](../results/week2/d_alignment/summary.json) · [70S 控制表](../results/week2/d_alignment/a5_70s/control_table.json)
