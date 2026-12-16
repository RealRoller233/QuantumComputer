# D 第二周交接

最新联调、A 的 PR #9 复核、物理通道 Grover 近似和 64 布局结果见 [第二周集成审查](week2-integration-review.md)。下文保留原固定七原子对照及理想 Grover 的验收记录。

公共入口 `neutral_atom validate` 接收 `configs/week2/d_bell.json`。它读取 A 的占据样例，运行 D 的四门位规划和串行搬运，交给 B 的物理 CZ 通道，再用 E 的 Bell 抽样和读出生成逐次记录。常规 E/B 配置继续走原执行路径。

## 复跑

按地基环境安装依赖。在仓库根目录执行以下命令，并为每次运行使用新的输出目录。

```powershell
$env:PYTHONPATH = "code"
python -m neutral_atom validate --config configs/week2/d_bell.json --out runs/d-bell
python -m neutral_atom validate --config configs/week2/d_bell_fast.json --out runs/d-bell-fast
python -m neutral_atom validate --config runs/d-bell/inputs/bundle.json --out runs/d-bell-replay
python -m neutral_atom grover --out runs/d-grover
python -m neutral_atom plot --run runs/d-bell
python -m unittest discover -s tests -p 'test_d_week2.py' -v
```

- `inputs/bundle.json` 包含可独立复跑的配置和输入快照。`control_table.json` 记录四步移动、等待、单比特 H、CZ 和读出。门前采样时刻对应 `cz-001`。
- `L3/transport.json` 和 `L3/bell_handoff.json` 保存原始样本编号、原子顺序、坐标、速度和束缚掩码。`L4/gate_channel.json` 记录用于对齐光学参考门区的平移量，实际相对位置与间距保留。`L4/thermal_channels.npz` 用原始样本编号索引保留样本的通道。
- `L5/attempts.csv` 的每一行从一次装载尝试开始。`loaded_source_atoms` 的排序见 `report.json` 的 `source_atom_ids`。`thermal_pair_draw` 关联 D 的样本编号，`cz_executed` 记录该次尝试是否进入物理门。

## 12 月 18 日汇报证据

| 指标 | 870 μs 搬运 | 130 μs 对照 |
| --- | ---: | ---: |
| 初始双束缚热样本中门前保留 | 495 / 497 | 0 / 497 |
| 读出前条件 Bell 保真度 | 0.8956 | 空 |
| 读出前条件 ⟨XX⟩ | 0.8621 | 空 |
| Z 基 `00, 01, 10, 11` 有效读数 | 4350, 202, 648, 3488 | 0, 0, 0, 0 |
| 条件偶宇称成功率 | 7838 / 8688 = 90.22% | 空 |
| 从装载计起的偶宇称成功率 | 7838 / 20000 = 39.19% | 0 / 20000 |

两个比率的 95% Wilson 区间、全部终点计数、复跑核对和 Grover 概率见 [验收记录](../results/week2/d_bell/acceptance.json)。Bell 的保真度和 ⟨XX⟩来自读出前的逻辑存活态，Z 偶宇称来自有限次带读出误差的抽样。

Grover 的 oracle 标记 `11`，用一次扩散把理想标记态概率从 0.25 提高到 1。线路共用 D 的 H、CZ 和 `[00,01,10,11]` 基序。`run_grover` 在 oracle 和扩散两个 CZ 事件接受逻辑门回调，后续可接物理门模型。

## 适用范围与待复核

- 装载采用 A 样例中的固定占据布局，加上 E 参考配置对七个已占据源位各用 0.90 的独立装载概率。缺任何一个源位即记装载失败。模拟复用该布局的规划，搬运通过条件为所选 Bell 原子对同时保留。数值属于这个固定布局的全过程模型估计。
- 联调用 B/E 仓库已有的 53S 参考脉冲，870 μs 方案的冷中心门距约 3.60002 μm。坐标平移、理想 H、二维搬运、`null` 残余相位和未知耗散均受 `physical_validation_pending` 限定。
- A 复核装载样例与取样口径，C 复核移动事件和门区坐标，B 确认参考脉冲适用范围，E 复核公共入口和统计分母。人工签核待补。
