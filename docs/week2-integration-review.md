# 12 月 18 日联调与验收

**更新**　B 的 PR #10 已合并。[D 的参数对齐及对照实验](D-alignment.md) 补充了 70S 标称通道、A 批量几何交接和 53S 误差分析。下面保留最初的 53S 联调记录。

核对基线为 [main c08dc45](https://github.com/RealRoller233/QuantumComputer/tree/c08dc457bc574b2eb97248c2271549f842795662)、[A 的草稿 PR #9](https://github.com/RealRoller233/QuantumComputer/pull/9) 的 3b5f4f0 和 D 本地第二周代码。下列结果属于模型，均标为 `physical_validation_pending`。本地新增联调未推送。评估依据是可检查的交付物，未提交的个人工作无法判断。

## D 上台要讲什么

1. 展示 [A 的 5 原子试验](../results/week2/d_integration/a5/report.json) 和 [控制表](../results/week2/d_integration/a5/control_table.json)。四次串行各 205 μs，末尾 50 μs 包含两个理想 H，搬运开始到 CZ 共 870 μs。选取门区第一行，初始双束缚 487/512，门前保留 482/487。这里只要求选中两颗保留，四颗共同保留另见 transport.json。
2. Bell 读出前逻辑存活态保真度 0.89515，⟨XX⟩ 为 0.86412。读出后偶宇称 15,704/17,576。偶宇称本身不能证明纠缠。用 [Grover 控制表](../results/week2/d_integration/a5/grover_control_table.json) 演示标记 11，理想一次迭代从 25% 升至 100%。同一热样本的逻辑 CZ 在两处复用，假设泄漏不可恢复，H/X 理想。逻辑存活条件下读出前 P(11) 为 92.22%，带误判后为 13,854/15,643。两组线路分别跑，不能相乘。
3. 切到 [64 布局统计](../results/week2/d_integration/batch64/report.json)，解释两个分母，再展示 [3 原子失败](../results/week2/d_integration/a3/report.json) 和 [快速搬运失败](../results/week2/d_integration/bell_fast/report.json)。前者不排门，后者有规划但 0/497 初始束缚对保留。两者均无物理 CZ、无 QEC 样本，条件成功率为空。快速方案用的是旧七原子对照。
4. E 展示 [d=3 对比图](../results/week2/d_integration/a5/comparison.png) 和 [噪声映射](../results/week2/d_integration/a5/L4/mapping.json)。A 的 5 原子样例每组 20,000 次，3 轮共假设 60 μs。X/Z 逻辑错误率为 38.65% / 40.195%，同时长裸原子抽样为 0.275% / 0.175%。当前条件模型下没有净收益。QEC 是从同批门通道出发的独立存储实验，排除泄漏、未知耗散与跨门关联，不代表含损失纠错，也没有在四个门位上执行完整表面码。

## 分母与复核

| 试验 | 成功 / 两颗均可读 | 条件率及 95% 区间 | 成功 / 所有尝试 | 全过程率及 95% 区间 |
|---|---:|---:|---:|---:|
| Bell 读到 00 或 11 | 25,661 / 28,628 | 89.64% [89.22%, 90.06%] | 25,661 / 32,768 | 78.31% [75.39%, 80.22%] |
| Grover 读到 11 | 22,786 / 25,740 | 88.52% [88.04%, 89.01%] | 22,786 / 32,768 | 69.54% [66.77%, 71.52%] |

取 [PR #9 试验表](https://github.com/RealRoller233/QuantumComputer/blob/3b5f4f043a522b358ce900a36eac4b777f118e8d/results/week2/l2_preparation/loading_trials.csv) 中 p=0.50 的前 64 行（p04_t0000 至 t0063），逐行由种子还原 16 站点 CSV，SHA-256 必须匹配。63 份几何成功，1 份资源不足。每布局 64 次热抽样，重用热样本做 512 次下游尝试，失败布局也占 512 次。每条线路有 64 个独立布局，不能宣称独立装载了 32,768 次。区间按布局整组有放回重抽 2,000 次。没有覆盖模型不确定度。单一已装载样例只报给定布局的结果，整机率留空。旧固定七站各以 0.90 独立装载且必须全齐，Bell 为 39.19%，Grover 为 34.37%，不能与随机布局混用或解释为优化增益。

## A 的 PR #9 审查

- 独立重建根种子 20261215 的 11,000 个布局，试验表 Git blob 为 `c0b3415aa96116267fa8ecdab3aa2ad62ad5c917`，整批摘要为 `31724036c7f2dc5ff0b1dfd866310cdc050ba581876f10be18dc2654fca8c1dc`，均与提交一致。共 96,707 颗已装载原子。五个代表目录各五份清单文件、原子顺序、μm→m、E preparation schema 均通过。用本地 D 规划器重新计算，11 个工作点逐点对上。基线 988/1,000，资源充足后 988/988，跨工作点 10,516/11,000。限步反例不进入统计。这里复算的是装载与几何，未重跑 A 全套 ARC 计算或 PR 全仓测试。
- **建议 A 说明温度口径。** 200 μK、1 mK 下筛选比为 0.20。冷却终温 201.983 μK 下为 0.201983。若把 ≤0.20 也作为终温约束，原网格中最低可行深度为 1.25 mK，需要重新核算功率和搬运。当前保留 A 的 1 mK 方案，不自行更改物理假设。
- **建议 A 修参数来源。** [week2.py](https://github.com/RealRoller233/QuantumComputer/blob/3b5f4f043a522b358ce900a36eac4b777f118e8d/code/neutral_atom/layers/l2_preparation/week2.py#L319-L335) 顶层 preparation 仍复制首周的 tweezer 和 rydberg，代表样例另取优化后的光镊记录。本次选值恰好相符。改候选值后应从选定机器重建相关字段，统一总功率 W/mW，并让基线样例跟随 baseline_p_load。D 已加入机器、选定参数和样例的一致性检查。
- 发布目录只保留试验表、汇总和代表样例，批量几何脚本需要完整 trials/。可以重跑 A 或按本次方法从索引重建并校验，不能把缺文件当空阵列。

## 责任与接口

| 成员 | 已有证据和本次修复 | 仍需处理 |
|---|---|---|
| A 制备 | 第二周批量和五份交接样例通过复核。D 从 A 读取终温、阱深、束腰、实际占据与门区几何，禁止对正式布局二次装载 | 确认温度筛选条件。L1→L2 仍为现象学接口，p_load 外生 |
| B 门 | 九维全局脉冲、实际间距、速度导致的多普勒项和热通道已接。5 原子样例门距 3.599996 μm，冷中心 CZ 平均保真度 98.21%，热平均 87.26% | 53S 参考脉冲按 3.4 μm 拟合，A 是 70S/3.6 μm 候选。需联合重拟合或确认统一工作点，不能直接套用 A 的 C6。散射、寿命、激光噪声待补 |
| C 系统 | 仓库可见光路几何、场计算和真空装置渲染。现在保存原始门位、平移后的到达态及控制表，并校验移动、等待、X、CZ 等字段 | 当前将 D 门对中点平移到 B 光轴参考系，偏移 (+1.7, −28.2, 0) μm。需确认实验室原点、轴向、光束覆盖、设备时序和全局控制表。120 ms 装载占位未纳入 A 的 MOT 与冷却时序，未见本周独立三维验收证据 |
| D 重排与算法 | 完成多步搬运、失败分支、Bell、理想及冻结通道 Grover、64 布局统计。输入快照可复跑 | 仍是二维模型，残余相位未知。第二次 CZ 未重新推进原子运动。与 C 对齐设备参数，与 E 复核分母 |
| E 集成与读出 | D 分支已接 15 项 Pauli 通道与 Stim/PyMatching，校验热样本编号、到达态、事件及门距。未算相位保存 null。读出损失和误判分开 | 读出存活 0.99、翻转 0.02 是参考假设。误差映射只在无泄漏条件下成立。地基常规入口仍是单 move，D 通过同一 execute 的 d_bell 配置分支运行 |

## 复跑

在包含 PR #9 和本次 D 修改的仓库根目录、已安装依赖的环境中执行。每次使用新目录。本机使用 Python 3.14.7、NumPy 2.5.5、SciPy 1.18.1、Stim 1.16.0、PyMatching 2.4.0，数值库版本高于仓库锁定范围，尚待锁定环境跨机复现。

```powershell
$env:PYTHONPATH = "code"
python scripts/check_pr9.py
python -m neutral_atom validate --config configs/week2/d_a5.json --out runs/demo-a5
python -m neutral_atom plot --run runs/demo-a5
python -m neutral_atom validate --config runs/demo-a5/inputs/bundle.json --out runs/demo-repeat
python -m neutral_atom.layers.l5_circuit.week2_batch --out runs/demo-batch
python -m neutral_atom grover --out runs/demo-ideal
python -m unittest discover -s tests -p "test_week2_integration.py" -v
```

本工作区复用已有依赖时可用 `$env:PYTHONPATH = "code;runs/pr7-deps"`。单次目录下的 L5/attempts.csv 是 Bell，L5/grover/attempts.csv 是 Grover。复跑对照的报告、控制表、映射和两份尝试表逐字节一致。

配置均在 configs/week2/。d_a5、d_a4、d_a3 分别为 5、4、3 原子，d_bell、d_bell_fast、d_bell_detours 保留原对照。d_aom、d_eom 使用器件配置中的参考距离和每步 10、2 μs 稳定时间，EOM 为假设。d_slm 采用每步 128 帧的理想阶跃，原 60 Hz 距离损失代理仍在 device_comparison.py 中单独比较，无到达速度，不能直接接物理 CZ。路径可选 greedy、greedy_then_backtracking、greedy_then_detour。选项的路径、原子对和时序可不同，[试跑结果](../results/week2/d_integration/options.json) 只说明能运行，不据此给器件排名。
