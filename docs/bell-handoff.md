# 从装载到读出：整机地基交接

这页保留两原子 Bell 样例的通道替换方法。最新 AOD 整机基线和各组接入点见[当前交接入口](foundation.md#当前交接入口)。

先看[已运行的 Bell 报告](../results/bell-foundation/Bell运行报告.md)。这里有两个计算任务共用同一个门输入：Bell 程序追踪两原子的量子态与读出，d=3 记忆实验分析纠错性能。两个实验各自抽样，分母各自统计。

## 从哪里开始

在仓库根目录，按[环境安装说明](foundation.md)激活环境，再执行：

```sh
python -m neutral_atom validate --config configs/bell.json --out runs/bell-first
python -m pytest -q
python -m neutral_atom demo --config runs/bell-first/inputs/bundle.json --out runs/bell-replay
python -m neutral_atom plot --run runs/bell-replay
```

先看运行目录里的 Bell运行报告.md。L5/bell_state.json 给出每个门事件后的 4×4 密度矩阵，实部和虚部分开保存。L5/attempts.csv 每行从一次装载尝试开始，记录两原子的装载、搬运存活、读出存活掩码，能够双原子读出时记录理想探测值和误判后的值。空栏表示该阶段未产生可用的双原子读数。报告中的各类终点相加应等于总尝试数。

## 让一个新模块接进来

复制 configs/bell.json 到同一目录，改自己的输入路径，使用新的输出目录。所有长度 m，时间 s，基序 00、01、10、11，控制表操作数第一位对应 q0。默认值都是联调假设。

|负责人|替换的输入|当前实现和验收|
|---|---|---|
|A 制备|preparation.json、bell.json 中每原子装载概率|两个指定站点独立抽样。概率设为 0 时所有试验止于装载，条件成功率为空。可将独立模型扩展为逐次占据接口。|
|C 时序|bell_control.json|时间表逐门执行 H(q0)、H(q1)、CZ、H(q1)。最后三个门合成 CNOT。检查门位原子、事件引用、起始时间、时长。时序目前只控制先后及记录，尚未按持续时间积分脉冲。|
|D 重排与程序|arrival.json、控制表|坐标和速度来自到达样例，搬运存活按每原子独立抽样。选用 arrival_failed.json 后，装载成功的试验止于重排。当前样例只含两原子，不模拟路径搜索。|
|B 量子门|gate.json 的 terms 和可选 bell_channel|默认施加理想 CZ 后的双比特均匀 Pauli 噪声。可选 bell_channel 输入完整 CZ 操作的 Kraus 矩阵组，替换整个 CZ 演化；每个复数元素写作 [实部,虚部]。矩阵为 4×4，程序校验 ΣK†K=I。物理 Rydberg 场景另输出 error_budget.json、gate_channel.json 和热样本 thermal_channels.npz；含泄漏时使用 9×4 完整通道及单列 gate_leakage，不能压缩成普通 4×4 保迹通道。|
|E 读出与集成|bell.json|先抽读出存活，再对每个可用比特独立抽对称误判。守恒检查按所有尝试进行。Bell 态的 XX 与保真度取自读出前模型，独立于 Z 基有限次读数。|

原始演示门通道只供 Bell 支路，纠错支路使用 gate.terms 明确定义的独立 Pauli 近似。物理 Rydberg 场景则由热系综逻辑块生成无泄漏条件下的 Pauli-twirl 映射，并在 mapping.json 中记录假设、排除项和解析校验。提交门模型时，要分别说明 Bell 与 QEC 表示的推导和适用范围；全过程损失与未知耗散仍未进入 Stim。

## 物理门的误差预算与泄漏分辨通道

物理 Rydberg 运行新增三份 L4 产物：

- `error_budget.json`：相干相位/旋转、有限阻塞、逻辑空间泄漏、热运动以及未知耗散分项。所有诊断均为 `non_additive=true`，不能直接相加或填入 `DEPOLARIZE2`。
- `gate_channel.json`：标称单个 Kraus 等距矩阵 $K$，输入基序为 00、01、10、11，输出基序为 00、01、0r、10、11、1r、r0、r1、rr。矩阵形状为 9×4，满足 $K^\dagger K=I_4$，保留五个泄漏态及其与逻辑态的相干振幅。
- `thermal_channels.npz`：逐保留热样本的复数 `kraus` 数组，形状为 `(retained_pairs, 9, 4)`；`draw_indices` 给出对应的原始热样本编号，权重为保留样本上的均匀权重。

读取热通道示例：

```python
import numpy as np

with np.load("L4/thermal_channels.npz") as saved:
    channels = saved["kraus"]
    draws = saved["draw_indices"]

assert np.allclose(channels[0].conj().T @ channels[0], np.eye(4))
logical_block = channels[0][[0, 1, 3, 4], :]
```

Bell 支路可以测量泄漏标志：用逻辑行做条件演化，以列范数得到逐输入泄漏概率，并把泄漏尝试列入独立 `gate_leakage` 终点。只有完整 9×4 通道是无条件保迹表示；丢弃泄漏行后的 4×4 逻辑块通常降迹。外部 `bell_channel` 仍接受严格的 4×4 保迹 Kraus 组，适用于无泄漏或已另有损失契约的通道。

## 接手后做一次有意改变

1. 在 configs 下复制 bell.json；把 bell 字段指向你复制的实验参数文件。
2. 将 readout_survival_per_atom 改为 0。执行 demo 后，所有到达读出阶段的试验都记录为读出丢失；最终正确次数为 0，条件比例为空。
3. 恢复原参数，替换门或时序并另存结果。若将 CZ 换成完整恒等通道，理想单比特门下 Bell 保真度变为 0.25。自动化测试实际覆盖此替换。
4. 把你的输入、参数来源、预期变化和本次报告交给下一位同学。换机抽样可有差异，零噪声解析对照和终点计数守恒应始终成立。

## 第二周任务 4：Bell 损失感知演示与全过程成功率

2026-12-16 使用现有 53S AOD 参考场景生成基线，并新增 `configs/aod_bench_failed_arrival.json` 作为唯一改动 `arrival` 输入的失败对照。结果包位于 `results/week2/bell_loss_aware/`，每个场景各保存 `bell.json`、`report.json` 和逐次 `attempts.csv`。

```bash
PYTHONPATH=code python -m neutral_atom validate --config configs/aod_bench.json --out runs/b-w2-bell-loss-baseline
PYTHONPATH=code python -m neutral_atom validate --config configs/aod_bench_failed_arrival.json --out runs/b-w2-bell-loss-failed-arrival
```

| 指标 | 53S 参考基线 | 重排失败对照 |
|---|---:|---:|
| 全部尝试 | 20,000 | 20,000 |
| 装载不足 | 19,911 | 19,906 |
| 重排失败 | 0 | 94 |
| 搬运丢失 / 读出丢失 | 0 / 0 | 0 / 0 |
| 门泄漏终点 | 0 | 未到达门，不计 0 |
| 正确 / 错误奇偶性 | 81 / 8 | 0 / 0 |
| 条件成功率 | 81/89 = 91.01%，95% [83.25%, 95.37%] | `null`，无可读试验 |
| 全过程成功率 | 81/20,000 = 0.405%，95% [0.326%, 0.503%] | 0/20,000 = 0 |
| 读出前 Bell 模型保真度 | 0.998550657684 | `null` |

条件成功率的分母是实际完成双原子读出的 89 次；全过程成功率的分母是全部 20,000 次装载尝试，两者不得混用。基线的逻辑存活为 0.998475230434，虽然本次有限样本中 `gate_leakage=0`，这不代表模型泄漏概率为零；搬运和读出的零计数同理。失败对照的 94 次是在两原子均装载成功后止于 `insufficient_atoms`，没有伪造 Bell 态、保真度或条件成功率。

`tests/test_bell_loss_demo.py` 逐行审计共 40,000 次尝试，重算终点计数、Z 读数、Wilson 区间和两类成功率，并检查基线与首周冻结 Bell 结果逐值一致。完整回归为 **119 项测试及 25 个子测试通过**，机器可读验收见 `acceptance.json`。本演示仍是模型结果，不是 70S 新门或实验验证；Bell 支路的全过程记账也没有被冒充为 Stim QEC 的损失感知映射。
