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
|B 量子门|gate.json 的 terms 和可选 bell_channel|默认施加理想 CZ 后的双比特均匀 Pauli 噪声。可选 bell_channel 输入完整 CZ 操作的 Kraus 矩阵组，替换整个 CZ 演化；每个复数元素写作 [实部,虚部]。矩阵为 4×4，程序校验 ΣK†K=I。开放的泄漏通道需要另扩充空间或单列损失，不支持直接丢弃泄漏振幅。|
|E 读出与集成|bell.json|先抽读出存活，再对每个可用比特独立抽对称误判。守恒检查按所有尝试进行。Bell 态的 XX 与保真度取自读出前模型，独立于 Z 基有限次读数。|

完整 Kraus 通道只供 Bell 支路；纠错支路仍用 gate.terms 明确定义的独立 Pauli 近似。提交门模型时，要分别说明两个表示的推导与适用范围。示例结果中的泄漏未知；演示搬运和读出损失各自有单独假设。

## 接手后做一次有意改变

1. 在 configs 下复制 bell.json；把 bell 字段指向你复制的实验参数文件。
2. 将 readout_survival_per_atom 改为 0。执行 demo 后，所有到达读出阶段的试验都记录为读出丢失；最终正确次数为 0，条件比例为空。
3. 恢复原参数，替换门或时序并另存结果。若将 CZ 换成完整恒等通道，理想单比特门下 Bell 保真度变为 0.25。自动化测试实际覆盖此替换。
4. 把你的输入、参数来源、预期变化和本次报告交给下一位同学。换机抽样可有差异，零噪声解析对照和终点计数守恒应始终成立。
