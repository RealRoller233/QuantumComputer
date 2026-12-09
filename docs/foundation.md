# 地基交接与验收

## 地基已完成的工作

- **跑通两原子 Bell 整机仿真。** 从铷源输运和装载开始，经 AOD 光镊搬运、热运动与全局 CZ，到 Bell 态读出。每次尝试都记录读数或失败阶段。
- **建立参数化装置模型。** 完成光学桌 Blender 总装，并把镜座位置、光束功率、AOD 射频和中继焦距等参数接入计算。改动后可以追踪光路、阱深、实际门位和门结果的变化。
- **建立联调与复现流程。** 提供配置和输入校验、统一控制表、可替换样例、各层运行记录，以及独立的 d=3 QEC 联调场景。最新整机基线已用保存的输入复跑，热平均门结果及逐次试验记录一致，31 项自动化测试通过。

这版可以开始分组联调。装置物理参数仍需标定，物理门误差到 QEC 的映射仍待验证。

## 当前交接入口

可以用现有地基开展两原子联调。优先跑最新整机场景，再用独立 QEC 样例检查纠错工具链。两条命令都在仓库根目录和同一个虚拟环境中执行。每次选新的输出目录。

```sh
python -m neutral_atom validate --config configs/aod_bench.json --out runs/handoff-bell
python -m neutral_atom validate --config configs/validation.json --out runs/handoff-qec
python -m pytest -q
```

- **整机参考**用 [aod_bench.json](../configs/aod_bench.json)。依次查看 [装置总装](../results/aod-bench/vacuum_bench.png)、[Bell 运行报告](../results/aod-bench/Bell运行报告.md)和[参数与文件依赖](parameter-flow.md)。此场景带源区装载、AOD 和热搬运、全局 CZ，以及现象学读出。检查 L2 装载、L3 实际门位、L4 热门结果和 L5 逐次记录是否齐全。
- **纠错联调**用 [validation.json](../configs/validation.json)。检查 report.json 的 X、Z 基结果与 validation/zero_noise.json。门噪声使用演示输入。物理整机场景另生成无泄漏条件的 Pauli-twirl 映射和 d=3 对照，标为 `conditional_pauli_twirl_validated`；泄漏、未知耗散和全过程 QEC 仍未映射。
- **单模块替换**复制场景配置，在副本里改一项输入路径。路径相对于入口配置所在目录。仿真后保留 inputs 与变更前后的运行目录，提交参数单位、预期变化和输出对照。读取 [输入契约](../code/neutral_atom/foundation.json)，先做下面表中对应的一项检查。

|负责人|最新场景中的接入点|接入后首先核验|
|---|---|---|
|A 制备|source.json 调源束与捕获，preparation 输入定义初始站点和原子身份|L2/source_loading.json 的装载概率进入 L5；溯源与冷却标定待补。|
|B 量子门|global_rydberg.json 调现有物理门；独立 Bell 样例通过 gate.bell_channel 接保迹 Kraus 通道|最新场景修改失谐或相位后，看 L4/rydberg_gate.json 和 L4/thermal_gate.json。物理场景输出 error_budget.json、9×4 泄漏分辨 gate_channel.json 及逐热样本通道；独立 Bell 样例仍验证外部 4×4 保迹 Kraus 替换。无泄漏条件的 Pauli-twirl 已接入 Stim；完整损失感知映射仍需联合扩展。|
|C 光路与控制|aod_bench_geometry.json、vacuum_control.json|移动绑定镜座后，L1/ray_paths.json 反射点和下游光强一起变化；检查控制事件编号、时长和操作数。|
|D 重排与算法|rf_transport.json、arrival 输入与 move 时序|L3 的实际门位和样本编号传入 L4/L5。任意重排算法、逐次占据和 Grover 仍需扩展固定两原子流程。|
|E 集成与读出|bell.json 调读出；单独用 validation.json 演练 QEC|检查全部尝试的终点计数守恒、丢失独立记录、历史快照可重放。整机场景的装载和搬运由上游模型提供。|

交接边界。现有 JSON Schema 对**输入**做机器校验，已保存的输出与 [参数传递表](parameter-flow.md)可用来联调。层与层的计算仍有部分通过同一 Python 执行器内存传值，未达到 PLAN_v2 所列的完全文件化插件式接入。正式冻结接口前，需要约定输出 Schema 的版本和字段兼容规则，并完成一次由队友在另一台电脑复跑和提交输入的验收。


## 从干净环境开始

从仓库根目录运行。开发与验收使用 Python 3.11。Windows 激活命令为 .venv\Scripts\activate；macOS 或 Linux 使用下列命令。

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-build-isolation --no-deps -e .
python -m neutral_atom validate --config configs/validation.json --out runs/my-first-run
python -m pytest -q
python -m neutral_atom plot --run runs/my-first-run
```

validate 会额外把门和空闲噪声置零，检查两基逻辑错误数均为零。demo 只运行配置场景。每次计算选一个新目录。plot 读取报告和已落盘数据，按场景重画已有类型的结果图。不同平台、Stim 版本或指令集可能改变固定种子的抽样序列，跨机复核应同时看区间与模型。

## 七项地基交付

|项目|在哪里看|怎么验|
|---|---|---|
|1 配置|configs/baseline.json 索引机器、物理、精度、线程、输出和层输入|修改 shots 只改变抽样数；首版单进程|
|2 运行目录|inputs、L1 至 L5、control_table.json、run.json、report.json|用 inputs/bundle.json 作新运行的配置，可回放相同输入|
|3 数据契约|code/neutral_atom/foundation.json 的具名定义；examples/foundation 的完整实例|加载时检查字段、SI 单位约定、原子引用、距离和门时长|
|4 控制表|control.json|成功样例依次装载、搬运、CZ、读出；事件编号唯一，起始时间和持续时间均以秒计。失败只留下前两项|
|5 误差映射|gate.json → L4/mapping.json → L5/*.stim|按事件追溯映射，报告列出排除项以及验证状态|
|6 样例与测试|examples/foundation、tests/test_foundation.py|覆盖替换门、回放、零噪声、错误输入与失败分支|
|7 展示与对标|results/foundation、docs/benchmark.md|仅用报告重建图，与视频逐项对照|

## 原始 QEC 演示场景的替换方法

在 configs 下复制 baseline.json，修改对应文件路径，路径相对该配置文件。随后执行下列命令，其中 team.json 是副本。

```sh
python -m neutral_atom demo --config configs/team.json --out runs/team-01
```

|谁|先读什么|交付什么与第一项检查|
|---|---|---|
|A 制备|machine、field|替换 preparation，交出有唯一 atom_id 的已占据原子坐标。当前只列占据站点；阵列空位与温度分布由后续契约扩展。|
|C 系统|control、machine、arrival|替换控制表的时序、对象和事件编号；更新 B 的 event_ref。全系统使用实验室直角坐标，长度 m。L1 首版接收现象学来源说明。|
|D 重排|preparation、control|替换 arrival；实际位置 m、速度 m/s、残余相位 rad。把 arrival 路径改为 ../examples/foundation/arrival_failed.json 可演练失败。读 report.reason 确认原因。|
|B 物理门|arrival、control、gate|以实际门位间距和脉冲计算两原子模型，提交有事件来源的 gate。基序 00,01,10,11，首位为 q0，列向量左乘；门操作数依 atom_ids 顺序。先替换一个已验证可表示的两比特通道，加入新通道时与 E 扩展映射和测试。|
|E 集成，D 复核|L4/mapping.json、L5、report.json|确认映射适用性、漏项、每组分母、同时长和区间。给每次复核保留独立目录和结论。|

## 主图究竟算了什么

默认 d=3，三轮，每轮假定 20 μs；两组记忆实验均经历 60 μs。每个 CX 后以给定概率注入均匀双比特 Pauli 故障。这里将一条 CZ 样例推广到所有纠缠门，假设局域 H 理想、门同质且故障独立。线路文件逐条记录实际注入位置。控制表描述一对原子的示例操作，表面码整轮时长由配置另行给定，尚待 C 推导完整综合征周期。

物理 Rydberg 场景改用热系综的 16 个 Pauli 投影，除以平均存活率得到**无泄漏条件**概率，再按目标比特 H 共轭转换到 CX 后的 `PAULI_CHANNEL_2`。映射删除相干和非 Pauli 信息，假定各门同质独立；每门泄漏及未知耗散列入 excluded。PyMatching 的探测器错误模型使用 `approximate_disjoint_errors=True`，这是译码模型的额外近似。条件映射通过不等于完整物理通道或全过程收益通过。

每轮的数据比特空闲噪声按独立各向同性通道注入。对 X 或 Z 测量，时长 t 的翻转概率取 (1−exp(−2λt))/2；等时裸原子用同一公式直接作二项抽样。表面码侧比较译码预测与抽样逻辑翻转。每组报告错误数、样本数与 Wilson 95% 边际区间。区间只描述抽样波动。

重排成功后进入条件记忆实验；装载、运动和读出目前使用接口样例。读出状态、原子丢失和全过程成功率分别留空。已知但未支持的通道、未知损失和不可靠估计留在 excluded。任何单一平均门保真度都不足以决定这里的物理通道。物理整机主图必须保留“Conditional Pauli twirl; no leakage”标签，相关误差、泄漏感知 QEC 和非 Pauli 信息仍需更完整模型。

## 后续联调

各组可以立即并行开工。先复跑基线，再替换自己负责的一项输入或模型，保留改动前后的运行结果。已有产物可直接用于下游联调，仍在开发的环节先沿用基线样例。优先验证物理门误差到 QEC 的映射、重排失败与读出损失的记账，以及另一台电脑上的复现。
