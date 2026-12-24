# QuantumComputer · ⁸⁷Rb 中性原子量子计算机仿真

光学讨论班的五人协作项目。我们用 Python 追踪 ⁸⁷Rb 原子从装载、光镊搬运、里德伯 CZ 门到相机读出的全过程，用 Blender 展示光路和门区时序。Bell 态和两比特 Grover 线路用于检查各阶段的损失，距离为 3 的表面码用于研究门误差对纠错的影响。

[AtomLab 图形工作台](ui/README.md) · [整机装配与回放](docs/整机装配说明.md) · [Blender 工程](results/ce-assembly/vacuum_bench.blend) · [双原子实验台](docs/experiment.md) · [阵列重排与线路结果](docs/D-week2-handoff.md)

[历史课程仿真审计](docs/final-draft-audit.md) · [当前 Shor-21 参数与复现摘要](docs/shor21_final_parameters.md)

## 课程提交摘要

| 项目 | 当前状态 |
|---|---|
| Shor-21 | 本机工作站已完成模型条件下的逐门 QEC 闭环，输入为 `21 = 3 × 7`，`full_physical_nonclifford_simulated=false` |
| 实验硬件 | `physical_validation_pending`，没有真实装载、门、读出和完整 Shor shot 标定记录 |
| 容错资源规划 | 1024 个光镊点位、748 个活跃物理位、680 个最低原子资源，均为模型规划值 |
| 采购价格 | 核心光链历史公开价小计 ¥395,040，其余关键子系统仍需询价 |

直接查看[最终参数与验收表](docs/shor21_final_parameters.md)和[已提交的 Shor-21 模型摘要](results/shor21/model-summary.md)。历史审计文档反映较早的课程基线，不覆盖最新容错资源模型。

### 两条 Shor 结果线

| 结果线 | 规模 | 可以声称的内容 | 不能声称的内容 |
|---|---:|---|---|
| 装置桥接模型 | 6 逻辑位、102 物理位 | 检查现有装置接口、点位容量和混合 Stim/PyMatching 路径 | 完整 13 逻辑位容错 Shor，或真实纠错收益 |
| 资源规划与逐门执行器 | 13 逻辑位、5 工作位、d=3 | 在工作站模型中执行逐门算法门、综合征、解码和逻辑态更新 | 已在实验硬件上标定并跑通，或已完成物理非 Clifford 蒸馏 |

两条结果线都使用 `physical_validation_pending`。1024 点位、748 个活跃物理位和 680 个最低原子资源是容量筛选值，不是实测装置能力。

![双原子虚拟实验台总装，展示铷源、真空传输、科学腔和控制光路](results/ce-assembly/vacuum_bench.png)

## 如何读懂 Bell 仿真结果

在[一次 70S 联合仿真](results/week2/d_handoff/ce/report.json)中，固定初始装载布局 `p04_t0000`，重复 20,000 次。读出前的态保真度和最终读出成功率衡量的是不同环节。

| 指标             |     结果 | 计算范围                                       |
| -------------- | -----: | ------------------------------------------ |
| 读出前的 Bell 态保真度 | 97.86% | 只考察门前存活且未泄漏的原子对，计算量子态与目标态的重合程度             |
| 可读样本的偶宇称比例     | 89.25% | 11,566 次可读结果中，10,323 次读到 `00` 或 `11`       |
| 给定布局的 Bell 成功率 | 51.62% | 同样的 10,323 次成功，除以全部 20,000 次尝试，计入搬运、门和读出损失 |

20,000 次尝试中有 7,252 次在读出阶段丢失原子。若要把装载失败也算进去，请看[多布局批量对照](docs/D-week2-handoff.md#四组批量结果)。以上均为模型结果，物理参数仍待实验标定。

## 快速开始

[项目](pyproject.toml)要求 Python 3.11 及以上。以下命令使用 Python 3.12，与[依赖锁文件](requirements-lock.txt)的生成环境一致。

```bash
git clone https://github.com/RealRoller233/QuantumComputer.git
cd QuantumComputer
```

在仓库根目录创建并激活虚拟环境。

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**macOS / Linux**

```bash
python3.12 -m venv .venv
source .venv/bin/activate
```

激活环境后，安装项目和测试依赖。

```bash
python -m pip install -c requirements-lock.txt -e ".[test]"
```

### 用 AtomLab 交互仿真

在仓库根目录运行以下命令，浏览器会打开[本地工作台](http://127.0.0.1:8766/)。使用期间请保持终端开启。

```bash
python ui/lab.py --open
```

第一次使用时，可以先对比两份 70S 参考报告，无需重新计算。将 201.98 μK 的相机报告「设为对照」，从「实验记录」选择 5 μK 的相机报告，再打开「实验对比」。在相同初始布局下，给定布局的 Bell 成功率从 51.62% 升至 74.54%。5 μK 是额外冷却假设。

工作台支持在模型树或三维装置中选择器件、修改参数、按控制时序回放操作，以及扫描单个参数并导出 CSV。53S 可调整尝试次数，70S 的 Bell 和 Grover 线路各固定为 20,000 次。本地运行保存在 `runs/ui/`。详见 [AtomLab 使用说明](ui/README.md)。

### 模型条件下的逐门 QEC Shor-21

项目提供一个不依赖图形界面的逐门 Shor-21 执行器，用于在模型条件下演示 `21 = 3 × 7` 的 QEC 闭环。它编译 Beauregard 半经典线路中的全部 `H`、`X`、`P`、`Rz` 和 `CZ` 门。每个门后都执行 d=3 表面码 X/Z 综合征循环，使用 PyMatching 解码，再把解码后的逻辑 Pauli frame 更新回 13 量子比特逻辑态矢量。控制位在每个半经典轮次测量、反馈和复位，最后用连分数恢复因子。真实实验硬件尚未完成整链路标定。

```powershell
$env:PYTHONPATH = "$PWD/code"
python scripts/run_fault_tolerant_shor21.py `
  --out runs/ft_shor21_formal `
  --shots 8 `
  --seed 20261224 `
  --p-2q 0.001 `
  --p-1q 0.0002 `
  --idle-p 0.0002 `
  --p-ro 0.001 `
  --non-clifford-logical-error 0.0
```

结果写入 `runs/ft_shor21_formal/report.json`。报告会记录逐门 QEC 周期、解码残差、门故障、泄漏、因子恢复率和 Wilson 置信区间。完整说明见[逐门容错 Shor-21 执行说明](docs/ft_shor21_per_gate_execution.md)。

该入口的 `MODEL_CONDITIONAL_FULL_ALGORITHM_QEC_LOOP` 表示所有编译算法门都经过本地 QEC 执行循环。逻辑算法态矢量按精确门计算，物理综合征由 Stim/PyMatching 噪声模型产生，因此 `validation` 仍为 `physical_validation_pending`。d=3 模型的 13 个逻辑 patch 至少需要 221 个物理量子位，还不包括路由、备用装载和魔态蒸馏资源，当前 100 原子装置不能直接承载这条完整编码线路。逻辑 `P/Rz` 门的非 Clifford 资源仍使用参数化残差故障模型，`--non-clifford-logical-error` 可注入每个此类门的残差错误，默认值 0 仅代表理想化基线，报告中的 `full_physical_nonclifford_simulated` 保持为 `false`。

完整的装置资源、1024 点阵列规划、路由和抽象蒸馏资源模型见[Shor-21 装置搭建说明书](docs/ft_shor21_apparatus_build_manual.md)。资源审计命令为 `python scripts/audit_ft_shor21_resources.py --out runs/ft_shor21_resources`。
最终参数表、8-shot 模型结果、时间和实验验收门槛见[Shor-21 最终参数与验收表](docs/shor21_final_parameters.md)。

### 用命令行运行 53S 双原子实验台

以下命令会模拟装载过程，并生成可供逐帧查看的相机数据。

```bash
python -m neutral_atom validate --config configs/experiment.json --out runs/lab-01
python scripts/camera_viewer.py runs/lab-01
```

打开 `runs/lab-01/Bell运行报告.md` 查看各阶段的损失统计，再用浏览器打开 `runs/lab-01/camera.html`。相机页面只显示可读帧，帧数通常少于尝试次数。可以在页面上调整亮暗阈值，观察两位读数如何变化。

使用命令行时，要改变曝光时间或激光功率，可修改[实验参数](configs/knobs/experiment.json)后重新运行。**每次运行都要为 `--out` 指定新目录。**

### 追踪一次运行

在 `runs/lab-01/` 下，先看 `report.json` 的汇总和 `L5/attempts.csv` 的逐次记录。沿着 `control_table.json` 的事件顺序，可以继续检查各层输出。

| 阶段       | 检查内容             | 代表文件                                              |
| -------- | ---------------- | ------------------------------------------------- |
| L1 光路与控制 | 各束光的功率和开关时序      | `L1/power_budget.json`、`L1/optical_schedule.json` |
| L2 制备与装载 | 原子进入科学腔后的装载概率    | `L2/source_loading.json`                          |
| L3 光镊搬运  | 热运动对到达位置和存活的影响   | `L3/transport.json`                               |
| L4 量子门   | CZ 热平均结果和误差来源    | `L4/thermal_gate.json`、`L4/error_budget.json`     |
| L5 线路与读出 | Bell 态、相机判决和原始像素 | `L5/bell.json`、`L5/camera.json`、`L5/camera.npz`   |

即使后来改过参数，也可以用保存的输入快照复跑原场景。

```bash
python -m neutral_atom validate --config runs/lab-01/inputs/bundle.json --out runs/lab-replay
```

## 选择仿真场景

要复跑开头的 **70S 固定布局示例**，使用下面的命令。打开 `runs/array-01/report.json`，对照 `bell.fidelity`、`bell.conditional_success.rate` 和 `bell.given_layout_success.rate` 三项。

```bash
python -m neutral_atom validate --config configs/week2/d_70s_ce.json --out runs/array-01
```

| 想验证什么                 | `validate --config` 的输入                                                             | 说明                                                             |
| --------------------- | ----------------------------------------------------------------------------------- | -------------------------------------------------------------- |
| 双原子光路和像素读出            | [configs/experiment.json](configs/experiment.json)                                  | 上面的入门示例，使用 53S 门模型，可调拉曼寻址和相机参数                                 |
| 阵列重排后运行 Bell 和 Grover | [configs/week2/d_70s_ce.json](configs/week2/d_70s_ce.json)                          | 使用给定占据、逐样本 70S CZ、拉曼 H 门和像素读出                                  |
| 比较输运初温的影响             | [制备温度](configs/week2/d_70s_thermal.json) · [5 μK 对照](configs/week2/d_70s_cold.json) | 两组均用独立读出模型，5 μK 是额外冷却假设                                        |
| 单独检查纠错工具链             | [configs/validation.json](configs/validation.json)                                  | 用演示噪声运行 Stim 抽样和 PyMatching 译码，检查 `validation/zero_noise.json` |

物理 CZ 接入表面码时，只在无泄漏条件下对门通道做 Pauli 扭转近似（Pauli twirling）。当前纠错对照未覆盖全过程原子损失、相机误判和全部耗散，尚不能据此判断整机纠错收益。详见[噪声映射记录](results/week2/d_handoff/ce/L4/mapping.json)。

## 模块与协作

| 分工               | 文档与结果                                                                                                                         |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------- |
| A · 原子制备、装载与相互作用 | [制备与装载统计](docs/l2-preparation-week2.md) · [温度、占据和 70S 能谱](docs/a-week2-thermal-handoff.md)                                    |
| B · 里德伯门与误差分析    | [门参数复核](docs/gate-parameter-review.md) · [53S 基线](results/week2/l4_53s_reference/) · [70S 热样本](results/week2/l4_70s_thermal/) |
| C · 光路、寻址与时序     | [拉曼寻址](docs/c-optics.md) · [光学台与回放](docs/c-bench.md) · [参数传递](docs/parameter-flow.md)                                         |
| D · 重排、搬运与算法     | [重排接口](docs/D-json-interface.md) · [Bell 与 Grover 联调](docs/D-week2-handoff.md)                                                |
| E · 系统集成、读出与纠错   | [仿真框架与纠错验收](docs/foundation.md) · [像素读出](docs/experiment.md) · [Bell 损失记录](results/week2/bell_loss_aware/)                    |

- [核心代码](code/neutral_atom/)和[输入契约](code/neutral_atom/foundation.json)定义计算流程与数据格式。[场景配置](configs/)引用[示例输入](examples/)和机器参数。
- [辅助脚本](scripts/)用于参数扫描与数据检查，[Blender 脚本](design/)用于装配和回放。[项目计划](PLAN_v2.md)和[文献台账](docs/references.md)记录设计目标与参数来源。
- 在个人分支 `feature/名字-主题` 上开发，开工前同步 `main`。代码改动用 `python -m pytest -q tests ui` 运行[测试](tests/)，在 PR 中注明复跑命令和结果。仓库中的历史 `runs/_*` 快照会干扰递归收集，因此不使用无参数的全仓库 `pytest` 作为验收入口。至少一位同学批准后由审核人合并，请勿直接推送到 `main`。
- 完整运行保留在本地 `runs/`，精选报告和图表放入 [results/](results/)。超过 10 MB 的原始数据、视频或未压缩演示文稿请使用共享存储。

[GNU GPL v3](LICENSE)
