# QuantumComputer · ⁸⁷Rb 中性原子量子计算机仿真

[参数优化与百原子阵列](docs/atomlab-performance.md) · 工作台默认显示低温 70S 优化参考。可切换到「优化结果」应用复验配置，或进入「百原子阵列」重算重排与 GHZ 线路。

光学讨论班的五人协作项目。我们用 Python 追踪 ⁸⁷Rb 原子从装载、光镊搬运、里德伯 CZ 门到相机读出的全过程，用 Blender 展示光路和门区时序。Bell 态和两比特 Grover 线路用于检查各阶段的损失，[码距为 3、5、7 的表面码存储实验](docs/atomlab-qec.md)用于研究门噪声、读出误差和泄漏对纠错效果的影响。

[AtomLab 图形工作台](ui/README.md) · [整机装配与回放](docs/整机装配说明.md) · [Blender 工程](results/ce-assembly/vacuum_bench.blend) · [双原子实验台](docs/experiment.md) · [阵列重排与线路结果](docs/D-week2-handoff.md)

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
- 在个人分支 `feature/名字-主题` 上开发，开工前同步 `main`。代码改动用 `python -m pytest -q` 运行[测试](tests/)，在 PR 中注明复跑命令和结果。至少一位同学批准后由审核人合并，请勿直接推送到 `main`。
- 完整运行保留在本地 `runs/`，精选报告和图表放入 [results/](results/)。超过 10 MB 的原始数据、视频或未压缩演示文稿请使用共享存储。

[GNU GPL v3](LICENSE)
