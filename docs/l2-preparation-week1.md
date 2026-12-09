# A / L2 原子制备：第一周运行与对接说明

> 对应 `PLAN_v2.md` 第 2、3、5 节。代码位于规定的 `code/neutral_atom/layers/l2_preparation/`。
> 本次只完成第一周最小层；第二周的大规模统计、装载率扫描与完整链路接入没有提前冒充完成。
> 当前数值验收状态为 **`passed_with_warnings`**：ARC 基组变化均小于预设 10%，局部拟合复核已完成；原始全程拟合已弃用，物理验证仍为 `physical_validation_pending`。
> ARC 专项交接与数值表见 `docs/arc-convergence-handoff.md`。

## 1. 第一周目标与完成状态

| PLAN 目标 | 本次交付 | 状态与证据 |
|---|---|---|
| 原子参数与能级表 | D1/D2、超精细分裂、饱和光强、多普勒与反冲量 | 完成；`levels_crosscheck.csv` 最大相对偏差 5.18×10⁻⁴ |
| 冷却/装载可运行 | MOT 数值/解析对照、现象学温度模型、Bernoulli 装载 | 完成；MOT 归一化最大偏差 1.796×10⁻¹¹ |
| 制备接口与初始占据 stub | 储备区 4×4 初始占据；门区相邻两原子样例 | 完成；两者均标 `demo_input=1` |
| 光镊势与数量级检查 | 功率、频率、运动尺度、散射与差分频移 | 完成双线模型量级预算；多能级极化率未做 |
| A+B 联合复核里德堡参数 | 五组收敛扫描、局部拟合、直接失谐和完整原始留痕 | **数值复核完成；待 B 做 Hamiltonian 与物理门复核** |
| 运行目录与验证留痕 | 四套配置、种子、版本、commit/dirty、报告、原始 CSV、图 | 完成 A 层最小实现；待接入 E 的统一执行器 |
| 每周至少一张可复现图 | 四张基础图、两张 ARC 拟合图、两张收敛/局部区间图 | 完成八张，均已实际打开检查 |

## 2. 文件结构

```text
QuantumComputer/
├── configs/
│   ├── machine/l2_preparation.json          # 原子、分区、光镊、里德堡机器描述
│   └── knobs/
│       ├── l2_preparation_models.json       # 物理模型与现象学输入
│       ├── l2_preparation_precision.json    # 求解容差与扫描网格
│       └── l2_preparation_runtime.json      # 线程、运行目录、导出与绘图
├── code/neutral_atom/layers/l2_preparation/
│   ├── levels.py / cooling.py / loading.py
│   ├── tweezer.py / rydberg.py
│   ├── common.py                            # A 层运行留痕，待 E 地基替换/复用
│   ├── week1.py                             # 第一周执行入口
│   ├── arc_c6.py                            # 原始 ARC 重算与拟合留痕
│   └── arc_convergence.py                   # 基组收敛、局部拟合与评估导出
├── tests/test_l2_preparation_week1.py       # 34 项解析、极限、接口、ARC 收敛与几何测试
├── docs/
│   ├── 01-qubit-basics.md                   # 物理说明与来源
│   ├── parameters.csv                       # 含负责人和状态的参数台账
│   ├── arc-convergence-handoff.md            # ARC 收敛、局部拟合与下游交接
│   └── l2-preparation-week1.md              # 本文件
├── runs/<run_id>/l2_preparation/            # 每次完整运行，git 默认忽略
└── results/week1/l2_preparation/            # 从通过运行原样复制的选定验收产物
```

`PLAN.md` 与 `PLAN_v2.md` 均未修改。没有建立另一套平行模块目录，也没有迁入第二周统计脚本。

## 3. 安装与复现

在仓库根目录执行。Windows 本机使用 `py -3`，避免 Microsoft Store 的 `python` 占位壳。

```bash
py -3 -m pip install -r requirements-lock.txt

# Git Bash；每次默认建立新的时间戳 run_id
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.week1

# 测试
PYTHONPATH=code py -3 -m pytest tests/test_l2_preparation_week1.py -q
```

PowerShell 可先执行 `$env:PYTHONPATH="code"`，再运行同一组 `py -3 -m ...` 命令。Linux/macOS 使用 `python3` 并设置 `PYTHONPATH=code`。

本次验收运行：

```text
run_id: week1-a-preparation-pr
34 passed
L2 week1 PASSED_WITH_WARNINGS
MOT error = 1.796e-11
tweezer power = 1.6324 mW
local-C6 gate V/Omega = 87.07
ARC direct gate V/Omega = 74.48
ARC direct 6um V/Omega = 4.06
```

ARC 重算为可选长任务，本次两角度实际共耗时 **710.94 s（11.85 min）**：

```bash
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.arc_c6
```

重算会更新 ARC 记录；若数值改变，必须同步 `configs/machine/l2_preparation.json`，否则第一周入口会主动报“机器配置与 ARC 收敛评估/原始记录不一致”，防止拿旧配置配新证据。新记录中 `elapsed_s` 明确定义为两角度总耗时，`per_angle_elapsed_s` 分别记录 39.28 s 与 667.78 s，不再混用单次耗时与总耗时。

五组 θ=90° 收敛扫描本次实际耗时 **3624.37 s（60.41 min）**，运行命令为：

```bash
PYTHONPATH=code py -3 -m neutral_atom.layers.l2_preparation.arc_convergence
```

该入口固定 11 个距离点，依次改变本征矢数量、nRange、lRange 和能量截断，并自动导出局部拟合、收敛图和 `arc_assessment.json`。只重画已有运行时可用 `--finalize-from runs/<run_id>/l2_preparation`，不重复对角化。

## 4. 运行目录与选定结果

一次运行包含：

| 文件 | 内容 |
|---|---|
| `run.json` | 开始时间、平台、CPU、Python/依赖版本、四套配置路径、种子、commit/dirty |
| `config_used.json` | 机器、模型、精度、运行/输出四套实际配置 |
| `preparation.json` | L2 契约产物、评价时长与末态、关键结果、适用范围、`missing_sources` 与验证状态 |
| `report.json` | 十一项运行检查、关键结果、限制与显式警告 |
| `levels_crosscheck.csv` | 原子常数逐项对账 |
| `mot_loading.csv` / `temperature_relaxation.csv` | 冷却原始曲线 |
| `occupancy_initial.csv` | 储备区初始占据接口样例 |
| `gate_pair_stub.csv` | 门区两原子接口样例，坐标直接来自门区 `Zone.sites()` |
| `blockade_vs_spacing.csv` | 锚定与 ARC 两条阻塞曲线 |
| `arc_theta*_r.csv` / `arc_theta*_energyLevels.csv` / `arc_theta*_highlight.csv` | ARC 原始距离、输出能级和原初配对态权重 |
| `arc_fit_theta*.csv` / `.json` | 逐点独立拟合、残差、权重回溯及完整拟合配置 |
| `arc_fit_theta*.png` | 从上述落盘 CSV/JSON 重画的能级、权重与残差图 |
| `arc_convergence.json` / `.csv` | 五组基组配置、局部拟合和直接失谐对照 |
| `arc_assessment.json` | 最终局部候选、收敛状态、直接门位结果与交接警告 |
| `arc_basis_convergence.png` / `arc_local_fit_ranges.png` | 对数收敛图与局部拟合区间敏感性图 |
| `tweezer_power.csv` | 阱深—功率曲线 |
| `parameters.csv` | 本次生成的参数台账 |
| 八张 PNG | 只读取运行目录数据绘制，不重算物理 |

`results/week1/l2_preparation/manifest.json` 记录来源运行和每个导出文件的 SHA-256。完整运行保留在 `runs/`，只有验收通过才复制到 `results/`。本次 `git_dirty=true` 如实反映工作尚未提交；正式里程碑应在可定位的干净提交上复跑。

## 5. 占据 CSV 契约

两个 CSV 使用同一字段：

| 字段 | 单位/取值 | 含义 |
|---|---|---|
| `site_id` | 字符串 | 例如 `reservoir:r0c1`、`gate:r0c0` |
| `zone` | `reservoir` / `gate` | 所属分区 |
| `x_um`, `y_um`, `z_um` | μm | 世界坐标；阵列在 xy 平面，z 为法向 |
| `occupied` | 0 / 1 | 是否占据 |
| `atom_id` | 字符串 | 占据原子唯一编号；空位点为空字符串 |
| `demo_input` | 0 / 1 | 1 为接口演示样例，不得混入最终性能统计 |

第一周 `occupancy_initial.csv` 在储备区 16 个位点中得到 7 个原子，目标门区需要 4 个，因此这一单次样例通过资源检查。`occupancy_stats` 默认只统计目标区以外的源区原子，并输出 `source_zones` 与 `n_available_atoms`；也可显式传入 `source_zones`。多分区输入不会把目标区已有原子重复算作可搬运资源。它不是重排成功率，也不是 1000 次统计结果。

`gate_pair_stub.csv` 是供 B 联调的独立样例，两原子坐标为 (-1.8, 28.2, 0) 与 (1.8, 28.2, 0) μm，实际距离 3.6 μm。**不要把它与初始占据文件拼接，也不要把它当作 L3 的重排输出。**

## 6. 给 B / C / D / E 的对接事项

### B：量子门

- 当前局部 ARC 候选为 $C_6/h=854.8081418313144$ GHz·μm⁶，拟合区间 6–8 μm；完整配置见 `arc_assessment.json`。
- `preparation.json` 同时给出 `omega_rabi_Hz` 和 `omega_rabi_rad_s`，禁止混用。
- 局部 C₆ 换算字段与 ARC 直接失谐分开保存：3.6 μm 时分别为 87.0717 和 **74.4808**。门位判断优先使用实际坐标处的直接失谐；不要把 6–8 μm 拟合随意外推到短程强混合区。
- 五组基组/本征矢变化均小于 10%，最大变化 0.0172%；但局部拟合区间敏感性约 7.22%，统计残差小不代表系统误差为零。
- 最终门计算必须消费 L3 的实际到达坐标，不得长期把门 stub 当作物理门输入。
- A 侧数值复核已完成；B 仍需核查简并跟踪、Hamiltonian、失谐和脉冲，V/Ω 不等于门保真度。

### C：系统设计

- 储备区与门区几何由 A 在 `configs/machine/l2_preparation.json` 中维护，并通过 `Zone.sites()` 生成落盘坐标。C 只读配置与运行目录中的坐标 CSV，**不 import A 的内部实现**，也不在画面端另写一套坐标。
- 当前候选为储备区 4×4 / 6 μm、门区 2×2 / 3.6 μm、门区原点 (0,30) μm。

### D：重排

- 只从 `occupancy_initial.csv` 的储备区读取初始原子；门区由 L3 填充。
- 每次试验先检查可用原子数是否至少为 4，资源不足不得强行进入算法。
- 重排后保持 `atom_id` 不变，只更新位点与坐标；第一周代码已测试多分区编号唯一。

### E：误差与集成

- 读取 `preparation.json` 和 `report.json`，保留 `validation=physical_validation_pending`、`status=passed_with_warnings` 及 `warnings`，不得在展示时省略 ARC 拟合警告。
- 第一周两个占据文件均为 `demo_input=1`，不得进入最终性能统计。
- `missing_sources` 中的未知项不能填零。A 层 `common.py` 是地基未就绪前的最小留痕实现，后续由 E 决定统一 runner/io 的接入方式。

## 7. 已证与未证

**已证（本机实际运行）：**

- 34 项 pytest 全部通过；发布运行十一项检查全部通过，状态为 `passed_with_warnings`。
- MOT 数值解与解析解一致，归一化最大偏差 1.796×10⁻¹¹，低于 10⁻³ 阈值；摘要直接给出 8 s 末态原子数和 30 ms 末态温度 201.983 μK。
- p=0 / p=1 分别得到 0 / 16 个原子；固定种子可复现；20 个跨分区原子编号唯一；多分区资源检查不会重复计入目标区。
- ARC 五组基组/本征矢对照全部小于 10%，最大相对变化 0.0172%；局部 6–8 μm 候选和三个实际距离的直接失谐已分别落盘。
- ARC 原始能级、权重、独立拟合、残差和总/分角度耗时均已保存；独立拟合与收敛分析器均通过合成好例/坏例标定。
- 八张发布图已实际打开检查；局部 C₆ 曲线不再向拟合区间外无标记外推，直接失谐单独标点。

**未证 / 留待后续：**

- 未做第二周 1000 次装载统计、95% 区间和 $p_{\rm load}=0.3$–0.8 扫描。
- ARC 数值稳定性已在当前扫描范围内通过，但尚未与实验或更高精度多体方法比对；局部 C₆ 是有效拟合参数，短程门位以直接失谐为主，不能由 V/Ω 推断门保真度。
- 未做多能级光镊极化率与魔术波长判断。
- 未与实验测量比对，也未声称实现高保真捕获或容错量子计算。
- 尚未由 B、E 或另一台电脑独立复核；本报告只证明 A 侧本机运行。
