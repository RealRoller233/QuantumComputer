# D 首周：A 的占据 CSV → 四门位重排

**JSON 接口更新：** 默认入口现已改为自包含 JSON 输入，并在每次运行输出 `rearrangement.json`。最新契约、命令与成功/失败样例见 [D-json-interface.md](D-json-interface.md)。下面保留首次 CSV 兼容导入的说明及历史验收数据，原有运行目录不改写。

本次交付把 A 的初始装载结果接入 D 的几何重排。程序已用 A 的固定提交样例运行，7 个原子经过四次串行直线搬运，填满四个门位。输出仍是几何验证，尚未接 E 的公共执行器或物理门。

## 运行与复现

在项目根目录运行，不需要安装 A 的 ARC 依赖，也不需要联网：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py
python -m unittest discover -s tests -v
```

沿用 NumPy 和 Matplotlib，无新增依赖。当前实测环境为 Python 3.14.7、NumPy 2.5.3、Matplotlib 3.11.2；E 的 Python 3.11 锁定环境尚未在本交付中验证。

每次创建 `runs/<run_id>/l3_rearrangement/`，不会覆盖历史运行。已选定的验收产物在 `results/week1/d_rearrangement/`，包含完整输入快照，可离线复跑：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py --input-dir results/week1/d_rearrangement/inputs
```

自定义输入目录须含 `occupancy_initial.csv`、`machine.json`、`preparation.json` 和 A 的 `report.json`。机器文件即 A 的 `l2_preparation.json` 副本，只改本地文件名。自定义输入应使用独立目录及如实的来源记录；默认快照有哈希保护，不应直接修改后冒充 A 的原始结果。

## 输入与来源

固定输入位于 `examples/team_inputs/a-week1/`，来自：

- 仓库：`RealRoller233/QuantumComputer`，分支 `feature/wwk-a-week1`。
- 提交：`a97e2b5c68e956b3bd6f88767fabedbf2dd90261`。
- 来源路径和归档文本 SHA-256 见该目录的 `manifest.json`；保留 UTF-8 文本、LF 和结尾换行，不冒称 Git blob 的原始字节哈希。
- `.gitattributes` 对输入和选定结果禁用自动换行转换，使字节哈希在 Windows/Unix 检出后保持稳定。

读取 CSV 的全部 16 个储备站点，但仅 `occupied=1` 的七条记录进入原子列表。空位必须没有原子编号；占据原子必须有唯一编号。`demo_input`、A 的验证状态、`passed_with_warnings`、ARC 警告及未知来源保存在报告中。

本入口只接受储备区占据，不允许把 `gate_pair_stub.csv` 拼进来。制备摘要原子数必须与 CSV 一致，所有坐标必须有限且位于同一 xy 平面。本入口不处理跨平面搬运。

门位由 A 的机器配置生成：2×2、间距 3.6 μm、中心 `(0,30)` μm。四个门位为：

| 站点 | 坐标（μm） |
| --- | --- |
| gate:r0c0 | (-1.8, 28.2, 0) |
| gate:r0c1 | (1.8, 28.2, 0) |
| gate:r1c0 | (-1.8, 31.8, 0) |
| gate:r1c1 | (1.8, 31.8, 0) |

这些几何值是候选，不是已验证的门参数；没有 import A 的内部代码。

## 规划方法与失败口径

原有 `plan_rearrangement(scenario)` 保持贪心行为。新增可选参数 `strategy="greedy_then_backtracking"` 和 `max_search_states=10000`；A→D 入口默认启用它们。

先尝试最近距离优先策略。若被阻挡，回到初始占据，按距离、目标顺序、原子编号的固定顺序回溯，缓存已访问的占据状态。保持目标位原子固定，每颗移动原子均走直线，其他原子静止。每个候选路径检查其到所有静止原子的最短距离，默认不小于 1.5 μm。这个避让值只是开发假设，待 C 复核。

纯贪心在本样例填满两个门位后失败。回溯找到四步完整方案，访问 39 个状态，总路程 99.497521 μm；不保证最短总路程。

| 搬运次序 | 原子 | 起点 | 终点 |
| --- | --- | --- | --- |
| 1 | A0005 | reservoir:r3c2 | gate:r0c0 |
| 2 | A0006 | reservoir:r3c3 | gate:r1c0 |
| 3 | A0004 | reservoir:r2c2 | gate:r1c1 |
| 4 | A0003 | reservoir:r2c1 | gate:r0c1 |

搜索是规划，不是执行；候选动作不计入正式搬运输出。新策略在回溯失败时输出原始占据与空搬运列表，不把失败贪心的部分计划当成实际终态。资源不足报 `insufficient_atoms`，初始间距违规报 `initial_separation_violation`，耗尽本策略的直线分配报 `no_clear_straight_plan`，超过状态上限报 `search_limit_reached`。这些失败不证明所有绕行或缓冲策略都不可行。

可用 `--max-search-states 1` 演练搜索上限；用 `--min-separation-um` 显式修改避让假设。正常规划失败也保存报告，命令成功保存不等于重排成功。

## 输出与 E 交接

| 输出 | 含义 |
| --- | --- |
| `inputs/` | 完整上游文件快照与来源 manifest |
| `report.json` | 输入快照、几何结果、搜索信息、上游状态与未知项 |
| `moves.csv` | 有序搬运列表，`move_index` 从 0 开始；图中次序从 1 开始 |
| `occupancy_initial.csv` / `occupancy_final.csv` | 与 A 相同的八列格式；16 个储备位加 4 个门位，共 20 行，包含空位 |
| `rearrangement.png` | 重排前后与四次搬运路径；箭头交叉不等于串行碰撞 |
| `e_handoff_candidate.json` | 三维米制几何候选、完整七原子记录、有序 Bell 原子对及待接入项 |

成功时选 `gate:r0c0` 为 q0、`gate:r0c1` 为 q1，因此当前原子对为 `A0005`、`A0003`，实际距离 3.6 μm。失败不输出可用原子对。其他原子继续保留在完整占据中，不凭空删除。

交接候选显式声明 `e_arrival_schema_compatible=false` 和 `ready_for_physical_gate=false`。速度和残余相位保持 `null`，报告中的搬运耗时与损失率也保持未知。此文件不能直接冒充 E 的 `arrival.json`：E 当前 Schema 要求数值速度和相位，执行器还有单 move 事件限制。后续由 D/C/E 对齐多步时序、事件编号和实际运动模型，再由 B 处理实际门距。不会自动将 E 的 3.4 μm 场景替换成此 3.6 μm 候选。

## 验收与提交

新增 14 项检查，连同已有重排与 Bell 检查共 31 项通过；覆盖贪心反例、回溯完整方案、独立路径回放、守恒、资源不足、无可用直线计划、搜索上限、输入错误、来源哈希、米制换算、元数据保留和输出复读。数值通过仅证明此几何模型的实现，不证明装置搬运或纠错性能。

选定结果中的 `manifest.json` 记录归档产物哈希与本机代码文本哈希（代码按 UTF-8/LF 规范化），用于复核。当前目录不是 Git checkout，未初始化仓库，也未代提交。

建议在团队仓库从 E 地基建立自己的 D 分支，选择性迁入以下文件；不要覆盖公共 `runner.py`、`foundation.json` 或 `requirements-lock.txt`：

- `code/neutral_atom/layers/l3_rearrangement/` 中的源代码，不含 `__pycache__`。其中 `planner.py`、`a_adapter.py` 为核心；两个独立 demo 和只读 plot 保留作验收入口。
- `configs/machine/rearrangement_demo.json`：旧重排回归测试依赖的固定样例。
- `examples/team_inputs/a-week1/`、`results/week1/d_rearrangement/`、`.gitattributes`。
- `tests/test_rearrangement.py`、`tests/test_a_rearrangement.py` 和 D 的重排说明文档。
- JSON 接口新增的 `json_interface.py`、`tests/test_rearrangement_json.py`、`examples/contracts/d_rearrangement_*.json`、新版归档 `results/week1/d_rearrangement_json/` 和 `D-json-interface.md`。
- 先前理想 Bell 的源代码、测试与说明可单独提交；要复现本地全部 31 项检查，需要一并保留之前的 Bell 文件。

不要提交整个 `runs/` 或视频工具包。建议提交标题：`feat(D): connect A occupancy to four-site rearrangement with bounded backtracking`。提交说明应写明四门位几何验收、贪心失败与回溯对照、1.5 μm 避让假设，以及 E 物理接口尚未接通。
