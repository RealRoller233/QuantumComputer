# D 模块 JSON 交接说明（v1 提案）

状态：`proposed_pending_team_review`。本地 JSON 文件联调已通过；尚未与 A/B/C/E 共同确认字段，也没有声称已接入 E 的执行器。不要替换 E 现有的 `arrival.json` 或 `foundation.json`。

## 交接链路

```text
上游 l3_input.json → D 重排计算 → 新的 rearrangement.json → 下游只读 JSON
```

默认运行已只读取 JSON：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py
```

默认输入是 `examples/contracts/d_rearrangement_input_v1.json`。指定上游新文件：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py --input-json path/to/l3_input.json
```

每次产生新的运行目录，交接文件为 `runs/<run_id>/l3_rearrangement/rearrangement.json`。这个文件已经包含下游读取所需的初末占据、搬运计划、几何原子对和未知项，不需要再读取 CSV 或 import 重排求解器。`report.json` 是诊断报告；CSV 和 PNG 是便于人工查看的附加产物。旧 `e_handoff_candidate.json` 暂时保留作为兼容产物，新接入请看 `rearrangement.json`。

## 上游输入契约

版本：`neutral_atom/d-rearrangement-input-v1`。这是 D 的候选输入格式，不冒称 A 已经修改并发布了新接口。

| 字段 | 类型 / 单位 | 含义 |
| --- | --- | --- |
| `schema_version` | 固定字符串 | 上述输入版本；未知版本拒绝加载 |
| `interface_status` | 固定字符串 | `proposed_pending_team_review` |
| `coordinate_frame` / `coordinate_unit` | `lab_xyz` / `um` | 占据与机器分区的实验室坐标约定；输入沿用 A 的微米字段 |
| `occupancy` | 数组 | 全部储备站点，包括空位；不是只有已占据原子的列表 |
| `occupancy[].site_id` / `zone` | 字符串 | 唯一站点编号 / `reservoir` |
| `occupancy[].x_um,y_um,z_um` | 有限数值 / μm | 站点坐标；当前仅接受同一 xy 平面 |
| `occupancy[].occupied` / `demo_input` | 整数 0 或 1 | 是否占据 / 是否为演示数据；JSON 布尔值不混作整数 |
| `occupancy[].atom_id` | 字符串 | 占据时非空且唯一，空位为 `""` |
| `machine` | 对象 | 保留 A 的机器 JSON；门区来自 `zones` 中的唯一 2×2 `gate` 分区，字段 `spacing_um`、`origin_um` |
| `preparation` | 对象 | A 的制备摘要；原子数应与占据一致，保留验证状态与未知来源 |
| `upstream_report` | 对象 | A 的状态与警告，不删除 `passed_with_warnings` 和 ARC 警告 |
| `provenance` | 对象 | 来源提交和文件哈希等溯源信息；其中路径只描述来源，不作为运行依赖 |

`coordinate_unit` 仅约定几何坐标；机器/制备摘要内的其他物理量仍以带单位的原字段名为准，不因外层单位自动换算。

目前 A 的固定提交只在 CSV 中提供逐站点占据，原 `preparation.json` 本身没有这份完整占据。因此提供显式转换桥，保持原始快照不变：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py --input-dir examples/team_inputs/a-week1 --export-input-json runs/a-to-d-input.json
```

该命令只导出 JSON，不计算重排，不覆盖已有文件。也保留 `--input-dir` 的旧目录导入方式；它会额外生成可复跑的 `inputs/l3_input.json`。默认 JSON 路径不会回退读取 CSV。之后 A 可以在自己的模块末尾直接生成双方确认的 JSON；不能把 D 转换生成的文件说成 A 已完成的交付。

## 下游输出契约

版本：`neutral_atom/rearrangement-v1`。输出几何一律三维米制，和 E 的 SI 约定对齐。

| 字段 | 类型 / 单位 | 含义 |
| --- | --- | --- |
| `schema_version` / `interface_status` | 字符串 | 输出版本 / 待团队确认状态 |
| `coordinate_frame` / `coordinate_unit` | `lab_xyz` / `m` | 实验室坐标，长度单位米 |
| `run_id` / `source_input` | 字符串 / 对象 | 此次运行身份与实际读取输入 JSON 的 SHA-256、嵌入的上游来源 |
| `geometry_success` / `failure_reason` | 布尔 / 字符串或 null | 仅几何规划结果；成功时原因 null |
| `success_scope` | `geometry_only` | 不等于物理搬运成功 |
| `occupancy_initial` / `occupancy_final` | 数组 | 全部 20 个站点，包含空位；字段为 `site_id,zone,xyz_m,occupied,atom_id,demo_input` |
| `atoms` | 数组 | 完整最终七原子记录，含 `atom_id,site_id,xyz_m,velocity_m_s,residual_phase_rad` |
| `moves` | 数组 | 按 `move_index` 从 0 开始排列的串行几何搬运计划 |
| `moves[].atom_id,from_site,to_site` | 字符串 | 保留原子身份、起终站点 |
| `moves[].start_xyz_m,end_xyz_m,distance_m` | 三维数值数组 / m | 起终坐标与路径长度 |
| `moves[].event_ref,duration_s` | null / null | 公共控制事件编号与秒制耗时，尚未由 C/E 定义，不填写假值 |
| `selected_pair` | 对象或 null | 成功时为 Bell 原子对；失败为 null |
| `selected_pair.atom_ids` / `atoms` | 有序数组 | 第一项 q0，第二项 q1，对应 `gate:r0c0`、`gate:r0c1` |
| `selected_pair.basis_order` | `["00","01","10","11"]` | 两比特基序 |
| `selected_pair.distance_m` | 数值 / m | 从所选几何坐标计算的实际间距，不取旧场景的固定门距 |
| `metrics` | 对象 | 初末原子数、目标填充数和总路程 `total_distance_m`；耗时 `transport_duration_s`、损失率 `loss_probability` 为 null |
| `validation` | `physical_validation_pending` | 几何检查通过不会升级物理验证状态 |
| `demo_input,upstream_validation,upstream_status,warnings` | 原始含义保留 | 演示标记、上游验证状态及警告 |
| `missing_sources` / `upstream_missing_sources` | 数组 | D 的未知物理项 / A 的未知来源 |
| `ready_for_physical_gate` / `e_arrival_schema_compatible` | false / false | 不是 E 当前要求完整数值到达状态的正式 arrival |

未知速度 `velocity_m_s` 和残余相位 `residual_phase_rad` 为 null，不能用 `[0,0,0]` 或 0 冒充计算结果。失败时不输出部分搬运计划或可用原子对，保留完整初始占据。失败枚举沿用重排说明：资源不足、初始间距违规、直线策略耗尽或搜索上限。

## 样例与本地联调

- 输入样例：`examples/contracts/d_rearrangement_input_v1.json`。
- 成功样例：`examples/contracts/d_rearrangement_success_v1.json`。
- 失败样例：`examples/contracts/d_rearrangement_failed_v1.json`。
- 新版完整运行：`results/week1/d_rearrangement_json/`，旧 CSV 接入运行保持原样。

下游只读验证命令：

```powershell
python code/neutral_atom/layers/l3_rearrangement/json_interface.py examples/contracts/d_rearrangement_success_v1.json
python code/neutral_atom/layers/l3_rearrangement/json_interface.py examples/contracts/d_rearrangement_failed_v1.json
python -m unittest discover -s tests -v
```

`load_input_json(path)` 校验输入版本、字段类型、单位和占据语义；`read_output_json(path)` 只读取输出 JSON，检查单位、原子守恒、搬运列表回放、原子对以及未知字段，不调用求解器。本次检查实现使用 Python 标准库，没有引入新的依赖，也不冒称已使用 E 的 JSON Schema 做校验。

新增 8 项 JSON 接口检查，全部 39 项检查通过，包含独立单文件输入、只读下游、快照复跑、失败分支及错误单位/版本/原子对拒绝。此为本地契约联调，不是与 E 实际程序的跨模块验收。

## 提交前发给 A/B/C/E 确认

建议一起确认：A 是否采用此自包含输入或在现有 preparation 中加入占据；下游是否接受几何结果与物理到达状态分开；控制事件编号与多步时序由谁生成；未知速度/相位的 null 语义；选中原子对顺序和实际门距。确认后再记录契约定稿与兼容策略，更新样例并用 E 的实际入口联调。本次没有自行改动 E 的字段，也没有代发群消息。

可发给群里的说明：

> D 现在默认读取自包含 JSON，每次输出新的 rearrangement.json，含初末占据、多步搬运、Bell 原子对、米制坐标及未知项。输入沿用 A 的微米字段，输出统一为米，未知速度和相位为 null。接口说明和成功/失败样例已备好，目前标记为提案；请 A/B/C/E 一起确认字段及几何/物理状态边界，再接公共执行器联调。

## B / L4 几何适配：第二周任务 3

2026-12-16 新增 `code/neutral_atom/layers/l3_rearrangement/b_adapter.py`。适配器直接复用本文件的 `read_output_json`，先完成原子守恒、搬运回放、原子对顺序、坐标和实际距离校验，再导出 `neutral_atom/l3-l4-geometry-v1`；不复制另一套几何规则，也不修改 D 的原始输出。

```bash
PYTHONPATH=code python -m neutral_atom.layers.l3_rearrangement.b_adapter examples/contracts/d_rearrangement_success_v1.json --out runs/b-w2-l3-l4-geometry/success.json
PYTHONPATH=code python -m neutral_atom.layers.l3_rearrangement.b_adapter examples/contracts/d_rearrangement_failed_v1.json --out runs/b-w2-l3-l4-geometry/failure.json
```

正式交接位于 `results/week2/l3_l4_geometry/`：

- `success.json`：保留来源运行和输入 SHA-256，输出 q0/q1 为 `A0005/A0003`，门位为 `gate:r0c0/gate:r0c1`，基序为 `00,01,10,11`，实际门距为 **3.6 μm**。该距离与 `results/week2/l4_70s_candidate/fit.json` 的标称候选距离一致，但这里只完成几何与模型输入的匹配检查。
- `failure.json`：保留 `search_limit_reached`，`gate=null`，不提供部分搬运计划或可用原子对。
- 两份交接均保持 `ready_for_physical_gate=false`、`foundation_arrival_compatible=false` 和 `physical_validation_pending`。成功样例仍缺 `arrival.velocity_m_s`、`arrival.residual_phase_rad`、`gate.event_ref` 与 `gate.duration_s`，不得把这些字段填零后运行物理门。

`tests/test_l3_l4_geometry.py` 覆盖成功序列化、失败分支、非法原子对顺序、错误距离、伪造零速度拒绝，以及与 70S 标称门距的一致性。加入本任务后完整回归为 **116 项测试及 25 个子测试通过**。完整的 C/D/E 物理到达、控制事件和执行器契约仍需联合确认，本任务不冒称该联调已经完成。
