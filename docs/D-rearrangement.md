# D：二维重排原型

这份程序让 D 在公共地基完成前独立开发：读取固定的站点和占据样例，生成串行搬运计划，检查直线路径避让，保存结果并出图。输入输出为临时契约，之后与 E 的 schema、C 的坐标和控制表对齐。

现已增加 A 的占据 CSV 接入与四门位回溯规划，见 [D-a-rearrangement.md](D-a-rearrangement.md)。下面保留原始贪心样例的使用方式，旧入口不变。

## 运行

在仓库根目录 `D:\QuantumComputer` 执行：

```powershell
python code/neutral_atom/layers/l3_rearrangement/demo.py
```

如果环境缺少依赖，再执行 `python -m pip install -r requirements-rearrangement.txt`。

本机已验证环境：Python 3.14.7、NumPy 2.5.3、Matplotlib 3.11.2；依赖文件暂不锁版本，待 E 统一项目环境。

默认运行四组固定样例：成功、原子不足、直线路径被阻挡、已经填满。也可以单独运行：

```powershell
python code/neutral_atom/layers/l3_rearrangement/demo.py --case success
python code/neutral_atom/layers/l3_rearrangement/demo.py --case insufficient_atoms
python code/neutral_atom/layers/l3_rearrangement/demo.py --case blocked
```

每次新建一个 `runs/<UTC时间>_d_demo_<唯一后缀>/l3_rearrangement/<样例名>/`，不会覆盖历史结果。

| 文件 | 内容 |
| --- | --- |
| `report.json` | 完整输入快照、实际结果、假设、失败原因、被拒绝的路径、未知物理项 |
| `occupancy_initial.csv` | 初始原子编号、站点与坐标 |
| `occupancy_final.csv` | 最终原子编号、站点与坐标 |
| `moves.csv` | 按顺序执行的搬运列表，坐标与距离均以微米表示 |
| `rearrangement.png` | 前后对照图；左图箭头数字为搬运顺序 |

预期原子不足和路径阻挡是正常的仿真失败结果，命令仍会成功保存这些结果；命令完成不等于所有样例均重排成功。

## 从哪里读代码

1. `configs/machine/rearrangement_demo.json`：手写开发样例。4×4 站点、6 微米间距、中心 2×2 目标；这是重排几何，不是门区设计。1.5 微米避让距离仅为开发假设，待 C 复核。
2. `code/neutral_atom/layers/l3_rearrangement/planner.py`：核心函数 `plan_rearrangement(scenario)`，接收字典并返回字典，不读写文件。
3. `demo.py`：加载样例、调用规划、写入运行目录。E 提供执行器后可直接调用核心函数，不必保留此独立入口。
4. `plot.py`：只读已保存的 JSON 出图，不重新求解。

可以先修改成功样例中某个原子的 `site_id`，或删掉几颗原子，再运行观察路径与失败原因如何变化。站点编号必须已存在，每颗原子的编号和占据站点都不能重复。

## 策略与边界

- 保留已经在目标位置的原子，不将它们作为搬运资源。
- 枚举可用原子到空目标的配对，按距离从短到长尝试；距离相同时按目标列表顺序、原子编号确定顺序。
- 将路径视为直线段，检查它与每颗静止原子的最短距离，要求大于等于 `min_separation_um`。被挡住就尝试其他配对，执行一次后根据更新后的占据重新规划。
- 此规则处理的是原子之间的几何避让，不含器件障碍、光束可达范围、缓冲区和绕行搜索。直线路径都不可用时报告 `no_clear_straight_path`，不声称问题在所有策略下都无解。
- 贪心选择不保证最短总路程或最高成功率。后续策略比较应复用同一批初始占据样例。
- 路径交叉需按串行状态检查，不能仅因二维图中箭头相交就判定碰撞。

`success` 仅表示在此几何策略下成功，`success_scope` 固定为 `geometry_only`，`ready_for_physical_gate` 为 `false`。本原型没有计算时间、速度、残余相位、加热和损失，这些物理项保持 `null` / `missing_sources`；原子数不变是程序的几何守恒条件，不是运输存活率的测量。所有输入标记为 `development_fixture`，不能混入最终物理性能统计。

`failure_reason` 可能为 `insufficient_atoms`、`initial_separation_violation` 或 `no_clear_straight_path`。规划中途失败时保留已经执行的动作和实际几何终态，不回滚或伪造填满。

## 验证

```powershell
python -m unittest discover -s tests -v
```

验证成功、资源不足、空阵列、恰好够用、已经排好、路径被挡、邻近原子避让、输入错误和初始间距违规；成功例还逐步回放路径，检查占据唯一、原子守恒和输出一致性。

## 接下来和队友对齐

| 队友 | 待对齐事项 |
| --- | --- |
| A | 用真实装载结果替换手写 `atoms`，保留原子与站点编号 |
| C | 统一站点坐标、实际障碍与避让规则；将搬运计划编译进公共控制表，统一生成时序和事件编号 |
| E | 确认输入输出 schema、失败分支、未知字段、运行目录；把此函数纳入公共执行器 |
| B | 门区位置与实际原子距离；到达速度与残余相位需要后续物理模型，不能把本几何样例直接当门输入 |

理想 Bell 验证现已独立实现，见 [D-bell.md](D-bell.md)。它尚未与重排串联；随机装载统计、Grover 和物理搬运模型待后续接入。
