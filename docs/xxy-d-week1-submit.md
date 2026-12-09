# xxy-d-week1 上传与提交说明

这是 D 首周的重排与 JSON 交接提交包，不包含独立理想 Bell 模块。仓库中的各个路径已按根目录组织。

## GitHub 网页上传

1. 进入团队仓库，在分支选择器中以 `lzx-foundation` 为基础新建 `feature/xxy-d-week1`（若团队指定了其他集成基线，沿用该基线）。
2. 在新分支的**仓库根目录**选择 **Add file → Upload files**。
3. 打开本地 `xxy-d-week1` 文件夹，拖入**里面的内容**：`code`、`configs`、`docs`、`examples`、`results`、`tests`、`requirements-rearrangement.txt` 和 `.gitattributes`。
4. 检查页面中待提交路径应为 `code/neutral_atom/...`，不能带 `xxy-d-week1/` 前缀。ZIP 仅用于传输、备份，直接上传 ZIP 不会把代码展开进仓库。
5. `.gitattributes` 是以点开头的文件，确保没有漏掉。若目标分支已有该文件，应把本包规则合并进去，保留原规则。
6. 确认没有误选 `runs`、缓存、视频或公共执行器文件，然后提交到自己的分支，创建 PR 供 E 联调。

本包不包含也不覆盖 E 的 `runner.py`、`foundation.json`、`requirements-lock.txt` 或 `.gitignore`。默认入口自包含，不需要 A 的 ARC 环境。

## 运行与检查

在上传后仓库根目录，使用现有环境：

```powershell
python code/neutral_atom/layers/l3_rearrangement/a_demo.py
python -m unittest discover -s tests -p "test_*rearrangement*.py" -v
```

本包覆盖 31 项重排检查；先前文档中的本地 39 项总检查还包含单独 Bell 模块的 8 项，本包未包含它。说明中提及 `D-bell.md` 或 Bell 程序时，指的是此前独立工作，不能作为本包已接入物理门的证据。

最新 JSON 契约见 `docs/D-json-interface.md`，成功/失败样例见 `examples/contracts/`，本地验收记录见 `results/week1/d_rearrangement_json/`。旧 CSV 接入验收留在 `results/week1/d_rearrangement/`。输入快照、原子身份、演示标记与警告均已保留。

## 建议提交标题

```text
feat(D): 接入 A 的装载数据，实现四门位重排与 JSON 交接
```

## 可复制的 PR 正文

本次完成 D 的首周几何重排模块：读取上游 JSON，规划串行搬运，并生成新的 `rearrangement.json` 供下游读取。

- 接入 A 固定提交 `a97e2b5` 的数据，保留原子编号、演示标记、验证状态和警告。
- 提供旧 CSV 到自包含 JSON 的转换桥；默认运行只读取 JSON。
- 增加有状态上限的回溯搜索，处理最近距离贪心造成的路径阻挡。
- 输出完整初末占据、搬运列表、Bell 原子对、米制坐标和未知物理项。
- 补充接口说明、成功/失败 JSON 样例、输入快照及验收记录。

验收：7 个原子守恒，四次搬运填满四个门位，总路程 99.497521 μm；原子对 `A0005`、`A0003` 的几何间距为 3.6 μm。重排相关 31 项测试通过，JSON 快照可离线复跑。

边界：当前仅验证几何规划，1.5 μm 避让距离为待复核假设。速度、相位、耗时及损失保持未知；接口为待团队确认的提案，尚未接入 E 的实际执行器，不替代现有 `arrival.json`。本机使用 Python 3.14，E 的 Python 3.11 锁定环境仍待联调复跑。

## 可复制的群消息

我把 D 的首周重排模块提交了：默认读取上游 JSON，每次生成新的 rearrangement.json，下游不用再读 CSV。用 A 的固定装载样例跑通了，7 个原子经过四次搬运填满四个门位，原子编号保持不变；重排相关 31 项测试通过。

目前是几何规划，速度、相位和损失保留为 null。接口说明和成功/失败样例都在 PR 里，暂时标为提案。请 A 一起确认输入占据的 JSON，B/C/E 一起确认输出的米制坐标、原子对顺序、未知字段和多步时序，再用 E 的实际入口做一次联调。
