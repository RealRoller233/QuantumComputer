# 光学讨论班：量子计算机搭建协作项目

[AtomLab 图形工作台](ui/README.md) · 安装依赖后，在仓库根目录运行 `python ui/lab.py --open`，可编辑实验参数、回放三维装置、对比报告并进行单参数扫描。

> 本仓库用于 **光学讨论班（5人协作）** 的量子计算机原理梳理、光路/系统方案设计与数值仿真协作。
>
> **协作三条铁律**：
> 1. **严禁直接向 `main` 分支推送修改**，`main` 仅保留稳定定稿。
> 2. **每人使用独立分支**（命名：`feature/你的名字-量子主题`），开工前先同步 `main`。
> 3. **所有改动通过 Pull Request (PR) 合并**，且至少经 **1 位同学 Approve** 后再由审核人合并。

---

[整机装配说明](docs/整机装配说明.md) · [Blender 工程](results/ce-assembly/vacuum_bench.blend)

[C × E 虚拟实验台与像素读出](docs/experiment.md) · [统一调参文件](configs/knobs/experiment.json)

[C 组双原子光学台与 Blender 回放](docs/c-bench.md) · [拉曼寻址基线](docs/c-optics.md)

## 📂 仓库结构与成员分工

```text
.
├── README.md                              # 项目说明与 Git 协作指南（本文件）
├── docs/                                  # 理论笔记与方案文档
│   ├── 01-qubit-basics.md                 # 01 量子比特基础（含光学编码）
│   ├── 02-quantum-gates.md                # 02 量子门与光学实现
│   ├── 03-quantum-circuit.md              # 03 量子线路与系统搭建
│   ├── 04-quantum-algorithms.md           # 04 经典量子算法
│   ├── 05-quantum-error-correction.md     # 05 量子纠错与噪声分析
│   └── images/                            # 配图（按章节建子目录，避免重名）
├── code/                                  # Python / Qiskit / QuTiP 仿真代码
└── slides/                                # 讨论班汇报材料（注意控制体积）
```

| 编号 | 负责主题 | 对应文件 | 负责人 | 分支名示例 | 状态 |
| :-: | :--- | :--- | :-: | :--- | :-: |
| 01 | 量子比特基础 | `docs/01-qubit-basics.md` | `[同学A]` | `feature/a-qubit-basics` | 🟡 进行中 |
| 02 | 量子门与光学实现 | `docs/02-quantum-gates.md` | `[同学B]` | `feature/b-quantum-gates` | ⚪ 待开始 |
| 03 | 量子线路与系统搭建 | `docs/03-quantum-circuit.md` | `[同学C]` | `feature/c-quantum-circuit` | ⚪ 待开始 |
| 04 | 量子算法 | `docs/04-quantum-algorithms.md` | `[同学D]` | `feature/d-quantum-algorithms` | ⚪ 待开始 |
| 05 | 量子纠错 | `docs/05-quantum-error-correction.md` | `[同学E]` | `feature/e-quantum-ec` | ⚪ 待开始 |

> 状态图例：⚪ 待开始 ｜ 🟡 进行中 ｜ 🔵 PR审核中 ｜ 🟢 已合并

---

## 💻 一、 环境安装与首次配置（仅需做一次）

### 1. 安装 Git 并打开终端
* **Windows**：
  1. 前往 [git-scm.com](https://git-scm.com/download/win) 下载并安装，全程保持默认即可（确保勾选 **Git Credential Manager**；若装了 VS Code，建议将其选为默认编辑器）。
  2. 在文件夹内右键选择 **Open Git Bash here**（或在 VS Code 底部打开终端）。建议用 **Git Bash**，命令与 macOS 完全一致。
* **macOS**：
  1. 按 `Command + 空格`，输入 **Terminal（终端）** 并回车打开。
  2. 输入 `git --version`。若未安装，系统会自动弹窗提示安装 **Xcode 命令行开发者工具**，点击安装即可（或使用 `brew install git`）。

### 2. 配置身份与跨系统换行符
打开终端执行（引号内替换为你自己的信息）：

```bash
git config --global user.name "你的GitHub用户名"
git config --global user.email "你的GitHub绑定邮箱"
```

为避免 Windows（CRLF）与 macOS（LF）换行符冲突，请按各自系统执行对应命令：
* **Windows 执行**：`git config --global core.autocrlf true`
* **macOS 执行**：`git config --global core.autocrlf input`

### 3. 推送认证说明
GitHub 已不支持在终端直接输入账号密码进行 HTTPS 推送：
* **Windows**：首次 `git push` 会自动弹出浏览器窗口，点击授权登录即可。
* **macOS / 通用**：推荐直接在 **VS Code** 左下角登录 GitHub 后使用内置终端推送；或在终端使用 GitHub CLI 运行一次 `gh auth login` 浏览器授权（也可在 GitHub 网页生成 Personal Access Token 代替密码粘贴）。

---

## 🧭 二、 Git 核心原理与基础命令详解

Git 操作本质上是文件在四个区域之间的流转：

```text
[本地文件夹(工作区)] --git add--> [暂存区] --git commit--> [本地仓库] --git push--> [GitHub远程仓库]
                                                               ▲
                                                               └------- git pull -------┘
```

### 1. `git clone` —— 下载仓库到本地（仅首次）
先进入你想存放项目的目录（如桌面 `cd Desktop`），再克隆仓库并进入文件夹：

```bash
git clone https://github.com/仓库创建者用户名/仓库名.git
cd 仓库名
```

### 2. `git status` & `git diff` —— 查看状态与改动
随时查看当前分支、哪些文件被修改过：

```bash
git status            # 红色=未暂存(未add)，绿色=已暂存(待commit)
git diff              # 查看尚未 add 的具体逐行增删内容
```

### 3. `git branch` & `git checkout` —— 分支查看、新建与切换
**不要在 `main` 上直接修改**，用分支隔离每个人的工作：

```bash
git branch                               # 查看本地所有分支（带 * 号为当前所在分支）
git checkout -b feature/你的名字-量子主题   # 新建一条分支并立刻切换过去（仅新建时加 -b）
git checkout main                        # 切换到已存在的 main 分支
git checkout feature/你的名字-量子主题      # 切回你自己的分支
git checkout -- 文件名                    # 撤销某个尚未 add 的本地误改，恢复原样
```
*(提示：新版 Git 也可用 `git switch 分支名` 切换、`git switch -c 新分支名` 新建并切换，效果与 `checkout` 相同。)*

### 4. `git add` & `git commit` —— 暂存与本地存档
修改完文件后，分两步保存到本地版本库：

```bash
# 第一步：加入暂存区
git add docs/01-qubit-basics.md          # 只添加指定文件（推荐，不易误传）
git add .                                # 添加所有新增和修改的文件

# 第二步：提交存档（务必带 -m 写清楚改了什么）
git commit -m "补充光量子比特的偏振编码推导"
```
* **误操作退回暂存**：`git restore --staged 文件名`（不会删文件）。
* **忘写 `-m` 卡在黑框（Vim）怎么办**：按键盘左上角 `Esc`，输入 `:q!` 后回车退出，再重新执行带 `-m` 的命令。
* **查看历史提交**：`git log --oneline -5`。

### 5. `git pull` & `git merge` —— 拉取云端更新并同步到自己分支
每次开工前，先把队友刚合并到 `main` 的最新内容同步到自己的分支，减少冲突：

```bash
git checkout main                        # 1. 切到 main
git pull origin main                     # 2. 拉取 GitHub 上最新的 main
git checkout feature/你的名字-量子主题      # 3. 切回自己的分支
git merge main                           # 4. 把 main 的更新合并进来
```

### 6. `git push` —— 推送本地存档到 GitHub
把本地已经 `commit` 的内容上传到 GitHub 对应分支：

```bash
# 新分支第一次推送（建立远程关联，-u 是 --set-upstream 的简写）
git push -u origin feature/你的名字-量子主题

# 以后在这条分支上再次推送，直接运行：
git push
```

---

## 🔄 三、 日常协作标准流程（含 PR 与冲突处理）

### 1. 完整单次提交流水线
```bash
# 1. 开工先同步 main
git checkout main
git pull origin main
git checkout feature/你的名字-量子主题
git merge main

# 2. 修改自己负责的文件并保存

# 3. 检查、暂存、提交、推送
git status
git add .
git commit -m "简明说明本次修改内容"
git push
```

### 2. 发起 Pull Request (PR)
1. 推送成功后打开 GitHub 仓库页面，点击黄色提示条 **Compare & pull request**。
2. 确认合并方向：**左边是 `main`，右边是你的分支**。
3. 填写清晰的标题与修改说明（改了哪个文件、做了什么更新），点击 **Create pull request**。
4. 在群里通知队友审阅；审阅人在 **Files changed** 检查无误后点击 **Approve** 并 **Merge pull request**。**不要自己合并自己的 PR。**

### 3. 遇到合并冲突怎么办
若 `git merge main` 或 PR 页面提示冲突，文件中会出现：

```text
<<<<<<< HEAD
你的内容
=======
队友的内容
>>>>>>> main
```

**处理方式**：推荐用 **VS Code** 打开冲突文件，直接点击上方高亮按钮（保留当前 / 保留传入 / 保留两者）或手动删掉 `<<<<<<<`、`=======`、`>>>>>>>` 标记并保留正确内容，保存后执行：

```bash
git add 冲突文件名
git commit -m "解决合并冲突"
git push
```

---

## 🖥️ 四、 Windows 与 macOS 终端操作差异速查

| 操作 | Windows (Git Bash) | macOS (Terminal) |
| :--- | :--- | :--- |
| **复制终端文字** | 选中后按 `Ctrl + Insert` 或右键 Copy（**勿按 Ctrl+C**） | `Command + C` |
| **粘贴到终端** | `Shift + Insert` 或右键 Paste | `Command + V` |
| **强制中止命令** | `Ctrl + C` | `Control + C` |
| **清屏** | `clear` 或 `Ctrl + L` | `clear` 或 `Command + K` |
| **隐藏垃圾文件** | 避免提交 `Thumbs.db` | 避免提交 `.DS_Store` |

---

## ✍️ 五、 光学/量子项目写作与代码规范

1. **数学公式**：直接使用 GitHub 支持的 LaTeX 语法（行内 `$|\psi\rangle$`，行间 `$$ ... $$` 且前后各留一空行）。提 PR 后顺手在预览中检查公式渲染。
2. **图片管理**：光路图、布洛赫球、线路图请按章节放入 `docs/images/<章节>/` 目录，采用英文/数字命名（如 `02-mzi-setup.png`），避免重名覆盖。
3. **代码与 Notebook**：仿真脚本统一放 `code/` 目录；**切勿多人同时修改同一个 `.ipynb` 文件**（JSON 极易冲突），每人维护各自命名的 Notebook。
4. **文件体积**：请勿将超过 10MB 的原始实验数据、视频或未压缩超大 PPT 直接提交进仓库。
5. **谨慎操作**：改别人负责的文件前先在群里沟通；不确定的命令先问，**不要随意执行 `git reset --hard`**。

---

## 🧪 六、 首次上手测试（跑通一遍即可）

正式写作前，请先花 3 分钟跑通一次流程：
1. `git clone` 仓库并完成身份与换行符配置。
2. 建测试分支：`git checkout -b feature/你的名字-test`。
3. 在 `docs/` 下新建 `你的名字-test.md`，写一行“量子计算机项目测试”。
4. 执行 `git add .` → `git commit -m "测试分支流程"` → `git push -u origin feature/你的名字-test`。
5. 在 GitHub 提交 PR，找一位同学 Approve 后合并。

---

## ⚡ 常用命令速查表

```bash
git status                               # 查看当前分支与文件改动状态
git branch                               # 查看本地分支
git checkout -b feature/名字-主题         # 新建并切换到新分支
git checkout 分支名                       # 切换到已有分支
git pull origin main                     # 拉取远程 main 最新内容
git merge main                           # 将 main 合并到当前分支
git add .                                # 暂存所有改动
git commit -m "修改说明"                  # 本地提交存档
git push -u origin 分支名                 # 首次推送分支（之后直接 git push）
git log --oneline -5                     # 查看最近 5 条提交记录
```

## 中性原子仿真地基

从[地基交接与验收](docs/foundation.md)开始。这里有最新 AOD 整机基线、独立 d=3 QEC 联调、A–E 的接入路径和各模块第一项检查。[B/E 条件 QEC 验收](results/week1/l4_gates/acceptance.json)已验证无泄漏条件下的 Pauli-twirl 映射；泄漏、未知耗散、全过程收益和 E 人工签核仍未完成。

要查看一次从装载到读出的完整两原子程序，请打开[整机样例与模块替换指南](docs/bell-handoff.md)和[已生成的 Bell 运行报告](results/bell-foundation/Bell运行报告.md)。

[装置几何与物理场交接](docs/apparatus-fields.md)给出了激光反射、光镊强度和 MOT 线圈场的复跑命令，以及 A–D 各自的接入入口。

[文献与参数来源台账](docs/references.md)登记了两篇 Bluvstein 论文（Nature 2024、Nature 2026）、所用软件版本，以及尚未复核的演示假设数值。原文按 DOI 获取，不放进仓库。

[论文参考装置和两原子门计算](docs/paper-apparatus.md)将 420/1013 nm 门区光强接入两原子有效 Hamiltonian，并给出该运行的光路图、场分布和 Bell 读数。

[仿真审查与搬运–门模型](docs/simulation-audit.md)记录了现有假设、老师视频中的可借鉴做法，以及移动光镊轨迹如何影响门区状态。

[工程装置场景](docs/engineering-apparatus.md)增加器件三维包络、全局里德伯驱动下的有限寻址，以及有限温度搬运样本。

[光学桌场景与自洽性检查](docs/table-audit.md)记录 AOD 分工、全局 CZ 对照、台面高度和热样本到门的计算。

[光学桌冷原子源与科学腔](docs/vacuum-apparatus.md)提供可编辑的 Blender 场景、源区到科学腔的模型及源通量到 Bell 装载的运行记录。

[总装与仿真参数联动](docs/full-bench.md)给出当前完整光学桌场景、科学腔特写和改动镜架或搬运时序后的下游对照。

[参数传递图与 AOD 联动](docs/parameter-flow.md)列出每个上游参数所影响的运行文件，以及 RF 指令到焦点、阱深、到达状态和 Bell 的验证结果。
