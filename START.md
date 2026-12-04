下面这段可以直接保存为仓库根目录的 `START.md`。内容按“五个同学第一次上手”来写，命令用占位符，谁看谁替换自己的信息。主题是量子计算机，所以示例文件也用这个方向。

```markdown
# START.md —— 量子计算机项目 Git 协作快速上手

> 给五位同学：第一次在这个仓库发东西，按下面顺序做一遍即可。
> 原则：**不在 main 上直接改；每人用自己的分支；发 Pull Request 合并。**

---

## 0. 先确认你有权限

仓库创建者已把你加为 Collaborator。请检查：

1. 登录 GitHub，打开仓库页面。
2. 能看到 **Settings** 或至少能点 **Fork** 旁边的 **Watch/Star**，并且能创建分支，说明有写权限。
3. 如果看不到仓库或不能推送，找创建者确认邀请是否已接受。

---

## 1. 只做一次：克隆仓库 + 配置身份

打开终端（Windows 用 Git Bash / PowerShell，Mac/Linux 用 Terminal），执行：

```bash
git clone https://github.com/仓库创建者用户名/仓库名.git
cd 仓库名
```

配置你的 Git 身份（把引号里的内容换成你自己的）：

```bash
git config user.name "你的GitHub用户名"
git config user.email "你的GitHub绑定邮箱"
```

检查是否配置成功：

```bash
git config --list
```

---

## 2. 只做一次：创建你自己的分支

**不要五个人都在 main 上改。** 每人建一条分支，分支名用“内容/名字”：

```bash
git checkout -b feature/你的名字-量子主题
```

例如：

```bash
git checkout -b feature/zhangsan-qubit-intro
git checkout -b feature/lisi-quantum-gate
```

之后你的所有修改都在这条分支上提交。

---

## 3. 日常流程：每次发东西都按这个来

### 3.1 先同步 main 最新内容

```bash
git checkout main
git pull origin main
git checkout 你的分支名
git merge main
```

### 3.2 改文件 / 加文件

在仓库里新建或修改你的部分。建议每人先只动自己负责的文件，避免冲突。

量子计算机主题可以这样分工建文件（示例）：

```text
docs/
  01-qubit-basics.md
  02-quantum-gates.md
  03-quantum-circuit.md
  04-quantum-algorithms.md
  05-quantum-error-correction.md
```

### 3.3 查看改了什么

```bash
git status
git diff
```

### 3.4 提交并推送

```bash
git add .
git commit -m "添加量子比特基础介绍"
git push origin 你的分支名
```

第一次推送时，终端可能提示设置上游分支，按提示执行即可，通常是：

```bash
git push --set-upstream origin 你的分支名
```

---

## 4. 发 Pull Request（PR）

推送成功后：

1. 打开仓库 GitHub 页面。
2. 会看到黄色提示条 **Compare & pull request**，点它。
3. 确认左边是 `main`，右边是你的分支。
4. 标题写清楚，例如：`添加量子门基础笔记`。
5. 描述里写：改了什么、对应哪个文件、需要谁看。
6. 点 **Create pull request**。

**不要自己合并自己的 PR。** 至少找一位同学在 **Files changed** 里看过，点 **Approve**，再由审核人点 **Merge pull request**。

---

## 5. 遇到冲突怎么办

如果 GitHub 提示冲突，或 `git merge main` 时出现：

```text
<<<<<<< HEAD
你的内容
=======
别人的内容
>>>>>>> main
```

处理步骤：

1. 打开冲突文件，手动删掉 `<<<<<<<`、`=======`、`>>>>>>>` 这些标记。
2. 保留正确的内容（可以和对方商量）。
3. 保存后执行：

```bash
git add 冲突文件
git commit -m "解决冲突"
git push origin 你的分支名
```

---

## 6. 五个人协作的硬规则

1. **main 是稳定版**，不直接往 main 推。
2. **每人一条分支**，分支名带自己名字或任务。
3. **每天开始前先 `git pull origin main`**。
4. **一次 commit 只做一件事**，说明写清楚。
5. **PR 至少一人审核**再合并。
6. 改别人负责的文件前，先在群里说一声。
7. 不确定的命令先问，不要乱试 `git reset --hard`。

---

## 7. 第一次上手只做这三件事

今天不用写正式内容，先跑通流程：

1. `git clone` 仓库，配置 `user.name` 和 `user.email`。
2. 建自己的分支：`git checkout -b feature/你的名字-test`。
3. 在 `docs/` 下新建一个 `你的名字-test.md`，写一行“量子计算机项目测试”，然后：

```bash
git add .
git commit -m "测试分支流程"
git push origin feature/你的名字-test
```

4. 去 GitHub 开一个 PR，找一位同学 Approve 后合并。

跑通这一遍，后面正式写量子计算机内容就不会卡在 Git 上。

---

## 8. 常用命令速查

```bash
git status                 # 看当前状态
git branch                 # 看本地分支
git checkout 分支名        # 切换分支
git checkout -b 新分支名   # 新建并切换
git pull origin main       # 拉取 main 最新
git add .                  # 暂存所有修改
git commit -m "说明"       # 提交
git push origin 分支名     # 推送分支
git log --oneline -5       # 看最近5条提交
```

---

有问题先在群里问，不要直接改 main。
```

保存时注意文件名用 `START.md`（你消息里写的是 start.md，GitHub 上大写更醒目，不影响使用）。如果你们仓库已经有 README，可以在 README 里加一行：`新手先看 [START.md](START.md)`。
