#!/usr/bin/env bash
#
# 一次完成：同步远端 → 预检 → 按层次分组提交 → 推送 → 打印 PR 链接
#
#   bash scripts/push_pr.sh            # 正常执行
#   DRY=1 bash scripts/push_pr.sh      # 只演练，不提交不推送
#   BASE=main REMOTE=origin bash scripts/push_pr.sh
#
# 约定：只在功能分支上跑，不直接在 main 上提交；rebase 冲突时停下并给出恢复命令。

set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

BASE="${BASE:-main}"
REMOTE="${REMOTE:-origin}"
DRY="${DRY:-0}"
BRANCH="$(git symbolic-ref --short HEAD)"

say() { printf '\n\033[1m== %s\033[0m\n' "$*"; }
die() { printf '\033[31m错误：%s\033[0m\n' "$*" >&2; exit 1; }

[ "$BRANCH" = "$BASE" ] && die "当前在 $BASE 上，请先切到功能分支（git switch -c feat/xxx）"

say "1/5 同步远端"
git fetch "$REMOTE" --prune
behind="$(git rev-list --count "HEAD..$REMOTE/$BASE")"
echo "  分支 ${BRANCH}，落后 ${REMOTE}/${BASE} ${behind} 个提交"
if [ "$behind" -gt 0 ]; then
    if ! git pull --rebase "$REMOTE" "$BASE"; then
        die "rebase 有冲突。解决冲突后 git add <文件> && git rebase --continue，再重跑本脚本"
    fi
    echo "  rebase 完成"
fi

# 提交前兜底：不把环境目录、系统垃圾和原文 PDF 带进版本库
check_staged() {
    local bad big f
    bad="$(git diff --cached --name-only | grep -E '(^|/)(\.venv|runs)/|(^|/)\.DS_Store$|\.pdf$' || true)"
    [ -n "$bad" ] && { printf '拒绝提交无关文件：\n%s\n' "$bad"; return 1; }
    big=""
    while IFS= read -r f; do
        [ -f "$f" ] || continue
        [ "$(wc -c <"$f")" -gt 50000000 ] && big="$big$f"$'\n'
    done < <(git diff --cached --name-only)
    [ -n "$big" ] && { printf '以下文件超过 50 MB，GitHub 会拒收：\n%s' "$big"; return 1; }
    return 0
}

commit_group() {
    local title="$1" body="$2"
    shift 2
    local paths=("$@")
    git add -A -- "${paths[@]}" 2>/dev/null || true
    if git diff --cached --quiet; then
        echo "  跳过（无改动）：${paths[*]}"
        return
    fi
    check_staged
    if [ "$DRY" = 1 ]; then
        printf '  [演练] %s —— %s 个文件\n' "$title" "$(git diff --cached --name-only | wc -l | tr -d ' ')"
        git reset -q
        return
    fi
    git commit -q -m "$title" -m "$body"
    echo "  ✓ $(git log -1 --format='%h %s')"
}

say "2/5 代码与测试"
commit_group \
    "Add layered neutral-atom pipeline: fields, transport, Rydberg gate, QEC" \
    "L1 近轴高斯光束、镜面求交、圆线圈 Biot-Savart。
L3 AOD 频率映射、五次多项式轨迹、5 uK 一维热样本。
L4 两原子九能级精确传播、双全局脉冲 CZ、热平均。
L2 冷原子源装载取代伯努利桩。
31 项测试覆盖极限、收敛与链路传递。" \
    code tests

say "3/5 配置与样例"
commit_group \
    "Add machine, geometry and physics configs for seven scenarios" \
    "11 个场景入口、18 份机器描述、4 组调参快照，以及各层契约样例。" \
    configs examples

say "4/5 文档、工具链与渲染脚本"
commit_group \
    "Add scenario docs, parameter-flow map, reference ledger and bench renderer" \
    "场景文档、参数传递图、文献与假设台账；.gitignore 排除环境目录、
运行目录、系统垃圾与原文 PDF；Blender 读运行产物出图。" \
    docs README.md .gitignore pyproject.toml requirements-lock.txt design scripts

say "5/5 运行产物"
commit_group \
    "Add archived runs for apparatus, transport, table, vacuum and full bench" \
    "十个运行目录的报告、逐次试验记录、图表与 stim 线路。" \
    results

say "推送"
if [ "$DRY" = 1 ]; then
    echo "  [演练] git push $REMOTE $BRANCH"
    exit 0
fi
if git rev-parse --abbrev-ref --symbolic-full-name '@{u}' >/dev/null 2>&1; then
    git push "$REMOTE" "$BRANCH"
else
    git push -u "$REMOTE" "$BRANCH"
fi

slug="$(git remote get-url "$REMOTE" | sed -E 's#^git@([^:]+):#https://\1/#; s#\.git$##')"
printf '\n开 PR：%s/compare/%s...%s?expand=1\n' "$slug" "$BASE" "$BRANCH"