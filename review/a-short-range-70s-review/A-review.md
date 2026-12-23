# A 侧 70S 短距离数据复核

复核对象为远端分支 `review/b-short-range-70s-handoff` 的提交 `f68993a`，其基线为 `origin/main` 的 `f86c488`。随附 CSV 保留为来源可追踪的评审数据。项目增加了只由独立候选配置启用的读取路径，默认配置、DEC-03 和原正式结果未改。

## A 侧复核结果

- 候选正支表有 43 个节点，覆盖 2.04–2.50 μm。按半径升序检查，`V/h` 全程严格递减。
- `results/week2/d_handoff/arc_missing.csv` 的 14 个距离全部在候选范围内。该覆盖检查只核对半径范围，不表示这些抽样已进入正式批次结果。
- 候选表在 2.50 μm 的 `V/h=1826.187404435661 MHz` 与当前 `70S_direct.csv` 对应值一致，接缝相对误差为 0。
- 数值关系 `V_over_hbar_rad_s = 2π × 10^6 × V_over_h_MHz` 与候选表相符。数据口径为能量除以 h 的带符号频移，不能把 MHz 数值直接当成角频率。
- 上游说明给出的 ARC 参数与项目首周配对态设置一致，包括 Rb-87 `70S1/2,mJ=+1/2`、`theta=90°`、`Bz=0`、`n_range=3`、`l_range=3`、`energy_delta=25 GHz` 和仅偶极-偶极项。

## 收敛与适用范围

在缺失样本所在的 2.0639–2.2351 μm 对照节点中，收敛文件给出的相对偏移范围如下。

| 变体 | 对基线正支的相对偏移 |
|---|---:|
| 能量窗口 25→35 GHz | +0.08% 至 +0.21% |
| `n_range` 3→4 | −0.54% 至 +7.80% |
| `l_range` 3→4 | +0.51% 至 +1.65% |
| `interactionsUpTo` 1→2 | −12.63% 至 −5.21% |

因此候选曲线可以作为 A/B 后续联调的显式标量替代输入，但不足以单独批准为物理验证后的势能模型。主要缺口是多极项造成的短距偏移，以及上游说明中未随分支交付的本征向量/基底投影和偶极矩阵元原始数据。当前评审能复核已提交 CSV 与说明中的口径，不能独立重建 ARC 多通道哈密顿量。

## 本地接入与批次结果

为验证候选支对已有门通道的影响，增加了独立配置 `configs/week2/d_70s_thermal_short_candidate.json`。交互表来源标签为 `A_short_positive_surrogate`，只覆盖 2.04–2.50 μm。2.50 μm 及以上继续使用现有 ARC 表，低于 2.04 μm 继续产生 `CoverageError`。默认热 70S 配置和 DEC-03 生产保护保持原样。

新增边界测试覆盖 2.10 μm 候选值、2.50 μm 接缝和 2.039 μm 超界错误。另重跑了原先 14 个 unresolved 布局，每布局 64 个热样本和 512 次线路抽样。统计结果再与已经保存的 986 个已解析布局合并，并按 `week2_batch.aggregate` 的 2,000 次布局 bootstrap 重新计算。

| 指标 | 1,000 布局合并结果 | 口径 |
|---|---:|---|
| Bell 全尝试成功 | 448,833/512,000 = 87.66% | 95% 布局 bootstrap 区间 87.01%–88.27% |
| Bell 可读样本条件成功 | 448,833/469,634 = 95.57% | 条件于通过可读性筛选 |
| Grover 全尝试成功 | 437,609/512,000 = 85.47% | 95% 布局 bootstrap 区间 84.83%–86.07% |
| Grover 可读样本条件成功 | 437,609/468,583 = 93.39% | 条件于通过可读性筛选 |

这是一份**混合来源的模型候选统计**，不是一次全量重跑：986 个布局复用冻结基线，14 个短距缺口布局使用新候选支重跑。统计口径统一，独立布局抽样单位相同，但结果报告需保留两种来源。机器可读报告位于 `runs/short-range-70s-combined-20261215/report.json`，14 个替换布局数据位于 `runs/short-range-70s-14-batch-20261215/layouts.json`。这些运行结果目录按仓库约定被 Git 忽略。

## 当前处理决定

1. 保留候选正支 CSV、收敛对照和 SHA-256 清单作为版本化评审附件。
2. 只在显式候选配置中接入短距曲线，不修改默认生产配置或 DEC-03，不改变原始 `<2.25 μm` 保守边界结论。
3. 合并统计作为模型敏感性结果单列。结果表明现有 70S 门通道和候选短距势能可由同一批处理入口联调，无需 B 另写接入代码。
4. 多极截断造成的短距势能不确定性仍需后续物理建模确认。若课程报告引用候选统计，应同时注明候选支规则、覆盖下限和两部分数据来源。

## 可复现检查

从仓库根目录运行 PowerShell。复跑时请为输出目录另选后缀。清单中的 SHA-256 按 LF 换行计算。

```powershell
New-Item -ItemType Directory -Force runs | Out-Null
$candidate = Import-Csv review/a-short-range-70s-review/candidate_short_positive_branch.csv
$missing = Import-Csv results/week2/d_handoff/arc_missing.csv
$direct = Import-Csv results/week2/a_thermal_handoff/70S_direct.csv
if ([double]$candidate[-1].R_um -ne [double]$direct[0].R_um -or
    [double]$candidate[-1].V_over_h_MHz -ne [double]$direct[0].V1_over_h_MHz) {
    throw 'Candidate and direct ARC tables disagree at the seam'
}
for ($i = 1; $i -lt $candidate.Count; $i++) {
    if ([double]$candidate[$i].R_um -le [double]$candidate[$i-1].R_um -or
        [double]$candidate[$i].V_over_h_MHz -ge [double]$candidate[$i-1].V_over_h_MHz) {
        throw 'Unexpected candidate ordering'
    }
}
if ($missing | Where-Object { [double]$_.R_um -lt [double]$candidate[0].R_um -or [double]$_.R_um -gt [double]$candidate[-1].R_um }) {
    throw 'Missing radius outside candidate range'
}
$missingIds = @($missing | ForEach-Object { $_.trial_id })
$index = Import-Csv results/week2/a_thermal_handoff/loading/index_p04.csv |
    Where-Object { $_.trial_id -in $missingIds }
$index | Export-Csv runs/short-range-70s-14-index.csv -NoTypeInformation -Encoding utf8
$env:PYTHONPATH = 'code'
& .\.venv\Scripts\python.exe -m neutral_atom.layers.l5_circuit.week2_batch `
    --config configs/week2/d_70s_thermal_short_candidate.json `
    --index runs/short-range-70s-14-index.csv --samples 64 --shots 512 `
    --workers 4 --summary-only --out runs/short-range-70s-14-batch-20261215
& .\.venv\Scripts\python.exe scripts/aggregate_short_range_candidate.py `
    --baseline-layouts results/week2/d_handoff/thermal_p04/layouts.csv `
    --baseline-report results/week2/d_handoff/thermal_p04/report.json `
    --replacement-layouts runs/short-range-70s-14-batch-20261215/layouts.json `
    --out runs/short-range-70s-combined-20261215/report.json
```

上游 B 分支说明报告的 6 个测试草案通过和 222 个全量测试通过属于组员复核记录。本次接入没有运行 ARC 原始计算，也没有完成 1,000 个布局的全量重跑。14 个新短距布局已独立重跑，986 个既有布局按冻结结果复用。
