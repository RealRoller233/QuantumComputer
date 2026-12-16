# D 第二周联调与复跑

对应 D 分支 571e1ec、[A #11](https://github.com/RealRoller233/QuantumComputer/pull/11)、[B #12](https://github.com/RealRoller233/QuantumComputer/pull/12) 和可选的 [C/E #13](https://github.com/RealRoller233/QuantumComputer/pull/13) fb98766。物理验证状态为 `physical_validation_pending`。

## 如何选配置

| configs/week2 下的配置 | 输运初温 | CZ | 单比特门与读出 |
|---|---:|---|---|
| d_a5.json | A 冷却输出 | 53S 热运动 | 理想 H/X，独立读出 |
| d_a5_70s.json | A 冷却输出 | 70S 标称 | 理想 H/X，独立读出 |
| d_70s_thermal.json | A 冷却输出 | 70S 逐样本 | 理想 H/X，独立读出 |
| d_70s_cold.json | 5 μK | 70S 逐样本 | 理想 H/X，独立读出 |
| d_70s_ce.json | A 冷却输出 | 70S 逐样本 | C/E 热拉曼 H、理想 X、像素相机 |
| d_70s_ce_cold.json | 5 μK | 70S 逐样本 | 同上 |

前四种可用 D 与 main 6964b82 的合并版本。最后两种另外需要 #13。保留原有连续、AOM、EOM、SLM、绕行与重排策略。新配置沿用相同的 device、devices、frames 和 strategy 选项。5 μK 为额外冷却假设，使用 temperature_override_uK 重新积分，未替换 A 的制备记录。各组采用 1 mK 深度、1 μm 束腰，70S 标称门距 3.6 μm。

从仓库根目录执行，每次选择新的输出目录。

```powershell
$env:PYTHONPATH = "code"
python -m neutral_atom validate --config configs/week2/d_70s_thermal.json --out runs/d-hot
python -m neutral_atom validate --config configs/week2/d_70s_cold.json --out runs/d-cold
python -m neutral_atom validate --config runs/d-hot/inputs/bundle.json --out runs/d-replay
python -m unittest discover -s tests -p test_d_thermal.py -v
# 有 #13 时
python -m neutral_atom validate --config configs/week2/d_70s_ce.json --out runs/d-camera
python -m neutral_atom plot --run runs/d-camera
```

## 和 A、B 的接口

D 读取 [A 的两种占据索引](../results/week2/a_thermal_handoff/loading/)，按种子恢复并核对每份占据的 SHA-256。每个工作点独立运行。每条索引只装载一次。空阵列和资源不足单列为 insufficient_atoms，够数但未排满才归入 rearrangement_failed。summary-only 模式核对哈希后直接结算资源不足布局，仅保留批表和报告。完整模式保留逐次文件。

在 D 的同一次门前抽样中计算两原子的间距。使用 A 的 90° 排名第一的带符号位移，2.5–5 μm 内保留 A 原始 log-log PCHIP 和 3.6 μm n400 点。外侧从 A 首周 arc_theta90 原始谱按同样规则选出连续正值点，范围为 2.25–8 μm。2.0 μm 权重最高的能级为负，不能对其取绝对值或跨符号外推。超界时单次运行明确报错，批处理保留布局编号、抽样编号和距离，并用整个未解布局全失败或全成功给出保守上下界。

L4/b_packet 可直接作为 B 的 --thermal-packet 输入。扩展区的 V1 列由 D 计算，依据的原谱保存在 inputs/thermal。L4/thermal_by_draw.csv 记录 B 的逐样本指标。按原子顺序、基序、存活掩码和 draw_indices 校验 9×4 算符。仅在无泄漏条件下进行 CZ 的 Pauli 映射，d=3 纠错统计不包含丢失、H、相机和耗散。Grover 两个 CZ 使用同一个冻结热样本，泄漏后终止。

## 四组批量结果

```powershell
foreach ($mode in @("thermal","cold")) {
  foreach ($point in @("p04","p11")) {
    python -m neutral_atom.layers.l5_circuit.week2_batch --config "configs/week2/d_70s_$mode.json" --index "results/week2/a_thermal_handoff/loading/index_$point.csv" --samples 64 --shots 512 --summary-only --out "runs/d-$mode-$point"
  }
}
```

每档温度复用相同的 2000 个装载布局，每工作点 1000 个布局，每算法每组 512000 次。表内为含装载的模型成功率，采用独立读出，单原子保留率 99%，误判率 2%。Bell 成功指可读且偶宇称，Grover 成功指可读且为 11。完整组的置信区间按布局重采样，见各行报告。

| 单站装载率 | 初温 | 排满布局 | Bell | Grover |
|---|---:|---:|---:|---:|
| [50%](../results/week2/d_handoff/thermal_p04/report.json) | 201.983 μK | 988 | 86.42–87.82% | 84.27–85.67% |
| [50%](../results/week2/d_handoff/cold_p04/report.json) | 5 μK | 988 | 93.00% | 92.89% |
| [6.728%](../results/week2/d_handoff/thermal_p11/report.json) | 201.983 μK | 21 | 1.83% | 1.79% |
| [6.728%](../results/week2/d_handoff/cold_p11/report.json) | 5 μK | 21 | 1.97% | 1.97% |

首行的 [14 个未解布局](../results/week2/d_handoff/arc_missing.csv) 各有一个抽样落在 2.064–2.235 μm。首行区间仅表示模型覆盖缺口造成的上下界。需 A/B 确认短距离分支及对应哈密顿量后才能报告该组点估计。

## C/E 联合模式

D 在最后静置段用 Verlet 积分步内插值取得两次 H 起点坐标。首次 CZ 后沿用 #13 的冻结近似。沿 B 的门对中点平移到光学坐标系，按原子顺序映射 C 的固定 RF 指令，未自动将光束移到热样本位置。C 的光路仅用于拉曼和成像，B 的 CZ 保留自身标定。D 的输运与 A 的阱深优先于 C/E 示例的双阱装载和一维搬运。相机使用代表位置、A 阱深和输运初温近似成像初态，未重新测温。残余相位仍为空。

代表布局 p04_t0000 每组 512 对热样本、20000 次测量。以下成功率给定此装载布局，包含搬运、门和读出损失；前两项概率条件于门前存活且未泄漏，均在读出前计算。

| 初温与读出 | Bell 保真度 | Grover 标记态概率 | Bell 成功 | Grover 成功 |
|---|---:|---:|---:|---:|
| 201.983 μK 独立读出 | 99.07% | 97.42% | 88.04% | 86.09% |
| 5 μK 独立读出 | 99.97% | 99.91% | 94.02% | 93.95% |
| [201.983 μK C/E](../results/week2/d_handoff/ce/report.json) | 97.86% | 96.01% | 51.62% | 18.80% |
| [5 μK C/E](../results/week2/d_handoff/ce_cold/report.json) | 99.53% | 99.89% | 74.54% | 59.65% |

150 μs 曝光下，高温组相机模型给出的 11 双亮态留存率约 25.10%，00 双暗态约 99.40%。Grover 目标是 11，高温下 20000 次尝试中有 13847 次读出损失。不能把这个损失归到 CZ 上，也不能把偶宇称正确率当作 Bell 保真度。
