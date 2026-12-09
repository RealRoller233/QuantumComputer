# 改哪个输入，沿哪些文件检查

当前场景入口为 [configs/aod_bench.json](../configs/aod_bench.json)。它索引配置和样例。目录里的旧结果每次保留，修改源输入后用新目录重新运行。执行器先把本次输入保存至 inputs，然后传递计算对象并同步写出各阶段产物。下面的箭头表示数据依赖；某函数直接接收内存中的计算对象时，磁盘文件是对应的运行记录。

```sh
python -m neutral_atom validate --config configs/aod_bench.json --out runs/aod-next
python -m neutral_atom plot --run runs/aod-next
blender -b -t 5 --python-exit-code 1 -P design/render_vacuum.py -- runs/aod-next
```

|改哪个输入|先检查哪个输出|接下来检查什么|
|---|---|---|
|aod_bench_geometry.json 中门光的镜座、发射口、功率、束腰|L1/resolved_geometry.json、L1/ray_paths.json、L1/calculated_fields.json|L4/rydberg_gate.json 中的局部光强和 Rabi 频率 → L4/thermal_gate.json → L5/bell.json|
|aod_bench_geometry.json 中的 AOD relay lens 有效焦距；rf_transport.json 中的声速、倍率或 X/Y 频率偏移|L3/aod_mapping.json 与 L3/aod_commands.csv|L3/gate_arrival.json 中的实际坐标与速度；L1/gate_geometry.json 和 ray_paths.json 中的光镊焦点 → L4/rydberg_gate.json 中的实际间距、阻塞和 Doppler → Bell|
|aod_bench_geometry.json 中的移动光镊功率或束腰；rf_transport.json 中的有效阱深参考值、温度|L3/transport.json 和 L3/thermal_samples.csv|这组热样本的门前状态和束缚掩码 → L4/thermal_gate.json → L5/attempts.csv 中的 thermal_pair_draw 与读数|
|vacuum_control.json 中的 move 时长|control_table.json、L3/aod_commands.csv、L3/trajectory.csv|L3/gate_arrival.json、thermal_samples.csv → L4/thermal_gate.json → Bell|
|source.json 中的源位置、管径或源束参数；vacuum_control.json 中的 load 时长|L2/source_loading.json 和 L2/source_trials.csv|L2 的 applied_load_per_atom → L5/attempts.csv 的 loaded_q0q1、L5/bell.json 的全过程计数|
|global_rydberg.json 中的能级模型参数、失谐或相位|L4/rydberg_gate.json|L4/thermal_gate.json → L5/bell.json；若改每段脉冲时长，同步核对 machine.gate_time_s、gate.duration_s 和控制表 CZ 事件时长|
|bell.json 中的读出存活、误判|L5/attempts.csv 中的 readable_q0q1 和 observed_z|L5/bell.json → report.json → Bell运行报告.md。在这个场景，装载概率来自源模型，搬运概率来自热样本。|

台面尺寸和部分器件的外壳包络用于摆放与台面边界检查；光学作用由与计算绑定的镜面、发射口、焦距和场参数决定。更改外壳尺寸不会自行产生折射或光强改变。Blender 图使用运行产物，不是物理求解输入。名义门位记录留在 L3/arrival.json，实际门前状态见 L3/gate_arrival.json 与 L3/occupancy_gate.csv。

## 本次修正与复核

移动光镊采用近轴有效模型 `位移轴分量 = 有效焦距 × 角放大倍率 × 波长 × 频率偏移 / 声速`。在同一尺度，使用移动光镊功率和束腰对已给定的参考阱深进行相对缩放。改变焦距后保留同一 RF 指令。移动光束的场采样轴则平移到本次计算的焦点。中继的实际处方、RF 效率、有限口径和加减速引起的切换瞬态待校准；模型仅支持一次移动事件中的一束移动光镊。

[对照统计](../results/aod-bench/parameter_checks.json)保存本次复跑。中继焦距 20 → 21 mm，名义命令约 −642.353 kHz 不变，光镊目标位置 3.400 → 3.270 µm，门时实际间距 3.39925 → 3.26921 µm，条件 Bell 保真度 99.855% → 99.585%。移动镊功率从 8 mW 降为 6.4 mW 时，阱深由 700 µK 降到 560 µK。基线快照重跑与已有逐次输出逐字节一致。有限次数的 Bell 统计对这两处扰动并未发生计数变化，应优先读连续物理量和模型保真度。
