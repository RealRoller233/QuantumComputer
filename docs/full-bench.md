# 总装与仿真参数联动

[完整 Blender 模型](../results/full-bench/vacuum_bench.blend) · [总装](../results/full-bench/vacuum_bench.png) · [科学腔特写](../results/full-bench/science_optics.png)

```sh
python -m neutral_atom validate --config configs/full_bench.json --out runs/full-bench
blender -b -t 5 --python-exit-code 1 -P design/render_vacuum.py -- runs/full-bench
python -m pytest -q
```

## 参数怎样传递

- `configs/machine/full_bench_geometry.json` 放台面、器件包络和光轴。配置中的若干发射口以及四处折转面的中心直接引用器件坐标。执行器解析出 `L1/resolved_geometry.json`，射线、场计算与 Blender 读取解析后的几何或其产物。镜面法线和口径、束腰和功率仍是显式参数。物镜外形用阶梯圆筒表示，焦点仍由处方近似给定。
- `configs/machine/source.json` 中的源腔位置、管口位置和内径共同决定 Blender 真空件和原子飞行模型。约 40 cm 是该示例选用的布置值，可变更。推送光作用和 3D MOT 捕获目前分别用入口分布和接受阈值表示；原子流尚不由完整光场受力求得。
- 移动光镊由控制表生成阱心指令，束腰取光路配置，阱深目前仍是独立有效输入。两颗原子按各自样本求解受束缚状态。Bell 对已装载尝试，从初始两原子均受束缚的样本中抽取一对。每一对的实际搬运结果决定是否执行门；成功到达后，使用该对位置与速度对应的九维演化块计算自己的泄漏概率和读出分布。试验行中的 `thermal_pair_draw` 回指 `L3/thermal_samples.csv`。接口中的旧搬运生存率仅供老场景，当前场景中的搬运损失来自热样本。
- 对照采用逐次固定随机数。修改 CZ 或搬运参数改变执行分支时，后续尝试的装载抽样仍与基线一致。报告里的 Bell 保真度由留在逻辑空间内的混合态求得。整机 Z 奇偶成功率仍包含装载、搬运、泄漏和现象学读出。

## 自查输出

[数值对照](../results/full-bench/link_checks.json)保存基线和两个单因素扰动。二向色镜在 x 方向移动 5 µm 时，1013 nm 门光在第一个原子处从 84.88 变到 67.97 MW/m²，条件 Bell 保真度从 99.86% 变到 99.24%。将搬运时长从 100 µs 缩到 16.5 µs 时，门前留在阱中的热原子对从 2048/2048 变成 1455/2048，实际 Bell 试验记录了 31 次搬运损失。三个方案装载失败数相同，基线快照重跑的逐次试验日志逐字节一致。

尚需校验四条物理连接：AOD 的 RF 与焦平面位置及拾取释放、光功率与真实阱深及热分布、MOT 场与真实捕获动力学、Raman/成像及开放系统门误差。当前只有一维搬运，在门期间冻结位置。光学机械干涉检查、镜片处方和实际相机读出未建模；QEC 仍待物理噪声映射。
