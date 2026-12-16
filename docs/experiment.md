# C × E 双原子虚拟实验台

日常调参请改 [实验旋钮](../configs/knobs/experiment.json)。[场景入口](../configs/experiment.json) 引用前一版 C 台的光学几何、AOD、时序与物理门文件。原场景仍可作为对照。运行前在项目根目录激活 .venv，输出目录请使用新名字。

```sh
.venv/bin/python -m neutral_atom validate --config configs/experiment.json --out runs/lab-01
.venv/bin/python scripts/camera_viewer.py runs/lab-01
.venv/bin/python scripts/scan_experiment.py runs/scan-01
.venv/bin/python -m pytest -q tests/test_experiment.py tests/test_c_bench.py tests/test_c_optics.py
```

打开运行目录里的 camera.html 可离线逐帧改判亮阈值。传感器坐标原点在左下角。阈值以去偏置、减背景、两站点联合拟合后的电子数表示，拟合值可能为负。页面不会修改原始数据。改变曝光或功率后需要重跑。Blender 生成与检查命令见 [C 光学台](c-bench.md)，将命令中的目录换成本次运行目录。旧运行可通过对应 inputs/bundle.json 重放，无需还原当前旋钮。

## 从输入追到结果

|输入|解释|检查位置|
|---|---|---|
|lasers.*.power_mw、transmission|激光输出功率和有效链路透过率。mot_each 代表六束中的每束。静态与移动镊各给出分到单镊的总效率。局部拉曼还单乘一次 AOD 效率|L1/power_budget.json|
|waist_um|1/e² 半径。局部拉曼填光纤端面值，由 4f 传播至焦面。其他束为有效腰斑输入|L1/optical_schedule.json、L1/ray_paths.json|
|coil.turns、current_a|相反绕向的线圈对，安匝数为 ±NI，线圈几何在 c_bench_geometry.json|L1/calculated_fields.json、L2/mot_response.json|
|traps.static_nm、moving_nm|D1/D2 标量光偶极势和散射率，波长限于 810–950 nm|L1/power_budget.json、L3/transport.json|
|capture_temperature_uk、after_cooling_uk|进入光镊时与完成冷却后的温度假设|L2/source_loading.json、L3/thermal_samples.csv|
|control|移动和寻址的射频偏移、搬运时长、拉曼脉冲时长、效率和中继焦距。时序依次重建，固定参考 π/2 标定|control_table.json、L3/aod_mapping.json、L5/bell_state.json|
|camera|探测光失谐、曝光、物镜孔径、放大倍率、离焦、传感器特性与判决阈值|L5/camera.json、L5/camera.npz、L5/attempts.csv|

旧文件中的参考阱深、固定读出误判率和预设装载率在新实验中不直接作为结果使用。默认局部拉曼输入 0.40 mW × 0.625 × 0.8 = 0.20 mW，包含一次 AOD 损耗补偿。默认两束光镊各 8 mW × 25% = 2 mW。调整移动镊波长时频率到位移的增益也会变化。

## 模型与标定

- [铷 87 D 线数据](https://steck.us/alkalidata/rubidium87numbers.pdf)沿用项目 levels.py 的 D1、D2 常数。光镊按[光偶极阱综述](https://arxiv.org/abs/physics/9902072)的远失谐标量近似，I₀ = 2P/(πw²)，D1、D2 权重分别取 1/3、2/3。正逆预算共用 GaussianTweezer.scalar_coefficients 和 scalar_power_W。A 组早期 power_W 仍保留原无权重近似，数值不能直接混用。
- 装载模型把原有源区速率结果视作供给概率，乘以三维 Maxwell 动能低于阱深的概率。假设原子到达阱中心，未模拟空间捕获。MOT 捕获速度仍为最弱束、梯度的经验响应，尚未由冷却方程求取温度。默认开启 `control.thermal_raman`。沿一维搬运轴，在积分步内插值获取各 H 脉冲起点的位置，CZ 开始后冻结。每对保留样本用自己的局部光强和串扰转角，依次通过 H、H、CZ、H，再平均未归一化密度矩阵，最后按逻辑留存概率归一化。旧配置缺省关，使用冷中心转角。
- 亮态采用闭合二能级散射率 Γs/[2(1+s+(2δ/Γ)²)]，s 为局部光强与循环跃迁饱和光强之比，δ 与 Γ 均取角频率。暗态不散射。按各向同性发射求收集立体角，乘传输率与 QE。近轴圆瞳采用[艾里斑尺度](https://www.zeiss.com/microscopy/en/resources/insights-hub/foundational-knowledge/understanding-numerical-aperture-image-resolution.html)，离焦时积分带二次相位的瞳函数。以 74 mm 为标称相机 Z，轴向偏移折回物方时除以倍率平方。24×32 像素之外的光子不回填。未模拟实际多片物镜像差、原子运动模糊、光抽运、偏振选择及完整成像中继。
- 参考 [Hamamatsu C15550-23UP 手册](https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/static/sys/en/manual/C15550-23UP_IM_En.pdf#page=70) 的 4.6 µm 像元、标准扫描 0.43 e⁻ RMS 和 −10°C 暗电流 0.032 e⁻/像素/秒。其他功率、效率、QE、温度、满阱、增益、背景、寿命和时序均为可调示例，未完成实测标定。物镜半径上限按当前机械外径设为 6 mm。
- 每次测量先从量子态抽样。按 2Eᵣ × 散射光子数估算亮态加热，假定三维谐振阱中快速再热化，温升取能量除以 3kB。热能累积分布在阱深处的前后比值乘以背景寿命衰减，给出留存近似。未显式积分随机反冲或同步冷却，未计算半途逃逸的残余荧光。只有两原子均留存才生成一帧，丢失由仿真内部标识，不能从单帧直接区分暗态和空位。
- 两个光斑叠加后逐像素抽取泊松电子数，加高斯读出噪声、满阱截断、增益、偏置和 16 位量化。用已知 PSF 模板联合最小二乘判决，不把真实比特传给分类器。L5/camera.npz 中 raw_adu 通过 attempt 对应逐次表，examples_adu 是四种独立已知态各一张示例。模拟标定和生成使用同一套光学参数，未计标定漂移。

## 怎样读统计结果

以下均为种子 42 的模拟结果。参考运行有 20000 次尝试，87 次双装载，55 帧可读，52 帧两位完全判对。读出前条件 Bell 保真度为 99.256%。可读帧受到亮态损失的筛选，不能用观测偶校验估计保真度。

### C · 寻址串扰

`L4/raman_thermal.npz` 的位置和转角按事件、热样本、原子排列，位置另含 xyz 轴。通过 draw_indices 与 thermal_channels.npz 对齐。以下结果使用 2048 对样本。缩小输入束腰时按束腰比的平方缩放源功率，保持参考峰值光强。取三次 H 中最大的旁观平均转角和最小的目标平均转角。

|输入束腰 µm|源功率 mW|目标 °|旁观 °|最小孔径余量 mm|条件 Bell 保真度|
|---:|---:|---:|---:|---:|---:|
|2.01143|0.400|89.967|5.019|0.369|99.256%|
|1.91086|0.361|89.964|3.675|0.203|99.534%|
|1.81029|0.324|89.960|2.552|0.018|99.700%|

孔径余量从 1/e² 光束半径算起。近轴模型没有计入高斯尾部截光、衍射和装调偏差。最小束腰一组接近孔径边界，预测值可能过于乐观。仅将功率减半会使目标转角降至约 63.6°，条件保真度降至 85.97%。

### E · 阈值与曝光

`camera.auto_threshold` 开启时，四个已知态各用 1024 帧独立模拟图像选择共同阈值，最大化整对判对率。搜索正数 0.1 e⁻ 网格及手动值，并列时优先接近手动值。另用每态 512 帧对照两个阈值。训练与评估的拟合电子数保存在 camera.npz 的 training_e 和 validation_e，顺序为 00、01、10、11。关闭或省略开关时直接用 threshold_e。实际阈值见 camera.json。

|曝光 µs|自动阈值 e⁻|固定 7 e⁻ 判对率|自动判对率|自动双留存且判对|
|---:|---:|---:|---:|---:|
|50|2.5|39.70%|52.98%|52.68%|
|100|4.3|67.53%|75.05%|65.64%|
|150|6.0|86.13%|87.60%|59.71%|
|200|7.4|94.87%|94.53%|50.34%|
|250|8.6|96.97%|97.85%|42.86%|
|350|11.4|97.51%|99.66%|34.07%|
|500|13.7|96.97%|100.00%|28.73%|

前两项判对率均假定原子留存。末列将各态判对率乘以该态双原子留存概率后等权平均，未计装载失败。150 µs 下自动阈值多判对 30/2048 帧，但双暗态误报从 12/512 增至 32/512。200 µs 下自动阈值略逊于固定值。QE 降到 0.001 时自动判对率仅 24.37%，需检查 calibration_unresolved_states。有限样本的满分不代表零误差。

扫描脚本的 combined_95pct_100us 组合适合考察较短曝光下的留存收益。与默认相比，可读帧从 55 增至 75，两位均正确的帧从 52 增至 58。若更重视单帧可信度，可保留 150 µs 或另测更长曝光。结论受无冷却反冲模型与理想模板假设限制。
