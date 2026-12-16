# C 组双原子光学台

[入口](../configs/c_bench.json) · [安装坐标与光束](../configs/machine/c_bench_geometry.json) · [射频、阱位和探测器](../configs/machine/c_bench_control.json) · [第一版寻址对照](c-optics.md)

在仓库根目录执行，输出目录每次需换新名字。默认 aod_bench 和第一版 c_optics 保留。运行目录由 Git 忽略。

```sh
.venv/bin/python -m neutral_atom validate --config configs/c_bench.json --out runs/c-demo
.venv/bin/python scripts/check_c_bench.py runs/c-scan
.venv/bin/python -m pytest -q tests/test_c_bench.py tests/test_c_optics.py
blender_bin=/Applications/Blender.app/Contents/MacOS/Blender
"$blender_bin" -b --factory-startup -t 5 --python-exit-code 1 -P design/render_vacuum.py -- runs/c-demo
"$blender_bin" -b --disable-autoexec runs/c-demo/vacuum_bench.blend --python-exit-code 1 -P design/check_replay.py
```

## 三维与物理记录

在 01 Optical bench 中，第 0 帧是光路总览，局部拉曼显示首次寻址。第 1 帧开始根据各事件主用光束切换。02 Gate replay 将 1 µm 放大为一个场景单位。两个场景各自切到相同标记帧进行核对。第 25 帧开始搬运，86 和 110 帧分别寻址两原子，134 帧执行 CZ，158 帧再次寻址，182 帧读出。事件时间经过拉伸。装载画面表示成功制备后的初态。底栏为逻辑空间内归一化的门后布居。

|要核对的量|运行目录内的记录|
|---|---|
|参考光轴与磁场|L1/resolved_geometry.json、L1/ray_paths.json、L1/calculated_fields.json|
|实际射频、各界面光线交点、光束半径、复 q、H 门转角|L1/optical_schedule.json 中每个 H 的 relay 和 sites|
|捕获速度与单原子装载概率|L2/mot_response.json、L2/source_loading.json|
|各阱独立深度、H 开始位置、CZ 位置|L3/transport.json、L3/trajectory.csv、L3/gate_arrival.json|
|门通道、密度矩阵与荧光判决|L4/gate_channel.json、L5/bell_state.json、L5/detector.json、L5/attempts.csv|
|拉曼包络至已登记竖直支柱的保守净距（米）|渲染生成的 relay_clearance.json|

## 光路与假设

- 局部拉曼从 795 nm 光纤端面出射。16 mm 准直透镜后进入 AOD，至第一片透镜 35 mm，两片相距 90 mm，第二片到物镜经折转共 55 mm。中继焦距为 35 和 55 mm，物镜焦距为 25 mm。AOD 两轴沿入射前的 z、y，折转后分别对应 x、y。两站点的频率命令固定，避免改焦距时自动抵消误差。
- [relay.py](../code/neutral_atom/relay.py) 在实验室坐标求主光线交点。圆高斯束自由传播 q 加光程，薄透镜使 1/q 减 1/f。有效通光半径按入射角投影，主光线或 1/e² 半径越界时停止。没有计算边缘衍射、像差、镀膜和偏振。橙色轮廓线是沿传播路径采样的光束半径，其余光路线宽用于示意。支柱检查不覆盖全部机械实体。全局光、移动镊和其他光路仍采用有效参数。
- a0 使用静态 SLM，a1 使用移动 AOD。两个阱按各自功率、束腰缩放参考阱深。H 使用代表轨迹上脉冲开始的坐标，CZ 之后冻结，热样本仍独立驱动 CZ。未对每个热样本求拉曼脉冲。静态镊失准时拒绝当前居中初态假设。
- MOT 延用弹道和速率方程。有效捕获速度按最弱束饱和散射比与轴向梯度比中较小者的平方根缩放。它是以原基线为参考的灵敏度模型，未求解完整冷却力。成像按有效孔径、工作距离、曝光、透过率与量子效率计算各站点光电子均值。假定 0 暗、1 亮，独立泊松计数达到 3 判亮，保留原有读出损失。未生成像素图或模拟 PSF 串扰。所有参数均待实验标定。
- 每次 H 采用目标 Ry(θ)Z 与旁观原子 Ry(θ)，理想虚拟 Z。L4 门通道和纠错映射仅描述 CZ。控制表指定离散事件，未求解连续开关瞬态。

## 固定种子灵敏度检查

每组 20000 次。以下结果用于回归。保真度以到达门区且未泄漏为条件，装载率按单原子计算。默认有 89 次双原子装载成功，其中 79 次为正确 Z 奇偶，全流程比例 0.395%。

|单项变化|模型输出|
|---|---|
|默认 AOD 效率 80%|首次目标转角 80.50°，旁观转角 4.48°，条件保真度 96.831%|
|两束拉曼功率各降到 10%|条件保真度 50.704%|
|六束 MOT 功率各降到 10%|单原子装载率从 6.728% 降至 0.197%|
|成像光降到 10%|a0 亮判暗概率从 1.634% 升至 59.597%，门前输入和读出前密度矩阵计算不受影响|
|静态镊降到 10%|a0 和 a1 阱深分别为 70、700 µK|
|移动镊降到 10%|a0 和 a1 阱深分别为 700、70 µK|
|第一片中继透镜焦距增加 0.1%|第二个腰斑轴向位置由 0.021 移到 7.255 µm，条件保真度 91.605%|
|单独补偿 AOD 功率损耗|局部光输入从 0.20 改为 0.25 mW，条件保真度 99.260%|

对照脚本在指定目录生成 summary.json，每组保存独立输入与完整运行结果。补偿仅是对假设效率的数值检验。
