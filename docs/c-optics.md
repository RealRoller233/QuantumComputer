# C 组光学与控制 · 双原子拉曼寻址

使用 configs/c_optics.json 运行。保留 configs/aod_bench.json 的理想 H 基线。两者共享原来的几何、搬运、CZ、读出和随机种子。以下示例从仓库根目录运行，每次选择新目录。

```sh
.venv/bin/python -m neutral_atom validate --config configs/c_optics.json --out runs/c-demo
/Applications/Blender.app/Contents/MacOS/Blender -b --factory-startup -t 5 --python-exit-code 1 -P design/render_vacuum.py -- runs/c-demo
.venv/bin/python scripts/check_c_optics.py runs/c-comparison
.venv/bin/python -m pytest -q tests/test_c_optics.py
```

## 如何检查一次运行

1. 在 L1/resolved_geometry.json 检查安装位置。C 场景把 Local Raman AOD 和 SLM 中心作为出光口，覆盖原始光束的固定发射坐标。镜面取绑定元件中心和光束指定的法向、半径。L1/ray_paths.json 给出未寻址的参考光轴。
2. 在 L1/optical_schedule.json 按 event_id 查看各事件的主用光束。每次 H 都以名义目标位置相对 address_origin_m 的横向位移平移局部束腰，在 L3/gate_arrival.json 的实际门位采样。保留失准，不自动追踪实际原子。L1/calculated_fields.json 记录静态参考光场，单次寻址以事件表为准。
3. 在 Bell运行报告.md 查看每个原子的光强和转角。在 L5/bell_state.json 读取各事件后的密度矩阵，在 L5/attempts.csv 检查抽样读出。
4. 打开 vacuum_bench.blend。场景 01 Optical bench 显示静态装配，单位为米。场景 02 Gate replay 按空格回放，每单位代表 1 µm。时间按事件拉伸，显示原始时长。搬运用 L3/trajectory.csv 的一维代表轨迹沿直线重建。第 86、110、158 帧为三次 H，橙圈表示局部光束的 1/e² 腰斑半径。圆点尺寸为示意，底栏是事件后在逻辑子空间归一化的布居。装载和读出画面表示所选成功到达分支，不模拟单次荧光图像。

## 模型假设和边界

采用共振有效双光子驱动。转角为 π/2 × 事件时长 / 参考时长 × √[(全局光强 / 全局参考光强) × (局部光强 / 局部参考光强)]。参考光强取标称高斯束中心值，参考时长 100 ns，固定在 configs/machine/raman_control.json。目标采用 Ry(θ) Z，假定理想虚拟 Z，旁观原子受 Ry(θ) 串扰。理想极限为 H。平均密度矩阵与逐热样本读出都采用同一组单比特操作。

三个 H 共用 CZ 时刻的代表门位。未纳入拉曼光相位漂移、失谐、散射、热样本逐个寻址及实际中继成像。active_beams 只标示事件主用光束，不模拟开关瞬态或所有背景光。MOT、成像和纠错的物理建模范围未扩展。整机光线宽度为显示用途，PBS 暂按有效反射面展示。所有数值仅为模型输出，尚待物理标定。

## 固定种子对照

每组 20000 次。保真度条件为到达门区且保留在逻辑空间。分别修改两束拉曼光的功率或局部 AOD 的 Y 坐标，其他输入保持相同。

|条件|首次目标转角|条件 Bell 保真度|Z 读数 00 / 01 / 10 / 11|
|---|---:|---:|---|
|标称|90.00°|99.2605%|38 / 4 / 4 / 43|
|两束功率各为 10%|9.00°|50.8799%|81 / 2 / 6 / 0|
|局部 AOD 沿 Y 移动 2 µm|33.11°|61.5153%|74 / 2 / 10 / 3|

参考与降功率两组的偶校验次数均为 81。只看奇偶成功率会漏掉态分布变化，需同时看密度矩阵和四种 Z 读数。
