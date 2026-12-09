# 从装置参数到原子位置处的物理场

[装置与场分布图](../results/apparatus/apparatus_fields.png) · [原子位置处的场](../results/apparatus/L1/calculated_fields.json) · [几何和器件参数](../configs/machine/geometry.json)

从仓库根目录激活已安装的环境后运行。

```sh
python -m neutral_atom validate --config configs/apparatus.json --out runs/apparatus-01
python -m neutral_atom plot --run runs/apparatus-01
python -m pytest -q
```

计算由本地 Python 进程执行。命令会保存输入快照；重画图直接读取原有数据。

## 本次计算的装置范围

工作坐标以演示 MOT 中心为原点。几何包含六束对射高斯 MOT 光、两只轴向相反的圆线圈、一束经过平面镜的门区示意光，以及两束光镊。波长、光功率、束腰和尺寸均为当前配置的暂定值。图的前两窗使用毫米，焦平面使用微米。光镊焦平面固定在 z=0，中心窗口为 ±8 μm。

|模块|由配置求得的结果|当前假设|
|---|---|---|
|光路|射线与镜面交点、反射方向、焦点和各束光的强度|镜面理想反射。有限孔径检查中心光线。束腰位置和尺寸由输入给定。|
|线圈|用 Biot–Savart 定律积分圆形细导线，得到磁场三分量及原点轴向梯度|并拢绕组以安匝数表示。默认每圈取 256 个积分段。|
|原子位置|从到达记录读取实际坐标，在每颗门位原子处计算每束光强及磁场|MOT、门光和光镊强度分别记录。焦平面图对光镊强度作标量求和。|

资料可参考 [Magpylib 圆线圈场接口](https://magpylib.readthedocs.io/en/5.2.0/_autogen/magpylib.current.html)。当前圆线圈积分用已有 NumPy 实现，并用轴上解析解独立验证。

## 怎样交接和继续做

- **C** 改几何文件，维护元件坐标、朝向和来源。镜面旋转应围绕设计中心，光束方向由反射计算。用 L1/ray_paths.json 做光路展示。
- **A** 从 L1/field_xz.csv 和 calculated_fields.json 读取场。要从光强和磁场走到装载，需要补充偏振、失谐、铷原子散射/受力模型、光镊势和初始原子分布。当前装载概率仍来自 Bell 样例。
- **B** 用 calculated_fields.json 的 gate_site_fields 对照实际门区坐标。把光强转成有效 Rabi 频率需要确定真实能级、偏振、跃迁矩阵元和失谐。当前场结果尚未改变门噪声。
- **D** 通过替换 arrival 产物更新门位取样点。储备区、轨迹和到达坐标都使用同一个实验室坐标系。光镊焦点由 C 的光路配置给出。
- **E** 核对每个新增参数的来源和单位，保留标定前后两次运行。等装载或门模型正式消费场文件后，再根据新的输出重算 Bell 和 QEC 结果。
