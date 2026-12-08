# 简化三维装置、有限寻址和热搬运

[三维器件包络](../results/engineering-apparatus/apparatus_3d.png) · [侧视及俯视](../results/engineering-apparatus/optical_layout.png) · [Bell 运行报告](../results/engineering-apparatus/Bell运行报告.md)

```sh
python -m neutral_atom demo --config configs/engineering_apparatus.json --out runs/engineering-01
python -m neutral_atom plot --run runs/engineering-01
python -m pytest -q
```

## 几何

工程场景的 geometry 文件保存器件中心、三轴包络尺寸、光束发射点及反射面。图与计算使用同一实验室坐标系，以玻璃腔中的示意原子位置为原点。毫米尺度的光路和微米尺度的阵列分别查看。器件包络用轴对齐方盒表示，镜面仍由平面法线及口径定义。图仅帮助定位和检查光路，当前没有机械碰撞、表面折射或物镜装配公差计算。辅助寻址 AOD 和合束节点属于本项目新增的设计假设。3D 图通过 Matplotlib 的开放源代码绘图库生成。

## 有限寻址

两束里德伯光在每段方波中都驱动两颗原子。额外的局部光束在三段脉冲中把旁观原子依次设为 q1、q0、q1，按高斯光斑和功率比例计算两个位置上的差分能级光移。绝对光移取固定差分系数的示意标定，参考功率 1 mW 时峰值 45 MHz。焦点指令固定在两个名义门位，实际原子偏离焦点会体现为局部光移变化。见 [Labuhn 等的选择性失谐实验](https://arxiv.org/abs/1406.5080)。

当前 780 nm 寻址波长、45 MHz 参考光移、1.1 μm 束腰和开关时序均为拟议设计参数。模型只实现等效跃迁失谐；其差分光移系数、逻辑态附加相位、光散射和 AOD 切换尚需实测或独立计算，不能从示意功率推定实验可达。关闭对照时保留全局驱动，将 addressed_rydberg 的 peak_shift_rad_s 置零即可。

## 有限温度搬运

对每个原子采用 5 μK 的一维经典谐振热分布抽取初始位置和速度，再用速度 Verlet 积分同一个移动高斯势。在光镊到达停住并等到 CZ 开始后，按总能量是否仍低于阱深判断样本有无束缚。温度模型样本与冷中心 DOP853 轨迹相互独立。测试检查零温极限、步长收敛与初始热速度尺度。完整抽样见 [L3 热样本](../results/engineering-apparatus/L3/thermal_samples.csv)。

本次移动原子 2048 个初始有束缚样本均保持束缚，门前位置和速度 RMS 分别约 37.8 nm、21.7 mm/s。这个样本量只支持当前一维假设下的统计。捕获交接、横向与轴向耦合、散射和大阵列避让尚未进入模型。本次 Bell 主结果仍使用代表性冷中心轨迹；热分布暂时作为诊断输出，尚未传播成平均门通道或整机搬运概率。
