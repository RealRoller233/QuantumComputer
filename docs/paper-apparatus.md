# 论文参考光路与两原子门演化

[光路布局](../results/paper-apparatus/optical_layout.png) · [场分布](../results/paper-apparatus/apparatus_fields.png) · [门后状态与逐次统计](../results/paper-apparatus/Bell运行报告.md)

```sh
python -m neutral_atom validate --config configs/paper_apparatus.json --out runs/paper-01
```

## 几何与来源

[Logical quantum processor based on reconfigurable atom arrays](https://doi.org/10.1038/s41586-023-06927-3) 的 Extended Data Fig. 1a 给出光路拓扑。模型用侧向相向的 420 nm 与 1013 nm 激发光；右侧同轴布置全局 Raman 和局部成像照明；下方由静态 SLM、移动 AOD、局部 Raman 进入捕获物镜；上方示出成像物镜和 CMOS 收集轴。静态与移动陷阱波长分别使用论文方法中的 852 nm 和 850 nm。以单一玻璃腔中心为原点，元件坐标、光束功率与高斯束腰是当前场景参数。

镜面、PBS 与二向色镜对各支路的合束以理想反射或直通表示。物镜通过指定焦点与高斯束腰表示，成像轴为几何标记。偏振、镀膜损耗、物镜像差、视场截断、真空窗折射、时序开关以及相机探测均未由光学模型求解。MOT 配置仍沿用之前的示意光束与线圈。

## 从光强到门

[原论文与门实验的能级示意](https://www.nature.com/articles/s41586-023-06481-y)为参考。把每个原子表示为两个 5S₁/₂ 超精细钟态和一个有效 53S₁/₂ 态，消去 6P₃/₂ 中间流形。用固定失谐下的有效关系 Ω ∝ √(I₄₂₀I₁₀₁₃)，参考 Ω/2π 设为 3 MHz。用标量 B/Ωref = (Rb/R)⁶，Rb 参考值 4.3 μm，正号是假定；这一参数化尚未用所选子能级的 C₆ 独立校准。

用 NumPy 厄米本征分解精确传播每段恒定 Hamiltonian。控制 π、目标 2π、控制 π 采用同一参考频率设置固定时长，先做局部 Z 相位修正，再抽取逻辑空间的演化块。门后的逻辑空间外人口作为泄漏单独统计，保真度在逻辑空间内归一化后给出。程序测试了无阻塞极限、强阻塞极限，以及改变蓝光功率后 Bell 输出随之改变。这套三方脉冲是 PLAN.md 的验证基线；论文报告的 270 ns 门使用优化脉冲。

真实偶极矩、Zeeman 子结构、光移、散射、原子热运动、阻塞各向异性和装载物理仍待建模。H 门和读出沿用参考模型。此场景暂停 QEC，直到能为相干相位偏差及泄漏建立经验证的噪声映射。
