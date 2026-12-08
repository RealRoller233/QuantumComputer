# 软件、文献与参数来源台账

本页是仓库唯一的来源登记处。任何进入 `configs/` 或 `examples/` 的物理参数，都应能在此找到出处，
或明确标注为演示假设。PDF 存放在 `docs/references/`。

## 一、文献

### R1 Bluvstein et al., Nature 626, 58 (2024)

- **标题**：Logical quantum processor based on reconfigurable atom arrays
- **作者**：Dolev Bluvstein, Simon J. Evered, Alexandra A. Geim, Sophie H. Li, Hengyun Zhou, … , Vladan Vuletić, Mikhail D. Lukin
- **出处**：*Nature* **626**, 58–65（2024 年 2 月 1 日）；DOI [10.1038/s41586-023-06927-3](https://doi.org/10.1038/s41586-023-06927-3)；开放获取
- **本地文件**：[docs/references/2024-bluvstein-logical-quantum-processor.pdf](references/2024-bluvstein-logical-quantum-processor.pdf)
- **摘要要点**：可编程逻辑量子处理器，最多 280 个物理比特；分区（zoned）架构与逻辑级控制；
  通过 color code 的距离 scaling（d = 3 到 7）展示双比特逻辑门的改善，制备达到 break-even 保真度的
  color code，并演示容错的 GHZ 制备与前馈纠缠；用三维 [[8,3,2]] 码块实现 48 个逻辑比特、
  228 个逻辑双比特门与 48 个逻辑 CCZ 门的线路。
- **本项目用途**：整机架构与"物理门误差 → 逻辑性能"的对照基准；L2 装载、L3 重排、
  L4 门、L5 逻辑层的分工与坐标约定可对照其分区结构。
- **待从中提取并复核**：单原子装载概率与阵列填充率、重排成功率、CZ 门保真度与门时长、
  擦除（erasure）转换占比、表面码与 color code 的阈值口径。

### R2 Bluvstein et al., Nature 649, 39 (2026)

- **标题**：A fault-tolerant neutral-atom architecture for universal quantum computation
- **作者**：Dolev Bluvstein†, Alexandra A. Geim†, Sophie H. Li, Simon J. Evered, J. Pablo Bonilla Ataides, Gefen Baranes, Andi Gu, Tom Manovitz, Muqing Xu, … , Madelyn Cain, Mikhail D. Lukin（† 共同贡献）
- **出处**：*Nature* **649**, 39–（2026 年 1 月 1 日）；在线发表 2025 年 11 月 10 日；DOI [10.1038/s41586-025-09848-5](https://doi.org/10.1038/s41586-025-09848-5)；开放获取
- **本地文件**：[docs/references/2026-bluvstein-fault-tolerant-architecture.pdf](references/2026-bluvstein-fault-tolerant-architecture.pdf)
- **摘要要点**：可重构阵列最多 448 个中性原子；用表面码研究重复 QEC 如何压制误差，
  借助原子丢失探测与机器学习译码，在四轮表征线路中给出 **2.14(13)× 的低于阈值表现**；
  研究横向门与格点手术（lattice surgery）下的逻辑纠缠，并借助三维 [[15,1,3]] 码的横向传送
  扩展到通用逻辑；演示 mid-circuit 比特复用，把实验周期率提高两个数量级；
  以 [[7,1,3]] 与高码率 [[16,6,4]] 码完成数十个逻辑比特、上百次逻辑传送的深线路。
- **本项目用途**：主线的直接对标对象——"低于阈值"如何定义与测量、原子丢失与译码如何进入
  L5 统计，以及 `rounds`、`distance` 和表面码记忆实验的口径。
- **待从中提取并复核**：阈值附近的物理错误率区间、丢失探测的效率与误判率、
  译码器选择（MWPM 与机器学习译码的差距）、四轮表征线路的具体构造。

> 引用规范：正文提到上述结论时写 `[R1]` / `[R2]`，不复制其图表或数值作为本项目结果。
> 论文数值只能作为参数来源或对照，不能替代本仓库自己的计算。

## 二、软件

- **Stim 1.16.0**：提供旋转表面码记忆线路、探测器误差模型和蒙特卡洛抽样。[项目文档](https://github.com/quantumlib/Stim)
- **PyMatching 2.4.0**：从探测器误差模型建立匹配图，批量预测逻辑翻转。[解码示例](https://pymatching.readthedocs.io/en/stable/)
- **NumPy 2.4.6**：`fields.py` 的射线求交、高斯光束强度与圆线圈 Biot–Savart 积分均为本地手写实现；
  **未**使用 Magpylib，仅参照其[圆线圈场接口](https://magpylib.readthedocs.io/en/5.2.0/_autogen/magpylib.current.html)
  的轴上解析解做过独立验证（见 `tests/test_fields.py::test_axial_loop_and_current_scaling`）。
- **jsonschema 4.26.0**：`foundation.json` 的层间契约校验。
- **Matplotlib 3.11.2**：只读运行目录出图。
- **pytest 9.2.0**：16 项测试（回放、零噪声、门替换、失败分支、场解析解）。

## 三、当前仍属演示假设的数值

以下数值没有文献出处，是仓库自定的联调假设，报告中一律标为 `physical_validation_pending`：

| 参数 | 当前值 | 位置 | 状态 |
|---|---|---|---|
| 双比特门误差（独立均匀 Pauli） | 0.005 | `examples/foundation/gate.json` | 假设，待 R1/R2 对照与自算 Hamiltonian 替换 |
| 门区原子间距 | 3.4 μm | `arrival.json`、`geometry.json` | 待 A+B 按里德堡态与 C₆ 复核 |
| 每原子装载概率 | 0.90 | `examples/foundation/bell.json` | 假设，待接入 L1 场与冷却模型 |
| 搬运存活率 | 0.98 / 原子 | `examples/foundation/bell.json` | 假设 |
| 读出存活率 / 误判率 | 0.99 / 0.02 | `examples/foundation/bell.json` | 假设 |
| 空闲翻转率 | 40 Hz | `configs/knobs/physics.json` | 假设 |
| 每轮时长 | 20 μs | `configs/machine/machine.json` | 假设，待 C 推导完整综合征周期 |
| 装置几何、光功率、线圈安匝数 | 见 geometry.json | `configs/machine/geometry.json` | 示意图，全部 provisional |