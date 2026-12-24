# 百原子扩展、五逻辑存储 Patch 验证与 Shor-21（5+11）仿真边界

> 本文档所有数值均为仓库可复现模型输出（`validation: physical_validation_pending`），不代表实验实测结果。
> 严格区分三类独立内容：**（1）百原子装载/重排/光学约束**、**（2）五个独立 $d=3$ 逻辑存储 patch 验证**、**（3）物理级 Shor-21（5+11）算法仿真**。三者在物理假设、量子比特数与分母口径上不可直接混用。

## 1. 百原子资源规模与 L1 光学边界

- **装载容量筛选**（[size_100_atom_loading.py](../scripts/size_100_atom_loading.py)）：在独立 Bernoulli 装载假设下满足 $P(N \ge 100) \ge 0.99$，当 $p_{\text{load}}=50\%$ 需最少 **235** 储备站点（~15×16），当 $p_{\text{load}}=6.728\%$ 需最少 **1,841** 储备站点（~43×43）。
- **百原子几何重排与输运损失**（[D-100-atom.md](D-100-atom.md)、[comparison.csv](../results/d100_pr22/comparison.csv)）：在 201.983 μK、1 mK 阱深、1,000 批蒙特卡洛下，500 μs 搬运时长全留存率仅为 **33/1,000（3.3%，$p=50\%$）** 与 **1/1,000（0.1%，$p=6.728\%$）**，205 μs 下均为 0/1,000。
- **L1 光学边界（未纳入上述容量与重排仿真）**（[final-draft-audit.md](final-draft-audit.md)）：6.0 μm 储备间距下 235 / 1,841 站点跨度达 84×90 μm（对角 123.1 μm）与 252×252 μm（对角 356.4 μm）；按 $\eta_{\text{opt}}=0.25$ 换算源端功率需 1.53–1.88 W / 12.02–14.73 W，均超出当前台面模型物镜（NA=0.233、ROI 12.3×9.2 μm）、400 mW 种子源上限及 850 nm 搬运 AOD（$\Delta x=16.2\,\mu\text{m}$、$N_{\text{res}}\le 11.5$）。

## 2. 五逻辑存储 Patch（$5 \times d=3 = 85$ 原子）与 6 逻辑位编码 Shor-21（$6 \times d=3 = 102$ 原子）物理下限

在 100 原子物理预算内，单个 $d=3$ 旋转表面码 patch 需要 **17 物理比特**（9 数据 + 8 辅助），**5 个独立存储 patch 共需 85 物理比特 $\le 100$ 原子**，仅能做独立存储或跨 patch Clifford 演示。

- **6 逻辑位半经典 Shor-21 物理资源下限更正**：
  - 对 $N=21, a=2$，工作寄存器需 5 个逻辑位，半经典相位估计至少还需 1 个可复用控制逻辑位，共 **6 个逻辑位**。
  - 按每块 $d=3$ patch 17 物理位计，**裸物理下限为 $6 \times 17 = 102$ 个物理位**（**已超过 100 原子规模**，且尚未计入跨 patch 路由辅助 patch、重排冗余位点与魔态制备工厂）。
  - 仓库新增 6 逻辑位逐轮综合征耦合混合引擎（`code/neutral_atom/layers/l5_circuit/shor/encoded_shor21.py` 与 `apparatus_bridge.py`），将 102 物理原子 Stim 综合征提取 + PyMatching 解码接入 **RB5000**（64×64 主阵列物理放置 6 块互不重叠完整 patch，共 102 存活原子）与 **70S-CE**（4×4=16 位点仅做噪声通道耦合对照，明确标出缺少 86 个物理位点）；同时明确标注非 Clifford 受控模乘算术运行在逻辑态矢量层，非 28,226 门全物理级 Stim 仿真。
- **独立五逻辑存储状态声明**：
  - 独立 5-patch 存储基准仍保持 `coupled_to_shor_circuit = False`、`shor_is_error_corrected = False`，不得与 6 逻辑位（102 物理原子）混合纠错 Shor-21 混淆。
- **独立存储验证结果**（上游输入：`configs/week2/d_70s_ce.json`；3 轮 60.0 μs；每基底 20,000 shots；`seed = 20261223`）：
  - **条件 CZ Pauli-twirl（无泄漏）**：单 patch 平均逻辑错误率 X/Z 均为 **1.00%**；5-patch 联合逻辑错误率 X 为 **4.91%**（981/20,000，Wilson 95%：4.61%–5.21%）、Z 为 **4.90%**（979/20,000，4.60%–5.20%）；等时长 5 裸原子联合错误率 X 为 **1.30%**、Z 为 **1.18%**。
  - **扩展通道（CZ + Raman 1Q + 相机翻转 + 泄漏去极化上界）**：单 patch 平均逻辑错误率 X **9.78%** / Z **9.46%**；5-patch 联合逻辑错误率 X **40.66%**（8,131/20,000，39.98%–41.34%）、Z **39.08%**（7,816/20,000，38.41%–39.76%）。
  - **结论**：当前 70S-CE 物理参数模型下，独立 5-patch 存储循环尚未相对裸原子产生逻辑收益。

## 3. Shor-21（N=21, a=2, work=5, control=11）资源口径与 L1–L5 边界

### 3.1 数学核对

- 模数 $N=21$，底数 $a=2$，乘法阶 $r=6$（$2^6 \equiv 1 \pmod{21}$，$2^3 \pm 1 = 7, 9 \Rightarrow \gcd(7,21)=7,\ \gcd(9,21)=3$）。
- 控制寄存器 11 比特按 MSB-first 排列，$k=0\dots 10$ 对应指数 $2^{10-k}$，11 级受控模乘因子为 `[16, 4, 16, 4, 16, 4, 16, 4, 16, 4, 2]`。
- 原生 1Q+CZ 逆 QFT（125 个 CZ）按“先 bit-reversal SWAP，再逆序受控相位与 H”执行，与 `np.fft.fft / sqrt(2048)` 交叉检验最大绝对误差 `1.603e-15`；经典后处理同时核对 `Fraction(y, 2048).limit_denominator(20)` 与全部欧几里得连分数渐近分数（$1 < q_k < 21$）及 $\gcd(a^{r/2}\pm 1, 21)$。

### 3.2 三套位数严格分离

| 路径 | 算法线路总位数 | Beauregard 编译器资源位数 | 实际态矢量模拟位数 | 实际执行说明 |
|---|---:|---:|---:|---|
| 理想 5+11 基准 (`ideal_5plus11`) | 16 (5+11) | 13 ($2n+3$) | 16 | 精确受控模乘置换 Oracle + 逐门原生 1Q+CZ 逆 QFT（125 CZ），不含 L1–L5 噪声 |
| 物理噪声 `qft_only` | 16 (5+11) | 13 ($2n+3$) | 11 | 延迟测量分支 + 11 位逆 QFT 逐门注噪 + L3 运输 / L4 / L5 相机，**不含模乘门噪声** |
| 物理噪声 `beauregard_gate_budget_surrogate` | 16 (5+11) | 13 ($2n+3$) | 11 | 延迟测量分支 + **13 位 Beauregard 编译门预算（28,351 CZ，98,106 1Q）聚合噪声代理**，**非** 16 位逐门执行 |

### 3.3 L1–L5 接入状态与全过程分母

- 默认复现配置（[shor21_5plus11.json](../configs/shor21_5plus11.json)）中：
  - **已进入 shot 判定**：`L3_transport`、`L4_single_qubit_gate`、`L4_two_qubit_gate`、`L5_readout`。
  - **未进入 shot 判定（显式标注，不以 1.0 掩盖）**：`L1_optics_and_control`（`indirect_upstream_only`）、`L2_preparation_and_loading`（默认 `not_connected`；支持显式 `--loading-mode bernoulli_from_l2 --reservoir-sites <M>` 接入）、`L3_rearrangement`（无 16 原子 Shor 专用重排求解器，默认 `not_connected`）、`L5_qec_memory`（独立存储基准，未耦合）。
- 每次尝试落入 10 个互斥终态桶之一（总和严格等于 `shots`）：`loading_insufficient`、`rearrangement_failed`、`transport_initially_unbound`、`transport_loss`、`gate_leakage`、`readout_loss`、`readout_error`、`gate_error`、`continued_fraction_failed`、`factor_recovered`。当 L2 或 L3 重排未接入时，`full_process_factor_success` 显式输出 `null`，仅报告 `conditional_factor_success`（分母=可读样本）与 `given_layout_factor_success`（分母=布局就绪尝试）。

## 4. 新目录可复现入口

### 4.1 环境与依赖

使用仓库根目录基于 Python 3.12 与 [requirements-lock.txt](../requirements-lock.txt) 构建的虚拟环境 `.venv`：

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -c requirements-lock.txt -e ".[test]"
```

### 4.2 一键复现命令（每次必须指向新目录）

```bash
# 1) 生成可复现的 L1–L5 上游 70S-CE 运行（或复用已有 run 目录）
.venv/bin/python -m neutral_atom validate \
  --config configs/week2/d_70s_ce.json \
  --out runs/shor21-physics-ce

# 2) 运行 Shor-21 (5+11) 全套审计（理想 5+11 + qft_only + beauregard_gate_budget_surrogate + 5-patch 逻辑存储）
.venv/bin/python scripts/run_shor21_5plus11_audit.py \
  --config configs/shor21_5plus11.json \
  --physics-run runs/shor21-physics-ce \
  --out runs/shor21-5plus11-audit \
  --shots 2000 \
  --qec-shots 20000 \
  --seed 20261223
```

### 4.3 结果目录结构与成功标准

```text
runs/shor21-5plus11-audit/
├── audit_input_config.json        # 输入配置快照
├── audit_report.json              # 机器可读全套审计汇总
├── audit_report.md                # 人类可读审计报告（含 L1–L5 接入表与 10 桶分母）
├── run.json                       # 环境与随机种子元数据
├── ideal_5plus11/                 # 16 位理想 5+11 基准（report.json, resource_estimate.json, L5/shor/*）
├── noisy_qft_only/                # 11 位逆 QFT 逐门噪声路径（L2/L3 重排显式未接入）
├── noisy_beauregard_surrogate/    # 13 位 Beauregard 门预算聚合代理路径（非 16 位逐门）
└── five_logical_memory/           # 独立 5-patch d=3 逻辑存储验证（summary.json + *.stim）
```

成功标准：
1. 理想 `5+11` 基准：`norm_error < 1e-11`、`fft_cross_check_max_abs_error < 1e-11`、直接分解率显著高于均匀随机猜测基线（5.37%）并恢复因子 `(3, 7)`。
2. 物理噪声路径：全部 10 桶终态计数之和严格等于 `shots`；未接入层均显式标注 `not_connected` 或 `indirect_upstream_only`；`resource_accounting` 明确区分 `16` / `13` / `11` 比特。
3. 五逻辑存储验证：`coupled_to_shor_circuit = False`、`shor_is_error_corrected = False`，同时给出条件与扩展噪声通道下 5-patch 联合逻辑错误率及 5 裸原子对照。
