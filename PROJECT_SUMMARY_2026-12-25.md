# 中微子八重简并项目总结（截至 2026-12-25）

- 项目：从三味中微子振荡出发，复现 Barger–Marfatia–Whisnant（BMV）2002 年论文 arXiv:hep-ph/0112119，并完成截至 2026-12 的进展综述、沿八重简并方向的原创理论研究与新理论计算程序。
- 项目集成分支：`integration` @ `c359dfbc4ee06b05df240fadb67a9ec17dbf7a14`；`main` 基线保持 `d59ef26fa5bb72e66f8d67397b6cbbb7ad52a908` 未改动。
- 公开复现仓库：[Nessie-peach/neutrino-eightfold-degeneracy-reproduction](https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction)，`main` @ `cb19a099c43cbc69b3f48445467a07f6a2ed4d91`。
- 文档定位：本文是 2026-12-25 项目总结的归档副本，聚焦本子仓库收录的论文复现之外的拓展内容。论文复现主仓库为 [Nessie-peach/neutrino-eightfold-degeneracy-reproduction](https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction)，本子仓库不包含其复现程序与复现报告。

## 1. 状态总览

| 成果 | 状态 | 入口文档/位置 | 关键结果 |
|---|---|---|---|
| BMV 2002 论文复现程序（历史常数、三类二重简并、八重简并、PREM） | 完成并审计（主仓库，本子仓库不包含） | [主复现仓库](https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction) | 24 点最大差 `1.264116×10⁻⁴`；九面板精确残差 `3.1297×10⁻¹⁴`；八解每支 2 解、最大残差 `1.2143×10⁻¹⁷`；58 点扫描最大 8 解 |
| 超出原文二阶式的 1–2 太阳–物质重求和（定稿规范 05） | 完成并审计；用户批准 | [derivation/05-approved-solar-resummation-spec.md](derivation/05-approved-solar-resummation-spec.md) | 200×200 网格最大差 `3.516621×10⁻⁴`（固定 δ）/ `3.669098×10⁻⁴`（连续 δ），`0/40000` 超 `5×10⁻⁴` |
| 截至 2026-12 的中微子振荡进展综述 | 完成并审计 | [review/neutrino-oscillation-status-2026-12.md](review/neutrino-oscillation-status-2026-12.md) | 9/9 来源 PDF 哈希核对；106/106 页码锚定数字通过；240 条引用、337 个页码引用、0 越界 |
| 原创理论文章：密度剖面 Magnus–Dyson 振荡矩展开（方向 A） | 完成并审计 | [theory-innovation/paper/manuscript.md](theory-innovation/paper/manuscript.md)、[附录表](theory-innovation/paper/appendix-tables.md) | `n=4` 对 PREM E2 最大差 `1.868×10⁻¹¹`（阈值 `10⁻⁶`）；`δA=0` 对 E1 最大差 `2.78×10⁻¹⁵`（阈值 `10⁻¹⁰`）；四分支 8 解残差 `6.10×10⁻¹⁴` |
| 新理论计算程序、验证与独立审计 | 完成 | [theory-innovation/code/profile_magnus.py](theory-innovation/code/profile_magnus.py)、[validation/verify_theory.py](theory-innovation/validation/verify_theory.py)、[audit/final_audit_report.md](theory-innovation/audit/final_audit_report.md) | 两次 tracked 复跑与独立实现逐字段一致；独立审计 PASS |
| 原文实验配置判据的概率层面复现 | 完成并推送到公开仓库 | 公开仓库 `numerical/validate_configuration.py`、`figures/fig5_configuration.svg` | 复现 Eq. (30)/Fig. 5 阈值、Table II 能量、Scenario A 第二测量判据；记录原文两处内部数值不一致 |
| 公开仓库 README 对照表与图片、缺失数据声明 | 完成 | [README](https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction/blob/main/README.md) | 顶部为“复现结果与论文结果对照”和 5 张 SVG；快速开始与结构置后；明确声明缺少实验数据无法复现实验能谱/事件率/探测器响应/系统误差/χ² 拟合 |

## 2. 原论文复现

### 2.1 目标与固定口径

- 目标论文：V. Barger, D. Marfatia, K. Whisnant, *Breaking Eight-fold Degeneracies in Neutrino CP Violation, Mixing, and Mass Hierarchy*, Phys. Rev. D 65, 073023 (2002), arXiv:hep-ph/0112119。
- 历史参数固定为：相位系数 `1.27`、物质系数 `1.52×10⁻⁴`、`Δm²₂₁ = 5×10⁻⁵ eV²`、`|Δm²₃₁| = 3×10⁻³ eV²`、`sin²2θ₁₂ = 0.8`、`q = sin²2θ₁₃ = 0.01`、`θ₂₃ = π/4` 等；不混入现代拟合先验。
- 常数密度口径：Table IV 平均电子密度 `η(L)`，`800–4000 km` 线性插值（`1290 km` 为 `1.5122409`）；精确参照为同一 `η(L)` 下的独立 3×3 厄米矩阵对角化。
- 原文位置按 arXiv:hep-ph/0112119 PDF 页码标注。

### 2.2 验收结果

| 检验 | 结果 |
|---|---|
| 原文解析式 Eqs. (9)–(16) 历史 24 点 | 最大绝对差 `1.264116367×10⁻⁴`（≤ `5×10⁻⁴`）；圆整配对残差 `5.455714×10⁻⁶` |
| 原文二阶式完整矩形 `Eν∈[0.5,20] GeV × L∈[100,4000] km` | 未达标：200×200 Table IV 最大 `2.542777×10⁻²`（固定四 δ）/ `2.622013×10⁻²`（连续 δ）；来源为 `αΔ≈0.51` 处二阶截断 |
| 三类二重简并九面板 | 最大精确残差 `3.129658×10⁻¹⁴`；曲线最大解析–精确差 `1.838369×10⁻⁴`（Lane 3 口径 `1.838643×10⁻⁴`） |
| 四分支八解见证（基准 B：`L=300 km, E=1 GeV, η=1.2844, sin²2θ₂₃=0.9, q=0.01, δ=0`） | 四支各 2 解、共 8 个不同精确解；最大精确残差 `1.214306×10⁻¹⁷`；解析模型残差 `2.6021×10⁻¹⁸` |
| 58 点参数扫描 | 最大不同物理解数 8；直方图 `{8:41, 6:9, 4:2, 2:6}`；最大精确残差 `2.767057×10⁻¹⁴`；无分支超过 2 解 |
| PREM 分层与 Table IV 校准 | 33 节点弦平均/Table IV 比值均值 `1.012092777`，有效 `Y_e = 0.494025855`，最大相对差 `2.516769×10⁻⁴`；400 与 1600 层概率差 `3.84×10⁻⁷`；1600 层与 DOP853 ODE 差 `1.76×10⁻⁷` |
| 解析式适用域（PREM） | Fig. 11 型最大差 `5.16767×10⁻⁴`（`L≤4000 km`）、`1.06792×10⁻³`（`4000–5000 km`）、`1.02517×10⁻²`（`>5000 km`） |

### 2.3 复现中发现的原文内部问题（未调参）

- **原文 Fig. 3a/3b 的印刷 IO 参数对与公式及精确对角化不一致**：Fig. 3a 精确/解析残差 `7.424×10⁻⁴ / 7.146×10⁻⁴`；Fig. 3b 为 `5.270×10⁻³ / 5.327×10⁻³`。实际伙伴位于其他 δ 处；其余 5 个带 δ 的印刷配对在圆整范围内一致，Fig. 4b/4c 原文未印伙伴 δ。
- **原文二阶公式完整矩形失效**：已排除数值实现错误；`eigh`、`expm` 与 RK45 ODE 交叉一致到 `≤1.0×10⁻¹³`，失效来源于低能长基线端的 `αΔ≈0.5` 二阶截断。随后由用户批准规范 05 的 1–2 重求和解决。
- **实验配置判据的两处内部数值不一致**（见 §3.5）：`Δ=3π/2` 在 `δm²₂₁=10⁻⁴` 时的 `0.06` 无法由 Eq. (30)/Fig. 5 复现；Table II 的 `L=2100, 2600 km` 两格与 Eq. (6) 相差约 `0.5%`。

### 2.4 公开复现仓库

- 仓库地址：<https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction>。
- 内容限定为原论文对应的复现程序、README、单位置图文件与 PREM 数据；不包含综述、原创理论稿、项目审计、提案等。
- 当前 `main` 提交链：`d5ee926`（初始复现程序）→ `7788628`（README 对照表与 4 张图）→ `ee03b13`（配置判据与 Fig. 5）→ `cb19a09`（README 顶部缺失实验数据声明）。
- README 结构：顶部“复现结果与论文结果对照”表格与图片（原文 Fig. 2–4、Fig. 5/Scenario A，以及规范 05 全矩形误差图），其下为快速开始、仓库结构、方法要点、输出文件、适用范围与限制、数据与文献。
- 运行：`uv run --isolated --no-project --with numpy --with scipy bash run_all.sh`，约 20–40 秒（含全部数值与配置判据阶段）。

## 3. 超出论文复现的拓展

### 3.1 1–2 太阳–物质重求和（规范 05）

- 背景：原文二阶式在完整矩形低能长基线端超阈值，用户通过决策批准选项 (a) 的 1–2 重求和。
- 方法：对 1–2 太阳–物质子块精确对角化，保留完整一阶 `s₁₃` 耦合（含 `O(α s₁₃)` 项与终态相位 `J± = exp(−i(λ±+h)Δ) 2Δ sinc((λ±−h)Δ/π)`）；不加入 `s₁₃²` 对角或二阶振幅修正。
- 验收（`Eν∈[0.5,20] GeV × L∈[100,4000] km`，200×200 Table IV，40000 格点）：
  - 固定四 δ 最大绝对概率差 `3.516621×10⁻⁴`；连续 δ 最大 `3.669098×10⁻⁴`；`0/40000` 超 `5×10⁻⁴`。
  - 400×400 加密：`3.517518×10⁻⁴` / `3.669853×10⁻⁴`；局部加密最坏点 `3.669836×10⁻⁴`，距阈值余量 `1.33×10⁻⁴`。
  - 相对误差（`P_exact≥10⁻³`）：固定 δ 最大 `6.093%`，连续 δ `5.119%`；`P_exact≥10⁻²` 为 `2.662%` / `2.443%`。
  - 独立 `c13` 保留变体交叉检查：`3.0749×10⁻⁴` / `3.2019×10⁻⁴`，同样 0 超阈值；官方验收以规范 05 为准。
- 极限检查：`s₁₃→0` 与精确解一致；`α→0` 残余 `≤4.01×10⁻⁵`；`A→0` 残差随 `q` 按 `s₁₃²` 缩放；`L→0` 概率趋于 0。`A→0`/`α→0` 的残余来自明确声明的 `O(s₁₃²)` 截断，未作为恒等式。
- 文件：[solar_resummation.py](numerical/solar_resummation.py)、[validate_resummation.py](numerical/validate_resummation.py)、[resummation 独立实现](resummation/README.md)、[resummation_validation.json](numerical/results/resummation_validation.json)。

### 3.2 截至 2026-12 的进展综述

- 文件：[neutrino-oscillation-status-2026-12.md](review/neutrino-oscillation-status-2026-12.md)。
- 数据边界：2026-12-19 检索日快照；来源包括 NuFIT 7.0（2612.27390v1）、Beccaria 等全球拟合（2612.18488v1）、JUNO 207.2 天（2609.37895v2）、Super-K/IceCube/ORCA 大气联合（2610.12208v2）、T2K+NOvA 联合（2510.19888v2）、Dolan 长基线综述（2612.18576v1）、NuFIT 6.0、DUNE 2025 规划与 BMV 2002，共 9 个 PDF。
- 主要内容：
  - 主导参数 θ₁₂、θ₁₃、Δm²₂₁、|Δm²₃ℓ| 已进入百分级精度；JUNO 将 θ₁₂、Δm²₂₁ 精度推进至 2.1%、1.1%，并结合 Daya Bay 约束测量 Δm²₃₁ 至约 1%。
  - 质量排序出现一致正常排序倾向，显著度依数据组合与校准约 2–4σ，未达 5σ；θ₂₃ 八分圆未定；δCP 结论条件依赖于质量排序，NO 下 CP 守恒仍相容，IO 下 CP 守恒被超过 3.8–4.4σ 排除。
  - 从 BMV 2002 的八重简并看：内禀 `(δ, θ13)` 简并已被反应堆 θ13 精确测量移除；符号与八分圆分支仍是当前核心未知，现代联合分析沿多基线、多能量、多通道方向推进。
  - 长基线系统误差瓶颈：当前远探测器总系统误差约 3.5%–5%，主要来自中微子–原子核相互作用模型；下一代实验目标 1%–3%。
- 核对：9/9 来源 PDF SHA-256 与 `pdfinfo` 页数一致；106/106 页码锚定数字通过；240 条引用、337 个页码引用、0 越界；BMV02 PDF 35 页。核对是页码锚定子串检查，不等于独立统计分析。
- 证据分级：第 9 节区分已确认结果、张力与未达发现倾向、推测与待检验陈述。

### 3.3 原创理论：密度剖面 Magnus–Dyson 振荡矩展开（方向 A）

- 文章：[manuscript.md](theory-innovation/paper/manuscript.md)，标题《强子—物质密度剖面中的三味中微子振荡：列平均精确解与 Magnus–Dyson 振荡矩展开》；附录表：[appendix-tables.md](theory-innovation/paper/appendix-tables.md)（表 A1–A6）；参考文献 25 条：[references.bib](theory-innovation/paper/references.bib)。
- 核心构造：
  - 以密度列平均 `\bar A` 处的完整三味常密度精确演化 `\bar S` 为零阶解，对剖面差值 `δA(s)` 建立 Magnus–Dyson 展开。
  - 一阶生成元由复傅里叶矩 `F_ij = ∫ δA(s) e^{iκs(λ_i−λ_j)} ds` 给出；二阶为嵌套交换子；高阶用 `Ω₁`–`Ω₄` 一阶微分递推。每个 `Ω_k` 保持反厄米，任意截断 `S_n = \bar S(1) exp(∑_{k≤n}Ω_k)` 数值上严格幺正。
  - 不对 `α`、`θ₁₃` 或平均物质势作小参数截断；`δA=0` 自动回到常密度三味精确解，可覆盖 JUNO MeV 能区与 DUNE/T2HK GeV 能区。
- 冻结配置（config SHA `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`；镜像 `883ac36d…`）：
  - NuFIT-7.0 Table 2 `with ATM-IC23`；NO/IO 最佳拟合及 IO 转换 `Δm²₃₁ = Δm²₃₂ + Δm²₂₁ = −2.45162×10⁻³ eV²`。
  - 新理论独立常数：`phase_coeff=1.267`、`matter_coeff=1.52×10⁻⁴`、`Y_e=0.5`（与历史复现数值相同但为独立配置）。
  - 网格：DUNE `L=1300 km, E=0.5–5 GeV, 91 点`；T2HK `295 km, 0.1–1.5 GeV, 71 点`；JUNO `52.5 km, 2–8 MeV, 61 点`；全部 NO/IO 与 ν/ν̄，九通道。
  - E1：列平均常密度精确对角化参照；E2：PREM 弦剖面 6400 层分段精确传播；`δA=0` 对 E1 验收 ≤ `10⁻¹⁰`，PREM 剖面模式 `n=4` 对 E2 验收 ≤ `10⁻⁶`；DUNE 的 E1–E2 差作为真实剖面物理效应单列。
- 验收数字：
  - 全网格九通道 `n=4` 对 E2 最大绝对差 `1.868×10⁻¹¹`（阈值 `10⁻⁶`，余量约 5 个数量级）；canonical 独立实现最大 `1.54×10⁻¹¹`；各实验 `1.868/1.532/1.128×10⁻¹¹`。
  - `δA=0` 常密度模式对 E1 最大差 `2.78×10⁻¹⁵`（阈值 `10⁻¹⁰`）；幺正性最大 `4.441×10⁻¹⁵`，`Ω` 反厄米误差 `0.0`。
  - 相对误差（`P_exact≥10⁻³`）最大 `4.862×10⁻¹⁰`；DUNE E1–E2 剖面物理效应最大 `4.145×10⁻³`，T2HK/JUNO 顶层恒密度弦 `10⁻¹¹` 量级差异属于数值舍入。
  - 标准极限：`δA=0` 对 E1 `0.0`；`A→0` 对 E1 `0.0`；`α→0` 对 E2 `6.556×10⁻¹²`；`s₁₃→0` 对同一 `θ₁₃=0` 的 E2 一致至 `1.521×10⁻¹²`，同时非零太阳项 `P_μe=6.3277×10⁻³`；`L=10⁻⁶ km` 与单位阵概率差 `1.33×10⁻¹⁵`。
  - `O(λ^{n+1})` 缩放：合成 6400 层剖面 `n=1–4` 拟合斜率 `1.9999 / 3.0545 / 4.0017 / 5.0502`（预期 2/3/4/5）。
  - PREM 层收敛（DUNE 91 点）：`800→1600: 4.3512×10⁻⁶`、`1600→3200: 1.9014×10⁻⁶`、`3200→6400: 4.0813×10⁻⁷`；1600 层不足 `10⁻⁶`，6400 层满足。
  - 四分支简并移动（历史见证 B、合成 20 层剖面、另用历史常数）：`λ=1` 四支各 2 解共 8 解，最大残差 `6.103×10⁻¹⁴`；最大位移 `|Δq|=2.448×10⁻⁶`、`|Δδ|=2.975×10⁻³ rad`；线性响应残差 `≤2.095×10⁻⁹`（q）/ `≤6.013×10⁻⁷`（δ）。
- 常密度对照与同机计时（@quartz，run `0b74cfec` / commit `8c5160e`）：DUNE/T2HK/JUNO 最大 `|ΔP|`（对 E1）：
  - DMP 零阶 `2.384×10⁻⁴ / 2.551×10⁻⁵ / 5.825×10⁻⁷`；DMP W1（非幺正变体）`7.073×10⁻⁶ / 1.873×10⁻⁷ / 6.452×10⁻¹¹`。
  - NuFast N0 `4.002×10⁻⁶ / 9.303×10⁻⁸ / 7.099×10⁻¹¹`；N1 `3.122×10⁻¹¹ / 1.554×10⁻¹⁴ / 5.557×10⁻¹⁴`；N2 `4.330×10⁻¹⁵ / 3.553×10⁻¹⁵ / 4.030×10⁻¹⁴`。
  - C++/Fortran 同机中位时间（DUNE）：DMP 零阶/一阶 `132.79 / 141.70 ns`；NuFast C++ N0/N1/N2 `29.70 / 23.46 / 25.78 ns`，Fortran `34.64 / 29.38 / 32.00 ns`（Apple clang 21.0.0、GNU Fortran 16.2.0，`-O3 -march=native`）。新理论 Magnus `n=4` 当前只有 Python/NumPy 参考实现，DUNE/T2HK/JUNO 传播中位 `322.851 / 325.448 / 322.015 ms`（profile 另计 `1.389 / 1.354 / 1.638 ms`），不能与编译版纳秒计时当作算法固有速度比较。
- 审计与复现：@prism 的 [final_audit_report.md](theory-innovation/audit/final_audit_report.md) 与 [independent_audit_summary.md](theory-innovation/audit/independent_audit_summary.md) 全部 PASS；主干 tracked 复跑 `fc653317`、独立 tracked 复跑 `1bdc3952`、独立审计 `run_independent_audit.py` 与 canonical 主干 `f5e6800`/`d9797f0` 一致；配置 SHA 与 PREM 数据 SHA 均核对。
- 文件：[PROPOSAL.md](theory-innovation/PROPOSAL.md)、[derivation/01-magnus-dyson-moment-derivation.md](theory-innovation/derivation/01-magnus-dyson-moment-derivation.md)、[code/profile_magnus.py](theory-innovation/code/profile_magnus.py)、[validation/verify_theory.py](theory-innovation/validation/verify_theory.py)、[independent-check/README.md](theory-innovation/independent-check/README.md)。

### 3.4 新理论计算程序的现状与边界

- 已提供：冻结配置读取、常密度 E1 精确解、PREM 弦剖面 E2 分层精确传播、九通道 Magnus–Dyson 概率、幺正性与反厄米误差、`n=1–4` 缩放、四分支简并移动、PREM 层收敛、DMP/NuFast 对照与计时。
- 适用域：三味活性中微子、标准带电流物质势、给定 PREM 弦几何与 `Y_e=0.5`、超相对论传播；`n=4` 对 DUNE 1300 km 弦（`η₁≈0.080`）达到 `10⁻¹¹`；T2HK/JUNO 位于顶层恒密度区。其他基线、能量或剖面需要重新验收。
- 未提供：新理论的编译版 C++/Fortran 实现；`O(s₁₃²)` 或更高阶物质势修正；超出冻结网格/配置的扫描；实验事件率、探测器响应与实验拟合接口。
- 冻结后未加入 `O(s₁₃²)`、未改动历史复现常数或新理论冻结参数。

### 3.5 原文实验配置判据的概率层面复现（公开仓库扩展）

- 目标：补齐原 README 中标为“未覆盖”的原文 Section III 配置判据，使用原论文参数，不引入现代拟合先验。
- 实现（公开仓库）：
  - `numerical/validate_configuration.py`：Eq. (30) `x > 2 y g/(f−f̄)`（`Δ=(n−1/2)π`）阈值、Fig. 5 曲线、Table II `Δ=π/2` 能量、Scenario A 第二测量 `Δ₂=π` 分离。
  - `numerical/make_configuration_figure.py`：生成 `figures/fig5_configuration.svg`（左：Eq. (30)/Fig. 5 阈值曲线；右：`Δ₂=π` 的解析与精确概率）。
  - 已接入公开仓库 `run_all.sh`；公开仓库 README 对照表更新了对应行、图注与限制说明。
- 验收数字（口径：Table IV `η(L)` 线性插值，`sin²2θ₁₂=0.8`、`sin²2θ₂₃=1`）：
  - `L=1290 km`：`q_min = 0.009346`（`δm²₂₁=5×10⁻⁵`）/ `0.037383`（`10⁻⁴`），对应原文 `>0.01 / >0.04`。
  - `L=2600 km`：`0.001816 / 0.007262`，对应原文 `0.002 / 0.008`。
  - `q=0.01` 所需 `L_min = 1258.8 km`（`5×10⁻⁵`）与 `2259.1 km`（`10⁻⁴`），支持原文 `1290 km` 仅勉强足够及 `10⁻⁴` 时需 `>2000 km`。
  - `Δ=3π/2`：Eq. (30) 最小 `q_min=0.241703`（`L=3066.85 km`，`5×10⁻⁵`），与原文约 `0.25` 一致；按 Fig. 5 纵轴缩放到 `10⁻⁴` 得 `0.966812`，与原文 p.16 文字 `0.06` 不一致（原文该页 `δm²₃₂` 按上下文应指 `δm²₂₁`）。
  - Table II `Δ=π/2`：7 格中 5 格与 Eq. (6) 符合到两位小数；`L=2100、2600 km` 两格分别高 `0.0264、0.0336 GeV`（约 `0.5%`）。
  - Scenario A `Δ₂=π`：`δ=π/4` 与 `3π/4` 第一测量解析差 `1.73×10⁻¹⁸`（精确 `7.23×10⁻⁵`）；第二测量解析分离 `2.702×10⁻³`（精确 `2.787×10⁻³`）；解析式 `δ↔2π−δ` 对称性最大差 `2.6×10⁻¹⁸`。
- 验证：公开仓库 `run_all.sh` 通过（约 21 秒）；独立公式/精确对角化复核通过；变更已推送到 `ee03b13`。

### 3.6 公开仓库文档与缺失实验数据声明

- README 顶部对照表包含原文位置、论文说法、本仓库复现结果与对照结论；包含 Fig. 2–4、Fig. 5/Scenario A、规范 05 残差图共 5 张 SVG。
- 顶部明确声明：**“由于缺少实验数据，因此无法复现实验能谱、事件率、探测器响应、系统误差与 χ² 拟合。”**
- 背景与检索结论：原文只给概率层面判据，未提供束流通量、截面、探测器响应与协方差输入；本轮检索找到的公开产物（DUNE TDR 近似模拟配置与通量、DUNE-PRISM 通量、GLoBES-EFT、MINERvA 开放模拟数据/响应替代模型、MicroBooNE 公开数据等）来自其他实验或属于简化模拟输入，没有与 BMV 2002 年 1290–2000 km 超束配置直接对应的公开事件级数据集。T2K/NOvA 最新振荡论文中未找到事件级数据与协方差发布链接；这些实验基线（295/810 km）与配置也不同。
- 若将来做实验级扩展，需要：束流味道/能谱/归一化与曝光、ν/ν̄ 截面与核效应、探测器效率/分辨率/粒子鉴别及误判率、本底、系统误差协方差与统计/`χ²` 口径，以及真实实验数据或明确声明的模拟假设。

## 4. 现有局限性汇总

1. **概率层面复现**：主验收针对固定历史参数、Table IV 常密度平均与指定矩形；不适用于现代全球拟合先验、任意 `q`/`θ₂₃`/密度或事件级实验分析。
2. **近似截断**：规范 05 仅包含一阶 `s₁₃` 耦合，不含 `s₁₃²` 或更高阶；`A→0`/`α→0` 的残差是明确的截断项。原文二阶式在完整矩形失效，历史对照保留但未作为通过项。
3. **PREM 与常密度**：主验收参照使用 Table IV 平均密度；PREM 分层在 `L≳4000–5000 km` 时与常密度差异达到 `10⁻³–10⁻²`；`Y_e≈0.494` 为校准值，使用 `Y_e=0.5` 有可测修正。
4. **原文印刷/内部不一致**：Fig. 3a/3b 配对、`Δ=3π/2` 的 `0.06`、Table II 两格、p.16 `δm²₃₂` 均如实记录，未调参或改写原文数值。
5. **方向 A 的边界**：只验证冻结配置与网格；`n=4` 的残差为 `10⁻¹¹` 量级，PREM 6400 层已达到层收敛，但 1600 层不足；四分支移动使用合成 20 层剖面与历史常数，未做实验 `χ²` 拟合；无编译版新理论实现。
6. **综述边界**：2026-12-19 检索快照；数字核对为页码锚定子串检查，非独立统计再分析；质量排序等结论保持条件性描述。
7. **公开仓库与 Artifacts 的区别**：公开仓库只放论文复现程序、README 与图；综述、原创理论、审计、计划、项目总结等只保存在项目 Artifacts/集成分支中。本总结文档位于 Artifacts，不进入公开仓库。

## 5. 复现与验证入口

### 5.1 公开复现仓库

```bash
git clone https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction.git
cd neutrino-eightfold-degeneracy-reproduction
uv run --isolated --no-project --with numpy --with scipy bash run_all.sh
```

### 5.2 项目集成分支

在 `integration` 的 clean checkout 中执行：

```bash
git status --porcelain --untracked-files=no   # 应为空
git rev-parse --abbrev-ref HEAD               # 应为 integration
uv run --isolated --no-project --with numpy --with scipy python literature/2026-10-14/neutrino-degeneracy/integration_check.py
```

`integration_check.py` 在隔离展开的 `git archive HEAD` 上依次运行复现、规范 05、回归、扫描、独立重求和变体、对照基准、审计与综述校验，核对验收数字和受跟踪文件；需要 `uv`、Python 3、`numpy`、`scipy`、`pdftotext`、`pdfinfo` 与网络。历史 BMV 数值阶段按设计返回非零（原文二阶式不满足完整矩形 `5×10⁻⁴`），其余阶段继续并完成。

新理论方向 A 单独重跑：

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/validation/verify_theory.py
```

独立审计重跑命令见 [theory-innovation/audit/final_audit_report.md](theory-innovation/audit/final_audit_report.md) §7。

## 6. 重要文件索引

| 路径 | 内容 |
|---|---|
| [README.md](README.md) | 本子仓库总入口与运行命令 |
| [EXTENSIONS_OVERVIEW.md](EXTENSIONS_OVERVIEW.md) | 拓展内容简要介绍 |
| [derivation/](derivation/README.md) | 规范 05 推导、决策记录、定稿规范与极限校验 |
| [numerical/](numerical/README.md) | 规范 05 实现、共享 BMV/PREM 核心与全网格结果、残差图 |
| [resummation/](resummation/README.md) | 独立 `c13` 保留重求和变体与相对误差分层 |
| [review/neutrino-oscillation-status-2026-12.md](review/neutrino-oscillation-status-2026-12.md) | 截至 2026-12 的三味振荡进展综述 |
| [audit/](audit/README.md) | 规范 05 独立审计脚本、结果、残差图 |
| [theory-innovation/README.md](theory-innovation/README.md) | 方向 A 冻结配置、目录接口、验证结果与运行方式 |
| [theory-innovation/paper/manuscript.md](theory-innovation/paper/manuscript.md) | 原创理论文章主稿 |
| [theory-innovation/paper/appendix-tables.md](theory-innovation/paper/appendix-tables.md) | 方向 A 表 A1–A6 |
| [theory-innovation/audit/final_audit_report.md](theory-innovation/audit/final_audit_report.md) | 方向 A 最终独立审计报告 |
| [theory-innovation/independent-check/README.md](theory-innovation/independent-check/README.md) | DMP/NuFast 独立对照与同机计时 |
| <https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction> | 公开复现程序主仓库（代码、README、5 张 SVG 与配置判据复现） |

## 7. 关键外部文献与数据

- V. Barger, D. Marfatia, K. Whisnant, *Breaking Eight-fold Degeneracies in Neutrino CP Violation, Mixing, and Mass Hierarchy*, Phys. Rev. D 65, 073023 (2002), arXiv:hep-ph/0112119。
- P. B. Denton, H. Minakata, S. J. Parke, *Compact perturbative expressions for neutrino oscillations in matter*, JHEP 06 (2016) 051, arXiv:1604.08167（DMP 2016）。
- P. B. Denton, S. J. Parke, *Fast and accurate algorithm for calculating long-baseline neutrino oscillation probabilities with matter effects: NuFast*, Phys. Rev. D 110, 073005 (2024), arXiv:2405.02400。
- I. Esteban et al., *NuFit 7.0: global analysis of three-flavor neutrino oscillations: robustness or fragility of the mass ordering determination*, arXiv:2612.27390v1 (2026-12-16)（方向 A 冻结拟合输入）。
- PREM 数据：A. M. Dziewonski, D. L. Anderson, Phys. Earth Planet. Inter. 25 (1981) 297–356；项目使用 ObsPy 提交 `92fd0283a2a4af909d072afc774d45663187ed0c` 的 `prem.nd`，SHA-256 `efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45`。
