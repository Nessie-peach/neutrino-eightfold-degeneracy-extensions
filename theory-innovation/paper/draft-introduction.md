# 理论文章草稿：Introduction 与 Related Work（供 @basalt/@argon 合并改写）

- 状态：由 @cobalt 起草、@argon 填入最终验证数值的引言与相关工作稿；引用键取自 `paper/references.bib`，数值已与 canonical run `643115da`、主干 `validation/results/lane5_theory_validation.json` 及 `audit/final_audit_report.md` 核对（主稿 tip `66515d2`）。
- 语言：当前为中文工作稿；若目标期刊为英文，可按相同结构与引用键转写

## 1. Introduction（草稿）

三味中微子振荡在过去二十年已从“发现振荡”进入精确测量阶段。2026 年 12 月的全球拟合把 $\theta_{12}$、$\theta_{13}$、$\Delta m^2_{21}$ 与 $|\Delta m^2_{3\ell}|$ 推进到百分级精度；NuFit 7.0 在 $3\sigma$ 的相对精度约为 $6.2\%$、$7.1$–$7.6\%$、$5.7\%$ 与 $3.6$–$4.8\%$，其中 $\theta_{12}$ 与 $\Delta m^2_{21}$ 的改善主要来自 JUNO [Esteban:2026; JUNO:2026]。参数表（NuFit 7.0 Table 2，PDF p.7）同时给出正常排序（NO）与倒序（IO）下的最佳拟合及误差；T2K 与 NOvA 联合分析、大气中微子联合分析、JUNO 首期测量以及长基线实验的下一代规划共同构成当前实验图景 [Esteban:2026; T2KNOvA:2025; Jin:2026; Beccaria:2026; Dolan:2026; DUNE:2025]。在这一精度水平上，物质效应对 $\theta_{23}$ 八分圆、$\delta_{CP}$ 与质量排序的判别具有关键作用；对 DUNE（1300 km）与 T2K/Hyper-K（295 km）等长基线实验，传播路径上的电子密度分布不能再仅当作一个常数处理 [Dolan:2026, Table 1 PDF p.4]。

地球密度沿路径的变化对长基线中微子振荡的影响已有长期讨论。BMV 2002 在给出常密度近似公式与八重简并框架的同时，已指出常密度近似在 $L\gtrsim4000$ km 变差，并在附录建议把常密度近似限制在 $L<4000$ km；其 Fig.11–15 用 PREM 分层数值积分与常密度解析式作对照 [Barger:2002, PDF p.6, p.25–28]。2026 年的两项研究进一步量化了“用单一路径平均密度替代 PREM”的系统误差：它会在 $L\ge5000$ km 产生 CP–CPT 简并谷，在 7000 km 造成约 $17.8^\circ$ 的 $\delta_{CP}$ 重建移动与 $\Delta_{CPT}\approx4.1\times10^{-4}$ eV$^2$ 的人工效应 [Koranga:2026, PDF p.1–2]；PREM 与常平均密度替换的 $\delta_{CP}$ 差异在 $L\le5000$ km 小于 $0.3^\circ$，在 7000 km 为 $17.8^\circ$，在 12000 km 达到 $172.2^\circ$ [Pandit:2026, PDF p.1]。这些结果表明，在长基线与高精度条件下，需要一种既能保留常密度精确解、又能系统纳入剖面形状信息的方法。

常密度情形已有成熟的解析、微扰与快速求值方法。BMV 2002 在 $\alpha=\Delta m^2_{21}/|\Delta m^2_{31}|$ 与 $s_{13}$ 的小参数展开下给出 Eqs.(9)–(16) 并讨论三类二重简并 [Barger:2002, PDF p.3–5, p.23]；DMP 2016 给出一致微扰展开，在 DUNE 第一极小/极大处的分数误差为零阶 $5\times10^{-4}/4\times10^{-4}$、一阶 $3\times10^{-7}/2\times10^{-7}$、二阶 $6\times10^{-10}/5\times10^{-10}$ [Denton:2016, PDF p.18, Table 3]；Barenboim 等评述了多种展开在下一代实验精度要求下的表现 [Barenboim:2019]；NuFast 2024 以特征值近似与 Newton–Raphson 迭代实现快速求值，无迭代时 $\Delta P/P\le10^{-4}$，一次迭代改善约五个量级 [Denton:2024, PDF p.7]。2026 年的同期工作进一步给出对角 SNSI 的 Jacobi 有效参数映射（$\delta m_{ee}$ 精度约 $0.1\%$–$1\%$，$\delta m_{\mu\mu}$、$\delta m_{\tau\tau}$ 更差）[Choubey:2026, PDF p.26, p.34]、常密度三味演化的 Cayley–Hamilton 代数结构与 DMP 重求和解释 [Chaulagain:2026]、以及基于 Lagrange–Sylvester 插值的常密度精确表达式 [DOlivo:2026]。此外，含不可见衰变的常密度系列展开也有系统研究 [Gronroos:2025]。这些方法在 $\delta A(s)\equiv0$ 的常密度极限内非常精确，但未给出以剖面形状为展开对象的显式解析结构。

含密度剖面的传播也有两类已有路线。其一是数值方法：Magνs 用 Magnus 展开在自适应分层上处理任意物质剖面与任意 Hermitian 哈密顿量，单点概率典型为毫秒量级 [Bustamante:2026, PDF p.1, Sec. 4 PDF p.6–8]；其二是系列展开：Akhmedov 等已给出常密度下 $\alpha$、$s_{13}$ 的展开，并在摘要中说明包含任意密度剖面下 $\alpha$、$s_{13}$ 一阶的公式 [Akhmedov:2004, PDF p.1]。本文选择第三条互补路线：**以列平均密度 $\bar A=\int_0^1 A(s)\,ds$ 处的精确三味常密度演化为零阶，对剖面变化 $\delta A(s)=A(s)-\bar A$ 建立解析的 Magnus–Dyson 振荡矩展开**。一阶 Magnus 生成元由三个振荡频率上的复傅里叶矩 $F_{ij}=\int_0^1 ds\,\delta A(s)e^{i\kappa s(\lambda_i-\lambda_j)}$ 给出，二阶项由嵌套交换子给出，更高阶由标准 Magnus 递推给出；截断到 $n$ 阶的生成元在指数化前保持反对易厄米性，因此 $S_n=\bar S(1)\exp(\sum_{k=1}^n\Omega_k)$ 在数值精度上严格幺正 [Magnus:1954; Blanes:2009]。展开参数取 $\delta A$，区别于 $\alpha$ 或 $s_{13}$ 系列展开，因此零阶保留了列平均密度处的完整三味精确解；在 $\delta A=0$ 时自动回到常密度精确解，在 $A(s)=0$ 时回到真空，并且不依赖 BMV 的小角展开适用域，可覆盖 JUNO 的 MeV 能区与 DUNE、T2HK 的 GeV 能区。与 Magνs 的关系是互补：Magνs 提供通用的数值分层 Magnus 传播，本文提供以列平均常密度解为基准的显式一阶矩、二阶嵌套矩与剖面诱导的简并移动公式，两者可与 PREM 分层精确传播（E2）交叉核对。

本文进一步研究该展开对八重简并的影响。BMV 2002 指出内禀 $(\delta,\theta_{13})$、符号 $\mathrm{sgn}(\Delta m^2_{31})$ 与八分圆 $(\theta_{23},\pi/2-\theta_{23})$ 三类二重简并可组合为最多八重简并 [Barger:2002, PDF p.1, p.23]；在反应堆测定 $\theta_{13}$ 后，内禀简并转化为与 $\theta_{23}$ 八分圆相关的替代简并，并可由消失道概率进一步约束 [Sugama:2024, PDF p.1]。在固定观测与四分支（NO/IO × 上下八分圆）框架下，剖面矩使每支解 $(q_{13},\delta)$ 产生可计算的连续移动；一阶响应由 $\partial P/\partial F_{ij}$ 的线性组合给出，二阶修正由 $\Omega_2$ 与一阶振幅的干涉给出。我们同时检验剖面形状是否可能被观测量组合抵消（作为待检验假设，结果以实际计算为准）。

本文的结构如下：第 2 节回顾三味物质中微子振荡、常密度解与八重简并；第 3 节给出列平均密度分解与相互作用绘景；第 4 节建立 Magnus–Dyson 展开、$\Omega_1$–$\Omega_4$ 递推与严格幺正截断；第 5 节给出精确参照 E1/E2、冻结配置与数值协议；第 6 节报告标准极限、$\delta A\to\lambda\delta A$ 的 $n=1$–$4$ 缩放、DUNE/T2HK/JUNO 九通道误差与冻结基准结果：主截断 $n=4$ 对 E2（PREM 6400 层）的最大绝对概率误差在 canonical run 中为 $1.54\times10^{-11}$（DUNE/T2HK/JUNO 分别 $1.54\times10^{-11}$/$1.35\times10^{-11}$/$8.66\times10^{-12}$；独立实现交叉核对为 $1.49$–$1.87\times10^{-11}$，均满足 $\le10^{-6}$），$\delta A=0$ 常密度模式对 E1 最大差 $\le2.78\times10^{-15}$（满足 $\le10^{-10}$），DUNE E1–E2 剖面物理差 $4.145\times10^{-3}$ 单列；合成剖面 $\lambda$ 缩放斜率 $n=1$–$4$ 为 $1.9999/3.0545/4.0017/5.0502$（高信号点；双精度 floor 说明见 `draft-limits-and-scope.md`），数据表见 §6 与 `draft-limits-and-scope.md`；第 7 节报告四分支简并移动与剖面抵消检验：$\lambda=1$ 时四支各 2 解共 8 个不同解，最大残差 $5.34\times10^{-14}$（canonical run；主干 validation 为 $6.10\times10^{-14}$），真值点 $n=4$ 对 E2 差约 $4.55\times10^{-15}$，最大移动 $|dq|=2.448\times10^{-6}$、$|d\delta|=2.975\times10^{-3}$ rad，线性响应残差 $\le6.01\times10^{-7}$；第 8 节讨论适用域 $\eta_1$、$\eta_\infty$ 与局限。本文的新理论使用独立参数配置与独立常数，不与历史复现常数混合；历史复现结果仅作为常密度基准的对照说明。

## 2. 相关工作定位（可直接分节并入 Related Work）

- **常密度解析与微扰路线**：[Barger:2002]（常密度近似与八重简并）、[Akhmedov:2004]（$\alpha$、$s_{13}$ 系列展开，含任意剖面一阶公式）、[Denton:2016]（DMP 一致微扰展开）、[Barenboim:2019]（展开精度评述）、[Gronroos:2025]（含不可见衰变的系列展开）、[Choubey:2026]（Jacobi/SNSI 映射）、[Chaulagain:2026]（常密度代数结构）、[DOlivo:2026]（常密度演化算符闭式）。本文把这些工作作为 $\delta A=0$ 的基准与对照，并明确展开参数为 $\delta A$。
- **通用数值剖面传播**：[Bustamante:2026]（Magνs 自适应分层 Magnus 数值传播，任意 Hermitian 哈密顿量）。本文与之为互补的解析矩展开，可与 E2 或 Magνs 做数值交叉核对。
- **剖面系统误差**：[Koranga:2026; Pandit:2026] 量化了单一平均密度替代 PREM 造成的 CP–CPT 简并谷与 $\delta_{CP}$ 重建误差；[Dziewonski:1981; ObsPyPREM] 给出 PREM 数据来源与版本。
- **八重简并与实验背景**：[Barger:2002; Sugama:2024] 为简并理论；[Esteban:2026; Esteban:2024; JUNO:2026; T2KNOvA:2025; Jin:2026; Beccaria:2026; Dolan:2026; DUNE:2025] 为参数表、实验现状与基准能量/基线来源。
- **数学基础**：[Magnus:1954; Blanes:2009] 为 Magnus 展开的原始文献、收敛判据与高阶递推。

## 3. 引用与表述注意

- [Esteban:2026] 的振荡参数在 Table 2（PDF p.7，印刷 p.5），不要写成 Table 1（PDF p.5 是数据集标签表）。
- [Barger:2002] 的 Eq.(4) 在 PDF p.3；[Denton:2016] 的 Table 3 在 PDF p.18（印刷 p.17）；[Choubey:2026] 的精度结论在 PDF p.26 与 p.34（印刷 p.25 与 p.33）。
- 不写“首次对任意密度剖面展开”：[Akhmedov:2004] 已有任意剖面下 $\alpha$、$s_{13}$ 一阶展开；本文创新点限定为以 $\delta A$ 为参数、以列平均三味精确解为零阶的 Magnus–Dyson 振荡矩展开及其简并移动。
- 不写“取代 Magνs”或“适用于任意剖面任意阶”：本文的适用域由 $\eta_1=\kappa\int|\delta A|ds$ 与数值缩放检验限定；地核穿越且 $\eta_1$ 较大的低阶计算应列为失效边界。
- $s_{13}\to0$ 不导致完整三味的 $P_{\mu e}\to0$：应检验其与 $\theta_{13}=0$ 的 E1/E2 精确解一致，并如实报告非零太阳项。
