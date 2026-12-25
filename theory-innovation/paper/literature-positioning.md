# Lane 5 理论文章：文献定位、引用核验与写作提纲

- 状态：Lane 5 方向 A 理论文章支持文档（文献定位、写作与审阅）
- 维护：@cobalt，供 @basalt（理论文章主笔）与 @argon（推导复核/共同撰写）使用
- 基准：`integration` @ `0df3efd`；冻结设置见 Director #395 与 `theory-innovation/PROPOSAL.md`
- 核验日期：2026-12-19

**页码约定**：本文件所有“PDF p.X”均按所引 PDF 文件的物理页从标题页起计为第 1 页；若与印刷页码不同，括注“印刷 p.Y”。arXiv 版本号与日期按核验日 arXiv 页面与下载 PDF 记录。所有条目均经本地 PDF 文本提取核对；未核对的内容不列入。

---

## 1. 理论定位摘要

方向 A 的文章应当清楚地回答三个问题：现有常密度方法已经做到什么；含密度剖面的现有方法已经做到什么；本工作给出的“以列平均常密度精确解为基准的 Magnus–Dyson 振荡矩展开”补上了哪个空白。

截至 2026 年 12 月，三味中微子振荡的常密度解析与数值方法已有较高成熟度：Barger–Marfatia–Whisnant（BMV）2002 给出常密度近似公式并系统讨论三类二重简并 [Barger:2002]；DMP 2016 给出一致微扰展开，DUNE 第一极小/极大处的分数误差在零阶约 $5\times10^{-4}/4\times10^{-4}$、一阶约 $3\times10^{-7}/2\times10^{-7}$、二阶约 $6\times10^{-10}/5\times10^{-10}$ [Denton:2016, PDF p.18, Table 3]；NuFast 2024 以特征值近似加 Newton–Raphson 迭代给出快速算法，无迭代时 $\Delta P/P\le 10^{-4}$，一次迭代改善约五个量级 [Denton:2024, PDF p.7]；2026 年的工作进一步给出对角 SNSI 的 Jacobi 有效参数映射 [Choubey:2026]、Cayley–Hamilton 常密度代数结构与 DMP 重求和 [Chaulagain:2026]、基于演化算符 Lagrange–Sylvester 插值的常密度精确表达式 [DOlivo:2026]。

另一方面，真实地球密度沿路径变化。BMV 2002 的 Appendix A 已指出常密度近似在 $L$ 超过约 4000 km 后变差，并建议把常密度近似限制在 $L<4000$ km [Barger:2002, PDF p.6, p.27]；其 Fig.11–15 用 PREM 分层数值积分对照常密度解析式。2026 年关于密度剖面的系统误差研究进一步表明：把 PREM 剖面替换为单一弦平均密度，会在 $L\ge 5000$ km 产生 CP–CPT 简并谷，并在 7000 km 产生约 $17.8^\circ$ 的 $\delta_{CP}$ 重建移动与 $\Delta_{CPT}\approx 4.1\times10^{-4}$ eV$^2$ 的人工效应 [Koranga:2026, PDF p.1–2]；PREM 与常平均密度替换在 $L\le 5000$ km 的 $\delta_{CP}$ 误差小于 $0.3^\circ$，在 7000 km 为 $17.8^\circ$，在 12000 km 为 $172.2^\circ$ [Pandit:2026, PDF p.1]。数值上，Magνs 2026 用 Magnus 展开在自适应分层上处理任意 Hermitian 哈密顿量与任意物质剖面，单点概率约毫秒量级 [Bustamante:2026, PDF p.1, Sec. 4 PDF p.6–8]。

本工作的定位建议表述为：**在保留列平均密度处三味常密度精确演化 $\bar S(1)$ 的前提下，对剖面变化 $\delta A(s)=A(s)-\bar A$ 建立解析的 Magnus–Dyson 振荡矩展开**；一阶项由三个振荡频率上的复傅里叶矩 $F_{ij}$ 给出，二阶项由嵌套交换子给出，任意阶由标准 Magnus 递推给出，截断指数化后严格保持幺正性；由此得到剖面形状进入概率的显式低阶解析结构、$O(\lambda^{n+1})$ 截断误差控制，以及四分支八重简并解随剖面矩的连续移动。这一路线与已有工作的区分需要明确写出：

- 相对 BMV 2002：保留其常密度公式与八重简并框架作为 $\delta A=0$ 的基准，把“单一平均密度”推进到显式的剖面矩展开；其常密度近似作为 $\delta A=0$ 的特例保留 [Barger:2002]。
- 相对 Akhmedov 等 2004：该文给出常密度下 $\alpha$、$s_{13}$ 的系列展开，并在摘要中说明包含任意密度剖面下 $\alpha$、$s_{13}$ 一阶的展开公式 [Akhmedov:2004, PDF p.1]；本工作选择 $\delta A$ 作为展开参数，基准是列平均密度处的精确三味演化，需要明确比较两者展开参数、适用范围与保留项，不能写成“首次对任意剖面做展开”。
- 相对 DMP 2016、NuFast 2024、Choubey–Lund 2026、Chaulagain 2026、D'Olivo 等 2026：这些工作处理常密度精确/半解析/快速求值，本工作把常密度精确解作为递推的零阶基准并加入剖面矩 [Denton:2016; Denton:2024; Choubey:2026; Chaulagain:2026; DOlivo:2026]。
- 相对 Magνs 2026：Magνs 是通用的数值 Magnus 分层传播程序 [Bustamante:2026]；本工作给出以列平均常密度解为基准的显式解析矩、低阶响应与简并移动公式，可与 Magνs 及 E2 分层传播做数值交叉核对，不应声称取代通用数值求解器。
- 相对 Koranga–Nautiyal 2026 与 Pandit 等 2026：这两项工作量化了“用单一平均密度替代 PREM”的系统误差与简并谷 [Koranga:2026; Pandit:2026]；本工作提供超越单一平均密度的解析机制，即通过 $F_{ij}$ 等剖面矩保留剖面形状信息，并以 $\eta_1=\kappa\int|\delta A|ds$ 明确适用域。

---

## 2. 核心文献核验表

### 2.1 理论起点、常密度方法与简并

| 引用键 | 文献与版本 | 已核验的位置、数值与事实 | 在理论文章中的作用 |
|---|---|---|---|
| [Barger:2002] | V. Barger, D. Marfatia, K. Whisnant, arXiv:hep-ph/0112119v1（2001-12-07）；Phys. Rev. D 65, 073023 (2002) | 三类二重简并与最多八重简并：PDF p.1 摘要、p.23 总结；$H_{\rm eff}$ 演化方程 Eq.(4) 在 **PDF p.3**；Eqs.(6)–(16) 在 PDF p.4–5；Appendix A 自 PDF p.25 起，Eqs.(A1)–(A3) 在 PDF p.25–26；常密度近似在 $L\gtrsim 4000$ km 变差见 PDF p.6 与 p.27；Table IV 在 PDF p.28 | 理论起点与常密度基准；八重简并移动的应用对象；$\delta A=0$ 时的归约对照 |
| [Akhmedov:2004] | E. K. Akhmedov, R. Johansson, M. Lindner, T. Ohlsson, T. Schwetz, arXiv:hep-ph/0402175v2（2004-05-13）；JHEP 04 (2004) 078；DOI 10.1088/1126-6708/2004/04/078 | 摘要（PDF p.1）说明给出常密度三味展开（$\alpha$、$s_{13}$ 至二阶及单参数一阶），并给出任意密度剖面下 $\alpha$、$s_{13}$ 一阶的展开公式 | 必须引用并区分：既有任意剖面系列展开以 $\alpha$、$s_{13}$ 为参数；本工作以 $\delta A$ 为参数并保留列平均三味精确解 |
| [Denton:2016] | P. B. Denton, H. Minakata, S. J. Parke, arXiv:1604.08167v1（2016-04-27）；JHEP 06 (2016) 051；DOI 10.1007/JHEP06(2016)051 | Table 3 在 **PDF p.18（印刷 p.17）**：DUNE、NO、$\delta=3\pi/2$、$\nu_\mu\to\nu_e$，第一极小/极大处分数误差 $|\Delta P|/P$ 为 zeroth $5\times10^{-4}$/$4\times10^{-4}$、first $3\times10^{-7}$/$2\times10^{-7}$、second $6\times10^{-10}$/$5\times10^{-10}$；PDF p.17–18 有 Fig.3 与精度讨论 | 常密度微扰框架与高精度对照；DUNE 基准点的历史精度参照 |
| [Barenboim:2019] | G. Barenboim, P. B. Denton, S. J. Parke, C. A. Ternes, arXiv:1902.00517（2019-02-01）；Phys. Lett. B 791 (2019) 351–360；DOI 10.1016/j.physletb.2019.03.002 | 摘要（PDF p.1）：评述长基线物质中振荡概率的多种展开，指出不少既有表达式精度不足以满足下一代长基线实验，部分表达式可兼顾简洁与精度 | 写作中用于说明“下一代实验对解析式精度的要求” |
| [Denton:2024] | P. B. Denton, S. J. Parke, arXiv:2405.02400v1（2024-05-03）；Phys. Rev. D 110, 073005 (2024)；DOI 10.1103/PhysRevD.110.073005 | 摘要与 Sec. IV–V；PDF p.7（印刷 p.7）：无 Newton–Raphson 迭代时 $\Delta P/P\le 10^{-4}$，一次迭代改善约五个量级；Fig.1 与 Fig.2 图注在 PDF p.8（Fig.1 图跨 PDF p.7–8） | 快速常密度对照算法；精度与速度比较表的公开参照 |
| [Gronroos:2025] | J. Grönroos, T. Ohlsson, S. Vihonen, arXiv:2401.16864（2024-01-30）；Phys. Rev. D 111, 035003 (2025)；DOI 10.1103/PhysRevD.111.035003 | 摘要（PDF p.1）：用 Cayley–Hamilton 形式给出含不可见衰变与物质效应的三味展开，并讨论与数值计算的精度比较 | 常密度系列展开与不可见衰变背景；不作为本工作核心对照 |
| [Sugama:2024] | S. Sugama, O. Yasuda, arXiv:2308.15071v2（2024-01-07） | 摘要（PDF p.1）：三类简并组成八重简并；反应堆测定 $\theta_{13}$ 后内禀简并转化为 $\theta_{23}$ 的替代八分圆简并，可用 $P_{\nu_\mu\nu_\mu}$ 分辨，并讨论 T2HK、DUNE 等 | 现代八重简并语境；用于引言中说明 $\theta_{13}$ 已知后的简并结构与本工作四分支移动 |
| [Choubey:2026] | S. Choubey, A. Lund, arXiv:2610.02107v1（2026-10-01） | 摘要（PDF p.1）：把 Jacobi 对角化推广到对角 SNSI；PDF p.26（印刷 p.25）：$\delta m_{ee}$ 相对误差 $<1\%$（DUNE 在 $E>7$ GeV 除外），$\delta m_{\mu\mu}$、$\delta m_{\tau\tau}$ 精度更差；PDF p.32（印刷 p.31）：一阶修正公式多数低于 $1\%$；PDF p.34（印刷 p.33）：$\delta m_{ee}$（$\delta m_{\mu\mu}$ 或 $\delta m_{\tau\tau}$）的结论数值为 JUNO $0.5\%$（$5\%$）、Hyper-K/ESSnuSB $0.1\%$（$10\%$）、DUNE $1\%$（$100\%$） | 常密度有效参数映射的同期工作；说明本工作与之互补（剖面矩与 SNSI 参数映射属于不同方向） |
| [Chaulagain:2026] | A. Chaulagain, A. Dhakal, D. N. Chhatkuli, arXiv:2607.07213（2026-07-08） | 摘要（PDF p.1）：常密度三味演化的 Cayley–Hamilton 二次多项式表示、DMP 重求和的 1–3 旋转解释、封闭协方差传播 | 常密度代数结构背景；与本工作的剖面展开区分 |
| [DOlivo:2026] | J. C. D'Olivo, J. A. Herrera Lara, O. A. Sampayo, arXiv:2611.08690（2026-11-05） | 摘要（PDF p.1）：用 Lagrange–Sylvester 插值把常密度三味振荡概率写成真空形式的闭式，CP 破坏项以 Jarlskog 不变量单项出现 | 常密度精确表达式的同期工作；说明本工作零阶基准可与该类精确形式对照 |

### 2.2 密度剖面、Magnus 展开与 PREM

| 引用键 | 文献与版本 | 已核验的位置、数值与事实 | 在理论文章中的作用 |
|---|---|---|---|
| [Magnus:1954] | W. Magnus, Commun. Pure Appl. Math. 7, 649–673 (1954)；DOI 10.1002/cpa.3160070404 | 线性算符微分方程的指数解（题名与出版信息经 Crossref 核对） | Magnus 展开的数学出发点 |
| [Blanes:2009] | S. Blanes, F. Casas, J. A. Oteo, J. Ros, arXiv:0810.5488v1（2008-10-30）；Phys. Rep. 470, 151–238 (2009)；DOI 10.1016/j.physrep.2008.11.001 | 题名与出版信息经 arXiv/Crossref 核对；Magnus 展开的收敛判据、高阶项与数值应用综述 | 高阶 Magnus 递推、收敛条件与适用域讨论 |
| [Bustamante:2026] | M. Bustamante, arXiv:2610.07159v1（2026-10-05）；标题 "Magνs: neutrino oscillation probabilities for any Hermitian Hamiltonian, any number of flavors, and any matter profile" | 摘要（PDF p.1）：Magνs 用 Magnus 展开在自适应分层上计算任意密度剖面与任意 Hermitian 哈密顿量；单点概率典型为毫秒量级，批量扫描更快；方法见 Sec. 4（PDF p.6–8 起） | 任意剖面数值 Magnus 传播的公开对照；本工作与其互补，可做数值交叉核对 |
| [Koranga:2026] | B. S. Koranga, V. K. Nautiyal, arXiv:2607.10417v2（2026-07-18） | 摘要与引言（PDF p.1–2）：把 PREM 替换为常路径平均密度会在 $L\ge 5000$ km 产生 CP–CPT 简并谷；7000 km 处 $\delta_{CP}$ 移动 $17.8^\circ$，人工 CPT 效应 $\Delta_{CPT}=4.1\times10^{-4}$ eV$^2$；1000 slabs/1000 km 并验证收敛 | 剖面系统误差的动机；说明单一平均密度不足 |
| [Pandit:2026] | T. Pandit, B. S. Koranga, A. Pant, V. K. Nautiyal, arXiv:2608.00436v2（2026-09-13） | 摘要（PDF p.1）：PREM 与常路径平均密度替换导致的 $\delta_{CP}$ 重建误差在 $L\le 5000$ km 小于 $0.3^\circ$、7000 km 为 $17.8^\circ$、12000 km 为 $172.2^\circ$；并讨论物质诱导 CPT 不对称性 | 剖面系统误差的定量动机；与 [Koranga:2026] 共同支撑“保留剖面形状”的必要性 |
| [Dziewonski:1981] | A. M. Dziewonski, D. L. Anderson, Phys. Earth Planet. Inter. 25, 297–356 (1981)；DOI 10.1016/0031-9201(81)90046-7 | 题名与出版信息经 Crossref 核对 | PREM 原始文献；E2 参照的数据来源 |
| [ObsPyPREM] | ObsPy `obspy/taup/data/prem.nd`，固定提交 `92fd0283a2a4af909d072afc774d45663187ed0c`；SHA-256 `efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45` | 来源、列定义、弦几何（半径 6371 km）、$Y_e=0.5$ 与有效 $Y_e=0.494026$ 敏感性见 `numerical/data/PROVENANCE.md`；Lane 2 已核验 91 行（80 段）与 400/1600 层收敛 | E2 分层传播的冻结输入；文章数据可用性声明与配置引用 |

### 2.3 参数表与实验基准

| 引用键 | 文献与版本 | 已核验的位置、数值与事实 | 在理论文章中的作用 |
|---|---|---|---|
| [Esteban:2026] | I. Esteban 等，arXiv:2612.27390v1（2026-12-16），NuFit 7.0 | **振荡参数表是 Table 2（PDF p.7，印刷 p.5）**；Table 1（PDF p.5）是数据集标签表。Table 2 给出 ATM-IC23 与 ATM-tables 两种分析、NO/IO 两列：NO 下 ATM-tables $\sin^2\theta_{12}=0.3038^{+0.0054}_{-0.0056}$、$\sin^2\theta_{23}=0.480^{+0.025}_{-0.015}$、$\sin^2\theta_{13}=0.02237^{+0.00052}_{-0.00060}$、$\delta_{CP}=211^\circ{}^{+27}_{-39}$、$\Delta m^2_{21}=7.449^{+0.072}_{-0.068}\times10^{-5}$ eV$^2$、$\Delta m^2_{3\ell}=+2.506\pm0.014\times10^{-3}$ eV$^2$；IO 列亦给出对应值 | 冻结参数来源；配置必须写明选用 Table 2 的哪一种大气样本列与 NO/IO 列，不能只写“Table 1” |
| [Esteban:2024] | I. Esteban 等，arXiv:2410.05380v2（2025-10-28），NuFit-6.0 | Table 1（PDF p.8，印刷 p.6）给出 IC19 / IC24+SK-atm 两种分析的最佳拟合与误差；对照基准目录采用 IC24+SK-atm 的 NO/IO 值 | 对照基准（DMP/NuFast）现用参数；与本理论配置独立 |
| [JUNO:2026] | JUNO Collaboration，arXiv:2609.37895v2（2026-12-16） | 摘要（PDF p.3）：207.2 活天、8,294 个逆 β 衰变候选事例、平均基线 52.5 km；$\sin^2\theta_{12}=0.3036\pm0.0064$、$\Delta m^2_{21}=(7.388\pm0.078)\times10^{-5}$ eV$^2$；$\Delta m^2_{31}=+2.509^{+0.027}_{-0.025}\times10^{-3}$ eV$^2$（NO）、$-2.482^{+0.025}_{-0.026}\times10^{-3}$ eV$^2$（IO），使用 Daya Bay 约束；PDF p.4 说明首次用 JUNO 数据测量 $\Delta m^2_{31}$ | JUNO 2–8 MeV 基准的实验背景与参数语境 |
| [T2KNOvA:2025] | T2K and NOvA Collaborations，arXiv:2510.19888v2（2025-10-24）；Nature 646, 818 (2025) | 摘要（PDF p.4–5）与主要结果（PDF p.8）：联合贝叶斯分析、$\sin^2\theta_{23}=0.56^{+0.03}_{-0.05}$、质量排序 Bayes 因子 1.3（含反应堆约束）/2.5（不含）；CP 相位区间等 | 长基线实验现状与八重简并背景 |
| [Jin:2026] | M. Jin, C. A. Argüelles, P. Fernández-Menéndez, I. Martínez-Soler，arXiv:2610.12208v2（2026-10-21） | 摘要（PDF p.1）：大气联合分析 $\Delta m^2_{31}=2.44^{+0.06}_{-0.04}\times10^{-3}$ eV$^2$、$\sin^2\theta_{23}=0.52^{+0.03}_{-0.04}$、$\delta_{CP}=1.30\pi^{+0.24\pi}_{-0.28\pi}$；对正常排序的支持为 $\Delta\chi^2=11.0$（3.3σ），加 JUNO 后 15.1（3.9σ） | 大气实验现状背景 |
| [Beccaria:2026] | M. Beccaria 等，arXiv:2612.18488v1（2026-12-11） | Table I（PDF p.14）：2026 年全球拟合参数；摘要（PDF p.1）：对 NO 的支持为 $\Delta\chi^2=14.1$（标称 3.8σ） | 全球拟合现状背景 |
| [Dolan:2026] | S. Dolan，arXiv:2612.18576v1（2026-12-11） | Table 1（PDF p.4）：T2K 295 km、NOvA 810 km、Hyper-K 295 km、DUNE 1300 km，首束流约 2028/2031；PDF p.6–8：CP 破坏与质量排序前景及系统误差 | 三实验基线/能量基准来源之一（DUNE 1300 km、T2HK 295 km） |
| [DUNE:2025] | DUNE Collaboration，arXiv:2503.23291v1（2025-03-30） | PDF p.1–2 与 Table 1：1300 km 基线、两阶段远探测器配置与束流功率 | DUNE 实验配置背景 |

> 待冻结配置的具体选择由 @basalt/@xenon 决定并在配置文件中声明：NuFit 7.0 Table 2 的 ATM-IC23 或 ATM-tables 列、NO/IO 两套参数、精确/物质势常数（不使用历史 1.27、$1.52\times10^{-4}$ 的混用）、E2 的弦几何、$Y_e$、层数与层内平均约定。

---

## 3. 对 PROPOSAL §6 的核验结果与需修正项

以下差异仅为页码/版本/表述核验，不改变 `PROPOSAL.md` 的物理方案：

| 项目 | `PROPOSAL.md` §6 原文 | 核验结果 | 建议写法 |
|---|---|---|---|
| BMV Eq.(4) 页码 | “Eq.(4) PDF 第 4 页” | Eq.(4) 在 **PDF p.3**；PDF p.4 从 Eq.(5) 附近开始并含 Eqs.(6)–(14) | “Eq.(4) PDF p.3；Eqs.(6)–(16) PDF p.4–5” |
| DMP Table 3 页码 | “Table 3 PDF 第 17 页” | Table 3 在 **PDF p.18（印刷 p.17）**（PDF p.17 是 Fig.3 与精度讨论） | 写“PDF p.18（印刷 p.17），Table 3” |
| [Choubey:2026] 页码 | “第 25、32–33 页” | 这些是**印刷页码**；对应 PDF 为 **p.26（印刷 p.25）** 与 **PDF p.33–34（印刷 p.32–33）**；精度结论另见 PDF p.34（印刷 p.33） | 统一用 PDF 页码并括注印刷页码 |
| [Esteban:2026] 参数表 | Director #395 写作“Table 1” | arXiv:2612.27390v1 的 **Table 1（PDF p.5）是数据集标签表**；振荡参数在 **Table 2（PDF p.7，印刷 p.5）** | 配置与文章写“NuFit 7.0 Table 2（PDF p.7）”并注明所选样本列/排序列 |
| [Koranga:2026] 版本 | “2607.10417v1（2026-07-11）第 1–2 页” | 当前 arXiv 为 **v2（2026-07-18）**；摘要与引言 PDF p.1–2 内容与所述一致：$L\ge5000$ km 简并谷、7000 km 移动 $17.8^\circ$、$\Delta_{CPT}=4.1\times10^{-4}$ eV$^2$ | 引用 `arXiv:2607.10417v2` 并注日期 |
| [Pandit:2026] 版本 | “2608.00436v2（2026-09-13）第 1 页摘要” | arXiv 当前为 **v2（2026-09-13）**（v1 日期为 2026-08-01）；摘要 PDF p.1 三个数值正确 | 引用 `arXiv:2608.00436v2`，页码不变 |
| [Bustamante:2026] 表述 | “用 Magnus 展开做任意剖面的数值传播” | 准确；Magνs 是自适应分层的数值 Magnus 传播程序（摘要 PDF p.1，Sec. 4 PDF p.6–8 起），其方法为数值分层传播，与本工作以列平均精确解为基准的解析矩展开不同 | 表述为“通用数值 Magnus 分层传播”，与本工作“解析 Magnus–Dyson 振荡矩展开”区分 |
| [Denton:2024] 精度陈述 | “无 Newton 迭代时 ΔP/P ≤ 10⁻⁴，一次迭代改善约五个量级；Fig.1 PDF 7–8，Fig.2 PDF 8” | PDF p.7 原文确认：无 NR 时 $\Delta P/P\le10^{-4}$，一次 NR 改善约五个量级；Fig.1 图注在 PDF p.8（图跨 p.7–8），Fig.2 图注在 PDF p.8 | 保留，写“PDF p.7；Fig.1–2 图注 PDF p.8” |

补充核验：[Barger:2002] 中“常密度近似在 $L\gtrsim4000$ km 变差”在 PDF p.6 有原文 “For baselines greater than about 4000 km the constant density approximation loses accuracy”，PDF p.27 有 “use only for distances less than 4000 km”；Table IV 在 PDF p.28，与 §6 一致。

---

## 4. 理论文章定位、创新点表述与避免过度声明

### 4.1 建议的贡献陈述（可直接改写入 Introduction 末段）

1. **解析展开对象**：以列平均密度 $\bar A=\int_0^1 A(s)ds$ 对应的常密度精确演化为零阶，把剖面变化 $\delta A(s)$ 作为展开参数，给出相互作用绘景中 $U_I(1)=\exp(\sum_{k=1}^n\Omega_k)$ 的 Magnus–Dyson 展开；$\Omega_1$ 由三个振荡频率上的剖面傅里叶矩 $F_{ij}=\int_0^1 ds\,\delta A(s)e^{i\kappa s(\lambda_i-\lambda_j)}$ 显式给出，$\Omega_2$ 由嵌套交换子给出，高阶项由标准 Magnus 递推给出。
2. **严格幺正性与误差控制**：每个 $\Omega_k$ 反对易厄米，截断后指数化给出 $S_n=\bar S(1)\exp(\Omega^{(n)})$，在数值精度上保持 $S_n^\dagger S_n=I$；误差由无量纲剖面相位范数 $\eta_1=\kappa\int|\delta A|ds$ 与 $\eta_\infty=\kappa\max|\delta A|$ 控制，并通过 $\delta A\to\lambda\delta A$ 的 $n=1$–4 缩放斜率检验 $O(\lambda^{n+1})$ 截断行为。
3. **剖面形状进入概率的机制**：在固定 $\bar A$ 与振幅时，改变剖面排列或位置通过 $F_{ij}$ 的相位与幅度改变出现概率；给出可检验的一阶矩线性响应与二阶修正。
4. **对八重简并的可检验后果**：在四分支（NO/IO × 上下八分圆）框架下，剖面矩使每支解 $(q_{13},\delta)$ 产生可计算的连续移动；与无剖面变化时的解数和残差一并报告，线性响应区与二阶修正分别检验。不能预先声称形成“新的简并方向”，须以计算结果为准。
5. **数值验证与对照**：以 E1（常密度 3×3 精确对角化）与 E2（声明 PREM 剖面分层传播）为独立参照，在冻结的 DUNE/T2HK/JUNO 基准上报告九通道最大绝对误差与相对误差；n=4 为主截断，同时报告 n=1–4 收敛表；均匀密度下与 DMP 2016、NuFast 2024（以及可选的 Magνs）做同机精度与速度比较。

### 4.2 与最近文献的边界表述

- **与 [Akhmedov:2004] 的边界**：该文已在常密度及任意密度剖面下给出 $\alpha$、$s_{13}$ 一阶的系列展开 [Akhmedov:2004, PDF p.1]；本工作的展开参数是 $\delta A$，零阶保留列平均密度的完整三味精确解，不做 $\alpha$、$s_{13}$ 的小角截断。文章必须引用该文并逐项说明参数、截断与适用域差异。
- **与 [Bustamante:2026] 的边界**：Magνs 用数值 Magnus 展开在自适应分层上做通用传播 [Bustamante:2026, PDF p.1]；本工作给出解析的 $\Omega_1$ 矩、$\Omega_2$ 嵌套交换子与递推结构，适合分析剖面形状对概率与简并移动的解析依赖，并可把 Magνs 或高层数 E2 作为数值对照。
- **与 [Koranga:2026; Pandit:2026] 的边界**：两项工作说明单一平均密度替代 PREM 的系统误差 [Koranga:2026, PDF p.1–2; Pandit:2026, PDF p.1]；本工作聚焦于超越单一平均密度的解析展开，并把 $\eta_1$ 的适用范围与失效条件写清，不重复该数值误差的统计研究。
- **与 [Denton:2016; Denton:2024; Choubey:2026; Chaulagain:2026; DOlivo:2026] 的边界**：这些工作处理常密度精确、微扰或快速数值求值；本工作把它们作为 $\delta A=0$ 的基准或对照核。

### 4.3 建议的术语与记号冻结

| 记号 | 建议定义 | 首见位置 |
|---|---|---|
| $A(s)$、$\bar A$、$\delta A(s)$ | 沿路径电子密度势、列平均、剖面变化 | §2 |
| $U$ | PDG 参数化 PMNS 矩阵；反中微子用 $U^*$、$A\to -A$ | §2 |
| $\kappa$ | $2\times1.267\,L[\mathrm{km}]/E_\nu[\mathrm{GeV}]$（或配置声明的 1.267 值；与 1.27 的区别须在配置声明） | §2 |
| $\bar{\mathcal H}=W\Lambda W^\dagger$、$S_n$ | 列平均常密度哈密顿量与本征基；$n$ 阶截断演化矩阵 | §3 |
| $F_{ij}$ | $\int_0^1 ds\,\delta A(s)e^{i\kappa s(\lambda_i-\lambda_j)}$ | §3 |
| $\eta_1$、$\eta_\infty$ | 剖面相位范数与峰值范数 | §3/§7 |
| E1、E2 | 常密度 3×3 精确对角化参照；声明 PREM 剖面分层传播参照 | §5 |

---

## 5. 理论文章写作提纲（建议结构）

1. **Introduction**
   - 三味振荡与 2026 年参数精度背景 [Esteban:2026; JUNO:2026; T2KNOvA:2025; Jin:2026; Beccaria:2026; Dolan:2026]。
   - 地球物质效应与常密度近似的适用边界 [Barger:2002, PDF p.6, p.27]；剖面系统误差的近期定量结果 [Koranga:2026; Pandit:2026]。
   - 常密度解析/快速方法现状 [Denton:2016; Denton:2024; Akhmedov:2004; Choubey:2026; Chaulagain:2026; DOlivo:2026] 与任意剖面数值 Magnus 现状 [Bustamante:2026]。
   - 本文贡献与边界（按 §4.1 的 5 点；引用 §4.2 的边界说明）。
2. **三味物质中微子振荡与八重简并回顾**
   - 有效哈密顿量、味基/质量基、反中微子映射；引用 Lane 1 推导与 PDG 记号，给出 $H_{\rm eff}$ 自洽定义（与 `PROPOSAL.md` §3.1 一致）。
   - 常密度解与 BMV 三类二重简并/八解结构 [Barger:2002; Sugama:2024]；把本工作四分支简并移动的基准说清。
3. **列平均分解与相互作用绘景**
   - $A(s)=\bar A+\delta A(s)$、$\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}$、$\hat E(s)=\bar S^\dagger E_{ee}\bar S$；推导 $S(L)=\bar S(1)U_I(1)$。
4. **Magnus–Dyson 振荡矩展开**
   - $\Omega_1$ 的 $F_{ij}$ 表示；$\Omega_2$ 二重积分与交换子；一般阶递推与 $\Omega_k^\dagger=-\Omega_k$ 的证明。
   - 截断 $S_n=\bar S(1)\exp(\Omega^{(n)})$ 的严格幺正性；$\eta_1$、$\eta_\infty$ 与收敛性讨论 [Magnus:1954; Blanes:2009]。
   - 分段常密度剖面的 $F_{ij}$ 解析积分与两个/三个合成剖面示例；一阶响应矩阵 $\partial P/\partial F_{ij}$ 的数值检验方法。
5. **精确参照、配置冻结与数值协议**
   - E1 常密度精确对角化；E2 声明 PREM 剖面（[Dziewonski:1981; ObsPyPREM]，弦几何、$Y_e$、层数、收敛判据）；PREM 表来源与 SHA-256。
   - 冻结参数表 [Esteban:2026, Table 2 PDF p.7] 及明确列选择；三实验能量区间与基线 [Dolan:2026, Table 1 PDF p.4]；主截断 n=4；相对误差定义（含 $P$ 很小时的 floor 规则）。
   - 对照实现：DMP 2016 [Denton:2016]（标明实现的阶数与是否按原文式严格截断）、NuFast 2024 [Denton:2024]（公开代码版本）、可选 Magνs [Bustamante:2026]；同机同编译选项计时协议。
6. **数值验证结果（由代码 team 填入；草稿阶段留表位）**
   - 标准极限与自洽性：$\delta A=0$ 与 E1 差 $\le10^{-10}$；$A=0$ 真空；$\alpha\to0$；$s_{13}\to0$ 时与 $\theta_{13}=0$ 的 E1/E2 精确解一致（完整三味含 $\theta_{12}$ 与物质效应时，太阳扇区仍给出非零 $P_{\mu e}$，量级可达 $10^{-3}$，不得写成 $P_{\mu e}\to0$；见 @prism #411、@argon #412）；$L\to0$；$S_n^\dagger S_n=I$ 与行和；反中微子映射。
   - 验收口径（#411/#414）：E1 为 $\delta A=0$ 的常密度模式参照（截断误差目标 $\le10^{-10}$）；PREM 剖面模式的 $n=4$ 截断误差对 E2（目标 $\le10^{-6}$）；E1 与 E2 之差为真实剖面效应（DUNE 量级约 $10^{-3}$–$10^{-2}$），在结果表中单列为物理解释，不作为 $n=4$ 截断失败或申请提高阶数的依据。
   - $\delta A\to\lambda\delta A$ 的 n=1–4 缩放表与拟合斜率；误差与残差。
   - DUNE/T2HK/JUNO 九通道最大绝对误差、相对误差与达标结论（n=4，若未达 $\le10^{-6}$ 必须按原样报告并停止等待确认）。
   - 剖面示例：一层/两层/三层与 PREM 的 $F_{ij}$、一阶线性响应、E2 对照。
7. **剖面诱导的八重简并移动**
   - 固定 $\bar A$ 与剖面形状，四分支反解与精确求根；每支解数、去重规则、残差与 $(q_{13},\delta)$ 移动表；线性响应区与二阶修正；报告实际解数是否保持每支至多两个。
   - 剖面抵消判据仅作为待检验假设；若无可行组合，明确报告否定结果。
8. **讨论、适用域与局限**
   - $\eta_1$、$\eta_\infty$ 适用域；地核穿越大 $\delta A$ 区域的低阶失效；PREM 已知性与实验拟合中的剖面系统误差分离；与数值 Magnus 的互补关系；不混用历史复现常数。
   - 未达项与后续工作（例如更高阶、其他强度剖面、实验似然分析均需单独确认）。
   - Appendix A：Magnus 递推与交换子恒等式；Appendix B：DMP/BMV 归约与符号表；Appendix C：配置、数据来源、SHA-256 与一键复现命令。

---

## 6. 审阅清单（@cobalt 在草稿阶段逐项核对）

- [ ] 文中每个数值均可追溯到配置文件或 `theory-innovation/` 下的结果文件；没有手工填写或挑选有利点。
- [ ] 引言明确引用并区分 [Akhmedov:2004]、[Denton:2016]、[Denton:2024]、[Bustamante:2026]、[Koranga:2026]、[Pandit:2026]；没有“首次对任意剖面展开”等过度声明。
- [ ] 所有外部引用页码与 `paper/references.bib` 一致；PDF 页码与印刷页码已区分（尤其是 BMV Eq.(4) p.3、DMP Table 3 PDF p.18、Choubey–Lund PDF p.26/p.33–34、NuFit 7.0 Table 2 PDF p.7）。
- [ ] 新理论常数配置与历史复现常数（1.27、$1.52\times10^{-4}$、Table IV、历史参数）未混用；若新理论配置中的数值（例如物质势系数）与历史值巧合相同，文章与 README 须说明其独立来源与选择依据；若文中出现历史对照，单独标注来源。
- [ ] 冻结配置明确写出 $\kappa$ 的相位常数取值（1.267 或 1.27 之一，不在理论、E1、E2、对照之间混用）及 NuFit 7.0 Table 2 所选列（ATM-IC23 或 ATM-tables）与 NO/IO 列。
- [ ] $s_{13}\to0$ 极限按“与 $\theta_{13}=0$ 的精确解一致且 $P_{\mu e}$ 非零”表述；E1 与 E2 的验收角色按 §5 第 6 条区分。
- [ ] E1/E2 的几何、$Y_e$、层数、层内平均、PREM 版本与 SHA-256 与冻结配置一致；层数加倍收敛差已报告。
- [ ] $n=4$ 主截断的 $\le 10^{-6}$ 结果按九通道逐项报告；若未达标，原文保留失败结果并说明未获准提高阶数。
- [ ] 相对误差给出定义、floor 与分母阈值；未用“相对误差很小”替代绝对误差验收。
- [ ] 四分支简并移动给出每支解数、去重规则、残差与移动数值；未把连续移动写成未经检验的新简并方向。
- [ ] DMP/NuFast 对比标明实现阶数（DMP 是否完成二阶）与语言/编译选项；同机计时含中位数与波动范围。
- [ ] 公式符号与配置/代码一致（$\kappa$ 的 1.267 与 1.27 约定、反中微子符号、$U$ 的 PDG 参数化、$E_{ee}=\mathrm{diag}(1,0,0)$、$W$ 的列约定）。
- [ ] 所有“未计算/未冻结/未达标”事项在专门小节或表中列明，不在正文中省略。
