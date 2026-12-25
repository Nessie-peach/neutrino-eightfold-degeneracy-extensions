# 强子—物质密度剖面中的三味中微子振荡：列平均精确解与 Magnus–Dyson 振荡矩展开

- 主稿整合：Lane 5 理论组（@basalt 主笔；@argon 推导复核；@cobalt 文献定位与审阅；@prism Lane 6 独立审计；@quartz 独立对照与计时）。
- 冻结配置：`theory-innovation/config/direction_a_config.json`（数值镜像 `numerical/config.json`，config SHA `cdce6629…5723`）；NuFit-7.0（arXiv:2612.27390）Table 2（PDF p.7，印刷 p.5）`with ATM-IC23`，独立配置常数 `phase_coeff=1.267`、`matter_coeff=1.52×10⁻⁴`、`Y_e=0.5`，PREM 6400 层弦剖面。
- 附录表：逐通道九通道误差、标准极限、λ 缩放、层收敛、四分支简并移动与 DMP/NuFast 对照表见 `paper/appendix-tables.md`；完整数值见 `validation/results/lane5_theory_validation.json`。

## 摘要

常密度近似与以 $\alpha=\Delta m^2_{21}/|\Delta m^2_{31}|$、$s_{13}$ 为参数的一阶/二阶展开在长基线物质振荡中应用广泛，但地球密度沿弦路径的变化会带来独立的形状效应。本文以密度列平均 $\bar A=\int_0^1 A(s)\,ds$ 处的完整三味常密度精确演化作为零阶解，对剖面变化 $\delta A(s)=A(s)-\bar A$ 建立解析的 Magnus–Dyson 振荡矩展开。一阶生成元由三个振荡频率上的复傅里叶矩 $F_{ij}$ 给出，二阶项由嵌套交换子给出，高阶项由 Magnus 微分递推给出；每个 $\Omega_k$ 保持反厄米，任意 $n$ 阶截断 $S_n=\bar S(1)\exp(\sum_{k=1}^n\Omega_k)$ 在数值精度上严格幺正。展开不对 $\alpha$、$\theta_{13}$ 或平均物质势作小参数截断，$\delta A=0$ 时自动回到常密度三味精确解，因此可覆盖 JUNO 的 MeV 能区与 DUNE、T2HK 的 GeV 能区。我们以常密度精确解 E1 与声明的 PREM 6400 层分段精确传播 E2 为参照，在 NuFit-7.0 Table 2 冻结参数下检验 DUNE（1300 km，0.5–5 GeV，91 点）、T2HK（295 km，0.1–1.5 GeV，71 点）与 JUNO（52.5 km，2–8 MeV，61 点）三个实验、两种质量排序与中微子/反中微子的全部九通道。主截断 $n=4$ 对 E2 的最大绝对概率差为 $1.868\times10^{-11}$（canonical 数值主干为 $1.54\times10^{-11}$），远优于 $10^{-6}$ 目标；$\delta A=0$ 常密度模式对 E1 最大差 $2.78\times10^{-15}$（目标 $\le10^{-10}$）；DUNE 的 E1–E2 差 $4.145\times10^{-3}$ 作为真实剖面物理效应单列。标准极限、$O(\lambda^{n+1})$ 缩放（$n=1$–$4$ 斜率 $1.9999/3.0545/4.0017/5.0502$）、PREM 层数收敛（6400 层，800/1600/3200/6400 双网格表）与四分支八重简并移动（$\lambda=1$ 四支各 2 解共 8 解，最大残差 $6.10\times10^{-14}$，最大位移 $|\Delta q|=2.448\times10^{-6}$、$|\Delta\delta|=2.975\times10^{-3}$ rad）均已验证。DMP 2016 与 NuFast 2024 的常密度精度及同机 C++/Fortran 计时表作为独立对照给出。

## 1. 引言与相关工作

三味中微子振荡已进入精确测量阶段。NuFit 7.0 的全球拟合在 Table 2（PDF p.7，印刷 p.5）给出正常排序与倒序的参数及误差 [Esteban:2026]；T2K/NOvA、大气中微子、JUNO 首期测量与下一代长基线实验规划共同构成当前实验图景 [Esteban:2026; T2KNOvA:2025; Jin:2026; Beccaria:2026; Dolan:2026; DUNE:2025]。在这一精度水平上，物质效应是判别 $\theta_{23}$ 八分圆、$\delta_{CP}$ 与质量排序的关键；DUNE（1300 km）与 T2K/Hyper-K（295 km）等长基线的传播路径密度分布无法只用单一常数准确描述 [Dolan:2026, Table 1 PDF p.4]。

地球密度剖面效应已有系统研究。BMV 2002 在给出常密度微扰公式与八重简并框架的同时，指出常密度近似在长基线变差，并用 PREM 分层数值积分对照 [Barger:2002, PDF p.6, p.25–28]。2026 年的工作进一步量化了单一平均密度替代 PREM 的系统误差：在 $L\ge5000$ km 产生 CP–CPT 简并谷，在 7000 km 造成约 $17.8^\circ$ 的 $\delta_{CP}$ 重建移动与 $\Delta_{CPT}\approx4.1\times10^{-4}$ eV$^2$ 的人工效应 [Koranga:2026, PDF p.1–2; Pandit:2026, PDF p.1]。

常密度情形已有成熟的解析、微扰与快速求值方法。BMV 2002 的 $\alpha$、$s_{13}$ 小参数展开给出 Eqs.(9)–(16) 与三类二重简并 [Barger:2002, PDF p.3–5, p.23]；DMP 2016 给出一致微扰展开 [Denton:2016, Table 3 PDF p.18]；NuFast 2024 用特征值近似与 Newton–Raphson 迭代实现快速求值 [Denton:2024, PDF p.7]；相关评述与同期工作包括 [Barenboim:2019; Choubey:2026, PDF p.26, p.34; Chaulagain:2026; DOlivo:2026; Gronroos:2025]。这些方法在 $\delta A\equiv0$ 常密度极限内高度精确，但未提供以剖面形状 $\delta A$ 为展开参数的显式振荡矩结构。

含密度剖面的传播已有两条互补路线：数值分层 Magnus 传播（Mag$\nu$s [Bustamante:2026, PDF p.1, Sec. 4 PDF p.6–8]）与任意剖面下 $\alpha$、$s_{13}$ 系列展开的一阶公式 [Akhmedov:2004, PDF p.1]。本文选择以列平均常密度精确解为零阶、以 $\delta A$ 为展开参数的 Magnus–Dyson 振荡矩展开，明确区分于上述工作：新意包括复傅里叶振荡矩 $F_{ij}$、$\Omega_2$ 嵌套交换子、$\Omega_1$–$\Omega_4$ 解析递推、严格幺正截断以及四分支简并移动的一阶线性响应。该展开不依赖 BMV 小角有效范围，可与 E2 分层精确传播及 Mag$\nu$s 交叉核对。

八重简并由内禀 $(\delta,\theta_{13})$、质量排序符号与八分圆 $(\theta_{23},\pi/2-\theta_{23})$ 组合而成 [Barger:2002, PDF p.1, p.23]；反应堆测定 $\theta_{13}$ 后，内禀简并转化为与 $\theta_{23}$ 八分圆相关的替代简并，并可由消失道概率进一步约束 [Sugama:2024, PDF p.1]。在固定观测与四分支（NO/IO × 上下八分圆）框架下，剖面矩使每支解 $(q_{13},\delta)$ 产生连续移动；一阶响应由 $\partial P/\partial F_{ij}$ 的线性组合给出。

## 2. 有效哈密顿量、冻结配置与常数

质量平方单位（eV$^2$）下的味基哈密顿量为

$$
\mathcal H(s)=U\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})\,U^\dagger+A(s)E_{ee},\qquad
A(s)=c_A\,[Y_e\rho](s)\,E_\nu,
$$

其中 $s=z/L\in[0,1]$，$E_{ee}=\mathrm{diag}(1,0,0)$，$U$ 为 PDG 参数化 PMNS 矩阵。演化矩阵与味概率为

$$
S(L)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\mathcal H(s)\right],\qquad
\kappa=2c_\phi\frac{L[\mathrm{km}]}{E_\nu[\mathrm{GeV}]}\ \mathrm{eV^{-2}},\qquad
P(\nu_\alpha\to\nu_\beta)=|S_{\beta\alpha}|^2 .
$$

反中微子采用 $U\to U^*$ 与 $A(s)\to-A(s)$。冻结配置取 NuFit-7.0 Table 2（PDF p.7，印刷 p.5）`with ATM-IC23` 列 [Esteban:2026]：NO 为 $\sin^2\theta_{12}=0.3039$、$\sin^2\theta_{23}=0.480$、$\sin^2\theta_{13}=0.02240$、$\delta_{CP}=207^\circ$、$\Delta m^2_{21}=7.451\times10^{-5}$ eV$^2$、$\Delta m^2_{31}=+2.514\times10^{-3}$ eV$^2$；IO 为 $\sin^2\theta_{12}=0.3034$、$\sin^2\theta_{23}=0.553$、$\sin^2\theta_{13}=0.02245$、$\delta_{CP}=287^\circ$、$\Delta m^2_{21}=7.438\times10^{-5}$ eV$^2$、$\Delta m^2_{32}=-2.526\times10^{-3}$ eV$^2$，故 $\Delta m^2_{31}=\Delta m^2_{32}+\Delta m^2_{21}=-2.45162\times10^{-3}$ eV$^2$。独立配置常数取 $c_\phi=1.267$ 与 $c_A=1.52\times10^{-4}\ \mathrm{eV^2/[(g/cm^3)\,GeV]}$（$Y_e=0.5$）；$c_A$ 为 Lane 5 独立冻结值，数值上与树级带电流换算结果相近，配置不导入历史复现文件，理论、E1、E2 与对照均使用同一冻结值。

## 3. 列平均分解与 Magnus–Dyson 振荡矩展开

记列平均、剖面差值与本征分解为

$$
\bar A=\int_0^1 A(s)\,ds,\qquad \delta A(s)=A(s)-\bar A,\qquad
\bar{\mathcal H}=\mathcal H_{\rm vac}+\operatorname{diag}(\bar A,0,0)=W\Lambda W^\dagger,
$$

$\Lambda=\mathrm{diag}(\lambda_1,\lambda_2,\lambda_3)$，常密度基准传播矩阵为 $\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}=We^{-i\kappa s\Lambda}W^\dagger$。令 $S(L)=\bar S(1)U_I(1)$，则相互作用绘景方程为

$$
\frac{dU_I}{ds}=B(s)U_I(s),\qquad
B(s)=-i\kappa\,\delta A(s)\,\hat E(s),\qquad
\hat E(s)=\bar S^\dagger(s)E_{ee}\bar S(s).
$$

在 $W$ 本征基中 $\hat E_{ij}(s)=e^{i\kappa s(\lambda_i-\lambda_j)}G_{ij}$，$G_{ij}=W^*_{ei}W_{ej}$。对 $U_I(1)=\exp(\sum_{k\ge1}\Omega_k)$ 作 Magnus 展开 [Magnus:1954; Blanes:2009]，一阶与二阶生成元为

$$
\Omega_1=-i\kappa\,W\Big[G_{ij}F_{ij}\Big]_{ij}W^\dagger,\qquad
F_{ij}=\int_0^1 ds\,\delta A(s)\,e^{i\kappa s(\lambda_i-\lambda_j)},
$$

$$
\Omega_2=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1}ds_2\,\delta A(s_1)\delta A(s_2)\big[\hat E(s_1),\hat E(s_2)\big].
$$

在各剖面段上，$\Omega_k$ 满足等价一阶常微分递推（初值 $\Omega_k(0)=0$）：

$$
\begin{aligned}
\Omega_1'&=B,\\
\Omega_2'&=\tfrac12[B,\Omega_1],\\
\Omega_3'&=\tfrac12[B,\Omega_2]+\tfrac1{12}[\Omega_1,[\Omega_1,B]],\\
\Omega_4'&=\tfrac12[B,\Omega_3]+\tfrac1{12}\big([\Omega_1,[\Omega_2,B]]+[\Omega_2,[\Omega_1,B]]\big).
\end{aligned}
$$

$B(s)$ 与各 $\Omega_k$ 均为反厄米矩阵；截断 $\Omega^{(n)}=\sum_{k=1}^n\Omega_k$ 后

$$
S_n(L)=W e^{-i\kappa\Lambda}\exp\!\big(W^\dagger\Omega^{(n)}W\big)W^\dagger=\bar S(1)\exp\!\big(W\Omega^{(n)}_{\rm eig}W^\dagger\big)
$$

其中 $\Omega^{(n)}_{\rm eig}\equiv W^\dagger\Omega^{(n)}W$；该截断满足 $S_n^\dagger S_n=I$ 至机器精度。数值实现按与 E2 相同的 6400 层分段常数剖面，在每层上以 RK4 对 $\Omega_1$–$\Omega_4$ 递推积分（每层 1 个子步，步长 $1/6400$），并在每段内解析传播基准相位。误差由无量纲剖面相位范数 $\eta_1=\kappa\int_0^1|\delta A(s)|ds$ 控制，为 $O(\eta_1^{n+1})$。

**精确参照与验收口径。** E1 为列平均常密度 3×3 精确对角化，仅用于 $\delta A=0$ 常密度模式验收（目标 $\le10^{-10}$）并用于隔离真实剖面效应；E2 为声明的 PREM 密度表 [Dziewonski:1981; ObsPyPREM] 上 $R=6371$ km 弦几何（$d(s)=R-\sqrt{R^2-L^2/4+(sL-L/2)^2}=R-\sqrt{R^2-L^2s(1-s)}$，$s\in[0,1]$）、$Y_e=0.5$、6400 个等长层、每层 4 点 Gauss 平均密度的精确分层传播，PREM 剖面模式 $n=4$ 对 E2 验收目标 $\le10^{-6}$。E1 与 E2 的差对应真实剖面物理效应，单列报告，不作为截断失败或提高阶数的依据。

## 4. 数值验证与结果

### 4.1 九通道全网格精度、幺正性与剖面效应

三个实验的能量网格分别为 DUNE 0.5–5 GeV（91 点）、T2HK 0.1–1.5 GeV（71 点）、JUNO 0.002–0.008 GeV（61 点），线性间距 [Dolan:2026, Table 1 PDF p.4; JUNO:2026, PDF p.3]；覆盖 NO/IO 与 ν/ν̄。主干验证结果（逐通道表见 `paper/appendix-tables.md` 表 A1）：

- $n=4$ 对 E2 全部组合最大绝对概率差 $1.868\times10^{-11}$（DUNE NO ν；canonical 数值主干最大 $1.54\times10^{-11}$），其余实验/次序/粒子模式均 $\le1.87\times10^{-11}$，满足 $\le10^{-6}$；相对误差（$P_{\rm exact}\ge10^{-3}$）最大 $4.862\times10^{-10}$（DUNE IO ν̄；canonical 最大 $4.86\times10^{-10}$），$P_{\rm exact}\ge10^{-2}$ 最大 $1.817\times10^{-10}$（canonical 最大 $1.82\times10^{-10}$）；DUNE NO ν 行对应 $2.765\times10^{-10}$ 与 $1.46\times10^{-10}$。canonical 数值主干对应总体最大值为 $1.54\times10^{-11}$（DUNE）、$1.35\times10^{-11}$（T2HK）、$8.66\times10^{-12}$（JUNO）；@prism 独立审计给出 $1.49\times10^{-11}$，@quartz 对主干验证的 tracked 复跑复现 $1.868\times10^{-11}$，各实现同量级一致。
- $\delta A=0$ 常密度模式对 E1 最大差 $2.78\times10^{-15}$（满足 $\le10^{-10}$）；T2HK/JUNO 因弦位于顶层恒密度区（$\rho=2.6$ g/cm$^3$），$n=4$ 对 E1 亦 $\le2.78\times10^{-15}$。
- DUNE 的 E1–E2 最大差 $4.145\times10^{-3}$（真实剖面物理效应）；T2HK/JUNO 的 E1–E2 差在 $10^{-11}$ 量级，属于顶层常密度区有限层/Gauss 积分的数值舍入，不作为物理信号。
- 幺正性误差 `max|S_n†S_n−I|` 最大 $4.441\times10^{-15}$（$n\le4$），$\Omega$ 反厄米误差 $0.0$。

### 4.2 标准极限与对称性

DUNE $E=1.0/2.5/4.0$ GeV 上的极限检验（表 A2）：$\delta A=0$ 对 E1 为 $0.0$，$A\to0$ 对 E1 为 $0.0$；$\alpha\to0$ 对 E2 为 $6.556\times10^{-12}$（对 E1 常密度差 $3.178\times10^{-3}$ 为剖面效应）；$s_{13}\to0$ 对同一 $\theta_{13}=0$ 的 E2 精确解差 $1.521\times10^{-12}$，同时非零太阳项 $P_{\mu e}$ 最大 $6.3277\times10^{-3}$；$L=10^{-6}$ km 与单位阵概率差 $1.332\times10^{-15}$（对 E1 差 $1.554\times10^{-15}$）；反中微子映射 $(\delta\to-\delta,\eta\to-\eta)$ 与 $U^*, -A$ 一致（差 $0.0$）；反中微子 E2 分层幺正性 $7.875\times10^{-12}$。

### 4.3 截断阶数缩放

在固定列平均的合成 6400 层剖面 $\eta_j=1.3+0.5\sin(2\pi(j+0.5)/N)$ 上缩放 $\delta A\to\lambda\delta A$（$\lambda\in\{0.5,0.6,0.7,0.8,0.9,1.0\}$，DUNE 1300 km、19 点能网格、NO ν），$n=1$–$4$ 对 E2 的误差斜率（拟合 $\lambda\ge0.7$）为 $1.9999/3.0545/4.0017/5.0502$，与预期 $2/3/4/5$ 一致（表 A3）。DUNE PREM 6400 层剖面诊断中 $n=1$–$3$ 斜率为 $1.9888/2.9872/4.0058$；$n=4$ 误差 $5.9\times10^{-12}$–$1.9\times10^{-11}$ 处于分层参照双精度舍入底（约 $10^{-11}$），不拟合其斜率，误差表保留。

### 4.4 PREM 层数收敛

DUNE NO ν 的相邻层数最大概率差（表 A4）：11 点抽查为 $3.4013\times10^{-6}$（800→1600）、$1.4954\times10^{-6}$（1600→3200）、$2.8846\times10^{-7}$（3200→6400）；91 点全网格为 $4.3512\times10^{-6}$、$1.9014\times10^{-6}$、$4.0813\times10^{-7}$。两种口径均显示 1600 层不足 $10^{-6}$、6400 层满足；Director #433 批准 6400 层作为主验收层数。T2HK/JUNO 顶层常密度弦的相邻层差 $\le7.3\times10^{-12}$。

### 4.5 四分支简并移动

在历史见证 B 基准（$L=300$ km、$E=1$ GeV、$\bar\eta=1.2844$、$\sin^22\theta_{23}=0.9$、$q_{\rm truth}=0.01$、$\delta_{\rm truth}=0$）上加入保持列平均的 20 层合成剖面 $\eta_j\propto1+0.35\sin(2\pi(j+0.5)/20)$；目标由 E2 分层精确解生成，根由 Magnus $n=4$ 求取。该诊断块按提案使用另列历史常数 $1.27/1.52\times10^{-4}$，不与冻结新理论常数混合。$\lambda=1$ 时 NO/IO × 上下八分圆四支各 2 解共 8 个不同解，最大残差 $6.103\times10^{-14}$，真值点 $n=4$ 对 E2 最大差 $4.542\times10^{-15}$；最大移动 $|\Delta q|=2.448\times10^{-6}$、$|\Delta\delta|=2.975\times10^{-3}$ rad；$\lambda=0.25/0.5/1$ 线性响应残差最大 $2.095\times10^{-9}$（q）与 $6.013\times10^{-7}$（δ）。canonical 独立结果对应残差 $5.34\times10^{-14}$、真值点 $4.56\times10^{-15}$。逐解表见表 A5。

### 4.6 常密度对照与同机计时

@quartz 在 canonical config SHA `cdce6629…5723` 下完成 DMP 2016 与 NuFast 2024 的常密度精度对照及同机 C++/Fortran 计时（run `0b74cfec` / `8c5160e`，表 A6）。对 E1 的最大绝对概率差（DUNE/T2HK/JUNO）：DMP 零阶 $2.384\times10^{-4}/2.551\times10^{-5}/5.825\times10^{-7}$；DMP W1（非幺正变体）$7.073\times10^{-6}/1.873\times10^{-7}/6.452\times10^{-11}$；NuFast N0 $4.002\times10^{-6}/9.303\times10^{-8}/7.099\times10^{-11}$；N1 $3.122\times10^{-11}/1.554\times10^{-14}/5.557\times10^{-14}$；N2 $4.330\times10^{-15}/3.553\times10^{-15}/4.030\times10^{-14}$。DUNE 原生中位数（ns）：DMP C++ 零阶/一阶 $132.79/141.70$；NuFast C++ N0/N1/N2 $29.70/23.46/25.78$；Fortran $34.64/29.38/32.00$（Apple clang 21.0.0、GNU Fortran 16.2.0，`-O3 -march=native`；DUNE N0 首块受系统负载影响，p10–p90 较宽：C++ `24.97–40.12` ns、Fortran `29.44–54.05` ns）。新理论 Magnus $n=4$ 的 Python/NumPy 单能量中位数为 $322.851/325.448/322.015$ ms（profile 另计 $1.389/1.354/1.638$ ms）；冻结树无新理论编译版实现，该 Python 计时不得与编译版 DMP/NuFast 的纳秒计时当作算法固有速度差。

## 5. 适用域与局限

- 适用域：三味活性中微子、标准带电流物质势、给定 PREM 弦几何与 $Y_e$、超相对论传播；展开按无量纲 $\eta_1$ 控制。DUNE 1300 km 弦 $\eta_1\approx0.080$，T2HK/JUNO 弦位于顶层恒密度区，$\eta_1=0$。本文验收覆盖 DUNE 0.5–5 GeV、T2HK 0.1–1.5 GeV 与 JUNO 2–8 MeV；其他基线、能量或剖面须重新验收。
- 截断与层离散：$n=4$ 对 E2 的残差为 $10^{-11}$ 量级；PREM 800/1600/3200/6400 层收敛表（表 A4）显示 1600 层不足 $10^{-6}$、主验收 6400 层满足（3200→6400 全网格 $4.08\times10^{-7}$、11 点抽查 $2.88\times10^{-7}$），层离散误差已压低到阈值以下。地核穿越或 $\eta_1$ 较大的剖面，低阶截断可能不足，应选择更高阶或分层参照。
- 物理剖面效应与数值误差分离：DUNE E1–E2 差 $4.145\times10^{-3}$ 是真实剖面效应；T2HK/JUNO 的 $10^{-11}$ 差为数值舍入。二者均不计入截断误差，也不作为提高阶数的依据。
- 四分支诊断使用历史见证 B 常数并保持列平均的合成剖面，不替代 DUNE PREM 上的实验 $\chi^2$ 拟合。

## 6. 结论

本文给出了以列平均三味常密度精确解为零阶、以密度剖面差值 $\delta A$ 为展开参数的 Magnus–Dyson 振荡矩展开，并给出了 $F_{ij}$ 复矩、$\Omega_1$–$\Omega_4$ 递推、严格幺正截断与四分支简并移动的一阶响应。冻结配置下 $n=4$ 在 DUNE/T2HK/JUNO 全网格九通道对 E2 的最大绝对差为 $1.868\times10^{-11}$（canonical 独立实现 $1.54\times10^{-11}$），$\delta A=0$ 对 E1 为 $2.78\times10^{-15}$，标准极限、$O(\lambda^{n+1})$ 缩放、双网格层数收敛与四分支八解移动检验全部通过；E1–E2 差按真实剖面物理效应单列。该展开与常密度 $\alpha/s_{13}$ 系列展开、数值分层 Magnus 方法互补，为长基线与 MeV 能区物质剖面效应提供了可解析追踪的振荡矩结构。

## 7. 数据、代码与引用

- 冻结配置与镜像：`theory-innovation/config/direction_a_config.json`、`theory-innovation/numerical/config.json`（SHA `cdce6629…5723`）。
- 主干实现与验证：`theory-innovation/code/profile_magnus.py`、`theory-innovation/validation/verify_theory.py`、`theory-innovation/validation/results/lane5_theory_validation.json`（`orx/magnus-dyson-a`/`integration`；验证结果生成于 `2093f90`，tracked run `fc653317-46c6-4f19-a7d3-404f6393f2b1`（`2093f90`）PASS；独立复跑 `1bdc3952-6f52-42d1-a9a0-a9375fda2d92`（`478ba7e`，数值字段与 `2093f90` 相同；`2093f90` 仅将 PREM 诊断 n=4 slope 置 null 并更新说明）亦 PASS）。
- 独立对照与计时：`theory-innovation/independent-check/`（`orx/l5-comparison` @ `8c5160e`，run `0b74cfec`）。
- 独立审计：`theory-innovation/audit/final_audit_report.md`（`orx/l5-audit` @ `b0fb62f`，含两次 tracked 复跑证据与最终集成状态）。
- 引用键见 `paper/references.bib`（25 条）。
