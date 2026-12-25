# 方向 A 解析推导复核：Magnus–Dyson 振荡矩展开（@argon）

本文件从 `integration` @ `0df3efd` 的 `theory-innovation/PROPOSAL.md` §3 出发做独立推导复核，并列出供 @basalt/@xenon/@prism 在实现与理论文章中使用/核实的约定与一处必须修正的极限表述。本目录只新增文件，不改动冻结复现目录、`integration` 原有文件或 `main`。

## 1. 起点与精确分解

质量平方单位下的味基哈密顿量为

$$
\mathcal H(s)=U\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})\,U^\dagger
+A(s)\,E_{ee},\qquad
E_{ee}=\mathrm{diag}(1,0,0),
$$

演化 $S(L)=\mathcal T\exp[-i\kappa\int_0^1\mathcal H(s)\,ds]$，其中 $\kappa$ 由配置冻结（若用 $1.2669\ldots$ 或 $1.267$ 的相位换算，理论、E1、E2 与对照必须共用同一常数）。令 $A(s)=\bar A+\delta A(s)$、$\bar{\mathcal H}=\mathcal H_{\rm vac}+\bar A E_{ee}=W\Lambda W^\dagger$、$\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}$。定义

$$
S(s)=\bar S(s)\,U_I(s).
$$

对 $s$ 求导得相互作用绘景演化方程

$$
\frac{dU_I}{ds}=-i\kappa\,\delta A(s)\,\hat E(s)\,U_I(s),\qquad
\hat E(s)=\bar S^\dagger(s)E_{ee}\bar S(s).
$$

在 $W$ 基中

$$
(W^\dagger \hat E(s)W)_{ij}=e^{i\kappa s(\lambda_i-\lambda_j)}G_{ij},
\qquad
G_{ij}\equiv(W^\dagger E_{ee}W)_{ij}=W^*_{ei}W_{ej}=G_{ji}^*.
$$

因此 $U_I(1)=\mathcal T\exp[-i\kappa\int_0^1\delta A(s)\hat E(s)\,ds]$，与 PROPOSAL §3.2 一致；最终

$$
S(L)=\bar S(1)\,U_I(1)=\bar S(1)\exp\Omega,\qquad
\Omega=\sum_{n\ge1}\Omega_n.
$$

## 2. Magnus 系数的独立核对

令 $A_I(s)\equiv -i\kappa\,\delta A(s)\hat E(s)$，则 $U_I'=A_I U_I$，且 $A_I^\dagger=-A_I$。$U_I$ 的 Magnus 生成元满足标准递推（Bernoulli 数 $B_0=1,\ B_1=-\tfrac12,\ B_2=\tfrac16,\ B_3=0,\ B_4=-\tfrac1{30}$）：

$$
\frac{d\Omega}{ds}=A_I(s)-\frac12[\Omega,A_I]
+\frac1{12}\big[\Omega,[\Omega,A_I]\big]
-\frac1{720}\big[\Omega,[\Omega,[\Omega,[\Omega,A_I]]]\big]+\cdots
$$

按 $A_I$ 的幂次展开 $\Omega=\sum_{n\ge1}\Omega_n$，到四阶为

$$
\Omega_1' = A_I,
$$

$$
\Omega_2' = -\frac12[\Omega_1,A_I],
$$

$$
\Omega_3' = -\frac12[\Omega_2,A_I]+\frac1{12}\big[\Omega_1,[\Omega_1,A_I]\big],
$$

$$
\Omega_4' = -\frac12[\Omega_3,A_I]
+\frac1{12}\Big(\big[\Omega_1,[\Omega_2,A_I]\big]+\big[\Omega_2,[\Omega_1,A_I]\big]\Big).
$$

注意五阶项中的 $B_4$ 项只进入 $\Omega_5$，不影响 $\Omega_1$–$\Omega_4$。

积分后前两阶为

$$
\Omega_1=-i\kappa\int_0^1 ds\,\delta A(s)\,\hat E(s)
=-i\kappa\,W\left[G_{ij}\int_0^1 ds\,\delta A(s)e^{i\kappa s(\lambda_i-\lambda_j)}\right]_{ij}W^\dagger,
$$

$$
\Omega_2=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1}ds_2\,
\delta A(s_1)\delta A(s_2)\,\big[\hat E(s_1),\hat E(s_2)\big],
$$

即 PROPOSAL §3.3 的 $\Omega_1$、$\Omega_2$ 公式：符号、$1/2$ 因子、有序积分区域与 $F_{ij}$ 的相位约定均核对一致。记

$$
F_{ij}=\int_0^1 ds\,\delta A(s)\,e^{i\kappa s(\lambda_i-\lambda_j)},
\qquad F_{ji}=F_{ij}^*,
$$

则 $\Omega_1$ 在 $W$ 基中就是 $-i\kappa[G_{ij}F_{ij}]$，是反厄米矩阵；一般每个 $\Omega_n$ 都是反厄米矩阵，因此任意截断 $\Omega^{(n)}=\sum_{k=1}^n\Omega_k$ 给出

$$
S_n(L)=\bar S(1)e^{\Omega^{(n)}} = W e^{-i\kappa\Lambda}e^{\Omega_W^{(n)}}W^\dagger,
\qquad S_n^\dagger S_n=I
$$

精确成立（在数值误差内）。这里 $\Omega_W^{(n)}=W^\dagger\Omega^{(n)}W$，实现时建议全程在 $W$ 基构造 $\Omega_W^{(n)}$，最后与 $e^{-i\kappa\Lambda}$ 相乘再作 $W(\cdot)W^\dagger$，可减少一次相似变换并保持反厄米性。

### 2.1 前两阶的显式实现掩码

在 $W$ 基中令 $K_{ij}(s)=e^{i\kappa s(\lambda_i-\lambda_j)}$、$B_{ij}(s)=G_{ij}K_{ij}(s)$。则

$$
(\Omega_{1,W})_{ij}=-i\kappa G_{ij}F_{ij},
$$

$$
(\Omega_{2,W})_{ij}=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1}ds_2\,
\delta A(s_1)\delta A(s_2)\sum_{k=1}^3
\big[B_{ik}(s_1)B_{kj}(s_2)-B_{ik}(s_2)B_{kj}(s_1)\big].
$$

数值实现按排序积分（或 Gauss–Legendre 张量积加 $s_1>s_2$ 掩码）即可。若用离散 $M$ 层常密度剖面，必须保证 $\sum_\ell \delta A_\ell\Delta s_\ell=0$ 且层数加倍收敛；不得把参考层数误差混入截断阶数检验。

### 2.2 $n=1$–$4$ 缩放检验的独立数值核对

`check_magnus_recursion.py` 用随机 $3\times3$ 复厄米矩阵多项式 $B(s)$ 和缩放参数 $\varepsilon$，把上述 $\Omega_1$–$\Omega_4$ 递推与高精度直接乘积演化比较，拟合 $n=1$–$4$ 的误差斜率；同时检验每个 $\Omega_n$ 反厄米性与截断指数化的幺正性。该脚本只验证代数/实现约定，不替代 @xenon 在生产代码与冻结配置上的验收。当前运行结果（`magnus_recursion_check.json`）：拟合斜率为 `1.9585/3.0545/3.9708/5.0095`（预期 2/3/4/5），$\Omega_n$ 反厄米残差 `0.0`，截断指数化幺正残差 `3.36e-16`。

## 3. 必须修正的极限表述（s13→0）

PROPOSAL §4.3 第 1 条写“$s_{13}\to0$ 时 $P_{\mu e}\to0$”。这在三味带有非零太阳混合角的模型中不成立：当 $\theta_{13}=0$ 时，$U_{e3}=0$，但 $\nu_e$ 仍通过 $\theta_{12}$ 与 $\nu_1,\nu_2$ 耦合，$\nu_\mu\to\nu_e$ 存在太阳驱动的 $\alpha^2$ 出现概率（正是 BMV Eq.(9) 在 $x=0$ 时保留的 $y^2g^2$ 项）：

$$
P_{\mu e}\big|_{s_{13}=0}\neq0
$$

（常密度基质中为两味太阳–物质振荡乘以 $\cos^2\theta_{23}$ 及相应传播因子）。因此正确的极限检验应写成：

1. $\theta_{13}\to0$ 时，由 $s_{13}$ 主导的大气项与干涉项按 $O(s_{13})$ 消失，总概率回到精确的太阳–物质两味子块结果（对系数 $\cos^2\theta_{23}$），**不应断言 $P_{\mu e}\to0$**；
2. $P_{\alpha\alpha}$ 连续、$S_n^\dagger S_n=I$、行和保持 1；
3. 若需一个趋于 0 的出现通道检查，应使用与 $s_{13}$ 成正比的量（例如在 $\alpha\to0$ 后再取 $s_{13}\to0$，或检查 $P_{\mu e}-P_{\mu e}^{\rm solar}$ 随 $s_{13}$ 的阶数）。

`check_magnus_recursion.py` 在示意常密度点（$L=1300$ km、$E=2$ GeV、$\eta=2.5$、$\theta_{12}=0.5\arcsin\sqrt{0.8}$、$\theta_{23}=\pi/4$，非冻结验收点）给出 $s_{13}=0$ 时 $P_{\mu e}=1.333\times10^{-3}$ 的非零见证（$q_{13}=0.01$ 时为 $8.198\times10^{-3}$），供 @xenon/@prism 修正回归断言与文章表述。

## 4. 适用域、收敛与常数约定

1. **无量纲相位范数**：$\eta_1=\kappa\int_0^1|\delta A(s)|\,ds$，$\eta_\infty=\kappa\max_s|\delta A(s)|$。因 $\hat E(s)$ 是秩 1 投影 $E_{ee}$ 的幺正共轭，其谱范数为 1，故 $\|A_I(s)\|_2=\kappa|\delta A(s)|$，$\eta_1=\int_0^1\|A_I(s)\|_2\,ds$。Magnus 级数的标准收敛判据与适用域应在文章中引用原始定理并结合数值 $\lambda$-缩放检验说明；不同剖面和物质的相位振荡会改变不同阶项的实际大小，不能只用 $\eta_\infty$ 判断。
2. **常数与单位**：PROPOSAL 同时出现 $1.267$ 与 $1.27$ 的示例。新理论必须把相位换算常数（建议由 $2\times1.26693268\ldots$ 给出并在配置中冻结为完整精度，或明确采用声明值）与 $c_A$ 固定在同一配置文件中，理论、E1、E2、DMP/NuFast 对照与文章只引用该配置；历史复现常数不得混入新理论默认配置。
3. **分解约定**：$U=R_{23}\Gamma_\delta R_{13}(0)\Gamma_\delta^\dagger R_{12}$ 中需明确 $\Gamma_\delta=\mathrm{diag}(1,1,e^{i\delta})$ 与 $R_{13}(0)$ 的定义，核对与 BMV Eq.(5)/PDG 的 $\delta$ 符号一致，避免 $U\to U^*$ 反中微子映射时出现 $\delta$ 符号歧义。
4. **近似边界**：本方法只截断 $\delta A$ 的 Magnus/Dyson 级数；它不引入 BMV 的 $\alpha$、$s_{13}$ 展开，因此在 JUNO $2$–$8$ MeV 能区只要常密度本征分解与 $\eta_1$ 收敛条件满足即可使用。若低阶 $n=4$ 在冻结基准未达 $10^{-6}$，按 Director #395 先停下报告并提交提高阶数申请，不得自行调阶或改靶。
5. **E1 与 E2 的比较口径（与 @prism #411 一致）**：E1 是在列平均密度 $\bar A$ 处的常密度精确解，只用于 $\delta A\equiv0$ 模式验证（理论应与 E1 一致到实现精度，例如 $\le10^{-10}$），以及用于隔离/量化真实剖面效应；对非零 PREM 剖面，E1 与理论/E2 的差是真实剖面物理效应（DUNE 约 $10^{-3}$–$10^{-2}$ 量级），不能当成 Magnus 截断误差或 $n=4$ 未达标的依据。PREM 剖面模式的 $n=4$ 截断验收应与 E2 分层精确参照比较（目标 $\le10^{-6}$）；E1 对照结果应作为“常密度近似 vs PREM 剖面效应”单列在验证输出与文章中。同样，JUNO 能区直接使用常密度本征基而不依赖 BMV 小角展开；$\eta_1$ 数值与适用域由 @xenon/@prism 的冻结配置计算与审计确认。

## 5. 一阶矩与简并移动的线性响应

一阶近似下 $S=S^{(0)}(I+\Omega_1)+O(\delta A^2)$，其中

$$
\delta S\equiv S-S^{(0)}\big|_{\text{一阶}}
=S^{(0)}\Omega_1
=-i\kappa\,W e^{-i\kappa\Lambda}\big[G_{ij}F_{ij}\big]W^\dagger .
$$

因此任意味通道概率的一阶响应为

$$
\delta P_{\beta\alpha}=2\,\mathrm{Re}\!\left(S^{(0)*}_{\beta\alpha}\,\delta S_{\beta\alpha}\right)
=2\kappa\,\mathrm{Im}\!\left(S^{(0)*}_{\beta\alpha}\,
\big(W e^{-i\kappa\Lambda}[G_{ij}F_{ij}]W^\dagger\big)_{\beta\alpha}\right).
$$

该式把剖面形状仅通过三个频率 $\kappa(\lambda_i-\lambda_j)$ 的复矩 $F_{ij}$ 引入；对两段/多段常密度剖面，改变位置只改变 $F_{ij}$ 的相位，验证 ∂P/∂F 的线性组合和四分支八解移动可用此式作为解析基准。二阶及更高阶由 §2 递推同样给出与 $F$ 的嵌套矩关系，具体简并移动曲线/求根由 @xenon/@quartz 的数值实现与 @prism 审计完成。

## 6. 与复现验收的关系

本复核不改变 `integration` @ `0df3efd` 的复现验收；新理论使用独立配置与独立目录。文章中引用 BMV 2002 的 Eqs.(4)、(6)–(16) 与 Appendix A 时仍保持原文件名、页码与历史常数说明；与本方法相关的新公式（$\Omega_1$–$\Omega_4$、一阶响应、$s_{13}$ 极限修正）以本文件和后续主干实现为准。

## 7. 复核清单（供 @basalt/@xenon/@prism 对照）

- [ ] 配置中明确冻结相位换算常数、$c_A$、NuFit-7.0 参数表、实验基线/能量网格、PREM 版本/几何/$Y_e$/层数约定。
- [x] $\Omega_1,\Omega_2$ 的符号、相位、$1/2$ 因子与有序积分区域已独立核对一致（本文件 §2）。
- [x] $\Omega_3,\Omega_4$ 递推式由 Magnus 微分递推给出，并给出 $W$ 基实现形式与反厄米性论证（本文件 §2）。
- [ ] 在冻结配置上运行 $n=1$–$4$ 的 $\lambda$-缩放斜率拟合，报告拟合斜率与残差（@xenon 主实现 + @prism 独立复核）。
- [ ] 修正 $s_{13}\to0$ 极限断言：改为回到太阳–物质两味结果并检查 $s_{13}$ 主导项消失，而非 $P_{\mu e}\to0$。
- [ ] E1/E2 参照统一常数与几何；核对 DUNE 0.5–5 GeV、T2HK 0.1–1.5 GeV、JUNO 2–8 MeV 九通道绝对/相对误差与 $n=4$ 是否达到 $10^{-6}$；按 §4 第 5 条分别报告 $\delta A=0$ 对 E1、PREM 剖面对 E2 以及常密度 E1 对 PREM 的物理剖面差异，避免混用验收对象。
- [ ] 与 DMP（补二阶或明确标注阶数）和 NuFast 的同机/同编译选项精度速度表；纯 Python 计时须标注语言差异。
- [ ] 四分支八解在剖面变化下的解数、去重、残差与移动表；一阶响应公式与有限差分对照。
