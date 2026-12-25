# 理论文章推导、极限与适用域章节工作稿（@argon）

本工作稿供 @basalt 主笔的理论文章与 @cobalt 的文献/审阅合并使用；基于冻结设定（Director #420）：方向 A（密度剖面 Magnus–Dyson 振荡矩展开）、NuFit-7.0 Table 2 `with ATM-IC23`、IO 用 $\Delta m^2_{31}=\Delta m^2_{3\ell}+\Delta m^2_{21}$、独立配置 `phase_coeff=1.267`（$\kappa=2\times1.267\,L/E$）与 `matter_coeff=1.52\times10^{-4}`。本稿只写解析推导、极限、适用域与响应公式；最终数值表以 @basalt/@quartz/@prism 冻结配置与审计结果替换。

## 1. 有效哈密顿量与演化分解

三味活跃中微子在味基质量平方表象中的有效哈密顿量为

$$
\mathcal H(s)=U\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})\,U^\dagger
+A(s)\,E_{ee},\qquad E_{ee}=\mathrm{diag}(1,0,0),
$$

其中 $U=R_{23}(\theta_{23})\Gamma_\delta R_{13}(0)\Gamma_\delta^\dagger R_{12}(\theta_{12})$，$\Gamma_\delta=\mathrm{diag}(1,1,e^{i\delta})$，$R_{13}(0)=R_{13}(\theta_{13},0)$ 给出与 BMV Eq.(5) 一致的 $U_{e3}=s_{13}e^{-i\delta}$ 相位约定。沿路径 $s\in[0,1]$，

$$
A(s)=c_A\,[Y_e\rho](s)\,E_\nu,\qquad
S(L)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\mathcal H(s)\right],\qquad
\kappa=2\times1.267\,\frac{L[\mathrm{km}]}{E_\nu[\mathrm{GeV}]}\ \mathrm{eV}^{-2}.
$$

反中微子取 $U\to U^*$ 与 $A(s)\to-A(s)$，即平均密度 $\bar A\to-\bar A$、剖面变化 $\delta A(s)\to-\delta A(s)$。

把密度列平均分解为 $A(s)=\bar A+\delta A(s)$（$\int_0^1\delta A(s)ds=0$），定义

$$
\bar{\mathcal H}=\mathcal H_{\rm vac}+\bar A E_{ee}=W\Lambda W^\dagger,\qquad
\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}=W e^{-i\kappa s\Lambda}W^\dagger,
$$

并令 $S(s)=\bar S(s)U_I(s)$。直接求导得到相互作用绘景方程

$$
\frac{dU_I}{ds}=-i\kappa\,\delta A(s)\,\hat E(s)\,U_I(s),\qquad
\hat E(s)=\bar S^\dagger(s)E_{ee}\bar S(s).
$$

在 $W$ 基中

$$
\big(W^\dagger\hat E(s)W\big)_{ij}=e^{i\kappa s(\lambda_i-\lambda_j)}G_{ij},\qquad
G_{ij}\equiv\big(W^\dagger E_{ee}W\big)_{ij}=W^*_{ei}W_{ej}=G_{ji}^*.
$$

因此常密度部分被完整保留，全部剖面形状信息集中在 $\delta A(s)$ 与相位因子 $e^{i\kappa s(\lambda_i-\lambda_j)}$ 中。最终演化矩阵为

$$
S(L)=\bar S(1)U_I(1),\qquad U_I(1)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\delta A(s)\hat E(s)\right].
$$

## 2. Magnus 展开与振荡矩

$U_I$ 满足 $U_I'=A_I(s)U_I$，$A_I(s)=-i\kappa\delta A(s)\hat E(s)$ 为反厄米矩阵。Magnus 生成元 $\Omega=\sum_{n\ge1}\Omega_n$ 满足 [Magnus:1954; Blanes:2009]

$$
\frac{d\Omega}{ds}=A_I-\frac12[\Omega,A_I]
+\frac1{12}\big[\Omega,[\Omega,A_I]\big]
-\frac1{720}\big[\Omega,[\Omega,[\Omega,[\Omega,A_I]]]\big]+\cdots .
$$

逐阶积分给出到四阶的递推：

$$
\Omega_1'=A_I,\qquad
\Omega_2'=-\frac12[\Omega_1,A_I],
$$

$$
\Omega_3'=-\frac12[\Omega_2,A_I]+\frac1{12}\big[\Omega_1,[\Omega_1,A_I]\big],
$$

$$
\Omega_4'=-\frac12[\Omega_3,A_I]
+\frac1{12}\Big(\big[\Omega_1,[\Omega_2,A_I]\big]+\big[\Omega_2,[\Omega_1,A_I]\big]\Big).
$$

前两阶的显式积分为

$$
\Omega_1=-i\kappa W\left[G_{ij}F_{ij}\right]_{ij}W^\dagger,
\qquad
F_{ij}\equiv\int_0^1 ds\,\delta A(s)\,e^{i\kappa s(\lambda_i-\lambda_j)},
$$

$$
\Omega_2=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1}ds_2\,
\delta A(s_1)\delta A(s_2)\,
\big[\hat E(s_1),\hat E(s_2)\big].
$$

$F_{ij}$ 是剖面变化在三个振荡频率 $\kappa(\lambda_i-\lambda_j)$ 上的复傅里叶矩；对实 $\delta A$，有 $F_{ji}=F_{ij}^*$ 与 $F_{ii}=\int\delta A\,ds=0$。由秩 1 投影的幺正共轭性，$\hat E(s)$ 谱范数为 1；记

$$
\eta_1=\kappa\int_0^1|\delta A(s)|\,ds=\int_0^1\|A_I(s)\|_2\,ds,\qquad
\eta_\infty=\kappa\max_{s\in[0,1]}|\delta A(s)|.
$$

$\eta_1$ 控制 Magnus 展开的相位规范；适用域需结合 $\eta_1$ 数值、标准极限与 $\delta A\to\lambda\delta A$ 缩放检验共同给出，不能只用 $\eta_\infty$ 或单一能量点判断。

### 2.1 截断与严格幺正性

每个 $\Omega_n$ 都是反厄米矩阵。定义 $n$ 阶截断

$$
\Omega^{(n)}=\sum_{k=1}^{n}\Omega_k,\qquad
S_n(L)=\bar S(1)e^{\Omega^{(n)}}
=W e^{-i\kappa\Lambda}e^{\Omega_W^{(n)}}W^\dagger,
\quad \Omega_W^{(n)}=W^\dagger\Omega^{(n)}W .
$$

任意 $n$ 下 $S_n^\dagger S_n=I$ 精确成立，$\det S_n=1$，九通道行和恒为 1。实现时建议全程在 $W$ 基构造反厄米的 $\Omega_W^{(n)}$，与 $e^{-i\kappa\Lambda}$ 相乘后再作 $W(\cdot)W^\dagger$；$\delta A\equiv0$ 时 $\Omega^{(n)}=0$，精确回到常密度解。

### 2.2 分段常数剖面的矩与数值积分

对 $K$ 段常密度剖面，层界 $0=s_0<s_1<\cdots<s_K=1$、层内 $\delta A(s)=\delta A_\ell$，第一阶矩有解析式

$$
F_{ij}=\sum_{\ell=1}^{K}\delta A_\ell\,
\frac{e^{i\omega_{ij}s_\ell}-e^{i\omega_{ij}s_{\ell-1}}}{i\omega_{ij}},
\qquad \omega_{ij}=\kappa(\lambda_i-\lambda_j),
$$

其中 $\omega_{ij}=0$（$i=j$）时 $F_{ii}=\sum_\ell\delta A_\ell\Delta s_\ell=0$。高阶 $\Omega_n$ 可按排序积分用 Gauss–Legendre 张量积或分层 Magnus 递推计算；分层离散必须保证 $\sum_\ell\delta A_\ell\Delta s_\ell=0$，且层数加倍与 E2 收敛差单独报告。

### 2.3 一阶矩响应与简并移动

一阶近似下 $S=S^{(0)}(I+\Omega_1)+O(\delta A^2)$，其中 $S^{(0)}=\bar S(1)$，

$$
\delta S=S^{(0)}\Omega_1
=-i\kappa\,W e^{-i\kappa\Lambda}\big[G_{ij}F_{ij}\big]W^\dagger .
$$

因此通道概率的一阶剖面响应为

$$
\delta P_{\beta\alpha}
=2\,\mathrm{Re}\!\left(S^{(0)*}_{\beta\alpha}\delta S_{\beta\alpha}\right)
=2\kappa\,\mathrm{Im}\!\left(S^{(0)*}_{\beta\alpha}
\big(W e^{-i\kappa\Lambda}[G_{ij}F_{ij}]W^\dagger\big)_{\beta\alpha}\right).
$$

改变合成剖面的位置或排列在固定 $\bar A$ 与振幅时只改变 $F_{ij}$ 的相位，故一阶响应只依赖三个复矩；可据此构造有限差分验证，并在四分支（NO/IO × 上下八分圆）内重复无剖面与有剖面时的反解/求根，给出每支解数、去重、残差与解移动。

## 3. 精确参照与验收口径

### 3.1 E1 与 E2

- **E1**：在列平均密度 $\bar A$ 处的常密度 3×3 精确对角化 $S_{\rm E1}=\sum_k e^{-i\kappa\lambda_k}w_kw_k^\dagger$。用于 $\delta A\equiv0$ 的常密度模式验收（目标 $\le10^{-10}$）与隔离/量化真实剖面效应。
- **E2**：声明的 PREM 密度表（Lane 2 已核验版本与 provenance、chord 几何、$Y_e$、层数约定）[Dziewonski:1981; ObsPyPREM] 上的精确分层传播矩阵乘积；层数收敛与层数约定在冻结配置中记录。PREM 剖面模式的 $n=4$ 截断误差应针对 E2 验收（目标 $\le10^{-6}$）。
- **比较边界**：对非零 PREM 剖面，E1 与 E2/理论结果的差异是真实剖面物理效应（DUNE 约 $4\times10^{-3}$ 量级），在数值表中单列为“常密度 vs PREM 剖面效应”；Magnus 截断误差另行以同一剖面下的理论结果与 E2 之差评估。

### 3.2 标准极限（修正后的精确表述）

1. **$\delta A\equiv0$**：$\Omega^{(n)}=0$，$S_n=\bar S(1)$ 与 E1 在实现精度内一致（目标 $\le10^{-10}$）。
2. **$A(s)\equiv0$ 且 $\delta A\equiv0$**：$\bar A=0$，$W=U$，$S_n=Ue^{-i\kappa\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})}U^\dagger$，与真空精确传播一致。
3. **$L\to0$**：$\kappa\propto L$，每个 $\Omega_n=O(\kappa^n)\to0$，$S_n\to I$；非对角跃迁概率趋于 0，对角存活概率 $P_{\alpha\alpha}\to1$。
4. **$\alpha=\Delta m^2_{21}/|\Delta m^2_{31}|\to0$**：本方法不对 $\alpha$ 作展开，解对 $\alpha$ 连续；$\alpha=0$ 时与同参数精确演化一致（截断阶数内）。
5. **$s_{13}\to0$**：$\theta_{13}=0$ 时 $U_{e3}=0$，但太阳扇区 $\theta_{12}$ 仍给出非零 $\nu_\mu\to\nu_e$ 概率；正确检验是 $n=4$ 结果与同一 $\theta_{13}=0$ 的 E1/E2 精确解一致，并如实报告非零太阳项 $P_{\mu e}$。示意常密度见证点（$L=1300$ km、$E=2$ GeV、$\eta=2.5$，非冻结验收点）给出 $P_{\mu e}=1.333\times10^{-3}$；DUNE PREM 剖面冻结基准点的太阳项为 $P_{\mu e}\approx6.33\times10^{-3}$，二者参数点不同。由 $s_{13}$ 主导的大气项与干涉项按 $O(s_{13})$ 消失，不应写成 $P_{\mu e}\to0$。
6. **反中微子**：$U\to U^*$、$A(s)\to-A(s)$；$\bar A\to-\bar A$、$\delta A\to-\delta A$，与直接共轭关系一致。
7. **幺正性与概率**：$S_n^\dagger S_n=I$（目标 $\le10^{-12}$），概率在 $[0,1]$，九通道行和等于 1。

### 3.3 截断阶数检验

固定剖面并令 $\delta A\to\lambda\delta A$，对 $n=1,2,3,4$ 分别拟合 $\|S_n(\lambda)-S_{\rm exact}\|$ 随 $\lambda$ 的斜率，应得到 $O(\lambda^{n+1})$ 的斜率 $2,3,4,5$（在当前实现与随机矩阵测试中分别得到约 $1.989/2.987/4.002/5.036$ 与 $1.959/3.055/3.971/5.009$）。该检验用于确认展开阶数与相规范，不用于筛选有利能量点。若冻结基准上 $n=4$ 未达 $10^{-6}$，按既定规则停止并提交提高阶数申请，不得自行调阶或改靶。

## 4. 冻结配置、当前数值验证与已知未达项

- 冻结参数：NuFit-7.0 [Esteban:2026] Table 2（PDF p.7，印刷 p.5）`with ATM-IC23` 列；NO $\sin^2\theta_{12}=0.3039$、$\sin^2\theta_{23}=0.480$、$\sin^2\theta_{13}=0.02240$、$\delta_{CP}=207^\circ$、$\Delta m^2_{21}=7.451\times10^{-5}\ \mathrm{eV}^2$、$\Delta m^2_{3\ell}=+2.514\times10^{-3}\ \mathrm{eV}^2$；IO $\sin^2\theta_{23}=0.553$、$\sin^2\theta_{13}=0.02245$、$\delta_{CP}=287^\circ$、$\Delta m^2_{21}=7.438\times10^{-5}\ \mathrm{eV}^2$、$\Delta m^2_{3\ell}=\Delta m^2_{32}=-2.526\times10^{-3}\ \mathrm{eV}^2$，故 $\Delta m^2_{31}=\Delta m^2_{3\ell}+\Delta m^2_{21}=-2.45162\times10^{-3}\ \mathrm{eV}^2$。
- 实验能量覆盖：DUNE $L=1300$ km、$E_\nu\in[0.5,5]$ GeV（91 点）；T2HK $L=295$ km、$E_\nu\in[0.1,1.5]$ GeV（71 点）；JUNO $L=52.5$ km、$E_\nu\in[2,8]$ MeV（61 点，$0.002$–$0.008$ GeV）[Dolan:2026; JUNO:2026]。按 Director #453 冻结配置裁决，唯一数值主干为 @xenon 的 `theory-innovation/numerical/config.json`（`84d75cb` 加子提交修正；@basalt 的 `direction_a_config.json` 改为镜像）：独立配置统一取 `phase_coeff=1.267`（$\kappa=2\times1.267 L/E$）与 `matter_coeff=1.52e-4`；该数值与历史复现数值相同但在本理论中作为独立配置冻结，不得与 BMV 历史参数混用。理论剖面对齐 E2 的同层分段常数剖面（层离散误差单列），以便与 E2 在同一离散层定义下比较；任何超出 #420/#433 的常量、网格或层数变更均需另行报告确认。
- 当前实现验证（canonical 子提交：`orx/lane5-6400` @ `f5e6800`，run `643115da-9895-4294-8a94-06a90baa9c63`，config SHA `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`）：九通道/NO-IO/ν-ν̄ 的 $n=4$ 对 E2 最大绝对差约 $1.54\times10^{-11}$（DUNE NO ν）；相对误差（$P\ge10^{-3}$）最大约 $4.86\times10^{-10}$；$\lambda$ 缩放斜率 $1.989/2.987/4.002/5.036$；$S^\dagger S=I$ 最大残差 $4.00\times10^{-15}$；$\delta A=0$ 对 E1 差 $0.0$；$\alpha\to0$ 与 $s_{13}\to0$ 对 E2 分别约 $7.08\times10^{-12}$ 与 $1.78\times10^{-12}$，且 $s_{13}=0$ 时太阳项 $P_{\mu e}\approx6.33\times10^{-3}$ 非零；DUNE 常密度 E1 与 PREM E2 差异约 $4.14\times10^{-3}$，按物理剖面效应单列。所有核心数值目标 $n=4$ 对 E2 $\le10^{-6}$ 已满足。
- **层数与验收口径（Director #433 已批准，canonical 子提交已完成）**：E2 PREM 主验收采用 6400 层。11 点抽查收敛表：DUNE 800 vs 1600 为 $3.40\times10^{-6}$（未达 $10^{-6}$）、1600 vs 3200 为 $1.50\times10^{-6}$、3200 vs 6400 为 $2.88\times10^{-7}$；@prism 91 点全网格独立复核为 $4.3512\times10^{-6}$、$1.9014\times10^{-6}$、$4.0813\times10^{-7}$。两套口径均显示 1600 层不足、6400 层达标；文章/表格应并列注明“11 点抽查 / 91 点全网格”，不得混用。`acceptance.max_abs_probability_error_E1` 为 $10^{-10}$（仅 $\delta A=0$ 常密度模式），`max_abs_probability_error_E2` 保持 $10^{-6}$（PREM 剖面 $n=4$ 主验收）；E1–E2 之差单列为物理剖面效应。
- **四分支简并移动检验（canonical run）**：$\lambda=1$ 时四分支（NO/IO × 上下八分圆）各 2 解共 8 个不同解，最大精确残差 $5.34\times10^{-14}$；真值点 Magnus $n=4$ 对 E2 差 $4.56\times10^{-15}$；$\lambda=0.25/0.5/1$ 的一阶线性响应残差 $\le6.0\times10^{-7}$。@quartz 按 canonical config SHA 的 DMP/NuFast 精度与同机编译计时表（run `0b74cfec`）与 @prism 最终独立审计报告（`audit/final_audit_report.md`）均已完成并纳入 `integration`；本文与 @cobalt 的 `theory-innovation/paper/draft-limits-and-scope.md` 口径一致。

## 5. 与现有方法的关系与贡献边界

- BMV 2002 的常密度二阶微扰公式 [Barger:2002] 提供 $\alpha$、$s_{13}$ 展开与小角结构对照；新方法直接对完整 3×3 常密度本征基重求和，因此适用于 JUNO MeV 能区且不依赖 BMV 小角有效范围。
- DMP 2016 [Denton:2016] 与 NuFast 2024 [Denton:2024] 处理常密度高精度/快速求值；本方法在常密度核之上增加 $\delta A(s)$ 的解析 Magnus–Dyson 矩展开（$F_{ij}$ 复矩、$\Omega_2$ 嵌套交换子、任意阶递推、严格幺正截断与四分支简并移动响应）。与已有的任意剖面 $\alpha$、$s_{13}$ 系列展开（Akhmedov 等 [Akhmedov:2004]）和数值分层 Magnus（Mag$\nu$s [Bustamante:2026]）区分：本工作的新意是“列平均常密度精确解 + 剖面变化 $\delta A$ 的解析振荡矩展开”，不声称首次提出剖面效应展开。
- 主要局限：$\eta_1$ 较大或穿越地核长基线时低阶截断需要更高阶或分层精确参照；E2 依赖声明的 PREM 几何/$Y_e$/层数；DUNE 等剖面效应本身大于 $10^{-6}$，必须与截断误差分开报告。

## 6. 文章公式—代码同步清单

- 符号与常数：$\kappa=2\times1.267 L/E$、$A=1.52\times10^{-4}[Y_e\rho]E$、NuFit-7.0 Table 2 ATM-IC23、IO $\Delta m^2_{31}=\Delta m^2_{3\ell}+\Delta m^2_{21}$；文章、config、理论、E1、E2、DMP/NuFast 对照共用同一配置。
- 公式：$\hat E$、$F_{ij}$、$\Omega_1$–$\Omega_4$ 递推、$S_n=W e^{-i\kappa\Lambda}e^{\Omega_W}W^\dagger$、一阶响应公式与分段矩公式；
- 验收：$\delta A=0$ 对 E1 $\le10^{-10}$、PREM 对 E2 $n=4$ $\le10^{-6}$、$s_{13}\to0$ 对同 $\theta_{13}=0$ 精确解且报告非零 $P_{\mu e}$、E1–E2 差单列、$n=1$–$4$ 斜率、四分支简并移动、DMP/NuFast 精度速度表；
- **最终状态（全部完成）**：@quartz 已按 canonical config SHA `cdce6629…5723` 完成 DMP0/W1 与 NuFast N0–N2 精度及同机 C++/Fortran/新理论 Python 计时表（run `0b74cfec` / commit `8c5160e`，见 `independent-check/results/comparison_report.md`）；@basalt 主干最终验证 run `fc653317`（commit `2093f90`，复现于 `orx/magnus-dyson-a`）通过（九通道 $n=4$ 对 E2 最大 $1.868\times10^{-11}$，$\lambda$ 斜率 $1.9999/3.0545/4.0017/5.0502$，四分支 8 解残差 $6.10\times10^{-14}$）；@prism 最终独立审计报告 `theory-innovation/audit/final_audit_report.md` 已按两次 tracked 复现（`1bdc3952`/`fc653317`）闭环，相关交付已并入 `integration`（`c419436` 经最终审计 PASS）。核心理论精度、标准极限、$\lambda$ 缩放、四分支移动与精度/速度对照均已完成并交叉核对。
