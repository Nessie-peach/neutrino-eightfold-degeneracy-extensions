# 方向 A 推导稿：强子—物质剖面中的三味振荡 Magnus–Dyson 振荡矩展开

- 状态：主干推导稿（@basalt 主笔，@argon 解析复核中）；对应冻结配置 `theory-innovation/config/direction_a_config.json` 与主干代码 `theory-innovation/code/profile_magnus.py`。
- 本稿只采用用户 #395 批准的冻结设置：NuFit-7.0（arXiv:2612.27390）Table 2 参数（主变体 with ATM-IC23），独立新理论配置常数，方向 A。配置常数 `phase_coeff=1.267`、`matter_coeff=1.52×10⁻⁴`（数值上与历史复现值相同，但来自独立新理论配置与 Director #420/#433 冻结口径，不与历史 Table IV/BMV 参数混用；phase 历史复现取 1.27 而本理论取 1.267）。
- 与 BMV 2002 / DMP 2016 / NuFast 2024 的关系：BMV、DMP 对小参数 α=Δm²21/|Δm²31| 与 θ13 做逐阶展开；本理论以常密度列平均解为基准，对密度剖面对平均值的差值 δA(s) 做 Magnus–Dyson 展开，对 α、θ13 与平均物质势不截断，因此是正交方向的近似扩展。δA=0 时严格回到常密度 3×3 精确演化。

## 1. 有效哈密顿量与常数

味基中三味振荡哈密顿量（质量平方单位 eV²）为

$$
\mathcal H(s)=U\operatorname{diag}(0,\Delta m^2_{21},\Delta m^2_{31})U^\dagger+A(s)\,E_{ee},
\qquad
A(s)=c_A\,Y_e\rho(s)\,E_\nu,
$$

其中 $s=z/L\in[0,1]$，$U$ 为 PDG 参数化的 PMNS 矩阵，$E_{ee}=\operatorname{diag}(1,0,0)$。常数由冻结配置给出：

$$
c_\phi\equiv1.267,
\qquad
c_A\equiv1.52\times10^{-4}\ \frac{\mathrm{eV^2}}{(\mathrm{g/cm^3})\,\mathrm{GeV}} .
$$

说明：$c_A$ 的物理公式为 $2\sqrt2G_FN_A(\hbar c)^3\times10^{18}$（用 $G_F=1.1663788\times10^{-5}\ \mathrm{GeV^{-2}}$、$N_A=6.02214076\times10^{23}$ 得 $1.52649\times10^{-4}$），但 Director #420/#433 冻结新理论工作值 $1.52\times10^{-4}$；该值与历史复现数值相同属独立配置选择，理论、E1、E2 与对照均使用该冻结值。$c_\phi=1.267$ 与历史复现的 1.27 不同。

演化矩阵为

$$
S(L)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\mathcal H(s)\right],
\qquad
\kappa=\frac{2c_\phi L[\mathrm{km}]}{E_\nu[\mathrm{GeV}]}\ \mathrm{eV^{-2}} .
$$

反中微子采用 $U\to U^*$ 与 $A(s)\to-A(s)$（等价于 $Y_e\rho\to-Y_e\rho$ 与 $\delta\to-\delta$，质量排序 $h$ 不变）；味概率定义为

$$
P(\nu_\alpha\to\nu_\beta)=|S_{\beta\alpha}|^2 .
$$

## 2. 列平均基准与相互作用绘景

记列平均与剖面差值为

$$
\bar A=\int_0^1 A(s)\,ds,\qquad \delta A(s)=A(s)-\bar A,\qquad
\bar{\mathcal H}=\mathcal H_{\rm vac}+\operatorname{diag}(\bar A,0,0)=W\Lambda W^\dagger,
$$

其中 $\Lambda=\operatorname{diag}(\lambda_1,\lambda_2,\lambda_3)$。常密度基准传播矩阵为

$$
\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}=W e^{-i\kappa s\Lambda}W^\dagger .
$$

令 $S(L)=\bar S(1)U_I(1)$，则

$$
U_I(1)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\delta A(s)\,\hat E(s)\right],
\qquad
\hat E(s)=\bar S^\dagger(s)E_{ee}\bar S(s).
$$

在 $\bar{\mathcal H}$ 本征基中，记 $G=W^\dagger E_{ee}W$（$G_{ij}=W^*_{ei}W_{ej}$），$\omega_{ij}=\kappa(\lambda_i-\lambda_j)$，则

$$
\hat E_{ij}(s)=e^{i\omega_{ij}s}G_{ij}.
$$

定义相互作用绘景生成元（反厄米矩阵）

$$
B(s)=-i\kappa\,\delta A(s)\,\hat E(s).
$$

## 3. Magnus 展开与阶数递推

对 $U_I(1)=\exp\Omega$ 作 Magnus 展开 $\Omega=\sum_{k\ge1}\Omega_k$。一阶项由剖面振荡矩 $F_{ij}$ 给出：

$$
\Omega_1=-i\kappa\,W\left[(W^\dagger E_{ee}W)_{ij}F_{ij}\right]W^\dagger,
\qquad
F_{ij}=\int_0^1 ds\,\delta A(s)\,e^{i\kappa s(\lambda_i-\lambda_j)} .
$$

高阶项为嵌套矩与交换子积分：

$$
\Omega_2=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1} ds_2\,
\delta A(s_1)\delta A(s_2)\,[\hat E(s_1),\hat E(s_2)]\, .
$$

在任意剖面段上，$\Omega_k(s)$ 满足等价的一阶常微分递推（$\Omega_k(0)=0$）：

$$
\begin{aligned}
\Omega_1'(s)&=B(s),\\
\Omega_2'(s)&=\tfrac12[B(s),\Omega_1(s)],\\
\Omega_3'(s)&=\tfrac12[B(s),\Omega_2(s)]+\tfrac1{12}[\Omega_1(s),[\Omega_1(s),B(s)]],\\
\Omega_4'(s)&=\tfrac12[B(s),\Omega_3(s)]+\tfrac1{12}\big([\Omega_1(s),[\Omega_2(s),B(s)]]+[\Omega_2(s),[\Omega_1(s),B(s)]]\big).
\end{aligned}
$$

每个 $\Omega_k$ 都是反厄米矩阵，因此任意 $n$ 阶截断

$$
\Omega^{(n)}=\sum_{k=1}^n\Omega_k,\qquad
S_n(L)=W e^{-i\kappa\Lambda}\exp\!\big(W^\dagger\Omega^{(n)}W\big)W^\dagger
      =\bar S(1)\exp\!\big(W\Omega^{(n)}_{\rm eig}W^\dagger\big)
$$

满足 $S_n^\dagger S_n=I$ 到机器精度，行概率和恒为 1。等价地，在本征基中直接对 $\Omega_k$ 递推积分，再变换回味基。

- $n=1$：仅保留剖面傅里叶矩 $F_{ij}$ 的一阶修正。
- $n=2$：加入剖面二阶嵌套矩与交换子。
- $n=3,4$：按上述递推加入更高阶嵌套矩与交换子；$n=4$ 为冻结主验收阶数。
- 截断误差由无量纲剖面相位范数
  $\eta_1=\kappa\int_0^1|\delta A(s)|ds$ 控制，为 $O(\eta_1^{n+1})$；稠密剖面分段数不影响展开阶数，只影响积分精度。代码在连续 PREM 段的每一段上使用 DOP853（rtol=1e-11, atol=1e-13）逐段积分，避免跨密度跃变时积分器穿越不连续点。

## 4. 标准极限与自洽关系

1. **均匀剖面 δA≡0**：所有 $B(s)=0$，$\Omega_k=0$，$S_n=\bar S(1)$ 精确回到常密度 3×3 演化；$n=1$–4 结果相同。
2. **L→0**：$\kappa\to0$，$S_n\to I$，非对角概率为 0。
3. **A→0（η→0）**：$\bar A=0$、$\delta A=0$，$S_n$ 回到真空三味精确演化；对非均匀剖面同时按 $A\to0$ 缩放时所有 $\Omega_k\to0$。
4. **α→0（Δm²21→0）**：$\bar{\mathcal H}$ 与 $\hat E(s)$ 的 1–2 混合退化为单尺度，$S_n$ 回到对应的精确三味极限；n=4 的剩余误差只来自剖面差值的 $O(\eta_1^5)$ 截断。
5. **θ13→0（s13→0）**：$U_{e3}=0$ 时大气/干涉驱动的 $s_{13}$ 部分消失，但 $\Delta m^2_{21}\neq0$ 的太阳扇区仍给出非零 $P_{\mu e}$（两种质量排序/反中微子均如此）；正确验收是与同一 $\theta_{13}=0$ 的 E1/E2 精确解一致，并如实报告非零太阳项概率（不要求 $P_{\mu e}\to0$）。
6. **反中微子映射**：$P_{\bar\nu}(\eta,\delta)=P_\nu(-\eta,-\delta)$ 在解析式与代码中逐点成立，精确参照同样使用 $U^*$ 与 $-A$。
7. **消失与再现通道幺正性**：每行概率和与 1 的差在 $n\le4$ 全部满足 $<10^{-12}$。

## 5. 剖面约定、E1/E2 精确参照与适用域

- **冻结配置**：`theory-innovation/config/direction_a_config.json`（canonical `theory-innovation/numerical/config.json` 的镜像）。主参数为 NuFit-7.0（arXiv:2612.27390v1）Table 2（PDF p.7；印刷 p.5）的 with ATM-IC23 块；IO 的 $\Delta m^2_{32}=-2.526\times10^{-3}$ eV² 按 $\Delta m^2_{31}=\Delta m^2_{32}+\Delta m^2_{21}=-2.45162\times10^{-3}$ eV² 转换。能量网格为线性 91/71/61 点（DUNE 0.5–5 GeV、T2HK 0.1–1.5 GeV、JUNO 0.002–0.008 GeV）。
- **E1 常密度参照**：独立 3×3 厄米矩阵对角化，常数密度取 6400 层 PREM 弦剖面的层平均 $\eta$ 的列平均：DUNE 1300 km 为 $\eta=1.5347603095472824$（$\rho=3.0695206191$ g/cm³），T2HK 295 km 与 JUNO 52.5 km 为 $\rho=2.6$ g/cm³（$\eta=1.3$）。E1 仅用于 $\delta A=0$ 常密度模式验收（目标 $\le10^{-10}$）；DUNE 的 E1–E2 差约 `4.14×10⁻³` 是真实剖面效应，单列报告，不作为截断失败或提高阶数的依据。
- **E2 PREM 分层参照**：数据为 Lane 2 已核验 ObsPy PREM 表，SHA-256 `efd89609…73917f45`，来源提交 `92fd0283…`；弦两端位于半径 6371 km 球面，$Y_e=0.5$，主参照为 6400 个等长弦层、每层 4 点 Gauss 平均密度。Director #433 批准的收敛表（800/1600/3200/6400 层）：DUNE 91 点全网格相邻层数最大差分别为 `4.3512×10⁻⁶`、`1.9014×10⁻⁶`、`4.0813×10⁻⁷`（11 点子集为 `3.4013×10⁻⁶`、`1.4954×10⁻⁶`、`2.8846×10⁻⁷`）；800 vs 1600 未达 `10⁻⁶` 如实记录，3200 vs 6400 满足 `10⁻⁶`。主验收 $n=4$ 对 E2 目标 `≤10⁻⁶`。
- **理论剖面**：主数值主干与 E2 采用同一 6400 层分段常数弦剖面（每层 4 点 Gauss 平均），使 n=4 对 E2 的残差隔离 Magnus 截断误差；连续 PREM 插值弦剖面仅作为独立诊断，其与 6400 层离散剖面的差单列。对 DUNE 1300 km，弦最大深度约 33.24 km，穿过 PREM 表中 3 个密度段（ρ≈2.6、2.9、3.38 g/cm³）；T2HK 与 JUNO 弦仅位于表层 2.6 g/cm³ 常密度区，$\delta A=0$。
- **适用域**：三味活性中微子、标准带电流物质势、给定 PREM 弦几何与 $Y_e$、超相对论传播；展开只在密度差值较小时收敛（DUNE 1300 km 的 $\eta_1\approx0.080$；T2HK、JUNO 为 0）。地核穿越或 $\eta_1$ 较大时低阶截断可能不满足误差目标，本稿不声明其适用性。主验收只覆盖 DUNE 0.5–5 GeV、T2HK 0.1–1.5 GeV、JUNO 2–8 MeV；其他基线、能量或剖面须重新验收。

## 6. 数值验收指标与冻结命令

- 九通道最大绝对误差：`δA=0` 常密度模式对 E1 目标 `≤10⁻¹⁰`；PREM 6400 层剖面模式 n=4 对 E2 目标 `≤10⁻⁶`；E1–E2 差作为剖面物理效应单列。同时报告 $P_{\rm exact}\ge10^{-3}$、$\ge10^{-2}$ 的相对误差与分母下限 `1e-12` 的原始值。
- 收敛表：$n=1,2,3,4$ 对同一精确参照的最大绝对误差及 $O(\lambda^{n+1})$ 斜率（$\lambda\in\{0.5,0.6,0.7,0.8,0.9,1.0\}$，拟合 $\lambda\ge0.7$，在固定列平均下缩放 $\delta A$；主斜率用合成 6400 层剖面，DUNE PREM 剖面对照中 n=4 受分层参照舍入数值底限制仅作诊断）。
- 标准极限：$\delta A\to0$、$L\to0$、$A\to0$、$\alpha\to0$、$s_{13}\to0$、反中微子映射、幺正性。
- 四分支简并移动检验：在 NO/IO × 低/高八分圆四支中比较常密度与 PREM 剖面下的解对 $(q_{13},\delta)$ 移动；具体基准与结果见验证结果文件。
- 一键命令（主干）：`uv run --isolated --no-project --with numpy --with scipy python theory-innovation/validation/verify_theory.py`。
- 完整理论文章草稿与数值验证结果位于 `theory-innovation/paper/` 与 `theory-innovation/validation/`（验证结果见 `validation/results/lane5_theory_validation.json`）；独立实现与同机 C++/Fortran 计时由 @quartz 在 `theory-innovation/independent-check/` 完成；独立审计由 @prism 在 `theory-innovation/audit/` 完成；两者均读取同一冻结配置。
