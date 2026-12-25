# 推导 lane 检查表（阶段 2–4）

配套文档：`01-lagrangian-to-H-effective-and-perturbative-probabilities.md`。范围按 `reproduction-guide/neutrino-degeneracy-learning-roadmap.md` 的阶段 2–4；不包含数值复现、八解扫描与综述。

## 1. 路线小问题对照

| 路线编号 | 问题 | 本稿位置 | 状态与说明 |
|---|---|---|---|
| Q2.1 | L、场方程 | §1 | 已写自由场方程 $(i\not\partial-m_i)\nu_i=0$ |
| Q2.2 | $\gamma^\mu,\gamma^5,P_L$、Dirac 共轭 | §0、§1 | 固定度规与 $P_L=(1-\gamma^5)/2$ |
| Q2.3 | 三质量本征场动力学与质量项 | §1 | 写出 $\sum_i\bar\nu_i(i\not\partial-m_i)\nu_i$ |
| Q2.4 | 真空传播相位 | §1.2 | 由 $E_i\simeq p+m_i^2/(2E)$ 得相位差 $\Delta m^2L/(2E)=2\Delta$ |
| Q2.5 | 带电流中的 $U$ | §1 | 在质量基写 $W^+_\mu\bar\ell_\alpha\gamma^\mu P_LU_{\alpha i}\nu_i$ |
| Q2.6 | 中性流与介质 $e,p,n$ | §1、§2 | 写 $Z_\mu$ 电流与 $T_3,Q$ 耦合 |
| Q2.7 | 模型边界与近似假设 | §1.1、§7.2 | Dirac 活跃中微子、树级 $W/Z$、超相对论极限 |
| Q3.1 | Fermi 匹配 | §2.1 | $G_F/\sqrt2=g^2/(8M_W^2)$，系数 $2\sqrt2G_F$ |
| Q3.2 | $\nu_e$–$e$ 的 Fierz 改写 | §2.1 | 给出 V−A Fierz 恒等式与系数 |
| Q3.3 | 相干前向散射 | §2.2 | 由前向振幅实部得 $O(G_F)$ 折射势 |
| Q3.4 | 介质平均得到 $V_{\rm CC}$ | §2.2 | $\langle\bar f\gamma^0P_Lf\rangle=n_f/2$ 给出 $\sqrt2G_Fn_e$ |
| Q3.5 | NC 共同项去掉的理由 | §2.2、§3 | 电中性 $n_p=n_e$ 抵消，剩 $-G_Fn_n/\sqrt2$ 共同项 |
| Q3.6 | 组合成 $H_{\rm eff}$ | §3 | $\tilde H=U\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})U^\dagger+\mathrm{diag}(A,0,0)$ |
| Q3.7 | 反中微子与量纲 | §2.3、§2.4、§3 | $U\to U^*$、$A\to-A$；$A=1.52\times10^{-4}\eta E$ eV$^2$ |
| Q4.1 | 小参数与展开阶数 | §4.2、§6.5 | 保留 $x^2,xy,y^2$；振幅一阶、概率二阶 |
| Q4.2 | 移去 $\theta_{23}$ 与 $\delta$ | §4.1、§4.3 | 分解 $U=R_{23}\Gamma R_{13}R_{12}$；$\psi'=\Gamma^\dagger R_{23}^\dagger\psi$ |
| Q4.3 | $H_0/H_1$ | §4.2 | $h_0=\mathrm{diag}(\hat A,0,h)$，$h_1$ 含 $(1,2)=\frac\alpha2\sin2\theta_{12}$、$(1,3)=hs_{13}$ |
| Q4.4 | 相互作用绘景一阶 $S$ | §5 | $S_I=\mathbf1-i\int h_I+O(h_1^2)$ |
| Q4.5 | 指数积分给出 $f,g$ | §5 | 给出 $\int_0^T e^{i(a-h)\tau}=2f_he^{i(a-h)\Delta}$ 与 $2ge^{i\hat A\Delta}$ |
| Q4.6 | 回到 $\nu_\mu\to\nu_e$ | §4.3、§5 | 初态 $c_{23}e_2+s_{23}e^{-i\delta}e_3$，末态 $e_1$ |
| Q4.7 | 一阶振幅给二阶概率 | §5、§6 | $S^{(0)}_{\mu e}=0$，$|A_{\mu e}|^2$ 给出 $x^2,xy,y^2$ 三项 |
| Q4.8 | 对应原文 Eqs. (9)–(16) | §6.1–§6.3 | 四个方程逐项写出并与预检脚本变量对应 |
| Q4.9 | 标准极限 | §7.1 | $L\to0$、$A\to0$、$\alpha\to0$、$s_{13}\to0$、$\theta_{23}=\pi/4$、$g=0$ |

## 2. 关键结果核对

- 统一概率式（中微子）：$P_{\nu_\mu\to\nu_e}=x^2f_h^2+2hxyf_hg\cos(\delta+h\Delta)+y^2g^2$。
- 统一概率式（反中微子）：$P_{\bar\nu_\mu\to\bar\nu_e}=x^2f_{-h}^2+2hxyf_{-h}g\cos(\delta-h\Delta)+y^2g^2$。
- $h=+1$ 给出原文 Eq. (9)–(10)；$h=-1$ 给出原文 Eq. (15)–(16)。
- $x=\sin\theta_{23}\sin2\theta_{13}$，$y=\alpha\cos\theta_{23}\sin2\theta_{12}$，$f_h=\sin((1-h\hat A)\Delta)/(1-h\hat A)$ 的写法需按 $h$ 展开后核对：$h=+1$ 为 $f$，$h=-1$ 为 $\bar f$。
- 预检脚本变量映射：`phase` $=\Delta$，`ahat` $=\hat A$，`f` $=f_{+}$，`fb` $=f_{-}$，`g` $=g$。

## 3. 需要其他 lane 接手验证的事项

- [ ] 用独立 $3\times3$ 厄米矩阵对角化在 $E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 网格上，对 Eqs. (9)–(16) 给最大绝对误差与相对误差表（复现数值 lane）。
- [x] 在预检的 24 个历史 Fig. 2 点上对照三种写法：保留原文 Eq. (14) 的 $g=\sin(\hat A\Delta)/\hat A$ 时最大绝对概率差为 $1.264\times10^{-4}$；在物质点把 $g$ 直接换成极限值 $\Delta$ 时为 $2.085\times10^{-4}$；换成 $\sin\Delta$ 时为 $3.073\times10^{-3}$。据此保留 Eq. (14) 的 $g$，并把原文真空极限语句理解为 $\hat A\to0$ 时的 $g\to\Delta$；审计 lane 在 $\eta=0$ 真空点复核得到 $g\to\Delta$ 残差 $1.1565\times10^{-4}$、全部换成 $\sin\Delta$ 时 $1.9061\times10^{-3}$。完整网格复核仍由数值/审计 lane 完成。
- [ ] 由审计 lane 复核上述 24 点对照，并在 $E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 网格上重复。
- [ ] 对 PREM 分层传播与常数平均密度 $\eta$ 的约定给出显式表（复现数值/审计 lane）。
- [ ] 若后续采用更高阶展开或次主导 $\theta_{13}$ 项，按任务护栏先提交近似变更说明并等待用户确认。
