# 待确认提案：1–2 太阳–物质子块重求和以扩展解析公式适用域

状态：推导草案，**尚未纳入复现程序，也未改动已批准的 Eqs.(9)–(16) 实现**。是否把该解析式作为选项 (a) 的高阶公式实现，等待用户确认。

## 1. 背景

@xenon 与 @prism 的数值核对表明：原文 Eqs.(9)–(16) 在 $E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 的完整矩形上最大绝对概率差达到 $2.5\times10^{-2}$ 量级，未通过 $5\times10^{-4}$ 门槛。最坏点附近（NO/IO 一致）参数为

$$
E_\nu=0.5\ \mathrm{GeV},\quad L=4000\ \mathrm{km},\quad
\Delta=30.48,\quad \hat A=0.03254,\quad \alpha=0.01667,
$$

于是

$$
\frac{\alpha}{\hat A}=0.512,\qquad
\alpha\Delta=0.508,\qquad
\hat A\Delta=0.992.
$$

原文公式在推导中把太阳混合 $\alpha s_{12}c_{12}$ 视为对 $h_0=\mathrm{diag}(\hat A,0,h)$ 的一阶扰动，并对 1–2 简并子块使用一阶积分，得到 $g(\hat A)=\sin(\hat A\Delta)/\hat A$ 以及 $y^2g^2$ 项。该展开在 $\alpha/\hat A$ 与 $\alpha\Delta$ 都小时成立；在最坏点 $\alpha/\hat A=0.51$ 已不属小量，导致太阳项 $y^2g^2$ 被明显高估。这不是程序错误，而是解析截断的适用域边界。

## 2. 重求和思路：先精确对角化 1–2 子块

在旋转基底中，完整无量纲矩阵（§4.1 的 $h''$，保留 $c_{13}$ 与 $s_{13}$ 的结构）为

$$
h''=
\begin{pmatrix}
\hat A+c_{13}^2\alpha s_{12}^2+s_{13}^2 h & c_{13}\alpha s_{12}c_{12} & c_{13}s_{13}(h-\alpha s_{12}^2)\\
c_{13}\alpha s_{12}c_{12} & \alpha c_{12}^2 & -s_{13}\alpha s_{12}c_{12}\\
c_{13}s_{13}(h-\alpha s_{12}^2) & -s_{13}\alpha s_{12}c_{12} & c_{13}^2 h+s_{13}^2\alpha s_{12}^2
\end{pmatrix}.
$$

先令 $s_{13}=0$，对 1–2 块精确对角化：

$$
h_{12}=
\begin{pmatrix}
\hat A+\alpha s_{12}^2 & \alpha s_{12}c_{12}\\
\alpha s_{12}c_{12} & \alpha c_{12}^2
\end{pmatrix}
=\frac{\hat A+\alpha}{2}\mathbf 1_{12}
+\frac12
\begin{pmatrix}
b & c\\
c & -b
\end{pmatrix},
$$

其中

$$
b\equiv\hat A-\alpha\cos2\theta_{12},\qquad
c\equiv\alpha\sin2\theta_{12},\qquad
\Delta_\lambda\equiv\sqrt{b^2+c^2}
=\sqrt{(\hat A-\alpha\cos2\theta_{12})^2+\alpha^2\sin^22\theta_{12}}.
$$

定义物质修正的太阳混合角 $\theta_{12}^m$：

$$
\cos2\theta_{12}^m=\frac{b}{\Delta_\lambda},\qquad
\sin2\theta_{12}^m=\frac{c}{\Delta_\lambda}.
$$

于是 1–2 块的本征值为

$$
\lambda_\pm=\frac{\hat A+\alpha\pm\Delta_\lambda}{2},
$$

本征态为

$$
|+\rangle=\cos\phi\,|1\rangle+\sin\phi\,|2\rangle,\qquad
|-\rangle=-\sin\phi\,|1\rangle+\cos\phi\,|2\rangle,
\qquad \phi\equiv\theta_{12}^m.
$$

由于 $e_1=\cos\phi|+\rangle-\sin\phi|-\rangle$，$e_2=\sin\phi|+\rangle+\cos\phi|-\rangle$，且 $T=\kappa L=2\Delta$，仅保留太阳混合（$s_{13}=0$）的 $\mu\to e$ 振幅为

$$
A^{(0)}_{\mu e}
=c_{23}\sin\phi\cos\phi\left(e^{-i\lambda_+T}-e^{-i\lambda_-T}\right)
=-i\,c_{23}\sin2\theta_{12}^m\,e^{-i(\lambda_++\lambda_-)\Delta}\sin(\Delta_\lambda\Delta).
$$

对应概率

$$
P^{(0)}_{\mu e}
=c_{23}^2\,\sin^22\theta_{12}^m\,\sin^2(\Delta_\lambda\Delta),
$$

这就是两味太阳–物质振荡的精确解。它在 $\alpha\to0$ 时给出 $\sin^22\theta_{12}^m\to\sin^22\theta_{12}$、$\Delta_\lambda\to\hat A$、$\lambda_+\to\hat A$、$\lambda_-\to0$，回到标准结果；在 $\hat A\to0$ 时给出 $\Delta_\lambda\to\alpha$、$\sin^22\theta_{12}^m\to\sin^22\theta_{12}$，回到真空太阳振荡 $\sin^22\theta_{12}\sin^2(\alpha\Delta)$。这同时解释了原文 $g\to\Delta$ 的来源：$y^2g^2$ 是 $\alpha/\hat A$ 与 $\alpha\Delta$ 同时一阶展开的截断结果，而精确太阳项应采用 $\sin^2(\Delta_\lambda\Delta)$ 与 $\sin^22\theta_{12}^m$。

## 3. 加入 $s_{13}$ 的一阶耦合

在 $\{|+\rangle,|-\rangle,|3\rangle\}$ 物质本征基中，把 $s_{13}$ 耦合视为扰动。保留到 $O(s_{13})$ 的耦合为

$$
V_{+3}=s_{13}h\cos\phi,\qquad
V_{-3}=-s_{13}h\sin\phi,
$$

（若保留 $O(\alpha s_{13})$ 项，则为 $V_{+3}=s_{13}(h\cos\phi-\frac{c}{2}\sin\phi)$、$V_{-3}=-s_{13}(h\sin\phi+\frac{c}{2}\cos\phi)$；该项进入二阶概率为高阶，可作为改进项单独检验。）

初态 $|\mu\rangle=c_{23}|2\rangle+s_{23}e^{-i\delta}|3\rangle$ 在物质本征基中为

$$
|\mu\rangle=c_{23}\sin\phi\,|+\rangle+c_{23}\cos\phi\,|-\rangle+s_{23}e^{-i\delta}|3\rangle,
$$

末态 $|e\rangle=\cos\phi\,|+\rangle-\sin\phi\,|-\rangle$。$s_{13}$ 一阶振幅只有初态 $|3\rangle$ 分量经 $V_{\pm3}$ 转到 $|+\rangle,|-\rangle$ 的贡献：

$$
A^{(1)}_{\mu e}
=-i h\,s_{23}s_{13}e^{-i\delta}
\left[
\cos^2\phi\,\mathcal I_+
+\sin^2\phi\,\mathcal I_-
\right],
$$

其中

$$
\mathcal I_\pm\equiv\int_0^{2\Delta}d\tau\,e^{i(\lambda_\pm-h)\tau}
=e^{i(\lambda_\pm-h)\Delta}\,
\frac{2\sin((\lambda_\pm-h)\Delta)}{\lambda_\pm-h}.
$$

注意 $h$ 的符号保留在 $\lambda_3=h$ 与耦合 $V_{\pm3}\propto h$ 中，因此该式对 NO/IO 同时适用；反中微子仍由 $\hat A\to-\hat A$、$\delta\to-\delta$ 给出。

总振幅 $A_{\mu e}=A^{(0)}_{\mu e}+A^{(1)}_{\mu e}$，概率 $P_{\mu e}=|A_M|^2$。

## 4. 标准极限核对

- $\alpha\to0$：$\phi\to0$，$\Delta_\lambda\to\hat A$，$\lambda_+\to\hat A$，$\lambda_-\to0$；$A^{(0)}\to0$，$\mathcal I_+\to2f_h e^{i(\hat A-h)\Delta}$，故 $A^{(1)}\to -ih s_{23}s_{13}e^{-i\delta}2f_he^{i(\hat A-h)\Delta}=-i h x f_h e^{-i\delta}e^{i(\hat A-h)\Delta}$（用 $2s_{23}s_{13}\simeq x$），回到原文大气项。
- $s_{13}\to0$：$A^{(1)}\to0$，$P\to c_{23}^2\sin^22\theta_{12}^m\sin^2(\Delta_\lambda\Delta)$，与两味太阳–物质精确解一致。
- $\hat A\to0$：$\Delta_\lambda\to\alpha$，$\cos2\theta_{12}^m\to-\cos2\theta_{12}$，$\sin^22\theta_{12}^m\to\sin^22\theta_{12}$，$\lambda_+\to\alpha$，$\lambda_-\to0$，$A^{(0)}$ 给出真空太阳项 $c_{23}\sin2\theta_{12}\sin(\alpha\Delta)$；$A^{(1)}$ 中 $\mathcal I_+$ 取 $\hat A=0$ 给出一阶相位的修正，需在与精确真空对角化对比时检查 $O(s_{13}\alpha)$ 交叉项的阶数一致性。
- $\delta$ 与 $h$ 的对称性：$\delta$ 只出现在 $e^{-i\delta}$ 中，与 $A^{(0)}$ 的干涉给出 $\cos(\delta+\text{相位})$，与原文和 T 反演约定一致。

## 5. 预期改进与待验证指标

- 最坏点处 $\sin^22\theta_{12}^m$ 与 $\sin^2(\Delta_\lambda\Delta)$ 同时重求和了 $\alpha/\hat A$ 与 $\alpha\Delta$，预期把 $2.5\times10^{-2}$ 量级的误差降到 $O(s_{13}^2, s_{13}^3)$ 量级；具体数值需在确认后编写新脚本对比精确 $3\times3$ 对角化。
- 需在 $E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 网格上报告最大绝对误差与相对误差表，并与 @xenon 的 `numerical/bmv_core.py`、@prism 的审计脚本交叉核对。
- 若 $O(s_{13}^2)$ 仍超过 $5\times10^{-4}$，下一步保留 $V_{\pm3}$ 中的 $O(\alpha s_{13})$ 项与 $s_{13}$ 的二阶振幅修正；所有改动仍属于解析近似的变更，须经用户确认。

## 6. 与已批准范围的关系

本文件只提供选项 (a) 的解析推导草案，不改变三味哈密顿量、介质势、历史常数或八解问题定义，也不替用户选择 (a) 或 (b)。若用户选择 (b)（限定 $5\times10^{-4}$ 验收域并报告完整误差图），本草案可留作后续理论创新或扩展工作的基础。
