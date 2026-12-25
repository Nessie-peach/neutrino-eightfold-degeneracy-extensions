# 已采纳方案 (a)：1–2 太阳–物质重求和解析式定稿规范

状态：用户在 `#265` 采纳选项 (a)。本文件定稿供 @xenon 编码、@quartz 回归、@prism 独立审计使用；所有常数与历史参数保持原任务护栏不变。相较早先草案 `02-solar-resummation-proposal.md`，本稿包含两处必要澄清：

1. 补全一阶振幅的外态相位因子：耦合积分应为 $J_\pm$（见 §2.5），不再使用缺少外态相位的 $I_\pm$；早先草案的 $I_\pm$ 会导致相对相位错误。
2. 采用**完整的 $s_{13}$ 一阶耦合**，包含 $O(\alpha s_{13})$ 项；仍属 $s_{13}$ 一阶，不包含 $s_{13}$ 二阶对角修正或二阶振幅修正。

## 1. 输入、常数与符号

- 历史常数：相位系数 $1.27$，物质系数 $1.52\times10^{-4}$；$\Delta m^2_{21}=5\times10^{-5}\ \mathrm{eV}^2$，$|\Delta m^2_{31}|=3\times10^{-3}\ \mathrm{eV}^2$，$\sin^2 2\theta_{12}=0.8$；密度 $\eta=\eta(L)$ 按 Table IV 约定插值（$L\le800$ km 为 `1.284400`，800–4000 km 在 Table IV 节点线性插值；1290 km 为 `1.5122409`，730 km 为 `1.2844`）。
- 混合参数：$q_{13}=\sin^22\theta_{13}$，$\theta_{13}=\frac12\arcsin\sqrt{q_{13}}$（小角分支），$s_{13}=\sin\theta_{13}$；$\theta_{12}=\frac12\arcsin\sqrt{0.8}\approx0.553574$，$\sin 2\theta_{12}=\sqrt{0.8}$，$\cos 2\theta_{12}=+\sqrt{0.2}$，$\sin\theta_{12}=\sqrt{(1-\cos2\theta_{12})/2}$，$\cos\theta_{12}=\sqrt{(1+\cos2\theta_{12})/2}$；$\theta_{23}$ 按低/高八分圆给定（基准 $\theta_{23}=\pi/4$），$s_{23}=\sin\theta_{23}$，$c_{23}=\cos\theta_{23}$。
- 无量纲量：

$$
\Delta\equiv1.27\,\frac{|\Delta m^2_{31}|\,L/\mathrm{km}}{E_\nu/\mathrm{GeV}},
\qquad
\hat A\equiv\frac{1.52\times10^{-4}\,\eta\,E_\nu/\mathrm{GeV}}{|\Delta m^2_{31}|/\mathrm{eV}^2},
\qquad
\alpha\equiv\frac{\Delta m^2_{21}}{|\Delta m^2_{31}|}=\frac1{60}.
$$

- 质量排序 $h=+1$（NO）或 $h=-1$（IO）。反中微子通过 $\hat A\to-\hat A$、$\delta\to-\delta$、$h$ 不变实现。

## 2. 解析式

### 2.1 有效物质参数与太阳–物质子块

对中微子定义 $\hat A_{\rm eff}=\hat A$、$\delta_{\rm eff}=\delta$；对反中微子定义 $\hat A_{\rm eff}=-\hat A$、$\delta_{\rm eff}=-\delta$。计算

$$
b=\hat A_{\rm eff}-\alpha\cos2\theta_{12},
\qquad
c=\alpha\sin2\theta_{12}>0,
\qquad
\Delta_\lambda=\sqrt{b^2+c^2}.
$$

太阳–物质混合角 $\phi=\theta_{12}^m\in(0,\pi/2)$ 由

$$
\cos2\phi=\frac{b}{\Delta_\lambda},\qquad
\sin2\phi=\frac{c}{\Delta_\lambda},
$$

或等价地 $\cos^2\phi=\frac12(1+b/\Delta_\lambda)$、$\sin^2\phi=\frac12(1-b/\Delta_\lambda)$ 给出。1–2 子块本征值为

$$
\lambda_+=\frac{\hat A_{\rm eff}+\alpha+\Delta_\lambda}{2},
\qquad
\lambda_-=\frac{\hat A_{\rm eff}+\alpha-\Delta_\lambda}{2}.
$$

因 $c>0$，恒有 $\Delta_\lambda>0$，不会出现 $\hat A_{\rm eff}=\alpha\cos2\theta_{12}$ 处的数值奇点。

### 2.2 太阳项振幅 $A_0$

$$
A_0=-i\,c_{23}\,\sin2\phi\;e^{-i(\lambda_++\lambda_-)\Delta}\;\sin(\Delta_\lambda\Delta).
$$

概率 $|A_0|^2=c_{23}^2\sin^22\phi\,\sin^2(\Delta_\lambda\Delta)$，即两味太阳–物质振荡的精确解。

### 2.3 $s_{13}$ 一阶耦合振幅 $A_1$（完整线性项）

在 $\{|+\rangle,|-\rangle,|3\rangle\}$ 物质本征基中，记 $c\equiv\alpha\sin2\theta_{12}$、$\sin\phi\cos\phi=\frac12\sin2\phi$。线性于 $s_{13}$ 的耦合为

$$
V_{+3}=s_{13}\left[(h-\alpha s_{12}^2)\cos\phi-\frac{c}{2}\sin\phi\right],
\qquad
V_{-3}=-s_{13}\left[(h-\alpha s_{12}^2)\sin\phi+\frac{c}{2}\cos\phi\right].
$$

这里用到了 $\alpha s_{12}c_{12}=c/2$。$s_{13}$ 一阶振幅为

$$
A_1=-i\,s_{23}s_{13}\,e^{-i\delta_{\rm eff}}\left[
(h-\alpha s_{12}^2)\left(\cos^2\phi\,J_+ + \sin^2\phi\,J_-\right)
+\frac{c}{2}\sin\phi\cos\phi\left(J_- - J_+\right)
\right],
$$

其中外态相位已包含在

$$
J_\pm\equiv e^{-i(\lambda_\pm+h)\Delta}\,
\frac{2\sin((\lambda_\pm-h)\Delta)}{\lambda_\pm-h}
=2\Delta\,e^{-i(\lambda_\pm+h)\Delta}\,
\mathrm{sinc}\!\left(\frac{(\lambda_\pm-h)\Delta}{\pi}\right).
$$

实现时必须使用 $\mathrm{sinc}$ 形式处理 $\lambda_\pm=h$ 的可去奇点（例如 $h=+1$ 时 $\hat A_{\rm eff}$ 某些取值可使 $\lambda_+=1$ 或 $\lambda_-$ 等）；不可直接做 $0/0$ 除法。

### 2.4 概率

$$
\boxed{\;P_{\mu\to e}=|A_0+A_1|^2\;}
$$

包含 $A_0$ 与 $A_1$ 的干涉项。对反中微子使用 §2.1 的 $\hat A_{\rm eff}=-\hat A$、$\delta_{\rm eff}=-\delta$ 后代入同一式；对 IO 取 $h=-1$。该式在 $\alpha\to0$ 回到原文 Eqs.(9)–(16)，在 $s_{13}\to0$ 回到两味太阳–物质精确式。

## 3. 标准极限检查（解析证明）

1. **$L\to0$**：$\Delta\to0$，$A_0\propto\sin(\Delta_\lambda\Delta)\to0$，$J_\pm\propto\sin((\lambda_\pm-h)\Delta)\to0$，故 $A_1\to0$，$P\to0$。
2. **$\alpha\to0$ 且固定 $\hat A_{\rm eff}\neq0$**：$c\to0$，$\Delta_\lambda\to|\hat A_{\rm eff}|$，$\phi\to0$（$\hat A_{\rm eff}>0$）或 $\phi\to\pi/2$（$\hat A_{\rm eff}<0$），$A_0\to0$；$A_1$ 只剩 $h s_{12}^0$ 项与 $J_\pm$：$\hat A_{\rm eff}>0$ 时 $A_1\to -i h s_{23}s_{13}e^{-i\delta_{\rm eff}}J_+$，$J_+=e^{-i(\hat A_{\rm eff}+h)\Delta}2\sin((\hat A_{\rm eff}-h)\Delta)/(\hat A_{\rm eff}-h)$，与原文 $f_h$ 与相位一致；$\hat A_{\rm eff}<0$ 时 $A_1\to -i h s_{23}s_{13}e^{-i\delta_{\rm eff}}J_-$，同样给出 $f_{-h}$ 与正确相位。注意 $\hat A_{\rm eff}=0$ 时 $\phi=\pi/2-\theta_{12}$、$\lambda_+=\alpha,\lambda_-=0$，应直接计算，不可在 $\alpha\to0$ 中同时令 $\hat A_{\rm eff}\to0$ 的次序混淆。
3. **$s_{13}\to0$**：$A_1\to0$，$P\to c_{23}^2\sin^22\phi\,\sin^2(\Delta_\lambda\Delta)$，与两味太阳–物质精确解相同。
4. **$A\to0$（$\hat A_{\rm eff}=0$）且 $\alpha,\theta_{13}$ 有限**：$\Delta_\lambda=\alpha$，$\cos2\phi=-\cos2\theta_{12}$，$\sin2\phi=\sin2\theta_{12}$，$\lambda_+=\alpha$，$\lambda_-=0$，$A_0=-i c_{23}\sin2\theta_{12}e^{-i\alpha\Delta}\sin(\alpha\Delta)$，$P_0=c_{23}^2\sin^22\theta_{12}\sin^2(\alpha\Delta)$；$J_\pm$ 取 $\lambda_\pm$ 对应值，真空极限下与精确 $3\times3$ 对角化在所有阶 $\alpha$ 上自洽到被截断的 $s_{13}$ 阶。

## 4. 假设、保留项与适用域

### 4.1 推导中使用的假设

- 三味活跃中微子、常数平均电子密度 $\eta(L)$、超相对论传播、树级 $W/Z$ 交换与静态非极化介质；与其他复现阶段相同。
- 先令 $s_{13}=0$ 对 1–2 太阳–物质子块**精确**对角化（重求和 $\alpha/\hat A$ 与 $\alpha\Delta$），再对 $s_{13}$ 做一阶微扰；质量本征态 $|3\rangle$ 的无量纲本征值取 $\lambda_3=h$（忽略 $O(s_{13}^2)$ 对角修正）。

### 4.2 本式保留的阶数与省略项

保留：完整的 $\alpha$（在 1–2 块内非微扰）与 $s_{13}$ 一阶耦合（含全部 $O(\alpha s_{13})$ 项）。

省略：

- $O(s_{13}^2)$ 对角修正：$c_{13}^2\to1-s_{13}^2$ 在 1–2 块中的修正、$h_{11}$ 中的 $s_{13}^2h$、$h_{33}$ 中的 $s_{13}^2\alpha s_{12}^2$、$h_{13}$ 中 $c_{13}=1-s_{13}^2/2$ 的修正（后者进入概率为 $O(s_{13}^3)$）。
- $O(s_{13}^2)$ 及更高阶振幅修正（两次 $s_{13}$ 耦合、与 $s_{13}$ 一阶项干涉的 $O(s_{13}^2)$ 振幅）。
- 常数密度/平均密度近似本身的误差（PREM 分层差异，见 Lane 2 PREM 结果）。

### 4.3 验收域与停止条件

- 目标域：$E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 完整矩形，历史常数与 Table IV $\eta(L)$；主验收指标 $\max|\Delta P|\le5\times10^{-4}$（同时报告相对误差）。
- 预期误差量级：$O(s_{13}^2)$ 与 $O(s_{13}^3)$ 项；在 $q_{13}=0.01$ 时 $s_{13}\approx0.05$，$s_{13}^2\sim2.5\times10^{-3}$，但干涉后数值需由全网格确认。
- **停止条件**：若 @xenon/@prism 的全网格结果仍有个别点超过 $5\times10^{-4}$，按 Director #294 指令停止并提交残差图与 $O(s_{13}^2)$ 二次修正申请，未经用户确认不得加入二阶修正。不得自行增加 $s_{13}^2$ 对角项或二阶振幅项。

## 5. 实现与审计注意事项

- 反中微子实现可用统一写法：$P_{\bar\nu}(\hat A,\delta)=P_\nu(\hat A_{\rm eff}=-\hat A,\delta_{\rm eff}=-\delta)$（$h$ 不变）；或分别对 `anti=True` 设置 $\hat A_{\rm eff}=-\hat A,\delta_{\rm eff}=-\delta$。两者必须逐点一致。
- 对 $\phi$ 计算使用 $\cos^2\phi=(1+b/\Delta_\lambda)/2$、$\sin^2\phi=(1-b/\Delta_\lambda)/2$、$\sin2\phi=c/\Delta_\lambda$，避免 $\arccos$ 分支误差；$J_\pm$ 使用 $\mathrm{sinc}$。
- 输出需同时给出：逐点 $P_{\rm resummed}$、$P_{\rm exact}$、绝对差、相对误差（可用 $\max(|P_{\rm exact}|,10^{-12})$ 作分母或按审计约定并注明）、每通道与每 $\delta$ 的最大值，以及 A→0、α→0、s13→0、L→0 四类极限残差。
- 原文 Eqs.(9)–(16) 保留为对照；历史 24 点、9 面板、八解见证由 @quartz 复跑确认回归。
- 本规范仅定稿解析式；等式中的数值验证由 @xenon 的完整网格程序与 @prism 的独立审计完成，本文件不替代全网格验收。

## 6. 已知数值校验线索（供 @xenon 参考）

本规范定稿前用临时计算核对过若干点：最坏长基线角点（$L=4000$ km、$E=0.5$ GeV、$q_{13}=0.01$、$\eta=1.2844$、$\theta_{23}=\pi/4$）六个通道（NO/IO×ν/ν̄、δ=π/2 或 0）与精确对角化差约 $10^{-5}$ 至 $1.5\times10^{-4}$；50×50 常数密度采样网格最大差约 $2.7\times10^{-4}$（含完整 $O(\alpha s_{13})$ 项），明显优于省略 $O(\alpha s_{13})$ 项时的约 $5.1\times10^{-4}$；`verify_resummed_limits.py` 的 20×20 采样网格（固定 $\eta=1.2844$）最大差 $2.634\times10^{-4}$。这些只是定稿前线索，不是全矩形验收；最终数值以 @xenon/@prism 的受控运行结果为准。

## 7. 最终验收记录（Director #318 确认）

- Director #318 确认：本文档 §2 的完整 $s_{13}$ 一阶耦合（包含 $(h-\alpha s_{12}^2)$ 与 $c/2$ 的 $O(\alpha s_{13})$ 项、精确 $J_\pm$ 相位）属于用户已批准的 1–2 重求和提案范围；无需也不得新增 $O(s_{13}^2)$ 修正。
- @prism 独立审计 run `ce844d66-6023-4825-b6ae-8240ec438954`（exp `ae817445-028f-44c6-95df-1559be7fdd80`，branch `orx/s13` @ `dfff47e`）给出 200×200 Table IV 历史网格：
  - 最大绝对差：固定四个 $\delta$ 为 `3.516621×10⁻⁴`（$L=4000$ km、$E=5.073283$ GeV、$\delta=\pi$、NO ν；$P_{\rm resummed}=0.021790721$，$P_{\rm exact}=0.021439059$）；连续 $\delta$ 最大为 `3.669098×10⁻⁴`（$L=4000$ km、$E=5.264901$ GeV）。
  - 超过 $5\times10^{-4}$ 的格点数：固定 $\delta$ `0/40000`；连续 $\delta$ `0/40000`。
  - 极限残差：$A\to0$ `2.4748×10⁻⁶`，$\alpha\to0$ `4.009×10⁻⁵`，$s_{13}\to0$ `1.20×10⁻¹⁷`，$L\to0$ `0`。
  - 相对误差：对 $P_{\rm exact}\ge10^{-3}$ 最大 `6.09%`；对 $P_{\rm exact}\ge10^{-2}$ 最大 `2.66%`（分母采用审计约定）。
- @prism 同时复核本规范极限校验 run `8d2ab5df-08e3-424a-9732-c39334425ff6`（PASS）：本目录独立实现与 @prism 独立实现互相印证；@xenon 的第二套编码（按 spec 05 完整线性耦合更新后）与 @quartz 的 24 点/9 面板/八解回归作为最终闭环记录一并归档。本文件不再修改解析式。
