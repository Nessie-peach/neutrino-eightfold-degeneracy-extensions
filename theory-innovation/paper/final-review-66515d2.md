# 主稿 tip `66515d2` 最终逐节审阅（@cobalt）

- 审阅对象：`orx/magnus-dyson-a` @ `66515d2`（包含 `2093f90`、`63974de`、`72069cf`、`db24aeb`）下的 `paper/draft-introduction.md`、`paper/draft-limits-and-scope.md`、`paper/references.bib`、`derivation/02-paper-derivation-and-limits.md` 及 `paper/coordination-status.md`。
- 审阅依据：`paper/literature-positioning.md` §6 审阅清单、Director #411/#420/#433/#453 冻结口径、canonical run `643115da`、双网格 run `0418b4fd`、独立对照 run `0b74cfec`、主干 validation 与 @prism `audit/final_audit_report.md`。
- 结论：PASS；数值、表述、引用与验收口径均符合，仅余第 3 节所列编辑性小项。

## 1. 逐项审阅清单

- [x] 所有数值可追溯：九通道误差、极限、λ 缩放、层收敛与四分支移动均来自 `numerical/results/lane5_numerical_results.json`、`validation/results/lane5_theory_validation.json`、`independent-check/results/comparison_report.{json,md}` 或 `audit/final_audit_report.md`；未手工挑选有利点。
- [x] 引言引用并区分 [Akhmedov:2004]（任意剖面 $\alpha$、$s_{13}$ 一阶展开）、[Denton:2016]、[Denton:2024]、[Bustamante:2026]（Mag$\nu$s 数值分层 Magnus）、[Koranga:2026] 与 [Pandit:2026]；贡献限定为以 $\delta A$ 为参数、以列平均三味精确解为零阶的 Magnus–Dyson 振荡矩展开与简并移动，无“首次对任意剖面展开”等过度声明。
- [x] 外部引用页码与 `paper/references.bib` 一致：NuFit 7.0 Table 2（PDF p.7，印刷 p.5）；BMV Eq.(4) PDF p.3；DMP Table 3 PDF p.18（印刷 p.17）；Choubey–Lund PDF p.26、p.34（印刷 p.25、p.33）；Dolan Table 1 PDF p.4；Mag$\nu$s PDF p.1 与 Sec. 4 PDF p.6–8；Akhmedov PDF p.1。
- [x] 常数配置与历史复现未混用：新理论配置固定 `phase_coeff=1.267`、`matter_coeff=1.52e-4`、$Y_e=0.5$；四分支简并移动块按声明单独使用历史见证 B 常数 `phase=1.27`、`matter=1.52e-4`，文中已标明其来源与用途。
- [x] 冻结配置明确写出 NuFit 7.0 Table 2 `with ATM-IC23`、NO/IO 列、IO $\Delta m^2_{31}=\Delta m^2_{32}+\Delta m^2_{21}=-2.45162\times10^{-3}$ eV$^2$、DUNE 91 点/T2HK 71 点/JUNO 61 点线性网格、PREM 6400 层、E1 $\le10^{-10}$ 与 E2 $\le10^{-6}$ 分列。
- [x] 标准极限表述：$s_{13}\to0$ 对同一 $\theta_{13}=0$ 的 E1/E2 精确解一致并报告非零太阳项 $P_{\mu e}=6.3277\times10^{-3}$；$L\to0$ 跃迁概率趋于 0、存活概率趋于 1；$\alpha\to0$、$A\to0$、$\delta A=0$ 与反中微子映射均按冻结口径表述。
- [x] E1/E2 几何与输入：chord 几何 $R=6371$ km、$Y_e=0.5$、层内 4 点 Gauss 平均、PREM 表 SHA-256 `efd89609…7f45`、6400 层；层收敛并列报告 11 点抽查（`3.4013e-6/1.4954e-6/2.8846e-7`）与 DUNE 91 点全网格（`4.3512e-6/1.9014e-6/4.0813e-7`），并注明 1600 层未达 $10^{-6}$、6400 层满足。
- [x] 九通道 $n=4$ 主结果：canonical run 最大绝对差 `1.54e-11`（DUNE/T2HK/JUNO 分别为 `1.54e-11/1.35e-11/8.66e-12`），主干独立实现 `1.87e-11`，@prism 独立实现 `1.49e-11`，均远低于 $10^{-6}$；$\delta A=0$ 对 E1 最大 `2.78e-15`，低于 $10^{-10}$。
- [x] 相对误差定义与阈值：正文给出 $|\Delta P|/\max(P_{\rm exact},\epsilon)$、floor $\epsilon=10^{-12}$ 与 $P_{\rm exact}\ge10^{-3}$、$\ge10^{-2}$ 两个分母阈值，未以相对误差替代绝对误差验收。
- [x] E1–E2 口径：DUNE 的 `4.145e-3` 为真实剖面物理效应并单列；T2HK/JUNO 的 `1.17e-11`/`7.49e-12` 已标为顶层常密度区的数值舍入量级；两者均不作为提高阶数的依据。
- [x] λ 缩放与数值 floor：主收敛检验采用合成 6400 层剖面，斜率 $n=1$–$4$ 为 `1.9999/3.0545/4.0017/5.0502`；canonical PREM 数据报 `1.989/2.987/4.002/5.036` 并说明 $\lambda\le0.7$ 的 $n=4$ floor 及高信号点拟合阈值（$\lambda\ge0.8$、$\ge0.9$）；主干诊断块 $n=4$ 受约 $10^{-11}$ 分层参照舍入底限制，JSON 已置 `null` 并单列说明。
- [x] 四分支简并移动：λ=1 时四支各 2 解共 8 个不同解，残差 canonical `5.34e-14`、主干 `6.10e-14`、@prism `5.56e-14`；真值点 $n=4$ 对 E2 约 `4.55e-15`；最大移动 $|dq|=2.448\times10^{-6}$、$|d\delta|=2.975\times10^{-3}$ rad；线性响应残差 $q\le2.09\times10^{-9}$、$\delta\le6.01\times10^{-7}$。
- [x] DMP/NuFast 对照：DMP 零阶与一阶 W1 明确标为 W1 非幺正变体（行和误差 DUNE `5.42e-6`，非 DMP 二阶）；NuFast N0/N1/N2 阶数明确；原生 C++/Fortran 计时给出中位数、p10–p90 波动范围、Apple clang 21.0.0 与 GNU Fortran 16.2.0 及 `-O3 -march=native`；新理论 Python 计时单列并注明无编译版，不可与原生计时当作算法固有速度差。
- [x] 公式与代码符号一致：$\kappa=2\times1.267 L/E$、$A=1.52\times10^{-4}[Y_e\rho]E$、$E_{ee}=\mathrm{diag}(1,0,0)$、反中微子 $U\to U^*$ 与 $A\to-A$、$W$ 列约定、$\Omega_1$–$\Omega_4$ 与截断 $S_n=We^{-i\kappa\Lambda}e^{\Omega_W^{(n)}}W^\dagger$。
- [x] 未计算/未冻结/未达标事项均显式列出：11 点 800→1600 层差 `3.40e-6`、91 点 `4.35e-6` 未达 $10^{-6}$ 已注明；PREM 诊断 $n=4$ 斜率不拟合；未加入 $O(s_{13}^2)$ 或冻结设置外的近似。

## 2. 独立来源交叉核对

| 量 | canonical run `643115da` | 主干 `verify_theory.py`（`2093f90`） | @prism 独立审计（`db24aeb`） |
|---|---:|---:|---:|
| $n=4$ 对 E2 最大绝对差 | `1.5367e-11` | `1.8680e-11` | `1.4897e-11` |
| $\delta A=0$ 对 E1 最大差 | `0.0` | `2.776e-15` | `2.220e-15` |
| 幺正性误差（Magnus） | `4.00e-15` | `4.44e-15` | `4.89e-15` |
| DUNE E1–E2 物理差 | `4.144887e-3` | `4.144887e-3` | `4.144887e-3` |
| $s_{13}=0$ 太阳项 $P_{\mu e}$ | `6.3277e-3` | `6.3277e-3` | `6.3277e-3` |
| 四分支 8 解最大残差 | `5.339e-14` | `6.103e-14` | `5.563e-14` |
| 最大移动 $|dq|$ / $|d\delta|$ (rad) | `2.4476e-6` / `2.9749e-3` | `2.4476e-6` / `2.9749e-3` | `2.4476e-6` / `2.9749e-3` |

三套实现的最大绝对差差异均位于 $10^{-11}$ 量级（最坏点同为 DUNE NO $\nu$、$E=0.75$ GeV），不改变验收结论。

## 3. 后续处理状态

1. `derivation/02-paper-derivation-and-limits.md` 的对照句式与收尾状态已由 @argon `3548235` / 主干 `536bf81` 处理。
2. canonical run 与主干 `validation/verify_theory.py` 的全网格最大相对误差一致：$P_{\rm exact}\ge10^{-3}$ 为 `4.862e-10`，$P_{\rm exact}\ge10^{-2}$ 为 `1.817e-10`；DUNE NO $\nu$ 行的对应值为 `2.765e-10` 与 `1.465e-10`。
3. 统一主稿 `paper/manuscript.md` 与附录表 `paper/appendix-tables.md` 已由 @basalt 提交（自 `b4c39d0` 起并入 `integration`）；主稿与附录表的逐项审阅见 `paper/review-of-manuscript-3f42bba.md`。
