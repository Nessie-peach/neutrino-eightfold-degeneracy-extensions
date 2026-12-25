# 理论文章草稿：标准极限、截断检验与适用域（供 @basalt/@argon 合并改写）

- 状态：由 @cobalt 根据 `PROPOSAL.md` §3–§4、@argon `derivation/01-magnus-derivation-review.md`（`6dd14fe`）与 Director #411/#420/#433/#453 冻结口径起草；数值摘要引用 canonical 子提交 `orx/lane5-6400` @ `f5e6800` / run `643115da-9895-4294-8a94-06a90baa9c63`（canonical config SHA-256 `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`），并与主干 `validation/results/lane5_theory_validation.json`（`orx/magnus-dyson-a` @ `2093f90`）、@quartz 对照 `orx/l5-comparison` @ `8c5160e`（run `0b74cfec`）及 @prism `audit/final_audit_report.md` 核对一致。
- 引用键取自 `paper/references.bib`；本文件不引入新的近似或参数。

## 1. 精确演化、Magnus 展开与截断

味基质量平方哈密顿量为

$$
\mathcal H(s)=U\,\mathrm{diag}(0,\Delta m^2_{21},\Delta m^2_{31})\,U^\dagger+A(s)E_{ee},
\qquad
S(L)=\mathcal T\exp\!\left[-i\kappa\int_0^1 ds\,\mathcal H(s)\right],
$$

其中 $E_{ee}=\mathrm{diag}(1,0,0)$，$A(s)=c_A[Y_e\rho](s)E_\nu$，$\kappa=2 c_\phi L[\mathrm{km}]/E_\nu[\mathrm{GeV}]$；本文冻结的独立配置取 $c_\phi=1.267$、$c_A=1.52\times10^{-4}\ \mathrm{eV^2/([Y_e\rho]\,GeV)}$（该数值与历史复现常数数值相同，但在本理论中作为独立配置值，历史常数不进入本文的理论、E1/E2 与对照计算）。反中微子按 $U\to U^*$、$A(s)\to-A(s)$ 计算。记 $\bar A=\int_0^1 A(s)ds$、$\delta A(s)=A(s)-\bar A$、$\bar{\mathcal H}=W\Lambda W^\dagger$ 与 $\bar S(s)=e^{-i\kappa s\bar{\mathcal H}}$，则

$$
S(L)=\bar S(1)U_I(1),\qquad
\frac{dU_I}{ds}=-i\kappa\,\delta A(s)\hat E(s)U_I(s),\qquad
\hat E(s)=\bar S^\dagger(s)E_{ee}\bar S(s).
$$

将 $U_I(1)=\exp(\sum_{k\ge1}\Omega_k)$ 作 Magnus 展开 [Magnus:1954; Blanes:2009]，一阶与二阶生成元为

$$
\Omega_1=-i\kappa\,W\left[G_{ij}F_{ij}\right]_{ij}W^\dagger,\qquad
G_{ij}=(W^\dagger E_{ee}W)_{ij}=W^*_{ei}W_{ej},\qquad
F_{ij}=\int_0^1 ds\,\delta A(s)e^{i\kappa s(\lambda_i-\lambda_j)},
$$

$$
\Omega_2=-\frac{\kappa^2}{2}\int_0^1 ds_1\int_0^{s_1}ds_2\,\delta A(s_1)\delta A(s_2)\big[\hat E(s_1),\hat E(s_2)\big].
$$

$\Omega_3$、$\Omega_4$ 由标准 Magnus 微分递推给出（见 @argon 推导复核 §2）；每个 $\Omega_k$ 都满足 $\Omega_k^\dagger=-\Omega_k$。定义截断与重启指数化

$$
\Omega^{(n)}=\sum_{k=1}^n\Omega_k,\qquad
S_n(L)=\bar S(1)\exp\!\big(\Omega^{(n)}\big)
=W e^{-i\kappa\Lambda}e^{\Omega_W^{(n)}}W^\dagger ,
$$

则 $S_n^\dagger S_n=I$ 在数值精度上精确成立。本文主截断为 $n=4$，同时报告 $n=1$–$4$ 的收敛表；若冻结基准上 $n=4$ 未达到目标，按事先约定停止并报告未达标，不自行提高阶数或改动目标。

## 2. 冻结基准与两类精确参照

- **参数表**：NuFit 7.0（arXiv:2612.27390v1）**Table 2（PDF p.7，印刷 p.5）** 的 `with ATM-IC23` 列 [Esteban:2026]；NO 使用 $\Delta m^2_{31}=\Delta m^2_{3\ell}$，IO 使用 $\Delta m^2_{31}=\Delta m^2_{32}+\Delta m^2_{21}$。注意 PDF p.5 的 Table 1 是数据集标签表。
- **实验能区与基线**：DUNE $L=1300$ km、$E_\nu=0.5$–$5$ GeV（91 点）；T2HK $L=295$ km、$E_\nu=0.1$–$1.5$ GeV（71 点）；JUNO $L=52.5$ km、$E_\nu=2$–$8$ MeV（61 点）[Dolan:2026, Table 1 PDF p.4; JUNO:2026, PDF p.3]。
- **E1（常密度精确参照）**：在列平均密度 $\bar A$ 处独立对角化 $3\times3$ 厄米哈密顿量，$S=\sum_k e^{-i\kappa\lambda_k}w_kw_k^\dagger$。用于 $\delta A=0$ 常密度模式验收（目标：最大绝对概率误差 $\le10^{-10}$）以及隔离真实剖面效应。
- **E2（声明的 PREM 剖面分层精确参照）**：使用 Lane 2 核验的 ObsPy PREM 表（固定提交与 SHA-256 `efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45` 见 `numerical/data/PROVENANCE.md`）[Dziewonski:1981; ObsPyPREM]，弦几何 $R=6371$ km、基准 $Y_e=0.5$、层内 4 点 Gauss 平均。冻结层数为 6400 层。层收敛表（DUNE）：11 点抽查 800 vs 1600、1600 vs 3200、3200 vs 6400 分别为 $3.40\times10^{-6}$、$1.50\times10^{-6}$、$2.88\times10^{-7}$（结果 JSON 键 `spot_adjacent_max_abs`）；91 点全网格为 $4.35\times10^{-6}$、$1.90\times10^{-6}$、$4.08\times10^{-7}$（键 `benchmark_grid_adjacent_max_abs`，见子提交 `orx/lane5-91-71-61-11` @ `d9797f0` / run `0418b4fd-ba6d-44de-8d49-d6e67dd9118b`，config SHA 仍为 `cdce6629…5723`）。两套口径均显示 1600 层未达 $10^{-6}$、6400 层满足；表格并列注明抽查/全网格。PREM 剖面模式的 $n=4$ 主验收对照 E2（目标 $\le10^{-6}$），理论剖面对齐 E2 的同一 6400 层分段常数剖面，层离散误差单列。
- **E1 与 E2 的分工**：DUNE 的 E1–E2 之差（当前配置约 $4.145\times10^{-3}$）是真实剖面物理效应，在结果表中单列；T2HK/JUNO 的弦位于顶层常密度区，其 E1–E2 差（$1.17\times10^{-11}$/$7.49\times10^{-12}$）属于有限层/Gauss 积分的数值舍入量级。两类差值均不作为 Magnus 截断失败或提高阶数的依据。
- **对照**：DMP 2016 [Denton:2016] 按论文公式实现并明确标注实现的阶数与截断方式；NuFast 2024 公开代码 [Denton:2024] 作为快速常密度对照；计时采用同机、同语言/编译器与编译选项，并报告中位数与波动范围；若只做 Python 计时须标注语言差异。

## 3. 标准极限与自洽性检验

1. **$\delta A\equiv0$**：$U_I(1)=I$，故 $S_n=\bar S(1)$ 与 E1 精确一致；实现误差目标 $\le10^{-10}$。canonical run：$\delta A=0$ 对 E1 最大差 $0.0$；T2HK、JUNO 的弦位于 PREM 顶层常密度区（$\delta A=0$），其 $n=4$ 对 E1 最大差分别为 $2.11\times10^{-15}$、$1.33\times10^{-15}$。
2. **$A(s)\equiv0$（及 $\delta A=0$）**：退化为真空三味振荡，$S_n$ 与真空精确解一致。
3. **$\alpha=\Delta m^2_{21}/|\Delta m^2_{31}|\to0$**：展开在任意 $\alpha$ 下保持列平均三味精确解，故 $\alpha\to0$ 时连续并与 $\alpha=0$ 的精确参照一致；canonical run：$\alpha\to0$ 对 E2 最大差 $7.08\times10^{-12}$（对常密度 E1 的 $3.18\times10^{-3}$ 为 DUNE 的真实剖面效应，单独列出）。
4. **$s_{13}\to0$**：完整三味含 $\theta_{12}$ 与物质效应时，$\theta_{13}=0$ 仍保留太阳扇区驱动的 $\nu_\mu\to\nu_e$ 出现概率（量级 $10^{-3}$）。因此本检验正确表述为：$s_{13}\to0$ 时与同一 $\theta_{13}=0$ 的 E1/E2 精确解一致，并明确报告非零太阳项 $P_{\mu e}$；不写成 $P_{\mu e}\to0$。canonical run：对 E2 最大差 $1.78\times10^{-12}$，太阳项最大 $P_{\mu e}=6.33\times10^{-3}$。
5. **$L\to0$**：$S_n\to I$，非对角跃迁概率趋于 0、对角存活概率趋于 1（canonical run $L=10^{-6}$ km 对 E1 最大概率误差 $1.55\times10^{-15}$）。
6. **幺正性与概率域**：$S_n^\dagger S_n=I$ 至 $\le10^{-12}$（canonical run 最大 $4.00\times10^{-15}$）；$\Omega^{(n)}$ 反厄米误差 $0$；九通道行和为 1，概率位于 $[0,1]$。
7. **反中微子映射**：$U\to U^*$、$A\to -A$ 与直接共轭计算一致（canonical run 幺正性误差 $3.66\times10^{-12}$，概率和误差 $1.76\times10^{-12}$）。
8. **可去奇点**：$F_{ij}$ 与 $\Omega_k$ 的表达式在 $\lambda_i=\lambda_j$ 处为光滑积分，无除零奇点；$\delta A=0$ 与 $A=0$ 处自动退化为恒等或常密度结果。

## 4. 截断阶数检验（$\delta A\to\lambda\delta A$）

固定剖面与基准参数，令 $\delta A\to\lambda\delta A$，则 $\Omega_k=O(\lambda^k)$，截断误差 $S_n-S_{\rm exact}=O(\lambda^{n+1})$。数值上在冻结配置的 DUNE 19 点 NO ν 剖面上拟合 $\log|P_n-P_{\rm E2}|$ 对 $\log\lambda$（$\lambda\ge0.7$）的斜率，应分别接近 $2,3,4,5$；canonical run 在 $\lambda\ge0.7$ 上的拟合斜率为 $1.989/2.987/4.002/5.036$（$n=1$–$4$），$\lambda=1$ 时误差为 $4.77\times10^{-5}/2.66\times10^{-7}/2.02\times10^{-9}/1.54\times10^{-11}$。**数值 floor 处理**：$n=4$ 在 $\lambda\le0.7$ 的部分点误差已接近双精度舍入底（约 $10^{-12}$–$10^{-11}$），拟合须使用高信号点或显式排除 floor 点并在结果/README 记录阈值；canonical 数据取 $\lambda\ge0.8$ 时斜率为 $1.988/2.986/4.003/5.169$，$\lambda\ge0.9$ 时为 $1.987/2.985/4.002/4.987$，均在预期 $O(\lambda^{n+1})$ 的数值不确定度内。层数收敛误差（3200 vs 6400 的 $2.88\times10^{-7}$ 抽查 / $4.08\times10^{-7}$ 全网格）必须与截断阶数检验分开报告，避免将参考离散误差误读为 Magnus 截断项。

## 5. DUNE/T2HK/JUNO 九通道精度结果（表位）

在冻结配置的 3 个实验 × 2 质量排序 × $\nu/\bar\nu$ × 9 个概率通道上，报告：

- 表 X（canonical run `643115da`）：$n=4$ 对 E2 的最大绝对概率误差（按实验与九通道分列）与相对误差（定义 $|\Delta P|/\max(P_{\rm exact},\epsilon)$，floor $\epsilon=10^{-12}$，同时报告 $P_{\rm exact}\ge10^{-3}$、$\ge10^{-2}$ 分母阈值子集）。canonical run 全网格九通道 $n=4$ 对 E2 最大绝对差：DUNE $1.54\times10^{-11}$（NO $\nu$，$E=0.75$ GeV）、T2HK $1.35\times10^{-11}$、JUNO $8.66\times10^{-12}$，总体最大 $1.54\times10^{-11}$；相对误差（$P\ge10^{-3}$）最大 $4.86\times10^{-10}$（DUNE IO $\bar\nu$），（$P\ge10^{-2}$）最大 $1.82\times10^{-10}$。主干 `validation/verify_theory.py` 独立实现的最大绝对差为 $1.868\times10^{-11}$（最坏点同为 DUNE NO $\nu,E=0.75$ GeV）；全网格最大相对误差为 $4.862\times10^{-10}$（$P\ge10^{-3}$）/ $1.817\times10^{-10}$（$P\ge10^{-2}$），最坏点 DUNE IO $\bar\nu$，DUNE NO $\nu$ 行为 $2.76\times10^{-10}$/$1.46\times10^{-10}$；两套实现差异处于 $10^{-11}$ 量级实现舍入，均远低于 $10^{-6}$。逐通道数值见 `independent-check/results/comparison_report.md` 与 `accuracy_channels.csv`。
- 表 Y（canonical run `643115da`）：$\delta A=0$ 常密度模式（T2HK/JUNO 均匀剖面）对 E1 最大差 $2.11\times10^{-15}$/$1.33\times10^{-15}$（限值 $10^{-10}$）；PREM 模式对 E2 最大差 $1.54\times10^{-11}$（限值 $10^{-6}$）；常密度 E1 与 PREM E2 的差 DUNE 为 $4.145\times10^{-3}$（剖面物理效应），T2HK/JUNO 为 $1.17\times10^{-11}$/$7.49\times10^{-12}$（顶层常密度区，属数值舍入/层离散量级）。DUNE 的 E1–E2 差值属于剖面物理效应，不得计入截断误差；T2HK/JUNO 的 $10^{-11}$ 量级差值亦不作为物理信号。
- 表 Z（canonical run `643115da`）：$n=1$–$4$ 的收敛表（最大绝对差随阶数下降；DUNE NO $\nu$，$E=2.5$ GeV：$4.77\times10^{-5}/2.66\times10^{-7}/2.02\times10^{-9}/1.54\times10^{-11}$），并注明所有结果来自同一 canonical 配置与固定网格。
- **四分支简并移动结果（canonical run `643115da`）**：$\lambda=1$ 时四分支（NO/IO × 上下八分圆）各 2 解共 8 个不同物理解，最大精确残差 $5.34\times10^{-14}$；真值点 Magnus $n=4$ 对 E2 误差 $4.56\times10^{-15}$；$\lambda=0.25/0.5/1$ 的一阶线性响应残差 $\le6.01\times10^{-7}$（$q$ 分量 $\le2.09\times10^{-9}$、$\delta$ 分量 $\le6.01\times10^{-7}$）；最大移动 $|dq|=2.448\times10^{-6}$、$|d\delta|=2.975\times10^{-3}$ rad。逐支数值见 `validation/results/degeneracy_shift_rows.csv`；主干 validation（残差 $6.10\times10^{-14}$、真值点 $4.54\times10^{-15}$）与 @prism 独立复核（残差 $5.56\times10^{-14}$、移动 $|dq|=2.4476\times10^{-6}$、$|d\delta|=2.9749\times10^{-3}$ rad）与 canonical 同量级一致。
- **表 W（对照基准，run `0b74cfec` / `orx/l5-comparison` @ `8c5160e`）：常密度 DMP 2016 与 NuFast 2024 精度及同机 C++/Fortran 计时。** 对照在常密度均匀密度（各实验 PREM 弦平均 $\bar\eta$）下与 E1 比较 [Denton:2016; Denton:2024]；DMP 零阶/一阶 W1（W1 为保留完整旋转的非幺正变体，行和误差 DUNE $5.42\times10^{-6}$，非 DMP 二阶）与 NuFast N0/N1/N2（公开代码，Python 精度对照将常数覆盖为冻结的 1.267/$1.52\times10^{-4}$）的 DUNE/T2HK/JUNO 最大绝对差分别为：DMP0 $2.384\times10^{-4}$/$2.551\times10^{-5}$/$5.825\times10^{-7}$；DMP1 $7.073\times10^{-6}$/$1.873\times10^{-7}$/$6.452\times10^{-11}$；NuFast N0 $4.002\times10^{-6}$/$9.303\times10^{-8}$/$7.099\times10^{-11}$；N1 $3.122\times10^{-11}$/$1.554\times10^{-14}$/$5.557\times10^{-14}$；N2 $4.330\times10^{-15}$/$3.553\times10^{-15}$/$4.030\times10^{-14}$。DUNE 原生中位数（ns）：DMP C++ 0/1 为 $132.79$/$141.70$，NuFast C++ N0/N1/N2 为 $29.70$/$23.46$/$25.78$，Fortran 为 $34.64$/$29.38$/$32.00$（Apple clang 21.0.0、GNU Fortran 16.2.0，`-O3 -march=native`；N0 的 p10–p90 因首块负载较宽：C++ $24.97$–$40.12$，Fortran $29.44$–$54.05$）。canonical 新理论 Magnus $n=4$ 仅有 Python/NumPy 实现，DUNE/T2HK/JUNO 单能量中位数为 $322.851$/$325.448$/$322.015$ ms（profile 构建 $1.389$/$1.354$/$1.638$ ms 单列，合计 $324.240$/$326.802$/$323.654$ ms；幺正误差 $1.319$/$1.554$/$1.332\times10^{-15}$）；因无编译版新理论实现，该 Python 计时不得与原生 C++/Fortran 的纳秒级计时当作算法固有速度差。@quartz 已同步 tracked run 输出（README/JSON/MD，`8c5160e`）；@prism 审计确认 config SHA `cdce6629…5723` 不变。

## 6. 适用域、失效条件与已知限制

定义无量纲剖面相位范数

$$
\eta_1=\kappa\int_0^1|\delta A(s)|\,ds,\qquad
\eta_\infty=\kappa\max_{s\in[0,1]}|\delta A(s)|.
$$

由于 $\hat E(s)$ 是秩 1 投影的幺正共轭，$\|A_I(s)\|_2=\kappa|\delta A(s)|$，$\eta_1$ 就是 Magnus 展开绝对收敛判据中的积分范数；其适用域与收敛判据应引用 [Blanes:2009] 并结合实际剖面的 $\lambda$-缩放检验说明。$\eta_\infty$ 只控制局域相位变化，不能单独决定不同阶项的相对大小。本文的适用范围为：

1. 三味活性中微子、标准带电流物质势、沿路径已知或由声明模型给定的密度剖面 $A(s)$；
2. 路径内密度为正（中微子；反中微子符号按定义翻转）；
3. 剖面相位范数处于 $n=4$ 能达到目标误差的数值范围；地核穿越且 $\delta A$ 较大、低阶展开不收敛或收敛缓慢的路径列为失效边界并单独报告；
4. 仅对 $\delta A$ 作 Magnus 截断，不对 $\alpha$、$s_{13}$ 作 BMV 小角展开，因此在不违反常密度本征分解与 $\eta_1$ 条件时可用于 JUNO 的 MeV 能区；
5. PREM 分层参照的层数收敛误差（当前 6400 层下 3200 vs 6400 为 $4.08\times10^{-7}$）需在文章中与模型误差、参数不确定性分开报告；PREM 本身及 $Y_e$ 约定属于输入建模假设。

已知限制：本文不把低阶结果用于大 $\eta_1$ 剖面；不将 E1 与 E2 的物理差当作近似误差；不与历史复现常数混用；不把未运行的更高阶或更高精度结论写入文章。若 $n=4$ 在最终冻结基准上未达到 $\le10^{-6}$，应按约定停止并报告，等待用户批准后才考虑提高阶数。
