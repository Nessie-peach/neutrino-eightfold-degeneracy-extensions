# Lane 5 理论文章协调与最终冻结状态

更新：2026-12-19；冻结口径以 Director #420/#433/#453 为准。

## 1. 最终交付分支与运行记录

| 内容 | 分支 / commit / run | 说明 |
|---|---|---|
| 文献定位、25 条 BibTeX、写作提纲、审阅清单 | `orx/theory-lit` @ `7f371a4`；已并入主干 | `paper/literature-positioning.md`、`paper/references.bib`、`paper/README.md` |
| Introduction / Related Work 与数值填入 | `orx/theory-lit` @ `7f371a4`；已并入主干 | `paper/draft-introduction.md`；冻结数值已填入，最终审阅记录 `paper/final-review-66515d2.md` |
| 标准极限、截断缩放、E1/E2、适用域与对照表 | `orx/theory-lit` @ `7f371a4`；已并入主干 | `paper/draft-limits-and-scope.md`；含表 X/Y/Z/W、双网格收敛表、λ-floor 说明、T2HK/JUNO 数值舍入标注 |
| 统一单文件主稿与附录大表 | 主干 `paper/manuscript.md`、`paper/appendix-tables.md` | 摘要、引言、理论、配置、结果、适用域、结论；表 A1–A6（九通道逐通道误差、极限、λ 缩放、层收敛、四分支 8 解移动、DMP/NuFast 对照与计时） |
| @argon 推导/极限合并稿与审阅 | `orx/lane5-derivation-argon` @ `f57295a`；已并入主干 | `derivation/01-magnus-derivation-review.md`、`derivation/02-paper-derivation-and-limits.md`、`paper/review-of-derivation-draft-20cf733.md` |
| canonical 数值主干与双网格补充 | `orx/lane5-6400` @ `f5e6800`；`orx/lane5-91-71-61-11` @ `d9797f0`；run `643115da-9895-4294-8a94-06a90baa9c63`、`0418b4fd-ba6d-44de-8d49-d6e67dd9118b` | config SHA `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`；n=4 对 E2 最大 `1.54e-11`、幺正性 `4.00e-15`、四分支 8 解残差 `5.34e-14`；11 点与 91/71/61 点收敛表并列 |
| DMP/NuFast 独立对照与同机计时 | `orx/l5-comparison` @ `8c5160e`；run `0b74cfec-d762-4d95-b662-c7bd3ace7ca3` | `independent-check/results/comparison_report.{json,md}`、`accuracy_channels.csv`；config SHA 同一冻结值 |
| Lane 6 独立审计 | `orx/l5-audit` @ `b0fb62f`（最终闭环，含 `1bdc3952`/`fc653317` tracked 复跑证据） | `audit/final_audit_report.md`、`audit/independent_audit_results_6400layers.json`、`audit/independent_audit_results_1600layers.json` |
| @basalt 主干代码、镜像配置与完整验证 | `orx/magnus-dyson-a` 与 `integration` 最终 tip；验证提交 `2093f90`；tracked run `fc653317-46c6-4f19-a7d3-404f6393f2b1`（39 s，done/PASS，`2093f90`）；@quartz 复跑 `1bdc3952-6f52-42d1-a9a0-a9375fda2d92`（`478ba7e`，数值字段与 `2093f90` 相同）PASS | `config/direction_a_config.json` SHA `883ac36d…d69850` 数值镜像 canonical；`validation/verify_theory.py` 与 `validation/results/`；全网格九通道 n=4 对 E2 最大 `1.868e-11`、δA=0 对 E1 `2.78e-15`、幺正性 `4.44e-15`、λ 合成剖面斜率 `1.9999/3.0545/4.0017/5.0502`、四分支 8 解残差 `6.10e-14` |

## 2. 最终验收结论

- 所有冻结验收指标满足：$\delta A=0$ 常密度模式对 E1 $\le10^{-10}$（主干最大 $2.78\times10^{-15}$）；PREM 6400 层剖面模式 $n=4$ 对 E2 $\le10^{-6}$（canonical 最大 $1.54\times10^{-11}$，主干最大 $1.868\times10^{-11}$）；E1–E2 差作为真实剖面物理效应单列（DUNE 约 $4.145\times10^{-3}$，T2HK/JUNO 为顶层常密度数值舍入量级）。
- 相对误差：canonical 全网格最大 $4.86\times10^{-10}$（$P\ge10^{-3}$，DUNE IO ν̄）/ $1.82\times10^{-10}$（$P\ge10^{-2}$）；主干验证全网格最大 $4.862\times10^{-10}$ / $1.817\times10^{-10}$（同点）；DUNE NO ν 行对应 $2.76\times10^{-10}$ / $1.46\times10^{-10}$。两套实现最大绝对差同量级（$1.54\times10^{-11}$ 与 $1.868\times10^{-11}$）。
- 层数收敛双口径并列：DUNE 11 点抽查 `800→1600 3.4013e-6`、`1600→3200 1.4954e-6`、`3200→6400 2.8846e-7`；91 点全网格 `4.3512e-6`、`1.9014e-6`、`4.0813e-7`；1600 层不足，6400 层达标（Director #433 批准）。
- λ 缩放：主检验用合成 6400 层剖面（列平均固定），$n=1$–$4$ 斜率 `1.9999/3.0545/4.0017/5.0502`；DUNE PREM 诊断 $n=4$ 误差处于分层参照约 $10^{-11}$ 舍入底，不拟合其斜率，仅报告误差表。
- 四分支简并移动：$\lambda=1$ 四支各 2 解共 8 解，canonical 最大残差 $5.34\times10^{-14}$（主干 $6.10\times10^{-14}$），真值点 $n=4$ 对 E2 约 $4.55\times10^{-15}$，最大移动 $|dq|=2.448\times10^{-6}$、$|d\delta|=2.975\times10^{-3}$ rad，线性响应残差 $\le6.01\times10^{-7}$。
- @prism 最终独立审计报告（`orx/l5-audit` @ `b0fb62f`，含两次 tracked 复跑 `1bdc3952`/`fc653317` 证据）已闭环；@quartz 独立对照与计时表已按 canonical config SHA 同步并 PASS；@cobalt 最终逐节审阅 PASS（`paper/final-review-66515d2.md`）。
- 统一单文件主稿 `paper/manuscript.md` 与附录表 `paper/appendix-tables.md` 已就绪，草稿中的占位符均已清除；全部内容仅使用已审计冻结数值。

## 3. 已锁定且不得回退的表述

- NuFit 7.0 振荡参数在 **Table 2（PDF p.7，印刷 p.5）**；Table 1（PDF p.5）是数据集标签。
- $s_{13}\to0$：与同一 $\theta_{13}=0$ 的 E1/E2 精确解一致，并报告非零太阳项 $P_{\mu e}$；不写 $P_{\mu e}\to0$。
- $L\to0$：跃迁概率趋于 0，存活概率趋于 1。
- $\delta A=0$ 常密度模式对 E1 验收 $\le10^{-10}$；PREM 剖面模式 $n=4$ 对 E2 验收 $\le10^{-6}$；DUNE E1–E2 差 $4.145\times10^{-3}$ 为真实剖面物理效应单列，T2HK/JUNO 的 $10^{-11}$ 量级差值为数值舍入；均不作为提高阶数的依据。
- 新理论常数取冻结值 `phase_coeff=1.267`、`matter_coeff=1.52e-4`（独立配置；不得与历史复现参数/Table IV 混用）。
- 贡献表述：列平均常密度精确解 + $\delta A$ 的解析 Magnus–Dyson 振荡矩展开（$F_{ij}$、$\Omega_2$ 嵌套交换子、任意阶递推、严格幺正截断、四分支简并移动）；明确区分 [Akhmedov:2004] 与 [Bustamante:2026]，不写“首次对任意剖面展开”。
