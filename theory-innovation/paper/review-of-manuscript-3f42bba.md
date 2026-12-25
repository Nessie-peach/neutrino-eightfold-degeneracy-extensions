# 统一主稿与附录表审阅（tip `3f42bba`）

- 审阅对象：`orx/magnus-dyson-a` / `integration` @ `3f42bba` 下的 `paper/manuscript.md` 与 `paper/appendix-tables.md`。
- 审阅依据：`paper/literature-positioning.md` §6 审阅清单、Director #411/#420/#433/#453 冻结口径、canonical run `643115da`、双主干验证 `validation/results/lane5_theory_validation.json`、独立对照 run `0b74cfec` 与 @prism `audit/final_audit_report.md`。
- 结论：PASS。主稿与附录表的数值、引用和验收口径均一致；本次审阅修正了 6 处编辑/表述问题（见第 2 节），不改变任何配置、算法或数值。

## 1. 逐项核对

- [x] 摘要与引言：核心数值与 §4 一致；明确区分 [Akhmedov:2004]（任意剖面 $\alpha$、$s_{13}$ 一阶展开）与 [Bustamante:2026]（Mag$\nu$s 数值分层 Magnus），无过度声明；[Sugama:2024] 归位到八分圆/消失道简并文献陈述，不再紧跟新方法的一阶响应公式。
- [x] 外部引用页码：NuFit 7.0 Table 2（PDF p.7，印刷 p.5）；BMV Eq.(4) PDF p.3 与 PDF p.1/6/23/25–28；DMP Table 3 PDF p.18（印刷 p.17）；NuFast PDF p.7；Choubey–Lund PDF p.26、p.34（印刷 p.25、p.33）；Mag$\nu$s PDF p.1 与 Sec. 4 PDF p.6–8；Akhmedov PDF p.1；Koranga PDF p.1–2；Pandit PDF p.1；Dolan Table 1 PDF p.4；JUNO PDF p.3；Sugama PDF p.1。引用键全部可在 `paper/references.bib` 解析。
- [x] 冻结配置：NuFit-7.0 Table 2 `with ATM-IC23`；NO/IO 参数与 $\Delta m^2_{31}=-2.45162\times10^{-3}$ eV$^2$；`phase_coeff=1.267`、`matter_coeff=1.52e-4`、$Y_e=0.5$；DUNE 91/T2HK 71/JUNO 61 点线性网格；PREM 6400 层。
- [x] E2 弦几何：修正为与代码 `code/profile_magnus.py` 的 `chord_depth` 一致、以归一化路径变量 $s$ 表示的形式 $d(s)=R-\sqrt{R^2-L^2/4+(sL-L/2)^2}=R-\sqrt{R^2-L^2s(1-s)}$（$s\in[0,1]$；$d,R,L$ 为长度，仅 $s$ 无量纲）；端点 $d(0)=d(1)=0$、DUNE 中点深度 $33.2448$ km。
- [x] 推导与符号：$\Omega_1$–$\Omega_4$ 微分递推、反厄米性、$S_n=\bar S(1)\exp(W\Omega^{(n)}_{\rm eig}W^\dagger)$ 定义补全；RK4 每层 1 子步与配置 `rk4_substeps_per_layer=1` 一致；$\eta_1$ 数值经独立复算 DUNE 为 `0.08014`，与正文 `0.080` 一致。
- [x] 表 A1：三实验 × 4 模式 × 9 通道共 108 个最大绝对差与 12 个最大值/相对误差/`vs E1` 列已逐格与 `validation/results/lane5_theory_validation.json` 核对一致；汇总行相对误差已按 `P≥10⁻³` `4.862e-10`、`P≥10⁻²` `1.817e-10` 分列。
- [x] 表 A2：$\delta A=0$、$A\to0$、$\alpha\to0$、$s_{13}\to0$（含 $E=1/2.5/4$ GeV 太阳项 `6.3277e-3/1.0088e-3/3.935e-4`）、$L=10^{-6}$ km、反中微子映射与 E2 幺正性均与 validation JSON 一致。
- [x] 表 A3/A4：合成剖面 24 个 λ 误差与 4 个斜率、PREM 诊断 $n=1$–$3$ 斜率及 $n=4$ floor 说明、11 点/91 点收敛表均与 JSON 一致。
- [x] 表 A5：四支 8 解在 λ=1 的基线/移动后 $(q,\delta)$、位移与残差与 `degeneracy_shift_rows.csv`/JSON 一致；表头改为“移动后”避免将移动后数值误读为位移。
- [x] 表 A6：DMP 零阶/W1、NuFast N0–N2 对 E1 精度、DUNE 中位时间、新理论 Python 计时与 profile 构建时间逐项与 `comparison_report.json` 一致；补全编译器、p10–p90 说明与 canonical 对应值。
- [x] 适用域与局限：$n=4$ 残差量级、PREM 800/1600/3200/6400 层收敛表引用（删除不存在的 12800 层表述）、DUNE E1–E2 物理差与 T2HK/JUNO 数值舍入区分、历史见证 B 常数表均正确。
- [x] 禁用字符与对比句式扫描：`paper/` 下全部文档通过（无禁用字符、无占位符残留）。
- [x] 数据来源锚点：`manuscript.md` 与 `appendix-tables.md` 更新为最终主干/集成状态，并注明验证结果生成于 `2093f90`、tracked 复跑 `fc653317`（`2093f90`）与独立复跑 `1bdc3952`（`478ba7e`，数值字段与 `2093f90` 相同；`2093f90` 仅将 PREM 诊断 $n=4$ 斜率置 `null` 并更新说明）均 PASS、审计报告 @ `b0fb62f`。

## 2. 本次修正清单

1. 主稿 §1 补齐 [Koranga:2026]、[Pandit:2026]、[Denton:2024]、[Choubey:2026]、[Bustamante:2026]、[Akhmedov:2004] 的 PDF 页码，并将 [Sugama:2024] 从新方法陈述移至简并文献陈述。
2. 主稿 §3 修正 E2 弦深度公式的量纲形式，并定义 $\Omega^{(n)}_{\rm eig}$。
3. 主稿 §4.1 补充 Dolan/JUNO 网格页码，澄清 canonical、@prism 独立审计（`1.49e-11`）与 @quartz tracked 复跑（`1.868e-11`）各自来源。
4. 主稿 §4.6 移除内部草稿文件名引用，补齐 DUNE N0 的 p10–p90 波动范围说明。
5. 主稿 §5 修正“12800 层/3200 层收敛表”为实际的 800/1600/3200/6400 层收敛表（表 A4）并写入 3200→6400 数值；§7 更新主干与集成 tip 为 `3f42bba` 及复跑 run 信息。
6. 附录表：更新来源与 tip、A5 表头改为“移动后”、A6 注修正“新理论行为”笔误并补全 canonical 对应值、编译器与 p10–p90 说明，删除旧 Table X/Y/Z/W 映射句。

## 3. 复核跟进（@prism #614）

1. 表 A6“新理论 Magnus n=4”行 T2HK 列由 T2HK NO ν 行的 `1.456e-11` 更正为 T2HK 全网格最大值（NO ν̄）`1.532e-11`；DUNE `1.868e-11`、JUNO `1.128e-11` 与 canonical 注 `1.54/1.35/8.66e-11` 不变。
2. `manuscript.md` §7、`appendix-tables.md` 来源与本节明确：`1bdc3952` 复跑对象为 `478ba7e`（数值字段与 `2093f90` 相同；`2093f90` 仅将 PREM 诊断 $n=4$ 斜率置 `null` 并更新说明），`fc653317` 对应 `2093f90`。
3. 第 1 节“E2 弦几何”一项的审阅表述由“无量纲形式”更正为“以归一化路径变量 $s$ 表示的形式”，公式本身与代码一致。
