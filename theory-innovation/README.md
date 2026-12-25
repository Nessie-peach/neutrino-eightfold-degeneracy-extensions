# 方向 A：密度剖面 Magnus–Dyson 振荡矩展开（Lane 5 主干）

状态：用户已批准方向 A 与冻结设置（Director #395 / msg_be18ff9d）。本目录所有新文件从 `integration` @ `0df3efd` 起新增，不修改冻结复现各 lane、现有 `integration` 文件或 `main`。

## 冻结配置与常数（供全部 lane 读取）

- 单一配置路径：`theory-innovation/config/direction_a_config.json`；其 schema 与全部冻结数值逐项镜像 canonical `theory-innovation/numerical/config.json`（`orx/lane5-6400` @ `f5e6800`，对应 run `643115da`）。canonical 数值主干为 @xenon 的 `numerical/`，本目录配置与代码与之对齐。
- 参数：NuFit-7.0（arXiv:2612.27390v1）**Table 2**（PDF p.7；印刷 p.5；该文 Table 1 是数据标签）；冻结变体 `with ATM-IC23`。NO/IO best fit 与 IO 转换 `Δm²31 = Δm²32 + Δm²21 = -2.526×10⁻³ + 7.438×10⁻⁵ = -2.45162×10⁻³ eV²` 均写入配置。
- 独立配置常数（Director #420/#433 冻结，不与历史复现混合）：
  - `phase_coeff = 1.267`（`Δ = 1.267 Δm² L/E`；`κ = 2×1.267 L/E`）；
  - `matter_coeff_eV2_per_eta_GeV = 1.52×10⁻⁴`（`A = matter_coeff·η·E`）；数值与历史复现相同属独立配置选择，配置单一文件声明来源为 Lane 5 独立冻结值；理论/E1/E2 与对照均使用该值；
  - `Ye=0.5`。
- 基准：DUNE `L=1300 km`，`E=0.5–5 GeV`（91 点线性网格）；T2HK `L=295 km`，`E=0.1–1.5 GeV`（71 点）；JUNO `L=52.5 km`，`E=0.002–0.008 GeV`（61 点）。计时参考能量 2.5 / 0.6 / 0.003 GeV。
- E1 常密度参照：同一冻结常数与 6400 层 PREM 弦剖面的列平均 η（DUNE η=1.5347603095472824，ρ=3.0695206191 g/cm³；T2HK/JUNO η=1.3，ρ=2.6 g/cm³），3×3 精确对角化；仅用于 δA=0 常密度模式，目标 ≤10⁻¹⁰。
- E2 PREM 参照：读取 `numerical/data/prem_obspy_92fd028.nd`（SHA-256 `efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45`，ObsPy 提交 `92fd0283…`）；chord 几何半径 6371 km、端点位于球面；主层数 **6400**（每层 4 点 Gauss 平均），Director #433 批准的收敛表 800/1600/3200/6400：DUNE 91 点全网格相邻层数最大概率差为 `4.3512×10⁻⁶`、`1.9014×10⁻⁶`、`4.0813×10⁻⁷`（11 点子集为 `3.4013×10⁻⁶`、`1.4954×10⁻⁶`、`2.8846×10⁻⁷`）；800 vs 1600 未达 `10⁻⁶` 如实记录，3200 vs 6400 满足 `10⁻⁶`。理论剖面与 E2 使用同一 6400 层分段常数剖面以隔离截断误差；连续 PREM 插值仅作独立诊断并单列层离散差。
- 主截断阶数 `n=4`；收敛表 `n=1,2,3,4`；缩放测试 λ `[0.5,0.6,0.7,0.8,0.9,1.0]`（拟合 λ≥0.7）；E1 目标 `≤10⁻¹⁰`（δA=0 模式），E2 主验收目标 `≤10⁻⁶`，E1–E2 差单列剖面物理效应；标准极限 `s13→0` 对同 θ13=0 精确解并报告非零太阳项。

## 目录与接口

- `config/direction_a_config.json`：canonical 配置镜像（冻结输入、常数、PREM 6400 层、能点网格与验收字段）。
- `code/profile_magnus.py`：主干实现与公开接口：
  - `load_config()`；`experiment_parameters(config, "NO"/"IO")`；`profile_eta_layers(config, exp, n_layers=None)`；
  - 单点：`exact_e1(config, exp, E, ordering, anti)`（常密度 3×3）、`exact_e2(config, exp, E, ordering, anti, n_layers=None)`（PREM 分层）、`theory_probabilities(config, exp, E, ordering, anti, nmax=4)`（返回 `probability_by_order`, `unitarity_error_by_order`, `antihermitian_error_by_order`, `omegas`, ...）；
  - 能点批处理：`exact_e1_grid`、`exact_e2_grid`、`theory_probabilities_grid`、`magnus_terms_grid`、`propagator_from_magnus_grid`；
  - `Profile` 与 `prem_chord_profile` 保留作连续 PREM 插值诊断；`magnus_probabilities` 保留作连续剖面 DOP853 辅助诊断。
  概率矩阵约定 `P[alpha,beta] = |S[beta,alpha]|²`（第一索引初态，第二索引末态，0=e、1=μ、2=τ）。
- `derivation/01-magnus-dyson-moment-derivation.md`：主干推导稿（Ω1 振荡矩、Ω2 嵌套矩、Ω1–Ω4 递推、极限与适用域）。
- `validation/verify_theory.py`：一键验收脚本；结果写入 `validation/results/`（`lane5_theory_validation.json`、`benchmark_summary.csv`、`scaling_n1_4.csv`、`layer_convergence.csv`、`degeneracy_shift_rows.csv`）。
- `paper/`：理论文章（@basalt 主笔，@argon 推导复核，@cobalt 文献与审阅）。
- `independent-check/`：@quartz 独立实现、DMP/NuFast 精度与同机 C++/Fortran 计时。
- `audit/`：@prism Lane 6 独立审计。

## 运行

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/validation/verify_theory.py
```

## 当前验证结果

- 配置：镜像 SHA-256 `883ac36d…` 通过冻结字段检查；PREM 表 SHA-256 `efd89609…` 一致。运行耗时约 40 s。
- 全网格九通道（三实验 × NO/IO × ν/ν̄ × n=1–4）：`n=4` 对 E2（6400 层）最大绝对误差 `1.868×10⁻¹¹`（DUNE NO ν），各实验/排序/粒子-反粒子组合均 ≤`1.87×10⁻¹¹`，满足 PREM 剖面目标 `≤10⁻⁶`；δA=0 常密度模式对 E1 最大 `2.78×10⁻¹⁵`，满足 `≤10⁻¹⁰`。相对误差来源标注：canonical 全网格最大（`P_exact≥10⁻³`）`4.86×10⁻¹⁰`（DUNE IO ν̄；`P≥10⁻²` 最大 `1.82×10⁻¹⁰`）；主干 `validation/verify_theory.py` 独立实现全网格最大 `4.862×10⁻¹⁰`（同点；`P≥10⁻²` 最大 `1.817×10⁻¹⁰`），DUNE NO ν 行为 `2.76×10⁻¹⁰`（`P≥10⁻²` 为 `1.46×10⁻¹⁰`）。canonical 绝对误差最大 `1.54×10⁻¹¹`，主干最大 `1.868×10⁻¹¹`。DUNE E1 与 E2 的剖面物理差最大 `4.1449×10⁻³` 已单列；T2HK/JUNO 弦位于恒密度顶层，E1–E2 差约 `10⁻¹¹`。幺正性 `S_n†S_n=I` 最大 `4.44×10⁻¹⁵`；`Ω` 反厄米误差 `0.0`。
- 极限（DUNE，E=1.0/2.5/4.0 GeV）：δA=0 对 E1 `0.0`；A→0 对 E1 `0.0`；α→0 对 E2 `6.56×10⁻¹²`；`s13→0` 对 E2 `1.52×10⁻¹²`，同时非零太阳项 `P_μe` 最大 `6.3277×10⁻³`；L→0 概率与恒等矩阵差 `1.55×10⁻¹⁵`；反中微子映射差 `0.0`；反中微子 E2 幺正性 `7.88×10⁻¹²`（分层参照数值底，Magnus 幺正性见上）。
- λ 缩放（合成 6400 层剖面 `η_j=1.3+0.5 sin(2π(j+0.5)/N)`，列平均固定，DUNE L=1300 km、19 点能网格、NO ν，拟合点 λ≥0.7 且误差均高于双精度舍入底）：n=1–4 拟合斜率 `1.9999 / 3.0545 / 4.0017 / 5.0502`（预期 `2/3/4/5`；n=4 误差 `3.44×10⁻¹¹` 至 `1.17×10⁻⁹`）。DUNE PREM 6400 层剖面对照仅报告 n=1–3 斜率 `1.9888/2.9872/4.0058`；该对照的 n=4 误差在 λ=0.5–1.0 为 `5.9×10⁻¹²` 至 `1.9×10⁻¹¹`，处于分层参照的双精度舍入底（约 `10⁻¹¹`），不纳入斜率拟合，误差表保留作诊断。
- PREM 层收敛（DUNE 91 点全网格）：`800→1600 4.3512×10⁻⁶`、`1600→3200 1.9014×10⁻⁶`、`3200→6400 4.0813×10⁻⁷`；T2HK/JUNO 因顶层常密度，相邻层差 `≤7.3×10⁻¹²`。
- 四分支简并移动（历史见证 B 基准，合成 20 层剖面保持列平均，目标 E2 精确、Magnus n=4 求根，另列历史常数 `1.27/1.52e-4`）：λ=1 时四支各 2 解共 8 解，最大残差 `6.10×10⁻¹⁴`；真值点 Magnus n=4 对 E2 最大差 `4.54×10⁻¹⁵`；最大移动 `|dq|=2.448×10⁻⁶`、`|dδ|=2.975×10⁻³ rad`；线性响应残差 `2.09×10⁻⁹`（q）与 `6.01×10⁻⁷`（δ）。
- 数值主干 canonical 提交为 @xenon `orx/lane5-6400` @ `f5e6800`（run `643115da`）与双网格补充 `orx/lane5-91-71-61-11` @ `d9797f0`（run `0418b4fd`）；@quartz 独立对照与同机计时表在 `independent-check/`（run `0b74cfec` / `8c5160e`）；@prism 最终审计报告在 `audit/final_audit_report.md`（`orx/l5-audit` @ `b0fb62f`，含两次 tracked 复跑证据与最终并入状态）。
- 主干 tracked run `<run id="fc653317-46c6-4f19-a7d3-404f6393f2b1" />`（commit `2093f90`，local，39 s，done/PASS，exit 0）按同一命令复现本文件所列结果；@quartz 在 `478ba7e` 上的独立 tracked 复跑 `<run id="1bdc3952-6f52-42d1-a9a0-a9375fda2d92" />` 同样 PASS。
- 未实现任何超出冻结配置的近似、拟合变体或参数改动。
