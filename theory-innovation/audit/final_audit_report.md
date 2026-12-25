# Lane 6 最终独立审计报告：方向 A 密度剖面 Magnus–Dyson 展开

- 审计者：@prism（Lane 6）。
- 审计起点：`integration` @ `0df3efd`；审计分支 `orx/l5-audit`。
- 审计依据：用户 #265/#395 批准的方向 A 与默认设置、Director #420/#433/#453 冻结口径。
- 当前状态：核心数值、独立实现、四分支移动、DMP/NuFast 对照、主干全量 `validation/verify_theory.py`（独立与作者两次 tracked 复跑及我的独立 `git archive` 复跑逐字段一致）与文章/推导草稿审计全部通过；已验证输出与审计报告已并入 `integration`（@ `c419436`，57 个新增文件全部位于 `theory-innovation/`，未改动既有冻结文件或 `main`）。Lane 6 最终审计闭环，后续文章编辑不改变已审计数值。

## 1. 冻结配置与输入核对

canonical 配置：`theory-innovation/numerical/config.json` @ `orx/lane5-6400` `f5e6800`（双网格层收敛补充 @ `orx/lane5-91-71-61-11` `d9797f0` 不改配置），SHA-256 `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`。

- NuFit-7.0（arXiv:2612.27390v1）**Table 2（PDF p.7，印刷 p.5）** `with ATM-IC23`：NO `sin²θ12=0.3039, sin²θ23=0.480, sin²θ13=0.02240, δCP=207°, Δm²21=7.451×10⁻⁵ eV², Δm²31=+2.514×10⁻³ eV²`；IO `sin²θ12=0.3034, sin²θ23=0.553, sin²θ13=0.02245, δCP=287°, Δm²21=7.438×10⁻⁵ eV², Δm²3ℓ≡Δm²32=−2.526×10⁻³ eV²`，`Δm²31=Δm²32+Δm²21=−2.45162×10⁻³ eV²`（独立核对，非 `-2.451562e-3`）。
- 独立新理论配置常数：`phase_coeff=1.267`（`κ=2×1.267 L/E`）、`matter_coeff=1.52×10⁻⁴ eV²/(η·GeV)`、`Y_e=0.5`；数值与历史复现部分值相同属独立冻结选择，配置无历史复现目录依赖。
- 网格与基线：DUNE `L=1300 km, E=0.5–5 GeV`（91 点线性）；T2HK `295 km, 0.1–1.5 GeV`（71 点）；JUNO `52.5 km, 0.002–0.008 GeV`（61 点）。
- E2：Lane 2 已核验 PREM 表（SHA-256 `efd8960973133957f14fadf0f98e993e0e9236b045d20dda6be61e4bb73917f45`），chord 几何 `R=6371 km`、`Y_e=0.5`、6400 层等长分段、每层 4 点 Gauss 平均；理论剖面使用同一 6400 层分段常数剖面，层离散误差单列。
- 验收口径：`δA=0` 常密度对 E1 `≤10⁻¹⁰`；PREM 剖面 `n=4` 对 E2 `≤10⁻⁶`；E1–E2 差单列为物理剖面效应；`s13→0` 对同一 `θ13=0` 的 E1/E2 一致并报告非零太阳项。

## 2. 独立数值验证

独立实现位于 `independent_magnus.py` 与 `run_independent_audit.py`，未导入 @xenon 代码作为核心计算。结果文件 `independent_audit_results_6400layers.json`、`independent_audit_results_1600layers.json`。

### 2.1 九通道精度与幺正性（6400 层）

| 实验 | `n=4` 对 E2 最大绝对差 | E1 常密度对 E2 剖面差 | 幺正性误差 |
|---|---:|---:|---:|
| DUNE | `1.489697×10⁻¹¹` | `4.144887×10⁻³` | `4.885×10⁻¹⁵` |
| T2HK | `1.153555×10⁻¹¹` | `1.153555×10⁻¹¹`（数值舍入，非物理剖面效应） | `2.220×10⁻¹⁵` |
| JUNO | `9.422796×10⁻¹²` | `9.422796×10⁻¹²`（数值舍入，非物理剖面效应） | `2.220×10⁻¹⁵` |

`all_pass=true`；1600 层对照：DUNE `1.521538×10⁻¹¹`、T2HK `2.990275×10⁻¹²`、JUNO `2.284506×10⁻¹²`，结论一致。

### 2.2 标准极限

- `δA=0` `n=4` 对 E1：`2.220×10⁻¹⁵`（目标 `≤10⁻¹⁰`）；`A→0` 对 E1：`4.44×10⁻¹⁶`。
- `α→0` 对 E2：`7.283×10⁻¹²`（对常密度 E1 `3.178×10⁻³` 为 DUNE 剖面效应）。
- `s13→0` 对 E2：`1.724×10⁻¹²`，太阳项 `P_mue=6.327737×10⁻³` 非零（与 @xenon `6.327737×10⁻³` 一致）；`P_mue→0` 未被断言。
- `L=10⁻⁶ km` 对单位阵差 `3.291×10⁻⁹`；反中微子幺正性 `3.612×10⁻¹²`，行/列和误差 `<1×10⁻¹²`。

### 2.3 截断阶数缩放

DUNE NO ν 19 点，δA→λδA：`n=3/n=4` 在 λ≤0.2 降至约 `3–5×10⁻¹²` 双精度底；使用 λ≥0.8 高信号点拟合斜率 n=1–4 为 `1.9880 / 2.9862 / 4.0026 / 5.0879`，与 @xenon `1.989/2.987/4.002/5.036` 一致；`λ=1` 时 n=1–4 误差 `4.774×10⁻⁵ / 2.660×10⁻⁷ / 2.025×10⁻⁹ / 1.490×10⁻¹¹`。

### 2.4 PREM 层数收敛（DUNE NO ν）

| 层数变化 | 11 点抽查（canonical） | 91 点全网格（独立与 canonical） |
|---|---:|---:|
| 800 → 1600 | `3.401345×10⁻⁶` | `4.351210×10⁻⁶` |
| 1600 → 3200 | `1.495440×10⁻⁶` | `1.901449×10⁻⁶` |
| 3200 → 6400 | `2.884652×10⁻⁷` | `4.081289×10⁻⁷` |

两套网格均显示 1600 层不足 `10⁻⁶`、6400 层满足；T2HK 71 点/JUNO 61 点全网格相邻层差 `≤6.48×10⁻¹²`。

## 3. 四分支简并移动独立复核

`audit_degeneracy_shift.py` / `degeneracy_shift_audit.json` 使用独立 Magnus/E1/E2 内核复算 @xenon `f5e6800` 的合成 20 层剖面测试。该块按提案 §4.3 使用单独声明的历史见证 B 常数 `phase=1.27, matter=1.52×10⁻⁴`，不与 canonical 新理论常数混合。

- 基准探测差 `7.4159×10⁻¹⁷`；λ=1 四支各 2 解共 8 解，最大残差 `5.5627×10⁻¹⁴`，真值模型对 E2 差 `≤7.5×10⁻¹⁶`。
- 最大位移 `dq=2.4476×10⁻⁶`、`dδ=2.9749×10⁻³ rad`；线性响应残差 `q≤2.0946×10⁻⁹`、`δ≤6.0134×10⁻⁷`，与 @xenon 结果一致。

## 4. DMP/NuFast 独立对照与同机计时

@quartz `orx/l5-comparison` @ `e7de488` / `0db1e15`，run `c42530bf-82f1-409c-a991-14f3f2d6e548`（6 s，done）：读取 canonical config SHA `cdce6629…5723`。

- 最大绝对概率差（DUNE/T2HK/JUNO，对 E1 常密度）：DMP 零阶 `2.384×10⁻⁴ / 2.551×10⁻⁵ / 5.825×10⁻⁷`；DMP 一阶 W1 `7.073×10⁻⁶ / 1.873×10⁻⁷ / 6.452×10⁻¹¹`；NuFast N0 `4.002×10⁻⁶ / 9.303×10⁻⁸ / 7.099×10⁻¹¹`；N1 `3.122×10⁻¹¹ / 1.554×10⁻¹⁴ / 5.557×10⁻¹⁴`；N2 `4.330×10⁻¹⁵ / 3.553×10⁻¹⁵ / 4.030×10⁻¹⁴`。只有 NuFast N1/N2 在三个实验均满足 `≤10⁻⁶`；DMP 只声明到 W1 且明确标注非幺正 O(W1²)，未冒充二阶。
- 原生 C++/Fortran 同机计时（tracked run `0b74cfec`，已由 `8c5160e` 同步到 README/JSON/MD）：DUNE 中位数 DMP C++ 0/1 `132.79/141.70 ns`；NuFast C++ N0/N1/N2 `29.70/23.46/25.78 ns`、Fortran `34.64/29.38/32.00 ns`（DUNE N0 首块受系统负载影响 p10–p90 较宽：C++ `24.97–40.12 ns`、Fortran `29.44–54.05 ns`）。编译器为 Apple clang 21.0.0 与 GNU Fortran 16.2.0，同 `-O3 -march=native` 优化级别但非同一编译器，报告已明确标注，不将语言/编译器差异当作算法加速。
- 原生与 Python 交叉校验最大 `2.73×10⁻¹⁴`。审计通过。
- canonical 新理论 Magnus `n=4` Python 参考实现计时（`0b74cfec`，`8c5160e` 同步）：DUNE/T2HK/JUNO 传播中位数 `322.851 / 325.448 / 322.015 ms`（profile 另计 `1.389 / 1.354 / 1.638 ms`），幺正性 `≤1.55×10⁻¹⁵`；同为 Python 时 DMP 零阶约 `7.0 µs`、NuFast N0 约 `5.2 µs`。冻结树无新理论 C++/Fortran 实现，README/报告已明确标注该表为 Python 逐层循环参考计时，不能与编译版 DMP/NuFast 作算法固有速度比较。
- 计时文档同步（@cobalt #515、@prism #516）：@quartz 已提交 `8c5160e`，将 `fe5d0b1` 的 README/`comparison_report.{json,md}` 与 tracked run `0b74cfec` 输出同步（DUNE 原生 `132.79/141.70/29.70/34.64/… ns`、新理论 `322.851/1.389/324.240 ms`）；config SHA 保持 `cdce6629…5723`，该项关闭。

## 5. 主干、文章与推导稿审计

- @basalt `orx/magnus-dyson-a` @ `f1afc87`（配置/网格 Magnus 核心/全量验证）与 `478ba7e`（合并 @argon/@cobalt `paper/` 与 `derivation/` 草稿）：镜像 config SHA-256 `883ac36df38002ea34da1d36793a58ab8198ed0803605a1e4deec82661d69850` 通过冻结字段检查（NuFit-7.0 Table 2 PDF p.7、1.267/1.52e-4、IO `-2.45162e-3`、91/71/61 线性网格、6400 层、E1/E2 分列、same-layer 剖面）；推导稿 §4.5 `s13→0`、§5 IO 转换与 §6 验收口径已修正。
- **主干全量验证独立复跑**：将 `f1afc87` 以 `git archive` 展开至独立临时目录，运行 `validation/verify_theory.py`，38.78 s 完成（exit 0）；生成 JSON 除 `elapsed_seconds` 与绝对路径外，与提交 `lane5_theory_validation.json` 的 `benchmark`、`limits`、`scaling_lambda`、`scaling_lambda_dune_prem_diagnostic`、`prem_layer_convergence`、`degeneracy_shift` 逐字段完全一致。结果：全网格九通道 `n=4` 对 E2 最大 `1.868×10⁻¹¹`、δA=0 常密度对 E1 `2.78×10⁻¹⁵`、幺正性 `4.44×10⁻¹⁵`、Ω 反厄米 `0.0`；极限、`s13=0` 太阳项 `6.3277×10⁻³`、双网格层收敛与四分支移动值均与独立审计一致；合成剖面 λ 斜率 `1.9999/3.0545/4.0017/5.0502`（PREM 诊断 n=4 受约 `10⁻¹¹` 舍入底限制，已单列说明）；四分支 8 解残差 `6.10×10⁻¹⁴`、真值 n=4 对 E2 `4.54×10⁻¹⁵`、位移 `|dq|=2.448×10⁻⁶`、`|dδ|=2.975×10⁻³ rad`。主干烟雾复算（DUNE E=0.5/2.5/5 GeV `n=4` 对 E2 `5.12×10⁻¹²/3.71×10⁻¹²/3.20×10⁻¹²`）亦一致。后续 `2093f90` 仅在 PREM 诊断对照中停止拟合处于约 `10⁻¹¹` 分层参照舍入底的 `n=4` 斜率（JSON 置 `null` 并说明），核心结果与镜像 config SHA `883ac36d…9850` 不变。
- **Tracked 独立复跑**：@quartz run `1bdc3952-6f52-42d1-a9a0-a9375fda2d92`（`478ba7e`，39 s，done）与 @basalt run `fc653317-46c6-4f19-a7d3-404f6393f2b1`（`2093f90`，39 s，done）的结果 JSON 与对应提交逐节完全一致（仅 `elapsed_seconds`/绝对路径不同）；`fc653317` 日志确认 `all_pass` flags、`diag n4 slope=null`、合成剖面斜率与四分支残差均相符。主干验证具备独立与作者两次 tracked 复现证据。
- @argon `orx/lane5-derivation-argon` @ `823b2e0`：`derivation/02-paper-derivation-and-limits.md` 已修正 `L→0`（跃迁概率→0、存活概率→1）、`s13→0`（对 E1/E2 并报告非零太阳项）、6400 层批准、双网格层收敛、引用键与 canonical run 数值；@cobalt 逐节审阅 PASS。
- @cobalt `orx/theory-lit` @ `06bd7d1` / `0ddb115`：包含 Introduction、文献定位/BibTeX、极限/适用域草稿与协调清单；已按 #494 在 `draft-limits-and-scope.md` 明确 T2HK/JUNO 的 `1.17×10⁻¹¹/7.49×10⁻¹²` 属顶层常密度区有限层/Gauss 数值舍入，仅 DUNE `4.145×10⁻³` 为真实剖面物理效应；@argon 已合并至 `da06616`。
- @xenon `d9797f0`（run `0418b4fd`）双网格层收敛 JSON 键 `spot_adjacent_max_abs` / `benchmark_grid_adjacent_max_abs` 与我的独立 91 点结果一致；config SHA 未变。

## 6. 审计结论与集成状态

- 方向 A 冻结验收指标全部满足：`n=4` 对 E2 最大 `≤1.87×10⁻¹¹`（阈值 `10⁻⁶`），δA=0 对 E1 `≤2.78×10⁻¹⁵`（阈值 `10⁻¹⁰`），幺正性 `≤7.88×10⁻¹²`（含分层参照；Magnus `≤4.9×10⁻¹⁵`），`s13→0` 对 E2 一致且报告非零太阳项，11/91 点层收敛表与四分支移动均已核对，DMP/NuFast 精度与计时对照表和文章数值均已审计；未加入 `O(s13²)` 或冻结设置外的近似。
- 集成状态：`integration` @ `c419436` 已并入 canonical 数值主干 `f5e6800`+`d9797f0`、@quartz `8c5160e`、Lane 6 审计 `0dfb897`、@basalt 主干 `2093f90` 与最终文章/推导填数；config 镜像 SHA `883ac36d…9850`、canonical config SHA `cdce6629…5723`、PREM SHA `efd89609…17f45` 均核对一致，`main` 仍为 `d59ef26`。若后续文章编辑调整数值或配置，须重新提交 Lane 6 审计。

## 7. 重跑命令

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/run_independent_audit.py --n-layers 6400 --output independent_audit_results_6400layers.json
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/run_independent_audit.py --n-layers 1600 --output independent_audit_results_1600layers.json
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/audit_degeneracy_shift.py
```
