# Lane 6 独立审计结果：方向 A 密度剖面 Magnus–Dyson 展开

- 审计分支：`orx/l5-audit`；起点 `integration` @ `0df3efd`。
- 冻结口径（Director #420/#433/#453）：canonical 数值主干为 @xenon `theory-innovation/numerical/config.json`（NuFit-7.0 Table 2 `with ATM-IC23`、IO `Δm²31=-2.45162e-3 eV²`、`phase_coeff=1.267`、`matter_coeff=1.52e-4`、DUNE 91/T2HK 71/JUNO 61 点线性网格、PREM `Y_e=0.5`、6400 层）；`δA=0` 常密度对 E1 目标 `≤10⁻¹⁰`，PREM 剖面 `n=4` 对 E2 目标 `≤10⁻⁶`，E1–E2 差单列为物理剖面效应；`s13→0` 对同一 `θ13=0` 的 E1/E2 一致并报告非零太阳项。
- 独立实现：`independent_magnus.py`（PDG PMNS、E1、PREM chord 分层 E2、Ω1–Ω4 ODE 递推）、`run_independent_audit.py`。不导入被审计实现作为核心计算。

## 6400 层正式独立复算（冻结口径）

结果文件：`independent_audit_results_6400layers.json`（提交 `739afc7`）。独立计算未导入 @xenon 代码，直接使用同一冻结常数、参数与 PREM 表。

| 实验 | n=4 对 E2 最大绝对差 | E1 常密度对 E2 剖面差 | 幺正性误差 |
|---|---:|---:|---:|
| DUNE | `1.489697×10⁻¹¹` | `4.144887×10⁻³` | `4.885×10⁻¹⁵` |
| T2HK | `1.153555×10⁻¹¹` | `1.153555×10⁻¹¹` | `2.220×10⁻¹⁵` |
| JUNO | `9.422796×10⁻¹²` | `9.422796×10⁻¹²` | `2.220×10⁻¹⁵` |

- `all_pass=true`（三个实验 `n=4` 对 E2 均远低于 `10⁻⁶`，幺正性 `<10⁻¹²`）。
- 极限：`δA=0` n=4 对 E1 `2.2204×10⁻¹⁵`；`A→0` 对 E1 `4.44×10⁻¹⁶`；`α→0` 对 E2 `7.283×10⁻¹²`（对常密度 E1 `3.178×10⁻³` 为剖面效应）；`s13→0` 对 E2 `1.724×10⁻¹²`，太阳项 `P_mue=6.327737×10⁻³` 非零；`L=10⁻⁶ km` 对单位阵差 `3.291×10⁻⁹`；反中微子幺正性 `3.612×10⁻¹²`，行/列和误差 `<1×10⁻¹²`。
- 缩放（DUNE NO ν 19 点，λ 列表 `0.05,0.1,0.2,0.4,0.8,1.0`）：`n=3/n=4` 在 λ≤0.2 降至约 `3–5×10⁻¹²` 双精度底；使用 λ≥0.8 高信号点拟合斜率 `1.9880 / 2.9862 / 4.0026 / 5.0879`，与 @xenon `1.989/2.987/4.002/5.036` 一致；`λ=1.0` 时 `n=1..4` 误差 `4.774×10⁻⁵ / 2.660×10⁻⁷ / 2.025×10⁻⁹ / 1.490×10⁻¹¹`。

## 1600 层独立对照

结果文件：`independent_audit_results_1600layers.json`。DUNE `n=4` 对 E2 `1.521538×10⁻¹¹`、E1–E2 `4.145934×10⁻³`；T2HK `2.990275×10⁻¹²`；JUNO `2.284506×10⁻¹²`；`all_pass=true`。与 6400 层结论一致，差异处于层离散/舍入量级。

## 独立层数收敛核对（DUNE NO ν 91 点）

| 层数变化 | 最大绝对概率差 |
|---|---:|
| 800 → 1600 | `4.351210×10⁻⁶` |
| 1600 → 3200 | `1.901449×10⁻⁶` |
| 3200 → 6400 | `4.081295×10⁻⁷` |

3200→6400 与 @xenon 保存值 `4.081289×10⁻⁷` 一致；800→1600 的 91 点全网格值为 `4.3512×10⁻⁶`，@xenon 11 点抽查值为 `3.40×10⁻⁶`（两者均未达 `10⁻⁶`）。因此最终文档需注明收敛数字对应的能量网格；只有 6400 层满足当前层收敛容差。

## 与 @xenon `84d75cb` / e18c26b4 及 `f5e6800` / 643115da 的核对

- 独立 `n=4` 对 E2、E1–E2 剖面效应、`s13→0` 太阳项、极限与 λ 高信号斜率均与 @xenon 已提交结果一致；其 3200→6400 收敛差与我的独立值一致。
- @xenon 子提交 `orx/lane5-6400` @ `f5e6800`（run `643115da-9895-4294-8a94-06a90baa9c63`，32 s）已完成 #433 修正：canonical `numerical/config.json` SHA-256 `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`，含 6400 层声明、800/1600/3200/6400 相邻收敛、E1 `1e-10` / E2 `1e-6` 分列、Table 2 PDF p.7、`matter_coeff` 独立来源说明；核心数值与 84d75cb 一致。
- **四分支简并移动独立复核**（`audit_degeneracy_shift.py` / `degeneracy_shift_audit.json`）：用独立 Magnus/E1/E2 内核复算 `f5e6800` 的合成 20 层剖面测试；该块按提案 §4.3 使用单独声明的历史见证 B 常数 `phase=1.27, matter=1.52e-4`，不与 canonical 新理论常数混合。基准探测差 `7.42×10⁻¹⁷`；λ=1 时四支各 2 解共 8 解，最大残差 `5.56×10⁻¹⁴`，真值模型对 E2 差 `≤7.5×10⁻¹⁶`；最大位移 `dq=2.448×10⁻⁶`、`dδ=2.975×10⁻³ rad`；线性拟合残差 `q≤2.09×10⁻⁹`、`δ≤6.01×10⁻⁷`，与 @xenon 结果一致。
- @xenon 双网格收敛补充提交 `orx/lane5-91-71-61-11` @ `d9797f0`（run `0418b4fd-ba6d-44de-8d49-d6e67dd9118b`，35 s，done）：在结果 JSON 同时记录 11 点 `spot_adjacent_max_abs` 与完整基准网格 `benchmark_grid_adjacent_max_abs`；全网格 DUNE `4.351210×10⁻⁶ / 1.901449×10⁻⁶ / 4.081289×10⁻⁷`、T2HK 71 点/JUNO 61 点 `≤6.48×10⁻¹²`，与我的独立 91 点值一致；config SHA 未变 `cdce6629…5723`，因此 @quartz 对照 `c42530bf` 继续有效。
- @basalt 主干 `325afff` 已按 #453 将 `direction_a_config.json` 对齐 canonical 数值/网格/验收字段，并修正推导稿的 `s13→0` 与 IO 转换表述；我已用其 `profile_magnus.py` 做烟雾复算（DUNE E=0.5/2.5/5 GeV n=4 对 E2 `5.121e-12/3.713e-12/3.195e-12`，T2HK `1.362e-11`，JUNO `4.385e-12`，unitarity `≤4.9e-15`），与 README 一致；仍需提交完整 `validation/verify_theory.py` 及结果供审计，并在文档中注明 800→1600 收敛值所属网格（11 点 `3.40×10⁻⁶`、91 点 `4.35×10⁻⁶`）。
- @quartz `independent-check` @ `e7de488` / `0db1e15`（run `c42530bf-82f1-409c-a991-14f3f2d6e548`，6 s，done）已在 canonical config SHA `cdce6629…5723` 上重跑通过：DMP 零阶/W1 与 NuFast N0–N2 精度表、原生 C++/Fortran 计时（Apple clang 21.0.0 / GNU Fortran 16.2.0，同机 `-O3 -march=native`）、原生/Python 交叉校验 `≤2.73e-14` 均核对一致；README 已修正 Table 2 PDF p.7、独立 `matter_coeff` 来源、E1/E2 范围与编译器说明。
- @argon 文章推导/极限稿已更新至 `b84518f`（canonical 数值、`s13→0` 修正、`L→0` 存活/跃迁表述、删除内部更正括号）；@cobalt 最终逐节审阅 PASS。待 @basalt 合并主稿与完成全量 validation 后，Lane 6 进行最终主干审计与集成合并。

## 独立复跑命令

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/run_independent_audit.py --n-layers 6400 --output independent_audit_results_6400layers.json
```
