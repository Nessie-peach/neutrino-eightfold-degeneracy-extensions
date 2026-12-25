# Lane 6 独立审计：方向 A 密度剖面 Magnus–Dyson 振荡矩展开

- 状态：最终独立审计已完成；见 `final_audit_report.md` 与 `independent_audit_summary.md`。
- 审计对象：方向 A 主干推导与代码、解析复核、数值实现与 E1/E2 验证、独立精度/速度对照与文章审阅稿。

## 审计范围与验收标准（按 Director #420 冻结口径）

1. 冻结配置：核对 NuFit-7.0（arXiv:2612.27390v1）**Table 2 `with ATM-IC23`** 参数（Table 1 为数据集标签）、IO 的 `Δm²31 = Δm²3ℓ + Δm²21` 转换、`phase_coeff=1.267`（对应 `κ=2×1.267 L/E`）、独立配置的 `matter_coeff=1.52×10⁻⁴` 及其选择依据、三实验能量范围（DUNE 0.5–5 GeV、T2HK 0.1–1.5 GeV、JUNO 2–8 MeV）、E1/E2 约定（PREM 表与 provenance、chord 几何、`Y_e=0.5`、1600 层与 800/1600 加倍收敛）、主截断 `n=4` 及 `n=1–4` 表；确认未从历史复现目录读取常数。
2. 解析推导：从 `H(s)=U diag(0, Δm²21, Δm²31) U† + A(s) E_ee` 与 `S(L)=T exp[-i κ ∫_0^1 H(s) ds]` 独立推导相互作用绘景、Magnus `Ω1–Ω4` 的系数、对易子次序、相位符号与反对易厄米性；核对 `S_n=S̄(1) exp(Ω1+…+Ωn)` 的幺正性与反中微子映射。
3. 标准极限与自洽性：独立复算 `δA≡0` 对 E1 差（目标 `≤10⁻¹⁰`）、真空、`α→0`、`L→0`、`S†S=I`、行和与概率范围；`s13→0` 按 #411/#412/#420 修正为与同一 `θ13=0` 的 E1/E2 精确解一致，并报告非零太阳项 `P_mue`，不要求 `P_mue→0`。
4. 截断缩放：对合成与 PREM 剖面独立做 `δA→λδA` 扫描，拟合 `n=1–4` 的斜率并检查 `O(λ^{n+1})`，报告拟合残差与适用 `λ` 区间。
5. 基准精度：独立实现 E1 常密度精确对角化与 E2 PREM 分层传播，对 DUNE、T2HK、JUNO 全部能区与 NO/IO、ν/ν̄、九个通道复算 `δA=0` 对 E1 与 PREM 剖面 `n=4` 对 E2 的最大绝对概率差（目标 `≤10⁻⁶`）、逐通道表与相对误差；E1 与 E2 的差作为剖面物理效应单列，不作为截断失败或提高阶数的依据；核对失败即停与提高阶数申请规则。
6. 简并移动：独立复核四分支（NO/IO × 上下八分圆）求解、去重规则、残差阈值、解数与每支解的移动，区分线性响应与高阶修正。
7. 对照与计时：复核 @quartz 的 DMP 2016 实现阶数标注、NuFast 公开代码对照、三实验九通道误差表与同机 C++/Fortran 计时（编译器、选项、重复次数、中位数与波动）。
8. 文章与可重复性：核对推导文章、常数表、适用域、未达项与一键命令；检查新文件只位于 `theory-innovation/`，不覆盖已冻结结果。

## 独立性约定

审计代码独立编写，不导入被审计实现作为核心计算；仅在交叉核对时读取其配置与结果文件。所有报告记录输入 SHA-256、固定常数、随机种子（如有）、实际运行命令与失败/未达项；不调参、不删点、不改变验收域。

## 文件

- `independent_magnus.py`：独立 PMNS、E1、PREM chord/E2 与 Magnus Ω1–Ω4 内核。
- `run_independent_audit.py`：6400/1600 层全量独立复算与层数收敛脚本。
- `independent_audit_results_6400layers.json`、`independent_audit_results_1600layers.json`：冻结口径独立结果（6400 层正式审计与 1600 层对照）。
- `independent_audit_summary.md`：独立审计数值汇总、层数收敛网格口径与待办事项。
- `final_audit_report.md`：Lane 6 最终独立审计报告（配置、独立数值、四分支、DMP/NuFast、文章核对与未完成项）。
- `audit_degeneracy_shift.py`、`degeneracy_shift_audit.json`：四分支简并移动独立复核脚本与结果。

## 运行

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/run_independent_audit.py --n-layers 6400 --output independent_audit_results_6400layers.json
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/audit_degeneracy_shift.py
```
