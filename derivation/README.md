# 规范 05 推导与极限校验

本目录收录 1–2 太阳–物质重求和（规范 05）的解析推导、决策记录与极限校验，历史常数固定为 `1.27`、`1.52×10⁻⁴`、`Δm²₂₁ = 5×10⁻⁵ eV²`、`|Δm²₃₁| = 3×10⁻³ eV²`、`sin²2θ₁₂ = 0.8`。

## 文件

- `02-solar-resummation-proposal.md`：早先选项 (a) 推导草案，已被 `05-approved-solar-resummation-spec.md` 取代；其外态相位与耦合需按 05 执行。
- `03-full-grid-decision-brief.md`：完整矩形 `5×10⁻⁴` 验收的证据与选项 (a)/(b) 对照。
- `05-approved-solar-resummation-spec.md`：用户批准的定稿规范，含假设、保留项、省略项、验收域、停止条件与最终验收记录。
- `checklist.md`：推导阶段检查表。
- `verify_resummed_limits.py`、`resummed_limits_check.json`：标准极限、反中微子映射、奇点与 20×20 样本网格核对脚本及结果。

## 运行

在仓库根目录执行：

```bash
uv run --isolated --no-project --with numpy --with scipy python derivation/verify_resummed_limits.py
```

该脚本只依赖 `numpy`，写出 `derivation/resummed_limits_check.json`。全矩形 200×200 验收在 `numerical/validate_resummation.py`，独立保留 `c13` 变体在 `resummation/run_all.py`，独立审计在 `audit/audit_solar_resummation.py`。
