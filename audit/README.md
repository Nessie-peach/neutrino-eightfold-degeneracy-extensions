# 规范 05 独立审计

本目录保存对规范 05（1–2 太阳–物质重求和完整 `s13` 一阶耦合）的独立审计脚本与结果。

## 文件

| 文件 | 内容 |
|---|---|
| `audit_solar_resummation.py` | 独立实现规范 05 解析式与精确 3×3 参照，核对极限、200×200 Table IV 网格、50×50 网格并生成残差图 |
| `audit_solar_resummation_dense.py` | 300×300、400×400 网格及 `L ∈ [3600,4000] km、E ∈ [4,7] GeV` 局部精化 |
| `solar_resummation_audit.json` | 独立审计结果（含 200×200 固定/连续 δ 最大差与分 δ 统计） |
| `solar_resummation_dense_audit.json` | 加密网格与局部精化审计结果 |
| `solar_resummation_residual_map.csv`、`solar_resummation_residual_map.svg` | 200×200 残差数据与图 |

## 运行

```bash
# 约 10 秒
uv run --isolated --no-project --with numpy --with scipy python audit/audit_solar_resummation.py

# 约数分钟，300/400 网格加密
uv run --isolated --no-project --with numpy --with scipy python audit/audit_solar_resummation_dense.py
```

两个脚本只依赖 `numpy`，在 `audit/` 内写出各自的结果并覆盖同名文件。

## 审计结论摘要

- 规范 05 200×200 Table IV：固定四 δ 最大 `3.516621×10⁻⁴`、连续 δ `3.669098×10⁻⁴`，`0/40000` 超 `5×10⁻⁴`。
- 独立实现与 @xenon 官方实现一致到 `≤ 1.5×10⁻¹⁵`；400×400 固定/连续 δ 为 `3.517518×10⁻⁴` / `3.669853×10⁻⁴`，局部精化最大 `3.669836×10⁻⁴`。
- 省略 `O(αs13)` 项的简化版本未达 `5×10⁻⁴`；保留精确 `c13` 的独立变体见 `../resummation/`。
