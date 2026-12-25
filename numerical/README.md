# 规范 05 数值实现与共享核心

本目录包含定稿规范 05 的 1–2 太阳–物质重求和实现、共享的常密度精确对角化与 PREM 工具，以及最终数值结果。

## 文件

| 文件 | 内容 |
|---|---|
| `solar_resummation.py` | 规范 05 重求和：1–2 子块精确对角化 + 完整一阶 `s13` 耦合（含 `O(α s13)` 项与终态相位 `J±`），不含 `O(s13²)` 修正 |
| `validate_resummation.py` | 200×200 Table IV 全网格固定/连续 `δ` 最大绝对与相对误差、加密网格、标准极限与残差图 |
| `bmv_core.py` | 共享的 PMNS 矩阵、原文 Eqs. (9)–(16) 解析概率、独立 3×3 精确对角化与 Table IV `η(L)` 插值 |
| `prem_model.py`、`data/prem_obspy_92fd028.nd` | PREM 密度表解析、弦几何、分层平均与电子密度（供方向 A 分层参照使用）；数据来源见 `data/PROVENANCE.md` |
| `results/resummation_validation.json` | 规范 05 全网格、加密网格、极限检查的保存结果 |
| `results/resummation_error_summary.csv`、`results/resummation_error_by_channel_delta.csv` | 分通道/`δ` 误差汇总 |
| `results/resummation_residual_map_200x200.csv`、`results/figures/resummation_residual_map.svg` | 200×200 残差数据与图 |

## 运行

```bash
uv run --isolated --no-project --with numpy --with scipy python numerical/validate_resummation.py
```

约 2–10 秒（按机器负载），只依赖 `numpy`。脚本会覆盖 `results/` 下的规范 05 结果文件。

## 验收口径

- 网格：`Eν ∈ [0.5,20] GeV`、`L ∈ [100,4000] km` 几何等距 200×200（40000 个 `(L,E)` 点），每点覆盖 NO/IO、ν/ν̄、`δ ∈ {0, π/2, π, 3π/2}`，并解析计算连续 `δ` 最坏情形。
- 密度：Table IV 平均 `η(L)` 线性插值，`L ≤ 800 km` 取 `1.284400`。
- 阈值：最大绝对概率差 `≤ 5×10⁻⁴`；相对误差分母为精确概率，另按 `P_exact ≥ 10⁻³`、`10⁻²` 分层报告。
- 结果：固定四 `δ` 最大 `3.516621×10⁻⁴`，连续 `δ` `3.669098×10⁻⁴`，`0/40000` 超阈值；400×400 加密 `3.517518×10⁻⁴` / `3.669853×10⁻⁴`。独立保留 `c13` 变体见 `../resummation/`，官方验收以规范 05 为准。

## 限制

- 1–2 重求和只保留 `s13` 一阶线性耦合；`A→0`/`α→0` 的残余是明确的 `O(s13²)` 截断项。
- 主验收采用 Table IV 常密度平均；不包含 PREM 分层在规范 05 中的重算（PREM 仅用于方向 A 的分层参照）。
- 不包含事件率、探测器响应或 `χ²` 拟合。
