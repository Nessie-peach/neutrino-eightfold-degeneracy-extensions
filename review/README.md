# 中微子振荡现状综述（截至 2026 年 12 月）

本目录包含 Lane 4 综述交付物：一篇以 2026 年 12 月可得文献为边界的综述文章、文献来源清单与可重跑的来源下载/页码核查脚本。

## 交付物

- `neutrino-oscillation-status-2026-12.md`：综述正文（约 27k 字符，含 5 张表、10 节、参考文献与页码核对清单）。
- `sources/manifest.json`：9 个来源 PDF 的 arXiv 编号、版本日期、标题、页数与 SHA-256（检索日期 2026-12-19）。
- `sources/fetch_sources.sh`：重新下载 9 个来源 PDF 并核对 SHA-256（本仓库已附 PDF，可直接离线校验）。
- `sources/verify_claims.py`：逐条检查正文 106 项关键数字是否出现在所引 PDF 页码上（需系统安装 poppler 的 `pdftotext`）。
- `sources/check_citations.py`：用 `pdfinfo` 读取每个来源 PDF 的实际页数并与 `manifest.json` 比对，解析正文全部引用键与页码，核对页码范围不超过实际 PDF 页数，并输出 `results/citation_audit.json`（240 条引用、337 个页码引用、0 越界）。
- `sources/run_verification.sh`：一键执行下载校验、数字核查与引用页码核查。
- `sources/verification_report.txt`：上述核查脚本的完整输出快照（106/106 PASS）。

## 一键运行

在子仓库根目录执行：

```bash
# 下载/校验来源 PDF，核对正文数字与引用页码（结果写入 results/）
bash review/sources/run_verification.sh
```

也可分步运行（仅依赖系统 `pdftotext`、`pdfinfo`，无需额外 Python 包）：

```bash
bash review/sources/fetch_sources.sh
python3 review/sources/verify_claims.py
python3 review/sources/check_citations.py
```

## 覆盖的 2026 年 12 月边界文献

| 文献键 | arXiv | 版本 | 内容 |
|---|---|---|---|
| [NF7] | 2612.27390 | v1，2026-12-16 | NuFIT 7.0 全球拟合与质量排序稳健性 |
| [B26] | 2612.18488 | v1，2026-12-11 | JUNO 时代全球拟合 |
| [JUNO26] | 2609.37895 | v2，2026-12-16 | JUNO 207.2 天测量与质量排序迹象 |
| [ATM26] | 2610.12208 | v2，2026-10-21 | SK+IceCube+ORCA 大气联合分析与 JUNO 联合 |
| [T2KNOvA25] | 2510.19888 | v2，2025-10-24 | T2K+NOvA 联合分析（Nature 646, 818 (2025)） |
| [Dolan26] | 2612.18576 | v1，2026-12-11 | 长基线现状与 Hyper-K/DUNE 前景（ICHEP 2026） |
| [NF6] | 2410.05380 | v2，2025-10-28 | NuFIT-6.0（对照基线） |
| [DUNE25] | 2503.23291 | v1，2025-03-30 | DUNE 科学计划（Phase I/II 配置） |
| [BMV02] | hep-ph/0112119 | v1，2001-12-07 | Barger–Marfatia–Whisnant 八重简并经典论文 |

## 范围与限定

- 综述只使用上列本地 PDF 中可核对的内容；所有数值均给出 arXiv 编号、PDF 页码以及表/式/节号。
- 2026 年 12 月的四套分析均为 arXiv 预印本或会议报告；其数值为检索日快照，后续版本可能更新。
- PDF 页码从标题页起计为第 1 页，与 `pdftotext -f/-l` 的物理页编号一致。
- 文中将结论分为“已确认结果”“张力与未达发现的倾向”“推测与待检验陈述”三级；质量排序与 IO 下 CP 破坏的表述均为条件性陈述。
- 本综述不包含超出所引 PDF 的独立数据分析，也不对质量排序或 CP 破坏做超出原文的断言。
