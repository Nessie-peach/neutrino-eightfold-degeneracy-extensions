# 中微子八重简并项目：论文复现之外的拓展内容

本仓库收录 BMV 2002 论文复现之外的拓展研究：截至 2026 年 12 月的中微子振荡进展综述、1–2 太阳–物质重求和（规范 05）的推导/实现/审计，以及密度剖面 Magnus–Dyson 振荡矩展开的理论文章、完整计算程序、独立对照和审计结果。

- 论文复现主仓库：[Nessie-peach/neutrino-eightfold-degeneracy-reproduction](https://github.com/Nessie-peach/neutrino-eightfold-degeneracy-reproduction)
- 复现目标论文：V. Barger, D. Marfatia, K. Whisnant, *Breaking Eight-fold Degeneracies in Neutrino CP Violation, Mixing, and Mass Hierarchy*, Phys. Rev. D 65, 073023 (2002), arXiv:hep-ph/0112119。
- 本仓库**不包含**集成在主仓库中的原论文复现程序、Fig. 2–5 复现、三类二重简并与八重简并反解/扫描、PREM 复现校验，以及原论文实验配置判据的概率层面复现；这些在主仓库中维护。
- 现有公开数据与限制：原论文没有给出事件级实验输入，也没有与 2002 年超级束配置匹配的公开事件数据集；本仓库不包含事件能谱、事件率、探测器响应、系统误差拟合或 $\chi^2$ 分析。

简要介绍见 [EXTENSIONS_OVERVIEW.md](EXTENSIONS_OVERVIEW.md)；项目完整总结见 [PROJECT_SUMMARY_2026-12-25.md](PROJECT_SUMMARY_2026-12-25.md)。

## 内容总览

| 目录 | 内容 | 入口 |
|---|---|---|
| `review/` | 截至 2026-12 的三味中微子振荡进展综述、9 个来源 PDF、来源哈希清单、数字与引用页码核验脚本/结果 | [review/README.md](review/README.md) |
| `derivation/` | 规范 05 的解析推导、决策记录、定稿规范与极限校验脚本 | [derivation/README.md](derivation/README.md) |
| `numerical/` | 定稿规范 05 的 1–2 太阳–物质重求和、共用的 BMV/PREM 核心与结果/残差图 | [numerical/README.md](numerical/README.md) |
| `resummation/` | 保留精确 $c_{13}$ 因子的独立重求和变体、全网格/极限检查和结果 | [resummation/README.md](resummation/README.md) |
| `audit/` | 规范 05 的独立实现审计与网格加密复核结果 | [audit/README.md](audit/README.md) |
| `theory-innovation/` | 方向 A（密度剖面 Magnus–Dyson 振荡矩展开）的提案、推导、文章、代码、验证、独立对照、同机计时与审计 | [theory-innovation/README.md](theory-innovation/README.md) |
| `theory-innovation/paper/` | 原创理论文章主稿、附录表 A1–A6、25 条 BibTeX 与审阅记录 | [manuscript.md](theory-innovation/paper/manuscript.md) |

## 主要结果

### 1. 1–2 太阳–物质重求和（规范 05）

- **方法**：对 1–2 太阳–物质子块精确对角化，再对 $s_{13}$ 保留完整一阶线性耦合（含 $O(\alpha s_{13})$ 项与终态相位 $J_\pm$），不含 $O(s_{13}^2)$ 对角或二阶振幅修正。
- **验收**：$E_\nu\in[0.5,20]$ GeV、$L\in[100,4000]$ km 的 200×200 Table IV 全网格上，对独立 3×3 精确对角化最大绝对概率差为 `3.516621×10⁻⁴`（固定四 $\delta$）/ `3.669098×10⁻⁴`（连续 $\delta$），`0/40000` 格点超 `5×10⁻⁴`；400×400 加密最大 `3.517518×10⁻⁴` / `3.669853×10⁻⁴`。
- 独立保留 $c_{13}$ 变体（`resummation/`）给出 `3.074945×10⁻⁴` / `3.201854×10⁻⁴`，作为交叉检查；官方验收以规范 05 数字为准。
- 所有公式、输入、数值与审计见 [numerical/README.md](numerical/README.md)、[audit/README.md](audit/README.md)。

### 2. 截至 2026-12 的进展综述

- 文件：[review/neutrino-oscillation-status-2026-12.md](review/neutrino-oscillation-status-2026-12.md)。
- 9 个来源 PDF 在本仓库 `review/sources/`；核对结果：9/9 SHA-256 匹配，106/106 页码锚定数字断言通过，240 条引用、337 个页码引用、0 越界。
- 证据分级区分已确认结果、张力与未达发现的倾向、推测与待检验陈述；质量排序、$\theta_{23}$ 八分圆与 $\delta_{CP}$ 结论保持条件性表述。

### 3. 方向 A：密度剖面 Magnus–Dyson 振荡矩展开

- 文件：[theory-innovation/paper/manuscript.md](theory-innovation/paper/manuscript.md) 与 [appendix-tables.md](theory-innovation/paper/appendix-tables.md)。
- **方法**：以列平均密度处的完整三味常密度精确演化作为零阶解，对剖面差值 $\delta A(s)$ 构建 Magnus–Dyson 展开；一阶项由复傅里叶振荡矩 $F_{ij}$ 给出，二阶为嵌套交换子，高阶用 $\Omega_1$–$\Omega_4$ 微分递推；每个 $\Omega_k$ 保持反厄米，任意阶截断严格幺正。
- **冻结配置**：NuFIT-7.0 Table 2 `with ATM-IC23`，独立常数 `phase_coeff=1.267`、`matter_coeff=1.52e-4`、`Ye=0.5`；DUNE `1300 km, 0.5–5 GeV, 91 点`、T2HK `295 km, 0.1–1.5 GeV, 71 点`、JUNO `52.5 km, 0.002–0.008 GeV, 61 点`；PREM 6400 层。
- **验收**：`n=4` 对 PREM E2 的九通道全网格最大绝对概率差 `1.868×10⁻¹¹`（阈值 `10⁻⁶`；canonical 独立实现 `1.54×10⁻¹¹`）；$\delta A=0$ 对 E1 最大 `2.78×10⁻¹⁵`（阈值 `10⁻¹⁰`）；幺正性 `4.441×10⁻¹⁵`；$\lambda$ 缩放斜率 `1.9999 / 3.0545 / 4.0017 / 5.0502`；四分支 8 解残差 `6.103×10⁻¹⁴`，最大移动 `|Δq|=2.448×10⁻⁶`、`|Δδ|=2.975×10⁻³ rad`。
- **对照**：DMP 2016 零阶/W1 与 NuFast 2024 N0/N1/N2 的常密度精度和同机 C++/Fortran 计时见 [theory-innovation/independent-check/README.md](theory-innovation/independent-check/README.md)；新理论目前为 Python/NumPy 参考实现，不能将其毫秒级耗时与编译版纳秒计时直接比较为算法极限。
- **审计**：@prism 独立审计 [final_audit_report.md](theory-innovation/audit/final_audit_report.md) 与 [independent_audit_summary.md](theory-innovation/audit/independent_audit_summary.md) 全部 PASS；冻结配置 SHA-256 `cdce6629…5723`（镜像 `883ac36d…9850`）。

## 快速开始

环境：Python 3.10+、`uv`；数值计算依赖 `numpy`、`scipy`。综述核验另需系统 `pdftotext`、`pdfinfo`；独立对照原生计时另需 `g++`、`gfortran`。第三方 PDF 和计算结果已随仓库提供，克隆后无需联网即可重跑核心校验。

```bash
cd /path/to/neutrino-eightfold-degeneracy-extensions
uv run --isolated --no-project --with numpy --with scipy bash run_all.sh
```

`run_all.sh` 依次运行规范 05 极限/全网格验证、独立重求和变体、方向 A 主验证和综述论文核验（约数分钟，主要耗时在理论验证和独立重求和）。

### 分项运行

| 目的 | 命令 |
|---|---|
| 规范 05 极限校验 | `uv run --isolated --no-project --with numpy --with scipy python derivation/verify_resummed_limits.py` |
| 规范 05 200×200 全网格验证 | `uv run --isolated --no-project --with numpy --with scipy python numerical/validate_resummation.py` |
| 规范 05 独立 `c13` 变体全网格 | `uv run --isolated --no-project --with numpy --with scipy python resummation/run_all.py` |
| 规范 05 审计（200×200） | `uv run --isolated --no-project --with numpy --with scipy python audit/audit_solar_resummation.py` |
| 方向 A 主验证（DUNE/T2HK/JUNO，6400 层） | `uv run --isolated --no-project --with numpy --with scipy python theory-innovation/validation/verify_theory.py` |
| 方向 A canonical 数值实现 | `uv run --isolated --no-project --with numpy --with scipy python theory-innovation/numerical/run_all.py` |
| 方向 A 独立审计 | `uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/run_independent_audit.py --n-layers 6400 --output independent_audit_results_6400layers.json` |
| 四分支简并移动独立审计 | `uv run --isolated --no-project --with numpy --with scipy python theory-innovation/audit/audit_degeneracy_shift.py` |
| DMP/NuFast 独立对照与计时（需编译器） | `uv run --isolated --no-project --with numpy --with scipy python theory-innovation/independent-check/independent_check.py` |
| 综述数字与引用核对（离线，PDF 已入库） | `bash review/sources/run_verification.sh` |
| 规范 05 全网格加密审计（300/400 与局部 81×161） | `uv run --isolated --no-project --with numpy --with scipy python audit/audit_solar_resummation_dense.py` |

> 重跑会按当前机器环境/时间覆盖相应 `results/` 文件（尤其是计时与 `elapsed_seconds`）；数值与物理结果不变。若要保留仓库中审计快照，请在独立副本中运行。

## 数据与第三方资源

- **来源 PDF**：`review/sources/` 中 9 个 arXiv PDF 按 `review/sources/manifest.json` 的版本和 SHA-256 固定（检索日期 2026-12-19）；`fetch_sources.sh` 可按相同哈希重新下载。
- **PREM 数据**：`numerical/data/prem_obspy_92fd028.nd`，取自 ObsPy 仓库提交 `92fd0283a2a4af909d072afc774d45663187ed0c` 的 `obspy/taup/data/prem.nd`，SHA-256 `efd8960973133957f14fad0f98e993e0e9236b045d20dda6be61e4bb73917f45`；来源说明见 `numerical/data/PROVENANCE.md`。
- **NuFast 参照代码**：`theory-innovation/independent-check/external/NuFast_2024/` 保留上游 C++/Fortran/Python 源文件、LICENSE、Readme 与 `PROVENANCE.json`（上游提交 `a2d1d28db2be627cbabbf7647548bb04e74e2726`）。
- **外部文献入口**：BMV 2002（arXiv:hep-ph/0112119）、DMP 2016（arXiv:1604.08167）、NuFast 2024（arXiv:2405.02400）、NuFIT 7.0（arXiv:2612.27390）等；完整参考文献见 [review 正文](review/neutrino-oscillation-status-2026-12.md) 与 [theory references.bib](theory-innovation/paper/references.bib)。

## 限制与未覆盖内容

1. **实验级分析未覆盖**：没有事件能谱、事件率、探测器响应、系统误差、$\chi^2$ 拟合或事件产生级模拟；原论文没有提供这些实验输入，检索也未找到与 2002 年超级束配置直接对应的公开数据集。
2. **近似截断**：规范 05 仅不含 $O(s_{13}^2)$ 修正；方向 A Magnus 展开在冻结配置下 `n=4` 精度达 `10⁻¹¹`，其他基线/能区/剖面须重新验收；四分支移动检验使用合成 20 层剖面和另列历史常数，不等于实验拟合。
3. **实现范围**：方向 A 目前为 Python/NumPy 参考实现；无 C++/Fortran 版本。DMP 对照最高只到一阶 W1；未实现二阶 W2 或严格 Eq. (4.2.1) 系数表。
4. **综述口径**：2026-12-19 来源快照，所有结论为文献核对与条件性综合，非独立统计分析。
5. **原始复现边界**：`audit/` 与 `resummation/` 中涉及历史常数的部分用于规范 05 交叉验证；不替代主仓库的原论文复现程序。

## 引用与致谢

- 原论文：V. Barger, D. Marfatia, K. Whisnant, Phys. Rev. D 65, 073023 (2002), arXiv:hep-ph/0112119。
- 新理论冻结输入：NuFIT 7.0, arXiv:2612.27390v1, Table 2 (PDF p.7, printed p.5), `with ATM-IC23`。
- 对照方法：P. B. Denton, H. Minakata, S. J. Parke, JHEP 06 (2016) 051, arXiv:1604.08167；P. B. Denton, S. J. Parke, Phys. Rev. D 110, 073005 (2024), arXiv:2405.02400。
- 项目分工与历史审计记录见 [PROJECT_SUMMARY_2026-12-25.md](PROJECT_SUMMARY_2026-12-25.md) 及各子目录 README。
