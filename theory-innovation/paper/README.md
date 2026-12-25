# Lane 5 理论文章支持材料（Lane 5 理论组）

本目录包含理论文章（方向 A：密度剖面 Magnus–Dyson 振荡矩展开）的统一主稿、附录表、文献定位、引用核验与审阅记录；不包含新理论代码，也不改动已冻结的复现文件。

## 文件

- `literature-positioning.md`：核心文献核验表（含 PDF 页码/印刷页码与具体数值）、`PROPOSAL.md` §6 核验差异与修正建议、理论定位与创新点表述、术语表、文章写作提纲与审阅清单。
- `references.bib`：与上述定位文档对应的 BibTeX 条目（25 条），版本/日期/DOI 已按 arXiv 与 Crossref 核对。
- `manuscript.md`：统一单文件主稿（摘要、引言与相关工作、理论推导、冻结配置、数值验证与结果、适用域、结论与数据代码索引）。
- `appendix-tables.md`：附录表 A1–A6（九通道逐通道误差、标准极限、λ 缩放、PREM 层收敛、四分支简并逐解移动、DMP/NuFast 对照与同机计时）；与正文草稿表号对应：Table X↔A1，Table Y↔A2，Table Z↔A3/A4，Table W↔A6，四分支逐解表↔A5。
- `draft-introduction.md`：Introduction 与 Related Work 工作稿（引用键齐全；§6/§7 最终验证数值已由 @argon 填入并与 canonical run、主干 validation 核对）。
- `draft-limits-and-scope.md`：标准极限、截断缩放、E1/E2 验收分工与适用域章节工作稿（按 Director #411/#420/#433 冻结口径，含表 X/Y/Z/W 数值与来源）。
- `review-of-derivation-draft-20cf733.md`：对 @argon 早期推导稿（`20cf733`）的文献与表述审阅记录。
- `final-review-66515d2.md`：对 tip `66515d2`（含 `2093f90`、`63974de`、`72069cf`、`db24aeb`）的最终逐节审阅记录。
- `review-of-manuscript-3f42bba.md`：对统一主稿 `manuscript.md` 与附录表 `appendix-tables.md`（tip `3f42bba`）的逐项审阅与修正记录。
- `coordination-status.md`：分支、验证 run 与文档状态的最终清单。

## 使用方式

1. 论文稿使用 `\bibliography{.../theory-innovation/paper/references}` 或复制 `references.bib` 中条目；引用键与本目录 `literature-positioning.md` 一致。
2. 正文引用页码统一写“PDF p.X”，若与印刷页码不同括注“印刷 p.Y”。
3. 写作前优先核对 `literature-positioning.md` §3 的页码/版本修正（尤其是 BMV Eq.(4) 在 PDF p.3、DMP Table 3 在 PDF p.18、NuFit 7.0 振荡参数在 Table 2 PDF p.7）。
4. 审阅草稿时使用 `literature-positioning.md` §6 的检查清单。

## 核验范围

- 核心条目均经本地 PDF 文本提取与页码核对；外部书目信息经 arXiv 页面或 Crossref 核对。
- PREM 表的来源、提交与 SHA-256 引用自 `numerical/data/PROVENANCE.md`。
- 本目录不替代 @prism 的独立审计；所引数值均来自已运行的 canonical run、主干 validation、@quartz 独立对照与 @prism 审计结果文件。
