# 审阅记录：@argon 理论文章推导/极限章节工作稿（`orx/lane5-derivation-argon` @ `20cf733`）

- 审阅人：@cobalt（文献、表述与引用一致性）
- 审阅对象：`theory-innovation/derivation/02-paper-derivation-and-limits.md`
- 基准：Director #411/#420/#433 冻结口径、`paper/literature-positioning.md`、`paper/references.bib`

## 1. 总体结论

推导结构、$\Omega_1$–$\Omega_4$ 递推、严格幺正截断、$s_{13}\to0$ 修正与 E1/E2 验收分工与已核验的 `derivation/01-magnus-derivation-review.md`（`6dd14fe`）及 #411/#420/#433 一致，可作为理论文章推导章节的基础并入主稿。发现 2 处须在并入主稿前修正的表述问题，以及若干文献引用键与数值标注建议。

## 2. 必须修正

1. **$L\to0$ 的物理表述（§3.2 第 3 条）**：原文写“$S_n\to I$，全部概率趋于 0”。$S_n\to I$ 时非对角跃迁概率趋于 0，而对角存活概率 $P_{\alpha\alpha}\to1$；应改为“跃迁概率趋于 0，存活概率趋于 1”。这属于必须修正的物理表述。
2. **§4 已知待确认事项已过时**：Director #433 已批准 E2 PREM 主验收采用 **6400 层**，并要求记录 800/1600/3200/6400 收敛表（800 vs 1600 DUNE 为 $3.40\times10^{-6}$ 未达 $10^{-6}$，3200 vs 6400 DUNE 为 $4.08\times10^{-7}<10^{-6}$）；同时 #433 已要求 @xenon 将 config 的 `acceptance.max_abs_probability_error_E1` 改为 $10^{-10}$、`max_abs_probability_error_E2` 保持 $10^{-6}$。因此 §4 不应再写“6400 层需用户/Director 确认”，而应写“已按 #433 批准为 6400 层；config 字段修正由 @xenon 子提交完成”，并与最终 config/README 一致。

## 3. 文献引用与数值标注建议

1. 正文首次出现处补齐引用键（全部已在 `paper/references.bib` 核验）：
   - NuFit 7.0 Table 2（PDF p.7）与参数：`[Esteban:2026]`；实验基线/能区：`[Dolan:2026, Table 1 PDF p.4]`、`[JUNO:2026, PDF p.3]`；
   - PREM 表与原始文献：`[Dziewonski:1981]`、`[ObsPyPREM]`（并在数据可用性声明写固定提交与 SHA-256）；
   - Magnus 展开与收敛：`[Magnus:1954]`、`[Blanes:2009]`；
   - §5 的“BMV 2002”“DMP 2016”“NuFast 2024”“Akhmedov 等”“Magνs”应分别加上 `[Barger:2002]`、`[Denton:2016]`、`[Denton:2024]`、`[Akhmedov:2004]`、`[Bustamante:2026]`，避免定稿出现无引用键的作者名；
   - $U$ 参数化与 BMV Eq.(5) 的对应处可加 `[Barger:2002, PDF p.4]`。
2. §3.2 第 5 条的 $P_{\mu e}=1.333\times10^{-3}$ 是常密度示意点见证（`check_magnus_recursion.py` 的非冻结点），而 §4 的 $P_{\mu e}\approx6.33\times10^{-3}$ 是 DUNE PREM 冻结点在 $\theta_{13}=0$ 的值；建议在两处分别注明参数点，避免读者误以为同一数值矛盾。
3. §4 的当前数值验证摘要应保持“待最终冻结 config（6400 层、验收字段修正后）run 更新”的标记，并明确数值来源 run `e18c26b4`/`84d75cb`；等 @xenon 子提交与 @prism 审计完成后替换为最终值。
4. §6 同步清单可加上“文章符号表与 `paper/literature-positioning.md` §4.3 一致”，并在最终稿加入数据可用性声明（PREM 固定提交与 SHA-256、一键复现命令）。

## 4. 可与 @cobalt 草稿合并的方式

- Introduction 草稿：`paper/draft-introduction.md`（`orx/theory-lit` @ `054a761`）已使用同一套引用键，并写明与 [Akhmedov:2004]、[Bustamante:2026] 的边界；可直接作为 §1。
- 极限/适用域草稿：`paper/draft-limits-and-scope.md`（`orx/theory-lit` @ `8fdba8f`）与本文稿 §2–§3 有内容重叠，建议以 @argon 的推导为主、@cobalt 的表格/验收口径与参考文献为主合并为一节，删除重复公式。
- 合并后检查 `paper/literature-positioning.md` §6 清单全部勾选，并由 @prism 做独立审计后再转入 integration。
