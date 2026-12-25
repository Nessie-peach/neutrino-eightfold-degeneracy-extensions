# Lane 5 独立精度与速度对照：DMP 2016 / NuFast 2024

本目录是 @quartz 负责的 Lane 5 独立对照实现（Directors #395/#433），所有文件均为新增，未改动冻结复现 lane、集成已有文件或 `main`。它提供：

1. 独立的 3×3 常密度精确参照 E1 实现（与 `theory-innovation/numerical/config.json` 同一组独立常数与 NuFit-7.0 Table 2 `with ATM-IC23` 参数）；
2. 按 DMP 2016 论文独立实现的 DMP 零阶与一阶（W1）公式，阶数显式标注；
3. 公开 NuFast 2024 代码（2024-09-23 commit `a2d1d28…`）的 Python 精度对照与 C++/Fortran 同机原生计时；
4. DUNE/T2HK/JUNO 全部九通道、NO/IO、ν/ν̄ 的绝对与相对误差表、原生 C++/Fortran 中位数/分位数计时，以及 canonical 新理论 Magnus n=4 的 Python 参考实现计时。

## 一键运行

在仓库根目录执行（默认读取 `theory-innovation/numerical/config.json`，编译原生驱动并写入 `results/`）：

```bash
uv run --isolated --no-project --with numpy --with scipy python theory-innovation/independent-check/independent_check.py
```

约 6–11 s（随机器负载变化）；需要 `uv`、Python 3、`g++`、`gfortran`。可选参数：`--config PATH`、`--skip-native`、`--skip-python-timing`、`--skip-new-theory-timing`、`--new-theory-repeat N`、`--rebuild`、`--timing-repeat`、`--timing-blocks`。脚本在 `build/` 中编译驱动（`.gitignore` 忽略构建产物），不会修改其它文件。本文件计时摘要与 tracked run `<run id="0b74cfec-d762-4d95-b662-c7bd3ace7ca3" />` 输出同步（`results/` 文件与该 run 输出一致）；重跑计时会因系统负载略有波动。

## 冻结输入

- 配置来源：`theory-innovation/numerical/config.json`，本次运行 SHA-256 `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`（读取时记录并写入结果 JSON）。
- 参数：NuFit-7.0 arXiv:2612.27390v1 **Table 2**（PDF 第 7 页，印刷第 5 页；Table 1 为数据集标签）`with ATM-IC23` 变体；NO/IO 两套最佳拟合值及 IO `Δm²31 = Δm²32 + Δm²21 = −2.45162×10⁻³ eV²` 转换直接取自配置。
- 独立新理论常数：`phase_coeff = 1.267`，`matter_coeff = 1.52e-4 eV²/(η·E/GeV)`，`Ye = 0.5`；`matter_coeff` 虽与历史复现数值相同，但是按 Director #420/#395 独立声明并冻结的配置值（不继承历史复现常数或参数设置）。
- 实验网格与长度：DUNE `1300 km, 0.5–5 GeV`（91 点线性）、T2HK `295 km, 0.1–1.5 GeV`（71 点）、JUNO `52.5 km, 2–8 MeV`（61 点）。
- 均匀密度：本对照在常密度模式使用各实验 PREM 弦平均 `eta_bar`（用冻结配置的 PREM 表、弦几何、`Ye=0.5`、6400 层/4 点 Gauss 计算）：DUNE `1.53476031`（`rho=3.06952062 g/cm³`），T2HK `1.30000000`（`rho=2.60000000`），JUNO `1.30000000`（`rho=2.60000000`）。这与 `numerical` lane 的 E1 常密度参照和 δA=0 模式一致；PREM 剖面 E2 的物理差为 `~4.14×10⁻³`（DUNE），不计入常密度算法误差。

## 独立实现与约定

- **精确 E1**（`dmp_reference.py::exact_propagator`）：PDG Eq.(5) 混合矩阵；`S = exp[-i·2·phase_coeff·(L/E)·H]`，`H = U diag(0, Δm²21, Δm²31) U† + diag(±A,0,0)`；`P[α,β]=|S[β,α]|²` 表示初始 α → 末态 β；反中微子使用 `U*` 与 `-A`。
- **DMP 零阶**（`order=0`）：`Δm²ee = Δm²31 − s₁₂² Δm²21`、`ε = Δm²21/Δm²ee`、`λ_a,b,c`、`λ±`、`λ0`、`φ`、`ψ`、`λ1,2,3` 按 DMP 2016 Eqs.(2.2.3)–(2.5.2)，混合矩阵 `U^m = U23(θ23,δ) U13(φ) U12(ψ)`，用 Eq.(4.1.1) 的零阶概率表达（等价于 `|S|²` 全矩阵）。反中微子按 `A→−A, δ→−δ`。
- **DMP 一阶（W1）**（`order=1`）：按 Eqs.(3.2.5),(3.2.7) 取 `V = U^m (1+W1)` 并在 `S=V exp(-i...) V†` 中保留完整 W1 旋转。**阶数标注：这是 first-order eigenvector W1 实现，且因未按 Eq.(4.2.1) 截断而在 O(W1²) 上有非幺正性**；实测最大行和误差 DUNE `5.42e-6`、T2HK `1.50e-7`、JUNO `3.2e-12`（写入 JSON）。本目录未实现 DMP 二阶 W2/严格 F-G-K 一阶系数表，故不声称 DMP 二阶精度。
- **NuFast 公开代码**：
  - Python 精度对照使用随仓附带的 `external/NuFast_2024/py/NuFast.py`（上游 commit `a2d1d28db2be627cbabbf7647548bb04e74e2726`，2024-09-23；SHA-256 记录见 `external/NuFast_2024/PROVENANCE.json`）。为隔离算法误差，运行时把模块全局常量覆盖为冻结配置值 `eVsqkm_to_GeV_over4 = 1.267`、`YerhoE2a = 1.52e-4`；JSON 同时记录上游原值。
  - 原生 C++/Fortran 代码已按同一 commit 拉取并放入 `external/NuFast_2024/`（`PROVENANCE.json` 记录上游 URL、commit 与每个文件 SHA-256）。为链接计时驱动，只在 `*_lib` 副本中移除了独立示例 `main/program` 段；上游原文件保留在 `external/NuFast_2024/c++/NuFast.cpp` 与 `f/NuFast.f90`。C++/Fortran 原生常数保持上游值（不影响调用耗时）。
- **原生编译与计时**：`build_native.sh` 用 `g++ -O3 -std=c++11 -march=native` 编译 `native/dmp_native.cpp` 与 NuFast C++ 驱动（本机 `g++` 是 Apple clang 21.0.0 的 driver，实际编译器为 Apple clang，不是 GNU g++）；用 `gfortran -O3 -fdefault-real-8 -march=native` 编译 NuFast Fortran（GNU Fortran 16.2.0，double precision；完整版本记录在 `build/compiler_info.txt` 与结果 JSON）。C++ 用 `std::chrono::steady_clock`、Fortran 用 `cpu_time`，每块 200000 次调用、9 块取中位数与 p10/p90。原生驱动输出的概率矩阵在脚本内与对应 Python 实现交叉核对，最大差 `2.7×10⁻¹⁴`（通过断言）。DMP C++ 是直接按公式的参考实现，未做 SIMD/寄存器/供应商库优化。

## 本次运行结果摘要（写入 `results/`；已与 tracked run `0b74cfec` 输出同步）

### 精度（对 E1 均匀密度精确解，全部 NO/IO × ν/ν̄ × 能量 × 九通道）

| 实验 | 方法 | 最大绝对差 | 最大相对误差 (floor 1e-12) | P≥1e-4 最大相对误差 | 最坏点 |
|---|---|---:|---:|---:|---|
| DUNE | DMP 零阶 | `2.384e-4` | `1.602e-1` | `4.720e-2` | NO ν 5 GeV μ→μ |
| DUNE | DMP 一阶 W1 | `7.073e-6` | `3.055e-4` | `9.599e-5` | NO ν 5 GeV μ→μ |
| DUNE | NuFast N0 | `4.002e-6` | `4.521e-4` | `4.521e-4` | IO ν̄ 5 GeV e→e |
| DUNE | NuFast N1 | `3.122e-11` | `1.173e-9` | `1.173e-9` | IO ν̄ 5 GeV e→e |
| DUNE | NuFast N2 | `4.330e-15` | `5.665e-12` | `5.665e-12` | NO ν̄ 0.6 GeV μ→μ |
| T2HK | DMP 零阶 | `2.551e-5` | `7.306e-3` | `7.306e-3` | NO ν 0.82 GeV μ→μ |
| T2HK | DMP 一阶 W1 | `1.873e-7` | `1.876e-6` | `1.876e-6` | NO ν 1.5 GeV μ→μ |
| T2HK | NuFast N0 | `9.303e-8` | `1.095e-4` | `1.605e-5` | IO ν̄ 1.5 GeV e→e |
| T2HK | NuFast N1 | `1.554e-14` | `2.731e-12` | `1.150e-12` | IO ν̄ 1.5 GeV e→e |
| T2HK | NuFast N2 | `3.553e-15` | `3.999e-12` | `8.707e-13` | NO ν̄ 0.26 GeV μ→μ |
| JUNO | DMP 零阶 | `5.825e-7` | `7.331e-5` | `7.331e-5` | NO ν̄ 4.9 MeV τ→τ |
| JUNO | DMP 一阶 W1 | `6.452e-11` | `4.524e-9` | `4.524e-9` | IO ν̄ 7.9 MeV μ→τ |
| JUNO | NuFast N0 | `7.099e-11` | `4.655e-9` | `4.655e-9` | IO ν̄ 7.8 MeV e→τ |
| JUNO | NuFast N1 | `5.557e-14` | `1.307e-12` | `1.307e-12` | NO ν 2 MeV μ→τ |
| JUNO | NuFast N2 | `4.030e-14` | `1.174e-12` | `1.174e-12` | NO ν 2.6 MeV μ→τ |

只有 `NuFast N1/N2` 全部实验达到 |ΔP|≤10⁻⁶；DMP 一阶 W1 在 DUNE 为 `7.07×10⁻⁶`（μ→e 通道更小，但全通道超过 10⁻⁶；且非幺正项 `5.42×10⁻⁶` 与误差同量级），NuFast N0 为 `4.00×10⁻⁶`。完整九通道逐通道数值见 `results/accuracy_channels.csv` 与 `results/comparison_report.json`。

### 原生 C++/Fortran 计时（DUNE 计时点 L=1300 km, E=2.5 GeV, NO ν；三实验完整表见 `results/comparison_report.md`）

| 方法 | 语言/阶数 | 中位数 (ns) | p10–p90 (ns) |
|---|---|---:|---|
| DMP（`dmp_order_0`） | C++ 零阶 | 132.79 | 128.95–153.69 |
| DMP（`dmp_order_1`） | C++ 一阶 W1 | 141.70 | 140.26–145.07 |
| NuFast（`nufast_cpp_N0`） | C++ N0 | 29.70 | 24.97–40.12 |
| NuFast（`nufast_fortran_N0`） | Fortran N0 | 34.64 | 29.44–54.05 |
| NuFast（`nufast_cpp_N1`） | C++ N1 | 23.46 | 23.25–23.79 |
| NuFast（`nufast_fortran_N1`） | Fortran N1 | 29.38 | 29.09–29.76 |
| NuFast（`nufast_cpp_N2`） | C++ N2 | 25.78 | 25.59–26.11 |
| NuFast（`nufast_fortran_N2`） | Fortran N2 | 32.00 | 31.76–32.18 |

本次 tracked run 中 NuFast C++/Fortran 三实验范围约 22–35 ns/次（DUNE N0 首块受负载影响 p10–p90 较宽：C++ `24.97–40.12`、Fortran `29.44–54.05` ns；其余点约 22–34 ns，Fortran 略慢约 15–20%）；未深度优化的 DMP C++ 参考实现三实验约 127–146 ns/次。数值随系统负载有数个百分点波动，应以同一 run 的 JSON 原始中位数/p10/p90 为准；跨语言比较已标注编译器差异（C++ 为 Apple clang 21.0.0，Fortran 为 GNU Fortran 16.2.0；同机、同 `-O3 -march=native` 优化级别，但不是同一编译器），不能把语言/编译器差异当作算法加速。纯 Python 单点调用速度（参考，含解释器开销）见 `results/comparison_report.md`：本次 run DUNE 点 NuFast N0 `~5.2 µs`、DMP 零阶 `~7.0 µs`、DMP W1 `~9.9 µs`、numpy 精确 E1 `~11.0 µs`。

### canonical 新理论 Magnus n=4 Python 参考实现计时（同语言参考）

canonical `theory-innovation/numerical/magnus_core.py` 只有 Python/NumPy 实现，冻结树中无 C++/Fortran 版本；因此原生 C++/Fortran 计时仅比较 DMP 与 NuFast。按冻结配置 `speed_comparison.methods` 列出 canonical `new_theory_Magnus_n4` 的 Python 单点耗时（含 6400 层 PREM 上 Ω1–Ω4 的 RK4 积分；profile 构建单列，结果见 `results/comparison_report.md`）：

| 实验 | E (GeV) | 单能量传播中位数 (ms) | profile 构建中位数 (ms) | 合计中位数 (ms) | 幺正误差 |
|---|---:|---:|---:|---:|---:|
| DUNE | 2.5 | 322.851 | 1.389 | 324.240 | `1.319e-15` |
| T2HK | 0.6 | 325.448 | 1.354 | 326.802 | `1.554e-15` |
| JUNO | 0.003 | 322.015 | 1.638 | 323.654 | `1.332e-15` |

该耗时是 canonical Python 逐层循环实现的结果（每点 3 次中位数，profile 5 次中位数；anti-Hermitian 误差 0），不能直接与编译版 DMP/NuFast 的 ns 级耗时当作算法固有速度差；同一 Python 运行时下，本次 run DUNE 点 DMP 零阶约 `7.0 µs`、NuFast N0 约 `5.2 µs`，仍远快于 6400 层 Python 积分。此表补齐配置要求的 `new_theory_Magnus_n4` 计时项，不代表新理论存在原生编译实现。

## 文件

- `dmp_reference.py`：独立精确 E1、DMP 零阶/一阶（W1）与概率矩阵约定。
- `independent_check.py`：一键精度/速度对照主程序；读取冻结 config、验证原生输出、调用 canonical `magnus_core.py` 计时并写出 JSON/MD/CSV。
- `native/dmp_native.cpp`、`native/nufast_cpp_driver.cpp`、`native/nufast_fortran_driver.f90`：原生 C++/Fortran 驱动。
- `build_native.sh`：固定编译选项与编译器版本记录。
- `external/NuFast_2024/`：公开 NuFast 源文件、许可、Readme、`PROVENANCE.json` 与移除示例程序后的 `*_lib` 副本。
- `results/comparison_report.json`、`results/comparison_report.md`、`results/accuracy_channels.csv`：本次运行的完整结果与逐通道表。

## 适用域与未解决项

- 本对照的常密度九通道精度对照只覆盖 DMP/NuFast 算法（δA=0）；canonical 新理论 Magnus n=4 的 Python 计时也在此列出，但新理论对 E2 的精度与 λ 缩放由 `../numerical/` 与 `../audit/`（Lane 6）负责。E1 仅用于 δA=0 常密度模式（验收阈值 ≤10⁻¹⁰）；PREM 剖面模式 n=4 对 E2 的主验收（阈值 ≤10⁻⁶，6400 层，800/1600/3200/6400 层收敛表）与 λ 缩放由 `../numerical/` 与 `../audit/` 负责；DUNE E1–E2 差 `~4.14×10⁻³` 为真实剖面物理效应，单列报告，不作为截断失败或提高阶数依据，也不混入本目录的常密度算法误差表。
- 配置当前冻结为 NuFit-7.0 Table 2 `with ATM-IC23`；本目录默认读取 `theory-innovation/numerical/config.json`（结果 JSON 记录路径、SHA-256 与完整 config snapshot）。若主干合并后统一到另一路径，使用 `--config PATH` 指向同一冻结 JSON 重跑并记录新 SHA-256。
- 未实现 DMP 二阶 W2 与严格 Eq.(4.2.1) 一阶系数表；因此本目录 DMP 最高只声明为一阶 W1 旋转变体，不能用其时间/精度冒充 DMP 二阶。预计算法速度时 NuFast 是作者优化过的代码，而 DMP 为本目录的直接参考实现，计时差异不应单独解读为方法固有的算法极限。
