# Lane 5 独立精度与速度对照（DMP 2016 / NuFast 2024）

- 配置：`literature/2026-10-14/neutrino-degeneracy/theory-innovation/numerical/config.json`（SHA-256 `cdce6629b0312c6d2eced81893897d8e4888972ff35b090d2b04dc00657c2723`）；冻结常数 `phase_coeff=1.267`, `matter_coeff=0.000152`。
- 精度定义：在冻结的 DUNE/T2HK/JUNO 网格上，对各实验的 PREM 弦平均均匀密度 `eta_bar` 计算 E1 等价 3×3 精确对角化；逐点比较全部 NO/IO、ν/ν̄ 与九个通道的初始→末态概率（`P[alpha,beta]` 表示初始 α → 末态 β）。
- 方法阶数标注：`DMP_zeroth` = DMP 2016 zeroth order (Eqs. 2.4.5, 2.5.2, 4.1.1)；`DMP_first_W1` = DMP 2016 first-order eigenvector W1 (Eqs. 3.2.5, 3.2.7; full V=U(1+W1) rotation, non-unitary at O(W1^2))；`NuFast_N0` = Public NuFast 2024 reference code, N_Newton=0 (config-constant override)；`NuFast_N1` = Public NuFast 2024 reference code, N_Newton=1 (config-constant override)；`NuFast_N2` = Public NuFast 2024 reference code, N_Newton=2 (config-constant override)。
- 冻结配置未给 NuFast 常数；为隔离算法误差，Python NuFast 模块的常量全局变量设为冻结配置值；C++/Fortran 原生计时使用上游固定常数（不影响调用速度）。

## 精度结果（对 E1 均匀密度精确解）

| 实验 | 方法 | 全通道最大绝对差 | 最大相对误差 (floor 1e-12) | P≥1e-4 最大相对误差 | 最坏点（排序, mode, E, 通道） |
|---|---|---|---|---|---|
| DUNE | DMP_zeroth | `2.384e-04` | `1.602e-01` | `4.720e-02` | NO nu 5 GeV mumu (P_ex=0.480125, P_ap=0.479887) |
| DUNE | DMP_first_W1 | `7.073e-06` | `3.055e-04` | `9.599e-05` | NO nu 5 GeV mumu (P_ex=0.480125, P_ap=0.480132) |
| DUNE | NuFast_N0 | `4.002e-06` | `4.521e-04` | `4.521e-04` | IO nubar 5 GeV ee (P_ex=0.945271, P_ap=0.945275) |
| DUNE | NuFast_N1 | `3.122e-11` | `1.173e-09` | `1.173e-09` | IO nubar 5 GeV ee (P_ex=0.945271, P_ap=0.945271) |
| DUNE | NuFast_N2 | `4.330e-15` | `5.665e-12` | `5.665e-12` | NO nubar 0.6 GeV mumu (P_ex=0.80571, P_ap=0.80571) |
| T2HK | DMP_zeroth | `2.551e-05` | `7.306e-03` | `7.306e-03` | NO nu 0.82 GeV mumu (P_ex=0.194094, P_ap=0.194069) |
| T2HK | DMP_first_W1 | `1.873e-07` | `1.876e-06` | `1.876e-06` | NO nu 1.5 GeV mumu (P_ex=0.671639, P_ap=0.671639) |
| T2HK | NuFast_N0 | `9.303e-08` | `1.095e-04` | `1.605e-05` | IO nubar 1.5 GeV ee (P_ex=0.969548, P_ap=0.969548) |
| T2HK | NuFast_N1 | `1.554e-14` | `2.731e-12` | `1.150e-12` | IO nubar 1.5 GeV ee (P_ex=0.969548, P_ap=0.969548) |
| T2HK | NuFast_N2 | `3.553e-15` | `3.999e-12` | `8.707e-13` | NO nubar 0.26 GeV mumu (P_ex=0.856434, P_ap=0.856434) |
| JUNO | DMP_zeroth | `5.825e-07` | `7.331e-05` | `7.331e-05` | NO nubar 0.0049 GeV tautau (P_ex=0.198442, P_ap=0.198442) |
| JUNO | DMP_first_W1 | `6.452e-11` | `4.524e-09` | `4.524e-09` | IO nubar 0.0079 GeV mutau (P_ex=0.592747, P_ap=0.592747) |
| JUNO | NuFast_N0 | `7.099e-11` | `4.655e-09` | `4.655e-09` | IO nubar 0.0078 GeV etau (P_ex=0.0934418, P_ap=0.0934418) |
| JUNO | NuFast_N1 | `5.557e-14` | `1.307e-12` | `1.307e-12` | NO nu 0.002 GeV mutau (P_ex=0.397909, P_ap=0.397909) |
| JUNO | NuFast_N2 | `4.030e-14` | `1.174e-12` | `1.174e-12` | NO nu 0.0026 GeV mutau (P_ex=0.270014, P_ap=0.270014) |

### 各实验 PREM 弦平均均匀密度

| 实验 | L (km) | 能量点数 | E 范围 (GeV) | eta_bar | rho_uniform (Ye=0.5) |
|---|---|---|---|---|---|
| DUNE | 1300.0 | 91 | 0.5–5.0 | 1.534760 | 3.069521 |
| T2HK | 295.0 | 71 | 0.1–1.5 | 1.300000 | 2.600000 |
| JUNO | 52.5 | 61 | 0.002–0.008 | 1.300000 | 2.600000 |

## 原生 C++/Fortran 速度对照

- 协议：`uniform density at PREM chord-average eta_bar, NO neutrino, signed E>0; timing energy within frozen experiment range`；每块 `200000` 次调用，`9` 块取中位数与 p10/p90。
- 编译器/选项：CXXFLAGS=-O3 -std=c++11 -march=native; FFLAGS=-O3 -fdefault-real-8 -march=native; Apple clang version 21.0.0 (clang-2100.3.34.2); GNU Fortran (Homebrew GCC 16.2.0) 16.2.0；flags `CXXFLAGS=-O3 -std=c++11 -march=native` / `FFLAGS=-O3 -fdefault-real-8 -march=native`。

| 实验 | 方法 | 语言 | 中位数 (ns) | 均值 (ns) | p10 (ns) | p90 (ns) |
|---|---|---|---|---|---|---|
| DUNE | dmp_order_0 | C++ | 132.79 | 139.45 | 128.95 | 153.69 |
| DUNE | dmp_order_1 | C++ | 141.70 | 142.49 | 140.26 | 145.07 |
| DUNE | nufast_cpp_N0 | C++ | 29.70 | 31.41 | 24.97 | 40.12 |
| DUNE | nufast_fortran_N0 | Fortran | 34.64 | 39.69 | 29.44 | 54.05 |
| DUNE | nufast_cpp_N1 | C++ | 23.46 | 23.48 | 23.25 | 23.79 |
| DUNE | nufast_fortran_N1 | Fortran | 29.38 | 29.40 | 29.09 | 29.76 |
| DUNE | nufast_cpp_N2 | C++ | 25.78 | 25.84 | 25.59 | 26.11 |
| DUNE | nufast_fortran_N2 | Fortran | 32.00 | 31.98 | 31.76 | 32.18 |
| T2HK | dmp_order_0 | C++ | 127.45 | 127.36 | 126.57 | 128.16 |
| T2HK | dmp_order_1 | C++ | 142.10 | 142.38 | 140.70 | 143.65 |
| T2HK | nufast_cpp_N0 | C++ | 22.40 | 22.39 | 22.22 | 22.57 |
| T2HK | nufast_fortran_N0 | Fortran | 27.62 | 27.69 | 27.40 | 27.99 |
| T2HK | nufast_cpp_N1 | C++ | 23.62 | 23.70 | 23.50 | 23.94 |
| T2HK | nufast_fortran_N1 | Fortran | 29.58 | 29.65 | 29.39 | 29.92 |
| T2HK | nufast_cpp_N2 | C++ | 26.13 | 26.17 | 25.80 | 26.53 |
| T2HK | nufast_fortran_N2 | Fortran | 32.19 | 32.11 | 31.88 | 32.41 |
| JUNO | dmp_order_0 | C++ | 131.00 | 133.13 | 128.84 | 136.89 |
| JUNO | dmp_order_1 | C++ | 145.77 | 148.01 | 143.90 | 155.12 |
| JUNO | nufast_cpp_N0 | C++ | 22.74 | 22.86 | 22.65 | 23.13 |
| JUNO | nufast_fortran_N0 | Fortran | 28.84 | 28.80 | 28.56 | 28.99 |
| JUNO | nufast_cpp_N1 | C++ | 24.74 | 24.77 | 24.58 | 24.98 |
| JUNO | nufast_fortran_N1 | Fortran | 31.05 | 31.26 | 30.81 | 32.16 |
| JUNO | nufast_cpp_N2 | C++ | 27.75 | 28.17 | 27.52 | 29.32 |
| JUNO | nufast_fortran_N2 | Fortran | 33.92 | 35.87 | 33.52 | 40.60 |

## 纯 Python 单点调用速度（参考，含解释器开销）

| 实验 | 方法 | 中位数 (ns) |
|---|---|---|
| DUNE | Exact_numpy_eigh | 10958 |
| DUNE | DMP_zeroth_python | 6958 |
| DUNE | DMP_first_W1_python | 9917 |
| DUNE | NuFast_N0_python | 5209 |
| DUNE | NuFast_N1_python | 5375 |
| DUNE | NuFast_N2_python | 11500 |
| T2HK | Exact_numpy_eigh | 11334 |
| T2HK | DMP_zeroth_python | 6917 |
| T2HK | DMP_first_W1_python | 9875 |
| T2HK | NuFast_N0_python | 5125 |
| T2HK | NuFast_N1_python | 5375 |
| T2HK | NuFast_N2_python | 5584 |
| JUNO | Exact_numpy_eigh | 11334 |
| JUNO | DMP_zeroth_python | 7041 |
| JUNO | DMP_first_W1_python | 10042 |
| JUNO | NuFast_N0_python | 5125 |
| JUNO | NuFast_N1_python | 5333 |
| JUNO | NuFast_N2_python | 5584 |

## 新理论 canonical Magnus n=4 Python 参考实现计时

- 说明：`new_theory_Magnus_n4: layer-aligned RK4 Magnus Omega1-Omega4 over PREM layers plus propagator_from_magnus`；Canonical new-theory code is Python/NumPy only; no compiled C++/Fortran implementation exists in the frozen tree. Compare same-language Python timings separately and do not present this as a compiled algorithm-limit timing.
- 协议：`profile_layers PREM layer profile precomputed outside per-energy call; profile build timing reported separately`；每点 `3` 次调用取中位数，profile 构建 `5` 次取中位数。

| 实验 | E (GeV) | 层数 | 单能量传播中位数 (ms) | profile 构建中位数 (ms) | 合计中位数 (ms) | 幺正误差 | anti-Hermitian 误差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| DUNE | 2.5 | 6400 | 322.851 | 1.389 | 324.240 | 1.319e-15 | 0.000e+00 |
| T2HK | 0.6 | 6400 | 325.448 | 1.354 | 326.802 | 1.554e-15 | 0.000e+00 |
| JUNO | 0.003 | 6400 | 322.015 | 1.638 | 323.654 | 1.332e-15 | 0.000e+00 |

