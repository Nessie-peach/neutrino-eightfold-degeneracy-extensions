import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPO = ROOT.parent
NUFAST_PATH = ROOT / "independent-check" / "external" / "NuFast_2024" / "py" / "NuFast.py"

# 与 NuFast 2024 参照代码相同的相因子与物质势常数，保证算法误差与常数差异分离
EVSQKM_TO_GEV_OVER4 = 1e-9 / 1.97327e-7 * 1e3 / 4
YERHOE2A = 1.52588e-4
DELTA_M2_21_NO = 7.49e-5
DELTA_M2_3L_NO = 2.513e-3
DELTA_M2_3L_IO = -2.484e-3

PARAMS = {
    "NO": {
        "s12sq": 0.308,
        "s13sq": 0.02215,
        "s23sq": 0.470,
        "delta": math.radians(212.0),
        "dm21": DELTA_M2_21_NO,
        "dm31": DELTA_M2_3L_NO,
        "dm3l_note": "NuFit-6.0 Table 1: dm3l = dm31 for NO",
    },
    "IO": {
        "s12sq": 0.308,
        "s13sq": 0.02231,
        "s23sq": 0.550,
        "delta": math.radians(274.0),
        "dm21": DELTA_M2_21_NO,
        "dm31": DELTA_M2_3L_IO + DELTA_M2_21_NO,
        "dm3l_note": "NuFit-6.0 Table 1 gives dm3l = dm32 for IO; dm31 = dm32 + dm21 is used",
    },
}

# 暂定基准点，等待用户确认后冻结
EXPERIMENTS = {
    "DUNE": {
        "L_km": 1300.0,
        "rho_g_cm3": 3.0,
        "Ye": 0.5,
        "E_min_GeV": 0.5,
        "E_max_GeV": 5.0,
        "n_points": 91,
        "timing_E_GeV": 2.5,
    },
    "T2HK": {
        "L_km": 295.0,
        "rho_g_cm3": 2.6,
        "Ye": 0.5,
        "E_min_GeV": 0.1,
        "E_max_GeV": 1.5,
        "n_points": 71,
        "timing_E_GeV": 0.6,
    },
    "JUNO": {
        "L_km": 52.5,
        "rho_g_cm3": 2.45,
        "Ye": 0.5,
        "E_min_GeV": 0.002,
        "E_max_GeV": 0.008,
        "n_points": 61,
        "timing_E_GeV": 0.003,
    },
}

N_TIMING_REPEAT = 2000
REL_THRESHOLD = 1e-10


def load_nufast():
    spec = importlib.util.spec_from_file_location("nufast_reference", NUFAST_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def mixing_pdg(s12sq, s13sq, s23sq, delta):
    s12 = math.sqrt(s12sq)
    c12 = math.sqrt(1.0 - s12sq)
    s13 = math.sqrt(s13sq)
    c13 = math.sqrt(1.0 - s13sq)
    s23 = math.sqrt(s23sq)
    c23 = math.sqrt(1.0 - s23sq)
    ep = np.exp(1j * delta)
    em = np.exp(-1j * delta)
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * em],
            [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13],
        ],
        dtype=complex,
    )


def exact_probabilities(p, L, E, rho, Ye, anti):
    U = mixing_pdg(p["s12sq"], p["s13sq"], p["s23sq"], p["delta"])
    V = U.conj() if anti else U
    M = V @ np.diag([0.0, p["dm21"], p["dm31"]]) @ V.conj().T
    A = YERHOE2A * Ye * rho * E
    if anti:
        A = -A
    M = M + np.diag([A, 0.0, 0.0])
    vals, W = np.linalg.eigh(M)
    phase = 2.0 * EVSQKM_TO_GEV_OVER4 * L / E
    S = (W * np.exp(-1j * phase * vals)) @ W.conj().T
    P = np.abs(S.T) ** 2
    return P, S


def dmp_terms(p, L, E, rho, Ye, anti):
    # DMP 2016 Eqs. (2.2.3)-(2.5.2) 的零阶量：matter-dressed 角与零阶本征值
    a = YERHOE2A * Ye * rho * E
    delta = p["delta"]
    if anti:
        a = -a
        delta = -delta
    s12sq = p["s12sq"]
    c12sq = 1.0 - s12sq
    s13sq = p["s13sq"]
    c13sq = 1.0 - s13sq
    s23sq = p["s23sq"]
    c23sq = 1.0 - s23sq
    s12 = math.sqrt(s12sq)
    c12 = math.sqrt(c12sq)
    s13 = math.sqrt(s13sq)
    c13 = math.sqrt(c13sq)
    s23 = math.sqrt(s23sq)
    c23 = math.sqrt(c23sq)
    dme2 = p["dm31"] - s12sq * p["dm21"]
    eps = p["dm21"] / dme2
    la = a + (s13sq + eps * s12sq) * dme2
    l0 = eps * c12sq * dme2
    lc = (c13sq + eps * s12sq) * dme2
    root = math.sqrt((lc - la) ** 2 + 4.0 * (s13 * c13 * dme2) ** 2)
    sgn = 1.0 if dme2 > 0.0 else -1.0
    lm = 0.5 * ((la + lc) - sgn * root)
    lp = 0.5 * ((la + lc) + sgn * root)
    sphi = math.sqrt(max(0.0, (lp - lc) / (lp - lm)))
    cphi = math.sqrt(max(0.0, (lc - lm) / (lp - lm)))
    cdiff = cphi * c13 + sphi * s13
    sdiff = sphi * c13 - cphi * s13
    dl21 = math.sqrt((l0 - lm) ** 2 + 4.0 * (eps * cdiff * s12 * c12 * dme2) ** 2)
    l1 = 0.5 * (l0 + lm - dl21)
    l2 = 0.5 * (l0 + lm + dl21)
    l3 = lp
    spsi = math.sqrt(max(0.0, (l2 - l0) / dl21))
    cpsi = math.sqrt(max(0.0, (l0 - l1) / dl21))
    ep = np.exp(1j * delta)
    em = np.exp(-1j * delta)
    u23 = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, c23, s23 * ep],
            [0.0, -s23 * em, c23],
        ],
        dtype=complex,
    )
    u13 = np.array(
        [
            [cphi, 0.0, sphi],
            [0.0, 1.0, 0.0],
            [-sphi, 0.0, cphi],
        ],
        dtype=complex,
    )
    u12 = np.array(
        [
            [cpsi, spsi, 0.0],
            [-spsi, cpsi, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=complex,
    )
    W = u23 @ u13 @ u12
    return {
        "U": W,
        "lam": np.array([l1, l2, l3]),
        "spsi": spsi,
        "cpsi": cpsi,
        "sdiff": sdiff,
        "eps": eps,
        "dme2": dme2,
    }


def dmp_zeroth_probabilities(p, L, E, rho, Ye, anti):
    t = dmp_terms(p, L, E, rho, Ye, anti)
    W = t["U"]
    phase = 2.0 * EVSQKM_TO_GEV_OVER4 * L / E
    S = (W * np.exp(-1j * phase * t["lam"])) @ W.conj().T
    P = np.abs(S.T) ** 2
    return P, S


def dmp_w1_probabilities(p, L, E, rho, Ye, anti):
    # DMP 2016 Eqs. (3.2.5), (3.2.7): V = U_MNS^m (1 + W1)，振幅中保留完整 W1 线性旋转
    t = dmp_terms(p, L, E, rho, Ye, anti)
    U = t["U"]
    lam = t["lam"]
    spsi = t["spsi"]
    cpsi = t["cpsi"]
    epsp = t["sdiff"] * math.sqrt(p["s12sq"] * (1.0 - p["s12sq"])) * t["eps"]
    dl31 = lam[2] - lam[0]
    dl32 = lam[2] - lam[1]
    w1 = epsp * t["dme2"] * np.array(
        [
            [0.0, 0.0, -spsi / dl31],
            [0.0, 0.0, cpsi / dl32],
            [spsi / dl31, -cpsi / dl32, 0.0],
        ],
        dtype=complex,
    )
    V = U @ (np.eye(3, dtype=complex) + w1)
    phase = 2.0 * EVSQKM_TO_GEV_OVER4 * L / E
    S = (V * np.exp(-1j * phase * lam)) @ V.conj().T
    P = np.abs(S.T) ** 2
    return P, S, float(epsp)


def error_stats(P_approx, P_exact):
    diff = np.abs(P_approx - P_exact)
    idx = np.unravel_index(int(np.argmax(diff)), diff.shape)
    rel_mask = P_exact > REL_THRESHOLD
    rel = np.zeros_like(diff)
    rel[rel_mask] = diff[rel_mask] / P_exact[rel_mask]
    ridx = np.unravel_index(int(np.argmax(rel)), rel.shape)
    return {
        "max_abs_all": float(diff.max()),
        "max_abs_at": [int(idx[0]), int(idx[1])],
        "max_rel_all_gt_1e-10": float(rel.max()),
        "max_rel_at": [int(ridx[0]), int(ridx[1])],
        "max_abs_mu_to_e": float(diff[1, 0]),
        "max_abs_e_to_e": float(diff[0, 0]),
    }


def main():
    np.random.seed(0)
    nufast = load_nufast()
    results = {
        "schema": "hepb-neutrino-comparator-baseline-v2",
        "status": "provisional_benchmark_points_awaiting_user_confirmation",
        "scope": "排他性对照基准：仅实现与调用已发表的 DMP 2016 零阶与 W1 一阶本征矢旋转方法，以及 NuFast 2024 参照代码；不实现新理论，不改变复现验收",
        "constants": {
            "EVSQKM_TO_GEV_OVER4": EVSQKM_TO_GEV_OVER4,
            "YERHOE2A": YERHOE2A,
            "no_eVsqkm": "2*EVSQKM_TO_GEV_OVER4*L/E multiplies mass-squared eigenvalues in the evolution matrix",
        },
        "parameters": PARAMS,
        "experiments": EXPERIMENTS,
        "speed_protocol": {
            "language": "Python",
            "timing_repeat": N_TIMING_REPEAT,
            "note": "纯 Python 对照，包含循环开销；与编译版 C++/Fortran 的速度比较需另行同机编译测量",
        },
        "accuracy": {},
        "timing_ns_per_call": {},
        "validation": {},
        "versions": {"python": sys.version.split()[0], "numpy": np.__version__},
    }

    print('::orx:: {"phase":"comparator_accuracy"}', flush=True)
    accuracy = {}
    for exp_name, exp in EXPERIMENTS.items():
        energies = np.linspace(exp["E_min_GeV"], exp["E_max_GeV"], exp["n_points"])
        exp_res = {}
        for ordering in ("NO", "IO"):
            p = PARAMS[ordering]
            for mode in ("nu", "nubar"):
                anti = mode == "nubar"
                stats = {
                    "DMP_zeroth": None,
                    "DMP_W1": None,
                    "NuFast_N0": None,
                    "NuFast_N1": None,
                    "NuFast_N2": None,
                }
                worst_points = {}
                max_abs_eps_prime = 0.0
                max_w1_row_sum_err = 0.0
                # 对完整网格逐点比较
                agg = {k: {"max_abs_all": 0.0, "max_rel_all_gt_1e-10": 0.0, "max_abs_mu_to_e": 0.0, "max_abs_e_to_e": 0.0} for k in stats}
                for E in energies:
                    Ef = float(E)
                    P_exact, S_exact = exact_probabilities(p, exp["L_km"], Ef, exp["rho_g_cm3"], exp["Ye"], anti)
                    P_dmp, _ = dmp_zeroth_probabilities(p, exp["L_km"], Ef, exp["rho_g_cm3"], exp["Ye"], anti)
                    P_dmp_w1, _, epsp = dmp_w1_probabilities(p, exp["L_km"], Ef, exp["rho_g_cm3"], exp["Ye"], anti)
                    max_abs_eps_prime = max(max_abs_eps_prime, abs(epsp))
                    max_w1_row_sum_err = max(max_w1_row_sum_err, float(np.max(np.abs(P_dmp_w1.sum(axis=1) - 1.0))))
                    P_nf = {}
                    for n in (0, 1, 2):
                        Ef_nf = -Ef if anti else Ef
                        P_nf[n] = np.asarray(
                            nufast.Probability_Matter_LBL(
                                p["s12sq"],
                                p["s13sq"],
                                p["s23sq"],
                                p["delta"],
                                p["dm21"],
                                p["dm31"],
                                exp["L_km"],
                                Ef_nf,
                                exp["rho_g_cm3"],
                                exp["Ye"],
                                n,
                            )
                        )
                    candidates = {
                        "DMP_zeroth": P_dmp,
                        "DMP_W1": P_dmp_w1,
                        "NuFast_N0": P_nf[0],
                        "NuFast_N1": P_nf[1],
                        "NuFast_N2": P_nf[2],
                    }
                    for name, P_approx in candidates.items():
                        st = error_stats(P_approx, P_exact)
                        if st["max_abs_all"] > agg[name]["max_abs_all"]:
                            worst_points[name] = {
                                "E_GeV": Ef,
                                "max_abs_all": st["max_abs_all"],
                                "max_abs_at": st["max_abs_at"],
                                "P_exact_at": float(P_exact[st["max_abs_at"][0], st["max_abs_at"][1]]),
                                "P_approx_at": float(P_approx[st["max_abs_at"][0], st["max_abs_at"][1]]),
                            }
                        for key in ("max_abs_all", "max_rel_all_gt_1e-10", "max_abs_mu_to_e", "max_abs_e_to_e"):
                            if st[key] > agg[name][key]:
                                agg[name][key] = st[key]
                # 单点检查精确矩阵幺正性与行和
                Ef = float(energies[0])
                P_e0, S_e0 = exact_probabilities(p, exp["L_km"], Ef, exp["rho_g_cm3"], exp["Ye"], anti)
                unit_err = float(np.max(np.abs(S_e0.conj().T @ S_e0 - np.eye(3))))
                rowsum_err = float(np.max(np.abs(P_e0.sum(axis=1) - 1.0)))
                for name in agg:
                    agg[name]["worst_point"] = worst_points[name]
                    agg[name]["max_abs_eps_prime"] = max_abs_eps_prime if name == "DMP_W1" else None
                    agg[name]["max_row_sum_error"] = max_w1_row_sum_err if name == "DMP_W1" else None
                exp_res[f"{ordering}_{mode}"] = {
                    "methods": agg,
                    "exact_unitarity_error": unit_err,
                    "exact_row_sum_error": rowsum_err,
                }
        results["accuracy"][exp_name] = exp_res

    nf2_exact_max = 0.0
    for exp_name, exp in EXPERIMENTS.items():
        energies = np.linspace(exp["E_min_GeV"], exp["E_max_GeV"], exp["n_points"])
        for ordering in ("NO", "IO"):
            p = PARAMS[ordering]
            for anti in (False, True):
                for E in energies:
                    Ef = float(E)
                    P_exact, _ = exact_probabilities(p, exp["L_km"], Ef, exp["rho_g_cm3"], exp["Ye"], anti)
                    P_nf2 = np.asarray(
                        nufast.Probability_Matter_LBL(
                            p["s12sq"], p["s13sq"], p["s23sq"], p["delta"],
                            p["dm21"], p["dm31"], exp["L_km"], -Ef if anti else Ef,
                            exp["rho_g_cm3"], exp["Ye"], 2,
                        )
                    )
                    nf2_exact_max = max(nf2_exact_max, float(np.max(np.abs(P_nf2 - P_exact))))
    results["validation"]["NuFast_N2_vs_exact_max_abs_all_grids"] = nf2_exact_max
    p_vac = PARAMS["NO"]
    P_vac_exact, _ = exact_probabilities(p_vac, 1300.0, 2.5, 0.0, 0.5, False)
    P_vac_dmp, _ = dmp_zeroth_probabilities(p_vac, 1300.0, 2.5, 0.0, 0.5, False)
    P_vac_w1, _, _ = dmp_w1_probabilities(p_vac, 1300.0, 2.5, 0.0, 0.5, False)
    results["validation"]["DMP_zeroth_vs_exact_vacuum_max_abs"] = float(np.max(np.abs(P_vac_dmp - P_vac_exact)))
    results["validation"]["DMP_W1_vs_exact_vacuum_max_abs"] = float(np.max(np.abs(P_vac_w1 - P_vac_exact)))

    print('::orx:: {"phase":"comparator_timing"}', flush=True)
    timing = {}
    for exp_name, exp in EXPERIMENTS.items():
        p = PARAMS["NO"]
        Ef = exp["timing_E_GeV"]
        L = exp["L_km"]
        rho = exp["rho_g_cm3"]
        Ye = exp["Ye"]

        def call_exact():
            return exact_probabilities(p, L, Ef, rho, Ye, False)

        def call_dmp():
            return dmp_zeroth_probabilities(p, L, Ef, rho, Ye, False)

        def call_dmp_w1():
            return dmp_w1_probabilities(p, L, Ef, rho, Ye, False)

        def call_nufast(n):
            return nufast.Probability_Matter_LBL(
                p["s12sq"], p["s13sq"], p["s23sq"], p["delta"],
                p["dm21"], p["dm31"], L, Ef, rho, Ye, n,
            )

        timings = {}
        for name, fn in [
            ("exact_eigh", call_exact),
            ("DMP_zeroth", call_dmp),
            ("DMP_W1", call_dmp_w1),
            ("NuFast_N0", lambda: call_nufast(0)),
            ("NuFast_N1", lambda: call_nufast(1)),
            ("NuFast_N2", lambda: call_nufast(2)),
        ]:
            for _ in range(50):
                fn()
            samples = []
            for _ in range(N_TIMING_REPEAT):
                t0 = time.perf_counter_ns()
                fn()
                t1 = time.perf_counter_ns()
                samples.append(t1 - t0)
            arr = np.array(samples, dtype=float)
            timings[name] = {
                "median_ns": float(np.median(arr)),
                "mean_ns": float(np.mean(arr)),
                "p10_ns": float(np.percentile(arr, 10)),
                "p90_ns": float(np.percentile(arr, 90)),
            }
        timing[f"{exp_name}_NO_nu_E{ Ef }"] = timings
    results["timing_ns_per_call"] = timing

    out_path = ROOT / "benchmark/results/comparator_baseline.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, ensure_ascii=False, indent=2) + "\n")

    for exp_name in EXPERIMENTS:
        for key, block in results["accuracy"][exp_name].items():
            for m in ("DMP_zeroth", "DMP_W1", "NuFast_N0", "NuFast_N1", "NuFast_N2"):
                st = block["methods"][m]
                print(
                    f"{exp_name} {key} {m}: max_abs={st['max_abs_all']:.3e} "
                    f"max_rel={st['max_rel_all_gt_1e-10']:.3e} "
                    f"mu_to_e={st['max_abs_mu_to_e']:.3e}"
                )
    for key, block in results["timing_ns_per_call"].items():
        line = " ".join(f"{m}={block[m]['median_ns']:.0f}ns" for m in block)
        print(f"{key} timing_median: {line}")
    print(f"NuFast_N2_vs_exact_max_abs_all_grids={nf2_exact_max:.3e}")
    print(f"results_path={out_path}")


if __name__ == "__main__":
    main()
