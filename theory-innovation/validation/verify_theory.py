import copy
import csv
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
THEORY_DIR = HERE.parent
NEUTRINO_DIR = THEORY_DIR.parent
CONFIG_PATH = THEORY_DIR / "config" / "direction_a_config.json"
RESULTS_DIR = HERE / "results"

sys.path.insert(0, str(THEORY_DIR / "code"))
import profile_magnus as pm


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_frozen_config(cfg):
    checks = {
        "fit_variant_with_ATM_IC23": cfg["fit"]["variant"] == "with ATM-IC23",
        "phase_coeff_1.267": float(cfg["constants"]["phase_coeff"]) == 1.267,
        "matter_coeff_1.52e-4": float(cfg["constants"]["matter_coeff_eV2_per_eta_GeV"]) == 1.52e-4,
        "IO_dm31_minus_2.45162e-3": abs(float(cfg["fit"]["ordering_parameters"]["IO"]["dm31_eV2"]) + 2.45162e-3) < 1e-15,
        "DUNE_91_points": int(cfg["experiments"]["DUNE"]["n_points"]) == 91,
        "T2HK_71_points": int(cfg["experiments"]["T2HK"]["n_points"]) == 71,
        "JUNO_61_points": int(cfg["experiments"]["JUNO"]["n_points"]) == 61,
        "PREM_6400_layers": int(cfg["prem_e2"]["n_layers"]) == 6400,
        "E1_tolerance_1e-10": float(cfg["acceptance"]["max_abs_probability_error_E1_deltaA_zero"]) == 1e-10,
        "E2_tolerance_1e-6": float(cfg["acceptance"]["max_abs_probability_error_E2_prem_profile"]) == 1e-6,
        "primary_order_4": int(cfg["magnus"]["primary_order"]) == 4,
    }
    failed = [name for name, ok in checks.items() if not ok]
    if failed:
        raise RuntimeError(f"frozen config check failed: {failed}")
    return {
        "config_path": str(CONFIG_PATH.relative_to(pm.REPO_ROOT)),
        "config_sha256": sha256_file(CONFIG_PATH),
        "checks": checks,
        "fit_source": cfg["fit"]["source"],
    }


def experiment_grid(cfg, name):
    exp = cfg["experiments"][name]
    return np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), int(exp["n_points"]))


def error_stats(P_approx, P_ref, E_grid):
    diff = np.abs(P_approx - P_ref)
    idx = np.unravel_index(int(np.argmax(diff)), diff.shape)
    mx = float(diff[idx])
    rel_floor = diff / np.maximum(P_ref, 1.0e-12)
    mask1 = P_ref >= 1.0e-3
    mask2 = P_ref >= 1.0e-2
    rel1 = float(np.max(np.where(mask1, rel_floor, 0.0)))
    rel2 = float(np.max(np.where(mask2, rel_floor, 0.0)))
    per_channel = {}
    for a in range(3):
        for b in range(3):
            per_channel[f"{a}{b}"] = float(np.max(diff[:, a, b]))
    return {
        "max_abs_diff": mx,
        "worst_E_GeV": float(E_grid[idx[0]]),
        "worst_initial_index": int(idx[1]),
        "worst_final_index": int(idx[2]),
        "P_approx_at_max": float(P_approx[idx]),
        "P_ref_at_max": float(P_ref[idx]),
        "max_rel_floor_1e-12": float(np.max(rel_floor)),
        "max_rel_P_ref_ge_1e-3": rel1,
        "max_rel_P_ref_ge_1e-2": rel2,
        "per_channel_max_abs": per_channel,
    }


def run_benchmark(cfg, segments):
    orders = list(cfg["magnus"]["orders"])
    experiments_out = {}
    rows = []
    max_unitarity = 0.0
    max_antihermitian = 0.0
    n4_vs_e2_max = 0.0
    n4_vs_e1_constant_profile_max = 0.0
    for exp_name in cfg["experiments"]:
        L_km = float(cfg["experiments"][exp_name]["L_km"])
        E_grid = experiment_grid(cfg, exp_name)
        etas = pm.profile_eta_layers(cfg, exp_name, segments=segments)
        eta_bar = float(np.mean(etas))
        exp_out = {
            "L_km": L_km,
            "E_min_GeV": float(E_grid[0]),
            "E_max_GeV": float(E_grid[-1]),
            "n_energy": int(E_grid.size),
            "eta_bar": eta_bar,
            "eta_min": float(np.min(etas)),
            "eta_max": float(np.max(etas)),
            "profile_n_layers": int(etas.size),
            "profile_nonconstant": bool(float(np.max(etas) - np.min(etas)) > 1e-12),
            "orderings": {},
        }
        for ordering in ("NO", "IO"):
            ordering_out = {}
            for anti in (False, True):
                mode = "nubar" if anti else "nu"
                _, P1 = pm.exact_e1_grid(cfg, exp_name, E_grid, ordering, anti, eta=eta_bar)
                _, P2 = pm.exact_e2_grid(cfg, exp_name, E_grid, ordering, anti, eta_layers=etas)
                theory = pm.theory_probabilities_grid(
                    cfg, exp_name, E_grid, ordering, anti, nmax=4, eta_layers=etas
                )
                profile_diff = float(np.max(np.abs(P1 - P2)))
                order_results = {}
                for n in orders:
                    Pn = theory["probability_by_order"][n]
                    st2 = error_stats(Pn, P2, E_grid)
                    st1 = error_stats(Pn, P1, E_grid)
                    unitarity = float(theory["unitarity_error_by_order"][n])
                    antiherm = float(theory["antihermitian_error_by_order"][n])
                    max_unitarity = max(max_unitarity, unitarity)
                    max_antihermitian = max(max_antihermitian, antiherm)
                    if n == 4:
                        n4_vs_e2_max = max(n4_vs_e2_max, st2["max_abs_diff"])
                        if not exp_out["profile_nonconstant"]:
                            n4_vs_e1_constant_profile_max = max(
                                n4_vs_e1_constant_profile_max, st1["max_abs_diff"]
                            )
                    order_results[str(n)] = {
                        "vs_E2_prem_layered": st2,
                        "vs_E1_constant": st1,
                        "unitarity_error": unitarity,
                        "omega_antihermitian_error": antiherm,
                    }
                    rows.append(
                        {
                            "experiment": exp_name,
                            "ordering": ordering,
                            "mode": mode,
                            "order_n": n,
                            "max_abs_vs_E2": st2["max_abs_diff"],
                            "worst_E_vs_E2_GeV": st2["worst_E_GeV"],
                            "max_abs_vs_E1": st1["max_abs_diff"],
                            "E1_E2_profile_max_abs": profile_diff,
                            "max_rel_vs_E2_P_ge_1e-3": st2["max_rel_P_ref_ge_1e-3"],
                            "max_rel_vs_E2_P_ge_1e-2": st2["max_rel_P_ref_ge_1e-2"],
                            "max_rel_vs_E2_floor_1e-12": st2["max_rel_floor_1e-12"],
                            "unitarity_error": unitarity,
                            "omega_antihermitian_error": antiherm,
                        }
                    )
                ordering_out[mode] = {
                    "profile_E1_vs_E2_max_abs": profile_diff,
                    "orders": order_results,
                }
            exp_out["orderings"][ordering] = ordering_out
        experiments_out[exp_name] = exp_out
    return {
        "experiments": experiments_out,
        "max_n4_abs_diff_vs_E2_prem_profile": n4_vs_e2_max,
        "max_n4_abs_diff_vs_E1_for_constant_profiles": n4_vs_e1_constant_profile_max,
        "all_pass_n4_E2_prem_profile_1e-6": bool(
            n4_vs_e2_max <= float(cfg["acceptance"]["max_abs_probability_error_E2_prem_profile"])
        ),
        "all_pass_n4_E1_deltaA_zero_1e-10": bool(
            n4_vs_e1_constant_profile_max
            <= float(cfg["acceptance"]["max_abs_probability_error_E1_deltaA_zero"])
        ),
        "max_Sn_unitarity_error": max_unitarity,
        "max_omega_antihermitian_error": max_antihermitian,
        "rows": rows,
    }


def run_limits(cfg, segments):
    exp = cfg["experiments"]["DUNE"]
    L = float(exp["L_km"])
    E_test = np.array([1.0, 2.5, 4.0])
    etas = pm.profile_eta_layers(cfg, "DUNE", segments=segments)
    eta_bar = float(np.mean(etas))
    p_no = pm.experiment_parameters(cfg, "NO")
    out = {"energies_GeV": E_test.tolist(), "L_km": L, "eta_bar": eta_bar}
    const_etas = np.full(etas.size, eta_bar)

    th = pm.theory_probabilities_grid(
        cfg, "DUNE", E_test, "NO", False, nmax=4, eta_layers=const_etas
    )
    _, P1 = pm.exact_e1_grid(cfg, "DUNE", E_test, "NO", False, eta=eta_bar)
    out["deltaA_zero_magnus_n4_vs_E1_max_abs"] = float(
        np.max(np.abs(th["probability_by_order"][4] - P1))
    )
    out["deltaA_zero_omega_max_abs"] = float(np.max(np.abs(th["magnus"]["omega"])))
    out["deltaA_zero_omega_by_order_max_abs"] = {
        str(k + 1): float(np.max(np.abs(th["magnus"]["omega"][k])))
        for k in range(4)
    }

    cfg_vac = copy.deepcopy(cfg)
    cfg_vac["constants"]["matter_coeff_eV2_per_eta_GeV"] = 0.0
    th_vac = pm.theory_probabilities_grid(
        cfg_vac, "DUNE", E_test, "NO", False, nmax=4, eta_layers=etas
    )
    _, P1_vac = pm.exact_e1_grid(cfg_vac, "DUNE", E_test, "NO", False, eta=eta_bar)
    out["A_zero_magnus_n4_vs_E1_max_abs"] = float(
        np.max(np.abs(th_vac["probability_by_order"][4] - P1_vac))
    )

    p_alpha0 = copy.deepcopy(p_no)
    p_alpha0["dm21"] = 0.0
    th_a = pm.theory_probabilities_grid(
        cfg, "DUNE", E_test, "NO", False, nmax=4, eta_layers=etas, parameters=p_alpha0
    )
    _, P2_a = pm.exact_e2_grid(cfg, "DUNE", E_test, "NO", False, eta_layers=etas, parameters=p_alpha0)
    _, P1_a = pm.exact_e1_grid(cfg, "DUNE", E_test, "NO", False, eta=eta_bar, parameters=p_alpha0)
    out["alpha_zero_n4_vs_E2_profile_max_abs"] = float(
        np.max(np.abs(th_a["probability_by_order"][4] - P2_a))
    )
    out["alpha_zero_n4_vs_E1_constant_max_abs"] = float(
        np.max(np.abs(th_a["probability_by_order"][4] - P1_a))
    )
    out["alpha_zero_E1_vs_E2_profile_max_abs"] = float(np.max(np.abs(P1_a - P2_a)))

    p_s13_0 = copy.deepcopy(p_no)
    p_s13_0["s13sq"] = 0.0
    th_s = pm.theory_probabilities_grid(
        cfg, "DUNE", E_test, "NO", False, nmax=4, eta_layers=etas, parameters=p_s13_0
    )
    _, P2_s = pm.exact_e2_grid(cfg, "DUNE", E_test, "NO", False, eta_layers=etas, parameters=p_s13_0)
    _, P1_s = pm.exact_e1_grid(cfg, "DUNE", E_test, "NO", False, eta=eta_bar, parameters=p_s13_0)
    P_s = th_s["probability_by_order"][4]
    out["s13_zero_n4_vs_E2_profile_max_abs"] = float(np.max(np.abs(P_s - P2_s)))
    out["s13_zero_n4_vs_E1_constant_max_abs"] = float(np.max(np.abs(P_s - P1_s)))
    out["s13_zero_P_mue_max"] = float(np.max(P_s[:, 1, 0]))
    out["s13_zero_P_mue_at_energies"] = P_s[:, 1, 0].tolist()
    out["s13_zero_P_mue_E2_max"] = float(np.max(P2_s[:, 1, 0]))

    L_tiny = 1.0e-6
    e2 = cfg["prem_e2"]
    etas_tiny = pm.prem_layer_eta_layers(
        L_tiny,
        int(e2["n_layers"]),
        float(e2["ye"]),
        int(e2["gauss_order"]),
        segments=segments,
        R_km=float(e2["earth_radius_km"]),
    )
    mag_l = pm.magnus_terms_grid(
        p_no, L_tiny, E_test, etas_tiny, 1, False, cfg["constants"], nmax=4
    )
    S_l, _ = pm.propagator_from_magnus_grid(mag_l, 4)
    P_l = pm.probabilities_from_S(S_l)
    _, P_e1_l = pm.evolution_constant_density_grid(
        p_no, L_tiny, E_test, float(np.mean(etas_tiny)), 1, False, cfg["constants"]
    )
    out["L_tiny_1e-6_magnus_S_max_abs_from_identity"] = float(
        np.max(np.abs(S_l - np.eye(3)))
    )
    out["L_tiny_1e-6_magnus_probability_max_abs_from_identity"] = float(
        np.max(np.abs(P_l - np.eye(3)))
    )
    out["L_tiny_1e-6_n4_vs_E1_max_abs"] = float(np.max(np.abs(P_l - P_e1_l)))

    S2_anti, P2_anti = pm.exact_e2_grid(cfg, "DUNE", E_test, "NO", True, eta_layers=etas)
    out["anti_unitarity_error"] = float(
        np.max(np.abs(S2_anti.conj().swapaxes(-1, -2) @ S2_anti - np.eye(3)))
    )
    out["anti_probability_sum_error"] = float(
        np.max(np.abs(P2_anti.sum(axis=2) - 1.0))
    )
    p_conj = copy.deepcopy(p_no)
    p_conj["delta"] = -p_conj["delta"]
    _, P_mapped = pm.exact_e2_grid(
        cfg, "DUNE", E_test, "NO", False, eta_layers=-etas, parameters=p_conj
    )
    out["anti_mapping_delta_negated_eta_negated_max_abs"] = float(
        np.max(np.abs(P_mapped - P2_anti))
    )

    _, P2_dune = pm.exact_e2_grid(cfg, "DUNE", E_test, "NO", False, eta_layers=etas)
    _, P1_dune = pm.exact_e1_grid(cfg, "DUNE", E_test, "NO", False, eta=eta_bar)
    out["DUNE_E1_vs_E2_profile_max_abs_at_test_energies"] = float(
        np.max(np.abs(P1_dune - P2_dune))
    )
    return out


def run_scaling(cfg):
    L = float(cfg["experiments"]["DUNE"]["L_km"])
    E_grid = np.linspace(float(cfg["experiments"]["DUNE"]["E_min_GeV"]), float(cfg["experiments"]["DUNE"]["E_max_GeV"]), 19)
    n_layers = int(cfg["prem_e2"]["n_layers"])
    s_mid = (np.arange(n_layers) + 0.5) / n_layers
    eta_bar = 1.3
    etas = eta_bar + 0.5 * np.sin(2.0 * np.pi * s_mid)
    p_no = pm.experiment_parameters(cfg, "NO")
    mag = pm.magnus_terms_grid(p_no, L, E_grid, etas, 1, False, cfg["constants"], nmax=4)
    orders = list(cfg["magnus"]["orders"])
    rows = []
    for lam in cfg["magnus"]["lambda_scaling"]:
        lam = float(lam)
        etas_scaled = eta_bar + lam * (etas - eta_bar)
        _, P2s = pm.layered_propagation_grid(
            p_no, L, E_grid, etas_scaled, 1, False, cfg["constants"]
        )
        for n in orders:
            S_n, _ = pm.propagator_from_magnus_grid(mag, n, scale=lam)
            Pn = pm.probabilities_from_S(S_n)
            rows.append(
                {
                    "lambda": lam,
                    "order_n": n,
                    "max_abs_diff_vs_E2_scaled": float(np.max(np.abs(Pn - P2s))),
                }
            )
    slopes = {}
    fit_min = float(cfg["magnus"]["lambda_fit_min"])
    for n in orders:
        xs = np.array([row["lambda"] for row in rows if row["order_n"] == n])
        ys = np.array([row["max_abs_diff_vs_E2_scaled"] for row in rows if row["order_n"] == n])
        mask = xs >= fit_min - 1e-12
        slope, intercept = np.polyfit(np.log(xs[mask]), np.log(ys[mask]), 1)
        slopes[str(n)] = {
            "slope": float(slope),
            "expected_slope": n + 1,
            "n_points_fit": int(np.sum(mask)),
            "lambda_fit_min": fit_min,
        }
    return {
        "profile": "synthetic 6400-layer profile eta_j = 1.3 + 0.5*sin(2*pi*(j+0.5)/N), column mean 1.3 fixed",
        "n_layers": n_layers,
        "L_km": L,
        "energies_GeV": E_grid.tolist(),
        "eta_bar": eta_bar,
        "eta_min": float(etas.min()),
        "eta_max": float(etas.max()),
        "rows": rows,
        "slope_fit": slopes,
    }


def run_scaling_prem(cfg, segments):
    exp = cfg["experiments"]["DUNE"]
    L = float(exp["L_km"])
    E_grid = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), 19)
    etas = pm.profile_eta_layers(cfg, "DUNE", segments=segments)
    eta_bar = float(np.mean(etas))
    p_no = pm.experiment_parameters(cfg, "NO")
    mag = pm.magnus_terms_grid(p_no, L, E_grid, etas, 1, False, cfg["constants"], nmax=4)
    orders = list(cfg["magnus"]["orders"])
    rows = []
    for lam in cfg["magnus"]["lambda_scaling"]:
        lam = float(lam)
        etas_scaled = eta_bar + lam * (etas - eta_bar)
        _, P2s = pm.layered_propagation_grid(
            p_no, L, E_grid, etas_scaled, 1, False, cfg["constants"]
        )
        for n in orders:
            S_n, _ = pm.propagator_from_magnus_grid(mag, n, scale=lam)
            Pn = pm.probabilities_from_S(S_n)
            rows.append(
                {
                    "lambda": lam,
                    "order_n": n,
                    "max_abs_diff_vs_E2_scaled": float(np.max(np.abs(Pn - P2s))),
                }
            )
    slopes = {}
    fit_min = float(cfg["magnus"]["lambda_fit_min"])
    for n in orders:
        xs = np.array([row["lambda"] for row in rows if row["order_n"] == n])
        ys = np.array([row["max_abs_diff_vs_E2_scaled"] for row in rows if row["order_n"] == n])
        if n == 4:
            slopes[str(n)] = {
                "slope": None,
                "expected_slope": n + 1,
                "lambda_fit_min": fit_min,
                "note": "DUNE PREM diagnostic n=4 errors (about 6e-12 to 1.9e-11) lie on the layered-reference roundoff floor; not fitted. Main n=4 O(lambda^5) slope comes from scaling_lambda (synthetic 6400-layer profile).",
            }
            continue
        mask = xs >= fit_min - 1e-12
        slope, _ = np.polyfit(np.log(xs[mask]), np.log(ys[mask]), 1)
        slopes[str(n)] = {
            "slope": float(slope),
            "expected_slope": n + 1,
            "n_points_fit": int(np.sum(mask)),
            "lambda_fit_min": fit_min,
        }
    return {
        "profile": "DUNE PREM 6400-layer profile diagnostic; n=4 errors lie on the layered-reference roundoff floor near 1e-11, so its slope is not fitted and only n=1-3 slopes are reported",
        "L_km": L,
        "energies_GeV": E_grid.tolist(),
        "eta_bar": eta_bar,
        "rows": rows,
        "slope_fit": slopes,
    }


def run_layer_convergence(cfg, segments):
    levels = cfg["prem_e2"]["layer_convergence_levels"]
    results = {}
    for exp_name in cfg["experiments"]:
        E_grid = experiment_grid(cfg, exp_name)
        p_no = pm.experiment_parameters(cfg, "NO")
        L = float(cfg["experiments"][exp_name]["L_km"])
        probs = {}
        eta_bars = {}
        for n_layers in levels:
            etas = pm.profile_eta_layers(cfg, exp_name, n_layers=n_layers, segments=segments)
            _, P = pm.layered_propagation_grid(p_no, L, E_grid, etas, 1, False, cfg["constants"])
            probs[str(n_layers)] = P
            eta_bars[str(n_layers)] = float(np.mean(etas))
        keys = list(probs.keys())
        adjacent = {}
        adjacent_11 = {}
        idx11 = np.unique(np.linspace(0, E_grid.size - 1, 11).round().astype(int))
        for lo, hi in zip(keys[:-1], keys[1:]):
            diff = np.abs(probs[lo] - probs[hi])
            adjacent[f"{lo}_vs_{hi}"] = float(np.max(diff))
            adjacent_11[f"{lo}_vs_{hi}"] = float(np.max(diff[idx11]))
        results[exp_name] = {
            "L_km": L,
            "levels": levels,
            "adjacent_max_abs_full_grid": adjacent,
            "adjacent_max_abs_11_point_subset": adjacent_11,
            "eta_bar_by_level": eta_bars,
            "eta_spread_highest": float(
                np.max(pm.profile_eta_layers(cfg, exp_name, segments=segments))
                - np.min(pm.profile_eta_layers(cfg, exp_name, segments=segments))
            ),
        }
    return results


def wrap_delta(value):
    return float((value + np.pi) % (2.0 * np.pi) - np.pi)


def historical_params(ordering, theta23, q13, delta):
    s13sq = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - q13)))
    return {
        "s12sq": 0.5 * (1.0 - math.sqrt(0.2)),
        "s23sq": math.sin(theta23) ** 2,
        "s13sq": s13sq,
        "delta": float(delta),
        "dm21": 5.0e-5,
        "dm31": 3.0e-3 * ordering,
    }


def degeneracy_target_pair(L, E, params, hist_constants, eta_layers, anti):
    S, P = pm.layered_propagation_grid(
        params, L, np.array([E]), eta_layers, 1, anti, hist_constants
    )
    return float(P[0, 1, 0])


def degeneracy_model_pair(L, E, params, ordering, hist_constants, eta_layers, substeps):
    values = []
    for anti in (False, True):
        mag = pm.magnus_terms_grid(
            params,
            L,
            np.array([E]),
            eta_layers,
            ordering,
            anti,
            hist_constants,
            nmax=4,
            substeps=substeps,
        )
        S, _ = pm.propagator_from_magnus_grid(mag, 4)
        P = pm.probabilities_from_S(S)
        values.append(float(P[0, 1, 0]))
    return values[0], values[1]


def solve_branch_root(L, E, ordering, theta23, q_seed, delta_seed, target, hist_constants, eta_layers, substeps):
    def residual(x):
        q = 1.0 / (1.0 + math.exp(-float(np.clip(x[0], -40.0, 40.0))))
        delta = float(x[1])
        params = historical_params(ordering, theta23, q, delta)
        p_nu, p_nb = degeneracy_model_pair(
            L, E, params, ordering, hist_constants, eta_layers, substeps
        )
        return np.array([p_nu - target[0], p_nb - target[1]], dtype=float)

    x0 = np.array([math.log(q_seed / (1.0 - q_seed)), delta_seed])
    lo = np.array([math.log(1e-8 / (1.0 - 1e-8)), delta_seed - 1.5])
    hi = np.array([math.log(1.0 - 1e-8 - 1e-12), delta_seed + 1.5])
    sol = least_squares(
        residual, x0, bounds=(lo, hi), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=120
    )
    q_out = float(1.0 / (1.0 + math.exp(-float(sol.x[0]))))
    delta_out = wrap_delta(float(sol.x[1]))
    res = float(np.max(np.abs(residual(sol.x))))
    return q_out, delta_out, res, int(sol.nfev), bool(sol.success)


def run_degeneracy_shift(cfg):
    witness_path = THEORY_DIR / "inputs" / "eightfold_witness.json"
    witness = json.loads(witness_path.read_text(encoding="utf-8"))
    inputs = witness["inputs"]
    L = float(inputs["L_km"])
    E = float(inputs["E_GeV"])
    eta_bar = float(inputs["eta"])
    n_layers = 20
    s_mid = (np.arange(n_layers) + 0.5) / n_layers
    base_etas = eta_bar * (1.0 + 0.35 * np.sin(2.0 * np.pi * s_mid))
    base_etas = base_etas * (eta_bar / float(np.mean(base_etas)))
    hist_cfg = copy.deepcopy(cfg)
    hist_cfg["constants"]["phase_coeff"] = 1.27
    hist_cfg["constants"]["matter_coeff_eV2_per_eta_GeV"] = 1.52e-4
    hist_cfg["magnus"]["rk4_substeps_per_layer"] = 4
    hist_constants = hist_cfg["constants"]
    substeps = int(hist_cfg["magnus"]["rk4_substeps_per_layer"])
    theta23_lower = 0.5 * math.asin(math.sqrt(0.9))
    theta23_upper = 0.5 * math.pi - theta23_lower
    truth_params = historical_params(1, theta23_lower, 0.01, 0.0)
    baseline_params = historical_params(1, theta23_lower, 0.01, 0.0)
    _, P0_nu = pm.evolution_constant_density_grid(
        baseline_params, L, np.array([E]), eta_bar, 1, False, hist_constants
    )
    _, P0_nb = pm.evolution_constant_density_grid(
        baseline_params, L, np.array([E]), eta_bar, 1, True, hist_constants
    )
    baseline_target = [float(P0_nu[0, 1, 0]), float(P0_nb[0, 1, 0])]
    expected_baseline = witness["target_probabilities_exact"]
    baseline_probe_error = float(
        max(abs(a - b) for a, b in zip(baseline_target, expected_baseline))
    )
    base_solutions = witness["solutions"]
    lambdas = [0.25, 0.5, 1.0]
    all_rows = []
    lam_profiles = {}
    truth_by_lam = {}
    for lam in lambdas:
        etas = eta_bar + lam * (base_etas - eta_bar)
        lam_profiles[str(lam)] = {
            "n_layers": n_layers,
            "etas": etas.tolist(),
            "eta_bar": eta_bar,
        }
        target = [
            degeneracy_target_pair(L, E, truth_params, hist_constants, etas, False),
            degeneracy_target_pair(L, E, truth_params, hist_constants, etas, True),
        ]
        truth_model = degeneracy_model_pair(
            L, E, truth_params, 1, hist_constants, etas, substeps
        )
        truth_model_error = float(
            max(abs(truth_model[0] - target[0]), abs(truth_model[1] - target[1]))
        )
        truth_by_lam[str(lam)] = {
            "target_pair": target,
            "magnus_n4_pair": list(truth_model),
            "max_abs_error_vs_E2": truth_model_error,
        }
        for sol0 in base_solutions:
            ordering = int(sol0["ordering"])
            theta23 = float(sol0["theta23_radians"])
            q0 = float(sol0["q"])
            d0 = float(sol0["delta_radians"])
            q1, d1, res, nfev, ok = solve_branch_root(
                L, E, ordering, theta23, q0, d0, target, hist_constants, etas, substeps
            )
            all_rows.append(
                {
                    "lambda": lam,
                    "branch_key": sol0["branch_key"],
                    "ordering": ordering,
                    "octant": sol0["octant"],
                    "solution_index": int(sol0["index_in_branch"]),
                    "theta23_rad": theta23,
                    "q_baseline": q0,
                    "delta_baseline_rad": d0,
                    "q_shifted": q1,
                    "delta_shifted_rad": d1,
                    "dq": q1 - q0,
                    "ddelta_rad": wrap_delta(d1 - d0),
                    "residual": res,
                    "success": ok,
                    "nfev": nfev,
                    "lambda_truth_model_vs_E2_error": truth_model_error,
                }
            )
    rows_lam1 = [row for row in all_rows if abs(row["lambda"] - 1.0) < 1e-12]
    counts = {}
    for row in rows_lam1:
        counts[row["branch_key"]] = counts.get(row["branch_key"], 0) + 1
    linearity = []
    for idx in range(len(base_solutions)):
        sol0 = base_solutions[idx]
        selected = [
            row
            for row in all_rows
            if row["branch_key"] == sol0["branch_key"]
            and row["solution_index"] == int(sol0["index_in_branch"])
        ]
        selected.sort(key=lambda row: row["lambda"])
        lam_arr = np.array([row["lambda"] for row in selected])
        dq_arr = np.array([row["dq"] for row in selected])
        dd_arr = np.array([row["ddelta_rad"] for row in selected])
        slope_q = float(np.sum(lam_arr * dq_arr) / np.sum(lam_arr ** 2))
        slope_d = float(np.sum(lam_arr * dd_arr) / np.sum(lam_arr ** 2))
        linearity.append(
            {
                "branch_key": sol0["branch_key"],
                "solution_index": int(sol0["index_in_branch"]),
                "dq_over_lambda_slope": slope_q,
                "ddelta_over_lambda_slope": slope_d,
                "max_linearity_residual_q": float(np.max(np.abs(dq_arr - slope_q * lam_arr))),
                "max_linearity_residual_delta": float(np.max(np.abs(dd_arr - slope_d * lam_arr))),
            }
        )
    max_dq = max(abs(row["dq"]) for row in all_rows)
    max_dd = max(abs(row["ddelta_rad"]) for row in all_rows)
    return {
        "scope": (
            "Four-branch degeneracy movement test on the historical witness B "
            "(L=300 km, E=1 GeV, eta_bar=1.2844, sin^2(2theta23)=0.9, q_truth=0.01, "
            "delta_truth=0) with a declared synthetic 20-layer profile keeping the "
            "column mean fixed; target from E2 layered exact, roots solved with "
            "Magnus n=4, separate historical constants config phase 1.27 and matter 1.52e-4."
        ),
        "inputs": {
            "L_km": L,
            "E_GeV": E,
            "eta_bar": eta_bar,
            "synthetic_profile_n_layers": n_layers,
            "synthetic_profile_formula": "eta_j = eta_bar * normalised(1 + 0.35*sin(2*pi*(j+0.5)/n))",
            "synthetic_eta_min": float(base_etas.min()),
            "synthetic_eta_max": float(base_etas.max()),
            "lambdas": lambdas,
            "baseline_probe_error_vs_witness_target": baseline_probe_error,
            "constants_override": {"phase_coeff": 1.27, "matter_coeff_eV2_per_eta_GeV": 1.52e-4},
        },
        "counts_at_lambda_1": counts,
        "max_residual_at_lambda_1": float(max(row["residual"] for row in rows_lam1)),
        "max_lambda_truth_model_vs_E2_error": float(
            max(row["lambda_truth_model_vs_E2_error"] for row in all_rows)
        ),
        "max_abs_dq": float(max_dq),
        "max_abs_ddelta_rad": float(max_dd),
        "max_linearity_residual_q": float(max(item["max_linearity_residual_q"] for item in linearity)),
        "max_linearity_residual_delta": float(max(item["max_linearity_residual_delta"] for item in linearity)),
        "truth_by_lambda": truth_by_lam,
        "rows": all_rows,
        "linearity": linearity,
    }


def write_csv(path, rows, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main():
    start = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = pm.load_config(CONFIG_PATH)
    frozen = check_frozen_config(cfg)
    segments = pm.prem_segments(cfg)
    prem_path = pm.prem_data_path(cfg)
    prem_sha = sha256_file(prem_path)
    if prem_sha != cfg["prem_e2"]["sha256"]:
        raise RuntimeError("PREM SHA mismatch")
    print("frozen config:", json.dumps(frozen, ensure_ascii=False))
    print("PREM sha256:", prem_sha)
    print("computing benchmark grid ...", flush=True)
    benchmark = run_benchmark(cfg, segments)
    print(
        "benchmark: max n=4 vs E2 =",
        f"{benchmark['max_n4_abs_diff_vs_E2_prem_profile']:.3e}",
        "pass E2:",
        benchmark["all_pass_n4_E2_prem_profile_1e-6"],
        "max n=4 vs E1 (constant profiles) =",
        f"{benchmark['max_n4_abs_diff_vs_E1_for_constant_profiles']:.3e}",
        "pass E1:",
        benchmark["all_pass_n4_E1_deltaA_zero_1e-10"],
        "unitarity:",
        f"{benchmark['max_Sn_unitarity_error']:.3e}",
        flush=True,
    )
    print("computing limits ...", flush=True)
    limits = run_limits(cfg, segments)
    print("limits:", json.dumps({k: v for k, v in limits.items() if "P_mue_at" not in k}, ensure_ascii=False))
    print("computing scaling ...", flush=True)
    scaling = run_scaling(cfg)
    print("scaling slopes (synthetic 6400-layer profile):", json.dumps(scaling["slope_fit"], ensure_ascii=False))
    scaling_prem = run_scaling_prem(cfg, segments)
    print("scaling slopes (DUNE PREM diagnostic):", json.dumps(scaling_prem["slope_fit"], ensure_ascii=False))
    print("computing layer convergence ...", flush=True)
    convergence = run_layer_convergence(cfg, segments)
    print("layer convergence:", json.dumps({
        exp: {"full": data["adjacent_max_abs_full_grid"], "11pt": data["adjacent_max_abs_11_point_subset"]}
        for exp, data in convergence.items()
    }, ensure_ascii=False))
    print("computing four-branch degeneracy shift ...", flush=True)
    degeneracy = run_degeneracy_shift(cfg)
    print(
        "degeneracy: counts",
        degeneracy["counts_at_lambda_1"],
        "max residual lam=1",
        f"{degeneracy['max_residual_at_lambda_1']:.3e}",
        "max truth n4 vs E2",
        f"{degeneracy['max_lambda_truth_model_vs_E2_error']:.3e}",
        "max |dq|",
        f"{degeneracy['max_abs_dq']:.3e}",
        "max |ddelta|",
        f"{degeneracy['max_abs_ddelta_rad']:.3e}",
        flush=True,
    )
    elapsed = time.time() - start
    results = {
        "schema": "hepb-lane5-direction-a-theory-validation-v1",
        "frozen_config": frozen,
        "prem_sha256": prem_sha,
        "prem_data_path": str(prem_path.relative_to(pm.REPO_ROOT)),
        "benchmark": benchmark,
        "limits": limits,
        "scaling_lambda": scaling,
        "scaling_lambda_dune_prem_diagnostic": scaling_prem,
        "prem_layer_convergence": convergence,
        "degeneracy_shift": degeneracy,
        "elapsed_seconds": elapsed,
    }
    (RESULTS_DIR / "lane5_theory_validation.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    write_csv(RESULTS_DIR / "benchmark_summary.csv", benchmark["rows"])
    write_csv(RESULTS_DIR / "scaling_n1_4.csv", scaling["rows"])
    conv_rows = []
    for exp_name, data in convergence.items():
        for pair, val in data["adjacent_max_abs_full_grid"].items():
            conv_rows.append(
                {
                    "experiment": exp_name,
                    "layer_pair": pair,
                    "max_abs_full_grid": val,
                    "max_abs_11_point_subset": data["adjacent_max_abs_11_point_subset"][pair],
                }
            )
    write_csv(RESULTS_DIR / "layer_convergence.csv", conv_rows)
    write_csv(RESULTS_DIR / "degeneracy_shift_rows.csv", degeneracy["rows"])
    print(f"done in {elapsed:.2f} s; results in {RESULTS_DIR.relative_to(pm.REPO_ROOT)}", flush=True)
    if not benchmark["all_pass_n4_E2_prem_profile_1e-6"]:
        raise SystemExit("FAIL: n=4 does not meet E2 tolerance 1e-6 on PREM profile")


if __name__ == "__main__":
    main()
