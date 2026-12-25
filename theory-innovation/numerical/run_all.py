import copy
import csv
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

import degeneracy_shift
import magnus_core as mc

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
ORDERS = [1, 2, 3, 4]
CHANNELS = [(a, b) for a in range(3) for b in range(3)]


def sha256_path(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def e1_batch(L_km, E_grid, params, cfg, eta, anti=False):
    theta12, theta13, theta23, delta = mc.angles_from_params(params)
    U = mc.pmns_matrix(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    masses = np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]])
    M0 = V @ masses @ V.conj().T
    E = np.asarray(E_grid, dtype=float)
    H = np.broadcast_to(M0, (E.size, 3, 3)).copy()
    H[:, 0, 0] += (
        cfg["constants"]["matter_coeff_eV2_per_eta_GeV"]
        * eta
        * E
        * (-1.0 if anti else 1.0)
    )
    vals, W = np.linalg.eigh(H)
    kappa = 2.0 * cfg["constants"]["phase_coeff"] * L_km / E
    phases = np.exp(-1j * kappa[:, None] * vals)
    return (W * phases[:, None, :]) @ W.conj().swapaxes(-1, -2)


def max_abs_point(arr):
    idx = np.unravel_index(int(np.argmax(arr)), arr.shape)
    return float(arr[idx]), idx


def error_stats(P_approx, P_ref, ref_label, E_grid, ordering, anti):
    diff = np.abs(P_approx - P_ref)
    our_idx = np.unravel_index(int(np.argmax(diff)), diff.shape)
    mx = float(diff[our_idx])
    nE = E_grid.size
    # diff has shape (nE,3,3)
    e_idx = int(our_idx[0])
    # For batch results we compare full (nE,3,3) arrays.
    rel_floor = diff / np.maximum(P_ref, 1.0e-12)
    rel1 = np.where(P_ref >= 1.0e-3, rel_floor, 0.0)
    rel2 = np.where(P_ref >= 1.0e-2, rel_floor, 0.0)
    return {
        "reference": ref_label,
        "max_abs_diff": mx,
        "worst_E_GeV": float(E_grid[our_idx[0]]),
        "worst_final_index": int(our_idx[1]),
        "worst_initial_index": int(our_idx[2]),
        "P_approx_at_max": float(P_approx[our_idx]),
        "P_ref_at_max": float(P_ref[our_idx]),
        "max_rel_floor_1e-12": float(np.max(rel_floor)),
        "max_rel_P_ref_ge_1e-3": float(np.max(rel1)),
        "max_rel_P_ref_ge_1e-2": float(np.max(rel2)),
        "ordering": ordering,
        "anti": bool(anti),
    }


def run_benchmarks(cfg, prem):
    experiments = {}
    all_pass_e1_constant = True
    all_pass_e2 = True
    max_unitarity_error = 0.0
    max_antihermitian_error = 0.0
    summary_rows = []
    for exp_name, exp in cfg["experiments"].items():
        L = float(exp["L_km"])
        E_grid = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), int(exp["n_points"]))
        profile = mc.profile_layers(L, cfg, prem=prem)
        etas = profile["etas"]
        eta_bar = profile["eta_bar"]
        exp_out = {
            "L_km": L,
            "E_min_GeV": float(E_grid[0]),
            "E_max_GeV": float(E_grid[-1]),
            "n_energy": int(E_grid.size),
            "eta_bar": eta_bar,
            "eta_min": float(np.min(etas)),
            "eta_max": float(np.max(etas)),
            "profile_n_layers": profile["n_layers"],
            "orderings": {},
        }
        # layer doubling check between declared convergence-check levels
        n_check_low, n_check_high = cfg["prem_e2"]["layer_convergence_check"]
        n_half = int(n_check_low)
        prof_half = mc.profile_layers(L, cfg, prec_layer_count=n_half, prem=prem)
        if int(n_check_high) != int(cfg["prem_e2"]["n_layers"]):
            raise RuntimeError("layer convergence upper level must equal frozen n_layers")
        params0 = cfg["fit"]["ordering_parameters"]["NO"]
        S_half = mc.e2_propagator_layers(L, E_grid, params0, cfg, prof_half["etas"], anti=False)
        S_full = mc.e2_propagator_layers(L, E_grid, params0, cfg, etas, anti=False)
        layer_conv = {
            "n_layers_half": n_half,
            "n_layers_full": int(cfg["prem_e2"]["n_layers"]),
            "max_abs_prob_diff": float(np.max(np.abs(np.abs(S_half) ** 2 - np.abs(S_full) ** 2))),
        }
        exp_out["layer_convergence"] = layer_conv
        profile_nonconstant = bool(np.max(etas) - np.min(etas) > 1.0e-12)
        exp_out["profile_nonconstant"] = profile_nonconstant
        params_probe = cfg["fit"]["ordering_parameters"]["NO"]
        E1_probe = e1_batch(L, E_grid, params_probe, cfg, eta_bar, anti=False)
        E2_probe = mc.e2_propagator_layers(L, E_grid, params_probe, cfg, etas, anti=False)
        exp_out["E1_constant_vs_E2_profile_max_abs"] = float(
            np.max(np.abs(np.abs(E1_probe) ** 2 - np.abs(E2_probe) ** 2))
        )
        for ordering in ("NO", "IO"):
            params = cfg["fit"]["ordering_parameters"][ordering]
            order_out = {}
            for anti in (False, True):
                mode = "nubar" if anti else "nu"
                E1 = e1_batch(L, E_grid, params, cfg, eta_bar, anti=anti)
                E2 = mc.e2_propagator_layers(L, E_grid, params, cfg, etas, anti=anti)
                magnus = mc.magnus_terms(L, E_grid, params, cfg, profile, anti=anti)
                P1 = np.abs(E1) ** 2
                P2 = np.abs(E2) ** 2
                order_results = {}
                for n in ORDERS:
                    Sn, anti_err = mc.propagator_from_magnus(magnus, n, L, E_grid, cfg)
                    Pn = np.abs(Sn) ** 2
                    unitary = float(np.max(np.abs(Sn.conj().swapaxes(-1, -2) @ Sn - np.eye(3))))
                    col_sum = float(np.max(np.abs(Pn.sum(axis=1) - 1.0)))
                    row_sum = float(np.max(np.abs(Pn.sum(axis=2) - 1.0)))
                    out_e1 = error_stats(Pn, P1, "E1_constant_exact", E_grid, ordering, anti)
                    out_e2 = error_stats(Pn, P2, "E2_PREM_layered", E_grid, ordering, anti)
                    # per-channel max vs each reference
                    chan_e1 = {}
                    chan_e2 = {}
                    for alpha, beta in CHANNELS:
                        chan_e1[f"{alpha}{beta}"] = float(
                            np.max(np.abs(Pn[:, alpha, beta] - P1[:, alpha, beta]))
                        )
                        chan_e2[f"{alpha}{beta}"] = float(
                            np.max(np.abs(Pn[:, alpha, beta] - P2[:, alpha, beta]))
                        )
                    max_unitarity_error = max(max_unitarity_error, unitary)
                    max_antihermitian_error = max(max_antihermitian_error, anti_err)
                    order_results[n] = {
                        "vs_E1": out_e1,
                        "vs_E2": out_e2,
                        "unitarity_error": unitary,
                        "column_sum_error": col_sum,
                        "row_sum_error": row_sum,
                        "omega_antihermitian_error": anti_err,
                        "per_channel_max_abs_vs_E1": chan_e1,
                        "per_channel_max_abs_vs_E2": chan_e2,
                    }
                    summary_rows.append(
                        {
                            "experiment": exp_name,
                            "ordering": ordering,
                            "mode": mode,
                            "order_n": n,
                            "max_abs_vs_E1": out_e1["max_abs_diff"],
                            "max_abs_vs_E2": out_e2["max_abs_diff"],
                            "worst_E_vs_E2": out_e2["worst_E_GeV"],
                            "unitarity_error": unitary,
                            "max_rel_vs_E2_P_ge_1e-3": out_e2["max_rel_P_ref_ge_1e-3"],
                            "max_rel_vs_E2_P_ge_1e-2": out_e2["max_rel_P_ref_ge_1e-2"],
                        }
                    )
                order_out[mode] = order_results
                if order_results[4]["vs_E1"]["max_abs_diff"] > 1.0e-10 and not profile_nonconstant:
                    all_pass_e1_constant = False
                if order_results[4]["vs_E2"]["max_abs_diff"] > 1.0e-6:
                    all_pass_e2 = False
            exp_out["orderings"][ordering] = order_out
        experiments[exp_name] = exp_out
    return {
        "experiments": experiments,
        "all_pass_n4_E2_prem_profile_1e-6": bool(all_pass_e2),
        "all_pass_n4_E1_deltaA_zero_1e-10": bool(all_pass_e1_constant),
        "max_Sn_unitarity_error": max_unitarity_error,
        "max_omega_antihermitian_error": max_antihermitian_error,
        "summary_rows": summary_rows,
    }


def run_scaling(cfg, prem):
    exp = cfg["experiments"]["DUNE"]
    L = float(exp["L_km"])
    E_grid = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), 19)
    profile = mc.profile_layers(L, cfg, prem=prem)
    params = cfg["fit"]["ordering_parameters"]["NO"]
    magnus = mc.magnus_terms(L, E_grid, params, cfg, profile, anti=False)
    lam_list = list(cfg["magnus"]["lambda_scaling"])
    rows = []
    for lam in lam_list:
        E2s = mc.e2_propagator_profile(L, E_grid, params, cfg, profile, anti=False, scale=lam)
        P2s = np.abs(E2s) ** 2
        for n in ORDERS:
            Sn, _ = mc.propagator_from_magnus(magnus, n, L, E_grid, cfg, scale=lam)
            Pn = np.abs(Sn) ** 2
            mx = float(np.max(np.abs(Pn - P2s)))
            rows.append(
                {
                    "lambda": float(lam),
                    "order_n": int(n),
                    "max_abs_diff_vs_E2_scaled": mx,
                }
            )
    slopes = {}
    lambda_fit_min = float(cfg["magnus"].get("lambda_fit_min", 0.0))
    for n in ORDERS:
        xs = np.array([row["lambda"] for row in rows if row["order_n"] == n])
        ys = np.array([row["max_abs_diff_vs_E2_scaled"] for row in rows if row["order_n"] == n])
        mask = (xs >= lambda_fit_min) & (ys > 1.0e-12)
        if np.sum(mask) >= 2:
            slope, intercept = np.polyfit(np.log(xs[mask]), np.log(ys[mask]), 1)
            slopes[n] = {
                "slope": float(slope),
                "expected": n + 1,
                "n_points_fit": int(np.sum(mask)),
                "lambda_fit_min": lambda_fit_min,
            }
        else:
            slopes[n] = {
                "slope": None,
                "expected": n + 1,
                "n_points_fit": int(np.sum(mask)),
                "lambda_fit_min": lambda_fit_min,
            }
    return {"L_km": L, "energies_GeV": E_grid.tolist(), "rows": rows, "slope_fit": slopes}


def run_limits(cfg, prem):
    exp = cfg["experiments"]["DUNE"]
    L = float(exp["L_km"])
    E_test = np.array([1.0, 2.5, 4.0])
    profile = mc.profile_layers(L, cfg, prem=prem)
    params_no = cfg["fit"]["ordering_parameters"]["NO"]
    out = {}
    # deltaA = 0: constant layers equal average; Magnus n=4 vs E1
    const_profile = {
        "n_layers": profile["n_layers"],
        "etas": np.full(profile["n_layers"], profile["eta_bar"]),
        "eta_bar": profile["eta_bar"],
    }
    magnus_c = mc.magnus_terms(L, E_test, params_no, cfg, const_profile, anti=False)
    Sn_c, _ = mc.propagator_from_magnus(magnus_c, 4, L, E_test, cfg)
    E1_c = e1_batch(L, E_test, params_no, cfg, profile["eta_bar"], anti=False)
    out["deltaA_zero_magnus_n4_vs_E1_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_c) ** 2 - np.abs(E1_c) ** 2))
    )
    out["deltaA_zero_omega_max_abs"] = float(np.max(np.abs(magnus_c["Omega"])))
    # A -> 0: set matter coeff to zero (new profile identically zero)
    cfg_vac = copy.deepcopy(cfg)
    cfg_vac["constants"]["matter_coeff_eV2_per_eta_GeV"] = 0.0
    magnus_v = mc.magnus_terms(L, E_test, params_no, cfg_vac, profile, anti=False)
    Sn_v, _ = mc.propagator_from_magnus(magnus_v, 4, L, E_test, cfg_vac)
    E1_v = e1_batch(L, E_test, params_no, cfg_vac, profile["eta_bar"], anti=False)
    out["A_zero_magnus_n4_vs_E1_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_v) ** 2 - np.abs(E1_v) ** 2))
    )
    # alpha -> 0: dm21 = 0 in both setup and references
    p_alpha0 = copy.deepcopy(params_no)
    p_alpha0["dm21_eV2"] = 0.0
    magnus_a = mc.magnus_terms(L, E_test, p_alpha0, cfg, profile, anti=False)
    Sn_a, _ = mc.propagator_from_magnus(magnus_a, 4, L, E_test, cfg)
    E1_a = e1_batch(L, E_test, p_alpha0, cfg, profile["eta_bar"], anti=False)
    E2_a = mc.e2_propagator_layers(L, E_test, p_alpha0, cfg, profile["etas"], anti=False)
    out["alpha_zero_n4_vs_E1_constant_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_a) ** 2 - np.abs(E1_a) ** 2))
    )
    out["alpha_zero_n4_vs_E2_profile_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_a) ** 2 - np.abs(E2_a) ** 2))
    )
    # s13 -> 0
    p_s13_0 = copy.deepcopy(params_no)
    p_s13_0["sin2_theta13"] = 0.0
    magnus_s = mc.magnus_terms(L, E_test, p_s13_0, cfg, profile, anti=False)
    Sn_s, _ = mc.propagator_from_magnus(magnus_s, 4, L, E_test, cfg)
    E1_s = e1_batch(L, E_test, p_s13_0, cfg, profile["eta_bar"], anti=False)
    E2_s = mc.e2_propagator_layers(L, E_test, p_s13_0, cfg, profile["etas"], anti=False)
    out["s13_zero_n4_vs_E1_constant_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_s) ** 2 - np.abs(E1_s) ** 2))
    )
    out["s13_zero_n4_vs_E2_profile_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_s) ** 2 - np.abs(E2_s) ** 2))
    )
    out["s13_zero_P_mue_max"] = float(np.max(np.abs(Sn_s)[:, 0, 1] ** 2))
    # L -> 0 (use tiny L to avoid profile/zero division in depth)
    L_tiny = 1.0e-6
    prof_tiny = mc.profile_layers(L_tiny, cfg, prem=prem)
    magnus_l = mc.magnus_terms(L_tiny, E_test, params_no, cfg, prof_tiny, anti=False)
    Sn_l, _ = mc.propagator_from_magnus(magnus_l, 4, L_tiny, E_test, cfg)
    E1_l = e1_batch(L_tiny, E_test, params_no, cfg, prof_tiny["eta_bar"], anti=False)
    out["L_tiny_1e-6_magnus_max_abs_from_identity"] = float(
        np.max(np.abs(Sn_l - np.eye(3)))
    )
    out["L_tiny_1e-6_vs_E1_max_abs"] = float(
        np.max(np.abs(np.abs(Sn_l) ** 2 - np.abs(E1_l) ** 2))
    )
    # anti mapping: E2 anti equals explicit U* and -A; check unitarity/sums
    E2_anti = mc.e2_propagator_layers(L, E_test, params_no, cfg, profile["etas"], anti=True)
    out["anti_unitarity_error"] = float(
        np.max(np.abs(E2_anti.conj().swapaxes(-1, -2) @ E2_anti - np.eye(3)))
    )
    out["anti_probability_sum_error"] = float(
        np.max(np.abs((np.abs(E2_anti) ** 2).sum(axis=1) - 1.0))
    )
    # vacuum/constant density E1/E2 consistency
    out["E1_vs_E2_T2HK_constant"] = {}
    t2 = cfg["experiments"]["T2HK"]
    prof_t2 = mc.profile_layers(float(t2["L_km"]), cfg, prem=prem)
    E_t2 = np.linspace(float(t2["E_min_GeV"]), float(t2["E_max_GeV"]), 7)
    S1t = e1_batch(float(t2["L_km"]), E_t2, params_no, cfg, prof_t2["eta_bar"])
    S2t = mc.e2_propagator_layers(float(t2["L_km"]), E_t2, params_no, cfg, prof_t2["etas"])
    out["E1_vs_E2_T2HK_constant_max_abs"] = float(
        np.max(np.abs(np.abs(S1t) ** 2 - np.abs(S2t) ** 2))
    )
    return out


def run_prem_convergence(cfg, prem):
    rows = []
    levels = [int(x) for x in cfg["prem_e2"].get("layer_convergence_levels", cfg["prem_e2"]["layer_convergence_check"])]
    for exp_name, exp in cfg["experiments"].items():
        L = float(exp["L_km"])
        spot_points = 11
        full_points = int(exp["n_points"])
        E_spot = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), spot_points)
        E_full = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), full_points)
        params = cfg["fit"]["ordering_parameters"]["NO"]
        profiles = {}
        probs_spot = {}
        probs_full = {}
        for n in levels:
            prof = mc.profile_layers(L, cfg, prec_layer_count=n, prem=prem)
            S_spot = mc.e2_propagator_layers(L, E_spot, params, cfg, prof["etas"], anti=False)
            S_full = mc.e2_propagator_layers(L, E_full, params, cfg, prof["etas"], anti=False)
            profiles[n] = prof
            probs_spot[n] = np.abs(S_spot) ** 2
            probs_full[n] = np.abs(S_full) ** 2
        adj_spot = {}
        adj_full = {}
        for a, b in zip(levels[:-1], levels[1:]):
            adj_spot[f"{a}_vs_{b}"] = float(np.max(np.abs(probs_spot[a] - probs_spot[b])))
            adj_full[f"{a}_vs_{b}"] = float(np.max(np.abs(probs_full[a] - probs_full[b])))
        highest = levels[-1]
        rows.append(
            {
                "experiment": exp_name,
                "L_km": L,
                "levels": levels,
                "spot_grid_points": spot_points,
                "benchmark_grid_points": full_points,
                "spot_adjacent_max_abs": adj_spot,
                "benchmark_grid_adjacent_max_abs": adj_full,
                "eta_bar_by_level": {str(n): profiles[n]["eta_bar"] for n in levels},
                "eta_spread_highest": float(
                    np.max(profiles[highest]["etas"]) - np.min(profiles[highest]["etas"])
                ),
            }
        )
    return rows


def main():
    start = time.perf_counter()
    RESULTS.mkdir(parents=True, exist_ok=True)
    cfg = mc.load_config()
    prem = mc.load_prem_model()
    prem_path = Path(__file__).resolve().parents[2] / "numerical" / "data" / Path(cfg["prem_e2"]["data_path"]).name
    prem_sha = sha256_path(prem_path)
    if prem_sha != cfg["prem_e2"]["sha256"]:
        raise RuntimeError(f"PREM SHA mismatch: {prem_sha} != {cfg['prem_e2']['sha256']}")
    print('::orx:: {"phase":"e1_e2_benchmark"}', flush=True)
    bench = run_benchmarks(cfg, prem)
    print('::orx:: {"phase":"limits"}', flush=True)
    limits = run_limits(cfg, prem)
    print('::orx:: {"phase":"scaling"}', flush=True)
    scaling = run_scaling(cfg, prem)
    print('::orx:: {"phase":"prem_convergence"}', flush=True)
    prem_conv = run_prem_convergence(cfg, prem)
    print('::orx:: {"phase":"degeneracy_shift"}', flush=True)
    deg = degeneracy_shift.run_degeneracy_shift(cfg)
    c_csv = RESULTS / "benchmark_summary.csv"
    rows = bench.pop("summary_rows")
    with c_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    s_csv = RESULTS / "scaling_n1_4.csv"
    with s_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(scaling["rows"][0].keys()))
        writer.writeheader()
        for row in scaling["rows"]:
            writer.writerow(row)
    record = {
        "config": cfg,
        "prem_data_sha256": prem_sha,
        "prem_data_path": str(prem_path),
        "benchmark": bench,
        "limits": limits,
        "scaling_lambda": scaling,
        "prem_layer_convergence": prem_conv,
        "degeneracy_shift": deg,
        "elapsed_seconds": float(time.perf_counter() - start),
    }
    out = RESULTS / "lane5_numerical_results.json"
    out.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")
    best = {}
    for exp_name, exp in bench["experiments"].items():
        for ordering, od in exp["orderings"].items():
            for mode, md in od.items():
                best[f"{exp_name}_{ordering}_{mode}"] = {
                    "n4_vs_E1": md[4]["vs_E1"]["max_abs_diff"],
                    "n4_vs_E2": md[4]["vs_E2"]["max_abs_diff"],
                }
    print("all_pass_n4_E2_prem_profile_1e-6:", bench["all_pass_n4_E2_prem_profile_1e-6"])
    print("all_pass_n4_E1_deltaA_zero_1e-10:", bench["all_pass_n4_E1_deltaA_zero_1e-10"])
    print("max_Sn_unitarity_error:", bench["max_Sn_unitarity_error"])
    for k, v in best.items():
        print(k, "E1=%.3e E2=%.3e" % (v["n4_vs_E1"], v["n4_vs_E2"]))
    print("limits:", json.dumps(limits, ensure_ascii=False))
    print("layer convergence:", json.dumps(prem_conv, ensure_ascii=False))
    print("scaling slopes:", json.dumps(scaling["slope_fit"], ensure_ascii=False))
    print("degeneracy counts at lambda=1:", deg["counts_at_lambda_1"])
    print("degeneracy max residual at lambda=1:", deg["max_residual_at_lambda_1"])
    print("degeneracy truth model vs E2 error:", deg["max_lambda_truth_model_vs_E2_error"])
    print("degeneracy linearity:", json.dumps(deg["linearity"], ensure_ascii=False))
    print("saved:", out, c_csv, s_csv)
    return record


if __name__ == "__main__":
    main()
