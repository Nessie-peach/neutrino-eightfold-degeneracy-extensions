from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

import independent_magnus as im

HERE = Path(__file__).resolve().parent

FROZEN = {
    "fit_source": "arXiv:2612.27390v1 Table 2, with ATM-IC23",
    "phase_constant": 1.267,
    "matter_constant": 1.52e-4,
    "ye": 0.5,
    "n_layers": 6400,
    "layer_convergence": [3200, 6400],
    "gauss_order": 4,
    "primary_order": 4,
    "orders": [1, 2, 3, 4],
    "lambda_scaling": [0.05, 0.1, 0.2, 0.4, 0.8, 1.0],
    "experiments": {
        "DUNE": {"L_km": 1300.0, "E_min_GeV": 0.5, "E_max_GeV": 5.0, "n_points": 91},
        "T2HK": {"L_km": 295.0, "E_min_GeV": 0.1, "E_max_GeV": 1.5, "n_points": 71},
        "JUNO": {"L_km": 52.5, "E_min_GeV": 0.002, "E_max_GeV": 0.008, "n_points": 61},
    },
    "tolerances": {
        "deltaA_zero_E1": 1e-10,
        "n4_E2": 1e-6,
        "unitarity": 1e-12,
    },
}

PARAMS = {
    "NO": {
        "phase_constant": 1.267,
        "matter_constant": 1.52e-4,
        "dm21_eV2": 7.451e-5,
        "abs_dm31_eV2": 2.514e-3,
        "sin2_theta12": 0.3039,
        "sin2_theta23": 0.480,
        "sin2_theta13": 0.02240,
        "delta_cp_rad": math.radians(207.0),
    },
    "IO": {
        "phase_constant": 1.267,
        "matter_constant": 1.52e-4,
        "dm21_eV2": 7.438e-5,
        "abs_dm31_eV2": 2.45162e-3,
        "sin2_theta12": 0.3034,
        "sin2_theta23": 0.553,
        "sin2_theta13": 0.02245,
        "delta_cp_rad": math.radians(287.0),
    },
}

CHANNELS = [(a, b) for a in range(3) for b in range(3)]


def probability(unitary):
    return np.abs(unitary) ** 2


def error_stats(P_approx, P_ref, energies):
    diff = np.abs(P_approx - P_ref)
    idx = np.unravel_index(int(np.argmax(diff)), diff.shape)
    max_abs = float(diff[idx])
    floor_mask = P_ref > 1e-12
    rel_floor = float(np.max(diff[floor_mask] / P_ref[floor_mask])) if np.any(floor_mask) else None
    masks = {}
    for key, floor in (("ge_1e-3", 1e-3), ("ge_1e-2", 1e-2)):
        mask = P_ref >= floor
        masks[key] = (
            float(np.max(diff[mask] / P_ref[mask])) if np.any(mask) else None
        )
    return {
        "max_abs_diff": max_abs,
        "worst_E_GeV": float(energies[idx[0]]),
        "worst_final_index": int(idx[1]),
        "worst_initial_index": int(idx[2]),
        "P_approx_at_max": float(P_approx[idx]),
        "P_ref_at_max": float(P_ref[idx]),
        "max_rel_floor_1e-12": rel_floor,
        "max_rel_P_ge_1e-3": masks["ge_1e-3"],
        "max_rel_P_ge_1e-2": masks["ge_1e-2"],
    }


def unitary_metrics(S):
    P = probability(S)
    return {
        "unitarity_error": float(np.max(np.abs(S.conj().swapaxes(-1, -2) @ S - np.eye(3)))),
        "row_sum_error": float(np.max(np.abs(P.sum(axis=2) - 1.0))),
        "column_sum_error": float(np.max(np.abs(P.sum(axis=1) - 1.0))),
        "probability_min": float(np.min(P)),
        "probability_max": float(np.max(P)),
    }


def run_experiment(name, segments):
    cfg = FROZEN["experiments"][name]
    L = cfg["L_km"]
    E_grid = np.linspace(cfg["E_min_GeV"], cfg["E_max_GeV"], cfg["n_points"])
    etas, widths = im.prem_layers(L, FROZEN["n_layers"], FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"])
    etas_half, widths_half = im.prem_layers(
        L, FROZEN["layer_convergence"][0], FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"]
    )
    eta_bar = float(np.sum(etas * widths))
    spread = float(np.max(etas) - np.min(etas))
    constant_profile = spread < 1e-12
    out = {
        "L_km": L,
        "E_grid_GeV": E_grid.tolist(),
        "eta_bar": eta_bar,
        "eta_min": float(np.min(etas)),
        "eta_max": float(np.max(etas)),
        "profile_spread": spread,
        "constant_profile": constant_profile,
        "n_layers": FROZEN["n_layers"],
        "orderings": {},
    }
    # layer doubling check on NO nu only (as specified convergence check)
    params_no = PARAMS["NO"]
    S_half = im.exact_layered_unitary(params_no, L, 1.0, etas_half, widths_half, 1, False)
    S_full = im.exact_layered_unitary(params_no, L, 1.0, etas, widths, 1, False)
    out["layer_convergence_single_point_NO_nu_E1GeV"] = float(
        np.max(np.abs(probability(S_half) - probability(S_full)))
    )
    for ordering in ("NO", "IO"):
        params = PARAMS[ordering]
        order_sign = 1 if ordering == "NO" else -1
        order_out = {}
        for anti in (False, True):
            mode = "nubar" if anti else "nu"
            # E1 at eta_bar for all energies
            E1 = np.stack(
                [im.exact_constant_density_unitary(params, L, float(e), eta_bar, order_sign, anti) for e in E_grid]
            )
            # E2 layered all energies
            E2 = np.stack(
                [
                    im.exact_layered_unitary(params, L, float(e), etas, widths, order_sign, anti)
                    for e in E_grid
                ]
            )
            P1 = probability(E1)
            P2 = probability(E2)
            mode_out = {"e1_vs_e2_profile_effect": error_stats(P1, P2, E_grid)}
            if constant_profile:
                # delta A = 0 mathematically; verify one sample E and use E1 as the n=4 result
                sample_e = float(E_grid[len(E_grid) // 2])
                res_sample, _ = im.magnus_expansion_layered(
                    params, L, sample_e, etas, widths, order_sign, anti, nmax=4, substeps=1
                )
                sample_err = float(
                    np.max(
                        np.abs(
                            probability(res_sample[4])
                            - probability(
                                im.exact_layered_unitary(params, L, sample_e, etas, widths, order_sign, anti)
                            )
                        )
                    )
                )
                Sn_all = E1
                mode_out["sample_magnus_check"] = {
                    "E_GeV": sample_e,
                    "max_abs_diff_vs_E2": sample_err,
                }
            else:
                Sn_list = []
                for e in E_grid:
                    res, _ = im.magnus_expansion_layered(
                        params, L, float(e), etas, widths, order_sign, anti, nmax=4, substeps=1
                    )
                    Sn_list.append(res[4])
                Sn_all = np.stack(Sn_list)
                mode_out["sample_magnus_check"] = None
            P4 = probability(Sn_all)
            metrics = unitary_metrics(Sn_all)
            mode_out.update(
                {
                    "n4_vs_E1_constant": error_stats(P4, P1, E_grid),
                    "n4_vs_E2_profile": error_stats(P4, P2, E_grid),
                    "per_channel_max_abs_vs_E2": {
                        f"{a}{b}": float(np.max(np.abs(P4[:, a, b] - P2[:, a, b])))
                        for a, b in CHANNELS
                    },
                    "unitarity_metrics": metrics,
                }
            )
            order_out[mode] = mode_out
        out["orderings"][ordering] = order_out
    return out


def run_limits(segments):
    L = 1300.0
    E_test = np.array([1.0, 2.5, 4.0])
    etas, widths = im.prem_layers(L, FROZEN["n_layers"], FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"])
    eta_bar = float(np.sum(etas * widths))
    params_no = PARAMS["NO"]
    out = {}
    # deltaA=0: constant profile
    const_etas = np.full_like(etas, eta_bar)
    res_c = [im.magnus_expansion_layered(params_no, L, float(e), const_etas, widths, 1, False, nmax=4, substeps=1)[0][4] for e in E_test]
    E1_c = np.stack([im.exact_constant_density_unitary(params_no, L, float(e), eta_bar, 1, False) for e in E_test])
    out["deltaA_zero_n4_vs_E1_max_abs"] = float(np.max(np.abs(probability(np.stack(res_c)) - probability(E1_c))))
    # A=0 vacuum via matter_constant 0
    params_vac = dict(params_no)
    params_vac["matter_constant"] = 0.0
    res_v = [im.magnus_expansion_layered(params_vac, L, float(e), etas, widths, 1, False, nmax=4, substeps=1)[0][4] for e in E_test]
    E1_v = np.stack([im.exact_constant_density_unitary(params_vac, L, float(e), eta_bar, 1, False) for e in E_test])
    out["A_zero_n4_vs_E1_max_abs"] = float(np.max(np.abs(probability(np.stack(res_v)) - probability(E1_v))))
    # alpha -> 0
    params_a = dict(params_no)
    params_a["dm21_eV2"] = 0.0
    res_a = [im.magnus_expansion_layered(params_a, L, float(e), etas, widths, 1, False, nmax=4, substeps=1)[0][4] for e in E_test]
    E1_a = np.stack([im.exact_constant_density_unitary(params_a, L, float(e), eta_bar, 1, False) for e in E_test])
    E2_a = np.stack([im.exact_layered_unitary(params_a, L, float(e), etas, widths, 1, False) for e in E_test])
    out["alpha_zero_n4_vs_E1_max_abs"] = float(np.max(np.abs(probability(np.stack(res_a)) - probability(E1_a))))
    out["alpha_zero_n4_vs_E2_max_abs"] = float(np.max(np.abs(probability(np.stack(res_a)) - probability(E2_a))))
    # s13 -> 0
    params_s = dict(params_no)
    params_s["sin2_theta13"] = 0.0
    res_s = [im.magnus_expansion_layered(params_s, L, float(e), etas, widths, 1, False, nmax=4, substeps=1)[0][4] for e in E_test]
    E1_s = np.stack([im.exact_constant_density_unitary(params_s, L, float(e), eta_bar, 1, False) for e in E_test])
    E2_s = np.stack([im.exact_layered_unitary(params_s, L, float(e), etas, widths, 1, False) for e in E_test])
    out["s13_zero_n4_vs_E1_max_abs"] = float(np.max(np.abs(probability(np.stack(res_s)) - probability(E1_s))))
    out["s13_zero_n4_vs_E2_max_abs"] = float(np.max(np.abs(probability(np.stack(res_s)) - probability(E2_s))))
    out["s13_zero_P_mue_max"] = float(np.max(probability(np.stack(res_s))[:, 0, 1]))
    # L -> 0 tiny
    L_tiny = 1e-6
    etas_t, widths_t = im.prem_layers(L_tiny, FROZEN["n_layers"], FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"])
    res_l = [im.magnus_expansion_layered(params_no, L_tiny, float(e), etas_t, widths_t, 1, False, nmax=4, substeps=1)[0][4] for e in E_test]
    S_l = np.stack(res_l)
    out["L_tiny_1e-6_max_abs_from_identity"] = float(np.max(np.abs(S_l - np.eye(3))))
    # anti mapping check via direct E2 anti and U* relation at constant layer: check probability sums
    params_io = PARAMS["IO"]
    S_anti = np.stack([im.exact_layered_unitary(params_no, L, float(e), etas, widths, 1, True) for e in E_test])
    out["anti_unitarity_error"] = float(
        np.max(np.abs(S_anti.conj().swapaxes(-1, -2) @ S_anti - np.eye(3)))
    )
    P_anti = probability(S_anti)
    out["anti_probability_row_sum_error"] = float(np.max(np.abs(P_anti.sum(axis=2) - 1.0)))
    out["anti_probability_col_sum_error"] = float(np.max(np.abs(P_anti.sum(axis=1) - 1.0)))
    return out


def run_scaling(segments):
    L = 1300.0
    E_grid = np.linspace(0.5, 5.0, 19)
    etas, widths = im.prem_layers(L, FROZEN["n_layers"], FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"])
    eta_bar = float(np.sum(etas * widths))
    params = PARAMS["NO"]
    rows = []
    for lam in FROZEN["lambda_scaling"]:
        scaled = eta_bar + lam * (etas - eta_bar)
        S_ref = np.stack([im.exact_layered_unitary(params, L, float(e), scaled, widths, 1, False) for e in E_grid])
        P_ref = probability(S_ref)
        # compute magnus terms once per energy for scaled profile
        terms = []
        for e in E_grid:
            _, omegas = im.magnus_expansion_layered(params, L, float(e), scaled, widths, 1, False, nmax=4, substeps=1)
            # reconstruct W/lambda/kappa/base and eigenvectors for propagator
            u = im.vacuum_hamiltonian(params, 1, anti=False)
            kappa = 2.0 * params["phase_constant"] * L / float(e)
            a_layers = params["matter_constant"] * float(e) * scaled
            a_bar = float(np.sum(a_layers * widths))
            h_bar = u + np.diag([a_bar, 0.0, 0.0])
            vals, vecs = np.linalg.eigh(h_bar)
            base = (vecs * np.exp(-1j * kappa * vals)) @ vecs.conj().T
            terms.append((omegas, base, vecs, vals, kappa))
        for n in FROZEN["orders"]:
            Sn_list = []
            for omegas, base, vecs, vals, kappa in terms:
                acc = np.sum(omegas[:n], axis=0)
                Sn_list.append(base @ (vecs @ expm(acc) @ vecs.conj().T))
            Pn = probability(np.stack(Sn_list))
            rows.append({"lambda": lam, "order_n": n, "max_abs_diff_vs_E2_scaled": float(np.max(np.abs(Pn - P_ref)))})
    slopes = {}
    for n in FROZEN["orders"]:
        xs = np.array([r["lambda"] for r in rows if r["order_n"] == n])
        ys = np.array([r["max_abs_diff_vs_E2_scaled"] for r in rows if r["order_n"] == n])
        mask = xs >= 0.8
        slopes[str(n)] = {
            "slope": float(np.polyfit(np.log(xs[mask]), np.log(ys[mask]), 1)[0]) if np.sum(mask) >= 2 else None,
            "n_points": int(np.sum(mask)),
            "lambda_fit_min": 0.8,
        }
    return {"energies_GeV": E_grid.tolist(), "rows": rows, "slopes": slopes}


def run_layer_convergence(segments, layer_counts=(800, 1600, 3200, 6400)):
    exp = FROZEN["experiments"]["DUNE"]
    L = exp["L_km"]
    E_grid = np.linspace(exp["E_min_GeV"], exp["E_max_GeV"], exp["n_points"])
    params = PARAMS["NO"]
    previous = None
    rows = []
    for n_layers in layer_counts:
        etas, widths = im.prem_layers(L, n_layers, FROZEN["ye"], segments, gauss_order=FROZEN["gauss_order"])
        S = np.stack([im.exact_layered_unitary(params, L, float(e), etas, widths, 1, False) for e in E_grid])
        P = probability(S)
        row = {
            "n_layers": int(n_layers),
            "eta_bar": float(np.sum(etas * widths)),
            "max_abs_vs_previous": None if previous is None else float(np.max(np.abs(P - previous))),
        }
        rows.append(row)
        previous = P
    return {"experiment": "DUNE", "ordering": "NO", "mode": "nu", "energies_GeV": E_grid.tolist(), "rows": rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-layers", type=int, default=6400)
    parser.add_argument("--output", default="independent_audit_results.json")
    args = parser.parse_args()
    FROZEN["n_layers"] = args.n_layers
    FROZEN["layer_convergence"] = [args.n_layers // 2, args.n_layers]
    out_path = HERE / args.output
    segments = im.parse_prem_segments()
    results = {
        "frozen_config": FROZEN,
        "params": PARAMS,
        "prem_sha_expected": "efd8960973133957f14fadf0f98e993e0e9236b045d20dda6be61e4bb73917f45",
        "benchmarks": {},
        "limits": {},
        "scaling": {},
        "layer_convergence": {},
    }
    for name in ("T2HK", "JUNO", "DUNE"):
        print(f"running {name}...", flush=True)
        results["benchmarks"][name] = run_experiment(name, segments)
    print("running limits...", flush=True)
    results["limits"] = run_limits(segments)
    print("running scaling...", flush=True)
    results["scaling"] = run_scaling(segments)
    print("running layer convergence...", flush=True)
    results["layer_convergence"] = run_layer_convergence(segments)
    summary = {}
    for name, exp in results["benchmarks"].items():
        maxima = {"n4_vs_E2": 0.0, "profile_E1_vs_E2": 0.0, "unitarity": 0.0}
        for ordering in exp["orderings"].values():
            for mode in ordering.values():
                maxima["n4_vs_E2"] = max(maxima["n4_vs_E2"], mode["n4_vs_E2_profile"]["max_abs_diff"])
                maxima["profile_E1_vs_E2"] = max(
                    maxima["profile_E1_vs_E2"], mode["e1_vs_e2_profile_effect"]["max_abs_diff"]
                )
                maxima["unitarity"] = max(maxima["unitarity"], mode["unitarity_metrics"]["unitarity_error"])
        summary[name] = maxima
    results["summary"] = summary
    results["all_pass"] = bool(
        all(v["n4_vs_E2"] <= 1e-6 and v["unitarity"] <= 1e-12 for v in summary.values())
        and results["limits"]["deltaA_zero_n4_vs_E1_max_abs"] <= 1e-10
    )
    out_path.write_text(json.dumps(results, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"summary": summary, "limits": results["limits"], "scaling_slopes": results["scaling"]["slopes"], "layer_convergence": results["layer_convergence"]["rows"], "all_pass": results["all_pass"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
