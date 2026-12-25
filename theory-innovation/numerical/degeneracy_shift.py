import copy
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import magnus_core as mc

HERE = Path(__file__).resolve().parent
NEUTRINO_DIR = HERE.parents[1]
WITNESS_PATH = NEUTRINO_DIR / "theory-innovation" / "inputs" / "eightfold_witness.json"


def wrap_delta(value):
    return float((value + np.pi) % (2.0 * np.pi) - np.pi)


def historical_params(ordering, theta23, q13, delta):
    s13sq = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - q13)))
    return {
        "sin2_theta12": 0.5 * (1.0 - math.sqrt(0.2)),
        "sin2_theta23": math.sin(theta23) ** 2,
        "sin2_theta13": s13sq,
        "delta_cp_deg": math.degrees(delta),
        "dm21_eV2": 5.0e-5,
        "dm31_eV2": 3.0e-3 * ordering,
    }


def target_pair(L, E, truth_params, hist_cfg, eta_layers, anti):
    S = mc.e2_propagator_layers(
        L, np.array([E]), truth_params, hist_cfg, eta_layers, anti=anti
    )
    return float(abs(S[0, 0, 1]) ** 2)


def model_pair(L, E, params, hist_cfg, profile):
    E_arr = np.array([E])
    amp = []
    for anti in (False, True):
        mag = mc.magnus_terms(L, E_arr, params, hist_cfg, profile, anti=anti)
        S, _ = mc.propagator_from_magnus(mag, 4, L, E_arr, hist_cfg)
        amp.append(float(abs(S[0, 0, 1]) ** 2))
    return amp[0], amp[1]


def solve_branch_root(
    L, E, ordering, theta23, q_seed, delta_seed, target, hist_cfg, profile
):
    def residual(x):
        q = 1.0 / (1.0 + np.exp(-x[0]))
        delta = float(x[1])
        params = historical_params(ordering, theta23, q, delta)
        p_nu, p_nb = model_pair(L, E, params, hist_cfg, profile)
        return np.array([p_nu - target[0], p_nb - target[1]], dtype=float)

    x0 = np.array([math.log(q_seed / (1.0 - q_seed)), delta_seed])
    lo = np.array([math.log(1e-8 / (1.0 - 1e-8)), delta_seed - 1.5])
    hi = np.array([math.log(1.0 - 1e-8 - 1e-12), delta_seed + 1.5])
    sol = least_squares(
        residual, x0, bounds=(lo, hi), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=120
    )
    q_out = float(1.0 / (1.0 + np.exp(-sol.x[0])))
    delta_out = wrap_delta(float(sol.x[1]))
    res = float(np.max(np.abs(residual(sol.x))))
    return q_out, delta_out, res, int(sol.nfev), bool(sol.success)


def run_degeneracy_shift(cfg):
    witness = json.loads(WITNESS_PATH.read_text())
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
    theta23_lower = 0.5 * math.asin(math.sqrt(0.9))
    theta23_upper = 0.5 * math.pi - theta23_lower
    truth_params = historical_params(1, theta23_lower, 0.01, 0.0)
    baseline_params = historical_params(1, theta23_lower, 0.01, 0.0)
    S0_nu = mc.e1_batch(L, np.array([E]), baseline_params, hist_cfg, eta_bar, anti=False)
    S0_nb = mc.e1_batch(L, np.array([E]), baseline_params, hist_cfg, eta_bar, anti=True)
    baseline_target = [
        float(abs(S0_nu[0, 0, 1]) ** 2),
        float(abs(S0_nb[0, 0, 1]) ** 2),
    ]
    expected_baseline = witness["target_probabilities_exact"]
    baseline_probe_error = float(
        max(abs(a - b) for a, b in zip(baseline_target, expected_baseline))
    )
    base_solutions = witness["solutions"]
    lambdas = [0.25, 0.5, 1.0]
    all_rows = []
    lam_profiles = {}
    for lam in lambdas:
        etas = eta_bar + lam * (base_etas - eta_bar)
        profile = {
            "n_layers": n_layers,
            "etas": etas,
            "eta_bar": eta_bar,
        }
        lam_profiles[str(lam)] = profile
        target = [
            target_pair(L, E, truth_params, hist_cfg, etas, False),
            target_pair(L, E, truth_params, hist_cfg, etas, True),
        ]
        # model residual at truth under profile lam (Magnus n4 vs E2)
        truth_model = model_pair(L, E, truth_params, hist_cfg, profile)
        truth_model_error = float(
            max(abs(truth_model[0] - target[0]), abs(truth_model[1] - target[1]))
        )
        for sol0 in base_solutions:
            ordering = int(sol0["ordering"])
            theta23 = float(sol0["theta23_radians"])
            q0 = float(sol0["q"])
            d0 = float(sol0["delta_radians"])
            q1, d1, res, nfev, ok = solve_branch_root(
                L, E, ordering, theta23, q0, d0, target, hist_cfg, profile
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
    # per-branch counts at lambda=1
    rows_lam1 = [row for row in all_rows if abs(row["lambda"] - 1.0) < 1e-12]
    counts = {}
    for row in rows_lam1:
        counts[row["branch_key"]] = counts.get(row["branch_key"], 0) + 1
    # linearity of shifts across lambdas per baseline solution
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
        max_lin_q = float(np.max(np.abs(dq_arr - slope_q * lam_arr)))
        max_lin_d = float(np.max(np.abs(dd_arr - slope_d * lam_arr)))
        linearity.append(
            {
                "branch_key": sol0["branch_key"],
                "solution_index": int(sol0["index_in_branch"]),
                "dq_over_lambda_slope": slope_q,
                "ddelta_over_lambda_slope": slope_d,
                "max_linearity_residual_q": max_lin_q,
                "max_linearity_residual_delta": max_lin_d,
            }
        )
    return {
        "scope": (
            "Four-branch degeneracy movement test: historical exact witness B "
            "(L=300 km, E=1 GeV, eta=1.2844, sin^2(2theta23)=0.9, q_truth=0.01, "
            "delta_truth=0) with a declared synthetic 20-layer density profile "
            "having the same column average; target from E2 layered exact, "
            "root solving with Magnus n=4, separate historical constants config."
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
            "baseline_probe_error_vs_lane3_exact": baseline_probe_error,
            "constants_override": {"phase_coeff": 1.27, "matter_coeff": 1.52e-4},
        },
        "counts_at_lambda_1": counts,
        "max_residual_at_lambda_1": float(max(row["residual"] for row in rows_lam1)),
        "max_lambda_truth_model_vs_E2_error": float(
            max(row["lambda_truth_model_vs_E2_error"] for row in all_rows)
        ),
        "rows": all_rows,
        "linearity": linearity,
    }
