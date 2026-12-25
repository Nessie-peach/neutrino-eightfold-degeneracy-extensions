from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import independent_magnus as im

HERE = Path(__file__).resolve().parent
DEG = HERE.parents[1]
WITNESS = DEG / "theory-innovation" / "inputs" / "eightfold_witness.json"
OUT = HERE / "degeneracy_shift_audit.json"


def wrap_delta(value):
    return float((value + np.pi) % (2.0 * np.pi) - np.pi)


def historical_params(ordering, theta23, q, delta):
    s12sq = 0.5 * (1.0 - math.sqrt(1.0 - 0.8))
    s13sq = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - q)))
    return {
        "phase_constant": 1.27,
        "matter_constant": 1.52e-4,
        "dm21_eV2": 5.0e-5,
        "abs_dm31_eV2": 3.0e-3,
        "sin2_theta12": s12sq,
        "sin2_theta23": math.sin(theta23) ** 2,
        "sin2_theta13": s13sq,
        "delta_cp_rad": delta,
    }


def pair_probs(params, L, E, ordering, anti, etas, widths, use_exact=True, substeps=8):
    if use_exact:
        S = im.exact_layered_unitary(params, L, E, etas, widths, ordering, anti)
    else:
        res, _ = im.magnus_expansion_layered(params, L, E, etas, widths, ordering, anti, nmax=4, substeps=substeps)
        S = res[4]
    return float(abs(S[0, 1]) ** 2)


def solve_branch_root(L, E, ordering, theta23, q_seed, delta_seed, target, etas, widths):
    def residual(x):
        q = 1.0 / (1.0 + math.exp(-float(x[0])))
        delta = float(x[1])
        params = historical_params(ordering, theta23, q, delta)
        p_nu = pair_probs(params, L, E, ordering, False, etas, widths, use_exact=False)
        p_nb = pair_probs(params, L, E, ordering, True, etas, widths, use_exact=False)
        return np.array([p_nu - target[0], p_nb - target[1]], dtype=float)

    x0 = np.array([math.log(q_seed / (1.0 - q_seed)), delta_seed])
    lo = np.array([math.log(1e-8 / (1.0 - 1e-8)), delta_seed - 1.5])
    hi = np.array([math.log(1.0 - 1e-8 - 1e-12), delta_seed + 1.5])
    sol = least_squares(residual, x0, bounds=(lo, hi), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=120)
    q_out = float(1.0 / (1.0 + math.exp(-sol.x[0])))
    delta_out = wrap_delta(float(sol.x[1]))
    res = float(np.max(np.abs(residual(sol.x))))
    return q_out, delta_out, res, int(sol.nfev), bool(sol.success)


def main():
    witness = json.loads(WITNESS.read_text())
    inputs = witness["inputs"]
    L = float(inputs["L_km"])
    E = float(inputs["E_GeV"])
    eta_bar = float(inputs["eta"])
    n_layers = 20
    s_mid = (np.arange(n_layers) + 0.5) / n_layers
    base_etas = eta_bar * (1.0 + 0.35 * np.sin(2.0 * np.pi * s_mid))
    base_etas = base_etas * (eta_bar / float(np.mean(base_etas)))
    widths = np.full(n_layers, 1.0 / n_layers)
    theta23_lower = 0.5 * math.asin(math.sqrt(0.9))
    truth = historical_params(1, theta23_lower, 0.01, 0.0)
    baseline_probs = [
        pair_probs(truth, L, E, 1, False, np.full(n_layers, eta_bar), widths, use_exact=True),
        pair_probs(truth, L, E, 1, True, np.full(n_layers, eta_bar), widths, use_exact=True),
    ]
    baseline_err = max(abs(a - b) for a, b in zip(baseline_probs, witness["target_probabilities_exact"]))
    lambdas = [0.25, 0.5, 1.0]
    rows = []
    truth_model_errors = {}
    for lam in lambdas:
        etas = eta_bar + lam * (base_etas - eta_bar)
        target = [
            pair_probs(truth, L, E, 1, False, etas, widths, use_exact=True),
            pair_probs(truth, L, E, 1, True, etas, widths, use_exact=True),
        ]
        model = [
            pair_probs(truth, L, E, 1, False, etas, widths, use_exact=False),
            pair_probs(truth, L, E, 1, True, etas, widths, use_exact=False),
        ]
        truth_model_errors[str(lam)] = float(max(abs(a - b) for a, b in zip(model, target)))
        for sol0 in witness["solutions"]:
            ordering = int(sol0["ordering"])
            theta23 = float(sol0["theta23_radians"])
            q0 = float(sol0["q"])
            d0 = float(sol0["delta_radians"])
            q1, d1, res, nfev, ok = solve_branch_root(
                L, E, ordering, theta23, q0, d0, target, etas, widths
            )
            rows.append(
                {
                    "lambda": lam,
                    "branch_key": sol0["branch_key"],
                    "solution_index": int(sol0["index_in_branch"]),
                    "q_baseline": q0,
                    "delta_baseline": d0,
                    "q_shifted": q1,
                    "delta_shifted": d1,
                    "dq": q1 - q0,
                    "ddelta": wrap_delta(d1 - d0),
                    "residual": res,
                    "nfev": nfev,
                    "success": ok,
                }
            )
    rows1 = [row for row in rows if abs(row["lambda"] - 1.0) < 1e-12]
    counts = {}
    for row in rows1:
        counts[row["branch_key"]] = counts.get(row["branch_key"], 0) + 1
    linearity = []
    for idx, sol0 in enumerate(witness["solutions"]):
        selected = [
            row for row in rows
            if row["branch_key"] == sol0["branch_key"] and row["solution_index"] == int(sol0["index_in_branch"])
        ]
        selected.sort(key=lambda row: row["lambda"])
        lam_arr = np.array([row["lambda"] for row in selected])
        dq_arr = np.array([row["dq"] for row in selected])
        dd_arr = np.array([row["ddelta"] for row in selected])
        slope_q = float(np.sum(lam_arr * dq_arr) / np.sum(lam_arr ** 2))
        slope_d = float(np.sum(lam_arr * dd_arr) / np.sum(lam_arr ** 2))
        linearity.append(
            {
                "branch_key": sol0["branch_key"],
                "solution_index": int(sol0["index_in_branch"]),
                "dq_slope": slope_q,
                "ddelta_slope": slope_d,
                "max_linearity_residual_q": float(np.max(np.abs(dq_arr - slope_q * lam_arr))),
                "max_linearity_residual_delta": float(np.max(np.abs(dd_arr - slope_d * lam_arr))),
            }
        )
    result = {
        "scope": "Independent Lane 6 reproduction of Xenon f5e6800 four-branch degeneracy-shift check with independent Magnus/E1/E2 kernel.",
        "inputs": {"L_km": L, "E_GeV": E, "eta_bar": eta_bar, "n_layers": n_layers, "lambdas": lambdas},
        "baseline_probe_error_vs_lane3": baseline_err,
        "counts_at_lambda_1": counts,
        "max_residual_at_lambda_1": float(max(row["residual"] for row in rows1)),
        "truth_model_vs_E2_error_by_lambda": truth_model_errors,
        "max_abs_dq_lambda1": float(max(abs(row["dq"]) for row in rows1)),
        "max_abs_ddelta_lambda1": float(max(abs(row["ddelta"]) for row in rows1)),
        "max_linearity_residual_q": float(max(row["max_linearity_residual_q"] for row in linearity)),
        "max_linearity_residual_delta": float(max(row["max_linearity_residual_delta"] for row in linearity)),
        "linearity": linearity,
        "rows": rows,
    }
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("rows", "linearity")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
