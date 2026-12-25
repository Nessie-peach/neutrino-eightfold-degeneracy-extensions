import importlib.util
import json
import math
from pathlib import Path

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("solar_resummation_base", AUDIT_DIR / "audit_solar_resummation.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

DELTAS4 = (0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi)


def fast_grid(n_points):
    L_grid = np.geomspace(100.0, 4000.0, n_points)
    E_grid = np.geomspace(0.5, 20.0, n_points)
    eta_grid = base.eta_table(L_grid)
    cont_cell = np.zeros((n_points, n_points))
    fixed_cell = np.zeros((n_points, n_points))
    worst_cont = {"abs_difference": -1.0}
    worst_fixed = {"abs_difference": -1.0}
    for i, L in enumerate(L_grid):
        eta_val = float(eta_grid[i])
        for ordering in (1, -1):
            for anti in (False, True):
                ar, br, cr = base.harmonic_coeffs(base.resummed_curve, float(L), E_grid, base.Q13, eta_val, ordering, anti)
                ae, be, ce = base.harmonic_coeffs(base.exact_curve, float(L), E_grid, base.Q13, eta_val, ordering, anti)
                da, db, dc = ar - ae, br - be, cr - ce
                cont = np.abs(da) + np.hypot(db, dc)
                cont_cell[i] = np.maximum(cont_cell[i], cont)
                j = int(np.argmax(cont))
                if float(cont[j]) > worst_cont["abs_difference"]:
                    worst_cont = {
                        "abs_difference": float(cont[j]), "L_km": float(L),
                        "E_GeV": float(E_grid[j]), "eta": eta_val,
                        "ordering": ordering, "anti": anti,
                    }
                for delta in DELTAS4:
                    diff = np.abs(da + db * math.cos(delta) + dc * math.sin(delta))
                    fixed_cell[i] = np.maximum(fixed_cell[i], diff)
                    k = int(np.argmax(diff))
                    if float(diff[k]) > worst_fixed["abs_difference"]:
                        worst_fixed = {
                            "abs_difference": float(diff[k]), "L_km": float(L),
                            "E_GeV": float(E_grid[k]), "eta": eta_val,
                            "delta": float(delta), "ordering": ordering, "anti": anti,
                        }
    return {
        "n_points": n_points,
        "continuous_max_abs_difference": float(np.max(cont_cell)),
        "continuous_exceed_count": int(np.sum(cont_cell > base.THRESHOLD)),
        "continuous_worst": worst_cont,
        "fixed_delta_max_abs_difference": float(np.max(fixed_cell)),
        "fixed_delta_exceed_count": int(np.sum(fixed_cell > base.THRESHOLD)),
        "fixed_delta_worst": worst_fixed,
    }


def local_refinement():
    L_values = np.linspace(3600.0, 4000.0, 81)
    E_values = np.geomspace(4.0, 7.0, 161)
    worst = {"abs_difference": -1.0}
    for L in L_values:
        eta_val = float(base.eta_table(L))
        for ordering in (1, -1):
            for anti in (False, True):
                ar, br, cr = base.harmonic_coeffs(base.resummed_curve, float(L), E_values, base.Q13, eta_val, ordering, anti)
                ae, be, ce = base.harmonic_coeffs(base.exact_curve, float(L), E_values, base.Q13, eta_val, ordering, anti)
                da, db, dc = ar - ae, br - be, cr - ce
                cont = np.abs(da) + np.hypot(db, dc)
                j = int(np.argmax(cont))
                if float(cont[j]) > worst["abs_difference"]:
                    radius = float(np.hypot(db[j], dc[j]))
                    if da[j] >= 0:
                        delta_star = float(np.arctan2(dc[j], db[j]) % (2.0 * math.pi))
                    else:
                        delta_star = float(np.arctan2(-dc[j], -db[j]) % (2.0 * math.pi))
                    worst = {
                        "abs_difference": float(cont[j]), "L_km": float(L),
                        "E_GeV": float(E_values[j]), "eta": eta_val,
                        "ordering": ordering, "anti": anti,
                        "delta_star_radians": delta_star,
                    }
    return {
        "L_range_km": [3600.0, 4000.0], "L_count": 81,
        "E_range_GeV": [4.0, 7.0], "E_count": 161,
        "max_abs_difference_continuous_delta": worst["abs_difference"],
        "worst": worst,
    }


def main():
    r300 = fast_grid(300)
    r400 = fast_grid(400)
    local = local_refinement()
    report = {
        "scope": "dense-grid and local worst-point refinement of finalized spec-05 1-2 solar-matter resummation audit; formulas/constants unchanged",
        "grid_300": r300,
        "grid_400": r400,
        "local_refinement_L3600_4000_E4_7": local,
        "passes_threshold": bool(
            r400["continuous_max_abs_difference"] <= base.THRESHOLD
            and r400["fixed_delta_max_abs_difference"] <= base.THRESHOLD
            and local["max_abs_difference_continuous_delta"] <= base.THRESHOLD
        ),
    }
    out = AUDIT_DIR / "solar_resummation_dense_audit.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
