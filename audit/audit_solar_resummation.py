import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent

PHASE = 1.27
MATTER = 1.52e-4
DM21 = 5.0e-5
ABS_DM31 = 3.0e-3
Q12 = 0.8
Q13 = 0.01
THRESHOLD = 5.0e-4
TABLE_IV_L = np.array(
    [800.0, 900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0,
     1600.0, 1700.0, 1800.0, 1900.0, 2000.0, 2100.0, 2200.0, 2300.0,
     2400.0, 2500.0, 2600.0, 2700.0, 2800.0, 2900.0, 3000.0, 3100.0,
     3200.0, 3300.0, 3400.0, 3500.0, 3600.0, 3700.0, 3800.0, 3900.0,
     4000.0],
    dtype=float,
)
TABLE_IV_ETA = np.array(
    [1.284400, 1.320264, 1.356722, 1.374506, 1.474359, 1.516450, 1.543904,
     1.563676, 1.578441, 1.590218, 1.599484, 1.607012, 1.613276, 1.618752,
     1.622966, 1.626689, 1.630101, 1.633021, 1.635155, 1.636799, 1.638902,
     1.640515, 1.641341, 1.642923, 1.643719, 1.644499, 1.653481, 1.659367,
     1.663974, 1.668762, 1.672956, 1.676851, 1.681093],
    dtype=float,
)


def mixing(t12, t13, t23, delta):
    s12, s13, s23 = math.sin(t12), math.sin(t13), math.sin(t23)
    c12, c13, c23 = math.cos(t12), math.cos(t13), math.cos(t23)
    ep, em = np.exp(1j * delta), np.exp(-1j * delta)
    return np.array([
        [c12 * c13, s12 * c13, s13 * em],
        [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13],
    ], dtype=complex)


def angles(q12=Q12, q13=Q13, t23=math.pi / 4.0):
    t12 = 0.5 * math.asin(math.sqrt(q12))
    if q13 <= 0.0:
        t13 = 0.0
    else:
        t13 = 0.5 * math.asin(math.sqrt(q13))
    return t12, t13, t23


def exact_curve(L, E, q13, delta, eta, ordering, anti, dm21=DM21, abs_dm31=ABS_DM31, q12=Q12):
    E = np.atleast_1d(np.asarray(E, dtype=float))
    eta = np.broadcast_to(np.asarray(eta, dtype=float), E.shape)
    t12, t13, t23 = angles(q12, q13)
    U = mixing(t12, t13, t23, delta)
    if anti:
        U = U.conj()
    M0 = U @ np.diag([0.0, dm21, ordering * abs_dm31]) @ U.conj().T
    potential = MATTER * eta * E * (-1.0 if anti else 1.0)
    H = np.broadcast_to(M0, E.shape + (3, 3)).copy()
    H[..., 0, 0] += potential
    vals, W = np.linalg.eigh(H)
    phases = np.exp(-1j * 2.0 * PHASE * L / E[..., None] * vals)
    S = (W * phases[..., None, :]) @ np.swapaxes(W.conj(), -1, -2)
    return np.abs(S[..., 0, 1]) ** 2


def resummed_curve(L, E, q13, delta, eta, ordering, anti, dm21=DM21, abs_dm31=ABS_DM31, q12=Q12):
    E = np.atleast_1d(np.asarray(E, dtype=float))
    eta = np.broadcast_to(np.asarray(eta, dtype=float), E.shape)
    h = float(ordering)
    ahat = MATTER * eta * E / abs_dm31
    alpha = dm21 / abs_dm31
    d = float(delta)
    if anti:
        ahat = -ahat
        d = -d
    cos2t12 = math.sqrt(1.0 - q12)
    sin2t12 = math.sqrt(q12)
    s12 = math.sqrt(max(0.0, 0.5 * (1.0 - cos2t12)))
    c12 = math.sqrt(max(0.0, 0.5 * (1.0 + cos2t12)))
    s23 = math.sqrt(0.5)
    c23 = math.sqrt(0.5)
    t13 = 0.0 if q13 <= 0.0 else 0.5 * math.asin(math.sqrt(q13))
    s13 = math.sin(t13)
    b = ahat - alpha * cos2t12
    c = alpha * sin2t12
    dlam = np.sqrt(b * b + c * c)
    cos2phi = b / dlam
    sin2phi = c / dlam
    cosphi = np.sqrt(np.maximum(0.0, 0.5 * (1.0 + cos2phi)))
    sinphi = np.sqrt(np.maximum(0.0, 0.5 * (1.0 - cos2phi)))
    lp = 0.5 * (ahat + alpha + dlam)
    lm = 0.5 * (ahat + alpha - dlam)
    Delta = PHASE * abs_dm31 * L / E
    T = 2.0 * Delta
    A0 = c23 * sinphi * cosphi * (np.exp(-1j * lp * T) - np.exp(-1j * lm * T))
    xp = lp - h
    xm = lm - h
    Ip = 2.0 * Delta * np.exp(1j * xp * Delta) * np.sinc(xp * Delta / np.pi)
    Im = 2.0 * Delta * np.exp(1j * xm * Delta) * np.sinc(xm * Delta / np.pi)
    Jp = np.exp(-1j * lp * T) * Ip
    Jm = np.exp(-1j * lm * T) * Im
    hterm = h - alpha * s12 * s12
    A1 = -1j * s23 * s13 * np.exp(-1j * d) * (
        hterm * (cosphi * cosphi * Jp + sinphi * sinphi * Jm)
        + 0.5 * c * sinphi * cosphi * (Jm - Jp)
    )
    return np.abs(A0 + A1) ** 2


def old_bmv_curve(L, E, q13, delta, eta, ordering, anti, dm21=DM21, abs_dm31=ABS_DM31, q12=Q12):
    E = np.atleast_1d(np.asarray(E, dtype=float))
    eta = np.broadcast_to(np.asarray(eta, dtype=float), E.shape)
    alpha = dm21 / abs_dm31
    phase = PHASE * abs_dm31 * L / E
    ahat = MATTER * eta * E / abs_dm31
    f = phase * np.sinc((1.0 - ahat) * phase / np.pi)
    fb = phase * np.sinc((1.0 + ahat) * phase / np.pi)
    g = phase * np.sinc(ahat * phase / np.pi)
    x = math.sqrt(0.5 * q13)
    y = alpha * math.sqrt(0.5 * q12)
    cp, sp = np.cos(phase), np.sin(phase)
    co, si = math.cos(delta), math.sin(delta)
    if ordering == 1:
        p_nu = x * x * f * f + 2.0 * x * y * f * g * (co * cp - si * sp) + y * y * g * g
        p_nb = x * x * fb * fb + 2.0 * x * y * fb * g * (co * cp + si * sp) + y * y * g * g
    else:
        p_nu = x * x * fb * fb - 2.0 * x * y * fb * g * (co * cp + si * sp) + y * y * g * g
        p_nb = x * x * f * f - 2.0 * x * y * f * g * (co * cp - si * sp) + y * y * g * g
    return p_nb if anti else p_nu


def eta_table(L):
    L_arr = np.asarray(L, dtype=float)
    return np.interp(L_arr, TABLE_IV_L, TABLE_IV_ETA, left=1.2844, right=TABLE_IV_ETA[-1])


def harmonic_coeffs(func, L, E, q13, eta, ordering, anti, **kwargs):
    f0 = func(L, E, q13, 0.0, eta, ordering, anti, **kwargs)
    fpi = func(L, E, q13, math.pi, eta, ordering, anti, **kwargs)
    fhalf = func(L, E, q13, 0.5 * math.pi, eta, ordering, anti, **kwargs)
    a0 = 0.5 * (f0 + fpi)
    b = 0.5 * (f0 - fpi)
    c = fhalf - a0
    return a0, b, c


def grid_stats(n_points, fixed_eta=None, delta_values=(0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi), use_continuous_delta=True, return_grid=False):
    L_grid = np.geomspace(100.0, 4000.0, n_points)
    E_grid = np.geomspace(0.5, 20.0, n_points)
    eta_grid = eta_table(L_grid) if fixed_eta is None else np.full(n_points, float(fixed_eta))
    cell_err = np.zeros((n_points, n_points))
    channel_max = {}
    worst = {"abs_difference": -1.0}
    worst_continuous = {"abs_difference": -1.0}
    max_rel = 0.0
    max_rel_1e3 = 0.0
    max_rel_1e2 = 0.0
    for i, L in enumerate(L_grid):
        eta_val = float(eta_grid[i])
        for ordering in (1, -1):
            for anti in (False, True):
                label = f"{'NO' if ordering == 1 else 'IO'}_{'nubar' if anti else 'nu'}"
                ch_max = 0.0
                for delta in delta_values:
                    P_ex = exact_curve(float(L), E_grid, Q13, delta, eta_val, ordering, anti)
                    P_res = resummed_curve(float(L), E_grid, Q13, delta, eta_val, ordering, anti)
                    diff = np.abs(P_res - P_ex)
                    ch_max = max(ch_max, float(np.max(diff)))
                    mask = P_ex > 1e-12
                    if np.any(mask):
                        max_rel = max(max_rel, float(np.max(diff[mask] / P_ex[mask])))
                    mask3 = P_ex >= 1e-3
                    if np.any(mask3):
                        max_rel_1e3 = max(max_rel_1e3, float(np.max(diff[mask3] / P_ex[mask3])))
                    mask2 = P_ex >= 1e-2
                    if np.any(mask2):
                        max_rel_1e2 = max(max_rel_1e2, float(np.max(diff[mask2] / P_ex[mask2])))
                    j = int(np.argmax(diff))
                    if float(diff[j]) > worst["abs_difference"]:
                        worst = {
                            "abs_difference": float(diff[j]),
                            "relative_difference": float(diff[j] / P_ex[j]) if P_ex[j] > 1e-12 else None,
                            "L_km": float(L), "E_GeV": float(E_grid[j]), "eta": eta_val,
                            "delta": float(delta), "ordering": ordering, "anti": anti,
                            "P_resummed": float(P_res[j]), "P_exact": float(P_ex[j]),
                        }
                channel_max[label] = max(channel_max.get(label, 0.0), ch_max)
                if use_continuous_delta:
                    ar, br, cr = harmonic_coeffs(resummed_curve, float(L), E_grid, Q13, eta_val, ordering, anti)
                    ae, be, ce = harmonic_coeffs(exact_curve, float(L), E_grid, Q13, eta_val, ordering, anti)
                    da, db, dc = ar - ae, br - be, cr - ce
                    cont_diff = np.abs(da) + np.hypot(db, dc)
                    cell_err[i] = np.maximum(cell_err[i], cont_diff)
                    j = int(np.argmax(cont_diff))
                    if float(cont_diff[j]) > worst_continuous["abs_difference"]:
                        worst_continuous = {
                            "abs_difference": float(cont_diff[j]),
                            "L_km": float(L), "E_GeV": float(E_grid[j]), "eta": eta_val,
                            "ordering": ordering, "anti": anti,
                        }
                else:
                    P_ex = exact_curve(float(L), E_grid, Q13, 0.0, eta_val, ordering, anti)
                    P_res = resummed_curve(float(L), E_grid, Q13, 0.0, eta_val, ordering, anti)
                    cell_err[i] = np.maximum(cell_err[i], np.abs(P_res - P_ex))
                    for delta in delta_values[1:]:
                        P_ex = exact_curve(float(L), E_grid, Q13, delta, eta_val, ordering, anti)
                        P_res = resummed_curve(float(L), E_grid, Q13, delta, eta_val, ordering, anti)
                        cell_err[i] = np.maximum(cell_err[i], np.abs(P_res - P_ex))
    above = cell_err > THRESHOLD
    idx = np.unravel_index(int(np.argmax(cell_err)), cell_err.shape)
    out = {
        "n_points": n_points,
        "fixed_eta": fixed_eta,
        "density": "Table IV eta(L)" if fixed_eta is None else "constant eta",
        "delta_mode": "continuous analytic max" if use_continuous_delta else "4 fixed delta values",
        "max_abs_difference_fixed_delta": float(worst["abs_difference"]),
        "max_abs_difference_continuous_delta": float(worst_continuous["abs_difference"]) if use_continuous_delta else None,
        "worst_fixed_delta": worst,
        "worst_continuous_delta": worst_continuous if use_continuous_delta else None,
        "max_relative_error_Pexact_gt_1e-12": max_rel,
        "max_relative_error_Pexact_ge_1e-3": max_rel_1e3,
        "max_relative_error_Pexact_ge_1e-2": max_rel_1e2,
        "cell_exceed_count": int(np.sum(above)),
        "cell_exceed_fraction": float(np.mean(above)),
        "cell_max_abs_difference": float(cell_err[idx]),
        "cell_worst_L_km": float(L_grid[idx[0]]),
        "cell_worst_E_GeV": float(E_grid[idx[1]]),
        "per_channel_fixed_delta_max": channel_max,
    }
    if return_grid:
        return out, cell_err
    return out


def write_residual_outputs(cont_grid, fixed_grid, out_dir):
    L_grid = np.geomspace(100.0, 4000.0, 200)
    E_grid = np.geomspace(0.5, 20.0, 200)
    csv_path = out_dir / "solar_resummation_residual_map.csv"
    with csv_path.open("w") as handle:
        handle.write("L_km,E_GeV,max_abs_diff_continuous_delta,max_abs_diff_fixed_delta\n")
        for i in range(200):
            for j in range(200):
                handle.write(f"{L_grid[i]:.10g},{E_grid[j]:.10g},{cont_grid[i,j]:.8e},{fixed_grid[i,j]:.8e}\n")
    _, err_plot = grid_stats(100, return_grid=True)
    width, height = 760, 560
    left, top, pw, ph = 85, 35, 620, 440
    def color(ratio):
        # 以阈值 5e-4 归一；<0.2 白/浅蓝，>=1 深红
        t = math.log10(max(ratio, 1e-4) / 0.2) / math.log10(5.0 / 0.2)
        t = min(1.0, max(0.0, t))
        if t <= 0.5:
            u = t / 0.5
            r = int(235 * u)
            g = int(245 - 40 * u)
            b = int(255 - 20 * u)
        else:
            u = (t - 0.5) / 0.5
            r = int(235 + 20 * u)
            g = int(205 * (1 - u))
            b = int(235 * (1 - u))
        return f"rgb({r},{g},{b})"
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">']
    parts.append('<rect width="100%" height="100%" fill="white"/>')
    parts.append('<text x="380" y="20" text-anchor="middle" font-family="Helvetica" font-size="14">1-2 solar-matter resummation: max |ΔP| vs exact, Table IV η(L), continuous δ</text>')
    for i in range(100):
        x = left + i * pw / 100.0
        for j in range(100):
            ratio = err_plot[i, j] / THRESHOLD
            y = top + ph - (j + 1) * ph / 100.0
            parts.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{pw/100.0+0.3:.2f}" height="{ph/100.0+0.3:.2f}" fill="{color(ratio)}"/>')
    parts.append(f'<rect x="{left}" y="{top}" width="{pw}" height="{ph}" fill="none" stroke="black" stroke-width="1"/>')
    for frac, label in [(0.0, "0.5"), (0.25, "1.2"), (0.5, "3.2"), (0.75, "8"), (1.0, "20")]:
        y = top + ph - frac * ph
        parts.append(f'<line x1="{left-5}" y1="{y:.1f}" x2="{left}" y2="{y:.1f}" stroke="black"/>')
        parts.append(f'<text x="{left-8}" y="{y+4:.1f}" text-anchor="end" font-family="Helvetica" font-size="11">{label}</text>')
    parts.append(f'<text x="20" y="{top+ph/2}" transform="rotate(-90 20 {top+ph/2})" text-anchor="middle" font-family="Helvetica" font-size="12">Eν (GeV)</text>')
    for frac, label in [(0.0, "100"), (0.25, "215"), (0.5, "465"), (0.75, "1000"), (1.0, "4000")]:
        x = left + frac * pw
        parts.append(f'<line x1="{x:.1f}" y1="{top+ph}" x2="{x:.1f}" y2="{top+ph+5}" stroke="black"/>')
        parts.append(f'<text x="{x:.1f}" y="{top+ph+18}" text-anchor="middle" font-family="Helvetica" font-size="11">{label}</text>')
    parts.append(f'<text x="{left+pw/2}" y="{top+ph+38}" text-anchor="middle" font-family="Helvetica" font-size="12">L (km)</text>')
    parts.append(f'<text x="{left}" y="{top+ph+62}" font-family="Helvetica" font-size="11">Color scale: white &lt; 1e-4, blue/red up to ≥ 2.5e-3 (threshold 5e-4); max 200×200 cont δ = {float(np.max(cont_grid)):.3e}</text>')
    parts.append('</svg>')
    svg_path = out_dir / "solar_resummation_residual_map.svg"
    svg_path.write_text("\n".join(parts) + "\n")
    return csv_path, svg_path


def limit_checks():
    L, E = 1290.0, 2.085948346139617
    eta = 1.5122409
    results = {}
    p_ex = exact_curve(L, np.array([E]), Q13, 0.3, 0.0, 1, False)[0]
    p_res = resummed_curve(L, np.array([E]), Q13, 0.3, 0.0, 1, False)[0]
    p_bmv = old_bmv_curve(L, np.array([E]), Q13, 0.3, 0.0, 1, False)[0]
    results["A_to_0"] = {"resummed_vs_exact": abs(float(p_res - p_ex)), "old_bmv_vs_exact": abs(float(p_bmv - p_ex))}
    p_ex_alpha = exact_curve(L, np.array([E]), Q13, 0.3, eta, 1, False, dm21=0.0)[0]
    p_res_alpha = resummed_curve(L, np.array([E]), Q13, 0.3, eta, 1, False, dm21=0.0)[0]
    results["alpha_to_0"] = {"resummed_vs_exact": abs(float(p_res_alpha - p_ex_alpha))}
    p_ex_s13 = exact_curve(L, np.array([E]), 0.0, 0.3, eta, 1, False)[0]
    p_res_s13 = resummed_curve(L, np.array([E]), 0.0, 0.3, eta, 1, False)[0]
    results["s13_to_0"] = {"resummed_vs_exact": abs(float(p_res_s13 - p_ex_s13))}
    p_res_L0 = resummed_curve(0.0, np.array([E]), Q13, 0.3, eta, 1, False)[0]
    results["L_to_0"] = {"resummed_probability": float(p_res_L0)}
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=AUDIT_DIR / "solar_resummation_audit.json")
    args = parser.parse_args()
    details, cont_grid = grid_stats(200, return_grid=True)
    fixed_delta, fixed_grid = grid_stats(200, use_continuous_delta=False, return_grid=True)
    fixed_eta = grid_stats(200, fixed_eta=1.2844)
    coarse_50 = grid_stats(50)
    csv_path, svg_path = write_residual_outputs(cont_grid, fixed_grid, AUDIT_DIR)
    report = {
        "scope": "independent audit of option (a) 1-2 solar-matter resummation formula (s13 first-order coupling) on full rectangle, historical constants and Table IV density",
        "implementation": "from derivation/02-solar-resummation-proposal.md: A_mue=A0+A1, P=|A0+A1|^2, anti via ahat->-ahat and delta->-delta; A1 integral uses the exact S-matrix phase J_m=exp(-i*lambda_m*T)*I_m",
        "unapproved_extensions": "no O(s13^2) or O(alpha s13) corrections implemented",
        "constants": {
            "phase_constant": PHASE, "matter_constant": MATTER, "dm21_eV2": DM21,
            "abs_dm31_eV2": ABS_DM31, "sin2_2theta12": Q12, "sin2_2theta13": Q13,
            "theta23_radians": math.pi / 4.0, "threshold": THRESHOLD,
        },
        "limit_checks": limit_checks(),
        "grid_200_continuous_delta_table_iv": details,
        "grid_200_fixed_delta_table_iv": fixed_delta,
        "grid_200_continuous_delta_fixed_eta": fixed_eta,
        "grid_50_continuous_delta_table_iv": coarse_50,
        "residual_map_csv": str(csv_path.name),
        "residual_map_svg": str(svg_path.name),
        "file_sha256_self": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({
        "limit_checks": report["limit_checks"],
        "grid_200_cont": {k: details[k] for k in (
            "max_abs_difference_fixed_delta", "max_abs_difference_continuous_delta",
            "worst_continuous_delta", "max_relative_error_Pexact_gt_1e-12",
            "max_relative_error_Pexact_ge_1e-3", "max_relative_error_Pexact_ge_1e-2",
            "cell_exceed_count", "cell_exceed_fraction")},
        "grid_200_fixed_delta": {k: fixed_delta[k] for k in (
            "max_abs_difference_fixed_delta", "worst_fixed_delta",
            "max_relative_error_Pexact_gt_1e-12", "max_relative_error_Pexact_ge_1e-3",
            "max_relative_error_Pexact_ge_1e-2", "cell_exceed_count", "cell_exceed_fraction")},
        "grid_200_fixed_eta_cont": {k: fixed_eta[k] for k in (
            "max_abs_difference_fixed_delta", "max_abs_difference_continuous_delta",
            "worst_continuous_delta", "max_relative_error_Pexact_ge_1e-3",
            "max_relative_error_Pexact_ge_1e-2", "cell_exceed_fraction")},
        "grid_50_cont": {k: coarse_50[k] for k in (
            "max_abs_difference_fixed_delta", "max_abs_difference_continuous_delta",
            "worst_continuous_delta", "cell_exceed_fraction")},
        "residual_map_csv": report["residual_map_csv"],
        "residual_map_svg": report["residual_map_svg"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
