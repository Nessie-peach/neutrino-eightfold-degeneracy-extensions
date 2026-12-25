from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import numpy as np

import resummation_model as model

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
DELTAS = [0.0, np.pi / 2.0, np.pi, 3.0 * np.pi / 2.0]
ORDERINGS = [(1, "NO"), (-1, "IO")]
THRESHOLD = 5e-4
REL_FLOOR = 1e-12


def to_jsonable(value):
    if isinstance(value, dict):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return [to_jsonable(item) for item in value.tolist()]
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def write_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(to_jsonable(payload), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def run_limits_validation() -> dict:
    Ls = [100.0, 500.0, 1290.0, 2500.0, 4000.0]
    Es = [0.5, 1.0, 5.0, 20.0]
    etas = [1.2844, 1.5, 1.681093]
    q_default = 0.01
    checks = {}

    U = model.mixing_matrix(model.theta12_from_sin2_2theta12(), model.theta13_from_q(0.01), np.pi / 4.0, 0.7)
    unitarity_error = float(np.max(np.abs(U.conj().T @ U - np.eye(3))))
    assert unitarity_error < 1e-13
    checks["pmns_unitarity_max"] = unitarity_error

    alpha_zero_max = 0.0
    alpha_zero_count = 0
    for L in Ls:
        for E in Es:
            for eta in etas:
                for ordering in (1, -1):
                    for delta in DELTAS:
                        resum = model.resummed_pair(L, E, eta, q_default, delta, ordering, dm21=0.0)
                        bmv = model.bmv_analytic_pair(L, E, eta, q_default, delta, ordering, dm21=0.0)
                        alpha_zero_max = max(alpha_zero_max, max(abs(resum[i] - bmv[i]) for i in range(2)))
                        alpha_zero_count += 2
    assert alpha_zero_max < 1e-12
    checks["alpha_to_zero"] = {
        "description": "Set Delta m^2_21 = 0; resummed probability must reduce to BMV atmospheric term x^2 f_h^2 (both channels/orderings).",
        "entries_compared": alpha_zero_count,
        "max_abs_difference_vs_bmv": alpha_zero_max,
        "passed": bool(alpha_zero_max < 1e-12),
    }

    s13_zero_max = 0.0
    s13_zero_bmv_max = 0.0
    s13_zero_count = 0
    for L in Ls:
        for E in Es:
            for eta in etas:
                for ordering in (1, -1):
                    for delta in DELTAS:
                        resum = model.resummed_pair(L, E, eta, 0.0, delta, ordering)
                        exact = model.exact_pair(L, E, eta, 0.0, delta, ordering)
                        bmv = model.bmv_analytic_pair(L, E, eta, 0.0, delta, ordering)
                        s13_zero_max = max(s13_zero_max, max(abs(resum[i] - exact[i]) for i in range(2)))
                        s13_zero_bmv_max = max(s13_zero_bmv_max, max(abs(bmv[i] - exact[i]) for i in range(2)))
                        s13_zero_count += 2
    assert s13_zero_max < 1e-12
    checks["s13_to_zero"] = {
        "description": "Set sin^2(2theta13) = 0; exact two-flavor 1-2 matter block must match independent 3x3 diagonalization.",
        "entries_compared": s13_zero_count,
        "max_abs_difference_resummed_vs_exact": s13_zero_max,
        "max_abs_difference_original_bmv_vs_exact": s13_zero_bmv_max,
        "passed": bool(s13_zero_max < 1e-12),
    }

    vacuum_scaling = []
    for q in (1e-4, 1e-3, 1e-2):
        max_resum = 0.0
        max_bmv = 0.0
        for L in Ls:
            for E in Es:
                for ordering in (1, -1):
                    for delta in DELTAS:
                        resum = model.resummed_pair(L, E, 0.0, q, delta, ordering)
                        exact = model.exact_pair(L, E, 0.0, q, delta, ordering)
                        bmv = model.bmv_analytic_pair(L, E, 0.0, q, delta, ordering)
                        max_resum = max(max_resum, max(abs(resum[i] - exact[i]) for i in range(2)))
                        max_bmv = max(max_bmv, max(abs(bmv[i] - exact[i]) for i in range(2)))
        vacuum_scaling.append({
            "q_sin2_2theta13": q,
            "max_abs_difference_resummed_vs_exact": max_resum,
            "max_abs_difference_original_bmv_vs_exact": max_bmv,
        })
    vac_res = [item["max_abs_difference_resummed_vs_exact"] for item in vacuum_scaling]
    assert all(vac_res[i + 1] > vac_res[i] for i in range(len(vac_res) - 1))
    assert vac_res[-1] < 4e-4
    checks["A_to_zero"] = {
        "description": "Set eta=0 (A=0), historical q=.01 and smaller q; residual scales with q ~ sin^2(2theta13) (O(s13^2) truncation) while original BMV vacuum residual is much larger.",
        "scaling": vacuum_scaling,
        "passed": bool(vac_res[-1] < 4e-4),
    }

    zero_L_resum = model.resummed_pair(0.0, 2.0, 1.2844, q_default, 0.7, 1)
    zero_L_exact = model.exact_pair(0.0, 2.0, 1.2844, q_default, 0.7, 1)
    zero_L_error = float(max(abs(zero_L_resum[i] - zero_L_exact[i]) for i in range(2)) + max(zero_L_resum))
    assert zero_L_error < 1e-12
    checks["L_to_zero"] = {
        "resummed": list(zero_L_resum),
        "exact": list(zero_L_exact),
        "max_abs_difference": float(max(abs(zero_L_resum[i] - zero_L_exact[i]) for i in range(2))),
        "passed": bool(zero_L_error < 1e-12),
    }

    anti_resum = 0.0
    anti_exact = 0.0
    for L in Ls:
        for E in Es:
            for eta in etas:
                for ordering in (1, -1):
                    for delta in DELTAS:
                        left_r = model.resummed_probability(L, E, eta, q_default, delta, ordering, anti=True)
                        right_r = model.resummed_probability(L, E, -eta, q_default, -delta, ordering, anti=False)
                        left_e = model.exact_probability(L, E, eta, q_default, delta, ordering, anti=True)
                        right_e = model.exact_probability(L, E, -eta, q_default, -delta, ordering, anti=False)
                        anti_resum = max(anti_resum, abs(left_r - right_r))
                        anti_exact = max(anti_exact, abs(left_e - right_e))
    assert anti_resum < 1e-14 and anti_exact < 1e-14
    checks["antineutrino_mapping"] = {
        "description": "P_bar(eta, delta) equals P_nu(-eta, -delta) for both models; exact uses U* and -A internally.",
        "max_abs_difference_resummed": anti_resum,
        "max_abs_difference_exact": anti_exact,
        "passed": bool(anti_resum < 1e-14 and anti_exact < 1e-14),
    }

    special_E = 1.0 / (model.MATTER_CONSTANT * 1.2844 / model.ABS_DM31_DEFAULT)
    singularity_vals = []
    for L_value in (100.0, 1290.0, 4000.0):
        for ordering in (1, -1):
            pair = model.resummed_pair(L_value, special_E, 1.2844, q_default, 0.7, ordering)
            assert all(np.isfinite(item) and 0.0 <= item <= 1.0 for item in pair)
            singularity_vals.append({"L_km": L_value, "ordering": ordering, "probabilities": list(pair)})
    checks["removable_phase_singularity"] = {
        "description": "Point with A_hat ~ 1 (f_h removable denominator); resummed probabilities stay finite and bounded.",
        "E_GeV": float(special_E),
        "samples": singularity_vals,
        "passed": True,
    }

    checks["eta_table_checks"] = {
        "eta_300_km": model.eta_table_iv(300.0),
        "eta_730_km": model.eta_table_iv(730.0),
        "eta_1290_km": model.eta_table_iv(1290.0),
        "eta_4000_km": model.eta_table_iv(4000.0),
    }
    assert abs(checks["eta_table_checks"]["eta_1290_km"] - 1.5122409) < 1e-12
    assert abs(checks["eta_table_checks"]["eta_4000_km"] - 1.681093) < 1e-12
    return checks


def measure_timing() -> dict:
    L, E, eta, q, delta, ordering = 1290.0, 1.5, 1.5122409, 0.01, 0.7, 1
    for _ in range(200):
        model.resummed_probability(L, E, eta, q, delta, ordering, anti=False)
        model.exact_probability(L, E, eta, q, delta, ordering, anti=False)
    resum_times = []
    exact_times = []
    for _ in range(1500):
        t0 = time.perf_counter_ns()
        model.resummed_probability(L, E, eta, q, delta, ordering, anti=False)
        resum_times.append(time.perf_counter_ns() - t0)
        t0 = time.perf_counter_ns()
        model.exact_probability(L, E, eta, q, delta, ordering, anti=False)
        exact_times.append(time.perf_counter_ns() - t0)
    return {
        "point": {"L_km": L, "E_GeV": E, "eta": eta, "q": q, "delta": delta, "ordering": ordering, "anti": False},
        "repeats": 1500,
        "resummed_median_ns": float(np.median(resum_times)),
        "exact_eigh_median_ns": float(np.median(exact_times)),
        "speed_ratio_exact_over_resummed": float(np.median(exact_times) / np.median(resum_times)),
        "note": "Pure-Python single-thread scalar timings on this machine; includes Python overhead and is only an order-of-magnitude reference.",
    }


def evaluate_grid(n_L: int, n_E: int, eta_mode: str, collect_rows: bool = False) -> tuple[dict, list[dict]]:
    L_values = np.geomspace(100.0, 4000.0, n_L)
    E_values = np.geomspace(0.5, 20.0, n_E)
    max_abs = 0.0
    max_abs_point = None
    max_abs_cont = 0.0
    max_abs_cont_point = None
    max_rel_floor = 0.0
    max_rel_floor_point = None
    max_rel_high_p = 0.0
    max_rel_high_p_point = None
    max_rel_1e3 = 0.0
    max_rel_1e3_point = None
    max_rel_1e2 = 0.0
    max_rel_1e2_point = None
    bmv_max = 0.0
    bmv_point = None
    exceed_count = 0
    bmv_exceed = 0
    entries = 0
    rows = []
    by_channel_delta = {}
    counts_gt_1e4 = 0
    for L in L_values:
        L_float = float(L)
        eta = model.eta_table_iv(L_float) if eta_mode == "table_iv" else model.DEFAULT_FIXED_ETA
        for E in E_values:
            E_float = float(E)
            for ordering, ordering_label in ORDERINGS:
                delta_signed_diffs = {"nu": [], "anti": []}
                for delta in DELTAS:
                    ex_pair = model.exact_pair(L_float, E_float, eta, model.Q13_DEFAULT, delta, ordering)
                    re_pair = model.resummed_pair(L_float, E_float, eta, model.Q13_DEFAULT, delta, ordering)
                    bmv_pair = model.bmv_analytic_pair(L_float, E_float, eta, model.Q13_DEFAULT, delta, ordering)
                    for idx, channel in enumerate(("nu", "anti")):
                        entries += 1
                        signed_diff = re_pair[idx] - ex_pair[idx]
                        delta_signed_diffs[channel].append(float(signed_diff))
                        abs_diff = abs(re_pair[idx] - ex_pair[idx])
                        bmv_diff = abs(bmv_pair[idx] - ex_pair[idx])
                        rel = abs_diff / max(abs(ex_pair[idx]), REL_FLOOR)
                        key = f"{ordering_label}_{channel}_delta_{delta / np.pi:.2f}pi"
                        bucket = by_channel_delta.setdefault(
                            key,
                            {"entries": 0, "max_abs_diff": 0.0, "max_rel_diff_floor": 0.0, "max_bmv_abs_diff": 0.0},
                        )
                        bucket["entries"] += 1
                        bucket["max_abs_diff"] = max(bucket["max_abs_diff"], abs_diff)
                        bucket["max_rel_diff_floor"] = max(bucket["max_rel_diff_floor"], rel)
                        bucket["max_bmv_abs_diff"] = max(bucket["max_bmv_abs_diff"], bmv_diff)
                        if abs_diff > max_abs:
                            max_abs = abs_diff
                            max_abs_point = {
                                "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                "ordering": ordering_label, "delta_radians": float(delta),
                                "delta_over_pi": float(delta / np.pi), "channel": channel,
                                "P_resummed": float(re_pair[idx]), "P_exact": float(ex_pair[idx]),
                                "P_bmv": float(bmv_pair[idx]),
                                "abs_diff": float(abs_diff), "rel_diff_floor_1e-12": float(rel),
                            }
                        if rel > max_rel_floor:
                            max_rel_floor = rel
                            max_rel_floor_point = {
                                "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                "ordering": ordering_label, "delta_radians": float(delta),
                                "channel": channel, "P_resummed": float(re_pair[idx]),
                                "P_exact": float(ex_pair[idx]), "abs_diff": float(abs_diff),
                                "rel_diff_floor_1e-12": float(rel),
                            }
                        if ex_pair[idx] >= 1e-4:
                            counts_gt_1e4 += 1
                            if rel > max_rel_high_p:
                                max_rel_high_p = rel
                                max_rel_high_p_point = {
                                    "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                    "ordering": ordering_label, "delta_radians": float(delta),
                                    "channel": channel, "P_resummed": float(re_pair[idx]),
                                    "P_exact": float(ex_pair[idx]), "abs_diff": float(abs_diff),
                                    "rel_diff_floor_1e-12": float(rel),
                                }
                        if ex_pair[idx] >= 1e-3:
                            if rel > max_rel_1e3:
                                max_rel_1e3 = rel
                                max_rel_1e3_point = {
                                    "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                    "ordering": ordering_label, "delta_radians": float(delta),
                                    "channel": channel, "P_resummed": float(re_pair[idx]),
                                    "P_exact": float(ex_pair[idx]), "abs_diff": float(abs_diff),
                                    "rel_diff_floor_1e-12": float(rel),
                                }
                        if ex_pair[idx] >= 1e-2:
                            if rel > max_rel_1e2:
                                max_rel_1e2 = rel
                                max_rel_1e2_point = {
                                    "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                    "ordering": ordering_label, "delta_radians": float(delta),
                                    "channel": channel, "P_resummed": float(re_pair[idx]),
                                    "P_exact": float(ex_pair[idx]), "abs_diff": float(abs_diff),
                                    "rel_diff_floor_1e-12": float(rel),
                                }
                        if bmv_diff > bmv_max:
                            bmv_max = bmv_diff
                            bmv_point = {
                                "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                "ordering": ordering_label, "delta_radians": float(delta),
                                "delta_over_pi": float(delta / np.pi), "channel": channel,
                                "P_bmv": float(bmv_pair[idx]), "P_exact": float(ex_pair[idx]),
                                "abs_diff": float(bmv_diff),
                            }
                        if abs_diff > THRESHOLD:
                            exceed_count += 1
                        if bmv_diff > THRESHOLD:
                            bmv_exceed += 1
                        if collect_rows:
                            rows.append({
                                "eta_mode": eta_mode, "L_km": L_float, "E_GeV": E_float, "eta": eta,
                                "ordering": ordering_label, "delta_over_pi": float(delta / np.pi),
                                "channel": channel, "P_resummed": float(re_pair[idx]),
                                "P_exact": float(ex_pair[idx]), "P_bmv": float(bmv_pair[idx]),
                                "abs_diff_resummed": float(abs_diff), "rel_diff_resummed": float(rel),
                                "abs_diff_bmv": float(bmv_diff),
                            })
                for channel in ("nu", "anti"):
                    d0, d90, d180, d270 = delta_signed_diffs[channel]
                    a_coef = 0.5 * (d0 + d180)
                    b_coef = 0.5 * (d0 - d180)
                    c_coef = 0.5 * (d90 - d270)
                    cont_max = abs(a_coef) + float(np.hypot(b_coef, c_coef))
                    if cont_max > max_abs_cont:
                        max_abs_cont = cont_max
                        max_abs_cont_point = {
                            "L_km": L_float, "E_GeV": E_float, "eta": eta,
                            "ordering": ordering_label, "channel": channel,
                            "harmonic_a": float(a_coef), "harmonic_b": float(b_coef),
                            "harmonic_c": float(c_coef), "max_abs_diff_over_delta": float(cont_max),
                        }
    assert entries == n_L * n_E * len(ORDERINGS) * len(DELTAS) * 2
    summary = {
        "grid": {
            "n_L": n_L, "n_E": n_E, "L_range_km": [100.0, 4000.0],
            "E_range_GeV": [0.5, 20.0], "L_spacing": "geometric",
            "E_spacing": "geometric", "delta_values_radians": DELTAS,
            "orderings": ["NO", "IO"], "channels": ["nu", "anti"],
            "eta_mode": eta_mode,
            "density_convention": "fixed eta=1.2844" if eta_mode == "fixed" else "Table IV linear interpolation with eta=1.2844 for L<=800 km",
            "fixed_parameters": {
                "sin2_2theta13": model.Q13_DEFAULT,
                "sin2_2theta12": model.SIN2_2TH12_DEFAULT,
                "theta23_radians": model.THETA23_DEFAULT,
                "dm21_eV2": model.DM21_DEFAULT,
                "abs_dm31_eV2": model.ABS_DM31_DEFAULT,
                "phase_constant": model.PHASE_CONSTANT,
                "matter_constant": model.MATTER_CONSTANT,
            },
        },
        "entries_compared": entries,
        "threshold": THRESHOLD,
        "max_abs_difference": float(max_abs),
        "worst_point": max_abs_point,
        "max_abs_difference_continuous_delta": float(max_abs_cont),
        "continuous_delta_worst_point": max_abs_cont_point,
        "pass_5e4_continuous_delta": bool(max_abs_cont <= THRESHOLD),
        "exceed_count": int(exceed_count),
        "exceed_fraction": float(exceed_count / entries),
        "pass_5e4": bool(max_abs <= THRESHOLD),
        "max_relative_difference_floor_1e-12": float(max_rel_floor),
        "max_relative_point": max_rel_floor_point,
        "max_relative_difference_for_P_exact_ge_1e-4": float(max_rel_high_p),
        "max_relative_high_probability_point": max_rel_high_p_point,
        "max_relative_difference_for_P_exact_ge_1e-3": float(max_rel_1e3),
        "max_relative_1e3_point": max_rel_1e3_point,
        "max_relative_difference_for_P_exact_ge_1e-2": float(max_rel_1e2),
        "max_relative_1e2_point": max_rel_1e2_point,
        "count_P_exact_ge_1e-4": int(counts_gt_1e4),
        "by_channel_delta": by_channel_delta,
        "original_bmv_comparison": {
            "max_abs_difference": float(bmv_max),
            "worst_point": bmv_point,
            "exceed_count": int(bmv_exceed),
            "exceed_fraction": float(bmv_exceed / entries),
            "pass_5e4": bool(bmv_max <= THRESHOLD),
        },
    }
    return summary, rows


def write_markdown(path: Path, limits: dict, grids: dict, timing: dict) -> None:
    lines = []
    lines.append("# 1–2 太阳–物质重求和解析公式：验证与全网格结果")
    lines.append("")
    lines.append(
        "本目录按用户确认（operator #265）实现选项 (a) 的 1–2 太阳–物质重求和解析公式："
        "先精确对角化 1–2 太阳–物质子块，再保留 $h''$ 的一阶 $s_{13}$ 耦合（含 $c_{13}$ 与 $O(\\alpha s_{13})$ 项）。"
        "历史常数固定为 1.27、1.52×10⁻⁴，$\\Delta m^2_{21}=5\\times10^{-5}$ eV²、"
        "$|\\Delta m^2_{31}|=3\\times10^{-3}$ eV²、$\\sin^22\\theta_{12}=0.8$、$\\sin^22\\theta_{13}=0.01$、$\\theta_{23}=\\pi/4$。"
    )
    lines.append("")
    lines.append("## 标准极限检查")
    lines.append("")
    lines.append("| 检查 | 数值结果 | 通过 |")
    lines.append("|---|---|---|")
    a0 = limits["alpha_to_zero"]
    lines.append(
        f"| $\\alpha\\to0$：与 BMV 大气项比较（{a0['entries_compared']} 项） | 最大绝对差 `{a0['max_abs_difference_vs_bmv']:.3e}` | {a0['passed']} |"
    )
    s0 = limits["s13_to_zero"]
    lines.append(
        f"| $s_{{13}}\\to0$：与 3×3 精确解比较（{s0['entries_compared']} 项） | 重求和最大差 `{s0['max_abs_difference_resummed_vs_exact']:.3e}`；原 BMV 最大差 `{s0['max_abs_difference_original_bmv_vs_exact']:.3e}` | {s0['passed']} |"
    )
    vac = limits["A_to_zero"]["scaling"]
    vac_text = "; ".join(
        f"q={item['q_sin2_2theta13']:g}: `{item['max_abs_difference_resummed_vs_exact']:.3e}` (BMV `{item['max_abs_difference_original_bmv_vs_exact']:.3e}`)"
        for item in vac
    )
    lines.append(f"| $A\\to0$：残余随 q 缩放 | {vac_text} | {limits['A_to_zero']['passed']} |")
    l0 = limits["L_to_zero"]
    lines.append(f"| $L\\to0$ | 重求和/精确最大差 `{l0['max_abs_difference']:.3e}` | {l0['passed']} |")
    anti = limits["antineutrino_mapping"]
    lines.append(
        f"| 反中微子映射 $P_{{\\bar\\nu}}(\\eta,\\delta)=P_\\nu(-\\eta,-\\delta)$ | 重求和 `{anti['max_abs_difference_resummed']:.3e}`，精确 `{anti['max_abs_difference_exact']:.3e}` | {anti['passed']} |"
    )
    lines.append(f"| U 幺正性 | `{limits['pmns_unitarity_max']:.3e}` | True |")
    lines.append(f"| 可去奇点 $\\hat A\\approx1$ | 有限且 0≤P≤1 | True |")
    lines.append("")
    lines.append("## 全网格最大误差与相对误差")
    lines.append("")
    lines.append(
        "网格为几何等间距；基准网格 50×50，加密检查 200×200；每个 $(L,E)$ 覆盖 NO/IO、$\\delta\\in\\{0,\\pi/2,\\pi,3\\pi/2\\}$、$\\nu/\\bar\\nu$ 全部条目。"
        "相对误差定义为 `|ΔP| / max(P_exact, 1e-12)`，并另报 `P_exact ≥ 10⁻⁴` 子集的最大相对误差。"
        "连续 δ 谐波最大差由 0、π/2、π、3π/2 四个采样值解析重建 `P(δ)=a+b cosδ+c sinδ` 后取 `|a|+√(b²+c²)`，覆盖整个 δ∈[0,2π)。"
    )
    lines.append("")
    lines.append("| 网格 | 密度 | 条目数 | 重求和最大绝对差（4 个 δ） | 连续 δ 谐波最大差 | 通过 5×10⁻⁴ | 超阈值条目 | 最大相对误差（floor 1e-12） | P≥1e-4 最大相对误差 | P≥1e-3 最大相对误差 | P≥1e-2 最大相对误差 | 原 BMV 最大绝对差 |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name, item in grids.items():
        lines.append(
            f"| {item['grid']['n_L']}×{item['grid']['n_E']} | {item['grid']['eta_mode']} | {item['entries_compared']} | "
            f"`{item['max_abs_difference']:.3e}` | `{item['max_abs_difference_continuous_delta']:.3e}` | "
            f"{item['pass_5e4'] and item['pass_5e4_continuous_delta']} | {item['exceed_count']} | "
            f"`{item['max_relative_difference_floor_1e-12']:.3e}` | "
            f"`{item['max_relative_difference_for_P_exact_ge_1e-4']:.3e}` | "
            f"`{item['max_relative_difference_for_P_exact_ge_1e-3']:.3e}` | "
            f"`{item['max_relative_difference_for_P_exact_ge_1e-2']:.3e}` | "
            f"`{item['original_bmv_comparison']['max_abs_difference']:.3e}` |"
        )
    lines.append("")
    lines.append("### 基准 50×50 网格（Table IV 密度）最坏点")
    key = "grid_50x50_table_iv"
    if key in grids:
        worst = grids[key]["worst_point"]
        lines.append(
            f"- L = {worst['L_km']:.6f} km，E = {worst['E_GeV']:.6f} GeV，η = {worst['eta']:.6f}，"
            f"{worst['ordering']} {worst['channel']}，δ = {worst['delta_over_pi']:.3f}π："
            f"P_resummed = {worst['P_resummed']:.9f}，P_exact = {worst['P_exact']:.9f}，"
            f"|ΔP| = {worst['abs_diff']:.3e}。"
        )
    lines.append("")
    lines.append("### 200×200 密集网格（Table IV 密度）最坏点")
    key = "grid_200x200_table_iv"
    if key in grids:
        worst = grids[key]["worst_point"]
        lines.append(
            f"- L = {worst['L_km']:.6f} km，E = {worst['E_GeV']:.6f} GeV，η = {worst['eta']:.6f}，"
            f"{worst['ordering']} {worst['channel']}，δ = {worst['delta_over_pi']:.3f}π："
            f"P_resummed = {worst['P_resummed']:.9f}，P_exact = {worst['P_exact']:.9f}，"
            f"|ΔP| = {worst['abs_diff']:.3e}，相对误差 {worst['rel_diff_floor_1e-12']:.3e}。"
        )
    lines.append("")
    lines.append("### 基准 50×50 分通道最大绝对差（Table IV 密度，重求和 vs 精确）")
    lines.append("")
    lines.append("| 通道 / δ | 条目 | 最大绝对差 | 最大相对误差 | 原 BMV 最大绝对差 |")
    lines.append("|---|---|---|---|---|")
    key = "grid_50x50_table_iv"
    if key in grids:
        for channel_key, bucket in sorted(grids[key]["by_channel_delta"].items()):
            lines.append(
                f"| {channel_key} | {bucket['entries']} | `{bucket['max_abs_diff']:.3e}` | "
                f"`{bucket['max_rel_diff_floor']:.3e}` | `{bucket['max_bmv_abs_diff']:.3e}` |"
            )
    lines.append("")
    lines.append("## 单点耗时参考")
    lines.append("")
    lines.append(
        f"- L=1290 km、E=1.5 GeV、η=1.5122409：重求和中位数 `{timing['resummed_median_ns']:.0f} ns`，"
        f"独立 3×3 `eigh` 中位数 `{timing['exact_eigh_median_ns']:.0f} ns`，"
        f"比值约 `{timing['speed_ratio_exact_over_resummed']:.2f}×`（{timing['note']}）。"
    )
    lines.append("")
    lines.append("## 适用域与限制")
    lines.append("")
    lines.append(
        "- 采用历史常数与常数密度模型；1–2 子块精确对角化，$s_{13}$ 只保留一阶耦合（含 $O(\\alpha s_{13})$ 矩阵项），"
        "因此最坏残余在 $s_{13}^2$ 量级；不包含 PREM 分层密度或现代拟合先验。"
    )
    lines.append(
        "- 该公式在本报告 50×50 与 200×200 网格（两种密度约定、四 δ、NO/IO、ν/ν̄）上达到 ≤5×10⁻⁴；"
        "未声称达到 Lane 5 新理论的 DUNE/T2HK/JUNO ≤10⁻⁶ 指标。"
    )
    lines.append(
        "- 若 $q$ 显著大于 0.01 或要求更严阈值，需要保留 $s_{13}$ 二阶振幅/更多矩阵项；该扩展属于新的近似变更，须另行确认。"
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    print("::orx:: {\"phase\":\"limits\"}", flush=True)
    limits = run_limits_validation()
    write_json(RESULTS / "limits_validation.json", limits)

    print("::orx:: {\"phase\":\"grid_50x50\",\"step\":1,\"of\":5,\"unit\":\"grids\"}", flush=True)
    grid_50_fixed, _ = evaluate_grid(50, 50, "fixed")
    grid_50_table, rows_50_table = evaluate_grid(50, 50, "table_iv", collect_rows=True)

    print("::orx:: {\"phase\":\"grid_200x200\",\"step\":2,\"of\":5,\"unit\":\"grids\"}", flush=True)
    grid_200_fixed, _ = evaluate_grid(200, 200, "fixed")
    grid_200_table, _ = evaluate_grid(200, 200, "table_iv")

    grids = {
        "grid_50x50_fixed": grid_50_fixed,
        "grid_50x50_table_iv": grid_50_table,
        "grid_200x200_fixed": grid_200_fixed,
        "grid_200x200_table_iv": grid_200_table,
    }
    write_json(RESULTS / "grid_benchmark.json", {"grids": grids})

    fieldnames = [
        "eta_mode", "L_km", "E_GeV", "eta", "ordering", "delta_over_pi", "channel",
        "P_resummed", "P_exact", "P_bmv", "abs_diff_resummed", "rel_diff_resummed", "abs_diff_bmv",
    ]
    with (RESULTS / "grid_error_50x50_table_iv.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows_50_table:
            writer.writerow(row)

    print("::orx:: {\"phase\":\"timing\",\"step\":3,\"of\":5,\"unit\":\"grids\"}", flush=True)
    timing = measure_timing()
    write_json(RESULTS / "timing.json", timing)

    for name, item in grids.items():
        assert item["pass_5e4"], f"{name} did not reach 5e-4: {item['max_abs_difference']}"
        assert item["pass_5e4_continuous_delta"], f"{name} continuous-delta max exceeds 5e-4: {item['max_abs_difference_continuous_delta']}"
        assert item["exceed_count"] == 0

    summary = {
        "approved_basis": "operator #265: adopt 1-2 solar-matter resummation proposal (option a)",
        "model": {
            "name": "1-2 solar-matter resummation with first-order s13 coupling from full h'' matrix; c13-retained O(s13^3) variant relative to strict spec 05 (c13=1), using c13 in M13",
            "official_spec05_reference": {
                "owner_run": "57218265-3095-4e28-9a5b-407e3db262b4",
                "fixed_delta_max_abs_diff_200x200_table_iv": 3.5166214422902367e-4,
                "continuous_delta_max_abs_diff_200x200_table_iv": 3.669098471598247e-4,
                "note": "Official acceptance cites spec 05 (c13=1). The c13 factor retained here differs by O(s13^3) in amplitude and lowers the maxima by ~4.2e-5; this run is an independent cross-check only.",
            },
            "constants": {
                "phase_constant": model.PHASE_CONSTANT,
                "matter_constant": model.MATTER_CONSTANT,
                "dm21_eV2": model.DM21_DEFAULT,
                "abs_dm31_eV2": model.ABS_DM31_DEFAULT,
                "sin2_2theta12": model.SIN2_2TH12_DEFAULT,
                "q_sin2_2theta13": model.Q13_DEFAULT,
                "theta23_radians": model.THETA23_DEFAULT,
            },
            "amplitude": "A_mue = A0(1-2 resummed) + A1(first-order s13 from h''); P=|A0+A1|^2",
            "q_domain_checked": "q=0.01 benchmark grid; q=0 limit exact check; q<=0.01 vacuum scaling",
            "validity_note": "s13 first-order amplitude; O(s13^2) residual remains; no PREM layered density, no modern priors.",
        },
        "limits": limits,
        "grids": grids,
        "timing": timing,
        "key_results": {
            "grid_50x50_fixed_max_abs_diff": grid_50_fixed["max_abs_difference"],
            "grid_50x50_table_iv_max_abs_diff": grid_50_table["max_abs_difference"],
            "grid_200x200_fixed_max_abs_diff": grid_200_fixed["max_abs_difference"],
            "grid_200x200_table_iv_max_abs_diff": grid_200_table["max_abs_difference"],
            "max_continuous_delta_abs_diff_all_grids": max(item["max_abs_difference_continuous_delta"] for item in grids.values()),
            "all_four_grids_pass_5e4": all(
                item["pass_5e4"] and item["pass_5e4_continuous_delta"] for item in grids.values()
            ),
            "original_bmv_50x50_table_iv_max_abs_diff": grid_50_table["original_bmv_comparison"]["max_abs_difference"],
        },
        "output_files": [
            "results/resummation_summary.json",
            "results/limits_validation.json",
            "results/grid_benchmark.json",
            "results/grid_error_50x50_table_iv.csv",
            "results/timing.json",
            "results/grid_benchmark.md",
        ],
    }
    write_json(RESULTS / "resummation_summary.json", summary)
    write_markdown(RESULTS / "grid_benchmark.md", limits, grids, timing)

    print("::orx:: {\"phase\":\"summary\",\"step\":5,\"of\":5,\"unit\":\"grids\"}", flush=True)
    for name, item in grids.items():
        print(
            f"{name}: entries={item['entries_compared']} max_abs={item['max_abs_difference']:.6e} "
            f"pass={item['pass_5e4']} exceed={item['exceed_count']} "
            f"max_cont={item['max_abs_difference_continuous_delta']:.6e} "
            f"max_rel={item['max_relative_difference_floor_1e-12']:.3e} "
            f"bmv_max={item['original_bmv_comparison']['max_abs_difference']:.6e}"
        )
    print(
        "limits:",
        "alpha0", f"{limits['alpha_to_zero']['max_abs_difference_vs_bmv']:.3e}",
        "s130", f"{limits['s13_to_zero']['max_abs_difference_resummed_vs_exact']:.3e}",
        "A0_q001", f"{limits['A_to_zero']['scaling'][-1]['max_abs_difference_resummed_vs_exact']:.3e}",
        "anti", f"{limits['antineutrino_mapping']['max_abs_difference_resummed']:.3e}",
    )
    print(
        "timing_ns:",
        f"resummed={timing['resummed_median_ns']:.0f}",
        f"exact={timing['exact_eigh_median_ns']:.0f}",
        f"ratio={timing['speed_ratio_exact_over_resummed']:.2f}",
    )
    print("results directory:", RESULTS)


if __name__ == "__main__":
    main()
