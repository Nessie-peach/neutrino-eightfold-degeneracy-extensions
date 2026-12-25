from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEG = HERE.parents[1]
REPO = DEG
DEFAULT_CONFIG = HERE.parent / "numerical" / "config.json"
NEW_THEORY_MODULE_PATH = HERE.parent / "numerical" / "magnus_core.py"
PREM_MODEL_PATH = DEG / "numerical" / "prem_model.py"
NUFAST_PY_PATH = HERE / "external" / "NuFast_2024" / "py" / "NuFast.py"
CHANNEL_NAMES = {(0, 0): "ee", (0, 1): "emu", (0, 2): "etau", (1, 0): "mue", (1, 1): "mumu", (1, 2): "mutau", (2, 0): "taue", (2, 1): "taumu", (2, 2): "tautau"}

sys.path.insert(0, str(HERE))
import dmp_reference as dmp


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_config(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def load_prem_model():
    return load_module("lane2_prem_model", PREM_MODEL_PATH)


def profile_eta_bar(config: dict, prem, L_km: float) -> float:
    e2 = config["prem_e2"]
    segments = prem.parse_prem_segments(prem.DATA_PATH)
    etas = prem.chord_layer_etas(
        L_km,
        int(e2["n_layers"]),
        ye=float(e2["ye"]),
        segments=segments,
        gauss_order=int(e2["gauss_order"]),
    )
    return float(np.mean(etas))


def load_nufast_python():
    module = load_module("nufast_public_python", NUFAST_PY_PATH)
    return module


def configure_nufast_python(nufast, config: dict) -> dict:
    before = {
        "eVsqkm_to_GeV_over4": float(nufast.eVsqkm_to_GeV_over4),
        "YerhoE2a": float(nufast.YerhoE2a),
    }
    nufast.eVsqkm_to_GeV_over4 = float(config["constants"]["phase_coeff"])
    nufast.YerhoE2a = float(config["constants"]["matter_coeff_eV2_per_eta_GeV"])
    return before


def nufast_python_matrix(nufast, params: dict, L_km: float, E_GeV: float, eta: float,
                         ye: float, n_newton: int, anti: bool) -> np.ndarray:
    rho = eta / ye
    E_signed = -E_GeV if anti else E_GeV
    delta = math.radians(params["delta_cp_deg"])
    probs = nufast.Probability_Matter_LBL(
        params["sin2_theta12"], params["sin2_theta13"], params["sin2_theta23"],
        delta, params["dm21_eV2"], params["dm31_eV2"],
        L_km, E_signed, rho, ye, n_newton,
    )
    return np.asarray(probs, dtype=float)


def error_record(P_approx: np.ndarray, P_ref: np.ndarray, mask_floor: float = 1e-12) -> dict:
    diff = np.abs(P_approx - P_ref)
    rel = diff / np.maximum(P_ref, mask_floor)
    idx = np.unravel_index(int(np.argmax(diff)), diff.shape)
    ridx = np.unravel_index(int(np.argmax(rel)), rel.shape)
    high = P_ref >= 1e-4
    high_rel = float(np.max(rel[high])) if np.any(high) else 0.0
    return {
        "max_abs": float(diff.max()),
        "max_abs_channel": list(map(int, idx)),
        "max_abs_channel_label": CHANNEL_NAMES[(int(idx[0]), int(idx[1]))],
        "max_abs_P_ref": float(P_ref[idx]),
        "max_abs_P_approx": float(P_approx[idx]),
        "max_rel_floor_1e-12": float(rel.max()),
        "max_rel_channel": list(map(int, ridx)),
        "max_rel_floor_P_ref": float(P_ref[ridx]),
        "max_rel_floor_P_approx": float(P_approx[ridx]),
        "max_rel_for_P_ref_ge_1e-4": high_rel,
        "max_row_sum_error": float(np.max(np.abs(P_approx.sum(axis=1) - 1.0))),
    }


def run_accuracy(config: dict, config_path: Path, prem) -> dict:
    phase_coeff = float(config["constants"]["phase_coeff"])
    matter_coeff = float(config["constants"]["matter_coeff_eV2_per_eta_GeV"])
    ye = float(config["prem_e2"]["ye"])
    nufast = load_nufast_python()
    upstream_constants = configure_nufast_python(nufast, config)
    report = {
        "schema": "hepb-lane5-independent-accuracy-v1",
        "config_path": str(config_path.relative_to(REPO)) if config_path.is_relative_to(REPO) else str(config_path),
        "config_sha256": sha256_file(config_path),
        "config_snapshot": config,
        "constants": {"phase_coeff": phase_coeff, "matter_coeff": matter_coeff, "ye": ye},
        "reference_scope": "E1 constant-density exact 3x3 diagonalization at each experiment's PREM chord-average eta_bar; constant-density algorithm comparison only (E1-E2 profile difference is physical and reported separately by numerical/audit).",
        "nufast_python_upstream_constants": upstream_constants,
        "nufast_python_constants_override": {
            "eVsqkm_to_GeV_over4": phase_coeff,
            "YerhoE2a": matter_coeff,
            "note": "Public NuFast Python module globals overridden to frozen new-theory constants to isolate algorithm error from constant differences; C++/Fortran timing uses upstream compiled constants (speed independent of their values).",
        },
        "methods": {
            "DMP_zeroth": "DMP 2016 zeroth order (Eqs. 2.4.5, 2.5.2, 4.1.1)",
            "DMP_first_W1": "DMP 2016 first-order eigenvector W1 (Eqs. 3.2.5, 3.2.7; full V=U(1+W1) rotation, non-unitary at O(W1^2))",
            "NuFast_N0": "Public NuFast 2024 reference code, N_Newton=0 (config-constant override)",
            "NuFast_N1": "Public NuFast 2024 reference code, N_Newton=1 (config-constant override)",
            "NuFast_N2": "Public NuFast 2024 reference code, N_Newton=2 (config-constant override)",
        },
        "experiments": {},
    }
    channel_rows = []
    for exp_name, exp in config["experiments"].items():
        L_km = float(exp["L_km"])
        energies = np.linspace(float(exp["E_min_GeV"]), float(exp["E_max_GeV"]), int(exp["n_points"]))
        eta_avg = profile_eta_bar(config, prem, L_km)
        exp_record = {
            "L_km": L_km,
            "n_energies": len(energies),
            "E_min_GeV": float(energies[0]),
            "E_max_GeV": float(energies[-1]),
            "eta_bar_from_PREM": eta_avg,
            "rho_uniform_g_cm3": eta_avg / ye,
            "modes": {},
        }
        methods = ["DMP_zeroth", "DMP_first_W1", "NuFast_N0", "NuFast_N1", "NuFast_N2"]
        agg = {
            method: {
                "max_abs": 0.0,
                "max_abs_witness": None,
                "max_rel_floor_1e-12": 0.0,
                "max_rel_floor_witness": None,
                "max_rel_P_ge_1e-4": 0.0,
                "max_row_sum_error": 0.0,
                "channel_max_abs": {CHANNEL_NAMES[(a, b)]: 0.0 for a in range(3) for b in range(3)},
                "channel_max_rel_floor": {CHANNEL_NAMES[(a, b)]: 0.0 for a in range(3) for b in range(3)},
            }
            for method in methods
        }
        for ordering in ("NO", "IO"):
            params = config["fit"]["ordering_parameters"][ordering]
            for mode in ("nu", "nubar"):
                anti = mode == "nubar"
                mode_records = {method: [] for method in methods}
                for E_GeV in energies:
                    E_float = float(E_GeV)
                    S_ref = dmp.exact_propagator(L_km, E_float, eta_avg, params, phase_coeff, matter_coeff, anti=anti)
                    P_ref = dmp.initial_final_probabilities(S_ref)
                    predictions = {}
                    for order, name in ((0, "DMP_zeroth"), (1, "DMP_first_W1")):
                        P_approx, _ = dmp.dmp_probabilities(params, L_km, E_float, eta_avg, phase_coeff, matter_coeff, order=order, anti=anti)
                        predictions[name] = P_approx
                    for N in (0, 1, 2):
                        predictions[f"NuFast_N{N}"] = nufast_python_matrix(nufast, params, L_km, E_float, eta_avg, ye, N, anti)
                    for method, P_approx in predictions.items():
                        rec = error_record(P_approx, P_ref)
                        rec["E_GeV"] = E_float
                        rec["ordering"] = ordering
                        rec["mode"] = mode
                        mode_records[method].append(rec)
                        a = agg[method]
                        if rec["max_abs"] > a["max_abs"]:
                            a["max_abs"] = rec["max_abs"]
                            a["max_abs_witness"] = {
                                "E_GeV": E_float, "ordering": ordering, "mode": mode,
                                "channel": rec["max_abs_channel_label"],
                                "P_exact": rec["max_abs_P_ref"], "P_approx": rec["max_abs_P_approx"],
                                "abs_diff": rec["max_abs"],
                            }
                        if rec["max_rel_floor_1e-12"] > a["max_rel_floor_1e-12"]:
                            a["max_rel_floor_1e-12"] = rec["max_rel_floor_1e-12"]
                            a["max_rel_floor_witness"] = {
                                "E_GeV": E_float, "ordering": ordering, "mode": mode,
                                "channel": rec["max_rel_channel"] and CHANNEL_NAMES[(rec["max_rel_channel"][0], rec["max_rel_channel"][1])],
                                "P_exact": rec["max_rel_floor_P_ref"], "P_approx": rec["max_rel_floor_P_approx"],
                                "rel_diff": rec["max_rel_floor_1e-12"],
                            }
                        a["max_rel_P_ge_1e-4"] = max(a["max_rel_P_ge_1e-4"], rec["max_rel_for_P_ref_ge_1e-4"])
                        a["max_row_sum_error"] = max(a["max_row_sum_error"], rec["max_row_sum_error"])
                        for i in range(3):
                            for j in range(3):
                                label = CHANNEL_NAMES[(i, j)]
                                diff = abs(P_approx[i, j] - P_ref[i, j])
                                rel = diff / max(P_ref[i, j], 1e-12)
                                a["channel_max_abs"][label] = max(a["channel_max_abs"][label], float(diff))
                                a["channel_max_rel_floor"][label] = max(a["channel_max_rel_floor"][label], float(rel))
                exp_record["modes"][f"{ordering}_{mode}"] = {
                    method: {
                        "max_abs": max(r["max_abs"] for r in recs),
                        "max_rel_floor_1e-12": max(r["max_rel_floor_1e-12"] for r in recs),
                    }
                    for method, recs in mode_records.items()
                }
        for method in methods:
            a = agg[method]
            exp_record.setdefault("methods", {})[method] = {
                "max_abs_all_channels_modes_energies": a["max_abs"],
                "worst_point": a["max_abs_witness"],
                "max_rel_floor_1e-12": a["max_rel_floor_1e-12"],
                "worst_relative_point": a["max_rel_floor_witness"],
                "max_rel_for_P_exact_ge_1e-4": a["max_rel_P_ge_1e-4"],
                "max_row_sum_error": a["max_row_sum_error"],
                "channel_max_abs": a["channel_max_abs"],
                "channel_max_rel_floor_1e-12": a["channel_max_rel_floor"],
            }
            for channel, max_abs in a["channel_max_abs"].items():
                channel_rows.append({
                    "experiment": exp_name, "method": method, "channel": channel,
                    "channel_max_abs": max_abs,
                    "channel_max_rel_floor": a["channel_max_rel_floor"][channel],
                })
        report["experiments"][exp_name] = exp_record
    return report, channel_rows


def build_native(force: bool = False) -> dict:
    binaries = [HERE / "build" / name for name in ("dmp_native", "nufast_cpp", "nufast_fortran")]
    if force or any(not p.exists() for p in binaries):
        completed = subprocess.run(["bash", str(HERE / "build_native.sh")], cwd=str(HERE), capture_output=True, text=True)
        if completed.returncode != 0:
            raise RuntimeError("native build failed:\n" + completed.stdout + "\n" + completed.stderr)
    compiler_info = (HERE / "build" / "compiler_info.txt").read_text(encoding="utf-8").strip().splitlines()
    return {"binaries": [str(p.relative_to(HERE)) for p in binaries], "compiler_info": compiler_info}


def parse_native_output(text: str) -> dict:
    result = {"probabilities": [[0.0] * 3 for _ in range(3)]}
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "P":
            result["probabilities"][int(parts[1])][int(parts[2])] = float(parts[3])
        elif parts[0] in ("method", "time_ns_median", "time_ns_mean", "time_ns_p10", "time_ns_p90"):
            if parts[0] == "method":
                result["method"] = " ".join(parts[1:])
            else:
                result[parts[0]] = float(parts[1])
    return result


def run_native_timing(config: dict, prem, n_repeat: int, n_blocks: int, rebuild: bool) -> dict:
    build_info = build_native(force=rebuild)
    phase_coeff = float(config["constants"]["phase_coeff"])
    matter_coeff = float(config["constants"]["matter_coeff_eV2_per_eta_GeV"])
    ye = float(config["prem_e2"]["ye"])
    timing_energies = {"DUNE": 2.5, "T2HK": 0.6, "JUNO": 0.003}
    nufast_native = load_nufast_python()
    rows = []
    for exp_name, exp in config["experiments"].items():
        L_km = float(exp["L_km"])
        eta_avg = profile_eta_bar(config, prem, L_km)
        rho = eta_avg / ye
        E_timing = timing_energies[exp_name]
        params = config["fit"]["ordering_parameters"]["NO"]
        delta = math.radians(params["delta_cp_deg"])
        for order in (0, 1):
            completed = subprocess.run(
                [str(HERE / "build" / "dmp_native"), str(L_km), str(E_timing), str(rho), str(ye),
                 str(params["sin2_theta12"]), str(params["sin2_theta13"]), str(params["sin2_theta23"]),
                 str(delta), str(params["dm21_eV2"]), str(params["dm31_eV2"]), "0", str(order),
                 str(2.0 * phase_coeff), str(matter_coeff), str(n_repeat), str(n_blocks)],
                capture_output=True, text=True, check=True,
            )
            parsed = parse_native_output(completed.stdout)
            P_py, _ = dmp.dmp_probabilities(params, L_km, E_timing, eta_avg, phase_coeff, matter_coeff, order=order, anti=False)
            crosscheck = float(np.max(np.abs(np.asarray(parsed["probabilities"], dtype=float) - P_py)))
            if crosscheck > 1e-12:
                raise RuntimeError(f"DMP native/Python mismatch for {exp_name} order {order}: {crosscheck}")
            rows.append({
                "experiment": exp_name, "L_km": L_km, "E_GeV": E_timing,
                "method": f"DMP_order{order}", "language": "C++", "order_label": "zeroth" if order == 0 else "first_W1",
                "n_repeat": n_repeat, "n_blocks": n_blocks,
                "probability_crosscheck_max_abs_vs_python": crosscheck, **parsed,
            })
        for N in (0, 1, 2):
            completed = subprocess.run(
                [str(HERE / "build" / "nufast_cpp"), str(L_km), str(E_timing), str(rho), str(ye),
                 str(params["sin2_theta12"]), str(params["sin2_theta13"]), str(params["sin2_theta23"]),
                 str(delta), str(params["dm21_eV2"]), str(params["dm31_eV2"]), str(N),
                 str(n_repeat), str(n_blocks)],
                capture_output=True, text=True, check=True,
            )
            parsed = parse_native_output(completed.stdout)
            P_ref = nufast_python_matrix(nufast_native, params, L_km, E_timing, eta_avg, ye, N, False)
            crosscheck = float(np.max(np.abs(np.asarray(parsed["probabilities"], dtype=float) - P_ref)))
            if crosscheck > 1e-12:
                raise RuntimeError(f"NuFast C++/Python mismatch for {exp_name} N={N}: {crosscheck}")
            rows.append({
                "experiment": exp_name, "L_km": L_km, "E_GeV": E_timing,
                "method": f"NuFast_cpp_N{N}", "language": "C++", "order_label": f"N_Newton={N}",
                "n_repeat": n_repeat, "n_blocks": n_blocks,
                "probability_crosscheck_max_abs_vs_python": crosscheck, **parsed,
            })
            stdin_line = " ".join(str(x) for x in [
                L_km, E_timing, rho, ye,
                params["sin2_theta12"], params["sin2_theta13"], params["sin2_theta23"],
                delta, params["dm21_eV2"], params["dm31_eV2"], N, n_repeat, n_blocks,
            ]) + "\n"
            completed = subprocess.run(
                [str(HERE / "build" / "nufast_fortran")], input=stdin_line,
                capture_output=True, text=True, check=True,
            )
            parsed = parse_native_output(completed.stdout)
            P_ref = nufast_python_matrix(nufast_native, params, L_km, E_timing, eta_avg, ye, N, False)
            crosscheck = float(np.max(np.abs(np.asarray(parsed["probabilities"], dtype=float) - P_ref)))
            if crosscheck > 1e-12:
                raise RuntimeError(f"NuFast Fortran/Python mismatch for {exp_name} N={N}: {crosscheck}")
            rows.append({
                "experiment": exp_name, "L_km": L_km, "E_GeV": E_timing,
                "method": f"NuFast_fortran_N{N}", "language": "Fortran", "order_label": f"N_Newton={N}",
                "n_repeat": n_repeat, "n_blocks": n_blocks,
                "probability_crosscheck_max_abs_vs_python": crosscheck, **parsed,
            })
    return {
        "protocol": {
            "model": "uniform density at PREM chord-average eta_bar, NO neutrino, signed E>0; timing energy within frozen experiment range",
            "timing_energies_GeV": timing_energies,
            "n_repeat_per_block": n_repeat,
            "n_blocks": n_blocks,
            "clock": "std::chrono::steady_clock for C++; cpu_time for Fortran",
            "compiler_flags": build_info,
            "note": "Same machine; C++ g++ and Fortran gfortran use matching -O3 -march=native (Fortran additionally -fdefault-real-8 for double precision); cross-language timing labeled by compiler/language. NuFast upstream constants remain fixed (speed independent of their values); DMP native uses frozen config constants.",
        },
        "rows": rows,
    }


def run_python_timing(config: dict, prem, n_repeat: int = 200) -> dict:
    phase_coeff = float(config["constants"]["phase_coeff"])
    matter_coeff = float(config["constants"]["matter_coeff_eV2_per_eta_GeV"])
    ye = float(config["prem_e2"]["ye"])
    nufast = load_nufast_python()
    configure_nufast_python(nufast, config)
    rows = []
    for exp_name, exp in config["experiments"].items():
        L_km = float(exp["L_km"])
        eta_avg = profile_eta_bar(config, prem, L_km)
        params = config["fit"]["ordering_parameters"]["NO"]
        E_timing = {"DUNE": 2.5, "T2HK": 0.6, "JUNO": 0.003}[exp_name]
        times = {}

        def bench(fn):
            for _ in range(5):
                fn()
            samples = []
            for _ in range(n_repeat):
                t0 = time.perf_counter_ns()
                fn()
                samples.append(time.perf_counter_ns() - t0)
            return float(np.median(samples))

        times["Exact_numpy_eigh"] = bench(lambda: dmp.exact_propagator(L_km, E_timing, eta_avg, params, phase_coeff, matter_coeff))
        times["DMP_zeroth_python"] = bench(lambda: dmp.dmp_probabilities(params, L_km, E_timing, eta_avg, phase_coeff, matter_coeff, order=0))
        times["DMP_first_W1_python"] = bench(lambda: dmp.dmp_probabilities(params, L_km, E_timing, eta_avg, phase_coeff, matter_coeff, order=1))
        for N in (0, 1, 2):
            times[f"NuFast_N{N}_python"] = bench(lambda N=N: nufast_python_matrix(nufast, params, L_km, E_timing, eta_avg, ye, N, False))
        for method, median_ns in times.items():
            rows.append({"experiment": exp_name, "E_GeV": E_timing, "method": method, "median_ns": median_ns})
    return {
        "protocol": {"language": "Python 3 / NumPy", "timing": "perf_counter_ns single-call median", "n_repeat": n_repeat,
                     "note": "Pure-Python scalar calls include interpreter overhead; use native timing table for compiled comparison."},
        "rows": rows,
    }


def run_new_theory_timing(config: dict, prem, n_repeat: int = 3, profile_repeat: int = 5) -> dict:
    mc = load_module("lane5_magnus_core_timing", NEW_THEORY_MODULE_PATH)
    params = config["fit"]["ordering_parameters"]["NO"]
    timing_energies = {"DUNE": 2.5, "T2HK": 0.6, "JUNO": 0.003}
    n_layers = int(config["prem_e2"]["n_layers"])
    rows = []
    for exp_name, exp in config["experiments"].items():
        L_km = float(exp["L_km"])
        E_timing = timing_energies[exp_name]
        profile = mc.profile_layers(L_km, config, prem=prem)
        profile_samples = []
        for _ in range(profile_repeat):
            t0 = time.perf_counter_ns()
            mc.profile_layers(L_km, config, prem=prem)
            profile_samples.append(time.perf_counter_ns() - t0)
        samples = []
        last_unit = 0.0
        last_anti = 0.0
        for _ in range(n_repeat):
            t0 = time.perf_counter_ns()
            magnus = mc.magnus_terms(L_km, E_timing, params, config, profile, anti=False)
            S, anti_err = mc.propagator_from_magnus(magnus, 4, L_km, E_timing, config)
            samples.append(time.perf_counter_ns() - t0)
            last_unit = float(np.max(np.abs(S.conj().swapaxes(-1, -2) @ S - np.eye(3))))
            last_anti = float(anti_err)
        rows.append({
            "experiment": exp_name,
            "L_km": L_km,
            "E_GeV": E_timing,
            "n_layers": n_layers,
            "method": "NewTheory_Magnus_n4_python",
            "order": 4,
            "median_ns": float(np.median(samples)),
            "samples_ns": [float(x) for x in samples],
            "profile_build_median_ns": float(np.median(profile_samples)),
            "total_with_profile_median_ns": float(np.median(samples) + np.median(profile_samples)),
            "unitarity_error": last_unit,
            "antihermitian_error": last_anti,
            "n_repeat": n_repeat,
            "profile_repeat": profile_repeat,
        })
    return {
        "protocol": {
            "language": "Python 3 / NumPy (canonical theory-innovation/numerical/magnus_core.py)",
            "method": "new_theory_Magnus_n4: layer-aligned RK4 Magnus Omega1-Omega4 over PREM layers plus propagator_from_magnus",
            "profile": "profile_layers PREM layer profile precomputed outside per-energy call; profile build timing reported separately",
            "timing": "perf_counter_ns single-call median; profile_build_median_ns + median_ns = total_with_profile_median_ns",
            "no_native_version_note": "Canonical new-theory code is Python/NumPy only; no compiled C++/Fortran implementation exists in the frozen tree. Compare same-language Python timings separately and do not present this as a compiled algorithm-limit timing.",
            "n_repeat": n_repeat,
            "profile_repeat": profile_repeat,
        },
        "rows": rows,
    }


def write_markdown(path: Path, accuracy: dict, native: dict, python_timing: dict, new_theory_timing: dict) -> None:
    lines = []
    lines.append("# Lane 5 独立精度与速度对照（DMP 2016 / NuFast 2024）")
    lines.append("")
    lines.append(
        f"- 配置：`{accuracy['config_path']}`（SHA-256 `{accuracy['config_sha256']}`）；冻结常数 "
        f"`phase_coeff={accuracy['constants']['phase_coeff']}`, `matter_coeff={accuracy['constants']['matter_coeff']}`。"
    )
    lines.append(
        "- 精度定义：在冻结的 DUNE/T2HK/JUNO 网格上，对各实验的 PREM 弦平均均匀密度 `eta_bar` 计算 E1 等价 3×3 精确对角化；"
        "逐点比较全部 NO/IO、ν/ν̄ 与九个通道的初始→末态概率（`P[alpha,beta]` 表示初始 α → 末态 β）。"
    )
    lines.append("- 方法阶数标注：" + "；".join(f"`{k}` = {v}" for k, v in accuracy["methods"].items()) + "。")
    lines.append(
        "- 冻结配置未给 NuFast 常数；为隔离算法误差，Python NuFast 模块的常量全局变量设为冻结配置值；"
        "C++/Fortran 原生计时使用上游固定常数（不影响调用速度）。"
    )
    lines.append("")
    lines.append("## 精度结果（对 E1 均匀密度精确解）")
    lines.append("")
    lines.append("| 实验 | 方法 | 全通道最大绝对差 | 最大相对误差 (floor 1e-12) | P≥1e-4 最大相对误差 | 最坏点（排序, mode, E, 通道） |")
    lines.append("|---|---|---|---|---|---|")
    for exp_name, exp in accuracy["experiments"].items():
        for method, item in exp["methods"].items():
            wp = item["worst_point"]
            lines.append(
                f"| {exp_name} | {method} | `{item['max_abs_all_channels_modes_energies']:.3e}` | "
                f"`{item['max_rel_floor_1e-12']:.3e}` | `{item['max_rel_for_P_exact_ge_1e-4']:.3e}` | "
                f"{wp['ordering']} {wp['mode']} {wp['E_GeV']:.6g} GeV {wp['channel']} "
                f"(P_ex={wp['P_exact']:.6g}, P_ap={wp['P_approx']:.6g}) |"
            )
    lines.append("")
    lines.append("### 各实验 PREM 弦平均均匀密度")
    lines.append("")
    lines.append("| 实验 | L (km) | 能量点数 | E 范围 (GeV) | eta_bar | rho_uniform (Ye=0.5) |")
    lines.append("|---|---|---|---|---|---|")
    for exp_name, exp in accuracy["experiments"].items():
        lines.append(
            f"| {exp_name} | {exp['L_km']} | {exp['n_energies']} | {exp['E_min_GeV']}–{exp['E_max_GeV']} | "
            f"{exp['eta_bar_from_PREM']:.6f} | {exp['rho_uniform_g_cm3']:.6f} |"
        )
    lines.append("")
    lines.append("## 原生 C++/Fortran 速度对照")
    lines.append("")
    lines.append(
        f"- 协议：`{native['protocol']['model']}`；每块 `{native['protocol']['n_repeat_per_block']}` 次调用，"
        f"`{native['protocol']['n_blocks']}` 块取中位数与 p10/p90。"
    )
    lines.append(f"- 编译器/选项：{'; '.join(native['protocol']['compiler_flags']['compiler_info'])}；flags `{native['protocol']['compiler_flags']['compiler_info'][0]}` / `{native['protocol']['compiler_flags']['compiler_info'][1]}`。")
    lines.append("")
    lines.append("| 实验 | 方法 | 语言 | 中位数 (ns) | 均值 (ns) | p10 (ns) | p90 (ns) |")
    lines.append("|---|---|---|---|---|---|---|")
    for row in native["rows"]:
        lines.append(
            f"| {row['experiment']} | {row['method']} | {row['language']} | {row['time_ns_median']:.2f} | "
            f"{row['time_ns_mean']:.2f} | {row['time_ns_p10']:.2f} | {row['time_ns_p90']:.2f} |"
        )
    lines.append("")
    lines.append("## 纯 Python 单点调用速度（参考，含解释器开销）")
    lines.append("")
    lines.append("| 实验 | 方法 | 中位数 (ns) |")
    lines.append("|---|---|---|")
    for row in python_timing["rows"]:
        lines.append(f"| {row['experiment']} | {row['method']} | {row['median_ns']:.0f} |")
    lines.append("")
    lines.append("## 新理论 canonical Magnus n=4 Python 参考实现计时")
    lines.append("")
    lines.append(
        f"- 说明：`{new_theory_timing['protocol']['method']}`；{new_theory_timing['protocol']['no_native_version_note']}"
    )
    lines.append(
        f"- 协议：`{new_theory_timing['protocol']['profile']}`；每点 `{new_theory_timing['protocol']['n_repeat']}` 次调用取中位数，profile 构建 `{new_theory_timing['protocol']['profile_repeat']}` 次取中位数。"
    )
    lines.append("")
    lines.append("| 实验 | E (GeV) | 层数 | 单能量传播中位数 (ms) | profile 构建中位数 (ms) | 合计中位数 (ms) | 幺正误差 | anti-Hermitian 误差 |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for row in new_theory_timing["rows"]:
        lines.append(
            f"| {row['experiment']} | {row['E_GeV']:.6g} | {row['n_layers']} | "
            f"{row['median_ns'] / 1e6:.3f} | {row['profile_build_median_ns'] / 1e6:.3f} | "
            f"{row['total_with_profile_median_ns'] / 1e6:.3f} | {row['unitarity_error']:.3e} | {row['antihermitian_error']:.3e} |"
        )
    lines.append("")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--output-dir", type=Path, default=HERE / "results")
    parser.add_argument("--timing-repeat", type=int, default=200000)
    parser.add_argument("--timing-blocks", type=int, default=9)
    parser.add_argument("--python-timing-repeat", type=int, default=200)
    parser.add_argument("--new-theory-repeat", type=int, default=3)
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--skip-native", action="store_true")
    parser.add_argument("--skip-python-timing", action="store_true")
    parser.add_argument("--skip-new-theory-timing", action="store_true")
    args = parser.parse_args()
    config_path = args.config.resolve()
    if not config_path.is_file():
        raise FileNotFoundError(f"frozen config not found: {config_path}")
    config = load_config(config_path)
    prem = load_prem_model()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    print("::orx:: {\"phase\":\"accuracy\"}", flush=True)
    accuracy, channel_rows = run_accuracy(config, config_path, prem)
    with (args.output_dir / "accuracy_channels.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["experiment", "method", "channel", "channel_max_abs", "channel_max_rel_floor"])
        writer.writeheader()
        for row in channel_rows:
            writer.writerow(row)

    native = {"protocol": {}, "rows": []}
    if not args.skip_native:
        print("::orx:: {\"phase\":\"native_timing\"}", flush=True)
        native = run_native_timing(config, prem, args.timing_repeat, args.timing_blocks, args.rebuild)
    python_timing = {"protocol": {}, "rows": []}
    if not args.skip_python_timing:
        print("::orx:: {\"phase\":\"python_timing\"}", flush=True)
        python_timing = run_python_timing(config, prem, args.python_timing_repeat)
    new_theory_timing = {"protocol": {}, "rows": []}
    if not args.skip_new_theory_timing:
        print("::orx:: {\"phase\":\"new_theory_timing\"}", flush=True)
        new_theory_timing = run_new_theory_timing(config, prem, args.new_theory_repeat)

    payload = {
        "accuracy": accuracy,
        "native_timing": native,
        "python_timing": python_timing,
        "new_theory_timing": new_theory_timing,
    }
    (args.output_dir / "comparison_report.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    write_markdown(args.output_dir / "comparison_report.md", accuracy, native, python_timing, new_theory_timing)

    print("::orx:: {\"phase\":\"summary\"}", flush=True)
    for exp_name, exp in accuracy["experiments"].items():
        print(f"{exp_name}: eta_bar={exp['eta_bar_from_PREM']:.8f} rho_uniform={exp['rho_uniform_g_cm3']:.8f}")
        for method, item in exp["methods"].items():
            print(
                f"  {method}: max_abs={item['max_abs_all_channels_modes_energies']:.6e} "
                f"max_rel={item['max_rel_floor_1e-12']:.3e} worst={item['worst_point']['ordering']} "
                f"{item['worst_point']['mode']} E={item['worst_point']['E_GeV']:.6g} {item['worst_point']['channel']}"
            )
    if native["rows"]:
        print("native timing DUNE NO nu (ns median):")
        for row in native["rows"]:
            if row["experiment"] == "DUNE":
                print(f"  {row['method']}: median={row['time_ns_median']:.2f} p10={row['time_ns_p10']:.2f} p90={row['time_ns_p90']:.2f}")
    if new_theory_timing["rows"]:
        print("canonical new-theory Magnus n=4 Python timing (ms median):")
        for row in new_theory_timing["rows"]:
            print(
                f"  {row['experiment']}: E={row['E_GeV']} magnus={row['median_ns']/1e6:.3f} ms "
                f"profile={row['profile_build_median_ns']/1e6:.3f} ms total={row['total_with_profile_median_ns']/1e6:.3f} ms"
            )
    print("results:", args.output_dir)


if __name__ == "__main__":
    main()
