import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = ROOT.parent
DEFAULT_CONFIG = ROOT / "config" / "direction_a_config.json"


def load_config(path=DEFAULT_CONFIG):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def experiment_parameters(config, ordering_name="NO", variant=None):
    fit = config["fit"]
    if variant is not None and variant != fit["variant"]:
        raise ValueError(f"unsupported fit variant: {variant}")
    if ordering_name not in fit["ordering_parameters"]:
        raise ValueError(f"unsupported ordering: {ordering_name}")
    p = fit["ordering_parameters"][ordering_name]
    return {
        "s12sq": p["sin2_theta12"],
        "s13sq": p["sin2_theta13"],
        "s23sq": p["sin2_theta23"],
        "delta": math.radians(p["delta_cp_deg"]),
        "dm21": p["dm21_eV2"],
        "dm31": p["dm31_eV2"],
    }


def mixing_pdg(p):
    s12, c12 = math.sqrt(p["s12sq"]), math.sqrt(1.0 - p["s12sq"])
    s13, c13 = math.sqrt(p["s13sq"]), math.sqrt(1.0 - p["s13sq"])
    s23, c23 = math.sqrt(p["s23sq"]), math.sqrt(1.0 - p["s23sq"])
    ep, em = np.exp(1j * p["delta"]), np.exp(-1j * p["delta"])
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * em],
            [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13],
        ],
        dtype=complex,
    )


def probabilities_from_S(S):
    S_arr = np.asarray(S, dtype=complex)
    return np.abs(np.swapaxes(S_arr, -1, -2)) ** 2


def evolution_constant_density_grid(p, L_km, E_grid, eta, ordering_sign, anti, constants):
    E = np.atleast_1d(np.asarray(E_grid, dtype=float))
    U = mixing_pdg(p)
    V = U.conj() if anti else U
    M = V @ np.diag([0.0, p["dm21"], ordering_sign * abs(p["dm31"])]) @ V.conj().T
    H = np.broadcast_to(M, (E.size, 3, 3)).copy()
    A = (
        constants["matter_coeff_eV2_per_eta_GeV"]
        * eta
        * E
        * (-1.0 if anti else 1.0)
    )
    H[:, 0, 0] += A
    vals, W = np.linalg.eigh(H)
    kappa = 2.0 * constants["phase_coeff"] * L_km / E
    phases = np.exp(-1j * kappa[:, None] * vals)
    S = (W * phases[:, None, :]) @ W.conj().swapaxes(-1, -2)
    return S, probabilities_from_S(S)


def evolution_constant_density(p, L_km, E_GeV, eta, ordering_sign, anti, constants):
    S, P = evolution_constant_density_grid(
        p, L_km, np.array([E_GeV]), eta, ordering_sign, anti, constants
    )
    return S[0], P[0]


def parse_prem_table(path):
    rows = []
    labels = {"mantle", "outer-core", "inner-core"}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped in labels:
            continue
        parts = stripped.split()
        if len(parts) != 6:
            raise ValueError(f"unexpected PREM row: {line!r}")
        rows.append((float(parts[0]), float(parts[3])))
    if not rows or rows[-1][0] != 6371.0:
        raise ValueError("PREM table does not end at 6371 km")
    segments = []
    for i in range(len(rows) - 1):
        z0, rho0 = rows[i]
        z1, rho1 = rows[i + 1]
        if z1 < z0:
            raise ValueError("PREM depths are not monotone")
        if z1 > z0:
            segments.append((z0, z1, rho0, rho1))
    return segments


def prem_data_path(config):
    e2 = config["prem_e2"]
    return REPO_ROOT / "numerical" / "data" / Path(e2["data_path"]).name


def prem_segments(config):
    e2 = config["prem_e2"]
    path = prem_data_path(config)
    actual = sha256_file(path)
    if actual != e2["sha256"]:
        raise ValueError(f"PREM table SHA mismatch: {actual}")
    return parse_prem_table(path)


def chord_depth(s_km, L_km, R_km=6371.0):
    s = np.asarray(s_km, dtype=float)
    if not (0.0 < L_km <= 2.0 * R_km):
        raise ValueError("chord length out of range")
    r_min_sq = max(R_km * R_km - 0.25 * L_km * L_km, 0.0)
    radius = np.sqrt(r_min_sq + (s - 0.5 * L_km) ** 2)
    return R_km - radius


def prem_density_depth(depth, segments):
    depth_arr = np.asarray(depth, dtype=float)
    if np.any(depth_arr < 0.0) or np.any(depth_arr > 6371.0):
        raise ValueError("depth outside PREM range")
    out = np.full(depth_arr.shape, np.nan)
    for i, (z0, z1, rho0, rho1) in enumerate(segments):
        mask = (depth_arr >= z0) & (depth_arr < z1 if i < len(segments) - 1 else depth_arr <= z1)
        out[mask] = rho0 + (rho1 - rho0) * (depth_arr[mask] - z0) / (z1 - z0)
    if np.any(np.isnan(out)):
        raise ValueError("depth outside PREM segments")
    return out


def prem_layer_eta_layers(L_km, n_layers, ye, gauss_order, segments=None, R_km=6371.0):
    if segments is None:
        raise ValueError("segments required")
    nodes, weights = np.polynomial.legendre.leggauss(gauss_order)
    edges = np.linspace(0.0, L_km, n_layers + 1)
    s0 = edges[:-1, None]
    s1 = edges[1:, None]
    samples = 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * nodes[None, :]
    depths = chord_depth(samples, L_km, R_km=R_km)
    densities = prem_density_depth(depths, segments)
    layer_avg = 0.5 * np.sum(densities * weights[None, :], axis=1)
    return ye * layer_avg


def profile_eta_layers(config, experiment_name, n_layers=None, segments=None):
    e2 = config["prem_e2"]
    exp = config["experiments"][experiment_name]
    if segments is None:
        segments = prem_segments(config)
    layers = int(e2["n_layers"] if n_layers is None else n_layers)
    etas = prem_layer_eta_layers(
        float(exp["L_km"]),
        layers,
        float(e2["ye"]),
        int(e2["gauss_order"]),
        segments=segments,
        R_km=float(e2["earth_radius_km"]),
    )
    if etas.shape != (layers,):
        raise RuntimeError("unexpected PREM layer shape")
    return etas


def layered_propagation_grid(p, L_km, E_grid, eta_layers, ordering_sign, anti, constants):
    E = np.atleast_1d(np.asarray(E_grid, dtype=float))
    etas = np.asarray(eta_layers, dtype=float)
    n = etas.size
    if n == 0:
        raise ValueError("empty layer list")
    U = mixing_pdg(p)
    V = U.conj() if anti else U
    M0 = V @ np.diag([0.0, p["dm21"], ordering_sign * abs(p["dm31"])]) @ V.conj().T
    S = np.broadcast_to(np.eye(3, dtype=complex), (E.size, 3, 3)).copy()
    coeff = constants["matter_coeff_eV2_per_eta_GeV"] * (-1.0 if anti else 1.0)
    layer_length = L_km / n
    for eta_l in etas:
        H = np.broadcast_to(M0, (E.size, 3, 3)).copy()
        H[:, 0, 0] += coeff * eta_l * E
        vals, W = np.linalg.eigh(H)
        phases = np.exp(
            -1j * 2.0 * constants["phase_coeff"] * layer_length / E[:, None] * vals
        )
        layer_mat = (W * phases[:, None, :]) @ W.conj().swapaxes(-1, -2)
        S = layer_mat @ S
    return S, probabilities_from_S(S)


def layered_propagation(p, L_km, E_GeV, eta_layers, ordering_sign, anti, constants):
    S, P = layered_propagation_grid(
        p, L_km, np.array([E_GeV]), eta_layers, ordering_sign, anti, constants
    )
    return S[0], P[0]


class Profile:
    def __init__(self, segments):
        if not segments:
            raise ValueError("empty profile")
        self.segments = []
        for a, b, func in segments:
            if b <= a:
                raise ValueError("segment endpoints must increase")
            self.segments.append((float(a), float(b), func))

    def eta(self, s):
        sarr = np.asarray(s, dtype=float)
        scalar = sarr.ndim == 0
        sflat = np.atleast_1d(sarr)
        out = np.full(sflat.shape, np.nan)
        last_pair = self.segments[-1][:2]
        for a, b, func in self.segments:
            mask = (sflat >= a) & ((sflat <= b) if (a, b) == last_pair else (sflat < b))
            if np.any(mask):
                vals = func(sflat[mask])
                if np.ndim(vals) == 0:
                    vals = np.full(np.sum(mask), float(vals))
                out[mask] = vals
        if np.any(np.isnan(out)):
            raise ValueError("profile coordinate outside segments")
        return float(out[0]) if scalar else out.reshape(sarr.shape)

    def mean_eta(self, gauss_order=32):
        nodes, weights = np.polynomial.legendre.leggauss(gauss_order)
        total = 0.0
        for a, b, func in self.segments:
            mid = 0.5 * (a + b)
            half = 0.5 * (b - a)
            vals = func(mid + half * nodes)
            total += half * float(np.sum(weights * vals))
        return total


def prem_chord_profile(L_km, ye, segments, R_km=6371.0):
    r_min_sq = max(R_km * R_km - 0.25 * L_km * L_km, 0.0)
    max_depth = R_km - math.sqrt(r_min_sq)
    half = 0.5 * L_km

    def s_at_depth(z):
        offset_sq = (R_km - z) ** 2 - r_min_sq
        if offset_sq <= 0.0:
            return half
        offset = math.sqrt(offset_sq)
        return half - offset

    parts = []
    for z0, z1, rho0, rho1 in segments:
        if z0 >= max_depth:
            continue
        z_lo = max(z0, 0.0)
        z_hi = min(z1, max_depth)
        if z_hi <= z_lo:
            continue
        s_start = s_at_depth(z_lo)
        s_end = half if z_hi >= max_depth - 1e-9 else s_at_depth(z_hi)
        if z_lo <= 1e-12:
            s_start = 0.0
        intervals = [(s_start, s_end)]
        s_mirror_start = L_km - s_end
        s_mirror_end = L_km - s_start
        if s_mirror_end > s_mirror_start:
            intervals.append((s_mirror_start, s_mirror_end))

        def make_func(zlo=z_lo, zhi=z_hi, r0=rho0, r1=rho1, z00=z0, z11=z1):
            def func(s):
                sarr = np.asarray(s, dtype=float)
                depth = chord_depth(sarr * L_km, L_km, R_km=R_km)
                depth_c = np.clip(depth, zlo, zhi)
                rho = r0 + (r1 - r0) * (depth_c - z00) / (z11 - z00)
                return ye * rho
            return func

        for a, b in intervals:
            if b > a:
                parts.append((a / L_km, b / L_km, make_func()))
    parts.sort(key=lambda item: item[0])
    if abs(parts[0][0]) > 1e-12 or abs(parts[-1][1] - 1.0) > 1e-12:
        raise ValueError("profile does not cover [0,1]")
    for left, right in zip(parts[:-1], parts[1:]):
        if abs(left[1] - right[0]) > 1e-10:
            raise ValueError(f"profile gap between {left[1]} and {right[0]}")
    return Profile(parts)


def commutator(X, Y):
    return X @ Y - Y @ X


def magnus_probabilities(p, L_km, E_GeV, profile, ordering_sign, anti, constants, nmax=4, rtol=1e-11, atol=1e-13):
    U = mixing_pdg(p)
    V = U.conj() if anti else U
    Hv = V @ np.diag([0.0, p["dm21"], ordering_sign * abs(p["dm31"])]) @ V.conj().T
    eta_bar = profile.mean_eta()
    a_signed = constants["matter_coeff_eV2_per_eta_GeV"] * E_GeV * (-1.0 if anti else 1.0)
    a_bar = a_signed * eta_bar
    h_bar = Hv + np.diag([a_bar, 0.0, 0.0])
    lam, W = np.linalg.eigh(h_bar)
    kappa = 2.0 * constants["phase_coeff"] * L_km / E_GeV
    g_mat = W.conj().T @ np.diag([1.0, 0.0, 0.0]) @ W
    freq = kappa * (lam[:, None] - lam[None, :])

    def b_matrix(s, eta_func):
        delta_a = a_signed * (eta_func(s) - eta_bar)
        return -1j * kappa * delta_a * (np.exp(1j * freq * s) * g_mat)

    def unpack(y):
        return [y[k * 9 : (k + 1) * 9].reshape(3, 3) for k in range(nmax)]

    def rhs_for(eta_func):
        def rhs(s, y):
            os = unpack(y)
            zero = np.zeros((3, 3), dtype=complex)
            o = [zero] + os
            b = b_matrix(s, eta_func)
            ds = [b]
            if nmax >= 2:
                ds.append(0.5 * commutator(b, o[1]))
            if nmax >= 3:
                ds.append(0.5 * commutator(b, o[2]) + (1.0 / 12.0) * commutator(o[1], commutator(o[1], b)))
            if nmax >= 4:
                ds.append(
                    0.5 * commutator(b, o[3])
                    + (1.0 / 12.0) * (commutator(o[1], commutator(o[2], b)) + commutator(o[2], commutator(o[1], b)))
                )
            return np.concatenate([term.ravel() for term in ds])

        return rhs

    y = np.zeros(9 * nmax, dtype=complex)
    for a, b, func in profile.segments:
        sol = solve_ivp(rhs_for(func), (a, b), y, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(f"Magnus ODE failed on [{a},{b}]: {sol.message}")
        y = sol.y[:, -1]
    omegas = unpack(y)
    sbar = W @ np.diag(np.exp(-1j * kappa * lam)) @ W.conj().T
    out = {}
    unitarity = {}
    for n in range(1, nmax + 1):
        omega = sum(omegas[:n])
        vals, vecs = np.linalg.eigh(-1j * omega)
        exp_omega = (vecs * np.exp(1j * vals)) @ vecs.conj().T
        S = sbar @ W @ exp_omega @ W.conj().T
        out[n] = probabilities_from_S(S)
        unitarity[n] = float(np.max(np.abs(S.conj().T @ S - np.eye(3))))
    return {
        "probability_by_order": out,
        "unitarity_error_by_order": unitarity,
        "omegas": omegas,
        "eta_bar": eta_bar,
        "kappa": kappa,
        "lambda_eigenvalues": lam,
    }


def magnus_terms_grid(p, L_km, E_grid, eta_layers, ordering_sign, anti, constants, nmax=4, substeps=1):
    E = np.atleast_1d(np.asarray(E_grid, dtype=float))
    etas = np.asarray(eta_layers, dtype=float)
    n_layers = etas.size
    if n_layers == 0:
        raise ValueError("empty layer list")
    eta_bar = float(np.mean(etas))
    U = mixing_pdg(p)
    V = U.conj() if anti else U
    Hv = V @ np.diag([0.0, p["dm21"], ordering_sign * abs(p["dm31"])]) @ V.conj().T
    a_signed = constants["matter_coeff_eV2_per_eta_GeV"] * E * (-1.0 if anti else 1.0)
    Hbar = np.broadcast_to(Hv, (E.size, 3, 3)).copy()
    Hbar[:, 0, 0] += a_signed * eta_bar
    lam, W = np.linalg.eigh(Hbar)
    kappa = 2.0 * constants["phase_coeff"] * L_km / E
    freq = kappa[:, None, None] * (lam[:, :, None] - lam[:, None, :])
    w_e = W[:, 0, :]
    g_mat = np.einsum("ni,nj->nij", w_e.conj(), w_e)
    h = 1.0 / (n_layers * substeps)
    phase = np.ones((E.size, 3, 3), dtype=complex)
    phase_half = np.exp(0.5j * h * freq)
    phase_full = np.exp(1j * h * freq)
    omega = np.zeros((nmax, E.size, 3, 3), dtype=complex)

    def rhs(om_list, b):
        ds = [b]
        if nmax >= 2:
            ds.append(0.5 * commutator(b, om_list[0]))
        if nmax >= 3:
            ds.append(
                0.5 * commutator(b, om_list[1])
                + (1.0 / 12.0) * commutator(om_list[0], commutator(om_list[0], b))
            )
        if nmax >= 4:
            ds.append(
                0.5 * commutator(b, om_list[2])
                + (1.0 / 12.0)
                * (
                    commutator(om_list[0], commutator(om_list[1], b))
                    + commutator(om_list[1], commutator(om_list[0], b))
                )
            )
        return ds

    for eta_l in etas:
        delta_eta = eta_l - eta_bar
        for _ in range(substeps):
            if delta_eta == 0.0:
                phase = phase * phase_full
                continue
            coeff = (-1j * kappa * a_signed * delta_eta)[:, None, None]
            b0 = coeff * phase * g_mat
            phase_mid = phase * phase_half
            bh = coeff * phase_mid * g_mat
            phase_end = phase * phase_full
            bf = coeff * phase_end * g_mat
            k1 = rhs(omega, b0)
            k2 = rhs([omega[i] + 0.5 * h * k1[i] for i in range(nmax)], bh)
            k3 = rhs([omega[i] + 0.5 * h * k2[i] for i in range(nmax)], bh)
            k4 = rhs([omega[i] + h * k3[i] for i in range(nmax)], bf)
            for i in range(nmax):
                omega[i] = omega[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            phase = phase_end

    antihermitian = {}
    for n in range(1, nmax + 1):
        om_n = omega[:n].sum(axis=0)
        antihermitian[n] = float(np.max(np.abs(om_n + om_n.conj().swapaxes(-1, -2))))
    return {
        "omega": omega,
        "W": W,
        "lam": lam,
        "kappa": kappa,
        "eta_bar": eta_bar,
        "antihermitian_error_by_order": antihermitian,
    }


def propagator_from_magnus_grid(magnus, n, scale=1.0):
    omega = magnus["omega"]
    W = magnus["W"]
    lam = magnus["lam"]
    kappa = magnus["kappa"]
    acc = np.zeros_like(omega[0])
    for k in range(n):
        acc = acc + (scale ** (k + 1)) * omega[k]
    anti_err = float(np.max(np.abs(acc + acc.conj().swapaxes(-1, -2))))
    vals, vecs = np.linalg.eigh(-1j * acc)
    exp_acc = (vecs * np.exp(1j * vals)[:, None, :]) @ vecs.conj().swapaxes(-1, -2)
    phase = np.exp(-1j * kappa[:, None] * lam)
    S = (W * phase[:, None, :]) @ exp_acc @ W.conj().swapaxes(-1, -2)
    return S, anti_err


def theory_setup(config, experiment_name, ordering_name="NO", anti=False, variant=None):
    p = experiment_parameters(config, ordering_name, variant=variant)
    exp = config["experiments"][experiment_name]
    ordering_sign = 1 if ordering_name == "NO" else -1
    return p, exp, ordering_sign, anti


def exact_e1_grid(config, experiment_name, E_grid, ordering_name="NO", anti=False, variant=None, eta=None, parameters=None):
    p, exp, ordering_sign, anti = theory_setup(config, experiment_name, ordering_name, anti, variant)
    if parameters is not None:
        p = parameters
    if eta is None:
        eta = float(np.mean(profile_eta_layers(config, experiment_name)))
    return evolution_constant_density_grid(
        p, float(exp["L_km"]), E_grid, eta, ordering_sign, anti, config["constants"]
    )


def exact_e1(config, experiment_name, E_GeV, ordering_name="NO", anti=False, variant=None, eta=None, parameters=None):
    S, P = exact_e1_grid(
        config, experiment_name, np.array([E_GeV]), ordering_name, anti, variant, eta, parameters
    )
    return S[0], P[0]


def exact_e2_grid(config, experiment_name, E_grid, ordering_name="NO", anti=False, variant=None, n_layers=None, eta_layers=None, parameters=None):
    p, exp, ordering_sign, anti = theory_setup(config, experiment_name, ordering_name, anti, variant)
    if parameters is not None:
        p = parameters
    if eta_layers is None:
        eta_layers = profile_eta_layers(config, experiment_name, n_layers=n_layers)
    return layered_propagation_grid(
        p, float(exp["L_km"]), E_grid, eta_layers, ordering_sign, anti, config["constants"]
    )


def exact_e2(config, experiment_name, E_GeV, ordering_name="NO", anti=False, variant=None, n_layers=None, eta_layers=None, parameters=None):
    S, P = exact_e2_grid(
        config, experiment_name, np.array([E_GeV]), ordering_name, anti, variant, n_layers, eta_layers, parameters
    )
    return S[0], P[0]


def theory_probabilities_grid(config, experiment_name, E_grid, ordering_name="NO", anti=False, nmax=None, variant=None, eta_layers=None, parameters=None):
    nmax = nmax or config["magnus"]["primary_order"]
    p, exp, ordering_sign, anti = theory_setup(config, experiment_name, ordering_name, anti, variant)
    if parameters is not None:
        p = parameters
    if eta_layers is None:
        eta_layers = profile_eta_layers(config, experiment_name)
    magnus = magnus_terms_grid(
        p,
        float(exp["L_km"]),
        E_grid,
        eta_layers,
        ordering_sign,
        anti,
        config["constants"],
        nmax=nmax,
        substeps=int(config["magnus"]["rk4_substeps_per_layer"]),
    )
    out_P = {}
    out_S = {}
    unitarity = {}
    antihermitian = {}
    for n in range(1, nmax + 1):
        S, anti_err = propagator_from_magnus_grid(magnus, n)
        P = probabilities_from_S(S)
        out_P[n] = P
        out_S[n] = S
        unitarity[n] = float(np.max(np.abs(S.conj().swapaxes(-1, -2) @ S - np.eye(3))))
        antihermitian[n] = anti_err
    return {
        "probability_by_order": out_P,
        "S_by_order": out_S,
        "unitarity_error_by_order": unitarity,
        "antihermitian_error_by_order": antihermitian,
        "magnus": magnus,
    }


def theory_probabilities(config, experiment_name, E_GeV, ordering_name="NO", anti=False, nmax=None, variant=None, eta_layers=None, parameters=None):
    res = theory_probabilities_grid(
        config,
        experiment_name,
        np.array([E_GeV]),
        ordering_name,
        anti,
        nmax,
        variant,
        eta_layers,
        parameters,
    )
    return {
        "probability_by_order": {n: P[0] for n, P in res["probability_by_order"].items()},
        "unitarity_error_by_order": res["unitarity_error_by_order"],
        "antihermitian_error_by_order": res["antihermitian_error_by_order"],
        "omegas": [omega[0] for omega in res["magnus"]["omega"]],
        "eta_bar": res["magnus"]["eta_bar"],
        "kappa": float(res["magnus"]["kappa"][0]),
        "lambda_eigenvalues": res["magnus"]["lam"][0],
    }
