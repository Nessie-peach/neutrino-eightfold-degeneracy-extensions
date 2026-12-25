from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

EARTH_RADIUS_KM = 6371.0
PREM_LABELS = ("mantle", "outer-core", "inner-core")
PREM_PATH = Path(__file__).resolve().parents[2] / "numerical" / "data" / "prem_obspy_92fd028.nd"


def pmns_matrix(theta12, theta13, theta23, delta):
    s12, s13, s23 = math.sin(theta12), math.sin(theta13), math.sin(theta23)
    c12, c13, c23 = math.cos(theta12), math.cos(theta13), math.cos(theta23)
    eid = np.exp(1j * delta)
    emid = np.exp(-1j * delta)
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * emid],
            [
                -s12 * c23 - c12 * s23 * s13 * eid,
                c12 * c23 - s12 * s23 * s13 * eid,
                s23 * c13,
            ],
            [
                s12 * s23 - c12 * c23 * s13 * eid,
                -c12 * s23 - s12 * c23 * s13 * eid,
                c23 * c13,
            ],
        ],
        dtype=complex,
    )


def comm(a, b):
    return a @ b - b @ a


def vacuum_hamiltonian(params, ordering, anti=False):
    theta12 = math.asin(math.sqrt(params["sin2_theta12"]))
    theta13 = math.asin(math.sqrt(params["sin2_theta13"]))
    theta23 = math.asin(math.sqrt(params["sin2_theta23"]))
    delta = params["delta_cp_rad"]
    u = pmns_matrix(theta12, theta13, theta23, delta)
    if anti:
        u = u.conj()
    dm21 = params["dm21_eV2"]
    abs_dm31 = params["abs_dm31_eV2"]
    dm31 = abs_dm31 if ordering == 1 else -abs_dm31
    return u @ np.diag([0.0, dm21, dm31]) @ u.conj().T


def exact_constant_density_unitary(params, L_km, E_GeV, eta, ordering, anti=False):
    u = vacuum_hamiltonian(params, ordering, anti=anti)
    potential = params["matter_constant"] * eta * E_GeV
    if anti:
        potential = -potential
    H = u + np.diag([potential, 0.0, 0.0])
    kappa = 2.0 * params["phase_constant"] * L_km / E_GeV
    vals, vecs = np.linalg.eigh(H)
    return (vecs * np.exp(-1j * kappa * vals)) @ vecs.conj().T


def parse_prem_segments(path=PREM_PATH):
    rows = []
    for line in Path(path).read_text().splitlines():
        stripped = line.strip()
        if not stripped or stripped in PREM_LABELS:
            continue
        parts = stripped.split()
        if len(parts) != 6:
            raise ValueError(f"unexpected PREM row: {line!r}")
        rows.append((float(parts[0]), float(parts[3])))
    segments = []
    for i in range(len(rows) - 1):
        z0, rho0 = rows[i]
        z1, rho1 = rows[i + 1]
        if z1 > z0:
            segments.append((z0, z1, rho0, rho1))
        elif z1 < z0:
            raise ValueError("PREM depths are not monotone")
    if rows[-1][0] != EARTH_RADIUS_KM:
        raise ValueError("PREM table does not end at 6371 km")
    return segments


def prem_density_depth(depth_km, segments):
    depth = np.asarray(depth_km, dtype=float)
    out = np.empty_like(depth)
    for i, (z0, z1, rho0, rho1) in enumerate(segments):
        if i == len(segments) - 1:
            mask = (depth >= z0) & (depth <= z1)
        else:
            mask = (depth >= z0) & (depth < z1)
        out[mask] = rho0 + (rho1 - rho0) * (depth[mask] - z0) / (z1 - z0)
    if np.any(~np.isfinite(out)):
        raise ValueError("depth outside PREM segments")
    return out


def chord_depth(s_km, L_km, radius_km=EARTH_RADIUS_KM):
    s = np.asarray(s_km, dtype=float)
    if not (0.0 < L_km <= 2.0 * radius_km):
        raise ValueError("chord length out of range")
    r_min_sq = max(radius_km * radius_km - 0.25 * L_km * L_km, 0.0)
    return radius_km - np.sqrt(r_min_sq + (s - 0.5 * L_km) ** 2)


def prem_layers(L_km, n_layers, ye, segments, gauss_order=4):
    nodes, weights = np.polynomial.legendre.leggauss(gauss_order)
    edges = np.linspace(0.0, L_km, n_layers + 1)
    s0 = edges[:-1, None]
    s1 = edges[1:, None]
    samples = 0.5 * (s0 + s1) + 0.5 * (s1 - s0) * nodes[None, :]
    densities = prem_density_depth(chord_depth(samples, L_km), segments)
    etas = ye * 0.5 * np.sum(densities * weights[None, :], axis=1)
    widths = np.diff(edges) / L_km
    return etas, widths


def exact_layered_unitary(params, L_km, E_GeV, layer_etas, layer_widths, ordering, anti=False):
    u = vacuum_hamiltonian(params, ordering, anti=anti)
    kappa = 2.0 * params["phase_constant"] * L_km / E_GeV
    sign = -1.0 if anti else 1.0
    potentials = sign * params["matter_constant"] * E_GeV * layer_etas
    projector = np.diag([1.0, 0.0, 0.0])
    hs = u[None, :, :] + potentials[:, None, None] * projector[None, :, :]
    vals, vecs = np.linalg.eigh(hs)
    phases = np.exp(-1j * kappa * vals * layer_widths[:, None])
    layer_mats = np.einsum("lij,lj,lkj->lik", vecs, phases, vecs.conj())
    total = np.eye(3, dtype=complex)
    for matrix in layer_mats:
        total = matrix @ total
    return total


def magnus_expansion_smooth(params, L_km, E_GeV, profile, ordering, anti=False, nmax=4, rtol=1e-12, atol=1e-14):
    u = vacuum_hamiltonian(params, ordering, anti=anti)
    kappa = 2.0 * params["phase_constant"] * L_km / E_GeV
    nodes, weights = np.polynomial.legendre.leggauss(128)
    s_nodes = 0.5 * (nodes + 1.0)
    a_vals = np.array([params["matter_constant"] * E_GeV * profile(float(s)) for s in s_nodes])
    if anti:
        a_vals = -a_vals
    a_bar = 0.5 * float(np.sum(weights * a_vals))
    h_bar = u + np.diag([a_bar, 0.0, 0.0])
    vals, vecs = np.linalg.eigh(h_bar)
    element = np.outer(vecs[0, :].conj(), vecs[0, :])
    delta_lam = vals[:, None] - vals[None, :]

    def x_matrix(s):
        a_s = params["matter_constant"] * E_GeV * profile(float(s))
        if anti:
            a_s = -a_s
        ehat = element * np.exp(1j * kappa * s * delta_lam)
        return -1j * kappa * (a_s - a_bar) * ehat

    def rhs(s, y):
        omegas = [y[k * 9 : (k + 1) * 9].reshape(3, 3) for k in range(nmax)]
        padded = omegas + [np.zeros((3, 3), dtype=complex)] * (4 - nmax)
        x = x_matrix(s)
        d1 = x
        d2 = -0.5 * comm(padded[0], x)
        d3 = -0.5 * comm(padded[1], x) + (1.0 / 12.0) * comm(padded[0], comm(padded[0], x))
        d4 = (
            -0.5 * comm(padded[2], x)
            + (1.0 / 12.0)
            * (comm(padded[0], comm(padded[1], x)) + comm(padded[1], comm(padded[0], x)))
        )
        derivatives = [d1, d2, d3, d4][:nmax]
        return np.concatenate([d.ravel() for d in derivatives])

    sol = solve_ivp(
        rhs,
        [0.0, 1.0],
        np.zeros(9 * nmax, dtype=complex),
        method="DOP853",
        rtol=rtol,
        atol=atol,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    omegas = [sol.y[k * 9 : (k + 1) * 9, -1].reshape(3, 3) for k in range(nmax)]
    base = (vecs * np.exp(-1j * kappa * vals)) @ vecs.conj().T
    results = {}
    cumulative = np.zeros((3, 3), dtype=complex)
    for n in range(1, nmax + 1):
        cumulative = cumulative + omegas[n - 1]
        interaction = vecs @ expm(cumulative) @ vecs.conj().T
        results[n] = base @ interaction
    return results, omegas


def magnus_expansion_layered(params, L_km, E_GeV, layer_etas, layer_widths, ordering, anti=False, nmax=4, substeps=4):
    u = vacuum_hamiltonian(params, ordering, anti=anti)
    kappa = 2.0 * params["phase_constant"] * L_km / E_GeV
    sign = -1.0 if anti else 1.0
    a_layers = sign * params["matter_constant"] * E_GeV * layer_etas
    a_bar = float(np.sum(a_layers * layer_widths))
    h_bar = u + np.diag([a_bar, 0.0, 0.0])
    vals, vecs = np.linalg.eigh(h_bar)
    element = np.outer(vecs[0, :].conj(), vecs[0, :])
    delta_lam = vals[:, None] - vals[None, :]
    deltas = a_layers - a_bar

    def x_at(s, delta_a):
        return (-1j * kappa * delta_a) * element * np.exp(1j * kappa * s * delta_lam)

    def rhs(s, y, delta_a):
        omegas = y.reshape(nmax, 3, 3)
        padded = [omegas[k] for k in range(nmax)] + [np.zeros((3, 3), dtype=complex)] * (4 - nmax)
        x = x_at(s, delta_a)
        d1 = x
        d2 = -0.5 * comm(padded[0], x)
        d3 = -0.5 * comm(padded[1], x) + (1.0 / 12.0) * comm(padded[0], comm(padded[0], x))
        d4 = (
            -0.5 * comm(padded[2], x)
            + (1.0 / 12.0)
            * (comm(padded[0], comm(padded[1], x)) + comm(padded[1], comm(padded[0], x)))
        )
        return np.stack([d1, d2, d3, d4][:nmax])

    y = np.zeros((nmax, 3, 3), dtype=complex)
    left = 0.0
    for delta_a, width in zip(deltas, layer_widths):
        h = float(width) / substeps
        for step in range(substeps):
            s = left + step * h
            k1 = rhs(s, y, delta_a)
            k2 = rhs(s + 0.5 * h, y + 0.5 * h * k1, delta_a)
            k3 = rhs(s + 0.5 * h, y + 0.5 * h * k2, delta_a)
            k4 = rhs(s + h, y + h * k3, delta_a)
            y = y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        left += float(width)
    base = (vecs * np.exp(-1j * kappa * vals)) @ vecs.conj().T
    results = {}
    cumulative = np.zeros((3, 3), dtype=complex)
    for n in range(1, nmax + 1):
        cumulative = cumulative + y[n - 1]
        results[n] = base @ (vecs @ expm(cumulative) @ vecs.conj().T)
    return results, y


def exact_profile_unitary_ode(params, L_km, E_GeV, profile, ordering, anti=False, rtol=1e-12, atol=1e-14):
    u = vacuum_hamiltonian(params, ordering, anti=anti)
    kappa = 2.0 * params["phase_constant"] * L_km / E_GeV

    def rhs(s, y):
        a_s = params["matter_constant"] * E_GeV * profile(float(s))
        if anti:
            a_s = -a_s
        h = u + np.diag([a_s, 0.0, 0.0])
        return (-1j * kappa * (h @ y.reshape(3, 3))).ravel()

    sol = solve_ivp(
        rhs,
        [0.0, 1.0],
        np.eye(3, dtype=complex).ravel(),
        method="DOP853",
        rtol=rtol,
        atol=atol,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1].reshape(3, 3)


def probability_matrix(unitary):
    return np.abs(unitary) ** 2


def self_test():
    params = {
        "phase_constant": 1.267,
        "matter_constant": 1.52e-4,
        "dm21_eV2": 7.451e-5,
        "abs_dm31_eV2": 2.514e-3,
        "sin2_theta12": 0.3039,
        "sin2_theta13": 0.02240,
        "sin2_theta23": 0.480,
        "delta_cp_rad": math.radians(207.0),
    }
    L_km = 1300.0
    E_GeV = 2.5
    base = 3.0
    profile_base = lambda s: base * (1.0 + 0.12 * math.sin(2.0 * math.pi * s) + 0.05 * math.cos(5.0 * math.pi * s))
    rows = {}
    for lam in (0.8, 0.4, 0.2):
        profile = lambda s, lam=lam: base + lam * (profile_base(s) - base)
        exact_scaled = exact_profile_unitary_ode(
            params, L_km, E_GeV, profile, ordering=1, anti=False, rtol=1e-13, atol=1e-15
        )
        results, _ = magnus_expansion_smooth(
            params, L_km, E_GeV, profile, ordering=1, anti=False, nmax=4, rtol=1e-13, atol=1e-15
        )
        rows[lam] = {n: float(np.max(np.abs(results[n] - exact_scaled))) for n in range(1, 5)}
    slopes = {}
    for n in range(1, 5):
        x = np.log([0.8, 0.4])
        y = np.log([rows[0.8][n], rows[0.4][n]])
        slopes[n] = float((y[1] - y[0]) / (x[1] - x[0]))
    for lam, vals in rows.items():
        print("lambda", lam, {n: f"{v:.3e}" for n, v in vals.items()})
    print("slopes n=1..4", slopes)
    return rows, slopes


if __name__ == "__main__":
    self_test()
