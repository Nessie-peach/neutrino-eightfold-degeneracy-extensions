import importlib.util
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NEUTRINO_DIR = HERE.parents[1]
LANE2_NUMERICAL = NEUTRINO_DIR / "numerical"


def load_config(path=None):
    if path is None:
        path = HERE / "config.json"
    return json.loads(Path(path).read_text())


def load_prem_model():
    spec = importlib.util.spec_from_file_location(
        "lane2_prem_model", LANE2_NUMERICAL / "prem_model.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def angles_from_params(params):
    theta12 = math.asin(math.sqrt(params["sin2_theta12"]))
    theta13 = math.asin(math.sqrt(params["sin2_theta13"]))
    theta23 = math.asin(math.sqrt(params["sin2_theta23"]))
    delta = math.radians(params["delta_cp_deg"])
    return theta12, theta13, theta23, delta


def pmns_matrix(theta12, theta13, theta23, delta):
    s12, s13, s23 = math.sin(theta12), math.sin(theta13), math.sin(theta23)
    c12, c13, c23 = math.cos(theta12), math.cos(theta13), math.cos(theta23)
    ep = np.exp(1j * delta)
    em = np.exp(-1j * delta)
    return np.array(
        [
            [c13 * c12, c13 * s12, s13 * em],
            [
                -c23 * s12 - s13 * s23 * c12 * ep,
                c23 * c12 - s13 * s23 * s12 * ep,
                c13 * s23,
            ],
            [
                s23 * s12 - s13 * c23 * c12 * ep,
                -s23 * c12 - s13 * c23 * s12 * ep,
                c13 * c23,
            ],
        ],
        dtype=complex,
    )


def profile_layers(L_km, cfg, prec_layer_count=None, prem=None):
    if prem is None:
        prem = load_prem_model()
    e2 = cfg["prem_e2"]
    n_layers = int(e2["n_layers"] if prec_layer_count is None else prec_layer_count)
    segments = prem.parse_prem_segments(prem.DATA_PATH)
    etas = prem.chord_layer_etas(
        L_km,
        n_layers,
        ye=float(e2["ye"]),
        segments=segments,
        gauss_order=int(e2["gauss_order"]),
    )
    if etas.shape != (n_layers,):
        raise RuntimeError("unexpected PREM layer shape")
    eta_bar = float(np.mean(etas))
    return {"n_layers": n_layers, "etas": etas, "eta_bar": eta_bar}


def hamiltonian_constant(L_km, E_GeV, params, cfg, eta, ordering, anti=False):
    theta12, theta13, theta23, delta = angles_from_params(params)
    U = pmns_matrix(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    masses = np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]])
    H = V @ masses @ V.conj().T
    A = (
        cfg["constants"]["matter_coeff_eV2_per_eta_GeV"]
        * eta
        * E_GeV
        * (-1.0 if anti else 1.0)
    )
    H = H + np.diag([A, 0.0, 0.0])
    if ordering not in ("NO", "IO"):
        raise ValueError(ordering)
    return H, U


def e1_propagator(L_km, E_GeV, params, cfg, eta, anti=False):
    H, _ = hamiltonian_constant(L_km, E_GeV, params, cfg, eta, "NO", anti)
    vals, W = np.linalg.eigh(H)
    kappa = 2.0 * cfg["constants"]["phase_coeff"] * L_km / E_GeV
    phases = np.exp(-1j * kappa * vals)
    return (W * phases) @ W.conj().T


def e1_batch(L_km, E_grid, params, cfg, eta, anti=False):
    E = np.atleast_1d(np.asarray(E_grid, dtype=float))
    theta12, theta13, theta23, delta = angles_from_params(params)
    U = pmns_matrix(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    masses = np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]])
    M0 = V @ masses @ V.conj().T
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


def e2_propagator_layers(L_km, E_GeV, params, cfg, eta_layers, anti=False):
    E = np.atleast_1d(np.asarray(E_GeV, dtype=float))
    theta12, theta13, theta23, delta = angles_from_params(params)
    U = pmns_matrix(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    masses = np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]])
    M0 = V @ masses @ V.conj().T
    nL = len(eta_layers)
    S = np.broadcast_to(np.eye(3, dtype=complex), (E.size, 3, 3)).copy()
    kappa = 2.0 * cfg["constants"]["phase_coeff"] * L_km / E
    coeff = cfg["constants"]["matter_coeff_eV2_per_eta_GeV"] * (-1.0 if anti else 1.0)
    for eta in eta_layers:
        H = np.broadcast_to(M0, (E.size, 3, 3)).copy()
        H[:, 0, 0] += coeff * eta * E
        vals, W = np.linalg.eigh(H)
        layer_phase = np.exp(-1j * kappa[:, None] * vals / nL)
        layer_S = (W * layer_phase[:, None, :]) @ W.conj().swapaxes(-1, -2)
        S = layer_S @ S
    return S


def e2_propagator_profile(L_km, E_GeV, params, cfg, profile, anti=False, scale=1.0):
    etas = profile["etas"]
    eta_bar = profile["eta_bar"]
    if scale == 1.0:
        scaled = etas
    else:
        scaled = eta_bar + scale * (etas - eta_bar)
    return e2_propagator_layers(L_km, E_GeV, params, cfg, scaled, anti=anti)


def _comm(A, B):
    return A @ B - B @ A


def magnus_terms(L_km, E_GeV, params, cfg, profile, anti=False):
    E = np.atleast_1d(np.asarray(E_GeV, dtype=float))
    etas = profile["etas"]
    eta_bar = profile["eta_bar"]
    n_layers = profile["n_layers"]
    theta12, theta13, theta23, delta = angles_from_params(params)
    U = pmns_matrix(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    masses = np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]])
    M0 = V @ masses @ V.conj().T
    coeff = cfg["constants"]["matter_coeff_eV2_per_eta_GeV"] * (-1.0 if anti else 1.0)
    matter = cfg["constants"]["matter_coeff_eV2_per_eta_GeV"]
    kappa = 2.0 * cfg["constants"]["phase_coeff"] * L_km / E
    Hbar = np.broadcast_to(M0, (E.size, 3, 3)).copy()
    Hbar[:, 0, 0] += cfg["constants"]["matter_coeff_eV2_per_eta_GeV"] * eta_bar * E * (-1.0 if anti else 1.0)
    lam, W = np.linalg.eigh(Hbar)
    # Ueig = W^dagger |e><e| W = outer(conj(W[e,:]), W[e,:])
    w_e = W[:, 0, :]
    Ueig = np.einsum("ni,nj->nij", w_e.conj(), w_e)
    dlam = kappa[:, None, None] * (lam[:, :, None] - lam[:, None, :])
    substeps = int(cfg["magnus"].get("rk4_substeps_per_layer", 1))
    total_steps = n_layers * substeps
    h = 1.0 / total_steps
    dP_half = np.exp(0.5j * h * dlam)
    dP_full = np.exp(1j * h * dlam)
    P = np.ones((E.size, 3, 3), dtype=complex)
    Omega = np.zeros((4, E.size, 3, 3), dtype=complex)

    def rhs(Om, K):
        O1, O2, O3 = Om[0], Om[1], Om[2]
        C1 = _comm(O1, K)
        C2 = _comm(O2, K)
        C3 = _comm(O3, K)
        d1 = K
        d2 = -0.5 * C1
        d3 = -0.5 * C2 + (1.0 / 12.0) * _comm(O1, C1)
        d4 = -0.5 * C3 + (1.0 / 12.0) * (
            _comm(O1, C2) + _comm(O2, C1)
        )
        return np.array([d1, d2, d3, d4])

    layer_index = 0
    for layer in range(n_layers):
        eta_l = etas[layer]
        # signed delta A in eV^2 for this layer and each energy
        deltaA = coeff * (eta_l - eta_bar) * E
        if np.all(deltaA == 0.0):
            # still advance P phases exactly across skipped layer
            for _ in range(substeps):
                P = P * dP_full
            continue
        C = (-1j * kappa * deltaA)[:, None, None]
        for _ in range(substeps):
            K0 = C * (Ueig * P)
            Ph = P * dP_half
            Km = C * (Ueig * Ph)
            Pn = P * dP_full
            Ke = C * (Ueig * Pn)
            k1 = rhs(Omega, K0)
            k2 = rhs(Omega + 0.5 * h * k1, Km)
            k3 = rhs(Omega + 0.5 * h * k2, Km)
            k4 = rhs(Omega + h * k3, Ke)
            Omega = Omega + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            P = Pn
        layer_index += 1
    return {"Omega": Omega, "W": W, "lam": lam, "kappa": kappa, "Ueig": Ueig}


def propagator_from_magnus(magnus, order, L_km, E_GeV, cfg, scale=1.0):
    E = np.atleast_1d(np.asarray(E_GeV, dtype=float))
    Omega = magnus["Omega"]
    W = magnus["W"]
    lam = magnus["lam"]
    kappa = magnus["kappa"]
    acc = np.zeros((E.size, 3, 3), dtype=complex)
    for k in range(order):
        acc = acc + (scale ** (k + 1)) * Omega[k]
    # verify anti-Hermiticity
    anti_err = float(np.max(np.abs(acc + acc.conj().swapaxes(-1, -2))))
    H_eff = -1j * acc
    vals, vecs = np.linalg.eigh(H_eff)
    expO = (vecs * np.exp(1j * vals)[:, None, :]) @ vecs.conj().swapaxes(-1, -2)
    base_phase = np.exp(-1j * kappa[:, None] * lam)
    S = (W * base_phase[:, None, :]) @ expO @ W.conj().swapaxes(-1, -2)
    return S, anti_err


def probabilities_from_propagator(S):
    return np.abs(S) ** 2
