from __future__ import annotations

import math

import numpy as np


def angles(params: dict) -> tuple[float, float, float, float]:
    theta12 = math.asin(math.sqrt(params["sin2_theta12"]))
    theta13 = math.asin(math.sqrt(params["sin2_theta13"]))
    theta23 = math.asin(math.sqrt(params["sin2_theta23"]))
    delta = math.radians(params["delta_cp_deg"])
    return theta12, theta13, theta23, delta


def pmns_pdg(theta12: float, theta13: float, theta23: float, delta: float) -> np.ndarray:
    s12, s13, s23 = math.sin(theta12), math.sin(theta13), math.sin(theta23)
    c12, c13, c23 = math.cos(theta12), math.cos(theta13), math.cos(theta23)
    ep = np.exp(1j * delta)
    em = np.exp(-1j * delta)
    return np.array(
        [
            [c13 * c12, c13 * s12, s13 * em],
            [-c23 * s12 - s13 * s23 * c12 * ep, c23 * c12 - s13 * s23 * s12 * ep, c13 * s23],
            [s23 * s12 - s13 * c23 * c12 * ep, -s23 * c12 - s13 * c23 * s12 * ep, c13 * c23],
        ],
        dtype=complex,
    )


def exact_propagator(L_km: float, E_GeV: float, eta: float, params: dict,
                     phase_coeff: float, matter_coeff: float, anti: bool = False) -> np.ndarray:
    theta12, theta13, theta23, delta = angles(params)
    U = pmns_pdg(theta12, theta13, theta23, delta)
    V = U.conj() if anti else U
    H = V @ np.diag([0.0, params["dm21_eV2"], params["dm31_eV2"]]) @ V.conj().T
    A = matter_coeff * eta * E_GeV * (-1.0 if anti else 1.0)
    H = H + np.diag([A, 0.0, 0.0])
    vals, W = np.linalg.eigh(H)
    kappa = 2.0 * phase_coeff * L_km / E_GeV
    phases = np.exp(-1j * kappa * vals)
    return (W * phases) @ W.conj().T


def initial_final_probabilities(S: np.ndarray) -> np.ndarray:
    return np.abs(S.T) ** 2


def dmp_terms(params: dict, E_GeV: float, eta: float, matter_coeff: float, anti: bool = False) -> dict:
    s12sq = params["sin2_theta12"]
    s13sq = params["sin2_theta13"]
    s23sq = params["sin2_theta23"]
    delta = math.radians(params["delta_cp_deg"])
    dm21 = params["dm21_eV2"]
    dm31 = params["dm31_eV2"]
    c12sq = 1.0 - s12sq
    c13sq = 1.0 - s13sq
    c23sq = 1.0 - s23sq
    s12, c12 = math.sqrt(s12sq), math.sqrt(c12sq)
    s13, c13 = math.sqrt(s13sq), math.sqrt(c13sq)
    s23, c23 = math.sqrt(s23sq), math.sqrt(c23sq)
    dme2 = dm31 - s12sq * dm21
    eps = dm21 / dme2
    a = matter_coeff * eta * E_GeV
    if anti:
        a = -a
        delta = -delta
    la = a + (s13sq + eps * s12sq) * dme2
    l0 = eps * c12sq * dme2
    lc = (c13sq + eps * s12sq) * dme2
    root = math.sqrt((lc - la) ** 2 + 4.0 * (s13 * c13 * dme2) ** 2)
    sgn = 1.0 if dme2 > 0.0 else -1.0
    lm = 0.5 * ((la + lc) - sgn * root)
    lp = 0.5 * ((la + lc) + sgn * root)
    sphi = math.sqrt(max(0.0, (lp - lc) / (lp - lm)))
    cphi = math.sqrt(max(0.0, (lc - lm) / (lp - lm)))
    cdiff = cphi * c13 + sphi * s13
    sdiff = sphi * c13 - cphi * s13
    dl21 = math.sqrt((l0 - lm) ** 2 + 4.0 * (eps * cdiff * s12 * c12 * dme2) ** 2)
    l1 = 0.5 * (l0 + lm - dl21)
    l2 = 0.5 * (l0 + lm + dl21)
    l3 = lp
    spsi = math.sqrt(max(0.0, (l2 - l0) / dl21))
    cpsi = math.sqrt(max(0.0, (l0 - l1) / dl21))
    ep = np.exp(1j * delta)
    em = np.exp(-1j * delta)
    u23 = np.array([[1.0, 0.0, 0.0], [0.0, c23, s23 * ep], [0.0, -s23 * em, c23]], dtype=complex)
    u13 = np.array([[cphi, 0.0, sphi], [0.0, 1.0, 0.0], [-sphi, 0.0, cphi]], dtype=complex)
    u12 = np.array([[cpsi, spsi, 0.0], [-spsi, cpsi, 0.0], [0.0, 0.0, 1.0]], dtype=complex)
    U = u23 @ u13 @ u12
    return {
        "U": U,
        "lam": np.array([l1, l2, l3], dtype=float),
        "eps": eps,
        "dme2": dme2,
        "spsi": spsi,
        "cpsi": cpsi,
        "sdiff": sdiff,
        "cdiff": cdiff,
    }


def dmp_probabilities(params: dict, L_km: float, E_GeV: float, eta: float,
                      phase_coeff: float, matter_coeff: float, order: int = 1,
                      anti: bool = False) -> tuple[np.ndarray, dict]:
    if order not in (0, 1):
        raise ValueError("independent DMP implementation supports labelled orders 0 and 1")
    t = dmp_terms(params, E_GeV, eta, matter_coeff, anti)
    U = t["U"]
    lam = t["lam"]
    epsp = t["sdiff"] * math.sqrt(params["sin2_theta12"] * (1.0 - params["sin2_theta12"])) * t["eps"]
    if order == 0:
        V = U
    else:
        dl31 = lam[2] - lam[0]
        dl32 = lam[2] - lam[1]
        w1 = epsp * t["dme2"] * np.array(
            [
                [0.0, 0.0, -t["spsi"] / dl31],
                [0.0, 0.0, t["cpsi"] / dl32],
                [t["spsi"] / dl31, -t["cpsi"] / dl32, 0.0],
            ],
            dtype=complex,
        )
        V = U @ (np.eye(3, dtype=complex) + w1)
    phase = 2.0 * phase_coeff * L_km / E_GeV
    S = (V * np.exp(-1j * phase * lam)) @ V.conj().T
    meta = {"eps_prime": abs(float(epsp)), "dme2": float(t["dme2"])}
    return initial_final_probabilities(S), meta
