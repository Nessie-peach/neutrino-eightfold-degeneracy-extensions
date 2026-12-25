from __future__ import annotations

import numpy as np

PHASE_CONSTANT = 1.27
MATTER_CONSTANT = 1.52e-4
DM21_DEFAULT = 5.0e-5
ABS_DM31_DEFAULT = 3.0e-3
SIN2_2TH12_DEFAULT = 0.8
Q13_DEFAULT = 0.01
THETA23_DEFAULT = np.pi / 4.0
DEFAULT_FIXED_ETA = 1.2844

TABLE_IV_L = np.array(
    [
        800.0, 900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0,
        1600.0, 1700.0, 1800.0, 1900.0, 2000.0, 2100.0, 2200.0, 2300.0,
        2400.0, 2500.0, 2600.0, 2700.0, 2800.0, 2900.0, 3000.0, 3100.0,
        3200.0, 3300.0, 3400.0, 3500.0, 3600.0, 3700.0, 3800.0, 3900.0,
        4000.0,
    ],
    dtype=float,
)
TABLE_IV_ETA = np.array(
    [
        1.284400, 1.320264, 1.356722, 1.374506, 1.474359, 1.516450, 1.543904,
        1.563676, 1.578441, 1.590218, 1.599484, 1.607012, 1.613276, 1.618752,
        1.622966, 1.626689, 1.630101, 1.633021, 1.635155, 1.636799, 1.638902,
        1.640515, 1.641341, 1.642923, 1.643719, 1.644499, 1.653481, 1.659367,
        1.663974, 1.668762, 1.672956, 1.676851, 1.681093,
    ],
    dtype=float,
)


def eta_table_iv(L_km: float) -> float:
    L_value = float(L_km)
    if not np.isfinite(L_value) or L_value <= 0.0:
        raise ValueError(f"baseline must be positive, got {L_km}")
    if L_value > 4000.0:
        raise ValueError(f"L={L_value} km exceeds declared Table IV interpolation range")
    return float(np.interp(L_value, TABLE_IV_L, TABLE_IV_ETA, left=1.284400, right=TABLE_IV_ETA[-1]))


def theta12_from_sin2_2theta12(sin2_2theta12: float = SIN2_2TH12_DEFAULT) -> float:
    if not 0.0 < sin2_2theta12 <= 1.0:
        raise ValueError(f"sin^2(2theta12) must be in (0,1], got {sin2_2theta12}")
    return float(0.5 * np.arcsin(np.sqrt(sin2_2theta12)))


def theta13_from_q(q: float) -> float:
    if not 0.0 <= q <= 1.0:
        raise ValueError(f"q=sin^2(2theta13) must be in [0,1], got {q}")
    return float(0.5 * np.arcsin(np.sqrt(q)))


def matter_hat_A(eta: float, E_GeV: float, abs_dm31: float = ABS_DM31_DEFAULT) -> float:
    return float(MATTER_CONSTANT * eta * E_GeV / abs_dm31)


def oscillation_phase(L_km: float, E_GeV: float, abs_dm31: float = ABS_DM31_DEFAULT) -> float:
    return float(PHASE_CONSTANT * abs_dm31 * L_km / E_GeV)


def mixing_matrix(theta12: float, theta13: float, theta23: float, delta: float) -> np.ndarray:
    s12, s13, s23 = np.sin([theta12, theta13, theta23])
    c12, c13, c23 = np.cos([theta12, theta13, theta23])
    eid = np.exp(1j * delta)
    emid = np.exp(-1j * delta)
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * emid],
            [-s12 * c23 - c12 * s23 * s13 * eid, c12 * c23 - s12 * s23 * s13 * eid, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * eid, -c12 * s23 - s12 * c23 * s13 * eid, c23 * c13],
        ],
        dtype=complex,
    )


def exact_probability(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    anti: bool = False,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> float:
    if ordering not in (1, -1):
        raise ValueError(f"ordering must be +1 (NO) or -1 (IO), got {ordering}")
    theta12 = theta12_from_sin2_2theta12(sin2_2theta12)
    theta13 = theta13_from_q(q)
    U = mixing_matrix(theta12, theta13, theta23, float(delta))
    V = U.conj() if anti else U
    mass = V @ np.diag([0.0, dm21, ordering * abs_dm31]) @ V.conj().T
    matter_sign = -1.0 if anti else 1.0
    mass = mass + np.diag([matter_sign * MATTER_CONSTANT * eta * E_GeV, 0.0, 0.0])
    values, vectors = np.linalg.eigh(mass)
    phase = 2.0 * PHASE_CONSTANT * L_km / E_GeV
    phases = np.exp(-1j * phase * values)
    S = (vectors * phases) @ vectors.conj().T
    return float(abs(S[0, 1]) ** 2)


def exact_pair(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> tuple[float, float]:
    kwargs = dict(
        theta23=theta23,
        sin2_2theta12=sin2_2theta12,
        dm21=dm21,
        abs_dm31=abs_dm31,
    )
    p_nu = exact_probability(L_km, E_GeV, eta, q, delta, ordering, anti=False, **kwargs)
    p_anti = exact_probability(L_km, E_GeV, eta, q, delta, ordering, anti=True, **kwargs)
    return p_nu, p_anti


def bmv_analytic_probability(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    anti: bool = False,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> float:
    if ordering not in (1, -1):
        raise ValueError(f"ordering must be +1 (NO) or -1 (IO), got {ordering}")
    theta12 = theta12_from_sin2_2theta12(sin2_2theta12)
    theta13 = theta13_from_q(q)
    alpha = dm21 / abs_dm31
    delta_phase = oscillation_phase(L_km, E_GeV, abs_dm31)
    ahat = MATTER_CONSTANT * eta * E_GeV / abs_dm31
    f = delta_phase * np.sinc((1.0 - ahat) * delta_phase / np.pi)
    fbar = delta_phase * np.sinc((1.0 + ahat) * delta_phase / np.pi)
    g = delta_phase * np.sinc(ahat * delta_phase / np.pi)
    x = np.sin(theta23) * np.sin(2.0 * theta13)
    y = alpha * np.cos(theta23) * np.sin(2.0 * theta12)
    cos_d, sin_d = np.cos(delta), np.sin(delta)
    cos_p, sin_p = np.cos(delta_phase), np.sin(delta_phase)
    if ordering == 1:
        p_nu = x * x * f * f + 2.0 * x * y * f * g * (cos_d * cos_p - sin_d * sin_p) + y * y * g * g
        p_anti = x * x * fbar * fbar + 2.0 * x * y * fbar * g * (cos_d * cos_p + sin_d * sin_p) + y * y * g * g
    else:
        p_nu = x * x * fbar * fbar - 2.0 * x * y * fbar * g * (cos_d * cos_p + sin_d * sin_p) + y * y * g * g
        p_anti = x * x * f * f - 2.0 * x * y * f * g * (cos_d * cos_p - sin_d * sin_p) + y * y * g * g
    return float(p_anti if anti else p_nu)


def bmv_analytic_pair(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> tuple[float, float]:
    kwargs = dict(
        theta23=theta23,
        sin2_2theta12=sin2_2theta12,
        dm21=dm21,
        abs_dm31=abs_dm31,
    )
    p_nu = bmv_analytic_probability(L_km, E_GeV, eta, q, delta, ordering, anti=False, **kwargs)
    p_anti = bmv_analytic_probability(L_km, E_GeV, eta, q, delta, ordering, anti=True, **kwargs)
    return p_nu, p_anti


def resummed_amplitude(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    anti: bool = False,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> complex:
    if ordering not in (1, -1):
        raise ValueError(f"ordering must be +1 (NO) or -1 (IO), got {ordering}")
    theta12 = theta12_from_sin2_2theta12(sin2_2theta12)
    theta13 = theta13_from_q(q)
    s12, c12 = np.sin(theta12), np.cos(theta12)
    s23, c23 = np.sin(theta23), np.cos(theta23)
    s13, c13 = np.sin(theta13), np.cos(theta13)
    alpha = dm21 / abs_dm31
    h = float(ordering)
    delta_phase = oscillation_phase(L_km, E_GeV, abs_dm31)
    ahat = MATTER_CONSTANT * eta * E_GeV / abs_dm31
    phase_delta = -float(delta) if anti else float(delta)
    if anti:
        ahat = -ahat
    c2t12 = np.cos(2.0 * theta12)
    s2t12 = np.sin(2.0 * theta12)
    b = ahat - alpha * c2t12
    c = alpha * s2t12
    delta_lambda = float(np.hypot(b, c))
    if delta_lambda == 0.0:
        raise ValueError("degenerate 1-2 block with delta_lambda=0 is outside the declared domain")
    cos2phi = b / delta_lambda
    sin2phi = c / delta_lambda
    cosphi = float(np.sqrt(max(0.0, 0.5 * (1.0 + cos2phi))))
    sinphi = float(np.sqrt(max(0.0, 0.5 * (1.0 - cos2phi))))
    lambda_plus = 0.5 * (ahat + alpha + delta_lambda)
    lambda_minus = 0.5 * (ahat + alpha - delta_lambda)

    a0 = (
        -1j
        * c23
        * sin2phi
        * np.exp(-1j * (ahat + alpha) * delta_phase)
        * np.sin(delta_lambda * delta_phase)
    )

    def integral_factor(x: float) -> float:
        if abs(x) < 1e-12:
            return 2.0 * delta_phase
        return float(2.0 * np.sin(x * delta_phase) / x)

    m13 = c13 * (h - alpha * s12 * s12)
    m23 = -alpha * s12 * c12
    v_plus = s13 * (m13 * cosphi + m23 * sinphi)
    v_minus = s13 * (-m13 * sinphi + m23 * cosphi)
    phase_initial = s23 * np.exp(-1j * phase_delta)
    a_plus = (
        -1j
        * cosphi
        * v_plus
        * np.exp(-1j * lambda_plus * 2.0 * delta_phase)
        * np.exp(1j * (lambda_plus - h) * delta_phase)
        * integral_factor(lambda_plus - h)
        * phase_initial
    )
    a_minus = (
        -1j
        * (-sinphi)
        * v_minus
        * np.exp(-1j * lambda_minus * 2.0 * delta_phase)
        * np.exp(1j * (lambda_minus - h) * delta_phase)
        * integral_factor(lambda_minus - h)
        * phase_initial
    )
    a1 = a_plus + a_minus
    return complex(a0 + a1)


def resummed_probability(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    anti: bool = False,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> float:
    amplitude = resummed_amplitude(
        L_km,
        E_GeV,
        eta,
        q,
        delta,
        ordering,
        anti=anti,
        theta23=theta23,
        sin2_2theta12=sin2_2theta12,
        dm21=dm21,
        abs_dm31=abs_dm31,
    )
    return float(abs(amplitude) ** 2)


def resummed_pair(
    L_km: float,
    E_GeV: float,
    eta: float,
    q: float,
    delta: float,
    ordering: int,
    *,
    theta23: float = THETA23_DEFAULT,
    sin2_2theta12: float = SIN2_2TH12_DEFAULT,
    dm21: float = DM21_DEFAULT,
    abs_dm31: float = ABS_DM31_DEFAULT,
) -> tuple[float, float]:
    kwargs = dict(
        theta23=theta23,
        sin2_2theta12=sin2_2theta12,
        dm21=dm21,
        abs_dm31=abs_dm31,
    )
    p_nu = resummed_probability(L_km, E_GeV, eta, q, delta, ordering, anti=False, **kwargs)
    p_anti = resummed_probability(L_km, E_GeV, eta, q, delta, ordering, anti=True, **kwargs)
    return p_nu, p_anti
