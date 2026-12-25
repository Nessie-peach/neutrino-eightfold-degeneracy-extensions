import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

OUT = Path(__file__).resolve().parent / "magnus_recursion_check.json"


def comm(x, y):
    return x @ y - y @ x


def random_hermitian(rng, n=3):
    raw = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return 0.5 * (raw + raw.conj().T)


def omega_rhs(matrix_b, eps, omega):
    a_t = -1j * eps * matrix_b
    return np.array([
        a_t,
        -0.5 * comm(omega[0], a_t),
        -0.5 * comm(omega[1], a_t) + (1.0 / 12.0) * comm(omega[0], comm(omega[0], a_t)),
        -0.5 * comm(omega[2], a_t)
        + (1.0 / 12.0) * (comm(omega[0], comm(omega[1], a_t))
                          + comm(omega[1], comm(omega[0], a_t))),
    ])


def integrate_omegas(b_poly, eps, n_steps):
    step = 1.0 / n_steps
    omega = np.zeros((4, 3, 3), dtype=complex)
    for k in range(n_steps):
        t = k * step
        k1 = omega_rhs(b_poly(t), eps, omega)
        k2 = omega_rhs(b_poly(t + 0.5 * step), eps, omega + 0.5 * step * k1)
        k3 = omega_rhs(b_poly(t + 0.5 * step), eps, omega + 0.5 * step * k2)
        k4 = omega_rhs(b_poly(t + step), eps, omega + step * k3)
        omega = omega + step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return omega


def exact_product(b_poly, eps, n_steps):
    step = 1.0 / n_steps
    s = np.eye(3, dtype=complex)
    for k in range(n_steps):
        t = (k + 0.5) * step
        s = expm(-1j * step * eps * b_poly(t)) @ s
    return s


def scaling_check():
    rng = np.random.default_rng(20261219)
    b0 = random_hermitian(rng)
    b1 = random_hermitian(rng)
    b2 = random_hermitian(rng)

    def b_poly(t):
        return b0 + b1 * t + b2 * t * t

    eps_values = np.array([0.05, 0.10, 0.20, 0.40])
    errors = {n: [] for n in (1, 2, 3, 4)}
    anti_hermitian_max = 0.0
    unitary_max = 0.0
    for eps in eps_values:
        omega = integrate_omegas(b_poly, eps, 1200)
        exact = exact_product(b_poly, eps, 1200)
        for n in (1, 2, 3, 4):
            sn = expm(np.sum(omega[:n], axis=0))
            errors[n].append(float(np.linalg.norm(sn - exact)))
            anti_hermitian_max = max(
                anti_hermitian_max,
                float(np.linalg.norm(omega[n - 1] + omega[n - 1].conj().T)),
            )
            unitary_max = max(
                unitary_max,
                float(np.max(np.abs(sn.conj().T @ sn - np.eye(3)))),
            )
    log_eps = np.log(eps_values)
    slopes = {}
    for n in (1, 2, 3, 4):
        log_err = np.log(np.array(errors[n]))
        slope = float(np.polyfit(log_eps, log_err, 1)[0])
        slopes[str(n)] = slope
    expected = {str(n): n + 1 for n in (1, 2, 3, 4)}
    for n in (1, 2, 3, 4):
        assert abs(slopes[str(n)] - (n + 1)) < 0.35, (n, slopes[str(n)])
    assert anti_hermitian_max < 1e-12
    assert unitary_max < 1e-11
    return {
        "eps_values": eps_values.tolist(),
        "errors_by_order": {str(k): v for k, v in errors.items()},
        "fitted_slopes": slopes,
        "expected_slopes_O_lambda_n_plus_1": expected,
        "max_anti_hermitian_residual": anti_hermitian_max,
        "max_unitarity_residual_truncated_exp": unitary_max,
    }


def exact_p_mue_constant_density(theta12, theta13, theta23, delta, L_km, E_GeV,
                                 eta, ordering=1, anti=False, dm21=7.45e-5,
                                 dm31_abs=2.51e-3, phase_const=1.267):
    s12, s13, s23 = np.sin([theta12, theta13, theta23])
    c12, c13, c23 = np.cos([theta12, theta13, theta23])
    eid = np.exp(1j * delta)
    emid = np.exp(-1j * delta)
    u = np.array([
        [c12 * c13, s12 * c13, s13 * emid],
        [-s12 * c23 - c12 * s23 * s13 * eid, c12 * c23 - s12 * s23 * s13 * eid, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * eid, -c12 * s23 - s12 * c23 * s13 * eid, c23 * c13],
    ], dtype=complex)
    if anti:
        u = u.conj()
    a_value = 1.52e-4 * eta * E_GeV * (-1.0 if anti else 1.0)
    m = u @ np.diag([0.0, dm21, ordering * dm31_abs]) @ u.conj().T
    m = m + np.diag([a_value, 0.0, 0.0])
    vals, vecs = np.linalg.eigh(m)
    s = (vecs * np.exp(-1j * 2.0 * phase_const * L_km / E_GeV * vals)) @ vecs.conj().T
    return float(abs(s[0, 1]) ** 2)


def s13_zero_witness():
    theta12 = 0.5 * np.arcsin(np.sqrt(0.8))
    theta23 = np.pi / 4.0
    p_zero = exact_p_mue_constant_density(
        theta12, 0.0, theta23, 0.0, 1300.0, 2.0, 2.5, ordering=1, anti=False,
    )
    p_small = exact_p_mue_constant_density(
        theta12, 0.5 * np.arcsin(np.sqrt(0.01)), theta23, 0.0, 1300.0, 2.0, 2.5,
        ordering=1, anti=False,
    )
    assert p_zero > 1e-6
    return {
        "scope": "illustrative constant-density point (not a frozen acceptance point)",
        "P_mue_at_theta13_zero": p_zero,
        "P_mue_at_sin2_2theta13_0p01": p_small,
        "conclusion": "P_mue at s13=0 is nonzero due to solar theta12 term; do not assert P_mue->0",
    }


def main():
    result = {
        "scope": "independent algebraic check of Omega_1..Omega_4 recursion and s13->0 limit wording",
        "scaling_check": scaling_check(),
        "s13_zero_witness": s13_zero_witness(),
    }
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print("fitted slopes:", result["scaling_check"]["fitted_slopes"])
    print("expected:", result["scaling_check"]["expected_slopes_O_lambda_n_plus_1"])
    print("anti-hermitian max:", result["scaling_check"]["max_anti_hermitian_residual"])
    print("unitarity max:", result["scaling_check"]["max_unitarity_residual_truncated_exp"])
    print("s13=0 P_mue witness:", result["s13_zero_witness"])
    print("saved:", OUT)


if __name__ == "__main__":
    main()
