import numpy as np

from acoustic_beamforming.geometry import beam_geometry
from acoustic_beamforming.metrics import acoustic_contrast_db
from acoustic_beamforming.propagation import monopole_free_field
from acoustic_beamforming.solvers import (acoustic_contrast_control, expected_error,
                                          pressure_matching_pinv, pressure_matching_robust,
                                          pressure_matching_tikhonov)

G = beam_geometry(spacing=0.089)
H = monopole_free_field(G.sources, G.receivers, 500.0)
PT = G.target


def test_tikhonov_tends_to_pinv_when_well_conditioned():
    rng = np.random.default_rng(0)
    A = rng.standard_normal((20, 5)) + 1j * rng.standard_normal((20, 5))
    b = rng.standard_normal(20) + 0j
    assert np.allclose(pressure_matching_tikhonov(A, b, beta=1e-14), pressure_matching_pinv(A, b), rtol=1e-8)


def test_robust_with_zero_variance_and_unit_mean_is_tikhonov():
    assert np.allclose(pressure_matching_robust(H, PT, 1.0, 0.0, beta=1e-3),
                       pressure_matching_tikhonov(H, PT, beta=1e-3))


def test_expected_error_formula_matches_monte_carlo():
    rng = np.random.default_rng(1)
    mu, s = 0.97 * np.exp(0.05j), 0.08
    q = pressure_matching_tikhonov(H, PT, 1e-2)
    n = 40000
    g = mu + s / np.sqrt(2) * (rng.standard_normal((n, 16)) + 1j * rng.standard_normal((n, 16)))
    err = np.linalg.norm((g * q) @ H.T - PT, axis=1) ** 2
    assert np.isclose(err.mean(), expected_error(H, q, PT, mu, s**2), rtol=0.02)


def test_robust_solution_is_minimum_of_expected_error():
    mu, var = 0.98, 0.01
    q = pressure_matching_robust(H, PT, mu, var)
    e0 = expected_error(H, q, PT, mu, var)
    rng = np.random.default_rng(2)
    for _ in range(50):
        dq = 1e-3 * np.linalg.norm(q) * (rng.standard_normal(16) + 1j * rng.standard_normal(16)) / 4
        assert expected_error(H, q + dq, PT, mu, var) >= e0 * (1 - 1e-12)


def test_robust_beats_pinv_in_expectation():
    mu, var = 1.0, 0.01
    q_r = pressure_matching_robust(H, PT, mu, var)
    q_p = pressure_matching_pinv(H, PT)
    assert expected_error(H, q_r, PT, mu, var) < 0.1 * expected_error(H, q_p, PT, mu, var)


def test_acc_has_highest_contrast():
    q_acc = acoustic_contrast_control(H, G.bright, PT, beta=1e-6)
    ac = acoustic_contrast_db(H @ q_acc, G.bright)
    rng = np.random.default_rng(3)
    for q in [pressure_matching_tikhonov(H, PT, 1e-3)] + [rng.standard_normal(16) + 0j for _ in range(20)]:
        assert ac >= acoustic_contrast_db(H @ q, G.bright) - 1e-6
    assert np.isclose(np.mean(np.abs((H @ q_acc)[G.bright]) ** 2), 1.0)


# --- Diseño robusto con cota de amplitud por fuente (Xmax, tensión máxima) ---------------------

def _robust_objective(Hm, q, p, mu, var, beta=0.0):
    lam = beta * np.linalg.norm(Hm, 2) ** 2
    return expected_error(Hm, q, p, mu, var) + lam * np.sum(np.abs(q) ** 2)


def test_bounded_equals_unbounded_when_bounds_are_inactive():
    from acoustic_beamforming.solvers import pressure_matching_robust_bounded
    q = pressure_matching_robust(H, PT, 0.98, 0.01)
    qb = pressure_matching_robust_bounded(H, PT, 0.98, 0.01, 2 * np.abs(q).max())
    assert np.array_equal(qb, q)


def test_bounded_matches_independent_solver():
    """Mismo óptimo que SLSQP en variables reales con restricciones |q_i|² ≤ q_max²."""
    from scipy.optimize import minimize
    from acoustic_beamforming.solvers import pressure_matching_robust_bounded
    rng = np.random.default_rng(4)
    A = rng.standard_normal((12, 5)) + 1j * rng.standard_normal((12, 5))
    p = rng.standard_normal(12) + 1j * rng.standard_normal(12)
    mu, var = 0.95 * np.exp(0.1j), 0.02
    q_free = pressure_matching_robust(A, p, mu, var)
    q_max = 0.5 * np.abs(q_free)
    qb = pressure_matching_robust_bounded(A, p, mu, var, q_max)

    def f(z):
        return _robust_objective(A, z[:5] + 1j * z[5:], p, mu, var)

    cons = [{"type": "ineq", "fun": (lambda z, i=i: q_max[i] ** 2 - z[i] ** 2 - z[5 + i] ** 2)} for i in range(5)]
    z0 = np.zeros(10)
    ref = minimize(f, z0, constraints=cons, method="SLSQP", options={"ftol": 1e-15, "maxiter": 2000})
    q_ref = ref.x[:5] + 1j * ref.x[5:]
    assert np.all(np.abs(qb) <= q_max * (1 + 1e-12))
    assert _robust_objective(A, qb, p, mu, var) <= f(ref.x) * (1 + 1e-7)
    assert np.allclose(qb, q_ref, atol=1e-5 * np.abs(q_ref).max())


def test_bounded_satisfies_kkt_conditions():
    """Óptimo convexo: gradiente nulo en las fuentes libres; en las acotadas, el gradiente apunta
    hacia dentro del disco (−∇J = ν q con ν ≥ 0)."""
    from acoustic_beamforming.solvers import _robust_system, pressure_matching_robust_bounded
    mu, var = 0.98, 0.01
    q_free = pressure_matching_robust(H, PT, mu, var)
    q_max = 0.3 * np.abs(q_free).max()
    qb = pressure_matching_robust_bounded(H, PT, mu, var, q_max)
    A, b = _robust_system(H, PT, mu, var, 0.0)
    g = A @ qb - b
    active = np.abs(qb) > q_max * (1 - 1e-6)
    assert active.any() and (~active).any()
    scale = np.abs(b).max()
    assert np.all(np.abs(g[~active]) < 1e-6 * scale)
    nu = -g[active] / qb[active]
    assert np.all(nu.real > -1e-6 * scale / q_max) and np.all(np.abs(nu.imag) < 1e-5 * np.abs(nu.real).max())


def test_bounded_beats_scaling_the_unbounded_filter():
    """La alternativa simple (escalar el filtro sin restricción hasta que quepa) también es
    factible; el diseño acotado tiene un error esperado menor o igual."""
    from acoustic_beamforming.solvers import pressure_matching_robust_bounded
    mu, var = 0.98, 0.01
    q_free = pressure_matching_robust(H, PT, mu, var)
    for frac in (0.8, 0.5, 0.2, 0.05):
        q_max = frac * np.abs(q_free).max()
        q_scaled = q_free * min(1.0, q_max / np.abs(q_free).max())
        qb = pressure_matching_robust_bounded(H, PT, mu, var, q_max)
        assert np.all(np.abs(qb) <= q_max * (1 + 1e-12))
        assert expected_error(H, qb, PT, mu, var) <= expected_error(H, q_scaled, PT, mu, var) * (1 + 1e-9)
