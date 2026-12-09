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
