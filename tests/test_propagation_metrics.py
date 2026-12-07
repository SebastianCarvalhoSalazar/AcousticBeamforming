import numpy as np
import pytest

from acoustic_beamforming.geometry import beam_geometry, linear_array
from acoustic_beamforming.metrics import acoustic_contrast_db, array_effort_db, reproduction_error
from acoustic_beamforming.propagation import baffled_piston, legacy_green, monopole_free_field


def test_monopole_scale_and_reciprocity():
    s = np.array([[0.0, 0, 0]])
    r = np.array([[0.0, 2.0, 0]])
    H = monopole_free_field(s, r, 1000.0, c=343, rho=1.21)
    assert np.isclose(abs(H[0, 0]), 2 * np.pi * 1000 * 1.21 / (4 * np.pi * 2.0))
    assert np.allclose(monopole_free_field(r, s, 1000.0), H.T)


def test_baffled_piston_small_ka_is_twice_monopole():
    g = beam_geometry(spacing=0.089)
    Hp = baffled_piston(g.sources, g.receivers, 50.0, radius=1e-4)
    Hm = monopole_free_field(g.sources, g.receivers, 50.0)
    assert np.allclose(Hp, 2 * Hm, rtol=1e-9)


def test_baffled_piston_directivity_off_axis():
    s = np.array([[0.0, 0, 0]])
    ka = 3.0
    a = 0.026
    f = ka * 343 / (2 * np.pi * a)
    on = baffled_piston(s, np.array([[0, 5.0, 0]]), f, a)
    off = baffled_piston(s, np.array([[5.0 * np.sin(0.5), 5.0 * np.cos(0.5), 0]]), f, a)
    from scipy.special import j1
    x = ka * np.sin(0.5)
    assert np.isclose(abs(off[0, 0]) / abs(on[0, 0]), abs(2 * j1(x) / x))


def test_receivers_behind_baffle_rejected():
    with pytest.raises(ValueError):
        baffled_piston(linear_array(2, 0.1), np.array([[0, -1.0, 0]]), 1000.0, 0.02)


def test_metrics_simple_cases():
    bright = np.array([True, False, False])
    p = np.array([1.0, 0.1, 0.1])
    assert np.isclose(acoustic_contrast_db(p, bright), 20.0)
    assert reproduction_error(np.array([1.0, 0, 0]), np.array([1.0, 0, 0])) == 0
    g = beam_geometry(spacing=0.089)
    H = legacy_green(g.sources, g.receivers, 2 * np.pi * 1000 / 343)
    q = np.zeros(16, complex)
    c = 8
    q[c] = np.sqrt(np.mean(np.abs(g.target[g.bright]) ** 2) / np.mean(np.abs(H[g.bright, c]) ** 2))
    assert np.isclose(array_effort_db(q, H, g.bright, g.target), 0.0)
