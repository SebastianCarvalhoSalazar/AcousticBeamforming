"""Casos teóricos que ``steering`` y la propagación de la matriz 8 × 8 deben reproducir.

Cada test compara el código con una expresión analítica independiente:

- longitud de onda λ = c/f con la c del banco (1,37 m a 250 Hz);
- directividad del pistón en pantalla, 2J1(ka sinθ)/(ka sinθ) (Beranek y Mellow 2012, ec. 13.102): −0,25 dB a 90°
  para el PC68-4 a 1 kHz (a = 0,026 m de Sd = 21,2 cm², ficha técnica);
- teorema del producto (Beranek y Mellow 2012, §13.16): en campo lejano, la matriz en fase es la directividad del
  pistón por el factor de arreglo de una rejilla rectangular uniforme, producto de dos núcleos de Dirichlet;
- ancho a −3 dB del factor de arreglo de 8 fuentes, frente al publicado en ``results/matriz_capitulos``;
- lóbulos de rejilla: el factor de arreglo vale N en la dirección sinθ_m = sinθ0 + mλ/d y no llega a −3 dB fuera
  del lóbulo principal por debajo de c/(d(1 + |sinθ0|));
- rejilla de Fibonacci: la fracción de puntos en un casquete de semiángulo α alrededor del eje es 1 − cos α.
"""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import j1

from acoustic_beamforming.propagation import baffled_piston
from acoustic_beamforming.steering import (
    angle_between_deg,
    delay_and_sum,
    direction,
    grating_lobe_deg,
    grating_lobe_free_max_hz,
    hemisphere_points,
    planar_array,
)

ROOT = Path(__file__).resolve().parents[1]
S = json.loads((ROOT / "results" / "matriz_capitulos" / "resumen.json").read_text(encoding="utf-8"))
C = S["c_m_s"]
D_SEP, N, A = 0.089, 8, 0.026


def _dirichlet(psi, n=N):
    """|Σ_{i=0}^{n-1} e^{jiψ}| = |sin(nψ/2)/sin(ψ/2)| (n en ψ = 2πm)."""
    psi = np.asarray(psi, float)
    s = np.sin(psi / 2)
    out = np.full_like(psi, float(n))
    nz = np.abs(s) > 1e-12
    out[nz] = np.abs(np.sin(n * psi[nz] / 2) / s[nz])
    return out


def test_wavelength_at_250_hz():
    assert C / 250 == pytest.approx(1.373, abs=1e-3)
    assert S["casos"]["rejilla"]["f_media_longitud_onda_Hz"] == pytest.approx(C / (2 * D_SEP))


def test_single_piston_directivity():
    f = 1000.0
    ka = 2 * np.pi * f / C * A
    assert S["casos"]["piston"]["ka"] == pytest.approx(ka, rel=2e-3)  # el banco usa a = √(Sd/π) = 0,02598 m
    src = np.zeros((1, 3))
    h0 = baffled_piston(src, np.array([[0, 3.0, 0]]), f, A, c=C)[0, 0]
    for th in (30, 60, 90):
        h = baffled_piston(src, 3.0 * direction(th, 0)[None], f, A, c=C)[0, 0]
        x = ka * np.sin(np.deg2rad(th))
        assert 20 * np.log10(abs(h / h0)) == pytest.approx(20 * np.log10(2 * j1(x) / x), abs=1e-12)
    assert 20 * np.log10(2 * j1(ka) / ka) == pytest.approx(-0.25, abs=0.01)


@pytest.mark.parametrize("f", [250.0, 1000.0, 3150.0])
def test_in_phase_array_is_piston_times_dirichlet(f):
    """Lejos (r = 2 km), la matriz en fase es D(θ) × AF_x × AF_z, con ψ = k d u·e_x y k d u·e_z."""
    pos = planar_array(N, N, D_SEP)
    k = 2 * np.pi * f / C
    phi, e = np.meshgrid(np.linspace(-85, 85, 35), np.linspace(-80, 80, 17))
    u = direction(phi.ravel(), e.ravel())
    r = 2000.0
    p = np.abs(baffled_piston(pos, r * u, f, A, c=C).sum(axis=1))
    p1 = np.abs(baffled_piston(np.zeros((1, 3)), r * u, f, A, c=C)[:, 0])
    af = _dirichlet(k * D_SEP * u[:, 0]) * _dirichlet(k * D_SEP * u[:, 2])
    assert np.allclose(p / p1, af, rtol=2e-3, atol=2e-3 * N * N)


def _hpbw_deg(f, steer_deg):
    """Ancho a −3 dB del factor de arreglo de 8 fuentes en el corte horizontal, dirigido a steer_deg."""
    k, s0 = 2 * np.pi * f / C, np.sin(np.deg2rad(steer_deg))

    def g(th):
        return _dirichlet(k * D_SEP * (np.sin(np.deg2rad(th)) - s0)) / N - 1 / np.sqrt(2)

    return brentq(g, steer_deg, steer_deg + 40) - brentq(g, steer_deg - 40, steer_deg)


def test_beamwidth_matches_published_cases():
    """Corte e = 0 a 3 m en la rejilla de 1°: el ancho publicado está a ±2° del analítico de campo lejano."""
    c = S["casos"]
    # aproximación de N grande y ángulo pequeño: 0,886 λ/(N d) rad = 24,5°; el exacto para N = 8 es 24,8°
    assert _hpbw_deg(1000.0, 0.0) == pytest.approx(np.rad2deg(0.886 * C / 1000.0 / (N * D_SEP)), rel=0.02)
    assert abs(c["en_fase"]["ancho_3dB_horizontal_deg"] - _hpbw_deg(1000.0, 0.0)) <= 2.0
    assert abs(c["retardo_suma"]["ancho_3dB_horizontal_deg"] - _hpbw_deg(1000.0, 40.0)) <= 2.0
    # el haz dirigido se ensancha: ≈ 1/cos θ0
    assert _hpbw_deg(1000.0, 40.0) / _hpbw_deg(1000.0, 0.0) == pytest.approx(1 / np.cos(np.deg2rad(40)), rel=0.05)


def test_grating_lobes_appear_where_predicted():
    th0 = 40.0
    fmax = grating_lobe_free_max_hz(D_SEP, th0, C)
    assert fmax == pytest.approx(2347.6, abs=1.0)
    th = np.linspace(-90, 90, 3601)
    for f in (0.9 * fmax, 2000.0):  # sin lóbulo de rejilla: fuera del principal nada llega a −3 dB
        k = 2 * np.pi * f / C
        af = _dirichlet(k * D_SEP * (np.sin(np.deg2rad(th)) - np.sin(np.deg2rad(th0)))) / N
        lejos = np.abs(th - th0) > _hpbw_deg(f, th0)
        assert af[lejos].max() < 1 / np.sqrt(2)
        assert grating_lobe_deg(D_SEP, th0, f, C) is None
    f = 3150.0
    g = grating_lobe_deg(D_SEP, th0, f, C)
    assert g == pytest.approx(-35.56, abs=0.01)
    assert np.isclose(np.sin(np.deg2rad(g)), np.sin(np.deg2rad(th0)) - C / f / D_SEP)
    # retardo y suma con la propagación del repositorio: el lóbulo de rejilla tiene el nivel del principal,
    # salvo la directividad del pistón (r = 2 km, campo lejano de toda la matriz)
    pos = planar_array(N, N, D_SEP)
    w = delay_and_sum(pos, direction(th0, 0), f, C)
    p = np.abs(baffled_piston(pos, 2000.0 * direction(np.array([th0, g]), 0), f, A, c=C) @ w)
    ka = 2 * np.pi * f / C * A
    dd = [2 * j1(ka * np.sin(np.deg2rad(t))) / (ka * np.sin(np.deg2rad(t))) for t in (th0, g)]
    assert p[1] / p[0] == pytest.approx(dd[1] / dd[0], rel=1e-3)


def test_fibonacci_hemisphere_cap_fraction():
    u = hemisphere_points(6000)
    ang = angle_between_deg(u, direction(0, 0))
    for a in (10, 30, 60, 85):
        assert np.mean(ang <= a) == pytest.approx(1 - np.cos(np.deg2rad(a)), abs=2e-3)


def test_planar_array_reduces_to_linear_array_and_validates():
    from acoustic_beamforming.geometry import linear_array
    assert np.array_equal(planar_array(16, 1, 0.0215), linear_array(16, 0.0215))
    for bad in ((0, 8, 0.089), (8, 8, 0.0), (8, 8, 0.089, -1.0)):
        with pytest.raises(ValueError):
            planar_array(*bad)
