"""Dirección variable del haz con la matriz 8 × 8 (``steering``, ``experiments/matriz_direccion.py``).

- Convención de ángulos, rejilla del hemisferio, casquete brillante y trayectoria.
- Los resultados publicados (``results/matriz_8x8/``) se regeneran desde la configuración y el banco.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from acoustic_beamforming.steering import (angle_between_deg, angles, bright_cap, direction, hemisphere_points,
                                           planar_array, trajectory)

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "examples" / "matriz_8x8.json"
OUT = ROOT / "results" / "matriz_8x8"
BANK = ROOT / "data" / "source_banks" / "pc68_sigma_bl_306_n64.npz"


def _exp():
    spec = importlib.util.spec_from_file_location("matriz_direccion", ROOT / "experiments" / "matriz_direccion.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_direction_convention():
    """φ > 0 hacia la derecha de quien mira de frente (−x), e > 0 hacia arriba; ángulos inversos exactos."""
    assert np.allclose(direction(0, 0), [0, 1, 0])
    assert direction(30, 0)[0] < 0 and direction(-30, 0)[0] > 0
    assert direction(0, 20)[2] > 0
    phi, e = np.meshgrid(np.linspace(-89, 89, 13), np.linspace(-89, 89, 11))
    p2, e2 = angles(direction(phi, e))
    assert np.allclose(p2, phi, atol=1e-12) and np.allclose(e2, e, atol=1e-12)


def test_planar_array_and_hemisphere():
    pos = planar_array(8, 8, 0.089)
    assert pos.shape == (64, 3) and np.allclose(pos[:, 1], 0) and np.allclose(pos.mean(0), 0)
    assert np.isclose(np.ptp(pos[:, 0]), 7 * 0.089) and np.isclose(np.ptp(pos[:, 2]), 7 * 0.089)
    u = hemisphere_points(800)
    assert np.allclose(np.linalg.norm(u, axis=1), 1) and (u[:, 1] > 0).all()
    # casi uniforme: cada octante frontal recibe ≈ 1/4 de los puntos
    q = [np.mean((np.sign(u[:, 0]) == sx) & (np.sign(u[:, 2]) == sz)) for sx in (-1, 1) for sz in (-1, 1)]
    assert np.allclose(q, 0.25, atol=0.01)


def test_bright_cap():
    for u0 in (direction(0, 0), direction(50, 0), direction(40, 30), direction(0, -85)):
        cap = bright_cap(u0, 4.0, 6)
        assert cap.shape == (7, 3) and np.allclose(cap[0], u0)
        assert np.allclose(angle_between_deg(cap[1:], u0), 4.0)


def test_trajectory_matches_config():
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    tr = trajectory(cfg["trayectoria"], cfg["fps"])
    assert len(tr["t"]) == 1080 and np.isclose(tr["t"][1] - tr["t"][0], 1 / 30)
    i = 131  # t = 4,3667 s: barrido horizontal cerca de +50°
    assert tr["segmento"][i] == 1 and np.isclose(tr["phi"][i], 50 * np.sin(2 * np.pi * (tr["t"][i] - 2.5) / 7.5))
    assert tr["phi"][0] == tr["e"][0] == 0 and tr["phi"][-1] == tr["e"][-1] == 0
    u = direction(tr["phi"], tr["e"])
    assert angle_between_deg(u[1:], u[:-1]).max() < 3.0  # sin saltos: ≤ 2,8° por cuadro


@pytest.mark.skipif(not BANK.exists(), reason="falta el banco de 64 unidades")
def test_published_results_regenerate():
    ref = np.load(OUT / "direcciones.npz")
    idx = [0, 131, 400, 590, 700, 905, 1079]
    new = _exp().run(CONFIG, None, frames=idx)
    for k in ("t", "phi", "e", "segmento", "pico_phi", "pico_e"):
        assert np.allclose(new[k], ref[k][idx], rtol=0, atol=1e-9), k
    assert np.allclose(new["q"], ref["q"][idx], rtol=1e-6, atol=0)
    assert np.allclose(new["contraste"], ref["contraste"][idx], rtol=0, atol=1e-6)
    assert np.allclose(new["p_brillante"], ref["p_brillante"][idx], rtol=1e-6, atol=0)
    assert np.allclose(new["dif_deg"], ref["dif_deg"][idx], rtol=0, atol=1e-6)


# Tolerancias de paridad, fijadas antes de mover ``Matriz`` a la librería (las mismas de la prueba anterior).
TOL_ANGULOS = 1e-9  # t, φ, e, segmento, pico_phi, pico_e (atol)
TOL_Q = 1e-6  # q (rtol)
TOL_CONTRASTE_DB = 1e-6  # contraste (atol, dB)
TOL_P = 1e-6  # p_brillante (rtol)
TOL_DIF_DEG = 1e-6  # dif_deg (atol, °)


@pytest.mark.skipif(not BANK.exists(), reason="falta el banco de 64 unidades")
def test_full_trajectory_parity():
    """Los 1080 instantes publicados se regeneran (no solo una muestra)."""
    ref = np.load(OUT / "direcciones.npz")
    new = _exp().run(CONFIG, None)
    for k in ("t", "phi", "e", "segmento", "pico_phi", "pico_e"):
        assert np.allclose(new[k], ref[k], rtol=0, atol=TOL_ANGULOS), k
    assert np.allclose(new["q"], ref["q"], rtol=TOL_Q, atol=0)
    assert np.allclose(new["contraste"], ref["contraste"], rtol=0, atol=TOL_CONTRASTE_DB)
    assert np.allclose(new["p_brillante"], ref["p_brillante"], rtol=TOL_P, atol=0)
    assert np.allclose(new["dif_deg"], ref["dif_deg"], rtol=0, atol=TOL_DIF_DEG)
    assert np.allclose(new["posiciones"], ref["posiciones"], rtol=0, atol=0)
    assert np.allclose(new["mu"], ref["mu"], rtol=TOL_Q, atol=0) and np.allclose(new["var"], ref["var"], rtol=TOL_Q)


def test_summary_consistent_with_results():
    s = json.loads((OUT / "resumen.json").read_text(encoding="utf-8"))
    d = np.load(OUT / "direcciones.npz")
    assert s["configuracion"] == json.loads(CONFIG.read_text(encoding="utf-8"))
    if BANK.exists():
        assert s["banco_sha256"] == _exp().sha256(BANK)
    p50 = np.median(d["contraste"], axis=1)
    assert np.isclose(s["contraste_p50_dB"]["min"], p50.min()) and np.isclose(s["contraste_p50_dB"]["max"], p50.max())
    assert np.isclose(s["dif_deg"]["max"], d["dif_deg"].max())
    assert np.isclose(s["dif_deg"]["mediana"], np.median(d["dif_deg"]))
    assert d["q"].shape == (1080, 64) and d["contraste"].shape == (1080, 80)
    # el máximo simulado cae dentro de la zona brillante de evaluación (≤ 5°) en toda la trayectoria
    assert d["dif_deg"].max() <= 5.0
