"""Casos de los capítulos del video de la matriz (``experiments/matriz_capitulos.py``) y funciones de ``steering``.

- Retardo y suma y criterio de lóbulos de rejilla: comprobados con la física (campo lejano, periodicidad).
- Los resultados publicados (``results/matriz_capitulos/``) se regeneran y las afirmaciones del video se cumplen.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import j1

from acoustic_beamforming.propagation import baffled_piston
from acoustic_beamforming.steering import (
    angle_between_deg,
    bright_cap,
    delay_and_sum,
    direction,
    grating_lobe_deg,
    grating_lobe_free_max_hz,
    planar_array,
)

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "examples" / "matriz_capitulos.json"
OUT = ROOT / "results" / "matriz_capitulos"
BANK = ROOT / "data" / "source_banks" / "pc68_sigma_bl_306_n64.npz"
C = 343.0


def _exp():
    spec = importlib.util.spec_from_file_location("matriz_capitulos", ROOT / "experiments" / "matriz_capitulos.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_delay_and_sum_aligns_phases_in_far_field():
    pos = planar_array(8, 8, 0.089)
    u0 = direction(40, 10)
    w = delay_and_sum(pos, u0, 1000.0, C)
    assert np.allclose(np.abs(w), 1)
    h = baffled_piston(pos, 200.0 * u0[None], 1000.0, 0.026, c=C)[0]
    assert abs(h @ w) / np.sum(np.abs(h)) > 0.999  # todas llegan en fase
    hs = baffled_piston(pos, 200.0 * direction(np.linspace(-80, 80, 161), 10)[:, :], 1000.0, 0.026, c=C)
    assert np.argmax(np.abs(hs @ w)) == 120  # el máximo está en φ = 40°


def test_grating_lobe_criterion():
    d, th = 0.089, 40.0
    f = grating_lobe_free_max_hz(d, th, C)
    assert np.isclose(f, C / (d * (1 + np.sin(np.deg2rad(th)))))
    assert np.isclose(grating_lobe_deg(d, th, f, C), -90.0)  # en el límite el lóbulo aparece rasante
    assert grating_lobe_deg(d, th, 0.99 * f, C) is None
    # a 3150 Hz el arreglo no distingue 40° del lóbulo predicho: factor de arreglo periódico en k·sinφ
    g = grating_lobe_deg(d, th, 3150.0, C)
    k = 2 * np.pi * 3150 / C
    x = planar_array(8, 1, d)[:, 0]
    a0, ag = np.exp(1j * k * x * np.sin(np.deg2rad(th))), np.exp(1j * k * x * np.sin(np.deg2rad(g)))
    assert np.isclose(abs(np.vdot(a0, ag)) / len(x), 1.0)  # iguales salvo una fase común


@pytest.fixture(scope="module")
def pub():
    if not BANK.exists():
        pytest.skip("falta el banco de 64 unidades")
    return json.loads((OUT / "resumen.json").read_text(encoding="utf-8")), np.load(OUT / "casos.npz")


def _rtol_sin_robustez(mod) -> float:
    """Tolerancia del PM sin robustez (s² = 0, β = 0), con la regla del repositorio (docs/arquitectura.md):
    rtol = max(1e-6, 10·κ·ε), con κ la del sistema que se resuelve, κ(HᴴH) = κ(H)² ≈ 6e10. Otras versiones de
    BLAS cambian q en la sexta cifra (observado en CI); los casos regularizados se comparan a 1e-6."""
    base = json.loads((ROOT / "examples" / "matriz_8x8.json").read_text(encoding="utf-8"))
    mz = mod.md.Matriz({**base, "f_Hz": 1000.0}, ROOT / "examples")
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    u0 = direction(cfg["direccion"]["phi"], cfg["direccion"]["e"])
    b = base["brillante"]
    Hb = mz.H(mz.R * bright_cap(u0, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
    dark = angle_between_deg(mz.ctrl, u0) > float(base["oscura"]["exclusion_deg"])
    kappa = np.linalg.cond(np.vstack([Hb, mz.H_ctrl[dark]])) ** 2
    return max(1e-6, 10 * kappa * float(np.finfo(float).eps))


def test_published_results_regenerate(pub):
    s, q = pub
    mod = _exp()
    new = mod.run(CONFIG, None)
    loose = _rtol_sin_robustez(mod)
    assert loose < 1e-3  # la regla sigue siendo una comprobación, no un permiso
    for k, v in new["q"].items():
        assert np.allclose(v, q[k], rtol=loose if k == "sin_robustez" else 1e-6, atol=0), k

    def cmp(a, b, path=""):
        if isinstance(a, dict):
            assert a.keys() == b.keys(), path
            for k in a:
                cmp(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, float):
            tol = loose if path.startswith("/casos/sin_robustez/") else 1e-6
            assert np.isclose(a, b, rtol=tol, atol=max(1e-9, tol)), path
        else:
            assert a == b, path
    cmp(new["resumen"], s)
    assert s["configuracion"] == json.loads(CONFIG.read_text(encoding="utf-8"))
    assert s["banco_sha256"] == _exp().md.sha256(BANK)


def test_claims_of_the_video(pub):
    s, q = pub
    c = s["casos"]
    # un pistón a 1 kHz es casi omnidireccional: coincide con 2J1(x)/x y cae menos de 0,5 dB a 90°
    x = c["piston"]["ka"]
    assert np.isclose(c["piston"]["nivel_rel_eje_dB"]["90"], 20 * np.log10(2 * j1(x) / x), atol=1e-6)
    assert abs(c["piston"]["nivel_rel_eje_dB"]["90"]) < 0.5 and abs(c["piston"]["contraste_dB"]) < 0.5
    # todos los casos de la matriz están escalados a la misma presión nominal: excursiones comparables
    for k in ("en_fase", "retardo_suma", "robusto_250", "robusto_1000", "robusto_3150", "sin_robustez"):
        assert c[k]["xmax_mm"] == 2.0
    # retardo y suma y diseño robusto apuntan a 40° (± 1° de la rejilla); el robusto da más contraste
    assert c["retardo_suma"]["pico"]["dif_deg"] < 1e-3 and c["robusto_1000"]["pico"]["dif_deg"] <= 1.0 + 1e-9
    assert c["robusto_1000"]["contraste_dB"]["p5"] > c["retardo_suma"]["contraste_dB"]["p95"]
    # 250 Hz: haz ancho (el lóbulo de −3 dB llega al borde) y menos contraste
    assert c["robusto_250"]["ancho_3dB_horizontal_deg"] is None
    assert c["robusto_250"]["contraste_dB"]["p95"] < c["robusto_1000"]["contraste_dB"]["p5"]
    # 3150 Hz: el máximo cae en el lóbulo de rejilla predicho, que H no distingue de la dirección pedida
    g = s["casos"]["rejilla"]["phi_rejilla_deg"]["3150"]
    assert abs(c["robusto_3150"]["pico"]["phi"] - g) <= 1.0 and c["robusto_3150"]["nivel_en_rejilla_dB"] > 0
    assert c["robusto_3150"]["correlacion_H_u0_rejilla"] > 0.98
    assert s["casos"]["rejilla"]["phi_rejilla_deg"]["1000"] is None
    assert s["casos"]["rejilla"]["f_max_sin_rejilla_Hz"] < 3150 < 4000
    # sin robustez: mejor con unidades idénticas, inservible con las simuladas y por encima de Xmax
    sr, rb = c["sin_robustez"], c["robusto_1000"]
    assert sr["contraste_nominal_dB"] > rb["contraste_nominal_dB"]
    assert sr["contraste_dB"]["p95"] < rb["contraste_dB"]["p5"] and sr["supera_xmax"] and not rb["supera_xmax"]


def test_scaling_does_not_change_contrast(pub):
    mod = _exp()
    s, q = pub
    base = json.loads((ROOT / "examples" / "matriz_8x8.json").read_text(encoding="utf-8"))
    mz = mod.md.Matriz(base, ROOT / "examples")
    u0 = direction(40, 0)
    a = mod.medir(mz, u0, q["robusto_1000"], 0.002)
    b = mod.medir(mz, u0, 3.7 * q["robusto_1000"], 0.002)
    assert np.isclose(a["contraste_dB"]["p50"], b["contraste_dB"]["p50"])
    assert (a["pico"]["phi"], a["pico"]["e"]) == (b["pico"]["phi"], b["pico"]["e"])
    assert np.isclose(a["pico"]["nivel_dB"], b["pico"]["nivel_dB"])
