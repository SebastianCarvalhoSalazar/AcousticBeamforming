"""Animación profesional (experiments/animacion_pro): lo que se ve en pantalla sale de los resultados publicados.

(a) Cada cifra del manifiesto ``results/animacion_pro/textos.json`` (todos los números y textos que dibuja
    ``render.py``) coincide con los resultados publicados del repositorio.
(b) El campo dibujado en el plano 3D, leído de vuelta desde los píxeles del render (inversión de la tabla de
    colores), coincide con el modelo (``propagation.baffled_piston``) en puntos de control: campo armónico a 1 kHz
    y pulso sintetizado con TODOS los bins del FIR (no solo los que usa el render). Requiere pyvista/VTK.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
TEXTOS = ROOT / "results" / "animacion_pro" / "textos.json"


def _j(*p):
    return json.loads(ROOT.joinpath(*p).read_text(encoding="utf-8"))


def _es(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


@pytest.fixture(scope="module")
def man():
    if not TEXTOS.exists():
        pytest.skip("falta results/animacion_pro/textos.json (python experiments/animacion_pro/render.py --storyboard)")
    return json.loads(TEXTOS.read_text(encoding="utf-8"))


def _textos(c):
    """Todas las cadenas del contenido, aplanadas."""
    out = []
    for v in c.values():
        if isinstance(v, dict):
            out += _textos(v)
        elif isinstance(v, list):
            out += [s for s in v if isinstance(s, str)]
        elif isinstance(v, str):
            out.append(v)
    return out


# --------------------------------------------------------------------------- (a) cifras en pantalla
def test_numeros_clave_y_barras_de_contraste(man):
    d = _j("results", "diseno_pc68", "diseno.json")
    x = _j("results", "diseno_pc68_xmax", "diseno.json")
    et = {s["key"]: s for s in _j("results", "animacion", "etapas.json")["stages"]}
    i = d["f_Hz"].index(1000.0)
    by = d["performance"][i]["sigma_interval"]["by_bank"]
    pub = {"normal": et["normal"]["AC_dB"],  # radiación sin control: no es un diseño publicado (etapas.json)
           "pinv_nominal": {"p50": d["comparison"]["pinv"][i]["nominal"]["AC_dB"]},
           "pinv_real": d["comparison"]["pinv"][i]["actual"]["AC_dB"],
           "tikhonov_real": d["comparison"]["tikhonov"][i]["actual"]["AC_dB"],
           "robust_real": d["performance"][i]["actual"]["AC_dB"],
           "xmax_125": x["performance"][0]["actual"]["AC_dB"],
           "fir": et["fir"]["AC_dB"], "fir_eq": et["fir_eq"]["AC_dB"]}
    c, filas = man["contenido"], man["contraste_filas"]
    for k, ref in pub.items():
        for q, v in ref.items():
            if q in filas[k]:
                assert math.isclose(filas[k][q], v, rel_tol=1e-9, abs_tol=1e-9), (k, q)
        if k != "fir_eq":
            assert math.isclose(c[k]["numero"], ref["p50"], rel_tol=1e-9), k
        if c[k].get("rango"):
            assert np.allclose(c[k]["rango"], [ref["p5"], ref["p95"]], rtol=1e-9), k
    sig = [by["diseño"]["AC_dB_p50"]] + [by[f"pc68_sigma_bl_{s}"]["AC_dB_p50"] for s in ("100", "050", "020")]
    assert np.allclose(filas["sigma"], sig, rtol=1e-9) and np.allclose(c["sigma"]["numero"], sig, rtol=1e-9)
    assert math.isclose(c["fir_eq"]["numero"], 100 * et["fir_eq"]["pulse_err_p50"], rel_tol=1e-9)


def test_textos_citan_los_resultados_publicados(man):
    d = _j("results", "diseno_pc68", "diseno.json")
    x = _j("results", "diseno_pc68_xmax", "diseno.json")
    fir = _j("results", "fir_pc68", "fir.json")
    ora = _j("results", "robustez_oraculo.json")["oracle"]["pc68_sigma_bl_306"]["1000.0"]
    an = _j("results", "animacion", "etapas.json")
    et = {s["key"]: s for s in an["stages"]}
    xmax = _j("examples", "diseno_pc68_xmax.json")["limits"]["xmax_m"]
    txt = " ".join(_textos(man["contenido"]))
    i125 = d["f_Hz"].index(125.0)
    lv = [b["bright_rms_pa"]["p50"] for b in fir["third_octaves"] if 200 <= b["fc_Hz"] <= 4000]
    esperado = [
        f"+{_es(max(et['pinv_nominal']['drive_db']), 0)} dB sobre la etapa 1",
        f"{_es(20 * math.log10(et['pinv_nominal']['q_norm_1pa'] / et['tikhonov_real']['q_norm_1pa']), 0)} dB menores",
        f"Señales {_es(20 * math.log10(et['pinv_nominal']['q_norm_1pa'] / et['robust_real']['q_norm_1pa']), 0)} dB",
        f"β ≈ {_es(an['beta_equivalente_robusto'], 3)}", f"a posteriori: {_es(ora['tikhonov_oracle_beta'], 3)}",
        f"Xmax = {_es(1000 * xmax)} mm",
        f"1 Pa exigiría {_es(1000 * d['performance'][i125]['at_target']['excursion_p95_max_unit_m'])} mm",
        f"nivel {_es(x['performance'][0]['actual']['bright_rms_pa']['p50'], 2)} Pa",
        f"latencia {_es(fir['fir']['latency_ms'])} ms",
        f"{_es(et['fir']['fir_max_abs_dAC_dB'], 2)} dB frente al diseño ideal",
        f"nivel {_es(min(lv), 2)}–{_es(max(lv), 2)} Pa de 200 Hz a 4 kHz",
        f"entrada máxima {_es(et['fir_eq']['max_input_pa']['fir'], 2)} → {_es(fir['max_input']['pa'], 2)} Pa",
        f"{_es(100 * et['fir_eq']['pulse_err_p50'], 0)} % de error; sin ecualizar, "
        f"{_es(100 * et['fir']['pulse_err_p50'], 0)} %",
        f"{fir['fir']['taps']} coeficientes a {_es(fir['fir']['fs'] / 1000, 0)} kHz",
    ]
    faltan = [e for e in esperado if e not in txt]
    assert not faltan, faltan
    assert math.isclose(et["fir_eq"]["max_input_pa"]["fir_eq"], fir["max_input"]["pa"], rel_tol=1e-9)
    # en pantalla: frases cortas (≤ 15 palabras) y decimales con coma
    for s in _textos(man["contenido"]):
        if "$" in s:
            continue
        assert not any(ch.isdigit() and s[j + 1:j + 2] == "." and s[j + 2:j + 3].isdigit()
                       for j, ch in enumerate(s[:-2])), f"punto decimal en «{s}»"
    for k, e in man["contenido"].items():
        for f in e.get("frases", []):
            assert len([w for w in f.replace("·", " ").split() if any(ch.isalnum() for ch in w)]) <= 15, f


def test_conos_escala_y_geometria(man):
    co = man["conos"]
    xmax = _j("examples", "diseno_pc68_xmax.json")["limits"]["xmax_m"]
    assert co["xmax_m"] == xmax
    # con el límite de Xmax impuesto, el arreglo mostrado no lo supera (el diseño lo garantiza en el 95 %)
    assert co["excursion_pico_max_m"]["xmax_125"] <= xmax
    # pinv sin regularizar pide mucho más que Xmax: el rótulo lo dice con la cifra calculada
    ex = co["excursion_pico_max_m"]["pinv_nominal"]
    assert f"{_es(1000 * ex, 0)} mm, {_es(ex / xmax, 0)} veces Xmax" in man["contenido"]["pinv_nominal"]["excursion"]
    g = man["geometria_altavoz_m"]
    a = _j("results", "diseno_pc68", "diseno.json")["radius_m"]
    # opción B: cono + media suspensión = 2a (diámetro efectivo del modelo)
    assert math.isclose(g["cono_d"] + (g["suspension_d"] - g["cono_d"]) / 2, 2 * a, rel_tol=1e-6)
    esc = man["escalas"]
    assert esc["armonico_lim"] > 0 and esc["pulso_lim"] > 0 and esc["pulso_lentitud_etapas"] > 100


# --------------------------------------------------------------------------- (b) píxeles frente al modelo
@pytest.fixture(scope="module")
def entorno():
    pytest.importorskip("pyvista")
    pytest.importorskip("colorcet")
    sys.path.insert(0, str(ROOT / "experiments" / "animacion_pro"))
    import os
    os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
    import datos
    import escena
    from tema import TEMAS
    r = datos.cargar()
    T = TEMAS["claro"]
    E = escena.Escena(r, T, size=(1280, 720))
    dom = np.array([[-3.5, 0, 0], [3.5, 0, 0], [-3.5, 3.5, 0], [3.5, 3.5, 0]])
    d = np.array([np.sin(np.deg2rad(22)) * np.cos(np.deg2rad(55)), np.cos(np.deg2rad(22)) * np.cos(np.deg2rad(55)),
                  np.sin(np.deg2rad(55))])
    E.encuadrar(d, 30.0, dom, (96, 120, 1824, 1000))  # vista alta: píxeles de ~5 mm en el plano
    return datos, escena, r, T, E


def _puntos_control(r, rmin, n=900, seed=0):
    """Puntos del plano lejos de receptores, arco, eje del haz, borde y región cercana."""
    rng = np.random.default_rng(seed)
    geo = r["geo"]
    p = np.column_stack([rng.uniform(-3.3, 3.3, n), rng.uniform(0.2, 3.3, n), np.zeros(n)])
    ok = np.ones(n, bool)
    for s in geo.sources:
        ok &= np.hypot(p[:, 0] - s[0], p[:, 1] - s[1]) > rmin + 0.06
    for q in geo.receivers:
        ok &= np.hypot(p[:, 0] - q[0], p[:, 1] - q[1]) > 0.08
    rho = np.hypot(p[:, 0], p[:, 1])
    ok &= np.abs(rho - 3.0) > 0.06
    u = np.array([np.cos(np.deg2rad(115)), np.sin(np.deg2rad(115))])
    ok &= np.abs(p[:, 0] * u[1] - p[:, 1] * u[0]) > 0.06
    return p[ok]


def _leer(E, escena, T, img, pts, lim):
    """Valor dibujado en cada punto: píxel que contiene su proyección, invertido con la tabla de colores, y el
    punto exacto del plano z = 0 que ve el centro de ese píxel."""
    ren = E.pl.renderer
    w, h = E.pl.window_size
    tabla = escena.lut(T)[:, :3].astype(float)
    vals, mundo, dist = [], [], []
    for p in pts:
        ren.SetWorldPoint(*p, 1.0)
        ren.WorldToDisplay()
        x, y, _ = ren.GetDisplayPoint()
        i, j = int(np.floor(x)), int(np.floor(y))
        if not (2 <= i < w - 2 and 2 <= j < h - 2):
            continue
        col = img[h - 1 - j, i, :3].astype(float)
        dd = np.linalg.norm(tabla - col, axis=1)
        k = int(np.argmin(dd))
        rayo = []
        for zd in (0.0, 1.0):
            ren.SetDisplayPoint(i + 0.5, j + 0.5, zd)
            ren.DisplayToWorld()
            q = np.array(ren.GetWorldPoint())
            rayo.append(q[:3] / q[3])
        a, b = rayo
        t = a[2] / (a[2] - b[2])
        mundo.append(a + t * (b - a))
        vals.append(-lim + 2 * lim * k / (escena.N_LUT - 1))
        dist.append(dd[k])
    return np.array(vals), np.array(mundo), np.array(dist)


def test_campo_armonico_dibujado_igual_al_modelo(entorno):
    datos, escena, r, T, E = entorno
    from acoustic_beamforming.propagation import baffled_piston
    st = {s["key"]: s for s in r["stages"]}["robust_real"]
    F = datos.campo_armonico(r, st)  # la malla del video (4 mm)
    fase, lim = 0.7, 2.0
    E.campo(np.real(F["h"] * np.exp(1j * fase)), lim)
    img = E.imagen()
    v, m, dist = _leer(E, escena, T, img, _puntos_control(r, float(F["rmin"])), lim)
    qa = st["g"] * st["q"]
    mod = np.real(baffled_piston(r["geo"].sources, m, st["f_Hz"], r["a"], c=r["c"], rho=r["rho"]) @ qa
                  * np.exp(1j * fase)) / float(F["ref_pa"])
    sel = (dist < 6) & (np.abs(mod) < 0.95 * lim)  # píxel puro del campo y sin saturar
    assert sel.sum() > 200
    # presupuesto: paso de la tabla (2·lim/254 = 0,016) + error de posición subpíxel (< 1 mm con píxeles de ~5 mm,
    # donde el gradiente llega a ~40 por metro); medido en desarrollo: mediana 0,005, máximo 0,047
    err = np.abs(v[sel] - mod[sel])
    assert np.median(err) < 0.02 and np.max(err) < 0.06, (np.median(err), np.max(err))


def test_pulso_dibujado_igual_a_la_sintesis_completa(entorno):
    datos, escena, r, T, E = entorno
    from acoustic_beamforming.propagation import baffled_piston
    cp = datos.campo_pulso(r, "fir")  # la malla del video (8 mm)
    t = datos.ac.PULSE_T0 + r["fir"]["latency_s"] + 0.006  # frente de onda a ~2 m del arreglo
    zh, _ = datos.pulso_en(cp, t)
    lim = 1.0
    E.campo(zh, lim)
    img = E.imagen()
    v, m, dist = _leer(E, escena, T, img, _puntos_control(r, cp["rmin"], n=1500, seed=1), lim)
    f, fs, n_fft, kb, w, S, qa, keep = datos.espectro_pulso(r, "fir")
    mod = np.zeros(len(m))
    for i in range(f.size):  # todos los bins, no solo los conservados por el render
        if S[i] == 0:
            continue
        P = baffled_piston(r["geo"].sources, m, f[i], r["a"], c=r["c"], rho=r["rho"]) @ qa[i] * S[i]
        mod += w[i] * np.real(P * np.exp(2j * np.pi * kb[i] * fs * t / n_fft)) / n_fft
    sel = (dist < 6) & (np.abs(mod) < 0.95 * lim)
    assert sel.sum() > 200 and np.abs(mod[sel]).max() > 0.3  # el frente de onda cae en los puntos de control
    err = np.abs(v[sel] - mod[sel])
    assert np.median(err) < 0.01 and np.max(err) < 0.03, (np.median(err), np.max(err))
