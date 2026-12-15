"""Casos que explican, paso a paso, el problema de dirigir el haz de la matriz 8 × 8 de PC68-4.

Configuración: ``examples/matriz_capitulos.json``. Usa la geometría, el banco, las zonas y la evaluación de
``examples/matriz_8x8.json`` (la clase ``Matriz`` de ``acoustic_beamforming.matrix``) y el Xmax de la ficha
técnica (``examples/diseno_pc68_xmax.json``). Dirección fija u0 = u(φ, e) de la configuración (40°, 0°).

Casos (q en m³/s por unidad nominal; la velocidad real de cada unidad es U = g·q). Todos los q de la matriz se escalan
para que la zona brillante de control tenga la presión objetivo con unidades nominales (``escalar``): el escalado no
cambia el contraste ni la forma del haz y hace comparables esfuerzos y excursiones. Los diseños PM guardan también el
nivel que daban antes de escalar.

- ``piston``: un PC68-4 solo en el centro de la pantalla (1 kHz). q tal que |p| = presión objetivo en el eje a 3 m.
- ``en_fase``: las 64 unidades con el mismo q (1 kHz), escalado para la presión objetivo al frente.
- ``retardo_suma``: pesos de retardo y suma hacia u0 (``steering.delay_and_sum``), escalados para la presión objetivo
  en la zona brillante con unidades nominales.
- ``robusto_<f>``: PM robusto hacia u0 a cada frecuencia de ``frecuencias_Hz`` (igual que ``matriz_direccion``).
- ``sin_robustez``: PM con unidades supuestas idénticas (s² = 0, β = 0) hacia u0 a 1 kHz.

Métricas de cada caso (``acoustic_beamforming.matrix.medir``):

- contraste en los 80 arreglos de evaluación (p5, p50, p95) y con unidades nominales (g = 1);
- arreglo dibujado: máximo de |p| a 3 m en la rejilla de 1°, su distancia a u0 y su nivel respecto de la zona
  brillante de control; ancho horizontal a −3 dB del lóbulo del máximo;
- excursión de pico x = √2·|g·q|/(ω·Sd), igual que ``design.py``: p95 sobre los arreglos de evaluación del máximo
  por unidad, frente al Xmax de la ficha.

Además, el criterio de lóbulos de rejilla d < λ/(1 + |sin θ0|) para el paso horizontal de la matriz y, donde la teoría
predice un lóbulo de rejilla, el nivel simulado en esa dirección y la correlación entre las columnas de H hacia u0 y
hacia esa dirección (≈ 1: ningún filtro puede separarlas).

Salidas (``results/matriz_capitulos/``): ``casos.npz`` (q de cada caso y posiciones) y ``resumen.json``.

Uso: python experiments/matriz_capitulos.py [config] [salida]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "experiments"))

import matriz_direccion as md

from acoustic_beamforming.matrix import (
    contraste_zonas,
    escalar,
    medir,
    nivel_direccion_db,
)
from acoustic_beamforming.propagation import baffled_piston
from acoustic_beamforming.steering import (
    bright_cap,
    delay_and_sum,
    direction,
    grating_lobe_deg,
    grating_lobe_free_max_hz,
)

CONFIG = ROOT / "examples" / "matriz_capitulos.json"
OUT = ROOT / "results" / "matriz_capitulos"


def run(config_path: Path = CONFIG, out: Path | None = OUT) -> dict:
    config_path = Path(config_path)
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    base_path = config_path.parent / cfg["base"]
    base = json.loads(base_path.read_text(encoding="utf-8"))
    xmax = float(json.loads((config_path.parent / cfg["limites"]).read_text(encoding="utf-8"))["limits"]["xmax_m"])
    u0 = direction(cfg["direccion"]["phi"], cfg["direccion"]["e"])
    p_obj = float(base["presion_objetivo_Pa"])
    f0 = float(cfg["f_Hz"])
    mats = {f: md.Matriz({**base, "f_Hz": f}, base_path.parent) for f in sorted({f0, *cfg["frecuencias_Hz"]})}
    mz = mats[f0]
    b = base["brillante"]
    Hb = mz.H(mz.R * bright_cap(u0, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
    q, res = {}, {}

    # un pistón en el centro de la pantalla
    p0 = np.zeros((1, 3))
    h_eje = baffled_piston(p0, np.array([[0, mz.R, 0.0]]), f0, mz.radius, c=mz.c, rho=mz.rho)[0, 0]
    q["piston"] = np.array([p_obj / abs(h_eje)], complex)
    k = 2 * np.pi * f0 / mz.c
    niv = {}
    for th in (30, 60, 90):
        h = baffled_piston(p0, mz.R * direction(th, 0.0)[None], f0, mz.radius, c=mz.c, rho=mz.rho)[0, 0]
        niv[str(th)] = float(20 * np.log10(abs(h) / abs(h_eje)))
    Hp = baffled_piston(p0, mz.R * mz.ev, f0, mz.radius, c=mz.c, rho=mz.rho)
    res["piston"] = {"f_Hz": f0, "ka": float(k * mz.radius), "nivel_rel_eje_dB": niv,
                     "contraste_dB": float(contraste_zonas(mz.ev, u0, base["evaluacion"], (Hp @ q["piston"])[None])[0])}

    # matriz en fase (al frente) y retardo y suma (hacia u0), escalados con unidades nominales
    frente = direction(0.0, 0.0)
    Hf = mz.H(mz.R * bright_cap(frente, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
    w = np.ones(len(mz.pos), complex)
    q["en_fase"], _ = escalar(mz, frente, w, p_obj)
    res["en_fase"] = {**medir(mz, frente, q["en_fase"], xmax), "phi": 0.0, "e": 0.0}
    q["retardo_suma"], _ = escalar(mz, u0, delay_and_sum(mz.pos, u0, f0, mz.c), p_obj)
    res["retardo_suma"] = medir(mz, u0, q["retardo_suma"], xmax)

    # PM robusto a cada frecuencia y PM sin robustez a f0
    for f in cfg["frecuencias_Hz"]:
        m = mats[f]
        q[f"robusto_{f:g}"], pb0 = escalar(m, u0, m.design(u0)[0], p_obj)
        res[f"robusto_{f:g}"] = {**medir(m, u0, q[f"robusto_{f:g}"], xmax), "p_brillante_sin_escalar_Pa": pb0}
    m = md.Matriz({**base, "f_Hz": f0}, base_path.parent)
    m.var = 0.0  # unidades supuestas idénticas: PM sin el término de varianza
    q["sin_robustez"], pb0 = escalar(mz, u0, m.design(u0)[0], p_obj)
    res["sin_robustez"] = {**medir(mz, u0, q["sin_robustez"], xmax), "p_brillante_sin_escalar_Pa": pb0}

    d = float(base["matriz"]["separacion_m"])
    th0 = float(cfg["direccion"]["phi"])
    res["rejilla"] = {"separacion_m": d, "phi0_deg": th0, "f_max_sin_rejilla_Hz": grating_lobe_free_max_hz(d, th0, mz.c),
                      "f_media_longitud_onda_Hz": float(mz.c / (2 * d)),
                      "phi_rejilla_deg": {f"{f:g}": grating_lobe_deg(d, th0, f, mz.c) for f in cfg["frecuencias_Hz"]}}
    for f in cfg["frecuencias_Hz"]:
        pr = res["rejilla"]["phi_rejilla_deg"][f"{f:g}"]
        if pr is not None:  # nivel simulado en la dirección predicha, y si H distingue esa dirección de u0
            m, key = mats[f], f"robusto_{f:g}"
            U = m.g_eval[m.k_dib] * q[key]
            ur = direction(pr, cfg["direccion"]["e"])
            res[key]["nivel_en_rejilla_dB"] = nivel_direccion_db(m, U, ur, res[key]["p_brillante_dibujado_Pa"])
            h0, hr = m.H(m.R * u0[None])[0], m.H(m.R * ur[None])[0]
            res[key]["correlacion_H_u0_rejilla"] = float(abs(np.vdot(h0, hr)) / (np.linalg.norm(h0) * np.linalg.norm(hr)))
    summary = {"configuracion": cfg, "base": base, "banco_sha256": md.sha256(mz.bank_path),
               "convencion": "φ > 0 hacia la derecha de quien mira la matriz de frente (−x); e > 0 hacia arriba",
               "c_m_s": mz.c, "casos": res,
               "nota": "Simulación: pistones en pantalla infinita, campo lejano de cada pistón, sin acoplamiento mutuo; "
                       "contraste en los arreglos de evaluación; excursión de pico para la presión objetivo."}
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / "casos.npz", posiciones=mz.pos, **{k_: v for k_, v in q.items()})
        (out / "resumen.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {"q": q, "resumen": summary}


if __name__ == "__main__":
    a = sys.argv[1:]
    run(Path(a[0]) if a else CONFIG, Path(a[1]) if len(a) > 1 else OUT)
