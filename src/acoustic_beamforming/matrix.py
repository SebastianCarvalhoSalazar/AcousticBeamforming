"""Matriz plana de altavoces con dirección variable del haz: diseño robusto por dirección y sus métricas.

API pública (estable desde la versión 0.2.0):

- :class:`Matriz`: todo lo fijo de una configuración (``examples/matriz_8x8.json``): banco de fuentes, geometría,
  estadística de ganancias a la frecuencia de diseño y matrices de propagación a los puntos de control, de evaluación
  y del mapa. :meth:`Matriz.design` da el PM robusto hacia una dirección; :meth:`Matriz.evaluate`, su contraste en
  los arreglos de evaluación y el máximo del haz del arreglo dibujado.
- :func:`trayectoria`: :meth:`Matriz.design` y :meth:`Matriz.evaluate` en cada instante de la trayectoria de la
  configuración (o en los índices pedidos), con un ``progreso`` opcional.
- :func:`medir`: métricas de un juego de filtros q (contraste p5/p50/p95 y nominal, máximo del haz, ancho a −3 dB,
  excursión de pico p95 frente a Xmax); :func:`escalar`: q escalado para la presión objetivo con unidades nominales.
- :func:`contraste_zonas`, :func:`ancho_3db`, :func:`nivel_direccion_db`, :func:`percentiles`, :func:`sha256`.

Convención de ángulos (``steering``): φ > 0 hacia la derecha de quien mira la matriz de frente (−x); e > 0 hacia
arriba. Unidades SI: q en m³/s por unidad nominal (la velocidad de volumen real de cada unidad es U = g·q), presión en
Pa, distancias en m, ángulos en grados.

Supuestos del modelo (los mismos de ``propagation.baffled_piston``): pistones rígidos en pantalla infinita, campo
lejano de cada pistón, sin acoplamiento mutuo de radiación. Cada dirección es un régimen estacionario: no se simula
el transitorio de cambiar de filtro. Son resultados de simulación, no mediciones.

Este código estaba en ``experiments/matriz_direccion.py`` y ``experiments/matriz_capitulos.py``; se movió sin
cambiar el cálculo (las pruebas regeneran ``results/matriz_8x8`` y ``results/matriz_capitulos``).
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np

from .metrics import acoustic_contrast_db
from .propagation import baffled_piston
from .solvers import pressure_matching_robust
from .sources import load_source_bank
from .steering import (
    angle_between_deg,
    bright_cap,
    direction,
    hemisphere_points,
    planar_array,
)
from .steering import trajectory as _trajectory

__all__ = [
    "Matriz",
    "ancho_3db",
    "contraste_zonas",
    "escalar",
    "medir",
    "nivel_direccion_db",
    "percentiles",
    "sha256",
    "trayectoria",
]


def sha256(path: Path) -> str:
    """SHA-256 hexadecimal de un archivo (para citar el banco usado)."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def percentiles(x) -> dict:
    """p5, p50 y p95 de ``x``."""
    return {"p5": float(np.percentile(x, 5)), "p50": float(np.median(x)), "p95": float(np.percentile(x, 95))}


class Matriz:
    """Todo lo fijo de la configuración: banco, geometría, estadística y matrices de propagación.

    ``config`` es el diccionario de ``examples/matriz_8x8.json`` (con ``f_Hz`` cambiable) y ``base`` la carpeta
    respecto de la cual se resuelve ``config["banco"]``. Atributos útiles: ``pos`` (posiciones [n, 3] m), ``f`` (Hz),
    ``c`` (m/s), ``rho`` (kg/m³), ``radius`` (radio del pistón, m), ``mu`` y ``var`` (media compleja y varianza de la
    ganancia a ``f`` en los arreglos de estimación), ``g_eval`` (ganancias de los arreglos de evaluación a ``f``),
    ``k_dib`` (índice del arreglo dibujado dentro de los de evaluación), ``R`` (distancia de control, m), ``ctrl``,
    ``ev`` y ``map_u`` (direcciones unitarias de control, de evaluación y del mapa de 1°).
    """

    def __init__(self, config: dict, base: Path):
        self.cfg = cfg = config
        self.bank_path = (Path(base) / cfg["banco"]).resolve()
        self.bank = bank = load_source_bank(self.bank_path)
        m = cfg["matriz"]
        self.pos = planar_array(m["nx"], m["nz"], m["separacion_m"])
        if bank.u.shape[1] != len(self.pos):
            raise ValueError(f"el banco tiene {bank.u.shape[1]} unidades por arreglo y la matriz {len(self.pos)}")
        self.f = float(cfg["f_Hz"])
        self.i_f = bank.freq_index(self.f)
        air = bank.metadata["air"]
        self.c, self.rho, self.radius = float(air["c"]), float(air["rho"]), bank.radius
        est, ev = slice(*cfg["arreglos_estimacion"]), slice(*cfg["arreglos_evaluacion"])
        mu, var = bank.gain_statistics(est)
        self.mu, self.var = complex(mu[self.i_f]), float(var[self.i_f])
        self.g_eval = bank.gains[ev, :, self.i_f]
        self.k_dib = int(cfg["arreglo_dibujado"]) - ev.start
        if not 0 <= self.k_dib < self.g_eval.shape[0]:
            raise ValueError("el arreglo dibujado debe ser de evaluación")
        self.R = float(cfg["distancia_m"])
        self.ctrl = hemisphere_points(int(cfg["oscura"]["n_puntos_hemisferio"]))
        self.H_ctrl = self.H(self.R * self.ctrl)
        self.ev = hemisphere_points(int(cfg["evaluacion"]["n_puntos_hemisferio"]))
        self.H_ev = self.H(self.R * self.ev)
        paso = float(cfg["mapa"]["paso_deg"])
        self.map_phi = np.arange(-90, 90 + 1e-9, paso)
        self.map_e = np.arange(-90, 90 + 1e-9, paso)
        P, E = np.meshgrid(self.map_phi, self.map_e)
        self.map_u = direction(P, E)
        self.H_map = self.H(self.R * self.map_u.reshape(-1, 3))

    def H(self, receivers):
        """Matriz de propagación [n_receptores, n_unidades] (Pa por m³/s) a ``receivers`` [n, 3] m."""
        return baffled_piston(self.pos, receivers, self.f, self.radius, c=self.c, rho=self.rho)

    def design(self, u0):
        """q [m³/s] del PM robusto para la dirección u0 (y la H de la zona brillante de control)."""
        b = self.cfg["brillante"]
        Hb = self.H(self.R * bright_cap(u0, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
        dark = angle_between_deg(self.ctrl, u0) > float(self.cfg["oscura"]["exclusion_deg"])
        Hc = np.vstack([Hb, self.H_ctrl[dark]])
        p_t = np.concatenate([np.full(len(Hb), float(self.cfg["presion_objetivo_Pa"])), np.zeros(dark.sum())])
        return pressure_matching_robust(Hc, p_t.astype(complex), self.mu, self.var), Hb

    def evaluate(self, u0, q, Hb):
        """Contraste [dB] en cada arreglo de evaluación, nivel RMS [Pa] del arreglo dibujado en la zona brillante de
        control, dirección (φ, e) del máximo de |p| en el mapa de 1° y su ángulo [°] respecto de u0."""
        e = self.cfg["evaluacion"]
        ang = angle_between_deg(self.ev, u0)
        bright, dark = ang <= float(e["brillante_deg"]), ang >= float(e["oscura_deg"])
        sel = bright | dark
        P = (self.g_eval * q) @ self.H_ev.T
        ac = np.array([acoustic_contrast_db(p[sel], bright[sel]) for p in P])
        U = self.g_eval[self.k_dib] * q
        pb = float(np.sqrt(np.mean(np.abs(Hb @ U) ** 2)))
        pm = np.abs(self.H_map @ U).reshape(len(self.map_e), len(self.map_phi))
        i, j = np.unravel_index(np.argmax(pm), pm.shape)
        pico = (float(self.map_phi[j]), float(self.map_e[i]))
        return ac, pb, pico, float(angle_between_deg(direction(*pico), u0))


def trayectoria(config: dict, base: Path, frames: Sequence[int] | None = None,
                progreso: Callable[[int, int], None] | None = None, matriz: Matriz | None = None) -> dict:
    """:meth:`Matriz.design` y :meth:`Matriz.evaluate` en cada instante k/fps de la trayectoria de ``config``.

    Devuelve t, phi, e, segmento, q [n, n_unidades] (m³/s), contraste [n, n_eval] (dB), pico_phi, pico_e, dif_deg,
    p_brillante (Pa, arreglo dibujado), posiciones, mu y var. ``frames`` limita los índices; ``progreso(k, n)`` se
    llama tras cada instante; ``matriz`` reutiliza una :class:`Matriz` ya construida con la misma configuración.
    """
    mz = Matriz(config, base) if matriz is None else matriz
    tr = _trajectory(config["trayectoria"], float(config["fps"]))
    idx = np.arange(len(tr["t"])) if frames is None else np.asarray(frames)
    n, n_ev = len(idx), mz.g_eval.shape[0]
    res = {k: tr[k][idx] for k in ("t", "phi", "e", "segmento")}
    res.update(q=np.empty((n, len(mz.pos)), complex), contraste=np.empty((n, n_ev)), pico_phi=np.empty(n),
               pico_e=np.empty(n), dif_deg=np.empty(n), p_brillante=np.empty(n))
    for k, i in enumerate(idx):
        u0 = direction(tr["phi"][i], tr["e"][i])
        q, Hb = mz.design(u0)
        ac, pb, pico, dif = mz.evaluate(u0, q, Hb)
        res["q"][k], res["contraste"][k], res["p_brillante"][k] = q, ac, pb
        res["pico_phi"][k], res["pico_e"][k], res["dif_deg"][k] = pico[0], pico[1], dif
        if progreso is not None:
            progreso(k + 1, n)
    res.update(posiciones=mz.pos, mu=np.array(mz.mu), var=np.array(mz.var))
    return res


def contraste_zonas(ev, u0, cfg_ev: dict, P) -> np.ndarray:
    """Contraste [dB] de cada fila de presiones ``P`` en las direcciones ``ev``: brillante ≤ ``brillante_deg`` y
    oscura ≥ ``oscura_deg`` alrededor de u0."""
    ang = angle_between_deg(ev, u0)
    bright, dark = ang <= float(cfg_ev["brillante_deg"]), ang >= float(cfg_ev["oscura_deg"])
    sel = bright | dark
    return np.array([acoustic_contrast_db(p[sel], bright[sel]) for p in np.atleast_2d(P)])


def ancho_3db(mz: Matriz, U, pico) -> float | None:
    """Ancho horizontal a −3 dB (°) del lóbulo que contiene el máximo, en el corte e = e_pico de la rejilla de 1°."""
    i = int(np.argmin(np.abs(mz.map_e - pico[1])))
    row = np.abs(mz.H_map.reshape(len(mz.map_e), len(mz.map_phi), -1)[i] @ U)
    j = int(np.argmin(np.abs(mz.map_phi - pico[0])))
    lim = row[j] / np.sqrt(2)
    a, b = j, j
    while a > 0 and row[a - 1] >= lim:
        a -= 1
    while b < len(row) - 1 and row[b + 1] >= lim:
        b += 1
    if a == 0 or b == len(row) - 1:
        return None  # el lóbulo llega al borde del hemisferio
    return float(mz.map_phi[b] - mz.map_phi[a])


def nivel_direccion_db(mz: Matriz, U, u, pb, radio_deg=3.0) -> float:
    """Máximo de |p| a 3 m a menos de ``radio_deg`` de u (dB respecto de la zona brillante de control)."""
    pm = np.abs(mz.H_map @ U).reshape(len(mz.map_e), len(mz.map_phi))
    return float(20 * np.log10(pm[angle_between_deg(mz.map_u, u) <= radio_deg].max() / pb))


def escalar(mz: Matriz, u0, q, p_obj):
    """q escalado para que la zona brillante de control, con unidades nominales (g = 1), tenga la presión objetivo.

    El escalado no cambia el contraste ni la forma del haz; hace comparables los esfuerzos y las excursiones.
    Devuelve (q escalado, nivel nominal de la zona brillante antes de escalar en Pa).
    """
    b = mz.cfg["brillante"]
    Hb = mz.H(mz.R * bright_cap(u0, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
    pb_nom = float(np.sqrt(np.mean(np.abs(Hb @ q) ** 2)))
    return q * p_obj / pb_nom, pb_nom


def medir(mz: Matriz, u0, q, xmax: float) -> dict:
    """Métricas de un juego de filtros q de la matriz.

    Contraste en los arreglos de evaluación (p5, p50, p95) y con unidades nominales; para el arreglo dibujado,
    máximo de |p| a 3 m en la rejilla de 1° (dirección, distancia a u0 y nivel respecto de la zona brillante de
    control) y ancho horizontal a −3 dB; excursión de pico x = √2·|g·q|/(ω·Sd) (p95 sobre los arreglos de evaluación
    del máximo por unidad) frente a ``xmax`` [m].
    """
    b = mz.cfg["brillante"]
    Hb = mz.H(mz.R * bright_cap(u0, float(b["radio_anillo_deg"]), int(b["n_anillo"])))
    ac = contraste_zonas(mz.ev, u0, mz.cfg["evaluacion"], (mz.g_eval * q) @ mz.H_ev.T)
    ac_nom = float(contraste_zonas(mz.ev, u0, mz.cfg["evaluacion"], q @ mz.H_ev.T)[0])
    U = mz.g_eval[mz.k_dib] * q
    pb = float(np.sqrt(np.mean(np.abs(Hb @ U) ** 2)))
    pm = np.abs(mz.H_map @ U).reshape(len(mz.map_e), len(mz.map_phi))
    i, j = np.unravel_index(np.argmax(pm), pm.shape)
    pico = (float(mz.map_phi[j]), float(mz.map_e[i]))
    w, sd = 2 * np.pi * mz.f, np.pi * mz.radius ** 2
    x = np.sqrt(2) * np.abs(mz.g_eval * q) / (w * sd)
    x95 = float(np.percentile(x.max(axis=1), 95))
    return {"f_Hz": mz.f, "contraste_dB": percentiles(ac), "contraste_nominal_dB": ac_nom, "p_brillante_dibujado_Pa": pb,
            "pico": {"phi": pico[0], "e": pico[1], "dif_deg": float(angle_between_deg(direction(*pico), u0)),
                     "nivel_dB": float(20 * np.log10(pm[i, j] / pb))},
            "ancho_3dB_horizontal_deg": ancho_3db(mz, U, pico),
            "excursion_p95_mm": 1000 * x95, "xmax_mm": 1000 * xmax, "supera_xmax": bool(x95 > xmax),
            "q_rms": float(np.sqrt(np.mean(np.abs(q) ** 2)))}
