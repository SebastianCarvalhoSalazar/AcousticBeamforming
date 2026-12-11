"""Dirección variable del haz con una matriz 8 × 8 de PC68-4 (1 kHz): un diseño robusto por cada dirección.

Configuración: ``examples/matriz_8x8.json``. Banco: ``data/source_banks/pc68_sigma_bl_306_n64.npz`` (120 arreglos
de 64 unidades, σ_Bl = 30,6 %; lo genera AcousticSourceModeling, ``experiments/banco_fuentes.py``).

Para cada instante k/fps de la trayectoria de la configuración:

1. dirección pedida u0 = u(φ, e) (convención de ``steering``: φ > 0 hacia la derecha de quien mira de frente);
2. H con ``propagation.baffled_piston`` a los puntos de control a 3 m: zona brillante = casquete que gira con u0,
   zona oscura = 800 direcciones del hemisferio a más de 5° de u0;
3. q = ``solvers.pressure_matching_robust(H, p_t, μ, s²)``, con μ y s² de ``SourceBank.gain_statistics`` en los
   arreglos de estimación (0–39) a 1 kHz;
4. evaluación en los 80 arreglos de evaluación (40–119): contraste en 6000 direcciones (brillante ≤ 5°, oscura
   ≥ 10°); para el arreglo dibujado (el 40), nivel en la zona brillante de control y dirección del máximo de |p| a
   3 m en una rejilla de 1° en (φ, e).

Cada instante es el régimen estacionario de su dirección: no se simula el transitorio de cambiar de filtro, y los
filtros no se interpolan entre instantes.

Salidas (``results/matriz_8x8/``):
- ``direcciones.npz``: t, phi, e, segmento, q [n, 64] (m³/s), contraste [n, 80] (dB), pico_phi, pico_e,
  dif_deg (ángulo entre la pedida y el máximo), p_brillante (Pa, arreglo dibujado), posiciones, mu, var;
- ``resumen.json``: configuración usada, SHA-256 del banco y resumen de toda la trayectoria.

Uso: python experiments/matriz_direccion.py [config] [salida]
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.metrics import acoustic_contrast_db  # noqa: E402
from acoustic_beamforming.propagation import baffled_piston  # noqa: E402
from acoustic_beamforming.solvers import pressure_matching_robust  # noqa: E402
from acoustic_beamforming.sources import load_source_bank  # noqa: E402
from acoustic_beamforming.steering import (angle_between_deg, bright_cap, direction,  # noqa: E402
                                           hemisphere_points, planar_array, trajectory)

CONFIG = ROOT / "examples" / "matriz_8x8.json"
OUT = ROOT / "results" / "matriz_8x8"


class Matriz:
    """Todo lo fijo de la configuración: banco, geometría, estadística y matrices de propagación."""

    def __init__(self, config: dict, base: Path):
        self.cfg = cfg = config
        self.bank_path = (base / cfg["banco"]).resolve()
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


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(config_path: Path = CONFIG, out: Path = OUT, frames=None) -> dict:
    """Calcula la trayectoria completa (o solo los índices ``frames``) y, si ``out`` no es None, la guarda."""
    cfg = json.loads(Path(config_path).read_text(encoding="utf-8"))
    mz = Matriz(cfg, Path(config_path).parent)
    tr = trajectory(cfg["trayectoria"], float(cfg["fps"]))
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
    res.update(posiciones=mz.pos, mu=np.array(mz.mu), var=np.array(mz.var))
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / "direcciones.npz", **res)
        p50 = np.median(res["contraste"], axis=1)
        summary = {
            "configuracion": cfg,
            "banco_sha256": sha256(mz.bank_path),
            "convencion": "φ > 0 hacia la derecha de quien mira la matriz de frente (−x); e > 0 hacia arriba",
            "n_instantes": int(n),
            "n_arreglos_evaluacion": int(n_ev),
            "ganancia_1kHz": {"mu_abs": abs(mz.mu), "s": float(np.sqrt(mz.var))},
            "contraste_p50_dB": {"min": float(p50.min()), "max": float(p50.max())},
            "contraste_p5_min_dB": float(np.percentile(res["contraste"], 5, axis=1).min()),
            "dif_deg": {"mediana": float(np.median(res["dif_deg"])), "p95": float(np.percentile(res["dif_deg"], 95)),
                        "max": float(res["dif_deg"].max())},
            "nota": "Simulación: pistones en pantalla infinita, campo lejano de cada pistón, sin acoplamiento mutuo. "
                    "Cada instante es el régimen estacionario de su dirección (sin transitorio de cambio de filtro).",
        }
        (out / "resumen.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    run(Path(a[0]) if a else CONFIG, Path(a[1]) if len(a) > 1 else OUT)
