"""Dirección variable del haz con una matriz 8 × 8 de PC68-4 (1 kHz): un diseño robusto por cada dirección.

Configuración: ``examples/matriz_8x8.json``. Banco: ``data/source_banks/pc68_sigma_bl_306_n64.npz`` (120 arreglos
de 64 unidades, σ_Bl = 30,6 %; lo genera AcousticSourceModeling, ``experiments/banco_fuentes.py``).

La clase ``Matriz`` y el bucle ``trayectoria`` están en la librería (``acoustic_beamforming.matrix``);
este script solo los aplica a la configuración y guarda las salidas.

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

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.matrix import Matriz, sha256, trayectoria

__all__ = ["CONFIG", "OUT", "Matriz", "run", "sha256"]

CONFIG = ROOT / "examples" / "matriz_8x8.json"
OUT = ROOT / "results" / "matriz_8x8"


def run(config_path: Path = CONFIG, out: Path = OUT, frames=None) -> dict:
    """Calcula la trayectoria completa (o solo los índices ``frames``) y, si ``out`` no es None, la guarda."""
    cfg = json.loads(Path(config_path).read_text(encoding="utf-8"))
    mz = Matriz(cfg, Path(config_path).parent)
    res = trayectoria(cfg, Path(config_path).parent, frames, matriz=mz)
    n, n_ev = len(res["t"]), mz.g_eval.shape[0]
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
