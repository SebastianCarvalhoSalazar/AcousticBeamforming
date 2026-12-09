"""Métricas de desempeño.

* Contraste acústico AC = 10·log10[(‖p_B‖²/N_B) / (‖p_D‖²/N_D)] (Choi y Kim, 2002).
* Error de reproducción normalizado ε = ‖p − p_t‖² / ‖p_t‖², en todos los receptores (el objetivo
  incluye p = 0 en la zona oscura) y solo en la zona brillante.
* Esfuerzo E = 10·log10(‖q‖² / |q_ref|²): q_ref es la velocidad volumétrica de una sola fuente,
  la central, que produce la misma presión cuadrática media en la zona brillante que el
  objetivo. E > 0 dB significa que el arreglo necesita más volumen desplazado que una sola fuente.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def acoustic_contrast_db(p: NDArray, bright: NDArray) -> float:
    return float(10 * np.log10(np.mean(np.abs(p[bright]) ** 2) / np.mean(np.abs(p[~bright]) ** 2)))


def reproduction_error(p: NDArray, p_t: NDArray, mask: NDArray | None = None) -> float:
    if mask is not None:
        p, p_t = p[mask], p_t[mask]
    return float(np.linalg.norm(p - p_t) ** 2 / np.linalg.norm(p_t) ** 2)


def array_effort_db(q: NDArray, H: NDArray, bright: NDArray, p_t: NDArray) -> float:
    c = H.shape[1] // 2
    hb = H[bright, c]
    q_ref = np.sqrt(np.mean(np.abs(p_t[bright]) ** 2) / np.mean(np.abs(hb) ** 2))
    return float(10 * np.log10(np.sum(np.abs(q) ** 2) / q_ref**2))


def db10(x: float) -> float:
    return float(10 * np.log10(x))
