"""Cálculo de las velocidades volumétricas q de las fuentes.

* :func:`pressure_matching_pinv`: q = H⁺ p_t (``AcousticBeamforming.m``).
* :func:`pressure_matching_tikhonov`: q = (HᴴH + λI)⁻¹ Hᴴ p_t, con λ = β·σ_max(H)².
* :func:`pressure_matching_robust`: minimiza el error cuadrático **esperado** cuando la fuente i
  entrega g_i q_i en vez de q_i, con ganancias g_i independientes de media μ y varianza s²:

      E‖H diag(g) q − p_t‖² = ‖μ H q − p_t‖² + s² Σ_i |q_i|² ‖h_i‖²,

  donde h_i es la columna i de H. El mínimo de esta expresión más λ‖q‖² es

      q = (|μ|² HᴴH + s² diag(‖h_i‖²) + λI)⁻¹ μ* Hᴴ p_t.

  Es una regularización diagonal cuyo peso no se elige a mano: lo fija la dispersión medida o
  simulada de las fuentes. Derivación en docs/fisica.md; verificación por Monte Carlo en
  tests/test_solvers.py.
* :func:`acoustic_contrast_control`: maximiza qᴴR_B q / qᴴ(R_D + βI)q (Choi y Kim, JASA 111(4),
  1695–1700, 2002), con R_Z = H_Zᴴ H_Z / N_Z. La solución es el autovector de mayor autovalor;
  se escala para que la presión cuadrática media en la zona brillante sea la del objetivo.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh


def pressure_matching_pinv(H: NDArray, p_t: NDArray) -> NDArray[np.complex128]:
    return np.linalg.pinv(H) @ p_t


def _spectral_norm_sq(H: NDArray) -> float:
    return float(np.linalg.norm(H, 2) ** 2)


def pressure_matching_tikhonov(H: NDArray, p_t: NDArray, beta: float = 1e-3) -> NDArray[np.complex128]:
    lam = beta * _spectral_norm_sq(H)
    A = H.conj().T @ H + lam * np.eye(H.shape[1])
    return np.linalg.solve(A, H.conj().T @ p_t)


def pressure_matching_robust(H: NDArray, p_t: NDArray, gain_mean: complex, gain_var: float,
                             beta: float = 0.0) -> NDArray[np.complex128]:
    if gain_var < 0:
        raise ValueError("varianza negativa")
    lam = beta * _spectral_norm_sq(H)
    col = np.sum(np.abs(H) ** 2, axis=0)
    A = abs(gain_mean) ** 2 * (H.conj().T @ H) + np.diag(gain_var * col) + lam * np.eye(H.shape[1])
    return np.linalg.solve(A, np.conj(gain_mean) * (H.conj().T @ p_t))


def expected_error(H: NDArray, q: NDArray, p_t: NDArray, gain_mean: complex, gain_var: float) -> float:
    """E‖H diag(g) q − p_t‖² para ganancias independientes (media μ, varianza s²)."""
    col = np.sum(np.abs(H) ** 2, axis=0)
    return float(np.linalg.norm(gain_mean * (H @ q) - p_t) ** 2 + gain_var * np.sum(np.abs(q) ** 2 * col))


def acoustic_contrast_control(H: NDArray, bright: NDArray, p_t: NDArray,
                              beta: float = 1e-3) -> NDArray[np.complex128]:
    Hb, Hd = H[bright], H[~bright]
    Rb = Hb.conj().T @ Hb / Hb.shape[0]
    Rd = Hd.conj().T @ Hd / Hd.shape[0]
    Rd = Rd + beta * np.real(np.trace(Rd)) / Rd.shape[0] * np.eye(Rd.shape[0])
    _, vecs = eigh(Rb, Rd)
    q = vecs[:, -1]
    scale = np.sqrt(np.mean(np.abs(p_t[bright]) ** 2) / np.mean(np.abs(Hb @ q) ** 2))
    return q * scale
