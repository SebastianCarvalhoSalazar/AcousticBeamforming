"""Funciones de transferencia fuente → receptor, H [Pa·s/m³], con p = H q.

* :func:`monopole_free_field`: p = jωρ0 q e^{−jkr}/(4πr).
* :func:`baffled_piston`: pistón en pantalla infinita (plano y = 0, radiando hacia y > 0),
  campo lejano de cada pistón: p = jωρ0 q e^{−jkr} D(θ)/(2πr), D = 2J1(ka sinθ)/(ka sinθ),
  con θ medido desde la normal de la pantalla (Beranek & Mellow 2012, ec. 13.101–13.102).
  Requiere r ≫ a y r ≫ ka²/2 para cada pistón. Para ka → 0 es el doble que el monopolo libre
  (fuente en semiespacio).
* :func:`legacy_green`: e^{−jkr}/(4πr), sin el factor jωρ0, como ``AcousticBeamforming.m``.
  El campo que el original grafica sí lleva jωρ0 (inconsistencia de escala de 7603 a 1 kHz).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy.special import j1


def _distances(sources, receivers):
    d = receivers[:, None, :] - sources[None, :, :]
    return d, np.linalg.norm(d, axis=-1)


def legacy_green(sources, receivers, k: float) -> NDArray[np.complex128]:
    _, r = _distances(sources, receivers)
    return np.exp(-1j * k * r) / (4 * np.pi * r)


def monopole_free_field(sources, receivers, f: float, c: float = 343.0,
                        rho: float = 1.21) -> NDArray[np.complex128]:
    w = 2 * np.pi * f
    return 1j * w * rho * legacy_green(sources, receivers, w / c)


def baffled_piston(sources, receivers, f: float, radius: float, c: float = 343.0,
                   rho: float = 1.21) -> NDArray[np.complex128]:
    w = 2 * np.pi * f
    k = w / c
    d, r = _distances(sources, receivers)
    if np.any(d[..., 1] < 0):
        raise ValueError("receptores detrás de la pantalla (y < 0)")
    sin_t = np.sqrt(np.clip(1 - (d[..., 1] / r) ** 2, 0, 1))
    x = k * radius * sin_t
    D = np.ones_like(x)
    nz = x > 1e-8
    D[nz] = 2 * j1(x[nz]) / x[nz]
    return 1j * w * rho * np.exp(-1j * k * r) * D / (2 * np.pi * r)
