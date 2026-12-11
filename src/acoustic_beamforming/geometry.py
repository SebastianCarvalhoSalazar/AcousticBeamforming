"""Geometría: arreglo lineal o matriz plana de fuentes, y receptores en semicírculo (plano z = 0).

Reproduce la geometría de ``legacy/AcousticBeamforming.m``: fuentes sobre el eje x centradas
en el origen, receptores en un semicírculo de radio R desde θ = 180° hasta θ = 0°, con θ
medido desde el eje x. La zona brillante son los receptores más cercanos al ángulo del haz.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Geometry:
    sources: NDArray[np.float64]  # [n_s, 3]
    receivers: NDArray[np.float64]  # [n_r, 3]
    bright: NDArray[np.bool_]  # [n_r]

    @property
    def dark(self) -> NDArray[np.bool_]:
        return ~self.bright

    @property
    def target(self) -> NDArray[np.complex128]:
        """Presión objetivo del código original: 1 Pa en la zona brillante, 0 en la oscura."""
        return self.bright.astype(complex)


def linear_array(n: int, spacing: float) -> NDArray[np.float64]:
    if n < 1 or spacing <= 0:
        raise ValueError("n >= 1 y spacing > 0")
    x = (np.arange(n) - (n - 1) / 2) * spacing
    return np.column_stack([x, np.zeros(n), np.zeros(n)])


def planar_array(nx: int, nz: int, dx: float, dz: float | None = None) -> NDArray[np.float64]:
    """Centros de una matriz rectangular en la pantalla (y = 0), centrada en el origen. Orden: filas de z
    creciente, y dentro de cada fila x creciente. Forma [nx·nz, 3]. Con nz = 1 es ``linear_array(nx, dx)``."""
    dz = dx if dz is None else dz
    if nx < 1 or nz < 1 or dx <= 0 or dz <= 0:
        raise ValueError("nx, nz >= 1 y separaciones > 0")
    x = (np.arange(nx) - (nx - 1) / 2) * dx
    z = (np.arange(nz) - (nz - 1) / 2) * dz
    X, Z = np.meshgrid(x, z)
    return np.column_stack([X.ravel(), np.zeros(X.size), Z.ravel()])


def semicircle(n: int, radius: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    theta = np.linspace(np.pi, 0, n)
    pts = np.column_stack([radius * np.cos(theta), radius * np.sin(theta), np.zeros(n)])
    return pts, theta


def beam_geometry(n_sources: int = 16, spacing: float = 0.0215, n_receivers: int = 37,
                  radius: float = 3.0, beam_deg: float = 115.0, half_width: int = 1) -> Geometry:
    """Geometría de ``AcousticBeamforming.m`` (valores por defecto iguales al original)."""
    rec, theta = semicircle(n_receivers, radius)
    i0 = int(np.argmin(np.abs(theta - np.deg2rad(beam_deg))))
    bright = np.zeros(n_receivers, dtype=bool)
    bright[max(i0 - half_width, 0):i0 + half_width + 1] = True
    return Geometry(linear_array(n_sources, spacing), rec, bright)
