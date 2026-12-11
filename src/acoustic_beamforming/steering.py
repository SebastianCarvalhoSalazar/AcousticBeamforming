"""Dirección variable del haz con arreglos planos: geometría, puntos de control en el hemisferio y trayectorias.

Mismo modelo que el resto del paquete: pistones en pantalla infinita (plano y = 0, radiando hacia y > 0), campo
lejano de cada pistón (:func:`propagation.baffled_piston`), sin acoplamiento mutuo, sin sala.

Convención de ángulos (vista desde el frente, del lado del oyente):

* φ, ángulo horizontal: φ > 0 hacia la derecha de quien mira la matriz de frente, es decir, hacia −x;
* e, elevación: e > 0 hacia arriba (+z).

u(φ, e) = (−sin φ cos e, cos φ cos e, sin e).

Zona brillante y oscura de diseño, para una dirección pedida u0 (receptores a una distancia R):

* brillante: u0 y un anillo de ``n_anillo`` puntos a ``radio_anillo_deg`` de u0 (giran con u0, de modo que el
  diseño varía de forma continua con la dirección);
* oscura: los puntos de una rejilla casi uniforme del hemisferio frontal (:func:`hemisphere_points`) a más de
  ``exclusion_deg`` de u0.

Evaluación: en una rejilla densa del hemisferio, brillante a ≤ ``eval_brillante_deg`` de u0 y oscura a
≥ ``eval_oscura_deg`` (la franja intermedia es la guarda y no cuenta).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray


def planar_array(nx: int, nz: int, dx: float, dz: float | None = None) -> NDArray[np.float64]:
    """Centros de una matriz rectangular en la pantalla (y = 0), centrada en el origen. Orden: filas de z
    creciente, y dentro de cada fila x creciente. Forma [nx·nz, 3]."""
    dz = dx if dz is None else dz
    x = (np.arange(nx) - (nx - 1) / 2) * dx
    z = (np.arange(nz) - (nz - 1) / 2) * dz
    X, Z = np.meshgrid(x, z)
    return np.column_stack([X.ravel(), np.zeros(X.size), Z.ravel()])


def direction(phi_deg, e_deg) -> NDArray[np.float64]:
    """Vector unitario u(φ, e) (convención del módulo). Admite arreglos: forma [..., 3]."""
    p, e = np.deg2rad(np.asarray(phi_deg, float)), np.deg2rad(np.asarray(e_deg, float))
    return np.stack([-np.sin(p) * np.cos(e), np.cos(p) * np.cos(e), np.sin(e) * np.ones_like(p)], -1)


def angles(u) -> tuple[NDArray, NDArray]:
    """(φ, e) en grados de vectores unitarios u [..., 3]."""
    u = np.asarray(u, float)
    return np.rad2deg(np.arctan2(-u[..., 0], u[..., 1])), np.rad2deg(np.arcsin(np.clip(u[..., 2], -1, 1)))


def angle_between_deg(u, v) -> NDArray:
    return np.rad2deg(np.arccos(np.clip(np.sum(np.asarray(u) * np.asarray(v), -1), -1, 1)))


def hemisphere_points(n: int) -> NDArray[np.float64]:
    """n direcciones casi uniformes en el hemisferio frontal (y > 0), espiral de Fibonacci en y ∈ (0, 1)."""
    i = np.arange(n) + 0.5
    y = i / n
    r = np.sqrt(1 - y ** 2)
    ang = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([r * np.cos(ang), y, r * np.sin(ang)])


def bright_cap(u0, radius_deg: float = 4.0, n_ring: int = 6) -> NDArray[np.float64]:
    """u0 y un anillo de n_ring direcciones a radius_deg de u0. Forma [1 + n_ring, 3]."""
    u0 = np.asarray(u0, float) / np.linalg.norm(u0)
    t = np.array([1.0, 0, 0]) if abs(u0[0]) < 0.9 else np.array([0, 0, 1.0])
    e1 = np.cross(u0, t)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u0, e1)
    a = np.deg2rad(radius_deg)
    ang = 2 * np.pi * np.arange(n_ring) / n_ring
    ring = np.cos(a) * u0 + np.sin(a) * (np.cos(ang)[:, None] * e1 + np.sin(ang)[:, None] * e2)
    return np.vstack([u0, ring])


# ------------------------------------------------------------------------------------------------ trayectorias
def _smooth(x: float) -> float:
    x = min(max(x, 0.0), 1.0)
    return x * x * (3 - 2 * x)


def _segment_direction(seg: Mapping[str, Any], s: float) -> tuple[float, float]:
    """(φ, e) en grados para la fracción s ∈ [0, 1) del segmento."""
    kind = seg["tipo"]
    if kind == "fijo":
        return float(seg["phi"]), float(seg["e"])
    if kind == "barrido_phi":
        return float(seg["amplitud"]) * np.sin(2 * np.pi * s), 0.0
    if kind == "barrido_e":
        return 0.0, float(seg["amplitud"]) * np.sin(2 * np.pi * s)
    if kind == "diagonales":
        a, b = float(seg["amplitud_phi"]), float(seg["amplitud_e"])
        if s < 0.5:
            q = np.sin(2 * np.pi * 2 * s)
            return a * q, b * q
        q = np.sin(2 * np.pi * 2 * (s - 0.5))
        return a * q, -b * q
    if kind == "circulo":
        ramp = float(seg["rampa"])
        rad = float(seg["radio"]) * _smooth(min(1.0, s / ramp, (1 - s) / ramp))
        ang = 2 * np.pi * s
        return rad * np.sin(ang), rad * np.cos(ang)
    raise ValueError(f"tipo de segmento desconocido: {kind!r}")


def trajectory(segments: Sequence[Mapping[str, Any]], fps: float) -> dict[str, NDArray]:
    """Direcciones pedidas en t = k/fps, k = 0 … round(duración·fps) − 1.

    Devuelve t [n], phi [n], e [n] (grados) y segmento [n] (índice del segmento de cada instante)."""
    dur = np.array([float(s["duracion_s"]) for s in segments])
    edges = np.concatenate([[0.0], np.cumsum(dur)])
    n = int(round(edges[-1] * fps))
    t = np.arange(n) / fps
    k = np.searchsorted(edges, t, side="right") - 1
    phi, e = np.empty(n), np.empty(n)
    for i, (ti, ki) in enumerate(zip(t, k)):
        phi[i], e[i] = _segment_direction(segments[ki], (ti - edges[ki]) / dur[ki])
    return {"t": t, "phi": phi, "e": e, "segmento": k}
