"""Lectura del banco de fuentes generado por AcousticSourceModeling (formato .npz, versión 1).

Contrato (ver docs/integracion.md): ``f`` [n_f] Hz; ``U`` [n_arrays, n_sources, n_f] m³/s RMS
para la tensión ``vg``; ``U_nominal`` [n_f]; ``radius`` m; ``metadata`` JSON. Este repositorio no
importa código de AcousticSourceModeling: solo lee el archivo.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

SUPPORTED_VERSION = 1


@dataclass(frozen=True)
class SourceBank:
    f: NDArray[np.float64]
    u: NDArray[np.complex128]
    u_nominal: NDArray[np.complex128]
    radius: float
    vg: float
    metadata: dict

    @property
    def gains(self) -> NDArray[np.complex128]:
        """g = U/U_nominal: [n_arrays, n_sources, n_f]."""
        return self.u / self.u_nominal

    def gain_statistics(self, arrays: slice | NDArray = slice(None)) -> tuple[NDArray, NDArray]:
        """Media compleja μ(f) y varianza s²(f) = E|g − μ|² estimadas sobre los arreglos dados."""
        g = self.gains[arrays].reshape(-1, self.f.size)
        mu = g.mean(axis=0)
        return mu, np.mean(np.abs(g - mu) ** 2, axis=0)

    def freq_index(self, f: float) -> int:
        i = int(np.argmin(np.abs(self.f - f)))
        if not np.isclose(self.f[i], f):
            raise KeyError(f"{f} Hz no está en el banco")
        return i


def load_source_bank(path: str | Path) -> SourceBank:
    d = np.load(path, allow_pickle=False)
    meta = json.loads(str(d["metadata"]))
    if meta.get("format_version") != SUPPORTED_VERSION:
        raise ValueError(f"{path}: versión de formato {meta.get('format_version')} no soportada")
    u = d["U"]
    if u.ndim != 3 or u.shape[2] != d["f"].size or d["U_nominal"].shape != d["f"].shape:
        raise ValueError(f"{path}: dimensiones incoherentes")
    return SourceBank(d["f"], u, d["U_nominal"], float(d["radius"]), float(d["vg"]), meta)
