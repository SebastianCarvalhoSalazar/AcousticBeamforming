"""Trazabilidad con legacy/AcousticBeamforming.m (Octave 8.4, tests/golden/generar_golden.m)."""

from pathlib import Path

import numpy as np

from acoustic_beamforming.geometry import beam_geometry
from acoustic_beamforming.propagation import legacy_green
from acoustic_beamforming.solvers import pressure_matching_pinv

G = Path(__file__).parent / "golden"


def _load():
    h = np.loadtxt(G / "legacy_abf_1khz_H.csv", delimiter=",", comments="#")
    H = h[:, 0::2] + 1j * h[:, 1::2]
    qp = np.genfromtxt(G / "legacy_abf_1khz_QP.csv", delimiter=",", comments="#", dtype=None, encoding=None)
    get = lambda kind: np.array([complex(r[2], r[3]) for r in qp if r[0] == kind])  # noqa: E731
    return H, get("Q"), get("P"), get("T")


def test_geometry_and_transfer_matrix():
    H_oct, _, _, target = _load()
    g = beam_geometry()
    H = legacy_green(g.sources, g.receivers, 2 * np.pi * 1000 / 343)
    assert np.max(np.abs(H - H_oct)) / np.max(np.abs(H_oct)) < 1e-13
    assert np.array_equal(g.target, target)


def test_pinv_solution_is_not_numerically_reproducible():
    """Hallazgo: con cond(H) = 6,4·10¹⁴ la solución pinv del original no es reproducible entre
    implementaciones. ‖Q‖ vale 1,4·10¹³ en Octave y 9,4·10¹³ en NumPy, y las presiones H·Q
    difieren hasta en 0,02 Pa por receptor (cancelación de términos de ~10¹¹). Lo que sí se
    reproduce es el error de reproducción global (diferencia < 5 %)."""
    H_oct, Q_oct, P_oct, target = _load()
    Q = pressure_matching_pinv(H_oct, target)
    P = H_oct @ Q
    assert np.linalg.cond(H_oct) > 1e14
    assert np.linalg.norm(Q_oct) > 1e12 and np.linalg.norm(Q) > 1e12
    e_oct = np.linalg.norm(P_oct - target) ** 2 / np.linalg.norm(target) ** 2
    e_np = np.linalg.norm(P - target) ** 2 / np.linalg.norm(target) ** 2
    assert np.isclose(e_np, e_oct, rtol=0.05)
