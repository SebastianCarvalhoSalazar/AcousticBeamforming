import json

import numpy as np
import pytest

from acoustic_beamforming.sources import load_source_bank


def _write(path, version=1, shape=(3, 4, 2)):
    f = np.array([500.0, 1000.0])
    u = np.ones(shape, complex) * 1e-4
    np.savez(path, f=f, U=u, U_nominal=np.full(2, 1e-4 + 0j), radius=0.026, vg=2.83,
             metadata=json.dumps({"format_version": version}))


def test_load_and_gain_statistics(tmp_path):
    _write(tmp_path / "b.npz")
    b = load_source_bank(tmp_path / "b.npz")
    mu, var = b.gain_statistics()
    assert np.allclose(mu, 1) and np.allclose(var, 0)
    assert b.freq_index(1000.0) == 1
    with pytest.raises(KeyError):
        b.freq_index(1234.0)


def test_rejects_wrong_version_and_shape(tmp_path):
    _write(tmp_path / "v.npz", version=2)
    with pytest.raises(ValueError):
        load_source_bank(tmp_path / "v.npz")
    _write(tmp_path / "s.npz", shape=(3, 4, 5))
    with pytest.raises(ValueError):
        load_source_bank(tmp_path / "s.npz")


def test_committed_banks_are_valid():
    from pathlib import Path
    for p in sorted((Path(__file__).resolve().parents[1] / "data" / "source_banks").glob("*.npz")):
        b = load_source_bank(p)
        n = 64 if p.stem.endswith("_n64") else 16  # banco de la matriz 8 × 8
        assert b.u.shape[1] == n and np.all(np.isfinite(b.u))
        assert b.metadata["sigma_rel"]["bl"] > 0
