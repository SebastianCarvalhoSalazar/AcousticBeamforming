"""API pública ``acoustic_beamforming.matrix``: reproduce los resultados publicados y no se duplica en los scripts."""

import json
import re
from pathlib import Path

import numpy as np
import pytest

from acoustic_beamforming import matrix
from acoustic_beamforming.steering import direction

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "examples" / "matriz_8x8.json"
BANK = ROOT / "data" / "source_banks" / "pc68_sigma_bl_306_n64.npz"
needs_bank = pytest.mark.skipif(not BANK.exists(), reason="falta el banco de 64 unidades")

# Las mismas tolerancias de tests/test_matriz_direccion.py y tests/test_matriz_capitulos.py.
TOL_ANGULOS, TOL_Q, TOL_CONTRASTE_DB, TOL_P = 1e-9, 1e-6, 1e-6, 1e-6


def _cfg():
    return json.loads(CONFIG.read_text(encoding="utf-8"))


def test_public_api():
    for name in matrix.__all__:
        assert getattr(matrix, name).__doc__, name
    assert {"Matriz", "trayectoria", "medir", "escalar"} <= set(matrix.__all__)


def test_scripts_do_not_duplicate_the_library():
    """Los scripts del experimento importan la clase y las métricas; no las vuelven a definir."""
    for script in ("matriz_direccion.py", "matriz_capitulos.py"):
        src = (ROOT / "experiments" / script).read_text(encoding="utf-8")
        assert "acoustic_beamforming.matrix import" in src, script
        for name in ("class Matriz", "def medir", "def escalar", "def ancho_3db", "def nivel_direccion_db",
                     "def _contrast", "def _pct"):
            assert not re.search(rf"^{name}\b", src, re.M), (script, name)


@needs_bank
def test_trajectory_api_matches_published():
    ref = np.load(ROOT / "results" / "matriz_8x8" / "direcciones.npz")
    idx = [0, 131, 400, 590, 700, 905, 1079]
    calls = []
    new = matrix.trayectoria(_cfg(), CONFIG.parent, idx, progreso=lambda k, n: calls.append((k, n)))
    assert calls == [(k + 1, len(idx)) for k in range(len(idx))]
    for k in ("t", "phi", "e", "segmento", "pico_phi", "pico_e"):
        assert np.allclose(new[k], ref[k][idx], rtol=0, atol=TOL_ANGULOS), k
    assert np.allclose(new["q"], ref["q"][idx], rtol=TOL_Q, atol=0)
    assert np.allclose(new["contraste"], ref["contraste"][idx], rtol=0, atol=TOL_CONTRASTE_DB)
    assert np.allclose(new["p_brillante"], ref["p_brillante"][idx], rtol=TOL_P, atol=0)


@needs_bank
def test_medir_matches_published_robust_case():
    """``escalar`` + ``medir`` hacia (40°, 0°) a 1 kHz dan el caso ``robusto_1000`` de results/matriz_capitulos."""
    pub = json.loads((ROOT / "results" / "matriz_capitulos" / "resumen.json").read_text(encoding="utf-8"))
    ref = pub["casos"]["robusto_1000"]
    cfg = _cfg()
    mz = matrix.Matriz({**cfg, "f_Hz": 1000.0}, CONFIG.parent)
    u0 = direction(40.0, 0.0)
    q, pb0 = matrix.escalar(mz, u0, mz.design(u0)[0], float(cfg["presion_objetivo_Pa"]))
    got = matrix.medir(mz, u0, q, ref["xmax_mm"] / 1000)
    assert pb0 == pytest.approx(ref["p_brillante_sin_escalar_Pa"], rel=TOL_P)
    for k in ("p5", "p50", "p95"):
        assert got["contraste_dB"][k] == pytest.approx(ref["contraste_dB"][k], abs=TOL_CONTRASTE_DB)
    assert got["excursion_p95_mm"] == pytest.approx(ref["excursion_p95_mm"], rel=TOL_Q)
    assert got["pico"]["phi"] == ref["pico"]["phi"] and got["pico"]["e"] == ref["pico"]["e"]
    assert got["ancho_3dB_horizontal_deg"] == ref["ancho_3dB_horizontal_deg"]
    assert got["supera_xmax"] is ref["supera_xmax"] is False


def test_percentiles_and_sha256(tmp_path):
    assert matrix.percentiles(np.arange(101.0)) == {"p5": 5.0, "p50": 50.0, "p95": 95.0}
    p = tmp_path / "x.bin"
    p.write_bytes(b"abc")
    assert matrix.sha256(p) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
