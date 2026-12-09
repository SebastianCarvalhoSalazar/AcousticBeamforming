"""Filtros FIR (acoustic_beamforming.fir).

Lo que se verifica:
1. La rejilla del banco: se detecta K y se rechazan frecuencias que no son bins de una FFT.
2. La ventana espectral W(f): 1 en la banda, 0 fuera, continua y monótona en las transiciones.
3. Muestreo en frecuencia: con N = K y ventana rectangular, el FIR reproduce exactamente la
   respuesta deseada en los bins, con la latencia N/2.
4. La respuesta en frecuencia que usan las métricas coincide con el régimen permanente de la
   convolución en el tiempo.
5. En el ejemplo publicado (PC68-4, Xmax impuesto): el FIR se aparta del diseño ideal menos de
   0,5 dB en contraste y 1 dB en nivel en los tercios de octava (que no caen en la rejilla), la
   excursión queda en Xmax y la ganancia fuera de banda es baja.
6. Errores: banco que no es rejilla, check_bank con otras unidades, N > K, banda fuera del banco.
"""

from pathlib import Path

import numpy as np
import pytest

from acoustic_beamforming.design import geometry_from_config
from acoustic_beamforming.fir import (FIRSpec, design_fir, energy_window, fft_size, fir_from_response, fir_response,
                                      main)
from acoustic_beamforming.sources import SourceBank, load_source_bank

ROOT = Path(__file__).resolve().parents[1]
BANKS = ROOT / "data" / "source_banks"
GEOMETRY = {"sources": {"linear": {"n": 16, "spacing": 0.089}},
            "receivers": {"semicircle": {"n": 37, "radius": 3.0}},
            "bright": {"angle_deg": 115, "half_width": 1}}


@pytest.fixture(scope="module")
def fir_bank():
    return load_source_bank(BANKS / "pc68_sigma_bl_306_fft4096.npz")


@pytest.fixture(scope="module")
def third_octave_bank():
    return load_source_bank(BANKS / "pc68_sigma_bl_306.npz")


@pytest.fixture(scope="module")
def published(fir_bank, third_octave_bank):
    return design_fir(fir_bank, geometry_from_config(GEOMETRY), 1.0, "robust", 0.0, 40, {"xmax_m": 2e-3}, True,
                      FIRSpec(), third_octave_bank)


def test_fft_grid_detection(fir_bank):
    assert fft_size(fir_bank.f, 48000) == 4096
    with pytest.raises(ValueError, match="rejilla"):
        fft_size(np.array([125.0, 160.0, 200.0]), 48000)


def test_band_taper():
    spec = FIRSpec()
    e0, e1, e2, e3 = spec.edges
    assert np.isclose(e1, 125 * 2 ** (-1 / 6)) and np.isclose(e3, 4000 * 2 ** 0.5)
    f = np.geomspace(20, 20000, 5000)
    w = spec.taper(f)
    assert np.all(w[(f >= e1) & (f <= e2)] == 1) and np.all(w[(f <= e0) | (f >= e3)] == 0)
    assert np.all(np.diff(w[f < e1]) >= 0) and np.all(np.diff(w[f > e2]) <= 0)
    assert np.abs(np.diff(w)).max() < 0.02  # sin saltos


def test_frequency_sampling_is_exact_at_the_bins():
    rng = np.random.default_rng(0)
    K, fs = 256, 48000.0
    D = rng.normal(size=(K // 2 + 1, 3)) + 1j * rng.normal(size=(K // 2 + 1, 3))
    D[0] = D[0].real
    D[-1] = D[-1].real
    h = fir_from_response(D, K, FIRSpec(taps=K, window="rect"))
    f = np.arange(K // 2 + 1) * fs / K
    got = fir_response(h, f, fs) * np.exp(2j * np.pi * f * (K // 2) / fs)[:, None]
    assert np.allclose(got, D, atol=1e-12)


def test_frequency_response_matches_time_domain_convolution(published):
    """El desempeño se calcula con fir_response; aquí se comprueba contra la convolución en el tiempo."""
    h, fs = published.h, published.spec.fs
    f = 1000.0
    n = np.arange(int(0.3 * fs))
    s = np.cos(2 * np.pi * f * n / fs)
    y = np.array([np.convolve(s, h[:, j])[:n.size] for j in range(3)])
    tail = n >= h.shape[0]
    z = fir_response(h[:, :3], np.array([f]), fs)[0]
    expected = (z[:, None] * np.exp(2j * np.pi * f * n[tail] / fs)).real
    assert np.allclose(y[:, tail], expected, atol=1e-9)


def test_published_fir_matches_ideal_design(published):
    s = published.report["check_summary"]
    assert len(published.report["check"]) == 16
    assert s["max_abs_dAC_dB"] < 0.5 and s["max_abs_dlevel_dB"] < 1.0 and s["max_abs_derr"] < 0.01
    assert published.h.shape == (2048, 16)
    assert published.report["fir"]["latency_ms"] == pytest.approx(1000 * 1024 / 48000)
    assert published.report["fir"]["acoustic_delay_ms"] == pytest.approx(3000 / published.report["air"]["c"], rel=1e-9)


def test_published_fir_respects_xmax_and_rejects_out_of_band(published):
    r = published.report
    assert r["max_excursion_p95_m"] <= 2e-3 * 1.02
    o = r["out_of_band"]
    assert o["gain_below_dB"] < -15 and o["gain_above_dB"] < -60
    assert o["excursion_p95_max_below_m"] < 0.2 * 2e-3
    assert not any("Xmax" in w and "FIR" in w for w in published.warnings)


def test_errors(fir_bank, third_octave_bank):
    geo = geometry_from_config(GEOMETRY)
    with pytest.raises(ValueError, match="rejilla"):
        design_fir(third_octave_bank, geo, 1.0)
    with pytest.raises(ValueError, match="taps"):
        design_fir(fir_bank, geo, 1.0, spec=FIRSpec(taps=8192))
    with pytest.raises(ValueError, match="no cubre"):
        design_fir(fir_bank, geo, 1.0, spec=FIRSpec(band_hz=(125.0, 8000.0)))
    other = load_source_bank(BANKS / "pc68_sigma_bl_020.npz")
    with pytest.raises(ValueError, match="mismas unidades"):
        design_fir(fir_bank, geo, 1.0, check_bank=other)
    with pytest.raises(ValueError):
        FIRSpec(window="kaiser")
    with pytest.raises(ValueError):
        FIRSpec(taps=1001)


def test_cli_writes_coefficients_report_and_figure(tmp_path):
    pytest.importorskip("matplotlib")
    d = main([str(ROOT / "examples" / "fir_pc68.json"), "-o", str(tmp_path)])
    assert {p.name for p in tmp_path.iterdir()} == {"fir.csv", "fir.json", "fir.png"}
    rows = (tmp_path / "fir.csv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 1 + 2048 and rows[0].startswith("n,t_ms,h0_V_por_Pa")
    assert np.isclose(float(rows[1025].split(",")[2]), d.h[1024, 0], rtol=1e-8)


def test_energy_window_contains_requested_energy():
    """La ventana de la figura de coeficientes contiene ≥ 99,9 % de la energía, centrada en la latencia."""
    fs, n = 48000.0, 2048
    rng = np.random.default_rng(0)
    t = np.arange(n) - n // 2
    h = np.exp(-np.abs(t) / 40.0)[:, None] * rng.standard_normal((n, 3))
    t0, t1, frac = energy_window(h, fs)
    tc = 1000 * (n // 2) / fs
    assert frac >= 0.999
    assert t0 < tc < t1 and abs((tc - t0) - (t1 - tc)) < 1e-9
    tm = 1000 * np.arange(n) / fs
    m = (tm >= t0) & (tm <= t1)
    assert np.sum(h[m] ** 2) / np.sum(h ** 2) == pytest.approx(frac)
