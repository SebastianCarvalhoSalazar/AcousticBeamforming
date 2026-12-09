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
   ganancia fuera de banda es baja y, sin ecualización, la excursión queda en Xmax.
6. Ecualización: no cambia el contraste; deja la mediana del nivel en el objetivo desde
   eq_low_hz (salvo la muesca del aliasing espacial); la entrada máxima informada respeta Xmax;
   la curva de ganancia es continua y vuelve a 0 dB bajo eq_low_hz.
7. Errores: banco que no es rejilla, check_bank con otras unidades, N > K, banda fuera del banco,
   eq_low_hz fuera de la banda.
"""

from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest

from acoustic_beamforming.design import geometry_from_config
from acoustic_beamforming.fir import (FIRSpec, design_fir, energy_window, eq_gain_db, fft_size, fir_from_response,
                                      fir_response, main)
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
    """Ejemplo publicado: ecualización desde 200 Hz (valor por defecto)."""
    return design_fir(fir_bank, geometry_from_config(GEOMETRY), 1.0, "robust", 0.0, 40, {"xmax_m": 2e-3}, True,
                      FIRSpec(), third_octave_bank)


@pytest.fixture(scope="module")
def unequalized(fir_bank, third_octave_bank):
    return design_fir(fir_bank, geometry_from_config(GEOMETRY), 1.0, "robust", 0.0, 40, {"xmax_m": 2e-3}, True,
                      FIRSpec(eq_low_hz=None), third_octave_bank)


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


def test_published_fir_matches_ideal_design(published, unequalized):
    s = unequalized.report["check_summary"]
    assert len(unequalized.report["check"]) == 16
    assert s["max_abs_dAC_dB"] < 0.5 and s["max_abs_dlevel_dB"] < 1.0 and s["max_abs_derr"] < 0.01
    # con ecualización, frente al ideal con la misma ganancia: la esquina de la rampa en 200 Hz
    # sube el error de reproducción (results/eq_rampa.json), dentro de la tolerancia de nivel
    s = published.report["check_summary"]
    assert s["max_abs_dAC_dB"] < 0.5 and s["max_abs_dlevel_dB"] < 1.0 and s["max_abs_derr"] < 0.1
    assert published.h.shape == (2048, 16)
    assert published.report["fir"]["latency_ms"] == pytest.approx(1000 * 1024 / 48000)
    assert published.report["fir"]["acoustic_delay_ms"] == pytest.approx(3000 / published.report["air"]["c"], rel=1e-9)


def test_unequalized_fir_respects_xmax_and_rejects_out_of_band(unequalized):
    r = unequalized.report
    assert r["eq"] is None
    assert r["max_excursion_p95_m"] <= 2e-3 * 1.02
    o = r["out_of_band"]
    assert o["gain_below_dB"] < -15 and o["gain_above_dB"] < -60
    assert o["excursion_p95_max_below_m"] < 0.2 * 2e-3
    assert not any("Xmax" in w and "FIR" in w for w in unequalized.warnings)


def test_equalization_keeps_contrast_and_flattens_level(published, unequalized):
    a = {b["f_Hz"]: b for b in published.report["bins"] if "actual" in b}
    b = {x["f_Hz"]: x for x in unequalized.report["bins"] if "actual" in x}
    e1, e2 = published.spec.edges[1:3]
    d_ac = [a[f]["actual"]["AC_dB"]["p50"] - b[f]["actual"]["AC_dB"]["p50"] for f in a if e1 <= f <= e2]
    assert max(abs(x) for x in d_ac) < 0.05  # ganancia común a todos los altavoces
    # mediana del nivel en el objetivo (1 Pa por Pa) de 200 Hz hasta el aliasing espacial (1928 Hz)
    lv = [a[f]["actual"]["bright_rms_pa"]["p50"] for f in a if 200 <= f <= 1928]
    assert max(abs(20 * np.log10(x)) for x in lv) < 0.5
    third = {x["fc_Hz"]: x["bright_rms_pa"]["p50"] for x in published.report["third_octaves"]}
    assert third[200] > 0.9 and third[125] < 0.3  # bajo eq_low_hz no se refuerza
    e = published.report["eq"]
    assert e["low_hz"] == 200 and e["min_gain_dB"] == 0.0 and 8 < e["max_boost_dB"] < 12


def test_equalization_reports_max_input_within_xmax(published):
    r = published.report
    mi = r["max_input"]
    assert r["max_excursion_p95_m"] * mi["pa"] == pytest.approx(2e-3)
    assert 0.3 < mi["pa"] < 1.0 and mi["dB_SPL"] == pytest.approx(20 * np.log10(mi["pa"] / 20e-6))
    assert any("entrada máxima" in w for w in published.warnings)
    trade = r["eq"]["tradeoff"]
    assert [t["eq_low_hz"] for t in trade] == [125, 160, 200, 250, 315]
    levels = [t["max_flat_level_pa"] for t in trade]
    assert all(x <= y + 1e-12 for x, y in pairwise(levels))  # empezar más arriba deja más nivel
    assert next(t for t in trade if t["eq_low_hz"] == 200)["max_flat_level_pa"] == pytest.approx(mi["pa"])


def test_tradeoff_lists_only_valid_starts(fir_bank):
    """La tabla de compromiso solo ofrece inicios que FIRSpec acepta (dentro de band_hz)."""
    d = design_fir(fir_bank, geometry_from_config(GEOMETRY), 1.0, "robust", 0.0, 40, {"xmax_m": 2e-3}, True,
                   FIRSpec(band_hz=(160.0, 4000.0)))
    assert [t["eq_low_hz"] for t in d.report["eq"]["tradeoff"]] == [160, 200, 250, 315]


def test_eq_gain_curve():
    f = np.geomspace(80, 6000, 400)
    level = 0.2 + 0.8 * (f / 6000) ** 0.3
    g = eq_gain_db(f, level, 1.0, 200.0, 4490.0, 0.5)
    flat = (f >= 200) & (f <= 4490)
    assert np.allclose(g[flat], -20 * np.log10(level[flat]))
    assert np.all(g[f <= 200 / 2 ** 0.5] == 0) and np.all(np.diff(g[f < 200]) >= 0)
    assert np.all(g[f > 4490] == pytest.approx(np.interp(np.log(4490), np.log(f), -20 * np.log10(level))))
    assert np.abs(np.diff(g)).max() < 0.5  # sin saltos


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
    with pytest.raises(ValueError, match="eq_low_hz"):
        FIRSpec(eq_low_hz=100.0)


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
