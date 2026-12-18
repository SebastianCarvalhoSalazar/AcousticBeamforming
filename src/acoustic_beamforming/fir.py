"""Filtros FIR implementables a partir del diseño por frecuencia (muestreo en frecuencia).

La herramienta de diseño (``design.py``) da, para cada frecuencia, la tensión compleja V_i(f) que
hay que aplicar a cada altavoz. Un procesador de audio necesita, en cambio, un filtro en el
tiempo por altavoz. Este módulo lo obtiene así:

1. **Rejilla.** El banco de fuentes debe estar en los bins de una FFT de K puntos a ``fs``
   (f_k = k·fs/K). AcousticSourceModeling genera ``pc68_sigma_bl_306_fft4096.npz``: 48 kHz,
   K = 4096, de 20 Hz a 5657 Hz, con las mismas unidades que ``pc68_sigma_bl_306.npz``.
2. **Diseño por bin.** ``design_array`` (mismo método, límites y separación de conjuntos) en cada
   bin de la banda de control y de sus transiciones.
3. **Respuesta deseada.** D_i(f) = V_i(f)·W(f)·e^{−jωτa}. W es 1 en la banda de control (tercios de
   octava ``band_hz``, bordes fc·2^{±1/6}), baja a 0 con un coseno alzado en log f a lo largo de
   ``transition_oct`` octavas a cada lado y es 0 fuera. τa es el retardo acústico medio del
   centro del arreglo a la zona brillante: el objetivo es que la zona brillante reciba la señal
   de entrada retrasada lo que tarda el sonido en llegar.
4. **Ecualización** (``eq_low_hz``; ``None`` la desactiva). El diseño por frecuencia no da un
   nivel plano en la zona brillante: el método robusto cambia nivel por contraste y Xmax recorta
   los graves. Se multiplica D_i(f) por una ganancia E(f) común a todos los altavoces, así que el
   contraste no cambia. E = target_pa / L(f), con L el nivel mediano en la zona brillante de los
   arreglos de *diseño* (los de evaluación no se usan), suavizado por ``eq_smoothing_oct``
   octavas (promedio de potencia). Se aplica de ``eq_low_hz`` al borde alto de la banda; por
   encima se mantiene el último valor y por debajo vuelve a 0 dB con un coseno alzado en log f
   de ``transition_oct`` octavas, para no reforzar los graves donde manda Xmax. Con E, 1 Pa de
   entrada da target_pa en la zona brillante (mediana); el reporte da la entrada máxima que
   respeta Xmax y el compromiso para otros ``eq_low_hz``.
5. **Filtro.** h = ventana · (IFFT de D, centrada y recortada a N coeficientes). El recorte añade
   una latencia τm = (N/2)/fs: la zona brillante recibe la señal retrasada τa + τm.

Entrada del filtro: la presión deseada en la zona brillante, s(t) [Pa]. Salida: la tensión del
altavoz i, v_i = h_i * s [V]. Con ``target_pa`` = 1, h está en V/Pa.

**Verificación** (en el reporte):

* desempeño del FIR en todos los bins del banco con arreglos de evaluación, y por tercio de
  octava suponiendo espectro plano dentro de cada banda;
* ``check``: frente al diseño por frecuencia ideal (con la misma ecualización, interpolada en
  log f), en las frecuencias de otro banco con las mismas unidades (los tercios de octava, que no
  caen en la rejilla): mide el error que agregan la interpolación entre bins, el recorte y la
  ventana;
* fuera de banda: ganancia del FIR respecto al máximo en banda y excursión de los altavoces;
* ecualización: planitud de la mediana con los arreglos de evaluación, entrada máxima por Xmax.

Uso: ``abf-fir config.json [-o directorio]``. La configuración es la de ``abf-design`` más
``check_bank`` (opcional) y ``fir``: ``{"fs": 48000, "taps": 2048, "window": "tukey", "alpha":
0.5, "band_hz": [125, 4000], "transition_oct": 0.3333, "eq_low_hz": 200, "eq_smoothing_oct":
0.3333}`` (``"eq_low_hz": null``: sin ecualización).
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np
from numpy.typing import NDArray
from scipy.signal import windows

from .design import _evaluate, design_array, geometry_from_config
from .geometry import Geometry
from .propagation import baffled_piston
from .sources import SourceBank, load_source_bank

THIRD_OCTAVES = (25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600,
                 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000, 12500, 16000, 20000)
WINDOWS = ("rect", "hann", "tukey")
_PER_BIN_WARNING = re.compile(r"^\d+(\.\d+)? Hz: ")
EQ_CANDIDATES_HZ = (125.0, 160.0, 200.0, 250.0, 315.0)


@dataclass(frozen=True)
class FIRSpec:
    fs: float = 48000.0
    taps: int = 2048
    window: str = "tukey"
    alpha: float = 0.5
    band_hz: tuple[float, float] = (125.0, 4000.0)
    transition_oct: float = 1 / 3
    eq_low_hz: float | None = 200.0
    eq_smoothing_oct: float = 1 / 3
    eq_transition_oct: float = 0.5

    def __post_init__(self):
        if self.window not in WINDOWS:
            raise ValueError(f"ventana desconocida: {self.window}; opciones: {', '.join(WINDOWS)}")
        if self.taps < 2 or self.taps % 2:
            raise ValueError("taps debe ser par y ≥ 2")
        if not 0 < self.band_hz[0] < self.band_hz[1] or self.transition_oct <= 0:
            raise ValueError("band_hz debe ser creciente y positiva, y transition_oct > 0")
        if self.eq_low_hz is not None and not self.band_hz[0] <= self.eq_low_hz < self.band_hz[1]:
            raise ValueError("eq_low_hz debe estar dentro de band_hz (o ser None: sin ecualización)")
        if self.eq_smoothing_oct < 0 or self.eq_transition_oct <= 0:
            raise ValueError("eq_smoothing_oct debe ser ≥ 0 y eq_transition_oct > 0")

    @property
    def edges(self) -> tuple[float, float, float, float]:
        """(inicio de la transición baja, borde de banda bajo, borde alto, fin de la transición alta)."""
        lo, hi = self.band_hz[0] * 2 ** (-1 / 6), self.band_hz[1] * 2 ** (1 / 6)
        t = 2 ** self.transition_oct
        return lo / t, lo, hi, hi * t

    @property
    def latency_s(self) -> float:
        return (self.taps // 2) / self.fs

    def taper(self, f: NDArray) -> NDArray[np.float64]:
        e0, e1, e2, e3 = self.edges
        f = np.asarray(f, float)
        w = np.zeros_like(f)
        w[(f >= e1) & (f <= e2)] = 1.0
        m = (f > e0) & (f < e1)
        w[m] = 0.5 - 0.5 * np.cos(np.pi * np.log(f[m] / e0) / np.log(e1 / e0))
        m = (f > e2) & (f < e3)
        w[m] = 0.5 + 0.5 * np.cos(np.pi * np.log(f[m] / e2) / np.log(e3 / e2))
        return w

    def window_values(self) -> NDArray[np.float64]:
        n = self.taps
        if self.window == "rect":
            return np.ones(n)
        if self.window == "hann":
            return windows.hann(n, sym=False)
        return windows.tukey(n, self.alpha, sym=False)


def fft_size(f: NDArray, fs: float) -> int:
    """K tal que f = k·fs/K para enteros k consecutivos; error si f no es una rejilla de FFT."""
    f = np.asarray(f, float)
    if f.size < 2:
        raise ValueError("el banco necesita al menos dos frecuencias")
    df = float(np.median(np.diff(f)))
    n = int(round(fs / df))
    k = f * n / fs
    if not np.allclose(k, np.round(k), atol=1e-6) or np.any(np.diff(np.round(k)) != 1):
        raise ValueError("las frecuencias del banco no son bins consecutivos de una FFT a fs: "
                         "genere el banco en la rejilla k·fs/K (ver docs/integracion.md)")
    return n


def acoustic_delay(geo: Geometry, c: float) -> float:
    """Retardo medio del centro del arreglo a los receptores de la zona brillante [s]."""
    center = geo.sources.mean(axis=0)
    return float(np.linalg.norm(geo.receivers[geo.bright] - center, axis=1).mean() / c)


def fir_from_response(D: NDArray, n_fft: int, spec: FIRSpec) -> NDArray[np.float64]:
    """D [K/2+1, n_s] (respuesta deseada en los bins 0..K/2) → h [taps, n_s], centrada en taps/2."""
    if spec.taps > n_fft:
        raise ValueError(f"taps = {spec.taps} > K = {n_fft}: la rejilla del banco es demasiado gruesa")
    h = np.roll(np.fft.irfft(D, n_fft, axis=0), n_fft // 2, axis=0)
    seg = h[n_fft // 2 - spec.taps // 2:n_fft // 2 + spec.taps // 2]
    return seg * spec.window_values()[:, None]


def fir_response(h: NDArray, f: NDArray, fs: float) -> NDArray[np.complex128]:
    """Respuesta en frecuencia Σ h[n] e^{−jωn/fs}: [n_f, n_s]."""
    n = np.arange(h.shape[0])
    return np.exp(-2j * np.pi * np.outer(f, n) / fs) @ h


def energy_window(h: NDArray, fs: float, frac: float = 0.999) -> tuple[float, float, float]:
    """Ventana simétrica alrededor del centro (latencia N/2), en ms enteros, con al menos ``frac``
    de la energía de todos los coeficientes: (t0_ms, t1_ms, fracción contenida)."""
    t = 1000 * np.arange(h.shape[0]) / fs
    tc = 1000 * (h.shape[0] // 2) / fs
    e = np.sum(np.abs(h) ** 2, axis=1)
    total = e.sum()
    for half in range(1, int(np.ceil(t[-1] - tc)) + 2):
        m = np.abs(t - tc) <= half
        if e[m].sum() >= frac * total:
            break
    return max(tc - half, 0.0), min(tc + half, t[-1]), float(e[m].sum() / total)


def smooth_level(f: NDArray, level: NDArray, octaves: float) -> NDArray[np.float64]:
    """Promedio de potencia de ``level`` en ±octaves/2 alrededor de cada frecuencia."""
    f, level = np.asarray(f, float), np.asarray(level, float)
    if octaves <= 0:
        return level.copy()
    half = 2 ** (octaves / 2)
    return np.array([np.sqrt(np.mean(level[(f >= x / half) & (f <= x * half)] ** 2)) for x in f])


def eq_gain_db(f: NDArray, level_smooth: NDArray, target: float, low_hz: float, high_hz: float,
               transition_oct: float) -> NDArray[np.float64]:
    """Ganancia de ecualización [dB] en ``f``: plana a ``target`` entre low_hz y high_hz, se mantiene
    por encima de high_hz y vuelve a 0 dB por debajo de low_hz (coseno alzado en log f)."""
    f = np.asarray(f, float)
    g = 20 * np.log10(target / np.asarray(level_smooth, float))
    if not f[0] <= low_hz < high_hz <= f[-1] * 2 ** (1 / 12):
        raise ValueError("eq_low_hz y el borde alto de la banda deben estar dentro de las frecuencias diseñadas")
    lf = np.log(f)
    g_low = float(np.interp(np.log(low_hz), lf, g))  # ganancia plena desde low_hz exacto
    g_high = float(np.interp(np.log(high_hz), lf, g))
    out = np.where(f > high_hz, g_high, g)
    f0 = low_hz / 2 ** transition_oct
    below = f < low_hz
    ramp = np.zeros(f.size)
    r = below & (f > f0)
    ramp[r] = 0.5 - 0.5 * np.cos(np.pi * np.log(f[r] / f0) / np.log(low_hz / f0))
    out[below] = g_low * ramp[below]
    return out


def _bright_level(voltage: NDArray, bank: SourceBank, geo: Geometry, arrays: slice, c: float,
                  rho: float) -> NDArray[np.float64]:
    """Nivel RMS mediano en la zona brillante, por frecuencia, con los arreglos ``arrays``."""
    out = []
    for i, f in enumerate(bank.f):
        q = voltage[i] * bank.u_nominal[i] / bank.vg
        H = baffled_piston(geo.sources, geo.receivers, f, bank.radius, c=c, rho=rho)
        P = (bank.gains[arrays, :, i] * q) @ H.T
        out.append(np.median(np.sqrt(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1))))
    return np.array(out)


def eq_tradeoff(f: NDArray, level_smooth: NDArray, x95_unequalized: NDArray, target: float, high_hz: float,
                transition_oct: float, xmax_m: float, lows=EQ_CANDIDATES_HZ) -> list[dict]:
    """Para cada inicio de ecualización: refuerzo máximo y nivel plano máximo sin superar Xmax (p95)."""
    rows = []
    for lo in lows:
        if not f[0] <= lo < high_hz:
            continue
        g = eq_gain_db(f, level_smooth, target, lo, high_hz, transition_oct)
        x = x95_unequalized * 10 ** (g / 20)
        k = int(np.argmax(x))
        p_max = target * xmax_m / x[k]
        rows.append({"eq_low_hz": lo, "max_boost_dB": float(g.max()), "max_flat_level_pa": float(p_max),
                     "max_flat_level_dB_SPL": float(20 * np.log10(p_max / 20e-6)), "limiting_f_Hz": float(f[k])})
    return rows


def _pct(x) -> dict:
    return {f"p{p}": float(np.percentile(x, p)) for p in (5, 50, 95)}


def _subbank(bank: SourceBank, sel: NDArray[np.bool_]) -> SourceBank:
    return SourceBank(bank.f[sel], bank.u[..., sel], bank.u_nominal[sel], bank.radius, bank.vg, bank.metadata)


def _same_units(a: SourceBank, b: SourceBank) -> None:
    keys = ("seed", "sigma_rel", "nominal", "coil")
    if a.u.shape[:2] != b.u.shape[:2] or any(a.metadata.get(k) != b.metadata.get(k) for k in keys) \
            or not np.isclose(a.radius, b.radius) or not np.isclose(a.vg, b.vg):
        raise ValueError("check_bank no tiene las mismas unidades que el banco del diseño "
                         "(semilla, σ, parámetros nominales, bobina o dimensiones distintos)")


@dataclass
class FIRDesign:
    h: NDArray[np.float64]  # [taps, n_s] V/Pa
    spec: FIRSpec
    f: NDArray[np.float64]  # bins del banco
    v_fir: NDArray[np.complex128]  # [n_f, n_s] respuesta del FIR sin los retardos τa + τm
    v_ideal: NDArray[np.complex128]  # [n_f, n_s] V·W en los bins (0 fuera de la banda y transiciones)
    report: dict = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    def save(self, out: str | Path) -> None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        with open(out / "fir.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["n", "t_ms"] + [f"h{j}_V_por_Pa" for j in range(self.h.shape[1])])
            for n, row in enumerate(self.h):
                w.writerow([n, f"{1000 * n / self.spec.fs:.6f}"] + [f"{x:.9g}" for x in row])
        (out / "fir.json").write_text(json.dumps(self.report, indent=1, ensure_ascii=False), encoding="utf-8")


def design_fir(bank: SourceBank, geo: Geometry, target_pa: float, method: str = "robust", beta: float = 0.0,
               n_estimation: int = 40, limits: Mapping[str, float | None] | None = None,
               enforce_limits: bool = False, spec: FIRSpec = FIRSpec(),
               check_bank: SourceBank | None = None) -> FIRDesign:
    n_fft = fft_size(bank.f, spec.fs)
    e0, e1, e2, e3 = spec.edges
    df = spec.fs / n_fft
    if bank.f[0] > e0 + df or bank.f[-1] < e3 - df:
        raise ValueError(f"el banco ({bank.f[0]:.1f}–{bank.f[-1]:.1f} Hz) no cubre la banda con sus transiciones "
                         f"({e0:.1f}–{e3:.1f} Hz)")
    if spec.fs / 2 < e3:
        raise ValueError("la banda supera fs/2")
    air = bank.metadata.get("air", {})
    c, rho = float(air.get("c", 343.0)), float(air.get("rho", 1.21))
    tau_a = acoustic_delay(geo, c)
    w_f = spec.taper(bank.f)
    sel = w_f > 0
    ideal = design_array(_subbank(bank, sel), geo, target_pa, method, beta, n_estimation, (), limits, enforce_limits)
    eq_db = np.zeros(bank.f.size)
    level_s = None
    if spec.eq_low_hz is not None:
        level_est = _bright_level(ideal.voltage, _subbank(bank, sel), geo, slice(0, n_estimation), c, rho)
        level_s = smooth_level(bank.f[sel], level_est, spec.eq_smoothing_oct)
        eq_db[sel] = eq_gain_db(bank.f[sel], level_s, target_pa, spec.eq_low_hz, e2, spec.eq_transition_oct)
    eq_lin = 10 ** (eq_db / 20)
    v_ideal = np.zeros((bank.f.size, geo.sources.shape[0]), complex)
    v_ideal[sel] = ideal.voltage * (w_f[sel] * eq_lin[sel])[:, None]
    D = np.zeros((n_fft // 2 + 1, v_ideal.shape[1]), complex)
    k = np.round(bank.f / df).astype(int)
    D[k] = v_ideal * np.exp(-2j * np.pi * bank.f * tau_a)[:, None]
    h = fir_from_response(D, n_fft, spec)
    delay = tau_a + spec.latency_s

    def response(f):
        return fir_response(h, f, spec.fs) * np.exp(2j * np.pi * np.asarray(f) * delay)[:, None]

    v_fir = response(bank.f)
    gains = bank.gains[n_estimation:]
    sd = np.pi * bank.radius ** 2
    rows, p_b, p_d = [], [], []
    for i, f in enumerate(bank.f):
        q = v_fir[i] * bank.u_nominal[i] / bank.vg
        H = baffled_piston(geo.sources, geo.receivers, f, bank.radius, c=c, rho=rho)
        g = gains[:, :, i].astype(complex)
        x = np.sqrt(2) * np.abs(g * q) / (2 * np.pi * f * sd)
        row = {"f_Hz": float(f), "weight": float(w_f[i]), "voltage_max_V_per_Pa": float(np.abs(v_fir[i]).max()),
               "excursion_p95_max_unit_m": float(np.percentile(x.max(axis=1), 95))}
        P = (g * q) @ H.T
        p_b.append(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1))
        p_d.append(np.mean(np.abs(P[:, geo.dark]) ** 2, axis=1))
        if w_f[i] > 0:
            row["actual"] = _evaluate(q, H, geo, target_pa * w_f[i] * geo.target, g)["actual"]
        rows.append(row)
    p_b, p_d = np.array(p_b), np.array(p_d)  # [n_f, n_eval]
    bands = []
    for fc in THIRD_OCTAVES:
        if not spec.band_hz[0] <= fc <= spec.band_hz[1]:
            continue
        m = (bank.f >= fc * 2 ** (-1 / 6)) & (bank.f < fc * 2 ** (1 / 6))
        if not m.any():
            continue
        pb, pd = p_b[m].mean(axis=0), p_d[m].mean(axis=0)
        bands.append({"fc_Hz": fc, "n_bins": int(m.sum()), "AC_dB": _pct(10 * np.log10(pb / pd)),
                      "bright_rms_pa": _pct(np.sqrt(pb))})
    in_band = (bank.f >= e1) & (bank.f <= e2)
    v_ref = np.abs(v_fir[in_band]).max()
    ff = np.linspace(spec.fs / (8 * spec.taps), spec.fs / 2, 8 * spec.taps)
    mag = np.abs(fir_response(h, ff, spec.fs)).max(axis=1)
    below, above = ff < e0, ff > e3
    exc_out = [r["excursion_p95_max_unit_m"] for r in rows if r["f_Hz"] < e0]
    out_band = {"gain_below_dB": float(20 * np.log10(mag[below].max() / v_ref)) if below.any() else None,
                "gain_above_dB": float(20 * np.log10(mag[above].max() / v_ref)) if above.any() else None,
                "below_Hz": e0, "above_Hz": e3,
                "excursion_p95_max_below_m": float(max(exc_out)) if exc_out else None,
                "excursion_bank_min_Hz": float(bank.f[0])}
    warn = [w for w in ideal.warnings if not _PER_BIN_WARNING.match(w)]
    limited = [e["f_Hz"] for e in ideal.performance if e.get("bounded", {}).get("active")]
    if limited:
        warn.append(f"límites activos en {len(limited)} bins ({min(limited):.0f}–{max(limited):.0f} Hz)")
    lim = dict(limits or {})
    vmax = max(r["voltage_max_V_per_Pa"] for r in rows) * target_pa
    xmax95 = max(r["excursion_p95_max_unit_m"] for r in rows)
    max_input = None
    if lim.get("xmax_m") is not None:
        k = int(np.argmax([r["excursion_p95_max_unit_m"] for r in rows]))
        max_input = {"pa": target_pa * lim["xmax_m"] / xmax95, "limiting_f_Hz": rows[k]["f_Hz"]}
        max_input["dB_SPL"] = float(20 * np.log10(max_input["pa"] / 20e-6))
    if lim.get("voltage_rms") is not None and vmax > lim["voltage_rms"]:
        warn.append(f"el FIR pide hasta {vmax:.2f} V > límite {lim['voltage_rms']} V (por tono de {target_pa:g} Pa)")
    if lim.get("xmax_m") is not None and xmax95 > lim["xmax_m"] * 1.02:
        warn.append(f"con {target_pa:g} Pa de entrada la excursión del FIR (p95) llega a {1000 * xmax95:.2f} mm > "
                    f"Xmax {1000 * lim['xmax_m']:.2f} mm (a {max_input['limiting_f_Hz']:.0f} Hz): entrada máxima "
                    f"{max_input['pa']:.2f} Pa ({max_input['dB_SPL']:.1f} dB SPL)")
    eq = None
    if spec.eq_low_hz is not None:
        fs_sel = bank.f[sel]
        ev = [(r["f_Hz"], r["actual"]["bright_rms_pa"]) for r in rows
              if spec.eq_low_hz <= r["f_Hz"] <= e2 and "actual" in r]
        dev = np.array([20 * np.log10(a["p50"] / target_pa) for _, a in ev])
        spread = np.array([20 * np.log10(a["p95"] / a["p5"]) for _, a in ev])
        eq = {"low_hz": spec.eq_low_hz, "high_hz": e2, "smoothing_oct": spec.eq_smoothing_oct,
              "target_pa": target_pa, "estimated_with": f"mediana de los {n_estimation} arreglos de diseño",
              "max_boost_dB": float(eq_db.max()), "min_gain_dB": float(eq_db[sel].min()),
              "flatness_eval": {"max_abs_dev_p50_dB": float(np.abs(dev).max()),
                                "max_p5_p95_spread_dB": float(spread.max())},
              "gain_dB": [[float(f), float(g)] for f, g in zip(fs_sel, eq_db[sel])],
              "level_design_pa": [[float(f), float(x)] for f, x in zip(fs_sel, level_s)]}
        if lim.get("xmax_m") is not None:
            x_un = np.array([r["excursion_p95_max_unit_m"] for r in rows])[sel] / eq_lin[sel]
            lows = tuple(x for x in EQ_CANDIDATES_HZ if spec.band_hz[0] <= x <= spec.band_hz[1])  # FIRSpec las admite
            eq["tradeoff"] = eq_tradeoff(fs_sel, level_s, x_un, target_pa, e2, spec.eq_transition_oct, lim["xmax_m"],
                                         lows)
    check = None
    if check_bank is not None:
        _same_units(bank, check_bank)
        cm = (check_bank.f >= e1) & (check_bank.f <= e2)
        cb = _subbank(check_bank, cm)
        ref = design_array(cb, geo, target_pa, method, beta, n_estimation, (), limits, enforce_limits)
        vf = response(cb.f)
        # misma ecualización que el FIR, interpolada en log f (los tercios no caen en la rejilla)
        e_check = 10 ** (np.interp(np.log(cb.f), np.log(bank.f[sel]), eq_db[sel]) / 20)
        check = []
        for i, f in enumerate(cb.f):
            H = baffled_piston(geo.sources, geo.receivers, f, bank.radius, c=c, rho=rho)
            g = cb.gains[n_estimation:, :, i]
            a = _evaluate(vf[i] * cb.u_nominal[i] / cb.vg, H, geo, target_pa * geo.target, g)["actual"]
            b = _evaluate(ref.voltage[i] * e_check[i] * cb.u_nominal[i] / cb.vg, H, geo, target_pa * geo.target,
                          g)["actual"]
            check.append({"f_Hz": float(f), "fir": a, "ideal": b,
                          "dAC_dB": a["AC_dB"]["p50"] - b["AC_dB"]["p50"],
                          "dlevel_dB": float(20 * np.log10(a["bright_rms_pa"]["p50"] / b["bright_rms_pa"]["p50"])),
                          "derr": a["err_all"]["p50"] - b["err_all"]["p50"]})
    report = {
        "fir": {"fs": spec.fs, "taps": spec.taps, "window": spec.window, "alpha": spec.alpha,
                "band_hz": list(spec.band_hz), "transition_oct": spec.transition_oct, "edges_Hz": list(spec.edges),
                "eq_low_hz": spec.eq_low_hz, "eq_smoothing_oct": spec.eq_smoothing_oct,
                "eq_transition_oct": spec.eq_transition_oct,
                "n_fft": n_fft, "delta_f_Hz": df, "latency_ms": 1000 * spec.latency_s,
                "acoustic_delay_ms": 1000 * tau_a, "units": "V por Pa de presión deseada en la zona brillante"},
        "method": method, "beta": beta, "target_pa": target_pa, "n_estimation": n_estimation,
        "n_evaluation": bank.u.shape[0] - n_estimation, "limits": {"voltage_rms": lim.get("voltage_rms"),
                                                                    "xmax_m": lim.get("xmax_m")},
        "enforce_limits": enforce_limits, "air": {"c": c, "rho": rho},
        "max_voltage_V": vmax, "max_excursion_p95_m": xmax95, "max_input": max_input, "eq": eq,
        "bins": rows, "third_octaves": bands, "out_of_band": out_band, "check": check,
        "check_summary": None if check is None else {
            "max_abs_dAC_dB": max(abs(x["dAC_dB"]) for x in check),
            "max_abs_dlevel_dB": max(abs(x["dlevel_dB"]) for x in check),
            "max_abs_derr": max(abs(x["derr"]) for x in check)},
        "warnings": warn,
        "assumptions": ideal.report["assumptions"] + [
            f"frecuencia de muestreo {spec.fs:g} Hz",
            f"banda de control {spec.band_hz[0]:g}–{spec.band_hz[1]:g} Hz (tercios de octava) con transiciones de "
            f"coseno alzado de {spec.transition_oct:.3g} octavas; fuera, ganancia nula",
            "objetivo: la zona brillante recibe la señal de entrada retrasada τa (retardo acústico medio desde el "
            "centro del arreglo) + τm (latencia del FIR)",
            f"FIR de {spec.taps} coeficientes por muestreo en frecuencia (Δf = {df:.3g} Hz) con ventana {spec.window}"
            + (f" α = {spec.alpha:g}" if spec.window == "tukey" else ""),
            ("sin ecualización: la respuesta en la zona brillante sigue el nivel logrado por el diseño por frecuencia"
             if spec.eq_low_hz is None else
             f"ecualización común a todos los altavoces desde {spec.eq_low_hz:g} Hz hasta el borde alto de la banda, "
             f"calculada con la mediana de los arreglos de diseño (simulados) y suavizada por "
             f"{spec.eq_smoothing_oct:.3g} octavas; no corrige la variación entre unidades ni la sala"),
            "métricas por tercio de octava: espectro plano dentro de cada banda"],
    }
    return FIRDesign(h, spec, bank.f, v_fir, v_ideal, report, warn)


def spec_from_config(cfg: Mapping[str, Any] | None) -> FIRSpec:
    cfg = dict(cfg or {})
    if "band_hz" in cfg:
        cfg["band_hz"] = tuple(float(x) for x in cfg["band_hz"])
    return FIRSpec(**cfg)


def fir_from_config(config: Mapping[str, Any], base_dir: str | Path = ".") -> FIRDesign:
    def load(key):
        p = Path(config[key])
        return load_source_bank(p if p.is_absolute() else Path(base_dir) / p)

    d = design_fir(load("bank"), geometry_from_config(config["geometry"]), float(config["target_pa"]),
                   config.get("method", "robust"), float(config.get("beta", 0.0)),
                   int(config.get("n_estimation", 40)), config.get("limits"),
                   bool(config.get("enforce_limits", False)), spec_from_config(config.get("fir")),
                   load("check_bank") if config.get("check_bank") else None)
    d.report["bank"] = str(config["bank"])
    if config.get("check_bank"):
        d.report["check_bank"] = str(config["check_bank"])
    if "note" in config:
        d.report["note"] = str(config["note"])
    return d


def plot(d: FIRDesign, path: str | Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

    r = d.report
    e0, e1, e2, e3 = r["fir"]["edges_Hz"]
    fig, ax = plt.subplots(2, 2, figsize=(12, 7))
    t = 1000 * np.arange(d.h.shape[0]) / d.spec.fs
    # color = posición del altavoz en el arreglo (jet, como las figuras de la tesis), con barra de color
    n_src = d.h.shape[1]
    cmap = plt.get_cmap("jet")
    for j in range(n_src):
        ax[0, 0].plot(t, d.h[:, j], lw=0.7, alpha=0.8, color=cmap(j / max(n_src - 1, 1)))
    t0, t1, ein = energy_window(d.h, d.spec.fs)
    ax[0, 0].set_xlim(t0, t1)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(1, n_src))
    cb = fig.colorbar(sm, ax=ax[0, 0], pad=0.01, fraction=0.04)
    cb.set_label("altavoz (posición en el arreglo)", fontsize=8)
    cb.set_ticks([1, (n_src + 1) // 2, n_src])
    ax[0, 0].set_xlabel("Tiempo [ms]")
    ax[0, 0].set_ylabel("h [V/Pa]")
    ax[0, 0].set_title(f"Coeficientes ({d.h.shape[1]} altavoces, {d.spec.taps} coef., latencia "
                       f"{r['fir']['latency_ms']:.1f} ms); ventana con el {100 * ein:.1f} % de la energía",
                       fontsize=10)
    ib = [b for b in r["bins"] if "actual" in b and e1 <= b["f_Hz"] <= e2]
    fb = [b["f_Hz"] for b in ib]
    for k, (key, lab) in enumerate((("AC_dB", "Contraste acústico [dB]"), ("bright_rms_pa", "Nivel en la zona brillante, mediana [Pa]"))):
        a = ax[0, 1] if k == 0 else ax[1, 0]
        a.semilogx(fb, [b["actual"][key]["p50"] for b in ib], color="#257de0", lw=1.2, label="FIR, cada bin")
        if k == 0:
            a.fill_between(fb, [b["actual"][key]["p5"] for b in ib], [b["actual"][key]["p95"] for b in ib],
                           color="#257de0", alpha=0.15, lw=0)
        if r["check"]:
            # misma frecuencia en ambos: el FIR evaluado en el centro de cada tercio frente al diseño ideal allí
            a.plot([c["f_Hz"] for c in r["check"]], [c["fir"][key]["p50"] for c in r["check"]], "s",
                   color="#333333", ms=4, label="FIR, centro de tercio de octava")
            a.plot([c["f_Hz"] for c in r["check"]], [c["ideal"][key]["p50"] for c in r["check"]], "o", mfc="none",
                   color="#f47230", ms=7, label="diseño ideal en esa frecuencia")
        else:
            a.plot([b["fc_Hz"] for b in r["third_octaves"]], [b[key]["p50"] for b in r["third_octaves"]], "s",
                   color="#333333", ms=4, label="FIR, promedio por tercio (espectro plano)")
        if k == 1 and r.get("eq"):
            a.axhline(r["eq"]["target_pa"], color="#666666", lw=1, ls=":", label="objetivo ecualizado")
            a.axvline(r["eq"]["low_hz"], color="#666666", lw=1, ls="--")
            a.text(r["eq"]["low_hz"] * 1.04, 0.03, f"ecualizado desde {r['eq']['low_hz']:g} Hz",
                   transform=a.get_xaxis_transform(), fontsize=7, color="#666666")
        a.set_ylabel(lab)
        a.legend(frameon=False, fontsize=8, loc="lower right" if k == 1 and r.get("eq") else "best")
    ff = np.geomspace(10, d.spec.fs / 2, 4000)
    mag = np.abs(fir_response(d.h, ff, d.spec.fs)).max(axis=1)
    ref = max(b["voltage_max_V_per_Pa"] for b in ib)
    ax[1, 1].semilogx(ff, 20 * np.log10(np.maximum(mag / ref, 1e-12)), color="#333333", lw=1)
    ax[1, 1].set_ylim(-120, 6)
    ax[1, 1].set_ylabel("|h| máx. entre altavoces [dB re máx. en banda]")
    for a in ax.flat[1:]:
        a.axvspan(e0, e1, color="#eeeeee", lw=0, zorder=0)
        a.axvspan(e2, e3, color="#eeeeee", lw=0, zorder=0)
        a.set_xlabel("Frecuencia [Hz]")
        lo, hi = a.get_xlim()
        ticks = [x for x in (31.5, 63, 125, 250, 500, 1000, 2000, 4000, 8000, 16000) if lo <= x <= hi]
        a.xaxis.set_major_locator(FixedLocator(ticks))
        a.set_xticklabels([f"{x / 1000:g}k" if x >= 1000 else f"{x:g}" for x in ticks])
        a.xaxis.set_minor_locator(NullLocator())
        a.xaxis.set_minor_formatter(NullFormatter())
    for a in ax.flat:
        a.grid(True, color="#dddddd", lw=0.5)
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    eq = r.get("eq")
    eq_txt = "Sin ecualización." if not eq else (
        f"Ecualización común desde {eq['low_hz']:g} Hz con los arreglos de diseño" +
        (f"; entrada máxima por Xmax {r['max_input']['pa']:.2f} Pa ({r['max_input']['dB_SPL']:.1f} dB SPL)."
         if r.get("max_input") else "."))
    fig.text(0.5, 0.005, f"Fuentes reales: {r['n_evaluation']} arreglos simulados no usados en el diseño. "
             f"Gris: transiciones de la banda de control. {eq_txt}", ha="center", fontsize=8, color="#666666")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> FIRDesign:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config", type=Path)
    ap.add_argument("-o", "--output", type=Path, help="directorio de salida (por defecto, junto a la configuración)")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args(argv)
    if not args.no_plot and importlib.util.find_spec("matplotlib") is None:
        # antes de calcular: la figura es lo último y el cálculo puede tardar minutos
        ap.error("la figura necesita matplotlib: instale acoustic-beamforming[plot] o use --no-plot")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    d = fir_from_config(config, args.config.parent)
    out = args.output or args.config.parent / args.config.stem
    d.save(out)
    if not args.no_plot:
        plot(d, out / "fir.png")
    r = d.report
    print(f"{out}: {d.h.shape[1]} filtros FIR de {d.spec.taps} coeficientes a {d.spec.fs:g} Hz, "
          f"latencia {r['fir']['latency_ms']:.1f} ms (+ {r['fir']['acoustic_delay_ms']:.1f} ms de propagación)")
    for b in r["third_octaves"]:
        print(f"  {b['fc_Hz']:>6g} Hz  AC {b['AC_dB']['p5']:5.1f} / {b['AC_dB']['p50']:5.1f} / {b['AC_dB']['p95']:5.1f} dB"
              f"   nivel {b['bright_rms_pa']['p50']:5.2f} Pa")
    if r.get("eq"):
        e = r["eq"]
        print(f"  ecualización desde {e['low_hz']:g} Hz: refuerzo máximo {e['max_boost_dB']:.1f} dB; mediana a "
              f"±{e['flatness_eval']['max_abs_dev_p50_dB']:.1f} dB del objetivo; entrada máxima por Xmax "
              + (f"{r['max_input']['pa']:.2f} Pa ({r['max_input']['dB_SPL']:.1f} dB SPL)" if r.get("max_input") else "—"))
    if r["check_summary"]:
        s = r["check_summary"]
        print(f"  frente al diseño ideal por frecuencia: |ΔAC| ≤ {s['max_abs_dAC_dB']:.2f} dB, "
              f"|Δnivel| ≤ {s['max_abs_dlevel_dB']:.2f} dB, |Δerror| ≤ {s['max_abs_derr']:.3f}")
    o = r["out_of_band"]
    print(f"  fuera de banda: {o['gain_below_dB']:.1f} dB bajo {o['below_Hz']:.0f} Hz, "
          f"{o['gain_above_dB']:.1f} dB sobre {o['above_Hz']:.0f} Hz (re máx. en banda)")
    for w in d.warnings:
        print(f"  ⚠ {w}")
    return d


def cli() -> None:
    """Punto de entrada de ``abf-fir``."""
    main()


if __name__ == "__main__":
    cli()
