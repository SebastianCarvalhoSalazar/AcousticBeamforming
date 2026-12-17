"""Diseño de arreglos con fuentes reales: filtros robustos y desempeño esperado con incertidumbre.

Segundo paso de la cadena (ver ``docs/integracion.md``). Entrada: un banco de fuentes
(contrato ``.npz`` v1, generado por AcousticSourceModeling a partir de la medición del
altavoz) y una configuración JSON con la geometría y el objetivo. Salida:

* **filtros**: tensión compleja V_i(f) [V RMS] que hay que aplicar a cada altavoz. Con el
  altavoz nominal, V_i produce la velocidad volumétrica de diseño q_i = V_i·U_nom(f)/vg;
* **desempeño esperado**: contraste, error de reproducción, nivel RMS logrado en la zona
  brillante y esfuerzo con fuentes nominales y, con fuentes reales, percentiles 5–50–95 sobre
  arreglos simulados **no usados en el diseño**. Los métodos regularizados (robusto, Tikhonov)
  cambian nivel por robustez: el nivel logrado puede quedar por debajo de ``target_pa``. Como
  el modelo es lineal, ``at_target`` da la ganancia que lleva la mediana del nivel al objetivo
  (sin cambiar el contraste) y la tensión y la excursión que esa ganancia exige. Los límites se
  verifican contra esos valores;
* **excursión**: x_pico = √2·|g_i q_i|/(ω·Sd), con Sd = π·radius², para cada unidad simulada.
  En pantalla infinita y sin tubo, U = Sd·u_diafragma (verificado en AcousticSourceModeling,
  ``tests/test_bank_builder.py``);
* **advertencias**: campo cercano, frecuencias sobre c/(2d) (aliasing espacial), tensión o
  excursión por encima de los límites dados. Un espaciamiento menor que el diámetro del pistón
  es un error: los altavoces no caben.

Separación de conjuntos: los arreglos ``[0, n_estimation)`` del banco estiman μ y s² de la
ganancia g = U/U_nominal (solo los usa el método robusto); los restantes evalúan. Ningún
arreglo de evaluación interviene en el diseño.

Configuración:

.. code-block:: json

    {
      "bank": "data/source_banks/pc68_sigma_bl_306.npz",
      "geometry": {
        "sources": {"linear": {"n": 16, "spacing": 0.089}},
        "receivers": {"semicircle": {"n": 37, "radius": 3.0}},
        "bright": {"angle_deg": 115, "half_width": 1}
      },
      "target_pa": 1.0,
      "method": "robust",
      "beta": 0.0,
      "n_estimation": 40,
      "compare": ["pinv", "tikhonov"],
      "limits": {"voltage_rms": null, "xmax_m": null},
      "enforce_limits": false,
      "evaluation_banks": ["data/source_banks/pc68_sigma_bl_020.npz"]
    }

``sources`` y ``receivers`` también aceptan ``{"points": [[x, y, z], ...]}`` (m), y ``bright``
acepta ``{"indices": [...]}``. Las fuentes están en una pantalla infinita en y = 0 y los
receptores deben estar en y ≥ 0. Los límites son opcionales; sin ellos solo se informan los
valores. ``target_pa`` es la presión RMS en la zona brillante.

**Imponer los límites** (``"enforce_limits": true``, solo métodos ``robust`` y ``tikhonov``): en vez
de diseñar sin restricción y advertir, cada filtro minimiza el mismo error esperado con una cota
de amplitud por altavoz, |q_i| ≤ q_max (``solvers.pressure_matching_robust_bounded``):

* tensión: |V_i| = |q_i|·vg/|U_nom| ≤ V_lim es exacta, porque la tensión es el filtro;
* excursión: x_i = √2·|g_i q_i|/(ω·Sd) ≤ Xmax para toda unidad cuya ganancia cumpla
  max_i |g_i| ≤ G95, el percentil 95 de max_i |g_i| sobre los arreglos de **estimación**. Así la
  cota vale para ~95 % de los arreglos; el reporte da el percentil 95 real sobre los de evaluación.

Cuando una cota está activa, el nivel logrado queda por debajo del objetivo: es el máximo que
permiten los límites con el menor error esperado. ``baseline_scaled`` evalúa la alternativa simple
(el filtro sin restricción, escalado hasta que quepa en las mismas cotas) para comparar.
``at_limit`` (con cualquier límite dado) es la ganancia máxima que los respeta y el nivel que da.

**Desempeño como intervalo sobre σ** (``"evaluation_banks": [ruta, ...]``, opcional): cuando la
dispersión de un parámetro no está verificada (σ_Bl, bloqueo B2 de AcousticSourceModeling), el filtro
se diseña con el banco de ``bank`` y se evalúa, **sin rediseñar**, en los arreglos de evaluación
``[n_estimation, n)`` de cada banco adicional. Los bancos deben compartir frecuencias, radio, aire,
vg, U_nominal y parámetros nominales con el de diseño; solo pueden cambiar los σ y la semilla. Para
cada banda, ``sigma_interval`` da, por banco, la mediana del contraste, del error de reproducción y
del nivel en la zona brillante y el percentil 95 de la excursión pico del filtro tal como se diseñó
(sin la ganancia ``at_target``), y el mínimo y el máximo de cada uno sobre el banco de diseño y los
adicionales. El intervalo describe la sensibilidad a un σ desconocido dentro del barrido; no es un
intervalo de confianza.

Uso: ``python -m acoustic_beamforming.design config.json [-o directorio]``
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np
from numpy.typing import NDArray

from .geometry import Geometry, linear_array, semicircle
from .metrics import acoustic_contrast_db, array_effort_db, reproduction_error
from .propagation import baffled_piston
from .solvers import (acoustic_contrast_control, pressure_matching_pinv, pressure_matching_robust,
                      pressure_matching_robust_bounded, pressure_matching_tikhonov)
from .sources import SourceBank, load_source_bank

METHODS = ("robust", "tikhonov", "pinv", "acc")


def _points(spec: Mapping[str, Any], kind: str) -> tuple[NDArray[np.float64], NDArray | None]:
    if "points" in spec:
        p = np.asarray(spec["points"], dtype=float)
        if p.ndim != 2 or p.shape[1] != 3:
            raise ValueError(f"{kind}.points debe ser una lista de [x, y, z]")
        return p, None
    if kind == "sources" and "linear" in spec:
        return linear_array(int(spec["linear"]["n"]), float(spec["linear"]["spacing"])), None
    if kind == "receivers" and "semicircle" in spec:
        return semicircle(int(spec["semicircle"]["n"]), float(spec["semicircle"]["radius"]))
    raise ValueError(f"geometría de {kind} no reconocida: {list(spec)}")


def geometry_from_config(spec: Mapping[str, Any]) -> Geometry:
    src, _ = _points(spec["sources"], "sources")
    rec, theta = _points(spec["receivers"], "receivers")
    b = spec["bright"]
    bright = np.zeros(len(rec), dtype=bool)
    if "indices" in b:
        bright[np.asarray(b["indices"], dtype=int)] = True
    elif "angle_deg" in b:
        if theta is None:
            theta = np.arctan2(rec[:, 1], rec[:, 0])
        i0 = int(np.argmin(np.abs(theta - np.deg2rad(float(b["angle_deg"])))))
        hw = int(b.get("half_width", 1))
        bright[max(i0 - hw, 0):i0 + hw + 1] = True
    else:
        raise ValueError("bright necesita 'indices' o 'angle_deg'")
    if bright.all() or not bright.any():
        raise ValueError("la zona brillante debe tener al menos un receptor y dejar alguno en la oscura")
    return Geometry(src, rec, bright)


def _check_geometry(geo: Geometry, bank: SourceBank, c: float) -> tuple[list[str], float | None]:
    """Errores físicos (excepción); devuelve las advertencias y c/(2·d_min)."""
    if geo.sources.shape[0] != bank.u.shape[1]:
        raise ValueError(f"el arreglo tiene {geo.sources.shape[0]} fuentes y el banco {bank.u.shape[1]}")
    if np.any(np.abs(geo.sources[:, 1]) > 1e-12):
        raise ValueError("las fuentes deben estar en la pantalla (y = 0)")
    if np.any(geo.receivers[:, 1] < -1e-12):
        raise ValueError("los receptores deben estar delante de la pantalla (y >= 0)")
    warn: list[str] = []
    a = bank.radius
    f_alias = None
    if geo.sources.shape[0] > 1:
        d = np.linalg.norm(geo.sources[:, None] - geo.sources[None], axis=-1)
        dmin = float(np.min(d[np.triu_indices(len(d), 1)]))
        if dmin < 2 * a:
            raise ValueError(f"separación mínima {dmin * 1000:.1f} mm menor que el diámetro del pistón "
                             f"({2 * a * 1000:.1f} mm): los altavoces no caben")
        f_alias = c / (2 * dmin)
        if bank.f.max() > f_alias:
            warn.append(f"por encima de c/(2d) = {f_alias:.0f} Hz (d = {dmin * 1000:.1f} mm) el arreglo submuestrea "
                        "el campo y pueden aparecer lóbulos de rejilla (aliasing espacial)")
    r = np.linalg.norm(geo.receivers[:, None] - geo.sources[None], axis=-1)
    k_max = 2 * np.pi * float(bank.f.max()) / c
    rayleigh = k_max * a**2 / 2
    if r.min() < 10 * max(a, rayleigh):
        warn.append(f"receptor a {r.min():.3f} m de una fuente: el modelo de campo lejano del pistón pide "
                    f"r ≫ a = {a:.4f} m y r ≫ ka²/2 = {rayleigh:.4f} m")
    return warn, f_alias


def _solve(method: str, H, geo: Geometry, p_t, mu, var, beta: float):
    if method == "robust":
        return pressure_matching_robust(H, p_t, mu, var, beta)
    if method == "tikhonov":
        return pressure_matching_tikhonov(H, p_t, beta if beta > 0 else 1e-3)
    if method == "pinv":
        return pressure_matching_pinv(H, p_t)
    if method == "acc":
        return acoustic_contrast_control(H, geo.bright, p_t, beta if beta > 0 else 1e-3)
    raise ValueError(f"método desconocido: {method}; opciones: {', '.join(METHODS)}")


def _pct(x) -> dict:
    return {f"p{p}": float(np.percentile(x, p)) for p in (5, 50, 95)}


def _evaluate(q, H, geo: Geometry, p_t, gains) -> dict:
    p0 = H @ q
    P = (gains * q) @ H.T  # [n_eval, n_rec]

    def level(p):
        return float(np.sqrt(np.mean(np.abs(p[geo.bright]) ** 2)))

    return {
        "nominal": {"AC_dB": acoustic_contrast_db(p0, geo.bright), "err_all": reproduction_error(p0, p_t),
                    "err_bright": reproduction_error(p0, p_t, geo.bright), "bright_rms_pa": level(p0),
                    "effort_dB": array_effort_db(q, H, geo.bright, p_t)},
        "actual": {"AC_dB": _pct([acoustic_contrast_db(p, geo.bright) for p in P]),
                   "err_all": _pct([reproduction_error(p, p_t) for p in P]),
                   "err_bright": _pct([reproduction_error(p, p_t, geo.bright) for p in P]),
                   "bright_rms_pa": _pct([level(p) for p in P])},
    }


INTERVAL_KEYS = ("AC_dB_p50", "err_all_p50", "bright_rms_pa_p50", "excursion_p95_max_unit_m")


def _check_compatible(bank: SourceBank, other: SourceBank, label: str, n_estimation: int) -> None:
    """Un banco de evaluación solo puede diferir del de diseño en los σ y la semilla."""
    same = (other.u.shape[1:] == bank.u.shape[1:] and np.array_equal(other.f, bank.f)
            and other.radius == bank.radius and other.vg == bank.vg
            and np.array_equal(other.u_nominal, bank.u_nominal)
            and other.metadata.get("air") == bank.metadata.get("air")
            and other.metadata.get("nominal") == bank.metadata.get("nominal"))
    if not same:
        raise ValueError(f"banco de evaluación {label}: frecuencias, fuentes, radio, aire, vg, U_nominal o "
                         "parámetros nominales distintos de los del banco de diseño")
    if other.u.shape[0] <= n_estimation:
        raise ValueError(f"banco de evaluación {label}: tiene {other.u.shape[0]} arreglos y n_estimation es "
                         f"{n_estimation}; no quedan arreglos de evaluación")


def _interval_point(q, H, geo: Geometry, p_t, gains, w: float, sd: float) -> dict:
    a = _evaluate(q, H, geo, p_t, gains)["actual"]
    x = np.sqrt(2) * np.abs(gains * q) / (w * sd)
    return {"AC_dB_p50": a["AC_dB"]["p50"], "err_all_p50": a["err_all"]["p50"],
            "bright_rms_pa_p50": a["bright_rms_pa"]["p50"],
            "excursion_p95_max_unit_m": float(np.percentile(x.max(axis=1), 95))}


@dataclass
class ArrayDesign:
    f: NDArray[np.float64]
    voltage: NDArray[np.complex128]  # [n_f, n_s] V RMS
    q: NDArray[np.complex128]  # [n_f, n_s] m³/s RMS (fuente nominal)
    performance: list[dict]
    comparison: dict[str, list[dict]]
    warnings: list[str] = field(default_factory=list)
    report: dict = field(default_factory=dict)

    def save(self, out: str | Path) -> None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        with open(out / "filtros.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["f_Hz", "fuente", "V_rms", "fase_grados", "V_real", "V_imag"])
            for i, f in enumerate(self.f):
                for j, v in enumerate(self.voltage[i]):
                    w.writerow([f"{f:g}", j, f"{abs(v):.6g}", f"{np.degrees(np.angle(v)):.4f}",
                                f"{v.real:.6g}", f"{v.imag:.6g}"])
        (out / "diseno.json").write_text(json.dumps(self.report, indent=1, ensure_ascii=False), encoding="utf-8")


def design_array(bank: SourceBank, geo: Geometry, target_pa: float, method: str = "robust",
                 beta: float = 0.0, n_estimation: int = 40, compare: tuple[str, ...] = (),
                 limits: Mapping[str, float | None] | None = None,
                 enforce_limits: bool = False,
                 evaluation_banks: Mapping[str, SourceBank] | None = None) -> ArrayDesign:
    if method not in METHODS or any(m not in METHODS for m in compare):
        raise ValueError(f"métodos válidos: {', '.join(METHODS)}")
    if target_pa <= 0:
        raise ValueError("target_pa debe ser positivo")
    n_arrays = bank.u.shape[0]
    if not 1 <= n_estimation < n_arrays:
        raise ValueError(f"n_estimation debe estar entre 1 y {n_arrays - 1} (el resto evalúa)")
    air = bank.metadata.get("air", {})
    c, rho = float(air.get("c", 343.0)), float(air.get("rho", 1.21))
    warn, f_alias = _check_geometry(geo, bank, c)
    limits = dict(limits or {})
    vlim, xlim = limits.get("voltage_rms"), limits.get("xmax_m")
    if enforce_limits:
        if vlim is None and xlim is None:
            raise ValueError("enforce_limits necesita limits.voltage_rms o limits.xmax_m")
        if method not in ("robust", "tikhonov"):
            raise ValueError("enforce_limits solo está disponible para los métodos robust y tikhonov")
    est, ev = slice(0, n_estimation), slice(n_estimation, None)
    evaluation_banks = dict(evaluation_banks or {})
    for label, other in evaluation_banks.items():
        _check_compatible(bank, other, label, n_estimation)
    design_label = "diseño"
    ev_gains = {design_label: None, **{k: b.gains[ev] for k, b in evaluation_banks.items()}}
    mu_f, var_f = bank.gain_statistics(est)
    g95_f = np.percentile(np.abs(bank.gains[est]).max(axis=1), 95, axis=0)  # [n_f]
    gains = bank.gains[ev]
    p_t = target_pa * geo.target
    sd = np.pi * bank.radius**2
    n_f, n_s = bank.f.size, geo.sources.shape[0]
    Q = np.empty((n_f, n_s), complex)
    perf, comp = [], {m: [] for m in compare}
    for i, f in enumerate(bank.f):
        H = baffled_piston(geo.sources, geo.receivers, f, bank.radius, c=c, rho=rho)
        w = 2 * np.pi * f
        q = _solve(method, H, geo, p_t, mu_f[i], float(var_f[i]), beta)
        bound = None
        if enforce_limits:
            caps = {}
            if xlim is not None:
                caps["xmax"] = xlim * w * sd / (np.sqrt(2) * g95_f[i])
            if vlim is not None:
                caps["voltage"] = vlim * abs(bank.u_nominal[i]) / bank.vg
            q_max = min(caps.values())
            mu, var, b = ((mu_f[i], float(var_f[i]), beta) if method == "robust"
                          else (1.0, 0.0, beta if beta > 0 else 1e-3))
            q_free = q
            q = pressure_matching_robust_bounded(H, p_t, mu, var, q_max, b)
            active = bool(np.any(np.abs(q) >= q_max * (1 - 1e-6)))
            scaled = q_free * min(1.0, q_max / np.abs(q_free).max())
            bound = {"q_max_m3s": float(q_max), "binding": min(caps, key=caps.get), "active": active,
                     "g95_max_unit": float(g95_f[i]),
                     "baseline_scaled": _evaluate(scaled, H, geo, p_t, gains[:, :, i])["actual"]}
        Q[i] = q
        e = _evaluate(q, H, geo, p_t, gains[:, :, i])
        x = np.sqrt(2) * np.abs(gains[:, :, i] * q) / (w * sd)  # [n_eval, n_s]
        v = q * bank.vg / bank.u_nominal[i]
        x95 = float(np.percentile(x.max(axis=1), 95))
        k_t = target_pa / e["actual"]["bright_rms_pa"]["p50"]  # ganancia para que la mediana llegue al objetivo
        e.update({"f_Hz": float(f), "gain_std": float(np.sqrt(var_f[i])), "cond_H": float(np.linalg.cond(H)),
                  "voltage_max_rms": float(np.abs(v).max()),
                  "excursion_peak_m": {"nominal_max": float((np.sqrt(2) * np.abs(q) / (w * sd)).max()),
                                       "p95_max_unit": x95},
                  "at_target": {"gain_dB": float(20 * np.log10(k_t)),
                                "voltage_max_rms": float(k_t * np.abs(v).max()),
                                "excursion_p95_max_unit_m": float(k_t * x95)}})
        if vlim is not None or xlim is not None:
            ks = []
            if vlim is not None:
                ks.append(vlim / np.abs(v).max())
            if xlim is not None:
                ks.append(xlim / x95)
            k_l = min(ks)
            e["at_limit"] = {"gain_dB": float(20 * np.log10(k_l)),
                             "bright_rms_pa_p50": float(k_l * e["actual"]["bright_rms_pa"]["p50"])}
        if bound is not None:
            e["bounded"] = bound
        if evaluation_banks:
            by = {k: (_interval_point(q, H, geo, p_t, g[:, :, i], w, sd) if g is not None else
                      {"AC_dB_p50": e["actual"]["AC_dB"]["p50"], "err_all_p50": e["actual"]["err_all"]["p50"],
                       "bright_rms_pa_p50": e["actual"]["bright_rms_pa"]["p50"],
                       "excursion_p95_max_unit_m": x95})
                  for k, g in ev_gains.items()}
            e["sigma_interval"] = {"by_bank": by, **{m: {"min": min(v[m] for v in by.values()),
                                                         "max": max(v[m] for v in by.values())}
                                                     for m in INTERVAL_KEYS}}
        perf.append(e)
        for m in compare:
            comp[m].append({"f_Hz": float(f), **_evaluate(_solve(m, H, geo, p_t, mu_f[i], float(var_f[i]), beta),
                                                         H, geo, p_t, gains[:, :, i])})
    V = Q * bank.vg / bank.u_nominal[:, None]
    for e in perf:
        t = e["at_target"]
        if enforce_limits:
            if e["bounded"]["active"]:
                lim = "Xmax" if e["bounded"]["binding"] == "xmax" else "la tensión máxima"
                warn.append(f"{e['f_Hz']:g} Hz: limitado por {lim}; nivel logrado (mediana) "
                            f"{e['actual']['bright_rms_pa']['p50']:.3g} Pa de {target_pa:g} Pa")
            continue
        if vlim is not None and t["voltage_max_rms"] > vlim:
            warn.append(f"{e['f_Hz']:g} Hz: tensión para el objetivo {t['voltage_max_rms']:.2f} V > límite {vlim} V")
        if xlim is not None and t["excursion_p95_max_unit_m"] > xlim:
            warn.append(f"{e['f_Hz']:g} Hz: excursión para el objetivo (p95) "
                        f"{1000 * t['excursion_p95_max_unit_m']:.2f} mm > Xmax {1000 * xlim:.2f} mm")
    if vlim is None and xlim is None:
        warn.append("sin límites de tensión o de Xmax: no se verifica si los filtros son realizables")
    elif vlim is None:
        warn.append("sin límite de tensión: no se verifica la tensión de los filtros")
    elif xlim is None:
        warn.append("sin Xmax: no se verifica la excursión de los filtros")
    meta = bank.metadata
    report = {
        "method": method, "beta": beta, "target_pa": target_pa, "n_estimation": n_estimation,
        "n_evaluation": n_arrays - n_estimation, "vg": bank.vg, "radius_m": bank.radius,
        "air": {"c": c, "rho": rho}, "f_Hz": bank.f.tolist(), "limits": {"voltage_rms": vlim, "xmax_m": xlim},
        "enforce_limits": enforce_limits,
        "f_spatial_alias_Hz": f_alias,
        "geometry": {"sources": geo.sources.tolist(), "receivers": geo.receivers.tolist(),
                     "bright": np.flatnonzero(geo.bright).tolist()},
        "performance": perf, "comparison": comp, "warnings": warn,
        "source_model": {"nominal": meta.get("nominal"), "sigma_rel": meta.get("sigma_rel"),
                         "provenance": meta.get("provenance"), "seed": meta.get("seed")},
        "assumptions": list(meta.get("assumptions", [])) + [
            "propagación en campo libre: pistones en pantalla infinita, campo lejano de cada pistón",
            "modelo lineal: válido mientras la excursión sea pequeña frente a Xmax",
            "desempeño 'actual': percentiles sobre arreglos simulados, no medidos; dependen de los σ del banco"],
    }
    if evaluation_banks:
        report["evaluation_banks"] = [{"label": design_label, "sigma_rel": meta.get("sigma_rel"),
                                       "seed": meta.get("seed")}] + [
            {"label": k, "sigma_rel": b.metadata.get("sigma_rel"), "seed": b.metadata.get("seed")}
            for k, b in evaluation_banks.items()]
        report["assumptions"].append(
            "intervalo sobre σ: el filtro se diseña con el banco de diseño y se evalúa sin rediseñar en cada "
            "banco adicional; describe la sensibilidad a un σ no verificado dentro del barrido, no es un "
            "intervalo de confianza")
    return ArrayDesign(bank.f, V, Q, perf, comp, warn, report)


def design_from_config(config: Mapping[str, Any], base_dir: str | Path = ".") -> ArrayDesign:
    p = Path(config["bank"])
    bank = load_source_bank(p if p.is_absolute() else Path(base_dir) / p)
    geo = geometry_from_config(config["geometry"])
    extra = {}
    for b in config.get("evaluation_banks", []):
        pb = Path(b)
        if pb.stem in extra or pb.stem == "diseño":
            raise ValueError(f"evaluation_banks: nombre repetido o reservado: {pb.stem}")
        extra[pb.stem] = load_source_bank(pb if pb.is_absolute() else Path(base_dir) / pb)
    d = design_array(bank, geo, float(config["target_pa"]), config.get("method", "robust"),
                     float(config.get("beta", 0.0)), int(config.get("n_estimation", 40)),
                     tuple(config.get("compare", ())), config.get("limits"),
                     bool(config.get("enforce_limits", False)), extra)
    d.report["bank"] = str(config["bank"])
    if extra:
        d.report["evaluation_banks"][0]["bank"] = str(config["bank"])
        for entry, b in zip(d.report["evaluation_banks"][1:], config["evaluation_banks"]):
            entry["bank"] = str(b)
    if "note" in config:
        d.report["note"] = str(config["note"])
    return d


def plot(design: ArrayDesign, path: str | Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter, NullLocator

    colors = {"robust": "#00b894", "tikhonov": "#f47230", "pinv": "#257de0", "acc": "#f2a600"}
    labels = {"robust": "PM robusto", "tikhonov": "PM Tikhonov", "pinv": "PM (pinv)", "acc": "ACC"}
    f = design.f
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    series = {design.report["method"]: design.performance, **design.comparison}
    for m, perf in series.items():
        med = [e["actual"]["AC_dB"]["p50"] for e in perf]
        lo = [e["actual"]["AC_dB"]["p5"] for e in perf]
        hi = [e["actual"]["AC_dB"]["p95"] for e in perf]
        axes[0].semilogx(f, med, color=colors[m], lw=2, label=labels[m])
        axes[0].fill_between(f, lo, hi, color=colors[m], alpha=0.15, lw=0)
    if "sigma_interval" in design.performance[0]:
        lo = [e["sigma_interval"]["AC_dB_p50"]["min"] for e in design.performance]
        hi = [e["sigma_interval"]["AC_dB_p50"]["max"] for e in design.performance]
        c0 = colors[design.report["method"]]
        axes[0].semilogx(f, lo, color=c0, lw=1, ls=":", label="mediana, mín.–máx. sobre σ")
        axes[0].semilogx(f, hi, color=c0, lw=1, ls=":")
    if design.report.get("enforce_limits"):
        axes[0].semilogx(f, [e["bounded"]["baseline_scaled"]["AC_dB"]["p50"] for e in design.performance],
                         color="#999999", lw=1.5, ls="--", label="filtro sin límites, escalado")
    axes[0].set_ylabel("Contraste acústico [dB]")
    axes[0].legend(frameon=False, fontsize=8)
    v = np.abs(design.voltage)
    vlim = (design.report.get("limits") or {}).get("voltage_rms")
    xmax = (design.report.get("limits") or {}).get("xmax_m")
    if design.report.get("enforce_limits"):
        lv = [e["actual"]["bright_rms_pa"]["p50"] for e in design.performance]
        lb = [e["bounded"]["baseline_scaled"]["bright_rms_pa"]["p50"] for e in design.performance]
        axes[1].semilogx(f, lv, color="#333333", lw=2, label="diseño con límites impuestos")
        axes[1].semilogx(f, lb, color="#999999", lw=1.5, ls="--", label="filtro sin límites, escalado")
        axes[1].axhline(design.report["target_pa"], color="#666666", lw=1, ls=":", label="objetivo")
        axes[1].set_ylabel("Nivel logrado, mediana [Pa RMS]")
        x = [1000 * e["excursion_peak_m"]["p95_max_unit"] for e in design.performance]
        axes[2].set_ylabel("Excursión pico del filtro, p95 [mm]")
    else:
        vt = [e["at_target"]["voltage_max_rms"] for e in design.performance]
        axes[1].semilogx(f, vt, color="#333333", lw=2, label="máxima, nivel objetivo")
        axes[1].semilogx(f, v.max(axis=1), color="#999999", lw=1.5, ls="--", label="máxima, filtro diseñado")
        if vlim:
            axes[1].axhline(vlim, color="#c0392b", lw=1, ls="--", label="límite")
        axes[1].set_ylabel("Tensión por altavoz [V RMS]")
        x = [1000 * e["at_target"]["excursion_p95_max_unit_m"] for e in design.performance]
        axes[2].set_ylabel("Excursión pico al nivel objetivo, p95 [mm]")
    axes[1].set_yscale("log")
    axes[1].legend(frameon=False, fontsize=8)
    axes[2].semilogx(f, x, color="#333333", lw=2)
    if xmax:
        axes[2].axhline(1000 * xmax, color="#c0392b", lw=1, ls="--", label="Xmax")
        axes[2].legend(frameon=False, fontsize=8)
    axes[2].set_yscale("log")
    fa = design.report.get("f_spatial_alias_Hz")
    for ax in axes[1:]:
        ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(NullFormatter())
    for ax in axes:
        if fa and fa < f.max():
            ax.axvspan(fa, f.max(), color="#eeeeee", lw=0, zorder=0)
        ax.set_xlabel("Frecuencia [Hz]")
        ticks = [t for t in (63, 125, 250, 500, 1000, 2000, 4000, 8000) if f.min() <= t <= f.max()]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.set_xticklabels([f"{t // 1000}k" if t >= 1000 else str(t) for t in ticks])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", color="#dddddd", lw=0.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    note = (f"Fuentes reales: mediana y percentiles 5–95 sobre {design.report['n_evaluation']} arreglos "
            f"simulados no usados en el diseño. Objetivo {design.report['target_pa']:g} Pa RMS en la zona brillante. "
            "Gris: por encima de c/(2d), aliasing espacial posible.")
    if "evaluation_banks" in design.report:
        sb = ", ".join(f"{100 * b['sigma_rel']['bl']:g} %" if (b.get("sigma_rel") or {}).get("bl") is not None
                      else b["label"] for b in sorted(design.report["evaluation_banks"],
                                                      key=lambda b: (b.get("sigma_rel") or {}).get("bl") or 0))
        note += (f"\nPunteado: mínimo y máximo de la mediana del contraste al evaluar el mismo filtro en bancos con "
                 f"σ_Bl = {sb} (sensibilidad, no intervalo de confianza).")
    fig.text(0.5, 0.005, note, ha="center", fontsize=8, color="#666666")
    fig.tight_layout(rect=(0, 0.07 if "evaluation_banks" in design.report else 0.04, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> ArrayDesign:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config", type=Path)
    ap.add_argument("-o", "--output", type=Path, help="directorio de salida (por defecto, junto a la configuración)")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args(argv)
    if not args.no_plot and importlib.util.find_spec("matplotlib") is None:
        # antes de calcular: la figura es lo último y el cálculo puede tardar minutos
        ap.error("la figura necesita matplotlib: instale acoustic-beamforming[plot] o use --no-plot")
    config = json.loads(args.config.read_text(encoding="utf-8"))
    d = design_from_config(config, args.config.parent)
    out = args.output or args.config.parent / args.config.stem
    d.save(out)
    if not args.no_plot:
        plot(d, out / "diseno.png")
    print(f"{out}: {d.f.size} frecuencias, {d.voltage.shape[1]} fuentes, método {d.report['method']}"
          + (" (límites impuestos)" if d.report.get("enforce_limits") else ""))
    for e in d.performance:
        a = e["actual"]["AC_dB"]
        head = (f"  {e['f_Hz']:>7g} Hz  AC {a['p5']:5.1f} / {a['p50']:5.1f} / {a['p95']:5.1f} dB   "
                f"nivel {e['actual']['bright_rms_pa']['p50']:5.2f} Pa   ")
        if d.report.get("enforce_limits"):
            b = e["bounded"]
            print(head + f"filtro: Vmax {e['voltage_max_rms']:7.3g} V, x95 "
                  f"{1000 * e['excursion_peak_m']['p95_max_unit']:7.3g} mm"
                  + (f"   limitado ({b['binding']}); escalado sin límites: "
                     f"{b['baseline_scaled']['bright_rms_pa']['p50']:.2f} Pa" if b["active"] else ""))
        else:
            print(head + f"para el objetivo: {e['at_target']['gain_dB']:+5.1f} dB, "
                  f"Vmax {e['at_target']['voltage_max_rms']:7.3g} V, "
                  f"x95 {1000 * e['at_target']['excursion_p95_max_unit_m']:7.3g} mm")
    if "evaluation_banks" in d.report:
        print("  intervalo sobre σ (mismo filtro, mín.–máx. de la mediana sobre los bancos "
              + ", ".join(b["label"] for b in d.report["evaluation_banks"]) + "):")
        for e in d.performance:
            s = e["sigma_interval"]
            print(f"  {e['f_Hz']:>7g} Hz  AC {s['AC_dB_p50']['min']:5.1f} – {s['AC_dB_p50']['max']:5.1f} dB   "
                  f"error {s['err_all_p50']['min']:.3f} – {s['err_all_p50']['max']:.3f}   "
                  f"nivel {s['bright_rms_pa_p50']['min']:.2f} – {s['bright_rms_pa_p50']['max']:.2f} Pa   "
                  f"x95 {1000 * s['excursion_p95_max_unit_m']['min']:.3g} – "
                  f"{1000 * s['excursion_p95_max_unit_m']['max']:.3g} mm")
    for w in d.warnings:
        print(f"  ⚠ {w}")
    return d


def cli() -> None:
    """Punto de entrada de ``abf-design`` (no devuelve el diseño, para que el código de salida sea 0)."""
    main()


if __name__ == "__main__":
    cli()
