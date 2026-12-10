"""Animación del campo de presión del arreglo, de la radiación sin control al diseño final.

Recorre, con el mismo modelo y los mismos datos que el resto del repositorio, los pasos del
proyecto. Etapas (1 kHz salvo la de Xmax, que es a 125 Hz, y las de FIR, con un pulso de banda ancha):

1. Radiación sin control: misma tensión y fase en los 16 PC68-4 nominales.
2. Método original: pressure matching sin regularizar (pinv), fuentes nominales.
3. El mismo filtro con fuentes reales (banco σ_Bl = 30,6 %).
4. Tikhonov β = 10⁻³ con fuentes reales.
5. PM robusto con fuentes reales.
6. 125 Hz con Xmax = 2,0 mm impuesto (ficha técnica del fabricante).
7. El filtro robusto, diseñado con σ_Bl = 30,6 %, evaluado con σ_Bl = 30,6, 10, 5 y 2 %.
8. Filtros FIR publicados (examples/fir_pc68.json) sin ecualizar: un pulso de Ricker (pico en 800 Hz)
   atraviesa los 16 FIR y se propaga; campo en el tiempo, señal recibida y respuestas al impulso.
9. Los mismos FIR con la ecualización publicada (desde 200 Hz): nivel por tercio de octava y pulso recibido.

Modelo: pistones en pantalla infinita (y = 0), campo lejano de cada pistón, sin acoplamiento
mutuo (``propagation.baffled_piston``). La región a menos de 10·max(a, ka²/2) de una fuente queda
fuera de la validez del modelo y se dibuja en gris. Las fuentes reales son arreglos simulados del
banco (no medidos). Cada etapa con fuentes reales muestra UN arreglo de evaluación (40–119), el
de contraste más cercano a la mediana del PM robusto; las cifras del panel derecho son medianas
y percentiles 5–95 sobre los 80 arreglos de evaluación.

El campo se dibuja como presión instantánea Re{p·e^{jωt}}, normalizada al nivel RMS de la zona
brillante de esa etapa, en dos planos: el horizontal z = 0 (el de control) y el vertical que
es paralelo a la pantalla en y = 3,5 m (borde del dominio), donde se ve cómo se abre el haz en altura.

Uso: python experiments/animacion_campo.py [--still] → results/animacion/campo.mp4 y etapas.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.design import design_array  # noqa: E402
from acoustic_beamforming.geometry import beam_geometry  # noqa: E402
from acoustic_beamforming.metrics import acoustic_contrast_db  # noqa: E402
from acoustic_beamforming.propagation import baffled_piston  # noqa: E402
from acoustic_beamforming.solvers import (pressure_matching_pinv, pressure_matching_robust,  # noqa: E402
                                          pressure_matching_tikhonov)
from acoustic_beamforming.sources import load_source_bank  # noqa: E402

OUT = ROOT / "results" / "animacion"
BANKS = ROOT / "data" / "source_banks"
SIGMAS = ("020", "050", "100", "306")
SPACING, EST, EVAL = 0.089, slice(0, 40), slice(40, None)
XMAX = 0.002  # m, ficha técnica del PC68-4 (examples/diseno_pc68_xmax.json)
BEAM_DEG = 115.0


def _bright_rms(p, bright):
    return float(np.sqrt(np.mean(np.abs(p[bright]) ** 2)))


def _es(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def _sci(x):
    e = int(np.floor(np.log10(abs(x))))
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{_es(x / 10**e, 1)}·10{sup}"


def compute() -> dict:
    banks = {s: load_source_bank(BANKS / f"pc68_sigma_bl_{s}.npz") for s in SIGMAS}
    bank = banks["306"]
    air = bank.metadata["air"]
    c, rho, a = air["c"], air["rho"], bank.radius
    geo = beam_geometry(spacing=SPACING, beam_deg=BEAM_DEG)
    mu, var = bank.gain_statistics(EST)
    i1k, i125 = bank.freq_index(1000.0), bank.freq_index(125.0)
    xdesign = design_array(bank, geo, 1.0, "robust", n_estimation=40, limits={"xmax_m": XMAX}, enforce_limits=True)
    free = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    oracle = json.loads((ROOT / "results" / "robustez_oraculo.json").read_text(encoding="utf-8"))
    beta_oracle = oracle["oracle"]["pc68_sigma_bl_306"]["1000.0"]["tikhonov_oracle_beta"]
    x_free_125 = free["performance"][free["f_Hz"].index(125.0)]["at_target"]["excursion_p95_max_unit_m"]

    def H_at(f):
        return baffled_piston(geo.sources, geo.receivers, f, a, c=c, rho=rho)

    def stats(q, H, gains):
        P = (gains * q) @ H.T
        ac = [acoustic_contrast_db(p, geo.bright) for p in P]
        lv = [_bright_rms(p, geo.bright) for p in P]
        return {"AC_dB": {k: float(np.percentile(ac, v)) for k, v in (("p5", 5), ("p50", 50), ("p95", 95))},
                "bright_rms_pa_p50": float(np.median(lv))}

    def norm_1pa(q, f):
        """‖q‖ para el mismo nivel (1 Pa RMS) en la zona brillante con fuentes nominales."""
        return float(np.linalg.norm(q) / _bright_rms(H_at(f) @ q, geo.bright))

    def drive_db(q, f):
        """|q_i| re la señal uniforme (etapa 1) que da el mismo nivel en la zona brillante, en dB."""
        H = H_at(f)
        uni = np.ones_like(q)
        ref = np.abs(uni[0]) * _bright_rms(H @ q, geo.bright) / _bright_rms(H @ uni, geo.bright)
        return 20 * np.log10(np.abs(q) / ref), ref

    H1 = H_at(1000.0)
    G1 = bank.gains[EVAL][:, :, i1k]
    q_rob = pressure_matching_robust(H1, geo.target, mu[i1k], float(var[i1k]))
    ac_rob = np.array([acoustic_contrast_db(p, geo.bright) for p in (G1 * q_rob) @ H1.T])
    k_rep = int(np.argmin(np.abs(ac_rob - np.median(ac_rob))))  # arreglo de contraste más cercano a la mediana
    q_pinv = pressure_matching_pinv(H1, geo.target)
    q_tik = pressure_matching_tikhonov(H1, geo.target, 1e-3)
    q_uni = np.full(geo.sources.shape[0], 1.0 + 0j)
    ones = np.ones((1, geo.sources.shape[0]))
    g_shown = G1[k_rep]
    s1k = float(np.sqrt(var[i1k]))
    col = np.sum(np.abs(H1) ** 2, axis=0)
    beta_eq = float(var[i1k] * col.mean() / (abs(mu[i1k]) ** 2 * np.linalg.norm(H1, 2) ** 2))
    lam = c / 125.0
    length = float(np.ptp(geo.sources[:, 0]))
    st: list[dict] = []

    def add(key, title, f, q, gains_eval, gain_shown, beats, **extra):
        s_ = stats(q, H_at(f), gains_eval)
        d, _ = drive_db(q, f)
        st.append({"key": key, "title": title, "f_Hz": f, "q": q, "g": gain_shown, "gains_eval": gains_eval,
                   "q_norm_1pa": norm_1pa(q, f),
                   "drive_db": d, "nominal_only": gains_eval.shape[0] == 1, **s_, **extra})
        st[-1]["beats"] = beats(st[-1])

    add("normal", "1. Radiación sin control", 1000.0, q_uni, ones, ones[0], lambda e: [
        "Los 16 altavoces reciben la misma señal, con la misma fase.",
        ("Las ondas se suman en fase hacia el frente: el haz sale perpendicular a la pantalla (90°), "
        "no hacia la zona brillante (115°)."),
        f"La zona brillante recibe menos que el promedio de la zona oscura: contraste {_es(e['AC_dB']['p50'])} dB."])
    add("pinv_nominal", "2. Pressure matching: el método del código original", 1000.0, q_pinv, ones, ones[0], lambda e: [
        ("Se buscan las 16 señales q que hacen que la presión en los 37 receptores (p = H q) se parezca al objetivo: "
        "1 Pa en la zona brillante y 0 en la oscura (mínimos cuadrados, pinv)."),
        ("Para silenciar la zona oscura, altavoces vecinos trabajan casi en oposición de fase, con amplitudes hasta "
        f"{_es(e['drive_db'].max(), 0)} dB mayores que en la etapa 1: sus campos se cancelan entre sí."),
        f"Con altavoces idénticos la cancelación funciona: contraste {_es(e['AC_dB']['p50'])} dB."])
    add("pinv_real", "3. El mismo filtro con altavoces reales", 1000.0, q_pinv, G1, g_shown, lambda e: [
        ("Los altavoces reales no son idénticos (σ_Bl = 30,6 %): en el arreglo mostrado, la respuesta de cada unidad "
        f"respecto a la nominal va de {_es(np.abs(g_shown).min(), 2)} a {_es(np.abs(g_shown).max(), 2)} veces."),
        (f"H está muy mal condicionada (κ = {_sci(np.linalg.cond(H1))}): el resultado depende de restar señales enormes "
        "casi iguales, y cualquier error de ganancia deja sin cancelar una parte de ellas."),
        (f"Ese residuo domina: el nivel en la zona brillante es {_es(e['bright_rms_pa_p50'], 0)} Pa en vez de 1 Pa y "
        f"el contraste cae a {_es(e['AC_dB']['p50'])} dB (mediana de 80 arreglos).")])
    add("tikhonov_real", "4. Regularización de Tikhonov", 1000.0, q_tik, G1, g_shown, lambda e: [
        "Tikhonov añade al costo un término β‖q‖² que castiga las señales grandes (β = 10⁻³).",
        (f"Para el mismo nivel, las señales bajan {_es(20 * np.log10(norm_1pa(q_pinv, 1000.0) / norm_1pa(q_tik, 1000.0)), 0)} dB frente a pinv: "
        "un error de ganancia ahora deja un residuo pequeño frente al objetivo."),
        f"Contraste {_es(e['AC_dB']['p50'])} dB. Pero β se elige a mano, sin saber cuánto varían los altavoces."])
    add("robust_real", "5. Pressure matching robusto", 1000.0, q_rob, G1, g_shown, lambda e: [
        ("Minimiza el error promedio sobre la variabilidad de los altavoces: "
        "E‖H diag(g) q − p‖² = ‖μ H q − p‖² + s² Σ ‖hᵢ‖² |qᵢ|²."),
        (f"La regularización sale de la dispersión de las ganancias (s = {_es(100 * s1k, 0)} %, estimada en 40 arreglos "
        f"que no se usan para evaluar). Equivale a β ≈ {_es(beta_eq, 3)}, del mismo orden que el mejor β elegido "
        f"a posteriori ({_es(beta_oracle, 3)})."),
        (f"Señales más pequeñas y parejas: contraste {_es(e['AC_dB']['p50'])} dB "
        f"[p5 {_es(e['AC_dB']['p5'])}; p95 {_es(e['AC_dB']['p95'])}] sin ajustar ningún parámetro.")])
    G125 = bank.gains[EVAL][:, :, i125]
    qx = xdesign.q[i125]
    add("xmax_125", "6. Límite de excursión a 125 Hz", 125.0, qx, G125, G125[k_rep], lambda e: [
        (f"A 125 Hz la longitud de onda ({_es(lam)} m) es el doble de la longitud del arreglo ({_es(length)} m): "
        "para crear contraste, los conos deben moverse mucho."),
        (f"Sin límite, 1 Pa exigiría {_es(1000 * x_free_125)} mm de excursión pico; el PC68-4 admite Xmax = 2,0 mm "
        "(ficha técnica del fabricante)."),
        ("El diseño acota cada señal (|qᵢ| ≤ q_max) para que la excursión del percentil 95 no pase de Xmax: "
        f"nivel {_es(e['bright_rms_pa_p50'], 2)} Pa y contraste {_es(e['AC_dB']['p50'])} dB, "
        "dentro de lo que el altavoz puede dar.")],
        q_max_db=float(20 * np.log10(xdesign.performance[i125]["bounded"]["q_max_m3s"] / drive_db(qx, 125.0)[1])))
    for s in ("306", "100", "050", "020"):
        Gs = banks[s].gains[EVAL][:, :, i1k]
        sb = banks[s].metadata["sigma_rel"]["bl"]
        add(f"sigma_{s}", "7. Diseño final", 1000.0, q_rob, Gs, Gs[k_rep], lambda e, sb=sb: [
            "PM robusto diseñado con σ_Bl = 30,6 %, la mayor dispersión del barrido.",
            "Mismo filtro, sin rediseñar, con altavoces reales de σ_Bl = "
            + f"{100 * sb:g}".replace(".", ",") + f" %: contraste {_es(e['AC_dB']['p50'])} dB.",
            "Si los altavoces varían menos de lo supuesto, el arreglo rinde igual o mejor."], sigma_bl=sb)
    return {"geo": geo, "a": a, "c": c, "rho": rho, "stages": st, "k_rep": k_rep + EVAL.start,
            "beta_eq": beta_eq, "beta_oracle": beta_oracle}


FIR_CONFIG = ROOT / "examples" / "fir_pc68.json"
PULSE_FP = 800.0  # Hz, pico espectral del pulso de entrada (Ricker)
PULSE_T0 = 0.005  # s
DARK_DEG = 60.0  # receptor de la zona oscura que se muestra


def _ricker(t, fp=PULSE_FP, t0=PULSE_T0):
    a = (np.pi * fp * (t - t0)) ** 2
    return (1 - 2 * a) * np.exp(-a)


def compute_fir(r: dict) -> dict:
    """Pulso de banda ancha por los FIR publicados (examples/fir_pc68.json), sin y con ecualización.

    La respuesta en cada punto es Y(f) = S(f)·Σᵢ Hᵢ(f)·Vᵢ(f)·gᵢ(f)·U_nom(f)/vg, con V la respuesta del FIR
    (con sus retardos), g la ganancia de cada altavoz real y S el espectro del pulso; la señal en el tiempo
    se sintetiza con la FFT de 4096 puntos del diseño. Contraste del pulso: energía media en la zona
    brillante sobre la zona oscura. Error del pulso: ‖y − s(t − τa − τm)‖/‖s‖ en el receptor central de
    la zona brillante, donde s es el pulso de entrada (objetivo: 1 Pa por Pa de entrada).
    """
    from acoustic_beamforming.fir import acoustic_delay, fir_from_config, fir_response

    geo, a, c, rho = r["geo"], r["a"], r["c"], r["rho"]
    cfg = json.loads(FIR_CONFIG.read_text(encoding="utf-8"))
    cfg_no = json.loads(json.dumps(cfg))
    cfg_no["fir"]["eq_low_hz"] = None
    designs = {"fir": fir_from_config(cfg_no, FIR_CONFIG.parent), "fir_eq": fir_from_config(cfg, FIR_CONFIG.parent)}
    bank = load_source_bank(FIR_CONFIG.parent / cfg["bank"])
    fs = float(cfg["fir"]["fs"])
    n_fft = designs["fir"].report["fir"]["n_fft"]
    df = fs / n_fft
    f = bank.f
    kb = np.round(f / df).astype(int)
    t = np.arange(n_fft) / fs
    S = np.fft.rfft(_ricker(t))[kb]
    w = np.where((kb == 0) | (kb == n_fft // 2), 1.0, 2.0)
    tau = acoustic_delay(geo, c) + designs["fir"].spec.latency_s
    G = bank.gains[EVAL]  # [80, 16, n_f]
    k_eval = r["k_rep"] - EVAL.start
    Hr = np.stack([baffled_piston(geo.sources, geo.receivers, fi, a, c=c, rho=rho) for fi in f])  # [n_f, 37, 16]
    th = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
    ib = int(np.flatnonzero(geo.bright)[np.argmin(np.abs(th[geo.bright] - BEAM_DEG))])
    idk = int(np.argmin(np.abs(th - DARK_DEG)))
    Yt = S * np.exp(-2j * np.pi * f * tau)  # objetivo en el receptor central
    (X, _, hz), (V3, vt) = _grids()
    pts = np.vstack([hz, vt])
    near = np.min(np.linalg.norm(pts[:, None] - geo.sources[None], axis=-1), axis=1) < 10 * a
    out = {}
    for key, d in designs.items():
        V = fir_response(d.h, f, fs)  # [n_f, 16] V por Pa, con los retardos del FIR y de la propagación
        Q = V * bank.u_nominal[:, None] / bank.vg  # m³/s por Pa, altavoz nominal
        Yrec = S[None, :, None] * np.einsum("frs,asf,fs->afr", Hr, G, Q)  # [80, n_f, 37]
        E = np.einsum("f,afr->ar", w, np.abs(Yrec) ** 2)
        ac = 10 * np.log10(E[:, geo.bright].mean(axis=1) / E[:, geo.dark].mean(axis=1))
        err = np.sqrt((w * np.abs(Yrec[:, :, ib] - Yt) ** 2).sum(axis=1) / (w * np.abs(Yt) ** 2).sum())

        def synth(spec_bins):
            full = np.zeros(n_fft // 2 + 1, complex)
            full[kb] = spec_bins
            return np.fft.irfft(full, n_fft)

        rec_t = {"bright": synth(Yrec[k_eval, :, ib]), "dark": synth(Yrec[k_eval, :, idk]), "target": synth(Yt)}
        qa = Q * G[k_eval].T  # [n_f, 16], altavoces del arreglo mostrado
        P = np.empty((f.size, pts.shape[0]), np.complex64)
        for i, fi in enumerate(f):
            P[i] = (baffled_piston(geo.sources, pts, fi, a, c=c, rho=rho) @ qa[i]) * S[i]
        tb = d.report["third_octaves"]
        out[key] = {"P": P, "rec_t": rec_t, "h": d.h, "AC_dB": {k: float(np.percentile(ac, v)) for k, v in
                                                               (("p5", 5), ("p50", 50), ("p95", 95))},
                    "pulse_err_p50": float(np.median(err)), "report": d.report,
                    "level_third": [(b["fc_Hz"], b["bright_rms_pa"]["p50"]) for b in tb]}
    return {"f": f, "kb": kb, "w": w, "n_fft": n_fft, "fs": fs, "tau": tau, "t": t, "near": near,
            "shape_h": X.shape, "shape_v": V3.shape[:2], "n_h": hz.shape[0], "designs": out, "ib": ib, "idk": idk,
            "latency_s": designs["fir"].spec.latency_s, "tau_a": acoustic_delay(geo, c)}


def add_time_stages(r: dict, fr: dict) -> None:
    """Etapas 8 (FIR) y 9 (ecualización), con las cifras del pulso y de los reportes de los FIR."""
    no, eq = fr["designs"]["fir"], fr["designs"]["fir_eq"]
    lv_no = dict(no["level_third"])
    lv_eq = {f: v for f, v in eq["level_third"] if 200 <= f <= 4000}
    f_max = max(lv_no, key=lv_no.get)
    pk_no = float(np.abs(no["rec_t"]["bright"]).max())
    mi_no, mi_eq = no["report"]["max_input"]["pa"], eq["report"]["max_input"]["pa"]
    d_ac = no["report"]["check_summary"]["max_abs_dAC_dB"]
    d_eq = max(abs(x["fir"]["AC_dB"]["p50"] - y["fir"]["AC_dB"]["p50"])
               for x, y in zip(eq["report"]["check"], no["report"]["check"]))  # efecto de la ecualización
    base = {"kind": "time", "f_Hz": None, "nominal_only": False}
    r["stages"].append({**base, "key": "fir", "title": "8. Filtros FIR: el diseño en el tiempo", "AC_dB": no["AC_dB"],
                        "pulse_err_p50": no["pulse_err_p50"], "fir_max_abs_dAC_dB": d_ac, "beats": [
        ("Hasta aquí, cada filtro era un número complejo por frecuencia. Un procesador de audio necesita un filtro en "
        "el tiempo por altavoz: FIR de 2048 coeficientes a 48 kHz (21,3 ms de latencia), obtenido por muestreo en "
        "frecuencia del diseño robusto con Xmax."),
        (f"Entra un pulso de banda ancha (pico espectral en {PULSE_FP:g} Hz). Cada altavoz lo filtra con su propio FIR "
        "(panel), con retardos y formas distintas; sumados en el aire, dirigen el pulso hacia 115°."),
        (f"El FIR reproduce el diseño ideal: el contraste cambia como máximo {_es(d_ac, 2)} dB en los 16 tercios de "
        f"octava. Contraste del pulso: {_es(no['AC_dB']['p50'])} dB [p5 {_es(no['AC_dB']['p5'])}; "
        f"p95 {_es(no['AC_dB']['p95'])}].")]})
    r["stages"].append({**base, "key": "fir_eq", "title": "9. Ecualización", "AC_dB": eq["AC_dB"],
                        "pulse_err_p50": eq["pulse_err_p50"], "level_third_no_eq": no["level_third"],
                        "level_third_eq": eq["level_third"], "max_input_pa": {"fir": mi_no, "fir_eq": mi_eq},
                        "eq_max_boost_dB": eq["report"]["eq"]["max_boost_dB"], "eq_max_abs_dAC_dB": d_eq, "beats": [
        (f"Sin ecualizar, el nivel en la zona brillante va de {_es(lv_no[125], 2)} Pa a 125 Hz a "
        f"{_es(lv_no[f_max], 2)} Pa a {_es(f_max / 1000)} kHz por cada Pa de entrada: en el arreglo mostrado el pulso "
        f"llega con {_es(pk_no, 2)} Pa de pico, y el error mediano frente al de entrada es del "
        f"{_es(100 * no['pulse_err_p50'], 0)} %."),
        ("La ecualización multiplica los 16 filtros por la misma ganancia E(f), hasta "
        f"+{_es(eq['report']['eq']['max_boost_dB'])} dB desde 200 Hz: en cada frecuencia el contraste no cambia "
        f"(≤ {_es(max(d_eq, 0.01), 2)} dB en los 16 tercios de octava), solo el nivel."),
        (f"Nivel de {_es(min(lv_eq.values()), 2)} a {_es(max(lv_eq.values()), 2)} Pa entre 200 Hz y 4 kHz; el error "
        f"del pulso baja al {_es(100 * eq['pulse_err_p50'], 0)} %. El contraste del pulso pasa a "
        f"{_es(eq['AC_dB']['p50'])} dB porque los graves reforzados tienen menos contraste, y la entrada máxima "
        f"antes de Xmax baja de {_es(mi_no, 2)} a {_es(mi_eq, 2)} Pa.")]})


def snapshots(fr: dict, key: str, times) -> tuple[np.ndarray, np.ndarray]:
    """Presión en los dos planos en los instantes dados [Pa por Pa de entrada]."""
    P = fr["designs"][key]["P"]
    # y(t) = (1/N)·Σ_k w_k·Re{Y_k e^{j2πk·fs·t/N}}, la misma síntesis que irfft para bins sin DC ni Nyquist
    E = np.exp(2j * np.pi * np.outer(fr["kb"], times) * fr["fs"] / fr["n_fft"]) * fr["w"][:, None]
    vals = np.real(P.T @ E) / fr["n_fft"]  # [n_pts, n_t]
    vals[fr["near"]] = np.nan
    nh = fr["n_h"]
    return (vals[:nh].T.reshape(len(times), *fr["shape_h"]), vals[nh:].T.reshape(len(times), *fr["shape_v"]))

INK, MUTED, GRID = "#333333", "#666666", "#e6e6e6"
NEAR_GRAY = "#d9d9d9"
LIM = 2.0  # escala de color: ±2 veces el nivel RMS de la zona brillante (se satura por fuera)
SHORT = {"normal": "Sin control", "pinv_nominal": "pinv, nominales", "pinv_real": "pinv, reales",
         "tikhonov_real": "Tikhonov, reales", "robust_real": "Robusto, reales", "xmax_125": "Xmax (125 Hz)",
         "sigma": "Robusto, σ_Bl 2–30,6 %", "fir": "FIR, pulso", "fir_eq": "FIR + ecualización, pulso"}


def _grids(L=3.5, dx=0.04):
    x = np.arange(-L, L + 1e-9, dx)
    y = np.arange(0, L + 1e-9, dx)
    X, Y = np.meshgrid(x, y)
    hz = np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])
    z = np.arange(-L / 2, L / 2 + 1e-9, dx)
    XV, ZV = np.meshgrid(x, z)
    V3 = np.stack([XV, np.full_like(XV, L), ZV], axis=-1)  # plano vertical paralelo a la pantalla, y = L
    return (X, Y, hz), (V3, V3.reshape(-1, 3))


def fields(r: dict) -> list[dict]:
    """Campo complejo normalizado por etapa en los dos planos y en el semicírculo de receptores."""
    geo, a, c, rho = r["geo"], r["a"], r["c"], r["rho"]
    (X, Y, hz), (V3, vt) = _grids()
    out = []
    for st in r["stages"]:
        if st.get("kind") == "time":
            out.append(None)
            continue
        f = st["f_Hz"]
        k = 2 * np.pi * f / c
        rmin = 10 * max(a, k * a**2 / 2)
        qa = st["g"] * st["q"]
        Hr = baffled_piston(geo.sources, geo.receivers, f, a, c=c, rho=rho)
        pr = Hr @ qa
        ref = _bright_rms(pr, geo.bright)
        planes = []
        for pts, shape in ((hz, X.shape), (vt, V3.shape[:2])):
            p = (baffled_piston(geo.sources, pts, f, a, c=c, rho=rho) @ qa) / ref
            near = np.min(np.linalg.norm(pts[:, None] - geo.sources[None], axis=-1), axis=1) < rmin
            p[near] = np.nan
            planes.append(p.reshape(shape))
        out.append({"h": planes[0], "v": planes[1], "rec_db": 20 * np.log10(np.abs(pr) / ref), "rmin": rmin})
    return out, (X, Y), V3


def _band_db(r, st):
    """Percentiles 5–95 de |p| en cada receptor (re nivel de la zona brillante de cada arreglo)."""
    geo = r["geo"]
    if st["nominal_only"] or st.get("kind") == "time":
        return None
    H = baffled_piston(geo.sources, geo.receivers, st["f_Hz"], r["a"], c=r["c"], rho=r["rho"])
    P = (st["gains_eval"] * st["q"]) @ H.T
    ref = np.sqrt(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1, keepdims=True))
    d = 20 * np.log10(np.abs(P) / ref)
    return np.percentile(d, 5, axis=0), np.percentile(d, 95, axis=0)


def _wrap(text: str, width: int) -> str:
    import textwrap
    return "\n".join(textwrap.wrap(text, width))


def render(r: dict, out: Path, fps: int = 15, period_frames: int = 15, stage_s: float = 11.0,
           sigma_s: float = 4.0, still: bool = False) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import animation
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("div", ["#1b4f8f", "#257de0", "#efefef", "#ec4647", "#9e2223"])
    flds, (X, Y), V3 = fields(r)
    geo = r["geo"]
    theta = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
    bands = [_band_db(r, st) for st in r["stages"]]
    stages = r["stages"]
    # secuencia: (etapa, fase, segundos desde el inicio de la etapa); portada = -1, cierre = -2
    seq = [(-1, 0.0, j / fps) for j in range(int(7 * fps))]
    fr = r.get("fir")
    time_s = stage_s + 1.0
    n_t = int(time_s * fps)
    snaps = {}
    if fr is not None:  # instantes del campo del pulso: desde que sale del arreglo hasta pasar el borde del dominio
        t_snap = PULSE_T0 + fr["latency_s"] + np.linspace(-0.0015, 0.0115, n_t)
        for st in stages:
            if st.get("kind") == "time":
                snaps[st["key"]] = snapshots(fr, st["key"], t_snap)
    for i, st in enumerate(stages):
        if st.get("kind") == "time":
            seq += [(i, j, j / fps) for j in range(n_t)]
            continue
        dur = sigma_s if st["key"].startswith("sigma") and st["key"] != "sigma_306" else stage_s
        seq += [(i, 2 * np.pi * j / period_frames, j / fps) for j in range(int(dur * fps))]
    seq += [(-2, 0.0, j / fps) for j in range(int(9 * fps))]
    if still:
        seq = [(i, (int(0.62 * n_t) if st.get("kind") == "time" else 0.6), 99.0) for i, st in enumerate(stages)]
        seq += [(-1, 0, 0), (-2, 0, 0)]

    fig = plt.figure(figsize=(16, 9), dpi=100)
    ax3 = fig.add_axes([-0.02, 0.05, 0.62, 0.70], projection="3d", computed_zorder=False)
    axr = fig.add_axes([0.655, 0.585, 0.32, 0.16])
    axq = fig.add_axes([0.655, 0.35, 0.32, 0.135])
    axb = fig.add_axes([0.765, 0.07, 0.21, 0.175])
    t_title = fig.text(0.03, 0.965, "", fontsize=19, color=INK, weight="bold", va="top")
    t_beats = [fig.text(0.03, 0.915 - 0.043 * k, "", fontsize=12, color=INK, va="top", linespacing=1.25)
               for k in range(3)]
    t_foot = fig.text(0.03, 0.012, "Simulación con el modelo del proyecto: pistones en pantalla infinita (y = 0), "
                      "campo lejano de cada pistón, sin acoplamiento mutuo; altavoces reales = arreglos simulados. "
                      "Gris: a menos de 10·max(a, ka²/2) de una fuente, fuera de la validez del modelo.",
                      fontsize=8.5, color=MUTED)
    norm = plt.Normalize(-LIM, LIM)
    norm_t = plt.Normalize(-1.0, 1.0)  # etapas en el tiempo: Pa por Pa de entrada (el objetivo tiene pico 1)
    cax = fig.add_axes([0.035, 0.09, 0.011, 0.22])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=cax)
    CB_LABEL = ("Presión instantánea /\nnivel RMS zona brillante", "Presión instantánea\n[Pa por Pa de entrada]")
    cb.set_label(CB_LABEL[0], fontsize=8.5, color=MUTED)
    cb.ax.tick_params(labelsize=8, colors=MUTED)
    card = fig.text(0.5, 0.47, "", ha="center", va="center", fontsize=15, color=INK, linespacing=1.7)
    card_t = fig.text(0.5, 0.66, "", ha="center", va="center", fontsize=22, color=INK, weight="bold")
    vis_axes = [ax3, axr, axq, axb, cax]

    def style(ax):
        ax.tick_params(labelsize=8, colors=MUTED)
        ax.grid(True, color=GRID, lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    def draw_bars(upto: int):
        axb.clear()
        rows, keys = [], []
        for st in stages[:upto + 1]:
            key = "sigma" if st["key"].startswith("sigma") else st["key"]
            if key in keys:
                continue
            keys.append(key)
            if key == "sigma":
                v = [x["AC_dB"]["p50"] for x in stages[:upto + 1] if x["key"].startswith("sigma")]
                rows.append((SHORT[key], min(v), max(v), None, None))
            else:
                a_ = st["AC_dB"]
                rows.append((SHORT[key], a_["p50"], a_["p50"], None if st["nominal_only"] else a_["p5"],
                             None if st["nominal_only"] else a_["p95"]))
        n = len(SHORT)
        for j, (lab, lo, hi, p5, p95) in enumerate(rows):
            yy = n - 1 - j
            cur = j == len(rows) - 1
            col = "#257de0" if cur else "#b3b3b3"
            if hi - lo > 0.05:
                axb.barh(yy, hi - lo, left=lo, height=0.6, color=col)
                axb.text(hi + 0.6, yy, f"{_es(lo)}–{_es(hi)}", va="center", fontsize=8, color=INK)
            else:
                axb.plot([0, lo], [yy, yy], color=col, lw=5, solid_capstyle="butt")
                if p5 is not None:
                    axb.plot([p5, p95], [yy, yy], color=INK, lw=1)
                axb.text(max(lo, p95 if p95 is not None else lo, 0) + 0.6, yy, _es(lo), va="center", fontsize=8,
                         color=INK)
            axb.text(-9.5, yy, lab, va="center", ha="right", fontsize=8.5, color=INK if cur else MUTED)
        axb.axvline(0, color=MUTED, lw=0.8)
        axb.set_xlim(-9, 27)
        axb.set_ylim(-0.6, n - 0.4)
        axb.set_yticks([])
        axb.set_xlabel("Contraste, mediana [dB] (línea fina: p5–p95)", fontsize=8.5, color=MUTED)
        axb.tick_params(labelsize=8, colors=MUTED)
        for sp in ("top", "right", "left"):
            axb.spines[sp].set_visible(False)
        axb.set_title("Contraste por etapa (1 kHz; Xmax: 125 Hz; FIR: pulso)", fontsize=9.5, color=INK, loc="left")

    def draw_receivers(i):
        axr.clear()
        b = bands[i]
        if b is not None:
            axr.fill_between(theta, np.maximum(b[0], -45), np.minimum(b[1], 15), color="#257de0", alpha=0.18, lw=0,
                             label="p5–p95, 80 arreglos")
        axr.plot(theta, np.clip(flds[i]["rec_db"], -45, 15), color="#257de0", lw=2, marker="o", ms=2.5,
                 label="arreglo mostrado" if b is not None else "altavoces nominales")
        bt = theta[geo.bright]
        axr.axvspan(bt.min() - 2.5, bt.max() + 2.5, color="#00b894", alpha=0.15, lw=0)
        axr.text(bt.mean(), 13, "zona brillante", ha="center", va="top", fontsize=7.5, color=INK)
        axr.set_xlim(180, 0)
        axr.set_ylim(-45, 15)
        axr.set_xticks([180, 150, 115, 90, 60, 30, 0])
        axr.set_xlabel("Ángulo del receptor en el semicírculo de 3 m [°]", fontsize=8.5, color=MUTED)
        axr.set_ylabel("|p| re zona brillante [dB]", fontsize=8.5, color=MUTED)
        style(axr)
        axr.legend(frameon=False, fontsize=7.5, loc="lower left")
        axr.set_title("Nivel en los receptores", fontsize=9.5, color=INK, loc="left")

    def draw_drive(i, ph):
        axq.clear()
        st = stages[i]
        d = st["drive_db"]
        idx = np.arange(1, d.size + 1)
        z = st["q"] * np.exp(1j * ph)
        colors = cmap(norm(LIM * np.real(z) / np.abs(z)))
        axq.bar(idx, d + 40, bottom=-40, width=0.75, color=colors)
        axq.axhline(0, color=INK, lw=1, ls="--")
        axq.text(16.55, -1.5, "etapa 1", fontsize=7.5, color=INK, ha="right", va="top")
        if "q_max_db" in st:
            axq.axhline(st["q_max_db"], color="#9e2223", lw=1.2)
            axq.text(0.5, st["q_max_db"] + 1.5, "cota por Xmax", fontsize=7.5, color="#9e2223", va="bottom")
        axq.set_xlim(0.4, 16.6)
        axq.set_ylim(-30, 80)
        axq.set_xticks([1, 4, 8, 12, 16])
        axq.set_xlabel("Altavoz", fontsize=8.5, color=MUTED)
        axq.set_ylabel("Amplitud [dB]", fontsize=8.5, color=MUTED)
        style(axq)
        axq.set_title("Señal de cada altavoz, re etapa 1 al mismo nivel (color: fase instantánea)", fontsize=9.5,
                      color=INK, loc="left")

    def draw_field(i, ph):
        ax3.clear()
        st = stages[i]
        if st.get("kind") == "time":
            ph_, pv = snaps[st["key"]][0][ph], snaps[st["key"]][1][ph]
            nrm, lim = norm_t, 1.0
        else:
            F = flds[i]
            e = np.exp(1j * ph)
            ph_, pv = np.real(F["h"] * e), np.real(F["v"] * e)
            nrm, lim = norm, LIM
        iz = np.searchsorted(V3[:, 0, 2], 0.0)  # mitad inferior del plano vertical, horizontal, mitad superior
        for zo, part in enumerate(((pv[:iz + 1], V3[:iz + 1]), None, (pv[iz:], V3[iz:]))):
            if part is None:
                Z, XX, YY, ZZ = ph_, X, Y, np.zeros_like(X)
            else:
                Z, P3 = part
                XX, YY, ZZ = P3[..., 0], P3[..., 1], P3[..., 2]
            fc = cmap(nrm(np.clip(Z, -lim, lim)))
            fc[np.isnan(Z)] = matplotlib.colors.to_rgba(NEAR_GRAY)
            ax3.plot_surface(XX, YY, ZZ, facecolors=fc, rstride=1, cstride=1, linewidth=0, antialiased=False,
                             shade=False, zorder=zo + 1)
        src, rec = geo.sources, geo.receivers
        ax3.scatter(src[:, 0], src[:, 1], src[:, 2] + 0.02, color=INK, s=6, depthshade=False, zorder=5)
        ax3.plot(rec[:, 0], rec[:, 1], rec[:, 2] + 0.02, color=INK, lw=1, zorder=5)
        rb = rec[geo.bright]
        ax3.scatter(rb[:, 0], rb[:, 1], rb[:, 2] + 0.03, color="#00b894", s=40, depthshade=False, edgecolors=INK,
                    linewidths=0.6, zorder=6)
        ub = np.array([np.cos(np.deg2rad(BEAM_DEG)), np.sin(np.deg2rad(BEAM_DEG))])
        ax3.plot([0, 3.4 * ub[0]], [0, 3.4 * ub[1]], [0.02, 0.02], color=INK, lw=1, ls="--", zorder=5)
        ax3.text(3.3 * ub[0] - 0.2, 3.3 * ub[1], 0.15, "115°", fontsize=8, color=INK, zorder=7)
        ax3.plot([-3.5, 3.5, 3.5, -3.5, -3.5], [0] * 5, [-1.75, -1.75, 1.75, 1.75, -1.75], color=MUTED, lw=0.8,
                 zorder=0)
        ax3.text(-3.4, 0, 1.85, "pantalla (y = 0)", fontsize=8, color=MUTED)
        ax3.set_xlim(-3.5, 3.5)
        ax3.set_ylim(0, 3.5)
        ax3.set_zlim(-1.75, 1.75)
        ax3.set_box_aspect((7, 3.5, 3.5))
        ax3.view_init(elev=28, azim=-62)
        for lab, fn in (("x [m]", ax3.set_xlabel), ("y [m]", ax3.set_ylabel), ("z [m]", ax3.set_zlabel)):
            fn(lab, fontsize=9, color=MUTED)
        ax3.tick_params(labelsize=7, colors=MUTED)
        for pane in (ax3.xaxis.pane, ax3.yaxis.pane, ax3.zaxis.pane):
            pane.set_facecolor((1, 1, 1, 0))
            pane.set_edgecolor(GRID)

    cursor: list = []

    def time_axes(ax, series, title):
        tt = 1000 * fr["t"]
        t_arr = 1000 * (PULSE_T0 + fr["tau"])
        for y, col, lw, ls, lab in series:
            ax.plot(tt, y, color=col, lw=lw, ls=ls, label=lab)
        ax.set_xlim(t_arr - 4, t_arr + 5)
        ax.set_ylim(-1.25, 1.25)
        ax.set_xlabel("Tiempo desde la entrada del pulso [ms]", fontsize=8.5, color=MUTED)
        ax.set_ylabel("Presión [Pa por Pa]", fontsize=8.5, color=MUTED)
        style(ax)
        ax.legend(frameon=False, fontsize=7.5, loc="lower left")
        ax.set_title(title, fontsize=9.5, color=INK, loc="left")
        cursor.append(ax.axvline(np.nan, color="#00b894", lw=1.5))

    def draw_time_panels(i):
        st = stages[i]
        axr.clear()
        axq.clear()
        cursor.clear()
        d_no, d_eq = fr["designs"]["fir"]["rec_t"], fr["designs"]["fir_eq"]["rec_t"]
        if st["key"] == "fir":
            time_axes(axr, [(d_no["target"], INK, 1, "--", "pulso de entrada retrasado (objetivo)"),
                            (d_no["bright"], "#257de0", 1.8, "-", "zona brillante (115°)"),
                            (d_no["dark"], "#999999", 1.2, "-", f"zona oscura ({DARK_DEG:g}°)")],
                      "Señal recibida a 3 m (arreglo mostrado); verde: instante del campo")
            h = fr["designs"]["fir"]["h"]
            tms = 1000 * np.arange(h.shape[0]) / fr["fs"]
            e = np.cumsum((h ** 2).sum(axis=1))
            e /= e[-1]
            t0, t1 = tms[np.searchsorted(e, 0.005)], tms[np.searchsorted(e, 0.995)]
            m = (tms >= t0) & (tms <= t1)
            vmax = np.abs(h).max()
            axq.imshow(h[m].T, aspect="auto", origin="lower", extent=(tms[m][0], tms[m][-1], 0.5, 16.5), cmap=cmap,
                       vmin=-vmax, vmax=vmax, interpolation="nearest")
            axq.axvline(1000 * fr["latency_s"], color=INK, lw=0.8, ls="--")
            axq.set_xlabel("Tiempo [ms] (línea: latencia de 21,3 ms)", fontsize=8.5, color=MUTED)
            axq.set_ylabel("Altavoz", fontsize=8.5, color=MUTED)
            axq.set_yticks([1, 4, 8, 12, 16])
            axq.tick_params(labelsize=8, colors=MUTED)
            axq.set_title("Respuesta al impulso de cada FIR (99 % de la energía; color: signo y amplitud)",
                          fontsize=9.5, color=INK, loc="left")
        else:
            lno, leq = np.array(st["level_third_no_eq"]), np.array(st["level_third_eq"])
            axr.semilogx(lno[:, 0], lno[:, 1], color="#999999", lw=1.8, marker="o", ms=3, label="sin ecualizar")
            axr.semilogx(leq[:, 0], leq[:, 1], color="#257de0", lw=2, marker="o", ms=3, label="con ecualización")
            axr.axhline(1.0, color=INK, lw=1, ls="--", label="objetivo: 1 Pa por Pa")
            axr.axvline(200, color=MUTED, lw=1, ls=":")
            axr.text(205, 0.08, "inicio de la ecualización", fontsize=7.5, color=MUTED)
            ticks = [125, 250, 500, 1000, 2000, 4000]
            axr.set_xticks(ticks)
            axr.set_xticklabels(["125", "250", "500", "1k", "2k", "4k"])
            axr.minorticks_off()
            axr.set_ylim(0, 1.2)
            axr.set_xlabel("Frecuencia, tercios de octava [Hz]", fontsize=8.5, color=MUTED)
            axr.set_ylabel("Nivel, mediana [Pa]", fontsize=8.5, color=MUTED)
            style(axr)
            axr.legend(frameon=False, fontsize=7.5, loc="lower right")
            axr.set_title("Nivel en la zona brillante (80 arreglos)", fontsize=9.5, color=INK, loc="left")
            time_axes(axq, [(d_eq["target"], INK, 1, "--", "pulso de entrada retrasado (objetivo)"),
                            (d_no["bright"], "#999999", 1.4, "-", "sin ecualizar"),
                            (d_eq["bright"], "#257de0", 1.8, "-", "con ecualización")],
                      "Pulso recibido en la zona brillante (arreglo mostrado)")

    rob = next(x for x in stages if x["key"] == "robust_real")
    pin = next(x for x in stages if x["key"] == "pinv_real")
    tik = next(x for x in stages if x["key"] == "tikhonov_real")
    sig = [x["AC_dB"]["p50"] for x in stages if x["key"].startswith("sigma")]
    intro = ("Arreglo de 16 altavoces Dayton PC68-4 (separación 8,9 cm) y 37 receptores virtuales a 3 m",
             ["Objetivo: 1 Pa en la zona brillante (115°) y silencio en el resto del semicírculo (zona oscura).",
              "Medida de éxito: el contraste acústico, nivel en la zona brillante frente a la zona oscura [dB].",
              "Se recorre el proyecto paso a paso: qué cambia en cada etapa y por qué mejora."])
    outro = ("Resumen: de 0,1 a 15,5 dB con altavoces reales (1 kHz)".replace("0,1", _es(pin["AC_dB"]["p50"]))
             .replace("15,5", _es(rob["AC_dB"]["p50"])),
             [(f"Método original {_es(pin['AC_dB']['p50'])} dB  →  Tikhonov {_es(tik['AC_dB']['p50'])} dB  →  "
              f"PM robusto {_es(rob['AC_dB']['p50'])} dB"),
              ("La mejora viene de pedir menos a los altavoces: señales "
              f"{_es(20 * np.log10(pin['q_norm_1pa'] / rob['q_norm_1pa']), 0)} dB más pequeñas que con el método "
              "original para el mismo nivel,"),
              "con una regularización que sale de cuánto varían los altavoces, no de un parámetro elegido a mano.",
              "A 125 Hz, el diseño respeta el Xmax del altavoz (2,0 mm).",
              *([(f"Con filtros FIR y ecualización, la zona brillante recibe el pulso de entrada con un error del "
                 f"{_es(100 * fr['designs']['fir_eq']['pulse_err_p50'], 0)} % (sin ecualizar, "
                 f"{_es(100 * fr['designs']['fir']['pulse_err_p50'], 0)} %).")] if fr is not None else []),
              (f"Diseñado para σ_Bl = 30,6 %, rinde igual o mejor con altavoces más parejos: {_es(min(sig))}–"
              f"{_es(max(sig))} dB.")])
    state = {"stage": None, "beats": -1}

    def frame(k):
        i, ph, t = seq[k]
        if i < 0:
            for a_ in vis_axes:
                a_.set_visible(False)
            t_foot.set_visible(i == -2)
            t_title.set_text("")
            for tb in t_beats:
                tb.set_text("")
            head, lines = intro if i == -1 else outro
            shown = len(lines) if still else min(len(lines), 1 + int(t / 1.3))
            card_t.set_text(head)
            card.set_text("\n".join(lines[:shown]))
            state["stage"] = None
            return []
        card.set_text("")
        card_t.set_text("")
        for a_ in vis_axes:
            a_.set_visible(True)
        t_foot.set_visible(True)
        st = stages[i]
        is_t = st.get("kind") == "time"
        if state["stage"] != i:
            t_title.set_text(st["title"] + ("   ·   pulso de banda ancha" if is_t else f"   ·   {st['f_Hz']:g} Hz"))
            if is_t:
                draw_time_panels(i)
            else:
                draw_receivers(i)
            sm.set_norm(norm_t if is_t else norm)
            cb.update_normal(sm)
            cb.set_label(CB_LABEL[1 if is_t else 0], fontsize=8.5, color=MUTED)
            cb.ax.tick_params(labelsize=8, colors=MUTED)
            draw_bars(i)
            state["stage"], state["beats"] = i, -1
        sub = st["key"].startswith("sigma") and st["key"] != "sigma_306"
        nb = 3 if (still or sub) else min(3, 1 + int(t / 3.0))  # un texto nuevo cada 3 s
        if nb != state["beats"]:
            for kk, tb in enumerate(t_beats):
                tb.set_text(_wrap(st["beats"][kk], 178) if kk < nb else "")
                tb.set_color(INK if kk == nb - 1 else MUTED)
            y = 0.915
            for tb in t_beats:  # apila los textos según sus líneas
                tb.set_y(y)
                y -= 0.024 * (tb.get_text().count("\n") + 1) + 0.012
            state["beats"] = nb
        draw_field(i, ph)
        if is_t:
            for ln in cursor:
                ln.set_xdata([1000 * t_snap[ph]] * 2)
        else:
            draw_drive(i, ph)
        return []

    if still:
        out.mkdir(parents=True, exist_ok=True)
        names = [f"etapa_{k + 1}" for k in range(len(stages))] + ["portada", "cierre"]
        for k in range(len(seq)):
            frame(k)
            fig.savefig(out / f"{names[k]}.png", dpi=100)
        plt.close(fig)
        return out
    anim = animation.FuncAnimation(fig, frame, frames=len(seq), blit=False)
    out.parent.mkdir(parents=True, exist_ok=True)
    anim.save(out, writer=animation.FFMpegWriter(fps=fps, codec="libx264", extra_args=[
        "-crf", "30", "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart"]))
    plt.close(fig)
    return out


def summary(r: dict) -> dict:
    return {"k_rep": r["k_rep"], "stages": [
        {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in st.items()
         if k not in ("q", "g", "gains_eval")} for st in r["stages"]],
        "fir": {k: {"AC_dB": d["AC_dB"], "pulse_err_p50": d["pulse_err_p50"]} for k, d in r["fir"]["designs"].items()}
        if "fir" in r else None,
        "beta_equivalente_robusto": r["beta_eq"], "beta_oraculo": r["beta_oracle"]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--still", action="store_true", help="solo un PNG por etapa")
    args = ap.parse_args()
    r = compute()
    r["fir"] = compute_fir(r)
    add_time_stages(r, r["fir"])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "etapas.json").write_text(json.dumps(summary(r), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for s in r["stages"]:
        if s.get("kind") == "time":
            print(f"{s['key']:14s}  pulso  AC p50 {s['AC_dB']['p50']:6.2f}  error del pulso {s['pulse_err_p50']:.3f}")
        else:
            print(f"{s['key']:14s} {s['f_Hz']:6g} Hz  AC p50 {s['AC_dB']['p50']:6.2f}  "
                  f"nivel p50 {s['bright_rms_pa_p50']:.3g} Pa")
    print(render(r, OUT if args.still else OUT / "campo.mp4", still=args.still))
