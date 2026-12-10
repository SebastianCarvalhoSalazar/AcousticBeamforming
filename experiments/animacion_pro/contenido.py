"""Texto y cifras de cada etapa, armados desde los resultados (nada se escribe a mano).

Regla editorial: una idea por frase, como máximo 15 palabras y dos frases por etapa; las ecuaciones y los
parámetros van en un rótulo secundario (mathtext). Las cifras salen de ``datos.cargar()`` y, por debajo, de los
JSON publicados en results/ (el test tests/test_animacion_pro.py lo comprueba).
"""

from __future__ import annotations

import numpy as np

import datos

es = datos.ac._es


def _db(x, nd=1):
    return f"{es(x, nd)} dB"


def _sci_tex(x):
    m, e = f"{x:.2e}".split("e")
    return rf"{m.replace('.', '{,}')}\cdot 10^{{{int(e)}}}"


def etapas(r: dict) -> dict:
    """Diccionario clave → contenido en pantalla de cada etapa, más 'portada' y 'resumen'."""
    st = {s["key"]: s for s in r["stages"]}
    rob, pin, pnom, tik, x125 = (st[k] for k in ("robust_real", "pinv_real", "pinv_nominal", "tikhonov_real",
                                                  "xmax_125"))
    fir, feq = st["fir"], st["fir_eq"]
    sig = [st[f"sigma_{s}"] for s in ("306", "100", "050", "020")]
    g = np.abs(pin["g"])
    H1 = datos.baffled_piston(r["geo"].sources, r["geo"].receivers, 1000.0, r["a"], c=r["c"], rho=r["rho"])
    kappa = float(np.linalg.cond(H1))
    lam125 = r["c"] / 125.0
    L = float(np.ptp(r["geo"].sources[:, 0]))
    ex_pin = datos.excursion(r, pnom)["peak_max_m"]
    ex125 = datos.excursion(r, x125)
    frx = r["fir"]
    lv_eq = [v for f_, v in feq["level_third_eq"] if 200 <= f_ <= 4000]
    bank = datos.ac.load_source_bank(datos.ac.BANKS / "pc68_sigma_bl_306.npz")
    _, var = bank.gain_statistics(datos.ac.EST)
    s1k = float(np.sqrt(var[bank.freq_index(1000.0)]))
    c = {}
    c["portada"] = {
        "titulo": "Control de zonas sonoras",
        "subtitulo": "Un arreglo de 16 altavoces que dirige el sonido hacia 115°",
        "datos": f"16 × Dayton PC68-4  ·  separación {es(100 * datos.ac.SPACING)} cm  ·  37 receptores a "
                 f"{es(float(np.linalg.norm(r['geo'].receivers[0])), 0)} m  ·  modelo simulado",
    }
    c["normal"] = {
        "kicker": "1 kHz", "titulo": "Radiación sin control",
        "frases": ["Los 16 altavoces reciben la misma señal, en fase.",
                   "El haz sale a 90°, no hacia la zona brillante."],
        "formula": r"$q_i = q_0$  para los 16 altavoces",
        "numero": st["normal"]["AC_dB"]["p50"], "unidad": "dB",
        "pie": "contraste: zona brillante frente a zona oscura"}
    c["pinv_nominal"] = {
        "kicker": "1 kHz · altavoces idénticos", "titulo": "Pressure matching sin regularizar",
        "frases": ["Se buscan 16 señales: 1 Pa en la zona brillante, silencio fuera.",
                   "Altavoces vecinos trabajan casi en oposición de fase y se cancelan."],
        "formula": (r"$\min_q\ \|Hq-p\|^2 \;\Rightarrow\; q = H^{+}p$" + "     señales hasta "
                    f"+{es(pnom['drive_db'].max(), 0)} dB sobre la etapa 1"),
        "numero": pnom["AC_dB"]["p50"], "unidad": "dB", "pie": "contraste con altavoces idénticos",
        "excursion": f"Excursión pico pedida: {es(1000 * ex_pin, 0)} mm, {es(ex_pin / datos.ac.XMAX, 0)} veces Xmax"}
    c["pinv_real"] = {
        "kicker": "1 kHz · altavoces reales", "titulo": "El mismo filtro con altavoces reales",
        "frases": [f"Cada altavoz real responde entre {es(g.min(), 2)} y {es(g.max(), 2)} veces el nominal.",
                   "La cancelación falla: el residuo domina el campo."],
        "formula": (rf"$\kappa(H) = {_sci_tex(kappa)}$" + "     σ_Bl = 30,6 %     nivel en la zona brillante: "
                    f"{es(pin['bright_rms_pa_p50'], 0)} Pa en vez de 1 Pa"),
        "numero": pin["AC_dB"]["p50"], "unidad": "dB", "pie": "contraste mediano, 80 arreglos simulados",
        "rango": (pin["AC_dB"]["p5"], pin["AC_dB"]["p95"])}
    beta = 1e-3
    c["tikhonov_real"] = {
        "kicker": "1 kHz · altavoces reales", "titulo": "Regularización de Tikhonov",
        "frases": ["Castigar las señales grandes reduce el residuo de la cancelación.",
                   "Pero el peso β se elige a mano."],
        "formula": (r"$\min_q\ \|Hq-p\|^2 + \beta\|q\|^2,\quad \beta = 10^{-3}$" + "     señales "
                    f"{es(20 * np.log10(pnom['q_norm_1pa'] / tik['q_norm_1pa']), 0)} dB menores que con pinv"),
        "numero": tik["AC_dB"]["p50"], "unidad": "dB", "pie": "contraste mediano, 80 arreglos simulados",
        "rango": (tik["AC_dB"]["p5"], tik["AC_dB"]["p95"]), "beta": beta}
    c["robust_real"] = {
        "kicker": "1 kHz · altavoces reales", "titulo": "Pressure matching robusto",
        "frases": ["Minimiza el error promedio sobre la variabilidad de los altavoces.",
                   "La regularización sale de la dispersión de los altavoces, no de un ajuste."],
        "formula": (r"$E\,\|H\,\mathrm{diag}(g)\,q-p\|^2 = \|\mu Hq-p\|^2 + s^2\sum_i \|h_i\|^2 |q_i|^2$"
                    f"     s = {es(100 * s1k, 0)} %     equivale a β ≈ {es(r['beta_eq'], 3)}  (mejor β a posteriori: {es(r['beta_oracle'], 3)})"),
        "numero": rob["AC_dB"]["p50"], "unidad": "dB", "pie": "contraste mediano, 80 arreglos simulados",
        "rango": (rob["AC_dB"]["p5"], rob["AC_dB"]["p95"])}
    c["xmax_125"] = {
        "kicker": "125 Hz · altavoces reales", "titulo": "Límite de excursión",
        "frases": [f"A 125 Hz la onda mide {es(lam125)} m, el doble del arreglo ({es(L)} m).",
                   "Cada señal se acota: en el 95 % de los arreglos, ningún cono pasa Xmax."],
        "formula": (f"Xmax = {es(1000 * datos.ac.XMAX)} mm (ficha técnica)     sin límite, 1 Pa exigiría "
                    f"{es(1000 * _x_libre(r), 1)} mm"),
        "numero": x125["AC_dB"]["p50"], "unidad": "dB",
        "pie": f"contraste mediano a 125 Hz · nivel {es(x125['bright_rms_pa_p50'], 2)} Pa",
        "rango": (x125["AC_dB"]["p5"], x125["AC_dB"]["p95"]),
        "excursion": f"Excursión pico máxima del arreglo mostrado: {es(1000 * ex125['peak_max_m'], 2)} mm"}
    c["sigma"] = {
        "kicker": "1 kHz · altavoces reales", "titulo": "Diseño final",
        "frases": ["Diseñado para la mayor dispersión simulada: σ_Bl = 30,6 %.",
                   "Con altavoces más parejos rinde igual o mejor."],
        "formula": "mismo filtro, sin rediseñar, evaluado con σ_Bl = 30,6 · 10 · 5 · 2 %",
        "numero": [s["AC_dB"]["p50"] for s in sig], "unidad": "dB",
        "pie": [f"contraste mediano con σ_Bl = {es(100 * s['sigma_bl'], 1).replace(',0', '')} %" for s in sig]}
    c["fir"] = {
        "kicker": "pulso de banda ancha", "titulo": "Filtros FIR",
        "frases": ["Cada altavoz recibe un FIR de 2048 coeficientes a 48 kHz.",
                   "Un pulso de banda ancha sale dirigido hacia 115°."],
        "formula": (f"latencia {es(1000 * frx['latency_s'])} ms     el contraste cambia como máximo "
                    f"{es(fir['fir_max_abs_dAC_dB'], 2)} dB frente al diseño ideal"),
        "numero": fir["AC_dB"]["p50"], "unidad": "dB", "pie": "contraste del pulso, mediana de 80 arreglos",
        "rango": (fir["AC_dB"]["p5"], fir["AC_dB"]["p95"])}
    c["fir_eq"] = {
        "kicker": "pulso de banda ancha", "titulo": "Ecualización",
        "frases": ["Una misma ganancia E(f) en los 16 filtros aplana el nivel.",
                   f"El pulso llega con {es(100 * feq['pulse_err_p50'], 0)} % de error; sin ecualizar, "
                   f"{es(100 * fir['pulse_err_p50'], 0)} %."],
        "formula": (f"nivel {es(min(lv_eq), 2)}–{es(max(lv_eq), 2)} Pa de 200 Hz a 4 kHz     costo: contraste del "
                    f"pulso {es(fir['AC_dB']['p50'])} → {es(feq['AC_dB']['p50'])} dB, entrada máxima "
                    f"{es(feq['max_input_pa']['fir'], 2)} → {es(feq['max_input_pa']['fir_eq'], 2)} Pa"),
        "numero": 100 * feq["pulse_err_p50"], "unidad": "%", "nd": 0,
        "pie": "error del pulso en la zona brillante (mediana)"}
    c["resumen"] = {
        "titulo": "De 0,1 a 15,5 dB con altavoces reales".replace("0,1", es(pin["AC_dB"]["p50"]))
                  .replace("15,5", es(rob["AC_dB"]["p50"])),
        "lineas": [f"pinv {_db(pin['AC_dB']['p50'])}  →  Tikhonov {_db(tik['AC_dB']['p50'])}  →  "
                   f"robusto {_db(rob['AC_dB']['p50'])}  (1 kHz)",
                   f"Señales {es(20 * np.log10(pnom['q_norm_1pa'] / rob['q_norm_1pa']), 0)} dB menores que con pinv, "
                   "al mismo nivel.",
                   f"A 125 Hz, en el 95 % de los arreglos ningún cono pasa Xmax ({es(1000 * datos.ac.XMAX)} mm).",
                   f"Con FIR y ecualización, error del pulso {es(100 * feq['pulse_err_p50'], 0)} %.",
                   f"Con altavoces más parejos: {es(min(s['AC_dB']['p50'] for s in sig))}–"
                   f"{es(max(s['AC_dB']['p50'] for s in sig))} dB."]}
    return c


def _x_libre(r: dict) -> float:
    import json
    free = json.loads((datos.ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    return free["performance"][free["f_Hz"].index(125.0)]["at_target"]["excursion_p95_max_unit_m"]


def palabras(frase: str) -> int:
    return len([w for w in frase.replace("·", " ").split() if any(ch.isalnum() for ch in w)])
