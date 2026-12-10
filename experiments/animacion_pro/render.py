"""Animación profesional del control de zonas sonoras: escena 3D (PyVista/VTK) + paneles (matplotlib).

Uso:
    python experiments/animacion_pro/render.py --fotogramas            # portada, etapa 5 y etapa 8, dos temas
    python experiments/animacion_pro/render.py --fotogramas --tema oscuro

Salida: results/animacion_pro/fotogramas/<tema>/<clave>.png
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from PIL import Image  # noqa: E402

import contenido  # noqa: E402
import datos  # noqa: E402
import escena  # noqa: E402
from tema import TEMAS  # noqa: E402

W, H = 1920, 1080
OUT = datos.ROOT / "results" / "animacion_pro"
M = 96  # margen seguro horizontal [px]
es = datos.ac._es
LIM = 2.0  # escala del campo armónico: ±2 veces el nivel RMS de la zona brillante
LIM_T = 1.0  # escala del pulso: ±1 Pa por Pa de entrada
DUR_PULSO_S = 12.0  # s de video por etapa de pulso
VENTANA_PULSO_S = 0.013  # s reales que recorre esa etapa (de −1,5 ms a +11,5 ms alrededor de la salida del pulso)


def lentitud_pulso() -> float:
    return DUR_PULSO_S / VENTANA_PULSO_S

for f in font_manager.findSystemFonts():
    if "Inter" in Path(f).name and "Display" not in Path(f).name:
        font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": "Inter", "mathtext.fontset": "custom", "mathtext.rm": "Inter",
                     "mathtext.it": "Inter:italic", "mathtext.bf": "Inter:bold", "mathtext.sf": "Inter",
                     "mathtext.fallback": "stixsans", "axes.unicode_minus": True})

CAJA = (96, 318, 1300, 868)  # zona libre del cuadro para la escena (x0, y0, x1, y1) [px]


def _dir(az_deg, el_deg):
    """Dirección foco → cámara: azimut desde +y hacia +x, elevación sobre el plano horizontal."""
    a, e = np.deg2rad(az_deg), np.deg2rad(el_deg)
    return np.array([np.sin(a) * np.cos(e), np.cos(a) * np.cos(e), np.sin(e)])


def _puntos_dominio():
    u = np.array([np.cos(np.deg2rad(datos.ac.BEAM_DEG)), np.sin(np.deg2rad(datos.ac.BEAM_DEG)), 0]) * datos.L_Y
    return np.array([[-datos.L_X, 0, 0], [datos.L_X, 0, 0], [-datos.L_X, datos.L_Y, 0], [datos.L_X, datos.L_Y, 0],
                     [0, 0, datos.L_Z], [u[0], u[1], datos.L_Z]])


def _puntos_haz():
    u = np.array([np.cos(np.deg2rad(datos.ac.BEAM_DEG)), np.sin(np.deg2rad(datos.ac.BEAM_DEG)), 0]) * datos.L_Y
    return np.array([[-0.75, 0, 0], [0.75, 0, 0], [0, 0, datos.L_Z], [u[0], u[1], 0], [u[0], u[1], datos.L_Z]])


def _puntos_pulso(r):
    geo = r["geo"]
    th = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
    sel = geo.receivers[(th > 88) & (th < 142)]
    u = np.array([np.cos(np.deg2rad(datos.ac.BEAM_DEG)), np.sin(np.deg2rad(datos.ac.BEAM_DEG)), 0]) * datos.L_Y
    return np.vstack([[[-0.75, 0, 0], [0.75, 0, 0], [0, 0, datos.L_Z], [u[0], u[1], datos.L_Z]], sel])


def plano(E, nombre, r=None):
    """Planos de cámara: 'general' (todo el dominio) y 'pulso' (lateral al haz, el pulso viaja de izquierda a
    derecha)."""
    if nombre == "general":
        return E.encuadrar(_dir(22, 33), 30.0, _puntos_dominio(), CAJA)
    if nombre == "pulso":
        return E.encuadrar(_dir(48, 30), 30.0, _puntos_pulso(r), CAJA)
    if nombre == "portada":
        return E.encuadrar(_dir(22, 33), 30.0, _puntos_dominio(), (860, 170, 1824, 900))
    raise ValueError(nombre)


# --------------------------------------------------------------------------- utilidades de composición
def _fig():
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    fig.patch.set_alpha(0)
    return fig


def _ax(fig, x, y, w, h):
    """Ejes en píxeles (origen arriba a la izquierda)."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def _txt(fig, x, y, s, size, color, weight="regular", ha="left", va="top", **kw):
    return fig.text(x / W, 1 - y / H, s, fontsize=size * 0.72, color=color, weight=weight, ha=ha, va=va, **kw)


def _tarjeta(fig, T, x, y, w, h):
    p = FancyBboxPatch((x / W, 1 - (y + h) / H), w / W, h / H, boxstyle="round,pad=0,rounding_size=0.008",
                       transform=fig.transFigure, facecolor=T["tarjeta"], edgecolor=T["borde_tarjeta"], lw=1,
                       zorder=-5)
    fig.patches.append(p)


def _estilo(ax, T, grid_y=True):
    ax.set_facecolor((0, 0, 0, 0))
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(T["linea"])
    ax.tick_params(colors=T["tinta_3"], labelsize=10.5, length=0, pad=4)
    if grid_y:
        ax.grid(True, axis="y", color=T["linea"], lw=0.6, alpha=0.6)
    ax.set_axisbelow(True)


def _titulo_tarjeta(fig, T, x, y, s, sub=None):
    _txt(fig, x + 20, y + 16, s, 17, T["tinta"], weight="semibold")
    if sub:
        _txt(fig, x + 20, y + 40, sub, 13.5, T["tinta_3"])


def componer(img3d: np.ndarray, fig) -> Image.Image:
    fig.canvas.draw()
    ov = np.asarray(fig.canvas.buffer_rgba()).copy()
    plt.close(fig)
    base = Image.fromarray(img3d).convert("RGBA")
    return Image.alpha_composite(base, Image.fromarray(ov))


def _vineta(img: Image.Image, T, fuerza=0.35) -> Image.Image:
    """Viñeta suave hacia el color de fondo, solo en los bordes del cuadro (no toca el centro de la escena)."""
    yy, xx = np.mgrid[0:H, 0:W]
    d = np.sqrt(((xx - W * 0.42) / (W * 0.62)) ** 2 + ((yy - H * 0.55) / (H * 0.62)) ** 2)
    a = np.clip((d - 0.85) / 0.6, 0, 1) ** 2 * fuerza
    fondo = np.array(matplotlib.colors.to_rgb(T["fondo"])) * 255
    arr = np.asarray(img.convert("RGB")).astype(float)
    arr = arr * (1 - a[..., None]) + fondo * a[..., None]
    return Image.fromarray(arr.astype(np.uint8)).convert("RGBA")


# --------------------------------------------------------------------------- bloques comunes
def bloque_titulo(fig, T, n, c, n_total=9):
    _txt(fig, M, 58, f"ETAPA {n} DE {n_total}   ·   {c['kicker'].upper()}", 15, T["acento"], weight="semibold")
    _txt(fig, M, 84, c["titulo"], 46, T["tinta"], weight="semibold")
    y = 150
    for k, fr in enumerate(c["frases"][:2]):
        _txt(fig, M, y, fr, 24, T["tinta"] if k == 0 else T["tinta_2"])
        y += 36
    if c.get("formula"):
        partes = c["formula"].split("     ")
        _txt(fig, M, y + 14, partes[0], 19, T["tinta_2"])
        if len(partes) > 1:
            _txt(fig, M, y + 46, "   ·   ".join(partes[1:]), 15, T["tinta_3"])


def numero_clave(fig, T, valor, unidad, pie, rango=None, nd=1, x=M, y=880):
    _tarjeta(fig, T, x - 24, y - 26, 560, 172)
    s = es(valor, nd)
    _txt(fig, x, y, s, 96, T["tinta"], weight="semibold", va="top")
    # ancho aproximado del número para colocar la unidad al lado
    r = fig.canvas.get_renderer()
    t = fig.texts[-1]
    bb = t.get_window_extent(renderer=r)
    _txt(fig, x + bb.width + 10, y + 42, unidad, 34, T["tinta_2"], weight="medium")
    fig.patches.append(matplotlib.patches.Rectangle((x / W, 1 - (y + 6) / H), 46 / W, 4 / H,
                                                    transform=fig.transFigure, color=T["acento"]))
    linea = pie + (f"   ·   p5–p95: {es(rango[0])}–{es(rango[1])} {unidad}" if rango else "")
    _txt(fig, x, y + 124, linea, 15.5, T["tinta_2"])


def barra_color(fig, T, lim, etiqueta, escala_t, x=700, y=1000, w=340):
    _tarjeta(fig, T, x - 24, y - 50, 1180 - (x - 24) + 330, 92)
    ax = _ax(fig, x, y, w, 12)
    g = np.linspace(-1, 1, 512)[None]
    ax.imshow(g, aspect="auto", cmap=T["cmap"], extent=(-lim, lim, 0, 1), vmin=-1, vmax=1)
    ax.set_yticks([])
    ax.set_xticks([-lim, 0, lim])
    ax.set_xticklabels([es(-lim, 0), "0", es(lim, 0)])
    ax.tick_params(colors=T["tinta_3"], labelsize=10.5, length=0, pad=3)
    for s in ax.spines.values():
        s.set_visible(False)
    _txt(fig, x, y - 30, etiqueta, 13.5, T["tinta_2"])
    _txt(fig, x + w + 30, y - 30, escala_t, 13.5, T["tinta_2"])
    _txt(fig, x + w + 30, y - 8, "gris: fuera de la validez del modelo (< 10·max(a, ka²/2) de un altavoz)", 12,
         T["tinta_3"])


def pie_modelo(fig, T):
    _txt(fig, W - M, H - 30, "Modelo: pistones en pantalla infinita, campo lejano, sin acoplamiento mutuo  ·  "
         "altavoces reales = arreglos simulados", 11.5, T["tinta_3"], ha="right", va="bottom")


def etiquetas_escena(fig, T, E, r, cerca=False, caja=CAJA):
    geo = r["geo"]
    tb = np.degrees(np.arctan2(geo.receivers[geo.bright, 1], geo.receivers[geo.bright, 0]))
    u = np.deg2rad(tb.mean())
    p = E.a_pantalla([[3.32 * np.cos(u), 3.32 * np.sin(u), 0.02]])[0]
    x = min(p[0] + 10, caja[2] - 170)
    _txt(fig, x, p[1] - 10, "zona brillante · 115°", 15, T["acento"], weight="semibold", va="bottom")
    if not cerca:
        q = E.a_pantalla([[geo.sources[0, 0] + 0.15, 0.0, 0.28]])[0]
        _txt(fig, q[0], q[1], "16 × PC68-4", 13.5, T["tinta_2"], ha="left", va="bottom")


# --------------------------------------------------------------------------- paneles
X0P, WP = 1352, 472  # columna de paneles


def panel_receptores(fig, T, r, st, previo, y=64, h=266):
    _tarjeta(fig, T, X0P, y, WP, h)
    _titulo_tarjeta(fig, T, X0P, y, "Nivel en los receptores", "dB respecto a la zona brillante · semicírculo de 3 m")
    ax = _ax(fig, X0P + 58, y + 78, WP - 84, h - 118)
    _estilo(ax, T)
    geo = r["geo"]
    th = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
    bt = th[geo.bright]
    ax.axvspan(bt.min() - 2.5, bt.max() + 2.5, color=T["acento"], alpha=0.16, lw=0)

    def nivel(s):
        Hm = datos.baffled_piston(geo.sources, geo.receivers, s["f_Hz"], r["a"], c=r["c"], rho=r["rho"])
        P = (s["gains_eval"] * s["q"]) @ Hm.T
        ref = np.sqrt(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1, keepdims=True))
        d = 20 * np.log10(np.abs(P) / ref)
        pr = Hm @ (s["g"] * s["q"])
        return 20 * np.log10(np.abs(pr) / datos.ac._bright_rms(pr, geo.bright)), d

    cur, d = nivel(st)
    if previo is not None:
        pv_, _ = nivel(previo)
        ax.plot(th, np.clip(pv_, -45, 15), color=T["tinta_3"], lw=1.3, ls=(0, (3, 2)))
        ax.text(2, 11, "discontinua: etapa anterior", color=T["tinta_3"], fontsize=9.5, va="top")
    if d.shape[0] > 1:
        ax.fill_between(th, np.clip(np.percentile(d, 5, 0), -45, 15), np.clip(np.percentile(d, 95, 0), -45, 15),
                        color=T["tinta"], alpha=0.12, lw=0)
        ax.text(2, 5, "sombra: p5–p95, 80 arreglos", color=T["tinta_3"], fontsize=9.5, va="top")
    ax.plot(th, np.clip(cur, -45, 15), color=T["tinta"], lw=2.0, solid_capstyle="round")
    ax.text(bt.mean(), 12.5, "zona brillante", ha="center", va="top", color=T["acento"], fontsize=10,
            weight="semibold")
    ax.set_xlim(0, 180)
    ax.set_ylim(-45, 15)
    ax.set_xticks([0, 30, 60, 90, 115, 150, 180])
    ax.set_xticklabels(["0°", "30°", "60°", "90°", "115°", "150°", "180°"])
    ax.set_yticks([-40, -20, 0])
    ax.set_yticklabels(["−40", "−20", "0"])


def panel_senales(fig, T, r, st, previo, fase=0.6, y=350, h=226):
    _tarjeta(fig, T, X0P, y, WP, h)
    _titulo_tarjeta(fig, T, X0P, y, "Señal de cada altavoz", "dB respecto a la etapa 1, mismo nivel · color: fase")
    ax = _ax(fig, X0P + 58, y + 78, WP - 84, h - 112)
    _estilo(ax, T)
    d = st["drive_db"]
    idx = np.arange(1, d.size + 1)
    z = st["q"] * np.exp(1j * fase)
    col = T["cmap"](0.5 + 0.5 * np.real(z) / np.abs(z))
    if previo is not None:
        ax.bar(idx, previo["drive_db"] + 40, bottom=-40, width=0.72, facecolor="none", edgecolor=T["tinta_3"],
               lw=0.9, ls=(0, (2, 1.5)))
    ax.bar(idx, d + 40, bottom=-40, width=0.62, color=col, edgecolor=T["tinta_3"], lw=0.4)
    ax.axhline(0, color=T["tinta_2"], lw=0.9, ls=(0, (4, 2)))
    ax.text(0.5, 2, "etapa 1", color=T["tinta_2"], fontsize=9.5, ha="left", va="bottom")
    if previo is not None:
        ax.text(16.6, 76, "contorno: etapa anterior", color=T["tinta_3"], fontsize=9.5, ha="right", va="top")
    ax.set_xlim(0.3, 16.7)
    ax.set_ylim(-30, 80)
    ax.set_xticks([1, 4, 8, 12, 16])
    ax.set_yticks([-20, 0, 20, 40, 60])
    ax.set_yticklabels(["−20", "0", "20", "40", "60"])


def panel_contraste(fig, T, r, upto_key, y=596, h=300):
    _tarjeta(fig, T, X0P, y, WP, h)
    _titulo_tarjeta(fig, T, X0P, y, "Contraste por etapa", "mediana [dB] · línea fina: p5–p95")
    filas = [("normal", "1  Sin control"), ("pinv_nominal", "2  pinv, idénticos"), ("pinv_real", "3  pinv, reales"),
             ("tikhonov_real", "4  Tikhonov"), ("robust_real", "5  Robusto"), ("xmax_125", "6  Xmax, 125 Hz"),
             ("sigma", "7  σ_Bl 30,6 → 2 %"), ("fir", "8  FIR, pulso"), ("fir_eq", "9  FIR + EQ, pulso")]
    st = {s["key"]: s for s in r["stages"]}
    orden = [k for k, _ in filas]
    cur = orden.index(upto_key)
    ax = _ax(fig, X0P + 190, y + 70, WP - 230, h - 96)
    ax.set_facecolor((0, 0, 0, 0))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_yticks([])
    ax.tick_params(colors=T["tinta_3"], labelsize=10, length=0)
    ax.set_xlim(-5, 25)
    ax.set_ylim(len(filas) - 0.4, -0.6)
    ax.axvline(0, color=T["linea"], lw=0.9)
    ax.set_xticks([0, 10, 20])
    for j, (k, lab) in enumerate(filas):
        activo = j == cur
        futuro = j > cur
        col = T["acento"] if activo else T["previo"]
        ax.text(-6.2, j, lab, ha="right", va="center", fontsize=11.5,
                color=T["tinta"] if activo else (T["tinta_3"] if futuro else T["tinta_2"]),
                weight="semibold" if activo else "regular", alpha=0.45 if futuro else 1)
        if futuro:
            continue
        if k == "sigma":
            v = [st[f"sigma_{s}"]["AC_dB"]["p50"] for s in ("306", "100", "050", "020")]
            ax.barh(j, max(v) - min(v), left=min(v), height=0.5, color=col)
            ax.plot([0, min(v)], [j, j], color=col, lw=3, alpha=0.35, solid_capstyle="butt")
            ax.text(max(v) + 0.6, j, f"{es(min(v))}–{es(max(v))}", va="center", fontsize=11,
                    color=T["tinta"] if activo else T["tinta_2"])
            continue
        a = st[k]["AC_dB"]
        ax.plot([0, a["p50"]], [j, j], color=col, lw=7 if activo else 5, solid_capstyle="butt")
        if a["p95"] - a["p5"] > 0.05:
            ax.plot([a["p5"], a["p95"]], [j, j], color=T["tinta"] if activo else T["tinta_3"], lw=1.2)
        ax.text(max(a["p50"], a["p95"], 0) + 0.6, j, es(a["p50"]), va="center", fontsize=11,
                color=T["tinta"] if activo else T["tinta_2"], weight="semibold" if activo else "regular")


def panel_pulso(fig, T, r, cursor_ms, y=64, h=266):
    fr = r["fir"]
    d = fr["designs"]["fir"]["rec_t"]
    _tarjeta(fig, T, X0P, y, WP, h)
    _titulo_tarjeta(fig, T, X0P, y, "Señal recibida a 3 m", "Pa por Pa de entrada · arreglo mostrado")
    ax = _ax(fig, X0P + 58, y + 78, WP - 84, h - 118)
    _estilo(ax, T)
    tt = 1000 * fr["t"]
    ta = 1000 * (datos.ac.PULSE_T0 + fr["tau"])
    ax.plot(tt, d["target"], color=T["tinta_2"], lw=1.1, ls=(0, (3, 2)))
    ax.plot(tt, d["dark"], color=T["previo"], lw=1.4)
    ax.plot(tt, d["bright"], color=T["acento"], lw=2.0)
    ax.axvline(cursor_ms, color=T["tinta"], lw=1.0, alpha=0.8)
    ax.set_xlim(ta - 4, ta + 5)
    ax.set_ylim(-1.2, 1.25)
    k = int(np.argmax(d["bright"]))
    ax.text(tt[k] + 0.35, d["bright"][k], "zona brillante", color=T["acento"], fontsize=10, weight="semibold",
            va="center")
    ax.text(ta + 4.8, 0.12, f"zona oscura ({datos.ac.DARK_DEG:g}°)", color=T["tinta_2"], fontsize=9.5, ha="right")
    ax.text(ta + 4.8, -0.95, "discontinua: pulso de entrada retrasado", color=T["tinta_3"], fontsize=9.5, ha="right")
    ax.set_xlabel("tiempo desde la entrada del pulso [ms]", color=T["tinta_3"], fontsize=10.5, labelpad=2)
    ax.set_yticks([-1, 0, 1])
    ax.set_yticklabels(["−1", "0", "1"])


def panel_fir(fig, T, r, y=350, h=226):
    fr = r["fir"]
    h_ = fr["designs"]["fir"]["h"]
    _tarjeta(fig, T, X0P, y, WP, h)
    _titulo_tarjeta(fig, T, X0P, y, "Respuesta al impulso de cada FIR", "99 % de la energía · color: signo y amplitud")
    ax = _ax(fig, X0P + 58, y + 78, WP - 84, h - 112)
    _estilo(ax, T, grid_y=False)
    tms = 1000 * np.arange(h_.shape[0]) / fr["fs"]
    e = np.cumsum((h_ ** 2).sum(axis=1))
    e /= e[-1]
    m = (tms >= tms[np.searchsorted(e, 0.005)]) & (tms <= tms[np.searchsorted(e, 0.995)])
    vmax = np.abs(h_).max()
    ax.imshow(h_[m].T, aspect="auto", origin="lower", extent=(tms[m][0], tms[m][-1], 0.5, 16.5), cmap=T["cmap"],
              vmin=-vmax, vmax=vmax, interpolation="nearest")
    ax.axvline(1000 * fr["latency_s"], color=T["tinta"], lw=0.9, ls=(0, (3, 2)))
    ax.text(1000 * fr["latency_s"] + 0.1, 16.2, f"latencia {es(1000 * fr['latency_s'])} ms", color=T["tinta"],
            fontsize=9.5, va="top")
    ax.set_xlabel("tiempo [ms]", color=T["tinta_3"], fontsize=10.5, labelpad=2)
    ax.set_ylabel("altavoz", color=T["tinta_3"], fontsize=10.5)
    ax.set_yticks([1, 8, 16])


# --------------------------------------------------------------------------- fotogramas
def fotograma(clave: str, r, c, T, E, cache):
    st = {s["key"]: s for s in r["stages"]}
    if clave == "etapa5":
        s = st["robust_real"]
        F = cache.setdefault("arm_robust", datos.campo_armonico(r, s))
        ph = 0.55
        E.campo(np.real(F["h"] * np.exp(1j * ph)), np.real(F["v"] * np.exp(1j * ph)), LIM)
        E.excursion(np.zeros(16))
        plano(E, "general")
        img = E.imagen()
        fig = _fig()
        bloque_titulo(fig, T, 5, c["robust_real"])
        etiquetas_escena(fig, T, E, r)
        panel_receptores(fig, T, r, s, st["tikhonov_real"])
        panel_senales(fig, T, r, s, st["tikhonov_real"], fase=ph)
        panel_contraste(fig, T, r, "robust_real")
        numero_clave(fig, T, c["robust_real"]["numero"], "dB", c["robust_real"]["pie"], c["robust_real"]["rango"])
        barra_color(fig, T, LIM, "presión instantánea / nivel RMS de la zona brillante",
                    "onda ralentizada: 1 ciclo de 1 kHz = 1 s")
        pie_modelo(fig, T)
        return _vineta(componer(img, fig), T)
    if clave == "etapa8":
        s = st["fir"]
        cp = cache.setdefault("pulso_fir", datos.campo_pulso(r, "fir"))
        fr = r["fir"]
        t_arr = datos.ac.PULSE_T0 + fr["latency_s"]
        t = t_arr + 0.0068  # instante mostrado: el pulso va a ~2,3 m del arreglo
        Zh, Zv = datos.pulso_en(cp, t)
        E.campo(Zh, Zv, LIM_T)
        E.excursion(np.zeros(16))
        plano(E, "pulso", r)
        img = E.imagen()
        fig = _fig()
        bloque_titulo(fig, T, 8, c["fir"])
        etiquetas_escena(fig, T, E, r, cerca=True)
        panel_pulso(fig, T, r, 1000 * t)
        panel_fir(fig, T, r)
        panel_contraste(fig, T, r, "fir")
        numero_clave(fig, T, c["fir"]["numero"], "dB", c["fir"]["pie"], c["fir"]["rango"])
        barra_color(fig, T, LIM_T, "presión instantánea [Pa por Pa de entrada]",
                    f"pulso ralentizado ≈ {es(round(lentitud_pulso(), -1), 0)} veces")
        pie_modelo(fig, T)
        return _vineta(componer(img, fig), T)
    if clave == "portada":
        cp = cache.setdefault("pulso_fir_eq", datos.campo_pulso(r, "fir_eq"))
        fr = r["fir"]
        t = datos.ac.PULSE_T0 + fr["latency_s"] + 0.0075
        Zh, Zv = datos.pulso_en(cp, t)
        E.campo(Zh, Zv, LIM_T)
        E.excursion(np.zeros(16))
        plano(E, "portada")
        img = E.imagen()
        fig = _fig()
        p = c["portada"]
        _txt(fig, M, 360, p["titulo"], 66, T["tinta"], weight="semibold")
        _txt(fig, M, 448, "Un arreglo de 16 altavoces que dirige", 28, T["tinta_2"])
        _txt(fig, M, 488, "el sonido hacia una zona a 115°", 28, T["tinta_2"])
        fig.patches.append(matplotlib.patches.Rectangle((M / W, 1 - 556 / H), 64 / W, 5 / H,
                                                        transform=fig.transFigure, color=T["acento"]))
        _txt(fig, M, 578, p["datos"].replace("  ·  37", "\n37"), 17, T["tinta_3"], linespacing=1.6)
        etiquetas_escena(fig, T, E, r, caja=(860, 170, 1824, 900))
        barra_color(fig, T, LIM_T, "presión instantánea [Pa por Pa de entrada]",
                    f"pulso con FIR y ecualización, ralentizado ≈ {es(round(lentitud_pulso(), -1), 0)} veces")
        pie_modelo(fig, T)
        return _vineta(componer(img, fig), T)
    raise ValueError(clave)


def storyboard(r, c) -> str:
    """Storyboard en Markdown, con los textos y cifras generados por contenido.etapas."""
    from guion import GUION, NUMERO_ETAPA, duracion_total
    t = 0.0
    filas = ["| Tiempo | Bloque | Plano y movimiento | Texto en pantalla | Dato clave | Qué se anima |",
             "|---|---|---|---|---|---|"]
    for k, d, plano_, mov, anim in GUION:
        a, b = t, t + d
        ts = f"{int(a // 60)}:{a % 60:04.1f}–{int(b // 60)}:{b % 60:04.1f}".replace(".", ",")
        if k == "gancho":
            texto, dato, nombre = "—", "—", "Gancho"
        elif k == "portada":
            p = c["portada"]
            texto, dato, nombre = f"{p['titulo']}. {p['subtitulo']}.", p["datos"], "Portada"
        elif k == "resumen":
            texto, dato, nombre = c["resumen"]["titulo"], " / ".join(c["resumen"]["lineas"]), "Resumen"
        else:
            e = c[k]
            nombre = f"{NUMERO_ETAPA[k]}. {e['titulo']}"
            texto = " / ".join(e["frases"]) + (f" — rótulo: {e['formula'].replace('     ', ' · ')}"
                                                if e.get("formula") else "")
            nd = e.get("nd", 1)
            if isinstance(e["numero"], list):
                dato = " → ".join(f"{es(v, nd)} {e['unidad']}" for v in e["numero"])
            else:
                dato = f"{es(e['numero'], nd)} {e['unidad']}"
                if e.get("rango"):
                    dato += f" [p5–p95 {es(e['rango'][0])}–{es(e['rango'][1])}]"
            if e.get("excursion"):
                anim += f"; rótulo del cono: «{e['excursion']}»"
        filas.append(f"| {ts} | {nombre} | {plano_}; {mov} | {texto.replace('|', chr(92) + '|')} | "
                     f"{dato.replace('|', chr(92) + '|')} | {anim} |")
        t = b
    cab = (f"# Storyboard de la animación (generado por `render.py --storyboard`)\n\n"
           f"Duración total: {es(duracion_total(), 0)} s ({int(duracion_total() // 60)} min "
           f"{es(duracion_total() % 60, 0)} s) a 30 fps. Escala temporal: campo armónico, 1 ciclo = 1 s; "
           f"pulso, ralentizado ≈ {es(round(lentitud_pulso(), -1), 0)} veces. Todas las cifras salen de "
           "`contenido.etapas()`, que lee los resultados del repositorio.\n\n")
    return cab + "\n".join(filas) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fotogramas", action="store_true")
    ap.add_argument("--storyboard", action="store_true")
    ap.add_argument("--tema", choices=["oscuro", "claro", "ambos"], default="ambos")
    ap.add_argument("--claves", default="portada,etapa5,etapa8")
    a = ap.parse_args()
    r = datos.cargar()
    c = contenido.etapas(r)
    cache = {}
    if a.storyboard:
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "storyboard.md").write_text(storyboard(r, c), encoding="utf-8")
        print(OUT / "storyboard.md")
        if not a.fotogramas:
            return
    temas = ["oscuro", "claro"] if a.tema == "ambos" else [a.tema]
    for tn in temas:
        T = TEMAS[tn]
        E = escena.Escena(r, T, size=(W, H))
        d = OUT / "fotogramas" / tn
        d.mkdir(parents=True, exist_ok=True)
        for k in a.claves.split(","):
            fotograma(k, r, c, T, E, cache).convert("RGB").save(d / f"{k}.png", optimize=True)
            print(d / f"{k}.png")


if __name__ == "__main__":
    main()
