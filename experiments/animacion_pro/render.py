"""Animación profesional del control de zonas sonoras: escena 3D (PyVista/VTK) + paneles (matplotlib).

Uso (un solo comando para todo):
    python experiments/animacion_pro/render.py                       # video 1080p30 + fotogramas + storyboard
    python experiments/animacion_pro/render.py --res 720             # video a 1280 × 720
    python experiments/animacion_pro/render.py --solo-fotogramas     # fotogramas clave en PNG
    python experiments/animacion_pro/render.py --medir 12            # s por cuadro (12 cuadros de muestra)
    python experiments/animacion_pro/render.py --instantes 25,70.5   # cuadros sueltos para revisar

Salida: results/animacion_pro/{campo_pro.mp4, fotogramas/*.png, storyboard.md, textos.json}
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

import contenido  # noqa: E402
import datos  # noqa: E402
import escena  # noqa: E402
from guion import GUION, NUMERO_ETAPA, duracion_total  # noqa: E402
from tema import TEMAS  # noqa: E402

W, H = 1920, 1080  # maqueta (todas las posiciones en píxeles de 1920 × 1080; se escala a la salida)
FPS = 30
OUT = datos.ROOT / "results" / "animacion_pro"
M = 96
es = datos.ac._es
LIM = 2.0  # campo armónico: ±2 veces el nivel RMS de la zona brillante
LIM_T = 1.0  # pulso: ±1 Pa por Pa de entrada
TEMA = "claro"  # elegido por el autor
CAJA = (96, 318, 1300, 872)
CAJA_PORTADA = (860, 150, 1824, 872)
SIGMA_PASOS = [(0.0, "sigma_306"), (4.5, "sigma_100"), (7.0, "sigma_050"), (9.5, "sigma_020")]
ARMONICAS = ["normal", "pinv_nominal", "pinv_real", "tikhonov_real", "robust_real", "xmax_125",
             "sigma_306", "sigma_100", "sigma_050", "sigma_020"]
FACTOR_CONO = {"pinv_nominal": 0.02, "xmax_125": 4.0}  # exageración del movimiento del cono en los cercanos

for f in font_manager.findSystemFonts():
    if "Inter" in Path(f).name and "Display" not in Path(f).name:
        font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": "Inter", "mathtext.fontset": "custom", "mathtext.rm": "Inter",
                     "mathtext.it": "Inter:italic", "mathtext.bf": "Inter:bold", "mathtext.sf": "Inter",
                     "mathtext.fallback": "stixsans", "axes.unicode_minus": True})


def ease(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def rampa(t, t0, dur=0.4):
    return float(ease((t - t0) / dur))


# =========================================================================== preparación (todo desde el repo)
class Prep:
    def __init__(self):
        self.r = r = datos.cargar()
        self.c = contenido.etapas(r)
        self.st = {s["key"]: s for s in r["stages"]}
        geo = r["geo"]
        self.theta = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
        self.F = {k: datos.campo_armonico(r, self.st[k]) for k in ARMONICAS}
        f0 = self.F["normal"]
        X, Y = np.meshgrid(f0["x"], f0["y"])
        self.R_h = np.hypot(X, Y)
        S, Z = np.meshgrid(f0["s"], f0["z"])
        self.R_v = np.hypot(S, Z)
        self.cp = {k: datos.campo_pulso(r, k) for k in ("fir", "fir_eq")}
        cp = self.cp["fir"]
        X2, Y2 = np.meshgrid(cp["x"], cp["y"])
        self.R_h2 = np.hypot(X2, Y2)
        S2, Z2 = np.meshgrid(cp["s"], cp["z"])
        self.R_v2 = np.hypot(S2, Z2)
        self.X = {k: datos.excursion(r, self.st[k]) for k in FACTOR_CONO}
        self.curvas = {k: self._curva(self.st[k]) for k in ARMONICAS}
        fr = r["fir"]
        self.t_ini = datos.ac.PULSE_T0 + fr["latency_s"] - 0.0015
        self.t_fin = self._fin_pulso()
        self.ventana = self.t_fin - self.t_ini

    def _curva(self, s):
        geo, r = self.r["geo"], self.r
        Hm = datos.baffled_piston(geo.sources, geo.receivers, s["f_Hz"], r["a"], c=r["c"], rho=r["rho"])
        P = (s["gains_eval"] * s["q"]) @ Hm.T
        ref = np.sqrt(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1, keepdims=True))
        d = 20 * np.log10(np.abs(P) / ref)
        pr = Hm @ (s["g"] * s["q"])
        cur = 20 * np.log10(np.abs(pr) / datos.ac._bright_rms(pr, geo.bright))
        band = (np.percentile(d, 5, 0), np.percentile(d, 95, 0)) if d.shape[0] > 1 else None
        return {"cur": cur, "band": band}

    def _fin_pulso(self):
        """Primer instante (pasos de 0,5 ms) en que el pulso ya salió del dominio: |p| < 1 % de la escala."""
        t = self.t_ini + 0.010
        while t < self.t_ini + 0.030:
            zh, zv = datos.pulso_en(self.cp["fir_eq"], t)
            zh2, zv2 = datos.pulso_en(self.cp["fir"], t)
            if max(np.nanmax(np.abs(z)) for z in (zh, zv, zh2, zv2)) < 0.01 * LIM_T:
                return t
            t += 0.0005
        return t

    def lentitud(self, dur_s):
        return dur_s / self.ventana


# =========================================================================== línea de tiempo
def bloques():
    t, out = 0.0, []
    for k, d, plano_, mov, anim in GUION:
        out.append({"key": k, "t0": t, "dur": d})
        t += d
    return out


BLOQUES = bloques()


def bloque_en(t):
    for i, b in enumerate(BLOQUES):
        if t < b["t0"] + b["dur"] or i == len(BLOQUES) - 1:
            return i, b, t - b["t0"]
    raise ValueError(t)


def _pulso_rel(P, key, frac):
    return ("pulso", key, P.t_ini + np.clip(frac, 0, 1) * P.ventana)


def fuente_campo(P, t):
    """Qué campo se ve en el instante t: ('arm', clave, fase) o ('pulso', clave, t_real)."""
    i, b, tau = bloque_en(t)
    k = b["key"]
    fase = 2 * np.pi * t  # 1 ciclo = 1 s, continuo en todo el video
    if k in ("gancho", "portada"):
        tot = BLOQUES[0]["dur"] + BLOQUES[1]["dur"]
        return _pulso_rel(P, "fir_eq", t / tot)
    if k == "sigma":
        clave = [c_ for t0, c_ in SIGMA_PASOS if tau >= t0][-1]
        return ("arm", clave, fase)
    if k == "fir":
        return _pulso_rel(P, "fir", (tau - 2.0) / 12.0)
    if k == "fir_eq":
        return _pulso_rel(P, "fir_eq", tau / 12.0)
    if k == "resumen":
        return ("arm", "robust_real", fase)
    return ("arm", k, fase)


def barrido(P, t):
    """Transición entre campos: el nuevo campo avanza desde el arreglo (radio R) sin mezclar colores.
    Devuelve (fuente_nueva, fuente_vieja o None, R [m])."""
    i, b, tau = bloque_en(t)
    nueva = fuente_campo(P, t)
    inicios = [0.0]
    if b["key"] == "sigma":
        inicios = [t0 for t0, _ in SIGMA_PASOS]
    for t0 in inicios:
        if t0 <= tau < t0 + 1.25 and (i > 0 or t0 > 0):
            if b["key"] in ("portada",) or (b["key"] == "fir_eq"):
                return nueva, None, None  # continuidad (mismo pulso o pulso fuera del dominio)
            vieja = fuente_campo(P, b["t0"] + t0 - 1e-3)
            if vieja[0] == "pulso" and nueva[0] == "pulso":
                return nueva, None, None
            # la vieja sigue animándose durante el barrido
            if vieja[0] == "arm":
                vieja = ("arm", vieja[1], 2 * np.pi * t)
            R = float(ease((tau - t0 - 0.15) / 1.0)) * 5.0
            return nueva, vieja, R
    return nueva, None, None


def evaluar(P, fuente):
    if fuente[0] == "arm":
        F = P.F[fuente[1]]
        e = np.exp(1j * fuente[2])
        return np.real(F["h"] * e), np.real(F["v"] * e), LIM, False
    zh, zv = datos.pulso_en(P.cp[fuente[1]], fuente[2])
    return zh, zv, LIM_T, True


def campo_en(P, t):
    """Campo horizontal y vertical en t, con su escala. En un barrido entre un pulso y un armónico, el pulso está
    fuera del dominio (antes de emitirse o después de salir), así que se usa la escala del armónico."""
    nueva, vieja, R = barrido(P, t)
    zh, zv, lim, fino = evaluar(P, nueva)
    ref = nueva
    if vieja is None:
        return zh, zv, (lim, fino), ref
    oh, ov, lim_v, fino_v = evaluar(P, vieja)
    if fino != fino_v:
        if fino:  # pulso nuevo (aún sin emitir) sobre armónico viejo
            zh, zv = _a_malla(zh, oh.shape), _a_malla(zv, ov.shape)
            lim, fino, ref = lim_v, fino_v, vieja
        else:  # armónico nuevo sobre pulso viejo (ya fuera del dominio)
            oh, ov = _a_malla(oh, zh.shape), _a_malla(ov, zv.shape)
        Rh, Rv = P.R_h, P.R_v
    else:
        Rh, Rv = (P.R_h2, P.R_v2) if fino else (P.R_h, P.R_v)
    zh = np.where(Rh < R, zh, oh)
    zv = np.where(Rv < R, zv, ov)
    return zh, zv, (lim, fino), ref


def _a_malla(z, shape):
    iy = np.round(np.linspace(0, z.shape[0] - 1, shape[0])).astype(int)
    ix = np.round(np.linspace(0, z.shape[1] - 1, shape[1])).astype(int)
    return z[np.ix_(iy, ix)]


# =========================================================================== cámara
def _dir(az_deg, el_deg):
    a, e = np.deg2rad(az_deg), np.deg2rad(el_deg)
    return np.array([np.sin(a) * np.cos(e), np.cos(a) * np.cos(e), np.sin(e)])


def planos(E, P):
    r = P.r
    geo = r["geo"]
    u = np.array([np.cos(np.deg2rad(datos.ac.BEAM_DEG)), np.sin(np.deg2rad(datos.ac.BEAM_DEG)), 0]) * datos.L_Y
    dom = np.array([[-datos.L_X, 0, 0], [datos.L_X, 0, 0], [-datos.L_X, datos.L_Y, 0], [datos.L_X, datos.L_Y, 0],
                    [0, 0, datos.L_Z], [u[0], u[1], datos.L_Z]])
    sel = geo.receivers[(P.theta > 88) & (P.theta < 142)]
    pul = np.vstack([[[-0.75, 0, 0], [0.75, 0, 0], [0, 0, datos.L_Z], [u[0], u[1], datos.L_Z]], sel])

    def marcos(idx):
        h = escena.MARCO_LADO / 2
        return np.array([[geo.sources[i, 0] + sx * h, 0, sz * h] for i in idx for sx in (-1, 1) for sz in (-1, 1)])

    imax = int(np.argmax(np.abs(P.X["xmax_125"]["X"])))
    i6 = list(range(min(max(imax - 2, 0), 11), min(max(imax - 2, 0), 11) + 5))
    cerca = (300, 380, 1220, 840)
    out = {"general": E.encuadrar(_dir(22, 33), 30.0, dom, CAJA),
           "general_orb": E.encuadrar(_dir(32, 33), 30.0, dom, CAJA),
           "portada": E.encuadrar(_dir(22, 33), 30.0, dom, CAJA_PORTADA),
           "portada_cerca": E.encuadrar(_dir(22, 33), 30.0, dom, CAJA_PORTADA, escala=0.86),
           "pulso": E.encuadrar(_dir(48, 30), 30.0, pul, CAJA),
           "cerca2": E.encuadrar(_dir(56, 13), 30.0, marcos(range(5, 11)), cerca),
           "cerca6": E.encuadrar(_dir(56, 13), 30.0, marcos(i6), cerca)}
    out["_i6"] = i6
    return out


def camara_en(t):
    """(plano_a, plano_b, mezcla) en el instante t."""
    i, b, tau = bloque_en(t)
    k = b["key"]
    if k == "gancho":
        return "portada_cerca", "portada", ease(tau / b["dur"])
    if k == "portada":
        return "portada", "portada", 0.0
    if k == "normal":
        return "portada", "general", ease(tau / 2.0)
    if k == "pinv_nominal":
        if tau < 4:
            return "general", "general", 0.0
        if tau < 9:
            return "general", "cerca2", ease((tau - 4) / 2.0)
        return "cerca2", "general", ease((tau - 9) / 2.0)
    if k == "xmax_125":
        if tau < 4:
            return "general", "general", 0.0
        if tau < 9.5:
            return "general", "cerca6", ease((tau - 4) / 2.0)
        return "cerca6", "general", ease((tau - 9.5) / 2.0)
    if k == "sigma":
        return "general", "general_orb", ease(tau / b["dur"])
    if k == "fir":
        return "general_orb", "pulso", ease(tau / 2.0)
    if k == "fir_eq":
        return "pulso", "pulso", 0.0
    if k == "resumen":
        return "pulso", "general", ease(tau / 3.0)
    return "general", "general", 0.0


def poner_camara(E, PL, t):
    a, b, m = camara_en(t)
    pa, fa, ang = PL[a]
    pb, fb, _ = PL[b]
    E.camara(pa + (pb - pa) * m, fa + (fb - fa) * m, ang)
    return a if m < 0.5 else b, m


def cono_en(P, t):
    """(desplazamientos dy de los 16 conos [m], factor, anillos visibles)."""
    i, b, tau = bloque_en(t)
    k = b["key"]
    if k in FACTOR_CONO:
        f = FACTOR_CONO[k]
        X = P.X[k]["X"]
        return f * np.real(X * np.exp(2j * np.pi * t)), f, k == "xmax_125"
    return np.zeros(16), 0.0, False


# =========================================================================== composición 2D
class Lienzo:
    def __init__(self, ow, oh):
        self.ow, self.oh = ow, oh
        self.fig = plt.figure(figsize=(W / 100, H / 100), dpi=100 * ow / W)
        self.fig.patch.set_alpha(0)

    def ax(self, x, y, w, h):
        return self.fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])

    def txt(self, x, y, s, size, color, weight="regular", ha="left", va="top", alpha=1.0, **kw):
        if alpha <= 0.01:
            return None
        return self.fig.text(x / W, 1 - y / H, s, fontsize=size * 0.72, color=color, weight=weight, ha=ha, va=va,
                             alpha=alpha, **kw)

    def tarjeta(self, T, x, y, w, h, alpha=1.0):
        if alpha <= 0.01:
            return
        fc = T["tarjeta"][:3] + (T["tarjeta"][3] * alpha,)
        ec = T["borde_tarjeta"][:3] + (T["borde_tarjeta"][3] * alpha,)
        self.fig.patches.append(FancyBboxPatch((x / W, 1 - (y + h) / H), w / W, h / H,
                                               boxstyle="round,pad=0,rounding_size=0.008",
                                               transform=self.fig.transFigure, facecolor=fc, edgecolor=ec, lw=1,
                                               zorder=-5))

    def barra(self, x, y, w, h, color, alpha=1.0):
        self.fig.patches.append(Rectangle((x / W, 1 - (y + h) / H), w / W, h / H, transform=self.fig.transFigure,
                                          color=color, alpha=alpha))

    def rgba(self):
        self.fig.canvas.draw()
        a = np.asarray(self.fig.canvas.buffer_rgba()).copy()
        plt.close(self.fig)
        return a


def _estilo(ax, T, grid_y=True, alpha=1.0):
    ax.set_facecolor((0, 0, 0, 0))
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(T["linea"])
    ax.spines["bottom"].set_alpha(alpha)
    ax.tick_params(colors=T["tinta_3"], labelsize=10.5, length=0, pad=4)
    for lb in ax.get_xticklabels() + ax.get_yticklabels():
        lb.set_alpha(alpha)
    if grid_y:
        ax.grid(True, axis="y", color=T["linea"], lw=0.6, alpha=0.6 * alpha)
    ax.set_axisbelow(True)


def _tit_tarjeta(L, T, x, y, s, sub, alpha):
    L.txt(x + 20, y + 16, s, 17, T["tinta"], weight="semibold", alpha=alpha)
    L.txt(x + 20, y + 40, sub, 13.5, T["tinta_3"], alpha=alpha)


X0P, WP = 1352, 472
Y_C1, H_C1 = 48, 250
Y_C2, H_C2 = 316, 214
Y_C3, H_C3 = 548, 318


def bloque_titulo(L, T, n, c, tau, previo=None):
    """Kicker, título, dos frases y rótulo secundario, con entrada escalonada."""
    if previo is not None and tau < 0.35:
        _titulo_estatico(L, T, *previo, alpha=1 - tau / 0.35)
    a0, a1, a2, a3 = rampa(tau, 0.35), rampa(tau, 0.8), rampa(tau, 3.0), rampa(tau, 5.0)
    _titulo_estatico(L, T, n, c, alpha=a0, alphas=(a0, a1, a2, a3))


def _titulo_estatico(L, T, n, c, alpha=1.0, alphas=None):
    a0, a1, a2, a3 = alphas if alphas else (alpha,) * 4
    L.txt(M, 58, f"ETAPA {n} DE 9   ·   {c['kicker'].upper()}", 15, T["acento"], weight="semibold", alpha=a0)
    L.txt(M, 84, c["titulo"], 46, T["tinta"], weight="semibold", alpha=a0)
    L.txt(M, 150, c["frases"][0], 24, T["tinta"], alpha=a1)
    L.txt(M, 186, c["frases"][1], 24, T["tinta_2"], alpha=a2)
    if c.get("formula"):
        partes = c["formula"].split("     ")
        L.txt(M, 236, partes[0], 19, T["tinta_2"], alpha=a3)
        if len(partes) > 1:
            L.txt(M, 268, "   ·   ".join(partes[1:]), 15, T["tinta_3"], alpha=a3)


def numero(L, T, valor, unidad, pie, rango=None, nd=1, alpha=1.0):
    x, y = M, 902
    L.tarjeta(T, 72, 884, 488, 166, alpha)
    L.barra(x, y - 8, 46, 4, T["acento"], alpha)
    t = L.txt(x, y, es(valor, nd), 84, T["tinta"], weight="semibold", alpha=alpha)
    if t is None:
        return
    bb = t.get_window_extent(renderer=L.fig.canvas.get_renderer())
    L.txt(x + bb.width * W / L.ow + 10, y + 36, unidad, 30, T["tinta_2"], weight="medium", alpha=alpha)
    linea = pie + (f"   ·   p5–p95: {es(rango[0])}–{es(rango[1])} {unidad}" if rango else "")
    L.txt(x, y + 112, linea, 14.5, T["tinta_2"], alpha=alpha)


def barra_color(L, T, lim, etiqueta, escala_t):
    L.tarjeta(T, 1024, 884, 800, 166)
    x, y, w = 1048, 958, 300
    ax = L.ax(x, y, w, 12)
    ax.imshow(np.linspace(-1, 1, 512)[None], aspect="auto", cmap=T["cmap"], extent=(-lim, lim, 0, 1), vmin=-1,
              vmax=1, interpolation="nearest")
    ax.set_yticks([])
    ax.set_xticks([-lim, 0, lim])
    ax.set_xticklabels([es(-lim, 0), "0", es(lim, 0)])
    ax.tick_params(colors=T["tinta_3"], labelsize=10.5, length=0, pad=3)
    for s in ax.spines.values():
        s.set_visible(False)
    L.txt(x, 904, "Escala de color", 13.5, T["tinta"], weight="semibold")
    L.txt(x, 926, etiqueta, 12.5, T["tinta_2"])
    L.txt(1384, 904, escala_t, 13, T["tinta"], weight="medium")
    L.txt(1384, 930, "gris: fuera de la validez del modelo", 12, T["tinta_2"])
    L.txt(1384, 948, "(a menos de 10·max(a, ka²/2) de un altavoz)", 12, T["tinta_3"])
    L.txt(1384, 978, "Modelo: pistones en pantalla infinita, campo lejano,", 11.5, T["tinta_3"])
    L.txt(1384, 996, "sin acoplamiento mutuo · altavoces reales = arreglos simulados", 11.5, T["tinta_3"])


def corte(L, T, zv, lim, s, z, alpha=1.0):
    """Corte vertical por el eje del haz, opaco, con la misma tabla de colores que el plano 3D."""
    L.tarjeta(T, 584, 884, 416, 166, alpha)
    L.txt(604, 898, "Corte vertical por el eje del haz (115°)", 13.5, T["tinta"], weight="semibold", alpha=alpha)
    hh = 92
    ww = hh * (s[-1] - s[0]) / (z[-1] - z[0])
    ax = L.ax(640, 932, ww, hh)
    img = escena.rgba_campo(zv, T, lim, alfa_cercano=1.0)
    ds, dz = (s[-1] - s[0]) / (s.size - 1) / 2, (z[-1] - z[0]) / (z.size - 1) / 2  # centros de píxel en la malla
    ax.imshow(img, origin="lower", extent=(s[0] - ds, s[-1] + ds, z[0] - dz, z[-1] + dz), aspect="auto",
              interpolation="bilinear", alpha=alpha)
    ax.set_xlim(s[0], s[-1])
    ax.set_ylim(z[0], z[-1])
    ax.set_xticks([0, 3])
    ax.set_xticklabels(["0", "3 m"])
    ax.set_yticks([0, z[-1]])
    ax.set_yticklabels(["0", f"{es(z[-1])} m"])
    ax.axvline(3.0, color=T["acento"], lw=1.4, alpha=alpha)
    ax.tick_params(colors=T["tinta_3"], labelsize=9.5, length=0, pad=2)
    ax.set_yticks([z[-1]])
    ax.set_yticklabels([f"{es(z[-1])} m"])
    for sp in ax.spines.values():
        sp.set_visible(False)
    L.txt(640 + ww + 10, 932 + hh / 2, "zona\nbrillante", 10.5, T["acento"], va="center", weight="semibold",
          alpha=alpha, linespacing=1.1)


def panel_receptores(L, T, P, cur, band, previo, alpha=1.0):
    L.tarjeta(T, X0P, Y_C1, WP, H_C1, alpha)
    _tit_tarjeta(L, T, X0P, Y_C1, "Nivel en los receptores", "dB respecto a la zona brillante · a 3 m", alpha)
    ax = L.ax(X0P + 58, Y_C1 + 74, WP - 84, H_C1 - 110)
    _estilo(ax, T, alpha=alpha)
    th = P.theta
    geo = P.r["geo"]
    bt = th[geo.bright]
    ax.axvspan(bt.min() - 2.5, bt.max() + 2.5, color=T["acento"], alpha=0.16 * alpha, lw=0)
    ley = []
    if previo is not None:
        ax.plot(th, np.clip(previo, -45, 15), color=T["tinta_3"], lw=1.2, ls=(0, (3, 2)), alpha=alpha)
        ley.append("discontinua: etapa anterior")
    if band is not None:
        ax.fill_between(th, np.clip(band[0], -45, 15), np.clip(band[1], -45, 15), color=T["tinta"], alpha=0.12 * alpha,
                        lw=0)
        ley.append("sombra: p5–p95 de 80 arreglos")
    for j, s_ in enumerate(ley):
        L.txt(X0P + WP - 20, Y_C1 + 18 + 18 * j, s_, 12, T["tinta_3"], ha="right", alpha=alpha)
    ax.plot(th, np.clip(cur, -45, 15), color=T["tinta"], lw=2.0, solid_capstyle="round", alpha=alpha)
    ax.text(bt.mean(), -44, "zona brillante", ha="center", va="bottom", color=T["acento"], fontsize=10,
            weight="semibold", alpha=alpha)
    ax.set_xlim(0, 180)
    ax.set_ylim(-45, 15)
    ax.set_xticks([0, 30, 60, 90, 115, 150, 180])
    ax.set_xticklabels(["0°", "30°", "60°", "90°", "115°", "150°", "180°"])
    ax.set_yticks([-40, -20, 0])
    ax.set_yticklabels(["−40", "−20", "0"])
    _estilo(ax, T, alpha=alpha)


def panel_senales(L, T, d, q, fase, previo, q_max_db=None, alpha=1.0):
    L.tarjeta(T, X0P, Y_C2, WP, H_C2, alpha)
    _tit_tarjeta(L, T, X0P, Y_C2, "Señal de cada altavoz", "dB respecto a la etapa 1 (0 dB) · color: fase", alpha)
    ax = L.ax(X0P + 58, Y_C2 + 74, WP - 84, H_C2 - 106)
    idx = np.arange(1, d.size + 1)
    z = q * np.exp(1j * fase)
    col = T["cmap"](0.5 + 0.5 * np.real(z) / np.abs(z))
    if previo is not None:
        ax.bar(idx, previo + 40, bottom=-40, width=0.74, facecolor="none", edgecolor=T["tinta_3"], lw=0.9,
               ls=(0, (2, 1.5)), alpha=alpha)
        L.txt(X0P + WP - 20, Y_C2 + 18, "contorno: etapa anterior", 12, T["tinta_3"], ha="right", alpha=alpha)
    ax.bar(idx, d + 40, bottom=-40, width=0.62, color=col, edgecolor=T["tinta_3"], lw=0.4, alpha=alpha)
    ax.axhline(0, color=T["tinta_2"], lw=0.9, ls=(0, (4, 2)), alpha=alpha)
    if q_max_db is not None:
        ax.axhline(q_max_db, color=T["tinta"], lw=1.3, alpha=alpha)
        ax.text(16.6, q_max_db + 2, "cota por Xmax", color=T["tinta"], fontsize=9.5, ha="right", va="bottom",
                alpha=alpha)
    ax.set_xlim(0.3, 16.7)
    ax.set_ylim(-30, 80)
    ax.set_xticks([1, 4, 8, 12, 16])
    ax.set_yticks([-20, 0, 20, 40, 60])
    ax.set_yticklabels(["−20", "0", "20", "40", "60"])
    _estilo(ax, T, alpha=alpha)


FILAS = [("normal", "1  Sin control"), ("pinv_nominal", "2  pinv, idénticos"), ("pinv_real", "3  pinv, reales"),
         ("tikhonov_real", "4  Tikhonov"), ("robust_real", "5  Robusto"), ("xmax_125", "6  Xmax, 125 Hz"),
         ("sigma", "7  σ_Bl 30,6 → 2 %"), ("fir", "8  FIR, pulso"), ("fir_eq", "9  FIR + EQ, pulso")]


def panel_contraste(L, T, P, cur_key, crece, sigma_hasta=None, todos=False):
    """Barras de contraste por etapa; la actual crece (crece ∈ [0, 1]) y va en ámbar."""
    L.tarjeta(T, X0P, Y_C3, WP, H_C3)
    _tit_tarjeta(L, T, X0P, Y_C3, "Contraste por etapa", "mediana [dB] · línea fina: p5–p95", 1.0)
    orden = [k for k, _ in FILAS]
    cur = len(FILAS) if todos else orden.index(cur_key)
    ax = L.ax(X0P + 190, Y_C3 + 70, WP - 230, H_C3 - 96)
    ax.set_facecolor((0, 0, 0, 0))
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_yticks([])
    ax.tick_params(colors=T["tinta_3"], labelsize=10, length=0)
    ax.set_xlim(-5, 25)
    ax.set_ylim(len(FILAS) - 0.4, -0.6)
    ax.axvline(0, color=T["linea"], lw=0.9)
    ax.set_xticks([0, 10, 20])
    st = P.st
    for j, (k, lab) in enumerate(FILAS):
        activo = j == cur
        futuro = j > cur
        col = T["acento"] if activo else T["previo"]
        ax.text(-6.2, j, lab, ha="right", va="center", fontsize=11.5,
                color=T["tinta"] if activo else (T["tinta_3"] if futuro else T["tinta_2"]),
                weight="semibold" if activo else "regular", alpha=0.45 if futuro else 1)
        if futuro:
            continue
        g = crece if activo else 1.0
        if k == "sigma":
            claves = [c_ for _, c_ in SIGMA_PASOS]
            if activo and sigma_hasta is not None:
                claves = claves[:sigma_hasta + 1]
            v = [st[c_]["AC_dB"]["p50"] for c_ in claves]
            lo, hi = min(v), max(v)
            ax.plot([0, lo * g], [j, j], color=col, lw=3, alpha=0.35, solid_capstyle="butt")
            if hi - lo > 0.05:
                ax.barh(j, (hi - lo) * g, left=lo * g, height=0.5, color=col)
            ax.text(max(hi, 0) * g + 0.6, j, f"{es(lo)}–{es(hi)}" if hi - lo > 0.05 else es(lo), va="center",
                    fontsize=11, color=T["tinta"] if activo else T["tinta_2"], alpha=g)
            continue
        a = st[k]["AC_dB"]
        ax.plot([0, a["p50"] * g], [j, j], color=col, lw=7 if activo else 5, solid_capstyle="butt")
        if a["p95"] - a["p5"] > 0.05 and g > 0.99:
            ax.plot([a["p5"], a["p95"]], [j, j], color=T["tinta"] if activo else T["tinta_3"], lw=1.2)
        ax.text(max(a["p50"], a["p95"] if g > 0.99 else a["p50"], 0) * (g if a["p50"] > 0 else 1) + 0.6, j,
                es(a["p50"]), va="center", fontsize=11, color=T["tinta"] if activo else T["tinta_2"],
                weight="semibold" if activo else "regular", alpha=max(g, 0.0))


def panel_pulso(L, T, P, cursor_ms, key="fir", alpha=1.0):
    fr = P.r["fir"]
    d = fr["designs"][key]["rec_t"]
    titulo = "Señal recibida a 3 m"
    L.tarjeta(T, X0P, Y_C1, WP, H_C1, alpha)
    _tit_tarjeta(L, T, X0P, Y_C1, titulo, "Pa por Pa de entrada · arreglo mostrado", alpha)
    ax = L.ax(X0P + 58, Y_C1 + 74, WP - 84, H_C1 - 116)
    tt = 1000 * fr["t"]
    ta = 1000 * (datos.ac.PULSE_T0 + fr["tau"])
    ax.plot(tt, d["target"], color=T["tinta_2"], lw=1.1, ls=(0, (3, 2)), alpha=alpha)
    ax.plot(tt, d["dark"], color=T["previo"], lw=1.4, alpha=alpha)
    ax.plot(tt, d["bright"], color=T["acento"], lw=2.0, alpha=alpha)
    ax.axvline(cursor_ms, color=T["tinta"], lw=1.0, alpha=0.8 * alpha)
    ax.set_xlim(ta - 4, ta + 5)
    ax.set_ylim(-1.2, 1.25)
    k = int(np.argmax(d["bright"]))
    ax.text(tt[k] + 0.35, d["bright"][k], "zona brillante", color=T["acento"], fontsize=10, weight="semibold",
            va="center", alpha=alpha)
    ax.text(ta + 4.8, 0.12, f"zona oscura ({datos.ac.DARK_DEG:g}°)", color=T["tinta_2"], fontsize=9.5, ha="right",
            alpha=alpha)
    ax.text(ta + 4.8, -0.95, "discontinua: pulso de entrada retrasado", color=T["tinta_3"], fontsize=9.5, ha="right",
            alpha=alpha)
    ax.set_xlabel("tiempo desde la entrada del pulso [ms]", color=T["tinta_3"], fontsize=10.5, labelpad=2,
                  alpha=alpha)
    ax.set_yticks([-1, 0, 1])
    ax.set_yticklabels(["−1", "0", "1"])
    _estilo(ax, T, alpha=alpha)


def panel_fir(L, T, P, alpha=1.0):
    fr = P.r["fir"]
    h_ = fr["designs"]["fir"]["h"]
    L.tarjeta(T, X0P, Y_C2, WP, H_C2, alpha)
    _tit_tarjeta(L, T, X0P, Y_C2, "Respuesta al impulso de cada FIR", "99 % de la energía · color: signo y amplitud",
                 alpha)
    ax = L.ax(X0P + 58, Y_C2 + 74, WP - 84, H_C2 - 106)
    tms = 1000 * np.arange(h_.shape[0]) / fr["fs"]
    e = np.cumsum((h_ ** 2).sum(axis=1))
    e /= e[-1]
    m = (tms >= tms[np.searchsorted(e, 0.005)]) & (tms <= tms[np.searchsorted(e, 0.995)])
    vmax = np.abs(h_).max()
    ax.imshow(h_[m].T, aspect="auto", origin="lower", extent=(tms[m][0], tms[m][-1], 0.5, 16.5), cmap=T["cmap"],
              vmin=-vmax, vmax=vmax, interpolation="nearest", alpha=alpha)
    ax.axvline(1000 * fr["latency_s"], color=T["tinta"], lw=0.9, ls=(0, (3, 2)), alpha=alpha)
    ax.text(1000 * fr["latency_s"] + 0.1, 16.2, f"latencia {es(1000 * fr['latency_s'])} ms", color=T["tinta"],
            fontsize=9.5, va="top", alpha=alpha)
    ax.set_xlabel("tiempo [ms]", color=T["tinta_3"], fontsize=10.5, labelpad=2, alpha=alpha)
    ax.set_ylabel("altavoz", color=T["tinta_3"], fontsize=10.5, alpha=alpha)
    ax.set_yticks([1, 8, 16])
    _estilo(ax, T, grid_y=False, alpha=alpha)


def panel_nivel_eq(L, T, P, mezcla, alpha=1.0):
    st = P.st["fir_eq"]
    lno, leq = np.array(st["level_third_no_eq"]), np.array(st["level_third_eq"])
    L.tarjeta(T, X0P, Y_C1, WP, H_C1, alpha)
    _tit_tarjeta(L, T, X0P, Y_C1, "Nivel en la zona brillante", "mediana de 80 arreglos · Pa por Pa de entrada", alpha)
    ax = L.ax(X0P + 58, Y_C1 + 74, WP - 84, H_C1 - 116)
    ax.semilogx(lno[:, 0], lno[:, 1], color=T["previo"], lw=1.8, marker="o", ms=3, alpha=alpha)
    ycur = lno[:, 1] + (leq[:, 1] - lno[:, 1]) * mezcla
    ax.semilogx(leq[:, 0], ycur, color=T["acento"], lw=2.2, marker="o", ms=3.5, alpha=alpha)
    ax.axhline(1.0, color=T["tinta_2"], lw=1, ls=(0, (3, 2)), alpha=alpha)
    ax.axvline(200, color=T["tinta_3"], lw=1, ls=":", alpha=alpha)
    ax.text(206, 0.06, "la ecualización empieza en 200 Hz", fontsize=9.5, color=T["tinta_3"], alpha=alpha)
    ax.text(4000, 1.06, "objetivo: 1 Pa por Pa", fontsize=9.5, color=T["tinta_2"], ha="right", alpha=alpha)
    ax.text(1250, lno[np.argmin(np.abs(lno[:, 0] - 1250)), 1] - 0.16, "sin ecualizar", fontsize=9.5,
            color=T["tinta_3"], ha="center", alpha=alpha)
    ax.text(500, ycur[np.argmin(np.abs(leq[:, 0] - 500))] + 0.08, "con ecualización", fontsize=10,
            color=T["acento"], weight="semibold", ha="center", alpha=alpha * mezcla)
    ax.set_xticks([125, 250, 500, 1000, 2000, 4000])
    ax.set_xticklabels(["125", "250", "500", "1k", "2k", "4k"])
    ax.minorticks_off()
    ax.set_ylim(0, 1.2)
    ax.set_xlabel("frecuencia, tercios de octava [Hz]", color=T["tinta_3"], fontsize=10.5, labelpad=2, alpha=alpha)
    ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(["0", "0,5", "1"])
    _estilo(ax, T, alpha=alpha)


def panel_pulso_eq(L, T, P, cursor_ms, alpha=1.0):
    fr = P.r["fir"]
    d_no, d_eq = fr["designs"]["fir"]["rec_t"], fr["designs"]["fir_eq"]["rec_t"]
    L.tarjeta(T, X0P, Y_C2, WP, H_C2, alpha)
    _tit_tarjeta(L, T, X0P, Y_C2, "Pulso recibido en la zona brillante", "Pa por Pa de entrada · arreglo mostrado",
                 alpha)
    ax = L.ax(X0P + 58, Y_C2 + 74, WP - 84, H_C2 - 106)
    tt = 1000 * fr["t"]
    ta = 1000 * (datos.ac.PULSE_T0 + fr["tau"])
    ax.plot(tt, d_eq["target"], color=T["tinta_2"], lw=1.1, ls=(0, (3, 2)), alpha=alpha)
    ax.plot(tt, d_no["bright"], color=T["previo"], lw=1.4, alpha=alpha)
    ax.plot(tt, d_eq["bright"], color=T["acento"], lw=2.0, alpha=alpha)
    ax.axvline(cursor_ms, color=T["tinta"], lw=1.0, alpha=0.8 * alpha)
    ax.set_xlim(ta - 4, ta + 5)
    ax.set_ylim(-1.2, 1.25)
    ax.text(ta + 4.8, 0.55, "con ecualización", color=T["acento"], fontsize=10, weight="semibold", ha="right",
            alpha=alpha)
    ax.text(ta + 4.8, 0.25, "sin ecualizar", color=T["tinta_3"], fontsize=9.5, ha="right", alpha=alpha)
    ax.text(ta + 4.8, -0.95, "discontinua: pulso de entrada retrasado", color=T["tinta_3"], fontsize=9.5,
            ha="right", alpha=alpha)
    ax.set_yticks([-1, 0, 1])
    ax.set_yticklabels(["−1", "0", "1"])
    _estilo(ax, T, alpha=alpha)


def etiquetas_escena(L, T, E, P, plano_actual):
    geo = P.r["geo"]
    tb = P.theta[geo.bright]
    u = np.deg2rad(tb.mean())
    if plano_actual.startswith("cerca"):
        return
    p = E.a_pantalla([[3.32 * np.cos(u), 3.32 * np.sin(u), 0.02]])[0]
    caja = CAJA_PORTADA if plano_actual.startswith("portada") else CAJA
    L.txt(min(p[0] + 10, caja[2] - 170), p[1] - 10, "zona brillante · 115°", 15, T["acento"], weight="semibold",
          va="bottom")
    q = E.a_pantalla([[0.0, 0.0, -0.09]])[0]  # bajo el centro del arreglo, sobre la pantalla
    L.txt(q[0], q[1] + 4, "16 × PC68-4", 13.5, T["tinta_2"], ha="center", va="top")
    e = E.a_pantalla(E.esquinas_corte[:2]).mean(axis=0)
    L.txt(e[0], e[1] - 6, "plano del corte vertical (recuadro inferior)", 12, T["tinta_3"], ha="center", va="bottom")


# =========================================================================== un cuadro
class Render:
    def __init__(self, P: Prep, ow=1920, oh=1080, tema=TEMA):
        self.P, self.ow, self.oh = P, ow, oh
        self.T = TEMAS[tema]
        self.E = escena.Escena(P.r, self.T, size=(ow, oh))
        self.PL = planos(self.E, P)
        yy, xx = np.mgrid[0:oh, 0:ow]
        d = np.sqrt(((xx / ow - 0.42) / 0.62) ** 2 + ((yy / oh - 0.55) / 0.62) ** 2)
        vin = np.clip((d - 0.85) / 0.6, 0, 1) ** 2 * 0.35
        # fuera de la zona de la escena (detrás y alrededor de las tarjetas) la escena se funde con el fondo
        sx, sy = ow / W, oh / H
        fx = np.clip((xx - 1330 * sx) / (24 * sx), 0, 1)
        fy = np.clip((yy - 880 * sy) / (24 * sy), 0, 1)
        self.vin_y = np.maximum(vin, fy)[..., None]
        self.fx = fx[..., None]
        self.fondo = np.array(matplotlib.colors.to_rgb(self.T["fondo"])) * 255

    def cuadro(self, t: float) -> np.ndarray:
        P, T, E = self.P, self.T, self.E
        i, b, tau = bloque_en(t)
        k = b["key"]
        zh, zv, (lim, es_pulso), fuente = campo_en(P, t)
        a_, b_, m_ = camara_en(t)
        cerca = (m_ if b_.startswith("cerca") else 0.0) + ((1 - m_) if a_.startswith("cerca") else 0.0)
        E.campo(zh, lim, alfa_cercano=0.55 * (1 - cerca))  # en el cercano el gris se aparta para ver los conos
        E.ver_contorno(cerca < 0.5)
        dys, factor, anillos = cono_en(P, t)
        E.excursion(dys)
        E.anillos_xmax(anillos and tau > 3.5, escena_xmax := datos.ac.XMAX * factor)
        plano_actual, _ = poner_camara(E, self.PL, t)
        img = E.imagen().astype(float)
        wx = 0.0 if k in ("gancho", "portada") else (rampa(tau, 0.0, 0.5) if k == "normal" else 1.0)
        vineta = np.maximum(self.vin_y, self.fx * wx)
        img = img * (1 - vineta) + self.fondo * vineta
        L = Lienzo(self.ow, self.oh)
        self._capa(L, t, i, b, tau, k, zv, lim, es_pulso, fuente, plano_actual, factor, escena_xmax)
        ov = L.rgba().astype(float) / 255.0
        a = ov[..., 3:4]
        out = img * (1 - a) + ov[..., :3] * 255 * a
        return np.clip(out, 0, 255).astype(np.uint8)

    def _capa(self, L, t, i, b, tau, k, zv, lim, es_pulso, fuente, plano_actual, factor, x_lim):
        P, T, c = self.P, self.T, self.P.c
        fr = P.r["fir"]
        s = P.F["normal"]["s"] if not es_pulso else P.cp["fir"]["s"]
        z = P.F["normal"]["z"] if not es_pulso else P.cp["fir"]["z"]
        if zv.shape != (z.size, s.size):
            s, z = P.F["normal"]["s"], P.F["normal"]["z"]
        corte(L, T, zv, lim, s, z)
        if es_pulso:
            dur = (BLOQUES[0]["dur"] + BLOQUES[1]["dur"]) if k in ("gancho", "portada") else 12.0
            barra_color(L, T, lim, "presión instantánea [Pa por Pa de entrada]",
                        f"pulso ralentizado ≈ {es(round(P.lentitud(dur), -1), 0)} veces")
        else:
            f = P.st[fuente[1]]["f_Hz"]
            barra_color(L, T, lim, "presión instantánea / nivel RMS de la zona brillante",
                        f"onda ralentizada: 1 ciclo de {_fmt_f(f)} = 1 s")
        etiquetas_escena(L, T, self.E, P, plano_actual)
        if k == "gancho":
            return
        if k == "portada":
            p = c["portada"]
            a1, a2, a3 = rampa(tau, 0.3, 0.6), rampa(tau, 0.9, 0.6), rampa(tau, 1.6, 0.6)
            L.txt(M, 330, p["titulo"], 66, T["tinta"], weight="semibold", alpha=a1)
            L.txt(M, 420, "Un arreglo de 16 altavoces que dirige", 28, T["tinta_2"], alpha=a2)
            L.txt(M, 460, "el sonido hacia una zona a 115°", 28, T["tinta_2"], alpha=a2)
            L.barra(M, 528, 64, 5, T["acento"], a3)
            for j, linea in enumerate(p["datos"].split("  ·  ")):
                L.txt(M, 552 + 28 * j, linea, 17, T["tinta_3"], alpha=a3)
            return
        if k == "resumen":
            rs = c["resumen"]
            L.txt(M, 58, "RESUMEN", 15, T["acento"], weight="semibold", alpha=rampa(tau, 0.3))
            L.txt(M, 84, rs["titulo"], 42, T["tinta"], weight="semibold", alpha=rampa(tau, 0.3))
            for j, linea in enumerate(rs["lineas"]):
                L.txt(M, 148 + 30 * j, linea, 20, T["tinta"] if j == 0 else T["tinta_2"],
                      alpha=rampa(tau, 1.0 + 1.3 * j))
            panel_contraste(L, T, P, None, 1.0, todos=True)
            rob, pin = P.st["robust_real"]["AC_dB"]["p50"], P.st["pinv_real"]["AC_dB"]["p50"]
            numero(L, T, pin + (rob - pin) * ease((tau - 0.6) / 1.6), "dB",
                   "contraste con altavoces reales, 1 kHz (PM robusto)")
            return
        # ------------- etapas
        ck = "sigma" if k == "sigma" else k
        cc = c[ck]
        previo_b = BLOQUES[i - 1]["key"] if i > 0 else None
        prev_c = (NUMERO_ETAPA[previo_b], c[previo_b]) if previo_b in NUMERO_ETAPA else None
        bloque_titulo(L, T, NUMERO_ETAPA[k], cc, tau, prev_c)
        # número clave con contador
        val, prev_val, pie, rango, nd, unidad = self._numero(k, tau)
        g = ease((tau - 0.6) / 1.4)
        numero(L, T, prev_val + (val - prev_val) * g, unidad, pie, rango if g > 0.99 else None, nd)
        # tarjetas
        tipo = "arm" if k in ARMONICAS or k == "sigma" else k
        tipo_prev = ("arm" if (previo_b in ARMONICAS or previo_b == "sigma") else previo_b)
        a_t = rampa(tau, 0.0, 0.5) if tipo != tipo_prev else 1.0
        crece = ease((tau - 0.6) / 1.4)
        if tipo == "arm":
            key = fuente[1]
            kprev = self._arm_previa(t)
            m = ease((tau - self._t_paso(k, tau) - 0.3) / 1.2)
            C, Cp = P.curvas[key], P.curvas[kprev] if kprev else None
            cur = C["cur"] if Cp is None else Cp["cur"] + (C["cur"] - Cp["cur"]) * m
            band = C["band"]
            if band is not None and Cp is not None and Cp["band"] is not None:
                band = tuple(pb + (cb - pb) * m for pb, cb in zip(Cp["band"], band))
            panel_receptores(L, T, P, cur, band, Cp["cur"] if Cp is not None else None, a_t)
            st = P.st[key]
            dp = P.st[kprev]["drive_db"] if kprev else None
            d = st["drive_db"] if dp is None else dp + (st["drive_db"] - dp) * m
            panel_senales(L, T, d, st["q"], 2 * np.pi * t, dp, st.get("q_max_db"), a_t)
            sh = None
            if k == "sigma":
                sh = max(j for j, (t0, _) in enumerate(SIGMA_PASOS) if tau >= t0)
            panel_contraste(L, T, P, ck, crece, sigma_hasta=sh)
            # rótulos de los planos cercanos
            if plano_actual.startswith("cerca") and factor:
                ex = cc.get("excursion", "")
                fac = es(factor, 2 if factor < 1 else 0)
                L.tarjeta(T, 300, 800, 920, 64)
                if k == "pinv_nominal":
                    L.txt(320, 812, f"Movimiento de los conos ×{fac} (reducido)", 15, T["tinta"], weight="semibold")
                    L.txt(320, 836, ex, 13.5, T["tinta_2"])
                else:
                    L.txt(320, 812, f"Movimiento de los conos ×{fac} · anillo blanco: Xmax = "
                          f"{es(1000 * datos.ac.XMAX)} mm, también ×{fac}", 15, T["tinta"], weight="semibold")
                    L.txt(320, 836, ex, 13.5, T["tinta_2"])
        elif tipo == "fir":
            ms = 1000 * fuente[2]
            panel_pulso(L, T, P, ms, alpha=a_t)
            panel_fir(L, T, P, alpha=a_t)
            panel_contraste(L, T, P, "fir", crece)
        elif tipo == "fir_eq":
            ms = 1000 * fuente[2]
            panel_nivel_eq(L, T, P, ease((tau - 1.0) / 2.0), alpha=a_t)
            panel_pulso_eq(L, T, P, ms, alpha=a_t)
            panel_contraste(L, T, P, "fir_eq", crece)

    def _t_paso(self, k, tau):
        if k == "sigma":
            return max(t0 for t0, _ in SIGMA_PASOS if tau >= t0)
        return 0.0

    def _arm_previa(self, t):
        """Clave del campo armónico mostrado justo antes de la etapa (o del paso de σ) actual."""
        i, b, tau = bloque_en(t)
        t0 = b["t0"] + self._t_paso(b["key"], tau)
        if t0 - 1e-3 <= 0:
            return None
        f = fuente_campo(self.P, t0 - 1e-3)
        return f[1] if f[0] == "arm" and f[1] != fuente_campo(self.P, t)[1] else None

    def _numero(self, k, tau):
        P, c = self.P, self.P.c
        if k == "sigma":
            j = max(jj for jj, (t0, _) in enumerate(SIGMA_PASOS) if tau >= t0)
            vals = c["sigma"]["numero"]
            g0 = SIGMA_PASOS[j][0]
            prev = vals[j - 1] if j > 0 else P.st["xmax_125"]["AC_dB"]["p50"]
            g = ease((tau - g0 - 0.6) / 1.4) if j > 0 else 1.0
            v = prev + (vals[j] - prev) * g if j > 0 else vals[0]
            pie = c["sigma"]["pie"][j if (j == 0 or g >= 0.5) else j - 1]
            return v, v, pie, None, 1, "dB"
        cc = c[k]
        orden = [kk for kk, _ in FILAS]
        j = orden.index(k)
        if k == "fir_eq":
            prev = 100 * P.st["fir"]["pulse_err_p50"]
        elif j == 0:
            prev = 0.0
        else:
            pk = orden[j - 1]
            prev = (c["sigma"]["numero"][-1] if pk == "sigma" else c[pk]["numero"])
        return cc["numero"], prev, cc["pie"], cc.get("rango"), cc.get("nd", 1), cc["unidad"]


def _fmt_f(f):
    return f"{es(f / 1000, 0)} kHz" if f >= 1000 else f"{f:g} Hz"


# =========================================================================== salidas
FOTOGRAMAS = {"portada": None, "etapa1": ("normal", 8.0), "etapa2": ("pinv_nominal", 7.5),
              "etapa3": ("pinv_real", 8.0), "etapa4": ("tikhonov_real", 8.0), "etapa5": ("robust_real", 8.0),
              "etapa6": ("xmax_125", 7.5), "etapa7": ("sigma", 11.5), "etapa8": ("fir", 8.8),
              "etapa9": ("fir_eq", 9.0), "resumen": ("resumen", 10.5)}


def t_de(nombre):
    if nombre == "portada":
        return BLOQUES[1]["t0"] + 2.5  # título completo y el pulso a mitad de camino hacia 115°
    k, tau = FOTOGRAMAS[nombre]
    b = next(b for b in BLOQUES if b["key"] == k)
    return b["t0"] + tau


def manifiesto(P: Prep) -> dict:
    """Todo número y texto que aparece en pantalla (salvo marcas de ejes), para el test."""
    st = P.st
    filas = {}
    for k, _ in FILAS:
        if k == "sigma":
            filas[k] = [st[c_]["AC_dB"]["p50"] for _, c_ in SIGMA_PASOS]
        else:
            filas[k] = {q: st[k]["AC_dB"][q] for q in ("p5", "p50", "p95")}
    return {"contenido": P.c, "contraste_filas": filas,
            "escalas": {"armonico_lim": LIM, "pulso_lim": LIM_T,
                        "pulso_lentitud_etapas": round(P.lentitud(12.0), -1),
                        "pulso_lentitud_inicio": round(P.lentitud(BLOQUES[0]["dur"] + BLOQUES[1]["dur"]), -1),
                        "pulso_ventana_s": P.ventana},
            "conos": {"factor": FACTOR_CONO, "xmax_m": datos.ac.XMAX,
                      "excursion_pico_max_m": {k: P.X[k]["peak_max_m"] for k in FACTOR_CONO}},
            "geometria_altavoz_m": escena.geometria(P.r["a"]), "duracion_s": duracion_total(), "fps": FPS}


def _json(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    raise TypeError(type(o))


def video(P, ow, oh, salida: Path, desde=0.0, hasta=None):
    R = Render(P, ow, oh)
    n0 = int(round(desde * FPS))
    n1 = int(round((hasta if hasta is not None else duracion_total()) * FPS))
    cmd = ["ffmpeg", "-loglevel", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{ow}x{oh}", "-r",
           str(FPS), "-i", "-", "-c:v", "libx264", "-preset", "slow", "-crf", "20", "-pix_fmt", "yuv420p",
           "-movflags", "+faststart", str(salida)]
    pr = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    t_ini = time.time()
    for n in range(n0, n1):
        pr.stdin.write(R.cuadro(n / FPS).tobytes())
        if (n - n0) % 150 == 0:
            el = time.time() - t_ini
            print(f"[{salida.name}] cuadro {n - n0}/{n1 - n0}  {el / max(n - n0, 1):.2f} s/cuadro", flush=True)
    pr.stdin.close()
    pr.wait()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=int, default=1080, choices=[720, 1080, 2160])
    ap.add_argument("--solo-fotogramas", action="store_true")
    ap.add_argument("--storyboard", action="store_true")
    ap.add_argument("--medir", type=int, default=0)
    ap.add_argument("--instantes", default="")
    ap.add_argument("--trabajos", type=int, default=2)
    ap.add_argument("--segmento", default="")  # "i/n" (uso interno)
    ap.add_argument("--salida", default="")
    a = ap.parse_args()
    ow, oh = {720: (1280, 720), 1080: (1920, 1080), 2160: (3840, 2160)}[a.res]
    if a.segmento:
        i, n = map(int, a.segmento.split("/"))
        P = Prep()
        tot = duracion_total()
        cortes = np.round(np.linspace(0, tot * FPS, n + 1)) / FPS
        video(P, ow, oh, Path(a.salida), cortes[i], cortes[i + 1])
        return
    P = Prep()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "textos.json").write_text(json.dumps(manifiesto(P), ensure_ascii=False, indent=1, default=_json) + "\n",
                                     encoding="utf-8")
    (OUT / "storyboard.md").write_text(storyboard(P), encoding="utf-8")
    if a.storyboard:
        return
    if a.medir:
        R = Render(P, ow, oh)
        ts = np.linspace(5, duracion_total() - 5, a.medir)
        R.cuadro(ts[0])
        t0 = time.time()
        for t in ts:
            R.cuadro(float(t))
        print(f"{ow}x{oh}: {(time.time() - t0) / a.medir:.2f} s por cuadro")
        return
    if a.instantes:
        R = Render(P, ow, oh)
        d = OUT / "revision"
        d.mkdir(exist_ok=True)
        for s in a.instantes.split(","):
            Image.fromarray(R.cuadro(float(s))).save(d / f"t{float(s):07.2f}.png")
            print(d / f"t{float(s):07.2f}.png")
        return
    R = Render(P, 1920, 1080)
    d = OUT / "fotogramas"
    d.mkdir(exist_ok=True)
    for nombre in FOTOGRAMAS:
        Image.fromarray(R.cuadro(t_de(nombre))).save(d / f"{nombre}.png", optimize=True)
        print(d / f"{nombre}.png", flush=True)
    del R
    if a.solo_fotogramas:
        return
    # video por segmentos en paralelo y concatenación sin recodificar
    n = max(a.trabajos, 1)
    segs = [OUT / f"_seg{i}.mp4" for i in range(n)]
    procs = [subprocess.Popen([sys.executable, __file__, "--res", str(a.res), "--segmento", f"{i}/{n}", "--salida",
                               str(s)]) for i, s in enumerate(segs)]
    if any(p.wait() for p in procs):
        raise SystemExit("falló un segmento")
    lista = OUT / "_segs.txt"
    lista.write_text("".join(f"file '{s.name}'\n" for s in segs))
    nombre = "campo_pro.mp4" if a.res == 1080 else f"campo_pro_{oh}p.mp4"
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-f", "concat", "-safe", "0", "-i", str(lista), "-c", "copy",
                    "-movflags", "+faststart", str(OUT / nombre)], check=True, cwd=OUT)
    for s in segs:
        s.unlink()
    lista.unlink()
    print(OUT / nombre)
    if a.res == 1080:
        vista_previa(OUT / nombre, OUT / "vista_previa.gif")


def vista_previa(mp4: Path, gif: Path, tramos=((0, 4), (59, 62), (72.5, 75.5), (96, 100))):
    """GIF para el README: el pulso del gancho, PM robusto, los conos frente a Xmax y el pulso con FIR.
    Paleta reducida (colores aproximados); la referencia es el MP4."""
    cad = ";".join(f"[0:v]trim={a_}:{b_},setpts=PTS-STARTPTS[t{i}]" for i, (a_, b_) in enumerate(tramos))
    une = "".join(f"[t{i}]" for i in range(len(tramos)))
    filtro = (f"{cad};{une}concat=n={len(tramos)}:v=1,fps=10,scale=800:-1:flags=lanczos,split[x][y];"
              "[x]palettegen=max_colors=128:stats_mode=diff[p];[y][p]paletteuse=dither=bayer:bayer_scale=4")
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-i", str(mp4), "-filter_complex", filtro, str(gif)],
                   check=True)
    print(gif)


def storyboard(P) -> str:
    c = P.c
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
    cab = (f"# Storyboard de la animación (generado por `render.py`)\n\n"
           f"Duración total: {es(duracion_total(), 0)} s ({int(duracion_total() // 60)} min "
           f"{es(duracion_total() % 60, 0)} s) a {FPS} fps. Escala temporal: campo armónico, 1 ciclo = 1 s; pulso "
           f"de las etapas 8 y 9, ralentizado ≈ {es(round(P.lentitud(12.0), -1), 0)} veces; pulso del gancho y la "
           f"portada, ≈ {es(round(P.lentitud(BLOQUES[0]['dur'] + BLOQUES[1]['dur']), -1), 0)} veces. Todas las "
           "cifras salen de `contenido.etapas()`, que lee los resultados del repositorio.\n\n")
    return cab + "\n".join(filas) + "\n"


if __name__ == "__main__":
    main()
