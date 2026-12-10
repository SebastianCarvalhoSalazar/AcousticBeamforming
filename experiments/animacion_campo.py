"""Animación del campo de presión del arreglo, de la radiación sin control al diseño final.

Recorre, con el mismo modelo y los mismos datos que el resto del repositorio, los pasos del
proyecto. Etapas (1 kHz salvo la de Xmax, que es a 125 Hz):

1. Radiación sin control: misma tensión y fase en los 16 PC68-4 nominales.
2. Método original: pressure matching sin regularizar (pinv), fuentes nominales.
3. El mismo filtro con fuentes reales (banco σ_Bl = 30,6 %).
4. Tikhonov β = 10⁻³ con fuentes reales.
5. PM robusto con fuentes reales.
6. 125 Hz con Xmax = 2,0 mm impuesto (ficha técnica del fabricante).
7. El filtro robusto, diseñado con σ_Bl = 30,6 %, evaluado con σ_Bl = 2, 5, 10 y 30,6 %.

Modelo: pistones en pantalla infinita (y = 0), campo lejano de cada pistón, sin acoplamiento
mutuo (``propagation.baffled_piston``). La región a menos de 10·max(a, ka²/2) de una fuente queda
fuera de la validez del modelo y se dibuja en gris. Las fuentes reales son arreglos simulados del
banco (no medidos). Cada etapa con fuentes reales muestra UN arreglo de evaluación (40–119), el
de contraste más cercano a la mediana del PM robusto; las cifras del panel derecho son medianas
y percentiles 5–95 sobre los 80 arreglos de evaluación.

El campo se dibuja como presión instantánea Re{p·e^{jωt}}, normalizada al nivel RMS de la zona
brillante de esa etapa, en dos planos: el horizontal z = 0 (el de control) y el vertical que
es paralelo a la pantalla en y = 3,5 m (borde del dominio), donde se ve cómo se abre el haz en altura.

Uso: python experiments/animacion_campo.py [--frames N] → results/animacion/campo.mp4 y etapas.json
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


def compute() -> dict:
    banks = {s: load_source_bank(BANKS / f"pc68_sigma_bl_{s}.npz") for s in SIGMAS}
    bank = banks["306"]
    air = bank.metadata["air"]
    c, rho, a = air["c"], air["rho"], bank.radius
    geo = beam_geometry(spacing=SPACING, beam_deg=BEAM_DEG)
    mu, var = bank.gain_statistics(EST)
    i1k, i125 = bank.freq_index(1000.0), bank.freq_index(125.0)
    xdesign = design_array(bank, geo, 1.0, "robust", n_estimation=40, limits={"xmax_m": XMAX}, enforce_limits=True)

    def H_at(f):
        return baffled_piston(geo.sources, geo.receivers, f, a, c=c, rho=rho)

    def stats(q, H, gains):
        P = (gains * q) @ H.T
        ac = [acoustic_contrast_db(p, geo.bright) for p in P]
        lv = [_bright_rms(p, geo.bright) for p in P]
        return {"AC_dB": {k: float(np.percentile(ac, v)) for k, v in (("p5", 5), ("p50", 50), ("p95", 95))},
                "bright_rms_pa_p50": float(np.median(lv))}

    H1 = H_at(1000.0)
    G1 = bank.gains[EVAL][:, :, i1k]
    q_rob = pressure_matching_robust(H1, geo.target, mu[i1k], float(var[i1k]))
    # arreglo representativo: contraste del robusto más cercano a la mediana
    ac_rob = np.array([acoustic_contrast_db(p, geo.bright) for p in (G1 * q_rob) @ H1.T])
    k_rep = int(np.argmin(np.abs(ac_rob - np.median(ac_rob))))
    q_pinv = pressure_matching_pinv(H1, geo.target)
    q_tik = pressure_matching_tikhonov(H1, geo.target, 1e-3)
    q_uni = np.full(geo.sources.shape[0], 1.0 + 0j)  # misma tensión y fase: q_i iguales (fuentes nominales)
    ones = np.ones((1, geo.sources.shape[0]))
    st = []

    def add(key, title, text, f, q, gains_eval, gain_shown, **extra):
        H = H_at(f)
        s = stats(q, H, gains_eval)
        st.append({"key": key, "title": title, "text": text, "f_Hz": f, "q": q, "g": gain_shown, **s,
                   "gains_eval": gains_eval,
                   "nominal_only": gains_eval.shape[0] == 1, **extra})

    add("normal", "1. Radiación sin control",
        "Misma tensión y fase en los 16 altavoces: el haz sale perpendicular a la pantalla (90°), no hacia la zona brillante (115°).",
        1000.0, q_uni, ones, ones[0])
    add("pinv_nominal", "2. Método original: pressure matching sin regularizar (pinv)",
        "El método del código original, con la geometría del proyecto: con altavoces idénticos (nominales) concentra la energía en la zona brillante.",
        1000.0, q_pinv, ones, ones[0])
    add("pinv_real", "3. El mismo filtro con altavoces reales (σ_Bl = 30,6 %)",
        "Las diferencias entre unidades (Bl, Mms, Cms, Rms, Re) bastan para destruir el control: H está mal condicionada.",
        1000.0, q_pinv, G1, G1[k_rep])
    add("tikhonov_real", "4. Regularización de Tikhonov (β = 10⁻³), altavoces reales",
        "Limitar el esfuerzo del arreglo recupera parte del contraste, con un β elegido a mano.",
        1000.0, q_tik, G1, G1[k_rep])
    add("robust_real", "5. Pressure matching robusto, altavoces reales",
        "La regularización sale de la estadística de las ganancias de los altavoces (arreglos 0–39): sin ajustar parámetros.",
        1000.0, q_rob, G1, G1[k_rep])
    G125 = bank.gains[EVAL][:, :, i125]
    add("xmax_125", "6. 125 Hz con Xmax = 2,0 mm impuesto",
        "A baja frecuencia el límite es la excursión del cono: el filtro se acota para que la excursión del percentil 95 quede en Xmax, y el nivel logrado baja.",
        125.0, xdesign.q[i125], G125, G125[k_rep])
    for s in SIGMAS:
        Gs = banks[s].gains[EVAL][:, :, i1k]
        add(f"sigma_{s}", "7. Diseño final: σ_Bl = 30,6 %, desempeño como intervalo",
            "El mismo filtro robusto (diseñado con 30,6 %) evaluado con otro σ_Bl real: "
            "σ_Bl = " + f"{banks[s].metadata['sigma_rel']['bl'] * 100:g}".replace(".", ",") + " %.",
            1000.0, q_rob, Gs, Gs[k_rep], sigma_bl=banks[s].metadata["sigma_rel"]["bl"])
    return {"geo": geo, "a": a, "c": c, "rho": rho, "stages": st, "k_rep": k_rep + EVAL.start,
            "xdesign_level_p50_125": xdesign.performance[i125]["actual"]["bright_rms_pa"]["p50"]}



INK, MUTED, GRID = "#333333", "#666666", "#e6e6e6"
NEAR_GRAY = "#d9d9d9"
LIM = 2.0  # escala de color: ±2 veces el nivel RMS de la zona brillante (se satura por fuera)
SHORT = {"normal": "Sin control", "pinv_nominal": "pinv, nominales", "pinv_real": "pinv, reales",
         "tikhonov_real": "Tikhonov, reales", "robust_real": "Robusto, reales", "xmax_125": "Xmax, 125 Hz",
         "sigma": "Robusto, σ_Bl 2–30,6 %"}


def _es(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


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
    if st["nominal_only"]:
        return None
    H = baffled_piston(geo.sources, geo.receivers, st["f_Hz"], r["a"], c=r["c"], rho=r["rho"])
    P = (st["gains_eval"] * st["q"]) @ H.T
    ref = np.sqrt(np.mean(np.abs(P[:, geo.bright]) ** 2, axis=1, keepdims=True))
    d = 20 * np.log10(np.abs(P) / ref)
    return np.percentile(d, 5, axis=0), np.percentile(d, 95, axis=0)


def render(r: dict, out: Path, fps: int = 20, period_frames: int = 20, hold_s: float = 4.5,
           sigma_s: float = 3.0, still: bool = False) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import animation
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("div", ["#1b4f8f", "#257de0", "#efefef", "#ec4647", "#9e2223"])
    cmap.set_bad(NEAR_GRAY)
    flds, (X, Y), V3 = fields(r)
    geo = r["geo"]
    theta = np.degrees(np.arctan2(geo.receivers[:, 1], geo.receivers[:, 0]))
    bands = [_band_db(r, st) for st in r["stages"]]
    # secuencia de fotogramas: (índice de etapa, fase); portada = -1, cierre = -2
    seq = [(-1, 0.0)] * int(3 * fps)
    for i, st in enumerate(r["stages"]):
        n = int((sigma_s if st["key"].startswith("sigma") else hold_s) * fps)
        seq += [(i, 2 * np.pi * j / period_frames) for j in range(n)]
    seq += [(-2, 0.0)] * int(5 * fps)
    if still:
        seq = [(i, 0.6) for i in range(len(r["stages"]))]

    fig = plt.figure(figsize=(16, 9), dpi=100)
    ax3 = fig.add_axes([0.0, 0.08, 0.60, 0.80], projection="3d", computed_zorder=False)
    axr = fig.add_axes([0.66, 0.53, 0.31, 0.30])
    axb = fig.add_axes([0.74, 0.10, 0.23, 0.33])
    t_title = fig.text(0.03, 0.95, "", fontsize=19, color=INK, weight="bold", va="top")
    t_text = fig.text(0.03, 0.905, "", fontsize=12.5, color=MUTED, va="top", wrap=True)
    t_foot = fig.text(0.03, 0.02, "Modelo: pistones en pantalla infinita (y = 0), campo lejano de cada pistón, sin acoplamiento "
                      "mutuo. Gris: a menos de 10·max(a, ka²/2) de una fuente, fuera de la validez del modelo. Altavoces reales: "
                      "arreglos simulados (no medidos).", fontsize=9, color=MUTED)
    norm = plt.Normalize(-LIM, LIM)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = fig.add_axes([0.06, 0.10, 0.012, 0.25])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("Presión instantánea / nivel RMS\nde la zona brillante", fontsize=9, color=MUTED)
    cb.ax.tick_params(labelsize=8, colors=MUTED)
    cards = fig.text(0.5, 0.5, "", ha="center", va="center", fontsize=15, color=INK, linespacing=1.6)
    vis_axes = [ax3, axr, axb, cax]

    def draw_bars(upto: int):
        axb.clear()
        rows, keys = [], []
        for i, st in enumerate(r["stages"][:upto + 1]):
            key = "sigma" if st["key"].startswith("sigma") else st["key"]
            if key in keys:
                continue
            keys.append(key)
            if key == "sigma":
                sig = [s for s in r["stages"][:upto + 1] if s["key"].startswith("sigma")]
                lo = min(s["AC_dB"]["p50"] for s in sig)
                hi = max(s["AC_dB"]["p50"] for s in sig)
                rows.append((SHORT[key], lo, hi, None, None))
            else:
                rows.append((SHORT[key], st["AC_dB"]["p50"], st["AC_dB"]["p50"],
                             None if st["nominal_only"] else st["AC_dB"]["p5"],
                             None if st["nominal_only"] else st["AC_dB"]["p95"]))
        n = len(SHORT)
        for j, (lab, lo, hi, p5, p95) in enumerate(rows):
            yy = n - 1 - j
            cur = j == len(rows) - 1
            col = "#257de0" if cur else "#b3b3b3"
            if hi > lo:
                axb.barh(yy, hi - lo, left=lo, height=0.6, color=col)
                axb.text(hi + 0.6, yy, f"{_es(lo)}–{_es(hi)} dB", va="center", fontsize=8.5, color=INK)
            else:
                axb.plot([0, lo], [yy, yy], color=col, lw=5, solid_capstyle="butt")
                if p5 is not None:
                    axb.plot([p5, p95], [yy, yy], color=INK, lw=1)
                axb.text(max(lo, p95 or lo, 0) + 0.6, yy, f"{_es(lo)} dB",
                         va="center", fontsize=8.5, color=INK)
            axb.text(-9.5, yy, lab, va="center", ha="right", fontsize=9, color=INK if cur else MUTED)
        axb.axvline(0, color=MUTED, lw=0.8)
        axb.set_xlim(-9, 26)
        axb.set_ylim(-0.6, n - 0.4)
        axb.set_yticks([])
        axb.set_xlabel("Contraste acústico, mediana [dB] (barra fina: p5–p95)", fontsize=9, color=MUTED)
        axb.tick_params(labelsize=8, colors=MUTED)
        for sp in ("top", "right", "left"):
            axb.spines[sp].set_visible(False)
        axb.set_title("Avance del proyecto (1 kHz salvo Xmax)", fontsize=10, color=INK, loc="left")

    state = {"stage": None}

    def draw_stage_static(i):
        st = r["stages"][i]
        t_title.set_text(st["title"] + f"   ·   {st['f_Hz']:g} Hz")
        txt = st["text"]
        if not st["nominal_only"]:
            a_ = st["AC_dB"]
            txt += (f"\nSe muestra el arreglo simulado n.º {r['k_rep']}. Contraste sobre 80 arreglos: mediana "
                    f"{_es(a_['p50'])} dB [p5 {_es(a_['p5'])}; p95 {_es(a_['p95'])}].")
        else:
            txt += f"\nContraste: {_es(st['AC_dB']['p50'])} dB."
        if st["key"] != "normal":
            lv = st["bright_rms_pa_p50"]
            txt += f"  Nivel logrado (mediana): {_es(lv, 0 if lv >= 100 else 2 if lv < 1 else 1)} Pa de 1 Pa pedido."
        t_text.set_text(txt)
        axr.clear()
        b = bands[i]
        if b is not None:
            axr.fill_between(theta, np.maximum(b[0], -45), np.minimum(b[1], 15), color="#257de0", alpha=0.18, lw=0,
                             label="p5–p95, 80 arreglos")
        axr.plot(theta, np.clip(flds[i]["rec_db"], -45, 15), color="#257de0", lw=2, marker="o", ms=3,
                 label="arreglo mostrado" if b is not None else "altavoces nominales")
        bt = theta[geo.bright]
        axr.axvspan(bt.min() - 2.5, bt.max() + 2.5, color="#00b894", alpha=0.15, lw=0)
        axr.text(bt.mean(), 12, "zona\nbrillante", ha="center", va="top", fontsize=8, color=INK)
        axr.set_xlim(180, 0)
        axr.set_ylim(-45, 15)
        axr.set_xticks([180, 150, 115, 90, 60, 30, 0])
        axr.set_xlabel("Ángulo del receptor en el semicírculo de 3 m [°]", fontsize=9, color=MUTED)
        axr.set_ylabel("|p| re zona brillante [dB]", fontsize=9, color=MUTED)
        axr.tick_params(labelsize=8, colors=MUTED)
        axr.grid(True, color=GRID, lw=0.6)
        for sp in ("top", "right"):
            axr.spines[sp].set_visible(False)
        axr.legend(frameon=False, fontsize=8, loc="lower left")
        draw_bars(i)

    def frame(k):
        i, ph = seq[k]
        if i < 0:
            for a_ in vis_axes:
                a_.set_visible(False)
            t_foot.set_visible(False)
            t_title.set_text("")
            t_text.set_text("")
            if i == -1:
                cards.set_text("Campo de presión de un arreglo de 16 altavoces Dayton PC68-4 (separación 8,9 cm)\n"
                               "Zona brillante a 115° y 3 m; el resto del semicírculo es zona oscura\n\n"
                               "De la radiación sin control al diseño final del proyecto")
            else:
                cards.set_text("Diseño final: pressure matching robusto con σ_Bl = 30,6 %\n"
                               "Contraste a 1 kHz: 15,5 dB con σ_Bl = 30,6 % y hasta 16,9 dB si el σ_Bl real es menor\n"
                               "σ_Bl no está verificado (bloqueo B2): el desempeño se informa como intervalo\n\n"
                               "Simulación; los altavoces reales son arreglos simulados, no medidos.")
            state["stage"] = None
            return []
        cards.set_text("")
        for a_ in vis_axes:
            a_.set_visible(True)
        t_foot.set_visible(True)
        if state["stage"] != i:
            draw_stage_static(i)
            state["stage"] = i
        ax3.clear()
        F = flds[i]
        e = np.exp(1j * ph)
        ph_ = np.real(F["h"] * e)
        pv = np.real(F["v"] * e)
        # matplotlib no resuelve la intersección de superficies: mitad inferior del plano vertical, luego el
        # horizontal y al final la mitad superior (vista desde arriba)
        iz = np.searchsorted(V3[:, 0, 2], 0.0)
        lo, hi = slice(0, iz + 1), slice(iz, None)
        parts = ((pv[lo], V3[lo]), None, (pv[hi], V3[hi]))
        for zo, part in enumerate(parts):
            if part is None:
                Z, XX, YY, ZZ = ph_, X, Y, np.zeros_like(X)
            else:
                Z, P3 = part
                XX, YY, ZZ = P3[..., 0], P3[..., 1], P3[..., 2]
            fc = cmap(norm(np.clip(Z, -LIM, LIM)))
            fc[np.isnan(Z)] = matplotlib.colors.to_rgba(NEAR_GRAY)
            ax3.plot_surface(XX, YY, ZZ, facecolors=fc, rstride=1, cstride=1, linewidth=0, antialiased=False,
                             shade=False, zorder=zo + 1)
        src = geo.sources
        ax3.scatter(src[:, 0], src[:, 1], src[:, 2] + 0.02, color=INK, s=6, depthshade=False, zorder=5)
        rec = geo.receivers
        ax3.plot(rec[:, 0], rec[:, 1], rec[:, 2] + 0.02, color=INK, lw=1, zorder=5)
        rb = rec[geo.bright]
        ax3.scatter(rb[:, 0], rb[:, 1], rb[:, 2] + 0.03, color="#00b894", s=40, depthshade=False,
                    edgecolors=INK, linewidths=0.6, zorder=6)
        ax3.plot([-3.5, 3.5, 3.5, -3.5, -3.5], [0, 0, 0, 0, 0], [-1.75, -1.75, 1.75, 1.75, -1.75], color=MUTED, lw=0.8,
                 zorder=0)
        ax3.text(-3.4, 0, 1.85, "pantalla infinita (y = 0)", fontsize=8, color=MUTED)
        ub = np.array([np.cos(np.deg2rad(BEAM_DEG)), np.sin(np.deg2rad(BEAM_DEG))])
        ax3.plot([0, 3.4 * ub[0]], [0, 3.4 * ub[1]], [0.02, 0.02], color=INK, lw=1, ls="--", zorder=5)
        ax3.text(3.3 * ub[0] - 0.2, 3.3 * ub[1], 0.15, "115°", fontsize=8, color=INK, zorder=7)
        ax3.set_xlim(-3.5, 3.5)
        ax3.set_ylim(0, 3.5)
        ax3.set_zlim(-1.75, 1.75)
        ax3.set_box_aspect((7, 3.5, 3.5))
        ax3.view_init(elev=28, azim=-62)
        ax3.set_xlabel("x [m]", fontsize=9, color=MUTED)
        ax3.set_ylabel("y [m]", fontsize=9, color=MUTED)
        ax3.set_zlabel("z [m]", fontsize=9, color=MUTED)
        ax3.tick_params(labelsize=7, colors=MUTED)
        for pane in (ax3.xaxis.pane, ax3.yaxis.pane, ax3.zaxis.pane):
            pane.set_facecolor((1, 1, 1, 0))
            pane.set_edgecolor(GRID)
        return []

    if still:
        out.mkdir(parents=True, exist_ok=True)
        for k in range(len(seq)):
            frame(k)
            fig.savefig(out / f"etapa_{k + 1}.png", dpi=100)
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
        {k: v for k, v in st.items() if k not in ("q", "g", "gains_eval")} for st in r["stages"]]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--still", action="store_true", help="solo un PNG por etapa")
    args = ap.parse_args()
    r = compute()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "etapas.json").write_text(json.dumps(summary(r), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for s in r["stages"]:
        print(f"{s['key']:14s} {s['f_Hz']:6g} Hz  AC p50 {s['AC_dB']['p50']:6.2f}  nivel p50 {s['bright_rms_pa_p50']:.3g} Pa")
    print(render(r, OUT if args.still else OUT / "campo.mp4", still=args.still))
