"""Figuras del costo de elegir σ_Bl (B2) y del arreglo con otros altavoces (V4).

Solo dibuja: lee results/sigma_bl_desajuste.json y results/altavoces_v4.json, sin recalcular nada,
y escribe results/sigma_bl_desajuste.png y results/altavoces_v4.png. Regenera primero los JSON con
experiments/sigma_bl_desajuste.py y experiments/altavoces_v4.py si cambian los bancos o el método.

Uso: python experiments/figuras_b2_v4.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.sources import load_source_bank  # noqa: E402

RESULTS = ROOT / "results"
INK, GRID, MUTED = "#333333", "#e6e6e6", "#666666"
SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600")  # paleta validada, orden fijo
P_REF = 20e-6  # presión de referencia [Pa]
REW = "pc68_sigma_bl_306"
LABELS = {"dayton_pc68_4_sigma_bl_306": "PC68-4 (Dayton)", "dayton_pc83_4_sigma_bl_306": "PC83-4 (Dayton)",
          "dayton_ps95_8_sigma_bl_306": "PS95-8 (Dayton)", REW: "PC68-4 (REW, proyecto)"}


def _es(x: float, fmt: str = "g") -> str:
    return format(x, fmt).replace(".", ",").replace("-", "−")


def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False})
    return plt


def _freq_axis(ax, lo: float, hi: float) -> None:
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ticks = [t for t in (200, 500, 1000, 2000) if lo <= t <= hi]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t / 1000:g}k" if t >= 1000 else f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Frecuencia [Hz]")


def _xlim(f) -> tuple[float, float]:
    return 0.9 * min(f), 1.1 * max(f)


def fig_sigma_bl(out: Path) -> None:
    """Peor arrepentimiento y peor cambio de contraste según el σ_Bl supuesto en el diseño."""
    sys.path.insert(0, str(ROOT / "experiments"))
    import sigma_bl_desajuste as exp

    plt = _style()
    r = json.loads((RESULTS / "sigma_bl_desajuste.json").read_text(encoding="utf-8"))
    air = load_source_bank(exp.BANKS / f"{exp.NAMES[-1]}.npz").metadata.get("air", {})
    f_alias = float(air.get("c", 343.0)) / (2 * exp.SPACING)  # misma fórmula que design._check_geometry
    f = np.array(r["f"])
    lo, hi = _xlim(f)
    reales = "; ".join(_es(100 * v) for v in r["sigma_bl"].values())
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.9), sharex=True)
    for name, color in zip(r["sigma_bl"], SERIES):
        lab = f"Diseño con σ_Bl = {_es(100 * r['sigma_bl'][name])} %"
        axes[0].plot(f, r["worst_regret_pct"][name], color=color, lw=2, marker="o", ms=4, label=lab)
        axes[1].plot(f, r["worst_contrast_change_dB"][name], color=color, lw=2, marker="o", ms=4, label=lab)
    for ax in axes:
        ax.axvspan(f_alias, hi, color=GRID, alpha=0.7, lw=0)
        _freq_axis(ax, lo, hi)
    axes[0].text(f_alias * 1.06, 0.5, "aliasing\nespacial", transform=axes[0].get_xaxis_transform(),
                 fontsize=7.5, color=MUTED, va="center")
    axes[0].set_ylabel("Peor aumento del error [%]")
    axes[0].set_title(f"Error de reproducción: peor caso sobre σ real ∈ {{{reales}}} %", loc="left",
                      fontsize=9.5, color=INK)
    axes[0].legend(fontsize=8, loc="upper right")
    axes[1].set_ylabel("Peor cambio de contraste [dB]")
    axes[1].set_title("Mediana del contraste: peor caso", loc="left", fontsize=9.5, color=INK)
    fig.suptitle(f"B2 · Costo de suponer un σ_Bl equivocado en el diseño robusto "
                 f"(16 PC68-4, d = {_es(1000 * exp.SPACING)} mm)", x=0.01, ha="left", fontsize=11, color=INK)
    fig.text(0.01, 0.01, f"Diseño con la estadística de un banco, evaluación en los arreglos de otro. Gris: aliasing "
             f"espacial (> {_es(f_alias, '.0f')} Hz). Fuente: results/sigma_bl_desajuste.json.",
             fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def fig_v4(out: Path) -> None:
    """Contraste, nivel antes de Xmax y tensión para el objetivo con los cuatro bancos de V4."""
    plt = _style()
    res = json.loads((RESULTS / "altavoces_v4.json").read_text(encoding="utf-8"))
    r = res["drivers"]
    if set(r) != set(LABELS):
        raise ValueError(f"altavoces_v4.json tiene {sorted(r)}; la figura espera {sorted(LABELS)}")
    d_main, d_ref = (f"{s:.3f}" for s in sorted(res["spacings_m"], reverse=True))
    colors = dict(zip(LABELS, SERIES))
    f_alias = {d["designs"][d_main]["f_spatial_alias_Hz"] for d in r.values()}
    if len(f_alias) != 1:
        raise ValueError(f"límites de aliasing distintos con d = {d_main} m: {f_alias}")
    f_alias = f_alias.pop()
    f_all = r[REW]["f_Hz"]
    lo, hi = _xlim(f_all)
    target_db = 20 * np.log10(res["target_pa"] / P_REF)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), sharex=True)
    for name, label in LABELS.items():  # el banco REW, discontinuo, va al final para que se vea encima
        d = r[name]["designs"][d_main]
        f = np.array(r[name]["f_Hz"])
        ls = (0, (4, 2)) if name == REW else "-"
        kw = {"color": colors[name], "lw": 2, "ls": ls, "label": label}
        axes[0].plot(f, d["contrast_p50_dB"], **kw)
        axes[1].plot(f, 20 * np.log10(np.array(d["level_at_xmax_p50_pa"]) / P_REF), marker="o", ms=3.5, **kw)
        axes[2].plot(f, d["at_target_voltage_rms"], **kw)
    ref = r["dayton_pc68_4_sigma_bl_306"]
    axes[0].plot(ref["f_Hz"], ref["designs"][d_ref]["contrast_p50_dB"], color=MUTED, lw=1.2, ls=":",
                 label=f"PC68-4 (Dayton), d = {_es(1000 * float(d_ref))} mm")
    for ax in axes:
        ax.axvspan(f_alias, hi, color=GRID, alpha=0.7, lw=0)
        _freq_axis(ax, lo, hi)
    axes[0].set_ylabel("Contraste, mediana [dB]")
    axes[0].set_title("Contraste: lo fija la geometría", loc="left", fontsize=9.5, color=INK)
    axes[0].legend(fontsize=7.5, loc="upper left")
    ymax = target_db + 31
    axes[1].axhline(target_db, color=MUTED, lw=0.8, ls=":")
    axes[1].text(600, target_db - 3.5, f"objetivo {_es(res['target_pa'])} Pa ({_es(target_db, '.0f')} dB SPL)",
                 fontsize=7.5, color=MUTED)
    axes[1].set_ylim(target_db - 16, ymax)
    axes[1].text(980, ymax - 6, "sigue\nsubiendo ↑", fontsize=7.5, color=MUTED)
    axes[1].set_ylabel("Nivel máximo en la zona brillante [dB SPL]")
    axes[1].set_title("Nivel máximo antes de Xmax", loc="left", fontsize=9.5, color=INK)
    axes[2].set_yscale("log")
    ticks = [2, 3, 4, 6, 10, 15, 20]
    axes[2].set_yticks(ticks)
    axes[2].set_yticklabels([str(t) for t in ticks])
    axes[2].minorticks_off()
    axes[2].set_ylabel("Tensión máxima por altavoz [V rms]")
    axes[2].set_title(f"Tensión para {_es(res['target_pa'])} Pa", loc="left", fontsize=9.5, color=INK)
    fig.suptitle(f"V4 · El mismo arreglo (16 fuentes, d = {_es(1000 * float(d_main))} mm, PM robusto, Xmax de cada "
                 f"ficha) con otros altavoces", x=0.01, ha="left", fontsize=11, color=INK)
    fig.text(0.01, 0.01, f"Mediana sobre los arreglos de evaluación; mismos σ (tesis, sin verificar) y semilla. Gris: "
             f"aliasing espacial (> {_es(f_alias, '.0f')} Hz con d = {_es(1000 * float(d_main))} mm). "
             f"Fuente: results/altavoces_v4.json.", fontsize=7.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 0.93))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def main(out_dir: Path = RESULTS) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / "sigma_bl_desajuste.png", out_dir / "altavoces_v4.png"]
    fig_sigma_bl(paths[0])
    fig_v4(paths[1])
    return paths


if __name__ == "__main__":
    for p in main():
        print(p)
