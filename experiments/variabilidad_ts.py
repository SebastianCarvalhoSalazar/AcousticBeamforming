"""Impacto de la variabilidad Thiele–Small en el contraste acústico y el error de reproducción.

Fuentes: bancos PC68-4 de AcousticSourceModeling (data/source_banks/pc68_sigma_bl_NNN.npz, tercios de octava). Para cada σ_Bl:
  * arreglos 0–39: conjunto de estimación (μ y s² de la ganancia g = U/U_nominal por frecuencia);
  * arreglos 40–119: conjunto de evaluación, independiente del diseño.
Los filtros se diseñan con la H nominal y se evalúan con H·diag(g)·q.

Geometría: 16 pistones en pantalla, separación 0,089 m (la de la tesis; la de 0,0215 m del
código original no cabe físicamente con el PC68-4, de 52 mm de diámetro efectivo), 37
receptores en semicírculo de 3 m, haz a 115°.

Uso: python experiments/variabilidad_ts.py  → results/variabilidad_ts.json y figuras.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.geometry import beam_geometry  # noqa: E402
from acoustic_beamforming.metrics import acoustic_contrast_db, array_effort_db, reproduction_error  # noqa: E402
from acoustic_beamforming.propagation import baffled_piston  # noqa: E402
from acoustic_beamforming.solvers import (acoustic_contrast_control, pressure_matching_pinv,  # noqa: E402
                                          pressure_matching_robust, pressure_matching_tikhonov)
from acoustic_beamforming.sources import load_source_bank  # noqa: E402

OUT = ROOT / "results"
SPACING = 0.089
EST, EVAL = slice(0, 40), slice(40, None)
METHODS = ("PM (pinv)", "PM Tikhonov β=1e-3", "PM robusto", "ACC β=1e-3")


def design(H, g, mu, var):
    return {
        "PM (pinv)": pressure_matching_pinv(H, g.target),
        "PM Tikhonov β=1e-3": pressure_matching_tikhonov(H, g.target, 1e-3),
        "PM robusto": pressure_matching_robust(H, g.target, mu, var),
        "ACC β=1e-3": acoustic_contrast_control(H, g.bright, g.target, 1e-3),
    }


def pct(x):
    return {"p5": round(float(np.percentile(x, 5)), 3), "p50": round(float(np.percentile(x, 50)), 3),
            "p95": round(float(np.percentile(x, 95)), 3)}


def run_bank(path: Path) -> dict:
    bank = load_source_bank(path)
    air = bank.metadata["air"]
    geo = beam_geometry(spacing=SPACING)
    mu_f, var_f = bank.gain_statistics(EST)
    gains = bank.gains[EVAL]  # [n_eval, n_src, n_f]
    out = {"sigma_rel": bank.metadata["sigma_rel"], "f": bank.f.tolist(), "methods": {}}
    for m in METHODS:
        out["methods"][m] = {k: [] for k in ("nominal", "actual", "cond_H")}
    out["gain_std"] = [round(float(np.sqrt(v)), 4) for v in var_f]
    for i, f in enumerate(bank.f):
        H = baffled_piston(geo.sources, geo.receivers, f, bank.radius, c=air["c"], rho=air["rho"])
        qs = design(H, geo, mu_f[i], float(var_f[i]))
        for m, q in qs.items():
            p0 = H @ q
            nominal = {"AC_dB": acoustic_contrast_db(p0, geo.bright),
                       "err_all": reproduction_error(p0, geo.target),
                       "err_bright": reproduction_error(p0, geo.target, geo.bright),
                       "effort_dB": array_effort_db(q, H, geo.bright, geo.target)}
            P = (gains[:, :, i] * q) @ H.T  # [n_eval, n_rec]
            ac = np.array([acoustic_contrast_db(p, geo.bright) for p in P])
            ea = np.array([reproduction_error(p, geo.target) for p in P])
            eb = np.array([reproduction_error(p, geo.target, geo.bright) for p in P])
            r = out["methods"][m]
            r["nominal"].append({k: round(v, 4) for k, v in nominal.items()})
            r["actual"].append({"AC_dB": pct(ac), "err_all": pct(ea), "err_bright": pct(eb)})
            r["cond_H"].append(float(f"{np.linalg.cond(H):.3g}"))
    return out


BETAS = np.logspace(-8, 0, 33)


def oracle_and_mismatch(banks: dict, f_eval=(250.0, 1000.0, 2000.0)) -> dict:
    """(1) Tikhonov con el β que minimiza el error medio sobre el propio conjunto de evaluación
    (oráculo, cota optimista) frente al diseño robusto, que no ve ese conjunto.
    (2) Sensibilidad del diseño robusto al σ supuesto: diseño con la estadística de un banco,
    evaluación con las ganancias de otro."""
    geo = beam_geometry(spacing=SPACING)
    out = {"oracle": {}, "mismatch": {}}
    stats = {k: b.gain_statistics(EST) for k, b in banks.items()}
    for key, bank in banks.items():
        air = bank.metadata["air"]
        G = bank.gains[EVAL]
        out["oracle"][key] = {}
        out["mismatch"][key] = {}
        for fv in f_eval:
            i = bank.freq_index(fv)
            H = baffled_piston(geo.sources, geo.receivers, fv, bank.radius, c=air["c"], rho=air["rho"])

            def mean_err(q):
                return float(np.mean([reproduction_error(p, geo.target) for p in (G[:, :, i] * q) @ H.T]))

            errs = [mean_err(pressure_matching_tikhonov(H, geo.target, b)) for b in BETAS]
            j = int(np.argmin(errs))
            mu, var = stats[key]
            out["oracle"][key][str(fv)] = {
                "tikhonov_oracle_beta": float(f"{BETAS[j]:.3g}"), "tikhonov_oracle_err": round(errs[j], 4),
                "tikhonov_1e-3_err": round(mean_err(pressure_matching_tikhonov(H, geo.target, 1e-3)), 4),
                "robust_err": round(mean_err(pressure_matching_robust(H, geo.target, mu[i], float(var[i]))), 4)}
            out["mismatch"][key][str(fv)] = {
                f"diseño_{d}": round(mean_err(pressure_matching_robust(H, geo.target, stats[d][0][i],
                                                                       float(stats[d][1][i]))), 4)
                for d in banks}
    return out


def plot(results: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = dict(zip(METHODS, ("#257de0", "#f47230", "#00b894", "#f2a600")))  # paleta validada, orden fijo
    keys = sorted(results)
    fig, axes = plt.subplots(2, len(keys), figsize=(4.2 * len(keys), 6.4), sharex=True, sharey="row")
    for j, key in enumerate(keys):
        res = results[key]
        f = np.array(res["f"])
        for m in METHODS:
            r = res["methods"][m]
            for row, metric in enumerate(("AC_dB", "err_all")):
                ax = axes[row, j]
                nom = np.array([d[metric] for d in r["nominal"]])
                med = np.array([d[metric]["p50"] for d in r["actual"]])
                lo = np.array([d[metric]["p5"] for d in r["actual"]])
                hi = np.array([d[metric]["p95"] for d in r["actual"]])
                if metric == "err_all":
                    nom, med, lo, hi = (10 * np.log10(np.maximum(x, 1e-6)) for x in (nom, med, lo, hi))
                ax.semilogx(f, med, color=colors[m], lw=2, label=m if (row, j) == (0, 0) else None)
                ax.fill_between(f, lo, hi, color=colors[m], alpha=0.15, lw=0)
                ax.semilogx(f, nom, color=colors[m], lw=1, ls="--")
        axes[0, j].set_title(f"σ_Bl = {100 * res['sigma_rel']['bl']:.1f} %")
    axes[0, 0].set_ylabel("Contraste acústico [dB]")
    axes[1, 0].set_ylabel("Error de reproducción [dB]")
    for ax in axes[1]:
        ax.set_xlabel("Frecuencia [Hz]")
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
    for ax in axes[1]:
        ax.set_ylim(-15, 15)
        ax.text(0.03, 0.95, "PM (pinv) fuera de escala por debajo de 1,6 kHz (hasta +240 dB)",
                transform=ax.transAxes, fontsize=7, color="#666666", va="top", zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=1.5))
    for ax in axes.flat:
        ax.xaxis.set_major_locator(FixedLocator([125, 250, 500, 1000, 2000, 4000]))
        ax.set_xticklabels(["125", "250", "500", "1k", "2k", "4k"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", color="#dddddd", lw=0.5)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.legend(loc="upper center", ncol=4, frameon=False)
    fig.text(0.5, 0.005, "Línea continua: mediana sobre 80 arreglos simulados (Monte Carlo); banda: percentiles 5–95; "
             "discontinua: fuentes nominales. σ de Re, Mms, Cms y Rms: valores de la tesis (no verificados).",
             ha="center", fontsize=8, color="#666666")
    fig.tight_layout(rect=(0, 0.03, 1, 0.93))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> dict:
    OUT.mkdir(exist_ok=True)
    paths = sorted((ROOT / "data" / "source_banks").glob("pc68_sigma_bl_[0-9][0-9][0-9].npz"))
    results = {p.stem: run_bank(p) for p in paths}
    extra = oracle_and_mismatch({p.stem: load_source_bank(p) for p in paths})
    (OUT / "robustez_oraculo.json").write_text(json.dumps(extra, indent=1, ensure_ascii=False))
    (OUT / "variabilidad_ts.json").write_text(json.dumps(results, indent=1, ensure_ascii=False))
    plot(results, OUT / "variabilidad_ts.png")
    return results


if __name__ == "__main__":
    res = main()
    for key, r in res.items():
        f = r["f"]
        print(f"\n{key}  σ_Bl={r['sigma_rel']['bl']}")
        for fi in (250.0, 1000.0, 2000.0, 4000.0):
            i = f.index(fi)
            line = [f"{fi:>6.0f} Hz |g|σ={r['gain_std'][i]:.3f}"]
            for m in METHODS:
                n, a = r["methods"][m]["nominal"][i], r["methods"][m]["actual"][i]
                line.append(f"{m[:11]:>11}: AC {n['AC_dB']:5.1f}→{a['AC_dB']['p50']:5.1f} "
                            f"err {n['err_all']:.3g}→{a['err_all']['p50']:.3g} E {n['effort_dB']:+5.1f}")
            print(" | ".join(line))
