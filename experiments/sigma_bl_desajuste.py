"""Costo de suponer un σ_Bl equivocado en el diseño robusto (bloqueo B2 de AcousticSourceModeling).

σ_Bl no está verificado: la tabla de la tesis de la que sale el 30,6 % es internamente
incoherente, y las lecturas compatibles con ella van de ≈ 3 % a ≈ 31 % (AcousticSourceModeling,
docs/plan_datos_externos.md, V3). Este experimento amplía el estudio de desajuste de
``variabilidad_ts.py`` (que solo mira 250 Hz, 1 kHz y 2 kHz) a las 16 bandas de tercio de octava.

Para cada par (σ supuesto en el diseño, σ real): PM robusto diseñado con la estadística de
ganancia (arreglos 0–39) del banco supuesto y evaluado en los arreglos 40–119 del banco real.
Mismos bancos, geometría y conjuntos que ``variabilidad_ts.py``.

Arrepentimiento (regret) de un σ de diseño frente a un σ real: error medio de reproducción
con ese diseño dividido por el error con el diseño que usa el σ real, menos 1. Para cada banda se
informa el peor arrepentimiento de cada σ de diseño sobre los σ reales del barrido, y la mediana
del contraste.

Uso: python experiments/sigma_bl_desajuste.py  → results/sigma_bl_desajuste.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.geometry import beam_geometry  # noqa: E402
from acoustic_beamforming.metrics import acoustic_contrast_db, reproduction_error  # noqa: E402
from acoustic_beamforming.propagation import baffled_piston  # noqa: E402
from acoustic_beamforming.solvers import pressure_matching_robust  # noqa: E402
from acoustic_beamforming.sources import load_source_bank  # noqa: E402

OUT = ROOT / "results" / "sigma_bl_desajuste.json"
BANKS = ROOT / "data" / "source_banks"
NAMES = ("pc68_sigma_bl_020", "pc68_sigma_bl_050", "pc68_sigma_bl_100", "pc68_sigma_bl_306")
SPACING = 0.089
EST, EVAL = slice(0, 40), slice(40, None)


def main(out: Path = OUT) -> dict:
    banks = {n: load_source_bank(BANKS / f"{n}.npz") for n in NAMES}
    ref = banks[NAMES[0]]
    for b in banks.values():  # mismas frecuencias, radio y aire en todos los bancos
        assert np.array_equal(b.f, ref.f) and b.radius == ref.radius and b.metadata["air"] == ref.metadata["air"]
    air = ref.metadata["air"]
    geo = beam_geometry(spacing=SPACING)
    stats = {n: b.gain_statistics(EST) for n, b in banks.items()}
    sig = {n: banks[n].metadata["sigma_rel"]["bl"] for n in NAMES}
    res: dict = {"sigma_bl": sig, "f": ref.f.tolist(), "err": {}, "contrast_p50_dB": {}}
    for t in NAMES:  # σ real
        G = banks[t].gains[EVAL]
        res["err"][t], res["contrast_p50_dB"][t] = {}, {}
        for d in NAMES:  # σ supuesto en el diseño
            errs, acs = [], []
            for i, f in enumerate(ref.f):
                H = baffled_piston(geo.sources, geo.receivers, f, ref.radius, c=air["c"], rho=air["rho"])
                q = pressure_matching_robust(H, geo.target, stats[d][0][i], float(stats[d][1][i]))
                P = (G[:, :, i] * q) @ H.T
                errs.append(round(float(np.mean([reproduction_error(p, geo.target) for p in P])), 5))
                acs.append(round(float(np.median([acoustic_contrast_db(p, geo.bright) for p in P])), 3))
            res["err"][t][d], res["contrast_p50_dB"][t][d] = errs, acs
    regret = {d: [] for d in NAMES}
    dc = {d: [] for d in NAMES}
    for i in range(len(ref.f)):
        for d in NAMES:
            regret[d].append(round(100 * max(res["err"][t][d][i] / res["err"][t][t][i] - 1 for t in NAMES), 2))
            dc[d].append(round(min(res["contrast_p50_dB"][t][d][i] - res["contrast_p50_dB"][t][t][i]
                                   for t in NAMES), 3))
    res["worst_regret_pct"] = regret
    res["worst_contrast_change_dB"] = dc
    res["minimax_design"] = [min(NAMES, key=lambda d, i=i: regret[d][i]) for i in range(len(ref.f))]
    res["summary"] = {d: {"max_over_bands_pct": max(regret[d]),
                          "bands_where_minimax": sum(m == d for m in res["minimax_design"]),
                          "worst_contrast_change_dB": min(dc[d])} for d in NAMES}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main()
    print("f      " + " ".join(f"{n[-3:]:>7}" for n in NAMES) + "  minimax")
    for i, f in enumerate(r["f"]):
        print(f"{f:6.0f} " + " ".join(f"{r['worst_regret_pct'][n][i]:7.1f}" for n in NAMES)
              + f"  {r['minimax_design'][i][-3:]}")
    print("Δcontraste peor:", {n[-3:]: r["summary"][n]["worst_contrast_change_dB"] for n in NAMES})
    print(json.dumps(r["summary"], indent=1))
