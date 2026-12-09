"""Longitud y ventana de los filtros FIR: cuánto se apartan del diseño ideal por frecuencia.

Mismo caso que ``examples/fir_pc68.json`` (PC68-4, σ_Bl = 30,6 %, 16 altavoces, Xmax = 2,0 mm
impuesto). Para cada longitud N y ventana se diseña el FIR desde el banco en la rejilla de la FFT
(48 kHz, K = 4096) y se compara con el diseño ideal en los 16 tercios de octava de
``pc68_sigma_bl_306.npz`` (las mismas unidades; esas frecuencias no caen en la rejilla), con los
80 arreglos de evaluación. Se informa el mayor apartamiento de las medianas de contraste, nivel
y error, la ganancia fuera de banda, la excursión y la latencia (N/2)/fs. Sin ecualización: el
estudio aísla el error del recorte y la ventana (la ecualización se estudia en ``eq_rampa.py``).

Uso: python experiments/fir_convergencia.py  → results/fir_convergencia.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.design import geometry_from_config  # noqa: E402
from acoustic_beamforming.fir import FIRSpec, design_fir  # noqa: E402
from acoustic_beamforming.sources import load_source_bank  # noqa: E402

TAPS = (512, 1024, 2048, 4096)
WINDOWS = (("rect", 0.0), ("tukey", 0.5), ("hann", 0.0))


def main() -> list[dict]:
    cfg = json.loads((ROOT / "examples" / "fir_pc68.json").read_text(encoding="utf-8"))
    base = ROOT / "examples"
    bank, check = load_source_bank(base / cfg["bank"]), load_source_bank(base / cfg["check_bank"])
    geo = geometry_from_config(cfg["geometry"])
    rows = []
    for n in TAPS:
        for win, alpha in WINDOWS:
            spec = FIRSpec(taps=n, window=win, alpha=alpha, eq_low_hz=None)  # solo recorte y ventana
            d = design_fir(bank, geo, cfg["target_pa"], cfg["method"], cfg["beta"], cfg["n_estimation"],
                           cfg["limits"], cfg["enforce_limits"], spec, check)
            r = d.report
            rows.append({"taps": n, "window": win, "alpha": alpha, "latency_ms": r["fir"]["latency_ms"],
                         **r["check_summary"], "gain_below_dB": r["out_of_band"]["gain_below_dB"],
                         "gain_above_dB": r["out_of_band"]["gain_above_dB"],
                         "max_excursion_p95_m": r["max_excursion_p95_m"]})
            print(f"N={n:5d} {win:5s}  |ΔAC| {rows[-1]['max_abs_dAC_dB']:.2f}  |Δnivel| "
                  f"{rows[-1]['max_abs_dlevel_dB']:.2f} dB  |Δerr| {rows[-1]['max_abs_derr']:.3f}  "
                  f"bajo {rows[-1]['gain_below_dB']:.1f} dB  sobre {rows[-1]['gain_above_dB']:.1f} dB  "
                  f"x95 {1000 * rows[-1]['max_excursion_p95_m']:.2f} mm")
    (ROOT / "results" / "fir_convergencia.json").write_text(json.dumps(rows, indent=1, ensure_ascii=False),
                                                            encoding="utf-8")
    return rows


if __name__ == "__main__":
    main()
