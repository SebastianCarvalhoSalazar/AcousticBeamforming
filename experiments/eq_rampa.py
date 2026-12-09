"""Ecualización de los filtros FIR: ancho de la rampa bajo ``eq_low_hz``.

Mismo caso que ``examples/fir_pc68.json`` (PC68-4, σ_Bl = 30,6 %, 16 altavoces, Xmax = 2,0 mm
impuesto, 2048 coeficientes, Tukey α = 0,5) con ecualización desde 200 Hz. Por debajo de
``eq_low_hz`` la ganancia vuelve a 0 dB en ``eq_transition_oct`` octavas: una rampa estrecha
deja más nivel de entrada (refuerza menos donde manda Xmax), pero tiene una esquina más marcada
que el FIR sigue peor. Para cada ancho se informa:

* el apartamiento del FIR frente al diseño ideal con la misma ecualización, en los tercios de
  octava (80 arreglos de evaluación);
* el nivel mediano en el tercio de 200 Hz (objetivo 1 Pa por Pa de entrada);
* la entrada máxima que respeta Xmax (p95 del peor altavoz) y la frecuencia que la limita;
* la planitud de la mediana entre 200 Hz y el borde alto de la banda.

Uso: python experiments/eq_rampa.py  → results/eq_rampa.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.fir import fir_from_config

WIDTHS = (1 / 3, 1 / 2, 2 / 3, 1.0)


def main() -> list[dict]:
    base = json.loads((ROOT / "examples" / "fir_pc68.json").read_text(encoding="utf-8"))
    rows = []
    for w in WIDTHS:
        cfg = json.loads(json.dumps(base))
        cfg["fir"].update(eq_low_hz=200.0, eq_transition_oct=w)
        r = fir_from_config(cfg, ROOT / "examples").report
        c200 = next(c for c in r["check"] if c["f_Hz"] == 200)
        rows.append({"eq_transition_oct": w, **r["check_summary"],
                     "level_200Hz_pa": c200["fir"]["bright_rms_pa"]["p50"], "dlevel_200Hz_dB": c200["dlevel_dB"],
                     "max_input_pa": r["max_input"]["pa"], "max_input_dB_SPL": r["max_input"]["dB_SPL"],
                     "limiting_f_Hz": r["max_input"]["limiting_f_Hz"],
                     "max_abs_dev_p50_dB": r["eq"]["flatness_eval"]["max_abs_dev_p50_dB"]})
        x = rows[-1]
        print(f"rampa {w:.2f} oct: |ΔAC| {x['max_abs_dAC_dB']:.2f}  |Δnivel| {x['max_abs_dlevel_dB']:.2f} dB  "
              f"|Δerr| {x['max_abs_derr']:.3f}  200 Hz {x['level_200Hz_pa']:.2f} Pa  entrada máx "
              f"{x['max_input_pa']:.2f} Pa ({x['max_input_dB_SPL']:.1f} dB SPL) a {x['limiting_f_Hz']:.0f} Hz")
    (ROOT / "results" / "eq_rampa.json").write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf-8")
    return rows


if __name__ == "__main__":
    main()
