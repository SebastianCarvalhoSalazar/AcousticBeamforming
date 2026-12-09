"""Verificación V4 de AcousticSourceModeling (docs/plan_datos_externos.md): sensibilidad del diseño
del arreglo al altavoz elegido.

Bancos (``data/source_banks/``, generados por AcousticSourceModeling/experiments/bancos_v4.py):
Dayton PC68-4, PC83-4 y PS95-8 ajustados a las impedancias que publica Dayton Audio, con los mismos
σ (tesis, sin verificar) y la misma semilla. Se incluye el banco de referencia ``pc68_sigma_bl_306``
(PC68-4 medido por el proyecto en REW).

Diseño: el de ``examples/diseno_pc68_xmax.json`` (16 fuentes, 37 receptores en semicírculo de 3 m,
zona brillante en 115°, PM robusto, objetivo 1 Pa) con el Xmax de la ficha de cada altavoz impuesto.
Geometrías:

* d = 89 mm, la del proyecto: caben el PC68-4 (68 mm de ancho exterior) y el PC83-4 (83 mm);
* d = 100 mm: caben los tres; el PS95-8 mide Ø 98,2 mm (dibujo de su ficha técnica).

Uso: python experiments/altavoces_v4.py  → results/altavoces_v4.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from acoustic_beamforming.design import design_array, geometry_from_config  # noqa: E402
from acoustic_beamforming.sources import load_source_bank  # noqa: E402

OUT = ROOT / "results" / "altavoces_v4.json"
BANKS = ROOT / "data" / "source_banks"
# banco: (Xmax de la ficha [m], ancho exterior del chasis [m], fuente de las dimensiones)
DRIVERS = {
    "pc68_sigma_bl_306": (0.002, 0.068, "PC68-4 medido por el proyecto (REW); chasis de la ficha del PC68-4"),
    "dayton_pc68_4_sigma_bl_306": (0.002, 0.068, "ficha PC68-4: Xmax 2,0 mm; ancho exterior 68,0 mm"),
    "dayton_pc83_4_sigma_bl_306": (0.002, 0.083, "ficha PC83-4: Xmax 2,0 mm; chasis cuadrado de 83,0 mm"),
    "dayton_ps95_8_sigma_bl_306": (0.0025, 0.0982, "ficha PS95-8: Xmax 2,5 mm; chasis redondo Ø 98,2 mm"),
}
SPACINGS = (0.089, 0.100)
TARGET_PA = 1.0


def geometry(spacing: float):
    return geometry_from_config({"sources": {"linear": {"n": 16, "spacing": spacing}},
                                 "receivers": {"semicircle": {"n": 37, "radius": 3.0}},
                                 "bright": {"angle_deg": 115, "half_width": 1}})


def summarize(design) -> dict:
    perf = design.performance
    f = [p["f_Hz"] for p in perf]
    level = [round(p["actual"]["bright_rms_pa"]["p50"], 4) for p in perf]
    ac = [round(p["actual"]["AC_dB"]["p50"], 3) for p in perf]
    i1k = f.index(1000.0)
    return {
        "contrast_p50_dB": ac,
        "level_p50_pa": level,
        "excursion_p95_mm": [round(1000 * p["excursion_peak_m"]["p95_max_unit"], 3) for p in perf],
        "voltage_max_rms": [round(p["voltage_max_rms"], 3) for p in perf],
        "xmax_limited_Hz": [p["f_Hz"] for p in perf if p["bounded"]["active"]],
        # para que la mediana llegue a 1 Pa (escalando el filtro) y nivel máximo antes de Xmax
        "at_target_gain_dB": [round(p["at_target"]["gain_dB"], 3) for p in perf],
        "at_target_voltage_rms": [round(p["at_target"]["voltage_max_rms"], 3) for p in perf],
        "at_target_excursion_p95_mm": [round(1000 * p["at_target"]["excursion_p95_max_unit_m"], 3) for p in perf],
        "level_at_xmax_p50_pa": [round(p["at_limit"]["bright_rms_pa_p50"], 4) for p in perf],
        "min_level_pa": min(level), "f_min_level_Hz": f[int(np.argmin(level))],
        "contrast_1k_dB": ac[i1k], "voltage_1k_rms": round(perf[i1k]["voltage_max_rms"], 3),
        "contrast_mean_125_1600_dB": round(float(np.mean([a for a, x in zip(ac, f) if x <= 1600])), 3),
        "f_spatial_alias_Hz": round(design.report["f_spatial_alias_Hz"], 1),
        "max_target_voltage_rms": round(max(p["at_target"]["voltage_max_rms"] for p in perf), 3),
        "max_target_excursion_mm": round(1000 * max(p["at_target"]["excursion_p95_max_unit_m"] for p in perf), 3),
    }


def main(out: Path = OUT) -> dict:
    res: dict = {"target_pa": TARGET_PA, "spacings_m": list(SPACINGS), "drivers": {}}
    for name, (xmax, width, src) in DRIVERS.items():
        bank = load_source_bank(BANKS / f"{name}.npz")
        entry = {"xmax_m": xmax, "frame_width_m": width, "data_source": src,
                 "nominal": bank.metadata["nominal"], "f_Hz": bank.f.tolist(), "designs": {}}
        for d in SPACINGS:
            if width > d:
                entry["designs"][f"{d:.3f}"] = {"skipped": f"el chasis ({1000 * width:.1f} mm) no cabe con d = {1000 * d:.0f} mm"}
                continue
            des = design_array(bank, geometry(d), TARGET_PA, "robust", limits={"xmax_m": xmax, "voltage_rms": None},
                               enforce_limits=True)
            entry["designs"][f"{d:.3f}"] = summarize(des)
        res["drivers"][name] = entry
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main()
    for n, e in r["drivers"].items():
        for d, s in e["designs"].items():
            if "skipped" in s:
                print(n, d, s["skipped"])
                continue
            print(f"{n:28s} d={d} AC1k={s['contrast_1k_dB']:.2f} ACmean={s['contrast_mean_125_1600_dB']:.2f} "
                  f"minL={s['min_level_pa']:.3f}@{s['f_min_level_Hz']:g} xlim={s['xmax_limited_Hz']} "
                  f"V1k={s['voltage_1k_rms']:.2f} alias={s['f_spatial_alias_Hz']}")
        s = r["drivers"][n]["designs"]["0.100"]
        print("  d=0.100 V@1Pa", s["at_target_voltage_rms"][:5], "...", s["at_target_voltage_rms"][9],
              " x@1Pa mm", s["at_target_excursion_p95_mm"][:5], " L@Xmax", s["level_at_xmax_p50_pa"][:5])
