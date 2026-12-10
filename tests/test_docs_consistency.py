"""Los resultados citados en docs/auditoria.md salen de results/*.json, y esos JSON se regeneran
con experiments/variabilidad_ts.py.

La regeneración se compara con tolerancia, no bit a bit: con otras versiones de NumPy/SciPy
(p. ej. las de Python 3.10 en CI) cambian las rutinas LAPACK y el redondeo. La tolerancia es
la cota de error directo de un sistema lineal, rtol = max(1e-6, 10·κ(H)·ε): en los campos
regularizados (Tikhonov, robusto, ACC) basta 1e-6, pero la solución sin regularizar
("PM (pinv)") y el propio κ(H) solo están determinados hasta κ·ε. Con κ ≈ 1e14-1e15 a 125-250 Hz
esos valores no tienen ninguna cifra significativa reproducible (hallazgo A2 de
docs/auditoria.md); el test lo hace explícito en lugar de ocultarlo.
"""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def _es(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


EPS = float(np.finfo(float).eps)
RTOL = 1e-6
ATOL = 1e-4  # los JSON redondean a 4 decimales


def _close(a, b, rtol, path):
    if isinstance(b, dict):
        assert isinstance(a, dict) and a.keys() == b.keys(), path
        for k in b:
            _close(a[k], b[k], rtol, f"{path}/{k}")
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), path
        for i, (u, v) in enumerate(zip(a, b)):
            _close(u, v, rtol[i] if isinstance(rtol, list) else rtol, f"{path}[{i}]")
    elif isinstance(b, float):
        assert math.isclose(a, b, rel_tol=rtol, abs_tol=ATOL), f"{path}: {a!r} != {b!r} (rtol={rtol:.1e})"
    else:
        assert a == b, path


def _compare_results(new, ref):
    """Compara un JSON de resultados con la tolerancia por frecuencia descrita arriba."""
    if "oracle" in ref:                      # robustez_oraculo.json: solo métodos regularizados
        _close(new, ref, RTOL, "")
        return
    assert new.keys() == ref.keys()
    for bank, r in ref.items():
        n = new[bank]
        _close({k: v for k, v in n.items() if k != "methods"},
               {k: v for k, v in r.items() if k != "methods"}, RTOL, bank)
        assert n["methods"].keys() == r["methods"].keys(), bank
        for m, rm in r["methods"].items():
            loose = [max(RTOL, 10 * k * EPS) for k in rm["cond_H"]]
            fields = loose if m == "PM (pinv)" else RTOL
            for key, val in rm.items():
                _close(n["methods"][m][key], val, loose if key == "cond_H" else fields, f"{bank}/{m}/{key}")


def test_results_regenerate(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("variabilidad_ts", ROOT / "experiments" / "variabilidad_ts.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "OUT", tmp_path)
    mod.main()
    for name in ("variabilidad_ts.json", "robustez_oraculo.json"):
        _compare_results(json.loads((tmp_path / name).read_text()), json.loads((ROOT / "results" / name).read_text()))


def test_audit_numbers_match_results():
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")
    res = json.loads((ROOT / "results" / "variabilidad_ts.json").read_text())
    orc = json.loads((ROOT / "results" / "robustez_oraculo.json").read_text())
    i = res["pc68_sigma_bl_306"]["f"].index(1000.0)
    expected = []
    for bank in ("pc68_sigma_bl_020", "pc68_sigma_bl_306"):
        for m in ("PM (pinv)", "PM Tikhonov β=1e-3", "PM robusto", "ACC β=1e-3"):
            r = res[bank]["methods"][m]
            expected.append(f"{_es(r['nominal'][i]['AC_dB'])} → {_es(r['actual'][i]['AC_dB']['p50'])}")
    o = orc["oracle"]["pc68_sigma_bl_306"]["1000.0"]
    expected += [_es(o["tikhonov_oracle_err"], 3), _es(o["robust_err"], 3), _es(o["tikhonov_1e-3_err"], 3)]
    mm = orc["mismatch"]
    expected += [_es(mm["pc68_sigma_bl_020"]["1000.0"]["diseño_pc68_sigma_bl_306"], 3),
                 _es(mm["pc68_sigma_bl_306"]["1000.0"]["diseño_pc68_sigma_bl_020"], 3)]
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md no cita estos valores de results/: {missing}"


def _close_design(a, b, rtol, path):
    if isinstance(b, dict):
        assert isinstance(a, dict) and a.keys() == b.keys(), path
        for k in b:
            _close_design(a[k], b[k], rtol, f"{path}/{k}")
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), path
        for i, (u, v) in enumerate(zip(a, b)):
            _close_design(u, v, rtol[i] if isinstance(rtol, list) else rtol, f"{path}[{i}]")
    elif isinstance(b, float):
        assert math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12), f"{path}: {a!r} != {b!r} (rtol={rtol:.1e})"
    else:
        assert a == b, path


def test_design_example_regenerates(tmp_path):
    """results/diseno_pc68 se regenera con la CLI. Misma tolerancia que arriba: rtol 1e-6 en los
    métodos regularizados; 10·κ(H)·ε en la comparación con pinv y en κ(H)."""
    from acoustic_beamforming.design import main

    main([str(ROOT / "examples" / "diseno_pc68.json"), "-o", str(tmp_path), "--no-plot"])
    new = json.loads((tmp_path / "diseno.json").read_text(encoding="utf-8"))
    ref = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    loose = [max(RTOL, 10 * e["cond_H"] * EPS) for e in ref["performance"]]
    for k in ref:
        if k == "performance":
            for i, (n, r) in enumerate(zip(new[k], ref[k])):
                _close_design({x: y for x, y in n.items() if x != "cond_H"},
                              {x: y for x, y in r.items() if x != "cond_H"}, RTOL, f"performance[{i}]")
                assert math.isclose(n["cond_H"], r["cond_H"], rel_tol=loose[i]), f"cond_H[{i}]"
        elif k == "comparison":
            assert new[k].keys() == ref[k].keys()
            for m in ref[k]:
                _close_design(new[k][m], ref[k][m], loose if m == "pinv" else RTOL, f"comparison/{m}")
        else:
            _close_design(new[k], ref[k], RTOL, k)


def test_design_audit_numbers_match_results():
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")
    d = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    expected = []
    for e in d["performance"]:
        if e["f_Hz"] in (125.0, 250.0, 1000.0, 2000.0):
            a, t = e["actual"]["AC_dB"], e["at_target"]
            expected.append(f"| {e['f_Hz']:g} | {_es(a['p50'])} [{_es(a['p5'])}; {_es(a['p95'])}] | "
                            f"{_es(e['actual']['bright_rms_pa']['p50'], 2)} | +{_es(t['gain_dB'])} | "
                            f"{_es(t['voltage_max_rms'])} | {_es(1000 * t['excursion_p95_max_unit_m'], 3)} |")
    i = d["f_Hz"].index(1000.0)
    expected += [f"Tikhonov β = 10⁻³ logra {_es(d['comparison']['tikhonov'][i]['actual']['bright_rms_pa']['p50'], 2)} Pa",
                 f"{_es(d['comparison']['pinv'][i]['actual']['bright_rms_pa']['p50'], 0)} Pa",
                 f"{_es(1000 * d['performance'][0]['at_target']['excursion_p95_max_unit_m'])} mm",
                 f"{d['n_evaluation']} arreglos de evaluación"]
    missing = [x for x in expected if x not in text]
    assert not missing, f"auditoria.md no cita estos valores de results/diseno_pc68: {missing}"


def test_design_xmax_example_regenerates(tmp_path):
    """results/diseno_pc68_xmax (Xmax = 2,0 mm de la ficha técnica, límites impuestos) se regenera con la CLI."""
    from acoustic_beamforming.design import main

    main([str(ROOT / "examples" / "diseno_pc68_xmax.json"), "-o", str(tmp_path), "--no-plot"])
    new = json.loads((tmp_path / "diseno.json").read_text(encoding="utf-8"))
    ref = json.loads((ROOT / "results" / "diseno_pc68_xmax" / "diseno.json").read_text(encoding="utf-8"))
    assert "ficha técnica" in ref["note"] and ref["limits"]["xmax_m"] == 0.002
    loose = [max(RTOL, 10 * e["cond_H"] * EPS) for e in ref["performance"]]
    for i, (n, r) in enumerate(zip(new["performance"], ref["performance"])):
        _close_design({x: y for x, y in n.items() if x != "cond_H"},
                      {x: y for x, y in r.items() if x != "cond_H"}, RTOL, f"performance[{i}]")
        assert math.isclose(n["cond_H"], r["cond_H"], rel_tol=loose[i])
    for k in ref:
        if k != "performance":
            _close_design(new[k], ref[k], RTOL, k)


def test_xmax_audit_numbers_match_results():
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")
    d = json.loads((ROOT / "results" / "diseno_pc68_xmax" / "diseno.json").read_text(encoding="utf-8"))
    expected = []
    for e in d["performance"]:
        if e["bounded"]["active"]:
            b = e["bounded"]["baseline_scaled"]
            expected.append(f"| {e['f_Hz']:g} | {_es(e['actual']['bright_rms_pa']['p50'], 3)} | "
                            f"{_es(b['bright_rms_pa']['p50'], 3)} | {_es(e['actual']['AC_dB']['p50'])} | "
                            f"{_es(b['AC_dB']['p50'])} | {_es(e['actual']['err_all']['p50'], 3)} | "
                            f"{_es(b['err_all']['p50'], 3)} | {_es(1000 * e['excursion_peak_m']['p95_max_unit'], 2)} |")
    assert len(expected) == 1  # con Xmax = 2,0 mm la cota solo actúa a 125 Hz
    u = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))["performance"][0]
    expected += [f"excursión p95 es de {_es(1000 * u['excursion_peak_m']['p95_max_unit'], 2)} mm",
                 f"{_es(d['performance'][0]['actual']['bright_rms_pa']['p50'], 3)} frente a "
                 f"{_es(u['actual']['bright_rms_pa']['p50'], 3)} Pa",
                 f"{_es(u['at_target']['excursion_p95_max_unit_m'] / d['limits']['xmax_m'])} veces Xmax"]
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md no cita estos valores de results/diseno_pc68_xmax: {missing}"


def _close_abs(a, b, path):
    """Como _close_design, con tolerancia absoluta 1e-8 para los apartamientos cercanos a cero."""
    if isinstance(b, dict):
        assert isinstance(a, dict) and a.keys() == b.keys(), path
        for k in b:
            _close_abs(a[k], b[k], f"{path}/{k}")
    elif isinstance(b, list):
        assert isinstance(a, list) and len(a) == len(b), path
        for i, (u, v) in enumerate(zip(a, b)):
            _close_abs(u, v, f"{path}[{i}]")
    elif isinstance(b, float):
        assert math.isclose(a, b, rel_tol=RTOL, abs_tol=1e-8), f"{path}: {a!r} != {b!r}"
    else:
        assert a == b, path


def test_fir_example_regenerates(tmp_path):
    """results/fir_pc68 (coeficientes y reporte) se regenera con la CLI abf-fir."""
    from acoustic_beamforming.fir import main

    d = main([str(ROOT / "examples" / "fir_pc68.json"), "-o", str(tmp_path), "--no-plot"])
    _close_abs(json.loads((tmp_path / "fir.json").read_text(encoding="utf-8")),
               json.loads((ROOT / "results" / "fir_pc68" / "fir.json").read_text(encoding="utf-8")), "fir")
    ref = np.loadtxt(ROOT / "results" / "fir_pc68" / "fir.csv", delimiter=",", skiprows=1)[:, 2:]
    assert np.allclose(d.h, ref, rtol=1e-6, atol=1e-9 * np.abs(ref).max())


def test_fir_audit_numbers_match_results():
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")
    rows = json.loads((ROOT / "results" / "fir_convergencia.json").read_text(encoding="utf-8"))
    names = {"rect": "rectangular", "tukey": "Tukey α = 0,5", "hann": "Hann"}
    expected = [f"| {r['taps']} | {names[r['window']]} | {_es(r['latency_ms'])} | {_es(r['max_abs_dAC_dB'], 2)} | "
                f"{_es(r['max_abs_dlevel_dB'], 2)} | {_es(r['max_abs_derr'], 3)} | {_es(r['gain_below_dB'])} | "
                f"{_es(r['gain_above_dB'])} | {_es(1000 * r['max_excursion_p95_m'], 2)} |" for r in rows]
    r = json.loads((ROOT / "results" / "fir_pc68" / "fir.json").read_text(encoding="utf-8"))
    o = r["out_of_band"]
    expected += [f"{_es(1000 * o['excursion_p95_max_below_m'], 2)} mm",
                 f"{_es(r['fir']['acoustic_delay_ms'])} ms"]
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md no cita estos valores de results/fir_*: {missing}"


def test_eq_audit_numbers_match_results():
    """Las tablas del §2e (inicio y ancho de rampa de la ecualización) salen de los JSON."""
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")
    r = json.loads((ROOT / "results" / "fir_pc68" / "fir.json").read_text(encoding="utf-8"))
    e, mi = r["eq"], r["max_input"]
    expected = [f"| {x['eq_low_hz']:g} | {_es(x['max_boost_dB'])} | {_es(x['max_flat_level_pa'], 2)} | "
                f"{_es(x['max_flat_level_dB_SPL'])} | {x['limiting_f_Hz']:.0f} |" for x in e["tradeoff"]]
    rows = json.loads((ROOT / "results" / "eq_rampa.json").read_text(encoding="utf-8"))
    expected += [f"| {_es(x['eq_transition_oct'], 2)} | {_es(x['max_abs_dAC_dB'], 2)} | {_es(x['max_abs_dlevel_dB'], 2)} | "
                 f"{_es(x['max_abs_derr'], 3)} | {_es(x['level_200Hz_pa'], 2)} | {_es(x['max_input_pa'], 2)} | "
                 f"{_es(x['max_input_dB_SPL'])} |" for x in rows]
    expected += [f"Refuerzo máximo de {_es(e['max_boost_dB'])} dB",
                 f"Entrada máxima de {_es(mi['pa'], 2)} Pa ({_es(mi['dB_SPL'])} dB SPL), limitada a {mi['limiting_f_Hz']:.0f} Hz",
                 f"{_es(1000 * r['max_excursion_p95_m'], 2)} mm",
                 f"{_es(r['max_voltage_V'])} V por Pa",
                 f"hasta {_es(e['flatness_eval']['max_p5_p95_spread_dB'])} dB",
                 f"{_es(r['out_of_band']['gain_below_dB'])} dB bajo 88 Hz"]
    missing = [x for x in expected if x not in text]
    assert not missing, f"auditoria.md no cita estos valores de la ecualización: {missing}"
    fir = next(x for x in rows if math.isclose(x["eq_transition_oct"], r["fir"]["eq_transition_oct"]))
    assert math.isclose(fir["max_input_pa"], mi["pa"], rel_tol=1e-9)


def test_sigma_bl_mismatch_regenerates_and_matches_audit(tmp_path):
    spec = importlib.util.spec_from_file_location("sigma_bl_desajuste", ROOT / "experiments" / "sigma_bl_desajuste.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    new = mod.main(tmp_path / "s.json")
    ref = json.loads((ROOT / "results" / "sigma_bl_desajuste.json").read_text())
    _close_design(new, ref, 1e-6, "sigma_bl_desajuste")
    text = (ROOT / "docs" / "auditoria.md").read_text()
    s = ref["summary"]
    i2k = ref["f"].index(2000.0)
    expected = [f"+{_es(s['pc68_sigma_bl_020']['max_over_bands_pct'], 2)} %",
                f"{_es(-s['pc68_sigma_bl_020']['worst_contrast_change_dB'], 2)} dB",
                f"+{_es(s['pc68_sigma_bl_050']['max_over_bands_pct'], 2)} %",
                f"{_es(-s['pc68_sigma_bl_050']['worst_contrast_change_dB'], 2)} dB",
                f"{_es(s['pc68_sigma_bl_100']['max_over_bands_pct'], 1)} y {_es(s['pc68_sigma_bl_306']['max_over_bands_pct'], 2)} %",
                f"{_es(-s['pc68_sigma_bl_100']['worst_contrast_change_dB'], 2)} y {_es(-s['pc68_sigma_bl_306']['worst_contrast_change_dB'], 2)} dB",
                f"+{_es(ref['worst_regret_pct']['pc68_sigma_bl_306'][i2k], 1)} %",
                f"+{_es(ref['worst_regret_pct']['pc68_sigma_bl_020'][i2k], 1)} %"]
    missing = [e for e in expected if e not in text]
    assert not missing, missing


def test_v4_drivers_regenerate_and_match_audit(tmp_path):
    import math

    spec = importlib.util.spec_from_file_location("altavoces_v4", ROOT / "experiments" / "altavoces_v4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    new = mod.main(tmp_path / "v4.json")
    ref = json.loads((ROOT / "results" / "altavoces_v4.json").read_text())
    _close_design(new, ref, 1e-6, "altavoces_v4")
    r = ref["drivers"]
    assert "skipped" in r["dayton_ps95_8_sigma_bl_306"]["designs"]["0.089"]
    text = (ROOT / "docs" / "auditoria.md").read_text()
    f = r["pc68_sigma_bl_306"]["f_Hz"]
    i160, i1k = f.index(160.0), f.index(1000.0)
    names = ("pc68_sigma_bl_306", "dayton_pc68_4_sigma_bl_306", "dayton_pc83_4_sigma_bl_306", "dayton_ps95_8_sigma_bl_306")
    d = {n: r[n]["designs"]["0.100"] for n in names}
    row_ac = " | ".join(f"{_es(d[n]['contrast_1k_dB'], 2)} dB" for n in names)
    row_v = " | ".join(f"{_es(d[n]['at_target_voltage_rms'][i1k], 2)} V" for n in names)
    assert f"| Contraste a 1 kHz | {row_ac} |" in text
    assert f"| Tensión para 1 Pa a 1 kHz | {row_v} |" in text
    base = d["dayton_pc68_4_sigma_bl_306"]["level_at_xmax_p50_pa"][i160]
    for n in names[2:]:
        lv = d[n]["level_at_xmax_p50_pa"][i160]
        assert f"{_es(lv, 3)} Pa (+{_es(20 * math.log10(lv / base), 2)} dB)" in text, n
    acs = [d[n]["contrast_1k_dB"] for n in names]
    assert max(acs) - min(acs) <= 0.02


def test_figures_b2_v4_draw_from_results(tmp_path):
    """Las figuras de B2 y V4 se dibujan desde los JSON publicados y están citadas en los documentos."""
    spec = importlib.util.spec_from_file_location("figuras_b2_v4", ROOT / "experiments" / "figuras_b2_v4.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    paths = mod.main(tmp_path)
    assert [p.name for p in paths] == ["sigma_bl_desajuste.png", "altavoces_v4.png"]
    for p in paths:
        assert p.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n" and p.stat().st_size > 10_000
        assert (ROOT / "results" / p.name).exists(), p.name
        for doc in ("README.md", "docs/auditoria.md"):
            assert f"results/{p.name}" in (ROOT / doc).read_text(encoding="utf-8"), (doc, p.name)


def test_sigma_interval_matches_mismatch_study_and_audit():
    """§2g: el intervalo sobre σ_Bl coincide con sigma_bl_desajuste.json y auditoria.md cita el JSON."""
    d = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    x = json.loads((ROOT / "results" / "diseno_pc68_xmax" / "diseno.json").read_text(encoding="utf-8"))
    m = json.loads((ROOT / "results" / "sigma_bl_desajuste.json").read_text(encoding="utf-8"))
    assert d["source_model"]["sigma_rel"]["bl"] == 0.306
    name = {"diseño": "pc68_sigma_bl_306", **{b["label"]: b["label"] for b in d["evaluation_banks"][1:]}}
    assert sorted(name.values()) == sorted(m["sigma_bl"])
    assert d["f_Hz"] == m["f"]
    for i, e in enumerate(d["performance"]):
        for k, t in name.items():  # mismo filtro (diseño con 30,6 %) evaluado en cada σ real
            assert math.isclose(e["sigma_interval"]["by_bank"][k]["AC_dB_p50"],
                                m["contrast_p50_dB"][t]["pc68_sigma_bl_306"][i], abs_tol=6e-4)
    text = (ROOT / "docs" / "auditoria.md").read_text().replace("**", "")

    def rng(s, key, nd, k=1.0):
        return f"{_es(k * s[key]['min'], nd)} – {_es(k * s[key]['max'], nd)}"

    expected = []
    for f in (125.0, 250.0, 1000.0, 2000.0):
        i = d["f_Hz"].index(f)
        s, sx = d["performance"][i]["sigma_interval"], x["performance"][i]["sigma_interval"]
        expected.append(f"| {f:g} | {rng(s, 'AC_dB_p50', 1)} | {rng(s, 'err_all_p50', 3)} | "
                        f"{rng(s, 'bright_rms_pa_p50', 2)} | {rng(sx, 'excursion_p95_max_unit_m', 3, 1000)} |")
    worst = [(min(e["sigma_interval"]["by_bank"].items(), key=lambda kv: kv[1]["AC_dB_p50"])[0],
              max(e["sigma_interval"]["by_bank"].items(), key=lambda kv: kv[1]["err_all_p50"])[0])
             for r in (d, x) for e in r["performance"]]
    assert set(worst) == {("diseño", "diseño")}  # «en las 16 bandas y en los dos ejemplos»
    xs = [e["sigma_interval"]["excursion_p95_max_unit_m"]["max"] for e in x["performance"]]
    assert max(xs) == xs[0] < x["limits"]["xmax_m"]
    expected.append(f"es {_es(1000 * xs[0], 3)} mm, a 125 Hz")
    top = [max(e["sigma_interval"]["by_bank"].items(), key=lambda kv: kv[1]["excursion_p95_max_unit_m"])[0]
           for e in x["performance"]]
    expected.append(f"en {sum(t == 'diseño' for t in top)} de {len(top)} bandas")
    for f in (160.0, 200.0):
        b = x["performance"][x["f_Hz"].index(f)]["sigma_interval"]["by_bank"]
        expected.append(f"{_es(1000 * b['pc68_sigma_bl_020']['excursion_p95_max_unit_m'], 3)} frente a "
                        f"{_es(1000 * b['diseño']['excursion_p95_max_unit_m'], 3)} mm")
    w = [d["performance"][d["f_Hz"].index(f)]["sigma_interval"]["AC_dB_p50"] for f in (125.0, 2000.0)]
    expected += [f"({_es(w[0]['max'] - w[0]['min'])} dB a 125 Hz)", f"({_es(w[1]['max'] - w[1]['min'])} dB a 2 kHz)"]
    missing = [e for e in expected if e not in text]
    assert not missing, f"auditoria.md §2g no cita estos valores: {missing}"


def test_animation_stages_match_published_results():
    """results/animacion/etapas.json (experiments/animacion_campo.py) usa las mismas cifras que los
    resultados publicados: diseño de ejemplo, comparación de métodos, Xmax a 125 Hz e intervalo sobre σ_Bl."""
    path = ROOT / "results" / "animacion" / "etapas.json"
    st = {s["key"]: s for s in json.loads(path.read_text(encoding="utf-8"))["stages"]}
    d = json.loads((ROOT / "results" / "diseno_pc68" / "diseno.json").read_text(encoding="utf-8"))
    x = json.loads((ROOT / "results" / "diseno_pc68_xmax" / "diseno.json").read_text(encoding="utf-8"))
    i = d["f_Hz"].index(1000.0)
    pairs = [(st["pinv_nominal"]["AC_dB"]["p50"], d["comparison"]["pinv"][i]["nominal"]["AC_dB"]),
             (st["pinv_real"]["AC_dB"]["p50"], d["comparison"]["pinv"][i]["actual"]["AC_dB"]["p50"]),
             (st["tikhonov_real"]["AC_dB"]["p50"], d["comparison"]["tikhonov"][i]["actual"]["AC_dB"]["p50"]),
             (st["robust_real"]["AC_dB"]["p50"], d["performance"][i]["actual"]["AC_dB"]["p50"]),
             (st["xmax_125"]["AC_dB"]["p50"], x["performance"][0]["actual"]["AC_dB"]["p50"]),
             (st["xmax_125"]["bright_rms_pa_p50"], x["performance"][0]["actual"]["bright_rms_pa"]["p50"])]
    by = d["performance"][i]["sigma_interval"]["by_bank"]
    pairs += [(st[f"sigma_{s}"]["AC_dB"]["p50"], by[f"pc68_sigma_bl_{s}"]["AC_dB_p50"]) for s in ("020", "050", "100")]
    pairs.append((st["sigma_306"]["AC_dB"]["p50"], by["diseño"]["AC_dB_p50"]))
    for a, b in pairs:
        assert math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-9), (a, b)
    e = json.loads(path.read_text(encoding="utf-8"))
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    ratio = 20 * math.log10(st["pinv_real"]["q_norm_1pa"] / st["robust_real"]["q_norm_1pa"])
    for txt in (f"up to {max(st['pinv_nominal']['drive_db']):.0f} dB above plain radiation", f"about {ratio:.0f} dB less",
                f"equivalent to β ≈ {e['beta_equivalente_robusto']:.3f}"):
        assert txt in readme, txt
    assert math.isclose(e["beta_oraculo"], json.loads((ROOT / "results" / "robustez_oraculo.json").read_text(
        encoding="utf-8"))["oracle"]["pc68_sigma_bl_306"]["1000.0"]["tikhonov_oracle_beta"])
    # etapas 8 y 9: mismos FIR y ecualización que results/fir_pc68 (filtros publicados)
    fir = json.loads((ROOT / "results" / "fir_pc68" / "fir.json").read_text(encoding="utf-8"))
    lv = [(b["fc_Hz"], b["bright_rms_pa"]["p50"]) for b in fir["third_octaves"]]
    for (fa, a), (fb, b) in zip(st["fir_eq"]["level_third_eq"], lv):
        assert fa == fb and math.isclose(a, b, rel_tol=1e-6)
    assert math.isclose(st["fir_eq"]["max_input_pa"]["fir_eq"], fir["max_input"]["pa"], rel_tol=1e-6)
    assert math.isclose(st["fir_eq"]["eq_max_boost_dB"], fir["eq"]["max_boost_dB"], rel_tol=1e-6)
    assert st["fir"]["fir_max_abs_dAC_dB"] < 0.05 and st["fir_eq"]["eq_max_abs_dAC_dB"] < 0.05
    assert e["fir"]["fir_eq"]["pulse_err_p50"] < e["fir"]["fir"]["pulse_err_p50"]
    for txt in (f"{100 * e['fir']['fir']['pulse_err_p50']:.0f} % to {100 * e['fir']['fir_eq']['pulse_err_p50']:.0f} %",):
        assert txt in readme, txt
