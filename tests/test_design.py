"""Herramienta de diseño de arreglos (acoustic_beamforming.design).

Lo que se verifica:
1. Coincide con el experimento validado (experiments/variabilidad_ts.py) en la misma geometría.
2. Los filtros de tensión reproducen, con el altavoz nominal, la velocidad volumétrica de diseño.
3. Linealidad: duplicar el objetivo duplica tensión y excursión y no cambia el contraste.
4. La excursión sigue x = √2|U|/(ω·Sd).
5. Los conjuntos de estimación y evaluación están separados.
6. Errores físicos: fuentes que no caben, receptores detrás de la pantalla, número de fuentes.
7. La CLI escribe filtros, reporte y figura.
8. Límites impuestos (``enforce_limits``): la tensión nunca supera el límite; la excursión del
   percentil 95 en arreglos de evaluación queda en Xmax; donde las cotas no actúan el diseño no
   cambia; y el diseño acotado mejora la alternativa de escalar el filtro sin restricción.
   Estas pruebas usan Xmax = 1 mm, un valor de prueba para que la cota actúe en tres bandas; el del
   PC68-4 según su ficha técnica es 2,0 mm (examples/diseno_pc68_xmax.json).
9. Intervalo sobre σ (``evaluation_banks``): evaluar en el propio banco de diseño reproduce el
   desempeño principal; el filtro no cambia; mín. y máx. acotan los valores por banco; bancos
   incompatibles o sin arreglos de evaluación son un error. La coincidencia con el experimento
   independiente ``sigma_bl_desajuste.py`` se verifica en ``test_docs_consistency.py``.
"""

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from acoustic_beamforming.design import design_array, design_from_config, geometry_from_config, main
from acoustic_beamforming.geometry import Geometry, beam_geometry
from acoustic_beamforming.propagation import baffled_piston
from acoustic_beamforming.sources import load_source_bank

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "diseno_pc68.json"
BANK = ROOT / "data" / "source_banks" / "pc68_sigma_bl_306.npz"


@pytest.fixture(scope="module")
def bank():
    return load_source_bank(BANK)


@pytest.fixture(scope="module")
def geo():
    return beam_geometry(spacing=0.089)


@pytest.fixture(scope="module")
def design(bank, geo):
    return design_array(bank, geo, 1.0, "robust", n_estimation=40, compare=("pinv", "tikhonov"))


def test_matches_validated_experiment(bank, design):
    spec = importlib.util.spec_from_file_location("vt", ROOT / "experiments" / "variabilidad_ts.py")
    vt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vt)
    ref = vt.run_bank(BANK)
    for i in range(bank.f.size):
        for mine, theirs in ((design.performance[i], ref["methods"]["PM robusto"]),
                             (design.comparison["tikhonov"][i], ref["methods"]["PM Tikhonov β=1e-3"])):
            t = theirs["actual"][i] if "actual" in theirs else None
            for k in ("p5", "p50", "p95"):
                assert mine["actual"]["AC_dB"][k] == pytest.approx(t["AC_dB"][k], abs=1e-3)
                assert mine["actual"]["err_all"][k] == pytest.approx(t["err_all"][k], rel=1e-6, abs=1e-3)
            assert mine["nominal"]["effort_dB"] == pytest.approx(theirs["nominal"][i]["effort_dB"], abs=1e-4)


def test_voltage_filters_drive_nominal_speaker_to_design_q(bank, geo, design):
    q_from_v = design.voltage * bank.u_nominal[:, None] / bank.vg
    assert np.allclose(q_from_v, design.q, rtol=1e-12)
    i = int(np.flatnonzero(bank.f == 1000)[0])
    c, rho = bank.metadata["air"]["c"], bank.metadata["air"]["rho"]
    p = baffled_piston(geo.sources, geo.receivers, 1000.0, bank.radius, c=c, rho=rho) @ q_from_v[i]
    level = np.sqrt(np.mean(np.abs(p[geo.bright]) ** 2))
    assert level == pytest.approx(design.performance[i]["nominal"]["bright_rms_pa"], rel=1e-12)
    # pinv (mínimos cuadrados sin regularizar) queda más cerca del objetivo con fuentes nominales;
    # la regularización cambia nivel por robustez
    assert design.comparison["pinv"][i]["nominal"]["bright_rms_pa"] > design.performance[i]["nominal"]["bright_rms_pa"]


def test_linearity_in_target(bank, geo, design):
    d2 = design_array(bank, geo, 2.0, "robust")
    assert np.allclose(d2.voltage, 2 * design.voltage)
    for a, b in zip(d2.performance, design.performance):
        assert a["actual"]["AC_dB"]["p50"] == pytest.approx(b["actual"]["AC_dB"]["p50"], abs=1e-9)
        assert a["excursion_peak_m"]["nominal_max"] == pytest.approx(2 * b["excursion_peak_m"]["nominal_max"])


def test_excursion_formula(bank, design):
    i = 0
    w = 2 * np.pi * bank.f[i]
    x = np.sqrt(2) * np.abs(design.q[i]) / (w * np.pi * bank.radius**2)
    assert design.performance[i]["excursion_peak_m"]["nominal_max"] == pytest.approx(x.max())


def test_estimation_and_evaluation_sets_are_disjoint(bank, geo):
    """Cambiar los arreglos de evaluación cambia la evaluación pero no el diseño."""
    a = design_array(bank, geo, 1.0, "robust", n_estimation=40)
    tampered = load_source_bank(BANK)
    object.__setattr__(tampered, "u", tampered.u.copy())
    tampered.u[40:] = tampered.u_nominal  # evaluación con fuentes nominales
    b = design_array(tampered, geo, 1.0, "robust", n_estimation=40)
    assert np.array_equal(a.voltage, b.voltage)
    assert b.performance[9]["actual"]["AC_dB"]["p50"] == pytest.approx(b.performance[9]["nominal"]["AC_dB"])
    with pytest.raises(ValueError, match="n_estimation"):
        design_array(bank, geo, 1.0, n_estimation=bank.u.shape[0])


def test_robust_beats_pinv_on_held_out_arrays(design):
    i = int(np.flatnonzero(design.f == 1000)[0])
    assert design.performance[i]["actual"]["AC_dB"]["p50"] > design.comparison["pinv"][i]["actual"]["AC_dB"]["p50"] + 10


def test_physical_errors(bank):
    with pytest.raises(ValueError, match="no caben"):
        design_array(bank, beam_geometry(spacing=0.0215), 1.0)  # separación del código original
    g = beam_geometry(spacing=0.089)
    with pytest.raises(ValueError, match="delante de la pantalla"):
        design_array(bank, Geometry(g.sources, g.receivers * np.array([1, -1, 1]), g.bright), 1.0)
    with pytest.raises(ValueError, match="fuentes"):
        design_array(bank, beam_geometry(n_sources=8, spacing=0.089), 1.0)


def test_at_target_scaling(bank, geo, design):
    """Escalar los filtros con la ganancia 'at_target' lleva la mediana del nivel al objetivo."""
    for i, e in enumerate(design.performance):
        k = 10 ** (e["at_target"]["gain_dB"] / 20)
        d = design_array(bank, geo, k, "robust")
        assert d.performance[i]["actual"]["bright_rms_pa"]["p50"] == pytest.approx(1.0, rel=1e-9)
        assert np.abs(d.voltage[i]).max() == pytest.approx(e["at_target"]["voltage_max_rms"], rel=1e-9)
        if i > 2:
            break


def test_limits_and_alias_warnings(bank, geo):
    d = design_array(bank, geo, 1.0, limits={"voltage_rms": 1.0, "xmax_m": 1e-3})
    assert any("tensión" in w for w in d.warnings)
    assert any("Xmax" in w and "125 Hz" in w for w in d.warnings)
    assert any("aliasing" in w for w in d.warnings)
    assert d.report["f_spatial_alias_Hz"] == pytest.approx(bank.metadata["air"]["c"] / (2 * 0.089))


def test_geometry_from_config_points_and_indices(geo):
    spec = {"sources": {"points": geo.sources.tolist()}, "receivers": {"points": geo.receivers.tolist()},
            "bright": {"indices": np.flatnonzero(geo.bright).tolist()}}
    g2 = geometry_from_config(spec)
    assert np.array_equal(g2.bright, geo.bright) and np.allclose(g2.receivers, geo.receivers)
    g3 = geometry_from_config(json.loads(EXAMPLE.read_text())["geometry"])
    assert np.array_equal(g3.bright, geo.bright) and np.allclose(g3.sources, geo.sources)


def test_cli_writes_outputs(tmp_path):
    d = main([str(EXAMPLE), "-o", str(tmp_path)])
    rows = list(csv.DictReader(open(tmp_path / "filtros.csv", encoding="utf-8")))
    assert len(rows) == d.f.size * d.voltage.shape[1]
    v = complex(float(rows[0]["V_real"]), float(rows[0]["V_imag"]))
    assert abs(v) == pytest.approx(float(rows[0]["V_rms"]), rel=1e-5)
    rep = json.loads((tmp_path / "diseno.json").read_text(encoding="utf-8"))
    assert rep["source_model"]["sigma_rel"]["bl"] == pytest.approx(0.306)
    assert (tmp_path / "diseno.png").stat().st_size > 0
    assert design_from_config(json.loads(EXAMPLE.read_text()), EXAMPLE.parent).voltage.shape == d.voltage.shape


# --- Límites impuestos ----------------------------------------------------------------------------

@pytest.fixture(scope="module")
def bounded(bank, geo):
    return design_array(bank, geo, 1.0, "robust", n_estimation=40, limits={"xmax_m": 1e-3},
                        enforce_limits=True)


def test_enforced_xmax_holds_on_held_out_arrays(bounded):
    active = [e for e in bounded.performance if e["bounded"]["active"]]
    assert [e["f_Hz"] for e in active] == [125.0, 160.0, 200.0]
    for e in bounded.performance:
        # cota fijada con el p95 de los arreglos de estimación; se verifica en los de evaluación
        assert e["excursion_peak_m"]["p95_max_unit"] <= 1e-3 * 1.02
    assert all("limitado por Xmax" in w for w in bounded.warnings if "limitado" in w)
    assert sum("limitado por Xmax" in w for w in bounded.warnings) == 3


def test_enforced_design_unchanged_where_bounds_inactive(design, bounded):
    for i, e in enumerate(bounded.performance):
        if not e["bounded"]["active"]:
            assert np.array_equal(bounded.q[i], design.q[i])


def test_enforced_design_beats_scaling_on_held_out_arrays(bounded):
    """Donde Xmax actúa, el diseño acotado da más nivel y menos error que escalar el filtro
    robusto sin restricción hasta que quepa (mismo Xmax, arreglos no usados en el diseño)."""
    for e in bounded.performance:
        if e["bounded"]["active"]:
            base = e["bounded"]["baseline_scaled"]
            assert e["actual"]["err_all"]["p50"] < base["err_all"]["p50"]
            assert e["actual"]["bright_rms_pa"]["p50"] >= base["bright_rms_pa"]["p50"] * (1 - 1e-9)
    e125 = bounded.performance[0]
    assert e125["actual"]["bright_rms_pa"]["p50"] > 3 * e125["bounded"]["baseline_scaled"]["bright_rms_pa"]["p50"]


def test_enforced_voltage_limit_is_exact(bank, geo):
    d = design_array(bank, geo, 1.0, "tikhonov", limits={"voltage_rms": 3.0}, enforce_limits=True)
    assert np.abs(d.voltage).max() <= 3.0 * (1 + 1e-9)
    assert any(e["bounded"]["active"] and e["bounded"]["binding"] == "voltage" for e in d.performance)


def test_at_limit_respects_both_limits(bank, geo, design):
    d = design_array(bank, geo, 1.0, "robust", limits={"voltage_rms": 2.0, "xmax_m": 1e-3})
    for e in d.performance:
        k = 10 ** (e["at_limit"]["gain_dB"] / 20)
        assert k * e["voltage_max_rms"] <= 2.0 * (1 + 1e-9)
        assert k * e["excursion_peak_m"]["p95_max_unit"] <= 1e-3 * (1 + 1e-9)
        assert e["at_limit"]["bright_rms_pa_p50"] == pytest.approx(k * e["actual"]["bright_rms_pa"]["p50"])


def test_enforce_limits_errors(bank, geo):
    with pytest.raises(ValueError, match="necesita"):
        design_array(bank, geo, 1.0, enforce_limits=True)
    with pytest.raises(ValueError, match="robust y tikhonov"):
        design_array(bank, geo, 1.0, "pinv", limits={"xmax_m": 1e-3}, enforce_limits=True)


def _same_bank_with(bank, **changes):
    import dataclasses
    return dataclasses.replace(bank, **changes)


def test_sigma_interval_on_design_bank_reproduces_performance(bank, geo, design):
    d = design_array(bank, geo, 1.0, "robust", n_estimation=40, evaluation_banks={"copia": bank})
    np.testing.assert_array_equal(d.q, design.q)
    for e in d.performance:
        a, b = e["sigma_interval"]["by_bank"]["copia"], e["sigma_interval"]["by_bank"]["diseño"]
        assert a == pytest.approx(b, rel=1e-12)
        assert b["AC_dB_p50"] == e["actual"]["AC_dB"]["p50"]
        assert b["excursion_p95_max_unit_m"] == e["excursion_peak_m"]["p95_max_unit"]
    assert [x["label"] for x in d.report["evaluation_banks"]] == ["diseño", "copia"]


def test_sigma_interval_bounds_and_filter_unchanged(bank, geo, design):
    other = load_source_bank(ROOT / "data" / "source_banks" / "pc68_sigma_bl_020.npz")
    d = design_array(bank, geo, 1.0, "robust", n_estimation=40, evaluation_banks={"s2": other})
    np.testing.assert_array_equal(d.voltage, design.voltage)  # evaluar no rediseña
    for e in d.performance:
        s = e["sigma_interval"]
        for k in ("AC_dB_p50", "err_all_p50", "bright_rms_pa_p50", "excursion_p95_max_unit_m"):
            vals = [v[k] for v in s["by_bank"].values()]
            assert s[k]["min"] == min(vals) and s[k]["max"] == max(vals)
    assert design.report.get("evaluation_banks") is None and "sigma_interval" not in design.performance[0]


def test_sigma_interval_errors(bank, geo):
    with pytest.raises(ValueError, match="distintos"):
        design_array(bank, geo, 1.0, evaluation_banks={"x": _same_bank_with(bank, radius=bank.radius * 1.01)})
    nominal = dict(bank.metadata, nominal={**bank.metadata["nominal"], "bl": 1.0})
    with pytest.raises(ValueError, match="distintos"):
        design_array(bank, geo, 1.0, evaluation_banks={"x": _same_bank_with(bank, metadata=nominal)})
    with pytest.raises(ValueError, match="no quedan arreglos"):
        design_array(bank, geo, 1.0, n_estimation=40, evaluation_banks={"x": _same_bank_with(bank, u=bank.u[:40])})
    cfg = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    cfg["evaluation_banks"] = [cfg["evaluation_banks"][0]] * 2
    with pytest.raises(ValueError, match="repetido"):
        design_from_config(cfg, EXAMPLE.parent)
