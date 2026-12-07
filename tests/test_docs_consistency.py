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
