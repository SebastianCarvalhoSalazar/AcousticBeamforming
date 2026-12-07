"""Los resultados citados en docs/auditoria.md salen de results/*.json, y esos JSON se regeneran
exactamente con experiments/variabilidad_ts.py."""

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _es(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def test_results_regenerate_exactly(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("variabilidad_ts", ROOT / "experiments" / "variabilidad_ts.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "OUT", tmp_path)
    mod.main()
    for name in ("variabilidad_ts.json", "robustez_oraculo.json"):
        assert json.loads((tmp_path / name).read_text()) == json.loads((ROOT / "results" / name).read_text())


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
