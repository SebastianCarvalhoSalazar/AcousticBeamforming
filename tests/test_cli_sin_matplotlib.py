"""Sin matplotlib (extra ``[plot]``), las órdenes ``abf-design`` y ``abf-fir`` fallan antes de calcular,
con un mensaje que dice qué instalar; con ``--no-plot`` funcionan sin él."""

import builtins
import importlib.util
from pathlib import Path

import pytest

from acoustic_beamforming import design, fir

ROOT = Path(__file__).resolve().parents[1]
CASOS = [(design, ROOT / "examples" / "diseno_pc68.json", "design_from_config"),
         (fir, ROOT / "examples" / "fir_pc68.json", "fir_from_config")]


@pytest.fixture
def sin_matplotlib(monkeypatch):
    real_find, real_import = importlib.util.find_spec, builtins.__import__

    def find_spec(name, *a, **k):
        return None if name.split(".")[0] == "matplotlib" else real_find(name, *a, **k)

    def importar(name, *a, **k):
        if name.split(".")[0] == "matplotlib":
            raise ModuleNotFoundError("No module named 'matplotlib'")
        return real_import(name, *a, **k)

    monkeypatch.setattr(importlib.util, "find_spec", find_spec)
    monkeypatch.setattr(builtins, "__import__", importar)


@pytest.mark.parametrize("modulo,ejemplo,calculo", CASOS)
def test_missing_matplotlib_fails_before_computing(modulo, ejemplo, calculo, sin_matplotlib, monkeypatch,
                                                    tmp_path, capsys):
    def no_calcular(*a, **k):
        raise AssertionError("no debe calcular si la figura no se puede hacer")

    monkeypatch.setattr(modulo, calculo, no_calcular)
    with pytest.raises(SystemExit) as e:
        modulo.main([str(ejemplo), "-o", str(tmp_path)])
    assert e.value.code == 2
    assert "acoustic-beamforming[plot]" in capsys.readouterr().err
    assert not any(tmp_path.iterdir())


def test_no_plot_works_without_matplotlib(sin_matplotlib, tmp_path):
    d = design.main([str(ROOT / "examples" / "diseno_pc68.json"), "-o", str(tmp_path), "--no-plot"])
    assert (tmp_path / "diseno.json").exists() and not (tmp_path / "diseno.png").exists()
    assert d.voltage.size > 0
