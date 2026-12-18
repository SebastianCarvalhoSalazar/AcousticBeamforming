"""Metadatos de publicación: la versión es una sola y el README se ve completo en PyPI.

PyPI muestra el README del paquete fuera del repositorio, así que un enlace o una imagen con ruta relativa
(``docs/fisica.md``, ``Assets/...``) queda roto allí. Los enlaces al propio repositorio van como URL absolutas a
master, y cada una debe apuntar a un archivo que exista.
"""
import re
from pathlib import Path

import acoustic_beamforming

ROOT = Path(__file__).resolve().parents[1]
REPO = "SebastianCarvalhoSalazar/AcousticBeamforming"
PROPIO = re.compile(
    rf"https://(?:github\.com/{REPO}/(?:blob|tree)/master|raw\.githubusercontent\.com/{REPO}/master)/([^)\"#\s]+)"
)
ENLACE = re.compile(r"\]\(([^)\s]+)\)|(?:src|href)=\"([^\"]+)\"")


def _readme():
    return (ROOT / "README.md").read_text(encoding="utf-8")


def test_version_unica():
    """pyproject.toml y __version__ dicen lo mismo (el flujo de publicación compara además con la etiqueta)."""
    m = re.search(r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(encoding="utf-8"), re.M)
    assert m and m.group(1) == acoustic_beamforming.__version__


def test_readme_sin_rutas_relativas():
    relativos = [a or b for a, b in ENLACE.findall(_readme())
                 if not (a or b).startswith(("https://", "http://", "#", "mailto:"))]
    assert relativos == [], relativos


def test_readme_enlaces_propios_existen():
    rutas = PROPIO.findall(_readme())
    assert rutas, "el README no enlaza ningún archivo del repositorio"
    faltan = [r for r in rutas if not (ROOT / r).exists()]
    assert faltan == [], faltan
