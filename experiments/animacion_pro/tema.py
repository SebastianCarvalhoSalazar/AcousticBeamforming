"""Temas de color. Mapas divergentes de Kovesi (colorcet), perceptualmente uniformes y simétricos.

Oscuro: CET-D4 (azul–negro–rojo): el cero es casi negro, el silencio se funde con el fondo grafito.
Claro: CET-D1A (azul–blanco–rojo): el cero es gris muy claro.
Semántica fija en todo el video: azul/rojo = signo de la presión; ámbar = zona brillante y valor de la
etapa actual; gris neutro = etapas anteriores, referencias y región fuera de la validez del modelo.
Ámbar frente a azul/rojo se separa por luminosidad además de tono (lectura con daltonismo).
"""

from __future__ import annotations

import colorcet as cc
from matplotlib.colors import ListedColormap

FUENTE = "Inter"

TEMAS = {
    "oscuro": {
        "nombre": "oscuro",
        "fondo": "#15171b",
        "pantalla": "#2b2e34",
        "marco": "#1d1f23",
        "cono": "#3a3d43",
        "suspension": "#26282c",
        "domo": "#45484f",
        "tornillo": "#8a8f98",
        "receptor": "#c7cbd1",
        "acento": "#f2b134",
        "tinta": "#eceef1",
        "tinta_2": "#a3a9b2",
        "tinta_3": "#6d737c",
        "tarjeta": (0.105, 0.115, 0.135, 0.95),
        "borde_tarjeta": (1, 1, 1, 0.07),
        "linea": "#3a3f47",
        "cercano": "#4a4e55",
        "cmap": ListedColormap(cc.cm["CET_D4"](range(256)), name="CET_D4"),
        "cmap_nombre": "CET-D4",
        "previo": "#5a6069",
        "xmax": "#ffffff",
    },
    "claro": {
        "nombre": "claro",
        "fondo": "#f4f4f2",
        "pantalla": "#e2e2df",
        "marco": "#2a2c30",
        "cono": "#3b3e44",
        "suspension": "#24262a",
        "domo": "#4a4d54",
        "tornillo": "#9aa0a8",
        "receptor": "#4a4f57",
        "acento": "#c77d00",
        "tinta": "#1d2024",
        "tinta_2": "#555b63",
        "tinta_3": "#8a9099",
        "tarjeta": (1, 1, 1, 0.97),
        "borde_tarjeta": (0, 0, 0, 0.06),
        "linea": "#d4d6d9",
        "cercano": "#c4c6c9",
        "cmap": ListedColormap(cc.cm["CET_D9"](range(256)), name="CET_D9"),
        "cmap_nombre": "CET-D9",
        "previo": "#b9bdc3",
        "xmax": "#ffffff",
    },
}
