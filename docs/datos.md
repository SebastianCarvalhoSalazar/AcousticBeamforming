# Procedencia de los datos

| Archivo | Qué es | Origen | Reproducción |
|---|---|---|---|
| `data/source_banks/pc68_sigma_bl_{020,050,100,306}.npz` | 120 arreglos de 16 Dayton PC68-4 simulados; velocidad volumétrica a 2,83 V en 16 tercios de octava de 125 Hz a 4 kHz | AcousticSourceModeling, `experiments/banco_fuentes.py`. Modelo LR2 ajustado a la medición REW al aire libre; σ_Bl barrido; resto de σ de la tesis | Semillas 2046, 2076, 2126 y 2332. Se regeneraron y son idénticos bit a bit |
| `tests/golden/legacy_abf_1khz_*.csv` | H, Q = pinv(H)·p y P = H·Q del script original a 1 kHz | Octave 8.4 | `OUT=tests/golden octave --no-gui -q tests/golden/generar_golden.m` |
| `results/*.json`, `results/*.png` | Resultados del experimento de variabilidad | `experiments/variabilidad_ts.py` | Determinista; lo verifica `tests/test_docs_consistency.py` |

Todo lo anterior son **simulaciones o salidas de código**. Este repositorio no contiene mediciones acústicas.
