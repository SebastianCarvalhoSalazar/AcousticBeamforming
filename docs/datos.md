# Procedencia de los datos

| Archivo | Qué es | Origen | Reproducción |
|---|---|---|---|
| `data/source_banks/pc68_sigma_bl_{020,050,100,306}.npz` | 120 arreglos de 16 Dayton PC68-4 simulados; velocidad volumétrica a 2,83 V en 16 tercios de octava de 125 Hz a 4 kHz | AcousticSourceModeling, `experiments/banco_fuentes.py`. Modelo LR2 ajustado a la medición REW al aire libre; σ_Bl barrido; resto de σ de la tesis | Semillas 2046, 2076, 2126 y 2332. Se regeneraron con `simulation.bank_builder` y `experiments/configs/banco_pc68.json`: U idéntica bit a bit; los metadatos incluyen ahora la procedencia de Bl y de los σ |
| `data/source_banks/pc68_sigma_bl_306_n64.npz` | 120 arreglos de 64 Dayton PC68-4 simulados (σ_Bl = 30,6 %), mismas bandas; para la matriz 8 × 8 | AcousticSourceModeling, `experiments/banco_fuentes.py --solo-matriz` | Semilla 2332; las 16 primeras unidades de cada arreglo son las del banco de 16. SHA-256 `9a07f2c6a314f7913b0b9245b62acde318697ac5a6fb15326a5c485ae941cde7` (también en `results/matriz_8x8/resumen.json`) |
| `tests/golden/legacy_abf_1khz_*.csv` | H, Q = pinv(H)·p y P = H·Q del script original a 1 kHz | Octave 8.4 | `OUT=tests/golden octave --no-gui -q tests/golden/generar_golden.m` |
| `results/*.json`, `results/*.png` | Resultados del experimento de variabilidad | `experiments/variabilidad_ts.py` | Determinista con semilla; `tests/test_docs_consistency.py` lo verifica con tolerancia rtol = max(1e-6, 10·κ(H)·ε), porque otras versiones de NumPy/SciPy cambian los campos mal condicionados (ver allí) |
| `results/diseno_pc68/` (`diseno.json`, `filtros.csv`, `diseno.png`) | Ejemplo de la herramienta de diseño | `python -m acoustic_beamforming.design examples/diseno_pc68.json -o results/diseno_pc68` | Verificado con tolerancia en `tests/test_docs_consistency.py` |
| `results/matriz_8x8/` (`direcciones.npz`, `resumen.json`) | Filtros y desempeño de la matriz 8 × 8 en cada cuadro de la trayectoria de dirección | `python experiments/matriz_direccion.py` | Verificado con tolerancia en `tests/test_matriz_direccion.py` |
| `results/matriz_capitulos/` (`casos.npz`, `resumen.json`) | Casos de la matriz 8 × 8 para explicar el problema: pistón solo, en fase, retardo y suma, PM robusto a 250/1000/3150 Hz y PM sin robustez, escalados a la presión objetivo | `python experiments/matriz_capitulos.py` | Verificado con tolerancia en `tests/test_matriz_capitulos.py` |

Todo lo anterior son **simulaciones o salidas de código**. Este repositorio no contiene mediciones acústicas.
