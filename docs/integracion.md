# Contrato de integración AcousticSourceModeling → AcousticBeamforming

Este documento es idéntico en los dos repositorios.

Los repositorios son independientes: ninguno importa código del otro. AcousticSourceModeling **escribe** un banco de fuentes en `.npz` y AcousticBeamforming lo **lee**.

## Formato (versión 1)

| Clave | Forma | Unidad | Contenido |
|---|---|---|---|
| `f` | [n_f] | Hz | Frecuencias |
| `U` | [n_arrays, n_sources, n_f] complejo (complex128 o complex64) | m³/s RMS | Velocidad volumétrica de cada altavoz con la tensión `vg`; convención e^{jωt} |
| `U_nominal` | [n_f] complejo | m³/s RMS | Ídem, altavoz con parámetros nominales |
| `radius` | escalar | m | Radio equivalente del pistón, sqrt(Sd/π) |
| `vg` | escalar | V RMS | Tensión de excitación |
| `metadata` | cadena JSON | — | `format_version`, modelo, parámetros nominales, bobina, aire, `sigma_rel`, `seed`, `rejected_fraction`, `assumptions`, `notes` y, si el banco viene de `bank_builder`, `provenance` (origen de Bl, de los σ y archivo de impedancia) |

AcousticBeamforming usa la ganancia g = U/U_nominal. Un filtro diseñado para fuentes nominales, que pide la velocidad volumétrica q, produce g·q con la fuente real.

## Productor y consumidor

- **Productor**: `acoustic_source_modeling.simulation.source_bank.generate_source_bank`. Desde una configuración: `simulation.bank_builder` (CLI). Los bancos publicados salen de `experiments/banco_fuentes.py` con `experiments/configs/banco_pc68.json` (AcousticSourceModeling).
- **Consumidor**: `acoustic_beamforming.sources.load_source_bank`, que rechaza otras versiones y dimensiones incoherentes. La herramienta de diseño `acoustic_beamforming.design` lo usa.
- **Archivos actuales**: `AcousticBeamforming/data/source_banks/pc68_sigma_bl_{020,050,100,306}.npz`. Cada uno tiene 120 arreglos de 16 PC68-4 y 16 tercios de octava de 125 Hz a 4 kHz, y se regeneran con el script anterior. `pc68_sigma_bl_306_fft4096.npz`, para filtros FIR, tiene las mismas unidades que `pc68_sigma_bl_306.npz` (misma semilla: las unidades sorteadas no dependen de las frecuencias) en los 481 bins de una FFT de 4096 puntos a 48 kHz entre 23,4 Hz y 5648 Hz, con U en complex64 (~7 MB). `pc68_sigma_bl_306_n64.npz`, para la matriz 8 × 8 de AcousticBeamforming, es el mismo escenario con la misma semilla y los mismos tercios de octava, pero con 64 unidades por arreglo (120 × 64; las 16 primeras unidades del arreglo 0 coinciden con las del banco de 16).

## Cadena de diseño de arreglos

```bash
# 1. AcousticSourceModeling: medición de impedancia + configuración → banco
python -m acoustic_source_modeling.simulation.bank_builder mi_altavoz.json -o banco.npz
# 2. AcousticBeamforming: banco + geometría y objetivo → filtros y desempeño esperado
python -m acoustic_beamforming.design mi_arreglo.json -o salida/
# 3. (opcional) filtros FIR: banco en la rejilla k·fs/K de una FFT → coeficientes por altavoz
python -m acoustic_beamforming.fir mi_fir.json -o salida_fir/
```

1. **Generador.** Ajusta Re, Mms, Cms, Rms y la bobina a la impedancia medida al aire libre, con Bl fijo, porque no es identificable con la impedancia sola. Luego sortea los parámetros por Monte Carlo. La configuración debe declarar de dónde salen Bl (`bl_provenance`) y los σ (`sigma_provenance`).
2. **Herramienta de diseño.**
   - Estima μ y s² de la ganancia con los primeros `n_estimation` arreglos y diseña con ellos.
   - Evalúa con los arreglos restantes.
   - Entrega:
     - `filtros.csv`: tensión compleja por altavoz y frecuencia, V = q·vg/U_nominal;
     - `diseno.json`: contraste, nivel logrado, ganancia para el objetivo, tensión y excursión x = √2|g·q|/(ω·Sd), con percentiles, advertencias y los supuestos del banco;
     - `diseno.png`.
   - Requisitos de su configuración:
     - la separación entre altavoces debe ser al menos 2·radius;
     - los receptores deben estar delante de la pantalla.
   - Ejemplo: AcousticBeamforming, `examples/diseno_pc68.json`.
3. **Identidad que une los dos pasos.** Sin tubo, la velocidad volumétrica del banco es U = Sd·u_diafragma. Se prueba en AcousticSourceModeling (`tests/test_bank_builder.py`).

## Supuestos que viajan con el banco

- Pantalla infinita, sin acoplamiento mutuo.
- Pistón rígido.
- Bobina LR2 sin variación entre unidades.
- Aire a 20 °C.
- σ de la tesis sin verificar, salvo σ_Bl, que se barre. La herramienta de diseño usa 30,6 % (decisión del autor sobre B2, 2026-12-10) y da el desempeño como intervalo sobre los bancos de 2, 5, 10 y 30,6 % (`evaluation_banks`; AcousticBeamforming, `docs/auditoria.md` §2g).
- Modelo lineal: la excursión que informa la herramienta de diseño solo es válida si es pequeña frente a Xmax, que el banco no contiene (el del PC68-4 es de 2,0 mm según la ficha técnica del fabricante; AcousticSourceModeling, `docs/datos.md`).
