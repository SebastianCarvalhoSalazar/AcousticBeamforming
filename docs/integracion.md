# Contrato de integración AcousticSourceModeling → AcousticBeamforming

Este documento es idéntico en los dos repositorios.

Los repositorios son independientes: ninguno importa código del otro. AcousticSourceModeling **escribe** un banco de fuentes en `.npz` y AcousticBeamforming lo **lee**.

## Formato (versión 1)

| Clave | Forma | Unidad | Contenido |
|---|---|---|---|
| `f` | [n_f] | Hz | Frecuencias |
| `U` | [n_arrays, n_sources, n_f] complejo | m³/s RMS | Velocidad volumétrica de cada altavoz con la tensión `vg`; convención e^{jωt} |
| `U_nominal` | [n_f] complejo | m³/s RMS | Ídem, altavoz con parámetros nominales |
| `radius` | escalar | m | Radio equivalente del pistón, sqrt(Sd/π) |
| `vg` | escalar | V RMS | Tensión de excitación |
| `metadata` | cadena JSON | — | `format_version`, modelo, parámetros nominales, bobina, aire, `sigma_rel`, `seed`, `rejected_fraction`, `assumptions`, `notes` |

AcousticBeamforming usa la ganancia g = U/U_nominal. Un filtro diseñado para fuentes nominales, que pide la velocidad volumétrica q, produce g·q con la fuente real.

## Productor y consumidor

- **Productor**: `acoustic_source_modeling.simulation.source_bank.generate_source_bank`; script `experiments/banco_fuentes.py` (AcousticSourceModeling).
- **Consumidor**: `acoustic_beamforming.sources.load_source_bank`, que rechaza otras versiones y dimensiones incoherentes.
- **Archivos actuales**: `AcousticBeamforming/data/source_banks/pc68_sigma_bl_{020,050,100,306}.npz`. Cada uno tiene 120 arreglos de 16 PC68-4 y 16 tercios de octava de 125 Hz a 4 kHz, y se regeneran con el script anterior.

## Supuestos que viajan con el banco

- Pantalla infinita, sin acoplamiento mutuo.
- Pistón rígido.
- Bobina LR2 sin variación entre unidades.
- Aire a 20 °C.
- σ de la tesis sin verificar, salvo σ_Bl, que se barre.
