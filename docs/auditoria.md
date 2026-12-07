# Auditoría del código original y resultados de la integración

## 1. Código original (`legacy/AcousticBeamforming.m`)

| ID | Hallazgo | Evidencia | Estado en Python |
|---|---|---|---|
| A1 | `pinv` sin regularizar sobre una H casi singular: cond(H) = 6,4·10¹⁴ (16 monopolos, d = 2,15 cm, 1 kHz) | `tests/test_legacy_golden.py`; AcousticSourceModeling, `legacy/validacion_2026/VALIDACION.md`, T6 | Se conserva `pressure_matching_pinv` para trazabilidad; se añaden Tikhonov, robusto y ACC |
| A2 | La solución `pinv` no es reproducible entre implementaciones: ‖Q‖ = 1,4·10¹³ (Octave) frente a 9,4·10¹³ (NumPy). Las presiones difieren hasta 0,02 Pa por receptor | `test_pinv_solution_is_not_numerically_reproducible` | Documentado |
| A3 | `H` = e^{−jkr}/(4πr) omite jωρ0, pero el campo graficado lo incluye (+77,6 dB a 1 kHz) | lectura del código | `monopole_free_field` incluye jωρ0; `legacy_green` reproduce el original |
| A4 | Nivel de referencia `p_ref = p0 = 1,21` (densidad del aire) en lugar de 20 µPa (+95,6 dB) | lectura del código | No hay mapas en dB SPL todavía |
| A5 | Separación de 2,15 cm: imposible con el PC68-4, cuyo diámetro efectivo es 52 mm (Sd = 21,2 cm²) | geometría | La integración usa 8,9 cm, la separación de la tesis |

La matriz H se reproduce frente a Octave con un error relativo < 10⁻¹³.

## 2. Integración con fuentes reales (etapa 5)

Montaje del experimento:

- **Fuentes.** 16 altavoces PC68-4 en pantalla infinita, separados 8,9 cm (longitud 1,42 m). Modelo con bobina LR2 ajustada a la medición REW, en el banco de AcousticSourceModeling.
- **Receptores.** 37 en un semicírculo de 3 m; zona brillante de 3 receptores en torno a 115°.
- **Variabilidad.** σ_Bl ∈ {2, 5, 10, 30,6} %. Re, Mms, Cms y Rms usan los σ de la tesis, sin verificar.
- **Conjuntos.** 40 arreglos para estimar la estadística de las ganancias y 80 arreglos independientes para evaluar.
- **Reproducción.** `python experiments/variabilidad_ts.py` genera `results/variabilidad_ts.json`, `results/robustez_oraculo.json` y `results/variabilidad_ts.png`.

Contraste acústico [dB] a 1 kHz, con fuentes nominales → mediana con fuentes variables [percentiles 5–95]:

| Método | σ_Bl = 2 % | 5 % | 10 % | 30,6 % | Esfuerzo nominal |
|---|---|---|---|---|---|
| PM `pinv` (original) | 21,8 → −1,6 [−9,8; 3,6] | 21,8 → −1,1 | 21,8 → −0,3 | 21,8 → 0,1 | +68,7 dB |
| PM Tikhonov β = 10⁻³ | 17,6 → 17,4 [17,2; 17,5] | 17,6 → 17,3 | 17,6 → 16,9 | 17,6 → 13,9 [11,9; 15,9] | −7,6 dB |
| PM robusto | 17,6 → 17,4 [17,2; 17,5] | 17,5 → 17,3 | 17,4 → 17,0 | 16,9 → **15,5** [14,7; 16,2] | −8,1 a −13,2 dB |
| ACC β = 10⁻³ | 17,8 → 17,4 | 17,8 → 16,9 | 17,8 → 16,0 | 17,8 → 11,0 [7,2; 14,1] | −1,3 dB |

Conclusiones, todas condicionadas a los σ supuestos y al modelo sin acoplamiento mutuo:

1. **El `pinv` del original no sirve con fuentes reales por debajo de ~1,6 kHz.** Con la menor dispersión simulada (σ_Bl = 2 %; dispersión de la ganancia ≈ 6 %, dominada por Mms), el contraste cae de 21,8 a −1,6 dB y el error de reproducción crece en muchos órdenes de magnitud (de 0,09 a 2·10⁵ a 1 kHz). La causa es el condicionamiento: cond(H) es 4,6·10¹⁵ a 125 Hz y 1,3·10⁵ a 1 kHz. A 2 kHz (cond = 2,4) `pinv` y Tikhonov coinciden.
2. **El diseño robusto iguala al mejor Tikhonov posible sin ajustar β.** Lo comparé con un "oráculo": el Tikhonov cuyo β se eligió minimizando el error sobre el propio conjunto de evaluación. El robusto, que no ve ese conjunto, iguala o mejora su error medio en las 12 combinaciones de σ y frecuencia (`results/robustez_oraculo.json`). A 1 kHz y σ_Bl = 30,6 %: oráculo 0,259 (β = 0,032), robusto 0,258, Tikhonov β = 10⁻³ 0,398.
3. **Sobreestimar σ cuesta poco; subestimarlo, bastante.** A 1 kHz:
   - Con σ real de 2 %, diseñar suponiendo 30,6 % sube el error de 0,181 a 0,205 (+13 %).
   - Con σ real de 30,6 %, diseñar suponiendo 2 % lo sube de 0,258 a 0,371 (+44 %).
   - Conviene una estimación conservadora de σ.
4. **ACC logra el mayor contraste nominal, pero es el más sensible a la variabilidad.** A 250 Hz y σ_Bl = 30,6 % cae de 8,8 a 1,5 dB. Su error de reproducción es alto por construcción, porque no controla la fase en la zona brillante.
5. **Arriba de c/(2d) = 1,93 kHz hay aliasing espacial.** El contraste cae a 10–11 dB en 3,15–4 kHz para todos los métodos. Es un límite de la geometría, no de los algoritmos.

## 3. Limitaciones y supuestos

- Los σ de la tesis (incluido σ_Bl = 30,6 %) no están verificados contra Laurin y Reichard (2008); ver AcousticSourceModeling, `docs/auditoria.md`, bloqueo B2. Por eso los resultados se dan como barrido de σ_Bl.
- Sin acoplamiento mutuo de radiación entre altavoces; pistón rígido; bobina sin variación entre unidades.
- Todos los resultados son simulaciones. No hay mediciones del arreglo.
