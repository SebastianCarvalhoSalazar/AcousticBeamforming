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

## 2b. Herramienta de diseño: filtros y desempeño esperado (`acoustic_beamforming.design`)

La herramienta toma un banco de fuentes y una configuración (geometría, zona brillante, objetivo, método) y entrega:

- los filtros como tensión compleja por altavoz y frecuencia (`filtros.csv`);
- el desempeño en arreglos simulados que no se usaron para diseñar;
- la tensión y la excursión que exigen esos filtros;
- advertencias físicas.

Las fórmulas están en `fisica.md` §4.

**Verificación.**

- Con la geometría y el banco del §2, reproduce el experimento `variabilidad_ts.py`: los percentiles coinciden con diferencias de 10⁻³ dB o menos, por redondeo (`tests/test_design.py`).
- La excursión coincide con la de AcousticSourceModeling (`Response.excursion_peak`, alimentado con la tensión de cada filtro), con una diferencia relativa máxima de 6·10⁻¹⁶. Fue una comprobación puntual entre los dos repositorios. La identidad U = Sd·u_diafragma en la que se apoya se prueba en AcousticSourceModeling (`tests/test_bank_builder.py`).

**Ejemplo** (`examples/diseno_pc68.json` → `results/diseno_pc68/`):

- 16 PC68-4 separados 8,9 cm, σ_Bl = 30,6 %, PM robusto.
- Objetivo: 1 Pa RMS en la zona brillante, a 3 m.
- Los percentiles se calculan sobre 80 arreglos de evaluación.

| f [Hz] | Contraste, mediana [p5; p95] [dB] | Nivel logrado, mediana [Pa] | Ganancia para el objetivo [dB] | Tensión máx. para el objetivo [V RMS] | Excursión p95 para el objetivo [mm] |
|---|---|---|---|---|---|
| 125 | 5,3 [4,8; 5,7] | 0,22 | +13,3 | 28,7 | 15,576 |
| 250 | 7,6 [6,8; 7,8] | 0,33 | +9,7 | 9,1 | 1,469 |
| 1000 | 15,5 [14,7; 16,2] | 0,75 | +2,5 | 3,0 | 0,041 |
| 2000 | 18,9 [15,9; 21,6] | 0,84 | +1,5 | 4,6 | 0,015 |

Hallazgos que el experimento del §2 no mostraba:

1. **El diseño regularizado no alcanza el nivel pedido.** A 1 kHz el PM robusto logra una mediana de 0,75 Pa, y Tikhonov β = 10⁻³ logra 0,83 Pa. A 125 Hz el robusto se queda en 0,22 Pa. El objetivo 1/0 penaliza la presión en la zona oscura y la regularización limita el esfuerzo, así que el mínimo queda por debajo del nivel pedido. Como el modelo es lineal, escalar los filtros recupera el nivel sin cambiar el contraste. Por eso la herramienta informa esa ganancia y lo que cuesta en tensión y excursión.
2. **A baja frecuencia, el límite de este arreglo es la excursión, no el algoritmo.** Para 1 Pa a 125 Hz, la excursión pico del percentil 95 sería de 15,6 mm. El modelo de Thiele–Small supone una excursión pequeña frente a Xmax. Según la ficha técnica del fabricante, el Xmax del PC68-4 es de 2,0 mm: ese objetivo pediría 7,8 veces Xmax, así que no es realizable. La herramienta lo verifica cuando se le da el límite (`limits.xmax_m`), y puede imponerlo en el diseño (§2c).
3. **Con fuentes reales, `pinv` es además inestable en nivel.** A 1 kHz la mediana del nivel en la zona brillante es de 737 Pa, frente a 1 Pa pedido.

Todo esto son simulaciones con σ sin verificar (B2 de AcousticSourceModeling) y sin acoplamiento mutuo.

## 2c. Xmax y tensión máxima como restricciones del diseño (`enforce_limits`)

**Problema.** La herramienta del §2b diseña sin restricción y luego advierte si la excursión o la tensión pasan el límite. Eso no dice qué hacer cuando lo pasan. La salida inmediata es escalar el filtro hasta que quepa, pero así se pierde nivel en todas las fuentes por igual, aunque solo una esté en el límite.

**Solución.** Con `"enforce_limits": true`, cada filtro minimiza el mismo error esperado del PM robusto (o el de Tikhonov) con una cota de amplitud por altavoz, |q_i| ≤ q_max (`solvers.pressure_matching_robust_bounded`). Es un problema convexo y se resuelve por gradiente proyectado acelerado. Las fórmulas de las cotas están en `fisica.md` §4.

**Verificación** (`tests/test_solvers.py`, `tests/test_design.py`):

- El óptimo coincide con un optimizador independiente (SLSQP de SciPy, en variables reales) y cumple las condiciones de Karush–Kuhn–Tucker.
- Con las cotas inactivas, el filtro es idéntico al del diseño sin restricción.
- Con la cota activa, su error esperado es menor o igual que el del filtro escalado, para cuatro niveles de cota.
- La tensión nunca supera el límite. La excursión del percentil 95, medida en los arreglos de evaluación, queda en Xmax: la cota se fija con los arreglos de estimación.

**Ejemplo** (`examples/diseno_pc68_xmax.json` → `results/diseno_pc68_xmax/`). Mismo arreglo y banco que el §2b, objetivo de 1 Pa. **Xmax = 2,0 mm** es el valor nominal de la [ficha técnica del PC68-4](https://www.parts-express.com/pedocs/specs/295-150--dayton-audio-pc68-4-specifications.pdf) (Dayton Audio, distribuida por Parts Express; consultada el 2026-12-09). Es coherente con el volumen desplazado de la misma ficha, Vd = Sd·Xmax = 21,2 cm² × 0,2 cm = 4,2 cm³, así que es la excursión de pico en un sentido, la misma que compara la herramienta. No se midió en las unidades del proyecto, y la ficha no dice con qué criterio de distorsión se define.

Frecuencias donde la cota actúa (medianas sobre 80 arreglos de evaluación; "escalado": filtro robusto sin restricción, escalado hasta cumplir la misma cota):

| f [Hz] | Nivel, acotado [Pa] | Nivel, escalado [Pa] | Contraste, acotado [dB] | Contraste, escalado [dB] | Error, acotado | Error, escalado | Excursión p95, acotado [mm] |
|---|---|---|---|---|---|---|---|
| 125 | 0,207 | 0,120 | 5,1 | 5,3 | 0,782 | 0,824 | 1,92 |

**Hallazgo.** Con el Xmax del fabricante, la cota solo actúa a 125 Hz. El filtro robusto sin restricción del §2b pasaría el límite ahí: su excursión p95 es de 3,35 mm. Escalarlo hasta 2,0 mm deja 0,120 Pa. El diseño acotado da 1,7 veces más nivel (+4,8 dB) con menos error, a cambio de 0,2 dB de contraste. Frente al filtro sin restricción, que no es realizable, pierde solo 0,3 dB de nivel (0,207 frente a 0,215 Pa). A 160 Hz la excursión del filtro sin restricción (1,72 mm) ya cabe. Ninguno de los dos llega a 1 Pa a baja frecuencia: con este altavoz, el arreglo no puede dar ese nivel ahí.

## 2d. Filtros FIR implementables (`abf-fir`)

**Problema.** Los filtros de los §2b y §2c son un valor complejo por altavoz en cada tercio de octava. Un procesador de audio necesita, en cambio, un filtro en el tiempo por altavoz.

**Supuestos explícitos.** Se eligieron; no salen de mediciones ni de un equipo concreto. Todos son parámetros de `fir` en la configuración:

- Frecuencia de muestreo de 48 kHz.
- Banda de control de 125 Hz a 4 kHz en tercios de octava (111–4490 Hz), con transiciones de coseno alzado de un tercio de octava (88–5657 Hz). Fuera, ganancia nula.
- Objetivo: la zona brillante recibe la señal de entrada retrasada el tiempo de propagación desde el centro del arreglo (8,7 ms) más la latencia del FIR.
- 2048 coeficientes con ventana de Tukey α = 0,5, es decir, 21,3 ms de latencia.
- Sin ecualización.
- Lo demás, como en el §2c: PM robusto y Xmax = 2,0 mm impuesto en cada frecuencia.

**Método.** Muestreo en frecuencia. Se diseña en cada bin de una FFT de 4096 puntos (Δf = 11,7 Hz) con el banco `pc68_sigma_bl_306_fft4096.npz`, que tiene las mismas unidades que el de tercios de octava. Luego se toma la IFFT, se recorta y se aplica la ventana. Las fórmulas están en `fisica.md` §5.

**Verificación** (`tests/test_fir.py`):

- Con N = K y ventana rectangular, el FIR reproduce exactamente la respuesta deseada en los bins.
- La respuesta en frecuencia con que se calculan las métricas coincide con la convolución en el tiempo.
- Se compara con el diseño ideal por frecuencia en los 16 tercios de octava, con los mismos 80 arreglos de evaluación. Esas frecuencias no caen en la rejilla (quedan entre 0,07 y 0,47 bins de un bin), así que la diferencia incluye la interpolación entre bins, el recorte y la ventana.

**Longitud y ventana** (`experiments/fir_convergencia.py` → `results/fir_convergencia.json`). Δ es el mayor apartamiento de las medianas frente al diseño ideal en los 16 tercios de octava. Las ganancias fuera de banda están en dB respecto al máximo en banda.

| N | Ventana | Latencia [ms] | máx. \|ΔAC\| [dB] | máx. \|Δnivel\| [dB] | máx. \|Δerror\| | Ganancia bajo 88 Hz [dB] | Ganancia sobre 5657 Hz [dB] | Excursión p95 máx. [mm] |
|---|---|---|---|---|---|---|---|---|
| 512 | rectangular | 5,3 | 0,12 | 2,48 | 0,021 | −13,2 | −44,5 | 1,70 |
| 512 | Tukey α = 0,5 | 5,3 | 0,23 | 3,07 | 0,034 | −11,7 | −55,3 | 1,48 |
| 512 | Hann | 5,3 | 0,73 | 3,73 | 0,062 | −11,2 | −47,6 | 1,36 |
| 1024 | rectangular | 10,7 | 0,09 | 0,36 | 0,006 | −17,4 | −59,5 | 1,99 |
| 1024 | Tukey α = 0,5 | 10,7 | 0,05 | 1,22 | 0,008 | −15,0 | −74,3 | 1,86 |
| 1024 | Hann | 10,7 | 0,15 | 2,51 | 0,024 | −13,5 | −60,5 | 1,60 |
| 2048 | rectangular | 21,3 | 0,03 | 0,57 | 0,002 | −24,9 | −70,1 | 1,98 |
| 2048 | Tukey α = 0,5 | 21,3 | 0,03 | 0,42 | 0,001 | −20,9 | −86,5 | 2,00 |
| 2048 | Hann | 21,3 | 0,04 | 0,74 | 0,006 | −17,7 | −71,5 | 1,86 |
| 4096 | rectangular | 42,7 | 0,03 | 0,17 | 0,001 | −35,4 | −77,9 | 1,94 |
| 4096 | Tukey α = 0,5 | 42,7 | 0,01 | 0,01 | 0,000 | −32,6 | −101,4 | 1,99 |
| 4096 | Hann | 42,7 | 0,02 | 0,02 | 0,001 | −24,7 | −83,6 | 1,91 |

**Elección.** La tolerancia adoptada (un supuesto) es |ΔAC| ≤ 0,5 dB y |Δnivel| ≤ 1 dB en todos los tercios de octava.

- La cumplen N = 1024 con ventana rectangular y todas las variantes de 2048 y 4096 coeficientes.
- Se elige 2048 con Tukey: tiene margen en nivel (0,42 dB) y la mayor atenuación sobre la banda entre las de 2048 (−86,5 dB).
- N = 1024 rectangular también cumple, con la mitad de latencia (10,7 ms), a cambio de 27 dB menos de atenuación sobre la banda y 3,5 dB menos bajo ella.
- Qué latencia es aceptable depende de la aplicación, y no está definido en el proyecto.
- Los mayores apartamientos están a 125 Hz, cerca de la resonancia del altavoz (117 Hz), donde los filtros cambian rápido con la frecuencia.

**Resultado del ejemplo** (`examples/fir_pc68.json` → `results/fir_pc68/`):

- **Contraste por tercio de octava** (suponiendo espectro plano dentro de cada banda): queda a menos de 0,2 dB del ideal en la frecuencia central, salvo a 2500 Hz, donde da 15,7 dB frente a 16,8 dB. La banda incluye la caída de contraste hacia 3 kHz (aliasing espacial por encima de 1928 Hz). Es la diferencia entre promediar la banda y evaluar su centro, no un error del FIR: en la frecuencia central, el FIR y el ideal coinciden (< 0,01 dB).
- **Excursión:** el p95 máximo es de 2,00 mm, con Xmax impuesto. Por debajo de la banda no pasa de 0,17 mm.
- **Respuesta en la zona brillante:** no es plana. Va de 0,21 Pa a 125 Hz a 0,85 Pa a 1,6 kHz por cada Pa de entrada (12 dB), porque no se ecualiza. Ecualizarla a plano no es realizable con este altavoz a baja frecuencia (§2b).
- **Retardos:** la propagación agrega 8,7 ms y el FIR 21,3 ms.

**Limitaciones.**

- Solo simulación.
- El FIR se evalúa en régimen permanente frecuencia por frecuencia. Para el modelo lineal, eso equivale a la convolución (se prueba).
- El banco empieza en 23,4 Hz: no se evalúa la excursión por debajo de esa frecuencia.

## 3. Limitaciones y supuestos

- Los σ de la tesis (incluido σ_Bl = 30,6 %) no están verificados contra Laurin y Reichard (2008); ver AcousticSourceModeling, `docs/auditoria.md`, bloqueo B2. Por eso los resultados se dan como barrido de σ_Bl.
- Sin acoplamiento mutuo de radiación entre altavoces; pistón rígido; bobina sin variación entre unidades.
- Todos los resultados son simulaciones. No hay mediciones del arreglo.
- Los filtros FIR (§2d) dependen de supuestos elegidos: frecuencia de muestreo, banda, longitud, ventana y latencia. No se ecualiza la respuesta en la zona brillante.
