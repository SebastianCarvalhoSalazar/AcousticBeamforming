# Animación profesional del control de zonas sonoras

Video de unos 2 min 12 s que recorre las nueve etapas del diseño con el arreglo de 16 Dayton PC68-4. Partes:

- un gancho de 4 s con el pulso saliendo hacia 115°;
- la portada;
- las nueve etapas;
- un resumen.

Todo lo que se ve sale del modelo del repositorio (pistones en pantalla infinita, campo lejano, sin sala, sin
reflexiones, sin difracción de borde) y de los resultados publicados. El script los lee al ejecutarse.

Opciones aprobadas por el autor: tema claro; geometría del altavoz con la opción B (abajo); corte vertical
mostrado opaco; 1080p a 30 fps.

## Cómo regenerar (un solo comando)

```bash
pip install -e ".[animacion]"                    # pyvista, vtk, colorcet, matplotlib, pillow; además ffmpeg
python experiments/animacion_pro/render.py       # MP4 1080p30 + fotogramas clave + storyboard + textos.json
```

Opciones:

- `--res 720`: video a 1280 × 720.
- `--solo-fotogramas`: solo los PNG clave.
- `--instantes 25,70.5`: cuadros sueltos para revisar.
- `--medir 12`: segundos por cuadro.
- `--trabajos 2`: segmentos en paralelo, que se concatenan sin recodificar.

Salidas en `results/animacion_pro/`:

- `campo_pro.mp4`: H.264, yuv420p, sin audio.
- `vista_previa.gif`: cuatro fragmentos de 14 s en total para el README principal. Tiene paleta reducida, así que
  sus colores son aproximados; la referencia es el MP4.
- `fotogramas/*.png`.
- `storyboard.md`.
- `textos.json`: manifiesto de todo número y texto en pantalla, que usa el test.

La caché de campos (`_cache/`, unos 2 GB) no se versiona.

Test: `tests/test_animacion_pro.py`.

- **(a) Cifras.** Compara cada cifra del manifiesto con los JSON publicados: `results/diseno_pc68*`,
  `results/fir_pc68/fir.json`, `results/robustez_oraculo.json`, `results/animacion/etapas.json` y
  `examples/diseno_pc68_xmax.json`.
- **(b) Píxeles.** Lee los píxeles del render 3D, invierte la tabla de colores y compara con `baffled_piston` en
  puntos de control. Lo hace para el campo armónico y para el pulso, este sintetizado con todos los bins.

## Pipeline: PyVista/VTK + matplotlib, compuestos en Python

- **Sin Blender.** El contenedor no tiene GPU. Cycles en CPU tarda decenas de segundos por cuadro, y hay unos
  4000 cuadros. EEVEE necesita OpenGL con GPU.
- **Escena 3D con VTK.** Se renderiza sin pantalla por EGL/Mesa, con luz suave de tres fuentes, oclusión ambiental
  (SSAO) y antialiasing (SSAA). El campo es una textura RGBA calculada en NumPy con la tabla de colores exacta.
  El plano no recibe luz, así que el color de cada punto es el del mapa.
- **Paneles con matplotlib.** Tipografía Inter y ecuaciones en mathtext, la sintaxis TeX de matplotlib, sin LaTeX
  instalado. Se dibujan sobre un lienzo transparente y se componen con NumPy.
- **Codificación con ffmpeg.** libx264, `-preset slow -crf 20`, yuv420p y `+faststart`.

**Costo medido** (este contenedor: 4 CPU, sin GPU; media de 10 cuadros repartidos por el video):

| Resolución | s por cuadro (total) | solo la escena 3D | video completo (3960 cuadros, un proceso) |
|---|---|---|---|
| 1920 × 1080 | 0,89 | 0,36 | ≈ 59 min |
| 1280 × 720 | 0,57 | 0,20 | ≈ 38 min |

Render real de este video con `--trabajos 2`: unos 40 min de reloj (≈ 1,1 s por cuadro en cada uno de los dos
procesos). El MP4 resultante pesa 16 MB (132 s, 3960 cuadros). 720p ahorra cerca de un tercio del tiempo. La mayor parte del costo son los paneles de matplotlib, que no dependen
mucho de la resolución. La preparación (cargar resultados, campos en caché, pulso) suma unos 2–3 min. Con
`--trabajos 2` el tiempo de reloj baja, pero no a la mitad: los dos procesos comparten 4 CPU.

## Inventario: de dónde sale cada cosa

| Fuente | Qué se toma |
|---|---|
| `data/source_banks/pc68_sigma_bl_{306,100,050,020}.npz` | ganancias de los 120 arreglos simulados; a = 25,98 mm (Sd = 21,2 cm²); aire (c, ρ) |
| `data/source_banks/pc68_sigma_bl_306_fft4096.npz` | banco denso para los FIR |
| `results/diseno_pc68/diseno.json` | excursión sin límite a 125 Hz (15,6 mm para 1 Pa) |
| `results/diseno_pc68_xmax/diseno.json`, `examples/diseno_pc68_xmax.json` | diseño acotado por Xmax = 2,0 mm |
| `results/robustez_oraculo.json` | mejor β de Tikhonov a posteriori (0,032) |
| `examples/fir_pc68.json`, `results/fir_pc68/fir.json` | FIR de 2048 coeficientes a 48 kHz, latencia 21,3 ms, ecualización desde 200 Hz |
| `experiments/animacion_campo.py` (`compute`, `compute_fir`, `add_time_stages`) | cifras por etapa (contrastadas con los JSON publicados en `tests/test_docs_consistency.py`) |
| `src/acoustic_beamforming/propagation.py` (`baffled_piston`) | el campo en las mallas finas |
| `src/acoustic_beamforming/design.py` | convención de excursión: x = √2·\|g·q\|/(ω·Sd) |

Cifras nuevas, calculadas con el modelo y no publicadas antes:

- excursión pico que pide pinv con altavoces idénticos a 1 kHz: 341 mm, unas 170 veces Xmax;
- excursión pico máxima del arreglo mostrado a 125 Hz con el límite: 1,76 mm (≤ 2,0 mm).

## Decisiones de diseño

### Campo

- **Mallas.**
  - Campo armónico: malla de 4 mm (86 puntos por λ a 1 kHz). Antes era de 4 cm y daba moiré.
  - Pulso: malla de 8 mm y los 203 bins que guardan el 99,9999 % de la energía del pulso de entrada (hasta
    2,4 kHz).
  - Ajuste a la textura: el cuadrilátero del plano se extiende medio paso más allá de los extremos de la malla,
    para que el centro de cada texel caiga exactamente en su punto. Sin esto había un desfase de hasta medio paso
    en los bordes.
- **Mapa de color: CET-D9 en el tema claro.**
  - El borrador usaba CET-D1A, pero su color central no es neutro: croma 4,9 en CIELAB, un rosa visible sobre el
    fondo gris. Un campo nulo parecía presión positiva.
  - CET-D9 es divergente, perceptualmente uniforme y simétrico (Kovesi), con centro blanco neutro (croma 0,8).
    Sus extremos son menos oscuros (L = 55).
  - Tema oscuro: CET-D4.
  - La tabla tiene 255 colores, un número impar, así que el 0 cae exactamente en el color central.
  - El azul y el rojo se distinguen con deuteranopía y protanopía.
- **Escalas en pantalla.**
  - Campo armónico: ±2 veces el nivel RMS de la zona brillante. Pulso: ±1 Pa por Pa de entrada. Fuera de esos
    límites el color satura; la barra de color muestra los límites.
  - Tiempo, siempre visible: campo armónico, 1 ciclo = 1 s; pulso de las etapas 8 y 9, ralentizado ≈ 650 veces;
    pulso del gancho y la portada, ≈ 540 veces. Ambas cifras se calculan del instante en que el pulso sale del
    dominio.
- **Zona cercana.** Lo que está a menos de 10·max(a, ka²/2) de un altavoz no es válido para el modelo. Se ve en
  gris neutro semitransparente, sin ningún valor. En los planos cercanos ese gris se vuelve transparente para ver
  los conos. En el pulso se usa la frecuencia más alta conservada.
- **Transiciones entre campos.** No hay fundido de colores, que mostraría valores que el modelo no da. El campo
  nuevo avanza desde el arreglo como un frente circular (barrido radial de 1 s), y a cada lado se ve un campo
  exacto. La fase es continua en todo el video.

### Corte vertical: opaco, en un recuadro

El autor pidió mostrarlo opaco y validar las opciones. Se midió cuánto del plano horizontal y cuántos receptores
taparía un plano opaco por el eje del haz (115°) dentro de la escena:

| Cámara | h = 0,5 m | h = 0,8 m | h = 1,2 m |
|---|---|---|---|
| general | 5,9 % del plano; receptores de 120° y 125° | 8,9 % | 11,9 %; receptores de 120° y 125° |
| pulso | 10,9 % | 16,6 % | 22,9 %; receptores de 120° a 165° |
| portada | 8,7 % | 13,1 % | 18 % |

El receptor de 120° es de la zona brillante. Un plano opaco en la escena oculta datos. Uno semitransparente
(α = 0,42) mezcla los dos campos y da un patrón de cuadros que no corresponde a ningún valor.

Solución: el corte se muestra **opaco y con los colores exactos en un recuadro 2D** (abajo, al centro), con la
misma tabla de colores y la zona brillante marcada. En la escena 3D queda solo el contorno del plano del corte, con
un rótulo que remite al recuadro.

### Altavoces y cámara

- **Geometría del PC68-4, opción B.**
  - La ficha técnica oficial (URL y SHA-256 en `AcousticSourceModeling/data/external/catalogo_2a4.csv`) acota el
    marco de 68,0 mm, 4 agujeros de Ø4,2 mm en un círculo de Ø73,5 mm, Sd = 21,2 cm² y Xmax = 2,0 mm.
  - No acota el domo, el cono ni la suspensión. Medidos sobre el dibujo a 600 ppp (domo Ø21,5, cono Ø38,9,
    suspensión hasta Ø57,9 y aro hasta Ø63,4 mm), darían Sd = 18,4 cm².
  - Opción B: las proporciones del dibujo se escalan por 1,0734 para que cono + media suspensión = 2a = 51,95 mm,
    el diámetro del pistón del modelo. Quedan domo Ø23,1, cono Ø41,8, suspensión Ø62,1 y aro Ø67,6 mm. El aro
    conserva su ancho medido.
  - La profundidad del cono y la altura del domo son ilustrativas: la ficha no las da y el modelo no las usa.
- **Movimiento de los conos.** Solo en los planos cercanos, proporcional a la excursión pico calculada con la
  convención de `design.py`.
  - Etapa 2: ×0,02, reducido. Pinv pide 341 mm.
  - Etapa 6: ×4. Un anillo blanco delante de cada domo marca Xmax = 2,0 mm con la misma escala ×4.
  - El factor está siempre rotulado. El ciclo dura 1 s, como el campo.
- **Cámara.**
  - Fija dentro de cada etapa; se mueve solo en las transiciones (2 s con suavizado).
  - Planos cercanos a los conos en la etapa 2 (oposición de fase) y la 6 (Xmax), desde un ángulo lateral para que
    el movimiento en profundidad se vea.
  - Vista lateral al haz para el pulso (etapas 8 y 9) y órbita de 10° en la etapa 7.

### Efectos validados

- **SSAO.**
  - En los píxeles del campo que no tapa ningún objeto, cambia el color como máximo 1 nivel de 255 (287 653
    píxeles comparados con y sin SSAO).
  - En el test (b), el error de lectura es idéntico con y sin SSAO.
- **Viñeta y fundido.** Solo afectan a los bordes del cuadro y a la franja detrás de las tarjetas. Las tarjetas son
  casi opacas: ninguna muestra datos a medias.
- **Lectura de vuelta (test b), campo armónico a 1 kHz.**
  - Error frente al modelo: mediana 0,005 y máximo 0,047, en unidades del nivel RMS de la zona brillante, con la
    escala ±2.
  - El error crece con el gradiente del campo. Equivale a menos de 1 mm de posición subpíxel, con píxeles de unos
    5 mm en el plano.
- **Lectura de vuelta (test b), pulso.** Frente a la síntesis con todos los bins del FIR, el error queda bajo la
  tolerancia del test: mediana < 0,01 y máximo < 0,03, con la escala ±1 Pa por Pa.

### Texto y jerarquía

- **Frases y rótulos.** Cada frase tiene ≤ 15 palabras y hay dos por etapa (el test lo comprueba). La ecuación va
  en un rótulo secundario más pequeño.
- **Número clave.** Grande, en su tarjeta abajo a la izquierda, con contador animado desde el valor de la etapa
  anterior.
- **Paneles.** Rótulos directos y transiciones animadas: la curva de receptores se transforma, las barras crecen y
  el panel de contraste suma una fila por etapa.
- **Coma decimal en todo.** El test lo comprueba en los textos.
- **Color.** Ámbar = zona brillante y etapa actual; gris = etapas anteriores y referencias.
