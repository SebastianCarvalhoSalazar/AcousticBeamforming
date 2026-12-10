# Animación profesional del control de zonas sonoras (borrador para aprobación)

Estado: pasos 1 y 2 del pedido (inventario, storyboard y fotogramas de prueba en dos temas).
El render completo, el test extendido y el MP4 se hacen después de la aprobación.

## Cómo regenerar

```bash
python experiments/animacion_pro/render.py --storyboard            # results/animacion_pro/storyboard.md
python experiments/animacion_pro/render.py --fotogramas            # portada, etapa 5 y etapa 8, dos temas
python experiments/animacion_pro/render.py --fotogramas --tema oscuro --claves etapa5
```

Dependencias añadidas: `pyvista`, `vtk` (render 3D sin pantalla por EGL) y `colorcet` (mapas de Kovesi).
La caché de campos se escribe en `results/animacion_pro/_cache/` (ignorada por git).

## Pipeline elegido: PyVista/VTK + matplotlib, compuestos en Python

- **Por qué no Blender.** El contenedor no tiene GPU. Cycles en CPU tarda decenas de segundos por cuadro a 1080p,
  así que unos 4000 cuadros llevarían días. EEVEE necesita una GPU con OpenGL.
- **Por qué VTK.** Renderiza sin pantalla (EGL con Mesa) en unos 1,5 s por cuadro a 1080p, con iluminación,
  oclusión ambiental (SSAO) y antialiasing (SSAA). El campo es una textura RGBA calculada en NumPy, así que el
  color de cada punto es exactamente el del mapa de color.
- **Paneles y texto.** Se dibujan con matplotlib (tipografía Inter, ecuaciones en mathtext, la sintaxis TeX de
  matplotlib, sin instalar LaTeX) sobre un lienzo transparente y se componen con PIL.
- **Un solo comando.** El video completo se codificará con ffmpeg (H.264, yuv420p) al final del mismo script.

## Inventario: archivos y números que se usan (leídos por código)

| Fuente | Qué se toma |
|---|---|
| `data/source_banks/pc68_sigma_bl_{306,100,050,020}.npz` | ganancias de los 120 arreglos simulados, radio del pistón a = 25,98 mm (Sd = 21,2 cm²), aire (c, ρ) |
| `data/source_banks/pc68_sigma_bl_306_fft4096.npz` | banco denso para los FIR (481 bins) |
| `results/diseno_pc68/diseno.json` | excursión sin límite a 125 Hz (15,6 mm para 1 Pa) |
| `results/diseno_pc68_xmax/diseno.json` y `examples/diseno_pc68_xmax.json` | diseño acotado por Xmax = 2,0 mm |
| `results/robustez_oraculo.json` | mejor β de Tikhonov a posteriori (0,032) |
| `examples/fir_pc68.json` | FIR: 48 kHz, 2048 coeficientes, latencia 21,3 ms, ecualización desde 200 Hz |
| `experiments/animacion_campo.py` (`compute`, `compute_fir`, `add_time_stages`) | todas las cifras por etapa; su test ya las compara con los JSON publicados |
| `src/acoustic_beamforming/propagation.py` (`baffled_piston`) | el campo en las mallas finas |
| `src/acoustic_beamforming/design.py` | convención de excursión: x = √2·\|g·q\|/(ω·Sd) |

Cifras clave (generadas; ver `results/animacion_pro/storyboard.md`):

- **1 kHz:** contraste −2,5 dB sin control, 21,8 dB con pinv y altavoces idénticos, 0,1 dB con pinv y altavoces
  reales, 13,9 dB con Tikhonov y 15,5 dB [14,7–16,2] con PM robusto.
- **125 Hz con Xmax:** 5,1 dB.
- **Diseño final evaluado con σ_Bl de 30,6 a 2 %:** de 15,5 a 16,9 dB.
- **Pulso:** contraste de 14,1 dB sin ecualizar y 13,2 dB con ecualización; error del pulso de 31 % sin ecualizar
  y 10 % con ecualización.

Cifras nuevas, calculadas con el modelo y no publicadas antes:

- **Excursión pico pedida por pinv** (altavoces idénticos, 1 kHz): 341 mm, unas 170 veces Xmax.
- **Excursión pico máxima del arreglo mostrado a 125 Hz:** 1,76 mm (≤ 2,0 mm).

## Decisiones de diseño

- **Mallas.** El campo armónico usa una malla de 4 mm (86 puntos por λ a 1 kHz), en lugar de la de 4 cm que daba
  moiré. El pulso usa una malla de 8 mm y los 203 bins que guardan el 99,9999 % de la energía del pulso de entrada
  (hasta 2,4 kHz).
- **Campo sin iluminación.** Los planos del campo se dibujan sin luz, con el mapa de color exacto. La luz, el SSAO
  y la viñeta solo afectan a los objetos y a los bordes del cuadro.
- **Mapas de color.** Son divergentes, perceptualmente uniformes y simétricos (Kovesi, colorcet): CET-D4
  (azul–negro–rojo) en el tema oscuro y CET-D1A (azul–blanco–rojo) en el claro. El azul y el rojo se distinguen
  con deuteranopía y protanopía.
- **Semántica de color.** Ámbar = zona brillante y etapa actual; gris = etapas anteriores y referencias.
- **Zona cercana.** La zona a menos de 10·max(a, ka²/2) de un altavoz queda en gris neutro semitransparente: no
  muestra ningún valor y deja ver los altavoces. En el pulso se usa la frecuencia más alta conservada.
- **Plano vertical.** Ahora contiene el eje del haz (115°) y llega hasta 1,2 m de altura, con α = 0,42. Antes era
  paralelo a la pantalla, en y = 3,5 m. Con la cámara delante de la pantalla, un plano paralelo a ella taparía toda
  la escena.
- **Pantalla.** Es mate y se funde con el fondo hacia los bordes. Tiene huecos de 68 mm para los marcos.
- **Texto.** Una idea por frase (≤ 15 palabras, comprobado por código) y dos frases por etapa. Las ecuaciones y los
  parámetros van en un rótulo secundario.
- **Escalas temporales en pantalla.** Campo armónico: 1 ciclo = 1 s. Pulso: ralentizado unas 920 veces (12 s de
  video para 13 ms).

## Geometría del altavoz y lo que falta

De la ficha técnica oficial (URL y SHA-256 en `AcousticSourceModeling/data/external/catalogo_2a4.csv`):

- marco de 68,0 mm;
- 4 agujeros de Ø4,2 mm en un círculo de Ø73,5 mm;
- bobina de 0,75";
- Sd = 21,2 cm²;
- Xmax = 2,0 mm.

La ficha **no acota** el domo, el cono ni la suspensión. Los fotogramas usan, de forma provisional, diámetros
medidos sobre el dibujo de la ficha, suponiendo que está a escala: domo Ø21,5 mm, cono Ø38,9 mm, suspensión hasta
Ø57,9 mm y aro hasta Ø63,4 mm. Esas proporciones no cuadran con Sd según la convención habitual (cono más la mitad
de la suspensión): darían 18,4 cm² frente a 21,2 cm².

La profundidad del cono es ilustrativa. El modelo acústico no depende de nada de esto: usa un pistón plano de
radio a = 25,98 mm.
