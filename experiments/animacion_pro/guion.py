"""Guion del video: orden, duración y plano de cada bloque. Lo usan el storyboard y el render completo."""

from __future__ import annotations

# (clave de contenido, duración [s], plano de cámara, movimiento, qué se anima)
GUION = [
    ("gancho", 4.0, "general", "dolly lento hacia el plano general",
     "pulso con FIR y ecualización saliendo hacia 115°; sin texto"),
    ("portada", 6.0, "portada", "la cámara se asienta a la derecha",
     "título, subtítulo y datos del arreglo aparecen en fundido"),
    ("normal", 11.0, "general", "fijo",
     "campo a 1 kHz; curva de receptores, barras de señal y contraste crecen desde cero"),
    ("pinv_nominal", 13.0, "general → cercano a los altavoces 6–11 → general", "dolly de 2 s en cada transición",
     "las barras de señal suben; en el cercano, conos vecinos en oposición de fase"),
    ("pinv_real", 11.0, "general", "fijo",
     "la curva de receptores se transforma; el contador baja desde el valor de la etapa 2"),
    ("tikhonov_real", 10.0, "general", "fijo", "las barras de señal bajan; la curva se transforma"),
    ("robust_real", 12.0, "general", "fijo", "ídem; el rótulo secundario muestra la ecuación"),
    ("xmax_125", 13.0, "general → cercano a los conos → general", "dolly de 2 s en cada transición",
     "campo a 125 Hz; en el cercano, cada cono se mueve con su señal y un anillo marca Xmax"),
    ("sigma", 12.0, "general", "órbita lenta de 10°",
     "cuatro pasos (σ_Bl 30,6 → 10 → 5 → 2 %); el contador recorre los cuatro valores"),
    ("fir", 15.0, "lateral al haz (pulso)", "dolly de 2 s desde el general; luego fijo",
     "el pulso viaja; cursor en la señal recibida; respuesta al impulso de los 16 FIR"),
    ("fir_eq", 14.0, "lateral al haz (pulso)", "fijo",
     "nivel por tercio de octava: la curva sin EQ se transforma en la ecualizada; pulso recibido"),
    ("resumen", 11.0, "general", "órbita lenta de vuelta al plano inicial", "las cinco líneas aparecen una a una"),
]

NUMERO_ETAPA = {"normal": 1, "pinv_nominal": 2, "pinv_real": 3, "tikhonov_real": 4, "robust_real": 5,
                "xmax_125": 6, "sigma": 7, "fir": 8, "fir_eq": 9}


def duracion_total() -> float:
    return sum(d for _, d, *_ in GUION)
