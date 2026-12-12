# Arquitectura y plan de trabajo

## Estructura

```
geometry      arreglo lineal, matriz plana, receptores en semicírculo, zonas brillante y oscura
propagation   H (monopolo libre, pistón en pantalla, Green legacy)
solvers       pinv, Tikhonov, PM robusto, ACC
metrics       contraste, error de reproducción, esfuerzo
sources       lector del banco de fuentes (.npz v1) y estadística de las ganancias
design        herramienta de diseño: configuración → filtros de tensión, desempeño esperado, advertencias (CLI)
fir           filtros FIR por muestreo en frecuencia desde un banco en rejilla de FFT, con su verificación (CLI)
steering      direcciones (φ, e), rejilla del hemisferio, casquete brillante, trayectorias, retardo y suma, lóbulos de rejilla
experiments/  scripts reproducibles → results/ (fuera del paquete)
```

Las decisiones son las mismas que en AcousticSourceModeling (`docs/arquitectura.md`, §1):

- **Capas con dependencias en un solo sentido.** No se usa arquitectura hexagonal, porque no hay infraestructura que aislar.
- **Funciones puras sobre arreglos de NumPy.**
- **Independencia entre repositorios.** Este paquete no importa AcousticSourceModeling: solo lee el archivo definido en [`integracion.md`](integracion.md).

## Calidad y reproducibilidad

- **Pruebas** (`pytest`):
  - trazabilidad con Octave;
  - límites de propagación;
  - fórmula del error esperado frente a Monte Carlo;
  - optimalidad del diseño robusto y del ACC;
  - lector del contrato;
  - herramienta de diseño (coincidencia con el experimento, filtros, linealidad, separación de conjuntos, errores físicos, CLI);
  - casos teóricos de la dirección del haz (directividad del pistón, teorema del producto con núcleos de Dirichlet, ancho a −3 dB, lóbulos de rejilla, uniformidad de la rejilla del hemisferio);
  - regeneración de los resultados.
- **CI**: GitHub Actions con Python 3.10, 3.12 y 3.13.
- **Determinismo**: los bancos llevan semilla. Con las mismas versiones de NumPy/SciPy los resultados se regeneran bit a bit; entre versiones, la prueba admite rtol = max(1e-6, 10·κ(H)·ε). Así, la solución sin regularizar a 125–250 Hz (κ ≈ 1e14–1e15) no tiene cifras reproducibles (hallazgo A2).

## Plan

| # | Tarea | Estado | Criterio de aceptación | Riesgos |
|---|---|---|---|---|
| 1 | Archivar el código MATLAB con referencias de Octave | ✅ | H reproducida con error < 10⁻¹³ | — |
| 2 | Propagación con escala física y pistón en pantalla | ✅ | Pistón → 2× monopolo para ka → 0; directividad J1 | Sin acoplamiento mutuo |
| 3 | Tikhonov, PM robusto, ACC | ✅ | Fórmula del error esperado verificada (2 %); ACC con contraste máximo | — |
| 4 | Variabilidad TS con fuentes PC68-4 | ✅ (simulación) | Diseño robusto igual o mejor que el Tikhonov oráculo en 12/12 casos | σ sin verificar (B2) |
| 4b | Herramienta de diseño (`design.py`, `abf-design`) | ✅ (simulación) | Reproduce el experimento de variabilidad (≤ 10⁻³ dB); excursión igual a la de AcousticSourceModeling | Filtros por frecuencia (el FIR está en la fila 4d) |
| 4c | Xmax y tensión como restricciones (`enforce_limits`, `pressure_matching_robust_bounded`) | ✅ (simulación) | Óptimo igual al de SLSQP y condiciones KKT; mejora escalar el filtro (auditoría §2c) | Xmax del PC68-4 (2,0 mm) es el nominal de la ficha técnica, no medido en las unidades del proyecto |
| 4d | Filtros FIR implementables (`fir.py`, `abf-fir`) | ✅ (simulación) | A menos de 0,5 dB de contraste y 1 dB de nivel del diseño ideal en los tercios de octava, con los arreglos de evaluación (auditoría §2d) | Frecuencia de muestreo, banda, longitud, latencia y ecualización (desde 200 Hz) son supuestos; la ecualización se calcula con arreglos simulados en campo libre (auditoría §2e) |
| 5 | WPMM y LCPMM (Olivieri et al., 2016) | Pendiente | Reproducir las tendencias del artículo | Texto completo no revisado |
| 6 | Acoplamiento mutuo entre altavoces | ✅ Evaluado en simulación en AcousticSourceModeling (`docs/plan_acoplamiento_mutuo.md` §4f–4g): despreciable para los filtros del arreglo lineal de 16 y para los filtros publicados de la matriz 8 × 8; no se modela en los diseños | Impedancia mutua de pistones en pantalla por la integral de Rayleigh, contrastada con la serie de Beranek y Mellow (2012) §13.18 (texto revisado); criterio fijado antes de calcular | En la matriz, con un diseño robusto recalculado a 125 Hz y las dos caras acopladas, no es despreciable (−0,90 dB); qué caras se acoplan depende del montaje (decisión D1). Con una caja cerrada por unidad solo se acopla la cara delantera y es despreciable (≤ 0,25 dB; AcousticSourceModeling `docs/caja_cerrada.md`); sin medición del acoplamiento real |
| 7 | Validación con un arreglo medido | Bloqueado | Requiere mediciones | No hay datos |
