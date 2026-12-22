# Documentación de AcousticBeamforming

| Documento | Contenido |
|---|---|
| [`fisica.md`](fisica.md) | Propagación, métodos de diseño (con la derivación del PM robusto) y métricas |
| [`auditoria.md`](auditoria.md) | Problemas del código original y resultados con fuentes reales |
| [`arquitectura.md`](arquitectura.md) | Estructura, calidad y plan |
| [`datos.md`](datos.md) | Procedencia de bancos, salidas de Octave y resultados |
| [`integracion.md`](integracion.md) | Contrato `.npz` con AcousticSourceModeling (idéntico en ambos repositorios) |
| [`referencias.md`](referencias.md) | Bibliografía con estado de verificación (idéntico en ambos repositorios) |
| [`publicacion.md`](publicacion.md) | Publicación en PyPI con Trusted Publishing: configuración única y pasos de cada versión |

## Matriz de trazabilidad

| Afirmación | Código | Prueba | Resultado |
|---|---|---|---|
| H coincide con el original (< 10⁻¹³); la solución `pinv` no es reproducible entre implementaciones | `propagation.legacy_green`, `solvers.pressure_matching_pinv` | `tests/test_legacy_golden.py` | `tests/golden/` |
| Fórmula del error esperado bajo variabilidad de las ganancias | `solvers.expected_error` | `test_expected_error_formula_matches_monte_carlo` | — |
| El PM robusto minimiza el error esperado | `solvers.pressure_matching_robust` | `test_robust_solution_is_minimum_of_expected_error` | — |
| El robusto iguala al Tikhonov oráculo | `experiments/variabilidad_ts.py` | `tests/test_docs_consistency.py` | `results/robustez_oraculo.json` |
| Costo de suponer un σ_Bl equivocado en las 16 bandas: diseñar con 10 o 30,6 % acota el peor arrepentimiento en ≈ 24 % y la pérdida de contraste en < 1 dB; con 2 o 5 %, hasta +108 % y 3,2 dB | `experiments/sigma_bl_desajuste.py` | `tests/test_docs_consistency.py` | `results/sigma_bl_desajuste.json`, figura `results/sigma_bl_desajuste.png` (`experiments/figuras_b2_v4.py`) |
| Con otros altavoces (V4): el contraste no cambia con el altavoz (≤ 0,02 dB a 1 kHz), sí el nivel en graves (+4,4 y +5,5 dB a 160 Hz con PC83-4 y PS95-8) y la separación mínima | `experiments/altavoces_v4.py` | `tests/test_docs_consistency.py` | `results/altavoces_v4.json`, figura `results/altavoces_v4.png` (`experiments/figuras_b2_v4.py`) |
| Tabla de contraste a 1 kHz | `experiments/variabilidad_ts.py` | `tests/test_docs_consistency.py` | `results/variabilidad_ts.json` |
| La herramienta de diseño reproduce el experimento de variabilidad | `design.design_array` | `tests/test_design.py::test_matches_validated_experiment` | — |
| Ejemplo de diseño: nivel logrado, ganancia, tensión y excursión para el objetivo | `examples/diseno_pc68.json` | `tests/test_docs_consistency.py` | `results/diseno_pc68/diseno.json` |
| Diseño con σ_Bl = 30,6 % (decisión del autor sobre B2) y desempeño como intervalo sobre σ_Bl = 2–30,6 %: 30,6 % es el extremo pesimista en contraste y error en las 16 bandas; con Xmax impuesto, la excursión p95 queda por debajo de 2,0 mm en los cuatro bancos | `design.design_array(evaluation_banks=...)`, `examples/diseno_pc68*.json` | `tests/test_design.py`, `tests/test_docs_consistency.py::test_sigma_interval_matches_mismatch_study_and_audit` | `results/diseno_pc68*/diseno.json` (`sigma_interval`) |
| El diseño con límites impuestos es el óptimo (SLSQP, KKT) y mejora escalar el filtro | `solvers.pressure_matching_robust_bounded` | `tests/test_solvers.py` | — |
| Muestreo en frecuencia exacto en los bins; la respuesta del FIR coincide con la convolución | `fir.fir_from_response`, `fir.fir_response` | `tests/test_fir.py` | — |
| Filtros FIR del ejemplo: a menos de 0,5 dB (contraste) y 1 dB (nivel) del diseño ideal en los tercios de octava; atenuación fuera de banda; sin ecualización, Xmax respetado | `examples/fir_pc68.json` | `tests/test_fir.py`, `tests/test_docs_consistency.py` | `results/fir_pc68/` |
| Longitud y ventana del FIR: apartamiento, atenuación fuera de banda y latencia | `experiments/fir_convergencia.py` | `tests/test_docs_consistency.py` | `results/fir_convergencia.json` |
| Ecualización del FIR: contraste sin cambio, nivel plano desde 200 Hz, entrada máxima por Xmax y compromiso según el inicio | `fir.eq_gain_db`, `fir.eq_tradeoff`, `examples/fir_pc68.json` | `tests/test_fir.py`, `tests/test_docs_consistency.py` | `results/fir_pc68/fir.json` (`eq`, `max_input`) |
| Ancho de la rampa de ecualización bajo 200 Hz | `experiments/eq_rampa.py` | `tests/test_docs_consistency.py` | `results/eq_rampa.json` |
| Ejemplo con Xmax impuesto (2,0 mm, ficha técnica del PC68-4): nivel, contraste y error frente al filtro escalado | `examples/diseno_pc68_xmax.json` | `tests/test_design.py`, `tests/test_docs_consistency.py` | `results/diseno_pc68_xmax/diseno.json` |
| Dirección variable del haz con la matriz 8 × 8 de PC68-4 a 1 kHz (simulación, pistón en pantalla, sin acoplamiento): en 1080 direcciones de la trayectoria, mediana del contraste entre 14,8 y 16,3 dB y máximo a ≤ 4,4° de la dirección pedida | `steering`, `matrix` (`Matriz`, `trayectoria`), `experiments/matriz_direccion.py`, `examples/matriz_8x8.json` | `tests/test_matriz_direccion.py` (los 1080 instantes), `tests/test_matrix.py`, `tests/test_steering_teoria.py` | `results/matriz_8x8/` |
| Casos que explican el problema de la matriz (1 kHz salvo indicación, 1 Pa pedido a 3 m, simulación): un pistón es casi omnidireccional (−0,25 dB a 90°); retardo y suma hacia 40° da 13,6 dB de contraste y el PM robusto 15,6 dB; a 250 Hz el haz es ancho (7,0 dB); a 3150 Hz el máximo cae en el lóbulo de rejilla predicho (−36°), que H no distingue de 40°; el PM sin robustez da 19,0 dB con unidades idénticas pero −0,4 dB de mediana con las simuladas y 16,7 mm de excursión (Xmax 2 mm) | `steering.delay_and_sum`, `steering.grating_lobe_*`, `matrix` (`medir`, `escalar`), `experiments/matriz_capitulos.py`, `examples/matriz_capitulos.json` | `tests/test_matriz_capitulos.py`, `tests/test_matrix.py`, `tests/test_steering_teoria.py` | `results/matriz_capitulos/` |
