# Código legacy: MATLAB original

`AcousticBeamforming.m` es el script MATLAB original de este repositorio. Estaba en la raíz y se movió aquí sin modificarlo; el estado anterior está etiquetado como `v0-legacy`. No se mantiene: el desarrollo nuevo está en `src/acoustic_beamforming/`.

Hace pressure matching con `pinv` para 16 monopolos separados 2,15 cm, a 1 kHz, con 37 receptores en un semicírculo de 3 m y un haz a 115°.

Problemas encontrados (detalle en [`docs/auditoria.md`](../docs/auditoria.md)):

- `cond(H)` = 6,4·10¹⁴; la solución `pinv` exige un esfuerzo +243 dB mayor que delay-and-sum y **no es reproducible numéricamente**: ‖Q‖ vale 1,4·10¹³ en Octave y 9,4·10¹³ en NumPy.
- `H` no incluye el factor jωρ0, pero el campo graficado sí (+77,6 dB a 1 kHz).
- El mapa en "dB SPL" usa `p_ref = p0 = 1,21` (la densidad del aire) en vez de 20 µPa: desplazamiento de 95,6 dB.

Salidas de referencia para las pruebas: `tests/golden/` (generadas con Octave 8.4 por `tests/golden/generar_golden.m`).
