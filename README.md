# AcousticBeamforming

Algoritmo de beamforming basado en el artículo: "Comparison of Strategies for Accurate Reproduction of a Target Signal with Compact Arrays of Loudspeakers for the Generation of Zones of Private Sound and Silence" (F. Olivieri, F. Fazi, P. Nelson y S. Fontana, *J. Audio Eng. Soc.*, 2016).

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/Assets/Example.jpg" width="50%"></img>

## Código MATLAB original

Está en [`legacy/`](legacy/README.md) (etiqueta `v0-legacy`), con los problemas conocidos.

## Paquete Python

`src/acoustic_beamforming/` contiene:

- **Geometría**: la misma del código original.
- **Propagación**: monopolo y pistón en pantalla, con la escala jωρ0 correcta.
- **Métodos de diseño**: pressure matching con `pinv`, Tikhonov, **robusto frente a la variabilidad de las fuentes**, y control de contraste acústico.
- **Métricas**: contraste, error de reproducción y esfuerzo.

Las fuentes reales vienen de AcousticSourceModeling, a través del contrato descrito en [`docs/integracion.md`](docs/integracion.md).

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python experiments/variabilidad_ts.py     # → results/
```

Resultados principales con 16 Dayton PC68-4 simulados ([`docs/auditoria.md`](docs/auditoria.md)):

- **`pinv` sin regularizar.** Pierde todo el contraste por debajo de ~1,6 kHz con apenas 2 % de dispersión de Bl.
- **Diseño robusto.** Es una regularización cuyo peso es la varianza de las ganancias de las fuentes. Iguala al mejor Tikhonov elegido a posteriori sin ajustar ningún parámetro. Con σ_Bl = 30,6 % y 1 kHz mantiene 15,5 dB de contraste mediano, frente a 13,9 dB de Tikhonov con β fijo.

Documentación: [`docs/fisica.md`](docs/fisica.md) (ecuaciones y derivación), [`docs/auditoria.md`](docs/auditoria.md), [`docs/integracion.md`](docs/integracion.md).
