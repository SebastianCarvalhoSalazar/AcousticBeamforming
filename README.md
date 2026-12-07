# AcousticBeamforming

Beamforming algorithm based on the paper "Comparison of Strategies for Accurate Reproduction of a Target Signal with Compact Arrays of Loudspeakers for the Generation of Zones of Private Sound and Silence" (F. Olivieri, F. Fazi, P. Nelson and S. Fontana, *J. Audio Eng. Soc.*, 2016).

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/Assets/Example.jpg" width="50%"></img>

## Original MATLAB code

The original script is archived in [`legacy/`](legacy/README.md) (tag `v0-legacy`), together with its known issues.

## Python package

`src/acoustic_beamforming/` contains:

- **Geometry**: the same layout as the original script.
- **Propagation**: free-field monopole and baffled piston, with the correct jωρ0 pressure scale.
- **Source design methods**: pressure matching (`pinv`, Tikhonov, and a robust design against source variability) and acoustic contrast control.
- **Metrics**: acoustic contrast, reproduction error and array effort.

Real loudspeaker sources come from AcousticSourceModeling through the file contract in [`docs/integracion.md`](docs/integracion.md).

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python experiments/variabilidad_ts.py     # writes results/
```

Main results with 16 simulated Dayton PC68-4 drivers (details in [`docs/auditoria.md`](docs/auditoria.md), in Spanish):

- **Unregularized `pinv` (the original method)**: it loses all acoustic contrast below about 1.6 kHz, even with the smallest simulated driver spread (σ_Bl = 2 %, source-gain spread ≈ 6 %).
- **Robust pressure matching**: a regularization weighted by the variance of the source gains. It matches the best a-posteriori-tuned Tikhonov without tuning any parameter. At σ_Bl = 30.6 % and 1 kHz it keeps a median contrast of 15.5 dB, against 13.9 dB for Tikhonov with a fixed β.

All results are simulations under stated assumptions; there are no array measurements yet.

Documentation (in Spanish; index and traceability matrix in [`docs/README.md`](docs/README.md)): [`docs/fisica.md`](docs/fisica.md) (equations and derivation), [`docs/auditoria.md`](docs/auditoria.md), [`docs/arquitectura.md`](docs/arquitectura.md), [`docs/datos.md`](docs/datos.md), [`docs/integracion.md`](docs/integracion.md), [`docs/referencias.md`](docs/referencias.md).
