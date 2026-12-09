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
- **Array design tool** (`design`, CLI `abf-design`): from a source bank and a JSON config (geometry, bright zone, target level, method), it writes per-driver complex voltage filters and the expected performance on simulated arrays not used in the design: contrast, achieved level, the gain needed to reach the target, and the voltage and cone excursion that gain requires. It warns about spatial aliasing, the far-field limit, and voltage or Xmax limits when given.

Real loudspeaker sources come from AcousticSourceModeling through the file contract in [`docs/integracion.md`](docs/integracion.md).

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python experiments/variabilidad_ts.py     # writes results/
abf-design examples/diseno_pc68.json -o results/diseno_pc68   # array design example
```

Main results with 16 simulated Dayton PC68-4 drivers (details in [`docs/auditoria.md`](docs/auditoria.md), in Spanish):

- **Unregularized `pinv` (the original method)**: it loses all acoustic contrast below about 1.6 kHz, even with the smallest simulated driver spread (σ_Bl = 2 %, source-gain spread ≈ 6 %).
- **Robust pressure matching**: a regularization weighted by the variance of the source gains. It matches the best a-posteriori-tuned Tikhonov without tuning any parameter. At σ_Bl = 30.6 % and 1 kHz it keeps a median contrast of 15.5 dB, against 13.9 dB for Tikhonov with a fixed β.

- **Design tool finding**: regularized designs trade level for robustness. With σ_Bl = 30.6 % the robust design reaches a median of 0.75 Pa of the 1 Pa target at 1 kHz and 0.22 Pa at 125 Hz. Reaching 1 Pa at 125 Hz would need about 16 mm of peak excursion, so at low frequency this array is limited by excursion, not by the algorithm. The PC68-4 Xmax is not in the project data, so feasibility is reported rather than decided.

All results are simulations under stated assumptions; there are no array measurements yet.

Documentation (in Spanish; index and traceability matrix in [`docs/README.md`](docs/README.md)): [`docs/fisica.md`](docs/fisica.md) (equations and derivation), [`docs/auditoria.md`](docs/auditoria.md), [`docs/arquitectura.md`](docs/arquitectura.md), [`docs/datos.md`](docs/datos.md), [`docs/integracion.md`](docs/integracion.md), [`docs/referencias.md`](docs/referencias.md).
