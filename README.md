# AcousticBeamforming

Beamforming algorithm based on the paper "Comparison of Strategies for Accurate Reproduction of a Target Signal with Compact Arrays of Loudspeakers for the Generation of Zones of Private Sound and Silence" (F. Olivieri, F. Fazi, P. Nelson and S. Fontana, *J. Audio Eng. Soc.*, 2016).

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/Assets/Example.jpg" width="50%" alt="Sound field from the original MATLAB script">

*Output of the original MATLAB script (2021, archived in `legacy/` with its known issues).*

<!-- ecosystem:start (identical in AcousticSourceModeling, AcousticBeamforming and ElectroacousticSimulator) -->
## Ecosystem

Three repositories form one electroacoustic simulation chain. Each can be used on its own; the arrows show what flows between them.

```mermaid
flowchart LR
  ASM["<b>AcousticSourceModeling</b><br/>loudspeaker and duct physics,<br/>validated against measurements"]
  ABF["<b>AcousticBeamforming</b><br/>sound-zone filter design,<br/>robust to unit-to-unit variability"]
  SIM["<b>ElectroacousticSimulator</b><br/>interactive web app<br/>and MCP server for agents"]
  ASM -- "source bank file (.npz v1)" --> ABF
  ASM -- "Python API" --> SIM
  ABF -- "Python API" --> SIM
```

| Repository | Role | Depends on |
|---|---|---|
| [AcousticSourceModeling](https://github.com/SebastianCarvalhoSalazar/AcousticSourceModeling) | Physics: Thiele–Small loudspeaker with LR2 voice coil, piston radiation, lossy ducts (Zwikker–Kosten), Thévenin sources, Monte Carlo source banks | NumPy, SciPy |
| [AcousticBeamforming](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming) | Array processing: pressure matching (robust, Tikhonov, `pinv`), acoustic contrast control, array design tool, implementable FIR filters, steerable 8 × 8 planar matrix | NumPy, SciPy; reads source banks written by AcousticSourceModeling (file contract, no import) |
| [ElectroacousticSimulator](https://github.com/SebastianCarvalhoSalazar/ElectroacousticSimulator) | Visualizer and MCP server: runs both packages, plots their results next to the measurements and exposes the same simulations as MCP tools for agents | both packages; optional extras: Streamlit and Plotly (`[app]`), MCP Python SDK (`[mcp]`) |

The source-bank contract is specified in `docs/integracion.md`, identical in AcousticSourceModeling and AcousticBeamforming.
<!-- ecosystem:end -->

## Original MATLAB code

The original script is archived in [`legacy/`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/legacy/README.md) (tag `v0-legacy`), together with its known issues.

## Python package

`src/acoustic_beamforming/` contains:

- **Geometry**: the same layout as the original script.
- **Propagation**: free-field monopole and baffled piston, with the correct jωρ0 pressure scale.
- **Source design methods**: pressure matching (`pinv`, Tikhonov, and a robust design against source variability) and acoustic contrast control.
- **Metrics**: acoustic contrast, reproduction error and array effort.
- **Array design tool** (`design`, CLI `abf-design`): from a source bank and a JSON config (geometry, bright zone, target level, method), it writes per-driver complex voltage filters and the expected performance on simulated arrays not used in the design: contrast, achieved level, the gain needed to reach the target, and the voltage and cone excursion that gain requires. It warns about spatial aliasing, the far-field limit, and voltage or Xmax limits when given.
- **Xmax and voltage as design constraints** (`"enforce_limits": true`): instead of only warning, each filter minimizes the same expected error with a per-driver amplitude bound, solved as a convex problem (accelerated projected gradient). It is checked against an independent optimizer and the optimality (KKT) conditions.
- **Performance as an interval over an unverified spread** (`"evaluation_banks"`): the filter designed with one bank is evaluated, without redesign, on held-out arrays of other banks that differ only in their spreads, and the report gives the minimum and maximum of the median contrast, reproduction error, achieved level and 95th-percentile excursion. The examples design with σ_Bl = 30.6 % and evaluate at 2, 5, 10 and 30.6 %: the 30.6 % bank gives the lowest contrast and the highest error in all 16 bands, and with Xmax enforced the excursion stays within the 2.0 mm spec in all four banks. This is a sensitivity range, not a confidence interval (`docs/auditoria.md` §2g).
- **Implementable FIR filters** (`fir`, CLI `abf-fir`): one time-domain filter per driver, ready for an audio processor, by frequency sampling of the design on an FFT grid. The assumptions are explicit and configurable: 48 kHz, a 125 Hz – 4 kHz control band, 2048 taps (21.3 ms latency), a Tukey window, and a common equalization that flattens the bright-zone level from 200 Hz (`eq_low_hz`, `null` to turn it off). The equalization is the same gain for every driver, so it leaves contrast unchanged. The report compares the FIR with the ideal per-frequency design on held-out arrays, and gives out-of-band gain, cone excursion, the maximum input level that keeps the excursion within Xmax, and that level for other equalization start frequencies.

- **Planar array with variable beam direction** (`matrix`, public API since 0.2.0): `Matriz` holds everything fixed in a configuration such as `examples/matriz_8x8.json` (source bank, geometry, gain statistics and propagation matrices); `Matriz.design(u0)` gives the robust pressure-matching filters for a direction and `Matriz.evaluate` their contrast on held-out arrays and the beam maximum; `trayectoria` runs a whole steering trajectory with optional progress reporting; `medir` adds the −3 dB width and the peak cone excursion against Xmax. Simulation only: baffled pistons, far field of each piston, no mutual coupling. The scripts `experiments/matriz_direccion.py` and `experiments/matriz_capitulos.py` import it.

Real loudspeaker sources come from AcousticSourceModeling through the file contract in [`docs/integracion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/integracion.md).

From PyPI: `python -m pip install acoustic-beamforming` (add `[plot]` for figures). The package holds the library and the `abf-design` and `abf-fir` commands; the examples, experiments, results and documentation stay in this repository, so clone it to rerun them. Release steps: [`docs/publicacion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/publicacion.md).

Figures need the `[plot]` extra (matplotlib); without it, `abf-design` and `abf-fir` stop before computing and say
so, and `--no-plot` writes the filters and the report without the figure.

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python experiments/variabilidad_ts.py     # writes results/
python experiments/sigma_bl_desajuste.py  # cost of assuming the wrong Bl spread
python experiments/altavoces_v4.py        # same design with other drivers (PC83-4, PS95-8)
python experiments/figuras_b2_v4.py       # figures of the two studies above, drawn from their JSON
abf-design examples/diseno_pc68.json -o results/diseno_pc68   # array design example
abf-design examples/diseno_pc68_xmax.json -o results/diseno_pc68_xmax   # same, with Xmax enforced
abf-fir examples/fir_pc68.json -o results/fir_pc68   # FIR filters (CSV coefficients, report, figure)
python experiments/fir_convergencia.py   # FIR length and window study
python experiments/eq_rampa.py           # equalization ramp width study
```

## Results

**Animations.** The 2D and 3D animations of this design live in [ElectroacousticSimulator](https://github.com/SebastianCarvalhoSalazar/ElectroacousticSimulator), built on this library and on AcousticSourceModeling.

**Contrast and reproduction error versus driver spread.** Sixteen simulated Dayton PC68-4 drivers; solid line: median over 80 simulated arrays, band: 5th–95th percentiles, dashed: nominal sources. Written by `experiments/variabilidad_ts.py`.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/variabilidad_ts.png" width="100%" alt="Acoustic contrast and reproduction error for four design methods and four driver spreads">

**Cost of assuming the wrong Bl spread.** Robust design computed with one assumed σ_Bl and evaluated on arrays with another; worst case over the true spreads of the sweep (2, 5, 10 and 30.6 %). The thesis spreads are not verified (AcousticSourceModeling, blocker B2). Drawn by `experiments/figuras_b2_v4.py` from `results/sigma_bl_desajuste.json`.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/sigma_bl_desajuste.png" width="100%" alt="Worst-case increase of reproduction error and worst-case contrast change for four assumed Bl spreads">

**Same array with other drivers.** Robust design with the datasheet Xmax of each driver, 100 mm spacing; the dotted line is the PC68-4 at the project spacing of 89 mm. Same assumed spreads and seed for every bank. Drawn by `experiments/figuras_b2_v4.py` from `results/altavoces_v4.json`.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/altavoces_v4.png" width="100%" alt="Contrast, maximum level before Xmax and drive voltage for four driver banks">

**Array design example** (`abf-design examples/diseno_pc68.json`): contrast of three methods with real (simulated) sources, the drive voltage per driver and the cone excursion needed to reach 1 Pa in the bright zone. Grey: above c/(2d), where spatial aliasing is possible.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/diseno_pc68/diseno.png" width="100%" alt="Array design example: contrast, voltage and excursion">

**Xmax enforced in the design** (`abf-design examples/diseno_pc68_xmax.json`). Xmax = 2.0 mm, from the [PC68-4 manufacturer spec sheet](https://www.parts-express.com/pedocs/specs/295-150--dayton-audio-pc68-4-specifications.pdf) (not measured on the project's units). Only 125 Hz is limited: the unconstrained filter would reach 3.35 mm there. The constrained design delivers 1.7 times the level of that filter scaled down to fit (+4.8 dB), with lower reproduction error and 0.2 dB less contrast. The 95th-percentile excursion on held-out arrays stays at Xmax.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/diseno_pc68_xmax/diseno.png" width="100%" alt="Design with Xmax enforced: contrast, achieved level and excursion">

**FIR filters** (`abf-fir examples/fir_pc68.json`): 16 filters of 2048 taps at 48 kHz, latency 21.3 ms on top of the 8.7 ms acoustic travel time, with Xmax enforced. They include a common equalization from 200 Hz: the median bright-zone level is flat at 1 Pa per pascal of input (within ±0.25 dB from 211 Hz to 1928 Hz, the spatial aliasing limit), with up to 10.5 dB of boost. Without it, the level went from 0.22 Pa at 125 Hz to 0.85 Pa at 1.6 kHz. Below 200 Hz the gain ramps back to 0 dB over half an octave, because Xmax limits the low end. The boost has a cost: the excursion stays within Xmax only up to 0.61 Pa of input (89.7 dB SPL), against 1.0 Pa without equalization. On held-out arrays, at the 16 third-octave centres (which are off the FFT grid), the filters stay within 0.03 dB of contrast and 0.23 dB of level of the ideal per-frequency design with the same equalization. Out-of-band gain is −27.6 dB below 88 Hz and −86.5 dB above 5.7 kHz. Sampling rate, band, length, latency and equalization (start frequency, flat target, curve estimated from simulated arrays) are assumptions, not measured requirements. Without equalization, 1024 taps (10.7 ms) also meet the tolerance with less out-of-band rejection. See `docs/auditoria.md` §2d–2e.

<img src="https://raw.githubusercontent.com/SebastianCarvalhoSalazar/AcousticBeamforming/master/results/fir_pc68/fir.png" width="100%" alt="FIR filters: coefficients, contrast and level against the ideal design, and magnitude response">

Main results with 16 simulated Dayton PC68-4 drivers (details in [`docs/auditoria.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/auditoria.md), in Spanish):

- **Unregularized `pinv` (the original method)**: it loses all acoustic contrast below about 1.6 kHz, even with the smallest simulated driver spread (σ_Bl = 2 %, source-gain spread ≈ 6 %).
- **Robust pressure matching**: a regularization weighted by the variance of the source gains. It matches the best a-posteriori-tuned Tikhonov without tuning any parameter. At σ_Bl = 30.6 % and 1 kHz it keeps a median contrast of 15.5 dB, against 13.9 dB for Tikhonov with a fixed β.

- **Design tool finding**: regularized designs trade level for robustness. With σ_Bl = 30.6 % the robust design reaches a median of 0.75 Pa of the 1 Pa target at 1 kHz and 0.22 Pa at 125 Hz. Reaching 1 Pa at 125 Hz would need about 16 mm of peak excursion, 7.8 times the 2.0 mm Xmax of the manufacturer spec sheet, so at low frequency this array is limited by excursion, not by the algorithm.

All results are simulations under stated assumptions; there are no array measurements yet.

Documentation (in Spanish; index and traceability matrix in [`docs/README.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/README.md)): [`docs/fisica.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/fisica.md) (equations and derivation), [`docs/auditoria.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/auditoria.md), [`docs/arquitectura.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/arquitectura.md), [`docs/datos.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/datos.md), [`docs/integracion.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/integracion.md), [`docs/referencias.md`](https://github.com/SebastianCarvalhoSalazar/AcousticBeamforming/blob/master/docs/referencias.md).
