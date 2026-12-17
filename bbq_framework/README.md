# BBQ framework

Tunes from the SPS BBQ (base-band tune pickup), shot by shot, for the cycles of a timestamp table: fetching the raw
turn-by-turn data, FFT waterfalls as in the CCC application, and an analysis of the tunes during an RF sweep
(momentum-acceptance cycles). Same timestamp tables, same data and figure folders as the BPM framework
(`../bpm_framework`), whose `bpm_core.io_data` provides the paths.

## Layout

```
bbq_framework/
  bbq_core.py            shared helpers: paths, Acquisition (one shot: raw H/V, turn <-> cycle time, FFT windows),
                         fft_waterfall, closest_cluster_dbscan_1d (1D gap clustering, Frederik's, copied verbatim)
  fetch_bbq.py           NXCALS -> data/<date>/<group>/<name>/bbq_<local ts>.parquet
  bbq_waterfall.py       FFT waterfall per shot -> figures/<date>/<group>/bbq/waterfall/
  rf_sweep/
    rf_sweep_tunes.py    tunes vs delta during an RF sweep -> figures/<date>/<group>/bbq/rf_sweep/
```

Run everything from `bbq_framework/`. Environment: numpy, pandas, pyarrow, matplotlib, `nafflib`; `xtrack` for the
model (`rf_sweep_tunes.py`); `pysparkx` for fetching. The model and the tune diagram use the repositories checked out
next to this one: `~/phd/code/sps-xsuite-model` (line + `fit_errors/nonlinear_error_models.json`) and
`~/phd/code/sps-momentum-acceptance/helper_functions/tune_diagram_helpers` (`TuneDiagram`).

## Data

`SPS.BQ.CONT / ContinuousAcquisition`: the raw turn-by-turn position of the BBQ pickup in H and V for the whole cycle
(`rawDataH`, `rawDataV`), with `firstMS` (cycle time of the first sample) and `msTags` (turn index of each
millisecond). One parquet per shot, next to the BPM and BCT parquets of the same shot:

```
data/<md_date>/<group>/<name>/bbq_<YYYYMMDD_HHMMSS>.parquet    ~1.7 MB per shot, not tracked (data/**/*.parquet)
```

```bash
export PYSPARKX_RBAC_USER=lpauwels
read -s "PYSPARKX_RBAC_PASSWORD?RBAC password: "; echo; export PYSPARKX_RBAC_PASSWORD     # zsh
python fetch_bbq.py --table ../data/20250616/chroma_scan/timestamp_table.csv [--name POS] [--force]
```

Shots already saved are skipped. The 16 June 2025 files were fetched through the pysparkx connector of Claude Code
(same query and columns), shot by shot.

## Waterfalls

```bash
python bbq_waterfall.py --table ../data/20250616/chroma_scan/timestamp_table.csv --label xi --q-expected 0.13 0.18
```

Layout of the CCC BBQ application (`plot_fft_waterfall` of `sps-measurements/coupling_analysis/BBQ_cont.ipynb`):
fractional tune on x, cycle time on y, log10 FFT amplitude in colour, H on top, V below; windows of `--window-turns`
(2048) turns every `--interval-ms` (25 ms), Hann window, DC removed; dashed lines at `--q-expected`.

## Tunes during an RF sweep: `rf_sweep/rf_sweep_tunes.py`

```bash
python rf_sweep/rf_sweep_tunes.py --table ../data/20250616/chroma_scan/timestamp_table.csv \
    --q0 0.13 0.18 --xi-y 0.355
```

`--q0`: target fractional tunes in LSA; `--xi-y`: vertical chromaticity in LSA (QPV; the scan only changes QPH,
`--group-by xi` is the table column with it). The LSA values of 16 June 2025 are in
`data/20250616/chroma_scan/lsa_tunes/{target,value,correction}/` (`lsa_framework/fetch_lsa_settings.py --part`).
Shots with the same side (NEG / POS) and xi are repetitions; a time window plays the role of a delta step.

What it does:

1. **Harmonics.** Per shot, NAFF (`nafflib.harmonics`, 50 harmonics, Hann order 2) on windows of 2048 turns every
   25 ms, from `--t-start-ms` (after injection) until the beam is lost (BCT below 20 % of its value before the sweep).
   Cached in `tables/harmonics.parquet` and reused as long as the settings are the same.
2. **Fixed lines.** Lines at the same frequency in many windows on both sides, below 0.15 (instrumental, not tunes), are
   removed from everything (`tables/fixed_lines.csv`).
3. **Tunes before the sweep.** Signal band-passed around `--q0`, strongest line, clustered over all shots.
4. **Model.** The SPS line with the non-linear error model `--error-model md_20260526` (SFTPRO, as in 2025), tunes
   and linear chromaticity matched, Q(delta) from 4D twiss. Q0 and Q' are then adapted to the measurement twice
   (fit of measured − model with a + b·delta); the non-linear part stays that of the error model.
5. **Normal tunes.** Per window, the harmonics within 0.005 of the expected tune (model + the offset of the last
   windows), clustered over the shots. Qx is tracked backwards from the end of the beam (where its line is clearest),
   Qy forwards from the start. No line found: no point.
6. **Qx bands.** Per window, the 6 strongest harmonics of each shot within 0.03 of Qx, clustered; kept if seen in at
   least 75 % of the shots. In H these are the Qx bands (the non-linear chromaticity spreading Qx); in V, the ones that
   are not Qy are the Qx bands seen in V (coupling). Grouped into lowest / central / highest branch
   (`tables/qx_branches.csv`).
7. **Resonances, from the measured tunes.** NEG: 2Qx − Qy per Qx branch with the normal Qy; green band from the first to
   the last branch crossing 0 (lowest / highest branch: below `--cross-tol` 0.002), dashed line for the central
   branch. For |delta| < 2e-3 there is no reliable Qx: the branches are continued with the model Qx plus their measured
   offset. POS: Qx = 1/4 (orange) and Qy = 1/3 (green).
8. **Coupling.** Amplitude of the Qx line in the V spectrum / amplitude of the Qy line in V, median over the shots.

delta(t) comes from the radial steering in `bpm_framework/config/md_<date>.py` (`RF_SWEEP_START_MS`,
`RF_SWEEP_END_MS`, `RF_DR_END_MM`; linear ramp, delta = dR / 1100 m × γ_tr², γ_tr = 17.95). This is provisional, to be
replaced by delta from the BPMs.

Output, `figures/<date>/<group>/bbq/rf_sweep/`:

| file | content |
|---|---|
| `tunes_xi<g>_main.png` | per xi, vs delta: Qx and Qy (normal tune large with black edge, bands small dots, colour = NAFF amplitude), adapted model, 2Qx − Qy (NEG), coupling ratio, BCT |
| `tunes_xi<g>.png` | the same with every identified line at the same size, plus the per-shot harmonics near the lines (faint) |
| `tune_diagram_xi<g>_main.png` | both sweeps in the tune diagram (NEG circles, POS triangles): every identified Qx line with every identified V line of the same window, colour = the weaker amplitude; model over the measured delta range coloured by the beam left; resonances to 4th order |
| `tune_diagram_xi<g>.png` | the same plus a faint map of the per-shot harmonic pairs near the lines |
| `tables/` | `normal_tunes.csv`, `qx_bands.csv`, `qx_branches.csv`, `fixed_lines.csv`, `model_adapted.csv` (Q0, xi of the adapted model), `model_tunes_*.csv` (cache), `resonance_crossings.csv`, `tune_diagram_xi<g>.csv`; `harmonics.parquet` (cache, not tracked) |

A run takes ~5 s with the caches, ~1 min per model scan that has to be recomputed.

### 16 June 2025, results (adapted model)

| xi_x (LSA) | Q0 x / y | xi x / y (adapted) | 2Qx − Qy = 0 (NEG), Qx branches | central branch |
|---|---|---|---|---|
| 0.5 | 0.139 / 0.204 | 0.40 / 0.23 | not reached | – |
| 0.7 | 0.138 / 0.204 | 0.60 / 0.24 | delta −5.25e-3 … −3.75e-3 | −5.25e-3 |
| 1.0 | 0.133 / 0.204 | 0.93 / 0.23 | delta −2.60e-3 … −0.62e-3 | −1.69e-3 |

## Not done yet

- delta from the BPMs instead of the radial steering.
- The H line at 0.100 (constant frequency over the NEG sweep, in single shots): instrumental or not — to check on the
  waterfalls before removing it.
- At xi = 0.5 a weak Qx band at 0.086–0.091 (delta −4.4 … −5.25e-3, in most shots) goes past 2Qx − Qy = 0 but is not
  an identified band (edge of `--band-halfwidth`, top-6 limit, 75 % of the shots).
