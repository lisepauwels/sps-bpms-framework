# SPS BPM orbit framework

Retrieve, store and plot the SPS closed orbit from the ALPS BPMs (NXCALS), cycle by cycle, for
any MD — the BPM counterpart of the loss-map framework (`sps-measurements/lossmap_framework`):
same timestamp-table format, same case names, same time axis and s convention as the BLM data.

- **`bpm_framework/`** — the code. How it works: [`bpm_framework/README.md`](bpm_framework/README.md).
- **`lsa_framework/`** — LSA settings (default: orbit correctors RDH/RDV) at the time of the shots of a
  timestamp table, with pjlsa (needs the technical network): [`lsa_framework/README.md`](lsa_framework/README.md).
  Output, tracked, next to each table: `data/<date>[/<case>]/lsa/` (all 14 tables fetched on 15 Dec 2026).
- **Mean orbits** used by `sps-xsuite-model/orbit-model2` (`cases.json`): `data/<date>/<case>/mean_orbit.csv` +
  `mean_orbit.json` (source, window, cycles), copied from the scripts that average them
  (`sps-momentum-acceptance/.../orbit_retrieval/analyse_orbits.py` for the 2025 references,
  `sps-xsuite-model/orbit-model/measured_orbits/average_orbits.py` for 2026) by
  `bpm_framework/scripts/import_mean_orbits.py`; rerun it after recomputing a source.
- **`data/<md_date>/`** — per-MD timestamp tables, bad / excluded BPM lists. The orbit and BCT
  parquet files are not tracked; regenerate them with `scripts/fetch_data.py` (needs NXCALS access).
- **`md_20260401_crab_cavities.md`** — the 2026-04-01 crab-cavity phase scan: what was retrieved,
  the reference / chirp tables, exclusions, overview results.
- **2026 MD2 orbits used by the SPS orbit model** (`sps-xsuite-model/orbit-model/measured_orbits`):
  `data/20260526/`, `data/20260824/` (nl-chroma scans, dp/p = 0 cycles) and `data/20260819/`
  (8 cycles at static tunes with the instability, just before the closest-tune-approach scan;
  `config/md_20260819.py`, fetched with `scripts/rdt/fetch_orbit_cycles.py`; `bad_bpms.json` is a copy
  of the 2026-08-24 one).
- **2025 MD2 off-momentum (RF sweep) cycles**, used by `sps-momentum-acceptance/studies/`:
  `data/20250905/`, `20250929/`, `20251010/`, `20251017/` (reference shots of the 2025 scans,
  `config/md_2025_offmom.py`, tables from `reference_orbits_intensity_scans/orbit_retrieval/fetch_orbits.py`)
  and `data/20250616/chroma_scan/` (the 16 June 2025 chroma scan, `config/md_20250616.py`, table from
  `20250616_orbit_scan/make_cycles.py`; not fetched yet). All fetched on SWAN and copied here with
  `import_swan.py`; `bad_bpms.json` is the same 2025 list for all of them.
- `figures/` — plot output (not tracked).

Quick start (from `bpm_framework/`):

```
python scripts/fetch_data.py --table ../data/20260401/references/timestamp_table.csv
python scripts/plot_data.py --table ../data/20260401/references/timestamp_table.csv --sigma-clip 3
python scripts/plot_overview.py --table ../data/20260401/references/timestamp_table.csv --sigma-clip 3
```

Dependencies: numpy, pandas, pyarrow, matplotlib; `pysparkx` (NXCALS) for fetching;
`xtrack` + `apertls` for the aperture overlay. The aperture and lattice paths
(`bpm_framework/bpm_core/lattice.py`) point to `sps-xsuite-model` and `sps-crab-cavities`
checked out next to this repository's parent directories.
