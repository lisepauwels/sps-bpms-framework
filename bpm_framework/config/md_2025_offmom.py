"""
2025 off-momentum (RF sweep) reference shots, SPS MD2: shared constants of md_20250905,
md_20250929, md_20251010 and md_20251017.

The shots and their grouping come from
sps-momentum-acceptance/studies/reference_orbits_intensity_scans/reference_shots.csv (built from
sps-offmom-scans/results). Tables and fetch: that study's orbit_retrieval/fetch_orbits.py, which
writes data/<md_date>/<group>/timestamp_table.csv with one case name per RF-sweep side:

    group   no_corr, zero_corr, micado_corr, svd_corr (2025-10-10 correction references),
            reference (references taken during the scans of that day)
    name    NEG / POS (radial steering 0 -> -32 mm / +32 mm, 1000 -> 2670 ms)

Each cycle: one injection, radial steering ramp, beam lost at the momentum limit, so the orbit is
the closed orbit only before the RF sweep starts.
"""
SELECTOR = "SPS.USER.MD2"
CYCLE_LENGTH_S = 7.2  # only sets the query window (BCT flat top at ~5.2 s in cycle time)
PARAMETERS = ["timestamp", "selector", "cycle_length_s", "correction", "rf_side", "source_file"]
