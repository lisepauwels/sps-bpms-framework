"""
2026-08-19 SPS MD2 cycles before the closest-tune-approach scan, with the instability at static
tunes (same list as scripts/rdt/fetch_tbt_cycles.py). Orbit: scripts/rdt/fetch_orbit_cycles.py.
"""
MD_DATE = "20260819"
SELECTOR = "SPS.USER.MD2"
CYCLE_LENGTH_S = 4.8  # taken from the other MD2 dates; only sets the query window

CASE_NAME = "static_instability"
CYCLES = [  # UTC cyclestamps
    "2026-08-19 18:21:14.535", "2026-08-19 18:21:44.535", "2026-08-19 18:23:14.535",
    "2026-08-19 18:24:14.535", "2026-08-19 18:24:44.535", "2026-08-19 18:25:14.535",
    "2026-08-19 18:25:44.535", "2026-08-19 18:27:14.535",
]
PARAMETERS = ["timestamp", "selector", "cycle_length_s", "note"]
NOTE = "instability, static tunes, before CTA scan"
# No GROUPS: one table, data/20260819/timestamp_table.csv
