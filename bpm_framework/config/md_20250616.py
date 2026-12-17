"""2025-06-16 SPS MD2, chroma scan of the momentum acceptance (RF sweep, no bump, no tune shift).

Cycles: sps-momentum-acceptance/studies/20250616_orbit_scan/make_cycles.py writes
data/20250616/chroma_scan/timestamp_table.csv (names NEG / POS, xi in the table). Radial steering
0 -> +-32 mm from 1515 to 3999 ms in cycle time (~500 ms after injection), so the closed orbit is
only the first ~0.5 s after injection.
"""
from config.md_2025_offmom import CYCLE_LENGTH_S, SELECTOR  # noqa: F401

MD_DATE = "20250616"
PARAMETERS = ["timestamp", "selector", "cycle_length_s", "correction", "rf_side", "source_file", "xi"]
# 6-minute window around the first shot, for build_bpm_map.py (only if the 2025 channel map differs)
CHANNEL_MAP_WINDOW = ("2025-06-16T09:50:00Z", "2025-06-16T09:56:00Z")
RF_SWEEP_START_MS = 1500.0  # conservative sweep start (cycle time): 1515 in the note above and ~1515-1525 detected, not checked in LSA
ORBIT_WINDOW_START_MS = 300.0  # analyse_orbits.py: sweep ~500 ms after injection (1000 ms on the autumn MDs)
RF_SWEEP_END_MS = 3999.0    # radial steering end (cycle time), from the note above, not checked in LSA
RF_DR_END_MM = 32.0         # radial steering amplitude [mm]: +32 POS, -32 NEG; delta = dR / 1100 m * 17.95^2
