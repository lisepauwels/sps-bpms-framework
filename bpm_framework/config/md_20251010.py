"""2025-10-10 SPS MD2, off-momentum (RF sweep) reference shots. See md_2025_offmom.py."""
from config.md_2025_offmom import CYCLE_LENGTH_S, PARAMETERS, SELECTOR  # noqa: F401

MD_DATE = "20251010"
# 6-minute window around the first shot, for build_bpm_map.py (only if the 2025 channel map differs)
CHANNEL_MAP_WINDOW = ("2025-10-10T09:24:00Z", "2025-10-10T09:30:00Z")
