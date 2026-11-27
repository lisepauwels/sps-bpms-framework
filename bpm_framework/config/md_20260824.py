"""
Ground-truth constants for the 2026-08-24 SPS non-linear chromaticity scan
(17:09 -> 19:25 UTC): tunes measured (BBQ) at a series of dp/p offsets,
1 to 10 tries per offset. BPM side for the RDT analysis.

Every cycle's metadata comes from the scan's own BBQ files,
../../sps-measurements/nl_chroma_scan/Q_DPP_SCAN_CHROM_0.55_0.6_TUNE_20.13_20.18/DP<off>E-6/id<i>.json
(header.cycleStamp = UTC cycle stamp, offset_target = dp/p, repetition = i). One timestamp table,
no group: data/20260824/timestamp_table.csv (scripts/build_timestamp_table.py --md-date 20260824).

ALPS on this user: Orbit sampled every 1 ms (measStamp 1, 2, ... ms from first injection, ~2504
samples to the dump at ~2483 ms), injection ~1018 ms after the cycle stamp. CaptureAcquisition
(turn-by-turn) is also logged on these cycles -- not fetched here.
"""

from pathlib import Path

MD_DATE = "20260824"
SELECTOR = "SPS.USER.MD2"
CYCLE_NAME = "MD_26_L4800_Q20_North_Extraction_2026_V1"
CYCLE_LENGTH_S = 4.8

SCAN_DIR = (
    Path(__file__).resolve().parents[3]
    / "sps-measurements" / "nl_chroma_scan" / "Q_DPP_SCAN_CHROM_0.55_0.6_TUNE_20.13_20.18"
)
MD_START_UTC = "2026-08-24T00:00:00Z"

# 6-minute window inside the scan for reading BPMALPS_N:Orbit:channelNames (build_bpm_map.py).
CHANNEL_MAP_WINDOW = ("2026-08-24T17:10:00Z", "2026-08-24T17:16:00Z")

PARAMETERS = [
    "timestamp", "selector", "cycle_length_s",
    "id", "dpp_offset", "chroma_x", "chroma_y", "qx_set", "qy_set",
]
# No GROUPS: one table per MD, data/<md_date>/timestamp_table.csv; case name = dpp_<dp/p x 1e6>.
