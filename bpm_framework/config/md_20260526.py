"""
Ground-truth constants for the 2026-05-26 SPS non-linear chromaticity scan (local night
26-27 May, 21:29 -> 02:46 UTC): tunes measured (BBQ) at a series of dp/p offsets,
1 to 10 tries per offset. BPM side for the RDT analysis.

Every cycle's metadata comes from the scan's own BBQ files,
../../sps-measurements/nl_chroma_scan/Q_DPP_SCAN_CHROM_0.45_0.4_TUNE_20.13_20.21/DP<off>E-6/id<i>.json
(header.cycleStamp = UTC cycle stamp, offset_target = dp/p, repetition = i). One timestamp table,
no group: data/20260526/timestamp_table.csv (scripts/build_timestamp_table.py --md-date 20260526).

ALPS on this user: Orbit sampled every 1 ms (measStamp 1, 2, ... ms from first injection, ~2504
samples to the dump at ~2483 ms), injection ~1018 ms after the cycle stamp. CaptureAcquisition
(turn-by-turn) is also logged on these cycles -- not fetched here.
"""

from pathlib import Path

MD_DATE = "20260526"
SELECTOR = "SPS.USER.MD2"
CYCLE_NAME = "MD_26_L4800_Q20_North_Extraction_2026_V1"
CYCLE_LENGTH_S = 4.8

SCAN_DIR = (
    Path(__file__).resolve().parents[3]
    / "sps-measurements" / "nl_chroma_scan" / "Q_DPP_SCAN_CHROM_0.45_0.4_TUNE_20.13_20.21"
)
MD_START_UTC = "2026-05-26T00:00:00Z"

# Same shortname folder also holds 14 files from a 2026-04-29 test (2048 BBQ turns): id2-id5 at
# dp/p = 0, -250e-6, -500e-6 and id2-id3 at -750e-6, 17:26-17:39 UTC. Not this MD -> dropped by
# keeping only cycles at or after MD_START_UTC. DP4000E-6 has 9 tries on disk (one file missing).

# 6-minute window inside the scan for reading BPMALPS_N:Orbit:channelNames (build_bpm_map.py).
CHANNEL_MAP_WINDOW = ("2026-05-26T22:00:00Z", "2026-05-26T22:06:00Z")

PARAMETERS = [
    "timestamp", "selector", "cycle_length_s",
    "id", "dpp_offset", "chroma_x", "chroma_y", "qx_set", "qy_set",
]
# No GROUPS: one table per MD, data/<md_date>/timestamp_table.csv; case name = dpp_<dp/p x 1e6>.
