"""
RDT analysis -- fetch the ALPS turn-by-turn captures (BPMALPS_1..6 / CaptureAcquisition) of the
non-linear chromaticity dp/p scans, one dp/p case at a time. Same tables as fetch_orbit.py:

    20260526  Q_DPP_SCAN_CHROM_0.45_0.4_TUNE_20.13_20.21   64000 turns, turn 0 at ~1560 ms in-cycle
    20260824  Q_DPP_SCAN_CHROM_0.55_0.6_TUNE_20.13_20.18   50000 turns, turn 0 at ~2060 ms in-cycle

Saved per cycle: data/<md_date>/dpp_<off>/tbt_<ts>.npz (<ts> local time), full capture, all
crates, uncompressed float32 (~60 MB at 64000 turns):
    channels_H/V, crate_H/V, s_H/V      per BPM
    positions_H/V                       (n_bpm, n_turns) [mm], NaN where a crate has fewer turns
    crates, acq_offset_ms, delay_ms     per crate; acq_offset_ms = acqStamp - cyclestamp, taken as
                                        the in-cycle time of turn 0
    meta_<key>                          the MD's case parameters (timestamp, id, dpp_offset, ...)
Load with bpm_core.io_data.load_tbt(md_date, "", name, local_ts).

Resumable: a cycle whose tbt_<ts>.npz exists is skipped (--force to redo). The timestamp table is
not modified. A crate whose channelNames differ from crate_bpm_map.json stops that cycle.

Needs pysparkx/NXCALS credentials exported in your shell:
    export PYSPARKX_RBAC_USER=lpauwels
    export PYSPARKX_RBAC_PASSWORD='your-password'

Usage (from bpm_framework/):
    python scripts/rdt/fetch_tbt.py                            # dp/p = 0, both MDs
    python scripts/rdt/fetch_tbt.py --md-date 20260526         # dp/p = 0, one MD
    python scripts/rdt/fetch_tbt.py --md-date 20260526 --id id1   # a single cycle, to test
    python scripts/rdt/fetch_tbt.py --dpp 0 -500 500           # several offsets (units of 1e-6)
"""

from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # bpm_framework/

from bpm_core import io_data  # noqa: E402

MD_DATES = ["20260526", "20260824"]
NOT_METADATA = {"selector", "cycle_length_s"}

BPM_POSITIONS_JSON = io_data.ROOT / "bpm_positions.json"
CRATE_BPM_MAP_JSON = io_data.ROOT / "crate_bpm_map.json"


def fetch_one(md_date: str, row: pd.Series, bpm_positions: dict, crate_bpm_map: dict,
              force: bool = False) -> None:
    name, timestamp = row["name"], row["timestamp"]
    local_ts = io_data.local_timestamp_from_utc(timestamp)
    path = io_data.tbt_path(md_date, "", name, local_ts)
    tag = f"[{md_date} / {name} / {row['id']} / {timestamp}]"
    if path.exists() and not force:
        print(f"{tag} already saved, skipping (use --force to redo).")
        return

    print(f"{tag} fetching...")
    md_config = importlib.import_module(f"config.md_{md_date}")
    meta = {k: row[k] for k in md_config.PARAMETERS if k not in NOT_METADATA}
    captures = io_data.query_tbt(timestamp, row["selector"], crate_bpm_map)
    arrays = io_data.format_tbt(captures, bpm_positions)
    io_data.save_tbt(arrays, meta, path)

    missing = sorted(set(io_data.BPM_CRATES) - set(captures))
    finite = {p: float(np.isfinite(arrays[f"positions_{p}"]).mean()) for p in io_data.PLANES}
    print(f"{tag} saved {path.name}: {arrays['positions_H'].shape[0]} H / "
          f"{arrays['positions_V'].shape[0]} V BPMs x {arrays['positions_H'].shape[1]} turns, "
          f"finite H {finite['H']:.0%} V {finite['V']:.0%}, "
          f"turn 0 at {np.median(arrays['acq_offset_ms']):.1f} ms in-cycle, "
          f"{path.stat().st_size / 1e6:.0f} MB"
          + (f", crates missing: {missing}" if missing else ""))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--md-date", choices=MD_DATES, action="append",
                        help="MD(s) to fetch (repeatable); default both.")
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--dpp", type=int, nargs="+", default=[0],
                       help="dp/p offsets in units of 1e-6 (default: 0).")
    which.add_argument("--all", action="store_true", help="Every dp/p offset of the scan.")
    parser.add_argument("--id", nargs="+", help="Only these tries, e.g. --id id1 id6.")
    parser.add_argument("--force", action="store_true", help="Re-fetch and overwrite.")
    args = parser.parse_args()

    with open(BPM_POSITIONS_JSON) as f:
        bpm_positions = json.load(f)
    with open(CRATE_BPM_MAP_JSON) as f:
        crate_bpm_map = json.load(f)

    for md_date in args.md_date or MD_DATES:
        df = pd.read_csv(io_data.DATA_ROOT / md_date / "timestamp_table.csv")
        if not args.all:
            df = df[df["name"].isin([f"dpp_{d}" for d in args.dpp])]
        if args.id:
            df = df[df["id"].isin(args.id)]
        if df.empty:
            print(f"[{md_date}] no matching cycles.")
            continue
        for _, row in df.iterrows():
            try:
                fetch_one(md_date, row, bpm_positions, crate_bpm_map, force=args.force)
            except Exception as exc:
                print(f"[{md_date} / {row['name']} / {row['id']} / {row['timestamp']}] ERROR: {exc}")


if __name__ == "__main__":
    main()
