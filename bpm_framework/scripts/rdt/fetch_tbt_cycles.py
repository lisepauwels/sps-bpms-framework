"""
Fetch ALPS turn-by-turn captures for an explicit list of cycles (no timestamp table needed).
Default: the 2026-08-19 MD2 cycles before the closest-tune-approach scan where BBQ shows the
instability with static tunes (picked from coupling_analysis/BBQ_waterfall/before_scan/).

    export PYSPARKX_RBAC_USER=lpauwels
    read -s -p "RBAC password: " PYSPARKX_RBAC_PASSWORD; echo; export PYSPARKX_RBAC_PASSWORD
    python scripts/rdt/fetch_tbt_cycles.py                      # default list below
    python scripts/rdt/fetch_tbt_cycles.py --force              # re-fetch existing files
    python scripts/rdt/fetch_tbt_cycles.py --cycles "2026-08-19 18:21:14.535" "2026-08-19 18:21:44.535"

Saved to data/<md_date>/<name>/tbt_<local ts>.npz in the fetch_tbt.py format; existing files are
skipped unless --force. A crate whose query fails is skipped with a warning and listed at the end.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # bpm_framework/
from bpm_core import io_data  # noqa: E402

CYCLES_20260819 = [  # UTC cyclestamps, SPS.USER.MD2 (waterfall_20260819_HHMMSS.png names)
    "2026-08-19 18:21:14.535", "2026-08-19 18:21:44.535", "2026-08-19 18:23:14.535",
    "2026-08-19 18:24:14.535", "2026-08-19 18:24:44.535", "2026-08-19 18:25:14.535",
    "2026-08-19 18:25:44.535", "2026-08-19 18:27:14.535",
]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cycles", nargs="+", default=CYCLES_20260819, help="UTC cyclestamps")
    ap.add_argument("--md-date", default="20260819")
    ap.add_argument("--name", default="static_instability")
    ap.add_argument("--selector", default="SPS.USER.MD2")
    ap.add_argument("--note", default="instability, static tunes, before CTA scan")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    crate_map = json.loads((io_data.ROOT / "crate_bpm_map.json").read_text())
    bpm_positions = json.loads((io_data.ROOT / "bpm_positions.json").read_text())

    for c in a.cycles:
        cs = str(pd.Timestamp(c, tz="UTC") if pd.Timestamp(c).tzinfo is None else pd.Timestamp(c))
        local_ts = io_data.local_timestamp_from_utc(cs)
        path = io_data.tbt_path(a.md_date, "", a.name, local_ts)
        if path.exists() and not a.force:
            print(f"[{cs}] {path.name} exists, skipping (--force to redo)")
            continue
        print(f"[{cs}] fetching...")
        try:
            captures = io_data.query_tbt(cs, a.selector, crate_map)
        except Exception as exc:
            print(f"[{cs}] ERROR: {str(exc).splitlines()[0][:200]}")
            continue
        arrays = io_data.format_tbt(captures, bpm_positions)
        io_data.save_tbt(arrays, {"timestamp": cs, "selector": a.selector, "note": a.note}, path)
        missing = sorted(set(io_data.BPM_CRATES) - set(captures))
        print(f"[{cs}] saved {path.name}: {arrays['positions_H'].shape[1]} turns, "
              f"turn 0 at {np.median(arrays['acq_offset_ms']):.1f} ms"
              + (f", crates MISSING: {missing}" if missing else ""))


if __name__ == "__main__":
    main()
