"""
Fetch the ALPS closed orbit (+ BCT) of the 2026-08-19 cycles (config/md_20260819.py).
Builds data/20260819/timestamp_table.csv if missing, then runs fetch_data.fetch_table on it
(resumable: rows already processed are skipped).

    cd /Users/lisepauwels/phd/data/bpms/bpm_framework
    export PYSPARKX_RBAC_USER=lpauwels
    read -s "PYSPARKX_RBAC_PASSWORD?RBAC password: "; echo; export PYSPARKX_RBAC_PASSWORD     # zsh
    python scripts/rdt/fetch_orbit_cycles.py            # --force to redo

Saved: data/20260819/static_instability/{bct,bpms_H,bpms_V}_<local ts>.parquet
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # bpm_framework/
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/

from bpm_core import io_data  # noqa: E402
from config import md_20260819 as md  # noqa: E402
from fetch_data import fetch_table  # noqa: E402


def build_table(path: Path) -> None:
    rows = []
    for c in md.CYCLES:
        ts = pd.Timestamp(c, tz="UTC")
        rows.append({"name": md.CASE_NAME, "timestamp": str(ts), "local_time": io_data.local_timestamp_from_utc(ts),
                     "selector": md.SELECTOR, "cycle_length_s": md.CYCLE_LENGTH_S, "note": md.NOTE,
                     "beam_present": None, "crates_saved": None})
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"wrote {path}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="re-fetch and overwrite")
    ap.add_argument("--table-only", action="store_true", help="only write the timestamp table, no NXCALS")
    a = ap.parse_args()
    table = io_data.DATA_ROOT / md.MD_DATE / "timestamp_table.csv"
    if not table.exists():
        build_table(table)
    if not a.table_only:
        fetch_table(table, md.CASE_NAME, force=a.force)


if __name__ == "__main__":
    main()
