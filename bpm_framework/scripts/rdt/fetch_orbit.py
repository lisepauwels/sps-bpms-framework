"""
RDT analysis -- fetch the ALPS closed orbit (+ BCT) of the non-linear chromaticity dp/p scans,
one dp/p case at a time. Thin driver over scripts/fetch_data.py (same files, same resumability:
rows whose beam_present is already filled are skipped).

    20260526  Q_DPP_SCAN_CHROM_0.45_0.4_TUNE_20.13_20.21   data/20260526/timestamp_table.csv
    20260824  Q_DPP_SCAN_CHROM_0.55_0.6_TUNE_20.13_20.18   data/20260824/timestamp_table.csv

Saved per cycle: data/<md_date>/dpp_<off>/bct_<ts>.parquet, bpms_H_<ts>.parquet, bpms_V_<ts>.parquet
(<ts> local time; dpp_<off> = dp/p x 1e6, e.g. dpp_0, dpp_-500). Orbit is sampled every 1 ms on
this user (MD2), ~2504 samples per cycle.

Needs pysparkx/NXCALS credentials exported in your shell:
    export PYSPARKX_RBAC_USER=lpauwels
    export PYSPARKX_RBAC_PASSWORD='your-password'

Usage (from bpm_framework/):
    python scripts/rdt/fetch_orbit.py                          # dp/p = 0, both MDs
    python scripts/rdt/fetch_orbit.py --md-date 20260526       # dp/p = 0, one MD
    python scripts/rdt/fetch_orbit.py --dpp 0 -500 500         # several offsets (units of 1e-6)
    python scripts/rdt/fetch_orbit.py --all                    # every offset
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # bpm_framework/
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/

from bpm_core import io_data  # noqa: E402
from fetch_data import fetch_table  # noqa: E402

MD_DATES = ["20260526", "20260824"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--md-date", choices=MD_DATES, action="append",
                        help="MD(s) to fetch (repeatable); default both.")
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--dpp", type=int, nargs="+", default=[0],
                       help="dp/p offsets in units of 1e-6 (default: 0).")
    which.add_argument("--all", action="store_true", help="Every dp/p offset of the scan.")
    parser.add_argument("--force", action="store_true", help="Re-fetch and overwrite.")
    args = parser.parse_args()

    for md_date in args.md_date or MD_DATES:
        table = io_data.DATA_ROOT / md_date / "timestamp_table.csv"
        names = (pd.read_csv(table)["name"].unique() if args.all
                 else [f"dpp_{d}" for d in args.dpp])
        for name in names:
            print(f"=== {md_date} / {name}")
            fetch_table(table, name, force=args.force)


if __name__ == "__main__":
    main()
