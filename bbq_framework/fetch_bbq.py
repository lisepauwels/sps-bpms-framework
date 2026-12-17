"""
Fetch the BBQ continuous acquisition (SPS.BQ.CONT / ContinuousAcquisition, raw turn-by-turn H and V) of the shots of a
timestamp table from NXCALS, one parquet per shot: data/<md_date>/<group>/<name>/bbq_<local ts>.parquet.

Needs pysparkx with your NXCALS credentials exported (as bpm_framework/scripts/fetch_data.py):
    export PYSPARKX_RBAC_USER=lpauwels
    read -s "PYSPARKX_RBAC_PASSWORD?RBAC password: "; echo; export PYSPARKX_RBAC_PASSWORD     # zsh

    python fetch_bbq.py --table ../data/20250616/chroma_scan/timestamp_table.csv [--force] [--name POS]

Shots already saved are skipped (--force to fetch again). One acquisition is ~1.7 MB (5.3 s of turns).
(The 16 Jun 2025 files were fetched with the pysparkx connector of Claude Code: same query, same columns.)
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

import bbq_core as B


def query(cyclestamp_utc: str, selector: str, window_s: float = 5.0) -> pd.DataFrame:
    import pysparkx
    from pysparkx.nxcals import DataQuery
    pysparkx.login()
    ts = pd.Timestamp(cyclestamp_utc)
    df = (DataQuery(device=B.DEVICE, property=B.PROPERTY,
                    start_time=(ts - pd.Timedelta(seconds=window_s)).isoformat(),
                    end_time=(ts + pd.Timedelta(seconds=window_s + 10)).isoformat())
          .build()
          .where(f"selector = '{selector}' AND cyclestamp = {ts.value}")
          .selectExpr(*B.COLUMNS)
          .toPandas())
    return df


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--table", required=True, type=Path)
    a.add_argument("--name", help="only the shots with this name")
    a.add_argument("--force", action="store_true")
    args = a.parse_args()

    md_date, group, t = B.shots(args.table)
    if args.name:
        t = t[t["name"] == args.name]
    for _, r in t.iterrows():
        out = B.bbq_path(md_date, group, str(r["name"]), r.local_ts)
        if out.exists() and not args.force:
            print(f"[{r['name']} {r.local_ts}] already saved")
            continue
        df = query(r.timestamp, r.selector)
        if df.empty:
            print(f"[{r['name']} {r.local_ts}] no BBQ acquisition found")
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        df.iloc[:1].to_parquet(out)
        print(f"[{r['name']} {r.local_ts}] saved {out.relative_to(B.DATA_ROOT)}")


if __name__ == "__main__":
    main()
