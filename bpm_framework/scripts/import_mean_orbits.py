"""
Copy the mean closed orbits made in other repositories into data/<date>/<case>/mean_orbit.csv (+ mean_orbit.json:
where it comes from, how it was averaged), so that the model reads all orbits from here.

Sources (both computed from the parquets of this repository):
  2025 RF-sweep references  sps-momentum-acceptance/studies/reference_orbits_intensity_scans/orbit_retrieval/
                            analyse_orbits.py -> output/group_mean_orbits.csv (group = <date>_<case>)
                            window per cycle: first sample + WINDOW_START_MS .. RF-sweep start - MARGIN_MS
                            (rf_sweep_start.csv); NEG and POS together
  16 Jun 2025 chroma scan   sps-momentum-acceptance/studies/20250616_orbit_scan/analyse_orbit.py (same method)
                            -> output/retrieval/group_mean_orbits.csv; skipped while it does not exist
  2026 MD2                  sps-xsuite-model/orbit-model/measured_orbits/average_orbits.py
                            -> date_mean_orbits.csv (date; case from orbit-model/dates.py)
                            window: first sample + 100 ms .. last sample
Each source has its own common BPM set (bad_bpms + sigma-clipped union over its dates).

    python scripts/import_mean_orbits.py          # rerun after recomputing a source
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
CODE = Path.home() / "phd" / "code"
SRC_2025 = CODE / "sps-momentum-acceptance/studies/reference_orbits_intensity_scans/orbit_retrieval"
SRC_20250616 = CODE / "sps-momentum-acceptance/studies/20250616_orbit_scan/output/retrieval"
SRC_2026 = CODE / "sps-xsuite-model/orbit-model"
COLS = ["plane", "channel_name", "s_m", "mean_mm", "std_cycles_mm", "n_cycles"]


def write(date, case, df, info):
    out = DATA / date / case
    out.mkdir(parents=True, exist_ok=True)
    df.sort_values(["plane", "s_m"]).to_csv(out / "mean_orbit.csv", index=False)
    (out / "mean_orbit.json").write_text(json.dumps(info, indent=1))
    print(f"{date}/{case}: {len(df[df.plane == 'H'])} H + {len(df[df.plane == 'V'])} V BPMs, "
          f"{int(df.n_cycles.max())} cycles")


def main():
    for out_dir in (SRC_2025 / "output", SRC_20250616):
        if (out_dir / "group_mean_orbits.csv").exists():
            import_rf_sweep(out_dir)
        else:
            print(f"(no {out_dir.relative_to(CODE)}/group_mean_orbits.csv yet)")
    import_2026()


def import_rf_sweep(out_dir):
    src = out_dir / "group_mean_orbits.csv"
    g = pd.read_csv(src)
    win = pd.read_csv(out_dir / "rf_sweep_start.csv")
    for group, df in g.groupby("group"):
        date, case = group.split("_", 1)
        w = win[win.group == group]
        extra = [c for c in df.columns if c not in COLS + ["group"]]
        write(date, case, df[COLS + extra], dict(
            source=str(src.relative_to(CODE)), script="analyse_orbits.py (sps-momentum-acceptance)",
            method="per cycle: mean over [window_start_ms, window_end_ms] (before the RF sweep); "
                   "case: equal-weight mean of the cycles, NEG and POS together",
            cycles=sorted(w.cycle.astype(str)), sides=sorted(w.side.unique()),
            window_ms_median=[float(w.window_start_ms.median()), float(w.window_end_ms.median())]))


def import_2026():
    src = SRC_2026 / "measured_orbits" / "date_mean_orbits.csv"
    d = pd.read_csv(src, dtype={"date": str})
    sys.path.insert(0, str(SRC_2026))
    from dates import DATES  # noqa: E402
    for date, df in d.groupby("date"):
        case = DATES[date]["case"]
        write(date, case, df[COLS], dict(
            source=str(src.relative_to(CODE)), script="average_orbits.py (sps-xsuite-model/orbit-model)",
            method="per cycle: mean from first sample + 100 ms to the last sample; "
                   "case: equal-weight mean of the cycles",
            case_name_in_table=case))


if __name__ == "__main__":
    main()
