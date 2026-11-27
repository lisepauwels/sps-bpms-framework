"""
SWAN: fetch the ALPS turn-by-turn captures (BPMALPS_1..6 / CaptureAcquisition) of the
2026-08-24 dp/p = 0 cycles with the NXCALS PySpark client, where YOU set the Spark memory.
Writes the same tbt_<local_ts>.npz files as bpm_framework/scripts/rdt/fetch_tbt.py, so
io_data.load_tbt and rdt_framework read them unchanged.

Setup on SWAN (swan.cern.ch)
---------------------------
1. Start a session with a recent LCG release and the NXCALS software stack ticked.
2. Put this file plus crate_bpm_map.json and bpm_positions.json (from
   data/bpms/bpm_framework/) in the same CERNBox folder.
3. In a notebook in that folder, open the Spark connector (star icon), choose the NXCALS
   cluster, and add these options before connecting:
       spark.executor.memory          8g
       spark.executor.memoryOverhead  4g
       spark.driver.memory            8g
       spark.driver.maxResultSize     4g
   (Raise memoryOverhead first if executors are still killed with exit code 143.)
   After connecting, a `spark` object exists in the notebook.
4. In a cell:
       exec(open("swan_fetch_tbt_20260824.py").read())
       run(spark)                       # all 5 cycles
       run(spark, ids=["id2"])          # or a subset
   Files go to ./tbt_out/ ; copy them to data/bpms/data/20260824/dpp_0/ on your Mac
   (CERNBox sync).

Each crate is queried separately (one record of 40 x 50000 doubles, ~16 MB); a crate that
fails is reported and left out, like fetch_tbt.py. Rerunning skips files that already exist
unless force=True.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path.cwd()
OUT = HERE / "tbt_out"
CRATES = [f"BPMALPS_{i}" for i in range(1, 7)]
SELECTOR = "SPS.USER.MD2"
SPARE = "SPARE"

# dp/p = 0 cycles of 2026-08-24 (data/20260824/timestamp_table.csv)
CYCLES = pd.DataFrame({
    "id": ["id1", "id2", "id3", "id4", "id5"],
    "timestamp": ["2026-08-24 17:09:58.935000+00:00", "2026-08-24 17:10:28.935000+00:00",
                  "2026-08-24 17:10:58.935000+00:00", "2026-08-24 17:11:28.935000+00:00",
                  "2026-08-24 17:11:58.935000+00:00"],
    "local_time": ["20260824_190958", "20260824_191028", "20260824_191058",
                   "20260824_191128", "20260824_191158"],
})
META = {"dpp_offset": 0.0, "chroma_x": 0.55, "chroma_y": 0.6, "qx_set": 20.13, "qy_set": 20.18}


def _vec(cell):
    if cell is None:
        return np.array([])
    if hasattr(cell, "asDict"):
        cell = cell.asDict()
    if isinstance(cell, dict):
        return np.array(cell.get("elements") or [])
    return np.array(list(cell))


def _mat(cell, n_rows):
    if hasattr(cell, "asDict"):
        cell = cell.asDict()
    dims = list(cell.get("dimensions") or [])
    flat = np.asarray(cell.get("elements") or [], dtype=float)
    if len(dims) == 2 and flat.size == dims[0] * dims[1]:
        return flat.reshape(dims)
    return flat.reshape(n_rows, -1)


def query_crate(spark, crate, ts, ch_names):
    """One crate's capture for the cycle stamp ts (pd.Timestamp, UTC) -> dict or None."""
    from nxcals.api.extraction.data.builders import DevicePropertyDataQuery
    df = (DevicePropertyDataQuery.builder(spark).system("CMW")
          .startTime((ts - pd.Timedelta(seconds=0.5)).strftime("%Y-%m-%d %H:%M:%S.%f"))
          .endTime((ts + pd.Timedelta(seconds=0.5)).strftime("%Y-%m-%d %H:%M:%S.%f"))
          .entity().device(crate).property("CaptureAcquisition")
          .build())
    rows = (df.where(f"selector = '{SELECTOR}' AND cyclestamp = {ts.value}")
              .select("cyclestamp", "acqStamp", "delayMs", "nbOfTurnsAcquired",
                      "channelNames", "positions")
              .limit(1).collect())
    if not rows:
        print(f"    {crate}: no capture in NXCALS for this cycle")
        return None
    r = rows[0]
    names = [str(n) for n in _vec(r["channelNames"])]
    if names != ch_names:
        raise RuntimeError(f"{crate}: channelNames differ from crate_bpm_map.json")
    raw = _mat(r["positions"], len(ch_names))
    keep = [i for i, n in enumerate(ch_names) if n != SPARE]
    return {"channels": [ch_names[i] for i in keep],
            "positions": raw[keep].astype(np.float32),
            "acq_offset_ms": (int(r["acqStamp"]) - ts.value) / 1e6,
            "delay_ms": int(r["delayMs"])}


def format_tbt(captures, bpm_positions):
    """Same layout as bpm_core.io_data.format_tbt."""
    n_turns = max(c["positions"].shape[1] for c in captures.values())
    out = {}
    for plane in ("H", "V"):
        names, crates, rows = [], [], []
        for crate, cap in captures.items():
            for name, pos in zip(cap["channels"], cap["positions"]):
                if name.rsplit(".", 1)[-1] != plane:
                    continue
                padded = np.full(n_turns, np.nan, dtype=np.float32)
                padded[:pos.size] = pos
                names.append(name); crates.append(crate); rows.append(padded)
        out[f"channels_{plane}"] = np.array(names)
        out[f"crate_{plane}"] = np.array(crates)
        out[f"s_{plane}"] = np.array([bpm_positions[n] for n in names], dtype=float)
        out[f"positions_{plane}"] = np.vstack(rows)
    out["crates"] = np.array(list(captures))
    out["acq_offset_ms"] = np.array([c["acq_offset_ms"] for c in captures.values()])
    out["delay_ms"] = np.array([c["delay_ms"] for c in captures.values()])
    return out


def run(spark, ids=None, force=False):
    crate_map = json.loads((HERE / "crate_bpm_map.json").read_text())
    bpm_positions = json.loads((HERE / "bpm_positions.json").read_text())
    OUT.mkdir(exist_ok=True)
    cycles = CYCLES if ids is None else CYCLES[CYCLES["id"].isin(ids)]
    for _, c in cycles.iterrows():
        path = OUT / f"tbt_{c['local_time']}.npz"
        if path.exists() and not force:
            print(f"[{c['id']}] {path.name} exists, skipping (force=True to redo)")
            continue
        ts = pd.Timestamp(c["timestamp"])
        print(f"[{c['id']}] {c['timestamp']}")
        captures = {}
        for crate in CRATES:
            try:
                cap = query_crate(spark, crate, ts, list(crate_map[crate]))
            except Exception as exc:
                print(f"    {crate}: FAILED -- {str(exc).splitlines()[0][:200]}")
                continue
            if cap is not None:
                captures[crate] = cap
                print(f"    {crate}: ok, {cap['positions'].shape[0]} BPMs x "
                      f"{cap['positions'].shape[1]} turns, turn 0 at {cap['acq_offset_ms']:.1f} ms")
        if not captures:
            print(f"[{c['id']}] nothing retrieved, no file written")
            continue
        arrays = format_tbt(captures, bpm_positions)
        meta = {"timestamp": c["timestamp"], "id": c["id"], **META}
        np.savez(path, **arrays, **{f"meta_{k}": np.array(str(v)) for k, v in meta.items()})
        missing = sorted(set(CRATES) - set(captures))
        print(f"[{c['id']}] saved {path.name}" + (f"  -- crates MISSING: {missing}" if missing else ""))
