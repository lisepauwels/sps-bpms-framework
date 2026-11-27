"""
Run omc3 on one ALPS turn-by-turn file (default: the May file).

    python run_omc3.py                      # full window
    python run_omc3.py --turns 0 10000      # only turns 0..9999

  step 1  build_model   sps_q20_inj.json -> twiss files omc3 can read (tunes rematched to the MD)
  step 2  load_tbt      tbt_<ts>.npz     -> omc3's TbtData object
  step 3  harpy         TbtData          -> <ts>.linx / .liny : tunes, amplitudes, phases per BPM
  step 4  optics + rdt  .linx / .liny    -> phase advances, beta, action, RDTs (.tfs)
  step 5  plot          averaged spectra + tune per BPM (png)
Output: figures/<md_date>/rdt/<name>_<ts>/
"""
import argparse
import sys
import traceback
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tfs
import turn_by_turn as tbt

BPMS = Path(__file__).resolve().parents[1]
LINE = BPMS.parents[1] / "code/sps-xsuite-model/sps_q20_inj.json"
LATTICE_ALIASES = {"BPH.41608": "BPH.41607"}     # ALPS name -> lattice name


def bpm_name(channel):
    """'BPH.10208.H' -> 'BPH.10208'. omc3 wants the same name in both planes."""
    name = channel.rsplit(".", 1)[0]
    return LATTICE_ALIASES.get(name, name)


def build_model(out, bpm_names, qx, qy):
    """Twiss of the Q20 line at qx/qy, written the way omc3 expects (twiss.dat, twiss_elements.dat)."""
    import xtrack as xt
    line = xt.Line.from_json(LINE)
    line.match(vary=xt.VaryList(["kqf", "kqd"], step=1e-7), method="4d",
               targets=xt.TargetSet(qx=qx, qy=qy, tol=1e-6))
    tw = line.twiss4d()
    print(f"[model] Qx={tw.qx:.4f} Qy={tw.qy:.4f} Q'x={tw.dqx:.2f} Q'y={tw.dqy:.2f}")
    t = tw.to_pandas()
    df = pd.DataFrame({"NAME": t["name"].str.upper(), "S": t["s"],
                       "BETX": t["betx"], "ALFX": t["alfx"], "MUX": t["mux"],
                       "BETY": t["bety"], "ALFY": t["alfy"], "MUY": t["muy"],
                       "DX": t["dx"], "DPX": t["dpx"], "DY": t["dy"], "DPY": t["dpy"],
                       "X": t["x"], "Y": t["y"],
                       # the bare Q20 line is uncoupled; omc3's coupling step still needs these
                       "R11": 0.0, "R12": 0.0, "R21": 0.0, "R22": 0.0})
    df = df[df["NAME"].isin(set(bpm_names))].drop_duplicates("NAME").sort_values("S")
    missing = sorted(set(bpm_names) - set(df["NAME"]))
    print(f"[model] {len(df)} BPMs, not in lattice: {missing}")
    df = tfs.TfsDataFrame(df, headers={"Q1": tw.qx, "Q2": tw.qy, "DQ1": tw.dqx, "DQ2": tw.dqy,
                                       "LENGTH": line.get_length()})
    out.mkdir(parents=True, exist_ok=True)
    for f in ("twiss.dat", "twiss_elements.dat"):
        tfs.write(out / f, df)


def load_tbt(md_date, name, ts):
    """npz -> (TbtData in mm, qx, qy). BPMs with any NaN turn are dropped (and printed)."""
    sys.path.insert(0, str(BPMS / "bpm_framework"))
    from bpm_core import io_data
    d = io_data.load_tbt(md_date, "", name, ts)
    frames = {}
    for p_alps, p_omc in (("H", "X"), ("V", "Y")):
        order = np.argsort(d[f"s_{p_alps}"])
        frames[p_omc] = pd.DataFrame(d[f"positions_{p_alps}"][order].astype(float),
                                     index=[bpm_name(c) for c in d[f"channels_{p_alps}"][order]])
        bad = frames[p_omc].index[frames[p_omc].isna().any(axis=1)]
        print(f"[load] {p_alps}: {len(frames[p_omc])} BPMs, dropped for NaN turns: {list(bad)}")
        frames[p_omc] = frames[p_omc].drop(index=bad)
    n = frames["X"].shape[1]
    data = tbt.TbtData(matrices=[tbt.TransverseData(X=frames["X"], Y=frames["Y"])], nturns=n,
                       meta={"file": f"tbt_{ts}", "date": pd.Timestamp(str(d["meta_timestamp"])).to_pydatetime()})
    return data, float(d["meta_qx_set"]), float(d["meta_qy_set"])


def plot(out, data, lins, tunes, turns):
    fig, ax = plt.subplots(2, 2, figsize=(13, 7))
    for row, (plane, q) in enumerate(zip("XY", tunes)):
        x = data.matrices[0][plane].dropna().iloc[:, turns[0]:turns[1]].to_numpy()
        # power spectrum averaged over 8192-turn blocks and all BPMs
        n = min(8192, x.shape[1])
        blocks = [x[:, i:i + n] for i in range(0, x.shape[1] - n + 1, n)]
        psd = np.mean([np.median(np.abs(np.fft.rfft(
            (b - b.mean(1, keepdims=True)) * np.hanning(n), axis=1)) * 4 / n, axis=0) for b in blocks], axis=0)
        ax[row, 0].semilogy(np.fft.rfftfreq(n), psd * 1e3, lw=0.6)
        ax[row, 0].axvline(q, color="r", ls="--", lw=0.8, label=f"set tune {q:.2f}")
        ax[row, 0].set(xlabel="tune", ylabel=f"{plane}: amplitude [um]"); ax[row, 0].legend()
        lin = lins.get(plane)
        if lin is not None:
            ax[row, 1].plot(lin["S"], lin[f"TUNE{plane}"], ".")
            ax[row, 1].axhline(q, color="r", ls="--", lw=0.8)
            ax[row, 1].set(xlabel="s [m]", ylabel=f"harpy tune {plane}")
    fig.tight_layout(); fig.savefig(out / "overview.png", dpi=130); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--md-date", default="20260526")
    ap.add_argument("--name", default="dpp_0")
    ap.add_argument("--ts", default="20260527_000322")
    ap.add_argument("--turns", type=int, nargs=2, default=[0, 64000])
    ap.add_argument("--max-order", type=int, default=3, help="2 quadrupole, 3 sextupole, 4 octupole RDTs")
    ap.add_argument("--clean", action="store_true", help="omc3 SVD cleaning")
    a = ap.parse_args()
    from omc3.hole_in_one import hole_in_one_entrypoint

    data, qx, qy = load_tbt(a.md_date, a.name, a.ts)
    tag = f"{a.name}_{a.ts}" + ("" if a.turns == [0, 64000] else f"_t{a.turns[0]}-{a.turns[1]}") + ("_clean" if a.clean else "")
    out = BPMS / "figures" / a.md_date / "rdt" / tag
    out.mkdir(parents=True, exist_ok=True)
    names = sorted(set(data.matrices[0].X.index) | set(data.matrices[0].Y.index))
    build_model(out / "model", names, qx, qy)
    tunes = [qx % 1, qy % 1]

    harpy_dir, optics_dir = out / "harpy", out / "optics"
    status = {}
    try:
        hole_in_one_entrypoint(harpy=True, files=[data], tbt_datatype="tbt_data", outputdir=harpy_dir,
                               model=out / "model" / "twiss.dat", unit="mm", turns=a.turns,
                               tunes=[*tunes, 0.0], tolerance=0.01, resonances=max(a.max_order, 2),
                               clean=a.clean, max_peak=0.1, turn_bits=18, output_bits=12,
                               to_write=["lin", "bpm_summary"])
        status["harpy"] = "ok"
    except Exception as e:
        status["harpy"] = f"FAILED: {e}"; traceback.print_exc()

    lins = {p: tfs.read(next(harpy_dir.glob(f"*.lin{p.lower()}")))
            for p in "XY" if list(harpy_dir.glob(f"*.lin{p.lower()}"))}
    if len(lins) == 2:
        stem = next(harpy_dir.glob("*.linx")).with_suffix("")
        try:
            hole_in_one_entrypoint(optics=True, files=[stem], outputdir=optics_dir, accel="sps",
                                   model_dir=out / "model", compensation="none", coupling_method=0, three_bpm_method=True,
                                   nonlinear=["rdt"], rdt_magnet_order=a.max_order)
            status["optics+rdt"] = "ok"
        except Exception as e:
            status["optics+rdt"] = f"FAILED: {e}"; traceback.print_exc()
    plot(out, data, lins, tunes, a.turns)
    print("\n=== SUMMARY ===")
    for k, v in status.items():
        print(k, ":", v)
    for p, lin in lins.items():
        print(f"{p}: {len(lin)} BPMs, tune median {lin[f'TUNE{p}'].median():.5f} std over BPMs {lin[f'TUNE{p}'].std():.5f},"
              f" (random peaks in +-0.01 would give 0.0058), median line amplitude {lin[f'AMP{p}'].median() * 1e6:.1f} um")
    print("output:", out)


if __name__ == "__main__":
    main()
