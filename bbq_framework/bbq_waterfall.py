"""
BBQ FFT waterfall per shot, in the layout of the CCC BBQ application (as plot_fft_waterfall of
sps-measurements/coupling_analysis/BBQ_cont.ipynb): fractional tune on x, time in cycle on y, log10 amplitude in colour,
Q_H on top and Q_V below; FFT windows of --window-turns turns (Hann, DC removed) every --interval-ms.

    python bbq_waterfall.py --table ../data/20250616/chroma_scan/timestamp_table.csv [--label xi] [--q-expected 0.13 0.18]

Input: data/<date>/<group>/<name>/bbq_<ts>.parquet (fetch_bbq.py).
Output: figures/<date>/<group>/bbq/waterfall/<name>[_<label>]_<ts>.png
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import bbq_core as B  # noqa: E402


def plot_fft_waterfall(acq, title, window_turns=2048, interval_ms=25.0, q_expected=(0.13, 0.18), t_max_ms=None):
    fig, axes = plt.subplots(2, 1, figsize=(12, 10), sharex=True)
    for ax, plane, q in zip(axes, ["H", "V"], q_expected):
        t_ms, freqs, spectra = B.fft_waterfall(acq, plane, window_turns, interval_ms)
        if t_max_ms is not None:
            keep = t_ms <= t_max_ms
            t_ms, spectra = t_ms[keep], spectra[keep]
        im = ax.pcolormesh(freqs, t_ms, np.log10(spectra + 1), cmap="jet", shading="auto")
        fig.colorbar(im, ax=ax, label="log10(Amplitude)")
        ax.axvline(q, color="white", linestyle="--", alpha=0.7, linewidth=0.8, label=f"Q20 = {q}")
        ax.set_ylabel("Time in cycle (ms)")
        ax.set_xlim(0, 0.5)
        ax.set_title(f"Q{plane}")
        ax.legend(loc="upper right")
    axes[-1].set_xlabel("Fractional tune")
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--table", required=True, type=Path)
    a.add_argument("--label", help="table column added to the title and file name (e.g. xi)")
    a.add_argument("--window-turns", type=int, default=2048)
    a.add_argument("--interval-ms", type=float, default=25.0)
    a.add_argument("--q-expected", nargs=2, type=float, default=[0.13, 0.18], help="dashed lines (set tunes)")
    a.add_argument("--t-max-ms", type=float, help="cut the waterfall at this cycle time (e.g. after the beam is lost)")
    args = a.parse_args()

    md_date, group, t = B.shots(args.table)
    out = B.FIGURES_ROOT / md_date / group / "bbq" / "waterfall"
    out.mkdir(parents=True, exist_ok=True)
    for _, r in t.iterrows():
        path = B.bbq_path(md_date, group, str(r["name"]), r.local_ts)
        if not path.exists():
            print(f"[{r['name']} {r.local_ts}] no BBQ data ({path.name}): fetch_bbq.py")
            continue
        acq = B.Acquisition(path)
        lab = f"_{args.label}{r[args.label]:g}" if args.label else ""
        title = (f"BBQ waterfall — {pd.Timestamp(acq.cyclestamp, unit='ns', tz='UTC')} — {r['name']}"
                 + (f", {args.label} = {r[args.label]:g}" if args.label else ""))
        fig = plot_fft_waterfall(acq, title, args.window_turns, args.interval_ms, args.q_expected, args.t_max_ms)
        fig.savefig(out / f"{r['name']}{lab}_{r.local_ts}.png", dpi=200)
        plt.close(fig)
    print(f"waterfalls in {out}")


if __name__ == "__main__":
    main()
