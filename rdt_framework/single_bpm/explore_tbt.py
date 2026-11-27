"""
First look at an ALPS turn-by-turn capture: raw signal, zoom, and amplitude spectrum
for a few BPMs per plane.

    python explore_tbt.py                                   # default: May dp/p=0, both files
    python explore_tbt.py --md-date 20260526 --name dpp_0 --ts 20260527_033028
    python explore_tbt.py --bpms-h BPH.12208.H BPH.32008.H --bpms-v BPV.12108.V BPV.32108.V

Figures: figures/<md_date>/rdt/explore/<name>_<ts>_*.png
Spectrum: |FFT| of the mean-subtracted signal with a Hann window, scaled so a pure
cosine of amplitude A shows a peak of height A [mm]. Dashed lines: set fractional tunes.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BPMS = Path(__file__).resolve().parents[2]          # .../data/bpms
DATA = BPMS / "data"
FIGS = BPMS / "figures"
T_REV_MS = 1e3 / 43.352e3
QX_DEFAULT, QY_DEFAULT = 0.13, 0.18                # used when a file has no qx_set/qy_set metadata                          # revolution period [ms] (BBQ frevFreq ~43.352 kHz)


def load(md_date, name, ts):
    d = np.load(DATA / md_date / name / f"tbt_{ts}.npz")
    return {k: d[k] for k in d.files}


def spectrum(x):
    x = x - np.mean(x)
    w = np.hanning(len(x))
    F = np.abs(np.fft.rfft(x * w)) * 2 / w.sum()
    return np.fft.rfftfreq(len(x)), F


def plot_capture(d, md_date, name, ts, bpms, zoom=(0, 400), out=None):
    t0 = float(np.median(d["acq_offset_ms"]))
    qx = float(d["meta_qx_set"]) % 1 if "meta_qx_set" in d else QX_DEFAULT
    qy = float(d["meta_qy_set"]) % 1 if "meta_qy_set" in d else QY_DEFAULT
    fig, ax = plt.subplots(len(bpms), 3, figsize=(16, 3.0 * len(bpms)),
                           gridspec_kw={"width_ratios": [2.2, 1.4, 2]})
    for r, ch in enumerate(bpms):
        p = ch.rsplit(".", 1)[-1]
        i = list(d[f"channels_{p}"]).index(ch)
        x = d[f"positions_{p}"][i].astype(float)
        n = np.arange(len(x))
        t = t0 + n * T_REV_MS
        a = ax[r, 0]
        a.plot(t, x, lw=0.2, color="C0" if p == "H" else "C3")
        a.set_title(f"{ch}  (s = {d[f's_{p}'][i]:.0f} m)  mean {np.nanmean(x):.3f} mm, "
                    f"turn-to-turn std {np.nanstd(x):.3f} mm", fontsize=9)
        a.set_xlabel("in-cycle time [ms]"); a.set_ylabel("position [mm]")
        a = ax[r, 1]
        a.plot(n[zoom[0]:zoom[1]], x[zoom[0]:zoom[1]], ".-", ms=2, lw=0.5,
               color="C0" if p == "H" else "C3")
        a.set_xlabel("turn"); a.set_title(f"turns {zoom[0]}-{zoom[1]}", fontsize=9)
        a = ax[r, 2]
        f, F = spectrum(np.nan_to_num(x, nan=np.nanmean(x)))
        a.semilogy(f, F * 1e3, lw=0.4, color="k")
        a.axvline(qx, ls="--", color="C0", lw=0.8, label=f"Qx set {qx:.3f}")
        a.axvline(qy, ls="--", color="C3", lw=0.8, label=f"Qy set {qy:.3f}")
        a.set_xlim(0, 0.5); a.set_ylim(1e-1, None)
        a.set_xlabel("frequency [1/turn]"); a.set_ylabel("amplitude [um]")
        a.legend(fontsize=7, loc="upper right")
    fig.suptitle(f"ALPS capture {md_date} / {name} / {ts}: {len(x)} turns, "
                 f"in-cycle {t0:.0f}-{t0 + len(x) * T_REV_MS:.0f} ms", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print("saved", out)


def pick_finite(d, plane, prefix, n=2):
    """n arc BPMs with no NaN turn, spread around the ring (first and middle of the list)."""
    ok = [c for c, row in zip(d[f"channels_{plane}"], d[f"positions_{plane}"])
          if c.startswith(prefix) and np.isfinite(row).all()]
    return [ok[i * len(ok) // n + len(ok) // (2 * n)] for i in range(n)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md-date", default="20260526")
    ap.add_argument("--name", default="dpp_0")
    ap.add_argument("--ts", nargs="+", default=["20260527_000322", "20260527_033028"])
    ap.add_argument("--qx", type=float, help="fractional Qx marker if not in file metadata")
    ap.add_argument("--qy", type=float, help="fractional Qy marker if not in file metadata")
    ap.add_argument("--bpms-h", nargs="+", default=None, help="default: 2 fully finite BPH")
    ap.add_argument("--bpms-v", nargs="+", default=None, help="default: 2 fully finite BPV")
    a = ap.parse_args()
    global QX_DEFAULT, QY_DEFAULT
    QX_DEFAULT = a.qx if a.qx is not None else QX_DEFAULT
    QY_DEFAULT = a.qy if a.qy is not None else QY_DEFAULT
    outdir = FIGS / a.md_date / "rdt" / "explore"
    outdir.mkdir(parents=True, exist_ok=True)
    for ts in a.ts:
        d = load(a.md_date, a.name, ts)
        bh = a.bpms_h or pick_finite(d, "H", "BPH.")
        bv = a.bpms_v or pick_finite(d, "V", "BPV.")
        plot_capture(d, a.md_date, a.name, ts, bh + bv,
                     out=outdir / f"{a.name}_{ts}_raw_zoom_spectrum.png")


if __name__ == "__main__":
    main()
