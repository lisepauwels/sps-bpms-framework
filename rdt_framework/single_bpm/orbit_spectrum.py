"""
Spectral analysis of the 10 ms ALPS closed-orbit data (bpms_H/V_<ts>.parquet), for comparison
with the turn-by-turn captures. Same BPMs as explore_tbt.py.

    python orbit_spectrum.py                                     # May dp/p=0, id1
    python orbit_spectrum.py --md-date 20260824 --ts 20260824_190958

Sampling: one sample every 10 ms (100 Hz, Nyquist 50 Hz), each sample a 1 ms average (~43 turns).
A betatron line at fractional tune q (frequency q*f_rev ~ kHz) can only appear aliased into
0-50 Hz, attenuated by the 1 ms averaging: |sin(pi f T)/(pi f T)|, T = 1 ms. The dashed lines show
where the set tunes would alias to, and the legend gives that attenuation.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BPMS = Path(__file__).resolve().parents[2]
DATA, FIGS = BPMS / "data", BPMS / "figures"
F_REV = 43.352e3      # Hz
FS = 100.0            # orbit sampling [Hz]
T_AVG = 1e-3          # averaging time per sample [s]


def alias(f, fs=FS):
    f = f % fs
    return min(f, fs - f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md-date", default="20260526")
    ap.add_argument("--name", default="dpp_0")
    ap.add_argument("--ts", default="20260527_000322")
    ap.add_argument("--bpms", nargs="+",
                    default=["BPH.21408.H", "BPH.52008.H", "BPV.21508.V", "BPV.51708.V"])
    ap.add_argument("--qx", type=float, default=0.131, help="fractional Qx (BBQ dp/p=0)")
    ap.add_argument("--qy", type=float, default=0.210, help="fractional Qy (BBQ dp/p=0)")
    a = ap.parse_args()

    df = pd.concat([pd.read_parquet(DATA / a.md_date / a.name / f"bpms_{p}_{a.ts}.parquet")
                    for p in "HV"])
    fig, ax = plt.subplots(len(a.bpms), 2, figsize=(14, 2.8 * len(a.bpms)),
                           gridspec_kw={"width_ratios": [1.6, 1.4]})
    for r, ch in enumerate(a.bpms):
        g = df[df.channel_name == ch].sort_values("sample_time_ms")
        g = g[np.isfinite(g.position_mm)]
        t, x = g.sample_time_ms.to_numpy(), g.position_mm.to_numpy()
        col = "C0" if ch.endswith(".H") else "C3"
        ax[r, 0].plot(t, x, ".-", ms=2, lw=0.6, color=col)
        ax[r, 0].set_title(f"{ch}: {len(x)} samples, {t[0]:.0f}-{t[-1]:.0f} ms", fontsize=9)
        ax[r, 0].set_xlabel("in-cycle time [ms]"); ax[r, 0].set_ylabel("orbit [mm]")
        # spectrum on the flat part (remove a slow trend)
        y = x - np.polyval(np.polyfit(t, x, 3), t)
        w = np.hanning(len(y))
        F = np.abs(np.fft.rfft(y * w)) * 2 / w.sum()
        f = np.fft.rfftfreq(len(y), d=1 / FS)
        ax[r, 1].semilogy(f, F * 1e3, lw=0.8, color="k")
        for q, c, lab in [(a.qx, "C0", "Qx"), (a.qy, "C3", "Qy")]:
            fb = q * F_REV
            att = abs(np.sinc(fb * T_AVG))
            ax[r, 1].axvline(alias(fb), ls="--", color=c, lw=0.8,
                             label=f"{lab}: {fb/1e3:.2f} kHz -> alias {alias(fb):.1f} Hz, "
                                   f"1 ms avg x{att:.3f}")
        ax[r, 1].set_xlim(0, FS / 2); ax[r, 1].set_xlabel("frequency [Hz]")
        ax[r, 1].set_ylabel("amplitude [um]"); ax[r, 1].legend(fontsize=7)
    fig.suptitle(f"ALPS 10 ms orbit {a.md_date} / {a.name} / {a.ts} (trend removed for spectrum)")
    fig.tight_layout()
    out = FIGS / a.md_date / "rdt" / "explore" / f"{a.name}_{a.ts}_orbit_spectrum.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print("saved", out)


if __name__ == "__main__":
    main()
