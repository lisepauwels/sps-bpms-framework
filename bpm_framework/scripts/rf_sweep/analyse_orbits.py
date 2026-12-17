"""
Closed orbit of RF-sweep cycles before the sweep, per timestamp table (= group <date>_<case>), from the parquets
in data/<date>/<case>/<NEG|POS>/. Ported from sps-momentum-acceptance/studies/reference_orbits_intensity_scans/
orbit_retrieval/analyse_orbits.py (same method and plots); see also orbit_rf_sweep.py (colours per xi, rms of x - x0).

RF-sweep start, per cycle (horizontal plane): during the radial steering the beam moves along the
dispersion, x(s, t) = x0(s) + D(s) * delta(t), with delta linear in time from the sweep start t0.
  1. dev(s, t) = x(s, t) - mean x(s) over the first REF_MS after injection (+ SKIP_MS);
  2. pattern(s) = dev averaged over the last 10 % of the samples with beam (~ D(s), up to a factor);
  3. a(t) = projection of dev(., t) on the pattern: flat before t0, then linear;
  4. t0 = best fit of a(t) = c + b * max(0, t - t0), over the samples up to where |a| reaches
     half its maximum.
A cycle is flagged (ramp_seen = False) if the ramp is below 5 sigma of the flat part; its window
then uses the median t0 of its group.

Orbit window per cycle: [first sample + WINDOW_START_MS, t0 - MARGIN_MS]. Per cycle: mean orbit per BPM
over that window; per group: mean (equal weight) of the cycle means, NEG and POS together.

BPMs: one common set for all groups (as sps-xsuite-model/orbit-model/measured_orbits): dropped =
bad_bpms.json of each date + the union of the channels NSIGMA-clipped in any cycle (pre-sweep
window) + channels without a finite sample in some cycle.

    python scripts/rf_sweep/analyse_orbits.py --table ../data/20250616/chroma_scan/timestamp_table.csv
    python scripts/rf_sweep/analyse_orbits.py --table ../data/2025*/*/timestamp_table.csv --overview
    (--no-per-cycle: skip the per-cycle full-orbit plots, the slow part)

WINDOW_START_MS: --window-start-ms, else ORBIT_WINDOW_START_MS of config/md_<date>.py, else 400.

Outputs, per table, in figures/<date>/<case>/: mean_orbit_vs_s.png, rms_orbit_vs_s.png, rf_sweep_start.png,
mean_xy_vs_time.png, rms_xy_vs_time.png (before the sweep), full_orbit/ (whole cycle, RF sweep included: not the
closed orbit; one orbit_vs_s per cycle), tables/ (rf_sweep_start.csv, mean_orbits.csv, group_mean_orbits.csv,
excluded_bpms.json, stats.csv). --overview: the same overview plots for all tables in figures/rf_sweep_overview/.
"""
from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # bpm_framework/
from bpm_core import data_treatment, io_data, plotting  # noqa: E402  (also sets rcParams)

PLOTS = io_data.FIGURES_ROOT / "rf_sweep_overview"   # overview plots (--overview)

SKIP_MS = 100.0     # injection transient, dropped after the first sample (sweep detection)
WINDOW_START_MS = 400.0  # orbit window starts this long after the first sample: x and y still
                         # settle during the first ~0.3 s (checked on 20251010 no_corr NEG 11:25:42)
REF_MS = 200.0      # early window that defines the orbit before the sweep (detection only)
MARGIN_MS = 30.0    # orbit window ends this long before the detected t0
NSIGMA = 3.0
MIN_RAMP_SIGMA = 5.0
STEP_MS = 50.0      # time step of the vs-time and full-orbit plots
SIDE_CMAP = {"NEG": "Blues", "POS": "Reds"}
GROUP_COLORS = plt.get_cmap("tab10")


# --------------------------------------------------------------------------- loading
def split_group(group):
    md_date, _, sub = group.partition("_")
    return md_date, sub


def group_dir(group):
    md_date, sub = split_group(group)
    return io_data.FIGURES_ROOT / md_date / sub


def load(groups):
    """{group: {(side, local_ts): {"H": df, "V": df, "bct": df}}}, only cycles fetched with beam."""
    data = {}
    for g in groups:
        md_date, sub = split_group(g)
        table = io_data.DATA_ROOT / md_date / sub / "timestamp_table.csv"
        if not table.exists():
            continue
        t = pd.read_csv(table)
        t = t[(t.beam_present == True) & (t.crates_saved == True)]  # noqa: E712
        cycles = {}
        for _, r in t.iterrows():
            ts = io_data.local_timestamp_from_utc(r.timestamp)
            if not all(io_data.bpms_path(md_date, sub, r["name"], ts, p).exists() for p in io_data.PLANES):
                continue
            cycles[(r["name"], ts)] = {p: io_data.load_bpms(md_date, sub, r["name"], ts, p) for p in io_data.PLANES}
            cycles[(r["name"], ts)]["bct"] = io_data.load_bct(md_date, sub, r["name"], ts)
        if cycles:
            data[g] = dict(sorted(cycles.items()))
    return data


# --------------------------------------------------------------------------- RF-sweep start
def projection(pos, t, t_first):
    """a(t) [mm] and the pattern (see module doc). pos: [n_t, n_bpm] horizontal orbit."""
    ref_win = (t >= t_first + SKIP_MS) & (t < t_first + SKIP_MS + REF_MS)
    dev = pos - np.nanmean(pos[ref_win], axis=0)
    good = np.isfinite(dev).mean(axis=1) >= plotting.MIN_FINITE_FRAC
    idx = np.flatnonzero(good)
    late = idx[-max(1, len(idx) // 10):]
    pattern = np.nanmean(dev[late], axis=0)
    pattern = np.where(np.isfinite(pattern), pattern, 0.0)
    pattern /= np.sqrt(np.mean(pattern**2)) or 1.0
    w = np.isfinite(dev)
    a = np.nansum(np.where(w, dev, 0) * pattern, axis=1) / np.maximum((w * pattern**2).sum(axis=1), 1e-12)
    a[~good] = np.nan
    return a, pattern


def fit_hinge(t, a, t_first):
    """t0 of a = c + b * max(0, t - t0); returns dict(t0, c, b, sigma, ramp_sigma, t_fit_end)."""
    ok = np.isfinite(a) & (t >= t_first + SKIP_MS)
    t, a = t[ok], a[ok]
    c_ref = np.median(a[t < t_first + SKIP_MS + REF_MS])
    amp = np.abs(a - c_ref)
    big = np.flatnonzero(amp >= 0.5 * amp.max())
    end = big[0] if len(big) else len(t) - 1
    end = max(end, 10)
    tt, aa = t[: end + 1], a[: end + 1]
    best = None
    for k in range(3, len(tt) - 3):
        x = np.maximum(0.0, tt - tt[k])
        A = np.column_stack([np.ones_like(tt), x])
        coef, *_ = np.linalg.lstsq(A, aa, rcond=None)
        sse = np.sum((A @ coef - aa) ** 2)
        if best is None or sse < best[0]:
            best = (sse, tt[k], coef)
    _, t0, (c, b) = best
    flat = aa[tt < t0]
    sigma = float(np.std(flat)) if len(flat) > 2 else np.nan
    ramp = abs(b) * (tt[-1] - t0)
    return dict(t0_ms=float(t0), c_mm=float(c), slope_mm_per_s=float(b * 1e3), sigma_mm=sigma,
                ramp_sigma=float(ramp / sigma) if sigma else np.inf, t_fit_end_ms=float(tt[-1]))


def detect_all(data):
    rows, curves = [], {}
    for g, cycles in data.items():
        bad = data_treatment.load_bad_bpms(split_group(g)[0])
        for (side, ts), c in cycles.items():
            h = c["H"]
            t_first = h.sample_time_ms.min()
            early = h[h.sample_time_ms.between(t_first + SKIP_MS, t_first + SKIP_MS + REF_MS)]
            excl = dict(bad) | data_treatment.sigma_clipped_bpms(early, NSIGMA, exclude=bad)
            _, t, pos, _ = plotting.orbit_matrix(h, excl)
            a, _ = projection(pos, t, t_first)
            f = fit_hinge(t, a, t_first)
            f.update(group=g, side=side, cycle=ts, t_first_ms=float(t_first),
                     inj_offset_ms=float(h.inj_offset_ms.iloc[0]),
                     dt_sample_ms=float(np.median(np.diff(t))),
                     ramp_seen=bool(f["ramp_sigma"] >= MIN_RAMP_SIGMA))
            rows.append(f)
            curves[(g, side, ts)] = (t, a)
    df = pd.DataFrame(rows)
    df["t0_used_ms"] = df.t0_ms
    for g, sub in df.groupby("group"):
        med = sub.loc[sub.ramp_seen, "t0_ms"].median()
        df.loc[(df.group == g) & ~df.ramp_seen, "t0_used_ms"] = med
    df["t0_from_injection_ms"] = df.t0_used_ms - df.t_first_ms
    df["window_start_ms"] = df.t_first_ms + WINDOW_START_MS
    df["window_end_ms"] = df.t0_used_ms - MARGIN_MS
    cols = ["group", "side", "cycle", "t_first_ms", "inj_offset_ms", "dt_sample_ms", "t0_ms", "t0_used_ms",
            "t0_from_injection_ms", "ramp_seen", "ramp_sigma", "sigma_mm", "slope_mm_per_s", "c_mm",
            "t_fit_end_ms", "window_start_ms", "window_end_ms"]
    return df[cols], curves


# --------------------------------------------------------------------------- orbit
def windows(det):
    return {(r.group, r.side, r.cycle): (r.window_start_ms - 0.5, r.window_end_ms) for r in det.itertuples()}


def common_exclusion(data, win):
    excluded = {}
    for g, cycles in data.items():
        md_date = split_group(g)[0]
        bad = data_treatment.load_bad_bpms(md_date)
        for ch, why in bad.items():
            excluded.setdefault(ch, set()).add(why)
        for (side, ts), c in cycles.items():
            lo, hi = win[(g, side, ts)]
            for p in io_data.PLANES:
                df = c[p][c[p].sample_time_ms.between(lo, hi)]
                for ch in data_treatment.sigma_clipped_bpms(df, NSIGMA, exclude=bad):
                    excluded.setdefault(ch, set()).add(f"{NSIGMA:g}sigma {g}")
                n = df.groupby("channel_name")["position_mm"].count()
                for ch in n.index[n == 0]:
                    excluded.setdefault(ch, set()).add(f"no data {g}")
    return {ch: ", ".join(sorted(w)) for ch, w in sorted(excluded.items())}


def orbits(data, win, excluded):
    rows, time_rows, full_rows = [], [], []
    for g, cycles in data.items():
        for (side, ts), c in cycles.items():
            lo, hi = win[(g, side, ts)]
            for p in io_data.PLANES:
                df = c[p]
                m = data_treatment.mean_orbit([df], exclude=excluded, time_range_ms=(lo, hi))
                rows.append(m.assign(group=g, side=side, cycle=ts, plane=p))
                st = plotting.orbit_stats(df, bad_bpms=excluded, time_range_ms=(lo, hi), step_ms=STEP_MS)
                time_rows.append(st.assign(group=g, side=side, cycle=ts, plane=p))
                st = plotting.orbit_stats(df, bad_bpms=excluded, step_ms=STEP_MS)
                full_rows.append(st.assign(group=g, side=side, cycle=ts, plane=p))
    return (pd.concat(rows, ignore_index=True), pd.concat(time_rows, ignore_index=True),
            pd.concat(full_rows, ignore_index=True))


def group_means(per_cycle):
    keys = ["group", "plane", "channel_name"]
    gm = (per_cycle.groupby(keys)
          .agg(s_m=("s_m", "first"), mean_mm=("mean_mm", "mean"), std_cycles_mm=("mean_mm", "std"),
               n_cycles=("mean_mm", "size"), rms_time_mm=("rms_mm", "mean"),
               rms_time_std_cycles_mm=("rms_mm", "std")).reset_index())
    side = per_cycle.groupby(keys + ["side"])["mean_mm"].mean().unstack("side")
    for s in ("NEG", "POS"):
        gm[f"mean_{s}_mm"] = gm.set_index(keys).index.map(side[s] if s in side else pd.Series(dtype=float))
    return gm.sort_values(["group", "plane", "s_m"], ignore_index=True)


# --------------------------------------------------------------------------- plots
def shades(side, n):
    cmap = plt.get_cmap(SIDE_CMAP[side])
    return [cmap(v) for v in np.linspace(0.35, 0.75, max(n, 1))]


def side_cycles(cycles):
    return {s: [ts for (sd, ts) in cycles if sd == s] for s in ("NEG", "POS")}


def plot_group(g, cycles, det, curves, per_cycle, gm, times, full, excluded, per_cycle_plots):
    out = group_dir(g)
    out.mkdir(parents=True, exist_ok=True)
    sides = side_cycles(cycles)
    d = det[det.group == g].set_index(["side", "cycle"])

    # orbit before the sweep along the ring: cycles (NEG blues, POS reds) + group mean
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for s, tss in sides.items():
            for c, ts in zip(shades(s, len(tss)), tss):
                o = per_cycle[(per_cycle.group == g) & (per_cycle.cycle == ts) & (per_cycle.plane == p)]
                ax.plot(o.s_m, o.mean_mm, color=c, lw=2.2, alpha=0.8)
        o = gm[(gm.group == g) & (gm.plane == p)]
        ax.plot(o.s_m, o.mean_mm, color="k", lw=1.2, marker="o", ms=3, zorder=5,
                label=f"Mean of {len(cycles)} cycles")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    h = [plt.Line2D([], [], color=shades(s, 1)[0], lw=3, label=f"{s} cycles ({len(t)})") for s, t in sides.items() if t]
    axes[0].legend(handles=h + axes[0].get_legend_handles_labels()[0], loc="lower center",
                   bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    axes[0].set_xlim(0, 6911.5)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(out / "mean_orbit_vs_s.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # rms of the BPM readings over the window per BPM along the ring: cycles + mean ± std over cycles
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("BPM reading rms x [mm]", "BPM reading rms y [mm]")):
        for s, tss in sides.items():
            for c, ts in zip(shades(s, len(tss)), tss):
                o = per_cycle[(per_cycle.group == g) & (per_cycle.cycle == ts) & (per_cycle.plane == p)]
                ax.plot(o.s_m, o.rms_mm, color=c, lw=2.2, alpha=0.8)
        o = gm[(gm.group == g) & (gm.plane == p)]
        ax.errorbar(o.s_m, o.rms_time_mm, yerr=o.rms_time_std_cycles_mm, color="k", lw=1.2, marker="o", ms=3,
                    capsize=2, zorder=5, label=f"Mean ± std of {len(cycles)} cycles")
        ax.set_ylabel(lab)
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.3)
    axes[0].legend(handles=h + axes[0].get_legend_handles_labels()[0], loc="lower center",
                   bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    axes[0].set_xlim(0, 6911.5)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(out / "rms_orbit_vs_s.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # sweep start: projection on the dispersion-like pattern, fit, window
    fig, ax = plt.subplots(figsize=(16, 7))
    for s, tss in sides.items():
        for c, ts in zip(shades(s, len(tss)), tss):
            t, a = curves[(g, s, ts)]
            r = d.loc[(s, ts)]
            ax.plot(t / 1e3, a, color=c, lw=1.2)
            tf = np.linspace(r.t_first_ms, r.t_fit_end_ms, 200)
            ax.plot(tf / 1e3, r.c_mm + r.slope_mm_per_s / 1e3 * np.maximum(0, tf - r.t0_ms), "--", color=c, lw=1)
            ax.axvline(r.t0_used_ms / 1e3, color=c, lw=1, ls=":" if r.ramp_seen else "-.")
    lo, hi = d.window_start_ms.min(), d.window_end_ms.max()
    ax.axvspan(lo / 1e3, hi / 1e3, color="0.85", zorder=0, label="Orbit window (widest)")
    ax.set_xlabel("Time in cycle [s]")
    ax.set_ylabel("Orbit change along the sweep pattern [mm]")
    ax.legend(handles=[plt.Line2D([], [], color=shades(s, 1)[0], lw=2, label=s) for s, t in sides.items() if t]
              + [plt.Line2D([], [], color="0.4", ls="--", label="Fit"), plt.Line2D([], [], color="0.4", ls=":", label="RF sweep start"),
                 plt.Rectangle((0, 0), 1, 1, color="0.85", label="Orbit window")], frameon=False, fontsize=13)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "rf_sweep_start.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # mean / rms over the ring vs time: before the sweep (out) and whole cycle (out/full_orbit)
    for frame, where, mark in ((times, out, False), (full, out / "full_orbit", True)):
        where.mkdir(parents=True, exist_ok=True)
        for col, what, name in (("mean_mm", "Mean", "mean_xy_vs_time.png"), ("rms_mm", "RMS", "rms_xy_vs_time.png")):
            fig, axes = plt.subplots(2, 1, figsize=(16, 10), sharex=True)
            for ax, p, lab in zip(axes, "HV", (f"{what} x [mm]", f"{what} y [mm]")):
                for s, tss in sides.items():
                    for c, ts in zip(shades(s, len(tss)), tss):
                        o = frame[(frame.group == g) & (frame.cycle == ts) & (frame.plane == p)]
                        ax.plot(o.sample_time_ms / 1e3, o[col], color=c, lw=1.5)
                        if mark:
                            ax.axvline(d.loc[(s, ts)].t0_used_ms / 1e3, color=c, lw=0.8, ls=":")
                ax.set_ylabel(lab)
                ax.grid(alpha=0.3)
            axes[0].legend(handles=[plt.Line2D([], [], color=shades(s, 1)[0], lw=2, label=s) for s, t in sides.items() if t]
                           + ([plt.Line2D([], [], color="0.4", ls=":", label="RF sweep start")] if mark else []),
                           loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=13)
            axes[-1].set_xlabel("Time in cycle [s]")
            fig.tight_layout()
            fig.savefig(where / name, dpi=200, bbox_inches="tight")
            plt.close(fig)

    # whole cycle along the ring, colour = time (bpm_framework layout), one per cycle
    if per_cycle_plots:
        for (s, ts), c in cycles.items():
            plotting.plot_orbit_both_planes({p: c[p] for p in io_data.PLANES},
                                            out / "full_orbit" / f"orbit_vs_s_{s}_{ts}.png",
                                            bad_bpms=excluded, step_ms=STEP_MS)


def plot_orbits_overview(groups, data, gm, per_cycle, path):
    """Cycle mean orbits (light) and group mean (bold), one colour per group."""
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for i, g in enumerate(groups):
            col = GROUP_COLORS(i)
            pc = per_cycle[(per_cycle.group == g) & (per_cycle.plane == p)]
            for _, o in pc.groupby("cycle"):
                ax.plot(o.s_m, o.mean_mm, color=col, lw=1.0, alpha=0.25)
            o = gm[(gm.group == g) & (gm.plane == p)]
            ax.plot(o.s_m, o.mean_mm, color=col, lw=2.0, marker="o", ms=3, zorder=5,
                    label=f"{g}, mean of {len(data[g])} cycles")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].set_xlim(0, 6911.5)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=13)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_rms_overview(groups, data, gm, per_cycle, path):
    """rms of each BPM reading over the window samples (spread of the readings: no real orbit change
    is expected before the sweep) along s: cycles light, group mean bold with the std over
    cycles as error bar, one colour per group."""
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("BPM reading rms x [mm]", "BPM reading rms y [mm]")):
        for i, g in enumerate(groups):
            col = GROUP_COLORS(i)
            pc = per_cycle[(per_cycle.group == g) & (per_cycle.plane == p)]
            for _, o in pc.groupby("cycle"):
                ax.plot(o.s_m, o.rms_mm, color=col, lw=1.0, alpha=0.25)
            o = gm[(gm.group == g) & (gm.plane == p)]
            ax.errorbar(o.s_m, o.rms_time_mm, yerr=o.rms_time_std_cycles_mm, color=col, lw=2.0, marker="o",
                        ms=3, capsize=2, zorder=5, label=f"{g}, mean ± std of {len(data[g])} cycles")
        ax.set_ylabel(lab)
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.3)
    axes[0].set_xlim(0, 6911.5)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=13)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_overview(data, det, gm, per_cycle):
    PLOTS.mkdir(parents=True, exist_ok=True)
    sets = {"": list(data)}
    for date in sorted({split_group(g)[0] for g in data}):
        sets[f"_{date}"] = [g for g in data if split_group(g)[0] == date]
    for suffix, groups in sets.items():
        plot_orbits_overview(groups, data, gm, per_cycle, PLOTS / f"mean_orbit_vs_s{suffix}.png")
        plot_rms_overview(groups, data, gm, per_cycle, PLOTS / f"rms_orbit_vs_s{suffix}.png")

    fig, ax = plt.subplots(figsize=(14, 6))
    for i, g in enumerate(data):
        sub = det[det.group == g]
        for s, m in (("NEG", "v"), ("POS", "^")):
            q = sub[sub.side == s]
            ax.plot(np.full(len(q), i) + np.linspace(-0.25, 0.25, max(len(q), 1))[: len(q)],
                    q.t0_from_injection_ms, m, color=GROUP_COLORS(i), ms=8,
                    mfc=GROUP_COLORS(i) if s == "POS" else "white", mec=GROUP_COLORS(i))
        bad = sub[~sub.ramp_seen]
        ax.plot(np.full(len(bad), i), bad.t0_from_injection_ms, "x", color="k", ms=10)
    ax.set_xticks(range(len(data)), list(data), rotation=30, ha="right")
    ax.set_ylabel("Sweep start after\ninjection [ms]")
    ax.legend(handles=[plt.Line2D([], [], ls="", marker="v", mfc="white", mec="0.3", ms=8, label="NEG"),
                       plt.Line2D([], [], ls="", marker="^", color="0.3", ms=8, label="POS"),
                       plt.Line2D([], [], ls="", marker="x", color="k", ms=10, label="No ramp seen (group median used)")],
              frameon=False, fontsize=13)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(PLOTS / "rf_sweep_start.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", nargs="+", required=True, type=Path, help="timestamp_table.csv file(s)")
    ap.add_argument("--window-start-ms", type=float, help="orbit window start after the first sample")
    ap.add_argument("--no-per-cycle", action="store_true", help="skip the per-cycle full-orbit plots")
    ap.add_argument("--overview", action="store_true", help="also the overview plots of all tables")
    a = ap.parse_args()
    global WINDOW_START_MS
    groups = []
    for t in a.table:
        md_date, sub = io_data.md_group_from_table(t)
        groups.append(f"{md_date}_{sub}" if sub else md_date)
    if a.window_start_ms is not None:
        WINDOW_START_MS = a.window_start_ms
    else:
        cfgs = {getattr(importlib.import_module(f"config.md_{split_group(g)[0]}"), "ORBIT_WINDOW_START_MS", None)
                for g in groups}
        if len(cfgs) == 1 and None not in cfgs:
            WINDOW_START_MS = cfgs.pop()
    print(f"orbit window starts {WINDOW_START_MS:g} ms after the first sample")
    data = load(groups)
    missing = [g for g in groups if g not in data]
    if missing:
        print("no data (yet) for:", ", ".join(missing))
    if not data:
        return
    det, curves = detect_all(data)
    win = windows(det)
    excluded = common_exclusion(data, win)
    per_cycle, times, full = orbits(data, win, excluded)
    gm = group_means(per_cycle)

    stats = []
    for g in data:
        for p in "HV":
            m = gm[(gm.group == g) & (gm.plane == p)]
            dns = m.mean_POS_mm - m.mean_NEG_mm
            stats.append(dict(group=g, plane=p, n_cycles=len(data[g]), n_bpm=int(m.mean_mm.notna().sum()),
                              mean_mm=m.mean_mm.mean(), std_mm=m.mean_mm.std(ddof=0),
                              rms_mm=np.sqrt((m.mean_mm**2).mean()), max_abs_mm=m.mean_mm.abs().max(),
                              cycle_to_cycle_std_median_mm=m.std_cycles_mm.median(),
                              pos_minus_neg_rms_mm=np.sqrt((dns**2).mean()) if dns.notna().any() else np.nan))
    stats = pd.DataFrame(stats)

    for g, cycles in data.items():
        tab = group_dir(g) / "tables"
        tab.mkdir(parents=True, exist_ok=True)
        det[det.group == g].to_csv(tab / "rf_sweep_start.csv", index=False)
        per_cycle[per_cycle.group == g].to_csv(tab / "mean_orbits.csv", index=False)
        gm[gm.group == g].to_csv(tab / "group_mean_orbits.csv", index=False)
        stats[stats.group == g].to_csv(tab / "stats.csv", index=False)
        (tab / "excluded_bpms.json").write_text(json.dumps(excluded, indent=2) + "\n")
        plot_group(g, cycles, det, curves, per_cycle, gm, times, full, excluded, not a.no_per_cycle)
        print(f"plots in {group_dir(g)}")
    if a.overview:
        plot_overview(data, det, gm, per_cycle)

    print(len(excluded), "BPM channels excluded")
    print(det.groupby(["group", "side"]).agg(n=("cycle", "size"), t0_from_inj_ms=("t0_from_injection_ms", "median"),
                                             t0_spread_ms=("t0_from_injection_ms", "std"),
                                             ramp_seen=("ramp_seen", "sum")).round(1).to_string())
    print(stats.round(3).to_string())


if __name__ == "__main__":
    main()
