"""
Closed orbit of RF-sweep (momentum-acceptance) cycles: the orbit before the sweep, and how it changes during it,
coloured per --color-by value (xi). Complements analyse_orbits.py (same folder, the standard plots + full_orbit/).

Shots: the rows of a timestamp table with beam_present and crates_saved True. Sweep start: --sweep-start-ms, default
RF_SWEEP_START_MS of config/md_<date>.py (radial steering start, cycle time). Per cycle and BPM, the closed orbit x0
is the mean over the window [--window-start-ms, sweep start - --margin-ms] (cycle time). BPMs dropped: bad_bpms.json
+ channels 3-sigma clipped in the window of any cycle + channels without data in some cycle.

Groups / colours: NEG blue, POS red; one shade per value of --color-by (default xi), so a pattern with it shows.

    python scripts/rf_sweep/orbit_rf_sweep.py --table ../data/20250616/chroma_scan/timestamp_table.csv

Plots (figures/<date>/<case>/):
  orbit_vs_s_xi.png         closed orbit per cycle and the mean of all cycles (xi = --color-by)
  orbit_vs_s_per_xi.png     mean closed orbit per side and --color-by value
  orbit_diff_vs_xi.png/.csv change of the closed orbit with --color-by w.r.t. its lowest value, per side (+-1 sigma)
  rms_orbit_vs_s_xi.png     per BPM, rms of the samples in the window (noise / drift), per cycle
  x_vs_time.png, y_vs_time.png   whole cycle (until the beam is lost), per plane: mean over the ring; rms over the
                            ring of (1) the orbit around its ring mean, (2) x - x0 (each BPM minus its orbit before the
                            sweep), (3) x - x0 - D delta (D: model dispersion at the BPM, --line; delta from the radial
                            steering ramp of config/md_<date>.py); BCT
  x_vs_time_window.png, y_vs_time_window.png   the same, zoomed on the window before the sweep
Data (--write-mean): data/<date>/<case>/mean_orbit.csv (+ .json), the mean of all cycles (orbit-model2 input).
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
from bpm_core import data_treatment, io_data  # noqa: E402

SIDE_CMAP = {"NEG": "Blues", "POS": "Reds"}
SPS_RADIUS_M, GAMMA_TR = 1100.0, 17.95   # delta = dR / R * gamma_tr^2 (sps-offmom-scans dr_to_delta, LSA relation)
DEFAULT_LINE = Path(__file__).resolve().parents[5] / "code" / "sps-xsuite-model" / "orbit-model2" / "sps_inj_q20.json"
BPM_ALIASES = {"bph.41608": "bph.41607"}  # ALPS name -> lattice name
plt.rcParams.update({"font.family": "serif", "font.size": 15})


# ------------------------------------------------------------------ loading
def load(table, md_date, group):
    t = pd.read_csv(table)
    t = t[(t.beam_present.astype(str) == "True") & (t.crates_saved.astype(str) == "True")]
    cycles = []
    for _, r in t.iterrows():
        ts = io_data.local_timestamp_from_utc(r.timestamp)
        name = str(r["name"])
        if not all(io_data.bpms_path(md_date, group, name, ts, p).exists() for p in io_data.PLANES):
            print(f"   missing parquet: {name} {ts}")
            continue
        cycles.append(dict(row=r, side=name, cycle=ts,
                           H=io_data.load_bpms(md_date, group, name, ts, "H"),
                           V=io_data.load_bpms(md_date, group, name, ts, "V"),
                           bct=io_data.load_bct(md_date, group, name, ts)))
    return cycles


def binned(df, bin_ms):
    """[time bin x channel] matrix of position_mm; crates sample at slightly different times, so bin them."""
    b = (np.round(df.sample_time_ms / bin_ms) * bin_ms).rename("t_ms")
    return df.assign(t_ms=b).pivot_table(index="t_ms", columns="channel_name", values="position_mm", aggfunc="mean")


def exclusion(md_date, cycles, window, nsigma):
    bad = data_treatment.load_bad_bpms(md_date)
    out = dict(bad)
    for c in cycles:
        for p in io_data.PLANES:
            df = c[p][c[p].sample_time_ms.between(*window)]
            for ch in data_treatment.sigma_clipped_bpms(df, nsigma, exclude=bad):
                out.setdefault(ch, f"{nsigma:g} sigma {c['cycle']}")
            n = df.groupby("channel_name")["position_mm"].count()
            for ch in n.index[n == 0]:
                out.setdefault(ch, f"no data {c['cycle']}")
    return out


def model_dispersion(line_path, cache):
    """channel_name -> dx_m, dy_m of the model line at that BPM (4d twiss on momentum); cached in `cache`."""
    if cache.exists():
        return pd.read_csv(cache, index_col="channel_name")
    import xtrack as xt
    line = xt.load(str(line_path))
    tw = line.twiss4d()
    rows = []
    for ch in sorted(set(json.loads((io_data.ROOT / "bpm_positions.json").read_text()))):
        el = BPM_ALIASES.get(ch.rsplit(".", 1)[0].lower(), ch.rsplit(".", 1)[0].lower())
        if el in tw.name:
            rows.append(dict(channel_name=ch, element=el, dx_m=float(tw["dx", el]), dy_m=float(tw["dy", el])))
    df = pd.DataFrame(rows).set_index("channel_name")
    cache.parent.mkdir(parents=True, exist_ok=True)
    df.assign(line=str(line_path)).to_csv(cache)
    return df


# ------------------------------------------------------------------ colours
def colours(cycles, key):
    """{cycle: colour}, {(side, value): colour}: side colormap, one shade per value of `key`."""
    vals = sorted({c["row"][key] for c in cycles})
    shades = np.linspace(0.45, 0.95, len(vals)) if len(vals) > 1 else [0.75]
    by = {(s, v): plt.get_cmap(SIDE_CMAP.get(s, "Greys"))(sh) for s in SIDE_CMAP for v, sh in zip(vals, shades)}
    return {c["cycle"]: by[(c["side"], c["row"][key])] for c in cycles}, by, vals


def legend_handles(cycles, by, key):
    seen = sorted({(c["side"], c["row"][key]) for c in cycles})
    n = {k: sum((c["side"], c["row"][key]) == k for c in cycles) for k in seen}
    return [plt.Line2D([], [], color=by[k], lw=3, label=f"{k[0]}, {key} = {k[1]:g} ({n[k]})") for k in seen]


# ------------------------------------------------------------------ main
def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--table", required=True, type=Path)
    a.add_argument("--sweep-start-ms", type=float, help="default: RF_SWEEP_START_MS of config/md_<date>.py")
    a.add_argument("--window-start-ms", type=float, default=1315.0, help="cycle time; injection ~1015 ms")
    a.add_argument("--margin-ms", type=float, default=15.0, help="window ends this long before the sweep start")
    a.add_argument("--color-by", default="xi", help="table column: one shade per value")
    a.add_argument("--bin-ms", type=float, default=10.0)
    a.add_argument("--nsigma", type=float, default=3.0)
    a.add_argument("--min-intensity", type=float, default=0.05, help="time plots stop below this fraction of the BCT")
    a.add_argument("--line", default=str(DEFAULT_LINE), help="model line for the dispersion at the BPMs")
    a.add_argument("--write-mean", action="store_true", help="write data/<date>/<case>/mean_orbit.csv")
    args = a.parse_args()

    md_date, group = io_data.md_group_from_table(args.table)
    sweep = args.sweep_start_ms
    if sweep is None:
        cfg = importlib.import_module(f"config.md_{md_date}")
        sweep = float(cfg.RF_SWEEP_START_MS)
    window = (args.window_start_ms, sweep - args.margin_ms)
    fig_dir = io_data.FIGURES_ROOT / md_date / group
    fig_dir.mkdir(parents=True, exist_ok=True)

    cycles = load(args.table, md_date, group)
    excluded = exclusion(md_date, cycles, window, args.nsigma)
    key = args.color_by
    col, by, vals = colours(cycles, key)
    print(f"{md_date}/{group}: {len(cycles)} cycles, sweep start {sweep:g} ms, window {window[0]:g}-{window[1]:g} ms, "
          f"{len(excluded)} BPM channels excluded")

    # closed orbit per cycle (window mean) + per-BPM noise in the window
    rows = []
    for c in cycles:
        for p in io_data.PLANES:
            m = data_treatment.mean_orbit([c[p]], exclude=excluded, time_range_ms=window)
            rows.append(m.assign(plane=p, cycle=c["cycle"], side=c["side"], value=c["row"][key]))
    per_cycle = pd.concat(rows, ignore_index=True)
    mean = (per_cycle.groupby(["plane", "channel_name"])
            .agg(s_m=("s_m", "first"), mean_mm=("mean_mm", "mean"), std_cycles_mm=("mean_mm", "std"),
                 n_cycles=("mean_mm", "size"))
            .reset_index().sort_values(["plane", "s_m"], ignore_index=True))

    # ---------------- orbit vs s
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for c in cycles:
            o = per_cycle[(per_cycle.cycle == c["cycle"]) & (per_cycle.plane == p)]
            ax.plot(o.s_m, o.mean_mm, color=col[c["cycle"]], lw=1.5, alpha=0.9)
        o = mean[mean.plane == p]
        ax.plot(o.s_m, o.mean_mm, "o-", color="k", ms=3, lw=1.2, zorder=5)
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    h = legend_handles(cycles, by, key) + [plt.Line2D([], [], color="k", marker="o", ms=3,
                                                      label=f"mean of {len(cycles)} cycles")]
    axes[0].legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False, fontsize=12)
    axes[0].set_title(f"Closed orbit before the RF sweep ({window[0]:g}-{window[1]:g} ms)", pad=70)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(fig_dir / f"orbit_vs_s_{key}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---------------- per value of key: mean, and difference w.r.t. the lowest value
    g = (per_cycle.groupby(["side", "value", "plane", "channel_name"])
         .agg(s_m=("s_m", "first"), mean_mm=("mean_mm", "mean"), std_mm=("mean_mm", "std"), n=("mean_mm", "size"))
         .reset_index())
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for (side, v), o in g[g.plane == p].groupby(["side", "value"]):
            o = o.sort_values("s_m")
            ax.plot(o.s_m, o.mean_mm, color=by[(side, v)], lw=1.6, label=f"{side}, {key} = {v:g} ({int(o.n.max())})")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=12)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(fig_dir / "orbit_vs_s_per_xi.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    ref_v, diffs = vals[0], []
    sides = sorted({c["side"] for c in cycles})
    fig, axes = plt.subplots(2, len(sides), figsize=(11 * len(sides), 11), sharex=True, sharey="row", squeeze=False)
    for j, side in enumerate(sides):
        for i, (p, lab) in enumerate(zip("HV", (r"$\Delta$x [mm]", r"$\Delta$y [mm]"))):
            ax = axes[i, j]
            ref = g[(g.side == side) & (g.plane == p) & (g.value == ref_v)].set_index("channel_name")
            for v in vals[1:]:
                o = g[(g.side == side) & (g.plane == p) & (g.value == v)].set_index("channel_name")
                cmn = o.index.intersection(ref.index)
                d = o.mean_mm[cmn] - ref.mean_mm[cmn]
                err = np.sqrt(o.std_mm[cmn] ** 2 / o.n[cmn] + ref.std_mm[cmn] ** 2 / ref.n[cmn])
                k = np.argsort(o.s_m[cmn].values)
                s = o.s_m[cmn].values[k]
                ax.plot(s, d.values[k], "o-", ms=3, lw=1.2, color=by[(side, v)], label=f"{key} {v:g} $-$ {ref_v:g}")
                ax.fill_between(s, (d - err).values[k], (d + err).values[k], color=by[(side, v)], alpha=0.25)
                diffs.append(dict(side=side, plane=p, value=v, ref=ref_v, rms_diff_mm=float(np.sqrt((d ** 2).mean())),
                                  rms_err_mm=float(np.sqrt((err ** 2).mean())), n=int(o.n.max()), n_ref=int(ref.n.max())))
            ax.axhline(0, color="k", lw=0.8)
            ax.grid(alpha=0.3)
            ax.legend(frameon=False, fontsize=12)
            if j == 0:
                ax.set_ylabel(lab)
            if i == 0:
                ax.set_title(side)
            if i == 1:
                ax.set_xlabel("s [m]")
    fig.suptitle(f"Closed orbit before the RF sweep: change with {key} (band: $\\pm1\\sigma$ of the difference)")
    fig.tight_layout()
    fig.savefig(fig_dir / "orbit_diff_vs_xi.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(diffs).to_csv(fig_dir / "orbit_diff_vs_xi.csv", index=False)
    print(pd.DataFrame(diffs).round(3).to_string(index=False))

    # ---------------- rms of the samples in the window, per BPM
    fig, axes = plt.subplots(2, 1, figsize=(20, 10), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("rms x in window [mm]", "rms y in window [mm]")):
        for c in cycles:
            o = per_cycle[(per_cycle.cycle == c["cycle"]) & (per_cycle.plane == p)]
            ax.plot(o.s_m, o.rms_mm, color=col[c["cycle"]], lw=1.2)
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(handles=legend_handles(cycles, by, key), loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3,
                   frameon=False, fontsize=12)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(fig_dir / f"rms_orbit_vs_s_{key}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # ---------------- vs time: mean over the ring, three rms over the ring, BCT
    # per cycle, time bin t, BPM i (N BPMs), d_i(t) = x_i(t) - x0_i:
    #   rms_normal = sqrt(1/N sum (x_i - mean_i x_i)^2)       spread of the measured orbit around its ring mean
    #   rms_x0     = sqrt(1/N sum d_i^2)                       movement from the orbit before the sweep
    #   rms_disp   = sqrt(1/N sum (d_i - D_i delta(t))^2)      what is left after the (model) linear dispersion
    # D_i: model dispersion at the BPM (--line, 4d twiss on momentum); delta(t) from the radial steering:
    # dR(t) linear from 0 at RF_SWEEP_START_MS to +-RF_DR_END_MM at RF_SWEEP_END_MS (config), delta = dR/R gtr^2.
    disp = model_dispersion(Path(args.line), fig_dir / "tables" / "model_dispersion.csv")
    cfg = importlib.import_module(f"config.md_{md_date}")
    t_rf_end, dr_end = float(cfg.RF_SWEEP_END_MS), float(cfg.RF_DR_END_MM)

    def delta(t, side):
        dr = np.sign({"POS": 1, "NEG": -1}[side]) * dr_end * np.clip((t - sweep) / (t_rf_end - sweep), 0, 1)
        return dr * 1e-3 / SPS_RADIUS_M * GAMMA_TR ** 2

    series = {}
    for c in cycles:
        bct = c["bct"].sort_values("sample_time_ms")
        i0 = bct[bct.sample_time_ms.between(*window)].intensity.median()
        lost = bct[(bct.sample_time_ms > sweep) & (bct.intensity < args.min_intensity * i0)].sample_time_ms
        t_end = lost.iloc[0] if len(lost) else bct.sample_time_ms.max()
        s = dict(bct=bct.assign(rel=bct.intensity / i0), t_end=t_end)
        for p in io_data.PLANES:
            m = binned(c[p][~c[p].channel_name.isin(excluded)], args.bin_ms)
            m = m[m.index <= t_end]
            x0 = per_cycle[(per_cycle.cycle == c["cycle"]) & (per_cycle.plane == p)].set_index("channel_name").mean_mm
            cols = m.columns.intersection(x0.index)
            dev = m[cols] - x0[cols]
            d_mod = disp["dx_m" if p == "H" else "dy_m"].reindex(cols)
            fit = np.outer(delta(dev.index.to_numpy(), c["side"]), d_mod.fillna(0).to_numpy()) * 1e3  # mm
            res = (dev - fit)[cols[d_mod.notna().to_numpy()]]
            ok = m[cols].notna().sum(axis=1) >= 0.8 * len(cols)
            s[p] = pd.DataFrame(dict(mean=m[cols].mean(axis=1), rms_normal=m[cols].std(axis=1, ddof=0),
                                     rms_x0=np.sqrt((dev ** 2).mean(axis=1)),
                                     rms_disp=np.sqrt((res ** 2).mean(axis=1))))[ok]
        series[c["cycle"]] = s

    for p, v in (("H", "x"), ("V", "y")):
        for name, xlim in ((f"{v}_vs_time.png", None), (f"{v}_vs_time_window.png", (1000, sweep + 150))):
            fig, axes = plt.subplots(5, 1, figsize=(16, 20), sharex=True)
            labels = (f"Mean {v} [mm]", f"RMS of {v}\n(around ring mean) [mm]", f"RMS of {v} $-$ {v}$_0$ [mm]",
                      f"RMS of {v} $-$ {v}$_0$ $-$ D$\\delta$\n(dispersion removed) [mm]", "BCT / before sweep")
            for c in cycles:
                s, cc = series[c["cycle"]], col[c["cycle"]]
                d = s[p] if xlim is None else s[p][(s[p].index >= xlim[0]) & (s[p].index <= xlim[1])]
                for ax, q in zip(axes[:4], ("mean", "rms_normal", "rms_x0", "rms_disp")):
                    ax.plot(d.index / 1e3, d[q], color=cc, lw=1.3)
                b = s["bct"] if xlim is None else s["bct"][s["bct"].sample_time_ms.between(*xlim)]
                axes[4].plot(b.sample_time_ms / 1e3, b.rel, color=cc, lw=1.3)
            for ax, lab in zip(axes, labels):
                ax.set_ylabel(lab)
                ax.grid(alpha=0.3)
                ax.axvspan(window[0] / 1e3, window[1] / 1e3, color="0.85", zorder=0)
                ax.axvline(sweep / 1e3, color="k", ls=":", lw=1.2)
            axes[0].legend(handles=legend_handles(cycles, by, key) + [
                plt.Line2D([], [], color="k", ls=":", label=f"sweep start {sweep:g} ms"),
                plt.Rectangle((0, 0), 1, 1, color="0.85", label="closed-orbit window")],
                loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=12)
            axes[-1].set_xlabel("Time in cycle [s]")
            if xlim:
                axes[-1].set_xlim(xlim[0] / 1e3, xlim[1] / 1e3)
            fig.tight_layout()
            fig.savefig(fig_dir / name, dpi=150, bbox_inches="tight")
            plt.close(fig)

    if args.write_mean:
        out = io_data.DATA_ROOT / md_date / group
        mean.to_csv(out / "mean_orbit.csv", index=False)
        (out / "mean_orbit.json").write_text(json.dumps(dict(
            script="bpm_framework/scripts/rf_sweep/orbit_rf_sweep.py", table=str(args.table),
            cycles=[c["cycle"] for c in cycles], sides=sorted({c["side"] for c in cycles}),
            window_ms=list(window), sweep_start_ms=sweep,
            method="per cycle and BPM: mean over the window before the RF sweep; mean of all cycles (equal weight)",
            excluded_bpms=excluded), indent=1))
        print(f"wrote {out / 'mean_orbit.csv'}")
    print(f"plots in {fig_dir}")


if __name__ == "__main__":
    main()
