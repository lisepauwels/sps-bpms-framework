"""
Tunes from the BBQ during an RF sweep (momentum-acceptance cycles): the normal tunes Qx, Qy vs delta, the other lines
(near resonances: incoherent tunes, the other plane's line), 2Qx - Qy and the losses. One figure per --group-by value
(xi). Specific to RF-sweep cycles (delta(t) from the radial steering, NEG/POS sides).

The shots with the same side and xi are repetitions; a time window plays the role of a delta step.
  1. harmonics: per shot, windows of --window-turns turns every --interval-ms, from --t-start-ms to the beam loss (BCT
     below --min-intensity of its value before the sweep): nafflib.harmonics (--num-harmonics, Hann order 2);
  2. tunes before the sweep: signal band-passed around the target tunes --q0 (+- --start-band), strongest line,
     clustered over all shots (bbq_core.closest_cluster_dbscan_1d);
  3. model tunes vs delta: the SPS line with a non-linear field-error model (sps-xsuite-model/fit_errors/
     nonlinear_error_models.json, --error-model; md_20260526 = SFTPRO, as in 2025), Q(delta) from 4d twiss. Its tunes
     and linear chromaticity are adapted to the measurement, the non-linear part is the error model's: start with the
     tunes of step 2 and the LSA chromaticity (xi_x = the group value, --xi-y); then, twice, (measured - model) is fitted
     with a + b delta and Q0 += a, Q' += b, using Qx (central branch where there are bands, else the normal tune) only
     for |delta| > --qx-exclude (no reliable Qx line near 0) and Qy everywhere; the tracking is redone with the model;
  4. normal tunes: per window the candidates are the harmonics within --window of the expected tune shifted by the
     offset (measured - expected) of the last windows; clustered over the shots (closest_cluster_dbscan_1d). Qx is
     walked backwards from the last windows before the loss (the line is clearest there), Qy forwards from the start.
     No line in the window -> no point (no jump to another line);
  5. Qx bands: per window the --other-peaks strongest harmonics of every shot within --band-halfwidth of Qx (the
     measured normal Qx, else the expected one), clustered (gap --eps); clusters seen in at least --other-min-frac of the
     shots. In H all of them (the normal Qx is one of them), in V those that are not the normal Qy: the Qx bands appear
     in V with coupling. Before all tracking, fixed lines (not tunes: at the same frequency in many windows on both
     sides, below --fixed-max) are removed (tables/fixed_lines.csv);
  coupling: amplitude of the Qx line (central branch) in the V spectrum / that of the normal Qy, median over the shots;
  2Qx - Qy (NEG): per Qx branch (lowest / central / highest), for |delta| < --qx-exclude from the model Qx plus the
     measured offset of the branch; green band from the first to the last branch crossing, dashed line: central;
  6. delta(t) from the radial steering of config/md_<date>.py (0 -> +-RF_DR_END_MM between RF_SWEEP_START_MS and
     RF_SWEEP_END_MS, delta = dR / 1100 m * 17.95^2): provisional, to be replaced by delta from the BPMs.

    python rf_sweep/rf_sweep_tunes.py --table ../data/20250616/chroma_scan/timestamp_table.csv --q0 0.13 0.18 --xi-y 0.355

--q0: target tunes, --xi-y: QPV in LSA (data/<date>/<group>/lsa_tunes/target and value).
Outputs in figures/<date>/<group>/bbq/rf_sweep/:
  tunes_<g>.png        per xi, vs delta: Qx, Qy (every identified line the same size, colour = NAFF amplitude; faint:
                       the per-shot harmonics near the lines), the adapted model, 2Qx - Qy on NEG (central branch,
                       lowest..highest branch band), coupling ratio (Qx line in V / Qy line in V), BCT (median per side);
                       green: 2Qx - Qy = 0 reached by the Qx branches (band; dashed: central branch; the lowest / highest
                       branch counts once below --cross-tol), Qx = 1/4 (POS, orange), Qy = 1/3 (POS, green)
  tunes_<g>_main.png   the same without the per-shot harmonics; normal tune large (black edge), Qx bands small dots
  tune_diagram_<g>_main.png  per xi, both sweeps (NEG circles, POS triangles): every identified Qx line (normal Qx,
                       bands) with every identified V line (normal Qy, Qx bands seen in V) of the same window, colour =
                       the weaker of the two amplitudes; the adapted model over the measured delta range, coloured by the
                       beam left (BCT); resonance lines to 4th order (TuneDiagram, sps-momentum-acceptance)
  tune_diagram_<g>.png the same + a faint map of the per-shot harmonic pairs near the lines (strongest pair per cell)
  tables/              harmonics.parquet (+ .json: settings; reused when they are the same; not tracked),
                       normal_tunes.csv, qx_bands.csv, qx_branches.csv, fixed_lines.csv, model_tunes_*.csv (cache),
                       model_adapted.csv (Q0, xi of the adapted model), resonance_crossings.csv, tune_diagram_<g>.csv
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
import nafflib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from mpl_toolkits.axes_grid1 import make_axes_locatable  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bbq_core as B  # noqa: E402

TUNE_DIAGRAM = B.ROOT.parents[2] / "code" / "sps-momentum-acceptance" / "helper_functions" / "tune_diagram_helpers"
sys.path.insert(0, str(TUNE_DIAGRAM))
from tune_diagram import TuneDiagram  # noqa: E402  (resonance lines, sps-momentum-acceptance)

SPS_RADIUS_M, GAMMA_TR, Q_INT = 1100.0, 17.95, 20.0
XSUITE_MODEL = B.ROOT.parents[2] / "code" / "sps-xsuite-model"
LINE = XSUITE_MODEL / "sps_with_aperture_inj_q20_beam_sagitta4.json"
ERROR_MODELS = XSUITE_MODEL / "fit_errors" / "nonlinear_error_models.json"
FAMILIES = {"mba": ("RBend", "mba.*", ("b3", "b5")), "mbb": ("RBend", "mbb.*", ("b3", "b5")),
            "qf": ("Quadrupole", "qf.*", ("b4", "b6")), "qd": ("Quadrupole", "qd.*", ("b4", "b6"))}
KNL_INDEX = {"b3": 2, "b4": 3, "b5": 4, "b6": 5}
CLUSTER = {"H": dict(min_points=2, majority_fraction=0.85), "V": dict(min_points=1, majority_fraction=0.95)}
SIDE_COL = {"NEG": "tab:blue", "POS": "tab:red"}
SIDE_MARKER, SIDE_MARKER_NAME = {"NEG": "o", "POS": "^"}, {"NEG": "circles", "POS": "triangles"}
AMP_CMAP = "viridis"


# ------------------------------------------------------------------ harmonics
def bandpass(seg, lo, hi):
    """Zero the FFT bins outside (lo, hi) (coupling_analysis/BBQ_cont_saved_data.ipynb)."""
    spec = np.fft.rfft(seg)
    freqs = np.fft.rfftfreq(len(seg))
    spec[(freqs < lo) | (freqs > hi)] = 0
    return np.fft.irfft(spec, n=len(seg))


def harmonics_of_shot(acq, t_start, t_end, sweep_ms, args):
    rows = []
    starts, t_ms = acq.windows(args.window_turns, args.interval_ms, (t_start, t_end))
    for s, t in zip(starts, t_ms):
        tb = round(float(t) / args.interval_ms) * args.interval_ms
        for p, q0 in zip("HV", args.q0):
            seg = acq.raw[p][s:s + args.window_turns]
            seg = seg - seg.mean()
            amp, freq = nafflib.harmonics(seg, num_harmonics=args.num_harmonics, window_order=2, window_type="hann")
            rows += [dict(t_ms=tb, plane=p, freq=float(f), amp=float(x), start=False) for f, x in zip(freq, np.abs(amp))]
            if t <= sweep_ms:
                lo, hi = q0 - args.start_band, q0 + args.start_band
                amp, freq = nafflib.harmonics(bandpass(seg, lo, hi), num_harmonics=3, window_order=2, window_type="hann")
                rows += [dict(t_ms=tb, plane=p, freq=float(f), amp=float(x), start=True)
                         for f, x in zip(freq, np.abs(amp)) if lo < f < hi]
    return rows


def starting_tune(start, q0, eps, plane):
    best = start.sort_values("amp").groupby(["cycle", "t_ms"]).tail(1)
    m = B.closest_cluster_dbscan_1d(best.freq.to_numpy(), np.ones(len(best), bool), q0, eps, **CLUSTER[plane])
    return float(best.freq[m].mean())


# ------------------------------------------------------------------ expected tunes (xsuite + error model)
def expected_tunes(params, model_name, deltas, cache):
    """params: {group: (qx0, qy0, xi_x, xi_y)}: fractional tunes and normalised linear chromaticity matched in the model"""
    key = dict(params={str(g): [round(float(x), 5) for x in v] for g, v in params.items()}, model=model_name,
               deltas=[float(deltas.min()), float(deltas.max()), len(deltas)])
    if cache.exists() and json.loads(cache.with_suffix(".json").read_text()) == key:
        return pd.read_csv(cache)
    import xtrack as xt
    line = xt.load(str(LINE))
    env = line.env
    model = json.loads(ERROR_MODELS.read_text())["models"][model_name]
    tte = env.elements.get_table()
    for fam, (etype, pattern, orders) in FAMILIES.items():
        names = tte.rows[tte.element_type == etype].rows[pattern].name
        for bn in orders:
            env[f"{bn}_{fam}"] = model[fam][bn]
            for nn in names:
                env[nn].knl[KNL_INDEX[bn]] = f"{bn}_{fam}"
    rows = []
    for xi, (qx0, qy0, xix, xiy) in params.items():
        line.match(method="4d", verbose=False,
                   vary=[xt.VaryList(["kqf", "kqd"], step=1e-8), xt.VaryList(["qph_setvalue", "qpv_setvalue"], step=1e-4)],
                   targets=[xt.TargetSet(qx=Q_INT + qx0, qy=Q_INT + qy0, tol=1e-6),
                            xt.TargetSet(dqx=xix * (Q_INT + qx0), dqy=xiy * (Q_INT + qy0), tol=1e-3)])
        tw0 = line.twiss4d()
        for side in (deltas[deltas < 0][::-1], deltas[deltas >= 0]):    # outwards from 0, previous orbit as guess
            co = tw0.particle_on_co
            for d in side:
                try:
                    tw = line.twiss4d(delta0=float(d), co_guess=co, chrom=False)   # tunes only: 2.4x faster
                    co = tw.particle_on_co
                    rows.append(dict(group=xi, delta=float(d), qx=float(tw.qx) % 1, qy=float(tw.qy) % 1))
                except Exception:
                    pass
        print(f"   model, group {xi:g}: Q {qx0:.4f}/{qy0:.4f}, xi {xix:.3f}/{xiy:.3f}", flush=True)
    df = pd.DataFrame(rows).sort_values(["group", "delta"])
    df.to_csv(cache, index=False)
    cache.with_suffix(".json").write_text(json.dumps(key))
    return df


# ------------------------------------------------------------------ normal tune, other lines
def follow(harm, expect, q_ref, args, plane, backward):
    """normal tune: harmonics within --window of expect(t) + offset; offset = median (measured - expected) of the last
    --offset-windows found; no line -> no point."""
    pts, offsets = [], [q_ref]
    for t, win in sorted(harm.groupby("t_ms"), key=lambda x: x[0], reverse=backward):
        centre = expect(t) + np.median(offsets[-args.offset_windows:])
        cand = win[(win.freq - centre).abs() < args.window]
        cand = cand.sort_values("amp").groupby("cycle").tail(1).reset_index(drop=True)
        if len(cand) < max(1, args.min_shots_frac * win.cycle.nunique()):
            continue
        m = B.closest_cluster_dbscan_1d(cand.freq.to_numpy(), np.ones(len(cand), bool), centre, args.eps, **CLUSTER[plane])
        q = float(cand.freq[m].mean())
        offsets.append(q - expect(t))
        pts.append(dict(t_ms=t, q=q, n=int(m.sum()), amp=float(cand.amp[m].median())))
    return pd.DataFrame(pts).sort_values("t_ms") if pts else pd.DataFrame(columns=["t_ms", "q", "n", "amp"])


def qx_bands(harm, qx_centre, exclude, args):
    """clusters of the strongest harmonics within --band-halfwidth of qx_centre(t), seen in >= --other-min-frac of the
    shots; those within --window of exclude(t) (the normal Qy in V) left out"""
    out = []
    for t, win in harm.groupby("t_ms"):
        n_shots = win.cycle.nunique()
        c = qx_centre(t)
        w = win[(win.freq - c).abs() < args.band_halfwidth]
        w = w.sort_values("amp").groupby("cycle").tail(args.other_peaks)
        v = w.sort_values("freq")
        if v.empty:
            continue
        groups = np.split(v, np.where(np.diff(v.freq.to_numpy()) > args.eps)[0] + 1)
        for g in groups:
            if g.cycle.nunique() < args.other_min_frac * n_shots:
                continue
            q = float(g.freq.mean())
            if exclude is not None and abs(q - exclude(t)) < args.window:
                continue
            out.append(dict(t_ms=t, q=q, n_shots=int(g.cycle.nunique()), amp=float(g.amp.median())))
    return pd.DataFrame(out)


def fixed_lines(harm, sweep_ms, args):
    """Lines that are not tunes: frequencies (bins of 0.001, below --fixed-max) that stand out (occupancy - running
    median of 11 bins > --fixed-prominence) among the windows of the sweep on BOTH sides (the tunes go opposite ways on
    NEG and POS, a line at the same place on both is fixed). {plane: array of frequencies}"""
    out = {}
    h = harm[harm.t_ms > sweep_ms + 200]
    for p in "HV":
        prom = []
        for side in ("NEG", "POS"):
            hp = h[(h.plane == p) & (h.side == side)]
            nwin = max(hp.groupby(["cycle", "t_ms"]).ngroups, 1)
            b = (hp.freq / 1e-3).round().astype(int)
            o = hp.assign(b=b).drop_duplicates(["cycle", "t_ms", "b"]).groupby("b").size() / nwin
            o = o.reindex(range(0, 501), fill_value=0.0)
            prom.append(o - o.rolling(11, center=True, min_periods=1).median())
        k = [i for i in range(501) if prom[0][i] > args.fixed_prominence and prom[1][i] > args.fixed_prominence
             and i * 1e-3 < args.fixed_max]
        out[p] = np.array(k) * 1e-3
    return out


def branches(normal, others, args):
    """Qx branches per group, side and window (|delta| > --qx-exclude): the normal Qx and the Qx bands (H) within
    --branch-halfwidth of it, merged within --eps; lo / central (median) / hi, 5-window running median"""
    rows = []
    for (g, side), n in normal[normal.plane == "H"].groupby(["group", "side"]):
        ob = others[(others.group == g) & (others.side == side) & (others.plane == "H")] if len(others) else others
        for r in n.itertuples():
            if abs(r.delta) <= args.qx_exclude:
                continue
            q = [r.q] + (list(ob.q[(ob.t_ms == r.t_ms) & ((ob.q - r.q).abs() < args.branch_halfwidth)]) if len(ob) else [])
            q = np.sort(q)
            q = q[np.r_[True, np.diff(q) > args.eps]]
            rows.append(dict(group=g, side=side, t_ms=r.t_ms, delta=r.delta, n=len(q), lo=q.min(), central=np.median(q),
                             hi=q.max()))
    b = pd.DataFrame(rows).sort_values(["group", "side", "t_ms"])
    for c in ("lo", "central", "hi"):
        b[c] = b.groupby(["group", "side"])[c].transform(lambda x: x.rolling(5, center=True, min_periods=1).median())
    return b


def adjust(params, exp, normal, br, args):
    """Q0 += a, Q' += b from a linear fit of (measured - model) vs delta; Qx: central branch, else the normal tune,
    for |delta| > --qx-exclude; Qy: the normal tune"""
    new = {}
    for g, (qx0, qy0, xix, xiy) in params.items():
        e = exp[exp.group == g].dropna()
        nx = normal[(normal.group == g) & (normal.plane == "H") & (normal.delta.abs() > args.qx_exclude)]
        bx = br[br.group == g].set_index(["side", "t_ms"]).central
        qx = [bx.get((r.side, r.t_ms), r.q) for r in nx.itertuples()]
        ny = normal[(normal.group == g) & (normal.plane == "V")]
        out = []
        for d, q, col, q0, xi in ((nx.delta, qx, "qx", qx0, xix), (ny.delta, ny.q, "qy", qy0, xiy)):
            res = np.asarray(q) - np.interp(d, e.delta, e[col])
            b_, a_ = np.polyfit(d, res, 1)
            q0n = q0 + a_
            out += [q0n, (xi * (Q_INT + q0) + b_) / (Q_INT + q0n)]
        new[g] = (out[0], out[2], out[1], out[3])
    return new


# ------------------------------------------------------------------ main
def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--table", required=True, type=Path)
    a.add_argument("--group-by", default="xi", help="table column = horizontal chromaticity of the shots")
    a.add_argument("--q0", nargs=2, type=float, required=True, help="target fractional tunes Qx Qy (LSA)")
    a.add_argument("--xi-y", type=float, required=True, help="vertical normalised chromaticity (LSA QPV)")
    a.add_argument("--error-model", default="md_20260526", help="entry of nonlinear_error_models.json (SFTPRO)")
    a.add_argument("--model-step", type=float, default=5e-4, help="delta step of the model scan")
    a.add_argument("--model-until", type=float, default=0.02, help="model drawn until this fraction of beam is left")
    a.add_argument("--map-cell", type=float, default=0.001, help="tune diagram: cell size of the per-shot map")
    a.add_argument("--near-halfwidth", type=float, default=0.015,
                   help="grey background: per-shot harmonics within this of an identified line")
    a.add_argument("--qx-exclude", type=float, default=2e-3, help="no Qx for |delta| below this (model fit, branches)")
    a.add_argument("--branch-halfwidth", type=float, default=0.02, help="Qx branches: within this of the normal Qx")
    a.add_argument("--fixed-prominence", type=float, default=0.1, help="fixed lines: occupancy above the neighbours")
    a.add_argument("--fixed-max", type=float, default=0.15, help="fixed lines: only below this frequency")
    a.add_argument("--fixed-tol", type=float, default=0.0015, help="harmonics within this of a fixed line removed")
    a.add_argument("--cross-tol", type=float, default=0.002,
                   help="2Qx - Qy band: a Qx branch counts as reaching the resonance once 2Qx - Qy < this "
                        "(resolution of the lines, ~ the clustering width); the central-branch line stays at 0")
    a.add_argument("--line-tol", type=float, default=0.004, help="coupling: line amplitude within this of the tune")
    a.add_argument("--start-band", type=float, default=0.03)
    a.add_argument("--t-start-ms", type=float, default=1315.0)
    a.add_argument("--window-turns", type=int, default=2048)
    a.add_argument("--interval-ms", type=float, default=25.0)
    a.add_argument("--num-harmonics", type=int, default=50)
    a.add_argument("--min-intensity", type=float, default=0.2)
    a.add_argument("--window", type=float, default=0.005, help="normal tune: +- this around the expected tune")
    a.add_argument("--offset-windows", type=int, default=8)
    a.add_argument("--min-shots-frac", type=float, default=0.5, help="normal tune: line in at least this many shots")
    a.add_argument("--eps", type=float, default=0.002)
    a.add_argument("--other-peaks", type=int, default=6)
    a.add_argument("--band-halfwidth", type=float, default=0.03, help="Qx bands: within this of Qx")
    a.add_argument("--other-min-frac", type=float, default=0.75)
    args = a.parse_args()

    md_date, group, t = B.shots(args.table)
    cfg = importlib.import_module(f"config.md_{md_date}")
    sweep, sweep_end, dr_end = cfg.RF_SWEEP_START_MS, cfg.RF_SWEEP_END_MS, cfg.RF_DR_END_MM

    def delta_of_t(tt, side):
        s = 1 if side == "POS" else -1
        return s * dr_end * np.clip((np.asarray(tt, float) - sweep) / (sweep_end - sweep), 0, 1) * 1e-3 / SPS_RADIUS_M * GAMMA_TR ** 2

    out = B.FIGURES_ROOT / md_date / group / "bbq" / "rf_sweep"
    (out / "tables").mkdir(parents=True, exist_ok=True)

    # harmonics: computed once and reused while the settings that produce them are the same (the slow part)
    hkey = dict(window_turns=args.window_turns, interval_ms=args.interval_ms, num_harmonics=args.num_harmonics,
                t_start_ms=args.t_start_ms, min_intensity=args.min_intensity, q0=args.q0, start_band=args.start_band,
                sweep=[sweep, sweep_end, dr_end], group_by=args.group_by, cycles=sorted(t.local_ts))
    hcache = out / "tables" / "harmonics.parquet"
    cached = hcache.exists() and hcache.with_suffix(".json").exists() and \
        json.loads(hcache.with_suffix(".json").read_text()) == json.loads(json.dumps(hkey))
    rows, bcts = [], []
    for _, r in t.iterrows():
        path = B.bbq_path(md_date, group, str(r["name"]), r.local_ts)
        if not path.exists():
            print(f"[{r['name']} {r.local_ts}] no BBQ data: fetch_bbq.py")
            continue
        acq = B.Acquisition(path)
        bct = B.io_data.load_bct(md_date, group, str(r["name"]), r.local_ts).sort_values("sample_time_ms")
        i0 = bct[bct.sample_time_ms.between(args.t_start_ms, sweep)].intensity.median()
        lost = bct[(bct.sample_time_ms > sweep) & (bct.intensity < args.min_intensity * i0)].sample_time_ms
        t_end = float(lost.iloc[0]) if len(lost) else acq.time_of_turn(acq.n_turns - 1)
        if not cached:
            rows += [dict(h, side=str(r["name"]), group=r[args.group_by], cycle=r.local_ts)
                     for h in harmonics_of_shot(acq, args.t_start_ms, t_end, sweep, args)]
        bcts.append(bct.assign(rel=bct.intensity / i0, side=str(r["name"]), group=r[args.group_by], cycle=r.local_ts))
    if cached:
        harm = pd.read_parquet(hcache)
        print(f"harmonics from {hcache.name} (same settings)")
    else:
        harm = pd.DataFrame(rows)
        harm["delta"] = [float(delta_of_t(tt, s)) for tt, s in zip(harm.t_ms, harm.side)]
        harm.to_parquet(hcache)
        hcache.with_suffix(".json").write_text(json.dumps(hkey))
    bct_all = pd.concat(bcts, ignore_index=True)
    bct_all["delta"] = [float(delta_of_t(tt, s)) for tt, s in zip(bct_all.sample_time_ms, bct_all.side)]

    q_start = {p: starting_tune(harm[harm.start & (harm.plane == p)], q0, args.eps, p) for p, q0 in zip("HV", args.q0)}
    print(f"target {args.q0}; measured before the sweep: Qx {q_start['H']:.4f}, Qy {q_start['V']:.4f}")
    harm = harm[~harm.start]
    fixed = fixed_lines(harm, sweep, args)
    near = np.zeros(len(harm), bool)
    for p, fl in fixed.items():
        m = (harm.plane == p).to_numpy()
        if len(fl):
            near[m] = (np.abs(harm.freq.to_numpy()[m][:, None] - fl[None, :]) < args.fixed_tol).any(axis=1)
    harm = harm[~near]
    pd.DataFrame([dict(plane=p, freq=f) for p, fl in fixed.items() for f in fl]).to_csv(out / "tables" / "fixed_lines.csv",
                                                                                      index=False)
    print("fixed lines removed: " + "; ".join(f"{p}: {', '.join(f'{f:.3f}' for f in fl)}" for p, fl in fixed.items()))
    harm_by_key = {k: v for k, v in harm.groupby(["group", "side", "plane", "t_ms"])}
    groups = sorted(harm.group.unique())
    def track_all(exp):
        normal, others = [], []
        for (g, side), hs in harm.groupby(["group", "side"]):
            e = exp[exp.group == g].dropna()
            found = {}
            for p in "HV":
                hh = hs[hs.plane == p]
                col = "qx" if p == "H" else "qy"

                def expect(tt, side=side, e=e, col=col):
                    return float(np.interp(float(delta_of_t(tt, side)), e.delta, e[col]))
                backward = p == "H"
                if backward:   # start offset from the last windows: dominant line near the expected tune
                    last = hh[hh.t_ms >= hh.t_ms.max() - 3 * args.interval_ms]
                    ce = expect(last.t_ms.max())
                    near = last[(last.freq - ce).abs() < 0.03].sort_values("amp").groupby(["cycle", "t_ms"]).tail(1)
                    q_ref = float(near.freq.median() - ce) if len(near) else 0.0
                else:
                    q_ref = q_start[p] - expect(args.t_start_ms)
                nt = follow(hh, expect, q_ref, args, p, backward)
                found[p] = (nt, expect)
                normal.append(nt.assign(group=g, side=side, plane=p, delta=delta_of_t(nt.t_ms, side) if len(nt) else []))
                print(f"   xi {g:g} {side} {'Qx' if p == 'H' else 'Qy'}: {len(nt)}/{hh.t_ms.nunique()} windows with the "
                      f"normal line", flush=True)
            nqx, exp_x = found["H"]
            nqy, exp_y = found["V"]
            mqx = nqx.set_index("t_ms").q
            mqy = nqy.set_index("t_ms").q

            def qx_centre(tt, mqx=mqx, exp_x=exp_x):
                return float(mqx[tt]) if tt in mqx.index else exp_x(tt)

            def qy_normal(tt, mqy=mqy, exp_y=exp_y):
                return float(mqy[tt]) if tt in mqy.index else exp_y(tt)
            for p, excl in (("H", None), ("V", qy_normal)):
                ol = qx_bands(hs[hs.plane == p], qx_centre, excl, args)
                if len(ol):
                    others.append(ol.assign(group=g, side=side, plane=p, delta=delta_of_t(ol.t_ms, side)))
        return pd.concat(normal, ignore_index=True), (pd.concat(others, ignore_index=True) if others else pd.DataFrame())

    # model over the delta range with beam: until the median BCT of a side drops below --model-until
    d_lo, d_hi = harm.delta.min() - 5e-4, harm.delta.max() + 5e-4
    for side in ("NEG", "POS"):
        bs = bct_all[(bct_all.side == side) & (bct_all.sample_time_ms > sweep)]
        bs = bs.assign(db=(bs.delta / 1e-4).round()).groupby("db").agg(d=("delta", "mean"), r=("rel", "median"))
        gone = bs[bs.r < args.model_until].d
        if len(gone):
            d_end = gone.max() if side == "NEG" else gone.min()
            d_lo, d_hi = (min(d_lo, d_end), d_hi) if side == "NEG" else (d_lo, max(d_hi, d_end))
    deltas = np.round(np.arange(np.floor(d_lo / 5e-4) * 5e-4, d_hi + 1e-9, args.model_step), 6)
    # model adapted to the measurement: LSA start, then twice (track, fit Q0 and Q', recompute the model)
    params = {g: (q_start["H"], q_start["V"], float(g), args.xi_y) for g in groups}
    exp = expected_tunes(params, args.error_model, deltas, out / "tables" / "model_tunes_start.csv")
    for it in (1, 2):
        normal, others = track_all(exp)
        br = branches(normal, others, args)
        params = adjust(params, exp, normal, br, args)
        exp = expected_tunes(params, args.error_model, deltas, out / "tables" / f"model_tunes_{it}.csv")
    pd.DataFrame([dict(group=g, qx0=v[0], qy0=v[1], xi_x=v[2], xi_y=v[3], xi_x_lsa=float(g), xi_y_lsa=args.xi_y)
                  for g, v in params.items()]).to_csv(out / "tables" / "model_adapted.csv", index=False)
    for g, v in params.items():
        print(f"   adapted model, group {g:g}: Q {v[0]:.4f}/{v[1]:.4f}, xi {v[2]:.3f}/{v[3]:.3f} (LSA xi {float(g):g}/{args.xi_y:g})")
    br.to_csv(out / "tables" / "qx_branches.csv", index=False)
    # grey background: per-shot harmonics within --near-halfwidth of an identified line (normal tunes, bands)
    lines_id = pd.concat([normal[["group", "side", "plane", "t_ms", "q"]],
                          others[["group", "side", "plane", "t_ms", "q"]] if len(others) else None], ignore_index=True)
    near_rows = []
    for key, ld in lines_id.groupby(["group", "side", "plane", "t_ms"]):
        hh = harm_by_key.get(key)
        if hh is not None:
            d = np.abs(hh.freq.to_numpy()[:, None] - ld.q.to_numpy()[None, :]).min(axis=1)
            near_rows.append(hh[d < args.near_halfwidth])
    near = pd.concat(near_rows, ignore_index=True) if near_rows else harm.iloc[:0]
    normal.to_csv(out / "tables" / "normal_tunes.csv", index=False)
    others.to_csv(out / "tables" / "qx_bands.csv", index=False)

    # ---------------- one figure per xi, vs delta
    # resonance lines from the MEASURED normal tunes: NEG 2Qx - Qy = 0 (green); POS Qx = 1/4 (orange), Qy = 1/3 (green)
    def first_crossing(d, f, level):
        """delta where f (sorted outwards from delta = 0) first crosses level, after a 5-point running median"""
        f = pd.Series(np.asarray(f, float)).rolling(5, center=True, min_periods=1).median().to_numpy() - level
        k = np.flatnonzero(np.sign(f[1:]) != np.sign(f[:-1]))
        return float(np.interp(0, sorted([f[k[0]], f[k[0] + 1]]),
                               [d[k[0]], d[k[0] + 1]][:: 1 if f[k[0] + 1] > f[k[0]] else -1])) if len(k) else None

    res_rows = []
    for g in groups:
        e = exp[exp.group == g]
        n, o = normal[normal.group == g], others[others.group == g] if len(others) else others
        d_lo, d_hi = n.delta.min() - 2.5e-4, n.delta.max() + 2.5e-4
        e = e[(e.delta >= d_lo) & (e.delta <= d_hi)]
        lines = []   # (delta, colour, label)
        # NEG: 2Qx - Qy with the Qx branches (central: curve; lo / hi: band), Qy the normal tune
        bn = br[(br.group == g) & (br.side == "NEG")].set_index("t_ms")
        qy = n[(n.plane == "V") & (n.side == "NEG")].set_index("t_ms").q
        tt = bn.index.intersection(qy.index)
        tt = tt[np.argsort(-np.asarray(delta_of_t(tt, "NEG")), kind="stable")]   # outwards from delta = 0
        neg_d = np.asarray(delta_of_t(tt, "NEG"))
        f_c, f_lo, f_hi = ((2 * bn.loc[tt, k] - qy[tt]).to_numpy() for k in ("central", "lo", "hi"))
        # |delta| < --qx-exclude (no reliable Qx): model Qx + the offset of each branch just outside, Qy measured
        en_all = exp[(exp.group == g)].dropna()
        ext_d = np.sort(en_all.delta[(en_all.delta <= 0) & (en_all.delta > -args.qx_exclude)].to_numpy())[::-1]
        ext = {}
        if len(tt) > 5 and len(ext_d):
            near0 = np.argsort(np.abs(neg_d))[:5]
            mqx = np.interp(neg_d[near0], en_all.delta, en_all.qx)
            qy_ext = np.interp(ext_d, np.sort(neg_d), qy[tt].to_numpy()[np.argsort(neg_d)])
            for k, f in (("central", f_c), ("lo", f_lo), ("hi", f_hi)):
                off = float(np.median(bn.loc[tt, k].to_numpy()[near0] - mqx))
                ext[k] = 2 * (np.interp(ext_d, en_all.delta, en_all.qx) + off) - qy_ext
        span, c = None, None
        if len(tt) > 5:
            cross = {}
            for k, f in (("central", f_c), ("lo", f_lo), ("hi", f_hi)):
                dd = np.r_[ext_d, neg_d] if k in ext else neg_d
                ff = np.r_[ext[k], f] if k in ext else f
                lev = 0.0 if k == "central" else args.cross_tol
                cross[k] = first_crossing(dd, ff, lev) if ff[0] > lev else None   # already below at delta = 0: no
            c = cross["central"]
            if c is not None:
                lines.append((c, "tab:green", "measured 2Qx $-$ Qy = 0, central Qx branch (NEG)"))
            ends = [x for x in cross.values() if x is not None]
            if ends:
                span = (min(ends), max(ends))
                res_rows.append(dict(group=g, resonance="2Qx - Qy = 0, Qx branches lo..hi (NEG)",
                                     delta=span[0], delta_end=span[1]))
        for p, level, colour, lab in (("H", 0.25, "tab:orange", "measured Qx = 1/4 (POS)"),
                                      ("V", 1 / 3, "tab:green", "measured Qy = 1/3 (POS)")):
            ns = n[(n.plane == p) & (n.side == "POS")].sort_values("t_ms")
            c = first_crossing(ns.delta.to_numpy(), ns.q.to_numpy(), level) if len(ns) > 5 else None
            if c is not None:
                lines.append((c, colour, lab))
        res_rows += [dict(group=g, resonance=lab, delta=c, delta_end=np.nan) for c, _, lab in lines]

        for version in ("main", "all"):    # main: identified lines only; all: + per-shot harmonics (faint)
            fig, axes = plt.subplots(5, 1, figsize=(13, 18), sharex=True, height_ratios=[3, 3, 2, 1.4, 1.0])
            for ax, p, col, lab in ((axes[0], "H", "qx", "Q$_x$ (frac.)"), (axes[1], "V", "qy", "Q$_y$ (frac.)")):
                # colour = NAFF amplitude (median over the shots), same scale for the bands and the normal tune
                op = o[o.plane == p] if len(o) else pd.DataFrame(columns=["delta", "q", "amp"])
                npl = n[(n.plane == p) & n.amp.notna() & (n.amp > 0)]
                amps = np.r_[op.amp.to_numpy(float), npl.amp.to_numpy(float)]
                amps = amps[amps > 0]
                norm = LogNorm(vmin=amps.min(), vmax=amps.max()) if len(amps) else None
                hb = near[(near.group == g) & (near.plane == p)] if version == "all" else near.iloc[:0]
                for side, hs_ in hb.groupby("side"):
                    ax.scatter(1e3 * hs_.delta, hs_.freq, s=5, c=hs_.amp, cmap=AMP_CMAP, norm=norm, alpha=0.12,
                               marker=SIDE_MARKER[side], linewidths=0, zorder=1)
                # every measured line the same size, colour = its NAFF amplitude (the normal tune is not singled out)
                if version == "all":
                    pts = pd.concat([op[["side", "delta", "q", "amp"]], npl[["side", "delta", "q", "amp"]]],
                                    ignore_index=True)
                    for side, ps in pts.groupby("side"):
                        ps = ps.sort_values("amp")
                        ax.scatter(1e3 * ps.delta, ps.q, s=14, c=ps.amp, cmap=AMP_CMAP, norm=norm,
                                   marker=SIDE_MARKER[side], linewidths=0,
                                   label=f"measured lines, {side} ({SIDE_MARKER_NAME[side]})")
                else:     # main: bands as small dots, the normal tune large with a black edge
                    if len(op):
                        ax.scatter(1e3 * op.delta, op.q, s=8, c=op.amp, cmap=AMP_CMAP, norm=norm, linewidths=0,
                                   label="Qx bands (small dots)" if p == "H" else "Qx bands seen in V (small dots)")
                    for side, ps in npl.groupby("side"):
                        ax.scatter(1e3 * ps.delta, ps.q, s=40, c=ps.amp, cmap=AMP_CMAP, norm=norm,
                                   marker=SIDE_MARKER[side], edgecolors="k", linewidths=0.6, zorder=3,
                                   label=f"normal tune, {side} ({SIDE_MARKER_NAME[side]})")
                ax.plot(1e3 * e.delta, e[col], "--", color="k", lw=1.2,
                        label=f"model ({args.error_model} errors, Q0 and Q' adapted to the data)")
                if norm is not None:
                    plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=AMP_CMAP), ax=ax, pad=0.01).set_label("NAFF amplitude")
                ax.set_ylabel(lab)
                ax.grid(alpha=0.3)
            axes[0].axhline(0.25, xmin=0.5, color="tab:orange", lw=1.5, label="Qx = 1/4")
            axes[1].axhline(1 / 3, xmin=0.5, color="tab:green", lw=1.5, label="Qy = 1/3")
            axes[0].set_ylim(0.0, 0.3)
            axes[1].set_ylim(0.05, 0.36)
            for ax in axes[:2]:
                ax.legend(fontsize=10, loc="upper left")

            ax = axes[2]
            en = e[e.delta <= 0]
            ax.plot(1e3 * en.delta, 2 * en.qx - en.qy, "--", color="k", lw=1.2, label="model")
            if len(tt):
                k = np.argsort(neg_d)
                ax.fill_between(1e3 * neg_d[k], np.minimum(f_lo, f_hi)[k], np.maximum(f_lo, f_hi)[k], color=SIDE_COL["NEG"],
                                alpha=0.2, lw=0, label="measured, lowest..highest Qx branch")
                ax.plot(1e3 * neg_d[k], f_c[k], "o-", ms=3, lw=1, color=SIDE_COL["NEG"], label="measured, central Qx branch")
            if ext:
                ax.fill_between(1e3 * ext_d, np.minimum(ext["lo"], ext["hi"]), np.maximum(ext["lo"], ext["hi"]),
                                color=SIDE_COL["NEG"], alpha=0.1, lw=0)
                ax.plot(1e3 * ext_d, ext["central"], ":", lw=1.5, color=SIDE_COL["NEG"],
                        label=f"|delta| < {1e3 * args.qx_exclude:g}e-3: model Qx + measured branch offsets")
            ax.axhline(0, xmax=0.5, color="tab:green", lw=1.5)
            ax.axhspan(-args.cross_tol, args.cross_tol, xmax=0.5, color="tab:green", alpha=0.15, lw=0,
                       label=f"|2Qx $-$ Qy| < {args.cross_tol:g}: counts as reaching (lowest/highest branch)")
            ax.set_ylabel("2Q$_x$ $-$ Q$_y$ (frac.), NEG")
            ax.grid(alpha=0.3)

            ax = axes[3]
            # coupling: amplitude of the Qx line in the V spectrum / amplitude of the Qy line in V (median over the shots)
            for side in ("NEG", "POS"):
                hv = harm[(harm.group == g) & (harm.side == side) & (harm.plane == "V")]
                nx = n[(n.plane == "H") & (n.side == side)].set_index("t_ms").q
                ny = n[(n.plane == "V") & (n.side == side)].set_index("t_ms").q
                bs = br[(br.group == g) & (br.side == side)].set_index("t_ms").central
                rows_c = []
                for (cyc, tm), w in hv[hv.t_ms.isin(ny.index)].groupby(["cycle", "t_ms"]):
                    x = bs[tm] if tm in bs.index else (nx[tm] if tm in nx.index else np.nan)
                    y = ny[tm]
                    if not np.isfinite(x) or abs(x - y) < 0.01:
                        continue
                    ax_ = w.amp[(w.freq - x).abs() < args.line_tol]
                    ay_ = w.amp[(w.freq - y).abs() < args.line_tol]
                    if len(ay_):
                        rows_c.append(dict(t_ms=tm, r=(ax_.max() if len(ax_) else np.nan) / ay_.max()))
                if rows_c:
                    rc = pd.DataFrame(rows_c).groupby("t_ms").r.median().dropna()
                    ax.semilogy(1e3 * delta_of_t(rc.index, side), rc.values, "o-", ms=3, lw=1, color=SIDE_COL[side],
                                label=f"{side}: A(Qx line in V) / A(Qy line in V)")
            ax.axhline(1, color="0.5", lw=0.8)
            ax.set_ylabel("Qx line in V /\nQy line in V")
            ax.grid(alpha=0.3, which="both")
            ax.legend(fontsize=9, loc="upper left")

            ax = axes[4]
            bgr = bct_all[(bct_all.group == g) & (bct_all.sample_time_ms >= sweep)]
            for (side, cyc), bc in bgr.groupby(["side", "cycle"]):
                ax.plot(1e3 * bc.delta, bc.rel, color=SIDE_COL[side], lw=0.6, alpha=0.25)
            for side, bs in bgr.groupby("side"):           # median over the shots, one continuous line per side
                med = bs.assign(db=(bs.delta / 5e-5).round()).groupby("db").agg(d=("delta", "mean"), r=("rel", "median"))
                med = med.sort_values("d")
                ax.plot(1e3 * med.d, med.r.rolling(5, center=True, min_periods=1).median(), color=SIDE_COL[side], lw=2)
            ax.set_ylim(-0.02, 1.05)
            ax.set_ylabel("BCT / before sweep")
            ax.set_xlabel(r"$\delta$ [10$^{-3}$] (from the radial steering, provisional)")
            ax.grid(alpha=0.3)
            for ax in axes:
                ax.axvline(0, color="0.6", lw=0.8)
                for c, colour, _ in lines:
                    ax.axvline(1e3 * c, color=colour, ls="--", lw=1.3)
                if span is not None:
                    ax.axvspan(1e3 * span[0], 1e3 * span[1], color="tab:green", alpha=0.18, lw=0)
            h3, _ = axes[2].get_legend_handles_labels()
            axes[2].legend(handles=h3 + [plt.Line2D([], [], color=colour, ls="--", label=f"{lab}: delta = {1e3 * c:.2f}e-3")
                                    for c, colour, lab in lines]
                           + ([plt.Rectangle((0, 0), 1, 1, color="tab:green", alpha=0.18,
                                             label=f"2Qx $-$ Qy = 0 over the Qx branches: delta {1e3 * span[0]:.2f}e-3 .. "
                                                   f"{1e3 * span[1]:.2f}e-3")] if span else
                              [plt.Line2D([], [], color="none", label="NEG: 2Qx $-$ Qy = 0 not reached by any Qx branch")]),
                           fontsize=8.5, loc="upper right")
            xm = params[g]
            fig.suptitle(f"16 Jun 2025, chroma scan xi_x = {g:g} (LSA); model adapted: Q {xm[0]:.3f}/{xm[1]:.3f}, "
                         f"xi {xm[2]:.2f}/{xm[3]:.2f}"
                         if md_date == "20250616" else f"{md_date} {group}, {args.group_by} = {g:g}")
            for ax in axes[2:]:   # same width as the panels with a colour bar
                plt.colorbar(plt.cm.ScalarMappable(cmap=AMP_CMAP), ax=ax, pad=0.01).ax.set_visible(False)
            fig.tight_layout()
            fig.savefig(out / f"tunes_{args.group_by}{g:g}{'_main' if version == 'main' else ''}.png", dpi=140)
            plt.close(fig)

        # tune diagram (TuneDiagram of sps-momentum-acceptance): every measured Qx line (H: normal Qx and Qx bands) with
        # every measured Qy line (V: normal Qy and the Qx bands seen in V, i.e. the coupling) of the same window -- which
        # particles have which tunes is not known, so all combinations; colour = the weaker line of the pair,
        # min(A_Qx, A_Qy): a combination is only as certain as its weakest line; both sweeps + model
        combos = []
        for side in ("NEG", "POS"):
            lx = pd.concat([n[(n.plane == "H") & (n.side == side)][["t_ms", "q", "amp"]],
                            o[(o.plane == "H") & (o.side == side)][["t_ms", "q", "amp"]] if len(o) else None])
            ly = pd.concat([n[(n.plane == "V") & (n.side == side)][["t_ms", "q", "amp"]],
                            o[(o.plane == "V") & (o.side == side)][["t_ms", "q", "amp"]] if len(o) else None])
            m = lx.merge(ly, on="t_ms", suffixes=("_x", "_y"))
            m = m[(m.amp_x > 0) & (m.amp_y > 0)]
            combos.append(m.assign(side=side, amp=np.minimum(m.amp_x, m.amp_y),
                                   delta=delta_of_t(m.t_ms, side)).rename(columns={"q_x": "qx", "q_y": "qy"}))
        cb = pd.concat(combos, ignore_index=True)
        cb.to_csv(out / "tables" / f"tune_diagram_{args.group_by}{g:g}.csv", index=False)
        for version in ("main", "all"):
            td = TuneDiagram(qx0=0.15, qy0=0.18, half_range=(0.16, 0.19), max_order=4, skew=True)
            fig, ax = td.plot(figsize=(11, 11), show_working_point=False)
            norm = LogNorm(vmin=cb.amp.min(), vmax=cb.amp.max())
            # per shot and window, the harmonics near the identified lines, all H x V pairs: as a map (cells of
            # --map-cell), each cell coloured by its strongest pair (min amplitude of the two lines), so nothing stacks up
            hb = near[near.group == g]
            bxy = hb[hb.plane == "H"].merge(hb[hb.plane == "V"], on=["side", "cycle", "t_ms"], suffixes=("_x", "_y"))
            if len(bxy) and version == "all":
                edges_x = np.arange(-0.01, 0.31 + args.map_cell, args.map_cell)
                edges_y = np.arange(-0.01, 0.37 + args.map_cell, args.map_cell)
                ix = np.digitize(bxy.freq_x, edges_x) - 1
                iy = np.digitize(bxy.freq_y, edges_y) - 1
                ok = (ix >= 0) & (ix < len(edges_x) - 1) & (iy >= 0) & (iy < len(edges_y) - 1)
                grid = np.full((len(edges_y) - 1, len(edges_x) - 1), np.nan)
                np.fmax.at(grid, (iy[ok], ix[ok]), np.minimum(bxy.amp_x, bxy.amp_y).to_numpy()[ok])
                ax.pcolormesh(edges_x, edges_y, np.ma.masked_invalid(grid), cmap=AMP_CMAP, norm=norm, alpha=0.12,
                              shading="flat", zorder=2, rasterized=True)
            handles = []
            for side in ("NEG", "POS"):  # identified lines: Qx with its bands x normal Qy and the Qx lines seen in V
                cs = cb[cb.side == side].sort_values("amp")
                sc = ax.scatter(cs.qx, cs.qy, c=cs.amp, cmap=AMP_CMAP, norm=norm, s=18, marker=SIDE_MARKER[side],
                                linewidths=0, zorder=6)
                handles.append(plt.Line2D([], [], color="0.4", marker=SIDE_MARKER[side], ls="", ms=5,
                                          label=f"identified lines (Qx with bands, Qy, Qx seen in V), {side}"))
            em = exp[exp.group == g].dropna().sort_values("delta")
            em = em[(em.delta >= n.delta.min()) & (em.delta <= n.delta.max())]     # measured range only
            # model line coloured by the beam left at that delta (median BCT / before sweep of the shots of that side)
            bg = bct_all[(bct_all.group == g) & (bct_all.sample_time_ms >= sweep)]
            left = np.full(len(em), np.nan)
            for side, sl in (("NEG", em.delta.to_numpy() <= 0), ("POS", em.delta.to_numpy() > 0)):
                bs = bg[bg.side == side]
                bs = bs.assign(db=(bs.delta / 1e-4).round()).groupby("db").agg(d=("delta", "mean"), r=("rel", "median"))
                bs = bs.sort_values("d")
                left[sl] = np.interp(em.delta.to_numpy()[sl], bs.d, bs.r.clip(0, 1))
            pts_m = np.column_stack([em.qx, em.qy])
            lc = LineCollection(np.stack([pts_m[:-1], pts_m[1:]], axis=1), cmap="RdYlGn", norm=plt.Normalize(0, 1),
                                lw=2.2, zorder=5)
            lc.set_array(0.5 * (left[:-1] + left[1:]))
            ax.add_collection(lc)
            ax.plot(em.qx, em.qy, "-", color="k", lw=3.2, zorder=4.9)            # outline
            handles.append(plt.Line2D([], [], color="tab:olive", lw=2.2, label="model (adapted), measured delta range; "
                                                                                "colour: beam left"))
            if version == "all":
                handles.append(plt.Rectangle((0, 0), 1, 1, color="tab:green", alpha=0.12,
                                             label="per shot, pairs of harmonics near the lines (faint): strongest per cell"))
            div = make_axes_locatable(ax)
            fig.colorbar(sc, cax=div.append_axes("right", size="3%", pad=0.15)).set_label(
                "min(A(Qx line), A(Qy line)), NAFF")
            fig.colorbar(lc, cax=div.append_axes("right", size="3%", pad=1.1)).set_label("model: beam left (BCT / before sweep)")
            td.finalize(ax, legend_loc="lower right", extra_handles=handles, xlabel="Q$_x$ (frac.)", ylabel="Q$_y$ (frac.)", fontsize=15,
                        legend_fontsize=9)
            leg = ax.get_legend()          # legend below the diagram, so it covers no points
            hl, tl = leg.legend_handles, [t.get_text() for t in leg.get_texts()]
            leg.remove()
            ax.legend(hl, tl, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=3, fontsize=9, frameon=False)
            ax.set_title(f"16 Jun 2025, chroma scan xi_x = {g:g} (LSA): " + (
                "identified tune lines" if version == "main" else "identified tune lines and per-shot harmonics"))
            fig.savefig(out / f"tune_diagram_{args.group_by}{g:g}{'_main' if version == 'main' else ''}.png", dpi=140,
                        bbox_inches="tight")
            plt.close(fig)
    pd.DataFrame(res_rows).to_csv(out / "tables" / "resonance_crossings.csv", index=False)
    print(pd.DataFrame(res_rows).to_string(index=False))
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
