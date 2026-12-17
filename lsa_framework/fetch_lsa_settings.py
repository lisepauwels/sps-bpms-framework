"""
LSA settings at the time of given shots, with pjlsa. Standalone: copy this file (and the parameter lists next to
it) to the machine that runs it. Needs Java + access to the LSA server: see README.md.

Which times (one of):
    --table data/20251010/no_corr/timestamp_table.csv [more tables]   timestamp + selector columns (bpm framework)
    --at "2025-10-10 09:25:42" ["..."]                                 with --selector (default SPS.USER.MD2)
Times without a time zone are UTC (--tz Europe/Zurich for local times).

Which cycle: the one mapped to the selector (user) at each time, or --cycle NAME for all times.

Which parameters (default: sps_orbit_correctors.txt, the 216 logical RDH/RDV /K):
    --params logical.RDH.10207/K ...      names
    --params-file FILE                    one name per line (# comments)
    --pattern "logical.RD%"               LSA name pattern (+ optional --regex to filter the result)

Which part of each setting (--part): value (default: what is sent to the hardware) = target (what was requested) +
correction (trims on top, e.g. the yearly adjustment that makes the set tunes match the measured ones).

What is written (in --out, default <table folder>/lsa, one folder per input table or for the --at times):
    index.csv          one row per input time: label, time, selector, cycle, set
    sets/<set>/        one folder per distinct set of settings (times with identical settings share one)
        functions.csv  long format: parameter, t_ms (cycle time, beam-process start added), value
        scalars.csv    parameter, value (scalar settings, if any)
        values_at.csv  parameter, value at each --t-eval [ms] (default 1015 = SPS injection)
        info.json      cycle, times, last trim per parameter, missing parameters
    summary.csv        one row per set

Examples:
    python fetch_lsa_settings.py --table ../data/20251010/*/timestamp_table.csv
    python fetch_lsa_settings.py --at "2026-08-19 18:21:14" --out out/20260819
    python fetch_lsa_settings.py --at "2025-10-10 11:25:42" --tz Europe/Zurich --pattern "logical.QD%" --out out/qd
    python fetch_lsa_settings.py --table T.csv --compare t_eval --t-eval 1015    # one set per value at injection
"""
import argparse
import datetime as dt
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DEFAULT_PARAMS = HERE / "sps_orbit_correctors.txt"


# ---------------------------------------------------------------- inputs

def to_utc(s, tz="UTC"):
    t = pd.Timestamp(s)
    if t.tzinfo is None:
        t = t.tz_localize(tz)
    return t.tz_convert("UTC").to_pydatetime()


def jobs_from_args(args):
    """[(name, out folder, DataFrame[label, time, selector])]"""
    jobs = []
    if args.table:
        for f in args.table:
            f = Path(f)
            df = pd.read_csv(f)
            lab = df["name"].astype(str) if "name" in df else pd.Series(range(len(df))).astype(str)
            if "id" in df:
                lab = lab + "_" + df["id"].astype(str)
            sel = df["selector"] if "selector" in df else args.selector
            t = pd.DataFrame(dict(label=lab, time=[to_utc(x, args.tz) for x in df["timestamp"]], selector=sel))
            if not args.out:
                out = f.parent / "lsa"
            elif len(args.table) == 1:
                out = Path(args.out)
            else:  # data/20251010/no_corr/timestamp_table.csv -> <out>/20251010_no_corr
                p = f.resolve().parent
                out = Path(args.out) / (p.name if re.fullmatch(r"\d{8}", p.name) else f"{p.parent.name}_{p.name}")
            jobs.append((str(f), out, t))
    else:
        if not args.out:
            raise SystemExit("--at needs --out")
        times = [to_utc(x, args.tz) for x in args.at]
        lab = args.labels or [f"{t:%Y%m%d_%H%M%S}" for t in times]
        jobs.append(("--at", Path(args.out), pd.DataFrame(dict(label=lab, time=times, selector=args.selector))))
    return jobs


def read_names(path):
    return [l.split("#")[0].strip() for l in Path(path).read_text().splitlines() if l.split("#")[0].strip()]


# ---------------------------------------------------------------- LSA

class Lsa:
    def __init__(self, server, accelerator):
        import pjlsa
        self.c = pjlsa.LSAClient(server=server)
        self.acc = accelerator
        self.j = self.c._java
        self._cycles = {}

    def parameters(self, names=None, pattern=None, regex=None):
        """java list of Parameter + names not found"""
        lst, missing = self.j.util.LinkedList(), []
        if pattern:
            b = self.c._ParametersRequestBuilder()
            b.setAccelerator(self.c._getAccelerator(self.acc))
            b.setParameterNamePattern(pattern)
            found = sorted(self.c._parameterService.findParameters(b.build()), key=lambda p: str(p.getName()))
            if regex:
                r = re.compile(regex)
                found = [p for p in found if r.search(str(p.getName()))]
            for p in found:
                lst.add(p)
        for n in names or []:
            p = self.c._parameterService.findParameterByName(n)
            if p is None:
                missing.append(n)
            else:
                lst.add(p)
        return lst, missing

    def cycle_at(self, t, user):
        """Cycle mapped to `user` at time t (last mapping at or before t)."""
        for days in (30, 180, 720):
            ctx = self.c.findUserContextMappingHistory((t - dt.timedelta(days=days)).timestamp(), t.timestamp(),
                                                      accelerator=self.acc, contextFamily="cycle")
            sel = [(ts, n) for ts, n, u in zip(ctx.timestamp, ctx.name, ctx.user)
                   if u == user and ts <= t.timestamp()]
            if sel:
                return str(max(sel)[1])
        raise RuntimeError(f"no cycle mapped to {user} in the 720 days before {t}")

    def settings_at(self, cycle_name, t, params, part="value"):
        """{name: dict(kind='function', t=..., v=..., trim=datetime) | dict(kind='scalar', v=..., trim=...)}"""
        if cycle_name not in self._cycles:
            self._cycles[cycle_name] = self.c._contextService.findStandAloneCycle(cycle_name)
        cy = self._cycles[cycle_name]
        if cy is None:
            raise RuntimeError(f"cycle {cycle_name} not found in LSA")
        b = self.c._domain.settings.ContextSettingsRequestBuilder()
        b.standAloneContext(cy)
        b.parameters(params)
        b.at(self.j.time.Instant.ofEpochMilli(int(t.timestamp() * 1000)))
        cs = self.c._settingService.findContextSettings(b.build())
        out = {}
        for p in params:
            ps = cs.getParameterSettings(p)
            if ps is None:
                continue
            xs, ys, scal, trim = [], [], None, None
            for s in ps.getSettings():
                if isinstance(s, self.c._FunctionSetting):
                    df = {"value": s.getFunctionValue, "target": s.getTargetFunctionValue,
                          "correction": s.getCorrectionFunctionValue}[part]()
                    xs.append(np.array(df.toXArray()[:], float) + float(s.getBeamProcess().getStartTime()))
                    ys.append(np.array(df.toYArray()[:], float))
                elif isinstance(s, self.c._ScalarSetting):
                    scal = {"value": s.getScalarValue, "target": s.getTargetScalarValue,
                            "correction": s.getCorrectionScalarValue}[part]().getDouble()
                else:
                    continue  # arrays etc.: not handled
                d = s.getCreationDate()
                if d is not None:
                    d = dt.datetime.fromtimestamp(d.getTime() / 1000, dt.timezone.utc)
                    trim = d if trim is None else max(trim, d)
            name = str(p.getName())
            if xs:
                x, y = np.concatenate(xs), np.concatenate(ys)
                i = np.argsort(x, kind="stable")
                out[name] = dict(kind="function", t=x[i], v=y[i], trim=trim)
            elif scal is not None:
                out[name] = dict(kind="scalar", v=float(scal), trim=trim)
        return out


# ---------------------------------------------------------------- comparing / writing

def value_at(s, t):
    return float(np.interp(t, s["t"], s["v"])) if s["kind"] == "function" else s["v"]


def same(a, b, mode, t_eval, atol=1e-12):
    if a.keys() != b.keys():
        return False
    for n in a:
        sa, sb = a[n], b[n]
        if sa["kind"] != sb["kind"]:
            return False
        if mode == "t_eval":
            if not all(abs(value_at(sa, t) - value_at(sb, t)) <= atol for t in t_eval):
                return False
        elif sa["kind"] == "scalar":
            if abs(sa["v"] - sb["v"]) > atol:
                return False
        else:  # the same function, whatever its points
            grid = np.union1d(sa["t"], sb["t"])
            if np.max(np.abs(np.interp(grid, sa["t"], sa["v"]) - np.interp(grid, sb["t"], sb["v"]))) > atol:
                return False
    return True


def write_set(folder, s, info, t_eval):
    folder.mkdir(parents=True, exist_ok=True)
    rows = [(n, t, v) for n, d in s.items() if d["kind"] == "function" for t, v in zip(d["t"], d["v"])]
    pd.DataFrame(rows, columns=["parameter", "t_ms", "value"]).to_csv(folder / "functions.csv", index=False)
    sc = [(n, d["v"]) for n, d in s.items() if d["kind"] == "scalar"]
    if sc:
        pd.DataFrame(sc, columns=["parameter", "value"]).to_csv(folder / "scalars.csv", index=False)
    va = pd.DataFrame({f"t_{t:g}ms": [value_at(d, t) for d in s.values()] for t in t_eval}, index=list(s))
    va.index.name = "parameter"
    va.to_csv(folder / "values_at.csv")
    info = dict(info, last_trim={n: (d["trim"].isoformat() if d["trim"] else None) for n, d in s.items()})
    (folder / "info.json").write_text(json.dumps(info, indent=1))


def run_job(lsa, params, missing, name, out, t, args):
    print(f"\n== {name}  ({len(t)} times) -> {out}")
    sets, idx = [], []  # sets: [dict(settings, cycle, times, labels)]
    for _, r in t.iterrows():
        cycle = args.cycle or lsa.cycle_at(r.time, r.selector)
        s = lsa.settings_at(cycle, r.time, params, args.part)
        for k, d in enumerate(sets):
            if args.compare != "none" and d["cycle"] == cycle and same(d["s"], s, args.compare, args.t_eval):
                break
        else:
            sets.append(dict(s=s, cycle=cycle, times=[], labels=[]))
            k = len(sets) - 1
        sets[k]["times"].append(r.time)
        sets[k]["labels"].append(r.label)
        set_name = f"set{k:02d}_{sets[k]['times'][0]:%Y%m%d_%H%M%S}"
        idx.append(dict(label=r.label, time_utc=r.time.isoformat(), selector=r.selector, cycle=cycle, set=set_name))
        print(f"  {r.label:24s} {r.time:%Y-%m-%d %H:%M:%S}Z  {cycle}  {len(s)} settings  -> {set_name}")

    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(idx).to_csv(out / "index.csv", index=False)
    summ = []
    for k, d in enumerate(sets):
        set_name = f"set{k:02d}_{d['times'][0]:%Y%m%d_%H%M%S}"
        info = dict(set=set_name, cycle=d["cycle"], server=args.server, part=args.part, source=name, labels=d["labels"],
                    times_utc=[x.isoformat() for x in d["times"]], missing=missing, compare=args.compare)
        write_set(out / "sets" / set_name, d["s"], info, args.t_eval)
        row = dict(set=set_name, cycle=d["cycle"], n_times=len(d["times"]), first=d["times"][0].isoformat(),
                   last=d["times"][-1].isoformat(), n_settings=len(d["s"]))
        for te in args.t_eval:
            v = np.array([value_at(x, te) for x in d["s"].values()])
            row[f"n_nonzero_{te:g}ms"] = int(np.sum(np.abs(v) > 0))
            row[f"rms_{te:g}ms"] = float(v.std()) if v.size else np.nan
        summ.append(row)
    summ = pd.DataFrame(summ)
    summ.to_csv(out / "summary.csv", index=False)
    print(summ.to_string(index=False))


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    w = a.add_mutually_exclusive_group(required=True)
    w.add_argument("--table", nargs="+", help="timestamp_table.csv file(s) (columns timestamp, selector, name)")
    w.add_argument("--at", nargs="+", help="times (UTC unless --tz)")
    a.add_argument("--labels", nargs="+", help="labels for the --at times")
    a.add_argument("--selector", default="SPS.USER.MD2", help="user, when not in the table")
    a.add_argument("--cycle", help="LSA cycle name for all times (skips the user -> cycle lookup)")
    a.add_argument("--tz", default="UTC", help="time zone of times without one (e.g. Europe/Zurich)")
    a.add_argument("--params", nargs="+", help="parameter names")
    a.add_argument("--params-file", help=f"file with parameter names (default {DEFAULT_PARAMS.name})")
    a.add_argument("--pattern", help='LSA parameter name pattern, e.g. "logical.RD%%"')
    a.add_argument("--regex", help="python regex to filter the --pattern result")
    a.add_argument("--t-eval", nargs="+", type=float, default=[1015.0], help="cycle times [ms] for values_at.csv")
    a.add_argument("--compare", choices=["full", "t_eval", "none"], default="full",
                   help="when two times share a set: identical functions (full), identical values at --t-eval, "
                        "never (none: one set per time)")
    a.add_argument("--out", help="output folder (default: <table folder>/lsa)")
    a.add_argument("--part", choices=["value", "target", "correction"], default="value",
                   help="part of the setting: value (sent to the hardware) = target (requested) + correction "
                        "(e.g. the yearly set/get tune adjustment)")
    a.add_argument("--server", default="sps", help="pjlsa server (sps on the technical network; gpn outside)")
    a.add_argument("--accelerator", default="sps")
    args = a.parse_args()

    names = list(args.params or [])
    if args.params_file or not (args.params or args.pattern):
        names += read_names(args.params_file or DEFAULT_PARAMS)
    jobs = jobs_from_args(args)

    lsa = Lsa(args.server, args.accelerator)
    params, missing = lsa.parameters(names, args.pattern, args.regex)
    print(f"{params.size()} parameters" + (f", not in LSA: {missing}" if missing else ""))
    if params.size() == 0:
        raise SystemExit("no parameters")
    for name, out, t in jobs:
        run_job(lsa, params, missing, name, out, t, args)


if __name__ == "__main__":
    main()
