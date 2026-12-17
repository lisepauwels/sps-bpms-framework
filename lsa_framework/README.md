# LSA settings at shot time

`fetch_lsa_settings.py` reads LSA settings (by default the 216 SPS orbit correctors, `logical.RDH*/K`,
`logical.RDV*/K`) as they were at the time of given shots, with [pjlsa](https://gitlab.cern.ch/scripting-tools/pjlsa).
It takes the bpm framework's `timestamp_table.csv` directly, or a list of times.

For each time: the cycle mapped to the selector (e.g. `SPS.USER.MD2`) at that time, then the settings of that
cycle **as they were at that instant** (all trims before the shot: YASP corrections, knobs, ...). Functions are
in cycle time [ms] (beam-process start added), like an LSA app export, so for SPS MD cycles injection is 1015 ms.

## Where to run it

pjlsa starts a Java VM and talks to the LSA server, so it needs:

- **access to LSA**: a machine on the CERN technical network (TN), e.g. a CCC / cs-ccr console or a TN-connected
  office PC. Tested there with `--server sps` (the default). From the GPN (lxplus, SWAN) it should work with
  `--server gpn`, but that has not been tried.
- **Java** (`java -version`); present on TN machines.
- Not a laptop off the CERN network: no LSA access.

The script is standalone: it only needs `fetch_lsa_settings.py` and `sps_orbit_correctors.txt` (or your own
parameter list) and the timestamp tables it reads. Bring them over through EOS, e.g.
`/eos/user/<u>/<user>/...` (mounted on the Mac with sshfs, `/eos` on most CERN machines), or
`scp -r lpauwels@lxplus.cern.ch:/eos/... ~/`.

## Environment (once, on the TN machine)

```bash
source /acc/local/share/python/acc-py/base/pro/setup.sh    # acc-py, CERN's Python on the TN
acc-py venv ~/venvs/lsa                                    # own environment: nothing changes outside it
source ~/venvs/lsa/bin/activate
python -m pip install "pip<24.1"                           # pjlsa's metadata is refused by newer pip
python -m pip install "pjlsa==0.3.2" pandas numpy          # all pjlsa versions are yanked: pin one
java -version
```

Afterwards only `source /acc/local/share/python/acc-py/base/pro/setup.sh; source ~/venvs/lsa/bin/activate`.
Remove everything with `rm -rf ~/venvs/lsa`.

The first start downloads the LSA Java libraries (a few minutes). Harmless output: `InsecureRequestWarning` (from
acc-repo-prod.cern.ch) and `SLF4J(W): No SLF4J providers were found`.

## Usage

```bash
# shots of one or more timestamp tables (selector from the table); output next to each table in lsa/
python fetch_lsa_settings.py --table ../data/20251010/no_corr/timestamp_table.csv
python fetch_lsa_settings.py --table ../data/2025*/*/timestamp_table.csv --out lsa_2025   # <out>/<date>_<case>/

# any times (UTC unless --tz), any selector
python fetch_lsa_settings.py --at "2026-08-19 18:21:14" "2026-08-19 18:30:00" --labels a b --out out/20260819
python fetch_lsa_settings.py --at "2026-08-19 20:21:14" --tz Europe/Zurich --selector SPS.USER.LHCMD1 --out out/x

# a fixed cycle instead of the selector lookup
python fetch_lsa_settings.py --at "2025-10-10 09:25:42" --cycle MD_26_L7200_Q20_North_Extraction_2025_V1 --out out/y

# other parameters
python fetch_lsa_settings.py --at ... --params logical.RDH.10207/K logical.RDV.10107/K --out ...
python fetch_lsa_settings.py --at ... --params-file my_list.txt --out ...
python fetch_lsa_settings.py --at ... --pattern "logical.QD%" --regex "/K$" --out ...      # LSA pattern (untested)
```

| option | meaning |
|---|---|
| `--table F [F ...]` / `--at T [T ...]` | times: from `timestamp_table.csv` (`timestamp`, `selector`, `name`, `id` columns) or given |
| `--selector` | user when the table has none / for `--at` (default `SPS.USER.MD2`) |
| `--cycle` | LSA cycle for all times, skips the selector → cycle lookup |
| `--tz` | time zone of times without one (default UTC) |
| `--params`, `--params-file`, `--pattern` (+`--regex`) | parameters; default `sps_orbit_correctors.txt` |
| `--t-eval` | cycle times [ms] for `values_at.csv` and the summary (default 1015) |
| `--compare` | when shots share a set: `full` (default) identical functions over the whole cycle; `t_eval` identical values at `--t-eval` only; `none` one set per shot |
| `--out` | output folder (default `<table folder>/lsa`) |
| `--part` | `value` (default: sent to the hardware) = `target` (requested) + `correction` (trims on top, e.g. the yearly set/get tune adjustment) |
| `--server` | `sps` (TN, default) or `gpn` |

## Output

```
<out>/
  index.csv            one row per shot: label, time_utc, selector, cycle, set
  summary.csv          one row per set: cycle, number of shots, first/last, non-zero count and rms at --t-eval
  sets/<set>/          set = set<k>_<first shot UTC>; shots with identical settings share one set
    functions.csv      parameter, t_ms, value       (long format, one row per function point)
    scalars.csv        parameter, value             (scalar settings, if any)
    values_at.csv      parameter, t_<t>ms ...       (value at each --t-eval)
    info.json          cycle, shots, last trim date per parameter, parameters missing in LSA
```

Reading it back:

```python
f = pd.read_csv("sets/set00_.../functions.csv")
k_inj = pd.read_csv("sets/set00_.../values_at.csv", index_col=0)["t_1015ms"]          # K at injection
idx = pd.read_csv("index.csv")                                                         # which set for which shot
```

The `lsa/` folders next to the timestamp tables are small CSVs and can be tracked with the tables.

## Notes

- The settings are those **in LSA** at shot time (what was sent to the hardware), not a measurement.
- Arrays and other non-function / non-scalar settings are skipped.
- `--compare full` splits a group as soon as any setting changes anywhere in the cycle (e.g. a ramp bump
  trimmed at 1500–4200 ms); use `--compare t_eval` when only the value at injection matters.
- Tested on 15 Dec 2026 on the TN (acc-py, Python 3.14, pjlsa 0.3.2, `--server sps`): `--table` and `--at --tz`
  give the same set; then all 14 timestamp tables of `data/` (`--compare t_eval`), all 216 correctors found every
  time, identical to a first run with a predecessor script. Cycles: `MD_26_L7200_Q20_North_Extraction_2025_V1`
  (2025), `MD_26_L4800_Q20_North_Extraction_2026_V1` (May 2026). Output in `data/<date>[/<case>]/lsa/`.
- `--server gpn` (lxplus, SWAN) and `--pattern` have not been tried.
- The time of a shot is the cycle stamp; the settings are those valid at that instant.
