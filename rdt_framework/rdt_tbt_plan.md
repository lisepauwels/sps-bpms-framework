# RDT extraction from SPS turn-by-turn BPM data — implementation plan

Scope: SPS, Q20 optics, single-plane BPMs (bph / bpv), BBQ kicks (2 per cycle).
Goal: a framework that, for **any requested list of f_jklm**, extracts, tabulates and plots them along the ring, for both kicks, in two modes (x-only and x + reconstructed px), and compares them to the model.

---

## 0. Conventions (fix once, use everywhere)

- Normalised coordinates: `x̂ = x/√βx`, `p̂ = (αx·x + βx·px)/√βx` (same for y). Use model β, α for Q20, or measured ones if available.
- Complex signal: `z = x̂ − i p̂` → tune line at **+Q**.
- First-order normal form (Bartolini & Schmidt 1998):
  - H plane: `f_jklm` drives line `(a,b) = (1−j+k, m−l)` with
    `C = −2i · j · f · (2Jx)^((j+k−1)/2) · (2Jy)^((l+m)/2) · e^{i(a ψx0 + b ψy0)}`
  - V plane: line `(a,b) = (k−j, 1−l+m)` with
    `C = −2i · l · f · (2Jx)^((j+k)/2) · (2Jy)^((l+m−1)/2) · e^{i(a ψx0 + b ψy0)}`
  - Reality condition: `f_kjml = f_jklm*`
- **Turn 0 = the first turn of the analysis window** (e.g. if the window is turns 1003–2000, turn 0 is turn 1003). All phases ψ0 are the beam's betatron phase at that turn.
- **All BPMs, both planes, must be cut with the same turn indices (same start turn).** Otherwise phase differences and RDT phases are off by 2πQ per turn of offset. BPMs located after the turn-counter increment record the same turn one revolution later: shift them by one turn (or correct by 2πQ).
- ψ0 is not a phase advance: `ψ0(s) = μ(s) + c`, with μ(s) the phase advance from the ring start and c a constant common to all BPMs (set by the kick and the window start). Only differences between BPMs (= phase advances) or the combination used in the RDT formula are physical.
- nafflib (verified on a synthetic signal):
  - the returned phase is the phase at turn 0 of the array passed in, i.e. the first turn of the window;
  - a real input folds `C(ν) + C*(−ν)` onto +ν and returns full-scale amplitude.
  - Keep a unit test for both.

---

## 1. Input files and loading

Required inputs:
- **TbT BPM data**: one file per acquisition (H and V BPMs, all turns).
- **β-function file**: βx, αx, βy, αy and s at every BPM, for Q20 (from the Xsuite/MAD-X twiss, or measured). Used for normalisation (step 4) and the actions (step 5).
- **Phase-advance file**: μx, μy at every BPM (twiss `mux`, `muy`), for Q20. Used for:
  - choosing the clean BPM pairs (step 6);
  - the model Δμ fallback in the momentum reconstruction;
  - the other-plane phase (step 5);
  - the Δμ_meas − Δμ_model check.
- **Element strength list** (k2l, k3l, k1sl, k2sl between BPMs) for the clean-pair selection. Can be generated from the same line.

Generate the β and phase-advance files once from the line (`tw = line.twiss4d()`, keep BPM rows only). Store them with the optics name and lattice version in the filename, so the analysis always says which model it used.

`load_tbt(file) -> dict[bpm_name] = array(turns)` (H and V separately).
`load_optics(beta_file, phase_file) -> table per BPM: s, βx, αx, βy, αy, μx, μy`.

## 1b. Clean the BPM data

`clean_bpms(data)`:
- drop dead, saturated or flat BPMs; drop BPMs with spikes or NaNs;
- optional: SVD noise cleaning over the BPM × turn matrix (keep the leading modes);
- log every removed BPM and the reason.

## 2. Split the two BBQ kicks

`find_kicks(data) -> [k1, k2]`: turns where the RMS amplitude over all BPMs jumps.

`split_windows(data, kicks, skip=2, n_turns=None) -> [win1, win2]`:
- window 1: `[k1+skip, k2)`;
- window 2: `[k2+skip, end)`.

Each window is a separate dataset. Everything below runs per window.
Every BPM, both planes, is cut with **the same start and end turn**; the start turn is turn 0 for all phases below.

## 3. Remove the closed orbit

`remove_orbit(win, pre_kick=None)`:
- subtract the pre-kick orbit if available, else the window mean, per BPM.

Synchrotron motion through dispersion shows up as a line near Qs. Identify it in step 7; it does not need removing beforehand.

## 4. Normalise

`normalise(win, optics) -> x̂ (and ŷ)`, dividing by √β at each BPM.

## 5. Tunes, actions, phases (per BPM, per plane)

`tune_line(sig) -> Q, C(1,0)` via `nafflib.harmonics`.

**Tunes**
- Per-BPM `Qx`, `Qy`; take the median as the window tune.
- Check the spread across BPMs; it should be at noise level.

**Actions**
- `action(C) -> √(2J) = |C(1,0)|` per BPM.
- Plot `√(2Jx)(s)` and `√(2Jy)(s)`: should be flat (invariant). Spread = β-beating + BPM calibration errors.
- Use the median as `√(2Jx)`, `√(2Jy)` for the window.
- Compare kick 1 vs kick 2 (different J matters for the nonlinear RDTs).

**Phases**
- `phase(C) -> ψ0 = arg C(1,0)` per BPM: the betatron phase at turn 0 (first turn of the window). Valid only if all BPMs share the same start turn (see section 0).
- Measured phase advance between BPMs: `Δμ_meas = ψ0(BPM2) − ψ0(BPM1)` (mod 2π; correct by 2πQ for BPMs past the turn origin).
- Plot `Δμ_meas − Δμ_model` as an optics check.

**Other-plane phase**
- `other_plane_phase(bpm, plane)`: phase of the other plane at this BPM =
  phase at the nearest BPM of the other plane + model phase advance between the two.
- Needed only for the *phase* of RDTs whose line has b ≠ 0 in H (or a ≠ 0 in V).

## 6. Momentum reconstruction (x + px mode only)

`clean_pairs(line, plane)`: consecutive same-plane BPM pairs with
- Δμ not close to 0° or 180°;
- no element in between with non-zero `k2l`, `k3l`, `k1sl`, `k2sl` (check by strength, not by name).

For Q20 this gives about 19 H pairs and 15 V pairs.

`reconstruct_p(x̂1, x̂2, Δμ)`:
- `p̂1 = x̂2/cos δ + x̂1 tan δ`, with `δ = Δμ − π/2`.
- Use the **measured** Δμ from step 5.
- Make sure both BPMs use the same turn; shift x̂2 by one turn if the pair crosses the turn origin.

Output: `(x̂, p̂)` at the first BPM of each clean pair. No extrapolation; other locations are missing in this mode.

## 7. Spectra

`spectrum(z, n_harm) -> amplitudes, frequencies` per location.

Inputs:
- x-only mode: `z = x̂` (real), at every BPM;
- x + px mode: `z = x̂ − i p̂`, at clean-pair BPMs.

Choose `n_harm` large enough to reach the weakest line of interest. Check the residual noise floor.

## 8. Line identification

`assign_lines(freqs, Qx, Qy, max_order, tol) -> (a, b) per line`
- uses the **measured** Qx, Qy of the window;
- `tol ≈ few × 1/N_turns`;
- flag ambiguous assignments (two (a, b) within tol);
- also flag the Qs line and its sidebands;
- `nafflib.linear_combinations` can do the matching.

`line_at_fixed_freq(z, a, b, Qx, Qy)`: amplitude at exactly `aQx + bQy` (windowed projection), for weak lines. Compare with the free NAFF result.

Requirement near Qx ≈ Qy: `|Qx − Qy| ≫ 1/N_turns`, otherwise (1,0) and (0,1) cannot be separated. Check this per window.

## 9. RDT extraction (general f_jklm)

`rdt_lines(jklm) -> H line (a,b) or None, V line (a,b) or None`
(H requires j > 0, V requires l > 0; also use f_kjml = f_jklm* to get lines driven by the conjugate.)

`extract_rdt(C, jklm, plane, √2Jx, √2Jy, ψx0, ψy0)`:
- **x + px mode:** divide C by the factor in section 0 → complex `f_jklm`:
  - `|f| = |C| / [2n (2Jx)^… (2Jy)^…]`
  - `arg f = arg C − a ψx0 − b ψy0 + π/2`
- **x-only mode:** the line contains `C(a,b) + C*(−a,−b)`. The framework must:
  1. enumerate all f driving the mirror line (−a, −b) up to the requested order;
  2. return the **combination** they form, e.g. `f1001 − f1010*`, `3 f3000 − f1200*` (cf. Franchi 2014, Table I);
  3. label the output with that combination, never with a single f.

  If the mixed terms carry different J powers, they can be separated with a kick-amplitude scan.

Output table per (window, mode, plane, BPM): `s, jklm (or combination), |f|, arg f, line freq, freq error, line amplitude / noise`.

## 10. Coupling RDTs from both planes

- f1001 from H: line H(0,1) at bph → `f1001(s_H)`.
- f1001 from V: line V(1,0) at bpv → `f1001*(s_V)`, conjugate it.
- Same for f1010 (H(0,−1), V(−1,0)) in x + px mode.
- Two independent samplings of the same `f1001(s)`, at different positions.
- |f| needs only the actions (no model). arg f needs the other-plane phase (step 5, model step).

## 11. Outputs and plots

For each requested RDT:
- `|f|(s)` and `arg f(s)`, H and V points in different markers;
- kick 1 vs kick 2;
- x-only vs x + px;
- model overlay.

Diagnostic plots:
- actions vs s;
- Δμ_meas − Δμ_model;
- tune spread;
- spectra at one BPM with the assigned lines labelled.

Static images (png/pdf).

## 12. Model RDTs for comparison

- Analytical RDTs at the BPM positions from the Q20 Xsuite line (with the same errors you use elsewhere), e.g. via `optics_functions` (OMC) or MAD-X PTC.
- Must use the same sign/normalisation convention as section 0. Verify on one RDT first.

## 13. Validation (do before real data)

1. **Synthetic signal** with known f1001, f1010, f3000: recover amplitudes and phases in both modes; x-only must return the expected combinations.
2. **Xsuite tracking**, Q20 + errors, kicked particle(s), monitors at BPM positions:
   - true px available → check `reconstruct_p` against the true px at the clean pairs;
   - run the full pipeline → compare with model RDTs (step 12).
3. **Same, with a tracked distribution** (chromaticity + detuning) to see the decoherence bias vs window length.
4. **Real data checks:**
   - J invariance;
   - kick 1 vs kick 2;
   - x-only vs x + px (if they agree, |f1010| ≪ |f1001| holds);
   - stability vs window length.

## 14. Known limitations to state

- First-order perturbation theory; degrades close to Qx = Qy.
- Decoherence (chromaticity, amplitude detuning) biases line amplitudes differently from each other.
- β errors enter the actions and the normalisation; model Δμ errors enter the other-plane phase.
- Feed-down from orbit in sextupoles and misaligned quads produces effective (skew) quadrupole sources.

---

## References

- R. Bartolini, F. Schmidt, *Normal form via tracking or beam data*, Part. Accel. 59 (1998) — CDS 333077. Line ↔ RDT relations.
- A. Franchi et al., PRSTAB 17, 074001 (2014), arXiv:1402.1461. x-only method, mixed combinations (Tables I–II), 2-/3-BPM momentum limits (App. B).
- A. Franchi et al., PRSTAB 10, 064003 (2007). Coupling RDTs.
- R. Tomás et al., *Imperfections and corrections*, CAS, arXiv:2006.10661, §5.6. Two-BPM p̂ formula.
- R. Tomás et al., EPAC'08, THPC073. Two-BPM reconstruction in an RDT measurement.
- A. Wegscheider, R. Tomás, IPAC'22, MOPOTK032. N-BPM momentum reconstruction for coupling.
- M. Hayes, F. Schmidt, R. Tomás, EPAC'02, WEPLE036; F. Schmidt, R. Tomás, A. Faus-Golfe, PAC'01, WOPB004. SPS RDT measurements.
- R. Tomás et al., *Measurement of global and local resonance terms*, PRSTAB 8, 024001 (2005). Decoherence. (Reference from memory, verify.)
- nafflib: https://pypi.org/project/nafflib/
