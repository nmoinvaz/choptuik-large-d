# REPORT exb: is b really 2.12×10⁵? (#1326, branch wip/i1326-exb)

Base: origin/main (326921d5f) plus the exrig commits, cherry-picked because exrig is not in main. Raw: `I1326-exb-dh370`
(e3ac4e41). Note: notes/SECOND_EXISTENCE_PROOF_STEPS.md 7.2.

**Verdict.** The closing test of the change-of-T part is in reach at 280 groups: yes. It needs no new machine time (the
exmat matrix run, about 50 CPU h, 4 h wall on 10 processes, already exists) but the chain u2 below in place of the old
B̄. With the old B̄ it needs about 366 groups (an extrapolation). Not settled by this task: L on E_η_m (float64), step
6's rigorous run and step 7, which cost days.

## Results
1. **Split.** b = 2.1215×10⁵ (certified, part 531) → 1.5381×10⁵ with float64-orbit profiles (−27.5%). The profiles are
   not the cause. The cause is the absolute-value chain: dF 2.96×10⁴ against a true norm of 2.6, because δβ and δχ
   cancel in dF and the majorant adds them.
2. **True b** (numerical evidence: float64 orbit, degree 100, dual/SOCP, lower bound and program value agree to 1.1%):
   the largest over 140 window centers is 5.74×10² (program value 5.80×10²), nw 94.7. Degree 80 agrees within 0.4%. The
   certified b is 366 times it.
3. **Better bound.** An identity (checked symbolically): u = δβ − (β/χ)δχ obeys (s u)′ = −2c u − sβ δW. It gives chain
   u2 with the existing profiles: certified b = 1.5356×10⁴ (−92.8%), still 26.5 times the true value. The
   directed-rounding argument run on u2: error 3.04×10⁻¹¹ against 10⁻⁹.
4. **Closing test** (allowed / total of K₂): 140 groups 0.47 (fails, needs b ≤ 4.8×10³), 280 groups 3.62 (passes; b may
   be 4.8 times larger). Old b: 0.04 and 0.37. Groups by the G^3.93 law of the two computed points: old 366
   (extrapolation), u2 188. Cost: propagators 39.8 CPU h at any group count (same windows), assembly ∝ G²; so 366 groups
   would be 50 to 85 CPU h.

## Forecast score
Guessed true b ~1e4; measured 5.8×10². Right on cause, wrong on size (17 times below the range's center).

## Not done / caveats
- The "double-double" true b was not done: the measurement is float64 plus a convex solver (lower bound by construction,
  program value an upper bound of the discretization). It is a lower bound for any proof.
- `cone_majorant.B` (for L) has the same old dF form; u2 there might lower L. Not tried.
- L, ρ, S, ε are float64 or stored values; 188 and 366 are from a two-point power law.
- The profile values of the chain u2 are those of the proof, so no new profile run was needed; b_u2 is *certified* only
  with the reading of 7.1 (rays) and the section 9 margin rerun for u2 (`exb_round.py`), not re-derived by hand.
- The branch is based on main plus exrig's commits.

## Controls (exit codes)
exb_identity `--mutate=source|sign` 1, 1; exb_split selftest `rec` 1, `--chain u2 --mutate=ubad` 1, `sign` 1;
`true --mutate=feas` 1; exb_close `chain` 1, `low` 1 (also with --scan); exb_round `up` 1, `exact32` 1. Unmutated: all
0. Lints (wrap_prose, proof_status_lint, check_links, make_doc_index, check_csv_makers, check_la_sites): pass.
