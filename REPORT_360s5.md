# REPORT: Theorem A(5) at the second echoing solution's zero (#360, #1326)

Machine dh170-fedora, branch `wip/i360-echo-m5` (made from `origin/wip/base-echo-m5`), raw folder
`I360-dh170/echo_zeros_M5/`. Start about 23:15 UTC 23 Dec. Finished by the cap, 21:15 UTC 24 Dec; times below are from
`date -u` or file mtimes.

## Verdict

At (A, ω/ω∞) = (3.661910241, 1.102974183), M = 5, the parts of a certificate that the task names all hold: the box
(Krawczyk, full box and sub-box), H0, H1, H2 (covering), H3, the sets check, and the frame test (6 of 6). Theorem A(5)
is *certified* at this zero, conditional on Braaksma's theorem, with the trusted code named in proof/A_lemmas_M.md 7.3.
Two checks that are not on the task's list did not give a clean result, and the follow-up (below) found the cause of
one: `crosscheck 5` disagrees at p̂ by 1.3×10⁻⁵ because `inner_np` is float64 (not an error of p̂), and `d2check` fails
for a reason that is not the finite-difference step and is not found.

## Commits (tip: see the last line of the hc message)

```
a9283ddc7 proof: state the open M = 5 crosscheck in section 7.3
5674af375 proof: add section 7.3, the second echoing zero at M = 5
40639760e proof: name both tables' files in the echo-zeros maker
ad1bdaf57 proof: add the M = 5 table of the second echoing zero
f748b95ea .. 7c0268e3f  proof: store frame-test runs 6 .. 1
a2e005d42 proof: store the H2 mutate and wrong-centre runs
cbb298cd6 proof: store covering and sets checks
39d5ee070 proof: store H1 run
3e2022b58 proof: store H0 and H3 runs
90f00f02a proof: add --M=5 to excited_echo_zeros_M3.py
6a9c6737a proof: add theorem_A_sets_M5_s2.py
94d103e08 review_1079: add perturb_box_M2.py
fd53fb00a, db9b52a9a, 78b57b237 data: refinements, finite differences, chart, box run, Krawczyk test
5527be23c, 25f8aa90c lemma6b1_cover_M5_discs
```

## Commands, exit codes and decisive lines

| Step | Command | rc | Decisive line |
|---|---|---|---|
| refine twice | `certify_M.py refine 5` (second with `--p --iters=2`) | 0 | moved A by −3.2×10⁻⁴⁶ the second time |
| box | `certify_M2.py box` at h 10⁻¹⁶, w (10⁻²⁴, 10⁻²⁵) | 0 | Krawczyk margins +0.969, +0.985, +0.991, +0.991, +0.989, +0.990 |
| sub-box | `krawczyk` at (10⁻²⁴, 10⁻³⁰, 10⁻³¹) | 0 | margins +1.000 in all six |
| controls | C0–C8 of `certify_M.py` | 0 | expected results |
| recheck | `certify_M_recheck.py`; with `--mutate` | 0; 1 | same margins; fires |
| system | `certify_M_sys.py selftest`; `--mutate=coupling` | 0; 1 | |
| start check | `startcheck 5`; `startcheck_p.py`; each `--mutate` | 0; 1 | |
| H0 | `h0M5.py 1e-9`; `--mutate=widen` | 0; 1 | N 135, contraction 0.4356; "fixed point not verified" |
| H1 | `lemma6_sector_M.py --M=5 --rp=0.08` | 0 | ALL CHECKS PASS, lemma S 0.9155 |
| H2 | covering, 22 rows, 476 discs; `check` | 0 | PASS |
| H2 controls | `check --drop=5,6`; `--mutate=droprow:0`; wrong centre | 3; 3; 3 | b₁ = 392.76 < g₀ = 402; "C1 centre: FAIL" |
| H2 planted | `c1check`; `--mutate=far`; `mutate --j=11` | 0; fires; 0 | largest excess 8.1×10⁻¹⁵; certifies 0 of 12 discs |
| H3 | `lemma6_jump_M.py --M=5` at the sub-box | 0 | ρ₆ₐ 0.12675, ‖I − R G_slow‖ ≤ 3.98×10⁻⁴ |
| H3 mutations | partial; swap | fail as they must | "G_slow is 13 x 17: not square"; "step size underflow" |
| sets | `theorem_A_sets_M5_s2.py`; `--mutate=centre`; `--selftest` | 0; 1; 0 | HOLD |
| frame | `perturb_box_M2.py` seeds 1–6 | 0 each | margins as the record; 10356 perturbed calls; 6249 to 6254 leaves differ |
| maker | `excited_echo_zeros_M3.py --M=5`; `--check` | 0; 0 | 1 row equals the rebuild |
| maker mutations | `--M=5 --check --mutate=` each of margin, sha, frame, rho | 1 each | |
| M = 3 maker | `--check`; four mutations | 0; 1 each | 3 rows equal, table unchanged |
| lints | `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check` (after `write`), `check_csv_makers.py`, `solver/proof/check_la_sites.py` | 0 each | `check_la_sites`: 2327 sites, 0 left |

## Not done, or no result

- `d2check` at M = 5 fails (exit 1) on the stored finite differences: see the follow-up.
- `krawczyk --hier` exits 1: `HIER[5]` is the fundamental zero's point.
- `crosscheck 5` printed DISAGREE at p̂ (1.3×10⁻⁵); its cause is found in the follow-up (float64 rounding in
  `inner_np`).
- The zero has not been rerun on another machine or build. No Windows or arm64 comparison was made.

## Wrong or stale in the notes

- proof/A_lemmas_M.md 7.2, the closing paragraph "What the same certificate needs at M = 5 for the second zero", says
  "Nothing here has been run beyond the start data" and gives estimates (1000 to 1500 discs, 25 to 50 h, a box near
  10⁻²³). Measured: 476 discs, 19.5 h of process time, box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵). I did not edit 7.2; 7.3 says so.
- `start_cover_M2.py --rerun` and `theorem_A_sets_M.py --M=5` compare against the fundamental zero's stored runs, so
  they report NOT COVERED or the wrong inputs at this zero. AGENTS.md describes both as applying at M = 5.
- `lemma6b1_cover_M.py`'s `c1check --mutate=nov` does not fire at h = 10⁻¹⁶ (smallest excess 4.8×10⁻¹⁶ is below the
  inflation 10⁻¹¹). Its help says so for h below 10⁻¹³; `--mutate=far` is the control that fires.
- `h0M5.py --mutate=shift` (centre moved by 0.5 in A) still verifies, so it is not a control; `widen` is.
- `excited_echo_zeros_M3.py` built its output name from an f-string after my `--M` change, which made
  `check_csv_makers.py` fail for both CSVs. Fixed in 40639760e by naming both files as literals.
- My own errors: forecast headings written with guessed times twice (fixed with `date -u`), and the first
  wrong-centre control run without `COVH` and `COVD` set (rerun, rc 3).

## Design notes

- The point certificate is the full box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵). Lemma 6a needs a much smaller state box at ξ₁ = 0.3: it
  fails on the full box (state radius 3.9×10⁻⁷, step size underflow) and on the sub-box (10⁻²⁰, 10⁻²⁶, 10⁻²⁷)
  (‖I − R G_slow‖ ≤ 4.05); it holds at (10⁻²², 10⁻²⁸, 10⁻²⁹), ρ₆ₐ 0.1873, and at (10⁻²⁴, 10⁻³⁰, 10⁻³¹), ρ₆ₐ 0.12675.
  The sub-box is the Krawczyk test's own ball, and X_c lies inside both boxes (sets check).
- The covering table `115:24:70,65:12:60,45:8:50,36:6:50,27:4:50,0:2:50` is the M = 3 second zero's. The default table
  fails at h = 10⁻¹⁶ and the ray at h = 10⁻¹² fails.
- Lemma S fails at the default rp 0.1, closes at 0.08 (0.9155).

## New scripts

In the repository: `lemma6b1_cover_M5_discs.py`, `review_1079/perturb_box_M2.py`, `theorem_A_sets_M5_s2.py`, and the
`--M=5` option of `excited_echo_zeros_M3.py`. Scratch in `/home/nathan/Source/out-360s5`: `run.sh`, `env.sh`, `h0M5.py`,
`startcheck_p.py`, `frameM5.sh`, `chainF1.sh`, `chainF2.sh`, `chainX.sh`, `xmut.sh`, `cov5.sh`, `cov5d.sh`,
`storeframe.py`, `pushraw.sh`. They are not in the repository.

## Forecasts scored

See `forecast.md`. Misses: the default-table covering pilot (forecast pass 65%, failed with Λ 3.0×10²⁴), lemma 6a on the
full box (forecast 55%, failed), the crosscheck's time (forecast 40–90 min). The frame seeds ended earlier than
forecast, except seed 2.

## Follow-up, 24 Dec 19:33 to 20:50 UTC (t5's task: cause of the crosscheck and of d2check)

### crosscheck 5: `inner_np` is float64; p̂ is right

| Test | Result |
|---|---|
| `inner_np` at p̂, ξ = 0.2, J₁, J₃, J₅ | 10⁻⁶ to 10⁻⁵ (base), each different under rtol/atol 10× looser or tighter, A + 1 ulp, A + 10⁻¹³, start radius ±5% |
| tolerance sweep against `inner_mp` on the same float64 inputs | no convergence: error floor 1×10⁻⁶ to 1.3×10⁻⁵ of max y |
| `inner_mp` (mpmath, shares no code with certify_M.py), p̂, 30 digits | \|J\| ≤ 3.7×10⁻²¹ of max(1, max y), 294 s (bar 10⁻²⁰ met) |
| same, 40 digits | ≤ 5.4×10⁻³¹, 364 s (met) |
| control A + 10⁻⁶, 30 digits | 3.3×10⁻³ to 6.6×10⁻² (fails the bar, as it must) |
| this code against `inner_mp` at A + 10⁻⁹ (40 digits) | 3.5×10⁻¹², 4.2×10⁻¹³, 1.9×10⁻¹² (bar 10⁻¹⁰ met; limited by 12 printed digits) |
| `inner_mp` on `inner_np`'s float64 inputs | \|J₅\| 4.6×10⁻⁷; `inner_np`'s own arithmetic adds about 33× that |
| `inner_np` noise as a shift of A (ξ = 0.2, 0.25) | 8×10⁻¹⁵; 4×10⁻¹⁴ to 2×10⁻¹³ |

- Deviation from t5's bar: A + 10⁻⁹ instead of A + 10⁻³, because this code did not finish at A + 10⁻³ in 3.6 h.
- t5's criterion "falls as ξ grows" is not met: the absolute noise rises with ξ (10⁻⁵, 10⁻², 1 at ξ = 0.2, 0.25, 0.3),
  and as a shift of A it rises too. The ξ = 0.3 run of `inner_mp` was stopped for time; the size of the cancelling terms
  against the fundamental zero was not measured. dJ/dA is 1.2×10⁸ (J₁) to 1.8×10⁹ (J₅): one ulp of A already gives J
  of 10⁻⁷.
- The independent check of the position is t5's convergent-series certificate (`nk_point.py --cut=5 --chain=1`): Δ =
  1.490419064908381678 ± 9.34×10⁻¹⁹ (enclosure), ω/ω∞ 1.102974182701462319 ± 8.3×10⁻¹⁹, containing our
  1.1029741827014623191050. It shares the equations and no code with this work; `--chain` is not yet reviewed.

### d2check: the finite difference is converged; the cause of the offset is not found

- All 24 entries with ratio above 1 (worst 122) are in directions k = 4 and 5, where δ = 10⁻²². At δ = 10⁻²⁰ and 10⁻¹⁸
  for k = 4, 5 `d2check` exits 0 (worst ratio 0.080 and 0.067; `--mutate=fd` exits 1, ratio 61.7 and 54.9). Those passes
  come from a larger Richardson error (worst err/|FD| 1.9×10⁻⁹, 1.9×10⁻⁵, 0.19 at δ = 10⁻²², 10⁻²⁰, 10⁻¹⁸), not from
  agreement: the worst deviation from the box midpoint is 5.37×10⁻⁷ |FD| at δ = 10⁻²² and 10⁻²⁰ (same entry (1,1,5)),
  1.06×10⁻⁶ at 10⁻¹⁸. Noise ∝ 1/δ would have made it fall 10⁴-fold.
- The quotients at 10⁻²² and 10⁻²⁰ differ by 9.2×10⁻¹⁰ of the column maximum (δ² truncation). Numerics tolerance
  10⁻³² → 10⁻⁴² and order 30 → 36 change the k = 5 quotient at δ = 10⁻²⁰ by 2.4×10⁻³³.
- The deviation (3.5×10⁻⁸ to 5.4×10⁻⁷ |FD|; 10⁻²³ of the largest entry; at most 10⁻¹² of the radius) is the same to
  three digits in the boxes with h = 10⁻¹⁶, 10⁻¹⁸, 10⁻²⁰, and the radius does not shrink with the box. The rigorous
  enclosure contains FD at all steps. So it is a fixed offset of the midpoint from the converged quotient, and its cause
  is not found; candidates not tested: the numerics' series start against the rigorous start at the same p, and the
  second-order chart conversion for k = 4, 5. Steps for k = 0 to 3 were not varied.
- To t5's "if the d2check fails for a reason in the certificate, stop and tell me": the failure is not in the step
  and not in the numerics; I cannot say it is in the certificate, and I cannot rule it out. The Krawczyk test does not
  read this check.

Files: `data/A_M2_fd_M5_s2b_d18.json`, `data/A_M2_fd_M5_s2b_d20.json` (k = 0 to 3 from the stored points), logs
`logs/A_M2_d2check_M5_s2b_d{18,20}*.log`; scripts and raw output in the raw folder (`cc_*.py`, `d2rows.py`, `d2cmp.py`,
`tolcmp.py`, `fdtol.py`, `fdd.sh`, `cc/`, `fd18/`, `fd20/`, `fd20t/`).

### d2check: order 22 and N 160 reruns (t5's test, 20:53 UTC on)

**Order 22 run pending** (unit `i360s5-boxj22`, `CERTIFY_M_NJAC=22`, box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵), own `--out`
`boxes/box_M5_s2b_1e-16_j22.json`); its `d2check` against the stored 10⁻²² differences and the deviation at (0,0,5),
(0,1,5), (1,1,5), (1,1,4) follow when it ends. Baseline (stored box, `d2new.sh`): dev/|FD| 3.5×10⁻⁸, 2.8×10⁻⁸, 5.4×10⁻⁷,
9.6×10⁻⁹; ratios 122, 114, 91, 55; exit 1, `--mutate=fd` exit 1.

- A box run is not 12 minutes: the stored log has leg ray 10610 s, arc 4553 s, real 500 s (15521 s with the checkpoint
  resume). At 21:07 UTC both runs were at ray step 275 of about 2300, 3 s per step.
- The N = 160 run was stopped at 21:10 UTC on t5's word (its start data is 2600 times wider: V0 radius 1.3×10⁻¹² against
  5×10⁻¹⁶ at the same ray step), unfinished, no result.
- Where the order enters (read, not run): `LohnerM2._step` in `certify_M2_lohner.py` takes the remainder of the second
  derivatives at the same NJ as the first ones. Line 331: `remJ = hh ** (NJ + 1) * (VR[NJ + 1] * Vt)` (first
  derivatives, J). Lines 345 to 347: `betaR`, `PsiR = psi_coeffs(AR, betaR, Pt, NJ + 1)` and
  `remH = hh ** (NJ + 1) * PsiR[NJ + 1]` (second derivatives, H). Both are balls from the a-priori sets `Vt` and `Pt`
  over the step, added to the Taylor sums of order NJ (lines 337, 340, 350). `certify_M2.py` line 255 to 256 passes
  `NJ` = 16 from `CERTIFY_M_NJAC` to `start_set2`. The remainder is a rigorous enclosure of a term of size h^17 times
  the 17th coefficient; its midpoint does not have to sit at the true value, so the box's midpoint carries the cut
  while the radius covers it. The real leg takes h up to 6.6×10⁻³ (log line `real t 0.135515 h 6.62e-03`), where the cut
  h^17 relative to h^23 is a factor of about 10¹³ for a unit ratio of coefficients. Whether this is the 5×10⁻⁷ |FD| is
  what the order 22 run decides.
- The order 16 repeat (`boxes/box_M5_s2b_1e-16_rep16.json`, unit `i360s5-boxj22`, by mistake) is not bit-identical to
  the stored box. Same `steps` [2336, 999, 117], `orders`, `prec`, `p`, `chart`, `w`; the `sets` differ from the 90th
  digit (centre of the first entry -0.000211039304872288722594228320309274106075568231538351813100102924… against
  …103570…, radius 2.85e-91 against 2.26e-91). No setting differs that I found: same command line, worktree, venv
  (python-flint 0.9.0), thread variables (`OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=1`), `NTAY` 28 and `NJAC` 16; no commit
  touched `certify_M*.py`, `validated_int.py`, `lemma6_common.py` or `fixed_point_M.py` between them. What differs is
  the history: the stored run was stopped in the real leg (step 25) and resumed from the end-of-arc checkpoint
  (`logs/box_1e-16_stopped.log`, `box_1e-16r.log`), the repeat ran uninterrupted. The ray and arc legs match in rejected
  steps (752, 1071) and in every printed radius; the real leg does not: 33 rejected trials and state radius 3.86e-7 in
  the resumed run, 1104 and 3.82e-7 in the repeat. `integrate2` starts the real leg at h0 in both (the checkpoint stores
  h0 at a leg end), so the start step is not the cause; the reloaded sets are. Not tested: that the checkpoint's string
  form of the sets differs from the in-memory balls in the last digits (needs a save/load comparison). So a resumed run
  does not give the stored bits of an uninterrupted one here, and the stored box is the resumed one.

#### What each outcome of the order 22 run means (written 05:45 UTC 25 Dec, before the run ends)

| Outcome of `d2new.sh` on the order 22 box | Reading | Next |
|---|---|---|
| deviation at (1,1,5) etc. falls about as the order 16 to 22 change predicts (at least 100x) and `d2check` exits 0 | the Taylor remainder of H: it sits in the radius, not in the midpoint; with order 22 the check passes at the thresholds as they are | 7.3 says so |
| deviation stays within 2x (3.5×10⁻⁸, 2.8×10⁻⁸, 5.3×10⁻⁷, 9.6×10⁻⁹) | not the cut in NJ: the cause is in `secondvar`/`pair_sources`, the start data's second derivatives, or the differences | claim stays open; t5's next test: the same check with the chart's Gamma set to the finite differences' own, k = 4 and 5 only (see the chart term below) |
| in between (10x to 100x) | part of it | report the numbers; no further run |

Three checks made while it runs (no integration; scripts `remest.py`, `startd2.py` in the raw folder):

- **Size of the first remainder term** (`remest.py`, one Taylor series of H at a stored state, Psi_0 = 0 as in `_step`,
  columns of the stored first variation): at the stored final state (real leg, t0 = 1) the relative size of the first
  remainder, max over rows of |h^17 Psi_17| against the sum of |h^l Psi_l| for l ≤ 16, is 2.8×10⁻⁴⁰ at h = 10⁻³,
  2.3×10⁻²⁴ at 10⁻² and 1.4×10⁻²¹ at 1.5×10⁻² (the largest h of the real leg is 1.46×10⁻²; the coefficient ratio
  h|Psi_17/Psi_16| is 0.026). At the mid-arc state of the order 22 run (t0 0.3356, the arc takes h of 7×10⁻⁴) it is
  1.3×10⁻³⁶ at 7×10⁻⁴ and 1.4×10⁻¹⁵ at 1.5×10⁻². The h at the mid-arc checkpoint is 7×10⁻⁴ and grows ×1.25 per step, so
  1.5×10⁻² is an upper test case there. One step's first remainder is thus 16 orders below the offset (3.5×10⁻⁸ to
  5.4×10⁻⁷ of
  |FD|) on the real leg and 8 orders below it at the largest h tried on the arc. The failing pairs and the others give
  the same numbers to three digits, so this estimate does not tell them apart (a maximum over pairs and rows, which I
  did not split further). It is an estimate at the centre point, with relative sizes, not a bound of the accumulated
  midpoint offset, not a bound: the run's remainder uses the a-priori sets. It says the order 16 cut is
  not the offset; I expect the order 22 run to leave the deviation where it is. My forecast of 35% for a drop was
  written before this estimate and is now lower, about 5%.
- **The chart term cannot be the cause of these entries** (read, `certify_M2.py` lines 605 to 610): `d2check` adds
  `D1[:, i] Gamma[i-2][j+k]` to the converted differences only for j, k in {0, 1}, so entries with a direction 4 or 5
  take no chart term from the differences' side. Counted from the stored box (`d2count.py`): 24 of 126 entries fail,
  all with the pair (j, k) in {(0, 4), (0, 5), (1, 4), (1, 5)} and each of the six rows i, so one of the two wide
  directions against one narrow one. (4, 4), (4, 5), (5, 5) and every pair with 2 or 3 pass. The chart-Gamma test t5
  names, with Gamma changed for k = 4, 5 only, would not move them unless it enters through the first-variation
  columns D1; I did not check that.
- **The start's second-derivative truncation bound against the start columns** (`startd2.py`, one `start_data2` call,
  507 s): the bound `eta_d2` is 1.97×10⁻¹³ (absolute, N = 135); the start columns W0 have max |mid| of 5.8×10⁻⁵ (pair
  (4, 5)) to 0.50 (pair (1, 5)), so eta_d2 is 4×10⁻¹³ to 3.4×10⁻⁹ of them, 1.4×10⁻¹¹ at (0, 5) and 4×10⁻¹³ at (1, 5),
  where the deviation is the largest (5.3×10⁻⁷ of |FD| at (1,1,5)). A rigorous bound, not the midpoint's error. The
  offsets of the first entries are 3.5×10⁻⁸ and 5.3×10⁻⁷ of |FD| at (0, 5) and (1, 5), so the start bound would have to
  be amplified by about 2.5×10³ and 1.3×10⁶ to reach them (a comparison of maxima over the columns, rough). Not an
  obvious cause; only a run settles that, and t5 stopped the N = 160 run.

#### t5's H hypothesis (05:46 UTC): the fit and what it leaves (written 05:52 UTC 25 Dec)

Forecast written before the fit (forecast.md): residual stays near the offsets 85%; absorbed 10%; in between 5%.

1. **Same H in all three files** (strings, all stored digits): the first-order chart's H (4 x 2) is read by the finite
   differences from the refinement record `data/A_M_refine_M5_s2b.json` (`certify_M2_fd.chart1`, exact arb) and by the
   box from `chart_M5_s2b.json` (`C`, exact arb; the box file's C and Gamma are equal to the chart file's as strings).
   The two C are equal as strings. The chart's p^ and the refinement's p^ differ only in the 51st digit of component 4
   (1e-51). So no dH exists in the stored inputs.
2. **The fit** (`d2hfit.py`, Y D2 of the finite differences as regressors, rows divided by |FD|, 24 equations and 4
   unknowns per j, `la.lstsq`): residual over offset 0.28 for j = 0 and 0.13 for j = 1. The largest remaining |residual|
   over tolerance is 49 and 59 (the offsets are 122 and 114). Fitted dH is 1e-15 to 2e-15. Controls: a planted dH comes
   back to all printed digits (both j); a random vector of the offsets' norm keeps 0.92 and 0.94 of its norm. By the
   scoring written first this is the in-between case (5% forecast), but read table by table (`logs/d2hfit_table.log`)
   the fit absorbs only the two largest entries ((0,5) row 0 and (1,5) row 1); the other 14 equations of k = 4, 5 stay
   at 5 to 60 tolerances (the 12 of k = 2, 3 are inside it from the start). Not supported: dH is zero in the files, and
   the fit does not reach tolerance.
3. **The offset is not specific to k = 4, 5** (`logs/d2hfit_pairs.log`, `d2hfit.py --pairs`). The relative offset
   |mid - FD| / |FD|, median over rows, is 5e-9 to 8e-9 for every mixed pair (j in {0, 1}, k in 2..5), k = 2, 3 included. Those
   pass only because their finite-difference error is 1e-7 of |FD| (3 Y err; 1e-10 at k = 4, 5). The inner-inner pairs
   (2..5, 2..5) agree to 1e-16. The outer-outer pairs have huge finite-difference errors and say nothing. The two copies
   (j, k) and (k, j) of the finite differences (taken with different steps) agree with each other to 4e-12 to 6e-9, and
   the box midpoint differs from both by the same amount (`d2hfit.py --sym`). So the finite differences are
   self-consistent and the box midpoint carries about 5e-9 relative in the mixed entries only. The signs alternate by
   row, with similar sizes in rows 2 to 5 for every k (`--scale`); it is not one scale factor per outer direction.
4. **Not the numerics' accuracy** (looked at, ruled out): the finite-difference points are integrated at tol 1e-32 with
   N = 30 (`certify_M.py` line 721). The means of the ± points of directions 4 and 5 differ in the outer columns of Dgt
   by 7.7e-10 and 1.7e-9 of the column maximum, but the ± points differ by 4.6e-3 and 1.1e-2 of it, so that is the
   delta^2 term of the mean, and the comparison of the box's first variation with those means (3.8e-10, 8.5e-10 in the
   outer columns; 7e-14 in the inner ones) cannot tell 1e-9 effects (`d1cmp.py`). It is no evidence either way.

What is left: a bias of the box midpoint of about 5e-9 relative, only in mixed outer-inner entries, independent of k, of
the box width (1e-16, 1e-18, 1e-20 gave the same), of delta and of the order 16 cut (remainder estimate). The shared
sources of the outer-inner second variation are the outer first-variation columns and the start data's mixed
second-derivative columns W0 for those pairs. A test I have not made, and that needs an integration, is the point-run FD
with the start data's N raised (the finite differences use the same `start_data` series start as the box).

#### Start and end first variation cleared (t5's 05:52 UTC test, written 06:14 UTC 25 Dec)

Forecast first (forecast.md): start cleared 60%, start gap near 5e-9 25%; end outer columns agree to 1e-12 85%.

1. **Start** (`startcmp.py`, log `logs/startcmp.log`). The box's W0 midpoint for the eight mixed pairs (j in 0, 1; k in
   2..5; start_data2, N = 135, 320 bits) against the Richardson derivative (error delta^4, delta 1e-10, s = +-1, +-2) of
   the first-variation columns that `certify_M.start_data` feeds the finite differences' integrator, taken at p^ + s
   delta T_j. Largest |difference|  over max|W0|: 1.6e-24 or less in all eight pairs (worst
   single entry, relative: 1.1e-22). The control, the finite-difference side times 1 +
   5e-9, shows 5.00e-9 in all eight. The start is cleared.
2. **First variation at the end point** (`d1rich.py`, `logs/d1rich.log`). The box's LV0 midpoint against Dg(p^) T from
   the point files of directions 4 and 5, as (4 m(delta) - m(2 delta)) / 3 of the means of the +- points (error delta^4;
   the plain means differ by 3.8e-10 and 8.5e-10 in the outer columns through their delta^2 term, 7e-14 in the inner
   ones). Column gap over column maximum: outer 2.6e-16 and 7.0e-16, inner 2.7e-26, the same for both directions. The
   outer gaps are of the size of the box width (1e-16), as expected for a midpoint over a box. The control, column 0
   times 1 + 5e-9, shows 5.00e-9. This replaces the uninformative first-variation comparison above. The box record keeps
   the first variation at the end point only, so the transport is checked there.
3. **What is left.** The 5e-9 does not come from the start, from H, from the chart term, from the order of the
   remainder, from delta or from the box width, and the outer first variations are right at the end. The sources of the
   mixed second variation are then right, and the entry itself is wrong by 5e-9 relative against two independent copies
   of the finite differences. The remaining places are the transport of W_jk along the path (source assembly D2F[V_j,
   V_k] in the Lohner step, the mixed part of the remainder) or a bias shared by the finite-difference points (their
   second derivative along inner directions is of the integrator at tol 1e-32, N = 30; the Richardson errors there are
   1e-10 to 1e-7). The next test needs an integration: one box leg with the mixed source term replaced by the finite
   differences' own, or a finite-difference point at a smaller delta with a higher N.

#### Order 22 result and the stations along the path (t5's 06:15 UTC bisection; written 06:58 UTC 25 Dec)

**Order 22 run** (unit `i360s5-boxj22b`, ended about 06:51 UTC; `.orders` [28, 22], steps 2336 / 999 / 117). `d2new.sh`
(`logs/d2new_j22_summary.log`): unchanged from order 16. Ratios 122, 114, 91, 55 at (0,0,5), (0,1,5), (1,1,5), (1,1,4);
dev/|FD| 3.5e-8, 2.8e-8, 5.3e-7, 9.6e-9; `d2check` exits 1 and `--mutate=fd` exits 1. The containment form (Y⊗W(X)
contains Y D²gt(0) from the differences) is True; only the midpoint form fails. My forecast (no change, 5% for a drop)
was right. The order of the remainder is not the cause.

**Readings that cost nothing.**
- (a) Box and finite differences share no step sequence: 2336 / 999 / 117 Lohner steps on the 2^-30 grid against 217 /
  104 / 36 Taylor steps (N = 30, tol 1e-32) on the 2^-40 grid, over the same legs. A bug in the transport common to both
  is not possible.
- (b) `logs/d2hfit_copies.log`: in 34 of the 48 entries (j in 0, 1; k in 2..5) the offset is at least 10 x the
  disagreement of the finite differences' (j,k) and (k,j) copies (forecast: at least 38 of 48, missed). All 16 entries
  with j = 0 qualify, 18 of 32 with j = 1. Median offset/|FD| of those entries 5.6e-9.
- Radius (`logs/rad_vs_off_all.log`): the enclosure radius of the mixed pairs is 500 to 1000 x |FD| (median over the six
  rows), and the offset over the radius is at most about 1.5e-11, the same at h 1e-16, 1e-18 and 1e-20. The inner-inner
  radius is about 2e-6 of |FD|. The certificate's enclosure is not affected: it contains every difference, and the
  offset is at most 1.5e-11 of the radius in the mixed pairs. Only the midpoint form of `d2check` fires.

**Stations** (`station_cmp.py`; the box is stopped at a step and the finite differences of direction 5 (s = +-1, +-2,
delta 1e-22, Richardson (8(f1 - f-1) - (f2 - f-2)) / 12 delta of V_0) are stopped at the same t of the same leg). Gap =
largest |box W_05 midpoint - differences| over max |W_05|. The control, a factor 1 + 5e-9 on one side, reads 5.00e-9 at
every station.

| Station | Where | max abs W_05 | Gap in W_05 | Gap in V_0 |
|---|---|---|---|---|
| E | ray, t 0.00352 | | 8.1e-25 | 2e-34 |
| A | arc, t 0.3356 | | 2.9e-20 | |
| B | arc, t 0.6926 | | 1.2e-18 | |
| C | arc end | 2e13 | 2.8e-15 | 9.4e-31 |
| R10 | real leg, t 0.0333, step 10 | 4e13 | 1.6e-15 | 1.8e-30 |
| R30 | real leg, t 0.1736, step 30 | 6e14 | 5.3e-14 | 2.2e-29 |
| D | real leg, t 0.6268, step 83 | 3e17 | 1.7e-11 | 9.3e-27 |
| F16 | real leg end, order 16 box | 1.2e19 | 6.7e-10 | 2.9e-16 |
| F22 | real leg end, order 22 box | 1.2e19 | 6.7e-10 | 5.1e-22 |

- The gap is not early: ray, arc and the start of the real leg are at 1e-15 or below (E, A, B, C, R10). It grows
  smoothly through the real leg, about as max|W_05| does, with no jump at a station or at a leg boundary. R10 (1.6e-15)
  is below C (2.8e-15), so the arc-to-real change of leg adds nothing.
- Order 16 against 22 changes V_0 at the end by 6 orders (2.9e-16 to 5.1e-22) and W_05 by none. So the remainder in
  the radius is not the source, as the unchanged `d2check` says.
- The finite differences are not the noise: ±1 against ±2 central quotients agree to 5.4e-13 at the end, 3.9e-16 at D
  and 1.6e-24 at C (`logs/station_fdnoise.log`), far below the gap.
- A simple displacement along x_5 does not explain it: (box - FD)/(d²V_0/dx_5²) per row at the end is not one number
  (spread 22 x the median; `station_shift.py`, no planted control, not relied on).
- Forecasts for A, B, C and R10 hit; R30 (60% for 1e-13 to 1e-11) missed at 5.3e-14 (`forecast.md`).

**Where this leaves the cause.** The 5e-9 relative offset of the mixed outer × inner second variations is made inside
the real leg, where |W| grows from 1e13 to 1e19, not at the start, not in the ray or arc, not in the chart term, H,
the order of the remainder, delta or the box width. The relative gap grows with |W|, as a bias that the transport
amplifies. The box midpoint of a set whose radius is 500 to 1000 x |W| is meaningful only to a small fraction of the
radius (the offset is 1e-11 of it), and the finite differences' quotient is exact to 1e-13 here; so either the box
midpoint of W_jk carries a rounding or averaging bias of the mixed source term (D2F[V_j, V_k] assembled with radii), or
the differences do. Not tested: the box with the mixed source term replaced by the finite differences' own over the
real leg (117 steps, 840 s), which needs t5's word. The certificate does not rest on the midpoint.

## Proposed findings row

*certified*: Theorem A(5) at the second echoing zero (3.661910241, 1.102974183), box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵), H0–H3, sets
check and frame test 6 of 6 hold; covering 476 discs, 19.5 h. `crosscheck 5`'s 1.3×10⁻⁵ is float64 rounding in
`inner_np` (mp code at 30 and 40 digits: |J| ≤ 4×10⁻²¹ and 5×10⁻³¹ at p̂; t5's separate series certificate contains
the zero). `d2check` fails by a fixed offset in directions k = 4, 5 (5×10⁻⁷ |FD|), not from the step; cause not found.
Conditional on Braaksma's theorem. proof/A_lemmas_M.md 7.3, data/excited_echo_zeros_M5.csv.

## Proposed issue comment

Theorem A(5) is certified at the zero of the second echoing solution, (A, ω/ω∞) = (3.661910241, 1.102974183), M = 5,
conditional on Braaksma's theorem. Box (10⁻¹⁶, 10⁻²⁴, 10⁻²⁵) with Krawczyk margins +0.969 to +0.991; H0, H1, H2 (22
rows, 476 discs), H3 (ρ₆ₐ 0.12675) and the sets check hold; the frame test passes 6 of 6. `crosscheck 5`'s disagreement
(1.3×10⁻⁵) is float64 rounding in `inner_np`: an mpmath code reaches |J| ≤ 4×10⁻²¹ at p̂ (30 digits). Open: `d2check`
fails by a fixed 5×10⁻⁷ offset in directions k = 4, 5, not from the step; the rigorous enclosure contains the finite
difference. No other machine. Branch `wip/i360-echo-m5`, section 7.3, `data/excited_echo_zeros_M5.csv`, raw
`I360-dh170/echo_zeros_M5/`.

## Cause of the d2check failure, fix and rerun (25 Dec, 07:00 to 09:15 UTC; t5's seed and amplification tests first)

**Seed test (no float64 conversion found on the mixed pair at 1e-15).** Places where a value becomes float64, with the
reason they do not matter: `certify_M_lohner.py:180,189` and `certify_M2_lohner.py:356,364,372` (the Q frame through
float64 `qr_pivot`, made rigorous afterwards, midpoints untouched); `certify_M_lohner.py:363,425-471` (checkpoint
`float.hex`, exact); `numerics_run` 261-273 (step size only); `certify_M2_fd.py:111,125,217,245,248` (D2, T, Dg, Gamma
rounded to float64 for the d2check inputs, 1e-16, not amplified); `certify_M_sys.py:341,345,381,382` (`float(r0)` for
term counts); `W0_STR = "1.64389375"` is exact. **Amplification test:** seeds of 1e-15 in the start grow by a factor of
about 1 over the real leg, not 1e3 or more, so the amplification reading is wrong.

**Cause.** In python-flint 0.9.0 the product of two `acb_series` / `acb_poly` whose coefficients carry a relative radius r
does not have the product of the midpoints as its midpoint: it moves by about 2e-9 r (2^-30 r), tested for r = 1e-16
to 1e-3 (`mulmid.py`). A python loop of ball products moves nothing. In the box the V(X) columns of the outer
directions 0 and 1 have a large relative radius, because W's relative radius is 500 to 1000, so the midpoint of H for
the mixed outer x inner pairs moves by about 5e-9 relative. The enclosure is not affected: every moved midpoint stays
inside its ball (offset at most 1.5e-11 of the radius). Only the midpoint form of `d2check` sees it.

**One step (R30 state, step 31, h 1.26e-2, `step_probe*.py`).** Box against the finite difference 1.47e-14; the same
step in point arithmetic against the finite difference 7.5e-18 (FD +-1 against +-2 6.8e-22). The ball X alone moves H
by 8e-25, the ball V(X) alone by 1.47e-14; JX cW is unaffected (3.5e-24). Per-step local error of the box against the
finite difference from its own state (`real_local.py`, 150 entries): 1.5e-17 at step 1, 5e-16 at 10, 1.6e-14 at 36,
7e-14 at 61, 6.6e-13 at 82; sum 8.8e-10 against the end gap 6.7e-10.

**Fix (`certify_M2_lohner.py`, `_centre_W`, `_zero_mid`).** The centre of the new W is formed in point arithmetic from the
midpoints of X, V(X), the remainders and cW. `JW - centre` still goes to the q part, whose midpoint was the moved one,
so `c + Q q` kept the ball midpoint; `_zero_mid` therefore puts the q part's midpoint into its radius (same set, so
rigorous). `--mutate=ballmid` restores the old centre and the old q.

| Run (real leg from the stored arc end, order 22, orders [28,22], steps [2336, 999, 117]) | W05 end gap vs FD | d2check |
|---|---|---|
| stored box (ball midpoints) | 6.7e-10 | exit 1, worst midpoint ratio 122 |
| centre fixed, q not zeroed (`j22fix`) | 2.0e-10 | exit 1, worst ratio 309 (forecast pass, missed) |
| centre fixed and q midpoint zeroed (`j22fix2`) | 6.7e-26 (control x(1+5e-9): 5.0e-9) | exit 0, worst ratio 1.33e-4, 0 of 126 over 1, thresholds unchanged |
| `--mutate=fd` on `j22fix2` | | exit 1 (fires) |

The ratio of the worst entry in the `j22fix2` run is 1.33e-4 (deviation / tolerance); the remaining entries are lower.
The enclosure radii are those of the stored box to the digits printed (mixed pairs 500 to 1000 |FD|).

**What this box is.** The ray and arc legs are those of the stored order-22 run (unfixed code); only the real leg was
rerun with the fix, from the arc end (gap there 2.8e-15). The enclosure of the real leg is the same set as before, so
nothing in the covering or the sets check changes; the stored box `data/A_M2_box_M5_s2b_1e-16.json` is not replaced. A
full rerun with the fix (about 14 h with ray and arc) needs t5's word. Forecasts and scores are in `forecast.md`
(the first fix's forecast of a pass was missed; the second fix's forecasts hit, the end gap better than forecast).

### Notes for t5 (25 Dec, 09:25 UTC): data file, hybrid box, old enclosures, amplification

- **Amplification:** the amplification reading (a 1e-15 seed grows by 1e3 or more) was wrong: seeds of 1e-15 grow by a factor of about 1.
- **Which data file the theorem uses:** `theorem_A_sets_M5_s2.py` takes `data/A_M2_box_M5_s2b_1e-16.json` (the stored order-16 box, 737 s,
  orders [28, 16], made with the ball-midpoint centre). It is unchanged. The full rerun writes a new file,
  `boxes/box_M5_s2b_1e-16_fix.json` (raw), and a branch change would point `T.CERT[5]` at it. `sets_on_new.py BOX RAWCLONE --selftest` runs the
  same sets check, with its five mutations, on any box file; on the hybrid `j22fix2` box it passes (09:14 UTC).
- **The hybrid box (`j22fix2`):** the ray and arc legs (2336 and 999 steps) are those of the order-22 run `j22` with the ball-midpoint centre; only the
  real leg (117 steps, 1065 s) was rerun with the fixed code from the arc end (W05 gap there 2.8e-15). It is a test, not a record: the full
  rerun replaces it.
- **The old enclosures stay valid:** the shifted midpoint lies inside its ball (offset at most 1.5e-11 of the radius), so each old ball contains the
  true value, and the fixed code puts the same set around another centre. Radii of the three boxes at the end (q 2.280e-22, V 4.314e+03, W
  1.205e+26 stored and hybrid, 1.192e+26 for `j22`) agree to 1%, so the Krawczyk test, lemmas 6a/6b and the sets check
  do not depend on which box they read. Only `d2check`'s midpoint form changed.
- **Controls at the box level:** the real leg from the same arc end with `--mutate=ballmid` (`box_ballmid.py`, ckpt key patched, 485 s) gives
  d2check exit 1 with the stored box's numbers (ratios 122/114/91/55, 24 entries over 1) and a W05 gap of 6.74e-10; the fixed code gives exit 0,
  worst ratio 1.33e-4, gap 6.7e-26. `mulmid.py` (solver/proof, exit 0; `--mutate=shift` and `--mutate=enclose` exit 1) pins the python-flint
  behavior: series and polynomial products move a midpoint by 2.7e-9 of the relative radius at most, a python loop of ball products by 0, and every
  product ball contains the exact products of random points.
- **Full rerun:** unit `i360s5-boxfix`, started 09:14:54 UTC, nice 10, one process, certify_M2_lohner.py sha256 fe66dd20..., python-flint 0.9.0, FLINT 3.6.0
  (`boxes/box_M5_s2b_1e-16_fix.env`); `fullrun.sh` ends with d2check, d2check --mutate=fd, the selftest and `sets_on_new.py --selftest`, rc in `steps/fix_*.rc`.

### Full rerun with the fixed code: done 15:19 UTC, d2check passes unchanged

Unit `i360s5-boxfix`, 09:14:54 to 15:19:04 UTC (box 21839 s), certify_M2_lohner.py sha256 fe66dd204d97f7b6510a7b336dbc64287fd06ccb04c3c2cb0fe3843f54e2e421,
python-flint 0.9.0, FLINT 3.6.0, orders [28, 22], steps [2336, 999, 117], new file `data/A_M2_box_M5_s2b_1e-16_fix.json` (raw: `boxes/box_M5_s2b_1e-16_fix.json`).

| Check on the new file | Result |
|---|---|
| d2check (thresholds unchanged) | exit 0; worst midpoint ratio 1.39e-4; 0 of 126 entries over 1 (stored box: exit 1, ratio 122, 24 entries) |
| d2check --mutate=fd | exit 1 |
| certify_M2_lohner.py selftest | exit 0 |
| sets check (theorem_A_sets_M5_s2 inputs, `sets_on_new.py --selftest`) | PASS; centre, kbox, six_a, wide mutations fail as before |
| end constants against the stored order-16 file | q radius 2.280e-22 and V radius 4.314e+03 equal; W radius 1.192e+26 against 1.205e+26 (1.1%); centre c equal to 6e-62; V to 5e-27 relative |

`theorem_A_sets_M5_s2.py` still reads `data/A_M2_box_M5_s2b_1e-16.json`; pointing it at the `_fix` file is t5's choice (the sets check passes on both).
Forecasts and scores: `forecast.md` (all hit except the time, 8.8 h forecast against 6.07 h).
