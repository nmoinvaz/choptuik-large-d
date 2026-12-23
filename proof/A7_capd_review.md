# Independent review of the CAPD check of Theorem A(7) (#360)

Reviewer: a Claude session (Sonnet 5.5) on x86-64 Linux (dh170-fedora, python-flint 0.9.0, mpmath 1.3.0), for t5,
2026-12-23. Reviewed: [A_lemmas_M.md](A_lemmas_M.md) §6.2 (the CAPD paragraphs) at origin/main dfb581ba,
`solver/proof/capd_flow/` at the same commit, and the raw folders `I360-dh370/capd7/`, `I360-mac-capd/` and
`I360-win2/m7_cert015/cover/`. Review code: `solver/proof/review_360/capd_field_check.py`, `capd_krawczyk_check.py`,
`capd_path_taylor.py`, `capd_cover_recount.py` and `capd_readback_check.py`; none imports from `capd_flow/`,
`box_test.py`, `flow_io.py`, `validated_int.py` or the certificate. CAPD is not built here: nothing below runs the
integrator, so what it did is read from its logs and its saved sets.

## Verdict

**No error found; the claim stands as written: a zero of the selection rule exists in p̂ + T X′, exactly one there, and
J is non-singular on it (*certified*, trusting CAPD and its build).** The field is the one of §1, my own Taylor path at
60 digits lies inside every stop's box, my own Krawczyk test reproduces the 16 shares, and my own recount of the
covering gives 613, 601, 12, 0 and 6.76.

There are three *should fix* items. `box_test.py zero` takes X′ from `chart.json` alone, and passes with X′ two and a
thousand times wider than the C¹ run covered (finding 1). The logs' decimals are narrower than the hull I rebuild from
the saved exact sets, by about 10⁻⁷ of a half-width in the state and up to all of it in some derivative entries; I
cannot tell whether my reading of the set files or the log is at fault, and the Krawczyk test passes on either
(finding 2). And the controls of the covering never reach the `end` comparison (finding 3).

What I could not do: run CAPD, so the integrator's arithmetic and its set classes are trusted as the text says, and
read the C++ library's source, so the one relabeling of the time at a stop (finding 6) is judged by size alone.

## 1. The logic

The claim of §6.2 for the box path has four parts. Each has a check in the text and a second look here.

| part | what the text rests on | my second look | result |
|---|---|---|---|
| the equations are §1's | `field_check.py`, M = 1, 3, 5, 7 at 3×10⁻⁵⁰ (needs the CAPD binary) | derived from §1, against a literal transcription of the C++ at M = 7 and 5, 20 points each (item 1) | agree to 2.5×10⁻⁸¹ and 4.1×10⁻⁸¹ |
| the flow from p̂ to arc8 is right | CAPD, 192 bits, order 60 | my own Taylor path, 60 digits, inside every stop's box (item 2) | 10 stops × 51 inside |
| the derivatives over X′ are right | CAPD C¹, 128 bits | central differences of my path against the JAC columns (item 2) | see 3.2 |
| K(X′) ⊂ int X′ | `box_test.py zero` | a second Krawczyk test from the definition (item 3) | all 16 shares agree |
| p̂ + T X′ ⊂ the stored certificate's box | `box_test.py inside` | the formula re-derived, all margins ≥ 1000 (item 4) | agree |
| the covering rows | `run_full.py` verdicts, 613 stops | recount from the raw logs (item 6) | 613, 601, 12, 0, 6.757 |

## 2. Findings

Ranked: error, should fix, note. I found no error.

**1. Should fix. `box_test.py zero` does not tie X′ to the runs.** It reads X′ from `chart.json` and the point and C¹
logs from their paths, and it checks nothing that says the C¹ run's X′ (the `r0` lines of `c1.txt`) is that X′. With
`chart.json`'s X doubled and multiplied by 1000 the test still exits 0 (`probe/chart_x2.json`, `chart_x1000.json`;
`logs/bt_zero_chart_x2.log`, `bt_zero_chart_x1000.log`). In the stored case the two are equal: `c1.txt`'s `r0` is
1e-28, 1e-34, 1e-35, 1e-36 to the digit, and my own test reads them from `c1.txt` and passes. So the stored claim holds.
A certificate made with a wider chart X′ than the run covered would pass the same way, and its Jacobian enclosures would
cover less than the test assumes. Fix: read `r0` from the start file named in the log header and require X′ ⊆ it, and
require the logs' start `p` to equal `chart["p"]`. This is the input a wrong certificate could have that `box_test.py`
still passes. Two other inputs pass too and are harmless: J(0) ≡ 0 (my `--mutate=zeroJ`: the test sees only that J(0)
is small, not what it is) and an exchange of the columns of equal width (A and ω, or B₃ and C₃: exit 0 in
`logs/bt_zero_swap01.log` and `swap23.log`; unequal widths, 0 with 2, exit 3). The exchange is a symmetry of the box and
changes nothing proved.

**2. Should fix (open). The log is narrower than the hull of the saved set.** `out_box/sets/box_point.set` and
`box_c1.set` hold the exact sets at arc8 (base 8, x + C r0 + B r, and D + Cj R0j + Bj Rj). `capd_readback_check.py`
rebuilds their hulls with exact fractions and compares them with the logged decimals (which are rounded outward, so
they should contain the hull):

| run | intervals | log contains the rebuilt hull in | largest shortfall of a side | as a share of the half-width |
|---|---|---|---|---|
| point BOX | 51 | 0 | 2.2×10⁻⁴⁴ | 1.00 (in w, the log is a point; the hull has 3.5×10⁻⁴⁵ width) |
| C¹ BOX | 51 | 0 | 8.4×10⁻²⁴ | 0.997 |
| C¹ JAC | 408 | 0 | 4.7×10⁻⁷ | 1.00 |

The shortfall is two sides of 1.5×10⁻⁴⁵ in each point-run component (for example 4.326×10⁻³⁸ in the log against
4.3260×10⁻³⁸ in the rebuilt hull, relative 7×10⁻⁸). The layout I read is exactly right for the centre and for the
widths to 7 digits, so the fault is either in a term I cannot see (CAPD's `operator Vec` may not be the plain sum) or
in the log. I could not tell which without CAPD's source. The conclusion does not depend on it: my Krawczyk test on the
saved sets' hulls passes with the same J(0) shares and the derivatives' share at most 5.6×10⁻⁵ of X′ (against 3.7×10⁻⁵
on the logs; `logs/kraw_sets_none.log`), a factor 10⁴ from failing. Fix: have `capd_flow` print the hull of the saved
set with an independent routine, or find the term.

**3. Should fix. No control of the covering reaches the `end` stop.** `run_full.py`'s `control_box_*` runs miss at the
first stop of the box path (`ray0.056`) and are halted there (`"miss"`), so no mutation is judged at `arc8` against the
stored run, where J(0) is formed. The `box_check` at the end is not tested by a failing input; my `capd_path_taylor.py
compare --mutate=eq|start` fires at all stops (exit 3).

**4. Note. A check the text names has no control that I can run here.** `field_check.py` needs the CAPD binary
(`build.sh`), so a reviewer cannot rerun it, and its controls (sign, 2 + 10⁻¹²) were not rerun. My transcription at
M = 7 and 5 (with its four controls, exit 3 each) covers the C++ source, not what CAPD's automatic differentiation does
with it.

**5. Note. The resume path and the scales override have no control.** All stored logs say "from the start set", so
the code that resumes from a saved set was never run for the stored results. A resumed run takes `scales` from the file
and overrides `--kv` and `--kc`; the power-of-two check of `capd_flow.cpp` (before `readStart`) is not applied to
them. The scales in the saved sets are 1/8 and 128, as the text says.

**6. Note. One narrowing point.** After a stop, `set.setCurrentTime(S)` replaces the interval time by the point S once
`end ⊇ S` is checked (`capd_flow.cpp` l. 577–580). It is sound if the last step used the interval step S − t, which I
cannot read without CAPD's source. The time enters the field through u = r e^{−iφ₀}; a relabeling error of order
2⁻¹⁹⁰ times the field is far below the radii I see (1.3×10⁻³⁶ in the point run at arc8, 2.6×10⁻¹⁵ in the C¹ run), so
no verdict can change (by size, not measured).

**7. Note. `r0kept 0` in the C¹ log's STOP lines** from `ray` on shows CAPD's factor reorganization moved r into r0.
It is a diagnostic, not a check, and `--reorg=off` exists.

**8. Note. The summary's `worst_ratio 3.2e125` at `box_c1 ray0.056 w`** is a ratio against the step (i) second
implementation's enclosure, designed to overlap only; the Krawczyk test decides. Nothing is wrong.

**9. Note. Two readers share code.** `flow_io.py` and `box_test.py` share `review_189/stored.py`; my recount reads the
logs and jsonl with its own parsers and agrees on all 613 stops, so the sharing does not matter here.

## 3. Second implementations and extra runs

### 3.1 The equations (item 1)

I derived the system from §1 in (P, V, c, w) and τ = log u, by hand, and wrote it into side A of
`capd_field_check.py`: with Q = V + (1 + s) P, W = V + [c Q], E = [P²]/2, G = −(2 + s) Q − (1 + s) W + [[C E] P],

  dP/dτ = −W/2, dV/dτ = −(u (W + [c W]) + G)/2, dc/dτ = −z [C E]/2, dw/dτ = 0.

Side B is `capd_flow.cpp` lines 112–224 copied statement by statement into mpmath, with its index arithmetic, its
scaling by KV = 1/8 and KC = 128 and its ray and arc factors. It is a transcription, not the C++. Twenty random points
per M (10 ray, 10 arc), 80 digits:

| run | exit | M = 7 | M = 5 |
|---|---|---|---|
| clean | 0 | 2.5×10⁻⁸¹ | 4.1×10⁻⁸¹ |
| sign of [[C E] P] | 3 | 1.9×10⁻² | 8.6×10⁻³ |
| the 2 → 2.000001 | 3 | 6.8×10⁻⁸ | 4.8×10⁻⁸ |
| half the square dropped | 3 | 1.8×10⁻² | 5.7×10⁻² |
| C = c (the 1 dropped) | 3 | 7.2×10⁻² | 8.1×10⁻² |

The line-by-line reading found no difference between the two.

### 3.2 The path (item 2)

`capd_path_taylor.py` integrates by Picard Taylor series (python-flint `acb_series`, order 56, 384 bits, tol 10⁻⁷⁵)
from the midpoint of `kit/box_1e-28/point.txt` along the ray (4000000/11881 → 15625/49 → 400/9, φ₀ = 5π/8, u
decreasing) and the arc |u| = 400/9 to the real axis. Pilot of the first leg with a forecast: 2 steps, 4.5 s, all 51
inside at ray0.056, as forecast. Full path: 310 s, 37 arc steps.

| run | exit | result |
|---|---|---|
| centre against `box_point.log`, 10 stops | 0 | 510 of 510 inside; closest to an edge 0.082 radii (at ray0.056), 0.84 elsewhere |
| the field with the 2 changed (`--mutate=eq`) | 3 | 50 components outside, up to 3.2×10⁴³ radii |
| Re P₁ at the start moved by 10⁻³⁰ (`--mutate=start`) | 3 | 50 outside, up to 2.0×10²⁰ radii |
| central differences, h = 10⁻¹⁴ in X′ units, columns 0 and 1 | 0 | 0 outside |
| h = 10⁻¹⁴, columns 2 to 6 | 3 | outside by 0.6 to 5.8×10⁵ radii (truncation) |
| h = 10⁻²², columns 0 to 7 | 0 | 0 of 510 outside in every column, 10 stops each |
| h = 10⁻²², the plus start of column 2 with the minus start of column 3 | 3 | 500 of 510 outside (a control) |

After these runs I routed the script's `exp` and float power through `la.py` (the repository's rule,
`check_la_sites.py`); the centre path was rerun with that code (10 stops, 0 of 510 outside; the two mutations 500
outside, exit 3). The h = 10⁻²² columns were made before the change and not repeated.

The central-difference runs need h well below each column's X′_k: the truncation error of the difference scales as
(h/X′_k)². My forecast for h = 10⁻¹² and 10⁻¹⁴ named the start's error as the cause of the misses and was wrong; the
cause is the truncation (found by the h² scaling: 1.2×10⁴ radii at 10⁻¹⁰ for column 0, 0 at 10⁻¹⁴).

### 3.3 The zero test (item 3)

`capd_krawczyk_check.py` reads the logs itself, forms J_ν = P_ν − conj(P_−ν) for ν = 1, 3, 5, 7 (8 real conditions),
takes Y as the inverse of the midpoints at 60 digits and rounds it as `box_test.py` does (17 digits; with the full 60
digits the derivatives' shares come out about 10% smaller), and tests K = −Y J(0) + (I − Y J′) X′ ⊂ int X′ in mpmath
interval arithmetic with X′ from `c1.txt`. The 16 shares agree with `recheck_mac/zero.txt` to 3.7×10⁻⁴ (its 4 digits).

| run | exit | outcome |
|---|---|---|
| none | 0 | PASS; centre shares 3.36, 1.79, 1.85, 1.85, 1.44, 1.44, 1.13, 1.14 (×10⁻³); slope 3.7×10⁻⁵ at most |
| `--mutate=shift` (the zero 2 half-widths away) | 3 | FAIL |
| `--mutate=loose` (largest derivative widened by its size) | 3 | FAIL |
| `--mutate=perm` (columns 0, 2 exchanged) | 3 | FAIL |
| `--mutate=tag` (J(0) from the stop before) | 3 | FAIL |
| `--mutate=zeroJ` | 0 | PASS: a probe, not a control (finding 1) |
| `--sets` (hulls of the saved sets) | 0 | PASS; slope 5.6×10⁻⁵ at most; `shift`, `loose` exit 3 |

### 3.4 Sets and the claims about them (item 4)

- `box_test.py inside` is the test size_i = X′_i + Σ_{j<2} |T_ij − C_ij| X′_j + (g₀X₀² + 2g₁X₀X₁ + g₂X₁²)/2 < X_i, with
  the same-centre string check `ch["p"] == d["p"]`; I re-derived it and it is conservative. All margins are ≥ 1000
  (X′ 10⁻²⁸… against X 10⁻¹⁵…, `logs/bt_inside.log`), the centre is the same, and `--mutate=wide` exits 3.
- "Exactly one zero" is said in §6.2 only of p̂ + T X′; of X_c it says "holds only one zero, so this one is x*" on the
  stored certificate's authority, and "Uniqueness in X rests on the stored certificate alone". The wording is right.
- The C¹ start (`box_start.py`) takes p as 60-digit decimals (an arb ball of radius about 2⁻⁵¹²), calls the second
  implementation of step (i) on the point and on the hull p + T·X as arb balls (Cauchy box 10⁻³), and forms each
  column as Σ_i T_ik × (the derivative over the hull)_i, converted to (P, V, c) with the ω term. By the mean value
  theorem over the convex hull this contains y⁺(x) − y⁺(x̂) for every x in X′ and the derivative columns at
  x̂; the soundness is the mean value inequality on the convex box, as in the covering's C¹ mode (§5.3), and the
  start values rest on step (i) at N = 171 as the text says.
- The tilt is the 50-digit decimals of the stored C, taken as exact; `inside` accounts for |T − C|.

### 3.5 Rounding and readers (item 5)

Read from the code, `capd_flow.cpp`: `mk<MpInterval>` (l. 253) reads a decimal with the lower end rounded down and the
upper end up, and `num` p/q is an interval division; `dec2` (l. 286) prints the lower end with RoundDown and the upper
with RoundUp at 50 digits; `scaleOf` divides BOX by 1, 1/8 or 128, and JAC by its row's scale, all exact powers of 2.
So the decimals are rounded outward and undone exactly in the output and in the derivative columns. The Python readers
(`review_189/stored.py` `dec_down`/`dec_up`, and mine) use exact fractions. The saved sets' base 8 numbers are exact.
Narrowing points: finding 6 and the `(rest/2).leftBound()` of l. 565 (a point interval used as a step size, sound).
Whether the logs contain the saved sets is finding 2. `capd_readback_check.py --mutate=boxlo|jachi` exits 3, as it
does on the unmutated data, so the mutations are not informative until finding 2 is resolved.

### 3.6 The covering (item 6)

`capd_cover_recount.py` reads `out_cover/logs/*.log` and `rows/*.jsonl` and the stored enclosures
(`ray.json`, `row_JJ_inputs.json`; the c components at the stored kappa = 100) with its own parsers.

| group | stops | agree | overlap only | disjoint | largest ratio |
|---|---|---|---|---|---|
| ray | 21 | 21 | 0 | 0 | 1.005 |
| rows 0 to 10 | 406 | 406 | 0 | 0 | 1.562 |
| rows 11 to 21 | 186 | 174 | 12 | 0 | 6.757 |
| all | 613 | 601 | 12 | 0 | 6.757 |

All 613 verdicts and ratios equal the jsonl's; all 51 components of 20 random stops overlap the stored enclosure
(`logs/cover_recount_none.log`, 3.4 s). Controls: one stored component shifted by 10× its radius gives a disjoint stop
(601 → 600, exit 3); the rule factor 1.5 gives 599 agree (exit 3). The text's 6.76 is my 6.757 rounded.

### 3.7 Controls named in §6.2 (item 7)

| check in the text | its control | fails for the right reason | here |
|---|---|---|---|
| row 21 first disc, sign and 2.000001 | `control_row*` | yes (50 and 43 of 51 disjoint) | not rerun (CAPD) |
| box path at ray0.056, same two | `control_box_*` | yes (450 of 459), and only there | finding 3 |
| field check sign and 2 + 10⁻¹² | `field_check.py` | needs the binary | finding 4; my transcription's four controls fire |
| stored number shifted, widened by 10⁶ | `run_full.py replay --mutate=stored\|wide` | exit 3, 5 | rerun, 3 and 5 |
| `inside --mutate=wide` | yes | exit 3 | rerun, 3 |
| `zero --mutate=shift`, `loose` | yes | exit 3 | rerun, 3 and 3 |
| the point run's `end` comparison with the stored centre | none | | finding 3 |
| X′ equals the run's X′ | none | | finding 1 |
| the resume path, the scales override | none | | finding 5 |
| the time relabeling | none | | finding 6 |

## 4. Reruns on x86-64 Linux

| command | exit | result | note |
|---|---|---|---|
| `capd_field_check.py` (and four `--mutate`) | 0 (3 each) | 2.5×10⁻⁸¹, 4.1×10⁻⁸¹ | 3.1 |
| `capd_krawczyk_check.py ... arc8 --ref=zero.txt` | 0 | PASS, shares to 3.7×10⁻⁴ of the file | four mutations exit 3 |
| `capd_path_taylor.py` centre, compare | 0 | 510 of 510 inside | two mutations exit 3 |
| `capd_path_taylor.py jac`, h = 10⁻²², 8 columns | 0 | 0 outside | one mismatch control exit 3 |
| `capd_cover_recount.py` | 0 | 613, 601, 12, 0, 6.757 | `--mutate=stored`, `rule` exit 3 |
| `capd_readback_check.py arc8` | 3 | log narrower than the rebuilt hull | finding 2 |
| `box_test.py zero ... arc8 chart.json` | 0 | PASS | `--mutate=shift`, `loose` exit 3 |
| `box_test.py inside chart.json A_M2_box_M7_fallback.json` | 0 | X′ IN X | `--mutate=wide` exit 3 |
| `run_full.py replay ... 21 row21_mp_k.log` | 0 | 14 stops, 14 agree, ratio 1.757 | `--mutate=stored` 3 (1 miss), `wide` 5 (1 overlap only) |

Forecasts, scored (the file `forecast.md` in the outputs): the leg-1 pilot (2 steps, all inside) met; the full path met;
the central differences at h = 10⁻¹² and 10⁻¹⁴ missed, with the cause named wrongly first (the start's error; it was
the truncation, scaling as h²); h = 10⁻²² met, 22 min for 24 forecast.

## 5. What I did not check

- The CAPD arithmetic and set classes (not installed; the version in the log header is 6.1.0, commit 37057e58).
- That the saved sets' hulls are what CAPD printed (finding 2).
- The reorganization (`r0kept 0`) and its soundness inside CAPD.
- Step (i) at N = 171 on the start sets: only the C¹ start's structure, not the values (the certificate's own second
  implementation is the text's check).
- The covering's runs themselves (about 4.5 h of CPU) and the five C² runs of A7_review.md.
- A resumed run's behavior (never used by the stored results).
- The chart's meaning of ω in "within 10⁻²⁸ of p̂ in A and in ω/ω∞": X′ is 10⁻²⁸ in both A and ω, and I did not check
  whether the second coordinate is ω or ω/ω∞.
- Windows and macOS builds of the integrator.

## 6. Since the review

The three *should fix* items were closed the same day by the coordinator, on the stored logs. CAPD was not rerun.

1. **Finding 1.** `box_test.py zero` now ties the runs to X′: the start file's `r0` must cover X′, the C¹ log's start
   must enclose that file's set and columns, and the point run must start inside it. At M = 7 this holds in 8 of 8, 51
   of 51 and 408 of 408 entries, and the 16 shares are unchanged. X′ doubled (`--mutate=chart`) and the start moved
   (`--mutate=start`) both exit 3. The same holds at M = 3.
2. **Finding 2: no fault.** In CAPD's source (`C0DoubletonSet.hpp` and `C1DoubletonSet.hpp`, `move`) the set returned is
   the intersection of the plain interval image with the doubleton, and what is saved is the doubleton's new
   representation, which is wider. Both enclose the solution. So a log interval may be narrower than the rebuilt hull,
   but must overlap it. `capd_readback_check.py` now tests that: every BOX and JAC interval of both runs lies inside its
   hull (exit 0). One interval moved by three half-widths (`--mutate=boxshift`) or widened (`--mutate=jacwide`) exits 3;
   they replace the two old mutations.
3. **Finding 3.** `box_test.py end --mutate=stored` moves one stored component at ξ₁ and exits 3, the unmutated run 0.
