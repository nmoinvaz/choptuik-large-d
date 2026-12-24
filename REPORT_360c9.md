# Pilot of the point certificate at nine harmonics, Theorem A(9) (#360)

## Verdict

A certificate at M = 9 looks affordable but is not shown to pass. No box run has gone to the end of the path.

| item | answer | how known |
|---|---|---|
| settings | Taylor orders 32/20, rho = xi1 = 0.15, r0 = 0.049, 384-bit start data | pilots and estimates |
| box | h = 1e-24 outer; inner 1e-40, 1e-43, 1e-45, 1e-46 | inner widths are a guess |
| one box on dh610 | 29 h (24 h at 32/18) | extrapolated from M = 7; 32/20 s/step interpolated |
| whole kit on dh610 | 32 h with five boxes together, 60 h with the main box first | same |
| total | about 160 core-hours | same |

What could still fail:

- The second-order term of the interval test. It was not measured.
- The growth of V0 past ray t = 0.19, and the arc leg, which no M = 9 box run has entered. The estimate lets V0's
  radius, taken relative to M = 7's, grow 3e2 times more at 32/18 before a row of the test reaches 1; at 36/20, 6.7e4.
- The inner widths. The width rule needs the 40 finite-difference points; one was run.
- The 0.15 arc's margin to the nearest singularity of y+. At arg 0 the root test gives 12 (in u), the ratio method
  puts it at |u| = 40.5 against the arc's 44.4.
- The corner points at delta = 1e-24, and the kit end to end.

## t5's forecast, scored

| forecast | result | score |
|---|---|---|
| 28/16 gives centre \|q\| above 1e-40 | 2e-49 at 400 steps; estimated 1.5e-36 at the path's end | wrong at 400 steps; holds at the end, by estimate |
| 28/16 is not enough | estimated to fail on V0 and the first-order term (not run to the end) | holds, by estimate |
| 32/18 is enough | estimated end \|q\| 1.3e-43 | not tested; 32/20 is safer for V0 |
| 1.8 times M = 7's s/step | 2.7 (32/18), 3.2 (32/20) | wrong |
| about 7 h a box on dh610 | 24 to 29 h | wrong |

## The five steps

1. Zero. 606 s per evaluation at 256 bits, 853 s at 320. Full step 1.87e-32 (outer) after two evaluations at rho 0.11,
   then 1.16e-57 at 320 bits. The path rho = 0.15 gives the same zero (full step 6.18e-54). The units allow 0.15.
   The ten values are in `p6.txt`.
2. Singularities. At the 0.15 arc the root-test distance falls from 31.6 (arg u = -1.96) to 12.0 (arg 0). The
   estimators disagree elsewhere and at smaller radii. A rerun with
   mpmath's exponential in place of numpy's prints the same 0.15 lines. At radius 0.12 and below the two runs' ratio
   positions differ by 3% to 96%, although max|y| agrees to 5e-13, so those positions mean nothing.
3. Start data. Step (i) holds at r0 = 0.049, arg 5pi/16, N = 211, k = 40, contraction at most 0.363, at 384 bits. It
   fails at 256 and 320.
4. Pilots, 400 steps (ray t = 0.0505), h = 1e-18:

| orders | centre \|q\| | V0 radius | W radius | s/step |
|---|---|---|---|---|
| 20/12 | 2.00e-34 | 4.55e-21 | 5.80e-16 | 6.62 |
| 28/16 | 2.35e-49 | 5.48e-28 | 5.78e-16 | 8.49 |
| 32/18 | 2.40e-56 | 1.47e-31 | 5.78e-16 | 12.29 |

   The s/step column includes the start data and, at 32/18, a pause by another session's process. The cost estimate
   uses the longer runs (`logs/estimate.out`).
5. Verdict: above. New finding: the first-order term of the test lies in the outer columns, so it scales with h / w_i.
   h is free for a point certificate. At h = 1e-18 it is estimated near 3e3, at h = 1e-24 near 3e-3.

## Commits

Branch `wip/i360-cert9`, base a0321d20.

| commit | title |
|---|---|
| ad1afde6 | proof: add M = 9 planning tools for singularities and the chart centre |
| 91ce6d05 | proof: say when m9_pilot.py's chart is precise enough |
| 97e2c48f | proof: use portable elementary functions in m9_pilot.py |
| 3ea97b9f | SOFTWARE: count m9_pilot.py in the folder list |

The last commit adds this report as `REPORT_360c9.md`; drop it at merge. Raw output: folder `I360-macm3-m9cert` of the
raw-data repository (pushed to its main).

## Commands

Run from `solver/proof` with one thread each. Full command lines are the `cmd:` line of each log in `logs/`.

| command (log) | exit | decisive line |
|---|---|---|
| `m9_pilot.py control` (control_after) | 0 | loop miss 0.417 at the point found; control PASS |
| `m9_pilot.py control --mutate=sign` (control_after_mut) | 1 | control FAIL |
| `m9_pilot.py probe --M=9` (probe9) | 0 | 478 s; distance 12.02 at 0.15, arg 0 |
| same, after the portable-function change (probe9_after) | 0 | 810 s; the 0.15 lines are identical |
| `certify_M2.py box 7 --pilot=400`, 28/16 (m7_o28) | 0 | centre q 4.34e-47 |
| `compare_o28.py` ours, stored (compare_o28) | 0 | 13 entries compared; differing: none |
| `compare_o28.py ... --mutate` | 1 | differing: centre_q |
| `m7_zero_mp.py run --M=9 --rho=0.11` (newton_p4) | 0 | it 1: full step outer 1.87e-32 |
| same, 320 bits (repeat320) | 0 | full step outer 1.16e-57 |
| same, `--rho=0.15` (rho15) | 0 | full step outer 6.18e-54 |
| `... --rho=0.10 --mutate=coupling` (flip10) | 0 | full step outer 1.44 (required above 1e-3) |
| `... --rho=0.11 --mutate=coupling` (flip) | 143 | stopped by me after 51 min, no evaluation finished |
| `certify_M.py startcheck 9` (startcheck9) | 1 | contains the series values: False |
| `CERTIFY_M_PREC=384 certify_M.py startcheck 9` (startcheck9_384) | 0 | True, max difference 4.9e-95 |
| `certify_M2.py box 9`, 320-bit start data (m9_o32_prec320_fail) | 1 | fixed point not verified |
| `prec384.py certify_M2.py box 9 --pilot=400` (m9_o20, o28, o32) | 0 | table above |
| `m7_zero_mp.py check --M=9`, rho 0.15 (kit_centre) | 0 | CHECK PASS: 6.18e-54 against 1e-20 |
| `certify_M2_fd.py run 9 --k=0` (fd9_k0) | 0 | 533 steps, 998 s |
| `margins.py`; `--mutate=noY` (margins) | 0; 1 | PASS; FAIL |
| `split.py`; `--mutate=swap` (split) | 0; 1 | PASS; FAIL |
| `eta_r0.py 9 p6.txt 0.049 0.045` (eta_r0c) | 0 | 2.47e-37 against the box runs' 2.47e-37: PASS |
| `eta_r0.py ... --mutate=c` (eta_r0c_mut) | 1 | 4.94e-37: FAIL |
| `growth.py`, six orders and settings (growth*) | 143 | stopped by me; histories kept |
| `wrap_prose.py --since origin/main` | 0 | 0 of 184 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 1797 links checked, 0 broken |
| `make_doc_index.py check`, after `write` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 305 tracked CSVs |
| `check_la_sites.py` | 0 | 0 sites left |

`first_order.py` and `estimate.py` are estimates, not checks. No CSV was added. No script needs `np.longdouble`.

## The kit

`kit/kit_m9.sh` (also in the raw folder). It is untested end to end: only the centre check and one finite-difference
point ran at M = 9. First change `fixed_point_M.run_M`'s precision from 320 to 384. Then, from `solver/proof`, with
RAW the raw-data clone and OUT a new task folder in it:

```sh
cp $RAW/I360-macm3-m9cert/kit/M9_zero_mp.json $OUT/
JOBS=10 bash $RAW/I360-macm3-m9cert/kit/kit_m9.sh $OUT inputs
bash $RAW/I360-macm3-m9cert/kit/kit_m9.sh $OUT main      # 29 h; decides whether to go on
JOBS=4 bash $RAW/I360-macm3-m9cert/kit/kit_m9.sh $OUT runs
bash $RAW/I360-macm3-m9cert/kit/kit_m9.sh $OUT checks
```

`PY` names the Python to use. To finish in 32 h, start `main` and `runs` together.

### What refuses M = 9 in `m7_c2_kit.sh` (not changed)

- Fixed M = 7 file names, the argument `7` in every call, and the glob `M7_`.
- Loops and `delta()` cover k = 0..7; M = 9 needs 0..9.
- M = 7 widths (three inner widths, M = 9 needs four), pilot point `72`, expected strings and D2 counts.
- `CAP_BOX` defaults to 6 h.

In the scripts it calls: `krawczyk --hier` has no M = 9 entry; `start_data_M` sets 320 bits; `FPM.ZEROS` stops at
M = 5; the width rule's grid stops at 1e-40. The full list, 15 items, is in `kit_refusals.md`.

## Wrong or incomplete in the repository (nothing changed)

- `proof/A_certify.md` 12.1 gives u* = 9.6746 e^{-2.1198 i}. A loop around it returns y+ to itself (miss 1.8e-14),
  so it is not a branch point there. A loop around 9.674 e^{-2.2044 i} misses by 0.417. Then xi* = 0.3215 e^{1.1022 i}.
  The probable cause is the ray bisection in `solver/proof/lemma6b1_estimate.py`. `proof/B3_scope.md` line 767 quotes
  the same angle. `lemma6b1_estimate_M.py` and `n0_branch.py` use the same method and were not checked. I did not trace
  what else depends on the angle.
- `notes/P6_scope.md` 2.7 says the M = 9 path does not reach xi1 = 0.15, because the step size collapsed at 0.12.
  At the sharpened zero, rho = xi1 = 0.15 integrates (363 and 170 steps) and returns that zero. The run that collapsed
  (`out-360n/logs/tune_r12.log`) started at the M = 7 zero's (A, w). I infer that is the cause; I did not rerun it.
- A run record of `m7_zero_mp.py run` keeps Dg to 20 digits, too few for a certificate's chart. `check --out` gives
  full precision.

## Not done

- No full box run, and no M = 9 run past ray t = 0.19.
- Inner widths not taken from the width rule; 39 of 40 finite-difference points not run.
- Orders 32/20 not run.
- The M = 7 long pilot was stopped at arc t = 0.53, so its end |q| was not compared.
- The covering of Theorem A(9) was not studied.

## Proposed text for notes/P6_scope.md 8.8

```markdown
### 8.8 A certificate at M = 9: what it would take

Pilots only, nothing certified (raw `I360-macm3-m9cert/`; `solver/proof/m9_pilot.py`). All numbers are numerical
evidence.

- **Zero.** Full Newton steps at 320 bits end at 1.2×10⁻⁵⁷ (outer) on the path 0.049, 5π/16, arc 0.11. The arc of
  radius 0.15 gives the same zero (full step 6.2×10⁻⁵⁴), so the certificate's path can be used. §2.7 says the path
  does not reach 0.15. Its run that collapsed at 0.12 started at the M = 7 zero's (A, ω), not at this zero.
- **Start data.** Step (i) holds at r₀ = 0.049 with N = 211, at 384 bits. It fails at the 320 bits that
  `fixed_point_M.run_M` sets, so a certificate needs that line changed.
- **Orders.** After 400 steps the centre's max|q| is 2×10⁻³⁴ at orders 20/12, 2×10⁻⁴⁹ at 28/16 and 2×10⁻⁵⁶ at 32/18.
  At jet orders 20 and 22, V₀'s radius sits on a floor set by the start data's Cauchy bound (sup|η| / c, c = 10⁻³).
- **Outer width.** The first-order term of the interval test is in the outer columns, so it scales with h / w. With
  h = 10⁻¹⁸ it is estimated at about 3×10³ at the end of the path, and with h = 10⁻²⁴ at about 3×10⁻³.
- **Cost, extrapolated from M = 7.** One box run on dh610 at orders 32/20 takes about 29 h (24 h at 32/18; the s/step
  of 32/20 is interpolated). With all five runs in parallel the kit takes about 32 h, and with the main box first 60 h.
- **Not known.** The inner widths (guessed; the width rule needs the 40 finite-difference points), the second-order
  term, the arc leg at M = 9 in the box run, and the growth of V₀ past ray t = 0.19. The covering of Theorem A(9) was
  not studied.
- **Singularity margin.** At arg 0 the root test puts y₊'s nearest singularity 12 (in u) from the arc |u| = 44.4. The
  ratio method puts it at |u| ≈ 40.5, about 4 inside the arc. The margin of the 0.15 arc is therefore not established.
```

## Proposed findings row

```text
M = 9 point certificate, pilot (numerical evidence): zero to a full step of 1.2e-57, same on arc 0.15; start data needs 384 bits; outer width 1e-24; orders 32/20 cost about 29 h a box on dh610 (from M = 7), 32 h for five together. Inner widths, second-order term, arc leg and the arc's margin to a singularity of y+ are untested.
```

## Proposed issue comment

**Point certificate at M = 9: what it would take** (numerical evidence, nothing certified)

- The zero is known to a full Newton step of 1.2e-57, and the arc-0.15 path gives the same zero.
- Start data needs 384 bits; `run_M` sets 320.
- The outer width must be about 1e-24, not 1e-18.
- At orders 32/20 one box takes about 29 h on dh610, extrapolated from M = 7. The kit takes 32 h with five boxes
  together, 60 h with the main box first.
- Untested: inner widths, the second-order term, the arc leg, and the 0.15 arc's margin to a singularity of y+.
- Separately: `proof/A_certify.md` 12.1's branch-point angle should be -2.2044, not -2.1198.
