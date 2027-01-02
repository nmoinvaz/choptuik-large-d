# held5 (#1326): the loop at D 5

Branch wip/i1326-held5, raw folder `I1326-held5-dh370` (raw3 1d6c84f). Machine dh370-fedora, float64. Results are
computed. Status words as in AGENTS.md. Started 2027-01-02 08:18 UTC. Round 2 (rebase, rewritten D 5 gain, far reading)
12:12 to 13:40 UTC.

## Round 3 (last step of the line; 2027-01-02 13:37 to 14:50 UTC; branch rebased onto origin/main e03814547)

```
distance of the whole sum (flip_wave, curve 5) from the measured gain, complex plane, D 5; # = 0.1, the bar is 0.12 (one #)
L (rest)  field
1.51      solution 2   ############################ 2.78
1.60      3.074_2.674  #################### 2.03
1.72      3.219_2.793  ############# 1.30
1.81      3.399_3.093  #### 0.37
1.83      3.399_3.056  #### 0.42
1.85      3.399_2.993  ###### 0.56
1.87      3.399_2.943  ####### 0.71
2.06      3.624_3.131  #### 0.38
2.08      3.624_3.081  ####### 0.73
2.10      3.624_3.018  ############ 1.17
2.12      3.624_2.981  ########### 1.09
2.29      3.906_3.365  # 0.11  inside the bar
2.39      4.021_3.461  ## 0.21
2.51      4.165_3.580  ## 0.17
2.60      solution 3   ## 0.16
```
Each bar is the distance of the curve-5 sum from the measured gain of that field (at the solutions the measured gain is
1). One field of 15 is inside the bar 0.12.

**Verdict.** The flip reading does not close the loop at D 5 for solutions 2 and 3 or for the held fields, and the miss
is not a noise floor. It shrinks with the rest's length L and is 0.11 to 0.21 at L above 2.2 but 2 to 3 at L below 1.7.
The small field at the reversal is small everywhere (rms 0.011 to 0.019 on curve 5), so it is not the cause. Step 3 is
again not decidable.

1. **Step 1: `sqrt(2)` and `h S/2` in `course()` hold for every n** (numerical evidence, no proof).
   `sqrt(2) phi = sigma` is the variable of the reversal formula n sqrt(2) phi = theta + s ln cosh chi for all n
   (notes/FLIP_WAVE.md section 1). It enters `course()` through the cone's field term sqrt(2) edge(a) = -0.545 at
   solution 3, and the center's clock v from that path agrees with the center's own v to 3e-3 at D 5
   (`rest_gain_held.py far`, 0.4657 and 0.5177 against 0.4657 and 0.5178; exit 0). So `sqrt(2)` is tested by a number
   that does not contain `h S/2`: the bar 3e-3 is 0.6 % of that term, the difference found 1e-4. `h S/2` cancels in that
   comparison (both sides carry it), so v does not test it. The test is the small field's rms at the reversal, where a
   wrong constant in the cone's place makes it O(1): the constant shifted by a fraction e of h S/2 gives rms 0.014 at e
   = 0 and 0.062 and 0.078 at e = -0.02 and +0.02 (curve 5, solution 3; the scan is `out-held5/r6/hs_scan.py`, minimum
   at 0). The n = 2 style alternative h S sqrt(n/2)/2 (e = +0.225) gives rms 0.58 and a whole sum 5.9 in place of 0.85:
   `flip_wave.py d5 DIR "solution 3" --mutate=hs`, which prints and writes nothing (exit 0 as a run). No change to
   `course()`: nothing to fix, no commit.
2. **Step 2, solutions 2 and 3 and the held fields** (`flip_wave.py d5`, table below; solution 3 on curve 5 is 0.853 at
   -0.005 of a turn, 0.15 from 1, bar 0.12 missed narrowly; on curve 6 0.63 from 1 with the weights 0.058 apart and a
   summand near 1000; solution 2 on curve 5 is 2.8 from 1, on curve 6 the digits are gone, summand 4e22).
   - Curve 5 against the measured gain, the bar 0.12 in the complex plane: **1 of 15** (3.906_3.365, 0.11). Of the six
     chosen fields: 1 of 6. Curve 6: 0 of 15.
   - The sum is not the same on curve 6 as on curve 5: at L 1.5 to 2.5 it is 2 to 6.4 times larger (table), where a
     reading of the loop has to give the same value on every curve. So curve 6 is no reading at D 5 for these rests, and
     the weights' own agreement (column in brackets) does not show it.
   - The small field at the reversal is small at solutions 2 and 3 (rms 0.016 and 0.014 on curve 5). It is not small
     only at solution 2 on curve 6 (0.33), where the digits are gone.
   - Rests at L 2.06 to 2.12 (3.624_*) have two weights that differ by 0.04 to 0.17 on curve 5: their sums are as good
     as the weights, about 0.1 in size.
3. **Step 3, e^(-L) or e^(-1.5 L): not decidable.** `loop_gaps.py power --D=5 --hmax=4.27 --flip=5 --bar=0.2` (13
   fields): p = 1.40, 1 sigma 0.97 to 1.87 (a spread of the rms profile), rms 0.313, which is above the bar 0.06; p over
   the fit choices 0.00 to 3.00. A planted p of 1, 1.4 and 1.5 at the fit's own noise comes back with median error 1.0,
   1.4 and 1.5: the rows do not tell 1 from 1.5. With the weights' bar at 0.05 (9 fields): p = 2.45, 1 sigma 1.88 to
   3.00, rms 0.163. Curve 6 (13 fields, bar 0.2): p = 0.24, rms 0.484. The shuffled control (L of another field) gives p
   = 0.14, rms 0.388: it fails the rms bar, but so does the unshuffled fit, so it does not separate them (exit 1 for
   all, as the fit has no rms within the bar). The unchanged `--D=4` (p = 0.87, rms 0.041, exit 0) and the unchanged
   `--D=5` (p = 3.00, rms 0.743, exit 1) reproduce. What would be needed: a reading whose sum is the same on every curve
   (here curve 6 is 2.7 to 6.4 times curve 5 at L 1.6 to 2.1), with the weights' agreement below 0.01, at 13 or more
   fields with rms below 0.06. At D 5 that needs the weight at more digits, or a reading where the sum is summed further
   than curve 5. I did not try either.

Measured = `rest_gain_held_D5.csv`; the sums are rows `whole` of `flip_wave.csv` (D 5, curves 5 and 6); the bracket is
the `error` column (what a second weight changes, over the target). "from measured" is the distance in the complex
plane; at the solutions the measured value is 1.

| field | L (rest) | measured | curve 5 whole (weights differ) | curve 5 from measured | curve 6 whole | curve 6 from measured | rms of small field, curves 5 / 6 |
|---|---|---|---|---|---|---|---|
| solution 2 | 1.51 | 1.00 at -0.00 | 2.87 at -0.21 (0.002) | 2.78 | 1e20 at -0.35 (digits gone) | 1e20 | 0.016 / 0.332 |
| 3.074_2.674 | 1.60 | 0.87 at -0.07 | 2.12 at -0.28 (0.000) | 2.03 | 13.58 at -0.22 (0.0000) | 13.05 | 0.015 / 0.017 |
| 3.219_2.793 | 1.72 | 0.74 at -0.19 | 1.55 at -0.35 (0.002) | 1.30 | 8.26 at -0.33 (0.0000) | 7.81 | 0.014 / 0.016 |
| 3.399_3.093 | 1.81 | 0.30 at +0.48 | 0.67 at +0.48 (0.006) | 0.37 | 2.51 at +0.48 (0.0000) | 2.20 | 0.011 / 0.012 |
| 3.399_3.056 | 1.83 | 0.36 at -0.47 | 0.77 at +0.50 (0.005) | 0.42 | 2.98 at +0.50 (0.0000) | 2.63 | 0.012 / 0.013 |
| 3.399_2.993 | 1.85 | 0.52 at -0.40 | 0.97 at -0.47 (0.001) | 0.56 | 4.00 at -0.48 (0.0000) | 3.55 | 0.013 / 0.014 |
| 3.399_2.943 | 1.87 | 0.71 at -0.36 | 1.17 at -0.45 (0.003) | 0.71 | 5.07 at -0.46 (0.0000) | 4.53 | 0.014 / 0.015 |
| 3.624_3.131 | 2.06 | 0.85 at +0.45 | 1.06 at +0.40 (0.042) | 0.38 | 3.12 at +0.38 (0.0000) | 2.39 | 0.013 / 0.013 |
| 3.624_3.081 | 2.08 | 1.07 at +0.50 | 1.48 at +0.42 (0.169) | 0.73 | 3.96 at +0.40 (0.0001) | 3.16 | 0.015 / 0.014 |
| 3.624_3.018 | 2.10 | 1.47 at -0.45 | 1.64 at +0.43 (0.154) | 1.17 | 5.37 at +0.42 (0.0001) | 4.52 | 0.017 / 0.016 |
| 3.624_2.981 | 2.12 | 1.80 at -0.42 | 1.91 at +0.49 (0.138) | 1.09 | 6.47 at +0.43 (0.0001) | 5.62 | 0.019 / 0.017 |
| 3.906_3.365 | 2.29 | 1.02 at +0.25 | 0.94 at +0.24 (0.057) | 0.11 | 1.74 at +0.13 (0.0004) | 1.21 | 0.013 / 0.012 |
| 4.021_3.461 | 2.39 | 1.04 at +0.17 | 0.85 at +0.16 (0.013) | 0.21 | 1.64 at +0.08 (0.0012) | 0.97 | 0.014 / 0.012 |
| 4.165_3.580 | 2.51 | 1.03 at +0.07 | 0.87 at +0.06 (0.001) | 0.17 | 1.78 at -0.07 (0.0140) | 1.43 | 0.014 / 0.012 |
| solution 3 | 2.60 | 1.01 at -0.00 | 0.85 at -0.01 (0.001) | 0.16 | 1.28 at -0.08 (0.0583) | 0.61 | 0.014 / 0.011 |

What each quoted number is: a sum is a computed reading with no error bar; the bracket is a spread of two weights, not
an enclosure; 1 sigma of p is the interval where the fit's rms profile rises by its own variance, which for these rows
is smaller than the spread over the fit choices; the planted medians are the power of the rows to tell p apart.

Commits of round 3 (on origin/main e03814547): flip_wave: read D 5 solutions 2 and 3 and held fields; loop_gaps: --flip;
the forecast score (forecast_held5.md) and this report. Time: the 15 centers took 40 min on 3 processes (4 to 9 min for
two curves), the first attempt with an uncommitted runner was discarded.

## Round 2 (after the rebase onto origin/merge/batch478 b71b37707)

```
calculated gain / measured gain (size), D 5, inner reading z 0.6 and 1, window 0.04 to 0.7 of the rest
                     old code   fixed code   far, z 1.5 and 2 (exact center)
solution 2 (h 2.96)    0.32       0.52        1.5e3 to 5.7e3 (tail grows)
solution 3 (h 4.27)    2.07       0.93        6.7 (z 1.5), 9.8e4 (z 2)
13 other fields        0.27 to 1.00 over measured with the fixed code (table below); 0 of 13 within the bar before and after
```

1. **The rebase moved nothing.** `rest_gain_held_D5_course.csv` is byte-identical. On the rebased courses the old code
   gives 0.318 (solution 2) and 2.070 (solution 3), the printed 0.32 and 2.07. The spline of ln r does not enter
   `center_flow.Solution`, so the course does not read it.
2. **0.32 and 2.07 were a defect of `gain()`, not the place of reading.** Two constants were written for n = 2: the
   shift of the cone's T (h S/sqrt(n), now h sqrt(n) S/2) and the growth rate of the tail (exp(X/sqrt(n)), now
   exp(sqrt(n) X/2), the rate the derivative line of the same expression already used). Both are equal at n = 2, so D 4
   is unchanged (text for text). `--mutate=n2` puts the old ones back and the check fails (exit 1, 2.8 against the bar
   2e-3). The exact center's own inner reading (`center_exact.as_now`, other code) on the same courses gives 1.598 and
   1.051; the fixed `gain()` with its window start at 0.05 gives 1.588 and 1.042, so the two agree to 0.01.
3. **The gain still does not follow at D 5.** Calculated over measured, fixed code, the 13 fields that are no solutions:
   0.27 to 1.00 in size (table below), 0 of 13 within 10 % and 0.05 of a turn. Solution 2 depends on where the window
   starts (size 1.30, 0.52, 1.59, 2.07, 2.40 for the start at 0.03, 0.04, 0.05, 0.06, 0.08 of the rest); solution 3 much
   less (0.57, 0.93, 1.04, 1.08, 1.12). The free-power fit of the miss now gives p = 3.00 (the bound of the fit), rms
   0.743, against p = 0.04, rms 0.337 before; a planted p of 1, 1.5 and 3 is not recovered (median error 1.0 to 2.6),
   and the shuffled control gives 2.05, rms 0.772 (exit 1 both). So D 5 decides nothing about e^(-1.5 L) against e^(-L).
4. **The far reading at ln(r/T) = 1.5 and 2 is not usable at solutions 2 and 3.** The center's clock v and size A agree
   with the held state's (v 0.4657 and 0.4657, 0.5178 and 0.5177; A equal to 4 digits; `--mutate=clock` moves the
   state's v by 0.05 and exits 1). Out there the tail grows where it is meant to be small: open 1.5e3 and 6.7 at z 1.5,
   5.7e3 and 9.8e4 at z 2; closed at the cut 0.55, 8.6e4 and 1.43 at z 1.5 (1.43 becomes 2.10 with the exact wave from
   0.2 to 0.55). So 0.32 and 2.07 are not shown to be a matter of the place of reading, and the far place is no better
   than the inner one here. My first guess, that F falls below sqrt(8/(8 - n)) = 1.265, is wrong: F at 0.55 to 0.7 of
   the rest is 1.46 to 1.68. The cause of the growth is not found. `--mutate=cone` (the center placed 0.05 off the light
   cone) moves the inner reading of solution 2 from 1.60 to 3.53 and of solution 3 from 1.05 to 1.17, so the far numbers
   are not a robust reading either.

The 13 fields (`rest_gain_held_D5.csv`; the old column is from the commit before round 2):

| field | measured size, turns | old calculated | fixed calculated | fixed over measured |
|---|---|---|---|---|
| 3.074_2.674 | 0.869, -0.074 | 0.545, -0.388 | 0.290, -0.183 | 0.33 |
| 3.219_2.793 | 0.740, -0.190 | 0.847, -0.472 | 0.225, -0.346 | 0.30 |
| 3.399_3.093 | 0.302, +0.483 | 0.948, +0.326 | 0.303, -0.343 | 1.00 |
| 3.399_3.056 | 0.362, -0.470 | 1.010, +0.345 | 0.305, -0.317 | 0.84 |
| 3.399_2.993 | 0.522, -0.401 | 1.107, +0.374 | 0.262, -0.287 | 0.50 |
| 3.399_2.943 | 0.710, -0.355 | 1.169, +0.397 | 0.195, -0.338 | 0.27 |
| 3.624_2.981 | 1.798, -0.420 | 1.837, +0.290 | 1.250, +0.367 | 0.70 |
| 3.624_3.018 | 1.470, -0.451 | 1.768, +0.274 | 0.506, +0.386 | 0.34 |
| 3.624_3.081 | 1.068, +0.496 | 1.619, +0.245 | 0.341, -0.440 | 0.32 |
| 3.624_3.131 | 0.846, +0.453 | 1.486, +0.221 | 0.437, -0.432 | 0.52 |
| 3.906_3.365 | 1.021, +0.253 | 1.783, -0.005 | 0.715, +0.354 | 0.70 |
| 4.021_3.461 | 1.043, +0.175 | 1.886, -0.099 | 0.801, +0.262 | 0.77 |
| 4.165_3.580 | 1.026, +0.075 | 1.996, -0.217 | 0.884, +0.147 | 0.86 |

What each quoted number is: the sizes are computed gains (a model reading of one course, no error bar); the window-start
spread is a range over five choices of the start, not an error.

## Verdict (round 1; the gain numbers in it are superseded by round 2 above)

1. **The loop closes at D 5 between solutions 2 and 3 (numerical evidence).** Core over tails, 1 - c/c_t, turns by
   -1.005 of a turn from solution 2 to 3, monotone, size 0.71 to 1.04, 1.000 and 1.023 at the solutions. The repo's
   `line` bar counts only 0.825 of the turn (two fields stay over the size bar 1e-5 after a polish step, one is over the
   5 % bar of the second reading), and it says "not the whole way". The fields left out agree with the rest within 1 %.
2. **D 5 does not decide between e^(-1.5 L) and e^(-L).** The calculated gain does not follow the measured one at D 5 (0
   of 13 fields that are no solutions within 10 % and 0.05 of a turn; 0.32 and 2.07 of the measured at solutions 2 and 3
   in round 1, 0.52 and 0.93 after round 2's fix), so the miss is of order 1 and not a small e^(-pL) term. The
   free-power fit gives p = 0.04 (1 sigma 0.00 to 0.27 from the rms profile, a and b free; rms 0.337 against the bar
   0.06), with p between 0.00 and 1.79 over the fit choices. Planted p = 1 and 1.5 are not recovered at that noise.
   Neither rival is supported or refuted. The 3-4 line was not reached: solution 4 does not close at D 5.

## What was done


```
core over tails (|1 - c/c_t|, turn in brackets), held fields from solution 2 (h 2.959) to solution 3 (h 4.271), D 5
h      2.959   3.074    3.219    3.399    3.624    3.906    4.021    4.165    4.271
size   1.000   0.869    0.740    0.710    0.846    1.019    1.042    1.033    1.023
turn   0       -0.075   -0.189   -0.355   -0.547   -0.748   -0.825   -0.926   -1.005
```
Each column is a kept field (second reading from pushes 14,27 against the first from 20,38; the h 3.399 and 3.624
columns are on the line, off-line fields in A alone are in the table). The last two and h 3.624 are the fields the
repo's bar leaves out.

### Commits (wip/i1326-held5, base origin/merge/batch478 b71b37707 after round 2; the table is round 1's hashes before the rebase)

| Hash | Title |
|---|---|
| f8d8d1f18 | rest_held: take n from the field, any D through --D and --csv |
| e42f2bd4c | rest_gain_held: take n from --D, add solution 2 at D 5 to the states |
| 8b8c6a007 | forecast_held5: the three points before any field at D 5 (before the first field) |
| f6bba5545 | loop_gaps: fit the miss with the power of e^(-pL) free |
| 0d7061e53 | rest_held: keep n in every row |
| a4206f826 | forecast_held5: add the forecast of the 2-3 line |
| 467065679 | rest_held: add the fields of the 2-3 line at D 5 to the table |
| 98af2a925 | rest_gain_held: add the D 5 gain table and --procs |
| 3263cb103 | forecast_held5: score the forecast of the D 5 runs |
| f995ac8f4 | forecast_held5: score the polish and the solution 4 start |
| db3e85e81 | forecast_held5: correct the D 4 count of the gain forecast |

### Commands

| Command (from solver/newmath, venv-1326k) | Exit | Decisive line |
|---|---|---|
| `rest_held.py enter` on all D 4 rows, before and after the change | 0 | output byte-identical to main; 120 rows bit-identical |
| `rest_gain_held.py check` (D 4), before and after | 0 | "7 of 25 ... within 10 % and 0.05 of a turn", "PASS both columns come back within 3.1e-04"; identical text |
| `rest_held.py line`, `paths`, `wave` (D 4) | 0 | same text as main |
| `rest_held.py start ... --D=5` solution 2, 28 points | 0 | closes, h 2.959082954409716, A 2.5776390197983687, 143 s, 1.2 GB |
| `rest_held.py start ... --D=5` solution 3, 32 points | 0 | closes, pushes 8.6e-7, h 4.270734796408843, A 3.6680451592278707, 333 s |
| `rest_held.py start ... --D=5` solution 3, 36 points | 0 | does not close in 33 min (pushes -6.5e-6) |
| `rest_held.py start ... --D=5` solution 4 at 32, 40 and 36 points (pushes 14,27; 14,27; 10,20) | 0 | "False": singular matrix at 32, overflow at 40, pushes 7.1e-3 and 4.1e-4 at 36 (1751 s, 2.4 GB) |
| `rest_held.py walk ... --D=5` (line23, line23b, parF, parG) | 0 | "there"; 9 fields on the line and 8 off it, second readings 0.2 to 6.1 % of the tails' part |
| `rest_held.py line --D=5` | 0 | "PASS 2-3: 7 fields, 1 left out, 0.825 of a turn (not the whole way), never back, size 0.71 to 1.04 (bars 0.6 and 1.6)" |
| `rest_gain_held.py write --D=5 --procs=2` | 0 | 866 s, 15 rows |
| `rest_gain_held.py check --D=5` | 0 | "0 of 13 fields that are no solutions within 10 % and 0.05 of a turn"; "PASS both columns come back within 6.2e-04 (bar 2e-3)" |
| the same with `--mutate=swap`, `steady`, `sign`, `mass` | 1, 1, 1, 1 | "FAIL ... within 2.7e+01", "1.1e+00", "2.3e+00", "3.2e+00" (bar 2e-3) |
| `loop_gaps.py power --D=5 --hmax=4.27` | 1 | "13 fields up to h 4.27: p = 0.04, 1 sigma 0.00 to 0.27 ..., rms 0.337", "FAIL" |
| `loop_gaps.py power --D=5 --hmax=4.27 --mutate=shuffle` | 1 | rms 0.332; it fails as the real rows do, so at D 5 it does not separate (the D 4 control does, below) |
| `loop_gaps.py power` (D 4) | 0 | p = 0.87 (1 sigma 0.80 to 0.93), 20 fields, rms 0.041; "PASS" |
| `loop_gaps.py power --mutate=shuffle` (D 4) | 1 | rms 0.086 |
| `check_csv_makers.py`, `make_doc_index.py write`, `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_la_sites.py` | 0 each | "1756 tracked CSVs: 1656 named by a script"; "0 of 527 files gained prose lines over 120"; "5357 links checked, 0 broken"; "check: pass"; "0 left" |

What each number is: the "1 sigma" of p is the width of the rms profile with a and b free (a fit error, not an
enclosure); the "spread over fit choices" is the range of p over leaving each field out, cutting L at the 20th and 40th
percentile, and dropping the b k term; the seconds readings are a second pair of pushes at the same c, not an
independent code.

### The power fit at D 4 (new, same command)

Free p at D 4 gives 0.87 (1 sigma 0.80 to 0.93), but over the fit choices 0.39 to 0.89 (b k dropped gives 0.39), and a
planted p = 1.5 comes back as 1.29 (median error 0.25). So D 4 itself does not exclude a power above 1 with this fit;
R290 quotes e^(-L) only.

### Commands of round 2 (from solver/newmath, venv-1326k, one thread each)

| Command | Exit | Decisive line |
|---|---|---|
| `rest_gain_held.py write DIR --D=5 --procs=2` (before the fix, then after) | 0, 0 | 2264 s; 2056 s, 105 MB (main process); course CSV unchanged, gain CSV moved |
| `rest_gain_held.py check --D=5` | 0 | "0 of 13 ... within 10 % and 0.05 of a turn"; "PASS both columns come back within 3.1e-04" |
| the same with `--mutate=swap`, `steady`, `sign`, `mass`, `n2` | 1 each | within 4.3e+06, 3.8e+00, 7.5e+00, 1.3e+00, 2.8e+00 (bar 2e-3) |
| `rest_gain_held.py far DIR --D=5` | 0 | 854 s, 1.8 GB; "pass: the center's clock v within 3e-3 and its size A within 1e-3" |
| `far` with `--mutate=clock` | 1 | "FAIL: the center's clock v ..." (726 s) |
| `far` with `--mutate=cone` | 0 | inner reading 3.53 and 1.17 (sensitivity, 481 s, no CSV written) |
| `loop_gaps.py power --D=5 --hmax=4.27`, with `--mutate=shuffle` | 1, 1 | p = 3.00, rms 0.743; shuffled p = 2.05, rms 0.772 |
| `loop_gaps.py power` (D 4) | 0 | p = 0.87, 20 fields, rms 0.041, PASS (unchanged) |
| D 4: `rest_held.py line`, `paths DIR`, `wave`; `rest_gain_held.py check` against the outputs at d65ccf59f | 0 | `paths`, `wave`, `check`: identical text and exit; `line`: first 36 lines identical, plus 7 lines of the 4-5 line from b71b37707 |

### Calculated gain at D 5 (round 1; see Round 2, which replaces it)

The two solutions are off in opposite directions (calculated over measured 0.32 at solution 2, 2.05 at solution 3), and
at h 3.399 the ratio runs from 1.65 to 3.14 with A alone, so the error is not a function of the rest's length L. The F
course of the calculation does not reach the lower bound of the table (1.3) at any field. One test, moving the origin of
the plane in `course()` from `h S/2` to `h S/n`, made it worse (22 and 44) and was not kept. Cause found in round 2: two
constants of `gain()` written for n = 2 (Round 2, item 2).

## Not done

- **3-4 line and the 6 fields off that line:** solution 4 at D 5 does not close (three tries, 32, 40 and 36 points). No
  start, so no line. Not tried again.
- **Fields off the 2-3 line:** 8 done (two walks of 4 in A alone at h 3.399 and 3.624); the 2-3 line has 9 fields with
  the solutions, 7 counted by the bar.
- **The two last fields of the line (h 4.165, solution 3) over the size bar:** one more Newton step gave 1.05e-5 and
  1.78e-5; float64 floor near 1e-5. They stay out of `line`.
- **Remaining D 5 gain miss:** 0 of 13 within the bar with the constants fixed. Not found: why the window start moves
  solution 2 so much, and why the exact center's far tail grows at solutions 2 and 3. Other n = 2 constants in
  `course()` (`up * sqrt(2) * edge(a)`) were not checked.
- `rest_held.py fit`, `beyond`, `core`, `wave` at D 5: not run (they use solution 4 or the D 4 table).

## Wrong or odd in the notes and code (reported, not fixed)

- `rest_held.py tails` exits 1 on unmodified main too.
- The committed `rest_held.csv` has 114 rows; `enter` on all raw rows gives 120 fields (6 missing).
- My own forecast line "D 4: 18 of 25" was wrong: D 4 has 7 of 25 at that bar (REST_GAIN_REVIEW.md section 6). Corrected
  in forecast_held5.md; the raw copy of the forecast keeps the first wording.
- `rest_gain_held.py name()` named every NAMED key and failed at D 5 (KeyError 4); fixed with `if k in rh.SOLVED`.
- `rest_held.py walk --limit` is a soft limit checked after a field; a long field overshoots it.
- Round 1 quoted the D 4 power fit with rms 0.043; the code gives 0.041 (round 1's tip and the rebased one alike).
  Corrected above.
- `rest_gain_held.py gain()` carried two n = 2 constants (fixed in round 2). `course()`'s `sqrt(2)` and `h S/2` are
  checked against n = 3 in round 3 and hold.
- `flip_wave.py middle()` failed for rests with h below 3.7 (no sign change in 0.1 to 0.95 for two roots): scan added, D
  4 bit for bit.
- notes/FLIP_WAVE.md says "At D 5 digits run out" and reads only solutions 4 and 5 at D 5; D 5 solutions 2 and 3 now
  read at 2.8 and 0.15 from 1 on curve 5 (not a defect of the note, an extension).
- The notes say "D 5 is not tested" for the gain (REST_GAIN_REVIEW.md section 2): it is now, and it fails.

## Relations

| Row | Effect |
|---|---|
| R276 (wave of the core during a rest, misfit as a sum) | sharpens: the misfit c = c_t + c_c holds at D 5 on 9 fields, and the core part turns once from solution 2 to 3 |
| R280 (wave of the core over the tails, depends on D) | limits: the calculated core wave with the center's rate course does not follow at D 5 (0 of 13 within 10 % and 0.05 of a turn) |
| R290 (miss fades like e^(-L)) | unchanged: D 5 does not decide; at D 4 the free power is 0.87 with spread 0.39 to 0.89, which does not exclude a higher one |
| New, no id | "D 5, solutions 2 to 3: core over tails turns -1.005 of a turn, size 0.71 to 1.04" (numerical evidence, solver/newmath/rest_held_D5.csv) |
| New, no id | "D 5: calculated gain of the loop over the measured 0.27 to 1.00 (0.52 and 0.93 at the solutions 2 and 3)" (numerical evidence, rest_gain_held_D5.csv) |

## Proposed findings row

numerical evidence: at D 5 the loop between light cone and center closes from solution 2 to 3 (core over tails turns
-1.005, size 0.71 to 1.04), but the calculated gain (two n = 2 constants fixed) is 0.27 to 1.00 of the measured at the
13 fields and 0.52 and 0.93 at solutions 2 and 3, the far reading at ln(r/T) 1.5 and 2 grows instead of settling, and
the miss power is not decided (p at the fit bound 3.00, rms 0.743); solution 4 does not close at D 5 in 32, 36, 40
points.

## Proposed issue comment

held5 at D 5: the loop between light cone and center closes between solutions 2 and 3. Core over tails turns by -1.005
of a turn, monotone, size 0.71 to 1.04 (1.000 and 1.023 at the solutions); the repo's bar counts 0.825 of it because two
fields stay at a step of 1e-5 to 2e-5 in float64.

The calculated gain does not carry to D 5: 0 of 13 fields are within 10 % and 0.05 of a turn (0.52 and 0.93 of the
measured at solutions 2 and 3 after two n = 2 constants of the calculation were fixed; 0.27 to 1.00 at the 13 fields).
So the free-power fit of the miss does not decide between e^(-1.5 L) and e^(-L) (p = 3.00 at the bound of the fit, rms
0.743; a planted p of 1 and 1.5 is not recovered). The 3-4 line has no start: solution 4 did not close at 32, 36 or 40
points. Branch wip/i1326-held5, raw I1326-held5-dh370.
