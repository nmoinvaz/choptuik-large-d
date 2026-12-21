# The ladder fit's rows in the band D 253 to 260 (#1177 step 3, option C)

The band D 253.07 to 259.9 held 138 chain_fit rows with err above 10⁻⁶ (a weak pivot's envelope, 3×10⁻⁶ to 1.5; the
chain's states are fixed by the pinned system's weak pivot near a fold of the order-130 system, which the full system
does not have: [findings F458](../findings.csv), `I1177-win2`). Five of those D have a direct solve (D 255.055, 258.068
and 259.8994 of the pilot, `I1177-win2/pilot_records`, and D 253.068 and 256.569, the held-out checks below,
`I1177-win2/pilot253` and `I1177-win2/check256_records`) and keep it. The other 133 take the ladder fit's value, kind
`ladder_fit`, err_kind `ladder fit`, err = E of the fit at that D (an estimator, calibrated on planted truths and
checked against the direct solves below). The 138 chain_fit rows they replace are kept in `hp/data/delta_replaced.csv`
(the table's columns and `replaced_by`), which the exporter rebuilds from the chains and `--verify` compares;
`check_numbers.py` and `hp/plot_solver_limits.py` read the chain's rows from both files.

## What the value and E are

`hp/i1087/predict.py` runs the rule of `hp/ladder_fit.py` on the 23 ladder records of `I1098-mac-a/ladder_records` (the
full solves D 250 to 32000), evaluates its 12 candidates (a variable 1/D, 1/(D−1) or 1/(D−2), a D_min level and a degree
K, each analytic in 1/n) at the target D, takes the central one as the value, h the half range of the candidates, s the
central fit's propagated data error, and E = F_t max(h, s) with F_t the largest |error| / max(h, s) of its planted
truths (T1 to T3 analytic in 1/n, seeds 1 to 40), floored at 1. `hp/i1087/ladder_band.py` writes
`hp/data/ladder_fit_band.csv` from its output (143 targets in one run: the 133 rows and 10 checks, F_t 1.00 at every
one, the rows' E from 7.0×10⁻²⁰ at D 259.899 to 1.33×10⁻¹⁹ at D 253.210, and 1.35×10⁻¹⁹ at D 253.068, a check; the
series and held-bias rows below come from four more runs, `--shift_record` naming the record the shift control moves);
the exporter reads that file. The run's coverage check (T1 to T3 at least 90%) passes, its control "E/10" fires and its
control "D 300 moved by 10 E" is seen by the prediction. The file records a fingerprint of the ladder records;
`--verify` fails if they change.

## Checked against the direct solves

The fourteen direct solves in and around the band, none of them among the fit's records (D 250 to 32000), against the
fit's value at their D in the same file (`check_numbers.py ladder_fit_band`):

| D | direct − fit | E | err_sum of the solve |
|---|---|---|---|
| 216.131 | −2.10×10⁻¹⁹ | 3.99×10⁻¹⁸ | 5.3×10⁻²⁰ |
| 228.131 | −4.35×10⁻²⁰ | 1.35×10⁻¹⁸ | 5.6×10⁻²⁰ |
| 245.637 | −1.62×10⁻²¹ | 2.72×10⁻¹⁹ | 2.6×10⁻²⁰ |
| 253.068 | −1.12×10⁻²² | 1.35×10⁻¹⁹ | 1.5×10⁻²¹ |
| 255.055 | −1.53×10⁻²² | 1.12×10⁻¹⁹ | 1.4×10⁻²⁰ |
| 256.569 | −1.71×10⁻²² | 9.64×10⁻²⁰ | 3.6×10⁻²² |
| 258.068 | −1.82×10⁻²² | 8.33×10⁻²⁰ | 8.7×10⁻²¹ |
| 259.0 | −1.85×10⁻²² | 7.60×10⁻²⁰ | 2.9×10⁻²¹ |
| 259.8994 | −1.86×10⁻²² | 6.96×10⁻²⁰ | 6.3×10⁻²¹ |
| 259.903 | −1.86×10⁻²² | 6.95×10⁻²⁰ | 6.3×10⁻²¹ |
| 263 | −1.79×10⁻²² | 5.10×10⁻²⁰ | 1.2×10⁻²⁰ |
| 265.08 | −1.68×10⁻²² | 4.13×10⁻²⁰ | 9.2×10⁻²¹ |
| 267 | −1.55×10⁻²² | 3.38×10⁻²⁰ | 2.4×10⁻²⁰ |
| 330 | −1.63×10⁻²³ | 2.12×10⁻²² | 1.9×10⁻²⁰ |

The largest |direct − fit| is 1.9×10⁻²² from D 253 up, 0.3% of E at its D and 0.5% at most; the three below the fit's
lowest record are 1.6×10⁻²¹ (D 245.637, 0.6% of E), 4.3×10⁻²⁰ (D 228.131, 3.2%) and 2.1×10⁻¹⁹ (D 216.131, 5.3%; the
section below). The difference has one sign and varies smoothly with D: the fit is a smooth 1 to 2×10⁻²² above the
solves, which E, set by the spread of the candidates, does not describe.

## What it does not show

E bounds nothing: it is the fit's own spread and planted calibration, an estimator conditional on Δ analytic in 1/D
between D 250 and 263. A non-analytic term the 12 candidates do not contain (the planted exponentially small terms T4
and T5 are reported, not calibrated) would move all the rows together. The checks run from D 253.068 to 267. Two were
held out, each with its value and the bar |direct − fit| ≤ E written before the run: D 253.068, the low end of the band
(`I1177-win2/step3/pilot253_criteria.md`, win2), which came 1.21×10⁻²² from the fit, 0.09% of E (`pilot253_result.md`);
and D 256.569, the middle (`I1177-dh170/check256/criteria.md`, dh170), which came 1.84×10⁻²² from it, 0.19% of E
(`I1177-dh170/check256/D256.5686101485725/grade.txt`). Three of mm5's, at D 245.637, 228.131 and 216.131, are below the
fit's lowest record (the next section).

## Below D 250 and just above: the checks at D 245.637, 228.131 and 216.131 and the rows from D 216.13 to 252.61

The fit's data begin at D 250, its lowest record, so below it the fit is extrapolated. mm5's full solve at D
245.6366177558899 (pilot 1 of `I1177-mm5/below250`, graded against bars written before the run; its record is copied to
`I1177-win2/below250_records`) is a check 4.4 below that record. C, the fit's value there, is
1.685676920135983106926948124304622839045 with E = 2.76×10⁻¹⁹ (F_t 1.00, the central candidate 1/D, level 0, K 13; the
coverage check passes, T1 to T3 covered 100% with planted errors up to 7.4×10⁻¹⁹; both controls fire). The solve gave
1.685676920135983106925320333861601737127, err_sum 2.6×10⁻²⁰ (`ladder_record.py`): direct − C is −1.63×10⁻²¹, 0.0059 of
E and 0.0054 of E + err_sum (the row in the table above). The chain row it outranks (err 4.0×10⁻¹¹, fits d10 interp,
kept in `delta_replaced.csv`) lay 2.36×10⁻¹¹ from the direct solve, 0.59 of its own err.

mm5's pilots 2 and 3 are two more checks, 21.9 and 33.9 below the lowest record. At D 228.13125 C is
1.688846839837873778653815906749909397687 with E = 1.37×10⁻¹⁸ (the coverage check passes, controls fire); the solve gave
1.688846839837873778610112945047632363212, err_sum 5.6×10⁻²⁰: direct − C is −4.37×10⁻²⁰, 0.032 of E. At D 216.13125 C is
1.691313033268326428071554788413618648812 with E = 4.04×10⁻¹⁸; the solve gave 1.691313033268326427860391403972281625552,
err_sum 5.3×10⁻²⁰: −2.11×10⁻¹⁹, 0.052 of E (the rows in the table above). The share of E grows as D falls, 0.0059, 0.032
and 0.052 at 4.4, 21.9 and 33.9 below D 250, with one sign. The chain rows they outrank
lay 4.09×10⁻¹² and 3.06×10⁻¹² from the solves, 0.105 and 0.090 of their own err (3.9×10⁻¹¹ and 3.4×10⁻¹¹).

Then the 34 spread rows of D 217.13 to 245.14, whose err was the spread over the fit's degree (2.9×10⁻¹¹ to 4.0×10⁻¹¹,
kind `chain_fit`), take the fit's value the same way: the 36 chain_fit rows of D 216.13 to 245.14 are kept in
`delta_replaced.csv`, two of them under the direct rows of P3 and P2 and 34 under `ladder_fit` rows. The
E of the fit is 2.9×10⁻¹⁹ to 3.6×10⁻¹⁸ there, and the rows lay from 2.9×10⁻¹³ to 4.4×10⁻¹² from it,
0.008 to 0.115 of their own err, every one inside it. The fit is not used below D 216.13: there E rests on the trend of
three solves, and the table's rows below it stay the chain's.

So the 8 weak-pivot rows of D 246.26 to 249.87 (their err 2.1×10⁻¹⁰ to 2.3×10⁻⁸, a weak pivot's envelope) take the fit's
value as the band's rows do (kind `ladder_fit`, err_kind `ladder fit`). The
E of the fit is 1.8×10⁻¹⁹ to 2.6×10⁻¹⁹ there, and the rows lay from 6.0×10⁻¹¹ to 4.9×10⁻⁹ from it,
0.06 to 0.48 of their own err, every one inside it. One solve checks the fit below D 250, at the low end of that range;
the 8 rows lie between it and D 250, nearer the records. The 7 weak-pivot rows of D 250.17 to 252.61 (err 4.1×10⁻⁸ to
6.0×10⁻⁷) lie above the lowest record, inside the fit's data, and take its value the same way. The
E of the fit is 1.4×10⁻¹⁹ to 1.8×10⁻¹⁹ there, and the rows lay from 1.8×10⁻⁹ to 3.0×10⁻⁷ from it,
0.04 to 0.50 of their own err (the largest share, 0.502, at D 252.61), every one inside it. With them the table holds no
weak-pivot chain row: the 153 rows of D 246.26 to 259.9 are in `delta_replaced.csv`, and `--verify` still checks their
err against track C's series (153 of 153 within it, the largest |chain − series|/err 0.649 at D 255.055).

## The series rows and the held-bias rows (#1177, item 4)

Past the band the same fit takes rows with a far larger err. The 12 rows of kind series, D 260 to 390 (track C's 1/n
series, fitted to the dd, qd and chain_fit rows to D 245.64), take its value (11 of them kind `ladder_fit`; D 330 holds
dh170's full solve, the check of the fit there: direct − fit −1.64×10⁻²³, 0.077 of E, `I1177-dh170/check330`), as in the
band, and so do the held-bias direct rows at D 400, 2828.43 and 5656.85 (the harmonics held at D 2000's first-order
values, `I1088-dh610` and `I1088-dh370`). `delta_replaced.csv` keeps the 12 and the 3 with the 138 chain rows of the
band and the 52 of the section above (D 216.13 to 252.61) the 4 below it (D 100, 150, 180 and 206) and the 149 of D 74
to 215 that the #1220 full solves replaced, 358 rows in all. `data/delta_series.csv` itself stays (track C's estimate,
the README's Δ(250) to Δ(400)). None of the four held-bias D is one of the fit's 23 records (D 2828.43 is not D 2828).
The series' data and the fit's are disjoint: the rows below D 245.64, and the 23 full solves from D 250.

The fit's E at the 12 series D is 6.9×10⁻²⁰ at D 260 and 1.3×10⁻²³ at D 390, where the rows' err is 9.75×10⁻¹¹ to
2.71×10⁻¹⁰. The series row lies above the fit by 7.0×10⁻¹² at D 260 to 2.1×10⁻¹¹ at D 390,
at most 0.08 of its own err at every D (one sign, smooth). The coverage check passes at every D and both controls fire
(`predict.py`, 13 targets, D 260 to 400, exit 0).

| D | held-bias row − fit | row's err | share of its err | E of the fit |
|---|---|---|---|---|
| 400 | +1.70×10⁻¹¹ | 8.7×10⁻¹⁰ | 0.02 | 8.9×10⁻²⁴ |
| 1414 (open) | −3.00×10⁻¹⁰ | 5.3×10⁻¹⁰ | 0.57 | 8.2×10⁻²⁶ |
| 2828.43 | −4.50×10⁻¹⁰ | 5.1×10⁻¹⁰ | 0.88 | 9.0×10⁻²⁶ |
| 5656.85 | −5.38×10⁻¹⁰ | 5.1×10⁻¹⁰ | 1.06 | 7.0×10⁻²⁶ |

**A discrepancy.** At D 5656.85 the held-bias row lies 1.06 of its own err from the fit, so its err (a first-order
estimate with the harmonics held at D 2000's values, not a bound) is 6% short there, and at D 2828.43
the row lies 0.88 of its err from it. The err of the three replaced rows is 10¹⁴ to 10¹⁶ times the fit's E, so they
cannot check the fit.

**Open: D 1414.** The fit's coverage check fails there: its planted truths T1, T2 and T3 are covered 80%, 79% and 70%
against the 90% bar, and the planted errors reach 1.5×10⁻²⁵ against E = 8.2×10⁻²⁶ (F_t 1.56), so E is about twice too
small. It is a control firing on the estimator, so the held-bias row stays in the table (err 5.3×10⁻¹⁰, 0.57 of it from
the fit) until the cause is known. The fit's value and E there are in `hp/data/ladder_fit_band.csv` (use `open`), not in
the table. The coverage check passes at D 400, 2828.43 and 5656.85 (`I1220-win2/table_branch2/band23`, the logs of the
runs on the 23 records, in the raw-data repository; those on 22 are in `I1177-win2/step3/item4`).

`predict.py`'s shift control moves the D 300 record and asks that every target's prediction move by more than its E; a
record that far from D 1414 and up cannot, so those D are run with `--shift_record` naming a record near them (D 2828,
5555, 1291), and the control fires in each run.

Readers of the series rows: `jump.py series_delta(D)` (the guess of a new solve at D 260 to 390) reads
`delta_replaced.csv` where the table has no series row, and `jump.py series_check` compares it with `delta_series.csv`
at every D (`--mutate=old`, which reads the table alone, exits 1); `plot_solver_limits.py` reads the replaced rows, and
its figure is unchanged; `err_classes.py`'s planted series row is synthetic, and its control `--mutate=terms` still
trips C11; `check_numbers.py series_rows` and track C read `delta_series.csv`.

## Scripts that read the chain_fit rows of `delta_all.csv`

The table lost 138 chain_fit rows (D 253.07 to 259.9: 112 weak pivot, 26 fits extrapolated at D 258.996 to 259.715, err
0.03 to 0.14); the 205 that remain end at D 252.61. `delta_replaced.csv` holds the 138. 31 tracked scripts name
chain_fit. Output compared by running each on the tree before the band's rows and on this one, the same raw tree (the
figures' SVG byte for byte); "none" means the output does not change.

| script | what it makes | quoted or shown | the 138 rows change its output | action |
|---|---|---|---|---|
| `hp/track_c.py csv` | `data/delta_series.csv`, the 153 "chain" rows the exporter checks the weak pivot's err against | the err of `delta_replaced.csv`'s rows (README, `check_numbers`) | yes: 15 of the 153 rows would be written | fixed: `chain_rows` reads `delta_replaced.csv` too; `track_c.py chain_rows` checks the 153, `--mutate=old` (the old selection) exits 1 |
| `hp/update_delta.py` | the update's checks, every `--mutate` control of the exporter | none | its list lacked `ladder_fit`, `rank`, `replaced_file` | fixed: added |
| `hp/plot_big_picture.py` | `hp/big_picture.svg` | not in the README; the stored figure | yes: the 26 fits-extrapolated rows lie past its axis (front 245.64) but set the error panel's range: "to 1.4×10⁻¹" before, "to 4.0×10⁻¹¹" now, as the stored figure reads | none: the figure's own D range ends at 245.64 |
| `hp/plot_conditioning.py` | `hp/conditioning_vs_error.svg` | not quoted | yes: the point at D 259.705 (err 0.14) goes; "one decade per 37 in D" becomes 108 (stored: 90) | none, as above |
| `hp/frontier_audit.py held` | a printed table of the held fit's degree response | `notes/LARGE_D_WALL.md` 713 quotes D 150 to 231 only | yes: it ended in a TypeError on the last row (d6 empty) and now runs to D 252.6 | none |
| `hp/chain_front.py` | the front's D and state | the figures' rule `fits` is checked by `check_numbers` (`figure_front`) | rule `top`: 259.899 becomes 252.613; rule `fits` (the default) stays 245.64 | none (`top` is not used by a figure); reading `delta_replaced.csv` would restore it |
| `hp/lam_gauge.py table` | `hp/data/lam_gauge.csv` | its D, lam_g and mu (the frontier D 259.74) | its `named` flag and err columns for the 80 band rows: 138 named states leave `delta_all.csv` (all in `delta_replaced.csv`, same err), 6 direct states join; `errs` leaves them as they are | none quoted; the fix is `delta_replaced.csv` as a second `csv` source in `inventory` |
| `hp/i1087/chain_vs_ladder.py` | chain minus ladder prediction | none | sees 15 rows past D 245.64; give it `data/delta_replaced.csv` as a second file | none (no code change) |
| `plot_echo_harmonics`, `plot_fit_steps`, `plot_harmonics`, `plot_wave_family` | four figures at the front | README 1018 (wave family) | none: the front is D 245.64; the SVGs are identical | none |
| `plot_error_methods` | `error_methods.svg`, `error_sizes.svg` | `notes/BIAS.md` | none: its axis ends at D 220; identical | none |
| `plot_solver_limits` | `solver_limits.svg` | README | read `delta_replaced.csv` (the band branch) | done |
| `lam_frontier.py`, `chain_fit_shift.py`, `release_pairs.py`, `release_steps.py`, `track_c_direct.py`, `dd_parts.py`, `parts_diff.py`, `ladder_fit.py`, `chain_dM.py` | frontier at D 245.64; chain states D 79 to 200; raw logs and states; the D <= 245.64 grid; a docstring | various | none: D <= 245.64, raw files, or the name only | none |
| `sing_data.py` (and `sing_core`, `sing_noise`, `sing_types`, `sing_sigma_check`), `solver/quadform/algfit.py` | the singularity fits' data; the algebraic fit's data | `notes/` | none: they keep the err_kinds fits d6 / fits d10 and their interp rows, or "fits d" | none |
| `err_classes.py`, `export_delta_all.py`, `check_numbers.py` | the class check, the table, the numbers | the gates | `check_numbers` reads the chain rows through `chain_fit_rows()`; `export_delta_all --verify` rebuilds them | none |

## Regenerating

    cd hp
    python3 i1087/predict.py RAW/I1098-mac-a/ladder_records --targets=<the D of the file> --seeds=40 --out=PREFIX
    python3 i1087/ladder_band.py PREFIX.csv
    python3 export_delta_all.py RAW              # with the pinned raw tree of hp/pinned_raw.sh

## Terms not analytic at 1/n = 0: the probes of #1095

#1095's step 1 asks for planted truths with an n^(−1/2) term and a log n / n term, which the fit must flag by a residual
or held-out test written down first, and for a control that moves one point by 10 times its error bar. The planted
truths T1 to T5 above are analytic at e = 1/n = 0 (T3's branch point sits at e = −0.03), and `probe` scans c e⁵ log e
only. This section was written and pushed before any of the runs below.

### What runs

From `hp`, one process at nice 10 each, with `i1108/ladder_X.args`: the 20 D of the fit of record
(`hp/data/ladder_fit_real.json`) and their σ, rel × 10⁻²⁵, which are the records' err.

- `ladder_fit.py probe --term=sqrt $X --sigma=1e-25 --F=2.7154` and the same with `--term=elog`. The truths are
  T1 + c e^(1/2) and T1 + c e ln e, e = 1/(D − 2). Both terms vanish at e = 0, so the planted Δ∞ is T1's. The scan is
  c = 0 and c = 10⁻²⁷ to 10⁻¹² by decades. Each c runs Gaussian seeds 21 to 40 (not the calibration seeds of F) and
  one noiseless run. The variables are the record's (1/D, 1/(D − 1), 1/(D − 2)), and F = 2.7154 is the record's,
  from `planted_X_s20` in `hp/i1108/wfit.csv`.
- `ladder_fit.py probe --term=sqrt ... --mutate=const`: the planted term c g(e) becomes the constant c. No check can
  see a constant, and it moves Δ∞ by c. The probe must fail (exit 1).
- `ladder_fit.py controls $X --ladder=X --sigma=1e-25 --F=2.7154`, seeds 21 to 30: D 1000 moved by +10σ (new) and by
  +30σ (as before). Then `controls` on ladders A and E20 at σ 10⁻²³ with their F, 3.03 and 2.96 (raw
  `I1098-mac/controls2_A.log`, `controls2_E20.log`), and the `lowdeg` and `var` mutations, which must keep firing.
- `ladder_fit.py real --mutate=shift10` on the 20 records (`I1098-mac-a/ladder_records` of the raw-data repository):
  the middle point, D 1549, moved by +10σ. And `--mutate=shift` (+30σ) and the unmutated run beside it.

### The flag criterion

It is `real`'s exit rule, unchanged. A run is flagged when one of these holds:

1. the rule quotes nothing (no D0);
2. check 1 fails: the central fit's largest |fit − data| / σ exceeds 3.5;
3. check 2 fails: the leave-one-out |z| exceeds 10 at a point with D ≥ D0, or a point from D0 up goes unchecked
   because the rule run without it quotes nothing.

The probes and the 10σ case read all three. The 30σ case keeps its older reading (1, the alarm of 3, or D 1000
dropped), which is weaker. The χ² and |residual| ≤ 4 tests inside the rule choose the degree. A fit they refuse
counts only through 1.

A 10σ move cannot trip the leave-one-out bar of 10 by itself, since that test divides by a spread of at least the
point's σ. Only check 1, the rule's refusal or the noise can flag it.

### What is reported and what each outcome means

Per term and c: how many of the 20 seeds are flagged, and by which test (a seed can trip more than one). For the seeds
that pass, |quoted − planted Δ∞| / E, with E = F max(h, s) the quoted ±, and the term's own shift d(c) − d(0) on the
same seed. The same for the noiseless run. c = 0 gives the false alarms on T1; a flag there is not a detection.

- **Probe passes** for a term when, at every c, every seed that passes the checks has |d(c) − d(0)| ≤ E, and the
  noiseless run, if it passes, has |quoted − planted| ≤ E. A term of that form is then either flagged or moves Δ∞ by
  less than its ±, on this ladder and its σ. The largest c with an unflagged seed is reported, with its shift.
- **Probe fails** (exit 1) when a passing seed's shift exceeds E. A term of that form and size could then hide in the
  real data and move Δ∞ past its ±. The quote stays conditional on Δ analytic in 1/n, with no check behind that
  hypothesis at that size, and the c and the shift are reported.
- **The 10σ control fires** when all 10 seeds are flagged. Otherwise the checks cannot see a 10σ move of one point on
  that ladder. That is reported, and no threshold changes.
- **`real --mutate=shift10` fires** when it exits 1.

### Result (2026-12-18)

The runs are `hp/i1095/run_probes.sh OUT RAW`. Raw `I1095-mac-probes/` (67ff7e87a, `regress/` f810a49bb) holds every
log and JSON, and `hp/i1095/collate.py OUT` writes the tables `hp/i1095/probe_*.csv`, `shift_controls.csv` and
`real_shift.csv`. Every finding below is numerical evidence: planted truths on the ladder's D and σ, 20 seeds. The code
check is named where it is one.

**Both probes fail (exit 1).** Their mutation fails too (`--mutate=const`: exit 1, since a constant of 10⁻²³
passes every check and moves Δ∞ by up to 2.2 E). Their analytic control passes (`--term=e2`: exit 0, shift 0 at every
c). Each term passes all three checks at sizes that move Δ∞ by many E:

| c | c e^(1/2): seeds flagged (test) | largest shift of a passing seed (in E) | c e ln e: seeds flagged (test) | largest shift of a passing seed (in E) |
|---|---|---|---|---|
| 0 | 1 (no quote) | 0 | 1 (no quote) | 0 |
| 10⁻²⁷ to 10⁻²³ | 1 (no quote) | 4.1×10⁻²⁶ at most (0.009) | 1 (no quote) | 5.7×10⁻²⁸ at most (0.0001) |
| 10⁻²² | 1 (no quote) | 4.1×10⁻²⁵ (0.09) | 1 (no quote) | 5.7×10⁻²⁷ (0.001) |
| 10⁻²¹ | 1 (no quote) | 4.1×10⁻²⁴ (1.01) | 1 (no quote) | 5.7×10⁻²⁶ (0.013) |
| 10⁻²⁰ | 1 (check 1, unchecked) | 3.9×10⁻²³ (5.8) | 1 (no quote) | 5.7×10⁻²⁵ (0.13) |
| 10⁻¹⁹ | 1 (no quote) | 3.7×10⁻²² (17.9) | 1 (no quote) | 5.7×10⁻²⁴ (1.13) |
| 10⁻¹⁸ | 20 (unchecked 19, no quote 1) | none passes | 1 (no quote) | 5.1×10⁻²³ (8.6) |
| 10⁻¹⁷ | 20 (no quote) | none passes | 3 (unchecked 2, no quote 1) | 4.1×10⁻²² (10.6) |
| 10⁻¹⁶ | 20 (no quote) | none passes | 20 (no quote 11, unchecked 9) | none passes |
| 10⁻¹⁵ to 10⁻¹² | 20 (no quote) | none passes | 20 (no quote) | none passes |

The shift is d(c) − d(0) on the same noise, and "in E" divides it by that run's E. At c = 0 (T1 alone) one seed is not
quoted and one of the 19 quoted lies outside E (|err|/E 1.20), as the rule's 90% coverage allows. The noiseless run
passes every check up to c = 10⁻¹⁹ for e^(1/2) and 10⁻¹⁷ for e ln e, where it misses Δ∞ by 7.6 E and 3.3 E.

- **The largest c the rule fails to flag** on the decade grid is 10⁻¹⁹ for c e^(1/2). There 19 of 20 seeds pass, and
  the quote moves by up to 3.7×10⁻²², 17.9 times its E. For c e ln e it is 10⁻¹⁷: 17 seeds pass, and the quote moves
  by up to 4.1×10⁻²², 10.6 E. The shift first exceeds E at c = 10⁻²¹ and 10⁻¹⁹.
- **What flags the large terms** is the rule's refusal, mostly inside check 2: a point whose run without it quotes
  nothing. In the registered runs check 1 fires in at most one seed per c (largest central residual 3.56), and the
  leave-one-out alarm never fires (largest |z| 8.51). On the finer grid and the 22-point ladder below, each fires in
  at most one seed per c.
- **Why.** As the degree rises, the fits reproduce e^(1/2) on the ladder ever more closely, but their value at e = 0
  does not approach 0. For 1/(D − 2) at the lowest level, the largest |residual| / rel falls from 5.5×10⁻⁵ c at K = 8 to
  7.5×10⁻⁸ c at K = 16. Over the same degrees the value at e = 0 only goes from 5.0×10⁻³ c to 3.1×10⁻³ c. At
  c = 10⁻¹⁹ and σ₀ = 10⁻²⁵, K = 14 leaves residuals of 0.65 σ and misses Δ∞ by 3.5×10⁻²² (raw `xcheck_sqrt.log`).

**The second code.** `hp/i1095/probe_crosscheck.py` is mpmath at 100 digits with a monomial basis and QR. It shares the
D list, the weights and the term's formula with `ladder_fit.py`, and nothing else. For every variable and K = 8 to 16
at the lowest level it gives the same value at e = 0 and the same largest residual as `ladder_fit.ops`: to 4.1×10⁻³⁰
relative for e^(1/2) and 3.2×10⁻²⁹ for e ln e, against a bar of 10⁻²⁰. Its `--mutate=power` (e^0.55 on its side)
exits 1. It checks how the term passes through each fit, not the rule's choice among the fits.

**Added after the registered runs.** These runs are not part of the criterion. They use the same rule and exit code.

- A 1-2-5 grid inside the decades where the terms go from hidden to flagged (`probe_*_fine.csv`). c e^(1/2) passes in
  10 of 20 seeds at c = 5×10⁻¹⁹ with a shift of 1.7×10⁻²¹ (39 E), and is flagged in all 20 at 10⁻¹⁸. c e ln e passes
  in 16 at 2×10⁻¹⁷ with 7.1×10⁻²² (5.5 E), and is flagged in all 20 at 5×10⁻¹⁷. These are grid values, not bounds: a
  finer grid could find a larger hidden shift below the flagged c.
- The 22-point ladder, with D 10⁴ and 2×10⁴ added and F 3.21474 (`probe_*_X22.csv`). The largest passing c stays
  10⁻¹⁹ and 10⁻¹⁷, with shifts of 2.7×10⁻²² (27.9 E) and 2.2×10⁻²² (13.9 E). The two far points catch neither term.

**The 10σ control does not fire on the record's ladder** (`shift_controls.csv`, `real_shift.csv`).

- Planted, ladder X, D 1000 moved by +10σ: 0 of 10 seeds flagged (largest central residual 2.54, largest
  leave-one-out |z| 6.18). No passing seed lies outside E (largest |err|/E 0.68). `controls` exits 1 on that case.
- Real, `real --mutate=shift10`, D 1549 moved by +10σ: exit 0, with check 1 at 0.56 and check 2 at 5.62. The rule
  answers through its bar instead. Δ∞ moves from 1.643893745125357513722869 to 1.643893745125357513722928, by
  5.9×10⁻²³, ten times the record's E. E grows from 5.9×10⁻²⁴ to 1.60×10⁻²² (h from 1.8×10⁻²⁴ to 5.9×10⁻²³, K from 12
  to 15), so the shifted quote still covers the unshifted value.
- The +30σ case on ladder X fires in 8 of 10 seeds, by its old reading and by real's rule alike (raw
  `controls_X.log`). The eight read |z| 10.9 to 16.2 at D 1000. In the two it misses, the largest |z| is 9.8 (at
  D 1000) and 5.8 (at D 1291). No passing seed lies outside E. The docstring's "a +30 sigma shift at D 1000 reads
  17-22" comes from a ladder of uniform σ (raw `I1098-mac/controls2_E20.log`: 17.5 to 22.1). On the real records,
  `--mutate=shift` exits 1: check 2 reads 16.9 at D 1549, and 8 points go unchecked.
- On ladders A and E20 (σ 10⁻²³, uniform) the +30σ case fires in 10 of 10 as before. The 10σ case fires in 10 of 10
  on A (all by no quote) and in 1 of 10 on E20 (unchecked). So `controls` now exits 1 on X and E20 and 0 on A. tight,
  lowdeg and var fire as before (6 of 9 quoted, 10 of 10 and 10 of 10 on A).
- Each output line that existed before is unchanged bit for bit against main (1ef08df8). That covers `controls` on A
  and E20, lowdeg, var, `planted`, `loocheck` and the e⁵ log e probe (raw `regress/`). Main's `controls` on A
  reproduces raw `I1098-mac/controls2_A.log`.

**What it means.**

- #1095's step 1 asked that the fit flag both terms by a test written down first, and it does not. c n^(−1/2) up to
  c = 10⁻¹⁹ and −c ln n / n up to c = 10⁻¹⁷ pass `real`'s own checks. They move Δ∞ by up to 3.7×10⁻²² and
  4.1×10⁻²², 17.9 and 10.6 times the E those runs quote, and by 1.7×10⁻²¹ on the finer grid. Step 4 asked that a 10σ
  move of one point fire. On the record's ladder it does not (0 of 10 planted, exit 0 on the real records), though the
  bar grows to cover the move.
- The checks do flag either term once it is large enough: in all 20 seeds from c = 10⁻¹⁸ for e^(1/2) and from
  5×10⁻¹⁷ for e ln e. The real fit passes every check (largest residual 0.23, largest |z| 0.24). A term of either form
  that large would have been flagged in every planted seed, and the real data show no flag. That is numerical evidence
  that no such term is present. A smaller one that moves Δ∞ by up to 1.7×10⁻²¹ is not excluded.
- The quote Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴ (F287) therefore stays conditional on Δ analytic in 1/n. For
  terms of these two forms, its digits past the 20th decimal rest on that hypothesis alone, since the checks do not
  test it at the level of E. Other forms (other powers, e² ln e) were not probed.
- No threshold was changed.

What each number is. E = F max(h, s) is a spread over fit choices times a factor calibrated on planted truths: an
estimator, not a bound. Each shift and |err|/E is the largest over one run's passing seeds: a single run, not an error
bar. The thresholds in c are values on a grid, not bounds.
