# Report, #1326 third and fourth echoing solutions above D 1291 (t4c, dh610, 2026-12-25 16:31 to 2026-12-26 01:35 UTC)

## Verdict
No 48-point row is solved. Every kf 5 row of solutions 3 and 4 is *tied tail*: harmonics above the 5th are held by quotients
that are not the solution's own. Solution 4's rows miss t5's series Δ by 7.0e-5 (D 50), 5.8e-5 (74), 1.4e-6 (120), 2.4e-7 (140),
8.7e-7 (250) and 3.1e-6 (519); solution 3's by 7.3e-8 or less. *Numerical evidence*, from two code paths that share the field
equations only. Freeing harmonics in `sixth_grid.py` did not settle it: its t loop cannot resolve Δ below about 1e-6 at kf 9
and above, and a start already at the root is returned unchanged (`no test`). The walk to D 2000 and above was not made:
t5 stopped D 1291 (the centre series covers it). D 16000, 32000 and 100000 were forecast only (forecast.md).

## Commits (branch wip/i1326-s34-up, from 25ad750de; last report commit is t5's to drop)
7c7cef7f4..16a1230e0, 20 commits: up_walk.py, sixth_walk.py, sixth_grid.py (--warm --turns --damp --tol_in --anderson --shift
--tcap), sixth_dirs.py, ladder_table.py `points` (write, check), limit_1326s34.py, data/points_1326s34.csv, data/series_ref_1326s34.csv,
data/limit_1326s34.txt, notes/POINTS_1326s34.md. Raw: `I1326-1326s34` at 40d2b0907 (raw clone), earlier 96b06584d.

## Commands (from the repo root or hp/), exit code and decisive line
| command | exit | decisive line |
|---|---|---|
| `ladder_table.py points write <raw>/I1326-1326s34` | 0 | 20 rows |
| `ladder_table.py points check` | 0 | 68 checks, 8 count, worst counted 2.0e-6: pass |
| `ladder_table.py points check --mutate=shift` | 1 | worst counted 0.000102: FAIL |
| `limit_1326s34.py` / `--mutate=x` | 0 / 1 | 1.385299 ± 7.6e-6; 1.298618 ± 8.6e-6 |
| `sixth_dirs.py D120_M48_x0.8.npz --kf 5` / `--mutate=drop` | 0 / 1 | gains 4.38e33 ... 7.49e30 |
| wrap_prose --since origin/main, proof_status_lint, check_links, make_doc_index check, check_csv_makers, check_la_sites | 0 each | |
No new script needs np.longdouble.

## What the shift check found (sixth_dirs.py, solution 3 D 120, kf 5)
The five weakest directions are interior c fields (c0, n0c, n1c, n2c, 85% of each column) with gains 1/σ of 4.38e33, 2.51e32,
2.19e32, 1.58e32 and 5.91e31; the sixth (7.49e30) holds p1 (0.162). A shift t = 1e-5 along them changes F by 2.3e-39, 4.0e-38,
4.6e-38, 6.3e-38 and 1.7e-37, under the 1e-36 to 1e-34 noise of s. So |F| cannot see an error of that size; s(t) is flat for
|t| up to 1e-3 while Δ moves ±2e-6 (dΔ/dt about 0.24), and no `--shift` run (1e-4, 1e-5, 1e-6) returned to the stored Δ.
At solution 4 D 120, kf 23, `--shift 1e-4 --tcap 3e-3` wandered at 1.51983-1.51984 (3e-5 below the stored Δ), stopped.

## Ladder results
| solution, D | kf 9 | kf 13 | kf 23 / all |
|---|---|---|---|
| 4, 120 | repeat, 4.5e-47 | repeat, 2.8e-48 | repeat, 4.1e-50 |
| 4, 140 (kf 9 stored start) | 1.48836698480, 2.6e-7 from kf 5 | repeat | not run |
| 4, 250 (kf 9 stored start) | 1.40514855007, 8.2e-7 from kf 5 | repeat | not run |
| 4, 74 | not solved, Δ 1.6571985 to 1.6572045 | not run | not run |
| 3, 50 | not solved, 1.82276982660 to 1.82276982703 | not run | not run |
| 4, 519 | kf 7 start made, run stopped | | |
The sol 4 D 74 value did not climb to the series' 1.6572561: after 200 steps with --tcap 3e-3 it was 5e-5 below. Both of my D 74
values (kf 5 and the floor row) are in the table. Forecast (forecast.md): kf 5 to 9 +6e-5 at D 74, 1e-6 at D 120, 3e-8 at
sol 3 D 50. Measured: D 120 and D 140/250 consistent with 1e-6 or less; D 74 and sol 3 D 50 not resolved.

## Last node (Δ at 0.8 less Δ at 0.75)
Solution 3: +1.8e-21 (D 120), +9.4e-24 (250), −3.2e-24 (519). Solution 4: +2.1e-21 (250). My 00:45 hc report gave the last as
2e-22: wrong, 2.1e-21 is right.

## Limit at D = infinity (limit_1326s34.py; the ± is the change from the degree below, a fit-choice spread, no bound)
| set | solution 3 | solution 4 |
|---|---|---|
| stored M 32 rows, D 100-1291, degree 4 | 1.385299 ± 7.6e-6 | 1.298618 ± 8.6e-6 (kf 5, tied tail) |
| t5's series Δ, D 50-519, highest degree | 1.385382 ± 5.9e-4 | 1.298630 ± 1.3e-4 |
The second set is too short in range to fix the limit; solution 4's first set carries the tied-tail error of its rows (1e-6 to
3e-6 at D 250-519). The estimate 1.2986 stands to about 1e-5; it has not been computed from solved 48-point rows.

## Not done
- Walk above D 1291 (D 1500, 2000, 3000, 5000, 8000), then D 16000+: stopped by t5; forecast only. Precision for 16000+: the
  limit is time and memory (ks 24000-150000 horizon terms), octo-double is what holds the Jacobian (forecast.md).
- 48-point solves at D 1291 (both solutions): stopped on order after hours. kf ladder at D 140, 250, 519, kf 13/23 at D 74 and
  sol 3 D 50, any row at kf 9 and above that is not a repeat.
- Last-node check for solution 4 D 519 and D 120.

## Wrong or misleading in what I was given
- `sixth_dirs.py` said gain was the singular value; it is 1/σ (ladder_reduce `gv`). Fixed in its docstring (16a1230e0).
- Not wrong, confirmed: a solve that starts at s(t = 0) ≈ 0 proves nothing. Every kf 9, 13 and 23 row at D 120 is one.
- sixth_grid's ties check is skipped with `--turns 1`.

## Proposed findings row (conjecture)
sixth_grid.py at kf 9 and above cannot resolve Δ below ~1e-6: s noise 1e-34 over weak directions of gain 1e31-1e33 (F moves 1e-39
per 1e-5 of t), so a start already at its root returns unchanged and proves nothing. A kf 5 row of solution 4 misses the series by
7e-5 to 2.4e-7 (tied tail). *Numerical evidence.* Free harmonics cannot be tested this way; use the series solver.

## Proposed issue comment
Solutions 3 and 4 at 48 points, D 50 to 519: no kf 5 row is solved (tied tail). Solution 4 misses the series Δ by 7.0e-5 (D 50) to
2.4e-7 (D 140); solution 3 by 7.3e-8 or less. Freeing harmonics at kf 9 and above gave repeats or floors (a shift of 1e-5 along
the five weakest directions changes F by 2e-39 to 2e-37, under the noise). Note notes/POINTS_1326s34.md, table
hp/data/points_1326s34.csv, raw I1326-1326s34. D = infinity from stored rows: 1.385299 (solution 3), 1.298618 (solution 4).
