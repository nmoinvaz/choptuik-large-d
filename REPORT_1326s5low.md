# REPORT #1326 s5low: solution 5 from D 60 down with the center series

**Verdict.** *Numerical evidence.* Solution 5 has 29 center-series rows, D 39.6 down to D 9.5
(`hp/data/points_series_s5low.csv`), each with its M step and J step below 1e-6 on the J grid rule. t5 holds D 9.5: an
end row needs 1e-6 or a second method, and the quintic of the six nearest misses it by 3.9e-6. A second solver computes
it on its own. Four candidates fail and are not in the CSV: D 46 and 42.5 (conv_v constraint), D 13.4783 and 11.2432
(steps). RT has not started.

Branch `wip/i1326-s5-low`; raw `I1326-s5low-dh610` in choptuik-large-d-raw (last push c432ed4a).

## Commits (on top of origin/wip/i1326-series-low)
Last ones: e227e97b2 (D 9.5, note at 29 rows), 962eb1aba (FIVE_LOW note), 88dfe29df (D 10, quintic leave-one-out test),
b5308410f (D 12.5 repaired, J2 on the grid, lower-J override refused). Earlier: 60cc3f0ea, f5d11f6da, 24190a858,
32d4b492f, 1f5ca635d, dae1fcd8b, df6e6c4ef, ac0b25532, 1ed5baf75, 5585dced5, 764af8d4b, d25162da6, 461ae641f.

## Commands (from solver/inner_conv, venv-1326n)
| command | exit | decisive line |
|---|---|---|
| `series_low.py table <dirs> --main=... --write=... --rows=...` | 1 | 29 points count, 4 fail (the four above), 1 compared with main |
| `--mutate=jump` | 1 | 24 count, 9 fail |
| `--mutate=main` | 1 | 29 count, 4 fail (check fires on the main comparison, row output) |
| `--mutate=step` | 1 | 28 count, 5 fail |
| `--mutate=J15` | 1 | 28 count, 5 fail |
| `--mutate=grid` | 1 | 19 count, 14 fail |
| `--mutate=order` | 1 | "walk14 replaces D 17 at J 740 by J 370" |
| `--mutate=state` | 1 | 0 count, 33 fail |
| `--mutate=grow` | 1 | 33 growing (printed, not a failure) |
| `--mutate=quintic` | 1 | 23 count, 10 fail |
| `wrap_prose.py --since origin/wip/i1326-series-low` | 0 | 0 of 262 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 2303 links, 0 broken |
| `make_doc_index.py check` | 0 | pass (after `write`) |
| `solver/proof/check_la_sites.py` | 0 | |
| `check_csv_makers.py` | 1 | FAIL `hp/data/points_series_low.csv`: no maker; not mine |

`--mutate=main` shows the same counts as the base run: the main comparison has one row (D 12.5 vs main to 1e-5) and its
control does not change the count. Treat that control as weak.

## D 9.5 (last point)
M 65, J 3100 to 3570 (+470, 15.2%), a = 0.065. Delta 5.575708169269. M step (M 57 to 65) -3.4e-8, J step -3.2e-7. Solves
3554 + 2439 + 1603 s, unit wall 2 h 07 min (20:18 to 22:25 UTC), cgroup peak 3 GB.

Leave-one-out at D 9.5 is only its own two steps (end point). D 10, now interior: cubic +4.2e-6, quintic -4.7e-7 (passes
1e-6). D 10.5 quintic +1.4e-7.

## Forecast scored (forecast.md)
| item | forecast | measured |
|---|---|---|
| time | about 2.8 h | 2.1 h (-23%) |
| memory | 8.6 GB (M 57) to 12.6 GB (M 65, J 3570) | 3 GB peak |
| J step 3100 to 3570 | about 1e-9 | -3.2e-7 (wrong by 300) |
| M step 57 to 65 | about 3e-8 | -3.4e-8 |

The J step at D 9.5 does not fall fast; J 3100 to 3570 still moves Delta by 3.2e-7. The needed J is about 3000 to 3100,
not 2750. The memory model (M^2 J) over-predicts by about 4.

## J step rate (after t5's reply; no new solve)
`j_rate.py` (selftest, control `--mutate=sign`; log `j_rate.log`): at M 57 the J step per unit J falls geometrically.
One e-fold takes J 46 at D 11 (J 1590 to 1935), 63 and 60 at D 10.5 (1935 to 2470), 73 at D 10 (2475 to 2725): about
12 more per 0.5 of D. Two windows of one D agree (63, 60), so the decay is geometric within a D.

t5 wrote that Delta at J 2750, 3100 and 3570 exist for D 9.5. They do not: D 9.5 has M 65 at J 3100 and 3570 and M 57 at
J 3100. So D 9.5 has one window (-3.25e-7, 6.9e-10 per J at J 3335) and its own rate is not measured.

Why the forecast missed: it moved D 10's step (3.4e-12 per J at J 3015) up by the J shift of the 1e-6 threshold (about
450 per 0.5 of D). D 9.5's step per J at J 3335 is 200 times larger than D 10's. At e-fold 85 (D 10's 73 plus 12, an
extrapolation) a level needs 320 + 85 ln 200, about 770, more J per 0.5 of D, not 450. The 1e-6 level and the 1e-9
level shift by different amounts of J.

## Not done
- No row below D 9.5 (t5: start none; the next task is solution 5 below D 9.5 with the faster solver). D 9.5 has no
  leave-one-out test beyond its steps.
- No RT walk, and no OFF-state return check (RT values above D 10 stay starts).
- `nb/neighbors.txt` has 26 rows (D 39.6 to 11); D 10.5, 10 and 9.5 are not in it, so the ordering with solutions 3, 4,
  6 is not checked there.
- D 46, 42.5, 13.4783, 11.2432 not repaired.

## Wrong or weak in the notes
- `check_csv_makers.py` fails on `points_series_low.csv` (not mine).
- The CSV's J_step for D 12 and 11.5 is the walk's own step (1300 to 1340); the 15% check lives in `jcheck.jsonl`, so
  the CSV has no column for it (said in FIVE_LOW.md).
- `loo_order.py` prints prediction minus value, the opposite of the table; signs I sent t5 once were reversed and were
  corrected. Use `loo_explain.py`.
- `--mutate=main` is weak (above).
- Pushing from a sparse raw clone emptied INDEX.md once (3c27a39, restored by t5); `pushraw.sh` now adds every README.md
  and refuses a diff over 4 lines.

## Proposed findings row (<= 400 chars)
> solution 5 center series, D 39.6 to 9.5 (29 rows, M 41-65, J 210-3570, a 0.065): numerical evidence; each
> row's M and J step below 1e-6 on the J grid rule; D 10 passes the quintic leave-one-out test (-4.7e-7); D 9.5 is an
> end row held for a second solver; J step falls geometrically, e-fold J 46 (D 11) to 73 (D 10). Raw I1326-s5low-dh610.

## Proposed issue comment
Solution 5 now has center-series rows from D 39.6 down to D 9.5 (29 rows, `hp/data/points_series_s5low.csv`, note
`notes/FIVE_LOW.md`, branch `wip/i1326-s5-low` e227e97b2). Each row's M step and J step are below 1e-6, the J step taken
to at least 15% more J on the grid. D 9.5: Delta 5.575708169269 at M 65, J 3570 (M step -3.4e-8, J step -3.2e-7).
Interior rows at D 13 and below meet the quintic leave-one-out test to 1e-6. D 46, 42.5, 13.4783 and 11.2432 failed
their checks and are left out. Not done: RT, and any row below D 9.5.
