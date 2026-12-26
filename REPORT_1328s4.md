# Solution 4 below D 30 (#1326, #1328): report

## Verdict

D 3 is not reached. The series solver, with every harmonic free, walks solution 4 down to D 8:
Delta = 5.843296296642 (22 rows from D 30, `hp/data/points_series_s4low.csv`). *Numerical evidence*; each "step" is a
change
under refinement, not a bound.

The limit is the order J of the series, which grows as D falls and depends on M. D 7.5: not a row. At 57 harmonics
J 5000 to 5600 still moves Delta by +2.3e-6, over the 1e-6 limit. The value at J 5600 is 6.321292548;
t5's collocation solver, sent after that was pushed, gives 6.321292761727, 2.1e-7 above it.

The grid walk cannot go there: it holds p1's harmonics above 13 by a law that misses the series by 1.0e-8 at D 30 and
3.0e-6 at D 20.

The shooting solver keeps the Delta of its start at D 9 to 16 (t5's kick of 2.5e-6 at D 11 did not come back). It
checks a state at a given Delta, not Delta.

**Wrong on main:** `hp/data/fourth_solution_low.csv` grades the D 26 to 20 rows "value" with error 8.3e-7. The D 20
row is 3.0e-6 from the series solver.

## Commits

| branch | commits |
|---|---|
| `wip/i1326-s4-low` (series table) | 1f4efc486, ca660bfd4, 2f7e3afc8 (D 8) |
| `wip/i1326-s4-walk` (walk options) | 635b6e09e, 5671f666c |
| `wip/i1326-s4-conv` (state converter) | 83a23e446, 0f5a90540 |
| `wip/i1328-fourth-low` (grid, note) | tip ae54587ac |

Raw output: `I1326-s4-low-macm3` (through 70dbfc22e) and `I1326-fourth-macm3` (a9a81dd93).

## Series table

| D | Delta | M | J | M step or error | J step | constraint |
|---|---|---|---|---|---|---|
| 30 | 2.201959632089 | 41 | 240 | 4.7e-10 | 0.0e+00 | 3.1e-10 |
| 28 | 2.270590684217 | 41 | 240 | 9.7e-10 | 0.0e+00 | 1.9e-10 |
| 26 | 2.350857513354 | 41 | 240 | 2.0e-09 | 0.0e+00 | 8.7e-11 |
| 24 | 2.446049431903 | 41 | 240 | 4.0e-09 | 2.7e-15 | 5.2e-11 |
| 22 | 2.560836118329 | 41 | 240 | 8.2e-09 | 2.4e-13 | 2.2e-11 |
| 20.5 | 2.663794977826 | 41 | 240 | 1.5e-08 | 6.3e-12 | 1.4e-11 |
| 20 | 2.702078779315 | 41 | 240 | 1.8e-08 | 2.6e-11 | 8.6e-12 |
| 19 | 2.785701060568 | 41 | 240 | 2.7e-08 | 1.8e-09 | 1.1e-11 |
| 18 | 2.880288732732 | 41 | 240 | 4.1e-08 | 1.8e-08 | 4.5e-12 |
| 17 | 2.988179092910 | 41 | 240 | 5.3e-07 | 5.3e-07 | 3.2e-12 |
| 16 | 3.112425804824 | 41 | 280 | 2.1e-07 | 2.1e-07 | 1.7e-12 |
| 15 | 3.257094996636 | 41 | 320 | 2.2e-07 | 2.2e-07 | 1.1e-12 |
| 14 | 3.427720484659 | 41 | 360 | 8.7e-07 | 8.7e-07 | 1.0e-12 |
| 13 | 3.632026079636 | 41 | 480 | 5.2e-07 | 7.0e-08 | 5.1e-13 |
| 12.5 | 3.750099708430 | 41 | 520 | 6.9e-07 | 2.1e-08 | 4.2e-13 |
| 12 | 3.881116833604 | 41 | 600 | 8.9e-07 | 1.8e-11 | 3.6e-13 |
| 11 | 4.191527425298 | 49 | 840 | 1.5e-08 | 7.1e-09 | 5.5e-13 |
| 10 | 4.588931518657 | 49 | 1400 | 8.0e-08 | 1.9e-09 | 3.7e-13 |
| 9.5 | 4.832407284936 | 49 | 1800 | 1.9e-07 | 2.5e-09 | 2.8e-13 |
| 9 | 5.115261042572 | 57 | 2000 | 7.3e-07 | 7.3e-07 | 2.5e-13 |
| 8.5 | 5.447632835422 | 57 | 2800 | 6.6e-08 | 6.6e-08 | 4.2e-13 |
| 8 | 5.843296296642 | 57 | 5000 | 7.8e-09 | 5.2e-11 | 2.6e-13 |

No row below D 9.5 has a second value of a (the map parameter). At D 8, t5 ruled that the M step and the J step decide.

## Text for notes/ECHO_LADDER.md (proposed)

**The fourth at D 7.5 is not a row of the series.** Nine solves at 17 to 57 harmonics and J 5000 to 6300 took 14.4 hours
of single-thread time (15:19 to 23:22 UTC on 2026-12-26, up to 3.9 GB each). At 57 harmonics Δ moves by +2.3e-6 from
J 5000 to 5600, over the table's limit of 1e-6:

| harmonics M | Δ at J 5000 | Δ at J 5600 | step |
|---|---|---|---|
| 17 | 7.149956891 | 7.141567449 | -8.4e-3 |
| 33 | 6.322857263 | 6.322842925 | -1.4e-5 |
| 49 | 6.321291391 | 6.321292436 | +1.0e-6 |
| 57 | 6.321290236 | 6.321292548 | +2.3e-6 |

The order J of the table's rows grows as D falls: 240 at D 30, 1400 at D 10, 2000 at D 9, 2800 at D 8.5 and 5000 at
D 8. At D 7.5, J 5600 is not enough. The J step depends on M, so a J step at a lower M does not stand in for the one at
the M that is quoted. Why the rate falls was not tested: no second value of the map parameter a (0.07) was solved at
D 8 or 7.5.

## The J fit at D 7.5

There is no J 4400 run at D 7.5. Each M has two orders, 5000 and 5600, so v(J) = L - C q^J has three unknowns for two
values: the rate is assumed, not fitted. With r = q^600:

| r | where it comes from | L at M 57 | L at M 49 |
|---|---|---|---|
| 1.9e-4 | D 8, M 49, J 3600 to 5000 | 6.321292548 | 6.321292436 |
| 0.5 | a slow case, chosen | 6.321294860 | 6.321293480 |

The coordinator's collocation value, 6.321292761727, was sent after mine was pushed. It lies inside both ranges. That is
no test of the value: the ranges come from the chosen r. It equals L at r = 0.085 (M 57) and r = 0.24 (M 49). At the
rate taken from D 8 the fit stays 2.1e-7 (M 57) and 3.3e-7 (M 49) below it. At M 33 the D 7.5 steps do not shrink
(-1.4e-5 over 600 orders, -1.6e-5 over the next 700), and at D 8 the M 33 steps change sign, so a single geometric rate
may not hold at all.

## Why the grid fails

| D | grid minus series | p1's harmonic 13 over the first |
|---|---|---|
| 30 | +1.0e-8 | |
| 26 | +3.9e-8 | 4.0e-3 |
| 24 | -1.5e-7 | 5.0e-3 |
| 22 | -6.0e-7 | 6.4e-3 |
| 20 | -3.0e-6 | 8.2e-3 |

At D 24, on the same held quotients, 48 and 64 t points agree to 3.8e-12. The held quotients are the error.

## Starts for the shooting solver

Made from series states in double-double (`~/Source/out-1326s4rt/start-dd/`, M 96). Constraint is the largest miss of
omega_3^+ from its node constraint; the bar is 1e-4.

| D | floor | harmonics kept | constraint |
|---|---|---|---|
| 9 | 7.6e-7 | 14 | 2.8e-5 |
| 10 | 1.8e-8 | 17 | 2.4e-7 |
| 11 | 1.1e-9 | 19 | 9.2e-9 |

No usable start at D 8.5 (constraint 6.7e-2). More angles make D 9 worse (1.5e-4 at 384): cause not found.

## Commands and exit codes

Series table, in worktree `choptuik-1326s4low`:

```
python3 solver/inner_conv/series_low.py table RAW/I1326-s4-low-macm3 --write=hp/data/points_series_s4low.csv
```

| option | exit | decisive line |
|---|---|---|
| none | 0 | 22 points count, 0 fail; the CSV is unchanged (cmp 0) |
| `--mutate=step` | 1 | 21 points count, 1 fail |

J fit, in `RAW/I1326-s4-low-macm3`: `python3 d75_jfit.py` exits 0 and reproduces `d75_jfit.txt`; `--planted` exits 0;
`--planted --mutate=rate` exits 1.

Grid table, in worktree `choptuik-1328s4`, from `hp/`:

| command | exit | decisive line |
|---|---|---|
| `python3 fourth_solution_low.py table RAW/I1326-fourth-macm3 --check=data/fourth_solution_low.csv` | 0 | 33 rows, PASS |
| the same with `--mutate=bump`, `jump`, `tail`, `tied` | 1 | differs from the rebuilt rows; 33 rows, FAIL |
| the same with `--mutate=series` | 1 | no passing series check; 33 rows, FAIL |

Converter check, on `wip/i1326-s4-conv`, on the mapped D 9 state:

| command | exit | decisive line |
|---|---|---|
| `python3 solver/rt/rt_map_dd_check.py D9_top0.99_g192.A.npz` | 0 | worst 9.4e-31, x same: ok |
| the same with `--mutate=lo` | 1 | worst 4.3e-09, x differ: FAIL |

## Lints

| check | `wip/i1326-s4-low` | `wip/i1328-fourth-low` |
|---|---|---|
| `wrap_prose.py --since origin/main` | 0 | 1 |
| `proof_status_lint.py` | 0 | 0 |
| `check_links.py` | 0 | 0 |
| `make_doc_index.py check` | 0 | 0 |
| `check_la_sites.py` | 0 | 0 |
| `check_csv_makers.py` | 0 | 0 |

The exit 1 is one long line in `README.md`, which the grid branch does not edit: main has changed it since the branch
left main.

## Not done

- D 3 is not reached. D 7.5 is not a row; D 7.5 and below go to the new collocation solver (t5).
- No second value of a below D 9.5.
- No independent Delta at D 9 to 11: the shooting solver keeps the Delta of its start.
- No usable shooting start at D 8.5 or D 8.
- README.md and the papers are untouched.

## Wrong in notes or code

- `notes/ECHO_LADDER.md` says the fourth is solved to D 8.5 (verdict and section 11); the series table now has D 8.
- `rt_shoot_map.py` sampled lines on M points, which folded onto omega_3^+ (fixed in 83a23e446).
- `series_to_grid.py`'s lapse top 0.97 is too short below D 10 (fixed on wip/i1326-lowd-speed).
- `series_to_grid.py` makes its input in float64 (not tested as the cause of D 9's floor).
- `form_s.py`: `cond` and `release` ignore hmob; a guess from one state fails; `jump --kfreeze` zeroes harmonics.
- The double-double Jacobian loses columns at M 64 (fixed in 62a89a791).
- The horizon series is not converged at M 64, ks 500, last node 0.7. Harmonics above `--top` are zero.
- `sixth_grid.py` drops hmob on resample.
- `points_series_low.csv` was named by no script (fixed on the series branch).
- The series walk's J cap of 330 recorded an unconverged D 13 (fixed: `--Jmax`; that record was redone).
- The grid branch conflicts with main (SOFTWARE.md, the fourth's CSV and note): main took an earlier tip of it and has
  moved on since.

## Proposed findings row

Solution 4 (numerical evidence): the series solver walks it from D 30 to D 8, Delta 5.843296296642; the order J needed
grows from 240 at D 30 to 5000 at D 8, so D 3 is out of its reach. The 48-point grid's held harmonics miss it by
1.0e-8 at D 30 and 3.0e-6 at D 20.

## Proposed issue comment

Solution 4 is walked from D 30 down to D 8 with the series solver, Delta = 5.843296296642 (numerical evidence;
`hp/data/points_series_s4low.csv`). The D 26 to 20 rows of `hp/data/fourth_solution_low.csv` are graded too high on
main: D 20 is 3.0e-6 from the series solver. D 3 is not reached.
