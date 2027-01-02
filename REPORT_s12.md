# Solution 12 from D = infinity to D = 20, a blind test (#1326)

## Verdict

**The forecast holds** (numerical evidence).  Solution 12 at D = 20 has Delta = 4.217615689.  The forecast written
before any solve, 4.2178, misses by 0.004 %.  The bar was 0.2 %.  The three-number law (4.219093) misses by 0.035 %.

Two things differ from the task:

- D = 20 to 24.5 were solved with the center series, not `log_colloc.py`.  The chain solver did not converge below
  D = 25.  The D = 20 value therefore rests on one solver.
- "Two grids" is read as two numbers of powers of the series (J 3400 and 3800).

Acceptance of D = 20:

| test | result | bar |
|---|---|---|
| harmonics M 113 and 121 | 2.2e-8 apart | 1e-6 |
| powers J 3400 and 3800, at M 97 | 4.0e-10 apart | 1e-6 |
| start moved by 1e-5, at M 97 J 3400 | returns, difference 0.0 | 1e-9 |
| powers J 3400 and 3800, at M 121 | 4.0e-10 apart | 1e-6 |
| start moved by 1e-5, at M 121 | still running, see NEXT.md | |

Below M 113 the period swings with M: M 89, 97 and 105 give 4.217639, 4.217542 and 4.217617.

## Commits

Branch `wip/i1326-s12`, 22 commits over `origin/main`, from `832902fd2` (forecasts, before any solve) to `bdf5fe1be`,
plus a last one that holds only this file.  Raw: raw2 folder `I1326-s12-win2`.

## Commands and exit codes

From the code's root, R = `../choptuik-large-d-raw2/I1326-s12-win2`.  A control must exit 1.

| command | exit | decisive line |
|---|---|---|
| `s12_walk.py known <solution 11's walk>` | 0 | D 30: 2.825046587592, +1.8e-13 from stored |
| the same, `--mutate=D` | 1 | -7.3e-04 |
| `s12_forecast.py check` | 0 | differ by 0.0e+00 |
| the same, `--mutate=shift` | 1 | differ by 1.0e-06 |
| `s12_forecast.py score` | 0 | 13 rows made, 13 stored, 0 differ |
| the same, `--mutate=shift` | 1 | 1 differ |
| `series_low.py table R/walk12 --write=...` | 0 | 35 points count, 0 fail |
| the same, `--mutate=jump`, `step`, `state` | 1, 1, 1 | 5, 1, 35 fail |
| `s12_walk.py low R` | 0 | 21 rows made, 21 stored, 0 differ |
| the same, `--mutate=shift` | 1 | 1 differ |
| `s12_walk.py refused R/walk12 <walk11>` | 0 | 3 refused roots are solution 11 within 2.1e-08 |
| the same, `--mutate=D` | 1 | 6.3e-04 |
| `s12_walk.py revar` | 0 | 1.1e-16 |
| the same, `--mutate=sign` | 1 | 7.8e-01 |
| `s12_walk.py again ... 20 --M=121` | 0 | 4.217615688664, -2.2e-08 from M 113 |
| `s12_walk.py again ... 20 --J=3800` (M 97, M 121) | 0, 0 | -4.0e-10, -4.0e-10 |
| `s12_walk.py again ... 20 --off=1e-5` (M 97) | 0 | +0.0e+00 |
| the same, `--mutate=stay` | 1 | -4.2e-05 |
| `log_chain.py solve`, solution 11 at D 25 | 0 | 3.2795316703182, stored 3.2795316703161 |
| `log_inputs.py solver <D 25 state>` | 0 | known vectors come back within 1.2e-07 |
| `log_chain.py check <state>` / `--mutate=lnc` | 0 / 1 | 5.6e-14 / 3.3e+00 |
| `log_chain.py exact <state>` / its control | 1 / 1 | 1.1e-36 against a bar of 1e-36 |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` | 0 | pass |
| `make_doc_index.py check`, `check_csv_makers.py`, `check_la_sites.py` | 0 | pass |

## The task's steps

1. Known case: done, on the series at D 30 and on the chain at D 25.
2. D = infinity to 26: 35 points, each with M and J steps below 1e-6 (`hp/data/points_series_s12.csv`).
3. D = 25 to 20: done with the series (`solver/inner_conv/data/s12_low.csv`).  D 21 too is below 1e-6: J 2700 and 3000
   are 2.7e-8 apart, M 105 and 113 are 2.0e-8 apart.
4. Identity: the branch is continuous from D = infinity.  The roots refused on the way, at D 32, 36 and 39, are
   solution 11.  D 20 sits between solution 11 (4.028353) and the forecast for 13 (4.4074).  The count of sign changes
   at the center does not tell solutions 9 to 12 apart, so it is no test here.
5. Score: a hit, so there is no D where a miss begins (`data/s12_score.csv`).  The three-number law is within 0.1 %
   from D 20 to 100.

Rows: the three CSVs above, `data/s12_score.csv` and `hp/data/points_log_s12.csv` (D 30 and 25 on the chain).
Section 6 of `notes/PHASE_LEFT.md`.

## Not done

- D 20 at M 121: the moved start still runs.
- D 22 has a step of 2.4e-6 from M 97 to 105, above 1e-6.  D 23 to 24.5 have no step in M.
- The chain solver did not converge at D 25.5, 24.75, 24, 20.5 or 20.  The cause is not known.
- Not checked: a root at D 24 with period 3.676033, near the forecast for solution 13 (state `s13cand` in R).

## Wrong or fragile in the code and notes (nothing changed)

- `log_chain.py exact` fails its own bar by 10 % (1.1e-36 against 1e-36).
- `log_colloc.py` imports the Unix module `resource`.  Its `rows` splits `SOLUTION:MACHINE:FILE` on colons, so Windows
  drive paths fail, and so does its control, which writes to a temporary folder.
- The series walk accepts a point on one step in M.  At D 20 the error swings with M, so one small step can be chance.
- The brief had two template leftovers: "Cap: 0 hours", taken as no cap, and the output folder `out-flowcheck`, where I
  wrote to `out-s12`.
- The series solves ran on up to 8 threads at below-normal priority, not on one thread.

## Relations (relations.csv, not edited)

- R201, confirmed.  Add to how_well: "solution 12, not fitted, solved afterwards: 0.035 % at D 20, within 0.1 % from
  D 20 to 100".  valid_for: "solutions 4 to 11, D 9 to 34; solution 12, D 20 to 100".
- R006, confirmed.  The step from solution 11 to 12 at D 20 is 14.454 (D - 2)^(-3/2), 0.08 % below the forecast 14.466.
- New row, no id: topic Computation; thing_a "harmonics M that the center series needs"; thing_b "dimension D";
  relation "At solution 12 the error at a fixed M grows as D falls: from M 97 to 105 the period moves by 2.4e-6 at D 22,
  1.5e-5 at D 21 and 7.4e-5 at D 20, where it swings with M and settles from M 105."; kind law; status numerical
  evidence; valid_for "solution 12, D 20 to 22"; how_well "M 113 and 121 agree to 2.2e-8 at D 20"; source
  notes/PHASE_LEFT.md.

## Proposed findings row (numerical evidence)

Solution 12 at D = 20 has Δ = 4.217615689, where 4.2178 had been written down before any solve of it at finite D
(0.004 % off). The three-number phase law, not fitted to it, holds within 0.1 % from D = 20 to 100. 113 and 121
harmonics agree to 2.2e-8, while 97 is 7e-5 off.

## Proposed issue comment

Solution 12 is solved at D = 20: Δ = 4.217615689.  The forecast 4.2178, written before any solve of it at finite D,
misses by 0.004 %.

| test at D = 20 | result |
|---|---|
| 113 and 121 harmonics | 2.2e-8 apart |
| 3400 and 3800 powers (97 harmonics) | 4e-10 apart |
| start moved by 1e-5 (97 harmonics) | returns |

The value rests on the center series alone: the collocation solver did not converge below D = 25.
