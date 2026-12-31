# Solution 4 from D 3.9 toward 3.2 (#1326)

## Verdict

Solution 4 is solved and counts at every requested D from 3.8 to 3.2, and at D 3.15. Δ(3.2) = 19.906982977 and
Δ(3.15) = 20.268843785. It does not keep to even spacing: it falls below it from D 3.72 down, by 0.239 (1.2%) at D 3.15.
No largest period is reached: Δ still rises at D 3.15. The rise per step of 0.05 peaks at 0.370 between D 3.25 and 3.2
and is 0.362 from 3.2 to 3.15. *Numerical evidence.*

The table of points is in `notes/FOURTH_SOLUTION_RT.md` section 6, the spacing in section 7. No light rings were
searched.

## Ring forecast, scored

The pair ends below come from `I1335-ringswing-win2/forecast.md` in the second raw repository. I read them and did not
check them. The states at D 3.2 to 3.3 that the m = 3 search used are the ones pushed by this walk.

| pair | forecast end D | found end D | forecast minus found |
|---|---|---|---|
| last | 3.93 | 3.927 | +0.003 |
| m = 1 | 3.58 | 3.650 | −0.070 |
| m = 2 | 3.36 | 3.387 | −0.027 |
| m = 3 | 3.21 | 3.203 | +0.007 |

## Commits

Branch `wip/i1326-s4low` on origin/main `ef345ec8f`. No pull request, nothing on main.

```
1c76471a5 rtshoot: add 160 and 224 points
097ff773d rt_low: forecast solution 4's periods from D 3.8 to 3.2
1de4ec6e2 rt_s4_low: walk solution 4 on 128 to 224 harmonics
ca02fd43d rt_low: run the controls again on x86-64 before going below D 3.9
8d0c2f12e rt_s4_low: say how many Jacobians a predicted start takes
7d8eb406b rt_s4_low: let the predictor's variable be chosen
0a62490d2 rt_low: check the D 3.8 state of 160 harmonics independently
3043f3786 rt_s4_low: stop on an --old folder without walk.jsonl
a1f834221 rt_low: note solution 4's points from D 3.8 to 3.5
39de94cc4 rt_low: show that the D 3.6 value does not depend on its start
298eb3ad7 rt_s4_low: let the noise stages be chosen
88c94450b rt_low: add solution 4 down to D 3.3 to the note
757ebefe2 rt_low: add solution 4 at D 3.25 to the note
5b768a133 rt_s4_spacing: score solution 4's periods down to D 3.2
38d84fe79 rt_low: count solution 4 from D 3.8 to 3.2
7224ed0e7 rt_low: report solution 4 down to D 3.2
e8e42282a rt_low: let the step that ends a noise stage be chosen
f42e23528 rt_low: add the independent checks and what failed below D 3.5
d52450182 rt_low: add solution 4 at D 3.15
a09bad833 rt_low: report solution 4 at D 3.15, where its rise has slowed
```

Raw: `I1326-s4low-win2` in choptuik-large-d-raw2, tip `fce730db`.

## Commands and exit codes

Run from the root of the worktree. `OLD...` stands for the three walk folders that `rt_low.py`'s docstring names.

| command | exit | decisive line |
|---|---|---|
| `rt_low.py table OLD... --series=hp/data/points_log_s4.csv --skip=4.597826,4.249412,3.225,3.175` | 0 | 30 points count, 0 fail |
| the same with `--mutate=jump` | 1 | 24 count, 6 fail |
| `--mutate=check` | 1 | 27 count, 3 fail |
| `--mutate=end`, `constraint`, `own`, `second`, `nodes`, `orders` | 1 each | 29 count, 1 fail |
| `rt_s4_spacing.py score --check=hp/data/spacing_s4.csv` | 0 | agrees, 30 rows |
| the same with `--mutate=step` | 1 | FAIL |
| `rt_s4_spacing.py forecast --check=hp/data/spacing_s4_forecast.csv` | 0 | agrees, 7 rows |
| D 4 predicted from D 4.1 to 4.6 and solved on 128 | 0 | 15.0115190524452 |
| D 5.5 state scaled by 1.05 | 1 | not counted: the solve exits 2 |
| D 5.5 state scaled by 1.00000001 | 0 | counts, +5.1e-08 |
| the same, `--mutate=ref` | 1 | not counted |
| 96-point D 3.8 state, constraint 1.8e-6 | 1 | refused |
| the same, `--mutate=nobar` | 0 | counts |
| `rt_s4_low.py predict` with an `--old` folder that is not there | 1 | --old: ... has no walk.jsonl |
| `rt_indep.py` at D 3.8, 3.4, 3.25, 3.2 | 0 each | segments ≤ 6.6e-11, 2.0e-10, 1.5e-8, 1.2e-7 |
| the same at D 3.8, `--mutate=mu` | 0 | residuals up to 4.8e-6 (the script exits 0 either way) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 424 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1245 tracked CSVs |

The logs are in the raw folder under `logs/`, `controls/` and `indep/`.

## What is not done

- D 3.1 and below. It needs 256 harmonics, and the driver has no node sets for 256.
- The largest period of solution 4.
- `hp/data/solutions_all_D.csv` was not regenerated with the new points.

## What failed on the way

- D 3.4 on 128 converged too slowly and was stopped. 128 harmonics are too few there.
- Predicted starts too far off diverged: D 3.4 from a step of 0.1, D 3.25 on 192, D 3.2 on 192 with a first stage of
  1e-11.
- D 3.2 on 160 used all 30 Jacobians and was finished on 192.
- D 3.15 on 160 stalled in its first stage and solved with `--pass=1e-3`.
- One start-dependence control was void: Git Bash did not convert a path inside `--old=`. The driver now stops on it.

## Wrong or stale in the notes

- `solver/rt/shoot/LOW_D.md` line 65 says `large-sizes` adds 128, 192 and 256 points. It now adds 160 and 224 too. My
  change made it stale; the file is not one this task names.
- `notes/FOURTH_SOLUTION_RT.md` section 4 refers to a D 5 start with constraint 2.2e-6. I did not find that file in the
  raw folders and used the 96-point D 3.8 state for the refusal control.

## Proposed findings row

Solution 4 counts down to D 3.15 (Δ 20.268843785), periods below even spacing from D 3.72, −1.2% at 3.15; rise per 0.05
peaks at 0.370 between D 3.25 and 3.2, largest period not reached. Numerical evidence.

## Proposed issue comment

Solution 4 is now followed from D 3.9 to D 3.15 on 160 to 224 harmonics. Every D from 3.8 to 3.2 and D 3.15 passes the
counting rules. Δ(3.2) = 19.906982977, Δ(3.15) = 20.268843785.

The periods do not stay evenly spaced: solution 4 is above 2Δ₃ − Δ₂ at D 3.8, below it from D 3.72 down, and 0.239
(1.2%) below at D 3.15. Δ is still rising at D 3.15, though the rise per step has started to fall. No largest value yet.

Branch `wip/i1326-s4low`; `notes/FOURTH_SOLUTION_RT.md` has the tables. Raw: `I1326-s4low-win2`.
