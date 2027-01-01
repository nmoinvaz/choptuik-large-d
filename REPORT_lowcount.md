# Is Choptuik's solution still the critical solution below D = 3.5? (#1326)

## Verdict

**One growing spherical mode at every D solved from 4 down to 3.05, on two grids each** (numerical evidence).
This counts modes. It does not show that a tuned collapse finds the solution, and it says nothing of nonspherical ones.

```
D        4     3.5    3.4    3.3    3.2    3.1    3.05  |  3.02            3.01           3.003
growing  1     1      1      1      1      1      1     |  1, by your bar  open, 1 grid   no solve
rate λ   2.674 3.102  3.287  3.562  4.022  4.988  6.125 |  7.735           (8.915)        -
```

- Grids agree in λ within 1.3e-7, and 1/λ is the stored γ within 3.3e-9. These are differences, not error bounds.
- **D = 3.02 is your call.** H2 and H3 give all ten rates alike within 4.5e-5, with one growing mode. By "two grids
  within 1e-4" it is settled. I did not count it: neither grid passes my two stricter bars.
  - Period within 1e-7 of `solutions_all_D.csv`: H3 misses by 1.06e-7.
  - A rate within 1e-5 of κ/h: H3 misses by 1.3e-5, H2 by 3.2e-5.
- I set the period bar after H1 at 3.02 failed, so it was not fixed before the results. I did not loosen either bar.
- Slow rates: 7 of the ten agree between grids at D = 4, 8 at 3.5 to 3.3, all ten at 3.2 to 3.05. What is left over
  decays faster than -3.1 and moves with the grid.

## Forecasts, scored

| forecast | outcome |
|---|---|
| one growing mode at every D solved | held from 4 to 3.05; 3.02 only by the looser bar; 3.01 open |
| \|1/λ - γ\| < 1e-6 at every D | held at settled D; failed on 3.02 H1 (1.1e-6) and 3.01 H1 (2.9e-5) |
| D = 3.5 rate 3.1018771 | failed: 3.101875684. My forecast number was wrong; 1/γ is met |
| walk reaches 3.01 | failed: it stopped at 3.225 |
| walk 20 min, 50 states' rates 60 min | far too low: one grid at D = 3.02 took up to 2.0 h plus 43 min of rates |
| 3.05 and 3.02 (H1, H2) done by 13:00 UTC | both converged, late: 13:07 and 13:39 |
| 3.01 from its start: "open, maybe half" | Newton converged, the grid does not resolve it |
| 3.003 H1: damped, no convergence | held |

## Commits (branch wip/i1326-lowcount-m3, from origin/main)

The name `wip/i1326-lowcount` was taken on origin by another branch, so this one ends in `-m3`.

```
830780f93 newmath: add the driver counting growing modes below D = 4
52677c2fe newmath: tabulate, check and plot the growing modes below D = 4
94f53a407 newmath: resolve the low-D feature with narrow domains in low_count
62c577c9b newmath: write low_count's solver logs while they run
458f2814f newmath: run low_count's solver on one thread
73bdbe4ef newmath: check low_count's rates against the shooting method's
b5757b379 newmath: add low_count's finer narrow grid
5643f65f5 newmath: say that low_count's walk solves D = 3.5 too
d8d6b1706 newmath: compare low_count's grids only where the period is reached
d9edaa211 newmath: require low_count's listed rates to reach a decaying one
c337e9a8f newmath: count one growing spherical mode down to D = 3.05
bbd0546fd notes: say how the two stored periods at D = 3.02 differ
```

This file is one more commit on top; drop it.

Raw output: `I1326-lowcount-m3` of choptuik-large-d-raw2, on its main at 7525ac85 (21 MB).

## Commands

| command | exit | decisive line |
|---|---|---|
| `low_count.py walk` | 0 | periods down to D = 3.225 |
| `low_count.py table DIR --write` | 0 | 18 rows |
| `low_count.py check` | 0 | `check passed (18 rows)` |
| `check --mutate=extra` | 1 | `FAIL D 4 G1: 2 growing modes` |
| `check --mutate=grid` | 1 | `FAIL D 4: the grids differ by 2.00e-04 in the growing rate` |
| `check --mutate=cone` | 1 | `FAIL D 4 G1: no rate at the cone's kappa/h` |
| `check --mutate=zero` | 1 | `FAIL D 4 G1: 1 zero rates, not 2` |
| `check --mutate=gamma` | 1 | `FAIL D 4 G1: 1/rate - gamma = -2.00e-06` |
| `check --mutate=shooting` | 1 | `FAIL D 4 G1: rate - shooting = -2.00e-06` |
| `check --mutate=period` | 1 | `FAIL D 4: 1 resolving grids, not 2` |
| `check --mutate=tail` | 1 | `FAIL D 4 G1: the listed rates do not reach a decaying one` |
| `low_count.py plot --check` | 0 | `plot matches` |
| `make_doc_index.py check` | 0 | `check: pass` |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4857 links, 0 broken |
| `check_csv_makers.py` | 0 | 1518 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

## Not done

- Nothing below D = 3.05 passes all bars. D = 3.01 has one grid. D = 3.003 did not solve.
- `low_count.py run` was used in parts (`--only`). H3 at 3.02, H1 at 3.01 and the 3.003 trial were started by hand
  (raw `tries/`). The whole chain was not rerun from an empty folder. `starts` was rerun and gave identical files.
- The first walk ran one process on 4 threads; later runs used one thread each.
- I did not record peak memory.

## Things to look at in the repository

- **The stored periods at D = 3.02 disagree by 6e-8.** `solutions_all_D.csv` has 2.2033044691 (RT, M 96; it moves
  5e-19 from M 64). `delta_tilted_lowD.csv` has 2.2033045298 (M 320, `resolved` 0). I changed neither.
- In `solutions_all_D.csv` that row's `error`, 4.7e-19, is the change from M 64 to M 96, not a bound.
- `low_count.csv` gives `growing` = 2 at D = 3.02 and 3.01, because the rate near κ/h is outside the bar there.

## The half run on dh610 (`~/Source/out-t5modes`)

It showed one mode and the cone's rate at D = 3.8, 3.4, 3.18, 3.14, 3.1 and 3.06, and failed or gave nonsense at 3.5,
3.3, 3.2, 3.0475 and at 3.02 and below. At D = 3.1 it has 4.988388 against 4.988390 here. It is not in the note.

## relations.csv

- **R026** (γ = 1/λ): confirmed within 3.3e-9 at D = 4, 3.5, 3.4, 3.3, 3.2, 3.1, 3.05, between the flow's rate and the
  stored γ.
- **R033** (2k - 1 growing modes): sharpened for solution 1. Addition to `how_well`: "solution 1 also at D 3.5, 3.4,
  3.3, 3.2, 3.1 and 3.05: one growing mode among the ten largest multipliers of the half-period map, two grids".
- **R172** (the one-mode solution): stays open; its one-mode condition is now counted down to D = 3.05.
- **New row:**
  - topic: Growing modes
  - thing_a: number of growing spherical modes of solution 1
  - thing_b: D between 3.05 and 4
  - relation: One at D = 4, 3.5, 3.4, 3.3, 3.2, 3.1 and 3.05; 1/λ is γ there.
  - kind: law
  - status: numerical evidence
  - valid_for: solution 1, seven D from 3.05 to 4
  - how_well: two grids per D agree in λ within 1.3e-7; |1/λ - γ| ≤ 3.3e-9
  - graph: solver/newmath/low_count.svg
  - source: notes/LOW_COUNT.md

## Proposed findings row

> Solution 1 has one growing spherical mode at D = 4, 3.5, 3.4, 3.3, 3.2, 3.1 and 3.05 (ten largest multipliers of the
> half-period map, two grids each), and 1/λ is the stored γ within 4e-9. At D = 3.02 two grids agree on all ten rates
> but fail the period and cone tests; D = 3.01 is open. Numerical evidence. notes/LOW_COUNT.md, #1326.

## Proposed issue comment

> Choptuik's solution has one growing spherical mode at D = 4, 3.5, 3.4, 3.3, 3.2, 3.1 and 3.05, on two grids each,
> and 1/λ is the stored γ within 4×10⁻⁹ (numerical evidence). At D = 3.02 two grids give all ten listed rates alike
> within 1×10⁻⁴, but neither passes the period and cone tests; D = 3.01 is open. The note is `notes/LOW_COUNT.md`, with
> proposed wording for the paper's open question in section 6.
