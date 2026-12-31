# Almost round collapse at D = 3.6, 3.5 and 3.4 (#1335)

## Verdict

From ε² = 0.01 the l = 2 distortion grows as linear theory says, neither slower nor faster: within 3.1% of the linear
size up to f₂ = 0.16 at D = 3.5 and 0.15 at D = 3.4, at l ≤ 4 (and l ≤ 16 at D = 3.4). On both resolutions asked for
(60 nodes with l ≤ 16, 80 nodes with l ≤ 24) that holds only to f₂ = 0.06, so beyond 0.06 it is not a result by the
task's rule.

No run makes two centers or settles; the closest runs that pass 0.1 disperse (l ≤ 4 and 16 only). No threshold is
claimed, because the 2m/r stop calls false black holes at large distortion. The linear rate to 0.02 could not be tested.

Note: `notes/AXI_LOWD.md`. Branch `wip/i1335-axi3`. Raw: `I1335-axi3-win2/` in choptuik-large-d-raw2, commit 403b1f85.
About 10.5 of the 12 hours.

## Forecast, scored

| forecast | result |
| --- | --- |
| E(τ) = A e^(κτ), A = 1.4 to 1.6×10⁻³ | every value within a factor 1.5 |
| D = 3.6 stays below 0.05 (80%) | missed by 0.0005 at τ = 11; the whole run reaches 0.088 |
| D = 3.5 passes 0.1 (55%), not 0.2 (85%) | both right |
| D = 3.4 passes 0.2 (55%) | 0.25 at l ≤ 4; 0.14 at l ≤ 16. Not shown |
| linear within 1.2 while E < 0.1 (75%) | right |
| slower than linear past 0.1 (60%) | wrong |
| past 0.2 only disperses (70%) | right at l ≤ 4; no two centers (8%), no settling (5%) |
| l = 2 wins | right |
| round period within 0.01 at 60 nodes (70%) | right, within 0.0007 |

## Commits

```
0f4cf2541 matter: add the collapse runs of almost round data below D = 3.8
475a33793 matter: aim the runs of another angular resolution at the threshold
2eb4369ad matter: read the rates from two modes and draw the field
85a77c712 matter: record that almost round data below D = 3.8 grow linearly
c31999e78 matter: state where the almost round runs are limited
```

`git merge-tree` against origin/main: no conflict.

## Commands

The repository checks, each exit 0:

| command | decisive line |
| --- | --- |
| `wrap_prose.py --since origin/main` | 0 of 425 files gained prose lines over 120 |
| `proof_status_lint.py` | exit 0 |
| `check_links.py` | 3658 links checked, 0 broken |
| `make_doc_index.py write`, then `check` | check: pass |
| `solver/proof/check_la_sites.py` | 0 left, 0 stale exemptions, 0 false premises |
| `check_csv_makers.py` | exit 0, 1295 tracked CSVs |

`make_doc_index.py write` writes CRLF on Windows. The two files it changed were put back to LF.

The checks of `axi_lowD.py`, from `solver/matter` (all of them with their arguments are in `checks.txt` in the raw
folder):

| command | exit | control | exit | decisive line of the control |
| --- | --- | --- | --- | --- |
| `selftest` | 0 | `--mutate=nan` | 1 | bracket (1.5, 1.7), want (1.5, 2.0) |
| | | `--mutate=order` | 1 | next amplitude 2.625, want 1.625 |
| | | `--mutate=sign` | 1 | planted two modes, residual 0.32 |
| `known` | 0 | `--mutate=rate` | 1 | residual 0.43 and 0.075 |
| `echo --check` (60 and 80 nodes) | 0 | `--mutate=drop` | 1 | FAIL stored table |
| `compare --check`, seven tables | 0 | `--mutate=factor` | 1 | FAIL stored table |
| `shares --check` (D = 3.4, 3.5) | 0 | `--mutate=swap` | 1 | FAIL stored table |
| `picture --check` (l ≤ 4, 16) | 0 | `--mutate=degree` | 1 | FAIL stored table |

Two commands exit 1 by their verdict while the stored table matches:

- `compare` of D = 3.5 l ≤ 24 against l ≤ 4: the two differ by 20% at τ = 6. They agree to τ = 5.
- `growth --check`: no fit has a residual at or under 0.03, so the rate test fails.

## What changed after seeing data

- The rate fit. A least-squares fit of two modes failed on planted data; a fourth-order recurrence replaced it. It passes
  planted data and the D = 3.8 profile, and fits no profile here.
- The comparison with ten times a run at ε² = 0.001 was added, with u\* fitted over τ = 2 to 6.
- D = 3.4 was bisected with `--bh 0.99` after the 0.85 stop gave a false threshold.
- A first comparison said the D = 3.4 run is 14% faster than linear at τ = 7. That was the small run leaving early. With
  a deeper small run it is 1.0 to 2.6%.

## Not done

- D = 3.6 at l ≤ 4 on 60 nodes only.
- D = 3.5 at l ≤ 24 on 80 nodes to τ = 5 only. The l ≤ 24 aims stopped at bracket widths near 10⁻⁹.
- The rate to the bar of 0.02.
- Pictures at D = 3.4 only, from the l ≤ 4 run; the l ≤ 16 run gives the same places of the largest |psi|.
- ε² = 0.03 and 0.1: not needed, since ε² = 0.01 passes 0.1.
- The aim at D = 3.5, ε² = 0.001, ended with "the depth was not reached in 14 rounds" (exit 1). Its closest run is used.

## Wrong or risky elsewhere

- The task text gives the period at D = 3.4 as 3.3660. `hp/data/solutions_all_D.csv` has 3.36625.
- `axi_bisect.py` counts `black_hole_nan` as a black hole. A run that ends on a NaN is no side of a bracket.
- The 2m/r stop at 0.85, the default of `axi_collapse`, makes false black holes once the distortion is large. A
  bisection then converges to the amplitude whose peak touches the stop. This applies to any bisection at large
  distortion with that stop.

## Proposed findings row

> Axisymmetric collapse from eps^2 = 0.01 at D 3.5 and 3.4: the l = 2 distortion stays within 3.1% of linear growth up
> to f2 = 0.16 (l <= 4; also l <= 16 at D 3.4), and to 0.06 with l <= 24 on 80 nodes too. No two centers in those runs.
> No threshold is claimed: the 2m/r stop fails at large distortion (numerical evidence).

## Proposed issue comment

> Almost round data (ε² = 0.01) below D = 3.8: the distortion grows to f₂ ≈ 0.15 during the collapse, at the linear
> size. Both asked resolutions confirm this to 0.06, the lower two to 0.15. No slowing, no speeding up, no two centers.
> What blocks going further at D = 3.4 is that there is no reliable black-hole test once the data are distorted: the
> 2m/r stop gives false calls. Details in notes/AXI_LOWD.md.
