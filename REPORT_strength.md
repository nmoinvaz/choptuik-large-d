# Why the pull between the two lowest rates goes with k/(D - 2) (#1326)

## Verdict

Numerical evidence: S/S(D = infinity) of the first pair is one curve of the echo's length for solutions 5 to 9 (slope 2R at
omega = omega_inf, R = 0.936), so at large k, where the limit curve fixes omega^2/omega_inf^2 as a function of k/(D - 2),
the strength is dS/dz = 2 c1 R = -13.0 (with S(D = infinity) -> 1, assumed). Neither R nor the curve is derived, and the
premise of step 2 is false: the D = infinity solutions have one wave, not k.

| Step | State |
|---|---|
| 1, slope at D = infinity | done for k = 2 to 12 (M 29) and 14 (M 25). `dw` carries it; `lop` gives 1.7 to 1.8. Still moving: -31.0 to -19.4 |
| 2, one share per wave | premise false, no shares to compare |
| 3, derive the constant | not derived. The scaling in omega is checked symbolically; one step of the argument is assumed |
| 4, finite D switches | done for solutions 3 and 4 at three D each. `lop` off keeps both pairs apart |
| added: S/S(infinity) against q | reproduced for solutions 5 to 9 from the repository's tables; not derived |

### The added check, S/S(infinity) against q = omega^2/omega_inf^2

| Quantity | Sent | Here |
|---|---|---|
| runs | 58, solutions 5 to 11 | 43, solutions 5 to 9 |
| rms of a cubic in q - 1 | 0.0046 | 0.0035 |
| rms of a cubic in z | 0.0075 | 0.0066 |
| q at S = 0, k = 5, 6 | 0.366, 0.366 | 0.367, 0.366 |
| Delta/Delta_inf at S = 0, k = 2, 3, 4 | 1.57, 1.62, 1.64 | 1.570, 1.622, 1.644 |
| (1 - S/S0)/(1 - q), D 1626, k = 6 | 1.872 against 1.877 | 1.872 against 1.877 |

- Not checked: solutions 10 and 11. The tables on this branch have no run of them, and no real pair past solution 6, so the
  q at S = 0 quoted for k = 7 to 11 is not confirmed.
- The finite-D rates are the stored ones; R and S(infinity) are from this task's own D = infinity solves.
- Delta/Delta_inf as the cubic's variable does better than q: 0.0023.
- The equations give 2R per solution numerically (step 1). They give neither its large-k value without the solved states
  nor f: there is no large-omega leading order to expand in nu (CONNECTION_LAWS 6 is off by 27% to 37%).

## Commits on wip/i1326-strength

| Commit | Title |
|---|---|
| a09b0af37 | newmath: split the first pair's slope at D = infinity by term |
| b4a8e4776 | newmath: skip the second eigen solve once the first has converged |
| d07db8228 | newmath: follow the finite-D first pair with reaction terms switched off |
| 23cd35aa6 | newmath: count the waves of the D = infinity solutions outward from the center |
| 60c502997 | newmath: tabulate the slope at D = infinity and fit its limit |
| a9dcece58 | newmath: take three inverse iteration steps before accepting a root |
| a9e013602 | newmath: check the large-omega form of the mode equations symbolically |
| 615b0e253 | newmath: collect the switch runs and tabulate the slope to k = 12 |
| 8f833b480 | notes: record what sets the pull's strength at large D, first version |
| 0092c1cf1 | newmath: put the first pair's swing on one curve against the echo |
| 1333dcd05 | newmath: number the pairs by Re L and unfold the mirrored one |

The last commit of the branch adds REPORT_strength.md only; drop it. SOFTWARE.md (one count) and notes/README.md (one row)
were changed by `make_doc_index.py write`.

Raw folder I1326-strength-win2 is on main of choptuik-large-d-raw2 (59bb81c).

## Commands, run from the root on the final code

`P` is venv-i1274's python, `S` the states of I1326-slopeproof-sprite, one thread.

| Command | Exit | Decisive line |
|---|---|---|
| `pull_strength.py check S/n2.txt` | 0 | PASS; a1 against dot_slope.py relative 1.0e-11 |
| `... --mutate=drop` | 1 | 3 FAILED |
| `... --mutate=recur` | 1 | 2 FAILED |
| `... --mutate=psi` | 1 | 1 FAILED |
| `pull_strength.py waves S/n2.txt ... S/n7.txt` | 0 | waves per echo [1], solutions 2 to 7 |
| `... --mutate=wave` | 1 | 6 FAILED |
| `pull_strength.py scaling` | 0 | PASS |
| `... --mutate=power` | 1 | 2 FAILED |
| `pull_strength.py table` | 0 | CSVs unchanged |
| `pull_strength.py limit` | 0 | planted alpha 3.3, farthest 0.0102 (< 0.02); 2 c1 R mean -13.006 |
| `... --mutate=plant` | 1 | farthest 0.3546 |
| `pull_strength.py curve` | 0 | rms 0.00348 <= 0.007 |
| `... --mutate=other` | 1 | rms 0.00917 |
| `pull_strength.py switch 3 32.5204 STATE --reaction=DIR --switch=none --J=60 --M=17` | 0 | off by 4.0e-05 (< 0.003) |
| `... --mutate=sign` | 1 | off by 9.7e-01 |
| `pull_strength.py collect` (the seven sw_*.csv) | 0 | 135 rows, unchanged |
| `plot_pull_strength.py --check` | 0 | both SVGs current |
| the same after one byte added to an SVG | 1 | DIFFERS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 390 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py check` | 0 | pass |
| `check_la_sites.py` (in solver/proof) | 0 | 0 left |
| `check_csv_makers.py` | 0 | 856 named by a script |

The D = infinity solves are `pull_strength.py slope STATE... --J= --M= --csv=`; each run's log is in the raw folder.
No script needs an 80-bit long double.

## Forecasts that missed

| Forecast | Outcome |
|---|---|
| `lop` carries more than half of the slope | `dw` does |
| k = 10 moves < 0.05% at the larger block | 0.079% |
| solution 4 D 34.116 reproduced within 10% | +27%, near its meeting |
| solution 4 D 30.5369 has two real roots | one found |
| k = 14 eigen residual below 1e-7 | 2e-6 |
| the curve's control reaches rms 0.02 | 0.0092 (still fails the bar) |

All forecasts and scores are in forecast.md.

## Not done

- R and the curve f are not derived.
- k = 16 at D = infinity: the background did not converge at (120, 29); its state has 141 powers.
- k = 14 is at 25 harmonics and is left out of the fits.
- Solution 4 at D 30.5369 with only `lop` and `dw`: one real root, partner not found.
- Solutions 10 and 11 in the q check.

## Wrong or misleading, not changed

- The task's step 2 premise: no row of k waves at D = infinity, since the light cone falls onto the center as e -> 0.
- The task says dot_slope.csv has k = 2 to 8. It has 2 to 7; k = 8 is in dot_slope_blind_slopes.csv.
- dot_slope.csv block B, k = 7: m = 5 (4.84 + 4.78i) is the mirror image of the sixth pair and m = 6 is the fifth.
- The task points to I1326-finite-modes and I1326-chaind-dh370 for finite-D states. The accurate ones used here are in
  choptuik-large-d-raw I1326-ninth-mm5/newton/nodes.
- mode_reaction.py on wip/i1326-reaction: `root_near` accepts a step below tolerance at the first iteration, from a random
  vector. It returned unmoved roots twice.

## Proposed findings row

Numerical evidence: the first pair's squared swing over its D = infinity value is one curve of the echo length for solutions
5 to 9 (rms 0.0023; 0.0066 against k/(D-2)). Its slope in omega^2 is 2R, R = 0.936; with the limit curve's c1 the strength
is -13.0. `dw` carries the slope. The D = infinity solutions have one wave, not k. R and the curve are not derived.

## Proposed issue comment

**Why the pull goes with k/(D − 2)** (numerical evidence; `notes/PULL_STRENGTH.md` on `wip/i1326-strength`)

The first pair's squared swing S, over its value at D = ∞, is one curve of the echo's length for solutions 5 to 9. At large
k the limit curve makes that length a function of k/(D − 2), which gives dS/dz = 2c₁R = −13.0 with R = 0.936.

| Scenario | Behavior |
|---|---|
| solutions 5 to 9, against Δ/Δ∞ | one cubic, rms 0.0023 |
| the same, against k/(D − 2) | rms 0.0066 |
| the pair meets | at Δ/Δ∞ = 1.65 (k = 5, 6) |
| D = ∞, k = 2 to 12 | dS/dz from −31.0 to −19.4, carried by e(1 + 2u∂u)Z |
| finite D, `lop` off, solutions 3 and 4 | the pair stays apart |

Not derived: R and the curve. The D = ∞ solutions have one wave at every k tried, so there is no share per wave.
