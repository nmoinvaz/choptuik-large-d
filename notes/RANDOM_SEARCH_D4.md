# Newton from random starts for echoing solutions at D = 4 (#1326)

**Verdict.** VERDICT

## 1. The solver

The equations, grids and state files are those of [FLOW_PERIOD.md](FLOW_PERIOD.md): the function H on a light ray
returns as −H after half a period h, and the ray is cut into pieces in time (multiple shooting). The crate
`solver/newmath/flow_random` is new. It has the flow in float64, checked against the double-double flow of
`flow_period` (`check`, exit 0; `mutate=tangent`, exit 1), and a residual in double-double near a solution, without which
solutions 5 and 6 stall.

Damped Newton alone found nothing from random starts. Its matrix is close to singular away from a solution, and its
step is many times the field. Three changes made random starts converge:

- shooting pieces at most 0.2 long in place of 0.55,
- Levenberg-Marquardt on the sum of squares of the residuals, first on a coarser grid, then on the search grid,
- damped Newton after it.

Near solutions 1 and 2 this converged in 8 of 10 trial starts (h off by up to 25 %, the field by up to 30 %), where the
long pieces gave 3. Deflating the zero solution was tried and removed: it drove h outward.

## 2. A start

A start depends on its seed alone (`random_search4.py`, `draw`):

- h, uniform from 0.5 to 12;
- one to three stored solutions, each with its number uniform among 1 to 7 and its D uniform among the stored ones from
  4 to 8, with random weights and a random phase, each stretched in time to h;
- a smooth change of 1 to 30 % of the largest stored coefficient: Chebyshev polynomials of degree 0 to 2 in X times the
  lowest harmonics that keep the closing sign.

A start ends as: **converged**; **zero** (the field fell below 0.02); **stuck** (no step makes progress); **period out**
(h below 0.3 or above 14); **blowup** (a piece of the start cannot be evolved); **time** (300 s).

## 3. Known cases

KNOWN

## 4. D = 4

RESULTS4

## 5. The same sign after a full period

RESULTSPLUS

## 6. What a missed solution would look like in these counts

ESTIMATE

## 7. Limits

LIMITS

## Reproducing

```
cd solver/newmath/flow_random && cargo build --release
python3 solver/newmath/random_search4.py check
```

The second command needs nothing but the tracked CSV files: it draws every start again from its seed and recounts them.
A full run needs the stored solutions of the second raw-data repository
(`git clone git@github.com:nmoinvaz/choptuik-large-d-raw2`), then `library`, `known`, `run`, `confirm` and `table` as
the script's header gives them.
