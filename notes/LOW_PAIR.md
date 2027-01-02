# The slowest pair of a test field at high solutions, D = ∞ (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Program
`solver/newmath/low_pair.py`, tables `low_pair*.csv` beside it. Everything here is numerical evidence.

![The slowest pair's rate, its frequency and the second pair's rate against the solution number](../solver/newmath/low_pair.svg)

## Answer

On solution k a test field has pairs of modes λ ± i·w that grow (λ > 0). The slowest of them stops growing between
solutions 21 and 22. From 22 to 30, the highest solved, it decays, with λ between −0.025 and 0. It goes on falling,
and does not turn back by 30.

A spherical mode of the solution itself has rate λ + 2, so there this pair still grows, and it still counts towards the
solution's 2k − 1 growing modes. The solution's other modes were not counted here.

[WHY_2K_MINUS_1.md](WHY_2K_MINUS_1.md) had extrapolated that this pair reaches zero near solution 22. The solves show
the change between 21 and 22.

## Values

| solution | λ, forecast | λ, solved | w, forecast | w, solved |
|---|---|---|---|---|
| 16 | 0.0210 | 0.02089 | 1.0537 | 1.0536 |
| 18 | 0.0125 | 0.01208 | 1.0505 | 1.0503 |
| 20 | 0.0050 | 0.00435 | 1.048 | 1.0476 |
| 21 | | 0.00081 | | 1.0464 |
| 22 | −0.0012 | −0.00254 | 1.045 | 1.0454 |
| 25 | −0.0095 | −0.01164 | 1.042 | 1.0429 |
| 30 | −0.021 | −0.0244 | 1.039 | 1.0400 |

The forecasts were written before any solve. Every solved λ lies inside the range of the five fits in
`low_pair_forecast.csv`.

`lam_spread` in `low_pair.csv` is the largest difference between the finest block and any other block or radial
scaling. It is a spread, not a bound. It is 1e-5 at solution 21 and largest, 3.7e-4, at solution 30. At solution 21 it
is 80 times smaller than λ, and at 22 it is 300 times smaller. So the change of sign is resolved.

## Stored forecasts at solution 20

| source | λ | w |
|---|---|---|
| `chain_forecast_20.csv` | 0.0052 | 1.0479 |
| `mode_tones_forecast_20.csv`, tone 1, corrected | 0.087 | 1.099 |
| `mode_tones_forecast_20.csv`, tone 1, averaged | 0.188 | 1.086 |
| solved here | 0.0043 | 1.0476 |

The values −0.100 and +0.025 in `mode_tones_forecast_20.csv` are its tone 0. That is the front dot's tone, whose true
value is λ = 0 ([MODE_TONES.md](MODE_TONES.md), section 8). It is not this pair.

## Known cases

| solution | stored λ | solved here | stored w | solved here |
|---|---|---|---|---|
| 11 | 0.050137043 | 0.050137356 | 1.067051983 | 1.067051561 |
| 12 | 0.043171 | 0.043171 | 1.063561 | 1.063561 |
| 15 | 0.025753 | 0.025793 | 1.055781 | 1.055647 |

Solution 15 differs from the value in `chain_high.csv` by 4e-5 in λ and 1.3e-4 in w. That is inside the step of that
Newton solve, 3.4e-4.

## Method

Each value is one root of the determinant of the pencil of `solver/inner_conv/mode_field_dd.py`, factorized in
double-double, found by the secant method. Newton's method on the pencil, which the lower solutions used, does not
converge from about solution 22 at the radial scaling 0.7. The exact root λ = 0 is solved on the same block, and a run
fails if it comes out more than 1e-4 off.

A block keeps the powers 0..J of the radius and the odd harmonics up to M. J has to be the state's own count or more:
with 16 powers fewer the exact root 0 is off by 0.011 at solution 15, and those runs fail.

## Winding count

`mode_field_dd.py walk` counts the rates of solution 23 right of a line in one rectangle, with |Im| ≤ 1.0716 ω. It does
not use the list of roots it is compared with, which came from the secant method. The table is `low_pair_count.csv`.

| line, Re | counted | listed right of it | of these in one period | growing pairs |
|---|---|---|---|---|
| 0.003 | 44 | 44 | 42 | 21 |
| −0.02 | 49 | 49 | 46 | 21 |

One period is −ω < Im ≤ ω, which leaves out second copies of a rate. So solution 23 has 21 growing pairs, not 22.

The line at −0.02 takes in four more rates in one period: the exact roots 0 and iω, and the slowest pair. So nothing
else lies between −0.02 and 0.003. A walk against the list with one root taken out fails, 44 counted and 43 listed.

The block of the count, J = 210 and M = 33, is coarser than the finest in the tables. The slowest pair is at −0.0049
there and at −0.0057 on the finest, and the second pair at 0.5291 and 0.5279.

## Where it tends

Fits in 1/ω, with ω the solution's own frequency, and in 1/k through solutions 16 to 30, carried to infinity
(`low_pair_limit.csv`):

| fit in | λ of the slowest pair | its w | λ of the second pair | its w |
|---|---|---|---|---|
| 1/ω | −0.19 to −0.22 | 0.99 to 1.08 | 0.17 to 0.26 | 2.00 to 2.18 |
| 1/k | −0.07 to −0.11 | 1.02 to 1.03 | 0.37 to 0.43 | 2.04 to 2.06 |

Each range runs over lines and parabolas, from solution 16 and from solution 20. It is a spread over fit choices, not
an error bar.

The limit of λ is not determined: the fits differ by a factor of three. They are all negative and all far above −2.

The frequency is not a multiple of the solution's own, which is 7.3 to 9.3 on solutions 16 to 30. It falls towards a
value near 1, and the second pair's towards one near 2. The fits do not settle whether the limits are exactly 1 and 2.

## The second pair

The second slowest pair falls too, from λ = 0.565 at solution 16 to 0.501 at solution 30. It falls more slowly than the
first, and every fit carried to infinity keeps it growing. Nothing here says it is on the same way.

## For the paper

Section VI, in the paragraph on the limits of the counting argument, could say:

> The pairs do not all stay growing: from solution 22 to 30, the highest we solved, the slowest decays as a test field,
> with a real part between −0.025 and 0, which is still above −2, so the solution keeps its two modes.

The argument there needs every pair to stay above −2, not above 0. Its assumption that no mode passes at any other place
does not hold for the slowest pair: it crosses zero between solutions 21 and 22.

The caption of Fig. 7 needs no change, since the figure shows solutions 1 to 11.

## What this does not show

- Nothing above solution 30.
- The count is at one solution and one block.
- No bound on the truncation error. The spreads are differences between blocks.

## Run it

From the root, with the records of the raw-data folder:

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
    python3 solver/newmath/low_pair.py table ../choptuik-large-d-raw2/I1326-lowpair-mm5/runs ../choptuik-large-d-raw2/I1326-lowpair-mm5/count --check
    python3 solver/newmath/low_pair.py plot --check

Both checks fail with `--mutate=state`.
