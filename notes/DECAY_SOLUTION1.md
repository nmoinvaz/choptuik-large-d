# The slowest decaying mode of solution 1 is real with a sign change, −0.895 at D = 4 and −0.96 to −0.98 at D = 12 (#1331)

Status words are those of the README: *numerical evidence* throughout. Nothing here is proved or certified.

The question: how fast does a tuned collapse settle on Choptuik's solution 1? In the flow formulation (H = φ + (2/n) r
φ_r on outgoing cones, X = r/R, clock s = −ln R, n = D − 2) solution 1 returns as −H after half a period h = Δ/2. The
linearized half period map has eigenvalues exp(λ h), and λ is per unit of −ln T. A deviation that is a sum of decaying
modes shrinks per half echo by exp(λ₁ h) of its slowest mode once the others have died.

## Result

| D | slowest decaying rate | how it was found | multiplier per half echo exp(λ₁h) |
| :-- | :-- | :-- | :-- |
| 4 | −0.8947 | settled on 3 sources; rt program −0.89469 | −0.214 (h = 1.7227) |
| 5 | −0.9371 | settled | −0.221 |
| 8 | −0.9715 | settled, 4 sources | −0.268 |
| 9.5 | −0.9756 | settled at 5e-3 on 4 sources | −0.287 |
| 12 | −0.9786 to −0.9772 | carried from D 5 to 9.5 | −0.311 |
| 12 | −0.961 ± 0.035 | mean and sd over 11 grids, not settled | −0.317 |

- The slowest decaying rate of solution 1 is real, with a negative multiplier (phase π): the deviation changes sign
  every half echo. It moves from −0.8947 at D = 4 to −0.9756 at D = 9.5 and flattens (table in
  `solver/newmath/decay1/data/decay1_settled_bar5e-3.csv`). No complex pair with real part above −1.2 settles at any D.
- **At D = 12 the slowest decaying rate does not settle.** The slowest real rate with a negative multiplier of each grid
  has mean −0.961, median −0.960 and sd 0.035 over 11 grids (−1.0225 to −0.9151); a twelfth grid has a complex pair at
  −1.09 ± 2.44i in that place. The sd over grids grows with D: 0.0013 at D 9, 0.0041 at 10, 0.017 at 11, 0.035 at 12
  (`data/decay1_spread.csv`); the mean stays between −0.9740 and −0.9779 from D 9 to 11. The class of functions on which
  a rate near −0.976 is defined has P = 7.5 derivatives at the cone, more than the grids resolve (settling stops at
  about 5.4 to 6). More pieces did not help: 40, 48, 64, 96, 128 pieces give −0.9414, −0.9313, −0.9224, −0.9151,
  −0.9361. The sd is a spread over grids, not an error bar. The extrapolation in 1/D from D 5 to 9.5, over six fit
  choices (degree 2 and 3, first point 5, 6, 7), gives −0.9786 to −0.9772: also a spread over fit choices.
- The approach in the tuned runs at D = 12 (`solver/matter/data/aim_tune_zeros.csv`, runs with J 80) is 0.318 (range
  over fit windows 0.288 to 0.378) and 0.376 (0.323 to 0.489) per half echo. The extrapolated rate gives 0.3107 to
  0.3113, the mean over grids 0.317. The task forecast of −0.80 to −0.95 (0.32 to 0.38) is met by the direct grids (five
  of 11 lie above −0.95) and missed at its slow end by the extrapolation. The two fitted runs straddle both.
- At D = 4 the tuned collapse from a Gaussian shell shows four extrema of φ at the center that follow the solution, then
  grid noise. One ratio of successive deviations of the gap ratios is resolved, 0.094 (dx from 3e-4 to 2e-5), not 0.214.
  Nothing else is resolved, so the D = 4 collapse does not show a clean exponential.

## 1. Which class of functions

A perturbation (1 − X)^p at the outgoing cone grows at rate n/2 − λ_g (1 + p), λ_g the light cone's rate (0.6139 at D =
4, 0.7039 at D = 12). The rate λ is therefore defined on functions with P(λ) = (n/2 − λ)/λ_g − 1 derivatives at the
cone, smooth up to the closed cone or C^k with k above P. Rough functions decay at every rate below n/2 − λ_g, so for
them no rate is defined. The column `cone_class_p` of the settled tables gives P at each rate. GROWTH_LOW_D.md §8 put
the settling edge at about 5.

## 2. What settles

A rate settles at a D when every source (a state file times a quadrature grid of `growth_low_d.py rates`) gives a real
rate within BAR of it, relative above 1, and at least three sources agree (two grids agree by chance at deep rates, D 8:
−5.49 and −7.14). Grids: a, b, e, g at every D; h, i, j at D 9 to 12; o, p at D 9, 11, 12; k, l, n at D 10.5 and 12 (m
failed: more coefficients than points). Grids c (12 pieces) and d (10 pieces) are too coarse from about D 8.5 (at D = 9
c gives −1.0588 and d a pair −1.1168 ± 2.355i, a, b, e, g agree at −0.9738 to −0.9748), so the tables leave them out
(`--skip=_c,_d`). That choice was made after seeing the grids disagree.

| D | p | λ₁ (bar 2e-3) | λ₁ (bar 5e-3) | λ₂ (settled) |
| :-- | :-- | :-- | :-- | :-- |
| 4 | 2.09 | −0.8947 | −0.8947 | −1.7384 (p 3.46) |
| 5 | 2.96 | −0.9371 | −0.9371 | −1.8255 |
| 6 | 3.72 | −0.9563 | −0.9563 | −1.8719 |
| 7 | 4.41 | −0.9660 | −0.9660 | none |
| 8 | 5.07 | −0.9715 | −0.9715 | none |
| 8.5 | 5.39 | −0.9734 | −0.9734 | none |
| 9 | 5.71 | none (spread 4.4e-3, 9 sources) | −0.9745 | none |
| 9.5 | 6.01 | none | −0.9756 | none |
| 10 to 12 | 6.3 to 7.5 | none | none | none |

- The second rate settles up to p of about 5.2 (D 6; −1.8859 at D 6.5 only within 5e-3), the third only at D = 4 and 4.5
  (−2.5314, −2.6338). Deeper rates do not settle.
- The spikes that appear on single grids at D ≥ 9.5 (0.74, 0.20, −0.16, 0.45, 0.17) do not settle and are not modes.
- Known cases at D = 4 come out: growth 2.674078, light cone 0.613855, rate 0 twice.
- The walk of solution 1 in D used steps of 0.5 to D = 10 and 0.25 beyond (flow_period `solve`, `it=30`). Jumps of 1 at
  D = 9 and `it=10` at D = 10.5 and 10.75 failed (cap reached with the residual still falling); those folders are void.

## 3. The second program

`family_referee.py modes` (float64 subspace iteration) at D = 4 on the same stored state file. It shares the flow
formulation and the state file with `growth_low_d.py`, and no code. The rt program (`solver/rt/data/rt_modes.csv`, M =
24) shares neither.

| program | λ₁ | λ₂ |
| :-- | :-- | :-- |
| growth_low_d.py, 4 sources | −0.894691 | −1.738363 |
| family_referee.py N 14 | −0.8944 | −1.7404 |
| family_referee.py N 18, 10 turns | −0.8947 | −1.7395 |
| family_referee.py N 22 | −0.8947 | −1.7382 |
| rt | −0.8946910705 | |

The program also returns a complex pair that moves with N (−0.95 ± 1.06i, −0.91 ± 2.45i, −1.69 ± 0.87i): it is absent
from the four grids and from rt, so it is not a mode. The third rate (−2.5314) is not converged there (−2.51 to −2.55).

## 4. Against the evolutions

`aim_fit.py fit` takes the column `change_from_last_zero` of the tuned runs of solution 1 at D = 12 and fits ln|c_k|
against the zero index over windows of 4 to 8 zeros, between the largest change and the zero where the growing mode's
difference reaches 1e-8.

| run | zeros | m (median) | range over windows | rate |
| :-- | :-- | :-- | :-- | :-- |
| s1_e0_J80 | 5 to 12 | 0.318 | 0.288 to 0.378 | −0.958 |
| s1_m1_e1e-4_J80 | 6 to 13 | 0.376 | 0.323 to 0.489 | −0.819 |
| s1_m1_e1e-4 (coarse) | 5 to 13 | 0.521 | 0.380 to 0.748 | −0.545 |

The ranges are spreads over fit windows. The lo and hi ends of a run share one sequence before they split, so they are
not two measurements. The coarse run does not resolve the change and is not used. Runs `grid_*` and `stay_*` gave no
rows and were not looked into.

## 5. D = 4 from ordinary data

`collapse_d4.py`: the equations and grid of `ell_collapse.py` at l = 0, with its nan entry set to 0. A Gaussian shell
exp(−(r − 3)²) times A. The critical amplitude is 0.18536881676714 to 0.18536881676715 at dx = 2e-5 (brackets at dx
1e-4: 0.185368816940; 4e-5: 0.185368816767). The extrema of φ(0, t):

| k | time | value |
| :-- | :-- | :-- |
| 0 | 2.431145 | 0.53822 |
| 1 | 3.480400 | −1.25198 |
| 2 | 3.779171 | 1.54317 |
| 3 | 3.835521 | −1.53346 |
| 4 | 3.845620 | 1.5642 (differs by 4e-3 between dx 2e-5 and 4e-5) |

The gap ratios are 0.2847, 0.1886, 0.1793 against exp(−Δ/2) = 0.17858. The deviations are 0.1062, 0.0100, 0.0006 to
0.0007. The ratio of successive deviations is 0.0944 to 0.0956 at dx 3e-4, 1e-4, 4e-5 and 2e-5 for the first, and 0.064
to 0.107 for the second, which changes with dx (0.064 at 2e-5, 0.073 at 4e-5, 0.107 at 1e-4). One resolved number, not
an exponential. It is not 0.214 = |exp(λ₁h)|: the second and third decaying rates (factors 0.050 and 0.013 per extremum)
have not died in the first steps.

## 6. Controls

Each check must be able to fail; the commands and exit codes are in the run's REPORT and the controls are:
`decay_rates.py check ../../../../choptuik-large-d-raw2/I1331-decay1-dh370/r2/all.csv`
(`--mutate=shift|sign|drop|bar`; from `solver/newmath/decay1`, on the collected table in folder `I1331-decay1-dh370` of
choptuik-large-d-raw2, commit 45307c86, cloned beside the checkout with
`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`),
`decay_rates.py extrap_check` (`--mutate=truth`),
`aim_fit.py check` (`--mutate=floor|ratio`), `collapse_d4.py check` (`--mutate=sign|gauge`), `family_referee.py modes`
(PASS). The first two runs of `collapse_d4.py check` failed on their own. It required five extrema, but the bracket
after 14 rounds is 1e-9 wide and each extremum multiplies an error of A by about 100, so the fifth gap ratio was 0.90.
It then ran Lg 1e-3 at dx 1e-4, too coarse for the gaps, ratio 1.28. It requires four extrema and runs Lg 5e-3 now. Its
`--mutate=gauge` fails because the wrong column has no extrema, which is a coarser failure than a wrong value.

## 7. Not done

- A measured slowest decaying rate at D = 12: it needs grids that resolve 7.5 derivatives at the cone.
- A D = 4 collapse with more than four extrema that follow solution 1 (it needs a bracket beyond what float64 at this
  grid gives).
- The D = 12 flow state of solution 1 by another machine (wip/i1331-aim2p) was not compared.

## 8. Reproduce

```
export FLOW_REPO=$PWD FLOW_STATES=<states folder>
solver/newmath/decay1/walk_s1.sh ...            # solutions of solution 1 over D (SOLVE_ARGS="it=30")
python3 solver/newmath/decay1/decay_rates.py collect ALL.csv <rates CSVs>
python3 solver/newmath/decay1/decay_rates.py settle ALL.csv out.csv --skip=_c,_d
python3 solver/newmath/decay1/decay_rates.py extrap solver/newmath/decay1/data/decay1_settled_bar5e-3.csv
python3 solver/newmath/decay1/aim_fit.py fit solver/matter/data/aim_tune_zeros.csv --rate=-0.976 --runs='^s1_'
```

Raw output: raw-data repository, folder `I1331-decay1-dh370/`.
