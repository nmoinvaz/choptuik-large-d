# Choptuik's solution has one growing spherical mode down to D = 3.05 (#1326)

Written by Claude under Nathan Moinvaziri's direction.

**Verdict.** At every D solved between 4 and 3.05, Choptuik's solution has one growing spherical mode, and 1/λ is the
exponent γ on record within 4×10⁻⁹ (*numerical evidence*: two grids at each D). At D = 3.02 two grids give all ten
listed rates alike within 1×10⁻⁴, with one growing mode, but neither passes the stricter period and cone tests, so it is
not counted in that range. D = 3.01 has one grid and does not settle (section 5). This answers the count, not whether
collapse finds the solution, and it says nothing of nonspherical perturbations.

![The rates of Choptuik's solution against D − 3: one above the cone's rate at every D with two grids](../solver/newmath/low_count.svg)

## 1. What is counted

The solution is a flow of one function $`H = \phi + \frac2n r\phi_r`$, $`n = D - 2`$, on outgoing cones, with
$`X = r/R`$, R the radius of the past light cone and −ln R the time ([FLOW_PERIOD.md](FLOW_PERIOD.md)). It comes back
as −H after half a period h. A perturbation comes back multiplied by μ, and its growth rate is $`\ln|\mu|/h`$ per unit
of −ln T, with the phase arg μ. All spherical perturbations of either symmetry are among them.

Three of the rates are no modes of the solution:

| rate | phase | what it is |
|---|---|---|
| 0 | 0 | the same solution at another scale |
| 0 | π | a constant added to φ |
| κ/h | 0 | the light cone's own rate, the gauge mode that shifts the center's time |

Here $`\kappa = \int (1 - q^2)\,ds`$ over half a period on the cone, computed from each solved state. A mode count is
the number of positive rates left after these.

## 2. Result

λ is the growing rate. The two differences are the larger of the two grids. "Agree" counts the listed rates, from the
largest down, that the two grids give within 1×10⁻⁴, and gives the lowest of them.

| D | period | grids | λ | \|1/λ − γ\| | \|λ − shooting\| | agree (lowest) |
|---|---|---|---|---|---|---|
| 4 | 3.4454524 | G1, G2 | 2.67407767 | 2×10⁻¹¹ | 4×10⁻¹⁰ | 7 (−2.53) |
| 3.5 | 3.4227909 | G1, G2 | 3.10187568 | 7×10⁻¹² | 3×10⁻¹⁰ | 8 (−3.21) |
| 3.4 | 3.3662518 | G1, G2 | 3.28680517 | 4×10⁻¹⁰ | not on file | 8 (−3.19) |
| 3.3 | 3.2672126 | G1, G2 | 3.56236752 | 2×10⁻¹⁰ | not on file | 8 (−3.17) |
| 3.2 | 3.0947374 | G3, G2 | 4.02244987 | 7×10⁻¹⁰ | not on file | 10 (−3.93) |
| 3.1 | 2.7733107 | G3, H2 | 4.98839010 | 9×10⁻¹⁰ | not on file | 10 (−3.97) |
| 3.05 | 2.4849272 | H1, H2 | 6.12517014 | 3×10⁻⁹ | 1×10⁻⁷ | 10 (−3.85) |

γ is from `hp/data/gamma_all.csv` (D ≥ 3.3), `hp/data/gamma_cut_refit.csv` (3.2, 3.1) and `solver/rt/data/rt_modes.csv`
(3.05). All three come from the shooting method, which shares no code with the flow. The differences are between two
computations, not error bounds.

The earlier counts at D = 4, 3.8, 3.5 and 3.003 ([GROWING_MODES_LOW_D.md](GROWING_MODES_LOW_D.md)) are winding counts of
det M in a box. D = 4 and 3.5 give the same rate here.

## 3. How it is computed

- **Solutions.** Newton's method on 20 pieces of half a period in double-double, `solver/newmath/flow_period`. Starts
  are the stored states of the raw-data repositories, converted by `flow_period.py start`. D = 3.2, which has no stored
  state that loads, starts from the polynomial through solved states above it.
- **Rates.** The largest multipliers of the linearized half-period map, from the program of raw folder
  `I1326-growthdd`, unchanged, built with `flow_period`'s sources. The ten largest in modulus are taken, by iteration
  on a block of 30 vectors. The smallest of the ten decays on every grid, so a growing one outside the list would have
  to be one the iteration missed. The same build solves.
- **Grids.** A sharp feature of H moves toward the center as D falls to 3. The default domains (G, 0.4 wide in ln X) do
  for D ≥ 3.1. Below, the domains are half as wide (H).
- **Which grid resolves.** A grid is compared only if its period is the stored one of `hp/data/solutions_all_D.csv`
  within 1×10⁻⁷. The stored periods are another method's (Reiterer–Trubowitz or Choptuik's equations), so this test does
  not use the rates. The bar was set after the D = 3.02 grid H1 failed (section 5).

| grid | narrow domain in ln X | points there | other settings |
|---|---|---|---|
| G1 | 0.4 | default | |
| G2 | 0.4 | 22 | 26 series points, 30 outer points, 60 series terms |
| G3 | 0.4 | 28 | |
| H1, H2, H3 | 0.2 | 20, 24, 28 | |

## 4. Checks

`low_count.py check` asks at each settled D for two grids that reach the stored period, and on each for: one growing
mode; a rate at κ/h within 1×10⁻⁵; two rates 0 within 1×10⁻⁶; a listed rate that decays; |1/λ − γ| below 1×10⁻⁶; and
the shooting method's rate within 1×10⁻⁶ where there is one. The growing rates of the two grids must agree within
1×10⁻⁴. Each `--mutate` breaks one of these in the table and the check exits 1.

D = 4 and 3.5 were the known cases: 2.674077670 and 3.101875684, as the shooting method has them.

## 5. What does not settle, and what is not done

- **Slow rates.** The two grids give 7 of the ten listed rates alike at D = 4, 8 at D = 3.5 to 3.3, and all ten at
  D = 3.2 to 3.05. What is left over at D ≥ 3.3 decays faster than −3.1 and moves with the grid. No count is claimed
  for it.
- **D = 3.02.** H1, H2 and H3 miss the stored period by −1.8×10⁻⁶, +1.5×10⁻⁶ and +1.1×10⁻⁷. Each gives one large rate,
  then one near κ/h, two rates 0 and decaying ones. H2 and H3 give the large rate as 7.735428 and 7.735431, 2.8×10⁻⁶
  apart. All ten listed rates of H2 and H3 agree within 4.5×10⁻⁵. Two grids within 1×10⁻⁴ would call that settled, with
  one growing mode. Two stricter bars are not met. H3's period is 6% over 1×10⁻⁷ against the value of
  `solutions_all_D.csv`, 2.2033044691 (M 96), and the bar was not moved. That value changes by 5×10⁻¹⁹ from M 64 to M 96
  (`solver/rt/data/rt_values.csv`). `delta_tilted_lowD.csv` holds 2.2033045298 (M 320), 6×10⁻⁸ higher and marked there
  as not resolved. Against that one H3 would pass (4.5×10⁻⁸), and the cone test would still fail. The second rate sits
  1.2×10⁻³, 3.2×10⁻⁵ and 1.3×10⁻⁵ from κ/h on H1, H2 and H3, against a bar of 1×10⁻⁵. So `low_count.csv` counts that
  rate as a mode on the D = 3.02 and 3.01 rows and gives `growing` as 2. H3's large rate is the shooting method's,
  7.735431, within 6×10⁻⁷.
- **D = 3.01.** Only H1 was run. It misses the stored period by 2×10⁻⁴, and its second rate, 0.756, is 0.037 from κ/h =
  0.720. Its large rate is 8.915, and 1/λ differs from γ by 3×10⁻⁵. Nothing is concluded.
- **D = 3.003.** One trial on H1 from the converted stored state did not converge: the first step was damped to 0.089,
  and it was stopped there. Nothing is concluded at or below D = 3.003.
- Below D = 3.2 the feature of H near ln X = −3.4 sets the cost. A D below 3.05 needs narrower domains, or a mesh that
  follows the feature, before the count can be repeated there.

## 6. For the paper's open question

Proposed wording for the second half of the item in `paper/lowd` that now lists D = 4, 3.8, 3.5 and 3.003:

> We counted one growing spherical mode at $D=4$, $3.8$, $3.5$, $3.4$, $3.3$, $3.2$, $3.1$, $3.05$ and $3.003$. From
> $D=3.4$ to $3.05$ the count is over the ten largest multipliers of the linearized map over half a period, on two
> grids, and $1/\lambda$ is $\gamma$ within $4\times10^{-9}$.

## 7. Running it

From the repository's root, with the two raw-data repositories beside it and `$P` the program of raw folder
`I1326-lowcount-m3` (its README says how to build it):

```
python3 solver/newmath/low_count.py starts DIR --bin=$P --raw=../choptuik-large-d-raw --raw2=../choptuik-large-d-raw2
python3 solver/newmath/low_count.py walk DIR --bin=$P
python3 solver/newmath/low_count.py run DIR --bin=$P --jobs=5
python3 solver/newmath/low_count.py table DIR --write
python3 solver/newmath/low_count.py check
python3 solver/newmath/low_count.py plot --check
```

At D = 3.02 a grid's solve took 1.4 h on H2 and 2.0 h on H3, and its rates 30 to 45 min, on one thread of an M3. The
states, logs and rate files are in raw folder `I1326-lowcount-m3`.
