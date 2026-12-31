# Almost round collapse below D = 3.8: D = 3.6, 3.5 and 3.4 (#1335)

The program of [AXI_COLLAPSE.md](AXI_COLLAPSE.md), unchanged, on data that start almost round, ε² = 0.01, at
dimensions where the l = 2 distortion of [SCALAR_WAVES.md](SCALAR_WAVES.md) grows faster than at D = 3.8. The idea is
to let the collapse make the distortion large by itself while 16 digits of tuning still hold. All scripted numbers come
from [axi_lowD.py](../solver/matter/axi_lowD.py). τ = −ln(u\* − u), x = r/(u\* − u), and f₂ is the l = 2 part of the
angular metric function f.

- **Round data:** 60 nodes are enough at D = 3.5 and 3.4. The echo period is within 0.001 of the known one (section 1).
- **The 2m/r stop fails at large distortion.** No threshold is claimed at ε² = 0.01, only the largest amplitude seen to
  disperse (section 2).
- **The distortion grows as linear theory says, neither slower nor faster, as far as measured.** f₂ reaches 0.16 at
  D = 3.5 and 0.15 at D = 3.4 within 3.1% of the linear size. That is shown at l ≤ 4, and at D = 3.4 also at l ≤ 16.
  On both l ≤ 16 and l ≤ 24 it is shown only to f₂ = 0.06 (sections 4 and 5).
- **The closest runs that pass f₂ = 0.1 disperse,** with one center and no settling. Only l ≤ 4 and l ≤ 16 show this.
- **The rate itself was not measured to 0.02** (section 4).

## 1. Round data: 60 nodes are enough

Spherical data (ε = 0), bisected to double precision on two radial grids (`--per` nodes per e-folding), and the echo
period from the maxima and minima that the two closest runs share.

| D | nodes | p\* | echo period | solution 1 |
| --- | --- | --- | --- | --- |
| 3.5 | 60 | 0.355811039975476 | 3.4221 | 3.4228 |
| 3.5 | 80 | 0.355737246022727 | 3.4225 | 3.4228 |
| 3.4 | 60 | 0.394610640869632 | 3.3656 | 3.3663 |
| 3.4 | 80 | 0.394530668548739 | 3.3656 | 3.3663 |

The period agrees with solution 1 of [solutions_all_D.csv](../hp/data/solutions_all_D.csv) to 0.001 on both grids.
The threshold itself moves by −2×10⁻⁴ (relative) from 60 to 80 nodes, so each resolution is tuned to its own.

## 2. The stop at 2m/r is not a horizon test

The program calls a run a black hole when 2m/r passes a set value, 0.85 by default. With a large distortion that call
is wrong, at D = 3.4 twice over.

| D = 3.4, l ≤ 4, 60 nodes | what the bisection converged to | the upper run with the next higher stop |
| --- | --- | --- |
| stop 0.85 | 0.394442919744009: both ends reach 0.85 at the same u | disperses, peak 0.850002 |
| stop 0.99 | 0.394442919748699: the dispersing runs peak at 0.95, 0.97, 0.986 | disperses at 0.999, peak 0.9925 |

In both rows the two ends follow one path, and the bisection found the amplitude whose peak touches the stop. The peak
is a transient: at τ = 7.4 in the first row, and at τ = 8.8, r ≈ 1.1 (u\* − u), off the axis and off the equator in the
second. Runs 3×10⁻¹³ and 10⁻¹¹ above the second value cross 0.999. So it is not known where, or whether, these data
form a black hole.

The upper runs at D = 3.6 and 3.5 do cross 0.99 and 0.999 from dispersing runs that stay below 0.8. That is no proof of
a horizon either.

On a cone θ_out = n e^{−γ}/r is positive, so no cone holds an apparent horizon, and the pointwise 2m/r of a distorted
run is not a test for one (it passes 1 in one run here). Only runs that disperse are used below. The thresholds quoted
for ε² = 0.01 are the largest amplitudes seen to disperse. The rule was fixed before the runs: a call of black hole
counts only while |f₂| stays at or below 0.02.

## 3. Amplitudes

ε² = 0.01. `p` is the largest amplitude seen to disperse, f₂ the largest |f₂| anywhere in that run. Angular resolution l
≤ 4, 16 or 24, the last on 80 nodes, so its p\* is its own.

| D | nodes, l | stop | p | f₂ |
| --- | --- | --- | --- | --- |
| 3.6 | 60, 4 | 0.85 | 0.324330874407419 | 0.088 |
| 3.5 | 60, 4 | 0.85 | 0.355698968997275 | 0.28 |
| 3.5 | 60, 16 | 0.85 | 0.355698976914896 | 0.15 |
| 3.5 | 80, 24 | 0.85 | 0.355626470836106 | 0.040 |
| 3.4 | 60, 4 | 0.99 | 0.394442919748699 | 0.41 |
| 3.4 | 60, 16 | 0.99 | 0.394442931232638 | 0.25 |
| 3.4 | 80, 24 | 0.99 | 0.394364601764496 | 0.14 |

The l ≤ 16 and l ≤ 24 rows were aimed from the l ≤ 4 bisections. The l ≤ 24 ones and the l ≤ 16 one at D = 3.4
stopped short of double precision.

## 4. Growth

E is the largest |f₂| over r ≤ u\* − u within half a unit of τ, for the closest dispersing run at l ≤ 4 on 60 nodes.

| τ | D = 3.6 | D = 3.5 | D = 3.4 |
| --- | --- | --- | --- |
| 1 | 0.0018 | 0.0024 | 0.0034 |
| 3 | 0.0030 | 0.0077 | 0.0086 |
| 5 | 0.010 | 0.015 | 0.031 |
| 7 | 0.018 | 0.047 | 0.149 |
| 9 | 0.030 | 0.093 | 0.250 |
| 11 | 0.050 | 0.163 | |
| linear κ | 0.3257 | 0.4427 | 0.5556 |

E e^(−κτ) at D = 3.6, 3.5 and 3.4 stays between 1×10⁻³ and 3.1×10⁻³ up to τ = 7 and swings with the phase of the
echo, so it shows no rate by itself. The D = 3.4 column past τ = 7 belongs to that one run.

**The rate to 0.02 was not tested.** Two modes with any parts of period Δ/2 obey a fourth-order recurrence, and that fit
returns the known rate on the stored D = 3.8 profile (0.1287 and 0.1298 against 0.1289, residual at most 0.02). On every
profile here that is long enough to fit, its residual is 0.05 to 0.46, over the limit of 0.03 set for it. The rates it
gives are 0.299 to 0.307 at D = 3.6, 0.420 to 0.449 at D = 3.5 and 0.345 to 0.508 at D = 3.4. At D = 3.5 and 3.4 runs
with a tenth of the distortion misfit too (0.10 to 0.12), so the misfit is not only a nonlinear effect. The fit was
chosen after a first one, a least-squares fit of two modes, failed on planted data.

**Against a tenth of the distortion.** The test that did work compares the closest run with ten times the closest run
at ε² = 0.001, which stays linear. `ratio` is the size of f₂ over that, `off` the size of the difference over the size
of f₂. The end of the critical solution u\* is read from each run's own echoes, and at D = 3.4 it is moved by 2×10⁻⁵ to
fit τ = 2 to 6.

| τ | D = 3.5: E | ratio | off | D = 3.4: E | ratio | off |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | | | | 0.0086 | 1.005 | 0.015 |
| 5 | 0.015 | 1.005 | 0.015 | 0.031 | 1.015 | 0.019 |
| 6 | | | | 0.061 | 1.003 | 0.022 |
| 7 | 0.047 | 0.996 | 0.029 | 0.149 | 1.026 | 0.079 |
| 9 | 0.093 | 1.019 | 0.062 | | | |
| 10 | 0.104 | 0.969 | 0.046 | | | |
| 11 | 0.163 | 1.009 | 0.039 | | | |

## 5. Past f₂ = 0.05, 0.1 and 0.2

**Neither slower nor faster, as far as it was measured.** At D = 3.5 the size of f₂ stays between 0.969 and 1.025 times
the linear one up to τ = 11, f₂ = 0.16. At D = 3.4 it stays between 1.00 and 1.03 up to τ = 7, f₂ = 0.15. Past τ = 7 at
D = 3.4 the runs leave the critical solution, each at its own time, and no comparison holds.

**On 60 nodes with l ≤ 16 and on 80 nodes with l ≤ 24 together, the growth is linear only to f₂ = 0.06**, at
D = 3.4. The l ≤ 24 runs leave the critical solution sooner. The last column is the largest `off` against the l ≤ 4 run.

| D | nodes, l | agrees with l ≤ 4 up to τ | f₂ there | off |
| --- | --- | --- | --- | --- |
| 3.5 | 60, 16 | 8 | 0.063 | 0.020 |
| 3.5 | 80, 24 | 5 | 0.013 | 0.017 |
| 3.4 | 60, 16 | 7 | 0.14 | 0.015 |
| 3.4 | 80, 24 | 6 | 0.061 | 0.019 |

**The angular parts.** The largest size of each part over x ≤ 1.5, at l ≤ 16 and D = 3.4.

| τ | psi: l = 2 | l = 4 | l = 6 | f: l = 2 | l = 4 | l = 6 |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 0.0062 | 0.00016 | 0.000005 | 0.036 | 0.0058 | 0.0004 |
| 6 | 0.0099 | 0.00020 | 0.000010 | 0.016 | 0.0052 | 0.0002 |
| 7 | 0.025 | 0.0016 | 0.00016 | 0.12 | 0.059 | 0.013 |
| 8 | 0.020 | 0.0027 | 0.00041 | 0.12 | 0.080 | 0.023 |
| 8.8 | 0.031 | 0.0027 | 0.00022 | 0.12 | 0.073 | 0.018 |

In psi l = 2 wins throughout. In the metric function f, l = 4 reaches two thirds of l = 2, so l ≤ 4 is not enough for f
above f₂ ≈ 0.1.

**The closest run past f₂ = 0.1.** At D = 3.4 and l ≤ 4 it follows the echoes to τ = 9.2 with f₂ up to 0.41 and a
pointwise 2m/r of 0.986 off the center, and then disperses. The l ≤ 16 run goes to τ = 9.1 with f₂ up to 0.25, and
disperses too. Neither settles.

![psi in the meridional plane at five times, and its not-round part](../solver/matter/data/axi_lowD_D3.4_picture.svg)

**One center.** The pictures are of the l ≤ 4 run at τ = 6, 7, 8, 8.8 and 10. The upper discs are psi, the lower ones
psi less its round part, at most 0.05 against |psi| = 0.575 at τ = 8.8. The largest |psi| leaves the center at τ = 7, 8
and 8.8, and there it lies on a shell that is round to 10% or better. There are no two centers. The l ≤ 16 run puts the
largest |psi| at the same places at τ = 6, 7, 8 and 8.8.

## 6. What is missing

- **A test for a black hole at large distortion.** Without one there is no threshold at ε² = 0.01, only the largest
  amplitude seen to disperse, and tuning closer to it has no meaning. A slicing that can hold an apparent horizon would
  supply it. At D = 3.4 this is what limits the runs. At D = 3.5 the l ≤ 4 bisection is at double precision, so there
  the 16 digits are the limit.
- D = 3.6 was run at l ≤ 4 on 60 nodes only.
- D = 3.5 at l ≤ 24 on 80 nodes reaches τ = 5 only.
- The growth rate to 0.02.
- ε² = 0.03 and 0.1 were not run, since ε² = 0.01 runs pass f₂ = 0.1.

## Reproduce

Build the program with `cargo build --release` in [axi_collapse](../solver/matter/axi_collapse). The docstring of
[axi_lowD.py](../solver/matter/axi_lowD.py) gives the command for every table in `solver/matter/data`. The checks, run
from `solver/matter`:

```
python3 axi_lowD.py selftest
python3 axi_lowD.py echo data/axi_lowD_echo.csv 3.5=data/axi_round_D3.5_extrema.csv 3.4=data/axi_round_D3.4_extrema.csv --check
python3 axi_lowD.py compare data/axi_lowD_D3.5_nl3_per60_profile.csv data/axi_lowD_D3.5_nl3_per60_eps0.001_profile.csv data/axi_lowD_D3.5_compare.csv --factor 10 --to 10.84 --check
python3 axi_lowD.py compare data/axi_lowD_D3.4_nl9_per60_profile.csv data/axi_lowD_D3.4_nl3_per60_eps0.001_profile.csv data/axi_lowD_D3.4_nl9_compare.csv --factor 10 --to 9.14 --align --check
```

Each has a control that must fail: `selftest --mutate=nan`, `order` or `sign`, `echo --mutate=drop`, `compare
--mutate=factor`. `known` (the rate fit on the D = 3.8 profile, `--mutate=rate`), `shares` (`--mutate=swap`) and
`picture` (`--mutate=degree`) work the same way.
