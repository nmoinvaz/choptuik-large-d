# Growing modes of echoing solutions 6 and 7 at D = ∞, counted on a test field (#1330)

**Verdict.** Solution 6 has 11 growing spherical modes and solution 7 has 13 (*numerical evidence*, float64). The
pattern 2n − 1 of solutions 1 to 5 holds for both.

**Gravitational waves grow on both.** The l = 2 tensor wave has the rate L − 4 for a spherical rate L
([A_all_modes_shift.md](../proof/A_all_modes_shift.md), section 3). Solution 6 has one growing pair, 0.3319 ± 5.3225i.
Solution 7 has two, 0.8439 ± 4.7806i and 0.2982 ± 5.3579i (*numerical evidence*). Every wave decays on solutions 1 to 5.
This is what section 3 of that note forecast for solution 6.

## Method

A spherical mode of rate L is a mode of a massless test field on the same solution with rate λ = L − 2, except L = 1, 2
(*proved* in [A_all_modes_shift.md](../proof/A_all_modes_shift.md), not reviewed). So the modes can be counted on a fixed
background, with no perturbed metric.

[mode_field.py](../solver/inner_conv/mode_field.py) writes the test field's equation in v = u/(u + a), straight from a
ladder state:

```
(λ + 2θ + iμω) χ = c Q,    (λ + 2θ + 1 + iμω) Q = 2c dχ/du,    d/du = (1 − v)²/a d/dv,    θ = v(1 − v) d/dv.
```

No change of center is needed, the series in v converge at fewer powers, and float64 is enough. The program for solutions
1 to 5 worked at u = 0 and needed double-double. The pencil has order (J + 1)(M + 1) and is block Hessenberg in the
powers, so det M(z) comes from one Hessenberg elimination.

- **List.** The eigenvalues of the dense matrix with Re λ > −2.1 and |Im λ| ≤ top·ω, each refined by Newton, at two
  radial scalings.
- **Count.** The winding number of det M around that rectangle, closed on the right beyond every eigenvalue, from 48 and
  from 96 pieces a side.
- **Copies.** The test field also has λ = −2, −1, 0 at Im λ = ±ω. These are no spherical modes. The rectangle holds them,
  and it holds twice any eigenvalue whose |Im λ| is within the margin of ω. So the list is longer than the count of
  spherical rates.

The states are `e25/n6.txt` and `e25/n7.txt` of raw folder I1326-law-mm5.

## Controls: solutions 1 to 5

## Solutions 6 and 7

## Second program

## What is not shown

- The counts are float64 results at two sizes of the block. They are not certified.
- The shift theorem is *proved* but not reviewed. The count rests on it.
- Nothing here holds at finite D.
- That 2n − 1 holds for every n is a *conjecture*.

## Reproducing

From `solver/inner_conv`, with the states unpacked into `STATES` and a task folder `RAW` of the raw-data repository:
