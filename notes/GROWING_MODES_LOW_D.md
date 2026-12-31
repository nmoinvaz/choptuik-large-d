# GROWING_MODES_LOW_D: the growing modes of solutions 1, 2 and 3 between D 4 and D 3

**Verdict.** Not settled over the whole range. Solution 1 has one growing mode at D 4, 3.5 and 3.003, counted by winding
number of det M. At D 3.8 one was found, but an ellipse about the real axis and a box at Im 0.3 to 0.7 leave a part of
the strip between them uncovered, so it is not a count there. Below that the stored rows give one growing zero at each
of 29 D from 3.05 down to 3.0000097 (two more D in that range have no physical row). Solution 2 has three growing modes
at D 3.73125: a Beyn ellipse about 1.1 holds three real growing zeros and the gauge zero, at M 32 only. Solution 3 has
five at D 4 from stored rows (M 64). Every count below D 4.13125 for solution 2 and below D 4 for solution 3 is a search
for zeros, not a count. The forecast of one growing mode for solution 1 held where it was counted. The extra zeros at Im
σ near 1/2 (D 3.8 and D 3.5) break the constraint and are not growing modes.

The full program (ten D, two numbers of harmonics at each, both parities, the strip below σ 0.05) was not done. A value
of det M costs 56 s at M 16, 200 to 270 s at M 24 and 400 to 650 s at M 32 on one thread, and a box of 100 values at M
24 is 6 h. What was run is in the table; what was not is in the last section.

## What each row is

σ is the rate of the perturbation per unit of RT's t, and λ = 4πσ/Δ the rate per our τ, as in
[RT_FORMULATION.md](RT_FORMULATION.md). A zero of det M is *growing* when Re σ > 0, it is not a gauge vector (σ = μ, 0,
−μ, and f = s²), and its constraint falls as M grows (`kinds` in `solver/rt/rt_shoot_modes.py`). A zero that keeps its
constraint is *violating*: it solves the shooting problem but not the field equations.

| Count kind | What it is |
|---|---|
| winding | A box or ring of `rtshoot modes --box` or `--ring`: zeros less poles from the change of arg det M round the edge, accepted when a plan twice as fine gives the same turns (`ratio` in `rt_boxes.csv`). Its zeros are then found, and `rt_shoot_modes.py check` fails if the zeros listed inside do not add up to its winding and sum. |
| Beyn | The contour integral of M⁻¹ over an ellipse with 12 or fewer columns finds the zeros inside, which are refined with `--vectors --refine`. It is a search: the singular values must fall to the noise after the zeros, and a count that has not been shown is marked found. |
| found | A zero followed along the family, from a state at the same D, with no box. |

## Counts

σ at the largest M of the row. The box, the ring and the Beyn ellipse of a row are in `rt_boxes.csv`, `rt_rings.csv` and
the logs of the raw folder I1274-countlow-dh610.

| D | Solution | M | Growing | σ of the growing modes | How |
|---|---|---|---|---|---|
| 4 | 1 | 16, 24, 48 | 1 | 0.733180 | winding, boxes 0.05..1.1 and 1.1..2.5 at Im −0.05..0.55 (counts 2 with the gauge zero, and 0) |
| 3.8 | 1 | 24 | 1 found | 0.769363 | not the whole strip: ring about 1.275 (2 with the gauge zero); box 0.05..2.5 at Im 0.3..0.7 counts 0 less 1 pole: one violating zero 0.127023 + 0.489141i |
| 3.5 | 1 | 24 | 1 | 0.844880 (λ 3.101876) | winding, boxes 0.05..1.1 (3: gauge, growing, one violating at 0.250452 + 0.514883i) and 1.1..2.5 (0) |
| 3.003 | 1 | 32, 48 | 1 | 1.652920 | winding, box 0.05..2.5 (5 zeros: gauge, growing and three violating) |
| 3.05 .. 3.0000097 | 1 | 64, 96 | 1 at each of 29 D | 1.211217 .. 2.551430 | found |
| 4.13125 | 2 | 48 | 3 | 0.655283, 1.035854, 1.684535 (λ 1.109, 1.753, 2.851) | stored rows |
| 3.73125 | 2 | 32 | 3 | 0.740360, 1.175180, 1.952402 | Beyn ellipse about 1.1 (a 1.0, b 0.12, 32 points, 12 columns) |
| 8 | 2 | 32 | 3 | 0.363411, 0.575105, 0.863708 | stored rows |
| 4 | 3 | 64 | 5 | 0.642223, 1.016144, 1.513442, 1.974225, 2.787024 | stored rows (two of them at M 96) |

The states of D 3.8 and D 3.5 of solution 1, D 3.73125 of solution 2 and D 6 and 5 of solution 3 have the period Δ of
`hp/data/solutions_all_D.csv` to the bar of `rt_count_low.py echo`.

## Findings

* Between D 4 and D 3.5 the growing rate of solution 1 rises from 0.733 to 0.845. No other growing zero lies in the box
  0.05..2.5 at Im −0.05..0.55 (same parity) or at Im 0.3..0.7 (the other parity, oscillating at half the echo's
  frequency), at D 3.8 and D 3.5. The extra zeros that appear as D falls sit at Im σ near 1/2 or off the real axis, and
  they violate the constraint (constraint 1.1 at both).
* The D 3.8 and D 3.5 states are at M 24 only, so their "physical" label rests on a constraint of 10⁻⁴ to 10⁻³ and a
  gauge zero within 10⁻¹⁰ of μ, not on a fall of the constraint between two M. The Beyn ellipse about 0.5 at D 3.5 also
  returned a spurious zero at 0.064 (its shift to the sample was 6×10⁻², the singular values fell by only 4×), which was
  left out of the refined vectors.
* Solution 2 keeps its three growing real rates from D 4.13125 to D 3.73125, and each moves by 13% to 16%
  (0.655 to 0.740, 1.036 to 1.175, 1.685 to 1.952). No pair has met yet.
* The gauge zero of the D 3.73125 state of solution 2 sits 3.5×10⁻⁸ from μ, over the bar of 10⁻⁹ that
  `rt_shoot_modes.py check` holds a top-M row to, so the four rows of that D are not in `rt_modes.csv` and are quoted
  here only. The state has constraint 6.6×10⁻⁴ at M 32, and M 24 does not solve at that D. A state at M 48 would settle
  whether its rates move by more than that.

## Not done

* Solution 1 by winding at D 3.2, 3.1, 3.05, 3.02, 3.01, 3.001 and 3.0003, and a second M at each of 3.8 and 3.5. Their
  rows are found rates only.
* The strip below σ 0.05 on an ellipse around 0 at every D.
* Solution 2 at D 4, 3.5, 3.33 and two lower D, with the real or complex character of each mode; solution 3 at D 6, 5,
  3.5 and one lower. The states of D 6 and D 5 (M 32) are solved and match Δ, but their Beyn ellipses did not finish.
* The control that a plan too coarse says NOT SETTLED, and the repeat of D 8 of solution 2 (its box was stopped after
  more than 18 h of forecast).
