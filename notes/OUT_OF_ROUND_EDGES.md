# The dimension where each nonspherical perturbation of solution 1 starts to grow (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/round_edges.py` (its docstring has the commands) on
`cone_match.py` and `cone_match_bg.py`, and `plot_round_edges.py`; tables `round_edges*.csv` beside them; logs and
forecasts in the raw folder `I1335-edges-win2/` of choptuik-large-d-raw2. Reviewed: the check and its four mutations,
the table of D_l from the stored rates and the l = 3 rate at D 3.7 were run again on another machine, with the same
results.

Give solution 1 a small distortion with l lobes. Below a dimension D_l it grows, above it dies. The first program,
`scalar_waves.py` ([SCALAR_WAVES.md](SCALAR_WAVES.md)), evolves the distortion in time and
put D_l at 3.973, 3.673, 3.604, 3.555 and 3.535 for l = 2, 3, 4, 6, 8, from straight lines and fits through points
0.05 apart. Only l = 2 had a second program.

**Verdict** (*numerical evidence*).

A second program puts D_l at

| l | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| D_l | 3.9729 | 3.6734 | 3.6037 | 3.5727 | 3.5550 | 3.5352 | 3.5241 |

At l = 2, 3, 4, 6, 8 these round to the first program's values. None moves by 10⁻⁴ under the choices of section 2; the
second center form was not run at l = 10. D_5 and D_10 came out within 0.0004 of values written down before they were
solved.

The list is still falling at l = 10. The points allow the light ray's end, 3.4627, as its limit and do not show it.
No power is claimed.

At D = 6 the slowest decay rates found are −1.359 + 0.724i for l = 3 and −2.196 + 0.587i for l = 4. l = 3 is filled from
D = 4 to 6 by both programs. l = 4 has no value of the first program that meets its bar there, and rests on the second.

![D against l for each shape, with the end of the light ray](../solver/newmath/round_edges.svg)

## 1. The second program (*numerical evidence*)

The perturbation is $`e^{\lambda\tau}`$ times a periodic function of τ, held as a Fourier series. Regular solutions
start at the center and on the past light cone and are matched in between; λ is a rate when the two sets are linearly
dependent there ([OUT_OF_ROUND_PUZZLE.md](OUT_OF_ROUND_PUZZLE.md), section 1). `round_edges.py` is that solve with
these changes for D below 4.

- **The step follows c − x.** `cone_match.py` steps by 4×10⁻³ in x. A harmonic m turns by about mω/(c − x) per unit of
  x (c = α/a), and c − x falls to 0.019 at D = 3.5 (`round_edges_bg.csv`). The step is now at most (c − x)/(ω m).
  With the fixed step the l = 4 rate at D = 3.55 and 20 harmonics is off by 1.7×10⁻⁴ (halving the step twice brings it
  to within 10⁻⁶ of the graded one), and at 24 harmonics the unused equations are violated by 0.15
  (`round_edges_forms.csv`).
- **The background.** Its series on the light cone converges only near x = 1 at these D. It is used for 1 − x ≤ 0.15,
  with a finer RK4 step between.
- **The root search** is `cone_match.py`'s successive linear problems, with the derivative of the matrix taken from the
  last two points. A secant on one number, 1/(v\* M⁻¹ u), was tried first and went to far roots below D = 3.6.

The center side is `cone_match.py`'s own. It removes K_xx from two equations and divides by what is left of the K_x
coefficient, which passes through zero at x = 0.012 to 0.070 on the states up to D = 3.72 and not from D = 3.78
(`round_edges_bg.csv`). A second form keeps K_x as an unknown and does not divide (`--form=k`, tables `_k`). It gives
the same D (section 2), but leaves the three equations the solve does not impose violated by up to 0.49 of the size of
their terms, against 3×10⁻³ for `cone_match.py`'s own. It is only a cross-check.

What the two programs share: the stored states of solution 1 and the perturbation equations of
`solver/inner_pert/scalar_modes_eqs.py`. The second rebuilds the background with its own code. It finds the root near
its starting value and does not search the plane, so that a root is the leading one rests on the first program.

A rate at l = 3, 4, 6, 8 counts when three starts 0.03 away give it. λ is defined up to a multiple of 4πi/Δ and complex
conjugation.

## 2. The D where each shape starts to grow (*numerical evidence*)

Re λ is taken at D 0.01 apart, on states of M = 96 background harmonics (64 for l = 2), and D_l is the zero of the cubic
through the four points around the sign change. The harmonics J of the mode are 24 for l = 2, 3, 4, then 28 (l = 5, 6),
32 (l = 8) and 36 (l = 10), after a solve at J − 4.

| l | D_l, second program | rule | M | harmonics | other form | first program |
|---|---|---|---|---|---|---|
| 2 | 3.97286 | 1.5×10⁻⁵ | 3.4×10⁻⁷ | 2.6×10⁻⁶ | 5.2×10⁻⁸ | 3.973 |
| 3 | 3.67343 | 1.5×10⁻⁵ | 3.6×10⁻⁹ | 1.6×10⁻⁵ | 4.4×10⁻⁷ | 3.673 |
| 4 | 3.60372 | 1.1×10⁻⁵ | 3.6×10⁻⁹ | 3.9×10⁻⁵ | 5.1×10⁻⁶ | 3.604 |
| 5 | 3.57268 | 5.2×10⁻⁶ | 2.7×10⁻⁹ | 1.2×10⁻⁵ | 6.6×10⁻⁷ | not solved |
| 6 | 3.55499 | 1.6×10⁻⁶ | 2.3×10⁻⁹ | 3.1×10⁻⁵ | 1.1×10⁻⁶ | 3.555 |
| 8 | 3.53522 | 7.6×10⁻⁶ | 2.6×10⁻⁹ | 2.7×10⁻⁵ | 8.2×10⁻⁷ | 3.535 |
| 10 | 3.52414 | 1.5×10⁻⁵ | 2.2×10⁻⁹ | 2.5×10⁻⁵ | – | not solved |

The columns "rule" to "other form" say how far D_l moves; none is a statistical error. "rule": the largest difference of
the line through the two nearest points and of the parabola from the cubic. "M": the line through the same two points on
states with fewer background harmonics (48 for l = 2, else 80). "harmonics": the cubic at J − 4. "other form": the
cubic from the second center form. All are below 10⁻⁴.

Where both programs have a rate at the same D up to 4, they differ by at most 6.4×10⁻⁵ in λ
(`round_edges_cross.csv`).

At D = 3.5 the first program keeps a second, slower growing mode at l = 8 and 10. The second program finds it, at
0.113262 + 0.472063i against 0.112986 + 0.471691i and at 0.099950 + 0.857268i against 0.099618 + 0.856893i, and
follows it in D. Its Re λ is 0.053 and 0.028 at D = 3.51 and −0.008 and −0.046 at D = 3.52, so it has stopped growing
below D_8 and D_10 (`round_edges_second.csv`).

## 3. l = 5 and 10, forecast before they were solved

D_5 = 3.573 ± 0.002 and D_10 = 3.524 ± 0.004 were written down before any solve at l = 5 or 10, by continuing the steps
of 1/(D_l − 3.4627) in l by eye. The solves give D_5 = 3.57268 and D_10 = 3.52414.

The first program was then run on these two shapes: 0.083310 + 1.221958i at l = 5, D = 3.55, against 0.083317 +
1.221952i from the second, and 0.167293 + 1.042925i at l = 10, D = 3.5, against 0.167328 + 1.042872i
(`round_edges_cross.csv`). The l = 10 run is on one grid and misses the first program's constraint bar of 10⁻³ by a
little (1.2×10⁻³). No D_l was taken from the first program at these l.

## 4. How the list goes on (*numerical evidence*, a reading of the points)

D_l falls as l grows and stays above 3.4627, where the closed light ray ends ([RING_WAVES.md](RING_WAVES.md)). The power
p with D_l − 3.4627 ∝ l^(−p) between neighbouring l (`round_edges_list.csv`):

| | p between neighbouring l |
|---|---|
| shapes | 2 to 3: 2.180; 3 to 4: 1.396; 4 to 5: 1.114; 5 to 6: 0.961; 6 to 8: 0.838; 8 to 10: 0.743 |
| ends of test-field waves | 8 to 16: 0.488; 16 to 32: 0.534; 32 to 64: 0.559; 64 to 128: 0.579 |

For the shapes p is still falling at l = 10. For the ends of the test-field waves it is rising.

Do the shapes tend to the ray's end? A fit of D = limit + A/l^p through three neighbouring l gives for the waves,
whose limit is known, 3.4485, 3.4588 and 3.4608 from l = (8, 16, 32) to (32, 64, 128): the fit comes to 3.4627 from
below. For the shapes it gives 3.5558, 3.5222, 3.5084, 3.4982 and 3.4901, still falling. The points are consistent with
the ray's end as the limit and do not show it. No power is claimed.

## 5. Checks

`python3 round_edges.py check` runs at D = 3.7, l = 2. It passes when three starts give one root, the root is the
first program's to 5×10⁻⁴, the unused equations hold to `cone_match.py`'s bar of 10⁻², the second center form agrees,
and a start where no rate is known does not count. Each mutation prints a FAIL line and exits 1:

| mutation | what it does | what fails |
|---|---|---|
| `--mutate=coupling` | the scalar field's coupling to χ is dropped | the rate reads −0.929 + 1.636i, not the first program's |
| `--mutate=cone` | the cone solutions are not taken from the series | the three starts give two roots |
| `--mutate=start` | the solve begins where no rate is known | the root found is far from the start and not the first program's |
| `--mutate=form` | the second center form takes the place of `cone_match.py`'s | the unused equations: 0.29 against the bar |

From the start 1.6 + 0.3i all three solves converge to 1.159, where the unused equations are violated by their whole
size. The search can return a root that is no mode, and the residual column shows it. In section 2 the largest
residual is 3×10⁻³. Its l = 10 rows carry none; at D = 3.52 and 32 harmonics it is 1.7×10⁻³
(`round_edges_forms.csv`).

At l = 4, D = 3.6 and 20 harmonics, changing the step, the matching point, the circle, the series, the start at the
center or the background's harmonics (128 for 96) moves λ by at most 5×10⁻⁸ (`round_edges_vary.csv`).

With the second center form at l = 5, D = 3.57 and 24 harmonics, one start of the three went to 0.044 + 0.905i. That
root is gone at 28 harmonics (`round_edges_blind_k.csv`). With `cone_match.py`'s form the three starts agree at every
point of section 2.

l = 1 is a poor case for the graded step. There λ = 1 is exact, since l = 1 is a change of coordinates. At D = 3.7 the
graded step gives 1.00077 + 0.0046i with 20 harmonics, 0.99815 − 0.0040i with 24 and 0.99228 + 0.0007i with a quarter
of the step, while the fixed step gives 1.000002 (`round_edges_forms.csv`). The cause was not found. No such scatter
shows at l ≥ 2.

## 6. l = 3 and 4 from D = 4 to 6 (*numerical evidence*)

Rates on the stored states of M = 96. The first program's l = 3 rows are in `round_edges_cross.csv`; its l = 4 values
are in its logs (`holes1/l4_D*.log` in the raw folder). A star marks a first-program value that misses its constraint
bar of 10⁻³.

| D | l = 3, second | l = 3, first | l = 4, second | l = 4, first |
|---|---|---|---|---|
| 4 | −0.4810 + 0.7023i | −0.4810 + 0.7023i | −0.8754 + 1.6723i | none |
| 4.25 | −0.7248 + 1.5778i | −0.7248 + 1.5778i | −1.2290 + 0.5239i | −1.232 + 0.525i * |
| 4.5 | −0.9014 + 1.4855i | −0.9012 + 1.4856i | −1.4886 + 0.3717i | −1.484 + 0.361i * |
| 4.75 | −1.0331 + 0.9703i | −1.0335 + 0.9701i * | −1.685 + 1.108i | −1.667 + 1.134i * |
| 5 | −1.1336 + 0.5367i | −1.1340 + 0.5364i | −1.837 + 1.733i | −1.837 + 1.640i * |
| 5.25 | −1.2114 + 0.1624i | −1.2125 + 0.1637i * | −1.958 + 1.693i | none |
| 5.5 | −1.2725 + 0.1664i | −1.2739 + 0.1686i * | −2.053 + 1.280i | none |
| 5.75 | −1.3206 + 0.4597i | −1.3179 + 0.4613i * | −2.132 + 0.915i | none |
| 6 | −1.3586 + 0.7237i | −1.3570 + 0.7212i * | −2.196 + 0.587i | none |

**l = 3** is filled. The second program's 16 and 20 harmonics agree to 1.3×10⁻⁵. The two programs differ by 6×10⁻⁵ at D
up to 4.25 and by 3×10⁻³ at D = 5.75 and 6, where the first program's constraints are off by up to 6×10⁻³.

**l = 4** above D = 4 has values that hold only from the second program. The first program's have constraints off by
0.03 to 0.13, and they differ from the second's by up to 0.09 (at D = 5). The second program's 20 and 28 harmonics agree
to 4×10⁻⁵ at D = 4.25 and 4.5, where 16 are too few, and 16 and 20 agree to 1.1×10⁻³ from D = 4.75 up
(`round_edges_holes.csv`, `round_edges_holesj.csv`, `round_edges_other.csv`). From D = 4.25 up, three starts 0.03 away
give one root at every D but 5. There two of the three give −1.840 + 1.751i, which fails the residual bar (1.2×10⁻²).
The value in the table passes it (1×10⁻⁴).

The walk in D from 3.7 left this root at D = 4.75 for one that decays faster, about −1.77 there, which does not settle
with more harmonics (to 28, `round_edges_holesj.csv`). The values from D = 4.75 up are the slowest root found, from
starts along the first program's nearly kept values. No search of the plane was made, so a slower one is not excluded.

## 7. What this does not say

- No whole D lies between 3 and 4. Growth below D = 4 is growth in the continued equations, not in a spacetime with a
  whole number of dimensions.
- These are rates of small distortions.
- No search of the plane was made. That a rate is the slowest to decay rests on the first program up to D = 4, and
  above it is not settled for l = 4.
- l = 7, 9 and l > 10 were not solved, and l = 1 is a change of coordinates.
