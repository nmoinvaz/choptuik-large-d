# Where does each out-of-round shape of solution 1 start to grow? (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Code `solver/newmath/round_edges.py` (its docstring has the commands) on
`cone_match.py` and `cone_match_bg.py`, and `plot_round_edges.py`; tables `round_edges*.csv` beside them; logs and
forecasts in the raw folder `I1335-edges-win2/` of choptuik-large-d-raw2. Not reviewed.

Give solution 1 a small distortion with l lobes. Below a dimension D_l it grows, above it dies. The first program,
`scalar_waves.py` (branch `wip/i1335-scalarw`, its note `notes/SCALAR_WAVES.md`), evolves the distortion in time and
put D_l at 3.973, 3.673, 3.604, 3.555 and 3.535 for l = 2, 3, 4, 6, 8, from straight lines and fits through points
0.05 apart. Only l = 2 had a second program.

**Verdict** (*numerical evidence*).

VERDICT

![D against l for each shape, with the end of the light ray](../solver/newmath/round_edges.svg)

## 1. The second program (*numerical evidence*)

The perturbation is $`e^{\lambda\tau}`$ times a periodic function of τ, held as a Fourier series. Regular solutions
start at the center and on the past light cone and are matched in between; λ is a rate when the two sets are linearly
dependent there ([OUT_OF_ROUND_PUZZLE.md](OUT_OF_ROUND_PUZZLE.md), section 1). Four things had to change below D = 4.

- **The step follows c − x.** `cone_match.py` steps by 4×10⁻³ in x. A harmonic m turns by about mω/(c − x) per unit
  of x (c = α/a), and c − x falls to 0.03 at D = 3.7, so the high harmonics leave the region where RK4 is stable. The
  step is now at most (c − x)/(ω m).
- **The background.** Its series on the light cone has a radius near 0.25 at D = 3.4. It is used only for 1 − x ≤ 0.15,
  with a finer RK4 step between.
- **A second form of the center side.** `cone_match.py` removes K_xx from two equations and divides by what is left of
  the K_x coefficient, which changes sign below D ≈ 3.75. The second form keeps K_x as an unknown and does not divide
  by it. Both forms give the same rates (section 5), so in practice the sign change did no harm. The tables use the
  second form.
- **The root search** is `cone_match.py`'s successive linear problems, with the derivative of the matrix taken from the
  last two points. A secant on one number, 1/(v\* M⁻¹ u), was tried first and went to far roots below D = 3.6.

What the two programs share: the stored states of solution 1 and the perturbation equations of
`solver/inner_pert/scalar_modes_eqs.py`. The second rebuilds the background with its own code. It finds the root near
its starting value and does not search the plane, so that a root is the leading one rests on the first program.

A rate at l = 3, 4, 6, 8 counts when three starts 0.03 away give it. λ is defined up to a multiple of 4πi/Δ and complex
conjugation.

## 2. The D where each shape starts to grow (*numerical evidence*)

Re λ is taken at D 0.01 apart, on states of M = 96 background harmonics (64 for l = 2), and D_l is the zero of the cubic
through the four points around the sign change. The harmonics of the mode are 20 for l = 2, 3, 4, then 24 (l = 5, 6),
28 (l = 8) and 32 (l = 10), each plus 4.

TABLE

The last four columns say what moves D_l; none is a statistical error. "rule": the largest difference of the line
through the two nearest points and of the parabola from the cubic. "M": the line through the same two points on a state
with fewer background harmonics (48 for l = 2, else 80). "harmonics": 4 fewer harmonics of the mode.

## 3. l = 5 and 10, forecast before they were solved

BLIND

## 4. How the list goes on (*numerical evidence*, a reading of seven points)

LIST

## 5. Checks

CHECKS

## 6. l = 3 and 4 from D = 4.25 to 6 (*numerical evidence*)

HOLES

## 7. What this does not say

- No whole D lies between 3 and 4. Growth below D = 4 is growth in the continued equations, not in a spacetime with a
  whole number of dimensions.
- These are rates of small distortions.
- l = 7, 9 and l > 10 were not solved, and l = 1 is a change of coordinates.
