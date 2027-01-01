# The echoing solutions at complex dimension: where two of them join (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Solution k is the
k-th discretely self-similar solution, T(D) its echo period. Code
[complex_dimension.py](../solver/newmath/complex_dimension.py), tables `solver/newmath/complex_dimension_*.csv`, picture
[complex_dimension.svg](../solver/newmath/complex_dimension.svg).

**Verdict.** *Numerical evidence*, except where stated.

1. Solution 2 joins another solution at D\* = 3.9963 ± 1.0955i. The point is a square root: there the period is T\* =
   7.4914 ∓ 3.0841i, and dD/dT is zero.
2. The other solution is **none of the real ones**. Followed back to the real dimension 4 it has the complex period
   12.0586 − 1.4724i, and complex fields. Solutions 1, 3 and 4 have the periods 3.4455, 11.3250 and 15.0115 there.
3. So one turn around D\* does not turn solution 2 into solution 1, 3 or 4, on the way back taken here (section 3).
4. Poles of rational fits to the solved periods had put the point at 3.60 ± 1.38i. That is 0.49 away. Such fits do not
   find the place.
5. Solution 1 led around the same point comes back as solution 1. Solution 3's own joining point was not found (section
   4).
6. Whether the known point gives a better formula for the period at low D is open (section 5).

![One turn around a point at complex dimension](../solver/newmath/complex_dimension.svg)

*Drawn by `complex_dimension.py plot` from the tables. Left: the dimension along the walk. Right: the period.*

## 1. Why ask

The series for the period in 1/(D − 2) stops working just above D = 4 for solutions 2 to 4
([DERIVED_PERIOD.md](DERIVED_PERIOD.md)). A singular point of T(D) beside the real axis would explain that. The usual
singular point of a family of solutions with one parameter is a square root, where two solutions become one. The energy
levels of the quartic oscillator are the known example (C. M. Bender, T. T. Wu, Phys. Rev. 184, 1231 (1969)): all levels
of one parity are branches of one function of the coupling (A. Eremenko, A. Gabrielov, Commun. Math. Phys. 287, 431
(2009); both records seen at Crossref, the texts not read). [SOLUTION_SHEETS.md](SOLUTION_SHEETS.md) looked for such a
point in the stored periods at real D and found none for 1 and 2 or 1 and 3; 2 and 3 stayed undecided. Here the field
equations themselves are solved at complex D. Ecker, Ecker, Grumiller and Jechtl (arXiv:2602.10185) solve at every real
D above 3; their abstract does not mention complex D. One search for "critical collapse, complex dimension, branch
point" found nothing closer.

## 2. The method

The equations are those of Reiterer and Trubowitz in the form of Ecker, Ecker and Grumiller
([RT_FORMULATION.md](RT_FORMULATION.md)). They are polynomials in D, in μ and in the fields. No step takes a real part
or a conjugate, so the period that comes out is an analytic function of D. Only the elimination of the linear systems
uses a conjugate transpose. That matters only as far as the equations and the added constraint disagree, and `check`
finds the Cauchy–Riemann equations met to 6×10⁻⁹. Three things were needed beyond the real solver.

- **A path that lets no wave grow** (*derived*). On real ξ, waves of frequency k in t change their size like
  exp(k arg μ · ln(1 ∓ ξ)/|μ|) and swamp the solve at once. Along artanh ξ = e^(i arg μ) w, with the line of times
  shifted by i b(ξ), b = Im ln(1 + ξ)/μ, both kinds of waves, exp ik(t + ln(1 − ξ)/μ) and exp ik(t − ln(1 + ξ)/μ), keep
  their size.
- **The constraint, with a small weight.** Without it the discrete system has singular points of its own, for example at
  D = 4 + 0.146i on 40 times, where fields that break the constraint solve it. With the constraint the walk passes there
  smoothly on 48 and on 64 times.
- **Steps in T instead of D near a joining point.** There D is a smooth function of T, and the joining point is the zero
  of dD/dT.

About 40 directions of the Jacobian are weak, with singular values near 10⁻⁵ at D = 4. These are fields that fall like a
high power of 1 − ξ toward the light cone. They limit the steps, not the period.

The flow of one function H(X) on ingoing light rays was tried first. It gives the real periods to 2×10⁻⁸, but its light
rays change speed and even direction with time, so no fixed path keeps all waves from growing. It was left.

## 3. The walk of solution 2

| Place | D | T | Changes on another grid |
|---|---|---|---|
| start | 4 | 7.6963085 | 7×10⁻¹⁰ from the stored period |
| up | 4 + 1i | 7.4609635 − 2.4771899i | 1×10⁻⁸ (48, 56 and 64 times, two sets of nodes) |
| joining point | 3.9963494 + 1.0954583i | 7.49140 − 3.08412i | D\* below 10⁻⁷, T\* 6×10⁻⁵ (48 and 64 times) |
| down, other solution | 4 + 0.5i | 9.9627328 − 2.9798152i | 3×10⁻⁷ (48 and 64 times, other nodes) |
| end, other solution | 4 | 12.0586224 − 1.4723558i | 1×10⁻⁶ (48 and 64 times, other nodes) |

At the joining point the slope dD/dT left over is 10⁻⁶, and d²D/dT² = 0.46 + 0.57i (`kind`). So near it
T − T\* = ± (2(D − D\*)/(0.46 + 0.57i))^(1/2).

*Derived.* The field equations are real, so the mirror image of every solution is one too. So the solution with period
12.0586 + 1.4724i joins solution 2 at the conjugate point, and at real D the two partners are a conjugate pair.

**The way back matters.** The walk came down at Re D from 3.95 to 4. Another joining point of the partner's sheet lies
close to that way, at 4.035 − 0.053i. This is a fit: a square root with free place through 18 to 48 solved points,
eight fits with misses up to 4×10⁻⁵ and places within 0.005 of each other (`second`). The third solution that joins
there has a complex period at D = 4 too, about 13.1 − 2.7i, which the fits give to 0.5 only. A way back that passes on
the other side of such a point ends on another solution. What is shown is the partner along the way taken.

**Does a moved start come back?** (`moved`)

| D | Start moved in T by | Ends from the solution by |
|---|---|---|
| 4 + 1i, solution 2 | ±0.1 % | 2×10⁻⁸ |
| 4 + 0.5i, the other | ±0.1 % | 3×10⁻⁹ |
| 4, the other | +0.1 % | 2×10⁻⁶ after 9 steps, still falling |
| 4, the other | −0.1 % | 2.5×10⁻⁴ after 9 steps, the last step 8×10⁻³: not settled |
| 4, the other | +0.01 % | 2×10⁻⁹ |

**A walk beside the point keeps solution 2.** From D = 4 over 4 + 0.4i and 3.73125 + 0.4i down to the real D = 3.73125
the period ends at 8.262999133846. The stored one is 8.262999133605. This walk was never given that value, so it also
tests the solver.

**The kind of the point.** 42 solved points lie within 0.35 of T\*, with D up to 0.032 from D\*. A quarter was held
back. D as a polynomial of degree 7 in T meets them to 1.6×10⁻⁵, and its zero of dD/dT is 1.6×10⁻⁶ from D\*. T as a
polynomial in D misses them by 0.06. So D is regular in T there and starts with the square: a square root, which the
second turn around D\* undoes.

**A wide loop in T does not close.** Led from both ends around the far side of T\*, the walk from solution 2 has D =
3.955 + 1.095i at T = 7.696 − 2.854i, and the walk from the partner has D = 4.158 + 1.077i at T = 7.788 − 3.000i. The
slopes there cannot join the two. So D is a single function of T only near T\*, and a place with dT/dD = 0 lies between
the two paths.

**The partner at real D.** Followed along the real axis from D = 4 up it stays complex.

| D | T of the partner | Solution 3 | Solution 4 |
|---|---|---|---|
| 4 | 12.0586 − 1.4724i | 11.3250 | 15.0115 |
| 4.178 | 11.4851 − 0.6844i | | |
| 4.386, between two solved points | 10.650 | 10.1 | 13.3 |
| 4.523 | 10.1515 + 0.3655i | | |

At D = 4.386 its period is real, but μ = 0.1888 − 0.0022i and the fields are not. There the partner and its mirror image
have the same period and are still two solutions.

## 4. Solutions 1 and 3

**Solution 1 has no joining point there.** Led from D = 4 over 4 + 1.2i and 3.5 + 1.2i to D = 3.5, a way around the
joining point of solution 2, it ends as solution 1, 8×10⁻¹³ from its stored period 3.4227909330885. So no square root of
solution 1 lies alone in Re D from 3.5 to 4, Im D from 0 to 1.2. This fits the series from D = ∞, which for solution 1
works down to D near 3.15.

**Solution 3.** Its joining point was **not found**, and solution 4 was not tried. The walk of solution 3 on 64 times
goes from D = 4 to 4.157 + 0.739i, where T = 10.3832 − 2.2174i. Along it the slope dT/dD falls slowly, from 3.46 to 2.81
in size, and shows no joining point near by. So 4.75 ± 1.19i, from the poles of rational fits, is neither confirmed nor
refuted.

What stops it is precision. The weak directions of solution 3 have singular values near 3×10⁻⁸ at D = 4, against 4×10⁻⁶
for solution 2. Double precision then leaves noise near 10⁻³ in them, and the steps shrink to 0.01. The same equations
in double-double arithmetic should go on.

## 5. Does the point give a better formula?

Not decided. Fits T = P(D) + s(D) Q(D) with s² = (D − D\*)(D − D̄\*) and polynomials P, Q were made to the stored
periods of solution 2 from D = 4 to 8, and polynomials with as many numbers beside them (`lowd`). The period at D = 3.53
was held back.

| Numbers in the fit | Miss with the root | Miss without |
|---|---|---|
| 8 | 5×10⁻² | 2×10⁻³ |
| 10 | 1×10⁻² | 2×10⁻² |
| 11 | 3×10⁻² | 7×10⁻³ |

So nothing is gained. But a planted period that does have its root at D\* shows no gain either (2×10⁻³ against 3×10⁻³
with 11 numbers). The point lies too far from the axis for this test. Joining the root to the series from D = ∞ was not
tried.

## 6. Checks that can fail

| Check | Result | Control, exit 1 |
|---|---|---|
| `check`: T of solution 2 at D = 4 on 40 times | 7×10⁻¹⁰ from the stored period | `--mutate=rts` (2.6×10⁻³) |
| `check`: dT/dD along real and imaginary D | their mean meets the tangent to 6×10⁻⁹ | `--mutate=conj` |
| `check`: T(conj D) = conj T(D) | 3.5×10⁻¹³ | |
| `plant`: two planted solutions, once around | the other one, and twice around the first | `--mutate=pole` |
| `plant`: a loop beside the planted point | the same solution | `--mutate=outside` |
| `second`: the next joining point, a fit | eight fits within 0.005 | `--mutate=cut` |
| `kind`: D as a polynomial in T near T\* | 1.6×10⁻⁵ on held-back points | `--mutate=swap` |
| `plot --check`: the picture is what the tables give | the same file | |

Shared with the real program `rtshoot`: the equations, which
[rt_shoot_check.py](../solver/rt/rt_shoot_check.py) types independently from the paper. No code is shared.

## 7. Reproduce

The values of section 3 come from an earlier form of the program. Run again from the start file with the commands below,
it gave 7.46096346 − 2.47718990i at 4 + 1i, the same D\* to seven decimals, and 9.9627327 − 2.9798152i at 4 + 0.5i. The
last leg, from 4 + 0.5i to 4, was not finished in that repetition.

From the repository root, with numpy and scipy:

```
python3 solver/newmath/complex_dimension.py check                     # 40 s
python3 solver/newmath/complex_dimension.py plant                     # 1 s
python3 solver/newmath/complex_dimension.py state S2.npz --Nt=48
python3 solver/newmath/complex_dimension.py walk S2.npz A.npz D 4+1j                            # 6 minutes, CORES=9
python3 solver/newmath/complex_dimension.py walk A.npz B.npz T 7.42-3.2j 7.517-3.523j           # 6 minutes
python3 solver/newmath/complex_dimension.py join B.npz J.npz
python3 solver/newmath/complex_dimension.py walk B.npz C.npz D 3.985+0.7j 4+0.5j 4              # over 15 minutes
python3 solver/newmath/complex_dimension.py moved A.npz --by=1e-3
python3 solver/newmath/complex_dimension.py kind
python3 solver/newmath/complex_dimension.py second
python3 solver/newmath/complex_dimension.py plot --check
```
