# A second choice of the higher harmonics behind the map of the misfit (#1326)

`miss_map.py` holds the frequency ω and the amplitude A of the field's first harmonic at the center, solves for the
higher harmonics there, and leaves one complex number, the misfit g. Its zeros are the DSS solutions at D = ∞. Each
numerical solution started from its neighbor, so the map follows one branch of a nonlinear system. This note asks
whether the same ω and A allow another choice of the higher harmonics, and whether that choice could hide further
solutions.

**A second choice exists.** Read solution k over three of its periods: its frequency is then ω_k/3, its first harmonic
is 0, and its third harmonic is large. So at A = 0 and ω = ω_k/3 the higher harmonics can be 0, or those of solution k.
For A > 0 this second choice continues as a branch of its own, which fills a strip in the plane of ω and A. It was
computed for solutions 1 to 3, at frequencies below those of the map.

**The map's own branch has no fold.** From A = 0 over the whole region of the map to well beyond its edge the equations
for the higher harmonics stay regular. So no second choice branches off from ours there. A second one must lie on a
branch that meets ours far outside the map, if at all.

**Whether other branches hold solutions is open.** On the strip of solution 1 the misfit has no zero up to A = 1.4,
which is half the solution's own amplitude. The map's region needs the strips of solutions 23 and up, which were not
computed.

![The branch of the map and the second choices](../solver/inner_conv/data/miss_fold.svg)

Results here are computed, in the equations cut at a number of harmonics and powers, unless a line says *proved* or
*derived*.

## 1. The system at fixed ω and A

At D = ∞ the equations of Appendix A of the family paper are a recursion in the powers of u. With Y = ΣY_j u^j and so
on, E = P(Y²)/2 and B = 2∂_uY + P(EY),

```math
(2j+1+i\nu\omega)\,Y_{j\nu}=(cZ)_{j\nu},\qquad (2j+2+i\nu\omega)\,Z_{j\nu}=(cB)_{j\nu},\qquad 2(j+1)\,c_{j+1}=(Ec)_j .
```

P keeps the odd harmonics up to M, or the even ones up to M + 1.

- **Unknowns.** The first equation gives Z_j, the second Y_(j+1), the third c_(j+1), each from lower powers. So ω and
  the center's harmonics a_1, a_3, …, a_M of Y fix the whole series (*proved*, by the recursion).
- **Conditions.** F_ν is harmonic ν of the coefficient of v^(J+1), with v = u/(u + a). It is a polynomial in the real
  and imaginary parts of the a_ν. The program solves F_3 = … = F_M = 0 for a_3, …, a_M at given ω and a_1 = A. That is
  (M − 1)/2 complex equations for as many complex unknowns. What is left is g = F_1.
- **The program's larger system** has all Y_jν and Z_jν as unknowns. It has the same solutions, and its determinant is
  that of the small system times a nonzero constant (*proved*, by eliminating the recursion).
- **What is cut:** the harmonics at M = 13 and the powers at J = 44. At three points of the map, M = 17 and 21 and
  J = 60, 80 and 120 change a_3, a_5 and a_7 by at most 3×10⁻⁶ (`data/miss_fold_orders.csv`). The size of g is not
  independent of J: it grows like a factorial, and only its zeros have a meaning.

**Symmetries** (*proved*, exact also after the cut).

- A shift of time by α turns a_ν by να and F_ν by να. With a_1 = A > 0 only α = 0 is left. So two different choices at
  the same ω and A > 0 are two different fields, never copies.
- The shift by half a period is the change of sign of the field, since all harmonics are odd. It adds no copy either.
- At A = 0 the phase is free, and every choice other than 0 comes as a circle.
- If only the harmonics m, 3m, 5m, … are present (m odd), the system at ω is the system at mω.

**A is a true coordinate.** A is an unknown's value, not a measured slope, and F contains it from the first power on. At
three frequencies a_ν grows like A^ν: the exponents for a_3 to a_13 are 3, 5, …, 13 within 0.002
(`miss_fold.py powers`). The harmonics change smoothly with A over the whole branch.

**The light cone.** At D = ∞ it lies at the center, u = 0. There is no singular part to keep out at a finite u.
Convergence of the series is the only condition, and F_ν = 0 is its form after the cut.

## 2. Small A

For small center harmonics F_ν = L_ν a_ν + cubic terms. In powers of u the factor is

```math
L_\nu=\prod_{j=0}^{J}\frac{(2j+1+i\nu\omega)(2j+2+i\nu\omega)}{2(j+1)}\neq0 .
```

In powers of v it is a sum of such terms with positive weights. Computed for 1 ≤ ω ≤ 7 and ν ≤ 13 its size stays above
10¹⁰.

- **Proved:** at each ω with L_3 … L_M ≠ 0 the implicit function theorem gives an A_0 and a radius r such that for
  |A| < A_0 there is exactly one choice with |a_3|, …, |a_M| < r. It depends analytically on ω and A. By the shift of
  time a_ν starts with the power A^ν.
- **Proved:** a point of the plane that is joined to small A by a path along which the determinant of the system does
  not vanish lies on that branch.
- **Not proved by this:** that there is no other branch. Uniqueness holds only inside the radius r. Section 4 gives
  choices outside it, at the same ω and at A as small as one likes.

## 3. The map's branch, and where it folds

`miss_fold.py` solves the small system with 192 to 320 bits and exact derivatives. It shares the equations and the cut
with `ladder/`, which made the map, and the library for long numbers, but no other code.

**On the map** (`data/miss_fold_map.csv`). Every 25th point of the 4,949, 198 in all from every column, was reached
again from A = 0 at its own ω. g agrees with the stored value to 3.5×10⁻⁷ of itself, which is the stored rounding. So
the map lies on the branch that starts at zero, although each of its solutions had started from a solution k.

Two numbers say how near a fold is. Neither depends on the units of the unknowns or the equations.

1. *The smallest singular value under the best scaling* (Bauer's number 1/ρ(|S||S⁻¹|) of the large system's Jacobian S).
   No relative change of the entries of S smaller than this can make S singular. At a fold it is 0.
2. *The speed of the center* |d(a_3, …, a_M)/dA|. At a fold it is infinite.

| region | points | sign of the determinant | smallest singular value | speed of the center |
|---|---|---|---|---|
| the map | 198 | + at all | 0.0029 to 0.011 | 0.09 to 0.28 |
| 2.5 ≤ ω ≤ 6.0, 0.1 ≤ A ≤ 6.5 (`data/miss_fold_grid.csv`) | 2,340 | + at all | 0.0004 to 0.026 | at most 0.66 |

The determinant is positive at A = 0, where the system is diagonal. A single fold between two points would change its
sign. Two folds between neighbors 0.1 apart in A are excluded only by the smooth course of the two numbers. The speed
|d(a_3, …, a_M)/dω| is at most 0.19 on the map.

**Folds far from the map.** Below ω = 2.6 the speed passes 1, and the branch folds or is lost, at A = 5 for ω = 1 up to
A = 6.8 for ω = 2.6. Followed in arc length at ω = 2.2 (`miss_fold.py arc`), it turns back at A = 6.302 with 13
harmonics and at 8.05 with 21. So the place depends on the cut, and nothing is claimed for the full equations. Past the
fold the branch turns once more, at A = 6.278 for 13 harmonics, and goes on to larger A. In the 45 steps followed it did
not come back toward the map.

**Control with a known answer** (`miss_fold.py synthetic`). The condition for the third harmonic was replaced by one
with a second root.

| built in | what the method finds |
|---|---|
| a second branch that meets the first in a fold at A = 2.5 | the fold at A = 2.50000, and the second choice at A = 2 after going round it |
| a second branch that is closed, inside a disc around A = 1 | nothing, although the second solution is there when started on it |

**So this section cannot see a branch that never meets the first one.** Section 4 finds such branches from the structure
of the equations instead.

## 4. Second branches: solution k over m periods

**At A = 0** (*proved*, given solution k). Put the harmonics of solution k at the places m, 3m, 5m, … with m odd, and
ω = ω_k/m. All conditions hold, and a_1 = 0. So at these points there is a second choice beside a_ν = 0. Solution 1 at
D = ∞ is certified ([proof/A_all.md](../proof/A_all.md)), the others are computed.

**For A > 0** (*derived*). Two things are needed, and both hold for solution 1 by computation: solution k is a simple
zero of its own conditions, and the equations for the harmonics that are no multiples of m are regular there. Then the
second choice continues to a two-parameter branch. Its parameters are A and the phase φ of a_m, and the shift of time
allows only

```math
\omega=\frac{\omega_k}m\bigl[1-c\,A^2+\dots+d\,A^m\cos(\varphi-\varphi_0)+\dots\bigr].
```

So the branch fills a strip of the relative width 2dA^m. Inside it every point (ω, A) has two further choices. They meet
in folds at the two edges, and the edges meet in a cusp at A = 0. This is the usual picture of a resonance (Arnold
tongue).

**Computed** (`miss_fold.py tongue`, `data/miss_fold_tongues.csv`; c and d by `miss_fold.py fit` to A ≤ 0.16 A_k). The
form fits each set, with a rest of at most 1.4×10⁻³ A².

| solution k | m | M | J | c A_k² | d A_k^m | φ_0 |
|---|---|---|---|---|---|---|
| 1 | 3 | 17 | 44 | 0.239 | 0.16 | 42° |
| 1 | 3 | 17 | 60 | 0.261 | 0.17 | 39° |
| 1 | 3 | 17 | 80 | 0.244 | 0.19 | 43° |
| 1 | 3 | 29 | 44 | 0.244 | 0.21 | 139° |
| 2 | 3 | 17 | 44 | 0.170 | 2.5 | 173° |
| 3 | 3 | 17 | 44 | −0.058 | 3.2 | 177° |
| 1 | 5 | 19 | 44 | 0.062 | 2.5 | 86° |

- **What is converged.** With M = 29 and more the harmonics stand still (next table). M = 17 holds only 5 harmonics of
  solution k. That is too few for d and φ_0 of solution 1 to better than a quarter, and the rows of solutions 2 and 3
  have no second M. With J the strip of solution 1 moves by up to 9 %. Its width is above 0 in every row.
- **The strips get wider with k.** At A = 0.17 A_k the strip of solution 1 reaches from −0.8 % to −0.6 % of ω, that
  of solution 2 from −1.2 % to +0.3 %, and that of solution 3 from −1.1 % to +1.3 %.
- **Two programs, one point.** At ω = 1.2631289 and A = 0.4816 both find the second choice
  (`miss_fold.py second`, `data/miss_fold_second.csv`):

| choice | program | M | J | a_3 | size of a_3 |
|---|---|---|---|---|---|
| the map's branch | `miss_fold.py` | 17 | 44 | −0.007148 − 0.003502i | 0.008 |
| second | `miss_fold.py` | 17 | 44 | 2.680391 | 2.680 |
| second | `ladder/` | 17 | 44 | 2.680391 | 2.680 |
| second | `ladder/` | 29 | 60 | −1.228948 − 2.389505i | 2.687 |
| second | `ladder/` | 35 | 60 | −1.228832 − 2.389568i | 2.687 |
| second | `ladder/` | 41 | 60 | −1.228778 − 2.389596i | 2.687 |

**Where they lie.** One strip starts at every ω_k/m. The map covers 2.77 < ω < 5.54, where k is 23 and up for m = 3. Its
amplitudes are 0.13 to 0.28 of those A_k (k up to 100). Solutions 1 and 2 were followed to 0.28 A_k and beyond at all
phases, solution 3 to 0.17 A_k at all and to 0.28 A_k at one. So strips of higher solutions are to be expected in the
map, perhaps wide enough to overlap. None was computed there: that needs more than 120 harmonics and 200 powers, and the
map's own M = 13 does not hold them.

## 5. The misfit on the second branches

- **Near A = 0 there is no zero** (*derived from computed modes*). There g = A L_1 (α + …). α = 0 would mean a
  perturbation of solution k that neither grows nor decays and has the frequency ω_k/m. The mode counts for solutions 1
  to 10 show none ([WINDING_MODES.md](WINDING_MODES.md), 3.2).
- **On the strip of solution 1** |g|/(A|L_1|) falls from 5.9×10⁻⁴ at small A to between 3×10⁻⁵ and 9×10⁻⁵ at A = 1.4.
  Along closed curves of constant A its phase makes 0 turns up to there (`miss_fold.py turns`, 8 phases, M = 17, J = 44,
  largest step 0.55). So there is no zero up to 0.5 A_1, unless two of opposite sense cancel. With J = 60 it is the same
  (largest step 0.36). A zero that is built in at A = 1 shows as one turn from A = 1.1 on (`--plant=1.0`).
- **On the strips of solutions 2 and 3** the phase of g makes 0 turns up to A = 1.0 (0.27 A_2) and 0.7 (0.16 A_3), with
  4 phases and steps of at most 0.49.
- **Above A = 1.4 it is open.** At a phase of 100° the walk stops at A = 1.42, so the phase is no good coordinate there.
  The other phases go on to A = 2.0. |g|/(A|L_1|) falls to 4×10⁻⁶ on one of them, and a zero may be near.
- **A prediction failed.** From the first two terms of g in A a zero was expected between A = 1.2 and 1.8. Up to 1.4
  there is none.

## 6. What this means for the count

- **Inside the map.** Five turns of g along the edge count five zeros *on the map's branch*. This is now firm in one
  respect: the branch is single valued there. A solution on another branch would not show in this count.
- **Large k.** The two-term form of g in [LADDER_LAW.md](LADDER_LAW.md) assumes that the center tends to Halldorsson's
  curve and that the conditions for ν ≥ 3 "are met by small changes of the center's higher harmonics". It is a statement
  on one branch. "One solution per turn" is therefore the count on that branch. The strips of section 4 do not change
  it: their center is the curve of a solution with m times the frequency. Zeros there would be additional solutions, not
  members of the same row.
- **Solutions 1 to 50.** They were found in a row with one turn of the phase from each to the next. That phase is read
  from solutions of the first kind, so a solution on another branch could stay hidden from it.
- **A reason to expect none nearby** (*argument*). New solutions can leave solution k only where a pair of its modes
  has real part 0. At D = ∞ no pair does for k ≤ 10.

## 7. What would settle the rest

1. The strip of solution 23 or 24 up to A = 2.3 with M ≥ 123 and J ≥ 210, for g inside the map's region. One point
   takes minutes to an hour on a large machine.
2. The strips of solutions 1 to 3 beyond 0.6 A_k at M ≥ 29, to decide whether g has a zero there.
3. A search from random initial guesses, which also reaches branches that no structure predicts (another agent's task).

## 8. Predictions written before the runs, and checks

| time (UTC, 2027-01-01) | prediction | outcome |
|---|---|---|
| 20:58 | determinant positive over the map and beyond, smallest singular value 0.001 to 0.03 | held on the map; 0.0004 at A = 6.5, and folds at ω < 2.6 from A = 5 on |
| 20:58 | ω falls like 0.032 A² on the strip, its width grows like A³ | held |
| 21:15 | the fold at ω = 2.2, A = 6.30 moves beyond A = 9 with 29 harmonics | not tested; it moved to 8.05 with 21 |
| 21:30 | c and d change by less than 30 % with J | held for M = 17: 9 % and 14 % |
| 21:30 | solutions 2 and 3 have the same strip, g not 0 up to 0.3 A_k | held for 2; solution 3 was followed to 0.17 A_3 at all phases |
| 22:21 | no turn of g up to A = 1.7 with J = 60 as well | held up to 1.6 (largest step 0.88), 1.28 at 1.7 |
| 21:57 | a zero of g between A = 1.2 and 1.8 on the strip of solution 1 | none up to 1.4, above that not decided |

Every check can fail: `miss_fold.py check --mutate=sign` (a wrong derivative), `--mutate=conj` (g conjugated) and
`--mutate=rows` (one harmonic off by 10⁻⁶) each exit 1. The run without them exits 0: derivatives against differences
below 10⁻⁴, g against `ladder/` below 10⁻⁹, and the state in the equations of `conv_v.py` below 10⁻¹⁰.

**The case at D = 4** that raised the question was withdrawn by its author: the second coordinate there did not move the
field. So section 4 rests on no case known before.

## 9. Ties for relations.csv

| quantity A | quantity B | relation | kind | state | where it holds | how close |
|---|---|---|---|---|---|---|
| higher harmonics at the center at given period and amplitude | solution k read over m of its periods, m odd | At ω_k/m and amplitude 0 the harmonics of solution k are a second choice; for A > 0 they fill a strip of width ∝ A^m | law | numerical evidence; at A = 0 proved given solution k | D = ∞, k = 1 to 3, m = 3 | rest of the fit at most 1.4×10⁻³ A² |
| count of zeros of the misfit | branch of the higher harmonics that starts at amplitude 0 | The map follows this one branch, which has no fold over the map | equality | numerical evidence | D = ∞, solutions 1 to 5 | g agrees to 3.5×10⁻⁷ |
