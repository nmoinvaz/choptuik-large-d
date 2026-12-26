# Review: Theorem B has no exceptional dimension

Of [NO_ECHO_EVERY_REAL_D.md](NO_ECHO_EVERY_REAL_D.md) and `solver/newmath/no_echo_every_real_D.py` at commit
408114e7b (#1326), 2026-12-25, by a reader who wrote neither. Status words as in [AGENTS.md](../AGENTS.md). Scripts and
CSVs below are in `solver/newmath/`.

## Verdict

**The claim holds**: f_c ≠ f_1 at κ = ∞ for every real n ≥ 4, so Theorem B holds at every real D > 3. A certificate of
my own, by another method, encloses both values of e(−1) for every m in [0, ½]. They are at least 0.513 apart, and all
128 balls of the note's CSV meet mine. The barrier joins the start line Re ω = 22 without a gap. The program as reviewed
did not prove two things it relied on (findings 1 and 3). Both are repaired on this branch, and every ball of its CSV
holds the repaired program's, so its 64 pieces stand.

| step | verdict |
|---|---|
| variables and the equation for e | holds as written |
| lemma step 1, \|a\| ≤ 0.9/\|ω\| | holds with a repair (finding 2) |
| lemma steps 2 and 3, the two bounds on c | holds as written |
| barrier; one solution; past the bottom line | holds as written |
| program: which root a start at Re ω = 22 takes | **gap**, repaired (finding 1) |
| program: Krawczyk's test | **gap** in the test, harmless in this run, repaired (finding 3) |
| program: Picard box, remainder, mean value in m, one-to-one test, strips, left ends | holds as written |
| the proof | holds as written |
| Theorem B steps 1 to 3 at every real n ≥ 4 | holds; step 2 needs "for small w" (finding 4) |
| the rest of Theorem B | uses neither the finite set nor a lower bound on D, once step 5 is replaced |

## The barrier and the start line

Every row starts at Re ω = 22 from the disc |e| ≤ 0.12, the lemma's barrier. Each point of that line has |ω| ≥ 22 > 20,
and so does the half line to its right, so the solution with |e| ≤ 0.12 there is in the start disc: above and below the
slit, and past the bottom line when n < 42/π. Heights above 21 need no row, since |ω| ≥ 21 on the whole line there and
the barrier carries the bound leftwards. So does it left of Re ω = −21.

## Findings

**1. The sheet of a start root was not proved.** The sentence that fails is "Which root is meant is proved, not
guessed", in its second case: "At x = 22 elsewhere, the root with Im z > 0, since ω maps the upper half plane one to
one." That is true of z − ln(1 + z) = 2m²ω with the principal logarithm. But `log_root` certifies a root of exp L − 1 −
L = 2m²ω with L free, and `Walk.__init__` asked only Im q > 0. The root on the next branch has Im z > 0 too: it is the
preimage of ω + iπn. `no_echo_every_real_D_review_sheet.py` certifies such roots with the program's own `krawczyk()` at
m = 0.5, 0.2 and 0.05 (Im L = 6.74, 7.26, 7.45), and the reviewed `Walk()` accepts all three. Each is refused one step
later, because `q_at` begins its next search from a principal logarithm. That is the float solver's habit, not a test.

*Repair* (84dbb4938): away from the center the certified L = u − 1 − 2m²ω must have 0 < Im L < π, for the piece of m and
its mid value. The piece that reaches m = 0 has L = 0 there, so it takes |u − 1| < ½ with |2m²ω| < 1, which only the
principal sheet meets. By the center the test |u| < ½ is unchanged. `--mutate=sheet` offers the next sheet's root and
exits 1 at the new test. All 64 pieces pass with it, and nothing in the CSV changes but the run times.

**2. 0.866.** In lemma step 1, (1 − v + 1/e + πv(1 − v))/2 reaches 0.866428 at v = (π − 1)/(2π), so "≤ 0.866" is false.
Write 0.867. The conclusion needs only 0.9, which is what the program's `lemma()` checks. |F| itself stays near 0.572
(a sample, not a bound).

**3. Krawczyk's point was not held in its box.** K(X) = x − Y f(x) + (1 − Y f′(X))(X − x) needs x ∈ X, or f′ over the
hull of X and x. In `krawczyk()` x is the float Newton point, and it lies outside its box in 6251496 of the 10082596
evaluations over the 64 pieces, by up to 3.2e-14 (the probe). The test as written is not a proof: for y² = ¾ from x = 1,
with the residual a ball of radius 0.001 as in `root()`, it returns a box near 0.854, which holds no root.

*Repair* (ca4672a3f): `derivative(box.union(x))` in both places, with that planted case as a check (`--mutate=hull`
exits 1). All 64 pieces pass. Midpoints and gaps in the CSV are unchanged, three radii shrink by up to 7.3e-12, and the
two diagnostic columns move by under 1e-10. No radius grows, so the reviewed pieces were valid without the repair.

**4. Step 2 of Theorem B** says "The line ψ = (1 + ε)w is crossed only downward on the way in." That is so for small w,
not for all w: at n = 4, ε = 0.1, w = 2 one has ψ′ = 1.043 < 1.1, so it is crossed upward. Add "for small w". The
argument uses only w → 0.

**Smaller, no repair needed for the claim.** The CSV's midpoints and radii are rounded to nearest, not outward, so a
stored ball can be short by a unit in the last place (about 1e-17 against radii of 0.0026). No mutation of the program
tests coverage in x: `drop` removes a strip from the list of strips done, nothing else. The bounds on g′ and g″ in
`gfun` and `gprime` are the principal branch's, and nothing in the code keeps the continued branch (past the bottom
line) from them. None of the 6386 calls on that branch uses them (the probe, all 64 pieces). That is a fault waiting for
a change of pieces.

## The lemma, line by line

- **Step 1.** aω = F(z) is right and free of n. F is analytic in the open upper half plane, continuous on its closure
  (z = 0 removable, value ¼; z = −1 by ζ ln ζ → 0) and tends to ½, so the maximum is on the real line. It is not
  analytic at z = −1, and need not be. It says nothing past the bottom line (Im z < 0), which has its own paragraph.
- **Step 2** needs |ζ| ≥ 1, true above the slit, its upper side included. On the lower side Im ω = 0 and |ζ| < 1, so
  "Im ω ≥ 0" means the closed upper half of the strip with the upper side of the slit.
- **Step 3** needs n ≥ 4 and |a| ≤ 0.045. 0.09 + 0.2603 = 0.3503.
- **Barrier.** Both bounds are right, with margin 0.12 · 0.423 = 0.0508 against 0.045. It gives invariance leftwards
  only, along a segment on which |ω| ≥ 20 throughout.
- **One solution.** The least Re of (1 − e)/(1 + e)³ on the disc is 0.626. Uniqueness is among solutions with |e| ≤ 0.12
  on a whole right tail. The limit X → ∞ converges uniformly, so it is analytic.
- **Past the bottom line.** |ζ| ≤ 0.01404, |a| ≤ 0.00362, |c| ≤ 0.2644 for n < 42/π. The disc root is in the closed
  upper half plane for −nπ/2 ≤ Im ω ≤ 0, so it is the Schwarz-Christoffel preimage there, and its continuation is f_c's.

## The proof

- **The functions.** e = ζf, so δ = 0 exactly when the two e agree. f_c is Theorem 1's solution on the bottom line: the
  only one bounded at ζ = 0 (any other has e → ∞ there). f_1 is Theorem A's step 2; at κ = ∞, |e| = |ah| ≤ 1.5|a| → 0,
  so it is the barrier's solution far right above the slit. ω_b is Theorem B's point.
- **One value at −1.** For f_c the path from ω_b and the computed path bound {x_b ≤ Re ω ≤ −1, −nπ/2 ≤ Im ω ≤ 0} and
  {Re ω ≥ −1, −nπ/2 ≤ Im ω ≤ −1}. nπ/2 ≥ 2π, the tip is outside, and every point is in a row or in the barrier's reach.
  So f_c has no singularity there. For f_1 above, Ω_1 and the covered set give one function the same way.
- **No gap.** Far strips fill [1, top] with top ≥ nπ/2 for the largest n of the piece (or 21), low strips fill [0, 1].
  `no_echo_every_real_D_review_probe.py` records every rectangle of every completed row and checks in exact rationals
  that they hold [−21, 22] × [1, top] and [−21, −1] × [0, 1]: no hole in any of the 64 pieces, and the end values equal
  the CSV bit for bit.
- **The tip and the slit** are not needed: neither region above contains them.

## Theorem B at every real n ≥ 4

Step 1: Lemma 1 on Ω_1 with d = min(|ω|, πL/2) holds although the lower channel is narrow. A disc of radius ≤ |ω| about
a point above the slit meets only the upper side of the slit, or only the bottom line and the negative axis, and
reflects there. Step 2 holds (finding 4). Step 3: d ≥ A ≥ 512, so √2 · 34/d + ¼ < ½. Step 4 needs only δ(ω_b) ≠ 0; its
choices R ≥ 128 + nπ/2 and A = 4R − nπ/2 are consistent for every n. Step 5's divergence for 1 < n < 4 is right (a₂ =
4/n − 1 > 0, ratios at least 4j/n − 1), and n = 4 is in the computation. Nothing else uses the finite set or a lower
bound on D.

## The program

- **A piece of m.** The root at the mid m must lie in the box of the family, and is carried by the mean value in m. The
  value of e is c + (m − m0)d with |d(m) − d| ≤ sd; a start off by ε grows by at most exp of the largest Re ∫F_e. Right.
- **Step.** The Picard sets are invariant under the integral map, and the remainder is the (N+1)-th coefficient over
  them. The one-to-one test with the height bound does separate the branches, since a box without 0 spans less than π in
  arg u. A row's box is star-shaped from its midline, so e is analytic on the whole rectangle.
- **Mutations.** `same` breaks the disjointness, `coef` the exact solution at n = 4 and the value at n = 1000, `lemma`
  the barrier's inequality, `drop` the list of strips, and the two new ones `sheet` and `hull`. With both repairs all
  six exit 1.

## My certificate

`no_echo_every_real_D_review.py`, written before I read the program. The variable is q = (ζ − 1)/m, in which
de/dq = qe/(2ζ(1+e)²) + e(1+2mq)/(2ζq) + 1/(2q) is explicit and analytic down to m = 0, and ω is a formula. An
approximate solution, polynomial in the path and in m, has its residual bounded from ball coefficients; the error
follows from |d|′ ≤ Re(∂F/∂e)|d| + |residual|. No Taylor step, Picard box or root certificate for the equation. The
start is on the slit at Re ω = 26 to 40, where a sign argument keeps e in [−0.02, 0]. The paths run at Im ω = ±1.5.

| over 64 pieces of m | value |
|---|---|
| smallest gap between my two enclosures (the CSV under review: 0.5089) | 0.5131 |
| largest radius of an enclosure, whole piece | 0.0018 |
| largest error bound at fixed m, and endpoint shift for a whole piece | 1.8e-7, 9.3e-4 |
| n = 4: distance of f_1 from ψ = w, within an enclosure of 9.3e-8 | 3.7e-13 |
| my values at both ends and the middle of each piece, farthest into their ball (of its radius) | 0.265 |

`--compare` also finds the note's table and its four bounds in agreement with its CSV. `--mutate=sign`, `same`, `drop`,
`coef` and `--compare ... --mutate=shift` each exit 1, and `--lemma` checks the lemma's constants (`--mutate=lemma`,
with 0.866, exits 1). **Shared with the program:** python-flint's balls, the note's variables, and the fact that the two
solutions are those of Theorem B. **Not repeated:** I enclose values along my paths only. That they are the values the
proof speaks of rests on the program's rows (no singularity between the paths), which I read and probed but did not
recompute by my own method. I wrote the two repairs, so nobody independent has read them.

## Elsewhere in the notes

[NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md) (Results, Theorem B, and gap (2)) and the verdicts of
[NEW_MATH.md](NEW_MATH.md) still state a finite set of exceptions. The note under review lists four mutations of the
program (there are now six), and its gap "Nobody has checked this yet" is closed by this review.
