# Mathematics from our own equations and data: a running notebook (#1326, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).
Scripts: `solver/newmath/`. No sentence here claims that a result is new; the closest known results are named for a
later check.

## Verdicts

- **Theorem 1 (proved by hand, algebra checked by `no_echo_proof.py`): smooth solutions without an echo exist,
  infinitely many, at every real D with 3 < D < 6.** Read by the coordinator session, which found one gap (step 3), now
  closed.
- **Theorem 2: infinitely many at each integer D from 4 to 34**, D = 6 included. Computer-assisted (ball arithmetic for
  the first 300 coefficients at each D, `no_echo_every_D.py`), read by the coordinator session, nobody outside. It redid
  the proof by hand and, with code of its own, the band and the signs at D 5, 6, 12 and 34.
- **At D = ∞ the problem is a recursion of one line, that of connected chord diagrams with one number changed**, and 24
  smooth members exist there: computer-assisted, given Braaksma's theorem. The list itself is Clark and Pimentel's fluid
  list at w = 1 (below), known before by numerics.
- **Theorem A: infinitely many at every real D above some value, and at D = ∞, one for each large whole m at N = (D −
  2)/2 + m + 3/4 + θ, where θ → 0 as D grows.** At a fixed D and m → ∞, θ tends to about b/(2√(D − 2)), not to 0 (next
  item but one). Proved by hand in [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md); an independent reader found no gap
  ([review](NO_ECHO_LARGE_D_review.md)). Theorem B there: every real D > 3, by
  hand outside a finite set and computer-assisted on it ([NO_ECHO_EVERY_REAL_D.md](NO_ECHO_EVERY_REAL_D.md), reviewed).
- **Theorem C: infinitely many at every whole D ≥ 4.** Computer-assisted, in [NO_ECHO_WHOLE_D.md](NO_ECHO_WHOLE_D.md);
  an independent reader found no gap ([review](NO_ECHO_LARGE_D_review.md)), but no second program has repeated its ball
  computations.
- **The next term of the rule is numerical:** N = (D − 2)/2 + m + 3/4 + b(1 − Q/2)/r with b = 0.91026, and r_j² = 2j −
  5/2 + 2b/r at D = ∞ (below).
- **Late harmonics of the scalar at the center of the echoing solutions**: their size is 2√((D − 2)/(D − 1)) in proper
  time, for every solution and D tried. Numerical evidence with a reason.
- Everything else is numerical evidence or conjecture, and is marked so where it stands.

## Theorem: infinitely many smooth solutions without an echo

Let n = D − 2 > 1 and φ = r ln(−t) + f(x), Ric = dφ dφ, a continuously self-similar solution regular at the center. Put
Q = r²/n, 0 < Q < 1, and N = n/(2(1 − Q)), which runs over (n/2, ∞). At the light cone the general solution behaves like
|distance|^(N−1), so it is not smooth there.

**Theorem.** (a) For every Q in (0, 1) the solution regular at the center reaches its light cone. The scalar's
derivatives are finite there if N > 1, that is r² > (D − 2)(4 − D)/2, which always holds from D = 4 up. (b) At D = 4,
for every integer k ≥ 2 there is an r with k < N < k + 1 whose solution is analytic at the center and at the light cone.
The same holds at D = 5 for k ≥ 3, and at every real D with 3 < D < 6 for k > max(1, (D − 2)/2, 2/(6 − D)). So there are
infinitely many, and they pile up at r² = D − 2. (c) At D = 6, 7, 8, 10, 12, 16, 22, 30, 42 it holds for the k listed by
the script (exact rational signs, 22 or 23 of the first 23).

At D = 4, k = 2 gives r²/2 in (1/2, 2/3): this is the solution found numerically by Brady, Choptuik, Gundlach and
Neilsen at 0.577.

*Proof.* With y = c/x, w = y − 1 (w = ∞ at the center, 0 at the cone), ψ = w p/b, b = r/√(2n) and κ = 2N/n − 1, the
field equations are the plane system (S1, S3)

  (w(w + 2) + κ(w + ψ)²) dψ/dw = 2N((1 + w)ψ − w).

1. *Reaching the cone.* For each r there is one solution analytic at the center (its series in x, Briot and Bouquet; the
   other exponent there is −(n + 1)/2; n may be any real number > 1). There y → ∞ and χ = 1 − ψ = (n/(n + 1))/y +
   O(y^−3), so 0 < χ < 1/y at the start. The bracket is positive for w > 0. Moving inward χ grows, and it cannot meet
   1/y, because there dχ/dy = 0 > −1/y². So the solution exists down to w = 0. Also x q′ = (n − 1 + q)(p² + m² − q)
   (S2), so q > 0, which says ψ² < 2w(1 − ψ) (S4). So ψ → 0 as w → 0: the solution ends in the point (0, 0). Also κ > 0,
   so 1 − q ≥ 1 − Q > 0 (S4): x is finite at the cone, and it is an analytic coordinate along any curve that is analytic
   in w.
2. *The end point is a node* of the field w′ = bracket, ψ′ = 2N((1 + w)ψ − w), with rates 2 and 2N. If N < 1 then ψ goes
   like w^N and p = bψ/w diverges; from here on N > 1. All curves but two enter it along the slow direction. The
   exceptional ones are w = κψ²/(4N − 2) + … (S5), and they break ψ² < 2w. For N not an integer there are analytic
   coordinates (ξ, η) in which the field is linear (Poincaré's theorem: both rates have one sign and no monomial is
   resonant). The slow curves are η = C ξ^N, and only C = 0 is analytic. So the center's solution has a finite C(N), and
   it is smooth at the cone exactly where C(N) = 0. C is continuous between integers: at a fixed small w the center's
   solution depends continuously on N, and so do the coordinates.
3. *Near an integer k ≥ 2 keep one more term.* The field's monomials ξ^i η^j have the divisors 2i + 2Nj − 2 in the first
   equation and 2i + 2Nj − 2N in the second. For N in a small interval around k all of them stay away from 0 and grow
   like i + j, except 2k − 2N, that of ξ^k in the second. By the theorem of Poincaré and Dulac with a parameter, there
   are coordinates, analytic in N on that whole interval, with ξ′ = 2ξ and η′ = 2Nη + ρ(N)ξ^k. With ξ = w + …, η = ψ −
   (terms in w) + …, the recursion (S7) gives ρ(k) = −R_k. The analytic curve is η = ρ ξ^k/(2(k − N)), and the general
   one adds C ξ^N. The center's curve crosses a fixed ξ_0 > 0 at a bounded η_0(N), so C(N) = ξ_0^(−N) η_0 − ρ ξ_0^(k −
   N)/(2(k − N)) = −R_k/(2(N − k)) + O(1). If R_k and R_(k+1) have the same sign, C has opposite signs at the two ends
   of (k, k + 1), and it vanishes in between.
4. *The signs at n < 4.* Let t = 1 + a_1 = (2N − 1)/(N − 1). By S6, κt² ≥ 2N − 1 when N ≥ 2/(4 − n). Then by induction
   all a_j ≥ 0 for j < N, since R_j ≥ ((j − 1)κt² − (2N + 1 − j)) a_(j−1) ≥ 2N(j − 2) a_(j−1), and R_k > 0 for every
   integer k > max(1, 2/(4 − n)). ∎

*What it does not say:* that there is only one per interval (seen numerically: N = 1.5, 2.359, 3.299, 4.266, 5.245,
6.231, 7.221 at D 4), or the count of modes. *Read by the coordinator session (t5):* steps 1, 2 and 4 hold as written;
step 3 had a gap, closed above as it proposed; its own code finds the same r at D 4, 5 and 7. Nobody outside this
project has read it. *Prior tools:* Poincaré's and Dulac's normal forms at a node.

*In Lean* ([FORMAL.md](../proof/FORMAL.md) rows 55 to 57, 67 to 69 and 85 to 87): steps 1 to 4 for the curve in the
plane (w, ψ). For real n with 1 < n < 4 and whole k ≥ 2 with k > 2/(4 − n), the center's constant C(N) is continuous
between whole numbers, C(N)(N − k) → −R_k/2, and it has a zero in every (k, k + 1) (`echoFree_zeros_center`). The Lean
proof uses no normal form: near a whole k it compares the center's curve with Σ_(i<k) a_i w^i + a_k (w^k − w^N). Still
by hand: that the curve gives a solution in x, smooth at the cone, its continuation past the cone, and that the
equations are the field equations.

### Theorem 2: each integer D from 4 to 34

**Theorem.** Let D be an integer, 4 ≤ D ≤ 34. For every large integer k there is a smooth solution without an echo with
k < N < k + 1. *Proof.* By step 3 it is enough that R_k has one sign σ for all large k. Put ε = 1/N, q = 1/n, T = w + ψ.
The cone's series ψ = Σ a_j w^j obeys (1 − jε) a_j = (ε(j − 1)/2 − 1) a_(j−1) + (q − ε/2) [T²ψ′]_j, and R_k is 2N times
the right side at j = N = k.
1. *The limit ε = 0* is a_1 = 1, a_2 = 4q − 1 and, for j ≥ 3, a_j = (4qj − 1) a_(j−1) + q·rest_j. In rest_j every
   product a_p a_s a_u, p + s + u = j + 1, has all its indices ≤ j − 2.
2. *The band.* Suppose 2qi ≤ a_i/a_(i−1) ≤ 6qi for I_0 < i < j, and |a_i| ≤ K(6q)^i i! for i < j (with 2 in place of
   a_1). Then |rest_j/a_(j−1)| ≤ 12q²K²(j − 2)T_j, where T_j = Σ_l 3^l (Σ_(p+s=l) p! s!)(j + 1 − l)!/(j − 1)!, 3 ≤ l ≤
   2(j + 1)/3 and 1 ≤ p, s ≤ j + 1 − l (u is the largest index). Up to l = (j + 2)/2 the inner sum is at most 3.1 (l −
   1)!, beyond it at most j (j + 1 − l)! (2l − j − 1)!. With these bounds the first two terms are 167.4/(j − 1) and
   5.1/(j − 1). The others are log-convex in l on each side of (j + 2)/2, so they lie below their end values, and they
   add up to less than 41/(j − 1), for j ≥ 300. So T_j < 240/(j − 1), and if 1 + 2880q³K² < 2qJ and J ≥ max(300, 3I_0 +
   3) the band holds for all j > J. The script checks the start in ball arithmetic.
3. *Small ε.* Up to J everything is continuous in ε. Beyond J put ρ_i = (1 − iε)a_i/a_(i−1), and let K(ε) be the maximum
   over i ≤ J of |a_i|/((6q)^i i!) times (1 − 2ε)(1 − 3ε)...(1 − iε). J is fixed, so K(ε) → K. In the bound of rest_j
   the two smaller indices p, s bring (p − 1) + (s − 1) = l − 2 factors 1/(1 − iε), each with i ≥ 2. The largest index m
   brings the l − 2 factors 1 − iε with m < i ≤ j − 1, and each of these i is larger than each of those, so the product
   is at most 1. The factors with i = 1, from a_1 = 1/(1 − ε) and t_1 = 1 + a_1, are not in this pairing. There are at
   most three of them and each is 1 + O(ε). So the bound of step 2 holds with a factor 1 + O(ε). The coefficient of
   a_(j−1) changes by ε(j − 1)/2 − 2εj + O(εj). That is not small by itself when j is near N, but it is small against
   4qj, and only this is used. The inequality of step 2 is strict with room that grows like j, so ρ_j stays in the band
   for all j ≤ N once N is large. All a_j then keep the sign σ of a_J, up to j = N = k. ∎
4. *D = 6 is special.* There the limit is ψ = w exactly, since ψ = a_1 w solves the equation when N = 2/(4 − n). To
   first order in ε, a_j = εb_j with b_2 = −1/2, b_j = (j − 1)b_(j−1), which is in the band.

*Where it could fail:* the late sign of the limit flips at n = 4, 6.109774, 8.167782, 10.205442, 12.232506, ...
(`--zeros`), so only D = 6 among the integers in the range. At D 42, 52 and 62 the bound does not close with J = 300; 35
to 41 were not tried. *Checks:* the exact R_k have the predicted sign from some k ≤ 25 to k = 60 at all 31 values of D.
A K forty times too large fails, and so does the sign of the next D at D = 5. *From outside:* the signs of R_k switch
between k = 16 and 17 at D 12 and D 14, so the gap (16, 17) must hold an even number of members. Direct integration
finds two there (N = 16.0053, 16.9979 and 16.0070, 16.9981) and one in every other gap up to 17 and 18. At D 24 and 34
that root finder failed, so there is no such check.

### D = ∞: a recursion of chord diagrams

With r²/(2n) = s, z = t/√(2s), k = √(2s)φ_t/c, A = zc and ′ = (1/c)d/dz the solutions φ = r ln t + f(z) obey **k′ = r −
Ak, A′ = 1 − k²** (checked symbolically). These are Halldórsson's curves that expand and boost (arXiv:1212.0276, Theorem
9.1 and Section 9, read), with his two saddles. With x = r², k² = xζ, Ak = r(1 + g), the solution that is regular on the
cone side is g = Σ g_j ζ^j:

  **g_1 = 1, g_2 = 1 − x, g_j = (j − 1) Σ_i g_i g_(j−i) for j ≥ 3.**

- At x = 0 these are 1, 1, 4, 27, 248, 2830, ..., the numbers of connected chord diagrams (Stein's recursion; Courtiel
  and Yeats, arXiv:1603.08596, Proposition 5, read). At x = 1 all vanish: the flat cosmology.
- For x < 1 all g_j > 0 and g_j ≥ 2(j − 1)g_(j−1), so the series diverges: **no smooth member with 0 < r < 1.** One
  line, proved.
- *Members.* At x = 2, 3, 5, 7, ..., 47 the late sign alternates (the band argument again, with ratios in [j, 3j]). The
  late constant S(x) is, up to a factor, the jump of the Borel sum, entire in x (Braaksma's theorem), and where it is 0
  the series converges. So there is a member in each of the 23 gaps, and with r = 1 there are 24. That they are
  infinitely many is Theorem A of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md).
- *A guess that failed:* one member in each 2m < r² < 2m + 2. It holds up to m = 7; r_8² = 16.0189 and r_9² = 17.9894
  share the next gap, since r_j² − 2j falls toward −1/2.
- **Conjecture:** as polynomials in x all g_j have only real zeros, all ≥ 1. FLINT isolates them: true for j = 6, 10,
  16, 24, 40, 60, 90, 140. Then all members are real and S has no other zeros. I have no proof.

### Large r: the rule for every large D

With u = (1 + w)² = QU, ψ = 1 − F/(1 + w), the plane system of Theorem 1 is

  [F² − 2QUF − (1 − Q)U + QU²](2UF′ − F) = λU²(F − 1), λ = nQ = r²,

and at Q = 0 it is the D = ∞ system above, with U = A²/r². So r² is the large parameter at every D. A formal calculation
(slow curves on the two sides of the critical point U = 0, joined there) gives the coefficient of the rough part at the
cone as C ∝ sin(π(N − n/2) − 3π/4 + O(1/r))/sin πN.

**Conjecture.** (a) At D = ∞, r_j² = 2j − 5/2 + 2b/r + O(1/r²). (b) At finite D the members with large r are at N = n/2
+ m + 3/4 + b(1 − Q/2)/r + O(1/r²), m whole. (c) The late sign of Theorem 2's limit flips at n = 2m + 1/2 − b/√n +
O(1/n), so at no large integer n, and there are infinitely many members at every large integer D. "Large" has no number
here. *Since then* the leading terms are proved: (a) and (b) without their b terms by Theorem A, for every real D above
some value and D = ∞, and (c) for n ≥ 996 in NO_ECHO_WHOLE_D.md (each flip within 0.37 of 2m + 1/2). The b terms are
not.

*In one formula.* With s = 2j − 5/2 + 2b(1 − r²/(2n))/r and n = D − 2, (b) for solution number j ≥ 2 reads **1/r² = 1/n
+ 1/s**, and (a) is its limit n → ∞. Number 1 has s = 1 exactly. Against all 268 solved values, D 3.1 to 502 and D = ∞,
it is off by at most 0.70 % (number 3 at D = ∞; `plot_no_echo_list.py`), though only large r is claimed.

*At D = ∞ to many digits.* With t = (√(r² + 8) − r)/2 the rates obey 4/t² + t²/2 − 3/2 ≈ 2j + β₁t + β₃t³ + β₅t⁵ + …, β₁
= 2b. Four numbers give r to 10⁻¹¹ or better from number 40 to 100,000. The left side and the odd powers are proved by
hand, the β are fitted: [NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md). Its section "Every D" has the same formula at finite
D.

*Evidence* (`no_echo_infinity.py`, `no_echo_rule.py`), forecasts first, in the diary:
- (a) Ten members, j = 16 to 128, extrapolate to −2.4999998, −2.4999998 and −2.5000008 for three choices of the first
  point; b = 0.91026.
- (c) Eight flips, n = 16.27 to 80.40, extrapolate to 0.5000001, 0.4999993, 0.5000020; b = 0.91028. *Caveat:* the flips
  up to 16.27 were known and had already suggested 1/2.
- (b) At n = 25, 40, 63, 100 and 150, m = 6 to 60, all 45 members tried are within 0.56/r² of the rule, with b from (a).
  For nine of them, at n = 25, 63 and 150, a number and a tolerance were written down first.
- The step from b at Q = 0 to b/2 at Q = 1 is read off the two lists; it is not derived.

*The list itself* (`no_echo_list.py`): the first 100 at D = ∞ are in `no_echo_list_infinity.csv` (r = 1, 1.622522,
2.105483, 2.511055, ..., 14.058393), each from two orders of the series, and the first eight at 21 dimensions from D 3.1
to 502 in `no_echo_list_by_D.csv`. That none is missing in between rests on the signs of g_J, so it is numerical
evidence. The graph shows both lists, and the field at the center beside that of the first echoing solution.

![The first 100 solutions without an echo at infinite D, the first eight by dimension, and both kinds of field at the center](../solver/newmath/no_echo_list.svg)

### Prior work on solutions without an echo

| text | how read | contains | not found in it |
|---|---|---|---|
| Christodoulou, Annals 140, 607 (1994) | **not read**; its system and expansions as restated in Singh, arXiv:2210.11325, App. A | D 4: the plane system (his k² = Q), the exponent k²/(1 − k²) = N − 1, the rough part not zero for 0 < k² < 1/3 | (in Singh) k² ≥ 1/3, smooth members, other D |
| Brady, gr-qc/9409035 | full text searched, App. B and C read | D 4: every κ, the same exponent, "a one parameter family of curves" through the cone's point for 4πκ² < 1 | which members are smooth there |
| Zhao, arXiv:1503.00666 | Secs. 2.1, 2.2 read, rest searched | **the family at every D**: plane system (2.11) to (2.14), fixed points, phase diagrams at D 5 and 6, classes k² ≥ D − 2 and k² < D − 2 (our r²) | any question of smoothness at the cone: he asks regularity at the center only, γ(0) = 0 (2.16) |
| Brady, Choptuik, Gundlach, Neilsen, gr-qc/0207096 | full text | D 4: smooth members expected at "isolated values" of κ; found 4πκ² = 1/3 (Christodoulou's) and 0.577 by shooting, with 0 and 1 growing modes | a proof, a third member, other D |
| Harada, Maeda, gr-qc/0311014 | Secs. II B, V | D 4: the same two; kinks grow on both when 4πκ² > 1/2 | a third member, other D |
| Clark, Pimentel, arXiv:2612.11914, 2612.11918, 2612.11898 | recursion, App. C in part, summary, Table 1; the rest by SELECTION_PRIOR.md | **D = ∞, fluid p = wρ, 0 < w < 1: smoothness at the sonic point selects a discrete list, first the flat cosmology; γ = 1/2; "Each successive higher central density branch examined beyond GRHA has one additional physical growing mode"** | w = 1, a proof, higher members at finite D |
| Carr, Coley, gr-qc/9806048 (review) | by search | D 4 fluids p = αμ: bands of solutions with "just one solution per band being analytic at the sonic point", numbered by oscillations; credited to Bogoyavlenskii 1985 and Ori, Piran 1990 (neither read) | the scalar beyond a list of names |
| Sandine, arXiv:2310.18870 | abstract, Theorem 1.1, outline | Newtonian isothermal gas with gravity: "infinitely many radial self-similar implosion profiles", **proved**, analytic. The nearest theorem in kind; its method is another (gluing near the static solution) | relativity, scalar field |
| Bizoń, Wasserman, gr-qc/0201046 (CQG 19, 3309) | introduction, Theorem 1 | D 4, SU(2) sigma model with gravity: for 0 ≤ α < 1/2 and every n ≥ 0 an analytic solution with n oscillations, **proved** by shooting. The nearest theorem with relativity | the massless scalar, other D |
| Dai, Duyckaerts, arXiv:2004.08802 | abstract, theorem | focusing wave equations in every space dimension N ≥ 3, for a range of powers: a countable family of regular self-similar solutions, **proved** | gravity |
| Merle, Raphaël, Rodnianski, Szeftel, Annals 196, 567 (2022); Guo, Hadžić, Jang, arXiv:2112.10826 | abstracts in part | smooth self-similar fluids: a sequence without gravity; one with gravity at small pressure | the scalar field |

INSPIRE lists 86 works citing Brady 1995 and none citing Zhao (LIT_REVIEW.md, the addendum of 2026-12-26, issue #1326).
None found there treats the scalar's smooth members at another D.

**So the family at every D, the list at D = ∞, the pattern "one more growing mode each" and the exponent 1/2 there are
not ours.** Not found in the texts above: the sign argument, infinitely many smooth members at 3 < D < 6, the scalar's
list at finite D past the second member, and the count j at finite D.

## At D = ∞ the problem is a moving curve

*Checked symbolically* (`curve_flow_check.py`). Let n = D − 2 → ∞ at fixed time t and fixed s = r²/(2n), with the scalar
scaled by √(2n) and proper time at the center. Einstein's equations with a massless scalar in spherical symmetry then
become

```math
\phi_s=\phi_{ll},\qquad c_s=\kappa^2c,\qquad \kappa=\phi_l,\qquad dl=c\,dt .
```

These are the equations of a curve in the plane with metric dX² − dT² that moves along its normal with a speed equal to
its curvature κ (C2 and C4 of the script, in both directions).

| gravity at D = ∞ | the curve |
|---|---|
| the scalar field, times √(2n) | the rapidity of the tangent, the hyperbolic angle |
| proper time at a fixed radius | arc length |
| r²/(2n) | the time of the motion |
| the metric function n(g_rr − 1) | 2sκ² |
| Rozali and Way's oscillating star, their Eq. (2.9) | Halldórsson's curve sin y = e^(−t) sin x, which comes out of a triangle wave |
| the solutions without an echo | curves that expand and boost at the same time (Halldórsson's Theorem 9.1) |
| Choptuik's solution and the other echoing ones | curves that repeat themselves at the scale e^(−Δ) (`curve_repeat.py`, solutions 1 to 5) |
| the growing mode of rate 2, so γ = 1/2 | a shift of the time of the motion |

**What fixes the period in this picture.** The echoing curve is smooth except at one point at s = 0, and it is an
analytic function of s there: the motion can be followed to both sides of s = 0. We know nothing that stops an echoing
curve with another period from moving forward from s = 0. What it lacks is an analytic past. This says the condition of
[A_all.md](../proof/A_all.md) in other words and proves nothing new.

**Who has what.** The limit equations are Rozali and Way's (arXiv:1807.10283, Eqs. (2.8)), who say that the scalar
equation "resembles a heat equation with spatial and temporal coordinates swapped". The curves are Halldórsson's
(arXiv:1212.0276): he classifies those that move by scaling and by motions of the plane, and lists other exact ones.
Neither names the other subject. Rozali and Way was read in full, and Halldórsson in Sections 1, 9 and 11. The texts of
Ecker, Ecker and Grumiller (arXiv:2611.07007 and 2601.14358) and of Clark and Pimentel (arXiv:2504.10590 and 2612.11914)
were searched for the flow, and six web searches were made on 2026-12-25. None of them shows the link, or a curve in
this plane that repeats itself at a discrete scale. Nor does any of the works that cite them (LIT_REVIEW.md, the
addendum of 2026-12-26, issue #1326).

## Late harmonics at the center of the echoing solutions

Let a_ν (ν odd) be the harmonics of dφ/dθ at the center, θ the echo's phase, Ric = dφ dφ. *Reason:* the center's φ has
logarithms at complex times t*. Such a point is a big bang at a complex time, where the solution is the flat cosmology
filled by the scalar, φ = ±√((D − 2)/(D − 1)) ln T. *Status:* numerical evidence; at D = ∞ the weight for the first
solution was found before in #397.

- **Size** (`late_harmonics.py`). With q the limit of |a_(ν+2)/a_ν|, |a_ν|q^(−ν/2) tends to 2√((D − 2)/(D − 1)) in the
  center's proper time and to √((D − 1)/(D − 2)) in the solver's time (c = 1 at the cone). At D 4 the proper-time size
  falls to 1.6446 at ν 43 (limit 1.63299, off by 0.7%). The solver-time size crosses its limit 1.224745 near ν 42 and is
  1.22505 at ν 59, off by 2.5×10⁻⁴ and still rising. In proper time the next term falls like ν^(−2(D−2)/(D−1)): exponent
  1.296 and rising at D 4 (4/3), 1.52 at D 5.5 (1.556), 1.68 at D 8 (1.714).
- **Crossover at large D** (`crossover.py`, `crossover.svg`). The solver's clock turns t into √(T² − t*²/n), so the
  point splits into two of half strength at t*(1 ± i/√n). Hence
  |a_ν(solver)|/|a_ν(proper)| = cosh(νω/√n)(1 + O(1/√n)), with no free number. The rate read from the ratio over the forecast: 0.875 at D 250, 0.931 at D 1000, 0.958 at D 4000 for the first solution;
  0.924 and 0.929 for the second and third at D 1291. Harmonics from a state's highest solved one up are left out.

![Late harmonics in solver time against proper time](../solver/newmath/crossover.svg)

- **Off the center at D = ∞** (`off_center.py`). At u = 2s/t² the harmonic ν of φ is the center's times ½[(1 + √u)^(iνω)
  + (1 − √u)^(iνω)], so it beats. Solution 1, √u 0.05, ν 13: −0.774 against −0.791.
- **The finite part** (`finite_part.py`). dφ/dθ = σ[1/(θ − θ*) − 1/(2ω) + o(1)] at D = ∞: the pole's finite part gives
  the echo's frequency. Solutions 1 to 4 agree to 1e-6, the fifth to 5e-4, by a rule for the cut of the sum that was
  changed after a miss. *At finite D there is no evidence:* on four states it had not seen (D 9 to 10) the same method
  missed all four (diary).

## Checks

Run from the root of the repository. Each exits 1 when it fails, and each control must fail.

| script | what it checks | controls |
|---|---|---|
| `no_echo_proof.py` | Theorem 1: identities S1 to S7, exact signs of R_k | `--mutate=eq`, `sign`, `obstruct` |
| `no_echo_every_D.py` | Theorem 2: band, K and tail in ball arithmetic; exact signs of R_k to k = 60; `--zeros=17` | `--D=5 --mutate=tail`, `--D=5 --mutate=sign` |
| `no_echo_chords.py` | D = ∞: the reduction, the late signs, `--roots=60` | `--mutate=reduction`, `band`; `--even` |
| `no_echo_infinity.py`, `no_echo_rule.py` | the conjecture for large r | `--mutate=drop`; `--mutate=phase` |
| `no_echo.py`, `no_echo_plane.py` | the list r_j by two routes, finite D and D = ∞ | `--mutate=cone`, `kappa` |
| `no_echo_list.py --infinity --by_D` | the first 100 at D = ∞, the first eight by dimension; 13 min on 8 processes | `--mutate=drop`, `index`; `one`, `phase` |
| `fluid_limit.py` | the D = ∞ list against the fluid recursion of Clark and Pimentel at w = 1 | `--mutate=recursion` |
| `no_echo_modes.py`, `no_echo_colloc.py` | growing modes by winding number and by collocation | `--mutate=shift`, `lapse` |
| `finite_part.py`, `finite_part_D.py` | the pole's finite part from stored centers and states | `--mutate=low`, `omega`; `clock` |
| `late_harmonics.py`, `crossover.py`, `off_center.py`, `no_echo_beyond.py` | print their tables, no pass rule | `--mutate=c0`, `clock` |

## Diary: guesses, forecasts and outcomes

The working record, failures included, times from `date -u` on 2026-12-25. Nothing above rests on it.

| # | idea | state |
|---|---|---|
| 1 | at D = ∞ the equations are the flow of a spacelike curve by its curvature in the plane dX² − dT²; the scalar is the tangent's rapidity, r²/(2n) the time | **holds**, section above (`curve_flow_check.py`); an echo is a curve that repeats at the scale e^(−Δ), checked on solutions 1 to 5 (`curve_repeat.py`) |
| 2 | exact rates 0, 1, 2 are moves of the plane, scale and time; maximum of the scalar at the center | rates checked; maximum not done |
| 3 | no solution without an echo | **false**; it led to the theorems above |
| 4 | growing modes of echoing solution n: 2n − 1 at D = ∞ | open; solutions 4 and 5 are the blind test; since: 2n − 1 for n = 1 to 10, still a conjecture (F1140, F1167) |
| 5 to 9 | weighted length, short waves, other matter, identities at finite D, crossings | not started |
| 10, 11 | late harmonics; the pole's finite part | hold, above |

- **04:22, growing modes of the echoing solutions at D = ∞ (idea 4), forecast, open.** Count the modes with Re λ > −0.1,
  without the two shifts λ = 0 and 1. Solution n has 2n − 1: **solution 4 has 7, solution 5 has 9**, each the exact rate
  2 and n − 1 complex pairs, the k-th near 2 + (0.15 to 0.17)k² ± (1.13 to 1.15)ki.
  - *Not blind:* solutions 1 and 2 (1 and 3, reviewed counts) and 3 (5, read at 04:19 in `modes_by_solution.csv`; a
    recount is under way).
  - *Against, at finite D:* a preliminary count of solution 3 at D 58 gives 7 (told by the coordinator session). So the
    claim is for D = ∞ only.
- **04:28, late harmonics (idea 10).** Known then: the size 2 for all five solutions at D = ∞. Forecast: the two sizes
  at finite D. **Outcome 04:29: holds at D 4**, later at D 5.5, 7, 8 and for the second solution.
  - *04:30, the next term.* Proper time: **holds** (above). Solver's time, forecast ν^(−2): **failed**; there is a 1/ν
    term, 0.03 + 0.46i at D 4 and about 0.08i at D 8.
  - *05:01, crossover.* Seen first at D 4000 and 1000 for the first solution; forecast for the others. **Outcome 05:02:
    holds.** The fourth solution's state at D 1291 solves for harmonics up to 5 only and is no test.
  - *05:02, off the center.* **Outcome 05:03: holds near the center**; the error grows with √u, to 0.1 to 0.4 at 0.15.
    Control with another solution's ω: off by 0.05 to 0.97.
- **04:45, solutions without an echo.** The conjecture "at D = ∞ only r = 0 and ±1 are regular" is **dead**. Forecast: a
  discrete list at each D that tends to the D = ∞ list like 1/D.
  - **Outcome 04:55: holds.** r_1 = 1.0734356 (D 4), 1.1890134 (D 5), 1.3158980 (D 7), 1.4445802 (D 12), 1.5255524 (D
    22), 1.5717164 (D 42), by two routes to 1e-9 at D 4, 5, 12. At D 4, r_1²/2 = 0.57613 is Brady et al.'s 0.577.
- **04:56, their growing modes.** (j counts from 0 here; F1120, F1133 and F1134 count from 1.) Guess: r_j has j + 1 at D
  = ∞. **Outcome 05:00: wrong by one, it is j.** Rate of r_1's mode: 1.064 (D 4; the paper gives 1.065 and 1.055),
  1.25161 (D 5), 1.46467 (D 7), 1.68644 (D 12), 2 (D = ∞).
  - *05:22, more cases* (it replaces an entry of 05:17 that said too much). In 27 cases r_j has exactly j growing modes,
    all real. (At indexes 7 and 10 at D = ∞ two of them form a complex pair: [NO_ECHO_LOWER.md](NO_ECHO_LOWER.md).)
    Winding number, 17 cases: D = ∞ (j 0 to 5), D 12 (0 to 3), D 7 (0 to 2), D 22 (1, 2), D 5 (0, 1), in the box −0.487
    < Re λ < min(6, D − 3.02), |Im λ| < 8, blind above D − 3. Collocation, 11 cases, one shared: D 4 and 6 (0 to 3), D 5
    (1 to 3); it proves nothing complete.
  - *Failed runs, not in the count:* winding at D 4 (three) and D 5 j = 2; collocation at D 5 and 7 j = 0 and D 7 j = 1,
    3. A false rate 3.0064 at D 6 j = 0 was the band D − 3 + q(x), which moves with the grid's edge. A rate −1.3333
    quoted for r_0 at D 4 had not converged and is withdrawn.
  - *Horizon:* at D 4, 5, 7, 12, 16 every member tried, the flat cosmology included, meets an apparent horizon beyond
    the cone. So they are not at the scalar's threshold, as Brady et al. say for D 4.
- **05:19, against Clark and Pimentel, before their recursion (2.23) was opened.** Their roots η_00 at w = 1 should be
  r_j²/2. Known then: their first root 2/(1 + w)² and spacing 2/(w(1 + w)), which agree. **Outcome 05:20: holds**, six
  numbers to 1e-12 and no others between 0.3 and 5.5. So the D = ∞ list is the w = 1 end of their fluid family.
- **05:40, the finite part (idea 11).** Reason: a term c_1T in φ at the big bang forces factorial coefficients in s/T²,
  which an analytic solution should not have. Forecast −σ/(2ω) at D = ∞, times √((D − 2)/(D − 1)) at finite D.
  - **Outcome 05:41: holds at D = ∞.** Off by 3.0e-7, 1.7e-7, 9.3e-7, 6.5e-7 and 4.7e-4 for solutions 1 to 5. Controls
    fail (0.006 to 0.03). *A miss first:* with one fixed cut at ν 47 solution 4 missed by 4.0, since the cut lay in the
    noise, and solution 3 was off by 0.007. The cut is now the one whose fitted strength is nearest to 2, a rule that
    does not use the finite part.
  - *Finite D:* off by 0.6 percent at D 7 and 0.7 at D 8, inside the fits' spread. At D 4 and 5.5 the spread is too wide
    for a verdict; the states at D 250 and above keep too few harmonics.
- **05:52, the D = ∞ list at large r.** Forecast −5/2, known then 13 members, r_13² = 23.9229, and a guess by eye of
  −2.55. **Outcome 05:53: holds** (above).
- **05:55, one rule for every D.** Forecast N = n/2 + m + 3/4 + b(Q)/r, b linear in Q, a miss if members at n = 40 and
  100 leave it by more than about 2/r². **Outcome 05:58: holds**, largest distance 0.50/r². *Said plainly:* b(1) came
  from the flips at 05:55, before any member, and no value was written per m. The first run printed wrong zeros (a
  rounding mix-up in N, off by up to 0.05); the cause was found and fixed.
- **06:04, a test with a number for each m, before any member is computed at these n.** The rule with b = 0.91026,
  tolerance 1/r². A miss: no zero within 0.1, or a distance above the tolerance.

| n | m = 8 | m = 20 | m = 35 |
|---|---|---|---|
| 25 | 21.4753 ± 0.0971 | 33.4085 ± 0.0641 | 48.3831 ± 0.0540 |
| 63 | 40.4692 ± 0.0730 | 52.3958 ± 0.0400 | 67.3655 ± 0.0299 |
| 150 | 83.9679 ± 0.0638 | 95.8924 ± 0.0308 | 110.8597 ± 0.0207 |

  **Outcome 06:04: no miss.** Found, row by row: 21.5023, 33.4251, 48.3943, 40.4963, 52.4123, 67.3763, 83.9950, 95.9088,
  110.8705; distances 0.21/r² to 0.56/r². The run of 06:04 printed 110.8588 for n = 150, m = 35, because a series was
  cut too early. The script now stops when the last terms of its series are not small, and the values are those of
  06:13.
- **06:13, a test of the changed cut rule of the finite part on states it has not seen.** Four states never used here:
  the first solution at D 10 (48 points) and the second at D 9, 9.5 and 10 (64 points, `I1326-dh370/scan/full/lift`).
  Only their Δ was read. `finite_part_D.py` as committed, all harmonics allowed. Forecast √((D − 2)/(D − 1))/(2ω):
  0.18915; 0.25731, 0.24920, 0.24205. A hit is within 3 percent; anything else is a miss, a wide spread included. I
  expect a hit for the first solution and doubt the second, whose fits had failed at D 8.
  - **Outcome 06:13: four misses of four.** Off by 6.3 for the first solution at D 10 and by 270 to 350 for the second.
    The fits fail before the finite part: the strength itself, 2√((D − 2)/(D − 1)), comes out wrong by 0.15 to 1.3. So
    `finite_part_D.py` is not a method, its two hits at D 7 and 8 count for little, and the law stands on the five
    solutions at D = ∞ alone. No solution 6 is stored to test the cut rule there.
