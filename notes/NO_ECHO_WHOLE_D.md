# Smooth solutions without an echo at every whole D from 4 on

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md);
notation of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md) ("the first note") and [NEW_MATH.md](NEW_MATH.md): n = D − 2, Q =
r²/n, N = n/(2(1 − Q)). Scripts: `no_echo_whole_D.py`, `no_echo_tip.py` in `solver/newmath/`. Written on 2026-12-25;
an independent reader found no gap ([review](NO_ECHO_LARGE_D_review.md), last section).

*Prior work* is in the first note's table: Merle, Raphaël, Rodnianski and Szeftel for the plan, Clark and Pimentel for
the fluid lists.

## Statement

**Theorem C (computer-assisted).** At every whole D ≥ 4 there are infinitely many smooth solutions without an echo: for
every large whole number k there is one with k < N < k + 1. They pile up at r² = D − 2.

Smooth means analytic at the center and at the light cone. How large k must be is not given; it depends on D.

**S(n) ≠ 0 is enough** (next section, by hand), where n > 1 and S(n) is the late constant of the recursion at r² = n:
a_j ≈ S(n) (4/n)^j Γ(j + 2 − n/2) up to a positive factor. What is left is one number for each n.

| n | D | S(n) | how |
|---|---|---|---|
| 1 | 3 | not covered | Theorem 1 needs n > 1 |
| 2, 3 | 4, 5 | > 0 | by hand (Theorem 1 (b): all a_j > 0), and again by ball arithmetic (part 1) |
| 4 | 6 | = 0 | S(n) ≠ 0 fails: the series is ψ = w. Theorem 2, item 4, by hand: a_j = εb_j + O(ε²), and all b_j with j ≥ 2 have one sign |
| 5 to 1000 | 7 to 1002 | ≠ 0 | part 1: ball arithmetic for the first 2.3n + 40 coefficients, by hand for the rest |
| ≥ 996 | ≥ 998 | ≠ 0 | part 2: sympy for the equations, ball arithmetic near the tip, by hand far from it |

**The sign** is + for n = 0, 3 mod 4 and − for n = 1, 2 mod 4, at every whole n ≥ 5. Both parts cover n = 996 to 1000
and give the same signs there, + − − + +. They share the equation and nothing else.

*Trusted:* python-flint (arb), sympy, Theorem 1, and the textbook facts named in the first note. *Gaps, the most serious
first:* (1) no second program has repeated the two ball computations. The reader's own code covers less: the sign of
S(n) at 60 values of n up to 1000 from the plane equation, the cover of the sector from the logged pieces, and four
pieces of the ray, all without enclosures of their own except for the cover's region; (2) the estimate far from the tip
(C1 to C9) is by hand, with only its constants computed, twice.

## From S(n) ≠ 0 to infinitely many members (by hand)

This is Theorem 2's argument with no number in it. Its plan (a late constant that is not 0 forces a smooth solution
between two whole values of the exponent) is that of Merle, Raphaël, Rodnianski and Szeftel for fluids (prior-work table
of the first note). At r² = n the formal solution at the cone is ψ = Σ a_j w^j, a_1 = 1, with the recursion of Theorem
2, step 1.

*1. Growth.* f_1 has this series as asymptotic series for 0 ≤ arg w ≤ π (insert a partial sum into step 2 of Theorem A).
On w > 0, 2i Im ψ is the difference of two solutions, so Im ψ = s w^(n/2−2) e^(−n/(4w))(1 + O(w)) with s real. Cauchy's
formula on a circle cut along w > 0 gives a_j = (1/π)∫_0^ρ Im ψ w^(−j−1) dw + O(ρ^(−j)) = (s/π)(4/n)^γ Γ(γ)(1 + O(1/j)),
γ = j + 2 − n/2. So S(n) has the sign of s, it is 0 only if f_1 is real on the bottom line, and otherwise a_j/a_(j−1) =
4j/n + O(1). (Steps 1 to 5 of Theorem A at Q = 1, followed to the bottom line, give arg(f_c − f_1) = ±π/2 − πn/2 + 3π/4
+ o(1) there. So S(n) ≠ 0 at every large whole n by hand alone, but with no bound on "large".)

*2. The recursion with ε = 1/N,* q = 1/n: ρ_j = (1 − jε)a_j/a_(j−1) = 4qj + O(1) + (q − ε/2) rest_j/a_(j−1). Let ρ_i lie
in [3.5qi, 4.5qi] for I_0 < i < j. In a product a_p a_s a_u of rest_j let m be the largest index and i = j − 1 − m ≥ 1.
The factors 1 − lε cancel as in Theorem 2, step 3, and p! s! m!/(j − 1)! ≤ (i + 1)/B with B = binomial(j − 1, i) ≥ ((j −
1)/i)(3/2)^(i−1), since i < 2(j − 1)/3. So rest_j/a_(j−1) is at most C_n Σ_i (i + 1)³ (9/7)^i (2/3)^i in modulus, finite
and free of j and ε. So there is a J, free of ε, beyond which the band passes from i < j to j. Up to J it holds for
small ε by continuity. At j = N = k this gives R_k the sign of S(n) for all large k, and Theorem 1, step 3, gives a
member with k < N < k + 1. ∎

## Part 1: n = 2, 3 and 5 to 1000 (`no_echo_whole_D.py`)

Put q = 1/n, r_j = a_j/a_(j−1), t_1 = 2, t_i = a_i. The recursion is a_2 = 4q − 1 and, for j ≥ 3, a_j = (4qj − 1)a_(j−1)
+ q rest_j, where every product in rest_j has its three (or two) indices ≤ j − 2. **Claim: |r_j − (4qj − 1)| ≤ 3 for all
j > J = 2.3n + 40** (rounded up). So r_j > 0 there and the sign of a_J stays. The first J coefficients are balls of 3.8n
+ 260 bits. Let the claim hold up to j − 1, and l_i = 4qi − 4 > 0.
1. *J < j < 2J.* Of the indices, which add up to j + 1, at most one is above J. So rest_j/a_(j−1) is bounded by the
   coefficients of V³ and V², where V has |t_i| up to J and then v_i = l_i v_(i−1). The script computes them all.
2. *j ≥ 2J, old terms.* Sort the products by the largest index m. When m and j go up by one, the term changes by the
   factor (j + 2)w_(m+1)/((j + 1)w_j), with w_i ≤ |r_i| nondecreasing and w_i = l_i from J + 1 on. That is below 1,
   since l_j/l_(j−1) > 1 + 1/(j − 1). So these terms are at most their sum at j = 2J.
3. *j ≥ 2J, new terms.* A product that is not such an image has two equal largest indices, (p, M, M). It enters once and
   then falls. After it enters, either of the two M can be the index that grows, so it counts twice. All of them
   together are at most two geometric series, whose ratios the script computes, and q times their sum is below 10⁻²².

Over all 998 values of n the larger of the bounds is 2.249 in 1 and 1.383 in 2 and 3, against 3 (`no_echo_whole_D.csv`).
∎

n = 4 is refused, as it must be. The signs agree with `no_echo_every_D.csv` at the 30 values of D that both have (D = 6
is only in the other).

## Part 2: n ≥ 996 (`no_echo_tip.py`)

**Lemma 1 (short form; sympy).** Put σ² = z = ζ − 1 and F = σ(1/K + σ)/(1 + σ²) in system (1) of the first note. At
every Q it is **K_σ = K(K − σ)/(1 + σ²) · [1 + r²K²/(1 + (1 − Q)K(2σ − K))],** and at Q = 1 **K_σ = K(K − σ)(1 + nK²)/(1
+ σ²).** The tip ζ = 1, where the first note's ω has a branch point, is σ = 0, and there the right side is analytic: the
tip is a regular point.

With ε = 1/√n (a new meaning of ε), s = n^(1/4)σ, y = n^(1/4)K the case Q = 1 is **(5)  y′ = y(y − s)(y² + ε)/(1 +
εs²),** so n → ∞ is ε → 0, a regular limit. On s = e^(iπ/4)ρ, y = e^(iπ/4)Y it becomes Y′ = Y³(ρ − Y) at ε = 0. In the
first note's terms ω = (εs² − ln(1 + εs²))/(2ε²), and h is given by y = s/(1 + Ah), A = (1 + εs²)/s⁴, with h_ω = h/(1 +
Ah)² + 1 + (5A − B)h, B = ε/s².

*The two solutions.* As in step 2 of Theorem A, f_1 is the solution with h → −1 above the slit (real on the slit's upper
side, s > 0), and f_c the one below it (real on the slit's lower side and on the bottom line Im ω = −nπ/2). Both come
from the contraction (3) with R = 16 on |h + 1| ≤ 0.3. The map s → i conj(s), y → i conj(y), ε → −ε keeps (5). So f_c at
ε is f_1 at −ε, turned, and one computation with −0.0317 ≤ ε ≤ 0.0317 covers both. At the tip y_1(0) = α(ε) and y_c(0) =
iα(−ε), with α(0) = 0.78401587.

*The phase.* Let Θ be the phase of h_c − h_1 without its explicit part: arg(h_c − h_1) = Θ + Im ω + (9/2) arg z − ½ arg
ζ. By the exact rate of h_c − h_1 (sympy), Θ would be constant if A were small. At ε = 0 it is π/4, by the symmetry. On
the bottom line arg z = arg ζ = π, so there arg(h_c − h_1) = Θ − nπ/2 + 4π. As h_c is real there, f_1 is real only if
this is a multiple of π. **For whole n that needs |Θ − π/4| ≥ π/4.** So it is enough to follow Θ from the tip to the
bottom line with a total error below π/4 = 0.7853. Then Im ψ = −Im F/(1 + w), with Im F = Im h/(n z²), has the sign
stated above. By the section above the late a_j have the same sign, so S(n) ≠ 0.

1. *From the tip along the ray* arg s = π/4 to |s| = 4.5 (`ray`, ball arithmetic: Taylor steps of order 10 with a proved
   remainder). In 128 pieces of 0 ≤ ε ≤ 0.0317, |Θ − π/4| ≤ 0.2685 (`no_echo_tip.csv`).
2. *No singular point on the way* (`sector`, ball arithmetic). Item 1 follows the solution from s = 3.4 on the real axis
   to the tip and out along the ray. The contraction gives it on the outer region. The two are one function if the
   sector 0 ≤ arg s ≤ π/4 holds no singular point. Let G = {s⁴/4 = x + iy, −36 ≤ x ≤ 24, 0 ≤ y ≤ 22}. Its edges x = 24,
   y = 22, x = −36, the real axis beyond it to s = 3.4 and the ray beyond it to |s| = 4.5 lie in the outer region. G is
   covered by four families of paths, each computed for whole strips of start values at once and for 32 pieces of
   −0.0317 ≤ ε ≤ 0.0317:
   - arcs (polygons with 12 sides) from the real axis to the ray, for |s| ≤ 2.42;
   - lines from x = 24 to 7.25, for 0 ≤ y ≤ 4, and from x = 24 to −36, for 4 ≤ y ≤ 22;
   - from the ray at x = −7.25 up to 0 ≤ y ≤ 4, then on to x = −36.

   Strips of straight steps leave no gap between them: the ball of each step holds every segment that starts in the box
   of the last one, so a strip covers its whole rectangle in s⁴/4. Neighboring families meet in connected sets where
   they agree, and G has no hole. So they give one analytic function on G. It is the contraction's solution on the edge
   x = 24, hence on the other two edges and on the ray beyond. All 32 pieces pass, each with 119 to 124 strips and 89
   arcs.
3. *From the end of the ray to the bottom line* (by hand; the constants from `chain`). Go left in ω, then down at Re ω =
   −(nπ/2 + x_0), where −x_0 is Re ω at the end of the ray. The path lies in the outer region of both solutions. Each
   line is one inequality and one line of the script's output:
   - C1: |ωA| ≤ 0.575 for Im z > 0. By the maximum principle it is enough to look at real z; for z > −1 it is < 1/2
     since (1 + z) ln(1 + z) > z.
   - C2: |ω| ≥ 0.0465n and |B| ≤ 2/n for |z| ≥ 1/2 (maximum principle for 1/ω). For |z| ≤ 1/2, |ωA| ≤ 0.31 and |ωB| ≤
     0.2 by their power series.
   - C3: so |A| ≤ 0.31/d and |B| ≤ 0.2/d with d = min(|ω|, n/40), and n/40 ≥ 24.9 > R = 16.
   - C4: so the ball |h + 1| ≤ 0.3 goes into itself (0.2998) with contraction factor 0.31.
   - C5: |ωB| ≤ 1.25 where Re ω ≤ 0, since there |1 + z| ≥ 0.278.
   - C6: at the end of the ray Re ω ≤ −84.6, Im ω ≤ 36.8, |ω| ≥ 91.0.
   - C7: |h + 1| ≤ 10.61/|ω|, then 9.10/|ω|, on the path: (3) with the bounds of C1, C5 on the first |ω|/10 (then
     |ω|/20) of its own path, and e^(−|ω|/10) for the rest.
   - C8: the rate of h_c − h_1 is 1 + 9A − B + E with |E| ≤ 24.57/|ω|². The first terms are the derivative of ω + (9/2)
     ln z − ½ ln ζ.
   - C9: ∫|E||dω| ≤ 24.57 (1/84.6 + 2/(πn)) ≤ 0.3063, since Im ω ≤ 84.6 at the end of the ray.
   - C10: 0.2685 + 0.3063 = 0.5748 < 0.7853. ∎

Item 3 is not done in balls: the path has a length of about 3n and n is unbounded. The part `far` follows it in floats
at n = 1000 and 3000. The phase gained there is +0.0120 and +0.0069. Im h_c on the bottom line is 0 to 1e-14, as it must
be. And the whole of Θ − π/4 is −0.04523 and −0.02611, against −(π/2)b/√n = −0.04522 and −0.02611 with b = 0.91026 of
the first note, a number from other code and another path.

*What limits n here.* The true value of Θ − π/4 is about −1.43/√n, which stays within π/4 down to n = 4. The proof stops
at 996 because the ball arithmetic needs a short range of ε, and because the bound 0.3063 is 25 times the true 0.0120.
The proof of Theorem A cannot give a usable number: its step 5 goes around the tip at a distance R ≥ 128, and there δ is
of size e^(−2R).

*Shared with the first note:* the two contractions, the rate of the difference and the reality on the boundary lines
(steps 2 to 4 of Theorem A). Not shared: Koebe's theorem (C1 to C5 replace it) and step 5.

*For real n ≥ 996* the same computation gives two more facts. All zeros of S(n) lie within 0.37 of n = 2m + 1/2, m
whole. And f_c ≠ f_1, since the rate of h_c − h_1 is finite on the whole path. So Theorem B of the first note has no
exception there: **infinitely many members at every real D ≥ 998.**

## Controls that must fail

Each was run on 2026-12-25 and exits 1.
- `no_echo_whole_D.py`: n = 4 (S(4) = 0, no bound); `--mutate=tail` (start at J = 1.2n: no bound); `--mutate=index` (the
  terms with an index 2 left out) and `--mutate=linear` (the sign of −a_(j−1)), both caught by the forecast sign at n =
  50 to 53.
- `no_echo_tip.py`: `--mutate=form` (a sign in the short form); `ode` (the sign of y − s in the balls); `tip` (f_c
  leaves the tip at −iα(−ε)); `wide` (one piece for the whole range of ε); `drop` (one strip left out of the cover);
  `pole` (a singular point put at s = 2.5 e^(iπ/8), between the axis and the ray).

## Reproduce

From the repository root, with python-flint: `python3 solver/newmath/no_echo_tip.py` (parts `form sector ray chain far`,
about 25 minutes of one core, 19 of them for `sector`; `--part=chain,far` takes 10 s and reads the ray from the CSV).
`python3 solver/newmath/no_echo_whole_D.py --n=5:200` takes about 2 minutes, all n to 1000 about 90 minutes of one core.
