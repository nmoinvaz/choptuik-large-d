# Review: smooth solutions without an echo at every large D (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-25. Reviewed:
[NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md) and Theorems 1 and 2 of [NEW_MATH.md](NEW_MATH.md) at commit 4be8fe228, by a
reader who wrote none of it. Script: `solver/newmath/no_echo_large_D_review.py`; its numbers are in
`solver/newmath/no_echo_large_D_review.csv`. The whole-D theorem, added later, is reviewed in the last section.

## Verdict

**The large-D theorem holds.** No gap was found in steps 0 to 7. Steps 0, 2 and 7 and the D = ∞ sentence need the short
repairs below. **Theorem 2 holds**, with one missing restriction in step 2. **Theorem 1 (a) is false** on part of its
range (3 < D < 4); parts (b) and (c) are unaffected.

| Text | Verdict |
|---|---|
| Large D, step 0 (variables, map) | holds with a repair |
| Large D, step 1 (lemma) | holds as written |
| Large D, step 2 (two solutions) | holds with a repair |
| Large D, step 3 (what smooth means) | holds as written for finite D |
| Large D, steps 4, 5, 6 | hold as written |
| Large D, step 7 (one for each m) | holds with a repair |
| Result, "At D = ∞ the same holds" | holds with a repair |
| Theorem 1, step 1 | holds with a repair |
| Theorem 1, step 2, and part (a) | **gap** for N ≤ 1 |
| Theorem 1, steps 3 and 4, parts (b) and (c) | hold as written |
| Theorem 2, steps 1, 3 and 4 | hold as written |
| Theorem 2, step 2 | holds with a repair |

## The gap: Theorem 1 (a)

Step 2 says the end point is a node "with rates 2 and 2N, N > 1". N = n/(2(1 − Q)) > 1 means Q > 1 − n/2. It fails for
3 < D < 4 and r² ≤ (D − 2)(4 − D)/2. There a₁ = N/(N − 1) is negative while ψ > 0, so ψ ≈ C w^N with C > 0 and N < 1,
and p = bψ/w diverges at the cone (at N = 1 like ln w). So "with the scalar's derivatives finite there" is false.

Measured by continuation from the center. Integrating the plane equation in ln w with scipy, a second route, gives
exponents within 0.02 of min(N, 1) at the same three points.

| D | Q | N | d ln ψ / d ln w | ψ/w at 1 − c²/x² = 10⁻⁶, 10⁻⁸, 10⁻¹⁰ |
|---|---|---|---|---|
| 3.5 | 0.1 | 0.833 | 0.829 | 55.7, 125.7, 276.6 |
| 3.2 | 0.1 | 0.667 | 0.666 | 350.8, 1644, 7649 |
| 3.5 | 0.5 | 1.5 | 1.000 | 3.009, 3.001, 3.000 (a₁ = 3) |

Repair: state (a) for N > 1, which is every Q when D ≥ 4. Parts (b) and (c) use k ≥ 2, so N > 2 there. The large-D
theorem uses only the existence of the center's solution from step 1. The coordinator has confirmed this finding.

## Large D: what each step needs and does not say

**Step 0.** (1) follows from the plane equation, and (2) from (1) (sympy). The segments, their lines and the tip are
right. *Repair:* "it is the only one bounded at ζ = 0 (Theorem 1, step 1)" cites a statement that step 1 does not make.
At ζ = 0, (1) reads ζ f_ζ = −((n + 1)/2)(f − f₀) + O(ζ) with f₀ = −1/(n + 1), so every other solution leaves f₀ like
|ζ|^(−(n+1)/2).

**Step 1.** Holds. A disc that meets the slit, and not the tip, meets it in an interval on one side of the tip. A disc
about a point with Re ω ≤ 0 cannot have points right of 0 both above and below the axis, by convexity. No constant
depends on κ.

**Step 2.** *Repair:* Ω_c is written with "{lower side, x ≥ R}"; it must be the strip {y ≤ 0, x ≥ R}, the mirror image
of the one in Ω_1. Not said: Ω_1 and Ω_c are simply connected and the paths from nearby points differ by a loop inside,
so the integral is analytic; the contraction is in bounded analytic functions continuous to the boundary. |b| ≤ 34/d
comes out as 33.7/d. |∂b/∂e| ≤ 30/d comes out as 29.96/d only when the two a₁ terms are combined (term by term it is
30.03/d); any constant below 90 would serve.

**Step 3.** Holds. Not said: f_c → 0 at ζ = −κ because p → 0. In the converse, an analytic f equals f_c on
(−κ, −κ + ε), hence on the half disc, hence along the top line, where the bracket of (1) is not 0.

**Step 4.** Holds. Both |e| ≤ C/d and Re ω ≤ 0 are true on the whole path, so |E| ≤ C/d² and ∫|E||dω| ≤ C/R.

**Step 5.** Holds. Not said: |e_ω| = |e + b| is bounded, so the family converges up to the boundary, ω₀ included; f± do
not depend on R (path independence); in the slit plane Ω_c ∩ Ω_1 is the sector x + |y| ≤ −2R, which is connected.

**Step 6.** Holds. The order of limits matters: at λ = 2R the bracket is 0.14π to 0.50π, not 3π/4.

**Step 7.** The bound |ζ + κ| ≥ κ/C on x ≥ −X is true with C = e^(π+2): for n ≥ 2R a smaller |ζ + κ| puts Re ω below
−X. R must then be large against C.
The factor 1 + μ multiplies the "+1" of (2) as well as h/(…); δ does not see the difference. *Repair:* Cauchy bounds the
derivative at a fixed ζ_t, but θ is defined at ω_t, which moves with L. Add: two members with the same whole number
k = arg δ(ω_t)/π differ in L by at most 2 sup|θ| < 1, so both lie in one disc about the first. At a member δ is real
and not 0 along the whole top line, so arg δ(ζ_t)/π = k at both, against its derivative 1 + O(1/R) + o(1) > 0.

**D = ∞** (κ = 0). There is no bottom line, which steps 2 and 3 use, and the note does not say what smooth means there.
*Repair:* take NEW_MATH's meaning, the cone's series converges, that is f analytic at ζ = 0. f_c is real on the lower
side of the slit (0 < ζ < 1). A whole punctured half disc about ζ = 0 lies in Ω_c: there ω ≈ L/ζ, so y ≤ −R, or
x + y ≤ −2R, or y ≤ 0 and x ≥ R. So replace "bottom line" by "lower side of the slit" in steps 2 and 3, with −κ = 0.
In step 7 only λ changes, and μ = (L′ − L)/L.

## Theorem 1

**Step 1.** The barrier χ < 1/y and q > 0 are right. *Repair:* "1 − q → 1 − Q there (S4)" needs ψ²/w → 0, and step 1 has
only ψ² < 2w. It follows after step 2 (ψ = O(w) for N > 1). The analytic solution at the center exists and is unique by
Briot and Bouquet (the other exponent is −(n + 1)/2), which the text does not name.

**Step 3.** Right, including ρ(k) = −R_k and the two signs of C. Not said: for N not an integer the linearizing
coordinates tangent to the identity are unique, so steps 2 and 3 define the same C.

**Step 4.** Right. R₂ = 0 at D = 5 and N = 2, which is why D = 5 starts at k = 3.

## Theorem 2

*Repair in step 2:* T_j needs 1 ≤ p, s ≤ j + 1 − l (the largest of the three indices). Without it the bound is false:
(j − 1) T₃₀₀ = 7.1 × 10¹⁸. The numbers 167.4 and 5.1 use Σ p! s! ≤ 3.1 (l − 1)!, which is not stated (the exact sums
give 108 and 4.35). "The others lie between their end values" holds in the cases tried; its reason, that the term is
log-convex in l on each side of l = (j + 2)/2, is not given. 12q²K²(j − 2)T_j is right.

Step 3 is right: the pairing of factors gives a product at most 1 because j ≤ N keeps every 1 − iε ≥ 0. The band and
its start hold at the 30 values of D other than 6 (my recursion in mpmath, not ball arithmetic); D = 6 is step 4,
checked by hand. Late signs at D 5, 13, 23, 34:
+, +, −, +, equal to the sign of R_k from k = 3, 7, 12, 25 to 80.

## Members, computed before reading the proof

Method: with z = c/x, ψ − 1 = g(t)/z and t = 1/z², a smooth member has g analytic past the cone t = 1. So it is a zero
in N of a high Taylor coefficient of g, taken at a point t₀ near 1. Only the center's solution is used.

| D | N of the first five |
|---|---|
| 4 | 1.5, 2.359224906, 3.299012625, 4.266021827, 5.245241745 |
| 7 | 3, 3.824486832, 4.735218695, 5.681475728, 6.645667272 |
| 12 | 5.5, 6.318565798, 7.222239711, 8.162174203, 9.121045562 |
| 42 | 20.5, 21.316446460, 22.216965992, 23.153490565, 24.109015987 |

They agree with `no_echo_plane.csv` to 5 × 10⁻¹⁰ (the digits it prints), and with `no_echo_rule.csv` at D 42,
m = 6, 8, 10, to 10⁻¹⁰. `no_echo_plane.csv` leaves out N = 3 at D 7 (and N = 2 at D 5): the flat cosmology, which its
script allows to be missing where N is whole. The note's m = 0 is the second member of each row.

## Measured bounds, κ = 0.01, 1 and 100

| Quantity | largest, κ = 0.01 | κ = 1 | κ = 100 | bound |
|---|---|---|---|---|
| \|aᵢ\| d/4 (slit sides, lines and tip included) | 0.615 | 0.670 | 0.614 | 1 |
| \|b\| d, \|e\| ≤ 1/2, d ≥ 128 | 7.02 | 5.70 | 5.56 | 34 |
| \|∂b/∂e\| d | 7.39 | 6.66 | 5.23 | 30 |
| \|e\| d on the path of step 4 | 3.50 | 2.71 | 3.14 | C |
| \|E\| d² there | 1.45 | 1.59 | 4.15 | C |
| R ∫\|E\|\|dω\| (R = 128, 256) | 0.41 | 0.70 | 1.41 | C |

(4) closes to 3 × 10⁻⁸ π with Im ∫E included, and R Im ∫E/π is 0.11, 0.19, 0.27 at both R. The bracket reaches 0.743,
0.745, 0.748 π at λ = 2.56 × 10⁶, R = 128. arg δ(ω₀)/π at R = 8, λ = 10⁵ is −0.4943 (κ = 0.01, and 0.0001 alike),
−0.4968, −0.4993. At four members found by the method above (D 12 and 42, L = 2.22 to 9.00) arg δ(ω_t)/π is whole to
10⁻¹¹: the map, (2), M and the members agree, at parameters far below R ≥ 128. These are double-precision and mpmath
checks, not enclosures.

## Reproduce

From the repository root: `python3 solver/newmath/no_echo_large_D_review.py` (parts `algebra members bounds phase thm1
thm2`, about 3 minutes; exit 0). `--mutate=sign` (the plane equation's sign), `--mutate=term` (a3 dropped from (2)) and
`--mutate=corner` (ω_t taken on the strip's bottom line, not the top one) each exit 1.

## Whole D: Theorem C (NO_ECHO_WHOLE_D.md at d0070bce6)

**Theorem C holds.** No gap was found. There are three slips, none of which changes a result; they are corrected in the
note and the scripts now. Scripts:
`no_echo_S_review.py` (S(n)), `no_echo_whole_D_review.py` (the rest); their CSVs are beside them.

**From S(n) ≠ 0 to infinitely many members: holds.** J is chosen free of ε. Signs up to J carry over from ε = 0 by
continuity, and R_k then has the sign of a_J. Only D = 6 (S(4) = 0) needs its own argument. At n = 2, 3 the positive
a_j give S > 0 only together with the divergence of the series.

**Part 1, the tail: holds.** The induction starts from computed balls at every n. *Slip:* a new product (p, M, M) with
p < M splits into two chains, (p, M) and (M, p), once the largest index moves. So the new terms are bounded by 2Z, not
Z. With 2Z every n from 2 to 1000 except 4 is still certified, and q Z is at most 4.4 × 10⁻²³ (n = 2).

*Wording:* the signs agree with `no_echo_every_D.csv` at 30 values of D, not 31: D = 6 has no row in
`no_echo_whole_D.csv`.

**S(n) by another method.** The solution with the formal series is integrated in the complex w plane, and S is read
from Im ψ. At n = 5 to 60, 100, 200, 500 and 1000 every sign is the one in `no_echo_whole_D.csv`. Two radii and
precisions agree; for n ≤ 60 so does the limit of a_j. From n = 20 the size is within 1.65/√n of the large-n form:

| n | 20 | 100 | 200 | 500 | 1000 |
|---|---|---|---|---|---|
| S over the large-n form | 0.680 | 0.860 | 0.901 | 0.937 | 0.955 |

**Planted faults.** n = 4 and J = 1.2n are refused. A bound cut to a quarter is below the true deviation. A factor
1 + 10⁻⁶ on one term of the recursion is *not* seen by their certificate (it proves signs, with room); only a
comparison of the coefficients with a second recursion sees it.

**Part 2, the cover: holds.** Their `sector` passes again on all 32 pieces in ε. A program that reads only the logged
pieces finds no gap in the strips or radii, and the corners −7.25 + 4i, 7.25 + 4i (|s⁴/4| = 8.280) inside the arcs
(8.556). The part of |s| ≤ 4.5 outside G is in the contraction's region (balls). The note should say why strips of
chords leave no slivers: each step's ball holds every segment p + tH with H in its box, so a strip covers its whole
rectangle in s⁴/4.

**The hand estimate C1 to C10: holds.** My constants: C1 0.5719, C2 0.04727, C5 1.229, C7 8.99, C8 24.31, C9 0.2988;
the total 0.2685 + 0.2988 is below π/4. *Slips:* C4 and C7 bound |2 − x| by 2 − |x|; with 2 + |x|, C4 is 0.2998 against
0.3, so it still holds. C9 checks y < 2x where its formula needs y ≤ x (36.8 and 84.6, so it holds).

**Real n ≥ 996: true as argued.** At the tip f_c − f_1 is iα(−ε) − α(ε) ≠ 0 with α real, it obeys a linear equation
with finite rate, so it is not 0 on the bottom line. Step 4 of Theorem B then applies. 2 × 0.5743/π = 0.366 < 0.37.
Steps 1 to 3 of Theorem B were not reviewed.

**One ray piece by another integrator: agrees.** scipy's DOP853, in y and ln(y_c − y_1), at the middle ε of pieces 1,
37, 90 and 127 gives Θ − π/4 inside their balls (`ray(k)` rerun) and within 2 × 10⁻⁴ of their midpoints.

**The repairs of the first note** (steps 0, 2, 3, 7 and D = ∞) say what was meant, each of the five.

**Reproduce**, from the repository root (flint, scipy, mpmath; their files are read with `git show d0070bce6`):
`no_echo_whole_D_review.py` (parts `map faults cover hand ray`), `--part=log` (15 min), `--part=cert --n=2:1000`
(30 min), and `no_echo_S_review.py` (an hour, most of it n = 1000). These each exit 1: `--mutate=map`, `strip`, `arc`,
`outer`, `path`, `turn`, `--part=faults --mutate=none`, and `no_echo_S_review.py 5 6 --mutate=alpha` or `coef`.

## Theorem B (NO_ECHO_LARGE_D.md at 79e530b14, reviewed 2026-12-25)

**Theorem B holds.** No gap was found. Step 4 needs two sentences, and step 5 states a bound that is false at j = 2.
Neither changes the result. Script: `solver/newmath/no_echo_theorem_B_review.py`; its CSV is beside it.

**The steps, restated and judged.**

1. Let r² → n (κ → ∞). The map becomes ω = (n/2)(ζ − 1 − ln ζ), and only the bottom line Im ω = −nπ/2 stays at a finite
   height. The cone's solution f₁ is still made by Theorem A's contraction, with d = min(|ω|, πL/2): on Ω₁ only the
   upper channel's height enters. **Holds.** λ = r² is n here, not large, and is not needed.
2. The center's solution reaches the cone for every real n > 1. At κ = ∞ it lies between w/(1 + w) and √(2w), ψ/w → 1,
   and so h → −1. **Holds.** n > 1 is used here: the contradiction is ψ² ~ 2nw against ψ² ≤ 2w. 3 < D < 4 needs nothing
   more, and N plays no part: N = ∞ here, and the members found have κ large, so N > 1.
3. Far left on the bottom line |e_c| ≤ 1/4, so the integral equation started there gives the center's solution in a
   wedge above. **Holds.** It uses that the center's solution is continuous in 1/κ at 0 (Briot and Bouquet's series
   depends analytically on parameters).
4. If δ = f_c − f₁ is not 0 there at κ = ∞, then along the path to the top line arg δ = πL + O(1), which passes every
   large multiple of π. **Holds with a repair.** (a) The upright leg at x = −X, X = πL + 4R, lies in the wedge of step 3
   only if 4R ≥ A + nπ/2, so R ≥ 128 + nπ/2 (or take X = A + πN). The text leaves R ≥ 128 free of n. (b) ∫|E| ≤ C needs
   |e_c| ≤ e^(x+A)/4 + C/d, which the integral equation gives. |e| ≤ 1/2 alone gives only ln L, though that would still
   prove the theorem.
5. If δ = 0, f₁ is real on both sides of the cone, so it is analytic there and S(n) = 0. **Holds.** *Slip:* "a_j ≥
   (4j/n − 1)a_(j−1)" is false at j = 2, where a₂ = 4/n − 1. It holds from j = 3, and a₂ > 0, so the series still
   diverges for 1 < n < 4.

**The set of exceptions is finite.** S(n) is Im ψ₁(w)/(π × mode) at one fixed w (not a fixed ω: the bottom line moves
with n), and the mode is analytic and not 0. ψ₁ comes from the contraction in ζ − 1 − ln ζ with n as a parameter, so it
is analytic near each real n > 1, and S is real there. S has no zero in (1, 4): it is not identically 0, and nothing
piles up at n = 1. At large n, δ ≠ 0 by steps 1, 2 and 5 of Theorem A at κ = ∞, so nothing piles up at infinity.

**n = 4** (D = 6). S(4) = 0, so step 5 does not exclude it. But δ ≠ 0 there by hand: f₁ is ψ = w exactly, and the
center's solution is not, since it tends to 1 as w → ∞. So D = 6 is not an exception, and step 4 covers it. With
Theorem C the set lies in (4, 996). For 3 < D < 6, Theorem 1 (b) already has a member in every (k, k + 1) for large k.

**Zeros of S(n) on 1 < n ≤ 40** (numerical; forecast 18, found 18): n = 4, and one in each (2m, 2m + 1/2), m = 3 to 19.
Integrating the plane equation and the recursion's late terms, which share only the coefficients a_j, agree to 7.1e-15
(the largest difference; a second setting of the integration gives the same).

| n | 4 | 6.109774 | 8.167782 | 10.205442 | 12.232506 |
|---|---|---|---|---|---|
| δ over the large-n envelope | −1.615 | 1.331 | −1.228 | 1.175 | −1.142 |

The notes' five zeros are right. |δ| falls to 1.041 at n = 38.35, so δ ≠ 0 at all 18 and there is no exception up to
n = 40. The note computed four of these (check E). δ at the zeros from 40 to 996 is not computed. (2m + 1/2 − zero)√n
falls from 0.965 at n = 6.11 to 0.918 at n = 38.35.

**Between whole n.** The signs of Theorem C at whole n ≥ 5 give at least one zero in each (2m, 2m + 1), m ≥ 3. Exactly
one per gap is numerical, to n = 40. The note claims neither.

**Controls.** a₂ times 1 + 10⁻⁶ in the recursion moves 17 zeros by 1.6e-6 to 1.8e-5, against an error of 7.1e-15
(`--mutate=coef`, exit 1). The zero n = 4 cannot move, since a₂ = 0 there. δ is computed twice, from two starts of the
center's series; a 10⁻⁶ change in one start makes the two differ by up to 3.3e-9 (`--mutate=center`, exit 1).

**Reproduce**, from the repository root (python-flint):
`python solver/newmath/no_echo_theorem_B_review.py --csv=solver/newmath/no_echo_theorem_B_review.csv`, about 5 min.
