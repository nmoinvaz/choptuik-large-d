# Review of the echo-free formula at every D (#1326)

Written by Claude (Anthropic) as the independent reader. Status words as in [AGENTS.md](../AGENTS.md). Read: the section
"Every D" of [NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md) and, since it replaces the note's steps 1 to 6, the proof in the
paper (Section V and Appendix E of `paper/echofree/main.tex`, branch `wip/paper-echofree-formula`). Theorem A and the
case q = 1 are taken as given. Script: `solver/newmath/no_echo_formula_D_review.py` (own code, sharing nothing with
`no_echo_phase*.py`).

## Verdict

**The proof for every q may be called "proved by hand, read by one independent reader".** I found no wrong step in the
paper's version and none in the note's. Each of the paper's six changes checks, and the numbers agree with the theorem.
One step of the **note** is incomplete and the paper repairs it (finding 1). The rest is wording or one outlined
estimate. Not re-read: Theorem A, Lemma imag, the case q = 1.

## Findings (none is a wrong step)

| # | kind | where | finding |
|---|---|---|---|
| 1 | gap in the note, fixed in the paper | note, step 2 | The note says "G_k polynomial" and gets "odd powers of 1/r only" from parity. A pole of order 2k at z = 0 would put r^(+1) in B. The paper's bound 2l − 1 gives r^(−i), i ≥ 1, and is needed for that. It holds and is sharp (below). |
| 2 | wording | paper, the lemma on the exponent, item 3 | "The rate −E" is the rate of f. The Briot–Bouquet equation is in F = f/y, whose rate is −(E + 1). Both are negative, so the conclusion stands. |
| 3 | gap, outlined | paper, step 2 | "f̂_K solves (1′) up to O(\|ω\|^(−K−1)) per unit of ω" is stated, not derived (the residual of (1′) to the h-equation). Same status as at q = 1. Checked at the path's end beyond the cone: error below λ^(−K−1) for K ≤ 6 (`trunc`). |
| 4 | wording | note, step 1 item 3 | The exponent comes from the plane system of NEW_MATH.md. The paper derives it from (1′) at ζ = ∞, which I checked (below). The note's route was not checked. |
| 5 | wording | note, theorem | "g_k of degree k" and the paper's "at most k" differ. The cubic coefficient of g_3 is −0.165, so degree k holds at k = 1, 3. |
| 6 | wording | paper, step 2 | The dependence on q₀ sits in \|z\| ≤ C/q and in κ ≤ 1/q₀ only (table below). Step 3 and Lemma 15 hold for 0 ≤ q ≤ 1. Say so. |

## Own derivation (my algebra; I had read the note's text but not the paper)

- (1′) from (1): c = (ζ + κ)/(1 + κ) = 1 + qz, since 1 + κ = 1/q. Solving for f′ and differentiating gives M = 1/(2ζz) +
  λz(c − ζ²f²)/(2ζW²), the same as the note. ω′ = λz/(2ζc), because n(1 − q) = r².
- At ζ = ∞ put f = a/ζ: q(1 + 2a)² + λa = 0, small root a = −t²/4 with R² = λ/q. Then M ζ → λ/(2q(1 + 2a)²) = −1/(2a) =
  2/t². With U = 1 + 2a, 2L = R²: U² + LU − L = 0 and E = L/U² = 1 + (L + √(L² + 4L))/2 = 2/t². So the exponent is 2/t²,
  and it grows (d ~ ζ^E). Sign right. The other root gives t²/2 and is not f̂.
- The phase: arg z, arg ζ, arg c go 0 → π on the path (z, c in the upper half plane), so Im ω(ζ_t) = Nπ − (n/2)π = Lπ,
  and arg δ(ζ_t) − arg δ(ζ₀) = π(L + ρ/2 − 1/4) + B. The sign of the main term is confirmed by the integration below.

## Steps 1 to 6, checked

1. **Step 1 (exact fractions, `residues`, q = 3/7, 12 orders).** Every f_l is a multiple of c. The terms of M past ω′ +
   ½(1/z − 1/ζ) divide by ζ and c with no remainder. Their poles at z = 0 have order exactly 2l − 1, so G_l has degree ≤
   2l − 2 and G_l(0) ≠ 0. They are O(1/ζ). The residues equal E − L = 2 − 2q/λ + … to the last digit, in all 12 orders.
   The same holds at q = 1.
2. **Step 2.** On the path beyond the cone, z, ζ, c are negative at ζ_t. Compactness: ω/L = (ln c − q ln ζ)/(1 − q)
   depends on q only and is continuous at q = 1, so the path divided by L lies in a bounded set. |ζ_t| and |c_t| stay
   between constants for q ≥ q₀ (table). f_c and f_1 both equal the sum f̂_K there to below λ^(−K−1) (`trunc`, q = 1/2,
   r = 12). The remainder bound uses Lemma 1, which has d = min(\|ω\|, πN/2) ≥ c\|ω\| on the path for every q, since
   \|ω\|/N ≤ √2 π(1 − q) + o(1) on the path.
3. **Step 3.** The symmetry (v, ε) → (−v, −ε) is exact: c = 1 + qεv, ζ = 1 + εv. The conjugate f_c at εv̄ solves the
   same equation, and gives f_c(iεη) = Σ(−ε)^i conj φ_i(iη). Lemma 15 uses q only beside ε, so it is uniform on 0 ≤ q ≤
   1. β < 1/3 is what keeps ω − v²/4 = O(r^(3β−1)) small, and β = 1/(2J + 4) obeys it. The weight e^(−x/2) and the
   bounds \|s/ω\|, \|ω/s\| ≤ C(1 + x) are as at q = 1.
4. **The degree (`degree`, orders ≤ 5, Newton differences at 16 values of q).** The coefficient of z^i in P_l and in G_l
   has degree exactly i in q for every i: the paper's bound is sharp, and degree i − 1 fails (`--mutate=degree`). φ_m,
   μ_m, ω and T_l follow the same rule, as q enters only with ε. So γ_m is a limit of polynomials of degree ≤ m. The
   change to the final form is exact: g_i = −2γ_i/π, and L + E + ½ = 4/t² + t²/2 − 3/2 gives (3L + √(L² + 4L))/2 = 2m +
   5/2 + Σ g_i r^(−i).

## q₀ in the constants

The point ζ_t of the top line at Re ω = −πL, from `ω/L = −π`, with q the only parameter (computed in this review, not in
a file):

| q | 0.01 | 0.05 | 0.2 | 0.5 | 0.9 | 0.999 |
|---|---|---|---|---|---|---|
| ζ_t | −103.7 | −20.18 | −4.548 | −1.511 | −0.6993 | −0.6090 |
| c_t | −0.0467 | −0.0588 | −0.1097 | −0.2555 | −0.5294 | −0.6074 |

\|z_t\| grows like 1/q and c_t seems to tend to −e^(−π), so the constants need q₀ through \|z\| and nothing else. The
theorem is not uniform as q → 0.

## Numbers by my own program

Own Taylor integration (arb, 300 to 2000 bits) of f_c from ζ = 0 round the cone and of f_1 from ζ = ∞, to the top line.
Φ/π = arg(f_c − f_1)/π at 14 values r = 5 to 18 and q = 1/2, 3/10, 4/5 (`no_echo_formula_D_review.csv`). Φ/π − (2/t² +
t²/4 − 3/4) = −½ Σ g_i r^(−i) (mod 1). The phase at a second point of the top line agrees to below 10⁻³⁶.

| q | g_1 from 5 powers of 1/r² | b(1 + q), b = 0.9102721693395 | g_3 (mine) | g_3 (README cubic) |
|---|---|---|---|---|
| 1/2 | 1.36540825399 | 1.36540825401 | −1.0095928 | −1.0095928 |
| 3/10 | 1.18335382014 | 1.18335382014 | −0.43414458 | −0.43414459 |
| 4/5 | 1.63848990454 | 1.63848990481 | −2.0316473 | −2.0316476 |

Every power free (`fit`, 12 points, r = 7 to 18): the even coefficients are 10⁻⁸ or below at c_2 and 3×10⁻⁵ at c_4 (q =
4/5), against 1.4 to 2.0 for c_1 and c_3. The limit is the truncation of the fit, not a bound. A planted 10⁻⁶ r^(−2) is
found as 1.0×10⁻⁶, and a planted 10⁻² r^(−2) trips the check. The author's `fit` is far stronger (even shares below
10⁻⁵⁰ at r = 100); mine is independent of it.

README entries (`members`): my own roots of Im f_c on the top line near the stored r, with the formula to g_7. The
number j is taken from the list.

| D, number | my r | stored r | error of the formula | README |
|---|---|---|---|---|
| 4, 3 | 1.1805752850 | 1.1805752850 | 3.3×10⁻³ | 3×10⁻³ |
| 12, 6 | 2.2461369769 | 2.2461369769 | 9.0×10⁻⁵ | 9×10⁻⁵ |
| 102, 8 | 3.5103903182 | 3.5103903182 | 3.0×10⁻⁵ | 3×10⁻⁵ |

For small L the test needs |c| ≈ 0.03: at radius 0.3 of κ the continued f_c is far from real at a member (it has
singularities in the upper half plane there). The large-r data use the arc at 0.7κ, where L is large enough.

## Not done

- No independent check of Theorem A, of Lemma imag, of the Briot–Bouquet step beyond the exponent, or of the remainder
  bounds as inequalities. Since: Lean proves step 3 of Theorem A (F1122).
- Phase data only for q = 0.3 to 0.8, r ≤ 18. Nothing near q → 0 or q → 1, and no q₀ dependence measured except the
  table. Since: the formula is checked at D = ∞ (q → 1) for numbers 40 to 100,000 (F1134) and at D 3.1 to 502 (F1138),
  as numerical evidence only.
- The label j of a README entry comes from the stored list, not from my own count of roots from the smallest.

## Proposed diffs

```diff
-The rate $-E$ is negative, so by Briot and Bouquet's theorem there is exactly one analytic solution with this value at $y=0$.
+The rate of $F=f/y$ is $-(E+1)$, negative, so by Briot and Bouquet's theorem there is exactly one analytic solution with this value at $y=0$.

-**Theorem (proved by hand below, not reviewed).**
+**Theorem (proved by hand below, read by one independent reader: [review](NO_ECHO_EVERY_D_FORMULA_review.md)).**
```

In the note's step 2, add: G_k/z^(2k) has a pole of order at most 2k − 1 at z = 0 (factor z of ω′), so B has r^(−i), i ≥
1.
