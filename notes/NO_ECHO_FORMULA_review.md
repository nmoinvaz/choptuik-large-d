# Review: the rates of the solutions without an echo at D = ∞ (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-26. Reviewed:
[NO_ECHO_FORMULA.md](NO_ECHO_FORMULA.md) and `solver/newmath/no_echo_phase.py` at commit 185e664b0, by a reader who
wrote none of it. Theorem A of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md) is taken as given. Script:
`solver/newmath/no_echo_formula_review.py`, which shares no code with the author's; its numbers are in
`solver/newmath/no_echo_formula_review.csv`.


## Verdict

**The theorem holds, and no step is wrong.** Steps 0, 1, 4 and 5 hold as written, step 2 with a wording repair (finding
3). Step 3 is a sketch at one point: the uniform remainder of the inner expansion is stated, not shown (finding 1). The
repair is short, by the contraction argument of Theorem A, step 2. So the note may say *proved by hand, read by one
independent reader*, provided it adds that step 3's remainder estimate is only outlined.

## Findings, ranked (no wrong step)

**Gap in the argument**

1. *Step 3, remainder.* "f_1 = Σ r^(−m)φ_m + O(r^(−N)\|y\|^N) for \|y\| ≤ 2r^a" is not proved. Two things are missing:
   that the power-growth solution φ_m is the coefficient of f_1 (Theorem A, step 5 shows it only for m = 0), and the
   bound itself. Repair: the truncated sum solves (3) up to r^(−N) times a power of \|y\|, so g = f_1 − Σ obeys g_ω = (1
   + O(1/\|ω\|))g + that residual. Integrate it as in Theorem A, step 2, from +∞, with the same weight e^(−t); this
   gives \|g\| ≤ C r^(−N)\|y\|^N and, by uniqueness of the φ_m, the identification. Needed for \|y\| ≥ y_R only, since
   the joining uses η ≥ r^a.

**Wording**

2. *Step 3, the relative error of δ.* The argument is enough, but the note does not say why. δ is exponentially
   small (e^(−η²/4)), so a bound on f_c and f_1 alone says nothing about δ. The note's argument goes through the log
   derivative, and that is enough: M = ∫₀¹ F_f(f_1 + sδ) ds is a smooth function of the pair (f_c, f_1), so absolute
   errors r^(−N)\|y\|^N in f give absolute errors in M, and the integral from a fixed η gives an absolute error
   r^(−N)η^(N+2) in ln δ. Say so in the text. It also needs Im φ_0(iη) ≠ 0 for every η ≥ η_R: Lemma 2's proof gives it
   at every ω_0 < −2R, not only at −2R.
3. *Step 2.* ζ₀ = 1 + iη/r is not on the horizontal path of Theorem A: ω(ζ₀) = −η²/4 + i(η³/3r + …), and \|Im ω\| ≤
   3r^(3a−1) is small. Add "from ζ₀ to the negative ω axis by a short vertical piece in Ω_c ∩ Ω_1, then along it".
4. *Step 4 and (4).* The proof gives O(r^(1/2−N)); "O(r^(−N)) for every N" follows by taking N + 1, so say that.
5. *Lemma 1, item 3.* d is the distance in the plane (k, A); δ is a difference of f at the same ζ. They differ by a
   factor 1 + O(y), so the exponent is the same. One sentence.
6. *Step 3.* The mirror is of the equation, not of the functions: (3) is the same equation in ζ for (y, r) and (−y, −r),
   so f_c is the solution that has the expansion of f_1 for the parameter −r. The text's "f_c = Σ r^(−m)(−1)^m φ_m(−y)"
   is right, and φ_m(−y) with y in the upper half plane means φ_m continued across y > 0 into the lower half plane (it
   equals the conjugate, since φ_m is real there). State the sheet.

## What I checked, in the order of the task

**Lemma 1 from equation (1), before reading the proof.** Writing (1) as f′ = [1 + f + λz²f/(ζD)]/(2ζz) gives M = ∂f′/∂f
= ω′(1 − ζf²)/D² + ½(1/z − 1/ζ), as in the note. The orders of f̂ come out algebraically from (1): my own recursion,
exact fractions, 15 orders.

| Question | Answer |
|---|---|
| Is G_k a polynomial (pole at ζ = 0)? | Yes: ζ² divides exactly at every order (15 orders; the author's `saddle` 60) |
| M_k at ∞ | Laurent polynomials in z with powers −(2k + 1) … −1 only, so O(1/ζ), and f̂_k has no positive power |
| Is (k, A) → (f, 1/ζ) smooth at (1, r)? | Yes: ∂(f, y)/∂(k, A) has determinant −2/r ≠ 0 there |
| Which curve is f̂? | The one leaving at rate t: its slope df/dy at y = 0 is −t²/4, not −1/t². My f̂ gives −1/λ + 4/λ² − 20/λ³ …, equal to the series of −t²/4 in exact fractions to 15 orders |
| Does uniqueness in item 4 equate the series? | Yes. Order y^j reads g_j = ε(c j g_j + known), so g_j is analytic in ε = 1/λ near 0 and fixed by the formal recursion; the radius shrinks with j, but only Taylor series in ε are compared |

The residues of M̂ at z = 0 are 2, −2, 8, −40, 224, −1344, 8448, −54912, 366080, −2489344, 17199104, … (orders 0 to 14,
all in `no_echo_formula_review.py residues`). They equal the series of 2/t² − λ/2 = 1 + λ(√(1 + 8/λ) − 1)/4, which I
took from the binomial series, not from Catalan numbers. So L + ρ = 2/t², and ρ = 2 − t²/2.

**Step 2, equation (2).** The sign: δ_ω = Mδ with M ≈ ω′, so δ ~ e^ω and it is small at ζ_t (numbers below). My signs:
Im ω(ζ_t) = πL; ρ ln z adds ρπ/2 from arg z = π/2 to π; ½ ln(z/ζ) adds −π/4 + ½ arg ζ₀; with L + ρ/2 = 2/t² + t²/4 − 1
the sum is π(2/t² + t²/4 − 5/4) plus B, as in (2). The truncation error: the integrand error is
\|∂M/∂f\|·O(\|ω\|^(−K−1)) = O(\|ω\|^(−K−1)\|ω′\|), so ∫ ≤ C η^(−2K). B has odd powers only: ζ₀ − 1 = iη/r, and Im of a
real Laurent polynomial in it needs odd powers; −Im ω(ζ₀) = −L Im Σ(−1)^n (n−1)/n z^n has n odd only, r^(2−n). The
directions of Theorem A stay in Ω_c and Ω_1 along the whole path.

**Step 3.** (3) is invariant under (y, r) → (−y, −r): ζ = 1 + y/r, y², and y f_y do not change. The equation depends on
r only through λ = r², so the mirror maps f_1's expansion to the expansion of the solution with y → −∞. I rely on the
uniqueness of the power-growth φ_m on each real ray (the homogeneous solution is e^(y²/4)). The sheets are as in finding
6. The parity of δ follows: δ = −2i(E − iO), E = Σ_even r^(−m) Im φ_m, O = Σ_odd r^(−m) Re φ_m, so arg δ = −π/2 −
arctan(O/E), odd in 1/r when E ≠ 0. The step from a fixed η to 2r^a by log derivative is complete once finding 1 holds.

**Step 4.** Φ is independent of η, so Σ r^(−m)(α_m + b_m)(η) is too. Matching gives (α_m + b_m)′ = O(η^(m−2K)). With a =
1/(2N + 4) and 2aK ≥ N + 1 the errors are r^(−(1−a)m − a(2K−1)) ≤ r^(−N−1) for m ≥ 1, r^(−2aK) ≤ r^(−N−1) and
r^(−N)η^(N+2) = r^(1/2−N). Enough.

**Step 5.** 2×(4): 4/t² + t²/2 − 5/2 ± 1 + odd = 2n. For + this is 4/t² + t²/2 − 3/2 = 2n + …; for − it is 2(n + 1) + …;
both even. With 4/t² + t²/2 = r² + 4 − t²/2 and Theorem A's r² = 2m + 3/2 + o(1) the left side is 2m + 4 + o(1), so j′ =
m + 2. β₁ = −γ₁/π (my sign of arg(f_c − f_1)).

## Numbers (my program)

**Fit** (`no_echo_formula_review.py fit`, 30 numbers j = 6 to 200, powers t⁰ … t²⁹ all free, 260 digits, from
`no_echo_rates.csv`): the even coefficients of t⁰, t², t⁴, t⁶ are −5×10⁻²⁶, −5×10⁻²², −8×10⁻¹⁹, −4×10⁻¹⁶ against 0.91,
0.10, −0.011 for the odd ones. They grow with the power, as truncation noise does. A planted 1×10⁻⁹ t² is found exactly
(a linear solve: it shows the code path only). The odd ones agree with `no_echo_beta.csv` to 10⁻¹⁰.

**Direct test of the theorem at rates that are not solutions.** f_c from its power series at ζ = 0.3 and f_1 from f̂ at
ζ = 3, both by Taylor steps through the upper half plane to ζ = −0.6 (precision 0.7r² + 60 digits). x is arg(f_c −
f_1)/π − (2/t² + t²/4 − 5/4) − 1/2 reduced to (−½, ½]; the formula says x = −½Σβ_k t^k.

| r | log₁₀\|f_c − f_1\| | r·x | r·(−½Σβ_k t^k) |
|---|---|---|---|
| 8 | −41.9 | −0.8892278245 | −0.8892278245 |
| 10 | −66.5 | −0.8965674662 | −0.8965674662 |
| 12 | −96.6 | −0.9006627107 | −0.9006627107 |
| 14 | −132.3 | −0.9031704405 | −0.9031704405 |
| 16 | −173.6 | −0.9048139149 | −0.9048139149 |

They agree to 10⁻¹² (r = 8) and 3×10⁻¹⁶ (r = 16), the β sum stopping at β₁₁. So the angle, computed by integration, has
no even power to that level, and the β come from the angle as well as from the rates. A fit of r·x = a + b/r² + c/r⁴ to
the last three gives a = −0.9102696, γ₁ = πa = −2.85970, for −β₁ = −0.9102722 (the ± is the extrapolation, 3×10⁻⁶). The
accuracy table's rows for solutions 3 and 100 are right (3: 4×10⁻³, 2×10⁻⁶, 9×10⁻¹⁰; 100: 7×10⁻⁷, 2×10⁻¹⁴, 4×10⁻²²).

**The author's commands** (`no_echo_phase.py`): `saddle`, `fit`, `parity` and `check` exit 0 (Φ/π within 4×10⁻⁴⁶ of j −
1 at 64, 100, 200); `--mutate=residue`, `even`, `axis` and `tip` exit 1. `parity` and `check` took 12 s and 4 s, not 1
to 3 minutes.

**My mutations**, each exit 1: `residues` with `residue`, `pole`, `slope`; `fit` with `even`, `noplant`; `phase` with
`sign` and `lower` (f_c through the lower half plane). Without a mutation: exit 0.

**Independence.** My program and the author's share python-flint only. The data I read, `no_echo_rates.csv` and
`no_echo_beta.csv`, are the author's, so the direct test checks the author's rates against my angle, not my rates. The
residues and the slope share the equation (1) and nothing else. I did not bound the truncations (numerical, as the note
says) and did not recompute the 100,000th solution. My f_1 has an error of about 10⁻¹⁵ of f_c − f_1 at r = 8, so the
angles above are good to that.
