# A formula for the drift rates of the solutions without an echo

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md);
notation of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md), whose Theorem A is used. Script:
`solver/newmath/no_echo_phase.py`. Everything is at D = ∞ up to the section [Every D](#every-d).

## Results

Let r_j be the drift rates, counted from the smallest, r_1 = 1. Put t = (√(r² + 8) − r)/2, that is r = 2/t − t. For
large r, t is close to 2/r.

**Formula (numerical evidence).**

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32\approx 2j+\beta_1t+\beta_3t^3+\beta_5t^5+\beta_7t^7+\dots
```

β₁ = 0.9102721693, β₃ = 0.1013234477, β₅ = −0.0113637369, β₇ = 0.0001833520; 31 numbers are in `no_echo_beta.csv`.

**Theorem (proved by hand below).** There are real numbers β₁, β₃, β₅, … such that for
every N, as m → ∞, the solution of Theorem A with the whole number m satisfies

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32=2(m+2)+\beta_1t+\beta_3t^3+\dots+\beta_{2N-1}t^{2N-1}+O(t^{2N+1}).
```

So the left side is exact to every order: no even power of t is missing. The theorem gives no β, no size for the error
and no first m. That j = m + 2 is seen in the solved list, not proved, since Theorem A does not count the small r. An
independent reader found no wrong step ([review](NO_ECHO_FORMULA_review.md)). The one estimate they found only outlined,
the remainder in step 3, has been written out since. A second reader derived it again, for every q, and found it right
([reading](PAPER_ECHOFREE_PROOF_READ.md)).

*Accuracy* (`no_echo_phase.csv`: numbers 1 to 39 and 100 numbers from 40 to 100,000). The entries are the relative
error of r.

| solution | first rule, r² = 2j − 5/2 + 1.82052/r | β₁ only | β₁ to β₇ | β₁ to β₁₃ |
|---|---|---|---|---|
| 3 | 7×10⁻³ | 4×10⁻³ | 2×10⁻⁶ | 9×10⁻¹⁰ |
| 100 | 2×10⁻⁵ | 7×10⁻⁷ | 2×10⁻¹⁴ | 4×10⁻²² |
| 100,000 | 3×10⁻¹¹ | 2×10⁻¹⁴ | 7×10⁻³¹ | 1×10⁻⁴⁷ |

Solution 100,000 has r = 447.210804968813983248.

Every number from 40 to 100,000 was solved by the angle below, 99,961 solutions (`no_echo_all.csv`). The largest error
of r is at number 40, in each column:

| numbers | first rule | β₁ to β₇, ten digits each | β₁ to β₁₃ |
|---|---|---|---|
| 40 to 99 | 1.3×10⁻⁴ | 3.0×10⁻¹² | 1.0×10⁻¹⁸ |
| 100 to 999 | 2.3×10⁻⁵ | 6.4×10⁻¹⁵ | 4.4×10⁻²² |
| 1000 to 9999 | 2.4×10⁻⁷ | 4.4×10⁻¹⁶ | 1.3×10⁻³⁰ |
| 10,000 to 100,000 | 2.5×10⁻⁹ | 1.4×10⁻¹⁷ | 7.0×10⁻³³ |

The angle misses its multiple of π by at most 8×10⁻¹⁷ π. The steps of r² rise all along, from 1.99695687 to 1.99999998.

*Not an identity.* The β shrink to 3×10⁻⁸ near t²⁵ and then grow, to 3×10⁻⁴ at t⁶¹. So the sum is an approximation
with a best number of terms: 2j comes out right to 2×10⁻¹⁴ at number 3 and to 4×10⁻¹⁹ at number 5, and not better. That
it diverges is not proved. β₁ was compared with simple expressions in π, √2, ln 2, Γ(1/4) and Γ(1/3), with no match.

![Correct digits of the formula by solution number](../solver/newmath/no_echo_accuracy.svg)

## The exact condition

By step 3 of Theorem A a solution is smooth at the light cone exactly when Φ, the angle of f_c − f_1 beyond the cone, is
a multiple of π. `no_echo_phase.py` computes Φ at any r in about a second, whatever the number, so it solves number
100,000 as fast as number 100. At the rates of the recursion (`no_echo_rates.csv`, 240 digits) Φ/π is within 5×10⁻⁴⁶ of
j − 1 for j = 64, 100 and 200. The two share python-flint and nothing else. The truncations are tested by a second
setting, not bounded.

## Proof of the theorem

**Step 0. Variables.** λ = r², L = λ/2, z = ζ − 1, ω = L(ln ζ + 1/ζ − 1), so ω′ = Lz/ζ². The equation is **(1)  ζD(2ζzf′
− 1 − f) = λz²f,  D = 1 + ζ(2f + f²).** The two solutions f_c and f_1 of Theorem A, step 2, are real on 0 < ζ < 1 and on
ζ > 1. Put δ = f_c − f_1. A small difference d of two solutions near f obeys d′ = Md with M = λz(1 − ζf²)/(2ζ²D²) +
½(1/z − 1/ζ). For δ itself M has the same form up to terms O(δ).

**Step 1. The exponent.** *Lemma 1.* (1) has one formal solution f̂ = Σ_(k≥1) λ^(−k)P_k(z)/z^(2k). Along it M = ω′ +
½(1/z − 1/ζ) + Σ_(k≥1) λ^(1−k)G_k(z)/z^(2k) with polynomials G_k. Let ρ_k be the residue of G_k/z^(2k) at z = 0 and ρ =
Σλ^(1−k)ρ_k. Then **L + ρ = 2/t².** *Proof.*
1. (1) divided by λ gives the orders one after the other, and each one adds a factor ζ/z². By induction P_k/z^(2k) has
   no pole but z = 0, vanishes at ζ = 0, and is O(1/ζ) at ζ = ∞. So 1 − ζf̂² and D² are 1 + O(ζ²) at ζ = 0. Hence the
   factor 1/ζ² in M cancels for k ≥ 1, and G_k is a polynomial.
2. So G_k/z^(2k) has poles at 0 and ∞ only, and at large ζ it is ρ_k/ζ + O(ζ⁻²). With ω′ = L/ζ + O(ζ⁻²) this gives, in
   every order, M = (L + ρ)/ζ + O(ζ⁻²).
3. ζ = ∞ is the point k = 1, A = r of the plane system k′ = r − Ak, A′ = 1 − k² of NEW_MATH.md, by 1/ζ = 1 − A²/r² and 1
   + f = Ak/r. This is a smooth change of variables there, so a distance in (k, A) and a difference of f at the same ζ
   have the same exponent. The point is at rest, and small departures grow at the rates μ with μ² + rμ − 2 = 0, which
   are t and −2/t. So there is one analytic curve f = g(y), y = 1/ζ, that leaves with the rate t. On it y′ = (t +
   O(y))y, and the distance d of a neighbor at the same y has d′ = (−2/t + O(y))d. So d ln d/d ln y = −2/t² + O(y), that
   is M = (2/t²)/ζ + O(ζ⁻²).
4. g is f̂: the first n Taylor coefficients of g solve the equations of (1) divided by λ. At 1/λ = 0 these read g = 0
   with the identity as linear part. So the coefficients are analytic in 1/λ near 0, and they are the one formal
   solution. Compare 2 and 3. ∎

Since λ = (2/t − t)², it follows that **L + ρ/2 = λ/4 + 1/t² = 2/t² + t²/4 − 1.** *Checked symbolically:*
`no_echo_phase.py saddle` finds ρ_k and the expansion of 2/t² − λ/2 = 2 − 2/λ + 8/λ² − 40/λ³ + … equal in exact
fractions for 60 orders.

**Step 2. Away from the tip.** Let η lie between r^a and 2r^a, 0 < a < 1, and ζ₀ = 1 + iη/r. Go from ζ₀ to the end point
ζ_t < 0 of Theorem A: first a short vertical piece to the negative ω axis, as Im ω(ζ₀) = O(η³/r), then along its path.
There |ω| ≥ cη² and |ζ| stays between two positive constants. For every K both f_c and f_1 are f̂_K + O(|ω|^(−K−1)),
f̂_K the sum up to k = K. *Proof.* f̂_K solves (1) up to such an error. So the difference g solves g_ω = (1 + O(1/|ω|))g
+ O(|ω|^(−K−1)), and it is bounded. Integrate from ω in the direction of step 2 of Theorem A over a length |ω|/4. On
that piece |ω| and |z| stay within constant factors of their first values, and the far end has the weight e^(−|ω|/8). ∎
So M may be replaced by its sum up to K at the price O(η^(−2K)) in ln δ. The sum is integrated term by term: ω + ½
ln(z/ζ) + ρ ln z + Σ λ^(1−k)T_k(z), T_k a real Laurent polynomial. At ζ_t both arg z and arg ζ are π, and at ζ₀ arg z is
π/2. Taking imaginary parts, **(2)  Φ = arg δ(ζ₀) + π(L + ρ/2 − 1/4) + B + O(η^(−2K)), B = −Im ω(ζ₀) + ½ arg ζ₀ − Im Σ
λ^(1−k)T_k(iη/r).** At fixed η, B has odd powers of 1/r only: a real Laurent polynomial in z = iη/r has an imaginary
part only from odd powers of z, and λ = r².

**Step 3. Near the tip.** Put z = y/r and ε = 1/r. Then (1) reads **(3)  ζD(2ζyf_y − 1 − f) = y²f,  ζ = 1 + εy,** and
*(y, ε) → (−y, −ε) leaves it unchanged.* Solved for the derivative it is f_y = Ψ(y, f, ε) with Ψ_f = ω_y(1 − ζf²)/D² +
1/(2ζy) and ω_y = y/(2ζ²). Let ε have either sign, let y_R be a large fixed number and 0 < a < 1.

*Lemma 2 (the expansion).* There are functions φ_m, real for y > 0 and with |φ_m(y)| ≤ C|y|^(m−2) for |y| ≥ y_R, 0 ≤ arg
y ≤ π/2, such that there, for |y| ≤ 2r^a and r large, **|f_1 − Σ_(m<N) ε^m φ_m| ≤ C|ε|^N |y|^(N−2)** for every N. C
depends on N and a. *Proof.*
1. *The φ_m.* For |f| ≤ C/|y|² the coefficient of ε^j in Ψ is O(|y|^(j−1)), and each derivative in f costs at most a
   factor |y|². Put f = Σ ε^m φ_m into (3). For m = 0 this is (T) of Theorem A with ω = y²/4, and φ_0 = f₊ =
   O(|y|^(−2)). For m ≥ 1 it is linear, φ_m′ = Ψ_f(y, φ_0, 0)φ_m + S_m, and by induction S_m = O(|y|^(m−1)), since a
   product of k factors φ gives |y|^(m+1−2k). Per unit of ω the first coefficient is 1 + O(1/|ω|) and S_m is
   O(|y|^(m−2)). Integrate from ω to +∞ on the path of step 2 of Theorem A, where the weight is e^(−t). The integral
   converges and is O(|y|^(m−2)). It is the only solution that grows no faster than a power as y → +∞, since the others
   grow like e^(y²/4). For large y > 0 the path is real, so φ_m is real.
2. *The remainder.* F = Σ_(m<N) ε^m φ_m solves (3) up to O(|ε|^N |y|^(N−2)) per unit of ω, as long as |εy| is small. On
   Ω_1 Theorem A gives |f_1| ≤ C/|ω|. So g = f_1 − F obeys g_ω = (1 + O(1/|ω|))g + O(|ε|^N |y|^(N−2)). Integrate along
   the same path, but only up to |ω| = 4r^(2a). There |εy| ≤ 5r^(a−1), which is small, and g is bounded. As |ω| ≤
   1.1r^(2a) at the start, the end value has the weight e^(−2r^(2a)) and is smaller than every power of ε. The integral
   of the last term is at most C|ε|^N |y|^(N−2), because the weight e^(−t) beats the powers of |s/ω| ≤ C(1 + t). ∎

*The center's solution.* By the symmetry, f_c at (y, ε) solves (3) at (u, ε′) = (−y, −ε). As y goes from iη to −∞ in the
upper half plane, u goes from −iη to +∞ in the lower one. There Lemma 2 holds with φ_m(conj u) = conj φ_m(u), and its
proof uses of f_1 only that it is bounded by C/|ω|, which Theorem A gives for f_c on Ω_c. So **f_c = Σ (−ε)^m φ_m(−y),**
φ_m taken in the lower half plane, with the same bound of the remainder.

*The angle at a fixed η.* On y = iη, −y is the conjugate of y. Hence

δ(iη) = −2i Σ_(m even) ε^m Im φ_m(iη) − 2 Σ_(m odd) ε^m Re φ_m(iη).

Take η_R = |y_R| with Im φ_0(iη_R) ≠ 0 (Theorem A, Lemma 2). So at η_R arg δ is ±π/2 plus odd powers of ε.

*The angle up to η = 2r^a.* δ is tiny there, so its size says nothing, and we use δ_y = Mδ with M = ∫₀¹ Ψ_f(y, f_1 + sδ,
ε)ds. This is a smooth function of f_1 and f_c. By Lemma 2 M = Σ_(m<N) ε^m M_m(y) + O(|ε|^N |y|^(N+1)). Conjugation on y
= iη exchanges f_1(ε) with f_c(−ε), and Ψ_f(−y, f, −ε) = −Ψ_f(y, f, ε). M is the same when f_1 and f_c change places. So
conj M(ε) = −M(−ε), and Re M has odd powers of ε only. As d arg δ/dη = Re M, **arg δ(iη) = ±π/2 + Σ_(m odd<N) α_m(η)ε^m
+ O(|ε|^N η^(N+2))** for η_R ≤ η ≤ 2r^a, with α_m′ = Re M_m(iη). *Checked numerically:* `no_echo_phase.py parity` finds
the even powers at η = 20 below 10⁻²², and a point off the line y = iη has them. The review integrates f_c and f_1 with
its own program at r = 8 to 16 and finds the angle that the β give, to 3×10⁻¹⁶ at r = 16.

**Step 4. Joining.** Put steps 2 and 3 together. With b_m(η) the coefficients of B, Φ − π(L + ρ/2 − 1/4 ± 1/2) is Σ_(m
odd<N) ε^m(α_m + b_m)(η) up to O(ε^N η^(N+2) + η^(−2K)).

*For m < 2K, α_m + b_m = γ_m + O(η^(m−2K)) with a number γ_m.* The terms of f̂_K are P_k(εy)/y^(2k). So the coefficient
of ε^m in f̂_K is a sum c_m of powers y^(m−2k), k ≤ K, and the c_m solve the equations of the φ_m up to O(|y|^(m−2K−2))
per unit of ω. The difference φ_m − c_m has power growth, so by the integral of item 1 and induction on m it is
O(|y|^(m−2K−2)). Hence M_m differs from the coefficient of ε^m in the sum of step 2 by O(|y|^(m−2K−1)). The imaginary
part of that sum's integral is −b_m up to a constant, so (α_m + b_m)′ = O(η^(m−2K−1)). Integrate from η to ∞.

Take η = r^a with a = 1/(2N + 4) and then K with 2aK ≥ N + 1. All errors are O(r^(1/2−N)). With N + 1 in place of N this
gives, for every N,

**(4)  Φ/π = 2/t² + t²/4 − 5/4 ± 1/2 + Σ_(m odd<N) γ_m r^(−m)/π + O(r^(−N)).**

**Step 5. The solutions.** At a solution Φ/π is whole. 1/r = t/(2 − t²) is odd in t, so the sum in (4) turns into odd
powers of t. Twice (4) is the formula of the theorem with 2j′ on the right, j′ whole, for either sign. By Theorem A r² =
2m + 3/2 + o(1), and 4/t² + t²/2 = r² + 4 − t²/2. So j′ = m + 2. ∎

## Every D

Let n = D − 2, Q = r²/n, q = 1 − Q and N = n/(2q) as in NO_ECHO_LARGE_D.md. Put

```math
\frac1{R^2}=\frac1{r^2}-\frac1{D-2},\qquad t=\tfrac12\big(\sqrt{R^2+8}-R\big).
```

So R² = r²/q = 2N − n, and at D = ∞ R is r.

**Formula (numerical evidence).** The left side is the one of D = ∞ with R in place of r:

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32\approx 2j+\frac{g_1(q)}{r}+\frac{g_3(q)}{r^3}+\frac{g_5(q)}{r^5}+\dots
```

Each g_k is a polynomial of degree k in q, and g₁ = 0.9102721693395 (1 + q). The coefficients to g₁₁ are in
`no_echo_gamma_poly.csv`, 42 numbers for every D and every solution.

**Theorem (proved by hand below, read by one independent reader:
[review](NO_ECHO_EVERY_D_FORMULA_review.md)).** Let q₀ > 0. The solutions of Theorem A with q ≥ q₀ satisfy the formula
with j = m + 2 to every order as r → ∞: only odd powers of 1/r occur, and g_k is a polynomial in q of degree at most k.
The error after the term k is O(r^(−k−2)), with a constant that depends on k and q₀. At one fixed D, r stays below √n,
so the theorem says nothing there. That the formula still works there is numerical.

*Accuracy* (`no_echo_formula_D.csv`: 192 solutions, D 3.1 to 502). Relative error of r with the terms to g₇:

| solution | D = 3.1 | D = 4 | D = 6 | D = 12 | D = 30 | D = 102 | D = 502 |
|---|---|---|---|---|---|---|---|
| 3 | 1×10⁻³ | 3×10⁻³ | 6×10⁻³ | 9×10⁻³ | 1×10⁻² | 1×10⁻² | 1×10⁻² |
| 4 | 2×10⁻⁵ | 4×10⁻⁴ | 8×10⁻⁴ | 1×10⁻³ | 2×10⁻³ | 2×10⁻³ | 2×10⁻³ |
| 5 | 8×10⁻⁵ | 8×10⁻⁵ | 2×10⁻⁴ | 3×10⁻⁴ | 4×10⁻⁴ | 5×10⁻⁴ | 5×10⁻⁴ |
| 6 | 8×10⁻⁵ | 2×10⁻⁵ | 5×10⁻⁵ | 9×10⁻⁵ | 1×10⁻⁴ | 2×10⁻⁴ | 2×10⁻⁴ |
| 8 | 5×10⁻⁵ | 3×10⁻⁶ | 7×10⁻⁶ | 1×10⁻⁵ | 2×10⁻⁵ | 3×10⁻⁵ | 3×10⁻⁵ |

*Checks* (`no_echo_phase_D.py`):

| command | what it finds | control that fails |
|---|---|---|
| `saddle` | the residues at the tip add up to E − L (below) in exact fractions, 60 orders at q = 1/2 | `--mutate=residue` |
| `fit` | at 16 values of q the powers 0, 2, 4, 6 of 1/r have coefficients below 10⁻³⁰ at r = 100 | `--mutate=saddle` (no t²/2) |
| `poly` | degree k fits g_k at the values of q left out, to 10⁻¹⁷; degree k − 1 does not | `--mutate=degree` |
| `list` | the table above | `--mutate=q` |
| `check` | the angle at stored solutions is a whole multiple of π | `--mutate=q` |

**Proof.** It is the proof for D = ∞ with these changes.

*Step 0.* With c = 1 + qz, z = ζ − 1, equation (1) of NO_ECHO_LARGE_D.md is **(1′)  W(2ζzf′ − 1 − f) = λz²f,  W = c(1 +
2ζf) + ζ²f²,  λ = r².** The cone is c = 0, the center ζ = 0. A small difference of two solutions obeys d′ = Md with M =
1/(2ζz) + λz(c − ζ²f²)/(2ζW²), and ω′ = λz/(2ζc), ω = N ln c − (n/2) ln ζ. L = λ/(2q) = N − n/2.

*Step 1.* The formal solution is f̂ = Σ λ^(−k)P_k(z)/z^(2k). Every P_k is a multiple of c, by induction from (1′). So c
cancels in W/c and in (c − ζ²f̂²)/c, and the terms of M past ω′ + ½(1/z − 1/ζ) are λ^(1−k)G_k/z^(2k) with polynomials
G_k. Each of these terms has the factor z of ω′, so its pole at z = 0 has order at most 2k − 1: G_k(0) = 0. (The order
is 2k − 1 exactly for k ≤ 12 at q = 3/7, as the review finds.) The exponent of a small difference at ζ = ∞ is therefore
L + ρ, ρ the sum of the residues at z = 0. The point ζ = ∞ is u = Q, F = 1 of the plane system. There the linear part
has rates μ = √q x with x² + Rx − 2 = 0, that is √q t and −2√q/t. As at D = ∞, one analytic curve leaves with the rate
t, and the others approach it like the power 2/t² of ζ. So **L + ρ = E,  E = 2/t²,** and L + ρ/2 = (E + L)/2 = 2/t² +
t²/4 − 1, since 2L = R² = (2/t − t)².

*Step 2.* The path ends at ζ_t < −1/q + 1, beyond the cone, where z, ζ and c are all negative. On it ζ, z and c stay
between constants that depend on q only: the path divided by L is fixed by q and compact, |z| ≤ C/q there, and so the
constants are uniform for q ≥ q₀. All logarithms are real there but for iπ each, and N − n/2 = L. So (2) holds
with the new L and ρ. The angle at ζ₀ = 1 + iη/r again has odd powers of 1/r only: ω, the G_k and c have real
coefficients in z, and λ = r². Its powers are r^(−i) with i ≥ 1. A pole of order 2k in step 1 would give r^(+1).

*Step 3.* With z = y/r, ε = 1/r, both ζ = 1 + εy and c = 1 + qεy depend on εy only, and (1′) is W(2ζyf_y − 1 − f) =
y²f. So (y, ε) → (−y, −ε) leaves it unchanged. At ε = 0 it does not contain q. Lemma 2 and the angle at y = iη follow as
before.

*Steps 4 and 5* are unchanged. Smooth at the cone means that Φ is a multiple of π at every D (Theorem A, step 3), and
2N − n = 2m + 3/2 + o(1) gives j = m + 2.

*The degree.* q enters (1′) only as qε beside each ε. So φ_m and the coefficient of ε^m in M are polynomials in q of
degree at most m. In ω = λ[ln(1 + qz)/q − ln(1 + z)]/(2(1 − q)) the power z^k has the factor (q^(k−1) − 1)/(1 − q), a
polynomial of degree k − 2, and it carries ε^(k−2). In G_k the power z^i has degree at most i − 1 in q, and after the
integral it carries ε^(i−1). So γ_m is a limit of polynomials of degree at most m, and is one. ∎

![Drift rate of solutions 1 to 8 by dimension: solved points on the lines of the formula](../solver/newmath/no_echo_every_D_formula.svg)

## What is left

- A size for the error, so that the formula holds from a known m on, and a check of the solutions below it.
- The values of the β with bounds. They are the γ_m of step 4, integrals along y = iη of the φ_m.
- Finite D: a bound that is uniform as q → 0, so that the formula is proved at one fixed D as j → ∞.
- Prior work on such expansions has not been searched beyond what NEW_MATH.md lists (searched since: F1150,
  LIT_REVIEW.md, addendum of 2026-12-26 "Formulas for the rates of echo-free solutions"). The numbers 2, −2, 8, −40,
  224 are Catalan numbers times powers of 2, as the square root in t shows.
