# The echoing solution with every harmonic, at D = ∞ and at finite D (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md).

| what | status | trusted code | reviews |
|---|---|---|---|
| one solution near the center at D = ∞ (sections 1 to 5) | *certified* | `nk_cert.py` | a second, independent program, `nk_second.py`, closes too ([A_all_second.md](A_all_second.md)) |
| one solution near the center at every real D ≥ 200 and at D = ∞ (section 7) | *certified* | `nk_box.py`, `nk_point.py`, `nk_fixed.py` | [A_all_box_review.md](A_all_box_review.md), [A_all_finite_review.md](A_all_finite_review.md) and, for D 200 to 299.6, [A_all_box4_review.md](A_all_box4_review.md); a second program, `nk_box_second.py`, closes too ([A_all_box_second.md](A_all_box_second.md)), for every real D ≥ 200, with reviews of its own from D = 240.095 to 2002 ([A_all_box_low_review.md](A_all_box_low_review.md), [A_all_box_49_review.md](A_all_box_49_review.md)). From D = 200 to 240.1 it uses `nk_box_second_wide.py` (section 16 there), reviewed in [A_all_box_second_d200_review.md](A_all_box_second_d200_review.md). Each of these solutions with D finite is a spacetime ([A_finite_D.md](A_finite_D.md) 6, `cone_range.py`) |
| the same for every real D from 175 to 200 (section 7, fifth box) | *certified* | `nk_box.py`, `nk_point.py`, `nk_fixed.py` | [A_all_box5_review.md](A_all_box5_review.md) |
| D = 200, 300, 500, 1000, 10000 and 100000, each alone (section 6) | *certified* | `nk_point.py`, `nk_fixed.py` | the same two; at D = 300, 1000, 10000 and 100000 the second program closes too ([A_finite_D.md](A_finite_D.md), reviewed in [A_finite_D_review.md](A_finite_D_review.md)) |
| D = 100 alone, in a weighted mean-square norm ([A_far_weighted_block.md](A_far_weighted_block.md) section 8) | *certified* | `far_weighted_block.py`, `far_weighted_cert.py`, `far_weighted_defect.py`, `far_weighted_block_join.py` | [block](A_far_weighted_block_review.md), [constants](A_far_weighted_cert_review.md), [test and defect](A_far_weighted_join_review.md), [run and light cone](A_far_d100_run_review.md); no second program for the block's bounds |
| exactly one growing physical mode at D = ∞ ([A_all_modes.md](A_all_modes.md), [A_all_spacetime_review.md](A_all_spacetime_review.md)) | the count is *certified*; at finite D Theorem M is *proved* and gives every D ≥ some N₁ with no value (the next row gives D ≥ 772) | `mode_cert.py`, `nk_point.py`, `nk_fixed.py` | [A_all_modes_review.md](A_all_modes_review.md) |
| the growing modes at every D ≥ 772 ([A_all_modes_box.md](A_all_modes_box.md)) | exactly one growing physical mode (three right of Re λ = −0.1, one of them right of Re λ = 1.5): *certified* | `mode_box.py`, `nk_box.py` | [A_all_modes_box_review.md](A_all_modes_box_review.md) and, for D 1114 to 2002, [A_all_modes_box2_review.md](A_all_modes_box2_review.md) and, for D 771.23 to 1113.11, [A_all_modes_box3_review.md](A_all_modes_box3_review.md) |
| a second solution at D = ∞, one zero near its own center (section 8) | *certified* | `nk_point.py`, `nk_fixed.py` | [A_all_second_review.md](A_all_second_review.md); a second program, `nk_second.py --dd`, closes on the same zero ([A_all_second_nk.md](A_all_second_nk.md) section 8), reviewed in [A_all_second_nk_review.md](A_all_second_nk_review.md) |
| the second solution at every real D ≥ 10002 and at D = ∞, one zero near its own center ([A_all_second_box.md](A_all_second_box.md)) | *certified* | `nk_box.py`, `nk_box_tau.py`, `nk_point.py`, `nk_fixed.py` | [A_all_box_code_review.md](A_all_box_code_review.md), [A_all_second_box_tau_review.md](A_all_second_box_tau_review.md); no second program, except for its light cone |
| a third solution at D = ∞, one zero near its own center, at ρ = 1/56 | *certified* | `nk_second.py --dd` through `third_361_run.py` ([A_all_third.md](A_all_third.md)) | [A_all_third_review.md](A_all_third_review.md) |
| exactly three growing modes of the second solution at D = ∞ besides the two shifts, among the modes whose series converges for \|u\| < ρ ([A_all_modes_cut.md](A_all_modes_cut.md) sections 13 to 15) | the two counts are *certified*, the step from multipliers to modes is *proved* | `mode_cut_ball.py`, `mode_tail.py`, `nk_point.py` | [A_all_modes_ball_review.md](A_all_modes_ball_review.md), [A_all_modes_cut_review2.md](A_all_modes_cut_review2.md), [A_all_modes_cut_review3.md](A_all_modes_cut_review3.md) |

All of it also trusts python-flint, FLINT and the error bound of float64 matrix products. "Near the center" is the ball
of each section. Nothing here excludes solutions outside the balls, and nothing here is a statement about S₁.

Code: `solver/inner_conv/nk_cert.py` (the bounds at D = ∞), `nk_point.py` (section 6, finite D), `form_check.py`
(section 1), `conv.py` (the start). The method and the variables:
[notes/CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md).

## 1. The equations in divergence form

With e = 1/n, y = ξY, σ = uZ, η = uE, u = ξ², T = u∂_u and e₁ = e/(1−e), the equation for c reads 2Tc = c·uE. So
c(2TY + uEY) = 2T(cY) and c((2T+1)Z + uEZ) = (2T+1)(cZ), and the equations of the solver become, for every n,

```math
(2T+1+\omega\partial_\theta)Y = (1+e(2T+1))(cZ), \qquad u(2T+2+\omega\partial_\theta)Z = 2T(cY), \qquad
c = \exp\Big(\tfrac12\int_0^u E\,du\Big),
```
```math
(1+e_1(2T+2))E = P + e_1\,uE(P-E), \qquad P = \tfrac12\big(Y^2 + e\,uZ^2\big).
```

*Checked symbolically* by `form_check.py` (exit 0, and exit 1 for each of `--mutate=weight`, `metric`, `slope`). At
D = ∞ (e = 0) this leaves E = Y²/2 and c = exp(¼∫Y²).

## 2. The space and the map

Fix ρ > 0. Let 𝒜 be the space of f = Σ f_{j,μ} u^j e^{iμθ} (j ≥ 0, μ an integer, complex coefficients) with
‖f‖ = Σ |f_{j,μ}| ρ^j finite. It is a Banach algebra: ‖fg‖ ≤ ‖f‖‖g‖. Let 𝒜₁ be the part with odd μ only. On X = 𝒜₁ × ℂ
use |(Y, ω)| = ‖Y‖ + |ω|. Define

- A(ω): multiply the coefficient (j, μ) by 1/(2j+1+iμω),
- B(ω): send u^{j+1}e^{iμθ} to 2(j+1)/(2j+2+iμω)·u^j e^{iμθ}, and u⁰ to 0,
- c(Y) = exp(¼∫₀^u Y²), W = cY, Z = B W, and F(Y, ω) = (Y − A(cZ), Y_{0,1} + Y_{0,−1}).

For real ω: ‖A‖ ≤ 1, ‖B‖ ≤ 1/ρ, ‖∫₀^u f‖ ≤ ρ‖f‖, so F maps X to X and is analytic near every real ω ≠ 0.

**Lemma 1.** A zero (Y, ω) of F with ω real and Y real (Y_{j,−μ} the conjugate of Y_{j,μ}) gives a solution of the
equations at D = ∞ with period 2π/ω in the logarithm of ξ, analytic at the center and for |u| < ρ, with y odd under a
half period. *Proof.* Y = A(cB(cY)), and A after B gains a factor of at most 1/max(2j+1, |μ|ω) in the coefficient (j,
μ). The weights (1+|μ|)^k are submultiplicative and commute with B and ∫. So if Y has finite norm with the weight
(1+|μ|)^k, then so do c and cY, and Y has finite norm with the weight (1+|μ|)^(k+1). Hence Y is smooth in θ, and both
equations hold term by term. Comparing coefficients, Y = A(cZ) is the first equation and Z = B(cY) the second. The last
component of F only fixes the origin of θ. ∎

## 3. The contraction

Let the *block* be the coefficients with j ≤ J and |μ| ≤ M. Let X′ be a matrix on the block and ω, and the identity on
all other coefficients. Let x₀ = (Ȳ, ω̄) be real with finitely many coefficients, j ≤ J_c and |μ| ≤ M_c, where J_c ≥ J
and M_c ≥ M: the center may reach beyond the block. Suppose

- |X′F(x₀)| ≤ R,
- |(1 − X′F′(x₀))h| ≤ Z|h| for all h,
- |X′F″(x)(h, k)| ≤ C|h||k| for all h, k and all |x − x₀| ≤ r.

**Lemma 2.** If R + (Z−1)r + Cr²/2 < 0 and Z + Cr < 1, then F has exactly one zero with |x − x₀| ≤ r, and it is real
when X′ commutes with the reflection (Y_{j,μ}, ω) → (conj Y_{j,−μ}, conj ω). *Proof.* G(x) = x − X′F(x) maps the ball
into itself and contracts it by Z + Cr, so it has one fixed point there. Since
|1 − X′F′(x₀)| < 1, X′F′(x₀) is invertible, so X′ is onto. X′ is a finite matrix plus the identity, so it is then
invertible, and fixed points are zeros of F. F commutes with the reflection and the ball is symmetric, so the reflected
zero is the same zero. ∎

The norm |x| is a sum over coefficients, so Z is the largest |(1 − X′F′(x₀))e| over the unit vectors e (each coefficient
(j, μ) scaled by ρ^{−j}, and ω). By the reflection only μ > 0 is needed. For e = e_{j,μ}, with I_e = ½∫₀^u Ȳe,

```math
F'(x_0)e = e - K e, \qquad K e = A\big(cI_e Z + c\,B(cI_e\,\bar Y + c\,e)\big),
```

and the last component of F′(x₀)e is e_{0,1} + e_{0,−1}.

‖I_e‖ ≤ (ρ/2)‖Ȳ‖/(j+1), because ∫ divides the power j′ ≥ j by j′+1.

**Near columns: j ≤ J+1 and 0 < μ ≤ M₂.** K e is computed on the box j′ ≤ N₁, |μ′| ≤ L_m from matrices with middle
harmonics |μ″| ≤ L_m too, and multiplied by X′. What the boxes leave out:

- *Output outside the box.* Every coefficient of K e at a shift s in the harmonic is at most the sum of (1/ρ)|c|∗|c|,
  ½|c|∗|W|∗|Ȳ| and (ρ/2)|cZ|∗|Ȳ| at that shift, times |A|, with |f| the sum of |f_{j,μ}|ρ^j over j. Outside,
  |A| ≤ 1/(L_m ω̄) or 1/(2N₁+3). The same with the shift in the power. These coefficients are not in the block.
- *A middle harmonic above L_m that returns.* For the odd ones the first factor (c, or W∗Ȳ through I_e) moves by more
  than L_m − μ, and the second c brings the rest back: to the block (weight |X′|, a further shift of at least L_m − M)
  or beside it (weight 1). For the even ones Ȳ itself moves by more than L_m − μ. Its tail there times
  (ρ/2)(‖c‖‖W‖/ρ + ‖cZ‖) and |X′| bounds the rest.

In formulas, let τ_f(s) be the sum of the profile |f| over shifts beyond s, and χ = max(1/|1 + iω̄|, the largest column
sum of |X′| times |A| there). The three parts of K e are c∗c with factor 1/ρ, c∗W∗Ȳ with ½ and cZ∗Ȳ with ρ/2; let τ_K
be the tail of their sum, by harmonic, and τ_K′ the same by power. Then `cut` and `back` in the code are

```math
\frac{\tau_K(L_m-\mu)}{L_m\bar\omega}+\frac{\tau'_K(N_1-j-1)}{2N_1+3},
```

```math
\frac{\tau_1(L_m-\mu)}{\rho}\big(\chi\,\tau_c(L_m-M)+\|c\|\big)
+\frac{\rho}{2}\,\tau_{\bar Y}(L_m-\mu)\Big(\chi\,\tau_2(L_m-M)+\frac{\|c\|\|W\|}{\rho}+\|cZ\|\Big),
```

with τ₁ the tail of |c| + (ρ/2)|W|∗|Ȳ| (the map from e to the first middle harmonic, before B ≤ 1/ρ) and τ₂ that of
|c|∗|W|/ρ + |cZ| (the map from I_e to the end). In the power, a part's shift is the sum of its fields' powers, −1 for B
and +1 for ∫. So an output power above N₁ needs powers that add up to at least N₁ − j, the case of cZ∗Ȳ, and to more in
the other two.

**High powers: j ≥ J+2, every μ.** K e has no power below j − 1 ≥ J+1, so X′ acts as the identity, and

```math
\|Ke\| \le \frac{\|c\|^2}{\rho(2J+3)} + \frac{\rho}{2}\,\frac{\|\bar Y\|}{J+3}\,\frac{\|c\|\|W\|/\rho + \|cZ\|}{2J+5}.
```

**High harmonics: j ≤ J+1, |μ| > M₂.** Take any s ≤ M₂+1−M. For the parts whose middle and last harmonics both differ
from μ by at most s, both are at least a/ω̄ in size, a = (M₂+2−s)ω̄. There A and B together give at most
2(p+1)/(|2p+1+ia||2p+2+ia|) ≤ (t+1)/(t²+a²) ≤ 1/(2a) + 1/a², with t = 2p+1 and p the power at which B acts. The part
cI_eZ has A alone, at most 1/a. The other parts move by more than s at the middle or at the end and are bounded by the
tails above, without any gain. What lands in the block moves by more than M₂+1−M and gets the weight |X′|.

**The column of ω.** F_ω = iμA²(cZ) + A(c·iμZ/(2j+2+iμω̄)), computed as fields.

**Second derivative.** Put g(t) = ‖c‖² e^{ρ(‖Ȳ‖t + t²/2)}(‖Ȳ‖ + t) and h(s) = (1 − s/ω̄)^{−2}. The power series of
A(cB(cY)) around x₀ in (δY, δω) is majorized by |X′A|·(1/ρ)·h(|δω|)·g(‖δY‖), because ‖c(Ȳ+δ)‖ ≤ ‖c‖e^{ρ(2‖Ȳ‖t+t²)/4} and
|iμA|, |iμ/(2j+2+iμω̄)| ≤ 1/ω̄. Its coefficients are positive, so its second derivatives at (r, r) bound those on the ball
in any two directions h, k, and the majorant gives C_note, the largest of g″h, g′h′ and gh″ times |X′A|/ρ, for C. The
programs do not use this value. They use the bound of the "Second derivative" paragraph of section 6 (`Point.curvature`
in `nk_point.py`), which is larger: it adds the changes of Y and ω, where C_note keeps them apart. The stored runs have
Cauchy's estimate there: at the second solution C_note is 1.001×10¹² and the run's C is 1.20×10¹³, 12.0 times larger
([A_all_second_review.md](A_all_second_review.md) section 6, `check_C_361.py`). The inequality of Lemma 2 holds for the
larger value, so it is the one that certifies.

## 4. What is computed, and how

Fields (Ȳ, c, W, Z, cZ) are polynomials of python-flint balls at 160 bits, scaled by ρ^j, each with a number that bounds
the norm of everything left out (powers above N, harmonics above L, the tail of the exponential). The exponential is a
Taylor polynomial of exp(q/2⁵) of degree 19 followed by five squarings. The center is found by Newton steps x ← x −
X′F(x), which are plain iteration beyond the block. The matrices are float64. The rounding of each product AB with inner
size k is bounded by 4(k+4)2^{−53}|A||B|, carried through the weights of X′: the real and the imaginary part of an entry
are sums of 2k real products, each with an error of at most 2k·2^{−53}|A||B| to first order, together 2√2·k. The
distance between a field's ball and its float64 value is added through ‖X′‖, with 3·10^{−14} times the operator's bound
for the rounding of the factors of A and B (each is off by a few 2^{−53}). Sums of positive float64 numbers, fewer than
10⁵ terms, are raised by 10^{−10} or more, where 10⁵·2^{−53} is 1.1·10^{−11}.

Trusted: python-flint/FLINT, numpy's products (IEEE float64 and any summation order), and this file's lemmas.

## 5. The runs

In `solver/inner_conv/`, 1 to 8 minutes each with 3 threads. START.npz is a state of `conv.py` with 21 harmonics and 46
powers, and the first run writes CENTER.json, from which the last two start.

    nk_cert.py START.npz 60 31 --M2=89 --rho=41/1024 --Jc=170 --Mc=85 --goal=1e-23 --save=CENTER.json
    nk_cert.py START.npz 80 45 --M2=105 --d1=16 --rho=37/1024
    nk_cert.py CENTER.json 50 27 --M2=85 --rho=41/1024 --Jc=90 --Mc=51 --goal=1e-14
    nk_cert.py CENTER.json 60 31 --M2=89 --rho=46/1024 --Jc=90 --Mc=51 --goal=1e-14

| ρ | block J, M | center J_c, M_c | R | Z | C | r | Δ |
|---|---|---|---|---|---|---|---|
| 41/1024 | 60, 31 | 170, 85 | 3.29×10⁻¹⁹ | 0.5185 | 1.86×10⁷ | 1.4×10⁻¹⁸ | 1.643893745125357514 ± 8.7×10⁻¹⁹ |
| 37/1024 | 80, 45 | 80, 45 | 7.94×10⁻¹² | 0.3800 | 6.55×10⁷ | 2.6×10⁻¹¹ | 1.6438937451 ± 3.7×10⁻¹¹ |
| 41/1024 | 50, 27 | 90, 51 | 9.49×10⁻¹² | 0.6580 | 1.86×10⁷ | 5.6×10⁻¹¹ | 1.6438937451 ± 5.0×10⁻¹¹ |
| 46/1024 | 60, 31 | 90, 51 | 1.02×10⁻⁹ | 0.7390 | 8.76×10⁶ | 7.9×10⁻⁹ | 1.64389375 ± 8.3×10⁻⁹ |

All exit 0, and all in `data/nk_certificates.csv` (logs `inf_*.log`). ± encloses Δ of the one zero in the ball of radius
r. The value from 20 full solves, 1.643893745125357513722869 (README), lies inside each.

Controls, the third command with one more option, all exit 1: `--mutate=square` (1/8 for the 1/4 in c) gives Z = 24477,
`--mutate=shift` (the center's ω moved by 10⁻⁶) R = 1.6×10⁻³, and `--mutate=inverse` (X′ times 2.1) Z = 1.21. Any X′
that keeps Z below 1 is allowed, so a factor 1.7 still closes.

## 6. Finite dimensions

Code: `nk_point.py`, which shares the fields, the exponential and the operator B with `nk_cert.py`. Let e = 1/n > 0.
Write I f = ½∫₀^u f, and define

- A_e(ω): multiply the coefficient (j, μ) by (1+e(2j+1))/(2j+1+iμω), so ‖A_e‖ ≤ 1 + e,
- H: multiply the power j by 1/(1+e₁(2j+2)), so ‖H‖ ≤ 1.

For given (Y, ω) let E solve E = Φ(E), where c = exp(I E), W = cY, Z = B W, P = ½(Y² + e uZ²) and

```math
\Phi(E) = H\big(P + e_1\,uE(P-E)\big).
```

Then F(Y, ω) = (Y − A_e(cZ), Y_{0,1} + Y_{0,−1}). Lemma 1 holds with these equations: a real zero is a solution at
dimension D = n + 2, analytic for |u| < ρ. What such a zero says about spacetimes is in
[A_all_spacetime.md](A_all_spacetime.md) and its [review](A_all_spacetime_review.md). By the review's Proposition L the
D = ∞ certificate alone gives a zero for every large n. Lemma 2 is unchanged.

**E is well defined.** With Z₁ = e u(1+e₁uE)Z and R₁ = e₁u(P−2E), the derivative of Φ is

```math
\Phi'(E)k = H\big(Z_1\,B(W\,I k) + R_1k\big), \qquad \|\Phi'(E)\| \le q = \tfrac12\|Z_1\|\|W\| + \|R_1\|,
```

because ‖Ik‖ ≤ (ρ/2)‖k‖ and ‖B‖ ≤ 1/ρ. The program iterates Φ, takes the last iterate E₀ and encloses the fixed point in
the ball of radius ‖Φ(E₀) − E₀‖/(1−q), with q raised by 2% for its change over that ball. It stops unless q < 0.9 and
the radius is below 10⁻⁹. The error of E is carried into c, W, Z, P and cZ.

**The derivative of F.** Put Y₁ = (1+e₁uE)Y, G = cZ. For a change h of Y, the changes d of E and δZ of Z solve

```math
d = H(Y_1h + Z_1\,\delta Z + R_1d), \qquad \delta Z = B(W\,Id + c\,h),
```

and F′h = h − Kh with Kh = A_e(G·Id + c·δZ). For the column of ω the source is δZ₀ = −iμZ/(2j+2+iμω) in place of B(ch),
and Kh gains −iμ/(2j+1+iμω)·A_e G. With

```math
d_0 = \frac{\|Y_1\| + \|Z_1\|\|c\|/\rho}{1-q}, \qquad \beta = \tfrac12\big(\|c\|\|W\| + \rho\|G\|\big), \qquad
\mathrm{Op} = \frac{\|c\|^2}{\rho} + d_0\beta,
```

‖d‖ ≤ d₀‖h‖ and Kh is A_e applied to something of norm at most Op‖h‖. The equation for d is solved on the box by
iteration. What the last step leaves is at most q/(1−q) times that step.

**What the matrices leave out.** K is a sum of products of fields, of diagonal operators and of the series (1−Φ′)⁻¹ = Σ
Φ′^k. So K e_{j,μ} is a sum over paths, each a chain of shifts s₁, s₂, … of the harmonic. Replace every norm in Op by
the norm with the weight e^{σ|μ|}, and call the result Op_σ (it needs q_σ < 1). The paths with Σ|s_i| ≥ s then have
total size at most e^{−σs}Op_σ, times the bound on A_e and the weight of the row they end in. The same holds for the
powers with the weight x^j, where ρ becomes ρx.

*The weighted norms are enclosed* (`Exact` in `nk_point.py`). Here the part of a field that is not stored matters: a
bound of its norm bounds nothing once the weight is above 1. The change of variables f(u, θ) → f(xu, θ − iσ) keeps the
equations with ρ replaced by ρx, and multiplies the coefficient (j, μ) by x^j e^{σμ}. So the program run on the moved Y
encloses the moved fields with their remainders. Its fixed point is the moved E: the equation gives the coefficient of
u^j in E from those of lower powers, by finite sums when Y is a polynomial, so it has one solution as a power series in
u, in either frame. For a real field the norm with weight x^j e^{σ|μ|} is |f₀| + 2Σ_{μ>0},
at most twice the moved norm. Float norms at 17 values of σ and 14 of x only choose which few weights to enclose; any
choice gives a bound, and where a weight has no enclosure the next lower one is taken. `nk_weight_check.py` compares the
enclosures with the fields on a larger box (exit 0; `--mutate=unweighted`, the stored part with an unweighted error, is
below the true norm at some of the 8 weights, 6 of them for the center at D = 1000, and exits 1).

- *Paths that leave the box at |μ| > L_m:* Σ|s_i| ≥ L_m + 1 − μ, with weight 1. Those that come back into the block have
  Σ|s_i| ≥ 2L_m + 2 − μ − M, with weight |X′A|, the largest |X′| column sum times |A_e|.
- *Paths that end above the power N₁:* a rise of at least N₁ + 1 − j, where |A_e| ≤ 1/(2N₁+3) + e. A path above N₁ + 1
  cannot come back: Z₁ carries a factor u, so between two uses of B the power does not fall.

**High powers, j ≥ J+2.** X′ is the identity there, |A_e| ≤ 1/(2J+3) + e, and Id gains 1/(J+3):

```math
\|Kh\| \le \Big(\frac{1}{2J+3} + e\Big)\Big(\frac{\|c\|^2}{\rho} + \frac{d_0\,\beta}{J+3}\Big).
```

As J grows this tends to e‖c‖²/ρ. At ρ near 0.04 that is about 57/n, so this norm cannot reach n below about 60.

**High harmonics, j ≤ J+1 and |μ| > M₂.** For paths that stay within s of μ, put x = (M₂+2−s)ω̄. Split A_e into the part
without e and the part e(2p+1)/(2p+1+iμω), p the power at which the path ends. The first part gives, with B as in
section 3 or alone,

```math
\Big(\frac{1}{2x}+\frac1{x^2}\Big)\Big(\frac{\|c\|^2}{\rho}+\frac{d_0\|c\|\|W\|}{2}\Big) + \frac{d_0\,\rho\|G\|}{2x}.
```

The second part is at most e·min(1, (2p+1)/x). A path that rises by q powers ends at p = j + q ≤ J+1+q. The norms with
the weight y^j, y > 1, count each path with the factor y^q, and q ≤ y^q/(exp(1)·ln y). So the second part gives at most

```math
e\,\min\Big(\mathrm{Op},\ \frac1x\Big((2J+3)\,\mathrm{Op} + \frac{2\,\mathrm{Op}_y}{\exp(1)\,\ln y}\Big)\Big).
```

The rest is e^{−σs}Op_σ with weight 1, and e^{−σ(M₂+2−M)}Op_σ with weight |X′A| for the paths that end in the block.

**Second derivative.** Let |h| ≤ r₂ be complex. Then |2j+2+iμω| falls by at most the factor 1 − r₂/ω̄. The function
`grow` bounds the change of E by a scalar inequality with positive coefficients (written out in section 7), and from it
the norms of all fields, so X′K(x₀+h) is bounded by S(r₂).

With equality in that relation S is a power series, S(t) = Σ sₖtᵏ with sₖ ≥ 0. Every field but E and c is a sum of
products of its arguments. The parts of degree k of E and c are such sums too: E's is the sum of the powers of its
linearization, whose norm is at most q < 1, applied to products of parts of lower degree, and c = c₀ exp(I dE). So the
part of X′K(x₀+h) of degree k is a sum of k-linear maps, with a separate argument in each slot, and their norms add up
to at most sₖ. For |x − x₀| ≤ r this gives |X′F″(x)(h, k)| ≤ S″(r)·|h||k|. For k ≥ 2 the binomial term of tᵏ = (r +
(t−r))ᵏ gives k(k−1)rᵏ⁻²(t−r)² ≤ 2tᵏ, so

```math
S''(r) \le \frac{2\,(S(t) - S(0) - t\,S'(0))}{(t-r)^2}\qquad\text{for every } t \gt r.
```

The program takes S(t) from `grow` (an upper bound), S(0) = |X′A|‖G‖ and S′(0) in closed form (`slope`), and the least
value over 50 values of t. `nk_curvature_check.py` compares it with second differences of K formed by another program
(exit 0; `--mutate=slope` and `--mutate=C_low` exit 1). The runs below and the boxes of
section 7 were made with Cauchy's estimate in s and t of K(x + sh + tk) on two circles of radius
(t−r)/2, which gives the larger 4S(t)/(t−r)². It is still what `--cut` uses.

**Fixed point.** The fields are stored by `nk_fixed.py` as integers times 2⁻¹²⁸ with one bound of the norm of all that
is missing. Every bound here is a sum of moduli, so this loses nothing. `nk_fixed.py` compares each operation with the
ball arithmetic of `nk_cert.py` (exit 0; `--mutate=1`, which drops the error of the products, exits 1).

**Runs at one D** (`nk_point.py START D J M --rho=41/1024 …`), with nk_point.py at 1b21213ef for D ≥ 200
and at 127a62bd8 below. The logs give `data/nk_runs.csv` (`nk_runs.py`).

| D | J, M / Jc, Mc (M₂) | Z | r | Δ |
|---|---|---|---|---|
| ∞ | 60, 31 / 130, 71 (101) | 0.5203 | 2.2×10⁻¹⁵ | 1.64389374512536 ± 3.41×10⁻¹⁵ |
| ∞ | 50, 27 / 90, 51 (85) | 0.6599 | 8.0×10⁻¹¹ | 1.6438937451 ± 5.95×10⁻¹¹ |
| 100000 | 50, 27 / 90, 51 (85) | 0.6610 | 7.5×10⁻¹¹ | 1.6439974951 ± 7.21×10⁻¹¹ |
| 10000 | 50, 27 / 90, 51 (85) | 0.6693 | 1.7×10⁻¹⁰ | 1.644930990 ± 3.20×10⁻¹⁰ |
| 1000 | 60, 31 / 130, 71 (101) | 0.6059 | 1.3×10⁻¹¹ | 1.6542408541 ± 5.10×10⁻¹¹ |
| 500 | 60, 31 / 110, 61 (113) | 0.6959 | 9.8×10⁻¹² | 1.66453255699 ± 4.81×10⁻¹² |
| 300 | 66, 31 / 110, 61 (121) | 0.7589 | 4.2×10⁻¹¹ | 1.6781710154 ± 1.95×10⁻¹¹ |
| 200 | 72, 33 / 130, 71 (151) | 0.8856 | 1.4×10⁻¹³ | 1.6950887524622 ± 6.48×10⁻¹⁴ |
| 175 | 76, 31 / 130, 71 (141) | 0.9476 | 3.4×10⁻¹³ | 1.702296195606 ± 3.45×10⁻¹³ |
| 150 | 84, 31 / 130, 71 (171) | 0.9575 | 8.1×10⁻¹³ | 1.711867026614 ± 4.63×10⁻¹³ |

All exit 0, and the full solver's Δ lies inside each. The runs at D 175 and 150 are reviewed in
[A_points_review.md](A_points_review.md): a second program gets the residual and 40 sample columns below the printed
bounds, and the bound of the second derivative is `nk_point.py`'s alone. They are single dimensions: nothing is
certified between them. Every D from 175 up is covered by section 7. Toward lower D the first columns next to the block
grow (0.83 at D = 200 with the settings of D = 175, then 0.91, both at J = 76, and 0.96 at D = 150 with J = 84), and Z
must stay below 1. The r column is the CSV's radius rounded up in its second digit. Controls at D = 1000, both exit 1:
`--mutate=shift` gives r = 9.2×10⁻³ and Z + Cr = 4.2×10⁶, `--mutate=inverse` Z = 1.21.

## 7. One certificate for a box of dimensions

Code: `nk_box.py`. Let [a, b] with 0 ≤ a < b be an interval of e = 1/n, e_c its middle, h half its length, and
s = (e − e_c)/h. The claim is that for **every** real e in [a, b] there is one solution within r of an explicit center
x̄(e). At a = 0 this covers every D from 2 + 1/b to ∞.

**The center and the inverse are polynomials.** F(·, e) is solved in fixed point at K Chebyshev nodes. Then
x̄(e) = Σ_{k<K} x̄_k T_k(s) and X′(e) = Σ_{k<K} X_k T_k(s) are the interpolating polynomials. They need no error bound:
x̄ and X′ are free choices, and the certificate only asks how small X′(e)F(x̄(e), e) and 1 − X′(e)F′(x̄(e), e) are. For
real e all x̄(e) are real, and they satisfy the closing condition.

**From nodes to the box.** Let f(e) take values in a Banach space, be analytic inside the ellipse with foci ±1 in s and
sum of half axes ϱ, and satisfy |f| ≤ B there. Its Chebyshev series cut after degree d misses at most ε = 2Bϱ^(−d)/(ϱ−1)
(Trefethen, *Approximation Theory and Approximation Practice*, Theorem 8.2). A polynomial of degree d < N is at most
1/cos(πd/2N) times its maximum over the zeros of T_N (Ehlich and Zeller 1964). Both hold for values in a Banach
space, by applying a functional. So

```math
\sup_{[a,b]}|f| \le \frac{\max_i|f(e_i)| + \varepsilon}{\cos(\pi d/2N)} + \varepsilon .
```

The program uses this for the columns of 1 − X′F′ with j ≤ J+1, |μ| ≤ M₂ and for ω (one bound for all of them), and for
X′F. It takes the best d and ϱ. The nodes are rounded to multiples of 2⁻³⁰, which lowers the cosine by at most dN·2⁻³⁰.

**H has poles.** H = (1−e)/(1+e(m−1)), m = 2j+2, has a pole at e = −1/(m−1), and these poles accumulate at 0. So f is
built with H̃, which equals H for j ≤ N₀ and keeps the value of j = N₀ above. N₀ must be at least the window's last
power J_c + dN: only then do the stored norms, taken over E's ball, hold for the fields with H̃ too. H̃ has no pole for
Re e > −1/(2N₀+1), and
|H̃| ≤ (1+|e|)/(1 − (2N₀+1)·max(0, −Re e)). At real e the two differ by at most 1 in modulus and only above the power
N₀. With the weight x^j the terms above N₀ are at most x^(−N₀−1) times their weighted norm. This gives a bound τ_E of
the change of E, then of every field, of the derivative, and at last τ of a column and τ_F of X′F. They are added at the
nodes and once more on the box.

**The bound B on the ellipse.** Between e_c and a point e′ of the ellipse, |T_k(s′) − T_k(0)| ≤ t_k + 1 with
t_k = (ϱ^k + ϱ^(−k))/2. So Y and ω move by at most Σ‖Y_k‖(t_k+1) and Σ|ω_k|(t_k+1), and |H̃/H − 1| ≤
m|e′−e|/((1−e)(1 + (m−1)Re e′)) for j ≤ N₀. The function `grow` bounds the change d of E by the scalar inequality

```math
d \ge \delta_H + g\,\big[\Phi_+(y+y_1, z(d), \|E\|+d, e+|e'-e|) - \Phi_+(y, z, \|E\|, e)\big]
```

with Φ₊ the majorant of Φ/H with positive coefficients, g the bound of |H̃| and δ_H the change of H on E. A solution d
with slope below 1 there is a ball that Φ maps into itself and contracts, so E is analytic in e′. The norms of all
fields follow, and with them |F′| ≤ 2 + (1+|e′|)k·Op′ and |X′| ≤ max(1, Σ‖X_k‖t_k). E, the
exponential, B and A_e are analytic for e′ in the ellipse because the program also checks that |e′| < 1 and
Re e′ > −1/(2N₀+1) there, that |ω(e′) − ω(e_c)| < ω(e_c), and that `grow` gives one ball for E. The bound of |F′| holds
the column of ω too, which is at most (1+|e′|)k²(Op_z‖Z‖ + ‖G‖)/ω, with Op_z the part of Op that acts on a change of Z.

**Columns far out.** Their bounds (section 6) contain only norms of fields, |A_e|, e and ω. At each node the norms are
raised by `grow` to hold for all real e up to halfway to the next node, with |T_k(s′) − T_k(s)| ≤ min(2, k²|s′−s|).

**The small terms, written out.** The second program's note (section 13 of [A_all_box_second.md](A_all_box_second.md))
asked for these. All norms are those of the node, raised by `grow`; t = e₁, k is the factor by which ω can lower
1/|a + iμω|, and N₀ is the power above which H̃ is frozen.

*τ.* H and H̃ lie in [0, 1] at real e and are equal up to the power N₀. A part of a series above the power N₀ has norm
at most x^(−N₀−1) times its norm with the weight x^j, for any x > 1. Write q for the contraction constant of E, d₀ for
the bound of the derivative d of E, and s₀ = max(‖c‖/ρ, k‖Z‖/ω), which bounds what a unit column adds to dZ. The changes
from H to H̃ are then, in this order:

```math
\begin{aligned}
\delta E&=\frac{x^{-N_0-1}}{1-q}\big(\|P\|_x+t\rho x\|E\|_x(\|P\|_x+\|E\|_x)\big), & \delta c&=\tfrac{\rho}{2}\|c\|\,\delta E,\quad
\delta W=\|Y\|\,\delta c,\quad \delta Z=\tfrac{k}{\rho}\,\delta W,\\
\delta G&=\|Z\|\,\delta c+\|c\|\,\delta Z, & \delta P&=e\rho\|Z\|\,\delta Z,\quad
\delta s=\max\big(\tfrac{\delta c}{\rho},\tfrac{k\,\delta Z}{\omega}\big).
\end{aligned}
```

The derivative solves d = H(Y₁h + Z₁dZ + R₁d) with dZ = B(W·Id + ch). Its change is at most

```math
\begin{aligned}
\delta d=\frac{1}{1-q}\Big[&T+t\rho\|Y\|\,\delta E+e\rho\big((1+t\rho\|E\|)\,\delta Z+t\rho\|Z\|\,\delta E\big)\big(\tfrac12\|W\|d_0+s_0\big)\\
&+\|Z_1\|\big(\tfrac12 d_0\,\delta W+\delta s\big)+t\rho\,(\delta P+2\,\delta E)\,d_0\Big].
\end{aligned}
```

T is the part of the right side above N₀. A column at a power j ≤ J+1 has the weight x^j, so T ≤
x^(−N₀+J)(‖Y₁‖ₓ + ‖Z₁‖ₓ(‖W‖ₓd₀/2 + ‖c‖ₓ/(ρx)) + ‖R₁‖ₓd₀); for the column of ω, which starts at any power, the weight is
x^(−N₀−1). Last, dK = A(G·Id + c·dZ) changes by at most

```math
\frac{\tau}{|X'A|}=\tfrac{\rho}{2}\big(\|G\|\,\delta d+d_0\,\delta G\big)+\delta c\,\big(\tfrac12\|W\|d_0+s_0\big)
+\|c\|\big(\tfrac12 d_0\,\delta W+\tfrac12\|W\|\,\delta d+\delta s\big)+\frac{k}{\omega}\,\delta G ,
```

and X′F by τ_F = |X′A|·δG. These keep the first order in the changes. The program multiplies each step by 1.01 and
refuses δE ≥ 10⁻⁶, so the products of two changes that are left out are far inside the 1%.

*X′ in float64.* At a node X′(e) = Σ X_kT_k(s) is summed in float64. The sum of K terms is off by at most
(K+2)·2⁻⁵³·Σ‖X_k‖ in the norm, and F′ has norm at most 2 + Op. The program adds 20K·2.3×10⁻¹⁶·Σ‖X_k‖·(2 + Op) to τ,
more than twenty times as much, and the same with ‖F‖ to τ_F. So the interpolation argument holds for the exact
polynomial X′(e).

*Products of the block's matrices.* A column of dK is a sum of paths. A path that goes round the equation of d at most m
times has at most 2m + 6 matrix products, each off by at most g|A||B| with g = 4(k+4)2⁻⁵³·1.01 (section 4). All bounds
are taken with moduli, so the sum of the errors is at most Op·((1+g)^(2m+6) − 1). The program adds Op·g·(2m+6) and, for
the entries of the factors, Op·10⁻¹³. With k below 10⁴ and m ≤ 12 the second order in g is below 10⁻¹⁹.

*E on its ball.* The program encloses E by the contraction constant q taken at the approximate E, raised by 2%, and gets
a radius ε. The 2% has to cover q on the whole ball. There ‖W‖ is at most e^(ρε/2)‖W‖, because c changes by the factor
e^(I·δE), and ‖Z‖ rises by at most ‖W‖(e^(ρε/2) − 1)/ρ. The largest rise at the nodes is measured by `nk_box.py margin`:
1.00039987 on the range D 299.6 to 771 (61 nodes), 1.00008032 on D 771 to 2002 (25 nodes) and 1.00003128 on D ≥ 2002 (25
nodes), against 1.02 allowed. A second bound does not run the program: [A_all_q_ball.md](A_all_q_ball.md) proves that
the rise is at most 1.02 for every ε the program accepts if ‖W‖ ≤ 3.9‖Z‖. The computed fields have ‖W‖ ≤ 0.150‖Z‖ and a
rise of at most 1.00096 (*numerical evidence* at the nodes, not enclosures at every weight). At each node it tries 32
weights and encloses E for 17 to 19 of them. The others are not used by the certificate either. The control
`--mutate=tight`, which allows a rise of 1.0, fails.

The ranges D 200 to 299.6 and 175 to 200 need no such run. The version of nk_point.py that made them (127a62bd8) bounds
the constant on the whole ball each time it encloses E, and stops if that bound is above the constant it used. The
versions that made the first three ranges did not, so there `margin` carries the claim.

*The verdict's arithmetic.* It is done in float64 without directed rounding, after Z and X′F are raised by 1 + 10⁻⁹. It
has fewer than ten operations, so its own rounding is below 10⁻¹⁴ of its largest term. The programs refuse to run under
`python -O`, which would skip the conditions they check with `assert`.

**The end.** With Z, R and the constant C of the second derivative valid for all e in the box, Lemma 2 applies at each e
with the same r.

*Run:* the box [0, 1/2000], every D from 2002 to ∞, with K = 12, 25 nodes, J 60, M 31, center 130, 71, M₂ 101
(`data/nk_box1.json`).

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.5615 | 0.7009 |
| high powers | 0.5304 | 0.5304 |
| high harmonics | 0.4965 | 0.4965 |
| X′F | 2.27×10⁻¹⁴ | 9.17×10⁻¹⁴ |

C = 3.31×10⁸, and the inequalities of Lemma 2 hold with r = 6.14×10⁻¹³. So Δ(∞) = 1.643893745125 ± 6.3×10⁻¹³ and Δ(2002)
= 1.649069145382 ± 3.0×10⁻¹³. The ± here hold the rounding of the printed digits too; the radius alone gives 2.7×10⁻¹³.
The run (exit 0) was made with nk_box.py and nk_point.py at 6efbc32e1, the version the review of this section passed.

*Comparison:* the full solver of `hp/` has 15 rows of Δ(D) with D > 2002. It shares no code with this program. The two
agree to 2.7×10⁻¹⁸ at every one (`nk_box_compare.py`, exit 0; `--mutate=shift`, which moves ω by 10⁻⁹, exits 1).

*Controls:* `--mutate=center` uses x̄(e_c) for every e, and `--mutate=inverse0` uses X′(e_c). On this box both fail
(exit 1): Z = 1278 and 19299. Only the samples at the two ends of the box were made with the wrong polynomial, the other
23 are those of the run. That is enough, because the verdict takes the largest value over the nodes.

**The next box, [1/2000, 13/10000], every D from 10026/13 = 771.2 to 2002.** K = 9, the other sizes as before
(`data/nk_box2.json`).

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.6305 | 0.8577 |
| high powers | 0.5780 | 0.5780 |
| high harmonics | 0.6061 | 0.6061 |
| X′F | 4.38×10⁻¹⁴ | 2.38×10⁻¹² |

C = 5.49×10⁸ and r = 3.35×10⁻¹¹, so Δ(10026/13) = 1.6572993860 ± 2.3×10⁻¹¹. The run (exit 0) was made with nk_point.py
at 93c1f3b11, which differs from the reviewed version only in the choice of a weight: a weight is now taken only when
the norms raised for the neighborhood of the node contract with it too. The reviewer read that change
([A_all_modes_review.md](A_all_modes_review.md)). Seven rows of the full solver and of section 6 lie in the box and
agree within their errors (`nk_box_compare.py`, exit 0; `--mutate=shift`, exit 1).

*Controls:* `--mutate=center` gives Z = 2831 and `--mutate=inverse0` Z = 41635 (both exit 1).

*One solution across the boxes* (`nk_box_join.py`): at D = 2002 the two centers are 6.3×10⁻¹⁹ apart in the norm of
section 2. The first box's ball, of radius 6.14×10⁻¹³, therefore lies in the second's, of radius 3.35×10⁻¹¹, which holds
only one zero. So it is the same zero (exit 0; `--mutate=shift`, which moves ω by 10⁻⁸, exits 1).
The solutions of both boxes therefore form one branch.

**The third box, [13/10000, 21/6250], every D from 6292/21 = 299.6 to 771.2.** K = 10, J 66, M 31, center 130, 71, M₂
121, N₀ = 240 and 61 nodes (`data/nk_box3.json`; the bounds at each node of the three boxes are in
`data/nk_box_nodes.csv`).

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.7593 | 0.8824 |
| high powers | 0.6555 | 0.6555 |
| high harmonics | 0.7877 | 0.7877 |
| X′F | 6.78×10⁻¹⁴ | 1.44×10⁻¹³ |

C = 1.94×10⁹ and r = 2.45×10⁻¹², so Δ(6292/21) = 1.678214217 ± 5×10⁻¹² and Δ(10026/13) = 1.657299386 ± 4×10⁻¹² (exit 0).
The run used nk_point.py at 93c1f3b11.

*Controls:* `--mutate=center` gives Z = 14428 and `--mutate=inverse0` Z = 199184 (both exit 1).

*One branch, and the comparison.* At D = 771.2 its center is 1.4×10⁻¹⁷ from that of the second box, whose ball is the
larger one and holds only one zero. So it is the same branch (`nk_box_join.py`, exit 0; `--mutate=shift`, exit 1).
Seventeen rows of the full solver and of section 6 lie in the box and agree within r (`nk_box_compare.py`, exit 0;
`--mutate=shift`, exit 1).

**The fourth box, [21/6250, 1/198], every D from 200 to 6292/21 = 299.6.** K = 12, J 76, M 31, center 130, 71, M₂ 131,
N₀ = 300 and 55 nodes (`data/nk_box4.json`, written from the run by `nk_box_record.py`).

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.8261 | 0.9589 |
| high powers | 0.6959 | 0.6959 |
| high harmonics | 0.9499 | 0.9499 |
| X′F | 5.54×10⁻¹⁵ | 1.46×10⁻¹⁴ |

C = 5.66×10⁹ and r = 7.11×10⁻¹³, so Δ(200) = 1.695088752462 ± 5.3×10⁻¹³ and Δ(6292/21) = 1.678214217364 ± 8.1×10⁻¹³
(exit 0). Two parts are near the limit 1: the near columns, where interpolation between the nodes adds 0.13, and the
high harmonics, largest near D = 200.3.

*Controls:* `--mutate=center` gives Z = 22773 and `--mutate=inverse0` Z = 331978 (both exit 1).

*One branch, and the comparisons.* At D = 299.6 its center is 1.4×10⁻¹⁷ from that of the third box, whose ball is the
larger one and holds only one zero. So it is the same branch (`review_box4.py join34`, exit 0; `--mutate=shift`, exit
1). On the 22 intervals of the second program that share this box from D = 240.1 up, the two enclosures meet. All
225 stored solutions between D = 200 and 299.6 lie inside, one of them the single certificate of section 6
(`nk_box_compare.py`, exit 0; `--mutate=shift`, exit 1). Four of the 55 samples were made again on another processor
(arm64), each with its own inverses, and give the same printed numbers.

**The fifth box, [1/198, 1/173], every D from 175 to 200.** K = 10, J 76, M 31, center 130, 71, M₂ 161, N₀ = 300 and 61
nodes (`data/nk_box5.json`, written from the run by `nk_box_record.py`). The review derived every bound again but the
near columns at the nodes and the ellipse bounds, whose inverses are not stored
([A_all_box5_review.md](A_all_box5_review.md)).

| part | at the nodes | on the box |
|---|---|---|
| near columns and ω | 0.9076 | 0.9626 |
| high powers | 0.7392 | 0.7392 |
| high harmonics | 0.8482 | 0.8482 |
| X′F | 8.80×10⁻¹⁵ | 1.13×10⁻¹⁴ |

C = 9.01×10⁹ and r = 6.03×10⁻¹³, so Δ(175) = 1.702296195606 ± 4.68×10⁻¹³ and Δ(200) = 1.695088752462 ± 4.72×10⁻¹³
(exit 0). The near columns now set Z. They grow toward lower D and were 0.8261 at the nodes of the fourth box.

*Controls:* `--mutate=center` gives Z = 12502 and `--mutate=inverse0` Z = 208637 (both exit 1).

*One branch, and the comparison.* At D = 200 its center is 4.1×10⁻²⁵ from that of the fourth box, whose ball is the
larger one and holds only one zero. So it is the same branch (`nk_box_join.py`, exit 0; `--mutate=shift`, exit 1). All
31 stored solutions between D = 175 and 200 and the single certificates at D = 175 and 200 lie inside
(`nk_box_compare.py`, exit 0; `--mutate=shift`, exit 1).

## 8. The second solution at D = ∞

The second echoing solution has a certificate of the same kind, at ρ = 1/36 instead of 41/1024:

| | first solution (section 5) | second solution |
|---|---|---|
| Δ = 2π/ω | 1.643893745125357514 ± 8.7×10⁻¹⁹ | 1.496022781007737 ± 5.22×10⁻¹⁶ |
| radius r of the ball that holds one zero | 1.4×10⁻¹⁸ | 2.06×10⁻¹⁶ |
| R | 3.29×10⁻¹⁹ | 3.58×10⁻¹⁷ |
| Z | 0.5185 | 0.6519 |
| \|X′A\| | 6×10⁴ | 1.25×10⁹ |

*Certified* by `nk_point.py`; settings, bounds and controls are in [A_all_second.md](A_all_second.md) section 12. With ω
moved by 10⁻⁶ or X′ multiplied by 2.1 it does not close. The two values of ω are 0.378 apart, so **the equations at D =
∞ have at least two echoing solutions with every harmonic**, each unique in its own ball. Nothing here counts the
solutions between or beyond them.

An independent review ([A_all_second_review.md](A_all_second_review.md)) reproduced the run and derived its bounds on
paper. Two limits remain:

- Z is set by the bound for the powers j > 91. The bounds for the landing of high harmonics and for the rounding of the
  matrices have a factor 10⁴ to spare, so a run that closes does not test them. For the landing the simplest possible
  bound, the largest weight of X′A for every harmonic, closes too.
- `nk_second.py`, the second program of the first solution, does not close here in float64 with blocks up to (90, 51).
  With its block in double-double (`--dd`) it closes at ρ = 1/48 on the block (100, 81, 80), Z = 0.6345, and holds the
  same zero ([A_all_second_nk.md](A_all_second_nk.md) section 8). An independent review of that path found no defect in
  its bound ([A_all_second_nk_review.md](A_all_second_nk_review.md)), and a run on x86 gives the same numbers.

Earlier runs at ρ = 31/1024 failed in the rounding, in the bound for high harmonics (1.2×10⁹) and in R
(`data/nk_certificates.csv`; logs in `I361-sprite-z2/logs` of the raw-data repository). A_all_second.md section 12 lists
the changes that closed the gap.
