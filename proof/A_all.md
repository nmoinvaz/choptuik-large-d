# The echoing solution at D = ∞ with every harmonic (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. **Not reviewed: no independent review and no second
implementation has been finished, so nothing here is *certified* yet.** Status words as in [AGENTS.md](../AGENTS.md).
Code: `solver/inner_conv/nk_cert.py` (the bounds), `form_check.py` (section 1), `conv.py` (the start). The method and the
variables: [notes/CONVERGENT_SERIES.md](../notes/CONVERGENT_SERIES.md).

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
half period. *Proof.* Comparing coefficients, Y = A(cZ) is the first equation and Z = B(cY) the second. The last
component of F only fixes the origin of θ. ∎

## 3. The contraction

Let the *block* be the coefficients with j ≤ J and |μ| ≤ M. Let X′ be a matrix on the block and ω, and the identity on
all other coefficients. Let x₀ = (Ȳ, ω̄) be real with finitely many coefficients, j ≤ J_c and |μ| ≤ M_c, where J_c ≥ J
and M_c ≥ M: the center may reach beyond the block. Suppose

- |X′F(x₀)| ≤ R,
- |(1 − X′F′(x₀))h| ≤ Z|h| for all h,
- |X′F″(x)(h, h)| ≤ C|h|² for all |x − x₀| ≤ r.

**Lemma 2.** If R + (Z−1)r + Cr²/2 < 0 and Z + Cr < 1, then F has exactly one zero with |x − x₀| ≤ r, and it is real when
X′ commutes with the reflection (Y_{j,μ}, ω) → (conj Y_{j,−μ}, conj ω).
*Proof.* G(x) = x − X′F(x) maps the ball into itself and contracts it by Z + Cr, so it has one fixed point there. Since
|1 − X′F′(x₀)| < 1, X′F′(x₀) is invertible, so X′ is onto. X′ is a finite matrix plus the identity, so it is then
invertible, and fixed points are zeros of F. F commutes with the reflection and the ball is symmetric, so the reflected
zero is the same zero. ∎

The norm |x| is a sum over coefficients, so Z is the largest |(1 − X′F′(x₀))e| over the unit vectors e (each coefficient
(j, μ) scaled by ρ^{−j}, and ω). By the reflection only μ > 0 is needed. For e = e_{j,μ}, with I_e = ½∫₀^u Ȳe,

```math
F'(x_0)e = e - K e, \qquad K e = A\big(cI_e Z + c\,B(cI_e\,\bar Y + c\,e)\big).
```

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

**High powers: j ≥ J+2, every μ.** K e has no power below j − 1 ≥ J+1, so X′ acts as the identity, and

```math
\|Ke\| \le \frac{\|c\|^2}{\rho(2J+3)} + \frac{\rho}{2}\,\frac{\|\bar Y\|}{J+3}\,\frac{\|c\|\|W\|/\rho + \|cZ\|}{2J+5}.
```

**High harmonics: j ≤ J+1, |μ| > M₂.** Take any s. For the parts whose middle and last harmonics both differ from μ by at
most s, both are at least a/ω̄ in size, a = (M₂+2−s)ω̄. There A and B together give at most
2(j+1)/(|2j+1+ia||2j+2+ia|) ≤ (t+1)/(t²+a²) ≤ 1/(2a) + 1/a², with t = 2j+1. The part cI_eZ has A alone, at most 1/a. The
other parts move by more than s at the middle or at the end and are bounded by the tails above, without any gain. What
lands in the block moves by more than M₂+1−M and gets the weight |X′|.

**The column of ω.** F_ω = iμA²(cZ) + A(c·iμZ/(2j+2+iμω̄)), computed as fields.

**Second derivative.** Put g(t) = ‖c‖² e^{ρ(‖Ȳ‖t + t²/2)}(‖Ȳ‖ + t) and h(s) = (1 − s/ω̄)^{−2}. The power series of
A(cB(cY)) around x₀ in (δY, δω) is majorized by |X′A|·(1/ρ)·h(|δω|)·g(‖δY‖), because ‖c(Ȳ+δ)‖ ≤ ‖c‖e^{ρ(2‖Ȳ‖t+t²)/4} and
|iμA|, |iμ/(2j+2+iμω̄)| ≤ 1/ω̄. Its coefficients are positive, so its second derivatives at (r, r) bound those on the ball,
and C is the largest of g″h, g′h′ and gh″ times |X′A|/ρ.

## 4. What is computed, and how

Fields (Ȳ, c, W, Z, cZ) are polynomials of python-flint balls at 160 bits, scaled by ρ^j, each with a number that bounds
the norm of everything left out (powers above N, harmonics above L, the tail of the exponential). The exponential is a
Taylor polynomial of exp(q/2⁵) of degree 19 followed by five squarings. The center is found by Newton steps x ← x − X′F(x),
which are plain iteration beyond the block. The matrices are float64.
The rounding of each product AB with inner size k is bounded by 4(k+4)2^{−53}|A||B|, carried through the weights of X′.
The distance between a field's ball and its float64 value is added through ‖X′‖.

Trusted: python-flint/FLINT, numpy's products (IEEE float64 and any summation order), and this file's lemmas.

## 5. The runs

In `solver/inner_conv/`, 1 to 4 minutes each with 5 or 6 threads. START is a state of `conv.py` with 21 harmonics and 46
powers, or a center saved by `--save=`.

    nk_cert.py START 80 45 --M2=105 --d1=16 --rho=37/1024
    nk_cert.py CENTER.json 50 27 --M2=85 --rho=41/1024 --Jc=90 --Mc=51 --goal=1e-14
    nk_cert.py CENTER.json 60 31 --M2=89 --rho=46/1024 --Jc=90 --Mc=51 --goal=1e-14

| ρ | block J, M | center J_c, M_c | R | Z | C | r | Δ |
|---|---|---|---|---|---|---|---|
| 37/1024 | 80, 45 | 80, 45 | 7.94×10⁻¹² | 0.3800 | 6.55×10⁷ | 2.56×10⁻¹¹ | 1.6438937451 ± 3.7×10⁻¹¹ |
| 41/1024 | 50, 27 | 90, 51 | 1.18×10⁻¹¹ | 0.6580 | 1.86×10⁷ | 6.90×10⁻¹¹ | 1.6438937451 ± 5.6×10⁻¹¹ |
| 46/1024 | 60, 31 | 90, 51 | 1.03×10⁻⁹ | 0.7390 | 8.76×10⁶ | 7.88×10⁻⁹ | 1.64389375 ± 8.3×10⁻⁹ |

All exit 0. ± is the radius of the ball in which the zero is the only one. The stored Δ at D = ∞ from 20 full solves,
1.64389374512536, lies inside each.

Controls, all exit 1: `--mutate=square` (1/8 for the 1/4 in c), `--mutate=shift` (the center's ω moved by 10⁻⁶),
`--mutate=inverse` (X′ times 2.1; any X′ that keeps Z below 1 is allowed, so a factor 1.7 still closes).
