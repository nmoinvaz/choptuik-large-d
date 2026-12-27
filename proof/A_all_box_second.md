# A second certificate for every real e in [0, 1/2000], with every harmonic

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-24 (issue #361).

**Status:** closes on all of [0, 1/2000] (*certified*: computer-assisted, with the trusted code of section 11). Reviewed
once, with a program of the reviewer's own: [A_all_box_second_review.md](A_all_box_second_review.md). The results are in
section 12. Section 14 carries the program on to e = 9/2500 (D ≥ 2 + 2500/9 = 279.78). It was reviewed once, with a
program of the reviewer's own: [A_all_box_low_review.md](A_all_box_low_review.md). No wrong bound; two of the 32
intervals were made again, and the J = 72 intervals were not (the program needs 11.2 GB). Section 15 carries it on to e
= 21/5000 (D = 240.095) and was reviewed once ([A_all_box_49_review.md](A_all_box_49_review.md)). Section 16 carries it
on to e = 1/198 (D = 200) and was reviewed once, with programs of the reviewer's own
([A_all_box_second_d200_review.md](A_all_box_second_d200_review.md)): no wrong bound; its three intervals were not run
again.

Sections 1 to 12 were worked out, and the verdict printed, without reading section 7 of [A_all.md](A_all.md), its
programs or their reviews; section 13 compares the two. The equations are those of section 1 there, and the starting
point is the certificate at e = 0 of [A_all_second.md](A_all_second.md).

**Statement aimed at.** For every real e in [0, 1/2000] the system of section 1 has exactly one solution (Y, ω) within
an explicit radius of an explicit center x̄(e), and it is real.

The code is [nk_box_second.py](../solver/inner_conv/nk_box_second.py).

## 1. Unknowns and map

With e = 1/(D − 2), e₁ = e/(1 − e) and T = u d/du:

```math
(2T+1+\omega\partial_\theta)Y=(1+e(2T+1))(cZ),\qquad u(2T+2+\omega\partial_\theta)Z=2T(cY),
```

```math
c=\exp\Big(\tfrac12\int_0^uE\Big),\qquad (1+e_1(2T+2))E=P+e_1uE(P-E),\qquad P=\tfrac12\big(Y^2+euZ^2\big).
```

**Space.** A sequence f = (f(p, μ)), p ≥ 0 the power of u and μ the harmonic, has the norm ‖f‖ = Σ|f(p, μ)|ρᵖ with
ρ = 5/128. It is a Banach algebra. Y lives on odd μ, and x = (Y, ω) has the norm ‖Y‖ + |ω|.

**Operators.** On the coefficient of uᵖ and harmonic μ:

- A multiplies by (1 + e(2p+1))/(2p+1+iμω).
- (Bf)(p) = 2(p+1) f(p+1)/(2p+2+iμω), and ‖Bf‖ ≤ ‖f‖/ρ for real ω.
- 𝒟 multiplies by 1/(1 + e₁(2p+2)), and ‖𝒟f‖ ≤ ‖f‖ for real e in [0, 1).
- u shifts up by one power, so ‖uf‖ = ρ‖f‖; ∫ does the same and divides by p.

**Map.** Y is the only field unknown. c, E, Z and P are functions of (Y, ω, e):

```math
c=1+\tfrac12\int(Ec),\quad Z=B(cY),\quad P=\tfrac12\big(Y^2+euZ^2\big),\quad E=\mathcal D\big[P+e_1uE(P-E)\big],
```

```math
F(Y,\omega)=\big(Y-\Phi(Y,\omega),\ Y(0,1)+Y(0,-1)\big),\qquad\Phi=A(cZ).
```

The second component fixes the time shift.

## 2. The slaved fields

Write ‖f‖_N for the part of the norm with p ≤ N. Then ‖fg‖_N ≤ ‖f‖_N‖g‖_N, ‖uf‖_N = ρ‖f‖_{N−1} and
‖Bf‖_N ≤ ‖f‖_{N+1}/ρ.

**Causality.** In the system for (c, Z, P, E), c(p) uses E below p, Z(p−1) uses c up to p, P(p) uses Z below p, and the
right side of the E equation at power p uses E below p only. So for any (Y, ω, e) with no vanishing denominator there is
exactly one formal solution, built power by power.

**Constants.** Let d ≥ ‖𝒟‖, ε ≥ |e|, ε₁ ≥ |e₁|, β ≥ ‖B‖, κ ≥ ‖𝒟/(1−e)‖, and γ ≥ sup 1/(ρ|2p+2+iμω|). For real e and ω, d
= 1, β = 1/ρ, κ = 1/(1−e), γ = 1/(2ρ). For complex arguments they are those of section 7, and those of Lemma 10 (section
16) past e = 21/5000.

**Lemma 1 (enclosure of c, E, Z).** Let c̄, Ē, Z̄ be any finite arrays, P̄ = (Y² + euZ̄²)/2, and define the defects

```math
\delta_c=\bar c-1-\tfrac12\int(\bar E\bar c),\qquad \delta_Z=u(2T+2+\omega\partial_\theta)\bar Z-2T(\bar cY),
```

```math
\delta_E=(1-e+e(2T+2))\bar E-(1-e)\bar P-eu\bar E(\bar P-\bar E).
```

Let numbers εE, εc, εZ, εP satisfy

```math
\varepsilon_c=e^{\rho(\|\bar E\|_N+\varepsilon_E)/2}\Big(\tfrac{\rho}{2}\|\bar c\|_{N+1}\varepsilon_E+\|\delta_c\|_{N+1}\Big),\qquad
\varepsilon_Z=\beta\|Y\|_{N+1}\varepsilon_c+\gamma\|\delta_Z\|_{N+1},
```

```math
\varepsilon_P=\tfrac{\varepsilon\rho}{2}\,\varepsilon_Z\,(2\|\bar Z\|_N+\varepsilon_Z),
```

```math
d\Big[\varepsilon_P+\varepsilon_1\rho\big(\varepsilon_E(\|\bar P\|_N+\varepsilon_P+\|\bar E\|_N+\varepsilon_E)
+\|\bar E\|_N(\varepsilon_P+\varepsilon_E)\big)\Big]+\kappa\|\delta_E\|_N\le\varepsilon_E .
```

Then the true fields have ‖E − Ē‖_N ≤ εE, ‖c − c̄‖_{N+1} ≤ εc, ‖Z − Z̄‖_N ≤ εZ and ‖P − P̄‖_N ≤ εP. N may be ∞.

*Proof.* Take E′ with ‖E′ − Ē‖_N ≤ εE and let c′, Z′, P′ be built from it, and G(E′) = 𝒟[P′ + e₁uE′(P′ − E′)].

- c′ − c̄ = g solves g = ½∫(E′g) + ½∫((E′ − Ē)c̄) − δ_c. The operator L g = ½∫(E′g) has ‖Lⁿ‖ ≤ (ρ‖E′‖/2)ⁿ/n!,
  because ‖Lg‖ at radius s is at most ½∫₀ˢ‖E′‖‖g‖ and both norms grow with s. So (1−L)⁻¹ costs at most e^{ρ‖E′‖/2},
  which gives ‖c′ − c̄‖ ≤ εc.
- Z′ − Z̄ = B((c′ − c̄)Y) + (B(c̄Y) − Z̄). At power p the second term is −δ_Z(p+1)/(2p+2+iμω), so its norm is at most
  γ‖δ_Z‖_{N+1}. Hence ‖Z′ − Z̄‖ ≤ εZ, and P′ − P̄ = (e/2)u(Z′ − Z̄)(Z′ + Z̄) gives ‖P′ − P̄‖ ≤ εP.
- The definition of δ_E says Ē = 𝒟[P̄ + e₁uĒ(P̄ − Ē)] + 𝒟δ_E/(1−e). So

```math
G(E')-\bar E=\mathcal D\Big[(P'-\bar P)+e_1u\big((E'-\bar E)(P'-E')+\bar E((P'-\bar P)-(E'-\bar E))\big)\Big]
-\frac{\mathcal D\,\delta_E}{1-e},
```

  and the last condition says ‖G(E′) − Ē‖_N ≤ εE.

So G maps the ball into itself. Iterate G from Ē. By causality the k-th iterate agrees with the true E below power k,
and every iterate is in the ball, so every finite part of ‖E − Ē‖_N is at most εE. ∎

## 3. A zero is a real solution

**Smoothness.** A zero in this space satisfies the equations of section 1 coefficient by coefficient, with all series
convergent for |u| ≤ ρ. It is also analytic in θ. Weight each coefficient by e^{σ|μ|}. Every bound below is built from
norms of finitely many arrays, so it is continuous in σ at σ = 0, and the strict inequalities of section 5 survive a
small σ > 0. The weight is submultiplicative and commutes with A, B, 𝒟 and ∫. A far column's weighted bound is
Σ_s Φ^abs(p, s)e^{σ|s|}, finite for p ≤ J_w; above J_w the second radius leaves room for σ below ln(ρ′/ρ) over the
largest shift. The contraction then gives a zero in the weighted space within the same radius. It is also a zero in the
unweighted ball, so by uniqueness it is the same one.

**Reality.** Let S send Y(p, μ) to the conjugate of Y(p, −μ) and ω to its conjugate. S is an isometry, F(Sx) = S F(x)
for real e, and the center is fixed by S exactly. So if x is the zero in the ball, Sx is one too, and Sx = x.

## 4. The center and the approximate inverse

Cut [0, 1/2000] into intervals [a, b] and write e = m + ht with t in [−1, 1].

- **Center.** Ȳ(t) and ω̄(t) are polynomials in t with exact dyadic coefficients, supported on p ≤ J_c, |μ| ≤ M_c,
  with S Ȳ = Ȳ and Ȳ(0,1) + Ȳ(0,−1) = 0 identically in t. Polynomials c̄(t), Ē(t), Z̄(t) on the same support approximate
  the slaved fields.
- **Block.** The unknowns (p, μ) with p ≤ J and |μ| ≤ M, and ω. P is the projection on it.
- **Approximate inverse.** A†(t) = A_B(t) ⊕ (identity off the block), with A_B(t) = Σ Aᵢtⁱ a matrix polynomial.

A†(t) has to move with t. With A† fixed at e = 0, ‖1 − A†DF‖ is about 10⁸ e at J = 24.

## 5. The test

For each t, with x = x̄(t) + v, the radii polynomial argument needs

```math
Y_0\ge\|A^\dagger F(\bar x)\|,\qquad Z\ge\|1-A^\dagger DF(\bar x)\|,\qquad
Z_2\ge\sup_{\|v\|\le r_*}\|A^\dagger\|\,\|D^2\Phi(\bar x+v)\|,
```

uniformly in t. If r ≤ r_* has Y₀ + (Z−1)r + Z₂r²/2 < 0 and Z + Z₂r < 1, then v ↦ v − A†F(x̄ + v) is a contraction of
the ball of radius r into itself. A† is injective, since Z < 1 makes A†DF(x̄) invertible and A_B is square. So F has
exactly one zero within r of x̄(t).

## 6. The defect: Y₀

Let q = sup|ω̄(t) − ω̄₀|/ω̄₀, A₀(p, μ) = 1/(2p+1+iμω̄₀) and α₀ ≥ sup over odd μ of |A(p, μ)|. Define

```math
\delta_Y=(2T+1+\bar\omega\partial_\theta)\bar Y-(1+e(2T+1))(\bar c\bar Z),
```

a polynomial in t with exact coefficients.

**Lemma 2.** F(x̄) = (A_ω δ_Y − A(cZ − c̄Z̄), 0), where A_ω multiplies by 1/(2p+1+iμω̄). Hence, with f = A₀δ_Y,

```math
\|A^\dagger F\|\le\Big\|\sum_it^iA_i\,Pf(t)\Big\|+a^\dagger\frac{q}{1-q}\|Pf\|+a^\dagger\alpha_0\,\eta_J
+\frac{\|(1-P)f\|}{1-q}+\alpha_0\,\eta_\infty,
```

where a† ≥ max(1, ‖A_B(t)‖) and η_N = (‖c̄‖_N + εc) εZ + εc‖Z̄‖_N with the errors of Lemma 1 at level N.

*Proof.* The first identity is the definition of δ_Y. A_ω = A₀ − iμ(ω̄ − ω̄₀)A_ω A₀, and |μ(ω̄ − ω̄₀)A_ω| ≤ q/(1−q).
The rows of the block use c, Z only up to power J (causality), so the low errors apply to them. ∎

The low errors matter. The truncation of the center at power J_c enters η_∞, which A† does not multiply, but not η_J.

## 7. The block columns and their neighbors: the step from single e to all of them

A column of 1 − A†DF(x̄) is applied to a unit vector h: h = e^{iμθ}uᵖ/ρᵖ, or ω. Since the identity and the time-shift
row are constant,

```math
(1-A^\dagger DF)h=\big[\chi h-A_B\,P\,DF\,h\big]+(1-P)\,D\Phi\,h,
```

with χ = 1 for h in the block and 0 outside it. P DF h is exactly P h − P DΦ h, and P DΦ h is zero for p ≥ J+2.

**The derivative.** For a direction (h, 0):

```math
dP=Yh+euZ\,dZ,\quad dE=\mathcal D\big[(1+e_1uE)\,dP+e_1u(P-2E)\,dE\big],\quad dc=\tfrac{c}{2}\int dE,
```

```math
dZ=B(dc\,Y+c\,h),\quad d\Phi=A(dc\,Z+c\,dZ).
```

It is causal too. For the direction ω, dZ gains (∂_ωB)(cY) and dΦ gains (∂_ωA)(cZ). Both are a factor
−iμ/(2p+k+iμω), k = 2 or 1, times the term itself, and |μ/(2p+k+iμω)| ≤ 1/w for real ω ≥ w. So their norms are at most
βcy/w and αcZ/w.

**Lemma 3 (column bound).** Let y, c, Z, E, P bound the norms of the fields and α ≥ ‖A‖. Put k = d(1 + ε₁ρE),
g = kερZβcρy/2 + dε₁ρ(P + 2E). If g < 1 then, for a direction h of norm η,

```math
\|dE\|\le\frac{k\eta\,(y+\varepsilon\rho Z\beta c)}{1-g},\quad\|dc\|\le\tfrac{c\rho}{2}\|dE\|,\quad
\|dZ\|\le\beta(\|dc\|\,y+c\eta),\quad\|d\Phi h\|\le\alpha(\|dc\|\,Z+c\|dZ\|).
```

For the direction ω (η = 0), add σ = βcy/w to ‖dZ‖ and αcZ/w to ‖dΦh‖; then ‖dE‖ ≤ kερZσ/(1 − g).

*Proof.* Take norms in the four equations in turn and solve the linear inequality for ‖dE‖. The formal solution is the
limit of the causal iteration, as in Lemma 1. ∎

**Lemma 3a (two sets of fields).** Let the derivative be taken once with fields f = (Y, c, Z, E, P) and once with f + Δ,
and let M(·) be the bound of Lemma 3 as a function of the five norms. Then
‖dΦ_{f+Δ}h − dΦ_f h‖ ≤ M(‖f‖ + ‖Δ‖) − M(‖f‖).

*Proof.* Unrolled by the causal iteration, dΦh is a sum of products of fields, operators and h, with P − 2E written as
two terms. M is the same sum with every factor replaced by its norm bound, so all its terms are nonnegative. For one
product, ‖Π(fᵢ+Δᵢ) − Πfᵢ‖ ≤ Π(‖fᵢ‖+‖Δᵢ‖) − Π‖fᵢ‖. ∎

**Complex t.** Take |t| ≤ r with e_r = |m| + hr and δω = Σ_{k≥1}|ω̄ₖ|rᵏ. The constants are ε = e_r, ε₁ = e_r/(1−e_r), q
= δω/ω̄₀, β = 1/(ρ(1−q)), γ = 1/(2ρ(1−q)), d = 1/(1 − ε₁(2J+4)) on the powers p ≤ J+1, κ = d/(1−e_r), α = (1/√(1+ω̄₀²) +
e_r)/(1−q) and, for the direction ω, w = ω̄₀(1−q). The norms of Ȳ, c̄, Ē, Z̄ and of the defects are bounded by Σ‖kth
coefficient‖rᵏ.

**Lemma 4 (analyticity).** If q < 1 and either ε₁(2J+4) < 1 or the disc satisfies Lemma 10 (section 16), then for every
unit h the vector g(t) = P DΦ(x̄(t), e(t)) h is analytic on |t| ≤ r, and ‖g‖ ≤ M, where M comes from Lemmas 1 and 3 with
the constants above.

*Proof.* The rows p ≤ J are a finite recursion, rational in t. Its denominators are 1 − e, 1 + e₁(2p+2) with p ≤ J+1,
2p+1+iμω̄ and 2p+2+iμω̄, none of which vanishes under the two conditions. Lemma 1 at level J+1 bounds the true fields on
the disc, and Lemma 3 the derivative. ∎

**Lemma 5 (interpolation).** Let g be analytic with values in a Banach space, ‖g‖ ≤ M on |t| ≤ r > 1, and I_p g its
interpolant at the nodes tᵢ in [−1, 1], with Lagrange basis ℓᵢ and Λ ≥ max Σ|ℓᵢ|. Then on [−1, 1]

```math
\|g-I_pg\|\le(1+\Lambda)\,\frac{Mr^{-(p+1)}}{1-1/r}.
```

*Proof.* g = Σgₖtᵏ with ‖gₖ‖ ≤ Mr^{−k}. I_p keeps the terms up to degree p, so g − I_p g = τ − I_p τ with τ the rest,
and ‖τ‖ ≤ Mr^{−(p+1)}/(1 − 1/r). ∎

M bounds the whole column ‖dΦh‖, not only its rows in the block. At J = 60 on [3/8000, 1/2000]: r = 32, r⁻⁸/(1 − 1/r) =
9.4×10⁻¹³, M = 115 (70 for the column of ω), τ = 1.08×10⁻¹⁰ and a†(1 + Λ)τ = 1.15×10⁻³.

**The computed columns.** At each node the recursion above is run in float64 on the center rounded to float64, up to
power J, over the harmonics |μ| ≤ L. The result differs from P DΦ(x̄(tᵢ))h by at most the sum δ of:

- rounding: γ_n = nU/(1−nU), U = 2⁻⁵³, times the same recursion with absolute values, where n counts the rounding
  operations along the longest path of the straight-line program;
- the slaved fields: Lemma 3a, with Δ the errors of Lemma 1 at level J+1;
- harmonics beyond L, bounded in Lemma 6.

So, with D̂ₖ the monomial coefficients of the interpolant of the computed columns, and sup over t in [−1, 1]:

```math
\big\|\chi h-A_B P\,DF\,h\big\|\le\sum_k\Big\|\chi_{k0}h-\sum_iA_i\hat D_{k-i}h\Big\|
+a^\dagger\Big[(1+\Lambda)\frac{Mr^{-(p+1)}}{1-1/r}+\Lambda\,\delta\Big],
```

plus the rounding of the matrix products, γ times Σ|Aᵢ||D̂ₖ₋ᵢ|.

**Lemma 6 (the rows off the block).** Let Φ^abs be the recursion for dΦ with every array replaced by the sum over k of
the absolute values of its t-coefficients, |1/(2p+1+iμω)| and |1/(2p+2+iμω)| taken at a number ω̲ ≤ min ω̄, e and e₁
by b and b/(1−b), 𝒟 by 1, and every difference by a sum. Then Φ^abs h dominates |dΦ(x̄(t))h| coefficient by coefficient
for all t in [−1, 1], up to the error of the slaved fields.

The recursion is run on p ≤ J_w and |μ| ≤ L. What it drops is bounded as follows.

- **Powers above J_w.** For a second radius ρ′ > ρ, Σ_{p>J_w} |(dΦh)(p)|ρᵖ ≤ (ρ/ρ′)^{J_w+1−q} C′, where h is at power q
  and C′ is the bound of Lemma 3 at radius ρ′.
- **Harmonics above L.** The kept states X solve the truncated causal system, and the lost part Δ solves the same
  linear system with the dropped terms as its source. So Δ is bounded by the linear inequalities of Lemma 3 with those
  norms as sources.

*Proof.* Every operation of the derivative is linear in the states with coefficients whose absolute values are those
used, so the bound follows by induction on the power. The two tail statements follow from ‖·‖_ρ ≤ (ρ/ρ′)^{J_w+1}‖·‖_ρ′
on powers above J_w, and from ‖h‖_ρ′ = (ρ′/ρ)^q. ∎

The other term, (1 − P) DΦh, is at most the sum of Φ^abs over the rows outside the block, plus the two tails of Lemma 6
and the slaved fields' error on all powers. A† does not multiply these.

**The columns computed this way** are those with p ≤ J+1 and |μ| ≤ ν₁, block and neighbors. The center and A_B commute
with S, so the columns at μ and −μ have equal norms, and only μ > 0 is run.

## 8. The far columns

**Lemma 7 (far powers).** Let h sit at power q ≥ J+2 with ‖h‖ = 1. Then P DΦ h = 0 and, with ρ̂ = ρ/(2(J+3)),

```math
\|D\Phi h\|\le\alpha_{\rm far}(\|dc\|\,Z+c\,\|dZ\|),\qquad\alpha_{\rm far}=\frac1{2J+3}+b,
```

where dE, dc, dZ are bounded as in Lemma 3 with cρ/2 replaced by cρ̂.

*Proof.* dE starts at power q, so ∫dE costs ρ/(q+1) ≤ ρ/(J+3). B lowers the power by one, so dΦ starts at q−1 ≥ J+1,
where |(1 + e(2p+1))/(2p+1+iμω)| ≤ 1/(2J+3) + e. ∎

The bound does not go to zero as J grows: the factor tends to e, not to 0.

**Lemma 8 (far harmonics).** Let h sit at p ≤ J+1 and harmonic ν with |ν| > ν₁. Run Φ^abs with the harmonic counted from
ν (the shift s). With m = max(1, ν₁+1−|s|), bound B into power p by 2(p+1)/(ρ|2p+2+iω̲m|) and A at power p by
(1 + b(2p+1))/|2p+1+iω̲m|, where ω̲ ≤ min ω̄. The result bounds |dΦh| at harmonic ν+s for every such ν. So

```math
\|(1-A^\dagger DF)h\|\le\sum_{p,\,s}\Phi^{abs}(p,s)+a^\dagger\sum_{p\le J,\ |s|\ge\nu_1+1-M}\Phi^{abs}(p,s).
```

*Proof.* The recursion does not see ν except through |1/(2p+1+iμω)| and |1/(2p+2+iμω)| with μ = ν+s, where |μ| ≥ m. A
row of the block has |μ| ≤ M, so it needs |s| ≥ |ν| − M. ∎

Lemmas 6 to 8 cover every column: p ≥ J+2 (Lemma 7); p ≤ J+1 and |ν| > ν₁ (Lemma 8); the rest are computed.

**The high powers in e.** The factor 1/(1 + e₁(2p+2)) does not change uniformly little with e over all p. No step in e
is taken where p is large. Sections 6 and 7 step in e only in the rows p ≤ J of the block, where Lemma 4 asks
ε₁(2J+4) < 1. Every row and column beyond the block uses |1/(1 + e₁(2p+2))| ≤ 1, which holds at every real e of the
interval.

## 9. The second derivative: Z₂

Let y₀, c₀, Z₀, E₀, P₀ bound the norms at x̄(t), uniformly in t, and ω̲ ≤ ω̄. For v = (v_Y, v_ω) with ‖v_Y‖, |v_ω| ≤ s,
let ΔE, the smallest nonnegative solution, satisfy

```math
\Delta P=y_0s+\tfrac{s^2}{2}+b\rho\big(Z_0\Delta Z+\tfrac{\Delta Z^2}{2}\big),\qquad
\Delta E=\Delta P+b_1\rho\big[\Delta E(P_0+E_0)+(E_0+\Delta E)(\Delta P+\Delta E)\big],
```

```math
\Delta Z=\frac1\rho\Big[\frac{c_0e^{\rho\Delta E/2}(y_0+s)-c_0y_0}{1-s/\underline\omega}
+\frac{c_0y_0\,s/\underline\omega}{1-s/\underline\omega}\Big],
\qquad g(s)=\frac{\alpha_0\,c_0e^{\rho\Delta E/2}\,(Z_0+\Delta Z)}{1-s/\underline\omega}.
```

Here b₁ = b/(1−b). Any ΔE with right side ≤ ΔE will do.

**Lemma 9.** For r_* < s the second derivative of Φ has norm at most 2(g(s) − g(0))/(s − r_*)² on ‖v‖ ≤ r_*.

*Proof.* Expand every field about x̄. Each increment is a power series in v whose majorant has nonnegative coefficients
and satisfies the relations above, with c(x̄+v) = c(x̄) exp(½∫ΔE). So g majorizes Φ(x̄+v) − Φ(x̄) from degree one on,
and its second derivative at r_* majorizes D²Φ there. Cauchy's estimate on the circle of radius s − r_* about r_* gives
the bound, and the terms of degree 0 and 1 do not enter g″. Each increment is a sum of k-linear maps with norm bounds
g_k, so no polarization constant enters, and k(k−1)r_*^{k−2}(s − r_*)² ≤ 2s^k for k ≥ 2 (equality at k = 2, r_* = 0). ∎

So Z₂ = a†·2(g(s) − g(0))/(s − r_*)².

## 10. The cover

Each interval writes its own record. At a shared end e the two centers are compared: if ‖x̄_left − x̄_right‖ +
r_min(left) ≤ r_max(right), both balls hold the same solution, so the solutions form one branch. The intervals are
checked to cover the whole range, [0, 1/2000] here and [0, 9/2500] in section 14, with exact rationals.

*Proof of the join.* At the shared end e* both intervals give the same map F(·, e*) in the same space, norm and gauge.
By the test of section 5 the left zero lies within r_min(left) of its center, so within r_min(left) + ‖x̄_left −
x̄_right‖ ≤ r_max(right) of the right center, where the right zero is the only one. So the two zeros are equal. The
distance is the sum over (p, μ) of the moduli of the differences of the two centers' integer arrays (the power ρᵖ is
already in them) plus |Δω|, both centers cut at the degree KDEG that the intervals used.

Δ = 2π/ω is enclosed at e = 0 and e = 1/2000 from ω̄ at the end of the interval and the radius.

## 11. What is trusted

python-flint: fmpz_poly for the exact integer convolutions, fmpq_mat for the exact inverses of the Vandermonde matrices,
arb for the final test. The defects of section 6 are exact: the center is dyadic and every product is taken in integers.
The rest is float64 through numpy and Apple Accelerate (OpenBLAS on the x86-64 Windows machine of section 16). Matrix
products carry the standard bound
|fl(MN) − MN| ≤ γ_n|M||N|, which assumes a conventional product and IEEE arithmetic. Recursions and sums of
nonnegative numbers are taken up by a factor that covers their rounding. The recursion for dΦ is linear in its states
(dE, dc, dZ, dP) and the fields are inputs, so each term of a result follows one chain of operations, and n counts the
longest chain: 4(J_w + 3) steps of at most 2L + J_w + 20. The approximate inverse needs no accuracy of
its own: its quality enters Z.

Some checks are `assert` statements, among them the symmetry of the center, so the program refuses to run under
`python -O`, which would skip them.

## 12. Results

Run from `solver/inner_conv`:

```
python3 nk_box_second.py centre --out=centre.json.gz
python3 nk_box_second.py interval 0 --centre=centre.json.gz --out=box    # likewise 1, 2, 3
python3 nk_box_second.py cover --centre=centre.json.gz --out=box
```

**Sizes.** The center has degree 11 in e on [0, 1/2000] (12 Chebyshev nodes), powers p ≤ J_c = 70 and harmonics
|μ| ≤ M_c = 111. On each interval it is shifted to t and cut at degree 7: this is x̄(t). The block is J = 60, M = 51
(n = 3173); ν₁ = 91, L = 131, J_w = 100, ρ = 5/128, ρ′ = 3/64. A_B has degree 3 in t. The columns are formed at 8
Chebyshev nodes, with a disc of radius 2×10⁻³ in e. The center takes 13 to 16 minutes on
3 threads of an Apple M3 and each interval about 5 minutes on 6, with a peak memory of 7.7 GB.

**Intervals.** Every value is rounded to the safe side.

| e | Z | Y₀ | Z₂ | r_min | r_max |
|---|---|---|---|---|---|
| [0, 1/8000] | 0.7121 | 8.05×10⁻¹³ | 1.84×10⁹ | 2.82×10⁻¹² | 1.56×10⁻¹⁰ |
| [1/8000, 1/4000] | 0.7247 | 8.07×10⁻¹³ | 2.02×10⁹ | 2.96×10⁻¹² | 1.36×10⁻¹⁰ |
| [1/4000, 3/8000] | 0.7373 | 8.08×10⁻¹³ | 2.22×10⁹ | 3.12×10⁻¹² | 1.18×10⁻¹⁰ |
| [3/8000, 1/2000] | 0.7501 | 8.09×10⁻¹³ | 2.46×10⁹ | 3.29×10⁻¹² | 1.01×10⁻¹⁰ |

The largest Z is at the block's neighbor (p, ν) = (61, 1). Y₀ is almost all α₀η_∞, the cut of the center at power J_c.
δ_Z sits entirely at powers ≥ 71, and ε_Z takes γ = 1/(2ρ), the value at power 0, where 1/(ρ(2p+2)) ≤ 0.18 would do. The
measured ‖Z − Z̄‖ is 2.5×10⁻¹⁴, against 1.9×10⁻¹² enclosed.
At the three shared ends the two centers differ by less than 3×10⁻²⁵, and the balls hold the same solution.

**Result.** For every real e in [0, 1/2000] the system of section 1 has a solution (Y, ω) with
‖Y − Ȳ‖ + |ω − ω̄| ≤ 3.29×10⁻¹², where (Ȳ, ω̄) = x̄(e) is the center of an interval that holds e. There is no other
within 1.01×10⁻¹⁰ of that center, and it is real. The enclosures at the ends are

| e | Δ = 2π/ω |
|---|---|
| 0 | 1.6438937451254 ± 1.3×10⁻¹² |
| 1/2000 | 1.6490691453820 ± 1.5×10⁻¹² |

Each ± is the radius of a rigorous enclosure, holding the rounding of the printed digits. The values are from
`Delta_a_*` of the first interval's record and `Delta_b_*` of the last; `cover` prints the same balls to fewer digits,
which makes its radii larger. At e = 0 the interval of [A_all_second.md](A_all_second.md), 1.64389374512536 ±
8.93×10⁻¹⁵, lies inside.

**What did not close.**

- A small pilot on [0, 1/20000] (J = 40, M = 31, ν₁ = 61, J_w = 80; commit 66cd35cf) gave Z = 1.43 at (41, 1).
- With the center's harmonics cut at |μ| ≤ 91 (commit 88f342b8), [3/8000, 1/2000] gave Y₀ = 2.9×10⁻¹¹, against about
  1.3×10⁻¹¹ allowed. The cut left an error in the slaved Z at low powers, which enters η_J, and A† multiplies that.
  Raising the degree in e from 9 to 11 did not change it; keeping |μ| ≤ 111 did.

**Controls.** Each must fail, and exits 1.

| control | what is broken | outcome on [3/8000, 1/2000] |
|---|---|---|
| `--mutate=e0centre` | the center of e = 0 is used on the whole interval | Z = 1.9×10⁷, Y₀ = 9.8×10⁶ |
| `--mutate=drope` | e is dropped from the Y equation of the defect | Y₀ = 26 |
| `--mutate=ainv` | this interval's approximate inverse is taken at t + 2 | Z = 1.4×10⁴ |
| `cover --mutate=gap` | an interval is left out | the cover fails: nothing covers [1/4000, 3/8000] |

**Probe.** `interval 0 --probe=12` applies the exact derivative to columns in the block, beside it and far outside,
at values of t that are not nodes. All 12 norms are below the bounds used, the largest at 0.79 of its bound. With
`--probe_mutate=noinverse`, which leaves A† out of the measured side, 5 of the 12 are above their bounds and the run
exits 1.

## 13. Against section 7 of A_all.md

Written after the verdict, from [A_all.md](A_all.md), `nk_box.py`, `nk_point.py` and their reviews as they stand at
commit bcf7dbd99 of `wip/i361-convergent`. One change was made to the program of this note after reading them: it
refuses `python -O`.

**Overlap.**

| e | here | section 7 of A_all.md |
|---|---|---|
| 0 | 1.6438937451254 ± 1.3×10⁻¹² | 1.643893745125 ± 6.3×10⁻¹³ |
| 1/2000 | 1.6490691453820 ± 1.5×10⁻¹² | 1.649069145382 ± 3.0×10⁻¹³ |

The enclosures of section 7 lie inside these at both ends. Whether the two balls hold the same solution is not checked:
the Y of their center is not in the repository.

**Shared.** An error in any of these would pass both.

- The equations of section 1.
- The method: Newton–Kantorovich with an approximate inverse that depends on e, in a weighted ℓ¹ algebra
  (ρ = 41/1024 there, 5/128 here), E eliminated as a function of (Y, ω), Cauchy's estimate for the second derivative.
- Some sizes: a center of degree 11 in e, a block with J = 60 (M = 31 there, 51 here).
- The tools: python-flint, float64 matrix products through numpy, and `conv.py` for the float starting guess of the
  center.
- The author: both were written by Claude.

No code of theirs is imported here.

**What differs across e.** There: one interval, bounds at 25 values of e and an interpolation bound on an ellipse, with
H frozen above a power and the change added back (τ). Here: four intervals, interpolation of DF in t with a bound on a
disc, and exact integer defects.

**Bounds of their programs.** I found no bound that is wrong. These are not proved by the text and the programs
together. None of them is near to changing the verdict, as far as I can judge without running their programs.

1. `nk_point.py:41`: the contraction constant q of E is taken at one E and raised by 2% for its change over the ball of
   radius ε. The change is not bounded. Finding 2 of [A_all_finite_review.md](A_all_finite_review.md) judged this
   harmless where ε/‖E‖ < 10⁻², with an `assert` that then gave ε < 10⁻³. `Exact`, added since, allows ε up to 10⁻²
   (line 118) and does not record the ε it reaches.
2. `nk_point.py:41` and `nk_box.py:108` check conditions of the proof with `assert`, and `nk_point.py:119` rejects a
   weight by catching the failure. Under `python -O` neither check runs and no weight is rejected, and nothing says so.
   A first line such as `if not __debug__: raise SystemExit` closes this.
3. `nk_box.py:83`: X′(e) at a node is evaluated in float64, so the matrix behind a node's bounds is not exactly the
   polynomial of the interpolation argument. Line 110 adds 20K·2.3×10⁻¹⁶·Σ‖X_k‖·(2 + Op) to τ, which covers the
   difference. Section 7 does not say so.
4. `nk_box.py:100–110`: section 7 gives the idea of τ, not the formulas or their factors 1.01. The box review marks
   them right in form. I did not derive them.
5. `nk_point.py:216`: the rounding of the chain of float64 products that builds the matrices is bounded by Op times
   g4·(2m + 6). Section 6 does not state this bound, and row 8 of the finite review calls it plausible, not proved.
6. `nk_box.py:135–139`: the verdict is computed in float64 without directed rounding, after Z and X′F are raised by a
   factor 1 + 10⁻⁹. With Z = 0.70 rounding cannot change it.

Points 1 and 2 are closed since 83eee7bdd (`nk_box.py margin` and the `__debug__` line). Point 5 holds for this program
too: its n is a path length (section 11).

## 14. Larger e, to e = 9/2500 (D ≥ 279.78)

The program of this note, with more options and no new bound, certifies three further ranges of e. With section 12 they
cover every real e in [0, 9/2500], so every D from 2 + 2500/9 = 279.78 up. It was run without reading `nk_box.py` or
`nk_point.py`.

**Run** from `solver/inner_conv`, with `centre.json.gz` and `box` of section 12:

```
python3 nk_box_second.py centre --amin=1/2000 --bmax=13/10000 --JC=70 --cdeg=11 --out=centre_r1.json.gz
python3 nk_box_second.py centre --amin=13/10000 --bmax=21/6250 --JC=80 --cdeg=13 --out=centre_r2b.json.gz
python3 nk_box_second.py centre --amin=21/6250 --bmax=9/2500 --JC=80 --cdeg=11 --out=centre_r3b.json.gz
python3 nk_box_second.py interval 0 --cut=7 --Jw=130 --L=151 --centre=centre_r1.json.gz --out=box_r1
python3 nk_box_second.py interval 0 --cut=17 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/1000 --pd=9 \
    --centre=centre_r2b.json.gz --out=box_r2b
python3 nk_box_second.py interval 0 --cut=4 --J=72 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/2000 --pd=9 \
    --centre=centre_r3b.json.gz --out=box_r3b
# likewise every k below --cut, then
P=centre.json.gz:box:4,centre_r1.json.gz:box_r1:7,centre_r2b.json.gz:box_r2b:17,centre_r3b.json.gz:box_r3b:4
python3 nk_box_second.py cover --parts=$P --out=cover
python3 nk_box_second_delta.py --parts=$P
```

The records, centers, logs and controls are in folder `I361-box-lower-macm3` of choptuik-large-d-raw. The rows of these
32 intervals and of section 15's are in [nk_box_second.csv](../solver/inner_conv/data/nk_box_second.csv), and section 15
gives the command that checks it.

**Changes to the program.** `centre` takes a lower end (`--amin`) and a degree (`--cdeg`), `cover` takes several ranges
(`--parts`), and the second radius, the disc and the degree of DF's interpolant are options (`--ratio`, `--rdisc`,
`--pd`). `cover` now checks the radius test again in arb from each record's Z, Y₀, Z₂ and radii, the
printout of Z names its parts, and `--probe` refuses an L below the center's harmonics. All 32 intervals were run with
one program. Its four records on [0, 1/2000] equal those of section 12 except for the program's hash, the times and
the probe's fields.

`cover` takes a record on its center's hash alone and rebuilds the center with the program's own KDEG, so a record cut
at another degree would join on the wrong polynomial. All 32 records have KDEG 7, which the reviewer's cover checks
(`nk_box_low_check.py cover --parts=$P`, exit 0; `--mutate=kdeg` moves one record to degree 8 and exits 1). The program
is not changed, since its hash is in the 32 records and in the CSV.

**Sizes.** M = 51, ν₁ = 91, ρ = 5/128, A_B of degree 3 throughout. "Disc" is the radius of the disc in e, p the degree
of DF's interpolant, deg the center's degree in e.

| e | J | J_c | deg | J_w | L | ρ′/ρ | disc | p | peak memory |
|---|---|---|---|---|---|---|---|---|---|
| [0, 1/2000] | 60 | 70 | 11 | 100 | 131 | 6/5 | 1/500 | 7 | 7.8 GB |
| [1/2000, 13/10000] | 60 | 70 | 11 | 130 | 151 | 6/5 | 1/500 | 7 | 7.4 GB |
| [13/10000, 21/6250] | 60 | 80 | 13 | 160 | 151 | 11/10 | 1/1000 | 9 | 8.4 GB |
| [21/6250, 9/2500] | 72 | 80 | 11 | 160 | 151 | 11/10 | 1/2000 | 9 | 11.2 GB |

**Results.** Z, Y₀, Z₂ and r_min are the largest of the range and r_max the smallest, rounded to the safe side.

| e | D | intervals | Z | Y₀ | Z₂ | r_min | r_max | Δ = 2π/ω at the upper e |
|---|---|---|---|---|---|---|---|---|
| [0, 1/2000] | 2002 and up | 4 | 0.7501 | 8.09×10⁻¹³ | 2.46×10⁹ | 3.29×10⁻¹² | 1.01×10⁻¹⁰ | 1.64906914538 ± 3.5×10⁻¹² |
| [1/2000, 13/10000] | 771.24 to 2002 | 7 | 0.7250 | 7.96×10⁻¹³ | 4.05×10⁹ | 2.94×10⁻¹² | 6.80×10⁻¹¹ | 1.65729938601 ± 3.6×10⁻¹² |
| [13/10000, 21/6250] | 299.62 to 771.23 | 17 | 0.9568 | 4.18×10⁻¹⁴ | 1.64×10¹⁰ | 1.27×10⁻¹² | 2.64×10⁻¹² | 1.67821421736 ± 4.1×10⁻¹² |
| [21/6250, 9/2500] | 279.78 to 299.61 | 4 | 0.8445 | 1.62×10⁻¹⁴ | 1.86×10¹⁰ | 1.05×10⁻¹³ | 8.36×10⁻¹² | 1.6806254686986 ± 5.8×10⁻¹⁴ |

Each ± is the radius of a rigorous enclosure, holding the rounding of the printed digits. The ranges of D leave no
gap: 771.23 and 771.24 are both 2 + 10000/13, and 299.61 and 299.62 both 2 + 6250/21.

At the three ends where the ranges meet, and at every end inside a range, the distance between the two centers passes
the test of section 10, so the balls hold the same solution. **So for every real e in [0, 9/2500] the system of section
1 has a real solution within r_min of the center of each interval that holds e, the only one within r_max of it, and it
is one family in e.** Inside an interval the zero is the fixed point of v ↦ v − A†F(x̄ + v), a contraction with constant
Z + Z₂r < 1 uniform in t, and the map is continuous in t (F is rational in e with nonvanishing denominators), so the
zero is continuous in t. With the joins it gives one continuous family on [0, 9/2500], through the solution of
[A_all_second.md](A_all_second.md) at e = 0. Each interval has r_min < r_max. Over all 32, r_min is at most 3.29×10⁻¹²
and r_max at least 2.64×10⁻¹², on different intervals.

**What each range needed.**

- [1/2000, 13/10000]: J_w = 130 and L = 151, chosen from probes for room. The range was not tried at section 12's
  sizes. At e = 1/1000, J_w = 130 lowers Z from 0.80 to 0.70. L = 151 matters farther out: with L = 131 the node part
  of Z at e = 1/300 was 1.69.
- [13/10000, 21/6250]: at degree 11 the top interval did not close, with Z = 0.957 and Y₀ = 1.97×10⁻¹³, about 3.5
  times what Z and Z₂ allow. Y₀ was the slaved fields' error on low modes, which fell with the interval's width, so it
  came from the center's interpolation in e. Degree 13 gives Y₀ = 4.2×10⁻¹⁴. The Newton residual at the nodes is at
  most 1.8×10⁻²⁵ in every range, so it is not the cause.
- [21/6250, 9/2500]: at J = 60 the largest Z, at (61, 1), rises to 0.957 at e = 21/6250 and would pass 1 near
  e = 0.0037. J = 72 brings it to 0.844 at e = 9/2500, but Lemma 1 does not close on a disc of radius 10⁻³, so the
  disc is halved and the intervals are 6×10⁻⁵ wide.

**Where it stops.** At e = 9/2500 no bound is near its limit: Z = 0.845, and (1 − Z)² = 0.024 against 2Z₂Y₀ = 6.0×10⁻⁴.
The range ends there because one repair was tried. The tail of Z has a slack of about 0.1: the reviewer's own program
finds the tail at 0.24 to 0.28 where this one bounds it at 0.33 to 0.41, since the program's recursion in absolute
values is a majorant. The block part has none (0.3 to 1.5%). A tighter tail is the first thing to try before a larger J.
Two things limit the next step.

- With J = 60, Z passes 1. On [123/31250, 1/250], with the disc of radius 5×10⁻⁴, Lemma 1 closes and Z = 1.041 at
  (61, 1). A straight line from 0.957 at e = 21/6250 puts Z = 1 near e = 0.0037 (D about 270).
- A larger block lowers Z but raises d = 1/(1 − e₁(2J+4)) in Lemma 1's constants on the disc, and with it the
  contraction constant q of the Lemma. At disc radius 5×10⁻⁴ and e = 0.00376, q is 0.78 for J = 60, 0.88 for J = 66 and
  1.00 for J = 72. The program tries three trial radii and gives up at a q between 0.90 and 0.95 (`contraction.py` and
  `contraction_cut8.log` in the raw folder).

Section 15 runs J = 66, first at the same disc and then on smaller discs with narrower intervals.

The run with J = 60 at e = 1/250, which exits 1:

```
python3 nk_box_second.py centre --amin=21/6250 --bmax=1/250 --JC=80 --cdeg=11 --out=centre_r3.json.gz
python3 nk_box_second.py interval 9 --cut=10 --J=60 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/2000 --pd=9 \
    --centre=centre_r3.json.gz --out=box_top_J60
```

**Controls.** Each fails and exits 1, on the last interval of the range named.

| last interval of | `--mutate=e0centre` | `--mutate=drope` | `--mutate=ainv` | `--probe_mutate=noinverse` |
|---|---|---|---|---|
| [1/2000, 13/10000] | Lemma 1 does not close | Y₀ = 81 | Z = 1.7×10⁴ | 5 of 12 above |
| [13/10000, 21/6250] | Lemma 1 does not close | Y₀ = 4.8×10² | Z = 4.2×10⁴ | 5 of 12 above |
| [21/6250, 9/2500] | Lemma 1 does not close | Y₀ = 2.8×10² | Z = 2.2×10⁴ | 5 of 12 above |

Over all 32 intervals, `cover` fails with `--mutate=gap` (an interval left out), with `--mutate=join` (a center moved)
and with `--mutate=radius` (one record's Z₂ times 10³, its verdict left as it was). The CSV's script fails with
`--mutate=stale`, `--mutate=gap` and `--check --mutate=value`.

**Probe.** `--probe=12` on the last interval of each of the three new ranges finds all 36 norms below the bounds used,
the largest at 0.87 of its bound.

**Stored values.** `nk_box_second_delta.py` finds all 45 stored rows with e in [0, 9/2500], 38 of hp/data/delta_all.csv
and 7 of data/nk_runs.csv, inside the enclosures, each widened by the row's own error. With every stored Δ multiplied by
1 + 10⁻⁸ it finds none and exits 1.

## 15. Toward D = 200: to e = 21/5000 (D = 240.1)

The same program with J = 66 certifies [9/2500, 21/5000] in seventeen intervals. With sections 12 and 14 they cover
every real e in [0, 21/5000], so every D from 2 + 5000/21 = 240.095… up. e = 1/198 (D = 200) is not reached here;
section 16 reaches it.

**Run** from `solver/inner_conv`, with `P` of section 14. The records of sections 12, 14 and 15 were made before the
program learned intervals of zero width, which changes no number at nonzero width.
The file that made them, sha256 7c2be77483b3166c…, is `old_program/nk_box_second.py` in the raw folder, and the table's
script lists it under `EARLIER`.

```
python3 nk_box_second.py centre --amin=21/6250 --bmax=1/250 --JC=80 --cdeg=11 --out=centre_r3.json.gz
python3 nk_box_second.py centre --amin=1/250 --bmax=41/10000 --JC=80 --cdeg=9 --out=centre_r4.json.gz
python3 nk_box_second.py centre --amin=41/10000 --bmax=21/5000 --JC=80 --cdeg=9 --out=centre_r5.json.gz
python3 nk_box_second.py interval 6 --cut=16 --J=66 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/2000 --pd=9 \
    --centre=centre_r3.json.gz --out=box_r4      # likewise 7, 8, 9
python3 nk_box_second.py interval 10 --cut=16 --J=66 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/4000 --pd=11 \
    --centre=centre_r3.json.gz --out=box_r4      # likewise 11 to 15
python3 nk_box_second.py interval 0 --cut=2 --J=66 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/4000 --pd=11 \
    --centre=centre_r4.json.gz --out=box_r5      # likewise 1
python3 nk_box_second.py interval 0 --cut=5 --J=66 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/8000 --pd=11 \
    --centre=centre_r5.json.gz --out=box_r6      # likewise 1 to 4
Q=$P,centre_r3.json.gz:box_r4:16,centre_r4.json.gz:box_r5:2,centre_r5.json.gz:box_r6:5
python3 nk_box_second.py cover --parts=$Q --out=cover
python3 nk_box_second_table.py --parts=$Q --out=data/nk_box_second.csv --check
python3 nk_box_second_delta.py --parts=$Q
```

The records, centers, logs and controls are in folder `I361-box-lower2-macm3` of choptuik-large-d-raw. Of the 16 cuts of
[21/6250, 1/250], intervals 6 to 15 are run: the first six lie below 9/2500, which section 14 holds.

**Sizes.** M = 51, ν₁ = 91, ρ = 5/128, J = 66, J_c = 80, J_w = 160, L = 151, ρ′/ρ = 11/10, as in the columns of
section 14.

| e | cut of the range | deg | disc | p | peak memory |
|---|---|---|---|---|---|
| [9/2500, 47/12500] | 6 to 9 of 16 on [21/6250, 1/250] | 11 | 1/2000 | 9 | 9.4 GB |
| [47/12500, 1/250] | 10 to 15 of 16 | 11 | 1/4000 | 11 | 10.5 GB |
| [1/250, 41/10000] | 0, 1 of 2 | 9 | 1/4000 | 11 | 10.5 GB |
| [41/10000, 21/5000] | 0 to 4 of 5 | 9 | 1/8000 | 11 | 10.5 GB |

The disc shrinks as e grows, so that it stays within the reach of Lemma 1 (below). DF's interpolation error grows as the
disc gets close to the interval. Its part of Z is 1×10⁻⁴ on intervals 6 to 9, 8×10⁻⁴ on 10 to 15, 0.013 on [1/250,
41/10000], where the disc is 10 half-widths, and 9×10⁻⁴ on [41/10000, 21/5000]. The Newton residual at the nodes of the
three new centers is at most 2.1×10⁻²⁵.

**Results.** As in section 14.

| e | D | intervals | Z | Y₀ | Z₂ | r_min | r_max | Δ = 2π/ω at the upper e |
|---|---|---|---|---|---|---|---|---|
| [9/2500, 1/250] | 252 to 279.78 | 10 | 0.9430 | 1.19×10⁻¹⁴ | 2.30×10¹⁰ | 2.18×10⁻¹³ | 2.48×10⁻¹² | 1.684632670448 ± 1.9×10⁻¹³ |
| [1/250, 41/10000] | 245.902 to 252 | 2 | 0.9668 | 1.26×10⁻¹⁴ | 2.43×10¹⁰ | 4.51×10⁻¹³ | 1.36×10⁻¹² | 1.685632227529 ± 5.3×10⁻¹³ |
| [41/10000, 21/5000] | 240.095 to 245.903 | 5 | 0.9663 | 1.32×10⁻¹⁴ | 2.57×10¹⁰ | 4.74×10⁻¹³ | 1.31×10⁻¹² | 1.686630891318 ± 6.8×10⁻¹³ |

The joins of section 10 pass at 9/2500, 1/250 and 41/10000, where the centers differ by at most 2.6×10⁻²⁵, and at every
end inside a range. **So for every real e in [0, 21/5000] the system of section 1 has a real solution within r_min of
the center of each interval that holds e, the only one within r_max of it, and it is one family in e** (*certified*,
with the trusted code of section 11). Over all 49 intervals r_min is at most 3.29×10⁻¹² and r_max at least 1.31×10⁻¹²,
on different intervals.

**Where it stops** (without Lemma 10; section 16 goes on). Z at the near column (67, 1) is at most 0.96671, on
[81/20000, 41/10000]. On the last interval it is 0.9663, where (1 − Z)² = 1.1×10⁻³ against 2Z₂Y₀ = 6.7×10⁻⁴. Their ratio
falls from 3.0 to 1.7 over the last five intervals, and a fit puts it at 1 near e = 0.00426, so little is left on this
setting. Two limits lie ahead, and Lemma 1 on the complex disc is the first. Its contraction constant grows with J and
with e_r, the largest e the disc reaches (the midpoint plus the disc radius). On [81/20000, 41/10000], with the radius
changed and nothing else (`diag/scan_lemma.sh` in the raw folder):

| J | Lemma 1 closes at e_r | and does not at e_r |
|---|---|---|
| 60 | 0.004551 | 0.004601 |
| 66 | 0.004338 | 0.004361 |
| 72 | not at any tried | 0.004200, the smallest tried |

- With J = 66, e_r stops near 0.0043. Past 21/5000 the discs must shrink, and the intervals with them: a disc of ten
  half-widths allows a width of about 2×10⁻⁵ at e = 0.00425 and below 10⁻⁵ at e = 0.0043. Neither was run.
- e = 1/198 = 0.00505 is out of reach for J = 60, 66 and 72, and on these trends for any other. Lemma 1 already fails at
  e_r = 0.0046 with J = 60, and a larger J lowers that. A smaller J puts Z above 1: at J = 60 and e = 1/250 it is 1.041
  (section 14). So D = 200 needs a change to the program, to the Lemma's constants on the disc or to the near columns'
  bound, and no setting of it. Section 16 makes that change: Lemma 10 gives other constants on the disc.

**Controls.** Each fails and exits 1, on the upper interval of [1/250, 41/10000].

| `--mutate=e0centre` | `--mutate=drope` | `--mutate=ainv` | `--probe_mutate=noinverse` |
|---|---|---|---|
| Lemma 1 does not close | Y₀ = 3.2×10² | Z = 2.2×10⁴ | 5 of 12 above |

Over all 49 intervals, `cover` fails with `--mutate=gap`, `join` and `radius`, and the CSV's script with
`--mutate=stale`, `--mutate=gap` and `--check --mutate=value`.

**Repeat on another machine.** The last interval, [209/50000, 21/5000], was made again on x86-64 Linux (dh610) with the
present program, sha256 a3dba206414672ad…. It closes with Z = 0.96626646267, r_min 4.73458801×10⁻¹³ and r_max
1.31580069×10⁻¹², as on the first machine. The bounds differ by at most 6.2×10⁻¹¹ of their size, as the note on machines
in AGENTS.md expects (raw `I361-box49-dh610`).

**Probe.** `--probe=12` on the same interval finds all 12 norms below the bounds used, the largest at 0.86 of its bound.

**Stored values.** `nk_box_second_delta.py` finds all 216 stored rows with e in [0, 21/5000], 209 of
hp/data/delta_all.csv and 7 of data/nk_runs.csv, inside the enclosures, each widened by the row's own error. 171 of them
lie in this section's ranges. With every stored Δ multiplied by 1 + 10⁻⁸ it finds none and exits 1.

## 16. D = 200: the constants on a disc in the right half-plane

With Lemma 10 below and two more options, the program certifies [21/5000, 1/198] in three intervals. With sections
12, 14 and 15 they cover every real e in [0, 1/198], so every D from 200 up.

### Where section 15 stopped

Section 15 has Lemma 1 failing first on the complex disc. The contraction constant of Lemma 1 is the derivative of
its chain at a zero error,

```math
q=d\Big[(1+\varepsilon_1\rho\|E\|)\,e^{\rho\|E\|/2}\,\varepsilon\rho\|Z\|\,\beta\|Y\|\,\tfrac{\rho}{2}\|c\|
+\varepsilon_1\rho(\|P\|+2\|E\|)\Big],\qquad d=\frac1{1-\varepsilon_1(2J+4)} .
```

The first term is the chain dE → dc → dZ → dP; the second is E's own right side. At e = 0.0046, the largest e of a
disc of radius 5.25×10⁻⁴ about 0.004075, the factors and the columns of the linearized map dE → dG are:

| quantity | bound, J = 60 | bound, J = 72 | measured |
|---|---|---|---|
| d, the multiplier of E's equation | 2.34 | 3.16 | 0.993 |
| e^{ρ‖E‖/2} | 2.65 | 2.65 | not in the linearized map |
| β | 25.68 | 25.68 | 25.59 |
| ‖dc‖ per ‖dE‖ | 0.0774 | 0.0774 | 0.0292 |
| ‖dZ‖ per ‖dE‖ | 24.45 | 24.45 | 3.38 |
| ‖dP‖ per ‖dE‖ | 0.357 | 0.357 | 0.0314 |
| q, the part through dZ | 0.844 | 1.140 | 0.0301 |
| q, E's own right side | 0.0639 | 0.0863 | 0.0085 |
| q | 0.908 | 1.227 | 0.0281 |
| q with d = 1 | 0.388 | 0.388 | |
| q with d = 1, without the exponential | 0.163 | 0.163 | |

(`nk_box_second_lemma1.py`, [nk_box_second_lemma1.csv](../solver/inner_conv/data/nk_box_second_lemma1.csv). The
measured values are the largest norms over unit columns at the real point e = 0.0046 of the disc, so they are lower
bounds of the sup over the disc.) The table's commands, from `solver/inner_conv`, with `centre_r5.json.gz` of
section 15:

```
python3 nk_box_second_lemma1.py node --centre=centre_r5.json.gz --e=23/5000 --J=60 --out=node.npz
python3 nk_box_second_lemma1.py table --node=node.npz --J=60,72 --mid=163/40000 --out=data/nk_box_second_lemma1.csv
```

Two factors carry the growth with J and e: d, which is above 2 and grows with J,
and e^{ρ‖E‖/2}, about 2.7. The measured multiplier of E's equation never exceeds 1.

### Lemma 10: the multiplier on the disc

**Lemma 10.** Let 0 ≤ R ≤ m, m + R < 1 and |e − m| ≤ R. Then for every integer p ≥ 0

```math
\Big|\frac{1}{1+e_1(2p+2)}\Big|\le 1,\qquad\Big|\frac{1}{(1-e)(1+e_1(2p+2))}\Big|\le 1 .
```

*Proof.* e₁ = e/(1 − e), so 1 + e₁(2p+2) = (1 + (2p+1)e)/(1 − e). The disc lies in Re e ≥ m − R ≥ 0, so
|1 + (2p+1)e| ≥ Re(1 + (2p+1)e) ≥ 1. The second quantity is 1/|1 + (2p+1)e|, which is at most 1. The first is
|1 − e|/|1 + (2p+1)e|, and |1 − e| ≤ (1 − m) + |e − m| ≤ 1 − m + R ≤ 1. ∎

So on such a disc d = 1 and κ = 1 in Lemmas 1, 3 and 4, at every power, in place of d = 1/(1 − ε₁(2J+4)) and
κ = d/(1 − e_r) of section 7. Lemma 4's condition ε₁(2J+4) < 1 is not needed: the denominators 1 + e₁(2p+2) do not
vanish. The other constants of section 7 stand, with e_r = m + R: ε = e_r and ε₁ = e_r/(1 − e_r) ≥ |e|/|1 − e|. Now J
does not enter the contraction constant at all, except through the norms of the fields up to power J + 1.

The disc of section 7 was taken as a bound on |e| alone, which allows the pole at e₁ = −1/(2p+2). That pole lies on the
negative axis, and a disc about m with R ≤ m stays in Re e ≥ 0.

### The program

[nk_box_second_wide.py](../solver/inner_conv/nk_box_second_wide.py) imports the program of sections 12 to 15 and
changes four things.

- On the disc it takes Lemma 10's constants. It refuses a disc with R > m, m + R ≥ 1 or R ≤ h.
- It forms the near columns in groups of harmonics, so that the arrays of one group only are held at a time. Each
  column's bound is that of section 7: the block of A† comes from the group with |ν| ≤ M, and the rounding term
  γ_{2n+20} is per column.
- The degree of the center over one interval is an option (`--kdeg`, default 7). No bound changes: the center is any
  polynomial, and its defect is computed. `cover` and `nk_box_second_delta.py` rebuild each center at the degree its
  record names.
- The degree of A_B in t is an option too (`--pa`, default 3).

It also checks that Lemma 9's Cauchy radii stay below ω̲ − r_* (finding 2 of the review of section 15). Its `cover`
takes the records of the earlier program by their hash. The earlier file is unchanged.

**The degree of the center.** The new intervals are 2.8×10⁻⁴ wide, against at most 7×10⁻⁵ in section 15. Part of Y₀'s
low-mode part comes from the first degree the center drops: with degree 7 it is 2.5×10⁻¹³ at half-width 7.1×10⁻⁵.
With degree 10 it is 5.3×10⁻¹⁴ at half-widths 8.5×10⁻⁵ and 1.06×10⁻⁴ alike, so the cut no longer shows (`lowdiag.py`
and `lowdiag10.py`, with their logs, in the raw folder). The new intervals take `--kdeg=10`.

**The degree of the inverse.** The first interval tried on this range, [11237/2475000, 1943/412500] with J = 74 and
A_B of degree 3, does not close: Z = 1.126 at the block column (22, 1), while the columns beside the block are at
0.915. On a block of J = 40 the largest column of χ − A_B P DF over 17 points of t is:

| half-width of the interval | A_B of degree 3 | degree 5 | degree 7 |
|---|---|---|---|
| 8.5×10⁻⁵ | 7.9×10⁻² | 2.2×10⁻⁶ | 7.9×10⁻⁸ |
| 1.7×10⁻⁴ | 1.2 | 1.4×10⁻⁴ | 7.9×10⁻⁸ |

(`patest.py` and its log in the raw folder). So the new intervals take `--pa=7`, which makes A_B the interpolant at 8
nodes; Lemma 3 holds for any matrix polynomial.

**Run** from `solver/inner_conv`, with `Q` of section 15:

```
python3 nk_box_second.py centre --amin=21/5000 --bmax=1/198 --JC=100 --cdeg=11 --L=151 --out=centre_hi.json.gz
W="--cut=3 --L=151 --ratio=11/10 --rdisc=1/250 --pd=8 --kdeg=10 --pa=7 --centre=centre_hi.json.gz --out=box3"
python3 nk_box_second_wide.py interval 0 $W --J=72 --Jw=176 --group=5
python3 nk_box_second_wide.py interval 1 $W --J=76 --Jw=182
python3 nk_box_second_wide.py interval 2 $W --J=80 --Jw=186
R=$Q,centre_hi.json.gz:box3:3
python3 nk_box_second_wide.py cover --parts=$R --out=cover
python3 nk_box_second_table.py --parts=centre_hi.json.gz:box3:3 --start=21/5000 --out=data/nk_box_second_wide.csv --check
python3 nk_box_second_delta.py --parts=$R
```

The records, center, logs and controls are in folder `I361-361d200` of choptuik-large-d-raw. The rows of the three
intervals are in [nk_box_second_wide.csv](../solver/inner_conv/data/nk_box_second_wide.csv).

**Sizes.** M = 51, ν₁ = 91, ρ = 5/128, ρ′/ρ = 11/10, J_c = 100, L = 151, A_B of degree 7, DF's interpolant of degree
8, center of degree 10 in e, disc of radius 1/250.

| e | D | J | J_w | peak memory |
|---|---|---|---|---|
| [21/5000, 3329/742500] | 225.04 to 240.095 | 72 | 176 | 4.3 GB |
| [3329/742500, 7079/1485000] | 211.78 to 225.04 | 76 | 182 | 4.7 GB |
| [7079/1485000, 1/198] | 200 to 211.78 | 80 | 186 | 5.2 GB |

J grows with e to hold the columns beside the block below 1.

**Results.** As in section 14.

| e | D | intervals | Z | Y₀ | Z₂ | r_min | r_max | Δ = 2π/ω at the upper e |
|---|---|---|---|---|---|---|---|---|
| [21/5000, 1/198] | 200 to 240.095 | 3 | 0.9153 | 5.78×10⁻¹⁴ | 4.13×10¹⁰ | 6.46×10⁻¹³ | 2.48×10⁻¹² | 1.695088752462 ± 5.0×10⁻¹³ |

The join of section 10 passes at 21/5000, where the centers of section 15 and of this section differ by 1.1×10⁻¹⁸,
and at the two ends between the three intervals. `cover` over all 52 intervals finds one unbroken range [0, 1/198].
**So for every real e in [0, 1/198], that is every real D ≥ 200, the system of section 1 has a real solution within
r_min of the center of each interval that holds e, the only one within r_max of it, and it is one family in e**
(*certified*, with the trusted code of section 11 and Lemma 10; reviewed). Over all 52 intervals r_min is at most
3.29×10⁻¹² and r_max at least 1.31×10⁻¹².

**What limits each part.** Z is from a column beside the block, at (J+1, 1), on all three intervals; the block columns
are at most 0.23. Y₀ is the slaved fields' error on low modes. On the top interval (1 − Z)² = 0.0105 against
2Z₂Y₀ = 4.8×10⁻³. Each interval took 73 to 122 minutes of wall time
on a shared x86-64 laptop, the longest with 35 minutes of waiting for memory.

**Past D = 200.** The center ends at e = 1/198. Lemma 10 removes the disc's limit on J, but Lemma 1 at the second radius
is close to its own: at e = 0.005 its contraction constant is 0.89 at ρ′ = 11ρ/10 (0.42 at ρ), and it does not close at
ρ′ = 23ρ/20 (`preview.py` and `preview3_k5.log` in the raw folder). A larger e needs ρ′ nearer ρ, or the exponential of
Lemma 1 treated exactly.

**Three of the 49 intervals again.** With the changed program:

| interval | from | settings changed | Z (before) | Y₀ (before) |
|---|---|---|---|---|
| [13/10000, 151/106250] | section 14 | none | 0.7439 (0.7442) | 2.74×10⁻¹⁴ (2.74×10⁻¹⁴) |
| [209/50000, 21/5000] | section 15 | none | 0.9657 (0.9663) | 1.31×10⁻¹⁴ (1.31×10⁻¹⁴) |
| [83/70000, 13/10000] | section 14 | disc 6/5000 for 1/500, p 8 for 7 | 0.7256 (0.7250) | 7.89×10⁻¹³ (7.89×10⁻¹³) |

All three close. In the first two, the constants that hold d and Z's interpolation part fall; the other parts of Z and
Y₀ agree to 10⁻⁸ of their size. The third takes
a smaller disc because Lemma 10 needs R ≤ m, and one more node for it. Its probe finds all 12 norms below the bounds
used.

```
python3 nk_box_second_wide.py interval 0 --cut=17 --Jw=160 --L=151 --rdisc=1/1000 --pd=9 --centre=centre_r2b.json.gz \
    --out=wide_r2b
python3 nk_box_second_wide.py interval 4 --cut=5 --J=66 --Jw=160 --L=151 --rdisc=1/8000 --pd=11 \
    --centre=centre_r5.json.gz --out=wide_r6
python3 nk_box_second_wide.py interval 6 --cut=7 --Jw=130 --L=151 --ratio=6/5 --rdisc=6/5000 --pd=8 \
    --centre=centre_r1.json.gz --out=wide_r1 --probe=12
```

**Controls.** Each fails and exits 1. The first six are on [83/70000, 13/10000], the third interval above.

| control | result |
|---|---|
| `--mutate=e0centre` | Lemma 1 does not close |
| `--mutate=drope` | Y₀ = 81 |
| `--mutate=ainv` | Z = 1.7×10⁴ |
| `--probe=12 --probe_mutate=noinverse` | 5 of 12 above |
| `--mutate=disc`, a disc with R > m | refused, by Lemma 10's condition |
| `--rdisc=1/100000`, a disc inside the interval | refused |
| `cover`, `--mutate=gap`, `join`, `radius`, `code` | not covered |
| the table's script, `--mutate=stale`, `gap`, `--check --mutate=value` | exit 1 |
| `nk_box_second_delta.py --mutate=shift` | 0 of 268 rows inside |
| `nk_box_second_lemma1.py table --mutate=low` | 4 measured values above their bounds |
| `nk_box_second_lemma1.py disc --records=box3,... --mutate=left`, the disc moved across Re e = 0 | multiplier above 1 on 5 of 6 discs |

Unmutated, `disc` finds no multiplier above 1 on the six discs of the new and repeated intervals.

**Stored values and the first program.** `nk_box_second_delta.py` finds all 268 stored rows with e in [0, 1/198] inside
the enclosures, 52 of them above e = 21/5000, among them the single-D certificate at D = 200. The first program's boxes
are checked against the same stored rows by `nk_box_compare.py data/nk_box4.json` (225 rows, none outside; likewise
`nk_box1` to `nk_box3`). The two certificates are not compared with each other directly.
