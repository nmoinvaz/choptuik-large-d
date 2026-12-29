# FRONT_SLOPE: the first slope of the front growth rate, from the solution at D = ∞ (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Review:
[FRONT_SLOPE_review.md](FRONT_SLOPE_review.md), whose changes are in this text. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/newmath/front_slope.py`, table `solver/newmath/front_slope.csv`. Notation of
`solver/inner_conv/mode_finite.py` and [A_all.md](A_all.md): n = D − 2, e = 1/n, e₁ = e/(1 − e), u = ξ², T = u∂_u, Y, Z,
E, c functions of (u, θ), ω∂_θ the derivative along the echo, A the operator of the modes, A x = −λ x on x = (y, z).

**Verdict.**

- **The formula is correct.** a₁ = −⟨ψ, R⟩/⟨ψ, b⟩ with b = (Y_u, Z_u), ψ the left null vector of A + 2 at e =
  0, and R built from the two terms c e (2Z_u + EZ) and e (Z²/2 − 2E_u) is the first slope of the mode that starts at λ
  = 2. The code needs no fix. Why the relabeling of time and the first correction of the background do not appear is
  shown in 1.4 and 1.5: both drop out, and both are *proved* below.
- **The identity** (the shifted fields leave the residual h e^{2τ} (e r₁, 0, ρ_E, 0) in the four equations, with ρ_E
  exact in e) is *checked symbolically*, and so is the relabeling identity (section 1).
- **The theorem** (section 2) is *proved* from two hypotheses, a branch X_e and a simple mode. For solution 1 both are
  *certified*: it needs no unproved hypothesis. For solution 2 the branch is *certified*, the simplicity of the mode is
  *numerical evidence*, and the statement covers the modes that are analytic at the center (section 2). Solution 3 needs
  a branch that is not established, and its simplicity is *numerical evidence*.
- **The consequence** is γ = 1/2 − a₁/(4n) + O(1/n²) for solution 1 (*proved* with the theorem; the constant of the
  O(1/n²) is not evaluated), with a₁ = 3.03245216758… (*numerical evidence*, the digits).
- **Certified digits** (section 4): a₁ ∈ [2.5432, 3.5217] for solution 1 (*certified* by `front_slope_cert.py`; the
  code has had one review and has no second implementation), hence a₁ > 0 and γ < 1/2 for all large D. Its center is the
  stored value 3.032452167583 of the fit to 2×10⁻¹³; the half-width 0.49 is the rigorous bound, not the accuracy of the
  center.
- **The lemma on symmetries** (section 5) is *proved*, with its hypotheses. The point symmetries of the equations are
  *checked symbolically* to be d_s, d_φ, s d_s + ½ c d_c and the relabelings f(t) d_t − f′(t) c d_c.

## 0. What was known

- At D = ∞ every echoing solution has the growth rate λ = 2, from the exact shift of s = r²/(2n)
  ([A_all_modes_shift.md](A_all_modes_shift.md), "The three known rates"; [GAMMA.md](../GAMMA.md) sections 3 to 5).
  [GAMMA.md](../GAMMA.md) credits Rozali and Way (arXiv:1807.10283) for the leading-order system, its parabolic form and
  the value γ = 1/2. I did not reread their paper.
- The fits to the finite-D solves give λ = 2 + 3.0324521676/n + … for solution 1 (`hp/data/gamma_form_s_fit.csv`), and
  [GAMMA.md](../GAMMA.md) section 6 asks for λ₁ "without truncation". [A_all_modes_n1.md](A_all_modes_n1.md) section 7
  found λ′(0) = 3.0324521615 by finite differences of the operator K_e along the zeros of the states.
  [FIRST_ORDER.md](../notes/FIRST_ORDER.md) has the truncated models, 7.76, 3.080 and 3.023.
- First-order perturbation of a simple eigenvalue by its left and right vectors is textbook (Kato, *Perturbation Theory
  for Linear Operators*, II.2 *(unverified)*). The residual form used in section 2 is the same argument with an
  approximate right vector.
- The variation of a point symmetry into a mode of the linearization is classical (Olver, *Applications of Lie Groups to
  Differential Equations*, 5.1 *(unverified)*). I did not look for prior use of the shift for the 1/n term of an echoing
  solution.

## 1. The identity

### 1.1 The equations

For every n ([conv_v.py](../solver/inner_conv/conv_v.py) docstring, [A_all.md](A_all.md) section 1; the two agree, and
`mode_finite.py check` compares the operator of the modes with conv_v's exact Jacobian at D = ∞ and D = 50 to 4×10⁻¹⁶,
exit 0):

```math
(1+2T+\partial_\tau)Y = c\,W,\quad W = Z + e\,[(1+2T)Z + uEZ],\qquad (2+2T+\partial_\tau)Z = c\,B,\quad B = 2Y_u + EY,
```
```math
E + 2e_1(1+T)E = \tfrac12 Q + e_1uE(\tfrac12 Q - E),\quad Q = Y^2 + e\,uZ^2,\qquad 2c_u = cE,\quad c(\tau,0) = 1 .
```

The echo is ∂_τ = ω∂_θ on the background and ∂_τ → ω∂_θ + λ on a perturbation e^{λτ}(y, z, ε, γ) of (Y, Z, E, c). The
gauge c(τ, 0) = 1 gives γ(0) = 0. [mode_finite.py](../solver/inner_conv/mode_finite.py)'s equations for y, z, ε, γ are
the linearization of these (its ε equation is the derivative of the E equation: (1 + 2e₁(1 + T))ε − e₁u(Q/2 − 2E)ε = (1
+ e₁uE)(Yy + e uZz)). With 2c_u = cE one has cW = (1 + e(1 + 2T))(cZ) and B = 2(cY)_u/c, which is the divergence form of
A_all.md.

### 1.2 The shift (*checked symbolically*)

**Proposition 1.** Let (Y, Z, E, c)(τ, u) solve the four equations at e, and h a constant. Put
(Ỹ, Z̃, Ẽ, c̃)(τ, u) = (Y, Z, E, c)(τ, u + h e^{2τ}). Then the residual of the four equations (left minus right side) is

```math
h\,e^{2\tau}\big(e\,r_1,\ 0,\ \rho_E,\ 0\big) + O(h^2),\qquad r_1 = c\,(2Z_u + EZ),
```
```math
\rho_E = -2e_1E_u + \tfrac{e}{2}Z^2 + e_1E(\tfrac12 Q - E) + \tfrac12 e_1 e\,uEZ^2 ,\qquad \rho_E = e\,r_E + O(e^2),\quad r_E = \tfrac12 Z^2 - 2E_u .
```

The formula for ρ_E is exact in e. *Proof.* Each equation is shift invariant except through (i) the explicit u of 2uY_u,
of e[(1 + 2T)Z + uEZ], of 2e₁uE_u, of e uZ² and of e₁uE(Q/2 − E), and (ii) the factor e^{2τ} that the time derivative of
Ỹ = Y(u + h e^{2τ}) brings, which cancels the explicit u of 2uY_u. Moving u = u′ − h e^{2τ} out of each explicit u gives
the four terms. `front_slope.py check STATE` differentiates the four residuals in h with sympy, with Y, Z, E, c
undefined functions, and compares with e^{2τ}(∂_uF_i + residual). It prints four lines `[ok] shift identity`. ∎

So at e = 0 the shift is an exact symmetry, with weight 2 (section 5). At e > 0 only r₁ and r_E break it, and nothing
else: the Z equation, the c equation and the explicit-u-free parts are exact. The residual is O(e) because r₁ comes with
e and ρ_E = O(e).

### 1.3 The relabeling of time (*checked symbolically*)

The four equations without the gauge c(τ, 0) = 1 are covariant under T → T(1 + η(τ)) of the time T = e^{−τ} (a
relabeling of the coordinate t at fixed r; section 5 lists it as the point symmetry f(t) d_t − f′(t) c d_c).

**Proposition 2.** For any function η(τ), the variation

```math
\delta Y = -\eta\,(1+2T+\partial_\tau)Y,\quad \delta Z = -\eta\,(2+2T+\partial_\tau)Z,\quad \delta E = -\eta\,(2+2T+\partial_\tau)E,
\quad \delta c = -\eta\,(2T+\partial_\tau)c + c\,(\eta - \eta_\tau)
```

solves the linearized equations, for every e. Its gauge value is δc(τ, 0) = η − η_τ. *Proof.* From Ỹ(τ̃, ξ̃) = Y(τ, ξ),
ξ = ξ̃/(1 + η), τ = τ̃ − ln(1 + η), and c̃ = c · dT/dT̃ = c (1 + η − η_τ). `front_slope.py check STATE` linearizes the
four equations in this direction with η an undefined function and reduces modulo the equations (the rules Y_τ, Z_τ, E_u,
c_u and their derivatives): four lines `[ok] relabeling identity`. ∎

For a mode, η = e^{λτ}η̂(θ), η̂ with even harmonics. In the variables x = (y, z) of A the variation is x_ε = −η̂ x_time,
with the time vector x_time = (cW, cB) = ((1 + 2T + ω∂_θ)Y, (2 + 2T + ω∂_θ)Z), which is the mode λ = 1 (the shift of t).

### 1.4 The operator, the residual and the relabeling

A perturbation ξ = (y, z, ε, γ) has the residual Θ = Θ(ξ) in the four equations. The operator A eliminates ε from the E
equation and γ from the c equation with γ(0) = 0, so that for x = (y, z) and ε_x, γ_x so defined, (λ + A)x is the
residual of the y and z equations. If ξ has γ(0) = k instead, γ − γ_x = k c solves the homogeneous c equation 2γ_u = γE,
and

```math
(\lambda + A)\,x = \Theta_{y,z} + k\,x_{\rm time} \qquad(\text{for } \Theta_E = \Theta_c = 0),
```

because γ enters the y and z equations as −γW and −γB, and cW, cB are the two entries of x_time. (*proved* by
substitution; checked numerically below.) Three consequences.

**(a) The relabeled modes are eigenvectors of A.** For η̂ any even function, ξ_ε with η = e^{λτ}η̂ is an exact solution
with k = (1 − λ − ω∂_θ)η̂. So (λ + A)(−η̂x_time) = (1 − λ − ω∂_θ)η̂ x_time, i.e.

```math
A\,(\hat\eta\,x_{\rm time}) = (\omega\partial_\theta\hat\eta - \hat\eta)\,x_{\rm time}\qquad(\text{every } e),
```

independent of λ, as it must be. For η̂ = e^{2imθ}: x = e^{2imθ}x_time is an eigenvector of A at −(1 − 2imω), the mode λ
= 1 or its copy λ + 2imω. (*proved* from Proposition 2.) On the block, `front_slope.py check` finds |(A − (2imω −
1))v|/|v| of 2×10⁻² to 10⁻¹ at J 30, M 9, the truncation of the last row, and it is smaller on the larger blocks
(*numerical evidence*).

**(b) ψ annihilates them.** Let ψ be a left null vector of A + 2. Then (A + 2)v = (1 + 2imω)v for v = e^{2imθ}x_time,
and 1 + 2imω ≠ 0, so ψ†v = 0. Every even η̂ is a sum of the e^{2imθ}, so ψ†(η̂ x_time) = 0 (*proved*). Numerically
|ψ†v|/|v| = 1.6×10⁻¹¹, which is 7×10⁻¹⁰ of |ψ†b|/|b| = 2×10⁻² (block J 44, M 13, solution 1; *numerical
evidence*).

**(c) The shift vector.** Let x_s = (Y_u, Z_u) at the background of e. By Proposition 1 it solves the linearized
equations at λ = 2 with residual e (r₁, 0, r_E, 0) e^{2τ}, but its c-component is c_u = cE/2, so γ(0) = k_s = E(0)/2 ≠
0. Gauge: add x_ε = −η̂x_time with (1 + ω∂_θ)η̂ = k_s (even harmonics 2m: 1 + 2imω ≠ 0, so η̂ exists and is bounded).
The sum

```math
x_0(e) = x_s - \hat\eta\,x_{\rm time}
```

has γ(0) = 0 and is the vector that A acts on. Numerically, at e = 0, (A + 2)x_s = k_s x_time to 2.6×10⁻² (J 30, M 9,
the same truncation), and x_s alone is not a null vector: |(A + 2)b|/|b| = 0.79.

Now write the residual of x_0 in the equations that A uses. ξ_s has ε_true = E_u and γ_true = c_u e^{2τ}; the
elimination gives ε_x and γ_x. The difference solves L_E(ε_true − ε_x) = ρ_E with L_E = 1 + 2e₁(1 + T) − e₁u(Q/2 − 2E) →
1 as e → 0, and 2δγ_u = δγE + c(ε_true − ε_x) with δγ(0) = 0. To first order in e this is ε_true − ε_x = e r_E and δγ =
−e g with

```math
2g_u = gE - c\,r_E,\quad g(0) = 0,\qquad r_E = \tfrac12Z^2 - 2E_u .
```

The y and z equations have γ in −γW and −γB and ε in c·Y·ε (z equation, and e u Z ε in the y equation, which is O(e²)).
So

```math
(A_e + 2)\,x_0(e) = e\,R_e ,\qquad R_0 = (r_1 - gW,\ c\,r_E\,Y - gB),
```

with x_0 the sum above and R_e → R_0 continuously (the exact finite-e form is the same elimination with L_E⁻¹ and the
full residual of Proposition 1). The relabeling does not add to R: ξ_ε is an exact solution, so by (a) it only adds its
own k x_time, which cancels the k_s x_time of x_s. Where g comes from: it is the elimination of the c-variation, not the
relabeling. `--mutate=g` (g = 0) moves a₁ of solution 1 to 1.317 (miss −1.7).

### 1.5 The formula, and what drops out

**Proposition 3** (given Theorem 1). a₁ = −⟨ψ, R₀⟩/⟨ψ, x_0(0)⟩ = −⟨ψ, R₀⟩/⟨ψ, b⟩, with b = (Y_u, Z_u) and ⟨ψ, x⟩ = ψ†x.

*Proof.* Theorem 1 (section 2) gives λ′(0) = −ψ†R₀/ψ†x₀(0) for the pencil A. By 1.4(b), ψ†x₀ = ψ†x_s − ψ†(η̂x_time) =
ψ†b. ∎

**What drops out.**
- *The relabeling:* it fixes the gauge of x₀ and leaves a₁ unchanged, by 1.4(b). The result would be the same with any
  η̂.
- *The first correction of the background* dX_e/de: A_e depends on X_e, so a first-order expansion of A_e + λ would have
  the term ψ†(∂_X A · X′)x₀. Here the expansion is not used. The identity (A_e + 2)x₀(e) = e R_e is exact at every e,
  with x₀(e) built from X_e itself, so R_e → R₀ needs only X_e → X₀. This is also why e = 0 is not a bounded
  perturbation problem: terms such as e(1 + 2T)Z carry a derivative, the factor 1/(1 + 2e₁(1 + j)) of L_E⁻¹ is not
  differentiable in e at 0 in norm (the part left after the linear term is of order e, not smaller, at j of order 1/e),
  and the proof of section 2 asks for continuity of X_e only, in a pair of weighted norms (Lemma 3).

### 1.6 The code (`solver/newmath/front_slope.py`)

The code implements 1.4 as written. r₁ = prod(c, 2 Z_u + prod(E, Z)); r_E = ½ZZ − 2E_u; the series g solves 2g_u = gE −
c r_E in the powers of v (the recursion of c); R1 = r₁ − gW, R2 = c r_E Y − gB; b = (Y_u, Z_u); ψ by inverse iteration
of A + 2; the rescaling s of v is a similarity under which the ratio does not move (checked: s = 0.4 and 0.8 give the
same a₁ for solution 6 to 10⁻¹⁰). Four points:

- `--mutate=rE` sets r_E = 0, which removes both the term in the E equation and the term g that it induces. The control
  that leaves out only r_E in the y and z equations is `--mutate=g`.
- Defaults J 44, M 13 are not converged for solutions 5 to 7: ψ's residual is 5×10⁻², 0.9 and 0.7, and the printed a₁ of
  solutions 6 and 7 (−9.2 + 0.6i, +0.78 + 0.05i) is wrong. J 80, M 21 and J 100, M 25 give −12.375 and −15.117.
- The fits quoted for solutions 2 to 5 have three or four digits and no source file in the repository, so the misses
  of 3×10⁻⁴ (2), 1×10⁻⁴ (3), 2×10⁻³ (4) and 5×10⁻² (5) cannot be assigned: the fits' accuracy is unknown (the two
  blocks agree to 10⁻⁶, 3×10⁻⁶, 2×10⁻⁴, 9×10⁻⁴).
- The state files carry M = 49 and J 70 to 130: block J 60 needs the first, so nothing is lost by the cut.

## 2. The theorem

Spaces. 𝒜(r) is the space of f = Σ f_{jμ}u^j e^{iμθ} with ‖f‖_r = Σ|f_{jμ}|r^j ([A_all.md](A_all.md) section 2), 𝒜₁(r)
its odd harmonics. The modes at e are the x = (y, z) ∈ 𝒜₁(r)² with (λ + A_e)x = 0. Write λ + A_e = D_λ(1 − K(λ, e)),
with D_λ the diagonal operator of the two evolution equations (2T + 1 + λ + iμω on y, 2T + 2 + λ + iμω on z). K(λ, e) is
bounded: it holds A_{λ,e} = (1 + e(2j + 1))/(2j + 1 + λ + iμω) on y, B_λ on z, the multiplications by the fields, and
the variations ε and γ of E and c from the E and c equations through L_E⁻¹ and I = ½∫₀^u, as in
[A_all_modes_box.md](A_all_modes_box.md) section 1. Eliminating z gives the K of the box notes, with the same zeros and
multiplicities (Schur complement). The fields of the solution at e are (Y_e, ω_e), with E_e, c_e, W_e, Z_e formed from
them.

**Hypotheses.** ρ is the weight of the certificate (41/1024 for solution 1).

- **(T1) the branch.** For 0 ≤ e ≤ e₀ there are real solutions (Y_e, ω_e) ∈ 𝒜₁(ρ) × ℝ of the equations at e, with ‖Y_e −
  Y₀‖_ρ + |ω_e − ω₀| ≤ C₁e.
- **(T2) a simple mode.** λ = 2 is a zero of det(1 − K(λ, 0)) of algebraic multiplicity one, in 𝒜₁(r) for some r ≤ ρ.

The proof uses two weights r′ < r < ρ, and nothing beyond (T1) and (T2).

**Lemma 3** (*proved*). Let r′ < r < ρ. Under (T1), K(λ, e) is analytic in λ for Re λ > −1 and ‖K(λ, e) − K(λ, 0)‖ ≤ C_K
e on 𝒜₁(r′)², locally uniformly in λ, C_K depending on r′, r, ρ, C₁. K(λ, 0) = N_λ + C_λ with C_λ compact and N_λ² = 0.
Also E_e → E₀ in 𝒜(r) at the rate e, and the shift vector x₀(e), R_e of 1.4 lie in 𝒜₁(r′)² with ‖x₀(e) − x₀(0)‖_{r′} +
‖R_e − R₀‖_{r′} ≤ C e.

*Proof.* Three kinds of difference. (i) Multipliers: A_{λ,e} − A_{λ,0} multiplies the coefficient (j, μ) by e(2j +
1)/(2j + 1 + λ + iμω), which is at most e·sup_j(2j + 1)/|2j + 1 + λ + iμω| ≤ C e; the denominators of A_{λ,e} and B_λ
hold ω_e in place of ω₀, a bounded difference of the size O(|ω_e − ω₀|). (ii) E: L_E⁻¹ = (1 + 2e₁(1 + T))⁻¹ multiplies
u^j by 1/(1 + 2e₁(1 + j)), so for f ∈ 𝒜(ρ) one has ‖(L_E⁻¹ − 1)f‖_r ≤ sup_j 2e₁(1 + j)(r/ρ)^j‖f‖_ρ ≤ C e: this is where
the gap r < ρ is needed (in 𝒜(ρ) itself the sup is 1, not small). The same gives E_e − E₀ = O(e) in 𝒜(r), and I(E_e −
E₀) = O(e) in 𝒜(ρ) because I divides by j + 1, so c_e − c₀ = O(e) in 𝒜(ρ). The variations ε and γ of a mode are only in
𝒜(r′), where L_E⁻¹ − 1 is not small. But ε enters K only through γ = cI(ε), or with an explicit factor e, and I(L_E⁻¹ −
1) has norm O(e) on 𝒜(r′): I(u^j) = u^{j+1}/(2(j + 1)) cancels the factor 2e₁(1 + j). (iii) The fields: ‖Y_e − Y₀‖_r ≤
‖Y_e − Y₀‖_ρ, and W, Z, G follow by products and B_λ (‖B_λ‖_r ≤ β/r). K is built from these by products, A, B_λ, I and
L_E⁻¹, so the difference of K is bounded by e times a constant. The structure at e = 0: ε = Yy and γ = cI(Yy) depend on
y only, so z = B_λ(c y + W I(Yy)) depends on y only and the z-row of K is N_λ = [[0, 0], [K_zy, 0]], with N_λ² = 0; the
y-row is A_λ(c z + G I(Yy)), compact since A_{λ,0} → 0 with j and |μ|. The derivatives in u of Y, Z, E, c lose a factor
sup_j j (r′/r)^j/r′ between 𝒜(r) and 𝒜(r′) (Cauchy), which gives the statements for x₀ and R_e. ∎

**Theorem 1** (*proved* under (T1), (T2)). There are e₁ > 0 and δ > 0 such that for 0 ≤ e ≤ e₁: (a) 1 − K(λ, e) has
exactly one zero λ(e) with |λ − 2| < δ, and it is algebraically simple; (b) λ(e) is real; (c) λ(e) = 2 + a₁e + O(e²),
with a₁ = −ψ†R₀/ψ†b, where ψ is the left null functional of A₀ + 2 (the pencil of mode_finite.py, ψ†(A₀ + 2) = 0; the
code computes it on the block J, M), R₀ and b = (Y_u, Z_u) the vectors of 1.4. In particular λ is differentiable at e =
0 from the right, λ′(0) = a₁.

The modes with even harmonics near 2 are those with odd harmonics near 2 ± iω. For solution 1 there are none at e = 0
([A_all_modes.md](A_all_modes.md) section 1), hence none for small e.

*Proof.* Write F(λ, e) = 1 − K(λ, e) on X = 𝒜₁(r′)², with the weight pair of Lemma 3. By disc.md Theorem 1
([A_all_modes_disc.md](A_all_modes_disc.md)) the kernels and the Jordan chains of F(λ, 0) agree on 𝒜(r′) and 𝒜(ρ) for Re
λ > −0.1, so (T2) holds on X.

(a) F(2, 0) = (1 − N_λ) − C_λ with 1 − N_λ invertible (inverse 1 + N_λ), so it is Fredholm of index 0, and so is F(λ, e)
for small e (a small norm perturbation). Choose δ so small that F(λ, 0) is invertible on 0 < |λ − 2| ≤ δ (isolated
zero). By Lemma 3, F(λ, e) is invertible on |λ − 2| = δ for e ≤ e₁ (Neumann series), and the number of zeros inside,
with multiplicity, does not change (Gohberg and Sigal 1971, as in the proof of Lemma 1 of
[A_all_modes_box.md](A_all_modes_box.md)). It is one.

(b) With the conjugation 𝒞h_{jμ} = conj(h_{j,−μ}), K(λ̄, e) = 𝒞K(λ, e)𝒞 since the fields are real. So the zero set is
symmetric about the real axis, and a unique simple zero near the real number 2 is real.

(c) Lyapunov–Schmidt. Let F₀ = F(2, 0), h₀ spanning its kernel, ℓ₀ its left null functional, K_λ = ∂_λK(2, 0). Then
ℓ₀(K_λh₀) ≠ 0 by (T2): that is simplicity, no Jordan chain. Choose φ ∈ X* with φ(h₀) = 1, X₁ = ker φ, and w with ℓ₀(w) =
1, Q = 1 − w ⊗ ℓ₀ (the projection on the range of F₀). QF₀: X₁ → ran F₀ is an isomorphism. For (λ, e) near (2, 0) the
equation Q F(λ, e)(h₀ + x₁) = 0 has a unique solution x₁(λ, e) ∈ X₁, analytic in λ, Lipschitz in e, x₁(2, 0) = 0, and
F(λ, e) has a kernel exactly when g(λ, e) := ℓ₀F(λ, e)(h₀ + x₁(λ, e)) = 0. g(λ, 0) has a simple zero at 2: g_λ(2, 0) =
ℓ₀F_λh₀ = −ℓ₀(K_λh₀) ≠ 0 (since x₁(2, 0) = 0 and ℓ₀F₀ = 0), and |g(λ, e) − g(λ, 0)| ≤ Ce. Now take x₀(e) of 1.4, written
as x₀(e) = αh₀ + x₁ʰ with α = φ(x₀(e)) = 1 + O(e) and x₁ʰ ∈ X₁. By 1.4, F(2, e)x₀(e) = e R̃_e with R̃_e = D₂⁻¹R_e → R̃₀
in X (Lemma 3). Apply Q: Q F(2, e)(αh₀ + x₁ʰ) = e Q R̃_e while QF(2, e)(αh₀ + αx₁(2, e)) = 0, so x₁ʰ − αx₁(2, e) =
e(QF|_{X₁})⁻¹QR̃_e = O(e). Apply ℓ₀: ℓ₀F(2, e)x₀ = e ℓ₀R̃_e, and the left side is αg(2, e) + ℓ₀F(2, e)(x₁ʰ − αx₁), where
ℓ₀F(2, e) = ℓ₀(F₀ + O(e)) = O(e) in X*, so the last term is O(e²). Hence g(2, e) = e ℓ₀(R̃₀) + O(e²). From g(λ(e), e) =
0 and g_λ(2, e) = g_λ(2, 0) + O(e):

```math
\lambda(e) - 2 = -\frac{g(2,e)}{g_\lambda(2,e)} + O\big((\lambda - 2)^2\big) = \frac{\ell_0(\tilde R_0)}{\ell_0(K_\lambda h_0)}\,e + O(e^2).
```

The pencil form: F = 1 − K = D_λ⁻¹(λ + A) with D_λ the diagonal operator of the evolution equations, so ℓ₀ = ψ†D₂, R̃₀ =
D₂⁻¹R₀. And (1 − K)x₀ = 0 at e = 0 gives K_λx₀ = −D₂⁻¹x₀, so ℓ₀(K_λh₀) = −ψ†x₀ and a₁ = ℓ₀(R̃₀)/ℓ₀(K_λh₀) = −ψ†R₀/ψ†x₀.
∎

*What the proof uses of the background.* Only X_e → X₀ at the rate e in 𝒜(ρ) (Lemma 3), not a derivative in e: this is
the point of 1.5. It uses nothing of the finite-e solution except existence.

### Which hypotheses hold

| hypothesis | solution 1 | solution 2 | solution 3 |
|---|---|---|---|
| (T1) the branch, with C₁ finite | existence for every real D ≥ 175: *certified* ([A_all.md](A_all.md) section 7, five boxes). The rate e at e = 0: *proved* from the certificate's contraction (Lemma 4). C₁ is not evaluated | existence at ∞ and for D ≥ 10002: *certified* ([A_all_second_box.md](A_all_second_box.md)). Rate: Lemma 4 | existence at ∞ only: *certified*. A branch for e > 0: not established |
| (T2) λ = 2 simple at D = ∞ | *certified*: three singular points with multiplicity, 0, 1 and 2 known exactly, so each simple ([A_all_modes.md](A_all_modes.md) section 1) | the count (three growing modes besides the shifts) *certified* ([A_all_modes_cut.md](A_all_modes_cut.md)); that 2 is not a double one: *numerical evidence* (the other two are 2.2070 ± 1.1874i) | *numerical evidence* ([modes_by_solution.csv](../solver/inner_conv/data/modes_by_solution.csv)) |
| the physical modes are the zeros of 1 − K | *proved* for e ≤ e₁ (Theorem E of [A_all_modes_energy.md](A_all_modes_energy.md), [A_all_modes_disc.md](A_all_modes_disc.md) Theorem 2: r′ > e m² holds for small e) | *proved* for the modes analytic at u = 0 on a disc of radius > e‖c‖² ([A_all_modes_disc.md](A_all_modes_disc.md) Theorem 2); smooth modes that are not analytic there are not covered | the same as solution 2, where a branch exists |
| one growing mode for D ≥ 772 | *certified* ([A_all_modes_box.md](A_all_modes_box.md)) | not claimed | not claimed |

So **solution 1 needs no unproved hypothesis**: for e ≤ e₁ the real simple mode near 2 is λ(e) = 2 + a₁e + O(e²), and
for D ≥ 772 it is the one growing mode of the box. e₁ is not evaluated, and not compared with 1/770. Solution 2 is
*proved*, for the modes analytic on that disc, with (T2)'s simplicity as *numerical evidence*. Solution 3 is
*conditional* on a branch and on (T2).

**Lemma 4** (*proved* from the certificate). Let the certificate of [A_all.md](A_all.md) section 7 hold for 0 ≤ e ≤ b:
there are a polynomial center x̄(e), a polynomial X′(e) with ‖1 − X′(e)∂_xF‖ ≤ κ < 1 on the ball of radius r_c about
x̄(e), for every e of the box, and the fixed-point map T_e(x) = x − X′(e)F(x, e) maps the ball into itself. Then the
zero x(e) satisfies |x(e) − x(0)| ≤ C₁e for small e. *Proof.* For small e the point x(0) lies in the ball about x̄(e),
by continuity. T_e is a κ-contraction for each e, so
|x(e) − x(0)| ≤ |T_e(x(0)) − T₀(x(0))|/(1 − κ), and the numerator is |X′(e)F(x(0), e) − X′(0)F(x(0), 0)|, bounded by C e: X′ is a polynomial
in e, and F(x, e) − F(x, 0) = O(e) by the multiplier bounds of Lemma 3 (the terms with e are e(2j + 1)/(2j + 1 + iμω)
and I(H − 1), both ≤ C e). ∎ The certificate's statement holds for the true F: `nk_box.py` adds on the box what freezing
the factor above a power changes (τ; [A_all.md](A_all.md) section 7).

## 3. The consequence

γ = 1/λ ([GAMMA.md](../GAMMA.md)). For solution 1, for e ≤ e₁ (D ≥ 2 + 1/e₁):

```math
\gamma = \frac{1}{2 + a_1e + O(e^2)} = \frac12 - \frac{a_1}{4n} + O\Big(\frac1{n^2}\Big),\qquad n = D - 2,
```

*proved* from Theorem 1, with the O(1/n²) from the O(e²) of Theorem 1(c): |1/(2 + x) − 1/2 + x/4| = x²/(4(2 + x)) ≤ x²/8
for x ≥ 0 and |x| ≤ 1. a₁ is 3.03245216758 (*numerical evidence*: the formula on the block J 60, M 17 gives 3.032452168,
minus the fit of `hp/data/gamma_form_s_fit.csv`, 3.032452167583: −2.5×10⁻¹³; the block J 70, M 21 gives +3.6×10⁻¹³), so
a₁ > 0 and γ < 1/2 for large D: *certified* by section 4's enclosure a₁ ∈ [2.5432, 3.5217] (the new code of that section
has one review and no second implementation) together with Theorem 1. The coefficient of 1/n in γ is −0.7581130419 =
−a₁/4, GAMMA.md's number. The constant in the remainder is not evaluated; the second coefficient of the fit is −34.38,
so |λ − 2 − a₁e| ≈ 34 e² at the sizes the fits cover (*numerical evidence*).

**A check at finite D** (*numerical evidence*; it uses the operator of `mode_finite.py`, the one the formula is built
from, so it checks the theorem's content, not the operator). The D = ∞ state of solution 1 continued by conv_v's Newton
to D = 5002, 2002, 1002 and 502 (`mode_finite.py continue`, J 36, M 49, |R| < 4×10⁻¹⁴), and the eigenvalue of the pencil
near 2 on the block J 36, M 17:

| D | e = 1/(D − 2) | λ | (λ − 2)/e | the fit's 2 + a₁e + a₂e² + a₃e³, over e | λ − fit |
|---|---|---|---|---|---|
| 5002 | 2.0×10⁻⁴ | 2.000605119375 | 3.02559688 | 3.02559694 | −1.3×10⁻¹¹ |
| 2002 | 5.0×10⁻⁴ | 2.001507695981 | 3.01539196 | 3.01539298 | −5.1×10⁻¹⁰ |
| 1002 | 1.0×10⁻³ | 2.002998588658 | 2.99858866 | 2.99859670 | −8.0×10⁻⁹ |
| 502 | 2.0×10⁻³ | 2.005931459114 | 2.96572956 | 2.96579289 | −1.3×10⁻⁷ |

(λ − 2)/e falls from 3.0325 at e = 0 by 34.4 e, as the O(e²) of Theorem 1 says, and the differences from the fit grow as
e⁴ (the fit's a₄ is not used). `front_slope.py finite DIR --csv=solver/newmath/front_slope_finite.csv` exit 0; with
`--mutate=a1` (a₁ + 0.01) exit 1.

## 4. Certified digits

**Result** (*certified* by `solver/newmath/front_slope_cert.py`, *with the trusted code named below; the new code has
one review and no second implementation*). For solution 1, with the center of its certificate at D = ∞ and the radius
2.2×10⁻¹⁵ of that certificate's verdict:

```math
\ell_0(\tilde r)/\ell_0(K_\lambda h_0)\ \in\ [\,2.5432,\ 3.5217\,],\qquad\text{centered at } 3.032452167583 .
```

That number is the a₁ of Theorem 1, so a₁ > 0, and by section 3 γ < 1/2 for every D beyond some D₁ (*certified* for the
number, *proved* for the step to λ′(0) by Theorem 1, which needs (T1) and (T2), both *certified* for solution 1). The ±
is a rigorous bound (every error in a norm is added, none is a spread over choices): the center of the interval is the
stored fit value to 2×10⁻¹³, and that is not an error bar; the enclosure's half-width is 0.489.

**What the code proves, exactly.** If the zero of F at D = ∞ lies within 2.2×10⁻¹⁵ of the center `inf130.json` (raw
folder I1326-slopeproof-sprite, `center/`; made by
`nk_point.py inf130.json inf 60 31 --Jc=130 --Mc=71 --M2=101 --goal=1e-20 --rho=41/1024`) in ‖Y‖_ρ + |ω| (that is the
verdict of `nk_point.py`, log line "CLOSES: … within 2.1×10⁻¹⁵", sha256 prefix of the center b8c874d4107d8b16, which I
did not rerun), then ℓ₀(r̃)/ℓ₀(K_λh₀), with r̃ and K_λh₀ the vectors of 1.4 formed from the true solution, lies in the
interval. It does not prove that the number is λ′(0) (Theorem 1 does), nor anything about e > 0.

**The route** (the ratio of bordered solves). Let X = 𝒜₁(r′), r′ = ⅘ρ = 41/1280, with the norm Σ|f_{jμ}|r′^j, F = 1 −
K(2, 0), the y-only operator of [A_all_modes.md](A_all_modes.md), h₀ its null vector, ℓ₀ its left null functional
(bounded on X), r̃ = lim (1 − K)y₀/e and K_λh₀ as in 1.4 and 2: with g = −c I(r_E),

```math
\tilde r = A_2\big[\,2G_u - gZ - c\,B_2(Yg)\,\big],\qquad h_0 = Y_u - \hat\eta\,G,\qquad \hat\eta_\mu = \frac{E(0)_\mu/2}{1 + i\mu\omega},
```

I = ½∫₀^u, G = cZ, and K_λh₀ = A′_2(Nh₀) + A_2 c B′_2(W I(Yh₀) + c h₀), N h = G I(Yh) + c B_2(W I(Yh) + c h) (the
expressions of `front_slope_cert.py`; their center value, 3.032452167583 to 2×10⁻¹³, is the check of these formulas
against the fit).

**Lemma 6** (*proved*). Let F be Fredholm of index 0 on X with a one-dimensional kernel, ℓ₀ its left null functional, P:
ℂ^k → X and V: X → ℂ^k bounded, and 𝔅 = [[F, P], [V, 0]] invertible on X ⊕ ℂ^k, with S the block of 𝔅⁻¹ from ℂ^k to ℂ^k.
Put π = ℓ₀P ∈ ℂ^{1×k}. Then (i) πS = 0 and π ≠ 0; (ii) if 𝔅(v, a) = (x, 0), then π·a = ℓ₀(x). *Proof.* (ii): F v + P a =
x, apply ℓ₀. (i): (ℓ₀, 0)𝔅 = (ℓ₀F, ℓ₀P) = (0, π), so (ℓ₀, 0) = (0, π)𝔅⁻¹, whose ℂ^k part is πS and must be 0; if π = 0
then (ℓ₀, 0) would be a left null vector of 𝔅. ∎

So with 𝔅(v, a) = (−r̃, 0) and 𝔅(v′, a′) = (−K_λh₀, 0): a₁ = ℓ₀(r̃)/ℓ₀(K_λh₀) = π·a/π·a′, where π is the left null
vector of the 2 × 2 matrix S. No functional is ever needed, and the border is free. The program takes k = 2: the left
and right singular vectors of the block of F for its two smallest singular values (7.5×10⁻¹⁷ for the zero, 1.8×10⁻⁶ for
a near-zero of the same operator, then 1.6×10⁻²), scaled as in `mode_cert.py`. The second border direction is what makes
the bordered inverse mild: with k = 1 the largest column of the block's inverse is 4.8×10⁵ and the enclosure is 100
times wider than a, with k = 2 it is 102.7.

**The norms.** The columns of operators are bounded in the ℓ¹ norm of the weights r′^j (column sums), the functionals in
the dual ℓ^∞. (i) The two inner products ⟨ψ, R⟩ and ⟨ψ, b⟩ are the two applications of ℓ₀ in Lemma 6, to r̃ and to
K_λh₀. They need r̃ and h₀ in X, which needs Y_u, Z_u, G_u in 𝒜(r′) from fields in 𝒜(ρ): ‖f_u‖_{r′} ≤ κ‖f‖_ρ/ρ with κ =
sup_j j(r′/ρ)^{j−1} = 2.048 for r′ = ⅘ρ. (ii) The operator's errors from the center's errors are in the norm of r′,
bounded by the program's `defect`; the right sides' errors by propagating the field errors through the products with
‖fg‖ ≤ ‖f‖‖g‖ ([fixedpoint.py](../solver/newmath/fixedpoint.py): exact integer arithmetic at 2⁻²⁰⁰ with FLINT's
fmpz_poly, the discarded and rounding parts added to the error).

**The bound of 𝔅⁻¹.** The block (J 56, M 41, 2394 coordinates, border 2) is inverted in float64 (X̂). The columns of 1 −
X̂𝔅 outside the block are bounded by `mode_cert.py`'s three numbers, `Count.piece` run at one point λ = 2 and without
its zero count: near 0.6221, high 0.5081, wide 0.3335, so θ = 0.6221 < 1, ν = 9.0×10⁻⁹ for the block, ‖X̂‖ columns
102.7, ‖X̂A‖ 3.2, the operator's defect 1.2×10⁻¹². Then ‖𝔅⁻¹ϱ‖₁ ≤ ‖X̂ϱ‖₁/(1 − θ) (with the Neumann factor 1/(1 − ν) for
X̂ itself). What I changed in `piece`: the border has k = 2 columns of my choice, the scalar s(t) of the border and its
inverse series (the part that counts zeros, and which fails at the zero) are gone, the piece has radius 0.

**Four solves.** 𝔅(v, a) = (−r̃, 0), (−K_λh₀, 0), and the unit vectors of the two border rows (whose border parts are
the columns of S). The run's log (raw folder I1326-slopeproof-sprite, `cert/b_main.log`):

| solve | border part | error (‖·‖₁) | residual | operator | right side | outside the block |
|---|---|---|---|---|---|---|
| r̃ | (3.88+4.30i, 3.47+0.21i)×10⁻⁶ | 1.40×10⁻⁷ | 3.2×10⁻⁸ | 1.3×10⁻⁹ | 2.0×10⁻⁸ | 4.0×10⁻⁹ |
| K_λh₀ | (−1.74−1.93i, 1.14+0.07i)×10⁻⁶ | 4.6×10⁻⁸ | 4.9×10⁻⁹ | 2.3×10⁻¹⁰ | 1.2×10⁻⁸ | 3.4×10⁻¹¹ |
| e₀ | S[:, 0] = (−1.0856×10⁻⁸, −5×10⁻¹⁷) | 1.8×10⁻¹⁰ | 6.4×10⁻¹¹ | 3.9×10⁻¹² | 0 | 0 |
| e₁ | S[:, 1] = (−5×10⁻¹⁹, 1.4×10⁻²²) | 2.0×10⁻¹⁰ | 7.1×10⁻¹¹ | 3.9×10⁻¹² | 0 | 0 |

S is rank one to 10⁻²² (singular values 1.09×10⁻⁸ and 1.5×10⁻²²), as Lemma 6 says. The null vector π = (s, 1) has s =
−S₁₀/S₀₀ ∈ ±1.7×10⁻² (S₀₀ = −1.0856×10⁻⁸ ± 1.8×10⁻¹⁰), and a₁ = (s a₀ + a₁)/(s a′₀ + a′₁) is enclosed by disc
arithmetic. The budget: a and a′ each have a relative error of about 4% from their solve and 3 to 4% from s; the two sum
to the 16% of the half-width 0.489. The largest single parts are the center's error carried to the right sides through
the derivative (the "right side" column, 2×10⁻⁸ for r̃ and 1.2×10⁻⁸ for K_λh₀: field errors of G = cZ of 7×10⁻¹³, times
κ/ρ) and the factor 1/(1 − θ) = 2.6.

**Runs.** `solver/newmath/front_slope_cert.csv` (`front_slope_cert.py run … --csv=…`), `exit` is the program's:

| J, M, r′/ρ, border | mutation | a₁ enclosed | half-width | θ | exit |
|---|---|---|---|---|---|
| 56, 41, 4/5, 2 | none | [2.5432, 3.5217] | 0.489 | 0.622 | 0 |
| 52, 43, 3/4, 2 | none | [0.2108, 5.8541] | 2.822 | 0.735 | 0 |
| 48, 41, 4/5, 2 | g or rE (the same in the y-only form: g = −cI(r_E) is the only place r_E enters) | [−0.446, 0.598] | 0.522 | 0.777 | 1 (does not contain 3.0325) |
| 48, 41, 4/5, 2 | gauge (η̂ = 0: the shift vector without the relabeling) | [1.868, 2.587] | 0.359 | 0.777 | 1 |
| 48, 41, 4/5, 2 | columns (the columns' bound × 1.6) | – | – | 1.24 | 1 (does not close) |
| 48, 41, 4/5, 2 | border (the border row zeroed) | – | – | – | 1 (singular matrix) |
| 48, 41, 4/5, 2 | r1 (the term 2G_u left out) | [2.2184, 3.6949] | 0.738 | 0.777 | 0 (**not detected**: its effect, −0.076, is below the half-width) |

The control `r1` is not caught by the enclosure, and no multiple of that term would be: its error bound grows faster
than its effect on the center. The float64 check (`front_slope.py check --mutate=r1`) does catch it.
The second block (52, 43, ¾) encloses the same number with a wider interval: its inverse's columns are 194, its θ 0.735.

**Trusted code.** `mode_cert.py` (`Count`, `Fields`, `Tail`, `defect`, as reviewed for [A_all_modes.md](A_all_modes.md);
sha256 prefix eca058d1ea34), `nk_point.py`'s certificate of the center, python-flint 0.9.0 and FLINT 3.6.0 (fmpz_poly,
exact), and the error bound of float64 matrix products that `Count` uses. New, with one review
([FRONT_SLOPE_review.md](FRONT_SLOPE_review.md)) and no second implementation: `front_slope_cert.py`, `fixedpoint.py`
(read line by line after the review, no error found), the border, Lemma 6's use, the propagation of the errors through
the vectors. Not in the bound: the center's error of ω in the multipliers, and outward rounding of the last float64
steps; both are far below the printed digits.

**How the width could shrink** (not done): a third border direction (the next singular value is 1.6×10⁻², the column
bound would fall from 102.7), a bound of the border rows of 𝔅⁻¹ in place of the whole-vector bound (the rows are small,
5×10⁻³ in the k = 1 run, against the bound 103/(1 − θ)), a larger block (θ 0.62 → 0.4 gives the factor 1/(1 − θ) 2.6 →
1.7), and a sharper center (the verdict's 2.2×10⁻¹⁵ enters through the "right side" column). I have tried none of them,
and do not know how much of the width they remove.

## 5. A lemma on exact symmetries

**Setting.** The system 𝔈 at D = ∞ in the variables of the moving curve ([A_all_modes_shift.md](A_all_modes_shift.md)
section 1): φ_s = D²φ, c_s = σκ²c, with D = c⁻¹∂_t, κ = Dφ, σ > 0 a constant, c > 0. The scaling S_a: (t, s, φ, c) ↦
(e^a t, e^{2a}s, φ, c) is a point symmetry (D → e^{−a}D, φ_s → e^{−2a}φ_s). An echoing solution Φ = (φ, c) near the
blow-up satisfies Φ∘S_Δ = Φ for one Δ > 0.

**Weights.** A (generalized) symmetry generator X has weight w if (S_a)_*X = e^{wa}X for all a, that is [S, X] = −wX for
S = t∂_t + 2s∂_s. Examples: ∂_s has weight 2 (S_a conjugates the shift h to e^{2a}h) and ∂_t weight 1.

**Lemma 5** (*proved*). Let X be a symmetry of 𝔈 with weight w, 𝒢_h its flow, Φ an echoing solution, and suppose h ↦
𝒢_hΦ is differentiable at 0 in a topology in which the solutions' derivative is a solution of the linearized equation.
Put Ψ = d𝒢_hΦ/dh at h = 0 (for a point symmetry with components ξ^t, ξ^s, η^φ, η^c: Ψ = (η^φ − ξ^tφ_t − ξ^sφ_s, η^c −
ξ^tc_t − ξ^sc_s)). Then Ψ solves the linearized equations at Φ, and Ψ∘S_Δ = e^{−wΔ}Ψ, so in the self-similar variables Ψ
= e^{wτ}(Δ-periodic function) with τ = −ln(−t): it is a mode of rate λ ∈ w + (2πi/Δ)ℤ, or Ψ =
0. If the variation that Ψ induces in (Y, Z, E, c) is neither zero nor that of a relabeling of the time, the mode
is a physical mode of the rate w (after the
relabeling that restores c(t, 0) = 1, which does not change the rate). The rate is a number of 𝔈, the same for every
echoing solution on which Ψ ≠ 0.

*Proof.* 𝒢_h maps solutions to solutions, so Ψ solves the linearization. Since S_a𝒢_hS_a⁻¹ = 𝒢_{e^{wa}h} and S_ΔΦ = Φ:
S_Δ𝒢_hΦ = 𝒢_{e^{wΔ}h}Φ; differentiate in h. The factor e^{wΔ} per echo, toward the blow-up, is e^{wτ} with
τ = −ln(−t), times a Δ-periodic function. ∎

**Hypotheses, and what it does not exclude.**

- *Class.* Point symmetries are covered (Ψ is the characteristic evaluated on Φ). Generalized symmetries (the
  characteristic depends on derivatives) are covered by the same proof if they are homogeneous of one weight. The
  determination of all of them is not done.
- *Nonlocal symmetries.* Not covered unless they act on solutions as a flow with a derivative. The Euclidean motions of
  the curve are nonlocal in (φ, c); their modes are the test fields of rate −1, which map to zero
  ([A_all_modes_shift.md](A_all_modes_shift.md), "The three known rates").
- *Symmetries that depend on the solution*, and the stabilizer: if 𝒢_hΦ = Φ, then Ψ = 0 and there is no mode on that
  solution. So the lemma says nothing about which solutions a symmetry acts on.
- *Infinite-dimensional algebras.* The relabelings f(t)∂_t − f′(t)c∂_c have the weights 1 − m for f = t^m, any real m,
  hence any weight. They give no physical mode: they change (φ, c) by a diffeomorphism of the t-line. This is the case
  "relabeling of coordinates" of the lemma. An infinite-dimensional algebra of physical symmetries with a continuous
  weight set is not excluded.
- *Weights that are not constants.* If the weight of X depends on the solution (X is not homogeneous), the lemma does
  not apply. A symmetry that exists only on one solution is not a symmetry of 𝔈.
- *The imaginary part.* The lemma fixes Re λ = w and Im λ modulo ω = 2π/Δ. It does not say that every mode of that real
  part comes from X.

**The point symmetries** (*checked symbolically* by `front_slope.py symmetries`: 43 determining equations, from the
coefficients of the monomials in the jets p₁…p₅, q₁…q₅ of φ, c in t, taking φ_s and c_s from the equations; the
generators below satisfy all of them; each further term tried is refuted; exit 0, and `--mutate=weight` exit 1).
Completeness, by hand from the same equations (p_k = ∂_t^kφ, q_k = ∂_t^kc; "φ-equation" and "c-equation" are the two; σ
≠ 0; every line is the coefficient of one monomial):

1. φ-equation, p₁⁴ and p₃, and c-equation, p₁⁴: ξ^s_φ = 0, ξ^s_t = 0, ξ^s_c = 0. So ξ^s = ξ^s(s).
2. φ-equation, q₂: η^φ_c = 0. c-equation, p₁³: ξ^t_φ = 0; q₁: ξ^t_s = 0. φ-equation, p₁q₂: ξ^t_c = 0. So ξ^t = f(t) and
   η^φ = η^φ(t, s, φ).
3. φ-equation, q₁: η^φ_t = 0. c-equation, p₂: η^c_φ = 0, and the constant term: η^c_s = 0, so η^c = η^c(t, c).
   φ-equation, p₁²: η^φ_{φφ} = 0, and its constant term: η^φ_s = 0. So η^φ = αφ + β with α, β constants.
4. φ-equation, p₂: η^c = c(ξ^s_s − 2f′)/2. Since η^c does not depend on s, ξ^s_s = λ is a constant. c-equation, p₁²:
   −2αc = 0, so α = 0.

So the algebra is spanned by f(t)∂_t − f′(t)c∂_c, λ(s∂_s + ½c∂_c), γ∂_s and β∂_φ. This is *proved* given the equations
printed by the script (43 coefficients) and *checked symbolically* for the generators.

| generator | weight | what it does to an echoing solution |
|---|---|---|
| ∂_s | 2 | the shift of s: the mode λ = 2 of this note |
| ∂_φ | 0 | adds a constant to φ; (Y, Z, E, c) do not change: no mode |
| s∂_s + ½c∂_c | 0 | with t∂_t − c∂_c it makes S = t∂_t + 2s∂_s (*checked symbolically*): the shift of ln(−t), λ = 0 |
| t^m∂_t − m t^{m−1}c∂_c | 1 − m | relabelings of the time: m = 0 is the shift of t, λ = 1; in the gauge c(t, 0) = 1 only m = 0 survives; m = −1 has the weight 2 and gives the vector x_ε of 1.3 |

**The growing pairs.** The fastest spherical rates of solutions 2 to 11 are 2.2070, 2.7578, 3.2904, 3.8145, 4.3319,
4.8439, 5.3518, 5.8561, 6.3576 and 6.8565 ([A_all_modes_shift.md](A_all_modes_shift.md) section 3,
`data/modes_by_solution.csv`, `mode_field.csv`; *numerical evidence*), with imaginary parts not in ωℤ (solution 2:
1.1874 against ω = 4.1999). The weights of the physical point symmetries are 2 and 0 (the table), and their images have
Re λ = 2 and 0 on every solution and Im λ in ωℤ. So **none of the growing pairs of solutions 2 to 11 is the image of a
point symmetry** (*numerical evidence*, from the rates). For generalized or nonlocal symmetries the lemma gives the same
conclusion only if their weights are finite in number and independent of the solution; it does not exclude an infinite
family of such symmetries, or one that acts on some solutions and annihilates the others.

## 6. Numbers

`solver/newmath/front_slope.csv` (`front_slope.py table`): a₁ on two blocks for each of the seven solutions, with ψ's
residual and the residuals of the two known modes.

| solution | block | J | M | a₁ | fit | a₁ − fit | \|ψ(A + 2)\| | known θ | known t | \|ψ x_time\| rel. |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | A | 60 | 17 | 3.032452168 | 3.032452167583 | -2.54e-13 | 1.4e-13 | 2.6e-04 | 2.7e-04 | 2.9e-13 |
| 1 | B | 70 | 21 | 3.032452168 | 3.032452167583 | +3.57e-13 | 3.7e-14 | 2.7e-05 | 2.9e-05 | 1.6e-14 |
| 2 | A | 60 | 17 | -0.472663115 | -0.473 | +3.37e-04 | 8.6e-10 | 9.8e-04 | 9.7e-04 | 3.4e-09 |
| 2 | B | 70 | 21 | -0.472663123 | -0.473 | +3.37e-04 | 1.8e-11 | 1.2e-04 | 1.2e-04 | 1.2e-11 |
| 3 | A | 60 | 17 | -3.663119113 | -3.663 | -1.19e-04 | 1.9e-06 | 2.0e-03 | 2.0e-03 | 1.6e-06 |
| 3 | B | 80 | 21 | -3.663115922 | -3.663 | -1.16e-04 | 7.4e-09 | 2.7e-04 | 2.8e-04 | 2.9e-09 |
| 4 | A | 60 | 17 | -6.674373360 | -6.672 | -2.37e-03 | 8.6e-05 | 3.1e-03 | 3.2e-03 | 5.1e-05 |
| 4 | B | 80 | 21 | -6.674548984 | -6.672 | -2.55e-03 | 5.1e-07 | 4.6e-04 | 4.7e-04 | 4.5e-07 |
| 5 | A | 60 | 17 | -9.568890726 | -9.62 | +5.11e-02 | 5.2e-04 | 4.2e-03 | 4.2e-03 | 2.5e-04 |
| 5 | B | 80 | 21 | -9.567993039 | -9.62 | +5.20e-02 | 2.4e-05 | 6.5e-04 | 6.6e-04 | 1.4e-05 |
| 6 | A | 80 | 21 | -12.375219211 | – | – | 1.4e-04 | 8.6e-04 | 8.6e-04 | 6.3e-05 |
| 6 | B | 100 | 25 | -12.375696917 | – | – | 6.5e-06 | 1.3e-04 | 1.3e-04 | 3.5e-06 |
| 7 | A | 80 | 21 | -15.116040940 | – | – | 1.2e-04 | 1.1e-03 | 1.1e-03 | 6.5e-05 |
| 7 | B | 100 | 25 | -15.117900922 | – | – | 3.9e-05 | 1.7e-04 | 1.7e-04 | 1.7e-05 |

The columns: the real part of a₁ (the imaginary parts, at most 8.0×10⁻¹⁰, are in the CSV), the fit, the difference, |ψ(A
+ 2)|, the residuals of the known vectors (θ-shift, t-shift), and
|ψ†(e^{2imθ}x_time)| over |ψ†b|/|b|, as the maximum over m = −1…2 (1.4(b)). Nothing in this table is an error bar: the two blocks are two discretizations of one number,
and their difference is the truncation, not a rigorous enclosure. For solutions 2 to 5 the "fit" is a value of three or
four digits from fits to finite-D solves that no file of the repository holds.

Controls (solution 1, J 44, M 13): `--mutate=r1` a₁ = 2.9566 (−7.6×10⁻²), `rE` 0.0758 (−3.0), `g` 1.3173 (−1.7), against
3.0324521710 (+2.9×10⁻⁹) unmutated.

## 7. Commands and exits

From the root; the states `n1.txt` … `n7.txt` are those of the raw-data repository's folder I1326-slopeproof-sprite
(`states/`), and CENTER is `center/inf130.json` there.

| command | exit |
|---|---|
| `python3 solver/newmath/front_slope.py check STATE` | 0 |
| the same with `--mutate=r1`, `rE`, `g`, `gauge` | 1 each |
| `python3 solver/newmath/front_slope.py symmetries` | 0; `--mutate=weight` 1 |
| `python3 solver/newmath/front_slope.py table STATEDIR --csv=solver/newmath/front_slope.csv` | 0 |
| `python3 solver/inner_conv/mode_finite.py check` | 0 |
| `python3 solver/inner_conv/mode_finite.py continue s1_Dinf_M49_J70_….txt --J=36 --steps=5002,2002,1002,502 --out=DIR --it=10` (the D = ∞ state is `n1.txt` under that name), then `python3 solver/newmath/front_slope.py finite DIR --csv=solver/newmath/front_slope_finite.csv` | 0 (`--mutate=a1` 1) |
| `python3 solver/newmath/front_slope_cert.py run CENTER --J=56 --M=41 --x=4/5 --k=2 --csv=solver/newmath/front_slope_cert.csv` (111 s, 4 GB) | 0 |
| the same with `--J=52 --M=43 --x=3/4` | 0 |
| the same at `--J=48 --M=41` with `--mutate=g`, `rE`, `gauge`, `columns`, `border` | 1 each |
| the same with `--mutate=r1` | 0 (not detected, section 4) |

## 8. What is not done

- The constants e₁ and C₁ of Theorem 1; the comparison of e₁ with the range D ≥ 772 of the box.
- A narrower enclosure of a₁, and a second implementation of the code of section 4.
- (T2) for solutions 2 and 3, (T1) for solution 3.
- Generalized and nonlocal symmetries (section 5).
