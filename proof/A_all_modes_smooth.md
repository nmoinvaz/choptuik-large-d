# A_all_modes_smooth: is a smooth growing mode analytic? (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Sections 1 and 2 are reviewed in
[A_all_modes_energy_review.md](A_all_modes_energy_review.md); the rest is not reviewed. Works through a five-step
argument (a monodromy on a smooth space F and on an analytic space E, then Theorem 2 of
[A_all_modes_disc.md](A_all_modes_disc.md)). Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/mode_smooth_check.py`, tables `data/mode_smooth.csv`, `data/mode_smooth_disc.csv`. Notation of
[A_all_modes_box.md](A_all_modes_box.md): e = 1/n, n = D − 2, u = e x², τ = −ln(−t).

**Since closed.** [A_all_modes_energy.md](A_all_modes_energy.md) proves the hypothesis (HF) below for every real D ≥
10026/13, in the space F_k of its section 5 and for k ≥ k1(D) (1060 at D = 2002, where the sharp threshold here is
1004). So a C^∞ spherical mode with Re λ > −0.1 is analytic, and the count of A_all_modes_box.md covers it. Theorem A of
this note holds from D = 10026/13 up, by the same numbers on the second box of `data/cone_range.csv`. The rest is the
state before that note.

**Verdict.** The gap is not closed here. The analytic half of the argument is *proved*, and stronger than first planned.
The smooth half fails in two places as written and needs a hypothesis that is not proved here.
- **Fails 1 (step 1, the domain).** On [0, X] the rays x − c below the cone reach the center. They do not leave through
  X. Repair: one transport equation on [−X, X] (section 1), where every ray leaves through ±X.
- **Fails 2 (step 1, the space).** M is not bounded on C^k of the segment for any k: in the flat model of the center a
  singularity that reaches it loses (N − 1)/2 = n/2 derivatives (section 4, N = D − 1 the dimension of space). F must be
  an energy space, radial Sobolev. That M is bounded on it, and its essential radius, is hypothesis (HF), *conditional*.
- **Fails 3 (step 2, the constant).** The cone's amplitude is e^{T(n/2 − λ_g)}, not a constant. The essential radius on
  C^k is e^{T(n/2 − (k+1)λ_g)}, T = π/ω, and k0 = ⌊(n/2 + 0.1)/λ_g⌋ = 1003 at D = 2002. It grows like D/2: no k0 is
  uniform in D (section 3). The slope q = e^{−λ_g T} = 0.4398 is below 1 uniformly, and that part of step 2 holds.
- **Step 3 holds, as a compactness.** M is compact on E, and Theorem 2's condition e‖c‖_r² < r is exactly "the backward
  flow maps the disc |x| < √(r/e) into itself" (Theorem A, section 2). *Proved* from the certified numbers.
- **Steps 4 and 5 hold** (Lemma B, section 2). *Proved.*
- **Result** (section 5): under (HF), for every D ≥ 10026/13 and every k ≥ k_S(D) (1004 at D = 2002) the count of
  A_all_modes_box.md covers every perturbation that is C^k on the segment. *Conditional* on (HF). D = ∞ is not covered.

## 1. The linearized equations as one transport equation
The equations of A_all.md 1 read, for fields of (τ, u) (Y, Z odd and E, c even in the harmonics): Y_τ + 2uY_u + Y =
(1+e)cZ + 2eu(cZ)_u, Z_τ + 2uZ_u + 2Z = 2(cY)_u, c = exp(½∫₀^u E), and the E equation of A_all.md 1, a first-order ODE
in u from u = 0. The principal part is ∂_τ + 2u∂_u − [[0, 2euc], [2c, 0]]∂_u: speeds du/dτ = 2u ± 2c√(eu), that is dx/dτ
= x ± c. With s = √(eu) = ex and R = Y − sZ one finds (*checked symbolically*, `transport`; the residual of the x-form
on the stored fields of D = 2002 is 7.8×10⁻⁹ against terms of size 25, and the sign mutation exits 1):

  R_τ + (x + c)R_x = −(1 + c_x)R + cZ,  c_x = ∂_x c(ex², θ) = ex·cE,  Z = (R(−x) − R(x))/(2ex).

For Y, Z even in x the other invariant Y + sZ is R(−x). So **W(x) = R(x), x ∈ [−X, X], is one function with one family
of rays, speed v = x + c(ex², θ).** The Y, Z are its even part and −its odd part over ex: this is the parity at the
center. The zero-order terms are the diagonal −(1 + c_x) − c/(2ex), the reflection c/(2ex)·W(−x), and the terms of the
perturbed c and E. These are bounded integral operators: hE = (1 − HR₁)⁻¹H(Y₁hY + Z₁hZ) with H, Y₁, Z₁, R₁ of
A_all_modes_box.md 1, and hc = c·½∫₀^u hE. The derivative terms of the perturbed c and E carry no derivative of h.
Nothing else enters.

The family whose backward flow contracts toward the cone is x − c, the ingoing rays
of Lemma C of A_all_spacetime_review.md. On [−X, X] the two families are one.

**Where the segment ends.** A ray leaves through X always (v = X + c > 0) and through −X when c(eX², θ) < X. The
certified bound is sup|c| ≤ m = 1.5376 (A_finite_D.md 6, data/cone_range.csv boxes 1 and 2, D ≥ 10026/13: m_upper
1.53757 and 1.53590), so **X = 1.6** serves: e X² = 1.28×10⁻³ at D = 2002 and the fields are analytic on |u| < ρ = 0.04
(Lemma H′ of A_all_spacetime_review.md 3). The cone x_h lies in 1.0016 to 1.0021 (D = 2002, the stored state), well
inside. Backward, every ray stays in [−X, X] and tends to the orbit −x_h(τ), the periodic solution of x′ = x + c at x <
0 (Lemma C of A_all_spacetime_review.md 3). That every ray leaves through ±X is *proved* from m < X. That the backward
flow contracts everywhere on the segment rests on max c_x < 1 there, which is *numerical evidence*: `cone` finds the
largest slope of the backward flow over half a period 0.4404 at D = 2002, against the bound 0.4422 from max c_x, and
c(eX², θ) ≤ 1.0084 < X. Theorem A below does not use it.

**The monodromy.** The fields satisfy (Y, Z)(τ + T) = −(Y, Z)(τ), T = π/ω, and c, E are T-periodic. The equation is
invariant under (Y, Z) → −(Y, Z). So with S = −1 on W, **M = S∘U(τ₀ + T, τ₀)**, and a perturbation e^{λτ}v, v(τ + T) =
−v(τ), is an eigenvector with eigenvalue e^{λT}. Those with v(τ + T) = v(τ) are the ones at λ + iω. The eigenvalues of M
are the modes of a strip of height 2ω once each, and Re λ > −0.1 is |μ| > e^{−0.1T}. A_all_modes_box.md counts three.

## 2. The analytic side (steps 3 to 5)
Let r ∈ (e m², ρ], R = √(r/e), E = the functions on |x| ≤ R continuous and analytic inside, with the sup norm
(polynomials are dense; the ℓ¹ norm of the count is not needed). For r = 4em², R = 2m = 3.07 > X (r ≤ ρ from D = 239
up).

**Theorem A** (*proved*, from the certified numbers of A_all_modes_disc.md 4.3, which hold for D ≥ 200). For D ≥
10026/13 and r as above, the solution operator U(τ, τ₀) of section 1 is bounded on E, and **M is compact on E.**

*Proof.* (1) The disc is invariant. With c's sup on |u| = r at most ‖c‖_r < R (this is e‖c‖_r² < r), Re(x̄(x + c)) ≥ R(R
− ‖c‖_r) > 0 on |x| = R. So the backward flow x′ = −(x + c) maps the closed disc into the open disc, and for every time
s > 0 the map ψ^{−s} sends it into a smaller one. (2) The lower-order operator 𝓛 is bounded on E: multiplication by the
fields (sup ≤ ℓ¹ norm), I with ‖I‖ ≤ r/2, H with ‖H‖ ≤ 1 (its kernel is positive with mass 1/(1 + 2e₁)), and the
quotient W_odd/x, bounded by ‖W‖/R (Schwarz). The map hE = (1 − HR₁)⁻¹H(…) needs ‖R₁‖ < 1: this is q(r) < 1, certified
(A_all_modes_disc.md 4.3, q(ρ) < 0.95). (3) Along the rays W(τ, x) = g W₀(ψ^{−τ}x) + ∫ g (𝓛W)(s, ψ^{−(τ−s)}x) ds, with g
the weight of the diagonal terms: a Volterra equation in C([τ₀, τ₁]; E), so U exists and is bounded. (4) U₀(s) =
(weight)·(composition with ψ^{−s}) is compact on E for s > 0: the composition's image is bounded on a larger disc, so
Cauchy's estimates and Montel give compactness. From U(T) = U₀(T) + ∫₀^T U(T, s)𝓛U₀(s) ds, with U₀(s) compact for s > 0
and the integrand norm-continuous and bounded, M = SU(T) is a norm limit of compact operators. ∎

So r_ess(M|E) = 0, and the spectrum of M outside 0 is eigenvalues of finite multiplicity. *The link to Theorem 2:*
Theorem 2 is about K(λ, e), not M, but its condition e‖c‖_r² < r is the invariance of (1), and q < 1 is (2). `disc`
checks on the states (D = 200 to 10⁴, R = 2.05 to 4.1): e sup|c|²/r ≤ 0.30, min Re(x̄(x + c))/R² ≥ 0.45, and the circle
|x| = R goes to |x| ≤ 0.73 R over half a period. With r below e m² the check exits 1.

**Lemma B** (steps 4 and 5, *proved*). Let j: E → F be continuous, injective, with dense range, M_E and M_F bounded with
j M_E = M_F j, and Ω the unbounded component of the complement of both essential spectra. Then in Ω the two spectra
agree, with algebraic multiplicities, and j maps the generalized eigenspace of M_E onto that of M_F. *Proof.* Take μ ∈ Ω
in σ(M_F), a circle Γ round it with no other point of either spectrum on or in it, and the Riesz projections P_E, P_F.
Then P_F j = j P_E. If μ ∉ σ(M_E), P_E = 0, so P_F = 0 on the dense j(E): false. So μ ∈ σ(M_E). The range of P_F is
finite dimensional and j(P_E E) = P_F(j E) is dense in it, but a finite-dimensional space is closed, so it is all of it.
∎

*Chain to the count.* An eigenvector of M_F with |μ| > e^{−0.1T} lies in E: analytic for |u| < r, bounded in θ. Its
orbit V, with the factor e^{λτ} taken off, is then in 𝒜(r′) for every r′ < r. For on |x| ≤ √(r″/e), r′ < r″ < r,
Cauchy's estimate bounds V_x, so the equation of section 1 bounds V_τ, and the coefficient V_j(θ) of u^j and its
derivative are both at most C r″^{−j}. By Cauchy–Schwarz Σ_{μ≠0} |V_{j,μ}| ≤ (Σ_{μ≠0} μ^{−2})^{1/2} (Σ
μ²|V_{j,μ}|²)^{1/2} ≤ C′ r″^{−j}, which is summable against r′^j. By Theorem 2 (both conditions hold on (e m², ρ], so
take r′ > e m²) V is in 𝒜(ρ). Generalized eigenvectors are the chains of 1.3. So they are among the three the count
finds.

## 3. The cone: why k0 grows with D
Along the repelling orbit x* = −x_h the zero-order coefficient of W's equation is α = −1 + c_x + c/(2e x_h), and
v_x = 1 − c_x. Since ωx_h′ = x_h − c, the mean of c/x_h is 1, and so (*proved*, and checked on the states to 10⁻⁹)

  ⟨α⟩ = n/2 − λ_g,  λ_g = ⟨1 − c_x⟩ (the rate at which rays leave the cone, 0.99632 at D = 2002).

Near the orbit a solution of the eigenequation has the branch (x − x*)^σ, σ = (n/2 − λ)/λ_g − 1: the exponent of
notes/MODE_COUNT.md 1, rederived. The backward flow over T has slope q = e^{−λ_g T} at the orbit (the flow itself and
the formula agree to 10⁻⁹) and the weight is e^{T⟨α⟩}. The model f ↦ a f(qx), a = e^{T(n/2 − λ_g)}, has the local form
of M at the orbit, and on C^k an essential radius that is a q^k. For M itself this is (HF)(iii) with C^k in place of
H^s:

  a q^k = e^{T(n/2 − (k+1)λ_g)} is below e^{−0.1T} iff k + 1 > (n/2 + 0.1)/λ_g.

| D | λ_g | T = π/ω | q | k0 = ⌊(n/2 + 0.1)/λ_g⌋ | n/2 − (k0+1)λ_g | the bound |
|---|---|---|---|---|---|---|
| 200 | 0.965101 | 0.84754 | 0.44133 | 102 | −0.405 | −0.1 |
| 1000 | 0.992674 | 0.82712 | 0.43996 | 502 | −0.315 | −0.1 |
| 2002 | 0.996318 | 0.82453 | 0.43977 | 1003 | −0.304 | −0.1 |
| 10000 | 0.999259 | 0.82246 | 0.43961 | 5002 | −0.294 | −0.1 |

(`cone`, float64 states, *numerical evidence*: ± is the state's error, 10⁻⁸ in c.) So k0 = ⌊n/2 + 3.8⌋ for these D. With
the fit λ_g = 1 − 7.4166/n + 107.5/n² of notes/MODE_COUNT.md 1 (*numerical evidence*), k0 = ⌊n/2 + 3.81 + 28/n⌋ for
every D ≥ 2002. The solver's horizon series agrees: its resonances sit at λ = n/2 − λ_g(kk + 1) ∓ i(2j + 1)ω
(`hp/src/model.rs`, no code shared with `cone`), and at D = 61 seven lie in 0.3 < Re λ < 6.6, as (6.6 − 0.3)/0.9. At D =
2002 the same count gives k0 = 1003 of them right of Re λ = −0.1. No k0 holds for every D ≥ 2002, but every fixed D has
one. For k below k0 a C^k eigenfunction with a branch exists in the model: f ↦ a f(qx) + f′(0) has on analytic functions
the eigenvalues a q^j and on C^k also |x|^s with eigenvalue a q^s for every s > k. `lemma` (a = 1.7, q = 0.45, threshold
0.1, k0 = 4): spectrum on polynomials = a q^j to 10⁻¹²; at k = 3 the eigenfunction |x|^{3.5} has eigenvalue 0.1039 > 0.1
(exit 1); with even polynomials as E the eigenvalue a q is lost (exit 1). That k0 → ∞ with D agrees with
A_all_modes_disc.md 3: at D = ∞ a C^∞ mode need not be analytic.

## 4. The center: C^k is the wrong space
Near the center the equation is the radial wave equation in N = n + 1 space dimensions. For N = 2m + 3, φ = (1/r ∂_r)^m
[(f(t + r) − f(t − r))/r] solves it, and φ(t, 0) = 2^{m+1} m!/(2m+1)!·f^{(2m+1)}(t) (*checked symbolically*, `center`, N
= 3, 5, 7, 9; a wrong dimension exits 1). Data with (r − 1)^σ at r = 1 have exponent σ − m there, and the center value σ
− 2m − 1. So a singularity that reaches the center loses m + 1 = (N − 1)/2 = n/2 derivatives (Brenner's loss for the
wave equation). The model is the flat radial wave equation, and the bounded terms of the true equation do not change a
leading exponent. So M sends C^k to C^{k−n/2} (*expected*; *checked symbolically* for the model) and is bounded on no
C^k. This is a property of C^k, not of the problem: in L² Sobolev spaces of radial functions on R^{n+1} the wave flow
loses nothing.

**(HF)** (*conditional*). There is a radial Sobolev space F = H^s (s real) of W on [−X, X], with the parity at the
center, such that (i) E|_{[−X,X]} ⊂ F is dense and continuous (polynomials are dense, Cauchy's estimates give continuity
as R > X), and the functions that are C^k on the segment with the parity lie in F = H^k; (ii) M_F is bounded: an energy
estimate for the symmetric hyperbolic system (Π, ∇φ) with the constraint operators H, I, which are bounded and
smoothing; (iii) r_ess(M_F) ≤ e^{T(n/2 − (s + ½)λ_g)}, the Lasota–Yorke estimate ‖f∘ψ‖_{H^s} ≈ |ψ′|^{s−½}‖f‖_{H^s} plus
compact terms. The exponent is s − ½ in place of k because |x|^σ ∈ H^s iff σ > s − ½. Not proved here: (ii) needs the
energy estimate with the weight x^n, and (iii) needs the compactness of the reflection terms, whose weights are not
bounded by their absolute values (∫ c/(2ex) dτ diverges along a ray through the center).

## 5. The theorem, and what it leaves
**Theorem S** (*conditional* on (HF)). Let D ≥ 10026/13 and k ≥ k_S(D) = ⌊(n/2 + 0.1)/λ_g + ½⌋, so k > (n/2 + 0.1)/λ_g −
½: 1004 at D = 2002, and k0 + 1 at each D of the table. Among perturbations e^{λτ}v of the certified solution, with v(τ
+ π/ω) = ±v(τ) and v ∈ C^k on [−X, X] (so in H^k), exactly three have Re λ > −0.1: λ = 0, λ = 1 and one real λ > 1.5;
and each lies in 𝒜(ρ). *Proof.* Lemma B with j, M_E, M_F of sections 1 and 2 and r_ess(M_F) < e^{−0.1T} by (iii); the
chain of section 2. ∎ The A_all_modes_box.md count (three, *certified*) covers every one of them.

Not covered. (a) D = ∞: the cone is the center, k0 = ∞ and the free harmonic of A_all_modes_disc.md 3 is a smooth,
non-analytic mode of the model. (b) Non-spherical modes. (c) Completeness of the modes: a perturbation is not shown to
be a sum of eigenmodes; only eigenvectors and their chains are. (d) The region past the cone beyond X, and the
solution's own extension. (e) Closed: M's algebraic multiplicities are the orders of the zeros of 1 − K(λ), at finite D
in [A_all_modes_multiplicity.md](A_all_modes_multiplicity.md) and at D = ∞ in A_all_modes_cut.md 13. (f) (HF).

## 6. Commands and controls
From `solver/inner_conv`; the states are `conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz`, then
`conv.py go inf17.npz 17:46:0.05:D --out=st` for D = 200, 1000, 2002, 10000 (each one run, 2 to 6 s).

    mode_smooth_check.py all ST --out=data        # 3 minutes; exit 0 when every check and every control is as listed

Exit 0: `transport`, `cone` (four D), `disc` (four D), `lemma`, `center`. Exit 1, each: `transport --mutate=sign`,
`cone --mutate=slope` (the slope of the forward flow), `disc --mutate=small` (r below e m²), `lemma --mutate=smallk`,
`lemma --mutate=nodense`, `center --mutate=dim`. Float64 only; the planted lemma is exact algebra, the rest are checks
of the note's formulas on the stored fields, not bounds.
