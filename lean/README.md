# Lean 4 lemmas of choptuik-large-d

The candidates are listed in [../proof/FORMAL.md](../proof/FORMAL.md) §3; the tasks are the repository's Lean issues
(the first is #1077). Lean and Mathlib v4.34.1 (`lean-toolchain`, `lakefile.toml`, `lake-manifest.json`).

    cd lean && lake exe cache get && lake build

`warningAsError = true`, so a proof left as `sorry` fails the build.

| file | statement | FORMAL.md row | axioms |
|---|---|---|---|
| `DSS/InnerConstant.lean` | 2^(-s-1/2) / (Γ((1+s)/2) Γ((2+s)/2)) = 1 / (√(2π) Γ(1+s)) for every s : ℂ | 1 | propext, Classical.choice, Quot.sound |
| `DSS/Krawczyk.lean` | Krawczyk's test in contraction form, 2 unknowns, equal half-widths, on enclosures of g(x̂) and Dg | 17 | same |
| `DSS/KrawczykN.lean` | the same in n unknowns on enclosures of Y g(x̂) and Y Dg; boxes with unequal half-widths (`krawczyk_box`) | 17, 24 | same |
| `DSS/M1capd.lean`, `DSS/M1arb.lean` | Theorem A(M = 1)'s step (iv) on CAPD's and on arb's enclosures, by `decide +kernel` | 17 | same |
| `DSS/M3cert.lean`, `DSS/M5cert.lean` | Theorem A(M = 3) and A(M = 5)'s Krawczyk tests of record, by `decide +kernel` | 24 | same |
| `*Wide.lean` | each instance with one Jacobian entry widened 10⁶ times: the check is decided false (controls) | | same |
| `DSS/MomentumConstraint.lean` | form A: x E_x = −(n − 1) a² E; form S: H_τ = (n − 1) a² H; form S's slaving in terms of B = 1/a², in jet variables and (`formA_fields`, `formS_fields`) for differentiable fields; each hand derivative is the true derivative (`HasDerivAt`) | 30–32 | same |
| `DSS/FactoredFormS.lean` | the phase matrix N(S): det, roots, null vectors; band determinants j (j − 1)/(x² − 1); the G-frame rows as form S linearized; centre exponents 1 and 1 + n with their vectors | 33–35 | same |
| `DSS/MobiusForm.lean` | S0′ = 1/(x (x² − 1)); E = e^{nS0} = x^{−n}(1 − x²)^{n/2} = ((1 + a) t/(1 − t))^{n/2}; E_x = E n S0′ | 36 | same |
| `DSS/FactoredBand1.lean` | band 1 of the factored form S: E_N′ = E_N N/(t (1 − t)); L[E_N f] = E_N L_E[f] for any first-order operator, and the ε¹ part of a nonlinear row along Y_0 + ε E_N f, for natural and real N; the split's binomial map, its inverse and b_0 = y_N/(1 + a)^N, for every N | 37–39 | same |
| `DSS/Proposition1.lean` | Proposition 1 and Lemma B1(M) of paper/math: the 1/n system, and the M-harmonic model with a projection P_M, has exactly one formal solution in R[x][[ε]] with the ansatz and the proposition's structure, for every F, ω_k and K_k; its harmonic content, M_k(x) = P_k(−x), and the first orders | 6 | same |
| `DSS/Proposition1Proj.lean` | def:Mmodel's per-product projection: when P splits into even and odd parts, the model with each product projected onto the harmonics of its result has the solutions of the single-projection model, so exactly one; for the complex trigonometric polynomials with ∂_θ and P_M as Fourier multipliers, every M | 6 | same |
| `DSS/Proposition2.lean` | Proposition 2 of paper/math: C(n, s) ≠ 0; the reduction to Gauss's equation; ₂F₁'s derivative and Gauss's equation, so y = x ₂F₁(α, β; κ; x²) solves the reduction's equation; the Abelian limit, C(n, s) as the limit coefficient of the light-cone branch, y not analytic at x = 1, and C(n, s) the only coefficient of the connection formula's form | 2–5 | same |
| `DSS/Proposition2Connection.lean` | row 5's connection formula: Cramer's rule by the Wronskian, the Wronskian of the two local solutions at t = 1 is (1 − t)^(−σ−1) V with V(1) = σ, so ₂F₁(a, b; c; t) = A ₂F₁(a, b; σ + 1; 1 − t) + Γ(c)Γ(σ)/(Γ(a)Γ(b)) (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t) near t = 1⁻ for σ ≠ 0, and for α, β, κ with the coefficient C(n, s); the first coefficient A is in `DSS/Proposition2Gauss.lean` | 5 | same |
| `DSS/Proposition2Gauss.lean` | row 5's remainder, when no parameter of the ₂F₁ involved is a non-positive integer: uniqueness at 0 for Gauss's equation; Euler's transformation ₂F₁(a, b; c; z) = (1 − z)^(c−a−b) ₂F₁(c − a, c − b; c; z) for ‖z‖ < 1; the connection formula's first coefficient A = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)); Gauss's sum ₂F₁(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) for Re(c − a − b) > 0, the series converging absolutely | 5 | same |
| `DSS/Proposition2Selection.lean` | row 5's selection at x = 0: Cramer's rule and Abel's identity for row 3's equation, a basis x loc₁(x²), x loc₂(x²) with no zero of its Wronskian on 0 < x < 1, so for Im s ≠ 0 a solution is C x ₂F₁(α, β; κ; x²) if n ≥ 3 and y, y′ are bounded near 0⁺, or if y is odd, continuous at 0 and y′ bounded near 0⁺ (n ≥ 2) | 5 | same |
| `DSS/FastEigenvalues.lean` | Lemma B2(M) of proof/C_selection.md §3.2 at one θ: rhs = n 𝓕₁ + 𝓕₀; 𝓕₁ = 0 exactly on b = 1, p + m = 0 (c ≠ 0); the Fréchet derivative of 𝓕₁ there has characteristic polynomial X²(X + 1/x)(X − c²/(x(x² − c²))), with right and left eigenvector bases (determinants 2cx, −2cx); λ_u = −Φ′ at c = 1 | 11 | same |
| `DSS/FastEigenvaluesM.lean` | Lemma B2(M) of paper/math for def:Mmodel's M-harmonic block: rhs = n 𝓕₁ + 𝓕₀, 𝓕₁ = 0 at b = 1, m = −p; at (p, −p, 1, c) the derivative `jac` has characteristic polynomial charpoly Λ_u · (X + 1/x)^{dim W} · X^{dim V + dim W}, Λ_u = ½(A⁻¹ − B⁻¹)[c ·]; for real c, ∏ᵢ (X − γᵢ²/(x(x² − γᵢ²))) at the eigenvalues γᵢ of the Hermitian matrix (c_{μ−ν}), with #even values −1/x and #odd + #even zeros; the kernel (ν, −ν, 0, κ) and its semisimplicity when no γᵢ is 0 | 11 | same |
| `DSS/FastEigenvaluesMReal.lean` | Lemma B2(M) of paper/math for the real system: #odd = M + 1 and #even = M + 2 for every odd M; a field Σ aₖe^(ikθ) on harmonics closed under k ↦ −k is real exactly when a₋ₖ = āₖ, and def:Mmodel's products, 1 and ∂_θ keep real fields real; a ℂ-linear map and its restriction to the fixed points of an antilinear involution have the same characteristic polynomial; so on the real fields the real derivative of 𝓕₁ at (p, −p, 1, c) has characteristic polynomial ∏ᵢ (X − γᵢ²/(x(x² − γᵢ²))) · (X + 1/x)^{#even} · X^{#odd + #even} over ℝ, with 8N + 2 unknowns for M = 2N − 1; ⟨a, [c a]⟩ = (1/2π)∫₀^{2π} c\|a\|² dθ, so every γᵢ lies between the infimum and the supremum of c(θ) for real c | 11 | same |
| `DSS/FastEigenvaluesMRealKer.lean` | Lemma B2(M) of paper/math on the real fields, its kernel and eigenvectors: [c ·] keeps the real odd fields and is symmetric there, with a real orthonormal eigenbasis whose eigenvalues are the γᵢ with their multiplicities; with no γᵢ = 0 the real kernel of `jacR` is δp + δm = 0, δb = 0, of real dimension #odd + #even, the multiplicity of the root 0, and 𝒥²Y = 0 gives 𝒥Y = 0; the directions ((d + x)a/2, (d − x)a/2, 0, 0) with rate λ_u(d), Y_b(β) with rate −1/x and the kernel's (ν, −ν, 0, 0), (0, 0, 0, κ) form a real basis in which `jacR` is diagonal | 11 | same |
| `DSS/Route3Cancel.lean` | P6 route 3's O(1/j) cancellations (notes/P6_route3.md §1–2): in `tail()`'s one-step model j C_λ(j) → Σ_{λ_r = λ} (κ_r − 1) F² d₀^r for any inputs, target ν and ω ≠ 0, so 0 in the model (κ = 1); the script's cases h1, h3 and ν, its mutated values −i/8, −i/4, i/8, and h1 equal to `exact_sigma._sym_tail`'s F and G | 19 | same |
| `DSS/Route3Tail.lean` | P6 route 3's tail (notes/P6_route3.md §10): B1, B4, B5's monotone facts, `Cr_sup`'s expression at most 22.609 and 45.217 at the physical ω, the C_μ assembly and the tail at most (3/5) C_μ\|p\|; r_j's reduction (B3, B5's grouping; proved for `rint` in `Route3Interior.lean`), S_λ, P and W are hypotheses | 21 | same |
| `DSS/Route3Weights.lean` | P6 route 3's hand lemmas B2 and B3 (notes/P6_route3.md §10.1): \|ρ^λ_l\| decreases for \|λ\| ≤ \|ν\| and increases to P = \|Γ(α_ν)Γ(β_ν)/(Γ(α_λ)Γ(β_λ))\| for \|ν\| ≤ \|λ\|; P_{ν+2}² = ν sinh(π(ν + 2)ω)/((ν + 2) sinh(πνω)) ≤ e^{2πω}/(1 − e^{−2πνω}), and P_{ν+2} ≤ 1.63996×10⁵ at the physical ω for ν ≥ 3; B3's inequality; B3's term list is in `Route3Interior.lean` | 20 | same |
| `DSS/Route3Interior.lean` | P6 route 3's interior r_j (notes/P6_route3.md §10.1, B3 and B5): the triples of families with labels summing to ν and one perturbation factor are three, six and three for μ = ν − 2, ν, ν + 2; \|r_j\| ≤ CrTot(n_τ, 2, ω, t₁, t₂, t₃, 1/j) νP\|p\|/j² for 0 ≤ ω, ω² ≤ 20, ν ≥ 3, \|μ\| ≤ ν + 2, j ≥ max(2ν, 10) and \|ρ^μ_l\| ≤ P; at the physical ω this discharges the r_j hypothesis of `tail_minus`, `tail_zero` and `tail_plus`; that the model's r_j is `rint` is in `Route3Split.lean` | 21 | same |
| `DSS/Route3Split.lean` | P6 route 3's split (notes/P6_route3.md §10): for any finite inputs, real ω and ν, and j ≥ 2, the one-step model's ΔR_j/K_ν (`order3`, `dr_builder`) is the near-end, far-end, de-mixing and ψ terms times their ρ plus the interior r_j, grouped by label as Σ_λ C_λ(j)ρ^λ_j + r_j with row 19's C_λ, or by input; for §10's inputs (+1, −1, μ) r_j is `rint`, and the label −1 (+1) has coefficient 0 for μ = ν − 2 (ν + 2); the tail bounds \|ΔR_j/K_ν\| ≤ C_μ\|p\|ν/j² for the model, for ν ≥ 3 and j ≥ max(2ν, 10); §10.2's S_λ and B6's W at j₀ are hypotheses (W is proved in `Route3W.lean`) | 21 | same |
| `DSS/Route3W.lean` | P6 route 3's weight W at j₀ (notes/P6_route3.md §10.1, B6): \|ρ^{+1}_l\|² = ∏_{m<l} fac((w/2)², ν², m), each factor decreasing in X = (w/2)² for c ≥ 1; 3.6521 ≤ (ω/2)² ≤ 3.6522 at the physical ω; ν\|ρ^{+1}_{max(2ν, 10)}\| ≤ W = 4.729×10⁻⁴ for every ν ≥ 3 (exact rationals at ν = 3, 4, the bound K/ν³⁸ beyond), which discharges `Route3Split.lean`'s `hW` | 21 | same |
| `DSS/Route3Sup.lean` | P6 route 3's sup for the family ν of μ = ν (notes/P6_route3.md §10.2): C·Q = p(P_R + iP_I) with Q = 64ν²(j + α)(j + β)(j + α − 1)(j + β − 1)(j + β − 2); ‖C‖²·4j⁴∏F = p²ν²(n_R² + n_I²) in s = 1/ν, u = ν/j; a rational box evaluator, sound on s ∈ [0, 1/3], u ∈ [0, 1/2]; the 25 × 25 cover by `decide +kernel`; ‖C_ν‖ ≤ 1.1028\|p\|ν/j² for every ν ≥ 3 and j ≥ 2ν, component 0 of `hC` | 21 | same |
| `DSS/Route3SupG.lean`, `DSS/Route3SupMinus.lean`, `DSS/Route3SupZero.lean`, `DSS/Route3SupPlus.lean`, `DSS/Route3SupCtl.lean` | P6 route 3's other six sups (notes/P6_route3.md §10.2): each near-end, far-end and de-mixing term times Pr is a polynomial; per family K₀C·Pr = p(P_R + iP_I) and ‖C‖²·c₀j⁴∏F = p²ν^{2d}(n_R² + n_I²) in s = 1/ν, u = ν/j; covers of 13 × 13 to 61 × 61 rational boxes, one theorem per row by `decide +kernel`; ‖C_λ‖ ≤ S_λ\|p\|ν^d/j² for every ν ≥ 3 and j ≥ 2ν, all of `hC`, so `tail_split_minus_WC`, `tail_split_zero_WC` and `tail_split_plus_WC` bound \|ΔR_j/K_ν\| with no hypothesis; controls on coarser grids and with smaller S | 21 | same |
| `DSS/L2Operator.lean` | the ℓ = 2 operator (notes/L2_MODE.md §8.3): for any profile Y and (L, P, V_k) = sY (γ, ψ, v_k) the rows W and E^t_t are sY times the ℓ = 0 rows plus ψ b_Y and −γ b_Y/c, b_Y = Y + (cot χ − tan χ)Y′/4; b_Y = 0 for cos 2χ, ½ for the control cos²χ | 22 | same |
| `DSS/L2Forcing.lean` | the ℓ = 2 forcing (notes/L2_MODE.md §9.2): on any smooth leading background (c_s = Φ_t²/c, Φ_s = c⁻¹(c⁻¹Φ_t)_t, κ = 1) the stored F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] in W and E^t_t, with rows −4c_sΦ_s/c and 2Φ_tΦ_ts/c²; 𝓛₀[(c_s, Φ_s)] = 0 and the lapse half; the heat-variable forms; a travelling background with G = (−4, 4) for the controls | 23 | same |
| `DSS/Proposition3.lean` | Proposition 3 of the math paper: e^(nΦ) times the linearized E3, E4 is T₀/ε + T₁ + εQ exactly, with ε = 1/n; the O(1/ε) part has a non-zero (A, B) exactly when x(1 − x²)Φ′ = 1, then B = A(1 − x)/(1 + x); the O(1) part is solvable for (a₁, b₁) exactly when eq:transport holds; along the characteristics its solutions are A₀(θ₀) times the factor of eq:transportsol, which is positive | 7 | same |
| `DSS/Proposition3Bdd.lean` | Proposition 3 of the math paper with tails that vary with n (#1305): when the leading data of a jet J are fixed and the tails T n (the background p and m, the O(ε²) parts of b and c, a₂, b₂, the derivatives of a₁ and b₁, β, γ) are bounded as n → ∞, a₁, b₁ can be chosen so that e^(nΦ)δE3 and e^(nΦ)δE4 tend to 0 exactly when eq:transport holds at the point (`proposition3_bdd`); boundedness is needed in both directions: a tail Bb = n² makes h²e^(nΦ)δE3 tend to −1 for J₀, which satisfies eq:transport (`control_unbounded_if`), and tails a₁ₓ = 4n, b₁ₓ = 4n/3 make e^(nΦ)δE3 and e^(nΦ)δE4 vanish for J₁, which does not (`control_unbounded_onlyif`) | 7 | same |
| `DSS/EEGProfile.lean` | The echo profile's closed forms of notes/EEG_PROFILE.md §2 (#1308, proof/FORMAL.md row 25): for \|q\| < 1, (R) A (cos θ + q cos(θ + δ))/D_q, (H) A Re[1/(e^(−iθ) + q e^(iδ) e^(iθ))], (F) the series A (−q)^k cos((2k + 1) θ + k δ) (`hasSum_termF`), (E) the shifted quotient and A Re[e^(−iδ/2) G_q(θ + δ/2)], and (P) the Poisson-kernel form are equal (D_q > 0 and h ≠ 0 included); (ODE) (d²/dθ² + 1)[D_q β̃] = 0, h″ + h = 0 and g g″ = 2 g′² + g² for g = 1/h. Each with a control proved false at a rational point |
| `DSS/EEGMap.lean` | EEG's equations (3a)–(3d) are the repository's E2, E1, (A), (B) under Π = y/(√2 x), Ψ = σ/(√2 x²), Ω = u/x², f = c, ε_E = 1/(n + 1) (#1308, proof/FORMAL.md row 28; notes/SECOND_ORDER.md §1): for fields differentiable at a point with x ≠ 0, (3a) = E2/x², (3b) = E1/(x² c), (3c) = A/(√2 x²), (3d) = B/(√2 x³), and A = E3 − E4, B = E3 + E4 of model.rs and (n − 1) times its b equation = E2 (n ≠ 1). The derivatives of the mapped fields are proved (`hasDerivAt_*`), the identities are also stated in jet variables (`core_*`), each with a control |
| `DSS/LemmaRAlg.lean`, `DSS/LemmaRLocal.lean`, `DSS/LemmaRJac.lean` | Lemma R of proof/B_tail_M7.md §6 (#1309, proof/FORMAL.md row 27): det T = det T_HH · det T̃ and T̃ invertible; near 0, {Φ_H = 0} is the graph of a C¹ map h (h(0) = 0, h′(0) = −T_HH⁻¹T_H1) and Φ₁(s) = τ(s₁) there with τ′(0) = T̃, so Φ s = 0 only at 0 near 0 (`lemmaR_part1_local`; `counterexample_global` shows it fails on a box under the formal list of (H_6a^M)); D_p(r₁\|_(r_H=0)) = T̃ (I − G h′)⁻¹ J_s (`lemmaR_jacobian`) and the same for K = T DŜ (`lemmaR_part3`); two controls proved false at rational points |
| `DSS/LemmaRExist.lean` | Lemma R's f^r exists (#1310, proof/FORMAL.md row 27): when I − G h′ is invertible, the fiber map ∂_f r_H = T_H1 B + T_HH D = T_HH (D − h′B) is invertible with inverse D⁻¹ (I + h′ W⁻¹ G) T_HH⁻¹ (`fiberEquiv`), and for Ŝ and Φ of class C¹ at the zero there is φ, differentiable at p₀, with φ(p₀) = f₀ and r_H(p, φ(p)) = 0 for p near p₀ (`lemmaR_exists`, the inverse function theorem for (p, f) ↦ (p, r_H(p, f))); with `lemmaR_jacobian`, p ↦ r₁(p, φ(p)) has derivative T̃ W⁻¹ J_s, with no f^r given (`lemmaR_full`); two controls proved false (`control_no_fr`: W = 0, r_H(p, f) = p, no f^r) | 27 | same |
| `DSS/BorderedJacobi.lean` | the J–M relation (#1311, proof/FORMAL.md row 40, notes/L1_BRANCH_OVERLAP.md §1): det [[A, b], [cᵀ, 0]] = −cᵀ adj(A) b for every square A (`bordered_det`, from the unit case by continuity); Jacobi's formula (det M)′ = tr(adj M · M′) (`hasDerivAt_det`); adj A = t wᵀ when ker A = ℝ t (`adjugate_rankone`); det J = k (e_p · t) (det M)′(0) for b = −k M′(0) t (`det_J`), and with det M(s) = s (s − l) g(s), det J = −k (e_p · t) l g(0), zero exactly when l = 0 (`det_J_factor`, `det_J_eq_zero_iff`) | 40 | same |
| `DSS/CssConstraint.lean` | the momentum constraint along E1–E4 (#1311, proof/FORMAL.md row 41, notes/SUPERCRITICAL.md §2.6): x M′ = −(n − 1) b M for M = (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²), and c (p − m)/x − (p + m) has derivative 0 for every n, in jet variables (`jet_M`, `jet_K`) and for fields differentiable at x (`hasDerivAt_Mc`, `hasDerivAt_Kc`) | 41 | same |
| `DSS/WeakDirections.lean` | the weak-direction bound and the grip on Δ (#1312, proof/FORMAL.md row 48, notes/FACTORED_HORIZON.md §2), with the right singular vectors vᵢ and singular values σᵢ of J taken from the eigenbasis and eigenvalues of JᵀJ: ‖eᵀ J⁻¹‖² = Σᵢ (vᵢ · e)²/σᵢ² (`rowNorm_sq`); ‖eᵀ J⁻¹‖ ≥ \|P_V e\|/s for V the span of the vᵢ, i ∈ S, with σᵢ ≤ s on S (`weak_bound`, `projV_mem`, `projV_orth`); σ₁(J) ≤ 1/‖eᵀ J⁻¹‖ for \|e\| = 1 (`sigmaMin_le`); eᵀ (J T)⁻¹ = eᵀ J⁻¹ when eᵀ T = eᵀ (`grip_invariant`), so σ₁(J T) ≤ s/\|P_V e\| (`reparam_bound`) | 48 | same |
| `DSS/CentreGauge.lean` | the scaling symmetry and the centre's indicial matrix of E1–E4 (#1312, proof/FORMAL.md row 43, proof/B3_borel.md §2.2–2.3): (p, m, b, λc)(x/λ) solves E1–E4 when (p, m, b, c) does, for λ ≠ 0 and every n, in jet variables and with `HasDerivAt` (`eqs_scale`, `solves_scale`); at the centre the part of E3, E4 acting on x^j (α, β) is the matrix `centreMat n j` (`indicial_pow`) with determinant −(j − 1)(j − 1 + n), invertible exactly when j ≠ 1 and n ≠ 1 − j, with kernel α = −β at j = 1 (`det_centreMat`, `centreMat_invertible_iff`, `centreMat_one_ker`); the operators as the note prints them have determinant −(j + 1)(j + 1 − n) (`det_note_printed`) | 43 (the scaling and the 2 × 2 determinant; not the rational dependence on n) | same |
| `DSS/CentreSeries.lean` | the rational dependence of the centre solution's Taylor coefficients on n (#1312, proof/FORMAL.md row 43, proof/B3_borel.md §2.3): for formal power series b, c, p, m over a field of characteristic 0 solving E1–E4 with b₀ = c₀ = 1, p₀ = m₀ = 0, p₁ = a, m₁ = −a, b₁ = c₁ = 0, and n + k ≠ 0 for k < J, the order-j coefficients (j ≤ J) lie in the ℚ-algebra generated by n, a and the inverses (n + k)⁻¹, k < j: polynomial in a with poles only at n = −k, k < j (`coeff_mem`, from the order-by-order step `step`, which solves E2, E1 and the 2 × 2 system of `centreMat`); the order-0 and order-1 data follow from E1–E4 for n ≠ 0, 1 and b₀ = c₀ = 1 (`data_of_sol`, `coeff_mem_gauge`) | 43 | same |
| `DSS/ConstantsMonotone.lean` | the n-monotonicity steps of B8's constants (#1312, proof/FORMAL.md row 46, proof/B8_constants.md §1.3 and §3, proof/B_chain.md §1): ρ_max(n) = (1 + R′_n)²/n with R′_n = (a n/ln n)^(1/2) is decreasing for n > 1 (`rhoMax_antitone`, Lemma D); a sum of terms c_i n^(e_i), c_i ≥ 0, e_i ≤ 0 is at most its value at n₀ for n ≥ n₀, so a bound at n₀ holds for every n ≥ n₀ (`sum_le_at_n0`, `bound_transfer`); R′_n² ≤ Z_B n with Z_B = a/ln n₀ and ρ ≤ ρ_max(n₀) there (`Rp_sq_le`, `rho_le_rhoMax_n0`, Lemma D′); Lemma W, \|p(x)\| ≤ θ^{m₀} X^w Σ_j (Σ_m \|p_{jm}\|) ρ^j for finite sums with m ≥ m₀ and m − 2j ≤ w and coefficients in a normed space (`lemmaW`) | 46 | same |
| `DSS/OrderCounting.lean` | order counting, the telescoping bound and the coupling integral of the M = 7 tail bound (#1313, proof/FORMAL.md row 42, proof/B_tail_M7.md §6), on an abstract index set: a predicate "different" on pairs (k, h), \|h\| ≤ k, h ≡ k (mod 2), with the note's three reasons as the hypothesis `Reasons` (outside the space, a different factor with the other factors of order ≥ \|h − h₁\|, a tuned term and its mirror) is k ≥ 2M + 4 − \|h\| (`lemmaO`, strong induction; `lemmaO_trunc` 2M + 2 − \|h\| for `amp_trunc.py`; `sigma_same`, `sigma_same_trunc`, `f_same`); a product of total order < 2M + 4, so one at the threshold with h ≠ 0, has at most one different factor (`lemmaL`, `lemmaL_threshold`, `lemmaL_linear`: the difference of two products is one factor's difference times the common factors); δ_{M+2} ≤ κ δ_M gives convergence and \|s_∞ − s₇\| ≤ κ/(1 − κ) \|δ₅\| (`lemmaC`, `lemmaC_M`, `lemmaC_sup`); the tuned path's derivative is the Schur complement G and s¹ − s⁰ = ∫₀¹ G (`hasDerivAt_tuned`, `identityH`, `identityH_ftc`). The expansion of 𝔐_M (that its coefficients have the three reasons), (T3) and the path's existence are not in Lean | 42 | same |
| `DSS/KolExponents.lean` | Kol's exponents (#1313, proof/FORMAL.md row 49, notes/KOL_MERGER.md §1–2): P(s) = s² + n s + 2n, n = D − 2 ≥ 8, vanishes exactly at s± = (−n ± √(n² − 8n))/2 (`P_eq_zero_iff`, `roots_D`); \|s₊ − (−2 − 4/n − 16/n² − 80/n³)\| ≤ 1032/n⁴ for n ≥ 16 and so s₊ = … + O(n⁻⁴) (`sPlus_sub_le`, `sPlus_asymptotic`); P(s)/n → s + 2 (`P_div_tendsto`) | 49 | same |
| `DSS/KellerSegel.lean` | the explicit Keller–Segel profile (#1313, proof/FORMAL.md row 50, notes/HARMONY.md): S₀ = 4/(D − 2 + x²) solves S″ = αS − DS² + xS′(1 − S) − (D + 1)S′/x at α = 2 for D > 2, x ≠ 0, with the derivatives proved (`profile_eq`, `profile_residual`, `hasDerivAt_S0` to `hasDerivAt_S2`); S₀(0) = 2z/D at z = 2D/(D − 2) and x² S₀ → 4 (`crossing`, `crossing_unique`, `x2S0_tendsto`); ψ_g = 2S₀ + xS₀′ has the linearized residual −2(λ − 1)ψ_g, so it solves the equation at λ = 1 and not at λ = 1.3 (`linRes_eq`, `linRes_one`, `linRes_not_solution`); the equations are the note's script's, transcribed | 50 | same |
| `DSS/FreeFieldFacts.lean` | two free-field facts (#1313, proof/FORMAL.md row 51, notes/LOW_D.md §6, notes/LARGE_D_FACTORED.md §3): C(1, s) = Γ(s + ½)/(Γ((1 + s)/2) Γ(1 + s/2)) has no Γ argument at a pole, finite non-zero Γ values and C(1, s) ≠ 0 for s = iμω, ω ≠ 0 real, μ odd (`C1_ne_zero`; `C1_eq_Cns` is `Proposition2.Cns` at n = 1); Σ_{k ≥ N} C(k, N) λ^(k−N) = (1 − λ)^(−N−1) for \|λ\| < 1 in a normed field, and 2^(N+1) at λ = 1/2 (`binom_series`, `binom_series_ge`, `binom_series_zpow`, `half_series`) | 51 | same |
| `DSS/LemmaG.lean` | Lemma G, the gluing of the disc coverings (#1314, proof/FORMAL.md row 47, proof/A_certify.md §12.3), for a system y′ = F(u, y) on a complex normed space with F analytic on the graphs: two analytic solutions that agree at q agree near q (`local_unique`: F is strictly differentiable, so Lipschitz in y near (q, y(q)), and Grönwall along the segment from q), hence on a preconnected open set (`eqOn_of_solves`, the identity theorem); tiles T 0, …, T (N − 1) open, each M m = T m ∩ (G₀ ∪ T 0 ∪ … ∪ T (m − 1)) preconnected and holding a point where f m agrees with y (in G₀) or with an earlier f l glue to one function, analytic on G₀ ∪ ⋃ T m, equal to y on G₀ and to f m on T m (`gluing`, induction over the tiles). The covering's numbers (C1–C8) and F's analyticity along the f_jk are not in Lean. Controls: a disconnected meeting set and a tile that agrees nowhere give no gluing (`connected_control`, `agreement_control`) | 47 | same |
| `DSS/Proposition3Cons.lean` | Proposition 3's consequences (i) and (iii) of the math paper: every point lies on one characteristic, which reaches x = 0 at θ₀; for ω ≠ 0 the integral of eq:transportsol is (1/ω)∫ F² over the phase, and for 2π-periodic F it is −⟨F²⟩ ln(1 − x²) plus a remainder bounded uniformly in θ₀ and x; gravity's factor is at most 1 on 0 ≤ x < 1 and (1 − x²)^⟨F²⟩e^ψ, \|ψ\| ≤ C; δp − δm = 2A₀ x^(2−n)(1 − x²)^(n/2 − 1 + ⟨F²⟩)e^ψ; x^(n−2)(δp − δm) → 2A₀(θ₀) at the centre, so a fast mode bounded there (n > 2) or tending to 0 (n ≥ 2) has A₀ = 0 on every characteristic | 7 | same |
| `DSS/Proposition3Mean.lean` | ⟨F²⟩ of a trigonometric polynomial: ∫₀^{2π} cos mθ = 2π [m = 0], ∫₀^{2π} sin mθ = 0; orthogonality of a cos kθ + b sin kθ for k ≥ 1; ⟨F²⟩ = c₀² + ½ Σ (a_k² + b_k²) without a k = 0 term, so ⟨(a sin θ + b sin 3θ)²⟩ = (a² + b²)/2; for Proposition 3 (i)'s profile 2.72 sin θ + 0.22 sin 3θ, ⟨F²⟩ = 3.7234, gravity's factor (1 − x²)^3.7234 e^ψ and the fast mode's exponent n/2 − 1 + 3.7234 | 7 | same |
| `DSS/Proposition3Orders.lean` | Proposition 3 (iii) at every order of h = n^(−1/2): eq:E12 and its linearization; h²e^(nΦ) times each linearized equation as one series in h over any commutative ℝ-algebra, with its orders k ≤ j + 2 for B and C and j, j + 2 for eq:E3 and eq:E4; on 0 < x < 1, if U and V start at order j₀, then B and C vanish to order j₀ + 2, V_{j₀} = A(1 − x)/(1 + x) and A = U_{j₀} solves eq:transport; for continuous F and n > 2, a solution whose every term e^(−nΦ)(Uⱼ − Vⱼ) is bounded near the centre on every characteristic is 0 at every order | 7 | same |
| `DSS/Lambda2Mode.lean` | GAMMA.md §4's λ = 2 mode, parts (a) and (b): the s-shift adds e^(2τ)Σ a_k ξ^(2k+1) to y and e^(2τ)Σ h_m ξ^(2m) to c, with a_k = 2(k + 1)d_(k+1), h_m = 2(m + 1)g_(m+1), both series convergent; 1 + iνω ≠ 0 for real ν, ω, so P + ωP′ = −2F² is solved harmonic by harmonic; for continuous periodic F it has exactly one periodic solution, C^∞ when F is, and it cancels the centre value h₀ = 2g₁ when g₁ = F² | 10 | same |
| `DSS/LemmaB50.lean` | Lemma B5.0 of proof/C_selection.md §9: in the inner variables x = ξ/ν, y = p − m, σ = (p + m)/ν, b = 1 + ν²η, with n = ν⁻², the exact equations (the p − m equation times ν) are 𝓘 + ν²𝓠₁ + ν⁴𝓠₂ for every ν ≠ 0, in jet variables, for differentiable fields, and for the M-harmonic model with any linear brackets; with η = ½y², 𝓘 = 0 is the README's inner problem | 12 | same |
| `DSS/LemmaB51.lean` | Lemma B5.1 (1)–(2) of proof/C_selection.md §10.1: with principal logarithms, Φ = w + iπ/2 (w − iπ/2) on the upper (lower) right quadrant, with edge values w(x) ± iπ/2 at x > 1; any analytic continuation of the real phase into V = ℂ ∖ ((−∞, 0] ∪ [1, ∞)) is Φ; nw = Σ 1/(2(k+1)n^k u^(k+1)) for |nu| > 1, with |nw − 1/(2u)| ≤ 1/(2\|n\|\|u\|²), sharp on the real axis | 13 | same |
| `DSS/LemmaB51Kappa.lean` | Lemma B5.1 (3)–(4) and eq:kappa: the amplitude factors −2x²/(x² − 1) and −2√n x/(x² − 1); at x = √n ξ, log(1 − x²) = ln n + 2 log ξ ∓ iπ + log(1 − 1/(nz)), which gives the label and gravity factors; eq:transportsol's integral in closed form; every analytic continuation of the fast mode into a connected open U ⊆ V is its closed form, which at x = √n ξ is the inner fast mode times κ^± (1 + r), \|r\| ≤ 1/(n\|ξ\|⁴) + 3\|c\|/(n\|ξ\|²)(1 + 1/(n\|ξ\|⁴)), c = ⟨F²⟩ − 1 − iμω; for \|ξ\| ≤ 1 that is O(1/(n\|z\|²)) | 13 | same |
| `DSS/LemmaB8.lean` | Lemmas B8.1–B8.2 of proof/C_selection.md §11: on Σ⁺ = {0 < \|x\| ≤ R, 0 ≤ arg x ≤ π/4 + κ/2, \|x − 1\| ≥ δ/2}, Re Φ and Re ln x are non-decreasing along the progressive paths P_x, which lie in Σ⁺ past their start, so the fast kernels have modulus ≤ 1; Re Φ = 0 exactly on x = re^{ic(r)}, r ≥ 1/√2, with c(r) = ½ arccos(1/(2r²)) rising from 0 toward π/4; Im w = 0 exactly on x > 1, where w > 0 | 14 | same |
| `DSS/HeatForm.lean` | the heat form of the inner problem (GAMMA.md §3, Proposition 5(i) of paper/math): under s = ρ²/2, ξ = ρ/(−t), θ = −ω ln(−t), y = √s Y, σ = √2 s S, the inner residuals are √2 s, 2s√s and 2s times the residuals of Y_t = cS, S_t = c(Y_s + Y³/4), c_s = cY²/4; for ω ≠ 0 the two systems are equivalent on ξ > 0 and on s > 0, t < 0, in both directions | 9 | same |
| `DSS/DarbouxSigma.lean` | the Darboux telescoping of σ₁ (proof/D_entire.md §6.1–6.4): base_j T_j = K, the Darboux solution of order 3, ΔR_j/K = F + ρ_j G − r_j/T_{j+1} exactly with `_sym_tail`'s F and G, so row 19's O(1/j) cancellation holds for the exact increment; j²F, j²G limits; m + 1/2 ≤ r_m ≤ m + 1 + ω²/(4(m + 1)), r_m increasing for m ≥ 1 when ω² ≤ 20, log-convexity of t_l, the ratio bound; summation by parts with Q_j → 0 | 16 (part A) | same |
| `DSS/DigammaSeries.lean`, `DSS/DarbouxSigmaF.lean`, `DSS/DarbouxSigmaC.lean`, `DSS/DarbouxSigmaB.lean`, `DSS/DarbouxSigmaBw.lean` | the bounds of σ₁'s Darboux telescoping (proof/D_entire.md §6.3–6.5): ψ(z) − ψ(1) = Σ_{n≥0}(1/(n + 1) − 1/(n + z)) for Re z > 0; F = N/D with five simple poles whose residues sum to 0, so Σ_{j≥J} F(j) = −Σ_c r_c(ψ(J − q_c) − ψ(J)) for J ≥ 2; the two summations by parts in closed form, G⁽²⁾ = (i/8)m¹⁰N⁽²⁾(1/m)/D⁽²⁾, with the tail at most (1/40)/(J + 1) for 3.78 ≤ ω ≤ 3.87 and J ≥ 800 (C₂); \|g^{[0]}_i\| + \|g^{[2]}_i\| ≤ γt_{i−1}/i; \|r_j/T_{j+1}\| ≤ B(1/j)/j³ for j ≥ 10 and ω² ≤ 20, and C₃ = 110.3 for j ≥ 800 at ω∞ with the tail at most C₃/(2(J − 1)²); for every \|ω\| ≤ c · 3.8221364, C₃ = 105.45, 109.80 and 114.32 for j ≥ 1600 at c = 0.99, 1 and 1.01, and 113.07 for j ≥ 200 at c = 1 (§6.5's rows); the arb evaluation stays outside | 16 (part B) | same |
| `DSS/Lambda2Linear.lean` | the λ = 2 mode, Proposition 5 (i)–(ii) of paper/math (GAMMA.md §4, part (c)): the heat system is invariant under s-translation, t-translation, the reparametrizations t → T(t), C → T′C and the scaling; along T_ε = t + εη, η = e^τP(θ), the inner fields move by e^(2τ)Φ with Φ eq:mode2; LinE_k, the linearized inner equations at growth rate λ, are the residuals' ε-derivatives; at λ = 2, LinE_k(Φ) is a combination of E_k and its first derivatives for any C² fields, so Φ solves the linearized equations on every C² solution of the inner system | 10 (c) | same |
| `DSS/LemmaB6P.lean` | the bounds of Lemma B6′ (proof/C_selection.md §12): ℓ = tΦ′(1 − t) ≥ ½, ψ = −Φ(1 − t) with ψ′ = ℓ/t and e^(nψ) = (t(2 − t))^(n/2)/(1 − t)^n; the transport cancels in a = e^(nψ)U(c + r); ∫₀ᵗ e^(nψ)s^k ≤ e^(nψ(t))t^(k+1)/(n/2 + k + 1), so v = e^(nψ)O(t/n); Gronwall from r(0) = 0 for a bound on r′ through sup of \|r\| over (0, τ], giving \|r\| ≤ C\|c\|/n for every n ≥ 1, and from r(t₀) = 0 the sup-norm bound for large n; the solution and U's structure are in the next row | 15 | same |
| `DSS/LemmaB6PVolterra.lean`, `DSS/LemmaB6PTransport.lean`, `DSS/LemmaB6PPower.lean`, `DSS/LemmaB6PSolve.lean` | Lemma B6′ of paper/math in full: a linear Volterra equation whose kernel is bounded by c₀τ^(−ρ), ρ < 1, has a continuous solution (Banach's fixed point in a norm weighted by e^(−2c₀t^(1−ρ)/(1−ρ))); for 𝓣₀ = Σμᵢ Pᵢ with PᵢPⱼ = δᵢⱼPᵢ, ΣPᵢ = I and 0 ≤ a ≤ Re μᵢ ≤ a + ρ, tU′ = (𝓣₀ + t𝓣₁)U has the fundamental solution U = t^(𝓣₀)(I + O(t^(1−ρ))) with ‖U‖ ≤ Ct^a and ‖U⁻¹‖ ≤ Ct^(−(a+ρ)); the system ta′ = (nℓ + 𝓣₀ + t𝓣₁)a + t𝓠v, v′ = 𝓡a + 𝓢v has the solution a = e^(nψ)U(k + r) with r(0) = 0, ‖r‖ ≤ C‖k‖/n and ‖v‖ ≤ Ce^(nψ)t‖k‖/n, one C for every n ≥ 1, k and 𝓣₁, 𝓠, 𝓡, 𝓢 within a bound B; U = t^(𝓣₀)(I + O(t)) is false for 0 < ρ < 1 (`control_frobenius_order`); the split into fast and slow components and Lemma B6(M) stay outside | 15 | same |
| `DSS/Proposition4.lean` | the closed forms of Proposition 4 of paper/math: 1 − z + ze^(−2τ) vanishes exactly at the τ_ℓ = Φ − iπ(ℓ + ½), simple zeros with e^(2τ_ℓ) = z/(z − 1); \|τ₀\| < π exactly when \|Φ\| < (√3/2)π, and then τ₀ and τ₋₁ are the nearest singular points (±iπ otherwise); H with principal logarithms is holomorphic along the rays to τ₀ and τ₋₁, and h_ℓ = lim H(uτ_ℓ)(1 − u)^α in closed form; x2^(1−β)h_ℓτ_ℓ^(s+½) = K_ℓx²(1 − x²)^(−1−s); the ℓ = −1 term is e^(−2 Im s (π − arg τ₋₁)) times the ℓ = 0 term for every k, below 1 exactly when Im s > 0, the conjugate of the ℓ = 0 term at s̄, and not O(1/k) relative to it; the Gamma ratio's limit; Lemma product; the hypothesis is x₋ < x < x₊ with 0.0656 < x₋ < 0.0658, 0.9978 < x₊ < 0.9979; Binet stays outside (Euler's integral is in `DSS/Proposition4Euler.lean`, Watson's lemma in `DSS/Proposition4Watson.lean`, Darboux's theorem in `DSS/DarbouxCoeff.lean` and `DSS/DarbouxH.lean`) | 8 | same |
| `DSS/Proposition4Rate.lean` | the rates of Proposition 4's steps (vi) and (iv) of paper/math: for a + b = c + d and no poles, F(k) = Γ(a + k)Γ(b + k)/(Γ(c + k)Γ(d + k)) is within exp(8‖cd − ab‖/k) − 1 of 1, and within C/k² of 1 + (cd − ab)/k, by a telescoping product; so step (vi)'s ratio Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) is 1 + s(1 − s)/(4k) + O(1/k²) for Im s ≠ 0, and no other 1/k coefficient leaves O(1/k²); step (iv)'s prefactor P(κ)(2ε)^β(1 + ε)^(−β)Γ(β) is Γ(κ)/(Γ(κ − β)κ^β) = 1 + O(ε) as ε → 0⁺ for Im β ≠ 0, and without the factor 2 it tends to 2^(−β); Binet's series past its leading order stays outside | 8 | same |
| `DSS/Proposition4Euler.lean` | step (i) of Proposition 4 of paper/math: the binomial series of (1 − u)^(−a) on ‖u‖ < 1; Euler's integral ₂F₁(a, b; c; z) = Γ(c)/(Γ(b)Γ(c − b)) ∫₀¹ t^(b−1)(1 − t)^(c−b−1)(1 − zt)^(−a) dt for ‖z‖ < 1, Re b > 0 and Re(c − b) > 0, by term-by-term integration against the Beta integral; the substitution 1 − t = e^(−2τ) with its factor 2; so y = x ₂F₁(α, β; κ; x²) = x P(κ) · 2∫₀^∞ e^(−τ/ε)G(τ) dτ for 0 < x < 1 and 0 < Re β < κ, with G = τ^(β−1)H on τ > 0; without the factor 2, or without Re(c − b) > 0, they fail; Watson's lemma (step (ii)) is in `DSS/Proposition4Watson.lean` | 8 | same |
| `DSS/Proposition4Watson.lean` | step (ii) of Proposition 4 of paper/math, Watson's lemma: ∫₀^∞ e^(−τ/ε)τ^(a−1) dτ = ε^aΓ(a) for Re a > 0; if H has a power series Σ H_mτ^m at 0, Re β > 0, G = τ^(β−1)H on τ > 0 and e^(−τ/ε₀)G is integrable on τ > 0 for one ε₀ > 0, then ∫₀^∞ e^(−τ/ε)G dτ = Σ_{m<N} H_mΓ(m + β)ε^(m+β) + O(ε^(N + Re β)) as ε → 0⁺ for every N; the proposition's G meets these hypotheses for 0 < x < 1 and Re β > 0, so with step (i) y = x P(κ)(2Σ_{m<N} H_mΓ(m + β)ε^(m+β) + O(ε^(N + Re β))); the remainder is not O(ε^(N + Re β + 1)) in general; Darboux's theorem (step (iii)) is in `DSS/DarbouxH.lean` | 8 | same |
| `DSS/DarbouxCoeff.lean` | Darboux's theorem from the coefficients alone: the coefficients A(c, n) = Ring.choose(c + n − 1, n) of (1 − u)^(−c) satisfy k n^(Re c − 1) ≤ ‖A(c, n)‖ ≤ K n^(Re c − 1) for c ∉ {1, 0, −1, …} (large n for the lower bound); sequences with ‖c_n‖Rⁿ ≤ C(n + 1)^(−σ) are closed under Cauchy products for σ > 1, and the quotient (g − g(b))/(1 − τ/b), ‖b‖ = R, is in the class s for 0 ≤ s < σ − 1; if f = (1 − τ/a)^(−α)(1 − τ/b)^(−α)E has a power series at 0, a ≠ b, ‖a‖ = ‖b‖ = R, 0 < Re α < 1 and E is holomorphic on a disc of radius R′ > R, then f_m = Σ_(c = a, b) E(c)(1 − c/c′)^(−α) Ring.choose(α + m − 1, m) c^(−m) + O(m^(Re α − 2)R^(−m)) for m ≥ 1 | 8 | same |
| `DSS/DarbouxH.lean` | step (iii) of Proposition 4 of paper/math: for 0 < x < 1 with \|Φ\| < (√3/2)π and −1 < Re s < 1, H = (1 − τ/τ₀)^(−α)(1 − τ/τ₋₁)^(−α)E near 0 with E holomorphic on the disc of radius π, E(τ_ℓ)(1 − τ_ℓ/τ_ℓ′)^(−α) = h_ℓ, and so ‖H_m − Σ_(ℓ=0,−1) h_ℓ Ring.choose(α + m − 1, m) τ_ℓ^(−m)‖ ≤ C m^(Re α − 2)‖τ₀‖^(−m) for m ≥ 1, or in the paper's form H_m = Σ_ℓ h_ℓ Γ(m + α)/(Γ(α) m!) τ_ℓ^(−m)(1 + O(1/m)); the bound fails without the ℓ = −1 term, with Ring.choose(α + m, m), or with e^(2πiα)h₀; the case \|Φ\| > (√3/2)π stays outside | 8 | same |
| `DSS/Proposition4Binet.lean` | step (iv) of Proposition 4 of paper/math, Binet's series of the prefactor: for Im β ≠ 0, Binet's representation Γ(κ)/(Γ(κ − β)κ^β) = exp(−∫₀^∞ e^(−κt)F(t) dt) for real κ > ‖β‖ + 2, with F(t) = [(e^(βt) − 1) − β(1 − e^(−t))]/(t(1 − e^(−t))) analytic on \|t\| < 2π, by Frullani's integral; with Watson's lemma, the prefactor Q(ε) = P(κ)(2ε)^β(1 + ε)^(−β)Γ(β) is Σ_{j<N} b_jε^j + O(ε^N) as ε → 0⁺ for every N, with b₀ = 1, b₁ = −β(β + 1) and ‖b_j‖ ≤ D j!/r^j for every 0 < r < π (the formal exponential keeps a Gevrey bound); b₁ is not −β(β + 1)/2, the step of the integral needs the term β(1 − e^(−t)) of F, and F is not analytic at 2πi | 8 | same |
| `DSS/Proposition4Product.lean` | step (v) of Proposition 4 of paper/math and eq:prop4: asymptotic series at 0⁺ multiply by the Cauchy product and have unique coefficients; y = x ₂F₁(α, β; κ; x²) has the asymptotic series Σ y_kε^k with y_k = K₀(c * a)_k, K₀ = x2^(1−β)/Γ(β), a_m = H_mΓ(m + β) and c Binet's series times the binomial series of (1 + ε)^β, with ‖c_j‖ ≤ D j!/r^j for every r < π; for \|Φ\| < (√3/2)π, Im s ≠ 0 and −1 < Re s < 1, ‖y_k − M_k‖ ≤ C‖M_k‖/k for every k ≥ 1, with M_k = T₀(k) + T₋₁(k) the two terms of eq:prop4, which cannot cancel since their weight is not 1; eq:prop4 without the ℓ = −1 term is false, and so is eq:prop4 with K and K′ both multiplied by 2^(s/2) | 8 | same |
| `DSS/Route3Head.lean`, `DSS/Route3HeadData.lean` | the head (§11): every saved upper end of H_μ(ν), odd ν = 3..99, is at most Λ e^{0.736ν}, and with the tail so is the whole sum, by `decide +kernel`; the enclosures are `HeadEnclOK`, written by `tools/export_route3_head.py` | 21 | same |
| `DSS/Route3Ball.lean`, `DSS/Route3HeadKernel.lean`, `DSS/Route3HeadB7.lean`, `DSS/Route3HeadBound.lean`, `DSS/Route3HeadChecks.lean` | the head (§11) without `HeadEnclOK`: fixed-point complex balls, the head evaluated on them in the kernel for odd ν below 21, 19 and 31, lemma B7's closed form from there on; H_μ(ν) ≤ Λ^head e^{0.736ν} for every odd ν ≥ 3, and the whole sum given the tail | 21 | same |
| `DSS/Route3Linear.lean`, `DSS/Route3Whole.lean` | ΔR_j/K_ν is linear in the amplitudes when only products of degree 1 are kept, so ΔR_j(p) = p ΔR_j(1) for §10's model; for every odd ν ≥ 3 and complex p, ‖ΔR_j‖ ≤ C_μ\|p\|ν/j² from j₀ on, the head is at most Λ^head \|p\| e^{0.736ν}, and Σ_j ‖ΔR_j/K_ν‖ converges and is at most Λ^whole \|p\| e^{0.736ν}; both fail without \|p\|, and linearity fails without the degree filter | 21 | same |

The #1130 files state each identity in jet variables (each partial derivative at the point an independent number, the
equations and their differential consequences hypotheses) and prove each hand-written derivative to be the true one.
Every identity and derivative lemma has a control, a mutated statement proved false at a point that meets its
hypotheses (the theorems named `*_control`).

Each instance proves: every C¹ map whose enclosures are the saved ones has exactly one zero in the box, and its
Jacobian is invertible there. That the enclosures belong to the selection map (`EnclOK`) is the validated integration
(arb, CAPD) outside Lean. `tools/export_krawczyk.py` writes the instances from the saved runs as exact rationals.

For M = 3 and 5 the enclosures are those of the preconditioned products Y g(0) and Y Dg over the chart box, formed by
`certify_M.py` and `certify_M2.py` in arb (at M = 5 with the second-order chart of A_M2.md), so that step is part of
`EnclOK` too. Lean checks the final row test and proves that it implies the conclusion. `check` does not read Y; that
`Yg` and `YJ` are the products with the file's Y is part of `EnclOK`, and the exporter asserts it exactly
(`DSS/NonVacuous.lean` proves det Y ≠ 0 and that each instance's hypotheses can be met).

The excited M = 3 zeros (#1079) have instances `M3exc1` and `M3exc2` (with `Wide` controls and non-vacuity in
`DSS/NonVacuous.lean`), from the box and point runs in the raw-data repository. Their `EnclOK` rests on `certify_M.py`
at `CERTIFY_M_NTAY=28 CERTIFY_M_NJAC=16` (branch `feat/certify-excited`). From the repository root, with the raw-data
repository cloned beside it (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`):

    D=../choptuik-large-d-raw/I1079-macm3/levers/data python3 lean/tools/export_krawczyk.py certM
    $D/A_M_box_M3x1E2_h1e-12_w1e-13.json M3exc1 lean/DSS/M3exc1.lean \ --point=$D/A_M_point_M3x1E2.json
    --proof=solver/proof --label="raw I1079-macm3/levers/data (choptuik-large-d-raw 143d4d5b)"
    # M3exc2: raw I1081-dh610/record_c/A_M_box_M3x2E2_h1e-13_w1e-13.json and its A_M_point_M3x2E2.json (label
    # "raw I1081-dh610/record_c (choptuik-large-d-raw b4b2b018)"), the certificate of record (#1081); the controls
    # with --widen=1000000

The review covers both excited zeros (#1081, finding 15 of `notes/EXCITED_REVIEW_1079.md`). `review/regen_check.sh` and
`review/reproduce.py` read the raw-data clone when given it (the third argument, `--raw=`); without it they do what they
did before. `review/Mutations.lean` applies the `m3_*` mutations to both instances. At `M3exc2` a transposed YJ and a
swapped w pass `check`: its four half-widths are all 1e-13 (swapping equal ones changes nothing), and I − YJ has
row sums at most 0.047 and column sums at most 0.045, so the transposed matrix gives nearly the same row test. At
`M3cert` (w₀/w₂ = 2.5e5) and `M3exc1` (10) the weights w_j/w_i make the row test asymmetric, and both fail. The
mutations `m3exc2_YJ_columns_swapped` and `m3exc2_w2_widened` test the same part of `check` (the row sums of
I − YJ weighted by w_j/w_i) and fail at both zeros. Only a comparison with the source (`reproduce.py all --raw=…`)
catches a transposed YJ at `M3exc2`.

Checks (the independent review of #1077, `notes/LEAN_REVIEW_1077.md`), from the repository root unless stated:

    cd lean && python3 review/reproduce.py all            # each instance from its source by two routes; PASS cd lean &&
    python3 review/reproduce.py controls       # 23 mutations of Y, YJ, J, g, w: all fire cd lean && python3
    review/reproduce.py all --raw=../../choptuik-large-d-raw      # and M3exc1, M3exc2 from the raw-data clone cd lean
    && python3 review/reproduce.py controls --raw=../../choptuik-large-d-raw # 44 mutations (21 at the excited zeros)
    bash lean/review/regen_check.sh WORKDIR [PYTHON]       # the exporter regenerates the 8 files byte for byte bash
    lean/review/regen_check.sh WORKDIR PYTHON RAW     # and, from the raw-data clone RAW, the 4 excited files (12) cd
    lean/review && python3 planted.py WORKDIR          # a planted affine map through the capd path cd lean && lake env
    lean review/Mutations.lean        # 41 mutated instances decided by the kernel (exit 0) cd lean && lake env lean
    review/MustFail.lean         # must fail (7 errors) cd lean && lake env lean review/Axioms1130.lean       # #1130:
    every theorem uses propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1130.lean     #
    #1130: must fail (5 errors) cd lean && lake env lean review/Axioms1133.lean       # #1133: every theorem uses
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1133.lean     # #1133: must fail (9
    errors) cd lean && lake env lean review/Axioms1135.lean       # #1135: every theorem uses propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1135.lean     # #1135: must fail (23 errors) cd lean && lake env
    lean review/Axioms1135b.lean      # #1135 row 21: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135b.lean    # #1135 row 21: must fail (41 errors) cd lean && lake env lean review/Axioms1135c.lean
    # #1135 rows 2-5: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135c.lean    #
    #1135 rows 2-5: must fail (61 errors) cd lean && lake env lean review/Axioms1135d.lean      # #1135 row 5,
    connection: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135d.lean    # #1135 row
    5, connection: must fail (34 errors) cd lean && lake env lean review/Axioms1135e.lean      # #1135 row 5, selection:
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135e.lean    # #1135 row 5,
    selection: must fail (37 errors) cd lean && lake env lean review/Axioms1135ga.lean     # #1135 row 5, Euler, A and
    Gauss's sum: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135ga.lean   # #1135 row
    5, Euler, A and Gauss's sum: must fail (27 errors) cd lean && lake env lean review/Axioms1135bi.lean     # #1135 row
    8, Binet's series, step (iv): propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135bi.lean   # #1135 row 8, step (iv), the formal exponential: must fail (19 errors) cd lean && lake
    env lean review/MustFail1135bj.lean   # #1135 row 8, step (iv), Binet's density: must fail (29 errors) cd lean &&
    lake env lean review/MustFail1135bk.lean   # #1135 row 8, step (iv), representation and series: must fail (27
    errors) cd lean && lake env lean review/Axioms1135pa.lean     # #1135 row 8, step (v) and eq:prop4: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135pa.lean   # #1135 row 8, step (v), series
    and the bound on c: must fail (15 errors) cd lean && lake env lean review/MustFail1135pb.lean   # #1135 row 8, step
    (v), y's series and nonvanishing: must fail (17 errors) cd lean && lake env lean review/MustFail1135pc.lean   #
    #1135 row 8, step (vi) and eq:prop4: must fail (18 errors) cd lean && lake env lean review/Axioms1135f.lean      #
    #1135 row 11: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135f.lean    # #1135
    row 11: must fail (16 errors) cd lean && lake env lean review/Axioms1135g.lean      # #1135 row 19: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135g.lean    # #1135 row 19: must fail (34
    errors) cd lean && lake env lean review/Axioms1135h.lean      # #1135 row 20: propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1135h.lean    # #1135 row 20: must fail (44 errors) cd lean && lake env lean
    review/Axioms1135i.lean      # #1135 row 22: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135i.lean    # #1135 row 22: must fail (24 errors) cd lean && lake env lean review/Axioms1135j.lean
    # #1135 row 23: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135j.lean    # #1135
    row 23: must fail (59 errors) cd lean && lake env lean review/Axioms1135k.lean      # #1135 row 7: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135k.lean    # #1135 row 7: must fail (51
    errors) cd lean && lake env lean review/Axioms1135l.lean      # #1135 row 10: propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1135l.lean    # #1135 row 10: must fail (56 errors) cd lean && lake env lean
    review/Axioms1135m.lean      # #1135 row 12: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135m.lean    # #1135 row 12: must fail (15 errors) cd lean && lake env lean review/Axioms1135n.lean
    # #1135 row 13: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135n.lean    # #1135
    row 13: must fail (37 errors) cd lean && lake env lean review/Axioms1135o.lean      # #1135 row 14: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135o.lean    # #1135 row 14: must fail (78
    errors) cd lean && lake env lean review/Axioms1135p.lean      # #1135 row 9: propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1135p.lean    # #1135 row 9: must fail (47 errors) cd lean && lake env lean
    review/Axioms1135q.lean      # #1135 row 16: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135q.lean    # #1135 row 16: must fail (72 errors) cd lean && lake env lean review/Axioms1135u.lean
    # #1135 row 16 part B: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135u.lean    #
    #1135 row 16 part B, ψ, F, C₂: must fail (64 errors) cd lean && lake env lean review/MustFail1135v.lean    # #1135
    row 16 part B, C₃: must fail (41 errors) cd lean && lake env lean review/Axioms1135x.lean      # #1135 row 16 part
    B, C₃ at §6.5's ω: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135x.lean    #
    #1135 row 16 part B, C₃ at §6.5's ω: must fail (17 errors) cd lean && lake env lean review/Axioms1135w.lean      #
    #1135 row 21, r_j: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135w.lean    #
    #1135 row 21, r_j: must fail (33 errors) cd lean && lake env lean review/Axioms1135zv.lean     # #1135 row 21, the
    head enclosures: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135zv.lean   # #1135
    row 21, the head: the balls, their operations and ω: must fail (41 errors) cd lean && lake env lean
    review/MustFail1135zw.lean   # #1135 row 21, the head: the lists of balls and the recursion's factors: must fail (42
    errors) cd lean && lake env lean review/MustFail1135zx.lean   # #1135 row 21, the head: convolutions, de-mixing, ψ
    and the sums: must fail (23 errors) cd lean && lake env lean review/MustFail1135zy.lean   # #1135 row 21, the head:
    the per-term bounds past the head: must fail (31 errors) cd lean && lake env lean review/MustFail1135zz.lean   #
    #1135 row 21, the head bound: must fail (28 errors) cd lean && lake env lean review/Axioms1135wa.lean     # #1135
    row 21, the linearity in p and the whole sum: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135wa.lean   # #1135 row 21, the linearity in p: must fail (19 errors) cd lean && lake env lean
    review/MustFail1135wb.lean   # #1135 row 21, the tails for every p, the join and the whole sum: must fail (17
    errors) cd lean && lake env lean review/Axioms1135y.lean      # #1135 row 6, def:Mmodel's projection: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135y.lean    # #1135 row 6, def:Mmodel's
    projection: must fail (48 errors) cd lean && lake env lean review/Axioms1135z.lean      # #1135 row 13, B5.1 (3)–(4)
    and κ: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135z.lean    # #1135 row 13,
    B5.1 (3)–(4) and κ: must fail (45 errors) cd lean && lake env lean review/Axioms1135za.lean     # #1135 row 11,
    Lemma B2(M): propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135za.lean   # #1135 row
    11, Lemma B2(M): must fail (46 errors) cd lean && lake env lean review/Axioms1135zb.lean     # #1135 row 7,
    Proposition 3's (i), (iii): propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135zb.lean   # #1135 row 7, Proposition 3's (i), (iii): must fail (36 errors) cd lean && lake env
    lean review/Axioms1135zc.lean     # #1135 row 21, the split: propext, Classical.choice, Quot.sound cd lean && lake
    env lean review/MustFail1135zc.lean   # #1135 row 21, the split: must fail (45 errors) cd lean && lake env lean
    review/Axioms1135zd.lean     # #1135 row 8, the rates of steps (vi) and (iv): propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1135zd.lean   # #1135 row 8, the rates of steps (vi) and (iv): must fail (50
    errors) cd lean && lake env lean review/Axioms1135ze.lean     # #1135 row 8, Euler's integral, step (i): propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135ze.lean   # #1135 row 8, Euler's integral,
    step (i): must fail (26 errors) cd lean && lake env lean review/Axioms1135zf.lean     # #1135 row 8, Watson's lemma,
    step (ii): propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135zf.lean   # #1135 row
    8, Watson's lemma, step (ii): must fail (26 errors) cd lean && lake env lean review/Axioms1135zg.lean     # #1135
    row 11, Lemma B2(M), the real system: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135zg.lean   # #1135 row 11, Lemma B2(M), the real system: must fail (44 errors) cd lean && lake env
    lean review/Axioms1135zh.lean     # #1135 row 7, ⟨F²⟩ and the profile of (i): propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1135zh.lean   # #1135 row 7, ⟨F²⟩ and the profile of (i): must fail (14
    errors) cd lean && lake env lean review/Axioms1135zi.lean     # #1135 row 21, B6's weight W: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135zi.lean   # #1135 row 21, B6's weight W:
    must fail (27 errors) cd lean && lake env lean review/Axioms1135zj.lean     # #1135 row 21, hC's family ν of μ = ν:
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135zj.lean   # #1135 row 21, hC's
    family ν of μ = ν: must fail (35 errors) cd lean && lake env lean review/Axioms1135zk.lean     # #1135 row 21, hC's
    other six families: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135zk.lean   #
    #1135 row 21, hC: shared lemmas, controls' lemmas, μ = ν − 2: must fail (42 errors) cd lean && lake env lean
    review/MustFail1135zl.lean   # #1135 row 21, hC: μ = ν and μ = ν + 2: must fail (52 errors) cd lean && lake env lean
    review/MustFail1135zm.lean   # #1135 row 21, hC: μ = ν − 2's cover rows: must fail (42 errors) cd lean && lake env
    lean review/MustFail1135zn.lean   # #1135 row 21, hC: μ = ν's cover rows: must fail (54 errors) cd lean && lake env
    lean review/MustFail1135zo.lean   # #1135 row 21, hC: μ = ν + 2's cover rows: must fail (78 errors) cd lean && lake
    env lean review/Axioms1135zp.lean     # #1135 row 8, Darboux's theorem, step (iii): propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1135zp.lean   # #1135 row 8, Darboux's theorem in general: must
    fail (52 errors) cd lean && lake env lean review/MustFail1135zq.lean   # #1135 row 8, step (iii) for H: must fail
    (31 errors) cd lean && lake env lean review/Axioms1135r.lean      # #1135 row 10 (c): propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1135r.lean    # #1135 row 10 (c): must fail (51 errors) cd lean
    && lake env lean review/Axioms1135zr.lean     # #1135 row 7, (iii) at every WKB order: propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1135zr.lean   # #1135 row 7, (iii) at every WKB order, sections
    1-3: must fail (26 errors) cd lean && lake env lean review/MustFail1135zs.lean   # #1135 row 7, (iii) at every WKB
    order, sections 4-5: must fail (34 errors) cd lean && lake env lean review/Axioms1135zt.lean     # #1135 row 11,
    Lemma B2(M), the real kernel and eigenvectors: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1135zt.lean   # #1135 row 11, the real fields, [c ·] and the basis map: must fail (17 errors) cd lean
    && lake env lean review/MustFail1135zu.lean   # #1135 row 11, the eigen-equations, the kernel, the basis and the
    controls' lemmas: must fail (22 errors) cd lean && lake env lean review/Axioms1135s.lean      # #1135 row 15:
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135s.lean    # #1135 row 15: must
    fail (41 errors) cd lean && lake env lean review/Axioms1135ba.lean     # #1135 row 15, Lemma B6′ in full: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135ba.lean   # #1135 row 15, the Volterra
    equation: must fail (10 errors) cd lean && lake env lean review/MustFail1135bb.lean   # #1135 row 15, the
    transport's U: must fail (7 errors) cd lean && lake env lean review/MustFail1135bc.lean   # #1135 row 15, t^(𝓣₀) for
    a diagonalizable 𝓣₀: must fail (8 errors) cd lean && lake env lean review/MustFail1135bd.lean   # #1135 row 15, the
    solution and its bounds: must fail (8 errors) cd lean && lake env lean review/Axioms1135t.lean      # #1135 row 8:
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1135t.lean    # #1135 row 8: must fail
    (81 errors) cd lean && lake env lean review/Axioms1305.lean       # #1305 row 7, Proposition 3 with bounded tails:
    propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1305.lean     # #1305 row 7,
    Proposition 3 with bounded tails: must fail (28 errors) cd lean && python3 review/sympy_1305.py              #
    #1305: the closed forms of the two controls, by sympy; exit 0 (`--mutate=closed_h4` and five more: exit 1) cd lean
    && lake env lean review/Axioms1308.lean       # #1308 row 25, the echo profile's closed forms: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1308.lean     # #1308 row 25, the echo
    profile's closed forms: must fail (32 errors) cd lean && python3 review/sympy_1308.py              # #1308: the six
    forms and the three equations of row 25, by sympy; exit 0 (`--mutate=sign_q` and six more: exit 1) cd lean && lake
    env lean review/Axioms1308b.lean      # #1308 row 28, EEG's equations as E1-E4: propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1308b.lean    # #1308 row 28, EEG's equations as E1-E4: must fail
    (26 errors) cd lean && python3 review/sympy_1308b.py             # #1308: the map of row 28 in jet variables, by
    sympy; exit 0 (`--mutate=eps` and five more: exit 1) cd lean && lake env lean review/Axioms1309.lean       # #1309
    row 27, Lemma R: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1309.lean     # #1309
    row 27, Lemma R: must fail (35 errors) cd lean && python3 review/numeric_1309.py            # #1309: the algebra of
    Lemma R on random matrices, by numpy; exit 0 (`--mutate=drop_schur` and two more: exit 1) cd lean && lake env lean
    review/Axioms1310.lean       # #1310 row 27, the existence of f^r in Lemma R: propext, Classical.choice, Quot.sound
    cd lean && lake env lean review/MustFail1310.lean     # #1310 row 27, the existence of f^r in Lemma R: must fail (8
    errors) cd lean && python3 review/numeric_1310.py            # #1310: the fiber map, its inverse, f^r by Newton and
    the derivative of r_1 on random maps, by numpy; exit 0 (`--mutate=drop_Winv` and four more: exit 1) cd lean && lake
    env lean review/Axioms1311.lean       # #1311 row 40, the J–M relation: propext, Classical.choice, Quot.sound cd
    lean && lake env lean review/MustFail1311.lean     # #1311 row 40, the J–M relation: must fail (7 errors) cd lean &&
    python3 review/numeric_1311.py             # #1311: the bordered determinant, Jacobi's formula, rank-one adjugate
    and det J on random matrices, by numpy; exit 0 (`--mutate=sign_b` and three more: exit 1) cd lean && lake env lean
    review/Axioms1311b.lean      # #1311 row 41, the momentum constraint along E1-E4: propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1311b.lean    # #1311 row 41, the momentum constraint along
    E1-E4: must fail (6 errors) cd lean && python3 review/sympy_1311.py              # #1311: x M' = -(n-1) b M and K' =
    0 along E1-E4, and the jet formulas, by sympy; exit 0 (`--mutate=sign` and three more: exit 1) cd lean && lake env
    lean review/Axioms1312.lean       # #1312 row 48, the weak directions and the grip on Δ: propext, Classical.choice,
    Quot.sound cd lean && lake env lean review/MustFail1312.lean     # #1312 row 48, the weak directions and the grip on
    Δ: must fail (22 errors) cd lean && python3 review/numeric_1312.py             # #1312: the identity, the bounds and
    the invariance, exactly over ℚ with rational singular values (sympy, mpmath for σ₁(J T)); exit 0
    (`--mutate=sigma_sq` and five more: exit 1) cd lean && lake env lean review/Axioms1312b.lean      # #1312 row 43,
    the scaling symmetry and the centre's indicial matrix: propext, Classical.choice, Quot.sound cd lean && lake env
    lean review/MustFail1312b.lean    # #1312 row 43, the scaling symmetry and the centre's indicial matrix: must fail
    (14 errors) cd lean && python3 review/sympy_1312.py              # #1312: the scaling of E1-E4 (jets and an exact
    solution), the indicial matrix of E3, E4 and its determinant, and the operators with flipped signs, by sympy; exit 0
    (`--mutate=scale_c` and three more: exit 1) cd lean && lake env lean review/Axioms1312c.lean      # #1312 row 46,
    the n-monotonicity of B8's constants: propext, Classical.choice, Quot.sound cd lean && lake env lean
    review/MustFail1312c.lean    # #1312 row 46, the n-monotonicity of B8's constants: must fail (11 errors) cd lean &&
    python3 review/numeric_1312c.py            # #1312: Lemma W on random sums, rho_max decreasing, sums with e <= 0,
    and Z_B = 0.0085, by mpmath; exit 0 (`--mutate=W_minus_one` and three more: exit 1) cd lean && lake env lean
    review/Axioms1312d.lean      # #1312 row 43, the rational dependence of the centre coefficients on n: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1312d.lean    # #1312 row 43, the rational
    dependence of the centre coefficients on n: must fail (32 errors) cd lean && python3 review/sympy_1312d.py
    # #1312: the centre solution of E1-E4 order by order for symbolic n and a, its residuals, the order-j determinants
    and the poles in n, by sympy; exit 0 (`--mutate=coupling` and `allowed`: exit 1) cd lean && lake env lean
    review/Axioms1313.lean       # #1313 row 42, Lemmas O, L, C and Identity H: propext, Classical.choice, Quot.sound cd
    lean && lake env lean review/MustFail1313.lean     # #1313 row 42, Lemmas O, L, C and Identity H: must fail (20
    errors) cd lean && lake env lean review/Axioms1313b.lean      # #1313 row 49, Kol's exponents: propext,
    Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1313b.lean    # #1313 row 49, Kol's exponents:
    must fail (15 errors) cd lean && lake env lean review/Axioms1313c.lean      # #1313 row 50, the explicit
    Keller–Segel profile: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1313c.lean    #
    #1313 row 50, the explicit Keller–Segel profile: must fail (17 errors) cd lean && lake env lean
    review/Axioms1313d.lean      # #1313 row 51, two free-field facts: propext, Classical.choice, Quot.sound cd lean &&
    lake env lean review/MustFail1313d.lean    # #1313 row 51, two free-field facts: must fail (6 errors) cd lean &&
    python3 review/numeric_1313.py             # #1313: Lemmas O and L by the closure of the three reasons for M = 1, 3,
    5, 7 (min k + |h| = 2M + 4, 2M + 2 for amp_trunc, D = {k + |h| ≥ T}), Lemma C on random increments, Identity H by
    Newton and Gauss–Legendre in mpmath; exit 0 (`--mutate=out_low` and eight more: exit 1) cd lean && python3
    review/sympy_1313.py              # #1313: Kol's series to n⁻⁹ by sympy and by a fixed point, the bound 1032/n⁴ and
    the limit −448, the Keller–Segel residuals by sympy, C(1, s) as the light-cone coefficient of 2F1 and the binomial
    series by mpmath; exit 0 (`--mutate=coef80` and seven more: exit 1) cd lean && lake env lean review/Axioms1314.lean       # #1314 row 47, Lemma G, the gluing: propext, Classical.choice, Quot.sound cd lean && lake env lean review/MustFail1314.lean     # #1314 row 47, Lemma G, the gluing: must fail (7 errors) cd lean && python3 review/numeric_1314.py             # #1314: Lemma G on y' = 1/(2y) by Runge–Kutta on a chain of tiles with connected meeting sets and on two tiles meeting in two components; exit 0 (`--mutate=skip_conn`, `bad_q` and `ode`: exit 1) cd lean && lake env lean review/Theorems.lean
    # the library's 2986 theorems, as Lean lists them (exit 0) cd lean && lake env lean review/Axioms1135cov.lean    #
    #1135, the 40 theorems no other Axioms file prints: propext, Classical.choice, Quot.sound cd lean && python3
    review/ci_review.py                # all of the review files above, judged; every theorem printed, and broken or
    listed in review/coverage.txt; with controls (CI)
