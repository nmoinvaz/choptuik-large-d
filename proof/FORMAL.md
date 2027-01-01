# Formal verification: parallels with anthropics/formal-math

This page compares this project with [anthropics/formal-math](https://github.com/anthropics/formal-math), Anthropic's
repository of machine-checked Lean 4 formalizations. It asks three questions:

- which of our results could be stated and proved in Lean 4 with Mathlib;
- how the computer-assisted certificate of layer A ([A_certify.md](A_certify.md)) could be connected to a proof
  assistant;
- what we can adopt from how that repository presents AI-written mathematics.

It was written by Claude on 21 October 2026, from formal-math at commit
[`e1a4e65`](https://github.com/anthropics/formal-math/tree/e1a4e6508154ea59f030480661590a9fe3018011) (5 October 2026) and
from Mathlib at tag `v4.33.1`, the pin of formal-math's newer project. **Nothing on this page was compiled.** The Lean
blocks are sketches, and the effort estimates are judgements, not measurements.

Where this page cites Propositions 1 to 5, Lemmas B1 to B8, `def:Mmodel` or `eq:prop4` of paper/math, it means the text
at [f70a10564](https://github.com/nmoinvaz/choptuik-large-d/blob/f70a105644d920e262c93007ddc9cdfab6ada317/paper/math/main.tex).
The present math paper has its own numbers.

Contents

- [1. What formal-math is](#1-what-formal-math-is)
- [2. Three parallels in brief](#2-three-parallels-in-brief)
- [3. Candidate formalizations](#3-candidate-formalizations)
- [4. The certificate and a proof assistant](#4-the-certificate-and-a-proof-assistant)
- [5. Recommended first target](#5-recommended-first-target)
- [6. Methodological lessons](#6-methodological-lessons)
- [7. Outside contributions](#7-outside-contributions)
- [8. Scope of this note](#8-scope-of-this-note)

## 1. What formal-math is

**Purpose.** formal-math collects self-contained Lean 4 / Mathlib projects, "machine-checked Lean 4 formalizations
published by Anthropic" ([root README](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/README.md)),
each a companion to a recent research paper.

- For zeta23 the record is explicit: Claude wrote all the Lean, and the paper's authors directed the formalization,
  reviewed its outputs and wrote no Lean by hand
  ([zeta23/README.md](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/README.md),
  "Provenance and attribution";
  [zeta23/formalization.yaml](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/formalization.yaml),
  `automation`).
- 3sum-apsp carries Anthropic copyright headers but, in the files read here, does not say who wrote the Lean.

There are two projects at this commit:

| Project | Paper | What is proved | Toolchain |
|---|---|---|---|
| `zeta23/` | Alpöge–Furman, arXiv:2608.13637 (analytic number theory) | At least 2/3 of the zeros of ζ are simple and on the critical line, and at least 5/6 are distinct. The same holds for primitive Dirichlet L-functions, with Montgomery–Taylor-window constants. Every analytic input is proved over Mathlib: Weil's explicit formula, Riemann–von Mangoldt, Stirling for Γ′/Γ on vertical lines, Montgomery–Vaughan. The theorems have no hypotheses and use only the three standard axioms. | Lean `v4.33.0-rc2` |
| `3sum-apsp/` | Alman–Vassilevska Williams, arXiv:2610.06783 (algorithms) | Word-RAM programs with proved running times: 3SUM in $`O(n^{1.9992})`$, APSP and the (min,+)-product in $`O(n^{2.99942})`$, and further items of the paper one by one. The five headline claims sit in a 139-line file that imports nothing, not even Mathlib. | Lean `v4.33.1` |

**Conventions.**

- **Trusted statements, untrusted proofs.** Each project follows the layout of the [Palomar registry](https://palomar-registry.org/)
  template:
  - `Challenge.lean` holds the theorem statements, imports only Mathlib, and leaves every proof as `sorry`. This is
    what a reader audits.
  - `Solution.lean` restates them and proves them by delegating to the library.
  - `comparator.json` lists the theorem names and the permitted axioms.

  [leanprover/comparator](https://github.com/leanprover/comparator) builds both sides in a sandbox and checks three
  things: that each solution states exactly its challenge statement, that only `propext`, `Classical.choice` and
  `Quot.sound` are used, and that the proofs replay in Lean's kernel and in the independent `nanoda` kernel. CI runs
  this on every changed project and fails on any `sorry` outside the challenge files
  ([`.github/workflows/lean-projects.yml`](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/.github/workflows/lean-projects.yml),
  [`.github/scripts/comparator-check.sh`](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/.github/scripts/comparator-check.sh)).
- **Metadata.** `zeta23/formalization.yaml` (format v0.4) records:
  - sources and authors ("Claude");
  - automation ("autonomous"; humans chose the targets and reviewed);
  - `fidelity.divergences`: how each informal statement was rendered, for example "liminf ≥ c" as an ε-form;
  - review status ("author-verified", plus cold reads of the statements by Claude instances with no project context);
  - an alignment table from paper statement to Lean name to status.
- **Audit record.** [zeta23/AUDIT.md](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/AUDIT.md)
  records, revision by revision:
  - the exact commands;
  - verbatim `#print axioms` output;
  - Comparator runs, with their run-mode caveats ("executed without the landrun sandbox", "nanoda off");
  - what was *not* run ("No full build or Comparator run was performed for this revision").
- **Minimal trusted text and explicit gaps.** [3sum-apsp/README.md](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/3sum-apsp/README.md)
  has three sections: "What a reader must trust", "What is not proved" and "Where the Lean text departs from the paper".
  Departures are also flagged in the statements by comments beginning `NOTE`.
- **Kernel-only computation.** Numerical facts are checked with `decide +kernel`, never with `native_decide` (which
  would add an axiom that Comparator rejects).

**The numerical-certificate pattern.** The closest thing in formal-math to our layer A is `zeta23/Zeta23/PairCeiling/`,
the "bandwidth-one ceiling" ([NumericCert.lean](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/Zeta23/PairCeiling/NumericCert.lean),
[LawN256.lean](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/Zeta23/PairCeiling/LawN256.lean),
[CeilingLaw256.lean](https://github.com/anthropics/formal-math/blob/e1a4e6508154ea59f030480661590a9fe3018011/zeta23/Zeta23/PairCeiling/CeilingLaw256.lean)).
It works as follows.

1. A form factor S(j), j = 1…256, is enclosed outside Lean by 70-digit interval arithmetic. The enclosures come from an
   exact-rational certificate file, identified by its sha256 and "available from the authors".
2. Lean has a checker `check : CertData → Bool` that uses only integer arithmetic, at a common scale $`K = 2^{140}`$.
3. A soundness theorem `cert_of_check` says: if `check d = true`, then for *every* real sequence inside the enclosures
   the bounds hold.
4. The instance `check LawN256 = true` is proved by `decide +kernel`.
5. The final theorems carry one displayed hypothesis, `EnclOK`: that the true S lies in the enclosures. Everything
   downstream of the enclosures is kernel-checked.

Because of that hypothesis, these theorems are audited with `#print axioms` but kept out of the Comparator configuration
submitted to Palomar. This is the template for §4–5 below.

**Reusable pieces.** zeta23 also proves things our programme needs and Mathlib lacks:

- a digamma series and a Weierstrass product for 1/Γ (`Zeta23/GammaFacts/Series.lean`);
- complex Stirling asymptotics for ψ on vertical lines (`Zeta23/Analytic/Stirling.lean`,
  `GammaFacts/StirlingVert.lean`);
- a weighted argument principle on rectangles (`Zeta23.Analytic.rectangleIntegral'_mul_logDeriv`, used in
  `Zeta23/RvM/`).

They are Apache-2.0 and could be ported with attribution, as zeta23 itself ported files from PrimeNumberTheoremAnd.

**Contributions.** Both project READMEs say: "Research artifact. Not maintained and not accepting contributions." See
§7.

**Text addressed to AI agents.** None was found in the repository. The files mention Claude only as the author of the
Lean code.

## 2. Three parallels in brief

1. **Computer-assisted certificates with a displayed hypothesis.** PairCeiling and our M = 1 certificate have the same
   architecture: rigorous enclosures computed outside the prover, then a finite test. The final Krawczyk step of
   A_certify §9 can move into the Lean kernel exactly as PairCeiling's row checks did. The enclosure step becomes an
   `EnclOK` hypothesis, produced independently by `validated_int.py` (arb) and by the CAPD re-check (A_certify.md §10).
   This is the most valuable parallel (§4–5).
2. **An unconditional formal core.** Several of our results are algebraic or special-function identities that Mathlib
   can already express: Proposition 1's parity induction, Proposition 2's reduction to Gauss's equation, the duplication
   identity, and the series and symmetry identities behind λ∞ = 2. Mathlib `v4.33.1` now has ₂F₁ as a power series, the
   digamma function, Pochhammer symbols and Legendre's duplication formula. These could become Palomar-style
   Challenge/Solution pairs with no hypotheses (§3).
3. **How claims are stated and audited.** formal-math separates "what a reader must trust" from "why it holds", records
   per statement how faithfully it renders the source, and keeps an audit log of exactly what was run. PROOF.md's
   "proved / cited / reduced" labels and the README's "How this work was done" are the same instinct in prose. Several
   of their devices can be adopted without writing any Lean (§6).

## 3. Candidate formalizations

Effort: **S** = days of agent work, under about 300 lines of Lean. **M** = weeks, a few hundred to a few thousand lines.
**L** = months, including theory that belongs in Mathlib. **XL** = a formalization research project of its own.
Prerequisites were checked by name against Mathlib `v4.33.1` (file names, and theorem names in the files listed in §8);
"missing" means not found there.

| # | Result (where) | What the Lean statement would say | Present in Mathlib v4.33.1 | Missing | Effort | Value |
|---|---|---|---|---|---|---|
| 1 | Inner linear constant (PROOF.md §2; README, inner problem) | $`2^{-s-1/2}/(\Gamma(\alpha)\Gamma(\beta)) = 1/(\sqrt{2\pi}\,\Gamma(1+s))`$ for every $`s \in \mathbb C`$, with α = (1+s)/2, β = α + 1/2 | `Complex.Gamma_mul_Gamma_add_half`, `Complex.cpow_add` | nothing | S (hours), done (#1077, `DSS/InnerConstant.lean`) | low as mathematics; high as the first end-to-end run of a Palomar-layout project here (§5) |
| 2 | Proposition 2, "C(n,s) is finite and non-zero" | for n ≥ 2 (Lean's statement: every n), real ω ≠ 0, odd μ, s = iμω: no Γ argument in C(n,s) is a pole, and C(n,s) ≠ 0 | `Complex.Gamma_ne_zero` | nothing | S, done (#1135) | low: the substance of Proposition 2 is the connection formula (row 5) |
| 3 | Proposition 2, the reduction | the first-order system with c = b = 1 implies the second-order equation for y = p − m; y = x w(x²) turns it into Gauss's equation with α, β, κ = (n+1)/2; the formula for p + m | `HasDerivAt` calculus, `field_simp`, `ring` | nothing | S–M, done (#1135) | medium: pins down the algebra behind C(n,s) |
| 4 | Proposition 2, the solution | $`y = x\,{}_2F_1(\alpha,\beta;\kappa;x^2)`$ solves that equation on 0 \< x \< 1 | `ordinaryHypergeometric` (series, radius 1), power-series calculus | the hypergeometric differential equation for `₂F₁` | M, done (#1135) | medium; also a natural contribution to Mathlib |
| 5 | Proposition 2, the light-cone coefficient | the connection formula (A&S 15.3.6), hence y is not analytic at x = 1 and the coefficient of $`(1-x^2)^{n/2-1-s}`$ is C(n,s) | ₂F₁ series, Gamma, Beta integral | Gauss's sum ₂F₁(a,b;c;1), Euler's integral, continuation of ₂F₁ to z = 1, connection formulas | L; done (#1135): the connection formula with the coefficient C(n,s), the limit and its uniqueness, the selection at x = 0, and Euler's transformation, the first coefficient and Gauss's sum (which Proposition 2 does not use) | high (a headline result), but most of the work is Mathlib infrastructure |
| 6 | Proposition 1 (and Lemma B1(M), adding the projection $`P_M`$) | Take a commutative ℚ-algebra R with a derivation $`\partial_\theta`$ and an odd/even-harmonic grading; this abstracts smooth periodic functions, and the proof uses nothing more. Then the ε-expanded system has exactly one solution in $`R[x][[\varepsilon]]`$ with the stated parities, lowest degrees and $`G_k(1) = 0`$, for any F, $`\omega_k`$, $`K_k`$ | `Polynomial`, `PowerSeries` (with inverses of units), `Derivation` | a small even/odd-polynomial API, a polynomial antiderivative, and a faithful transcription of the expanded system | M, done (#1135) | high: the structural claim "the 1/D expansion never selects Δ"; unconditional, and the ansatz becomes explicit |
| 7 | Proposition 3 | after factoring out $`e^{-n\Phi}`$, the O(n) and O(1) parts of the linearized equations vanish exactly when A solves the transport equation, and the solution along characteristics is the one displayed | real calculus, `Real.log`, `Real.exp`, `HasFDerivAt.comp_hasDerivAt`, `intervalIntegral.integral_hasDerivAt_right`, `IsOpen.exists_is_const_of_deriv_eq_zero` | nothing: the expansion in 1/n is exact, a polynomial in n^(−1/2) | S–M, *proved in Lean* (#1135, `lean/DSS/Proposition3.lean`; with tails that vary with n and stay bounded, #1305, `lean/DSS/Proposition3Bdd.lean`; Lean and Mathlib v4.34.1), with consequences (i) and (iii), ⟨F²⟩ for (i)'s profile and (iii) at every WKB order | medium–low |
| 8 | Proposition 4 | singulant, exponent and constant of the late terms of the 1/n series of $`x\,{}_2F_1`$ | `Complex.log` on `slitPlane`, `dslope`, `Complex.GammaSeq_tendsto_Gamma`, `cpow_conj`, `Complex.arg_neg_eq_arg_add_pi_of_im_neg`, `Real.exp_bound`, `summable_pow_mul_geometric_of_norm_lt_one` | Watson's lemma, Darboux's method, Euler's integral for ₂F₁, Binet's expansion | L–XL; the closed forms done (#1135): the singularities and the nearest two, the branch along the rays, h_ℓ and K_ℓ, the ℓ = −1 weight, the Gamma ratio's limit, Lemma product and the x-interval; the Gamma ratio's rate O(1/k) with its 1/k term, and step (iv) at leading order; Euler's integral and step (i); Watson's lemma and step (ii); Darboux's theorem and step (iii); Binet's series of step (iv) to every order, with ‖p_j‖ ≤ D j!/r^j for every r < π; step (v) and eq:prop4 with both terms (`Proposition4Product.lean`) | medium; Lean finds that eq:prop4 needs the ℓ = −1 term, and that the ℓ = 0 term dominates only for μω > 0 |
| 9 | Heat form (GAMMA.md §3) | under $`s = \rho^2/2`$, $`y = \sqrt s\,Y`$, $`\sigma = \sqrt2\,s\,S`$, $`\xi = \rho/(-t)`$, $`\theta = -\omega\ln(-t)`$, the inner system is equivalent to $`Y_t = cS`$, $`S_t = c\,(Y_s + Y^3/4)`$, $`c_s = cY^2/4`$ | multivariable chain rule (`HasFDerivAt.comp_hasDerivAt`, the Fréchet derivative on ℝ² written in its two partials), `Real.sqrt`, `Real.log`, `Real.exp`, `field_simp`, `linear_combination` | nothing; the work is bookkeeping of partial derivatives in two coordinate systems | M, done (#1135) | medium: this change of variables carries the whole γ∞ = 1/2 argument |
| 10 | The λ = 2 mode (GAMMA.md §4) | (a) $`a_k = 2(k+1)\,d_{k+1}`$, $`h_m = 2(m+1)\,g_{m+1}`$; (b) $`P + \omega P' = -2F^2`$ is solvable harmonic by harmonic, since $`1 + i\nu\omega \ne 0`$; (c) the ε-derivative of "s-shift composed with time reparametrization" solves the linearized inner equations | formal power series, Fourier coefficients, `HasFDerivAt`, symmetry of second derivatives; for (a)–(b) `HasDerivAt`, `summable_of_summable_hasDerivAt_of_isPreconnected`, `fourierCoeffOn`, `intervalIntegral.integral_hasDerivAt_right` | (a)–(b): nothing; (c): nothing beyond row 9 | S for (a)–(b), M for (c); done (#1135) | medium; that λ∞ = 2 *is the growth rate* stays conditional on Conjecture 1 |
| 11 | Lemma B2 (C_selection §3.2) | the Jacobian of $`\mathcal F_1`$ on the slow manifold has eigenvalues $`c^2/(x(x^2-c^2))`$, −1/x, 0, 0 (a factorization of its characteristic polynomial); for def:Mmodel's M-harmonic block (paper/math Lemma B2(M)), λ_u(γᵢ) at the eigenvalues γᵢ of the matrix of [c ·], −1/x #even times and 0 #odd + #even times; the same on the real fields (8N + 2 unknowns for M = 2N − 1), with its kernel and a real eigenbasis there, and min c ≤ γᵢ ≤ max c | `Matrix.charpoly`, `ring`, `Matrix.IsHermitian.eigenvectorBasis`, `LinearMap.charpoly_toMatrix` | nothing | S, done; M-harmonic block M, done; real system S, done; kernel and eigenvectors on the real fields S, done (#1135) | low–medium (already checked in sympy) |
| 12 | Lemma B5.0 (C_selection §9) | in inner variables the exact equations read $`\mathcal I + \nu^2\mathcal Q_1 + \nu^4\mathcal Q_2 = 0`$: only even powers of ν occur | polynomial identities (`field_simp`, `ring`; `match_scalars` in an ℝ-algebra for the M-harmonic model), `HasDerivAt.comp` | nothing; the transcription of the exact equations is the trusted step | S–M, done (#1135) | low–medium |
| 13 | Lemma B5.1 (C_selection §10.1) | (1) continuing Φ through the upper (lower) half plane gives Φ = w ± iπ/2; (2) $`nw = 1/(2u) + 1/(4nu^2) + \dots`$; (3)–(4) the amplitude, label and gravity factors, and the continued fast mode is the inner one times κ^± (1 + r) | `Complex.log_mul` and `arg_mul` on the quadrants, the identity theorem (`eqOn_of_preconnected_of_frequently_eq`), `hasSum_taylorSeries_neg_log'`, `norm_log_one_add_sub_self_le`, `norm_exp_sub_one_le`, `integral_eq_sub_of_hasDerivAt`, `cpow_def_of_ne_zero` | nothing | S–M, done (#1135) | medium: branch-choice signs are a classic source of error |
| 14 | Lemmas B8.1–B8.2 (C_selection §11) | Re Φ is non-decreasing along the progressive paths; the anti-Stokes curve runs from $`1/\sqrt2`$ to $`\infty e^{i\pi/4}`$; the only Stokes line is x > 1 | monotonicity by algebra, not derivatives: on the ray Q(t₁)t₂⁴ ≥ Q(t₂)t₁⁴ when cos 2α ≤ 0, on the arc Q rises with φ (`Real.cos` antitone on [0, π]); `Real.arccos` for the curve (`Real.strictAntiOn_arccos`); `continuousWithinAt_log_of_re_neg_of_im_zero` for w on the cut | nothing | S–M, done (#1135) | medium: the domain geometry of layer B, proved by hand here |
| 15 | Lemma B6′ (C_selection §12) | the Volterra/Gronwall bound $`\sup\lvert r\rvert \le C\lvert c\rvert/n`$ | Gronwall (`norm_le_gronwallBound_of_norm_deriv_right_le`), matrix exponential | fundamental matrices $`t^{\mathcal T_0}(I + O(t^{1-\rho}))`$ at a regular singular point; explicit constants | M–L; done (#1135) for a diagonalizable 𝓣₀: the solution, U = t^(𝓣₀)(I + O(t^(1−ρ))) and the bounds with one C for every n ≥ 1; not the split into fast and slow components or Lemma B6(M) (judged in #1316: a large task, paragraph below) | medium |
| 16 | D_entire §6 | $`\mathrm{base}_j T_j = 1/(\Gamma(a)\Gamma(b))`$; the Darboux solution of $`\tilde d_{j+1} = a_j\tilde d_j - b_j`$; the exact cancellation of the O(1/j) parts; $`r_m`$ increasing (log-convexity) | `ascPochhammer`, `Complex.Gamma_add_one`, `Complex.digamma` with its functional equation, Hurwitz zeta | the explicit rational functions F, G (large but mechanical); verified evaluation of ψ and ζ(k, ·) | part A (the identities, the exact split and its cancellation, the r_m bounds, monotonicity and log-convexity, summation by parts): S, done (#1135); part B (the bounds on g_i, the j⁻³ remainder with C₃ at ω∞, the summation-by-parts remainder with C₂ for J ≥ 800, the F sum in closed form by the digamma series): M, done (#1135); C₃ at 0.99, 1 and 1.01 ω∞ for §6.5's rows: S, done (#1135); C₂ below J = 800 and the numerical σ₁ enclosure stay outside | medium: σ₁ feeds route A3 but is not yet a certificate |
| 17 | Krawczyk step of the M = 1 certificate (A_certify §5.1, §9) | `krawczyk_of_check` and the M = 1 instance under `EnclOK` (§5 below) | Banach's fixed point theorem on complete subsets (`ContractingWith.exists_fixedPoint'`), the mean value inequality (`Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le`), the ℓ∞ operator norm (`Matrix.linfty_opNorm_mulVec`), `decide +kernel` | the Krawczyk theorem itself and an interval-matrix checker | M, done (#1077, `DSS/Krawczyk.lean`, `DSS/M1capd.lean`, `DSS/M1arb.lean`) | **high**: the logic and arithmetic of the project's only certified result become kernel-checked, and the interface to the integrator is fixed |
| 18 | Start values and validated integration (A_certify §4.4, §9) | the lateral solution exists, lies in the computed balls, and so do its parameter derivatives | ODE existence and uniqueness, flows Lipschitz in the initial point, Gronwall | rounding-aware interval/ball arithmetic, Taylor models, differentiability of flows in parameters (the variational equation), Kummer U | XL | high in principle; in practice keep as `EnclOK`, produced by two independent implementations |
| 19 | P6 route 3: the O(1/j) cancellations ([notes/P6_route3.md](../notes/P6_route3.md), top) | in the one-step model of §1 the O(1/j) parts cancel identically in ν | `Filter.Tendsto` limits, `field_simp`, `ring` | nothing | S, done (#1135) | medium: replaces sympy in a step of (★)'s lowest-order form |
| 20 | P6 route 3: hand lemmas B1–B4 (P6_route3.md §10.1) | the elementary bounds that the tail certificate assumes: B1 and B4 (proved in row 21), B2's weights and their limit P with its closed form, P_{ν+2} ≤ 1.63996×10⁵ at the physical ω, and B3's inequality | `Complex.GammaSeq_tendsto_Gamma`, `Complex.Gamma_mul_Gamma_one_sub`, `Complex.Gamma_conj`, `Real.exp_bound'` | nothing | S–M, done (#1135) | medium |
| 21 | P6 route 3: the tail bound (§10) and the head (§11) | for odd ν ≥ 3 and j ≥ max(2ν, 10): the hand lemmas B1 and B4, B5's two facts, `Cr_sup`'s expression at most 22.609 (3 triples) and 45.217 (6), C_μ assembled from §10.2's table, the tail at most (3/5) C_μ\|p\|; the head at most Λ^head e^{0.736ν} (balls evaluated in the kernel for ν below 21, 19 and 31, lemma B7's closed form from there on); ΔR_j linear in p, so for every complex p the term at most C_μ\|p\|ν/j² from j₀ on, the head at most Λ^head \|p\| e^{0.736ν}, and the whole Darboux sum convergent and at most Λ^whole \|p\| e^{0.736ν} | `Real.pi_gt_d6`, `Real.pi_gt_d20`, `Real.pi_lt_d20`, `Real.sum_le_exp_of_nonneg`, `summable_of_sum_range_le`, `Summable.sum_add_tsum_nat_add`, `Real.tsum_le_of_sum_range_le`, `gcongr`, rational arithmetic, `decide +kernel` | nothing (row 20 proves P and B3's inequality, `Route3Interior.lean` B3's term list and B5's grouping for `rint`, `Route3Split.lean` that the model's r_j is `rint`, `Route3W.lean` B6's weight W, `Route3Sup.lean`, `Route3SupMinus.lean`, `Route3SupZero.lean` and `Route3SupPlus.lean` §10.2's sups S_λ, `Route3HeadChecks.lean` the head without `HeadEnclOK`, `Route3Linear.lean` the linearity in p, `Route3Whole.lean` the tail and head for every complex p and the joined whole sum) | M, done (#1135) | medium–high |
| 22 | The ℓ = 2 operator ([notes/L2_MODE.md](../notes/L2_MODE.md) §8; [L2_C2_REVIEW.md](../notes/L2_C2_REVIEW.md) finding 7) | on the lapse and the scalar, the ℓ = 2 operator is the ℓ = 0 operator conjugated by sY | `deriv`, `HasDerivAt.fun_mul`, `HasDerivAt.cos`, `deriv_const_mul_field'`, `Real.cos_two_mul`, `Real.sin_two_mul` | nothing | S–M, done (#1135) | medium: the algebra under c₂ = −λ₁ |
| 23 | The ℓ = 2 forcing ([notes/L2_MODE.md](../notes/L2_MODE.md) §9.2; [L2_C2_REVIEW.md](../notes/L2_C2_REVIEW.md) findings 1–3) | on the leading background, F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φₛ)] in the rows W and E^t_t, with right-hand sides −4cₛΦₛ/c and 2ΦₜΦₜₛ/c²; 𝓛₀[(cₛ, Φₛ)] = 0; the forms in the heat variables | `ContDiffAt.isSymmSndFDerivAt`, `ContDiffOn.fderiv_of_isOpen`, `HasFDerivAt.comp_hasDerivAt`, `HasDerivAt.fun_div`, `HasDerivAt.sqrt`, `HasDerivAt.log` | nothing | S–M, done (#1135) | medium |
| 24 | Theorem A at M = 3 and M = 5 ([A_certify.md](A_certify.md), [A_lemmas_M.md](A_lemmas_M.md)) | row 17's theorem applied to the saved M = 3 and M = 5 Krawczyk data | row 17 | row 17 | S, done (#1077, `DSS/KrawczykN.lean`, `DSS/M3cert.lean`, `DSS/M5cert.lean`; the products Y g and Y Dg are formed in arb and are part of `EnclOK`) | high: one Lean theorem checks the last step of three certified zeros |
| 25 | The profile's closed forms (R), (F), (H), (ODE), (E), (P) ([notes/EEG_PROFILE.md](../notes/EEG_PROFILE.md) §2) | for real A, δ, 0 ≤ q \< 1 and every real θ, with $`D_q = 1 + q^2 + 2q\cos(2\theta+\delta) > 0`$: (R) $`A(\cos\theta + q\cos(\theta+\delta))/D_q`$ equals (F) $`\sum_k A(-q)^k\cos((2k+1)\theta + k\delta)`$ (a `HasSum`), (H) $`A\,\mathrm{Re}\,[1/(e^{-i\theta} + qe^{i\delta}e^{i\theta})]`$, (E) the shifted form in φ = θ + δ/2, both as the quotient and as $`A\,\mathrm{Re}[e^{-i\delta/2}G_q(\varphi)]`$, and (P) the Poisson-kernel form; (ODE) $`(d^2/d\theta^2 + 1)[D_q\tilde\beta] = 0`$; and h = e^(−iθ) + w e^(iθ) has h″ + h = 0 with g = 1/h solving g g″ = 2g′² + g² | `Real.cos_add`, `Real.cos_two_mul`, `Real.cos_sq_add_sin_sq` (Mathlib/Analysis/Complex/Trigonometric.lean), `Complex.exp_mul_I`, `Complex.exp_ofReal_mul_I_re` (same file), `Complex.inv_re`, `Complex.normSq_apply` (Mathlib/Analysis/Complex/Basic.lean, Mathlib/Data/Complex/Basic.lean), `hasSum_geometric_of_norm_lt_one` (Mathlib/Analysis/SpecificLimits/Normed.lean), `Complex.hasSum_re` (Mathlib/Analysis/Complex/Basic.lean), `Real.hasDerivAt_cos`, `Real.hasDerivAt_sin` (Mathlib/Analysis/SpecialFunctions/Trigonometric/Deriv.lean), `HasDerivAt` calculus, `field_simp`, `linear_combination` | nothing | S, *proved in Lean* (#1308, `lean/DSS/EEGProfile.lean`; Lean and Mathlib v4.34.1) | low–medium: the note already checks each form by sympy and mpmath; Lean adds what those assume, that $`D_q`$ is positive and (F) converges for q \< 1, and puts the six forms in one theorem. The poles, zeros, extrema, norm, parameters, (M), (PF), (SEC) and (INT) of the note are not part of this row |
| 26 | Proposition S, and the statement on Roberts' family ([notes/SUPERCRITICAL.md](../notes/SUPERCRITICAL.md) §2.1, §4.2) | (a) Proposition S: for smooth β(τ) \> 0, f(τ) \> 0 and any A_k(τ), B_k(τ), the order-k equations of E1–E4 in z = β²x² − 1 (E2 gives U_k, (B) gives (zY_k)′, E1 gives C_k′, (A) gives S_(k+1)) have exactly one formal solution, every order smooth on 0 \< z \< ∞. (b) Roberts: a field φ(t, r) = h(t/r) has ξφ = 0 for ξ = t∂_t + r∂_r, and on the branch ξψ = −√n fβ ≠ 0, so the branch is not of that form | (a) `intervalIntegral.integral_hasDerivAt_right` (Mathlib/MeasureTheory/Integral/IntervalIntegral/FundThmCalculus.lean), `Real.hasDerivAt_log` (Mathlib/Analysis/SpecialFunctions/Log/Deriv.lean), `PowerSeries`, `HasDerivAt` calculus; (b) `HasDerivAt.comp` (Mathlib/Analysis/Calculus/Deriv/Comp.lean), `Real.hasDerivAt_log` | (a) the exact E1–E4 expanded in ε with ∂_τ at fixed x written as D + 2(β′/β)(z + 1)∂_z, its order-k form with the "known" right-hand sides defined by the recursion, and smoothness in τ of the integrals (differentiation under the integral); (b) the Roberts family itself: the note names no equations, only that ξφ = 0 for six papers' members, and the branch's ψ is known only to O(n^(−1/2)) | (a) L, the size of row 6 (M, done) plus a smoothness theory for the integrals; (b) S, but definitional | (a) medium: the all-orders statement is *proved* by hand and *checked symbolically* through NNLO only, so Lean would be the first check at every order; (b) low: ξ kills any function of t/r, and the content is the literature's list of families, not a theorem. Neither is proved here |
| 27 | Lemma R ([notes/P6_scope.md](../notes/P6_scope.md) §1.1; stated and proved in [proof/B_tail_M7.md](B_tail_M7.md) §6) | for r(u) = Φ_u(Ŝ(u)), Φ_u a C¹ map with Φ_u(0) = 0 and T = DΦ_u(0) invertible, T_HH invertible, and I − G h′ invertible: det T = det T_HH · det T̃ with T̃ = T₁₁ − T₁H T_HH⁻¹ T_H1; near the zero, r₁ restricted to {r_H = 0} is τ(Ŝ₁) with τ′(0) = T̃, so its zeros are those of s_M (Ŝ₁ on Ŝ_H = 0) and simple together; and D_p(r₁\|_(r_H=0)) = T̃ (I − G h′)⁻¹ J_s with G = ∂_fŜ₁ (∂_fŜ_H)⁻¹, h′ = −T_HH⁻¹T_H1 | `Matrix.det_fromBlocks₂₂`, `Matrix.det_fromBlocks₁₁` (Mathlib/LinearAlgebra/Matrix/SchurComplement.lean), `Matrix.fromBlocks_mulVec` (Mathlib/Data/Matrix/Block.lean), `HasStrictFDerivAt.implicitFunction` and `ImplicitFunctionData` (Mathlib/Analysis/Calculus/Implicit.lean), `hasStrictFDerivAt_implicitFunction`, `HasFDerivAt.comp`, `ContinuousLinearMap`/`Matrix.toLin` | a Sylvester step (I − Gh′ invertible iff I − h′G is) and the exact form of the local statement, since the proof's "on {r_H = 0}" holds only near Ŝ = 0 | M (the linear algebra alone is S, and Lean would take (H_6a^M) as a hypothesis, as the note does), *proved in Lean* (#1309, `lean/DSS/LemmaRAlg.lean`, `LemmaRLocal.lean`, `LemmaRJac.lean`; #1310, `LemmaRExist.lean`; Lean and Mathlib v4.34.1), parts 1–3 near the zero, with the existence of f^r | low–medium: a conditional lemma. (H_6a^M) is *certified* for M = 1, 3, 5 only, and the note's own numbers (∂r₁/∂B₅ ≈ 10¹⁷; radius independence to 2×10⁻⁴) are not part of it. (H_6a^M) is not proved here |
| 28 | The map of [notes/SECOND_ORDER.md](../notes/SECOND_ORDER.md) §1 | for fields y, σ, u, c of (τ, x) differentiable at a point, with Π = y/(√2 x), Ψ = σ/(√2 x²), Ω = u/x², f = c and ε_E = 1/(n + 1): EEG's four equations (S36)–(S39) (= (3a)–(3d) of arXiv:2601.14358, with 1/x in (3b)) equal 1/x², 1/(x² c), 1/(√2 x²) and 1/(√2 x³) times the repository's E2, E1, (A) and (B); and (A), (B) are E3 − E4 and E3 + E4 of `hp/src/model.rs` under p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1) | `HasDerivAt.div` (Mathlib/Analysis/Calculus/Deriv/Inv.lean), `HasDerivAt.mul` (Mathlib/Analysis/Calculus/Deriv/Mul.lean), `HasDerivAt.sqrt` (Mathlib/Analysis/SpecialFunctions/Sqrt.lean), `Real.sqrt` lemmas, `field_simp`, `linear_combination` | nothing; the trusted step is the transcription of EEG's equations from the paper, and of E1–E4 from `model.rs`. The rest of §1 (the series for f, Ω, Π, Ψ; the corrected Π₃; the μ identity) is a computation in sympy over a generic β̃(τ) and not part of this row | S, *proved in Lean* (#1308, `lean/DSS/EEGMap.lean`; Lean and Mathlib v4.34.1) | low–medium: the map is already *checked symbolically* (`eqmap.py`); Lean makes the transcription explicit and keeps it with the other forms |
| 29 | The M = 3 zero count in #1021's box (A 2.85–3.91, ω/ω∞ 0.207–1.107) | exactly N zeros of R₁ there | not checked: an argument principle for a winding count | the values, which would come from an arb version of `inner_mp.py` (#1076) | XL in Lean; an arb certificate is the practical target | high if it settles discovery candidate 3 |
| 30 | The Choptuik form, form A in the notes and solvers (notes/LIT_GAPS_DSS.md §2; `mc_check.py` check A) | along the Choptuik form's x-equations of c, p, m and the Hamiltonian constraint x a_x = a H_rhs near the point, the momentum residual E = (a_τ + x a_x)/a − flux has x E_x = −(n − 1) a² E | `HasDerivAt` calculus, `Filter.Eventually`, `field_simp`, `linear_combination` | nothing | S, done (#1130) | medium: the propagation of the Choptuik form's residual, proved for differentiable fields |
| 31 | The Gundlach form, form S there (LIT_GAPS_DSS.md §2; `mc_check.py` check S) | along the Gundlach form's x-equations and its slaving a_τ = a (flux − H_rhs) near the point, the Hamiltonian residual H = x a_x/a − H_rhs has H_τ = (n − 1) a² H | as row 30 | nothing | S, done (#1130) | medium: as row 30, for the Gundlach form |
| 32 | The Gundlach form's slaving with B = 1/a² (LIT_GAPS_DSS.md §2 (S); `derive_s.py` E5, check 1) | for B = 1/a², a ≠ 0, x ≠ 0: a_τ/a = flux − H_rhs ⟺ B_τ = [(n − 1) + q] B − (n − 1) ⟺ B_τ − [(n − 1) + q](B − 1) = q | `HasDerivAt` (for B_τ = −2a_τ/a³) | nothing | S, done (#1130) | low–medium |
| 33 | The phase matrix N(S) (notes/FACTORED_FORM_S.md; `derive_s.py` checks 2–3) | e^{−nS} times the Gundlach form's rows is n N(S)(P, M) plus the O(1) part; det N; for S = S(x), det N = 0 exactly at S_x = 0 and S_x = c²/(x (x² − c²)), with null vectors (1, −1) and (1, (c − x)/(c + x)) | `Matrix.det_fin_two_of`, `Matrix.mulVec`, `Real.exp` calculus | nothing | S, done (#1130) | medium: the fast and slow roots of the factored form |
| 34 | Band determinants (FACTORED_FORM_S.md; `derive_s.py` check 8) | at c = 1, det N(j S0′) = j (j − 1)/(x² − 1) for real j, zero only at j = 0, 1; the j = 1 null vector is (1, (1 − x)/(1 + x)) | as row 33 | nothing | S, done (#1130) | medium: F_j, j ≥ 2, are slaved algebraically |
| 35 | Centre exponents in the G frame (FACTORED_FORM_S.md; `derive_s.py` checks 13–14) | the G-frame rows are the ε-derivative of the Gundlach form's rows along F0 + εE F1 (E_x = E n S0′); at the centre background with F1 = x^s (P, M, C, B̃) they are x^s [μ(s)(P, M) + O(x)]; det μ(s) = −c_z² (s − 1)(s − 1 − n), zero exactly at s = 1 and 1 + n, vectors (1, 1) and (1, −1) | as row 33, `Real.hasDerivAt_rpow_const` | nothing | S, done (#1130) | medium: the exponents that fix the centre condition |
| 36 | Möbius form (FACTORED_FORM_S.md; `derive_s.py` check 4) | S0 = −ln x + ln(1 − x²)/2 has S0′ = 1/(x (x² − 1)) on (0, 1); e^{nS0} = x^{−n}(1 − x²)^{n/2} = ((1 + a) t/(1 − t))^{n/2} for x² = (1 − t)/(1 + a t), a > −1, 0 \< t \< 1, real n | `Real.rpow`, `Real.log`, `Real.exp` calculus | nothing | S, done (#1130) | medium: the variable in which E is a power of t |
| 37 | E_N's log-derivative ([notes/FACTORED_FORM_S.md](../notes/FACTORED_FORM_S.md) §2; `derive_band1.py` check 2) | E_N = ((1 + a) t/(1 − t))^N has E_N′ = E_N N/(t (1 − t)) for natural N and every a at t ≠ 0, 1, and for real N on a > −1, 0 \< t \< 1 | `HasDerivAt` calculus, `Real.rpow` | nothing | S, done (#1133) | low–medium: the shift d/dt → d/dt + N/(t (1 − t)) of band 1 |
| 38 | Band 1's operator (FACTORED_FORM_S.md §2; `derive_band1.py` check 3, its ε¹ part) | L[E_N f] = E_N L_E[f] for a first-order operator L in (t, θ) with arbitrary coefficient functions, L_E being L with d/dt → d/dt + N/(t (1 − t)); the ε-derivative at 0 of a nonlinear row Φ(Y, Y_t, Y_θ) along Y_0 + ε E_N f is E_N L_E[f], with L's coefficients read off Φ's derivative; for natural N, and for real N on a > −1, 0 \< t \< 1 | `HasFDerivAt` chain rule, `deriv` | nothing | S, done (#1133) | medium: band 1 is E_N times an E_N-free equation |
| 39 | The split's binomial map (FACTORED_FORM_S.md §2; `derive_band1.py` check 4) | for every natural N, the coefficients y_k of E_N A_1 with A_1 = Σ b_i t^i vanish for k \< N; y_(N+j) = (1 + a)^N Σ_(i ≤ j) b_i C(N + j − i − 1, j − i); b_j = (1 + a)^(−N) Σ_(l ≤ j) (−1)^l C(N, l) y_(N+j−l), the two maps mutually inverse for a ≠ −1; b_0 = y_N/(1 + a)^N; the y_k are E_N A_1's Taylor coefficients on \|t\| \< 1 | `PowerSeries`, `invOneSubPow`, `HasSum` | nothing | S, done (#1133) | medium: the split of a series into bands is unique and explicit |
| 40 | The J–M relation ([notes/L1_BRANCH_OVERLAP.md](../notes/L1_BRANCH_OVERLAP.md) §1, Result) | for M(λ) differentiable on ℝ with M(0) t = 0, t ≠ 0 spanning its kernel, J = [[M(0), b], [e_pᵀ, 0]] and b = −(2π/Δ²) M′(0) t: det J = −e_pᵀ adj M(0) b (bordered determinant), (d/dλ) det M = tr(adj M · M′) (Jacobi), adj M(0) = t ŵᵀ, hence det J = (2π/Δ²)(e_p·t)(d/dλ) det M(0) | `Matrix.adjugate`, `Matrix.cramer`, `Matrix.det_apply`, `Matrix.det_updateCol_sum`, `HasDerivAt.finsetProd`, `Matrix.det_fromBlocks₁₁`, `Continuous.matrix_adjugate` | the bordered determinant for singular A, Jacobi's formula (Mathlib's matrix determinant lemma is stated for a unit determinant, with the adjugate version as a TODO) | S–M, done (#1311) | medium–high: why J is singular exactly when a root of det M reaches the translation root |
| 41 | The momentum constraint along E1–E4 ([notes/SUPERCRITICAL.md](../notes/SUPERCRITICAL.md) §2.6; `brady_map.py` checks 2, 2b) | for M = (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²) and the derivatives of E1–E4: x M′ = −(n − 1) b M for every n; κ_B ∝ c(p − m)/x − (p + m) has κ_B′ = 0 (the note's check is at n = 2) | `HasDerivAt` calculus, `field_simp`, `ring` | nothing | S, done (#1311) | medium: a CSS solution of E1–E4 meets the constraint everywhere once at one point |
| 42 | Lemmas O, L, C and identity H ([proof/B_tail_M7.md](B_tail_M7.md) §6) | for index pairs (k, h) closed under the three reasons of the note's induction, "different" implies k ≥ 2M + 4 − \|h\| (O), and at k = 2M + 4 − \|h\|, h ≠ 0 at most one factor differs (L); δ_{M+2} ≤ κ δ_M gives \|s_∞ − s₇\| ≤ κ/(1 − κ) \|δ₅\| (C); g(1) − g(0) = ∫₀¹ g′ (H) | `Finset`/`ℤ` induction, `tsum_geometric_of_lt_one`, `intervalIntegral.integral_eq_sub_of_hasDerivAt` | the expansion of 𝔐_M (O and L are stated on an abstract index set) | S–M, done (#1313) | low–medium: the exactness of hier's truncation through σ_M |
| 43 | Lemmas B3.2 and B3.3 ([proof/B3_borel.md](B3_borel.md) §2.2–2.3; [notes/NEG_N.md](../notes/NEG_N.md) §1, centre) | if (p, m, b, c)(x) solves the self-similar equations then so does (p, m, b, λ c)(x/λ) for λ ≠ 0; the centre's 2 × 2 system at order j has determinant −(j − 1)(j − 1 + n); the order-j coefficients are rational in n with poles only at n = 0 and n = 1 − j | `HasDerivAt.comp`, `Matrix.det_fin_two_of`, `field_simp`, `PowerSeries` | nothing | S–M, *proved in Lean* (#1312: the scaling, the determinant and the induction on the order; #1316: the existence and uniqueness of the formal solution) | low–medium: where the Taylor coefficients of the centre solution can blow up |
| 44 | Lemma B3.1 ([proof/B3_borel.md](B3_borel.md) §2.1) | Φ(x) = ½ Log(x²/(1 − x²)) maps {Re x > 0} minus [1, ∞) bijectively and conformally onto \|Im w\| < π/2, (0, 1) onto ℝ, with inverse e^w (1 + e^{2w})^{−1/2} and the stated boundary values | `Complex.log`, `Complex.slitPlane`, `Complex.exp`, `Complex.arg` | the image of a half plane minus a slit under x ↦ x²/(1 − x²) | M, done (#1314) | low–medium: the variable of the Borel-plane statements |
| 45 | Lemmas 4 and 5 ([proof/B5_inner.md](B5_inner.md) §3) | the sector, the backward moves U ↦ U + s d and U ↦ λU, the bounds \|e^{(U_s − U)/2}\| = e^{−as}, \|U\|²/\|U + sd\|² ≤ e^{2c⁺s/\|U\|}, the strict decrease of Re(e^{iβ}U); the three kernel integrals (fast, radial slow, b-mode) bounded by G\|z\|^{q+2}/(a − (q + 2) sin κ Z), G\|z\|^{q+1}/(q + 1), (2/(n + 1)) sup\|t g\| | `Complex.abs_exp`, `intervalIntegral`/`MeasureTheory.integral` bounds, `Real.exp_le_exp` | nothing | S–M, done (#1314) | low–medium: the estimates under B5(1) |
| 46 | B8's Lemmas D, W and B_chain's Lemma D′ ([proof/B8_constants.md](B8_constants.md) §1.3, §3; [proof/B_chain.md](B_chain.md) §1) | ρ_max(n) = (1 + R′_n)²/n decreasing for n ≥ e; \|p(x)\| ≤ θ^{m₀} X^w Σ_j (Σ_m \|p_jm\|) ρ^j for finite sums with m ≥ m₀, m − 2j ≤ w, θ ≤ 1 ≤ X; a bound that is a sum of terms with exponent e ≤ 0 in n at n₀ holds for all n ≥ n₀ | `Finset.sum` bounds, `Real.rpow` monotonicity | the definition of R′_n | S, done (#1312) | low |
| 47 | Lemma G, the gluing ([proof/A_certify.md](A_certify.md) §12.3) | analytic y⁺ on G₀ and tiles T_m with analytic solutions f_m of an analytic ODE, each meeting the union so far in a connected set that holds a point where f_m agrees: the solutions glue to one analytic function on G₀ ∪ T₁ ∪ … ∪ T_N | `AnalyticOnNhd.eqOn_of_preconnected_of_eventuallyEq`, `ODE_solution_unique`, `IsPreconnected` | uniqueness of a complex-analytic ODE solution at a regular point (the real Picard–Lindelöf is in Mathlib; the complex one is not) | S–M, done (#1314) | low–medium: the logic of the 178-disc covering, not its numbers |
| 48 | Weak directions ([notes/LARGE_D_WALL.md](../notes/LARGE_D_WALL.md) weak-direction paragraph; [notes/FACTORED_HORIZON.md](../notes/FACTORED_HORIZON.md) §2) | for invertible J and e_Δ: the row ‖e_Δᵀ J⁻¹‖ ≥ \|P_V e_Δ\|/σ₄ with V the span of the four weakest right singular vectors, so σ_min ≤ 1/‖e_Δᵀ J⁻¹‖ ≤ σ₄/\|P_V e_Δ\|; e_Δᵀ J⁻¹ is unchanged when the other unknowns are replaced by an invertible linear function of themselves | `Matrix.l2_opNorm_mulVec`, `Matrix.inv`, `Matrix.IsHermitian.eigenvalues` | singular values as a named notion (use the eigenvalues of JᵀJ) | S, done (#1312) | medium: what a reformulation of the horizon data can and cannot do to the conditioning |
| 49 | Kol's exponents ([notes/KOL_MERGER.md](../notes/KOL_MERGER.md) §1–2) | P(s) = s² + (D − 2)s + 2(D − 2) has roots s± = (−n ± √(n² − 8n))/2 for n = D − 2 ≥ 8, and s₊ = −2 − 4/n − 16/n² − 80/n³ + O(n⁻⁴); P(s)/n → s + 2 as n → ∞ | `Real.sqrt`, `quadratic_eq_zero_iff`, `Asymptotics.IsBigO` | nothing | S, done (#1313) | low–medium: the merger's γ = 1/2 rests on this series |
| 50 | The explicit Keller–Segel profile ([notes/HARMONY.md](../notes/HARMONY.md) Keller–Segel section) | S₀ = 4/(D − 2 + x²) solves the profile equation, crosses α = 2 at z = 2D/(D − 2), and ψ_g = 2S₀ + xS₀′ solves ψ″ + ((D + 1)/x)ψ′ + (S₀ − 1)xψ′ + (2DS₀ + xS₀′ − 2 − 2λ)ψ = 0 at λ = 1 and not at λ = 1.3 | `HasDerivAt` calculus, `field_simp` | the profile equation transcribed from the note's script | S, done (#1313) | low–medium: the exact testbed for the winding count |
| 51 | Two free-field facts ([notes/LOW_D.md](../notes/LOW_D.md) §6; [notes/LARGE_D_FACTORED.md](../notes/LARGE_D_FACTORED.md) §3) | C(1, s) = Γ(s + ½)/(Γ((1 + s)/2)Γ(1 + s/2)) is finite and non-zero for s = iμω, ω ≠ 0 real, μ odd; Σ_{k ≥ N} C(k, N) λ^{k−N} = (1 − λ)^{−N−1} for \|λ\| < 1 | `Complex.Gamma_ne_zero`, `Complex.Gamma_eq_zero_iff`, `hasSum_choose_mul_geometric_of_norm_lt_one'` | nothing | S, done (#1313) | low: the paper's Proposition 2 starts at n ≥ 2, Lean's row 2 covers n = 1 too; the gain is the 2^{n/2} of the Choptuik form |
| 52 | Lemma 2 of [proof/A_all.md](A_all.md) §3, and the operator facts of Lemma 1 (§2): the fixed-point lemma behind the certificate for every D ≥ 200 | In a complete normed space E over ℝ or ℂ, F differentiable on the closed ball of radius r about x₀ with derivative F′, X bounded and of the form identity plus finite rank, ‖X F(x₀)‖ ≤ R, ‖1 − X F′(x₀)‖ ≤ Z, ‖X (F′(x) − F′(x₀))‖ ≤ C‖x − x₀‖ on the ball (or ‖X F″(x)(h, k)‖ ≤ C‖h‖‖k‖), R + (Z − 1)r + Cr²/2 < 0 and Z + Cr < 1: F has exactly one zero in the ball; a conjugate-linear isometry σ with F∘σ = σ∘F and σx₀ = x₀ fixes it. On the weighted ℓ¹ space of §2: ‖A(ω)‖ ≤ 1, ‖B(ω)‖ ≤ 1/ρ for real ω, and the norm of an operator on ℓ¹ is the largest norm of its columns | `image_norm_le_of_norm_deriv_right_le_deriv_boundary`, `Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le`, `Units.oneSub`, `ContractingWith.fixedPoint`, `LinearMap.injective_iff_surjective`, `lp.hasSum_single`, `tsum_comp_le_tsum_of_inj` | nothing | M, done (#1329) | high: every box of the certificate applies it |
| 53 | The box of dimensions and the gluing of boxes ([proof/A_all.md](A_all.md) §7, "The end.") | F e depends on a parameter e in P, with R, Z, C, r the same for all e: one zero in the ball at each e; if e ↦ x₀(e), e ↦ X(e) (operator norm) and e ↦ F e x are continuous on P (or F is jointly continuous), the zero is continuous in e, and its image is connected when P is; two boxes with closed parameter sets whose balls are nested at each common e give one continuous branch on the union (for intervals sharing an end, the ball inclusion at that end is enough); a symmetry that commutes with every F e and fixes the centers fixes every zero of the branch | `ContinuousWithinAt.clm_apply`, `ContinuousOn.union_of_isClosed`, `IsPreconnected.image`, `closedBall_subset_closedBall'` | nothing | S–M, done (#1329) | high: one box gives one connected branch of solutions over its range of D |
| 54 | The numbers of the certificate ([proof/A_all.md](A_all.md) §7; `solver/inner_conv/data/nk_box{1..4}.json`, `nk_certificates.csv`) | R, Z, C, r rounded outward from the stored files for D = ∞ and for the four boxes (D ≥ 2002 with ∞, 771.2–2002, 299.6–771.2, 200–299.6) satisfy the two inequalities of Lemma 2 (decided by the kernel, with controls that fail); the stored distances of the centers at the three shared ends satisfy δ + r_small ≤ r_big; so, given the enclosures of the four boxes and the distances, there is a continuous branch over e = 1/(D − 2) ∈ [0, 1/198] with a zero of F e for every real D ≥ 200 and for D = ∞, the unique zero in the ball of its box, and the D = ∞ record alone has a unique zero in its ball | `decide +kernel` on `ℚ`, `Rat.cast` lemmas | nothing | S, done (#1329) | high: the statement of the certificate for every D ≥ 200, with its hypotheses named |
| 55 | Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md), step 4 and the identities (S1)–(S7) | for real n with 1 < n < 4 and whole k > max(1, 2/(4 − n)), the obstruction R_k of the slow curve ψ = Σ a_j w^j of the plane system at N = k is positive, where a_1 = N/(N − 1), 2(N − j) a_j = R_j, R_j = (j − 1 − 2N) a_(j−1) + κ [w^j](w + ψ)² ψ′ and κ = 2N/n − 1; from E1–E4 with M = 0: β = ((c − x)p − (c + x)m)/(2x) is constant, x q′ = (n − 1 + q)(p² + m² − q), (W(W + 2) + κ(W + ψ)²) ψ′ = 2N((1 + W)ψ − W) W′, q W(W + 2) = 2β²(2W(1 − ψ) − ψ²), the fast curve w = κψ²/(4N − 2) with κ/(4N − 2) < 1/2, κt² − (2N − 1) in closed form, and (S7) as the coefficients of the formal residual | `Finset` sums, `PowerSeries.coeff`, `d⁄dX`, `field_simp` | nothing | S–M, done (#1329) | medium: the signs for every n < 4 in one induction |
| 56 | Theorem 1, step 1: reaching the cone | for κ ≥ 0, N > 0, a solution of dχ/dy = −2N(1 − yχ)/(y² − 1 + κ(y − χ)²) with 0 < χ < 1/y at y = b stays there down to every y > 1 (w > 0), it exists there and is unique, ψ = 1 − χ → 0 as w → 0 given ψ² < 2w(1 − ψ), and q > 0 follows from x q′ = (n − 1 + q)(P − q) with P > 0 and q(a) > 0 | `HasDerivWithinAt`, `IsPicardLindelof`, `ODE_solution_unique_of_mem_Icc_left`, `ContDiffOn.exists_lipschitzOnWith` | the center's solution and its start in the cone (a series in x) | M, done (#1329) | medium: the one place where an ODE is solved |
| 57 | Theorem 1, step 3's conclusion | if C is continuous on (k, k + 1), C(N)(N − k) → −R_k/2 as N → k⁺, C(N)(N − k − 1) → −R_(k+1)/2 as N → (k + 1)⁻ and R_k, R_(k+1) > 0, then C has a zero in (k, k + 1); under the named hypothesis `NormalFormData` (C continuous on each (k, k + 1) and, near each whole k ≥ k₀, C(N) = ξ₀^(−N)η(N) − ρ(N)ξ₀^(k−N)/(2(k − N)) with η bounded and ρ(k) = −R_k) there are infinitely many zeros, strictly increasing and unbounded, and r² = n(1 − n/(2N)) → n | `intermediate_value_uIcc`, `Filter.Tendsto`, `Real.rpow` continuity | nothing: `NormalFormData` is proved for the center's constant in rows 85 to 87 | S, done (#1329) | medium |
| 58 | S(n) ≠ 0 at whole n, and the second route's conclusion ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), "A second route for whole D"; `solver/newmath/no_echo_whole_D.py`) | the recursion a₁ = 1, a_j = −a_(j−1) + (1/n)[T²ψ′]_j (ε = 0, t₁ = 2, t_i = a_i) has σ = ±1 and J = ⌊3n/2⌋ + 6 with σ a_j > 0 and \|a_j/a_(j−1) − (4j/n − 1)\| ≤ 3 for every j > J, for every whole n from 5 to 20 (D from 7 to 22); at n = 4, a_j = 0 for j ≥ 2 (S(4) = 0). The tail j > 3J + 1 is a proof by induction (pair sums, shift monotonicity, two geometric series), the head a finite exact computation decided by the kernel | `Finset` sums, `decide +kernel` (one theorem per n), `Nat.le_induction`, `nlinarith` | the identification of a_j with the coefficients of ψ at the cone (the note's derivation); the limit S(n) itself (by Borel summation) is not constructed: "S(n) ≠ 0" means a late sign. The second route's step 3 (the band at ε > 0) and the zero between two integers are the named hypotheses `BandTransfer` and `ZeroLemma` of `infinitely_many_members` | S, done (#1329) | medium: the whole-D statement of Theorem B needs it for every large n, here 5 to 20 |
| 59 | The limit equation's coefficients ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), Theorem A, step 5, Lemma 2 item 2) | c₀ = 1, c_k = Σ_{i+j+l = k−1} c_i c_j (4l + 1) c_l: F = Σ c_k x^k solves F = 1 + xF²(F + 4xF′) as a formal series, c_k ≥ (4k − 3)c_(k−1), c_k ≥ k!, every c_k > 0, and the series has radius of convergence 0 | `PowerSeries.derivative`, `FormalMultilinearSeries.ofScalars_radius_eq_zero_of_tendsto` | the substitution x = −1/(4ω), F = 1 + f that turns (T) into this form | S, done (#1329) | low |
| 60 | The elementary parts of steps 2, 6 and 7 of Theorem A ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md)) | (i) Φ differentiable with Φ′ > 0 and \|Φ(L) − (πL + c)\| ≤ β takes each value mπ exactly once, in [m − (c + β)/π, m − (c − β)/π] (for c = 3π/4, β = π/2: in [m − 5/4, m − 1/4]), so infinitely many times; (ii) with h = −1 + e, \|a_i\| ≤ 4/d, d ≥ 128, \|e\| ≤ 1/2: \|b\| ≤ 34/d and Lip_e b ≤ 30/d, 34√2 < 64 and 30√2 < 64; (iii) the region Ω₁ and the path of step 2 stay in Ω₁, have Re = x + t, \|path\| ≥ R and speed ≤ √2, and min(\|s\|, πλ/4) ≥ R for λ ≥ 2R; (iv) the operator −∫₀^∞ e^(−t) b g dt maps the ball \|e\| ≤ 1/2 into itself and contracts it (constants (17/64)√2 and (15/64)√2, both below 1/2) | `strictMonoOn_of_deriv_pos`, `intermediate_value_Icc`, `norm_integral_le_of_norm_le`, `integral_exp_neg_Ioi_zero` | that equation (2) has the form e_ω = e + b(a₁, a₂, a₃, e) (the note's check A); Lemma 1 (Koebe); the fixed point in a space of analytic functions, its independence of the path, and the identification of arg δ(ω_t) with a Φ of (i) (steps 3 to 6) | S, done (#1329) | low |
| 61 | The space and the operators of [proof/A_all.md](A_all.md) §2 (§6 for `A_e`, `H_e`) | For a positive submultiplicative weight `w` with `w 0 = 1` (the note's `ρ^j`, and `ρ^j (1+\|μ\|)^k` for Lemma 1), the finitely supported families `ℂ[ℕ × ℤ]` with the convolution product and the norm `Σ \|f_p\| w(p)` are a normed commutative ℂ-algebra, and its completion is a complete normed commutative algebra with unit whose elements are the families with `Σ \|f_p\| w(p)` finite: `‖f‖ = Σ \|f_p\| w(p)`, `\|f_p\| w(p) ≤ ‖f‖`, `f` determined by its coefficients. A monomial operator `f_p ↦ t(p) f_p` at index `φ(p)` has norm ≤ C when `‖t(p)‖ w(φ p) ≤ C w(p)`; `∫₀^u` has norm ≤ ρ and `shiftDown` ≤ 1/ρ; `A_e(ω)`, `B(ω)` (coefficients `(1+e(2j+1))/(2j+1+iμω)`, `2(j+1)/(2j+2+iμω)`) are bounded for complex `ω` with `Re ω ≠ 0` (by `2 + 2\|Im ω\|/\|Re ω\|`, and by `1+e`, `1/ρ` for real `ω`) and differentiable in `ω` in the operator norm; `H_e` (`1/(1+e₁(2j+2))`) has norm ≤ 1 and is continuous in `e` strongly, not in norm | `UniformSpace.Completion` (`NormedCommRing`, `NormedAlgebra`), `AddMonoidAlgebra`, `ContinuousLinearMap.completion`, `BoundedContinuousFunction`, `NormedSpace.exp`, `tendsto_tsum_of_dominated_convergence` | an ℓ¹ convolution algebra (built here as the completion); the coefficient formula of the product on the completion (it is `Fin1.cf_mul` on the dense part) | M, done (#1329) | high: it is the space of every statement about F |
| 62 | The map `F` of [proof/A_all.md](A_all.md) §2, §3 and §6 on `𝒜₁ × ℂ`, and the certificate for every D ≥ 200 with it | `F(Y, ω; e) = (Y − A_e(ω)(cZ), Y_{0,1} + Y_{0,−1})`, `c = exp(½∫E)`, `W = cY`, `Z = B(ω)W`, `E` the unique fixed point of `Φ(E) = H(P + e₁uE(P−E))`, `P = ½(Y² + e u Z²)`: the fixed point is unique in the algebra (the coefficient of `u^j` comes from the lower ones); at `e = 0` it is `Y²/2`, `c = exp(¼∫Y²)`; `F` maps the odd harmonics to the odd harmonics; for a given field `E`, `F` is differentiable at `Re ω ≠ 0` with the note's derivative (`δc = c·I(d)`, `δW`, `δZ`, `δG`, `F′h = (h₁ − Aδ G − h₂ ∂_ωA·G, …)`); at `e = 0` this holds with no hypothesis; for `e > 0`, where `Φ(·; Y, ω)` contracts a ball, `E` is differentiable with `d = Φ_E d + Φ_Y h` and `F` is continuous in `e` within a box; the certificate theorem of row 54 then holds for this `F` with the differentiability part of `Encl` and the continuity in `e` proved | `hasFDerivAt_exp`, `HasFDerivAt.clm_apply`, `ContractingWith.exists_fixedPoint'`, `WithLp.prodContinuousLinearEquiv`, `Units.oneSub`, `HasFDerivAt.le_of_lipschitzOn`, `NormedSpace.map_exp_of_mem_ball` | the differentiability of a parametric fixed point (proved here, `NKFixed.lean`); the Ehlich–Zeller and Chebyshev step (not done) | L, done except the nodes-to-box step (#1329) | high: removes the form of F from the hypotheses of the certificate |
| 63 | Lemma 1 of [proof/A_all.md](A_all.md) §2 (with the equations of §6): a real zero of `F` solves the differential equations | For `0 ≤ e < 1`, real `ω ≠ 0`, `E = Φ(E)` and `Y = A_e(ω)(cZ)`: for `\|u\| < ρ` and real `θ` the sums of the series of `Y, c, Z, W, E` are differentiable in `u` (holomorphic) and those of `Y` and `uZ` in `θ`, and (a) `2u y_u + y + ω y_θ = cz + e(2u(cz)_u + cz)`, (b) `2u (uz)_u + ω (uz)_θ = 2u (cy)_u` (this is `u(2T+2+ω∂_θ)Z = 2T(cY)`), (c) `(1+2e₁)E + 2e₁uE_u = P + e₁uE(P−E)`, (d) `2u c_u = c u E`; all series are `2π`-periodic in `θ` and, for odd `Y`, change sign at `θ + π` | `hasDerivAt_tsum_of_isPreconnected`, `hasDerivAt_tsum`, `HasDerivAt.cexp`, `Function.Injective.tsum_eq`, `NormedSpace.map_exp_of_mem_ball` | smoothness of `y` in `θ` beyond the first derivative (the note's bootstrap with the weights `(1+\|μ\|)^k`; at `e > 0` it needs the contraction of `Φ` in each weighted algebra) | M, done (#1329) | medium: the link between a zero of F and a solution of the equations |
| 64 | The zero is real, and `y` is smooth in `θ` ([proof/A_all.md](A_all.md) §2 Lemma 1, §3 Lemma 2: "it is real when X′ commutes with the reflection") | The reflection `τ`: `Y_{j,μ} ↦ conj Y_{j,−μ}` is a conjugate-linear isometric ring homomorphism of the algebra; with `ω ↦ conj ω` it commutes with `F` at every real `e` (so `E = Efix` is `τ`-invariant by uniqueness) and preserves `𝒜₁ × ℂ`. A unique zero of Lemma 2 in a ball about a `τ`-fixed center is `τ`-fixed, so `ω` is real and `Y_{j,−μ} = conj Y_{j,μ}`; for real `u`, `θ` the series of `y, c, z, E, cz` are real. The certificate for every real D ≥ 200 gives a branch of real solutions of Lemma 1 (`certificate_real`), and the D = ∞ zero is real (`certificate_inf_real`). At `D = ∞` every zero has `Σ \|Y_{jμ}\| ρ^j (1+\|μ\|)^k < ∞` for every `k` (the bootstrap of §2 closes at the radius `ρ`: `A` gains `(1+\|μ\|)^{-1}`; `B`, `∫`, products and `exp` keep the weight), so `y(u, ·)` and `z(u, ·)` are `C^∞` for `\|u\| ≤ ρ` | `Completion.mapRingHom`, `NormedSpace.map_exp_of_mem_ball`, `Complex.conj_tsum`, `Equiv.tsum_eq`, `contDiff_tsum`, `iteratedDeriv` | smoothness at `e > 0` (needs `E` in each weighted algebra, and `A_e` gains nothing uniform in `j`: the interior radii `ρ' < ρ`); joint smoothness in `(u, θ)` (only analytic in `u` (Lemma 1) and `C^∞` in `θ`, separately) | M, done (#1329) | high: the solutions of the note are real functions |
| 65 | `FieldWF`: `E` is well defined on the whole ball of Lemma 2 ([proof/A_all.md](A_all.md) §6 "E is well defined") | On a closed ball `B(E₁, ε₁)` of the field, `Φ(·; e, ω, Y)` is `qb`-Lipschitz with `qb = (1 + e₁ρ Eb) · ½ e ρ K ν Zb Wb + e₁ρ(Pb + 2Eb)` (`ν = exp(ρ ε₁)`, `e₁ = e/(1−e)`) if `‖W‖ ≤ Wb`, `‖Z‖ ≤ Zb`, `‖P‖ ≤ Pb`, `‖E‖ ≤ Eb` there and `‖B(ω)‖ ≤ K/ρ` (the note's `q = ½‖Z₁‖‖W‖ + ‖R₁‖` with the norms on the ball); `‖B(ω)‖ ≤ (1/ρ)/(1−s)` when `\|ω − ω₀\| ≤ s \|ω₀\|`; if `qb ≤ q < 1` for every `e'` of the box, for every `y` within `R' > r` of the center, and `‖Φ(E₁; x) − E₁‖ < (1 − q) ε₁` at every `x` of the ball, then `FieldContrE` holds at every `x` of the ball and every `e` of the box: `FieldWF` | `Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le`, `ContractingWith.exists_fixedPoint'`, `NormedSpace.exp_add_of_commute_of_mem_ball`, `LipschitzOnWith.of_dist_le_mul` | the numbers themselves (the norms of `W, Z, P, E` on the ball: `nk_box.py` has them at the nodes, grown to the neighbors, but stores none and does not enlarge them for the ball of `x`) | M, done (#1329) | high: the one inequality between norms that gives `FieldWF` |
| 66 | From the nodes to the whole box, and the centers as polynomials ([proof/A_all.md](A_all.md) §7) | The center `x̄(e) = Σ x̄_k T_k(s)` and the inverse are continuous in `e`; their end values are `Σ x̄_k`, `Σ (−1)^k x̄_k`; from the stored ω lists (`nk_boxI.json`, `w`): `\|Re ω̄(e)\| ≥ 3.7 > r` on every box and the ω parts of the three center distances are at most `4e-20`, `3.1e-18`, `3.5e-18` (kernel), so the `Y` part of each distance has the budget `deltaIJ − gapIJ`; `certificate_poly` is the certificate with real zeros for polynomial centers and inverses. For `f` with values in a Banach space, analytic on the ellipse of parameter `ϱ` and bounded by `B` there: its Chebyshev series converges to `f` on `[−1, 1]` and `‖a_k‖ ≤ 2Bϱ^{-k}` (`chebCoeffs_of_ellipse`: Cauchy on the annulus, Mathlib's Fourier series theorem, Hahn–Banach); `‖f − Σ_{k≤d} a_kT_k‖ ≤ ε = 2Bϱ^{-d}/(ϱ−1)`; Bernstein `‖t′‖ ≤ d‖t‖` for trigonometric polynomials by Riesz's interpolation formula (hence Ehlich–Zeller with the factor `1 − πd/(2N)`); the Riesz–Szegő formula `cos c · t(θ) + (sin c/d) t′(θ) = Σ_{k<2d} (−1)^k g_k t(θ + (c + kπ)/d)`, `g_k = sin²c/(4d² sin²((c+kπ)/(2d)))`, `Σ g_k = 1`, the van der Corput–Schaake inequality `t² + (t′/d)² ≤ ‖t‖²`, the `d`-Lipschitz bound of `arccos(t/(S(1+ε)))`, and Ehlich–Zeller with the sharp factor `cos(πd/(2N))` for `d < N`; and `sup ‖f‖ ≤ (m + ε)/c + ε` if `‖f(x_j)‖ ≤ m` at the zeros of `T_N` (`nodes_to_box_sharp`, `nodes_to_box_weak`) | `Polynomial.Chebyshev.T`, `T_real_cos`, `abs_eval_T_real_le_one`, `hasSum_fourier_series_of_summable`, `circleIntegral_eq_of_differentiable_on_annulus_off_countable`, `exists_dual_vector''`, `geom_sum_eq`, `mul_neg_geom_sum`, `Complex.exp_eq_one_iff`, `Convex.norm_image_sub_le_of_norm_hasDerivWithin_le`, `Real.hasDerivAt_arccos`, `IsCompact.exists_isMaxOn` | the `Y` parts of the center distances and of the record's center (not stored); `B, ϱ, d, τ` of each box (printed by `nk_box.py`, not stored); the analyticity of the note's columns in a complex `e` | L, done (#1329) | medium: removes the continuity, the ω parts of the distances and the classical inequalities from the hypotheses |
| 67 | Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md), step 1: the center's solution (series in x, any real n > 1) | for real n > 1 and every a, the formal solution of E1–E4 with b₀ = c₀ = 1, p₁ = a, m₁ = −a (row 43) has positive radius, ρ = X₀/(4(\|a\| + 1)), X₀ = 1/(40 (n + 1)²): \|b_i\| ρ^i ≤ 2, \|c_i\| ρ^i ≤ 2, \|p_i\| ρ^i, \|m_i\| ρ^i ≤ 1; its sums solve E1–E4 for \|x\| < ρ, with M = 0 and β = ((c − x)p − (c + x)m)/(2x) = a; it is the only such solution with b₀ = c₀ = 1, p₁ = a among sums of series of positive radius | `PowerSeries`, `Finset` sums, `hasDerivAt_tsum_of_isPreconnected`, `tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm` | the weighted sums `nm` and the majorant step (the denominators are j − 1 + n, j, (j − 1)(j − 1 + n), and the factor j of X p′ is absorbed) | S–M, done (#1329) | medium: the one convergence proof of a series solution |
| 68 | Theorem 1, step 1: the center's solution starts in the cone and reaches y = 1 | for n > 1 and N > n/2 (a² = (2N − n)/(4N)), the center's curve (y, χ) = (c/x, 1 − ψ) has, for 0 < x ≤ x₁, 1 < y, 0 < χ, y χ < 1, g = 2(y − 1)χ − (1 − χ)² > 0 (S4), P = p² + m² > 0, q > 0, and solves dχ/dy = −2N(1 − yχ)/(y² − 1 + κ(y − χ)²) with κ = 2N/n − 1; g > 0 stays on (1, y(x₁)] (barrier: 1 + κ < 2N iff n > 1); the solution from its end point exists on (1, y(x₁)], stays in the cone and ψ → 0, with ψ² ≤ T w^(1+ε), ε = (n − 1)/(2(n + 1)), so ψ²/w → 0 (q → Q) | `ContinuousAt.eventually_lt`, `HasDerivWithinAt`, rows 56 | the series' expansion to second order (p₂ = m₂ = a/(n + 1)) and the barrier for g | S–M, done (#1329) | medium |
| 69 | Theorem 1, steps 2 and 3: the node at N not whole | the divisors 2i + 2Nj − 2 ≥ i + j (smallest value 2) and \|2i + 2Nj − 2N\| ≥ min(2, 2δ), ≥ min(1, δ/N)(i + j) for N > 1 with \|N − k\| ≥ δ; near a whole k all but the divisor of ξ^k are ≥ 1; the slow series of (S7) converges for N not whole (Briot–Bouquet by majorants) and its sum solves the plane system; a solution within \|ψ − ψ₀\| ≤ w differs from it by C w^N (1 + o(1)); the center's curve does so with no such assumption (ψ²/w → 0 from (S4) gives an integrable rate) | `MonotoneOn.tendsto_nhdsWithin_Ioo_right`, `monotoneOn_of_deriv_nonneg` | Poincaré's coordinates (the change of variables), tangency of the center's curve, Dulac's normal form with a parameter | S–M, partly done (#1329) | large (the full theorem) |
| 70 | The Schwarz reflection principle ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), Theorem A, steps 1 to 3) | `U` open, with `conj z ∈ U` for every `z ∈ U` with `Im z ≤ 0`; `f` continuous on `U ∩ {Im z ≥ 0}`, holomorphic on `U ∩ {Im z > 0}`, real on `U ∩ ℝ`: then `f` above and `conj f(conj z)` below is holomorphic on `U`. The same across any line `a + bℝ` (`b ≠ 0`), and across a horizontal line `Im w = y₀` or a vertical line `Re w = x₀`, with `f` holomorphic on either side. Control: for `f z = z + i` (not real) the reflected function is not holomorphic (`control_reflection_needs_real`) | Morera on a disc (`Complex.isConservativeOn_and_continuousOn_iff_isDifferentiableOn`), Goursat for a rectangle (`integral_boundary_rect_eq_zero_of_differentiable_on_off_countable`), `DifferentiableAt.conj_conj` | nothing; the rectangle across the axis is split in two, each in one closed half | S, done (#1329) | medium: every use of a boundary line in steps 1 to 3 |
| 71 | The area theorem, Bieberbach's \|a₂\| ≤ 2 and Koebe's quarter theorem (the wall of step 1) | (i) `G z = z + s₁ + s₂/z + τ(1/z)/z²` with `τ` holomorphic on the unit disc and `G` one to one on `\|z\| > 1`: `\|s₂\| ≤ 1`. (ii) `φ` holomorphic on the disc, `φ 0 = 1`, `y φ(1/y)` one to one on `\|y\| > 1` and omitting `w`: `\|φ'(0) − w\| ≤ 2`. (iii) `f` holomorphic and one to one on the unit disc, `f 0 = 0`, `f'(0) = 1`: `\|a₂\| ≤ 2` and every `w` with `\|w\| < 1/4` is a value (constant `1/(C+2)` with `C = 2`, so `4/d` of Lemma 1 stays). (iv) `G` one to one on `B(c, d)`: the image contains `B(G c, d\|G'(c)\|/4)`; if `G ≠ 0` there, `d\|G'(c)\| ≤ 4\|G(c)\|`, and on an open `Ω` `dist(ω, Ωᶜ)\|G'(ω)\| ≤ 4\|G(ω)\|`. Controls: `z + 1/z` has `\|s₂\| = 1` and `z/(1−z)²` omits `−1/4` (`control_area_attained`, `control_koebe_sharp`) | `MeasureTheory.lintegral_abs_det_fderiv_eq_addHaar_image`, `Complex.integral_comp_polarCoord_symm`, `circleIntegral_eq_zero_of_differentiable_on_off_countable`, `Measure.addHaar_image_linearMap`, the open mapping theorem (`AnalyticAt.eventually_constant_or_nhds_le_map_nhds`), `DifferentiableOn.isExactOn_ball` (the analytic square root) | nothing | S, done (#1329) | high: the only quarter theorem here; no Mathlib theory of univalent functions |
| 72 | Lemma 1 on a disc that meets one boundary line, and step 3 of Theorem A ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md)) | (i) `ζ` continuous on `B(ω, d) ∩ {Im φ ≥ 0}` and holomorphic on `{Im φ > 0}` (`φ w = (w − a)/b`, `\|b\| = 1`, the line is `Im φ = 0` and `ω` is on the good side), real on the line, with values in the upper half plane inside, one to one, and omitting the real value `c₀`: `ζ` extends to a holomorphic `F` on the disc and `d\|F'(ω)\| ≤ 4\|ζ(ω) − c₀\|` (for `ω` inside, `d\|ζ'(ω)\| ≤ 4\|ζ(ω) − c₀\|`; for every real `c₀` that `ζ` omits, so for `1, 0, −κ` with the one `F`; `\|F'(ω)/(ζ(ω) − c₀)\| ≤ 4/d` is `\|a_i\| ≤ 4/d`). (ii) Step 3: `g` bounded and holomorphic on the upper half disc around the cone `x₀`, continuous up to the segments, real on the right one: `g` extends holomorphically to the disc iff `g(t₀)` is real at one point of the left segment, given that realness at `t₀` spreads along the segment (`cone_smooth_iff`), which follows from the uniqueness of ODE solutions when `g` on the segment solves `u' = Φ(x, u)` with `Φ(x, conj z) = conj Φ(x, z)` and `Φ(x, ·)` Lipschitz on a set containing `g` and `conj g` (`real_of_ode`, `cone_smooth_iff_ode`) | `lemma1_line` is `DSS.Reflection.reflection_line` plus `koebe_distortion`; step 3 is `reflection_core`, the removable singularity theorem (`Complex.differentiableOn_update_limUnder_of_bddAbove`) and the identity theorem (`AnalyticOnNhd.eqOn_zero_of_preconnected_of_frequently_eq_zero`) | what step 0 gives for `ζ` (the Schwarz–Christoffel map: one to one, real on the four lines, upper half plane, omitted values `0, −κ, 1`) is a hypothesis of `lemma1_line`; that `g` on the left segment solves such an ODE (the note's (2), real there) with a Lipschitz set (the denominator `1 + a₁h + gh²` away from 0) is the hypothesis of `cone_smooth_iff_ode` (`hprop` of `cone_smooth_iff` is its consequence); the geometry of the four lines is not in Lean | S, done (#1329) | medium |
| 73 | Smoothness of the solution in `θ` at finite `D`, and in `(u, θ)` together ([proof/A_all.md](A_all.md) §2 Lemma 1, §6) | For a zero `(Y, ω)` of `F` at `e ∈ [0, 1)`, `ω` real, `ω ≠ 0`, with `q = qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0 < 1` (the note's `q = ½‖Z₁‖‖W‖ + ‖R₁‖ < 1`) at the field `E = Efix`: `Σ \|Y_{jμ}\| s^j (1+\|μ\|)^k < ∞` for every `s < ρ` and every `k`; the same for `E`, `c`, `Z`, `cz`; and `y, E, c, z, cz` are `C^∞` real functions of `(u, θ)` on `\|u\| < s`. At `e = 0` no hypothesis. | The implicit function theorem on a Banach space (`ContDiffAt.toOpenPartialHomeomorph`), `contDiff_tsum`, power series with values in a Banach space (`HasFPowerSeriesOnBall`), `NormedSpace.exp_analytic` | The gain `(1 + e(2j+1))/(2j+1+iμω)` of `A_e` costs radius (`wfin_gain`); the rotation `θ ↦ θ + t` as a ring automorphism commuting with `Φ`; `‖∂_EΦ‖ ≤ q` at every radius `s ≤ ρ` | done | the last step of "a smooth solution for every real `D ≥ 200`" in `θ` and `(u, θ)` |
| 74 | The columns lemma and `X = 1 + finite rank` ([proof/A_all.md](A_all.md) §3 "`Z` is the largest `\|(1 − X′F′(x₀)) e\|` over the unit vectors", §7) | `‖T‖ ≤ Z` for `T : EOdd →L EOdd` when `‖T e_c‖ ≤ Z ‖e_c‖` for the columns `e_{jμ} = u^j e^{iμθ}` (`μ` odd, norm `ρ^j`) and `e_ω = (0, 1)`; `BoxHyp.contr` is such a statement. `chebPoly K X a b e = 1 + finite rank` when `X_0 − 1` and every `X_k` have finite rank (finite sums of `x ↦ f_i(x) v_i`). | `HasSum`, `ContinuousLinearMap.opNorm_le_bound`, `Submodule.finiteDimensional_of_le` | the partial sums of `Σ Y_{jμ} u^j e^{iμθ}` converge in `EOdd` and `‖T x_S‖ ≤ Z‖x‖`; the real scalar action of `chebPoly` on operators is the complex one by `(r : ℂ)` | done | `BoxHyp.idfin` becomes a statement on the finite lists of the inverse polynomial; `BoxHyp.contr` a statement on columns |
| 75 | The numbers of the box step ([proof/A_all.md](A_all.md) §7: `cos(πd/2N)`, `ε = 2Bϱ^{-d}/(ϱ−1)`, `τ`, `qb`) | A rational lower bound of `cos(πd/(2N))` (`cosLow`, `Real.cos_bound` and `k` doublings), `‖f‖ ≤ (m + ε)/c + ε` on `[−1, 1]` for `c ≤ cos(πd/2N)`, `ε ≥ 2Bϱ^{-d}/(ϱ−1)` (`box_bound`), `qb ≤ qbRat` with `exp(ρε) ≤ 1/(1−ρε)` (`qb_le_rat`, `qb_le_box`); a generator of the per-box numbers with one kernel check each | `Real.cos_bound`, `Real.exp_bound_div_one_sub_of_interval` | the numbers themselves are not stored by `nk_box.py` (list in the report of leansmooth) | the generator is done; the data are a separate agent's | the box step becomes a kernel check once `nk_box.py` stores the list |
| 76 | Numbers that hold near a node, and the nodes' neighborhoods cover the box ([proof/A_all.md](A_all.md) §7; `nk_box.py` `sample`, `node`) | `FieldNumsLoc P e x₀ r`: `FieldNumsAt` for the `e′ ∈ P` within some `δ > 0` of `e`, enough for `FieldWF` (`fieldWF_of_loc`). `NodeNums P x₀ ek de y1 w1`: the norms of `W, Z, P, E` on a ball of the field, `qb ≤ q < 1`, the residual below `(1 − q)ε₁`, for every `e′ ∈ P` with `\|e′ − ek\| ≤ de` and every `(Y, ω)` within `y1`, `w1` of the center at the node (`‖B(ω)‖ ≤ K/ρ` from `w1 ≤ s\|ω_k\|`, `K ≥ 1/(1−s)`). With the nodes `rnode N i = round(cos((2i+1)π/(2N)) 2³⁰)/2³⁰` (`2 ≤ N ≤ 1000`), `gapAt` the program's `gap`, `y1, w1 ≥ R′ + Σ_k ‖c_k‖ min(2, k² gap(1+η))`, every `e` of the box has `FieldNumsLoc`; `\|T_k(s) − T_k(s′)\| ≤ k² \|s − s′\|` on `[−1, 1]`; `BoxHypL` (`BoxHypN` with `FieldNumsLoc`), `boxHypL_smooth`, `certificate_poly_numbers_loc_smooth` (the certificate with real, smooth zeros), `boxHypL_of_nodes` | `Real.cos_sub_cos`, `Real.arccos_cos`, `round`, `abs_sub_round`, `Nat.find` | the norms at the nodes (`grow`, not stored) | M, done (#1329) | high: the program's norms are node-local, `FieldNumsAt` asked them on the whole box |
| 77 | The shift of the nodes ([proof/A_all.md](A_all.md) §7: "The nodes are rounded to multiples of 2⁻³⁰, which lowers the cosine by at most `dN·2⁻³⁰`"; `nk_box.py:32, 134`) | (i) Cauchy: `f` analytic on `Ell ϱ` (the image of the annulus, `= {\|w−1\|+\|w+1\| < ϱ+1/ϱ}`), `‖f‖ ≤ B` there: `‖f(x) − f(x′)‖ ≤ B/(a−1) \|x − x′\|` on `[−1, 1]`, `a = (ϱ+1/ϱ)/2`, so `‖f‖ ≤ (m + 2⁻³¹B/(a−1) + ε)/c + ε` if `‖f(rnode j)‖ ≤ m` (`box_bound_shift`). (ii) the allowance follows: for `1 ≤ d < N ≤ 1000`, `c + dN2⁻³⁰ ≤ cos(πd/(2N))` and the values at `rnode` give `‖f‖ ≤ (m + ε)/c + ε` (`ez_shift`, `box_bound_prog`): Bernstein in `θ`, with `\|arccos y − θ_j\| ≤ 1.01 N δ` (`sin θ_j ≥ 1/N`), `δ = 2⁻³¹`; the proof loses only the factor `1.01·2⁻³¹` of `2⁻³⁰` | `Complex.norm_deriv_le_of_forall_mem_sphere_norm_le`, `Convex.norm_image_sub_le_of_norm_hasDerivWithin_le`, `Real.hasDerivAt_arccos`, `IsAlgClosed.exists_pow_nat_eq` | nothing | S–M, done (#1329) | medium: removes the shift from the hypotheses of the box step |
| 78 | The analytic extension of `F` to complex `e`, the columns on the ellipse, and the far columns ([proof/A_all.md](A_all.md) §3, §7: "H has poles", "The bound B on the ellipse", "High powers") | `nuBC`, `AopC`, `HopT N₀` (`H` frozen above the power `N₀`: `coef_HopT`), `PhiT`, `FgenC` for complex `e`; at real `e` `AopC = Aop`, `FgenC = Fgen`, `PofC = Pof` and `H f = H̃ f` when `f` has no power above `N₀` (`Hop_eq_HopT_low`): **`F̃` is not the old `F` at real `e` above the power `N₀`**, they differ by the note's `τ`. `PhiT`, `FgenC` are `C^∞` in `(E, Y, ω, e)` where `Re ω ≠ 0`, `e ≠ 1`, `1 + e₁(2m+2) ≠ 0` (`m ≤ N₀`; `good_of_re`: `Re e > −1/(2N₀+1)`); one ball of the field contracted for every `e` of the ellipse and `y` near the center gives `E(e)` holomorphic (`holo_E`, iterates), `d(e) = (1 − ∂_EΦ̃)⁻¹ ∂_yΦ̃ h` holomorphic, the column `colT = (F̃(·; e))′ h` holomorphic (`holo_colT`), and `s ↦ h − X̂(s) F̃′ h` holomorphic on `Ell ϱ` (`column_holo`); `column_bound_prog_real`: the real column is at most `(most + τ + ε)/cos′ + ε + τ`; `lip_PhiT`, `cnums_of_numbers`: the ball's contraction from the norms and `‖H̃‖ ≤ gH`; `contr_of_numbers`: `‖1 − X dF‖ ≤ max(Znear, Zfar, Zw)`; `contr_of_near_high_wide`: `‖1 − X dF‖ ≤ max(Znear, Zwide, zHigh, Zw)` with `zHigh` the note's `high` from the norms of the fields; `high_column_nums`: the columns at the powers `≥ J+2` are at most `(1/(2J+3) + e)(c²/ρ + d0 (cW + ρG)/(2(J+3)))` (`d0 = (Y1 + Z1 c/ρ)/(1−q)`) when `X` is the identity on the vectors of order `J+1` | `TendstoLocallyUniformlyOn.differentiableOn`, `DifferentiableOn.analyticOnNhd`, `ContDiffAt.fderiv_right`, `differentiableAt_inverse`, `hasFDerivAt_fixedPoint` (ours), `Van` (ours) | the `τ` of the note; the columns at high harmonics (`wide`); `X` is the identity outside the block; the numbers on the ellipse | L, done except `τ` and `wide` (#1329) | high: the analyticity hypothesis of `nodes_to_box_sharp` is gone, and `high` is a theorem |
| 79 | Step 0 of Theorem A: the map `ω(ζ) = N ln((ζ + κ)/(1 + κ)) − (n/2) ln ζ` is one to one from the upper half plane onto the slit strip ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md)) | For `n, κ > 0`, `L = nκ/2`, `N = n(1+κ)/2`, principal logarithms: `ω` is holomorphic on `Im ζ > 0` with `ω'(ζ) = L(ζ − 1)/(ζ(ζ + κ))` (`omega_hasDerivAt`); one to one (`omega_injOn`); its image is `{−nπ/2 < Im ω < Lπ}` without the half line `{Im ω = 0, Re ω ≥ 0}` (`omega_image`); its inverse is holomorphic on that set, with values in the upper half plane and derivative `1/ω'(ζ)` (`omega_inverse`); `omega_eq_note`: the formula is the note's. No argument principle: `(α, β) = (arg(ζ + κ), arg ζ)` runs over `0 < α < β < π` (law of sines), `Im ω = Nα − (n/2)β` is linear, on the level `Im ω = c` with `β` as parameter `Re ω = U_c(β)` has `U_c' < 0` by `N² cot(a + b) < M² cot a + L² cot b` (`cot_key`), and the limits at the two ends (`−∞` at `β = π`; `+∞` at `b₀ = max(−c/M, c/L) > 0`; `0` at `b₀ = 0`, with `sinc`) give the image | `strictAntiOn_of_deriv_neg`, the intermediate value theorem (`intermediate_value_Icc'`), `HasDerivAt.of_local_left_inverse`, the open mapping theorem (`AnalyticOnNhd.is_constant_or_isOpen`), `Real.sinc`, `Complex.arg_mul_cos_add_sin_mul_I` | nothing | S, done (#1329) | high: all of Theorem A runs through ζ(ω) |
| 80 | Steps 0 and 1: the boundary values of `ζ(ω)` and Lemma 1 on the slit strip | `ω` is continuous on the closed upper half plane without `0, −κ` and takes on the real axis `Im ω = Lπ` (`ζ < −κ`), `−nπ/2` (`−κ < ζ < 0`), `0` (`ζ > 0`, `Re ω = Fre ζ ≥ 0`, `Fre 1 = 0`, decreasing on `(0, 1]`, increasing on `[1, ∞)`); `omegaML_preimage_bound` (properness) and `omegaML_im_sign` (the sign of `Im ω` near the slit) give three continuous extensions of the inverse: `Zup` (on `0 ≤ Im ω ≤ Lπ`, `ω ≠ 0`; `ζ ≥ 1` on the upper side of the slit), `Zlo` (below; `0 < ζ ≤ 1` on the lower side) and `Zst` (the closed strip without the slit), each a right inverse of `ω`, real exactly off the open strip, one to one, holomorphic on the open strip (`Zup_package`, `Zlo_package`, `Zst_package`, `Z_injOn`, `boundary_values`); control `control_slit_two_sides`: `ω` is not one to one on the closed half plane. Lemma 1: for `d ≤ \|ω\|`, `2d ≤ Lπ`, `2d ≤ nπ/2` (`lemma1_up`, `0 ≤ Im ω ≤ Lπ`; `lemma1_lo`, below) and for `Re ω ≤ 0`, `d ≤ \|ω\|`, `2d ≤ Nπ` (`lemma1_st`) there is a holomorphic `F` on `B(ω, d)`, equal to `ζ` on the good side, with `\|F'(ω)/(ζ(ω) − c₀)\| ≤ 4/d` for `c₀ = 0, −κ, 1`; at an interior point `\|a_i\| ≤ 4/d` for `a₁ = ζ(ζ + κ)/(L(ζ − 1)²)`, `a₂ = (ζ + κ)/(L(ζ − 1))`, `a₃ = ζ/(L(ζ − 1))` (`ai_bound_up`, `ai_bound_lo`, `ai_bound_st`; in the note's `λ` and `d = min(\|ω\|, πλ/4)`, `min(\|ω\|, πN/2)`: `lemma1_note_up`, `lemma1_note_lo`, `lemma1_note_st`) | Tychonoff-free compactness (`IsCompact.tendsto_nhds_of_unique_mapClusterPt`), the mean value theorem, `lemma1_ratio_thm` (row 72) | nothing | S, done (#1329) | high |
| 81 | Step 2 of Theorem A on the part of Ω₁ and Ω_c that horizontal rays reach, and the link to step 3 | For `R ≥ 128`, `R ≤ L`, `R ≤ n/2`, on `Wup R L = {R ≤ y ≤ Lπ} ∪ {0 ≤ y ≤ R, x ≥ R}` and `a_i` the functions above with `ζ = Zup`: the operator `T e(ω) = −∫₀^∞ e^(−t) b(a(ω + t), e(ω + t)) dt` is a contraction of the ball `\|e\| ≤ 1/2` of the bounded continuous functions (`(17/64)√2`, `(15/64)√2 < 1/2`, leanwhole's `T_ball`, `T_lip`); its fixed point `e` is unique, holomorphic in the interior (the iterates are, by the Cauchy estimate and differentiation under the integral; Weierstrass), real on the top line and the upper side of the slit, solves `e' = e + b` in the interior, and is the only continuous `e'`, `\|e'\| ≤ 1/2`, that does (`step2_upper`; `step2_lower` on `Wlo` with `Zlo`: real on the bottom line and the lower side). Link: if `E` is continuous, holomorphic inside, bounded and real on the bottom line on `Re ω ≤ −X` (the center's solution near the cone), then `ζ ↦ E(ω(ζ))` on `B(−κ, ρ) ∩ {Im ≥ 0}`, `ρ ≤ coneRadius M L (X + 1)`, satisfies the hypotheses of `cone_smooth_iff_ode` (`cone_transport`, `step3_link`) | Banach's fixed point theorem (`ContractingWith.fixedPoint`), `hasDerivAt_integral_of_dominated_loc_of_deriv_le`, `Complex.norm_deriv_le_of_forall_mem_sphere_norm_le`, `TendstoLocallyUniformlyOn.differentiableOn`, `integral_Ioi_mul_deriv_eq_deriv_mul` | the diagonal part of Ω₁ (`x − y ≤ −2R`), where the integral depends on the path and its independence (Cauchy on a non-convex region) is not proved, so `e` near the cone is a hypothesis of `step3_link`, as are its ODE data (`Φ`, the Lipschitz set) | partial (#1329) | high |
| 82 | Exponential weights and the columns at high harmonics, `wide` ([proof/A_all.md](A_all.md) §3 "High harmonics"; `nk_point.py:337-355`: `moved`, `aw`, `land`, `beyond`, `wide`) | `Bd v C g`: every finite partial sum of `\|g_p\| v(p)` is at most `C`. The weights `uW r σ (j, μ) = r^j e^{σ\|μ\|}` (an algebra weight, `uW_add`) and the same weight centered at `m`, `vW r σ m`; with `r = ρx` the norm of the second kind. `Bd.mul`: `v(p+q) ≤ u₁(p)v₁(q) + u₂(p)v₂(q)` gives `Bd v (A₁B₁ + A₂B₂) (fg)` (`Bd.mul1`: the norm of a product, `‖fg‖ ≤ ‖f‖‖g‖`); `∫`, `B`, `A`, `H` act with `ρ` replaced by `r` (`Bd.integ_vW`, `Bd.Bop_vW`, `Bd.diag_vW`); `Bd.tail`: the mass at harmonics `k` or more from `m` is at most `e^{-σk}` times the centered norm. The derivative of the field and `δG` of a column in a centered weight (`dE_bd`, `delta_bd`: `q = Z₁W/2 + R₁`, `d₀ = (Y₁ + Z₁c/r)/(1−q)`, `op = c²/r + d₀(cW + rG)/2`, the program's `Norms`). **`wide_column`: a column `u^j e^{iμθ}`, `j ≤ J+1`, `\|μ\| ≥ M₂+2`, of `1 − X dF` at one `e` is at most `ρ^j · wideNum`** (`wideNum` is the program's `beyond(kk) + land`: `gg(c²/ρ + d₀cW/2) + d₀ρG/(2xx) + ef·min(op, ((2J+3)op + lift)/xx) + Af·moved(kk) + Σ_m aw[m] moved(M₂+2−m)`, without `errf`). `WideAt` (the program's numbers at one `e`), `wide_of_WideAt`, **`contr_of_near_high_wide_pos`: `‖1 − X dF‖ ≤ max(Znear, Zwide, high, Zw)` with `hnear` asked for `μ > 0` only** (the reflection: `reflOdd_colY`, `dFodd_refl`, `norm_colV_neg`) and `hX` derived | `Finset.sum_le_sum`, `Real.tsum_le_of_sum_le`, `Real.exp_add`, `Filter.Tendsto.mul`, `hasFDerivAt` of `exp` | the stored numbers (`Norms` at weights `1`, `σ`, `x`; `aw`; `moved`; `X′`'s column weights) | L, done (#1329) | high: the program's `wide` is a theorem of its numbers |
| 83 | `τ`: the real column and the column of `F̃` differ by at most `τ` ([proof/A_all.md](A_all.md) §7 "τ", "The small terms"; `nk_box.py:102-111`) | `delta_E`: `‖Ẽ − E‖ ≤ x^{-(N₀+1)}(‖P‖ₓ + e₁ρx‖E‖ₓ(‖P‖ₓ + ‖E‖ₓ))/(1−q)` (`norm_Dh_le`: `H − H̃` acts above `N₀` with a multiplier in `[−1, 1]`). The chain `c_diff … R1_diff` (`δc, δW, δZ, δG, δP, δY₁, δZ₁, δR₁`, second order kept), `S_diff`, `delta_d` (`δd ≤ (T + Δ₁)/(1−q̃)`, `T` the part of the right side above `N₀` in the weight `ρx`), `delta_diff` (`δG` of the column), `tau_G` (`tauGfull`); **`tau_col`: for any column `v` with no `ω` part (in the block or not) at a real `e = c + hx`, `‖colV − fcol‖ ≤ XA · tauGfull`** (so `hτ` of `unit_col_bound`); `tau_colY` is `tau_col` for `v = colY p` from the numbers alone (`hdn_colY`: `‖dE k‖ ≤ d₀K`, `Bd` of `S(E; d)` in the weight `ρx`); the column of `ω`: `tau_Gom`, `tau_colom`, `tau_colW` (`‖colV − fcol‖ ≤ XA·τ_ω + XAd·δG`) | `Complex.norm_exp_sub_one_le`-type bounds (`norm_exp_sub_one_le` of `NKFieldWF`), `HasDerivAt.unique` | `‖X̂(x)(Af, 0)‖ ≤ XA‖f‖` and `XA·tauGfull ≤ tV` (numbers); the identification of `X̂` with `X` | L, done (#1329) | high: `τ` is a theorem of the norms |
| 84 | `B` on the ellipse ([proof/A_all.md](A_all.md) §7 "The bound `B` on the ellipse"; `nk_box.py:117-125`) | `colT_bound`: the column of `F̃′` for a complex `e`, `‖(k − A_e δG̃, …)‖ ≤ K(2 + A·op)`, `op = c²k/ρ + d₀(cWk + ρG)/2`, `d₀ = g(Y₁ + Z₁ck/ρ)/(1−q)`, `q = g(kZ₁W/2 + R₁)` (`tilde_d_c`, `fderiv_FJ_apply`: the derivative of `F̃` is `(k − A_e δG̃, coef(0,1) k + coef(0,−1) k)`). `norm_T_le_ell`, `norm_chebsum_le`: `\|T_k(s)\| ≤ (ϱ^k + ϱ^{-k})/2` on the ellipse, so `‖X̂(s)‖ ≤ Σ t_k ‖X_k‖`. `fcol_bound`, **`B_colY`: `‖fcol(w)‖ ≤ ρ^j (1 + XO(2 + A·op))` on the ellipse** (the hypothesis `hB` of `unit_col_bound`); the column of `ω`: `colTom_bound`, `fcol_bound_om`: `1 + XO(A·bW·opz + Ad‖G‖)`, `bW ≥ ‖Ḃ W‖`, `Ad ≥ ‖Ȧ‖` | `HasDerivAt.unique`, `Polynomial.Chebyshev.T_add_two` | the numbers on the ellipse | M, done (#1329) | high: `B` is a theorem of the norms; only `CNums`'s numbers stay |
| 85 | Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md), step 2: C(N) is continuous between whole numbers | for 1 < n < 4, C(N) = lim at 0⁺ of r = (ψ_c − ψ₀)/w^N (`Cc n N`: the limit along every `ValidCenter`, the center's curve from a start x₁ in the cone and the plane solution through its end point; it does not depend on x₁) is continuous at every N₀ > 1, N₀ > n/2 that is not whole (hence on every (k, k + 1), k ≥ 2): the center series are continuous in the datum a and the start in the cone is uniform near a₀; the plane flow in the cone is Lipschitz in N and in its start (Grönwall); the slow series is continuous in N with one radius near a non-whole N₀; \|r_N(w) − C(N)\| ≤ A w^ε uniformly near N₀ (ε = (n − 1)/(2 (n + 1))) | `continuousOn_tsum`, `dist_le_of_approx_trajectories_ODE_of_mem`, `gronwallBound`, `ContDiffOn.exists_lipschitzOnWith`, `monotoneOn_of_deriv_nonneg` | the coefficient recursion's continuity in a, the explicit constants (T, L, ρm), the independence of the start | S–M, done (#1329) | large |
| 86 | Theorem 1, step 3: the pole of C at a whole k | for 1 < n < 4 and every whole K ≥ 2, C(N) (N − K) → −R_K/2 as N → K (N ≠ K, both sides), R_K = `Rk n K`: the reference curve Φ = P + a_K (w^K − w^N), P = Σ_(i<K) a_i w^i, a_K = R_K(N)/(2 (N − K)), has residual ≤ M w^(K+1) w^(−1/2) uniformly (the coefficients of the residual of P below K vanish by the recursion, the one at K is R_K, the ones from 3 K on vanish); q = (ψ_c − Φ)/w^N obeys q′ = h q + f with \|h\| ≤ L w^(ε−1), \|f\| ≤ M w^(−3/4), so q is bounded uniformly; ψ₀ − P − a_K w^K = O(w^(K+1)) for fixed N, so \|C(N) + a_K(N)\| ≤ M and C(N) (N − K) = −R_K(N)/2 + O(N − K) | `Polynomial.eval_eq_sum_range'`, `PowerSeries.derivative_coe`, `monotoneOn_of_deriv_nonneg`, `Real.add_one_le_exp` | the explicit Taylor remainder of the cut series, the forced linear bound | S–M, done (#1329) | large |
| 87 | Theorem 1 (b), assembled | for 1 < n < 4, k₀ ≥ 2: `NormalFormData n (Cc n) k₀` (row 57's hypothesis) holds with C the center's constant, and for k₀ > 1, k₀ > 2/(4 − n) there are infinitely many N, one in every (k, k + 1), k ≥ k₀, strictly increasing and unbounded, with `Cc n N = 0` | row 57's `echoFree_zeros` | the lift of the plane curve to x, the glue χ(y), the derivation of E1–E4 | S–M, done (#1329) | small |
| 88 | `X′` of a box from its stored matrices ([proof/A_all.md](A_all.md) §7 "The center and the inverse are polynomials", "The bound B on the ellipse"; `nk_point.py:254-270` `real`, `inverse`; `nk_box.py:58, 78, 81, 125` `poly`, `read`, `at`, `XO`) | `X′(e) = Σ_{k<K} T_k(s) X_k` (`XPoly`); `X_k` is `δ_k` (1 at `k = 0`, else 0) outside the block `S = blockCo J M` and the stored matrix `M k` on it in the units of the norm (`coordL i = ρ^j Y_{jμ}` or `ω`, `unitV i` the unit vector): `X_k v = δ_k v + Σ_{i∈S} (Σ_{q∈S} (M k i q − δ_k[i = q]) coordL q v) unitV i` (`blockOp`). From that form alone: `idfin_XPoly` (`X′ = 1 +` finite rank, the field `idfin`), `XPoly_out`, `hXout_of_form` (`X′` fixes every vector with no coordinate in the block and no `ω`: `hXout` of `wide_column`), `XPoly_refl` (`X′(e)` commutes with `reflOdd` at real `e` when `M k (refl i) (refl q) = conj (M k i q)` on the block: `hrefX`), `blockOpX`, `XhPoly` (the same on all of `XP ρ` and for a complex `s`; entire: `XhPoly_differentiable`), `XhPoly_real` (`X̂(x)` extends `X′(c + h x)`: `hXhX`); `opNorm_le_columns_XP` (the columns lemma on all of `XP ρ`, even harmonics included), `blockOp_unit` (`X_k` on a unit column is `Σ_i M_{k,i,c} u_i`), **`XhPoly_norm_le`: `‖X̂(s)‖ ≤ max(1, Σ_k t_k nM_k)` on the ellipse, `t_k = (ϱ^k + ϱ^{-k})/2`, if `Σ_{i∈S} \|M k i c\| ≤ nM_k` for every column `c`** (`hXO`; the program's `XO`, `nX`), **`XhPoly_diag_le`, `hXA_of_cols`, `hXAd_of_cols`: `‖X̂(w)(A f, 0)‖ ≤ XA‖f‖` and `‖X̂(w)(Ȧ f, 0)‖ ≤ XAd‖f‖` for every `f` if `XA ≥ 1 + e`, `XAd ≥ XA/\|ω\|` and `\|a_p\| · Σ_i \|Σ_k T_k(w) M_k(i, p)\| ≤ XA` on the block** (`hXA`, `hXAd`) | `Finset.sum_nbij'`, `LinearMap.mkContinuous`-free: `opNorm_le_bound`, `Summable.hasSum`, `norm_sum_le` | the stored matrices (`X.npy`: `Mat`, `nX`) | M, done (#1329) | high: removes five named hypotheses of rows 82 to 84 |
| 89 | The columns, `X′F` and `Z` of a box from numbers ([proof/A_all.md](A_all.md) §7; `nk_box.py:102-134`, `nk_point.py:318-358`) | **`near_col`**: the column `u^j e^{iμθ}` of `1 − X dF` is at most `ρ^j ((m + τ̄ + ε̄)/c₀ + ε̄ + τ̄)` at every `e` of the box (`unit_col_bound` with `hB` from `B_colY` and `hτ` from `tau_colY`: the real field's numbers `TauFields` at each `e`, `m` its value at the nodes, `ε̄ ≥ 2 B ϱ^{-d}/(ϱ−1)`); **`omega_col`**: the same for the column of `ω` (`fcol_bound_om`, `tau_colW`); `fres` (`s ↦ X̂(s) F̃(x₀(e); e)`), `holo_FJ`, `fres_holo` (holomorphic on the ellipse), **`B_F`: `‖X̂ F̃‖ ≤ XO (‖Y‖ + A‖G‖)` there if `Y_{0,1} + Y_{0,−1} = 0` on the center**, `G_gap`, **`tau_F`: the real `X′F` and `X̂ F̃` differ by `XA · dGF`** (`dGF`: `δE → δc → δW → δZ → δG`), `bound_prog_gen`, **`res_col`: `‖X′(e) F(x₀(e), e)‖ ≤ (m + τ̄ + ε̄)/c₀ + ε̄ + τ̄` on the whole box**; **`contr_box`: `‖1 − X dF‖ ≤ Z` on the whole box from `near_col`, `omega_col`, `zHigh` (`hF`) and `WideAt`** | `HasDerivAt`, `DifferentiableOn.comp`, `ContDiffAt.differentiableAt` | the values at the nodes (`hnode`, `hnodeW`, `hnodeR`: ball arithmetic); `hflds`; `WideAt`; `hXA`, `hXAd` | M, done (#1329) | high: the program's `Z` and `R` are theorems of its numbers |
| 90 | One box as one theorem about a finite list of numbers, and the join of two ([proof/A_all.md](A_all.md) §7; `nk_box.py`, `nk_box_join.py`, `nk_box_joins.csv`) | `BoxNumbers` (rationals and lists of rationals: the box, `N`, `d`, `ϱ`, `c₀`, `R, Z, C, r`, `ColNums`, `EllNums`, `FldNums`, the node rows `NodeRow`, `y1, w1, yk, wk, om, nX`), `BoxNumbers.Check ρ n` (every inequality between them), `NodeBd`/**`nodeNums_of_bd`** (`NodeNums` from a node's numbers: `s < 1`, `w1 ≤ s\|ω₀\|`, `K ≥ 1/(1−s)`, `qbRat ≤ q` at the end `bk ≥ ek + de` of the neighborhood), `CosCheck`/`cos_of_check` (`c₀ + dN 2⁻³⁰ ≤ cos(πd/2N)`), **`box_certificate`: from `n.Check ρ` and the named statements (`homegas … hcurv`), for every real `e ∈ [a, b]` the center `Σ cx_k T_k(s)` has exactly one zero in the ball of radius `r`, it is continuous in `e` and a real, smooth solution** (`BoxConcl`), `boxHypL_branch_smooth` (from `BoxHypL`), **`box_join`: two boxes `[a₁, b]`, `[b, b₂]` with `BoxConcl`, centers at `b` with `δ + r₁ ≤ r₂` or `δ + r₂ ≤ r₁`: one continuous `z` on `[a₁, b₂]`, the unique zero in each ball, real and smooth** | `Real.cos_bound`, `box_branch'`, `paste_Icc`, `ContinuousOn`, `UniqueZero.eq_of_subset_or` | the program's numbers (`nk_box_numbers{1,2}.json` hold some, see `review/leanbind_table.md` §3); the statements `hnodesB`, `hC`, `hnum`, `hnM`, `hXAcol`, `hflds`, `hfldsW`, `hnode*`, `hF`, `hW`, `hcurv` | L, done (#1329) | high: a reader sees what is trusted |
| 91 | The diagonal part of step 2: path independence by the Cauchy–Riemann equations, gluing across the line `Im = R`, and the boundary ODE ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), Theorem A, step 2) | `c = 1 + i`, `G` holomorphic on an open `V`, continuous and integrable on the line `Im = R`, and `Hd(ω) = ∫_y^R G(s + σc) c dσ + ∫_{s+R}^∞ G(σ + iR) dσ`, `s = Re ω − Im ω`, the integral of `G` along the note's path (the diagonal leg to the line, then to the right): at every `ω` whose ray to the line lies in `V`, `Hd` is complex differentiable with derivative `−G(ω)` (`diag_hasDerivAt`: derivative along `c` by the fundamental theorem, along `1` by differentiation under the integral and the fundamental theorem along the ray, `Hd_dir_c`, `Hd_dir_one`; `cd_of_partials`: a function with a continuous derivative `D` along `1` and `1 + i` near `ω₀` is complex differentiable there with derivative `D(ω₀)`, by the mean value theorem along two segments, no `HasFDerivAt`). `glue_horizontal`: a function continuous on an open set and holomorphic off a horizontal line is holomorphic (Goursat on the two closed halves of a rectangle). `boundary_ode`: if `f` is continuous on a closed slab, holomorphic with `f' = Φ` inside, `Φ` continuous on the slab, then `t ↦ f(t + iy₀)` on the lower boundary line has the derivative `Φ(t + iy₀)` (the identity on the lines `Im = y₀ + ε`, then `ε → 0` by continuity and dominated convergence) | `intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le`, `IsCompact.exists_cthickening_subset_open`, `Convex.norm_image_sub_le_of_norm_hasDerivWithin_le`, `integral_Ioi_sub_Ioi'`, Goursat (`integral_boundary_rect_eq_zero_of_differentiable_on_off_countable`) and Morera on a disc (`isConservativeOn_and_continuousOn_iff_isDifferentiableOn`, row 70's `bd_split`) | nothing | S, done (#1329) | high: step 2 near the cone |
| 92 | Step 2 of Theorem A on the whole of Ω₁ and Ω_c ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), step 2, "If x ≤ −2R and \|y\| ≤ \|x\|, then \|e\| ≤ C/d") | For `OmD R m l` (Ω₁ in the strip `−m ≤ Im ≤ l`: `Im ≥ R`, or `Re − Im ≤ −2R`, or `0 ≤ Im ≤ R` and `Re ≥ R`), `0 < R < l`, `0 ≤ m`, the operator `TopD u(ω) = −∫₀^∞ e^(−t) b(a(s(t)), u(s(t))) g(t) dt` along the note's path (`s(t) = ω + tc` for `t ≤ τ(ω)`, `τ = max(0, min(R − Im ω, −R − Re ω))`, then to the right; `g = c e^(−it)` for `t ≤ τ`, `e^(−iτ)` after, `\|g\| ≤ √2`) is a contraction of the ball `\|u\| ≤ 1/2` (`TopD_bound`, `TopD_lip`: `(17/64)√2`, `(15/64)√2`; continuity `TopD_continuous`, the phase jumps at `t = τ(ω)`); its fixed point `e` exists, is unique and is a limit of the Picard iterates (`diag_fixed`); it is holomorphic in the open core `OiD` (`TopD_holo`: on `UhorD` by differentiation under the integral, on `OcdD` as `−e^ω Hd` by row 91 (`TopD_eq_Hd`), across `Im = R` by `glue_horizontal`; `diag_main`), solves `e' = e + b(a, e)` there (`diag_ode`), is real on a horizontal line where the `a_i` are real and the path stays (`diag_real`), is the only continuous `e'` on `OmD`, `\|e'\| ≤ 1/2`, with that ODE in `OiD` (`diag_unique`: `ode_to_integral` on `UhorD`, the fundamental theorem along the ray and the line's value by continuity on `OcdD`, density of `OiD`), and satisfies `\|e(ω)\| ≤ 200/min(\|ω\|, D₀)` for `Re ω ≤ −2R`, `\|Im ω\| ≤ \|Re ω\|` when `\|a_i(s)\| ≤ 4/min(−Re s, D₀)` for `Re s ≤ −R` (`diag_decay`). Instances: Ω_c, by conjugation to `OmD R (Lπ) (Mπ)` with `ZcR = Zst` for `Re ≤ −R`, `Zlo` for `Re > −R` (`ZcR_continuousOn`, `ZcR_ai_bound`, `aC_*`, `cone_solution`), and Ω₁ itself with `Z1R = Zst` or `Zup` (`Z1R_ai_bound`, `f1_solution_data`); on `Wlo` the solution is `step2_lower`'s (`cone_agrees_lower`) | `ContractingWith.fixedPoint`, `TendstoLocallyUniformlyOn.differentiableOn`, `param_integral_differentiableOn` (row 81), `continuousAt_of_dominated`, `ode_to_integral` (row 81), row 80's `Wup_ai_bound`, `Wlo_ai_bound`, `ai_bound_st` | nothing (the identification of `f_c` with the center's solution of the plane system (1), the algebra of checks A1 to A3, is not in Lean) | S, done (#1329) | high |
| 93 | Step 3 of Theorem A without a hypothesis on `f_c` ([notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md), step 3: "The center's solution is analytic at the cone exactly if f_c(ω_t) is real") | For `M, L > 0`, `128 ≤ R ≤ L, M`, `X = Lπ + 4R`, `ω_t = −X + iLπ`: there is `E`, continuous on Ω_c, `\|E\| ≤ 1/2`, holomorphic in the open core, with `E' = E + b(a(ζ(ω)), E)` there (and on the top line, by `boundary_ode`), real on the bottom line `Im = −Mπ`, `\|E(ω)\| ≤ 200/min(\|ω\|, (M + L)π/2)` for `Re ω ≤ −2R`, `\|Im ω\| ≤ \|Re ω\|`, and the only such solution (`cone_solution`); for every `ρ ≤ coneRadius M L (X + 1)`, `E ∘ ω` on the upper half of `B(−κ, ρ)` is the restriction of a function holomorphic on `B(−κ, ρ)` exactly if `E(ω_t)` is real (`step3_closed`: real values spread along the top line from `ω_t` to the disc by `real_of_ode` in the variable `ω`, with the uniform Lipschitz constant `79/64` (`top_real_spread`), then `cone_smooth_iff` of row 72), and exactly if `E(ω_t) − f_1(ω_t)` is real for the solution `f_1` of `step2_upper`, which is real on the top line (`step3_difference`) | `real_of_ode`, `cone_smooth_iff` (rows 72), `cone_transport` (row 81), `bfun_lip` (row 60) | nothing on `E`; not in Lean: that `f_c = p h` with `h = −1 + e` and the analytic factor `p`, and "analytic in `ζ` means analytic in `w` and `x`" (Theorem 1, step 1) | S, done (#1329) | high |
| 94 | `grow` of the program: the norms of the fields at every `(Y′, ω′, e′)` in reach ([proof/A_all.md](A_all.md) §7 "The bound B on the ellipse", "Columns far out"; `nk_point.py:167` `grow`, `nk_box.py:86-91` `change`) | `Pair r σ α Δ f f′` (`f` has weighted size `α`, `f′ − f` at most `Δ`; `Pair.add/sub/mul/smul`: `\|Πa′ − Πa\| ≤ Π(α+Δ) − Πα`), `bd_exp_sub_one`; **`grow_pairs`**: if `Y, ω, e, E` move to `Y′, ω′, e′, E″` (`‖Y′−Y‖_w ≤ y1`, `\|e′−e\| ≤ de`, `\|m′ − m\| ≤ (k−1)\|m\|` for the multipliers of `B`, `‖E″−E‖_w ≤ d`), then `c, W, Z, G, P, Y₁, Z₁, R₁` at the new point are bounded by `growOut` (the program's formulas) and `Q = P + e₁uE(P−E)` moves by at most `maj(up) − maj(base)`; **`grow_step`, `grow_bounds`, `grow_real`**: the fixed point `E′` of `Φ′` (limit of the iterates from `E`) lies within `d` of `E` in the weight whenever `stepG d ≤ d` (the program's `step`, with its `1e-12` term), with every field; `bop_mult_near` (the difference form of the multipliers of `B` near a real `ω₀`, `k = 1/(1−s)`); `ball_bounds`, `res_bound` (`W, Z, P, E` on a ball and the residual of `E₁`: the numbers of `NodeBd`); **`nodeBd_of_numbers`, `nodeNums_of_node`** (the row of a node from the node's fields: `hnodesB` replaced by numbers), `nodeBd_fixed` (contraction and fixed point on the node's ball), `fieldContrE_node` (`FieldContrE` at a cell's center with the row's `q`) | `NormedSpace.expSeries_hasSum_exp`, `Complex.abs_re_le_norm`, `ContractingWith` | `hdE` (the bound of `(H′−H)Q(E)`, `change`), the values at the nodes (`NodeOK`) | L, done (#1329) | high: `NodeNums` is a statement about finitely many points |
| 95 | The real field and the column sums on the whole box ([proof/A_all.md](A_all.md) §7 "Columns far out"; `nk_box.py:93-109`, `nk_point.py:324`) | **`cell_norms`**: at `e′` in the cell of a node, every fixed point `E′` of `Φ_{e′}` has the program's `growOut` as bounds in the weights `ρ` and `ρx′`; **`cell_key`**: at every real `e = c + h x` of the box there is `E₀` with `FieldContrE` (constant the row's `q ≤ qq`), `ω` real and the norms of `grow`'s output of the node whose cell holds `e`; **`flds_of_nodes`** (`hflds`, `hfldsW`), **`hF_of_nodes`** (`hF`), `tauFields_of_norms`, `tauFieldsW_of_norms`; **`hXAcol_of_nodes`** (`hXAcol` at every real `e` from the weighted column sums at the nodes: `xa0·k + (Σ nX)·k·de + (Σ nX_k min(2,k²gap))·Af ≤ XA`), `norm_a_le_odd` (`\|a_p\| ≤ 1/√(1+ω_low²) + e` for odd `μ`), `norm_a_cell`, `colsum_move`, `xa_cell`; `center_move_Y`, `center_move_ω`, `bd_yR_chebPoly_sub` (the weighted move of a Chebyshev center, `min(2, k²\|s−s′\|)`) | `Polynomial.Chebyshev.T`, `Finset.sum_comm` | the values at the nodes, `hEball`, the weighted norms of the center | L, done (#1329) | high: `hflds`, `hfldsW`, `hF`, `hXAcol` are statements about every real `e` |
| 96 | The ellipse, `WideAt` and the capstone ([proof/A_all.md](A_all.md) §7 "The bound B on the ellipse"; `nk_box.py:117-125` `ellipse`) | **`cnums_ellipse`** (`hC`: `CNums` on `Ue ϱ c h` from the middle node's fields, the moves of the center over the ellipse, `‖H̃‖ ≤ gH`, `dE` and the arithmetic of the ball), **`ellipse_fields`**, **`hnum_ellipse`** (`hnum`: `c, W, G, Y₁, Z₁, R₁` bounded by `grow` with `H̃`; `‖B‖ ≤ kB/ρ`, `‖H̃‖ ≤ gH`, `‖A‖ ≤ A`, `‖Ȧ‖ ≤ Ad`, `‖Ḃ W‖ ≤ bW`, `‖Y‖ ≤ Yb`, `Y_{0,1}+Y_{0,−1} = 0`), **`norm_HopT_le`** (`‖H̃_e‖ ≤ (1+\|e\|)/(1 − (2N₀+1) max(0,−Re e))`), `norm_AopC_near`, **`norm_AderC_near`**, **`norm_Bder_le_C`** (`\|∂_ω a_p\| ≤ \|a_p\|/\|Re ω\|`), `norm_chebPolyC_sub_le` (`\|T_k(s′) − T_k(0)\| ≤ t_k + 1`), `chebPolyC_gauge`; **`hC_hnum_of_data`** (`hC`, `hnum` from `EllData`: the numbers of the ellipse), **`cell_sigma_at`**, **`hW_of_nodes`** (`WideAt` at every real `e`: the field of the cell and its norms in the weights `(ρ, σ_l)`, the column sums `wX` by `norm_XPoly_colY_le`, `aw`, `mv`, `wideNum ≤ Zwide`), **`box_certificate_nodes`**: `box_certificate` with `hnodesB`, `hflds`, `hfldsW`, `hF`, `hXAcol`, `hC`, `hnum`, `hW` replaced by numbers (`nodeBd_of_ok`) | `Complex.abs_re_le_norm`, `Real.sqrt` | `hdE`, `hEball`, `hcurv`, `hnode*`, `hnM`, the parity lemma (`Check.hXA1`) | L, done in part (#1329) | high |
| 97 | Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md), the lift: from the plane curve to a solution in x | for n > 1, N > n/2: fields b, c, p, m of x on (0, x_c), equal to the center's series on (0, x₁], that solve E1–E4 (`DSS.CssConstraint.Eqs`) and M = 0 (`Mc`) at every point, with c > x there and c − x → 0 at x_c (`exists_solution_to_cone`). The fields are, in w = c/x − 1, ψ = W p/β, β = a: q = 2a² (2w (1 − ψ) − ψ²)/(w (w + 2)), b = 1 + q/(n − 1), c = x (1 + w), p = a ψ/w, m = −a (2 − ψ)/(w + 2), with dw/dx = (1 + w)(q − 1)/x and dψ/dx = n (1 + w)(w − (1 + w) ψ)/(x w (w + 2)) (`lift_eqs`, `lift_M`: identities of rational functions in a, n; `hasDerivAt_lift`; `fld_dpx`: dψ/dx = the plane field times dw/dx). x(y) = x₁ exp (∫_y^{y₁} dη/(η (1 − q))): 1 − q ≥ 1 − 2a² (`hq_bounds`), x strictly decreasing in y, bounded, with a limit x_c at y → 1⁺ (`x_along_curve`), with a differentiable inverse (`inv_anti`); glued with the series at x₁ (`glue_solves`, `series_eq_formula`, `lift_core`) | `intervalIntegral.integral_hasDerivAt_left`, `AntitoneOn.tendsto_nhdsWithin_Ioo_right`, `strictAntiOn_of_deriv_neg`, `HasDerivAt.of_local_left_inverse`, `hasDerivWithinAt_Ici_of_tendsto_deriv` | the equations as the Einstein–scalar ones | M | medium |
| 98 | Theorem 1, the lift: C(N) = 0 gives a solution C^∞ at the cone, and the converse | for N > 1 not whole, N > n/2: if `Cc n N = 0`, the center's curve equals the slow curve ψ₀ = `ev (ser (echoA n N))` on (0, w₂) (`valid_zero`, from the two-sided bound of `deviation_pow` and r (w) → 0); then s = ψ₀/w is C^∞, q (w) = `qs a w (S w)` has q (0) = 2a² < 1, x̃ (w) = x_c exp (∫₀^w G), G = 1/((1 + w)(q − 1)), is C^∞ with x̃′ (0) ≠ 0 and equals x(1 + w) on (0, w₃) (`X_eq_Xt`), its inverse W̃ is C^∞ near x_c (`inverse_near`, `OpenPartialHomeomorph.contDiffAt_symm_deriv`), and the fields at (W̃ (x), ψ₀ (W̃ x)) solve E1–E4 and M = 0 for x ≠ x_c (`tilde_solvesAt_ne`) and at x_c by continuity (`solvesAt_limit`); they agree with the item-3 fields on the left of x_c; `solution_smooth_at_cone`: fields on (0, x_c + d), the center's series near 0, solving E1–E4 and M = 0 at every point, C^∞ on all of (0, x_c + d) (`solves_smooth` for (0, x_c): bootstrap through E1–E4), c (x_c) = x_c, c > x before and c < x after. Converse (`converse_smooth`): if p and c, on (x_c − ε, x_c), are restrictions of functions C^K at x_c (two-sided) for a whole K > N, then `Cc n N = 0`: w̃ = c̃/x − 1 is C^K with w̃′ (x_c) < 0 (`hq_bounds`), Ψ = (w̃ p̃/a)∘w̃⁻¹ is C^K at 0 and equals ψ_c, so z = ψ_c − ψ₀ is C^K at 0 and z/w^N → C(N); `flat_zero` (Taylor, Peano remainder) gives C(N) = 0. With `smooth_extension_of_Cc_zero` (C = 0 gives p̃, c̃ C^∞ at x_c extending p, c) this is `smooth_iff_Cc_zero`: C(N) = 0 exactly when p and c extend C^K at x_c for some whole K > N | `ContDiffAt.toOpenPartialHomeomorph`, `OpenPartialHomeomorph.contDiffAt_symm_deriv`, `contDiffOn_succ_iff_deriv_of_isOpen`, `taylor_isLittleO`, `IsOpen.exists_eq_add_of_deriv_eq` | analyticity (the fields are C^∞, not proved analytic); a one-sided (C^K from the left only) converse | L | large |
| 99 | Theorem 1 of notes/NEW_MATH.md in x | for 1 < n < 4, k₀ > 1, k₀ > 2/(4 − n): N_j in (k₀ + j, k₀ + j + 1), strictly increasing, unbounded, each with `ConeSolution n (N j)`: fields b, c, p, m on (0, x_c + d), equal to the center's series near 0, solving E1–E4 and M = 0 and C^∞ on all of (0, x_c + d), the cone c = x at x_c included (`theorem1_in_x`, from `echoFree_zeros_center` and `coneSolution_of_Cc_zero`) | row 87's `echoFree_zeros_center` | that E1–E4 and M = 0 are the Einstein–scalar equations; analytic in place of C^∞ | S | large |
| 100 | The bound `dE` of `(H′ − H) Q(E)` ([proof/A_all.md](A_all.md) §7 "The bound B on the ellipse"; `nk_box.py:86-91` `change`) | **`dE_bound`**: `E = H Q`, `H`, `H′` diagonal in the power (multipliers `h`, `h′`), `E_mid` with the row sums `row_j` of its powers `j ≤ N`, `‖E_mid − E‖ ≤ eps`, `Q(E_mid)` of mass `≤ out` above `N`, `‖Q(E_mid) − Q(E)‖ ≤ qe`, `\|h′_j/h_j − 1\| ≤ η_j ≤ η_max` for `j ≤ N`, `\|h′_j\| ≤ gH`: then `‖(H′ − H) Q‖ ≤ Σ_j η_j row_j + η_max eps + (1 + gH)(out + qe)` in any weight `v`; `hc_ratio` (`\|hc(e′, m)/hc(e, m) − 1\| ≤ m de/((1 − e)(1 + low (m − 1)))`), `qmov_bd` (`qe = maj(up) − maj(base)` from `grow_pairs`: the move of `Q` when `E` moves by `eps`), **`dE_node`**, **`dE_ell`** (the bound for `H_{e′}` and for `H̃_e` over the ellipse, in the weights `(ρ, σ)`, `(ρx′, 0)`), `dE_arith` (the program's `dE = (Σ η_j row_j)(1 + 1e-9) + (1 + gH)(1 + η_max)(out + 2 eps)` is at least the bound when `qmov ≤ 2 eps`); `NodeOK2`, `NodeSigOK2`, `EllData2` (`NodeOK`, `NodeSigOK`, `EllData` with `dE1`, `dEx`, `dEσ`, `dE` replaced by `DEnum`: `N`, `row`, `out`, `eps`, `η_max`), **`nodeOK_of_ok2`, `nodeSigOK_of_ok2`, `ellData_of_data2`** | `Finset.sum_comm`, `Finset.sum_eq_single` | `E_mid`, `row`, `out`, `eps` (values at one point: the stored midpoint of `E` and its enclosure), `qmov ≤ 2 eps` | M, done (#1329) | high: removes `dE1`, `dEx`, `dEσ`, `EllData.dE` |
| 101 | The parity condition `Check.hXA1` ([proof/A_all.md](A_all.md) §7 "Columns far out"; `nk_point.py:324`) | `CheckP` (`Check` without `hXA1 : 1 + ef ≤ XA`), `Podd`, `Ppi` (`(f, ω) ↦ ((f − σ f)/2, ω)`), `XhP = X̂ ∘ P`: differentiable, `‖X̂ P‖ ≤ ‖X̂‖`, equal to `X′` on `EOdd` (`XhP_real`); **`hXA_odd`, `hXAd_odd`**: `‖X̂ P (A f, 0)‖ ≤ XA ‖f‖` and `‖X̂ P (Ȧ f, 0)‖ ≤ XAd ‖f‖` for every `f` if `1/√(1 + wlow²) + e ≤ XA` and the weighted column sums of the block are `≤ XA` (the program's `Amax`); **`box_certificate2`**: `box_certificate` with `CheckP` and `hAf : 1/√(1 + wlow²) + ef ≤ XA` (the old lemmas run unchanged with `X̂ P`); `cell_keyP`, `flds_of_nodesP`, `hF_of_nodesP`, `hXAcol_of_nodesP`, `hC_hnum_of_numbersP`, `hC_hnum_of_dataP`, `cell_sigma_atP`, `hW_of_nodesP`, `nodeBd_of_okP` (the lemmas of NKHypGrow that take `n.Check ρ`, copied with `n.CheckP ρ`) | `ContinuousLinearMap.opNorm_comp_le` | `hAf` (arithmetic on `wlow`, `ef`, `XA`) | M, done (#1329) | high: `hXA1` is false for the stored numbers (the even harmonic `(0, 0)` has `\|a\| = 1 + e`) |
| 102 | The second derivative `C` ([proof/A_all.md](A_all.md) §7; `nk_point.py` `curvature`) | **`second_diff_cauchy`**: `f` differentiable on the closed ball of radius `r₂` about `x₀` and `‖f‖ ≤ M` there gives `‖Df(x)k − Df(x₀)k‖ ≤ M/ρ₁² ‖x − x₀‖ ‖k‖` for `‖x − x₀‖ ≤ r`, `ρ₁ = (r₂ − r)/2` (Cauchy in `t` and in `s` on circles of radius `ρ₁`, mean value inequality in `s`; no "differentiable is analytic" theorem); `norm_a_near_c`, **`hXA_odd_c`** (`‖X̂ P (A_e(ω′) f, 0)‖ ≤ XA/(1 − s)‖f‖` for complex `ω′` within `s\|ω\|`), `cell_norms1`, **`reach_at`** (at every real `e` and every `(Y′, ω′)` within `r₂ < R′` of the center: a fixed point `E′` with `FieldContr` and `‖G‖ ≤ Gn`), `Fmap_eq` (`F = lin − (K, 0)`), **`hcurv_of_nodes`** (`hcurv` from `r < r₂ < R′`, `r₂ < wlow` and `4 XA k Gn/(r₂ − r)² ≤ C`, `k = 1/(1 − r₂/wlow)`) | `Complex.norm_deriv_le_of_forall_mem_sphere_norm_le`, `Convex.norm_image_sub_le_of_norm_deriv_le`, `HasFDerivAt.comp_hasDerivAt` | the radius `r₂` and `harith` (arithmetic); the node rows at the reach `R′ ≥ r₂` | L, done (#1329) | high: removes `hcurv` |
| 103 | `hEball` and the capstone ([proof/A_all.md](A_all.md) §7; `nk_box.py:117-125` `ellipse`) | **`hEball_of_data2`**: from `EllData2` every fixed point of the real `Φ_e`, `e ∈ [a, b]`, lies in `closedBall E₁ ε₁`: the real `Φ_e` maps the ball into itself and is `q`-Lipschitz there (`lip_Phi`, `qb_le_qbT`: `qb ≤ qbT` for `gH ≥ 1`, `e ≤ b`), its residual is `< (1 − q) ε₁` with the real `dE` (`dE_node`, `gH = n.ell.gH`), and the fixed point of `Φ_e` is unique (`Phi_unique`); **`box_certificate_nodes2`**: `box_certificate_nodes` with `NodeOK2`, `NodeSigOK2`, `EllData2` for `NodeOK`, `NodeSigOK`, `EllData`, without `hEball`, `hcurv` and `Check.hXA1` | `Metric.closedBall`, `LipschitzOnWith` | the arguments in section 3 | M, done (#1329) | high |
| 104 | The statement of Theorem 1 of notes/NEW_MATH.md in one file (`lean/DSS/MainEchoFree.lean`) | with nothing but Mathlib: `EinsteinScalar n U a α φ`, the four equations of the spherically symmetric Einstein–scalar system Ric = dφ ⊗ dφ for ds² = −α² dt² + a² dr² + r² dΩ_n², n real, on an open set U inside t < 0 < r, written with `deriv` in one variable at a time (`hamiltonian` = G^t_t = T^t_t, `slicing` = G^r_r = T^r_r, `momentum` = R_tr = φ_t φ_r, `wave` = □φ = 0; C² and a, α > 0); `EchoFree δ a α φ xc d`: a, α functions of x = r/(−t), φ = δ log(−t) + F(x), C^∞ on 0 < x < xc + d, the light cone x = xc with α/a > x inside and α/a < x outside, the profiles of a, α, F `AnalyticAt` 0 with a = α = 1 there; `theorem1`: for 1 < n < 4 there are δ_j strictly increasing, 0 < δ_j < √n, and for each j a, α, φ, xc, d with `EchoFree (δ j) a α φ xc d` and `EinsteinScalar n (Region (xc + d)) a α φ`. Controls: flat space with φ = 0 solves the equations (`flat_einsteinScalar`) and is echo-free with drift 0 (`flat_echoFree`); flat space with a constant scalar is not echo-free with a nonzero drift (`flat_not_echoFree`); the flat metric with φ = r is not a solution on any nonempty open set (`planted_not_einsteinScalar`). `lean/review/ConstantsMain.lean`: every constant in the type of `theorem1` is from Lean, Mathlib or `MainEchoFree.lean` | `deriv`, `ContDiffOn`, `AnalyticAt`, `Real.log`, `Real.sqrt` | that the four equations are those of Einstein (checked with sympy in `review/check_leanmain.py` for n = 2, 3, 4 on the written-out metric and for a symbolic n with the warped-product Ricci tensor: every component of Ric − dφ dφ follows, and each equation is a component of G − T, R_tr or □φ); C^∞ and analytic only at the center, not along the whole of the region; the center r = 0 itself (the profiles are analytic at x = 0, the metric is not shown regular in r) | M | large |
| 105 | The chain rule from E1–E4 and M = 0 in x to the four equations in (t, r) (`lean/DSS/MainEchoFreeLemmas.lean`) | with a = √b(x), α = √b c, φ = δ log(−t) + F(x), x = r/(−t), k = −√(n/2), F′ = k (p + m)/x, k ((c − x) p − (c + x) m) = −δ x: the four equations hold at every (t, r) with 0 < r < X (−t) (`hamiltonian_eq`, `slicing_eq`, `momentum_eq`, `wave_eq`; the wave equation needs E1, E3, E4 only, M = 0 is used by the momentum equation alone); each is a rational identity (`alg_hamiltonian`, `alg_slicing`, `alg_momentum`, `alg_wave2`) after `dr_phi` (φ_r = k (p + m)/r) and `dt_phi` (φ_t = k c (p − m)/r). `good_of_cone`: from a `ConeSolution` (row 99) b > 0 (`pos_of_ode`: b′ = b h), c > 0 on a shorter cone, K = c (p − m)/x − (p + m) constant (`K_const`: K′ = 0 off the cone, K′ continuous), K = 2a from the series (`center_beta`), F by integration; `center_clause`: the profiles are analytic at 0 (`analyticAt_ev`, the primitive series `primS`) and agree with the fields near 0 | `HasDerivAt.comp`, `HasDerivAt.sqrt`, `Real.hasDerivAt_rpow_const`, `intervalIntegral.integral_hasDerivAt_right`, `IsOpen.exists_is_const_of_deriv_eq_zero`, `FormalMultilinearSeries.hasFPowerSeriesOnBall`, `contDiffOn_infty_iff_deriv_of_isOpen` | that E1–E4 are the field equations of the metric (the sympy check of row 104) | M | medium |
| 106 | The gluing of any finite list of boxes ([proof/A_all.md](A_all.md) §7, "The end."; row 53 for two boxes, row 54 for four) | end points `a 0 ≤ … ≤ a n`, the `Nums` of each box (`check`), the stored distance `δ i` of neighboring centers at the shared end (`Joined`), the enclosure of each box and the continuity of `F` in `e` at the zeros: by induction one continuous branch on `[a 0, a n]` that is the unique zero in the ball of each box, with connected image and `F e (z e) = 0`; the same for `BoxHypN` and polynomial centers: every zero is a real solution and `C^∞` (the list form of `certificate_poly_numbers_smooth`) | `ContinuousOn.union_of_isClosed`, `Nat.le_induction` | nothing | S, done (#1329) | high: one statement serves four, five or more boxes |
| 107 | The certificate for every real D ≥ 175: the fifth box ([proof/A_all.md](A_all.md) §7, "The fifth box"; [proof/A_all_box5_review.md](A_all_box5_review.md)) | box 5 is `e ∈ [1/198, 1/173]` (`D` from 200 down to 175), joined to box 4 at `e = 1/198` by the stored distance `4.12×10⁻²⁵` (`delta45_joined`: `δ + 6.02×10⁻¹³ ≤ 7.10×10⁻¹³`); `certificate5_poly_numbers_smooth` is `certificate_poly_numbers_smooth` with five boxes: a continuous `z` on `[0, 1/173]`, connected image, the unique zero in the ball of box 1 at `e = 0`, a real solution and `C^∞` in `(u, θ)` at every `e`; `certificate5_poly_numbers_smooth_D`: the same at `e = 1/(D − 2)` for every real `D ≥ 175`; controls: box 5 with box 4's radius does not join, a distance of `10⁻¹²` does not join, the range up to `1/174` leaves `D = 175` out | `decide +kernel` on `ℚ` | nothing | S, done (#1329) | high: the statement of the certificate for every D ≥ 175 |
| 108 | The numbers of box 5 ([proof/A_all.md](A_all.md) §7; `solver/inner_conv/data/nk_box5.json`, `nk_box_numbers5.json`, `nk_box_extra.json`) | `R, Z, C, r` rounded outward (`box5_check`: both inequalities of Lemma 2, `control_box5_*_not`); the `ω` list of box 5 (`omega5`), `floor5` (`\|Re ω\| ≥ 1 > r`), `omega_gap45` (`‖ω̄₄(1/198) − ω̄₅(1/198)‖ ≤ 1.4×10⁻²⁶`, data `1.383×10⁻²⁶`), `yBudget45_pos`; from the 61 node rows, as for box 4 (`NKBoxNumbers.lean`, made by `tools/gen_nk_box_numbers.py`): the join of both column kinds at Lean's `τ` (`b5_Z_val_le`: 0.962609 ≤ `box5.Z` 0.9627; `b5_R_val_le`: 1.1276×10⁻¹⁴ ≤ `box5.R` 1.14×10⁻¹⁴, so no raise as for boxes 2 and 4), `b5_Z_bound`, `b5_R_bound`, `b5_q_lt`, `b5_qb_le`, `b5_res_lt`, `b5_qb_box`, `b5_high_le`, `b5_wide_le`, `b5_Z_m_lt`, `b5_R_room` (`R` could be 80% larger and Lemma 2 would still close; also `b1_` to `b4_`), and `yDist45_le` (3.9813×10⁻²⁵ ≤ `yBudget45` 3.99×10⁻²⁵) | `decide +kernel` on `ℚ` | the node numbers are the stored run's, copied by `nk_box_numbers.py` (box 5's samples are Windows AMD64's, as box 4's: its norms differ from the stored ones by at most 5.2×10⁻¹⁵ at 33 of 61 nodes on x86 Linux, not yet bit-checked on Windows); `τ` at the radius `res/(1 − q)` is not proved in Lean, as for boxes 1 to 4; `yGap45` is a hypothesis of the theorem, as for the other joins | S, done (#1329) | medium: removes box 5 from the list of what is unchecked |
| 109 | The ODE part of "The exponent." (notes/CAUCHY_HORIZON.md §2): the forms of K and of the free part of m, the exponent ε, the mean of g | for `g`, `p` continuous and `T`-periodic, `ḡ = mean T g`: a positive solution of `K' = K (1 − g)` is `exp ((1 − ḡ) s) q`, `q` continuous, positive, periodic (`K_form`), between `c₁ exp ((1 − ḡ) s)` and `c₂ exp ((1 − ḡ) s)` (`K_bounds`); a solution of `μ' = (1 − g − n/2) μ` is `exp ((1 − n/2 − ḡ) s) r`, `r` periodic, without a zero if `μ ≢ 0` (`free_form`); with `ḡ < 1` and `ε = (n/2 − 1 + ḡ)/(1 − ḡ)`, `\|μ\| K^ε` lies between two positive constants (`exponent_bounded`), `ε` is the only exponent with that property, from bounds on `s ≥ 0` alone (`exponent_unique`), and `1 + ε = n/(2 (1 − ḡ))` (`one_add_eps`); `b` positive periodic with `b' = b (2 p² − g)` gives `ḡ` = the mean of `2 p²` (`mean_g_eq`), which is `≥ 0` (`mean_nonneg`) | `Function.Periodic.intervalIntegral_add_eq`, `is_const_of_deriv_eq_zero` | that the limit functions are periodic (the note's argument for K → ∞) | S, done (#1329) | medium: the exponent of the note's formula |
| 110 | The whole `m`, the sign of ε and the capstone (§2, §1 of the note) | `m' = (1 − g − n/2) m − (n/2) p` (the note's `m − g m − (n/2)(p + m)`, `note_form`) has exactly one periodic solution when `n/2 − 1 + ḡ ≠ 0` (`periodic_unique`), and the difference of two solutions is a free part (`diff_hom`, `m_decomp`); for `0 ≤ x < 1`, `n = D − 2`: `ε < 0 ↔ D < 4 − 2x`, `ε = 0 ↔ D = 4 − 2x`, `ε > −1/2` for `D > 3`, `ε ≥ 0` for `D ≥ 4`, `ε > 0` for `D > 4` or `x > 0` (`eps_neg_iff`, `eps_zero_iff`, `eps_gt_neg_half`, `eps_nonneg`, `eps_pos`), and `(K^(−ε))² / K` is integrable on `[0, ∞)` for `D > 3` (`slope_sq_integrable`); `horizon_exponent` puts them together for the limit system with `1 + ε = (D − 2)/(2 (1 − x))` | `integrableOn_exp_mul_Ioi` | that a free part is there (`m ≠ m_P`); the note reads it off the runs | S, done (#1329) | medium: D = 4 − 2x as the dividing line |
| 111 | The step from the limit system to the solution, as far as an ODE statement goes (§2 of the note) | `δ`, `δ₂` continuous and integrable on `[0, ∞)`, `K' = K (1 − g + δ₂)`, `K(0) > 0`, `μ' = (1 − g − n/2 + δ) μ`, `μ(0) ≠ 0` (right derivatives on `s ≥ 0`): `\|μ\| K^ε` lies between two positive constants on `s ≥ 0` (`perturbed_bounded`), `ε` is the only such exponent (`perturbed_unique`), and the same for `K' = K (1 − g)` (`perturbed_bounded_K`) | `constant_of_has_deriv_right_zero`, `intervalIntegral.abs_integral_le_integral_abs` | the rate at which the solution approaches the limit | S, done (#1329) | low: superseded by row 113 |
| 112 | The resonant case of the forced equation (notes/CAUCHY_HORIZON.md §2: the case ε = 0) | for `g`, `p` continuous and `T`-periodic, `n ≠ 0`, `n/2 − 1 + ḡ = 0` (`ε = 0`, `D = 4 − 2x`) and `E > 0` a solution of the free equation (it is `T`-periodic, `res_E_periodic`): `m' = (1 − g − n/2) m − (n/2) p` has a `T`-periodic solution if and only if `∫₀ᵀ p/E = 0` (`resonant_periodic_iff`); otherwise there is one `c ≠ 0` with `\|m(s) − c s E(s)\| ≤ C` for every solution (`resonant_linear`), `\|m\| → ∞` (`resonant_unbounded`) and `α ln K − C ≤ \|m\| ≤ β ln K + C` when `c₁ exp (κ s) ≤ K ≤ c₂ exp (κ s)` (`resonant_log`) | `Function.Periodic.intervalIntegral_add_eq`, `is_const_of_deriv_eq_zero` | the half-echo symmetry, which makes the integral 0 | S, done (#1329) | low: the case does not occur in the echoing solutions |
| 113 | The rate, and the whole `m` of the solution (§2) | on `s ≥ 0` with `γ`, `pP` periodic and `mean γ < 1`: the statement "`\|g − γ\| ≤ C/K` gives `g − γ` integrable" is FALSE without a growth bound (`γ = 0`, `g = 1`, `K = 1`); with `K ≥ c exp (a s)` (`a > 0`): `\|g − γ\| ≤ (C/c) exp (−a s)`, `g − γ` integrable on `[0, ∞)`, `\|∫₀ˢ (g − γ)\| ≤ C/(c a)` (`delta_bound`, `delta_integrable`, `delta_int_le`) and `K(0) exp (−(B + C/(c a))) exp ((1 − ḡ) s) ≤ K ≤ K(0) exp (B + C/(c a)) exp ((1 − ḡ) s)` (`rate_K_bounds`; `grow_of_g_le`: `g ≤ 1 − a` gives the growth); `E = exp (∫₀ˢ (1 − g − n/2))` has `E K^ε` between `K(0)^ε exp (∓\|1 + ε\| M)` (`E_K_bounds`); with `p − pP` also `≤ C/K` and `mP` a bounded solution of the limit equation, for `ε < 1`: `\|m − mP\| ≤ C K^(−ε)` (`w_bound_lt_one`) and `(m − mP)/E → A` with `\|(m − mP)/E − A\| ≤ (R/η) exp (−η s)`, `R`, `η` explicit (`w_limit`), and `A ≠ 0` gives `\|m − mP\| K^ε` between two positive constants for large `s`; for `ε < 0` (`3 < D < 4 − 2x`) `m/E → A` the same `A` (`m_limit_neg`) and `\|m\| → ∞` (`m_neg_diverges`); for `ε > 1`: `\|m − mP\| ≤ C max (K^(−1), K^(−ε))` (`w_bound_gt_one`), for `ε = 1`: `≤ C (1 + s) K^(−1)` (`w_bound_eq_one`) | `intervalIntegral.integral_mono_on`, `integrableOn_exp_mul_Ioi` | the rate C/K and the growth of K, both hypotheses | M, done (#1329) | medium: from the limit system to the solution |
| 114 | From the slope to the field: the distance, the exponent `1 + ε`, and the capstone (§1 and §2) | derived with sympy from `solver/cauchy/equations.py` (`review/derive_leanhorizon2.py`): along an ingoing ray `d ln r = −dτ/K`, `dφ = m d ln r = −(m/K) dτ`, `ds = (1 − 1/K) dτ`; `φ' = −h`, `h` integrable give `φ(τ) − φ∞ = ∫_τ^∞ h` (`ftc_tail`); `c₁ exp (a τ) ≤ K ≤ c₂ exp (a τ)`, `a > 0`: `c₁/(a c₂) · 1/K ≤ y ≤ c₂/(a c₁) · 1/K` for `y = ∫_τ^∞ 1/K` (`dist_bounds`, `dist_K_bounds`); `ε > −1` and `\|μ\| ≤ C K^(−ε)`: `\|∫_τ^∞ μ/K\| ≤ C' y^(1+ε)` (`field_upper`), and with `μ` of one sign and `\|μ\| ≥ c K^(−ε)` also `≥ c' y^(1+ε)` (`field_lower`); `horizon_field` chains `horizon_exponent` (mean of `g_per` = x), `rate_K_bounds`, `w_limit` and the two above: for `x < 1`, `2 < D`, `ε < 1`, `A ≠ 0` uniformly, the free part of the field along an ingoing ray is between `c' y^e` and `C' y^e`, `e = (D − 2)/(2 (1 − x)) = 1 + ε`, `ln r − ln r∞ = y` | `integral_Ioi_of_hasDerivAt_of_tendsto`, `integral_exp_mul_Ioi` | constants the same on every line, a free part that is not 0, ε ≥ 1 | M, done (#1329) | high: the exponent of the field itself |
| 115 | The antiperiodic solution of the forced equation, and the resonance under the symmetry (notes/CAUCHY_HORIZON.md §2) | `h > 0`, `g` continuous with `g (s + h) = g s`, `p` continuous with `p (s + h) = −p s`, `n` ANY real, `E = exp (∫₀ˢ (1 − g − n/2))`, `J = ∫₀ˢ −(n/2) p/E`: `m' = (1 − g − n/2) m − (n/2) p` has exactly one solution with `m (s + h) = −m s`, namely `m = E (c + J)`, `m 0 = −E_h J_h/(1 + E_h)`, and `\|m\| ≤ \|n\| P h exp (2 Ag h)` for all `s` when `\|p\| ≤ P`, `\|1 − g − n/2\| ≤ Ag` (`antiperiodic_solution`; no `ε` in the bound). For `n/2 − 1 + ḡ ≠ 0` it is the `2h`-periodic solution of `periodic_unique` (`anti_is_periodic_unique`). For `n ≠ 0` the converse holds: an antiperiodic solution forces `p (s + h) = −p s` (`anti_forces_p`). At `n/2 − 1 + ḡ = 0` (`D = 4 − 2x`): `E` is `h`-periodic (`res_E_period_h`), `∫₀^{2h} p/E = 0` (`res_int_zero`), a `2h`-periodic solution exists (`res_flip_periodic`, by `resonant_periodic_iff`) and every solution is bounded (`res_flip_bounded`): there is no logarithm, and `\|m_P\|` does not grow like `1/\|ε\|` | `Function.Periodic.intervalIntegral_add_eq`, `is_const_of_deriv_eq_zero` | nothing for the equation; the symmetry itself is a property of the solutions | S, done (#1329) | medium: no logarithm at D = 4 − 2x |
| 116 | The capstone with the symmetry (§1, §2) | `γ τ` `h`-periodic, `pP τ` `h`-antiperiodic, `T = 2h`: the hypotheses of `horizon_field` with `mP τ` the antiperiodic solution `mA h (D − 2) (γ τ) (pP τ)` and `Bm = \|D − 2\| P h exp (2 Ag h)` instead of the assumptions `hmP`, `hBm`, `hW₀`: for `2 < D`, `x < 1`, `ε < 1` (`D = 4 − 2x` included), `ln r − ln r∞ = ∫_τ^∞ 1/Kr` and `c' y^e ≤ \|ph − ph∞\| ≤ C' y^e`, `e = (D − 2)/(2 (1 − x))` (`horizon_field_flip`) | rows 114 and 115 | the same as row 114, without a hypothesis on the forced part | S, done (#1329) | high: the exponent of the field itself, D = 4 − 2x included |
| 117 | The constants uniform in `τ`, and an instance | `F (τ, s)` jointly continuous with `\|F\|` periodic in `τ` (`Θ`) and in `s` (`T`) is bounded (`uniform_bound_ps`); on `ℝ × [0, ∞)` it is bounded when `\|F\|` is periodic in `τ` and `\|F τ s\| ≤ M` for `s ≥ S`, all `τ`, a tail estimate uniform in `τ` (`uniform_bound`). A bound for each `τ` is not enough: `F = √\|s\| (\|s\| sin² τ) exp (−\|s\| sin² τ)` is continuous, `2π`-periodic in `τ` and bounded in `s ≥ 0` for each `τ`, but not on `ℝ × [0, ∞)` (`pointwise_bound_not_enough`). Hence from joint continuity and periodicity alone: `hB` (`Pf_uniform`), `P` and `Ag` that give `hBm` (`P_uniform`, `Ag_uniform`), `hW₀` (`W_uniform`); not `hgrow`, `hrate`, `hratep`, `hAlim`, `hA` (statements as `s → ∞`). `horizon_field_flip_uniform` is the capstone with those four constants not assumed. `capstone_instance`, `capstone_instance_uniform`: all hypotheses hold at once for `γ = pP = g = p = 0`, `b = 1`, `K = e^s`, `x = 0`, `m = e^{(1 − n/2) s}`, `A = 1`, the ray `ℓ = ln (1 + e^{−τ})`, for every `2 < D < 6`. `capstone_instance_forced`: the same with `pP = cos (π s)/2` (`h = 1`), `γ = g = x = 1/4`, `b = exp (sin (2π s)/(8π))`, `K = e^{3s/4}`, the ray `τ + ℓ = (4/3) ln (1 + e^{3τ/4})`, `mP = mA ≠ 0` (`forced_mP_ne_zero`), for every `2 < D < 5`; `D = 7/2 = 4 − 2x` is the resonance | `IsCompact.exists_bound_of_continuousOn` | the rate C/K and the growth of K, uniform in τ; an instance with a rate that is not 0 | M, done (#1329) | medium: the capstone is not vacuous |
| 118 | The scalar inequality behind the new `C` (proof/A_all.md §6, "Second derivative") | `sₖ ≥ 0`, `0 ≤ r < t`, `Σ sₖ tᵏ` summable: `Σ k(k−1) sₖ r^(k−2) ≤ 2 (S(t) − s₀ − t s₁)/(t − r)²`, `S(t) = Σ sₖ tᵏ` (`curv_scalar`, from `k(k−1) r^(k−2) (t−r)² ≤ 2 tᵏ`, `term_le`). With an upper bound `Sup ≥ S(t)`, lower bounds `s0 ≤ s₀`, `s1 ≤ s₁` and any `C ≥ 2 (Sup − s0 − t s1)/(t − r)²` the left side is `≤ C` (`curv_scalar_bound`, the program's arithmetic). The factor `2` is sharp: it cannot be `1` (`curv_scalar_factor_sharp`: `s = (0, 0, 1)`, `r = 0`, `t = 1`) | `Summable.of_nonneg_of_le`, `Summable.tsum_le_tsum` | `term_le`, the bound of one term | S, done (#1329) | high: the arithmetic of the program's `C` |
| 119 | From the `k`-linear maps to the derivative | `V`, `W` normed spaces over `ℂ`, `W` complete, `f (x₀ + h) = Σ pₖ(h, …, h)` for `‖h‖ < t`, `pₖ` a continuous `k`-linear map, **not assumed symmetric**, `‖pₖ‖ ≤ sₖ` **for the `k`-linear map** (`FormalMultilinearSeries`), `Σ sₖ tᵏ` summable: `‖Df(x)u − Df(x₀)u‖ ≤ (Σ k(k−1) sₖ r^(k−2)) ‖x − x₀‖ ‖u‖` for `‖x − x₀‖ ≤ r < t` (`second_diff_series`); with `C` as in row 118, `≤ C ‖x − x₀‖ ‖u‖` (`second_diff_C`); the same from `HasFPowerSeriesOnBall` of radius `t` (`second_diff_power_series`). `Df(x) = Σ diagDeriv (pₖ) (x − x₀)` on `‖x − x₀‖ < ρ < t` (`hasSum_fderiv_series`). **A bound on the homogeneous part along one direction is not enough** (`one_direction_not_enough`): on `ℓ¹` of dimension two `f(h) = h₀ h₁` has `\|f(h)\| ≤ ¼ ‖h‖²` (`s₂ = ¼`, `S″ = ½`) but `Df(e₀) e₁ − Df(0) e₁ = 1`; the polarization constant of `ℓ¹` at `k = 2` is `2` | `FormalMultilinearSeries`, `HasFPowerSeriesOnBall`, `hasFDerivAt_tsum_of_isPreconnected` | the derivative of a sum of `k`-linear maps on the diagonal, without symmetry; the two-point form is still missing | M, done (#1329) | high: replaces the Cauchy estimate of row 102 |
| 120 | The rules that give the `sₖ` | in a complete normed commutative algebra `A` over `ℂ` (`‖1‖ = 1` for powers and exp), `HasMaj f x₀ t s`: `f (x₀ + h) = Σ pₖ(h, …, h)` on `‖h‖ < t`, `‖pₖ‖ ≤ sₖ`. Sum has `s + s'` (`hasMaj_add`); a constant has `(‖c‖, 0, 0, …)` (`hasMaj_const`); `c • f` has `‖c‖ s` (`hasMaj_smul`); product has the Cauchy product `Σ_{i+j=k} sᵢ s'ⱼ` (`hasMaj_mul`; the product of a `i`-linear and a `j`-linear map is the `(i+j)`-linear map `mulTerm`); powers have `s^{*n}` (`hasMaj_pow`); a convergent sum `Σₙ fₙ` has `Σₙ s n k` when `Σₙ Σₖ s n k tᵏ` converges (`hasMaj_tsum`); `exp f`, with the constant part of `f` in `s₀`, has `(exp F)ₖ = Σₙ (s^{*n})ₖ/n!`, whose sum at `t` is `exp (Σ sₖ tᵏ)` (`hasMaj_exp`, `hasSum_expMaj`); the factor `1/(D₀ + c δ(x − x₀))`, `δ` a linear form of norm `≤ 1`, `‖c‖ ≤ ‖D₀‖ θ`, `θ t < 1`, has `‖D₀‖⁻¹ θᵏ`, whose sum is `‖D₀‖⁻¹/(1 − θ t)` (`hasMaj_inv_affine`; for `D₀ = a + iμω₀`, `c = iμ`, `θ = 1/ω₀` this is `1/(1 − t/ω₀)` times the norm of the factor); a scalar function in `A` keeps its majorant (`hasMaj_algebraMap`). `second_diff_maj`: `HasMaj` and row 118's arithmetic give `‖Df(x)u − Df(x₀)u‖ ≤ C ‖x − x₀‖ ‖u‖` | `ContinuousMultilinearMap.mkPiAlgebra`, `tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm`, `NormedSpace.expSeries_div_hasSum_exp` | the majorants of a product, a power, a convergent sum, exp and `1/(D₀ + c δ)` | M, done (#1329) | high: the rules `hmaj` of row 122 would be built from |
| 121 | The implicit relation of `grow` | `φᵢⱼ ∈ [0, ∞]`, `Φ(t, d) = Σᵢⱼ φᵢⱼ tⁱ dʲ`. If `Φ(t, D) ≤ D` (`grow`'s test `step(d) ≤ d`), then `E = Φ(X, E)` has a least power series solution `E` (coefficients in `[0, ∞]`; the limit of the iterates from `0`: `TE φ e = e`, and `e ≤ e'` for every `e'` with `TE φ e' ≤ e'`) with `Σ Eₖ tᵏ ≤ D` (`implicit_series`): it converges at `t` when `D < ∞`. The sum of the series `TE φ e` at `t` is `Φ(t, Σ eₖ tᵏ)` (`wE_TE`) | `ENNReal.tsum_mul_left`, `ENNReal.iSup_mul`, `ENNReal.tsum_eq_iSup_sum` | the least series solution; that the field `E` is bounded by it, and that `step` has the form `Φ`, are still missing | M, done (#1329) | medium: gives `grow`'s test its meaning |
| 122 | `hcurv` with the new constant | `hcurv_of_majorant`: the statement of `hcurv_of_nodes` (row 102) with `harith` replaced by `2 (Sup − s0 − r₂ s1)/(r₂ − r)² ≤ C` and `hXAcol`, `hAf` by `hmaj`: at every node (`\|s\| ≤ 1`), `gK (x₀ + h) = Σ pₖ(h, …, h)` for `‖h‖ < r₂`, `‖pₖ‖ ≤ sq k`, with `Σ sq k r₂ᵏ` summable, `≤ Sup`, `s0 ≤ sq 0`, `s1 ≤ sq 1`; `gK = X′K` of the node's field. The old theorem stays (it is the `--cut` form) | rows 102, 118 and 119 | `hmaj`, the majorant of `X′K` at the nodes, is still a hypothesis | S, done (#1329) | high: `hcurv` with the constant the program computes |
| 123 | The fixed point of the field map has the majorant of the least series solution | `V` normed, `A` a complete normed commutative algebra over `ℂ`, `F : V → A → A`. `FMaj F φ t`: for `a`, `b` with majorants `e' ≤ e` on `‖h‖ < t` (`HasMaj`, center 0) and `a − b` with `e − e'`, `h ↦ F h (a h)` has `TE φ e` and `h ↦ F h (a h) − F h (b h)` has `TE φ e − TE φ e'` (`TE φ e = Σ φᵢⱼ Xⁱ eʲ`, row 121). If `d h = F h (d h)` for `‖h‖ < t`, for each such `h` there are `ε`, `q < 1` with `F h` mapping `B(0, ε)` into itself, `q`-Lipschitz there, `‖d h‖ ≤ ε`, and `Φ(t, D) ≤ D`, then `d` has the majorant `supS (iterE φ)` (the least series solution of row 121) on `‖h‖ < t`, and `Σ eₖ tᵏ ≤ D` (`fixed_point_majorant`). Proof: the iterates `d₀ = 0`, `d_{m+1} h = F h (d_m h)` have `iterE φ m`, their differences `iterE φ (m+1) − iterE φ m`, which telescope, so `Σ_m (d_{m+1} − d_m)` has the `k`-linear parts Cauchy for each `k` (`hasMaj_tsum` over `m`); the sum is the limit of the iterates, which is `d` by the contraction (`D ≤ ε` is not needed: the iterates stay in the ball). `FMaj` is not empty (`fmaj_id`, `fmaj_const`); for the field it is `fmaj_field` (row 134). `norm_le_of_hasMaj`, `re_summable` | `LipschitzOnWith`, `ENNReal` sums | `FMaj` for the field: row 134 | M, done (#1329) | high: the least series solution bounds the field, not only its value at one radius |
| 124 | `grow`'s step is a series with coefficients `≥ 0` | `growStep n t d` is the `step(d)` of `nk_point.py` `grow` with `y1 = t`, `k = 1/(1 − t/w₀)`, `de = 0` (the numbers `Y, c, Z₀, E₀, r, e, w₀, τ = e/(1 − e), dE, gH, eta` are `≥ 0`, `GrowNums`). `stepPhi n` are the coefficients of `Σ φᵢⱼ tⁱ dʲ` in `PowerSeries (PowerSeries ℝ≥0∞)` (sum, product, the geometric series `k − 1 = (t/w₀) k`, the series of `exp(r d/2) − 1`; no subtraction: `maj(y, Z(d), E₀ + d) − base = Δp + τ r (E₀ (Δp + d) + d (p₀ + E₀ + Δp + d))`). For `t < w₀`: `Σ φᵢⱼ tⁱ dʲ = growStep n t d` (`grow_step_series`). `grow`'s test `step(d) ≤ d` is `Φ(t, d) ≤ d` of row 121 (`grow_test_hyp`), so the least solution has `Σ eₖ tᵏ ≤ d` (`grow_least_solution`). The evaluation `Σ φᵢⱼ tⁱ dʲ` is a ring homomorphism (`evHom`, `ev2`). `growStep_real`: `growStep` as `stepPoly` of real numbers | `PowerSeries` over `ℝ≥0∞` | `grow`'s rounding: exact numbers here | M, done (#1329) | high: ties the program's `step` to the series of row 121 |
| 125 | Rules for a continuous linear map, the zeroth coefficient, a linear function, a family of operators in the displacement | `hasMaj_clm`, `hasMaj_clm_self`; `hasMaj_tight0` (the zeroth coefficient may be `‖f x₀‖`); `hasMaj_linear`; `hasMaj_congr`; `hasMaj_opfam`: `Tₖ` with `‖Tₖ‖ ≤ ϑᵏ`, `T(z) = Σ zᵏ Tₖ` strongly, `δ` a linear form with `‖δ‖ ≤ 1`: `h ↦ T(δ h)(U h)` has `Σ_{i+j=k} ϑⁱ uⱼ` when `U` has `u` and `ϑ t < 1` | `ContinuousLinearMap.le_opNorm` | nothing | S, done (#1329) | a tool for rows 126 to 129 |
| 126 | `A(ω₀ + z)` and `B(ω₀ + z)` as families | `Tk`, `Tfam a ω₀ z = Σ zᵏ diag((−g)ᵏ)`, `g = iμ/(a + iμω₀)`, `‖g‖ ≤ 1/\|Re ω₀\|`; `coef_Tfam`: the multiplier `1/(1 + z g)`. `Aop_split`: `A_e(ω₀ + z) = A_e(ω₀) ∘ T(z)` (`a = 2j + 1`); `Bop_split`: `B(ω₀ + z) = T′(z) ∘ B(ω₀)` (`a = 2(j + 1)`, the multiplier on the output index, so that the zeroth coefficient of `Z` is `‖Z₀‖`). `hasMaj_Tfam` | `hasSum_geometric_of_norm_lt_one` | `B` bounded by `1/ρ` only for real `ω` | S, done (#1329) | keeps the program's exact zeroth coefficient of `Z` |
| 127 | The chain `c, W, Z, G, X′K` | with `S ρ` a `NormOneClass`: `hasMaj_cfun` (`c(E₀ + d) = c₀ exp(½ ∫ d)`: `cSer`), `hasMaj_yfun` (`ySer`), `hasMaj_zfun` (`zSer`: `Σ ϑⁱ` times `(n["Z"], w₁/ρ, w₂/ρ, …)`), `hasMaj_gfun` (`gSer`, zeroth coefficient `n["G"]`), `hasMaj_kfun` (`kSer = XA Σ ϑⁱ g`, `‖L ∘ A_e(ω₀)‖ ≤ XA`). Sums at `t`: `cSer_sum`, `ySer_sum`, `zSer_sum`, `gSer_sum`, `kSer_sum`; `curvSer_sum_le`: `Σ curvSer_k tᵏ ≤ XA k(t) G(t)` with `G = n["G"] + c z − n["c"] n["Z"]` of `grow` (`growG`); `curvSer_zero`: `curvSer 0 = XA n["G"]` | `PowerSeries` | nothing | M, done (#1329) | the program's chain from the field to `X′K` |
| 128 | The increment of the field has `eStar` | `BallContr` (hypothesis): `Φ(·; ω₀ + δ h, Y₀ + L h)` maps `B(E₀, ε)` into itself and is `q`-Lipschitz there, `q < 1`, for every `‖h‖ < t`. `fieldD_fix`: then `Efix` is the fixed point in the ball (`d = Φ(E₀ + d) − E₀`). `field_majorant`: with `FMaj (fieldF …) (stepPhi n) t` and `step(D) ≤ D`, `d` has `eStar n = supS (iterE (stepPhi n))` on `‖h‖ < t`, `Σ eStar_k tᵏ ≤ D` | nothing special | `BallContr`, the contraction on the node's ball, is a hypothesis | S, done (#1329) | the field's increment has the majorant that `grow` sums |
| 129 | `X′K` has the majorant `curvSer` | `hasMaj_gK` (center `x₀`, `ω` real, `ω ≠ 0`, `w₀ ≤ \|ω\|`, `t < w₀`): `y ↦ X̂(K(θ y), 0)` has `curvSer` on `‖h‖ < t`, whose sum at `t` is at most `XA k(t) G(t)` of `grow` and whose zeroth coefficient is `XA n["G"]` | nothing special | the norms at the centers are hypotheses | S, done (#1329) | high: the majorant that row 122 assumed |
| 130 | `hcurv` with `FMaj` as a hypothesis | `hcurv_of_nodes3`: `hcurv_of_majorant` (row 122) with `hmaj`, `sq`, `hsum`, `hS`, `h0` replaced by `hnode` (per node: `FMaj`, `BallContr`, the norms, `‖L ∘ A_e(ω)‖ ≤ XA`), `htest` (`grow`'s test), `Sup ≥ XA k(r₂) G(r₂)`, `s0 ≤ XA n["G"]`, `s1 ≤ curvSer … 1` | nothing special | `FMaj` for the field: row 134 | S, done (#1329) | `hcurv` without the hypothesis `hmaj` |
| 131 | A calculus of majorants of increments | `Blk t X M` (blocks): for `a`, `b` with majorants `e' ≤ e` (coefficients of real power series) and `a − b` with `e − e'`, `X h (a h) − X 0 0` has `M e` (the same for `b`, `e'`) and `X h (a h) − X h (b h)` has `M e − M e'`. Closure: `blk_const`, `blk_lin`, `blk_id`, `blk_add`, `blk_clm` (`‖L‖ ≤ c`: `c M`), `blk_mul` (`(MX e) ȳ + x̄ (MY e) + (MX e)(MY e)`, exact for the differences), `blk_op` (`T(δ h)`: `(1 + K) M + K x̄`, `K = Σ_{k ≥ 1} ϑᵏ Xᵏ`), `blk_exp` (`exp f − exp g` has `xmP S − xmP S'`, `xmP S = Σ_{n ≥ 1} Sⁿ/n!`: `hmP_exp_sub` from `hmP_pow_sub`, `hasMaj_tsum`), `hasMaj_drop0` | Cauchy products of summable families | nothing | L, done (#1329) | a tool for rows 132 and 134 |
| 132 | The field's equation as a block | `Ffun`: `H_e (P + e₁ u E (P − E))`, `E = E₀ + a`, `P = ½ (Y² + e u Z²)`, `Z = T′(δ h) B(ω₀)(c Y)`, `c = c₀ exp(½ ∫ a)`, `Y = Y₀ + L h`. `blk_Ffun`: `Ffun` is a block with `M E′ = stepPoly (C nY) (C nZ) (C nE) (C nc · C(1/ρ)) (C(ē ρ)) (C(τ̄ ρ)) (C gH) 0 (C ½) X E′ (kone ϑ) (xmP (C(ρ/2) E′))` (`ē ≥ e`, `τ̄ ≥ e₁ e`). `Phi_eq_Ffun`: `Φ(…) = Ffun` for `‖h‖ < t` | nothing special | nothing | M, done (#1329) | the field's equation in the form the calculus needs |
| 133 | `TE (stepPhi n)` is `stepPoly` of the atoms | `re_TE_eq`: for `E` with `Σ Eₖ tᵏ < ∞`, `t < w₀`, the coefficients of `TE (stepPhi n) E` are those of `stepPoly` of the atoms `X`, `E`, `kone`, `xmP` with the constant `dE + eta`. Proof: both are power series with coefficients `≥ 0` with the same value `growStep n s (Σ Eₖ sᵏ)` at every `s ∈ (0, t)` (`re_TE_sum`, `grow_step_series`; `sum_tgt`: the value at `s` is a ring homomorphism `sumHom` on the series that converge at `s`; `sum_xmP`, `sum_kone`), and a power series is determined by its values on `(0, t)` (`ps_unique`: the identity theorem for analytic functions) | `HasFPowerSeriesAt.eq_formalMultilinearSeries_of_eventually` | nothing | M, done (#1329) | identifies the coefficients without expanding the series by hand |
| 134 | **`FMaj` for the field** | `fmaj_field`: `FMaj (fieldF e ω₀ Y₀ E₀ δ L) (stepPhi n) t` from `t < w₀ ≤ \|ω₀\|`, `n.r = ρ`, `0 ≤ e ≤ n.e < 1`, `gH ≥ 1`, `‖Y₀‖ ≤ n.Y`, `‖c₀‖ ≤ n.c`, `‖Z₀‖ ≤ n.Z`, `‖E₀‖ ≤ n.E`, `E₀ = Φ(E₀)`. `norm_P0_le` | nothing special | nothing | M, done (#1329) | high: `grow` majorizes the field's equation itself |
| 135 | `hcurv` with `FMaj` proved | `hcurv_of_nodes4`: `hcurv_of_nodes3` with `FMaj` replaced by `gH = 1`, `g.r = ρ`, `e ≤ g.e` for the `e` of every node, `‖E₀‖ ≤ n["E"]`; `E₀ = Φ(E₀)` comes from `BallContr` (`fix_of_ballContr`) | nothing special | `BallContr` and the numbers of the program are named hypotheses | S, done (#1329) | high: `hcurv` from the numbers of the program |
| 136 | The slope of `grow`'s `G` | `slope_le`: `XA · slopeG ≤ curvSer … 1` (`slopeG` is `slope` of `nk_point.py`, `0` for `q ≥ 1`; `gH = 1`). `curvSer_one_ge` bounds `curvSer 1` from below by `e*₁`; `fix_one_ge`: `e₁ ≥ φ₁₀ + φ₀₁ e₁` for a fixed point; `stepPhi_10_eq`, `stepPhi_01_eq`: `φ₁₀ = gH f (Y + e r Z z)` and `φ₀₁ = gH q` of `slope` (the ring homomorphism `lowH` of the series to the dual numbers: the terms of degree `(0,0)`, `(1,0)`, `(0,1)`); `supS_iterE_fix`, `wE_supS_bound` | nothing special | nothing | M, done (#1329) | the program's `slope` bounds the first coefficient |
| 137 | The ball about the center's fixed point inside the node's ball | `A` normed, `Φ` `q`-Lipschitz on `B(E₁, ε₁)`, `‖Φ E₁ − E₁‖ ≤ r`, `‖E₀ − E₁‖ ≤ d₀`, `2 d₀ + r ≤ (1 − q) ε₁`: then `ε₁ − d₀ > 0`, `Φ` maps `B(E₀, ε₁ − d₀)` into itself and is `q`-Lipschitz there (`recenter`, `recenter_ball`: the `BallContr` form). A fixed point `E₀ ∈ B(E₁, ε₁)` has `‖E₀ − E₁‖ ≤ r/(1 − q)` (`fix_dist_le`) | `Metric.closedBall`, `LipschitzOnWith` | nothing | S, done (#1329) | the step from a node's ball to a ball about the center's fixed point |
| 138 | `BallContr` and the norms at the center from a node's data | `res_at_node`: `‖Φ_{e′}(E₁; Y, ω) − E₁‖ ≤ step(0)` (`stepG … 0`) for every `(e′, Y, ω)` in the node's reach. `node_at_center`: at every real `e` of the box, with `ω ≠ 0` the real `ω`-component of the center `(Y₀, ω)` and `t ≤ R′`, the node `i` whose cell holds `e` has the ball `B(E₁, ε₁)` of its row, mapped into itself by every `Φ(·; ω + δ h, Y₀ + L h)`, `‖h‖ < t`, `q`-Lipschitz there, with residual `≤ step(0)`; `E₀ = Efix ∈ B(E₁, ε₁)`, `‖E₀ − E₁‖ ≤ step(0)/(1 − q)`, and the norms below (`y1`, `w1` hold the `R′`-neighborhood of the center: `hy`, `hw`). `fields_at_center`: at every real `e = c + h x` of the box, `ω ≠ 0` the real `ω`-component of the center, `(Y₀, ω)` has `E₀ = Efix`, `BallContr e ω Y₀ E₀ (omegaL ρ) (yL ρ) t` for every `t ≤ R′`, and `‖Y₀‖ ≤ nY`, `‖c₀‖ ≤ cn`, `‖Z₀‖ ≤ Zn`, `‖G₀‖ ≤ Gn`, `‖E₀‖ ≤ nE` (the box's `n.fld`). Hypotheses: `NodeOK`, `hy`, `hw` (the reach `y1`, `w1` holds the `R′`-neighborhood of the center), and **`hrad`**: at each node `2 · step(0)/(1 − q) + step(0) ≤ (1 − q) ε₁`. `nodeBd_fixed` maps the node's ball `B(E₁, ε₁)` into itself for every `Φ_h`, `‖h‖ < t ≤ R′`, but `BallContr` asks for a ball about the center's `E₀`, so row 137 applies with `r = step(0)`, `d₀ = r/(1 − q)`; `NodeOK` has `step(0) < (1 − q) ε₁` only | nothing special | `hrad`, an inequality the program does not test; rows 141 to 145 do without it | M, done (#1329) | `BallContr` and the norms of row 135 from a node's data |
| 139 | `‖L ∘ A_e(ω)‖ ≤ XA` from the column sums | `hXA_of_nodes`: `hXAcol_of_nodesP` (column sums at the nodes `xa0`, the arithmetic `hnum` of `nk_box.py:97`, `hnM`) and `hXA_odd_c` with `s = 0`: `‖(kInj ρ (XhP …)).comp (Aop ρ 0 e ω)‖ ≤ XA` at every `e` of the box and every real `ω` with `wlow ≤ \|ω\|`, given `1/√(1 + wlow²) + e_f ≤ XA` | nothing special | the column sums at the nodes are named hypotheses | S, done (#1329) | the bound `XA` of row 135 |
| 140 | `hcurv` from the nodes' data | `hcurv_of_nodes5`: `hcurv_of_nodes4` with `hnode` replaced by `fields_at_center` and `hXA_of_nodes`. What is left, in the docstring: the certificate's data (`NodeOK`, `hy`, `hw`, `hynorm`, `hwnorm`, `homegas`), `hrad`, `grow`'s numbers (`g`, `Gn`, `t = r₂`, `htest`, `gH = 1`, `g.r = ρ`, `g.w = wlow`, `e ≤ g.e`, and `nY ≤ g.Y`, `cn ≤ g.c`, `Zn ≤ g.Z`, `Gn(box) ≤ Gn`, `nE ≤ g.E`), the column sums at the nodes (`xa0`, `hnodeXA`, `hnum`, `hnM`, `hAf`), and `Sup`, `s0`, `s1`, `harith` | nothing special | `hrad`; the certificate's and the program's numbers are named hypotheses | S, done (#1329) | `hcurv` from the nodes' data |
| 141 | `fixed_point_majorant` with the contraction on a ball about any point | `fixed_point_majorant_c`: as row 123, with `hcon` giving `c`, `ε`, `q < 1`, `F h` mapping `B(c, ε)` into itself, `q`-Lipschitz there, `‖c‖ ≤ ε` (0 in the ball), `‖d h − c‖ ≤ ε`. The iterates from `0` stay in the ball and converge to `d h`; the rest of the proof is that of row 123 | nothing special | nothing | S, done (#1329) | the program's own test is enough, with no extra inequality |
| 142 | `BallContrC` | `BallContrC e ω₀ Y₀ E₀ δ L t`: for every `‖h‖ < t` there are `E₁`, `ε > 0`, `q < 1` with `E₀ ∈ B(E₁, ε)` and `Φ(·; ω₀ + δ h, Y₀ + L h)` mapping `B(E₁, ε)` into itself, `q`-Lipschitz there. `fieldD_fix_c` (the ball about `E₁ − E₀` in the increments), `field_majorant_c` (as row 128), `fix_of_ballContrC` (`E₀ = Φ(E₀)`) | nothing special | nothing | S, done (#1329) | `BallContr` in the form that a node's data gives |
| 143 | `hcurv` with `BallContrC` | `hasMaj_gK_c`, `hcurv_of_nodes3_c`, `hcurv_of_nodes4_c`: rows 129, 130 and 135 with `BallContrC` in place of `BallContr` (copies with the names changed) | nothing special | nothing | S, done (#1329) | rows 129, 130 and 135 with that form |
| 144 | `BallContrC` and the norms at the center from a node's data, without `hrad` | `ballContrC_of_nodes`: `node_at_center` gives `BallContrC e ω Y₀ E₀ (omegaL ρ) (yL ρ) t` for every `t ≤ R′` (the node's ball about `E₁` contains `E₀`) and the norms `‖Y₀‖ ≤ nY`, `‖c₀‖ ≤ cn`, `‖Z₀‖ ≤ Zn`, `‖G₀‖ ≤ Gn`, `‖E₀‖ ≤ nE` | nothing special | nothing | S, done (#1329) | the node's data give the contraction and the norms |
| 145 | `hcurv` from the nodes' data and the program's numbers | `hcurv_of_nodes6`: `hcurv_of_nodes4_c` with `hnode` replaced by `ballContrC_of_nodes` and `hXA_of_nodes`. Hypotheses left: `NodeOK`, `hy`, `hw`, `hynorm`, `hwnorm`, `homegas`; `g`, `Gn`, `t = r₂`, `htest`, `g.gH = 1`, `g.r = ρ`, `g.w = wlow`, `e ≤ g.e`, `nY ≤ g.Y`, `cn ≤ g.c`, `Zn ≤ g.Z`, `Gn(box) ≤ Gn`, `nE ≤ g.E`; `xa0`, `hnodeXA`, `hnum`, `hnM`, `hAf`; `Sup`, `s0`, `s1`, `harith`. No `hrad` | nothing special | the certificate's and the program's numbers are named hypotheses | S, done (#1329) | high: `hcurv` from what the program computes and tests |
| 146 | The capstone with the program's own curvature bound | `box_certificate_nodes3` (`NKHypNodes3.lean`): `box_certificate_nodes2` with `hcurv` from `hcurv_of_nodes6` (rows 141 to 145) in place of `hcurv_of_nodes`: `C ≥ 2 (Sup − s0 − t s1)/(t − r)²` with `Sup ≥ XA k(t) G(t)`, `s0 ≤ XA Gn`, `s1 ≤ XA · slopeG`, `t = r₂` a `ℝ≥0` with `r < t < R′`, `t < g.w = wlow`, and `grow`'s test `growStep g t D ≤ D`. Hypotheses that overlapped are merged: `hok` stays `NodeOK2` (`nodeOK_of_ok2`); one `xa : ℕ → Idx → ℝ` with `hnodeXA` (nodes2's `xa0`, `hnodeXAW`, `xaW` go), `hnum` (`… ≤ n.ell.XA`) and `hnumAW` (`… ≤ aw \|ν\|`); `XA = n.ell.XA`; one `hAf`; `r₂ = t`, so `htr` and `hr₂w` are derived. The docstring lists every hypothesis left in three groups: data of the certificate, tests the program runs, arithmetic between numbers. [lean/review/leancap_table.md](../lean/review/leancap_table.md) gives, for each, the line of `nk_box.py` or `nk_point.py` and whether its number is stored | `Metric.closedBall`, `LipschitzOnWith` | the numbers of nodes, `R′`, `qmov ≤ 2 eps` (the program computes `q`), `y1 + R′` in the node rows; the program takes `C` per node, the Lean needs it at the box-wide norms (+2.18% on the 61 samples of box 5): a one-call change in `join` (table, finding 1) | M, done (#1329) | high: one theorem from the program's tests to the solution at every D of a box |
| 147 | `hcur` at one center, D = ∞ | `ballContrC_zero`: `BallContrC` at `e = 0` for any `ω₀, Y₀, E₀, δ, L, t` (`Φ₀` is constant, `q = 0`, the ball about `E₀` of radius `‖Y′²/2 − E₀‖ + 1`). `hcur_inf_of_majorant`: for `X : EOdd →L EOdd` with an extension `Xs` to `XP` (`hXe`), `ω` real, `r < t ≤ \|ω\|`, a majorant `sq` of `gKe ρ 0 Xs` about `x₀` on `‖h‖ < t` with `Σ sqₖ tᵏ ≤ Sup`, `s0 ≤ sq₀`, `s1 ≤ sq₁` and `2 (Sup − s0 − t s1)/(t − r)² ≤ C`: `‖X ∘L (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` on `B(x₀, r)` (the one-point copy of `hcurv_of_majorant`, row 122; `F` is differentiable on the ball by `hasFDerivAt_Fmap_zero`) | `fderiv`, `HasFDerivAt.comp` | nothing | S, done (#1329) | `hcur` of `certificate_inf_final` from a majorant |
| 148 | The D = ∞ certificate from the program's tests | `hcur_inf_of_tests`: `hcur_inf_of_majorant` with the majorant built by `hasMaj_gK_c` from `grow`'s numbers (`g`, `Gn`, `t`, `D`, `htest`, `gH = 1`, `g.r = ρ`, `t < g.w ≤ \|ω\|`, the norms of the center's fields `hY hc hZ hG hE`, `hXA : ‖X′A‖ ≤ XA`, `Sup`, `s0`, `s1 ≤ XA · slopeG`, `harith`), `BallContrC` by `ballContrC_zero` and `FMaj` of the field by `fmaj_field`. `certificate_point_tests` (any `m : Nums` with `m.check`) and `certificate_inf_tests` (`m = inf`): `certificate_inf_final` with `hcur` replaced by it: exactly one zero of `F 0` in `B(x₀, m.r)`. A finite D is not proved: the node theorems are stated for a `BoxNumbers` (`a < b`, `N ≥ 2`) and `node_at_center` finds the node by the cover of the cells; for one point the contraction of `Φ` on the ball for every `(Y, ω)` of the reach (`nodeBd_fixed` with `de = 0`) would have to be assembled by hand | `closedBall`, `ContinuousLinearMap` | `hXA`, the norms at the center and `hres`, `hcon` are named hypotheses (values at one point); finite D | S, done for D = ∞ (#1329) | high for the certificates of solutions 2 and 3 at D = ∞ |
| 149 | Row 123 from the ball about any point | `fixed_point_majorant_of_c`: the statement of `fixed_point_majorant` (row 123), proved from `fixed_point_majorant_c` (row 141) with `c = 0`; `NKMajorantFix.lean` is not touched | nothing special | nothing | S, done (#1329) | `fixed_point_majorant` is a corollary of the ball about any point |
| 150 | The shift theorem for growing modes: the Proposition and the error equations (`A_all_modes_shift.md` §1, items 1–2 of #1329) | `Curve.shift_lin`: in a commutative algebra with derivations `ds`, `D`, `[ds, D] = −σκ²D`, `ds φ = D²φ`, `κ = Dφ`, for `ds u = D²u` and `AEq u a`, the pair `(D²u + κa, Da + σκDu)` satisfies `Lin`. `Curve.err_ds`: the errors `E₁`, `E₂` of the converse obey `ds E₁ = −σκ²E₁ − Dκ E₂`, `ds E₂ = −σκ²E₂ − σDκ E₁`. `shift_lin_real`: the same for smooth functions of (s, t), with the derivations the partial derivatives | `Derivation`, `fderiv`, `ContDiff` | nothing | S, done (#1329) | the linear step that lets the modes of a solution be counted on a fixed background |
| 151 | The powers of the pair (item 3) | `Curve.shift_power`: for an algebra map `S` with `D S = ℓ S D`, `S φ = ε φ`, `S σ = σ`, `S u = ν u` and `ℓ S a = εν a`, the pair has `ℓ² S δφ = ν δφ` and `ℓ² S g = εν g` | nothing special | nothing | S, done (#1329) | the rate rises by 2 |
| 152 | One to one, onto and multiplicity of `u ↦ (Df + κa, Da + σκf)` over a frame (items 4–6) | `Frame.onto`, `fwd_exists`, `a_unique`, `inj`, `multiplicity`, `multiplicity_finrank`: for `ν ≠ 1` and the five conditions of `Z0` at `s = 0` (`L0_onto`, `L0_ker`, `D0_onto`, `D0_ker_u`, `D0_ker_a`), the map is a linear equivalence of the generalized eigenspaces of the shifts, so the two spaces have the same finite dimension. The Volterra step in `s` and the constants are the frame's fields `volterra` and `const_fixed` | `LinearEquiv`, `Module.finrank`, `Submodule` | nothing | M, done (#1329) | the theorem of the note, with the analysis at `s = 0` named as `Z0` |
| 153 | Row 152 on formal series in `z = s/t²` with coefficients in an algebra of functions of τ (item 5, first form) | `Series.volterra`: a 2×2 linear system `ds x = Mx + r` with series coefficients has exactly one series solution with given constant terms. `Series.Back.frame`: a background on `R⟦X⟧` gives a `Frame`. `z0_of`, `series_onto`, `series_inj`, `series_multiplicity`: row 152 with `Z0` from `ODE0` (the three conditions that are ordinary differential equations in τ), `ν ≠ 1`, `ν ≠ εℓ` | `PowerSeries`, `Derivation` | nothing | M, done (#1329) | convergence in `z` is not covered, and `ODE0` is a hypothesis |
| 154 | A base algebra for row 153 | `Series.smoothBase`: the smooth functions ℝ → ℂ of τ with `∂_τ`, the shift of τ by `h` and `e^{−τ}` form a `Base` with `ℓ = e^h` | `ContDiff`, `Complex.exp` | nothing | S, done (#1329) | shows the fields of `Base` can be met |
| 155 | First-order linear equations on smooth functions of τ (item 1 of the second piece) | `antideriv`: every smooth `g` has a smooth `x` with `x′ = g`. `ode1`: `y′ = c y + r` has a smooth solution for smooth `c`, `r` (variation of constants with `sexp g = exp ∘ g`). `ode_hom`: `y′ = g′ y` gives `y = A e^g`. `const_of_smoothD`: `z′ = 0` gives a constant | `integral_hasStrictDerivAt`, `contDiff_infty_iff_deriv`, `Complex.exp` | nothing | S, done (#1329) | the one analytic tool of the next row |
| 156 | The three conditions of `ODE0` on smooth functions (item 1) | `Back.ode0`: over `smoothBase h`, for `σ ≠ 0`, `ν ≠ e^h` and `ν ≠ ε e^h`, `L0_onto`, `L0_ker` and `D0_onto` hold. `D0_onto` is `ode1`'s integral (no exclusion); `L0_onto` is two variation-of-constants integrals in the coordinates `f ± a/s`, `s² = σ` (no exclusion); `L0_ker` is the exclusion `λ ≢ 1 (mod iω)` of the note, as `ν ≠ e^h` and `ν ≠ ε e^h`, from the kernel `ψ(A, B) = (½(A e^{−sφ₀} + B e^{sφ₀}), ½ s (A e^{−sφ₀} − B e^{sφ₀}))` on which the half-echo shift acts as `ψ(A, B) ↦ e^h ψ(A, B)` (ε = 1) or `e^h ψ(B, A)` (ε = −1) | `Complex.exp`, `cpow` | nothing | M, done (#1329) | `ODE0` is no longer a hypothesis for smooth functions; `σ ≠ 0` is an added hypothesis, and `ν ≠ e^h` is an exclusion beyond the note's `ν ≠ ε e^h` when ε = −1 |
| 157 | A smooth background and the theorems on it (item 2) | `smoothBack h p …`: the background with `φ = 0`, `a = e^{−τ} p` for a unit `p` of period `h`, `σ`, `ε = ±1`. `Back.smooth_onto`, `smooth_inj`, `smooth_multiplicity`, `smoothBack_multiplicity`: rows 152–153 on `smoothBase h` with no named hypothesis, for `σ ≠ 0`, `ν ≠ 1`, `ν ≠ e^h`, `ν ≠ ε e^h` | `PowerSeries`, `Derivation`, `LinearEquiv` | nothing | S, done (#1329) | `φ = 0` is trivial: `κ = 0`, so the pair equations decouple. Periodicity is carried by `Back.S_a` and `Back.S_φ`, so `Base` has no new field |
| 158 | A geometric bound on the series solution (item 3) | `Series.coeff_bound`: for a submultiplicative seminorm `N` and coefficients of `M` and `r` bounded by `A qⁱ`, constant terms bounded by `K ≥ 1` and `N(e⁻²) ≤ c₀`, every coefficient of the solution of `ds x = M x + r` is at most `K Qⁿ`, `Q = max 1 (max q (3 c₀ A))`. `summable_radius`: `Σ N(xₙ) rⁿ ≤ K/(1 − Q r)` for `Q r < 1`. `supN a b`: the sup over `[a, b]`, a seminorm on `smoothFns`; `smooth_coeff_bound` is `coeff_bound` over it | `Seminorm`, `ContinuousMap`, `summable_geometric_of_lt_one` | nothing | M, done (#1329) | the convergence is absolute in `N` only: `smoothFns` is not complete, so no sum is formed |
| 159 | A background is fixed by its data at `s = 0` (item 1 of the third piece) | `Back.exists_of_data`: over any `Base K R` with `K` a field of characteristic 0, for `ε² = 1`, `φ₀`, `a₀ ∈ R` with `a₀` a unit, `T φ₀ = ε φ₀` and `ℓ T a₀ = a₀`, there is a `Back B` with `σ`, `ε` as given and `φ = φ₀`, `a = a₀` at `z⁰`. `Back.unique_of_data`: two `Back B` with equal `σ`, `ε`, `φ₀`, `a₀` are equal. `existsUnique_of_data`: both. The recursion is `φ_{n+1} = e⁻²/(n+1) · [a ∂(a ∂φ)]_n` and `a_{n+1} = e⁻²/(n+1) · [−σ (a ∂φ)² a]_n` with `∂ = ∂_τ − 2z ∂_z`, solved by strong induction (`Seq`, `Seq_unique`); every coefficient has the period because `(ε Sφ, ℓ Sa)` solves the same equations with the same data | `PowerSeries`, `Derivation` | nothing | S, done (#1329) | the free choice of `c` at `s = 0` is `a₀ = e^{−τ} p`, `p` a unit of period `h`. The frame of row 153 is unchanged |
| 160 | The series theorem for a background with `φ ≠ 0` (item 1) | `dataBack h σ ε hε φ₀ hφ p hp hT` over `smoothBase h`; `smooth_existsUnique`, `dataBack_unique`, `dataBack_multiplicity`: onto, one to one and the multiplicity of rows 152–153 for it, with `σ ≠ 0`, `ν ≠ 1`, `ν ≠ e^h`, `ν ≠ ε e^h` (they come from row 157's `Back.smooth_onto`, `smooth_inj`, `smooth_multiplicity`, valid for every `Back (smoothBase h)`). `cosBack T hT σ`: `φ₀ = cos(2πτ/T)`, `h = T/2`, `ε = −1`, `a₀ = e^{−τ}`; `cosBack_φ_ne` (`φ ≠ 0`), `cosBack_onto`, `cosBack_inj`, `cosBack_multiplicity`, with `T ≠ 0`, `σ ≠ 0`, `ν ∉ {1, e^{T/2}, −e^{T/2}}` as the only hypotheses | `ContDiff`, `Real.cos`, `Complex.exp` | nothing | S, done (#1329) | the series may diverge (the data at `s = 0` of a real solution are special) and regularity at the center is not used: the result is about the formal linear problem |
| 161 | A numerical check of the recursion of row 159 (item 1) | `check_leanshift.py back`: for `φ₀ = cos τ`, `a₀ = e^{−τ}`, `h = π`, `ε = −1` the recursion solves `φ_s = D² φ` and `a_s = −σ (a ∂φ)² a` through order `z²`, and `T φₙ = −φₙ`, `ℓ T aₙ = aₙ` through order `z³`; Laurent polynomials in `e^{iτ}`, `e^{−τ}`, exact | sympy | nothing | S, done (#1329) | `--mutate=eps`, `--mutate=weight` and `--mutate=sign` exit 1. A check of the arithmetic of the recursion, not of the Lean proof |
| 162 | The remainders of the finite-`D` identities, from the sympy source (item 2 of the fourth piece) | `ModeShiftReactR.lean` (written by `lean/review/gen_react.py` from `solver/newmath/mode_reaction_R.txt`, never by hand): `R1` (54 terms) and `R2` (62 terms, over `2e − 2`), the remainders `R1`, `R2` of rows 163, with `R1_add`, `R1_smul`, `R1_zero`, `R2_add`, `R2_smul`, `R2_zero`: both are linear in the jets of `(u, a)`. `review/gen_react.py --src=../solver/newmath/mode_reaction_R.txt --check` (in `lean/`) reads the Lean text back through sympy, compares it with the source's `R1`, `R2` and the file on disk with the regeneration | `Field`, `ring` | nothing | S, done (#1329) | the source file holds `e·R`; the generator divides each term by `e`. The terms are as sympy wrote them, so `R1` and `R2` are as right as that file |
| 163 | **The identity at finite `D`** (items 1–2): `ρ1 = D² τ + e R1` and `ρ2 = −κ D τ / (2 (1 − e)) + e R2` | `Bg.rho1_eq`, `Bg.rho2_eq` for `p = D² u + κ a`, `g = D a + h κ D u`, `AEq` (`a_s = h (κ² a + κ D f − f D κ)`), over a field `K` of characteristic 0 with `e ≠ 0`, `s ≠ 0`, `1 − e ≠ 0`. A background `Bg R K` has `ds`, `D`, `φ`, `e`, `e₁`, `h`, `s`, `E` and the named hypotheses `wave`, `metric`, `mom` (`D E = κ ζ (1 − e + 2 e s E)`), `comm` (`[∂_s, D] = −E D`), `two` (`2h = 1`), `e1_def`, and `ds`, `D` of `e`, `e₁`, `h`, `s` constant. `ds_ζ`, `ds_E`: `ζ_s`, `E_s` solved from `wave`, `metric` (they divide by `e s`, `1 − e`); `h_eq`, `e1_eq`. Both identities are one `simp` and one `field_simp; ring`: the build of the module takes 28 s, with no raised limit | `Derivation`, `field_simp`, `ring` | rows 150, 162 | S, done (#1329) | over a field, not a ring (the proof divides by `e`, `s`, `1 − e` and 2). That every mode comes from some `u` at finite `e` is not proved, and no background is exhibited. The two jets `D (ds u)`, `D (D (ds u))`, `D (D (D (ds u)))` of `w = ds u` stay free atoms |
| 164 | **The case `e = 0`** and the link to piece 1 (item 3) | over a commutative ring: `rho1_zero` (`ρ1 = D² τ`), `rho2_zero` (`ρ2 = −h κ D τ`), `heat0`, `e1_zero`, `E_zero` (`E = h κ²`); `toCurve`: `Bg` with `e = 0` is `Curve` with `σ = h`; `toCurve_AEq`, `lin_iff` (`Lin p g ↔ ρ1 p g = 0 ∧ ρ2 p g = 0`), `shift_lin_zero` (the linearized equations of `shift_lin` from `τ u = 0`, by the identities); `R1_jets_add`, `R1_jets_smul`, `R2_jets_add`, `R2_jets_smul`: `R1`, `R2` are additive and linear in constants in `(u, a)` | `Derivation` | rows 150, 163 | S, done (#1329) | at `e = 0` the remainder `e R` is absent; `R1`, `R2` stay linear in `u` and `a`, and `ρ` is the composite of `D` and `τ`, so a solution of `τ u = 0` gives a solution of `Lin` only together with `AEq` (row 150) |
| 165 | The generator's checks (item 2) | `review/gen_react.py --src=../solver/newmath/mode_reaction_R.txt --check` (in `lean/`) (`--mutate=coef\|drop\|sign` exit 1): the Lean text, read back through sympy, equals the source's `R1`, `R2`, both are linear in `(f, w, a)`, and the file equals the regeneration | sympy | nothing | checked symbolically (#1329) | the source and the Lean text share sympy's reading of the file; the Lean proofs of rows 163–164 do not use sympy |
| 166 | The triangular solve over formal series (item 3 of the fifth piece) | `ModeShiftTri.lean`: `Tri.sol`, `sol_eq`, `tri_unique`, `tri_order`, `tri_exists`: a linear `Φ` on `R⟦X⟧` with `coeff n (Φ u) = Δ n (coeff n u)` when `u` vanishes below `n`, `Δ n` injective on `U` and onto `W`, is a bijection of the series with coefficients in `U` onto those in `W`, order preserving; `u` is built by recursion on `n` | `Classical.choose` | nothing | S, done (#1329) | formal series only: no convergence |
| 167 | The frame `FBack` and the `a` of a series `u` with `a(0) = 0` | `ModeShiftSurj.lean`: `FBack` (a `Bg` over `R⟦X⟧` with `ds = e² ∂_X`, `D = a (∂_τ − 2 X ∂_X)`, `a` a unit, `ℓ S a = a`, `S φ = ε φ`, `ε² = 1`); `a_exists`, `aeq_unique`, `aOf`, `aMap` (linear), `aMap_spec`, `a_vz` (`u = O(s^n)` gives `a = O(s^(n+1))`); `Sκ_fb`, `Sκ_D_fb`, `S_D_fb`, `S_DDu`, `S_h`, `aMap_S`, `Phi`, **`Phi_S`**: `Φ u = D²u + κ a(u)` and `Φ (S u) = ℓ² S (Φ u)`; `Phi_tri`: the coefficient `n` of `Φ u` for `u = O(s^n)` is `ξ_n² u_n`, `ξ_n w = a₀ (∂_τ w − 2 n w)` | `Derivation`, `PowerSeries` | row 166 | S, done (#1329) | the relations of `Bg` and `ℓ S a = a` are hypotheses of `FBack`; the note's `a` (`D a = −σ κ f` at `s = 0`) is another gauge |
| 168 | **Every `p` comes from exactly one `u`** (the gap section 5 of the note named) | `ModeShiftSurj2.lean`, `ModeShiftSurj3.lean`: `ker_T` (`d w = m w ⇒ T w = ℓ^m w`), `ξ_T`, `ξ_onto` (from `∂_τ` onto `R`), `ker_bij`, `stage1` (`ν ≠ ℓ^(2n)`), `stage2` (`ν ≠ ℓ^(2n+1)`), `Delta_surj`, `Delta_inj`; `Phi_mem`, **`Phi_exists`**, **`Phi_unique`**, `Phi_order`: for `ν` with `ν ≠ ℓ^(2n)` and `ν ≠ ℓ^(2n+1)` for all `n`, `Φ` is a bijection of the series with coefficients in `ker (T − ν)^k` onto those in `ker (ℓ² T − ν)^k`, at every finite `e` | `LinearMap.ker`, `gen_bij` | rows 152, 166, 167 | M, done (#1329) | the condition is `ν ∉ {ℓ^m}`, not `ν ≠ 1`; only `∂_τ` onto is assumed of `R`; formal series |
| 169 | `g` from `p`, and the one to one statement | `ModeShiftSurj4.lean`, `ModeShiftSurj5.lean`: `ρ2_split`, `Pg`, `coeff_Pg` (`e² (n+1)(1 + 2 e₁ (n+1)) g'_n` on the diagonal), **`g_exists`**, **`g_unique`** (`g(0) = 0`, hypothesis `Diag`: `1 + 2 e₁ (n+1) ≠ 0`, true for `D > 2`); `gOf`, `Psi`, **`mode_of_u`**, **`u_of_mode`**: `u ↦ (Φ u, gOf (Φ u))` is a bijection of the `u` in `ker (T − ν)^k` with `Ψ u = 0` onto the modes `(p, g)`, `g(0) = 0`, `ρ1 = ρ2 = 0`, `p` in `ker (ℓ² T − ν)^k`, where `Ψ u = ρ1 (Φ u, gOf (Φ u))` | `PowerSeries` | rows 163, 168 | M, done (#1329) | the equation on `u` is `Ψ u = 0`, not `ρ1 = 0` with the naive `g`: with `a(0) = 0` the naive `g = D a + h κ D u` has `g(0) = h κ₀ f₀ ≠ 0`; no class of `g` under the shift is stated |
| 170 | The hypotheses hold on a background | `ModeShiftSurj6.lean`: `smoothFBack h : FBack (smoothBase h)` (`e = 1/2`, `e₁ = 1`, `φ = 0`, `a = e^{−τ}`, `E = 0`), `ds_sEl`, `Tz_sEl`, `einv_sq`, `d_einv`, `two_half`, `smoothF_diag`, `smoothF_nu` (`ℓ^m ≠ −1`), **`smooth_u_of_mode`**: row 169's theorem with `∂_τ` onto (`antideriv`), `Diag` and `ν = −1` proved | `Complex.exp`, `deriv` | rows 169, 158 | S, done (#1329) | `φ = 0`: no matter, `Φ = D²`, `a = 0`; the hypotheses are consistent, the theorem is not shown nonvacuous for `κ ≠ 0` |
| 171 | A numerical check of rows 167–168 at `e = 0` | `check_leanshift.py surj`: on the cos background of row 161 (Laurent polynomials, exact), a planted `u*` gives `p = Φ u*` with `a(0) = 0`; the level by level inversion of `ξ_n²` recovers `u*` from `p` at levels 0–2; the lowest coefficient of `Φ(z^n w)` is `ξ_n(ξ_n w)`; `Φ(T u) = ℓ² T Φ(u)` | sympy | nothing | numerical evidence (#1329) | `--mutate=xi\|nokappa\|gauge\|kernel\|equiv` exit 1. `e = 0` only: no finite-`e` background in series is stored; shares the background code of `back` |
| 172 | The momentum defect obeys a regular singular equation | `ModeShiftBgM.lean`: **`theta_mom`**: from wave, metric, the commutator, `ds s = 1`, `D s = 0`, `2h = 1`, `(1 − e) e₁ = e`, the defect `M = D E − κ ζ (1 − e + 2 e s E)` obeys `e₁ 2 e s ∂_s M = e₁ (−(1 + e) + 2 e (e s² ζ² − 3 s E + h s κ²)) M` | `Derivation`, a certificate from a Gröbner reduction (`bg/cert2.py`) | nothing | M, done (#1329) | no field hypothesis: a commutative ring; `mom` is a consequence of the other three relations once `e₁`, `1 + e + 2 e n` are units |
| 173 | A map that raises agreement by one has one fixed point | `ModeShiftBgFix.lean`: `Cg`, `cg_add`, `cg_sub`, `cg_mul`, `cg_ds`, `cg_Tz`, `cg_sEl`, `cg_sc`, `cg_sh`, `cg_trans`, `cg_coeff`, **`fix_existsUnique`** (triples of series, agreement to `X^n`) | `PowerSeries`, `X_pow_dvd_iff` | nothing | S, done (#1329) | no convergence, no norm: agreement is divisibility by `X^n` |
| 174 | The three background equations from `φ₀`, `a₀`, level by level | `ModeShiftBg.lean`: `Phi`, **`phi_contr`**, `coeff_sEl_ds`, **`phi_fix_iff`** (fixed points of `Phi` are the solutions of wave, `∂_s a = −E a`, metric with the data `φ₀`, `a₀`; hypotheses `1 + e + 2 e n ≠ 0`, `1 + 2 e₁ (n + 1) ≠ 0`); `ModeShiftBg2.lean`: `T_einv`, `Sr_sEl`, **`exists_unique_Eqs`**, **`Eqs_equiv`** (`(ε Sφ, ℓ Sa, ℓ² SE)` solves them with the same data, so by uniqueness `S φ = ε φ`, `ℓ S a = a`) | `PowerSeries` | rows 173, 172 | M, done (#1329) | only `φ₀`, `a₀` are free; `e ≠ 0`; `a₀` a unit is used by row 175 |
| 175 | An `FBack` from the data | `ModeShiftBg3.lean`: `mom_zero` (strong induction on the coefficients), **`exists_FBack`**: for `T φ₀ = ε φ₀` (`ε² = 1`), `ℓ T a₀ = a₀`, `a₀` a unit, `(1 − e) e₁ = e`, `2 h = 1`, `e₁ ≠ 0`, `1 + e + 2 e n ≠ 0`, `1 + 2 e₁ (n + 1) ≠ 0`: an `FBack B` with these constants and these coefficients at `s = 0` | `PowerSeries.isUnit_iff_constantCoeff` | rows 172, 174 | M, done (#1329) | the `Bg` relations are the field equations as `mode_reaction_check.py` writes them, not derived in Lean |
| 176 | A `κ ≠ 0` example at `e = 1/2` | `ModeShiftBg4.lean`: `cosBg`, `T_cos`, `d_cos`, **`cos_FBack`** (`φ₀ = cos τ`, `a₀ = e^{−τ}`, `T` the shift by `π`, `ε = −1`, `e = 1/2`, `e₁ = 1`; `κ ≠ 0` at `τ = π/2`), **`cos_u_of_mode`**: the theorem of row 169 on it, for `ν = −1` | `Complex.cos`, `deriv` | rows 169, 170, 175 | S, done (#1329) | smooth functions of `τ`; row 170 was for `φ = 0`; the example solves the background's equations as a series; nothing says it is regular at the center |
| 177 | A numerical check of rows 174–176 | `check_leanshift.py bg`: exact Laurent polynomials in `e^{iτ}`, `e^{−τ}`: the recursion at `e = 1/2` on the cos data solves wave, `∂_s a = −E a`, metric and the not imposed momentum relation at orders 0–2; `T φ_n = −φ_n`, `ℓ T a_n = a_n`; `κ(0) ≠ 0` | sympy | nothing | numerical evidence (#1329) | `--mutate=bgsE\|bgdiag\|bgmom\|bgeps` exit 1. One `e`; shares the series code of `back` |
| 178 | The convolution lemma and a quadratic majorant | `ModeShiftConvMaj.lean`: `sum_inv_sq`, `sum_inv_pow`, `split_term`, **`conv_bound`**, **`conv_class`** (`Σ_{i+k=n} (i+1)^(−a) (k+1)^(−b) ≤ 32 (n+1)^(−min a b)` for `a`, `b` in `{2, 3}`), **`quad_class`** (`u ≥ 0`, `u₀ = 0`, `u₁ ≤ x/4`, `u_n ≤ Σ u_i u_k`, `K ≥ 32 x` give `u_n ≤ x K^(n−1) (n+1)^(−2)`) | `Finset.Nat.antidiagonal`, `Real` | nothing | S, done (#1329) | the scalar inequality at the center of the closure in A_series_convergence.md section 4; the five coupled sequences, the Cauchy estimates and the sums are not formalized |
| 179 | A numerical check of the convergence of the series at finite `D` | `check_series_convergence.py`: exact Laurent polynomials in python-flint balls (256 and 384 bits), the recursion of A_series_convergence.md section 2 to order 60 at `e` from 1/2 to 1/50, the constraint residual, the root test, the observed against the proved radius, and the majorant class to order 400; `check_series_convergence_second.py` (`--mutate=drop\|bound\|center` exit 1) repeats the coefficients to order 16, the constraint and the radius in mpmath and checks a² = 1 + 2e₁sE | python-flint | nothing | numerical evidence (#1329) | `--mutate=momentum\|wave\|metric\|gain\|bound\|conv\|kappa` exit 1. The constraint does not test the sign of the shift law. The root test alone does not separate convergence from divergence at order 60 |

### Status of each row (#1310, 20 December 2026)

Read from `lean/DSS/*.lean` (every file is imported by `lean/DSS.lean`), `lean/README.md`'s check list, and the
paragraphs below. A row is *proved in Lean* when its main statement is a theorem named here. *Partly* says what is
missing. *Not started* has no Lean file. *Not a Lean candidate*: the row itself keeps the step outside Lean. Counts for
rows 1–39: 34 proved, 2 partly, 1 not started, 2 not a Lean candidate. Rows 40–51 were added by #1311 (below); rows 40
and 41 are proved (#1311), rows 46 and 48 are proved and row 43 partly (#1312), rows 42, 49, 50 and 51 are proved
(#1313), rows 44, 45 and 47 are proved (#1314), row 43, partly proved by #1312, is proved (#1316), and row 26, not
started, is partly proved (#1317: (a) all of it for the formal series, (b) its definitional half; #1321: (a)'s change
of variables; #1322: (a)'s bridge from the formal series to functions, (b)'s coordinates and leading order, the
relation for ψ taken as a hypothesis). What each proved
row leaves out (the trusted transcriptions, the inputs taken as hypotheses) is in the paragraph for that row below.

| # | Status | Lean files and main theorems | Not in Lean |
|---|---|---|---|
| 1 | proved in Lean | `InnerConstant.lean`: `inner_weber_constant` | |
| 2 | proved in Lean | `Proposition2.lean`: `Cns_ne_zero` | |
| 3 | proved in Lean | `Proposition2.lean`: `reduction`, `Lop_gauss` | |
| 4 | proved in Lean | `Proposition2.lean`: `hasDerivAt_F`, `gauss_F`, `y_solves` | |
| 5 | proved in Lean | `Proposition2Connection.lean`: `connection`, `lightcone_connection_y`; `Proposition2.lean`: `lightcone_coeff_unique`, `y_not_analytic`; `Proposition2Selection.lean`: `selection`, `selection_odd`; `Proposition2Gauss.lean`: `euler`, `connection_full`, `gauss_sum` | n = 2: parity alone does not select (`selection_two_control`), so regularity at 0 is a hypothesis |
| 6 | proved in Lean | `Proposition1.lean`: `Data.existsUnique_sol`, `Data.lemmaB1M`, `proposition1`; `Proposition1Proj.lean`: `Data.lemmaB1M_MM`, `mmodel_existsUnique` | |
| 7 | proved in Lean | `Proposition3.lean`: `proposition3`, `leading_iff`, `Phi_unique`; `Proposition3Bdd.lean`, `Proposition3Cons.lean`, `Proposition3Mean.lean`, `Proposition3Orders.lean` | the size of δb, δc and the orders of the background are inputs; the transcription of eq:E3, eq:E4 |
| 8 | proved in Lean | `Proposition4Product.lean`: `eq_prop4` (with both terms); `Proposition4.lean`, `Proposition4Rate.lean`, `Proposition4Euler.lean`, `Proposition4Watson.lean`, `DarbouxCoeff.lean`, `DarbouxH.lean`, `Proposition4Binet.lean` | the case \|Φ\| > (√3/2)π; that π is the exact radius of the p_j series. The displayed eq:prop4 with one term is false (`control_drop_neg_one`) |
| 9 | proved in Lean | `HeatForm.lean`: `inner_iff_heat`, `heat_iff_inner`, `inner_iff_heat_at` | the inner system itself (large-D limit); Proposition 5 (iii) |
| 10 | proved in Lean | `Lambda2Mode.lean`: `harmonic_iff`, `fourier_solution` (a), (b); `Lambda2Linear.lean`: `heat_reparam`, `Heat_reparam` (c) | that λ = 2 is the growth rate (conditional on Conjecture 1); Proposition 5 (iii) |
| 11 | proved in Lean | `FastEigenvalues.lean`: `charpoly_jac`; `FastEigenvaluesM.lean`; `FastEigenvaluesMReal.lean`; `FastEigenvaluesMRealKer.lean`: `charpoly_CR`, `kernel_real`, `eigenbasis_real` | |
| 12 | proved in Lean | `LemmaB50.lean`: `lemmaB50`, `outer_jets` | the transcription of §1's equations; fields of (x, θ) |
| 13 | proved in Lean | `LemmaB51.lean`: `lemmaB51_1`, `nw_hasSum`, `exp_nw` ((1)–(2)); `LemmaB51Kappa.lean`: `continuation_Gy`, `gravity_eq` ((3)–(4)) | |
| 14 | proved in Lean | `LemmaB8.lean`: `lemmaB81`, `lemmaB82_antiStokes`, `lemmaB82_stokes` | Σ⁻ beyond `re_Phi_conj`; B8's conclusions after B8.2 |
| 15 | partly | `LemmaB6P.lean`: `lemmaB6P_remainder`; `LemmaB6PVolterra.lean`, `LemmaB6PTransport.lean`, `LemmaB6PPower.lean`, `LemmaB6PSolve.lean`: `lemmaB6P_full` | the split of the M-harmonic system into fast and slow components (judged in #1316, paragraph below), and Lemma B6(M); 𝓣₀ is diagonalizable |
| 16 | partly | `DarbouxSigma.lean`: `split`, `cancel_exact`, `darboux`; `DigammaSeries.lean`: `hasSum_digamma`; `DarbouxSigmaF.lean`: `hasSum_F`; `DarbouxSigmaC.lean`: `sum_rhoG`; `DarbouxSigmaB.lean`: `rest_tsum`; `DarbouxSigmaBw.lean`: `C3_of` | C₂ below J = 800 (0.0277 at J = 200 by this bound); the numerical σ₁ enclosures |
| 17 | proved in Lean | `Krawczyk.lean`: `krawczyk_of_check`; `M1capd.lean`: `M1capd_unique_simple_zero`; `M1arb.lean`: `M1arb_unique_simple_zero` | `EnclOK`: that the enclosures are right (§4) |
| 18 | not a Lean candidate | none; the row keeps start values and validated integration as `EnclOK`, produced by two implementations | everything (XL) |
| 19 | proved in Lean | `Route3Cancel.lean`: `Inputs.cancel`, `Inputs.cancel_nat` | the O(j⁻³) of r_j at fixed ν |
| 20 | proved in Lean | `Route3Weights.lean`: `B2_anti`, `Plim_sq_le`, `P_le` | |
| 21 | proved in Lean | `Route3Whole.lean`: `whole_minus`, `whole_zero`, `whole_plus`; `Route3Split.lean`: `split_family`; `Route3W.lean`: `W_le`; `Route3Sup*.lean`; `Route3Head*.lean`, `Route3Ball.lean`; `Route3Tail.lean`; `Route3Interior.lean`; `Route3Linear.lean` | no hypothesis is left: `Route3HeadChecks.lean` proves the head from the model, without `HeadEnclOK` |
| 22 | proved in Lean | `L2Operator.lean`: `W_conj_l2`, `E_conj_l2` | that the two rows are the linearized Einstein-scalar rows (trusted transcription) |
| 23 | proved in Lean | `L2Forcing.lean`: `sum_W`, `sum_E`, `G_W_heat`, `G_E_heat` | that the stored F̃ are the O(1/n) residuals (trusted transcription) |
| 24 | proved in Lean | `KrawczykN.lean`: `krawczyk_box`; `M3cert.lean`: `M3cert_unique_simple_zero`; `M5cert.lean`: `M5cert_unique_simple_zero`; `M3exc1.lean`, `M3exc2.lean` | `EnclOK` for the products Y g, Y Dg |
| 25 | proved in Lean | `EEGProfile.lean`: `betaH_eq`, `betaE_eq`, `betaP_eq`, `hasSum_termF`, `ode`, `g_ode` | the note's (M), (PF), (SEC), (INT); poles, extrema, parameters |
| 26 | partly | `SuperCrit.lean`: `solve_unique`, `exists_sol`, `IsSol.eq_solQ`, `solveLin`, `stage`, `lin_E2`, `lin_B`, `lin_E1`, `lin_A`, `sig1`; `SuperCritSmooth.lean`: `proposition_S_smooth`, `contDiff_integral_unit`, `smoothI_contDiff`; `ZEqSumDiff.lean`: `pe1_iff`, `pe2_iff`, `pe34_iff`, `sumdiff`, `sumdiff_ysu`; `ZEqChange.lean`: `x_dx_rule`, `dt_rule`, `zvars_iff`, `dict_resA`, `dict_resB`, `dict_resE1`, `dict_resE2`; `ZEqBridge.lean`: `hasZD_tilde`, `hasZD_hatF`, `trunc_zvars`, `coeff_polE1`, `resid_E1`, `resid_E2`, `resid_A`, `resid_B`, `decay_all`; `RobertsXi.lean`: `xi_ratio`, `xi_eq_zero_of_ratio`, `not_ratio_of_xi_ne`; `RobertsXiBranch.lean`: `xi_eq_neg_dtau`, `not_ratio_near`, `c_mul_pi`, `xi_psi`, `xi_psi_lo`, `not_ratio_branch` | (a) the closed forms (polynomials in ln z), τ in a bounded interval (the instance has every τ ∈ ℝ), and a bound M uniform in (z, τ); (b) ψ itself: the relation (∂_τ + x∂_x)Ψ = √n c Π, which defines ψ and its normalization in the note's §4.2, is a hypothesis, so ξψ = −√n fβ ≠ 0 is proved from it and not from the model's equations; the list of Roberts' families, and the limit κ → 0 |
| 27 | proved in Lean | `LemmaRAlg.lean`: `det_T_eq`; `LemmaRLocal.lean`: `schur_equiv`, `graph_exists`, `tau_exists`, `lemmaR_part1_local`; `LemmaRJac.lean`: `lemmaR_jacobian`, `lemmaR_part3`; `LemmaRExist.lean`: `lemmaR_exists`, `lemmaR_full` (#1310) | part 1 on a whole box (`part1_box` takes "Φ s = 0 only if s = 0" as a hypothesis); (H_6a^M) |
| 28 | proved in Lean | `EEGMap.lean`: `map_3a`, `map_3b`, `map_3c`, `map_3d`, `map_AB`, `map_BB`, `map_b` | that the residuals are the equations of EEG's papers |
| 29 | not a Lean candidate | none; the row names an arb certificate as the practical target (XL in Lean) | everything |
| 30 | proved in Lean | `MomentumConstraint.lean`: `choptuik_identity`, `choptuik_fields` | ∂_x a_τ = ∂_τ a_x stays a hypothesis |
| 31 | proved in Lean | `MomentumConstraint.lean`: `gundlach_identity`, `gundlach_fields` | as row 30 |
| 32 | proved in Lean | `MomentumConstraint.lean`: `slaving_forms` | |
| 33 | proved in Lean | `FactoredGundlach.lean`: `phaseN_det`, `phaseN_roots`, `phaseN_slow_null`, `phaseN_fast_null` | |
| 34 | proved in Lean | `FactoredGundlach.lean`: `band_det`, `band_singular`, `band_fast_null` | |
| 35 | proved in Lean | `FactoredGundlach.lean`: `centre_rows`, `centre_exponents`, `centre_vector_one`, `centre_vector_two` | |
| 36 | proved in Lean | `MobiusForm.lean`: `hasDerivAt_S0`, `mobius_form`, `exp_nS0_mobius` | |
| 37 | proved in Lean | `FactoredBand1.lean`: `hasDerivAt_EN`, `hasDerivAt_ENr` | |
| 38 | proved in Lean | `FactoredBand1.lean`: `conj_EN`, `eps_part_EN`, `conj_ENr`, `eps_part_ENr` | check 3's ε² to ε⁴ parts and check 5 stay in sympy |
| 39 | proved in Lean | `FactoredBand1.lean`: `split_map`, `split_inv`, `splitB_splitY`, `splitY_splitB`, `split_b0`, `hasSum_ENps_mul` | |
| 40 | proved in Lean | `BorderedJacobi.lean`: `bordered_det`, `hasDerivAt_det`, `adjugate_rankone`, `det_J`, `det_J_factor`, `det_J_eq_zero_iff` | that `dss_ell.py`'s J and M(λ) satisfy (R1)–(R4) (numerical facts of the note); M(λ) differentiable is a hypothesis |
| 41 | proved in Lean | `CssConstraint.lean`: `jet_M`, `jet_K`, `hasDerivAt_Mc`, `hasDerivAt_Kc` | the map to Brady's equations (`brady_map.py` check 3); the integration of x M′ = −(n − 1) b M; that E1–E4 are the Einstein–scalar equations |
| 42 | proved in Lean | `OrderCounting.lean`: `lemmaO`, `lemmaO_trunc`, `lemmaL`, `lemmaL_threshold`, `lemmaL_linear`, `lemmaC`, `lemmaC_M`, `lemmaC_sup`, `identityH`, `hasDerivAt_tuned` | the expansion of 𝔐_M: that its coefficients have the three reasons (`Reasons` is a hypothesis); Lemma L's second half (the difference is linear in the top harmonic of y); (T3); the tuned path's existence and differentiability, s⁰ = s_M, s¹ = s_{M+2}, G(0) = 0 |
| 43 | proved in Lean | `CentreGauge.lean`: `eqs_scale`, `solves_scale`, `det_centreMat`, `centreMat_invertible_iff`, `centreMat_one_ker`; `CentreSeries.lean`: `step`, `data_of_sol`, `coeff_mem`, `coeff_mem_gauge`; `CentreExist.lean`: `sol_coeff_vals`, `vals_coeff_eqs`, `centre_sol`, `centre_unique`, `centre_exists_unique`, `centre_coeff_mem`, `centre_gauge_exists` | the θ-harmonics and ω of the M-harmonic model (E1–E4 here are the θ-independent equations); that the formal series of Proposition 1 is the expansion at n = ∞; the note's printed operators have another determinant (below) |
| 44 | proved in Lean | `CharVariable.lean`: `Phi_mem_Sigma`, `hasDerivAt_Phi`, `Phi_injOn`, `Phi_Psi`, `Psi_mem_Omega`, `Psi_Phi`, `Phi_bijOn`, `Psi_bijOn`, `phiR_bijOn`, `Phi_imag_axis`, `Phi_imag_axis_neg`, `Phi_slit_above`, `Phi_slit_below` | x = ∞ ↔ ±iπ/2; the analytic continuation of Ψ to w ∉ iπ(ℤ + ½) (the branch points); that the note's w(x) ± iπ/2 "of B5.1(1)" is the slit's boundary value |
| 45 | proved in Lean | `B5Geometry.lean`: `wcal_sector`, `wcal_norm_ge`, `wcal_z_form`, `mplus_subset`, `wcal_move_d`, `wcal_move_scale`, `norm_exp_move`, `cc_le_sin`, `ratio_le`, `ell_move_d`, `ell_move_scale`; `B5Kernels.lean`: `fast_kernel`, `slow_kernel`, `bmode_kernel` | that the integrands of B5(1) (the differences W and the rates) satisfy \|g(t)\| ≤ G\|t\|^q; the values of κ, γ, κ₁, n, a, Z |
| 46 | proved in Lean | `ConstantsMonotone.lean`: `rhoMax_antitone`, `sum_le_at_n0`, `bound_transfer`, `rho_le_rhoMax_n0`, `lemmaW` | that every bound of `b8m_bounds.py` is a sum of terms c X^a θ^b n^e (the note's claim about the code); the constants of the certificate (κ, κ₁, n₀) |
| 47 | proved in Lean | `LemmaG.lean`: `local_unique`, `eqOn_of_solves`, `gluing` | the numbers of the covering (C1–C8 of A_certify.md §12.3 are arb checks); that the f_jk solve the system of lemma 6 and F is analytic along their graphs (Ω is a hypothesis); that G₀ is the open set of the note |
| 48 | proved in Lean | `WeakDirections.lean`: `rowNorm_sq`, `weak_bound`, `sigmaMin_le`, `grip_invariant`, `reparam_bound` | the number \|P_V e_Δ\|² = 0.99949 (#694) and that the horizon Jacobian's four weak σ are the note's (numerical facts); that the rows are unchanged by a reformulation (F → S F replaces J by S J); a nonlinear change of unknowns is the Jacobian T at a point |
| 49 | proved in Lean | `KolExponents.lean`: `P_eq_zero_iff`, `roots_D`, `sPlus_sub_le`, `sPlus_asymptotic`, `P_div_tendsto` | that P(s) is the indicial polynomial of the linearized Ricci-flat equations (the note's sympy derivation, §1) |
| 50 | proved in Lean | `KellerSegel.lean`: `profile_eq`, `profile_residual`, `crossing`, `x2S0_tendsto`, `linRes_eq`, `linRes_one`, `linRes_not_solution` | that the equations are the Keller–Segel ones: they are transcribed from `sp_bvp2.py` (SC02 (97)) and the note's scripts; the winding count itself |
| 51 | proved in Lean | `FreeFieldFacts.lean`: `C1_ne_zero`, `C1_eq_Cns`, `binom_series`, `binom_series_ge`, `half_series` | that C(1, s) is the light-cone coefficient of the regular solution (`Proposition2*.lean` proves it for every n; the numerical check at 40 digits stays in the note); the size of the gain at n = 98 |
| 52 | proved in Lean | `NKCert.lean`: `lemma2`, `lemma2_second`, `lemma2_real`, `curv_of_second`, `injective_of_close`; `NKWeighted.lean`: `Aop_norm_le`, `Bop_norm_le`, `opNorm_le_iff_columns`, `opNorm_eq_sup_columns` | the enclosures: the bounds R, Z, C and that X is the identity plus finite rank are the hypothesis `Encl`, taken from `nk_cert.py` / `nk_box.py`; that F is the map of §2 and 3 and that a real zero gives a solution (Lemma 1); ‖∫₀^u f‖ ≤ ρ‖f‖ and the Banach algebra property; the weighted ℓ¹ norm is identified with ℓ¹ by scaling the coefficient (j, μ) by ρ^j (the columns theorem is for `lp`, the bounds on A and B are for the weighted sums) |
| 53 | proved in Lean | `NKBox.lean`: `box_existsUnique`, `box_branch`, `box_branch_of_jointly_continuous`, `box_branch_connected`, `box_glue`, `paste`, `paste_Icc`, `subset_of_dist`, `IsBranch.fixed_of_sym`, `UniqueZero.fixed_of_sym` | the uniform enclosure `BoxEncl` (the nodes' bounds carried to the whole box by Ehlich–Zeller, Trefethen and `grow`: not in Lean); continuity of the center, of X and of F in e; the distances of the centers at the shared ends, which the notes print (`nk_box_join.py`, `review_box4.py join34`) and no data file stores. The notes' join also claims no other zero within (1 − Z)/C, beyond r, where C is not certified (`Point.curvature(r, …)`); Lean needs only that the smaller ball lies in the larger |
| 54 | proved in Lean | `NKNumbers.lean`: `Nums.check_iff`; `NKStored.lean` (made by `lean/tools/gen_nk_numbers.py`): `inf_check`, `box1_check`, `box2_check`, `box3_check`, `box4_check`, `delta12_joined`, `delta23_joined`, `delta34_joined` and the controls `control_*_not`; `NKCertificate.lean`: `certificate`, `certificate_inf` | the enclosures and distances as in rows 52 and 53 (hypotheses of `certificate`: `BoxData.Encl`, `BoxData.Cont`, the three `dist ≤ δ`); the stored numbers are those of the JSON files rounded outward by the script (`gen_nk_numbers.py --check`); the D = ∞ record is not joined to box 1 at e = 0 (no stored distance); `review/NonVacuous_leannk.lean` shows the hypotheses are consistent for the identity map, not that they hold for the certificate's F |
| 55 | proved in Lean | `EchoFreeSigns.lean`: `echoR_pos`, `echoA_pos`, `Rj_pos`, `S6`, `echoA_spec`, `echoA_one`; `EchoFreeAlgebra.lean`: `S1`, `S2`, `S3`, `S3_fields`, `S4a`, `S4b`, `S4_ineq`, `S5_expand`, `S5_root`, `S5_lt_half`, `coeff_ser`, `coeff_ser_echoA` | that E1–E4 are the Einstein–scalar equations (the note's transcription); that the formal slow curve of (S7) is the one that meets the node's analytic curve (`coeff_ser_echoA` says it solves the plane system to every order except N); the sign of R_k is for k with N = k, as in the note |
| 56 | proved in Lean, with the start in the cone as a hypothesis | `EchoFreeCone.lean`: `fld_eq`, `pos_of_transversal`, `cone_invariant`, `cone_invariant_Ioc`, `cone_exists`, `cone_unique`, `cone_exists_Ioc`, `psi_tendsto`, `q_pos` | the center's solution (its series in x, for any real n > 1) and that it starts in the cone 0 < χ < 1/y; q(a) > 0 near the center; (S4)'s use in `psi_tendsto` is a hypothesis, the identity itself is `S4a` |
| 57 | proved in Lean; its hypothesis is proved in row 87 | `EchoFreeZero.lean`: `zero_between`, `normal_form_solution`, `const_of_curve`, `limit_of_rep`, `normalForm_of_data`, `zero_in_gap`, `echoFree_zeros`, `echoFree_rsq`, `Cmodel_data` (the hypothesis is satisfiable) | **the hypothesis `NormalFormData n C k₀`:** C continuous on each (k, k + 1) and, near each whole k ≥ k₀, C(N) = ξ₀^(−N)η(N) − ρ(N)ξ₀^(k−N)/(2(k − N)) with η bounded and ρ continuous, ρ(k) = −R_k (steps 2 and 3); proved for the center's constant `Cc n` as `normalFormData_Cc` (row 87) |
| 58 | proved in Lean | `EchoFreeSRec.lean`: `b_decomp`, `b_four`; `EchoFreeSBound.lean`: `restBound`; `EchoFreeSTail.lean`: `chain`, `W_succ_le`; `EchoFreeSGeom.lean`: `Aq_step`, `Gq_step`, `tgt_sum_le`; `EchoFreeSWsum.lean`: `Wsum_le`; `EchoFreeSMain.lean`: `win_step`, `tail`; `EchoFreeSMach.lean`: `run_inv`; `EchoFreeSCheck.lean`: `check_sound`; `EchoFreeSQ.lean`: `aQ_mul_pow`; `EchoFreeS.lean`: `lateSign_of_check`, `not_lateSign_four`; `EchoFreeSInst.lean`: `lateSign_range`; `EchoFreeSRoute.lean`: `infinitely_many_members` | that a_j is the series of ψ at the cone; the limit S(n); n > 20; the band at ε > 0 (`BandTransfer`) and the zero lemma (`ZeroLemma`) are hypotheses |
| 59 | proved in Lean | `EchoFreeLimit.lean`: `c_series_eq`, `c_ge`, `c_pos`, `factorial_le_c`, `radius_eq_zero` | the change of variable x = −1/(4ω) |
| 60 | proved in Lean | `EchoFreeCount.lean`: `count_exists_unique`, `count_three_quarters`, `count_infinite`; `EchoFreeContract.lean`: `bfun_bound`, `bfun_lip`, `sqrt2_mul_34`, `sqrt2_mul_30`; `EchoFreeContractPath.lean`: `path_norm_ge`, `path_mem`, `path_lip`, `d_ge`; `EchoFreeContractInt.lean`: `T_ball`, `T_lip` | Lemma 1 (Koebe's quarter theorem, the reflection across a boundary line), the fixed point on analytic functions, steps 3 to 6 |
| 61 | proved in Lean | `NKAlgebra.lean`: `Fin1` (`NormedCommRing`, `NormedAlgebra ℂ`, `Fin1.norm_mul_le'`), `Alg` (the completion), `Alg.coef`, `Alg.norm_eq_tsum`, `Alg.ext_coef`, `weight_wt`; `NKOps.lean`: `Alg.opA`, `Alg.norm_opA_le`, `Alg.coef_opA_of_unique`, `Alg.coef_opA_of_zero`, `diagA`, `coef_diagA`, `diagCLM`, `norm_diagA_le`; `NKMult.lean`: `norm_rrf_le`, `norm_rr_le`, `hasDerivAt_rr`; `NKMap.lean`: `integ`, `shiftDown`, `Aop`, `Bop`, `Hop`, `norm_integ_le`, `norm_shiftDown_le`, `norm_Aop_real_le`, `norm_Bop_real_le`, `coef_integ`, `coef_shiftDown`, `coef_Aop`, `coef_Bop`, `coef_Hop`, `norm_Hop_le`, `hasDerivAt_Aop`, `hasDerivAt_Bop`; `NKField.lean`: `continuousOn_Hop` | the coefficient formula of the product of two elements of the completion (convolution; only on finite families: `Fin1.cf_mul`); the identification with `lp ℓ¹` by scaling (not stated: `norm_eq_tsum` and `ext_coef` say the same without it) |
| 62 | proved in Lean | `NKMap.lean`: `Efix`, `Efix_zero`, `Fmap`, `dFgen`, `hasFDerivAt_Fgen`, `hasFDerivAt_Fmap_zero`; `NKVolterra.lean`: `Van.Phi_sub`, `Phi_unique`, `existsUnique_of_exists`; `NKFixed.lean`: `hasFDerivAt_fixedPoint`; `NKField.lean`: `differentiableAt_PhiJ`, `FieldContr`, `FieldContrE`, `hasFDerivAt_Efix`, `hasFDerivAt_Fmap`, `continuousWithinAt_Efix_e`, `continuousWithinAt_Fmap_e`; `NKSpace.lean`: `XP` (sum norm), `Xodd`, `EOdd`, `hasFDerivAt_subtype`; `NKParity.lean`: `sigma_mul`, `Phi_neg`, `sigma_Efix`, `parityPres`; `NKCertLocal.lean`: `box_branch'`, `certificate'`; `NKConcrete.lean`: `BoxHyp`, `FieldWF`, `hasFDerivAt_Fodd`, `continuousWithinAt_Fodd`, `certificate_concrete`; `NKFinal.lean`: `certificate_final`, `hasFDerivAt_Fodd_zero`, `certificate_inf_final` | the stored numbers `R, Z, C` and `X = 1 + finite rank` (`BoxHyp.res/contr/curv/idfin`); the contraction of the field equation on the balls, `q < 1` (`FieldWF`, §6 "E is well defined"); the centers and inverses are continuous in `e` and the three center distances (as row 54); the nodes-to-box step (Ehlich–Zeller, Trefethen) that makes `R, Z, C` uniform on a box: not in Lean |
| 63 | proved in Lean | `NKEval.lean`: `evT` (the series at `(u, θ)`), `evT_mul`, `evT_exp`, `hasDerivAt_ev_u`, `hasDerivAt_ev_θ`; `NKLemma1.lean`: `gen0`, `gen`, `hasDerivAt_ev_integ`, `evT_half_period`, `evT_period`, `lemma1`, `lemma1_of_zero` | smoothness of `y` in `θ` beyond the first derivative; the comparison of `Y` with a function of `(ξ, ln ξ)` |
| 64 | proved in Lean | `NKReal.lean`: `tau` (the reflection, a ring homomorphism on the algebra), `coef_tau`, `norm_tau`, `tau_Aop`, `tau_Bop`, `tau_Hop`, `tau_cOf`, `tau_Phi`, `tau_Efix`, `Fmap_reflP`, `reflOdd`, `Fodd_reflOdd`, `conj_evT`, `evT_real`, `RealSolution`, `realSolution_of_fixed`, `certificate_real`, `certificate_inf_real`; `NKSmooth.lean`: `Alg.emb` (inclusion of weighted algebras), `Alg.exists_ofCoeff`, `reg_succ`, `regAll_of_zero`, `regAll_fields`, `contDiff_evT_theta`, `smooth_of_zero_inf`, `smooth_of_realSolution_inf` | that the centers of the program are `τ`-fixed (real coefficients: a hypothesis `reflOdd (x₀ e) = x₀ e` of `certificate_real`); smoothness at `e > 0`; joint smoothness in `(u, θ)` |
| 65 | proved in Lean | `NKFieldWF.lean`: `norm_exp_le`, `norm_exp_sub_exp_le`, `Wof_sub`, `lip_Phi`, `qb`, `qb_mono`, `fieldContrE_of_lip`, `norm_Bop_near`, `norm_Wof_le`, `norm_Zof_le`, `norm_Pof_le`, `FieldNumsAt`, `fieldWF_of_numbers`; `NKFinalReal.lean`: `BoxHypN`, `BoxHypN.toBoxHyp`, `certificate_poly_numbers` (the certificate with real zeros, polynomial centers, `FieldWF` replaced by its numbers); `review/NonVacuous_leanreal.lean`: `fieldWF_toy`, `boxHyp_toy` | the numbers `Wb, Zb, Pb, Eb, K, ε₁, q` (the hypothesis `FieldNumsAt`, of the note's kind); with the crude norms (`‖W‖ ≤ ‖c‖‖Y‖`, `‖Z‖ ≤ ‖W‖/ρ`) the inequality does not close at `‖Y‖ ≈ 12`, so the program's own norms of `W` and `Z` are needed |
| 66 | proved in Lean (the node-to-box step with no hypothesis but analyticity and the bound) | `NKCenters.lean`: `chebPoly`, `continuous_chebPoly`, `chebPoly_right`, `chebPoly_left`, `omegaR_chebPoly`, `omega_join`, `floor_le`, `gap_of_floor`, `certificate_poly`, `inf_zero_eq_branch`; `NKCenterData.lean` (generated by `tools/gen_nk_centers.py`): `omega1..4`, `floor1..4`, `omega_gap12/23/34`, `control_gapIJ_not`; `NKNodes.lean`: `ez_banach`, `nodes_to_box`, `tail_bound`, `nodes_to_box_series`; `NKCheb.lean`: `ccoef_bound_int`, `cheb_scalar`, `chebCoeffs_of_analytic`, `chebCoeffs_of_ellipse`, `nodes_to_box_ellipse`; `NKBern.lean`: `riesz_mono`, `sum_wgt`, `riesz_formula`, `bernstein`, `bernstein_cos`, `exists_node`, `ehlichZellerWith_weak`; `NKSzego.lean`: `sum_T_gen`, `riesz_szego_mono`, `sum_gwt`, `riesz_szego_formula`, `szego_ineq`, `arccos_lip`, `ez_core`, `ehlichZeller_sharp`; `NKBoxStep.lean`: `nodes_to_box_weak`, `nodes_to_box_sharp` | the `Y` parts of the three center distances (`yGap12/23/34`) and of the record's center against box 1 at `e = 0`; the node bounds themselves, the ellipse bound `B`, and `ϱ, d, τ` (`nk_box.py` prints them, no file stores them); the analyticity of the note's columns in a complex `e` (`F` is defined for real `e` only) |
| 67 | proved in Lean | `EchoFreeCenter.lean`: `step`, `tt_bound`, `coeff_bound`, `ok_built`, `center_eqs`, `center_hasDerivAt`, `center_M`, `center_beta` (with `Mhat_zero`, `Hhat_eq`, `ev_eqs`, `hasDerivAt_ev`); `EchoFreeStart.lean`: `center_unique` | that E1–E4 are the Einstein–scalar equations (the note's transcription) |
| 68 | proved in Lean | `EchoFreeStart.lean`: `chic_eq`, `coeff_two`, `Ec_zero`, `center_start`, `center_curve_ode`, `gg_transversal`, `S4_invariant_Ioc`, `center_q_pos`, `center_P_pos`, `aof_spec`, `center_reaches_cone`; `EchoFreeDecay.lean`: `decay_ineq`, `barrier_down`, `s_decay`, `cone_s_decay`, `center_s_decay` | that x is finite at the cone and an analytic coordinate along an analytic curve (the lift of the plane curve to a solution of E1–E4 in x); the glued function χ(y) on (1, ∞) (the center's curve is continued by the unique solution of the plane system from its end point, not reparametrized by y) |
| 69 | proved in Lean | `EchoFreeNode.lean`: `div1_ge`, `div2_ge`, `div2_ge_near`, `slow_step`, `slow_bound`, `slow_ok`, `slow_curve`, `slow_curve_zero`, `Hf_bound`, `deviation`, `slow_curve_deviation`; `EchoFreeCapstone.lean`: `Hf_bound_pow`, `deviation_pow`, `pow_bound`, `plane_from_cone`, `center_curve_deviation` | Poincaré's theorem (analytic coordinates ξ′ = 2ξ, η′ = 2Nη; not needed); the continuity of C in N and its pole at whole N are rows 85 and 86 |
| 70 | proved in Lean | `ReflectionPrinciple.lean`: `reflection_core`, `reflection_line`, `reflect_horizontal_up`, `reflect_horizontal_down`, `reflect_vertical_right`, `reflect_vertical_left`; control `KoebeSharp.lean`: `control_reflection_needs_real` | |
| 71 | proved in Lean | `KoebeArea.lean`: `areaThm`; `Koebe.lean`: `omission`, `bieberbach_a2`, `koebe_quarter`, `koebe_distortion`; `KoebeFinal.lean`: `bieberbach_a2_thm`, `koebe_quarter_thm`, `koebe_distortion_thm`, `koebe_distortion_dist_thm`, `koebe_image_ball_thm`; `KoebeTopology.lean`, `KoebeFourier.lean`, `KoebeAreaPolar.lean`, `KoebeAreaVol.lean`, `KoebeEllipse.lean`, `KoebeSqrt.lean`; controls `KoebeSharp.lean`: `control_area_attained`, `control_koebe_sharp` | |
| 72 | proved in Lean | `KoebeLemma1.lean`: `lemma1_line`, `lemma1_open_side`; `KoebeFinal.lean`: `lemma1_line_thm`, `lemma1_open_side_thm`, `lemma1_ratio_thm`; `KoebeStep3.lean`: `cone_smooth_of_real`, `real_of_cone_smooth`, `cone_smooth_iff`, `real_of_ode`, `cone_smooth_iff_ode`; control `KoebeSharp.lean`: `control_lemma1_example` | the Schwarz–Christoffel map (step 0) and the four lines of the slit strip; that `g` solves the ODE (2) on the top line; the fixed point of step 2 |
| 73 | proved in Lean (the contraction number `q < 1` is a hypothesis: the program's `q`) | `NKSmoothFin.lean`: `WFin`, `wfin_gain`, `wfin_one` (the first `θ`-derivative at radius `s < ρ`, every `e ≥ 0`, no hypothesis), `wfin_fields`, `EfixReg`, `regFin_of_zero`, `efixReg_zero`; `NKRot.lean`: `rotS` (ring automorphism of the algebra, `rotS_Phi`), `contDiff_rotS_curve`, `moment_of_contDiffAt`, `wfin_of_moment`; `NKEfixIFT.lean`: `fixedpoint_graph` (implicit function theorem), `contDiff_Phi`, `norm_fderiv_Phi_le`, `embR_Phi`, `efixReg_of_contraction`, `zero_q_of_numbers`, `regFin_of_zero_q`, `smooth_realSolution_q`; `NKSmoothJoint.lean`: `contDiffOn_series` (`C^∞` in `(u, θ)` on `\|u\| < s`), `contDiffOn_evT`, `smooth_realSolution`, `smooth_realSolution_inf`; `NKFinalSmooth.lean`: `SmoothSol`, `boxHypN_smooth`, `certificate_real_smooth`, `certificate_poly_numbers_smooth` | `q < 1` at the zero (numbers of `FieldNumsAt`), the analyticity in a complex `e` |
| 74 | proved in Lean | `NKColumns.lean`: `colY`, `colW`, `opNorm_le_columns`, `opNorm_le_columns_scaled`, `contr_of_columns`; `NKIdFin.lean`: `FinRank`, `finRank_add`, `finRank_sum`, `finRank_real_smul`, `finRank_of_form`, `idPlusFinRank_chebPoly`, `idPlusFinRank_of_lists` | the bounds of the columns (`R, Z, C`: python-flint), the finite lists of the inverse polynomial |
| 75 | proved in Lean (rational arithmetic); the data are missing | `NKBoxArith.lean`: `cosLow`, `cosLow_le`, `ezFactor_ge`, `box_bound`, `qb_le_rat`, `qb_le_box`; `tools/gen_nk_box_numbers.py` (generates `NKBoxNumbers.lean` from `nk_box_numbers{1..5}.json` and `nk_box_extra.json`, with `--selftest` on invented numbers and `--review` for the review files) | the per-box and per-node numbers (nk_box.py stores none; the list is in the report), `B` on the ellipse, the shift of the node maxima to the exact zeros of `T_N` (Cauchy's estimate) |
| 76 | proved in Lean | `NKBoxLocal.lean`: `FieldNumsLoc`, `fieldNumsAt_mono`, `fieldNumsLoc_of_at`, `fieldWF_of_loc`, `NodeNums`, `fieldNumsLoc_of_node`, `BoxHypL`, `BoxHypL.toBoxHyp`, `BoxHypN.toLoc`, `boxHypL_smooth`, `certificate_real_smooth_loc`, `certificate_poly_numbers_loc_smooth`; `NKBoxCover.lean`: `abs_sin_nat_mul_le`, `abs_cos_nat_sub_le`, `abs_T_sub_le`, `abs_T_sub_le_min`, `norm_chebPoly_sub_le`, `chebPoly_map`, `cellHi`, `cellLo`, `gapAt`, `exists_cell`, `cover`, `gapAt_pos`, `cover_lt`, `rnode`, `abs_rnode_sub_le`, `abs_rnode_le`, `rnode_strictAnti`, `fieldNumsLoc_box`, `boxHypL_of_nodes` | the numbers of `NodeNums` at each node (the program's `grow`, nk_point.py:167, called at nk_box.py:86, 95-98); that the residual of `E₁` is below `(1−q)ε₁` (`grow` checks `step(d) ≤ d` with slope below 0.99: the stored numbers must give the strict form) |
| 77 | proved in Lean | `NKBoxShift.lean`: `mem_Ell_of_foci`, `closedBall_subset_Ell`, `norm_deriv_ell`, `a_sub_one_pos`, `cauchy_shift`, `box_bound_shift`; `NKBoxAllow.lean`: `sin_half_ge`, `arccos_shift`, `cpoly_cont`, `exists_max`, `cpoly_shift`, `EZShift`, `ez_shift`, `ez_banach_shift`, `nodes_to_box_shift`, `box_bound_prog` | `B` on the ellipse, `ϱ`, `d` (nk_box.py:134) |
| 78 | proved in Lean (`τ`, `wide` and `B` are rows 82 to 84) | `NKHoloFix.lean`: `iterate_dist_le`, `holo_fixedPoint`, `holo_inverse_apply`; `NKComplexE.lean`: `nuBC`, `AopC`, `HopT`, `coef_HopT`, `PofC`, `PhiT`, `FgenC`, `Good`, `good_of_re`, `contDiffAt_PhiT`, `contDiffAt_FgenC`, `coef_Hop_sub_HopT`, `Hop_eq_HopT_low`; `NKComplexCol.lean`: `CNums`, `EfT`, `colT`, `holo_E`, `hasFDerivAt_EfT`, `holo_dT`, `colT_eq`, `holo_colT`; `NKLipT.lean`: `qbT`, `lip_PhiT`, `cnums_of_numbers`, `good_of_numbers`; `NKColumnBound.lean`: `foci_sum`, `Ell_eq_foci`, `isOpen_Ell`, `chebPolyC_diff`, `chebPolyC_real`, `fcol`, `column_holo`, `column_bound_box`, `column_bound_box_real`; `NKColumnProg.lean`: `column_bound_prog_real`; `NKContrNumbers.lean`: `colV`, `unit_col_bound`, `contr_of_numbers`, `zHigh`, `contr_of_near_high_wide`; `NKHigh.lean`: `Van.Phi_subY`, `dE_van`, `norm_Aop_van`, `norm_integ_van`, `deltaG`, `high_core`, `dFgen_eq`, `coe_dFodd`, `dPhiY`, `dE_norm`, `high_column`, `high_column_nums` | `τ` (the difference of the real column and the column of `F̃`, nk_box.py:102-111 `tV`, `tF`); the bound `B` of the column on the ellipse (nk_box.py:117-125, `ellipse`) and the node maxima (`own`, `R`, nk_box.py:112); `wide` (nk_point.py:351-355: harmonic tails in the weights `e^{σ\|μ\|}`: needs an algebra with exponential weights in `μ`, which Lean does not have); that `X′` is the identity outside the block; parity of `F̃′` (the columns are vectors of `𝒜₁ × ℂ`, `fcol` lives in `XP`) |
| 79 | proved in Lean | `StripMap.lean`: `omega_hasDerivAt`, `omega_injOn`, `omega_image`, `omega_inverse`, `omega_eq_note`; `cot_key`, `geom`, `omegaML_injOn`, `omegaML_image`, `omegaML_inverse` | |
| 80 | proved in Lean | `StripBoundary.lean`: `omegaML_continuousOn`, `omegaML_preimage_bound`, `omegaML_im_sign`, `inv_continuousOn`, `Zup_package`, `Zlo_package`, `Zst_package`, `Z_injOn`, `boundary_values`; `StripLemma1.lean`: `lemma1_up`, `lemma1_lo`, `lemma1_st`, control `control_slit_two_sides`; `StripStep2b.lean`: `ai_bound_up`, `ai_bound_lo`, `ai_bound_st`, `lemma1_note_up`, `lemma1_note_lo`, `lemma1_note_st` | the tip `ω = 0` is not in the domains of `Zup`, `Zlo` |
| 81 | partly proved in Lean | `StripStep2.lean`: `step2_fixed`, `step2_holomorphic`, `step2_real`, `step2_ode`, `step2_ode_unique`; `StripStep2b.lean`: `step2_upper`, `step2_lower`; `StripCone.lean`: `cone_transport`, `step3_link` | the diagonal part of Ω₁ and Ω_c (path independence); `e` near the cone; the ODE data of `cone_smooth_iff_ode` |
| 82 | proved in Lean | `NKWideWeights.lean`: `Bd`, `Bd.mono_v`, `Bd.add`, `Bd.of_tendsto`, `bd_wt_iff`, `Bd.of_le`, `Bd.add_w`, `Bd.sum_w`, `uW`, `vW`, `vW_add`, `uW_add`, `trunc`, `coef_trunc_mul`, `sum_conv_le`, `Bd.mul`, `Bd.mul1`, `Bd.of_inj`, `Bd.diag`, `Bd.integ`, `Bd.Bop_gen`, `Bd.Bop`, `Bd.scale`, `Bd.integ_vW`, `Bd.Bop_vW`, `Bd.diag_vW`, `Bd.tail`; `NKWideColumn.lean`: `hasDerivAt_Phi_E`, `D_E_apply`, `bd_neumann`, `FieldBd`, `bd_dPhiE`, `bd_dPhiY`, `dE_bd`; `NKWideDelta.lean`: `norm_a`, `norm_b`, `ab_le`, `deltaG_eq`, `bd_T1`, `bd_M`, `bd_T2`, `delta_bd`; `NKWideBound.lean`: `normX_le`, `column_eq`, `weight_decomp`, `pathwise`, `bd_T2_near`, `bd_T1_near`, `bd_L`, `bd_Newe`, `bd_colY`, `wideNum`, **`wide_column`**; `NKWideRefl.lean`: `dFodd_refl`, `reflOdd_colY`; `NKWideContr.lean`: `norm_colV_neg`, `WideAt`, `wide_of_WideAt`, **`contr_of_near_high_wide_pos`** | the numbers of `WideAt` (`Norms` in the weights `1`, `σ`, `ρx`: nk_point.py:206-216, 338-339, 349; `moved`: 339; `aw`: 350; `wf`, `ef`: 347; `wideNum ≤ Zwide`: 355); `X′` is the identity outside the block (`hXout`) and has the column weights `wX` on it (`hXin`, nk_point.py:262-270, 324); `X e` commutes with the reflection and the center is real (`hrefX`, `hrefx`: nk_point.py:254-270) |
| 83 | proved in Lean (identifications named) | `NKWideTau.lean`: `norm_coef_Dh`, `norm_Dh_le`, `Qof`, `bd_Q`, `delta_E`; `NKWideTau2.lean`: `c_diff`, `W_diff`, `Z_diff`, `G_diff`, `P_diff`, `Y1_diff`, `Z1_diff`, `R1_diff`; `NKWideTau3.lean`: `S_lin`, `S_diff`, `norm_HopT_le`, `delta_d`, `delta_diff`; `NKWideTau4.lean`: `hasDerivAt_Q_E`, `hasDerivAt_Q_Y`, `PhiE_E_apply`, `PhiE_Y_apply`, `real_d_eq`, `tilde_d`; `NKWideTau5.lean`: `bd_Sof`, `tauGfull`, `tau_G`; `NKWideTau6.lean`: **`tau_col`**; `NKWideTauOm.lean`: `delta_d_gen`, `norm_coef_Bder_le`, `bd_Bder`, `D_om_apply`, `dE_bd_om`, `SomR_diff`, `tauGomfull`, `tau_Gom`, `dFgen_om`, **`tau_colom`**; `NKWideTauNum.lean`: `hdn_colY`, `tau_colY`, `bd_SomR`, `hdn_colW`, `tau_colW` | `X̂` is the extension of `X` (`hXhX`: `X̂(x) w = X e w`; `hXA`, `hXAd`: `‖X̂(x)(A f, 0)‖ ≤ XA‖f‖`, `‖X̂(x)(Ȧ f, 0)‖ ≤ XAd‖f‖`, `XAd = XA k/ω`; nk_box.py:58, 81; nk_point.py:324); the real field in the ball of `CNums` (`hEball`); `XA·tauGfull ≤ tV` (nk_box.py:111); the rounding of `X′` in float64 (the term `20K·2.3e-16 …` of `tV`) |
| 84 | proved in Lean | `NKWideB.lean`: `Z1c`, `Y1c`, `R1c`, `Qc`, `hasDerivAt_Qc_E`, `hasDerivAt_Qc_Y`, `fderiv_FJ_apply`, `tilde_d_c`, `qEll`, `d0Ell`, `opEll`, `colT_bound`, `fcol_bound`, `T_joukowski`, `norm_T_le_ell`, `norm_chebsum_le`, **`B_colY`**; `NKWideOm.lean`: `norm_Bder_le`, `hasDerivAt_Qc_om`, `hasDerivAt_Gof_om`, `fderiv_FJ_om`, `tilde_d_om`, `lin_part_bound`, `colTom_bound`, **`fcol_bound_om`**, `real_d_om` | the numbers on the ellipse (`cb, Wb, Gb, y1b, z1b, r1b, kB, gH, A, Ad, bW`: nk_box.py:117-125, `change`); `XO` (nk_box.py:125; `norm_chebsum_le` gives it from `‖X_k‖`); `CNums` |
| 85 | proved in Lean | `EchoFreeCont.lean`: `coeff_cont_built`, `ev_joint`, `center_ev_joint`, `center_start_unif`; `EchoFreeFlow.lean`: `fld_lip_joint`, `flow_compare`, `chi_lip`, `flow_cont`; `EchoFreeSlowCont.lean`: `Rj_cont`, `echoA_cont`, `slow_unif`; `EchoFreeUnif.lean`: `rate_lemma`, `s_decay_explicit`, `rderiv`, `H_bound_explicit`, `dev_explicit`, `cone_s_decay_explicit`, `plane_sol`, `valid_of_start`, `valid_agree`, `decay_unif`, `cont_of_rate`, `center_data_exists`, `limit_exists_valid`, `center_const_exists`, `Cc_spec`, `Lf_cont`, `aof_cont`, `Cc_continuousAt`, `Cc_continuousOn_gap` | the constants are uniform on a neighborhood of each N₀, not on a whole compact interval; the lift of the plane curve to x; the glue χ(y); that E1–E4 are the field equations |
| 86 | proved in Lean | `EchoFreePole.lean`: `one_sub_rpow_bound`, `theta_deriv`, `theta_resonance`, `theta_bound`, `theta'_bound`, `EPhi_abstract`, `forced_bound`, `rderiv_forced`, `coe_Ppoly`, `coe_Epoly`, `coeff_Eser_congr`, `Eser_trunc_low`, `Eser_trunc_k`, `tt_trunc_zero`, `sq2_trunc_zero`, `Eser_trunc_high`, `Pv_deriv`, `eval_Ppoly`, `eval_Epoly`, `Epoly_coeff`, `Epoly_resid`, `Pv_bound`, `tail_bound`, `echoA_cont_le`, `pole_one`, `coeff_trunc_high`, `pole_consts_cont`, `Bpole_cont`, `pole_bound_at`, `pole_limit` | Dulac's normal form itself is not proved and not needed: the statement of step 3 is proved through the reference curve |
| 87 | proved in Lean | `EchoFreePole.lean`: `normalFormData_Cc`, `echoFree_zeros_center` (with `EchoFreeZero.echoFree_zeros`, `echoFree_rsq`) | the lift to x and the glue χ(y) (done in rows 97–99); E1–E4; that the plane solution's smoothness at the cone is the smoothness of the field (C = 0 is the plane statement of `center_curve_deviation`) |
| 88 | proved in Lean | `NKBindForm.lean`: `Co`, `OddCo`, `coordL`, `unitV`, `coordL_unitV`, `norm_unitV`, `rowF`, `blockOp`, `blockOp_apply`, `coordL_blockOp`, `blockOp_of_zero`, `dl`, `XPoly`, **`idfin_XPoly`**, `chebPoly_apply_op`, `XPoly_out`, `reflCo`, `coordL_refl`, `reflOdd_unitV`, `rowF_refl`, `blockOp_refl`, **`XPoly_refl`**, `blockCo`, `mem_blockCo`, `blockCo_odd`, `blockCo_refl`, **`hXout_of_form`**, `coordX`, `blockOpX`, `blockOpX_coe`, `XhPoly`, `XhPoly_differentiable`, **`XhPoly_real`**; `NKBindNorm.lean`: `opNorm_le_columns_XP`, `blockOp_unit`, `norm_blockOp_unit_le`, `XhPoly_unit_le`, `blockOpX_of_zero`, `XhPoly_out`, `norm_uXP`, **`XhPoly_norm_le`**, `XhPoly_unit_eq`, **`XhPoly_diag_le`**, `norm_a_le_one_add`, **`hXA_of_cols`**, `mult_A`, **`hXAd_of_cols`** | the stored matrices (`Mat`, `nX`); `hXAcol` (the weighted column sums of the block at each real `e` are at most `XA`; for every `f` the harmonics outside the block need `XA ≥ 1 + e`, finding 1) |
| 89 | proved in Lean (identifications named) | `NKBindCol.lean`: `TauFields`, `tauY`, `TauFieldsW`, `tauW`, `real_mem_Ell`, **`near_col`**, **`omega_col`**; `NKBindRes.lean`: `holo_FJ`, `fres`, `fres_holo`, **`B_F`**, `dGF`, `G_gap`, **`tau_F`**, `bound_prog_gen`, **`res_col`**; `NKBindContr.lean`: `e_of_s`, **`contr_box`** | the node values (`hnode`, `hnodeW`, `hnodeR`), the norms of the real field at each `e` (`hflds`), `WideAt`, the float64 rounding of `X′(e_k)` (the term `20K·2.3e-16 …` of `tV`, `tF`) |
| 90 | proved in Lean | `NKBindOne.lean`: **`boxHypL_branch_smooth`**; `NKBindNums.lean`: `thetaOf`, `CosCheck`, `cos_of_check`, `ColNums`, `EllNums`, `FldNums`, `NodeRow`, `BoxNumbers`, `NodeArith`, `BoxNumbers.Check`, `NodeBd`, **`nodeNums_of_bd`**; `NKBindBox.lean`: `BoxConcl`, **`box_certificate`**; `NKBindJoin.lean`: **`box_join`** | every hypothesis with its program line: [lean/review/leanbind_table.md](../lean/review/leanbind_table.md) |
| 91 | proved in Lean | `StripDiagCR.lean`: `cd_of_partials`; `StripDiagInt.lean`: `diag_hasDerivAt`, `Hd_dir_one`, `Hd_dir_c`, `Jd_dir1`, `Jd_dirc`, `Kd_hasDerivAt`; `StripDiagGlue.lean`: `glue_horizontal`; `StripDiagBdry.lean`: `boundary_ode` | |
| 92 | proved in Lean | `StripDiagOp.lean`: `TopD_bound`, `TopD_lip`, `TopD_continuous`, `diag_fixed`, `diag_real`; `StripDiagHolo.lean`: `TopD_eq_Hd`, `TopD_eq_horizontal`, `TopD_holo`, `diag_ode`, `diag_main`; `StripDiagUniq.lean`: `diag_unique`; `StripDiagDecay.lean`: `diag_decay`; `StripDiagInst.lean`: `ZcR_ai_bound`, `aC_*`, `cone_solution_data`; `StripDiagInst1.lean`: `Z1R_ai_bound`, `f1_solution_data` | `f_c` as the center's solution of the plane system (1): not in Lean |
| 93 | proved in Lean | `StripDiagStep3.lean`: `cone_solution`, `top_real_spread`, `step3_closed`, `step3_difference`, `cone_agrees_lower` | the factor `p` of `f_c = p h` and Theorem 1 step 1: not in Lean |
| 94 | proved in Lean | `NKHypGrow.lean`: `Pair`, `bd_exp_sub_one`, `pair_c`, `pair_W`, `pair_Z`, **`grow_pairs`**, `grow_step`, **`grow_bounds`**, **`grow_real`**, `tendsto_iterate_of_lip`, `norm_tt_sub`, **`bop_mult_near`**, `ball_bounds`, `res_bound`, **`nodeBd_of_numbers`**, `nodeBd_fixed`, **`nodeNums_of_node`**, `fieldContrE_of_lip'`, `fieldContrE_node` | `hdE` (`change`, nk_box.py:91: the rows of the midpoint field and the radius of its enclosure; not reproduced), the slope test of `grow` (not used: the existence of `E′` is the contraction in the base norm), the values at the nodes |
| 95 | proved in Lean (values at the nodes named) | `NKHypGrow.lean`: `NodeD`, `NodeOK`, `NodeQ`, `FldCover`, **`cell_norms`**, **`cell_key`**, **`flds_of_nodes`**, **`hF_of_nodes`**, `tauFields_of_norms`, **`hXAcol_of_nodes`**, `norm_a_le_odd`, `norm_a_cell`, `colsum_move` | `NodeOK` (fields at one point: ball arithmetic), `hEball`, `ykx` |
| 96 | proved in Lean (`hcurv` and the parity lemma not done) | `NKHypGrow.lean`: **`cnums_ellipse`**, **`ellipse_fields`**, **`hnum_ellipse`**, `EllData`, `hC_hnum_of_data`, `norm_HopT_le`, `norm_AopC_near`, `norm_AderC_near`, `norm_Bder_le_C`, `norm_chebPolyC_sub_le`, `chebPolyC_gauge`, `NodeS`, `NodeSigOK`, **`cell_sigma_at`**, `norm_XPoly_colY_le`, **`hW_of_nodes`**, `nodeBd_of_ok`, **`box_certificate_nodes`** | `hcurv`, `hXA1` (the parity lemma), `hnode*`, `hnM`, `hdE`, `hEball`, the values at the nodes and the ellipse numbers; the instance for boxes 1, 2 |
| 97 | proved in Lean | `EchoFreeLiftAlg.lean`: `lift_M`, `lift_eqs`, `hasDerivAt_qw`, `hasDerivAt_lift`; `EchoFreeLiftX.lean`: `qw_bounds`, `hq_bounds`, `x_along_curve`, `inv_anti`; `EchoFreeLiftGlue.lean`: `eqs_solve`, `glue_solves`; `EchoFreeLiftSol.lean`: `fld_dpx`, `formula_solves`, `series_eq_formula`; `EchoFreeLift.lean`: `lift_core`, `exists_solution_to_cone` | that E1–E4 and M = 0 are the Einstein–scalar equations |
| 98 | proved in Lean | `EchoFreeLiftZero.lean`: `valid_zero`; `EchoFreeLiftSmooth.lean`: `contDiffOn_ev`, `solves_smooth`; `EchoFreeLiftCone.lean`: `psi0_eq`, `exists_r0`, `Xt_hasDerivAt`, `Xt_strictAnti`, `X_eq_Xt`, `inverse_near`, `psi0_dpx`, `solvesAt_limit`, `tilde_contDiffAt`, `tilde_solvesAt_ne`, `solution_smooth_at_cone`; `EchoFreeLiftFlat.lean`: `taylor_lim`, `flat_zero`; `EchoFreeLiftConv.lean`: `converse_smooth`, `smooth_extension_of_Cc_zero`, `smooth_iff_Cc_zero` | analyticity of the fields; the converse for C^K from the left only; the equation for s = ψ/w at w = 0 as a pointwise identity (the cone point is reached by continuity of the C^∞ fields) |
| 99 | proved in Lean | `EchoFreeLiftThm.lean`: `coneSolution_of_Cc_zero`, `theorem1_in_x` | that E1–E4 and M = 0 are the Einstein–scalar equations; analytic in place of C^∞ |
| 100 | proved in Lean | `NKHypDE.lean`: `rowW`, `tailW`, **`dE_bound`**, `etaP`, `hc_eq`, **`hc_ratio`**, `DEnum`, `dEprog`, `DEHyp`, `qmov`, `qmov_bd`, `dE_arith`, `etaP_nonneg`, `one_add_pos`, `coef_Hop_hc`, `norm_hc_real_le`, `hc_real_ne`, **`dE_node`**, `norm_hc_le`, **`dE_ell`**, `dEell`, `lowB`, `EllData2`, `dE_ell_of`, **`ellData_of_data2`**, `NodeD2`, `NodeS2`, `NodeOK2`, `NodeSigOK2`, `node_facts`, **`nodeOK_of_ok2`**, **`nodeSigOK_of_ok2`** | `E_mid`, `row`, `out`, `eps`, `η_max` (values at one point: the stored midpoint of `E` and the enclosure of `change`), `qmov ≤ 2 eps` (the program computes `q`, the Lipschitz constant of `Q` on the ball, not the secant `qmov`; on the stored far norms of boxes 1, 2 the ratio `qmov/eps` is at most 0.043 and 0.071) |
| 101 | proved in Lean | `NKHypCheck.lean`: `BoxNumbers.CheckP`, `BoxNumbers.Check.toCheckP`; `NKHypParity.lean`: `Podd`, `coef_Podd`, `norm_sigma_le`, `norm_Podd_le`, `Podd_of_odd`, `Ppi`, `thetaX_Ppi`, `norm_Ppi_le`, `Ppi_eodd`, `XhP`, `XhP_differentiable`, `XhP_real`, `XhP_norm_le`, `Ppi_symm`, `q_odd`, `q_even`, **`hXA_odd`**, **`hXAd_odd`**, the copies `cell_keyP`, `flds_of_nodesP`, `hF_of_nodesP`, `hXAcol_of_nodesP`, `hC_hnum_of_numbersP`, `hC_hnum_of_dataP`, `cell_sigma_atP`, `hW_of_nodesP`, `nodeBd_of_okP`, **`box_certificate2`** | `hAf : 1/√(1 + wlow²) + ef ≤ XA` (the program has `Af` per node from `w0/k` and `e0 + de` and takes `XA ≥ Af`; the box-wide form is stronger) |
| 102 | proved in Lean | `NKHypCurv.lean`: `unit_smul`, **`second_diff_cauchy`**, `norm_a_near_c`, **`hXA_odd_c`**, `cell_norms1`, **`reach_at`**, `hmemBox`, `linF`, `Kt`, `Fmap_eq`, **`hcurv_of_nodes`** | `r₂` with `r < r₂ < R′`, `r₂ < wlow`, `harith`; the node rows at the reach `R′ ≥ r₂` (the program's `curvature` takes `r₂` from 0.02 to 2.5 and does not store `R′`); `Gn` bounds `G` over the whole reach `y1 + R′`, so it is at least the program's `G` at `r₂` |
| 103 | proved in Lean | `NKHypDE.lean`: `tp_mono`, `qb_le_qbT`, **`hEball_of_data2`**; `NKHypNodes2.lean`: **`box_certificate_nodes2`** | see section 3; an instance for boxes 1, 2 needs the numbers of `NodeOK2`, `NodeSigOK2`, `EllData2`, `aw`, `mv`, `kk`, `r₂`, `R′` (not stored) |
| 104 | proved in Lean | `MainEchoFree.lean`: `theorem1`, `flat_einsteinScalar`, `flat_echoFree`, `flat_not_echoFree`, `planted_not_einsteinScalar` | that the four equations of `EinsteinScalar` are the Einstein–scalar equations (checked in `check_leanmain.py`); smoothness of the metric at r = 0 in r (only analytic profiles in x) |
| 105 | proved in Lean | `MainEchoFreeLemmas.lean`: `hamiltonian_eq`, `slicing_eq`, `momentum_eq`, `wave_eq`, `good_of_cone`, `center_clause`, `K_const`, `analyticAt_ev` | the same |
| 106 | proved in Lean | `NKFiveChain.lean`: `chain_mono`, `exists_box`, **`chain_branch`**; `NKFiveCert.lean`: **`certificate_real_smooth_chain`**, **`certificate_poly_numbers_smooth_chain`** | as rows 53 and 73 to 75, once per box: `BoxData.Encl`, `BoxData.Cont`, the continuity of `F` at the zeros, `BoxHypN`, the `ω` lists, real coefficients, the `Y` parts of the distances (`yGap`); `Nums.check`, `Joined`, `floor`, `r < 1` and the `ω` gaps are hypotheses of the list theorem and decided by the kernel for the stored boxes (row 107) |
| 107 | proved in Lean | `NKFiveNums.lean`: `cover5`, `control_join45_radius_not`, `control_join45_delta_not`, `control_end174_not`; `NKFiveFinal.lean`: `box_r_lt_one5`, **`certificate5_poly_numbers_smooth`**, **`certificate5_poly_numbers_smooth_D`** | the hypotheses of `certificate_poly_numbers_smooth` with one more box of each kind (`h₅`, `hω₅`, `hr₅`, `yGap45`); `box5.R` is the printed `R` plus one unit; Lean's larger `τ` does not raise it (row 108) |
| 108 | proved in Lean (rational arithmetic) | `NKStored.lean` (made by `tools/gen_nk_numbers.py`): `box5_check`, `delta45_joined`, `control_box5_center_not`, `control_box5_inverse0_not`, `control_box5_Z_edge_not`, `control_box5_R_big_not`, `control_box5_r_big_not`; `NKCenterData.lean` (made by `tools/gen_nk_centers.py`): `floor5`, `omega_gap45`, `control_gap45_not`, `yBudget45_pos`; `NKBoxNumbers.lean` (made by `tools/gen_nk_box_numbers.py`): the `b5_*` theorems and `yDist45_le` | the same as for boxes 1 to 4: `B` on the ellipse and the shift of the nodes (rows 75, 77), `τ` at the larger radius, the `Y` part of the distance (hypothesis `yGap45`) |
| 109 | proved in Lean | `HorizonExponent.lean`: `Phi_hasDerivAt`, `Pf_periodic`, `Pf_bounded`, `ode_full`, `hom_form`, **`K_form`**, **`K_bounds`**, **`free_form`**, `rate_bounded`, `rate_zero`, **`exponent_bounded`**, **`exponent_unique`**, **`one_add_eps`**, **`mean_g_eq`**, **`mean_nonneg`** | `x < 1` (a number of the note, not a consequence of the equations); that the real `g`, `K`, `m` are these periodic limits (row 111 covers the ODE part of that step) |
| 110 | proved in Lean | `HorizonExponent.lean`: `expA_period`, `shift_hom`, **`periodic_unique`**, **`m_decomp`**, `diff_hom`, `note_form`, `eps_mul`, **`eps_neg_iff`**, **`eps_zero_iff`**, **`eps_gt_neg_half`**, **`eps_nonneg`**, **`eps_pos`**, `slope_sq_integrable_gen`, **`slope_sq_integrable`**, **`horizon_exponent`** | `x < 1`; the free part is not 0 (`m ≠ m_P`); at `n/2 − 1 + ḡ = 0` (`D = 4 − 2x`) the forced equation is resonant and has a periodic solution only if `∫ p/E = 0` (row 112); the echoing solutions have `∫₀ᵀ p/E = 0`, since `p (s + T/2) = −p s` and `g (s + T/2) = g s`; row 115; that `1 + ε` is the exponent of the field itself is row 114 |
| 111 | proved in Lean | `HorizonPerturbed.lean`: `ode_half`, `int_abs_le`, `int_pert`, `perturbed_form`, **`perturbed_bounded`**, **`perturbed_unique`**, **`perturbed_bounded_K`** | that `g` and `p` of the real solution converge to periodic functions with `δ`, `δ₂` integrable (a rate `1/K` is, since `K ≥ c exp ((1 − ḡ) s)`; the rate itself is not proved); that the free part of the numerical solution is not 0; the forcing of `m` is perturbed in row 113 |
| 112 | proved in Lean | `HorizonResonant.lean`: `forced_full`, `res_E_periodic`, `res_E_bounds`, `res_h_periodic`, `res_h_continuous`, `res_int_h`, `res_form`, **`resonant_periodic_iff`**, **`resonant_linear`**, **`resonant_unbounded`**, **`resonant_log`** | `n ≠ 0`; the resonance `n/2 − 1 + ḡ = 0`; the echoing solutions have `∫₀ᵀ p/E = 0`, since `p (s + T/2) = −p s` and `g (s + T/2) = g s`; row 115, so the logarithm does not occur in them (`review/check_leanhorizon2.py` shows it for a sample without the symmetry) |
| 113 | proved in Lean | `HorizonRate.lean`: `Eint_*`, `var_const`, `exp_int_le`, `grow_of_g_le`, `delta_bound`, **`delta_integrable`**, `delta_int_le`, `int_c_sub_rate`, `K_form_rate`, **`rate_K_bounds`**, `Eint_form`, `E_K_eps`, `Elo_pos`, `Elo_le_Ehi`, **`E_K_bounds`**, `forced_tail`, `tail_F_bound`, `rate_C_nonneg`, `w_deriv`, `w_f_bound`, `two_sided_of_close`, `exp_tendsto_zero`, `exp_small`, **`w_limit`**, **`w_bound_lt_one`**, `E_grow_neg`, **`m_limit_neg`**, `w_abs_le`, `exp_int_pos`, `tail_F_bound_up`, **`w_bound_gt_one`**, **`w_bound_eq_one`**, `abs_tendsto_of_lower`, **`m_neg_diverges`** | the growth `K ≥ c exp (a s)` (a rate `C/K` alone is not enough: counterexample in the docstring); the rate `C/K` of `g − γ` and `p − pP`; `mP` bounded (`Bm`); `B` bounds `Pf`; for a general `p` the bound `Bm` is of order `1/\|ε\|` near `ε = 0`, but not for a `p` that changes sign after half a period; for `ε > 1` the free part cannot be read from sizes |
| 114 | proved in Lean | `HorizonField.lean`: `exp_tail`, `integrable_of_exp_dom`, **`ftc_tail`**, `K_pos_of_lo`, **`dist_bounds`**, **`dist_K_bounds`**, `Kpow_bounds`, `K_div_pow`, **`field_upper`**, `abs_int_eq_int_abs`, **`field_lower`**, `const_sign`, **`horizon_field`** | `x < 1`, `2 < D`, `ε < 1` (`D < 6 − 4x`); `\|A\| ≥ A₀ > 0` uniformly in `τ` (the free part's amplitude, `hA`); the constants of the lines the same for every `τ` (`hB`, `hBm`, `hW₀`, `hgrow`, ...: by the periodicity of the echo in `τ`, assumed); `ln r ≥ ℓlo` on the ray (`hℓlo`); `Kr`, `μr` continuous in `τ`; for `ε ≥ 1` (`D ≥ 6 − 4x`, `D ≥ 6` at `x = 0`) a part of size `y^(1+ε)` cannot be read from sizes and the note's sentence for those `D` needs the smoothness of the corrections in `y`, not proved |
| 115 | proved in Lean | `HorizonFlip.lean`: `Ea_pos`, `Aint_hasDerivAt`, `Ea_hasDerivAt`, `Ea_continuous`, `Ea_zero`, `Ea_shift`, `Jint_hasDerivAt`, `Jint_continuous`, `Jint_shift`, `mA_hasDerivAt`, `mA_zero`, `mA_anti`, `anti_unique`, `Aint_abs_le`, `Jint_abs_le`, `mA_bound`, **`antiperiodic_solution`**, **`anti_is_periodic_unique`**, **`anti_forces_p`**, `res_E_period_h`, `res_int_zero`, **`res_flip_periodic`**, **`res_flip_bounded`** | `g` continuous and `h`-periodic, `p` continuous and antiperiodic; `P`, `Ag` bound `\|p\|`, `\|1 − g − n/2\|` on the whole line. That the real `p` is antiperiodic is the sign change of φ after half an echo (notes/CAUCHY_HORIZON.md §3), a property of the solutions, not an ODE fact; the converse `anti_forces_p` shows it is also necessary. `check_leanhorizon3.py` controls: `p` with an added even harmonic has no antiperiodic solution and, at the resonance, `∫₀^{2h} p/E ≠ 0` and `m` grows (the logarithm) |
| 116 | proved in Lean | `HorizonFieldFlip.lean`: **`horizon_field_flip`** | those of `horizon_field` (`hx`, `hε1`, `hgrow`, `hrate`, `hratep`, `hA`, `hAlim`, `hℓlo`, ...) and the uniform bounds `hAg`, `hP`, `hW` |
| 117 | proved in Lean | `HorizonFieldFlip.lean`: **`uniform_bound_ps`**, **`uniform_bound`**, `counterF_bound_pos`, **`pointwise_bound_not_enough`**, `W_uniform`, `P_uniform`, `Ag_uniform`, `Pf_uniform`, **`horizon_field_flip_uniform`**, `rayℓ_continuous`, `rayℓ_nonneg`, `exp_ray`, `ray_nonneg`, `rayℓ_hasDerivAt`, `instμ_continuous`, `instPh_hasDerivAt`, `mA_zero_data`, **`capstone_instance`**, **`capstone_instance_uniform`**, `forcedP_continuous`, `forcedP_anti`, `forced_mean`, `forcedB_pos`, `forcedB_hasDerivAt`, `forcedB_periodic`, `forcedU_hasDerivAt`, `exp_forcedU`, `forcedU_continuous`, `forcedKr_eq`, `forcedℓ_nonneg`, `forced_ray_nonneg`, `forcedℓ_hasDerivAt`, `forcedKr_continuous`, `Ea_const_continuous`, `forcedμ_continuous`, `forcedPh_hasDerivAt`, `forced_mP_ne_zero`, **`capstone_instance_forced`** | for all `τ` (not only `τ ≥ τ₀`) the data are periodic and jointly continuous; `hgrow`, `hrate`, `hratep`, `hAlim`, `hA` stay hypotheses. The first instance has `pP = 0`, so `mA = 0` and it tests the free part, the rate, the ray and the constants, not the forced part. `capstone_instance_forced` has `pP ≠ 0` and `mA ≠ 0`; it takes `γ` constant (`b ≠ 1` carries `2 pP² − γ`) so that `K` and the ray stay explicit |
| 118 | proved in Lean | `NKMajorant.lean`: `two_mul_choose_two`, `term_le`, `sec_summable`, **`curv_scalar`**, **`curv_scalar_bound`**, **`curv_scalar_factor_sharp`** | `sₖ ≥ 0`. `check_leancurv2.py` controls: the factor `1` fails on `s = (0, 0, 1)`, `r = 0` and on random series (`--mutate=factor1`); `bounds` with a wrong direction of the replacements fails |
| 119 | proved in Lean | `NKMajorant.lean`: `diagDeriv_apply`, `hasFDerivAt_diag`, `norm_diagDeriv_apply_le`, `diagDeriv_zero_apply`, `diagDeriv_sub_zero_le`, `summable_deriv_majorant`, **`hasSum_fderiv_series`**, **`second_diff_series`**, **`second_diff_C`**, **`second_diff_power_series`**, **`one_direction_not_enough`** | `W` complete; the hypothesis is on the `k`-linear maps. Compares `Df(x)` with `Df(x₀)` at the center only, as `hcurv` does; the two-point form `‖Df(x) − Df(y)‖ ≤ S″(r) ‖x − y‖` is not proved. `check_leancurv2.py`: exact norms of the `k`-linear maps of random polynomials on `ℓ¹` (the `eᵢ` are extreme points), the bound holds for the given and the symmetrized maps; `--mutate=one_direction` (the norm of `h ↦ p₂(h, h)`) fails |
| 120 | proved in Lean | `NKMajorant.lean`: `mulMap_apply`, `norm_mulMap_le`, `mulTerm_diag`, `norm_mulTerm_le`, `mulSeries_diag`, `norm_mulSeries_le`, `norm_diag_le`, `hasMaj_add`, `hasMaj_const`, `cauchy_nonneg`, `cauchy_mul_pow`, `hasSum_cauchy`, **`hasMaj_mul`**, **`hasMaj_tsum`**, `hasMaj_smul`, `hasMaj_mono`, `cpow_nonneg`, `hasSum_cpow`, **`hasMaj_pow`**, `expMaj_summable`, `hasSum_expMaj`, **`hasMaj_exp`**, **`second_diff_maj`**, **`hasMaj_inv_affine`**, `hasMaj_algebraMap` | `A` is commutative (the algebra of fields is); `‖1‖ = 1` for powers and exp. The rule for the factor `1/(a + iμw)` is for a linear form `δ` (the `ω`-coordinate) and is stated for the scalar function; `hasMaj_algebraMap` and `hasMaj_mul` put it in the algebra. **What is not proved**: that the fields `Y`, `c`, `W`, `Z`, `G`, `E` of the certificate are built from these rules (that `E` and `c = c₀ exp(ρ dE/2)` have a majorant is row 121 plus the construction of the series of `E` as a fixed point of `Φ_e` in `S^ρ`); `hmaj` of row 122 stays a hypothesis. `check_leancurv2.py`: Cauchy product, `exp` coefficients sum to `exp F`, geometric coefficients (Gaussian rationals); `--mutate=product`, `exp_sum`, `inv_theta` fail |
| 121 | proved in Lean | `NKMajorant.lean`: `wE_sh`, `wE_one`, `wE_cE`, `wE_cp`, `wE_TE`, `cE_mono`, `cpE_mono`, `shE_mono`, `TE_mono`, `iSup_mul_iSup_mono`, `tsum_iSup_mono`, `cE_supS`, `cpE_supS`, `TE_supS`, `iterE_mono`, `wE_zero`, `wE_supS_le`, **`implicit_series`** | in `[0, ∞]`. The least solution is the one `grow` reaches by iteration from `0`. That the coefficients of the field `E` are bounded by those of this series, and that `step` of `grow` has the form `Φ` with `φᵢⱼ ≥ 0` (the expansion of `maj`, `exp`, `Z(d)` in `d` and `Y + t`), are not proved. `check_leancurv2.py`: iterates of `E = a + bt + cE² + gE³` on truncated series; `--mutate=implicit` (a `D` below the least fixed point) fails |
| 122 | proved in Lean | `NKHypCurv2.lean`: **`hcurv_of_majorant`** | `hmaj` (the majorant of `X′K` at the nodes) is a named hypothesis; so are the others of `hcurv_of_nodes` except the two it replaces. `check_leancurv2.py`: the text of `nk_point.py`'s `curvature` is `2 (sup(x) − s0 − x s1)/(x − r)²` with `s0 = XA·G (1 − 1e-12)`, `s1 = XA·slope`; `--mutate=prog_two`, `prog_s1` fail |
| 123 | proved in Lean | `NKMajorantFix.lean`: `re_summable`, `norm_le_of_hasMaj`, **`fixed_point_majorant`**, `fmaj_id`, `fmaj_const` | `FMaj` is a definition (the form of the field's equation); proved for the field in row 134. `check_leancurv3.py` `fix_iter`, `fix_test`, `fix_low`: signed polynomial `F`, the iterates and their differences are bounded coefficientwise by `iterE`; a `D` below the least fixed point is refused (`--mutate=D_low`, `--mutate=diff` fail) |
| 124 | proved in Lean | `NKMajorantGrow.lean`: `ev2_eq`, `ev2_cs`, `ev2_tV`, `ev2_dV`, `ev2_geom`, `ev2_xm`, `stepPoly_map`, `w_inv_mul_lt`, `growStep_real`, `growStep_eq`, **`grow_step_series`**, **`grow_test_hyp`**, **`grow_least_solution`** | `de = 0` only (as `curvature` calls `grow`); `eta` is any number `≥ 0` (the program's `1e-12 base`). `check_leancurv3.py` `grow_series`, `grow_text`: the program's step done on series in `(t, d)` with exact fractions has every coefficient `≥ 0` and equals the program's value; `--mutate=step_sign`, `grow_k`, `prog_text` fail |
| 125 | proved in Lean | `NKHypCurv3.lean`: **`hasMaj_clm`**, `hasMaj_clm_self`, **`hasMaj_tight0`**, **`hasMaj_linear`**, `cpow_delta`, `cauchy_delta`, **`hasMaj_opfam`**, `hasMaj_congr` | |
| 126 | proved in Lean | `norm_Tk_le`, `hasSum_Tfam`, `coef_Tfam`, `re_add_ne`, `den_ne`, **`Aop_split`**, **`Bop_split`**, **`hasMaj_Tfam`** | `ω₀` with `Re ω₀ ≠ 0`; `B` bounded by `1/ρ` only for real `ω` (used in `hasMaj_zfun`). `check_leancurv3.py` `ops` (exact Gaussian rationals); `--mutate=split_a`, `ops_theta` fail |
| 127 | proved in Lean | `cSer_sum`, `cSer_zero_ge`, `ySer_sum`, `vSer_sum`, `zSer_sum`, `gSer_sum`, `kSer_sum`, `cOf_add`, **`hasMaj_cfun`**, `hasMaj_yfun`, **`hasMaj_zfun`**, **`hasMaj_gfun`**, **`hasMaj_kfun`**, `cauchy_zero`, `curvSer_zero`, **`curvSer_sum_le`**, `norm_omegaL_le`, `norm_yL_le` | the norms `n["Y"], n["c"], n["Z"], n["G"]` are upper bounds of the center's (hypotheses of row 129). `check_leancurv3.py` `chain`; `--mutate=tight0` fails |
| 128 | proved in Lean | `fieldD_fix`, **`field_majorant`** | `BallContr` is a hypothesis; `FMaj` is proved in row 134 |
| 129 | proved in Lean | **`hasMaj_gK`** | the norms at the centers are named hypotheses |
| 130 | proved in Lean | **`hcurv_of_nodes3`** | `FMaj` in `hnode`: discharged in row 135 |
| 131 | proved in Lean | `NKMajorantCalc.lean`: `cauchy_coeff`, `OkP.add`, `OkP.mul`, `HasMajP.nonneg`, `hmP_mono`, `hmP_congr`, `hmP_add`, `hmP_mul`, `hmP_const`, `hmP_clm`, `OkP.C`, `OkP.sub_le`, `okP_sub_of_hm`, `blk_const`, `blk_lin`, `blk_id`, `blk_add`, `blk_clm`, **`blk_mul`**, `hasMaj_drop0`, `Tfam_zero`, `okP_kone`, **`blk_op`**, `cpow_coeff`, `OkP.pow`, **`hmP_pow_sub`**, `exp_sub_one_hasSum`, `xm_row`, `xm_double`, `xm_col`, `coeff_xmP`, `okP_xmP`, **`hmP_exp_sub`**, `xmP_zero`, **`blk_exp`**, `blk_congr` | `check_leancurv3.py` `expdiff` (exact: `\|coefficient k of exp f − exp g\| ≤ (xm S − xm S′)_k`); `--mutate=expdiff` fails |
| 132 | proved in Lean | `uMulC_apply`, `norm_uMulC_le`, `norm_Ldop_le`, `norm_smul_id_le`, **`blk_Ffun`**, `Phi_eq_Ffun` | the constants `ē`, `τ̄` of `blk_Ffun` are upper bounds of `e`, `e₁ e` (one `grow` serves every node) |
| 133 | proved in Lean | `sumHom_apply`, `okP_C_mem`, `sum_C`, `okP_X`, `sum_X`, `sum_kone`, `sum_xmP`, `sum_tgt`, `ps_ball`, **`ps_unique`**, `wE_mono_t`, `re_TE_sum`, **`re_TE_eq`** | `check_leancurv3.py` `bridge` (exact fractions: the coefficients of `Σ φᵢⱼ Xⁱ Eʲ` are those of `stepPoly` of the atoms); `--mutate=bridge_kone` fails |
| 134 | proved in Lean | `norm_P0_le`, **`fmaj_field`** | |
| 135 | proved in Lean | `NKHypCurv4.lean`: `fix_of_ballContr`, **`hcurv_of_nodes4`** | `BallContr`, the norms `‖Y₀‖ ≤ n["Y"]`, `‖c₀‖ ≤ n["c"]`, `‖Z₀‖ ≤ n["Z"]`, `‖G₀‖ ≤ Gn`, `‖E₀‖ ≤ n["E"]`, `‖L ∘ A_e(ω)‖ ≤ XA`, `htest`, `Sup`, `s0`, `s1 ≤ XA · slopeG`, `harith` are named hypotheses |
| 136 | proved in Lean | `NKMajorantSlope.lean`: `lowH_cs`, `lowH_tV`, `lowH_dV`, `lowH_geom`, `lowH_xm`, `stepSeries_low`, `stepPhi_10`, `stepPhi_01`, `stepPhi_10_eq`, `stepPhi_01_eq`, `supS_iterE_fix`, `fix_one_ge`, `cauchy_one`, `cSer_one_ge`, `curvSer_one_ge`, `stepPhi_10_real`, `stepPhi_01_real`, `wE_supS_bound`, **`slope_le`** | `check_leancurv3.py` `slope` (exact: `φ₁₀ = f (Y + e r Z z)`, `φ₀₁ = q`; the text of `slope`; `XA slope ≤ curvSer 1`); `--mutate=slope_q` fails |
| 137 | proved in Lean | `NKHypCurv5.lean`: **`fix_dist_le`**, **`recenter`**, **`recenter_ball`** | `check_leancurv4.py` `recenter` (exact fractions: affine maps on the line, the ends of the image of `B(E₀, ε₁ − d₀)`), `need_rad` (the program's test `step(0) < (1 − q) ε₁` does not suffice); `--mutate=rad_weak`, `d0_half` fail |
| 138 | proved in Lean | `res_at_node`, **`node_at_center`**, **`fields_at_center`** | `hrad` is not in the program: `NodeOK` asks `step(0) < (1 − q) ε₁`. The check `check_leancurv4.py` `reach` (`\|T_k(x) − T_k(x′)\| ≤ min(2, k²\|x − x′\|)`, exact; a node whose `y1` is 1/1000 too small is refused: `--mutate=reach_small`, `cheb_bound`) and `norms` (the positive scalar model of `grow`, the text of `grow` run on scalars: the center's `E, Y, c, Z` are at most `grow`'s; a norm 1/1000 too small is refused: `--mutate=norm_1000`) |
| 139 | proved in Lean | **`hXA_of_nodes`** | the column sums at the nodes (`xa0`) are values at one point, named hypotheses |
| 140 | proved in Lean | **`hcurv_of_nodes5`** | `check_leancurv4.py` `lean` (no `sorry`, `hrad` is one text in two theorems: `--mutate=lean_sorry`, `hrad_text`) |
| 141 | proved in Lean | `NKHypCurv6.lean`: **`fixed_point_majorant_c`** | a copy of `fixed_point_majorant`; the two lines that use the ball are changed. `check_leancurv4.py` `shift` (exact: the iterates from `E₀` stay in the node's ball under the program's test alone, `--mutate=shift_out` fails) |
| 142 | proved in Lean | `fieldD_fix_c`, `field_majorant_c`, `fix_of_ballContrC` | |
| 143 | proved in Lean | `hasMaj_gK_c`, `hcurv_of_nodes3_c`, **`hcurv_of_nodes4_c`** | copies of rows 129, 130, 135 |
| 144 | proved in Lean | **`ballContrC_of_nodes`** | the checks of row 138 (`reach`, `norms`) apply |
| 145 | proved in Lean | **`hcurv_of_nodes6`** | `check_leancurv4.py` `lean` (no `sorry`, no `hrad` in `NKHypCurv6.lean`) |
| 146 | proved in Lean | `NKHypNodes3.lean`: **`box_certificate_nodes3`** | `check_leancap.py` `text` (the program's `curvature` and the Lean's `harith`, `hs0`, `hs1`, `hSup`, `htest` are the same formulas), `tests` (the program's `grow` accepts planted nodes; a node with 3 times the norms is refused: `--mutate=test_fail`), `harith` (the Lean's threshold with the node's own norms is at most the program's `C`; `C` one part in 1000 lower is refused: `--mutate=C_low`; `s0_big`, `s1_big`, `sup_small`), `nodes` (**finding**: at the box-wide extremes the threshold is above the program's `C`, +0.70% on planted nodes, +2.18% on the 61 samples of box 5 with `--box5=DIR`), `lean` (no `sorry`, `hcurv_of_nodes6` and none of the merged names: `--mutate=lean_sorry`, `lean_old_curv`, `lean_dup`) |
| 147 | proved in Lean | `ballContrC_zero`, `hcur_inf_of_majorant` | `check_leancap.py` `point`: the planted center at `e = 0` (the same formulas) |
| 148 | proved in Lean | `hcur_inf_of_tests`, **`certificate_point_tests`**, **`certificate_inf_tests`** | `check_leancap.py` `point` (`--mutate=C_low` breaks it too); `hXA`, the norms at the center and the certificate's `hres`, `hcon` are values at one point, named hypotheses |
| 149 | proved in Lean | `fixed_point_majorant_of_c` | |
| 150 | proved in Lean | `ModeShift.lean`, `ModeShiftReal.lean`: **`Curve.shift_lin`**, `Curve.err_ds`, `shift_lin_real` | `check_leanshift.py` (`--mutate=sign\|gauge\|coef`), `check_leanshift.py converse` (`--mutate=drift\|metric`) |
| 151 | proved in Lean | `ModeShift.lean`: `Curve.shift_power` | `check_leanshift.py --mutate=rate` |
| 152 | partly | `ModeShiftModes.lean`, `ModeShiftOnto.lean`, `ModeShiftMult.lean`: **`Frame.onto`**, `Frame.inj`, `Frame.multiplicity_finrank`, with `Z0` as a hypothesis | the five conditions of `Z0` (row 153 derives two from `ν ≠ 1` and `ν ≠ εℓ`); analyticity of the modes in `z` |
| 153 | partly | `ModeShiftSeries.lean`: `Series.volterra`, **`series_onto`**, `series_inj`, `series_multiplicity` | `ODE0` (the ordinary differential equations in τ at `s = 0`); convergence of the series in `z`; `check_leanshift.py volterra` (`--mutate=weight\|index`) checks the recursion |
| 154 | proved in Lean | `ModeShiftSmooth.lean`: `Series.smoothBase` | a background `Back` over it |
| 155 | proved in Lean | `ModeShiftODE.lean`: `antideriv`, `ode1`, `ode_hom`, `const_of_smoothD` | `check_leanshift.py ode0` checks the kernel formula of row 156 with sympy (`--mutate=sign` exit 1) |
| 156 | proved in Lean | `ModeShiftODE0.lean`: **`Back.ode0`**, `pair_solve`, `pair_ker`, `psi_ker`, `ker_psi` | for `σ = 0` the pair does not decouple (not treated); that the exclusions are the note's is a reading of the proof, not a theorem |
| 157 | proved in Lean | `ModeShiftSmoothBack.lean`: `smoothBack`, **`smooth_multiplicity`**, `smooth_onto`, `smooth_inj` | a `φ ≠ 0`: a `φ` independent of `z` fails the heat equation, and a full `φ` needs the recursion of `φ` and `a` in `z` |
| 158 | partly | `ModeShiftConv.lean`: **`coeff_bound`**, `summable_radius`, `smooth_coeff_bound`; `check_leanshift.py conv` (`--mutate=Q` exit 1) checks the recursion's worst case | the bounds of the coefficients of the background and of `r = (δκ, σκp)` are hypotheses: `D` raises the weight of a coefficient by its index, so they need bounds on the mode's `τ`-derivatives, and that is not shown; analyticity of the modes in `z` is open |
| 159 | proved in Lean | `ModeShiftBack.lean`: **`Back.exists_of_data`**, `unique_of_data`, `existsUnique_of_data`, `Seq_unique`, `eqs_unique`, `equiv_eqs`, `sol_heat`, `sol_ds_a` | convergence of the series in `z`; that `φ₀`, `a₀` come from a solution with a regular center |
| 160 | proved in Lean | `ModeShiftNontriv.lean`: **`dataBack_multiplicity`**, `smooth_existsUnique`, `dataBack_unique`, **`cosBack_multiplicity`**, `cosBack_onto`, `cosBack_inj`, `cosBack_φ_ne` | the same two; the hypothesis `T φ₀ = ε φ₀` is the periodicity of the data, not a property of a given solution of the field equations |
| 161 | numerical evidence | `check_leanshift.py back` (`--mutate=eps\|weight\|sign` exit 1) | the Lean theorems of rows 159–160 are not derived from it |
| 162 | proved in Lean (generated) | `ModeShiftReactR.lean`: `R1_add`, `R1_smul`, `R1_zero`, `R2_add`, `R2_smul`, `R2_zero` | that `R1`, `R2` are the remainders of the equations: only the identities of row 163 show it |
| 163 | proved in Lean | `ModeShiftReact.lean`: **`Bg.rho1_eq`**, **`Bg.rho2_eq`**, `ds_ζ`, `ds_E`, `h_eq`, `e1_eq`, `D_ofNat` | surjectivity of `u ↦ (p, g)` at finite `e`; a general ring in place of a field; the existence of a background |
| 164 | proved in Lean | `ModeShiftReact.lean`: **`Bg.rho1_zero`**, **`Bg.rho2_zero`**, `lin_iff`, `shift_lin_zero`, `toCurve_AEq`, `heat0`, `e1_zero`, `E_zero`, `R1_jets_add`, `R1_jets_smul`, `R2_jets_add`, `R2_jets_smul` | that the e → 0 limit of the finite-`D` modes is the `D = ∞` modes |
| 165 | checked symbolically | `review/gen_react.py --src=../solver/newmath/mode_reaction_R.txt --check` (in `lean/`) (sympy; `--mutate=coef\|drop\|sign` exit 1) | the Lean proofs are not derived from it |
| 166 | proved in Lean | `ModeShiftTri.lean`: `sol_eq`, `tri_unique`, `tri_order`, **`tri_exists`** | convergence of the series |
| 167 | proved in Lean | `ModeShiftSurj.lean`: `aMap_spec`, `aeq_unique`, `a_vz`, `Sκ_fb`, `Sκ_D_fb`, `S_D_fb`, `aMap_S`, **`Phi_S`**, `Phi_tri` and the lemmas on `vz` (order in `X`) | the existence of a background with `ℓ S a = a`, `S φ = ε φ` |
| 168 | proved in Lean | `ModeShiftSurj2.lean`: `ker_T`, `ξ_T`, `ξ_onto`, `ker_bij`, `stage1`, `stage2`; `ModeShiftSurj3.lean`: `Delta_surj`, `Delta_inj`, `Phi_mem`, **`Phi_exists`**, **`Phi_unique`**, `Phi_order` | that `∂_τ` is onto in a given function space (a hypothesis `hd`, proved for the smooth functions in row 170) |
| 169 | proved in Lean | `ModeShiftSurj4.lean`: `Δg_surj`, `Δg_inj`, `coeff_Pg`, **`g_exists`**, **`g_unique`**; `ModeShiftSurj5.lean`: `gOf_spec`, **`mode_of_u`**, **`u_of_mode`** | convergence, regularity at the center, a class of `g` under the shift |
| 170 | proved in Lean | `ModeShiftSurj6.lean`: `ds_sEl`, `Tz_sEl`, `smoothF_diag`, `smoothF_nu`, **`smooth_u_of_mode`** | a background with `κ ≠ 0` at finite `e` |
| 171 | numerical evidence | `check_leanshift.py surj` (`--mutate=xi\|nokappa\|gauge\|kernel\|equiv` exit 1), at `e = 0` | the Lean theorems of rows 166–170 are not derived from it; finite `e` is not checked numerically |
| 172 | proved in Lean | `ModeShiftBgM.lean`: **`theta_mom`** | that the momentum constraint holds for a given background (rows 174–175 give it for the constructed one) |
| 173 | proved in Lean | `ModeShiftBgFix.lean`: `cg_add`, `cg_sub`, `cg_mul`, `cg_ds`, `cg_Tz`, `cg_sEl`, `cg_sc`, `cg_sh`, `cg_trans`, `cg_coeff`, **`fix_existsUnique`** | convergence |
| 174 | proved in Lean | `ModeShiftBg.lean`: **`phi_contr`**, `coeff_sEl_ds`, **`phi_fix_iff`**; `ModeShiftBg2.lean`: `T_einv`, `Sr_sEl`, **`exists_unique_Eqs`**, **`Eqs_equiv`** | convergence; regularity at the center; `e = 0` (excluded) |
| 175 | proved in Lean | `ModeShiftBg3.lean`: `mom_zero`, **`exists_FBack`** | the derivation of the `Bg` relations from the field equations (`mode_reaction_check.py`) |
| 176 | proved in Lean | `ModeShiftBg4.lean`: `T_cos`, `d_cos`, **`cos_FBack`**, **`cos_u_of_mode`** | convergence; regularity at the center |
| 177 | numerical evidence | `check_leanshift.py bg` (`--mutate=bgsE\|bgdiag\|bgmom\|bgeps` exit 1), at `e = 1/2` | the Lean theorems of rows 172–176 are not derived from it; other `e` are not checked |
| 178 | proved in Lean | `ModeShiftConvMaj.lean`: `sum_inv_sq`, `sum_inv_pow`, `split_term`, **`conv_bound`**, **`conv_class`**, **`quad_class`** | the five coupled sequences and the theorem of A_series_convergence.md section 4 |
| 179 | numerical evidence | `check_series_convergence.py` (`--mutate=momentum\|wave\|metric\|gain\|bound\|conv\|kappa` exit 1), `e` from 1/2 to 1/50 | the Lean theorems of row 178 are not derived from it; no stored solution at a real `D` |

Rows 19–29 were added on 23 November 2026 by a separate agent, from the status words in `notes/` and `proof/`. Their
Mathlib columns were not checked, except for rows 25–28, which #1308 judged on 20 December 2026 against Mathlib v4.34.1
(names checked in the sources under `lean/.lake/packages/mathlib/Mathlib/`, with the file given for the first of each
group).

Rows 40–51 were added on 20 December 2026 (#1311) from a survey of the results in `proof/*.md` and `notes/*.md` whose
status is *proved* or *checked symbolically* and that had no row: 61 results found, 17 already covered by rows 1–39, 22
gathered into these 12 rows, 22 not Lean-statable as stated (bespoke operator algebra, Borel-plane analysis, certified
computations, words). Their Mathlib names were checked in the sources of v4.34.1 (under
`lean/.lake/packages/mathlib/Mathlib/`). Effort and Value are the author's estimates, as for the other rows.

Rows 52–54 (#1329) formalize the fixed-point lemma behind the certificate for every real D ≥ 200 (proof/A_all.md §2, §3,
§7). `DSS/NKCert.lean` proves Lemma 2 in a complete normed space over ℝ or ℂ: with the three bounds on ‖X F(x₀)‖, ‖1 − X
F′(x₀)‖ and ‖X (F′(x) − F′(x₀))‖ and the two inequalities, F has exactly one zero in the closed ball. The proof is the
note's: G = x − X F maps the ball into itself by the mean value inequality along the segment in its boundary form,
contracts it by Z + Cr, and the finite rank makes X injective (an onto identity-plus-finite-rank operator is one-to-one:
`ker X ⊆ range (X − 1)`, which X maps into itself, finite dimension). `curv_of_second` derives the first-order bound
from the note's second-derivative bound. `lemma2_real` and `IsBranch.fixed_of_sym` give the reality statement without
using X (the reflected zero is a zero in the ball). `DSS/NKBox.lean` makes the bounds uniform in a parameter e and
proves that the zero is continuous in e, without compactness (every zero lies within R/(1 − Z − Cr/2) < r of the center,
so the zero at e lies in the ball at e′, where G contracts), that two boxes whose balls are nested at the shared end
have one branch, and that one box over a preconnected set has a preconnected set of zeros. `DSS/NKStored.lean` holds the
numbers of `nk_box1.json` to `nk_box5.json` and of the D = ∞ record, rounded outward (R, Z, C up and r down by one unit
of the last printed digit) by `lean/tools/gen_nk_numbers.py`, whose `--check` also finds each quoted distance in the
note that prints it; the kernel decides the inequalities and the joins, and each control (the stored `--mutate` values
of Z, a Z, R or r just too large) is decided false. `DSS/NKCertificate.lean` states the result: given the four boxes'
enclosures, the continuity of centers, inverses and F in e and the three stored distances, one continuous branch over e
∈ [0, 1/198] has a zero of F e for every real D ≥ 200 and for D = ∞, unique in its box's ball. What stays a hypothesis:
the enclosures (they come from python-flint computations in `nk_cert.py` and `nk_box.py`), the identification of F with
the map of §2–3, and the three printed distances. `DSS/NKWeighted.lean` adds Lemma 1's operator facts on the weighted ℓ¹
space (‖A(ω)‖ ≤ 1, ‖B(ω)‖ ≤ 1/ρ, norm = largest column).

Two boxes are glued by nested balls: the distance of the centers plus the smaller r is at most the larger r, which the
kernel decides at all three shared ends from the distances 6.3×10⁻¹⁹, 1.4×10⁻¹⁷ and 1.42×10⁻¹⁷
(`solver/inner_conv/data/nk_box_joins.csv`), and uniqueness in the larger ball gives equality. `nk_box_join.py` tests
the same.

Rows 61–63 (#1329) make the map F of the certificate for every real D ≥ 200 (proof/A_all.md §2, §3, §6, §7) a Lean
definition, so that only the numbers R, Z, C and the contraction of the field equation remain hypotheses of
`certificate`. `DSS/NKAlgebra.lean` builds the space of §2 for any positive submultiplicative weight: the finitely
supported coefficient families with the convolution product and the norm Σ|f_p|w(p) (`norm_mul_le'` is a finite
computation), and its completion, which Mathlib makes a complete normed commutative ℂ-algebra, so that `NormedSpace.exp`
is available; `norm_eq_tsum` shows that its elements are the families with finite weighted norm. `DSS/NKOps.lean`,
`NKMult.lean` and `NKMap.lean` define the operators of §2 and §6 as bounded monomial operators and prove their bounds
(for complex ω with Re ω ≠ 0 by 2 + 2|Im ω|/|Re ω|) and their derivatives in ω in the operator norm. `NKMap.lean`
defines F as the note writes it, with E the fixed point of Φ: `NKVolterra.lean` proves that this fixed point is unique
in the algebra with no estimate (if E − E′ vanishes below the power n then Φ(E) − Φ(E′) vanishes below n + 1, because
Φ(E) carries a factor u), so `Efix` is well defined; at e = 0 it is Y²/2 and F is differentiable with the note's
derivative (`hasFDerivAt_Fmap_zero`). For e > 0, `NKFixed.lean` proves that a parametric fixed point of a contraction is
differentiable, `NKField.lean` that under the contraction hypothesis F is differentiable with the note's derivative (d
solves the linearized equation) and continuous in e (H_e is only strongly continuous in e, ‖H_e − 1‖ = 1), and
`NKParity.lean` that F preserves the odd harmonics (the reflection σ: f_{j,μ} ↦ (−1)^μ f_{j,μ} is an algebra
automorphism and Φ is even in Y, so E is even by uniqueness). `NKConcrete.lean` and `NKFinal.lean` state the certificate
of row 54 for this F (`certificate_final`, and `certificate_inf_final` for D = ∞): the hypotheses left are the stored
numbers, the contraction of Φ on the balls (`FieldWF`), the continuity of centers and inverses, and the three distances.
`DSS/NKEval.lean` and `NKLemma1.lean` prove Lemma 1: the series at (u, θ) is a continuous ring homomorphism,
differentiable term by term, and a zero of F gives the four equations of §1/§6 for |u| < ρ and the period 2π in θ.

Findings: (1) the note's `X′ commutes with the reflection` (§3) is not needed for the parity of F; what is needed is
that Φ is even in Y (Y ↦ −Y changes Z to −Z, so Z² and P are unchanged). (2) F is not differentiable in e at e = 0 in
the operator norm, because ‖H_e − 1‖ = 1 for every e > 0 (the pole of H at 1/(2j+1) accumulates at 0): the note's H̃ is
needed for the box bounds in e, and the Lean statement needs only the continuity of e ↦ F e x, which holds strongly. (3)
Lemma 2 of §3 asks the complex ball in ω; A(ω) is a bounded operator for complex ω only if Re ω ≠ 0 (constant 2 + 2|Im
ω|/|Re ω|), so the radius r of the certificate must stay below |Re ω̄| ≈ 3.8: `certificate_inf_final` has the hypothesis
`r < |Re ω̄|`.

- Row 55, proved in #1329 (`lean/DSS/EchoFreeSigns.lean`, `lean/DSS/EchoFreeAlgebra.lean`), Theorem 1 of
  notes/NEW_MATH.md, step 4 and the identities (S1)–(S7). `echoA n N` is the sequence a_j of (S7) (`echoA_spec`: a_1 =
  N/(N − 1), 2(N − j) a_j = R_j for N ≠ j), R_j = `Rj` = (j − 1 − 2N) a_(j−1) + κ [w^j](w + ψ)² ψ′, κ = 2N/n − 1. `S6`:
  κt² − (2N − 1) = N(2N − 1)((4 − n)N − 2)/(n(N − 1)²). `Rj_pos`, `echoA_pos`: for κt² > 2N − 1 all a_j, 1 ≤ j < N, are
  positive. `echoR_pos`: for real n in (1, 4) and whole k > max(1, 2/(4 − n)), R_k > 0 at N = k. From E1–E4 and M = 0
  (`CssConstraint.lean`), as jets and (`S3_fields`) for fields: `S1` β constant, `S2` x q′ = (n − 1 + q)(p² + m² − q),
  `S3` the plane system, `S4a`, `S4b`, `S4_ineq`, `S5_*` (fast curve), `coeff_ser` (S7 as the formal residual's
  coefficients), `coeff_ser_echoA`. Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls: n = 4, k = 2 =
  2/(4 − n), j = N, S6, S3, S2, S7 mutated; `review/MustFail_leanecho.lean` breaks the rest of rows 55–57 (68 breaks, 83
  errors); `review/check_leanecho.py` (exact fractions, sympy; `--mutate=sign_kappa`, `n_equals_4`, `s6`, `eq`, `s7`
  exit 1); only propext, Classical.choice, Quot.sound.
- Row 56, proved in #1329 (`lean/DSS/EchoFreeCone.lean`), step 1 of the theorem, for κ ≥ 0, N > 0 and y = 1 + w, χ = 1
  − ψ, with dχ/dy = `fld` = −2N(1 − yχ)/(y² − 1 + κ(y − χ)²) (`fld_eq`: minus the plane system's right side).
  `pos_of_transversal`: a function with f(b) > 0 and f′ < 0 at its zeros stays positive. `cone_invariant`,
  `cone_invariant_Ioc`: a solution with 0 < χ(b), bχ(b) < 1 keeps 0 < χ and yχ < 1 down to every y > 1, since χ = 1/y
  has dχ/dy = 0 > −1/y² and χ = 0 has dχ/dy < 0. `cone_exists` (Picard–Lindelöf for the field clamped to 0 ≤ χ ≤ 1/y,
  global Lipschitz by `ContDiffOn.exists_lipschitzOnWith`), `cone_unique`, `cone_exists_Ioc`: one solution on all of
  (1, b]. `psi_tendsto`: with (S4) ψ² < 2w(1 − ψ), ψ → 0 as w → 0. `q_pos`: q > 0 from S2 when P = p² + m² > 0 and
  q(a) > 0. Not in Lean: the center's solution (its series in x) and its start in the cone, q(a) > 0 near the center,
  (S4) as input of `psi_tendsto`. Controls: `transversal_control`, `q_pos_control`, `psi_tendsto_control`; the other
  theorems are broken in `review/MustFail_leanecho.lean`; `check_leanecho.py` integrates the field by RK4 into the
  cone (`--mutate=outside`, `q_start` exit 1).
- Row 57, proved in #1329 (`lean/DSS/EchoFreeZero.lean`), step 3's conclusion. `zero_between`: C continuous on (k, k +
  1), C(N)(N − k) → −R_k/2 (N → k⁺), C(N)(N − k − 1) → −R_(k+1)/2 (N → (k + 1)⁻), R_k, R_(k+1) > 0 ⇒ C has a zero
  there. The named hypothesis is `NormalFormData n C k₀`: for whole k ≥ k₀, C continuous on (k, k + 1) and near k C(N)
  = ξ₀^(−N) η(N) − ρ(N) ξ₀^(k−N)/(2(k − N)), η bounded, ρ continuous at k with ρ(k) = −R_k (steps 2–3: Poincaré's
  theorem at the node for N not whole, Dulac's with a parameter; not proved). `normal_form_solution`, `const_of_curve`
  integrate ξ′ = 2ξ, η′ = 2Nη + ρξ^k and give that formula for C; `limit_of_rep`, `normalForm_of_data` derive the two
  limits; `Cmodel_data`: the hypothesis is satisfiable. `echoFree_zeros` (1 < n < 4, k₀ > max(1, 2/(4 − n))): zeros
  N_j in (k₀ + j, k₀ + j + 1), strictly increasing and unbounded; `echoFree_rsq`: r² = n(1 − n/(2N)) < n → n. Control:
  `zero_between_control` (R_k > 0 > R_(k+1)); `check_leanecho.py` finds the zero of −R_k/(2(N − k)) + R_(k+1)/(2(k + 1
  − N)) by bisection (`--mutate=flip_R` exits 1).

- Row 58, proved in #1329 (`lean/DSS/EchoFreeS*.lean`). `b j` is the integer sequence n^(j−1) a_j: b₁ = 1, b_j = −n
  b_(j−1) + Σ_{i<j} i b_i [τ²]_(j+1−i), τ₁ = 2, τ_i = b_i; `aQ_mul_pow`: the note's a_j in exact rationals times n^(j−1)
  is b_j. `b_decomp`: b_j = (4j − n)b_(j−1) + rest_j (all indices of rest_j at most j − 2). `restBound`: |rest_j| ≤ Σ
  over pairs (y, z) of (j + 1 + y − z) e_y e_z |b_m|, m = j + 1 − y − z the largest index. The window ℓ_k σ b_(k−1) ≤ σ
  b_k ≤ u_k σ b_(k−1), ℓ_k = 4k − 4n, u_k = 4k + 2n, is the note's |a_j/a_(j−1) − (4j/n − 1)| ≤ 3. `chain` turns it into
  Π ℓ · σ b_m ≤ σ b_t; `W_succ_le`: the pair weights do not grow with j; `Wsum_le`: their sum at j is at most the sum at
  j₁ plus 12 A(y₀)H (`Aq_step` ratio 1/2, `Gq_step` ratio 3/4). `tail`: induction from the window on (J, 3J + 1] and
  `Cert`. `run_inv`, `check_sound`: the list machine computes b, and `check n` (J = ⌊3n/2⌋ + 6) gives the window for all
  k > J. `EchoFreeSInst`: `check_5_8` … `check_20` by `decide +kernel`, `lateSign_range` (5 ≤ n ≤ 20; 200 s, 3.5 GB peak
  of the process at n = 20). Control: `b_four`, `aQ_four`, `not_lateSign_four` (S(4) = 0). `infinitely_many_members`
  takes `LateSign n`, `BandTransfer` and `ZeroLemma` as hypotheses. Review: `review/Axioms_leanwhole.lean` (119
  theorems), `review/MustFail_leanwhole{,_b,_c}.lean` (45 + 46 + 26 errors), `review/check_leanwhole.py`,
  `review/EchoFreeLeanwholeValues.lean`.
- Row 59, proved in #1329 (`lean/DSS/EchoFreeLimit.lean`): `c_series_eq` (F = 1 + XF²(F + 4XF′) over ℚ), `c_ge` (c_k ≥
  (4k − 3)c_(k−1)), `c_pos`, `factorial_le_c` (c_k ≥ k!), `radius_eq_zero` (radius of convergence 0 over ℝ). The change
  of variable x = −1/(4ω), F = 1 + f is the note's.
- Row 60, proved in #1329 (`lean/DSS/EchoFreeCount.lean`, `EchoFreeContract.lean`, `EchoFreeContractPath.lean`,
  `EchoFreeContractInt.lean`): the count (`count_exists_unique`, `count_three_quarters`, `count_infinite`), the
  constants 34/d and 30/d (`bfun_bound`, `bfun_lip`; numerically sup |b|d = 33.2 and sup Lip·d = 28.3), the region Ω₁
  and its path (`path_*`, `d_ge`), and the operator (`T_ball`, `T_lip`). Not in Lean: Lemma 1 (Koebe), the fixed point
  on analytic functions, steps 3 to 6.
- Row 67, proved in #1329 (`lean/DSS/EchoFreeCenter.lean`; `center_unique` in `EchoFreeStart.lean`), Theorem 1 of
  notes/NEW_MATH.md, step 1: the center's solution. For real n > 1 and every a the formal solution of E1–E4 of row 43
  (`bS`, `cS`, `pS`, `mS`: b₀ = c₀ = 1, p₁ = a, m₁ = −a) converges for |x| < ρ = X₀/(4 (|a| + 1)), X₀ = 1/(40 (n + 1)²)
  (`coeff_bound`: |b_i| ρ^i, |c_i| ρ^i ≤ 2,
  |p_i| ρ^i, |m_i| ρ^i ≤ 1). The proof is a majorant argument in the weighted sums nm ρ K f = Σ_{i<K} |f_i| ρ^i: `step` bounds the sum to
  order L + 2 of b − 1, c − 1, p, m by 2|a| ρ + 2 ρ t + 20 (n + 1)² t² (t the sum to order L + 1; the denominators are n
  + k + 1, k + 2 and (k + 1)(n + k + 1), and the factor j of X p′ is absorbed by 1/(k + 1)), `tt_bound` is its
  induction. All indices are whole, so no power x^n enters. The sums solve E1–E4 for |x| < ρ (`ev_eqs`, `center_eqs`;
  the derivative by `hasDerivAt_tsum_of_isPreconnected`, products by the Cauchy product), with M = 0 (`center_M`, from X
  M̂′ = (1 − (n − 1) b) M̂, `Mhat_zero`) and β = a (`center_beta`, from X Ĥ′ = Ĥ, `Hhat_eq`). `center_unique`: sums of
  series of positive radius that solve E1–E4 on (0, ρ) with b₀ = c₀ = 1, p₁ = a are the built series
  (`eq_zero_of_ev_zero`). Not in Lean: that E1–E4 are the Einstein–scalar equations. `review/check_leancenter.py` redoes
  the series with its own exact solver (`--mutate=eq3`, `p2`, `rho`, `hhat` exit 1); `review/MustFail_leancenter.lean`
  breaks every theorem.
- Row 68, proved in #1329 (`lean/DSS/EchoFreeStart.lean`), step 1 of the theorem, the center's curve in the variables of
  row 56. With p = x A₁, m = x B₁, A₁ + B₁ = x S₂ (the series shifted down, `sh`, `ev_sh`) and β = a: χ = 1 − ψ = x
  E(x), E = (A₁ − B₁ − c S₂)/(2a) (`chic_eq`); `coeff_two`: p₂ = m₂ = a/(n + 1) (the recursion at k = 0), so E(0) = n/(n
  + 1) (`Ec_zero`). `center_start`: for a > 0 there is x₁ with, for 0 < x ≤ x₁, x < c, 0 < χ, y χ < 1 (limit n/(n + 1))
  and g = 2 (y − 1) χ − (1 − χ)² > 0 (limit (n − 1)/(n + 1)); g > 0 is (S4). `center_curve_ode`: dχ/dx = `fld` · dy/dx
  (from `S3_fields`). `gg_transversal`, `S4_invariant_Ioc`: at g = 0 in the cone, d g/dy = 2χ + 2 fld (y − χ) < 0
  exactly when 1 + κ < 2N, i.e. n > 1 for κ = 2N/n − 1; so g > 0 on (1, b] and (S4) is proved in the plane (q W (W + 2)
  = 2β² g, `center_q_pos`; P > 0, `center_P_pos`; the `q_pos` of row 56 is not needed). `center_reaches_cone`: for n >
  1, N > n/2 (a² = (2N − n)/(4N), `aof_spec`) the center's curve has all this for 0 < x ≤ x₁, and the plane solution
  from its end point exists on (1, y(x₁)], stays in the cone with g > 0 and has ψ → 0 as w → 0 (`cone_exists_Ioc`,
  `psi_tendsto`). `EchoFreeDecay.lean`: for ψ > Y w, Y = 4n(n + 1)/((2n + 1)(n − 1)), (1 + ε) ψ D ≤ 4N w ((1 + w) ψ − w)
  (`decay_ineq`; the margin is 4N/(2 + 2κ) − 1 = n − 1), so ψ²/w^(1+ε) cannot increase as w decreases (`barrier_down`, a
  first-exit argument) and ψ² ≤ T w^(1+ε) (`s_decay`, `cone_s_decay`): ψ²/w → 0 for the center's curve
  (`center_s_decay`), i.e. q → Q. Not in Lean: that x is finite at the cone and analytic along an analytic curve; the
  continuation is the unique solution of the plane system from the end point, not a reparametrization of the center's
  curve by y.
- Row 69, proved in #1329 (`lean/DSS/EchoFreeNode.lean`), steps 2 and 3 of the theorem for N not whole, N > 1. The
  divisors of ξ^i η^j, i + j ≥ 2: 2i + 2Nj − 2 ≥ 2 and ≥ i + j (`div1_ge`); |2i + 2Nj − 2N| ≥ min(2, 2δ) and ≥ min(1,
  δ/N)(i + j) when |N − k| ≥ δ for every whole k, i.e. on a compact interval without whole numbers (`div2_ge`); for |N −
  k| < 1/2 all of them except that of ξ^k are ≥ 1 and ≥ min(1, 1/(2N))(i + j) (`div2_ge_near`). The slow curve ψ = Σ a_j
  w^j of (S7) converges (Briot–Bouquet by majorants): |N − j| ≥ c j (`exists_gap`), `slow_step` (T → |a₁| ρ +
  (1/(2c))((1 + N) ρ T + (|κ|/ρ)(ρ + T)² T), the factor j of ψ′ absorbed by c j), `slow_bound` (all sums ≤ B ρ, ρ =
  `slowRho`), `slow_ok`; its sum solves the plane system, ψ₀(0) = 0, ψ₀′(0) = N/(N − 1) (`slow_curve`,
  `slow_curve_zero`). A solution with
  |ψ − ψ₀| ≤ w on (0, w₁) differs from it by C w^N (1 + o(1)): z = ψ − ψ₀ has z′ = z H, |H − N/w| ≤ L (`Hf_bound`), r = z/w^N has r² e^{−2L(v − w)} ≤ r(w)² ≤ r(v)² e^{2L(v − w)} and a limit
  at 0⁺ (`deviation`, `slow_curve_deviation`). Hypothesis of these two: |ψ − ψ₀| ≤ w (Poincaré's coordinates give it for
  every curve but ξ = 0). `EchoFreeCapstone.lean` removes it for the center's curve: ψ_c² ≤ T w^(1+ε) (row 68) gives
  |z|² ≤ S w^(1+ε), |H − N/w| ≤ L w^(ε−1) (`Hf_bound_pow`, `pow_bound`), and `deviation_pow` (weight L w^ε/ε) gives the
  same two-sided bound and the limit C for N > n/2, N > 1 not whole (`center_curve_deviation`). Not in Lean: Poincaré's
  theorem itself, the continuity of C in N, Dulac's normal form with a parameter. `review/check_leancenter.py` checks
  the divisors, the series and the deviation numerically (`--mutate=divisor`, `slow`, `dev_N`).

Rows 64–66 (#1329, leanreal) take hypotheses off the certificate for every real D ≥ 200. The reflection of §3,
`Y_{j,μ} ↦ conj Y_{j,−μ}`, is a ring homomorphism of the algebra (`DSS/NKReal.lean`, built by `Completion.mapRingHom`
from the same map on the finite families); it commutes with `∫`, `B`, `A_e`, `H_e` up to `ω ↦ conj ω`, with `exp` and
the product, and, by the uniqueness of the fixed point, with `Efix`; so `F` commutes with it at every real `e`, with no
contraction hypothesis. `IsBranch.fixed_of_sym` then makes every zero of a box branch `τ`-fixed when the centers are:
`ω` is real, `Y` and `E` are `τ`-fixed, and the series are real at real `(u, θ)` (`conj_evT`). `certificate_real` is
`certificate_final` with `RealSolution` (Lemma 1 included) for every zero; the D = ∞ zero likewise. `DSS/NKSmooth.lean`
closes the bootstrap of Lemma 1 at `D = ∞`: with `Alg.emb`, the inclusion of the algebra of weight `ρ^j(1+|μ|)^k` in the
algebra of weight `ρ^j`, `c`, `W`, `Z`, `cZ` keep the weight and `A` gains one power, so `Y` has every weight and
`y(u, ·)`, `z(u, ·)` are `C^∞` for `|u| ≤ ρ`; at `e > 0` `A_e` gains nothing uniform in `j` and `E` must be in each
weighted algebra: not proved. `DSS/NKFieldWF.lean` proves `FieldWF` from numbers: on a ball of `E`, `Φ` is
`qb`-Lipschitz with the note's `q` evaluated with the norms of `W, Z, P, E` on the ball (the identity
`c(E) = c(E′) exp(½∫(E − E′))` is the reason the constant is the note's), and the fixed point, the contraction on a ball
about it, and the dependence on `y` and `e'` follow. `DSS/NKCenters.lean` writes the centers and inverses as Chebyshev
polynomials, so their continuity is proved, and uses the stored lists of the ω coefficients (`NKCenterData.lean`) to
prove `|Re ω̄| > r` on every box and the ω part of each center distance; the `Y` part of each distance is the number
that no file stores. The node-to-box step of §7 is proved: `NKCheb.lean` gives the Chebyshev coefficients of a function
analytic in the ellipse (Cauchy's theorem on the annulus moves the circle, Mathlib's theorem on absolutely summable
Fourier series gives the expansion, Hahn–Banach passes from `ℂ` to a Banach space), `NKNodes.lean` the tail and the
Banach-valued Ehlich–Zeller from the scalar one. The scalar one is proved twice. `NKBern.lean`: Riesz's interpolation
formula for `t′` (a finite sum over the `2d` roots of `z^{2d} = −1`, by a polynomial identity and geometric sums) gives
Bernstein's inequality, and the mean value theorem over the nodes (at most `π/(2N)` from any point) the factor
`1 − πd/(2N)`. `NKSzego.lean`: the same computation for the roots of `z^{2d} = e^{2ic}` gives the Riesz–Szegő formula
(nodes `(c + kπ)/d`, positive weights `g_k` of sum 1; at `c = π/2` Riesz's formula), hence the van der Corput–Schaake
inequality; `arccos(t/(S(1+ε)))` is then `d`-Lipschitz, which gives at a maximum point of `|t|` the value
`t(ν) ≥ S cos(d|θ* − ν|)` at every node and the note's factor `cos(πd/(2N))` (for `d < N`; for `d ≥ N` the statement is
false: `T_N` vanishes at the nodes). `nodes_to_box_sharp` has no hypothesis but the analyticity and the bound.

Findings: (1) The note's reality condition "when X′ commutes with the reflection" is stronger than needed: `F` commutes
with the reflection and the center is fixed by it. (2) `FieldWF` is a perturbation statement: it needs the norms of `W`
and `Z` on the ball, not only `‖Y‖`: the crude bound `‖Z‖ ≤ ‖c‖‖Y‖/ρ` fails at the certificate's `‖Y‖ ≈ 12`,
`ρ = 41/1024`. (3) The first-order alternative `sup ≤ max over nodes + (gap/2) sup‖f′‖` (Cauchy on the ellipse)
multiplies `B` by about `0.06` (`N = 25`) or `0.03` (`N = 55`) at `ϱ = 4`, where the program multiplies it by
`2ϱ^{-d}/(ϱ − 1)` (`d ≈ 10`: `6·10⁻⁷`); it cannot replace Ehlich–Zeller. (4) The program's factor `1/cos(πd/(2N))` is a
theorem for `d < N`; for the weak constant `1/(1 − πd/(2N))`, closure of a box needs `m/(1 − πd/(2N)) < 1 − C r` with
`m` the maximum of the near columns at the nodes (`nk_box_nodes.csv`): `d ≤ 6, 5, 9, 5` for boxes 1 to 4, and then the
tail `ε` at that `d` must be small too; `ϱ, d, B` are not stored, so whether the four boxes close with the weak constant
cannot be decided from the stored files (the program's box 1 value `0.7009` against `m = 0.5615` suggests that its `d`
is about 10, so probably not). With the sharp constant the Lean statement is the program's formula `val` (nodes rounded
and `τ` aside). (5) `norm_Bop_near`: the program's `k = 1/(1 − w₁/w)` for `‖B(ω)‖` is exact up to the first order; the
`Kc` of row 61 is at least 2.

- Row 85, proved in #1329 (`lean/DSS/EchoFreeCont.lean`, `EchoFreeFlow.lean`, `EchoFreeSlowCont.lean`,
  `EchoFreeUnif.lean`), step 2 of the theorem, the continuity of C(N) between whole numbers. C(N) is the limit of r =
  (ψ_c − ψ₀)/w^N (`Cc n N`, defined as the limit along every `ValidCenter`; `valid_agree`: two starts x₂ ≤ x₁ give the
  same plane solution near y = 1, by Grönwall along the center's curve, y strictly decreasing in x). The proof is the
  route of the note: (i) `coeff_cont_built`: each coefficient of b, c, p, m is a polynomial in a (induction on the
  stages of `CentreExist`), `ev_joint`, `center_ev_joint`: the sums are jointly continuous on a box, so
  `center_start_unif`: the conditions of `center_start` at (a₀, 0) are open, one x₁ and one δ serve every a with \|a −
  a₀\| < δ. (ii) `flow_compare`: two cone solutions differ at y by
  `gronwallBound δ K (K (\|κ − κ′\| + \|N − N′\|)) (c − y)`, K a Lipschitz constant of `fld` on the box
  (`fld_lip_joint`, C¹ with the bracket positive); `flow_cont`: the starts differ, so both are compared at min (Y N, Y
  N₀). (iii) `slow_unif`: |N − j| ≥ c j with c = c₀/2 for N within c₀ of N₀, `slowRho` and `slowB` continuous, and |a_j|
  w^j ≤ (B + 1) c (w/ρm)^j from `slow_bound`, so `continuousOn_tsum`. (iv) `dev_explicit`, `H_bound_explicit`: the proof
  of `center_curve_deviation` with every constant explicit (L = `Lf n N T`, T from `s_decay_explicit`, whose constant is
  max (ψ(w₁)²/w₁^(1+ε), Y²), so ≤ max (2/w₁^ε, Y²) since ψ² < 2 w by (S4)), `rate_lemma`: r′ = r h, \|h\| ≤ L w^(ε−1),
  \|r\| ≤ R give \|r − C\| ≤ (L R/ε) w^ε (monotone r ± A w^ε). (v) `Cc_continuousAt`: near N₀ the solutions χ_N from the
  uniform start x₁ are valid data, T, L, R are bounded by continuity at N₀, r_N(w) is continuous in N at each w < v₀
  (`flow_cont`, `slow_unif`), so `cont_of_rate`. The constants are uniform on a neighborhood of each N₀, not on a
  compact interval; continuity is local. `review/check_leannode.py` redoes the center series, the start, the flow in N
  and C(N) numerically (`--mutate=eq3`, `jump`, `cone`, `dyc`, `ode_sign`, `Cjump`, `rate` exit 1).
- Row 86, proved in #1329 (`lean/DSS/EchoFreePole.lean`), step 3, the pole. Near a whole K the slow series is not a
  reference (a_K = R_K(N)/(2 (N − K)) is large, ρ shrinks), so ψ_c is compared with Φ = P + θ, P = Σ_(i<K) a_i w^i, θ =
  a_K (w^K − w^N), which is regular at N = K (`one_sub_rpow_bound`: \|1 − w^τ\| ≤ 4 \|τ\| w^(−1/2); `theta_bound`,
  `theta'_bound`; `theta_resonance`: R_K w^K + 2 w θ′ − 2 N θ = 0). The residual E(P) = (w (w + 2) + κ (w + P)²) P′ − 2N
  ((1 + w) P − w) of the polynomial is the polynomial `Epoly`; its coefficients are those of `Eser` of the cut sequence
  (`coe_Epoly`): zero below K (`Eser_trunc_low`, the recursion of `echoA`), R_K at K (`Eser_trunc_k`), zero from 3K on
  (`Eser_trunc_high`), so \|E(P) − R_K w^K\| ≤ M_res w^(K+1) (`Epoly_resid`, M_res = Σ over k < j < 3k of the absolute
  coefficients, continuous in N at K by `pole_consts_cont`). `EPhi_abstract`: \|E(Φ)\| ≤ M₅ w^(K+1) w^(−1/2).
  `rderiv_forced`: q = (ψ_c − Φ)/w^N has q′ = h q + f, h as in `pow_bound` (so \|h\| ≤ L w^(ε−1)), f = −E(Φ)/(D w^N),
  \|f\| ≤ (M₅/2) w^(−3/4); `forced_bound`: Y = (1 + q²) exp (2 (L/ε) w^ε + 4 M w^(1/4)) is nondecreasing, so q² is
  bounded by (1 + q(u)²) exp (…) for w < u. `tail_bound`: ψ₀ − P − a_K w^K = O(w^(K+1)) for fixed N (`slow_bound`), so q
  → C + a_K, `pole_one`: (C(N) + a_K(N))² ≤ `Bpole`, `pole_bound_at`: uniform near K (neighborhood and constants as in
  `Cc_continuousAt`, at N₀ = K), `pole_limit`: C(N) (N − K) = −R_K(N)/2 + (N − K)(C + a_K) → −R_K/2. Row 87:
  `normalFormData_Cc` (ξ₀ = 1, η = 0, ρ(N) = 2 (N − K) C(N), ρ(K) = −R_K), `echoFree_zeros_center`.
  `review/check_leannode.py` (e) prints C (N − 2) for N − 2 = ±0.1, ±0.03, ±0.01 at n = 2 (R_2 = 12, the limit −6; the
  error is about 7 \|N − 2\|, the O(1) term).
- Row 70, proved in #1329 (`lean/DSS/ReflectionPrinciple.lean`). `reflection_core`: `ext f z = f z` for `Im z ≥ 0`,
  `conj (f (conj z))` below. A rectangle in `U` lies in the closed upper half, the closed lower half, or straddles the
  axis; the last is split at `Im = 0` (`bd_split`) and each half is Goursat's theorem (`bd_upper`, `bd_lower`:
  continuous on the closed rectangle, holomorphic inside). `ext_conservative` is the vanishing of every rectangle
  integral and `isConservativeOn_and_continuousOn_iff_isDifferentiableOn` (Morera) turns that into holomorphy. Only the
  points of `U` beyond the line need a mirror image in `U`, which a disc centered on the good side has.
  `reflection_line` moves any line `a + bℝ` to the axis by `w ↦ (w − a)/b`; the four corollaries are the horizontal and
  vertical lines. `control_reflection_needs_real` (`f z = z + i`): realness on the line cannot be dropped. Review:
  `review/Axioms_leankoebe.lean` (86 theorems), `review/MustFail_leankoebe{,_b}.lean` (49 + 37 errors),
  `review/check_leankoebe.py`.
- Row 71, proved in #1329. `areaThm` (`KoebeArea.lean`): `G z = z + s₁ + s₂/z + τ(1/z)/z²`, `G'(z) = A(z) − B(z)`,
  `A = 1 − s₂/z²`. (a) `vol_image_eq`: the area of `G` of the annulus `r ≤ |z| ≤ R` is `∫ |G'|²`. (b) `Qc_integral`,
  `annulus_integral_Q`: `∫ Re(conj A (A − 2B)) = π(R² − r²) + π|s₂|²(r⁻² − R⁻²)`, and `|G'|² ≥ Re(conj A (A − 2B))`. (c)
  the image lies in the ellipse `s₁ + {y + β conj y : |y| ≤ R + 2M/R²}`, `β = s₂/R²`, of area `≤ π(R + 2M/R²)²`
  (`ellipse_volume`; `G_image_subset`, whose topological step `annulus_image_disjoint` uses only connectedness, the open
  mapping theorem and `|G z| → ∞`: no Jordan curve theorem, no winding number). (d) `R → ∞`, then `r → 1`: `|s₂| ≤ 1`.
  `omission`: the analytic square root `s` of `φ(v) − w v` (`exists_sqrt`) and `z s(1/z²)` in `areaThm` give
  `|φ'(0) − w| ≤ 2`; `φ(u) = u/f(u)` with `w = 0` and `w = 1/w₀` give `|a₂| ≤ 2` and `|w₀| ≥ 1/4`. `AreaThm` is a `def`
  (the statement of `areaThm`), the hypothesis of the theorems of `Koebe.lean`; `KoebeFinal.lean` drops it. Review: as
  row 70, `check_leankoebe.py` (`--mutate=det|quarter|area|dist|circle|polar|real|univalent|radial|vol|ode`, each exit
  1).
- Row 72, proved in #1329 (`KoebeLemma1.lean`, `KoebeStep3.lean`). `lemma1_line`: on `B(ω, d)` the extension `F` of `ζ`
  is one to one (two points beyond the line have mirror images that differ; one on each side differ in the sign of
  `Im F`), omits the real `c₀` (a real value is its own conjugate), so `F − c₀` is a nonvanishing one to one function
  and `koebe_distortion` gives `d|F'(ω)| ≤ 4|ζ(ω) − c₀|`. The disc `B` needs no symmetry: for `ω` on the good side the
  mirror image of `B` beyond the line lies in `B` (`reflect_dist_le`). `cone_smooth_of_real`: reflection on the
  punctured half disc, the bound of `g` (also on the real axis, by continuity), then
  `differentiableOn_update_limUnder_of_bddAbove`. `real_of_cone_smooth`: `h(w) − conj h(conj w)` vanishes on a segment
  with `x₀` as a limit point. `real_of_ode`: `u` and `conj u` solve the same ODE (`ODE_solution_unique_of_mem_Ioo`).
  Step 0 and the four lines of the slit strip are rows 79 and 80. Not in Lean: that `g` solves (2).

Rows 73–75 (#1329, leansmooth). Row 73: `A_e(ω)` multiplies the coefficient `(j, μ)` by `(1 + e(2j+1))/(2j+1+iμω)`,
which gains `(1+|μ|)^{-1}` but has a numerator that grows with `j`, so one step of the bootstrap `Y = A_e(cZ)` costs a
little radius: from the weight `ρ₁^j (1+|μ|)^k` of `cZ` it gives `s^j (1+|μ|)^{k+1}` of `Y` for every `s < ρ₁`
(`wfin_gain`); with radii `ρ₁ = (s+ρ)/2` the induction on `k` goes through (`regFin_of_zero`). It needs the fields
`E, c, W, Z, cz` in the weight of `Y` (`wfin_fields`: the products, `exp` and `B` of the algebra `Sp s k`), and the
weight of `E` is the one thing that does not follow from the algebra: `E` is an implicit function of `Y`.
`efixReg_of_contraction` proves it from the program's `q = ½‖Z₁‖‖W‖ + ‖R₁‖ < 1`: `Φ` is `C^∞` on `𝒜_s × 𝒜_s`
(`contDiff_Phi`), `‖∂_EΦ‖ ≤ q` at the point (`norm_fderiv_Phi_le`, the limit of the Lipschitz constant `qb` of `lip_Phi`
on the ball of radius `ε → 0`, and `q` at radius `s` is at most `q` at radius `ρ`), so the inverse function theorem
(`fixedpoint_graph`) makes the fixed point a `C^∞` function `g` of `Y` near the point; the rotation `θ ↦ θ + t` is a
ring automorphism commuting with `Φ` (`rotS_Phi`) and an isometry, so `T_t E = g(T_t Y)` for small `t`, and `t ↦ T_t Y`
is `C^k` exactly when `Y` has the moment `|μ|^k` (`contDiff_rotS_curve`, `moment_of_contDiffAt`); hence `E` has
`WFin s k`. The `C^∞` statement in `(u, θ)` writes the series as `L_u(g_θ)`: `g_θ = Σ f_{jμ} e^{iμθ} δ_{jμ}` is a `C^∞`
curve in `𝒜_s` and `L_u = Σ_j u^j λ_j` (`λ_j(g) = Σ_μ g_{jμ}`, norm `≤ s^{-j}`) a power series in `u` with values in the
dual (`contDiffOn_series`). Row 74: the columns lemma (`opNorm_le_columns`) and `X = 1 + finite rank` from finite lists
(`idPlusFinRank_chebPoly`). Row 75: rational arithmetic for the box step and a generator.

Findings: (1) `FieldNumsAt` asks for numbers at every `e' ∈ P` and every `y` within `R'` of the center at `e`, but
`nk_box.py`'s norms hold for `e'` within half a node gap and `Y` within the variation of the center over that
neighborhood (`y1`): a box-wide maximum over the nodes is not what the Lean statement says; a version with a
neighborhood `[e − δ, e + δ] ∩ P` would be (the proof of `fieldWF_of_numbers` uses only a neighborhood). (2) `K ≥ 1` is
forced: `‖B(ω)‖ ≥ 1/ρ` (`one_div_le_norm_Bop`). (3) `nodes_to_box_sharp` is for the exact zeros of `T_N`; `nk_box.py`
takes nodes rounded to `2⁻³⁰` and lowers `cos(πd/2N)` by `dN2⁻³⁰` (nk_box.py:134), an allowance with no derivation in
the note; the generator adds the shift `2⁻³¹ B/(a − 1)` (Cauchy's estimate on `[−1, 1]`, `a = (ϱ + 1/ϱ)/2`) to the node
maxima instead. (4) The program's `y1` should be enlarged by the radius of the ball (`≈ 10⁻¹¹`) for the `x`-ball of
`FieldNumsAt`.

Every theorem of `lean/DSS` is printed by an Axioms file, and each one that is not a control is broken by a MustFail
file or listed in `lean/review/coverage.txt` with its reason; `lean/review/ci_review.py` checks this in CI (#1135).

Rows 76–78 (#1329, leanbox). Row 76: the program's norms hold at a node `e_k` for `|e′ − e_k| ≤ de` and `Y` within `y1`
of the node's center, not for the whole box; `FieldNumsAt` is replaced by `FieldNumsLoc`, built from `NodeNums` at the
nodes `rnode N i` (rounded to `2⁻³⁰`), whose neighborhoods `h·gap·(1+η)` cover the box (`cover_lt`); the change of the
polynomial center over a neighborhood is `Σ‖c_k‖ min(2, k² gap)` (`abs_T_sub_le`, the note's `min(2, k²|s′−s|)`). Row
77: the rounding is handled twice: by Cauchy's estimate on the ellipse (`cauchy_shift`: `B/(a−1)` per unit, with
`a − 1`, the distance from `[−1, 1]` to the ellipse, `a = (ϱ+1/ϱ)/2`) and, as the program does, by lowering the cosine
by `dN·2⁻³⁰` (`ez_shift`): the second follows from Bernstein's inequality in `θ` with a factor 2 to spare, for
`N ≤ 1000`. Row 78: `H_e` has the poles `e = −1/(2j+1)`, so `F` is not analytic on a disc around a box that contains
`0`; the extension of the note freezes `H` above the power `N₀` (`HopT`), and that map `F̃` differs from `F` at real `e`
(`Hop_eq_HopT_low` is the only agreement): the difference is the note's `τ`, a hypothesis here. For `F̃`, one ball of
the field contracted for every `e` of the ellipse gives a holomorphic field, a holomorphic derivative of the field (a
Neumann series, `holo_inverse_apply`) and holomorphic columns; `nodes_to_box_sharp` then needs only `B`.

Findings: (1) `FieldNumsAt` asked the norms on the whole box: replaced. (2) As the note says, at real `e` the
extension equals `F` only below the power `N₀`; above it they differ by `τ` (row 78). (3) `nk_box.py:134` lowers the
cosine by `dN·2⁻³⁰` without a derivation: it is correct (`ez_shift`), with a margin of about 2; Cauchy's estimate
(`box_bound_shift`) is an alternative with the term `2⁻³¹B/(a−1)` in the numerator. (4) `grow` checks `step(d) ≤ d` with
slope below 0.99, which gives a ball that `Φ` maps into itself; the Lean clause of `NodeNums` and `CNums` is the
residual `< (1−q)ε₁`, which puts the fixed point inside the ball (needed for the derivative); the stored numbers must
record `step(0)`, or `d` must be raised by 1%. (5) The rounding of the nodes: Lean's `round` rounds half up, Python's
half to even: only `|rnode − node| ≤ 2⁻³¹` is used. (6) `lake env lean` does not read `autoImplicit = false` from the
lakefile; only `lake build` does, so run it before trusting a file.

Rows 79–81 (#1329, leanstrip):

- Row 79, proved in #1329 (`lean/DSS/StripMap.lean`). `geom`: for `ζ` in the upper half plane `α = arg(ζ + κ)` and
  `β = arg ζ` satisfy `0 < α < β < π` and `‖ζ‖ sin(β − α) = κ sin α`, `‖ζ + κ‖ sin(β − α) = κ sin β`; `geom_inv` is the
  converse. With `M = n/2`, `L = nκ/2`, `N = M + L`: `Im ω = Nα − Mβ` and `Re ω = U_c(β)`, `c = Nα − Mβ`,
  `U_c(β) = N ln sin β − M ln sin a − L ln sin b + K`, `a = (c + Mβ)/N`, `b = (Lβ − c)/N`, `a + b = β`. `Ufun_deriv`:
  `U_c' = (1/N)(N² cot β − M² cot a − L² cot b) < 0` (`cot_key`: with `p = cot a`, `q = cot b` it is
  `−((Mp − Lq)² + N²)/(p + q)` after clearing denominators), so `U_c` is strictly decreasing on `(b₀, π)`
  (`Ufun_strictAnti`) and `ω` is one to one (`omegaML_injOn`: equal `Im` gives the same level, equal `Re` the same `β`).
  The image: `Ufun_tendsto_pi` (`−∞`), `Ufun_tendsto_left/right` (`+∞`), `Ufun_tendsto_zero` (`0`, by `sinc`; so
  `U_0 < 0`, which removes the slit) and the intermediate value theorem (`Ufun_range`). The inverse is holomorphic by
  `HasDerivAt.of_local_left_inverse` and the open mapping theorem. The monotonicity is by the trigonometric identity,
  not by `ω' ≠ 0` and a tangent argument. Review: `review/Axioms_leanstrip.lean` (135 theorems),
  `review/MustFail_leanstrip{,_2,_3,_4}.lean` (27 + 42 + 11 + 55 errors), `review/check_leanstrip.py`.
- Row 80, proved in #1329 (`StripBoundary.lean`, `StripLemma1.lean`, `StripStep2b.lean`). `Dset` is the upper half plane
  with the three real pieces and one side `Q` of the slit; `omegaML_injOn_Dset`: `ω` is one to one on it (the real
  values have `Im ω = Lπ, −nπ/2, 0` and `Re ω = Fre`, strictly monotone on each piece; the interior values avoid the
  slit). `inv_continuousOn`: the inverse `invFunOn` on `D` is continuous on `Y` when every `w ∈ Y` has a preimage in `D`
  and no limit point of the preimages leaves `D` (a cluster point exists by `omegaML_compact_preimage`, which comes from
  three explicit bounds on `ζ`, `ζ + κ`). Preimages on the lines are limits of preimages above
  (`exists_boundary_preimage`); the side of the slit is decided by `omegaML_im_sign` (mean value theorem on
  `t ↦ Im ω(a + it)`). `lemma1_pkg`: `lemma1_ratio_thm` for `ζ = Zup, Zlo, Zst` and a line `a + bℝ`, from the conditions
  `hside`, `hline`, `hopen`; `lemma1_up`: the disc meets the slit (`ball_slit_side`: it then meets only `(0, ∞)`) or not
  (then the top line, `Zst`); `lemma1_st`: for `Re ω ≤ 0` the disc misses the slit (`ball_no_slit`) and meets at most
  one of the top and bottom lines (`2d ≤ Nπ`). The `a_i` at an interior point: `Zup_hasDerivAt`, `ai_of_bound`.
- Row 81, partly proved in #1329 (`StripStep2.lean`, `StripStep2b.lean`, `StripCone.lean`). `T` is leanwhole's `Tint`
  along horizontal rays (`shW`, `Top`); `step2_fixed`: `ContractingWith.fixedPoint` on the closed ball of `W →ᵇ ℂ`, with
  the Picard iterates `s k`. `Top_holo`: `param_integral_hasDerivAt` (Cauchy's estimate on discs inside the open right
  invariant interior, dominated differentiation), so the iterates are holomorphic and so is the uniform limit
  (`step2_holomorphic`). `step2_real`: `conj` fixes `T e` when `a_i` and `e` are real on the line (`bfun_conj`).
  `step2_ode`: `param_integral_ode` (integration by parts on `(0, ∞)`). `step2_ode_unique`: `φ(x) = e^(−x) e'(ω + x)`
  has the derivative `e^(−x) b`, so `e'` solves (3) in the interior, and on `W` by density (`Wup_dense`). Not in Lean:
  the diagonal path (path independence), hence `e` near the cone. `cone_transport`: `Re ω ≤ −X` on `B(−κ, ρ)`
  (`cone_re_le`), the half disc maps into the strip, its real segments onto the top and bottom lines; `step3_link` is
  `cone_smooth_iff_ode` for `ζ ↦ E(ω(ζ))`.

Rows 82–84 (#1329, leanwide). Row 82: one space `S ρ` carries a family of functionals `Bd v C` (`Σ_p |g_p| v(p) ≤ C`,
closed under limits), and the facts of `NKWeighted`, `NKMap` transport to the weights `r^j e^{σ|μ−m|}` (`r = ρx` for the
second norm). The columns at high harmonics split into paths `(p, q)` (the harmonic shift of `c` and of the middle
function `M = W·Id + c k`): when the middle and the last harmonic are both within `kk − 1` of the column's, `A` and `B`
together give `1/(2xx) + 1/xx²`; every other path has `|p| + |q − μ₀| ≥ kk` and carries `e^{σ(|p|+|q−μ₀|−kk)}`; the part
with `e` uses the power weight `x^j`; what lands in the block's rows carries `aw`. Row 83: `H − H̃` acts above `N₀`
only; the chain `δE → δc → … → δG` and the change of the derivative `δd` are exact inequalities with the second-order
terms kept. Row 84: `F̃′` for a complex `e` is `(k − A_e δG̃, …)`, and its norm is bounded by the same `d₀`, `op` as on
the real line, with `H̃` bounded by `g` and `B` by `k/ρ`.

Rows 88–90 (#1329, leanbind). Row 88: `X′(e)` is a Chebyshev polynomial of operators, each the identity (at `k = 0`)
outside a finite block and a stored matrix on it; the identity outside the block, `1 +` finite rank, the commutation
with the reflection and the norm on the ellipse are theorems of that form. Row 89: `unit_col_bound` is fed by `B_colY`
and `tau_colY` for every near column, by `fcol_bound_om` and `tau_colW` for `ω`, and the same chain is written for `X′F`
(`tau_F`, `B_F`); with the far columns and `WideAt`, `Z` of the box is a theorem of its numbers. Row 90:
`box_certificate` takes a `BoxNumbers` and the named statements and gives, for every real `e` of the box, one zero in
the ball, continuous in `e`, real and smooth; `box_join` glues two boxes. Findings: (1) `tau_col` asks
`‖X̂(x)(A f, 0)‖ ≤ XA ‖f‖` for every `f ∈ S ρ`, the program's `Amax` of nk_point.py:324 covers odd harmonics only: at
`(0, 0)` `|a| = 1 + e`. (2) the program takes the minimum over `x′` separately for `TE`, `Td`, `Tw` (nk_box.py:102-109);
the Lean chain uses one `x′`. (3) `B` of `X′F` is `XO(‖Y‖ + A‖G‖)` only because `Y_{0,1} + Y_{0,−1} = 0` on the center
(nk_point.py:254), a hypothesis of `hnum`. (4) the program picks `(ϱ, d)` per family; `box_certificate` takes one `ϱ`
and two degrees. (5) the stored `q` is the note's `½‖Z₁‖‖W‖ + ‖R₁‖`; Lean's `qb` of `NKFieldWF` from the same norms is
17% larger (0.0157 against 0.0130 at box 1), still far below 1. (6) the float64 rounding of `X′(e_k)` is in `tV`, `tF`
and not in the Lean chain. (7) `NodeNums` asks the norms at a node on the center's move plus a ball of radius `R′ > r`.
The program bounds them in two steps: `sample` at the move of the center alone (nk_box.py:93-98), and `curvature` on a
ball of radius at least 0.02 about every center of the cell (nk_box.py:139, nk_point.py), where `grow` must contract
again. So the ball is covered, but the stored `y1`, `w1` are not the numbers of `NodeNums`.

Rows 91–93 (#1329, leandiag) close step 3 of Theorem A of [notes/NO_ECHO_LARGE_D.md](../notes/NO_ECHO_LARGE_D.md) with
no hypothesis left on the solution.

- *Path independence* (row 91): the note's integral along the diagonal and then the line has a complex derivative at
  every point, by its derivatives along 1 and 1 + i. That the region is simply connected is not used.
- *Both solutions on their whole regions* (row 92): on Ω₁ and on Ω_c the equation e′ = e + b(a, e) has exactly one
  bounded solution. It is holomorphic inside, real on the line where the a_i are real, and at most 200/min(|ω|, D₀) far
  out.
- *Step 3* (row 93, `step3_closed`): that solution extends holomorphically over the cone's point exactly if its value at
  the one point ω_t is real. The real values spread from ω_t to the cone along the top line by the equation, which is
  real there.
- *Not in Lean:* that this solution is the center's solution of the plane system (1) up to an analytic factor, and steps
  4 to 7.

Rows 94–96 (#1329, leanhyp). `box_certificate_nodes` is `box_certificate` with the statements about every real `e` of
the box, and about every point of the ellipse, replaced by numbers at the nodes. The tool is the program's `grow`: when
the center, `ω` and `e` move by known amounts, the field `E` moves by at most any `d` with `step(d) ≤ d`, and every
other field is bounded by the program's formulas. Two remarks on the program. (1) `grow` uses `|m′ − m| ≤ (k − 1)|m|`
for the multipliers of `B`; its comment states only `|m′| ≤ k|m|`, and the first holds for the program's `k`
(`bop_mult_near`). (2) The slope test of `grow` is not needed: the field exists by the contraction on the node's ball.
Still named: `hcurv`, `hEball`, the bound `dE` of `(H′ − H) Q(E)`, and the parity condition `XA ≥ 1 + e` of `Check`
([lean/review/leanhyp_table.md](../lean/review/leanhyp_table.md)).

Rows 97–99 (#1329, leanlift). `theorem1_in_x` is Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md) as a statement
about solutions in x. For 1 < n < 4 there are infinitely many N, one between each two whole numbers from some k₀ on. For
each of them the four fields equal the center's series near x = 0, solve E1–E4 and the constraint M = 0 at every point
up to and past the light cone, and are C^∞ there. `smooth_iff_Cc_zero` gives the reason: a solution from the center is
smooth at the cone exactly when C(N) = 0. Smooth means two-sided there: C^K at x_c for one whole K > N is enough.

- *The lift* (row 97): x follows from the plane curve by one integral, x(y) = x₁ exp ∫ 1/(η(1 − q)), which decreases to
  a limit x_c at the cone. The series near the center and this formula are glued where they meet.
- *Through the cone* (row 98): with C(N) = 0 the curve is the analytic one, x is a smooth function of it with a nonzero
  slope, and the inverse function theorem gives the fields beyond x_c.
- *Not in Lean:* that E1–E4 and M = 0 are the Einstein–scalar equations for the ansatz, and "analytic" in place of C^∞.

Rows 104 and 105 (#1329, leanmain) state Theorem 1 of [notes/NEW_MATH.md](../notes/NEW_MATH.md) in one file that needs
only Mathlib to be read, [lean/DSS/MainEchoFree.lean](../lean/DSS/MainEchoFree.lean). It defines what a solution of the
field equations for a, α and φ of (t, r) is (`EinsteinScalar`) and what echo-free means (`EchoFree`): a and α depend on
x = r/(−t) alone, φ = δ log(−t) + F(x), smooth across the light cone and regular at the center. `theorem1` says that for
1 < n < 4 there are infinitely many, with strictly increasing drifts 0 < δ_j < √n.

- *From x to (t, r)* (row 105): E1–E4 and M = 0 give the four equations by the chain rule. Only the momentum equation
  needs M = 0. The wave equation needs no limit at the cone, since the terms with p′ and m′ carry the factors x − c and
  x + c.
- *Controls:* flat space with φ = 0 satisfies both definitions with drift 0. With a constant scalar it is not echo-free
  for a drift other than 0, and the flat metric with φ = r solves nothing. `review/ConstantsMain.lean` checks that the
  statement uses no definition from another file of the library.
- *Not in Lean:* that the four equations are the covariant system Ric = dφ ⊗ dφ. `review/check_leanmain.py` checks it
  with sympy, for n = 2, 3, 4 written out and for a symbolic n. Also not in Lean: that the metric is smooth at r = 0 as
  a function of r, which needs the profiles to be even in x, and analytic in place of C^∞ away from the center.

Rows 100–103 (#1329, leancurv). `box_certificate_nodes2` is `box_certificate_nodes` without four of its hypotheses. The
bound `dE` of `(H′ − H) Q(E)` follows from the stored midpoint of the field, the curvature bound from Cauchy's estimate
on a ball around the center, and the ball on the ellipse from the uniqueness of the fixed point. The fourth, `1 + ef ≤
XA`, was asked for the even harmonic 0, whose multiplier has the size `1 + e`, and it is false for the stored numbers,
where `XA` is below 1. So the theorem of rows 94 to 96 cannot be applied to the boxes with these numbers, and this one
replaces it. It runs the same chain on the odd fields only. What it still trusts is in
[lean/review/leancurv_table.md](../lean/review/leancurv_table.md); for row 146,
[lean/review/leancap_table.md](../lean/review/leancap_table.md), whose first finding (the box-wide `C`) is open.

Findings: (1) The tail needs the norm centered at the column's harmonic, `Σ|f|ρ^j e^{σ|μ−μ₀|}`, not `Σ|f|ρ^j e^{σ|μ|}`
of the column (`e^{σ|μ₀|}` is large): the program's `op_σ` is the centered one. (2) The note does not write out the
path-length argument: the formula `Af·moved(k)` of the code holds for them together only through
`1[|p|+|q−μ₀| ≥ kk] ≤ e^{σ(|p|+|q−μ₀|−kk)}` (path length), not through a middle tail and an end tail added (that would
double `op_σ`); this is what `pathwise` proves. (3) `lift = 2 op_x/(e ln x)`: the weight `(ρx)^j` of the unit column is
`(ρx)^{j₀}`, so the program's `lift` is the norm of the column divided by `x^{j₀}`: `(t)₊ ≤ x^t/(e ln x)` with
`t = j − j₀` (`le_rpow_div`, `Newe_le_2`). (4) The column of `ω` is `(0, 1)` and `X′ e_ω ≠ e_ω`: the proof does not use
`X e_ω`, only `F′ e_ω = (−(AδG + ȦG), 0)`. (5) The program's `τ` keeps the first order and multiplies each step by 1.01;
the Lean chain keeps the second order. On 200000 random sets of numbers with `δE ≤ 10⁻⁶` the exact chain is at most 0.98
times the program's `τ` (`check_leanwide.py`, `tau`). (6) `nk_point.py` takes `Amax = 1/√(1+wf²) + ef` for every power
`j`: it is a bound for odd `μ` only (`|μ| ≥ 1`), which holds because `F′` maps odd to odd (`norm_a_le_Af` is stated for
odd harmonics, and the coefficients at even harmonics of the columns are zero).

Rows 30–36 are proved in `lean/` with Mathlib v4.34.1 (#1130): `DSS/MomentumConstraint.lean` (rows 30–32),
`DSS/FactoredGundlach.lean` (33–35) and `DSS/MobiusForm.lean` (36). Their sources are notes/LIT_GAPS_DSS.md with
`solver/lit_gaps_dss/mc_check.py`, and notes/FACTORED_FORM_S.md with `solver/factored_s/derive_s.py`. Each identity is
stated in jet variables, every partial derivative at the point an independent number and the equations and their
differential consequences hypotheses. Every hand-written derivative (∂_x H_rhs, ∂_τ H_rhs, ∂_x flux, ∂_x E, ∂_τ H, B_τ,
E_x, the G-frame rows, the x^s jet) is proved to be the true derivative by a `HasDerivAt` lemma, and `choptuik_fields`,
`gundlach_fields` state rows 30–31 for differentiable fields of (τ, x), with `deriv`, the equations holding near the
point. Equal mixed partials ∂_x a_τ = ∂_τ a_x stay a hypothesis (true for C² fields). Each identity and each derivative
lemma has a control, a mutated statement proved false at a point that meets its hypotheses. Every theorem uses only
propext, Classical.choice and Quot.sound.

Rows 25–28 were judged in #1308 (Mathlib v4.34.1, names checked in its sources). Rows 25 and 28 are proved in
`lean/DSS/EEGProfile.lean` and `lean/DSS/EEGMap.lean`; rows 26 and 27 are proved in #1317 and #1309 (see their bullets),
row 26 only in part (#1321 adds the change of variables of (a), #1322 its bridge to functions and (b)'s coordinates).

- Row 25: for |q| < 1 (the note has 0 ≤ q < 1) and every real A, δ, θ, forms (R), (H), (F), (E) and (P) are equal:
  `betaH_eq`, `betaE_eq`, `betaE'_eq`, `betaP_eq` and `hasSum_termF` (the series' sum, in `HasSum` form). The two steps
  the note's sympy check assumes are theorems: D_q > 0 (`Dq_pos`) and h ≠ 0 (`hosc_ne_zero`). (E)'s two readings hold
  for every real q, and (P) needs only 1 − q² ≠ 0. (ODE) is `ode`, h″ + h = 0 is `hosc_ode` and g g″ = 2 g′² + g² is
  `g_ode`. Each has a control proved false at a rational point (a sign of q, the series with q^k, (1 + q) in (E), the
  kernel without the shift by π, D_q at |q| = 1, d² − 1, h″ − h, −g²), and `review/MustFail1308.lean` breaks all 30
  non-control lemmas under their true proof scripts (32 errors). An independent check, `review/sympy_1308.py`, writes
  the six forms again from the note as rational functions of e^(iθ), e^(iδ/2) and q, and checks them with the exact
  remainder of the Fourier series after five terms. It shares with the Lean proof only the note's text of the forms; its
  seven mutations each exit 1. Every theorem uses only propext, Classical.choice and Quot.sound
  (`review/Axioms1308.lean`).
- What row 25 does not cover: the note's (M), (PF), (SEC) and (INT); the poles, zeros, extrema and the norm; the
  parameter statements ((q, δ) ~ (−q, δ + π), time reversal, that no shift of θ removes δ); that every solution of the
  linear equation (ODE) has the ratio −w; and the remainder bound A q^(N+1)/(1 − q) after N terms. The Fourier series
  is a `HasSum` of the terms for fixed real θ, which is the note's convergence for |q| < 1 on the real axis; the strip
  of convergence off the axis is not stated. The other statements of the note are as the note has them: *checked
  symbolically* or *numerically*.
- Row 26, partly proved in #1317. (a) is proved (`lean/DSS/SuperCrit.lean`, `lean/DSS/SuperCritSmooth.lean`); of (b)
  only the definitional half is. **(a), the statement.** `Setup R`: R a commutative ℚ-algebra with derivations `d` (∂_z)
  and `D` (∂_τ at fixed z), elements z, β, f with chosen inverses (and one of z + 1), `d z = 1`, `d β = d f = 0`, and an
  antiderivative `I` with `d (I g) = g`. `resA`, `resB`, `resE1`, `resE2` are the four equations of `expand.py`'s
  docstring in R⟦ε⟧, left side minus right side, with (A) and E2 multiplied by ε, so ε(n − 1 + U) = 1 − ε + εU.
  `solve_unique`: for any A_k, B_k with `d A_k = d B_k = 0` there is exactly one (Y, C, U, S) with Y₀ = β, C₀ = f, U₀ =
  (z + 1)/z, S₀ = 0 that solves them with z Y_k − A_k and C_k − B_k in the image of `I` for k ≥ 1 (`exists_sol`: the
  series built order by order, `lev`; `IsSol.eq_solQ`: every solution is that one). `sig1`: S₁ = −(β + D β)/(f z²).
  **The proof** is the note's, written for S = εΣ so that every unknown gains a coefficient at each order. `lin_E2`,
  `lin_B`, `lin_E1` and `lin_A` read off the order-k part of each residual by a first-order perturbation calculus
  (`Pt`). At order k, E2 gives U_k = 2(z + 1)/(β z) Y_k − (known); (B) is then −2f((z + 1)/z) d(z Y_k) = −(known), the
  C_k terms cancelling because their coefficient is (B)'s leading-order bracket, −(−β/z + 2(z + 1) d β + (U₀ − 1)β),
  which is 0 by `d β = 0` and U₀ − 1 = 1/z (the note's "homogeneous of degree one in c"; U_k's Y_k part from E2 must be
  put in first); E1 is 2(z + 1) d C_k = (known); (A) gives S_(k+1) = (z f)⁻¹ (known). `solveLin`: this scalar system has
  exactly one solution with the normalizations; `stage` ties it to the coefficients. No order has a solvability
  condition: the divisions are by z, z + 1, β, f and 2. `D z = 0` and `d D = D d` are not used, and `d f = 0` only at
  order 0. **The smooth instance.** `smoothSetup`: R the C^∞ functions of (s, τ) ∈ ℝ² with z = eˢ, so 0 < z < ∞ is all
  of ℝ; `d` = e⁻ˢ ∂_s, `D` = ∂_τ, I g = ∫₀ˢ eσ g dσ = ∫₁ᶻ g dz. Mathlib has differentiation under the integral sign once
  (`hasFDerivAt_integral_of_dominated_of_fderiv_le''`) and no smooth version: `contDiff_integral_unit` is the induction
  on the order, over [0, 1] and for a proper parameter space, and `smoothI_contDiff` applies it to ∫₀ˢ = s ∫₀¹.
  `proposition_S_smooth`: for smooth β > 0, f > 0 and smooth A_k(τ), B_k(τ) the formal solution is unique and every
  coefficient is a smooth function of (z, τ) on 0 < z < ∞ × ℝ. **(a), the change of variables (#1321).**
  `lean/DSS/ZEqSumDiff.lean`: for jets of the paper's p, m, b, c (eq:E12, eq:E3, eq:E4, with G = (n − 1)c(b − 1) and ∂_τ
  for ω∂_θ) and y = p − m, σ = p + m, u = (n − 1)(b − 1), the first equation of eq:E12 is E1, the second is E2 divided
  by n − 1 (`pe2_iff`, n ≠ 1), E3 − E4 is (A) and E3 + E4 is (B), so the four equations are equivalent to those of
  `expand.py`'s docstring (`sumdiff`, and in y, σ, u, c: `sumdiff_ysu`). No x > 0 and no c ≠ 0 is needed.
  `lean/DSS/ZEqChange.lean`: at a point (x, τ) with z = β(τ)²x² − 1 > 0, β differentiable at τ and Ŷ, Ĉ, Û, Ŝ
  differentiable at (z, τ) (`HasZD`, a Fréchet derivative: the chain rule in τ needs it jointly), x∂_x[F(z(x, τ), τ)] =
  2(z + 1)F_z and ∂_τ at fixed x is F_D + 2(β′/β)(z + 1)F_z (`x_dx_rule`, `dt_rule`). The fields y = √2(x/w)Ŷ, c = wĈ, u
  = Û, σ = √2x²Ŝ have the derivatives of `hasDerivAt_yF_x` to `hasDerivAt_sF_t`, and `zvars_iff`: for n ≠ 0, 1 the
  paper's four equations for p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1) and c hold at (x, τ) exactly when `zE1`,
  `zE2`, `zA`, `zB` vanish. The factors are E1 = w·zE1, E2 = n·zE2, (A) = (√2x²/w)·n·zA and (B) = √2x·zB (`core_E1` to
  `core_B`). **The link to `SuperCrit.lean`.** `resA`, `resB`, `resE1`, `resE2`, their parts `LA`, `Mop` and the
  coefficients `U0`, `q1`, `q2`, `p1`, `p2`, `x2` equal generic expressions over any commutative ring by `rfl`
  (`dict_*`: `gA`, `gB`, `gE1`, `gE2`, `gLA`, `gMop`, `cU0`, `cq1`, ...; ε is the series variable there), and `zE1`,
  `zE2`, `zA`, `zB` are the same generic expressions over ℝ with ε = 1/n, the coefficients written by the same `cq1`,
  ... at (z, z⁻¹, β⁻¹, β′), with `d` read as F_z and `D` as F_D. So the z-equations that the change of variables
  produces are those of `SuperCrit.lean`, symbol for symbol; no factor, sign or term differs. The only bookkeeping is
  the factor ε where n appears, ε(n − 1 + U) = 1 − ε + εU. **(a), the bridge to functions (#1322).**
  `lean/DSS/ZEqBridge.lean`. The truncation of a series at order K is a polynomial in ε (`tp`). Over `Polynomial R` the
  residuals are the generic ones of `ZEqChange.lean` (`polE1`, `polE2`, `polA`, `polB`); their image in R⟦ε⟧ is the
  formal residual of the truncated series (`coe_polE1`, ...), which agrees with that of the series modulo ε^(K+1)
  (`cong_resE1`, ...), so for a solution `IsSol` the coefficients 0 … K of the polynomial residual vanish
  (`coeff_polE1`, ...). The coefficient of εᵐ of `polE1` is explicitly (U₀ C_m + 2(z + 1) d C_m) − Σ_(i + j = m) C_i
  U_j, with the indices above K left out (`coeff_polE1_formula`). For the smooth instance, g̃(z, τ) = g(ln z, τ) is
  differentiable at (z, τ), z > 0, with ∂_z g̃ = (d g)~ and ∂_τ g̃ = (D g)~ (`hasZD_tilde`; this is the lemma that d =
  e⁻ˢ∂_s at fixed τ is ∂_z, which #1321's report named as unproved). So Ŷ_K = Σ_(k ≤ K) εᵏ Y_k, Ĉ_K, Û_K, Ŝ_K (`hatF`)
  are differentiable at (z, τ) with the truncations of d F and D F as partials (`hasZD_hatF`), and they meet the
  hypotheses of `zvars_iff` (`trunc_zvars`). At each point z > 0, τ and for every ε the z-form residual of the
  truncation is ε^(K+1) Q(ε), with Q a real polynomial whose coefficient j is the value at (ln z, τ) of the coefficient
  K + 1 + j of the polynomial residual (`resid_E1`, `resid_E2`, `resid_A`, `resid_B`; ε = 1/n for `zE2` and `zA`). So
  each of the four is at most M n^(−(K+1)) for all real n ≥ 1, with M the sum of the absolute values of the coefficients
  of the four polynomials (`decay_all`). The statement is pointwise: M depends on (K, z, τ), and no uniformity in z is
  claimed. **(a), not proved:** the closed forms, polynomials in ln z with Laurent coefficients, and that no ln(1 + z)
  or dilogarithm occurs at any order (the note says so only through NNLO); a bounded τ-interval (the instance takes
  every τ ∈ ℝ, and the note's statement is local in τ); that the series is the expansion of an exact solution, which the
  note puts beyond all orders. The normalization "zero" of the note (no z⁰ term) and `I` = ∫₁ᶻ are two choices of A_k,
  B_k, not the same one. **(a), checks.** `review/sympy_1317.py` writes the Lean recursion (`resE2`, `resB`, `resE1`,
  `resA'`, `gv`, `yv`, `uv`, `hv`, `cv`, `sv`, `Sig0`, `lev`) in exact sympy, with I the term-by-term antiderivative,
  and compares Y_k, C_k, U_k, S_(k+1) with `expand.py`'s pickles: CSS NNLO with `expand_K2_zero_css.pkl`; general β(τ),
  f(τ) at NLO with A₁, B₁ free with `expand_K1_free.pkl`; general β(τ), f(τ) at NNLO with `expand_K2_zero.pkl`, which
  `expand.py` did not finish (the note's §2.4) and `expand_fast.py` made, so the general-β NNLO series now has a second
  computation. It also checks that the four public equations vanish through the truncation and that S₁ = −(β + β′)/(f
  z²). `--mutate=no_fbr2`, `usign`, `no_half`, `no_c` and `bx2` (CSS) and `no_q1` (general) each exit 1. Controls:
  `control_I_ne_one` and `control_A_matters` (no value of I is 1, so the solutions for A_1 and A_1 + 1 differ: the free
  functions are free); `review/MustFail1317.lean` breaks the 45 theorems of `SuperCrit.lean` (50 errors),
  `review/MustFail1317b.lean` the 7 non-control ones of `SuperCritSmooth.lean` (7 errors); every theorem uses only
  propext, Classical.choice and Quot.sound (`review/Axioms1317.lean`, `Axioms1317b.lean`). **(a), checks of the change
  of variables.** `review/sympy_1321.py part1` writes the paper's equations on the fields p, m, b, c with sympy's own
  derivatives and compares E1, (n − 1) times the b equation, E3 − E4 and E3 + E4 with the docstring's four forms;
  `part2` differentiates the composite fields F(z(x, τ), τ) by sympy's chain rule (turning its `Subs` objects into the
  symbols F, F_z, F_D), checks the two derivative rules, compares the paper's equations with the docstring's forms times
  the factors above, and the docstring's forms with Lean's residuals at ε = 1/n. It shares with `expand.py` and the Lean
  files the text of eq:E12 to eq:E4 and of the docstring's equations. `--mutate=sign_G`, `swap_AB`, `no_half`, `no_n1`,
  `wrong_P`, `dropped_c` (part 1) and `x_not_2`, `no_beta_t`, `w_for_z`, `no_q1`, `sigma_x`, `no_eps`, `e2_eps`, `c_sq`
  (part 2) each exit 1. Controls: n ≠ 1 cannot be dropped from `pe2_iff`, E3 + E4 for E3 − E4 and the reverse, G with b
  for b − 1, G's sign in E4, no factor 2 in `x_dx_rule`, no β′ term in `dt_rule`, U₀ = 1/z, ε = 1 for ε = 1/n.
  `review/MustFail1321.lean` breaks the 10 non-control theorems of `ZEqSumDiff.lean` (12 errors) and
  `review/MustFail1321b.lean` the 37 of `ZEqChange.lean` (49 errors); every theorem uses only propext, Classical.choice
  and Quot.sound (`review/Axioms1321.lean`, `Axioms1321b.lean`). **(b).** `xi_ratio`: t ∂_t h(t/r) + r ∂_r h(t/r) = 0
  for r ≠ 0 and h differentiable at t/r, `xi_eq_zero_of_ratio` for a field equal to g(t/r) at every r ≠ 0, and
  `not_ratio_of_xi_ne`: ξφ ≠ 0 at a point rules out that form (`review/MustFail1317c.lean`, 3 errors;
  `Axioms1317c.lean`). **(b), the coordinates and the leading order (#1322).** `lean/DSS/RobertsXiBranch.lean`: for t <
  0 and r > 0 put τ = −ln(−t), x = r/(−t); for φ(t, r) = Φ(τ, x) with Φ differentiable at (τ, x), t ∂_tφ + r ∂_rφ =
  −Φ_τ, so ξ is −∂_τ at fixed x (`xi_eq_neg_dtau`), and (−t) ∂_tφ = Φ_τ + xΦ_x (`dt_eq`). A field with Φ_τ ≠ 0 at a
  point is not g(t/r) on any neighborhood of it, g differentiable there (`xi_eq_zero_of_ratio_near`, `not_ratio_near`).
  At the leading order of §1, y = √2βx/w, c = fw, w = √(β²x² − 1) and Π = y/(√2x), c Π = fβ (`c_mul_pi`). With the
  relation (∂_τ + x∂_x)Ψ = √n c Π for a field Ψ(τ, x) of ψ, ξψ = −√n c Π + x∂_xΨ (`xi_psi`), which is nonzero when x∂_xΨ
  is smaller than √n c Π in absolute value (`xi_psi_ne`) and equals −√n fβ ≠ 0 when x∂_xΨ = 0 and c Π is the leading
  order (`xi_psi_lo`); then ψ is not a function of t/r near the point (`not_ratio_branch`). **What is missing for (b).**
  The relation above is how the note's §4.2 defines ψ, with the normalization that §4.4 checks at D = 4. It is a
  hypothesis of the Lean statement and not a consequence of E1–E4, which do not contain ψ. The size of x∂_xΨ is the
  note's O(n^(−1/2)), which is not quantified. Also not in Lean: the integrated form ψ = √n ∫ fβ dτ + …, which does not
  enter ξψ; that the six papers' families are of the form h(t/r), which is the literature's list, not a theorem; and the
  limit κ → 0 of the Roberts-type solutions, an argument in words. **(a) and (b), checks.** `review/sympy_1322.py css`
  (K = 2, β and f constant), `tau` (K = 1, β(τ), f(τ) general, A₁, B₁ free) and `xi` share with the Lean only the text
  of the equations: they build the series with their own recursion (not `expand.py`'s and not `SuperCrit.lean`'s), put
  the truncation through the four z-forms, which must vanish through ε^K and not at ε^(K+1), compare the physical E1–E4
  of the fields built from it, differentiated by sympy, with the z-forms times the factors above (to 10⁻²⁵), and compare
  n^(K+1) times each z-form residual at n = 10³ and 10⁴ with the coefficient of ε^(K+1). `xi` differentiates Φ(−ln(−t),
  r/(−t)), checks ξ = −Φ_τ, ξh(t/r) = 0 and c Π = fβ. `css --mutate=drop`, `nodS`, `eps_n1`, `lead`, `order`,
  `tau --mutate=sign_q`, `nodS`, `lead`, `drop`, and `xi --mutate=xi_plus`, `xi_x`, `xi_ratio`, `regular`, `w2` each
  exit 1 (`sign_q` is vacuous for constant β). Controls: `control_decay_order`, `control_xi_sign`, `control_regular`.
  `review/MustFail1322.lean` breaks the 58 non-control theorems of `ZEqBridge.lean` (61 errors) and
  `review/MustFail1322b.lean` the 12 of `RobertsXiBranch.lean` (12 errors); every theorem uses only propext,
  Classical.choice and Quot.sound (`review/Axioms1322.lean`, `Axioms1322b.lean`).
- Row 27: Lemma R is *proved* by hand under (H_6a^M), which is *certified* for M = 1, 3 and 5 only, so a Lean proof
  would be conditional as the note is. Its "exactly the zeros" holds near the zero: the implicit function theorem
  gives Ŝ_H = h(Ŝ₁) only in a neighbourhood of Ŝ = 0, so the equality of zero sets on a whole box needs
  "r(u) = 0 only if Ŝ(u) = 0" as well, which the note's hypotheses state in a sentence and not as a condition. The
  size of ∂r₁/∂B₅ (10¹⁷) and the radius independence (2×10⁻⁴) are numbers of runs, not part of it.
- Row 27, proved in #1309 (`lean/DSS/LemmaRAlg.lean`, `LemmaRLocal.lean`, `LemmaRJac.lean`), under (H_6a^M)'s formal
  list and T_HH invertible, as the note's proof assumes. (a) `det_T_eq`: det T = det T_HH · det T̃ for matrices on
  `Fin m ⊕ Fin n`, and `schur_equiv` the same invertibility for continuous linear maps on E × F, E and F
  finite-dimensional (`EuclideanSpace ℝ (Fin m)` is one). (b) `graph_exists`: near 0 the set {Φ_H = 0} is the graph of a
  C¹ map h with h(0) = 0 and h′(0) = −T_HH⁻¹ T_H1, by the inverse function theorem on (s₁, s_H) ↦ (s₁, Φ_H s);
  `tau_exists`: τ(x) = Φ₁(x, h x) is C¹ with τ(0) = 0 and τ′(0) = T̃, equals Φ₁ on the graph, and vanishes only at 0
  near 0. (c) `lemmaR_jacobian`: for a differentiable f^r with r_H(p, f^r(p)) = 0 near p₀ and Ŝ(p₀, f₀) = 0, the
  derivative of p ↦ r₁(p, f^r(p)) is T̃ (I − G h′)⁻¹ J_s with G = ∂_fŜ₁ (∂_fŜ_H)⁻¹ and J_s = ∂_pŜ₁ − G ∂_pŜ_H;
  `lemmaR_part3` the same for the Schur complement of K = T DŜ; `simple_iff` the zero is simple for one iff for the
  other; `constraint_equiv` and `LemmaRAlg.sylvester_unit` give D − h′B = (I − h′G) D, so f^r exists exactly when I − G
  h′ is invertible. Scope of part 1: `lemmaR_part1_local` and `part1_local_u` prove, for Ŝ continuous at a zero, that
  for u near it r(u) = 0 iff Ŝ(u) = 0 and, on {r_H = 0}, r₁ = 0 iff Ŝ₁ = 0. On a whole box this is `part1_box` and needs
  "Φ s = 0 only if s = 0" as an added hypothesis; `counterexample_global` (Φ(x, y) = (x − x³, y), C^∞, Φ(0) = 0, DΦ(0) =
  id, Φ(1, 0) = 0) shows the formal list does not give it. Controls: `LemmaRAlg.control_no_schur` and
  `control_sylvester`, proved false at rational points; `review/MustFail1309.lean` breaks the other 32 theorems (35
  errors); `review/numeric_1309.py` checks (a), the Sylvester step and (c) on 50 random draws (m, n ≤ 9) by numpy, with
  `--mutate=drop_schur`, `swap_Gh` and `t11_for_tilde` each exiting 1; every theorem uses only propext, Classical.choice
  and Quot.sound (`review/Axioms1309.lean`).
- Row 40, proved in #1311 (`lean/DSS/BorderedJacobi.lean`), over ℝ and any finite index type. `bordered_det`: det [[A,
  b], [cᵀ, 0]] = −cᵀ adj(A) b for every square A, singular or not; `bordered_det_of_unit` is the case det A ≠ 0 by the
  Schur complement, and the general case follows because the identity holds on {A + s·1 invertible}, whose complement is
  the finite root set of the monic polynomial charpoly(−A), and both sides are continuous in s (Mathlib's matrix
  determinant lemma needs a unit determinant; its adjugate version is a TODO there). `hasDerivAt_det`: Jacobi's formula
  (det M)′ = tr(adj M · M′) for a path differentiable at a point, from the permutation expansion and
  `HasDerivAt.fun_finsetProd`. `adjugate_rankone`: if ker A = ℝ t with t ≠ 0, then adj A = t wᵀ. `det_J`: for M(0) t =
  0, ker M(0) = ℝ t and b = −k M′(0) t, det J = k (c · t) (det M)′(0), which is the note's displayed formula with k =
  2π/Δ² and c = e_p. `det_J_factor`: if det M(s) = s (s − l) g(s) with g differentiable at 0, det J = −k (c · t) l g(0);
  `det_J_eq_zero_iff`: for k, c · t and g(0) all non-zero, J is singular exactly when l = 0. That is the note's "J
  becomes singular exactly when a root of det M reaches the translation root", with the "generic, Jordan-type" condition
  g(0) ≠ 0 stated. Not in Lean: that the matrices of `dss_ell.py` satisfy (R1)–(R4) (the note checks them numerically,
  §1), and that J's smallest singular value carries the factor (the note says the determinant does not say which one
  does). Controls: `control_bordered_sign`, `control_jacobi_no_adj`, `control_detJ_sign`, each proved false at a
  rational point; `review/MustFail1311.lean` breaks the seven other theorems (7 errors); `review/numeric_1311.py` checks
  the bordered determinant (singular and generic A), Jacobi's formula, the rank-one adjugate and det J on 60 random
  draws (n ≤ 8) by numpy, with `--mutate=sign_b`, `bordered_plus`, `drop_adj` and `drop_ct` each exiting 1; every
  theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1311.lean`).
- Row 41, proved in #1311 (`lean/DSS/CssConstraint.lean`). With E1–E4 as the note writes them (G = (n − 1) c (b − 1))
  and M = (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²): `jet_M` says x M′ = −(n − 1) b M in jet variables (the derivatives
  of b, c, p, m at a point as numbers satisfying E1–E4, with x, x − c, x + c non-zero) and `hasDerivAt_Mc` for fields
  differentiable at x, with `HasDerivAt`. `jet_K` and `hasDerivAt_Kc`: c (p − m)/x − (p + m) has derivative 0. The note
  (`brady_map.py` check 2) states this at n = 2; sympy and Lean give it for every n, with b free. Controls:
  `control_jet_M_sign` and `control_jet_K_const`, proved false at n = 2, x = 1, b = 3, c = m = 0, p = 1;
  `review/MustFail1311b.lean` breaks the six other theorems (6 errors); `review/sympy_1311.py` checks both identities
  with n symbolic, that the jet formulas equal the chain rule, and the control point, with `--mutate=sign`,
  `drop_coupling`, `swap_xc` and `jet_drop` each exiting 1; every theorem uses only propext, Classical.choice and
  Quot.sound (`review/Axioms1311b.lean`).
- Row 48, proved in #1312 (`lean/DSS/WeakDirections.lean`), over ℝ and any finite index type. Mathlib has no singular
  values, so the right singular vectors vᵢ of J are the orthonormal eigenbasis of JᵀJ
  (`Matrix.IsHermitian.eigenvectorBasis`), σᵢ² its eigenvalues (`lam_pos`: all positive for J invertible), σᵢ =
  `sv J i`, unsorted, and σ₁ = `sigmaMin J` the smallest. `rowNorm_sq`: ‖eᵀ J⁻¹‖² = Σᵢ (vᵢ · e)²/σᵢ² (by (JᵀJ)⁻¹ = J⁻¹
  J⁻ᵀ and Parseval in the eigenbasis). `weak_bound`: for any finset S of directions with σᵢ ≤ s on S and V their span,
  |P_V e| ≤ s ‖eᵀ J⁻¹‖, where P_V e = `projV J S e` is the orthogonal projection (`projV_mem`, `projV_orth`;
  `weak_bound_div` is the note's "‖e_Δᵀ J⁻¹‖ ≥ |P_V e_Δ|/σ₄"). It takes S of any size and any s bounding S's singular
  values; the note's case is S the four weakest and s = σ₄, and the proof does not use that S holds the smallest ones.
  `sigmaMin_le`: for |e| = 1, σ₁(J) ‖eᵀ J⁻¹‖ ≤ 1, from the same sum with every σᵢ ≥ σ₁. `grip_invariant`: for T
  invertible with eᵀ T = eᵀ, eᵀ (J T)⁻¹ = eᵀ J⁻¹ (S6 of the note). `reparam_bound`: σ₁(J T) ≤ s/|P_V e| when P_V e ≠ 0,
  the note's "no reparameterization of the horizon data can lift the smallest σ above the old σ₄ by more than 0.03%":
  with |P_V e|² = 0.99949 the factor 1/|P_V e| − 1 is 0.0255% (`numeric_1312.py` (f)). Not in Lean: that number (#694)
  and the four weak σ of the horizon Jacobian; that the rows are unchanged (a change F → S F replaces J by S J, and the
  bound is then the one for S J); for a nonlinear change of unknowns z(y) with z_Δ = y_Δ, T is its Jacobian, so the
  statement holds at a point, as the note says. Controls: `control_grip` (without eᵀ T = eᵀ the row changes: J = 1, T =
  diag(2, 1)), `control_weak_half` and `control_sigmaMin_half` (the bounds with s/2 and 1/2 are false at J = 1);
  `review/MustFail1312.lean` breaks the 21 other theorems (22 errors); `review/numeric_1312.py` checks the identity and
  the bounds exactly over ℚ on J = U diag(σ) Vᵀ with rational orthogonal U, V (equality at e = v_k), with
  `--mutate=sigma_sq`, `small_s`, `sigma_max`, `keep_T`, `half` and `pct` each exiting 1; every theorem uses only
  propext, Classical.choice and Quot.sound (`review/Axioms1312.lean`).
- Row 43, proved in #1312 (`lean/DSS/CentreGauge.lean`, `CentreSeries.lean`) and #1316 (`CentreExist.lean`, the next
  bullet), over ℝ, with E1–E4 the equations of `CssConstraint.lean` (`CssConstraint.Eqs`). `eqs_scale` and
  `solves_scale` (Lemma B3.2): if (p, m, b, c) solves E1–E4 at x/λ, then (p, m, b, λ c)(x/λ) solves them at x, for λ ≠ 0
  and every n, in jet variables (derivatives b′/λ, c′, p′/λ, m′/λ) and for fields differentiable at the point
  (`HasDerivAt.scomp`). `centreMat`, `indicial_pow`, `det_centreMat` (Lemma B3.3's 2 × 2 system): at the centre c = 1, b
  = 1, G = 0, and with the terms that raise the power of x dropped, E3 reads −x p′ + p − (n/2)(p + m) = 0 and E4 reads x
  m′ − m + (n/2)(p + m) = 0; on x^j (α, β) they give the matrix [[1 − j − n/2, −n/2], [n/2, j − 1 + n/2]], with
  determinant −(j − 1)(j − 1 + n), invertible exactly when j ≠ 1 and n ≠ 1 − j (`centreMat_invertible_iff`), and at j =
  1 (n ≠ 0) the kernel α = −β, the free datum p₁ = −m₁ (`centreMat_one_ker`). `coeff_mem` (`lean/DSS/CentreSeries.lean`,
  the induction of Lemma B3.3, over a field K of characteristic 0 and formal power series): let b, c, p, m ∈ K⟦X⟧ solve
  E1–E4 (`Sol`, with G = (n − 1) c (b − 1) and `PowerSeries.derivative`) with b₀ = c₀ = 1, p₀ = m₀ = 0, p₁ = a, m₁ = −a,
  b₁ = c₁ = 0 (for n ≠ 0, 1 and b₀ = c₀ = 1 the equations at orders 0 and 1 force the others: `data_of_sol`;
  `coeff_mem_gauge` is `coeff_mem` with only b₀ = c₀ = 1, n ≠ 0, 1 and a = p₁), and n + k ≠ 0 for k < J. Then for every
  j ≤ J, b_j, c_j, p_j, m_j lie in the ℚ-algebra generated by n, a and the inverses (n + k)⁻¹, k < j: polynomials in the
  datum a with coefficients rational in n and poles only at n = −k, k < j, that is n = 0 and n = 1 − j′ for 2 ≤ j′ ≤ j,
  the note's statement. `step` is one order: at j = k + 2 the coefficient of E2 gives (n + (k + 1)) b_j = (middle terms
  of lower order), E1 gives j c_j = (n − 1)(b_j + ...), and E3, E4 give the 2 × 2 system with the matrix of
  `centreMat n j`, solved by `solve2` with the determinant −(j − 1)(j − 1 + n), a unit in the algebra. The coefficient
  equations come from `coeff_mul_split` (the end terms and the middle of a Cauchy product), `coeff_X_d`, `coeff_XX_d`
  and `coeff_X_c_d`. **Not proved here (see the next bullet for the existence):** the θ-harmonics and ω of the
  M-harmonic model, and that the formal series of Proposition 1 is the expansion of this solution at n = ∞.
  `review/sympy_1312d.py` solves E1–E4 order by order for symbolic n and a through order 6, checks that the residuals
  vanish, that the determinants are −(j − 1)(j − 1 + n), and that every pole of the order-j coefficients is at n = −k
  with k < j: the poles found are odd, n = −1 at orders 2 and 3, −3 at 4 and 5, −5 at 6, so the bound n = 1 − j is
  attained at even orders only, as the note's check for M = 1 says ("only the poles n = −1 and −3, spacing 2"); Lean
  proves the bound, not the absence of the poles at even n = −k. **Discrepancy with the note, corrected:** the operators
  printed in the proof of B3.3 had the signs of their lower-order terms flipped, "−x p_x − p + (n/2)(p + m)" and "x m_x
  + m − (n/2)(p + m)", whose determinant on x^j is −(j + 1)(j + 1 − n) (`det_note_printed`, `control_note_printed`,
  `sympy_1312.py` (d)), not the stated −(j − 1)(j − 1 + n). E3 and E4 of proof/C_selection.md §1 give the stated one,
  and the note now prints those operators; the lemma was right. Controls: `control_scale_no_c` (without the factor λ on
  c), `control_det_sign`, `control_note_printed` and, in `CentreSeries.lean`, `control_split_drop` and
  `control_solve2_plus`; `review/MustFail1312b.lean` breaks the eleven other theorems of `CentreGauge.lean` (14 errors)
  and `review/MustFail1312d.lean` the twenty-nine of `CentreSeries.lean` (32 errors); `review/sympy_1312.py` checks the
  scaling on jets and on an exact solution (p = m = 0, b = 1/(1 + K x^(1−n)), c = C(1 + K x^(1−n))), the indicial matrix
  of E3, E4 and its determinant, with `--mutate=scale_c`, `det_sign`, `swap_coupling` and `printed` each exiting 1, and
  `sympy_1312d.py` with `--mutate=coupling` and `allowed` each exiting 1; every theorem uses only propext,
  Classical.choice and Quot.sound (`review/Axioms1312b.lean`, `review/Axioms1312d.lean`).
- Row 43, the existence and uniqueness of the formal solution, proved in #1316 (`lean/DSS/CentreExist.lean`), over a
  field K of characteristic 0, for n with n + k ≠ 0 for every k ≥ 1 and any a ∈ K. `sol_coeff_vals` and `vals_coeff_eqs`
  (`coef_e1` to `coef_e4`): with b₀ = c₀ = 1 and p₀ = m₀ = 0, the coefficients of E1–E4 at order k + 2 hold exactly when
  b, c, p, m there equal `bval`, `cval`, `pval`, `mval`, which are the formulas of `step`: (n + k + 1) b = (middle terms
  of lower order), (k + 2) c = (n − 1)(b + ...), and the 2 × 2 system of `centreMat n (k + 2)` solved by the formula of
  `solve2` (`solve2_conv` is its converse) with the determinant −(k + 1)(n + k + 1) (`dt_eq`, `dt_ne`). `step` itself
  proves only membership in the algebra and not the values, so its coefficient computation is repeated as an
  equivalence. The formulas use only the coefficients below order k + 2 (`Agree`, `mid_congr`, `bval_congr` and the
  other `*_congr`). `st` builds the series by stages: stage j holds the four truncations below order j, and stage k + 3
  adds the order k + 2 coefficients, from the formulas, to stage k + 2. `bS`, `cS`, `pS`, `mS` take the order-i
  coefficient of stage i + 1 (`st_zero`, `st_stable`, `agree_st`, `built_vals`). `centre_sol`: they solve E1–E4 (`Sol`)
  with b₀ = c₀ = 1, b₁ = c₁ = 0, p₀ = m₀ = 0, p₁ = a, m₁ = −a; orders 0 and 1 (`sol_low`) need no condition on n, and
  order k + 2 needs n + (k + 1) ≠ 0. `centre_unique`: for n ≠ 0, 1 every solution with b₀ = c₀ = 1 and p₁ = a is the
  built one (`data_of_sol` gives the rest of the data at orders 0 and 1, then induction on the order with the formulas).
  `centre_exists_unique` states both as ∃!. `centre_coeff_mem` applies `coeff_mem` to the built series, and
  `centre_gauge_exists` is `coeff_mem_gauge` for it: a solution exists, is unique given b₀ = c₀ = 1 and p₁ = a, and its
  order-j coefficients lie in the ℚ-algebra of `S n a j`, with no solution assumed. The hypothesis n + k ≠ 0 for every k
  ≥ 1 is the note's list of poles taken over all orders: at n = −(k + 1) the order-(k + 2) coefficient of E2 reads 0·b =
  (middle terms), which is an obstruction unless the right side vanishes, and Lean does not treat that case.
  `review/sympy_1316.py` writes the recursion in exact sympy over ℚ(n, a), as `st` does, and compares it with `sp.solve`
  on the coefficient of x^j of E1–E4 through order 7: the two agree coefficient by coefficient, the residuals of E1–E4
  vanish, the determinants are −(j − 1)(n + j − 1), the order-0 and order-1 data are as stated, and b₂ has the pole n =
  −1; `--mutate=sumd`, `detsign`, `cdiv`, `ndiv` and `lowdata` each exit 1. Controls: `control_unique_no_datum` (without
  p₁ = a the series for a = 0 and a = 1 differ) and `control_dt_pos` (the determinant has the sign −(j − 1)(j − 1 + n));
  `review/MustFail1316.lean` breaks the forty-two other theorems of `CentreExist.lean` (53 errors); every theorem uses
  only propext, Classical.choice and Quot.sound (`review/Axioms1316.lean`). **Not proved:** the θ-harmonics and ω of the
  M-harmonic model, and that the formal series of Proposition 1 is the expansion of this solution at n = ∞ (the status
  "proved" is for E1–E4 as in the row's statement).
- Row 46, proved in #1312 (`lean/DSS/ConstantsMonotone.lean`), over ℝ and ℂ, for R′_n = (a n/ln n)^(1/2) with a = κ₁/cos
  κ > 0. `rhoMax_antitone` (B8 Lemma D): ρ_max(n) = (1 + R′_n)²/n is decreasing; it holds for every n > 1, the note's "n
  ≥ e" is sufficient, not sharp (`rhoMax_eq`: ρ_max(n) = (1/√n + √(a/ln n))²). `sum_le_at_n0`, `bound_transfer` (Lemma
  D, second sentence): a sum of terms c_i n^(e_i) with c_i ≥ 0 and e_i ≤ 0 is at most its value at n₀ for n ≥ n₀ > 0, so
  a bound proved at n₀ at every point of a region that does not depend on n holds for every n ≥ n₀. `Rp_sq_le`,
  `rho_le_rhoMax_n0` (B_chain Lemma D′): with Z_B = a/ln n₀ = R′²_{n₀}/n₀, R′_n² ≤ Z_B n for n ≥ n₀ and (1 + |x|)²/n ≤
  ρ_max(n₀) for |x| ≤ R′_n (through `rhoZ_antitone`: (1 + (Z n)^(1/2))²/n is decreasing). `lemmaW` (B8 Lemma W): for a
  finite sum Σ_{j<J, m<M} p_{jm} ε^j x^m with ε = 1/n, p_{jm} in a normed ℂ-space (vectors or operators), p_{jm} ≠ 0
  only for m ≥ m₀ and m − 2j ≤ w (w ∈ ℤ), ‖p(x)‖ ≤ θ^{m₀} X^w Σ_j (Σ_m ‖p_{jm}‖) ρ^j with X = 1 + |x|, θ = |x|/X, ρ =
  X²/n, for every x and n > 0. Not in Lean: that every bound of `b8m_bounds.py` is a sum of terms c X^a θ^b n^e with e ≤
  0 (the note's claim about the code), and the constants; `numeric_1312c.py` checks Z_B = κ₁/(cos κ ln n₀) = 0.0085 and
  Z_B cos κ = 0.008120 at κ = 0.3, κ₁ = 0.6, ln n₀ = 73.89 to the digits the note gives. Controls:
  `control_rhoZ_monotone`, `control_sum_pos_exponent` and `control_W_w_minus_one`; `review/MustFail1312c.lean` breaks
  the eleven other theorems (11 errors); `review/numeric_1312c.py` checks Lemma W on 300 random sums and the tight case,
  ρ_max on a grid, random sums with e ≤ 0 and Lemma D′'s numbers, with `--mutate=W_minus_one`, `ln_up`, `pos_exponent`
  and `kappa1` each exiting 1; every theorem uses only propext, Classical.choice and Quot.sound
  (`review/Axioms1312c.lean`).
- Row 42, proved in #1313 (`lean/DSS/OrderCounting.lean`), over ℝ and ℤ, on an abstract index set. A predicate
  "different" `D k h` on pairs (k, h), k ∈ ℕ, h ∈ ℤ, |h| ≤ k, h ≡ k (mod 2), that holds for one of the note's three
  reasons (`Reasons`: (i) h is outside the space, odd |h| ≥ M + 2 or even |h| ≥ M + 3; (ii) a different factor (k₁, h₁),
  k₁ < k, the other factors having total order k − k₁ ≥ |h − h₁|; (iii) a tuned term, k = k′ + k″, with a different (k′,
  μ) and k″ ≥ |h − μ|, or the mirror, a different (k″, h − μ) and k′ ≥ |μ|) satisfies `order_bound` (k + |h| ≥ T if
  outside forces 2|h| ≥ T, by strong induction on k), hence `lemmaO`: k ≥ 2M + 4 − |h|, and `lemmaO_trunc`: k ≥ 2M + 2 −
  |h| for `amp_trunc.py` (its even harmonics stop at M − 1, so the first one outside is M + 1). Read off it:
  `sigma_same` (σ_j^{[M]} = σ_j for j ≤ M, σ_j at k = 2j + 1, h = 1), `sigma_same_trunc` (j < M, so σ_M is the first
  that can change in `amp_trunc.py`) and `f_same` (f_ν^{(k)} for k ≤ 2M + 2 − ν). `lemmaL`: in a product of factors
  (k_i, h_i) of total order k < 2M + 4 at most one factor is different (each has k_i ≥ M + 2, `order_ge`);
  `lemmaL_threshold` is the note's case k = 2M + 4 − |h|, h = Σ h_i ≠ 0; `lemmaL_linear`: for coefficients A, B with
  "different" meaning A ≠ B, the two products are equal or differ by one factor's difference times the common factors
  (`prod_sub_prod_one`). `lemmaC`: for s in a complete normed space with ‖δ_{j+1}‖ ≤ κ ‖δ_j‖, 0 ≤ κ < 1, s converges and
  ‖s_∞ − s₁‖ ≤ κ/(1 − κ) ‖s₁ − s₀‖ (`lemmaC_M` in the note's indexing, s₇ and δ₅; `lemmaC_sup` for sup bounds D_M, with
  the uniform tail D₅ κ^j/(1 − κ)). `hasDerivAt_tuned`, `identityH`: for a tuned path f(λ) (Ŝ_H(λ, f(λ)) = 0 near [0,
  1], differentiable) with ∂_f Ŝ_H invertible, d/dλ Ŝ₁(λ, f(λ)) = G(λ), G the note's Schur complement ∂_λŜ₁ − ∂_fŜ₁
  (∂_fŜ_H)⁻¹ ∂_λŜ_H, and s¹ − s⁰ = ∫₀¹ G; `identityH_ftc` is g(1) − g(0) = ∫₀¹ g′. Two points where Lean's statement is
  sharper than the note's text. (1) The note's step (ii) says "by induction"; a strong induction needs k₁ < k, which the
  note does not state, and a factor of order 0 (the constants c₀ of the background, as in c₀σ_{M+2}) allows (k₁, h₁) =
  (k, h). With k₁ ≤ k the claim is false (`order_bound_control_le`: D = {(0, 0)} meets every other hypothesis). In the
  expansion the same-order unknown is fixed by lower orders and the tuning, which is reason (iii); `Reasons` states that
  as k₁ < k. (iii) has the same shape as (ii) (a different factor of order k′ and the others of order k″ ≥ |h − μ|). (2)
  Lemma L's second sentence (Δσ_{M+1} is a real-linear functional of y^{(M+2)}_{±(M+2)}) needs the expansion, and only
  its product-level core, "at most one factor differs" and the linearity of a product's difference in it, is proved
  here; `lemmaL_control_zero` shows the restriction h ≠ 0 is needed (at h = 0, k = 2M + 4: (M + 2, M + 2) and (M + 2,
  −(M + 2)) both differ). Lemma C is true without (T3) in a complete space; (T3) only says the limit is the untruncated
  s_∞. Identity H takes the tuned path as given (the implicit function theorem gives it locally; its continuation over
  [0, 1] is what "(H_T) holds along the path" assumes), and G(0) = 0 is not proved. Controls: `order_bound_control` (the
  bound 2M + 5 fails: the threshold is sharp, at (M + 2, M + 2) with M = 1), `order_bound_control_le`,
  `lemmaL_control_zero`, `lemmaC_control` (κ = 1) and `hasDerivAt_tuned_control` (the Schur term with a plus sign);
  `review/MustFail1313.lean` breaks the 19 other theorems (20 errors); `review/numeric_1313.py` computes the least set
  closed under the three reasons for M = 1, 3, 5, 7 (its minimum of k + |h| is 2M + 4, or 2M + 2 for `amp_trunc.py`, and
  it is exactly {k + |h| ≥ 2M + 4}, so the three reasons give nothing beyond the bound), checks Lemma L by brute force,
  Lemma C on random increments and Identity H by Newton and Gauss–Legendre at 40 digits, with `--mutate=out_low`,
  `loose_order`, `claim_plus`, `l_with_zero`, `c_kappa`, `h_plus`, `h_noinv`, `h_transpose` and `lin_sign` each exiting
  1; every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1313.lean`).
- Row 49, proved in #1313 (`lean/DSS/KolExponents.lean`), over ℝ. P(s) = s² + n s + 2n with n = D − 2 (the note's P(s),
  whose derivation from the Ricci tensor is the note's sympy check): for n ≥ 8, P(s) = 0 exactly at s± = (−n ± √(n² −
  8n))/2 (`P_eq_zero_iff`, `roots_D` for D ≥ 10; the roots meet only at n = 8, `sPlus_eq_sMinus_iff`). `sPlus_sub_le`:
  for n ≥ 16,
  |s₊ + 2 + 4/n + 16/n² + 80/n³| ≤ 1032/n⁴ (from (a − s₊)(a + n + s₊) = P(a) and P(a) = 448/n³ + 896/n⁴ + 2560/n⁵ + 6400/n⁶ at
  a = −2 − 4/n − 16/n² − 80/n³), so `sPlus_asymptotic`: s₊ = −2 − 4/n − 16/n² − 80/n³ + O(n⁻⁴) as n → ∞; the next
  coefficient is −448 (`review/sympy_1313.py`, not in Lean). `P_div_tendsto`: P(s)/n → s + 2 at fixed s. Controls:
  `roots_control` (n < 8), `sPlus_asymptotic_control` (79 for 80) and `P_div_tendsto_control`;
  `review/MustFail1313b.lean` breaks the 13 other theorems (15 errors); `review/sympy_1313.py` expands s₊ by sympy and
  by the fixed point s = −2 − s²/n to n⁻⁹, checks the bound and the limit −448 in mpmath, with `--mutate=coef80`,
  `bound_small` and `limit_s` exiting 1 (and five more for rows 50–51); every theorem uses only propext,
  Classical.choice and Quot.sound (`review/Axioms1313b.lean`).
- Row 50, proved in #1313 (`lean/DSS/KellerSegel.lean`), over ℝ, for D > 2. The equations are transcribed, not derived:
  the profile equation S″ = αS − DS² + xS′(1 − S) − (D + 1)S′/x of `solver/harmony/brownian/sp_bvp2.py` (SC02 (97)),
  which is the residual of the note's `explicit_profile.py` at α = 2, and the linearization of `linearization_check.py`
  (both in the raw-data folder `AC23-sprite1/`, read at commit e31035b; the scripts are not in this repository).
  `hasDerivAt_S0`, `hasDerivAt_S1`, `hasDerivAt_S2`: S₀ = 4/(D − 2 + x²) has derivatives S₀′, S₀″, S₀‴ of the closed
  forms. `profile_eq`: S₀ solves the profile equation at α = 2 for x ≠ 0 (at x = 0 the term S′/x is 0/0, which Lean
  divides to 0; the equation holds there as a limit, not literally); `profile_residual`: at a general α the residual is
  −(α − 2) S₀, so α = 2 is forced. `crossing`, `crossing_unique`: S₀(0) = 2z/D holds exactly at z = 2D/(D − 2), with
  S₀′(0) = 0 (`S0_zero`); `x2S0_tendsto`: x² S₀ → 4, the decay A x^(−α) with α = 2. `hasDerivAt_psi`, `hasDerivAt_psi1`,
  `psi_eq`: ψ_g = 2S₀ + xS₀′ = 8(D − 2)/q² with the derivatives used; `linRes_eq`: the linearized residual of ψ_g at λ
  is −2(λ − 1)ψ_g, so `linRes_one` it solves the equation at λ = 1 and `linRes_not_solution` at λ = 1.3 the residual is
  −(24/5)(D − 2)/q², non-zero, the sympy output of the note's script. The note's "z = 2D/(D − 2) at every D" holds for D
  > 2 (for D ≤ 2 the profile has a pole on the real axis). Controls: `profile_control` (D for D + 1, the note's
  `--mutate=geom`), `linRes_control` and `crossing_control`; `review/MustFail1313c.lean` breaks the 17 other theorems
  (17 errors); `review/sympy_1313.py` recomputes the residuals by sympy, with `--mutate=geom`, `lam13` and `cross` each
  exiting 1; every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1313c.lean`).
- Row 51, proved in #1313 (`lean/DSS/FreeFieldFacts.lean`). `C1_ne_zero`: for ω ≠ 0 real, μ odd and s = iμω, none of s +
  ½, (1 + s)/2 and 1 + s/2 is a pole of Γ, each Γ is differentiable there and non-zero, and C(1, s) = Γ(s + ½)/(Γ((1 +
  s)/2) Γ(1 + s/2)) ≠ 0 (Lean's Γ is 0 at a pole, so finiteness is stated as "not a pole" and "differentiable").
  `C1_eq_Cns`: it is `Proposition2.Cns` at n = 1, so the first fact is the case n = 1 of row 2's `Cns_ne_zero`, which is
  stated for every n : ℕ, while the paper's Proposition 2 and row 2's text start at n ≥ 2. `binom_series`,
  `binom_series_zpow`, `binom_series_ge`: Σ_{k ≥ N} C(k, N) λ^(k−N) = (1 − λ)^(−N−1) for ‖λ‖ < 1 in any normed field
  (from `hasSum_choose_mul_geometric_of_norm_lt_one'`); `half_series`: 2^(N+1) at λ = 1/2, the gain of the Choptuik
  form. Not in Lean: that C(1, s) is the light-cone coefficient (`review/sympy_1313.py` checks it against mpmath's ₂F₁
  at t = 1 − 10⁻⁴⁰; row 5 proves the connection formula) and the note's numbers at n = 98. Controls: `C1_control` (s =
  −½, a pole of Γ(s + ½)) and `binom_control` (the power −N); `review/MustFail1313d.lean` breaks the 6 other theorems (6
  errors); `review/sympy_1313.py` checks |C(1, iμω)| ≥ 0.126 for μ = 1, 3, 5, ω = 0.3 … 4 and the series for N = 0 … 9,
  with `--mutate=kappa2` and `series_N` exiting 1; every theorem uses only propext, Classical.choice and Quot.sound
  (`review/Axioms1313d.lean`).
- Row 47, proved in #1314 (`lean/DSS/LemmaG.lean`), for a system y′ = F(u, y) on a complex normed space. `local_unique`:
  two solutions of y′ = F(u, y) near q with the same value at q, F analytic at (q, y(q)), agree near q (F is strictly
  differentiable there, so Lipschitz in y; the difference w has ‖w′‖ ≤ L‖w‖ and Grönwall,
  `norm_le_gronwallBound_of_norm_deriv_right_le`, along the segment from q gives w = 0). `eqOn_of_solves`: analytic
  solutions on a preconnected open set that agree at one point agree on it
  (`AnalyticOnNhd.eqOn_of_preconnected_of_eventuallyEq`). `gluing`: for G₀ and T 0, …, T (N − 1) open (the note's T₁, …,
  T_N), y and each f m analytic solutions on G₀ and T m, M m = T m ∩ (G₀ ∪ ⋃_{l < m} T l) preconnected and holding a
  point q where f m agrees with y (q ∈ G₀) or with f l (q ∈ T l, l < m), there is g analytic on G₀ ∪ ⋃ T m with g = y on
  G₀ and g = f m on T m (induction over the tiles; the new function is f m on T m and g elsewhere, which is g on the
  whole union so far because f m = g on M m). What the covering's numbers supply is listed in the file's docstring (C2:
  T_m ⊂ D_m; C7: M_m connected; C3, C5, C6: the point q). Three points where Lean's statement differs from the note's.
  (1) The solutions need only be analytic on T_m, not on the disc D_m ⊃ T_m. (2) F must be analytic at every (u, f(u))
  on the graphs (`Ω` is a hypothesis). The covering's system meets this: the certificate integrates `lemma6_usys.SysU`,
  whose right side is polynomial in the state and in z = 1/u, so it is analytic for every u ≠ 0. (3) The note's "f is y⁺
  (if q_m ∈ G₀) or the f_l of an earlier tile" is stated as a disjunction; the glued function equals each, so one case
  is enough. Controls: `connected_control` (G₀ = {\|Re u\| > 1}, y = 1 on the right and 0 on the left, T₀ a disc meeting
  both, f₀ = 0 agrees with y at a point of the left part and no glued function exists) and `agreement_control` (y = 0,
  f₀ = 1 on the same disc); `review/MustFail1314.lean` breaks the 6 other theorems (7 errors); `review/numeric_1314.py`
  integrates y′ = 1/(2y) (Runge–Kutta 4, no closed form) on a chain of five annular-sector tiles with connected meeting
  sets (the solutions agree to 1.3 × 10⁻¹¹ on every meeting set) and on two wide tiles meeting in two components (f_B =
  −f_A on the second one), with `--mutate=skip_conn`, `bad_q` and `ode` each exiting 1; every theorem uses only propext,
  Classical.choice and Quot.sound (`review/Axioms1314.lean`).
- Row 45, proved in #1314 (`lean/DSS/B5Geometry.lean`, Lemma 4, and `lean/DSS/B5Kernels.lean`, Lemma 5), for 0 < κ ≤ π/4
  and 0 < r, 0 < Z (the note's r_n, Z_n); the note's parameters are arbitrary subject to these. Lemma 4, in U = 1/z with
  d = e^{−iα_z} = (−sin κ, −cos κ): 𝒲 lies in the sector (`wcal_sector`, through `inSector_iff`: the sector is the cone
  Im U ≤ 0, Re U cos κ − Im U sin κ ≥ 0) and in \|U\| ≥ cos κ/Z (`wcal_norm_ge`, from `cos_mul_le_norm_move`: \|U + s
  d\| ≥ cos κ \|U\| for U in the sector, s ≥ 0), in z the stated annulus and angles (`wcal_z_form`), and 1/z ∈ 𝒲 for z ∈
  𝓜⁺ (`mplus_subset`); closure under the two backward moves (`wcal_move_d`, `wcal_move_scale`); \|e^{(U_s − U)/2}\| =
  e^{−as} (`norm_exp_move`); c ≤ sin κ (`cc_le_sin`), sin κ ≤ 1/√2 (`sin_le_inv_sqrt_two`) and \|U\|²/\|U + s d\|² ≤
  e^{2c⁺s/\|U\|} (`ratio_le`; the note's monotone function ln(1 − 2cx + x²) + 2cx is replaced by e^{−t} ≤ 1 − t + t²/2
  and 2c² ≤ 1); ℓ strictly decreases (`ell_move_d` for s > 0, `ell_move_scale` for λ > 1, U ≠ 0). Lemma 5: `fast_kernel`
  (q ≥ −2, ‖1/U‖ ≤ Z, a − (q + 2) sin κ Z > 0; the integral over s ∈ [0, s_e] of \|e^{1/(2t) − 1/(2z)}\| \|g(t_s)\|
  \|t′(s)\| is ≤ G\|z\|^{q+2}/(a − (q + 2) sin κ Z), with |dt| = ds/\|U_s\|² proved in `norm_deriv_pathF`),
  `slow_kernel` (q > −1, 0 < r ≤ \|z\|; the radial path t_ρ = (ρ/\|z\|) z has \|t_ρ\| = ρ and \|t′\| = 1),
  `bmode_kernel` (ε > 0, exponent (1 + ε)/(2ε), any bound S ≥ \|t g(t)\| on the path: the note's \"sup\" is the least
  such S). G ≥ 0 is not assumed; it follows from the bound at the start of the path. The Lean integrals are interval
  integrals, which are 0 for a non-integrable integrand, so integrability of g is not needed. Not in Lean: that the
  integrands of B5(1) satisfy \|g(t)\| ≤ G\|t\|^q, and the values of a, κ, Z, q, n. No discrepancy with the note (the
  note's \"strict decrease\" needs s > 0 and λ > 1; the note's constants hold as stated). Controls: `sector_control`
  (the forward move leaves the sector), `ratio_control` (c for c⁺ fails at U = d, s = 1: 1/4 against e^{−2}),
  `fast_control` (without b > 0 the bound is negative while the integral is not) and `slow_control` (q + 2 for q + 1);
  `review/MustFail1314b.lean` breaks the 32 non-control theorems of `B5Geometry.lean` (39 errors) and
  `review/MustFail1314c.lean` the 12 of `B5Kernels.lean` (12 errors); `review/numeric_1314b.py` checks 3356 random
  samples of Lemma 4 (a fifth at the extreme case U real, s = \|U\| sin κ) and the three integrals by mpmath quad with g
  = G\|t\|^q (the slow and b-mode bounds are attained to 10⁻³; the fast ratio is 0.17–0.80), with `--mutate=cos_bound`,
  `ratio_c`, `beta`, `d_plus`, `fast_a`, `slow_den` and `bmode_half` each exiting 1; every theorem uses only propext,
  Classical.choice and Quot.sound (`review/Axioms1314b.lean`, `Axioms1314c.lean`).
- Row 44, proved in #1314 (`lean/DSS/CharVariable.lean`). Ω = {Re x > 0} ∖ [1, ∞), Σ = {\|Im w\| < π/2}, T(x) = x²/(1 −
  x²), Φ = ½ Log T, Ψ(w) = e^w (1 + e^{2w})^{−1/2} (principal power). `T_mem_slitPlane`: T(x) is never in (−∞, 0] for x
  ∈ Ω (Im T = 2 Re x Im x/\|1 − x²\|², and on the real axis x < 1), so `Phi_mem_Sigma`: \|Im Φ\| = \|arg T\|/2 < π/2.
  `hasDerivAt_Phi`: Φ′ = 1/(x(1 − x²)), non-zero, so Φ is conformal. `Phi_injOn`: e^{2Φ} = T and T(x₁) = T(x₂) gives x₁²
  = x₂², hence x₁ = x₂ for Re > 0. `Phi_Psi`: Φ(Ψ(w)) = w for w ∈ Σ, since Ψ(w)² = e^{2w}/(1 + e^{2w}) gives T(Ψ(w)) =
  e^{2w} and Log e^{2w} = 2w for \|Im 2w\| < π. `Psi_mem_Omega`: Re Ψ(w) > 0 (the argument of e^w is b = Im w and that
  of (1 + e^{2w})^{−1/2} is −p/2, p = arg(1 + e^{2w}) of the sign of b and \|p\| < π, so b − p/2 ∈ (−π/2, π/2)), and
  Ψ(w) ∉ [1, ∞) (it would make e^{2w} real and negative). Hence `Phi_bijOn`, `Psi_bijOn`, `Psi_Phi`: Φ : Ω → Σ is a
  conformal bijection with inverse Ψ. The note's proof goes through the simply connected Ω and the principal logarithm
  of ℂ ∖ (−∞, 0]; the Lean proof shows directly that Log T is defined on Ω. `phiR_bijOn`, `Phi_real`, `Psi_real`,
  `psiR_mem`: on (0, 1), Φ = ½ ln(x²/(1 − x²)) is a bijection onto ℝ with inverse e^w/√(1 + e^{2w}) ∈ (0, 1). Boundary
  values, as limits inside Ω from the stated side: `Phi_imag_axis` (x → it from Im x > 0: ½ ln(t²/(1 + t²)) + iπ/2, real
  part < 0), `Phi_imag_axis_neg` (x → −it from Im x < 0: the same with −iπ/2), `Phi_slit_above` and `Phi_slit_below` (x
  → x₀ > 1: ½ ln(x₀²/(x₀² − 1)) ± iπ/2, real part > 0). Not in Lean: x = ∞ ↔ ±iπ/2; the continuation of Ψ to every w
  except iπ(ℤ + ½) (the note's part 2, second sentence); that the note's \"w(x) ± iπ/2 as in B5.1(1)\" is this boundary
  value (a statement about B5.1). Controls: `slit_control` (Im Φ(2) = π/2, so Φ(2) ∉ Σ) and `bij_control` (Φ is even,
  hence not injective on {Re x ≠ 0}); `review/MustFail1314d.lean` breaks the 35 other theorems (45 errors);
  `review/numeric_1314c.py` checks Φ′ by sympy, Φ(x) ∈ Σ and Ψ(Φ(x)) = x for 20000 random points of Ω (near the slit,
  the imaginary axis and ∞) and Ψ(w) ∈ Ω, Φ(Ψ(w)) = w for 20000 points of Σ at 60 digits, the real case and the boundary
  values at ε = 10⁻³⁰, with `--mutate=deriv_sign`, `denominator`, `psi_plus`, `no_slit`, `axis_sign` and `slit_re` each
  exiting 1; every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1314d.lean`).
- Row 27, the existence of f^r, proved in #1310 (`lean/DSS/LemmaRExist.lean`). The note's part 2 takes a
  differentiable f^r with r_H(p, f^r(p)) = 0 and says it exists when I − G h′ is invertible. `fiberEquiv`: with
  W = I − G h′ invertible, ∂_f r_H = T_H1 B + T_HH D = T_HH (D − h′B) is invertible, with inverse
  D⁻¹ (I + h′ W⁻¹ G) T_HH⁻¹ (`alg_left`, `alg_right`; `LemmaRAlg.sylvester_unit` is the matrix form).
  `lemmaR_exists`: for Ŝ and Φ of class C¹ at the zero (the note says "C¹" for Φ only; Ŝ needs it for the inverse
  function theorem), P, E and F complete, there is φ differentiable at p₀ with φ(p₀) = f₀ and r_H(p, φ(p)) = 0 for
  p near p₀, from the inverse function theorem for (p, f) ↦ (p, r_H(p, f)). `lemmaR_full` joins it with
  `lemmaR_jacobian`: p ↦ r₁(p, φ(p)) has derivative T̃ W⁻¹ J_s at p₀, with no f^r given. `control_no_fr`: with W = 0
  (Φ(x, y) = (x, y + x), Ŝ(p, f) = (p − f, f), so r_H(p, f) = p) no f^r exists near 0; `control_inverse`: the inverse
  of I − h′G is not I + h′G. `review/MustFail1310.lean` breaks the 7 other theorems (8 errors);
  `review/numeric_1310.py` checks the fiber map, its inverse, f^r by Newton's method and the derivative of r₁ on 40
  random nonlinear maps (m, n ≤ 6), with `--mutate=drop_Winv`, `sign_h`, `drop_TH1B`, `det_plus` and `drop_schur`
  each exiting 1; every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1310.lean`).
- What row 27 does not cover: part 1 on a whole box (it needs "Φ s = 0 only if s = 0", which the formal list of
  (H_6a^M) does not give); (H_6a^M) itself, certified for M = 1, 3 and 5 only; that f^r is unique (the inverse
  function theorem gives one local solution, and `lemmaR_jacobian` holds for any differentiable one); the matrices of
  (a) and the maps of (b) and (c) are stated separately (the matrix identity is not derived from the map form); and
  the numbers of runs (∂r₁/∂B₅ ≈ 10¹⁷, radius independence).
- Row 28: proved in `lean/DSS/EEGMap.lean` for fields y, σ, u, c of (τ, x) differentiable at a point with x ≠ 0, by
  the map Π = y/(√2 x), Ψ = σ/(√2 x²), Ω = u/x², f = c, ε_E = 1/(n + 1): `map_3a` (3a) = E2/x² (n + 1 ≠ 0),
  `map_3b` (3b) = E1/(x² c) (c ≠ 0, ∂_x ln f the derivative of `Real.log`), `map_3c` (3c) = A/(√2 x²), `map_3d`
  (3d) = B/(√2 x³), `map_AB` and `map_BB` (A = E3 − E4, B = E3 + E4 of model.rs under p = (σ + y)/2, m = (σ − y)/2,
  b = 1 + u/(n − 1), n ≠ 1) and `map_b` ((n − 1) times model.rs's b equation is E2). The derivatives of the mapped
  fields are proved to be the true ones (`hasDerivAt_PiF_x` and the others), and `core_*` state the same identities in
  jet variables. Six controls are proved false at rational points (ε_E = 1/n, Ψ with √2 x, (3b) without 1/x, E3 + E4
  for A, E3 − E4 for B, (b − 2) in the b equation), and `review/MustFail1308b.lean` breaks the 26 other theorems
  (26 errors). The independent check is `review/sympy_1308b.py`: it writes the mapped derivatives by hand in jet
  variables and the residuals from the note's text, where `eqmap.py` differentiates the mapped fields with sympy;
  six mutations each exit 1. Every theorem uses only propext, Classical.choice and Quot.sound
  (`review/Axioms1308b.lean`).
- What row 28 does not cover: the residuals are those of `eqmap.py`'s docstring and `second_order_eeg.py`; that they
  are the equations of EEG's papers is a reading of the text, not a result. `eqmap.py` takes (3a)–(3d) of
  arXiv:2601.14358 and the note's §1 cites (S36)–(S39) of arXiv:2611.07007; `second_order_eeg.py` writes (S36)–(S39) as
  the same four equations, up to (S37) = (3b) × f x, but that the two papers print the same equations was not checked.
  The reading 1/x in (3b), printed 1/r, is the note's. The rest of §1 is not covered: the series for f, Ω, Π, Ψ, the
  corrected Π₃, β̃ = √(2(1 + 1/n)) F_n and the μ identity stay in sympy over a generic β̃(τ).

Rows 37–39 are proved in `lean/DSS/FactoredBand1.lean` with Mathlib v4.34.1 (#1133). Their checks are those of
`hp/derive_band1.py`, which is on branch `wip/i1129-factored` (97e30d72), not in main. Row 38 holds at a point for
fields differentiable in t there (and in θ, for the nonlinear row), with any coefficient functions; check 3's ε^k parts
for k = 2..4 and check 5, the band-1 equation solved exactly at n = 12, stay in sympy. Each of rows 37–39 has controls
proved false at a rational point (N/t for N/(t (1 − t)), (1 + a)^(N − 1), a dropped (−1)^l, a shifted binomial index),
and `review/MustFail1133.lean` restates nine of the lemmas with those breaks under the true proof scripts. Every
theorem uses only propext, Classical.choice and Quot.sound.

Row 6 is proved in `lean/DSS/Proposition1.lean` with Mathlib v4.34.1 (#1135), for the M-harmonic model of paper/math
(def:Mmodel, main e2549719). The fields are formal series in ε = 1/n with coefficients in R[x], R a commutative algebra
over a field of characteristic 0. ∂_θ is any linear map of R (a derivation is not needed), and P_M any linear map that
is idempotent, commutes with ∂_θ and fixes F and the K_k. Each equation is multiplied through by ε.

- `Data.existsUnique_sol` and `Data.lemmaB1M`: exactly one solution with the ansatz, every order truncated, and the
  structure of Proposition 1 (parities, lowest degrees, G_k(1) = 0), for every F, ω_k and K_k.
- `proposition1`: the same with P_M the identity, in the paper's equations (eq:sum, eq:diff, eq:E12).
- `Data.sol_harm`: the harmonic content, when ∂_θ and P_M keep a grading of R and F and the K_k are odd.
- `Data.sol_sym`: M_k(x) = P_k(−x) at every order. `firstOrders`: eq:firstorders.

Every lemma has a control proved false at a rational point (∂_θ = id, F = 1, K_k = 0, ω_k = 1; F = T in ℚ[T] for the
harmonic content), and `review/MustFail1135.lean` restates 13 of the lemmas with breaks under the true proof scripts
(23 errors). Every theorem uses only propext, Classical.choice and Quot.sound.

Lean applies one projection P to every product; def:Mmodel projects each product onto the harmonics of its result.
`lean/DSS/Proposition1Proj.lean` (#1135) proves that the two models have the same solutions.

- `Data.solMM_iff_sol` and `Data.lemmaB1M_MM`: let P split into maps P0 and P1 onto the even and odd harmonic classes
  of a ℤ/2 grading, idempotent, commuting with ∂_θ, with P1 fixing F and the K_k (`Data.Split`). Then def:Mmodel's
  system, with P0 on each even product, P1 on each odd one and the matching truncation (`Data.SolMM`), has the
  solutions of the single-projection system, so exactly one. The step is `cwm_congr`: two maps that agree on a class
  project a series in that class alike, and `sol_harm` puts every product of a solution in the class of its result.
- `mmodel_existsUnique` and `mmodel_sol_iff`: the same for R the complex trigonometric polynomials
  (`AddMonoidAlgebra ℂ ℤ`), with ∂_θ e^{iνθ} = iν e^{iνθ}, P0 keeping even |ν| ≤ M + 1 and P1 odd |ν| ≤ M (`tp_split`),
  for every M, ω_k and every F and K_k with odd harmonics |ν| ≤ M.

Its controls: P_M and its even part differ on e^{iθ} (`control_cwm_congr`), the odd harmonics are not closed under
products (`control_grading`), and P_M's even part is not a split projection (`control_split`).
`review/MustFail1135y.lean` restates all 31 theorems with breaks under the true proof scripts (48 errors), and every
theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1135y.lean`). An independent check in exact
Gaussian rationals (raw `I1135-mac/proj/check_proj.py`) transcribes the four equations by hand and compares the
per-product and the P_M residuals coefficient by coefficient to order 4 on random orders of definite parity, for M = 1,
3 and 5, and evaluates the 31 MustFail statements at their witnesses. It shares with the Lean proof the transcribed
equations and def:Mmodel's parity of each product. Its four mutations (an even harmonic added to S_1, the two
projections swapped, the even band cut to |ν| ≤ M, every witness e^{iθ} replaced by 1) each fail.

Row 21 is proved in `lean/DSS/Route3Tail.lean` and `lean/DSS/Route3Head.lean` with Mathlib v4.34.1 (#1135), for
notes/P6_route3.md §10 and §11 at the physical ω = 2π/1.64389375.

- Lean proves B1 and B4 of §10.1 for real ω and labels, and B5's two facts: r_m increases for m ≥ 1 when ω² ≤ 16, so
  Σ_l t_l t_{n−l} ≤ (2 + t₁) t_n (`lapse_sum`) and t_{j−k}/t_{j+1} ≤ ∏_{q≤k} (j − q + ½)⁻¹ = x^{k+1} inv_k(x) with
  x = 1/j (`t_ratio_invk`).
- `Cr_three`, `Cr_six`: the expression that `route3_bound.py`'s `Cr_sup` assembles, transcribed as `CrTot`, is at most
  22.609 with 3 triples and 45.217 with 6, for every x in [0, 1/10]. These are 19% below the note's 27.885 and 55.770,
  which bound the same expression by ball arithmetic over the whole x interval. Both are upper bounds, so the note's
  constants stand.
- `tail_minus`, `tail_zero`, `tail_plus`: given the bounds on C_λ(j), ρ^λ_j and r_j, |ΔR_j/K_ν| ≤ C_μ|p|ν/j² with the
  note's C_μ (28.4492, 56.8735, 4.76611×10⁶). `tail_total`: the sum over j ≥ j₀ = max(2ν, 10) is at most (3/5) C_μ|p|.
- Hand steps, hypotheses of those theorems: the reduction of r_j to `CrTot` at x = 1/j (B3 and B5's grouping,
  notes/P6_route3.md §10.1, after D_entire.md §6.3), §10.2's certified sups S_λ, and the weights P (B2) and W (B6).
  Row 20 proves B3's inequality and the weights for the families ν − 2 and ν + 2, `Route3Interior.lean` the
  reduction for the interior sum `rint`, `Route3Split.lean` that the model's r_j is `rint`, and `Route3W.lean` the
  weight W (below).
- The head: the upper ends of H_μ(ν) for odd ν = 3..99 (the ball recursion of `route3_head.py --certify`) and lemma
  B7's closed form beyond enter as `HeadEnclOK`, outside Lean like `EnclOK` in §4. `lean/tools/export_route3_head.py`
  writes them as rationals in `DSS/Route3HeadData.lean` (raw I1135-mac/row21). By `decide +kernel`, Lean checks that
  the entries' ν are exactly the odd 3..99, that each entry is at most Λ^head L^ν with L ≤ e^{0.736} (`Lexp_le`, a
  Taylor sum), and that head plus tail is at most Λ_whole e^{0.736ν} (§11.3's constants).
  `Route3HeadChecks.lean` proves the same head bounds from the model itself, without `HeadEnclOK` (below).

Controls proved false: r₁ < r₀ at the physical ω (so B5 needs m ≥ 1), the 3-triple surrogate above 22.608,
Σ_{2≤j<8} 1/j² > 1/2, and ν/(j₀ − 1) > 1/2 at ν = 5. Each head and whole check fails one unit below its constant, and
the cover fails without its first entry. `review/MustFail1135b.lean` restates 33 of the lemmas with breaks under the
true proof scripts (41 errors). Every theorem uses only propext, Classical.choice and Quot.sound.

Row 21's interior r_j is proved in `lean/DSS/Route3Interior.lean` (#1135), for B3 and B5 of notes/P6_route3.md §10.1.

- `rint` is `route3_cancel.py`'s interior: r_j = −(1/T^ν_{j+1}) Σ_τ [c_j Σ_{3≤i≤j} g^τ_i s^τ_{j−i}
  + Σ_{3≤i≤j} g^τ_i X^{τ₃}_{j+1−i} + (Σ_{0<l<j} X^{τ₁}_l X^{τ₂}_{j−l}) X^{τ₃}_0/(8(j + 1))], over the triples τ of the
  families +1, −1 and μ whose labels sum to ν and of which exactly one is the perturbation.
- B3's first sentence: these triples are (+1, +1, ν − 2), (+1, −1, ν) and (−1, −1, ν + 2) in all their orders, three,
  six and three (`trip_minus`, `trip_zero`, `trip_plus`).
- B5's grouping: |r_j| ≤ CrTot(n_τ, 2, ω, t₁, t₂, t₃, 1/j) νP|p|/j² for real ω ≥ 0 with ω² ≤ 20, ν ≥ 3, |μ| ≤ ν + 2,
  j ≥ max(2ν, 10) and |ρ^μ_l| ≤ P for l ≤ j + 1 (`rint_le`), from B3, B4 and the three sums of row 16 part B's
  `remainder_sup`.
- At the physical ω, with P = 1, 1 and 1.63996×10⁵ (B2 and `P_le`), this is the hypothesis on r_j of `tail_minus`,
  `tail_zero` and `tail_plus` (`rint_minus`, `rint_zero`, `rint_plus`). `tail_minus'`, `tail_zero'` and `tail_plus'`
  are those tail bounds with r_j = `rint`.

That the r_j of the one-step model is `rint`, that is, that ΔR_j/K_ν − Σ_λ C_λ(j)ρ^λ_j is this sum, is proved in
`lean/DSS/Route3Split.lean` (below). An mpmath transcription of `rint` agrees with `route3_cancel.py`'s remainder to
9×10⁻⁵⁸ (relative) at ν = 3, 4, 5, each μ, two ω and j from 10 to 40, and |r_j| j²/(CrTot νP|p|) is at most 0.071 for
ν = 3, 4, 5, 8 and j ≤ 60 (numerical evidence, raw I1135-mac/rj; the two share the inputs and the Pochhammer form of T).
Controls proved false: the triples without the degree condition (`control_label_only`), (ν + 2)ωx ≤ (1/2 + 2x)ω at
ν = 6, j = 10 (`control_LWx`), P = 1 for μ = ν + 2 (`control_P_one`) and B5's arithmetic at ν = 1 (`control_nu_one`).
`review/MustFail1135w.lean` restates all 30 lemmas with breaks under the true proof scripts (33 errors). Every theorem
uses only propext, Classical.choice and Quot.sound.

Row 21's split is proved in `lean/DSS/Route3Split.lean` with Mathlib v4.34.1 (#1135), for the one-step model of
notes/P6_route3.md §1 as `route3_cancel.py`'s `order3` and `dr_builder` build it: order-1 inputs X^r_l = d₀^r T^{λ_r}_l
with a filter on the total degree of a product, the order-3 sequence d̃ (`d3`), and ΔR_j/K_ν = R_{j+1} − R_j + ψ_j
(`dR`).

- `split_terms`: for any finite inputs, real ω and ν, and j ≥ 2, ΔR_j/K_ν is the near-end and far-end terms of every
  admissible triple and the de-mixing or ψ term of every input, each times its ρ, plus the interior r_j (`rintM`),
  with row 19's `near`, `far` and `single`.
- `split_family`: grouped by label, this is §10's split ΔR_j/K_ν = Σ_λ C_λ(j)ρ^λ_j + r_j with row 19's C_λ
  (`tail()`'s). `split_index` groups by input instead (`Cg`), as `route3_bound.py`'s families are for symbolic ν; at
  ν = 3 the perturbation μ = 1 then keeps its own coefficient beside the background's +1.
- `rintM_M3`, `split_M3`: for §10's inputs (+1, −1, μ) with amplitudes (−i, i, p), r_j is `rint`, linear in p.
  `Cg_minus`, `Cg_plus`: the label −1 has coefficient 0 for μ = ν − 2, and the label +1 for μ = ν + 2.
- `tail_split_minus`, `tail_split_zero`, `tail_split_plus`: |ΔR_j/K_ν| ≤ C_μ|p|ν/j² for the model itself, for ν ≥ 3 and
  j ≥ max(2ν, 10), from `tail_minus'`, `tail_zero'` and `tail_plus'`. `weight_pm` carries B6's ν|ρ^{+1}_{j₀}| ≤ W to
  every j ≥ j₀ and to the label −1 (B2(i), and |T^{−1}_l| = |T^{+1}_l| for real ω).

Taken here as hypotheses: §10.2's certified sups S_λ of the coefficients (`hC`), proved in `Route3Sup.lean`,
`Route3SupMinus.lean`, `Route3SupZero.lean` and `Route3SupPlus.lean` (below), and W at j₀ (`hW`), proved in
`Route3W.lean` (below). An independent check (raw `I1135-mac/split/split_check.py`, numerical evidence) compares the
Lean model's ΔR_j with `dr_builder` in python-flint at 256 bits (relative gap at most 1.6×10⁻⁵⁵ at ν = 3, 4, 5, 7, each
μ, two ω and nine j from 2 to 40), the four split forms with ΔR_j (the same), `Cg` with `tail()` at symbolic ν (at most
3.7×10⁻⁵⁹; `Cg_minus` and `Cg_plus` exactly 0), and hC, hW and the tail bound at the physical ω for odd ν = 3..11 and j
≤ 80 (largest ratios to their bounds 0.97124, 0.99982 and 0.01619). It shares with the Lean proof the transcription of
the definitions, not `order3`, `dr_builder`, `tail()` or `route3_bound.py`'s S_λ. Controls proved false: `split_sums` at
j = 1 (`control_j1`), `triple` without its far-end terms (`control_no_far`) and `adm_M3` without the degree filter
(`control_ok`). `review/MustFail1135zc.lean` restates the file's 37 theorems other than the three controls with breaks
under the true proof scripts (45 errors), and every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135zc.lean`).

Row 21's weight W at j₀ (B6 of notes/P6_route3.md §10.1, the hypothesis `hW` of `Route3Split.lean`) is proved in
`lean/DSS/Route3W.lean` with Mathlib v4.34.1 (#1135), at the physical ω = 2π/1.64389375 and for every ν ≥ 3, odd or
even.

- `norm_rho_sq`: for real w and ν, |ρ^{+1}_l|² = ∏_{m<l} fac((w/2)², ν², m), with fac(X, c, m) =
  ((m + ½)² + X)((m + 1)² + X)/(((m + ½)² + cX)((m + 1)² + cX)), from row 20's |a^λ_m|².
- `fac_anti`, `G_anti`: each factor, and so the product, decreases in X for c ≥ 1. `X_ge`, `X_le`: 3.6521 ≤ (ω/2)² ≤
  3.6522 (`Real.pi_gt_d6`, `Real.pi_lt_d6`).
- `W_three`, `W_four`: at ν = 3 and 4, ν²|ρ^{+1}_{10}|² ≤ W² with W = 4.729×10⁻⁴, by exact rational arithmetic at
  X = 3.6521 (ratios 0.99980 and 0.0011915). `W_five`: for real ν ≥ 5 each factor is at most
  (1 + (m + ½)²/X₀)(1 + (m + 1)²/X₀)/ν⁴ with X₀ = 3.6521 (`fac_le_crude`), so ν²|ρ^{+1}_{10}|² ≤ K/ν³⁸ ≤ K/5³⁸ =
  0.0012486 W² (`Kc_le`).
- `W_le`: ν|ρ^{+1}_{max(2ν, 10)}| ≤ W for every natural ν ≥ 3, by B2(i) from l = 10 (`B2_anti`). `weight_pm_W`,
  `tail_split_minus_W`, `tail_split_zero_W` and `tail_split_plus_W` are `weight_pm` and the three tail bounds of
  `Route3Split.lean` with `hW` discharged; `hC` is discharged by `Route3SupMinus.lean`, `Route3SupZero.lean` and
  `Route3SupPlus.lean` (below).

The note's B6 takes the sup over odd ν ≥ 3, by an arb product for ν ≤ 99 and a hand bound beyond. The Lean proof uses
neither and covers even ν too. Controls proved false, each through `not_le_of_G`: W lowered to 4.728×10⁻⁴
(`control_W_tight`, at ν = 3), l = 9 in place of j₀ = 10 at ν = 3 (`control_j9`) and ν = 2 (`control_nu2`,
2|ρ^{+1}_{10}| = 41.8 W). An independent check (raw `I1135-mac/route3w/check_w.py`, numerical evidence) computes
ν|ρ^{+1}_{j₀}| for ν = 3..2000 in mpmath at 40 digits from the complex steps a^λ_m, not from |a|²: the largest is
4.7281686×10⁻⁴ at ν = 3 (0.999824 W), and the values decrease in ν. It also checks the product form at 40 random
(w, ν, l) to 3.9×10⁻⁴⁰, the monotonicity and the crude bound at 2000 random rational points each, the rational
inequalities in exact fractions, and that the 21 must-fail statements are false at their points; its mutations `sq`,
`W`, `crude` and `wit` each fail. It shares with the Lean proof the definitions of a, ρ, ω and W and the rationals
3.6521, 3.6522 and 4.728×10⁻⁴. `review/MustFail1135zi.lean` restates the file's 21 theorems other than the three
controls with breaks under the true proof scripts (27 errors), and every theorem uses only propext, Classical.choice
and Quot.sound (`review/Axioms1135zi.lean`).

Component 0 of row 21's `hC`, §10.2's sup for the family ν of μ = ν (S = 1.1028 with d = 1), is proved in
`lean/DSS/Route3Sup.lean` with Mathlib v4.34.1 (#1135), at the physical ω = 2π/1.64389375 and for every natural
ν ≥ 3 and j ≥ 2ν.

- `Cg_ab`, `Pab_red`, `Cg_mul`: with α = (1 + iνω)/2 and β = (2 + iνω)/2, C·Q = p(P_R + iP_I) for
  Q = 64ν²(j + α)(j + β)(j + α − 1)(j + β − 1)(j + β − 2) and real polynomials P_R, P_I of degree 3 in j, from the
  near-end and far-end terms of `Route3Cancel` with i² = −1.
- `norm_C_sq`: in s = 1/ν and u = ν/j, ‖C‖²·4j⁴∏_c F_c = p²ν²(n_R² + n_I²), with F_c = (2 + csu)² + u²ω² for
  c = 0, ±1, ±2 (`PR_scale`, `PI_scale`, `prod_scale`, `sq_norm_Qc`); ∏F > 0 for j > 2 (`evP_pos`).
- `Fam.cover_sound`: a box evaluator in exact rationals (on a box with nonnegative ends each monomial lies between
  its values at the two corners) is sound for s ∈ [0, 1/3], u ∈ [0, 1/2] and ω in the box's range.
  `famNu_cover` checks n_R² + n_I² ≤ 4·1.1028²·∏F on 25 × 25 boxes with ω ∈ [3.8221, 3.8222] (`ω_ge`, `ω_le`)
  by `decide +kernel`.
- `C_zero_nu_le`, `hC_zero`: ‖C_ν‖ ≤ 1.1028|p|ν/j², the index 0 of `tail_split_zero_W`'s `hC`.

Controls proved false: the same check on 13 × 13 boxes (`control_cover12`), and the bound with 1 in place of
1.1028 at ν = 3, j = 10⁴, p = 1 (`control_S_one`, from the evaluator's lower side, `Fam.bad_sound`). An independent
check (raw `I1135-mac/route3c/check_c.py`, numerical evidence) compares C at 84 points (ν from 3 to 101, j from 2ν
to 10⁷, p = 1 and −2) from `route3_bound.py`'s family ν (`tail()`), from a transcription of the Lean definitions
and as p(P_R + iP_I)/Q (largest relative differences 2.47×10⁻³⁵ and 6.84×10⁻⁴¹), and the norm identity
(9.29×10⁻⁴¹). From `tail()`'s rational function alone it scans j²‖C_ν‖/(|p|ν) for ν = 3..400 at every integer j
from 2ν to 4000, 200 larger j up to 10⁹ and j = ∞, and on a 401 × 601 grid of the region: the largest is 1.0067538,
at ν = 3 as j → ∞ (s = 1/3, u = 0). It mirrors the box checks in exact fractions and checks that the 31 must-fail
statements are false at their points; its mutations `defs`, `ident`, `S`, `K105` and `wit` each fail. It shares
with the Lean proof the transcription of the definitions and the polynomials P_R, P_I, n_R, n_I and F_c, which it
parses from the Lean file; `tail()`, `route3_bound.py` and the sup scan are not shared.
`review/MustFail1135zj.lean` restates the file's 31 theorems other than the two controls with breaks under the
true proof scripts (35 errors), and every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135zj.lean`).

The other six components of row 21's `hC`, §10.2's sups for the families of the table below, are proved in
`lean/DSS/Route3SupMinus.lean`, `Route3SupZero.lean` and `Route3SupPlus.lean`, with shared lemmas in
`Route3SupG.lean` and the controls in `Route3SupCtl.lean` (Mathlib v4.34.1, #1135), at the physical ω and for every
natural ν ≥ 3 and j ≥ 2ν. With component 0 and `Route3W.lean` they discharge both hypotheses of `Route3Split.lean`'s
tail bounds.

| μ | label λ | d | S | grid | sup of j²‖C‖/(\|p\|ν^d), check_d.py |
|---|---|---|---|---|---|
| ν − 2 | ν − 2 | 1 | 0.56383 | 29 × 29 | 0.4777670 at s = u = 0 |
| ν − 2 | +1 | 2 | 0.92291 | 13 × 13 | 0.9130452 at s = u = 0 |
| ν | −1 | 2 | 1.0454 | 33 × 33 | 1.0108132 at ν = 3, j → ∞ |
| ν | +1 | 2 | 0.95300 | 21 × 21 | 0.9188072 at ν = 3, j → ∞ |
| ν + 2 | ν + 2 | 1 | 1.1776 | 17 × 17 | 1.0472282 at ν = 3, j → ∞ |
| ν + 2 | −1 | 2 | 2.6324 | 61 × 61 | 2.5757156 at ν = 3, j → ∞ |

- `near_mul`, `far_mul`, `single_mul` (`Route3SupG.lean`): for any labels and amplitudes and j > 2, a near-end,
  far-end or de-mixing term times Pr = (j + α_ν)(j + β_ν)(j + α_λ − 1)(j + β_λ − 1)(j + β_λ − 2) is a polynomial in j
  (the de-mixing term for λ ≠ ν and ω ≠ 0). `sq_norm_Pr`, `PF_pos`: ‖Pr‖² = PF/1024 with PF the product of
  (2j + k)² + (Xω)² over (k, X) = (1, ν), (2, ν), (−1, λ), (0, λ), (−2, λ), and PF > 0. `norm_id`, `bound_of`:
  K₀C·Pr = p(P_R + iP_I), the norm identity and a cover's bound give ‖C‖ ≤ S|p|ν^d/j². `cover_of_rows`: a cover
  holds when each of its rows does.
- For each family X (m2 and m0 in `Route3SupMinus.lean`, z1 and z0 in `Route3SupZero.lean`, p2 and p1 in
  `Route3SupPlus.lean`): `Cg_X`, `F2_X` write C as its near-end, far-end and de-mixing terms; `Cg_mul_X`:
  K₀C·Pr = p(P_R + iP_I) with K₀ = 128 for d = 1 and 64 for d = 2 and real polynomials P_R, P_I; `norm_C_sq_X`:
  ‖C‖²·c₀j⁴∏F = p²ν^{2d}(n_R² + n_I²) in s = 1/ν, u = ν/j, with c₀ = 16 for d = 1 and 4 for d = 2 (`PRX_scale`,
  `PIX_scale`, `prod_scale_X`, `evP_pos_X`); `famX_cover`: n_R² + n_I² ≤ c₀S²∏F on the table's boxes with
  ω ∈ [3.8221, 3.8222], one theorem per row by `decide +kernel` (174 rows); `C_X_le`: ‖C‖ ≤ S|p|ν^d/j².
- `hC_minus_all`, `hC_zero_all`, `hC_plus_all`: the hypotheses `hC` of `tail_split_minus_W`, `tail_split_zero_W` and
  `tail_split_plus_W`, as stated there. `tail_split_minus_WC`, `tail_split_zero_WC`, `tail_split_plus_WC`:
  |ΔR_j/K_ν| ≤ 28.4492, 56.8735 and 4766110 times |p|ν/j² for the model, for every natural ν ≥ 3 and
  j ≥ max(2ν, 10), with no hypothesis.

Controls proved false (`Route3SupCtl.lean`): each family's check on the grid with four fewer boxes per side, at its rows
23, 0, 28, 14, 12 and 56 in the table's order (`control_cover_X`, `cover_false_of_row`), and the bound with S′ = 0.47,
0.9, 1.01, 0.91, 1.04 and 2.57 in place of S (`control_S_X`, from the evaluator's lower side, `Fam.bad_sound`) at ν =
1000, j = 10⁶ for μ = ν − 2 and ν = 3, j = 10⁶ otherwise, where j²‖C‖/ν^d is 0.47609, 0.90939, 1.01081, 0.91881, 1.04722
and 2.57572. An independent check (raw `I1135-mac/route3d/check_d.py`, numerical evidence) compares C at 504 points
(each family, ν from 3 to 101, j from 2ν to 10⁷, p = 1 and −2) from `route3_bound.py`'s families (`tail()`), from a
transcription of the Lean definitions (at 80 digits, since its terms of order 1/j cancel) and as p(P_R + iP_I)/(K₀Pr)
(largest relative differences 1.52×10⁻³⁹ and 2.37×10⁻³⁹), and the norm identity (2.02×10⁻³⁹). From `tail()`'s rational
functions alone it scans j²‖C‖/(|p|ν^d) as for component 0 (the table's last column). It mirrors the box checks and the
controls in exact fractions and checks that the 267 must-fail statements are false at their points; its mutations
`defs`, `ident`, `S`, `K` and `wit` each fail. It shares with the Lean proof the transcription of the definitions and
the polynomials P_R, P_I, n_R, n_I and F_c, which it parses from the Lean files; `tail()`, `route3_bound.py` and the sup
scan are not shared. `review/MustFail1135zk.lean` to `review/MustFail1135zo.lean` restate the five files' 267 theorems
other than the twelve controls with breaks under the true proof scripts (42, 52, 42, 54 and 78 errors), and every
theorem, the controls included, uses only propext, Classical.choice and Quot.sound (`review/Axioms1135zk.lean`, 279
theorems).

The head is proved in `lean/DSS/Route3Ball.lean`, `Route3HeadKernel.lean`, `Route3HeadB7.lean`, `Route3HeadBound.lean`
and `Route3HeadChecks.lean` (#1135), for H_μ(ν) = Σ_{j<j₀} ‖ΔR_j/K_ν‖ of `Route3Split.lean`'s model M3(μ, 1) with
μ = ν − 2, ν and ν + 2 and j₀ = max(2ν, 10).

- `Route3Ball.lean`: complex balls with integer midpoints and radii in units of 2⁻²⁵⁶, each operation proved to enclose
  its exact result. ω's ball comes from Mathlib's twenty digits of π (`Real.pi_gt_d20`, `Real.pi_lt_d20`).
- `Route3HeadKernel.lean`: `Route3Split`'s recursion evaluated on those balls. `headTerm_mem`: the j-th ball contains
  ΔR_j/K_ν. `chk_sound`: when `chk` holds, which the kernel decides by evaluation (`decide +kernel`),
  H_μ(ν) ≤ (num/den) L^ν with L = 2.08756851758619 ≤ e^{0.736}.
- `Route3HeadB7.lean`, lemma B7 in closed form: for ‖p‖ ≤ 1, 0 < ω, ω² ≤ 20, ν ≥ 3, |μ| ≤ ν + 2, |ν − μ| ≥ 1 when
  μ ≠ ν, and ‖ρ^μ_l‖ ≤ P with P ≥ 1, `sum_dR_le` bounds Σ_{j≤n} ‖ΔR_j/K_ν‖ by
  N P A₀ (2 + 4n/3 + c₂ (2 − 1/(n + ½))) + (n + 1) 27P/(2ω), where N is the number of admissible triples,
  A₀ = (2 + t₁)²/8 and c₂ = (ν + 2)ω/2 + νω/2 + ν(ν + 2)ω²/8.
- `Route3HeadBound.lean`: H_μ(ν) ≤ G(ν) for ν ≥ 5 (`Hmu_le_Gq`) and G(ν + 1) ≤ L G(ν) (`Gq_step`), so the head bound
  holds from ν = 21, 19 and 31 on (`head_minus_far`, `head_zero_far`, `head_plus_far`), each base checked in rational
  arithmetic.
- `Route3HeadChecks.lean`: the kernel checks of the odd ν below those bases (31 theorems `chk_*`), and for every odd
  ν ≥ 3, `head_minus_le`, `head_zero_le`, `head_plus_le`: H_μ(ν) ≤ 0.011013, 0.058818 and 3.3073 times e^{0.736ν},
  the constants of `Route3Head.lean`. `whole_minus_le`, `whole_zero_le`, `whole_plus_le`: given a tail
  T_ν ≤ C_μ ν/(j₀ − 1) with §10's C_μ, H + T ≤ 1.0534, 2.1427 and 1.7464×10⁵ times e^{0.736ν}.

Controls proved false: H_{ν−2}(3) ≤ 1/10 and H_{ν−2}(3) ≤ 0.011012 L³, one unit below the head constant, from the
kernel's lower ends (`control_head_tenth`, `control_head_unit`, `above_sound`); G ≤ Λ^head L^ν one odd step below each
base (`control_base_minus`, `control_base_zero`, `control_base_plus`); and at ν = 21 the summed bound of `sum_dR_le`
at most G/100 (`control_sum_small`). An independent check (raw `I1135-mac/head/check_head_arb.py`, numerical evidence)
encloses the 960 terms ΔR_j/K_ν of the odd ν from 3 to 21, 19 and 31 with `solver/proof/route3_cancel.py`'s order-3
recursion in arb at 384 bits, and every arb ball meets the kernel's ball (largest kernel radius 3.34×10⁻⁷ of the
term). With F²'s sign flipped in the Lean evaluator all 960 terms fail, and with E scaled by 3/2 on the arb side 872
fail. It shares with the Lean proof only the model's definition (notes/P6_route3.md), from which both were written, not
the code or the arithmetic. `review/MustFail1135zv.lean` to `review/MustFail1135zz.lean` restate the five files' 120
theorems other than the six controls and the 31 kernel checks with breaks under the true proof scripts (41, 42, 23, 31
and 28 errors), and every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1135zv.lean`, 157
theorems).

`Route3Linear.lean` and `Route3Whole.lean` (#1135) prove the two links that `whole_*_le` takes as given, so the whole
sum holds with no hypothesis.

- `Route3Linear.lean`: for any inputs whose kept products have total degree 1, scaling each amplitude d_r by p^{g_r}
  scales ΔR_j/K_ν by p (`dR_scale`). The steps are lapG's bilinearity and the scaling of S_s, S_d, d̃_j, F², E, ψ and
  R_j. M3(μ, p) is M3(μ, 1) scaled, so ΔR_j(p) = p ΔR_j(1) for every complex p (`dR_M3`).
- `Route3Whole.lean`: `tail_minus`, `tail_zero` and `tail_plus` carry §10's tail to every complex p,
  ‖ΔR_j/K_ν‖ ≤ C_μ|p|ν/j² for j ≥ max(2ν, 10). `join`: a series of non-negative terms at most Cν/j² from j₀ ≥ 2 on
  converges, and its tail from j₀ is at most Cν/(j₀ − 1). `head_minus`, `head_zero` and `head_plus` scale the head by
  |p|. `whole_minus`, `whole_zero` and `whole_plus`: for every odd ν ≥ 3 and complex p, Σ_{j≥0} ‖ΔR_j/K_ν‖ converges
  and is at most 1.0534, 2.1427 and 1.7464×10⁵ times |p| e^{0.736ν}.

Controls proved false: linearity without the degree filter (a one-input model that keeps every degree has ΔR₀ = d³/8,
`control_scale_filter`), and the whole and head bounds without |p| at p = 1000 and p = 10 (`control_whole_p`,
`control_head_p`). An independent check (raw `I1135-mac/whole/check_whole_arb.py`, numerical evidence) computes ΔR_j/K_ν
with `solver/proof/route3_cancel.py`'s order-3 recursion in arb. ΔR_j(p) − p ΔR_j(1) contains 0 at 18000 terms (three p,
odd ν from 3 to 21, three μ, j < 200), with radius at most 4.5×10⁻⁶⁴ of |ΔR_j(1)|. At p = 0.3 − 1.7i the partial sums
over j < 1600 stay below the whole bounds (largest ratio 3.76×10⁻², at ν = 3, μ = 3), and every term from j₀ on below
C_μ|p|ν/j² (largest ratio 2.68×10⁻², at ν = 3, μ = 5). With every degree kept, all 600 terms fail linearity at ν = 3
(each μ) and at ν = 5, μ = 3, and none at the other 26 (ν, μ) pairs; and the bounds without |p| fail at p = 1000. It
shares with the Lean proof only the model's definition (notes/P6_route3.md), from which both were written.
`review/MustFail1135wa.lean` and `review/MustFail1135wb.lean` restate the two files' 33 theorems other than the three
controls with breaks under the true proof scripts (19 and 17 errors), and every theorem uses only propext,
Classical.choice and Quot.sound (`review/Axioms1135wa.lean`, 36 theorems).

Rows 2–5 are proved in `lean/DSS/Proposition2.lean`, `lean/DSS/Proposition2Connection.lean`,
`lean/DSS/Proposition2Selection.lean` and `lean/DSS/Proposition2Gauss.lean` with Mathlib v4.34.1 (#1135), for
Proposition 2 of paper/math with s = iμω, α = (1 + s)/2, β = (2 + s)/2 and κ = (n + 1)/2.

- Row 2, `Cns_ne_zero`: for every n, real ω ≠ 0 and odd μ, no Γ argument of C(n, s) is a pole, and C(n, s) ≠ 0.
- Row 3, `reduction`: on 0 < x < 1 the difference and sum equations give the second-order equation for y = p − m and
  the formula for p + m, assuming only first derivatives of p and m. `Lop_gauss`: for y = x w(x²) the operator is 4x³
  times Gauss's operator at z = x².
- Row 4: for ‖z‖ < 1 and no parameter a non-positive integer, d/dz ₂F₁(a, b; c; z) = (ab/c) ₂F₁(a + 1, b + 1; c + 1; z)
  (`hasDerivAt_F`, DLMF 15.5.1, termwise) and ₂F₁ solves Gauss's equation (`gauss_F`). Hence for Im s ≠ 0,
  y = x ₂F₁(α, β; κ; x²) solves row 3's equation on 0 < x < 1 (`y_solves`).
- Row 5, without the connection formula. Take σ = a + b − c off the poles and C = Γ(c)Γ(σ)/(Γ(a)Γ(b)).
  - `abel`: (1 − t)^σ ₂F₁(a, b; c; t) → C as t → 1⁻ when Re σ > 0 (DLMF 15.4.23).
  - `deriv_limit`: (1 − t)^(σ+m) dᵐ/dtᵐ ₂F₁(a, b; c; t) → C (σ)_m for every m with Re σ + m > 0.
  - `not_analytic`: ₂F₁ is not analytic at t = 1 from the left.
  - `coeff_unique`: if ₂F₁ = h₁ + C′ (1 − t)^(−σ) h₂ on a left neighbourhood of 1, with h₁ and h₂ analytic at 1 and
    h₂(1) = 1, then C′ = C.
  - For α, β, κ, where σ = s + 1 − n/2 and (1 − t)^(−σ) = (1 − t)^(n/2−1−s): `lightcone_coeff` (the limit is
    C(n, s) (σ)_m), `y_not_analytic` (y is not analytic at x = 1) and `lightcone_coeff_unique` (C′ = C(n, s)).
- Row 5, the connection formula (`Proposition2Connection.lean`), by the Wronskian of the two local solutions at t = 1,
  loc₁ = ₂F₁(a, b; σ + 1; 1 − t) and loc₂ = (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t).
  - `span_of_wr` (Cramer's rule): two solutions' Wronskian W = f g′ − f′ g (DLMF 1.13.4) obeys
    t(1 − t)W′ = −(c − (a + b + 1)t)W (`wr_deriv`; Abel's identity, DLMF 1.13.5, integrates it), so on an open
    preconnected I ⊆ (0, 1) where W(g, k) has no zero, every solution is A g + B k with constants A, B.
  - `wr_loc_ne_zero`: W(loc₁, loc₂) = (1 − t)^(−σ−1) V(t) with V continuous at 1 and V(1) = σ, so for σ ≠ 0 the
    Wronskian has no zero on some (1 − δ, 1). DLMF 15.10.5 gives V(t) = σ t^(−c); only V(1) is used, and Abel's
    formula is not needed.
  - `connection`: if σ ≠ 0 and no parameter of ₂F₁(a, b; c; ·), ₂F₁(a, b; σ + 1; ·) and ₂F₁(c − a, c − b; 1 − σ; ·)
    is a non-positive integer, then near t = 1⁻, for some constant A,
    ₂F₁(a, b; c; t) = A ₂F₁(a, b; σ + 1; 1 − t) + C (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t)
    (DLMF 15.10.21, with loc₁ and loc₂ the w₃ and w₄ of 15.10.13 and 15.10.14; the paper cites it as DLMF 15.8.4;
    A&S 15.3.6). The coefficient C comes from `coeff_unique`, the limit of DLMF 15.4.23, not from Gauss's sum.
  - For α, β, κ with Im s ≠ 0: `lightcone_connection`, the same with the coefficient C(n, s) of (1 − t)^(n/2−1−s),
    and `lightcone_connection_y`, the form of y = x ₂F₁(α, β; κ; x²) near x = 1⁻. These meet the hypothesis of
    `lightcone_coeff_unique`, so C(n, s) is the coefficient of the light-cone branch without a condition.
- Row 5, Euler's transformation, the first coefficient and Gauss's sum (`Proposition2Gauss.lean`), when no parameter of
  the ₂F₁ involved is a non-positive integer. Proposition 2 uses none of them.
  - `gauss_unique`: a solution h of Gauss's equation that is analytic on the unit disc and 0 at 0 is 0 there, since
    (m + c)h⁽ᵐ⁺¹⁾(0) = (m + a)(m + b)h⁽ᵐ⁾(0) for every m.
  - `euler`: ₂F₁(a, b; c; z) = (1 − z)^(c−a−b) ₂F₁(c − a, c − b; c; z) for ‖z‖ < 1 (Euler's transformation, DLMF
    15.8.1), since both sides solve Gauss's equation and are 1 at 0.
  - `connection_full`: the first coefficient of `connection` is A = Γ(c)Γ(−σ)/(Γ(c − a)Γ(c − b)). By `euler`,
    `connection` gives a decomposition of ₂F₁(c − a, c − b; c; ·) near 1 whose singular coefficient is A, and
    `coeff_unique` fixes it.
  - `gauss_sum'`: for Re(c − a − b) > 0 the series of ₂F₁(a, b; c; 1) converges absolutely (`summable_T_one`, by
    Gauss's sequence for Γ) and ₂F₁(a, b; c; 1) = Γ(c)Γ(c − a − b)/(Γ(c − a)Γ(c − b)) (Gauss's sum, DLMF 15.4.20).
    When c − a − b is not a positive integer it is the limit of `connection_full` as t → 1⁻, by Abel's theorem
    (`gauss_sum`). When it is one, it is the limit of that case as c moves by iε in the direction of Im c, by dominated
    convergence (`gauss_sum_int`).
- Row 5, the selection at x = 0 (`Proposition2Selection.lean`), by Abel's identity (DLMF 1.13.5) for row 3's
  equation: for n ≥ 2, μ W(f, g) is constant on 0 < x < 1 for any two solutions, with
  μ(x) = x^(n−2)(1 − x²)^(2+s−n/2) (`abel_Y`). Let y_r = x ₂F₁(α, β; κ; x²) and Im s ≠ 0.
  - `basis`: for n ≥ 2, x loc₁(x²) and x loc₂(x²) solve row 3's equation, and their Wronskian has no zero on
    0 < x < 1 (`wr_loc_ne_zero` near x = 1, then `abel_Y`).
  - `selection_of_tendsto`: a solution y with μ W(y_r, y) → 0 as x → 0⁺ is C y_r on 0 < x < 1, with y′ = C y_r′.
  - The paper's regularity for n > 2 is read as y and y′ bounded near 0⁺ (`selection`, n ≥ 3, where μ(0) = 0). Its
    parity for n = 2 is read as y odd and continuous at x = 0, with y′ bounded near 0⁺ (`selection_odd`, n ≥ 2, from
    `selection_zero`: y → 0 and y′ bounded). Continuity at x = 0 comes from condition (i) of the paper's DSS problem
    (regular at the centre), so its n = 2 step uses regularity and parity together. Parity alone does not select: at
    n = 2, sign(x)(1 − |x|)^(−s) is odd and equals the solution (1 − x)^(−s) on 0 < x < 1 (`ysol_two`), which tends
    to 1 at 0⁺ while every C y_r tends to 0 (`selection_two_control`).

The route of row 5 is the classical one: Cramer's rule with the Wronskian and Abel's identity, and the singular
coefficient from the limit rather than from Gauss's sum. Gauss's sum then follows from the first coefficient by Abel's
theorem, and for c − a − b a positive integer by a limit in c. Only its proof in Lean is done here.

`coeff_unique_control` shows that `coeff_unique`'s hypotheses can be met (at a = b = c = 1, where ₂F₁ = (1 − t)⁻¹).

Every row has a control proved false: C(2, −1) = 0 (α = 0), the reduction with n − 1 for n − 2, κ = n/2 in
`Lop_gauss` and κ = (n + 2)/2 in `y_solves`, ab/(c + 1) in the derivative, c + 1 in Gauss's equation, the binomial
exponent σ + 1, the Γ quotient inverted, c + j + 1 in the m-th derivative, the factor (σ)_m dropped, the right of t = 1
(where Mathlib's ₂F₁ is 0), the point x = 1/2, and `coeff_unique` without h₂(1) = 1. The connection formula has three:
σ = 0 in `wr_loc_ne_zero` (at a = b = 1, c = 2, where loc₁ = loc₂ and W ≡ 0), `span_of_wr` without W ≠ 0 (at a = 0,
b = −1, c = 0, where t solves the equation but is no combination of g = k = 1) and the coefficient doubled in
`connection` (at a = b = 1, c = 3/2). The selection has two: `selection_control` (no condition at x = 0: x loc₁(x²)
and x loc₂(x²) are not both multiples of y_r) and `selection_two_control` (at n = 2, (1 − x)^(−s) solves the equation
with y and y′ bounded near 0⁺ and tends to 1, so `selection` needs n ≥ 3). Euler's transformation, the first
coefficient and Gauss's sum have three: the exponent a + b − c in Euler's transformation (`euler_control`, at a = b = 1,
c = 3), Γ(σ) in place of Γ(−σ) in A (`connection_full_control`, at a = b = 1/2, c = 3/2) and Γ(a)Γ(b) in place of
Γ(c − a)Γ(c − b) in Gauss's sum (`gauss_sum_control`, at a = 1, b = 2, c = 4). `review/MustFail1135c.lean` restates
52 of the lemmas of `Proposition2.lean` with breaks under the true proof scripts (61 errors),
`review/MustFail1135d.lean` all 26 of `Proposition2Connection.lean` (34 errors), `review/MustFail1135e.lean` all 28 of
`Proposition2Selection.lean` (37 errors) and `review/MustFail1135ga.lean` the 24 of `Proposition2Gauss.lean` other
than its three controls (27 errors). Every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135ga.lean` checks the 27 of `Proposition2Gauss.lean`).

Row 11 is proved in `lean/DSS/FastEigenvalues.lean` with Mathlib v4.34.1 (#1135), for Lemma B2(M) of
proof/C_selection.md §3.2 at one point θ: Y = (p, m, b, c), and the θ-transport terms, which carry no n, left out as in
`solver/proof/fast_eigenvalues.py`.

- `rhs_split`: the right-hand side is n 𝓕₁ + 𝓕₀ exactly (`rhs_eqs` checks it against the equations of §1).
- `F1_eq_zero_iff`: for c ≠ 0, x ≠ 0 and x ≠ c, 𝓕₁ = 0 exactly when b = 1 and p + m = 0.
- `hasFDerivAt_F1`: at (p, −p, 1, c), for x ≠ 0 and x ≠ ±c, the Fréchet derivative of 𝓕₁ is the matrix `jac`.
- `charpoly_jac`: its characteristic polynomial is X²(X + 1/x)(X − λ_u) with λ_u = c²/(x(x² − c²)).
- `jac_right`, `det_R`: right eigenvectors (x + c, c − x, 0, 0) for λ_u, (−cp, −cp, x, −cx) for −1/x, and (1, −1, 0, 0),
  (0, 0, 0, 1) for 0. Their determinant is 2cx, so for cx ≠ 0 they are a basis and the zero eigenvalue is semisimple.
- `jac_left`, `det_L`: left eigenvectors (x, x, 2cp, 0), (0, 0, 1, 0), (x − c, x + c, 2cp, 0) and (0, 0, c, 1), in
  the same order; determinant −2cx.
- `hasDerivAt_Phi`: at c = 1, λ_u = −Φ′ with Φ = ln x − ½ ln(1 − x²).

The lemma's sentence on eigenvectors holds with fast modes read as coordinates and slow modes as directions. In the
perturbation (δp, δm, δb, δc), with δu = δp + δm and δv = δp − δm, the fast coordinates are x δu + 2cp δb (rate λ_u)
and δb (rate −1/x), and the zero eigenvalue's directions are pure δv and pure δc. The slow coordinates are
x δu − c δv + 2cp δb and c δb + δc, and the λ_u direction moves v as well as u (#1135).

Controls proved false: the factorization with x² + c² in place of x² − c² (`charpoly_control`), and `jac` without the p
in its b column as the derivative at p = 1 (`jacobian_control`). `review/MustFail1135f.lean` restates all 12 lemmas
with breaks under the true proof scripts (16 errors). Every theorem uses only propext, Classical.choice and Quot.sound.

The M-harmonic block of row 11 is proved in `lean/DSS/FastEigenvaluesM.lean` with Mathlib v4.34.1 (#1135), for
Lemma B2(M) of paper/math with def:Mmodel's projected products. V holds p and m on the odd harmonics |μ| ≤ M, W holds
b and c on the even harmonics |μ| ≤ M + 1, and [c ·], [c b], [p q], the constant 1 and ∂_θ are the model's (`harm M`).
Every item holds for any such products (`Products`; `hasFDerivAt_F1` also takes [1 b] = b), except the item for
real c, which is for `harm M`.

- `rhs_split`, `F1_slow`: the right-hand side is n 𝓕₁ + 𝓕₀ (`rhs_eqs` checks it against def:Mmodel's equations), and
  𝓕₁ = 0 at b = 1, m = −p for every p and c.
- `hasFDerivAt_F1`: at (p, −p, 1, c), where A = x² − x[c ·] and B = x² + x[c ·] are invertible, the Fréchet derivative
  of 𝓕₁ is `jac`.
- `charpoly_jac`: for every x, p and c, charpoly 𝒥 = charpoly Λ_u · (X + 1/x)^{dim W} · X^{dim V + dim W}, with
  Λ_u = ½(A⁻¹ − B⁻¹)[c ·] on V.
- `ell_jac`, `jac_right`: the left coordinates x δu + 2[[c δb] p] (moved by Λ_u) and δb (rate −1/x); the right
  directions (δu, δv) = ([c a], x a), carried to the one of Λ_u a, Y_b(β) for −1/x, and (ν, −ν, 0, κ) in the kernel.
- `jac_eq_zero_iff`, `jac_sq_eq_zero`: if [c ·] is injective, the kernel is the set of (ν, −ν, 0, κ) and the
  eigenvalue 0 is semisimple.
- `lemmaB2M`, `lemmaB2M_kernel`: for real c (c₋ₖ = c̄ₖ) the matrix (c_{μ−ν}) of [c ·] is Hermitian with eigenvalues γᵢ
  (`cmat_herm`, `harm_eig`). For x ≠ 0 and x² ≠ γᵢ², the characteristic polynomial is
  ∏ᵢ (X − γᵢ²/(x(x² − γᵢ²))) · (X + 1/x)^{#even} · X^{#odd + #even}, and if no γᵢ is 0 the kernel and semisimplicity
  above hold. For odd M, #odd = M + 1 and #even = M + 2 (`card_Od`, `card_Ev` of `FastEigenvaluesMReal.lean`).
- `charpoly_jac_const`: for constant c, Λ_u = λ_u(c₀) on all of V.

The lemma as written reads "for each harmonic" and "act diagonally on harmonics". The order-n terms are pointwise in
θ, so on the coefficients they are products, and [c ·] couples μ to μ ± 2, ± 4, … (`control_not_diagonal`). λ_u is
taken at the eigenvalues γᵢ of [c ·], which are c on every harmonic only when [c ·] is a multiple of the identity, as
for constant c. The count is #odd values λ_u, #even values λ_b and #odd + #even zeros, not one λ_u, one λ_b and two
zeros per harmonic (`control_count`). For an eigenvector a of [c ·] with eigenvalue γᵢ, the λ_u direction is
(δu, δv) = (γᵢ a, x a), the lemma's (2c, 2x) with γᵢ in place of c. The kernel statement needs every γᵢ ≠ 0
(`control_kernel_needs_injective`). The proposed text is on #1135.

The step from the real fields to their complex coefficients is the next paragraph's. An independent check in mpmath
(raw `I1135-mac/b2m/check_b2m.py`) builds the model from def:Mmodel's equations, takes 𝒥 as a difference quotient and
compares mp.eig's eigenvalues with the list above at M = 1, 3, 5 for real c depending on θ, at M = 3 for c with no
symmetry, and at M = 3 for the real fields on a grid of 32 angles with products taken pointwise (numerical evidence;
it shares the transcription of the equations and the claimed eigenvalues, not `jac` or the eigenbasis argument).
`review/MustFail1135za.lean` restates the file's 38 theorems other than the three controls with breaks under the true
proof scripts (46 errors), and every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135za.lean`).

Lemma B2(M) for the real system is proved in `lean/DSS/FastEigenvaluesMReal.lean` with Mathlib v4.34.1 (#1135), with
the products, 1 and ∂_θ of `harm M` and the hypotheses of `lemmaB2M`: p and c real, x ≠ 0 real, x² ≠ γᵢ².

- `card_Od`, `card_Ev`: for odd M, #odd = M + 1 and #even = M + 2 (`card_Od_even`, `card_Ev_even`: M and M + 1 for
  even M).
- `isReal_iff_field`, `mem_realY_field`: on a set of harmonics closed under k ↦ −k, the field Σ aₖ e^{ikθ} is real for
  every θ exactly when a₋ₖ = āₖ, that is when cj a = a, with (cj a)ₖ = ā₋ₖ. The real fields Y are the fixed points
  of cj on each of p, m, b and c.
- `F1_mem`, `rhs_mem`, `jac_mem`: [c ·], [c b], [p q], 1 and ∂_θ (with its i) commute with cj, so for real n, x and ω
  the right side and 𝓕₁ map real fields to real fields, and 𝒥 at a real point (p, c) maps real perturbations to real
  ones.
- `charpoly_fix`: if J is an antilinear involution and T a ℂ-linear map that restricts to TR on the fixed points of J,
  charpoly TR, mapped to ℂ[X], is charpoly T, and the fixed points have real dimension dim_ℂ V.
- `lemmaB2M_real`, `lemmaB2M_real_odd`: on the real fields 𝓕₁ has at (p, −p, 1, c) the real Fréchet derivative
  `jacR`, whose characteristic polynomial over ℝ is ∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{#even} · X^{#odd + #even}. For odd
  M = 2N − 1 that is 8N + 2 real unknowns, 2N values λ_u(γᵢ), −1/x with multiplicity 2N + 1 and 0 with multiplicity
  4N + 1. A characteristic polynomial does not depend on the basis, so this holds in def:Mmodel's cos/sin
  coefficients. The kernel statement is not restated for the real system.
- `quad_eq`, `eig_bounds`, `eig_iInf_iSup`: ⟨a, [c a]⟩ = (1/2π)∫₀^{2π} c|a|² dθ, so for real c every γᵢ lies between
  the infimum and the supremum of c(θ) over θ.

Controls proved false: bounds on c at θ = 0 and π only do not bound the γᵢ (`control_sampled`: c = 2 cos 2θ at M = 1
has γ = ±1), ∂_θ without its i does not keep real fields real (`control_no_i`), and on the set {1}, not closed under
k ↦ −k, the fixed points of cj have real dimension 0, not 1 (`control_nonsym`). `review/MustFail1135zg.lean` restates
33 of the file's 68 theorems with breaks under the true proof scripts (44 errors), and every theorem uses only propext,
Classical.choice and Quot.sound (`review/Axioms1135zg.lean`). An independent check in numpy (raw
`I1135-mac/b2real/check_b2real.py`) writes def:Mmodel in cos/sin unknowns on a grid of angles, with products taken
pointwise and projected, and the Jacobian by complex step. At M = 1, 3, 5 and 7 it compares the eigenvalues with the
list above and the γᵢ with min c and max c refined on a fine grid (numerical evidence; it shares def:Mmodel's equations,
the harmonic sets and λ_u, not cj, the products' sums or the characteristic polynomial argument).

The kernel and the eigenvectors of Lemma B2(M) on the real fields are proved in `lean/DSS/FastEigenvaluesMRealKer.lean`
with Mathlib v4.34.1 (#1135), with the hypotheses of `lemmaB2M_real` and, where named, that of `lemmaB2M_kernel`: no
γᵢ = 0.

- `kernel_real`, `finrank_ker`, `rootMult_zero`: with no γᵢ = 0, a real perturbation Y has 𝒥Y = 0 exactly when
  δp + δm = 0 and δb = 0, and 𝒥²Y = 0 gives 𝒥Y = 0. The real kernel has real dimension #odd + #even, the multiplicity
  of the root 0 of `jacR`'s characteristic polynomial over ℝ.
- `eig_real`, `charpoly_CR`: [c ·] maps the real odd fields to themselves and is symmetric there for the real inner
  product, so it has a real orthonormal eigenbasis aⱼ with real eigenvalues dⱼ, and ∏ⱼ (X − dⱼ) = ∏ᵢ (X − γᵢ).
- `dirs_real`: for real a with [c a] = d a, the real perturbation with (δu, δv) = (d a, x a) and δb = δc = 0 has
  𝒥Y = λ_u(d) Y; for real β, Y_b(β) is real with 𝒥Y_b(β) = −Y_b(β)/x; and x δu + 2[[c δb] p] of a real perturbation
  is a real odd field that moves by Λ_u.
- `eigenbasis_real`: with no γᵢ = 0, these directions for the aⱼ and for a real basis of the even fields, with the
  kernel's (ν, −ν, 0, 0) and (0, 0, 0, κ), form a real basis of the real system in which `jacR` is diagonal, with the
  entries λ_u(dⱼ), −1/x and 0. So 𝒥 is diagonalizable over ℝ on the real fields.

Controls proved false: without "no γᵢ = 0" the kernel statement fails (`control_kernel_needs_gamma`: at M = 1, x = 1
and c = 1 + 2 cos 2θ, whose γᵢ are 0 and 2, the real (2 sin θ, 2 sin θ, 0, 0) has 𝒥Y = 0), [c ·] with c not real does
not keep real fields real (`control_meo_real`: c = i), and with δu and δv exchanged the direction is not an eigenvector
(`control_exchanged`: M = 1, x = 2, c = 1, a = 2 cos θ). `review/MustFail1135zt.lean` and
`review/MustFail1135zu.lean` restate the file's 37 theorems other than the three controls with breaks under the true
proof scripts (17 and 22 errors), and every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135zt.lean`). An independent check in numpy (raw `I1135-mac/b2ker/check_b2ker.py`) writes
def:Mmodel's order-n part in cos/sin unknowns on a grid of angles, with the Jacobian by complex step, at M = 1, 3, 5
and 7. It compares the null spaces of the Jacobian and its square with #odd + #even, the eigenvalues of [c ·] on the
real odd fields with those of the Toeplitz matrix, the eigen-equations of the directions above and the diagonal form in
their basis. Its part 5 evaluates every mutated statement of the two MustFail files at the point its docstring names
(numerical evidence; it shares the harmonic sets, the projection of every product and the directions Y_u, Y_b, the left
coordinate, Λ_u and λ_u, from the paper for parts 1–4 and from the Lean file for part 5, not the Lean `jac`, the
cos/sin representation or the proofs).

Row 19 is proved in `lean/DSS/Route3Cancel.lean` with Mathlib v4.34.1 (#1135), for the one-step model of
notes/P6_route3.md §1 as `solver/proof/route3_cancel.py`'s `tail()` writes it: C_λ(j) from the near-end terms (i = 1, 2
of both convolutions), the far-end terms (i = j + 1), the de-mixing and the ψ normalisation, with real j → ∞.

- `Inputs.tendsto_jC`: for any finite inputs (labels, initial values, degrees and a filter on the total degree), any
  target ν, any ω ≠ 0 and any family λ, j C_λ(j) → Σ_{λ_r = λ} (κ_r − 1) F²_{ν−λ_r} d₀^r. Here κ_r is the factor on
  input r's ψ term (λ_r = ν) or de-mixing term (λ_r ≠ ν), 1 in the model.
- `Inputs.cancel`, `Inputs.cancel_nat`: in the model j C_λ(j) → 0 for every family, so C_λ has no j¹, j⁰ or j⁻¹ term.
  `cancel_h1`, `cancel_h3` and `cancel_nu` are the script's three cases, the last for every real ν, every ω ≠ 0 and all
  amplitudes.
- `h1_demix`, `h1_psi`, `h3_demix`: with E or h₂ times 3/2, the script's mutations, the limits are −i/8, −i/4 and i/8,
  the values in §2.
- `h1_symF`, `h1_symG`: at h1 the model's families +1 and −1 equal F and G of `exact_sigma._sym_tail` exactly, in j and
  ω. The two share the transcription of the recursion's terms, not the bookkeeping of triples, F² and E.

The proof is the mechanism that §2 reads off the symbolic result. For each input r, the two near-end i = 1 terms of each
of its triples give −d₀^p d₀^q d₀^r/4 (`lim_near`), and these add up to −F²_{ν−λ_r} d₀^r (`sum_near_eq`). Its
de-mixing or ψ term gives +F²_{ν−λ_r} d₀^r (`lim_single`). The i = 2 and far-end terms are O(j⁻²). So the cancellation
holds input by input, for any inputs, not only the script's three cases.

Not proved for row 19: that the remainder r_j of row 21's exact split ΔR_j/K_ν = Σ_λ C_λ(j)ρ^λ_j + r_j
(`Route3Split.lean`) is O(j⁻³) at fixed ν (the script checks this numerically with `--numeric`; `Route3Interior.lean`'s
`rint_le` bounds it by CrTot νP|p|/j²), and the j⁻² remainder (§3, §9–11). Controls proved false: the cancellation with
E times 3/2 (`demix_control`) and with h₂ times 3/2 (`psi_control`), both at h1. `review/MustFail1135g.lean` restates
all 33 lemmas with breaks under the true proof scripts (34 errors). Every theorem uses only propext, Classical.choice
and Quot.sound.

Row 20 is proved in `lean/DSS/Route3Weights.lean` with Mathlib v4.34.1 (#1135), for real ω and real labels. B1 and B4
are row 21's (`Route3Tail.lean`).

- B2(i): ρ_0 = 1 and |ρ_{l+1}| = |ρ_l| |a^λ_l|/|a^ν_l| (`norm_rho_succ`). For |λ| ≤ |ν|, |ρ^λ_l| decreases and is at
  most 1 (`B2_anti`, `B2_le_one`). The note states it for |λ| < |ν|; B3 also uses μ = ν, where ρ = 1.
- B2(ii): for |ν| ≤ |λ|, |ρ^λ_l| increases (`B2_mono`). For all real λ and ν it tends to
  P = |Γ(α_ν)Γ(β_ν)/(Γ(α_λ)Γ(β_λ))| (`B2_tendsto`), by Mathlib's `GammaSeq` limit and |n^{iy}| = 1. The reflection
  formula and Γ(z̄) = conj Γ(z) give |Γ(½ + iy)|² = π/cosh πy and |Γ(1 + iy)|² = πy/sinh πy, so
  P_{ν+2}² = ν sinh(π(ν + 2)ω)/((ν + 2) sinh(πνω)) ≤ e^{2πω}/(1 − e^{−2πνω}) (`Plim_sq`, `Plim_sq_le`).
- §10.2's P: at the physical ω, P_{ν+2} ≤ 1.63996×10⁵ for every real ν ≥ 3 (`P_le`, from e^{πω} ≤ 163995.5 by
  `Real.exp_one_lt_d9` and a Taylor bound). `weight_plus` and `weight_minus` are the weight hypotheses of row 21's
  `tail_plus` and `tail_minus` for the families ν + 2 and ν − 2.
- B3's inequality: |T^p_a T^q_b T^μ_c|/|T^ν_N| ≤ P_μ t_a t_b t_c/t_N for |p| = |q| = 1, |ν| ≥ 1 and c ≤ N (`B3`), with
  P_μ = 1 for |μ| ≤ |ν| (`B3_le`), P_{ν+2} for μ = ν + 2 (`B3_plus`), and 1.63996×10⁵ at the physical ω for ν ≥ 3
  (`B3_phys`). It needs only c ≤ N, not the note's a + b + c < N.

B3's first sentence, that in every interior term exactly one factor carries μ and the other two carry ±1, is a fact
about r_j's term list; `Route3Interior.lean` proves it with B5's grouping for the interior sum `rint` (row 21). W (B6)
is not proved. Controls proved false: B2(i) at λ = 3, ν = 1 (`B2i_control`), P_{ν+2} = 1 (`Plim_control`), the closed
form with ν and ν + 2 exchanged (`Plim_sq_control`) and B3's ratio at ν = 0 (`B3_control`).
`review/MustFail1135h.lean` restates all 42 lemmas with breaks under the true proof scripts (44 errors). Every theorem
uses only propext, Classical.choice and Quot.sound.

Row 22 is proved in `lean/DSS/L2Operator.lean` with Mathlib v4.34.1 (#1135), for the rows W and E^t_t of
notes/L2_MODE.md §8.3 as `solver/inner_pert/l2_mode.py --first-order --print` prints them: real functions of
(s, t, χ), every derivative the true partial derivative. The ℓ = 0 operator is the same rows on χ-independent fields
(`rowW_sph`, `rowE_sph`). The row's Mathlib column named a ring with a derivation; real calculus is closer to the
script.

- `rowW_conj`, `rowE_conj`: for any profile Y(χ) and (L, P, V₁, V₂) = sY (γ, ψ, v₁, v₂), W = sY W⁰[γ, ψ, v] + ψ b_Y and
  E^t_t = sY E⁰[γ, ψ, v] − γ b_Y/c, with b_Y = Y + (cot χ − tan χ) Y′/4.
- `bracket_cos_two`: b_Y = 0 for Y = cos 2χ. So with V₁ = V₂ = 0, W[sYγ, sYψ] = sY W⁰[γ, ψ] and
  E^t_t[sYγ, sYψ] = sY E⁰[γ, ψ] (`W_conj_l2`, `E_conj_l2`), §8.3's statement and the script's item 6. The same holds
  with warps V_k = sY v_k (`W_conj_l2_warps`, `E_conj_l2_warps`).
- §8.3's control: for Y = cos²χ, b_Y = ½, and the differences are ψ/2 in W and −γ/(2c) in E^t_t (`W_conj_cos_sq`,
  `E_conj_cos_sq`).

The hypotheses are s ≠ 0, c ≠ 0, sin χ ≠ 0 ≠ cos χ, and γ, ψ differentiable in s at the point. Nothing is assumed in t
or χ.

Not proved for row 22: that the two rows are the linearized Einstein-scalar rows (the transcription of the script's
output is the trusted step), the other rows of 𝓛₀, whether the constraint rows allow V₁ + V₂ = 0 for every ℓ = 2
perturbation (§8.5), and the reading λ = 2 − ℓ. Controls proved false: the conjugation of W and of E^t_t with cos²χ
(`W_control`, `E_control`, at χ = π/4) and b_Y = 0 for cos²χ (`bracket_control`). `review/MustFail1135i.lean`
restates all 22 lemmas with breaks under the true proof scripts (24 errors). Every theorem uses only propext,
Classical.choice and Quot.sound.

Row 23 is proved in `lean/DSS/L2Forcing.lean` with Mathlib v4.34.1 (#1135), for the rows W and E^t_t of
notes/L2_MODE.md §9.2 at κ = 1. The background is c and Φ smooth on an open set of the (s, t) plane, c ≠ 0, with the
leading rules c_s = Φ_t²/c and Φ_s = c⁻¹(c⁻¹Φ_t)_t (`Background`); every derivative is the true partial derivative.
F̃⁽²⁾, F̃⁽⁰⁾ and G are the rational functions of the t-jets P_k = ∂_t^kΦ and C_k = ∂_t^k c stored in
`solver/inner_pert/data/l2_c2_forcing.json`, and 𝓛₀ is row 22's pair of rows.

- `sum_W`, `sum_E`: F̃⁽²⁾ + F̃⁽⁰⁾ = 𝓛₀[(0, Φ_s)] in both rows, with right-hand sides −4c_sΦ_s/c and 2Φ_tΦ_ts/c²
  (`G_W`, `G_E`), equal to the stored G (`GW_eq`, `GE_eq`): finding 1.
- `F2W_heat`, `F0W_heat`, `F2E_heat`, `F0E_heat`, `G_W_heat`, `G_E_heat`: finding 2's table in the heat variables
  Y = 2Φ_t/c and S = 2Φ_s.
- `translation_W`, `translation_E`: 𝓛₀[(c_s, Φ_s)] = 0, so 𝓛₀[(c_s, 0)] = −(F̃⁽²⁾ + F̃⁽⁰⁾) (`lapse_W`, `lapse_E`):
  finding 3 and §9.2's control.
- The s-derivatives of the jets are reduced on the background with Schwarz's theorem (`comm`).

The background is not empty: c = (1 − 2s − 2t)^(−1/2), Φ = −½ ln(1 − 2s − 2t) is one (`wave`), and on it
G = (−4, 4) at (0, 0) (`wave_GW`, `wave_GE`).

Not proved for row 23: that the stored F̃⁽²⁾ and F̃⁽⁰⁾ are the O(1/n) residuals of the ℓ = 2 deformation and of the
ℓ = 0 shift (`l2_c2_forcing.py` derives them; their transcription from its JSON is the trusted step, compared term by
term by a sympy script that fails when one exponent is changed, raw `I1135-mac/row23`), κ ≠ 1, the O(1/n) part of the
background, and the other rows of 𝓛₀. Controls proved false on `wave` at (0, 0): the identity with the sign of
𝓛₀[(0, Φ_s)] flipped (`control_sign_W`, `control_sign_E`) and with the lapse half (c_s, 0) in place of (0, Φ_s)
(`control_lapse_W`, `control_lapse_E`). `review/MustFail1135j.lean` restates all 57 lemmas with breaks under the true
proof scripts (59 errors). Every theorem uses only propext, Classical.choice and Quot.sound.

Row 7 is proved in `lean/DSS/Proposition3.lean` with Mathlib v4.34.1 (#1135), for Proposition 3 of paper/math with
eq:E3 and eq:E4 written with every term on the left. They are linearized about a background p = ε^(1/2)P,
m = ε^(1/2)M, b = 1 + O(ε²), c = 1 − εG₁ + O(ε²), in the direction δp = e^(−nΦ)(A + εa₁ + ε²a₂),
δm = e^(−nΦ)(B + εb₁ + ε²b₂), δb = ε^(3/2)e^(−nΦ)β, δc = ε^(3/2)e^(−nΦ)γ, with ε = 1/n. "To the order shown" is read as
e^(nΦ)δE3 → 0 and e^(nΦ)δE4 → 0 as n → ∞.

- `expand3`, `expand4`: with h = ε^(1/2), h²·e^(nΦ)δE3 = T30 + h²T31 + h⁴Q3 exactly, a polynomial in h with no odd
  orders, and the same for E4. The background p and m, the O(ε²) parts of b and c, a₂, b₂, β and γ enter only Q3 and
  Q4. So e^(nΦ)δE3 → 0 exactly when its O(n) part T30 and its O(1) part T31 vanish (`res3_tendsto_iff`).
- `leading_iff`, `leading_B`, `Phi_unique`: for Φ′ ≠ 0 the O(n) parts have a non-zero solution (A, B) exactly when
  x(1 − x²)Φ′ = 1, which fixes Φ up to a constant, and then B = A(1 − x)/(1 + x).
- `solv_identity`, `solvable_iff`: the left null vector (1 + x, −(1 − x)) takes the O(1) parts to −2/(1 + x) times
  the defect of eq:transport, so (a₁, b₁) exist exactly when eq:transport holds; with G₁ = F²(1 − x²) it is the
  paper's form (`transport_F`). `proposition3` is the proposition at one point.
- `transport_iff_char`, `g_ode`, `ode_multiples`, `transport_iff_formula`: along θ = θ₀ + ω ln(1 − x²) eq:transport is
  dA/dx = kA with k = (1 + x − 2x²F²)/(x(1 − x²)). For continuous F the factor of eq:transportsol solves it, and every
  differentiable solution on 0 < x < 1 is a constant multiple of it. The factor is positive (`g_pos`), consequence (ii).
- `proposition3_full`: for continuous F and A differentiable on 0 < x < 1, with δm of amplitude A(1 − x)/(1 + x),
  a₁ and b₁ can be chosen at every point exactly when A has the form eq:transportsol.

Two sentences of the paper are imprecise (posted on #1135). "A non-zero solution needs x(1 − x²)Φ′ = 1" omits Φ′ = 0,
where (A, B) = (1, −1) solves the O(n) system (`control_slow`); the proposition is about the fast mode, Φ′ ≠ 0. And
after the proof, "confirms that they enter only at order ε^{3/2}e^{−nΦ}" gives the size of δb and δc, not their order
in the equations for δp and δm: there they enter at order εe^(−nΦ) (through n·δb·p and n·δc·(p + m), in Q3 and Q4),
which is what "smaller by 1/n" in the proof says.

Not proved for row 7 in this file: the size ε^(3/2)e^(−nΦ) of δb and δc (an input here; `Proposition3Orders.lean`,
below, proves it from eq:E12 at every WKB order) and the orders of the background (an input, from Proposition 1), the
transcription of eq:E3 and eq:E4 (the trusted step), uniformity of the tails in the point (x, θ) (the tails are fixed as
n grows in this file; `Proposition3Bdd.lean`, below, lets them vary with n at one point), the regularity of a₁ and b₁ in
(x, θ) (they are chosen point by point; their derivatives enter only Q3 and Q4), and the numbers after the proof
(consequences (i) and (iii) are in `Proposition3Cons.lean`, below). Controls proved false: the O(n) system without Φ′ ≠
0 (`control_slow`), eq:transport with the sign of its θ term flipped as the solvability condition
(`control_transport_sign`), the exponential of eq:transportsol without the prefactor x/(1 − x) (`control_prefactor`) and
item 2's expansion with δc of size ε^(1/2)e^(−nΦ) (`control_dc_scale`). `review/MustFail1135k.lean` restates all 42
lemmas with breaks under the true proof scripts (51 errors). Every theorem uses only propext, Classical.choice and
Quot.sound.

Row 7 with tails that vary with n is *proved in Lean* in `lean/DSS/Proposition3Bdd.lean` with Lean and Mathlib v4.34.1
(#1305). The leading data of a jet J at a point (x, θ) are fixed: x, ω, Φ′, the amplitudes A, B with their derivatives,
G₁. The tails T n (the background p and m with their derivatives, Bb and Cb, the O(ε²) parts of b and c, a₂, b₂, the
derivatives of a₁ and b₁, β and γ) may change with n, as long as each is bounded as n → ∞ (`TailBd`; bounded means
|f| ≤ C for all large n, with no limit needed). Then, for J with 0 < x < 1, Φ′ = 1/(x(1 − x²)) and B = A(1 − x)/(1 + x),
a₁, b₁ can be chosen so that e^(nΦ)δE3 → 0 and e^(nΦ)δE4 → 0 exactly when A satisfies eq:transport at the point
(`proposition3_bdd`). The proof is `orders_vanish_bdd`: if h²f = T₀ + h²T₁ + h⁴Q with Q bounded and h → 0⁺, then
f → 0 exactly when T₀ = T₁ = 0. Boundedness is needed in both directions, and the file proves it with two controls:
a tail Bb = n² (b − 1 of order 1) leaves h²·e^(nΦ)δE3 → −1 for a jet that satisfies eq:transport, whatever a₁ and b₁
are (`control_unbounded_if`); tails a₁ₓ = 4n and b₁ₓ = 4n/3 make e^(nΦ)δE3 and e^(nΦ)δE4 vanish for every n at a jet
that does not satisfy eq:transport (`control_unbounded_onlyif`). The closed forms behind the controls are checked by
`lean/review/sympy_1305.py`, which shares no code with the Lean (control: six mutations, each exit 1). The statement is
at one point, so it does not give uniformity of the tails over (x, θ). `review/MustFail1305.lean` restates the 22
non-control theorems with breaks under the true proof scripts (28 errors); `review/Axioms1305.lean` prints all 24
theorems, which use only propext, Classical.choice and Quot.sound.

Consequences (i) and (iii) of row 7 are proved in `lean/DSS/Proposition3Cons.lean` (#1135), for the leading-order
amplitude A of eq:transport at fixed n, with ⟨F²⟩ = (1/2π)∫₀^{2π} F² and H(θ) = ∫₀^θ F² − ⟨F²⟩θ.

- `chr_eq_iff`, `tendsto_chr`: every point lies on exactly one characteristic θ = θ₀ + ω ln(1 − x²), and each reaches
  x = 0 at θ₀.
- `int_kern_eq`, `int_kern_light_cone`, `light_cone_bound`: for continuous F and ω ≠ 0 the integral of eq:transportsol
  is (1/ω) times the integral of F² from θ(x) to θ₀. For F of period 2π it is −⟨F²⟩ ln(1 − x²) + (H(θ₀) − H(θ(x)))/ω,
  with H periodic and bounded, so the remainder is bounded uniformly in θ₀ and x.
- `gravity_le_one`, `gravity_light_cone`, `gravity_tendsto_zero`, `consequence_i`: gravity's factor exp(−∫₀ˣ …) does
  not depend on n, is at most 1 on 0 ≤ x < 1, equals (1 − x²)^⟨F²⟩e^ψ with |ψ| ≤ C, and tends to 0 at the light cone
  when ⟨F²⟩ > 0. The fast mode δp − δm = e^(−nΦ)(A − A(1 − x)/(1 + x)) is
  2A₀(θ − ω ln(1 − x²))·x^(2−n)(1 − x²)^(n/2 − 1 + ⟨F²⟩)·e^ψ with |ψ| ≤ C, for every n, x and θ; the paper's −s is
  the θ₀-dependence of A₀ along the characteristic.
- `centre_limit`, `regular_of_bounded`, `regular_of_tendsto_zero`, `consequence_iii`, `consequence_iii_vanish`: along
  a characteristic x^(n−2)(δp − δm) → 2A₀(θ₀) as x → 0⁺. If the fast mode is bounded near the centre with n > 2, or
  tends to 0 there with n ≥ 2, then A₀(θ₀) = 0, and a solution with that property on every characteristic is 0 on
  0 < x < 1.

Two passages of the paper are imprecise (posted on #1135). In (i), "multiplies it by about 40 over 0.72 ≤ x ≤ 0.9"
holds inward, from x = 0.9 to 0.72, as solver/largeD_fast_transport.py transports it; outward the factor is at most 1
(`gravity_le_one`). In (iii), "a solution regular at the centre therefore has A₀ = 0" reads the regularity of the full
solution as boundedness of the leading-order term at fixed n, while the WKB expansion holds at fixed x as n → ∞; the
Lean statements take the boundedness as their hypothesis. The step also needs n > 2: at n = 2 a bounded fast mode
allows A₀ ≠ 0 (`control_n2`).

Not proved here: that step, and the factor of about 40 in (i). `Proposition3Orders.lean` (below) carries (iii) to every
WKB order, so the step left open is the one from a regular solution to bounded terms of its WKB series. ⟨F²⟩ = 3.7234
for the paper's profile is proved in `Proposition3Mean.lean` (below). For that profile the independent check (raw
`I1135-mac/p3c`, numerical evidence) gives ⟨F²⟩ = 3.7234 and the ratio of maxima 41.48, the same as
solver/largeD_fast_transport.py, with the factor along single characteristics between 21.76 and 41.80 over 64 values of
θ₀. Controls proved false: item 2's remainder without ω ≠ 0 (`control_w0`) and with the sign of ⟨F²⟩ flipped
(`control_exponent_sign`), (iii) at n = 2 (`control_n2`) and the centre limit with x^(n−1) (`control_centre_power`).
`review/MustFail1135zb.lean` restates all 30 lemmas with breaks under the true proof scripts (36 errors). Every theorem
uses only propext, Classical.choice and Quot.sound.

⟨F²⟩ of a trigonometric polynomial is proved in `lean/DSS/Proposition3Mean.lean` with Mathlib v4.34.1 (#1135).

- `integral_cos_int`, `integral_sin_int`: ∫₀^{2π} cos mθ dθ = 2π [m = 0] and ∫₀^{2π} sin mθ dθ = 0 for m ∈ ℤ.
- `integral_trm`, `trm_mul`, `integral_trm_mul`: for j, k ≥ 1 the terms t_k = a cos kθ + b sin kθ have ∫₀^{2π} t_k = 0
  and ∫₀^{2π} t_j t′_k = π(aa′ + bb′) [j = k], with t_j t′_k written as cosines and sines of (j − k)θ and (j + k)θ.
- `avgF2_trig`, `avgF2_two_sines`: F = c₀ + Σ_{k∈S} (a_k cos kθ + b_k sin kθ) with 0 ∉ S has
  ⟨F²⟩ = c₀² + ½ Σ_{k∈S} (a_k² + b_k²); in particular ⟨(a sin θ + b sin 3θ)²⟩ = (a² + b²)/2.
- `avgF2_profile`, `light_cone_profile`, `consequence_i_profile`: the profile F = 2.72 sin θ + 0.22 sin 3θ of (i) has
  ⟨F²⟩ = 3.7234, which the paper rounds to 3.7. So for ω ≠ 0 gravity's factor is (1 − x²)^3.7234 e^ψ, and the fast
  mode is 2A₀(θ − ω ln(1 − x²))·x^(2−n)(1 − x²)^(n/2 − 1 + 3.7234)·e^ψ, with |ψ| ≤ C.

Controls proved false: two terms of one frequency are not orthogonal (`control_same_freq`: ⟨(sin θ + sin θ)²⟩ = 2), the
formula needs 0 ∉ S (`control_zero_freq`: cos 0θ = 1 has ⟨F²⟩ = 1, not ½), and ⟨(a sin θ + b sin 3θ)²⟩ is not a² + b²
(`control_no_half`). `review/MustFail1135zh.lean` restates all 13 theorems that are not controls with breaks under the
true proof scripts (14 errors), and every theorem uses only propext, Classical.choice and Quot.sound
(`review/Axioms1135zh.lean`). An independent check in mpmath (raw `I1135-mac/f2mean/check_f2mean.py`) integrates each
F² as written by quadrature, for 30 random trigonometric polynomials, 8 of them with a k = 0 term. For the profile it
computes gravity's factor by quadrature in x up to 0.99999 and in u = −ln(1 − x²) up to u = 10⁴ (numerical evidence).
It shares the definitions of ⟨F²⟩ and of the kernel and the profile's coefficients with the Lean proof, not the
product-to-sum step, the bound on H(θ) = ∫₀^θ F² − ⟨F²⟩θ or the periodicity argument.

Proposition 3 (iii) at every WKB order is proved in `lean/DSS/Proposition3Orders.lean` with Mathlib v4.34.1 (#1135).
It keeps every order of h = n^(−1/2): δp = e^(−nΦ) Σⱼ hʲUⱼ(x, θ), and δm, δb, δc the same with Vⱼ, Bⱼ, Cⱼ. At each
point the background is a series in h with p and m of order h, b = 1 + O(h³) and c = 1 − h²F(θ)²(1 − x²) + O(h³)
(`Background`), the form of Proposition 1's background. eq:E12 is written with every term on the left, as eq:E3 and
eq:E4 are.

- `E1`, `E2`, `lin1`, `lin2`, `hasDerivAt_E1`, `hasDerivAt_E2`: eq:E12 and its linearization.
- `S1_link`–`S4_link`, `S1_map`–`S4_map`, `S3_trunc`: h²e^(nΦ) times each linearized equation is one expression Sᵢ
  over any commutative ℝ-algebra, with X for h. At real h ≠ 0 it is h² linᵢ at n = 1/h², and for polynomials in h
  its power series is the polynomial whose value at h is that of the equation.
- `coeffS1`, `coeffS2`, `coeffS3`, `coeffS4`: once β and γ start at order k, and u and v at an order j > k − 3,
  order k of S1 is −xΦ′γₖ − βₖ and of S2 is (1 − xΦ′)βₖ. Once u and v start at order j and β and γ at order j + 3,
  orders j and j + 2 of S3 and S4 are T30, T31, T40 and T41 of `Proposition3.lean` with A = Uⱼ and a₁ = U_{j+2}. The
  order-1 term of c is 0, so U_{j+1} does not enter.
- `bc_vanish`, `lowest`: on 0 < x < 1, let a perturbation solve every order (`Solves`) with Uᵢ = Vᵢ = 0 for i < j₀.
  Then Bₖ = Cₖ = 0 for k ≤ j₀ + 2, so δb and δc are O(h^(j₀+3)e^(−nΦ)), which is ε^(3/2)e^(−nΦ) at j₀ = 0. And
  V_{j₀} = A(1 − x)/(1 + x) with A = U_{j₀}, and A solves eq:transport.
- `no_fast_mode`: for continuous F and n > 2, if at every order j the coefficient e^(−nΦ)(Uⱼ − Vⱼ) of hʲ in δp − δm
  is bounded near x = 0 on every characteristic, then Uⱼ = Vⱼ = Bⱼ = Cⱼ = 0 on 0 < x < 1 for every j.

The statements are about formal series in h at each point. Not proved here: that a solution regular at the centre at
fixed n has a WKB series whose terms are bounded there (the reading the paper flags, "If the regularity of a solution
at the centre carries over…"), uniformity in n, the convergence of the series, and that Proposition 1's background
has the form `Background`. Controls proved false: `no_fast_mode` at n = 2, by the free wave U₀ = x/(1 − x),
V₀ = x/(1 + x) at F = 0 and ω = 0, which solves every order and has the fast mode 2 (`control_n2`); `no_fast_mode`
with boundedness at order 0 only, by the same wave at order 1 (`control_order0`); the order-2 coefficient of S3 with
b = 1 + O(h²) (`control_b2`); and `coeffS2` without p = O(h) (`control_p0`). `review/MustFail1135zr.lean` and `zs`
restate all 53 theorems that are not controls with breaks under the true proof scripts (26 and 34 errors; the break of
`wave_solves` ends its script with `convert … using 2`, so that it fails by unsolved goals, not by a timeout). Every
theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1135zr.lean`). An independent check in sympy
(raw `I1135-mac/orders/check_orders.py`) linearizes eq:E12–eq:E4 by its own differentiation, inserts sums truncated at
order 6 about a background of the form above with generic coefficients, and solves order by order at j₀ = 0 and 1: B
and C vanish to order j₀ + 2 and B_{j₀+3} does not, the order-j₀ system has the null vector (1, (1 − x)/(1 + x)), and
at order j₀ + 2 the combination (1 + x)δE3 − (1 − x)δE4 is −2/(1 + x) times the defect of eq:transport. The controls'
waves solve every order, and the identity changes with b = 1 + O(h²). It shares with the Lean proof the transcription
of eq:E12–eq:E4, eq:Phi and eq:transport, not the power-series algebra, the induction on the order or the proof steps.

Row 10 (a) and (b) are proved in `lean/DSS/Lambda2Mode.lean` with Mathlib v4.34.1 (#1135), for GAMMA.md §4 in the
variables of GAMMA.md §3 at t = −T: s = T²ξ²/2, e^(2τ) = 1/T², y = √s·Y, σ = √2·s·S.

- `shift_y`, `shift_sigma`, `shift_c`: the derivatives of y, σ and c in ε along s → s + ε at fixed Y, S, c are
  e^(2τ)ξ⁻²(ξy′ − y), e^(2τ)ξ⁻²(ξσ′ − 2σ) and e^(2τ)ξ⁻²·ξc′, for any profiles differentiable at ξ > 0.
- `delta_y`, `delta_c`: for y = Σ d_j ξ^(2j+1) and c = Σ g_m ξ^(2m) with Σ (2j + 1)|d_j| r^(2j+1) and Σ 2m|g_m| r^(2m)
  finite, these are e^(2τ)Σ a_k ξ^(2k+1) and e^(2τ)Σ h_m ξ^(2m) for 0 < ξ < r, with a_k = 2(k + 1)d_(k+1) and
  h_m = 2(m + 1)g_(m+1). Both series converge for |ξ| ≤ r (`summable_aco`, `summable_hco`), so the perturbation is
  analytic in ξ; δy is odd and δc even (`yshift_odd`, `cshift_even`), and h₀ = 2g₁ (`hser_zero`).
- `one_add_I_ne_zero`, `harmonic_iff`, `fourier_solution`: 1 + iνω ≠ 0 for real ν and ω; on one harmonic
  P + ωP′ = R holds exactly when p = r/(1 + iνω); for a C¹ solution with P(L) = P(0) every Fourier coefficient has
  P̂_n = R̂_n/(1 + iν_nω), ν_n = 2πn/L.
- `gauge_exists_unique`, `Psol_smooth`, `gauge_harmonics`: for ω ≠ 0 and continuous L-periodic F, P + ωP′ = −2F² has
  exactly one differentiable L-periodic solution, Psol, an explicit integral; it is C^∞ when F is, and its harmonics
  are −2F²'s divided by 1 + iν_nω.
- `centre_cancel`, `gauge_fixes_centre`: in the centre condition at ξ = 0, h₀ + (P + ωP′)c(0, θ) + P(0·∂_ξc +
  ω∂_θc(0, θ)) = 0 with c(0, ·) = 1, the condition holds exactly when P + ωP′ = −h₀, so with g₁ = F² Psol fixes it.

Not proved for row 10 (a)–(b): g₁ = F² (an input, from Proposition 5 (ii)), and that λ = 2 is the growth rate, which
stays conditional on Conjecture 1. Part (c) is proved in `lean/DSS/Lambda2Linear.lean` (below). Controls proved false:
1 + iνω ≠ 0 for complex ω, false at ν = 1, ω = i (`control_complex_omega`); δy without the weight √s/√(s + ε) of y =
√s·Y (`control_no_weight`); a_k = 2k d_k, the index unshifted (`control_aco_index`); P = −2F², the term ωP′ dropped
(`control_drop_omega`); uniqueness without periodicity, where 0 and e^(−θ) both solve P + P′ = 0
(`control_no_periodic`); and P + ωP′ = +h₀ in the centre condition (`control_gauge_sign`).
`review/MustFail1135l.lean` restates all 47 lemmas with breaks under the true proof scripts (56 errors).
Every theorem uses only propext, Classical.choice and Quot.sound.

Row 10 (c) is proved in `lean/DSS/Lambda2Linear.lean` with Mathlib v4.34.1 (#1135), for Proposition 5 (i)–(ii) of
paper/math and GAMMA.md §4, in the variables of row 9 with its inner residuals E1–E3 and heat residuals A1–A3.

- `A1_reparam`, `A2_reparam`, `A3_reparam`, `heat_reparam`, `Heat_reparam`: for every ε and T, the triple
  Y(s + ε, T(t)), S(s + ε, T(t)), T′(t)C(s + ε, T(t)) has heat residuals T′(t) times the old ones at (s + ε, T(t)), so
  it solves the heat system wherever the old triple does, and on the quadrant for ε ≥ 0 and T mapping t < 0 into
  t < 0. This covers the s-translation, the t-translation and the reparametrizations of Proposition 5(i).
  `A1_scale`, `A2_scale`, `A3_scale`, `Heat_scale`: under Y(s/a², t/a)/a, S(s/a², t/a)/a², C(s/a², t/a) the residuals
  pick up a⁻², a⁻³ and a⁻², so for a > 0 the scaling maps solutions on the quadrant to solutions.
- `inv_tq_sq`, `fam_y`, `fam_s`, `fam_c`: with η(t) = e^τP(θ) = P(θ(t))/(−t) and T_ε(t) = t + εη(t), for ω ≠ 0 the
  inner fields of the transformed heat fields of (y, σ, c) have ε-derivative at 0 equal to e^(2τ) times
  Φ_y = (ξy_ξ − y)/ξ² + P·Xy, Φ_σ = (ξσ_ξ − 2σ)/ξ² + P·Xσ and Φ_c = c_ξ/ξ + (P + ωP′)c + P·Xc, X = ξ∂_ξ + ω∂_θ, at
  every ξ > 0 where the fields are differentiable. These are eq:mode2.
- `lin_E1`, `lin_E2`, `lin_E3`: LinE_k, the inner equations linearized about (y, σ, c) along e^(λτ)(u, v, w), τ = θ/ω,
  are e^(−λτ) times the ε-derivatives at 0 of the residuals of (y, σ, c) + εe^(λτ)(u, v, w).
- `lin1_eq`, `lin2_eq`, `lin3_eq`: for y, σ, c C² on ξ > 0 and P differentiable at θ, LinE_k(Φ) at λ = 2 is
  ((Pξ² + 1)/ξ)∂_ξE_k + Pω∂_θE_k + (P + ωP′ − m_k/ξ²)E_k with m = 2, 3, 2. They use Schwarz's theorem (`comm2`).
- `mode2`, `mode2_family`: so on every C² solution of the inner system on ξ > 0, and for every P differentiable at θ,
  Φ solves the linearized inner equations at λ = 2, and it is the ε-derivative of the family.

Not proved for row 10 (c): that (y, σ, c) is the DSS solution and P the periodic solution of P + ωP′ = −2F² (row 10 (b)
proves that P exists; the identities hold for any P), the regularity of the mode at ξ = 0 and its leading profile f
(eq:f), and part (iii) of Proposition 5, the Stokes multipliers. Controls proved false: on the exact solution y = √2,
σ = 0, c = ξ with P = 0 the mode fails at λ = 1, where LinE1 = √2/ξ (`control_lambda_one`); Φ_c without ωP′c breaks
`lin1_eq` (`control_no_eta_prime`), and so does Φ_σ with ξσ_ξ − σ (`control_sigma_weight`); `lin2_eq` with m₂ = 2
(`control_m2`); and along T_ε = t − εη the ε-derivative of y has −P·Xy (`control_minus_eta`).
`review/MustFail1135r.lean` restates all 49 theorems with breaks under the true proof scripts (51 errors). Every
theorem uses only propext, Classical.choice and Quot.sound. An independent check in sympy and mpmath (raw
`I1135-mac/row10c/check_mode2.py`) reduces LinE_k(Φ) at λ = 2 to zero modulo the inner system for generic fields,
compares the family's ε-derivative with e^(2τ)Φ at six random points to 50 digits, and rederives LinE_k from E_k; it
shares only the definitions of E_k, LinE_k, Φ and the map with the Lean proof, and each of its six mutations fails.

Row 12 is proved in `lean/DSS/LemmaB50.lean` with Mathlib v4.34.1 (#1135), for Lemma B5.0 of C_selection §9, with
the equations of C_selection §1 written with every term on the left.

- `eq_c`, `eq_b`, `eq_y`, `eq_s`: with x = ξ/ν, n = ν⁻², p = (y + νσ)/2, m = (νσ − y)/2, b = 1 + ν²η and ∂_x = ν∂_ξ,
  the c, b, ν(p − m) and p + m equations are 𝓘 + ν²𝓠₁ + ν⁴𝓠₂ for every ν ≠ 0, with §9's 𝓘 and 𝓠₁; the ν⁴ terms are
  −η(2η + σ²)/2 for b and cησ for p − m, and there are none for c and p + m. These are identities in jet variables.
- `outer_jets`, `lemmaB50`: for inner fields y, σ, η, c of (ξ, θ), differentiable where the equations use their
  derivatives, the outer fields they define have these values and derivatives at x = ξ/ν, so §1's residuals of those
  fields are the four expansions. `nu_of_n`: with ν = n^(−1/2), ν² = 1/n and ν⁴ = 1/n².
- `eq_cM`, `eq_bM`, `eq_yM`, `eq_sM`, `model_id`: the same for §1's M-harmonic model, with the fields in any
  commutative ℝ-algebra and the brackets any two ℝ-linear maps, one for the even results and one for the odd; 𝓘 and
  the 𝓠 carry the same brackets. With both maps the identity on ℝ the model is §1's equations.
- `leading_inner`: with η = ½y², 𝓘 = 0 is the README's inner problem.

One sentence of §9 is loose (posted on #1135). "Projection onto |μ| ≤ M commutes with every step" names one range, but
§1's P_M keeps p and m on the odd harmonics |μ| ≤ M and b and c on the even ones |ν| ≤ M + 1. The proof uses only that
each bracket is linear, since the substitution is linear in the fields.

Not proved for row 12: the transcription of §1's equations (the trusted step); the model with fields of (x, θ) and
their derivatives (the model is proved in jet variables, and ∂_x = ν∂_ξ acts on each harmonic as in `outer_jets`); and
§9's remarks, the slow-manifold reduction of η and the corrections to the inner multipliers. Controls proved false:
the p − m equation not multiplied by ν (`control_no_nu`) and σ = p + m without √n (`control_unscaled_sigma`), which
both have a ν⁻¹ term; the b equation without its ν⁴ term (`control_b_quartic`); the c correction with the opposite
sign (`control_c_sign`); the README's σ equation with c(1 − ½y²)y (`control_readme_sign`); and the model's c identity
without its projection (`control_model_unprojected`). `review/MustFail1135m.lean` restates all 14 lemmas with breaks
under the true proof scripts (15 errors). Every theorem uses only propext, Classical.choice and Quot.sound.

Row 13 is proved in `lean/DSS/LemmaB51.lean` with Mathlib v4.34.1 (#1135), for Lemma B5.1 (1)–(2) of C_selection
§10.1. Φ = log z − ½ log(1 − z²) and w = −½ log(1 − z⁻²) use the principal logarithm.

- `Phi_real`: on 0 < x < 1, Φ is the real phase of Proposition 3.
- `Phi_upper`, `Phi_lower`: on the open quadrant Re z > 0, Im z > 0 (Im z < 0), Φ = w + iπ/2 (w − iπ/2) exactly.
  `Phi_up`, `Phi_dn`: at every x > 1 the edge values are w(x) ± iπ/2, and `exp_Phi_upper`, `exp_Phi_lower` give
  e^(−nΦ) = e^(∓inπ/2) e^(−nw) on the quadrants, for every complex n.
- `continuation_eq`, `lemmaB51_1`: "continuing" is made precise by the identity theorem. A function analytic on a
  connected open subset U of V = ℂ ∖ ((−∞, 0] ∪ [1, ∞)) that meets (0, 1) and equals the real phase on U's real points
  is Φ on U, so it is w ± iπ/2 on U's quadrant parts and has the edge values above when U contains the quadrant.
  `V_admissible`: V itself is such a U.
- `nw_of_sq`, `nw_hasSum`, `nwTerm_head`: with x² = nu, nw = −(n/2) log(1 − 1/(nu)) = Σ_k 1/(2(k+1)n^k u^(k+1)) =
  1/(2u) + 1/(4nu²) + 1/(6n²u³) + … for |nu| > 1, n and u complex.
- `nw_sub_le`, `exp_nw`: |nw − 1/(2u)| ≤ 1/(2|n||u|²) for |nu| ≥ 2, and e^(−nw) = e^(−1/(2u))(1 + r) with
  |r| ≤ 1/(|n||u|²) when also 2|n||u|² ≥ 1. `nwR_sub_ge`: for real n, u > 0 with nu > 1, nw − 1/(2u) ≥ 1/(4nu²), so
  the rate cannot be improved to 1/(n|u|), as the lemma says.

The identity is stated on the right quadrants, the parts of the half planes that reach x > 1. Controls proved false: the
upper edge value w − iπ/2 (`control_up_sign`); one limit of Φ at x > 1 from both sides (`control_no_limit`); and |nw −
1/(2u)| = O(1/(|n||u|)) on |nu| ≥ 2 (`control_rel_nu`). `review/MustFail1135n.lean` restates all 32 lemmas with breaks
under the true proof scripts (37 errors). Every theorem uses only propext, Classical.choice and Quot.sound. An
independent check in mpmath (raw `I1135-mac/row13/check_b51.py`) integrates Φ′ = 1/(x(1 − x²)) along half circles above
and below x = 1 and evaluates the series and bounds at random complex n and u; it shares only the lemma's text with the
Lean proof.

Items (3)–(4) and the matching factor κ are proved in `lean/DSS/LemmaB51Kappa.lean` (#1135). Inner variables are
x = √n ξ with n > 0 and Re ξ > 0, z = ξ², t = 1/(nz), and s = ±1 for the upper (lower) quadrant. The fast mode of
Proposition 3 on 0 < x < 1 is δy = e^{−nΦ}(A − B) and δσ = √n e^{−nΦ}(A + B), with B = (1 − x)/(1 + x) A, A from
eq:transportsol, q = F² = a + ωΠ′ (a = ⟨F²⟩) and A₀(θ₀) = e^{iμθ₀} e^{Π(θ₀)}, the gauge Ã₀ = e^{iμθ₀}.

- `fast_y`, `fast_sigma`, `yfac_eq`, `yfac_hasSum`, `yfac_sub_le`, `sfac_eq`, item (3): the factors are
  −2x²/(x² − 1) = −2 Σ_k (nz)^{−k}, with |· + 2(1 + t)| ≤ 4|t|² for n|z| ≥ 2, and −2√n x/(x² − 1) = z^{−1/2} times the
  first at x = √n ξ.
- `log_one_sub_sq`, `label_eq`, `gravity_eq`, item (4): for sξ in the upper half plane and n|ξ|² ≥ 2,
  log(1 − x²) = ln n + 2 log ξ − isπ + log(1 − t), so θ₀ = θ − 2ω log ξ − ω ln n + isπω − ω log(1 − t) and
  (1 − x²)^a = e^{−isπa} n^a z^a (1 − t)^a.
- `gauge_integral`, `gauge_exp`, `Yout_eq`, `Sout_eq`: eq:transportsol's integral is
  −a ln(1 − x²) − (Π(θ₀ + ω ln(1 − x²)) − Π(θ₀)), so on (0, 1) δy and δσ are the closed forms `Gy`, `Gs`, analytic on
  V; `continuation_Gy`, `continuation_Gs`: every analytic continuation from the real points of a connected open U ⊆ V
  is `Gy` (`Gs`) on U.
- `kappa_core`, `kappa_sigma`, `lemmaB51_34`, `lemmaB51_34_sigma`: if n|ξ|² ≥ 2, n|ξ|⁴ ≥ 1 and 3|c| ≤ 2n|ξ|², with
  c = a − 1 − iμω, the continued δy at x = √n ξ is Y_in κ^s (1 + r) and δσ is Y_in κ^s z^{−1/2} (1 + r), with
  Y_in = e^{−1/(2z)} z^a e^{Π(θ)} e^{iμ(θ − 2ω log ξ)}, κ^s = −2 e^{−isnπ/2} e^{−isπa} n^{a − iμω} e^{−sπμω} (eq:kappa)
  and |r| ≤ 1/(n|ξ|⁴) + 3|c|/(n|ξ|²)·(1 + 1/(n|ξ|⁴)). `kappa_small`: for |ξ| ≤ 1 this is at most
  (1 + 6|c|)/(n|z|²), eq:kappa's O(1/(n|z|²)). `kappa_ne_zero`, `Yin_ne_zero`.

The leading part of r is −c/(nz) − 1/(4nz²), so eq:kappa's O(1/(n|z|²)) needs |z| ≲ 1; past |z| = 1 the error is
O(1/(n|z|)) (raw `I1135-mac/kappa`, part 4 of `check_kappa.py`). The matching domain has |z| ≤ k₁/ln n, which is inside
|z| ≤ 1 once ln n ≥ k₁. Controls proved false: the label's half-monodromy +isπ (`control_label_sign`), yfac + 2 =
O(1/|m|²) (`control_yfac_rate`), Π with a plus sign (`control_gauge`), κ without e^{−sπμω} even with |r| ≤ 1/2
(`control_kappa_stokes`), κ with e^{+isπa} (`control_kappa_grav`), and log z = 2 log ξ at ξ = −1 (`control_log_sq`).
`review/MustFail1135z.lean` restates 38 lemmas with breaks under the true proof scripts (45 errors). Every theorem
uses only propext, Classical.choice and Quot.sound. An independent check in mpmath (raw
`I1135-mac/kappa/check_kappa.py`) continues δy and δσ by quadrature along polygonal paths to x = √n ξ at 48 points and
compares with Y_in κ^±; it shares the paper's formulas and the bound's form with the Lean proof, not its closed forms.

Row 14 is proved in `lean/DSS/LemmaB8.lean` with Mathlib v4.34.1 (#1135), for Lemmas B8.1–B8.2 of C_selection §11.
Σ⁺ = {x : 0 < |x| ≤ R, 0 ≤ arg x ≤ α, |x − 1| ≥ δ/2} with α = π/4 + κ/2, κ ∈ (0, π/4), δ ∈ (0, ¼) and any R, so in
particular R_n. Φ and w are those of row 13, and χ⁺ is w with the principal logarithm (`wC`).

- `re_Phi_pol`, `Q_eq`: Re Φ(re^{iφ}) = ln r − ¼ ln Q with Q = |1 − x²|² = 1 − 2r² cos 2φ + r⁴.
- `ray_mono`, `arc_anti`: Re Φ is non-decreasing in r on a ray with cos 2α ≤ 0, and non-increasing in φ ∈ [0, π/2] on
  an arc. Both are proved without derivatives: on the ray from Q(t₁)t₂⁴ ≥ Q(t₂)t₁⁴, on the arc from cos being antitone.
- `Ppath`, `Ppath_continuous`, `Ppath_end`, `Ppath_mem`, `lemmaB81`, `lemmaB81_log`: P_x, parametrized by arc length
  (the ray for τ ∈ [0, |x|], then the arc), is continuous, ends at x and lies in Σ⁺ for τ > 0. Re Φ and Re ln are
  non-decreasing along it. `kernel_le_one`, `bkernel_le_one`: |e^(−n(Φ(x) − Φ(P_x(τ))))| ≤ 1 for real n ≥ 0, and the
  same with ln in place of Φ.
- `lemmaB82_antiStokes`, `curve_mem`, `curve_start`, `curve_strictMonoOn`, `curve_tendsto`: on Σ⁺, Re Φ = 0 exactly
  on x = re^{ic(r)}, r ≥ 1/√2, with c(r) = ½ arccos(1/(2r²)). c(1/√2) = 0, c rises strictly and tends to π/4, and
  every point of the curve with r ≤ R is in Σ⁺. `re_Phi_neg_iff`: Re Φ < 0 exactly where Re x² < ½.
- `lemmaB82_stokes`, `lemmaB82_stokes_pos`, `chi_upper`, `chi_seg`, `chi_edge`, `chi_continuousOn`: χ⁺ is continuous
  on Σ⁺. It equals Φ − iπ/2 on the open quadrant and on (0, 1), and it is the limit of Φ − iπ/2 from above at x > 1.
  On Σ⁺, Im χ⁺ = 0 exactly on x > 1, where χ⁺ = w > 0.
- `real_mem`, `udir_mem`: Σ⁺ contains the real points 0 < X ≤ R with |X − 1| ≥ δ/2, and for ψ ∈ (π/4, α] the points
  re^{iψ}, 0 < r ≤ R, where z = x²/n has arg z = 2ψ ∈ (π/2, π/2 + κ].

Not proved for row 14: Σ⁻ and χ⁻ = Φ + iπ/2 beyond `re_Phi_conj` (Re Φ is even under conjugation); the conclusions
drawn after B8.2 (no free fast mode, the Stokes jump), which belong to B8 and B6; and that x = c(x) lies beyond R_n.
Controls proved false: at α = π/6 < π/4, Re Φ falls along the ray (`control_ray_below`); counterclockwise along an
arc it falls (`control_arc_ccw`); the diagonal arg = π/4 is not the anti-Stokes curve (`control_antiStokes_diag`); and
off Σ⁺, Im w = 0 also at x = i, where w = −½ ln 2 < 0 (`control_stokes_imag`). `review/MustFail1135o.lean` restates
all 63 lemmas with breaks under the true proof scripts (78 errors). Every theorem uses only propext, Classical.choice
and Quot.sound. An independent check in mpmath (raw `I1135-mac/row14/check_b8.py`) samples Re Φ along 200 random
paths P_x, finds the zeros of Re Φ on circles by bisection, and evaluates Im χ⁺ at random points of Σ⁺; it shares
only Φ's formula with the Lean proof.

Row 9 is proved in `lean/DSS/HeatForm.lean` with Mathlib v4.34.1 (#1135), for GAMMA.md §3 and Proposition 5(i) of
paper/math. The fields y, σ, c of (ξ, θ) are functions on ℝ², differentiable there as maps of the pair, with partial
derivatives along the coordinate lines. The map is s = ρ²/2, ξ = ρ/(−t), θ = −ω ln(−t) on s > 0, t < 0, and the heat
fields are Y = y/√s, S = σ/(√2 s), C = c composed with it.

- `hasDerivAt_comp_t`, `hasDerivAt_comp_s`, `L_eq_rho_dt`, `xi_dxi_eq`: the chain rule for f(ξ(s, t), θ(t)), so that
  L = ρ∂_t at fixed ρ and ξ∂_ξ = 2s∂_s = ρ∂_ρ at fixed t.
- `E1_eq`, `E2_eq`, `E3_eq`: the inner residuals are √2 s, 2s√s and 2s times the heat residuals Y_t − CS,
  S_t − C(Y_s + Y³/4) and C_s − CY²/4, at every s > 0, t < 0 and every ω. `inner_iff_heat_at`: so the inner system
  holds at (ξ, θ) exactly when the heat system holds at (s, t).
- `xi_sq`, `th_tq`, `sq_xi`, `tq_th`: for ω ≠ 0 the map is a bijection of the quadrant onto ξ > 0, with inverse
  s = (ξe^{−θ/ω})²/2, t = −e^{−θ/ω}.
- `inner_iff_heat`: for ω ≠ 0 and y, σ, c differentiable on ξ > 0, the inner system holds on ξ > 0 if and only if the
  heat system holds on the quadrant. `heat_iff_inner`: every triple Y, S, C differentiable on the quadrant is the heat
  form of y = √s Y, σ = √2 s S, c = C, which are differentiable on ξ > 0, and it solves the heat system exactly when
  they solve the inner system.
- `heat_eq`: where C ≠ 0, the heat system gives Y_s = C⁻¹∂_t(C⁻¹∂_t Y) − Y³/4.

Not proved for row 9: the inner system itself (the large-D limit of the field equations). The symmetries of the heat
system listed in Proposition 5(i) and the linearized equations of part (ii) are row 10 (c); part (iii) is not proved.
Controls proved false: with θ = +ω ln(−t), ρ∂_t is not L (`control_theta_sign`); with σ = sS, E1 is not √2 s A1
(`control_no_sqrt2`); with Y³/2 in the second equation, E2 is not 2s√s times its residual (`control_cubic`); ξ∂_ξ is not
s∂_s (`control_s_scale`); and at ω = 0 the equivalence fails, since θ(t) = 0 and the heat fields see c only on θ = 0
(`control_omega_zero`).
`review/MustFail1135p.lean` restates all 42 theorems with breaks under the true proof scripts (47 errors). Every
theorem uses only propext, Classical.choice and Quot.sound. An independent check in mpmath (raw
`I1135-mac/row9/check_heat.py`) differentiates concrete fields with random coefficients numerically on both sides of the
map at 300 random points; it shares only the residuals and the map with the Lean proof.

Row 16's part A is proved in `lean/DSS/DarbouxSigma.lean` with Mathlib v4.34.1 (#1135), for D_entire.md §6.1–6.4.
The sequences are those of `exact_sigma.sequences`: T_l with T_{l+1} = T_l a_l, d̃¹, s̃¹, g^{[0]}, g^{[2]}, b_j, and d̃³
by the two s-steps. R_j is AmpPar's multiplier sequence, with Mathlib's Γ and ψ (`Complex.digamma`).

- `T_eq_poch`, `base_mul_T`: T_j = (a)_j(b)_j/j!, and base_j T_j = K = 1/(Γ(a)Γ(b)) for every j.
- `d3_succ`, `darboux`, `d3_eq`: the two s-steps are one step d̃³_{j+1} = a_j d̃³_j − b_j, and with d̃³_0 = 0 its
  solution is d̃³_j = −T_j Σ_{i<j} b_i/T_{i+1}.
- `R_div_K`, `dR`: §6.1's formula for R_j/K, and ΔR_j/K = −b_j/T_{j+1} + E₂d₀⁻(ρ_{j+1} − ρ_j) + h₂d₀(1/(a + j) +
  1/(b + j)) by ψ's functional equation.
- `A_sub`, `rho_step`, `T_conj`, `norm_rho`: a⁻_j − a_j = −iω(2j + 3/2)/(j + 1), ρ_{j+1} − ρ_j = φ(j)ρ_j, and
  |ρ_j| = 1 for real ω.
- `split`: for j ≥ 2, ΔR_j/K = F(j) + ρ_j G(j) − r_j/T_{j+1} exactly. F and G are row 19's `symF`, `symG`, transcribed
  from `_sym_tail`, and r_j (`rest`) is the explicit sum of the terms of b_j they leave out, so §6.2's r_j/K is
  −r_j/T_{j+1} here. `cancel_exact`: j(ΔR_j/K + r_j/T_{j+1}) → 0 for ω ≠ 0, which is row 19's cancellation for the
  exact increment. `lim_symF`, `lim_symG`: j²F → i(7 − ω² − 2iω)/8 and j²G → i(7 − ω² + 5iω)/16.
- `r_sq`, `r_ge`, `r_le`: m + 1/2 ≤ r_m ≤ m + 1 + ω²/(4(m + 1)) for real ω. `r_mono`, `r_mono'`: r_m ≤ r_{m+1} for
  every m ≥ 1 when ω² ≤ 20. That covers ω/ω∞ ∈ [0.99, 1.01], since (1.01 ω∞)² < 15, and replaces §6.3's arb check
  for m ≤ ⌊ω²/2⌋ + 2.
- `t_logconv`, `t_prod_anti`, `t_prod_le_ends`: for ω² ≤ 20, t_l t_{n−l} decreases from the ends toward the middle,
  so it is at most t_1 t_{n−1} on 1 ≤ l ≤ n − 1. `t_ratio`: t_{j−k} ∏_{q≤k}(j − q + 1/2) ≤ t_{j+1} for k ≤ j.
- `sbp`, `sbp_G`, `Q_tendsto`, `sbp_G_tail`: §6.4's summation by parts is exact for finite sums, for any sequences
  with ρ_{j+1} − ρ_j = φ_jρ_j and G = φQ. For ω ≠ 0, Q_j → 0, so the partial sums of Σ_{j≥J} ρ_jG_j and of
  −ρ_JQ_J + Σ_{j≥J+1} ρ_j(Q_{j−1} − Q_j) differ by a term that tends to 0.

Controls proved false for part A: r_m is not increasing from m = 0, since r₀² = 85/4 > r₁² = 25/2 at ω = 4
(`control_mono_m0`); a bound on ω is needed, since r₁² = 585/16 > r₂² = 61/2 at ω = 6 (`control_mono_w`); the
log-convexity step fails at l = 0 (`control_logconv_l0`); r_m ≥ m + 1 fails at ω = 0 (`control_r_ge_one`); and each
limit rejects a changed constant (`control_lim_symF`, `control_lim_symG`). `review/MustFail1135q.lean` restates all 62
theorems with breaks under the true proof scripts (72 errors). Every theorem uses only propext, Classical.choice and
Quot.sound. An independent check in mpmath (raw `I1135-mac/row16/check_darboux.py`) rebuilds the sequences at 50 digits
and R_j with mpmath's Γ and ψ, and tests the identities at j ≤ 40 and six ω, the limits at j = 10⁶ and 10⁷, the bounds
and monotonicity of r_m on 201 values of ω² ≤ 20, log-convexity and the ratio bound for n ≤ 60, and the summation by
parts. It shares with the Lean proof the definitions and `_sym_tail`'s F and G.

Row 16's part B is proved in `lean/DSS/DigammaSeries.lean`, `DarbouxSigmaF.lean`, `DarbouxSigmaC.lean`,
`DarbouxSigmaB.lean` and `DarbouxSigmaBw.lean` with Mathlib v4.34.1 (#1135), for D_entire.md §6.3–6.5.

- `hasSum_digamma`, `hasSum_digamma_sub`: for Re z > 0, Σ_{n≥0} (1/(n + 1) − 1/(n + z)) = ψ(z) − ψ(1), so ψ(z) − ψ(w) =
  Σ_{n≥0} (1/(n + w) − 1/(n + z)) for Re z, Re w > 0. On the real ray it follows from log(x − 1) ≤ ψ(x) ≤ log x, the
  convexity of log Γ (`lg_deriv_bounds`), and on the half-plane from the identity theorem.
- `symF_ND`, `symF_pf`, `rc_sum`, `hasSum_F`: F = N/D has five simple poles q_c = c/2 − iω/2, c = −2, …, 2, so
  F(j) = Σ_c r_c/(j − q_c) with r_c = iN(q_c)/(4P_c), and Σ_c r_c = 0 (§6.2's cancellation). For J ≥ 2 and every real
  ω, Σ_{j≥J} F(j) = −Σ_c r_c(ψ(J − q_c) − ψ(J)). The poles are simple, so §6.4's ζ(k, J − p) terms do not occur for F.
- `G2r_eq`, `sbp2_tail`: the two passes in closed form, G⁽²⁾_m = (i/8)m¹⁰N⁽²⁾(1/m)/D⁽²⁾ with u = iω,
  D⁽²⁾ = −u²(4m − 5)(4m − 1)²(4m + 3)² ∏_{c=0}^{6}(2m − u − c) and N⁽²⁾ of degree 10 in m with integer coefficients.
  For ω ≠ 0 the partial sums of Σ_{j≥J} ρ_jG_j and of −ρ_JQ_J − ρ_{J+1}Q⁽¹⁾_{J+1} + Σ_{j≥J+2} ρ_jG⁽²⁾_j differ by a term
  that tends to 0.
- `G2_le`, `tail_le`, `sum_rhoG`, `sum_rhoG_omega`: C₂ = 1/40. |G⁽²⁾_j| ≤ (1/40)/j² for 3.78 ≤ ω ≤ 3.87 and j ≥ 802,
  so for J ≥ 800 the last sum converges with norm at most (1/40)/(J + 1). The interval holds 0.99 ω∞ to 1.01 ω∞, the ω
  of §6.5's table.
- `lapse`, `norm_g_le`: Σ_{i≤n} t_it_{n−i} ≤ (2 + t₁)t_n for ω² ≤ 20, so |g^{[0]}_i| + |g^{[2]}_i| ≤ γt_{i−1}/i with
  γ = 3(2 + t₁)/8 (§6.3's first consequence, summed over ν).
- `rest_le`, `C3`, `rest_sum`, `rest_tsum`: |r_j/T_{j+1}| ≤ B(1/j)/j³ for j ≥ 10 and ω² ≤ 20, with B (`Bx`) the
  rational function of `exact_sigma.remainder_sup`. At ω∞, B's factor-wise upper end on x ∈ [0, 1/800] is at most
  110.3 (`BHi_800`), so j³|r_j/T_{j+1}| ≤ C₃ = 110.3 for j ≥ 800, and Σ_{j≥J} |r_j/T_{j+1}| converges with sum at most
  C₃/(2(J − 1)²) for J ≥ 800.
- `C3_of`, `C3_99`, `C3_100`, `C3_101`, `C3_100_200`, `rest_tsum_99`, `rest_tsum_100`, `rest_tsum_101`,
  `rest_tsum_100_200` (`DarbouxSigmaBw.lean`): C₃ for every |ω| ≤ Ω. r_m² increases with ω², so upper bounds R_m of
  r_m at Ω bound t₁, t₂ and t₃ on all of |ω| ≤ Ω. With Ω = c · 3.8221364, C₃ = 105.45, 109.80 and 114.32 for j ≥ 1600
  at c = 0.99, 1 and 1.01, and C₃ = 113.07 for j ≥ 200 at c = 1. Each is at most the `remainder_sup` value that §6.5's
  row uses (105.477, 109.828, 114.351 and 113.336), and the tails at 0.99 ω∞, ω∞ and 1.01 ω∞ are at most C₃/(2(J − 1)²).
  The J = 800 row uses 110.317, which `C3` covers. So every row of §6.5 has its C₃ in Lean.

Not proved for row 16: C₂ below J = 800, where this bound gives 0.0277 at J = 200 (`control_J200`), so §6.5's J = 200
row has C₃ in Lean but its C₂ rests on exact_sigma's interval evaluation; and the numerical σ₁ enclosures of §6.5 (arb
values of ψ and the finite sums to J), which stay outside Lean. Controls proved false: ψ(1) ≠ 0 (`control_digamma_one`);
the lower convexity bound is not an upper bound (`control_bound_flip`); Σ 1/(n + 1) diverges, so the compensating term
is needed (`control_no_compensator`); r_0 = 3/2 at ω = 2, so `rc_sum` is a cancellation (`control_rc0`); the poles are
not at c/2 + iω/2 (`control_pole_sign`); J ≥ 2 is needed (`control_J_one`); D⁽²⁾ needs its factor 4m − 5
(`control_D2_factor`); no ω-free lower bound on |D⁽²⁾| holds (`control_D2_w0`); the bound does not give 1/40 at J = 200
(`control_J200`); the lapse factor 2 + t₁ cannot be 1 + t₁ (`control_lapse`); 110.2 is not a bound at X = 1/800
(`control_BHi_1102`), and 110.3 is not one at X = 1/400 (`control_BHi_400`); the tail needs the 2(J − 1)² of the
telescope (`control_tail`); 105.44, 114.31 and 113.06 are not bounds of B's upper end in the rows 0.99, 1.01 and J = 200
(`control_BHi_99`, `control_BHi_101`, `control_BHi_100_200`); 0.99 ω∞'s constant serves neither ω∞ (`control_BHi_omega`)
nor J = 800 (`control_BHi_99_800`); and 0.99 ω∞'s R₀ does not bound r₀ at 1.01 · 3.8221364 (`control_R0`).
`review/MustFail1135u.lean`, `review/MustFail1135v.lean` and `review/MustFail1135x.lean` restate all 116 theorems (62,
37 and 17) with breaks under the true proof scripts (64, 41 and 17 errors; several files, since Lean's frontend stops at
100 errors). Every theorem uses only propext, Classical.choice and Quot.sound (`review/Axioms1135u.lean`,
`review/Axioms1135x.lean`). An independent check in mpmath and sympy (raw `I1135-mac/row16b/check_row16b.py`) computes
r_j/T_{j+1} term by term from the sequences against B(1/j)/j³ on seven ω with ω² ≤ 20 and 10 ≤ j ≤ 200 and at ω∞ to
j = 800, sums F by mpmath's nsum against the closed form at five J and three ω, repeats the two passes in exact
arithmetic against `G2r_eq` at 12 rational points, tests the finite two-pass identity, and bounds j²|G⁽²⁾_j| for j ≥ 802
on 41 ω in [3.78, 3.87]. It shares with the Lean proof the transcribed B, the rows of N⁽²⁾ (read from
`DarbouxSigmaC.lean`) and `_sym_tail`'s F and G. Its five mutations (B/50, a pole's sign, one coefficient of N⁽²⁾, a
boundary term's sign, C₂ = 1/50) each fail. A second check (raw `I1135-mac/c3w/check_c3w.py`) recomputes R_m² ≥ r_m²(Ω)
and B's upper end ≤ C₃ in exact fractions, compares each C₃ with `remainder_sup` in arb, and computes j³|r_j/T_{j+1}|
term by term at four j from J to J + 100 in each row, at most 5.79. It shares with the Lean proof the transcribed B and
the closed form of r_m². Its four mutations (every C₃ 0.1% lower, every C₃ 0.1% higher, ω∞'s R_m at 1.01 ω∞, j⁴ in place
of j³) each fail.

Row 15 is proved in `lean/DSS/LemmaB6P.lean` with Mathlib v4.34.1 (#1135), for the bounds in Lemma B6′ of
C_selection §12 and paper/math (Lemma B6′), for real n ≥ 0, t₀ < 1 and any normed space of components.

- `ell_eq_PhiR`, `psi_eq`, `hasDerivAt_psi`: ℓ(t) = tΦ′(1 − t) = 1/((1 − t)(2 − t)), and ψ = ½ ln t − ln(1 − t) +
  ½ ln(2 − t) = −Φ(1 − t) has ψ′ = ℓ/t. `ell_zero`, `half_le_ell`, `ell_monotoneOn`: ℓ(0) = ½ and ℓ ≥ ½ rises on
  [0, 1). `psi_strictMonoOn`, `exp_npsi`, `tendsto_exp_npsi`: ψ increases, e^(nψ) = (t(2 − t))^(n/2)/(1 − t)^n, and
  e^(nψ) → 0 as t → 0 for n > 0 (step 1).
- `transport_cancel`: if E′ = (nℓ/t)E and tU′ = 𝓣U, then a = EU(c + r) solves ta′ = (nℓ + 𝓣)a + tq exactly when
  Ur′ = E⁻¹q, so r′ = e^(−nψ)U⁻¹Qv (step 3's cancellation).
- `laplace`, `laplace_exp`, `v_bound`: ∫₀ᵗ e^(nψ(s))s^k ds ≤ e^(nψ(t))t^(k+1)/(n/2 + k + 1) for n/2 + k ≥ 0, from
  (s^(k+1)e^(nψ))′ = e^(nψ)s^k(nℓ + k + 1) and ℓ ≥ ½, so an integrand bounded by γe^(nψ) gives v = e^(nψ)O(t/n)
  (step 2's estimate, as a bound rather than an expansion).
- `gronwall_history`: if r(0) = 0 and ‖r′(τ)‖ ≤ K(A + M) whenever ‖r‖ ≤ M on (0, τ], then ‖r(t)‖ ≤ A(e^(Kt) − 1).
  `remainder_bound`, `lemmaB6P_remainder`: with ‖r′(τ)‖ ≤ k₀e^(−nψ(τ))∫₀^τ e^(nψ(s))s^(−ρ) ds (A + M) under the same
  condition and ρ ≤ 1, ‖r(t)‖ ≤ A(e^(k₀t₀^(2−ρ)/(n/2 + 1 − ρ)) − 1) ≤ 2k₀t₀^(2−ρ)e^(2k₀t₀^(2−ρ))A/n for n ≥ 1.
- `sup_bound_end`: with r(t₀) = 0 instead, a bounded r whose r′ obeys ‖r′(τ)‖ ≤ K(A + M) under the same condition
  has ‖r‖ ≤ Kt₀A/(1 − Kt₀) when Kt₀ < 1, so for n large.

A gap in steps 3–4 (posted on #1135). Step 2's v(t) is an integral over (0, t], so the bound that steps 2–3 give is
|r′(t)| ≤ C₂t^(1−ρ)(|c| + sup over (0, t] of |r|)/n, not one through |r(t)|. Gronwall with that bound runs forward
from r(0) = 0; step 4 fixes r(t₀) = 0, and then the argument fails: `control_backward` gives an r = 7 − 28t² with
r(½) = 0 that obeys such a bound with ρ = 0 and C₂/n = 7 and breaks step 4's estimate at t = 1/10. Fixing r(0) = 0
gives the lemma's bound for every n (`remainder_bound`), and the amplitude at t₀ is c + r(t₀), within C|c|/n of c, as
Lemma B6(M) needs. Fixing r(t₀) = 0 gives it for n large (`sup_bound_end`).

`remainder_bound` takes the bound on r′ through e^(−nψ)∫e^(nψ)s^(−ρ) as a hypothesis; `lemmaB6P_full` below proves
the lemma without it. Controls proved false in `LemmaB6P.lean`: ψ = +Φ(1 − t) at t = ½ (`control_psi_sign`); ℓ ≥ 1
on [0, 1), which would make the Laplace denominator n + k + 1 (`control_ell_one`); Gronwall without r(0) = 0
(`control_unpinned`); and Gronwall from r(t₀) = 0 (`control_backward`). `review/MustFail1135s.lean` restates all 31
theorems with breaks under the true proof scripts (41 errors). Every theorem uses only propext, Classical.choice and
Quot.sound. An independent check in sympy, mpmath and scipy (raw `I1135-mac/row15/check_b6p.py`) verifies the phase
identities symbolically, the Laplace bound by quadrature on 162 points, the cancellation with a random 3 × 3 𝓣 at 40
digits, and both pins in the scalar instance u′ = −(nℓ/t)u + QRw, w′ = u, w = c + r. From r(0) = 0, sup |r| obeys
both bounds in all 48 cases. From r(t₀) = 0, r = W/W(t₀) − 1 with W the solution from W(0) = 1; W(t₀) = 0 at n = 1,
QR ≈ −19.39, so that condition has no solution there, and 10⁻⁷ above that QR, sup |r| is 3.0 × 10⁸, past step 4's
estimate with any C₂ ≤ 2|QR|. It shares only the lemma's equations with the Lean proof, and each of its six mutations
fails.

Lemma B6′ in full is proved in `lean/DSS/LemmaB6PSolve.lean` with Mathlib v4.34.1 (#1135), on `LemmaB6PVolterra.lean`,
`LemmaB6PTransport.lean` and `LemmaB6PPower.lean`. `lemmaB6P_full` takes 𝓣₀ = Σμᵢ Pᵢ with projections PᵢPⱼ = δᵢⱼPᵢ,
ΣPᵢ = I on a finite-dimensional complex space, 0 ≤ a ≤ Re μᵢ ≤ a + ρ with ρ < 1, 0 < T < 1, any finite-dimensional real
space of slow components, and 𝓣₁, 𝓠, 𝓡, 𝓢 continuous on [0, T] with norms at most B. It gives one C for every n ≥ 1,
every k and every such 𝓣₁, 𝓠, 𝓡, 𝓢: a fundamental solution U of tU′ = (𝓣₀ + t𝓣₁)U, invertible on (0, T], with
‖t^(−𝓣₀)U(t) − I‖ ≤ Ct^(1−ρ); and r, v such that a = e^(nψ)U(k + r) and v solve the system exactly, r is continuous with
r(0) = 0, ‖r‖ ≤ C‖k‖/n and ‖v‖ ≤ Ce^(nψ)t‖k‖/n.

- `volterra`, `volterra_kernel`, `kernel_integrable`: a linear Volterra equation whose kernel is bounded by c₀τ^(−ρ),
  ρ < 1, has a continuous solution on [0, T], by Banach's fixed point (`ContractingWith.fixedPoint`) in the norm
  weighted by e^(−2c₀t^(1−ρ)/(1−ρ)) (Bielecki), with ‖x − x₀‖ = O(t^(1−ρ)).
- `transport`, `norm_kern`, `powerFamily`: U = t^(𝓣₀)W with W = I + ∫₀ᵗ s^(−𝓣₀)𝓣₁s^(𝓣₀)W, where t^(𝓣₀) = Σe^(μᵢ ln t)Pᵢ;
  U⁻¹ = Zt^(−𝓣₀) from the adjoint equation, ‖U‖ ≤ Ct^a, ‖U⁻¹‖ ≤ Ct^(−(a+ρ)) and W − I = O(t^(1−ρ)).
- `integral_G`, `norm_AG`, `solve_r`: with the slow propagator Y, r′ = A∫₀ᵗG(k + r) for A = e^(−nψ)U⁻¹𝓠Y and
  G = e^(nψ)Y⁻¹𝓡U. The weights e^(±nψ) cancel through `laplace`, so ‖A(τ)∫₀^τ Gy‖ ≤ αβT^(1−ρ)‖y‖/(n/2 + a + 1), and
  `gronwall_history` from r(0) = 0 gives ‖r‖ ≤ ‖k‖(e^(Kt) − 1) with K of order 1/n.

A finding in step 3 (posted on #1135). The paper's U = t^(𝓣₀)(I + O(t)) is false when 0 < ρ < 1:
`control_frobenius_order` proves that for 𝓣₀ = diag(0, ρ) and 𝓣₁ = E₂₁ no solution has t^(−𝓣₀)U = I + O(t) in its first
column, and `frobenius_order_attained` shows that the order t^(1−ρ) is met there. The proof's bound O(t^(−ρ)) on the
entries of U⁻¹(𝓠𝓡)U holds with I + O(t^(1−ρ)) as well, so the lemma stands. The paper's hypotheses meet the Lean
statement's: the eigenvalues of 𝓣₀ differ pairwise by |Im| ≥ 6.89 (paper/math, before Lemma B6′), so 𝓣₀ is
diagonalizable, and their real parts are near ⟨F²⟩ − 1 = 2.7234, so a ≥ 0.

Not proved for row 15: the split of the M-harmonic system into fast and slow components in the lemma's form, and the
consequence, Lemma B6(M). Controls proved false: `control_unweighted` (`volterra`'s bound without its weight:
Φx(t) = 1 + ∫₀ᵗx on [0, 3] has the fixed point eᵗ, and e³ > 2), `control_rho_one` (τ^(−1) is not integrable at 0) and
`control_frobenius_order`. `review/Axioms1135ba.lean` prints the axioms of all 33 theorems of the four files, only
propext, Classical.choice and Quot.sound, and `review/MustFail1135ba.lean` to `review/MustFail1135bd.lean` restate the
30 that are not controls with breaks under the true proof scripts (10, 7, 8 and 8 errors); each break fails on its own,
and each break's docstring names a point where its statement is false.

The split was judged in #1316 and not attempted: it is a large task, not a small one. C_selection §12 states it in one
sentence ("split the linearized M-harmonic system into fast components a ... and slow components v ... The system reads
t a′ = (nℓ I + 𝓣₀ + t𝓣₁) a + t Q v, v′ = R a + S v") and gives no derivation. A proof needs three things. (1) The
linearization of the projected M-harmonic system along the background, with bounds on Q, R, S, 𝓣₁ uniform in n; the note
assumes the background analytic up to x = 1 and has no n-uniform bound on it, so in Lean these would be hypotheses, as
`lemmaB6P_full`'s are. (2) The fast eigenvectors and the kernel, which `FastEigenvaluesM.lean` has at the slow manifold
(b = 1, m = −p), where the background is only within O(ε^(3/2)) (p + m) and O(ε²) (b − 1) of it. (3) An n-uniform block
diagonalization of the linearized system, with the regular singular point at t = 0 (the pole of λ_u at x = 1), to the
order that leaves 𝓣₀ + t𝓣₁ and the couplings bounded: a Sylvester-operator contraction with explicit constants (Wasow's
reduction; Mathlib has no Sylvester equation and no Riccati reduction), then the same Volterra weights as
`LemmaB6PVolterra.lean`. By comparison the five B6′ files are 1,660 lines and the FastEigenvalues files 2,450; the split
is of that order or larger, an estimate and not a count. The slow components are B2's coordinates of the eigenvalue 0,
not p − m itself (C_selection §12). With v = p − m literally, v′ contains n c u/(x² − c²), so R is O(n); the slow
coordinate is v − (x/c) u, the shift along the fast eigenvector (δu, δv) = (γ a, x a) that §3.2 gives
(`review/sympy_1316b.py`: the linear one-harmonic case with constant c, the n-term of v′ and u′, and w′ = R u + S w with
R, S free of n; `--mutate=literal`, `sign` and `nodrop` each exit 1).

An independent check in scipy and mpmath (raw `I1135-mac/b6p/check_b6p_full.py`) integrates the system in u = ln t for
W − I, b − k and e^(−nψ)v/t from t = 10⁻³⁰, with two fast and two slow components, 𝓣₀ = X diag(λ) X⁻¹ for a non-normal X
and λ = (0.5 + 0.7i, 0.8 − 0.2i), so ρ = 0.3, and smooth 𝓣₁, 𝓠, 𝓡, 𝓢 drawn from a seeded generator. On [10⁻²⁰, 10⁻⁴],
‖W − I‖/t^(0.7) varies by a factor 1.19, while ‖W − I‖/t grows by 5.3 × 10⁴ (by a factor 2.9 at ρ = 0). n sup‖r‖/‖k‖ is
0.829, 0.918, 0.924, 0.923 and 0.923 at n = 4, 16, 64, 256 and 1024, and n sup‖v‖/(e^(nψ)t‖k‖) is 2.55, 3.03, 3.13, 3.15
and 3.15. 𝓠 = 0 gives r = 0 to 4.8 × 10⁻¹⁵, the original system integrated directly from 10⁻² to ½ at n = 16 meets the
scaled solution to 2.6 × 10⁻¹¹, and the points named in the review files' docstrings are evaluated. It shares with the
Lean proof the system, ℓ, ψ and the form a = e^(nψ)t^(𝓣₀)W(k + r), and none of the proof: no Volterra map, Bielecki
weight or fixed point. Each of its six mutations fails.

Row 8 is proved in `lean/DSS/Proposition4.lean` with Mathlib v4.34.1 (#1135), for the closed forms and the elementary
analysis of steps (ii), (iii), (v) and (vi) of the proof of Proposition 4 in paper/math, Lemma product, and the
x-interval of the hypothesis. Here 0 < x < 1, z = x², s ∈ ℂ (the paper's s = iμω), τ_ℓ = Φ − iπ(ℓ + ½), and
K_ℓ = e^(−(2ℓ+1)iπ(1+s))2^(−s−½) (`Kc`), so the paper's K is K₀/(Γ(α)Γ(β)).

- `w_eq_zero_iff`, `deriv_w_tau`, `exp_two_tau`, `one_sub_exp_eq_zero_iff`: 1 − z + ze^(−2τ) vanishes exactly at the
  τ_ℓ, each a simple zero with derivative 2(1 − z), and e^(2τ_ℓ) = z/(z − 1); 1 − e^(−2τ) vanishes exactly at τ = iπm
  (step (ii)).
- `norm_tau0_lt_pi_iff`, `nearest_inside`, `nearest_outside`: |τ₀| < π exactly when |Φ| < (√3/2)π. Then τ₀ and τ₋₁
  are the only singular points at the least distance |τ₀|, and for |Φ| > (√3/2)π the nearest are ±iπ, at distance π
  (step (iii)'s radius).
- `branch`, `Hg_ray`, `h_limit`: H, written with principal logarithms (`Hg`), is holomorphic on an open set that
  holds τ > 0 and the segments [0, τ₀) and [0, τ₋₁), so it is H continued along those rays. On them it is the product
  of the principal branches of its factors, and h_ℓ = lim_(u→1⁻) H(uτ_ℓ)(1 − u)^α is the closed form `hcl`, for
  ℓ = 0 and ℓ = −1 (step (iii)'s constants).
- `K_identity`, `term_identity`: x2^(1−β)h_ℓτ_ℓ^(s+½) = K_ℓx²(1 − x²)^(−1−s), so the ℓ-th Darboux term
  x2^(1−β)h_ℓτ_ℓ^(−k) is K_ℓx²(1 − x²)^(−1−s)τ_ℓ^(−(k+s+½)) (step (vi), for both ℓ).
- `weight`, `weight_lt_one_iff`, `term_conj`, `neg_one_term_not_small`: for real k the ℓ = −1 term is
  e^(−2 Im s (π − arg τ₋₁)) times the ℓ = 0 term in modulus, the same factor for every k. The factor is below 1
  exactly when Im s > 0, the ℓ = −1 term at s̄ is the conjugate of the ℓ = 0 term at s, and the ℓ = −1 term is not
  O(1/k) times the ℓ = 0 term.
- `gamma_ratio`: Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) → 1 for Im s ≠ 0, from Mathlib's Gauss product (step (vi);
  the rate is below, in `Proposition4Rate.lean`).
- `product_bound`, `product_lemma`: if |a_k| ≤ C g(k) with g(k) = k!(k + 1)^p/ρ_A^k, and |b_j| ≤ D j!/ρ^j with
  0 < ρ_A < ρ, then |(ab)_k − b₀a_k| ≤ E g(k)/k for k ≥ 1; if also c g(k) ≤ |a_k|, this is ≤ E|a_k|/k (Lemma
  product, with its exact factorial growth read as this two-sided bound).
- `abs_Phi_lt_iff'`, `xm_xp_bounds`: |Φ| < (√3/2)π exactly when x₋ < x < x₊, with x₋ = (1 + e^(√3π))^(−1/2) and
  x₊ = (1 + e^(−√3π))^(−1/2), and 0.0656 < x₋ < 0.0658, 0.9978 < x₊ < 0.9979.

Findings on the statement (posted on #1135 with proposed text; paper/math and the README state it alike):

- The displayed eq:prop4, the ℓ = 0 term times 1 + O(1/k), is false. The ℓ = −1 term, which the proposition's next
  sentence mentions, is not O(1/k) relative to it (`neg_one_term_not_small`). With both terms the form is
  y_k = x²(1 − x²)^(−1−s)Γ(k + s + ½)[Kτ₀^(−(k+s+½)) + K′τ₋₁^(−(k+s+½))](1 + O(1/k)), with
  K′ = e^(iπ(1+s))2^(−s−½)/(Γ(α)Γ(β)). As numerical evidence, a fit over k = 100–400 recovers both constants, to
  4.2×10⁻¹⁸ (ℓ = 0) and 2.5×10⁻¹² (ℓ = −1), and k|y_k/(both terms) − 1| ≤ 26.54 for k = 30–400.
- The relative weights 8×10⁻⁵ (x = 0.5) to 5×10⁻⁸ (x = 0.95) hold for μω > 0. For μω < 0 the factor exceeds 1
  (`control_mu_neg`): the series at −μ is the conjugate of the series at μ (`term_conj`), so the ℓ = −1 term
  dominates, and at μ = −1, x = 0.5 the ℓ = 0 term alone misses y_k by a factor of at least 1.089×10⁴.
- "Equivalently 0.066 < x < 0.998" is off in the third digit at both ends: x₋ = 0.06569 and x₊ = 0.99784
  (`xm_xp_bounds`), and x = 0.0659 satisfies the hypothesis (`control_interval`).
- "The measured constant equals K to 1 + 3.65/k" keeps the real part of the Gamma ratio's correction,
  s(1 − s)/(4k) = (3.652 + 0.956i)/k at μ = 1. Lean proves the 1/k term s(1 − s)/(4k) with a remainder O(1/k²)
  (`ratio_second_isBigO`); the value at μ = 1 is numerical evidence at k = 10⁶.
- paper/math's status table and the README's summary table call Proposition 4 proved, while this row and §6's
  Fidelity row quoted it as "a derivation (not yet a full proof)", a phrase the README no longer contains. With the
  two-term form, steps (i)–(iv) rest on the theorems listed next, by hand.

Euler's integral (step (i)), Watson's lemma (step (ii)), Darboux's theorem (step (iii)), Binet's series (step (iv)) and
step (v) with eq:prop4 itself are below, in `Proposition4Euler.lean`, `Proposition4Watson.lean`, `DarbouxCoeff.lean`,
`DarbouxH.lean`, `Proposition4Binet.lean` and `Proposition4Product.lean`. `Proposition4.lean` proves the closed forms
that step (vi) combines and the facts that decide which terms enter. Controls proved false: Lemma product fails at ρ_A =
ρ, with a_k = b_k = k! (`control_product`); the hypothesis is not 0.066 < x < 0.998, since x = 0.0659 satisfies it
(`control_interval`); the weight is not below 1 for every imaginary s, since s = −i breaks it (`control_mu_neg`); and K₀
with e^(+iπ(1+s)) breaks the ℓ = 0 identity at s = i/2 (`control_K_sign`). `review/MustFail1135t.lean` restates all 64
theorems other than the controls with breaks under the true proof scripts (81 errors). Every theorem uses only propext,
Classical.choice and Quot.sound. An independent check in mpmath (raw `I1135-mac/row8/check_p4.py`) continues H along the
rays with unwrapped logarithms and compares the limit with `hcl`, tests the identities at random complex s and k,
computes y_k to order 400 at 330 and 400 digits and fits both terms, and tests the interval, the Gamma ratio at k = 10⁶
and Lemma product on a planted pair. It shares with the Lean proof the definitions of τ_ℓ, H, h_ℓ and K_ℓ, and its eight
mutations each fail.

The rates of steps (vi) and (iv) are proved in `lean/DSS/Proposition4Rate.lean` (#1135). For a + b = c + d and no
poles, F(k) = Γ(a + k)Γ(b + k)/(Γ(c + k)Γ(d + k)) satisfies F(k) = F(k + 1)(1 + (cd − ab)/((k + a)(k + b))) and
F(k) → 1, so the product telescopes, and for k ≥ 1, 2‖a‖, 2‖b‖, 8‖cd − ab‖ it gives ‖F(k) − 1‖ ≤ exp(8‖cd − ab‖/k) − 1
and ‖F(k) − 1 − (cd − ab)/k‖ ≤ (64‖cd − ab‖² + 8‖cd − ab‖(‖1 − a − b‖ + ‖ab‖))/k² (`Fr_bound`, `Fr_bound2`). Here
Im s ≠ 0, α = (1 + s)/2, β = (2 + s)/2 and κ = (1 + 1/ε)/2.

- `ratio_bound`, `ratio_second`, `ratio_isBigO`, `ratio_second_isBigO`: step (vi)'s ratio
  Γ(k + α)Γ(k + β)/(Γ(k + 1)Γ(k + s + ½)) is 1 + O(1/k), and its 1/k term is s(1 − s)/(4k), with a remainder of at
  most C₂(s)/k² for k ≥ k₀(s) = 1 + ‖1 + s‖ + ‖2 + s‖ + 2‖s(1 − s)‖, with
  C₂(s) = 4‖s(1 − s)‖² + 2‖s(1 − s)‖(‖1 + 2s‖/2 + ‖(1 + s)(2 + s)‖/4).
- `Q_eq`, `g_bound`, `Q_bound`, `Q_isBigO`, `prefactor_isBigO`: step (iv) at leading order. The prefactor
  P(κ)(2ε)^β(1 + ε)^(−β)Γ(β) equals Γ(κ)/(Γ(κ − β)κ^β), which is within exp((4‖β‖ + 16‖β‖²)/κ) − 1 of 1 for real
  κ ≥ 2, 2‖β‖. So the prefactor is 1 + O(ε) as ε → 0⁺ for every β with Im β ≠ 0.

Controls proved false: no 1/k coefficient other than s(1 − s)/4 leaves a remainder O(1/k²) (`control_ratio_coeff`),
so the ratio is not 1 + O(1/k²) (`control_ratio_rate`); without the factor 2 of (2ε)^β the prefactor tends to 2^(−β),
not 1, when Re β ≠ 0 (`control_no_two`). `review/MustFail1135zd.lean` restates all 44 theorems other than the
controls with breaks under the true proof scripts (50 errors), and every theorem uses only propext, Classical.choice
and Quot.sound. An independent check in mpmath at 40 digits (raw `I1135-mac/p4rate/check_p4rate.py`) evaluates the
Gamma functions directly, tests the bounds on grids of s, k, β and ε, and finds k(ratio − 1) → s(1 − s)/4 and
κ(g − 1) → −β(β + 1)/2. It shares with the Lean proof the definitions of F, the ratio, k₀, g, κ, the prefactor and
the right sides of the bounds, not the telescoping, and its four mutations each fail. Step (iv) to every order is
below, in `Proposition4Binet.lean`.

Step (i) is proved in `lean/DSS/Proposition4Euler.lean` (#1135), with ₂F₁ as Mathlib's `ordinaryHypergeometric` and
principal powers.

- `binom_hasSum`: (1 − u)^(−a) = Σ (a)_n uⁿ/n! for ‖u‖ < 1, from Mathlib's binomial series.
- `euler`: for ‖z‖ < 1, Re b > 0 and Re(c − b) > 0,
  ₂F₁(a, b; c; z) = Γ(c)/(Γ(b)Γ(c − b)) ∫₀¹ t^(b−1)(1 − t)^(c−b−1)(1 − zt)^(−a) dt, by integrating the binomial
  series term by term (dominated convergence) against the Beta integral.
- `euler_tau`: the substitution 1 − t = e^(−2τ) turns that integral into
  2∫₀^∞ e^(−2(c−b)τ)(1 − e^(−2τ))^(b−1)(1 − z + ze^(−2τ))^(−a) dτ, for every a, b, c, z.
- `y_tau`, `G_eq_Hg`, `Q_eq_P`: with z = x², 0 < x < 1 and 0 < Re β < κ,
  y = x ₂F₁(α, β; κ; x²) = x P(κ) · 2∫₀^∞ e^(−τ/ε)G(τ) dτ, where P = Γ(κ)/(Γ(β)Γ(κ − β)) is the P of step (iv)'s
  prefactor and G = e^((2β−1)τ)(1 − e^(−2τ))^(β−1)(1 − z + ze^(−2τ))^(−α) is τ^(β−1)H on τ > 0, with H as above.

Controls proved false: without the factor 2 of the substitution the τ form fails at a = 0, b = 1, c = 2, z = 0
(`control_two`); Euler's formula fails without Re(c − b) > 0, at a = 0, b = c = 1, z = 0, where the right side is 0
because Γ(0) = 0 in Mathlib (`control_hcb`); the binomial series does not sum to (1 + u)^(−a) (`control_sign`).
`review/MustFail1135ze.lean` restates all 20 theorems other than the controls with breaks under the true proof scripts
(26 errors), and every theorem uses only propext, Classical.choice and Quot.sound. An independent check in mpmath at 40
digits (raw `I1135-mac/euler/check_euler.py`) compares Euler's integral and the τ form, by tanh-sinh quadrature, with
mpmath's hyp2f1 at complex parameters, and step (i) at s = ±iω_∞ and other s, x and ε. It shares with the Lean proof
the definitions of the integrands, P, G, H and κ and the principal branch of every power, not the series, the Beta
integral or the change of variables, and its four mutations each fail. Step (ii), next, takes the τ integral to the
series in ε.

Step (ii) is proved in `lean/DSS/Proposition4Watson.lean` (#1135). H_m are the coefficients of a power series of H at
0, and every power is principal.

- `laplace_cpow`, `laplace_rpow`: ∫₀^∞ e^(−τ/ε)τ^(a−1) dτ = ε^aΓ(a) for Re a > 0 and ε > 0, with the integrand
  integrable.
- `watson`: Watson's lemma. If H has a power series at 0, Re β > 0, G = τ^(β−1)H on τ > 0, and e^(−τ/ε₀)G is
  integrable on τ > 0 for one ε₀ > 0, then ∫₀^∞ e^(−τ/ε)G dτ − Σ_{m<N} H_mΓ(m + β)ε^(m+β) = O(ε^(N + Re β)) as
  ε → 0⁺, for every N. The proof splits the integral at a radius δ inside the disc of H's series; past δ, e^(−δ/ε) is
  O(ε^p) for every p.
- `integrableOn_G`, `exists_eps0`, `analyticAt_Hg`: the hypotheses hold for the proposition's G, with z = x²,
  0 < x < 1 and Re β > 0. Euler's integrand is integrable, so e^(−τ/ε)G is integrable on τ > 0 whenever Re β < κ,
  which holds for 0 < ε ≤ 1/(2 + |Re s|); and H is analytic at 0.
- `step_ii`, `y_watson`: 2∫₀^∞ e^(−τ/ε)G dτ = 2Σ_{m<N} H_mΓ(m + β)ε^(m+β) + O(ε^(N + Re β)) for every N, and with
  step (i), y = x P(κ)(2Σ_{m<N} H_mΓ(m + β)ε^(m+β) + R(ε)) for small ε > 0, with R = O(ε^(N + Re β)).

The paper bounds |G| ≤ Ce^τ on τ > 0 for s = iμω. Here the integrability of e^(−τ/ε₀)G for one ε₀ takes the place of
that bound, and it holds for every s with Re β > 0. Controls proved false: the Laplace transform of τ^(a−1) is not
ε^(a−1)Γ(a), at a = 1, ε = 2 (`control_laplace`); the remainder is not O(ε^(N + Re β + 1)) in general, at β = 1,
H = G = 1, N = 0, where the integral is ε (`control_rate`); e^(−δ/ε) ≤ ε^p fails at δ = 0 (`control_delta`).
`review/MustFail1135zf.lean` restates all 22 theorems other than the controls with breaks under the true proof scripts
(26 errors), and every theorem uses only propext, Classical.choice and Quot.sound. An independent check in mpmath at
40 digits (raw `I1135-mac/watson/check_watson.py`) computes the H_m as Cauchy integrals on two radii and the τ integral
by tanh-sinh quadrature and from mpmath's hyp2f1. For N = 0..5 at s = 1.3i, −0.5 + 0.7i and iω_∞, x = 0.6, it finds
the remainder over ε^(N+β) equal to 2H_NΓ(N + β) to 6% at ε = 0.005, with its deviation equal to the next term's share
to 5% (numerical evidence). It shares with the Lean proof the definitions of G, H, κ and P and the principal branch of
every power, not the power series, the split at δ or dominated convergence, and its four mutations each fail. Step
(v) is below, in `Proposition4Product.lean`. Step (iii), next, gives the growth of the H_m.

Step (iii) is proved in `lean/DSS/DarbouxCoeff.lean` and `lean/DSS/DarbouxH.lean` (#1135), from the Taylor
coefficients alone, with no contour integral. Here 0 < x < 1 with |Φ| < (√3/2)π, −1 < Re s < 1 (the paper's s = iμω
has Re s = 0), α = (1 + s)/2, and H_m are the coefficients of any power series of H at 0.

- `A_upper`, `A_lower`: the coefficients A(c, n) = Ring.choose(c + n − 1, n) of (1 − u)^(−c) satisfy
  |A(c, n)| ≤ K n^(Re c − 1) for n ≥ 1 and |A(c, n)| ≥ k n^(Re c − 1) for large n, for c ∉ {1, 0, −1, …}, from
  Gauss's product.
- `Dec.mul`, `Dec.quot_dec`: the sequences with |c_n|Rⁿ ≤ C(n + 1)^(−σ) are closed under Cauchy products for σ > 1,
  and the quotient (g − g(b))/(1 − τ/b), |b| = R, of such a g has |d_n|Rⁿ ≤ C′(n + 1)^(−s) for 0 ≤ s < σ − 1.
- `darboux`: Darboux's theorem. If f = (1 − τ/a)^(−α)(1 − τ/b)^(−α)E has a power series at 0, with a ≠ b,
  |a| = |b| = R, 0 < Re α < 1 and E holomorphic on a disc of radius R′ > R, then for m ≥ 1
  f_m = Σ_(c = a, b) E(c)(1 − c/c′)^(−α) Ring.choose(α + m − 1, m) c^(−m) + O(m^(Re α − 2)R^(−m)), with c′ the
  other point. The proof multiplies f by 1 = (λ(1 − τ/a) + μ(1 − τ/b))³, λ = a/(a − b), μ = b/(b − a).
- `w_factor`, `wq_ne_zero_ball`, `q_ne_zero`, `exists_E`: on the disc of radius π, 1 − z + ze^(−2τ) =
  (τ − τ₀)(τ − τ₋₁)wq(τ) with wq entire and without zeros, (1 − e^(−2τ))/τ has no zero, and so
  H = (1 − τ/τ₀)^(−α)(1 − τ/τ₋₁)^(−α)E near 0 with E holomorphic on that disc (a logarithm from a primitive of f′/f,
  `exists_log_ball`).
- `consts`: E(τ_ℓ)(1 − τ_ℓ/τ_ℓ′)^(−α) = h_ℓ for ℓ = 0, −1, with ℓ′ the other, from `h_limit` and the identity theorem
  on the segments [0, τ_ℓ).
- `step_iii`: |H_m − Σ_(ℓ=0,−1) h_ℓ Ring.choose(α + m − 1, m) τ_ℓ^(−m)| ≤ C m^(Re α − 2)|τ₀|^(−m) for m ≥ 1.
  `step_iii_paper`: the paper's form, H_m = Σ_ℓ h_ℓ Γ(m + α)/(Γ(α) m!) τ_ℓ^(−m)(1 + δ_ℓ(m)) with |δ_ℓ(m)| ≤ C/m for
  large m. `exists_series`: H has a power series at 0.

Controls proved false, for every such x and s: the bound fails with the ℓ = −1 term dropped (`control_drop`), with
Ring.choose(α + m, m) in place of Ring.choose(α + m − 1, m) (`control_shift`), and with h₀ on the other branch of
(1 − τ/τ₀)^(−α), e^(2πiα)h₀ (`control_branch`). `review/MustFail1135zp.lean` and `review/MustFail1135zq.lean` restate
all 76 theorems other than the controls with breaks under the true proof scripts (52 and 31 errors), and every theorem
uses only propext, Classical.choice and Quot.sound. An independent check in mpmath at 90 digits (raw
`I1135-mac/darboux/check_darboux.py`) computes the H_m to m = 200 by series arithmetic, with the same result at 110
digits, at x = 0.5 and 0.9 with s = iω_∞ and s = −0.5 + 0.7i, and at x = 0.5, s = 0. At each point the remainder times
m^(2 − Re α)|τ₀|^m stays bounded: its largest value on m = 100–200 is at most 1.1 times its largest value on m = 25–50
(numerical evidence). The check also tests Darboux's theorem on a planted f, compares `hcl` with H((1 − ε)τ_ℓ)ε^α at
ε = 10⁻³⁵, and evaluates each mutated statement at the point its docstring names. It shares with the Lean proof the
definitions of H, h_ℓ, τ_ℓ, Φ, w, q and wq and the principal branch of every logarithm and power, not the series or any
part of the proof, and its four mutations each fail. At s = iω_∞ the check on H cannot see the ℓ = −1 term by
m = 200, since there |h₋₁/h₀| is 8.0 × 10⁻⁵ (x = 0.5) and 2.2 × 10⁻⁷ (x = 0.9), far below the remainder's constant;
the other three points catch its omission. Not proved here: the case |Φ| > (√3/2)π, where the nearest singularities
are ±iπ, which the statement of Proposition 4 does not use.

Step (iv) is proved in `lean/DSS/Proposition4Binet.lean` (#1135). Here Im β ≠ 0, κ = (1 + 1/ε)/2, and the prefactor
Q(ε) = P(κ)(2ε)^β(1 + ε)^(−β)Γ(β) equals g(κ) = Γ(κ)/(Γ(κ − β)κ^β) (`Q_eq` above). Every power is principal.

- `frullani`, `step_factor`, `g_eq`: Binet's representation. With F(t) = [(e^(βt) − 1) − β(1 − e^(−t))]/(t(1 − e^(−t)))
  and I(κ) = ∫₀^∞ e^(−κt)F(t) dt, g(κ) = exp(−I(κ)) for real κ > ‖β‖ + 2. Both sides follow the same one-step
  recursion, by Frullani's integral ∫₀^∞ e^(−κt)(e^(ct) − 1)/t dt = −Log(1 − c/κ) for ‖c‖ < κ (termwise), and both
  tend to 1. No branch of the logarithm of g enters.
- `differentiableAt_F`, `norm_F_le`: F is analytic on |t| < 2π, with F(0) = (β² + β)/2, and
  ‖F(t)‖ ≤ (‖β‖² + ‖β‖)e^((‖β‖+2)t) for t > 0.
- `I_kap`, `L_asymp`: with H(τ) = e^(−τ/2)F(τ) and H_m its Taylor coefficients at 0, I(κ(ε)) is the Laplace integral
  of H in 2ε, so Watson's lemma (`watson`, step (ii)) gives −I(κ(ε)) = Σ_(j<N) ℓ_jε^j + O(ε^N) for every N, with ℓ₀ = 0
  and ℓ_(m+1) = −2^(m+1)m! H_m.
- `pexp_bound`, `exp_asymp`: the formal exponential. If ‖ℓ_j‖ ≤ C j!/R^j, the coefficients b_n of exp(Σ ℓ_jX^j)
  satisfy ‖b_n‖ ≤ e^(C/(1 − r/R)) n!/r^n for 0 < r < R, since Σ_(j≤n) ‖a_j‖r^j/j! is submultiplicative under the
  Cauchy product (`wsum_mul`). If L(ε) has the series Σ ℓ_jε^j to every order, with ℓ₀ = 0, then exp L(ε) has the
  series Σ b_jε^j to every order.
- `binet`: Q(ε) = Σ_(j<N) b_jε^j + O(ε^N) as ε → 0⁺ for every N, with b₀ = 1, b₁ = −β(β + 1), and for every
  0 < r < π a D with ‖b_j‖ ≤ D j!/r^j, from Cauchy's estimate for H on a circle of radius below 2π (`norm_ell_le`,
  `bcoef_bound`). These b_j are the paper's p_j.

Controls proved false: b₁ = −β(β + 1)/2, the 1/κ coefficient read as the ε coefficient without the factor 2 of
1/κ = 2ε/(1 + ε) (`control_b1`, at β = i); Frullani's integral equal to Log(1 − c/κ) (`control_frullani_sign`, at
c = 1, κ = 2); the step of I without the term β(1 − e^(−t)) of F, exp(−(I(κ) − I(κ + 1))) = 1 − β/κ
(`control_step_term`, at β = 1, κ = 4); F analytic at 2πi (`control_F_analytic`, at β = i, where E(2πi) = 0 and
M(2πi) ≠ 0), so H's series at 0 has radius at most 2π. `review/MustFail1135bi.lean`, `MustFail1135bj.lean` and
`MustFail1135bk.lean` restate all 69 theorems other than the controls with breaks under the true proof scripts (19, 29
and 27 errors), and every theorem uses only propext, Classical.choice and Quot.sound. An independent check in mpmath at
50 digits (raw `I1135-mac/binet/check_binet_mp.py`) builds the p_j from the Bernoulli-polynomial series of ln Γ(z + h)
(DLMF 5.11.8), with no Laplace integral and no F, composed with 1/κ = 2ε/(1 + ε) and exponentiated. At five complex β
it finds p₀ = 1 and p₁ = −β(β + 1), and (Q(ε) − Σ_(j<N) p_jε^j)/ε^N → p_N at the rate ε for N = 1..8, against
mpmath's gamma. It finds |p_j| ≈ C(j − 1)!/π^j: an estimate of the radius free of C, from j = 45 and 60, is within
0.6% of π at each β (numerical evidence). It also tests g = exp(−I) by quadrature, which shares F's formula, and
evaluates each mutated statement at the point its docstring names. It shares with the Lean proof the definitions of Q,
κ and F and the principal branch of every power, not the series, Watson's lemma or the formal exponential, and its four
mutations each fail. Not proved here: that π is the exact radius of Σ p_jτ^j/j! (the bound gives at least π). Step
(v) is next, in `Proposition4Product.lean`.

Step (v) and eq:prop4 are proved in `lean/DSS/Proposition4Product.lean` (#1135). Here 0 < x < 1, Im s ≠ 0,
−1 < Re s < 1, α = (1 + s)/2, β = (2 + s)/2, κ(ε) = (1 + 1/ε)/2 and y(ε) = x ₂F₁(α, β; κ(ε); x²) (`yfun`). Every power
is principal. f has the asymptotic series Σ u_jε^j (`Asymp`) when f(ε) − Σ_(j<N) u_jε^j = O(ε^N) as ε → 0⁺ for every N.

- `asymp_mul`, `asymp_of_hasFPowerSeriesAt`, `asymp_unique`: the series of a product is the Cauchy product of the
  series, a function analytic at 0 has its Taylor series, and the coefficients are unique.
- `asymp_one_add_cpow`, `dcoef_bound`, `ccoef_bound`: (1 + ε)^β has the binomial series d, with ‖d_j‖ ≤ K2^j, so
  Q(ε)(1 + ε)^β has the series c = b * d, with b Binet's series of step (iv), and for every 0 < r < π a D with
  ‖c_j‖ ≤ D j!/r^j.
- `y_asymp`, `y_unique`: step (v). y = K₀Q(ε)(1 + ε)^βA(ε), with K₀ = x2^(−s/2)/Γ(β) = x2^(1−β)/Γ(β) (`K0`) and A(ε)
  the Laplace integral of step (ii), whose series is Σ a_mε^m with a_m = H_mΓ(m + β), so the powers ε^(±β) cancel. So y
  has the asymptotic series with y_k = K₀(c * a)_k (`ycoef`), and these are its only coefficients.
- `T_identity`, `K0_acoef`: K₀Γ(k + β) times the ℓ-th Darboux term of H_k is T_ℓ(k) times the Gamma ratio
  Γ(k + α)Γ(k + β)/(k!Γ(k + s + ½)), with T_ℓ(k) = K_ℓτ_ℓ^(−(k+s+½))x²(1 − x²)^(−1−s)Γ(k + s + ½)/(Γ(α)Γ(β)) (`T`).
  With step (iii) and the ratio's rate, K₀a_k = T₀(k)(1 + O(1/k)) + T₋₁(k)(1 + O(1/k)).
- `norm_T_neg_one`, `weight_ne_one`, `norm_Mk_ge`, `Mk_ne_zero`: ‖T₋₁(k)‖ = W‖T₀(k)‖ with
  W = e^(−2 Im s (π − arg τ₋₁)) ≠ 1, so M_k = T₀(k) + T₋₁(k) (`Mk`) has ‖M_k‖ ≥ |1 − W|‖T₀(k)‖ > 0: the two terms
  cannot cancel.
- `norm_T_zero`, `gamma_gfac`, `R_eventually`: ‖T₀(k)‖ is a fixed multiple of k!(k + 1)^(Re s − ½)/|τ₀|^k times a
  factor that tends to 1. So |a_k| is bounded by that Gevrey sequence, and Lemma product (`product_bound`, with r
  between |τ₀| and π) gives y_k = K₀a_k + O(k!(k + 1)^(Re s − ½)/(k|τ₀|^k)). Only the upper bound on |a_k| enters;
  the lower bound that the paper's Lemma product assumes comes from ‖M_k‖ in the step above.
- `eq_prop4`: for |Φ(x)| < (√3/2)π, y has an asymptotic series Σ y_kε^k at 0⁺, its coefficients are unique, and there
  is a C with ‖y_k − M_k‖ ≤ C‖M_k‖/k for every k ≥ 1. This is paper/math's eq:prop4 with both terms, for every s with
  Im s ≠ 0 and −1 < Re s < 1, which covers s = iμω with μω ≠ 0.

Controls proved false: eq:prop4 without the ℓ = −1 term, ‖y_k − T₀(k)‖ ≤ C‖T₀(k)‖/k, at every admissible x and s
(`control_drop_neg_one`); eq:prop4 with K and K′ both multiplied by 2^(s/2), the factor 2^(1−β) of K₀ read as 2, at
s = i and every admissible x (`control_K_scale`); the combining step at W = 1, where T₋₁ = −T₀ is allowed
(`control_combine`). `review/MustFail1135pa.lean`, `MustFail1135pb.lean` and `MustFail1135pc.lean` restate all 44
theorems other than the controls with breaks under the true proof scripts (15, 17 and 18 errors), and every theorem
uses only propext, Classical.choice and Quot.sound. An independent check in mpmath (raw
`I1135-mac/stepv/check_stepv_mp.py`), at x = 0.5, 0.8 and 0.9 and s = 0.5i and −0.3 − 0.8i, computes y_k to k = 150
at 400 digits two ways: from the hypergeometric sum rearranged in powers of ε, and as K₀(c * a)_k with c from the
Bernoulli-polynomial series of ln Γ (DLMF 5.11.8) times the binomial series, and H's series from power-series
logarithms and exponentials. They agree to 1.9 × 10⁻³⁰⁸ relative, the hypergeometric side's own error at 400 against
500 digits. The remainder of mpmath's hyp2f1 after N of these terms, over ε^N, tends to y_N at the rate ε for
N = 1..8. k|y_k/M_k − 1| is at most 2.09 for k = 1..150, and the least-squares slopes of its maxima over ten-order
windows against log k, over k = 51..150, are −0.025 to 0.0008 (numerical evidence that it stays bounded); with the
ℓ = −1 term dropped they are 0.89 to 0.97. It shares with the Lean proof the definitions of y, K₀, a, c, T_ℓ, K_ℓ,
M_k and W, and with row 8's `loss_yk.py` the rearrangement of the hypergeometric sum; not the Lean code, Binet's
integral, Watson's lemma or Darboux's theorem. Its six mutations, in ten runs, each fail. Not proved here: the case
|Φ(x)| > (√3/2)π, whose late orders the paper describes without a formula.

Not in Mathlib `v4.33.1`, by file name: a Brouwer or Poincaré–Miranda theorem, interval arithmetic, and a
Krawczyk/Newton–Kantorovich theorem. Miranda-type steps (`pm_dryrun.py`, route A3) should therefore be phrased in the
contraction form of §4 when they go to Lean.

## 4. The certificate and a proof assistant

**What moves into the kernel.** The M = 1 certificate has four stages. Only the last is a finite test on numbers, and it
is exactly where PairCeiling's pattern applies.

| Stage | Now | With the PairCeiling pattern |
|---|---|---|
| (i) start values, a contraction in a weighted space (`fixed_point.py`) | arb | stays outside; part of `EnclOK` |
| (ii) validated Lohner integration with variational columns (`validated_int.py`) | arb; CAPD re-check done (§10; exact hex bounds in `capd_check/results/capd_enclosures_*.json`) | stays outside; part of `EnclOK`, produced twice |
| normalization κ (`krawczyk.normalization`) | arb | stays outside; enters `EnclOK` through g = κ J_D |
| (iv) Krawczyk test (`krawczyk.krawczyk`) on the saved `validated_int_krawczyk_1e-9.json` | arb, about 20 lines of Python | a Lean theorem proved once, and a rational check of the saved data by `decide +kernel` |

The data are tiny: a centre, a half-width, a 2-vector of balls for $`g(\hat x)`$, a 2×2 interval matrix J(X) and the
float matrix Y. arb's midpoints are dyadic, so every lower and upper end is an exact rational. PairCeiling scales
everything to integers at a power of two for fast kernel evaluation, and the same works here.

**Krawczyk without Brouwer.** The test of A_certify §5.1 is

```math
K(X) = \hat x - Y\,g(\hat x) + \big(I - Y\,J(X)\big)(X - \hat x) \subset \mathrm{int}\,X, \qquad X = \hat x + [-h, h]^2 .
```

Let $`M_{ij}`$ be the largest modulus in the interval entry $`(I - Y J(X))_{ij}`$. Then the test is the same as

```math
\lvert Y g(\hat x)\rvert_i + h\sum_j M_{ij} \lt h, \qquad i = 1, 2 .
```

This is in exact arithmetic. arb's outward rounding only makes the computed test stricter, and `krawczyk.py` evaluates
exactly this combination. Put G(x) = x − Y g(x). Since DG(x) = I − Y Dg(x) lies entrywise in I − Y J(X), the mean value
inequality gives

```math
\lvert G(x) - \hat x\rvert_i \le \lvert Y g(\hat x)\rvert_i + h\sum_j M_{ij} \lt h, \qquad
\lVert G(x) - G(x')\rVert_\infty \le q\,\lVert x - x'\rVert_\infty, \qquad q = \max_i \sum_j M_{ij} \lt 1 .
```

So G maps the closed box into itself and is a contraction, and Banach's theorem gives exactly one fixed point in X.
For every A in J(X), $`\lVert I - YA\rVert_\infty \le q \lt 1`$, so YA is invertible. Hence Y is invertible, the fixed
points of G are exactly the zeros of g, and Dg is invertible at the zero. Every step is in Mathlib except the Krawczyk
theorem itself, which is this short argument. With equal half-widths, as in our box, the box is a closed ball for
Mathlib's sup norm on `Fin 2 → ℝ`. Unequal half-widths only need a diagonal rescaling.

**What the Lean theorem would and would not say.** It would say: for *any* C¹ map g on the box whose value at the centre
and whose Jacobian over the box lie in the recorded enclosures, g has exactly one zero in the box, and it is simple. It
would not say that the enclosures are right for the M = 1 selection map. That is `EnclOK`, and it rests on
`fixed_point.py`, `validated_int.py` and arb, as A_certify §9 already states.

Two things are gained:

- the logic and arithmetic of step (iv) no longer rest on Python;
- the interface becomes precise: a file of rational enclosures and the theorem that consumes it.

The CAPD re-check then has a sharp target: produce an independent enclosure file for the same box and pass the same
Lean check. Two independent producers of `EnclOK` and one kernel-checked consumer are the analogue of formal-math's two
kernels.

**Further out** (all from memory, not checked in this session):

- Lean 4 has at least one verified floating-point interval-arithmetic library (Geoffrey Irving's `interval`, used for
  his Mandelbrot-set formalization).
- Isabelle/HOL has Immler's verified ODE solver, which re-checked Tucker's computer-assisted proof of the Lorenz
  attractor.
- Coq has Melquiond's CoqInterval.

Only the Isabelle route integrates ODEs inside a prover, as far as is known here. Bringing step (ii) into Lean would be
a research project of its own (row 18 above). The realistic plan is the split above.

## 5. Recommended first target

**Done (#1077, Lean and Mathlib v4.34.1).** Rows 1, 17 and 24 are proved in `lean/` (`DSS/InnerConstant.lean`,
`DSS/Krawczyk.lean`, `DSS/KrawczykN.lean`), with the instances of Theorem A at M = 1 (CAPD's and arb's enclosures), 3
and 5 decided by the kernel and their controls decided false; every theorem uses only propext, Classical.choice and
Quot.sound. At M = 3 and 5 the hypotheses are enclosures of the products Y g and Y Dg formed in arb, so they are part of
`EnclOK`. An independent review (notes/LEAN_REVIEW_1077.md) found no error and its checks are in `lean/review/`. The
Palomar layout and comparator are not set up. The excited M = 3 zeros (#1079, A_lemmas_M.md §7.1) have instances
`M3exc1` and `M3exc2`, decided the same way. The sketches below are kept as written.

**Step 0, a warm-up (hours).** Set up one Lake project in the Palomar layout: `Challenge.lean`, `Solution.lean`,
`comparator.json`, `lean-toolchain` pinned to formal-math's `v4.33.1`. Prove row 1 in it. This exercises the whole
pipeline (Mathlib cache, Comparator, `#print axioms`, CI) on a statement with no risk.

```lean
import Mathlib

open Complex

/-- PROOF.md §2, "Inner linear constant": with α = (1+s)/2 and β = (2+s)/2 = α + 1/2,
    2^(-s-1/2) / (Γ(α) Γ(β)) = 1 / (√(2π) Γ(1+s)).
    True for every s : ℂ under Mathlib's conventions (Γ = 0 at its poles, z / 0 = 0). -/
theorem inner_weber_constant (s : ℂ) :
    (2 : ℂ) ^ (-s - 1 / 2) / (Gamma ((1 + s) / 2) * Gamma ((2 + s) / 2))
      = 1 / ((Real.sqrt (2 * Real.pi) : ℂ) * Gamma (1 + s)) := by
  -- Legendre: Γ(α) Γ(α + 1/2) = Γ(2α) 2^(1-2α) √π, with 2α = 1 + s and 1 - 2α = -s.
  have h := Complex.Gamma_mul_Gamma_add_half ((1 + s) / 2)
  rw [show (1 + s) / 2 + 1 / 2 = (2 + s) / 2 by ring, show 2 * ((1 + s) / 2) = 1 + s by ring,
    show 1 - 2 * ((1 + s) / 2) = -s by ring] at h
  rw [h]
  -- remains: 2^(-s-1/2) = 2^(-s) 2^(-1/2) (Complex.cpow_add, 2 ≠ 0) and √(2π) = √2 √π
  sorry
```

**The target: a kernel-checked Krawczyk step for the M = 1 certificate (row 17).** It has the highest value for its
effort. It mirrors formal-math's own precedent closely, it complements the CAPD re-check, and it is reusable for A(M=5)
and for route A3's contour certificates. The statement:

```lean
import Mathlib

open Metric

namespace DSS.Krawczyk

/-- ℝ² with Mathlib's sup norm, so a box of half-width h is a closed ball. -/
abbrev V := Fin 2 → ℝ
abbrev M2 := Matrix (Fin 2) (Fin 2) ℝ

/-- One Krawczyk test. Every entry is an exact rational (arb's midpoints and radii are dyadic). -/
structure Data where
  xhat : Fin 2 → ℚ             -- box centre (A, ω/ω∞)
  h : ℚ                        -- half-width, the same in both coordinates
  glo : Fin 2 → ℚ              -- enclosure of g(x̂)
  ghi : Fin 2 → ℚ
  Jlo : Fin 2 → Fin 2 → ℚ      -- entrywise enclosure of Dg over the box
  Jhi : Fin 2 → Fin 2 → ℚ
  Y : Fin 2 → Fin 2 → ℚ        -- preconditioner: any matrix (krawczyk.py uses the rounded inverse of mid J)

def Data.box (d : Data) : Set V := closedBall (fun i => (d.xhat i : ℝ)) d.h

/-- The displayed hypothesis: what fixed_point.py + validated_int.py (and, independently,
    the CAPD re-check) certify outside Lean. -/
def EnclOK (d : Data) (g : V → V) (Dg : V → M2) : Prop :=
  (∀ i, (d.glo i : ℝ) ≤ g (fun k => d.xhat k) i ∧ g (fun k => d.xhat k) i ≤ d.ghi i) ∧
  ∀ x ∈ d.box, ∀ i j, (d.Jlo i j : ℝ) ≤ Dg x i j ∧ Dg x i j ≤ d.Jhi i j

/-- The test in exact rational interval arithmetic: for each i,
    max |Y g(x̂)|_i + h · Σ_j max |(I - Y J)_ij| < h.  (Body omitted; a few lines.) -/
def check (d : Data) : Bool := sorry

/-- Krawczyk's test in contraction form (§4): Banach's fixed point theorem, no Brouwer. -/
theorem krawczyk_of_check (d : Data) (hc : check d = true) (g : V → V) (Dg : V → M2)
    (hg : ∀ x ∈ d.box,
      HasFDerivWithinAt g (LinearMap.toContinuousLinearMap (Matrix.toLin' (Dg x))) d.box x)
    (hE : EnclOK d g Dg) :
    (∃! x, x ∈ d.box ∧ g x = 0) ∧ ∀ x ∈ d.box, g x = 0 → (Dg x).det ≠ 0 := by
  sorry

/-- The data of A_certify §9, generated from solver/proof/validated_int_krawczyk_1e-9.json:
    x̂ = (2.5421480475, 0.7769940136), h = 1e-9. -/
def M1 : Data := sorry  -- a generated file

theorem M1_check : check M1 = true := by decide +kernel

/-- The truncated one-harmonic selection condition has exactly one zero in the box, and it is
    simple, for every map that the validated integration encloses. -/
theorem M1_unique_simple_zero (g : V → V) (Dg : V → M2)
    (hg : ∀ x ∈ M1.box,
      HasFDerivWithinAt g (LinearMap.toContinuousLinearMap (Matrix.toLin' (Dg x))) M1.box x)
    (hE : EnclOK M1 g Dg) :
    (∃! x, x ∈ M1.box ∧ g x = 0) ∧ ∀ x ∈ M1.box, g x = 0 → (Dg x).det ≠ 0 :=
  krawczyk_of_check M1 M1_check g Dg hg hE

end DSS.Krawczyk
```

Not compiled; names follow Mathlib `v4.33.1` as read, but no elaboration was attempted.

**Plan.**

1. Write `check` over ℤ at a fixed power-of-two scale, as PairCeiling does.
2. Prove `krawczyk_of_check` by the argument of §4. This is the only real proof: a few hundred lines.
3. Write a small exporter from the saved JSON (arb's "[mid +/- rad]" strings) to `M1.lean`, recording the JSON's sha256
   in the file header as LawN256.lean does. Prove `M1_check` by `decide +kernel`.
4. Audit with `#print axioms`. Expect only the standard three; PairCeiling's checks need even fewer.
5. When CAPD produces its own enclosure file, add `M1_capd` and check it the same way.

Total: weeks, effort M. Like PairCeiling, the theorems carry `EnclOK` and do not belong in a Comparator configuration
meant as an unconditional claim.

**After that.** The best unconditional target is Proposition 1 (row 6). It is pure algebra, it is the structural result
the whole large-D section rests on, and stating it formally forces the ansatz to be written down completely. The
duplication identity, the reduction of Proposition 2 (row 3), the heat form (row 9) and the λ = 2 identities (row 10)
are smaller companions for the same project.

## 6. Methodological lessons

| | formal-math | This project | What to adopt |
|---|---|---|---|
| What a reader must trust | a short trusted file per topic (`Challenge.lean`; for 3sum-apsp a 139-line file that imports nothing), separate from proofs | statements and proofs are interleaved in README, PROOF.md and proof/*.md | a one-line-per-claim statement index: the statement, where it is proved, its status, its checker |
| Meaning of "proved" | kernel-checked, standard axioms only, two kernels | proved by hand by an agent, re-derived by a separate agent, checked in sympy or arb; no expert review | a fixed status vocabulary, used everywhere: *proved (by hand)*, *checked symbolically*, *certified (computer-assisted; trusted code named)*, *formalized (Lean)*, *conditional (hypothesis named)* |
| Conditional results | the hypothesis is displayed and named (`EnclOK`), and such theorems are kept out of the submitted configuration | A_certify §9 says the certificate "rests on the correctness of the code" | name the interface between numerics and logic, and say which programs produce it |
| Fidelity | `fidelity.divergences`, `NOTE` comments, "What is not proved", "Where the Lean text departs from the paper" | the Proposition 1 ansatz paragraph | a short "departures and gaps" list per document, e.g. that M = 1 is a truncated model, not the physical problem |
| Audit | AUDIT.md per revision: commands, toolchain, verbatim outputs, run-mode caveats, what was not run | "Reproduce" sections and saved JSON runs | for each certificate: tool versions (python-flint, arb, precision), sha256 of saved runs, verbatim pass/fail output, and an explicit list of what has not been re-run |
| Independent checks | Comparator with the `nanoda` second kernel; an independent re-run by a second party | two solvers; two Stokes-multiplier implementations sharing no code; the CAPD re-check | already the same principle; record the outcomes the AUDIT.md way |
| Review | zeta23: `review.status`, reviewers named; statements cold-read by fresh Claude instances | a referee pass by a fresh agent; no human expert | record per claim who reviewed it and how, and keep agent review and human review distinct |
| Disclosure | zeta23: structured (`authors: Claude`; humans directed, chose targets, reviewed, wrote no Lean) | "How this work was done", in prose | the prose is adequate; add the structured form if a Lean project is started |

The single most useful habit to copy is the formal-math split of every claim into three parts:

- the statement a reader must trust;
- the checker that establishes it;
- a record of the check actually having been run.

It costs nothing to adopt in Markdown, and it makes a later move to Lean mechanical.

## 7. Outside contributions

- Both projects say "Research artifact. Not maintained and not accepting contributions." There is no CONTRIBUTING file,
  no issue template and no list of open problems in the repository.
- The root README has a "To add a project" recipe (a lakefile, a Mathlib-only `Challenge`, a `Solution`, a Comparator
  configuration, a row in the table). Read with the per-project notices, this is the maintainers' own procedure, not an
  invitation.
- GitHub metadata, such as whether issues are enabled and who opens pull requests, could not be queried from this
  session.

The practical route for us is a separate Lean project of our own in the same Palomar layout. Once it has an
unconditional Challenge/Solution pair, it could be submitted to the [Palomar registry](https://palomar-registry.org/), the
venue formal-math itself uses. formal-math's README describes submission through <https://submit.palomar-registry.org/>
with a full commit SHA, a selected project directory and a Comparator configuration path. Palomar's own policy
([PalomarPolicy CONTRIBUTING](https://github.com/PalomarRegistry/PalomarPolicy/blob/main/CONTRIBUTING.md)) was not read in
this session. Nothing was submitted, opened or posted anywhere.

## 8. Scope of this note

**Read in formal-math** (commit `e1a4e65`):

- the root README, `.github/workflows/lean-projects.yml` and `.github/scripts/comparator-check.sh`;
- `zeta23/README.md`, `AUDIT.md`, `formalization.yaml`, `comparator*.json`, `lakefile.toml`, part of `Challenge.lean`;
- `Zeta23/PairCeiling/NumericCert.lean`, `LawN256.lean` (header), `CeilingLaw256.lean`;
- the headers of `Zeta23/Analytic/Stirling.lean` and `GammaFacts/StirlingVert.lean`;
- `3sum-apsp/README.md` and the head of `EndStatement.lean`.

The `docs/` files of 3sum-apsp were not read.

**Read in Mathlib** (`v4.33.1`, commit `0df444a`, by sparse checkout; file names over the whole tree):

- `Analysis/SpecialFunctions/Gamma/Beta.lean` (`Complex.Gamma_mul_Gamma_add_half`);
- `OrdinaryHypergeometric.lean`, `RegularizedHypergeometric.lean`, `Gamma/Digamma.lean`;
- `Analysis/ODE/{ExistUnique,PicardLindelof,Gronwall,Transform}.lean`;
- `Topology/MetricSpace/Contracting.lean`, `Analysis/Matrix/Normed.lean`.

**Read here:** README.md (overview, Large-D section, "How this work was done"), PROOF.md, A_certify.md (§1–5, §9),
C_selection.md (§3, §9–13), D_entire.md (§6), GAMMA.md, and `solver/proof/krawczyk.py` with the saved certificate JSON.

No Lean toolchain was installed and nothing was compiled.
