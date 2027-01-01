# The closest published selection rule, read in full against ours (#1326)

Clark and Pimentel (CP) select the critical perfect-fluid solution at D = ∞ by a vanishing Stokes jump
([LIT_REVIEW.md](LIT_REVIEW.md) row L24 had it by abstract). Here the three papers are read whole (TeX), set against our
rule item by item, their estimator is tried on our series, and the published uniqueness statements are checked against
our second solution. Equation numbers are counted from the TeX (section.number, appendices lettered), not from a
compiled PDF. Nothing here says a result of ours is new.

## Verdict

- **Same mechanism class, different problem; neither is an instance of the other.** Both fix a parameter by requiring
  the exponentially small amplitude of a fast mode, set by the regular-centre data, to vanish at a characteristic
  surface where the equations are singular: their sonic point (the unknown is one real number, the central density
  η₀), our light cone (the unknowns are the profile F and the frequency ω, the conditions complex). They only suggest
  our case as an extension (CP26a Sec. 4, last bullet; CP26b, outlook, third bullet). Adding a period to theirs
  changes the unknown, the exponent at the singular surface and the function space (section 3).
- **Their method is formal and numerical.** Nothing is proved. The step from the Stokes jump to the sonic
  discontinuity rests on a stated assumption on the Borel–Laplace resummation (3.2); the roots are followed to n = 250
  (background) and n = 100 (perturbations). Ours has Theorem B(1) at M = 1, certified for n ≥ e^62.5 given Braaksma's
  theorem ([proof/C_selection.md](../proof/C_selection.md) 13.1), and numbers at M = ∞.
- **The count "one more growing mode per member" is stated, not argued** (CP26b, Summary, fourth bullet); the earlier
  numerical support is GRHB with two modes at w ≤ 0.03 (CP26c Table 1, citing Harada and Maeda, gr-qc/0101064).
- **Their estimator in our variables does not help.** It is the roots of the partial sum of S₁ in x = A² (section 5).
  On planted families it needs 41 coefficients at the second zero (26 with the exponential factor removed) and 23 at the
  first; the data have 23. On data it finds no second zero and the first to 2×10⁻³ in ω, against 10⁻⁷ and 10⁻⁵ for
  lapl.py's approximants.
- **Uniqueness.** Both statements are about a solution found by a Newton or relaxation step from a start near the
  known one; neither text reports a search for another. Our second solution is a different branch (A 4.0 against 2.9 at
  D 80, three growing modes against one), so a start continued in D from D = 4 cannot reach it (section 6).

## 1. What was read

| Work | Read |
|---|---|
| CP26a, arXiv:2612.11914, "To Infinity and Beyond: The Perfect Fluid Critical Spacetime" | TeX whole: Secs. 1 to 4 and Appendices A to D (A, D skimmed) |
| CP26b, arXiv:2612.11918, "Gravitational Collapse, Criticality and Universality in Infinite Dimensions" | TeX whole |
| CP26c, arXiv:2612.11898, "A Guide to the Critical Collapse of a Perfect Fluid" | TeX, Table 1 and its notes, the Hunter and sonic-point text by search |
| CP25, arXiv:2504.10590 (scalar CSS) | already read ([matter/CSS.md](../matter/CSS.md) 9); a search of the TeX for stokes, resurg, borel, sonic: 0 hits |
| Gundlach, gr-qc/9604019 (Phys. Rev. D 55, 695) | TeX: Sec. 2.3, Appendices C and D, Conclusions |
| Ecker, Ecker, Grumiller, Jechtl, arXiv:2602.10185 (SciPost Phys. 20, 176) | TeX: Sec. 2 summary, the numerical-method section, the large-D section, Conclusions |

arXiv IDs, titles and dates were checked against the arXiv API (CP26a to c: 7 December 2026, v1). The three CP papers
have no journal reference yet. Their reference lists (99 entries in CP26a, 61 in CP26b, by count of `@`) contain none of
Kruskal, Segur, Tanveer, Saffman, Costin or Berry (a search of the .bib files).

## 2. Side by side

| Item | Clark and Pimentel | Ours |
|---|---|---|
| System | perfect fluid p = wρ, 0 < w < 1; CSS, three first-order ODEs in x = ln(r/(−t)) (CP26a 1.13) | massless scalar; DSS, a PDE in (x, θ), θ periodic, expanded in harmonics ([PROOF.md](../PROOF.md) 1) |
| Limit | D → ∞, ε = 1/(D − 2), w fixed with ε ≪ w; not uniform at w = O(ε) (1.1, Sec. 4) | n = D − 2 → ∞, no matter parameter |
| Small parameter | ε multiplies the derivatives; regions inner X = O(1), connecting u = εe^X = O(1), outer Z = (X₀ − X)/ε (2.1) | slow–fast outer region, inner region at ξ = x/√n, an n-free heat-type system (C_selection 3, Lemma B2) |
| Exponentially small term | Frobenius \|x − x_sp\|^p, p ≈ 1/(2ε) (1.25); WKB mode e^(−χ/ε), χ′ = w/(2(w − e^X)) (2.42); connecting e^(−w/(2u)) u^κ (2.50) | fast mode e^(−nΦ(x)); Frobenius exponent Λ_μ at the light cone with Im Λ_μ ≠ 0 (C_selection summary) |
| Where the jump sits | the sonic point V_x² = w inside the collapsing core, x = O(1); u_sp = εw collapses to u = 0; a nodal point crossed on the primary direction (1.20, Sec. 2.2) | the light cone x = 1 (past self-similarity horizon), a null surface; the multiplier is read at ξ → ∞ of the inner problem |
| Geometry | slow manifold attracting subsonic, repelling supersonic; the analytic solution is a "maximal canard" (2.3) | "a turning point at infinity", the analogue of Xie–Tanveer's and Kruskal–Segur's (C_selection summary) |
| Unknown | η₀, one real number; real roots kept, complex roots called unphysical (App. C) | F(θ) and ω; N = (M + 1)/2 complex conditions against 2N real unknowns (Theorem B(M)) |
| Condition | σ_I(η₀) = 0, equivalently C_C = 0, no sonic discontinuity; σ_I ≈ −π ε^(p̃₀+1/2) C_C / sin(πp) (3.2) | S_μ(F, ω) = 0 for odd μ ≤ M; C_{n,μ} = κ_{n,μ} [S_μ + O(1/n)] |
| How computed | a_n(w, η₀₀) = 0, a polynomial of degree n from the recursion (2.23), n ≤ 250 symbolic; inner version y_n(X) = 0 diagonal by diagonal (3.33); the roots that stay put are kept; error ≈ (χ̃/\|R\|)^n/Γ(n − κ) at a simple root (App. C) | σ_k of S₁ from fits of the late orders of the inner series (J ≤ 1500, k ≤ 24); zeros by Hermite–Padé and differential approximants; hier.py solves at M ≤ 9; finite-D solves read at D = ∞ |
| Order reached | leading order only; higher η₀ₖ stated to follow from linear conditions, not done (3.2) | D = ∞ and the first-order selection; finite-D solves D 36 to 8000 |
| Proved | nothing | Theorem B(1), M = 1, given Braaksma; the linear case (Propositions 2 to 4) |
| Argued | the lateral Borel sums are the two continuations; no competing factorial from the η₀ expansion ("numerical checks"); the root is simple (3.2, App. C) | hypothesis (H-σ) for the outer series; M → ∞ (gap (b)) |
| Numerical | roots to n = 250; Padé for u₀ (3.54, 3.62); w_QM,0 ≈ 0.1136; the spectrum to n = 100 (CP26b) | zeros of S₁: (A, ω/ω∞) = (2.7192, 1.0000), (3.6685, 1.0988), (4.3652, 1.1867) |
| The family | roots by increasing η₀: FLRW (Λ₀ = 0, η₀₀ = 2/(1 + w)²), then GRHA; w = 1/5 gives 50/9 and a rational solution (3.50); spacing → 2/(w(1 + w)); roots go complex past the last real one; their number changes with w by pair mergers (App. C) | known solution, second (3 growing modes), third (hp/data/third_solution_limit.csv); no closed form |
| Growing modes | GRHA one, plus a gauge mode ν = (1 − w)/(1 + w); the exact mode k₀ = 2 exists for every non-FLRW root, so γ = 1/2 (CP26b 22 to 24 and text); each further branch "one additional" | known: one (λ → 2); second: three at D 55, 65 and at D = ∞ with M = 3, 5 (one real, one pair) |
| Time dependence | none; CP26a Sec. 4, last bullet: "We suspect that identifying the nonperturbative sector and requiring the solution to be analytic across the past self-similarity horizon could determine this remaining freedom" | done: this is the rule |
| Scalar field | footnote in Sec. 1: their CSS scalar solutions of CP25 are repulsive fixed points and "a sonic point-like nonanalyticity did not need to be resolved" | the DSS scalar is the case treated |

## 3. Same mechanism, an instance, or different in kind

| Question | Answer | Why |
|---|---|---|
| Is ours their rule with a period added? | No | they do not take that step; it changes three things. (a) The unknown is a real η₀ and its condition one real polynomial root; ours is a complex zero of an entire function of x = A² at each ω (the first zero needs the crossing of Im x₁ at real ω). (b) Their exponent p ≈ 1/(2ε) is real at a nodal sonic point; ours at the light cone is complex because of ω. (c) Their problem is three ODEs; ours is an infinite coupled system with weights e^(π\|ν\|ω/2) that grow faster than the profile's harmonics decay ([PROOF.md](../PROOF.md) summary) |
| Is theirs an instance of ours? | No | no periodic variable, no ω, and the selected object is an η₀ at fixed w |
| Same mechanism? | Yes, at the level of the structure | a formal solution regular at the centre carries an exponentially small fast mode of fixed amplitude; the amplitude is the Stokes constant of an n-free equation (their connecting equation 2.19 at u → 0, our inner equation at ξ → ∞); analyticity at the singular surface needs it to vanish; Kruskal–Segur's dendrite and Xie–Tanveer's finger have this form ([PROOF.md](../PROOF.md) 3) |
| One more kinship (*inferred*) | the sonic point is the fluid's characteristic surface as the light cone is the scalar's; at w = 1 the speeds agree | CP26a does not discuss w = 1 and fixes ε ≪ w, so this is a remark, not a comparison |

## 4. What is common knowledge, what is theirs, and what we cite

| | Items |
|---|---|
| Common knowledge (cite the originals; [PROOF.md](../PROOF.md) 3 and [LIT_REVIEW.md](LIT_REVIEW.md) have them) | selection by the vanishing of an exponentially small Stokes multiplier (Combescot et al. 1986; Hong–Langer 1986; Tanveer 1987; Kruskal–Segur 1991; rigorous: Xie–Tanveer 2003); Darboux and Domb–Sykes large-order analysis, Borel–Padé; analyticity at the sonic point selecting a discrete family in self-similar flow (Hunter 1977; Whitworth–Summers 1985; Ori–Piran 1990; Foglizzo–Henriksen 1993; Harada–Maeda 2001); analyticity at the past self-similarity horizon selecting Δ (Gundlach 1995); canards (Krupa–Szmolyan 2001, which CP cite) |
| Specific to CP26a to c | the application to the relativistic perfect fluid at D = ∞; the matched regions and the connecting-region polynomial a_n(w, η₀₀); the roots as a family with FLRW first and GRHA second; the closed form at w = 1/5; the transition w_QM,0; the same polynomial method for the perturbation exponents, k₀ = 2 and γ = 1/2 |

**Sentences, to be placed by a separate agent** (this note edits none of the files):

- README, "Background and prior work", after the sentence that introduces the selection rule: "The same kind of
  condition, a Stokes jump that must vanish at a singular surface, selects the critical perfect-fluid solution at
  D = ∞, where the jump sits at the sonic point of a continuously self-similar solution and the unknown is the central
  density.[^cp26]" Footnote: "C. R. Clark and G. L. Pimentel, arXiv:2612.11914 (2026), Secs. 2.2 and 3.2; the same
  condition gives the perturbation exponents in arXiv:2612.11918."
- The paper, introduction, beside the Kruskal–Segur citation: "At large D the vanishing of a Stokes jump also fixes the
  central density of the continuously self-similar perfect-fluid critical solution, at its sonic point
  \cite{CP26a}; those authors suggest the discretely self-similar scalar field, with analyticity at the past
  self-similarity horizon, as a further case \cite{CP26a}." Both bib entries are preprints; mark the journal data as
  unverified until they appear.
- [proof/C_selection.md](../proof/C_selection.md), Section 2, one row for the precedents: "Clark and Pimentel,
  arXiv:2612.11914, Secs. 2.2 and 3.2. A formal selection at a sonic point of a CSS fluid with one real unknown. The
  identification of the lateral Borel sums with the two continuations is assumed (their 3.2) and no remainder is
  bounded, so no theorem is available to import."

## 5. Their estimator in our variables

**The map.** CP take a series whose late coefficients grow like C(η) Γ(n − κ)/χⁿ and set the order-n coefficient a_n, a
polynomial of degree n in η, to zero (CP26a 3.17, 3.33; CP26b 14 to 15). Our amplitude is S₁(ω, x) = Σ σ_k(ω) x^k with x
= A², and k is the degree in x ([solver/inner_amp](../solver/inner_amp), σ_k from late-order fits). The same estimator
is the roots of P_N(x; ω) = Σ_{k<N} σ_k x^k, N coefficients, the root nearest x₀ taken (their rule orders the roots and
has no x₀). The crossing ω_c and x_c follow second_zero.py's rule. The script is
[cp_selection.py](../solver/independent_second_zero/cp_selection.py); `--shift z` uses e^(−zx) S, which has the same
zeros. [PROOF.md](../PROOF.md) 4 (route A1) already notes why summing S₁ is hard: with |σ_k/σ_{k+1}| ≈ 0.60k + 2.5 the
terms at x peak near k = (x − 2.5)/0.6, i.e. 8 at the first zero and 18 at the second, and fall below 10⁻⁶ only near k =
37.

**Planted truth** (Kummer family fitted to the data, as in second_zero.py; noise 10⁻¹² relative, seeds 1 to 5; exact
coefficients for the long runs). Criteria fixed before the runs: \|ω_c − ω_p\| ≤ 0.005 and \|x_c − x_p\| ≤ 0.05.
Error dω = ω_c − ω_p of the crossing on exact coefficients (seed 1), against N; "–" is no crossing in the bracket.

| zero, estimator | N=17 | N=20 | N=23 | N=26 | N=29 | N=32 | N=38 | N=41 | N=44 | N=50 | N=59 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| second, plain | – | – | – | – | – | – | – | 0.0016 | −5.3×10⁻⁴ | 4×10⁻⁶ | 1.9×10⁻⁹ |
| second, e^(−zx) S | – | – | −0.012 | −4.5×10⁻⁴ | −2.6×10⁻⁶ | 2.1×10⁻⁸ | 6.7×10⁻¹² | 4.8×10⁻¹⁴ | 2.6×10⁻¹⁶ | 3.4×10⁻²¹ | 3.7×10⁻²⁹ |
| first, plain | – | 0.0071 | −0.0017 | 8.3×10⁻⁵ | 4.8×10⁻⁶ | −5.9×10⁻⁷ | 3.9×10⁻¹⁰ | −2.5×10⁻¹¹ | 2.8×10⁻¹³ | −2×10⁻¹⁶ | −3.6×10⁻²² |
| first, e^(−zx) S | −4.9×10⁻⁴ | −4.8×10⁻⁶ | −2.2×10⁻⁸ | −4.9×10⁻¹¹ | −2.6×10⁻¹⁴ | 1.4×10⁻¹⁶ | 6.6×10⁻²² | 6.6×10⁻²⁵ | 4.7×10⁻²⁸ | 8.8×10⁻³⁵ | −1.4×10⁻⁴⁵ |

With the criteria above: the plain estimator passes at N = 41 (second zero; dx = −0.0099) and N = 23 (first zero; N = 20
fails); with 10⁻¹² noise on five seeds the results at N = 17, 20, 23 are those of the table (the noise does not
show). The shifted one passes at N = 26 (second; dx = −0.014, but −0.37 at N = 23) and N = 17 (first). z = 1.3 + 0.65i
is near the middle of the Laplace-plane arc of the Kummer fits and is not tuned; the zeros do not depend on it.

**Data** (nodes of I82-win2 at ω/ω∞ 1.09, 1.10, 1.11 and of T99-win2 at 0.99, 1.00, 1.01, 23 coefficients; reference
values from the finite-D solves, A 3.6685113 and ω/ω∞ 1.0988427, and for the first zero ω/ω∞ = 1 and A 2.71920576,
the M = 9 limit). dω and dA are against the reference. "Baseline" is lapl.py's primary set at the same N
(third_zero.py, cp_selection_baseline.csv).

| set | N | ω_c | dω | dA | step of x |
|---|---|---|---|---|---|
| first, plain | 21 | 1.000476 | 4.8×10⁻⁴ | −0.012 | 0.078 |
| first, plain | 22 | 0.997069 | −0.0029 | −0.0075 | 0.045 |
| first, plain | 23 | 0.997600 | −0.0024 | −0.0025 | 0.026 |
| first, e^(−zx) S | 21 | 1.000415 | 4.2×10⁻⁴ | 8.7×10⁻⁴ | 0.011 |
| first, e^(−zx) S | 22 | 0.999685 | −3.1×10⁻⁴ | −2.2×10⁻⁵ | 0.0077 |
| first, e^(−zx) S | 23 | 0.999991 | −9.1×10⁻⁶ | −2.6×10⁻⁴ | 0.0042 |
| second, plain | 21 to 23 | none | – | – | 0.70, 0.58, 0.52 |
| second, e^(−zx) S | 21 to 23 | none | – | – | 0.93, 0.79, 1.7 |
| baseline, first | 23 | 1.0000000 | spread 4×10⁻⁹ | A 2.719205 | – |
| baseline, second | 23 | 1.098837 | spread 1.1×10⁻⁴ | A 3.668537 | – |

The step (|x_N − x_{N−1}|) is the estimator's own sign of non-convergence: 0.03 to 0.5 at N = 23, against 3×10⁻⁸ in x
for the baseline. The plain roots nearest x₀ at the second node are 10.7 − 1.6i at N = 23, still moving outward with N.

**Controls.** `--mutate=wshift:0.02` moves the planted crossing and exits 1; `--mutate=truncate:8` exits 1. A shift of
0.005, the width of the criterion, did not fire (exit 0) and was replaced by 0.02.

**Reading.** The roots of a partial sum are resolved only once N passes a threshold that grows with the size of the
root, and moving roots form a front that sweeps outward as N grows; CP see the same (their App. C: "to resolve a large
η₀ one needs a correspondingly large truncation order n"). They reach n = 250 because a_n are exact polynomial
coefficients of a recursion. Ours cost about a day per node at k = 24 and each is a fit, so 23 are available, and the
second zero needs 41 (26 if the exponential is removed first, which is not their step). In CP one index n is both the
order of the late coefficient and the degree of the polynomial; here they are two, and each σ_k is already the j → ∞
limit at fixed k, so what remains is the Taylor truncation in k. **Verdict: does not help** at the coefficients we
have: the first zero to 2×10⁻³ in ω (9×10⁻⁶ with the exponential removed, but 3×10⁻⁴ one order earlier), the second not
at all, against 10⁻⁷ and 10⁻⁵ for lapl.py's approximants, which continue the series beyond its data. It is route A1 of
[PROOF.md](../PROOF.md) 4 again. With 26 or more coefficients and the exponential removed it would work on the planted
family; that is a test for a future σ₂₆.

## 6. Uniqueness as published, and what it would take to land on our second solution

| | Gundlach 1997 (PRD 55, 695) | Ecker, Ecker, Grumiller, Jechtl (2026) | Ours |
|---|---|---|---|
| Statement | "Numerically I have constructed one such solution. Locally it is unique." (2.3); "the unique solution of the resulting eigenvalue problem" (Conclusions) | "In practice, only a single such solution exists" (Sec. 2) | a second solution at 25 values of D from 36 to 8000 ([SECOND_SOLUTION.md](SECOND_SOLUTION.md) verdict), a third (hp/data/third_solution_limit.csv) |
| Expectation | a count of 4∞ free data against 4∞ boundary conditions: "at most a discrete set of solutions" | the method "assumes such a critical solution exists (and is unique)" (Sec. 1) | |
| Unknowns | Fourier components of ξ₀, g, X± in τ, 2N = 128 real variables with Δ in place of the fundamental sine mode of ξ₀ | f_c, Ψ_c, ψ₋ₚ and Δ, 3N_τ/2 real variables, N_τ = 512 for D ≳ 3.2 | centre harmonics 1 to 13 free, M = 32 points in τ |
| Solver | relaxation (Numerical Recipes), midpoint rule; shooting from ζ = 0 to prime it | shooting from both ends to a matching surface, Newton with a finite-difference Jacobian, damping 0.1 | Newton in quad-double, `hp/second_walk.py` |
| Start | not stated for the background | Gundlach's D = 4 solution; steps of δD ≈ 0.01 with the previous solution, then a quadratic extrapolation, as the start | D = ∞ data at the second zero, then 1/(D − 2) corrections (`hp/second_seed.py`, `second_walk.py`) |
| Range | D = 4 | D from 3.05 to 5.5; stopped at 5.5 because the regular and the singular branch at the SSH could no longer be told apart | D 36 to 8000; below 36 not solved |
| Symmetry | a, g, ξ₀ even, X± odd in τ | the same parity | the same class (LIT_REVIEW, #1326 addendum) |

Facts for the comparison, all from stored files:

| | Known | Second | Source |
|---|---|---|---|
| Δ at D 80 | 1.7696 | 1.7029 | hp/data/second_solution_low.csv |
| Δ at D 36 | 1.9143 | 1.9505 | SECOND_SOLUTION.md 3; the two cross at D 44.42 and do not meet there |
| A at D 80 | 2.901 | 4.021 | the same |
| h₁, h₃, h₅, h₇ at D 1291 | 2.73, 0.154, 9.2×10⁻³, 5.6×10⁻⁴ | 3.69, 0.293, 2.5×10⁻², 2.3×10⁻³ | hp/data/two_solutions.csv |
| ω/ω∞ at D = ∞ | 1 | 1.0988427 | hp/data/second_solution_limit.csv |
| Growing modes | one, besides the gauge mode | three (one real, one pair) | SECOND_SOLUTION.md 3 |

**What a code would have needed.** (1) A start in the right basin. The second solution's period is longer than the known
one's below D 44 and its amplitude is 1.4 times larger at D 80 (4.02 against 2.90), so a start that continues the known
solution in D never reaches it: the two branches do not meet. A separate agent's forecast for its echo period is about 8
at D = 4 and 5.9 at D = 5, against 3.445 and 3.222 (a forecast from the task, not a stored value; the solves stop at D
36, so whether the branch exists at D = 4 is open). (2) Resolution is not the obstacle: the harmonics fall by about a
factor 10 each step, and 128 real variables or N_τ = 512 hold far more than the 13 we free. (3) The second solution has
three growing modes, so it would be no attractor, but a boundary-value solver does not see stability. (4) The route that
worked here starts at D = ∞ from the selection rule's second zero and walks down in 1/(D − 2); upward from D = 4 the
same would need a start with Δ near 8 and A near 1.4 times the known solution's. Neither text claims to have searched
for a second solution; "unique" is a statement about the solution their start converges to.

## 7. Not done, and what looks wrong

- CP26c and the Class B appendix were not read line by line. Maeda–Harada (L24's first half) is still by abstract.
- The estimator was tried on 23 coefficients (25 at one node of the first zero). The N needed comes from planted
  families, not from data.
- The inner-series version of their rule (y_n(X) = 0 order by order) needs the unfitted late-order coefficients; those
  are not stored.
- **README line 573** says that without truncation the first zero is within 5×10⁻⁵ of ω∞. The same nodes (T99-win2, 23
  coefficients) give ω/ω∞ = 1.0000000 to the seven digits printed by lapl.py's primary set (cp_selection_baseline.csv).
  They do not conflict (a bound and a value); the line could be tightened.
- CP's larger roots have an asymptotically constant spacing (their App. C). Three zeros of S₁ (A 2.7192, 3.6685, 4.3652)
  do not decide whether ours do; not tested.
- The first control (`wshift:0.005`) was too weak (exit 0); see section 5.
