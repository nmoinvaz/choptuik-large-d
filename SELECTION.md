# The selection rule at D = ∞

At leading order at large D every period solves the equations, and no order of the 1/D expansion fixes it (Propositions
1–4). The computed solutions still tend to one period, Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ (an estimator range). The
selection rule is our explanation: only for certain periods is the solution smooth across the light cone, and Δ∞ is one
of them. It is a conjecture (Conjecture 1).

What it is good for:

- It explains why Δ∞ has its value. It is not a formula and not a faster method: it gives Δ∞ = 1.64387 ± 0.00006 (an
  estimator range), and the full solves give 24 decimals ([README](README.md#the-limit-d--)).
- No computed value of Δ or γ in this repository uses it.
- For a model with one harmonic it is a certified theorem at very large D (Theorem B(1) below), assuming Braaksma's
  summability theorem.

[LARGE_D.md](LARGE_D.md) has the theory, [PROOF.md](PROOF.md) the roadmap of the proof and [proof/](proof/) its parts.

## Results

| Result | Value | Status | Where |
|---|---|---|---|
| Conjecture 1 | the selection rule at D = ∞; its amplitude expansion gives Δ∞ = 1.64387 ± 0.00006 (an estimator range) | conjecture; the value numerical evidence | [The inner problem](LARGE_D.md#the-inner-problem-at-large-x) |
| Theorems A(M = 1), A(M = 3), A(M = 5), A(M = 7) | with M harmonics kept, the selection condition has exactly one zero in its box, and it is simple | certified | [PROOF.md](PROOF.md) |
| Theorem B(1) | with one harmonic, exactly one solution for n = D − 2 ≥ e<sup>62.5</sup> | certified | [The argument](#the-argument) |

What each error bar is, and what limits each result:

| Result | Error bar and limits |
|---|---|
| Conjecture 1 | an estimator range over nine orders, tested on planted functions |
| Theorem A(M = 5) | assumes Braaksma's theorem; its zero lies in the rigorous enclosure ω/ω∞ ∈ [0.99922840320656, 0.99922840320657] |
| Theorem A(M = 7) | assumes Braaksma's theorem; its zero lies in the rigorous enclosure ω/ω∞ ∈ [1.00002556319903, 1.00002556319904] ([notes/P6_scope.md](notes/P6_scope.md#87-step-2-what-the-full-c-run-at-m--7-needs)) |
| Theorem B(1) | assumes Braaksma's theorem; rigorous enclosures ([proof/B_chain.md](proof/B_chain.md)) |

## The argument

- The 1/D expansion never fixes the period (Propositions 1–4, proved). The period is selected by effects smaller than
  every power of 1/D ([LARGE_D.md](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see)).
- The selection rule (Conjecture 1): Δ∞ is set by the zero of the inner Stokes multiplier. Its amplitude expansion gives
  Δ∞ = 1.64387 ± 0.00006, an estimator range over nine orders tested on planted functions, and selects ω within
  5×10⁻⁵ of ω∞ at twenty-two orders without truncation (conjecture; the value numerical evidence;
  [The inner problem at large x](LARGE_D.md#the-inner-problem-at-large-x)).
- The expansion diverges, factorially, dominated by ever-higher harmonics, at a rate set by the amplitude and ω.
  That is the setting of exponential asymptotics, where Borel-type remainders carry the selection
  ([notes/INNER_STOKES.md](notes/INNER_STOKES.md), the last section).
- The weak directions look like the selection, measured. The Jacobian's near-null directions are F's high harmonics,
  and their singular values fall like n^(−1.6k) in the harmonic k
  ([notes/BEYOND_LIGHT_CONE.md](notes/BEYOND_LIGHT_CONE.md)).
- F's singularities recede to a finite distance, so F∞ is likely not entire.
- The nonlinear late orders are dominated by something else than the light-cone fast mode, namely an x-independent
  Borel singularity per harmonic that moves toward 0 as the harmonic grows ([proof/B3_borel.md](proof/B3_borel.md) §5).
- The selection theorem for a truncated model (layer B). For M harmonics the theorem is reduced to lemmas
  ([proof/C_selection.md](proof/C_selection.md)). **The one-harmonic selection theorem B(1) is certified, assuming
  Braaksma's theorem:** for every n ≥ e<sup>62.5</sup>, exactly one parameter p_n = (A_n, ω_n/ω∞) in Theorem A's box
  gives a centre-regular solution, in the light-cone gauge, that is analytic across the light cone, and |p_n − p*| ≤
  e<sup>41.12</sup>/n ([proof/B_chain.md](proof/B_chain.md) §§15 to 17, [proof/B1_ustar.md](proof/B1_ustar.md)). Two
  independent reviews ([proof/P2_review.md](proof/P2_review.md), [proof/P2b_review.md](proof/P2b_review.md)) find that
  the first chain, for n ≥ e<sup>89.75</sup>, stands as stated. A third
  ([notes/B_chain_review16.md](notes/B_chain_review16.md)) confirms the step to e<sup>84.60</sup>. The later steps move
  the point where the inner and outer solutions are joined. Independent programs repeat their closing steps and the new
  growth bound ([proof/B1_path_review.md](proof/B1_path_review.md),
  [proof/B1_ustar_review.md](proof/B1_ustar_review.md), [proof/B1_ustar_M_second.md](proof/B1_ustar_M_second.md)). The
  threshold is far beyond any D a solver reaches, so the theorem does not yet identify the computed branch
  ([notes/PROOF_QUEUE.md](notes/PROOF_QUEUE.md), P7). The canonical status, link by link, is C_selection.md §13.
- Theorems A(M = 1, 3, 5, 7) are certified, assuming Braaksma's theorem
  ([What is proved, and how](#what-is-proved-and-how), [PROOF.md](PROOF.md)).

## What is proved, and how

Every formal result on the selection rule, with its status in the words of [AGENTS.md](AGENTS.md). The second table says
how each is established, what it assumes and who has checked it. Propositions 1 and 5 are in the
[README's tables](README.md#what-is-proved-and-how).

| Result | What it says | Status | Where |
|---|---|---|---|
| Proposition 2 | the leading-order problem, without gravity, is solved by a hypergeometric function, and its light-cone coefficient C(n, s) is explicit and non-zero | proved | [Proposition 2](LARGE_D.md#proposition-2-the-leading-order-problem-solved-exactly) |
| Proposition 3 | with gravity, the fast WKB mode is carried inside the light cone by an invertible map | proved; checked symbolically | [Proposition 3](LARGE_D.md#proposition-3-what-gravity-does-to-the-non-analytic-piece) |
| Proposition 4 | the late orders of the leading-order series carry the light-cone coefficient as a Stokes multiplier, for about 0.0657 < x < 0.9978 | proved | [Proposition 4](LARGE_D.md#proposition-4-late-orders-of-the-leading-order-series) |
| Inner linear constant | the inner Weber Stokes constant equals the outer one | proved; checked numerically to 6×10⁻²⁷ | [PROOF.md](PROOF.md) 2 |
| Conjecture 1 | the selection rule: Δ∞ is set by the zero of the inner Stokes multiplier | conjecture; its value numerical evidence | [The inner problem at large x](LARGE_D.md#the-inner-problem-at-large-x) |
| Lemmas A.1, A.2, A.4 | the three computer-assisted steps of Theorem A: the start-value lemma, a start from the formal series with its derivatives in the parameters (A.1), the validated integration to the matching radius (A.2) and the Krawczyk test (A.4) | certified (M = 1, 3, 5, 7) | [PROOF.md](PROOF.md) 4, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 2 |
| Lemma A.3 | a bound on how much the omitted harmonics \|ν\| > M move the zero, which Theorem A(∞) needs | open | [PROOF.md](PROOF.md) 4, [proof/B_tail.md](proof/B_tail.md) |
| Lemmas S, 6b₀ | start values on a domain that reaches the real axis; y⁺ analytic near ξ = 0 | certified (M = 1, 3, 5, 7) | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 3 |
| Lemma 6a | one component of the jump vanishing forces the whole jump to vanish | certified (M = 1, 3, 5, 7) | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 4 |
| Lemma 6b₁ | y⁺ is analytic on the annular sector, so the continuation is the Borel sum | certified (M = 1: 178 discs; M = 3; M = 5: 366 discs; M = 7: 592 discs) | [proof/A_certify.md](proof/A_certify.md) 12, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 5 |
| Theorem A(M = 1) | the one-harmonic selection condition has exactly one zero in the box, and it is simple | certified | [proof/A_certify.md](proof/A_certify.md) |
| Theorem A(M = 3) | the same with three harmonics | certified | [proof/A_M.md](proof/A_M.md) |
| Theorem A(M = 5) | the same with five harmonics | certified | [proof/A_M2.md](proof/A_M2.md) |
| Theorem A(M = 7) | the same with seven harmonics | certified | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 6.2 |
| Lemma B.3 | inner–outer matching: the outer late-order constant equals the inner Stokes multiplier | proved in the linear case (Proposition 4 with the Weber constant); the nonlinear matching is open | [PROOF.md](PROOF.md) 5 |
| Lemma B2 | the outer system's fast eigenvalues, with no turning points on the real axis | checked symbolically | [PROOF.md](PROOF.md) 5 |
| Lemmas L, B5(2), P, LC, J; B7 | the links of Theorem B(1) | certified (python-flint) | [proof/B_chain.md](proof/B_chain.md) |
| Theorem B(1) | for n ≥ e<sup>62.5</sup>, exactly one parameter in Theorem A's box gives a solution analytic at the light cone, within e<sup>41.12</sup>/n of Theorem A's zero | certified | [proof/B_chain.md](proof/B_chain.md) 15 to 17, [proof/B1_ustar.md](proof/B1_ustar.md) |
| Theorem B(M), Corollary C | the selection theorem for M harmonics, and Δ∞ from it | open | [PROOF.md](PROOF.md) 5–7 |

How each was established and checked (the two open results are left out):

| Result | How, and what it assumes | Reviews |
|---|---|---|
| Proposition 2 | exact solution | — |
| Proposition 3 | characteristics of a first-order transport equation. Code: [`largeD_transport_sympy.py`](solver/largeD_transport_sympy.py) | — |
| Proposition 4 | Euler integral, Watson's lemma, Darboux | — |
| Inner linear constant | the duplication formula; Borel–Darboux | — |
| Conjecture 1 | the amplitude expansion of the D = ∞ inner problem | — |
| Lemmas A.1, A.2, A.4 | contraction in a weighted ball; Lohner-type integration in ball arithmetic; interval Newton. Code: [`fixed_point.py`](solver/proof/fixed_point.py), [`fixed_point_M.py`](solver/proof/fixed_point_M.py), [`validated_int.py`](solver/proof/validated_int.py), [`krawczyk.py`](solver/proof/krawczyk.py) | as Theorem A(M) below |
| Lemmas S, 6b₀ | majorants in ball arithmetic | M = 3 majorant code not yet reviewed |
| Lemma 6a | contraction for y⁺ − y⁻ | M = 3: proof/A_M_review.md; M = 5: #184 after #39; M = 7: proof/A7_review.md |
| Lemma 6b₁ | validated Taylor discs | M = 5: #39 disc by disc, CAPD flows (#189, #208); M = 1: a re-implementation of the covering not yet done; M = 3: not yet reviewed; M = 7: proof/A7_review.md, CAPD flows |
| Theorem A(M = 1) | Lohner integration ([`validated_int.py`](solver/proof/validated_int.py)), Krawczyk test ([`krawczyk.py`](solver/proof/krawczyk.py)), lemmas above. Assumes Braaksma's summability theorem | proof/A_review.md; CAPD re-implementation |
| Theorem A(M = 3) | point certificate, lemmas above, the start-value lemma proved in each run. Assumes Braaksma's theorem | proof/A_M_review.md (point certificate, H1–H3, lemma 6a); a second implementation of the start-value lemma reproduces its start data (proof/A_lemmas_M.md §2.5) |
| Theorem A(M = 5) | second-order chart with C² enclosures, the start-value lemma proved in each run. Assumes Braaksma's theorem | proof/A_M2_review.md; CAPD (#189, #208); the start-value lemma's code reviewed at M = 3 (proof/A_M_review.md §4), and a second implementation reproduces its start data and lemma 6b₁(5)'s (proof/A_lemmas_M.md §2.5) |
| Theorem A(M = 7) | second-order chart with C² enclosures, the start-value lemma proved in each run. Assumes Braaksma's theorem | proof/A7_review.md; the point certificate's code (#360, [`review_360`](solver/proof/review_360/)); CAPD repeats the covering's flows and proves the zero again on a smaller box (proof/A_lemmas_M.md §6.2); lemma 6a(7)'s flow has no second integrator |
| Lemma B.3 | Euler integral, Watson's lemma; Baldomá–Fontich–Guardia–Seara for the nonlinear case | — |
| Lemma B2 | sympy. Code: [`fast_eigenvalues.py`](solver/proof/fast_eigenvalues.py) | — |
| Lemmas L, B5(2), P, LC, J; B7 | contractions and a Krawczyk test | B7, LC, J re-implemented by two reviews |
| Theorem B(1) | the lemmas above. Assumes Braaksma's theorem | proof/P2_review.md, proof/P2b_review.md |

In Lean 4 ([proof/FORMAL.md](proof/FORMAL.md) §3): Lemma B2 and the identities and bounds of the selection argument's
matching steps (rows 11–16 and 19–21 there), and the last (Krawczyk) step of Theorems A(M = 1, 3, 5) given their stored
enclosures. Not proved there: Theorem A's start values and validated integration, the M = 3 zero count, and parts of
rows 15 and 16.

## What is open

- The proof status. The selection rule is a conjecture with hypotheses H1–H2 and gaps (a)–(c). The one-harmonic
  theorem B(1) is certified assuming Braaksma's theorem, with a threshold far beyond any computed D (above), so it does
  not yet identify the computed branch ([PROOF.md](PROOF.md), [notes/PROOF_QUEUE.md](notes/PROOF_QUEUE.md)).
- The D = ∞ selection rule itself. Without gravity the multiplier is C(n,s) (Proposition 2), asymptotically a
  $`{}_2F_0`$ Stokes constant (the inner problem), and propagation inside the light cone cannot change whether it
  vanishes (Proposition 3). With gravity, their vanishing with three to nine harmonics, and without truncation, selects
  ω ever closer to ω∞, with the measured shape ([LARGE_D.md](LARGE_D.md#the-inner-problem-at-large-x)). With nine
  harmonics ω/ω∞ = 0.99999944 ([notes/P6_scope.md](notes/P6_scope.md)); without truncation, at twenty-two orders, it is
  within 5×10⁻⁵ of 1. What remains:
  - to converge these further (eleven harmonics; the amplitude series beyond its twenty-two computed orders across ω);
  - to see whether the harmonic-1 condition lands exactly on ω∞;
  - to prove the working hypothesis that this is the selection rule.

  That would be an equation for ω∞ and F∞ alone, from which Δ∞ would follow to any precision.
