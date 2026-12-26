# choptuik-large-d

Critical collapse in D dimensions: the echo period and critical exponent, from numerics toward first principles.

**Papers** (PDF drafts, not reviewed outside this project):

- [*Critical collapse from three to infinite dimensions*](paper/physics/dss_physics.pdf) (physics): the computed Δ(D)
  and γ(D), the further echoing solutions, and why one form of the equations fails at large D.
- [*The echoing critical solution in every dimension D ≥ 200*](paper/math/dss_math.pdf) (mathematics): the
  computer-assisted proof, the one growing mode, and a second solution at D = ∞.
- [*Infinitely many smooth self-similar solutions of the Einstein–scalar equations in every dimension
  D ≥ 4*](paper/echofree/echofree.pdf) (mathematics): the solutions without an echo, also at every real D > 3.

A collapsing scalar field tuned to the threshold of black-hole formation approaches Choptuik's critical solution, which
repeats itself on ever smaller scales. Each echo is a copy of the last, shrunk by a factor e^Δ, and just above the
threshold the black hole's size scales like (p − p*)^γ in the tuning parameter p. This repository computes the echo
period Δ and the critical exponent γ as functions of the spacetime dimension D, Δ from D = 3.0000056 to 10⁵. It asks
whether Δ tends to zero or to a finite limit as D → ∞, finds Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ if Δ is analytic in 1/D (an
estimator range, not a bound), explains why γ → 1/2, and works toward deriving and proving Δ∞ from the equations at D =
∞ alone.

`./reproduce.sh` reruns the headline numbers ([REPRODUCE.md](REPRODUCE.md)). [FINDINGS.md](FINDINGS.md) lists every
finding in one line. The companion files:

- [METHODS.md](METHODS.md): the solvers, how the points are computed, the kinds of rows in the data and the solver's
  checks.
- [LARGE_D.md](LARGE_D.md): the large-D theory: the 1/D expansion, Propositions 1–5, the inner problem and other matter
  at large D.
- [GAMMA.md](GAMMA.md): why γ∞ = 1/2.
- [PROOF.md](PROOF.md): the roadmap for proving the selection rule (Conjecture 1), with its parts in [proof/](proof/).
- [REPRODUCE.md](REPRODUCE.md), [SOFTWARE.md](SOFTWARE.md), [SETUP.md](SETUP.md): reproduction, the Rust kernel, the raw
  data and the setup.
- [AGENTS.md](AGENTS.md): conventions for the AI sessions that run computations here.

## Main results

Status words as in [AGENTS.md](AGENTS.md): *proved* (by hand), *checked symbolically* (sympy), *certified*
(computer-assisted, the trusted code named), *conditional* (the hypothesis named), *conjecture*, *numerical evidence*.
Each ± says what kind of bar it is, and the second table gives the details.

| Result | Value | Status | Where |
|---|---|---|---|
| Δ(D) computed | 1199 double-double points, D = 8.25–67.77; 195 full solves, D = 74–10⁵ | numerical evidence | [Values](#values) |
| Δ(D) at low D | points below D = 4 to 3.044, to 3.0088 in a tilted chart, and to 3.00001 in Reiterer and Trubowitz's variables | numerical evidence | [Below D = 4](#below-d--4-and-the-limit-d--3) |
| γ(D) computed | 67 values at D 8.25–61, 21 at D 250–32,000 | numerical evidence | [Values](#values) |
| Formula, D ≥ 4 | a rational function of 1/(D − 2), 11 constants for Δ and 9 for γ | numerical evidence (a fit) | [The formula](#the-formula) |
| Series, all computed D | 57 Chebyshev coefficients for Δ, D = 3.02–5×10⁴ | numerical evidence (a fit) | [The formula](#the-formula) |
| Limit of Δ, full solves | Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, from 20 full solves, D = 250–8000 (a scaled spread of fits) | conditional on Δ analytic in 1/D | [The limit D → ∞](#the-limit-d--) |
| Limit of Δ, D ≤ 67.77 | Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ (a spread of fits) | conditional on Δ analytic in 1/D | [The limit D → ∞](#the-limit-d--) |
| Limit of γ | γ∞ = 1/2 to about 3×10⁻²⁴ | numerical evidence | [GAMMA.md](GAMMA.md) |
| The 1/D expansion | fixes no period (Propositions 1–4) | proved | [Large D](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see) |
| Conjecture 1 | the selection rule at D = ∞; its amplitude expansion gives Δ∞ = 1.64387 ± 0.00006 (an estimator range) | conjecture; the value numerical evidence | [The inner problem](LARGE_D.md#the-inner-problem-at-large-x) |
| Theorems A(M = 1), A(M = 3), A(M = 5), A(M = 7) | with M harmonics kept, the selection condition has exactly one zero in its box, and it is simple | certified | [PROOF.md](PROOF.md) |
| Theorem B(1) | with one harmonic, exactly one solution for n = D − 2 ≥ e<sup>62.5</sup> | certified | [The selection at D = ∞](#the-selection-at-d---and-its-proofs) |
| Proofs in Lean 4 | 99 of the 105 formal results | proved in Lean | [In Lean](#what-is-proved-and-how) |
| Δ near D = 4 | agrees with the published values at D = 4; largest at D = 3.755725 | numerical evidence | [Published work](#relation-to-published-work) |
| Other echoing solutions | seven more at finite D; solutions 2 to 6 for every D from 46 up | numerical evidence | [More than one solution](#more-than-one-solution) |
| The limit D → 3 | Δ has a minimum near D = 3.0011 and rises below it; whether it has a limit at D = 3 | the minimum numerical evidence; the limit open | [Below D = 4](#below-d--4-and-the-limit-d--3) |
| The echo's shape | a single harmonic from D ≈ 45 up, a pulse near D = 3 | numerical evidence | [The echo](#the-echo) |

What each error bar is, and what limits each result:

| Result | Error bar and limits |
|---|---|
| Δ(D) computed | the size of the resolution and freezing checks near each D; for the full solves an error sum, a first-order estimate up to the released harmonics and an extrapolated tail past them |
| Δ(D) at low D | below D = 8.25, the change from the next resolution, per point |
| Formula, D ≥ 4 | an empirical fit; the bar is its misfit on points it never saw |
| Series, all computed D | an empirical fit in a variable of the plane cut along [−16.2, 3]; the bar is its leave-one-out misses, and it failed its registered error-bar test |
| Limit of Δ, full solves | the spread of up to 12 candidate fits times a factor of 2.7 calibrated on planted truths; an estimator, not a bound |
| Limit of Δ, D ≤ 67.77 | the spread of 48 fit choices, corrected by a planted-truth test; an estimator range, not a bound |
| Limit of γ | a spread of fits; [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact) explains the value, given Conjecture 1 and one unstable mode |
| Conjecture 1 | an estimator range over nine orders, tested on planted functions |
| Theorem A(M = 5) | assumes Braaksma's theorem; its zero lies in the rigorous enclosure ω/ω∞ ∈ [0.99922840320656, 0.99922840320657] |
| Theorem A(M = 7) | assumes Braaksma's theorem; its zero lies in the rigorous enclosure ω/ω∞ ∈ [1.00002556319903, 1.00002556319904] ([notes/P6_scope.md](notes/P6_scope.md#87-step-2-what-the-full-c-run-at-m--7-needs)) |
| Theorem B(1) | assumes Braaksma's theorem; rigorous enclosures ([proof/B_chain.md](proof/B_chain.md)) |
| Δ near D = 4 | the published uncertainty at D = 4; a spread of fits for the maximum |
| The limit D → 3 | no law we tried follows the points down to D = 3.0000056 ([notes/LOW_D_LIMIT.md](notes/LOW_D_LIMIT.md)); a turn below that is not excluded |
| The echo's shape | the single harmonic holds 99.2–99.4% of the power |

### What is proved, and how

Every formal result, with its status in the words above. The second table says how each is established, what it assumes
and who has checked it. [PROOF.md](PROOF.md) and the notes in [proof/](proof/) are the full account.

| Result | What it says | Status | Where |
|---|---|---|---|
| Proposition 1 | the 1/n expansion of the self-similar equations can be carried to all orders for any profile F and any ω, so no order fixes the period | proved; checked symbolically | [Proposition 1](LARGE_D.md#proposition-1-the-1n-expansion-never-fixes-the-period) |
| Proposition 2 | the leading-order problem, without gravity, is solved by a hypergeometric function, and its light-cone coefficient C(n, s) is explicit and non-zero | proved | [Proposition 2](LARGE_D.md#proposition-2-the-leading-order-problem-solved-exactly) |
| Proposition 3 | with gravity, the fast WKB mode is carried inside the light cone by an invertible map | proved; checked symbolically | [Proposition 3](LARGE_D.md#proposition-3-what-gravity-does-to-the-non-analytic-piece) |
| Proposition 4 | the late orders of the leading-order series carry the light-cone coefficient as a Stokes multiplier, for about 0.0657 < x < 0.9978 | proved | [Proposition 4](LARGE_D.md#proposition-4-late-orders-of-the-leading-order-series) |
| Inner linear constant | the inner Weber Stokes constant equals the outer one | proved; checked numerically to 6×10⁻²⁷ | [PROOF.md](PROOF.md) 2 |
| Exact inner modes | the inner growth rates λ = 0 (θ shift) and λ = 1 (time shift) are exact | proved | [PROOF.md](PROOF.md) 2 |
| Proposition 5 | the inner problem is an autonomous nonlinear heat equation in s = r²/(2n), and its r² shift is an exact λ = 2 mode | proved; checked symbolically | [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
| γ∞ = 1/2 | the critical exponent's limit | conditional on Conjecture 1 and one unstable mode | [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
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
| Proposition 1 | parity induction on the formal series. Code: [`largeD_expand.py`](solver/largeD_expand.py), [`largeD_formal_check.py`](solver/largeD_formal_check.py) | — |
| Proposition 2 | exact solution | — |
| Proposition 3 | characteristics of a first-order transport equation. Code: [`largeD_transport_sympy.py`](solver/largeD_transport_sympy.py) | — |
| Proposition 4 | Euler integral, Watson's lemma, Darboux | — |
| Inner linear constant | the duplication formula; Borel–Darboux | — |
| Exact inner modes | symmetries | — |
| Proposition 5 | symmetry, explicit series, Borel sums that commute with the generator. Code: [`heat_form.py`](solver/inner_pert/heat_form.py), [`expand_pert.py`](solver/inner_pert/expand_pert.py), [`rw_map.py`](solver/inner_pert/rw_map.py) | — |
| γ∞ = 1/2 | Proposition 5. Assumes Conjecture 1; uniqueness of the unstable mode | — |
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

In Lean: 99 of the 105 results that [proof/FORMAL.md](proof/FORMAL.md) §3 lists are also proved in Lean 4 with
Mathlib ([lean/](lean/)), using only Lean's three standard axioms. Each row there names what its proof takes as given.
They include Propositions 1–4, Proposition 5's heat form and λ = 2 mode, Lemma B2 and the identities and bounds of the
selection argument's matching steps (rows 11–16 and 19–21 there), and the last (Krawczyk) step of Theorems
A(M = 1, 3, 5) given their stored enclosures. Not proved there: Theorem A's start values and validated integration,
the M = 3 zero count, and parts of rows 15, 16, 26 and 81. One theorem can be read with nothing but Mathlib:
[`MainEchoFree.lean`](lean/DSS/MainEchoFree.lean), on echo-free solutions for 3 < D < 6.

---

## Results

Each result gives its number, the kind of its error bar, its status in the words above, and where the detail is.

![Echo period Δ(D) and critical exponent γ(D) with one rational formula for all D ≥ 4, and the double-double points from D = 3.045 to 73.3](solver/delta.svg)

The echo period Δ(D) and the critical exponent γ(D) at every computed D, with the rational formula as dashed curves.
What the symbols and the shading are: [METHODS.md](METHODS.md#the-points-of-the-first-figure). Regenerate with
`cd solver/data && python3 ../plot_delta.py --raw ../../../choptuik-large-d-raw`.

### Values

| D | Δ | γ |
|---|---|---|
| 4 | 3.445452402 | 0.37396072 |
| 5 | 3.2217019446 | 0.413126936 |
| 6 | 3.009483220493 | 0.430079481 |
| 7 | 2.84275320647 | 0.439991242 |
| 8 | 2.71179005444440 | 0.446716389 |
| 10 | 2.521078919562 | 0.4555879375 |
| 12 | 2.389188553641 | 0.4614055891 |
| 15 | 2.253098407194 | 0.4673655689 |
| 20 | 2.112080154580 | 0.4737106 |
| 30 | 1.964957899258 | 0.48079268 |
| 40 | 1.888568197910 | 0.484776464 |
| 50 | 1.841659503007 | 0.487364941 |
| 60 | 1.809889459975 | 0.4891910657 |
| 70 | 1.78693476494 | 0.490552 |
| 100 | 1.7450264844 | 0.493134 |
| 1000 | 1.654240854146 | 0.499250 |
| ∞ | 1.6438937454 ± 0.0000000030 | 1/2 (free fits: to about 3×10⁻²⁴) |
| ∞, full solves | 1.643893745125357513722869 ± 5.9×10⁻²⁴ | |

Every value of Δ we computed, from D = 3.04315 to 10⁵, is in [`hp/data/delta_all.csv`](hp/data/delta_all.csv), one
row per D. Each row has Δ in up to four parts (their sum is the value), the kind of computation, an error estimate and
what that estimate is, a published value at that D where one exists (with our Δ minus it), and the source run and state
in the [raw data](REPRODUCE.md#raw-data). The tilted-chart rows below D = 3.04315 are in
[`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv). Every published value, including Ecker, Ecker and
Grumiller's table to D = 200[^23], is compared with ours in
[`hp/data/delta_published_compare.csv`](hp/data/delta_published_compare.csv). The published values for the other matter
models ([other matter](LARGE_D.md#other-matter-at-large-d)) are in
[`matter/published_values.csv`](matter/published_values.csv), each with a link to its paper, and are compared with ours
in [`matter/published_compare.csv`](matter/published_compare.csv).

Where the values in the table come from, and what their errors are:

- Δ for D = 10–60 is double-double, interpolated to 10⁻¹⁴ from that file's double-double rows where D is not itself
  a computed point.
- Δ and γ for D = 5–8 are double-double, from the run T79 (M = 48, 22 points from D = 8.25 down to 4 in steps of
  0.25, records `hp/data/lowD_dd_t79.jsonl` and `hp/data/lowD_gamma_t79.jsonl`). The
  change from M = 48 to 64 is 8.7×10⁻¹² at D = 5, 3×10⁻¹⁴ at 6 and 10⁻²⁰ at 8. The values at D = 5–7 are now
  M = 96 values, 5.2×10⁻¹⁴ or less from M = 64's. γ is quoted to 10⁻⁹, its M = 48 value.
- D = 4 is from the low-D double-double runs (M = 192, [notes/LOW_D.md](notes/LOW_D.md)).
- γ for D = 10–60 is double-double, a computed point at D = 10, 12 and 15 and interpolated elsewhere, given to the
  digits the interpolation supports.
- γ(70), γ(100) and γ(1000) extrapolate the double-double λ = 1/γ with λ∞ = 2 fixed, to within 1.3×10⁻⁶ over fit
  choices (`cd hp && python3 values_table.py`).
- Δ(70) and Δ(100) are extrapolations that every model fitting the double-double points agrees on, to 10⁻¹¹ and
  2×10⁻⁸, the half-integer series included.
- Δ(1000) is a full solve (kind direct). γ(1000) and D = ∞ assume analyticity in 1/D. The half-integer
  series differ there by 3×10⁻⁶ and more. The second ∞ row is the full solves' limit
  ([The limit D → ∞](#the-limit-d--)).
- Δ for D = 250–400 is the 1/n series fitted to the rows up to D = 245.64 (track C, `hp/track_c.py real`): 1.684955205947
  ± 8.70×10⁻¹¹ at D = 250, 1.678171015413 ± 1.45×10⁻¹⁰ at 300 and 1.669658064102 ± 2.86×10⁻¹⁰ at 400. Its limit,
  1.6438937452 ± 2.66×10⁻⁹, lies inside the Δ∞ above. Each bar is a spread over fit choices, calibrated on planted
  functions. It is not a bound, and it is conditional on Δ being analytic in 1/n below D = 245, up to exponentially
  small terms ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "Track C"). The full solves at D = 250, 300 and 400 lie
  inside these bars, and the full solves' Δ∞ inside the limit's.

How each kind of row in `delta_all.csv` is computed, and what its error column means, is in
[METHODS.md](METHODS.md#the-kinds-of-rows-in-hpdatadelta_allcsv).

### The formula

One rational function of 1/(D − 2) fits Δ and γ at every D ≥ 4 (numerical evidence; an empirical fit, not a law):

```math
\Delta(D) = \frac{a_0 + a_1 \varepsilon + a_2 \varepsilon^2 + \cdots + a_8 \varepsilon^8}{1 + b_1 \varepsilon + b_2 \varepsilon^2},
\qquad
\gamma(D) = \frac{\tfrac{1}{2} + e_1 \varepsilon + e_2 \varepsilon^2 + \cdots + e_7 \varepsilon^7}{1 + f_1 \varepsilon + f_2 \varepsilon^2},
\qquad
\varepsilon = \frac{1}{n} = \frac{1}{D-2},
```

- Its constants: eleven for Δ and nine for γ, in `solver/data/formula_coefficients.json`, which every script here
  evaluates (`solver/formula_all.py`). They are fitted on every computed point 4 ≤ D ≤ 30.2.
- Its error: it reproduces each fitted point within that point's precision, and the double-double points from D = 30.2
  to 67.77, which it never saw, within 5.8×10⁻⁸ in Δ. That misfit on unseen points is the formula's bar.
- At D = 4 it gives Δ = 3.4454524 and γ = 0.3739610. As D → ∞, Δ ≈ 1.6439 + 10.37/n and γ ≈ 1/2 − 0.758/n, with
  n = D − 2.
- The coefficient table, the misfit by range, the fit's valley and the scatter of the computed γ above D ≈ 36 are in
  [notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md#the-rational-formula-coefficients-fit-and-accuracy), with the
  formula's shorter forms by range and the earlier power series.

One Chebyshev series fits Δ at every computed D, from D = 3.031 to 5×10⁴ (numerical evidence; an empirical fit). It is a
series in a variable ζ that maps the plane cut along [−16.2, 3] onto a disc, and equivalently a Cauchy integral over
that cut:

```math
\Delta(D) \;=\; \sum_{k=0}^{56} c_k\,T_k(2\zeta - 1) \;=\; \Delta_\infty + \frac{1}{\pi}\int_{-16.2}^{3}\frac{\rho(D')\,dD'}{D' - D}
```

```math
\zeta = u - \sqrt{u^2 - 1}, \qquad u = \frac{D + 6.6}{9.6}, \qquad \rho(D') = \mathrm{Im}\,\Delta(D' + i0)
```

- Its 57 coefficients are in
  [`hp/data/formula_cut_refit_ns-18.2_K56_allrows.json`](hp/data/formula_cut_refit_ns-18.2_K56_allrows.json)
  (`hp/formula_cut_refit.py`, #1206). It fits all 1411 points within 1.15 times their errors and gives
  Δ∞ = 1.6438937451253575137.
- Its error: with each of the 118 full solves from D = 74 to 215 left out in turn, it predicts that solve within
  1.5×10⁻²³. Take those leave-one-out misses as its error. The gap between its 49- and 57-term fits understates them,
  so it failed its registered error-bar test.
- It does not fix Δ(3): the two fits give 1.47 and 1.99 there. Below D = 3.02 it lies 3.2×10⁻⁵ to 8.9×10⁻⁵ below the
  solves.
- Details: [notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md#the-57-term-fit-on-the-cut-162-3-1206).

### The limit D → ∞
<a id="is-the-period-analytic-in-1d"></a>

If Δ is analytic in 1/D at D = ∞, the double-double points to D = 67.77 give

```math
\Delta_\infty = 1.6438937454 \pm 0.0000000030,
\qquad
\omega_\infty = \frac{2\pi}{\Delta_\infty} = 3.822135904 \pm 0.000000007,
\qquad
\gamma_\infty = \frac{1}{2}
\qquad
\text{(estimator ranges, not bounds)} .
```

and the full solves of the whole system from D = 250 to 8000 give

```math
\Delta_\infty = 1.643893745125357513722869 \pm 5.9\times10^{-24} \qquad \text{(an estimator, not a bound)} .
```

- From the double-double points: Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ is the centre of the limits of 48 fit choices, less the
  offset that a planted-truth test measured. The bar is an estimator range, not a bound (numerical evidence,
  conditional on Δ analytic in 1/D). The fits, the planted test and the bar's limits are in
  [notes/DINF_FITS.md](notes/DINF_FITS.md#is-the-period-analytic-in-1d).
- From the full solves: [`hp/ladder_fit.py`](hp/ladder_fit.py) fits the 20 solves from D = 250 to 8000 by a rule fixed
  on planted truths before any real point was fitted. Set against the double-double value and its bar of 3.0×10⁻⁹,
  under the same assumption they give Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, inside that bar. Its own bar is
  the candidates' spread times a factor of 2.7 calibrated on planted truths, an estimator and not a bound. The solves
  at D = 10⁴ and 2×10⁴, made after the fit, differ from its prediction by +0.44 and −0.35 times their spread
  ([notes/DINF_FITS.md](notes/DINF_FITS.md#is-the-period-analytic-in-1d),
  [`hp/data/ladder_fit_real.json`](hp/data/ladder_fit_real.json)).
- Analyticity in 1/D is numerical evidence, not proven. Fitted on D ≤ 45, the 1/D series predicts the points up to
  D = 60.1 to 6×10⁻¹³, and series in half-integer powers miss by 20 to 250 times more. One added non-analytic term
  changes neither the prediction nor the limit. A proof needs the D → ∞ equations, since the period is selected by an
  effect smaller than every power of 1/D ([Large D](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see)).
- Δ → 0, as conjectured[^8], is excluded as a power law: fitted on 10 ≤ D ≤ 45, a power-law approach to 0 misses the
  points up to D = 61 by 6×10⁻⁸ or more, against 7×10⁻¹³ for the analytic series. A logarithmic approach is disfavoured
  but not excluded by D ≤ 61 (numerical evidence; [LARGE_D.md](LARGE_D.md#relation-to-ecker-ecker--grumiller)).

### The critical exponent and γ∞ = 1/2

- γ is computed in double-double at 67 points, D = 8.25–61, as the root of the determinant of the exact growth-mode
  matrix M(λ), λ = 1/γ (`hp/gamma_dd.py`). The values are good to about 10⁻¹² for D = 16–58, the change from M = 32 to
  48 points in τ (numerical evidence).
- γ is also computed from the large-D solutions at 21 points, D = 250–32,000 (`hp/data/gamma_form_s.csv`). There
  λ = 2 + 3.0324521676/n − 34.381300/n² + … , n = D − 2.
- γ∞ = 1/2 to about 3×10⁻²⁴, a spread over fit choices and not a bound (numerical evidence). It assumes that λ is a
  series in 1/n. A logarithm or a half-integer power large enough to move the limit further would have shown in the fits
  ([GAMMA.md](GAMMA.md)).
- The rational γ formula is within 1.2×10⁻⁹ of the double-double points for D ≤ 30 and off by 1.0×10⁻⁷ at D = 61,
  where it extrapolates.
- Why: in the D = ∞ inner problem the r²-shift of its heat equation is an exact λ = 2 mode
  ([Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact), proved). γ∞ = 1/2 follows from it
  given Conjecture 1 and one unstable mode (conditional). The 1/n coefficient 3.0324 is reproduced to 0.3% by the
  five-harmonic O(1/n) inner problem. The data, the fits and the argument are in [GAMMA.md](GAMMA.md).

![Why the critical exponent tends to 1/2: lambda = 1/gamma against 1/(D-2) for 67 double-double points with the fit carried to lambda = 2 at D = infinity, and free fits of lambda_inf - 2 falling with the number of powers](solver/gamma.svg)

Why γ∞ = 1/2 (`solver/plot_gamma.py`). Left: λ = 1/γ against 1/n for the 67 double-double points, with a fit that
fixes λ∞ = 2, carried to D = ∞, where λ = 2 is exact (the r²-shift symmetry of the inner heat equation,
[GAMMA.md](GAMMA.md)). The dashed line is the leading term 2 + 3.03/n. Right: with λ∞ left free, the fitted λ∞ − 2 falls
about 3.5-fold with each added power of 1/n, toward 0, for three fit ranges.

### Below D = 4 and the limit D → 3

Δ peaks at D ≈ 3.7557 (numerical evidence):

| source | D of the maximum | Δ there |
|---|---|---|
| double-double points at D = 3.70–3.80 (M = 80; `cd hp && python3 lowD_max.py`) | 3.755725 | 3.46677169 |
| the 47-mode f64 points | 3.75570 | 3.466774 |
| the rational formula, extended outside its range | 3.75558 | 3.466781 |

The double-double maximum's spread over the fits is 10⁻⁶ in D and 6×10⁻⁹ in Δ, and the M = 80 truncation is about 10⁻⁹.
It agrees with Ecker, Ecker, Grumiller & Jechtl 2026[^5] within their ±10⁻⁶. The f64 value is 2×10⁻⁶ high, the size of
those points' bias there. Every value below D = 4 is a row of [`hp/data/delta_all.csv`](hp/data/delta_all.csv), its
error the change from the next lower τ resolution, and the tilted-chart rows below D = 3.04315 are in
[`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv). The figure of all of them, the converged values and
the continuation toward D = 3 are in [notes/LOWD_FIGURES.md](notes/LOWD_FIGURES.md) and
[notes/LOW_D.md](notes/LOW_D.md).

A formula for 3 < D ≤ 4 (`hp/lowD_formula.py`). It is fitted to Ecker, Ecker, Grumiller & Jechtl's published values
for 3.046 ≤ D ≤ 4, which are not included here. They are read from a shallow clone of their repository beside the
checkout (0.5 GB): `git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ../ecc`, then
`python3 hp/lowD_formula.py ../ecc`. The variable that works is s = √(D − 3):

```math
\Delta \approx 1.752403 + 2.486429\,s + 8.257623\,s^2 - 29.245836\,s^3 + 44.944706\,s^4 - 45.106964\,s^5 + 30.660868\,s^6 - 12.653060\,s^7 + 2.349289\,s^8 ,
```

```math
\gamma \approx 0.081437 + 0.285158\,s + 0.634589\,s^2 - 1.439299\,s^3 + 1.261792\,s^4 - 0.547493\,s^5 + 0.097777\,s^6 .
```

- Fit: it fits those points to 8×10⁻⁶ (Δ) and 10⁻⁶ (γ).
- Held-out check: it matches our own double-double values at D = 3.15–4 (Δ; γ at 3.7–4), which the fit never saw,
  to 8×10⁻⁶ (Δ) and 10⁻⁷ (γ).
- Alternatives: on points held out of the fit, a polynomial in D, a form with ln(D − 3), or a single power of
  (D − 3) times a polynomial, with as many terms, misses by 10 to several hundred times more.
- What it is not: a law. It is an interpolation, and the value at D = 3 is not determined (Δ from 1.72 to 1.80 and
  γ from 0.07 to 0.44 as the degree changes). So it says nothing about Ecker et al.'s conjecture that Δ and γ go to 0 as
  D → 3.

![The limit D -> 3: our finite intercept against Ecker et al.'s power law, with their D = 3.05 value, Bland's cited D = 3.02 point and the T100 point, full range and the zoom below D = 3.0625](hp/lowD_limits.svg)

Lower D is solved in Reiterer and Trubowitz's variables[^10] (numerical evidence;
[`solver/rt/data/rt_values.csv`](solver/rt/data/rt_values.csv), [notes/LOW_D_LIMIT.md](notes/LOW_D_LIMIT.md)):

| D | Δ | our polynomial |
|---|---|---|
| 3.02 | 2.2033045 | 2.2021 |
| 3.01 | 2.0645944 | 2.0584 |
| 3.001 | 1.9174244 | 1.8384 |
| 3.0000097 | 2.1856968 | 1.7602 |
| 3.0000056 | 2.9658175 | 1.7583 |

Δ has a minimum, 1.917, near D = 3.0011 and rises below it, most steeply near Δ = 2.73
([notes/RT_LOW_END.md](notes/RT_LOW_END.md)). The polynomial misses these points. A power law that goes to 0 needs Δ to
turn down again below D = 3.0000056. Whether Δ has a limit at D = 3 is open.

![The first and second solution's Δ against D - 3 near D = 3, with the laws tried](solver/rt/rt_near3.svg)

The two readings of D → 3 from D > 3.02 (`hp/plot_lowD_limits.py`; their side from
`hp/data/published_lowD_limits.json`). Ecker et al. fit their own values to a power law, Δ ≈ 3.88 (D − 3)^0.15, with
0.15 read as a lower bound, and a scaling argument of theirs gives an exponent near 0.3. Both send Δ to 0 as D → 3⁺.[^5]
Our polynomial in √(D − 3) keeps a finite Δ(3). Where they part:

| D | our polynomial | their power law | exponent 0.3 |
|---|---|---|---|
| 3.04375 (the T105 leg, M = 384, Δ = 2.436459) | 2.4364 | 2.4265 | 2.3826 |
| 3.02 | 2.20 | 2.16 | 1.88 |
| 3.005 | 1.96 | 1.75 | 1.24 |

The tilted chart's point at 3.02 is Δ = 2.2033 (M = 320). It lies 0.046 (2.1%) above their power law
and 0.32 (17%) above the exponent 0.3. Bland's thesis (2007) has one evolution below the sonic closing: at D = 3.02,
Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042 (Table 4.4). It lies 0.12 below our Δ(3.02), 5.0 of his error bars, and
above the closing his values agree with ours within 1.7 of his error bars
([notes/LOW_D_BELOW.md](notes/LOW_D_BELOW.md)).

![The local exponent (D - 3) Delta'/Delta below D = 3.3: our points rise to 0.163 near D = 3.1 and fall to 0.072 at 3.0089, while a power law would hold it constant](hp/lowD_logslope.svg)

The local exponent already separates them (`hp/plot_lowD_logslope.py`, its table from `hp/lowD_logslope.py`). A
power law Δ = c (D − 3)^α holds the local exponent (D − 3)Δ′/Δ at α for every D. Ours is not constant:

- it rises to 0.163 near D = 3.1 and falls to 0.072 at D = 3.008859375. It lies below the 0.15 that Ecker et al. read as
  a lower bound at every point from D = 3.049 down;
- the √(D − 3) formula follows it to 6.8×10⁻³ and sends it to 0, as about 0.71 √(D − 3);
- a power-law limit of 0.15 or more needs it to turn back up. It does not: it keeps falling to D = 3.008859375, and the
  measured 0.1442 at D = 3.04275 and 0.1410 at 3.0394 are within 2×10⁻⁴ of the formula's 0.1443 and 0.1412. Below the
  minimum near D = 3.0011 it is negative.

### More than one solution

![Every echoing solution found so far: the echo period by dimension](hp/data/solutions_all_D.svg)

The equations have more than one echoing solution (*numerical evidence*). The first is Choptuik's critical solution, the
subject of the rest of this page: it has a single growing disturbance. Solutions 2, 3 and 4 have three, five and seven
in the limit D = ∞.

One polynomial in 1/(D − 2) gives the echo period of each of solutions 2 to 11: from D = 12, 16 and 22 for 2 to 4, from
46 for 5 and 6 and from 56 for 7 to 11, up to infinity (`python3 hp/delta_nodes.py 5 1000`). Downward the second is
solved to D = 3.00009, with preliminary points to 3.00005, the third to 3.005, the fourth to 8.5, the fifth to 10.5, the
sixth to 12, the seventh to 17, and the eighth and ninth to 22. The order of the periods changes between D = 44
and 93. Every point is in [hp/data/solutions_all_D.csv](hp/data/solutions_all_D.csv).

In the limit D = ∞, solutions 1 to 50 and every fifth from 55 to 100 are solved. Their periods fall to 0.4076
([notes/LADDER_LAW.md](notes/LADDER_LAW.md)).
[notes/SECOND_SOLUTION.md](notes/SECOND_SOLUTION.md) and [notes/ECHO_LADDER.md](notes/ECHO_LADDER.md) have the details.

### The echo

![The echo itself: the centre field over one period at D = 3.044, 4, 8, 16.76, 45.05, 60.96 and 73.27, each scaled to its peak, with a pure first harmonic as the limit shape](hp/echo_shapes.svg)

What repeats with that period (`hp/plot_echo.py`, its table in `hp/data/echo_shapes.csv`). Δ is a period. In
the logarithmic time τ, every field of the solution repeats after τ advances by Δ, while space contracts by e^Δ. The
echo is the shape of a field within one period.

The graph shows the scalar field at the centre, p(τ, x) ≈ p1(τ) x, over one period for seven converged states. Each is
divided by its peak value and aligned at its peak, and the dashed line is a pure first harmonic, sin(2πτ/Δ).

| D | field's power in the first harmonic | the shape |
|---|---|---|
| 45 – 73.27 | 99.2% to 99.4% | on the harmonic to within 0.14 of the peak: one oscillation of shrinking period |
| 16.76 | 98% | skewed |
| 8 | 94% | skewed |
| 4 | 76% | sharpened, a deviation of 1.60 |
| 3.044 | 37% | a narrow pulse on a flat floor, with a centre amplitude of 674 against 0.32 at D = 73.27 |

So the echo's structure sits at the low-D end. That is why D → 3 needs hundreds of τ modes (M = 384 at 3.044), where
M = 32 serves D = 73.

### What the numbers mean physically

![e^Δ, the fine-tuning per echo and the strength of the field and its gravity, from D = 4 to D = infinity](solver/physics.svg)

The same two numbers, read as physics (`solver/plot_physics.py`):

- Each echo is a factor $`e^{\Delta}`$ smaller than the last. The factor is 31 at D = 4, 12 at D = 10 and 5.2 at D =
  ∞. In higher dimensions the echoes come closer together in scale.
- One more echo costs $`\Delta/(\gamma\ln 10)`$ digits of fine-tuning. A collapse whose initial strength p is tuned
  to $`\lvert p - p^*\rvert`$ makes about $`\gamma\ln(1/\lvert p - p^*\rvert)/\Delta`$ echoes before it either forms a
  black hole or disperses. So each extra echo needs $`\lvert p - p^*\rvert`$ smaller by $`e^{\Delta/\gamma}`$, which is
  4.0 digits at D = 4, 2.4 at D = 10 and 1.43 at D = ∞.
- The field and its gravity weaken as D grows. The centre slope of the field falls like $`2.72/\sqrt n`$, and the
  departure of spacetime from flat at the centre like 3.65/n (double-double solutions, D = 20–60). At D = ∞ the echo is
  a free wave on flat space, which on its own cannot echo (Proposition 2). The selection of Δ is gravity's doing even
  there ([Large D](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see)).

The phenomenon is the same at every D ≥ 4, with the same echoing structure, a smooth Δ(D), and one unstable mode as in
four dimensions. The single mode is assumed here, since only that mode's growth rate is computed and not the full
spectrum. Only the numbers change.

A second massless scalar field that vanishes in the critical solution, a ghost or an ordinary one, adds no unstable
mode: an argument-principle count of its growth rates finds only the exact zero λ = 0 at D = 4, 8.25, 16.76, 30.07 and
45.05, in the boxes that [notes/GHOST_ADMIXTURE.md](notes/GHOST_ADMIXTURE.md) gives (numerical evidence).

### Closed forms tested and excluded

None of nine constants tried as the limit is Δ∞, given that Δ is analytic in 1/D. The closest sits 1.3×10⁻⁵ from it,
about 840 times its uncertainty, and nor is Δ∞ a product of two of them with small rational prefactors and exponents.
Whether Δ∞ has a closed form is open, and the D → ∞ limit of the equations is the way to find out. The candidates, the
tests and the search are in [notes/CLOSED_FORMS.md](notes/CLOSED_FORMS.md).

### Relation to published work

| Quantity | Here | Published | Reading |
|---|---|---|---|
| Δ at D = 4 | 3.4454524022278213499715 (M = 192; its last resolution change, an estimator) | 3.445452402(3)[^3] | agree |
| γ at D = 4 | 0.37396072 | 0.373961 ± 10⁻⁶[^5] | agree |
| the maximum of Δ | D = 3.755725, Δ = 3.46677169 | D = 3.755726, Δ = 3.466772, both ± 10⁻⁶[^5] | agree |
| Δ, γ at D = 5 | 3.2217019446, 0.413126936, from two codes | 3.22176, 0.41322[^5] | theirs 5.8×10⁻⁵ and 9.3×10⁻⁵ high, a resolution effect in the published value |
| Δ, γ at D = 3.7 | 3.46520048, 0.34865019, converged in resolution to 3×10⁻⁸ and 8×10⁻⁸ | 3.4652005, 0.3486503[^5] | agree |
| γ at D = 3.5 | 0.3223856 | 0.32239[^5]; 0.349 ± 0.003[^4] | agrees with the first |
| Δ∞ | finite (above) | Δ → 0 conjectured[^8][^5]; 5/2 hypothesized (Bland 2007[^4]) | Δ → 0 as a power law and 5/2 excluded |
| γ∞ | 1/2 | 1/2[^6][^8] | agree |
| a formula for γ(D) | rational in 1/(D − 2) | 0.466(1 − e<sup>−0.408 D</sup>)[^4]; ½(1 − 1/D) (Emparan and Herzog) | other forms and limits |

The point-by-point comparison, with the resolution study at D = 5 and the earlier formulas, is in
[notes/PUBLISHED_WORK.md](notes/PUBLISHED_WORK.md). Every published value of Δ, including Ecker, Ecker and Grumiller's
table to D = 200[^23], is set against ours in
[`hp/data/delta_published_compare.csv`](hp/data/delta_published_compare.csv), and the published values of other matter
models in [`matter/published_compare.csv`](matter/published_compare.csv).

The large-D theory credits:

- Ecker, Ecker & Grumiller[^8] already have that at leading order any periodic profile with any period solves the
  equations (Proposition 1). Their next-to-leading-order condition does not select Δ, and Proposition 1 stands
  ([LARGE_D.md](LARGE_D.md#relation-to-ecker-ecker--grumiller)).
- Donninger[^12] analysed the free wave equation in similarity coordinates in 3+1, which contains the D = 4 case of
  Proposition 2. Its light-cone coefficient follows from Gauss's connection formula[^13] once the mode equation is
  recognised as hypergeometric.
- Proposition 4 is an instance of standard late-order (Dingle) analysis[^14].
- The inner equations are, up to a change of variables, Rozali and Way's leading-order large-D system[^6], whose
  heat-equation character they noted. Proposition 5 is the discretely self-similar counterpart of their estimate
  γ = 1/2.

### The selection at D = ∞ and its proofs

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

### Unstable modes

- One physical unstable mode at D = 30 and 45, and at D = 61 at one resolution (numerical evidence). An
  argument-principle count of the zeros of the growth-mode determinant, as Hirschmann and Eardley[^24] and Gundlach[^3]
  counted theirs, finds besides λ_phys only the τ translation (λ = 0) and a gauge mode of the formulation at
  λ = 1 + ⟨c₁⟩. Extra zeros at D = 54, 55 and 61 behave as truncation artifacts. The count, its planted-zero test and
  its open items are in [notes/MODE_COUNT.md](notes/MODE_COUNT.md).
- The gauge rate equals 4πμ/Δ, with μ Reiterer and Trubowitz's parameter[^10], so at D = 4 it is the surface gravity of
  the self-similarity horizon that Gundlach, Hilditch and
  Martín-García give[^9], 0.6138552748. It rises to 0.97115850 at D = 244.64 and tends to 1 as
  1 − 7.4165644/n + 107.5086/n² − 1530/n³ (numerical evidence, a fit over D = 20 to 245;
  [notes/MODE_COUNT.md](notes/MODE_COUNT.md) §10).
- For the free complex scalar the critical solution is the real DSS, not the CSS. The real DSS is critical at every
  D checked, 4 to 67: its imaginary sector, a free test field on the DSS metric, has no growing mode, as Gundlach found
  at D = 4[^3]. Hirschmann and Eardley's CSS keeps a second, oscillatory pair of unstable modes[^24] at every D checked
  up to 80, and at D = ∞, where it is λ = 0.537 ± 7.932i. In their κ-model the CSS can be critical only above a coupling
  κ_c(D) where that pair turns stable[^26]: κ_c = 0.0757 at D = 4, 0.110 at D = 40 and 0.114 at D = ∞
  ([matter/COMPLEX_CRITICAL.md](matter/COMPLEX_CRITICAL.md), [matter/CSS_STABILITY.md](matter/CSS_STABILITY.md),
  [`matter/css_critical.csv`](matter/css_critical.csv)).

### The continuation at large D

- Every wall met so far was the method's: each moved when the digits, the series or the steps changed, and Δ(D) stayed
  smooth through it ([notes/WALLS.md](notes/WALLS.md)).
- The double-double continuation stalls near D = 73. An exact Taylor continuation in D, with harmonics 5–13 of the
  centre profile held on a fit of the full solutions, carries it to D = 259.899, below a fold of its discrete system at
  D* = 259.903. The fold belongs to that system and not to the continuum as far as the data below D = 245 show
  (numerical evidence).
- The order-293 chain passes the fold and stops near D = 265.08. Full solves at D = 263, 265.08 and 267 match the full
  solves' fit to about 10⁻²² and are smooth there, so that wall too is the chain's formulation, not the continuum
  (numerical evidence).
- The walls, the fold's estimates and the horizon-series argument are in
  [notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md#the-walls-in-brief).

## Limits and open problems

- The analyticity assumption. Both values of Δ∞, from the points to D = 61 and from the full solves, assume
  that Δ is analytic in 1/D. The points support it
  (held-out predictions, a planted-truth test, a transseries term excluded over a range) but do not prove it
  ([The limit D → ∞](#the-limit-d--), [notes/DINF_FITS.md](notes/DINF_FITS.md)).
- The limit D → 3. Our polynomial in √(D − 3) keeps Δ(3) finite, between 1.72 and 1.80 over the fit degrees. Ecker
  et al. read a power law Δ → 0. The readings separate below D ≈ 3.04. The double-double family ends at its sonic
  closing, D ≈ 3.0431, and the tilted-chart march (#1153, #1302) continues past it to below D = 3.006
  ([notes/LOW_D_BELOW.md](notes/LOW_D_BELOW.md); [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3), the
  limit graph).
- The proof status. The selection rule is a conjecture with hypotheses H1–H2 and gaps (a)–(c). The one-harmonic
  theorem B(1) is certified assuming Braaksma's theorem, with a threshold far beyond any computed D (above), so it does
  not yet identify the computed branch ([PROOF.md](PROOF.md), [notes/PROOF_QUEUE.md](notes/PROOF_QUEUE.md)).
- The unstable mode at D = ∞. That λ = 2 is the only unstable mode there is open, so γ∞ = 1/2 is conditional on it
  ([GAMMA.md](GAMMA.md)). At finite D the single mode is checked at D = 30, 45 and 61 only; lower D with complex λ,
  Re λ > 6.6 and non-spherical perturbations are not covered ([notes/MODE_COUNT.md](notes/MODE_COUNT.md#summary)).
- Evolutions. Collapses evolved above D = 14 ([#358](https://github.com/nmoinvaz/choptuik-large-d/issues/358))
  decide nothing yet, so a continuously self-similar solution[^7] taking over the threshold is not excluded.
- Open: the D = ∞ selection rule itself. Without gravity the multiplier is C(n,s) (Proposition 2), asymptotically a
  $`{}_2F_0`$ Stokes constant (the inner problem), and propagation inside the light cone cannot change whether it
  vanishes (Proposition 3). With gravity, their vanishing with three to nine harmonics, and without truncation, selects
  ω ever closer to ω∞, with the measured shape ([LARGE_D.md](LARGE_D.md#the-inner-problem-at-large-x)). With nine
  harmonics ω/ω∞ = 0.99999944 ([notes/P6_scope.md](notes/P6_scope.md)); without truncation, at twenty-two orders, it is
  within 5×10⁻⁵ of 1. What remains:
  - to converge these further (eleven harmonics; the amplitude series beyond its twenty-two computed orders across ω);
  - to see whether the harmonic-1 condition lands exactly on ω∞;
  - to prove the working hypothesis that this is the selection rule.

  That would be an equation for ω∞ and F∞ alone, from which Δ∞ would follow to any precision.

## Background and prior work

When a collapsing shell of scalar field is tuned exactly to the threshold between dispersing and forming a black hole,
it approaches a universal solution, Choptuik's critical solution. The solution repeats itself on ever smaller scales,
and each "echo" is a copy of the last, shrunk by a factor e^Δ. Just above the threshold, the black hole's size scales
like (p − p*)^γ in the tuning parameter p. Its mass scales like (p − p*)^{(D−3)γ}, and in four dimensions both exponents
are γ.

The echo period Δ and the critical exponent γ are universal numbers, the same for any initial data. They depend on the
number of spacetime dimensions D, and no formula for them is known. In D = 4, Δ ≈ 3.445 and γ ≈ 0.374.

Prior work:

- Choptuik discovered critical collapse in four dimensions in 1993[^1].
- The scaling was soon explained by the critical solution's single unstable mode, γ = 1/λ[^2].
- The solution was computed directly as a periodic eigenvalue problem, and Δ is now known to ten digits in four
  dimensions[^3]. A computer-assisted proof shows that the D = 4 solution exists[^10].
- Other dimensions were studied numerically for 3.5 ≤ D ≤ 14[^4], and near D = 4 to about six digits[^5].
- At large D, the leading-order equations, their heat-equation character and an estimate γ = 1/2 came first[^6]. Those
  equations are the D = ∞ inner problem used here. Continuously self-similar solutions followed[^7], and then analytic
  echoing solutions, with the leading-order freedom of the period and the conjecture Δ → 0[^8].
- A recent review is Gundlach, Hilditch and Martín-García[^9].

This work builds on all of these, and on published proof templates[^11].

### Further references

Cited here or in the linked notes without a footnote:

- B. Kol, *Choptuik scaling and the merger transition*, JHEP 10 (2006) 017,
  [hep-th/0502033](https://arxiv.org/abs/hep-th/0502033).
- S.-H. Lai and W.-Y. Wen, *Polyakov backreaction in large D discretely self-similar collapse*,
  [arXiv:2610.04960](https://arxiv.org/abs/2610.04960).
- R. Emparan and C. P. Herzog, *The large D limit of Einstein's equations*, RMP 92, 045005 (2020),
  [arXiv:2003.11394](https://arxiv.org/abs/2003.11394).
- NIST Digital Library of Mathematical Functions, §2.11 and §13.7 ([dlmf.nist.gov](https://dlmf.nist.gov)).

The other references are the footnotes below.

## Computations and checks
<a id="how-this-work-was-done"></a>

The code, the derivations, the proofs and the text in this repository were written by Claude (Anthropic), running as
agents on Nathan Moinvaziri's machines: two Windows computers, two Macs and two Linux computers. The commits up to
5 November 2026 are marked as co-authored. The results were then checked as follows.

- Numerics. Two independent solvers (f64 and double-double) agree where they overlap. Two machines with separate
  builds agree to 7×10⁻¹⁸ rms. An independent review re-derived the solver's equations, re-evaluated its residual in
  200-bit arithmetic and tested the Δ∞ fits ([notes/NUMERICS_REVIEW.md](notes/NUMERICS_REVIEW.md)). Every fit table
  reproduces from the data with the command given next to it.
- Derivations. Propositions 1–3 and the inner equations were re-derived by separate agents that had not written them
  (sympy where possible). The inner Stokes multiplier was computed by two implementations that share no code.
- Against the literature. The values agree with the published ones at D = 4 and at the maximum of Δ
  ([Relation to published work](#relation-to-published-work)).
- A referee pass by an agent that had not seen the work, whose findings were applied.
- The computer-assisted certificate. An independent code review re-derived every input of its final test and found
  no error, and narrowed the claim to what is proved ([proof/A_review.md](proof/A_review.md)). A second implementation
  in C++ with CAPD, sharing no integration or test code, confirms it (§10 of [proof/A_certify.md](proof/A_certify.md)).
  Eight deliberately broken versions of the final test fail or pass exactly as predicted
  (`solver/proof/mutation_controls.py`).
- The Δ∞ error bar. A planted-truth test with known limits
  ([notes/DINF_FITS.md](notes/DINF_FITS.md#is-the-period-analytic-in-1d)).
- Quoted numbers. `check_numbers.py` ties more than 800 quoted numbers to their source files, and a self-test shows
  each check would catch a one-digit change.
- References and novelty. Every citation was checked against publisher or arXiv records
  ([notes/REF_CHECK.md](notes/REF_CHECK.md)), and every novelty claim against the closest prior papers, read rather than
  recalled ([notes/LIT_REVIEW.md](notes/LIT_REVIEW.md)).

No human expert has reviewed it. The results should be read with that in mind, and corrections are welcome.

## Reproduce

[REPRODUCE.md](REPRODUCE.md) shows how to rerun the headline numbers, and describes the Rust kernel and the raw data.
[METHODS.md](METHODS.md) covers how the points are computed and checked, and [LARGE_D.md](LARGE_D.md) the large-D
theory.

[^1]: M. W. Choptuik, PRL 70, 9 (1993).
[^2]: T. Koike, T. Hara and S. Adachi, PRL 74, 5170 (1995), [gr-qc/9503007](https://arxiv.org/abs/gr-qc/9503007).

[^3]: C. Gundlach, PRD 55, 695 (1997), [gr-qc/9604019](https://arxiv.org/abs/gr-qc/9604019); J. M. Martín-García and
    C. Gundlach, PRD 68, 024011 (2003), [gr-qc/0304070](https://arxiv.org/abs/gr-qc/0304070).
[^4]: D. Garfinkle, C. Cutler and G. C. Duncan, PRD 60, 104007 (1999); M. Birukou, V. Husain, G. Kunstatter, E. Vaz
    and M. Olivier, PRD 65, 104036 (2002); E. Sorkin and Y. Oren, PRD 71, 124005 (2005); J. Bland et al., CQG 22, 5355
    (2005); J. Bland and G. Kunstatter, PRD 75, 101501 (2007); J. Bland, PhD thesis, University of Manitoba (2007);
    T. Taves and G. Kunstatter, PRD 84, 044034 (2011), [arXiv:1105.0878](https://arxiv.org/abs/1105.0878); B. Porto
    Veronese and C. Gundlach, PRD 106, 104044 (2022). Their values are set against ours in
    [hp/data/gamma_published_compare.csv](hp/data/gamma_published_compare.csv) (notes/REVIEW_GHMG25.md §8).
[^5]: C. Ecker, F. Ecker, D. Grumiller and T. Jechtl, SciPost Phys. 20, 176 (2026),
    [arXiv:2602.10185](https://arxiv.org/abs/2602.10185).
[^6]: M. Rozali and B. Way, JHEP 11 (2018) 106, [arXiv:1807.10283](https://arxiv.org/abs/1807.10283).
[^7]: C. R. Clark and G. L. Pimentel, JHEP 11 (2025) 017, [arXiv:2504.10590](https://arxiv.org/abs/2504.10590).
[^8]: C. Ecker, F. Ecker and D. Grumiller, PRL 136, 191401 (2026), [arXiv:2601.14358](https://arxiv.org/abs/2601.14358).
[^9]: C. Gundlach, D. Hilditch and J. M. Martín-García, *Critical Phenomena in Gravitational Collapse* (2025),
    [arXiv:2507.07636](https://arxiv.org/abs/2507.07636).
[^10]: M. Reiterer and E. Trubowitz, Commun. Math. Phys. 368, 143 (2019), [arXiv:1203.3766](https://arxiv.org/abs/1203.3766).
[^11]: I. Baldomá, M. J. Capiński, M. Guardia and T. M. Seara, J. Nonlinear Sci. 33 (2023),
    [arXiv:2206.13840](https://arxiv.org/abs/2206.13840); I. Baldomá, E. Fontich, M. Guardia and T. M. Seara,
    [arXiv:1201.5152](https://arxiv.org/abs/1201.5152); X. Xie and S. Tanveer, Arch. Ration. Mech. Anal. 166, 219 (2003).
[^12]: R. Donninger, J. Evol. Equ. 9, 511 (2009), [arXiv:0809.5177](https://arxiv.org/abs/0809.5177).
[^13]: NIST Digital Library of Mathematical Functions, §15.8 (Gauss's connection formulas),
    [dlmf.nist.gov/15.8](https://dlmf.nist.gov/15.8).
[^14]: R. B. Dingle, *Asymptotic Expansions: Their Derivation and Interpretation*, Academic Press (1973); S. J. Chapman,
    J. R. King and K. L. Adams, Proc. R. Soc. Lond. A 454, 2733 (1998).
[^23]: C. Ecker, F. Ecker and D. Grumiller, "Critical collapse remains discretely self-similar at large D", arXiv:2611.07007 (2026).
[^24]: E. W. Hirschmann and D. M. Eardley, PRD 52, 5850 (1995), [gr-qc/9506078](https://arxiv.org/abs/gr-qc/9506078).
[^26]: E. W. Hirschmann and D. M. Eardley, PRD 56, 4696 (1997), [gr-qc/9511052](https://arxiv.org/abs/gr-qc/9511052).
