# choptuik-large-d

**Critical collapse in D dimensions: the echo period and critical exponent, from numerics toward first principles.**

Papers (drafts, not yet reviewed):

- **Physics:** [*Choptuik's echo period and critical exponent at large dimension: evidence for Δ∞ = 1.643893745 and an
  r²-shift symmetry behind γ∞ = 1/2*](paper/physics/dss_physics.pdf). The computed Δ(D) and γ(D), the formula, the
  limit D → ∞, the large-D picture and other matter.
- **Mathematics:** [*The echo period of Choptuik's critical solution at large dimension: a selection rule and a
  computer-assisted proof*](paper/math/dss_math.pdf). Propositions 1–5 with proofs, the selection rule (Conjecture 1)
  and Theorems A(M = 1) and A(M = 3).

Choptuik's critical solution is the universal threshold between dispersal and black-hole formation for a massless
scalar field. It is computed here as a periodic boundary-value problem in self-similar variables, in double-double
precision for spacetime dimensions D from 3.02 to 73, and past that by full solves of the whole system, one D at a
time, to D = 5×10⁴ (numerical evidence).

- One rational formula in 1/(D − 2) fits its echo period Δ(D) and critical exponent γ(D) for every D ≥ 4, and one
  Chebyshev series on a cut plane fits Δ at every computed point.
- If Δ is analytic in 1/D, its limit is Δ∞ = 1.6438937454 ± 3.0×10⁻⁹. That is finite, against the published
  conjecture Δ → 0. Under the same assumption the full solves from D = 250 to 8000 give
  Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, inside that bar.
- γ → 1/2 is explained by an exact symmetry of the D = ∞ equations.
- A selection rule derived at D = ∞ reproduces Δ∞ to about 10⁻⁴ without the finite-D solutions. Its proof is in
  progress, and certified for a one-harmonic model.

## The problem, prior work and what is new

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

This project asks three questions:

1. **What are Δ(D) and γ(D),** to high precision across dimensions, and is there a formula for them?
2. **What happens as D → ∞?** The echo period has been conjectured to shrink to zero. Does it, or does it tend to a
   finite limit?
3. **Can that limit be derived from first principles,** from the equations at D = ∞ alone and not by extrapolating
   computed values, and eventually proved?

What is new, in that the literature searched does not have it ([notes/LIT_REVIEW.md](notes/LIT_REVIEW.md)):

- Δ(D) from D = 3.02 to 5×10⁴, to about 15 digits up to D = 61 and far more past D = 74 ([Values](#values)), and a
  finite limit Δ∞, against the Δ → 0 conjecture.
- A single formula for Δ(D) and γ(D) for all D ≥ 4, an empirical rational fit. The only earlier fit, Bland et al.'s
  exponential for γ, has a different form and limit.
- Propositions 1–4. The 1/D expansion never fixes the period, the light-cone obstruction has a closed form, and it reads
  as a Stokes multiplier.
- The selection rule (Conjecture 1) and the value of Δ∞ it gives from the D = ∞ equations alone.
- The symmetry argument of Proposition 5 for γ∞ = 1/2 in the discretely self-similar solution.
- The computer-assisted certificate in the one-harmonic model.

How it is done:

- **Solvers.** Choptuik's solution is computed as a periodic boundary-value problem in self-similar variables. An f64
  solver in [`solver/`](solver/), with a Rust kernel for its residual (this crate), covers D = 3.6–40. A separate
  double-double (about 32-digit) solver in [`hp/`](hp/) reaches D = 67.77, and 73.27 with the pinned runs. Below the
  sonic closing near D = 3.043 a tilted chart carries the family down to D = 3.02. From D = 74 the whole system is
  solved at each D ([How the points are computed](METHODS.md#how-the-points-are-computed)).
- **Theory.** The large-D expansion, its Stokes multipliers and the inner problem at D = ∞ are in
  [LARGE_D.md](LARGE_D.md), with the scripts that check each step.
- **Layout.** The results are in this file. The methods are in [METHODS.md](METHODS.md), and the software and raw data
  in [REPRODUCE.md](REPRODUCE.md).
- **Authorship.** The computations, derivations and text were produced by Claude (Anthropic) under Nathan Moinvaziri's
  direction, and have not yet been reviewed by an expert ([Computations and checks](#computations-and-checks)).

## Main results

Status words as in [AGENTS.md](AGENTS.md): *proved* (by hand), *checked symbolically* (sympy), *certified*
(computer-assisted, the trusted code named), *conditional* (the hypothesis named), *conjecture*, *numerical evidence*.
Each ± says what kind of bar it is.

| Result | Value | Status | The bar | Where |
|---|---|---|---|---|
| Δ(D), γ(D) computed | 1199 double-double points, D = 8.25–67.77; 67 values of γ; points below D = 4 to 3.044, and to 3.02 in a tilted chart; 195 full solves, D = 74–10⁵ | numerical evidence | below D = 8.25 the change from the next resolution, per point; above, the size of the resolution and freezing checks near each D; for the full solves an error sum, a first-order estimate up to the released harmonics and an extrapolated tail past them | [Values](#values), [Below D = 4](#below-d--4-and-the-limit-d--3) |
| One formula for all D ≥ 4 | a rational function of 1/(D − 2), 11 constants for Δ and 9 for γ | numerical evidence (an empirical fit) | its misfit on points it never saw | [The formula](#the-formula) |
| One series for Δ at every computed D | a Chebyshev series in a variable of the plane cut along [−16.2, 3], 57 coefficients, D = 3.02–5×10⁴ | numerical evidence (an empirical fit; it failed its registered error-bar test) | leave-one-out misses | [The formula](#the-formula) |
| The limit of Δ | Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ | conditional on Δ analytic in 1/D | the spread of 48 fit choices, corrected by a planted-truth test; an estimator range, not a bound | [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d) |
| The limit of Δ from the full solves | Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, from 20 full solves, D = 250–8000 | conditional on Δ analytic in 1/D | the spread of up to 12 candidate fits times a factor of 2.7 calibrated on planted truths; an estimator, not a bound | [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d) |
| The limit of γ | γ∞ = 1/2 to about 5×10⁻⁷ | numerical evidence; explained given Conjecture 1 and one unstable mode | fit spread | [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact), [GAMMA.md](GAMMA.md) |
| The 1/D expansion fixes no period | Propositions 1–4 | proved (parts checked symbolically) | — | [Large D](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see) |
| The selection rule at D = ∞ | Conjecture 1; its amplitude expansion gives Δ∞ = 1.64387 ± 0.00006 | conjecture; the value numerical evidence | an estimator range over nine orders, tested on planted functions | [The inner problem at large x](LARGE_D.md#the-inner-problem-at-large-x) |
| The one-harmonic selection theorem B(1) | exactly one solution for n ≥ e^{89.75} | certified, assuming Braaksma's theorem (ball arithmetic; proof/B_chain.md) | rigorous enclosures | [Limits and open problems](#limits-and-open-problems) |
| Theorems A(M = 1), A(M = 3) | the selection condition has one simple zero | certified (M = 1 reviewed; M = 3 reviewed in part) | rigorous enclosures | [PROOF.md](PROOF.md) |
| The five-harmonic point certificate | one simple zero, ω/ω∞ ∈ [0.99922840320656, 0.99922840320657] | certified, assuming Braaksma's theorem; each run proves the start-value lemma on its own start sets (proof/A_M2.md §6.6); reviewed (proof/A_M2_review.md); lemmas 6a(5) and 6b₁(5) are certified at it (#184, #39), so Theorem A(M = 5) holds under the same assumption; a second validated integrator (CAPD) reproduces its flows (#189, #208) | rigorous enclosures | [PROOF.md](PROOF.md) |
| The seven-harmonic point certificate | one simple zero, ω/ω∞ ∈ [1.00002556319903, 1.00002556319904] | certified, assuming Braaksma's theorem; independently reviewed (#360); Theorem A(M = 7) is numerical evidence until lemmas S, 6b₀, 6b₁ and 6a are run at M = 7 | rigorous enclosures | [notes/P6_scope.md](notes/P6_scope.md#87-step-2-what-the-full-c-run-at-m--7-needs) |
| Proofs in Lean 4 | 33 of the 39 results that proof/FORMAL.md §3 lists, among them Propositions 1–4, Proposition 5's heat form and λ = 2 mode, and the last step of Theorems A(M = 1, 3, 5) | proved in Lean, each taking as given what its row there names | Lean's kernel, standard axioms only | [What is proved, and how](#what-is-proved-and-how) |
| D = 4 and the maximum of Δ | agreement with the published values; the maximum at D = 3.755725 | numerical evidence | published uncertainty; fit spread | [Relation to published work](#relation-to-published-work) |
| The limit D → 3 | a finite Δ(3) or Δ → 0: open, and no fit fixes Δ(3); the local exponent falls to 0.072 at D = 3.008859375, where a power law Δ → 0 with exponent 0.15 needs it to turn back up | open (two readings) | fit-degree spread | [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3) |
| The echo's shape | a single harmonic from D ≈ 45 up (99.2–99.4% of the power), a pulse near D = 3 | numerical evidence | — | [Results](#results) |

---

Contents

- [The problem, prior work and what is new](#the-problem-prior-work-and-what-is-new)
- [Main results](#main-results)
  - [What is proved, and how](#what-is-proved-and-how)
- [Results](#results)
  - [The formula](#the-formula)
  - [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3)
  - [Values](#values)
  - [What the numbers mean physically](#what-the-numbers-mean-physically)
  - [Closed forms tested and excluded](#closed-forms-tested-and-excluded)
  - [Relation to published work](#relation-to-published-work)
  - [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d)
- [Limits and open problems](#limits-and-open-problems)
  - [Further references](#further-references)
- [Computations and checks](#computations-and-checks)
- [Reproduce](#reproduce)
- Companion files
  - [AGENTS.md](AGENTS.md): conventions for the AI sessions that run computations here
  - [PROOF.md](PROOF.md): a roadmap for proving the selection rule (Conjecture 1): layers, precedents, staged plan, with
    parts in [proof/](proof/) (the M-harmonic selection theorem; the entire-function certificate)
  - [GAMMA.md](GAMMA.md): why γ∞ = 1/2: the inner problem as a nonlinear heat equation, whose r²-shift symmetry
    gives λ = 2
  - [SOFTWARE.md](SOFTWARE.md): the Rust kernel, its backends, the build and the file layout
  - [SETUP.md](SETUP.md): system and software requirements, and the setup steps
  - [LARGE_D.md](LARGE_D.md): the large-D theory: the 1/D expansion, Propositions 1–5, the inner problem and other
    matter at large D
  - [METHODS.md](METHODS.md): how the points are computed, how far each solver reaches, and the solver's checks
  - [REPRODUCE.md](REPRODUCE.md): `reproduce.sh`, the Rust kernel and the raw data

### What is proved, and how

Every formal result, with its status in the words above, how it is established, what it assumes and who has checked
it. [PROOF.md](PROOF.md) and the notes in [proof/](proof/) are the full account. This table only points to them.

| Result | What it says | Status | How | Assumes | Reviews | Where |
|---|---|---|---|---|---|---|
| Proposition 1 | the 1/n expansion of the self-similar equations can be carried to all orders for any profile F and any ω, so no order fixes the period | proved; checked symbolically (`solver/largeD_expand.py`, `solver/largeD_formal_check.py`) | parity induction on the formal series | — | — | [Proposition 1](LARGE_D.md#proposition-1-the-1n-expansion-never-fixes-the-period) |
| Proposition 2 | the leading-order problem, without gravity, is solved by a hypergeometric function, and its light-cone coefficient C(n, s) is explicit and non-zero | proved | exact solution | — | — | [Proposition 2](LARGE_D.md#proposition-2-the-leading-order-problem-solved-exactly) |
| Proposition 3 | with gravity, the fast WKB mode is carried inside the light cone by an invertible map | proved; checked symbolically (`solver/largeD_transport_sympy.py`) | characteristics of a first-order transport equation | — | — | [Proposition 3](LARGE_D.md#proposition-3-what-gravity-does-to-the-non-analytic-piece) |
| Proposition 4 | the late orders of the leading-order series carry the light-cone coefficient as a Stokes multiplier, for about 0.0657 < x < 0.9978 | proved | Euler integral, Watson's lemma, Darboux | — | — | [Proposition 4](LARGE_D.md#proposition-4-late-orders-of-the-leading-order-series) |
| Inner linear constant | the inner Weber Stokes constant equals the outer one | proved; checked numerically to 6×10⁻²⁷ | the duplication formula; Borel–Darboux | — | — | [PROOF.md](PROOF.md) 2 |
| Exact inner modes | the inner growth rates λ = 0 (θ shift) and λ = 1 (time shift) are exact | proved | symmetries | — | — | [PROOF.md](PROOF.md) 2 |
| Proposition 5 | the inner problem is an autonomous nonlinear heat equation in s = r²/(2n), and its r² shift is an exact λ = 2 mode | proved; checked symbolically (`solver/inner_pert/heat_form.py`, `solver/inner_pert/expand_pert.py`, `solver/inner_pert/rw_map.py`) | symmetry, explicit series, Borel sums that commute with the generator | — | — | [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
| γ∞ = 1/2 | the critical exponent's limit | conditional on Conjecture 1 and one unstable mode | Proposition 5 | Conjecture 1; uniqueness of the unstable mode | — | [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
| Conjecture 1 | the selection rule: Δ∞ is set by the zero of the inner Stokes multiplier | conjecture; its value numerical evidence | the amplitude expansion of the D = ∞ inner problem | — | — | [The inner problem at large x](LARGE_D.md#the-inner-problem-at-large-x) |
| Lemmas A.1, A.2, A.4 | the three computer-assisted steps of Theorem A: the start-value lemma, a start from the formal series with its derivatives in the parameters (A.1), the validated integration to the matching radius (A.2) and the Krawczyk test (A.4) | certified (M = 1, 3, 5; `solver/proof/fixed_point.py`, `solver/proof/fixed_point_M.py`, `solver/proof/validated_int.py`, `solver/proof/krawczyk.py`) | contraction in a weighted ball; Lohner-type integration in ball arithmetic; interval Newton | — | as Theorem A(M) below | [PROOF.md](PROOF.md) 4, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 2 |
| Lemma A.3 | a bound on how much the omitted harmonics |ν| > M move the zero, which Theorem A(∞) needs | open | | | | [PROOF.md](PROOF.md) 4, [proof/B_tail.md](proof/B_tail.md) |
| Lemmas S, 6b₀ | start values on a domain that reaches the real axis; y⁺ analytic near ξ = 0 | certified (M = 1, 3, 5) | majorants in ball arithmetic | — | M = 3 majorant code not yet reviewed | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 3 |
| Lemma 6a | one component of the jump vanishing forces the whole jump to vanish | certified (M = 1, 3, 5) | contraction for y⁺ − y⁻ | — | M = 3: proof/A_M_review.md; M = 5: #184 after #39 | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 4 |
| Lemma 6b₁ | y⁺ is analytic on the annular sector, so the continuation is the Borel sum | certified (M = 1: 178 discs; M = 3; M = 5: 366 discs) | validated Taylor discs | — | M = 5: #39 disc by disc, CAPD flows (#189, #208); M = 1: a re-implementation of the covering not yet done; M = 3: not yet reviewed | [proof/A_certify.md](proof/A_certify.md) 12, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 5 |
| Theorem A(M = 1) | the one-harmonic selection condition has exactly one zero in the box, and it is simple | certified | Lohner integration (`solver/proof/validated_int.py`), Krawczyk test (`solver/proof/krawczyk.py`), lemmas above | Braaksma's summability theorem | proof/A_review.md; CAPD re-implementation | [proof/A_certify.md](proof/A_certify.md) |
| Theorem A(M = 3) | the same with three harmonics | certified | point certificate, lemmas above, the start-value lemma proved in each run | Braaksma's theorem | proof/A_M_review.md (point certificate, H1–H3, lemma 6a); a second implementation of the start-value lemma reproduces its start data (proof/A_lemmas_M.md §2.5) | [proof/A_M.md](proof/A_M.md) |
| Theorem A(M = 5) | the same with five harmonics | certified | second-order chart with C² enclosures, the start-value lemma proved in each run | Braaksma's theorem | proof/A_M2_review.md; CAPD (#189, #208); the start-value lemma's code reviewed at M = 3 (proof/A_M_review.md §4), and a second implementation reproduces its start data and lemma 6b₁(5)'s (proof/A_lemmas_M.md §2.5) | [proof/A_M2.md](proof/A_M2.md) |
| Theorem A(M = 7) | the same with seven harmonics | numerical evidence; its point certificate is certified | second-order chart with C² enclosures, the start-value lemma proved in each run | Braaksma's theorem | the point certificate's code (#360, `solver/proof/review_360/`); lemmas S, 6b₀, 6b₁ and 6a not run at M = 7 | [notes/P6_scope.md](notes/P6_scope.md#87-step-2-what-the-full-c-run-at-m--7-needs) |
| Lemma B.3 | inner–outer matching: the outer late-order constant equals the inner Stokes multiplier | proved in the linear case (Proposition 4 with the Weber constant); the nonlinear matching is open | Euler integral, Watson's lemma; Baldomá–Fontich–Guardia–Seara for the nonlinear case | — | — | [PROOF.md](PROOF.md) 5 |
| Lemma B2 | the outer system's fast eigenvalues, with no turning points on the real axis | checked symbolically (`solver/proof/fast_eigenvalues.py`) | sympy | — | — | [PROOF.md](PROOF.md) 5 |
| Lemmas L, B5(2), P, LC, J; B7 | the links of Theorem B(1) | certified (python-flint) | contractions and a Krawczyk test | — | B7, LC, J re-implemented by two reviews | [proof/B_chain.md](proof/B_chain.md) |
| Theorem B(1) | for n ≥ e^{89.75}, exactly one parameter in Theorem A's box gives a solution analytic at the light cone, within e^{67.84}/n of Theorem A's zero | certified | the lemmas above | Braaksma's theorem | proof/P2_review.md, proof/P2b_review.md | [proof/B_chain.md](proof/B_chain.md) 15 |
| Theorem B(M), Corollary C | the selection theorem for M harmonics, and Δ∞ from it | open | | | | [PROOF.md](PROOF.md) 5–7 |

**In Lean.** 33 of the 39 results that [proof/FORMAL.md](proof/FORMAL.md) §3 lists are also proved in Lean 4 with
Mathlib ([lean/](lean/)), using only Lean's three standard axioms. Each row there names what its proof takes as given.
They include Propositions 1–4, Proposition 5's heat form and λ = 2 mode, Lemma B2 and the identities and bounds of the
selection argument's matching steps (rows 11–16 and 19–21 there), and the last (Krawczyk) step of Theorems
A(M = 1, 3, 5) given their stored enclosures. Not proved there: Theorem A's start values and validated integration,
the M = 3 zero count, and four rows not yet judged.

---

## Results

![Echo period Δ(D) and critical exponent γ(D) with one rational formula for all D ≥ 4, and the double-double points from D = 3.045 to 73.3](solver/delta.svg)

**Reading the graph.** The echo period Δ(D) and the critical exponent γ(D), for every dimension computed.

- **Dots:** the f64 solver in [`solver/`](solver/), whose residual is the Rust kernel of
  [Software](REPRODUCE.md#software-the-rust-kernel). Its points are "step-converged". The integration-step error is
  extrapolated out, the solver's near-null directions are resolved, and low D gets enough Fourier modes in time. Hollow
  points are held out of the fit.
- **Dashed curves:** one rational formula in 1/(D−2) for every D ≥ 4 ([below](#the-formula)), fitted on the f64 points
  4 ≤ D ≤ 30.2.
- **Green diamonds:** the double-double solver in [`hp/`](hp/), from D = 3.045 to 67.77. Below D = 4 the formula does
  not apply, and above D = 30.2 it matches them to 5.8×10⁻⁸.
- **Amber diamonds:** the pinned double-double runs. T73 and T75 cover D = 67.74 to 73.27, with Δ after one full-system
  Newton step, and the formula matches them to 4.3×10⁻⁸. T85 continues past 73.27 in a layout with the last node moved
  toward the horizon, where Δ is known only to about 10⁻⁶ ([notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md), section 12.3).
- **Shading:** how well Δ is known in each range. It is the median of the range's error estimate, which is the change
  from the next resolution, the nearby checks, or the difference between two runs. Hover for the largest. The grey
  trace is that error at every point, on the log axis at the right.
- **Limits:** as D → ∞, γ → 1/2 (imposed in the γ fit) and Δ → Δ∞ if Δ is analytic in 1/D, from the double-double
  points. Both limits are discussed [below](#the-formula).

Details of the points are in [Values](#values) and [notes/SOLVER_HP.md](notes/SOLVER_HP.md). Regenerate with
`cd solver/data && python3 ../plot_delta.py --raw ../../../choptuik-large-d-raw`. The pinned runs are in the
[raw data](REPRODUCE.md#raw-data).

![The echo itself: the centre field over one period at D = 3.044, 4, 8, 16.76, 45.05, 60.96 and 73.27, each scaled to its peak, with a pure first harmonic as the limit shape](hp/echo_shapes.svg)

**What repeats with that period** (`hp/plot_echo.py`, its table in `hp/data/echo_shapes.csv`). Δ is a period. In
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

### The formula

For massless scalar critical collapse in D = n + 2 spacetime dimensions, the echo period Δ and the critical
exponent γ of Choptuik's discretely self-similar solution (Choptuik, PRL 70, 9 (1993)) are fitted, for every
D ≥ 4 and within the tolerances in the table below, by

```math
\Delta(D) = \frac{a_0 + a_1 \varepsilon + a_2 \varepsilon^2 + \cdots + a_8 \varepsilon^8}{1 + b_1 \varepsilon + b_2 \varepsilon^2},
\qquad
\gamma(D) = \frac{\tfrac{1}{2} + e_1 \varepsilon + e_2 \varepsilon^2 + \cdots + e_7 \varepsilon^7}{1 + f_1 \varepsilon + f_2 \varepsilon^2},
\qquad
\varepsilon = \frac{1}{n} = \frac{1}{D-2},
```

with these coefficients:

| k | $`a_k`$ (Δ, numerator) | $`b_k`$ (Δ, denominator) | $`e_k`$ (γ, numerator) | $`f_k`$ (γ, denominator) |
|---|---|---|---|---|
| 0 | +1.6438975180 | 1 | +0.5 (fixed) | 1 |
| 1 | +4.0378045077 × 10¹ | +1.8251453626 × 10¹ | +1.8083629635 × 10¹ | +3.7683686025 × 10¹ |
| 2 | +2.5233285989 × 10² | +6.8182050167 × 10¹ | +1.5241588758 × 10² | +3.4245505235 × 10² |
| 3 | +2.0673502321 × 10² |  | −5.2341588541 × 10¹ |  |
| 4 | −3.5709850575 × 10² |  | +9.9259594505 |  |
| 5 | +3.1347320996 × 10² |  | −9.8386450353 × 10¹ |  |
| 6 | −4.1891374574 × 10² |  | +7.4529506074 × 10¹ |  |
| 7 | +3.2695252782 × 10² |  | −4.8272358903 × 10¹ |  |
| 8 | −1.6050467699 × 10² |  |  |  |

That is eleven numbers for Δ and nine for γ. Neither has a singularity at any physical D, since the denominators vanish
only at D = −3.2, −11.0 and D = −13.3, −20.4. They are fitted on every computed point 4 ≤ D ≤ 30.2
(`solver/formula_all.py`). `solver/rational_fit.py` searches the forms, and for Δ one numerator term beyond the smallest
adequate form makes the fit ten times tighter. They reproduce each point within its own precision:

| D | Δ: formula − computed | precision of the points | γ: formula − computed | precision of the points |
|---|---|---|---|---|
| 4 – 4.3 | 5×10⁻¹⁰ | 3×10⁻⁷ | 3.4×10⁻⁷ | 5×10⁻⁷ |
| 4.3 – 20 | ≤ 4.3×10⁻⁹ | 3×10⁻¹¹ – 4×10⁻⁹ (up to 4×10⁻¹⁰ at D ≈ 8–10) | ≤ 3.3×10⁻⁸ | ≤ 7×10⁻⁸ |
| 20 – 30 | ≤ 1×10⁻⁸ | ≤ 3×10⁻⁸ | ≤ 2.3×10⁻⁹ | ~ 10⁻⁷ (assigned 10⁻⁹, but the fits' $`\chi^2/\mathrm{dof}`$ is about 7000 against it) |
| 30.2 – 67.77, never seen by the fit | ≤ 5.8×10⁻⁸ | ≤ 10⁻¹⁴ (double-double) | ≤ 5×10⁻⁷ up to D = 35.8 | |

The coefficients are the fit of 2026-10-19, kept in `solver/data/formula_coefficients.json`, which every script here
evaluates (`solver/formula_all.py`). The weighted least squares has a flat valley, and the stored fit stops in it 12%
(Δ) and 1.3% (γ) above the minimum of the weighted sum of squares. The exact minimizer
(`python3 ../formula_all.py --exact` from `solver/data`; mpmath, the same on every machine)
differs from the stored Δ by 9.8×10⁻⁹ on the fitted range, 1.8×10⁻⁷ at D = 61 and 3.4×10⁻⁷ at D = 80, and from the
stored γ by 2.5×10⁻⁸ on the fitted range. A double-precision refit (`--refit`) stops elsewhere on the valley, at a point
that depends on the BLAS library. So the table, not a refit, is the formula, and that spread is the extrapolation's
own uncertainty.

The shorter forms of the formula for each range of D, and the earlier power series with its table, are in
[notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md).

**One formula for every D, and its integral form.** A single expression fits the computed points from D = 3.031 to 5×10⁴
and matches the six solves down to D = 3.02 that it was not fitted on. It is a Chebyshev series in a variable ζ that
maps the plane cut along [−16.2, 3] onto a disc, and equivalently a Cauchy integral over that cut:

```math
\Delta(D) \;=\; \sum_{k=0}^{56} c_k\,T_k(2\zeta - 1) \;=\; \Delta_\infty + \frac{1}{\pi}\int_{-16.2}^{3}\frac{\rho(D')\,dD'}{D' - D}
```

```math
\zeta = u - \sqrt{u^2 - 1}, \qquad u = \frac{D + 6.6}{9.6}, \qquad \rho(D') = \mathrm{Im}\,\Delta(D' + i0)
```

- **Coefficients.** Its 57 coefficients are in
  [`hp/data/formula_cut_refit_ns-18.2_K56_allrows.json`](hp/data/formula_cut_refit_ns-18.2_K56_allrows.json), fitted at
  256 bits by `hp/formula_cut_refit.py` (#1206). Evaluate it with the file's `n_s_exact`, the double nearest −18.2, not
  with the decimal. The 49-term fit beside it (`_K48_`) is the comparison fit.
- **Fit.** It reproduces all 1411 points within 1.15 times their errors and gives Δ∞ = 1.6438937451253575137. The cut's
  lower end, D = −16.2, is where the large-D series in 1/n puts Δ's nearest singularity (#1205).
- **Accuracy.** With each of the 118 full solves from D = 74 to 215 left out in turn, the fit predicts it within
  1.5×10⁻²³. It matches the six newest solves below D = 3.031 within 0.18 of their errors. Below D = 3.02 it
  extrapolates: at the 58 walk points from D = 3.00915625 to 3.0109375 it lies 3.2×10⁻⁵ to 8.9×10⁻⁵ below the solves,
  within its own fit uncertainty there but far outside the solves' errors (#1206).
- **Its error bar.** The gap between the 49- and 57-term fits understates the leave-one-out error near D = 200, by 3.7
  in rms, so the formula failed its registered test (105 of 118 within three times that gap, against a 95% bar). It is
  used anyway, because the fit it replaced, made before most of those solves existed, misses them by far more than
  their errors (#1206). Take the leave-one-out misses as its error there.
- **What it is not.** It is a fit, not a law. ρ is the series' continuation onto the cut, which the series does not
  determine, and neither is Δ(3): the two fits give 1.47 and 1.99 there. The integral states the analytic structure the
  series assumes: Δ is analytic in D everywhere except on that cut, with a finite limit at D = ∞. Taylor discs along
  the real axis agree with that structure ([notes/TAYLOR_DISCS.md](notes/TAYLOR_DISCS.md)). An independent computation
  of the jump across the cut would give Δ with no fit, and #1232 is building one.

The earlier 29-term fit on the cut [−7, 3] (`hp/data/formula_cut.json`), with its planted tests, is in
[notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md).

An independent double-double computation ([below](METHODS.md#how-the-points-are-computed)) agrees with the formula to
2.7×10⁻⁹ or better on 8.25 ≤ D ≤ 21, 7.5×10⁻⁹ up to D = 30, and 5.8×10⁻⁸ from there to
D = 61, which the fit never saw.

It also shows that the f64 points at D ≈ 8–10, which use 23 Fourier modes in time, sit up to 4×10⁻¹⁰ above the true
values. The excess is 1.3×10⁻¹¹ to 3.7×10⁻¹⁰ on 8.25–9.9, within 3×10⁻¹¹ on 10–15.2, and about 6×10⁻¹¹ on 15.6–21. So
their quoted 3×10⁻¹¹ was optimistic there. That is below the formula's tolerance and does not change it.

At D = 4 the formula gives Δ = 3.4454524 and γ = 0.3739610, the accepted four-dimensional values
([Relation to published work](#relation-to-published-work)).

Near D = 4 the points themselves set the limit. The solution needs many Fourier modes in time there, and Δ(4) moves by
−4.3×10⁻⁴, −3.4×10⁻⁵ and −2.8×10⁻⁶ from 23 to 31 to 39 to 47 modes. So the points below D = 5 are extrapolations in the
mode count.

Above D ≈ 36 the computed γ scatter by up to 6×10⁻⁵ around both this formula and the power series below, which agree
with each other. The growth-rate solve is not reliable there.

As D → ∞ (ε → 0):

```math
\Delta(D) = a_0 + \frac{a_1 - a_0 b_1}{n} + \cdots \approx 1.6439 + \frac{10.37}{n} + \cdots,
\qquad
\gamma(D) = \frac{1}{2} + \frac{e_1 - f_1/2}{n} + \cdots \approx \frac{1}{2} - \frac{0.758}{n} + \cdots
```

```math
\Delta_\infty = 1.6438937454 \pm 0.0000000030,
\qquad
\omega_\infty = \frac{2\pi}{\Delta_\infty} = 3.822135904 \pm 0.000000007,
\qquad
\gamma_\infty = \frac{1}{2}
\qquad
\text{(estimator ranges, not bounds)} .
```

γ∞ = 1/2 is imposed in both γ fits, whose constant term is fixed. It is not derived there. The evidence for it:

- Unconstrained fits of the f64 γ on D ≥ 8–12 give γ∞ = 0.4996–0.4998.
- The double-double γ pins it much more tightly. `hp/gamma_dd.py` builds the exact growth-mode matrix M(λ) in
  double-double and takes the root of det M(λ), at 67 points, D = 8.25–61 (`hp/data/gamma_dd.jsonl` and
  `hp/data/local/gamma_dd.jsonl`). The values are good to about 10⁻¹² for D = 16–58, and match the f64 values to
  10⁻⁸–10⁻¹². From M = 32 to 48, λ moves by less than the root's resolution, 10⁻¹⁴ at D = 50 and 5×10⁻¹³ at D = 58
  (`hp/gamma_m48_gap.py`, raw I266-mac).
- In free fits in powers of 1/n, λ∞ − 2 (λ = 1/γ) falls by a factor of about 3.5 with each added power. On D ≥ 30 it is
  2.4×10⁻⁴, 6.7×10⁻⁵, 1.9×10⁻⁵, 5.5×10⁻⁶ and (1.6 ± 3.1)×10⁻⁶ (the fit's standard error, its residual scatter taken as
  at least 3×10⁻¹¹) for four to eight powers, with no sign of levelling off
  (`cd hp && python3 gamma_compare.py data/gamma_dd.jsonl data/local/gamma_dd.jsonl`). Fixing λ∞ = 2 fits better with
  the same number of parameters.

So γ∞ = 1/2 to about 5×10⁻⁷, a spread over fit choices and not a bound, and λ = 2 + 3.0324/n − 34.3/n² + … (γ = 1/2 −
0.7581/n + …). The rational γ formula is within 1.2×10⁻⁹ of these points for D ≤ 30 and off by 1.0×10⁻⁷ at D = 61, where
it extrapolates.

1/2 is also the value conjectured in the literature ([below](#relation-to-published-work)). Like Δ∞, it is not fixed at
any finite order of the 1/n expansion
([Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact)).

Δ∞ comes from fits of all the double-double points. The fits, their residuals and the error bar are in
[Is the period analytic in 1/D?](#is-the-period-analytic-in-1d). The f64 points gave 1.64395 ± 0.00008, the centre and
half-width, rounded up, of the range of the limit over fit choices (variable 1/D, 1/(D − 1) or 1/(D − 2), degree 8–11,
from D ≥ 10 or 12 to 30.2, χ²/dof ≤ 1). This formula's own limit is a₀ = 1.643898, 4×10⁻⁶ high, which its fitting range
could not see. The coefficients of one fit are correlated, so they are not physical constants. Only the function is.

**The limit rests on an assumption, which the double-double points now support.** This Δ∞ holds if Δ(D) is analytic
in 1/D at D = ∞. That means no half-integer powers $`n^{-1/2}`$, no $`\log n`$, and no new scale far beyond the
computed range.

The f64 data could not test that. Formulas with those features reproduce every f64 point from D = 4 to 40, fitted and
held out, just as well:

- A series in $`n^{-1/2}`$ gives limits from 1.607 to 1.691, depending on its degree.
- Adding one $`n^{-1/2}`$ or $`\log n / n`$ term to the 1/D series moves the limit to 1.6437–1.6448.
- The rational form with its limit forced to π²/6 or $`\sqrt e`$ fits too. It does so by placing a pole at D ≈ −440 or
  −5900, a slow bend that starts in the hundreds.

All of these agree with the formula above to 10⁻⁵ up to D ≈ 60 and fan out above D ≈ 100. The double-double points up to
D = 61 test it and favour the analytic form strongly. The held-out tests, and why analyticity is still an assumption,
are in [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d).

![Formulas that fit the f64 points, extended to D = 100000; the double-double points rule out all but the analytic ones](solver/extrapolation.svg)

`solver/plot_extrapolation.py` draws the graph. The faded curves are the ones the double-double points rule out.

### Below D = 4 and the limit D → 3

**Δ peaks at D ≈ 3.7557.** The formula is not fitted below D = 4, where Δ(D) turns over. A separate fit for 3 < D ≤ 4 is
below.

| source | D of the maximum | Δ there |
|---|---|---|
| double-double points at D = 3.70–3.80 (M = 80; `cd hp && python3 lowD_max.py`) | 3.755725 | 3.46677169 |
| the 47-mode f64 points | 3.75570 | 3.466774 |
| the rational formula, extended outside its range | 3.75558 | 3.466781 |

The double-double maximum's spread over the fits is 10⁻⁶ in D and 6×10⁻⁹ in Δ, and the M = 80 truncation is about 10⁻⁹.
It agrees with Ecker, Ecker, Grumiller & Jechtl 2026 ([below](#relation-to-published-work)). The f64 value is 2×10⁻⁶
high, the size of those points' bias there. The converged values below D = 4 are in [notes/LOW_D.md](notes/LOW_D.md).
The continuation below D = 3.4 is in [notes/LOW_D.md](notes/LOW_D.md), section 11, with its runs, node changes and
resolution steps and the figures hp/lowD.svg, hp/lowD_errors.svg and hp/lowD_sqrt.svg. The figures' scripts and the
numbers they print are listed in [notes/LOWD_FIGURES.md](notes/LOWD_FIGURES.md).

![Below D = 4: every double-double value of Delta and gamma so far against the sqrt(D - 3) formula, and how much Delta moves when the tau resolution is raised](hp/lowD_values.svg)

**All our values below D = 4.**

- **Where they live.** The best value per D is a row of [`hp/data/delta_all.csv`](hp/data/delta_all.csv)
  ([Values](#values)), with source `lowD-M<M>` and, as its error, the change from the next lower τ resolution M.
  `hp/export_lowD.py` collects every converged double-double record below D = 8.25, one per D and M with γ where
  computed, and `hp/plot_lowD_values.py` draws them. Rerun `hp/export_lowD.py`, `hp/export_dd.py` and
  `hp/export_delta_all.py` as runs land. The tilted-chart rows (#1153, D = 3.00884375–3.043) are in
  [`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv), built by `hp/export_tilted_lowD.py` from the
  raw-data repository. They are not in `delta_all.csv`.
- **Left panel:** Δ at the largest M at each D. A point is filled where the two largest M agree to 10⁻⁸, hollow where
  they do not yet. All 42 points of the double-double table are filled. Of the 103 points of the tilted march, at
  D = 3.00884375–3.043, four are: D = 3.026, 3.028, 3.0425 and 3.043.
- **Every point at D ≥ 3.04315** lies within 1.9×10⁻⁵ of the √(D − 3) formula below. The six lowest, at
  D = 3.04315–3.045, are off by 1.1–1.9×10⁻⁵, and the rest within 8×10⁻⁶. The tilted points below lie under it, by
  2.0×10⁻⁵ at D = 3.043, 4.1×10⁻⁵ at 3.04, 2.5×10⁻⁴ at 3.03 and 1.2×10⁻³ at 3.02, outside the range it was fitted on.
- **Middle panel:** γ, from the exact growth-mode matrix at the largest M.
- **Right panel:** how much Δ moves when M is raised. The step from M = 80 to 96 grows a hundredfold from D = 3.7 to
  3.4, while M = 96 → 128 stays at 1–2×10⁻⁹ down to D = 3.4. The tilted march's step from M = 320 to 384 is
  1.0×10⁻¹⁰ at D = 3.043, 4.0×10⁻⁹ at 3.028 and 1.4×10⁻⁸ at 3.024.

**A formula for 3 < D ≤ 4** (`hp/lowD_formula.py`). It is fitted to Ecker, Ecker, Grumiller & Jechtl's published values
for 3.046 ≤ D ≤ 4, which are not included here. They are read from a shallow clone of their repository beside the
checkout (0.5 GB): `git clone --depth 1 https://github.com/EckerChristian/CriticalSpacetimeCrystal ../ecc`, then
`python3 hp/lowD_formula.py ../ecc`. The variable that works is s = √(D − 3):

```math
\Delta \approx 1.752403 + 2.486429\,s + 8.257623\,s^2 - 29.245836\,s^3 + 44.944706\,s^4 - 45.106964\,s^5 + 30.660868\,s^6 - 12.653060\,s^7 + 2.349289\,s^8 ,
```

```math
\gamma \approx 0.081437 + 0.285158\,s + 0.634589\,s^2 - 1.439299\,s^3 + 1.261792\,s^4 - 0.547493\,s^5 + 0.097777\,s^6 .
```

- **Fit:** it fits those points to 8×10⁻⁶ (Δ) and 10⁻⁶ (γ).
- **Held-out check:** it matches our own double-double values at D = 3.15–4 (Δ; γ at 3.7–4), which the fit never saw,
  to 8×10⁻⁶ (Δ) and 10⁻⁷ (γ).
- **Alternatives:** on points held out of the fit, a polynomial in D, a form with ln(D − 3), or a single power of
  (D − 3) times a polynomial, with as many terms, misses by 10 to several hundred times more.
- **What it is not:** a law. It is an interpolation, and the value at D = 3 is not determined (Δ from 1.72 to 1.80 and
  γ from 0.07 to 0.44 as the degree changes). So it says nothing about Ecker et al.'s conjecture that Δ and γ go to 0 as
  D → 3.

![The limit D -> 3: our finite intercept against Ecker et al.'s power law, with their D = 3.05 value, Bland's cited D = 3.02 point and the T100 point, full range and the zoom below D = 3.0625](hp/lowD_limits.svg)

**The two readings of D → 3** (`hp/plot_lowD_limits.py`; their side from `hp/data/published_lowD_limits.json`). Ecker
et al. fit their own values to a power law, Δ ≈ 3.88 (D − 3)^0.15, with 0.15 read as a lower bound, and a scaling
argument of theirs gives an exponent near 0.3. Both send Δ to 0 as D → 3⁺.[^5] Our polynomial in √(D − 3) keeps a
finite Δ(3). Where they part:

| D | our polynomial | their power law | exponent 0.3 |
|---|---|---|---|
| 3.04375 (the T105 leg, M = 384, Δ = 2.436459) | 2.4364 | 2.4265 | 2.3826 |
| 3.02 | 2.20 | 2.16 | 1.88 |
| 3.005 | 1.96 | 1.75 | 1.24 |

We now have a point at 3.02: Δ = 2.2033 (M = 320, not yet resolved). It lies 0.046 (2.1%) above their power law
and 0.32 (17%) above the exponent 0.3. Bland's thesis (2007) has one evolution below the sonic closing: at D = 3.02,
Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042 (Table 4.4). It lies 0.12 below our Δ(3.02), 5.0 of his error bars, and
above the closing his values agree with ours within 1.7 of his error bars
([notes/LOW_D_BELOW.md](notes/LOW_D_BELOW.md)).

![The local exponent (D - 3) Delta'/Delta below D = 3.3: our points rise to 0.163 near D = 3.1 and fall to 0.072 at 3.0089, while a power law would hold it constant](hp/lowD_logslope.svg)

**The local exponent already separates them** (`hp/plot_lowD_logslope.py`, its table from `hp/lowD_logslope.py`). A
power law Δ = c (D − 3)^α holds the local exponent (D − 3)Δ′/Δ at α for every D. Ours is not constant:

- it rises to 0.163 near D = 3.1 and falls to 0.072 at D = 3.008859375. It lies below the 0.15 that Ecker et al. read as
  a lower bound at every point from D = 3.049 down;
- the √(D − 3) formula follows it to 6.8×10⁻³ and sends it to 0, as about 0.71 √(D − 3);
- a power-law limit of 0.15 or more needs it to turn back up. It does not: it keeps falling to D = 3.008859375, and the
  measured 0.1442 at D = 3.04275 and 0.1410 at 3.0394 are within 2×10⁻⁴ of the formula's 0.1443 and 0.1412.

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
| ∞ | 1.6438937454 ± 0.0000000030 | 1/2 (free fits: to about 5×10⁻⁷) |
| ∞, full solves | 1.643893745125357513722869 ± 5.9×10⁻²⁴ | |

**Every value of Δ** we computed, from D = 3.04315 to 5×10⁴, is in [`hp/data/delta_all.csv`](hp/data/delta_all.csv), one
row per D. Each row has Δ in up to four parts (their sum is the value), the kind of computation, an error estimate and
what that estimate is, a published value at that D where one exists (with our Δ minus it), and the source run and state
in the [raw data](REPRODUCE.md#raw-data). The tilted-chart rows below D = 3.04315 are in
[`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv). Every published value, including Ecker, Ecker and
Grumiller's table to D = 200[^23], is compared with ours in
[`hp/data/delta_published_compare.csv`](hp/data/delta_published_compare.csv). The published values for the other matter
models ([below](LARGE_D.md#other-matter-at-large-d)) are in
[`matter/published_values.csv`](matter/published_values.csv), each with a link to its paper, and are compared with ours
in [`matter/published_compare.csv`](matter/published_compare.csv).

The kinds of computation are:

- the full system in double-double (D ≤ 67.77) or quad-double (67.74–73);
- the pinned double-double runs after one full-system step (67.77–73.27);
- the large-D chain from 74. The chain holds harmonics 5–13 of p1 on a fit of the full-system states (kind chain_fit).
  It agrees with the 1/D series of the double-double points to within the series' own spread, to D = 215, where that
  comparison ends. To D = 245.64 its error column is the spread over the fit's degree, where a rerun on the fits of
  degree 6 and 10 reached a D, directly or interpolated in 1/(D − 2) (`hp/export_delta_all.py`,
  [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md), 13.25). Past 245.64 the chain leaves the 1/n series of the next bullet,
  by one smooth term of its discrete system that grows as the system's smallest LU pivot p_min falls. There the error
  column is 4.4×10⁻³⁷/p_min (err_kind "weak pivot"), an envelope of that departure, an estimate, not a bound
  ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "The chain past the comparison frontier"). From D = 216.13 to
  259.9 its 190 rows are replaced, by full solves at D = 216.13, 228.13, 245.64, 253.068, 255.055, 256.569, 258.068 and
  259.8994 and by the ladder fit's value at the other 182 (two bullets down); the chain's rows stay in
  `hp/data/delta_replaced.csv`. From D = 74 to 215 full solves (next bullet)
  replace all of its rows; at D = 166, 167, 170–172 and 176 the full solve is at M 64, since the one at M 48 missed its
  error target.
- full solves of the whole system at one D each (kind direct), from D = 74 to 5×10⁴, in quad- and octo-double, with
  the metric function set by the momentum constraint as in Gundlach's construction[^3] (form S). Their error column
  is an error sum, a first-order estimate up to the released harmonics and an extrapolated tail past them, no bound
  (err_kind "ladder err_sum"), 4.7×10⁻²⁶ to 2.1×10⁻²⁵ on the 20 solves of the fit below, 2.5×10⁻²⁵ at D = 3.2×10⁴ and 2.2×10⁻²⁵ at
  D = 5×10⁴, 9.9×10⁻²⁵ to 9.9×10⁻²⁰ on the 156 from D = 74 to 215, and 3.6×10⁻²² to 2.4×10⁻²⁰ on the ten from D = 253.07 to 267 (2.6×10⁻²⁰ at D = 245.64, 5.6×10⁻²⁰ at D = 228.13 and 5.3×10⁻²⁰ at D = 216.13). Four held the high harmonics instead
  (err_kind "held bias"); the ladder fit's value replaces three of them, at
  D = 400, 2828.43 and 5656.85, and the one at D = 1414 stays, the fit's coverage check failing there
  ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the ladder fit's value at the 34 rows of D = 217.13 to 245.14, at the 8 weak-pivot rows of D = 246.26 to 249.87,
  at the 7 of D = 250.17 to 252.61, at the other 133, D = 253.21 to 259.899, at the 12 series rows, D = 260 to 390, and
  at the three held-bias rows (kind ladder_fit): the central of 12 analytic fits in 1/D to the 23 full solves of D = 250
  to 3.2×10⁴ (`hp/i1087/predict.py`). Its error column is the fit's E, 7.0×10⁻²⁰ to 3.6×10⁻¹⁸ (err_kind "ladder fit"):
  the half range of the candidates times a factor calibrated on planted truths, an estimator conditional on Δ analytic
  in 1/D. The ten full solves from D = 253.07 to 267 differ from it by at most 1.9×10⁻²². The two at D = 253.068 and
  256.569 were held out, with the bar |direct − fit| ≤ E written before each run. The full solve at D = 245.64, below
  the fit's lowest record (D = 250), lies 1.6×10⁻²¹ from it (0.6% of E = 2.8×10⁻¹⁹), and the 15 rows from D = 246.26 to
  252.61 lay 0.04 to 0.50 of their own error from it. The full solves at D = 228.13 and 216.13 lie 4.4×10⁻²⁰ and
  2.1×10⁻¹⁹ from it (0.032 and 0.052 of E = 1.4×10⁻¹⁸ and 4.0×10⁻¹⁸), and the 34 rows between lay
  0.008 to 0.115 of their own error from it (their error was 2.9×10⁻¹¹ to 4.0×10⁻¹¹); the fit is not used below D =
  216.13. At D = 330, one of the 12 series rows, a full solve lies 1.6×10⁻²³ from the fit (0.077 of E = 2.1×10⁻²²). At
  the 12 series rows E is 1.3×10⁻²³ to 7.0×10⁻²⁰, where their error column is 9.75×10⁻¹¹ to 2.71×10⁻¹⁰, and they lie
  at most 0.08 of that error from the fit. The held-bias row at D = 5656.85 lies 1.06 of its own error from it (that
  error is 6% short), the one at D = 2828.43 0.88 of its own ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the 1/n series fitted to these rows up to D = 245.64 (track C), every 10 from D = 260 to 390 where no full solve was
  made (kind series). No row of that kind is left: the ladder fit's rows replace them, and
  `hp/data/delta_replaced.csv` keeps them.

How the held harmonics' bias was found, removed and measured is in [notes/BIAS.md](notes/BIAS.md).
The file is built from a pinned raw tree: the raw-data repository at a4f16c63 with the later folders the exports read
laid over it, which `bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned` makes (2.0 GB).
`cd hp && python3 export_delta_all.py ../../raw-pinned` rebuilds the file, and `--verify` checks every row against
its source.

Where the values in the table come from:

- **Δ for D = 10–60** is double-double, interpolated to 10⁻¹⁴ from that file's double-double rows where D is not itself
  a computed point.
- **Δ and γ for D = 5–8** are double-double, from the run T79 (M = 48, 22 points from D = 8.25 down to 4 in steps of
  0.25, records `hp/data/lowD_dd_t79.jsonl` and `hp/data/lowD_gamma_t79.jsonl`). The
  change from M = 48 to 64 is 8.7×10⁻¹² at D = 5, 3×10⁻¹⁴ at 6 and 10⁻²⁰ at 8. The values at D = 5–7 are now
  M = 96 values, 5.2×10⁻¹⁴ or less from M = 64's. γ is quoted to 10⁻⁹, its M = 48 value.
- **D = 4** is from the low-D double-double runs (M = 192, [notes/LOW_D.md](notes/LOW_D.md)).
- **γ for D = 10–60** is double-double, a computed point at D = 10, 12 and 15 and interpolated elsewhere, given to the
  digits the interpolation supports.
- **γ(70), γ(100) and γ(1000)** extrapolate the double-double λ = 1/γ with λ∞ = 2 fixed, to within 1.3×10⁻⁶ over fit
  choices (`cd hp && python3 values_table.py`).
- **Δ(70) and Δ(100)** are extrapolations that every model fitting the double-double points agrees on, to 10⁻¹¹ and
  2×10⁻⁸, the half-integer series included.
- **Δ(1000)** is a full solve (kind direct). **γ(1000) and D = ∞** assume analyticity in 1/D. The half-integer
  series differ there by 3×10⁻⁶ and more. The second ∞ row is the full solves' limit
  ([Is the period analytic in 1/D?](#is-the-period-analytic-in-1d)).
- **Δ for D = 250–400** is the 1/n series fitted to the rows up to D = 245.64 (track C, `hp/track_c.py real`): 1.684955205947
  ± 8.70×10⁻¹¹ at D = 250, 1.678171015413 ± 1.45×10⁻¹⁰ at 300 and 1.669658064102 ± 2.86×10⁻¹⁰ at 400. Its limit,
  1.6438937452 ± 2.66×10⁻⁹, lies inside the Δ∞ above. Each bar is a spread over fit choices, calibrated on planted
  functions. It is not a bound, and it is conditional on Δ being analytic in 1/n below D = 245, up to exponentially
  small terms ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "Track C"). The full solves at D = 250, 300 and 400 lie
  inside these bars, and the full solves' Δ∞ inside the limit's.

The physics figure below and the candidate test use these values. The double-double points behind them are described in
[How the points are computed](METHODS.md#how-the-points-are-computed).

### What the numbers mean physically

![e^Δ, the fine-tuning per echo and the strength of the field and its gravity, from D = 4 to D = infinity](solver/physics.svg)

The same two numbers, read as physics (`solver/plot_physics.py`):

- **Each echo is a factor $`e^{\Delta}`$ smaller than the last.** The factor is 31 at D = 4, 12 at D = 10 and 5.2 at D =
  ∞. In higher dimensions the echoes come closer together in scale.
- **One more echo costs $`\Delta/(\gamma\ln 10)`$ digits of fine-tuning.** A collapse whose initial strength p is tuned
  to $`\lvert p - p^*\rvert`$ makes about $`\gamma\ln(1/\lvert p - p^*\rvert)/\Delta`$ echoes before it either forms a
  black hole or disperses. So each extra echo needs $`\lvert p - p^*\rvert`$ smaller by $`e^{\Delta/\gamma}`$, which is
  4.0 digits at D = 4, 2.4 at D = 10 and 1.43 at D = ∞.
- **The field and its gravity weaken as D grows.** The centre slope of the field falls like $`2.72/\sqrt n`$, and the
  departure of spacetime from flat at the centre like 3.65/n (double-double solutions, D = 20–60). At D = ∞ the echo is
  a free wave on flat space, which on its own cannot echo (Proposition 2). The selection of Δ is gravity's doing even
  there ([Large D](LARGE_D.md#large-d-what-the-1d-expansion-can-and-cannot-see)).

The phenomenon is the same at every D ≥ 4, with the same echoing structure, a smooth Δ(D), and one unstable mode as in
four dimensions. The single mode is assumed here, since only that mode's growth rate is computed and not the full
spectrum. Only the numbers change.

**A second scalar field adds no unstable mode** ([notes/GHOST_ADMIXTURE.md](notes/GHOST_ADMIXTURE.md)). Add a second
massless scalar ψ that vanishes in the critical solution, either a ghost or an ordinary field. At linear order its
perturbations do not act back on the metric, and they obey the wave equation on the critical spacetime, the same for
either sign. A growth rate with Re λ > 0 would be a second unstable mode of the critical solution.

An argument-principle count of the test field's growth rates (`hp/modecount_test.py`, edges refined until their
verification adds nothing) finds only the exact zero λ = 0, the rotation of the background's own field into ψ. This is
numerical evidence, and it covers:

- D = 8.25, 16.76, 30.07 and 45.05, for −0.06 < Re λ < 6.18 and |Im λ| < 1.5ω, in two node layouts each. The boxes reach
  −0.15 and 6.70 at some D.
- D = 4 near the imaginary axis (−0.114 < Re λ < 0.193, |Im λ| < 6.38), in the second of two layouts.

The first layout at D = 4 showed zeros with Re λ > 0 that the second does not, artifacts of that discretization. The
real decaying mode at λ = −0.3651 is in both.

An earlier figure of the echo over several periods (the centre slope at D = 4, 10, 20 and 60, `solver/echo.svg`) is
in [notes/SOLVER_HP.md](notes/SOLVER_HP.md).

### Closed forms tested and excluded

Nine constants were tried as the limit, first on the f64 points and then on the double-double points. Five are constants
that a product search placed inside the window of the f64 estimate, where about nine such coincidences are expected by
chance in that search. Four are classical constants. None of them passes the second test. So none of them is Δ∞, given
that Δ is analytic in 1/D, which the double-double points support ([below](#is-the-period-analytic-in-1d)).

The closest sits 1.3×10⁻⁵ from the limit, about 840 times its uncertainty, and forcing any of them makes the fit predict
the unseen points at least 100 times worse.

Nor is Δ∞ a product of two of the listed constants with rational prefactor i/j (i, j ≤ 12) and exponents ±1/2, ±1, ±2.
None of those 514 332 expressions lies in the double-double window. About 0.02 would be expected by chance, so this null
has little power.

At eight known digits no integer-relation search could support a closed form. Whether Δ∞ has one is open
([notes/REFEREE_SIM.md](notes/REFEREE_SIM.md) §4), and the D → ∞ limit of the equations is the way to find out.

The candidate closed forms tested, the table, the influence function and the search are in
[notes/CLOSED_FORMS.md](notes/CLOSED_FORMS.md).

### Relation to published work

This comes from a literature search (October 2026). The references are in [Further references](#further-references) and
the footnotes.

<details>
<summary>Point by point: D = 4, the maximum below 4, D = 5, below 4, large D, earlier formulas, the large-D theory</summary>

- **D = 4.** The published values are Δ = 3.445452402(3) (Martín-García & Gundlach, PRD 68, 024011 (2003); see also
  Gundlach, PRD 55, 695 (1997)) and γ = 0.373961 ± 10⁻⁶ (Ecker, Ecker, Grumiller & Jechtl 2026, who also give Δ =
  3.445453). The formula's 3.4454524 and 0.3739610 agree to about 10⁻⁸ and 10⁻⁷. The double-double solver gives Δ =
  3.4454524022278213499715 at M = 192 τ points on 15 shooting nodes. The changes from M = 80 to 96, 128, 160 and 192 are
  −1.3×10⁻¹¹, −9.0×10⁻¹⁴, −2.8×10⁻¹⁸ and +1.1×10⁻²², and the last is the error estimate, an estimator and not a bound
  (`hp/data/lowD_highM/lift_D4_points.jsonl`).
- **The maximum below D = 4.** Ecker et al. 2026, Eq. (70), give D = 3.755726 ± 10⁻⁶, Δ = 3.466772 ± 10⁻⁶. The
  double-double points here give D = 3.755725, Δ = 3.46677169, in agreement within their ±10⁻⁶.
- **D = 5: a resolution effect in the published value.** Ecker et al. 2026 give Δ = 3.22176, γ = 0.41322, which are
  5.8×10⁻⁵ and 9.3×10⁻⁵ above the values here.
  - Our Δ(5) = 3.2217019446 comes from two independent codes, which agree to 2×10⁻¹⁰ (`hp/compare/dd_D5.py`, log in
    `hp/compare/dd_D5.log`). They are the f64 solver at 31, 39 and 47 Fourier modes, extrapolated geometrically in the
    mode count (3.221701945 ± 7×10⁻¹¹, the size of that extrapolation step, an estimate and not a bound,
    `solver/data_all.py`), and the double-double solver at M = 48 and 64 collocation points (3.22170194461806,
    3.22170194462672), which agree with each other to 10⁻¹¹. The f64 value lies 1.5×10⁻¹⁰ above the M = 64 value,
    about twice its estimate.
  - Their published data ([github.com/EckerChristian/CriticalSpacetimeCrystal](https://github.com/EckerChristian/CriticalSpacetimeCrystal), compared by `python3 hp/compare/cmp_ecker.py ../ecc` on the clone above) show their D = 5 value still moving by −1.66×10⁻⁴ between 256 and 512 modes, toward ours. That is in the range above D ≈ 4.8 where their paper notes that the light-cone expansion order has to be increased.
  - Their offset from our values grows smoothly with D, from 2.7×10⁻⁷ at D = 4 to 5×10⁻⁴ at D = 5.5. The first is within
    their stated ±10⁻⁶, and ours matches Martín-García & Gundlach to 7×10⁻⁹ there.
  - Their γ list has no points for 4.79 < D < 5.49, the range where they report that their perturbation method fails. So
    their γ(5) is not a direct computation in the published data. Ours, 0.41312694 (stable to 10⁻⁷ across resolutions),
    agrees with Bland & Kunstatter's 0.4131 ± 0.0001.
  - There is no difference of convention, since at D = 3.7 the two agree to 8×10⁻⁸.
- **Below D = 4.** The double-double solver gives Δ(3.7) = 3.46520048 ± 3×10⁻⁸ and γ(3.7) = 0.34865019 ± 8×10⁻⁸,
  converged in the τ resolution (48, 64 and 80 points) and in the node layout ([notes/LOW_D.md](notes/LOW_D.md)). Its
  first node is moved to x = 0.005 and its last to 0.8, because the series there converge ever more slowly as D falls.
  Ecker et al. (2026) give 3.4652005 and 0.3486503 there. The f64 points below D = 4 (47 Fourier modes) are 2–5×10⁻⁶
  high in Δ. At D = 3.5 the double-double solver gives γ = 0.3223856, which moves by 3.8×10⁻⁹ from M = 96 to 128 in τ,
  in agreement with Ecker et al.'s 0.32239 and not with Bland et al.'s 0.349 ± 0.003. The modes needed grow from about
  73 at D = 4 to about 110 at 3.5 and several hundred near 3.05. At D = 3 the scalar decouples from gravity in these
  equations, so the family cannot reach a regular D = 3 limit.
- **Large D.** Ecker, Ecker & Grumiller (2026) and Ecker et al. (2026) conjecture Δ → 0 as D → ∞. Bland's 2007 PhD
  thesis (University of Manitoba) hypothesizes Δ∞ = 5/2, which the data exclude (Δ(14) = 2.29 and decreasing). The
  double-double points give a finite Δ∞ ([The formula](#the-formula)) if Δ is analytic in 1/D. Up to D = 61 they show
  no sign of a turn toward 0, but they cannot exclude non-analytic behaviour beyond the data. γ∞ = 1/2 agrees with the
  conjectures there, and it is not new.
- **Earlier formulas.** No earlier formula for Δ(D) was found ([notes/LIT_REVIEW.md](notes/LIT_REVIEW.md), addendum).
  - For γ, Bland et al. (2005) fitted γ ≈ 0.466(1 − e^{−0.408 D}) on 3.5 ≤ D ≤ 14, a different form whose limit, 0.466,
    is not 1/2.
  - Sorkin and Oren (2005) read their D ≤ 11 values as γ reaching a maximum and Δ a minimum around D = 11–13. The points
    here show neither, as Δ decreases and γ increases monotonically to D = 61.
  - Emparan and Herzog's review fits the published values by γ ≈ ½(1 − 1/D) (RMP 92, 045005 (2020), Sec. X.3). At D =
    20–60 it misses the values here by 1.3–3.1×10⁻³, and its large-D deficit, 1/(2D), is two-thirds of the computed
    0.758/(D − 2) (raw `I200-mac/identity_check.py`, #200).
  - Taves and Kunstatter (2011) give values for D = 4–8 without a formula.
  - Kol's 2π/Δ = √((10 − D)/(D − 2)) (2005) is for the black-string merger, not for scalar collapse.
  - The rational formula here is an empirical fit, a ratio of polynomials with 11 fitted coefficients for Δ and 9 for γ,
    not a law derived from the equations. What it adds is one function for all D ≥ 4 that matches the points to their
    precision and predicts the double-double points it never saw up to D = 61.
- **The large-D theory.**
  - Ecker, Ecker & Grumiller 2026 already have that at leading order any periodic profile with any period solves the
    equations (Proposition 1).
  - Donninger (2008) analysed the free wave equation in similarity coordinates in 3+1, which contains the D = 4 case of
    Proposition 2. Its light-cone coefficient follows from Gauss's connection formula once the mode equation is
    recognised as hypergeometric.
  - Proposition 4 is an instance of standard late-order (Dingle) analysis.
  - The inner equations are, up to a change of variables, Rozali and Way's leading-order large-D system (2018), whose
    heat-equation character they noted. Proposition 5 is the discretely self-similar counterpart of their estimate γ =
    1/2.
  - Ecker, Ecker & Grumiller's next-to-leading-order condition is discussed next.

</details>

#### Relation to Ecker, Ecker & Grumiller

Ecker, Ecker & Grumiller (PRL 136, 191401 (2026), [arXiv:2601.14358](https://arxiv.org/abs/2601.14358)) use the same gauge in their large-D expansion. Their f = α/a is our c, with f = 1 at the self-similarity horizon x = 1 for all τ. At leading order they find the same freedom as Proposition 1, which is any periodic profile $`\beta(\tau) = \Pi(0,\tau) \approx \sqrt{2/n}\,F(\omega\tau)`$, with any period. At next order they require f ≤ 1 near the horizon at the zeros of β, which gives β'' + 3β' = 0 there (their Eq. (20)). In our variables that is ω²F'' + 3ω F' = 0 at the zeros of F.

The inequality f ≤ 1 holds for every regular solution, whatever the period. From $`x b_x = b(p^2+m^2) - (n-1)b(b-1)`$
with b(0) = 1, b can never drop below 1, since at b = 1 the slope is p²+m² ≥ 0. Then $`x c_x = (n-1)c(b-1) \ge 0`$, so c
≤ c(1) = 1. Its apparent violation at next-to-leading order comes from truncating a perfect square in a window of width
O(1/n) around each zero. In the formal family of Proposition 1,

```math
b - 1 = 2\varepsilon^2x^2F(\theta-\delta\theta)^2 + 2\varepsilon^4\omega^2x^4F'^2 + \ldots, \qquad \delta\theta(x) = -\varepsilon\omega x^2\,\frac{3F'+\omega F''}{2F'} .
```

Their next-to-leading-order term is the cross term, which shifts the field's zero. The square term arrives one order
later. The discriminant 16ω²x⁶F'⁴ is positive for every F and ω. The double-double solutions bear this out:

- They are far from Eq. (20). The ratio (ω²F''+3ω F')/(3ω F') is 0.98–1.06 at D = 12–60, since F is nearly antisymmetric
  about its zeros.
- The zero line of p - m tilts as δθ(x) predicts. Measured over predicted at x = 1 is 0.69, 0.78, 0.84, 0.88 at D = 20,
  30, 45, 60, and the agreement is about 1% for x ≤ 0.3.
- The maximum of c at the centre approaches 1 - (ε³/2) ω²F'², their Eq. (22) in this scaling. The ratio rises from 0.36
  to 0.86 from D = 20 to 60.

So Eq. (20) does not select Δ, and Proposition 1 stands. Lai and Wen ([arXiv:2610.04960](https://arxiv.org/abs/2610.04960)) adopt the same next-to-leading-order condition as selecting the period, and the argument above applies to that use too.

Their conjecture Δ → 0 comes with no rate. Fitted on 10 ≤ D ≤ 45 and compared with 45 < D ≤ 61:

- A power-law approach to 0 ($`D^{-p}`$ times a series in 1/D, p ≥ 0.01) misses the held-out points by 6×10⁻⁸ or more,
  against 7×10⁻¹³ for the analytic series.
- A series in $`1/\ln D`$ with zero limit misses them by 1.3×10⁻¹¹ and still gives Δ ≈ 0.88 at D = 10³⁰.
- Adding a $`c/\ln D`$ term to the analytic series gives c ≈ 4×10⁻⁷ and leaves the limit at 1.6438937.

A power-law approach to 0 is excluded. A logarithmic one is disfavoured but cannot be excluded from D ≤ 61 alone.
Scripts: [`solver/eeg20/`](solver/eeg20/).

Their supercritical branch and its continuously self-similar checks are in
[notes/SUPERCRITICAL.md](notes/SUPERCRITICAL.md).

### Is the period analytic in 1/D?

Yes, as far as the points up to D = 61 can tell. Each model below is a polynomial in one variable, fitted at 60 digits
on the cleaned double-double points 10 ≤ D ≤ 45 (or ≤ 37.5) and compared with every point above, up to D = 60.1, which
it never saw. The table and the figure use the points up to D = 60.1, the data when they were made
(`hp/dd_fits_mp.py 10 45 --clean --dmax=60.1`, and `10 37.5 --clean --dmax=60.1` for the fourth column, on today's
file). The 94 points above 60.1, solved to a looser tolerance, are tested separately. They lie within 2.6×10⁻¹⁵ of the
degree-18 fit on D ≤ 60.1 (checks table above). The 342 points above D = 61.03 are not held out: they enter the 48 fits
of Δ∞ below.

![How well each model predicts double-double points it never saw](hp/heldout.svg)

| Model | max residual on 10 ≤ D ≤ 45 | worst error on 45 < D ≤ 60.1 | fitted on D ≤ 37.5: worst error up to 60.1 | limit |
|---|---|---|---|---|
| 1/D, degree 16 | 4.1×10⁻¹⁵ | 5.6×10⁻¹³ | 4.2×10⁻¹¹ | 1.64389375 |
| 1/D, degree 18 | 4.1×10⁻¹⁵ | 1.6×10⁻¹² | 1.4×10⁻¹⁰ | 1.64389377 |
| 1/(D-2), degree 18 | 4.0×10⁻¹⁵ | 3.1×10⁻¹² | 7.7×10⁻¹¹ | 1.64389377 |
| $`(D-2)^{-1/2}`$, degree 20 | 4.0×10⁻¹⁵ | 1.3×10⁻¹¹ | 6.6×10⁻¹⁰ | 1.638 |
| $`D^{-1/2}`$, degree 20 | 3.9×10⁻¹⁵ | 1.4×10⁻¹⁰ | 5.3×10⁻⁹ | 1.556 |

Every model fits its range to the level of the points, so the fit alone decides nothing. The unseen points do.

- Fitted on D ≤ 45, the 1/D series predicts Δ fifteen units of D ahead to 6×10⁻¹³, about 100 times the noise of the
  points. The series in half-integer powers miss by 20 to 250 times more.
- Their limits also jump with the degree, from 1.644 to 1.677 for $`(D-2)^{-1/2}`$ and from 1.64 to 2.63 for
  $`D^{-1/2}`$ at degree 20–24 on the points to D = 60.1. So they give no usable Δ∞.
- Adding one non-analytic term ($`D^{-1/2}`$, $`D^{-3/2}`$, $`\ln D / D`$, $`\ln D / D^2`$ or $`e^{-D/4}`$) to the
  degree-16 series does not degrade the prediction (1.2–3.2×10⁻¹³ at D = 60) and keeps the limit within 1×10⁻⁸ of the
  quoted value (1.643893736 to 1.643893754; these fits end at D = 45, so they are not held to the bar of the fits to D =
  67.77). The term's coefficient is not determined, since $`D^{-1/2}`$ gets 3×10⁻⁵ at degree 14 and 6×10⁻⁷ at degree 16
  (`hp/dd_fits_mp.py 10 45 --clean --mixed --dmax=60.1`).

The transseries test and the data range of these fits are in [notes/DINF_FITS.md](notes/DINF_FITS.md).

Fitted on all the cleaned points, the power series that fit to the noise are those in 1/D of degree 16–20 and in 1/(D-2)
of degree 18–20 (1/(D-2) at degree 16 leaves 4×10⁻¹³). They fit the points from D = 10 to 61.03 to 4.3×10⁻¹⁵ (8.6×10⁻¹⁵
for 1/D at degree 16, 1.5×10⁻¹⁴ for 1/(D-2) at degree 18). Their limits run from 1.643893744 to 1.643893753 on 10 ≤ D ≤
60.1 (`hp/dd_fits_mp.py 10 1e9 --clean --dmax=60.1`) and from 1.643893745 to 1.643893752 on all 823 cleaned points to D
= 61.03.

The quoted limit comes from 48 fit choices. They vary the model (1/D, 1/(D-2)), the degree (the two lowest that reach
the noise), the lower and upper fit ends (D ≥ 10, 12, 15; D ≤ 65.0, 67.77) and cleaning on or off. Over them the limit
ranges over 1.6438937450–1.6438937506 (`hp/dinf_budget.py`), centred on 1.6438937478. Fitting on D ≤ 45 alone pins it
only to 2.5×10⁻⁷. In synthetic data with a known limit (below) that centre comes out 1.7–2.6×10⁻⁹ too high, 2.4×10⁻⁹ on
average, so the quoted value is the centre less 2.4×10⁻⁹:

```math
\Delta_\infty = 1.6438937454 \pm 0.0000000030 .
```

The bar is an estimator range, not a calibrated error. It contains the planted limit in every graded case of both tests
and the 48-fit range except its top 2.2×10⁻⁹, which is one fit: 1/(D-2) at degree 18 on D ≥ 10, D ≤ 65.0, uncleaned,
the lower of the two degrees used, which the next degree moves by 4.6×10⁻⁹. Its size is set by the length of the fitted
window: the same kind of 24 fits spread 1.2×10⁻⁸ on D ≤ 61.03, 5.5×10⁻⁹ on D ≤ 65.0 and 2.3×10⁻⁹ on D ≤ 67.77. Other
reasonable rules for choosing the fits, or removing the 168 points the runs themselves flag, widened the bar of the fits
on D ≤ 61.03 to 0.7–1×10⁻⁷ ([notes/NUMERICS_REVIEW.md](notes/NUMERICS_REVIEW.md) found it fragile); they have not been
run on the window to D = 67.77.

The analytic form is the natural default. The large-D expansion of the equations has no other scale, and the only
structure the data show is a singularity on the negative D axis, near D ≈ −9 to −11. Nothing in the points up to D = 61
asks for anything else.

But it is not proven. The period is selected by an exponentially small effect that the 1/D expansion never sees, and
Ecker, Ecker and Grumiller conjecture Δ → 0 ([above](#relation-to-ecker-ecker--grumiller)). A proof needs the D → ∞
equations themselves.

A planted-truth test checks that bar ([`hp/planted_dinf_w67.py`](hp/planted_dinf_w67.py), result in
[`hp/data/planted_dinf_w67.json`](hp/data/planted_dinf_w67.json), notes in
[notes/DINF_WINDOW.md](notes/DINF_WINDOW.md)). Synthetic Δ(D) with a known limit was put on the real D grid, the 1199
points, with noise and junk points like the real ones. Five extra structures were added, from a pole far away to a
complex pole pair and a log branch point near the data, plus one term outside the fitted model class. All six plants
(these five and a plain one) went through exactly the same 48-fit procedure, with the pass rules written before the
first run. One seed set the correction and the bar. In the five plants inside the model class the range's centre sits
1.7–2.6×10⁻⁹ above the planted limit, 2.4×10⁻⁹ on average, which is the correction applied above. The bar is the larger
of half the real range and the largest deviation from that average (7×10⁻¹⁰), rounded up to one figure. Two other seeds
were held out, ten graded runs. In all ten the planted limit lies inside the range and the corrected centre lies within
the bar of it, at most 8.6×10⁻¹⁰ away. The four controls fire: the same runs graded against a limit shifted by two bars
and against a tenth of the bar, a grid with one row more, and the plant outside the model class at 10⁻³, which the bar
does not cover.

A second test with a truth not made by the fitting code (the rational formula, with the real data's residual pattern,
with independent noise per band, and with a coherent 3×10⁻¹⁵ added above D = 60.1) puts the planted limit inside the
range in all three, with the centre 3.4×10⁻⁹, −1.6×10⁻¹⁰ and +5×10⁻¹¹ above it
([`hp/review/rv2_planted.py`](hp/review/rv2_planted.py) with `--window=67.767091`). The corrected value is within the
bar of the planted limit in all three, the farthest 2.6×10⁻⁹ from it. The margin is thin, and the offset depends on the
noise structure: the first plant would fall outside the bar without the correction. The bar is conditional on the points
above D = 60.1 being good to about 3×10⁻¹⁵, since a coherent error ten times larger puts the centre 1.8×10⁻⁸ below the
planted limit.

The junk criterion, which is not part of the pass rule, holds in one of the three seeds. The cleaning step misses the
one planted junk point placed at its 10⁻¹⁵ threshold in the other two. That is a limit of the cleaning, not of the bar.

These limits are the Δ∞ quoted in [The formula](#the-formula) and [Values](#values).

**The limit from the full solves.** Full solves of the whole system at one D each (kind direct in
[`hp/data/delta_all.csv`](hp/data/delta_all.csv)) reach from D = 74 to 5×10⁴. [`hp/ladder_fit.py`](hp/ladder_fit.py)
fits those from D = 250 up by a rule fixed on planted truths before any real point was fitted: polynomials in 1/D, 1/(D
− 1) and 1/(D − 2), the degree and the lowest point chosen by nested tests, and the value the median of up to 12
candidate fits. On the 20 solves from D = 250 to 8000, if Δ is analytic in 1/D
([`hp/data/ladder_fit_real.json`](hp/data/ladder_fit_real.json)),

```math
\Delta_\infty = 1.643893745125357513722869 \pm 5.9\times10^{-24} \qquad \text{(an estimator, not a bound)} .
```

- **The bar** is the larger of the candidates' half range and the central fit's propagated data error, times a factor
  F = 2.7 calibrated on planted truths: rational ones, a nearer complex pole pair, a branch point and exponentially
  small terms (run planted_X_s20 of [`hp/i1108/wfit.csv`](hp/i1108/wfit.csv)). It is an estimator, not a bound. The
  value lies inside the bar of the D ≤ 67.77 fits. The fit's residual and leave-one-out checks do not test analyticity
  at the level of the bar: planted c n^(−1/2) and c ln n / n terms that move Δ∞ by up to 1.7×10⁻²¹ pass them
  ([notes/LADDER_BAND.md](notes/LADDER_BAND.md), #1095).
- **The far points.** The solves at D = 10⁴, Δ = 1.644930989750304408592326 (error sum 4.4×10⁻²⁶), and at
  D = 2×10⁴, Δ = 1.644412438391850587614423 (1.8×10⁻²⁵), came after that fit. In the fit of all 22 solves
  ([`hp/data/ladder_fit_real22.json`](hp/data/ladder_fit_real22.json)) each is compared with the prediction of the
  rule run without it. The difference over its spread (the point's error, the prediction's and its truncation) is
  +0.44 at D = 10⁴ and −0.35 at 2×10⁴, against an alarm at 10.
- **All 22 solves** give the same 25 digits, with a bar of 1.9×10⁻²⁴ (F = 3.21, calibrated on that ladder).
- **The solve at D = 5×10⁴**, Δ = 1.644101239472611795919200 (error sum 2.2×10⁻²⁵), is in neither fit.
- **The solve at D = 3.2×10⁴**, Δ = 1.644217945056575517198659 (error sum 2.5×10⁻²⁵), came after
  both fits and is in neither; the ladder band ([Values](#values)) takes it as its 23rd record. The error sums at
  D = 10⁴, 2×10⁴, 3.2×10⁴ and 5×10⁴ are first-order estimates, not bounds, and have no cross-check term (horizon,
  M, machine, kernel): their records carry none.

## Limits and open problems

- **Walls in general.** Every wall met so far was the method's: each moved when the digits, the series or the steps
  changed, and Δ(D) stayed smooth through it. [notes/WALLS.md](notes/WALLS.md) lists them and what they share.
- **The large-D wall.** The double-double continuation stalls near D = 73 in its working layout and near 78 with the
  last node moved toward the horizon. The horizon series' radius of convergence falls with the accuracy of the horizon
  data, R = R₀ + C ln(1/δ)/(n − 1), so Newton needs a guess good to about e^{−0.3 n}, and no predictor from stored
  points supplies it ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md); [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md),
  sections 12–13).
  - An exact Taylor continuation in D (the asymptotic numerical method, with the dimension entered as a jet through the
    kernel) carries the chain past the wall, to D = 259.899 ([ALGORITHM.md](ALGORITHM.md), section 3). It does so only
    with harmonics 5–13 of the centre profile held on a fit of the full solutions. Held on a trend instead, they put Δ
    5×10⁻⁸ to 1.4×10⁻⁷ below the 1/D series by D = 85.7 (section 13.19 there), the bias that the fit removes
    ([notes/BIAS.md](notes/BIAS.md)).
  - **A fold near D = 259.9.** The chain's Taylor series at eight bases from D = 259.26 to 259.67 place a square-root
    branch point of Δ on the real axis, where the branch folds back. D* = 259.903 is the median of the sixteen
    estimates, from 259.900 to 259.905.
    - Δ's exponent there is 0.45 to 0.48 by Dlog Padé, which returns an isolated planted square root
      (`hp/singularity_type.py planted --clean`, which judges the isolated plants; the default also judges the
      contaminated ones and exits 1, as its docstring records), and 0.52 to 0.72 by a ratio fit.
    - From the chain's own Taylor series near the fold, a differential approximant continued around D* and quadratic
      Padé agree on D* = 259.90330382883 and Δ* = 1.6323214210731, on an exponent of 1/2 to 8.9×10⁻¹⁵, and on
      the branch that folds back, the mirror, to 8.0×10⁻⁹ ([`hp/data/fold_mirror.csv`](hp/data/fold_mirror.csv)).
    - A plan made at the state, on a base that did not converge, moves D* by +0.010 to +0.011 at the two bases where it
      was run. Those series miss their own states by 3.2×10⁻⁵, so whether the fold moves with the plan is open.
    - The 1/n series fitted below D = 245 shows nothing there. It would flag a square root of the continuum anywhere
      from D = 259 to 270 with a coefficient above 2.2–2.7×10⁻¹⁰, and the chain's fold has 0.035
      ([`hp/track_c_fold.py`](hp/track_c_fold.py)).
    - So the fold belongs to the chain's discrete system, its resolution and truncations with harmonics 5–13 held,
      not to the continuum as far as the data below 245 show. This is numerical evidence
      ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "Where the series is singular" and "Track C";
      [`hp/data/fold_259.csv`](hp/data/fold_259.csv)).
  - **The order-293 chain's wall near D = 265.08.** With its horizon series at order 293 the chain passes the fold and
    stops at a singularity of its own system near D = 265.078 ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md)). Full
    solves at D = 263, 265.08 and 267 match the full solves' fit to about 10⁻²², within bars near 5×10⁻²⁰. Their
    weakest singular values and Δ's gain vary smoothly through 265.08. Form S with harmonics 5–13 held at the chain's
    values converges from D = 263.60 to 265.2 with no fold. So this wall belongs to the chain's formulation, which
    integrates the metric function along x (form A), and not to the continuum. This is numerical evidence (#1087,
    [`hp/i1087/`](hp/i1087/), raw `I1087-mm5/`).
  - The wall is the digits the horizon block needs, which grow linearly with D, not the horizon series itself. In a toy
    of the horizon's two branches (`hp/horizon_toy.py`), the series keeps the full precision up to D ≈ 200. An integral
    equation from the horizon converges only after its first (D − 4)/2 Taylor terms are subtracted, and shooting outward
    from near the horizon loses about 0.7 digits per unit of D
    ([notes/LARGE_D_LITERATURE.md](notes/LARGE_D_LITERATURE.md), section 1(e)).
  - Integral formulations are the tool for a certified horizon block, a contraction with explicit bounds, not for more
    digits.
- **The analyticity assumption.** Both values of Δ∞, from the points to D = 61 and from the full solves, assume
  that Δ is analytic in 1/D. The points support it
  (held-out predictions, a planted-truth test, a transseries term excluded over a range) but do not prove it
  ([Is the period analytic in 1/D?](#is-the-period-analytic-in-1d), [notes/DINF_FITS.md](notes/DINF_FITS.md)).
- **The limit D → 3.** Our polynomial in √(D − 3) keeps Δ(3) finite, between 1.72 and 1.80 over the fit degrees. Ecker
  et al. read a power law Δ → 0. The readings separate below D ≈ 3.04. The double-double family ends at its sonic
  closing, D ≈ 3.0431, and the tilted-chart march (#1153) continues past it to D = 3.02
  ([notes/LOW_D_BELOW.md](notes/LOW_D_BELOW.md); [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3), the
  limit graph).
- **The proof status.** The selection rule is a conjecture with hypotheses H1–H2 and gaps (a)–(c). The one-harmonic
  theorem B(1) is certified assuming Braaksma's theorem, with a threshold far beyond any computed D (below), so it does
  not yet identify the computed branch ([PROOF.md](PROOF.md), [notes/PROOF_QUEUE.md](notes/PROOF_QUEUE.md)).

![Where the large-D continuation stalls: the step collapse and u times kappa with the predicted crossings](hp/large_d_dropoffs.svg)

The drop-offs of the continuation (`hp/plot_dropoffs.py`). The graph shows where the solver's steps collapse against D,
with the product u·κ of the horizon series that predicts the crossings. The reading is in
[notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md).

What is known about the selection, and what is open:

- **The expansion diverges**, factorially, dominated by ever-higher harmonics, at a rate set by the amplitude and ω.
  That is the setting of exponential asymptotics, where Borel-type remainders carry the selection
  ([notes/INNER_STOKES.md](notes/INNER_STOKES.md), the last section).
- **The weak directions look like the selection, measured.** The Jacobian's near-null directions are F's high harmonics,
  and their singular values fall like n^(−1.6k) in the harmonic k
  ([notes/BEYOND_LIGHT_CONE.md](notes/BEYOND_LIGHT_CONE.md)).
- **F's singularities recede to a finite distance,** so F∞ is likely not entire.
- **The nonlinear late orders are dominated by something else** than the light-cone fast mode, namely an x-independent
  Borel singularity per harmonic that moves toward 0 as the harmonic grows ([proof/B3_borel.md](proof/B3_borel.md) §5).
- **The selection theorem for a truncated model (layer B).** For M harmonics the theorem is reduced to lemmas
  ([proof/C_selection.md](proof/C_selection.md)). For M = 1 the two contraction arguments are certified in ball
  arithmetic: the global continuation of the centre-regular solution, and the inner–outer matching on the matching
  domain, for n ≥ e^{73.89} ([proof/B8_constants.md](proof/B8_constants.md), [proof/B5_inner.md](proof/B5_inner.md)).
  **The one-harmonic selection theorem B(1) is certified, assuming Braaksma's theorem:** for every n ≥ e^{89.75},
  exactly one parameter p_n = (A_n, ω_n/ω∞) in Theorem A's box gives a centre-regular solution, in the light-cone gauge,
  that is analytic across the light cone, and |p_n − p*| ≤ e^{67.84}/n ([proof/B_chain.md](proof/B_chain.md) §15). The
  last links were the light cone itself: the continuation carried up to x = 1 in the exact light-cone gauge (Lemma LC, a
  contraction) and a proof that the outer jump vanishes with its label (Lemma J). "The" solution is unique within a
  neighbourhood of the formal series. Two independent reviews ([proof/P2_review.md](proof/P2_review.md),
  [proof/P2b_review.md](proof/P2b_review.md)) find that it stands as stated. They re-implement B7, Lemma LC and Lemma J
  in other arithmetic, and the first one's seven corrections, now applied, change no constant or threshold. The
  threshold is far beyond any D a solver reaches, so the theorem does not yet identify the computed branch
  ([notes/PROOF_QUEUE.md](notes/PROOF_QUEUE.md), P7). The canonical status, link by link, is C_selection.md §13.
- **The critical exponent, and why γ∞ = 1/2:
  [Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact).** λ = 1/γ is also selected beyond
  all orders. In the inner problem λ = 0, 1 and 2 are exact, from symmetries, and the λ = 2 mode, from the r²-shift of
  the inner heat equation, explains γ∞ = 1/2. The 1/n coefficient 3.0324 is reproduced to 0.3% by the five-harmonic
  O(1/n) inner problem. Open: that λ = 2 is the only unstable mode at D = ∞.
- **For the free complex scalar the critical solution is the real DSS, not the CSS.** The real DSS is critical at every
  D checked, 4 to 67: its imaginary sector, a free test field on the DSS metric, has no growing mode, as Gundlach found
  at D = 4[^3]. Hirschmann and Eardley's CSS keeps a second, oscillatory pair of unstable modes[^24] at every D checked
  up to 80, and at D = ∞, where it is λ = 0.537 ± 7.932i. In their κ-model the CSS can be critical only above a coupling
  κ_c(D) where that pair turns stable[^26]: κ_c = 0.0757 at D = 4, 0.110 at D = 40 and 0.114 at D = ∞
  ([matter/COMPLEX_CRITICAL.md](matter/COMPLEX_CRITICAL.md), [matter/CSS_STABILITY.md](matter/CSS_STABILITY.md),
  [`matter/css_critical.csv`](matter/css_critical.csv)).
- **Open:** the D = ∞ selection rule itself. Without gravity the multiplier is C(n,s) (Proposition 2), asymptotically a
  $`{}_2F_0`$ Stokes constant (the inner problem), and propagation inside the light cone cannot change whether it
  vanishes (Proposition 3). With gravity, their vanishing with three and five harmonics, and without truncation, selects
  ω ever closer to ω∞ (to within 5×10⁻⁵ without truncation, at twenty-two orders), with the measured shape
  ([above](LARGE_D.md#the-inner-problem-at-large-x)). What remains:
  - to converge these further (M = 9 and radius checks of M = 7; the amplitude series beyond its twenty-two computed
    orders across ω);
  - to see whether the harmonic-1 condition lands exactly on ω∞;
  - to prove the working hypothesis that this is the selection rule.

  That would be an equation for ω∞ and F∞ alone, from which Δ∞ would follow to any precision.
- **Checked at D = 30 and 45, and at D = 61 at one resolution: one physical unstable mode.** The zeros of the
  growth-mode determinant were counted by the argument principle, as Hirschmann and Eardley[^24] and Gundlach[^3]
  counted theirs, in −0.08 < Re λ < 6.18 and a full period in Im λ, which holds the growth rates of both symmetry
  sectors ([notes/MODE_COUNT.md](notes/MODE_COUNT.md); at D = 61 also to Im λ = 3.5ω and to Re λ = 12, figure below).
  Besides λ_phys there are only the τ translation (λ = 0) and a gauge mode of the formulation at λ = 1 + ⟨c₁⟩ (a change
  of time coordinate that keeps the light cone at x = 1). That gauge rate equals 4πμ/Δ, with μ Reiterer and Trubowitz's
  parameter[^10], so at D = 4 it is the surface gravity of the self-similarity horizon that Gundlach, Hilditch and
  Martín-García give[^9], 0.6138552748. It rises to 0.97115850 at D = 244.64 and
  tends to 1 as 1 − 7.4165644/n + 107.5086/n² − 1530/n³ (numerical evidence, a fit over D = 20 to 245;
  [notes/MODE_COUNT.md](notes/MODE_COUNT.md) §10). A planted-zero test runs a synthetic determinant through the same
  code and counts what was planted in all 8 cases. A second resolution (M = 48) without the high-harmonic cut found one
  extra pair at D = 30, but on a layout whose centre series barely converged. On a fitted layout the full count is 0 in
  every box (#250, #260). Open:
  - Extra zeros at D = 54, 55 and 61 (not at 45 to 53.8). The M = 48 counts have zeros beyond the expected ones, absent
    at M = 32. At D = 61 there are 24 at the cut 21 and 30 at the cut 23, 8 of them with Re λ between 1.27 and 6.6, so
    possibly growth rates. At M = 48 a pair crosses into Re λ > 0 between D = 54 and 55. At D = 55 and 61 a third
    resolution, M = 40, has extras of its own that are not at M = 48's places, and at M = 64 none of the 11 tested
    positions holds a zero. That is the behaviour of truncation artifacts (notes/MODE_COUNT.md section 5).
  - Lower D with complex λ.
  - Re λ > 6.6.
  - Non-spherical perturbations.
  - Collapses evolved above D = 14 ([#358](https://github.com/nmoinvaz/choptuik-large-d/issues/358)) decide nothing yet. A control at D = 14 missed its γ bar, and above D ≈ 20 the evolution code's near-vacuum response does not converge as the grid is refined. So a continuously self-similar solution (Clark and Pimentel, [arXiv:2504.10590](https://arxiv.org/abs/2504.10590)) taking over the threshold is not excluded.

![Why the critical exponent tends to 1/2: lambda = 1/gamma against 1/(D-2) for 67 double-double points with the fit carried to lambda = 2 at D = infinity, and free fits of lambda_inf - 2 falling with the number of powers](solver/gamma.svg)

**Why γ∞ = 1/2** (`solver/plot_gamma.py`). Left: λ = 1/γ against 1/n for the 67 double-double points, with a fit that
fixes λ∞ = 2, carried to D = ∞, where λ = 2 is exact (the r²-shift symmetry of the inner heat equation,
[GAMMA.md](GAMMA.md)). The dashed line is the leading term 2 + 3.03/n. Right: with λ∞ left free, the fitted λ∞ − 2 falls
about 3.5-fold with each added power of 1/n, toward 0, for three fit ranges.

![Counting the unstable modes: the lambda plane at D = 61 with the counting boxes, zeros and poles, and the real growth rates against 1/D](hp/modecount.svg)

**Counting the unstable modes** (`hp/plot_modecount.py`). Left: the λ plane at D = 61. Each box is labelled with the
winding of det M(λ) around it (zeros minus poles): +1 for the box holding λ = 0, the gauge mode and λ_phys each, 0 for
the rest of the real strip, and −7 for each strip of seven poles (resonances of the horizon series at Im λ = ±ω; the
lower strip is the mirror image of the upper). The grey dots are where det M was evaluated. Right: λ_phys (blue line:
all 67 double-double points) and the gauge rate at the five D where the count was made.

### Further references

Cited above without a footnote:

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

- **Numerics.** Two independent solvers (f64 and double-double) agree where they overlap. Two machines with separate
  builds agree to 7×10⁻¹⁸ rms. An independent review re-derived the solver's equations, re-evaluated its residual in
  200-bit arithmetic and tested the Δ∞ fits ([notes/NUMERICS_REVIEW.md](notes/NUMERICS_REVIEW.md)). Every fit table
  reproduces from the data with the command given next to it.
- **Derivations.** Propositions 1–3 and the inner equations were re-derived by separate agents that had not written them
  (sympy where possible). The inner Stokes multiplier was computed by two implementations that share no code.
- **Against the literature.** The values agree with the published ones at D = 4 and at the maximum of Δ
  ([Relation to published work](#relation-to-published-work)).
- **A referee pass** by an agent that had not seen the work, whose findings were applied.
- **The computer-assisted certificate.** An independent code review re-derived every input of its final test and found
  no error, and narrowed the claim to what is proved ([proof/A_review.md](proof/A_review.md)). A second implementation
  in C++ with CAPD, sharing no integration or test code, confirms it (§10 of [proof/A_certify.md](proof/A_certify.md)).
  Eight deliberately broken versions of the final test fail or pass exactly as predicted
  (`solver/proof/mutation_controls.py`).
- **The Δ∞ error bar.** A planted-truth test with known limits ([above](#is-the-period-analytic-in-1d)).
- **Quoted numbers.** `check_numbers.py` ties more than 800 quoted numbers to their source files, and a self-test shows
  each check would catch a one-digit change.
- **References and novelty.** Every citation was checked against publisher or arXiv records
  ([notes/REF_CHECK.md](notes/REF_CHECK.md)), and every novelty claim against the closest prior papers, read rather than
  recalled ([notes/LIT_REVIEW.md](notes/LIT_REVIEW.md)).

No human expert has reviewed it. The results should be read with that in mind, and corrections are welcome.

## Reproduce

[REPRODUCE.md](REPRODUCE.md) shows how to rerun the headline numbers, and describes the Rust kernel and the raw data.
[METHODS.md](METHODS.md) covers how the points are computed and checked, and [LARGE_D.md](LARGE_D.md) the large-D
theory.

The [Taylor step benchmark](hp/src/fill_bench.rs) compares two ways to store scratch coefficients. hp's default
layout groups each lane vector's orders together so that a Cauchy sum touches fewer memory pages, following Goto
and van de Geijn.[^27] The spectral derivative still reads a full grid at each order.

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
[^25]: `dDelta_exact` comes from `hp/qdh_delta_check.py` (version 3) at the tag `archive/claude-qd-mac-on-main`,
    not on main; its record and how to run it are in [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md) section 9.
[^26]: E. W. Hirschmann and D. M. Eardley, PRD 56, 4696 (1997), [gr-qc/9511052](https://arxiv.org/abs/gr-qc/9511052).
[^27]: K. Goto and R. van de Geijn, [On Reducing TLB Misses in Matrix
    Multiplication](https://www.cs.utexas.edu/ftp/techreports/tr02-55.pdf), FLAME Working Note 9,
    University of Texas at Austin (2002).
