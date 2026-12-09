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
  solved at each D ([How the points are computed](#how-the-points-are-computed)).
- **Theory.** The large-D expansion, its Stokes multipliers and the inner problem at D = ∞ are in the Large-D section,
  with the scripts that check each step.
- **Layout.** The physics is in this file, and the software is described at the end.
- **Authorship.** The computations, derivations and text were produced by Claude (Anthropic) under Nathan Moinvaziri's
  direction, and have not yet been reviewed by an expert ([Computations and checks](#computations-and-checks)).

## Main results

Status words as in [AGENTS.md](AGENTS.md): *proved* (by hand), *checked symbolically* (sympy), *certified*
(computer-assisted, the trusted code named), *conditional* (the hypothesis named), *conjecture*, *numerical evidence*.
Each ± says what kind of bar it is.

| Result | Value | Status | The bar | Where |
|---|---|---|---|---|
| Δ(D), γ(D) computed | 1199 double-double points, D = 8.25–67.77; 67 values of γ; points below D = 4 to 3.044, and to 3.02 in a tilted chart; 163 full solves, D = 74–5×10⁴ | numerical evidence | below D = 8.25 the change from the next resolution, per point; above, the size of the resolution and freezing checks near each D; for the full solves an error sum, a first-order estimate up to the released harmonics and an extrapolated tail past them | [Values](#values), [Below D = 4](#below-d--4-and-the-limit-d--3) |
| One formula for all D ≥ 4 | a rational function of 1/(D − 2), 11 constants for Δ and 9 for γ | numerical evidence (an empirical fit) | its misfit on points it never saw | [The formula](#the-formula) |
| One series for Δ at every computed D | a Chebyshev series in a variable of the plane cut along [−16.2, 3], 57 coefficients, D = 3.02–5×10⁴ | numerical evidence (an empirical fit; it failed its registered error-bar test) | leave-one-out misses | [The formula](#the-formula) |
| The limit of Δ | Δ∞ = 1.6438937454 ± 3.0×10⁻⁹ | conditional on Δ analytic in 1/D | the spread of 48 fit choices, corrected by a planted-truth test; an estimator range, not a bound | [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d) |
| The limit of Δ from the full solves | Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, from 20 full solves, D = 250–8000 | conditional on Δ analytic in 1/D | the spread of up to 12 candidate fits times a factor of 2.7 calibrated on planted truths; an estimator, not a bound | [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d) |
| The limit of γ | γ∞ = 1/2 to about 5×10⁻⁷ | numerical evidence; explained given Conjecture 1 and one unstable mode | fit spread | [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact), [GAMMA.md](GAMMA.md) |
| The 1/D expansion fixes no period | Propositions 1–4 | proved (parts checked symbolically) | — | [Large D](#large-d-what-the-1d-expansion-can-and-cannot-see) |
| The selection rule at D = ∞ | Conjecture 1; its amplitude expansion gives Δ∞ = 1.64387 ± 0.00006 | conjecture; the value numerical evidence | an estimator range over nine orders, tested on planted functions | [The inner problem at large x](#the-inner-problem-at-large-x) |
| The one-harmonic selection theorem B(1) | exactly one solution for n ≥ e^{89.75} | certified, assuming Braaksma's theorem (ball arithmetic; proof/B_chain.md) | rigorous enclosures | [Limits and open problems](#limits-and-open-problems) |
| Theorems A(M = 1), A(M = 3) | the selection condition has one simple zero | certified (M = 1 reviewed; M = 3 reviewed in part) | rigorous enclosures | [PROOF.md](PROOF.md) |
| The five-harmonic point certificate | one simple zero, ω/ω∞ ∈ [0.99922840320656, 0.99922840320657] | certified, assuming Braaksma's theorem; each run proves the start-value lemma on its own start sets (proof/A_M2.md §6.6); reviewed (proof/A_M2_review.md); lemmas 6a(5) and 6b₁(5) are certified at it (#184, #39), so Theorem A(M = 5) holds under the same assumption; a second validated integrator (CAPD) reproduces its flows (#189, #208) | rigorous enclosures | [PROOF.md](PROOF.md) |
| Proofs in Lean 4 | 33 of the 39 results that proof/FORMAL.md §3 lists, among them Propositions 1–4, Proposition 5's heat form and λ = 2 mode, and the last step of Theorems A(M = 1, 3, 5) | proved in Lean, each taking as given what its row there names | Lean's kernel, standard axioms only | [What is proved, and how](#what-is-proved-and-how) |
| D = 4 and the maximum of Δ | agreement with the published values; the maximum at D = 3.755725 | numerical evidence | published uncertainty; fit spread | [Relation to published work](#relation-to-published-work) |
| The limit D → 3 | a finite Δ(3) (1.72–1.80) or Δ → 0: open; the local exponent falls to 0.113 at D = 3.021, where a power law Δ → 0 with exponent 0.15 needs it to turn back up | open (two readings) | fit-degree spread | [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3) |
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
- [How the points are computed](#how-the-points-are-computed)
- [Validation and controls](#validation-and-controls)
  - [Checks of the solver (`hp/`)](#checks-of-the-solver-hp)
  - [Is the period analytic in 1/D?](#is-the-period-analytic-in-1d)
- [Large D: what the 1/D expansion can and cannot see](#large-d-what-the-1d-expansion-can-and-cannot-see)
  - [How the solution scales with D](#how-the-solution-scales-with-d)
  - [Proposition 1: the 1/n expansion never fixes the period](#proposition-1-the-1n-expansion-never-fixes-the-period)
  - [Proposition 2: the leading-order problem, solved exactly](#proposition-2-the-leading-order-problem-solved-exactly)
  - [Proposition 3: what gravity does to the non-analytic piece](#proposition-3-what-gravity-does-to-the-non-analytic-piece)
  - [Proposition 4: late orders of the leading-order series](#proposition-4-late-orders-of-the-leading-order-series)
  - [The inner problem at large x](#the-inner-problem-at-large-x)
  - [Proposition 5: the unstable mode at infinite D is exact](#proposition-5-the-unstable-mode-at-infinite-d-is-exact)
  - [Other matter at large D](#other-matter-at-large-d)
- [Limits and open problems](#limits-and-open-problems)
  - [Further references](#further-references)
- [Computations and checks](#computations-and-checks)
- [Reproduce](#reproduce)
  - [Software: the Rust kernel](#software-the-rust-kernel)
  - [Raw data](#raw-data)
- Companion files
  - [AGENTS.md](AGENTS.md): conventions for the AI sessions that run computations here
  - [PROOF.md](PROOF.md): a roadmap for proving the selection rule (Conjecture 1): layers, precedents, staged plan, with
    parts in [proof/](proof/) (the M-harmonic selection theorem; the entire-function certificate)
  - [GAMMA.md](GAMMA.md): why γ∞ = 1/2: the inner problem as a nonlinear heat equation, whose r²-shift symmetry
    gives λ = 2
  - [SOFTWARE.md](SOFTWARE.md): the Rust kernel, its backends, the build and the file layout
  - [SETUP.md](SETUP.md): system and software requirements, and the setup steps

### What is proved, and how

Every formal result, with its status in the words above, how it is established, what it assumes and who has checked
it. [PROOF.md](PROOF.md) and the notes in [proof/](proof/) are the full account. This table only points to them.

| Result | What it says | Status | How | Assumes | Reviews | Where |
|---|---|---|---|---|---|---|
| Proposition 1 | the 1/n expansion of the self-similar equations can be carried to all orders for any profile F and any ω, so no order fixes the period | proved; checked symbolically (`solver/largeD_expand.py`, `solver/largeD_formal_check.py`) | parity induction on the formal series | — | — | [Proposition 1](#proposition-1-the-1n-expansion-never-fixes-the-period) |
| Proposition 2 | the leading-order problem, without gravity, is solved by a hypergeometric function, and its light-cone coefficient C(n, s) is explicit and non-zero | proved | exact solution | — | — | [Proposition 2](#proposition-2-the-leading-order-problem-solved-exactly) |
| Proposition 3 | with gravity, the fast WKB mode is carried inside the light cone by an invertible map | proved; checked symbolically (`solver/largeD_transport_sympy.py`) | characteristics of a first-order transport equation | — | — | [Proposition 3](#proposition-3-what-gravity-does-to-the-non-analytic-piece) |
| Proposition 4 | the late orders of the leading-order series carry the light-cone coefficient as a Stokes multiplier, for about 0.0657 < x < 0.9978 | proved | Euler integral, Watson's lemma, Darboux | — | — | [Proposition 4](#proposition-4-late-orders-of-the-leading-order-series) |
| Inner linear constant | the inner Weber Stokes constant equals the outer one | proved; checked numerically to 6×10⁻²⁷ | the duplication formula; Borel–Darboux | — | — | [PROOF.md](PROOF.md) 2 |
| Exact inner modes | the inner growth rates λ = 0 (θ shift) and λ = 1 (time shift) are exact | proved | symmetries | — | — | [PROOF.md](PROOF.md) 2 |
| Proposition 5 | the inner problem is an autonomous nonlinear heat equation in s = r²/(2n), and its r² shift is an exact λ = 2 mode | proved; checked symbolically (`solver/inner_pert/heat_form.py`, `solver/inner_pert/expand_pert.py`, `solver/inner_pert/rw_map.py`) | symmetry, explicit series, Borel sums that commute with the generator | — | — | [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
| γ∞ = 1/2 | the critical exponent's limit | conditional on Conjecture 1 and one unstable mode | Proposition 5 | Conjecture 1; uniqueness of the unstable mode | — | [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact) |
| Conjecture 1 | the selection rule: Δ∞ is set by the zero of the inner Stokes multiplier | conjecture; its value numerical evidence | the amplitude expansion of the D = ∞ inner problem | — | — | [The inner problem at large x](#the-inner-problem-at-large-x) |
| Lemmas A.1, A.2, A.4 | the three computer-assisted steps of Theorem A: the start-value lemma, a start from the formal series with its derivatives in the parameters (A.1), the validated integration to the matching radius (A.2) and the Krawczyk test (A.4) | certified (M = 1, 3, 5; `solver/proof/fixed_point.py`, `solver/proof/fixed_point_M.py`, `solver/proof/validated_int.py`, `solver/proof/krawczyk.py`) | contraction in a weighted ball; Lohner-type integration in ball arithmetic; interval Newton | — | as Theorem A(M) below | [PROOF.md](PROOF.md) 4, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 2 |
| Lemma A.3 | a bound on how much the omitted harmonics |ν| > M move the zero, which Theorem A(∞) needs | open | | | | [PROOF.md](PROOF.md) 4, [proof/B_tail.md](proof/B_tail.md) |
| Lemmas S, 6b₀ | start values on a domain that reaches the real axis; y⁺ analytic near ξ = 0 | certified (M = 1, 3, 5) | majorants in ball arithmetic | — | M = 3 majorant code not yet reviewed | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 3 |
| Lemma 6a | one component of the jump vanishing forces the whole jump to vanish | certified (M = 1, 3, 5) | contraction for y⁺ − y⁻ | — | M = 3: proof/A_M_review.md; M = 5: #184 after #39 | [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 4 |
| Lemma 6b₁ | y⁺ is analytic on the annular sector, so the continuation is the Borel sum | certified (M = 1: 178 discs; M = 3; M = 5: 366 discs) | validated Taylor discs | — | M = 5: #39 disc by disc, CAPD flows (#189, #208); M = 1: a re-implementation of the covering not yet done; M = 3: not yet reviewed | [proof/A_certify.md](proof/A_certify.md) 12, [proof/A_lemmas_M.md](proof/A_lemmas_M.md) 5 |
| Theorem A(M = 1) | the one-harmonic selection condition has exactly one zero in the box, and it is simple | certified | Lohner integration (`solver/proof/validated_int.py`), Krawczyk test (`solver/proof/krawczyk.py`), lemmas above | Braaksma's summability theorem | proof/A_review.md; CAPD re-implementation | [proof/A_certify.md](proof/A_certify.md) |
| Theorem A(M = 3) | the same with three harmonics | certified | point certificate, lemmas above, the start-value lemma proved in each run | Braaksma's theorem | proof/A_M_review.md (point certificate, H1–H3, lemma 6a); a second implementation of the start-value lemma reproduces its start data (proof/A_lemmas_M.md §2.5) | [proof/A_M.md](proof/A_M.md) |
| Theorem A(M = 5) | the same with five harmonics | certified | second-order chart with C² enclosures, the start-value lemma proved in each run | Braaksma's theorem | proof/A_M2_review.md; CAPD (#189, #208); the start-value lemma's code reviewed at M = 3 (proof/A_M_review.md §4), and a second implementation reproduces its start data and lemma 6b₁(5)'s (proof/A_lemmas_M.md §2.5) | [proof/A_M2.md](proof/A_M2.md) |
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
  [Software](#software-the-rust-kernel). Its points are "step-converged". The integration-step error is extrapolated
  out, the solver's near-null directions are resolved, and low D gets enough Fourier modes in time. Hollow points are
  held out of the fit.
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
[raw data](#raw-data).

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
evaluates (`solver/formula_all.py`). The weighted least squares has a flat valley, and the stored fit stops in it 12% (Δ) and 1.3% (γ)
above the minimum of the weighted sum of squares. The exact minimizer (`python3 ../formula_all.py --exact` from
`solver/data`; mpmath, the same on every machine) differs from the stored Δ by 9.8×10⁻⁹ on the fitted range, 1.8×10⁻⁷
at D = 61 and 3.4×10⁻⁷ at D = 80, and from the stored γ by 2.5×10⁻⁸ on the fitted range. A double-precision refit
(`--refit`) stops elsewhere on the valley, at a point that depends on the BLAS library. So the table, not a refit, is
the formula, and that spread is the extrapolation's own uncertainty.

The shorter forms of the formula for each range of D, and the earlier power series with its table, are in
[notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md).

**One formula for every D, and its integral form.** A single expression covers every computed point, from D = 3.02 to
5×10⁴. It is a Chebyshev series in a variable ζ that maps the plane cut along [−16.2, 3] onto a disc, and equivalently
a Cauchy integral over that cut:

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
  1.5×10⁻²³. It matches the six newest solves below D = 3.031 within 0.62 of their errors.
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

An independent double-double computation ([below](#how-the-points-are-computed)) agrees with the formula to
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
\gamma_\infty = \frac{1}{2} .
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
any finite order of the 1/n expansion ([Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact)).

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
  `hp/export_delta_all.py` as runs land. The tilted-chart rows (#1153, D = 3.02–3.043) are in
  [`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv), built by `hp/export_tilted_lowD.py` from the
  raw-data repository. They are not in `delta_all.csv`.
- **Left panel:** Δ at the largest M at each D. A point is filled where the two largest M agree to 10⁻⁸, hollow where
  they do not yet. All 42 points of the double-double table are filled. Of the 17 points of the tilted march, at
  D = 3.02–3.043, three are: D = 3.028, 3.0425 and 3.043.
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

![The local exponent (D - 3) Delta'/Delta below D = 3.3: our points rise to 0.163 near D = 3.1 and fall to 0.113 at 3.021, while a power law would hold it constant](hp/lowD_logslope.svg)

**The local exponent already separates them** (`hp/plot_lowD_logslope.py`, its table from `hp/lowD_logslope.py`). A
power law Δ = c (D − 3)^α holds the local exponent (D − 3)Δ′/Δ at α for every D. Ours is not constant:

- it rises to 0.163 near D = 3.1 and falls to 0.113 at D = 3.021. It lies below the 0.15 that Ecker et al. read as a
  lower bound at every point from D = 3.049 down;
- the √(D − 3) formula follows it to 1.5×10⁻³ and sends it to 0, as about 0.71 √(D − 3);
- a power-law limit of 0.15 or more needs it to turn back up. It does not: it keeps falling to D = 3.02, and the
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

**Every value of Δ** we computed, from D = 3.04315 to 5×10⁴, is in
[`hp/data/delta_all.csv`](hp/data/delta_all.csv), one row per D. Each row has Δ in up to four parts (their sum is the
value), the kind of computation, an error estimate and what that estimate is, a published value at that D where one
exists (with our Δ minus it), and the source run and state in the [raw data](#raw-data). The tilted-chart rows below
D = 3.04315 are in [`hp/data/delta_tilted_lowD.csv`](hp/data/delta_tilted_lowD.csv). Every published value,
including Ecker, Ecker and Grumiller's table to D = 200[^23], is compared with ours in
[`hp/data/delta_published_compare.csv`](hp/data/delta_published_compare.csv). The published values for the other matter models
([below](#other-matter-at-large-d)) are in [`matter/published_values.csv`](matter/published_values.csv), each with a
link to its paper, and are compared with ours in [`matter/published_compare.csv`](matter/published_compare.csv).

The kinds of computation are:

- the full system in double-double (D ≤ 67.77) or quad-double (68.5–73);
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
  `hp/data/delta_replaced.csv`. From D = 74 to 215 full solves (next bullet) replace all but 31 of its rows; those 31
  lie at D = 166 to 215.13, six of them at D whose full solve missed its error target (166, 167, 170–172, 176).
- full solves of the whole system at one D each (kind direct), from D = 74 to 5×10⁴, in quad- and octo-double, with
  the metric function set by the momentum constraint as in Gundlach's construction[^3] (form S). Their error column
  is an error sum, a first-order estimate up to the released harmonics and an extrapolated tail past them, no bound
  (err_kind "ladder err_sum"), 4.7×10⁻²⁶ to 2.1×10⁻²⁵ on the 20 solves of the fit below, 1.8×10⁻²⁵ at D = 3.2×10⁴ and 2.2×10⁻²⁵ at
  D = 5×10⁴, 9.9×10⁻²⁵ to 9.9×10⁻²⁰ on the 125 from D = 74 to 215, and 3.6×10⁻²² to 2.4×10⁻²⁰ on the ten from D = 253.07 to 267 (2.6×10⁻²⁰ at D = 245.64, 5.6×10⁻²⁰ at D = 228.13 and 5.3×10⁻²⁰ at D = 216.13). Four held the high harmonics instead
  (err_kind "held bias"); the ladder fit's value replaces three of them, at
  D = 400, 2828.43 and 5656.85, and the one at D = 1414 stays, the fit's coverage check failing there
  ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the ladder fit's value at the 34 rows of D = 217.13 to 245.14, at the 8 weak-pivot rows of D = 246.26 to 249.87,
  at the 7 of D = 250.17 to 252.61, at the other 133, D = 253.21 to 259.899, at the 12 series rows, D = 260 to 390,
  and at the three held-bias rows (kind ladder_fit): the central of 12
  analytic fits in 1/D to the 23 full solves of D = 250 to 3.2×10⁴ (`hp/i1087/predict.py`). Its error column is the fit's
  E, 7.0×10⁻²⁰ to 3.7×10⁻¹⁸ (err_kind "ladder fit"): the half range of the candidates times a factor calibrated on
  planted truths, an estimator conditional on Δ analytic in 1/D. The ten full solves from D = 253.07 to 267 differ
  from it by at most 2.0×10⁻²². The two at D = 253.068 and 256.569 were held out, with the bar |direct − fit| ≤ E written
  before each run. The full solve at D = 245.64, below the fit's lowest record (D = 250), lies 1.6×10⁻²¹ from it (0.6% of
  E = 2.8×10⁻¹⁹), and the 15 rows from D = 246.26 to 252.61 lay 0.04 to 0.50 of their own error from it. The full solves at D = 228.13 and
  216.13 lie 4.4×10⁻²⁰ and 2.1×10⁻¹⁹ from it (0.032 and 0.052 of E = 1.4×10⁻¹⁸ and 4.0×10⁻¹⁸), and the 34 rows between lay 0.008 to
  0.115 of their own error from it (their error was 2.9×10⁻¹¹ to 4.0×10⁻¹¹); the fit is not used below D = 216.13. At D = 330, one of
  the 12 series rows, a full solve lies 1.6×10⁻²³ from the fit (0.077 of E = 2.1×10⁻²²).
  At the 12 series rows E is 1.3×10⁻²³ to 7.0×10⁻²⁰, where their error column is 9.75×10⁻¹¹ to
  2.71×10⁻¹⁰, and they lie at most 0.08 of that error from the fit. The held-bias row at D = 5656.85 lies 1.06 of its own error
  from it (that error is 6% short), the one at D = 2828.43 0.88 of its own
  ([notes/LADDER_BAND.md](notes/LADDER_BAND.md));
- the 1/n series fitted to these rows up to D = 245.64 (track C), every 10 from D = 260 to 390 where no full solve was
  made (kind series). No row of that kind is left: the ladder fit's rows replace them, and
  `hp/data/delta_replaced.csv` keeps them.

How the held harmonics' bias was found, removed and measured is in [notes/BIAS.md](notes/BIAS.md).
`cd hp && python3 export_delta_all.py ../../choptuik-large-d-raw` rebuilds the file, and `--verify` checks every row
against its source. Until #1097 is settled the file is built from a pinned raw tree, which
`bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned` makes (2.0 GB); then
`cd hp && python3 export_delta_all.py ../../raw-pinned --verify`.

Where the values in the table come from:

- **Δ for D = 10–60** is double-double, interpolated to 10⁻¹⁴ from that file's double-double rows where D is not itself
  a computed point.
- **Δ and γ for D = 5–8** are double-double, from the run T79 (M = 48, 22 points from D = 8.25 down to 4 in steps of
  0.25, records `hp/data/lowD_dd_t79.jsonl` and `hp/data/lowD_gamma_t79.jsonl`). The
  change from M = 48 to 64 is 8.7×10⁻¹² at D = 5, 3×10⁻¹⁴ at 6 and 10⁻²⁰ at 8. Δ(7), checked at M = 48 only, is quoted
  to 10⁻¹¹. γ is quoted to 10⁻⁹, its M = 48 value.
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
  1.6438937452 ± 2.66×10⁻⁹, lies inside the Δ∞ above. Each ± is a spread over fit choices, calibrated on planted
  functions. It is not a bound, and it is conditional on Δ being analytic in 1/n below D = 245, up to exponentially
  small terms ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md), "Track C"). The full solves at D = 250, 300 and 400 lie
  inside these bars, and the full solves' Δ∞ inside the limit's.

The physics figure below and the candidate test use these values. The double-double points behind them are described in
[How the points are computed](#how-the-points-are-computed).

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
  there ([Large D](#large-d-what-the-1d-expansion-can-and-cannot-see)).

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
  in agreement with Ecker et al.'s 0.32239 and not with Bland et al.'s 0.349 ± 0.003. The modes needed grow from about 73 at D = 4 to about 110 at 3.5 and several
  hundred near 3.05. At D = 3 the scalar decouples from gravity in these equations, so the family cannot reach a regular
  D = 3 limit.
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

## How the points are computed

The points are computed by [`hp/`](hp/) (crate `hpkernel`), in double-double and, where the large-D chain needs them, in quad- and octo-double. Its arithmetic comes from the crate [multidouble](https://github.com/nmoinvaz/multidouble). Its points are used in [The formula](#the-formula) (agreement and Δ∞), [Values](#values), the [candidate test](#closed-forms-tested-and-excluded), the [analyticity tests](#is-the-period-analytic-in-1d) and the large-D scaling ([How the solution scales with D](#how-the-solution-scales-with-d)).

[ALGORITHM.md](ALGORITHM.md) explains how the solver works, at a high level and down to its data types. Its first
figure puts the large-D computation in one picture: what is computed, why harmonics 5–13 of the centre field cannot be
solved past D 73, and how a fit of the full solutions stands in for them. It covers the unknowns and the residual,
Newton's method, the continuation in D with its predictor, re-seed and corrector, the double-, quad- and octo-double
number types, and why their precision has to grow with D.

![How far each solver reaches in D and what stops it, with the error of each row's Δ along D](hp/solver_limits.svg)

**How far each solver reaches** (`hp/plot_solver_limits.py`, from the rows of `hp/data/delta_all.csv`):

- **Double-double** reaches from D = 3.043 to 67.77, and the pinned runs to 73.27. At the low end the sonic gap
  min c − x closes near D = 3.0431, where the x integration meets x = c inside the domain
  ([notes/LOW_D.md](notes/LOW_D.md) 17). A tilted chart passes the closing and reaches D = 3.02
  ([Below D = 4](#below-d--4-and-the-limit-d--3)).
- **The continuation in D** runs with a quad-double corrector from D 74 to 214.5. There the quad-double floor rises
  above 10⁻²⁸, and an octo-double corrector carries it to 259.899, below the fold of the discrete system at D* = 259.90.
- **Full solves** of the whole system at one D each run from D = 74 to 5×10⁴ ([Values](#values)), and replace the
  continuation's rows except 31 at D = 166 to 215.13.
- **The error panel** shows each row's err: a change of resolution, a fit spread, a gap between pins or starts, or
  the weak pivot near the fold. Each is an estimate, not a bound, and the weak pivot's rises to 1.5 at the fold. The full system has no fold there (a full
  solve at D = 259.903, 3×10⁻⁴ below D*, is smooth; [findings](findings.csv) F458), and from D = 253.07 the table holds
  full solves and the ladder fit in place of the chain's weak rows.

## Validation and controls

### Checks of the solver (`hp/`)

<details>
<summary>Checks of the solver</summary>

| Check | Result |
|---|---|
| double-double $`+, \times, \div`$ against mpmath | 1.3–1.6×10⁻³² relative |
| horizon series against 40-digit mpmath | 2×10⁻³² |
| Jacobian against double-double differences | agrees to the difference truncation |
| Newton at D = 8 | quadratic, $`\lvert F\rvert = 5\times10^{-31}`$ in 4 steps |
| Δ(7), Δ(7.75) against the 39-mode references (±3×10⁻¹¹, the floor of their error estimate in `solver/data_all.py`) | +3.1×10⁻¹², −2.8×10⁻¹² |
| 32 / 48 / 64 collocation points in τ, D = 7–17 | Δ agrees to 10⁻¹⁶ |
| first node at x = 0.02 / 0.05 / 0.1, D = 16.75 | Δ identical to 10⁻¹⁶ |
| 32 / 48 collocation points in τ, D = 40 | Δ agrees to 9×10⁻²² |
| harmonics frozen above 13 / above 15, D = 40, 50, 60 | Δ differs by +1.5, −1.1, −1.2×10⁻¹⁵ |
| second machine (Windows, i7-1185G7, own build), D = 59.84–60.09 | 7.2×10⁻¹⁸ rms from the cloud points' interpolant (`hp/review/rv2_noise.py`) |
| the 94 points above D = 60.1 (32 of them at 60.95–61.026: 25 from the second machine, 7 from the cloud) against the 1/D fit on D ≤ 60.1 (degree 18) | agree to 2.6×10⁻¹⁵ |
| Newton's remaining correction to Δ with the horizon rows' residual in quad-double, the 319 points of run T48-up70 (D = 61.66–67.77; `dDelta_exact` in the CSV[^25]; control: a residual planted to move Δ by 10⁻¹⁴ is recovered to 4×10⁻¹³ relative and rejected) | at most 1.2×10⁻¹⁶, median 1.2×10⁻¹⁷, under the stated 2×10⁻¹⁵ |

</details>

- **How good the values are.** Δ is computed at 1199 points from D = 8.25 to 67.77. The 857 points up to D = 61.03 fit
  smooth curves to about 4×10⁻¹⁵ (degree 18–20 on D ≤ 60.1), not 10⁻²⁰, with an estimated error per point of 10⁻¹⁶ to a
  few 10⁻¹⁵. The 342 above them, from the continuation toward D = 70, carry up to 2×10⁻¹⁵ and enter only the 48 fits of
  Δ∞ ([below](#is-the-period-analytic-in-1d)), not these smooth-curve fits.
  - Points between D = 27 and 35.2, solved before the freezing, carry up to 10⁻¹⁴ from the weak directions. About 25 of
    them sit visibly off their neighbours, and `hp/dd_fits_mp.py --clean` drops them (25 on today's file with
    `--dmax=60.1`). The cleaning leaves errors up to 5×10⁻¹⁵ there.
  - The frozen points carry the cut's smooth error, up to 5×10⁻¹⁵ from 35.35 to 37 and about 10⁻¹⁵ from 40 to 60. Their
    scatter about smooth local fits is only 3–7×10⁻¹⁸ at D = 45–60.1.
  - Below D = 27 the error is about 10⁻¹⁶.
  - The 94 points above 60.1, solved to the looser tolerance, carry up to about 3×10⁻¹⁵.
- **The f64 points.** Their distance from the double-double values is in the table. How well the rational formula holds
  against these points is in [The formula](#the-formula).

| D | distance from the double-double value | quoted |
|---|---|---|
| 15.6–21 | within about 6×10⁻¹¹ | 3×10⁻¹¹ |
| 22–29.3 | typically 3.6×10⁻⁹ and at most 6.4×10⁻⁹ (D = 24.5) | 1.5–2×10⁻⁹ |
| 30.1 | 1.8×10⁻⁸ | |
| 34.2 | 7×10⁻⁸ | |
| 35–40.3 | 0.6–2.1×10⁻⁶ high | 1–3×10⁻⁶ |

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
bar of the planted limit in all three, the farthest 2.6×10⁻⁹ from it. The margin is thin, and the offset depends on the noise
structure: the first plant would fall outside the bar without the correction. The bar is conditional on the points above
D = 60.1 being good to about 3×10⁻¹⁵, since a coherent error ten times larger puts the centre 1.8×10⁻⁸ below the planted
limit.

The junk criterion, which is not part of the pass rule, holds in one of the three seeds. The cleaning step misses the
one planted junk point placed at its 10⁻¹⁵ threshold in the other two. That is a limit of the cleaning, not of the bar.

These limits are the Δ∞ quoted in [The formula](#the-formula) and [Values](#values).

**The limit from the full solves.** Full solves of the whole system at one D each (kind direct in
[`hp/data/delta_all.csv`](hp/data/delta_all.csv)) reach from D = 74 to 5×10⁴. [`hp/ladder_fit.py`](hp/ladder_fit.py)
fits those from D = 250 up by a rule fixed on planted truths before any real point was fitted: polynomials in 1/D, 1/(D − 1) and
1/(D − 2), the degree and the lowest point chosen by nested tests, and the value the median of up to 12 candidate
fits. On the 20 solves from D = 250 to 8000, if Δ is analytic in 1/D
([`hp/data/ladder_fit_real.json`](hp/data/ladder_fit_real.json)),

```math
\Delta_\infty = 1.643893745125357513722869 \pm 5.9\times10^{-24} .
```

- **The bar** is the larger of the candidates' half range and the central fit's propagated data error, times a factor
  F = 2.7 calibrated on planted truths: rational ones, a nearer complex pole pair, a branch point and exponentially
  small terms (run planted_X_s20 of [`hp/i1108/wfit.csv`](hp/i1108/wfit.csv)). It is an estimator, not a bound. The
  value lies inside the bar of the D ≤ 67.77 fits.
- **The far points.** The solves at D = 10⁴, Δ = 1.644930989750304408592326 (error sum 4.4×10⁻²⁶), and at
  D = 2×10⁴, Δ = 1.644412438391850587614423 (5.5×10⁻²⁶), came after that fit. In the fit of all 22 solves
  ([`hp/data/ladder_fit_real22.json`](hp/data/ladder_fit_real22.json)) each is compared with the prediction of the
  rule run without it. The difference over its spread (the point's error, the prediction's and its truncation) is
  +0.51 at D = 10⁴ and −0.38 at 2×10⁴, against an alarm at 10.
- **All 22 solves** give the same 25 digits, with a bar of 7.8×10⁻²⁵ (F = 2.84, calibrated on that ladder).
- **The solve at D = 5×10⁴**, Δ = 1.644101239472611795919200 (error sum 2.2×10⁻²⁵), is in neither fit.
- **The solve at D = 3.2×10⁴**, Δ = 1.644217945056575517198659 (error sum 1.8×10⁻²⁵), came after
  both fits and is in neither; the ladder band ([Values](#values)) takes it as its 23rd record. The error sums at
  D = 10⁴, 2×10⁴, 3.2×10⁴ and 5×10⁴ are first-order estimates, not bounds, and have no cross-check term (horizon,
  M, machine, kernel): their records carry none.

## Large D: what the 1/D expansion can and cannot see

The double-double points fix Δ∞ numerically ([above](#is-the-period-analytic-in-1d)). This section asks where the
number comes from in the equations. The answer so far is that **the period is not determined at any finite order of
the 1/D expansion of the field equations**. That holds within the natural ansatz of Proposition 1, integer powers of
1/n with the measured scalings. So the period is selected by effects smaller than every power of 1/D. Finding that
selection rule is open, and the last part of the section lists what is known about it.

The results, in order:

- [Proposition 1](#proposition-1-the-1n-expansion-never-fixes-the-period): the 1/n expansion can be carried to all
  orders for any period and any time profile, so it never selects the period.
- [Proposition 2](#proposition-2-the-leading-order-problem-solved-exactly): without gravity the problem is solved by
  hypergeometric functions, and the solution is never analytic at the light cone. The obstruction is a coefficient
  C(n,s) in closed form.
- [Proposition 3](#proposition-3-what-gravity-does-to-the-non-analytic-piece): gravity rescales the non-analytic piece
  by an n-independent factor that never vanishes (about 40 over the tested interval), so inside 0 < x < 1 it cannot
  cancel it on the way to the light cone.
- [Proposition 4](#proposition-4-late-orders-of-the-leading-order-series): a proof (Euler integral, Watson's lemma,
  Darboux's method) that the divergence of the 1/n series without gravity is that piece. Its singulant, exponent and
  constant are derived and checked numerically, which identifies C(n,s) as the Stokes multiplier of a mode born at x =
  ∞.
- [The inner problem at large x](#the-inner-problem-at-large-x): near $`x \sim \sqrt n`$ the equations lose n
  altogether. Without gravity they reduce to Kummer's equation, whose Stokes constant gives C(n,s) asymptotically (times
  a power of n and a phase). With gravity, the working hypothesis is that this multiplier vanishing is the selection
  rule (Conjecture 1). Computed without truncation to twenty-two orders in the amplitude, it selects ω within 5×10⁻⁵ of
  ω∞, given an assumption about the selection function's other zeros (within 0.4% without it).
- [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact): in s = r²/(2n) the inner problem is a
  nonlinear heat equation, and its shift symmetry in r² gives an exact unstable mode with λ = 2, which explains
  γ∞ = 1/2.

Everything below uses the scaling measured on the double-double solutions in
[How the solution scales with D](#how-the-solution-scales-with-d), and the results are checked against those solutions
where possible.

Notation:

- n = D - 2, ε = 1/n, ω = 2π/Δ.
- x is the self-similar radius, the radius over the time to the singularity. It is normalized so that the past light
  cone of the singularity is at x = 1. The code and the solver sections call that surface the "horizon".
- $`\tau = -\ln(-t)`$ is the logarithm of the time to the singularity, and θ = ωτ is the phase of the echoing, with
  period 2π.
- p and m are the scaled derivatives of the scalar field along the two radial null directions.
- a is the radial metric function, with b = a².
- c is the lapse-type function that sets the light cones. The past light cone is where x = c.

The equations are the ones at the top of [`hp/src/model.rs`](hp/src/model.rs), with $`G = (n-1)\,c\,(b-1)`$:

```math
x c_x = (n-1)\,c\,(b-1), \qquad
x b_x = b\,(p^2+m^2) - (n-1)\,b\,(b-1),
```
```math
x(x-c)\,p_x = -\omega x\,p_\theta + G p - c p + \tfrac{n}{2}\,c\,(p+m), \qquad
x(x+c)\,m_x = -\omega x\,m_\theta - G m + c m - \tfrac{n}{2}\,c\,(p+m),
```

on 0 ≤ x ≤ 1. The conditions are:

- only odd harmonics of θ in p, m, and only even ones in b, c;
- regular at the centre x = 0;
- analytic at the past light cone x = 1;
- c(1) = 1, the gauge that puts the light cone at x = 1.

Below, "odd" and "even" refer to harmonics for functions of θ, and to parity in x for polynomials in x.

### How the solution scales with D

Measured on the double-double solutions at D = 12–60 (`hp/largeD_scaling.py`, `hp/largeD_F.py`):

- $`p \approx x\,F(\theta)/\sqrt n`$ near the centre, and p + m is smaller than p by another factor of order 1/n;
- c = 1 - O(1/n), and b - 1 = (p²+m²)/(n-1) to about 3%;
- near the light cone c stays within 10⁻³ of 1, so x - c ≈ x - 1 there;
- the centre series has the exact symmetry m(x) = p(-x).

The profile $`F = \sqrt n\, \partial_x p\,(x = 0)`$ converges as D grows:

| D | first harmonic of F | third / first | fifth / first | $`n\,(1 - \langle c(0)\rangle)`$ | $`\langle F^2\rangle`$ |
|---|---|---|---|---|---|
| 20 | 3.480 | 0.130 | 0.024 | 3.021 | 6.162 |
| 30 | 3.212 | 0.105 | 0.016 | 3.201 | 5.218 |
| 40 | 3.086 | 0.093 | 0.012 | 3.304 | 4.804 |
| 50 | 3.011 | 0.085 | 0.0097 | 3.372 | 4.568 |
| 60 | 2.962 | 0.080 | 0.0085 | 3.421 | 4.416 |
| ∞ (extrapolated) | ≈ 2.72 | | | ≈ 3.65 | ≈ 3.7 |

The last two columns approach the same limit, as Proposition 1 predicts (c = 1 - ε F² (1-x²) + …).

![The solutions of all D as one family, animated: p1 over one echo period swept from D 38 to 245.64, the comparison frontier, the waves times √(D−2) nearly coinciding, each odd harmonic a nearly fixed factor smaller than the one before, and p over the radius and the echo phase with p1 its slope at the centre](hp/wave_family.svg)

**The family to D 245.64**, the comparison frontier, the last D where the chain agrees with track C's series within
its err. Past it the weak pivot's term grows, and near D 259.9 the discrete system's fold distorts Δ and the harmonics
([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md); `hp/plot_wave_family.py`; the chain now
reaches 259.899). Times √(D−2), the first harmonic of p1 falls by 11% from D 38 to 245.64 (3.106 to 2.778), against 66%
without the factor, on its way to the extrapolated 2.72. Within one wave each odd harmonic is a nearly fixed factor
smaller than the one before: from harmonic 1 to 3 by 10.5 at D 38 and 16.3 at D 245.64. Above D 73 harmonics 5–13
are held on a fit ([ALGORITHM.md](ALGORITHM.md), section 3), so there only harmonics 1 and 3 are solved values.

### Proposition 1: the 1/n expansion never fixes the period

Write $`p = \varepsilon^{1/2} P`$, $`m = \varepsilon^{1/2} M`$, S = P + M, $`\Delta_P = P - M`$, and expand
$`S = \sum_{k \ge 1} \varepsilon^k S_k`$, $`\Delta_P = \sum_{k \ge 0} \varepsilon^k D_k`$,
$`c = 1 - \sum_{k\ge1} \varepsilon^k G_k`$, $`b = 1 + \sum_{k \ge 2} \varepsilon^k B_k`$,
$`\omega = \sum_k \varepsilon^k \omega_k`$. The sum and difference of the p and m equations become

```math
x\,c\,\partial_x \Delta_P - c\,\Delta_P = x^2 \partial_x S + \omega x\,\partial_\theta S - \tfrac{1-\varepsilon}{\varepsilon}\, c\,(b-1)\,\Delta_P ,
\qquad
S = \varepsilon\,\frac{x^2 \partial_x \Delta_P - x c\,\partial_x S + \omega x\,\partial_\theta \Delta_P}{c\,(1-\varepsilon)\,b} .
```

The ansatz is the scaling measured in the table above: integer powers of ε, $`p, m \propto \varepsilon^{1/2}`$, c - 1 =
O(ε) and b - 1 = O(ε²). Proposition 1 and its consequence hold within it.

The scaling is forced by one measured fact, c − 1 = O(1/n), which says that gravity is weak (n(1 − ⟨c(0)⟩) → 3.65):

- E2 gives b − 1 ≈ (p² + m²)/(n − 1).
- E1 then gives c − 1 = O(n(b − 1)) = O(p²), so c − 1 = O(1/n) requires p = O(n^{−1/2}).
- The O(n) terms of E3–E4 force p + m = O(p/n), the measured p + m = O(n^{−3/2}).

Integer powers of ε beyond the overall ε^{1/2} are an assumption (analyticity in 1/n). It is consistent with the
held-out tests on Δ(D) but not implied by them.

**Proposition 1.** Let F(θ) be any smooth 2π-periodic function with odd harmonics only, ω₀ ≠ 0 (the
hypothesis only excludes the static case; the proof does not use it),
ω₁, ω₂, … any numbers and K₁(θ), K₂(θ), … any smooth odd-harmonic functions.
Then there is exactly one formal solution with D₀ = 2xF in which, at every order,
$`S_k`$ is an even polynomial in x starting at x², $`D_k - xK_k`$ is an odd polynomial starting at x³, and $`G_k`$
and $`B_{k+1}`$ are even polynomials (B starting at x²) with $`G_k(1) = 0`$. Every order is regular at the centre and
analytic at the light cone, and m(x) = p(-x) holds order by order.

The leading-order part of this freedom, any periodic profile with any period, is in Ecker, Ecker and Grumiller[^8]. The
all-orders statement was not found in the literature searched.

<details>
<summary>Proof of Proposition 1</summary>

*Proof.* By induction on k, with the structure above as the hypothesis for all orders below k. Write E for even
polynomials in x with smooth periodic coefficients.

1. $`B_{k+1}`$: The b equation at order k+1 gives $`B_{k+1}`$ algebraically (its coefficient is (n-1)b ≈ 1/ε)
   from $`x\partial_x B_k`$, (1+B) (P²+M²) and (1-ε)(1+B)B at lower orders. Since $`P^2 + M^2 = (S^2 + \Delta_P^2)/2`$
   with $`S \in x^2E`$ and $`\Delta_P \in xE`$, every term is in x²E.
2. $`G_k`$: The c equation at order k+1 reads $`-x\,\partial_x G_k = [(1-\varepsilon)\,c\,(b-1)]_{k+1} \in x^2 E`$.
   Dividing by x leaves only odd powers $`x^{2j-1}`$, j ≥ 1, so $`G_k = -\sum_j r_{2j} x^{2j}/(2j) + \text{const}`$ is
   an even polynomial with no $`\log x`$. The constant is fixed by $`G_k(1) = 0`$.
3. $`S_k`$: The numerator $`x^2\partial_x\Delta_P - xc\,\partial_x S + \omega x\,\partial_\theta\Delta_P`$ maps
   $`\Delta_P \in xE`$, $`S \in x^2E`$ into x²E. The denominator is 1 + O(ε) with coefficients in E, so its inverse is
   a power series in ε with coefficients in E. Hence $`S_k \in x^2 E`$.
4. $`D_k`$: The sum equation at order k is $`x\,\partial_x D_k - D_k = R_k`$, where $`R_k`$ collects
   $`x^2\partial_x S_k + \omega x\,\partial_\theta S_k \in x^3E`$, terms $`c\,(b-1)\,\Delta_P \in x^3E`$, and terms
   $`G_i\,(x\,\partial_x D_j - D_j)`$. The last are in x³E because $`x\partial_x - 1`$ annihilates $`xK_j`$. So $`R_k`$
   is odd and starts at x³, and $`D_k = x\int R_k\,x^{-2}\,dx = \sum_{j \ge 1} R_{k,2j+1}\, x^{2j+1}/(2j) + xK_k`$. The
   only obstruction, a term x¹ in $`R_k`$ that would produce $`x \log x`$ (not allowed at the centre), never occurs.
5. Symmetry: S even and $`\Delta_P`$ odd in x is the same as p(-x) = m(x).
6. Harmonic content: if P, M (so $`S, \Delta_P`$) contain only odd harmonics of θ and B, G only even ones at the
   lower orders, every step above preserves it (products of two odd-harmonic factors are even-harmonic, of an odd and an
   even one odd-harmonic, and $`\partial_\theta`$ keeps the harmonic), so the next order has it too.

Polynomials are analytic everywhere, so the light-cone condition is automatic, and c(1) = 1 holds by construction.
Nothing in the construction constrains F, ω₀ or the $`\omega_k`$. $`\square`$

</details>

The first orders, from `solver/largeD_expand.py` (sympy; third order by default, `largeD_expand.py 4` for the fourth):

```math
P_0 = xF, \quad B_2 = 2x^2F^2, \quad G_1 = F^2\,(1-x^2), \quad S_1 = 2x^2\,(F + \omega_0 F'),
\quad D_1 = x^3\,(\omega_0^2 F'' + 3\omega_0 F' + 2F - 2F^3) + xK_1 .
```

*Check.* `solver/largeD_formal_check.py` substitutes the expansion (through S₃, G₃, B₄) into the exact equations,
with F taken from the D = 60 solution. The relative residual of every equation falls like n⁻³ for
n = 50, …, 800, both for ω₀ = 2π/1.64389 and for a wrong ω₀ = 2π/1.4. The expansion is right
to that order, and it does not care what the period is.

**Consequence.** If Δ(D) is analytic in 1/D, as the double-double points support, it has a 1/D expansion. But its
coefficients cannot be computed order by order from the field equations, within the ansatz above. The selection works
through terms smaller than any power of 1/n.

*Comparison.* Ecker, Ecker & Grumiller (PRL 136, 191401 (2026)) derive a next-to-leading-order condition on the period
(their Eq. (20)). It turns out not to select Δ, and Proposition 1 stands
([Relation to published work](#relation-to-ecker-ecker--grumiller)).

### Proposition 2: the leading-order problem, solved exactly

At leading order the equations are linear. They are the scalar wave equation on flat space in self-similar form, with c
= b = 1. For one harmonic $`e^{i\mu\theta}`$, put s = iμω.

**Proposition 2.**[^12][^13] The solution regular at the centre is, up to a constant,

```math
p - m = x\;{}_2F_1\!\left(\tfrac{1+s}{2},\,\tfrac{2+s}{2};\,\tfrac{n+1}{2};\,x^2\right),
\qquad
p + m = \frac{x(1-x^2)\,\partial_x(p-m) - (1+sx^2)\,(p-m)}{x\,(s-n+1)} .
```

Near the light cone it contains the non-analytic branch $`(1-x^2)^{\,n/2-1-s}`$ with the coefficient

```math
C(n, s) = \frac{\Gamma\!\left(\frac{n+1}{2}\right)\,\Gamma\!\left(s + 1 - \frac n2\right)}{\Gamma\!\left(\frac{1+s}{2}\right)\Gamma\!\left(\frac{2+s}{2}\right)} ,
```

which is finite and non-zero for every real ω ≠ 0, odd μ and n ≥ 2. So no time-periodic self-similar
solution of the linear problem is analytic at the light cone, in any dimension D ≥ 4.

<details>
<summary>Proof of Proposition 2</summary>

*Proof.* With c = b = 1 the difference equation gives
$`(n - 1)\,(p+m) = x^2\,\partial_x(p-m) - x\,\partial_x(p+m) + s x\,(p-m)`$, and the sum gives
$`x\,\partial_x(p-m) - (p-m) = x^2\,\partial_x(p+m) + sx\,(p+m)`$. Eliminating p+m gives

```math
x^2(1-x^2)\,y'' + x\,\big(n - 2 - 2(s+1)x^2\big)\,y' - \big(n - 2 + s(s+1)x^2\big)\,y = 0 , \qquad y = p - m ,
```

and with $`y = x\,w(z)`$, z = x², this is Gauss's equation
$`z(1-z)w'' + [\kappa - (\alpha+\beta+1)z]\,w' - \alpha\beta\,w = 0`$ with α = (1+s)/2, β = (2+s)/2, κ = (n+1)/2. Its
exponents are 0, 1-κ at z = 0 (so y ~ x or $`x^{2-n}`$; for n > 2 regularity, and for n = 2 parity (y = p - m is odd in
x because m(x) = p(-x), while x⁰ is even), picks $`{}_2F_1(\alpha,\beta;\kappa;z)`$) and 0, κ-α-β = n/2 - 1 - s at z =
1. The connection formula (Abramowitz & Stegun 15.3.6)

```math
{}_2F_1(\alpha,\beta;\kappa;z) = \frac{\Gamma(\kappa)\Gamma(\kappa-\alpha-\beta)}{\Gamma(\kappa-\alpha)\Gamma(\kappa-\beta)}\,{}_2F_1(\alpha,\beta;\alpha+\beta-\kappa+1;1-z)
+ (1-z)^{\kappa-\alpha-\beta}\,\frac{\Gamma(\kappa)\Gamma(\alpha+\beta-\kappa)}{\Gamma(\alpha)\Gamma(\beta)}\,{}_2F_1(\kappa-\alpha,\kappa-\beta;\kappa-\alpha-\beta+1;1-z)
```

holds because κ - α - β is not an integer (s is imaginary and non-zero). The second coefficient is C(n,s). The
Gamma function has no zeros, and its arguments α, β, α+β-κ are not poles because their imaginary parts
are μω/2, μω/2, μω ≠ 0. $`\square`$

</details>

*Check.* At 40 digits (mpmath), the formula satisfies the original first-order equations to 10⁻⁴⁰ for n = 18–1000. For
the fundamental at ω = ω∞, $`\lvert C\rvert = 0.0121,\ 0.0114,\ 0.0124,\ 0.0192,\ 0.0405`$ at n = 18, 38, 58, 200, 1000.
It grows like $`\sqrt n`$, with $`\lvert C\rvert/\sqrt n = 0.00128`$ at n = 1000, tending to
$`2\pi\,2^{-1/2}e^{-\pi\omega}/\lvert\Gamma(\alpha)\Gamma(\beta)\rvert = 0.00126`$. It is small only through the factor
of order $`e^{-\pi\mu\omega/2}`$.

The free wave equation in similarity coordinates has been analysed in 3+1 dimensions before, which contains the D = 4
case[^12], and the coefficient follows from Gauss's connection formula for the hypergeometric function[^13]. What
Proposition 2 adds is the closed-form light-cone coefficient for every D and harmonic.

**What this means.** At leading order the self-similar oscillation is a free scalar wave, and a free wave cannot be both
regular at the centre and analytic at the light cone. The non-analytic piece $`(1-x^2)^{n/2-1-s}`$ is smaller than any
power of 1/n at every fixed x < 1, which is why Proposition 1 never sees it. Gravity, through the O(1/n) couplings, has
to cancel its coefficient harmonic by harmonic. That cancellation is what must select Δ and the profile F. The next two
subsections show that gravity cannot do it while the wave travels to the light cone inside 0 < x < 1, and point to where
it has to happen instead.

### Proposition 3: what gravity does to the non-analytic piece

The non-analytic piece is a fast WKB mode. In the exact solution of Proposition 2 it is $`x^{2-n}(1-x^2)^{n/2-1-s}`$,
which varies on the scale 1/n. Linearize the field equations around the formal solution of Proposition 1 and look for
perturbations of that kind.

**Proposition 3.** Let F(θ) and ω be given and c = 1 - ε F²(1-x²) + O(ε²), as in
Proposition 1. Put

```math
\delta p = e^{-n\Phi(x)}\,\big(A(x,\theta) + O(1/n)\big), \qquad
\delta m = e^{-n\Phi(x)}\,\Big(\frac{1-x}{1+x}\,A(x,\theta) + O(1/n)\Big), \qquad
\Phi(x) = \ln x - \tfrac12 \ln(1-x^2) .
```

This solves the linearized equations on 0 < x < 1 to the order shown if and only if

```math
x(1-x^2)\,\partial_x A - 2\omega x^2\,\partial_\theta A = \big(1 + x - 2x^2F(\theta)^2\big)\,A ,
```

that is, along the characteristics $`\theta = \theta_0 + \omega\ln(1-x^2)`$,

```math
A = A_0(\theta_0)\,\frac{x}{1-x}\,\exp\!\Big(-\int_0^x \frac{2t\,F\big(\theta_0 + \omega\ln(1-t^2)\big)^2}{1-t^2}\,dt\Big) .
```

<details>
<summary>Proof of Proposition 3</summary>

*Proof.* Substitute into the linearized equations. The terms of order n come from $`x(x\mp c)\,\partial_x`$ acting on
$`e^{-n\Phi}`$ and from $`\tfrac n2 c\,(\delta p+\delta m)`$. With B the amplitude of δ m they read

```math
-x(x-1)\,\Phi'\,A = \tfrac12 (A+B), \qquad -x(x+1)\,\Phi'\,B = -\tfrac12 (A+B) .
```

A non-zero solution needs x(1-x²) Φ' = 1, which gives Φ, and then B = A(1-x)/(1+x). At order 1 the
corrections (a₁, b₁) satisfy a linear system with the same singular matrix,

```math
\frac12\begin{pmatrix} \dfrac{1-x}{1+x} & -1 \\[4pt] 1 & -\dfrac{1+x}{1-x} \end{pmatrix}
\begin{pmatrix} a_1 \\ b_1 \end{pmatrix} = \begin{pmatrix} R_p \\ R_m \end{pmatrix},
```

whose left null vector is (1+x, -(1-x)). The right-hand sides collect $`x(x\mp1)\,\partial_x`$ of A and B, the
$`\omega x\,\partial_\theta`$ terms, the $`\mp c`$ terms, and the gravity terms from c = 1 - ε G₁ inside
$`x(x\mp c)\,n\Phi'`$ and $`\tfrac n2 c`$. The perturbations of b and c, and G δ p, are smaller by 1/n and drop
out. Solvability, $`(1+x)R_p - (1-x)R_m = 0`$, multiplied by (1+x)/2, is the transport equation; with
G₁ = F²(1-x²) the gravity terms add up to −2x²F²A. A first-order equation integrates along its characteristics,
and $`\int (1+x)/(x(1-x^2))\,dx = \ln\big(x/(1-x)\big)`$ gives the prefactor. $`\square`$

</details>

Without gravity, a harmonic $`A = \alpha(x)e^{i\mu\theta}`$ gives $`\alpha = x(1-x)^{-1}(1-x^2)^{-s}`$ and
$`\delta p - \delta m = 2x^{2-n}(1-x^2)^{n/2-1-s}`$. That is exactly the second solution of Proposition 2, with its
exponents at the centre and at the light cone.

*Check.* `solver/largeD_fast_transport.py` integrates the linearized equations (b = 1, c = 1 - F²(1-x²)/n,
$`F = 2.72\sin\theta + 0.22\sin3\theta`$, ω = ω∞, 64 points in θ) from x = 0.9 to 0.72, starting
from the WKB data, and compares the result with the transported A:

| n | 100 | 200 | 400 | 800 | 1600 |
|---|---|---|---|---|---|
| relative error, no gravity (F = 0 in c) | 5.6×10⁻² | 2.9×10⁻² | 1.5×10⁻² | 7.5×10⁻³ | 3.8×10⁻³ |
| relative error, with gravity | 0.57 | 0.26 | 0.13 | 0.062 | 0.031 |
| relative error, full background (b, G, p of Proposition 1, with δ b, δ c) | 0.62 | 0.28 | 0.135 | 0.066 | 0.032 |

All fall like 1/n. Over this interval gravity multiplies the fast mode by about 40. The last row is
`solver/largeD_fast_transport_full.py`.

`solver/largeD_transport_sympy.py` repeats the derivation symbolically from the exact equations, with δ b and δ c kept:

- they come out at order $`\varepsilon^{3/2}e^{-n\Phi}`$;
- the half-integer orders vanish;
- the leading order gives B = A(1-x)/(1+x);
- a₁, b₁ drop out of the projection;
- the projected order-1 equation is −2/(1+x) times the transport equation.

**Consequences.**

1. Gravity acts on the non-analytic piece at order 1, not at order 1/n, through a factor that contains every power of
   F². Near the light cone the characteristic winds through all phases, F² averages, and the factor behaves like
   $`(1-x^2)^{\langle F^2\rangle}`$. So the light-cone exponent becomes $`n/2 - 1 - s + \langle F^2\rangle`$. The exact
   local analysis at x = 1 agrees. There $`x - c = -(1-x)\,(1 - c_x(1))`$ with $`c_x(1) = G(1)`$ (because c(1) = 1), m
   enters only one power later, and periodicity in θ gives the exponent
   $`(n/2 - 1 - s + \langle G(1)\rangle)/(1 - \langle G(1)\rangle)`$. On the double-double solutions
   (`hp/largeD_exponent.py`; $`\lvert c_x(1) - G(1)\rvert \le 1.7\times10^{-14}`$):

   | D | 20 | 30 | 40 | 50 | 60 | ∞ (fit in 1/n) |
   |---|---|---|---|---|---|---|
   | $`n\langle G(1)\rangle/2`$ | 2.038 | 2.435 | 2.678 | 2.844 | 2.964 | 3.59–3.70 |
   | $`\langle F^2\rangle`$ | 6.162 | 5.218 | 4.804 | 4.568 | 4.416 | 3.70–3.73 |
   | exponent shift, real part | 2.63 | 2.95 | 3.12 | 3.23 | 3.30 | |

   The two agree only in the limit, where both extrapolate to about 3.70. At finite D the 1/n corrections are large.
   With a shift of about 3.7 at D = ∞, an expansion in the amplitude of the wave is not a route to the selection.
2. The factor never vanishes. Gravity rescales the fast mode along each characteristic, but it cannot cancel it on the
   way to the light cone. The light-cone coefficient is zero only where the mode is never created.
3. Every characteristic $`\theta = \theta_0 + \omega\ln(1-x^2)`$ reaches the centre, and there the fast mode is the
   singular branch $`x^{2-n}`$ (the second solution of Proposition 2). A solution regular at x = 0 therefore has A₀ = 0
   on every characteristic. At any order of this WKB expansion it carries no fast mode on 0 < x < 1. A size argument
   would not exclude an exponentially small A₀, since it only says that $`e^{-n\Phi}`$ is exponentially large for
   $`x < 1/\sqrt2`$. Regularity does. The non-analytic piece comes from a Stokes phenomenon, which the next subsection
   locates.

![The past light cone of the singularity with the solver's node rays, beside the size of the fast mode exp(-n Phi(x)) along x for D = 20, 40 and 60, equal to 1 at x = 1/sqrt 2 for every D](hp/light_cone.svg)

**The light cone and the fast mode** (`hp/plot_light_cone.py`; exact formulas, no data). Left: the singularity at
r = 0, t = t*, its past light cone x = r/(t* − t) = 1, and the rays of the solver's nodes x = 0.3 … 0.7. Right: the
fast mode e^(−nΦ(x)) that carries the selection ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md)) has size exactly 1 at
x = 1/√2 for every D, is huge deeper inside and exponentially small near the light cone. The solver matches at
x = 0.7, where the mode is 10^0.16 at D = 20 and 10^0.50 at D = 60, so its condition sits where the effect is of
order one.

### Proposition 4: late orders of the leading-order series

A divergent series records the exponentially small terms it switches on in its late orders[^14]. If the switched-on term
is $`n^{-g}e^{-n\chi(x)}`$, the coefficients behave like $`y_k \sim K\,Q(x)\,\Gamma(k-g)/\chi(x)^{k-g}`$. At leading
order this can be checked exactly, because the 1/n expansion of $`x\,{}_2F_1`$ from Proposition 2 is explicit.
`solver/largeD_linear_late.py` computes it to order 122 at 90 digits and reads χ and g off consecutive ratios of
$`y_k`$:

| x | χ measured (orders 100–120) | Φ(x) - iπ/2 | g measured |
|---|---|---|---|
| 0.6 | −0.27 − 1.57i to −0.30 − 1.58i | −0.288 − 1.571i | scattered |
| $`1/\sqrt2`$ | 0.0069 - 1.5703i | −1.571i | −0.52 − 4.50i |
| 0.8 | 0.291 - 1.5704i | 0.288 - 1.571i | −0.55 − 4.27i |
| 0.9 | 0.728 - 1.5694i | 0.725 - 1.571i | −0.47 − 4.26i |

So the singulant is χ(x) = Φ(x) - iπ/2 to the accuracy of 120 orders (for about 0.0657 < x < 0.9978; see Proposition 4).

The exponent read off two ratios carries a 1/k error. With the constant below fixed, the data are consistent with
$`g = -(s + \tfrac12) = -0.5 - 3.82i`$ exactly, the power $`n^{s+1/2}`$ that C(n,s) carries for large n.

Below $`x = 1/\sqrt2`$ the readings scatter, for two reasons:

- The next singulant, Φ + iπ/2, has the same modulus but a small weight (8×10⁻⁵ at x = 0.5,
  $`e^{-\pi\omega} \approx 6\times10^{-6}`$ at $`1/\sqrt2`$, $`e^{-2\pi\omega}`$ as x → 1). The two-ratio estimator
  amplifies it by about $`k\,\lvert e^{i\varphi}-1\rvert^2`$.
- At x = 0.6, k ≥ 110 the direct series also loses 70–84 of its 90 digits to cancellation.

The prefactor and the constant are predicted too (next subsection). The full form, with χ = τ₀, is the one stated in
Proposition 4 below. `solver/largeD_dingle_K.py` divides the measured $`y_k`$ (orders 92–122) by that form and
extrapolates in 1/k:

| x | 0.6 | $`1/\sqrt2`$ | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|
| $`K_{\text{measured}}/K`$ | 1.08 + 0.06i | 1.01 - 0.10i | 0.9936 + 0.0022i | 1.0006 - 0.0002i | 1.0010 - 0.0015i |

The first two columns carry the estimator's interference. The singulant, the exponent and the constant are proved:

**Proposition 4 (late orders of the leading-order series).**[^14] Let 0 < x < 1, Φ = ln x − ½ ln(1 − x²),
$`\tau_\ell = \Phi - i\pi(\ell+\tfrac12)`$, and let $`y = x\,{}_2F_1(\alpha,\beta;\kappa;x^2)`$ with κ = (n+1)/2, α =
(1+s)/2, β = (2+s)/2, $`y \sim \sum_k y_k\varepsilon^k`$, ε = 1/n. If $`\lvert\Phi\rvert < (\sqrt3/2)\pi`$ (equivalently
x₋ < x < x₊ with x∓ = (1 + e^(±√3π))^(−1/2), about 0.0657 and 0.9978), then

```math
y_k = x^2(1-x^2)^{-1-s}\,\Gamma(k+s+\tfrac12)\bigg(\frac{K}{\tau_0^{\,k+s+\frac12}} + \frac{K'}{\tau_{-1}^{\,k+s+\frac12}}\bigg)\big(1 + O(1/k)\big), \qquad K = e^{-i\pi(1+s)}\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)}, \quad K' = e^{i\pi(1+s)}\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)} .
```

For μω > 0 the ℓ = 0 term dominates: the ℓ = −1 term is $`e^{-2\mu\omega(\pi - \arg\tau_{-1})}`$ times it in modulus, for
every k, from 8×10⁻⁵ (x = 0.5) to 5×10⁻⁸ (x = 0.95) at μ = 1. For μω < 0 the series is the complex conjugate of the series
at −μ, and the ℓ = −1 term dominates. If $`\lvert\Phi\rvert > (\sqrt3/2)\pi`$ the late orders are governed instead by the x-independent
singularities ±iπ.

<details>
<summary>Proof of Proposition 4 (Euler integral, Watson's lemma, Darboux's method)</summary>

1. *Euler integral.* For Re κ > Re β (n > 1),
   $`{}_2F_1 = \frac{\Gamma(\kappa)}{\Gamma(\beta)\Gamma(\kappa-\beta)}\int_0^1 t^{\beta-1}(1-t)^{\kappa-\beta-1}(1-zt)^{-\alpha}\,dt`$.
   With $`1 - t = e^{-2\tau}`$ and κ = (1 + 1/ε)/2,
   $`y = x\,P(\kappa)\cdot 2\int_0^\infty e^{-\tau/\varepsilon}G(\tau)\,d\tau`$, where
   $`G = e^{(2\beta-1)\tau}(1-e^{-2\tau})^{\beta-1}(1-z+ze^{-2\tau})^{-\alpha}`$, P = Γ(κ)/(Γ(β)Γ(κ−β)) and z = x².
2. *Singularities of G.* Write $`G = \tau^{\beta-1}H`$. H is analytic except where $`1 - z + ze^{-2\tau} = 0`$, i.e.
   $`\tau = \tau_\ell`$ (each a simple zero, so $`H \propto (1-\tau/\tau_\ell)^{-\alpha}`$ there), and at the branch
   points τ = iπm, m ≠ 0, of $`(1-e^{-2\tau})^{\beta-1}`$. On τ > 0, $`1 - z + ze^{-2\tau} > 1 - z > 0`$ and
   $`\lvert G\rvert \le Ce^{\tau}`$, so Watson's lemma gives
   $`2\int_0^\infty e^{-\tau/\varepsilon}G \sim 2\sum_m H_m\Gamma(m+\beta)\varepsilon^{m+\beta}`$, with
   $`H = \sum_m H_m\tau^m`$.
3. *Darboux.* The radius of convergence of $`\sum H_m\tau^m`$ is $`R = \min(\lvert\tau_0\rvert, \pi)`$. If
   $`\lvert\tau_0\rvert < \pi`$, the only singularities on $`\lvert\tau\rvert = R`$ are τ₀ and $`\tau_{-1}`$, both of
   type $`(1-\tau/\tau_\ell)^{-\alpha}`$, so
   $`H_m = \sum_{\ell=0,-1} h_\ell\,\frac{\Gamma(m+\alpha)}{\Gamma(\alpha)\,m!}\,\tau_\ell^{-m}\,(1+O(1/m))`$ with
   $`h_\ell = \lim_{\tau\to\tau_\ell}H(\tau)(1-\tau/\tau_\ell)^{\alpha}`$ (continued along the ray from 0).
4. *Prefactor.* $`P(\kappa)(2\varepsilon)^{\beta}(1+\varepsilon)^{-\beta}\Gamma(\beta) = 1 + \sum_j p_j\varepsilon^j`$,
   from Binet's expansion of ln Γ(κ) − ln Γ(κ−β), whose Borel transform is singular only at τ = iπm;
   $`(1+\varepsilon)^{\beta}`$ converges.
5. *Product.* If $`A = \sum a_k\varepsilon^k`$ has Borel radius $`\rho_A`$ and $`B = \sum b_j\varepsilon^j`$ has
   $`\rho_B > \rho_A`$, then $`(AB)_k = b_0a_k(1+O(1/k))`$, since
   $`\lvert b_ja_{k-j}/a_k\rvert \lesssim (\rho_A/\rho_B)^j\,j!(k-j)!/k!`$. Here b₀ = 1 and the powers
   $`\varepsilon^{\pm\beta}`$ cancel: $`y_k = \frac{x\,2^{1-\beta}}{\Gamma(\beta)}\,\Gamma(k+\beta)H_k\,(1+O(1/k))`$.
6. *Combining.* $`\Gamma(k+\alpha)\Gamma(k+\beta)/\Gamma(k+1) = \Gamma(k+s+\tfrac12)(1+O(1/k))`$. Evaluating h₀ in
   closed form (with $`e^{2\tau_0} = z/(z-1)`$ the factors reduce to $`x^2(1-x^2)^{-1-s}`$ times K) gives the statement.
   If $`\lvert\tau_0\rvert > \pi`$, then R = π and step 3 applies to ±iπ instead. ∎

This proof replaces an earlier derivation by a pole sum in κ and Poisson summation, which left five gaps. Its exactness
was checked numerically. `solver/largeD_linear_poles.py` gives the pole sum equal to the direct series to 10⁻⁴⁹–10⁻⁹¹ at
x = 0.3, 0.5, 0.6, k ≤ 60, and `solver/largeD_linear_poisson.py` splits it into the singulant tower at x = 0.5, k = 30
within 10⁻¹⁹. The integral representation holds for every 0 < x < 1, and the explicit constants settle which singularity
dominates.

</details>

*Check* (`solver/largeD_prop4/euler_late.py`, `solver/largeD_prop4/kcheck.py`,
`solver/largeD_prop4/switch2.py`).

- At x = 0.9, $`y_k`$/prediction − 1 extrapolates to (−0.9 − 2.3i)×10⁻³ over k = 100–122.
- The derived constant equals K to 1 + s(1 − s)/(4k), that is 1 + (3.65 + 0.96i)/k at μ = 1, at x = 0.5, 0.8, 0.9.
- At x = 0.999 and 0.9999 the measured singulant is −3.135i → −iπ, not Φ − iπ/2, as the statement predicts.

Closer to the light cone than x = 0.9978 the late orders are dominated by the x-independent singularities ±iπ, which come
from the Γ-function prefactor and the endpoint factor $`(1-e^{-2\tau})^{\beta-1}`$. Their exponentials
$`e^{\mp i\pi n}`$ are pure phases, not exponentially small terms. So they do not affect the Stokes-line argument below,
which concerns the $`\tau_\ell`$.

What this says:

- $`e^{-n\chi} = e^{in\pi/2}\,x^{-n}(1-x^2)^{n/2}`$ is the fast mode of Proposition 3, and $`x^2(1-x^2)^{-1-s}`$ is its
  transported amplitude at F = 0. The divergence of the 1/n series and the non-analytic piece are the same object.
- χ vanishes only at x = ∞ (Φ(∞) = iπ/2 on this branch). So the fast mode is born at the outer singular point of the
  equations, not in 0 ≤ x ≤ 1.
- Its Stokes line ($`\mathrm{Im}\,\chi = 0`$, $`\mathrm{Re}\,\chi > 0`$) is the real axis x > 1 approached from above,
  where $`\chi = \ln\big(x/\sqrt{x^2-1}\big)`$. On 0 < x < 1, $`\mathrm{Im}\,\chi = -\pi/2`$, so nothing is switched on
  there, as Consequence 3 requires. The Stokes line ends at the light cone, so a loop around x = 1 crosses it. That is
  where the branch $`(1-x^2)^{n/2-1-s}`$ and its coefficient C(n,s), the Stokes multiplier, come from.
  $`\mathrm{Im}\,\chi = 0`$ holds on the imaginary axis too, but there $`\mathrm{Re}\,\chi < 0`$, so it does not switch
  this exponential.
- A direct test agrees. The 1/n series truncated near its smallest term reproduces the exact $`x\,{}_2F_1`$ inside 0 < x
  < 1 to far below the size the singular branch would have there (`solver/largeD_linear_truncation.py`). At x = 0.9, n =
  60 the smallest difference is 4×10⁻⁴⁰ against $`\lvert C\rvert\times\text{branch} = 7\times10^{-21}`$, and at x = 0.8,
  n = 40 it is 10⁻²³ against 2×10⁻⁷. So the regular solution carries no fast mode inside the light cone.

With gravity this suggests a **working hypothesis**, stated precisely:

**Conjecture 1 (selection at D = ∞).** For n = D − 2 let $`F_n(\theta) = \sqrt n\,\partial_xp(0,\theta)`$ and
$`\omega_n = 2\pi/\Delta(D)`$ be the profile and frequency of the critical solution. Assume (H1) $`F_n \to F_\infty`$
uniformly on a strip $`\lvert\mathrm{Im}\,\theta\rvert < \sigma`$ for some σ > 0 and ω_n → ω∞ > 0 (the data give σ ≈
1.4, the harmonic decay rate), and (H2) the formal family of Proposition 1 with data (F_n, ω_n, K_k) is the asymptotic
expansion of the solution uniformly on δ ≤ x ≤ 1 − δ (checked: residuals ∝ n⁻³ through third order). Then
$`S_\nu(F_\infty, \omega_\infty) = 0`$ for every odd ν, where $`S_\nu`$ are the fast-type Stokes multipliers of the
inner problem of the next subsection. Conversely, a zero of S at which the Jacobian with respect to (F, ω), modulo the
phase, is invertible should continue to critical solutions for all large n.

<details>
<summary>The argument for the conjecture, and where rigour fails</summary>

The argument has four links:

- The inner problem resums the outer series' top-degree terms (checked to 2×10⁻¹³ through order 10).
- The outer series' light-cone exponential is fixed by the inner singularity at x = ∞. This is exact in the linear
  case, where the outer late-order constant of Proposition 4 is the inner Weber Stokes constant.
- The switched exponential reaches the light cone through an invertible map.
- Analyticity at the light cone forces C = 0, hence S = 0.

The invertible map S ↦ C is, at leading order in 1/n, a composition of three maps:

1. Inner–outer matching on 1 ≪ x ≪ √n. The inner fast mode
   $`e^{-1/(2\xi^2)}\xi^{2\langle F^2\rangle}e^{\Pi(\theta)}S(\theta_0)`$, θ₀ = θ − 2ω ln ξ, matches the outer WKB mode
   $`e^{-n\Phi}A`$ on the branch above the real axis x > 1, where Φ = ln(x/√(x² − 1)) + iπ/2.
2. The outer transport of Proposition 3 along x > 1 with real θ. It has real coefficients while εx²F² ≪ 1, and it acts
   along real characteristics as multiplication by a non-vanishing function composed with a shift. So it is invertible
   on Fourier sequences of at most exponential growth.
3. The half-monodromy at the regular singular point x = 1. It continues the singular Floquet branch
   $`(1-x)^{\Lambda}\varphi(\theta - \omega'\ln(1-x))`$ (ω' = ω/(1 − ⟨G(1)⟩)) from x > 1 to x < 1, which multiplies
   harmonic μ by $`e^{-i\pi\Lambda}e^{\pm\pi\mu\omega'}`$, a diagonal map with non-zero entries.

So C ≡ 0 ⇔ S ≡ 0 at leading order. In the linear case this is exact (Proposition 2 and the large-n form of C(n,s), with
the constant proved in Proposition 4).

Where rigour fails:

- **(a) Borel summability of the nonlinear series is not proved.** For a fixed number of harmonics it is not needed,
  since the selection theorem below works with actual solutions and fixed-order truncations
  ([proof/B3_borel.md](proof/B3_borel.md) §1). Recomputed in ball arithmetic, the outer late orders show no singularity
  near the positive real axis at one and three harmonics. At three there is an x-independent one near the negative real
  axis (ζ ≈ −1.2), which does not obstruct summation along ℝ⁺ but may approach the origin as the number of harmonics
  grows (B3_borel.md §5).
- **(b) Uniformity in the harmonic index.** The weights $`e^{\pi\lvert\mu\rvert\omega/2}`$ grow like e^{6.0|μ|} while
  F's harmonics decay only like e^{−1.4|μ|}. So an O(1/n) relative error in a high harmonic is amplified when it mixes
  into low harmonics through $`e^{\Pi}`$. The leading-order equivalence holds harmonic by harmonic, but the n at which
  it becomes accurate may grow with the number of harmonics, the same mechanism that defeated fixed-M truncation. A
  proof needs a function-space formulation, e.g. on the strip $`\lvert\mathrm{Im}\,\theta\rvert < \sigma`$ with σ < 1.4
  and the weights in a dual norm.
- **(c) Uniformity at x = 1.** The outer WKB amplitude is singular there (A ∝ (1 − x)⁻¹) and must be matched to the
  Frobenius solution on 1/n ≪ |1 − x| ≪ 1. The exponents agree (Λ = n/2 − 1 − s + ⟨F²⟩ + O(1/n) on both sides), but the
  matching has not been written out.

Status of these gaps ([PROOF.md](PROOF.md)). For a model truncated to M harmonics the selection theorem is written out
lemma by lemma ([proof/C_selection.md](proof/C_selection.md)), on published templates (Xie–Tanveer;
Baldomá–Fontich–Guardia–Seara).

- Gap (c) reduces to Olver's error control up to a routine step.
- The inner half of gap (a) reduces to Braaksma's summability theorem, and the outer half is not needed at fixed M. Its
  status, and that of the one-harmonic theorem, is under [Limits and open problems](#limits-and-open-problems).
- Gap (b) is narrower than stated above ([proof/B_tail.md](proof/B_tail.md)). Stated without harmonics, the condition is
  S(θ₀) ≡ 0 on the real label circle and uses F only on the real line. The weights $`e^{\pi\lvert\nu\rvert\omega/2}`$
  are the linear connection coefficients of each label harmonic and cancel in every tuning equation. The data agree. The
  tuning ratio is the same for every ν to six digits (|q|A² = 0.0633), and the neighbour-family amplitudes fall by
  10⁴–10⁸ per harmonic pair instead of growing.
- The weights do come back under naive Galerkin truncation (σ₆ from a five-harmonic projection is −1371 against −0.0003
  − 0.0011i), so a tail lemma must be stated for the jump-conditioned truncation (`hier.py --schur`). The tail it must
  bound looks provable. It is about 4–6 in r₁ above M = 5 and 0.2–0.35 above M = 7, against about 4 needed for a 10⁻³
  box.

A computer-assisted certificate of the inner zero has a concrete route ([proof/A_certify.md](proof/A_certify.md),
[proof/D_entire.md](proof/D_entire.md)), and for the one-harmonic model it is done.

**Theorem A(M = 1)** ([proof/A_certify.md](proof/A_certify.md) §12.6). Assume Braaksma's 1-summability theorem, the one
fact taken from the literature. Then the one-harmonic selection condition has exactly one zero in the box (2.5421480475,
0.7769940136) ± 10⁻⁹ in (A, ω/ω∞), it is simple, and it lies at A ∈ [2.54214804761338, 2.54214804761975], ω/ω∞ ∈
[0.776994013607438, 0.776994013612010]. Here ω∞ is the codes' reference value 2π/1.64389375, which differs from 2π/Δ∞ by
2.8×10⁻⁹ relative. The proof is computer-assisted in ball arithmetic:
- a validated Lohner integrator and Krawczyk's test certify one jump component at one radius (§9, redone on a lower
  path in §11);
- an independent review checked it ([proof/A_review.md](proof/A_review.md)), and a separate C++ implementation with CAPD
  confirms it and certifies a box ten times larger (§10);
- lemma 6a shows that this component vanishing means the whole jump vanishes (§11);
- lemma 6b shows that the computed solution is the Borel sum: near ξ = 0 by a start-value contraction (§11), and on the
  annulus 0.0624 ≤ |ξ| ≤ 0.2 by a covering with 178 validated Taylor discs (§12).

The disc covering has not yet been independently re-implemented. The model is the one-harmonic truncation, not the full
selection condition.

**Theorem A(M = 3)** ([proof/A_M.md](proof/A_M.md), [proof/A_lemmas_M.md](proof/A_lemmas_M.md) §7). Assume Braaksma's
theorem. Then the three-harmonic selection condition (S₁ = S₃ = 0) has exactly one zero in a box of half-width 10⁻¹⁰
about A = 2.7264758856, ω/ω∞ = 1.0156030949 (with B₃, C₃ about 0.1444194785, 0.0110874259), and it is simple. It lies at
A ∈ [2.72647588563034, 2.72647588563142], ω/ω∞ ∈ [1.01560309485744, 1.01560309485803].

- Unlike the one-harmonic zero, which is 29% from the selected period, this one is 1.6% above ω∞, with the measured
  amplitude (2.70–2.72).
- The same steps carry over. They are a point certificate with four real jump conditions, and lemmas S, 6a, 6b₀ and 6b₁
  for M harmonics, certified on boxes containing it (6a with ρ₆ₐ = 0.041, 6b₁ by 183 discs).
- An independent review ([proof/A_M_review.md](proof/A_M_review.md)) re-derived the Krawczyk inclusion in exact rational
  intervals from the saved box, checked single Lohner steps and the start values against 60–75-digit references,
  confirmed hypotheses H1–H3 and reran lemma 6a. It found no error that changes a number or a verdict.
- Not yet reviewed, here or at M = 1, are the majorant code of lemmas S and 6b₀ and the 6b₁ disc certificates.
- At M = 5 the same certificate fails, because the interval enclosures grow too fast along the arc. A second-order
  design certifies it instead ([proof/A_M2.md](proof/A_M2.md)).
- The first coefficient σ₁ of the untruncated condition is also enclosed rigorously (±3.5×10⁻⁵).

Evidence beyond the linear case comes from the amplitude expansion ([next subsection](#the-inner-problem-at-large-x)).
The conditions $`S_\nu = 0`$ for |ν| ≥ 3 alone predict the echo's shape as extrapolated from the solutions. The
predicted finite harmonic decay rate of about 1.4 agrees with the data, consistent with (H1).

</details>

### The inner problem at large x

Near x = ∞ the large-n expansion is not uniform. At $`x \sim \sqrt n`$:

- ε x²F² = O(1), so c - 1 = O(1) and gravity is no longer weak;
- $`p \approx \varepsilon^{1/2}xF = O(1)`$;
- $`e^{-n\Phi} \to e^{\mp in\pi/2}e^{-n/(2x^2)}`$, so fast and slow modes are no longer separated.

Put $`\xi = x/\sqrt n`$, y = p - m (unscaled, as in Propositions 2 and 4; `Dd` in the scripts),
$`\sigma = \sqrt n\,(p+m)`$, b - 1 = η/n, and $`L = \xi^2\partial_\xi + \omega\xi\,\partial_\theta`$. The difference and
sum of the p, m equations and the b, c equations give, at leading order,

```math
L\,y = c\,\sigma, \qquad
L\,\sigma = c\,\xi\,\partial_\xi{y} + c\,\big(\tfrac12 y^2 - 1\big)\,{y}, \qquad
\xi\,\partial_\xi c = \tfrac12\,c\,{y}^2 , \qquad \eta = \tfrac12 y^2 .
```

No large parameter is left, so this problem is the same for every n. Up to a change of variables it is Rozali and Way's
leading-order large-D system[^6] (see Proposition 5).

The derivation, term by term:

- In the difference equation the terms of order $`\sqrt n`$ are $`x^2\partial_x{y}`$, $`\omega x\,\partial_\theta{y}`$
  and n c (p+m).
- In the sum, the order-1 terms are $`x^2\partial_x(p+m)`$, $`x c\,\partial_x{y}`$, $`\omega x\,\partial_\theta(p+m)`$
  and $`(G - c)\,y`$ with G = cη.
- The b equation becomes algebraic, η = p² + m².

The inner problem's properties (resummation, Kummer, the Borel structure) and the M = 1, 3, 5, 7 computations in
detail are in [notes/INNER_STOKES.md](notes/INNER_STOKES.md).

The large-n form of the light-cone coefficient, from the matching in the second bullet (Λ = n/2 - 1 - s is the
light-cone exponent of Proposition 2):

```math
C(n,s) = -2\pi i\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)}\,(n+1)^{s+1/2}\,e^{-i\pi\Lambda}\,\big(1 + O(s^2/n)\big), \qquad \Lambda = \tfrac n2 - 1 - s .
```

*Check* (`solver/largeD_stokes_C.py`). The ratio of the two sides is 1.00014 at n = 10⁵ for μ = 1 (1.0013 for μ = 3),
with $`n\,(\text{ratio} - 1) \to 13.9 - 7.6i`$, of the size of $`\lvert s^2\rvert = 14.6`$. At D = 20–60 the ratio is
still about 2.1–1.27 for μ = 1, because the asymptotics need μ²ω² ≪ n.

So, asymptotically for large n, the light-cone coefficient of Proposition 2 is the n-independent Stokes constant
$`2^{-s-1/2}/(\Gamma(\alpha)\Gamma(\beta))`$ of a $`{}_2F_0`$ times $`(n+1)^{s+1/2}`$ and a phase.

**First computation with gravity** (harmonics $`\lvert\mu\rvert \le M`$), by two independent implementations that share
no code:

- *Lateral solutions* (`solver/inner_stokes/`). The inner equations are integrated from just above and just below the
  Stokes line and differenced.
- *Borel–Darboux* (`solver/inner_borel/`, ball arithmetic with python-flint). The late orders of the inner series are
  fitted with the predicted fast-mode exponents.

**Without truncation: the amplitude expansion** (`solver/inner_amp/`).

*The inner problem is a Weber (parabolic-cylinder) problem* (derived). With t = 1/ξ and the characteristic coordinate
$`\phi = \theta + \omega\ln t`$, $`L = -\partial_t`$ at fixed φ, and eliminating σ gives

```math
y'' + \Big(c^2t - \frac{c'}{c}\Big)\,y' + c^2\Big[\omega\,\partial_\phi y + \big(1 - \tfrac12 y^2\big)\,y\Big] = 0, \qquad t\,c' + \omega\,\partial_\phi c = -\tfrac12\,c\,y^2
```

Here $`' = \partial_t`$ at fixed φ. Along each characteristic this is a softening anharmonic oscillator with friction
c²t. Without gravity, $`w = t^{-s}y`$ obeys Hermite's equation $`w'' + tw' + (1+s)\,w = 0`$, and $`w = e^{-t^2/4}v`$
gives Weber's $`v'' + (\tfrac12 + s - \tfrac14t^2)\,v = 0`$. By the duplication formula
$`2^{-s-1/2}/(\Gamma(\alpha)\Gamma(\beta)) = 1/(\sqrt{2\pi}\,\Gamma(1+s))`$ (checked numerically for ν = 1, 3), so the
large-n coefficient is

```math
C(n,s) \approx -\,i\,\frac{\sqrt{2\pi}}{\Gamma(1+s)}\,(n+1)^{s+1/2}\,e^{-i\pi\Lambda},
```

This is Weber's classical Stokes constant $`\sqrt{2\pi}/\Gamma(-\nu_W)`$ with $`\nu_W = -1-s`$.

<details>
<summary>The amplitude expansion in detail: every harmonic exact, the shape, the harmonic-1 condition and where its zero is real, the planted test, twenty-two orders</summary>

- *Every harmonic exact.* Put $`F = A\sin\theta + \sum_{\nu\ge3} f_\nu(A)\,e^{i\nu\theta}`$ (+ c.c.). Harmonic μ first
  appears at order $`A^{\lvert\mu\rvert}`$, so keeping $`\lvert\mu\rvert \le K`$ at each order in A is exact. There is
  no truncation error, unlike fixed M (`solver/inner_amp/amp_series.py` matches `solver/largeD_inner.py` to 2–4×10⁻¹⁶ at
  orders 0–3). The
  late orders of each harmonic are normalized by its exact linear form Γ(α + j - δ/2) Γ(β + j - δ/2),
  $`\delta = \langle F^2\rangle`$, and de-mixed by $`e^{-\Pi}`$. Without that, harmonics ≥ 5 never reach their
  asymptotic regime (corrections ~(νω)²/j), which is probably part of why fixed-M truncation misbehaves.
- *The higher-harmonic conditions predict F∞'s shape* (computed; compared with data). Tuning $`f_\nu`$ order by order so
  that $`S_\nu = 0`$ for $`\lvert\nu\rvert \ge 3`$ (residuals ≤ 10⁻⁹ of the linear sizes), at A = 2.72 and ω = ω∞, gives
  $`\lvert F_3/F_1\rvert = 0.055`$ and $`\lvert F_5/F_1\rvert = 0.0031`$ (the f₃ series converges: 0.0855, 0.0131,
  0.0016). The double-double solutions at D = 20–60, extrapolated in 1/n (`hp/largeD_Fratios.py`, polynomials of degree
  2–3), give $`\lvert F_3/F_1\rvert \to 0.0552`$–0.0549 and $`\lvert F_5/F_1\rvert \to 0.0034`$–0.0032 (degree 1: 0.058,
  0.0041). This was the first number the D = ∞ selection rule gave here that can be checked against the solutions, and
  it agrees to the precision of the extrapolation.
- *Leading structure and a prediction* (conjectured). At D = 4, Martín-García and Gundlach found the Fourier
  coefficients of the critical solution to decay exponentially in τ with phases linear in k, and compared them with a
  Poisson-kernel sum (their Sec. IV.2, Eq. (59))[^3]. The tuned ratios are $`f_{\nu+2}/f_\nu \approx q(\omega)\,A^2`$
  with q nearly the same for every ν (at ω∞: q = 0.00850 + 0.00114i, 0.00851 + 0.00085i, 0.00852 + 0.00082i for ν = 1,
  3, 5; roughly 1/q ≈ 8ω² - 4iω - 1.3), so $`F \approx 2\,\mathrm{Re}\big[F_1e^{i\theta}/(1 - qA^2e^{2i\theta})\big]`$
  with singularities at
  $`\lvert\mathrm{Im}\,\theta\rvert \approx \tfrac12\ln\big(1/\lvert q\rvert A^2\big) \approx 1.4`$, well inside πω/2 ≈
  6. If so, F∞ is not entire, and the harmonic decay rate (1.02 at D = 60, growing) levels off near 1.4 instead of
     growing like $`\tfrac14\ln n`$. The data support this. The measured ratios $`\lvert F_{\nu+2}/F_\nu\rvert`$, ν = 1,
     …, 9, are 0.080, 0.106, 0.118, 0.125, 0.129 at D = 60 and extrapolate (degree 3 in 1/n) to 0.055, 0.059, 0.065,
     0.069, 0.072. These are finite, close to each other and to $`\lvert q\rvert A^2 \approx 0.063`$, i.e. a decay rate
     of 1.3–1.45 per harmonic. The extrapolations are not fully converged (they still fall by 0.003–0.004 from degree 2
     to 3).
- *The harmonic-1 condition* (`solver/inner_amp/amp_flint_par.py --fit phys`, python-flint at 640 bits;
  `solver/inner_amp/zero_selection.py`, `arg_crossing.py scan13b`). With the higher harmonics tuned,
  $`S_1/S_1^{(1)} = 1 + \sigma_1A^2 + \sigma_2A^4 + \ldots`$. The late orders of harmonic ν at order k contain every
  neighbour family ν′ with |ν′| ≤ k (they enter through the label θ₀ at relative order 1/j), and the fits must include
  them all. A first basis with only ν′ − ν = ±2, ±4, ±6 (`solver/inner_amp/amp_flint.py`) is good through σ₄, biases σ₅
  by 7×10⁻⁷, and
  from order 13 on mis-tunes the higher harmonics, which wrecked σ₆–σ₈. With all families, at ω∞, J = 750 and 1000 agree
  to about 10⁻¹⁹: σ₁ = 0.74358457992 + 0.52447485276i, σ₂ = 0.11879383784 + 0.39807457035i, σ₃ = −0.05397185243 +
  0.11658742432i, σ₄ = −0.02886475753 + 0.01077835879i, σ₅ = −0.00555413676 − 0.00280595708i, σ₆ = −2.7853745790×10⁻⁴ −
  1.0776628405×10⁻³i, σ₇ = 1.0223846436×10⁻⁴ − 1.4905053530×10⁻⁴i
  (`solver/inner_amp/data/sigF_w1.0000_K15_J750_phys.json`, and `solver/inner_amp/data/sigF_w1.0000_K15_J1000_phys.json`
  for J = 1000).
- *At ω∞ the harmonic-1 condition has a nearly real zero at the measured amplitude.* The coefficients τ_k of $`\ln S_1`$
  in x = A² have arg τ_k/π = 0.878, 0.944, 0.978, 0.986, 0.992, 0.995 for k = 2–7, approaching π, as a real zero x₀
  requires (then $`\tau_k \to -1/(k\,x_0^k)`$; a complex x₀ would turn them with k). Padé approximants [1/5] to [5/1] of
  $`(\ln S_1)'`$ put the zero at A₀ = 2.728–2.756 with Im A₀ = −0.013 to −0.027 (residues 1.05–1.22, ideally 1), and the
  ratio estimates from τ₅/τ₆ and τ₆/τ₇ give 2.744 − 0.026i and 2.748 − 0.013i. The D = ∞ amplitude measured from the
  solutions is 2.70–2.72, so the zero lies within about 1% of it.
- *Across ω: where the zero is exactly real.* Two families of estimates approach from opposite sides (σ₁–σ₁₅ at ω/ω∞ =
  0.99, 1.00, 1.01, K = 31, J = 1000, `solver/inner_amp/scan31J1000/`; σ₁–σ₁₄ at the same ω, K = 29,
  `solver/inner_amp/scan29J1000/`; σ₁–σ₁₂ at the same ω, K = 25, `solver/inner_amp/scan25phys/`; σ₁–σ₁₁ at the same ω,
  K = 23, `solver/inner_amp/scan23phys/`; σ₁–σ₁₀ at the same ω, K = 21, `solver/inner_amp/scan21phys/`; σ₁–σ₉ at the
  same ω, K = 19, `solver/inner_amp/scan19phys/`; σ₁–σ₈ at five ω, 0.98–1.02, `solver/inner_amp/scan17phys/`; σ₁–σ₇ at
  seven ω, 0.97–1.03, `solver/inner_amp/scan15phys/`; earlier coarser scans agree to 10⁻⁴):

| Order k | arg τₖ = π crossing (from above) | ratio τₖ₋₁/τₖ real (from below) | effective exponent c at ω∞ |
|---|---|---|---|
| 5 | 1.0083 | 0.9821 | |
| 6 | 1.0040 | 0.9803 | 1.148 − 0.159i |
| 7 | 1.0021 | 0.9913 | 1.177 − 0.095i |
| 8 | 1.0011 | 0.9946 | 1.077 − 0.059i |
| 9 | 1.0006 | 0.9961 | 1.052 − 0.044i |
| 10 | 1.0003 | 0.9978 | 1.021 − 0.026i |
| 11 | 1.00020 | 0.99919 | 1.017 − 0.012i |
| 12 | 1.00011 | 0.99915 | 1.013 − 0.012i |
| 13 | 1.00005 | 0.99928 | 1.004 − 0.010i |
| 14 | 1.00003 | 0.99977 | 1.000 − 0.004i |
| 15 | 1.00002 | 0.99992 | 1.002 − 0.002i |

  The arg = π criterion assumes x₀ is a simple zero, $`\tau_k \to -1/(k\,x_0^k)`$; the coefficients behave as
  $`-c/(k\,x_0^k)`$ with an effective exponent c (last column, from two consecutive orders) that falls toward 1 as
  orders are added (1.177, 1.077, 1.052, 1.021, 1.017, 1.013, 1.004, 1.000, 1.002), so x₀ is a simple zero and the
  departure of c from 1 is contamination by singularities beyond it. That makes the crossings from above the
  asymptotically correct estimator. Their distance shrinks by a factor of about 0.4–0.7 per order (to 1.000019 at k =
  15, still falling), and Aitken's extrapolations of consecutive triples scatter around 1 (0.99956 to 1.00066). The
  ratio estimates, which let c float, come up from below, dip at k = 12 and rise again (0.9978, 0.99919, 0.99915,
  0.99928, 0.99977, 0.99992 at k = 10–15). Padé approximants of $`(\ln S_1)'`$ put Im A₀ = 0 at ω/ω∞ = 0.981–0.991 with
  seven coefficients, 0.987–0.998 with eight, 0.992–0.998 with nine, and with ten they straddle ω∞: 0.9949–1.0034, the
  mutually consistent [2/7], [6/3] and [4/5] at 0.9995, 1.0000 and 1.0007; with eleven, all nine approximants cross
  between 0.9975 and 1.0008, eight of them within 0.9992–1.0008 (mean 0.9999); with twelve, the five central
  approximants ([3/8] to [7/4]) agree at 0.99987–0.99991, and at ω∞ they are real to |Im A₀| ≈ 1.4×10⁻⁴, at A₀ =
  2.7195–2.7198.
- *Where that leaves it.* At twelve orders the two families give 0.99915–1.00011 (eleven: 0.9992–1.0002, ten:
  0.9978–1.0003, nine: 0.9961–1.0006, eight: 0.9946–1.0011), the twelve-coefficient Padé approximants 0.9999, and a
  third estimator the same: S₁ is numerically an entire function of A² of exponential type, and the series of
  G = e^{−κ̄A²}S₁ (same zeros, no cancellation) puts the real zero at 0.99988, A₀ = 2.7194
  ([proof/D_entire.md](proof/D_entire.md)). The truncation sequence alternates and converges: ω/ω∞ = 0.777,
  1.0156, 0.999228 and 1.000022 at M = 1, 3, 5 and 7, so that Δ is 29% above Δ∞ at M = 1, Δ = 1.619 (1.5% below) at
  M = 3 and Δ = 1.64516 (0.077% above) at M = 5. The limit is 0.999985 ± 2×10⁻⁵, the scatter of M = 7's repeated
  solves, given that the per-pair ratio stays near M = 7's ([proof/B_tail_M7.md](proof/B_tail_M7.md)).
- *How far to trust those estimates.* A planted-truth test ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md))
  ran the same estimators, through the same code, on synthetic functions of the same class: Laplace integrals over a
  Borel arc whose coefficients match the real σ₀…σ₁₂ to 10⁻⁵, with the zero planted at ω/ω∞ = 0.996–1.004. The pair
  above is not a bracket: it misses one family of shapes, and its width comes from the ratio estimate, which is
  1.3–5.4×10⁻³ low on every plant. Padé and G are biased in opposite directions by up to 8×10⁻⁴, so their agreement here
  is not evidence of accuracy. The arg crossing is the most reliable (errors −0.8 to +1.9×10⁻⁴). At twelve orders,
  calibrated on the plants, it put the zero at 0.99992–1.00019, provided S₁ has no zeros besides x₀ within |x| ≈ 9;
  twelve coefficients could not exclude those, and functions with exactly the real σ₀…σ₁₂ have their zero anywhere in
  0.996–1.002, the far cases hiding a ring of zeros. The estimates also need every σₖ to about 10⁻¹⁰.
- *Orders fifteen to twenty-two.* At each new order:
  - the new coefficient σ_K converges at 960 or 1280 bits (a 1280-bit run agrees with the 960-bit one to 3×10⁻²⁶ or
    better);
  - the arg crossing keeps falling toward 1;
  - every ring of zeros built from the known coefficients mispredicts the next one and is rejected, while the ring-free
    Borel–Padé sums predict it to 10⁻⁹–10⁻⁷;
  - the estimator range (arc plants, the Borel–Padé family, the ring-free sums, calibrated on planted functions)
    narrows.

  The order-by-order record, with the ring tests, the calibrations and the detectors, is
  [notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md) §7–14. Its numbers:

  | orders | σ_K converged to (relative) | arg crossing | ring-free sums' zero | estimator range |
  |---|---|---|---|---|
  | 15 | 5×10⁻¹³ (960 bits, J = 1000) | 1.000019 | 0.999999 and 1.000002 | 0.999975–1.000018 (arg crossing alone) |
  | 16 | 9×10⁻¹³ | 1.000010 | 1.0000005–1.0000007 | 0.999980–1.000014 |
  | 17 | 1.5×10⁻¹² | 1.0000046 | 0.9999999–1.0000004 | 0.999990–1.000009 |
  | 18 | 2.3×10⁻¹² | 1.0000024 | 0.99999997–1.0000002 | 0.999992–1.000004 |
  | 19 | 4.5–5.6×10⁻¹³ (1280 bits, J = 1250) | 1.0000015 | 0.99999998–1.00000009 | 0.999996–1.000004 |
  | 20 | 6.5–8.1×10⁻¹³ | 1.0000009 | 0.999999997–1.000000028 | 0.999997–1.000002 |
  | 21 | 1.0–1.3×10⁻¹² | 1.0000004 | 0.999999998–1.000000009 | 0.999998–1.000002 |
  | 22 | 1.4–1.7×10⁻¹² | 1.0000002 | 1.0000000019–1.0000000046 | 0.9999988–1.0000004 |

  The twenty-first order in detail. σ₂₁ converges at 1280 bits with J = 1250 (1.0–1.3×10⁻¹² relative at the three ω,
  with the J = 1500 run 1.6×10⁻³¹ away; the two off-centre nodes were computed on a second machine and reproduce the
  first's K = 41 digits at every common order). The arg crossing falls to 1.0000004,
  the factored series stays at 1.0000001 and the central Padé approximants [4/16]–[16/4] lie within 5×10⁻⁷ of 1
  ([3/17] is 1.3×10⁻⁶ below). All ten rings built from σ₀…σ₂₀ are rejected by σ₂₁ by the value detectors, with or
  without the bracket detector (they mispredict σ₂₁ by 4×10⁻⁷–10⁻², the ring-free sums predicted it to 6×10⁻¹⁰–3×10⁻⁸).
  The ring-free sums of σ₀…σ₂₁ put the zero at 0.999999998–1.000000009. Calibrated on the planted functions,
  the arg crossing puts it at 0.999998–1.000002, and the twenty-one-order estimator range (arc plants, the Borel–Padé
  family, the ring-free sums) is 0.999998–1.000002 ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md) §13).

  The twenty-second order in detail. σ₂₂ converges at 1280 bits with J = 1250 (1.4–1.7×10⁻¹² relative at the three ω,
  with the J = 1500 run 9.0×10⁻³³ away; a replica on a second machine reproduced the central file in all 23
  coefficients). The arg crossing falls to 1.0000002, the factored series to 0.99999999, and the central Padé
  approximants [4/17]–[17/4] lie within 5×10⁻⁸ of 1 ([3/18] is 2.1×10⁻⁷ below). All nine rings built from σ₀…σ₂₁ are
  rejected by σ₂₂ by the value detectors, with or without the bracket detector (they mispredict σ₂₂ by 5×10⁻⁷–10⁻², the
  ring-free sums predicted it to 3.5×10⁻¹⁰–2.8×10⁻⁸). The ring-free sums of σ₀…σ₂₂ put the zero at
  1.0000000019–1.0000000046. Calibrated on the planted functions, the arg crossing puts it at 0.9999988–1.0000002, and
  the twenty-two-order estimator range is 0.9999988–1.0000004 ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md)
  §14).

  Taken together over the last nine orders, **ω*/ω∞ = 0.999975–1.00005, Δ∞ = 1.64387 ± 0.00006 (1.64381–1.64393) from
  the D = ∞ inner equations alone** (the last two orders alone give 0.9999984–1.0000016). This is an estimator range
  over nine orders, the planted functions and the ring-free completions, not a bound. It uses no input from the finite-D
  solutions, and their value, 1.6438937454, lies inside it.

  The range assumes no zeros of S₁ nearer than x₀. Every ring that put zeros there was rejected. The rings just beyond
  x₀ fitted to all the known coefficients put the zero inside the range, and survived one coefficient at a time
  through σ₁₆. They were then rejected by
  σ₁₇, and each rebuilt set by the next coefficient: rebuilt from σ₀…σ₁₇ by σ₁₈, from σ₀…σ₁₈ by σ₁₉, from σ₀…σ₁₉ by σ₂₀
  (one of them by the bracket detector alone), from σ₀…σ₂₀ by σ₂₁, and from σ₀…σ₂₁ by σ₂₂.

  The rule itself is still a conjecture (hypotheses H1–H2, gaps (a)–(c)). Tightening the number needs more orders,
  approximants that model the competing singularity explicitly (differential or algebraic approximants), or M = 7, which
  evaluates the multiplier at real amplitude with no series to resum (done: 1.000022).
- *Shape.* The shape predictions at A = 2.72 are F₃/F₁ = 0.0551, F₅/F₁ = 0.00314 (data: above), and the D = ∞
  relation evaluated at each D's own amplitude and ω tracks the measured F₃/F₁ at D = 20–60 to within 0.004–0.006
  (0.126, 0.099, 0.087, 0.080, 0.075 against 0.130, 0.105, 0.093, 0.085, 0.080; `solver/inner_amp/harm_pred.py`,
  heuristic).

</details>

![The selection rule evaluated from the D = infinity inner problem alone, animated: the order-by-order bracket on omega closing in, the truncation sequence and the effective exponent](solver/selection.svg)

**The selection rule from the inner problem alone** (`solver/plot_selection.py`). The figure is animated: the orders
one at a time, then the truncation sequence, then the effective exponent, and then all of it together.

- **Top:** where the harmonic-1 multiplier has a real zero, order by order in the amplitude expansion. The simple-zero
  estimates (arg τ_k = π) come down from above, the floating-exponent estimates come up from below, and the shaded
  bracket between them narrows onto the line at 1, which is ω∞ from the finite-D solutions. The Padé approximants
  (ranges) and the factored series land inside it through k = 13. At k = 14 and 15 the Padé ranges reach just above its
  top edge, and at k = 15 the factored series lies inside it.
- **Bottom left:** keeping M harmonics, the error alternates in sign and shrinks fifteen- to twentyfold per pair. M = 7
  lands inside the range predicted from M ≤ 5 (dashed).
- **Bottom right:** the effective exponent of the zero tends to 1, a simple zero, which is why the estimates from above
  are the asymptotically correct ones.

The estimates as a log distance from the finite-D answer (solver/selection_zoom.svg) are in
[notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md), its last section.

![The echo's harmonic spectrum: amplitude of each odd harmonic for D = 4 to 60 with the D = infinity prediction, and the decay rate per harmonic against 1/(D-2)](solver/spectrum.svg)

**The prediction against the spectrum** (`solver/plot_spectrum.py`).

- **Left:** the amplitude |F_ν| of each odd harmonic (log scale) for D = 4 to 60, darker for larger D, with the D = ∞
  prediction dashed (F₃ and F₅ computed; beyond that the leading-order ratio |q|A² ≈ 0.063, conjectured).
- **Right:** the decay rate per harmonic, ½ ln|F_ν/F_ν₊₂|, against 1/(D−2), with extrapolations from D ≥ 20. The rate
  grows from about 0.4 at D = 4 to about 1.0 at D = 60 and levels off. For ν = 1 it extrapolates to 1.45, on the
  predicted 1.38–1.45. For ν = 5 and 9 it extrapolates to 1.34–1.37 and 1.29–1.31, still rising with the fit degree, so
  approaching the predicted band but not converged. From D = 35 the double-double runs pin harmonics above 13 to zero,
  so the D = 40 and 60 lines stop at ν = 13.

### Proposition 5: the unstable mode at infinite D is exact

Proposition 1 holds for perturbations too. So the growth rate λ = 1/γ, like ω, is selected beyond all orders, by the
same kind of fast-mode multiplier. The 1/n expansion of growing perturbations $`e^{\lambda\tau}`$ of the formal solution
gives no condition on λ, since Proposition 1's parity induction goes through with every τ-derivative of a perturbation
replaced by $`\lambda + \omega\partial_\theta`$ (`solver/inner_pert/expand_pert.py`, sympy, through order 2).

In the inner problem, though, three growth rates are exact, from symmetries:

- λ = 0, a shift of θ (`solver/inner_pert/pert_check.py`, to 6×10⁻³⁰);
- λ = 1, a shift of the time of the singularity, $`\delta Z = (\xi\partial_\xi + \omega\partial_\theta)Z`$
  (`solver/inner_pert/pert_check2.py`, with gravity, to 10⁻¹⁷⁷). It is the D = ∞ limit of the solver's gauge mode
  $`1 - \langle G(1)\rangle`$;
- λ = 2, the one the data show (λ∞ = 2 to about 10⁻⁶ from the double-double γ, `hp/gamma_dd.py`;
  [The formula](#the-formula)), which this proposition derives.

Write the inner problem in physical inner variables, ρ = r/√n and the time t, so that ξ = ρ/(−t),
$`L = \rho\,\partial_t`$ at fixed ρ and $`\xi\partial_\xi = \rho\partial_\rho`$ at fixed t, and put

```math
s = \frac{\rho^2}{2} = \frac{r^2}{2n}, \qquad y = \sqrt{s}\,Y, \qquad \sigma = \sqrt2\,s\,S .
```

**Proposition 5.**[^6] (i) In these variables the inner equations are

```math
Y_t = c\,S, \qquad S_t = c\,\Big(Y_s + \frac{Y^3}{4}\Big), \qquad c_s = \frac{c\,Y^2}{4},
```

a nonlinear heat equation in which s = r²/(2n) plays the role of time and t that of space. This is Rozali and Way's
leading-order flat-space system[^6] (their Sec. 2.2) in other variables (proof below). They contain no explicit s
or t, so they are invariant under s-translation, t-translation, the scaling (t, s, Y, S) → (at, a²s, Y/a, S/a²) and the
reparametrizations t → T(t), c → T′c.

(ii) Let (y, σ, c)(ξ, θ) be a discretely self-similar inner solution with frequency ω, regular at ξ = 0, with
y = 2Fξ + O(ξ³) and c = 1 + F²ξ² + O(ξ⁴). Let P(θ) be the periodic solution of P + ωP′ = −2F², and
$`X = \xi\partial_\xi + \omega\partial_\theta`$. Then

```math
\delta y = e^{2\tau}\Big(\frac{\xi y_\xi - y}{\xi^2} + P\,Xy\Big), \qquad
\delta\sigma = e^{2\tau}\Big(\frac{\xi \sigma_\xi - 2\sigma}{\xi^2} + P\,X\sigma\Big), \qquad
\delta c = e^{2\tau}\Big(\frac{c_\xi}{\xi} + (P + \omega P')\,c + P\,Xc\Big)
```

solves the inner equations linearized about it: an exact perturbation with growth rate λ = 2. It is regular at ξ = 0
(δy odd and δc even in ξ), it keeps c = 1 at the centre (δc = 0 at ξ = 0), and its leading profile is
δy = 2f ξ e^{2τ} + O(ξ³) with

```math
f = (2 + \omega\partial_\theta)(F + \omega F') - 2F^3 + P\,(F + \omega F') .
```

(iii) Wherever the fast-type Stokes multipliers of the background are defined (Borel summability, gap (a) below), the
multipliers of this perturbation are obtained from the background's by a linear map, and vanish when they vanish. So if
the D = ∞ critical solution is selected by Conjecture 1, λ = 2 is one of its exact growth rates.

<details>
<summary>Proof of Proposition 5</summary>

*Proof.* (i) Substitute. With ρ∂_ρ = 2s∂_s, the explicit factors of ρ cancel; `solver/inner_pert/heat_form.py` does it
in sympy, with residual 0. No coefficient depends on s or t, which gives the translations. Under the scaling every
term of each equation picks up the same power of a. Under t → T(t), Y and S are scalars and ∂_t picks up T′, which
c → T′c absorbs.

*The same system as Rozali and Way's.* Their metric is −(1−δ)A dt² + dr²/A + r² dΩ², with τ = √D t, A = 1 − A₀/D and δ =
δ₀ at leading order. Their leading-order equations ∂_r δ₀ = −2r(∂_τφ₀)² and ∂_r φ₀ = r(1−δ₀)^{−1/2} ∂_τ[(1−δ₀)^{−1/2}
∂_τφ₀] are posed in r = O(1) at times of order 1/√D, which is the inner region. With their (r, τ) identified with our
(ρ, t) and their 1 − δ₀ with our c², they read φ_s = c⁻¹∂_t(c⁻¹φ_t) and c_s = φ_t²/c in s = ρ²/2. Then Y = 2φ_t/c and S
= Y_t/c satisfy the three equations above identically (`solver/inner_pert/rw_map.py`, sympy). The cubic term's
coefficient 1/4 is not adjusted: it comes out of the map.

(ii) A generator of weight k under the scaling, acting on a self-similar solution, gives a perturbation
$`\propto e^{k\tau}`$. With τ = −ln(−t), ∂_t at fixed ρ is $`e^{\tau}(\partial_\tau + \xi\partial_\xi)`$, which is
$`e^\tau X`$ on a DSS background, and ∂_s = ρ⁻¹∂_ρ = $`e^{2\tau}\xi^{-2}\,\xi\partial_\xi`$ at fixed t. So
s-translation, $`\delta Y = Y_s`$, $`\delta S = S_s`$, $`\delta c = c_s`$, gives the first terms: for instance
$`\sqrt{s}\,\partial_s(y/\sqrt{s}) = \rho^{-2}(\rho y_\rho - y)`$. At ξ = 0 it changes c by $`\lim c_\xi/\xi = 2F^2`$
per unit $`e^{2\tau}`$, which the normalization c(t, 0) = 1 forbids. The infinitesimal reparametrization t → t − η(t)
with $`\eta = e^{\tau}P(\theta)`$ moves the scalars by $`\eta\,\partial_t = e^{2\tau}P X`$ and c by that plus
$`\eta' c = e^{2\tau}(P + \omega P')\,c`$. At ξ = 0, where Xc = 0, the two changes of c cancel exactly when P + ωP′ =
−2F². Harmonic by harmonic this reads $`(1 + i\nu\omega)P_\nu = -2(F^2)_\nu`$, and 1 + iνω ≠ 0, so P exists, is unique
and is as smooth as F². A symmetry maps solutions to solutions, so its generator solves the linearized equations.
Regularity: with $`y = \sum_j d_j\xi^{2j+1}`$ and $`c = \sum_m g_m\xi^{2m}`$, the s-translation part is
$`\sum_{k\ge0} 2(k+1)\,d_{k+1}\,\xi^{2k+1}`$ for y and $`\sum_{m\ge0} 2(m+1)\,g_{m+1}\,\xi^{2m}`$ for c, and X preserves
parity in ξ. The leading coefficient is 2d₁ + 2P(F + ω F'), with d₁ = ω²F'' + 3ω F' + 2F - 2F³
([The inner problem at large x](#the-inner-problem-at-large-x)).

(iii) Write the perturbation as δZ = 𝒟Z, where 𝒟 is a first-order differential operator in (ξ, θ) whose coefficients
(ξ⁻², ξ⁻¹, P(θ), P′(θ), constants, times $`e^{2\tau}`$) are analytic away from ξ = 0. The formal solution regular at
ξ = 0 with a given leading profile and δc(0) = 0 is unique (the same recursion as for the background), so the formal
series of δZ is 𝒟 applied to the background's. Lateral Borel–Laplace sums commute with differentiation and with
multiplication by convergent series, so the jump of δZ across the Stokes line is 𝒟 applied to the background's jump,
which is zero when the background's multipliers vanish. $`\square`$

**Check** (`solver/inner_pert/pert_check3.py 45 11`). The perturbation recursion of `solver/inner_pert/pert.py` includes
gravity, imposes δc(0) = 0 and builds in nothing about symmetries. Run at λ = 2 from the profile f above, it reproduces
the predicted coefficients in every harmonic that the Galerkin truncation resolves, for F = 2.72 sin θ + 0.15 sin 3θ,
through j = 11 at 45 harmonics. The worst relative deviation is 2.1×10⁻¹⁷⁸ (1.3×10⁻¹⁸⁰ at j = 1). With λ = 1.9 or 2.1
the same f misses by 7.5% already at the third order.

</details>

*Consequences.* The mode is physical, not gauge. The time reparametrization is pure gauge, and t-translation (λ = 1)
shifts the accumulation time. But s-translation shifts r², and r is the areal radius. A supercritical evolution
therefore forms its horizon at $`r_{\rm BH}^2 \propto p - p^*`$, so $`r_{\rm BH} \propto (p - p^*)^{1/2}`$ and γ = 1/2.
This is Rozali and Way's estimate (arXiv:1807.10283), which came from the divergence of their oscillating solutions.
Here it is the discretely self-similar counterpart, exact at D = ∞ under the conditions of the corollary below.

**Corollary.** Suppose Conjecture 1 holds, the D = ∞ critical solution has no unstable mode other than λ = 2 and the
gauge mode λ = 1, and λ(D) is continuous at 1/n = 0. Then γ∞ = 1/2.

At finite D the outer region and the 1/n corrections to the inner equations depend on r explicitly, so the symmetry is
broken and the mode survives as an ordinary unstable mode with λ = 2 + O(1/n). The data give λ = 2 + 3.0324/n
(γ = 1/2 − 0.758/n).

**The 1/n coefficients from the inner problem** ([notes/FIRST_ORDER.md](notes/FIRST_ORDER.md)). The inner equations
carry O(1/n) corrections, in integer powers only. In the heat form they are the only place where s = r²/(2n) appears
explicitly, so they are what breaks the r²-shift. Requiring the multiplier of the O(1/n) inner solution to vanish gives
the frequency's coefficient ω₁, since the outer region contributes only invertible factors at this order. First-order
perturbation theory, $`\lambda_1 = -S_{1/n}/\partial_\lambda S`$, gives λ₁. In the M-harmonic truncations, with exact
derivatives (ω = ω* + ω₁/n, Δ = Δ* + Δ₁/n, λ = λ* + λ₁/n):

| | M = 1 | M = 3 | M = 5 | fit to the solutions |
|---|---|---|---|---|
| ω₁ | −21.05 | −23.71 | −24.1485 | −24.123 |
| Δ₁ | 15.00 | 9.886 | 10.402 | 10.375 |
| λ₁ | 7.76 | 3.080 | 3.023 | 3.0324 |

The sequences converge like the truncation sequence of ω* itself, and every fitted value lies between the M = 3 and M =
5 values. At M = 5 the differences are 0.1% (ω₁) and 0.3% (Δ₁, λ₁). This is numerical evidence from truncated models,
conditional on Conjecture 1 carried one order further. M = 7 and an untruncated computation are not done.

![The first 1/D corrections from the D = infinity theory against the measured values, keeping M harmonics](solver/first_order.svg)

**One order further** (`solver/plot_first_order.py`). The graph shows how far each quantity computed from the D = ∞
equations misses the value measured on the solutions, as harmonics are added. The quantities are the echo frequency
itself (to M = 7) and its first 1/D corrections ω₁, Δ₁ and λ₁ (to M = 5). All four fall 10–20 times per pair of
harmonics.

Still open:
- that λ = 2 is the only physical unstable mode at D = ∞;
- the 1/n coefficients without truncation, and a proof of the O(1/n) matching.

The one-harmonic model's root, λ = 1.769, is not a counterexample, for two reasons. Its background is not the D = ∞
solution, and Galerkin truncation does not commute with the gauge step, which multiplies by P(θ). More in
[GAMMA.md](GAMMA.md).

### Other matter at large D

Does the mechanism behind γ∞ = 1/2 carry over to other matter? A literature survey
([matter/LITERATURE.md](matter/LITERATURE.md)) found none, and we know of no large-D study of critical collapse for any
matter other than the real scalar. A symbolic analysis ([matter/STRUCTURE.md](matter/STRUCTURE.md), scripts
`solver/matter/struct_*.py`) works out the large-D structure of several models. The deciding term is a centrifugal or
potential term V/r² in the field equation. In the inner variable s = r²/(2n) it becomes V/(2ns), so a V of order n
leaves an order-one 1/s term that breaks the s-translation of Proposition 5.

| model | D = ∞ inner problem | s-translation | prediction for γ∞ |
|---|---|---|---|
| real scalar | autonomous heat system | yes | 1/2 (Proposition 5; data: 1/2 to 5×10⁻⁷) |
| complex scalar, axion–dilaton | the same heat system | yes | 1/2; computed for the axion–dilaton to D = 80: 1/2 to about 3×10⁻⁶ |
| scalar multiplet with angular momentum ℓ ≥ 1 | heat equation plus ℓφ/(2s) | broken | not fixed by any symmetry; generically ≠ 1/2 (ℓ = 1 computed to D = 9: not yet decided) |
| Yang–Mills (type II) | the ℓ = 1 multiplet's | broken | the ℓ = 1 value |
| wave maps (σ-model), coupling η | a sin 2u/(4s) term, η-dependent | broken | η-dependent; the ℓ = 1 value as η → ∞ (its CSS branch ends at D ≈ 8.5; the DSS branch, computed to D ≈ 10.5–11: not yet decided) |

The model equations, the D = ∞ inner problems and the symmetry search are derived and checked symbolically. The
predictions for γ∞ are conjectures, tested numerically as follows.

![The critical exponent gamma against 1/D for the scalar, the axion-dilaton, the l = 1 multiplet and the sigma model's echoing and self-similar branches](solver/matter.svg)

**γ across matter models** (`solver/plot_matter.py`). The scalar and the axion–dilaton, whose large-D equations have the
r²-shift symmetry, rise toward 1/2 at the left edge. The ℓ = 1 multiplet and the σ-model's echoing branch, where the
symmetry is broken, stay well below it as far as they have been computed (D ≤ 9 and ≤ 11), and the σ-model's γ sits
under ℓ = 1's, more so at the smaller coupling. The σ-model's self-similar branch rises past 1/2 and ends at a fold at
D = 8.544. Hollow marks (σ-model, D ≥ 10) are preliminary.

<details>
<summary>The four models in detail (the model notes in matter/ hold the full record)</summary>

**Axion–dilaton and complex scalar** ([matter/CSS.md](matter/CSS.md)). The critical solution rotates in phase and is
continuously self-similar (CSS), so it solves ordinary differential equations.

- The D = 4 values are reproduced: ω = 1.176952724 and γ = 0.2641066 for the axion–dilaton (Hamadé, Horne and Stewart),
  and ω = 1.9154447 and γ = 0.3871055 for the free complex scalar (Hirschmann and Eardley).
- Followed to D = 80, the axion–dilaton's γ rises from 0.264 to 0.490. Free fits put λ∞ − 2 at 10⁻⁵ and falling about
  threefold per added power of 1/n, and fits with λ∞ = 2 imposed fit better at every order. They give γ = 1/2 − 0.900/n
  + …, against 1/2 − 0.758/n for the real scalar.
- As predicted, the solution has the real scalar's large-D structure, with weak gravity inside the light cone and an
  n-free inner region at x ~ √n. The inner equations, with the target curvature included, have no explicit s, so the
  r²-shift gives λ = 2.
- A winding-number count finds a single unstable mode besides the gauge mode at D = 4, 10, 20 and 40.
- The selection rule agrees with a second, truncation-free test. The D = ∞ Stokes zero gives ω∞ = 3.1998939 for the
  axion–dilaton and 3.9789695 for the free complex scalar, and the finite-D frequencies extrapolate to 3.1994 and 3.9784
  (agreement 1.6×10⁻⁴ and 1.3×10⁻⁴, relative).
- Clark and Pimentel's large-D CSS solution, whose radius exponents go to 0, is a different solution, a real scalar with
  no regular centre and no analytic light cone. So the γ∞ = 1/2 mechanism needs a regular centre, an analytic light cone
  and the inner scaling, as well as no 1/r² term.

**Scalar multiplet with ℓ = 1** ([matter/ELL.md](matter/ELL.md)). The repository's DSS solver, adapted to the
ℓ-multiplet and checked against the main solver at ℓ = 0 (Δ to 9×10⁻¹⁴), reproduces the published D = 4 values: Δ =
0.4598611 and γ = 0.118904, against 0.460 ± 0.002 and 0.119 ± 0.001 (Olabarrieta, Ventrella, Choptuik and Unruh 2007).
Followed up in D:

| D | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| Δ | 0.4598611 | 0.7833439 | 0.9115281 | 0.9639878 | 0.9837905 | 0.988205 |
| γ | 0.118904 | 0.215509 | 0.265565 | 0.295733 | 0.316203 | 0.331286 |

Beyond D = 9 the period is selected ever more weakly (|dΔ/dF| ≈ 4×10⁵, a level the ℓ = 0 solution does not
reach even at D = 21), and continuation needs steps of 0.05 in D, so the run stops there.

Six points do not decide γ∞. Free fits put λ∞ anywhere from 0.55 to 3.95, and fixing λ∞ = 2 fits as well. Compared with
ℓ = 0 at the same D, λ₁ − λ₀ falls roughly like 5.6/n, and windowed fits of its limit bracket λ₁∞ − 2 heuristically in
0.09–0.31 (γ ≈ 0.43–0.48). That leans toward the predicted γ∞ ≠ 1/2, but it is not a result.

Δ peaks near 0.988 at D ≈ 9 and then falls, so its limit looks finite and below the ℓ = 0 value of 1.6439. Settling γ∞
needs ℓ = 1 out to D ≈ 15–20, which needs the double-double solver's tools (frozen harmonics, nonlinear elimination). At
ℓ = 2, an evolution gives Δ = 0.1193 at D = 4 (published 0.119 ± 0.003), but the periodic solve did not converge.

**σ-model, self-similar (CSS) branch** ([matter/SIGMA.md](matter/SIGMA.md)). The D-dimensional equations are checked
against Bizoń and Wasserman's at D = 4, and the D = 4 values are reproduced: λ ≈ 5.14, γ ≈ 0.18, and the horizon
thresholds. Continued in D at fixed coupling η = 0.14, γ rises from 0.188 at D = 4 to 0.5135 at a fold at D = 8.544,
where the branch ends. In flat space it collapses onto a singular cone (u ≡ π/2) as D → 8, with λ → 2. So this branch
never reaches large D and cannot test γ∞. Its γ ends near 1/2 for a different reason. The test of the prediction needs
the σ-model's DSS branch.

A by-product supports the selection rule in a second model. At η = 0.14 the zero of the D = ∞ Stokes multiplier for the
CSS ground state, A₀ = 1.9225686, matches the finite-D ground state extrapolated to D = ∞, 1.9226 ± 0.0003 (a spread
over the fit's degree).

**σ-model, echoing (DSS) branch** ([matter/SIGMA_DSS.md](matter/SIGMA_DSS.md)). Continued in 1/η from the ℓ = 1
solution (the σ-model's limit as η → ∞), the branch reproduces Husa et al.'s D = 4 values: Δ to 0.6% or better for
η ≥ 0.225 and γ to about 10⁻³, with the DSS–CSS transition at η_c = 0.170 (Lechner et al.: about 0.17), and one
physical unstable mode at D = 6. Continued in D at η = 1 and η = 0.3 (15 Fourier modes; 23 change λ by at most 10⁻⁴),
it shows no fold to D = 10.5 and 11. From D = 4 to 9 its γ lies below the ℓ = 1 value by a nearly D-independent offset,
about −0.003 at η = 1 and −0.015 to −0.017 at η = 0.3, growing as η falls, the direction the prediction expects.
At D = 4 the echoing period Δ(η) is not monotonic: it has a minimum at η = 6.98019, with Δ = 0.45980936174, from a
second solver on the multishoot engine ([matter/SIGMA_DSS.md](matter/SIGMA_DSS.md) §11). It agrees with the Fourier
solver to that solver's truncation (1.2–2.1×10⁻⁹ at k_c = 39), and its own resolution error at M = 48 is about
10⁻¹¹ (the change to M = 64).

γ∞ is not established. Fits of λ(D) on 5 ≤ D ≤ 9 give γ∞ from 0.37 to 0.57 (a spread over fit choices), fit about as
well with λ∞ = 2 imposed, and get worse when D = 10 is added. The points above D ≈ 10 are preliminary, because of a
near-null band in the Jacobian and an unexplained drift of the gauge mode's root.

</details>

## Limits and open problems

- **Walls in general.** Every wall met so far was the method's: each moved when the digits, the series or the steps
  changed, and Δ(D) stayed smooth through it. [notes/WALLS.md](notes/WALLS.md) lists them and what they share.
- **The large-D wall.** The double-double continuation stalls near D = 73 in its working layout and near 78 with the
  last node moved toward the horizon. The horizon series' radius of convergence falls with the accuracy of the horizon
  data, R = R₀ + C ln(1/δ)/(n − 1), so Newton needs a guess good to about e^{−0.3 n}, and no predictor from stored
  points supplies it ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md); [notes/QUAD_DOUBLE.md](notes/QUAD_DOUBLE.md),
  sections 12–13).
  - An exact Taylor continuation in D (the asymptotic numerical method, with the dimension entered as a jet through the
    kernel) carries the chain past the wall, to D = 259.899 ([ALGORITHM.md](ALGORITHM.md), section 3). It does so only with
    harmonics 5–13 of the centre profile held on a fit of the full solutions. Held on a trend instead, they put Δ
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
  et al. read a power law Δ → 0. The readings separate below D ≈ 3.04. The double-double family ends at its sonic closing,
  D ≈ 3.0431, and the tilted-chart march (#1153) continues past it to D = 3.02 ([notes/LOW_D_BELOW.md](notes/LOW_D_BELOW.md); [Below D = 4 and the limit D → 3](#below-d--4-and-the-limit-d--3), the limit graph).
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
- **The critical exponent, and why γ∞ = 1/2: [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact).**
  λ = 1/γ is also selected beyond all orders. In the inner problem λ = 0, 1 and 2 are exact, from symmetries, and the λ
  = 2 mode, from the r²-shift of the inner heat equation, explains γ∞ = 1/2. The 1/n coefficient 3.0324 is reproduced to
  0.3% by the five-harmonic O(1/n) inner problem. Open: that λ = 2 is the only unstable mode at D = ∞.
- **Open:** the D = ∞ selection rule itself. Without gravity the multiplier is C(n,s) (Proposition 2), asymptotically a
  $`{}_2F_0`$ Stokes constant (the inner problem), and propagation inside the light cone cannot change whether it
  vanishes (Proposition 3). With gravity, their vanishing with three and five harmonics, and without truncation, selects
  ω ever closer to ω∞ (to within 5×10⁻⁵ without truncation, at twenty-two orders), with the measured shape
  ([above](#the-inner-problem-at-large-x)). What remains:
  - to converge these further (M = 9 and radius checks of M = 7; the amplitude series beyond its twenty-two computed
    orders across ω);
  - to see whether the harmonic-1 condition lands exactly on ω∞;
  - to prove the working hypothesis that this is the selection rule.

  That would be an equation for ω∞ and F∞ alone, from which Δ∞ would follow to any precision.
- **Checked at D = 30 and 45, and at D = 61 at one resolution: one physical unstable mode.** The zeros of the
  growth-mode determinant were counted by the argument principle, as Hirschmann and Eardley[^24] and Gundlach[^3] counted
  theirs, in −0.08 < Re λ < 6.18 and a full period in Im λ, which
  holds the growth rates of both symmetry sectors ([notes/MODE_COUNT.md](notes/MODE_COUNT.md); at D = 61 also to Im λ =
  3.5ω and to Re λ = 12, figure below). Besides λ_phys there are only the τ translation (λ = 0) and a gauge mode of the
  formulation at λ = 1 + ⟨c₁⟩ (a change of time coordinate that keeps the light cone at x = 1). That gauge rate equals
  4πμ/Δ, with μ Reiterer and Trubowitz's parameter[^10], so at D = 4 it is the surface gravity of the self-similarity
  horizon that Gundlach, Hilditch and Martín-García give[^9], 0.6138552748. It rises to 0.97115850 at D = 244.64 and
  tends to 1 as 1 − 7.4165644/n + 107.5086/n² − 1530/n³ (numerical evidence, a fit over D = 20 to 245;
  [notes/MODE_COUNT.md](notes/MODE_COUNT.md) §10). A planted-zero test runs
  a synthetic determinant through the same code and counts what was planted in all 8 cases. A second resolution (M = 48)
  without the high-harmonic cut found one extra pair at D = 30, but on a layout whose centre series barely converged. On
  a fitted layout the full count is 0 in every box (#250, #260). Open:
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

`./reproduce.sh` reruns the headline numbers and prints PASS / FAIL / SKIP for each check, with the expected value next
to the computed one. Its 14 checks (13 without the hpkernel module) are:

- the data and the Values table;
- the rational formula;
- Δ∞ from five analytic fits on all cleaned points;
- the held-out test (fit on D ≤ 45, predict 45–61);
- the theory checks of Propositions 1–3, the Stokes constant C(n,s) and both inner-multiplier methods.

It takes about 6 minutes on a busy 2-core machine and 2–3 on an idle laptop, and `--full` adds the Proposition 4 check
(15, or 14 without hpkernel).

The tools that the text names as the source of a number take inputs (a state file, M and A and ω, a path) and are not
run bare. Their usage lines, with every option in the docstring, are `python3 hp/gamma_dd.py out.jsonl STATE.npz ...`,
`python3 hp/modecount_test.py STATE.npz`, `python3 hp/gamma_m48_gap.py solve|analyze|qd|lam|lamres ...`,
`python3 solver/inner_amp/amp_flint_par.py wf K J [prec_bits] [--procs N] [--fit phys ...]` and
`python3 solver/inner_stokes/hier.py M A wf [--fixA] [--x=...] [--schur] ...`.

It needs numpy, scipy, mpmath and sympy. Two parts are optional and skipped if missing. They are python-flint (the
Borel–Darboux check) and the compiled double-double kernel (the checks on saved solutions), which is built with
`hp/build.sh` and needs Rust and maturin.

The saved solutions in `hp/data/states/` (53 states, about one per unit of D from 8.25 to 60, about 1 MB) are what the
profile scripts read (`hp/states.py`). `hp/dinf_budget.py` tabulates how Δ∞ moves with model, degree, fit range,
cleaning and data snapshot.

### Software: the Rust kernel

The kernel, its backends, its use from Python, the double-double residual, the exact Jacobian and growth-mode
matrix, the build and tests, the performance notes, the file layout and the limits are in [SOFTWARE.md](SOFTWARE.md).
The requirements and setup steps are in [SETUP.md](SETUP.md), with the Python packages in
[requirements.txt](requirements.txt). To build:

```sh
pip install .                     # maturin build, enables the python feature
cargo test --release              # backend equivalence tests, no Python needed
python tests/test_bindings.py     # bindings test, after pip install .
./build.sh main                   # wheel into dist/, plus ablation variants with ./build.sh all
hp/build.sh                       # double-double solver, built for this machine's instruction set
```

### Raw data

The raw output of the runs (solver states, per-point records, attempts files, checkpoints and logs) is in a separate
repository, [choptuik-large-d-raw](https://github.com/nmoinvaz/choptuik-large-d-raw), one folder per task and
machine. Its [INDEX.md](https://github.com/nmoinvaz/choptuik-large-d-raw/blob/main/INDEX.md) says what each folder
holds and which task produced it. This repository keeps the code and what is derived from the runs (CSVs, graphs,
notes), plus the raw files that its scripts and checks read in place. A note or script that cites "raw/T76 84517a1"
means folder `T76/` at that commit of the raw-data repository. Commands that need raw data clone it beside this
repository:

```
git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw
```

Files that were moved out of this repository are listed with their new paths in its
[MOVED_FROM_MAIN.md](https://github.com/nmoinvaz/choptuik-large-d-raw/blob/main/MOVED_FROM_MAIN.md).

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
