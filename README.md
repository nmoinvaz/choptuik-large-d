# choptuik-large-d

Computed values and proofs for critical gravitational collapse of a scalar field in D spacetime dimensions.

A scalar field tuned to the threshold of black-hole formation approaches Choptuik's critical solution[^1]. That solution
is discretely self-similar: it repeats itself on ever smaller scales, each time smaller by a factor e^Δ. Just above the
threshold the black hole's size scales like (p − p*)^γ in the tuning parameter p. The echoing period Δ and the critical
exponent γ are the same for all initial data and depend on D.

- **The discretely self-similar (DSS) solution exists** for every real D ≥ 175 and at D = ∞ (certified,
  computer-assisted).
- **Δ tends to a finite limit**, Δ∞ = 1.643893745125357514 ± 8.7×10⁻¹⁹ (a rigorous enclosure).
- **γ tends to 1/2**, from an exact growth rate at D = ∞ and the standard relation γ = 1/λ[^2].
- **Δ is solved from D = 3.0000056 to 10⁵**, and one fitted formula gives Δ and γ from D = 4 up (numerical evidence).
- **Δ and γ also follow from D = ∞ alone**, without a fit. At D = 4 this gives Δ to 4×10⁻⁹ and γ to 1.2×10⁻⁷ (numerical
  evidence).
- **There are more DSS solutions.** Six are solved at D = 4, and at D = ∞ 62 are solved, up to number 125, and the
  first eleven are followed to finite D (numerical evidence). The second exists for every real D ≥ 10,002 and at D = ∞
  (certified, computer-assisted).
- **Below D = 4 the solution changes.** A nonspherical perturbation grows below D = 3.973, and below D = 3.4627 it
  has light rings (numerical evidence).
- **There are smooth continuously self-similar (CSS) solutions**, infinitely many at every real D > 3 (computer-assisted
  proof).

[![Choptuik's solution over the whole range of dimensions: echoing period, critical exponent, error, and the ranges of the solvers, formulas and proofs](hp/data/whole_range_small.svg)](hp/data/whole_range.svg)

The echoing period and the critical exponent of Choptuik's solution at every D solved, the error of each period, and the
range of each solver, formula and proof. The outlined ranges were published by others.
[METHODS.md](METHODS.md#the-points-of-the-detailed-figure) shows the fit up to D = 79 in detail.

**[All graphs](https://github.com/nmoinvaz/choptuik-large-d-graphs)** of the project, by topic, each with what it shows.
Some move, such as the [two light rings](https://github.com/nmoinvaz/choptuik-large-d-graphs/blob/main/light/L019-choptuik-two-rings-merge.svg)
of Choptuik's solution below D = 3.463.

Papers (PDF drafts, not reviewed outside this project):

**Physics** (computed)

- [*A family of discretely self-similar solutions of the collapsing scalar field*](paper/family/dss_family.pdf): the 62
  solutions at D = ∞, the scaling law of their periods and their growing
  modes.
- [*Critical collapse of a scalar field close to three dimensions*](paper/lowd/dss_lowd.pdf): the echoing period and the
  critical exponent from D = 4 down to 3.0000056.
- [*Light rings and nonspherical instability in critical collapse below four dimensions*](paper/light/dss_light.pdf):
  where nonspherical perturbations of Choptuik's solution start to grow, and its light rings below that.
- [*Critical collapse from three to infinite dimensions*](paper/physics/dss_physics.pdf): the computed values and the
  limit of many dimensions.

**Mathematics** (computer-assisted proofs)

- [*The discretely self-similar critical solution in every dimension D ≥ 175*](paper/math/dss_math.pdf): the solution
  exists, and what fixes its period.
- [*Infinitely many smooth self-similar solutions of the Einstein–scalar equations in every dimension
  D ≥ 4*](paper/echofree/echofree.pdf): the CSS solutions.

## Results
<a id="main-results"></a>

Status words: *proved* (by hand), *checked symbolically* (sympy), *certified* (computer-assisted, the trusted code
named), *conditional* (the hypothesis named), *conjecture* and *numerical evidence*. Each ± says what kind of error bar
it is.

| Result | Value | Status |
|---|---|---|
| [The DSS solution exists](#what-is-proved-and-how) | for every real D ≥ 175 and at D = ∞ | certified |
| [A second one exists](#what-is-proved-and-how) | for every real D ≥ 10,002 and at D = ∞ | certified |
| [The first has one growing mode](#what-is-proved-and-how) | for every real D ≥ 772 and at D = ∞ | certified |
| [Limit of Δ](#the-limit-d--) | finite, enclosed to 18 decimals | certified |
| [Limit of Δ, fitted](#the-limit-d--) | two fits of the points agree with it | conditional on Δ analytic in 1/D |
| [Limit of γ](#the-critical-exponent) | 1/2 | certified for 1/λ; γ = 1/λ is the standard scaling argument[^2] |
| [Δ(D)](#values) | solved from D = 3.0000056 to 10⁵ | numerical evidence |
| [γ(D)](#the-critical-exponent) | solved from D = 3.00001 to 32,000 | numerical evidence |
| [One formula](#the-formula) | a ratio of polynomials in 1/(D − 2), D ≥ 4 | numerical evidence (a fit) |
| [Without a fit](#derived-from-d--) | Δ of solutions 1 to 7 and γ, from a series around D = ∞ | numerical evidence |
| [Toward D = 3](#below-d--4-and-the-limit-d--3) | Δ has a minimum near D = 3.0011 and rises below it | numerical evidence; the limit is open |
| [Light rings](#light-rings-below-d--3463) | two below D = 3.4627, none above | numerical evidence; certified for the stored solution |
| [Nonspherical perturbations](#light-rings-below-d--3463) | one grows below D = 3.973; from D = 4 up all computed ones decay | numerical evidence |
| [At the Cauchy horizon](#past-the-light-cone) | the field's slope stays finite for D ≥ 4, not below | numerical evidence |
| [Further DSS solutions](#further-dss-solutions) | 61 more at D = ∞, up to number 125; ten of them at every D from 56 up | numerical evidence |
| [Growing modes of solution n](#further-dss-solutions) | 2n − 1 at D = ∞, for n = 1 to 11 | certified for n = 1 and 2; else numerical evidence |
| [CSS solutions](#continuously-self-similar-solutions) | infinitely many at every real D > 3 | computer-assisted proof |
| [Their drift rates](#continuously-self-similar-solutions) | one formula for every D | numerical evidence |
| [Why Δ∞ has its value](SELECTION.md) | the selection rule | conjecture; certified for a model with one harmonic |

## What is proved, and how

| Result | What it says | Status |
|---|---|---|
| The DSS solution exists | for every real D ≥ 175 and at D = ∞, exactly one in an explicit small ball; also at D = 150 and D = 100 alone ([proof](proof/A_all.md)) | certified |
| A second DSS solution exists | for every real D ≥ 10,002 and at D = ∞, exactly one in a small ball of its own ([proof](proof/A_all_second_box.md)) | certified |
| The first has one growing mode | exactly one growing spherical mode for every real D ≥ 772 and at D = ∞ ([proof](proof/A_all_modes_box.md)) | certified |
| Proposition 1 | no order in 1/D fixes the period ([proof](LARGE_D.md#proposition-1-the-1n-expansion-never-fixes-the-period)) | proved; checked symbolically |
| Exact inner modes | the growth rates 0 and 1 at D = ∞, from the shifts of phase and time, are exact ([proof](PROOF.md), section 2) | proved |
| Proposition 5 | at D = ∞ the inner problem, in s = r²/(2(D − 2)), is a nonlinear heat equation, and a shift of r² is an exact mode with λ = 2 ([proof](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact)) | proved; checked symbolically |
| γ∞ = 1/2 | the limit of γ, from γ = 1/λ | certified that 1/λ tends to 1/2; γ = 1/λ is the standard scaling argument[^2] |

Both solutions are regular at the center and analytic across the past light cone. Each forms one curve, continuous in
1/(D − 2). The first one's growing mode is counted among modes that are smooth across the past light cone, apart from
the shift of time. Its rate λ is exactly 2 at D = ∞ and tends to 2.

Not covered: other solutions far from these two, the region far outside the light cone, and modes that are not
spherical.

How each result was established, and who checked it:

| Result | How, and what it assumes | Reviews |
|---|---|---|
| The DSS solution exists | a contraction in a space of power series with every harmonic, in ball arithmetic; no condition on the period | [box](proof/A_all_box_review.md), [finite D](proof/A_all_finite_review.md), [D from 200](proof/A_all_box4_review.md), [D from 175](proof/A_all_box5_review.md); for D ≥ 200 also a [second program](proof/A_all_box_second.md), reviewed too |
| A second DSS solution exists | the same contraction around its own center | [D = ∞](proof/A_all_second_review.md), [program](proof/A_all_box_code_review.md), [cutoff](proof/A_all_second_box_tau_review.md); a [second program](proof/A_all_second_nk.md) at D = ∞ only |
| The first has one growing mode | a certified count at D = ∞, two lines that no mode crosses down to D = 772, and an energy estimate for modes that are only smooth | [D = ∞](proof/A_all_modes_review.md), boxes [1](proof/A_all_modes_box_review.md), [2](proof/A_all_modes_box2_review.md) and [3](proof/A_all_modes_box3_review.md), [energy](proof/A_all_modes_energy_review.md); one program |
| Proposition 1 | parity induction on the formal series | — |
| Exact inner modes | symmetries | — |
| Proposition 5 | symmetry, explicit series, Borel sums that commute with the generator | — |
| γ∞ = 1/2 | Proposition 5 and the count of growing modes; assumes γ = 1/λ and that only spherical modes matter | as for the growing mode |

The two certificates trust python-flint, FLINT and the error bound of float64 matrix products. Their code is
[`nk_box.py`](solver/inner_conv/nk_box.py) and [`nk_cert.py`](solver/inner_conv/nk_cert.py) for the solution, and
[`mode_cert.py`](solver/inner_conv/mode_cert.py) and [`mode_box.py`](solver/inner_conv/mode_box.py) for the modes.
[SELECTION.md](SELECTION.md#what-is-proved-and-how) has the same two tables for the selection rule, with Propositions
2–4.

In Lean 4 with Mathlib, 99 of the 105 formal results listed in [proof/FORMAL.md](proof/FORMAL.md) §3 are proved too
([lean/](lean/)), using only Lean's three standard axioms. They include Propositions 1–4 and Proposition 5's heat form
and λ = 2 mode. One theorem can be read with nothing but Mathlib:
[`MainEchoFree.lean`](lean/DSS/MainEchoFree.lean), on CSS solutions for 3 < D < 6.

## The critical solution

### Values

Δ and γ at five dimensions (numerical evidence):

| D | Δ | γ |
|---|---|---|
| 4 | 3.445452402 | 0.37396072 |
| 5 | 3.2217019446 | 0.413126936 |
| 10 | 2.521078920 | 0.455587938 |
| 20 | 2.112080155 | 0.4737106 |
| 50 | 1.841659503 | 0.487364941 |

[METHODS.md](METHODS.md#the-values-and-where-they-come-from) has the whole table from D = 4 to 1000 with more digits,
and the source and the error of each value.

From D = 100 up each value here is a full solve: the whole system, solved at that D alone. The error in brackets is an
estimate, not a bound ([how it is made](METHODS.md#the-kinds-of-rows-in-hpdatadelta_allcsv)). γ at these D is in
[The critical exponent](#the-critical-exponent).

| D | Δ (error) |
|---|---|
| 100 | 1.745026484432823113 (3.0×10⁻²³) |
| 200 | 1.695088752462195687 (4.9×10⁻²⁰) |
| 250 | 1.684955205941560365 (2.1×10⁻²⁵) |
| 300 | 1.678171015400871496 (1.7×10⁻²⁵) |
| 519 | 1.663780871388325110 (9.1×10⁻²⁶) |
| 1,000 | 1.654240854145891716 (4.7×10⁻²⁶) |
| 2,000 | 1.649074313745289309 (6.5×10⁻²⁶) |
| 4,000 | 1.646485794200099301 (6.4×10⁻²⁶) |
| 8,000 | 1.645190212271047261 (7.0×10⁻²⁶) |
| 10,000 | 1.644930989750304409 (4.4×10⁻²⁶) |
| 20,000 | 1.644412438391850588 (1.8×10⁻²⁵) |
| 32,000 | 1.644217945056575517 (2.5×10⁻²⁵) |
| 50,000 | 1.644101239472611796 (2.2×10⁻²⁵) |
| 100,000 | 1.643997495140069417 (1.2×10⁻²⁴) |

In all there are 1199 double-double points (about 32 digits), D = 8.25–67.77, and 195 full solves, D = 74–10⁵, besides
the points at lower D. Two files hold them:

- [`hp/data/solutions_all_D.csv`](hp/data/solutions_all_D.csv): every solved point of every DSS solution.
- [`hp/data/delta_all.csv`](hp/data/delta_all.csv): Δ from D = 3.04315 to 10⁵ to more digits, each with its error, what
  that error is, and its source.

### The formula

One rational function of ε = 1/(D − 2) fits Δ and γ at every D ≥ 4 (numerical evidence; an empirical fit, not a law):

```math
\Delta(D) = \frac{a_0 + a_1 \varepsilon + a_2 \varepsilon^2 + \cdots + a_8 \varepsilon^8}{1 + b_1 \varepsilon + b_2 \varepsilon^2}
```

```math
\gamma(D) = \frac{\tfrac{1}{2} + e_1 \varepsilon + e_2 \varepsilon^2 + \cdots + e_7 \varepsilon^7}{1 + f_1 \varepsilon + f_2 \varepsilon^2}
```

- Constants: eleven for Δ and nine for γ, fitted on every computed point 4 ≤ D ≤ 30.2, in
  [`formula_coefficients.json`](solver/data/formula_coefficients.json).
- Error in Δ: within each fitted point's precision, and within 5.8×10⁻⁸ of the double-double points from D = 30.2 to
  67.77, which it never saw. That misfit on unseen points is the formula's bar.
- The rational γ formula is within 1.2×10⁻⁹ of the double-double points for D ≤ 30 and
  off by 1.0×10⁻⁷ at D = 61.
- Ends: at D = 4 it gives Δ = 3.4454524 and γ = 0.3739610. As D → ∞, Δ ≈ 1.6439 + 10.37/n and γ ≈ 1/2 − 0.758/n, with
  n = D − 2.
- Date and credits: the formula, with this start at large D, is from 19 October 2026 (commit 1e7743efd). Ecker, Ecker &
  Grumiller's paper of 4 November 2026[^23] gives Δ ≈ 1.6439 + 10.37/D from their own points, and the two agree.
- Older fits for γ: 0.466(1 − e<sup>−0.408 D</sup>) by Bland et al.[^4] and ½(1 − 1/D) by Emparan and Herzog[^27]. A
  ratio of polynomials is the form of Padé's approximants[^28].

A second fit, a Chebyshev series for Δ, was made on 1411 values from D = 3.031 to 5×10⁴. It also matches six solves down
to D = 3.02 that it was not fitted on (numerical evidence; an empirical fit). Its 57 coefficients are in
[a file](hp/data/formula_cut_refit_ns-18.2_K56_allrows.json). With each of the 118 full solves from D = 74 to 215 left
out in turn, it predicts that solve within 1.5×10⁻²³. Take those misses as its error: it failed its registered error-bar
test.

It does not fix Δ at D = 3. Made with 57 and with 49 terms, the two fits give 1.47 and 1.99 there. Its variable maps a
cut plane onto a disc, as in series that Ciulli and Fischer and Frazer used in 1961[^29].
[notes/FORMULA_FORMS.md](notes/FORMULA_FORMS.md) has both fits in full.

### Derived from D = ∞

The equations at D = ∞ also give Δ and γ at finite D, with no solve there and no fit. Both are power series in
1/(D − 2), computed one term after the other and summed by Padé approximants (numerical evidence; that the sums converge
is not proved).

[![Echoing period of solutions 1 to 7: derived lines through solved points, and the difference between the two](solver/inner_conv/data/large_d_period_small.svg)](solver/inner_conv/data/large_d_period.svg)

The echoing period of solutions 1 to 7: derived lines and solved points, and below it how far they are apart. For
solution 1:

| D | Relative difference in Δ | in γ |
|---|---|---|
| 3.5 | 5×10⁻⁷ | 8×10⁻⁶ |
| 4 | 4×10⁻⁹ | 1.2×10⁻⁷ |
| 5 | 3×10⁻¹² | 3×10⁻¹⁰ |
| 10 | 3×10⁻²² | below 10⁻¹⁵ |

It works down to D = 3.15 for Δ and 3.3 for γ ([notes/DERIVED_PERIOD.md](notes/DERIVED_PERIOD.md),
[notes/DERIVED_RATES.md](notes/DERIVED_RATES.md)).

### The limit D → ∞
<a id="is-the-period-analytic-in-1d"></a>

Δ has a finite limit, Δ∞ = 1.643893745125357514 ± 8.7×10⁻¹⁹: a rigorous enclosure, certified
([What is proved, and how](#what-is-proved-and-how)). The computed points give two estimates that agree with it. Both
assume that Δ is analytic in 1/D, and neither bar is a bound:

- The double-double points to D = 67.77 give Δ∞ = 1.6438937454 ± 3.0×10⁻⁹, the center of 48 fits less an offset measured
  on planted truths, functions whose limit is known. The bar is an estimator range.
- The full solves give Δ∞ = 1.643893745125357513722869 ± 5.9×10⁻²⁴, from 20 full solves, D = 250–8000. The bar is the
  spread of up to 12 fits times a factor of 2.7 calibrated on planted truths.

The solves at D = 10⁴ and 2×10⁴, made after the second fit, differ from its prediction by +0.44 and −0.35 times their
spread. Analyticity in 1/D is numerical evidence, not proven: fitted on D ≤ 45, the 1/D series predicts the points up to
D = 60.1 to 6×10⁻¹³ ([notes/DINF_FITS.md](notes/DINF_FITS.md#is-the-period-analytic-in-1d)).

### The critical exponent
<a id="unstable-modes"></a>

γ is 1/λ, with λ the growth rate of the one growing mode[^2]. It is solved at 67 points, D = 8.25–61, good to about
10⁻¹² for D = 16–58 (the change from 32 to 48 points in τ), at 35 points, D = 74–32,000, and at 104 from D = 3.00001
to 8.2 (numerical evidence):

| D | γ |
|---|---|
| 74 | 0.491003641148712942 |
| 106 | 0.493489318627400805 |
| 158 | 0.495502814639995039 |
| 250 | 0.497091748583586883 |
| 300 | 0.497560029999994974 |
| 519 | 0.498568971778188292 |
| 1,000 | 0.499249993987938241 |
| 2,000 | 0.499622985318640944 |
| 4,000 | 0.499810984105300337 |
| 8,000 | 0.499905364200746272 |
| 10,000 | 0.499924270858367995 |
| 20,000 | 0.499962114903925607 |
| 32,000 | 0.499976316999391567 |

At large D, λ = 2 + 3.0324521676/n − 34.381300/n² + … , with n = D − 2. The points from D = 250 up
give γ∞ = 1/2 to about 3×10⁻²⁴, a spread over fit choices and not a bound (numerical evidence). That assumes λ is a
series in 1/n.

Why 1/2: at D = ∞ a shift of r² is an exact mode with λ = 2
([Proposition 5](LARGE_D.md#proposition-5-the-unstable-mode-at-infinite-d-is-exact), proved). No other spherical mode
grows there, apart from the shift of time (certified). [GAMMA.md](GAMMA.md) has the data, the fits and the argument.

The single mode is certified for D ≥ 772. Below that it was counted at D = 3.003, 3.5, 3.8 and at six dimensions from 4
to 61, at D = 61 at one resolution only (numerical evidence, [notes/MODE_COUNT.md](notes/MODE_COUNT.md),
[notes/GROWING_MODES_LOW_D.md](notes/GROWING_MODES_LOW_D.md)). At other D it is assumed.

### Below D = 4 and the limit D → 3

As D falls from 4, Δ rises to 3.4668 near D = 3.76. Δ has a minimum, 1.917, near D = 3.0011 and rises below it, to 2.966
at the lowest solved point, D = 3.0000056 (numerical evidence). Whether Δ has a limit at D = 3 is open. No law we tried
follows the points down to there ([notes/LOW_D_LIMIT.md](notes/LOW_D_LIMIT.md)).

[![The first solution's echoing period at every D, then D = 3 to 4, then D = 3 to 3.1 stretched toward D = 3](solver/rt/rt_low_end_small.svg)](solver/rt/rt_low_end.svg)

The first solution over the whole range, then enlarged twice toward D = 3.

The maximum agrees with the published one within its error:

| Source | D of the maximum | Δ there |
|---|---|---|
| double-double points at D = 3.70–3.80 | 3.755725 | 3.46677169 |
| Ecker et al.[^5], both ± 10⁻⁶ | 3.755726 | 3.466772 |

- Three methods reach down: double-double solves to D = 3.04315, a tilted chart to 3.0062, and solves in Reiterer and
  Trubowitz's variables[^10], with the equations Ecker et al. wrote for every D[^23], to 3.0000056
  ([notes/LOW_D.md](notes/LOW_D.md), [notes/RT_LOW_END.md](notes/RT_LOW_END.md)).
- The exponent γ falls to 0.0681 near D = 3.0000111 and rises below it ([GAMMA.md](GAMMA.md), section 1.4).
- Ecker et al.[^5] fit their values to Δ ≈ 3.88 (D − 3)^0.15, which goes to 0 at D = 3. For that, Δ would have to turn
  down again below D = 3.0000056.
- [notes/LOWD_FIGURES.md](notes/LOWD_FIGURES.md) compares that law, Bland's point at D = 3.02[^4] and our own fit for
  3 < D ≤ 4.

### Light rings below D = 3.463

Below D = 3.4627 the solution has two light rings: null geodesics that circle the center, never leave, and shrink with
the solution. As D rises the two rings approach each other and merge at D = 3.4627. Above that D, so at D = 4 too, there
is none (numerical evidence, [notes/RING_END.md](notes/RING_END.md)). Below D = 3.0296 a second pair of rings exists. It
ends where light oscillates about its ring exactly once in half a period
([notes/RING_RESONANCES.md](notes/RING_RESONANCES.md)).

[![Animation: a null geodesic on each of the two light rings at D = 3.30 and 3.46, two that leave at D = 3.50, and the distance of the rings from the center against D](solver/newmath/light_movie_pair_one_narrow.svg)](solver/newmath/light_movie_pair_one.svg)

One ray on each ring. At D = 3.30 the rings are apart, at 3.46 almost one, at 3.50 there is none and both rays leave.
Below: the distance of the two rings from the center at every D solved.

**Solutions 2 to 4 keep light rings up to a larger D.** Their last pairs merge at D = 3.7405, 3.8704 and 3.9272
(numerical evidence, [notes/RING_MAP.md](notes/RING_MAP.md)). At D = 4 none of solutions 1 to 4 has a light ring.
Whether the ends of higher solutions stay below D = 4 is open.

[![The D at which each pair of light rings of solutions 1 to 4 merges](solver/newmath/ring_map_ends_small.svg)](solver/newmath/ring_map_ends.svg)

- For the stored solution the merger is certified ([proof/RING_END_PROOF.md](proof/RING_END_PROOF.md)). For the exact
  solution it is not proved.
- Perturbations that are not spherical start to grow below D = 4: the ℓ = 2 one below D = 3.973, larger ℓ lower down
  ([notes/SCALAR_WAVES.md](notes/SCALAR_WAVES.md)). For a test field with large ℓ the start comes close to the end of
  the rings ([notes/RING_WAVES_SECOND.md](notes/RING_WAVES_SECOND.md)).

### The field over one period
<a id="the-echo"></a>

In the logarithmic time τ every field of the solution repeats after τ advances by Δ, while space shrinks by e^Δ. From
D ≈ 45 up the field at the center is close to a single harmonic, which holds 99.2–99.4% of the power. Near D = 3 it is a
narrow pulse (numerical evidence, [table](LARGE_D.md#the-shape-of-the-echo)).

[![The field at the center over one period at D = 3.044, 4, 8, 16.76, 45.05, 60.96 and 73.27, each scaled to its peak, with a pure first harmonic as the limit shape](hp/echo_shapes_small.svg)](hp/echo_shapes.svg)

The field at the center over one period, each curve divided by its peak. In physical terms:

- One period shrinks the solution by the factor e^Δ: 31 at D = 4, 12 at D = 10 and 5.2 at D = ∞.
- Each further period costs Δ/(γ ln 10) digits of tuning: 4.0 at D = 4, 2.4 at D = 10 and 1.43 at D = ∞.

### Past the light cone

The solutions above end at the past light cone of the singularity. From there we followed solutions 1 to 11 on to the
future light cone, the Cauchy horizon, past which the equations no longer fix what happens (numerical evidence,
[notes/CAUCHY_HORIZON.md](notes/CAUCHY_HORIZON.md)).

[![The Cauchy horizon: how smooth the field is there against the dimension, and the size of the wave along it for solutions 1 to 11, against the dimension and against the echoing period](solver/cauchy/data/cauchy_horizon_small.svg)](solver/cauchy/data/cauchy_horizon.svg)

Near the horizon the field is a smooth part plus a part that goes like (distance to the horizon) to the power 1 + ε,
with

```math
1+\varepsilon=\frac{D-2}{2\,(1-x)} .
```

Here x is the mean over a period of the squared wave that runs along the horizon. At D = 4 the formula and its argument
are Martín-García and Gundlach's[^3], and solution 1 repeats their ε.

- From D = 4 up the field crosses the horizon with a finite slope, and more smoothly the higher D is.
- Below D = 4 − 2x the slope grows without bound at the horizon, and so does the curvature. The largest x is 0.011.
- The wave's amplitude follows the echoing period: for Δ above 2.5 it is 0.44 exp(−2π²/Δ), within 23%, for all 11
  solutions. Solution 1 leaves this curve below D = 4.
- For solutions 2 to 5 the wave nearly vanishes between D = 26 and 31, then levels off.

A filled dot was solved on two grids that agree, a hollow one on one grid so far.

## Other solutions

### Further DSS solutions
<a id="further-echoing-solutions"></a>
<a id="more-than-one-solution"></a>

The equations have more than one DSS solution. Solution 1 is Choptuik's. At D = ∞ 62 are solved, and the first
eleven are followed to finite D (numerical evidence). Solution 2 is also certified,
for every real D ≥ 10,002 and at D = ∞.

**Six solutions are computed at D = 4**, with the echoing periods 3.4455, 7.6963, 11.3250, 15.0115, 18.6882 and 22.3917.
Two programs with different formulations agree on the first four to 2×10⁻¹¹. The fifth and the sixth come from one of
them, on two grids or more ([notes/FLOW_PERIOD.md](notes/FLOW_PERIOD.md)). They have 1, 3, 5, 7, 9 and 11 growing modes
there, as the count 2n − 1 below gives ([notes/GROWTH_LOW_D.md](notes/GROWTH_LOW_D.md)).

[![Every DSS solution found so far: the echoing period by dimension](hp/data/solutions_all_D_small.svg)](hp/data/solutions_all_D.svg)

The echoing period of solutions 1 to 11. For each of solutions 2 to 11 one polynomial in 1/(D − 2) gives the period from
the D in the last column up to infinity (`python3 hp/delta_nodes.py 5 1000`):

| Solution | Solved down to D = | One polynomial from D = |
|---|---|---|
| 2 | 3.00009, with preliminary points to 3.00005 | 12 |
| 3 | 3.0017 | 16 |
| 4 | 3.15 | 22 |
| 5 | 4 | 46 |
| 6 | 4 | 46 |
| 7 | 9.3 | 56 |
| 8 | 11.6 | 56 |
| 9 | 17.7 | 56 |
| 10 | 18 | 56 |
| 11 | 19.5 | 56 |

[![Every solved point of the 11 solutions by dimension, colored by the method that solved it, with one lane per solution](hp/data/solutions_by_method_small.svg)](hp/data/solutions_by_method.svg)

Every point of the 11 solutions, colored by the method that solved it (`python3 hp/plot_methods.py`). Near D = 3 the
points come from the equations of Reiterer and Trubowitz[^10] in the form Ecker et al. gave them for every D[^23], at
large D from Gundlach's, and for solutions 4 to 11 mostly from a power series around the center. At their lowest D those
of solutions 7 to 11 come from a grid on a logarithmic radius ([notes/LOW_D_MATH.md](notes/LOW_D_MATH.md)), and those of
solutions 5 and 6 from the flow of one function along light rays ([notes/FLOW_PERIOD.md](notes/FLOW_PERIOD.md)).

The order of the periods changes between D = 44 and 93. At D = ∞, solutions 1 to 50, every fifth from 55 to 100, 110 and
125 are solved, and their periods fall to 0.3690 ([notes/LADDER_LAW.md](notes/LADDER_LAW.md),
[notes/ECHO_LADDER.md](notes/ECHO_LADDER.md)).

**The step from one period to the next.** At one D neighboring periods differ by nearly the same step. Multiplied by (D
− 2)^(3/2), the step first falls with the solution's number, to 14.44 at D = 20, and then rises. A calculated scaling
law, less one curve fitted at D = 20, gives the steps from solution 4 on at D = 9 to 24 within 0.9%. Its limit is 16
(numerical evidence, [notes/STEP_FIXED_D.md](notes/STEP_FIXED_D.md)).

[![Step from one solution's period to the next against the solution's number at D = 11, 14, 20 and 28, with the scaling law less one fitted curve; below, the excess of the scaling law](solver/inner_conv/data/step_dip_small.svg)](solver/inner_conv/data/step_dip.svg)

**Solution n has 2n − 1 growing modes at D = ∞.** They were counted for n = 1 to 11: 1, 3, 5, … 21 (certified for 1 and
2, numerical evidence for the others, [notes/MODES_6_7.md](notes/MODES_6_7.md)). One of them grows at the rate 2, and
each solution has one more oscillating pair than the last. Solutions 12 and 15 follow
the rule too. Why, and whether it goes on, is not known. The counts are the same at finite
D wherever they were made: from D = 18 up for solution 2, 24.5 for 3, 30.5 for 4 and 35.5 for 5
([notes/CHAIN_FINITE_D.md](notes/CHAIN_FINITE_D.md)), and for solution 2 at D = 8 and 4.13 too.

The number says how many parameters must be tuned to reach a solution. A one-parameter family of initial data reaches
solution 1 only, which is why simulations find Choptuik's solution and not the others.

In five-dimensional vacuum gravity Bizoń, Chmaj and Schmidt found a second DSS solution with two growing modes, and
conjectured an infinite sequence[^30]. For perfect fluids at D = ∞ Clark and Pimentel find a discrete family, and each
branch they examined has one growing mode more than the last[^31].

### How the field reverses

On the past light cone the field's slope g = √2 dφ/d ln r changes sign twice in every period. In solutions 2 to 5 this
reversal comes close to an exact solution, in which g changes at the rate (1 − g²)(√(D − 1) + g). At D = 4 that solution
is in Christodoulou's paper of 1994[^32]. The largest miss there falls from 0.147 in solution 2 to 0.002 in solution 4.
The formula is proved for the exact solution. That the DSS solutions tend to it is numerical evidence
([notes/REVERSAL_FORMULA.md](notes/REVERSAL_FORMULA.md)).

[![Rate of the reversal on the light cone against g at D = 3.5, 4, 5 and 6: solved solutions 2 to 5 as dots on the line of the exact solution](solver/newmath/reversal_speed_small.svg)](solver/newmath/reversal_speed.svg)

Beside each reversal the field at the center has a pole at complex time. Its strength is 1/√(D − 1) in every solution
(checked symbolically, and met at 250 solved states, [notes/CENTER_POLE.md](notes/CENTER_POLE.md)).

[![Rate of the field at the center of solution 4 at D = 4, the poles beside its reversals at complex time, and the strength of the pole against D for solutions 1 to 5](solver/newmath/center_pole_poles_small.svg)](solver/newmath/center_pole_poles.svg)

### Continuously self-similar solutions
<a id="solutions-without-an-echo"></a>

Smooth continuously self-similar (CSS) solutions keep their shape while they shrink, and the scalar only drifts, like r
ln(−t). There are infinitely many at every real D > 3 ([paper](paper/echofree/echofree.pdf), computer-assisted).
Numbered by the drift rate r, smallest first, number 1 has r² = (D − 2)/(D − 1).

[![Drift rate of the CSS solutions 1 to 8 by dimension: solved points on the lines of one formula](solver/newmath/no_echo_every_D_formula_small.svg)](solver/newmath/no_echo_every_D_formula.svg)

The drift rates of numbers 1 to 8. From number 3 up one formula gives r in every dimension (numerical evidence). With

```math
\begin{aligned}
\frac1{R^2}&=\frac1{r^2}-\frac1{D-2},\\
t&=\tfrac12\big(\sqrt{R^2+8}-R\big),\\
q&=1-\frac{r^2}{D-2},
\end{aligned}
```

solution number j has

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32\approx 2j+\sum_{k=1,3,5,7}\frac{g_k(q)}{r^k} ,
```

```math
\begin{aligned}
g_1&=0.9102721693\,(1+q),\\
g_3&=0.2899656701 - 2.1603523025\,q\\
&\quad - 0.7949440485\,q^2 - 0.1651704145\,q^3 .
\end{aligned}
```

g₅ and g₇ are polynomials of degree 5 and 7 in q ([`no_echo_gamma_poly.csv`](solver/newmath/no_echo_gamma_poly.csv)).
So 20 numbers serve every solution and every D. The relative error of r:

| Solution | D = 4 | D = 12 | D = 102 |
|---|---|---|---|
| 3 | 3×10⁻³ | 9×10⁻³ | 1×10⁻² |
| 4 | 4×10⁻⁴ | 1×10⁻³ | 2×10⁻³ |
| 6 | 2×10⁻⁵ | 9×10⁻⁵ | 2×10⁻⁴ |
| 8 | 3×10⁻⁶ | 1×10⁻⁵ | 3×10⁻⁵ |

The left side and the odd powers are proved by hand for large r, the g are fitted. At one fixed D the rate stays below
√(D − 2), so there the formula is only tested, from D = 3.1 to 502. At D = ∞ q is 1 and R is r, and the formula was
checked at every number from 40 to 100,000 ([notes/NO_ECHO_FORMULA.md](notes/NO_ECHO_FORMULA.md)).

Earlier work: in D = 4 the family of these solutions, smooth or not, goes back to Christodoulou[^32], and Brady
described it for every rate[^33]. Zhao has it in every dimension[^34]. In D = 4 Brady, Choptuik, Gundlach and Neilsen
found the second smooth one numerically and expected smooth ones at isolated rates[^35]. At D = ∞ Clark and
Pimentel find a discrete list of smooth perfect fluids[^36].

## Relation to published work
<a id="background-and-prior-work"></a>

- Choptuik discovered critical collapse in four dimensions in 1993[^1]. The scaling was soon explained by the critical
  solution's single unstable mode, γ = 1/λ[^2].
- The solution was computed directly as a periodic eigenvalue problem, and Δ is known to ten digits in D = 4[^3]. A
  computer-assisted proof shows that the D = 4 solution exists[^10]. Preprints of December 2026 do so for D = 5[^37] and
  prove that the D = 4 solution has one unstable mode[^38].
- Other dimensions were studied numerically for 3.02 ≤ D ≤ 14[^4], near D = 4 to about six digits[^5], and to D =
  200[^23].
- At large D, Rozali and Way gave the leading-order equations, their heat-equation character and an estimate γ =
  1/2[^6]. Those are, up to a change of variables, the inner equations used here.
- Continuously self-similar solutions at large D followed[^7]. Ecker, Ecker and Grumiller then had DSS solutions whose
  period is free at leading order (as in Proposition 1), and conjectured Δ → 0[^8].
- A recent review is Gundlach, Hilditch and Martín-García[^9]. The proofs here also build on published templates[^11].

Our values beside the published ones:

| Here | Published |
|---|---|
| Δ(4) = 3.445452402 | 3.445452402(3)[^3] |
| γ(4) = 0.37396072 | 0.373961 ± 10⁻⁶[^5] |
| Δ(5) = 3.2217019446 | 3.22176[^5] |
| γ(5) = 0.413126936 | 0.41322[^5] |
| γ(3.5) = 0.322385583 | 0.322385583[^37]; 0.32239[^5]; 0.349 ± 0.003[^4] |
| Δ∞ = 1.6438937 | 1.6439[^23]; 0 conjectured[^8][^5]; 5/2 hypothesized[^4] |
| γ∞ = 1/2 | 1/2[^6][^8] |

They agree, with these exceptions. The published values at D = 5 are 5.8×10⁻⁵ and 9.3×10⁻⁵ high, a resolution effect in
them. At D = 3.5 ours agrees with the first two values only. The limits 0 and 5/2 are excluded.

<a id="further-references"></a>
[notes/PUBLISHED_WORK.md](notes/PUBLISHED_WORK.md) has the comparison point by point and further references. Every
published value of Δ is set against ours in
[`delta_published_compare.csv`](hp/data/delta_published_compare.csv), and those of other matter models in
[`published_compare.csv`](matter/published_compare.csv).

## Open questions
<a id="questions-in-print"></a>

### Answered

Questions that recent papers ask. Each answer holds in the range it names.

| Question | Answer here |
|---|---|
| Does Δ tend to 0 as D → 3?[^5] | Not down to D = 3.0000056: Δ [rises again](#below-d--4-and-the-limit-d--3) below D = 3.0011 |
| Does γ tend to 0 as D → 3?[^5] | It stops falling: [lowest](#the-critical-exponent), 0.0681, near D = 3.0000111 |
| Does γ tend to 1/2 at large D?[^5] | Yes: the growth rate at D = ∞ is [certified](#what-is-proved-and-how) |
| Is the Cauchy horizon as smooth at large D as at D = 4?[^23] | Smoother: the power is about [(D − 2)/2](#past-the-light-cone) |
| Are there solutions whose field also increases in each period?[^5] | None found: none [splits off](notes/WINDING_MODES.md) solutions 1 to 10 in the cases tested |

Apart from the certified rate these answers are numerical evidence.
[notes/LIT_REVIEW.md](notes/LIT_REVIEW.md) (addendum of 27 December 2026) says who asks what, and where.

### Unanswered

| Question | What we know |
|---|---|
| Where does Δ go as D → 3? | It still rises at D = 3.0000056. A turn below that is not excluded |
| <a id="closed-forms-tested-and-excluded"></a>Is there a closed form for Δ∞? | [Nine constants](notes/CLOSED_FORMS.md) were tried. The closest is 1.3×10⁻⁵ away, so none is Δ∞ |
| Why does Δ∞ have its value? | Our explanation, the [selection rule](SELECTION.md), is a conjecture. No computed value uses it |
| Is Δ analytic in 1/D? | The points support it. Both fitted values of Δ∞ assume it, the enclosure does not |
| Why does solution n have 2n − 1 growing modes, and does the sequence of solutions end? | At D = ∞ each solution lies where one more pair of modes of a test field starts to grow: an [explanation](notes/WHY_2K_MINUS_1.md), no proof. The [count](#further-dss-solutions) holds for n = 1 to 12 and 15 at D = ∞ and for n = 1 to 6 at the [finite D](notes/GROWTH_LOW_D.md) tried |
| Why are the periods of neighboring solutions evenly spaced? | High solutions follow [one calculated curve](notes/EVEN_SPACING.md#7-the-curve-calculated). With its corrections it predicted ten periods to 0.27% before they were solved, and a small term is missing |
| Has solution 1 one growing mode at every D? | Certified from D = 772 up. [Below](notes/MODE_COUNT.md#summary) it is counted at a few D, without complex λ of Re λ > 6.6 |
| Do its nonspherical perturbations all decay? | Not below D = 3.973, where the slowest one of D = 4 [grows](notes/SCALAR_WAVES.md). From D = 4 up they do in every case computed: [rotational](proof/A_all_modes_vector.md) and [gravitational-wave](proof/A_all_modes_tensor.md) from D = 45 up, [scalar](proof/A_all_modes_scalar.md) from D = 55 up, and all three at [D = 5, 6, 8 and 10](proof/A_all_modes_wave_grid.md) |
| Does an exact solution exist below D = 4, with the light rings? | Not proved. Tests say that a computer-assisted proof is [within reach](notes/EXISTENCE_LOW_D.md) |
| Is solution 1 the threshold of collapse, as a theorem?[^9] | Not proved. The [steps of a proof](notes/THRESHOLD_THEOREM.md) are listed, some are open |
| Does a CSS solution[^7] take over the threshold at large D? | Not excluded: [collapses](https://github.com/nmoinvaz/choptuik-large-d/issues/358) evolved above D = 14 decide nothing yet |

## Computations and checks
<a id="how-this-work-was-done"></a>

The code, the derivations, the proofs and the text in this repository were written by Claude, running as agents on the
author's machines. The results were then checked by separate programs and separate agents, as follows. No expert has
reviewed the work yet, and corrections are welcome.

- Numerics: two independent solvers agree where they overlap, and an independent review re-derived the equations and
  re-evaluated the residual ([notes/NUMERICS_REVIEW.md](notes/NUMERICS_REVIEW.md)).
- Derivations: Propositions 1–3 and the inner equations were derived a second time.
- Certificates: each has the reviews named [above](#what-is-proved-and-how). That of the one-harmonic model was repeated
  by a second program in C++ with CAPD (§10 of [proof/A_certify.md](proof/A_certify.md)).
- Quoted numbers: `check_numbers.py` ties more than 800 of them to their source files, and a self-test shows that each
  check catches a one-digit change.
- References: every citation was checked against publisher or arXiv records ([notes/REF_CHECK.md](notes/REF_CHECK.md)),
  and prior papers were read, not recalled ([notes/LIT_REVIEW.md](notes/LIT_REVIEW.md)).
- Where the solvers stalled: each stall moved when the digits, the series or the steps changed, and Δ(D) stayed smooth
  through it ([notes/WALLS.md](notes/WALLS.md)).

## Files and reproduction
<a id="reproduce"></a>

`./reproduce.sh` reruns the headline numbers ([REPRODUCE.md](REPRODUCE.md)).

- [FINDINGS.md](FINDINGS.md): every finding in one line.
- [RELATIONS.md](RELATIONS.md): what is tied to what, with the relations that were refuted.
- [METHODS.md](METHODS.md): the solvers, how the points are computed and checked, and the sources of the values.
- [LARGE_D.md](LARGE_D.md): the large-D theory, Propositions 1–5, and other matter at large D.
- [GAMMA.md](GAMMA.md): why γ∞ = 1/2.
- [SELECTION.md](SELECTION.md): the selection rule. [PROOF.md](PROOF.md) is the roadmap for its proof, with its parts in
  [proof/](proof/).
- [SOFTWARE.md](SOFTWARE.md), [SETUP.md](SETUP.md): the Rust kernel and the setup.
- [AGENTS.md](AGENTS.md): conventions for the AI sessions that run computations here.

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
[^23]: C. Ecker, F. Ecker and D. Grumiller, "Critical collapse remains discretely self-similar at large D", arXiv:2611.07007 (2026).
[^27]: R. Emparan and C. P. Herzog, RMP 92, 045005 (2020), [arXiv:2003.11394](https://arxiv.org/abs/2003.11394), Sec. X.3.
[^28]: H. Padé, Ann. Sci. Éc. Norm. Supér. (3) 9, S3–S93 (1892), [doi:10.24033/asens.378](https://doi.org/10.24033/asens.378).
[^29]: S. Ciulli and J. Fischer, Nucl. Phys. 24, 465 (1961); W. R. Frazer, Phys. Rev. 123, 2180 (1961).
[^30]: P. Bizoń, T. Chmaj and B. G. Schmidt, PRL 97, 131101 (2006),
    [gr-qc/0608102](https://arxiv.org/abs/gr-qc/0608102).
[^31]: C. R. Clark and G. L. Pimentel, [arXiv:2612.11918](https://arxiv.org/abs/2612.11918) (2026).
[^32]: D. Christodoulou, Ann. Math. 140, 607 (1994).
[^33]: P. R. Brady, PRD 51, 4168 (1995), [gr-qc/9409035](https://arxiv.org/abs/gr-qc/9409035).
[^34]: W. Zhao, [arXiv:1503.00666](https://arxiv.org/abs/1503.00666) (2015).
[^35]: P. R. Brady, M. W. Choptuik, C. Gundlach and D. W. Neilsen, CQG 19, 6359 (2002),
    [gr-qc/0207096](https://arxiv.org/abs/gr-qc/0207096).
[^36]: C. R. Clark and G. L. Pimentel, [arXiv:2612.11914](https://arxiv.org/abs/2612.11914) (2026).
[^37]: E. A. Gonçalves, preprint (23 December 2026), [doi:10.5281/zenodo.25582424](https://doi.org/10.5281/zenodo.25582424).
[^38]: M. Hernanz, technical report (22 December 2026),
    [alphaXiv](https://www.alphaxiv.org/abs/2612.choptuik-scalar-field-collapse); E. A. Gonçalves, preprint, version 3
    (December 2026), [doi:10.5281/zenodo.25547669](https://doi.org/10.5281/zenodo.25547669).
