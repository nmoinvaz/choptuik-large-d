# Why the periods of the echoing solutions are evenly spaced (#1326)

**Verdict.** None of the explanations tested gives the step. What the work does show: the plateau of the wave on the
past light cone is the static scale-invariant solution (Wyman's IIa in D dimensions [1]), its linear perturbations obey
one relation between a rate in τ and a rate in s, and the plateau's two rates are a time-reversed pair of that relation.
That explains why only the plateau grows from one solution to the next and how fast the least $`1-2m^2`$ falls. It does
not fix the step, $`\approx 15.3\,(D-2)^{-3/2}`$ at D 7 to 9, and a radial boundary condition at the core is missing.
Status of the numbers: *numerical evidence*; the relation is *checked symbolically*. The power 3/2 has a formal
argument (section 6). The number 15.3 is no constant: section 7 calculates the curve the periods tend to, and its slope
rises slowly to 16.

![Waves of solutions 3 to 6 at D 8.5, and the step between neighbors in every dimension](../hp/data/solution_spacing.svg)

The graph is made by `python3 hp/plot_spacing.py`.

## 1. What was computed

| Item | File | Command (from the root) |
|---|---|---|
| plateau table, 140 rows (D ≤ 30) | `solver/cauchy/data/plateau.csv` | `python3 solver/cauchy/plateau.py run` |
| three planted waves, 36 numbers to 1% | `solver/cauchy/plateau.py` | `python3 solver/cauchy/plateau.py check` |
| two grids (21 pairs agree to 7×10⁻⁴) | same | `python3 solver/cauchy/plateau.py grids` |
| static solution, relation, cone data, tests | `solver/cauchy/static_cone.py` | `static`, `linear`, `cone`, `modes`, `explain --planted` |

Planted errors, each exits 1: `plateau.py check --mutate=grid|rate|window`, `static_cone.py static --mutate=q`,
`linear --mutate=half`, `cone --mutate=mobius`, `explain --planted --mutate=ctl`. The plateau columns are in the header
of `plateau.py`; the rates are taken where $`d=1-2m^2`$ falls to 0.3, 0.1 and 0.03 (blank when the least d is above).

## 2. Explanations

A step counts when the formula gives it for every pair k ≥ 3 at 8 or more D in 5.5 to 13, within 2%, with no fitted
constant, and the same formula with D + 2 fails. The forecasts were written before the run and kept with the report.
They said every one fails, and every one did.

| Explanation | Result | Numbers |
|---|---|---|
| (a) F = $`d_{min,k}/d_{min,k+1}`$ fixed, step = 2 ln F / rate | fails | F is not fixed: 13% spread over k at one D, 1.51 to 6.33 over D. Rate 4 (α = 0), n/2 or $`\sqrt{n(8-n)}`$: 0 of 8 D, errors up to 55%, 64%, 38% |
| (b) half turn π/Im λ at Λ = 0 | fails | 0 of 13 D; none at all for n ≥ 8 (the rate is real); 2.0 against 0.92 at D 8.5 |
| (b) half turn at the echo frequency, π/Im α or π/Im λ | fails | 0 of 13 D, errors of 880% and more |
| (b) 2π/σ_c at the mass gap, n > 8 | fails | 0 of 13 D |
| (c) null round trip across the static cone | fails | the geometry has no n in it; the steps change 4.5-fold, the best constant is off by 179% |
| (d) the plateau pair (section 3) | explains the rates, not the step | below |
| numerology $`2\pi\sqrt6\,n^{-3/2}`$ | passes (11 of 13 D) but does not count | the constant 15.39 was chosen after the steps were seen, so it is fitted; no derivation |

(a) is also circular: it needs F, which nothing here predicts. What the data support is that the passage is a saddle
passage: $`2\ln F/\text{step}`$ and the saddle rate $`\lambda_a\lambda_l/(\lambda_a+\lambda_l)`$ of the measured rates
agree within 10% at D 8 to 11 (1.8 to 2.2; at D 7 2.7 against 1.9).

**Steps** (`explain`, solution k+1 minus k, times $`n^{1.5}`$, n = D − 2): for the pair 3→4 it is 15.2 to 15.3 at D 7 to
13; the pair 4→5 falls from 15.32 at D 7 to 15.15 at D 13, the pair 5→6 to 15.05. At D 8.5 the three steps are 0.9232,
0.9229 and 0.9232. The k-dependence at D ≥ 10 means the even step is a limit in k, and beyond D 10 the n-dependence is
not $`n^{-3/2}`$ exactly (section (e) of `explain` lists steps to D 97).

**Why the steps stop being even at large D.** The change of the step from k to k+1 is positive at D 7 (+0.0084, from 3→4
to 4→5) and 8 (+0.0015, from 4→5 to 5→6), negative from D 10 to 19 (−0.0003 at D 19), changes sign between D 19 and 25
and is +0.0004 at D 25, +0.0012 at D 31, then about +0.002 to +0.003 for D ≥ 56. At D 78 and 96 the first steps are
negative: periods cross, as ECHO_LADDER.md says. So a second, convex dependence on k enters near D 22 and the even step
($`\propto n^{-3/2}`$) falls below it. Its cause is not found.

## 3. The derivation

**Static solution.** With U = −u, V = −v, n = D − 2, b = n/(n−1), q = 1/√2: r = U/V, f = 2bU/V³ (metric −2f du dv +
r²dΩₙ), φ = q ln(UV). It satisfies $`R_{ab}=2n\,\partial_a\phi\,\partial_b\phi`$ and □φ = 0 for symbolic n and from the
Ricci tensor of the metric at n = 2, 3 (`static`). In the variables of `outer_patch.py`: b = n/(n−1), g = 1, m = −p = q,
K = 1. With r = e^ρ and T = τ + ρ/2 the metric is $`r^2(-4b\,dT^2+b\,d\rho^2+d\Omega_n^2)`$, a cone over a Lorentzian
cylinder, static in T and scale invariant; φ = −√2 T. It is Wyman's IIa: $`e^\lambda=(D-2)/(D-3)`$ and
$`e^\nu\propto r^2`$ [1, App. B].

**Perturbations.** $`\delta\propto e^{\lambda\tau+\alpha s}`$, τ = −ln U, s = −ln V. The five covariant equations
linearized about it (powers $`U^aV^c`$ in δr/r, δf/f, δφ, with a = −λ, c = −α) leave one relation, and the reduced
equations at K = 1, including the one the program leaves out, give the same (`linear`; *checked symbolically*):

```math
\lambda\,(2\alpha+n)=n\,(\alpha+4)\qquad\Longleftrightarrow\qquad \gamma^2+n\gamma+2n=\tfrac14\Lambda^2 ,
```

with Λ = λ + α the rate in T and γ = (α − λ)/2 the power of r. A mode is $`e^{\Lambda T}r^{\gamma}`$.

**Rates.** The set is continuous: every λ has an α. Special members: λ = 4 at α = 0; the pole λ = n/2 at α = ∞; for Λ =
0 γ = −n/2 ± i√(2n − n²/4), which is the oscillation in ln r for D < 10. At D = 4 this is −1 ± i√3, the damped
oscillation of the approach to Wyman IIa at large r in [2, Eq. 3.8a]. The hand estimate in the task (α² + nα + 2n + β² =
0) is this relation with β = σ/2 when Λ = iσ. For real Λ the profile $`r^\gamma`$ is regular at the center only for γ >
0, that is |Λ| > √(8n).

**Missing condition.** The relation does not select λ. Smoothness at the past cone is automatic (K = 1, p follows from m
and b along the cone). A regular center cannot be imposed on this solution, which is conical and singular at r = 0 (R =
−1/r² at D = 4 [2]); it acts on a core inside the static region. So the radial exponent γ, or α, is fixed by matching to
that core, which is not computed here.

**Test against the solutions** (`cone`, α from the series at the cone against the relation at the measured λ, arriving
side, d = 0.1; deep plateaus, least d < 0.012):

| Solution at D | λ | α series | α relation |
|---|---|---|---|
| 5 at 7 | −6.11 | −2.81 | −2.94 |
| 6 at 8 | −6.46 | −3.22 | −3.32 |
| 6 at 8.5 | −6.51 | −3.39 | −3.50 |
| 5 at 8 | −6.24 | −3.16 | −3.32 |
| 5 at 8.5 | −6.18 | −3.32 | −3.51 |
| 6 at 10 | −6.32 | −3.83 | −4.00 |

All within 6%, the relation always the larger; solution 4 at D 8 (least d 0.012) is 16% off. The leaving side sits next
to the pole of the map and is not a check.

**The pair.** Deep plateaus have leaving rate +2.8 to +3.2 and arriving rate −6.0 to −6.6 at d = 0.1, nearly the same at
D 7 to 11, while α moves with n. In (Λ, γ) that is |Λ| = 8.9 to 9.8, γ = 1.5 to 1.7, above √(8n) = 6.3 to 8.5. The
plateau is a mode $`e^{\pm\Lambda T}r^{\gamma}`$ with one radial profile: it decays in, then grows out (time reversal of
the static background). On the cone T = τ/2 + const and r ∝ e^{−τ}, so the rates are ±Λ/2 − γ. The least d falls by
e^{−λ_eff·T_p}. Per solution the plateau grows by step/2 (0.4615 at D 8.5 from 4 to 5 to 6) and the swing between
plateaus stays the same, so steps are equal when the passage is linear. That is the reason for evenness in the linear
regime; the value of the step and the k-dependence are not explained.

## 4. Prior work

The full entry, with the sections read, is "Addendum (2026-12-28, issue #1326): the period law" in
[LIT_REVIEW.md](LIT_REVIEW.md). Rows [1] to Gundlach are the earlier reading of the static solution.

| Source | Read | Has | Does not have |
|---|---|---|---|
| [1] Franzin, Smolić, Class. Quantum Grav. 38, 115004 (2021), arXiv:2101.05816, "Stationary spacetimes with time-dependent real scalar fields" | Sec. 3 and App. B | Wyman's classification, IIa/IIb, IIa in D dimensions, the oscillation at large r (D = 4) | perturbations of IIa in D, echoing, critical collapse |
| [2] same, Eqs. 3.6 to 3.8 | as above | R = −1/r² singularity, the √3 oscillation at n = 2 | n ≠ 2 oscillation, rates in τ |
| [3] Frolov, Phys. Rev. D 61, 084006 (2000), arXiv:gr-qc/9908046, "Continuous selfsimilarity breaking in critical collapse" | abstract | Δ = √2 π from the growing perturbation of the Roberts CSS solution | the static cone, higher solutions, spacing |
| Wyman, Phys. Rev. D 24, 839 (1981) | record only (Crossref); the content through [1] | (classification, per [1]) | unknown |
| Gundlach, Martín-García, Living Rev. Relativ. 10, 5 (2007) | search result only | critical solutions as one-mode attractors | unknown for the spacing |
| Lechner, Thornburg, Husa, Aichelburg, Phys. Rev. D 65, 081501 (2002), gr-qc/0112008; Lechner's thesis, gr-qc/0507009, Sec. 4.5.1 | whole; the section | σ-model with gravity: Δ = −(2/λ) ln(η − η_c) + const, since the DSS solution lingers at two CSS fixed points of one unstable mode (λ ≈ 5.14) | a number k, a step per number, a static solution, large D |
| Aichelburg, Bizoń, Tabor, Class. Quantum Grav. 23, S299 (2006), gr-qc/0512136 | whole | the same law with η_c = 0.1701, a = −0.389 = −2/λ; CSS_n with n unstable modes | as above |
| Bizoń, Breitenlohner, Maison, Wasserman, Nonlinearity 23, 225 (2010), arXiv:0905.3834, Sec. 4 | Secs. 4, 5 | c_n^(1/3) linear in n + 1 from an amplitude and a phase condition; n + 1 negative eigenvalues | periods, echoing, D |
| Trinh, Chapman, Nonlinearity 28, 1229 (2015), arXiv:1403.7182 | Introduction, Discussion | two coalescing singularities, "exponential-over-power" late terms | a list, collapse |
| Halldórsson, J. reine angew. Math. 704, 209 (2015), arXiv:1212.0276, Sec. 11 | Sec. 11 | sin y = e^(−t) sin x, a non-self-similar exact solution of the flow (the center's curve, section 7) | a link to gravity |

The works read do not have the spacing of the periods of higher echoing solutions, an echoing solution that lingers at
a static cone, or a law that joins the number of a solution with D. The nearest are the logarithmic law of Lechner et
al. (a period that grows near one parameter value) and the linear law of Bizoń et al. 2010 (a parameter linear in the
number, with two conditions). Searches: 12 web searches, 7 INSPIRE queries and 15 e-prints on 2026-12-28; the others
in the entries of 2026-12-24 and 2026-12-26. No claim of priority.

## 5. Open

- The limit of the step for high solutions at one D. [STEP_FIXED_D.md](STEP_FIXED_D.md) reads it from the periods at D
  11 to 20 only, and finds that the core of the plateau is a drifting self-similar solution, not a static one.
- The radial condition at the core: with it, γ and Λ (and the step) would follow from n alone.
- The drift of the limit step with D above D 10, from section 7's terms at low solution numbers.
- The convex k-dependence of the periods from D 22 on.
- Solution 1 has no plateau (least d 0.36 at D 8) and solution 2 a shallow one (0.23 at D 12): the static picture is
  weak there.

## 6. The power 3/2, a formal argument

![Steps between neighboring periods times (D − 2)^1.5, against the solution's number over D − 2](../solver/inner_conv/data/step_scaling.svg)

Write n = D − 2 and k for the solution's number. *Formal* means that sizes are compared and nothing is bounded.

1. **At D = ∞ the periods fall like 1/√k.** [LADDER_LAW.md](LADDER_LAW.md) finds it from the balance of two
   exponentially small disturbances: their phase grows by 2π per solution, and for large k it is k times a number that
   depends on the wave's shape only. In the equations of `conv_v.py` at e = 1/n = 0 the sizes Y ~ √k, Z ~ k, E ~ k, u ~
   1/k and ∂_τ ~ √k balance the largest terms. The terms (1 + 2δ) and (2 + 2δ), which carry the shrinking, are smaller
   by 1/√k.
2. **A finite D enters through k/n only.** In the wave itself the terms with e are smaller by 1/n, so the core stays
   that of D = ∞. The small disturbances feel them. A disturbance is e^(k w) with w of order 1, so each derivative in u
   gives k² in the place of k. The term of second order that a finite D adds, (u/n) ∂_u², is then of size k³/n, against
   k² for the others. The ratio is k/n. The light cone gives the same: K² = c²/(n u) is k/n times a function of k u. So
   the two conditions of step 1, on phase and size, hold k/n and the wave's shape only. To first order

```math
\Delta(k,D)=n^{-1/2}\,F(k/n)\,\bigl[1+O(1/\sqrt k)\bigr],\qquad n=D-2 ,
```

   with logarithms of k in the correction, as at D = ∞.
3. **On a long plateau the phase grows evenly.** *Assumed:* a long plateau adds the same phase in every unit of τ,
   since the core keeps its shape there and only shrinks. One more solution needs 2π more, so for large k/n the periods
   are evenly spaced and F tends to a straight line, F = A + C k/n. Then

```math
\Delta(k+1,D)-\Delta(k,D)=C\,(D-2)^{-3/2} .
```

Section 7 calculates F. The line is reached only beyond k/n of about 5, with C = 16. In the solved range F is curved.

**What the data say** (`python3 solver/inner_conv/step_scaling.py`; *numerical evidence*). The step times n^1.5:

| (k + ½)/n | 3 to 4 | 4 to 5 | 5 to 6 | 6 to 7 |
|---|---|---|---|---|
| 0.2 | 14.74 | 13.83 | 12.99 | 12.23 |
| 0.4 | 15.34 | 15.14 | 14.88 | 14.62 |
| 0.6 | 15.27 | 15.27 | 15.15 | 15.01 |
| 0.9 | 14.94 | 15.32 | 15.32 | not solved |

- **The crossings.** F has its minimum near k/n = 0.2. Below it the higher solution has the shorter period. So neighbors
  cross at a fixed k/n for large k, and the crossing moves up by a fixed number of dimensions per solution. Solved: the
  ten crossings lie at D 44.4 to 92.6, and the last rises are 5.45, 5.41, 5.36 and 5.32.
- **A bar that was missed.** F and one correction G/√k were fitted to solutions 5 to 11 at nine values of k/n, and
  solutions 3 and 4 had to come out within 2%, a bar set before the run. Solution 4 does (1.1% at most). Solution 3
  misses by 3.4% at k/n = 0.02 and is inside 2% from 0.15 on. The rivals n^(−1/4) for n^(−1/2) and k/√n for k/n miss by
  8% and 98% (`misses`, `misses --rival=power|ratio`; all three exit 1).

## 7. The curve, calculated

![Period times √(D − 2) against the solution's number over D − 2: solved periods, the law, and its limit](../solver/inner_conv/data/period_law.svg)

The graph is made by `python3 solver/inner_conv/plot_period_law.py`. Status: *formal*, with a second derivation in
[LIMIT_CURVE_SECOND.md](LIMIT_CURVE_SECOND.md). Notation as in section 6, with ω = 2π/Δ and ν = ω²/n.

**The two conditions.** The center is the exact curve of [LADDER_LAW.md](LADDER_LAW.md), step 1, whose period has the
squared length C²(S). One number, θ₀, fixes its shape. A small disturbance e^(−ω² w₀) of it obeys

```math
w_0'=-\frac{C^2}{2S\,(2S-\nu C^2)} .
```

At D = ∞ the two poles, the center S = 0 and the light cone 2S = νC², lie on each other. A finite D moves the cone out.

- **Size.** The integral of w₀′ from the wave's sharp turn to infinity is zero (principal value). This gives θ₀(ν).
- **Phase.** The half turns about the two poles add up to 2πk. This gives k/n, and F = 2π/√ν.

**The result** (`limit_curve.py shape`, `data/limit_curve.csv`; no solved period enters):

| k/n | F | slope of F |
|---|---|---|
| 0.05 | 24.00 | −167 |
| 0.239 | 17.58, the least | 0 |
| 0.6 | 20.30 | 10.9 |
| 1.5 | 31.67 | 13.6 |
| 6 | 100.05 | 15.9 |

So neighbors cross near k/n = 0.24, and the step times (D − 2)^1.5 tends to 16. The second derivation uses a path above
both poles instead of principal values, and agrees with F to 1.3×10⁻⁵ at 20 values of k/n.

**The next order.** F is the limit for high solutions. At k/n from 0.05 to 0.2 the solved periods of solutions 3 to 11
lie 21% to 44% below it. The terms smaller by 1/ω are calculated at every D, with the linear tail outside the light cone
(`limit_next.py`). Two small numbers per solution are left, one in each condition. They are read off the solves at
D = ∞ and carried to finite D unchanged, which is *assumed*. No period at a finite D enters.

- **Solutions 5 to 11:** the misses at k/n from 0.05 to 0.2 are at most 1.02% for solution 5, 0.42% for 8 and 0.21% for
  11 (`limit_next.py check`, bar 1.5% set before the run).
- **Where it fails:** solution 11 is off by 2.0% at k/n = 0.5, solution 5 by 12% at k/n = 1, and solution 1 everywhere
  (`limit_next.py table`).

**A blind test.** Forecasts for solutions 15 to 50 were stored before their solves. The rival is a fit of F and two
corrections to the solved periods of solutions 3 to 11. The last column adds the center's own correction
([LIMIT_CURVE_CENTER.md](LIMIT_CURVE_CENTER.md)) to the law. Misses in percent (`limit_next.py scores`):

| solution | D | the law | the fit | law with the center's correction |
|---|---|---|---|---|
| 15 | 302 | −0.07 | −0.05 | |
| 15 | 152 | −0.03 | −0.01 | |
| 15 | 77 | +0.22 | +0.04 | |
| 20 | 402 | +0.01 | −0.10 | |
| 20 | 202 | +0.07 | −0.02 | |
| 20 | 102 | +0.27 | +0.09 | |
| 30 | 602 | +0.09 | −0.15 | +0.13 |
| 30 | 302 | +0.16 | −0.01 | +0.20 |
| 40 | 802 | +0.12 | −0.18 | +0.15 |
| 50 | 1002 | +0.12 | −0.21 | +0.15 |

Neither wins: root mean square 0.14% for the law and 0.11% for the fit. At k/n = 0.05 the law is closer from solution 20
on, and at 0.1 and 0.2 the fit is. The law's miss grows with the solution's number at a fixed k/n, so a small term is
still missing. The center's correction is not that term: it brings all solutions 3 to 11 closer where ν ≤ 0.17, and
takes the four scored forecasts of solutions 30 to 50 further off.

**Open.** The two numbers left over at D = ∞ are not derived, and neither is their change with D.
[LIMIT_CURVE_LEFT.md](LIMIT_CURVE_LEFT.md) splits them into terms. The center's own correction, the largest, is derived
outside the wave's sharp turn (LIMIT_CURVE_CENTER.md). Left are the center near that turn, the wave's shape on the cone
at order 1/ω², and the amplitude at order ω⁰. A bound on any of the neglected terms is missing.
