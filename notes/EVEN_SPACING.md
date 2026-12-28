# Why the periods of the echoing solutions are evenly spaced (#1326)

**Verdict.** None of the explanations tested gives the step. What the work does show: the plateau of the wave on the
past light cone is the static scale-invariant solution (Wyman's IIa in D dimensions [1]), its linear perturbations obey
one relation between a rate in τ and a rate in s, and the plateau's two rates are a time-reversed pair of that relation.
That explains why only the plateau grows from one solution to the next and how fast the least $`1-2m^2`$ falls. It does
not fix the step, $`\approx 15.3\,(D-2)^{-3/2}`$ at D 7 to 9, and a radial boundary condition at the core is missing.
Status of the numbers: *numerical evidence*; the relation is *checked symbolically*.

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

**Why the steps stop being even at large D.** The change of the step from k to k+1 is negative for D ≤ 19 (−0.0003 at D
19), changes sign between D 19 and 25 and is +0.0004 at D 25, +0.0012 at D 31, then about +0.002 to +0.003 for D ≥ 56.
At D 78 and 96 the first steps are negative: periods cross, as ECHO_LADDER.md says. So a second, convex dependence on k
enters near D 22 and the even step ($`\propto n^{-3/2}`$) falls below it. Its cause is not found.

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

| Source | Read | Has | Does not have |
|---|---|---|---|
| [1] Franzin, Smolić, Class. Quantum Grav. (2021), arXiv:2101.05816 | Sec. 3 and App. B | Wyman's classification, IIa/IIb, IIa in D dimensions, the oscillation at large r (D = 4) | perturbations of IIa in D, echoing, critical collapse |
| [2] same, Eqs. 3.6 to 3.8 | as above | R = −1/r² singularity, the √3 oscillation at n = 2 | n ≠ 2 oscillation, rates in τ |
| [3] Frolov, arXiv:gr-qc/9908046 | abstract and introduction | the Roberts solution (a CSS one, not static), a perturbative argument for Δ = π√2 at D = 4 | the static cone, higher solutions, spacing |
| Wyman, Phys. Rev. D 24, 839 (1981) | not read; only through [1] | (classification, per [1]) | unknown |
| Gundlach, Martín-García, Living Rev. Relativ. 10, 5 (2007) | not read (search result only) | critical solutions as one-mode attractors | unknown for the spacing |

No source found that has the spacing of periods of higher echoing solutions, or echoing solutions that linger at a
static cone. Four searches; absence of a result is not a statement about the literature. No novelty claim.

## 5. Open

- The radial condition at the core: with it, γ and Λ (and the step) would follow from n alone.
- Where $`15.3\,n^{-3/2}`$ comes from, and the drift of the limit step with D above D 10.
- The convex k-dependence of the periods from D 22 on.
- Solution 1 has no plateau (least d 0.36 at D 8) and solution 2 a shallow one (0.23 at D 12): the static picture is
  weak there.
