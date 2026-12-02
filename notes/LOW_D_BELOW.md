# LOW_D_BELOW: what is critical below the sonic closing, 3 < D < D* (#1152)

Issue [#1152](https://github.com/nmoinvaz/choptuik-large-d/issues/1152). A scoping note written on the Mac (t5p),
2026-12-02. No solution below D* is computed here. D* ≈ 3.04312 is the sonic closing of [LOW_D.md](LOW_D.md) §17.
The probes' output is in folder `I1152-mac/` of the raw-data repository. The literature read is in the #1152 addendum
of [LIT_REVIEW.md](LIT_REVIEW.md), with hashes in `I1152-mac/lit/read_log.md`.

## Answer

- **The published record below D\* is one point.** Bland's thesis (2007), Table 4.4, gives Δ = 2.083 ± 0.024 and
  γ = 0.1379 ± 0.0042 at d = 3.02, from a double-null evolution. It is a DSS reading: a period read from the central
  field. The "Δ = 0.1379 ± 0.0042" quoted by Ecker et al.'s text, by the issue and by this repository is Bland's γ.
- **Bland agrees with our family above D\*.** From d = 3.05 to 4 his Δ differs from ours by at most 1.7 of his error
  bars. At 3.02 it lies 0.120 below the analytic continuation of our Δ(D), 2.2033: 5.0 of his error bars.
- **The continued DSS family needs no new condition at the sonic line.** Our gauge is polar-areal. x = c is where
  ingoing radial null rays keep R/(T* − t) fixed. It is a singular point of the solver's march in x, not of the field
  equations in the (τ, x) plane (*checked symbolically*, `I1152-mac/probes/p3_gauge.py`). No tool in the repository
  continues the family below D* (§2.1).
- **An evolution decides it, and the repository has one.** `solver/matter/ell_collapse.py` at ℓ = 0, with the r = 0
  entries of its power table set to 0, reads Δ(3.05) as 2.4575 against the true 2.4849, in 7 minutes on the Mac
  (§4.1). The decisive computation (§4) is a bisection at D 3.02 and 3.03 with controls at 3.05 and 3.1. It takes
  about 5 hours on two processes. Predictions are written in §4.3 before any run below D*.

## 1. The published record below D*

### 1.1 Bland's thesis

J. B. Bland, PhD thesis, University of Manitoba (2007), MSpace handle 1993/20437. It is a scan with OCR. Table 4.4 and
the fits were read from the page images.

- **Where.** §4.2.3, "Critical Collapse in Lower Dimensions: 3 < d ≤ 4", printed pp. 148–149 (PDF pp. 161–162).
  Table 4.4 is on p. 149, with columns d, Δ, γ.
- **Method.** A double-null code for the d-dimensional theory written as 2D dilaton gravity, in C, in double precision
  (Ch. 4.1). The initial data are a Gaussian shell. The code was "modified to carry out the lower dimensional study":
  the u spacing comes from a smooth function (his Eq. 4.33), and the initial grids have 8,000 to 12,000 points.
  The critical amplitude was found "at or near the level of machine code precision", which he puts at one part in
  10¹⁵.
- **How Δ was read.** "by observing the periodic behaviour of the matter field at the origin", in "a stable collapse
  run with a supercritical amplitude closest to a*". Data with −log(u* − u) < 2.5 are dropped. The rest is "fit to a
  sine wave function using KaleidaGraph Demo". At d = 4 the same method gives 3.44 ± 0.01 (his Fig. 4.7).
- **How γ was read.** A least-squares line through log r_AH against log(a − a*) for supercritical runs.
- **Resolution and error.** Both ± of Table 4.4 come from one rule, set out for d = 4 (Table 4.1, p. 129, and p. 141)
  and followed "consistent with the 4-dimensional study" below 4. The unknown critical value (a* for γ, u* for Δ) is
  varied until the fit's R² is largest, and the error is the range over which R² stays within 0.0001 of that maximum.
  So they are fit errors. No resolution study is given for d < 4.
- **DSS or CSS.** DSS at every d of the table, 3.02 included: each Δ is a period of the central field. On p. 156,
  from the fits, he discusses Δ diverging at d = 3 (his Fit 10), "the critical solution ... in three space-time
  dimensions is, at most, continuously self-similar". His best fit (Fit 9) gives a finite Δ(3) = 1.5 ± 0.6, and he
  notes that "different boundary conditions are used" than in the 2+1 AdS work.

### 1.2 The value quoted as Δ is γ

The row d = 3.02 of Table 4.4 reads Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042.

- Ecker et al., arXiv:2602.10185 v1 and v2, §6.2.1 (p. 40 of v2): "the data point ∆ = 0.1379 ± 0.0042 at D = 3.02
  from Ref. [18] suggests an even faster fall-off." Their Fig. 16 plots Bland's point at Δ ≈ 2.08, which is the
  correct value. So the error is in their sentence, not in their plot. Their inference survives the correction:
  2.083 lies 3.2 of Bland's error bars below their power law 3.88 (D − 3)^0.15, which gives 2.16 at D 3.02.
- This repository took the number from their text. The places are listed in §5.

### 1.3 Bland against our family

`I1152-mac/probes/p1_bland_vs_ours.py` compares Table 4.4 with `hp/data/delta_all.csv` and `hp/data/lowD_gamma*.jsonl`
(`I1152-mac/bland_vs_ours.csv`). At 3.02 it sums our Δ(D) Taylor series at D₀ 3.0475 (#1067, raw `I1067-dh610/`
M 512 and `I1014-dh170/` M 384 and M 320; `I1152-mac/series_3p02.csv`). Bland minus ours, in units of his error:

| d | Bland's Δ | ours | Bland − ours | in his errors |
|---|---|---|---|---|
| 3.02 | 2.083 ± 0.024 | 2.2033 (continuation) | −0.1203 | −5.0 |
| 3.05 | 2.526 ± 0.025 | 2.4849 | +0.0411 | +1.6 |
| 3.1 | 2.783 ± 0.015 | 2.7733 | +0.0097 | +0.7 |
| 3.2 | 3.097 ± 0.011 | 3.0947 | +0.0023 | +0.2 |
| 3.3 | 3.254 ± 0.019 | 3.2672 | −0.0132 | −0.7 |
| 3.4 | 3.354 ± 0.016 | 3.3663 | −0.0123 | −0.8 |
| 3.5 | 3.411 ± 0.017 | 3.4228 | −0.0118 | −0.7 |
| 3.7 | 3.451 ± 0.013 | 3.4652 | −0.0142 | −1.1 |
| 4.0 | 3.445 ± 0.013 | 3.4455 | −0.0005 | −0.0 |

There is no row at 3.9 in `delta_all.csv`. His γ against ours: +0.6, −0.7 and +0.2 of his errors at 3.5, 3.7 and 4.0.
Our lowest γ is at 3.15 (0.2273872422, M 128, raw `I1070-macm3/` 392ae38d, as `hp/lowD_gamma.py`'s table quotes it),
so there is no comparison at 3.02–3.1.

The continuation:

- The sum through order 8 of the M 512 series is 2.2033449 at 3.02, 2.2610130 at 3.025 and 2.3132683 at 3.03.
- Orders 0–8 of M 512 agree with M 384 to 7.4×10⁻⁴ or better (#1067). At 3.02 the last term is 6.0×10⁻⁵ and the
  geometric tail estimate is 4.1×10⁻⁵; that is an estimate, not a bound. Through order 7, M 512, M 384 and M 320
  agree at 3.02 to 2×10⁻⁹ (2.2034053).
- Control: the same sum at 3.04315 equals Newton's Δ there to 7.2×10⁻¹³ (bar 10⁻⁹, PASS). `--mutate` scales Δ₃ by
  1.001 and the control fails (exit 1).
- The sum continues the function Δ(D). It describes a solution below D* only if the family continues there (§2.1).
  The function has no singularity at D*: the ratio test on this series puts the nearest one at 2.994, and a plant at
  3.0431 is read back as 3.0431 ([DIRECTION_REVIEW.md](DIRECTION_REVIEW.md) §2.6, *numerical evidence*).
- The README's polynomial in √(D − 3) gives 2.20 at 3.02, the same reading by another route.

Three readings of Bland's 3.02 point remain open.

1. His error is underestimated there. A sine fitted to about two periods of a strongly anharmonic signal, with u*
   fitted at the same time, can be off by 0.1. At D 3.044375 only 37% of the odd field's power is in the first
   harmonic (`hp/data/echo_shapes.csv`).
2. Another DSS branch is critical at 3.02 (candidate c, §2).
3. The continued family exists but is not the attractor at 3.02.

### 1.4 The 2+1 literature (Λ < 0)

All of it is at D = 3 exactly, where a black hole needs Λ < 0. None of it continues to D > 3.

| Work | Method | Critical solution | Exponent |
|---|---|---|---|
| Pretorius & Choptuik, PRD 62, 124012 (2000) | evolution, AdS | CSS; "the cosmological constant is essential for black holes to form, yet apparently it plays very little role in the solution at the threshold" | γ = 1.2 ± 0.05 |
| Husain & Olivier, CQG 18, L1 (2001) (abstract only) | double-null evolution, AdS | — | apparent-horizon radius exponent ≈ 0.81 |
| Garfinkle, PRD 63, 044007 (2001) | exact CSS family, Λ neglected | φ = cT + ψ(R); smooth at the past light cone only for 4πc² = 1 − 1/(2n), n a positive integer; n = 1 is the 2+1 Robertson–Walker metric; n = 4 fits Pretorius–Choptuik | — |
| Garfinkle & Gundlach, PRD 66, 044015 (2002) | perturbations of Garfinkle's family | the solution with index n has n − 1 unstable modes, k = m/(2n); only n = 2 has one (k = 3/4) | n = 4: k = 7/8, which matches γ = 1.2, but it has three unstable modes |
| Clément & Fabbri, CQG 18, 3665 (2001); NPB 630, 269 (2002) | exact and quasi-CSS solutions with Λ | — | γ = 2/5; γ = 0.4 |
| Jałmużna, Gundlach & Chmaj, PRD 92, 124044 (2015) | evolution plus a model | the n = 4 solution "is only C3 at the lightcone and has three growing modes"; they conjecture "a yet unknown true critical solution that is analytic with only one growing mode" | γ = 8/7 predicted; mass exponent δ = 16/23 |

Two facts matter here.

- In 2+1 the solution with exactly one unstable mode (n = 2) is not the one the evolutions see (n = 4). What the
  evolutions approach is known; the analytic critical solution is still a conjecture (Jałmużna, Gundlach and Chmaj).
- The 2+1 exponent is γ ≈ 1.2. Bland's γ at 3.02 is 0.138 and falls toward 0.1 at d = 3 (his Fit 1). Nothing in
  print connects the AdS CSS solution at D = 3 to the asymptotically flat family as D → 3⁺ (LOW_D.md §6).

### 1.5 Nothing else in print below 3.05

Ecker et al. stop at D 3.05 ("numerically too costly to go below D = 3.05", LOW_D.md §9). Our converged points stop at
3.04315 (LOW_D.md §17, M 384, Δ = 2.431590741783993). The 2+1 works above are at D = 3. So Bland's d = 3.02 is the only
published number for 3 < D < D*.

## 2. The candidates

| | Candidate | Condition at the sonic point | Tool that computes it | Evidence |
|---|---|---|---|---|
| (a) | The DSS family continued through D* | None in the (τ, x) plane (§2.1). A condition would appear only if a characteristic of the ingoing field closed around the τ circle inside x < 1 (*inferred*). | None. `hp` marches in x and freezes at x = c. The RT prototype (`solver/rt/`) has no interior sonic line, but its dense f64 LU does not fit at the needed resolution (§2.1). | Δ(D) analytic through D* (§1.3); Bland above D* |
| (b) | A CSS solution, ψ = κτ + h(x), κ ≠ 0 | Analyticity at the past light cone x = c = 1, which selects a discrete set of κ. At D = 3 the analogous condition, smoothness of the metric in Garfinkle's chart, gives his integer n. | None for the real scalar. `solver/matter/css_*.py` solve the Hirschmann–Eardley κ-model (a complex field), and `solver/supercrit/` only the large-n branch. Zhao's D-dimensional system (LIT_REVIEW K1) is the equation set a shooting code would use. | None below D*. At D = 4 the real-scalar CSS solution of Brady, Choptuik, Gundlach and Neilsen is "not actually on the black hole threshold". Bland reads echoes at 3.02. |
| (c) | Another DSS branch | As for (a): none in the plane, the light-cone condition at x = 1 | hp, if a seed existed; none does | Bland's 2.083 only (§1.3, reading 2) |
| (d) | Not self-similar | — | an evolution only | none |

### 2.1 The sonic line of (a)

The p equation of `hp/src/model.rs` is x (x − c) p_x = −ωx p_τ + G p − c p + (n/2) c (p + m) (LOW_D.md §17). Three
facts, checked by `p3_gauge.py` (a)–(c) (exit 0; its control `--mutate=cross`, a wrong cross term, exits 1):

- **The gauge is polar-areal.** With R = x e^{−τ} and t = T* − e^{−τ}, the metric
  e^{−2τ}[a²((x² − c²)dτ² − 2x dτ dx + dx²) + x² dΩ²] is −(ac)² dt² + a² dR² + R² dΩ², with no dt dR term.
- **x = c is an ingoing null direction.** Radial null rays have dx/dτ = x − c or x + c. The first family is ingoing
  (dR/dt = −c). So x = c is where an ingoing ray keeps R/(T* − t) fixed. At the self-similarity horizon, x = c = 1,
  these rays generate the past light cone.
- **The p equation is transport along V = (ωx, x(x − c)) in (τ, x).** V does not vanish at x = c > 0. So the
  equation has no singular point there in the plane. Only the march, which treats x as time, breaks: where c < x, the
  ingoing characteristic moves outward in x.

Consequences, *inferred* from the three facts and not computed:

- Below D*, on the patch where c < x, the solution needs no regularity condition, as long as every characteristic that
  enters the patch also leaves it. The analyticity of Δ(D) through D* agrees with this.
- A condition like the light cone's would appear only if a characteristic closed around the τ circle at some x < 1.
  That would be a second ingoing null surface invariant under the self-similarity. If the patch stays narrow in τ just
  below D* (at D* the valley sits at one or two τ grid points of 320, LOW_D.md §17), the descent over the rest of the
  period should win, and no characteristic closes.
- The RT gauge has no interior sonic line by construction, since its lines ξ = const are timelike for |ξ| < 1
  ([RT_FORMULATION.md](RT_FORMULATION.md) §1).

What a solver for (a) below D* would need, *estimates*:

- **RT prototype as it is.** Its unknowns are L ≈ 3.5 N_t N (RT_FORMULATION §9.5: L = 11,425 at 32 × 101). If RT
  needs as many Fourier modes as hp near D* (N_t ≈ 320) and N ≈ 100–200 Chebyshev points, L is 1.1–2.3×10⁵. Its dense
  f64 LU preconditioner then needs 100–410 GB and, by the L³ law from 4.3 s at L = 11,425, 1–9 h per factorization.
  It does not fit.
- **hp with a two-dimensional solve on the patch.** March in x below and above a strip around x ≈ 0.0143. Solve the
  strip by collocation in (τ, x), with p's data entering through the strip's two edges as its characteristics say. This
  is new code, about a week.
- **RT with a block preconditioner** (Fourier-diagonal blocks in place of the dense LU). Also new code.

### 2.2 The CSS candidate (b)

At n = 1 our equations decouple and the scalar obeys the free 2+1 wave equation (LOW_D.md §6). Its CSS solution
regular at the centre is φ = −k ln(−t + √(t² − r²)), the same function as Garfinkle's (17) (by hand). In our
x = r/(−t) it is
−k ln(−t) − k ln(1 + √(1 − x²)), whose x-derivative has a (1 − x)^{−1/2} branch at the light cone (*checked
symbolically*, `p3_gauge.py` (d); its control `--mutate=wave` exits 1). Garfinkle's metric is smooth across the light
cone in his coordinate w, w^{2q} = v with 1/(2q) = 1 − 4πc², only when q is a positive integer n. That fixes c. For
D > 3 the real-scalar CSS solutions regular at the centre and analytic at the light cone are not known to us. Zhao's
type-k system in D dimensions (arXiv:1503.00666) is the equation set for them, and `solver/supercrit/zhao_map.py`
already checks its transcription at a fixed point. A shooting code for them, with a det M(λ) count of unstable modes
in the style of `solver/matter/css_count.py`, is about two days of work.

## 3. What decides criticality

A critical solution is self-similar and has exactly one unstable mode. It is also the attractor that near-threshold
evolutions approach. The two conditions are not the same.

- **Our mode count.** `hp/modecount_wind.py` and the other modecount tools count zeros of det M(λ) by the argument
  principle on a converged hp state ([MODE_COUNT.md](MODE_COUNT.md)). Counts exist at D = 4 and at large D. Above D*,
  at 3.04315, the states exist. If one mode matrix at M 320 costs about one Jacobian (#997's base stage took 4.5 h on
  10 shared threads), a count of about 80 determinants takes weeks (*estimate*). Below D* there is no state to count
  on. `hp/lowD_gamma.py` finds one root locally and does not count.
- **Why an evolution is needed.** First, no solver reaches below D* (§2). Second, a mode count does not settle the
  attractor: in 2+1 the one-mode solution (n = 2) is not what evolutions see, and the three-mode n = 4 solution fits
  them (§1.4). Third, candidate (d) is visible only in an evolution.
- **What the evolution shows.** Each candidate leaves a different trace in the central field near threshold: echoes
  with period Δ for (a) and (c), a monotone central field with ∂ψ/∂τ constant for (b), no self-similar stretch for (d).
  Universality, the mark of a single unstable mode, shows as the same Δ from two families of initial data.

## 4. The decisive computation

### 4.1 Probe: can the repository's evolution code read Δ at low D?

`solver/matter/ell_collapse.py` evolves the ℓ-multiplet in polar-areal gauge on a log-stretched grid, with non-integer
n. Its `run()` builds a table of powers of r. At ℓ = 0 two entries are infinite at r = 0 (r^{−1}, and r^{n−2} for
n < 2), where they multiply factors that vanish, so every ℓ = 0 run is NaN from its first step. The probe
`I1152-mac/probes/p2_evolve_l0.py` calls `evolve()` unchanged and sets those r = 0 entries to 0.

- **Bisection.** A Gaussian shell (r₀ 3, width 1), dx 4×10⁻⁴, rmax 30, to |A_hi − A_lo|/A < 10⁻¹². Status 1 and 2
  count as collapse, as in `solver/matter/ell_bisect.py`. (The probe's first run stopped at the first status 2;
  `p2_D*_run1_*` keep it.)
- **Estimator.** Successive extrema of the central field χ(0, t) in central proper time are Δ/2 apart in
  −ln(T* − t). So Δ = −2 ln[(t₃ − t₂)/(t₂ − t₁)] for each triple, whatever T* is. Planted check (`selftest`):
  Δ = 3.4454 and 2.4849 come back to 1.5×10⁻⁴ and 2.5×10⁻⁴; the control, the signal's Δ scaled by 1.1, misses by more
  than 0.1 (PASS).

Results (`I1152-mac/p2_controls.csv`, `probes/p2_D4.log`, `probes/p2_D3.05.log`; Mac, nice 10, two processes):

| D | wall | triple 1 | triple 2 | triple 3 | triple 4 | true Δ | mean of 2–3 | error |
|---|---|---|---|---|---|---|---|---|
| 4 | 334 s | 2.535 | 3.322 | 3.426 | 3.143 | 3.44545 | 3.374 | −0.071 |
| 3.05 | 438 s | 3.837 | 2.455 | 2.460 | 3.087 | 2.48493 | 2.4575 | −0.027 |

- Triple 1 contains the first implosion of the initial data.
- From triple 4 on, the triple's last extremum lies within about 2 grid steps of T* at the centre's dx
  (`Tstar_minus_tc_over_dx` in the CSV), and the readings scatter.
- So the code sees two echoes at double-precision tuning. At D 3.05 they give Δ to 0.03; at D 4, where the period is
  longer, to 0.12 and 0.02.
- **The rule "mean of triples 2 and 3" was chosen after these two controls.** It is fixed here, before any run below
  D*.

### 4.2 The computation

**Stage 1 (the cheapest).** `p2_evolve_l0.py` with `--tol=1e-13` and two arguments added: dx, with the step floor
10⁻³ × 0.3 dx that `run()` sets (the probe fixes both at dx 4×10⁻⁴), and the shell's width.

- D 3.02 and 3.03 (targets), 3.05 and 3.1 (controls, true Δ 2.48493 and 2.77331).
- dx 4×10⁻⁴ and 2×10⁻⁴ at every D. dx 10⁻⁴ at 3.02 and 3.05.
- Two families of initial data at dx 4×10⁻⁴: the Gaussian above, and a Gaussian of width 0.5.
- Reading: the mean of triples 2 and 3 of the last subcritical run.

**Pass criteria, in order.**

1. Controls: at each dx, the readings at 3.05 and 3.1 lie within 0.04 of the true Δ. If not, stop: the code does not
   resolve the echoes there, and stage 2 follows.
2. Convergence: at 3.02 and 3.03 the dx 4×10⁻⁴ and 2×10⁻⁴ readings agree to 0.04.
3. Universality: the two families' readings agree to 0.04 at each D.
4. Then compare the 3.02 reading, corrected by the 3.05 control's error at the same dx, with the predictions below.

**Control that must fail.** The 3.05 bar applied to the 3.1 run (true Δ 0.288 higher). It must fail at every dx. If
it passes, the bar cannot tell dimensions apart even at that distance, and stage 1 is void. The finer test is the
3.03 − 3.02 difference, 0.110 under (a).

**Machine and hours.** The Mac at two processes, nice 10. From the probe's 334–438 s per bisection at dx 4×10⁻⁴, and
cost ∝ 1/dx²: about 7 min, 30 min and 2 h per bisection at the three dx. Stage 1 is 8 runs at 4×10⁻⁴, 4 at 2×10⁻⁴
and 2 at 10⁻⁴: about 7 h of process time, 4–5 h of wall time.

**Stage 2 (only if stage 1 is not decisive).** More echoes need finer tuning than double precision gives. With
γ ≈ 0.14, each decade of tuning adds γ ln 10/Δ ≈ 0.15 echo. Four echoes need about 25 decades: an evolution in
double-double arithmetic with mesh refinement. No such code exists here; it is days of work.

### 4.3 Predictions, written before any run below D*

| Candidate | D 3.02 | D 3.03 | Other signature |
|---|---|---|---|
| (a) continued family | Δ = 2.2033 (the series' tail estimate 4×10⁻⁵) | 2.3133 | readings at 3.02, 3.03, 3.05, 3.1 on one smooth curve; the 3.03 − 3.02 difference 0.110 |
| Bland's point | 2.083 ± 0.024 | — | — |
| (b) CSS | no echoes | no echoes | central field monotone after the first implosion; fewer than two valid triples at every dx |
| (c) another DSS branch | a reading converged in dx and universal, away from both 2.20 and 2.08 | — | — |
| (d) not self-similar | triples that do not converge in dx or differ between families | — | — |

At the 3.05 control's error (−0.027 at dx 4×10⁻⁴), (a) is expected to read about 2.18 at 3.02, and Bland's value
about 2.06. The bar 0.04 separates them by three bars. My expectation, stated before the runs: (a), from the
analyticity of Δ(D) through D* and Bland's agreement above D*.

## 5. Discrepancies (reported, not fixed)

1. **0.1379 ± 0.0042 is Bland's γ, not his Δ.** His Δ at 3.02 is 2.083 ± 0.024 (Table 4.4, p. 149). The mislabel
   comes from Ecker et al.'s text (§1.2). In main at bb86e193 it sits in:
   - README.md:424, which also says the point "lies far below every reading and would need a resolution no 2007 code
     had". With 2.083 it lies 0.12 below our polynomial and 0.08 below their power law.
   - check_numbers.py:212;
   - hp/data/published_lowD_limits.json ("Bland2007_D3.02");
   - hp/plot_lowD_limits.py, which reads that file, and the figure hp/lowD_limits.svg it made;
   - notes/LIT_REVIEW.md:684 and notes/LOW_D_SPEEDUP.md:697.
2. **LOW_D.md §9 and LOW_D_SPEEDUP.md §4 call the thesis's content unverified or unreadable.** The scan reads with
   OCR, and the table and fits were checked on page images.
3. **Issue #1152's body also quotes "Δ = 0.1379 ± 0.0042".** Same correction.

## 6. Proposed README text (for the coordinator)

In place of the two sentences after the D → 3 table:

> Bland's thesis (2007) has one evolution below D*: at d = 3.02, Δ = 2.083 ± 0.024 and γ = 0.1379 ± 0.0042
> (Table 4.4; Ecker et al. quote the γ as Δ). It lies 0.12 below the analytic continuation of our Δ(D), 2.2033, and
> 0.08 below their power law. Above D* his values agree with ours within 1.7 of his error bars
> (notes/LOW_D_BELOW.md).

The table's third column can take Bland's point as a row, d = 3.02, 2.083 ± 0.024, if the coordinator wants it there.

## 7. Recommended tasks (for the coordinator to file)

1. **Stage 1 of §4.2.** The Mac or a Linux runner, 4–5 h. Copy `p2_evolve_l0.py` into `solver/matter/` with the
   dx and width arguments and the ℓ = 0 guard.
2. **Fix the 0.1379 mislabel** in the files of §5.1 and redraw hp/lowD_limits.svg. Check check_numbers.py's
   `--selftest` after.
3. **A real-scalar CSS shooter in D dimensions** (§2.2), with a mode count, to give candidate (b) numbers. About two
   days. Worth it only if stage 1 sees no echoes.
4. **A solver for (a) below D\*** (§2.1). About a week. Worth it only if stage 1 reads (a).

## 8. Files

Raw folder `I1152-mac/` of the raw-data repository:

- `bland_vs_ours.csv`, `series_3p02.csv` and `probes/p1_bland_vs_ours.py`, with `probes/p1.log` (exit 0) and
  `probes/p1_mutate.log` (exit 1).
- `p2_controls.csv` and `probes/p2_evolve_l0.py`, `probes/p2_table.py`, with the bisection logs, the `jsonl` records,
  the result files and the central histories of D 4 and 3.05.
- `probes/p3_gauge.py`, with `probes/p3_gauge.log` (exit 0), `probes/p3_gauge_mut_cross.log` and
  `probes/p3_gauge_mut_wave.log` (exit 1).
- `lit/read_log.md`: the sources read, with URLs, sizes and SHA-256 hashes.
