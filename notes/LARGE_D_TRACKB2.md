# Track B2: the selection read on the inner Stokes line, at finite D

Issue #1148. §1–5 are stage 1's design, committed before any run, so §3's predictions are pre-registered. Stage 2's
verdict is §6. The planted-truth plan and its amendments are [hp/trackb2/PLAN.md](../hp/trackb2/PLAN.md).

Notation: n = D − 2, z = x², ξ = x/√n, ω = 2π/Δ, θ = ωτ.
- M is hp's number of τ points, and k_max = M − 1 is the top harmonic.
- Form S is hp's: fields p, m, c, with B = 1/a² slaved by the momentum constraint (#1089 slice 3).
- The fast mode's factor is E = ((1 − z)/z)^{n/2}. Gravity changes ln E only by O(1) (BEYOND_LIGHT_CONE §2.6).

## 1. The formulation

**The condition.** Let Y = (p, m, c) be the solution regular at the centre, with data P = √n p₁(θ), c₀(θ) and Δ. Let Y⁺
be Y continued through Im z > 0 to a real point x₀ = ξ₁√n > 1.
- Y is analytic at the light cone if and only if Im Y⁺(x₀, θ) = 0 for all θ.
- This is (E2) of BEYOND_LIGHT_CONE §2.7, which sketches the proof: the Cauchy problem in x is unique on (1, x₀].
- At n = ∞ it becomes INNER_STOKES's selection, the vanishing of the fast-type Stokes multipliers.

**The path**, in the upper half-plane:
1. **Leg 1.** hp's form-S centre series, evaluated at z_c = r_c e^{iφ₀} (r_c ≈ 0.7) and at z = 1, with no steps.
2. **Leg 2.** The ray z = re^{iφ₀}, from r = r_c to R = nξ₁², with φ₀ ∈ (π/2, 5π/8]. It is integrated in ln r by
   L-stable implicit Taylor steps[^hw]. INNER_STOKES starts on arg ξ² = 5π/8.
3. **Leg 3.** The arc |z| = R, from arg z = φ₀ down to 0, by explicit Taylor steps. Nothing is stiff there.

**The system** has 2M + 1 rows and 2M + 1 unknowns. The unknowns are P(θ_i), c₀(θ_i) and Δ. The rows are:
- M selection rows: Im Y⁺(x₀, θ_i) along the fast mode's left eigenvector, de-mixed by e^{−Π} as in INNER_STOKES;
- M gauge rows: c(θ_i, 1) − 1, from leg 1 at z = 1;
- hp's phase row.

There is no horizon series and no Taylor step on [0, 1].

**The solve.**
- Exact Jacobians come from dual numbers carried along the path, as in #1088 Track B.
- The harmonic levels are solved in hier.py's Schur order, with Δ in the outermost level.
- The start is the D = ∞ inner solution (`hier.py`, M ≤ 7), continued in ε = 1/n. The chain runs downward from D = ∞
  and needs no fit across D.

## 2. The three growths

**1. Horizon series order, about D: does not grow.** There is no horizon series.
- **Leg 1.** Its order K₀ falls with D: 184, 132 and 102 at D 10³, 2·10³ and 4·10³. Its radius in x is 1.53, 2.13 and
  2.99 (FACTORED_FORM_S §6).
- **Leg 2.** It spans ½ln(nξ₁²/r_c) in ln ξ: 1.33, 2.02 and 2.72 at D 250, 10³ and 4·10³, with ξ₁² = 0.04 and r_c = 0.7.
  Its steps are sized by the slow fields, so their count grows only like ln n.
- **Leg 3.** It is fixed in ξ. Its step count follows the top harmonic's phase (k_max ω)²ξ₁²/2, which is set by M and
  not by D, as for F₁ in FACTORED_FORM_S §6.

**2. Shadow gain off the solution, about 2^{n/2}: does not grow.** The shadow belongs to the horizon-analytic family
continued to x* (#1088 Track B), and B2 never forms that family. On each leg the fast mode shrinks in the direction of
integration (checked by hand):

```math
|E(re^{i\varphi})|^{4/n} = 1 + \frac{2|\cos\varphi|}{r} + \frac{1}{r^2}\ \ (\tfrac{\pi}{2} \le \varphi < \pi), \qquad
|E(Re^{i\varphi})|^{4/n} = 1 - \frac{2\cos\varphi}{R} + \frac{1}{R^2} .
```

- The first falls as r grows. The second falls as φ falls, to e^{−1/(2ξ₁²)} at x₀.
- Rounding in the fast direction is therefore damped, never amplified. An L-stable step damps it without resolving the
  rate n/(2|1 − z|).
- Leg 1's largest term over its sum is 1.0 at every D (FACTORED_FORM_S §6).
- Off the solution, the light-cone branch (1 − z)^{σ_R} enters the centre coefficients only past order σ_R ≈ n/2 ≫ K₀,
  damped there by r_c^{n/2}. For the free field this follows from the coefficients of ₂F₁(a, b; (n+1)/2; z), checked
  by hand.

**3. The weak harmonic ladder: does not grow at fixed M once n ≫ (k_max ω)², and still grows below that.** A fixed
precision, set by M, takes its place.
- **Why today's rows are weak.**
  - hp and #1129 match two slow solutions that agree to all orders in 1/n for every Δ, so Δ enters only through the
    fast mode, at x ≈ 0.7.
  - There, the fast amplitude carries INNER_STOKES's transport factor ξ^{2⟨F²⟩} at ξ ≈ n^{−1/2}, which is n^{−⟨F²⟩}.
  - Track A's Δ gain grows as n^{3.73}–n^{3.79} over D 10³–10⁴: 8.9e4, 1.234e6, 4.6e6, 1.7e7, 6.2e7, 5.25e8 (#1088
    comment 7178170289; #1129 comment 7332603534). Against it, ⟨F²⟩ = 3.65–3.73 at D = ∞ and n⟨p₁²⟩ = 3.86–3.89 at
    D 226–264. The exponents agree; this is numerical evidence, not a derivation.
  - Below that factor, harmonic j's grip falls like e^{−πjω/2}, with pre-asymptotic powers of n while (jω)² ≳ n
    (LARGE_D_BASICS §3.4).
- **B2's rows are the jump itself, at fixed ξ₁.**
  - S_ν ∝ F_ν e^{π|ν|ω/2} (INNER_STOKES), so the high harmonics' rows are strong.
  - Δ enters at first order. In the toy's C(1), κ_J was 0.27–0.28 at n = 20–200, and Newton converged quadratically
    (BEYOND_LIGHT_CONE §4).
  - No transport factor appears. What is left is the correction e^{O((k_max ω)²/n)}, with (k_max ω)² ≈ 700 at M 8 and
    1.4·10⁴ at M 32.
- **What remains is fixed in ξ, so it is fixed in D at fixed M.** These are precision costs, each measured in stage 2:
  - the jump's range e^{π(k_max−1)ω/2} through products of harmonics, which de-mixing removes at leading order;
  - leg 2's anti-heat e^{|cos φ₀|(jω)²ξ²/2};
  - the readout's factor e^{−1/(2ξ₁²)};
  - the turning points of negative harmonics at ξ² ≈ i/(4ω|j|), on arg z = π/2 (FACTORED_FORM_S §1). Past them one
    branch grows by about e^{2ω|j|}, from the eikonal (checked by hand).
- **The basin.** BEYOND_LIGHT_CONE §7's basin, δ ≲ e^{−πkω}, is handled by the harmonic levels and the ε continuation.
  Neither depends on D.

## 3. Predictions (written before any run)

All at fixed M 8 (harmonics 1–7), and also reported at M 6 and 10.
- **κ** is the 2-norm condition number of the Jacobian, with de-mixed rows, P in inner normalization, and each harmonic
  level scaled to unit norm. The raw κ is reported too, against the same bars.
- **Cost** is one Newton step's wall time (residual and Jacobian) on one core, at fixed precision.

| quantity | D 250 | D 10³ | D 4·10³ | stop rule (#1148) |
|---|---|---|---|---|
| κ(D)/κ(10³) | 0.03–30 | 1 | 1/3–3 (model 1.7) | outside 1/10–10 at 4·10³ |
| cost(D)/cost(10³) | 0.6–1.0 | 1 | 1.0–1.4 | above 4^0.5 = 2.0 at 4·10³ |
| digits for Δ to 10⁻²⁵ | P | P | P | — (predicted the same P at all D, P ≤ 85) |
| \|Δ₈ − Δ_record\| | 10⁻⁶–2·10⁻⁴ | same | same | — (an M truncation, falling ≥ 10× per M step) |

- **κ.** The model is e^{(7ω)²(1/n₁ − 1/n₂)} = e^{0.53}.
- **Cost.** Leg 1 shrinks (K₀ 184 → 102), leg 2 grows like ln n, and leg 3 is fixed.
- **Digits.** 85 is the top of BEYOND_LIGHT_CONE §7's range for the complex path.
- **Δ.** From #1088 Track B at D 100 (+3.7e-3, −1.1e-4 and +1.8e-6 at M 6, 8 and 10), and from INNER_STOKES's M = 7
  offset of 2.2e-5 in ω.
- **Not tested in stage 2.** At M 32 the precision is fixed and larger, about 150 digits. A step at D 10⁵–10⁶ then costs
  what one costs at D 10³, times about 1 + ln(n/10³)/ln 57.

## 4. What it shares with the earlier routes, and how it avoids each failure

- **Track A.** It shares form S, the centre series, the gauge and the phase row. It avoids the horizon series of order
  1.3n + 20, the 1370–12886 Taylor steps and the n^{3.77} Δ gain.
- **#1088 Track B.** It shares form S's slaving, Jacobians from dual numbers, and solving the weak part apart from the
  rest. It avoids the 2^{n/2} shadow (§2.2).
- **#1090.** B2 needs no horizon variable. It keeps that route's rule that constants are formed in the lane's precision.
- **#1126 and #1129.**
  - Shared: E in closed form, and the centre series whose order falls with D.
  - Their real join at z = ½ matches slow bands for every Δ. So Δ entered there at second order (3.5e-4 h²), and p₁'s
    harmonics 13–31 were near-null (σ from 4e-39 to 9e-36). B2's rows are the jump, at first order in Δ.
  - Their frozen coordinates started 2e-11 off. B2's start comes from D = ∞.
- **#1131, #1091 and #1093.** B2 forms no b₀ on real series, freezes nothing, and needs no 0.06n extra digits.
- **BEYOND_LIGHT_CONE (E2), (c) and §7; LIT_GAPS_LARGED lead 8.**
  - B2 is (E2) on a path of type (c), at finite n, along the inner solvers' ray.
  - §7's weights and basin become costs fixed in D (§2.3).
  - §7's strip objection stands. Off the solution, the jump's harmonic series is truncated at M, as the inner solvers
    truncate it. Their ω offsets at M = 1, 3, 5 and 7 are −22%, +1.56%, −0.077% and +0.0022%.
  - Lead 8 says (E2) pays only past D of a few times 10⁴, so stage 2 tests B2's scaling, not its speed.
- **INNER_STOKES.** It shares the ray, de-mixing and `hier.py --schur`. B2 replaces the n = ∞ formal start with the
  exact centre series and keeps every 1/n term.

## 5. Risks, and the gates that check them first (PLAN.md)

- **G0: complex singularities.** R_c² is 2.33, 8.96 and 36 at D 10³, 4·10³ and 10⁴, which puts the nearest pair near
  |ξ|² ≈ 0.002–0.004.
  - At D 60 its angle in z was 1.68 rad (BEYOND_LIGHT_CONE §2.3), which lies between π/2 and 5π/8.
  - If it is a pole, either side serves, as on pole-field paths[^fw].
  - If it is a branch point, φ₀ goes below it.
- **G1: precision.** The same Δ must come out at P and P + 64 bits, with the same P at every D.
- **G2: basin.** Each ε step must converge in at most three Newton iterations.

## 6. Stage 2's verdict (2026-12-02)

Stage 2 stopped at T2 by t5's word, and G1, G2 and T3 did not run. The runs and their amendments are in PLAN.md, the raw
output is in `I1148-mac` of the raw-data repository, and the numbers are in `hp/trackb2/trackb2.csv`,
`trackb2_xstar.csv` and `trackb2_levels.csv`.

**Positive: at M 8, the conditioning, the cost, the harmonic-7 gain and the basin do not grow from D 10³ to 4·10³.**
These were measured at T2's manufactured solution X*, without Newton (amendment 3), at 282 bits, with ξ₁ 0.2 and
r_c = 0.7·n/998:

| ratio, D 4·10³ to 10³ | κ | κ_raw | CPU cost of one residual and Jacobian | harmonic-7 Δ gain | basin |
|---|---|---|---|---|---|
| measured | 0.68 | 0.69 | 1.09 | 0.34 | 2.16 |
| bar (#1148's stop rule, amendment 3) | 1/10–10 | — | ≤ 2.0 | 1/10–10 | 1/10–10 |

- κ and the cost lie inside §3's predictions of 1/3–3 and 1.4.
- Every check passed, and every control fired, the inside control as amended (PLAN.md, amendment 4).
- T1, the free field through the path code, passed.
- Two parts of the design are what keep these ratios fixed:
  - Leg 2 starts at r_c fixed in ξ² (amendment 2). With r_c = 0.7 at every D, one path at D 4·10³ costs 10× or more.
  - x₀ is fixed in ξ. With x₀ fixed in x, κ rises 860× from D 10³ to 4·10³.

**Negative: B2's Newton basin is too small for any start available today.**
- Plain Newton's basin at X* is about 10⁻³⁹ at both D. This is the estimate σ_min(J)/c, where c is the measured
  curvature.
  - On a planted quadratic map the estimate came within 0.29–0.77 of Newton's true ball radius.
  - It lies 170–370× below §7's e^(−7πω) = 3.3·10⁻³⁷.
  - Amendment (a)'s start, 10⁻²⁰ off, was outside it, and Newton failed there.
- Each harmonic level's own basin at ξ 0.2 is 10⁻¹⁵ to 10⁻¹⁸. That is σ/c for an offset in that level's unknowns alone,
  on that level's rows (`t2b_probe.py`):

| relative basin | P₁ | P₃ | P₅ | P₇ | Δ |
|---|---|---|---|---|---|
| D 10³ | 1.5·10⁻¹⁷ | 1.8·10⁻¹⁷ | 3.1·10⁻¹⁶ | 8.6·10⁻¹⁵ | 2.2·10⁻¹⁸ |
| D 4·10³ | 2.5·10⁻¹⁷ | 2.8·10⁻¹⁷ | 4.7·10⁻¹⁶ | 1.7·10⁻¹⁴ | 3.3·10⁻¹⁸ |

- Nested levels after `hier.py` (`t2_levels.py`) were tested only on a synthetic map, built from the probe's block sizes
  and curvatures with random signs (`t2b_synth.py`).
  - There they did not widen the basin.
  - A nested solve took 43–260 evaluations, and 181 where it converged.
  - At 275 s of CPU per evaluation at D 10³, one T2 run would take 7–20 h.
  - They were not run on the rows.
- So no start that a fit or a D = ∞ continuation gives today reaches the basin. By §3's estimate, hp's records cut to
  M 8 are 10⁻⁶ to 2·10⁻⁴ off.

**Where this note's text and the measurements disagree:**
- §1: de-mixing by e^(−Π) at the lanes leaves κ within 48× of κ_raw (1.2·10²² against 5.9·10²³ at D 10³). The weak
  pair σ = 6.8·10⁻⁵ and 2.3·10⁻⁷ sets κ.
- §2.1: on hp's records, leg 1's order K₀ does not fall with D. It stays near 215 for 282 bits (amendment 2).
- §2.2: the levels and the ε continuation do not, as measured, handle §7's basin at ξ 0.2.
- §3: κ's model gave e^0.53 = 1.7, and 0.68 was measured.

**The open question** is a way into a basin of 10⁻¹⁵ to 10⁻¹⁸ at M 8. Two candidates:
1. **ε continuation from D = ∞ with a predictor error below the basin.** Either a Taylor series of the solution in
   ε = 1/n about D = ∞, where each order is one linear solve with the D = ∞ Jacobian, or an order-p extrapolation
   through earlier B2 solutions. At D 10³, ε ≈ 10⁻³, so 6 orders reach 10⁻¹⁸ if the coefficients are of order 1.
2. **Each level read at its own radius,** as `hier.py`'s approach and polish radii do (level 7 is polished at ξ ≈ 0.15
   there). The rows' gains fall by about 10²¹ from ξ 0.2 to 0.1 (amendment 3's x₀-in-x run), so a smaller radius
   trades gain for basin.

## 7. B2's start: gates 1 and 2 (#1154, 2026-12-03)

Both gates were posted with their criteria before they ran (`hp/trackb2/PLAN_START.md`, with amendment 1). The raw
output is in `I1154-mac` of the raw-data repository. The numbers are in `hp/trackb2/trackb2_gate1.csv` and
`trackb2_gate2.csv`.

**Gate 1 fails: the stored D = ∞ start is 14 decades outside B2's level basins.** It is good to 2·10⁻⁵ (the M 7 inner
solution), against a level bar of 2.2·10⁻¹⁹ (Δ's own basin over 10). So no ε schedule exists (`gate1_eps.py`).
- **The ladder fit** of Δ(ε) to the 19 direct records, D 432–20000, needs order K = 10 (residuals within 2.4× err).
  - a₁ and a₂ match the stored fits: 10.375286 against 10.3753, and −49.1687 against −49.1685.
  - a₀ is 2.0·10⁻²⁴ from the README's Δ∞, inside its 5.9·10⁻²⁴.
  - The relative coefficients alternate in sign and grow about 12× per order (envelope 0.54·0.0857^−k). §6's "6 orders
    reach 10⁻¹⁸ if the coefficients are of order 1" therefore does not hold.
- **What would pass.** An exact start (ε₀ = 0 and exact Δ₁, Δ₂) passes in 34 solves: 13 Taylor seeds from ε 6·10⁻¹⁶,
  then 21 order-12 steps at r 3.81. That is 396 evaluations and 1.26 days of CPU, and only the last two solves are
  nested.
  - The largest ε₀ that passes is 8.8·10⁻⁴¹, the plain bar, since a seed above it costs 150 evaluations.
  - The largest |δΔ₁| that passes is 1.2·10⁻⁸ relative.
  - So the continuation needs B2's own M 8 solution at D = ∞ to about 10⁻⁴⁰, and its Δ₁ to about 10⁻⁸. What is stored
    is 2·10⁻⁵ and 1.6·10⁻².
- **Assumptions:**
  - M 8's ε coefficients grow like the full-M ladder's.
  - B2 keeps 275 s per evaluation far above D 4·10³.
  - The start error is Δ's alone. The errors of P's harmonics are not measured.
- **Controls:** all as registered.
  - The planted R = 1 series passed with ε₀ = 0 and failed with ε₀ = 2·10⁻⁵.
  - The error estimates matched the planted errors to 10^0.001, and the a_k = 100^k mutation fired at 10^26.
  - The planted-truth refit recovered R to 1.000, and its R/4 mutation fired.
  - Amendment 1 fixed the reference's precision: Lagrange extrapolation cancels about 10³⁴. The first run's misfire,
    10^1.14, was that reference's own rounding.

**Gate 2 passes at ξ₁ 0.10: there every level's own basin is at least 4.9·10⁻⁴,** against B₂ = 2·10⁻⁴ (10× the stored
start, since gate 1 failed). These were measured at D 10³, 282 bits, at T2's X* (`t2b_probe.py --xi1`,
`gate2_verdict.py`):

| own basin (relative) | P₁ | P₃ | P₅ | P₇ | Δ |
|---|---|---|---|---|---|
| ξ₁ 0.10 | 7.9·10⁻³ | 4.9·10⁻⁴ | 3.7·10⁻² | 2.2·10² | 9.4·10⁻³ |
| ξ₁ 0.125 | 1.4·10⁻⁵ | 1.6·10⁻⁵ | 3.2·10⁻⁴ | 1.8·10⁻² | 2.3·10⁻⁶ |
| ξ₁ 0.15 | 3.2·10⁻¹¹ | 3.7·10⁻¹¹ | 7.0·10⁻¹⁰ | 2.9·10⁻⁸ | 5.2·10⁻¹² |
| ξ₁ 0.175 | 5.9·10⁻¹⁵ | 7.4·10⁻¹⁵ | 1.3·10⁻¹³ | 4.6·10⁻¹² | 9.0·10⁻¹⁶ |
| ξ₁ 0.2 (§6) | 1.5·10⁻¹⁷ | 1.8·10⁻¹⁷ | 3.1·10⁻¹⁶ | 8.6·10⁻¹⁵ | 2.2·10⁻¹⁸ |

- **Validity.** Every new basin is valid (q(2s)/q(s) 3.999–4.003) and resolvable. In every run, q without the linear
  term gave 2.000, so that control fired. The stored ξ₁ 0.2 basins failed, as their control must.
- **Margin.** The Taylor start's error at D 10³, E_T(1/998) = 3.8·10⁻⁵ (reported, not a criterion), is 13× below P₃'s
  basin at ξ₁ 0.10.
- **What the pass does not show:**
  - **Conditioning.** At ξ₁ 0.10 the raw condition number is 5.6·10²⁶, against 5.9·10²³ at 0.2, and P₇'s column still
    dominates every selection row. The own basins hold the other levels fixed. A nested solve on these rows has not
    run.
  - **Whether the solution moves with ξ₁.** In T2, X* solves the rows at every radius by construction, so the probe
    cannot show whether B2's M 8 solution moves with ξ₁. If the rows read only the jump's amplitude, it does not move.
    Then a solve at ξ₁ 0.10 and a polish at 0.2 are `hier.py`'s approach and polish, and the polish needs the ξ₁ 0.10
    floor inside ξ₁ 0.2's basins. Those are 2.2·10⁻¹⁸ for Δ's level and about 10⁻³⁹ for plain Newton. That floor is
    not measured.
  - **Scope.** It covers one D (10³) and one M (8).

## 8. B2 from the stored solves, and whether the solution moves with ξ₁ (#1154, 2026-12-03)

The terms are `hp/trackb2/PLAN_STORED.md` (step 0) and `PLAN_XI.md` ((1)). Each amendment was posted before the runs
it governs. The runs are in `I1154-mm5` of the raw-data repository; the diagnostics, the judges' outputs and the graphs
are in `I1154-mac`. The numbers are in `hp/trackb2/trackb2_stored.csv` and `trackb2_xi_singular.csv`.

**Plain Newton from the stored solves stalls at about 2·10⁻⁵ of the start's residual, so the nested levels are needed
even where a stored state exists.** The starts are #1098's ladder states at D 10³ and 4·10³, resampled to M 8
(`stored_start.py`), predicted about 10⁻⁵ from B2's M 8 solution. Stage A is `b2_newton.py` at ξ₁ 0.10.

| D | evaluations | CPU | max\|G\| start → final | ratio | Δ₈/Δ_ladder − 1 after the first step | final |
|---|---|---|---|---|---|---|
| 10³ | 30 (cap) | 0.40 h | 2.5·10⁻⁸ → 4.5·10⁻¹³ | 1.8·10⁻⁵ | 1.69·10⁻⁵ | 2.09·10⁻⁴ |
| 4·10³ | 8 (no step accepted) | 0.13 h | 1.4·10⁻⁸ → 3.1·10⁻¹³ | 2.2·10⁻⁵ | 1.96·10⁻⁵ | 1.96·10⁻⁵ |

- **The first full step** cuts max|G| by 3.1·10⁴ and 4.5·10⁴, and moves P by 1.2·10⁻⁵, as predicted. No later full
  step is accepted. At D 4·10³ the trial residual falls about 4× per halving of λ at first, from 1.6·10⁻¹⁰ at λ 1 to
  3.4·10⁻¹³ at 1/32. So the step's quadratic term dominates its linear one.
- **At D 10³** damped steps lower max|G| only from 8.0·10⁻¹³ to 4.5·10⁻¹³, while Δ₈ drifts from 1.7·10⁻⁵ to
  2.09·10⁻⁴ above Δ_ladder. The rows are nearly flat along a direction that moves Δ by about 10⁻⁴, so a stalled
  iterate does not fix Δ₈.
- **The Δ check** (bar 2·10⁻⁴): D 4·10³ agrees, inside the predicted band. D 10³'s final value is outside the bar, but
  it is read at an unconverged iterate. Both signs are opposite to the D = ∞ estimate of about −2·10⁻⁵
  (PLAN_STORED.md). That is not resolved.
- **Controls.** The mixed-D control fires (4.9·10⁻³). The radius control at ξ₁ 0.2 was not run: the path to ξ₁ 0.2
  fails at the singular point below, so its failure would not measure the basin. `b2_newton.py --judge` therefore
  prints "A CONTROL MISBEHAVES", since it requires that record.
- **Cost.** An evaluation takes 47–62 s of CPU on mm5 with `path_tp.py`'s starts, against 275 s registered.
- **The Taylor-series start** (amendment 1). path.run's Lagrange start for each Hermite–Obreshkov step is outside
  Newton's basin at D 4·10³, where the step matrix's singular values span 0.41 to 1.2·10¹⁵. `path_tp.py` starts each
  step from the Taylor series at x_a, cut at its smallest term. It gives the same rows to 10⁻⁴⁵ (`tp_check.py`). T2's
  manufactured X* is smoother, so T2 never met this.

**The real solution has a branch point near B2's ray, at ξ ≈ 0.1795·e^(0.94i), fixed in ξ.**

| D | s (in x) | \|ξ\| | arg | exponent α |
|---|---|---|---|---|
| 10³ | 3.3225473 + 4.5925439i | 0.17943 | 0.9445 | 0.558 |
| 4·10³ | 6.7939278 + 9.1014389i | 0.17962 | 0.9296 | 0.580 |

- **Location.** The Domb–Sykes ratios of the Taylor series give s and α: order 40, at points walked toward s
  (`loop_mono.py`). A simple pole has α = 1. The ray to ξ₁ 0.2 (arg 5π/16 = 0.98) passes s 0.05 rad away, and the
  path fails at the step past it at both D. The path to ξ₁ 0.10 stays within |ξ| 0.10.
- **More singular points.** At D 10³ the loops met others between s and the real axis, about 0.55 apart in x (0.017 in
  ξ). One is near 3.68 + 4.14i and one near 3.9 + 3.5i; amendments 2 to 4 shrank the loops to avoid them.
- **Monodromy** (half loops, amendment 4). The solution goes half way round s each way, and m compares the two ends.
  - **Planted:** m 9.3 about the free model's branch point (fires) and 1.2·10⁻⁵⁴ about no singular point (clean).
  - **D 10³:** m 4.3 about s and 3.7·10⁻⁶³ about no singular point, with every step converged. So s is a branch point.
  - **D 4·10³: inconclusive.** The counterclockwise half reached the antipode with max|y| 9.6. The clockwise half's
    last step, to that same point, did not converge (max|y| 8·10¹²²). It was not retried, as registered. On the
    clockwise side max|y| rose from 11 to 24 over the two steps before it, while the counterclockwise half arrived at
    that point with no growth. A second sheet would show this, but it is not a verdict.

**(1)'s verdict: on the real rows at D 10³, B2's path to ξ₁ 0.2 reads the solution on another branch, so the solution
read there moves with ξ₁** (PLAN_XI.md, amendment 1). At D 4·10³ it is inconclusive. The argument of PLAN_XI.md (1)
needs no branch point between the path and the real axis, and s is one.

**`xi_move.py` at T2's X* gives "moves" by its bars, but at its own noise.** X* is entire, so this tests only the
argument's first-order structure.

| ξ₁ | d_G, largest (against 0.10) | noise (v from δ against 2δ) | second difference / first difference in η | κ_raw |
|---|---|---|---|---|
| 0.10 | — | 1.4·10⁻¹⁷ | 5·10⁻³³ | 5.6·10²⁶ |
| 0.15 | 7.7·10⁻⁷ | 7.6·10⁻⁷ | 3.6·10⁻²⁴ | 7.1·10²² |
| 0.2 | 1.6·10¹ | 0.94 | 1.1·10⁻¹⁷ | 5.9·10²³ |

- **Validity** passes at every radius (2.0000 ratios, signals at least 10²⁷ above max|F*|). The mixed-radii control
  fires (9.7·10³³).
- **The noise** was predicted at most 10⁻¹⁵ (`xi_noise.py` gives the last two columns). It is 7.6·10⁻⁷ at 0.15 and
  0.94 at 0.2. The cause is the rows' curvature in η, which grows from about 5·10⁻³ of their slope at ξ₁ 0.10 to 10¹³
  at 0.2. At δ 10⁻³⁰ the second-order part is then 10⁻¹⁷ of g, and J⁻¹ amplifies it to the size of v.
- **So at X*:** d_G at 0.15 equals its noise. At 0.2, v's first-order error is about as large as the measured move.
  This discrepancy is reported, not fixed. A rerun at δ 10⁻⁴⁵ would bring the second-order part to about 10⁻³²
  relative, with the signal still about 10²⁸ above the rounding at 0.2 (an estimate). It has not run.

## 9. The readout stays at ξ₁ 0.10: where s is against D, and the nested solve there (#1154, 2026-12-03)

t5 kept the readout at ξ₁ ≤ 0.10, with no polish at 0.2. The terms are amendment 5 of `hp/trackb2/PLAN_XI.md`. The
runs are in `I1154-mm5/sheet` and `/nested`; the checks and the graph are in `I1154-mac`. The numbers are in
`hp/trackb2/trackb2_sheet.csv`.

**The branch point s stays at |ξ| ≈ 0.1796 from D 10³ to 4·10³, so a fixed ξ₁ 0.10 stays well clear of it.**

| D | loop radius (ξ) | m about s | m about nothing | \|ξ_s\| | arg ξ_s | α |
|---|---|---|---|---|---|---|
| 10³ | 0.0047 | 4.31 | 3.7·10⁻⁶³ | 0.17943 | 0.9445 | 0.558 |
| 2·10³ | 0.0024 | 2.14 | 1.9·10⁻⁶³ | 0.17961 | 0.9348 | 0.556 |
| 4·10³ | 0.0024 | 2.15 | 2.7·10⁻⁶³ | 0.17962 | 0.9296 | 0.570 |

- **The locator** passed its planted check (`loc_check.py`). From 0.15 away on the free model it puts the branch
  point within 6·10⁻⁶ and its exponent within 2.4·10⁻³. The control, a wrong exponent, fails.
- **Each place is decisive:** a branch point by half loops, with every step converged, and the last two estimates
  within 9·10⁻⁷ to 1.8·10⁻⁶ in ξ. Halving the loops' radius in ξ avoided the singular points on other sheets.
- **Against D:** |ξ_s| moves by 1.8·10⁻⁴ and then 6.8·10⁻⁶ per doubling of D − 2. arg ξ_s falls by 0.0097, then
  0.0053, toward the real axis and away from the ray (0.982).
- **What it does not show.** The registered reading of the convergence radius along the ξ₁ 0.10 path does not
  measure the distance to a singular point. Its smallest values, 0.0033 and 0.0015 in ξ at D 2·10³ and 4·10³, come
  from a stiff exponential component on the ray's first points (`radius_prec.py`):
  - the same at 282 and 564 bits;
  - coefficients that fall to 10⁻¹⁷ at order 20, then grow 10¹² by order 30;
  - α 17.2 and offsets within 4% of e^(λx)'s fingerprint under the same formulas, α = 1 + 39·3/7 = 17.71 and an
    offset of 70/λ (λ 375 and 242).

  So nothing here shows that the region between the ξ₁ 0.10 path and the real axis is free of singular points. A
  comparison of ξ₁ 0.10's rows through a second, lower path would test that directly.

**With the harmonic levels, B₂'s real rows at ξ₁ 0.10 converge from the ladder's stored starts at D 10³ and 4·10³,
where plain Newton stalled (§8). Δ₈ sits 6.4·10⁻⁵ below the ladder's Δ at both D.**

The levels are t2_levels.py's: harmonic 1 with the gauge rows and Δ outermost, then harmonics 3, 5 and 7. Their terms
are PLAN_XI.md amendment 5 (b), and the verdict is `b2_newton.py --judge --nested`.

| D | evaluations | CPU | max\|G\| start → final | inner floors (h3, h5, h7) | Δ₈/Δ_ladder − 1 |
|---|---|---|---|---|---|
| 10³ | 231 | 2.99 h | 2.52·10⁻⁸ → 3.85·10⁻⁷⁸ | 7.6·10⁻⁸⁰, 4.2·10⁻⁸⁰, 3.4·10⁻⁸¹ | −6.420·10⁻⁵ |
| 4·10³ | 149 | 2.18 h | 1.37·10⁻⁸ → 4.07·10⁻⁷⁴ | 1.7·10⁻⁷⁴, 2.4·10⁻⁷⁴, 9.7·10⁻⁷⁵ | −6.374·10⁻⁵ |

- **Converged:** both runs reach the outer tolerance 2⁻²⁴², far past the registered 10⁻²⁰ of the start. Every outer
  step was taken at full length. The first evaluation reproduces step 0's start exactly.
- **Cost:** inside the predicted 43–260 evaluations and 1–4 h, at 47–53 s per evaluation. Solving the inner levels
  at the start alone takes 49 and 78 evaluations.
- **Δ:** inside the bar 2·10⁻⁴, and the control (D 10³ against D 4·10³'s ladder Δ, 4.65·10⁻³) fires. The predicted
  +2·10⁻⁵ came from step 0's first step, which had not reached the solution, and is wrong in sign and 3.2× too small.
  The offset is the same at both D to 4.6·10⁻⁷. That points to the truncation at M 8, which is not tested.
- **The outer convergence is linear below 10⁻¹⁸.** Each step cuts the outer residual by 10⁻⁷–10⁻⁵ at D 4·10³ and
  10⁻¹³–10⁻⁹ at D 10³, until the last step reaches the floor. The steps use the exact Jacobian's Schur complement, and
  the cause has not been looked at. The linear tail costs about 30 of D 4·10³'s 149 evaluations.

**hp's form S at M 8 turns singular at its own solution, in harmonic 7.** This was found by (c) (PLAN_XI.md amendment
6), which compares B₂'s Δ₈ with hp's form S at M 8 on the ladder's layout. hp's form S was built for M 32, 48 and 64
only; 6415a52e adds M 8, and the residual at M 32 is bit-identical before and after (fs_bits.py).
- **(c) is not judged at either D.** Newton in double-double from the ladder states truncated to M 8 stopped by the
  floor rule at max|F| 1.9·10⁻¹² (D 10³) and 1.5·10⁻³ (D 4·10³). The pending Newton step still moves Δ by 9·10⁻⁶ and
  1.4·10⁻⁷, far above the registered 10⁻¹² of Δ.
- **The singular direction.** At D 10³ the two weakest singular values fall with the residual: 1.1·10⁻⁸, 2.2·10⁻¹⁰ and
  2.8·10⁻¹⁴ while max|F| falls 5.7·10⁻⁷, 1.5·10⁻⁹ and 1.9·10⁻¹². Their vectors are harmonic 7 in every field (p₁,
  m_h, the nodes' p and m). It is not the precision: the step is the same in double- and quad-double to 9·10⁻¹⁶, and the
  residual along it grows as λ². At D 4·10³ harmonic 5 enters too. This is the near-null top harmonic that the ladder
  holds and releases, at M 8's top. It may also be the cause of (b)'s linear outer tail, which is untested.
- **Precision at D 4·10³.** The registered double-double was not enough there. The stored state's horizon block is
  9.2·10⁻¹⁶ in double-double, and 6.183·10⁻⁵² in octo-double, which is the ladder record's own check.
- **Unjudged readings.** Δ₈^hp/Δ_ladder − 1 is −6.398·10⁻⁵ and −6.383·10⁻⁵, against B₂'s −6.420·10⁻⁵ and
  −6.374·10⁻⁵. That is the size truncation predicts, but only to hp's own uncertainty of 5·10⁻⁶ and 8·10⁻⁸ of Δ.

**B₂'s path does not carry an M 16 state at D 10³: the Hermite–Obreshkov step's matrix turns singular on the arc.**
This was found by (d), which asks whether Δ_M converges in M. t5 set its bars: a fall of the offset by at least 100×
from M 8 to M 16 means truncation, and less than 10× means not truncation alone. The nested solve was to run only if
estimated under 8 h. It was not run.
- **Prediction** (`m_decay.py`, the D 10³ ladder state). Each odd harmonic is about 15× smaller than the one before.
  Scaling the offset with the largest dropped amplitude gives Δ₁₆/Δ_ladder − 1 = −1.2·10⁻⁹. Scaling it with that
  amplitude squared gives −2.4·10⁻¹⁴. Both pass the 100× bar.
- **Pilot.** At the path step 0.15 the step's matrix is singular on the arc's first step. At 0.075 the arc's steps
  need 10, 13, 19 and 31 Newton iterations, then do not converge in 40. The full evaluation stops on a singular matrix
  after 7 min. An M 8 evaluation takes 45 s. The cause has not been looked at.
- **Estimate.** M 16 needs four more nested levels than M 8. (b)'s run gives 231 × 16–150 ≈ 3,700–35,000 evaluations
  at more than 6 min each, so at least 370 h. Even if the new levels cost nothing, it is at least 23 h. The numbers
  are in `hp/trackb2/trackb2_m16_*.csv`, and the graph is `I1154-mac/graphs/m16_estimate.svg`.
- **Why the path fails** (`ho_sing.py`; numbers in `trackb2_hsing_*.csv`, graph `I1154-mac/graphs/m16_hsing.svg`).
  - **Not the step matrix.** Its smallest singular value stays at 0.15–0.17 on the arc, up to the failing step.
    h·λ stays 24 or more from every zero of the Padé denominator, and the step matrix matches D(hA) there.
  - **Not the Jacobian.** From ho_step's own start, Newton with a fresh Jacobian converges quadratically, while
    ho_step's Newton, which reuses its Jacobian, takes 10, 19 and then over 40 iterations.
  - **The start.** Its residual grows from 7·10⁻⁸ to 1.6 along the arc. The solution's Taylor radius falls from 0.48
    to 0.24 there, against a step of 0.22. At M 8 the radius is about 1.9 at the same points.
  - **What would not help.** Halving the arc's chords only moves the failure further along the arc. A different
    variable along the same arc cannot help, since the radius belongs to the solution. Whether the short radius
    is a singular point of the M 16 system or stiff growth of harmonic 15 is not settled.

[^hw]: E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems*,
    2nd rev. ed., Springer Ser. Comput. Math. 14 (1996), ISBN 978-3-540-60452-5.
[^fw]: B. Fornberg, J. A. C. Weideman, *A numerical methodology for the Painlevé equations*, J. Comput. Phys. 230
    (2011) 5957–5973 (notes/LARGE_D_LITERATURE.md).
