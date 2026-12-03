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

[^hw]: E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems*,
    2nd rev. ed., Springer Ser. Comput. Math. 14 (1996), ISBN 978-3-540-60452-5.
[^fw]: B. Fornberg, J. A. C. Weideman, *A numerical methodology for the Painlevé equations*, J. Comput. Phys. 230
    (2011) 5957–5973 (notes/LARGE_D_LITERATURE.md).
