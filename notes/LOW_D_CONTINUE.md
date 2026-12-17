# LOW_D_CONTINUE: continuing the family through the sonic closing toward D = 3 (#1153)

Stage 1 of [#1153](https://github.com/nmoinvaz/choptuik-large-d/issues/1153): the design, stopped for review. The probes
ran on the Mac at one process; their code, logs and CSVs are in raw `I1153-mac/`. The groundwork is
[LOW_D_BELOW.md](LOW_D_BELOW.md) §2.1 and [LOW_D.md](LOW_D.md) §17.

## Answer

- **The pick is (b): hp's own march, with the radial variable tilted on the valley's segment only.**
  - On the segment 0.01 → 0.02 the march runs in ξ, with x = ξ + h(θ) β(ξ).
  - β = 16 s²(1 − s)², with s = (ξ − 0.01)/0.01, vanishes with its slope at both nodes. So the node states, the
    unknowns, the centre and horizon series and the phase row are the same in both charts.
  - Only that segment's Taylor recursion changes.
- **Why it can work.**
  - The p equation is transport along (ωx, x(x − c)) (LOW_D_BELOW.md §2.1).
  - Below the closing, the set where c < x is a small oval around the valley point. Each p characteristic that enters
    it has a minimum of x at the entry and a maximum at the exit, and then leaves. Nothing there is singular.
  - The march in x fails because x = const turns spacelike on the oval.
  - A march in ξ needs ξ = const to stay between the two null directions: x − c − ω x_θ < 0 < x + c − ω x_θ.
  - With h of period π (as c), such an h exists at a radius x when ⟨c − x⟩_θ > 0 there. Take
    h′ = (x − c)/ω + ε, with ε > 0 and of the mean that makes h′'s mean zero.
  - This is exact when c does not vary across the strip, and *inferred* otherwise.
  - On the two states probed, ⟨c − x⟩_θ is at least 0.0271 along the segment. That is 1.6×10⁴ times the gap at
    3.04315.
- **The premise, tested on the converged D 3.04315 state at M 320 (probe 2, double precision).**
  - The tilted march goes from node 0.01 to node 0.02 in 2715 steps, against 17698 for the march in x at the same
    tolerance. hp's stored plan has 13235 Taylor steps in this segment.
  - The tilt keeps the p coefficient's margin at 1.12×10⁻³ or more; in x it is the gap, 1.69×10⁻⁶.
  - It reaches node 0.02 to 4.8×10⁻⁷ (relative) at M 320 and to 7.0×10⁻⁸ at M 384. The march in x reaches it to
    2.2×10⁻¹⁰ at both.
  - The difference falls with M and not with the tolerance (10⁻¹² and 10⁻¹³ give the same 4.76×10⁻⁷). So it is the
    τ truncation of the two charts' collocation systems, not the integration.
  - The control, the chart term ω x_θ dropped, fails at ξ 0.01397.
- **The same condition marks where a new sonic condition would appear.**
  - The light cone x = c = 1 is the closed ingoing characteristic the family already has.
  - A second one inside x < 1 would need ⟨c − x⟩_θ to reach 0 near the valley (an averaging argument, *inferred*).
    There, regularity would have to be imposed, as at a sonic point.
  - Each new state's ⟨c − x⟩_θ is the leg's warning, and the tilt's own condition.
- **Cost (*estimate*).**
  - With the valley segment's steps cut by probe 2's ratio, one D 3.04315 solve would take about 3800 s at M 320 and
    10600 s at M 384, at the iteration counts win2 needed (`cost.csv`). Today it takes 17219 s and 54371 s.
  - The code is 3–5 days.
- **The pilot** (§4, its criteria written here first):
  1. Reproduce 3.04315 from above in the tilted chart, to 10⁻⁹ of its table value.
  2. Step to 3.0430 and 3.0425.
  3. Meet the series' continuation, 2.430367360516 and 2.426271035955, to 10⁻⁸.
- **The link to #1152.** If the family continues, its Δ is 2.313268 at 3.03 and 2.203345 at 3.02 (the series;
  their spreads in §5). The solver would replace the series' tail estimates by computed values. It says nothing on
  which solution is the attractor.

## 1. The closing as the probes see it

Probe 1 (`probes/p1_valley_profile.py`) integrates each state's valley segment along its stored plan with the kernel's
Taylor stepper, as `hp/sonic_valley.py` does. At every step it records c − x on the 320 grid angles. The end
reproduces the next node to the state's residual floor; the control, the equations at D + 10⁻⁴, fails
(`valley_shape.csv`):

| D | gap | x of the gap | grid angle | α (x-curvature of min c − x) | β (θ-curvature, per rad²) | ⟨c − x⟩_θ at the gap | smallest ⟨c − x⟩_θ on the segment | end vs next node |
|---|---|---|---|---|---|---|---|---|
| 3.04335 | 1.3097×10⁻⁵ | 0.014288 | 23 | 184.0 | 0.02488 | 0.03309 | 0.02713 | 4.1×10⁻³⁰ |
| 3.04315 | 1.6909×10⁻⁶ | 0.014262 | 23 | 179.1 | 0.02485 | 0.03306 | 0.02710 | 7.3×10⁻²¹ |
| 3.04335, equations at D + 10⁻⁴ (control) | | | | | | | | 1.3×10⁻², fails |

- The gaps are #926's (1.309667×10⁻⁵ at 3.04335; LOW_D.md §17).
- At the gap, c − x is below 10⁻³ on 12.5% of the angles and below 10⁻⁴ on 4%. So the valley is narrow in x
  (α ≈ 180) and wide in θ.
- Its shape hardly changes between the two D; only its floor falls.

**The oval below the closing, *estimate*** (`oval.csv`).
- The gap is continued below D* on #926's line (D* 3.043120, slope 0.05695; `I926-mac/tangency_M320.log`).
- The shape is held at 3.04315's α and β.
- The half-widths are then √(−g/α) in x and √(−g/β) in θ, and the tilt must give ω h′ β ≥ −g.

| D | gap on the line | half-width in x | half-width in θ (grid points of 320) | tilt needed, ω h′ |
|---|---|---|---|---|
| 3.0430 | −6.8×10⁻⁶ | 1.95×10⁻⁴ | 1.7 | 6.8×10⁻⁶ |
| 3.0425 | −3.5×10⁻⁵ | 4.4×10⁻⁴ | 3.8 | 3.5×10⁻⁵ |
| 3.03 | −7.5×10⁻⁴ | 2.0×10⁻³ | 17.7 | 7.5×10⁻⁴ |
| 3.02 | −1.3×10⁻³ | 2.7×10⁻³ | 23.4 | 1.3×10⁻³ |

- The line is an extrapolation by up to 0.023 in D, from three points 2×10⁻⁴ apart. The 3.03 and 3.02 rows only
  size the problem.
- Probe 2's tilt reaches ω h′ 3.1×10⁻³ at the valley's angle, with the margin held above 1.1×10⁻³. That peak exceeds
  the 3.02 row's depth. Whether its width in θ covers the oval there is for h's refit along the leg (§3).

## 2. The candidates

| | Formulation | What it needs at the sonic line | Cost | Failure modes |
|---|---|---|---|---|
| (a) | A global (τ, x) collocation across the line, in RT's gauge or ours, with sparse or iterative linear algebra | Nothing: the equations are regular there | 1.1–2.3×10⁵ unknowns at 320 harmonics. The dense f64 LU of the RT prototype needs 100–410 GB (LOW_D_BELOW.md §2.1). An iterative solve preconditioned by Fourier-diagonal blocks is untested. New code: about two weeks (*estimate*) | The preconditioner: the solution's τ dependence is strong (320 harmonics), so frozen-coefficient blocks may need many GMRES steps. The horizon: #1116 needed an analytic element there, and plain Chebyshev failed. |
| (b) | hp's march in a tilted variable ξ on the valley's segment (the pick) | ⟨c − x⟩_θ > 0 across the segment, and an h(θ) fitted to the leg's valley | Same unknowns and engine. The valley segment shrinks from 13235 to about 2000 steps (`cost.csv`). Code: 3–5 days (*estimate*) | τ truncation in the tilted chart (probe 2: 4.8×10⁻⁷ at M 320, 7.0×10⁻⁸ at M 384, between charts). The oval outgrowing h's window. A second closed characteristic, where the condition fails. |
| (c) | A domain split at the sonic line with a local series across it | — | — | It reduces to (a) or (b). The march in x is singular on the whole interval of x where min_θ(c − x) < 0: there the leading coefficient, multiplication by x − c(θ) on the Fourier vector, is not invertible. A series in x about one point cannot cross an interval. A two-variable expansion across the oval is (a) on a strip; a series in ξ is (b). |
| (d) | The literature (read, §6) | — | — | No method for a sonic set that does not close in τ. The closest device is (b)'s. |

## 3. The pick, and what it takes

**The equations in ξ.** With x = ξ + h(θ)β(ξ), x_ξ = 1 + hβ′ and x_θ = h′β:

```math
c_\xi = \frac{x_\xi G}{x},\qquad a_\xi = \frac{x_\xi H}{2x},\qquad
p_\xi = x_\xi\,\frac{-\omega x\,p_\theta + Gp - cp + \tfrac{n}{2}c(p+m)}{x\,(x - c - \omega x_\theta)},\qquad
m_\xi = x_\xi\,\frac{-\omega x\,m_\theta - Gm + cm - \tfrac{n}{2}c(p+m)}{x\,(x + c - \omega x_\theta)}
```

G and H are those of `hp/src/model.rs`; θ derivatives are taken at fixed ξ. Probe 2 integrates exactly these.

**In hp.**
- A per-segment option in `model.rs`: in the Taylor recursion, x becomes a series in the step variable at each grid
  angle (degree 4 in ξ), in place of the scalar x₀ + t. The products and the divisions by x and by
  x ∓ c − ω x_θ are then pointwise in θ, like the fields'.
- The planner sizes steps from the tilted coefficient.
- The driver supplies h and h′ on the half grid.
- Jets, Jacobians and the mode matrix come from multishoot unchanged, and segments without the option keep their bits.

**h for a leg.**
- h′ = A(φ − ⟨φ⟩), with φ = exp(κ(cos 2(θ − θ_v) − 1)), θ_v the valley's angle, and A and κ set from the leg's last
  state.
- Probe 2 used A = 1.45×10⁻³ and κ 5.5. Half of A, or κ 2, gave margins of 7.7×10⁻⁴ and 1.7×10⁻³, with end
  differences of 4.2×10⁻⁷ and 4.6×10⁻⁷.

**Per point (*estimate*, `cost.csv`).**
- On win2's records at 3.04315 (10 threads), a step-iteration costs 0.40 s at M 320 and 0.32 s at M 384.
- With the valley segment cut by probe 2's step ratio (0.153 at M 320, 0.129 at M 384), the plan has about 3150
  and 3340 steps. A point then takes about 1 h and 3 h, at win2's iteration counts.
- The Taylor recursion's step limit is not DOP853's, so the ratio is a guide, not a measurement.
- From 3.043 to 3.02 in steps of 10⁻³ is 23 pairs of M, about 4 days on one machine.

## 4. The pilot, with its criteria written first

**Code checks (any native build).**
- K1. With no segment tilted, `highm_check.py ref` and `scaled` stay bit-identical to the stored references.
- K2. The tilted segment, in double-double, from the converged 3.04315 node state at 0.01, reproduces node 0.02 to
  10⁻⁶ at M 320 and 1.5×10⁻⁷ at M 384. These are probe 2's chart differences, with margin, and the difference must
  fall with M. Its control, the chart term dropped, must fail (above 10⁻³ or non-finite).

**Pilot (a 10-thread machine, about 12 h).**
- P1, the control above the closing: Newton in the tilted chart at 3.04315, M 320 and 384, started from the x-chart
  state. It stops by the residual-floor rule.
  - Pass: |Δ(384) − 2.431590741783993| ≤ 10⁻⁹ and |Δ(384) − Δ(320)| ≤ 10⁻⁹.
  - The x-chart's own M difference there is 1.0×10⁻¹⁰ (LOW_D.md §17).
- P2, below the closing: 3.0430 and 3.0425 at M 320 and 384, by the same rule.
  - The tilt's margin, min(c − x + ω x_θ), stays positive on the plan.
  - min(c − x) on the segment is negative, which shows the state is below the closing. Its size is compared with
    `oval.csv`, as information.
- P3, continuity:
  - |Δ − series| ≤ 10⁻⁸ at both D: 2.430367360516 at 3.0430 and 2.426271035955 at 3.0425 (`p3/pilot_predictions.csv`).
    The series' spread over M 512, 384p and 320 there is 1.4×10⁻¹⁰ and 1.9×10⁻¹⁰, and its tail estimates are
    2×10⁻¹² and 6×10⁻¹².
  - This bar holds the secant dΔ/dD across the closing to about 1.3×10⁻⁴, against the series' 8.164 and 8.221.
  - ⟨c − x⟩_θ along the segment is recorded at every state.

**Outcomes.**
- **All pass.** The family continues analytically through D*. The leg goes on to 3.03 and 3.02, with h refitted and
  ⟨c − x⟩_θ watched.
- **P1 passes but Newton fails below.** A fold or a branch point at the closing. Track the Jacobian's sensitivity
  (`sens_max`) from 3.0435 down; a fold makes it diverge at the turning D. The series' ratio test, which puts the
  nearest singularity of Δ(D) at 2.994 and reads a planted one at 3.0431 back (DIRECTION_REVIEW.md §2.6), predicts
  neither (*numerical evidence*).
- **Converged in M but off the series beyond the bar.** Reported as a discrepancy: a non-analytic continuation, or a
  fault.

## 5. The link to #1152

The series' continuation (`p3/pilot_predictions.csv`; the sums of LOW_D_BELOW.md §1.3, D₀ 3.0475):

| D | Δ (M 512, k ≤ 8) | tail estimate | M 384p and M 320, k ≤ 7 | dΔ/dD |
|---|---|---|---|---|
| 3.03 | 2.313268307 | 5.6×10⁻⁷ | 2.313269933, 2.313269934 | 9.983 |
| 3.02 | 2.203344859 | 4.1×10⁻⁵ | 2.203405293, 2.203405291 | 12.16 |

- These are what #1152's evolutions would read if the continued family is the attractor there.
- #1152 stage 1b was not decisive (comment 7359850944). Bland's 2.083 ± 0.024 lies 0.120 below the 3.02 value.
- The solver would compute the family's Δ at 3.03 and 3.02 to about 10⁻⁹, replacing the series' 4×10⁻⁵ tail
  estimate and its 6×10⁻⁵ spread at 3.02. It would also give γ there (`hp/lowD_gamma.py`), against Bland's 0.1379.
- Whether the family is the attractor at 3.02 needs its unstable modes counted (MODE_COUNT.md) or an evolution. The
  solver gives the states those need, and does not decide it.

## 6. Literature read for (d)

- **J. M. Martín-García, C. Gundlach, PRD 68, 024011 (2003), gr-qc/0304070** (ar5iv, characters 0–100000 of 143647,
  read this session; the rest unread).
  - On their outer patch "τ=−ln r", and the metric carries a function ξ(τ) of τ alone (Eq. (21)).
  - "Putting both lightcones on a line of constant x requires ξ(τ) to be non-constant", and "There is no outer
    coordinate patch that does not have at least one function like ξ(τ)" (§III.B). In their numerics "the free data
    are the metric function ξ(τ) and the matter functions".
  - Their equations "become singular at the future lightcone because the denominator of the right hand side vanishes
    there" (§III.C, Eq. (25)), and they expand there in "two free periodic functions".
  - They march in x with "shooting methods on the x axis", pseudo-spectral in τ (§IV).
  - They do not discuss a characteristic turning tangent to x = const inside a patch. Their τ-dependent coordinate
    function is the same device as (b)'s h(θ). There it places closed characteristics, the light cones, at fixed x;
    here it keeps a march non-characteristic where no characteristic closes.
- **T. Harada, H. Maeda, PRD 63, 084022 (2001), gr-qc/0101064** (journal reference from its arXiv listing's DOI; full
  text read).
  - In the self-similar fluid "the system of equations has an apparent singularity at a point z = z_sp at which the
    relative velocity of z = const world line with respect to the fluid element is equal to the sound speed". There
    "The regularity requires the following condition" (Eq. (2.46)), and "Every regular solution must cross the sonic
    point".
  - Citing Ori and Piran, there is "only a discrete set of solutions which are analytic at the sonic point".
  - In a CSS solution the line z = z_sp is a characteristic at every τ, a closed one in the τ direction. So a
    condition there fits the criterion of the Answer. The oval below D* does not close in τ, and no condition is
    expected (*inferred*).

Not read: Ori and Piran's paper itself; Martín-García and Gundlach past character 100000; and Reiterer and
Trubowitz's coordinates beyond the past light cone. Gundlach, Hilditch and Martín-García's review describes their
solution as analytic "from Γ through to somewhat to the future of C₀⁻" (LIT_REVIEW.md).

## 7. Discrepancies and what was not shown (reported, not fixed)

1. **Probe 2's no-tilt run was planned as a control that must fail.** It is not one: above the closing the march in x
   is valid, and it reached node 0.02 (17698 steps, 2.2×10⁻¹⁰). It is kept as the baseline of steps. The probe's
   control is the run with the chart term dropped.
2. **Probe 1's first run integrated the wrong segment** (0.005 → 0.01). Its filter, both end nodes below 10⁻² in
   c − x, excluded the valley segment, whose outer node lies above. It now takes the plan's densest segment. The
   first run is kept in `superseded/p1_wrong_segment/`.
3. **Probe 2's first two runs recorded a meaningless margin.** The minimum was taken over DOP853's rejected trial
   stages, so it read −1.8×10³⁰⁸. It is now taken on accepted steps. Those runs are in `superseded/p2_margin_run1/` and
   `p2_margin_run2/`.
4. **Probe 3's first control run had no `--mutate` flag** (exit 0; `superseded/p3_mutate_noflag/`). Rerun with the
   flag, it exits 1.
5. **Probe 2 is double precision and compares two discretizations.** It cannot show the tilted chart at hp's 10⁻²¹;
   that is K2's and P1's job. Probe 5 (`probes/p5_mdiff.py`, `xchart_mdiff.csv`; its control, the grid shifted by one
   point, fails) puts the difference in scale. Between the stored x-chart states at M 320 and M 384, the fields at
   node 0.02 differ by 7.4×10⁻⁸ (p), 8.9×10⁻⁶ (m), 4.1×10⁻⁷ (a) and 2.5×10⁻⁸ (c), while Δ moves by 1.0×10⁻¹⁰. The
   tilted chart's differences at M 320 are 7.1×10⁻⁸, 4.8×10⁻⁷, 3.3×10⁻⁹ and 3.0×10⁻¹¹. Each is at or below the x
   chart's own τ truncation there, so P1's bar of 10⁻⁹ on Δ is not threatened by them (*inferred*).
6. **LOW_D_BELOW.md §2.1 has the valley at D* "at one or two τ grid points of 320"** (from LOW_D.md §17). Its
   floor is; its width is not. At the gap, c − x is below 10⁻³ on 12.5% of the angles, and the oval's estimate grows
   to 23 grid points each side at 3.02. That note's inference, that no characteristic closes, still stands here, since
   ⟨c − x⟩_θ stays at 0.027 or more.
7. **Nothing below D* was computed.** The oval's size and the costs are estimates.
8. **W52 (D 3.00928125) is the one kept walk row above the own-plan gate.** The walk adopted the gate (|F| at most
   10⁻²⁰ on the state's own plan) at W65, after W52's row was taken, and W52's own-plan residual is 4.96×10⁻²⁰ (raw
   `I1153-mm5/frontier/h22/planchk/W52_pt_own.log`, ed0f6eb81). Its γ
   run's two Newton steps on the stored plan moved Δ by −9.575×10⁻²³, to |F| 3.7×10⁻²⁸ (raw
   `I1274-macm3/d300928125_m320_h22/delta_steps_gate.txt`, 2a7b7e8b3; its check of each step's recorded dΔ fires on a
   10⁻²⁷ shift). The replans of W65 and W66 moved Δ by 6.1×10⁻²³ and 7.8×10⁻²², so W52's gate failure moves Δ by
   about as much as theirs did. The row stays as stored.

## 8. The walk's kept chart runs out of margin

The 22-node walk keeps one tilted chart and builds each start on it (`march_rn.py --build --keep_chart`). Check B1
asks that the model margin min(c − x + ω x_θ) at the predicted state be at least 0.8 ε₀ = 4×10⁻⁴. The margin is the
p equation's divisor: the kernel divides each Taylor coefficient of p by x(x − c − ω x_θ) = −x × margin
(`taylor_coeffs_tilted`, hp/src/model.rs), so at zero margin the p equation is singular on that chart.

- On the kept chart the margin falls 7.6×10⁻⁶ a point on average, from 7.31×10⁻⁶ at W13 to 7.88×10⁻⁶ at W58.
- It went under the bar at W23 (3.9759×10⁻⁴). A quadratic through the 44 build margins reaches zero at W74.2,
  D 3.00859 (W74.15–W74.35 over fit windows; numerical evidence; `--planted` recovers a planted zero).
- From W23 on every build stopped at B1 and the lane copied its nearest input's converged state. A copy starts at
  max|F| 4.3–5.0×10⁻² and a built start at 1.6–6.2×10⁻⁵, so a copy needed 3 Newton calls (W56: 4) where a build
  needed 1: 5,821–10,416 s a point against 2,288–2,507 s.
- At the built points' mean, W23–W56 would have taken −66.9% of their 68.4 lane hours (−65.4% to −68.4% over the
  built points' range; F665).

`hp/data/walk_cost.csv` and `hp/walk_cost.svg` (`hp/export_walk_cost.py`, `hp/plot_walk_cost.py`) hold every point's
start, build and margin. A renewal moves the walk onto a fresh chart (raw `I1153-mac/renew_h22/`).

## 9. The M wall

The walk solves at M 320 and stores no M error. `hp/i1153/m_wall.py` fits three forms to every measured change
Δ(M2) − Δ(M1) in main's tables. They were registered with their forecasts and scoring before the M 384 solve at W56
(raw `I1153-mac-mwall/criteria.md`, e0e2dda8).

- **F1** doubles per fixed step in D. **F2** is e(M, D) = −A exp(−κ β(D) M), with κ 2.026 from the nine tilted changes.
  **F3** carries the dd ladders' rate in M to W56.
- At W56 (D 3.00915625) they forecast Δ(384) − Δ(320) = −3.357×10⁻⁶ (F1), −7.069×10⁻⁶ (F2) and −7.058×10⁻⁶ (F3). The
  M 384 kit's own forecast was −1.9 to −2.3×10⁻⁶.
- **B384 measured −7.6037×10⁻⁶** (dh610, raw `I1153-dh610/m384/`). Its record did not pass the kit's bar B1: the solve
  stopped on "line search" at max|F| 2.2×10⁻¹².
- The cause: the kit's filter removes 10 weak directions (σ 2×10⁻⁷ to 2.6×10⁻⁶), and they hold all of the step and of
  F's image. So the kept step cannot lower |F| (raw `m384/B384/c5_line/`, 47cf091f6).
- The full step, formed once and evaluated with no Jacobian (state 5, raw d5ceb64f7), has max|F| 2.2×10⁻¹⁷ and moves
  Δ by −1.5×10⁻¹⁴. B384 had converged, and only the filter stopped it.
- **Registered verdict: not scored**, since the rule scores only a record that passed the kit's bars.
- Read by the same rule on state 5, as a stated deviation, the change is **F2, clearly** (|c| ≥ 5.867×10⁻⁶). F2 is
  inside its range (r 1.076), F3 inside (r 1.077), and F1 misses (r 2.26). These are in `hp/data/m_wall_score.csv`
  (`python3 i1153/m_wall.py score --b384 REC --state5 S5 --csv data/m_wall_score.csv` from hp/, with the two JSON files
  of `m384/B384/` at d5ceb64f7; `score --selftest` reads seven planted values, and `--mutate=widen` must fail).
- If F2 holds, the walk's Δ at W56 carries an M error of about 8.1×10⁻⁶. Holding it to 5×10⁻¹¹ takes M 697 at W56,
  943 at D 3.005 and 2110 at D 3.001, or about 20, 48 and 516 hours per walk point (`hp/data/m_wall_lowD.csv`;
  numerical evidence, resting on the deviation reading).
- At M 384 the filter's cut removed directions that carry the solution, so a solve past M 320 needs that cut checked
  first.

![Δ's M changes against D, the three forms' forecasts at W56, B384's measured change, and the M and hours F2 asks
for below D 3.009](../hp/data/m_wall_lowD.svg)

## 10. Files

Raw `I1153-mac/` of the raw-data repository at 0898e90a (the Mac, one process at nice 10, 2026-12-02 21:53–22:13 UTC):

- `probes/p1_valley_profile.py`, `p1_run.sh`: the valley's shape per state (`p1_D3.043350/`, `p1_D3.043150/`, the
  control `p1_D3.043350_mutate_shift/`, with logs), and `valley_shape.csv`.
- `probes/p2_tilt_segment.py`, `p2_run.sh`: the tilted march and its variants and control (`p2/`), and
  `tilt_runs.csv`.
- `probes/p3_series_pilot.py`: the predictions (`p3/pilot_predictions.csv`), and its control (`p3_mutate/`).
- `probes/p5_mdiff.py`: the x chart's own M 320 against M 384 field differences per node (`xchart_mdiff.csv`,
  `p5_mdiff.log`, exit 0), and its control (`p5_mutate/`, exit 1).
- `probes/p4_summary.py`: `valley_shape.csv`, `tilt_runs.csv`, `oval.csv` and `cost.csv`, with its checks (exit 0)
  and its control (`--mutate`, exit 1).
- The inputs, read with `git show`, not copied: `I343-win2/states/lowD343_D3.043350_M320.npz`,
  `I945-win2/leg/states/lowD343_D3.043150_M{320,384}.npz`, `I945-win2/leg/leg_points.jsonl`,
  `I926-mac/tangency_M320.log`, the series of `I1067-dh610/` and `I1014-dh170/`, and main's `hp/data/delta_all.csv`
  at 42681fc2.
