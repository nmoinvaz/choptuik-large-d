# Track B2: planted-truth plan (#1148)

This plan is written and committed before any run. Its pass criteria and controls are fixed here. A later change is
made only in a new commit that says why, and only before the run it affects. The formulation is in
[notes/LARGE_D_TRACKB2.md](../../notes/LARGE_D_TRACKB2.md), and its §3 holds the predictions.

**Code path.** Every test runs the same code: leg 1 (the centre series), leg 2 (the ray), leg 3 (the arc), the readout
rows, and Newton. A test changes only its equations' source term or the data. Output goes to `I1148-mac/` in the
raw-data repository, written from a worktree of it. Every script exits non-zero when its check fails.

**Machine.** This Mac, with at most 2 processes at `nice -n 10`. Arithmetic is python-flint (arb/acb) at a fixed
precision P, stated per run. Each run also records the python-flint and FLINT versions.

## G0: the complex singularities (before T1)

- **What it does.** Locates the nearest singularities of the centre series in z at D 250, 10³ and 4·10³. The series
  is form S's, from hp's stored states at those D, re-summed in arb. Radius by root test, angle and type by diagonal
  Padé [L/L] for L = 20, 30 and 40.
- **Records.** |z_s|, arg z_s, and whether the Padé poles at z_s are stable across L (a pole) or form a line of
  poles and zeros (a branch cut).
- **Decision, fixed now.**
  - A pole, or arg z_s outside (π/2, 5π/8]: φ₀ = 5π/8.
  - A branch point inside that range: φ₀ = (π/2 + arg z_s)/2.
  - A branch point within 0.05 rad of π/2: stop and report.
- **Control.** `--mutate=plant`: replaces the series with that of (1 − z/z_p)^{−1/2}, z_p = 3e^{1.7i}. It must report
  |z_p|, arg z_p and "branch" to 1%. If it does not, G0's numbers are not used.

## T1: free field, through the path code (D 10³ and 4·10³)

- **Planted truth.** With c = b = 1 the regular solution for harmonic λ = ijω is
  f = ₂F₁(λ/2, (λ+1)/2; (n+1)/2; z) (LARGE_D_BASICS §3.4). Its value Im f⁺(x₀) above the cut follows in closed form
  from Gauss's connection formula. That value is computed independently, with mpmath's `hyp2f1` at z₀ + i0, sharing no
  code with the path.
- **Runs.** n = 998 and 3998; j = 1, 3, 5, 7; ξ₁ = 0.2 and 0.3; P = 160 digits.
- **Pass, part 1.** The path's Im f⁺(x₀) equals the closed form to 10⁻⁴⁰ relative for all 16 runs.
- **Pass, part 2 (planted roots).** B(λ) = 0 at λ = −1, −2 and −3, where f is a polynomial. Newton in complex λ on
  the readout row starts from λ* + 0.05 − 0.04i. It reaches |λ − λ*| ≤ 10⁻⁶⁰ with its residual at least squaring per
  step, at both n.
- **Pass, part 3.** κ_J(3998)/κ_J(998) lies in [1/3, 3].
- **Controls (each must fire).**
  - `--mutate=inside`: reads Im f at the real point x₀′ = 0.9 instead. Im f is then 0 identically, so the row's
    λ-derivative is at the rounding level, below 10⁻¹⁰⁰. The script must report "no selection" and exit non-zero.
  - `--mutate=n`: runs the path with n + 1 and the closed form with n. The part-1 comparison must fail by more than
    10⁻³.

## T2: a manufactured solution of form S (M 8; D 10³ and 4·10³)

This uses the method of manufactured solutions[^r].

- **Planted truth.** Y* is entire, real on the real axis and regular at the centre:
  - p* and m* are the slow manifold's leading order with the square root replaced by e^{κz/(2n)}, on
    P*(θ) = 2.72 sin θ + 0.15 sin 3θ + 0.01 sin 5θ + 0.001 sin 7θ. They have the parity and centre exponents of form
    S's centre series. The exact formulas go into the sympy script, which is committed before T2 runs;
  - c* = c₀*(1 + κz/(2n)), with c₀* = 1/(1 + κ/(2n)) so that c*(θ, 1) = 1;
  - κ = 7.7, and Δ* = 1.645.
- **Source.** The form-S residual R* of Y* is formed symbolically with sympy, in a script separate from the path code.
  It is added to each equation.
- **Why it is a root.** Y* is then the regular solution of the forced system, and it is analytic at the light cone. So
  its continuation is real at x₀, and (P*, c₀*, Δ*) is a root of B2's rows.
- **Runs.** Newton from Δ* + 10⁻⁶ and P*, c₀* with relative noise 10⁻⁶. P is chosen by G1.
- **Pass, at both D.**
  - (i) |Δ − Δ*| ≤ 10⁻³⁰ and max|P − P*| ≤ 10⁻³⁰, with the residual at least squaring per step once below 10⁻⁸.
  - (ii) The same Δ to 10⁻³⁰ at P and P + 64 bits.
  - (iii) κ(4·10³)/κ(10³) in [1/3, 3], and cost(4·10³)/cost(10³) ≤ 1.4. These are the note's predictions. The stop
    rule's 1/10–10 and 2.0 decide stage 2.
- **Controls (each must fire).**
  - `--mutate=inside`: the selection rows are read at a real x₀′ < 1. σ_min of the Jacobian must fall below 10⁻⁴⁰
    relative, and Newton must not reach (i).
  - `--mutate=source`: drops the source from the c equation. |Δ − Δ*| must stay above 10⁻⁸.
  - `--mutate=ray`: runs leg 2 at φ₀ = π/4, where |E| grows past r = 1/cos φ₀. At D 4·10³, (ii) must fail by more than
    10⁻¹⁰. This shows the shadow returns once the path leaves the sector where |E| is monotone.

## G1 and G2: precision and basin, on T2's runs

- **G1.** Find the smallest P at which (ii) holds, in steps of 64 bits. It must be the same at D 10³ and 4·10³, and at
  most 85 digits (the note's prediction).
- **G2.** Start from Δ* + 10⁻³ through the ε continuation, with 4 steps from n = 4·10⁴ down. Each step must converge
  within 3 Newton iterations.

## T2 amendment (a): from inside the basin (t5's word on #1148, 2026-12-02, after the pilot)

The pilot at D 10³ failed: from Δ* + 10⁻⁶ the path did not converge (raw `I1148-mac/t2`, 6391111f).
- The rows respond linearly to Δ with gain 3.35·10¹⁴, mostly in harmonic 7. So plain Newton's basin is about
  δΔ ≲ 10⁻¹⁵.
- PLAN's T2 had left out the harmonic levels that the note gives for this basin.
- Amendment (a) runs T2 from inside the basin. It tests the residual and the Jacobian, and it measures the stop rule's
  quantities at the solution.
- The harmonic levels (b) follow only if (a) passes.

The changes:
- **Start.** Δ* + 10⁻²⁰, and P*, c₀* with relative noise 10⁻²⁰ (`t2_mms.py --start=1e-20`, seed 1148).
  - The pre-check ran one path at D 10³ without tangents (scratch `t2a_precheck.py`, raw `I1148-mac/t2a/precheck`).
  - At 10⁻¹⁷, the offsets alone give max|y − Y*| at x₀ of 1.08 for P, 0.13 for c₀ and 3.4·10⁻³ for Δ.
  - At 10⁻²⁰, all of them together give 2.9·10⁻³, which is inside the linear range.
- **Leg 2's start r_c.** With r_c = 0.7 at D 4·10³ and 282 bits, every profiled step hits the 40-iteration cap.
  - That holds for all five steps profiled, from z 0.7 to 2.8, at 59–123 s each against 5–13 s at D 10³
    (`t2a_pathcost.py`).
  - The stiff rate n/(2|z||1 − z|) there grows like n. A step's implicit solve, with Taylor order 22 and the step
    Jacobian taken by forward differences at 2^(−P/2), then needs more digits.
  - With r_c = 2.8 = 0.7·n/998, inside leg 1's disc, every step converges in 10–16 iterations. The path costs
    149 s CPU against 137 s at D 10³, with max|y − Y*| at x₀ 2.9·10⁻³¹ against 2.7·10⁻⁴⁴.
  - D 10³ runs with r_c = 0.7, which is 0.7·n/998 there. D 4·10³'s r_c is set by amendment 2.
- **Runs.** D 10³ and 4·10³ at 282 and 346 bits, M 8, ξ₁ 0.2, φ₀ 5π/8, with output to raw `I1148-mac/t2a`.
- **Pass.** (i) and (ii) as written, at both D, with (ii) comparing 282 and 346 bits. G1 comes after (b).
- **The stop rule's quantities**, at the solution and 282 bits:
  - κ(4·10³)/κ(10³) must lie in [1/10, 10], and cost(4·10³)/cost(10³) must be at most 2.0 (#1148's stop rule).
  - The cost is the CPU seconds of the last Newton step (`cost_cpu_s`), because other jobs share this Mac.
  - The wall time, the path's Taylor-series count and the note's 1/3–3 and 1.4 are reported beside it.
- **Gain.** Harmonic 7 of d Im u(x₀)/dΔ, the lanes' DFT of the Jacobian's Δ column at the solution.
  - Its ratio between 4·10³ and 10³ must be at most 10.
  - Forward differences check it to 10⁻³, and a miss is reported as a discrepancy.
  - At D 10³ the check is `diag/t2gain2.py`'s 1.33·10¹⁴.
  - At D 4·10³, `diag/t2gain3.py` did not finish in 40 min at r_c 0.7. `diag/t2gain4.py` redoes it at amendment 2's r_c.
- **Controls, as written, from the amended start.** `inside` and `source` at D 10³ and 282 bits; `ray` at D 4·10³, at
  282 and 346 bits, with D 4·10³'s r_c.
- **Verdict** (`t2a_verdict.py`):
  - PASS: the harmonic levels (b), then G1, G2 and T3 as approved.
  - STOP B2: κ or the cost breaks the stop rule, or the gain bar breaks. B2 stops there, without harmonic levels.
  - FAIL: (i), (ii) or a control fails. The work stops, and I report.

**Amendment 2 (t5's word on #1148, 2026-12-02): leg 2 starts at r_c = 0.7·n/998.**
- This fixes leg 2's start in ξ² = z/n, the note's D-independent frame (R = nξ₁²). It is the design, not a loosened bar.
  It replaces the note's r_c ≈ 0.7.
- `t2_mms.py` uses it by default: 0.7 at D 10³ and 2.804 at D 4·10³.
- The fixed-r_c variant (r_c = 0.7 at every D) **fails** at D 4·10³ and 282 bits. Every profiled step of leg 2 hits the
  Newton cap. Those five steps alone took 437 s of CPU, against 137 s for the whole path at D 10³. One whole path at
  D 4·10³ (`diag/t2gain3.py`) did not finish in 40 min, against 2.5–4 min at D 10³, so the cost is 10× or more (raw
  `I1148-mac/t2a/precheck` and `t2/diag`).
- **Leg 1's tail** at r_c, the largest of its last five terms, is reported for every run against the bar 2^−(P−40).
  That bar is Newton's own stopping level.
  - On real data, hp's records give the following (G0's dumps, scratch `leg1_tail.py`):
    - At D 4·10³ and |z| 2.8, the terms fall by a factor 0.249 per power of z. The fitted tail reaches 10⁻³⁰ at
      K₀ ≈ 72 and 10⁻⁷³ at K₀ ≈ 215.
    - At D 10³ and |z| 0.7, the factor is 0.225, with K₀ ≈ 73 and 206.
  - So K₀ is fixed in D, at about 215 for 282 bits, where the note had it falling.
  - The radius these give in z is about 11 at D 4·10³, against G0's 8.96 from the Padé poles.
- The D 4·10³ forward-difference check of the gain is redone at this r_c (`diag/t2gain4.py`).

t5's earlier amendments (#1148, comment 7350975753) still hold:
- T3 adds D 10⁴ at M 8.
- At D 250 and 10³, Δ₈ is also compared with Track C's series.
- Every number goes into `trackb2.csv` in the raw folder.

## T2 amendment 3: the stop rule's quantities at X*, without Newton (t5's word on #1148, 2026-12-02)

(a) failed at D 10³ (#1148, comment 7356401205; raw `I1148-mac/t2a`, 66793d25).
- Its start, 10⁻²⁰ off, lies outside Newton's basin, which is about 10⁻³⁹.
- The pre-check had measured the response at x₀, not the basin.
- t5 chose to measure at the manufactured solution X* first. The harmonic levels (b) follow only if the stop rule holds.

The plan:
- **Code.** `t2_atstar.py` measures, and `t2x_verdict.py` judges. Output goes to raw `I1148-mac/t2x`.
  - `t2_core.py` now holds T2's rows, Jacobian and κ for both `t2_mms.py` and `t2_atstar.py`.
  - At (a)'s start it reproduces the stored tangent rows to their 40 digits (3.6·10⁻⁴⁰).
- **Runs.** D 10³ and 4·10³ at 282 bits, M 8, ξ₁ 0.2, φ₀ 5π/8, r_c = 0.7·n/998.
  - The two run at the same time, so they share the machine's load.
- **Quantities at X*:**
  - κ, as defined before T2 ran, and κ_raw.
  - The CPU seconds of one residual plus Jacobian.
  - Harmonic 7 of d Im u(x₀)/dΔ.
  - The basin estimate σ_min(J*)/c. Here c = 2|q|/|d|², and q = F(X* + d) − F* − J*d is the quadratic term at
    `t2_mms.py`'s start offsets (seed 1148, s = 10⁻²⁰).
  - The basin is reported against BEYOND_LIGHT_CONE §7's e^(−7πω) = 3.3·10⁻³⁷.
- **Checks.** Each must pass, or the verdict is FAIL.
  - max|F*| ≤ 10⁻²⁰ at both D. This is the path's own error at the planted root; 10⁻³⁰ is reported beside it.
  - The Δ column matches a whole path's forward difference (h = 10⁻²⁴ relative) to 10⁻³.
  - q(2s)/q(s) lies in [3.6, 4.4], so q is the quadratic term.
  - **Planted.** The map is F(d) = Ad + Q(d, d), where A has the singular values of J at (a)'s start, for 3 maps
    (seeds 7, 8, 9). Along each of 10 directions, the estimate must be within 10× of Newton's ball radius.
    - The ball radius is the smallest of the directions' basins.
    - The pilot, run before this amendment, gave estimate/ball 0.29–0.77.
    - Newton's basin along one direction varied over 5 decades there, while the estimate moved by less than 2×.
- **Stop B2** if any of these bars breaks:
  - κ(4·10³)/κ(10³) in [1/10, 10]. The note predicts [1/3, 3].
  - The CPU cost ratio is at most 2.0. The note predicts 1.4.
  - The harmonic-7 gain ratio is in [1/10, 10].
  - The basin ratio is in [1/10, 10].
- **Controls.** Each must fire, or the verdict is FAIL.
  - `inside` at D 10³ (x₀′ = 0.9): σ_min/σ_max < 10⁻⁴⁰. Its gain-7 ratio and its basin ratio to D 10³ must each
    leave [1/10, 10].
  - r_c fixed at 0.7 at D 4·10³ (`--only=cost`), under a CPU cap of 2.5·cost(10³) + 60 s. Its cost ratio must exceed
    2, or the cap must kill it. Amendment 2 found this variant 10× slower or more.
  - Planted `curv`: the map has 10⁴ × the Q that the estimate sees. Every estimate must leave [1/10, 10]. In the
    pilot it gave 3.2·10³–4.6·10³.
  - In each main run, the Δ column times 1.01 must miss by more than 10⁻³. q without the J*d term must leave
    [3.6, 4.4].
- **Reported, not a control:** x₀ fixed in x at D 4·10³ (ξ₁ = 0.09995, which is D 10³'s x₀), with its ratios to D 10³.
  - It shows how much the ξ frame matters.
  - Its outcome is not known in advance, so it cannot serve as a control.
- `diag/t2gain4.py` is dropped. The in-run forward-difference check of the Δ column at D 4·10³ replaces it.
- **Numbers.**
  - `trackb2.csv` gets one row per run, with test T2x. At X*, both Δ columns hold Δ*, and diff holds max|F*|.
  - `trackb2_xstar.csv` holds every quantity.
- **Verdict:**
  - PASS: implement the harmonic levels (b), then rerun T2 from the planned start Δ* + 10⁻⁶.
  - STOP B2: B2 stops at the bar that broke.
  - FAIL: the work stops, and I report.

**Amendment 3's result** (#1148, comment 7358936196; raw `I1148-mac/t2x`, dbb43e18). Every stop bar holds from D 10³
to 4·10³:

| κ | CPU cost | harmonic-7 gain | basin |
|---|---|---|---|
| 0.68 | 1.09 | 0.34 | 2.16 |

The checks pass, and the other controls fire. The verdict is FAIL on `inside` alone, and that run is **invalid**:
- Its path to x₀′ = 0.9 did not converge. A step's Newton residual was left at 3.5·10¹⁴.
- Its arc ends near z = 1, where h·rate ≈ 740. There the HO step loses about 63 digits and its forward-difference
  Jacobian 42 more, against the 85 digits of 282 bits.
- It is recorded as invalid, not as a pass or a fail (`trackb2.csv`, `t2x_verdict.py`).

**Amendment 4 (t5's word on #1148, 2026-12-02): `inside` is read from leg 1's centre series.**
- `--mutate=inside_series` reads the rows at x₀′ = 0.9 from leg 1's centre series, with no path.
- The rows' Jacobian there comes from the centre series' forward differences (`C_t`), as at the gauge rows.
- The read is valid when the series' tail at x₀′, the largest of its last five terms, is below 2^−(P−40). A read
  above that bar is invalid, not a pass.
- The pass and fail rule does not change. σ_min/σ_max < 10⁻⁴⁰, and the gain-7 ratio and the basin ratio to D 10³
  must each leave [1/10, 10].
- Run: D 10³, 282 bits (`t2_atstar.py --D=1000 --mutate=inside_series`), then `t2x_verdict.py`, which judges
  amendment 3 again with this control.
- If it fires, the harmonic levels (b) follow, and T2 is rerun from the planned start Δ* + 10⁻⁶. Their amendment is
  posted before they run. Otherwise the work stops, and I report.

**Amendment 4's result** (#1148, comment 7359026166; raw 19019637). `inside_series` fired: σ_min/σ_max 1.4·10⁻⁶⁶, a
gain-7 ratio of 0 and a basin ratio of 1.5·10⁻²⁴, with the series' tail at x₀′ 1.4·10⁻¹³³. (2) PASS.

**Stage 2 stops at T2 (t5's word on #1148, 2026-12-02).** The harmonic levels' design data (`t2b_probe.py`,
`t2b_synth.py`; #1148, comment 7359612010) put each level's own basin at 10⁻¹⁵ to 10⁻¹⁸ at ξ 0.2. A nested solve
(`t2_levels.py`) cost 43–260 evaluations on a synthetic map without widening its basin. No T2 run from the planned start
was made, and G1, G2 and T3 did not run. The verdict is notes/LARGE_D_TRACKB2.md §6.

## T3: real data (only after T1, T2, G1 and G2 pass, and after t5's word)

- **Runs.** hp's records at D 250, 10³ and 4·10³ (hp/data/delta_all.csv, and the #1098 ladder records), at M 6, 8 and
  10.
- **Starts.** The D = ∞ inner solution continued in ε, and hp's record cut to M. Both are reported.
- **Reports.** κ, raw κ and cost per Newton step against D at fixed M; Δ_M against the record; the precision P.
- **Bars.** The note's §3 table. The stop rule of #1148 applies to κ and to the cost.
- **Control.** `--mutate=inside` again, now on real data: no root.

**Order and time.** G0 1 h, T1 1 h, T2 3 h, G1 and G2 1 h, T3 4 h, on this Mac.

[^r]: P. J. Roache, *Code verification by the method of manufactured solutions*, J. Fluids Eng. 124 (2002) 4–10,
    doi:10.1115/1.1436090 (journal and pages checked; the year comes from the volume and not from the publisher's
    page).
