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
