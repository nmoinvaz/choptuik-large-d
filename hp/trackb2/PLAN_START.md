# B2's start: two gates before an ε continuation (#1154)

Follow-up of #1148 (notes/LARGE_D_TRACKB2.md §6). B2's conditioning and cost stay flat from D 10³ to 4·10³ at M 8. But
each harmonic level's own Newton basin at ξ 0.2 is 10⁻¹⁵ to 10⁻¹⁸, and plain Newton's is about 10⁻³⁹
(`trackb2_levels.csv`, `trackb2_xstar.csv`).

The question: can a continuation in ε = 1/n from D = ∞ keep its predictor error below those basins, at a cost that does
not grow with D? Two gates come first, posted with their criteria before they run. The work then stops for t5's review.

Raw output goes to `I1154-mac/` of the raw-data repository.

## Gate 1 (desk): the ε predictor's error against the basins

**Inputs, all stored.** These were read before the criteria below were written:
- **B2's M 8 at D = ∞** is the inner problem at M 7 (harmonics 1–7). Its solution is ω/ω∞ = 1.000022 ± 2·10⁻⁵, the
  scatter of repeated solves (notes/INNER_STOKES.md; proof/B_tail_M7.md). This is the start error ε₀ of Δ, relative.
- **The 1/n derivatives** are stored only at M ≤ 5. They are Δ₁ = 10.402 at M 5 (fit 10.3753; notes/FIRST_ORDER.md)
  and Δ₂ = −50.06 ± 0.18 at M 5 (fit −49.1685; notes/SECOND_ORDER.md). At M 7 the code exists but the values do not.
- **The higher ε coefficients' growth** comes from the ladder records of hp/data/delta_all.csv: kind `direct`,
  D ≥ 400, err ≤ 10⁻²⁴, at M 32 and 48. Δ(ε) is fitted as Σ_{k≤K} a_k ε^k, with K the smallest order whose largest
  residual is within 10× the points' err. The full-M coefficients stand in for M 8's, which share the analytic
  structure. That is an assumption, and it is named in the result.

**Computation** (`gate1_eps.py`):
- **The ladder fit.** Weighted least squares in ε at 80 digits, weights 1/err. K is the smallest order whose residuals
  are all within 10× their points' err, at most N − 2 for N points. If no K meets that, K = N − 2, and the result is
  marked unreliable.
  - The coefficients are made relative, a_k/a₀. The fitted a₁ and a₂ are printed beside the stored Δ₁/Δ∞ and Δ₂/Δ∞, as a
    consistency check only, since the stored fits used overlapping data.
  - **The growth** is a geometric envelope |a_k| ≤ c R^−k. R comes from the least-squares line of ln|a_k| over
    k = 1 … K − 1, leaving out a_K, which absorbs the truncation (all k ≤ K when K < 3). Then c = max_k |a_k| R^k over
    k = 1 … K, so the envelope bounds every fitted coefficient. Every a_k with k ≥ 3 is taken from the envelope.
- **The Taylor predictor from D = ∞**, with the stored orders, has error at ε of
  E_T(ε) = ε₀ + |δΔ₁| ε + |δΔ₂| ε² + |a₃| ε³, all relative to Δ∞.
  - The δ terms are the stored coefficients' errors at M 8. Their size is the M 5 → fit difference, since nothing is
    stored at M 7.
- **A schedule** has three parameters (ε_s, r, p).
  - It starts with p + 1 seeds at ε_s r^−j, j = p … 0, each solved from the Taylor predictor with error E_T.
  - Each later step goes from ε to min(r ε, 1/998). It is predicted by the order-p polynomial through the last p + 1
    solutions, which are exact to the Newton floor. Its error is the Newton remainder |a_{p+1}| ∏_i |ε_new − ε_i|.
  - It is searched over p = 0 … 12, 57 values of r spaced geometrically on [1.05, 4], and ε_s on a grid of quarter
    decades. The grid runs from the largest ε with E_T ≤ bar down 40 decades.
- **The bars**, relative in Δ, are read from the files.
  - The level bar is the smallest level basin of `trackb2_levels.csv` at D 10³ over 10. That is Δ's own basin,
    2.2·10⁻¹⁸, so the bar is 2.2·10⁻¹⁹. The D 4·10³ basins are 1.5× wider, so D 10³'s hold for every D.
  - The plain bar is the plain-Newton basin of `trackb2_xstar.csv` at D 10³, ξ 0.2, over 10: 9.1·10⁻⁴¹.
- **Evaluations per step**, from the step's predictor error. It takes 3 with tangents when the error is below the plain
  bar (Newton from inside its basin), and 150 when it is below only the level bar. 150 is the median of the synthetic
  nested solves (43–260). A step with an error above the level bar makes its schedule infeasible.
  - Each evaluation costs 275 s of CPU, the D 10³ cost. That the cost stays flat at D far above 4·10³ is an assumption,
    named in the result.

**Pass.** A feasible schedule exists. It needs at most 60 steps (seeds included) to reach D 10³, and at most 2 days of
CPU on one slot, which is 628 evaluations.

**Reported whatever the outcome:** the best schedule by CPU, the binding term, and the start that would pass. That
start is the largest ε₀ that passes with δ = 0, and the largest |δΔ₁| that passes with ε₀ = 0 and δΔ₂ = 0, both with
the real growth.

**Controls**, through the same code:
- **Schedule, must pass:** planted a_k = c R^−k with c = 1, R = 1, ε₀ = 0 and δ = 0.
- **Schedule, must fail:** the same with ε₀ = 2·10⁻⁵, as the stored M 7 start.
- **Error estimates:** along the passing control's best schedule, the estimates must match the planted series' actual
  errors within 10×, at every seed and step. The actual errors come from Lagrange interpolation of f(ε) = 1/(1 − ε),
  computed at 20 digits more than each error's size.
  - That check must fire when the actual errors come from a_k = 100^k against the R = 1 estimates.
- **Fit, planted truth:** ladder values planted from a_k = c R^−k at the fitted c and R. Each gets Gaussian noise of
  its point's err, seed 1154. The same fit must recover R within 2×, and its envelope must bound the planted
  a_{p+1} within 10× for p ≤ 12.
  - That check must fire when the values are planted with R/4 and compared against R.

## Gate 2 (probe): the level radii, on T2's planted path

**What it measures.** Each level's own Newton basin is σ_own/c_own, for an offset in that level's unknowns alone on its
own rows, as in `t2b_probe.py`. It is measured with the rows read at a smaller radius, as `hier.py`'s approach and
polish radii do.
- It runs at D 10³, 282 bits, at the manufactured solution X* of T2, with ξ₁ ∈ {0.10, 0.125, 0.15, 0.175}. The
  stored ξ₁ 0.2 completes the set.
- `t2b_probe.py --xi1` measures q at s = 10⁻²⁰ and 2·10⁻²⁰. A group's basin at a radius is valid only if
  q(2s)/q(s) ∈ [3.6, 4.4].
- A group that misses that at 10⁻²⁰ is remeasured once at s = 10⁻¹⁴. One that misses both has no valid basin there.
- **A level's rows are resolvable** at a radius when σ_own · basin · |X_group| ≥ 10¹⁰ max|F*|. The signal of a
  basin-sized offset must stand 10 decades above the path's own error at X*.

**Pass.** Every level (P₁, P₃, P₅, P₇, Δ) has some radius in the set where its basin is valid and resolvable and at
least B₂.
- B₂ is 10× the smallest start error that gate 1 finds reachable. If gate 1 fails, that is ε₀ = 2·10⁻⁵, so B₂ = 2·10⁻⁴.
- The radius per level and the basin curves are reported whatever the outcome.

**Controls:**
- **It must fail** with the stored ξ₁ 0.2 rows read by the same criteria (`I1148-mac/t2b/probe`). Their basins are
  10⁻¹⁵–10⁻¹⁸.
- In every run, q without the J*d term must leave [3.6, 4.4].

**Stop.** Both gates are posted on #1154, and the work stops for t5's review before any continuation runs.

## Amendment 1 (gate 1's error-estimate control, after its first run)

The first run (raw `I1154-mac/gate1/gate1_control_precision.log`) had the error-estimate check outside 10×, by
10^1.14 at ε 3·10⁻⁴. The reference was at fault, not the estimate. Lagrange extrapolation through 13 geometric nodes
at r 2.73 cancels about 10³⁴ (its basis sum Σ|L_j|), more than the 20–30 digits of margin.
- Its deviations alternated in sign over the last six steps (+0.55, −0.72, +0.93, +1.14, +0.53).
- The reference now adds log₁₀ Σ|L_j| digits. With that, the estimates match to 10^0.001, and the a_k = 100^k mutation
  still fires (10^26).
- The 10× bound is unchanged.
