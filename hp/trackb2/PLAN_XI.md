# B2 across readout radii: does the solution move with ξ₁, and does a solve at ξ₁ 0.10 polish at 0.2? (#1154)

These are t5's next two steps after the gates (notes/LARGE_D_TRACKB2.md §7). Their terms were posted before either ran.
- **(1) Desk check:** whether B2's M 8 solution moves with ξ₁ between 0.10 and 0.2.
- **(2) Planted T2 at ξ₁ 0.10:** a nested solve from a start 4·10⁻⁵ off, then a polish at ξ₁ 0.2. It runs on mm5,
  capped at 20 h of one slot.

## (1) Does the solution move with ξ₁?

**The argument.** Each selection row is Im u⁺(x₀, θᵢ): the solution continued through Im z > 0 to x₀ = ξ₁√n.
- The equations have real coefficients, and the centre data is real. So the continuation through Im z < 0 is the
  conjugate u⁻ = ū⁺, and Im u⁺(x₀) = (u⁺ − u⁻)/2i is the jump across the light cone at x₀.
- At z = 1, each lane has one singular branch, (1 − z)^σ_R (§2). The jump is therefore set by M amplitudes Jᵢ, and the
  rows are F(x₀) = A(x₀)·J + O(J²).
- If A(x₀) is invertible, F(x₀) = 0 holds exactly when J = 0, at every x₀. The gauge and phase rows do not depend on x₀
  (they are read at x = 1 and at the centre). So the solution would not move with ξ₁.
- **What the argument assumes:**
  - one singular branch per lane, so that J has M components;
  - real centre data;
  - A(x₀) invertible at both radii.

**The numerical check (`xi_move.py`)** is first order, at T2's X* (D 10³, M 8, 282 bits).
- Scaling T2's source R* by 1 + η moves the planted solution by v(ξ₁) = dX/dη = −J(ξ₁)⁻¹ g(ξ₁), with
  g = ∂F/∂η.
  - g is a difference quotient at η = δ = 10⁻³⁰, and J is the tangent Jacobian (`Problem.evaluate`).
  - If the argument holds, v is the same at every radius. If the rows at different radii select different
    solutions, v moves.
- **Radii:** ξ₁ 0.10, 0.15 and 0.2.
- **Comparison:** each group G (P₁, P₃, P₅, P₇ in harmonic coordinates; c₀; Δ) gives
  d_G(ξ₁) = |v_G(ξ₁) − v_G(0.10)| / |v_G(0.10)|.
- **Validity:** at each radius, the selection and gauge parts of F(2δ) − F(0) must be 2.0 ± 0.1 times those of
  F(δ) − F(0). Both must stand at least 10¹⁰ above max|F*|.
- **Verdict:**
  - **does not move** (at first order) when every d_G ≤ 10⁻¹⁰;
  - **moves** when some d_G ≥ 10⁻³;
  - **inconclusive** between the two.
  - The noise floor is about κ_raw·10⁻⁴² (the Jacobian's forward-difference part at relative step 2^−141), at most
    10⁻¹⁵ here.
- **Control, must fire:** mixed radii, −J(0.10)⁻¹ g(0.2) against v(0.10). It must give some d_G ≥ 10⁻³.
- **Reported:** the v from δ against the v from 2δ at each radius, as a noise estimate.
- **Scope.** This is first order in η, around T2's X*. It tests the argument's structure, through the same Jacobian as
  B2's real rows (the source is independent of X). It does not test the real problem's solution itself, which is
  η = −1 away.

## (2) Planted T2 at ξ₁ 0.10, then a polish at 0.2 (`t2_xi.py`, on mm5)

- **Stage A:** the nested levels of `t2_levels.py` (4 levels) at ξ₁ 0.10.
  - The start is `Problem.start("4e-5")`, seed 1148: relative noise 4·10⁻⁵ on P and c₀, and Δ* + 4·10⁻⁵. That is the
    size of the Taylor start's error at D 10³, 3.8·10⁻⁵.
  - Its cap is 18 h of CPU.
- **Stage B:** plain Newton (one level) at ξ₁ 0.2, from stage A's final X. Its cap is 10 evaluations and 2 h of CPU.

**Pass:**
- **A:** within its cap, |Δ − Δ*| ≤ 10⁻³⁰ and max|P − P*| ≤ 10⁻³⁰ (T2's (i)). Its cost (evaluations, CPU) and its floor
  (final |X − X*| by group, max|G| and each level's first floor) are reported.
- **B:** |Δ − Δ*| ≤ 10⁻⁴⁵ and max|P − P*| ≤ 10⁻⁴⁵ within its cap, and no step raises |Δ − Δ*| above its start value.

**Predictions** (written before the run):
- A's floor in X: between F*/σ_min = 1.6·10⁻⁷⁹/3.6·10⁻²⁷ ≈ 4·10⁻⁵³ and the outer stop
  2^−242/3.6·10⁻²⁷ ≈ 4·10⁻⁴⁷.
- B converges in at most 4 evaluations, since that floor lies inside ξ₁ 0.2's plain basin, 9·10⁻⁴⁰.

**Controls, must fail:**
- **C1:** the nested levels at ξ₁ 0.2 from the same 4·10⁻⁵ start, capped at 40 evaluations, must not reach T2's (i).
  Its level basins are 10⁻¹⁵ to 10⁻¹⁸. It runs beside A, as the second process.
- **C2:** stage B's polish from A's X plus relative noise 10⁻²⁰ (seed 1154) must not reach 10⁻⁴⁵ within 10
  evaluations. #1148's amendment (a) start, 10⁻²⁰ off, failed at ξ₁ 0.2.

**Runs.** A pilot comes first: stage A with 2 evaluations (`--pilot --maxeval=2`). It stops the work if the start's
path does not converge (`unconverged` not null). The runs are on mm5 (macmini-m5-pro), at most 2 processes, at nice
10, never touching the far point. The output goes to
mm5's raw clone, `I1154-mm5/`, and is relayed to the raw-data repository from this Mac.

**Scope.** T2's X* solves the rows at every radius by construction. So (2) tests the solve's mechanics (cost, floor,
polish), not whether the real solution moves. That question is (1)'s.

## Amendment 1 to (1) (2026-12-03, before any of its runs; reason: step 0's stage B)

**What step 0 found** (PLAN_STORED.md; `path_diag.py --locate=40`): the real solution, at the stored starts, has a
singularity near the ray at ξ ≈ 0.179·e^(0.93i) at D 4·10³ and ξ ≈ 0.179·e^(0.94i) at D 10³. That is x ≈ 6.78 + 9.09i
and 3.33 + 4.57i, 0.05 rad below the ray (arg x = 5π/16 = 0.98). Its place is fixed in ξ. The path to ξ₁ 0.2 fails at
the step that passes it, at both D. The path to ξ₁ 0.10 stays within |ξ| 0.10 and meets nothing.

**What it means for the argument.** The argument compares the rows read through two paths: the path to ξ₁ 0.10 and
the path to 0.2, which goes further along the ray and comes down an arc at |ξ| 0.2. The singularity lies inside the
loop that the two paths make with the real axis.
- If it is a pole, or the solution is single-valued around it, u⁺ at 0.2 is the continuation of u⁺ at 0.10 along the
  real axis. The argument stands.
- If it is a branch point, u⁺ at 0.2 is read on another branch. Then the rows at 0.2 need not vanish where those at
  0.10 do, and the solution can move with ξ₁. This is G0 of notes/LARGE_D_TRACKB2.md §5.
- So the argument gains a fourth assumption: **no branch point between the path and the real axis.**

**The check** (`loop_mono.py`): the solution is carried once around a circle by the path's own steps (with path_tp's
starts), and m = max|y(after) − y(before)|/max|y(before)| is read.
- **Planted, first:** T1's free model, n 3, λ 0.3, whose exponent at x = 1 is n/2 − λ = 1.2.
  - **Must fire:** the loop about x = 1 through x = ½ gives m ≥ 10⁻³.
  - **Must stay clean:** the loop about ½ + 3i/5 through ½ + i/10, which encloses no singular point, gives m ≤ 10⁻³⁰.
- **Real**, at D 10³ and 4·10³ from the stored starts:
  - x_a is the ray's first point past |x| 4.4 (D 10³) and 8.9 (D 4·10³).
  - Loop 1 goes about the located point s; loop 2 about x_a + (x_a − s). Both have radius |x_a − s| and 48 chords.
  - **Branch point** when loop 1's m ≥ 10⁻²⁰; **no monodromy** (a pole or a regular point) when m ≤ 10⁻³⁰;
    inconclusive between.
  - Each verdict counts only if loop 2's m ≤ 10⁻³⁰ and neither loop leaves a step unconverged.
- **Consequence for (1):** with a branch point, (1)'s verdict at ξ₁ 0.2 on the real rows is **moves (the rows at 0.2
  read another branch)**, whatever `xi_move.py` gives at X*, whose manufactured solution is entire. With no monodromy,
  (1) rests on `xi_move.py` as registered.

## Amendment 2 to (1) (2026-12-03, before any real loop counted)

**Reason.** The first real loop at D 10³ (x_a at |x| 4.48, radius 1.20) met a second singular point near
x ≈ 3.9 + 3.5i, 1.26 from s. On the circle's lower side max|y| rose from 1.05 to 6.5 in two steps, and a step stayed
unconverged (raw `loop_D1000_r120_steps.log`). A loop must enclose s alone.

**Change.** x_a is the ray's first point past |x| 5.1 at D 10³ and past 10.2 at D 4·10³. Those are the points next to
s, at 0.556 and 1.18 from it, so the loops' radii are half the separation, and less. Everything else in amendment 1
stands, including the bars.

## Amendment 3 to (1) (2026-12-03, before any real loop counted)

**Reason.** The loop of radius 0.556 at D 10³ met a singular point on its circle, near x ≈ 3.68 + 4.14i. y became
infinite there at step 13 (raw `loop_D1000.log`). With the point near 3.9 + 3.5i, the singular points form a chain
from s toward the real axis, about 0.55 apart. The same run's loop enclosing nothing came back to m = 2.8·10⁻⁵⁰.

**Change.** From amendment 2's ray point, x_a walks straight toward s, cutting the distance by 0.7 per step, until it
is 0.15 from s at D 10³ and 0.30 at D 4·10³ (`--rho`). The two values are the same in ξ, 0.0047. From each point on
the way, s is located again (`domb_sykes`, order 40), and the walk aims at the new estimate. The loops have radius
ρ, about a quarter of the chain's spacing. The bars are unchanged.

## Amendment 4 to (1) (2026-12-03, before any real loop counted)

**Reason.** The full loop of radius 0.15 at D 10³ (amendment 3) went 262° around s, then met a singular point at
x ≈ 3.25 + 4.73i, where max|y| reached 1.1·10³⁴ (raw `loop_D1000_r015_full.log`). Past 180° a loop about a branch
point is on another sheet, so that point may exist only there. A full loop cannot tell. On the way, the Domb–Sykes
exponent settled at α ≈ 0.56 (a simple pole has 1), and one step hit Newton's 40-iteration cap at 2.4·10⁻⁷² of its
scale.

**Change** (`loop_mono.py --half=1`): the solution goes half way around counterclockwise and half way clockwise, from
x_a to the antipode 2s − x_a, and m compares the two ends. Together the halves enclose s. Neither half passes beyond
180°, so neither leaves the principal sheet before it ends. Each circle has 96 chords in place of 48, so the steps
near s are half as long.
- The planted free-model pair (about x = 1, and about ½ + 3i/5) runs again the same way, and must fire and stay clean.
- **The bars are unchanged.** A step left unconverged at any level still makes a verdict inconclusive.
- If the clockwise half also meets a singular point, that point is on the principal sheet within ρ of s. The verdict
  is then inconclusive, and I report it without trying another radius.

## Amendment 5 (2026-12-03, t5's decision after (1); terms posted before any of its runs)

**t5's decision.** The readout stays at ξ₁ ≤ 0.10. There is no polish at ξ₁ 0.2, since on this path 0.2 reads another
branch. (2) is replaced by (b) below. Next: (a) locate the branch point s decisively at D 4·10³, and at D 2·10³,
because its place in ξ against D decides whether a fixed ξ₁ = 0.10 stays on the right sheet as D grows; (b) the
nested solve at ξ₁ 0.10 from the ladder starts at D 10³ and 4·10³.

### (a) Where s is, against D

**Planted check of the locator first** (`loc_check.py`, on this Mac, seconds). `loop_mono.domb_sykes` is run on T1's
free model (n 3, λ 0.3) from x 0.85, 0.15 from its branch point at x = 1, at order 40.
- **Pass:** |s − 1| ≤ 10⁻³, and α within 0.05 of the exponent of the field it reads (−(n/2 − λ − 1) = −0.2 for p,
  −(n/2 − λ) = −1.2 for m; α = −g for a term (s − x)^g).
- **Control, must fail:** the model with λ 0.8 judged against λ 0.3's exponents (`--lam=0.8 --truth_lam=0.3`).

**Runs** (`loop_mono.py --half=1 --nseg=96`, mm5), with the loops' radius halved in ξ against amendment 3's, to
0.0024. Amendment 3's radius, 0.0047, met a singular point on another sheet at both D: at 262° at D 10³, and at the
clockwise arrival at D 4·10³.
- **D 4·10³:** the stored start, `--ra=10.2 --s=6.7939,9.1014 --rho=0.15`.
- **D 2·10³:** the ladder state `I1098-mac-a/ladder_records/D2000/release_ls_h25_D2000.0000.npz` through
  `stored_start.py` (Δ equals its record's to 1.2·10⁻⁴⁰; p₁'s harmonics ≥ 9 are 1.2·10⁻⁵ of the fundamental),
  `--ra=7.2 --s=4.752,6.466 --rho=0.107`. The guess is the mean of s's ξ at D 10³ and 4·10³.
- **If a loop is inconclusive,** the same run once more at half the radius (0.0012 in ξ: `--rho=0.075` and `0.054`).
  If that is inconclusive too, it is reported as such, with no third radius.

**Verdicts, per D:**
- **Monodromy:** amendment 1's bars, unchanged. A branch point when m ≥ 10⁻²⁰ about s; none when m ≤ 10⁻³⁰. Each
  counts only when the loop about no singular point gives m ≤ 10⁻³⁰ and no step is left unconverged.
- **Location:** decisive when the last two Domb–Sykes estimates of the approach agree to 10⁻⁵ in ξ (ξ = x/√(D − 2)) and
  the monodromy verdict is conclusive.

**Readings, not verdicts:**
- |ξ_s| and arg ξ_s at D 10³ (amendment 4's run), 2·10³ and 4·10³, and the change of |ξ_s| per doubling of D. If
  that change is below 10⁻³ in size, a linear extrapolation in log D keeps |ξ_s| above 0.15 up to D 10⁵.
- The nearest singular distance along the path to ξ₁ 0.10 (`path_diag.py --xi1=0.10 --tp=1 --locate=40`, at the
  three D): the smallest radius of convergence from the coefficients' decay, in ξ, and where it is. The singular
  points between s and the real axis (§8 of the notes) are what could come near the readout, so this is reported
  beside s.

### (b) The nested solve at ξ₁ 0.10 from the ladder starts

`b2_newton.py --levels=4` on B2's real rows (no source), at ξ₁ 0.10, from step 0's stored starts at D 10³ and 4·10³.
The levels are t2_levels.py's: harmonic 1 with the gauge rows and Δ outermost, then harmonics 3, 5, 7. Every path
step starts from the Taylor series (path_tp.py).
- **Cap:** 300 evaluations and 8 h of CPU per D.
- **Stop check:** the first evaluation must give step 0's start max|G| (2.518185·10⁻⁸ and 1.372088·10⁻⁸) to 10⁻¹²
  relative. Otherwise the run stops and the cause is found.
- **Converges** when the final max|G| is at most 10⁻²⁰ of the start's (step 0's bar, which failed on these rows with
  plain Newton). Whether it reaches the outer tolerance 2^−242 is reported.
- **Cost** (evaluations, CPU) and **floor** (the final max|G|, each inner level's floor and the stop) are reported.
- **Δ check** (independent: the two formulations share only the equations). It **agrees** when
  |Δ_8/Δ_ladder − 1| ≤ 2·10⁻⁴, and is reported against the predicted band 10⁻⁶ to 2·10⁻⁴ with its sign.
- **Control, must fire:** Δ_8 at D 10³ against D 4·10³'s ladder Δ must differ by more than 2·10⁻⁴ (4.9·10⁻³ at
  step 0). `b2_newton.py --judge=DIR --nested` is the verdict.
- **Predictions:** 43–260 evaluations (the synthetic map's nested solves, §6 of the notes), so 1–4 h of CPU at 50–60 s
  each. |Δ_8/Δ_ladder − 1| near 2·10⁻⁵, the value after step 0's first full step.

**Runs.** mm5, at most 2 processes, at nice 10, never touching the far point. (a) runs in one slot, one D after the
other, then the path readings. (b) at D 10³ starts at once in the other slot, and (b) at D 4·10³ follows (a) in the
first.

## Amendment 6 (2026-12-03, t5's decision after (b); terms posted before any of its runs)

**t5's decision.** (b)'s Δ₈ sits −6.4·10⁻⁵ from the ladder's Δ at both D. (c) asks whether that offset is M 8's
truncation, shared by both formulations, or a difference between them. The linear outer tail is left for later.

### (c) hp's form S at M 8 on the ladder's layout

**Formulation.** The ladder's is form S (`hp/form_s.py`; its records say `"form": "S"`), and B2's rows are form S's
equations. hp compiled form S for M 32, 48 and 64 only. With t5's leave, 6415a52e adds M 8 (Ctx<1>) to
`hp/src/python.rs`'s `fs_sizes` and its error text, and nothing else.

**Bit check, before (c).** `fs_bits.py`: form S's residual of one stored M 32 state
(`I1088-dh610/rls1000h13q/release_ls_h13_D1000.0000.npz`, D 10³, Moebius a 8, kfreeze 13) on its own system, in
double-, quad- and octo-double, on one thread. It is computed with the build of aefece8b (main's hp) and with that of
6415a52e, both on mm5 by the same recipe (release-dev, `-C target-cpu=native`, `--locked`).
- **Pass:** every precision's residual is equal bit for bit (sha256 of the bytes).
- **Control, must fire:** Δ moved one ulp changes every precision's hash in both builds.
- A failure stops (c).

**The run.** `hp8_delta.py run` at D 10³ and 4·10³, on the ladder records' states
(`I1098-mac-a/ladder_records/D<D>/release_ls_h31_D1000.0000.npz`, `release_ls_h23_D4000.0000.npz`):
- **S0, the stop check:** the stored M 48 state's double-double residual on the ladder's own system (nodes, Taylor
  steps, kt 36, kc, ks, kfreeze and Moebius horizon of its meta) is at most 10⁻²⁰. Control, must fire: the same with
  form_s.rs's flux mutation exceeds 10⁻¹².
- **Start:** the state truncated to M 8. Each field's trigonometric interpolant is taken from all eight parts at 50
  digits, with harmonics up to 8 kept, and sampled on θ_j = πj/8. Planted check: `hp8_delta.py planted` (to 4.9·10⁻³³;
  control `--mutate=kmax` fails at 1.0·10⁻⁵).
- **The M 8 system:** the ladder's nodes, Taylor steps, kt, kc, ks and Moebius a, with no freeze: every harmonic up to
  7 is free. The ladder's kfreeze (31, 23) is above M 8's top harmonic, so it means no freeze.
- **Solve:** Newton in double-double (form_s.newton_dd's step and halving). A step that cuts max|F| by less than 10× ends
  the run at its floor. Cap: 12 steps and 2 h of wall time per D.
- **Δ₈^hp** is the solution's Δ, read the ladder's way (the state's last entry, all parts). Its error estimates are the
  Δ part of one more Newton step (est), and the Δ parts of one step on the system with the centre series to kc + 20,
  the horizon series to ks + 200 and every Taylor step halved, less est. The solve counts only when it ends at its
  floor and every estimate is at most 10⁻¹² of Δ.

**Verdict** (`hp8_delta.py judge`, criteria from t5):
- |Δ₈^B2/Δ₈^hp − 1| ≤ 10⁻⁸ at both D: the −6.4·10⁻⁵ offset is M 8's truncation, shared by both formulations.
- ≥ 10⁻⁶ at either D: the formulations differ at M 8, and the offset is not truncation alone.
- In between: undecided.
- **Control, must fire:** Δ₈^hp at D 10³ against Δ₈^B2 at D 4·10³ differ by more than 10⁻³.
- **Then, only if truncation:** Δ₈^hp/Δ_ladder − 1 at both D, against B2's −6.420·10⁻⁵ and −6.374·10⁻⁵.

**Predictions.**
- S0 at most 10⁻²⁴, and the control near 10⁻³ or more.
- The truncation drops at most about 10⁻⁵ of a field (p₁'s harmonics ≥ 9 were 1.2·10⁻⁵ of the fundamental at D 2·10³,
  amendment 5 (a)). So the start's max|F| is 10⁻⁸ to 10⁻⁴. Newton converges quadratically in 3–6 steps to a
  double-double floor of 10⁻³⁰ to 10⁻²⁶.
- **The distance:** if the offset is truncation, Δ moves by Δ_ladder × 6.4·10⁻⁵, about 1.06·10⁻⁴ downward.
- Both are the same truncated equations, solved to far below 10⁻⁸ (B2 to 10⁻⁷⁴; hp's est and discretization are below
  10⁻²⁰, from the ladder's own bounds at M 48). So |Δ₈^B2/Δ₈^hp − 1| ≤ 10⁻¹⁸ at both D, which means truncation.
- **Cost:** each build takes 10–30 min; each D then takes under 10 min at D 10³ and under 40 min at D 4·10³, on one
  thread per D.

**Runs.** mm5 at nice 10, two processes at most, one per D, each on one thread. The bit check runs first. The far
point is never touched.
