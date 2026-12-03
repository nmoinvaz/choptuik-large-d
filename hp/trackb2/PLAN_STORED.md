# B2 started from the stored full solves (#1154, step 0, Nathan's idea via t5)

**Order.** This comes before PLAN_XI.md's (1) and (2). Its stage B also reads (1)'s question on the real rows. (2), the
planted nested T2, runs only if it is still needed after this.

**The start** (`stored_start.py`, run at the desk before these terms):
- **Source:** #1098's ladder states at D 10³ and 4·10³ (raw `I1098-mac-a/ladder_records/`, files
  `D1000/release_ls_h31_D1000.0000.npz` and `D4000/release_ls_h23_D4000.0000.npz`, M 48, form S). Each state's Δ equals
  its record's to 2.6·10⁻⁴⁰ and 3.8·10⁻⁴⁰; err_sum is 4.7·10⁻²⁶ and 6.4·10⁻²⁶.
- **Resampling:** p₁ and c₀ are resampled to B2's 8 lanes by trigonometric interpolation. The time origin is shifted
  by φ₀ = −π/2 (hp's fundamental is cos θ, B2's phase row asks for sin θ). P = n^½ p₁, and Δ is the ladder's.
- **Predicted distance to B2's M 8 solution, about 10⁻⁵ relative.** It is set by what 8 lanes cannot hold:

| D | p₁'s harmonics ≥ 9, relative to the fundamental | c₀'s harmonics ≥ 8 | B2's phase row at the start |
|---|---|---|---|
| 10³ | 1.35·10⁻⁵ | 2.8·10⁻⁶ | 2.0·10⁻⁸ |
| 4·10³ | 1.11·10⁻⁵ | 6.5·10⁻⁷ | 1.4·10⁻⁸ |

  - For Δ: the inner M 7 problem (B2's M 8 at D = ∞) has ω/ω∞ = 1.000022 ± 2·10⁻⁵, so Δ_8/Δ − 1 is about −2·10⁻⁵ at
    D = ∞. The factor e^(O((k_max ω)²/n)) can change that by up to 2× at D 10³ (§2).
  - **Predicted band:** |Δ_8/Δ_ladder − 1| between 10⁻⁶ and 2·10⁻⁴, the range §6 gives for hp's records cut to M 8.

**Stage A:** plain Newton (`b2_newton.py`: t2_levels' one-level solve, full steps first, then halved) on B2's real
rows (no source), at ξ₁ 0.10, from the start, at D 10³ and 4·10³. Its cap is 30 evaluations and 4 h of CPU.
- **Converges** when the final max|G| is at most 10⁻²⁰ of the start's.
- **Evaluations** are counted, from the start to the floor.
- **Δ check** (independent: the two formulations share only the equations). It **agrees** when
  |Δ_8/Δ_ladder − 1| ≤ 2·10⁻⁴, and it is reported against the predicted band.
- **Nested levels:** not needed at ξ₁ 0.10, where a stored state exists, when A converges at both D. Otherwise they are
  needed.

**Stage B** (also (1) on the real rows): plain Newton at ξ₁ 0.2 from A's final X, with a cap of 10 evaluations and
2 h. Before it, one evaluation at ξ₁ 0.2 at the stored start gives the reference residual.
- **Converges** when the final max|G| is at most 10⁻²⁰ of that reference.
- **The move of Δ_8** from ξ₁ 0.10 to 0.2 is judged by (1)'s bars:
  - **does not move** when it is at most 10⁻¹⁰ relative;
  - **moves** when it is at least 10⁻³;
  - **inconclusive** between the two.

**Controls, must fire:**
- **Mixed D:** Δ_8 at D 10³ against D 4·10³'s ladder Δ must differ by more than 2·10⁻⁴. They differ by 4.7·10⁻³.
- **The radius:** plain Newton at ξ₁ 0.2 from the stored start at D 10³, capped at 8 evaluations, must not converge.
  ξ₁ 0.2's plain basin is about 10⁻³⁹, and #1148's start 10⁻²⁰ off failed there.

**Runs.** mm5, at nice 10, at most 2 processes, without touching the far point.
- **Pilot:** one evaluation at D 4·10³, ξ₁ 0.10. It stops the work if the path does not converge (`unconverged` not
  null), or if the gauge rows exceed 10⁻³ (a sign of a normalization mismatch between hp's and B2's c₀).
- **Then:** A + B at D 10³ and at D 4·10³ as the two processes, and after them the radius control.
- **Expected cost:** at most 50 evaluations per D, at 275–300 s each.

## Amendment 1 (2026-12-03, after the pilot and before any stage-A run)

**The pilot stopped the work.** At D 4·10³, ξ₁ 0.10, on the real rows at the stored start, path.run ended in a
singular step matrix (raw `I1154-mm5/stored/pilot_D4000.log`). Without tangents (`path_diag.py`), its first
Hermite–Obreshkov step ended at max|G| 4.6·10⁻³ of its scale after 40 Newton iterations. The next two ended at 19 and
3.9·10³.

**Cause** (`path_diag.py --trace=1`, the first step taken apart):
- The step's equation is right. Its residual at the centre series' own value at x_b is 3.6·10⁻³¹ of its scale.
- The step matrix is stiff, with singular values from 0.41 to 1.2·10¹⁵.
- Newton's basin is narrower than path.run's start. The Lagrange extrapolation through seven points lies 1.3·10⁻¹⁰
  from the step's solution, and one Newton step from it lands 1.9·10⁻⁶ away.
- T2's manufactured solution is entire and smoother, so the same start was close enough there: at D 4·10³ its first
  steps take 10–14 Newton iterations.
- On the real rows at D 10³ the old start still converges, with 12–29 Newton iterations per step (337 over 17 steps).

**Change** (`path_tp.py`): each step starts Newton from the Taylor series at x_a, summed at x_b up to its smallest term
past order 8. ho_step forms that series anyway.
- At the failing step this start lies 1.4·10⁻²⁶ away (cut at order 16). Two Newton steps reach the step's floor, at
  the same point as from the series value (6.4·10⁻³⁶ from it, the step's own truncation).
- The steps' equations are unchanged. Only Newton's start differs.
- `b2_newton.py` takes it for every stage.

**Check before stage A** (`tp_check.py`), with its pass criteria:
- **Cases:**
  - D 10³ real start: old, new and control, with Jacobians (`--jac=1`);
  - D 4·10³ X*: old, new and control, rows only;
  - D 4·10³ real start: new and control, rows only.
- **Rows:** new and old agree within 10⁻⁴⁵ absolute. At the start the selection rows are about 10⁻¹⁰.
- **Jacobians:** new and old agree within 10⁻²⁰ of their largest entry.
- **D 4·10³ real:** the new path converges (`unconverged` null) and the gauge rows are at most 10⁻³, the pilot's own
  criteria.
- **Controls, must fire:** at Δ(1 + 10⁻¹⁵), the rows move by more than 10⁻⁴⁵, and the Jacobian by more than 10⁻²⁰ of
  its largest entry.

If the check passes, the pilot runs again on path_tp with its terms unchanged, then A + B as registered. If it fails,
the work stops again.
