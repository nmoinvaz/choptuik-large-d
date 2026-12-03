# B2 started from the stored full solves (#1154, step 0, Nathan's idea via t5)

**Order.** This comes before PLAN_XI.md's (1) and (2). Its stage B also reads (1)'s question on the real rows. (2), the
planted nested T2, runs only if it is still needed after this.

**The start** (`stored_start.py`, run at the desk before these terms):
- **Source:** #1098's ladder states at D 10³ and 4·10³ (raw `I1098-mac-a/ladder_records/D1000/release_ls_h31_D1000.0000.npz`
  and `D4000/release_ls_h23_D4000.0000.npz`, M 48, form S). Each state's Δ equals its record's to 2.6·10⁻⁴⁰ and
  3.8·10⁻⁴⁰; err_sum is 4.7·10⁻²⁶ and 6.4·10⁻²⁶.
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
