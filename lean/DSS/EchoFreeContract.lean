import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Step 2 of Theorem A: the constants of the contraction (notes/NO_ECHO_LARGE_D.md; proof/FORMAL.md row 60; #1329 part 3)

With h = −1 + e the plane equation (2) reads e_ω = e + b(a₁, a₂, a₃, e) with
b = h (1/D − 1 + c), D = 1 + a₁ h + g h², g = a₁ (a₁ − a₃)/4, c = (5 a₁ − a₂)/2 − a₃ (the note's "Then e_ω = e + b(ω, e)":
that (2) has this form is the note's algebra, check A in `solver/newmath/no_echo_large_D.py`, not Lean).

* `bfun_bound`: |a_i| ≤ δ ≤ 1/32 and |e| ≤ 1/2 give |b| ≤ (17/2) δ; with δ = 4/d, d ≥ 128, that is |b| ≤ 34/d.
* `bfun_lip`: |b(e) − b(e′)| ≤ (15/2) δ |e − e′|; with δ = 4/d that is 30/d.
* `sqrt2_mul_34`, `sqrt2_mul_30`: 34 √2 < 64 and 30 √2 < 64.
* The region Ω₁ and the path of step 2 (`OmegaOne`, `pathPt`): for R ≥ 128 … `path_re`, `path_norm_ge`,
  `path_mem`, `path_lip`: Re of the path is x + t, |path| ≥ R, the path stays in Ω₁, and |path(t) − path(s)| ≤ √2 |t − s|
  (the note's "|e^(ω−s)| = e^(−t), |ds| ≤ √2 dt, d ≥ R on it"); `d_ge`: min(|s|, πλ/4) ≥ R for λ ≥ 2R.
The mirrored region Ω_c is the complex conjugate of Ω₁ and is not repeated.
-/

set_option autoImplicit false

namespace DSS.EchoFreeContract

/-- b(a₁, a₂, a₃, e) of the note. -/
noncomputable def bfun (a1 a2 a3 e : ℂ) : ℂ :=
  (e - 1) * (1 / (1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)) - 1 + ((5 * a1 - a2) / 2 - a3))

theorem norm_one_add_ge (x : ℂ) : 1 - ‖x‖ ≤ ‖1 + x‖ := by
  have := norm_sub_norm_le (1 : ℂ) (-x)
  rw [sub_neg_eq_add, norm_neg, norm_one] at this
  exact this

/-- g = a₁ (a₁ − a₃)/4 and D = 1 + a₁ h + g h², with the bounds used below (δ ≤ 1/32, |a_i| ≤ δ, |e| ≤ 1/2). -/
theorem D_facts (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a3 e : ℂ) (h1 : ‖a1‖ ≤ δ) (h3 : ‖a3‖ ≤ δ)
    (he : ‖e‖ ≤ 1 / 2) :
    ‖e - 1‖ ≤ 3 / 2 ∧ ‖a1 * (a1 - a3) / 4‖ ≤ δ ^ 2 / 2 ∧
      ‖a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2‖ ≤ 1.54 * δ ∧ 0.95 ≤
        ‖1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)‖ := by
  have hh : ‖e - 1‖ ≤ 3 / 2 := by
    calc ‖e - 1‖ ≤ ‖e‖ + ‖(1 : ℂ)‖ := norm_sub_le _ _
      _ ≤ 3 / 2 := by rw [norm_one]; linarith
  have hg : ‖a1 * (a1 - a3) / 4‖ ≤ δ ^ 2 / 2 := by
    rw [norm_div, norm_mul]
    have : ‖a1 - a3‖ ≤ 2 * δ := by
      calc ‖a1 - a3‖ ≤ ‖a1‖ + ‖a3‖ := norm_sub_le _ _
        _ ≤ 2 * δ := by linarith
    have h4 : ‖(4 : ℂ)‖ = 4 := by simp
    rw [h4]
    have := mul_le_mul h1 this (norm_nonneg _) hδ0.le
    linarith
  have hD : ‖a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2‖ ≤ 1.54 * δ := by
    calc ‖a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2‖
        ≤ ‖a1 * (e - 1)‖ + ‖a1 * (a1 - a3) / 4 * (e - 1) ^ 2‖ := norm_add_le _ _
      _ = ‖a1‖ * ‖e - 1‖ + ‖a1 * (a1 - a3) / 4‖ * ‖e - 1‖ ^ 2 := by
          rw [norm_mul, norm_mul, norm_pow]
      _ ≤ δ * (3 / 2) + δ ^ 2 / 2 * (3 / 2) ^ 2 := by gcongr
      _ ≤ 1.54 * δ := by nlinarith
  refine ⟨hh, hg, hD, ?_⟩
  have := norm_one_add_ge (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)
  linarith

theorem c_bound (δ : ℝ) (a1 a2 a3 : ℂ) (h1 : ‖a1‖ ≤ δ) (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) :
    ‖(5 * a1 - a2) / 2 - a3‖ ≤ 4 * δ := by
  calc ‖(5 * a1 - a2) / 2 - a3‖ ≤ ‖(5 * a1 - a2) / 2‖ + ‖a3‖ := norm_sub_le _ _
    _ ≤ (5 * ‖a1‖ + ‖a2‖) / 2 + δ := by
        have : ‖(5 * a1 - a2) / 2‖ ≤ (5 * ‖a1‖ + ‖a2‖) / 2 := by
          rw [norm_div]
          have h2' : ‖(2 : ℂ)‖ = 2 := by simp
          rw [h2']
          have : ‖5 * a1 - a2‖ ≤ 5 * ‖a1‖ + ‖a2‖ := by
            calc ‖5 * a1 - a2‖ ≤ ‖5 * a1‖ + ‖a2‖ := norm_sub_le _ _
              _ = 5 * ‖a1‖ + ‖a2‖ := by rw [norm_mul]; simp
          linarith
        linarith
    _ ≤ 4 * δ := by linarith

theorem inv_sub_one_bound (δ : ℝ) (hδ0 : 0 < δ) (x : ℂ) (hx : ‖x‖ ≤ 1.54 * δ) (hD : 0.95 ≤ ‖1 + x‖) :
    ‖1 / (1 + x) - 1‖ ≤ 1.63 * δ := by
  have hne : (1 + x) ≠ 0 := by
    intro h; rw [h, norm_zero] at hD; norm_num at hD
  have : 1 / (1 + x) - 1 = -x / (1 + x) := by field_simp; ring
  rw [this, norm_div, norm_neg, div_le_iff₀ (by linarith)]
  nlinarith

theorem bfun_bound (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e : ℂ) (h1 : ‖a1‖ ≤ δ) (h2 : ‖a2‖ ≤ δ)
    (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) : ‖bfun a1 a2 a3 e‖ ≤ 17 / 2 * δ := by
  obtain ⟨hh, -, hx, hD⟩ := D_facts δ hδ0 hδ a1 a3 e h1 h3 he
  have hc := c_bound δ a1 a2 a3 h1 h2 h3
  have hi := inv_sub_one_bound δ hδ0 _ hx hD
  unfold bfun
  rw [norm_mul]
  have : ‖(1 / (1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)) - 1) + ((5 * a1 - a2) / 2 - a3)‖ ≤
      1.63 * δ + 4 * δ := (norm_add_le _ _).trans (add_le_add hi hc)
  calc ‖e - 1‖ * ‖(1 / (1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)) - 1) + ((5 * a1 - a2) / 2 - a3)‖
      ≤ (3 / 2) * (1.63 * δ + 4 * δ) := mul_le_mul hh this (norm_nonneg _) (by norm_num)
    _ ≤ 17 / 2 * δ := by nlinarith

theorem bfun_lip (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e e' : ℂ) (h1 : ‖a1‖ ≤ δ)
    (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) (he' : ‖e'‖ ≤ 1 / 2) :
    ‖bfun a1 a2 a3 e - bfun a1 a2 a3 e'‖ ≤ 15 / 2 * δ * ‖e - e'‖ := by
  obtain ⟨hh, hg, hx, hD⟩ := D_facts δ hδ0 hδ a1 a3 e h1 h3 he
  obtain ⟨hh', -, hx', hD'⟩ := D_facts δ hδ0 hδ a1 a3 e' h1 h3 he'
  have hc := c_bound δ a1 a2 a3 h1 h2 h3
  have hi := inv_sub_one_bound δ hδ0 _ hx hD
  set g : ℂ := a1 * (a1 - a3) / 4 with hgdef
  set Dd : ℂ := 1 + (a1 * (e - 1) + g * (e - 1) ^ 2) with hDd
  set Dd' : ℂ := 1 + (a1 * (e' - 1) + g * (e' - 1) ^ 2) with hDd'
  have hn : Dd ≠ 0 := by intro h; rw [h, norm_zero] at hD; norm_num at hD
  have hn' : Dd' ≠ 0 := by intro h; rw [h, norm_zero] at hD'; norm_num at hD'
  have hS : ‖(1 / Dd - 1) + ((5 * a1 - a2) / 2 - a3)‖ ≤ 1.63 * δ + 4 * δ :=
    (norm_add_le _ _).trans (add_le_add hi hc)
  have hmix : ‖a1 + g * ((e - 1) + (e' - 1))‖ ≤ 1.05 * δ := by
    calc ‖a1 + g * ((e - 1) + (e' - 1))‖ ≤ ‖a1‖ + ‖g‖ * ‖(e - 1) + (e' - 1)‖ := by
          refine (norm_add_le _ _).trans ?_
          rw [norm_mul]
      _ ≤ δ + δ ^ 2 / 2 * 3 := by
          have : ‖(e - 1) + (e' - 1)‖ ≤ 3 := (norm_add_le _ _).trans (by linarith)
          gcongr
      _ ≤ 1.05 * δ := by nlinarith
  have e1 : bfun a1 a2 a3 e - bfun a1 a2 a3 e' =
      (e - e') * ((1 / Dd - 1) + ((5 * a1 - a2) / 2 - a3)) + (e' - 1) * (1 / Dd - 1 / Dd') := by
    unfold bfun
    ring
  have e2 : 1 / Dd - 1 / Dd' = (Dd' - Dd) / (Dd * Dd') := by field_simp
  have e3 : Dd' - Dd = -(e - e') * (a1 + g * ((e - 1) + (e' - 1))) := by
    simp only [Dd, Dd']
    ring
  have hid : bfun a1 a2 a3 e - bfun a1 a2 a3 e' =
      (e - e') * (((1 / Dd - 1) + ((5 * a1 - a2) / 2 - a3)) -
        (e' - 1) * (a1 + g * ((e - 1) + (e' - 1))) / (Dd * Dd')) := by
    rw [e1, e2, e3]
    ring
  rw [hid, norm_mul, mul_comm]
  have hden : 0.9 ≤ ‖Dd * Dd'‖ := by
    rw [norm_mul]; nlinarith
  have hq : ‖(e' - 1) * (a1 + g * ((e - 1) + (e' - 1))) / (Dd * Dd')‖ ≤ 1.75 * δ := by
    rw [norm_div, div_le_iff₀ (by linarith), norm_mul]
    have := mul_le_mul hh' hmix (norm_nonneg _) (by norm_num)
    nlinarith
  have : ‖((1 / Dd - 1) + ((5 * a1 - a2) / 2 - a3)) -
      (e' - 1) * (a1 + g * ((e - 1) + (e' - 1))) / (Dd * Dd')‖ ≤ 15 / 2 * δ :=
    (norm_sub_le _ _).trans (by linarith)
  exact mul_le_mul_of_nonneg_right this (norm_nonneg _)

theorem sqrt2_mul_34 : 34 * Real.sqrt 2 < 64 := by
  have h2 : Real.sqrt 2 < 64 / 34 := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

theorem sqrt2_mul_30 : 30 * Real.sqrt 2 < 64 := by
  have h2 : Real.sqrt 2 < 64 / 30 := by
    rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

end DSS.EchoFreeContract
