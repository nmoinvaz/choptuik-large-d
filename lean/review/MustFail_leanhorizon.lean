import DSS.HorizonExponent
import DSS.HorizonPerturbed

/-!
#1329 (leanhorizon, proof/FORMAL.md rows 109 to 111): for every theorem of `DSS/HorizonExponent.lean`, `DSS/HorizonPerturbed.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanhorizon.lean     -- exit 1, with 56 errors

Made by `review/make_mustfail_leanhorizon.py` from the sources.
-/

-- HorizonExponent
namespace DSS.HorizonExponent
open Set Filter Topology MeasureTheory Real intervalIntegral
noncomputable section
theorem wrong_Phi_hasDerivAt {g : ℝ → ℝ} (hg : Continuous g) (s : ℝ) : ¬ (HasDerivAt (Phi g) (g s) s) :=
  (hg.integral_hasStrictDerivAt 0 s).hasDerivAt
theorem wrong_Phi_continuous {g : ℝ → ℝ} (hg : Continuous g) : ¬ (Continuous (Phi g)) :=
  continuous_iff_continuousAt.2 fun s => (Phi_hasDerivAt hg s).continuousAt
theorem wrong_Pf_hasDerivAt {T : ℝ} {g : ℝ → ℝ} (hg : Continuous g) (s : ℝ) : ¬ (HasDerivAt (Pf T g) (g s - mean T g) s) := by
  have := (Phi_hasDerivAt hg s).fun_sub ((hasDerivAt_id s).const_mul (mean T g))
  have e : Pf T g = fun y => Phi g y - mean T g * y := rfl
  rw [e]
  simpa using this
theorem wrong_Pf_continuous {T : ℝ} {g : ℝ → ℝ} (hg : Continuous g) : ¬ (Continuous (Pf T g)) :=
  continuous_iff_continuousAt.2 fun s => (Pf_hasDerivAt hg s).continuousAt
theorem wrong_Pf_periodic {T : ℝ} {g : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hp : Function.Periodic g T) : ¬ (Function.Periodic (Pf T g) T) := by
  intro s
  have h1 : ∫ t in (0 : ℝ)..s + T, g t = (∫ t in (0 : ℝ)..s, g t) + ∫ t in s..s + T, g t :=
    (integral_add_adjacent_intervals (hg.intervalIntegrable _ _) (hg.intervalIntegrable _ _)).symm
  have h2 : ∫ t in s..s + T, g t = ∫ t in (0 : ℝ)..T, g t := by
    have := hp.intervalIntegral_add_eq s 0
    simpa using this
  have h3 : mean T g * T = ∫ t in (0 : ℝ)..T, g t := by
    unfold mean; field_simp
  unfold Pf Phi
  rw [h1, h2]
  nlinarith [h3]
theorem wrong_Pf_bounded {T : ℝ} {g : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hp : Function.Periodic g T) : ¬ (∃ B : ℝ, ∀ s, |Pf T g s| ≤ B) := by
  have hb := (Pf_periodic hT hg hp).isBounded_of_continuous hT.ne' (Pf_continuous hg)
  obtain ⟨B, hB⟩ := (isBounded_iff_forall_norm_le).1 hb
  exact ⟨B, fun s => by simpa using hB _ ⟨s, rfl⟩⟩
theorem wrong_ode_full {a y : ℝ → ℝ} (ha : Continuous a) (hy : ∀ s, HasDerivAt y (a s * y s) s) (s : ℝ) : ¬ (y s = y 0 * Real.exp (∫ t in (0 : ℝ)..s, a t)) := by
  have hA : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, a t) (a s) s := fun s =>
    (ha.integral_hasStrictDerivAt 0 s).hasDerivAt
  have hh : ∀ s, HasDerivAt (fun s => y s * Real.exp (-∫ t in (0 : ℝ)..s, a t)) 0 s := by
    intro s
    have := (hy s).mul ((hA s).neg.exp)
    convert this using 1
    ring
  have hc := is_const_of_deriv_eq_zero (fun s => (hh s).differentiableAt) (fun s => (hh s).deriv) s 0
  simp only [intervalIntegral.integral_same, neg_zero, Real.exp_zero, mul_one] at hc
  have : y s = y 0 * Real.exp (∫ t in (0 : ℝ)..s, a t) := by
    have h2 : y s * Real.exp (-∫ t in (0 : ℝ)..s, a t) * Real.exp (∫ t in (0 : ℝ)..s, a t) = y s := by
      rw [mul_assoc, ← Real.exp_add]; simp
    rw [← h2, hc]
  exact this
theorem wrong_integral_c_sub {g : ℝ → ℝ} (hg : Continuous g) (c s : ℝ) : ¬ (∫ t in (0 : ℝ)..s, (c - g t) = c * s - Phi g s) := by
  rw [intervalIntegral.integral_sub intervalIntegrable_const (hg.intervalIntegrable _ _)]
  simp [Phi, mul_comm]
theorem wrong_hom_form {T : ℝ} {g y : ℝ → ℝ} (hg : Continuous g) (c : ℝ)
    (hy : ∀ s, HasDerivAt y ((c - g s) * y s) s) (s : ℝ) : ¬ (y s = y 0 * Real.exp ((c - mean T g) * s) * Real.exp (-Pf T g s)) := by
  rw [ode_full (a := fun s => c - g s) (continuous_const.sub hg) hy s, integral_c_sub hg, mul_assoc, ← Real.exp_add]
  congr 2
  unfold Pf; ring
theorem wrong_K_form {T : ℝ} {g K : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hp : Function.Periodic g T)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hpos : ∀ s, 0 < K s) : ¬ (∃ q : ℝ → ℝ, Continuous q ∧ Function.Periodic q T ∧ (∀ s, 0 < q s) ∧
      ∀ s, K s = Real.exp ((1 - mean T g) * s) * q s) := by
  refine ⟨fun s => K 0 * Real.exp (-Pf T g s), ?_, ?_, fun s => by positivity [hpos 0], fun s => ?_⟩
  · exact continuous_const.mul (Real.continuous_exp.comp (Pf_continuous hg).neg)
  · intro s; simp only [(Pf_periodic hT hg hp) s]
  · have := hom_form (T := T) hg 1 (y := K) (fun s => by simpa [mul_comm] using hK s) s
    rw [this]; ring
theorem wrong_K_bounds {T : ℝ} {g K : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hp : Function.Periodic g T)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hpos : ∀ s, 0 < K s) : ¬ (∃ c₁ c₂ : ℝ, 0 < c₁ ∧ c₁ ≤ c₂ ∧ ∀ s, c₁ * Real.exp ((1 - mean T g) * s) ≤ K s ∧
      K s ≤ c₂ * Real.exp ((1 - mean T g) * s)) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hp
  have hB0 : 0 ≤ B := le_trans (abs_nonneg _) (hB 0)
  refine ⟨K 0 * Real.exp (-B), K 0 * Real.exp B, by have := hpos 0; positivity, ?_, fun s => ?_⟩
  · have := hpos 0
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) this.le
  · have hf := hom_form (T := T) hg 1 (y := K) (fun s => by simpa [mul_comm] using hK s) s
    have hs := abs_le.1 (hB s)
    have e1 : Real.exp (-B) ≤ Real.exp (-Pf T g s) := Real.exp_le_exp.2 (by linarith)
    have e2 : Real.exp (-Pf T g s) ≤ Real.exp B := Real.exp_le_exp.2 (by linarith)
    have hK0 := hpos 0
    have he := Real.exp_pos ((1 - mean T g) * s)
    rw [hf]
    constructor
    · nlinarith [mul_le_mul_of_nonneg_left e1 (mul_pos hK0 he).le]
    · nlinarith [mul_le_mul_of_nonneg_left e2 (mul_pos hK0 he).le]
theorem wrong_free_form {T n : ℝ} {g μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hp : Function.Periodic g T)
    (hμ : ∀ s, HasDerivAt μ ((1 - g s - n / 2) * μ s) s) : ¬ (∃ r : ℝ → ℝ, Continuous r ∧ Function.Periodic r T ∧
      (∀ s, μ s = Real.exp ((1 - n / 2 - mean T g) * s) * r s) ∧ ((∃ s₀, μ s₀ ≠ 0) → ∀ s, r s ≠ 0)) := by
  have hf := fun s => hom_form (T := T) hg (1 - n / 2) (y := μ)
    (fun s => by convert hμ s using 2; ring) s
  refine ⟨fun s => μ 0 * Real.exp (-Pf T g s), ?_, ?_, fun s => ?_, ?_⟩
  · exact continuous_const.mul (Real.continuous_exp.comp (Pf_continuous hg).neg)
  · intro s; simp only [(Pf_periodic hT hg hp) s]
  · rw [hf s]; ring
  · rintro ⟨s₀, hs₀⟩ s
    have h0 : μ 0 ≠ 0 := by
      intro h; apply hs₀; rw [hf s₀, h]; ring
    exact mul_ne_zero h0 (Real.exp_pos _).ne'
theorem wrong_abs_mul_rpow {μ0 K0 A B δ : ℝ} (hK0 : 0 < K0) : ¬ (|μ0 * Real.exp A| * (K0 * Real.exp B) ^ δ = |μ0| * K0 ^ δ * Real.exp (A + B * δ)) := by
  rw [abs_mul, abs_of_pos (Real.exp_pos A), Real.mul_rpow hK0.le (Real.exp_pos B).le, ← Real.exp_mul,
    Real.exp_add]
  ring
theorem wrong_rate_bounded {C M : ℝ} (hC : 0 < C) {S : Set ℝ} {W F : ℝ → ℝ} (hW : ∀ s ∈ S, |W s| ≤ M)
    {lam : ℝ} (hlam : lam = 0) (hF : ∀ s ∈ S, F s = C * Real.exp (lam * s) * Real.exp (W s)) : ¬ (∃ a b : ℝ, 0 < a ∧ ∀ s ∈ S, a ≤ F s ∧ F s ≤ b) := by
  refine ⟨C * Real.exp (-M), C * Real.exp M, by positivity, fun s hs => ?_⟩
  have h := abs_le.1 (hW s hs)
  rw [hF s hs, hlam]
  simp only [zero_mul, Real.exp_zero, mul_one]
  exact ⟨mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hC.le,
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hC.le⟩
theorem wrong_rate_zero {C M : ℝ} (hC : 0 < C) {W F : ℝ → ℝ} (hW : ∀ s, 0 ≤ s → |W s| ≤ M) {lam : ℝ}
    (hF : ∀ s, 0 ≤ s → F s = C * Real.exp (lam * s) * Real.exp (W s))
    (hb : ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ F s ∧ F s ≤ b) : ¬ (lam = 0) := by
  obtain ⟨a, b, ha, hab⟩ := hb
  have hM : ∀ s, 0 ≤ s → Real.exp (-M) ≤ Real.exp (W s) ∧ Real.exp (W s) ≤ Real.exp M := fun s hs => by
    have h := abs_le.1 (hW s hs)
    exact ⟨Real.exp_le_exp.2 (by linarith), Real.exp_le_exp.2 (by linarith)⟩
  have hc0 : 0 < C * Real.exp (-M) := by positivity
  have hc1 : 0 < C * Real.exp M := by positivity
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · -- lam < 0: F → 0
    set s := (C * Real.exp M) / (a * (-lam)) with hs
    have hs0 : 0 ≤ s := by rw [hs]; have : 0 < -lam := by linarith
                           positivity
    have h1 := (hab s hs0).1
    rw [hF s hs0] at h1
    have h2 : Real.exp (lam * s) * (1 - lam * s) ≤ 1 := by
      have := Real.add_one_le_exp (-lam * s)
      have e : Real.exp (lam * s) * Real.exp (-lam * s) = 1 := by rw [← Real.exp_add]; simp
      nlinarith [Real.exp_pos (lam * s)]
    have h3 : C * Real.exp (lam * s) * Real.exp (W s) ≤ C * Real.exp M * Real.exp (lam * s) := by
      have := (hM s hs0).2
      have hp := Real.exp_pos (lam * s)
      nlinarith [mul_pos hC hp]
    have hl : a * (1 - lam * s) ≤ C * Real.exp M := by
      have hp := Real.exp_pos (lam * s)
      have : a * (Real.exp (lam * s) * (1 - lam * s)) ≤ a * 1 := by
        exact mul_le_mul_of_nonneg_left h2 ha.le
      -- a ≤ C e^M exp(lam s) and exp (lam s) (1 - lam s) ≤ 1
      have h4 : a * (1 - lam * s) ≤ C * Real.exp M * (Real.exp (lam * s) * (1 - lam * s)) := by
        have hpos : 0 < 1 - lam * s := by
          have : 0 < -lam := by linarith
          nlinarith
        nlinarith [mul_le_mul_of_nonneg_right (h1.trans h3) hpos.le]
      nlinarith
    have : a * (1 - lam * s) = a + C * Real.exp M := by
      rw [hs]; field_simp; ring
    linarith
  · -- lam > 0: F → ∞
    set s := b / (C * Real.exp (-M) * lam) with hs
    have hs0 : 0 ≤ s := by
      have hb0 : 0 ≤ b := by have := (hab 0 le_rfl); linarith [this.1, this.2]
      rw [hs]; positivity
    have h1 := (hab s hs0).2
    rw [hF s hs0] at h1
    have h2 : 1 + lam * s ≤ Real.exp (lam * s) := by linarith [Real.add_one_le_exp (lam * s)]
    have h3 : C * Real.exp (-M) * (1 + lam * s) ≤ C * Real.exp (lam * s) * Real.exp (W s) := by
      have := (hM s hs0).1
      have hp := Real.exp_pos (lam * s)
      have hm := Real.exp_pos (-M)
      calc C * Real.exp (-M) * (1 + lam * s) ≤ C * Real.exp (-M) * Real.exp (lam * s) :=
            mul_le_mul_of_nonneg_left h2 hc0.le
        _ = C * Real.exp (lam * s) * Real.exp (-M) := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left this (by positivity)
    have : C * Real.exp (-M) * (1 + lam * s) = C * Real.exp (-M) + b := by
      rw [hs]; field_simp
    linarith
theorem wrong_lam_eq {n x δ : ℝ} (hx : x < 1) : ¬ ((1 - n / 2 - x) + (1 - x) * δ = (1 - x) * (δ - eps n x)) := by
  unfold eps
  have : (1 - x) ≠ 0 := by linarith
  field_simp
  ring
theorem wrong_exponent_bounded {T n : ℝ} {g K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hp : Function.Periodic g T) (hx : mean T g < 1)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hpos : ∀ s, 0 < K s)
    (hμ : ∀ s, HasDerivAt μ ((1 - g s - n / 2) * μ s) s) (hfree : ∃ s₀, μ s₀ ≠ 0) : ¬ (∃ a b : ℝ, 0 < a ∧ ∀ s, a ≤ |μ s| * K s ^ eps n (mean T g) ∧
      |μ s| * K s ^ eps n (mean T g) ≤ b) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hp
  have hμ0 : μ 0 ≠ 0 := by
    obtain ⟨s₀, hs₀⟩ := hfree
    intro h; apply hs₀
    have := hom_form (T := T) hg (1 - n / 2) (y := μ) (fun s => by convert hμ s using 2; ring) s₀
    rw [this, h]; ring
  have hfm := fun s => hom_form (T := T) hg (1 - n / 2) (y := μ) (fun s => by convert hμ s using 2; ring) s
  have hfK := fun s => hom_form (T := T) hg 1 (y := K) (fun s => by simpa [mul_comm] using hK s) s
  have hform : ∀ s, |μ s| * K s ^ eps n (mean T g) =
      (|μ 0| * K 0 ^ eps n (mean T g)) * Real.exp (0 * s) * Real.exp (-(1 + eps n (mean T g)) * Pf T g s) := by
    intro s
    rw [hfm s, hfK s]
    have e1 : μ 0 * Real.exp ((1 - n / 2 - mean T g) * s) * Real.exp (-Pf T g s) =
        μ 0 * Real.exp ((1 - n / 2 - mean T g) * s + -Pf T g s) := by rw [mul_assoc, ← Real.exp_add]
    have e2 : K 0 * Real.exp ((1 - mean T g) * s) * Real.exp (-Pf T g s) =
        K 0 * Real.exp ((1 - mean T g) * s + -Pf T g s) := by rw [mul_assoc, ← Real.exp_add]
    rw [e1, e2, abs_mul_rpow (hpos 0), mul_assoc _ (Real.exp _), ← Real.exp_add]
    have h := lam_eq (n := n) (δ := eps n (mean T g)) hx
    have hz : eps n (mean T g) - eps n (mean T g) = 0 := sub_self _
    rw [hz, mul_zero] at h
    congr 2
    linear_combination s * h
  have hC : 0 < |μ 0| * K 0 ^ eps n (mean T g) := by
    have := hpos 0; positivity
  obtain ⟨a, b, ha, hab⟩ := rate_bounded (S := Set.univ) hC
    (W := fun s => -(1 + eps n (mean T g)) * Pf T g s)
    (M := |1 + eps n (mean T g)| * B) (F := fun s => |μ s| * K s ^ eps n (mean T g))
    (fun s _ => by
      rw [abs_mul, abs_neg]
      exact mul_le_mul_of_nonneg_left (hB s) (abs_nonneg _)) (lam := 0) rfl (fun s _ => hform s)
  exact ⟨a, b, ha, fun s => hab s trivial⟩
theorem wrong_exponent_unique {T n δ : ℝ} {g K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hp : Function.Periodic g T) (hx : mean T g < 1)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hpos : ∀ s, 0 < K s)
    (hμ : ∀ s, HasDerivAt μ ((1 - g s - n / 2) * μ s) s) (hfree : ∃ s₀, μ s₀ ≠ 0)
    (hb : ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ δ ∧ |μ s| * K s ^ δ ≤ b) : ¬ (δ = eps n (mean T g)) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hp
  have hμ0 : μ 0 ≠ 0 := by
    obtain ⟨s₀, hs₀⟩ := hfree
    intro h; apply hs₀
    have := hom_form (T := T) hg (1 - n / 2) (y := μ) (fun s => by convert hμ s using 2; ring) s₀
    rw [this, h]; ring
  have hfm := fun s => hom_form (T := T) hg (1 - n / 2) (y := μ) (fun s => by convert hμ s using 2; ring) s
  have hfK := fun s => hom_form (T := T) hg 1 (y := K) (fun s => by simpa [mul_comm] using hK s) s
  have hform : ∀ s, 0 ≤ s → |μ s| * K s ^ δ =
      (|μ 0| * K 0 ^ δ) * Real.exp (((1 - mean T g) * (δ - eps n (mean T g))) * s) *
        Real.exp (-(1 + δ) * Pf T g s) := by
    intro s _
    rw [hfm s, hfK s]
    have e1 : μ 0 * Real.exp ((1 - n / 2 - mean T g) * s) * Real.exp (-Pf T g s) =
        μ 0 * Real.exp ((1 - n / 2 - mean T g) * s + -Pf T g s) := by rw [mul_assoc, ← Real.exp_add]
    have e2 : K 0 * Real.exp ((1 - mean T g) * s) * Real.exp (-Pf T g s) =
        K 0 * Real.exp ((1 - mean T g) * s + -Pf T g s) := by rw [mul_assoc, ← Real.exp_add]
    rw [e1, e2, abs_mul_rpow (hpos 0), mul_assoc _ (Real.exp _), ← Real.exp_add]
    have h := lam_eq (n := n) (δ := δ) hx
    congr 2
    linear_combination s * h
  have hC : 0 < |μ 0| * K 0 ^ δ := by
    have := hpos 0; positivity
  have hz := rate_zero hC (W := fun s => -(1 + δ) * Pf T g s) (M := |1 + δ| * B)
    (F := fun s => |μ s| * K s ^ δ)
    (fun s _ => by
      rw [abs_mul, abs_neg]
      exact mul_le_mul_of_nonneg_left (hB s) (abs_nonneg _)) hform hb
  have h1 : 0 < 1 - mean T g := by linarith
  have := (mul_eq_zero.1 hz).resolve_left h1.ne'
  linarith
theorem wrong_one_add_eps {n x : ℝ} (hx : x < 1) : ¬ (1 + eps n x = n / (2 * (1 - x))) := by
  unfold eps
  have : (1 - x) ≠ 0 := by linarith
  field_simp
  ring
theorem wrong_mean_g_eq {T : ℝ} {g p b : ℝ → ℝ} (hg : Continuous g) (hp : Continuous p)
    (hbpos : ∀ s, 0 < b s) (hbper : Function.Periodic b T)
    (hb : ∀ s, HasDerivAt b (b s * (2 * p s ^ 2 - g s)) s) : ¬ (mean T g = mean T (fun s => 2 * p s ^ 2)) := by
  have hd : ∀ s ∈ uIcc (0 : ℝ) T, HasDerivAt (fun s => Real.log (b s)) (2 * p s ^ 2 - g s) s := by
    intro s _
    have := (hb s).log (hbpos s).ne'
    convert this using 1
    field_simp [(hbpos s).ne']
  have hint : IntervalIntegrable (fun s => 2 * p s ^ 2 - g s) volume 0 T :=
    (by fun_prop : Continuous fun s => 2 * p s ^ 2 - g s).intervalIntegrable _ _
  have h1 := integral_eq_sub_of_hasDerivAt hd hint
  have h2 : Real.log (b T) = Real.log (b 0) := by
    have := hbper 0; rw [zero_add] at this; rw [this]
  rw [h2, sub_self, intervalIntegral.integral_sub
    ((by fun_prop : Continuous fun s => 2 * p s ^ 2).intervalIntegrable _ _) (hg.intervalIntegrable _ _)] at h1
  unfold mean
  congr 1
  linarith
theorem wrong_mean_nonneg {T : ℝ} {p : ℝ → ℝ} (hT : 0 < T) : ¬ (0 ≤ mean T (fun s => 2 * p s ^ 2)) := by
  unfold mean
  exact div_nonneg (intervalIntegral.integral_nonneg hT.le (fun s _ => by positivity)) hT.le
theorem wrong_expA_period {T n : ℝ} {g : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) : ¬ (∫ t in (0 : ℝ)..T, (1 - g t - n / 2) = (1 - n / 2 - mean T g) * T) := by
  have h1 : ∫ t in (0 : ℝ)..T, (1 - g t - n / 2) = ∫ t in (0 : ℝ)..T, ((1 - n / 2) - g t) :=
    intervalIntegral.integral_congr (fun t _ => by ring)
  rw [h1, integral_c_sub hg]
  have h3 : mean T g * T = ∫ t in (0 : ℝ)..T, g t := by
    unfold mean; field_simp
  unfold Phi; linarith
theorem wrong_shift_hom {T n : ℝ} {g p m : ℝ → ℝ} (hgp : Function.Periodic g T) (hpp : Function.Periodic p T)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) (s : ℝ) : ¬ (HasDerivAt (fun s => m (s + T) - m s) ((1 - g s - n / 2) * (m (s + T) - m s)) s) := by
  have h1 := (hm (s + T)).comp_add_const s T
  have h2 := h1.sub (hm s)
  convert h2 using 1
  rw [hgp s, hpp s]; ring
theorem wrong_periodic_unique {T n : ℝ} {g p : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T)
    (hlam : n / 2 - 1 + mean T g ≠ 0) : ¬ (∃! mP : ℝ → ℝ, Function.Periodic mP T ∧
      ∀ s, HasDerivAt mP ((1 - g s - n / 2) * mP s - n / 2 * p s) s) := by
  set a : ℝ → ℝ := fun s => 1 - g s - n / 2 with ha
  have hac : Continuous a := by fun_prop
  have hA : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, a t) (a s) s := fun s =>
    (hac.integral_hasStrictDerivAt 0 s).hasDerivAt
  set A : ℝ → ℝ := fun s => ∫ t in (0 : ℝ)..s, a t with hAdef
  have hAT : A T = (1 - n / 2 - mean T g) * T := expA_period hT hg
  have hET : Real.exp (A T) ≠ 1 := by
    intro h
    have := Real.exp_eq_one_iff _ |>.1 h
    rw [hAT] at this
    have := (mul_eq_zero.1 this).resolve_right hT.ne'
    apply hlam; linarith
  have hfc : Continuous (fun t => -(n / 2) * p t * Real.exp (-A t)) := by
    have : Continuous A := continuous_iff_continuousAt.2 fun s => (hA s).continuousAt
    fun_prop
  set J : ℝ → ℝ := fun s => ∫ t in (0 : ℝ)..s, -(n / 2) * p t * Real.exp (-A t) with hJ
  have hJd : ∀ s, HasDerivAt J (-(n / 2) * p s * Real.exp (-A s)) s := fun s =>
    (hfc.integral_hasStrictDerivAt 0 s).hasDerivAt
  set m0 : ℝ := Real.exp (A T) * J T / (1 - Real.exp (A T)) with hm0
  set m : ℝ → ℝ := fun s => Real.exp (A s) * (m0 + J s) with hmdef
  have hmd : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s := by
    intro s
    have := ((hA s).exp).mul (((hasDerivAt_const s m0).add (hJd s)))
    convert this using 1
    simp only [hmdef, ha, Pi.add_apply]
    have : Real.exp (A s) * Real.exp (-A s) = 1 := by rw [← Real.exp_add]; simp
    linear_combination (n / 2 * p s) * this
  have hA0 : A 0 = 0 := by simp [hAdef]
  have hJ0 : J 0 = 0 := by simp [hJ]
  have hm_0 : m 0 = m0 := by simp [hmdef, hA0, hJ0]
  have hm_T : m T = m0 := by
    simp only [hmdef]
    have h1 : 1 - Real.exp (A T) ≠ 0 := sub_ne_zero.2 (Ne.symm hET)
    rw [hm0]; field_simp; ring
  have hper : Function.Periodic m T := by
    have hd := shift_hom (n := n) hgp hpp hmd
    have hs := ode_full (a := a) hac (y := fun s => m (s + T) - m s) hd
    intro s
    have : m (s + T) - m s = 0 := by
      rw [hs s]; simp [hm_0, hm_T]
    linarith
  refine ⟨m, ⟨hper, hmd⟩, ?_⟩
  rintro m' ⟨hper', hmd'⟩
  have hd : ∀ s, HasDerivAt (fun s => m' s - m s) (a s * (m' s - m s)) s := by
    intro s
    have := (hmd' s).sub (hmd s)
    convert this using 1
    simp only [ha]; ring
  have hs := ode_full (a := a) hac (y := fun s => m' s - m s) hd
  have h0 : m' 0 - m 0 = 0 := by
    have hT' : m' T - m T = (m' 0 - m 0) * Real.exp (A T) := by
      have := hs T; simpa [hAdef] using this
    have e1 : m' T = m' 0 := by have := hper' 0; simpa using this
    have e2 : m T = m 0 := by have := hper 0; simpa using this
    rw [e1, e2] at hT'
    have : (m' 0 - m 0) * (Real.exp (A T) - 1) = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_right (sub_ne_zero.2 hET)
  funext s
  have := hs s
  simp only [h0, zero_mul] at this
  linarith
theorem wrong_m_decomp {T n : ℝ} {g p m mP : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T)
    (hmP : ∀ s, HasDerivAt mP ((1 - g s - n / 2) * mP s - n / 2 * p s) s)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) : ¬ (∃ r : ℝ → ℝ, Continuous r ∧ Function.Periodic r T ∧
      (∀ s, m s = mP s + Real.exp ((1 - n / 2 - mean T g) * s) * r s) ∧
      ((∃ s₀, m s₀ ≠ mP s₀) → ∀ s, r s ≠ 0)) := by
  have hd : ∀ s, HasDerivAt (fun s => m s - mP s) ((1 - g s - n / 2) * (m s - mP s)) s := by
    intro s
    have := (hm s).sub (hmP s)
    convert this using 1; ring
  obtain ⟨r, hr, hrp, hform, hz⟩ := free_form hT hg hgp hd
  refine ⟨r, hr, hrp, fun s => ?_, fun ⟨s₀, hs₀⟩ => hz ⟨s₀, sub_ne_zero.2 hs₀⟩⟩
  have := hform s
  linarith
theorem wrong_eps_mul {n x : ℝ} (hx : x < 1) : ¬ (eps n x * (1 - x) = n / 2 - 1 + x) := by
  unfold eps
  have : (1 - x) ≠ 0 := by linarith
  field_simp
theorem wrong_eps_neg_iff {D x : ℝ} (hx : x < 1) : ¬ (eps (D - 2) x < 0 ↔ D < 4 - 2 * x) := by
  have h := eps_mul (n := D - 2) hx
  have h1 : 0 < 1 - x := by linarith
  constructor
  · intro he
    have := mul_neg_of_neg_of_pos he h1
    linarith
  · intro hD
    by_contra hc
    push Not at hc
    have := mul_nonneg hc h1.le
    linarith
theorem wrong_eps_zero_iff {D x : ℝ} (hx : x < 1) : ¬ (eps (D - 2) x = 0 ↔ D = 4 - 2 * x) := by
  have h := eps_mul (n := D - 2) hx
  have h1 : 0 < 1 - x := by linarith
  constructor
  · intro he
    rw [he, zero_mul] at h
    linarith
  · intro hD
    have : eps (D - 2) x * (1 - x) = 0 := by rw [h]; linarith
    exact (mul_eq_zero.1 this).resolve_right h1.ne'
theorem wrong_eps_gt_neg_half {D x : ℝ} (hx0 : 0 ≤ x) (hx : x < 1) (hD : 3 < D) : ¬ (-1 / 2 < eps (D - 2) x) := by
  have h := eps_mul (n := D - 2) hx
  have h1 : 0 < 1 - x := by linarith
  by_contra hc
  push Not at hc
  have := mul_le_mul_of_nonneg_right hc h1.le
  nlinarith
theorem wrong_eps_nonneg {D x : ℝ} (hx0 : 0 ≤ x) (hx : x < 1) (hD : 4 ≤ D) : ¬ (0 ≤ eps (D - 2) x) := by
  have h := eps_mul (n := D - 2) hx
  have h1 : 0 < 1 - x := by linarith
  by_contra hc
  push Not at hc
  have := mul_neg_of_neg_of_pos hc h1
  linarith
theorem wrong_eps_pos {D x : ℝ} (hx0 : 0 ≤ x) (hx : x < 1) (hD : 4 ≤ D) (hs : 4 < D ∨ 0 < x) : ¬ (0 < eps (D - 2) x) := by
  have h := eps_mul (n := D - 2) hx
  have h1 : 0 < 1 - x := by linarith
  by_contra hc
  push Not at hc
  have := mul_nonpos_of_nonpos_of_nonneg hc h1.le
  rcases hs with hs | hs <;> linarith
theorem wrong_slope_sq_integrable_gen {K : ℝ → ℝ} {c₁ κ ε : ℝ} (hKc : Continuous K) (hpos : ∀ s, 0 < K s)
    (hc₁ : 0 < c₁) (hκ : 0 < κ) (hlow : ∀ s, 0 ≤ s → c₁ * Real.exp (κ * s) ≤ K s) (hε : -1 / 2 < ε) : ¬ (IntegrableOn (fun s => (K s ^ (-ε)) ^ 2 / K s) (Ici 0)) := by
  set a : ℝ := -(2 * ε + 1) with ha
  have hneg : a < 0 := by rw [ha]; linarith
  have hexp : ∀ s, (K s ^ (-ε)) ^ 2 / K s = K s ^ a := by
    intro s
    have hk := hpos s
    have e : K s ^ a = K s ^ (-ε) * K s ^ (-ε) * K s ^ (-1 : ℝ) := by
      rw [← Real.rpow_add hk, ← Real.rpow_add hk, ha]; congr 1; ring
    rw [e, Real.rpow_neg_one, sq, div_eq_mul_inv]
  simp_rw [hexp]
  have hint : IntegrableOn (fun s => c₁ ^ a * Real.exp ((κ * a) * s)) (Ioi 0) :=
    (integrableOn_exp_mul_Ioi (by nlinarith) 0).const_mul _
  rw [← integrableOn_Ici_iff_integrableOn_Ioi] at hint
  refine Integrable.mono' hint ?_ ?_
  · exact (hKc.rpow_const (fun s => Or.inl (hpos s).ne')).aestronglyMeasurable
  · refine (ae_restrict_iff' measurableSet_Ici).2 (Filter.Eventually.of_forall fun s hs => ?_)
    have hs0 : 0 ≤ s := hs
    have hk := hpos s
    have h1 : c₁ * Real.exp (κ * s) ≤ K s := hlow s hs0
    have h2 : K s ^ a ≤ (c₁ * Real.exp (κ * s)) ^ a :=
      Real.rpow_le_rpow_of_nonpos (by positivity) h1 hneg.le
    rw [Real.norm_eq_abs, abs_of_pos (Real.rpow_pos_of_pos hk _)]
    refine h2.trans (le_of_eq ?_)
    rw [Real.mul_rpow hc₁.le (Real.exp_pos _).le, ← Real.exp_mul]
    congr 2; ring
theorem wrong_slope_sq_integrable {D T : ℝ} {g K : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hp : Function.Periodic g T) (hx0 : 0 ≤ mean T g) (hx : mean T g < 1) (hD : 3 < D)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hpos : ∀ s, 0 < K s) : ¬ (IntegrableOn (fun s => (K s ^ (-eps (D - 2) (mean T g))) ^ 2 / K s) (Ici 0)) := by
  obtain ⟨c₁, c₂, hc₁, _, hb⟩ := K_bounds hT hg hp hK hpos
  exact slope_sq_integrable_gen (c₁ := c₁) (κ := 1 - mean T g)
    (continuous_iff_continuousAt.2 fun s => (hK s).continuousAt) hpos hc₁ (by linarith)
    (fun s _ => (hb s).1) (eps_gt_neg_half hx0 hx hD)
theorem wrong_diff_hom {n : ℝ} {g p m mP : ℝ → ℝ}
    (hmP : ∀ s, HasDerivAt mP ((1 - g s - n / 2) * mP s - n / 2 * p s) s)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) (s : ℝ) : ¬ (HasDerivAt (fun s => m s - mP s) ((1 - g s - n / 2) * (m s - mP s)) s) := by
  have := (hm s).sub (hmP s)
  convert this using 1; ring
theorem wrong_note_form (n g p m : ℝ) : ¬ (m - g * m - n / 2 * (p + m) = (1 - g - n / 2) * m - n / 2 * p) := by
  ring
theorem wrong_horizon_exponent {D T x : ℝ} {g p b K : ℝ → ℝ} (hT : 0 < T)
    (hg : Continuous g) (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T)
    (hbpos : ∀ s, 0 < b s) (hbper : Function.Periodic b T)
    (hbd : ∀ s, HasDerivAt b (b s * (2 * p s ^ 2 - g s)) s)
    (hK : ∀ s, HasDerivAt K (K s * (1 - g s)) s) (hKpos : ∀ s, 0 < K s)
    (hxdef : x = mean T (fun s => 2 * p s ^ 2)) (hx : x < 1) : ¬ (mean T g = x ∧ 0 ≤ x ∧
    (∃ q : ℝ → ℝ, Continuous q ∧ Function.Periodic q T ∧ (∀ s, 0 < q s) ∧
      ∀ s, K s = Real.exp ((1 - x) * s) * q s) ∧
    (∃ c₁ c₂ : ℝ, 0 < c₁ ∧ c₁ ≤ c₂ ∧ ∀ s, c₁ * Real.exp ((1 - x) * s) ≤ K s ∧
      K s ≤ c₂ * Real.exp ((1 - x) * s)) ∧
    1 + eps (D - 2) x = (D - 2) / (2 * (1 - x)) ∧
    (D ≠ 4 - 2 * x → ∃! mP : ℝ → ℝ, Function.Periodic mP T ∧
      ∀ s, HasDerivAt mP (mP s - g s * mP s - (D - 2) / 2 * (p s + mP s)) s) ∧
    (∀ m mP : ℝ → ℝ,
      (∀ s, HasDerivAt mP (mP s - g s * mP s - (D - 2) / 2 * (p s + mP s)) s) →
      (∀ s, HasDerivAt m (m s - g s * m s - (D - 2) / 2 * (p s + m s)) s) →
      (∃ s₀, m s₀ ≠ mP s₀) →
      (∃ a b : ℝ, 0 < a ∧ ∀ s, a ≤ |m s - mP s| * K s ^ eps (D - 2) x ∧
        |m s - mP s| * K s ^ eps (D - 2) x ≤ b) ∧
      ∀ δ : ℝ, (∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |m s - mP s| * K s ^ δ ∧
        |m s - mP s| * K s ^ δ ≤ b) → δ = eps (D - 2) x) ∧
    (eps (D - 2) x < 0 ↔ D < 4 - 2 * x) ∧ (eps (D - 2) x = 0 ↔ D = 4 - 2 * x) ∧
    (3 < D → -1 / 2 < eps (D - 2) x) ∧ (4 ≤ D → 0 ≤ eps (D - 2) x) ∧
    (4 ≤ D → (4 < D ∨ 0 < x) → 0 < eps (D - 2) x) ∧
    (3 < D → IntegrableOn (fun s => (K s ^ (-eps (D - 2) x)) ^ 2 / K s) (Ici 0))) := by
  have hmean : mean T g = x := by rw [hxdef]; exact mean_g_eq hg hpc hbpos hbper hbd
  have hx0 : 0 ≤ x := by rw [hxdef]; exact mean_nonneg hT
  have hforms : ∀ (n : ℝ) (m : ℝ → ℝ), (∀ s, HasDerivAt m (m s - g s * m s - n / 2 * (p s + m s)) s) →
      ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s := by
    intro n m h s
    have := h s
    rwa [note_form] at this
  refine ⟨hmean, hx0, ?_, ?_, one_add_eps hx, ?_, ?_, eps_neg_iff hx, eps_zero_iff hx,
    fun h3 => eps_gt_neg_half hx0 hx h3, fun h4 => eps_nonneg hx0 hx h4,
    fun h4 h5 => eps_pos hx0 hx h4 h5, fun h3 => ?_⟩
  · have := K_form hT hg hgp hK hKpos
    rwa [hmean] at this
  · have := K_bounds hT hg hgp hK hKpos
    rwa [hmean] at this
  · intro hD4
    have hlam : (D - 2) / 2 - 1 + mean T g ≠ 0 := by
      rw [hmean]; intro h; apply hD4; linarith
    have := periodic_unique (n := D - 2) hT hg hgp hpc hpp hlam
    obtain ⟨mP, ⟨hper, hsol⟩, huniq⟩ := this
    refine ⟨mP, ⟨hper, fun s => ?_⟩, fun m' ⟨hper', hsol'⟩ => huniq m' ⟨hper', hforms _ m' hsol'⟩⟩
    have := hsol s
    rwa [← note_form] at this
  · intro m mP hmP hm hfree
    have hmP' := hforms _ mP hmP
    have hm' := hforms _ m hm
    have hd := diff_hom hmP' hm'
    have hx' : mean T g < 1 := by rw [hmean]; exact hx
    have hfμ : ∃ s₀, m s₀ - mP s₀ ≠ 0 := hfree.imp fun s hs => sub_ne_zero.2 hs
    refine ⟨?_, fun δ hδ => ?_⟩
    · have := exponent_bounded hT hg hgp hx' hK hKpos hd hfμ
      rwa [hmean] at this
    · have := exponent_unique (δ := δ) hT hg hgp hx' hK hKpos hd hfμ hδ
      rwa [hmean] at this
  · have := slope_sq_integrable hT hg hgp (by rw [hmean]; exact hx0) (by rw [hmean]; exact hx) h3 hK hKpos
    rwa [hmean] at this
end
end DSS.HorizonExponent

-- HorizonPerturbed
namespace DSS.HorizonPerturbed
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent
noncomputable section
theorem wrong_ode_half {a y : ℝ → ℝ} (ha : Continuous a)
    (hy : ∀ s, 0 ≤ s → HasDerivWithinAt y (a s * y s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) : ¬ (y s = y 0 * Real.exp (∫ t in (0 : ℝ)..s, a t)) := by
  have hA : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, a t) (a s) s := fun s =>
    (ha.integral_hasStrictDerivAt 0 s).hasDerivAt
  set h : ℝ → ℝ := fun s => y s * Real.exp (-∫ t in (0 : ℝ)..s, a t) with hh
  have hd : ∀ x ∈ Ico 0 s, HasDerivWithinAt h 0 (Ici x) x := by
    intro x hx
    have h1 := ((hy x hx.1).mono (Ici_subset_Ici.2 hx.1)).mul ((hA x).neg.exp.hasDerivWithinAt (s := Ici x))
    convert h1 using 1
    ring
  have hc : ContinuousOn h (Icc 0 s) := by
    intro x hx
    have h1 := (hy x hx.1).continuousWithinAt.mono (fun z (hz : z ∈ Icc (0 : ℝ) s) => (hz.1 : (0 : ℝ) ≤ z))
    have h2 : Continuous (fun s => Real.exp (-∫ t in (0 : ℝ)..s, a t)) :=
      Real.continuous_exp.comp (continuous_iff_continuousAt.2 fun s => (hA s).continuousAt).neg
    exact h1.mul h2.continuousWithinAt
  have := constant_of_has_deriv_right_zero hc hd s ⟨hs, le_rfl⟩
  simp only [hh, intervalIntegral.integral_same, neg_zero, Real.exp_zero, mul_one] at this
  have h2 : y s * Real.exp (-∫ t in (0 : ℝ)..s, a t) * Real.exp (∫ t in (0 : ℝ)..s, a t) = y s := by
    rw [mul_assoc, ← Real.exp_add]; simp
  rw [← h2, this]
theorem wrong_int_abs_le {δ : ℝ → ℝ} (hδ : IntegrableOn δ (Ici 0)) {s : ℝ} (hs : 0 ≤ s) : ¬ (|∫ t in (0 : ℝ)..s, δ t| ≤ ∫ t in Ici (0 : ℝ), |δ t|) := by
  have h1 : |∫ t in (0 : ℝ)..s, δ t| ≤ ∫ t in (0 : ℝ)..s, |δ t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have hI : IntegrableOn (fun t => |δ t|) (Ici 0) := hδ.abs
  have h2 : ∫ t in (0 : ℝ)..s, |δ t| = ∫ t in Ioc (0 : ℝ) s, |δ t| :=
    intervalIntegral.integral_of_le hs
  have h3 : ∫ t in Ioc (0 : ℝ) s, |δ t| ≤ ∫ t in Ici (0 : ℝ), |δ t| :=
    setIntegral_mono_set hI (Filter.Eventually.of_forall fun t => abs_nonneg _)
      (Filter.Eventually.of_forall (fun t ht => (Ioc_subset_Icc_self.trans Icc_subset_Ici_self) ht))
  linarith
theorem wrong_int_pert {g e : ℝ → ℝ} (hg : Continuous g) (he : Continuous e) (c s : ℝ) : ¬ (∫ t in (0 : ℝ)..s, (c - g t + e t) = c * s - Phi g s + ∫ t in (0 : ℝ)..s, e t) := by
  have h1 : Continuous fun t => c - g t := by fun_prop
  rw [intervalIntegral.integral_add (h1.intervalIntegrable _ _) (he.intervalIntegrable _ _),
    integral_c_sub hg]
theorem wrong_perturbed_form {T n : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0)
    (δ' : ℝ) : ¬ (∃ C M : ℝ, 0 < C ∧ ∃ W : ℝ → ℝ, (∀ s, 0 ≤ s → |W s| ≤ M) ∧
      ∀ s, 0 ≤ s → |μ s| * K s ^ δ' =
        C * Real.exp (((1 - mean T g) * (δ' - eps n (mean T g))) * s) * Real.exp (W s)) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hgp
  set L : ℝ := ∫ t in Ici (0 : ℝ), |δ t|
  set L₂ : ℝ := ∫ t in Ici (0 : ℝ), |δ₂ t|
  have hfK : ∀ s, 0 ≤ s → K s = K 0 * Real.exp ((1 - mean T g) * s + (-Pf T g s + ∫ t in (0 : ℝ)..s, δ₂ t)) := by
    intro s hs
    have h := ode_half (a := fun s => 1 - g s + δ₂ s) (by fun_prop)
      (fun s hs => by rw [mul_comm]; exact hK s hs) hs
    rw [h, int_pert hg hδ₂c]
    congr 2
    unfold Pf; ring
  have hfμ : ∀ s, 0 ≤ s → μ s = μ 0 * Real.exp ((1 - n / 2 - mean T g) * s + (-Pf T g s + ∫ t in (0 : ℝ)..s, δ t)) := by
    intro s hs
    have h := ode_half (a := fun s => 1 - g s - n / 2 + δ s) (by fun_prop) hμ hs
    have e : ∀ t, 1 - g t - n / 2 + δ t = (1 - n / 2) - g t + δ t := fun t => by ring
    simp_rw [e] at h
    rw [h, int_pert hg hδc]
    congr 2
    unfold Pf; ring
  refine ⟨|μ 0| * K 0 ^ δ', |1 + δ'| * B + L + |δ'| * L₂, by have := abs_pos.2 hμ0; positivity,
    fun s => -(1 + δ') * Pf T g s + (∫ t in (0 : ℝ)..s, δ t) + δ' * ∫ t in (0 : ℝ)..s, δ₂ t, ?_, ?_⟩
  · intro s hs
    have h1 := int_abs_le hδ hs
    have h2 := int_abs_le hδ₂ hs
    have h3 : |(-(1 + δ') * Pf T g s)| ≤ |1 + δ'| * B := by
      rw [abs_mul, abs_neg]; exact mul_le_mul_of_nonneg_left (hB s) (abs_nonneg _)
    have h4 : |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| ≤ |δ'| * L₂ := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
    calc _ ≤ |(-(1 + δ') * Pf T g s) + (∫ t in (0 : ℝ)..s, δ t)| + |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| := abs_add_le _ _
      _ ≤ |(-(1 + δ') * Pf T g s)| + |(∫ t in (0 : ℝ)..s, δ t)| + |δ' * ∫ t in (0 : ℝ)..s, δ₂ t| := by
          gcongr; exact abs_add_le _ _
      _ ≤ _ := by linarith
  · intro s hs
    rw [hfμ s hs, hfK s hs, abs_mul_rpow hK0]
    have h := lam_eq (n := n) (δ := δ') hx
    rw [mul_assoc _ (Real.exp _), ← Real.exp_add]
    congr 2
    linear_combination s * h
theorem wrong_perturbed_bounded {T n : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0) : ¬ (∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ eps n (mean T g) ∧
      |μ s| * K s ^ eps n (mean T g) ≤ b) := by
  obtain ⟨C, M, hC, W, hW, hF⟩ :=
    perturbed_form hT hg hgp hx hδc hδ hδ₂c hδ₂ hK hK0 hμ hμ0 (eps n (mean T g))
  obtain ⟨a, b, ha, hab⟩ := rate_bounded (S := Ici 0) hC (W := W) (F := fun s => |μ s| * K s ^ eps n (mean T g))
    (fun s hs => hW s hs) (lam := ((1 - mean T g) * (eps n (mean T g) - eps n (mean T g)))) (by simp)
    (fun s hs => hF s hs)
  exact ⟨a, b, ha, fun s hs => hab s hs⟩
theorem wrong_perturbed_unique {T n δ' : ℝ} {g δ δ₂ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hδ₂c : Continuous δ₂) (hδ₂ : IntegrableOn δ₂ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s + δ₂ s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0)
    (hb : ∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ δ' ∧ |μ s| * K s ^ δ' ≤ b) : ¬ (δ' = eps n (mean T g)) := by
  obtain ⟨C, M, hC, W, hW, hF⟩ :=
    perturbed_form hT hg hgp hx hδc hδ hδ₂c hδ₂ hK hK0 hμ hμ0 δ'
  have hz := rate_zero hC (W := W) (F := fun s => |μ s| * K s ^ δ') hW hF hb
  have h1 : 0 < 1 - mean T g := by linarith
  have := (mul_eq_zero.1 hz).resolve_left h1.ne'
  linarith
theorem wrong_perturbed_bounded_K {T n : ℝ} {g δ K μ : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hx : mean T g < 1) (hδc : Continuous δ) (hδ : IntegrableOn δ (Ici 0))
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hμ : ∀ s, 0 ≤ s → HasDerivWithinAt μ ((1 - g s - n / 2 + δ s) * μ s) (Ici 0) s) (hμ0 : μ 0 ≠ 0) : ¬ (∃ a b : ℝ, 0 < a ∧ ∀ s, 0 ≤ s → a ≤ |μ s| * K s ^ eps n (mean T g) ∧
      |μ s| * K s ^ eps n (mean T g) ≤ b) :=
  perturbed_bounded (δ₂ := fun _ => 0) hT hg hgp hx hδc hδ continuous_const
    (integrableOn_zero) (fun s hs => by simpa using hK s hs) hK0 hμ hμ0
end
end DSS.HorizonPerturbed

