import DSS.LemmaB6PPower
import DSS.LemmaB6P

/-!
# Lemma B6′, part (c): the solution and its bounds (#1135, FORMAL.md row 15)
-/

open Real Set MeasureTheory

noncomputable section

namespace DSS.LemmaB6PSolve

open DSS.LemmaB6P DSS.LemmaB6PVolterra DSS.LemmaB6PTransport DSS.LemmaB6PPower

section solve

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W] [NormedSpace ℝ W]

omit [NormedSpace ℝ V] in
/-- A function continuous on (0, t] and dominated there by an integrable g is integrable on [0, t]. -/
theorem intervalIntegrable_of_bound {f : ℝ → V} {g : ℝ → ℝ} {t : ℝ} (ht : 0 ≤ t)
    (hf : ContinuousOn f (Ioc 0 t)) (hfb : ∀ s ∈ Ioc 0 t, ‖f s‖ ≤ g s) (hg : IntervalIntegrable g volume 0 t) :
    IntervalIntegrable f volume 0 t := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ht] at hg ⊢
  exact hg.mono' (hf.aestronglyMeasurable measurableSet_Ioc) (ae_restrict_of_forall_mem measurableSet_Ioc hfb)

/-- Step 2's inner integral: ‖G(s)‖ ≤ βe^{nψ(s)}s^a and ‖y‖ ≤ m give ‖∫₀^τ G y‖ ≤ βm e^{nψ(τ)}τ^(a+1)/(n/2 + a + 1). -/
theorem integral_G {G : ℝ → V →L[ℝ] W} {y : ℝ → V} {n a β T τ m : ℝ} (hn : 0 ≤ n) (ha : 0 ≤ a) (hβ : 0 ≤ β)
    (hT1 : T < 1) (hG : ContinuousOn G (Ioc 0 T))
    (hGb : ∀ s ∈ Ioc 0 T, ‖G s‖ ≤ β * (Real.exp (n * psi s) * s ^ a))
    (hτ : τ ∈ Ioc 0 T) (hy : ContinuousOn y (Ioc 0 τ)) (hyb : ∀ s ∈ Ioc 0 τ, ‖y s‖ ≤ m) :
    IntervalIntegrable (fun s => G s (y s)) volume 0 τ ∧
      ‖∫ s in (0)..τ, G s (y s)‖ ≤ β * m * (Real.exp (n * psi τ) * τ ^ (a + 1) / (n / 2 + a + 1)) := by
  have hτ1 : τ < 1 := lt_of_le_of_lt hτ.2 hT1
  have hm : 0 ≤ m := (norm_nonneg _).trans (hyb τ ⟨hτ.1, le_rfl⟩)
  have hsub : Ioc 0 τ ⊆ Ioc 0 T := Ioc_subset_Ioc_right hτ.2
  have hwc : ContinuousOn (wt n a) (Icc 0 τ) := continuousOn_wt (by linarith) hτ1
  have hwi : IntervalIntegrable (fun s => β * m * wt n a s) volume 0 τ :=
    (hwc.intervalIntegrable_of_Icc hτ.1.le).const_mul _
  have hb : ∀ s ∈ Ioc 0 τ, ‖G s (y s)‖ ≤ β * m * wt n a s := by
    intro s hs
    rw [wt_eq n a hs.1 (lt_of_le_of_lt hs.2 hτ1)]
    calc ‖G s (y s)‖ ≤ ‖G s‖ * ‖y s‖ := (G s).le_opNorm _
      _ ≤ β * (Real.exp (n * psi s) * s ^ a) * m :=
          mul_le_mul (hGb s (hsub hs)) (hyb s hs) (norm_nonneg _) ((norm_nonneg _).trans (hGb s (hsub hs)))
      _ = β * m * (Real.exp (n * psi s) * s ^ a) := by ring
  refine ⟨intervalIntegrable_of_bound hτ.1.le ((hG.mono hsub).clm_apply hy) hb hwi, ?_⟩
  have h1 := intervalIntegral.norm_integral_le_of_norm_le hτ.1.le
    (Filter.Eventually.of_forall fun s hs => hb s hs) hwi
  rw [intervalIntegral.integral_const_mul] at h1
  have h2 := laplace hn (by linarith : 0 ≤ n / 2 + a) hτ.1.le hτ1
  rw [wt_eq n (a + 1) hτ.1 hτ1] at h2
  exact h1.trans (mul_le_mul_of_nonneg_left h2 (mul_nonneg hβ hm))

/-- With ‖A(τ)‖ ≤ αe^{−nψ(τ)}τ^(−(a+ρ)) the weights cancel: ‖A(τ)∫₀^τ G y‖ ≤ αβT^(1−ρ)m/(n/2 + a + 1). -/
theorem norm_AG {A : ℝ → W →L[ℝ] V} {G : ℝ → V →L[ℝ] W} {y : ℝ → V} {n a ρ α β T τ m : ℝ} (hn : 0 ≤ n)
    (ha : 0 ≤ a) (hρ : ρ < 1) (hα : 0 ≤ α) (hβ : 0 ≤ β) (hT1 : T < 1) (hG : ContinuousOn G (Ioc 0 T))
    (hAb : ∀ τ ∈ Ioc 0 T, ‖A τ‖ ≤ α * (Real.exp (n * psi τ))⁻¹ * τ ^ (-(a + ρ)))
    (hGb : ∀ s ∈ Ioc 0 T, ‖G s‖ ≤ β * (Real.exp (n * psi s) * s ^ a))
    (hτ : τ ∈ Ioc 0 T) (hy : ContinuousOn y (Ioc 0 τ)) (hyb : ∀ s ∈ Ioc 0 τ, ‖y s‖ ≤ m) :
    ‖A τ (∫ s in (0)..τ, G s (y s))‖ ≤ α * β * T ^ (1 - ρ) / (n / 2 + a + 1) * m := by
  obtain ⟨-, hI⟩ := integral_G hn ha hβ hT1 hG hGb hτ hy hyb
  have hm : 0 ≤ m := (norm_nonneg _).trans (hyb τ ⟨hτ.1, le_rfl⟩)
  have hE : Real.exp (n * psi τ) ≠ 0 := (Real.exp_pos _).ne'
  have hD : 0 < n / 2 + a + 1 := by linarith
  have hpow : τ ^ (-(a + ρ)) * τ ^ (a + 1) = τ ^ (1 - ρ) := by
    rw [← Real.rpow_add hτ.1]
    ring_nf
  have hTρ : τ ^ (1 - ρ) ≤ T ^ (1 - ρ) := Real.rpow_le_rpow hτ.1.le hτ.2 (by linarith)
  calc ‖A τ (∫ s in (0)..τ, G s (y s))‖ ≤ ‖A τ‖ * ‖∫ s in (0)..τ, G s (y s)‖ := (A τ).le_opNorm _
    _ ≤ α * (Real.exp (n * psi τ))⁻¹ * τ ^ (-(a + ρ)) *
          (β * m * (Real.exp (n * psi τ) * τ ^ (a + 1) / (n / 2 + a + 1))) :=
        mul_le_mul (hAb τ hτ) hI (norm_nonneg _) ((norm_nonneg _).trans (hAb τ hτ))
    _ = α * β * (τ ^ (-(a + ρ)) * τ ^ (a + 1)) / (n / 2 + a + 1) * m *
          ((Real.exp (n * psi τ))⁻¹ * Real.exp (n * psi τ)) := by ring
    _ = α * β * τ ^ (1 - ρ) / (n / 2 + a + 1) * m := by rw [inv_mul_cancel₀ hE, mul_one, hpow]
    _ ≤ α * β * T ^ (1 - ρ) / (n / 2 + a + 1) * m :=
        mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hTρ
          (mul_nonneg hα hβ)) hD.le) hm

/-- ∫₀^τ G(s)(k + x(s))ds. -/
def gint (G : ℝ → V →L[ℝ] W) (k : V) (x : ℝ → V) (τ : ℝ) : W := ∫ s in (0)..τ, G s (k + x s)

/-- The Volterra map of step 4: (Φx)(t) = ∫₀ᵗ A(τ)∫₀^τ G(s)(k + x(s))ds dτ. -/
def phi (A : ℝ → W →L[ℝ] V) (G : ℝ → V →L[ℝ] W) (k : V) (x : ℝ → V) (t : ℝ) : V :=
  ∫ τ in (0)..t, A τ (gint G k x τ)

/-- Step 4: r = Φr has a continuous solution on [0, T] with r(0) = 0, r′ = A∫₀^τ G(k + r), and
‖r(t)‖ ≤ ‖k‖(e^{Kt} − 1), K = αβT^(1−ρ)/(n/2 + a + 1). -/
theorem solve_r [CompleteSpace V] {A : ℝ → W →L[ℝ] V} {G : ℝ → V →L[ℝ] W} {n a ρ α β T : ℝ} (k : V)
    (hn : 0 ≤ n) (ha : 0 ≤ a) (hρ : ρ < 1) (hα : 0 ≤ α) (hβ : 0 ≤ β) (hT0 : 0 < T) (hT1 : T < 1)
    (hA : ContinuousOn A (Ioc 0 T)) (hG : ContinuousOn G (Ioc 0 T))
    (hAb : ∀ τ ∈ Ioc 0 T, ‖A τ‖ ≤ α * (Real.exp (n * psi τ))⁻¹ * τ ^ (-(a + ρ)))
    (hGb : ∀ s ∈ Ioc 0 T, ‖G s‖ ≤ β * (Real.exp (n * psi s) * s ^ a)) :
    ∃ r : ℝ → V, ContinuousOn r (Icc 0 T) ∧ r 0 = 0 ∧
      (∀ t ∈ Ioo 0 T, HasDerivAt r (A t (gint G k r t)) t) ∧
      ∀ t ∈ Icc 0 T, ‖r t‖ ≤ ‖k‖ * (Real.exp (α * β * T ^ (1 - ρ) / (n / 2 + a + 1) * t) - 1) := by
  set K := α * β * T ^ (1 - ρ) / (n / 2 + a + 1) with hK
  have hK0 : 0 ≤ K :=
    div_nonneg (mul_nonneg (mul_nonneg hα hβ) (Real.rpow_nonneg hT0.le _)) (by linarith)
  have hsubI : ∀ τ ∈ Ioc 0 T, Ioc 0 τ ⊆ Icc 0 T := fun τ hτ s hs => ⟨hs.1.le, hs.2.trans hτ.2⟩
  have hky : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ∀ τ ∈ Ioc 0 T,
      ContinuousOn (fun s => k + x s) (Ioc 0 τ) := fun x hx τ hτ =>
    (continuousOn_const.add hx).mono (hsubI τ hτ)
  have hfb : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ∀ τ ∈ Ioc 0 T, ∀ m, (∀ s ∈ Ioc 0 τ, ‖x s‖ ≤ m) →
      ‖A τ (gint G k x τ)‖ ≤ K * (‖k‖ + m) := fun x hx τ hτ m hm =>
    norm_AG hn ha hρ hα hβ hT1 hG hAb hGb hτ (hky x hx τ hτ)
      (fun s hs => (norm_add_le _ _).trans (add_le_add_right (hm s hs) _))
  have hin : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ∀ τ ∈ Ioc 0 T,
      IntervalIntegrable (fun s => G s (k + x s)) volume 0 τ := by
    intro x hx τ hτ
    obtain ⟨Mx, hMx⟩ := isCompact_Icc.exists_bound_of_continuousOn hx
    exact (integral_G hn ha hβ hT1 hG hGb hτ (hky x hx τ hτ) (m := ‖k‖ + Mx)
      (fun s hs => (norm_add_le _ _).trans (add_le_add_right (hMx s (hsubI τ hτ hs)) _))).1
  have hinc : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ContinuousOn (gint G k x) (Icc 0 T) := by
    intro x hx
    have h := intervalIntegral.continuousOn_primitive_interval' (hin x hx T ⟨hT0, le_rfl⟩) left_mem_uIcc
    rwa [uIcc_of_le hT0.le] at h
  have hfc : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ContinuousOn (fun τ => A τ (gint G k x τ)) (Ioc 0 T) :=
    fun x hx => hA.clm_apply ((hinc x hx).mono Ioc_subset_Icc_self)
  have hfi : ∀ x : ℝ → V, ContinuousOn x (Icc 0 T) → ∀ t ∈ Icc 0 T,
      IntervalIntegrable (fun τ => A τ (gint G k x τ)) volume 0 t := by
    intro x hx t ht
    obtain ⟨Mx, hMx⟩ := isCompact_Icc.exists_bound_of_continuousOn hx
    exact intervalIntegrable_of_bound ht.1 ((hfc x hx).mono (Ioc_subset_Ioc_right ht.2))
      (g := fun _ => K * (‖k‖ + Mx)) (fun τ hτ => hfb x hx τ ⟨hτ.1, hτ.2.trans ht.2⟩ Mx
        (fun s hs => hMx s ⟨hs.1.le, hs.2.trans (hτ.2.trans ht.2)⟩)) intervalIntegrable_const
  have hcont : ∀ x, ContinuousOn x (Icc 0 T) → ContinuousOn (phi A G k x) (Icc 0 T) := by
    intro x hx
    have h := intervalIntegral.continuousOn_primitive_interval' (hfi x hx T ⟨hT0.le, le_rfl⟩) left_mem_uIcc
    rwa [uIcc_of_le hT0.le] at h
  have hlip : ∀ x y : ℝ → V, ∀ B : ℝ → ℝ, ContinuousOn x (Icc 0 T) → ContinuousOn y (Icc 0 T) →
      ContinuousOn B (Icc 0 T) → MonotoneOn B (Icc 0 T) → (∀ s ∈ Icc 0 T, ‖x s - y s‖ ≤ B s) →
      ∀ t ∈ Icc 0 T, ‖phi A G k x t - phi A G k y t‖ ≤ ∫ τ in (0)..t, K * τ ^ (-(0 : ℝ)) * B τ := by
    intro x y B hx hy hB hBm hxy t ht
    simp only [neg_zero, Real.rpow_zero, mul_one]
    have hBi : IntervalIntegrable (fun τ => K * B τ) volume 0 t :=
      ((hB.mono (Icc_subset_Icc_right ht.2)).intervalIntegrable_of_Icc ht.1).const_mul K
    rw [phi, phi, ← intervalIntegral.integral_sub (hfi x hx t ht) (hfi y hy t ht)]
    refine intervalIntegral.norm_integral_le_of_norm_le ht.1 (Filter.Eventually.of_forall fun τ hτ => ?_) hBi
    have hτ' : τ ∈ Ioc 0 T := ⟨hτ.1, hτ.2.trans ht.2⟩
    have heq : A τ (gint G k x τ) - A τ (gint G k y τ) = A τ (∫ s in (0)..τ, G s (x s - y s)) := by
      rw [gint, gint, ← map_sub, ← intervalIntegral.integral_sub (hin x hx τ hτ') (hin y hy τ hτ')]
      simp only [← map_sub, add_sub_add_left_eq_sub]
    rw [heq]
    have h := norm_AG (y := fun s => x s - y s) (m := B τ) hn ha hρ hα hβ hT1 hG hAb hGb hτ'
      ((hx.sub hy).mono (hsubI τ hτ'))
      (fun s hs => (hxy s (hsubI τ hτ' hs)).trans (hBm (hsubI τ hτ' hs) ⟨hτ'.1.le, hτ'.2⟩ hs.2))
    exact h
  have hM : ∀ t ∈ Icc 0 T, ‖phi A G k 0 t‖ ≤ K * ‖k‖ * T := by
    intro t ht
    have h := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := t) (C := K * (‖k‖ + 0))
      (f := fun τ => A τ (gint G k 0 τ)) (fun τ hτ => by
        rw [uIoc_of_le ht.1] at hτ
        exact hfb 0 continuousOn_const τ ⟨hτ.1, hτ.2.trans ht.2⟩ 0 (fun s _ => by simp))
    rw [sub_zero, abs_of_nonneg ht.1, add_zero] at h
    exact h.trans (mul_le_mul_of_nonneg_left ht.2 (mul_nonneg hK0 (norm_nonneg _)))
  obtain ⟨r, hrc, hrfix, -⟩ := volterra (Φ := phi A G k) (M := K * ‖k‖ * T) hT0.le hK0
    (by norm_num : (0 : ℝ) < 1) hcont hlip hM
  have hr0 : r 0 = 0 := by
    rw [← hrfix 0 ⟨le_rfl, hT0.le⟩, phi, intervalIntegral.integral_same]
  have hd : ∀ t ∈ Ioo 0 T, HasDerivAt r (A t (gint G k r t)) t := by
    intro t ht
    have hIoo := (hfc r hrc).mono (Ioo_subset_Ioc_self : Ioo (0 : ℝ) T ⊆ Ioc 0 T)
    have h := intervalIntegral.integral_hasDerivAt_right (hfi r hrc t ⟨ht.1.le, ht.2.le⟩)
      (hIoo.stronglyMeasurableAtFilter isOpen_Ioo t ht) (hIoo.continuousAt (Ioo_mem_nhds ht.1 ht.2))
    refine h.congr_of_eventuallyEq ?_
    filter_upwards [Ioo_mem_nhds ht.1 ht.2] with s hs
    exact (hrfix s ⟨hs.1.le, hs.2.le⟩).symm
  refine ⟨r, hrc, hr0, hd, ?_⟩
  exact gronwall_history (norm_nonneg k) hK0 hrc hr0 hd
    (fun τ hτ M hM => hfb r hrc τ ⟨hτ.1, hτ.2.le⟩ M hM)

end solve

end DSS.LemmaB6PSolve
