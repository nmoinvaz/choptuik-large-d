import DSS.LemmaB6PPower
import DSS.LemmaB6P

/-!
# Lemma B6′, part (c): the solution and its bounds (#1135, FORMAL.md row 15)

With U from `transport` and the slow propagator Y (`transport` with 𝓣₀ = 0, `trivialFamily`), the system
t a′ = (nℓ + 𝓣₀ + t𝓣₁)a + t𝓠v, v′ = 𝓡a + 𝓢v becomes, for a = e^{nψ}U(k + r) and v = Y∫₀ᵗ G(k + r),
r′ = A∫₀ᵗ G(k + r) with A = e^{−nψ}U⁻¹𝓠Y and G = e^{nψ}Y⁻¹𝓡U.

- `integral_G`, `norm_AG`: ‖G(s)‖ ≤ βe^{nψ(s)}s^a and ‖A(τ)‖ ≤ αe^{−nψ(τ)}τ^(−(a+ρ)) give
  ‖A(τ)∫₀^τ G y‖ ≤ αβT^(1−ρ)‖y‖/(n/2 + a + 1), by `laplace`. The weights e^{±nψ} cancel; no s^(−ρ) form is needed.
- `solve_r`: r = ∫₀ᵗ A∫₀^τ G(k + r) has a continuous solution with r(0) = 0 (part (a) with ρ = 0), and
  ‖r(t)‖ ≤ ‖k‖(e^{Kt} − 1), K = αβT^(1−ρ)/(n/2 + a + 1), by `gronwall_history`.
- `lemmaB6P_full`: the system holds exactly, U is a fundamental solution with t^{−𝓣₀}U = I + O(t^(1−ρ)), and
  ‖r‖ ≤ C‖k‖/n, ‖v‖ ≤ Ce^{nψ}t‖k‖/n, with one C for every n ≥ 1, k and 𝓣₁, 𝓠, 𝓡, 𝓢 within B.

Control, a false statement proved false: `control_frobenius_order`, U = t^{𝓣₀}(I + O(t)) for 𝓣₀ = diag(0, ρ),
𝓣₁ = E₂₁; `frobenius_order_attained` shows the same system meets the order t^(1−ρ).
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

section full

variable {Ws : Type*} [NormedAddCommGroup Ws] [NormedSpace ℝ Ws]

/-- t^0 = I as a `PowerFamily`: the slow components' propagator is `transport` with 𝓣₀ = 0. -/
def trivialFamily : PowerFamily (0 : Ws →L[ℝ] Ws) 0 0 1 where
  pw _ := 1
  pwi _ := 1
  deriv t _ := (hasDerivAt_const t (1 : Ws →L[ℝ] Ws)).congr_deriv (by simp)
  cont_inv := continuousOn_const
  inv_left _ _ := by ext; simp
  inv_right _ _ := by ext; simp
  norm_pw _ _ := by simpa using norm_one_le
  norm_pwi _ _ := by simpa using norm_one_le

variable [FiniteDimensional ℝ Ws]
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [FiniteDimensional ℂ V]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Lemma B6′: for 𝓣₀ = Σλᵢ Pᵢ with a ≤ Re λᵢ ≤ a + ρ, ρ < 1, and 𝓣₁, 𝓠, 𝓡, 𝓢 continuous and bounded by B
on [0, T], the system t a′ = (nℓ + 𝓣₀ + t𝓣₁)a + t𝓠v, v′ = 𝓡a + 𝓢v has the solution a = e^{nψ}U(k + r), with
U = t^{𝓣₀}(I + O(t^(1−ρ))) a fundamental solution of tU′ = (𝓣₀ + t𝓣₁)U, r(0) = 0, ‖r‖ ≤ C‖k‖/n and
‖v‖ ≤ Ce^{nψ}t‖k‖/n. One C serves every n ≥ 1, every k and every 𝓣₁, 𝓠, 𝓡, 𝓢 within B. -/
theorem lemmaB6P_full {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) {a ρ B T : ℝ} (hμ : ∀ i, a ≤ (μ i).re ∧ (μ i).re ≤ a + ρ) (ha : 0 ≤ a)
    (hρ : ρ < 1) (hB : 0 ≤ B) (hT0 : 0 < T) (hT1 : T < 1) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ n : ℝ, 1 ≤ n → ∀ (T1 : ℝ → V →L[ℝ] V) (Q : ℝ → Ws →L[ℝ] V) (R : ℝ → V →L[ℝ] Ws)
      (S : ℝ → Ws →L[ℝ] Ws), ContinuousOn T1 (Icc 0 T) → ContinuousOn Q (Icc 0 T) →
      ContinuousOn R (Icc 0 T) → ContinuousOn S (Icc 0 T) →
      (∀ s ∈ Icc 0 T, ‖T1 s‖ ≤ B ∧ ‖Q s‖ ≤ B ∧ ‖R s‖ ≤ B ∧ ‖S s‖ ≤ B) →
      ∀ k : V, ∃ (U : ℝ → V →L[ℝ] V) (r : ℝ → V) (v : ℝ → Ws),
        (∀ t ∈ Ioo 0 T, HasDerivAt U (t⁻¹ • (gen μ P + t • T1 t).comp (U t)) t) ∧
        (∀ t ∈ Ioc 0 T, ∃ Ui : V →L[ℝ] V, (U t).comp Ui = 1 ∧ Ui.comp (U t) = 1) ∧
        (∀ t ∈ Ioc 0 T, ‖(pw (-μ) P t).comp (U t) - 1‖ ≤ C * t ^ (1 - ρ)) ∧
        (∀ t ∈ Ioo 0 T, ∃ a' v', HasDerivAt (fun s => Real.exp (n * psi s) • U s (k + r s)) a' t ∧
          HasDerivAt v v' t ∧
          t • a' = (n * ell t) • (Real.exp (n * psi t) • U t (k + r t)) +
            (gen μ P + t • T1 t) (Real.exp (n * psi t) • U t (k + r t)) + t • Q t (v t) ∧
          v' = R t (Real.exp (n * psi t) • U t (k + r t)) + S t (v t)) ∧
        ContinuousOn r (Icc 0 T) ∧ r 0 = 0 ∧ (∀ t ∈ Icc 0 T, ‖r t‖ ≤ C * ‖k‖ / n) ∧
        ∀ t ∈ Ioc 0 T, ‖v t‖ ≤ C * Real.exp (n * psi t) * t * ‖k‖ / n := by
  set κ := ∑ i, ‖P i‖ with hκ
  have hκ0 : 0 ≤ κ := Finset.sum_nonneg fun i _ => norm_nonneg _
  set bU := bw (κ ^ 2 * B) ρ T with hbU
  set bY := bw (1 ^ 2 * B) 0 T with hbY
  have hbU0 : 0 ≤ bU := (bw_pos _ _ _).le
  have hbY0 : 0 ≤ bY := (bw_pos _ _ _).le
  set CU := 2 * bU * κ with hCU
  set CY := 2 * bY * 1 with hCY
  have hCU0 : 0 ≤ CU := by positivity
  have hCY0 : 0 ≤ CY := by positivity
  set γ := CU * B * CY with hγ
  have hγ0 : 0 ≤ γ := by positivity
  have hTρ0 : 0 ≤ T ^ (1 - ρ) := Real.rpow_nonneg hT0.le _
  set z := 2 * (γ * γ * T ^ (1 - ρ)) * T with hz
  have hz0 : 0 ≤ z := by positivity
  set Cr := z * Real.exp z with hCr
  have hCr0 : 0 ≤ Cr := by positivity
  set Cv := 2 * CY * γ * (1 + Cr) with hCv
  have hCv0 : 0 ≤ Cv := by positivity
  have h1ρ : 0 < 1 - ρ := by linarith
  set C1 := 2 * bU * (κ ^ 2 * B) / (1 - ρ) with hC1
  have hC10 : 0 ≤ C1 := by positivity
  refine ⟨C1 + Cr + Cv, by positivity, ?_⟩
  intro n hn T1 Q R S hT1c hQc hRc hSc hb k
  have : CompleteSpace V := FiniteDimensional.complete ℂ V
  have hn0 : 0 ≤ n := by linarith
  obtain ⟨U, Uinv, hUc, hUic, hUinv, hUd, hUb, hUib, hUs⟩ :=
    transport (powerFamily μ P hP hI hμ) (T1 := T1) hρ hB hT0 hT1.le hT1c (fun s hs => (hb s hs).1)
  obtain ⟨Y, Yinv, hYc, hYic, hYinv, hYd, hYb, hYib, -⟩ :=
    transport (trivialFamily (Ws := Ws)) (T1 := S) (by norm_num : (0 : ℝ) < 1) hB hT0 hT1.le hSc
      (fun s hs => (hb s hs).2.2.2)
  have hYb' : ∀ s ∈ Ioc 0 T, ‖Y s‖ ≤ CY := fun s hs => by
    have h := hYb s hs
    rwa [Real.rpow_zero, mul_one] at h
  have hYib' : ∀ s ∈ Ioc 0 T, ‖Yinv s‖ ≤ CY := fun s hs => by
    have h := hYib s hs
    rwa [add_zero, neg_zero, Real.rpow_zero, mul_one] at h
  -- Step 4's kernels: r′ = A ∫ G (k + r), with v = Y ∫ G (k + r).
  let A : ℝ → Ws →L[ℝ] V := fun τ => (Real.exp (n * psi τ))⁻¹ • (Uinv τ).comp ((Q τ).comp (Y τ))
  let G : ℝ → V →L[ℝ] Ws := fun s => Real.exp (n * psi s) • (Yinv s).comp ((R s).comp (U s))
  have hEc : ContinuousOn (fun s => Real.exp (n * psi s)) (Ioc 0 T) := fun s hs =>
    (hasDerivAt_exp_npsi n hs.1 (lt_of_le_of_lt hs.2 hT1)).continuousAt.continuousWithinAt
  have hAc : ContinuousOn A (Ioc 0 T) :=
    (hEc.inv₀ fun s _ => (Real.exp_pos _).ne').smul (hUic.clm_comp ((hQc.mono Ioc_subset_Icc_self).clm_comp hYc))
  have hGc : ContinuousOn G (Ioc 0 T) := hEc.smul (hYic.clm_comp ((hRc.mono Ioc_subset_Icc_self).clm_comp hUc))
  have hAb : ∀ τ ∈ Ioc 0 T, ‖A τ‖ ≤ γ * (Real.exp (n * psi τ))⁻¹ * τ ^ (-(a + ρ)) := by
    intro τ hτ
    have hp : 0 ≤ τ ^ (-(a + ρ)) := Real.rpow_nonneg hτ.1.le _
    have hEi : 0 < (Real.exp (n * psi τ))⁻¹ := inv_pos.2 (Real.exp_pos _)
    calc ‖A τ‖ ≤ (Real.exp (n * psi τ))⁻¹ * (‖Uinv τ‖ * (‖Q τ‖ * ‖Y τ‖)) := by
          change ‖(Real.exp (n * psi τ))⁻¹ • (Uinv τ).comp ((Q τ).comp (Y τ))‖ ≤ _
          rw [norm_smul, Real.norm_eq_abs, abs_of_pos hEi]
          exact mul_le_mul_of_nonneg_left ((ContinuousLinearMap.opNorm_comp_le _ _).trans
            (mul_le_mul_of_nonneg_left (ContinuousLinearMap.opNorm_comp_le _ _) (norm_nonneg _))) hEi.le
      _ ≤ (Real.exp (n * psi τ))⁻¹ * (CU * τ ^ (-(a + ρ)) * (B * CY)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul (hUib τ hτ)
            (mul_le_mul (hb τ (Ioc_subset_Icc_self hτ)).2.1 (hYb' τ hτ) (norm_nonneg _) hB)
            (by positivity) (mul_nonneg hCU0 hp)) hEi.le
      _ = γ * (Real.exp (n * psi τ))⁻¹ * τ ^ (-(a + ρ)) := by rw [hγ]; ring
  have hGb : ∀ s ∈ Ioc 0 T, ‖G s‖ ≤ γ * (Real.exp (n * psi s) * s ^ a) := by
    intro s hs
    have hE0 : 0 < Real.exp (n * psi s) := Real.exp_pos _
    calc ‖G s‖ ≤ Real.exp (n * psi s) * (‖Yinv s‖ * (‖R s‖ * ‖U s‖)) := by
          change ‖Real.exp (n * psi s) • (Yinv s).comp ((R s).comp (U s))‖ ≤ _
          rw [norm_smul, Real.norm_eq_abs, abs_of_pos hE0]
          exact mul_le_mul_of_nonneg_left ((ContinuousLinearMap.opNorm_comp_le _ _).trans
            (mul_le_mul_of_nonneg_left (ContinuousLinearMap.opNorm_comp_le _ _) (norm_nonneg _))) hE0.le
      _ ≤ Real.exp (n * psi s) * (CY * (B * (CU * s ^ a))) :=
          mul_le_mul_of_nonneg_left (mul_le_mul (hYib' s hs)
            (mul_le_mul (hb s (Ioc_subset_Icc_self hs)).2.2.1 (hUb s hs) (norm_nonneg _) hB)
            (by positivity) hCY0) hE0.le
      _ = γ * (Real.exp (n * psi s) * s ^ a) := by rw [hγ]; ring
  obtain ⟨r, hrc, hr0, hrd, hrb⟩ := solve_r k hn0 ha hρ hγ0 hγ0 hT0 hT1 hAc hGc hAb hGb
  -- Step 4's bound, uniform in n ≥ 1: K t ≤ z/n.
  have hK : γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) ≤ 2 * (γ * γ * T ^ (1 - ρ)) / n := by
    have hX : 0 ≤ γ * γ * T ^ (1 - ρ) := by positivity
    rw [div_le_div_iff₀ (by linarith) (by linarith)]
    nlinarith [mul_nonneg hX (by linarith : 0 ≤ a + 1)]
  have hrn : ∀ t ∈ Icc 0 T, ‖r t‖ ≤ Cr * ‖k‖ / n := by
    intro t ht
    have hK0 : 0 ≤ γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) := div_nonneg (by positivity) (by linarith)
    have hKt : γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t ≤ z / n := by
      calc γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t ≤ γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * T :=
            mul_le_mul_of_nonneg_left ht.2 hK0
        _ ≤ 2 * (γ * γ * T ^ (1 - ρ)) / n * T := mul_le_mul_of_nonneg_right hK hT0.le
        _ = z / n := by rw [hz]; ring
    have hKt0 : 0 ≤ γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t := mul_nonneg hK0 ht.1
    have hzn : z / n ≤ z := div_le_self hz0 hn
    calc ‖r t‖ ≤ ‖k‖ * (Real.exp (γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t) - 1) := hrb t ht
      _ ≤ ‖k‖ * (γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t *
            Real.exp (γ * γ * T ^ (1 - ρ) / (n / 2 + a + 1) * t)) :=
          mul_le_mul_of_nonneg_left exp_sub_one_le_mul_exp (norm_nonneg _)
      _ ≤ ‖k‖ * (z / n * Real.exp z) := mul_le_mul_of_nonneg_left
          (mul_le_mul hKt (Real.exp_le_exp.2 (hKt.trans hzn)) (Real.exp_pos _).le
            (div_nonneg hz0 hn0)) (norm_nonneg _)
      _ = Cr * ‖k‖ / n := by rw [hCr]; ring
  -- The inner integral ∫₀ᵗ G (k + r): integrable, bounded, and differentiable in t.
  have hm : ∀ s ∈ Icc 0 T, ‖k + r s‖ ≤ ‖k‖ + Cr * ‖k‖ / n := fun s hs =>
    (norm_add_le _ _).trans (add_le_add_right (hrn s hs) _)
  have hGI : ∀ t ∈ Ioc 0 T, IntervalIntegrable (fun s => G s (k + r s)) volume 0 t ∧
      ‖gint G k r t‖ ≤ γ * (‖k‖ + Cr * ‖k‖ / n) * (Real.exp (n * psi t) * t ^ (a + 1) / (n / 2 + a + 1)) :=
    fun t ht => integral_G hn0 ha hγ0 hT1 hGc hGb ht
      ((continuousOn_const.add hrc).mono fun s hs => ⟨hs.1.le, hs.2.trans ht.2⟩)
      (fun s hs => hm s ⟨hs.1.le, hs.2.trans ht.2⟩)
  have hGcont : ContinuousOn (fun s => G s (k + r s)) (Ioc 0 T) :=
    hGc.clm_apply ((continuousOn_const.add hrc).mono Ioc_subset_Icc_self)
  have hgd : ∀ t ∈ Ioo 0 T, HasDerivAt (gint G k r) (G t (k + r t)) t := by
    intro t ht
    have hIoo := hGcont.mono (Ioo_subset_Ioc_self : Ioo (0 : ℝ) T ⊆ Ioc 0 T)
    exact intervalIntegral.integral_hasDerivAt_right (hGI t ⟨ht.1, ht.2.le⟩).1
      (hIoo.stronglyMeasurableAtFilter isOpen_Ioo t ht) (hIoo.continuousAt (Ioo_mem_nhds ht.1 ht.2))
  refine ⟨U, r, fun t => Y t (gint G k r t), hUd, fun t ht => ⟨Uinv t, hUinv t ht⟩, ?_, ?_, hrc, hr0, ?_, ?_⟩
  · -- U = t^{𝓣₀}(I + O(t^(1−ρ))).
    intro t ht
    have hp : 0 ≤ t ^ (1 - ρ) := Real.rpow_nonneg ht.1.le _
    calc ‖(pw (-μ) P t).comp (U t) - 1‖ ≤ 2 * bU * (κ ^ 2 * B * t ^ (1 - ρ) / (1 - ρ)) := hUs t ht
      _ = C1 * t ^ (1 - ρ) := by rw [hC1]; ring
      _ ≤ (C1 + Cr + Cv) * t ^ (1 - ρ) := mul_le_mul_of_nonneg_right (by linarith) hp
  · -- The system holds: the transport cancels (step 3) and v′ = 𝓢v + 𝓡a.
    intro t ht
    have htI : t ∈ Ioc 0 T := ⟨ht.1, ht.2.le⟩
    have hE := hasDerivAt_exp_npsi n ht.1 (ht.2.trans hT1)
    have hw : HasDerivAt (fun s => k + r s) (A t (gint G k r t)) t := (hrd t ht).const_add k
    have ha' := hasDerivAt_ansatz hE (hUd t ht) hw
    have hv' := (hYd t ht).clm_apply (hgd t ht)
    have hUU : ∀ y, U t (Uinv t y) = y := fun y => by simpa using DFunLike.congr_fun (hUinv t htI).1 y
    have hYY : ∀ y, Y t (Yinv t y) = y := fun y => by simpa using DFunLike.congr_fun (hYinv t htI).1 y
    refine ⟨_, _, ha', hv', ?_, ?_⟩
    · refine (transport_cancel (E := fun s => Real.exp (n * psi s)) (w := fun s => k + r s)
        (T := gen μ P + t • T1 t) (q := Q t (Y t (gint G k r t))) ht.1.ne' (Real.exp_pos _).ne' hE (hUd t ht)
        ?_ hw ha').mpr ?_
      · rw [smul_smul, mul_inv_cancel₀ ht.1.ne', one_smul]
      · show U t ((Real.exp (n * psi t))⁻¹ • Uinv t (Q t (Y t (gint G k r t)))) =
          (Real.exp (n * psi t))⁻¹ • Q t (Y t (gint G k r t))
        rw [map_smul, hUU]
    · show (t⁻¹ • ((0 : Ws →L[ℝ] Ws) + t • S t).comp (Y t)) (gint G k r t) +
          Y t (Real.exp (n * psi t) • Yinv t (R t (U t (k + r t)))) =
        R t (Real.exp (n * psi t) • U t (k + r t)) + S t (Y t (gint G k r t))
      simp only [map_smul, hYY]
      rw [add_comm]
      congr 1
      simp [smul_smul, inv_mul_cancel₀ ht.1.ne']
  · intro t ht
    exact (hrn t ht).trans (div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_right (by linarith) (norm_nonneg _)) hn0)
  · -- v = e^{nψ}O(t/n).
    intro t ht
    have ht1 : t < 1 := lt_of_le_of_lt ht.2 hT1
    obtain ⟨-, hg⟩ := hGI t ht
    have hE0 : 0 < Real.exp (n * psi t) := Real.exp_pos _
    have hpa : t ^ (a + 1) ≤ t := by
      rw [Real.rpow_add ht.1, Real.rpow_one]
      exact mul_le_of_le_one_left ht.1.le (Real.rpow_le_one ht.1.le ht1.le ha)
    have hmk : ‖k‖ + Cr * ‖k‖ / n ≤ (1 + Cr) * ‖k‖ := by
      have : Cr * ‖k‖ / n ≤ Cr * ‖k‖ := div_le_self (mul_nonneg hCr0 (norm_nonneg _)) hn
      linarith
    have hD : Real.exp (n * psi t) * t ^ (a + 1) / (n / 2 + a + 1) ≤ Real.exp (n * psi t) * t * 2 / n := by
      rw [div_le_div_iff₀ (by linarith) (by linarith)]
      have h1 : Real.exp (n * psi t) * t ^ (a + 1) ≤ Real.exp (n * psi t) * t := mul_le_mul_of_nonneg_left hpa hE0.le
      have h2 : 0 ≤ Real.exp (n * psi t) * t := mul_nonneg hE0.le ht.1.le
      calc Real.exp (n * psi t) * t ^ (a + 1) * n ≤ Real.exp (n * psi t) * t * n := mul_le_mul_of_nonneg_right h1 hn0
        _ ≤ Real.exp (n * psi t) * t * n + Real.exp (n * psi t) * t * (2 * (a + 1)) :=
            le_add_of_nonneg_right (mul_nonneg h2 (by linarith))
        _ = Real.exp (n * psi t) * t * 2 * (n / 2 + a + 1) := by ring
    have hX : 0 ≤ Real.exp (n * psi t) * t * ‖k‖ := mul_nonneg (mul_nonneg hE0.le ht.1.le) (norm_nonneg _)
    calc ‖Y t (gint G k r t)‖ ≤ ‖Y t‖ * ‖gint G k r t‖ := (Y t).le_opNorm _
      _ ≤ CY * (γ * (‖k‖ + Cr * ‖k‖ / n) * (Real.exp (n * psi t) * t ^ (a + 1) / (n / 2 + a + 1))) :=
          mul_le_mul (hYb' t ht) hg (norm_nonneg _) hCY0
      _ ≤ CY * (γ * ((1 + Cr) * ‖k‖) * (Real.exp (n * psi t) * t * 2 / n)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul (mul_le_mul_of_nonneg_left hmk hγ0) hD
            (div_nonneg (mul_nonneg hE0.le (Real.rpow_nonneg ht.1.le _)) (by linarith))
            (mul_nonneg hγ0 (mul_nonneg (by linarith) (norm_nonneg _)))) hCY0
      _ = Cv * (Real.exp (n * psi t) * t * ‖k‖) / n := by rw [hCv]; ring
      _ ≤ (C1 + Cr + Cv) * (Real.exp (n * psi t) * t * ‖k‖) / n :=
          div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right (by linarith) hX) hn0
      _ = (C1 + Cr + Cv) * Real.exp (n * psi t) * t * ‖k‖ / n := by ring

end full

/-! ## Controls -/

section controls

open Filter Topology

/-- The order t^(1−ρ) of `lemmaB6P_full` cannot be raised to t. For 𝓣₀ = diag(0, ρ) and 𝓣₁ = E₂₁, a column (u₁, u₂)
of a solution of tU′ = (𝓣₀ + t𝓣₁)U has u₁ = c and t^(−ρ)u₂ = ct^(1−ρ)/(1 − ρ) + const, so no solution has
t^(−𝓣₀)U = I + O(t) in its first column once 0 < ρ < 1. -/
theorem control_frobenius_order {ρ T : ℝ} (hρ0 : 0 < ρ) (hρ1 : ρ < 1) (hT : 0 < T) :
    ¬ ∃ (u₁ u₂ : ℝ → ℝ) (C : ℝ), (∀ t ∈ Ioo 0 T, HasDerivAt u₁ 0 t ∧
        HasDerivAt u₂ (t⁻¹ * (ρ * u₂ t + t * u₁ t)) t) ∧
      ∀ t ∈ Ioo 0 T, |u₁ t - 1| ≤ C * t ∧ |t ^ (-ρ) * u₂ t| ≤ C * t := by
  rintro ⟨u₁, u₂, C, hd, hb⟩
  have hT2 : T / 2 ∈ Ioo 0 T := ⟨by linarith, by linarith⟩
  have hc : ∀ t ∈ Ioo 0 T, u₁ t = u₁ (T / 2) := fun t ht =>
    isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
      (fun s hs => (hd s hs).1.differentiableAt.differentiableWithinAt)
      (fun s hs => (hd s hs).1.deriv) ht hT2
  set c := u₁ (T / 2) with hcdef
  have h1ρ : 0 < 1 - ρ := by linarith
  -- g = t^(−ρ)u₂ − ct^(1−ρ)/(1 − ρ) has derivative 0 on (0, T).
  set g : ℝ → ℝ := fun t => t ^ (-ρ) * u₂ t - c * t ^ (1 - ρ) / (1 - ρ) with hg
  have hgd : ∀ t ∈ Ioo 0 T, HasDerivAt g 0 t := by
    intro t ht
    have ht0 : t ≠ 0 := ht.1.ne'
    have hp := Real.hasDerivAt_rpow_const (p := -ρ) (Or.inl ht0)
    have hq := Real.hasDerivAt_rpow_const (p := 1 - ρ) (Or.inl ht0)
    have h := (hp.mul (hd t ht).2).sub ((hq.const_mul c).div_const (1 - ρ))
    convert h using 1
    rw [hc t ht, Real.rpow_sub_one ht0, show 1 - ρ - 1 = -ρ by ring]
    field_simp
    ring
  have hgc : ∀ t ∈ Ioo 0 T, g t = g (t / 2) := fun t ht =>
    isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
      (fun s hs => (hgd s hs).differentiableAt.differentiableWithinAt)
      (fun s hs => (hgd s hs).deriv) ht ⟨by linarith [ht.1], by linarith [ht.1, ht.2]⟩
  -- k = (1 − 2^(−(1−ρ)))/(1 − ρ) > 0, and |c|t^(1−ρ)k ≤ (3/2)Ct.
  set d : ℝ := (2 : ℝ) ^ (1 - ρ) with hd_def
  have hd1 : 1 < d := Real.one_lt_rpow (by norm_num) h1ρ
  set k : ℝ := (1 - 1 / d) / (1 - ρ) with hk_def
  have hk : 0 < k := div_pos (by rw [sub_pos, div_lt_one (by linarith)]; exact hd1) h1ρ
  have hkey : ∀ t ∈ Ioo 0 T, |c - 1| + |c| * k ≤ C * t + 3 / 2 * C * t ^ ρ := by
    intro t ht
    have ht2 : t / 2 ∈ Ioo 0 T := ⟨by linarith [ht.1], by linarith [ht.1, ht.2]⟩
    have h1 : |c - 1| ≤ C * t := by rw [← hc t ht]; exact (hb t ht).1
    have hw := hgc t ht
    simp only [hg] at hw
    have hsplit : (t / 2) ^ (1 - ρ) = t ^ (1 - ρ) / d := Real.div_rpow ht.1.le (by norm_num) _
    have hdiff : t ^ (-ρ) * u₂ t - (t / 2) ^ (-ρ) * u₂ (t / 2) = c * t ^ (1 - ρ) * k := by
      rw [hsplit] at hw
      have hd0 : d ≠ 0 := by linarith
      have hρ' : 1 - ρ ≠ 0 := h1ρ.ne'
      rw [hk_def]
      field_simp at hw ⊢
      linarith
    have hb1 := (hb t ht).2
    have hb2 := (hb (t / 2) ht2).2
    have htp : 0 < t ^ (1 - ρ) := Real.rpow_pos_of_pos ht.1 _
    have hsplit2 : t = t ^ (1 - ρ) * t ^ ρ := by
      rw [← Real.rpow_add ht.1, show 1 - ρ + ρ = 1 by ring, Real.rpow_one]
    have h2 : t ^ (1 - ρ) * (|c| * k) ≤ t ^ (1 - ρ) * (3 / 2 * C * t ^ ρ) := by
      calc t ^ (1 - ρ) * (|c| * k) = |c * t ^ (1 - ρ) * k| := by
            rw [abs_mul, abs_mul, abs_of_pos htp, abs_of_pos hk]; ring
        _ = |t ^ (-ρ) * u₂ t - (t / 2) ^ (-ρ) * u₂ (t / 2)| := by rw [hdiff]
        _ ≤ |t ^ (-ρ) * u₂ t| + |(t / 2) ^ (-ρ) * u₂ (t / 2)| := abs_sub _ _
        _ ≤ C * t + C * (t / 2) := add_le_add hb1 hb2
        _ = 3 / 2 * C * (t ^ (1 - ρ) * t ^ ρ) := by rw [← hsplit2]; ring
        _ = t ^ (1 - ρ) * (3 / 2 * C * t ^ ρ) := by ring
    have h3 := le_of_mul_le_mul_left h2 htp
    linarith
  -- The right side tends to 0 as t → 0⁺, so |c − 1| + |c|k ≤ 0, which forces both c = 1 and c = 0.
  have hlim : Tendsto (fun t : ℝ => C * t + 3 / 2 * C * t ^ ρ) (𝓝[>] 0) (𝓝 0) := by
    have hcont : ContinuousAt (fun t : ℝ => C * t + 3 / 2 * C * t ^ ρ) 0 :=
      (continuousAt_const.mul continuousAt_id).add
        (continuousAt_const.mul (Real.continuousAt_rpow_const 0 ρ (Or.inr hρ0.le)))
    convert hcont.tendsto.mono_left nhdsWithin_le_nhds using 2
    simp [Real.zero_rpow hρ0.ne']
  have hle : |c - 1| + |c| * k ≤ 0 :=
    ge_of_tendsto hlim (by filter_upwards [Ioo_mem_nhdsGT hT] with t ht using hkey t ht)
  have hck : |c| * k = 0 := le_antisymm (by linarith [abs_nonneg (c - 1)]) (mul_nonneg (abs_nonneg c) hk.le)
  rcases mul_eq_zero.1 hck with h | h
  · rw [abs_eq_zero] at h
    rw [h] at hle
    norm_num at hle
  · linarith

/-- The order t^(1−ρ) is attained: u₁ = 1, u₂ = t/(1 − ρ) solves the system of `control_frobenius_order` with
t^(−ρ)u₂ = t^(1−ρ)/(1 − ρ), so that control fails on the order alone. -/
theorem frobenius_order_attained {ρ T : ℝ} (hρ1 : ρ < 1) :
    ∃ (u₁ u₂ : ℝ → ℝ) (C : ℝ), (∀ t ∈ Ioo 0 T, HasDerivAt u₁ 0 t ∧
        HasDerivAt u₂ (t⁻¹ * (ρ * u₂ t + t * u₁ t)) t) ∧
      ∀ t ∈ Ioo 0 T, |u₁ t - 1| ≤ C * t ^ (1 - ρ) ∧ |t ^ (-ρ) * u₂ t| ≤ C * t ^ (1 - ρ) := by
  have h1ρ : 0 < 1 - ρ := by linarith
  refine ⟨fun _ => 1, fun t => t / (1 - ρ), 1 / (1 - ρ), fun t ht => ⟨hasDerivAt_const t 1, ?_⟩, fun t ht => ⟨?_, ?_⟩⟩
  · convert (hasDerivAt_id' t).div_const (1 - ρ) using 1
    show t⁻¹ * (ρ * (t / (1 - ρ)) + t * 1) = 1 / (1 - ρ)
    field_simp [ht.1.ne', h1ρ.ne']
    ring
  · simp only [sub_self, abs_zero]
    exact mul_nonneg (by positivity) (Real.rpow_nonneg ht.1.le _)
  · rw [mul_div_assoc', ← Real.rpow_add_one ht.1.ne', show -ρ + 1 = 1 - ρ by ring,
      abs_of_nonneg (div_nonneg (Real.rpow_nonneg ht.1.le _) h1ρ.le)]
    rw [div_eq_mul_inv, one_div, mul_comm]

end controls

end DSS.LemmaB6PSolve
