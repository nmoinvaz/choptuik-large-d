import DSS

/-!
#1329, the statement file `DSS/MainEchoFree.lean` and its lemmas (proof/FORMAL.md rows 104 and 105): 5 mutated statements of `DSS/MainEchoFree.lean`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanmain.lean     -- exit 1, with 9 errors

It shows that the proof scripts of the true theorems do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one fragment of each
statement (a sign, a factor, an exponent, a conclusion). The count is Lean's.
-/

set_option autoImplicit false

namespace DSS.MainEchoFree

open Set Real
open scoped ContDiff

noncomputable section

theorem wrong_theorem1 {n : ℝ} (h1 : 1 < n) (h4 : n < 4) :
    ∃ δ : ℕ → ℝ, StrictAnti δ ∧ (∀ j, 0 < δ j ∧ δ j < √n) ∧
      ∀ j, ∃ (a α φ : ℝ → ℝ → ℝ) (xc d : ℝ),
        EchoFree (δ j) a α φ xc d ∧ EinsteinScalar n (Region (xc + d)) a α φ := by
  open DSS.MainEchoFreeLemmas in
  obtain ⟨k₀, hk1, hk⟩ : ∃ k₀ : ℕ, 1 < k₀ ∧ 2 / (4 - n) < k₀ :=
    ⟨⌈2 / (4 - n)⌉₊ + 2, by omega, by have := Nat.le_ceil (2 / (4 - n)); push_cast; linarith⟩
  obtain ⟨N, hmono, -, hN⟩ := DSS.EchoFreeLiftThm.theorem1_in_x h1 h4 hk1 hk
  have hN2 : ∀ j, 2 < N j := fun j => by
    have hlo := (hN j).1
    have : (2 : ℝ) ≤ k₀ := by exact_mod_cast hk1
    have : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    push_cast at hlo; linarith
  have hq : ∀ j, 0 < n / (2 * N j) ∧ n / (2 * N j) < 1 := fun j => by
    have := hN2 j
    exact ⟨by apply div_pos <;> linarith, by rw [div_lt_one (by linarith)]; linarith⟩
  refine ⟨fun j => √(n * (1 - n / (2 * N j))), ?_, ?_, ?_⟩
  · intro i j hij
    have hlt : n / (2 * N j) < n / (2 * N i) :=
      div_lt_div_of_pos_left (by linarith) (by linarith [hN2 i]) (by linarith [hmono hij])
    exact Real.sqrt_lt_sqrt (mul_nonneg (by linarith : (0 : ℝ) ≤ n) (by linarith [(hq i).2]))
      (by nlinarith [mul_pos (by linarith : (0 : ℝ) < n) (sub_pos.mpr hlt)])
  · intro j
    exact ⟨Real.sqrt_pos.mpr (mul_pos (by linarith : (0 : ℝ) < n) (by linarith [(hq j).2])),
      Real.sqrt_lt_sqrt (mul_nonneg (by linarith : (0 : ℝ) ≤ n) (by linarith [(hq j).2]))
        (by nlinarith [mul_pos (by linarith : (0 : ℝ) < n) (hq j).1])⟩
  · intro j
    obtain ⟨-, -, hcone⟩ := hN j
    obtain ⟨a, xc, d, δ, b, c, p, m, F, ha, ha2, hxc, hd, hδ, hδ2, G, hF, hbS, hcS, hFS, hcxc, hcin, hcout,
      hcenter⟩ := good_of_cone h1 hcone
    have hδeq : √(n * (1 - n / (2 * N j))) = δ := by rw [← hδ2]; exact Real.sqrt_sq hδ.le
    show ∃ (a α φ : ℝ → ℝ → ℝ) (xc d : ℝ),
      EchoFree (√(n * (1 - n / (2 * N j)))) a α φ xc d ∧ EinsteinScalar n (Region (xc + d)) a α φ
    rw [hδeq]
    have hsm : ContDiffOn ℝ ∞ (fun x => √(b x)) (Ioo 0 (xc + d)) :=
      hbS.sqrt fun x hx => (G.bpos x hx).ne'
    have hsc := hsm.mul hcS
    have hpos : ∀ x ∈ Ioo 0 (xc + d), 0 < √(b x) := fun x hx => Real.sqrt_pos.mpr (G.bpos x hx)
    have h2 : (2 : WithTop ℕ∞) ≤ ∞ := by simp
    refine ⟨fa b, fal b c, fphi δ F, xc, d, ⟨hxc, hd, fun x => √(b x), fun x => √(b x) * c x, F,
      fun q _ => ⟨rfl, rfl, rfl⟩, contDiffOn_prof hsm, contDiffOn_prof hsc, contDiffOn_phi hFS, ?_, hcenter⟩,
      ⟨isOpen_reg _, fun q hq => ⟨hq.1, hq.2.1⟩, (contDiffOn_prof hsm).of_le h2, (contDiffOn_prof hsc).of_le h2,
        (contDiffOn_phi hFS).of_le h2, fun q hq => ⟨hpos _ (mem_prof' hq), mul_pos (hpos _ (mem_prof' hq))
          (G.cpos _ (mem_prof' hq))⟩, fun q hq => hamiltonian_eq G hF hq.1 hq.2.1 hq.2.2,
        fun q hq => slicing_eq G hF hq.1 hq.2.1 hq.2.2, fun q hq => momentum_eq G hF hq.1 hq.2.1 hq.2.2,
        fun q hq => wave_eq G hF hq.1 hq.2.1 hq.2.2⟩⟩
    intro q hq
    have hx := mem_prof' hq
    have hT : 0 < -q.1 := neg_pos.mpr hq.1
    have hdiv : fal b c q.1 q.2 / fa b q.1 q.2 = c (q.2 / -q.1) :=
      mul_div_cancel_left₀ _ (hpos _ hx).ne'
    show _ ∧ _ ∧ _
    simp only [fal, fa] at hdiv ⊢
    rw [hdiv]
    refine ⟨fun h => hcin _ ⟨hx.1, (div_lt_iff₀ hT).mpr h⟩, fun h => ?_,
      fun h => hcout _ ⟨(lt_div_iff₀ hT).mpr h, hx.2⟩⟩
    have : q.2 / -q.1 = xc := by rw [div_eq_iff hT.ne']; exact h
    rw [this, hcxc]

/-! ### Controls: the statements are not empty, and not satisfied by anything -/

theorem wrong_flat_einsteinScalar {n : ℝ} (X : ℝ) :
    EinsteinScalar n (Region X) (fun _ _ => 1) (fun _ _ => 1) (fun _ r => r) where
  isOpen := DSS.MainEchoFreeLemmas.isOpen_reg X
  domain q hq := ⟨hq.1, hq.2.1⟩
  smooth_a := contDiffOn_const
  smooth_α := contDiffOn_const
  smooth_φ := contDiffOn_const
  pos _ _ := ⟨one_pos, one_pos⟩
  hamiltonian _ _ := by simp [Dr, Dt]
  slicing _ _ := by simp [Dr, Dt]
  momentum _ _ := by simp [Dr, Dt]
  wave _ _ := by simp [Dr, Dt]

theorem wrong_flat_echoFree : EchoFree 1 (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) 1 1 := by
  refine ⟨one_pos, one_pos, fun _ => 1, fun _ => 1, fun _ => 0, fun q _ => by simp, contDiffOn_const,
    contDiffOn_const, contDiffOn_const, fun q hq => ?_, 1, one_pos, fun _ => 1, fun _ => 1, fun _ => 0,
    analyticAt_const, analyticAt_const, analyticAt_const, rfl, rfl, fun x _ => ⟨rfl, rfl, rfl⟩⟩
  have hT : 0 < -q.1 := neg_pos.mpr hq.1
  refine ⟨fun h => ?_, fun h => ?_, fun h => ?_⟩
  · simpa [div_lt_iff₀ hT] using h
  · show (1 : ℝ) / 1 = q.2 / -q.1
    rw [h, one_mul, div_self hT.ne']; norm_num
  · simpa [lt_div_iff₀ hT] using h

theorem wrong_flat_not_echoFree {δ : ℝ} (hδ : δ = δ) (xc d : ℝ) :
    ¬ EchoFree δ (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) xc d := by
  rintro ⟨hxc, hd, A, L, F, hprof, -⟩
  have h1 := (hprof (-1, (xc + d) / 2) ⟨by norm_num, by simp; linarith, by simp; linarith⟩).2.2
  have h2 := (hprof (-2, (xc + d)) ⟨by norm_num, by simp; linarith, by simp; linarith⟩).2.2
  simp at h1 h2
  have h3 : δ * Real.log 2 = 0 := by linarith
  have := Real.log_pos (by norm_num : (1 : ℝ) < 2)
  rcases mul_eq_zero.mp h3 with h | h
  · exact hδ h
  · linarith

theorem wrong_planted_not_einsteinScalar {n : ℝ} (hn : n ≠ 0) {U : Set (ℝ × ℝ)} (hU : U.Nonempty) :
    ¬ EinsteinScalar n U (fun _ _ => 1) (fun _ _ => 1) (fun _ _ => 0) := by
  intro h
  obtain ⟨q, hq⟩ := hU
  have hw := h.wave q hq
  have hr := (h.domain q hq).2
  have hd : deriv (fun ρ : ℝ => ρ ^ n) q.2 = n * q.2 ^ (n - 1) := (Real.hasDerivAt_rpow_const (Or.inl hr.ne')).deriv
  simp [Dt, Dr, hd] at hw
  rcases hw with h | h | h
  · exact (Real.rpow_pos_of_pos hr n).ne' h
  · exact hn h
  · exact (Real.rpow_pos_of_pos hr (n - 1)).ne' h

end

end DSS.MainEchoFree
