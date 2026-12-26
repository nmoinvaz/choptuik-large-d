import DSS.NKHypGrow

/-!
#1329 (leanhyp, proof/FORMAL.md rows 94 to 96): for every theorem of `DSS/NKHypGrow.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanhyp.lean     -- exit 1, with 55 errors

Made by `review/make_mustfail_leanhyp.py` from the sources.
-/

-- NKHypGrow
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypGrow
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Pair
variable {r σ : ℝ}
theorem wrong_bd_one {r : ℝ} (σ : ℝ) : ¬ (Bd (uW r σ) 1 (1 : S ρ)) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (1 : S ρ) = if ((0 : ℕ), (0 : ℤ)) = q then 1 else 0 := by
    intro q
    have h1 : (((1 : Fin1 (wt ρ 0)) : Alg (wt ρ 0))) = (1 : S ρ) := rfl
    rw [← h1, Alg.coef_coe, Fin1.one_eq]
    simp [Finsupp.single_apply]
    rfl
  simp only [hk]
  have hv : uW r σ ((0 : ℕ), (0 : ℤ)) = 1 := by simp [uW]
  calc ∑ q ∈ F, ‖(if ((0 : ℕ), (0 : ℤ)) = q then (1 : ℂ) else 0)‖ * uW r σ q ≤
        ∑ q ∈ F, (if ((0 : ℕ), (0 : ℤ)) = q then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ 1 := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · exact zero_le_one
namespace Pair
theorem wrong_upper (hr : 0 < r) {α Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') : ¬ (Bd (uW r σ) (α + Δ) f') := by
  have := h.1.add (uW_nonneg hr.le σ) h.2
  simpa using this
end Pair
namespace Pair
theorem wrong_of_bd {α α' Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (h' : Bd (uW r σ) α' f) : ¬ (Pair r σ α' Δ f f') :=
  ⟨h', h.2⟩
end Pair
namespace Pair
theorem wrong_mono {α α' Δ Δ' : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (ha : α ≤ α') (hd : Δ ≤ Δ') : ¬ (Pair r σ α' Δ' f f') := ⟨h.1.mono_C ha, h.2.mono_C hd⟩
end Pair
namespace Pair
theorem wrong_refl {α : ℝ} {f : S ρ} (h : Bd (uW r σ) α f) : ¬ (Pair r σ α 0 f f) := ⟨h, by simpa using Bd.zero (v := uW r σ) (le_refl (0 : ℝ))⟩
end Pair
namespace Pair
theorem wrong_add (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') : ¬ (Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f + g) (f' + g')) := by
  refine ⟨h1.1.add (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.add (uW_nonneg hr.le σ) h2.2
  have e : f' + g' - (f + g) = (f' - f) + (g' - g) := by abel
  rw [e]; exact this
end Pair
namespace Pair
theorem wrong_sub (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') : ¬ (Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f - g) (f' - g')) := by
  refine ⟨h1.1.sub (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.sub (uW_nonneg hr.le σ) h2.2
  have e : f' - g' - (f - g) = (f' - f) - (g' - g) := by abel
  rw [e]; exact this
end Pair
namespace Pair
theorem wrong_mul (hr : 0 < r) (hσ : 0 ≤ σ) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f')
    (h2 : Pair r σ α₂ Δ₂ g g') : ¬ (Pair r σ (α₁ * α₂) ((α₁ + Δ₁) * (α₂ + Δ₂) - α₁ * α₂) (f * g) (f' * g')) := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  refine ⟨Bd.mul1 hn hn hm h1.1 h2.1, ?_⟩
  have e1 : f' * g' - f * g = (f' - f) * g' + f * (g' - g) := by ring
  have b1 := Bd.mul1 hn hn hm h1.2 (h2.upper hr)
  have b2 := Bd.mul1 hn hn hm h1.1 h2.2
  rw [e1]
  refine (b1.add hn b2).mono_C (le_of_eq ?_)
  ring
end Pair
namespace Pair
theorem wrong_smul (hr : 0 < r) {α Δ αa Δa : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') {a a' : ℂ} (ha : ‖a‖ ≤ αa)
    (ha' : ‖a' - a‖ ≤ Δa) : ¬ (Pair r σ (αa * α) ((αa + Δa) * (α + Δ) - αa * α) (a • f) (a' • f')) := by
  have hn := uW_nonneg hr.le σ
  have hα : 0 ≤ α := h.1.nonneg
  have hΔ : 0 ≤ Δ := h.2.nonneg
  refine ⟨(h.1.smul a).mono_C (mul_le_mul_of_nonneg_right ha hα), ?_⟩
  have e1 : a' • f' - a • f = (a' - a) • f' + a • (f' - f) := by rw [sub_smul, smul_sub]; abel
  have b1 := (h.upper hr).smul (a' - a)
  have b2 := h.2.smul a
  rw [e1]
  refine ((b1.add hn b2)).mono_C ?_
  have : ‖a' - a‖ * (α + Δ) ≤ Δa * (α + Δ) := mul_le_mul_of_nonneg_right ha' (by linarith)
  have : ‖a‖ * Δ ≤ αa * Δ := mul_le_mul_of_nonneg_right ha hΔ
  nlinarith
end Pair
namespace Bd
theorem wrong_sum_range {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {c : ℕ → ℝ} {g : ℕ → S ρ} (h : ∀ i, Bd v (c i) (g i)) (n : ℕ) : ¬ (Bd v (∑ i ∈ Finset.range n, c i) (∑ i ∈ Finset.range n, g i)) := by
  induction n with
  | zero => simpa using Bd.zero (v := v) (le_refl (0 : ℝ))
  | succ n ih => rw [Finset.sum_range_succ, Finset.sum_range_succ]; exact ih.add hv (h n)
end Bd
namespace Bd
theorem wrong_sum_mem {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {ι : Type*} (t : Finset ι) {c : ι → ℝ} {g : ι → S ρ}
    (h : ∀ i ∈ t, Bd v (c i) (g i)) : ¬ (Bd v (∑ i ∈ t, c i) (∑ i ∈ t, g i)) := by
  classical
  induction t using Finset.induction_on with
  | empty => simpa using Bd.zero (v := v) (le_refl (0 : ℝ))
  | insert a t ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self a t)).add hv (ih fun i hi => h i (Finset.mem_insert_of_mem hi))
end Bd
theorem wrong_bd_pow (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) (n : ℕ) : ¬ (Bd (uW r σ) (A ^ n) (a ^ n)) := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  induction n with
  | zero => simpa using bd_one (ρ := ρ) (r := r) σ
  | succ n ih => rw [pow_succ, pow_succ]; exact Bd.mul1 hn hn hm ih h
theorem wrong_bd_exp_sub_one (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) : ¬ (Bd (uW r σ) (Real.exp A - 1) (NormedSpace.exp a - 1)) := by
  have hn := uW_nonneg hr.le σ
  have hA : 0 ≤ A := h.nonneg
  have hs : HasSum (fun n : ℕ => ((n.factorial : ℂ)⁻¹) • a ^ n) (NormedSpace.exp a) := by
    have := NormedSpace.expSeries_hasSum_exp (𝕂 := ℂ) a
    simpa [NormedSpace.expSeries_apply_eq] using this
  have ht := (hs.tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)).sub_const (1 : S ρ)
  refine Bd.of_tendsto (l := atTop) ht (Eventually.of_forall fun N => ?_)
  have h1 : (∑ i ∈ Finset.range (N + 1), ((i.factorial : ℂ)⁻¹) • a ^ i) - 1 =
      ∑ i ∈ Finset.range N, ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)) := by
    rw [Finset.sum_range_succ']; simp
  simp only [Function.comp_apply]
  rw [h1]
  have h2 := Bd.sum_range hn (c := fun i => A ^ (i + 1) / ((i + 1).factorial : ℝ)) (g := fun i => ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)))
    (fun i => by
      have := (bd_pow hr hσ h (i + 1)).smul (((i + 1).factorial : ℂ)⁻¹)
      refine this.mono_C (le_of_eq ?_)
      rw [norm_inv, Complex.norm_natCast]; ring) N
  refine h2.mono_C ?_
  have h3 := Real.sum_le_exp_of_nonneg hA (N + 1)
  rw [Finset.sum_range_succ'] at h3
  simp only [pow_zero, Nat.factorial_zero, Nat.cast_one, div_one] at h3
  linarith
end Pair
section Fields
variable {r σ : ℝ}
theorem wrong_Qg_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Qg (e1 e : ℂ) (e : ℂ) ω Y E = Qof e ω Y E) := rfl
theorem wrong_Z1g_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Z1g (e1 e : ℂ) (e : ℂ) ω Y E = Z1of e ω Y E) := rfl
theorem wrong_R1g_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (R1g (e1 e : ℂ) (e : ℂ) ω Y E = R1of e ω Y E) := rfl
theorem wrong_Y1g_real (e : ℝ) (Y E : S ρ) : ¬ (Y1g (e1 e : ℂ) Y E = (1 + (e1 e : ℂ) • (uEl ρ * E)) * Y) := rfl
theorem wrong_pair_Id (hr : 0 < r) {d : ℝ} {g : S ρ} (hg : Bd (uW r σ) d g) : ¬ (Bd (uW r σ) (r * d / 2) ((1 / 2 : ℂ) • integ ρ 0 g)) := by
  rw [uW_eq_vW] at hg
  have := bd_half (Bd.integ_vW hr hg)
  rwa [← uW_eq_vW] at this
theorem wrong_pair_c (hr : 0 < r) (hσ : 0 ≤ σ) {nc d : ℝ} {E E'' : S ρ} (hc : Bd (uW r σ) nc (cOf ρ E))
    (hd : Bd (uW r σ) d (E'' - E)) : ¬ (Pair r σ nc (nc * (Real.exp (r * d / 2) - 1)) (cOf ρ E) (cOf ρ E'')) := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  refine ⟨hc, ?_⟩
  have h1 := bd_exp_sub_one hr hσ (pair_Id hr hd)
  have h2 := Bd.mul1 hn hn hm hc h1
  have : cOf ρ E'' - cOf ρ E = cOf ρ E * (NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (E'' - E)) - 1) := by
    rw [cOf_sub E'' E]; ring
  rwa [this]
theorem wrong_pair_W (hr : 0 < r) (hσ : 0 ≤ σ) {nc ny dc dy nW : ℝ} {Y Y'' E E'' : S ρ} (hc : Pair r σ nc dc (cOf ρ E) (cOf ρ E''))
    (hy : Pair r σ ny dy Y Y'') (hW : Bd (uW r σ) nW (Wof ρ Y E)) : ¬ (Pair r σ nW ((nc + dc) * (ny + dy) - nc * ny) (Wof ρ Y E) (Wof ρ Y'' E'')) :=
  (Pair.mul hr hσ hc hy).of_bd hW
theorem wrong_pair_Z (hr : 0 < r) {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {k : ℝ} (hk1 : 1 ≤ k)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {nZ dW : ℝ} {W W'' : S ρ} (hZ : Bd (uW r σ) nZ (Bop ρ 0 (ω : ℂ) W)) (hW : Bd (uW r σ) dW (W'' - W)) : ¬ (Pair r σ nZ ((k - 1) * (nZ + r⁻¹ * dW) + r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) W) (Bop ρ 0 ω' W'')) := by
  have hn := uW_nonneg hr.le σ
  refine ⟨hZ, ?_⟩
  have hW' : Bd (vW r σ 0) dW (W'' - W) := by rwa [← uW_eq_vW]
  have hB : Bd (uW r σ) (r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) (W'' - W)) := by
    rw [uW_eq_vW]; exact Bd.Bop_vW hr hω hW'
  have hBW : Bd (uW r σ) (nZ + r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) W'') := by
    have := hZ.add hn hB
    rw [← map_add] at this
    simpa using this
  have e1 : Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W =
      (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'') + Bop ρ 0 (ω : ℂ) (W'' - W) := by rw [map_sub]; abel
  rw [e1]
  have hk0 : 0 ≤ k - 1 := by linarith
  have hC : 0 ≤ nZ + r⁻¹ * dW := hBW.nonneg
  have hdiff : Bd (uW r σ) ((k - 1) * (nZ + r⁻¹ * dW)) (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'') := by
    intro F
    calc ∑ p ∈ F, ‖Alg.coef p (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p
        ≤ ∑ p ∈ F, (k - 1) * (‖Alg.coef p (Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p) := by
          refine Finset.sum_le_sum fun p _ => ?_
          rw [map_sub, ← mul_assoc]
          exact mul_le_mul_of_nonneg_right (hk W'' p) (hn p)
      _ = (k - 1) * ∑ p ∈ F, ‖Alg.coef p (Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p := by rw [Finset.mul_sum]
      _ ≤ (k - 1) * (nZ + r⁻¹ * dW) := mul_le_mul_of_nonneg_left (hBW F) hk0
  exact hdiff.add hn hB
end Fields
section Program
end Program
section Step
variable {r σ : ℝ}
theorem wrong_norm_ofReal_le_self {x : ℝ} (hx : 0 ≤ x) : ¬ (‖(x : ℂ)‖ ≤ x) := by
  rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hx]
theorem wrong_tp_nonneg {e : ℝ} (he : 0 ≤ e) (h1 : e < 1) : ¬ (0 ≤ tp e) := div_nonneg he (by linarith)
theorem wrong_grow_pairs (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E'' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y)) (hd : Bd (uW r σ) d (E'' - E))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖) : ¬ (FieldNorms r σ ee' tt' ω' Y' E'' (growOut r e de y1 k n d) ∧
      Pair r σ (maj r n.Y n.Z n.E e) (maj r (n.Y + y1) (Zd r y1 k d n) (n.E + d) (e + de) - maj r n.Y n.Z n.E e)
        (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) (Qg tt' ee' ω' Y' E'')) := by
  have hn0 := uW_nonneg hr.le σ
  have he1 : e < 1 := by linarith
  have hne : ‖(e : ℂ)‖ ≤ e := norm_ofReal_le_self he
  have hnt : ‖(tp e : ℂ)‖ ≤ tp e := norm_ofReal_le_self (tp_nonneg he he1)
  have pY : Pair r σ n.Y y1 Y Y' := ⟨hn.hY, hy⟩
  have pE : Pair r σ n.E d E E'' := ⟨hn.hE, hd⟩
  have pc := pair_c hr hσ hn.hc hd
  have pW := pair_W hr hσ pc pY hn.hW
  have pZ := pair_Z hr (ω := ω) hω (ω' := ω') hk1 hk (hn.hZ : Bd (uW r σ) n.Z (Bop ρ 0 (ω : ℂ) (Wof ρ Y E))) pW.2
  have hzeq : n.Z + ((k - 1) * (n.Z + r⁻¹ * ((n.c + n.c * (Real.exp (r * d / 2) - 1)) * (n.Y + y1) - n.c * n.Y)) +
      r⁻¹ * ((n.c + n.c * (Real.exp (r * d / 2) - 1)) * (n.Y + y1) - n.c * n.Y)) = Zd r y1 k d n := by
    unfold Zd Wd; ring
  have pu : Pair r σ r 0 (uEl ρ) (uEl ρ) := Pair.refl (bd_uEl hr.le σ)
  -- P
  have pZZ := Pair.mul hr hσ pZ pZ
  have pYY := Pair.mul hr hσ pY pY
  have pPs := Pair.add hr pYY (Pair.smul hr (Pair.mul hr hσ pu pZZ) hne hee)
  have pP0 := Pair.smul hr pPs (a := (1 / 2 : ℂ)) (a' := (1 / 2 : ℂ)) (αa := 1 / 2) (Δa := 0) (by simp) (by simp)
  have pP : Pair r σ (pp r n.Y n.Z e) (pp r (n.Y + y1) (Zd r y1 k d n) (e + de) - pp r n.Y n.Z e)
      (PofC ρ (e : ℂ) (ω : ℂ) Y E) (PofC ρ ee' ω' Y' E'') := by
    refine pP0.mono (le_of_eq ?_) (le_of_eq ?_)
    · unfold pp; ring
    · rw [← hzeq]; unfold pp; ring
  -- Q
  have pPE := Pair.sub hr pP pE
  have pQ0 := Pair.add hr pP (Pair.smul hr (Pair.mul hr hσ pu (Pair.mul hr hσ pE pPE)) hnt htt)
  have pQ : Pair r σ (maj r n.Y n.Z n.E e) (maj r (n.Y + y1) (Zd r y1 k d n) (n.E + d) (e + de) - maj r n.Y n.Z n.E e)
      (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) (Qg tt' ee' ω' Y' E'') := by
    refine pQ0.mono (le_of_eq ?_) (le_of_eq ?_)
    · unfold maj; ring
    · unfold maj; ring
  refine ⟨⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, pQ⟩
  · exact (pY.upper hr).mono_C (le_of_eq rfl)
  · refine ((pc.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; ring
  · refine ((pW.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut, Wd]; ring
  · refine ((pZ.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; rw [← hzeq]
  · have pG := (Pair.mul hr hσ pc pZ).of_bd hn.hG
    refine ((pG.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; rw [← hzeq]; ring
  · exact (pE.upper hr).mono_C (le_of_eq rfl)
  · refine (pP.of_bd hn.hP |>.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut]; ring
  · have ptE := Pair.smul hr (Pair.mul hr hσ pu pE) hnt htt
    have p1 := Pair.add hr (Pair.refl (bd_one (ρ := ρ) (r := r) σ)) ptE
    have pY1 := (Pair.mul hr hσ p1 pY).of_bd hn.hY1
    refine (pY1.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, ff, tp]; ring
  · have ptE := Pair.smul hr (Pair.mul hr hσ pu pE) hnt htt
    have p1 := Pair.add hr (Pair.refl (bd_one (ρ := ρ) (r := r) σ)) ptE
    have pZu := Pair.smul hr (Pair.mul hr hσ pu pZ) hne hee
    have pZ1 := (Pair.mul hr hσ p1 pZu).of_bd hn.hZ1
    refine (pZ1.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, ff, tp]; rw [← hzeq]; ring
  · have p2E := Pair.smul hr pE (a := (2 : ℂ)) (a' := (2 : ℂ)) (αa := 2) (Δa := 0) (by simp) (by simp)
    have pPm := Pair.sub hr (pP.of_bd hn.hP) p2E
    have pR := (Pair.smul hr (Pair.mul hr hσ pu pPm) hnt htt).of_bd hn.hR1
    refine (pR.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, tp, pp]; rw [← hzeq]; ring
theorem wrong_grow_step (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E'' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y)) (hd : Bd (uW r σ) d (E'' - E))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : Bd (uW r σ) dE
      (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)))
    (hgH : ∀ (C : ℝ) (f : S ρ), Bd (uW r σ) C f → Bd (uW r σ) (gH * C) (H' f)) : ¬ (Bd (uW r σ) (stepG r e de y1 k dE gH n d) (H' (Qg tt' ee' ω' Y' E'') - E)) := by
  have hn0 := uW_nonneg hr.le σ
  obtain ⟨-, pQ⟩ := grow_pairs hr hσ he hde hb hk1 hω hn hy hd hee htt hk
  have h1 := hgH _ _ pQ.2
  have h2 : H' (Qg tt' ee' ω' Y' E'') - E = (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) +
      H' (Qg tt' ee' ω' Y' E'' - Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) := by
    rw [map_sub]; nth_rewrite 1 [hfix]; abel
  rw [h2]
  refine (hdE.add hn0 h1).mono_C ?_
  have : 0 ≤ maj r n.Y n.Z n.E e := pQ.1.nonneg
  unfold stepG; linarith
theorem wrong_grow_bounds (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : Bd (uW r σ) dE
      (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)))
    (hgH : ∀ (C : ℝ) (f : S ρ), Bd (uW r σ) C f → Bd (uW r σ) (gH * C) (H' f))
    (hd0 : 0 ≤ d) (hstep : stepG r e de y1 k dE gH n d ≤ d)
    (hlim : Tendsto (fun m : ℕ => (fun F => H' (Qg tt' ee' ω' Y' F))^[m] E) atTop (𝓝 E')) : ¬ (Bd (uW r σ) d (E' - E) ∧ FieldNorms r σ ee' tt' ω' Y' E' (growOut r e de y1 k n d)) := by
  have hall : ∀ m : ℕ, Bd (uW r σ) d ((fun F => H' (Qg tt' ee' ω' Y' F))^[m] E - E) := by
    intro m
    induction m with
    | zero => simpa using Bd.zero (v := uW r σ) hd0
    | succ m ih =>
      rw [Function.iterate_succ_apply']
      exact (grow_step hr hσ he hde hb hk1 hω hn hy ih hee htt hk hfix hdE hgH).mono_C hstep
  have hd : Bd (uW r σ) d (E' - E) :=
    Bd.of_tendsto (l := atTop) (hlim.sub_const E) (Eventually.of_forall hall)
  exact ⟨hd, (grow_pairs hr hσ he hde hb hk1 hω hn hy hd hee htt hk).1⟩
theorem wrong_tendsto_iterate_of_lip {α : Type*} [NormedAddCommGroup α] {Φ : α → α} {B : Set α} {q : NNReal} (hq : (q : ℝ) < 1)
    (hmap : Set.MapsTo Φ B B) (hlip : LipschitzOnWith q Φ B) {E E' : α} (hE : E ∈ B) (hE' : E' ∈ B) (hfix : Φ E' = E') : ¬ (Tendsto (fun m : ℕ => Φ^[m] E) atTop (𝓝 E')) := by
  have hb : ∀ m : ℕ, ‖Φ^[m] E - E'‖ ≤ (q : ℝ) ^ m * ‖E - E'‖ := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      have hm : Φ^[m] E ∈ B := hmap.iterate m hE
      rw [Function.iterate_succ_apply']
      have h1 := hlip.dist_le_mul (Φ^[m] E) hm E' hE'
      rw [hfix, dist_eq_norm, dist_eq_norm] at h1
      calc ‖Φ (Φ^[m] E) - E'‖ ≤ q * ‖Φ^[m] E - E'‖ := h1
        _ ≤ q * ((q : ℝ) ^ m * ‖E - E'‖) := mul_le_mul_of_nonneg_left ih q.2
        _ = (q : ℝ) ^ (m + 1) * ‖E - E'‖ := by ring
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero (fun m => norm_nonneg _) hb ?_
  simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one q.2 hq).mul_const ‖E - E'‖
theorem wrong_norm_tt_sub {e de : ℝ} (hde : 0 ≤ de) (hb : e + de < 1) {ee' : ℂ} (hee : ‖ee' - (e : ℂ)‖ ≤ de) : ¬ (‖ee' / (1 - ee') - (tp e : ℂ)‖ ≤ tp (e + de) - tp e) := by
  have he1 : e < 1 := by linarith
  have h1 : 1 - e - de ≤ ‖1 - ee'‖ := by
    have h2 : ‖(1 - (e : ℂ))‖ = 1 - e := by
      have : (1 - (e : ℂ)) = ((1 - e : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
    have h3 : (1 - (e : ℂ)) = (1 - ee') + (ee' - (e : ℂ)) := by ring
    have := norm_sub_norm_le (1 - (e : ℂ)) (ee' - (e : ℂ))
    rw [← h3, h2] at *
    have h4 : ‖(1 - (e : ℂ)) - (ee' - (e : ℂ))‖ = ‖1 - ee'‖ := by congr 1; ring
    rw [h4] at this
    linarith
  have hpos : 0 < 1 - e - de := by linarith
  have h1' : 0 < ‖1 - ee'‖ := lt_of_lt_of_le hpos h1
  have hne : (1 - ee') ≠ 0 := norm_pos_iff.1 h1'
  have he1c : (1 - (e : ℂ)) ≠ 0 := by
    intro h; have : (e : ℂ) = 1 := by linear_combination -h
    have := congrArg Complex.re this; simp at this; linarith
  have heq : ee' / (1 - ee') - (tp e : ℂ) = (ee' - (e : ℂ)) / ((1 - ee') * (1 - (e : ℂ))) := by
    unfold tp; push_cast
    field_simp
    ring
  rw [heq, norm_div, norm_mul]
  have h2 : ‖(1 - (e : ℂ))‖ = 1 - e := by
    have : (1 - (e : ℂ)) = ((1 - e : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  rw [h2]
  have h5 : tp (e + de) - tp e = de / ((1 - e - de) * (1 - e)) := by
    unfold tp
    have : (1 - (e + de)) ≠ 0 := by linarith
    have : (1 - e) ≠ 0 := by linarith
    field_simp
    ring
  rw [h5, div_le_div_iff₀ (by positivity) (by positivity)]
  have h6 : 0 < 1 - e := by linarith
  calc ‖ee' - (e : ℂ)‖ * ((1 - e - de) * (1 - e)) ≤ de * ((1 - e - de) * (1 - e)) :=
        mul_le_mul_of_nonneg_right hee (by positivity)
    _ ≤ de * (‖1 - ee'‖ * (1 - e)) := by
        refine mul_le_mul_of_nonneg_left ?_ hde
        exact mul_le_mul_of_nonneg_right h1 h6.le
theorem wrong_grow_real (hr : 0 < r) (hσ : 0 ≤ σ) {e e' de y1 k d dE : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1)
    (he' : |e' - e| ≤ de) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {Y Y' E E' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y))
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    (hfix : E = Phi ρ e (ω : ℂ) Y E)
    (hdE : Bd (uW r σ) dE (Hop ρ 0 e' (Qof e (ω : ℂ) Y E) - Hop ρ 0 e (Qof e (ω : ℂ) Y E)))
    {B : Set (S ρ)} {q : NNReal} (hq : (q : ℝ) < 1) (hmap : Set.MapsTo (Phi ρ e' ω' Y') B B)
    (hlip : LipschitzOnWith q (Phi ρ e' ω' Y') B) (hE : E ∈ B) (hE' : E' ∈ B) (hfix' : E' = Phi ρ e' ω' Y' E')
    (hd0 : 0 ≤ d) (hstep : stepG r e de y1 k dE 1 n d ≤ d) : ¬ (Bd (uW r σ) d (E' - E) ∧ FieldNorms r σ (e' : ℂ) (e1 e' : ℂ) ω' Y' E' (growOut r e de y1 k n d)) := by
  have hee : ‖(e' : ℂ) - (e : ℂ)‖ ≤ de := by
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact he'
  have htt : ‖(e1 e' : ℂ) - (tp e : ℂ)‖ ≤ tp (e + de) - tp e := by
    have h1 := norm_tt_sub hde hb hee
    have : ((e1 e' : ℝ) : ℂ) = (e' : ℂ) / (1 - (e' : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hlim : Tendsto (fun m : ℕ => (fun F => Hop ρ 0 e' (Qg (e1 e' : ℂ) (e' : ℂ) ω' Y' F))^[m] E) atTop (𝓝 E') :=
    tendsto_iterate_of_lip hq hmap hlip hE hE' hfix'.symm
  have hfixg : E = Hop ρ 0 e (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) := hfix
  exact grow_bounds hr hσ he hde hb hk1 hω hn hy hee htt hk hfixg hdE (fun C f hf => by
    rw [one_mul]; rw [uW_eq_vW] at hf ⊢; exact bd_Hop hr.le e' hf) hd0 hstep hlim
theorem wrong_bop_mult_near {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω' : ℂ} {s : ℝ} (hs : s < 1) (hω : ‖ω' - (ω₀ : ℂ)‖ ≤ s * |ω₀|) (g : S ρ)
    (p : Idx) : ¬ (‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖) := by
  obtain ⟨j, μ⟩ := p
  have hω0 : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : 0 ≤ s := by
    by_contra h
    push Not at h
    nlinarith [norm_nonneg (ω' - (ω₀ : ℂ))]
  have hre : ω'.re ≠ 0 := by
    intro h0
    have h1 : |ω₀| ≤ ‖ω' - (ω₀ : ℂ)‖ := by
      have := Complex.abs_re_le_norm (ω' - (ω₀ : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  have hre0 : (ω₀ : ℂ).re ≠ 0 := by simpa using hω₀
  rw [coef_Bop ρ 0 ω' hre g j μ, coef_Bop ρ 0 (ω₀ : ℂ) hre0 g j μ, ← sub_mul, norm_mul, norm_mul]
  rw [← mul_assoc]
  refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
  have hk0 : 0 ≤ 1 / (1 - s) - 1 := by
    have : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ (by linarith)]; linarith
    linarith
  by_cases hμ : μ = 0
  · subst hμ
    simp only [Int.cast_zero, mul_zero, zero_mul, add_zero, sub_self, norm_zero]
    exact mul_nonneg hk0 (norm_nonneg _)
  have ha : (2 * ((j : ℂ) + 1)) ≠ 0 := by
    have : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
    intro h; have := congrArg Complex.re h; simp at this; linarith
  have hμr : (μ : ℝ) ≠ 0 := by exact_mod_cast hμ
  have hx'0 : ‖(2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖ ≥ |(μ : ℝ)| * ((1 - s) * |ω₀|) := by
    have h1 := Complex.abs_im_le_norm (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')
    have h2 : (2 * ((j : ℂ) + 1) + Complex.I * μ * ω').im = μ * ω'.re := by simp
    rw [h2, abs_mul] at h1
    have h3 : (1 - s) * |ω₀| ≤ |ω'.re| := by
      have := Complex.abs_re_le_norm (ω' - (ω₀ : ℂ))
      have h4 : |ω₀| - |ω'.re| ≤ |(ω' - (ω₀ : ℂ)).re| := by
        have : (ω' - (ω₀ : ℂ)).re = ω'.re - ω₀ := by simp
        rw [this]
        have := abs_sub_abs_le_abs_sub ω₀ ω'.re
        rw [abs_sub_comm] at this; exact this
      nlinarith
    calc |(μ : ℝ)| * ((1 - s) * |ω₀|) ≤ |(μ : ℝ)| * |ω'.re| := mul_le_mul_of_nonneg_left h3 (abs_nonneg _)
      _ ≤ _ := h1
  have hpos : 0 < |(μ : ℝ)| * ((1 - s) * |ω₀|) := by
    have : 0 < 1 - s := by linarith
    positivity
  have hx' : (2 * ((j : ℂ) + 1) + Complex.I * μ * ω') ≠ 0 := by
    intro h; rw [h, norm_zero] at hx'0; linarith
  have hx : (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) ≠ 0 := by
    intro h
    have := congrArg Complex.im h; simp at this
    rcases this with h | h
    · exact hμ h
    · exact hω₀ h
  have heq : (2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω') - (2 * ((j : ℂ) + 1)) /
      (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) =
      (2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) *
        (Complex.I * μ * ((ω₀ : ℂ) - ω') / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')) := by
    field_simp; ring
  have hq : ‖Complex.I * μ * ((ω₀ : ℂ) - ω') / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖ ≤ 1 / (1 - s) - 1 := by
    rw [norm_div, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
    have hn : ‖(ω₀ : ℂ) - ω'‖ ≤ s * |ω₀| := by rw [norm_sub_rev]; exact hω
    rw [div_le_iff₀ (lt_of_lt_of_le hpos hx'0)]
    have h1s : 0 < 1 - s := by linarith
    have h1s' : (1 - s) ≠ 0 := h1s.ne'
    have : 1 / (1 - s) - 1 = s / (1 - s) := by field_simp; ring
    rw [this]
    calc (|(μ : ℝ)|) * ‖(ω₀ : ℂ) - ω'‖ ≤ |(μ : ℝ)| * (s * |ω₀|) := mul_le_mul_of_nonneg_left hn (abs_nonneg _)
      _ = s / (1 - s) * (|(μ : ℝ)| * ((1 - s) * |ω₀|)) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left hx'0 (div_nonneg hs0 h1s.le)
  rw [heq, norm_mul]
  calc ‖(2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ))‖ * ‖Complex.I * μ * ((ω₀ : ℂ) - ω') /
        (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖
      ≤ ‖(2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ))‖ * (1 / (1 - s) - 1) :=
        mul_le_mul_of_nonneg_left hq (norm_nonneg _)
    _ = _ := mul_comm _ _
theorem wrong_bd_iff_norm {C : ℝ} {f : S ρ} : ¬ (Bd (uW ρ 0) C f ↔ ‖f‖ ≤ C) := by
  have : uW ρ 0 = fun p : Idx => ρ ^ p.1 := funext fun p => by simp [uW]
  rw [this]; exact bd_wt_iff
namespace FieldNorms
theorem wrong_base {e : ℂ} {tt ω : ℂ} {Y E : S ρ} {n : GN} (h : FieldNorms ρ 0 e tt ω Y E n) : ¬ (‖Y‖ ≤ n.Y ∧ ‖E‖ ≤ n.E) := ⟨bd_iff_norm.1 h.hY, bd_iff_norm.1 h.hE⟩
end FieldNorms
theorem wrong_ball_bounds {e de y1 k d₁ ε₁ : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E₁ : S ρ}
    (hn : FieldNorms ρ 0 (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : ‖Y' - Y‖ ≤ y1) (hE₁ : ‖E₁ - E‖ ≤ d₁)
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖) : ¬ (∀ E'' ∈ Metric.closedBall E₁ ε₁,
      ‖Wof ρ Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).W ∧ ‖Zof ρ ω' Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).Z ∧
      ‖PofC ρ ee' ω' Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).P ∧ ‖E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).E) := by
  intro E'' hE''
  have hd : ‖E'' - E‖ ≤ ε₁ + d₁ := by
    have h1 : ‖E'' - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using Metric.mem_closedBall.1 hE''
    calc ‖E'' - E‖ = ‖(E'' - E₁) + (E₁ - E)‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add h1 hE₁)
  have hdb : Bd (uW ρ 0) (ε₁ + d₁) (E'' - E) := bd_iff_norm.2 hd
  have hyb : Bd (uW ρ 0) y1 (Y' - Y) := bd_iff_norm.2 hy
  have hρ : 0 < ρ := Fact.out
  have := (grow_pairs hρ le_rfl he hde hb hk1 hω hn hyb hdb hee htt hk).1
  exact ⟨bd_iff_norm.1 this.hW, bd_iff_norm.1 this.hZ, bd_iff_norm.1 this.hP, bd_iff_norm.1 this.hE⟩
theorem wrong_res_bound {e de y1 k d₁ dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E₁ : S ρ}
    (hn : FieldNorms ρ 0 (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : ‖Y' - Y‖ ≤ y1) (hE₁ : ‖E₁ - E‖ ≤ d₁)
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : ‖H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) -
      H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)‖ ≤ dE)
    (hgH : ∀ f : S ρ, ‖H' f‖ ≤ gH * ‖f‖) (hgH0 : 0 ≤ gH) : ¬ (‖H' (Qg tt' ee' ω' Y' E₁) - E‖ ≤ stepG ρ e de y1 k dE gH n d₁) := by
  have hρ : 0 < ρ := Fact.out
  have hd₁ : 0 ≤ d₁ := (norm_nonneg _).trans hE₁
  refine bd_iff_norm.1 (grow_step hρ le_rfl he hde hb hk1 hω hn (bd_iff_norm.2 hy) (bd_iff_norm.2 hE₁) hee htt hk hfix
    (bd_iff_norm.2 hdE) (fun C f hf => bd_iff_norm.2 ?_))
  have := (bd_iff_norm.1 hf)
  exact (hgH f).trans (mul_le_mul_of_nonneg_left this hgH0)
end Step
section Node
theorem wrong_nodeBd_of_numbers {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s dE : ℝ} (hek : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1)
    {n : GN} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) {E : S ρ}
    (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) (hs0 : 0 ≤ s) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (r : NodeRow) (hWb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).W ≤ r.Wb)
    (hZb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).Z ≤ r.Zb) (hPb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).P ≤ r.Pb)
    (hEb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1) : ¬ (NodeBd P x₀ ek de y1 w1 r E) := by
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hnorm : ∀ e' : ℝ, |e' - ek| ≤ de → ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de ∧ ‖(e1 e' : ℂ) - (tp ek : ℂ)‖ ≤ tp (ek + de) - tp ek := by
    intro e' he'
    have hee : ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de := by
      rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact he'
    refine ⟨hee, ?_⟩
    have h1 := norm_tt_sub hde hb hee
    have : ((e1 e' : ℝ) : ℂ) = (e' : ℂ) / (1 - (e' : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hmult : ∀ y : S ρ × ℂ, ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 → ∀ (g : S ρ) (p : Idx),
      ‖Alg.coef p (Bop ρ 0 y.2 g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
    intro y hy g p
    rw [hθ] at hy
    exact bop_mult_near hω₀ hs (hy.trans hw1) g p
  have hfixg : E = Hop ρ 0 ek (Qg (tp ek : ℂ) (ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) := hfix
  have hgH' : ∀ (e' : ℝ) (f : S ρ), ‖Hop ρ 0 e' f‖ ≤ 1 * ‖f‖ := fun e' f => by
    rw [one_mul]; exact ((Hop ρ 0 e').le_opNorm f).trans (mul_le_of_le_one_left (norm_nonneg _) (norm_Hop_le ρ 0 e'))
  constructor
  · intro e' he' hd y hy1 hy2
    obtain ⟨hee, htt⟩ := hnorm e' hd
    have := ball_bounds (d₁ := 0) (ε₁ := r.eps1) hek hde hb hk1 hω₀ (ω' := y.2) (ee' := (e' : ℂ)) (tt' := (e1 e' : ℂ))
      (Y' := y.1) (E₁ := E) hn hy1 (by simp) hee htt (hmult y hy2)
    refine ⟨fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_⟩
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.1.trans hWb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.1.trans hZb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.1.trans hPb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.2.trans hEb
  · intro e' he' hd y hy1 hy2
    obtain ⟨hee, htt⟩ := hnorm e' hd
    have h1 := res_bound (d₁ := 0) (dE := dE) (gH := 1) hek hde hb hk1 hω₀ (ω' := y.2) (ee' := (e' : ℂ)) (tt' := (e1 e' : ℂ))
      (Y' := y.1) (E₁ := E) hn hy1 (by simp) hee htt (hmult y hy2) (H := Hop ρ 0 ek) (H' := Hop ρ 0 e') hfixg (hdE e' he' hd)
      (hgH' e') zero_le_one
    have h2 : Phi ρ e' y.2 y.1 E = Hop ρ 0 e' (Qg (e1 e' : ℂ) (e' : ℂ) y.2 y.1 E) := rfl
    rw [h2]
    exact lt_of_le_of_lt h1 hres
theorem wrong_nodeBd_fixed {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s : ℝ} {r : NodeRow} {E₁ : S ρ} {ω₀ : ℝ} {ρq : ℚ} (hρq : ρ = ρq)
    (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|) (hK : 1 / (1 - s) ≤ (r.K : ℝ))
    (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb) (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb)
    (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q) (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1)
    (hbk : ek + de ≤ r.bk) (hPnn : ∀ e' ∈ P, 0 ≤ e') (h : NodeBd P x₀ ek de y1 w1 r E₁) : ¬ (∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 → ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 →
      Set.MapsTo (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) (closedBall E₁ (r.eps1 : ℝ)) ∧
      LipschitzOnWith ((r.q : ℝ).toNNReal) (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) ∧ ∃ E ∈ closedBall E₁ (r.eps1 : ℝ), E = Phi ρ e' y.2 y.1 E) := by
  intro e' he' hd y hy1 hy2
  have hρ : 0 < ρ := Fact.out
  have hq0' : (0 : ℝ) ≤ r.q := by exact_mod_cast hq0
  have hq1' : (r.q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < r.eps1 := by exact_mod_cast hε
  have he0 := hPnn e' he'
  have he1 : e' ≤ r.bk := by linarith [(abs_le.1 hd).2]
  have he1' : e' < 1 := lt_of_le_of_lt he1 (by exact_mod_cast hbk1)
  have hqe : qb ρ e' (r.K : ℝ) (r.Wb : ℝ) (r.Zb : ℝ) (r.Pb : ℝ) (r.Eb : ℝ) (r.eps1 : ℝ) ≤ (r.q : ℝ) :=
    qb_le_box hρq hbk1 hbk0 hK0 hW0 hZ0 hP0 hE0 hε.le hρε hqb he0 he1
  obtain ⟨hW, hZ, hP, hE⟩ := h.1 e' he' hd y hy1 hy2
  have hB : ‖Bop ρ 0 y.2‖ ≤ (r.K : ℝ) / ρ := by
    have h3 : ‖y.2 - (ω₀ : ℂ)‖ ≤ s * |ω₀| := by rw [← hθ]; exact hy2.trans hw1
    have := norm_Bop_near (ρ := ρ) hω₀ hs h3
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * (r.K : ℝ) := mul_le_mul_of_nonneg_left hK (by positivity)
      _ = (r.K : ℝ) / ρ := by ring
  have hlip := lip_Phi (ρ := ρ) ⟨he0, he1'⟩ hε'.le hB hW hZ hP hE
  have hlip' : ∀ E ∈ closedBall E₁ (r.eps1 : ℝ), ∀ E' ∈ closedBall E₁ (r.eps1 : ℝ),
      ‖Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E'‖ ≤ (r.q : ℝ) * ‖E - E'‖ := fun E hE E' hE' =>
    (hlip E hE E' hE').trans (mul_le_mul_of_nonneg_right hqe (norm_nonneg _))
  have hres := h.2 e' he' hd y hy1 hy2
  have hmap : Set.MapsTo (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) (closedBall E₁ (r.eps1 : ℝ)) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip' E hE E₁ (mem_closedBall_self hε'.le)
    have h2 : ‖E - E₁‖ ≤ r.eps1 := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Phi ρ e' y.2 y.1 E - E₁‖ = ‖(Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E₁) + (Phi ρ e' y.2 y.1 E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
      _ ≤ r.q * r.eps1 + (1 - r.q) * r.eps1 := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0')) hres.le
      _ = r.eps1 := by ring
  have hLip : LipschitzOnWith ((r.q : ℝ).toNNReal) (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0']
    exact hlip' E hE E' hE'
  have hqn : (((r.q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by rwa [Real.coe_toNNReal _ hq0']
  exact ⟨hmap, hLip, exists_fix_of_contr hqn hε' y.2 y.1 hmap hLip⟩
theorem wrong_nodeNums_of_node {a b : ℚ} (ha : 0 ≤ a) {x₀ : ℝ → EOdd ρ} {ek de y1 w1 dE : ℝ} {r : NodeRow} {ρq : ℚ} (hρ : ρ = ρq) {ω₀ : ℝ}
    (hω : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hω0 : ω₀ ≠ 0) (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1) (hbk : ek + de ≤ r.bk)
    (hek0 : 0 ≤ ek) (hde0 : 0 ≤ de) (hs0 : 0 ≤ (r.s : ℝ)) (hs : (r.s : ℝ) < 1) (hw1 : w1 ≤ r.s * |ω₀|) (hK : 1 / (1 - (r.s : ℝ)) ≤ r.K)
    (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb) (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb)
    (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q)
    {n : GN} {E : S ρ} (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)
    (hdE : ∀ e' ∈ Icc (a : ℝ) b, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (hWb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).W ≤ r.Wb)
    (hZb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).Z ≤ r.Zb)
    (hPb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).P ≤ r.Pb)
    (hEb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - (r.s : ℝ))) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1) : ¬ (NodeNums (Icc (a : ℝ) b) x₀ ek de y1 w1) := by
  have hbd := nodeBd_of_numbers (P := Icc (a : ℝ) b) hek0 hde0 (by have : (r.bk : ℝ) < 1 := by exact_mod_cast hbk1
                                                                   linarith) hω0 hω hn hfix hs0 hs hw1 hdE r hWb hZb hPb hEb hres
  exact nodeNums_of_bd ha hbk0 hbk1 hbk hρ hω hω0 hs hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb hbd
theorem wrong_fieldContrE_of_lip' {P : Set ℝ} (hP : P ⊆ Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ} (hx : x.2.re ≠ 0)
    {E₁ : S ρ} {ε₁ q : ℝ} (hq0 : 0 ≤ q) (hq : q < 1) (hε : 0 < ε₁)
    (hLy : ∀ᶠ y in 𝓝 x, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e y.2 y.1 E - Phi ρ e y.2 y.1 E'‖ ≤ q * ‖E - E'‖)
    (hLe : ∀ᶠ e' in 𝓝[P] e, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Phi ρ e x.2 x.1 E₁ - E₁‖ < (1 - q) * ε₁) : ¬ (∃ (E₀ : S ρ) (ε : ℝ), E₀ ∈ closedBall E₁ ε₁ ∧ FieldContrE P e x E₀ ε q.toNNReal) := by
  have hq1 : 0 < 1 - q := by linarith
  have hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e x.2 x.1 E - Phi ρ e x.2 x.1 E'‖ ≤ q * ‖E - E'‖ := hLy.self_of_nhds
  set Φ := Phi ρ e x.2 x.1 with hΦ
  have hmap : MapsTo Φ (closedBall E₁ ε₁) (closedBall E₁ ε₁) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip E hE E₁ (mem_closedBall_self hε.le)
    have h2 : ‖E - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Φ E - E₁‖ = ‖(Φ E - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
      _ ≤ q * ε₁ + (1 - q) * ε₁ := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0)) hres.le
      _ = ε₁ := by ring
  have hLip : LipschitzOnWith q.toNNReal Φ (closedBall E₁ ε₁) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hlip E hE E' hE'
  have hqn : (q.toNNReal : ℝ) < 1 := by rwa [Real.coe_toNNReal q hq0]
  obtain ⟨E₀, hE₀, hfix⟩ := exists_fix_of_contr hqn hε x.2 x.1 hmap hLip
  have hdist : ‖E₀ - E₁‖ < ε₁ := by
    have h1 := hlip E₀ hE₀ E₁ (mem_closedBall_self hε.le)
    have h3 : ‖E₀ - E₁‖ ≤ q * ‖E₀ - E₁‖ + ‖Φ E₁ - E₁‖ := by
      calc ‖E₀ - E₁‖ = ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by
            rw [sub_add_sub_cancel, show Φ E₀ = E₀ from hfix.symm]
        _ ≤ ‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
        _ ≤ _ := add_le_add h1 le_rfl
    nlinarith [norm_nonneg (E₀ - E₁)]
  set ε := ε₁ - ‖E₀ - E₁‖ with hεdef
  have hεpos : 0 < ε := by linarith
  have hsub : closedBall E₀ ε ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε + ‖E₀ - E₁‖ := add_le_add hE le_rfl
      _ = ε₁ := by rw [hεdef]; ring
  have hmapsto : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      ‖Ψ E₀ - E₀‖ < (1 - q) * ε → MapsTo Ψ (closedBall E₀ ε) (closedBall E₀ ε) := fun Ψ hΨ hr E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    have h1 := hΨ E (hsub (by simpa [dist_eq_norm] using hE)) E₀ hE₀
    calc ‖Ψ E - E₀‖ = ‖(Ψ E - Ψ E₀) + (Ψ E₀ - E₀)‖ := by congr 1; abel
      _ ≤ ‖Ψ E - Ψ E₀‖ + ‖Ψ E₀ - E₀‖ := norm_add_le _ _
      _ ≤ q * ε + (1 - q) * ε := add_le_add (h1.trans (mul_le_mul_of_nonneg_left hE hq0)) hr.le
      _ = ε := by ring
  have hlipsub : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      LipschitzOnWith q.toNNReal Ψ (closedBall E₀ ε) := fun Ψ hΨ => by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hΨ E (hsub hE) E' (hsub hE')
  have hr0 : 0 < (1 - q) * ε := mul_pos hq1 hεpos
  have hfix' : Phi ρ e x.2 x.1 E₀ = E₀ := hfix.symm
  have hcy : ∀ᶠ y in 𝓝 x, ‖Phi ρ e y.2 y.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (continuousAt_Phi_y e hx E₀).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  have hce : ∀ᶠ e' in 𝓝[P] e, ‖Phi ρ e' x.2 x.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (((continuousOn_Phi x.2 x.1 E₀).mono hP) e he).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  refine ⟨E₀, ε, hE₀, ⟨⟨hx, hqn, hεpos, hfix, ?_⟩, ?_⟩⟩
  · filter_upwards [hLy, hcy] with y hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩
  · filter_upwards [hLe, hce] with e' hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩
end Node
section Tau
variable {r σ : ℝ}
end Tau
section Center
variable {r σ : ℝ}
end Center
section Cell
end Cell
section Flds
end Flds
section Ellipse
end Ellipse
section CenterC
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
end CenterC
section HopTSec
end HopTSec
section Hnum
end Hnum
section XACell
open DSS.NKWideDelta in
end XACell
section XAColumns
end XAColumns
section XAnodes
end XAnodes
section EllBox
end EllBox
section WX
end WX
section Sigma
end Sigma
section HW
end HW
section Capstone
end Capstone
end DSS.NKHypGrow

