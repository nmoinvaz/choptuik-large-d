import DSS.NKMajorantFix
import DSS.NKMajorantGrow
import DSS.NKHypCurv3
import DSS.NKMajorantCalc
import DSS.NKMajorantSlope
import DSS.NKHypCurv4

/-!
#1329 (leancurv3, proof/FORMAL.md rows 123 to 136): for every theorem of `DSS/NKMajorantSlope.lean`, `DSS/NKHypCurv4.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leancurv3_3.lean     -- exit 1, with 21 errors

Made by `review/make_mustfail_leancurv3.py` from the sources.
-/

-- NKMajorantSlope
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantSlope
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 PowerSeries Finset
open scoped ENNReal NNReal
section Images
theorem wrong_lowH_cs (a : ℝ≥0) : ¬ (lowH (cs a) = TrivSqZeroExt.inl (a : ℝ≥0∞)) := by
  ext <;> simp [lowH, cs]
theorem wrong_lowH_tV : ¬ (lowH tV = TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞))) := by
  ext <;> simp [lowH, tV, coeff_X]
theorem wrong_lowH_dV : ¬ (lowH dV = TrivSqZeroExt.inr ((0 : ℝ≥0∞), (1 : ℝ≥0∞))) := by
  ext <;> simp [lowH, dV, coeff_X]
theorem wrong_lowH_geom (a : ℝ≥0) : ¬ (lowH (geomS a) = TrivSqZeroExt.inl 1 + TrivSqZeroExt.inr ((a : ℝ≥0∞), (0 : ℝ≥0∞))) := by
  ext <;> simp [lowH, geomS]
theorem wrong_lowH_xm (b : ℝ≥0) : ¬ (lowH (xmS b) = TrivSqZeroExt.inr ((0 : ℝ≥0∞), (b : ℝ≥0∞))) := by
  ext <;> simp [lowH, xmS, coeff_mk]
end Images
section Low
theorem wrong_stepSeries_low (n : GrowNums) : ¬ (lowH (stepSeries n) =
    stepPoly (TrivSqZeroExt.inl (n.Y : ℝ≥0∞)) (TrivSqZeroExt.inl (n.Z : ℝ≥0∞)) (TrivSqZeroExt.inl (n.E : ℝ≥0∞)) (TrivSqZeroExt.inl ((n.c / n.r : ℝ≥0) : ℝ≥0∞))
      (TrivSqZeroExt.inl ((n.e * n.r : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl ((n.τ * n.r : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl (n.gH : ℝ≥0∞))
      (TrivSqZeroExt.inl ((n.dE + n.eta : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl (halfN : ℝ≥0∞)) (TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞)))
      (TrivSqZeroExt.inr ((0 : ℝ≥0∞), (1 : ℝ≥0∞))) (TrivSqZeroExt.inl ((n.w⁻¹ : ℝ≥0) : ℝ≥0∞) * TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞)) *
        (TrivSqZeroExt.inl 1 + TrivSqZeroExt.inr (((n.w⁻¹ : ℝ≥0) : ℝ≥0∞), (0 : ℝ≥0∞)))) (TrivSqZeroExt.inr ((0 : ℝ≥0∞), ((n.r / 2 : ℝ≥0) : ℝ≥0∞)))) := by
  unfold stepSeries
  rw [stepPoly_map lowH]
  rw [lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_tV, lowH_dV, lowH_xm]
  unfold k1S
  rw [map_mul, map_mul, lowH_cs, lowH_tV, lowH_geom]
theorem wrong_stepPhi_10 (n : GrowNums) : ¬ (stepPhi n (1, 0) = (lowH (stepSeries n)).snd.1) := by
  simp [stepPhi, lowH]
theorem wrong_stepPhi_01 (n : GrowNums) : ¬ (stepPhi n (0, 1) = (lowH (stepSeries n)).snd.2) := by
  simp [stepPhi, lowH]
theorem wrong_stepPhi_10_eq (n : GrowNums) : ¬ (stepPhi n (1, 0) =
    n.gH * ((1 + (n.τ * n.r : ℝ≥0) * n.E) * (n.Y + (n.e * n.r : ℝ≥0) * n.Z * ((n.w⁻¹ : ℝ≥0) * n.Z + (n.c / n.r : ℝ≥0))))) := by
  rw [stepPhi_10, stepSeries_low]
  have h22 : TrivSqZeroExt.fst (2 : Dn) = 2 := by
    rw [← Nat.cast_ofNat (R := Dn), TrivSqZeroExt.fst_natCast]; norm_num
  simp [stepPoly, TrivSqZeroExt.snd_mul, TrivSqZeroExt.fst_mul, TrivSqZeroExt.snd_inl, TrivSqZeroExt.fst_inl, h22]
  norm_cast
  have h2 : halfN * 2 = 1 := by unfold halfN; exact inv_mul_cancel₀ two_ne_zero
  have key : ∀ x : ℝ≥0, halfN * (2 * x) = x := fun x => by rw [← mul_assoc, h2, one_mul]
  have e1 : (2 * n.Y + n.e * n.r * (2 * n.Z * ((n.w⁻¹ : ℝ≥0) * n.Z + n.c / n.r))) = 2 * (n.Y + n.e * n.r * n.Z * ((n.w⁻¹ : ℝ≥0) * n.Z + n.c / n.r)) := by ring
  rw [e1, key]
  ring
theorem wrong_stepPhi_01_eq (n : GrowNums) : ¬ (stepPhi n (0, 1) =
    n.gH * ((1 + (n.τ * n.r : ℝ≥0) * n.E) * ((n.e * n.r : ℝ≥0) * n.Z * ((n.c / n.r : ℝ≥0) * n.Y * (n.r / 2 : ℝ≥0))) +
      (n.τ * n.r : ℝ≥0) * (halfN * (n.Y * n.Y + (n.e * n.r : ℝ≥0) * n.Z * n.Z) + 2 * n.E))) := by
  rw [stepPhi_01, stepSeries_low]
  generalize (n.r / 2 : ℝ≥0) = xr
  have h22 : TrivSqZeroExt.fst (2 : Dn) = 2 := by
    rw [← Nat.cast_ofNat (R := Dn), TrivSqZeroExt.fst_natCast]; norm_num
  have h23 : TrivSqZeroExt.snd (2 : Dn) = 0 := by
    rw [← Nat.cast_ofNat (R := Dn), TrivSqZeroExt.snd_natCast]
  simp [stepPoly, TrivSqZeroExt.snd_mul, TrivSqZeroExt.fst_mul, TrivSqZeroExt.snd_inl, TrivSqZeroExt.fst_inl, h22, h23]
  norm_cast
  have h2 : halfN * 2 = 1 := by unfold halfN; exact inv_mul_cancel₀ two_ne_zero
  have key : ∀ x : ℝ≥0, halfN * (2 * x) = x := fun x => by rw [← mul_assoc, h2, one_mul]
  have h : halfN * (n.e * n.r * (2 * n.Z * (n.c / n.r * (n.Y * xr)))) = n.e * n.r * n.Z * (n.c / n.r * n.Y * xr) := by
    rw [show n.e * n.r * (2 * n.Z * (n.c / n.r * (n.Y * xr))) = 2 * (n.e * n.r * n.Z * (n.c / n.r * n.Y * xr)) by ring, key]
  rw [h]
  ring
end Low
section Lower
theorem wrong_supS_iterE_fix (φ : ℕ × ℕ → ℝ≥0∞) : ¬ (TE φ (supS (iterE φ)) = supS (iterE φ)) := by
  rw [TE_supS φ (iterE_mono φ)]
  refine le_antisymm ?_ ?_
  · refine fun k => iSup_le fun n => ?_
    exact le_iSup (fun n => iterE φ n k) (n + 1)
  · refine fun k => iSup_le fun n => ?_
    exact (iterE_mono φ (Nat.le_succ n) k).trans (le_iSup (fun m => iterE φ (m + 1) k) n)
theorem wrong_fix_one_ge (φ : ℕ × ℕ → ℝ≥0∞) (e : Sq) (he : TE φ e = e) : ¬ (φ (1, 0) + φ (0, 1) * e 1 ≤ e 1) := by
  have h : ∑' ij : ℕ × ℕ, φ ij * shE ij.1 (cpE e ij.2) 1 = e 1 := congrFun he 1
  have hne : ((1 : ℕ), (0 : ℕ)) ≠ ((0 : ℕ), (1 : ℕ)) := by simp
  have h1 : φ (1, 0) * shE 1 (cpE e 0) 1 = φ (1, 0) := by simp [shE, cpE, oneS]
  have h2 : φ (0, 1) * shE 0 (cpE e 1) 1 = φ (0, 1) * e 1 := by
    simp [shE, cpE, cE, oneS, Finset.Nat.antidiagonal_succ]
  have := ENNReal.sum_le_tsum (f := fun ij : ℕ × ℕ => φ ij * shE ij.1 (cpE e ij.2) 1) {(1, 0), (0, 1)}
  rw [Finset.sum_pair hne] at this
  simp only [h1, h2] at this
  exact this.trans h.le
end Lower
section Curv1
theorem wrong_cauchy_one (s s' : ℕ → ℝ) : ¬ (cauchy s s' 1 = s 0 * s' 1 + s 1 * s' 0) := by
  simp [cauchy, Finset.Nat.antidiagonal_succ]
theorem wrong_cSer_one_ge {c0 ρ t : ℝ} (hc0 : 0 ≤ c0) {e : ℕ → ℝ} (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) : ¬ (c0 * (ρ / 2 * e 1) ≤ cSer c0 ρ e 1) := by
  have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
  have hsum : Summable (fun k => ρ / 2 * e k * t ^ k) := by simpa only [mul_assoc] using hes.mul_left (ρ / 2)
  have h1 := expMaj_summable hs ht.le hsum
  have h2 : Summable (fun n : ℕ => ((n.factorial : ℝ))⁻¹ * cpow (fun j => ρ / 2 * e j) n 1) := by
    have := (h1.comp_injective (i := fun n : ℕ => (n, (1 : ℕ))) (fun a b h => by simpa using congrArg Prod.fst h)).mul_right (t⁻¹)
    refine this.congr fun n => ?_
    simp only [Function.comp, pow_one]
    field_simp
  have h3 : ρ / 2 * e 1 ≤ expMaj (fun j => ρ / 2 * e j) 1 := by
    unfold expMaj
    have := h2.le_tsum 1 (fun n _ => mul_nonneg (by positivity) (cpow_nonneg hs n 1))
    simpa [cpow, cauchy, Finset.Nat.antidiagonal_succ] using this
  unfold cSer
  rw [cauchy_one]
  simp only [ite_true, one_ne_zero, ite_false, zero_mul, add_zero]
  exact mul_le_mul_of_nonneg_left h3 hc0
end Curv1
section Curv2
theorem wrong_curvSer_one_ge {c0 Y0 Z0 G0 ρ ϑ XA t : ℝ} (hc0 : 0 ≤ c0) (hY0 : 0 ≤ Y0) (hZ0 : 0 ≤ Z0) (hρ : 0 < ρ) (hϑ : 0 ≤ ϑ) (hXA : 0 ≤ XA) (ht : 0 < t)
    {e : ℕ → ℝ} (he : ∀ k, 0 ≤ e k) (hes : Summable (fun k => e k * t ^ k)) : ¬ (XA * (ϑ * G0 + c0 * (ϑ * Z0 + c0 / ρ) + e 1 * (c0 ^ 2 * Y0 / 2 + c0 * ρ * Z0 / 2)) ≤ curvSer c0 Y0 Z0 G0 ρ ϑ XA e 1) := by
  have h0 := cSer_zero_ge hc0 he hρ.le ht hes
  have h1 := cSer_one_ge hc0 he hρ.le ht hes
  have hcn : ∀ k, 0 ≤ cSer c0 ρ e k := fun k => by
    have hs : ∀ k, 0 ≤ ρ / 2 * e k := fun k => mul_nonneg (by positivity) (he k)
    unfold cSer
    refine cauchy_nonneg (fun j => by split_ifs <;> simp [hc0]) (fun j => ?_) k
    unfold expMaj
    exact tsum_nonneg fun n => mul_nonneg (by positivity) (cpow_nonneg hs n j)
  have hc00 := hcn 0
  have hc10 := hcn 1
  have e1 := he 1
  unfold curvSer kSer gSer
  simp only [cauchy_one, cauchy_zero, ite_true, one_ne_zero, ite_false, pow_zero, pow_one, one_mul]
  have hz0 : zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) 0 = Z0 := by simp [zSer, cauchy_zero]
  have hz1 : zSer Z0 ρ ϑ (cauchy (cSer c0 ρ e) (ySer Y0)) 1 = 1 / ρ * (cSer c0 ρ e 0 + cSer c0 ρ e 1 * Y0) + ϑ * Z0 := by
    simp [zSer, cauchy_one, ySer]
  rw [hz0, hz1]
  refine mul_le_mul_of_nonneg_left ?_ hXA
  have hx : 0 ≤ cSer c0 ρ e 1 := hc10
  have hlow : c0 * (ρ / 2 * e 1) ≤ cSer c0 ρ e 1 := h1
  have : c0 * (c0 * (1 / ρ) + c0 * (ρ / 2 * e 1) * Y0 * (1 / ρ)) + c0 * (ϑ * Z0) + c0 * (ρ / 2 * e 1) * Z0 ≤
      cSer c0 ρ e 0 * (1 / ρ * (cSer c0 ρ e 0 + cSer c0 ρ e 1 * Y0) + ϑ * Z0) + cSer c0 ρ e 1 * Z0 := by
    have h1' : 0 ≤ 1 / ρ := by positivity
    nlinarith [mul_le_mul h0 (add_le_add h0 (mul_le_mul hlow le_rfl hY0 hx)) (by positivity) hc00, mul_le_mul_of_nonneg_right hlow hZ0,
      mul_le_mul_of_nonneg_left h0 (by positivity : 0 ≤ ϑ * Z0), mul_le_mul_of_nonneg_left h0 hc00]
  have e2 : ϑ * G0 + c0 * (ϑ * Z0 + c0 / ρ) + e 1 * (c0 ^ 2 * Y0 / 2 + c0 * ρ * Z0 / 2) =
      ϑ * G0 + (c0 * (c0 * (1 / ρ) + c0 * (ρ / 2 * e 1) * Y0 * (1 / ρ)) + c0 * (ϑ * Z0) + c0 * (ρ / 2 * e 1) * Z0) := by
    field_simp; ring
  rw [e2]
  linarith
end Curv2
section Slope
theorem wrong_stepPhi_10_real (n : GrowNums) : ¬ ((stepPhi n (1, 0)).toReal =
    n.gH * ((1 + n.τ * n.r * n.E) * (n.Y + n.e * n.r * n.Z * (n.Z / n.w + n.c / n.r)))) := by
  rw [stepPhi_10_eq]
  have : ((n.gH : ℝ≥0∞) * ((1 + ((n.τ * n.r : ℝ≥0) : ℝ≥0∞) * n.E) * (n.Y + ((n.e * n.r : ℝ≥0) : ℝ≥0∞) * n.Z * (((n.w⁻¹ : ℝ≥0) : ℝ≥0∞) * n.Z + ((n.c / n.r : ℝ≥0) : ℝ≥0∞))))) =
      ((n.gH * ((1 + n.τ * n.r * n.E) * (n.Y + n.e * n.r * n.Z * (n.w⁻¹ * n.Z + n.c / n.r))) : ℝ≥0) : ℝ≥0∞) := by
    push_cast; rfl
  rw [this, ENNReal.coe_toReal]
  push_cast
  ring
theorem wrong_stepPhi_01_real (n : GrowNums) : ¬ ((stepPhi n (0, 1)).toReal =
    n.gH * ((1 + n.τ * n.r * n.E) * (n.e * n.r * n.Z * (n.c / n.r * n.Y * (n.r / 2))) + n.τ * n.r * ((n.Y * n.Y + n.e * n.r * n.Z * n.Z) / 2 + 2 * n.E))) := by
  rw [stepPhi_01_eq]
  have : ((n.gH : ℝ≥0∞) * ((1 + ((n.τ * n.r : ℝ≥0) : ℝ≥0∞) * n.E) * (((n.e * n.r : ℝ≥0) : ℝ≥0∞) * n.Z * (((n.c / n.r : ℝ≥0) : ℝ≥0∞) * n.Y * ((n.r / 2 : ℝ≥0) : ℝ≥0∞))) +
      ((n.τ * n.r : ℝ≥0) : ℝ≥0∞) * (halfN * (n.Y * n.Y + ((n.e * n.r : ℝ≥0) : ℝ≥0∞) * n.Z * n.Z) + 2 * n.E))) =
      ((n.gH * ((1 + n.τ * n.r * n.E) * ((n.e * n.r : ℝ≥0) * n.Z * ((n.c / n.r : ℝ≥0) * n.Y * (n.r / 2 : ℝ≥0))) +
      (n.τ * n.r : ℝ≥0) * (halfN * (n.Y * n.Y + (n.e * n.r : ℝ≥0) * n.Z * n.Z) + 2 * n.E)) : ℝ≥0) : ℝ≥0∞) := by
    push_cast; rfl
  rw [this, ENNReal.coe_toReal]
  push_cast
  simp only [halfN]
  push_cast
  ring
end Slope
section SlopeLe
theorem wrong_wE_supS_bound (φ : ℕ × ℕ → ℝ≥0∞) {t D : ℝ≥0∞} (hstep : ∑' ij : ℕ × ℕ, φ ij * (t ^ ij.1 * D ^ ij.2) ≤ D) : ¬ (wE t (supS (iterE φ)) ≤ D) := by
  have hbound : ∀ n, wE t (iterE φ n) ≤ D := by
    intro n
    induction n with
    | zero => simp [iterE, wE_zero]
    | succ n ih =>
      rw [iterE, wE_TE]
      exact le_trans (ENNReal.tsum_le_tsum fun ij => mul_le_mul' le_rfl (mul_le_mul' le_rfl (pow_le_pow_left' ih _))) hstep
  exact wE_supS_le t D (iterE_mono φ) hbound
theorem wrong_slope_le (n : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) {ρ : ℝ} (hρ : 0 < ρ) (hr : (n.r : ℝ) = ρ)
    (hgH : (n.gH : ℝ) = 1) {XA : ℝ} (hXA0 : 0 ≤ XA) : ¬ (XA * slopeG n.Y n.c n.Z n.E ρ n.e n.τ n.w Gn ≤ curvSer n.c n.Y n.Z Gn ρ (1 / n.w) XA (eStar n) 1) := by
  have ht0' : (0 : ℝ) < t := by exact_mod_cast ht0
  have hw0 : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have hstep := grow_test_hyp n ht htest
  have hsupB := wE_supS_bound (stepPhi n) hstep
  have hsupF : wE (ENNReal.ofReal (t : ℝ)) (supS (iterE (stepPhi n))) ≠ ⊤ := by
    rw [ENNReal.ofReal_coe_nnreal]; exact ne_top_of_le_ne_top ENNReal.coe_ne_top hsupB
  obtain ⟨hfin, hsum, -⟩ := re_summable ht0' hsupF
  have he0 : ∀ k, 0 ≤ eStar n k := fun k => ENNReal.toReal_nonneg
  have hlow := curvSer_one_ge (c0 := n.c) (Y0 := n.Y) (Z0 := n.Z) (G0 := Gn) (ρ := ρ) (ϑ := 1 / (n.w : ℝ)) (XA := XA) (t := t) n.c.coe_nonneg n.Y.coe_nonneg n.Z.coe_nonneg hρ
    (by positivity) hXA0 ht0' he0 hsum
  set x := eStar n 1 with hx
  have hx0 : 0 ≤ x := he0 1
  refine le_trans ?_ hlow
  refine mul_le_mul_of_nonneg_left ?_ hXA0
  unfold slopeG
  simp only []
  split_ifs with hq
  · -- q < 1
    set τ : ℝ := (n.τ : ℝ) with hτ
    set a : ℝ := (1 + τ * ρ * n.E) * (n.Y + n.e * ρ * n.Z * (n.Z / n.w + n.c / ρ)) with ha
    have hqq : (τ * ρ * ((n.Y * n.Y + n.e * ρ * n.Z * n.Z) / 2 + 2 * n.E) + (1 + τ * ρ * n.E) * n.e * ρ * n.Z * (n.c * n.Y / 2)) < 1 := hq
    -- the coefficients of the least solution
    have hfix := fix_one_ge (stepPhi n) (supS (iterE (stepPhi n))) (supS_iterE_fix _)
    have h10 : (stepPhi n (1, 0)).toReal = a := by
      rw [stepPhi_10_real, hgH, hr]; ring
    have h01 : (stepPhi n (0, 1)).toReal = τ * ρ * ((n.Y * n.Y + n.e * ρ * n.Z * n.Z) / 2 + 2 * n.E) + (1 + τ * ρ * n.E) * n.e * ρ * n.Z * (n.c * n.Y / 2) := by
      rw [stepPhi_01_real, hgH, hr]; field_simp; ring
    have hx1 : (supS (iterE (stepPhi n))) 1 ≠ ⊤ := hfin 1
    have hle1 : stepPhi n (1, 0) ≤ (supS (iterE (stepPhi n))) 1 := le_trans le_self_add hfix
    have hle2 : stepPhi n (0, 1) * (supS (iterE (stepPhi n))) 1 ≤ (supS (iterE (stepPhi n))) 1 := le_trans le_add_self hfix
    have hreal := ENNReal.toReal_mono hx1 hfix
    rw [ENNReal.toReal_add (ne_top_of_le_ne_top hx1 hle1) (ne_top_of_le_ne_top hx1 hle2), ENNReal.toReal_mul, h10, h01] at hreal
    have hxx : a + (τ * ρ * ((n.Y * n.Y + n.e * ρ * n.Z * n.Z) / 2 + 2 * n.E) + (1 + τ * ρ * n.E) * n.e * ρ * n.Z * (n.c * n.Y / 2)) * x ≤ x := hreal
    set q : ℝ := τ * ρ * ((n.Y * n.Y + n.e * ρ * n.Z * n.Z) / 2 + 2 * n.E) + (1 + τ * ρ * n.E) * n.e * ρ * n.Z * (n.c * n.Y / 2) with hqdef
    have hq0 : 0 < 1 - q := by linarith
    have hdE : a / (1 - q) ≤ x := by
      rw [div_le_iff₀ hq0]; nlinarith [hxx]
    have hcoef : 0 ≤ (n.c : ℝ) ^ 2 * n.Y / 2 + n.c * ρ * n.Z / 2 := by positivity
    calc _ = 1 / (n.w : ℝ) * Gn + n.c * (1 / (n.w : ℝ) * n.Z + n.c / ρ) + (a / (1 - q)) * ((n.c : ℝ) ^ 2 * n.Y / 2 + n.c * ρ * n.Z / 2) := by
          rw [ha]; ring
      _ ≤ _ := by gcongr
  · have : 0 ≤ (1 / (n.w : ℝ)) * (Gn : ℝ) + n.c * (1 / (n.w : ℝ) * n.Z + n.c / ρ) + x * ((n.c : ℝ) ^ 2 * n.Y / 2 + n.c * ρ * n.Z / 2) := by positivity
    exact this
end SlopeLe
end DSS.NKMajorantSlope

-- NKHypCurv4
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv4
section Final
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
open scoped NNReal
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_fix_of_ballContr {e : ℝ} {ω : ℂ} {Y₀ E₀ : S ρ} {t : ℝ} (ht : 0 < t) {δ : XP ρ →L[ℂ] ℂ} {L : XP ρ →L[ℂ] S ρ} (hE₀ : E₀ = Efix ρ e ω Y₀)
    (hb : BallContr e ω Y₀ E₀ δ L t) : ¬ (E₀ = Phi ρ e ω Y₀ E₀) := by
  obtain ⟨-, -, -, -, -, -, hfix⟩ := fieldD_fix hb (h := (0 : XP ρ)) (by simpa using ht)
  simp only [fieldD, fieldF, map_zero, add_zero, ← hE₀, sub_self] at hfix
  have : Phi ρ e ω Y₀ (E₀ + 0) - E₀ = 0 := by simpa using hfix.symm
  rw [add_zero] at this
  exact (sub_eq_zero.1 this).symm
theorem wrong_hcurv_of_nodes4 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (g : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (htr : (t : ℝ) = r₂) (ht : t < g.w) (hgw : (g.w : ℝ) = n.fld.wlow) (htest : growStep g t D ≤ D)
    (hgH : (g.gH : ℝ) = 1) (hgr : (g.r : ℝ) = ρ) (hemax : ∀ s : ℝ, |s| ≤ 1 → n.c + n.h * s ≤ (g.e : ℝ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hnode : ∀ s : ℝ, |s| ≤ 1 → ∀ ω : ℝ, ω ≠ 0 → (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) →
      (g.w : ℝ) ≤ |ω| → ∃ Y₀ E₀ : S ρ, (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * s) : EOdd ρ) : XP ρ)).1 = Y₀ ∧ E₀ = Efix ρ (n.c + n.h * s) (ω : ℂ) Y₀ ∧
        ‖(kInj ρ (XhP n.K' (blockCo n.J n.M) Mat (s : ℂ))).comp (Aop ρ 0 (n.c + n.h * s) (ω : ℂ))‖ ≤ XA ∧
        BallContr (n.c + n.h * s) (ω : ℂ) Y₀ E₀ (omegaL ρ) (yL ρ) t ∧
        ‖Y₀‖ ≤ g.Y ∧ ‖cOf ρ E₀‖ ≤ g.c ∧ ‖Zof ρ (ω : ℂ) Y₀ E₀‖ ≤ g.Z ∧ ‖Gof ρ (ω : ℂ) Y₀ E₀‖ ≤ Gn ∧ ‖E₀‖ ≤ g.E)
    {Sup s0 s1 : ℝ} (hSup : XA * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup) (hs0 : s0 ≤ XA * Gn)
    (hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)
    (harith : 2 * (Sup - s0 - r₂ * s1) / (r₂ - n.r) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have ht0 : (0 : ℝ) < t := by rw [htr]; exact lt_of_le_of_lt hr0 hr₂
  have hρ : 0 < ρ := Fact.out
  have ht0' : 0 < t := by exact_mod_cast ht0
  have htw : (t : ℝ) < g.w := by exact_mod_cast ht
  refine hcurv_of_nodes3 n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw hok hr₂ hr₂R hr₂w g Gn htr ht hgw htest hXA0 (fun s hs ω hω hωc hwω => ?_) hSup hs0 (hs1.trans (slope_le g Gn ht0' ht htest hρ hgr hgH hXA0)) harith
  obtain ⟨Y₀, E₀, hY₀, hE₀, hXA, hb, hY, hc, hZ, hG, hE⟩ := hnode s hs ω hω hωc hwω
  have hmem := hmemBox n hab' hs
  have hfix := fix_of_ballContr ht0 hE₀ hb
  refine ⟨Y₀, E₀, hY₀, hE₀, hXA, ?_, hb, hY, hc, hZ, hG⟩
  exact fmaj_field g ht0 htw hgr (ha0.trans hmem.1) (hemax s hs) hω hwω (omegaL ρ) norm_omegaL_le (yL ρ) norm_yL_le Y₀ E₀ (by rw [hgH]) hY hc hZ hE hfix
end Final
end DSS.NKHypCurv4

