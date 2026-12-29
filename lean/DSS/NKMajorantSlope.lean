import DSS.NKHypCurv3
import Mathlib.Algebra.TrivSqZeroExt.Basic

/-!
# The slope of `grow`'s `G` at `t = 0`: `s1 ≤ curvSer … 1` (`nk_point.py` `slope`; #1329, leancurv3, proof/FORMAL.md row 136)

`hcurv_of_majorant` takes `s1 ≤ sq 1`. For `sq = curvSer` (`NKHypCurv3`) the coefficient `curvSer 1 = XA (ϑ G₀ + g₁)` is bounded below in terms of the coefficient `e*₁` of `t` of the least series solution `e*` of `E = Φ(X, E)`
(`curvSer_one_ge`, from `cSer_zero_ge`, `cSer_one_ge`), and `e*₁ ≥ φ₁₀/(1 − φ₀₁)` (`fix_one_ge`: `e*₁ ≥ φ₁₀ + φ₀₁ e*₁`, from the fixed point `supS_iterE_fix`). The two coefficients of `grow`'s step are found with the ring homomorphism `lowH` of
`Ser` to the dual numbers (the terms of degree `(0,0)`, `(1,0)`, `(0,1)` in `(t, d)`; `stepSeries_low`): `φ₁₀ = gH (1 + τ r E)(Y + e r Z z)` and
`φ₀₁ = gH (τ r ((Y² + e r Z²)/2 + 2E) + (1 + τ r E) e r Z zE)` with `z = Z/w₀ + c/r`, `zE = c Y/2` (`stepPhi_10_eq`, `stepPhi_01_eq`). These are the `a` and `q` of `slope`.
`slope_le`: `XA · slopeG ≤ curvSer … 1`, for `gH = 1`, `q < 1` or not (`slopeG` is `0` for `q ≥ 1`, as `slope`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKMajorantSlope

open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 PowerSeries Finset
open scoped ENNReal NNReal

abbrev Dn : Type := TrivSqZeroExt ℝ≥0∞ (ℝ≥0∞ × ℝ≥0∞)

/-- The terms of `φ` of degree `(0,0)`, `(1,0)`, `(0,1)` in `(t, d)`: a ring homomorphism to the dual numbers. -/
noncomputable def lowH : Ser →+* Dn where
  toFun φ := TrivSqZeroExt.inl (coeff 0 (coeff 0 φ)) + TrivSqZeroExt.inr (coeff 0 (coeff 1 φ), coeff 1 (coeff 0 φ))
  map_one' := by
    ext <;> simp [coeff_one]
  map_zero' := by ext <;> simp
  map_add' a b := by
    ext <;> simp
  map_mul' a b := by
    ext
    · simp [coeff_mul]
    · simp [coeff_mul, Finset.Nat.antidiagonal_succ]
    · simp [coeff_mul, Finset.Nat.antidiagonal_succ]

section Images

theorem lowH_cs (a : ℝ≥0) : lowH (cs a) = TrivSqZeroExt.inl (a : ℝ≥0∞) := by
  ext <;> simp [lowH, cs]

theorem lowH_tV : lowH tV = TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞)) := by
  ext <;> simp [lowH, tV, coeff_X]

theorem lowH_dV : lowH dV = TrivSqZeroExt.inr ((0 : ℝ≥0∞), (1 : ℝ≥0∞)) := by
  ext <;> simp [lowH, dV, coeff_X]

theorem lowH_geom (a : ℝ≥0) : lowH (geomS a) = TrivSqZeroExt.inl 1 + TrivSqZeroExt.inr ((a : ℝ≥0∞), (0 : ℝ≥0∞)) := by
  ext <;> simp [lowH, geomS]

theorem lowH_xm (b : ℝ≥0) : lowH (xmS b) = TrivSqZeroExt.inr ((0 : ℝ≥0∞), (b : ℝ≥0∞)) := by
  ext <;> simp [lowH, xmS, coeff_mk]

end Images

section Low

theorem stepSeries_low (n : GrowNums) : lowH (stepSeries n) =
    stepPoly (TrivSqZeroExt.inl (n.Y : ℝ≥0∞)) (TrivSqZeroExt.inl (n.Z : ℝ≥0∞)) (TrivSqZeroExt.inl (n.E : ℝ≥0∞)) (TrivSqZeroExt.inl ((n.c / n.r : ℝ≥0) : ℝ≥0∞))
      (TrivSqZeroExt.inl ((n.e * n.r : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl ((n.τ * n.r : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl (n.gH : ℝ≥0∞))
      (TrivSqZeroExt.inl ((n.dE + n.eta : ℝ≥0) : ℝ≥0∞)) (TrivSqZeroExt.inl (halfN : ℝ≥0∞)) (TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞)))
      (TrivSqZeroExt.inr ((0 : ℝ≥0∞), (1 : ℝ≥0∞))) (TrivSqZeroExt.inl ((n.w⁻¹ : ℝ≥0) : ℝ≥0∞) * TrivSqZeroExt.inr ((1 : ℝ≥0∞), (0 : ℝ≥0∞)) *
        (TrivSqZeroExt.inl 1 + TrivSqZeroExt.inr (((n.w⁻¹ : ℝ≥0) : ℝ≥0∞), (0 : ℝ≥0∞)))) (TrivSqZeroExt.inr ((0 : ℝ≥0∞), ((n.r / 2 : ℝ≥0) : ℝ≥0∞))) := by
  unfold stepSeries
  rw [stepPoly_map lowH]
  rw [lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_cs, lowH_tV, lowH_dV, lowH_xm]
  unfold k1S
  rw [map_mul, map_mul, lowH_cs, lowH_tV, lowH_geom]

theorem stepPhi_10 (n : GrowNums) : stepPhi n (1, 0) = (lowH (stepSeries n)).snd.1 := by
  simp [stepPhi, lowH]

theorem stepPhi_01 (n : GrowNums) : stepPhi n (0, 1) = (lowH (stepSeries n)).snd.2 := by
  simp [stepPhi, lowH]

/-- `φ₁₀`: the coefficient of `t` in `grow`'s step. -/
theorem stepPhi_10_eq (n : GrowNums) : stepPhi n (1, 0) =
    n.gH * ((1 + (n.τ * n.r : ℝ≥0) * n.E) * (n.Y + (n.e * n.r : ℝ≥0) * n.Z * ((n.w⁻¹ : ℝ≥0) * n.Z + (n.c / n.r : ℝ≥0)))) := by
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

/-- `φ₀₁`: the coefficient of `d` in `grow`'s step. -/
theorem stepPhi_01_eq (n : GrowNums) : stepPhi n (0, 1) =
    n.gH * ((1 + (n.τ * n.r : ℝ≥0) * n.E) * ((n.e * n.r : ℝ≥0) * n.Z * ((n.c / n.r : ℝ≥0) * n.Y * (n.r / 2 : ℝ≥0))) +
      (n.τ * n.r : ℝ≥0) * (halfN * (n.Y * n.Y + (n.e * n.r : ℝ≥0) * n.Z * n.Z) + 2 * n.E)) := by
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

theorem supS_iterE_fix (φ : ℕ × ℕ → ℝ≥0∞) : TE φ (supS (iterE φ)) = supS (iterE φ) := by
  rw [TE_supS φ (iterE_mono φ)]
  refine le_antisymm ?_ ?_
  · refine fun k => iSup_le fun n => ?_
    exact le_iSup (fun n => iterE φ n k) (n + 1)
  · refine fun k => iSup_le fun n => ?_
    exact (iterE_mono φ (Nat.le_succ n) k).trans (le_iSup (fun m => iterE φ (m + 1) k) n)

/-- The coefficient of `t` of a fixed point: `e₁ ≥ φ₁₀ + φ₀₁ e₁`. -/
theorem fix_one_ge (φ : ℕ × ℕ → ℝ≥0∞) (e : Sq) (he : TE φ e = e) : φ (1, 0) + φ (0, 1) * e 1 ≤ e 1 := by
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

theorem cauchy_one (s s' : ℕ → ℝ) : cauchy s s' 1 = s 0 * s' 1 + s 1 * s' 0 := by
  simp [cauchy, Finset.Nat.antidiagonal_succ]

theorem cSer_one_ge {c0 ρ t : ℝ} (hc0 : 0 ≤ c0) {e : ℕ → ℝ} (he : ∀ k, 0 ≤ e k) (hρ : 0 ≤ ρ) (ht : 0 < t) (hes : Summable (fun k => e k * t ^ k)) :
    c0 * (ρ / 2 * e 1) ≤ cSer c0 ρ e 1 := by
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

theorem curvSer_one_ge {c0 Y0 Z0 G0 ρ ϑ XA t : ℝ} (hc0 : 0 ≤ c0) (hY0 : 0 ≤ Y0) (hZ0 : 0 ≤ Z0) (hρ : 0 < ρ) (hϑ : 0 ≤ ϑ) (hXA : 0 ≤ XA) (ht : 0 < t)
    {e : ℕ → ℝ} (he : ∀ k, 0 ≤ e k) (hes : Summable (fun k => e k * t ^ k)) :
    XA * (ϑ * G0 + c0 * (ϑ * Z0 + c0 / ρ) + e 1 * (c0 ^ 2 * Y0 / 2 + c0 * ρ * Z0 / 2)) ≤ curvSer c0 Y0 Z0 G0 ρ ϑ XA e 1 := by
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

/-- `nk_point.py` `slope`: `d/dt` at `t = 0` of `k(t) G(t)` (without the factor `1 − 1e-12`); `0` if `q ≥ 1`. -/
noncomputable def slopeG (Y c Z E ρ e τ w G : ℝ) : ℝ :=
  let f := 1 + τ * ρ * E
  let z := Z / w + c / ρ
  let zE := c * Y / 2
  let q := τ * ρ * ((Y * Y + e * ρ * Z * Z) / 2 + 2 * E) + f * e * ρ * Z * zE
  if q < 1 then G / w + c * ρ * (f * (Y + e * ρ * Z * z) / (1 - q)) / 2 * Z + c * (z + zE * (f * (Y + e * ρ * Z * z) / (1 - q))) else 0

theorem stepPhi_10_real (n : GrowNums) : (stepPhi n (1, 0)).toReal =
    n.gH * ((1 + n.τ * n.r * n.E) * (n.Y + n.e * n.r * n.Z * (n.Z / n.w + n.c / n.r))) := by
  rw [stepPhi_10_eq]
  have : ((n.gH : ℝ≥0∞) * ((1 + ((n.τ * n.r : ℝ≥0) : ℝ≥0∞) * n.E) * (n.Y + ((n.e * n.r : ℝ≥0) : ℝ≥0∞) * n.Z * (((n.w⁻¹ : ℝ≥0) : ℝ≥0∞) * n.Z + ((n.c / n.r : ℝ≥0) : ℝ≥0∞))))) =
      ((n.gH * ((1 + n.τ * n.r * n.E) * (n.Y + n.e * n.r * n.Z * (n.w⁻¹ * n.Z + n.c / n.r))) : ℝ≥0) : ℝ≥0∞) := by
    push_cast; rfl
  rw [this, ENNReal.coe_toReal]
  push_cast
  ring

theorem stepPhi_01_real (n : GrowNums) : (stepPhi n (0, 1)).toReal =
    n.gH * ((1 + n.τ * n.r * n.E) * (n.e * n.r * n.Z * (n.c / n.r * n.Y * (n.r / 2))) + n.τ * n.r * ((n.Y * n.Y + n.e * n.r * n.Z * n.Z) / 2 + 2 * n.E)) := by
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

theorem wE_supS_bound (φ : ℕ × ℕ → ℝ≥0∞) {t D : ℝ≥0∞} (hstep : ∑' ij : ℕ × ℕ, φ ij * (t ^ ij.1 * D ^ ij.2) ≤ D) : wE t (supS (iterE φ)) ≤ D := by
  have hbound : ∀ n, wE t (iterE φ n) ≤ D := by
    intro n
    induction n with
    | zero => simp [iterE, wE_zero]
    | succ n ih =>
      rw [iterE, wE_TE]
      exact le_trans (ENNReal.tsum_le_tsum fun ij => mul_le_mul' le_rfl (mul_le_mul' le_rfl (pow_le_pow_left' ih _))) hstep
  exact wE_supS_le t D (iterE_mono φ) hbound

/-- **`s1` of the program** (`slope`): `XA · slope ≤` the coefficient of `t` of `curvSer`. `grow`'s `gH = 1`, `n.r = ρ`. -/
theorem slope_le (n : GrowNums) (Gn : ℝ≥0) {t D : ℝ≥0} (ht0 : 0 < t) (ht : t < n.w) (htest : growStep n t D ≤ D) {ρ : ℝ} (hρ : 0 < ρ) (hr : (n.r : ℝ) = ρ)
    (hgH : (n.gH : ℝ) = 1) {XA : ℝ} (hXA0 : 0 ≤ XA) :
    XA * slopeG n.Y n.c n.Z n.E ρ n.e n.τ n.w Gn ≤ curvSer n.c n.Y n.Z Gn ρ (1 / n.w) XA (eStar n) 1 := by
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
