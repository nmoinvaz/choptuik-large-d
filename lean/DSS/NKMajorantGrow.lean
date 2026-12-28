import DSS.NKMajorant
import Mathlib.RingTheory.PowerSeries.Basic

/-!
# `grow`'s step is a series `Φ(t, d)` with coefficients `≥ 0` (`nk_point.py` `grow`; #1329, leancurv3, proof/FORMAL.md row 124)

`grow(n, r, e, de = 0, y1 = t, k = 1/(1 − t/w₀), dE, gH)` of `nk_point.py` iterates the scalar map
`step(d) = dE + gH (maj(y, Z(d), E₀ + d, e) − base) + 1e-12 base`, with `y = Y + t`, `maj(y, z, E, e) = p + τ r E (p + E)`, `p = (y² + e r z²)/2`, `τ = e/(1 − e)`,
`W(d) = c (exp(r d/2) y − Y)`, `Z(d) = k (Z₀ + W(d)/r)`, `base = maj(Y, Z₀, E₀, e)`. `curvature` calls it with `de = 0` (and `dE = 0`, `gH = 1`); the file has `dE`, `gH` and the slack `eta` (`1e-12 base`)
as numbers `≥ 0`.

* `GrowNums`: the norms `Y, c, Z₀, E₀`, `r > 0`, `e ∈ [0, 1)`, `w₀ > 0`, `dE`, `gH`, `eta` of the program, all `≥ 0` (as `ℝ≥0`).
* `growStep n t d`: the program's `step` as a real number, written as the program writes it.
* `stepPhi n : ℕ × ℕ → ℝ≥0∞`: the coefficients `φᵢⱼ` of a power series in `(t, d)` built from the rules of nonnegative series (sum, product, the geometric series `k`, the series of `exp(r d/2)`): in
  `PowerSeries (PowerSeries ℝ≥0∞)`, whose evaluation `∑' φᵢⱼ tⁱ dʲ` is a ring homomorphism (`evHom`).
* `grow_step_series`: for `t < w₀`, `∑' φᵢⱼ tⁱ dʲ = growStep n t d` (as `ENNReal.ofReal`). There is no subtraction in the series: `maj(y, Z(d), E₀ + d) − base` is written out as the sum of its terms in `Δp`,
  `k − 1 = (t/w₀) k` and `exp(r d/2) − 1`.
* `grow_test_hyp`: `grow`'s test `step(d) ≤ d` is the hypothesis `Φ(t, d) ≤ d` of `implicit_series` (row 121); `grow_least_solution` applies it.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKMajorantGrow

open DSS.NKMajorant PowerSeries
open scoped ENNReal NNReal

section Ev

variable {R : Type*} [CommSemiring R]

/-- `Σ ψ(aₖ) tᵏ` for a series with coefficients `aₖ`. -/
noncomputable def evPS (ψ : R →+* ℝ≥0∞) (t : ℝ≥0∞) (f : PowerSeries R) : ℝ≥0∞ := ∑' k, ψ (coeff k f) * t ^ k

/-- The evaluation `f ↦ Σ ψ(aₖ) tᵏ` is a ring homomorphism (the coefficient of a product is a finite sum). -/
noncomputable def evHom (ψ : R →+* ℝ≥0∞) (t : ℝ≥0∞) : PowerSeries R →+* ℝ≥0∞ where
  toFun := evPS ψ t
  map_one' := by
    unfold evPS
    rw [tsum_eq_single 0 (fun k hk => by simp [coeff_one, hk])]
    simp
  map_mul' f g := by
    have h : ∀ k, ψ (coeff k (f * g)) = cE (fun k => ψ (coeff k f)) (fun k => ψ (coeff k g)) k := fun k => by
      rw [coeff_mul, map_sum]
      simp only [map_mul, cE]
    have := wE_cE t (fun k => ψ (coeff k f)) (fun k => ψ (coeff k g))
    unfold wE at this
    simp only [evPS, h]
    exact this
  map_zero' := by simp [evPS]
  map_add' f g := by
    simp only [evPS, map_add, add_mul]
    exact ENNReal.tsum_add

end Ev

/-- Series in two variables `(t, d)` with coefficients in `[0, ∞]`: `φ = Σᵢ (Σⱼ φᵢⱼ dʲ) tⁱ`. -/
abbrev Ser : Type := PowerSeries (PowerSeries ℝ≥0∞)

/-- The evaluation at `(t, d)`: `Σᵢ (Σⱼ φᵢⱼ dʲ) tⁱ`. -/
noncomputable def ev2 (t d : ℝ≥0∞) : Ser →+* ℝ≥0∞ := evHom (evHom (RingHom.id ℝ≥0∞) d) t

/-- The constant series `a`. -/
noncomputable def cs (a : ℝ≥0) : Ser := PowerSeries.C (PowerSeries.C (a : ℝ≥0∞))

/-- The variable `t`. -/
noncomputable def tV : Ser := PowerSeries.X

/-- The variable `d`. -/
noncomputable def dV : Ser := PowerSeries.C PowerSeries.X

theorem ev2_eq (t d : ℝ≥0∞) (φ : Ser) : ev2 t d φ = ∑' ij : ℕ × ℕ, coeff ij.2 (coeff ij.1 φ) * (t ^ ij.1 * d ^ ij.2) := by
  show ∑' i, (∑' j, coeff j (coeff i φ) * d ^ j) * t ^ i = _
  rw [ENNReal.tsum_prod (f := fun i j => coeff j (coeff i φ) * (t ^ i * d ^ j))]
  refine tsum_congr fun i => ?_
  rw [← ENNReal.tsum_mul_right]
  refine tsum_congr fun j => ?_
  ring

theorem ev2_cs (t d : ℝ≥0∞) (a : ℝ≥0) : ev2 t d (cs a) = a := by
  show ∑' i, (∑' j, coeff j (coeff i (cs a)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 0 (fun i hi => by simp [cs, coeff_C, hi])]
  rw [tsum_eq_single 0 (fun j hj => by simp [cs, coeff_C, hj])]
  simp [cs, coeff_C]

theorem ev2_tV (t d : ℝ≥0∞) : ev2 t d tV = t := by
  show ∑' i, (∑' j, coeff j (coeff i (tV)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 1 (fun i hi => by simp [tV, coeff_X, hi])]
  simp [tV, coeff_X]

theorem ev2_dV (t d : ℝ≥0∞) : ev2 t d dV = d := by
  show ∑' i, (∑' j, coeff j (coeff i (dV)) * d ^ j) * t ^ i = _
  rw [tsum_eq_single 0 (fun i hi => by simp [dV, coeff_C, hi])]
  rw [tsum_eq_single 1 (fun j hj => by simp [dV, coeff_C, coeff_X, hj])]
  simp [dV, coeff_C, coeff_X]

/-- The geometric series `Σᵢ aⁱ tⁱ`: `k = 1/(1 − t/w₀)` for `a = 1/w₀`. -/
noncomputable def geomS (a : ℝ≥0) : Ser := PowerSeries.mk fun i => PowerSeries.C ((a ^ i : ℝ≥0) : ℝ≥0∞)

/-- The series of `exp(b d) − 1`: `Σ_{j ≥ 1} bʲ dʲ/j!` (the term of `j = 0` is left out, so that no subtraction is needed). -/
noncomputable def xmS (b : ℝ≥0) : Ser := PowerSeries.C (PowerSeries.mk fun j => if j = 0 then 0 else (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞))

theorem ev2_geom (t d : ℝ≥0∞) (a : ℝ≥0) : ev2 t d (geomS a) = (1 - a * t)⁻¹ := by
  show ∑' i, (∑' j, coeff j (coeff i (geomS a)) * d ^ j) * t ^ i = _
  rw [← ENNReal.tsum_geometric]
  refine tsum_congr fun i => ?_
  rw [tsum_eq_single 0 (fun j hj => by simp only [geomS, coeff_mk, coeff_C, hj, ite_false, zero_mul])]
  simp only [geomS, coeff_mk, coeff_C, ite_true, pow_zero, mul_one, ENNReal.coe_pow, mul_pow]

theorem ev2_xm (t : ℝ≥0∞) (b d : ℝ≥0) :
    ev2 t d (xmS b) = (((Real.exp (b * d) - 1).toNNReal : ℝ≥0) : ℝ≥0∞) := by
  have h1 : ev2 t d (xmS b) = ∑' j : ℕ, (if j = 0 then 0 else (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞)) * (d : ℝ≥0∞) ^ j := by
    show ∑' i, (∑' j, coeff j (coeff i (xmS b)) * (d : ℝ≥0∞) ^ j) * t ^ i = _
    rw [tsum_eq_single 0 (fun i hi => by simp [xmS, coeff_C, hi])]
    simp [xmS, coeff_C]
  have hexp : ENNReal.ofReal (Real.exp (b * d)) = ∑' j : ℕ, (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j := by
    have hs := NormedSpace.expSeries_div_hasSum_exp (𝔸 := ℝ) ((b : ℝ) * d)
    rw [← Real.exp_eq_exp_ℝ] at hs
    rw [← hs.tsum_eq, ENNReal.ofReal_tsum_of_nonneg (fun n => by positivity) hs.summable]
    refine tsum_congr fun j => ?_
    rw [← ENNReal.ofReal_coe_nnreal (p := (d : ℝ≥0)) , ← ENNReal.ofReal_pow (NNReal.coe_nonneg _), ← ENNReal.ofReal_coe_nnreal (p := b ^ j / (j.factorial : ℝ≥0)),
      ← ENNReal.ofReal_mul (NNReal.coe_nonneg _)]
    congr 1
    push_cast
    ring
  have h2 := ENNReal.tsum_eq_add_tsum_ite (f := fun j : ℕ => (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j) 0
  have h2' : ∑' j : ℕ, (((b ^ j / (j.factorial : ℝ≥0)) : ℝ≥0) : ℝ≥0∞) * (d : ℝ≥0∞) ^ j = 1 + ev2 t d (xmS b) := by
    refine h2.trans ?_
    rw [h1]
    congr 1
    · simp
    · exact tsum_congr fun j => by split_ifs <;> simp
  have hge : 1 ≤ Real.exp (b * d) := Real.one_le_exp (by positivity)
  have h4 : ENNReal.ofReal (Real.exp (b * d)) = 1 + (((Real.exp (b * d) - 1).toNNReal : ℝ≥0) : ℝ≥0∞) := by
    change ENNReal.ofReal (Real.exp (b * d)) = 1 + ENNReal.ofReal (Real.exp (b * d) - 1)
    conv_lhs => rw [show Real.exp (b * d) = 1 + (Real.exp (b * d) - 1) by ring]
    rw [ENNReal.ofReal_add zero_le_one (by linarith)]
    simp
  rw [hexp, h2'] at h4
  exact (ENNReal.add_right_inj ENNReal.one_ne_top).1 h4


/-- The numbers of `grow` (`n["Y"]`, `n["c"]`, `n["Z"]`, `n["E"]` the norms at the center, `r = ρ`, `e`, `w₀`, the constants `dE`, `gH`, and the slack `eta` that the program adds, `1e-12 base`), all `≥ 0`. -/
structure GrowNums where
  Y : ℝ≥0
  c : ℝ≥0
  Z : ℝ≥0
  E : ℝ≥0
  r : ℝ≥0
  e : ℝ≥0
  w : ℝ≥0
  τ : ℝ≥0
  dE : ℝ≥0
  gH : ℝ≥0
  eta : ℝ≥0
  hr : 0 < r
  hw : 0 < w
  he : e < 1
  hτ : (τ : ℝ) = (e : ℝ) / (1 - (e : ℝ))

/-- **The program's `step(d)`** at `y1 = t`, `k = 1/(1 − t/w₀)`, `de = 0`, written as `grow` writes it:
`dE + gH (maj(y, Z(d), E₀ + d) − base) + eta`, `maj(y, z, E) = p + τ r E (p + E)`, `p = (y² + e r z²)/2`, `Z(d) = k (Z₀ + W(d)/r)`, `W(d) = c (exp(r d/2) y − Y)`, `y = Y + t`. -/
noncomputable def growStep (n : GrowNums) (t d : ℝ) : ℝ :=
  let y := (n.Y : ℝ) + t
  let k := 1 / (1 - t / n.w)
  let W := n.c * (Real.exp (n.r * d / 2) * y - n.Y)
  let Z := k * (n.Z + W / n.r)
  let p := fun y z : ℝ => (y * y + n.e * n.r * z * z) / 2
  let maj := fun y z E : ℝ => p y z + n.τ * n.r * E * (p y z + E)
  n.dE + n.gH * (maj y Z (n.E + d) - maj n.Y n.Z n.E) + n.eta

/-- The step with the subtractions done: `ζ = Z(d) − Z₀`, `Δp = p(y, Z(d)) − p(Y, Z₀)`, and
`maj(y, Z(d), E₀ + d) − base = Δp + τ r (E₀ (Δp + d) + d (p₀ + E₀ + Δp + d))`, with `k − 1 = k1` and `exp(r d/2) − 1 = xm`. Every operation is a sum or a product, so it holds in any commutative semiring. -/
def stepPoly {S : Type*} [CommSemiring S] (Y Z E cr er τr gH de half t d k1 xm : S) : S :=
  let ζ := k1 * Z + (1 + k1) * cr * (Y * xm + t * (1 + xm))
  let Δp := half * (2 * Y * t + t * t + er * (2 * Z * ζ + ζ * ζ))
  let p0 := half * (Y * Y + er * Z * Z)
  de + gH * (Δp + τr * (E * (Δp + d) + d * (p0 + E + Δp + d)))

theorem stepPoly_map {S S' : Type*} [CommSemiring S] [CommSemiring S'] (f : S →+* S') (Y Z E cr er τr gH de half t d k1 xm : S) :
    f (stepPoly Y Z E cr er τr gH de half t d k1 xm) = stepPoly (f Y) (f Z) (f E) (f cr) (f er) (f τr) (f gH) (f de) (f half) (f t) (f d) (f k1) (f xm) := by
  simp [stepPoly, map_add, map_mul, map_ofNat]

/-- `1/2` as a number. -/
noncomputable def halfN : ℝ≥0 := 2⁻¹

/-- The series `k − 1 = (t/w₀) k`. -/
noncomputable def k1S (n : GrowNums) : Ser := cs n.w⁻¹ * tV * geomS n.w⁻¹

/-- The series of `grow`'s step in `(t, d)`. -/
noncomputable def stepSeries (n : GrowNums) : Ser :=
  stepPoly (cs n.Y) (cs n.Z) (cs n.E) (cs (n.c / n.r)) (cs (n.e * n.r)) (cs (n.τ * n.r)) (cs n.gH) (cs (n.dE + n.eta)) (cs halfN) tV dV (k1S n) (xmS (n.r / 2))

/-- The coefficients `φᵢⱼ` of `tⁱ dʲ` in `grow`'s step. -/
noncomputable def stepPhi (n : GrowNums) (ij : ℕ × ℕ) : ℝ≥0∞ := coeff ij.2 (coeff ij.1 (stepSeries n))


/-- `k − 1` as a number: `(t/w₀)/(1 − t/w₀)`. -/
noncomputable def k1N (n : GrowNums) (t : ℝ≥0) : ℝ≥0 := n.w⁻¹ * t * (1 - n.w⁻¹ * t)⁻¹

/-- `exp(r d/2) − 1` as a number. -/
noncomputable def xmN (n : GrowNums) (d : ℝ≥0) : ℝ≥0 := (Real.exp ((n.r / 2 : ℝ≥0) * d) - 1).toNNReal

/-- The step as a polynomial of nonnegative numbers. -/
noncomputable def stepN (n : GrowNums) (t d : ℝ≥0) : ℝ≥0 :=
  stepPoly n.Y n.Z n.E (n.c / n.r) (n.e * n.r) (n.τ * n.r) n.gH (n.dE + n.eta) halfN t d (k1N n t) (xmN n d)

theorem w_inv_mul_lt (n : GrowNums) {t : ℝ≥0} (ht : t < n.w) : n.w⁻¹ * t < 1 := by
  rw [inv_mul_lt_iff₀ n.hw]; simpa using ht

/-- `growStep` as a polynomial of real numbers, with `k − 1` and `exp(r d/2) − 1` as the numbers. -/
theorem growStep_real (n : GrowNums) (t d : ℝ) : growStep n t d = stepPoly (n.Y : ℝ) n.Z n.E ((n.c : ℝ) / n.r) ((n.e : ℝ) * n.r) ((n.τ : ℝ) * n.r) n.gH ((n.dE : ℝ) + n.eta)
    (2⁻¹ : ℝ) t d (1 / (1 - t / n.w) - 1) (Real.exp (n.r * d / 2) - 1) := by
  unfold growStep stepPoly
  simp only
  ring

theorem growStep_eq (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) : growStep n t d = (stepN n t d : ℝ) := by
  have hw : (0 : ℝ) < n.w := by exact_mod_cast n.hw
  have hr : (0 : ℝ) < n.r := by exact_mod_cast n.hr
  have htw : (t : ℝ) < n.w := by exact_mod_cast ht
  have hx : (n.w : ℝ)⁻¹ * t < 1 := by
    have := w_inv_mul_lt n ht
    exact_mod_cast this
  have hk1 : (k1N n t : ℝ) = 1 / (1 - t / n.w) - 1 := by
    unfold k1N
    have h1 : 1 - (t : ℝ) / n.w ≠ 0 := by
      have : (t : ℝ) / n.w < 1 := by rwa [div_lt_one hw]
      linarith
    rw [NNReal.coe_mul, NNReal.coe_mul, NNReal.coe_inv, NNReal.coe_inv, NNReal.coe_sub (w_inv_mul_lt n ht).le, NNReal.coe_mul, NNReal.coe_inv, NNReal.coe_one]
    have h3 : (n.w : ℝ) - t ≠ 0 := by linarith
    rw [inv_mul_eq_div]
    have h4 : 1 - (t : ℝ) / n.w = ((n.w : ℝ) - t) / n.w := by field_simp
    rw [h4]
    field_simp
    ring
  have hxm : (xmN n d : ℝ) = Real.exp (n.r * d / 2) - 1 := by
    unfold xmN
    have e : (((n.r / 2 : ℝ≥0) : ℝ) * (d : ℝ)) = n.r * d / 2 := by push_cast; ring
    rw [Real.coe_toNNReal _ (by
      rw [e]
      have : (1 : ℝ) ≤ Real.exp ((n.r : ℝ) * d / 2) := Real.one_le_exp (by positivity)
      linarith)]
    rw [e]
  have h := stepPoly_map NNReal.toRealHom n.Y n.Z n.E (n.c / n.r) (n.e * n.r) (n.τ * n.r) n.gH (n.dE + n.eta) halfN t d (k1N n t) (xmN n d)
  have h' : (stepN n t d : ℝ) = stepPoly (n.Y : ℝ) n.Z n.E ((n.c : ℝ) / n.r) ((n.e : ℝ) * n.r) ((n.τ : ℝ) * n.r) n.gH ((n.dE : ℝ) + n.eta) (2⁻¹ : ℝ) t d (k1N n t : ℝ) (xmN n d : ℝ) := by
    unfold stepN
    refine h.trans ?_
    simp [halfN]
  rw [h', hk1, hxm]
  exact growStep_real n t d


/-- **Item 2.** `grow`'s step is the series `Σ φᵢⱼ tⁱ dʲ`, `φᵢⱼ = stepPhi n (i, j) ≥ 0`, for `t < w₀` (`k = 1/(1 − t/w₀)` finite): the sum is `growStep n t d`, the program's `step(d)`. -/
theorem grow_step_series (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) :
    ∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) = ENNReal.ofReal (growStep n t d) := by
  have hL : ∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) = ev2 t d (stepSeries n) := (ev2_eq _ _ _).symm
  have hax : 1 - n.w⁻¹ * t ≠ 0 := (tsub_pos_of_lt (w_inv_mul_lt n ht)).ne'
  have hk : ev2 t d (k1S n) = (k1N n t : ℝ≥0∞) := by
    unfold k1S k1N
    rw [map_mul, map_mul, ev2_cs, ev2_tV, ev2_geom, ENNReal.coe_mul, ENNReal.coe_mul, ENNReal.coe_inv hax, ENNReal.coe_sub, ENNReal.coe_one, ENNReal.coe_mul]
  have hx : ev2 t d (xmS (n.r / 2)) = (xmN n d : ℝ≥0∞) := ev2_xm t (n.r / 2) d
  have h1 : ev2 t d (stepSeries n) = (stepN n t d : ℝ≥0∞) := by
    unfold stepSeries stepN
    have := stepPoly_map (ENNReal.ofNNRealHom) n.Y n.Z n.E (n.c / n.r) (n.e * n.r) (n.τ * n.r) n.gH (n.dE + n.eta) halfN t d (k1N n t) (xmN n d)
    rw [stepPoly_map (ev2 t d), ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_cs, ev2_tV, ev2_dV, hk, hx]
    exact this.symm
  rw [hL, h1, growStep_eq n ht, ENNReal.ofReal_coe_nnreal]

/-- **The test of `grow`**: `step(d) ≤ d` (as the program writes it, with `t < w₀`) is the hypothesis `Φ(t, d) ≤ d` of `implicit_series`. -/
theorem grow_test_hyp (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) (htest : growStep n t d ≤ d) :
    ∑' ij : ℕ × ℕ, stepPhi n ij * ((t : ℝ≥0∞) ^ ij.1 * (d : ℝ≥0∞) ^ ij.2) ≤ (d : ℝ≥0∞) := by
  rw [grow_step_series n ht]
  calc ENNReal.ofReal (growStep n t d) ≤ ENNReal.ofReal d := ENNReal.ofReal_le_ofReal htest
    _ = d := ENNReal.ofReal_coe_nnreal

/-- **The least series solution of `E = Φ(X, E)` for `grow`'s `Φ`**: if `step(d) ≤ d` then its sum at `t` is at most `d`. -/
theorem grow_least_solution (n : GrowNums) {t d : ℝ≥0} (ht : t < n.w) (htest : growStep n t d ≤ d) :
    ∃ e : Sq, TE (stepPhi n) e = e ∧ (∀ e' : Sq, TE (stepPhi n) e' ≤ e' → e ≤ e') ∧ ∑' k, e k * (t : ℝ≥0∞) ^ k ≤ d :=
  implicit_series (stepPhi n) (grow_test_hyp n ht htest)

end DSS.NKMajorantGrow
