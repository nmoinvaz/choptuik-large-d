import DSS.NKHigh
import DSS.NKWideWeights

/-!
# The derivative of the field and the column `δG` in the exponential weights (proof/A_all.md §3, §6; nk_point.py:215, 337; row 82; #1329)

The program's `Norms(mt, sigma=σ, x=x)` computes, from the norms of the fields `c, W, G, Y₁, Z₁, R₁` in a weight, the scalars
`q = Z₁W/2 + R₁`, `d₀ = (Y₁ + Z₁c/r)/(1−q)`, `op = c²/r + d₀ (cW + rG)/2` (`r = ρx`). Here the same scalars bound the centred norms
`Bd (vW r σ μ₀)` of the derivative `dE k` of the field and of `δG` for a column `k` at the harmonic `μ₀`
(`NKWideWeights.lean` has the calculus of `Bd`).

* `dPhiE`, `hasDerivAt_Phi_E`, `D_E_apply`: `∂_EΦ g = H(Z₁ B(W · ½∫g) + R₁ g)`, with `Z₁ = (1 + e₁uE)(e u Z)`, `R₁ = e₁u(P − 2E)`.
* `bd_neumann`: `d = A d + b`, with `A` a contraction of `S ρ` that maps `Bd v C` into `Bd v (qC)`, `q < 1`, gives `Bd v (C_b/(1−q)) d`.
* `dE_bd`: `Bd (vW r σ μ₀) (d₀ K) (dE k)` if `Bd (vW r σ μ₀) K k₁`.
* `deltaG_bd`: the bounds of `½∫dE k`, `Id·G`, `c·B(Id·W + c k₁)`.

Hypotheses (named, not proved here): the `Bd (uW r σ)` bounds of the fields, the numbers `Norms` of the program; `FieldContr`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideColumn

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]
theorem hasDerivAt_cOf (E g : S ρ) : HasDerivAt (fun t : ℂ => cOf ρ (E + t • g)) (cOf ρ E * ((1/2:ℂ) • integ ρ 0 g)) 0 := by
  have h0 : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0:ℂ)) g)
  have h1 : HasDerivAt (fun t : ℂ => (1 / 2 : ℂ) • integ ρ 0 (E + t • g)) ((1 / 2 : ℂ) • integ ρ 0 g) 0 := by
    have := ((integ ρ 0 : S ρ →L[ℂ] S ρ)).hasFDerivAt.comp_hasDerivAt (0:ℂ) h0
    exact (this.const_smul (1/2:ℂ))
  have h3 := (hasFDerivAt_exp (𝕂 := ℂ) (x := (1 / 2 : ℂ) • integ ρ 0 (E + (0:ℂ) • g))).comp_hasDerivAt (0:ℂ) h1
  unfold cOf
  convert h3 using 1
  · rfl
  · simp

/-- `Z₁ = (1 + e₁ u E)(e u Z)`. -/
noncomputable def Z1of (e : ℝ) (ω : ℂ) (Y E : S ρ) : S ρ :=
  (1 + (e1 e : ℂ) • (uEl ρ * E)) * ((e : ℂ) • (uEl ρ * Zof ρ ω Y E))

/-- `R₁ = e₁ u (P − 2E)`. -/
noncomputable def R1of (e : ℝ) (ω : ℂ) (Y E : S ρ) : S ρ :=
  (e1 e : ℂ) • (uEl ρ * (Pof ρ e ω Y E - (2 : ℂ) • E))

/-- `∂_E Φ g = H(Z₁ B(W · ½∫g) + R₁ g)`. -/
noncomputable def dPhiE (e : ℝ) (ω : ℂ) (Y E g : S ρ) : S ρ :=
  Hop ρ 0 e (Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * ((1 / 2 : ℂ) • integ ρ 0 g)) + R1of e ω Y E * g)

theorem hasDerivAt_Phi_E (e : ℝ) (ω : ℂ) (Y E g : S ρ) :
    HasDerivAt (fun t : ℂ => Phi ρ e ω Y (E + t • g)) (dPhiE e ω Y E g) 0 := by
  set Id : S ρ := (1 / 2 : ℂ) • integ ρ 0 g with hId
  have hc := hasDerivAt_cOf E g
  have hW : HasDerivAt (fun t : ℂ => Wof ρ Y (E + t • g)) (cOf ρ E * Id * Y) 0 := by
    exact HasDerivAt.congr_deriv (hc.mul_const Y) rfl
  have hZ : HasDerivAt (fun t : ℂ => Zof ρ ω Y (E + t • g)) (Bop ρ 0 ω (cOf ρ E * Id * Y)) 0 :=
    (Bop ρ 0 ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hW
  have hZZ := hZ.mul hZ
  simp only [zero_smul, add_zero] at hZZ
  have hE : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω Y (E + t • g))
      ((e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ)).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) (by
      simp only [Algebra.smul_def]
      simp only [Function.comp_apply, Zof, Wof] at *
      linear_combination ((algebraMap ℂ (S ρ)) (e : ℂ) * (uEl ρ * (Bop ρ 0 ω (cOf ρ E * Y) * Bop ρ 0 ω (cOf ρ E * Id * Y)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, Pi.smul_apply, Pi.add_apply, Pi.mul_apply]
  have hQ := hP.add ((((hE.mul (hP.sub hE))).const_mul (uEl ρ)).const_smul (e1 e : ℂ))
  simp only [Pi.sub_apply, zero_smul, add_zero] at hQ
  have hH := (Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hQ
  unfold Phi
  refine hH.congr_deriv ?_
  unfold dPhiE Z1of R1of
  have hWe : Wof ρ Y E * Id = cOf ρ E * Id * Y := by unfold Wof; ring
  rw [hWe]
  congr 1
  simp only [Algebra.smul_def, map_ofNat]
  ring

/-- **`∂_EΦ` along `g`**: `D (g, 0) = dPhiE`. -/
theorem D_E_apply {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) (g : S ρ) :
    fderiv ℂ (PhiJ ρ e) (E₀, x₀) (g, 0) = dPhiE e x₀.2 x₀.1 E₀ g := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hd : HasDerivAt (fun t : ℂ => PhiJ ρ e (E₀ + t • g, x₀)) (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (g, 0)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E₀ + t • g, x₀) : S ρ × (S ρ × ℂ))) (g, 0) 0 := by
      refine HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)
      simpa using HasDerivAt.const_add E₀ (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
    have h2 : HasFDerivAt (PhiJ ρ e) (fderiv ℂ (PhiJ ρ e) (E₀, x₀))
        ((fun t : ℂ => ((E₀ + t • g, x₀) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  exact hd.unique (hasDerivAt_Phi_E e x₀.2 x₀.1 E₀ g)

/-- **Neumann series in `Bd`**: `d = A d + b`, `A` a contraction of `S ρ` that maps `Bd v C` into `Bd v (qC)` for every
`C ≥ 0`, `q < 1`, and `b` in `Bd v C_b`, give `d` in `Bd v (C_b/(1−q))`. -/
theorem bd_neumann {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {A : S ρ →L[ℂ] S ρ} {q qp : ℝ} (hq0 : 0 ≤ q) (hq : q < 1)
    (hqp0 : 0 ≤ qp) (hqp : qp < 1) (hAqp : ‖A‖ ≤ qp)
    (hA : ∀ (g : S ρ) (C : ℝ), 0 ≤ C → Bd v C g → Bd v (q * C) (A g)) {b d : S ρ} {Cb : ℝ} (hb : Bd v Cb b)
    (hd : d = A d + b) : Bd v (Cb / (1 - q)) d := by
  have hCb : 0 ≤ Cb := hb.nonneg
  have hsum : ∀ N : ℕ, d = (∑ i ∈ Finset.range N, (A ^ i) b) + (A ^ N) d := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      have e1 : (A ^ N) d = (A ^ (N + 1)) d + (A ^ N) b := by
        have : (A ^ (N + 1)) d = (A ^ N) (A d) := by rw [pow_succ]; rfl
        rw [this, ← map_add, ← hd]
      rw [Finset.sum_range_succ]
      nth_rewrite 1 [ih]
      rw [e1]; abel
  have hpow : ∀ i : ℕ, Bd v (q ^ i * Cb) ((A ^ i) b) := by
    intro i
    induction i with
    | zero => simpa using hb
    | succ i ih =>
      have := hA _ _ (mul_nonneg (pow_nonneg hq0 i) hCb) ih
      rw [pow_succ', mul_assoc]
      have e : (A ^ (i + 1)) b = A ((A ^ i) b) := by rw [pow_succ']; rfl
      rw [e]; exact this
  have hpart : ∀ N : ℕ, Bd v (Cb * ∑ i ∈ Finset.range N, q ^ i) (∑ i ∈ Finset.range N, (A ^ i) b) := by
    intro N
    induction N with
    | zero => simpa using Bd.zero (v := v) (C := 0) le_rfl
    | succ N ih =>
      rw [Finset.sum_range_succ, Finset.sum_range_succ]
      have := ih.add hv (hpow N)
      refine this.mono_C (le_of_eq ?_)
      ring
  have hlim : Tendsto (fun N : ℕ => ∑ i ∈ Finset.range N, (A ^ i) b) atTop (𝓝 d) := by
    have hbd : ∀ N : ℕ, ‖(A ^ N) d‖ ≤ qp ^ N * ‖d‖ := by
      intro N
      induction N with
      | zero => simp
      | succ N ih =>
        have : (A ^ (N + 1)) d = A ((A ^ N) d) := by rw [pow_succ']; rfl
        rw [this, pow_succ']
        calc ‖A ((A ^ N) d)‖ ≤ ‖A‖ * ‖(A ^ N) d‖ := A.le_opNorm _
          _ ≤ qp * (qp ^ N * ‖d‖) := mul_le_mul hAqp ih (norm_nonneg _) hqp0
          _ = qp * qp ^ N * ‖d‖ := by ring
    have h1 : Tendsto (fun N : ℕ => (A ^ N) d) atTop (𝓝 0) :=
      squeeze_zero_norm hbd (by simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hqp0 hqp).mul_const ‖d‖)
    have h2 : Tendsto (fun N : ℕ => d - (A ^ N) d) atTop (𝓝 d) := by simpa using tendsto_const_nhds.sub h1
    exact h2.congr fun N => sub_eq_of_eq_add (hsum N)
  refine Bd.of_tendsto hlim (Eventually.of_forall fun N => (hpart N).mono_C ?_)
  have h1q : 0 < 1 - q := by linarith
  have hgeo : ∑ i ∈ Finset.range N, q ^ i ≤ 1 / (1 - q) := by
    rw [le_div_iff₀ h1q, mul_comm, mul_neg_geom_sum]
    nlinarith [pow_nonneg hq0 N]
  calc Cb * ∑ i ∈ Finset.range N, q ^ i ≤ Cb * (1 / (1 - q)) := mul_le_mul_of_nonneg_left hgeo hCb
    _ = Cb / (1 - q) := by ring

end DSS.NKWideColumn
