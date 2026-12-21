import Mathlib

/-!
# Lemma B3.1: the characteristic variable (proof/B3_borel.md §2.1; proof/FORMAL.md row 44; #1314)

Let Ω = {Re x > 0} ∖ [1, ∞) (`Omega`) and Σ = {w : |Im w| < π/2} (`Sigma`). For x ∈ Ω put T(x) = x²/(1 − x²) and
Φ(x) = ½ Log T(x) (`Phi`, Log the principal logarithm), and Ψ(w) = e^w (1 + e^{2w})^{−1/2} (`Psi`, principal power).

1. **Φ maps Ω into Σ** (`T_mem_slitPlane`, `Phi_mem_Sigma`): T(x) is never in (−∞, 0], so Log T has |Im| < π.
2. **Φ is conformal** (`hasDerivAt_Phi`): Φ′(x) = 1/(x(1 − x²)) ≠ 0 on Ω (`Phi_deriv_ne_zero`).
3. **Φ is injective on Ω** (`Phi_injOn`): e^{2Φ} = T, T is a Möbius map of x², and x² determines x for Re x > 0.
4. **Ψ is a right inverse** (`Phi_Psi`): Φ(Ψ(w)) = w for w ∈ Σ, by x²/(1 − x²) = e^{2w} for x = Ψ(w) and
   Log e^{2w} = 2w for |Im 2w| < π.
5. **Ψ maps Σ into Ω** (`Psi_mem_Omega`): Re Ψ(w) > 0 (the arguments b and −p/2 of e^w and (1 + e^{2w})^{−1/2} add up
   to less than π/2) and Ψ(w) ∉ [1, ∞) (it would make e^{2w} real and negative).
6. Hence **Φ : Ω → Σ is a bijection with inverse Ψ** (`Phi_bijOn`, `Psi_Phi`), a conformal equivalence.
7. **(0, 1) onto ℝ** (`Phi_real`, `Psi_real`, `Phi_realBij`): for x ∈ (0, 1), Φ(x) = ½ ln(x²/(1 − x²)) is real; for
   real w, Ψ(w) = e^w/√(1 + e^{2w}) ∈ (0, 1); they are inverse bijections between (0, 1) and ℝ.
8. **Boundary values** (`Phi_imag_axis`, `Phi_slit_above`, `Phi_slit_below`): as x → it (t > 0) within Ω,
   Φ → ½ ln(t²/(1 + t²)) + iπ/2, with real part < 0; as x → −it, the same with −iπ/2; as x → x₀ > 1 from
   above (Im x > 0) inside Ω, Φ → ½ ln(x₀²/(x₀² − 1)) + iπ/2, real part > 0; from below, −iπ/2.

Not in Lean: x = ∞ ↔ ±iπ/2 and the analytic continuation of Ψ to w ∉ iπ(ℤ + ½) (item 2 of the note's lemma, the
branch points), and that the note's "w(x) ± iπ/2 of B5.1(1)" is this boundary value (B5.1(1) is a statement about B5).

Each theorem that is not a control has a mutation in `review/MustFail1314d.lean`; the controls are statements proved
false: `slit_control` (the slit [1, ∞) cannot be dropped: Φ(2) has imaginary part π/2) and `bij_control` (Φ is not
injective on {Re x ≠ 0}: Φ(x) = Φ(−x)).
-/

namespace DSS.CharVariable

open Complex Set Filter Topology
open scoped Real

noncomputable section

/-- Ω = {Re x > 0} ∖ [1, ∞). -/
def Omega : Set ℂ := {x | 0 < x.re ∧ ¬(x.im = 0 ∧ 1 ≤ x.re)}

/-- Σ = {|Im w| < π/2}. -/
def Sigma : Set ℂ := {w | |w.im| < π / 2}

/-- T(x) = x²/(1 − x²). -/
def T (x : ℂ) : ℂ := x ^ 2 / (1 - x ^ 2)

/-- Φ(x) = ½ Log(x²/(1 − x²)). -/
def Phi (x : ℂ) : ℂ := (1 / 2 : ℂ) * Complex.log (T x)

/-- Ψ(w) = e^w (1 + e^{2w})^{−1/2}. -/
def Psi (w : ℂ) : ℂ := Complex.exp w * (1 + Complex.exp (2 * w)) ^ (-(1 / 2 : ℂ))

theorem one_sub_sq_ne_zero {x : ℂ} (hx : x ∈ Omega) : 1 - x ^ 2 ≠ 0 := by
  obtain ⟨ha, hn⟩ := hx
  intro h
  have h1 : 1 - (x.re * x.re - x.im * x.im) = 0 := by
    have := congrArg Complex.re h
    simpa [sq] using this
  have h2 : x.re * x.im = 0 := by
    have := congrArg Complex.im h
    simp [sq] at this
    nlinarith
  have hb : x.im = 0 := by
    rcases mul_eq_zero.1 h2 with h | h
    · linarith
    · exact h
  apply hn
  refine ⟨hb, ?_⟩
  rw [hb] at h1
  nlinarith

theorem im_T {x : ℂ} (_hx : x ∈ Omega) : (T x).im = 2 * x.re * x.im / Complex.normSq (1 - x ^ 2) := by
  unfold T
  rw [Complex.div_im]
  simp only [sq, Complex.sub_re, Complex.sub_im, Complex.one_re, Complex.one_im, Complex.mul_re, Complex.mul_im,
    Complex.normSq_apply]
  field_simp
  ring

/-- T(x) is never in (−∞, 0] for x ∈ Ω. -/
theorem T_mem_slitPlane {x : ℂ} (hx : x ∈ Omega) : T x ∈ Complex.slitPlane := by
  have hne := one_sub_sq_ne_zero hx
  have hns : 0 < Complex.normSq (1 - x ^ 2) := Complex.normSq_pos.2 hne
  rw [Complex.mem_slitPlane_iff]
  by_cases hb : x.im = 0
  · left
    have ha : x.re < 1 := by
      by_contra h
      exact hx.2 ⟨hb, not_lt.1 h⟩
    have hxr : x = (x.re : ℂ) := Complex.ext (by simp) (by simp [hb])
    have : (T x).re = x.re ^ 2 / (1 - x.re ^ 2) := by
      rw [hxr]; unfold T; norm_cast
    rw [this]
    have : 0 < 1 - x.re ^ 2 := by nlinarith [hx.1]
    exact div_pos (pow_pos hx.1 2) this
  · right
    rw [im_T hx]
    have := hx.1
    have : 2 * x.re * x.im ≠ 0 := by positivity
    exact div_ne_zero this hns.ne'

theorem Phi_im (x : ℂ) : (Phi x).im = Complex.arg (T x) / 2 := by
  unfold Phi
  rw [show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by push_cast; rfl, Complex.im_ofReal_mul, Complex.log_im]
  ring

theorem Phi_mem_Sigma {x : ℂ} (hx : x ∈ Omega) : Phi x ∈ Sigma := by
  have hT := T_mem_slitPlane hx
  have h1 : Complex.arg (T x) < π := by
    rcases (Complex.arg_le_pi (T x)).lt_or_eq with h | h
    · exact h
    · exact absurd (Complex.mem_slitPlane_iff_arg.1 hT).1 (by simpa using h)
  have h2 := Complex.neg_pi_lt_arg (T x)
  show |(Phi x).im| < π / 2
  rw [Phi_im, abs_lt]
  constructor <;> linarith

theorem T_ne_zero {x : ℂ} (hx : x ∈ Omega) : T x ≠ 0 := by
  have hx0 : x ≠ 0 := fun h => by simpa [h] using hx.1
  unfold T
  exact div_ne_zero (pow_ne_zero 2 hx0) (one_sub_sq_ne_zero hx)

theorem hasDerivAt_Phi {x : ℂ} (hx : x ∈ Omega) : HasDerivAt Phi (1 / (x * (1 - x ^ 2))) x := by
  have hne := one_sub_sq_ne_zero hx
  have hx0 : x ≠ 0 := fun h => by simpa [h] using hx.1
  have h1 : HasDerivAt (fun x : ℂ => x ^ 2) (2 * x) x := by simpa using hasDerivAt_pow 2 x
  have h2 : HasDerivAt (fun x : ℂ => 1 - x ^ 2) (-(2 * x)) x := by simpa using h1.const_sub 1
  have hT : HasDerivAt T (2 * x / (1 - x ^ 2) ^ 2) x := by
    have := h1.div h2 hne
    have e : T = (fun x : ℂ => x ^ 2) / (fun x : ℂ => 1 - x ^ 2) := rfl
    rw [e]
    convert this using 1
    ring
  have hl := (hT.clog (T_mem_slitPlane hx)).const_mul (1 / 2 : ℂ)
  have e : Phi = fun y => 1 / 2 * Complex.log (T y) := rfl
  rw [e]
  convert hl using 1
  have := T_ne_zero hx
  have e2 : T x = x ^ 2 / (1 - x ^ 2) := rfl
  rw [e2] at this ⊢
  field_simp
  try ring

/-- Φ is conformal on Ω: Φ′ ≠ 0. -/
theorem Phi_deriv_ne_zero {x : ℂ} (hx : x ∈ Omega) : 1 / (x * (1 - x ^ 2)) ≠ 0 := by
  have hx0 : x ≠ 0 := fun h => by simpa [h] using hx.1
  exact one_div_ne_zero (mul_ne_zero hx0 (one_sub_sq_ne_zero hx))

theorem exp_two_Phi {x : ℂ} (hx : x ∈ Omega) : Complex.exp (2 * Phi x) = T x := by
  unfold Phi
  rw [show (2 : ℂ) * (1 / 2 * Complex.log (T x)) = Complex.log (T x) by ring, Complex.exp_log (T_ne_zero hx)]

theorem Phi_injOn : InjOn Phi Omega := by
  intro x₁ h₁ x₂ h₂ h
  have e : T x₁ = T x₂ := by rw [← exp_two_Phi h₁, ← exp_two_Phi h₂, h]
  have n1 := one_sub_sq_ne_zero h₁
  have n2 := one_sub_sq_ne_zero h₂
  unfold T at e
  rw [div_eq_div_iff n1 n2] at e
  have e2 : (x₁ - x₂) * (x₁ + x₂) = 0 := by
    have : x₁ ^ 2 = x₂ ^ 2 := by linear_combination e
    linear_combination this
  rcases mul_eq_zero.1 e2 with h0 | h0
  · exact sub_eq_zero.1 h0
  · exfalso
    have := congrArg Complex.re h0
    simp at this
    linarith [h₁.1, h₂.1]

theorem exp2_mem_slitPlane {w : ℂ} (hw : w ∈ Sigma) : Complex.exp (2 * w) ∈ Complex.slitPlane := by
  have hb : |w.im| < π / 2 := hw
  rw [abs_lt] at hb
  rw [Complex.mem_slitPlane_iff]
  have hre : (Complex.exp (2 * w)).re = Real.exp (2 * w.re) * Real.cos (2 * w.im) := by
    rw [Complex.exp_re]; simp
  have him : (Complex.exp (2 * w)).im = Real.exp (2 * w.re) * Real.sin (2 * w.im) := by
    rw [Complex.exp_im]; simp
  by_cases h0 : w.im = 0
  · left
    rw [hre, h0]; simp [Real.exp_pos]
  · right
    rw [him]
    have : Real.sin (2 * w.im) ≠ 0 := by
      intro hs
      rcases (Real.sin_eq_zero_iff_of_lt_of_lt (by linarith) (by linarith)).1 hs with h
      exact h0 (by linarith)
    exact mul_ne_zero (Real.exp_pos _).ne' this

theorem one_add_exp2_mem_slitPlane {w : ℂ} (hw : w ∈ Sigma) :
    1 + Complex.exp (2 * w) ∈ Complex.slitPlane := by
  have h := exp2_mem_slitPlane hw
  rw [Complex.mem_slitPlane_iff] at h ⊢
  rcases h with h | h
  · left; simp; linarith
  · right; simpa using h

theorem Psi_sq {w : ℂ} (hw : w ∈ Sigma) :
    Psi w ^ 2 = Complex.exp (2 * w) / (1 + Complex.exp (2 * w)) := by
  have hv := one_add_exp2_mem_slitPlane hw
  have hsq : ((1 + Complex.exp (2 * w)) ^ (-(1 / 2 : ℂ))) ^ 2 = (1 + Complex.exp (2 * w))⁻¹ := by
    rw [← Complex.cpow_nat_mul]
    norm_num
    exact Complex.cpow_neg_one _
  have he2 : Complex.exp w ^ 2 = Complex.exp (2 * w) := by
    rw [← Complex.exp_nat_mul]
    norm_num
  unfold Psi
  rw [mul_pow, hsq, he2, div_eq_mul_inv]

theorem T_Psi {w : ℂ} (hw : w ∈ Sigma) : T (Psi w) = Complex.exp (2 * w) := by
  have hv0 : 1 + Complex.exp (2 * w) ≠ 0 := Complex.slitPlane_ne_zero (one_add_exp2_mem_slitPlane hw)
  unfold T
  rw [Psi_sq hw]
  have h1 : 1 - Complex.exp (2 * w) / (1 + Complex.exp (2 * w)) = 1 / (1 + Complex.exp (2 * w)) := by
    field_simp
    ring
  rw [h1]
  field_simp

/-- **Ψ is a right inverse of Φ.** -/
theorem Phi_Psi {w : ℂ} (hw : w ∈ Sigma) : Phi (Psi w) = w := by
  have hb : |w.im| < π / 2 := hw
  rw [abs_lt] at hb
  unfold Phi
  rw [T_Psi hw, Complex.log_exp]
  · ring
  · simp; linarith
  · simp; linarith

/-- **Ψ maps Σ into Ω.** -/
theorem Psi_mem_Omega {w : ℂ} (hw : w ∈ Sigma) : Psi w ∈ Omega := by
  have hv := one_add_exp2_mem_slitPlane hw
  have hv0 : 1 + Complex.exp (2 * w) ≠ 0 := Complex.slitPlane_ne_zero hv
  have hb : |w.im| < π / 2 := hw
  rw [abs_lt] at hb
  have huim : (Complex.exp (2 * w)).im = Real.exp (2 * w.re) * Real.sin (2 * w.im) := by
    rw [Complex.exp_im]; simp
  have hPsi : Psi w = Complex.exp (w + Complex.log (1 + Complex.exp (2 * w)) * (-(1 / 2 : ℂ))) := by
    unfold Psi
    rw [Complex.cpow_def_of_ne_zero hv0, Complex.exp_add]
  have hre : 0 < (Psi w).re := by
    rw [hPsi, Complex.exp_re]
    apply mul_pos (Real.exp_pos _)
    apply Real.cos_pos_of_mem_Ioo
    have him : (w + Complex.log (1 + Complex.exp (2 * w)) * (-(1 / 2 : ℂ))).im =
        w.im - Complex.arg (1 + Complex.exp (2 * w)) / 2 := by
      simp [Complex.log_im]
      ring
    rw [him]
    have hp1 : Complex.arg (1 + Complex.exp (2 * w)) < π :=
      lt_of_le_of_ne (Complex.arg_le_pi _) (Complex.mem_slitPlane_iff_arg.1 hv).1
    have hp2 := Complex.neg_pi_lt_arg (1 + Complex.exp (2 * w))
    have hIm : (1 + Complex.exp (2 * w)).im = (Complex.exp (2 * w)).im := by simp
    by_cases hb0 : 0 ≤ w.im
    · have h0 : 0 ≤ (Complex.exp (2 * w)).im := by
        rw [huim]
        apply mul_nonneg (Real.exp_pos _).le
        apply Real.sin_nonneg_of_nonneg_of_le_pi <;> linarith
      have hp : 0 ≤ Complex.arg (1 + Complex.exp (2 * w)) := Complex.arg_nonneg_iff.2 (by rw [hIm]; exact h0)
      constructor <;> linarith
    · push Not at hb0
      have h0 : (Complex.exp (2 * w)).im < 0 := by
        rw [huim]
        apply mul_neg_of_pos_of_neg (Real.exp_pos _)
        apply Real.sin_neg_of_neg_of_neg_pi_lt <;> linarith
      have hp : Complex.arg (1 + Complex.exp (2 * w)) < 0 := Complex.arg_neg_iff.2 (by rw [hIm]; exact h0)
      constructor <;> linarith
  refine ⟨hre, ?_⟩
  rintro ⟨him0, hge⟩
  have hx : Psi w = ((Psi w).re : ℂ) := Complex.ext (by simp) (by simp [him0])
  set r := (Psi w).re with hr
  have hT := T_Psi hw
  rw [hx] at hT
  have hne : 1 - (r : ℂ) ^ 2 ≠ 0 := by
    have h1 := Psi_sq hw
    have : 1 - Psi w ^ 2 = 1 / (1 + Complex.exp (2 * w)) := by
      rw [h1]; field_simp; ring
    rw [hx] at this
    rw [this]
    exact one_div_ne_zero hv0
  have hr1 : 1 < r := by
    rcases hge.lt_or_eq with h | h
    · exact h
    · exfalso; apply hne; rw [← h]; simp
  have hTr : T (r : ℂ) = ((r ^ 2 / (1 - r ^ 2) : ℝ) : ℂ) := by
    unfold T; push_cast; rfl
  rw [hTr] at hT
  have hslit := exp2_mem_slitPlane hw
  rw [← hT, Complex.mem_slitPlane_iff] at hslit
  have hneg : r ^ 2 / (1 - r ^ 2) < 0 := div_neg_of_pos_of_neg (by positivity) (by nlinarith)
  rcases hslit with h | h
  · rw [Complex.ofReal_re] at h; linarith
  · rw [Complex.ofReal_im] at h; exact h rfl

theorem Psi_Phi {x : ℂ} (hx : x ∈ Omega) : Psi (Phi x) = x := by
  have hs := Phi_mem_Sigma hx
  exact Phi_injOn (Psi_mem_Omega hs) hx (Phi_Psi hs)

/-- **Φ : Ω → Σ is a bijection** (conformal by `hasDerivAt_Phi`). -/
theorem Phi_bijOn : BijOn Phi Omega Sigma :=
  ⟨fun _ hx => Phi_mem_Sigma hx, Phi_injOn, fun w hw => ⟨Psi w, Psi_mem_Omega hw, Phi_Psi hw⟩⟩

/-- The inverse of Φ is Ψ = e^w (1 + e^{2w})^{−1/2}. -/
theorem Psi_bijOn : BijOn Psi Sigma Omega :=
  ⟨fun _ hw => Psi_mem_Omega hw,
    fun w₁ h₁ w₂ h₂ h => by rw [← Phi_Psi h₁, ← Phi_Psi h₂, h],
    fun x hx => ⟨Phi x, Phi_mem_Sigma hx, Psi_Phi hx⟩⟩

/-! ### (0, 1) onto ℝ -/

/-- Φ on (0, 1): ½ ln(x²/(1 − x²)). -/
def phiR (x : ℝ) : ℝ := (1 / 2) * Real.log (x ^ 2 / (1 - x ^ 2))

/-- Ψ on ℝ: e^w (1 + e^{2w})^{−1/2}. -/
def psiR (w : ℝ) : ℝ := Real.exp w * (1 + Real.exp (2 * w)) ^ (-(1 / 2 : ℝ))

theorem ofReal_mem_Omega {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : (x : ℂ) ∈ Omega :=
  ⟨by simpa using hx.1, fun h => by simp at h; linarith [hx.2]⟩

theorem ofReal_mem_Sigma (w : ℝ) : (w : ℂ) ∈ Sigma := by
  simp [Sigma, Real.pi_pos]

theorem Phi_real {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : Phi (x : ℂ) = (phiR x : ℂ) := by
  have h1 : 0 < x ^ 2 / (1 - x ^ 2) := div_pos (by nlinarith [hx.1]) (by nlinarith [hx.1, hx.2])
  have e : ((x : ℂ) ^ 2 / (1 - (x : ℂ) ^ 2)) = ((x ^ 2 / (1 - x ^ 2) : ℝ) : ℂ) := by push_cast; rfl
  unfold Phi phiR T
  rw [e, ← Complex.ofReal_log h1.le]
  push_cast
  ring

theorem Psi_real (w : ℝ) : Psi (w : ℂ) = (psiR w : ℂ) := by
  have h : ((1 : ℂ) + Complex.exp (2 * (w : ℂ))) = ((1 + Real.exp (2 * w) : ℝ) : ℂ) := by
    push_cast; rfl
  unfold Psi psiR
  rw [h, show (-(1 / 2 : ℂ)) = (((-(1 / 2 : ℝ)) : ℝ) : ℂ) by push_cast; ring,
    ← Complex.ofReal_cpow (by positivity)]
  push_cast
  rfl

theorem psiR_mem (w : ℝ) : psiR w ∈ Ioo (0 : ℝ) 1 := by
  have hpos : 0 < psiR w := by unfold psiR; positivity
  refine ⟨hpos, ?_⟩
  have h := Psi_sq (ofReal_mem_Sigma w)
  rw [Psi_real] at h
  have h2 : psiR w ^ 2 = Real.exp (2 * w) / (1 + Real.exp (2 * w)) := by
    have : ((psiR w ^ 2 : ℝ) : ℂ) = ((Real.exp (2 * w) / (1 + Real.exp (2 * w)) : ℝ) : ℂ) := by
      push_cast
      exact h
    exact_mod_cast this
  have h3 : psiR w ^ 2 < 1 := by
    rw [h2, div_lt_one (by positivity)]
    linarith
  nlinarith

theorem phiR_psiR (w : ℝ) : phiR (psiR w) = w := by
  have h := Phi_Psi (ofReal_mem_Sigma w)
  rw [Psi_real, Phi_real (psiR_mem w)] at h
  exact_mod_cast h

theorem psiR_phiR {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : psiR (phiR x) = x := by
  have h := Psi_Phi (ofReal_mem_Omega hx)
  rw [Phi_real hx, Psi_real] at h
  exact_mod_cast h

/-- **Φ maps (0, 1) onto ℝ** with inverse ψ. -/
theorem phiR_bijOn : BijOn phiR (Ioo (0 : ℝ) 1) univ :=
  ⟨fun _ _ => mem_univ _,
    fun x₁ h₁ x₂ h₂ h => by rw [← psiR_phiR h₁, ← psiR_phiR h₂, h],
    fun w _ => ⟨psiR w, psiR_mem w, phiR_psiR w⟩⟩

/-! ### Boundary values -/

/-- The upper side: on Ω ∩ {Im x > 0}, T x lies in the closed upper half plane (strictly above it). -/
theorem Phi_tendsto_above {x₀ : ℂ} (hne : 1 - x₀ ^ 2 ≠ 0) (hre : (T x₀).re < 0) (him : (T x₀).im = 0) :
    Tendsto Phi (𝓝[Omega ∩ {x | 0 < x.im}] x₀)
      (𝓝 ((1 / 2 : ℂ) * ((Real.log ‖T x₀‖ : ℂ) + π * I))) := by
  have hc : ContinuousAt T x₀ := by
    unfold T
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hne
  have h1 : Tendsto T (𝓝[Omega ∩ {x | 0 < x.im}] x₀) (𝓝[{z : ℂ | 0 ≤ z.im}] (T x₀)) := by
    refine tendsto_nhdsWithin_iff.2 ⟨hc.tendsto.mono_left nhdsWithin_le_nhds, ?_⟩
    refine eventually_nhdsWithin_of_forall fun x hx => ?_
    show 0 ≤ (T x).im
    rw [im_T hx.1]
    have := hx.1.1
    have h2 : 0 < x.im := hx.2
    have := Complex.normSq_nonneg (1 - x ^ 2)
    positivity
  exact ((Complex.tendsto_log_nhdsWithin_im_nonneg_of_re_neg_of_im_zero hre him).comp h1).const_mul (1 / 2 : ℂ)

/-- The lower side. -/
theorem Phi_tendsto_below {x₀ : ℂ} (hne : 1 - x₀ ^ 2 ≠ 0) (hre : (T x₀).re < 0) (him : (T x₀).im = 0) :
    Tendsto Phi (𝓝[Omega ∩ {x | x.im < 0}] x₀)
      (𝓝 ((1 / 2 : ℂ) * ((Real.log ‖T x₀‖ : ℂ) - π * I))) := by
  have hc : ContinuousAt T x₀ := by
    unfold T
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hne
  have h1 : Tendsto T (𝓝[Omega ∩ {x | x.im < 0}] x₀) (𝓝[{z : ℂ | z.im < 0}] (T x₀)) := by
    refine tendsto_nhdsWithin_iff.2 ⟨hc.tendsto.mono_left nhdsWithin_le_nhds, ?_⟩
    refine eventually_nhdsWithin_of_forall fun x hx => ?_
    show (T x).im < 0
    rw [im_T hx.1]
    have := hx.1.1
    have h2 : x.im < 0 := hx.2
    have h3 : 0 < Complex.normSq (1 - x ^ 2) := Complex.normSq_pos.2 (one_sub_sq_ne_zero hx.1)
    apply div_neg_of_neg_of_pos _ h3
    nlinarith
  exact ((Complex.tendsto_log_nhdsWithin_im_neg_of_re_neg_of_im_zero hre him).comp h1).const_mul (1 / 2 : ℂ)

theorem T_imag {t : ℝ} : T ((t : ℂ) * I) = ((-(t ^ 2) / (1 + t ^ 2) : ℝ) : ℂ) := by
  unfold T
  push_cast
  rw [mul_pow, I_sq]
  ring

theorem T_real {y : ℝ} : T (y : ℂ) = ((y ^ 2 / (1 - y ^ 2) : ℝ) : ℂ) := by
  unfold T; push_cast; rfl

/-- **The positive imaginary half axis.** As x → it (t > 0) inside Ω from the right half plane,
Φ(x) → ½ ln(t²/(1 + t²)) + iπ/2: the real part is negative and the imaginary part π/2. -/
theorem Phi_imag_axis {t : ℝ} (ht : 0 < t) :
    Tendsto Phi (𝓝[Omega ∩ {x | 0 < x.im}] ((t : ℂ) * I))
      (𝓝 (((1 / 2 * Real.log (t ^ 2 / (1 + t ^ 2)) : ℝ) : ℂ) + (π / 2 : ℝ) * I)) ∧
    1 / 2 * Real.log (t ^ 2 / (1 + t ^ 2)) < 0 := by
  have hT := T_imag (t := t)
  have hpos : 0 < 1 + t ^ 2 := by positivity
  have hne : 1 - ((t : ℂ) * I) ^ 2 ≠ 0 := by
    rw [mul_pow, I_sq]
    have : (1 : ℂ) - (t : ℂ) ^ 2 * -1 = ((1 + t ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    exact_mod_cast hpos.ne'
  have hneg : -(t ^ 2) / (1 + t ^ 2) < 0 := div_neg_of_neg_of_pos (by nlinarith) hpos
  have h := Phi_tendsto_above hne (by rw [hT, Complex.ofReal_re]; exact hneg) (by rw [hT, Complex.ofReal_im])
  refine ⟨?_, ?_⟩
  · convert h using 2
    rw [hT, Complex.norm_real, Real.norm_eq_abs, abs_of_neg hneg]
    have : -(-(t ^ 2) / (1 + t ^ 2)) = t ^ 2 / (1 + t ^ 2) := by ring
    rw [this]
    push_cast
    ring
  · have h1 : t ^ 2 / (1 + t ^ 2) < 1 := by rw [div_lt_one hpos]; linarith
    have h2 : 0 < t ^ 2 / (1 + t ^ 2) := by positivity
    have := Real.log_neg h2 h1
    linarith

/-- **The negative imaginary half axis**: Φ(x) → ½ ln(t²/(1 + t²)) − iπ/2 as x → −it. -/
theorem Phi_imag_axis_neg {t : ℝ} (ht : 0 < t) :
    Tendsto Phi (𝓝[Omega ∩ {x | x.im < 0}] (-((t : ℂ) * I)))
      (𝓝 (((1 / 2 * Real.log (t ^ 2 / (1 + t ^ 2)) : ℝ) : ℂ) - (π / 2 : ℝ) * I)) := by
  have hT : T (-((t : ℂ) * I)) = ((-(t ^ 2) / (1 + t ^ 2) : ℝ) : ℂ) := by
    unfold T
    push_cast
    rw [neg_sq, mul_pow, I_sq]
    ring
  have hpos : 0 < 1 + t ^ 2 := by positivity
  have hne : 1 - (-((t : ℂ) * I)) ^ 2 ≠ 0 := by
    rw [neg_sq, mul_pow, I_sq]
    have : (1 : ℂ) - (t : ℂ) ^ 2 * -1 = ((1 + t ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    exact_mod_cast hpos.ne'
  have hneg : -(t ^ 2) / (1 + t ^ 2) < 0 := div_neg_of_neg_of_pos (by nlinarith) hpos
  have h := Phi_tendsto_below hne (by rw [hT, Complex.ofReal_re]; exact hneg) (by rw [hT, Complex.ofReal_im])
  convert h using 2
  rw [hT, Complex.norm_real, Real.norm_eq_abs, abs_of_neg hneg]
  have : -(-(t ^ 2) / (1 + t ^ 2)) = t ^ 2 / (1 + t ^ 2) := by ring
  rw [this]
  push_cast
  ring

/-- **The slit above.** For x₀ > 1, as x → x₀ inside Ω from above, Φ(x) → ½ ln(x₀²/(x₀² − 1)) + iπ/2, with a
positive real part. -/
theorem Phi_slit_above {y : ℝ} (hy : 1 < y) :
    Tendsto Phi (𝓝[Omega ∩ {x | 0 < x.im}] (y : ℂ))
      (𝓝 (((1 / 2 * Real.log (y ^ 2 / (y ^ 2 - 1)) : ℝ) : ℂ) + (π / 2 : ℝ) * I)) ∧
    0 < 1 / 2 * Real.log (y ^ 2 / (y ^ 2 - 1)) := by
  have hT := T_real (y := y)
  have hy2 : 1 < y ^ 2 := by nlinarith
  have hneg : y ^ 2 / (1 - y ^ 2) < 0 := div_neg_of_pos_of_neg (by positivity) (by linarith)
  have hne : 1 - (y : ℂ) ^ 2 ≠ 0 := by
    have : (1 : ℂ) - (y : ℂ) ^ 2 = ((1 - y ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    exact_mod_cast (by linarith : (1 - y ^ 2) ≠ 0)
  have h := Phi_tendsto_above hne (by rw [hT, Complex.ofReal_re]; exact hneg) (by rw [hT, Complex.ofReal_im])
  refine ⟨?_, ?_⟩
  · convert h using 2
    rw [hT, Complex.norm_real, Real.norm_eq_abs, abs_of_neg hneg]
    have : -(y ^ 2 / (1 - y ^ 2)) = y ^ 2 / (y ^ 2 - 1) := by
      rw [← neg_div_neg_eq]; ring_nf
    rw [this]
    push_cast
    ring
  · have h1 : 1 < y ^ 2 / (y ^ 2 - 1) := by rw [lt_div_iff₀ (by linarith)]; linarith
    have := Real.log_pos h1
    linarith

/-- **The slit below**: Φ(x) → ½ ln(x₀²/(x₀² − 1)) − iπ/2. -/
theorem Phi_slit_below {y : ℝ} (hy : 1 < y) :
    Tendsto Phi (𝓝[Omega ∩ {x | x.im < 0}] (y : ℂ))
      (𝓝 (((1 / 2 * Real.log (y ^ 2 / (y ^ 2 - 1)) : ℝ) : ℂ) - (π / 2 : ℝ) * I)) := by
  have hT := T_real (y := y)
  have hy2 : 1 < y ^ 2 := by nlinarith
  have hneg : y ^ 2 / (1 - y ^ 2) < 0 := div_neg_of_pos_of_neg (by positivity) (by linarith)
  have hne : 1 - (y : ℂ) ^ 2 ≠ 0 := by
    have : (1 : ℂ) - (y : ℂ) ^ 2 = ((1 - y ^ 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    exact_mod_cast (by linarith : (1 - y ^ 2) ≠ 0)
  have h := Phi_tendsto_below hne (by rw [hT, Complex.ofReal_re]; exact hneg) (by rw [hT, Complex.ofReal_im])
  convert h using 2
  rw [hT, Complex.norm_real, Real.norm_eq_abs, abs_of_neg hneg]
  have : -(y ^ 2 / (1 - y ^ 2)) = y ^ 2 / (y ^ 2 - 1) := by
    rw [← neg_div_neg_eq]; ring_nf
  rw [this]
  push_cast
  ring

/-! ### Controls -/

/-- **Control.** The slit cannot be dropped: at x = 2 (Re x > 0, in [1, ∞)) Φ has imaginary part π/2, outside Σ. -/
theorem slit_control : ¬ ∀ x : ℂ, 0 < x.re → Phi x ∈ Sigma := by
  intro h
  have h2 := h 2 (by norm_num)
  have hT : T 2 = ((-4 / 3 : ℝ) : ℂ) := by
    unfold T
    push_cast
    norm_num
  have : (Phi 2).im = π / 2 := by
    rw [Phi_im, hT, Complex.arg_ofReal_of_neg (by norm_num : (-4 / 3 : ℝ) < 0)]
  have h3 : |(Phi 2).im| < π / 2 := h2
  rw [this, abs_of_pos (by positivity)] at h3
  exact lt_irrefl _ h3

/-- **Control.** Φ is even, so it is not injective on {Re x ≠ 0}: the right half plane is needed. -/
theorem bij_control : ¬ InjOn Phi {x : ℂ | x.re ≠ 0} := by
  intro h
  have := @h (1 / 2) (by simp) (-(1 / 2)) (by simp) (by unfold Phi T; ring_nf)
  have h2 := congrArg Complex.re this
  norm_num at h2

end

end DSS.CharVariable
