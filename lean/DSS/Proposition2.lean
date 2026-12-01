import Mathlib

/-!
# Proposition 2 of the math paper: rows 2–5 of proof/FORMAL.md (#1135)

The leading-order problem (c = b = 1) for one harmonic e^{iμθ}, with s = iμω, α = (1+s)/2, β = (2+s)/2 and
κ = (n+1)/2 (paper/math, eq:abk and Proposition 2). This file proves:

1. row 2: for every n, real ω ≠ 0 and odd μ, no Γ argument of C(n, s) is a pole, and C(n, s) ≠ 0 (`Cns_ne_zero`);
2. row 3: the difference and sum equations of the proof give, for y = p − m on 0 < x < 1, the second-order equation
   `Lop n s y = 0` and the formula for p + m, assuming only first derivatives of p and m (`reduction`); with
   y = x w(x²) the operator is 4x³ times Gauss's operator at z = x² (`Lop_gauss`);
3. row 4: for ‖z‖ < 1 and no parameter a non-positive integer,
   d/dz ₂F₁(a, b; c; z) = (ab/c) ₂F₁(a+1, b+1; c+1; z) (`hasDerivAt_F`, DLMF 15.5.1, by termwise
   differentiation, `hasDerivAt_series`), and ₂F₁ satisfies Gauss's equation (`gauss_F`, from the
   recursion (k+1)(c+k)T_(k+1) = (a+k)(b+k)T_k of its coefficients); hence for
   Im s ≠ 0, y = x ₂F₁(α, β; κ; x²) solves the reduction's equation on 0 < x < 1 (`y_solves`).

Controls, false statements proved false: `Cns_ne_zero_control` (C(2, s) = 0 at s = −1, where α = 0),
`reduction_control` (n − 1 for n − 2 in the y' coefficient fails at p = x/2, m = −x/2, s = −1),
`Lop_gauss_control` (κ = n/2 fails at w(z) = z), `hasDerivAt_F_control` (ab/(c+1) for ab/c), `gauss_F_control`
(c + 1 for c) and `y_solves_control` (κ = (n+2)/2 fails, by the limit x → 0⁺).
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-- C(n, s) = Γ((n+1)/2) Γ(s+1−n/2) / (Γ((1+s)/2) Γ((2+s)/2)), the paper's eq. (C). -/
def Cns (n : ℕ) (s : ℂ) : ℂ :=
  Gamma ((n + 1) / 2) * Gamma (s + 1 - n / 2) / (Gamma ((1 + s) / 2) * Gamma ((2 + s) / 2))

theorem not_pole_of_im {z : ℂ} (h : z.im ≠ 0) : ∀ k : ℕ, z ≠ -k := by
  intro k hk; apply h; rw [hk]; simp

theorem not_pole_of_re {z : ℂ} (h : 0 < z.re) : ∀ k : ℕ, z ≠ -k := by
  intro k hk; rw [hk] at h; simp at h; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]

/-- **Row 2.** For every n, real ω ≠ 0 and odd μ, with s = iμω, no Γ argument of C(n, s) is a pole,
and C(n, s) ≠ 0. -/
theorem Cns_ne_zero (n : ℕ) (w : ℝ) (hw : w ≠ 0) (μ : ℤ) (hμ : Odd μ) :
    let s : ℂ := ((μ * w : ℝ) : ℂ) * I
    (∀ k : ℕ, ((n : ℂ) + 1) / 2 ≠ -k) ∧ (∀ k : ℕ, s + 1 - n / 2 ≠ -k) ∧
      (∀ k : ℕ, (1 + s) / 2 ≠ -k) ∧ (∀ k : ℕ, (2 + s) / 2 ≠ -k) ∧ Cns n s ≠ 0 := by
  intro s
  have hμ0 : (μ : ℝ) ≠ 0 := by
    have : μ ≠ 0 := by rintro rfl; simp at hμ
    exact_mod_cast this
  have him : (μ : ℝ) * w ≠ 0 := mul_ne_zero hμ0 hw
  have h1 : ∀ k : ℕ, ((n : ℂ) + 1) / 2 ≠ -k := not_pole_of_re (by simp; positivity)
  have h2 : ∀ k : ℕ, s + 1 - n / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  have h3 : ∀ k : ℕ, (1 + s) / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  have h4 : ∀ k : ℕ, (2 + s) / 2 ≠ -k := not_pole_of_im (by simp [s, him])
  refine ⟨h1, h2, h3, h4, ?_⟩
  unfold Cns
  exact div_ne_zero (mul_ne_zero (Gamma_ne_zero h1) (Gamma_ne_zero h2))
    (mul_ne_zero (Gamma_ne_zero h3) (Gamma_ne_zero h4))

/-- The second-order operator of Proposition 2's proof, acting on y = p − m. -/
def Lop (n : ℕ) (s : ℂ) (y : ℝ → ℂ) (x : ℝ) : ℂ :=
  (x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2) * deriv (deriv y) x +
    (x : ℂ) * (n - 2 - 2 * (s + 1) * (x : ℂ) ^ 2) * deriv y x - (n - 2 + s * (s + 1) * (x : ℂ) ^ 2) * y x

theorem hasDerivAt_ofReal (x : ℝ) : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 x := by
  simpa using (hasDerivAt_id x).ofReal_comp

/-- **Row 3, the reduction.** With c = b = 1 and one harmonic, the difference and the sum of the field
equations (eqs. (diff) and (sum)) give, for y = p − m on 0 < x < 1, the second-order equation `Lop n s y = 0`,
and p + m = (x(1−x²)y' − (1+sx²)y)/(x(s−n+1)). Only first derivatives of p and m are assumed. -/
theorem reduction (n : ℕ) (s : ℂ) (hs : s ≠ n - 1) (p m p' m' : ℝ → ℂ)
    (hp : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt p (p' x) x) (hm : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt m (m' x) x)
    (hdiff : ∀ x ∈ Ioo (0 : ℝ) 1, ((n : ℂ) - 1) * (p x + m x) =
      (x : ℂ) ^ 2 * (p' x - m' x) - x * (p' x + m' x) + s * x * (p x - m x))
    (hsum : ∀ x ∈ Ioo (0 : ℝ) 1, (x : ℂ) * (p' x - m' x) - (p x - m x) =
      (x : ℂ) ^ 2 * (p' x + m' x) + s * x * (p x + m x)) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => p t - m t) x = 0 ∧
      p x + m x = ((x : ℂ) * (1 - (x : ℂ) ^ 2) * deriv (fun t => p t - m t) x - (1 + s * (x : ℂ) ^ 2) *
        (p x - m x)) / ((x : ℂ) * (s - n + 1)) := by
  set y : ℝ → ℂ := fun t => p t - m t with hy
  have hD : ∀ t ∈ Ioo (0 : ℝ) 1, ((t : ℂ) ^ 3 - t) ≠ 0 := by
    intro t ht h
    have : (t : ℝ) ^ 3 - t = 0 := by exact_mod_cast h
    nlinarith [ht.1, ht.2, mul_pos ht.1 ht.1]
  have hdy : ∀ t ∈ Ioo (0 : ℝ) 1, deriv y t = p' t - m' t := fun t ht => ((hp t ht).sub (hm t ht)).deriv
  -- (x³ − x) y' = x(n−1−s)(p+m) − (1+sx²) y
  have step1 : ∀ t ∈ Ioo (0 : ℝ) 1, ((t : ℂ) ^ 3 - t) * (p' t - m' t) =
      (t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t) := by
    intro t ht; linear_combination (-(t : ℂ)) * hdiff t ht - hsum t ht
  set g : ℝ → ℂ := fun t => ((t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t)) /
    ((t : ℂ) ^ 3 - t) with hg
  have hyg : deriv y =ᶠ[𝓝 x] g := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht
    rw [hdy t ht, hg]; dsimp only
    rw [eq_div_iff (hD t ht), mul_comm]; exact step1 t ht
  have hX := hasDerivAt_ofReal x
  have hN : HasDerivAt (fun t : ℝ => (t : ℂ) * (n - 1 - s) * (p t + m t) - (1 + s * (t : ℂ) ^ 2) * (p t - m t))
      ((n - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x) - 2 * s * x * (p x - m x) -
        (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)) x := by
    have := ((hX.mul_const ((n : ℂ) - 1 - s)).mul ((hp x hx).add (hm x hx))).sub
      (((hX.pow 2).const_mul s).const_add 1 |>.mul ((hp x hx).sub (hm x hx)))
    convert this using 1
    simp only [Pi.add_apply, Pi.sub_apply, Pi.pow_apply]; push_cast; ring
  have hDd : HasDerivAt (fun t : ℝ => (t : ℂ) ^ 3 - t) (3 * (x : ℂ) ^ 2 - 1) x := by
    convert (hX.pow 3).sub hX using 1; push_cast; ring
  have hgd := hN.div hDd (hD x hx)
  have h2 : deriv (deriv y) x = _ := (hgd.congr_of_eventuallyEq hyg).deriv
  have E1 := hdiff x hx
  have E2 := hsum x hx
  have S1 := step1 x hx
  have hDx := hD x hx
  have hx0 : (x : ℂ) ≠ 0 := by exact_mod_cast hx.1.ne'
  refine ⟨?_, ?_⟩
  · unfold Lop
    rw [h2, hdy x hx]
    simp only [hy]
    -- G (x³ − x) = N' − (3x² − 1) y'
    set G := ((((n : ℂ) - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x) - 2 * s * x * (p x - m x)
      - (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)) * ((x : ℂ) ^ 3 - x) -
      ((x : ℂ) * (n - 1 - s) * (p x + m x) - (1 + s * (x : ℂ) ^ 2) * (p x - m x)) * (3 * (x : ℂ) ^ 2 - 1)) /
      ((x : ℂ) ^ 3 - x) ^ 2 with hG
    have hK : G * ((x : ℂ) ^ 3 - x) = ((n : ℂ) - 1 - s) * (p x + m x) + (x : ℂ) * (n - 1 - s) * (p' x + m' x)
        - 2 * s * x * (p x - m x) - (1 + s * (x : ℂ) ^ 2) * (p' x - m' x)
        - (3 * (x : ℂ) ^ 2 - 1) * (p' x - m' x) := by
      rw [hG, div_mul_eq_mul_div, div_eq_iff (pow_ne_zero 2 hDx), ← S1]; ring
    linear_combination (-(x : ℂ)) * hK + (s * x - x) * E1 + ((n : ℂ) - 2) * E2
  · rw [hdy x hx, eq_div_iff (mul_ne_zero hx0 (by intro h; apply hs; linear_combination h))]
    linear_combination S1

/-- Gauss's operator z(1−z)w'' + (κ − (α+β+1)z)w' − αβ w, on values w, w', w'' at z. -/
def gaussOp (a b c z w w1 w2 : ℂ) : ℂ := z * (1 - z) * w2 + (c - (a + b + 1) * z) * w1 - a * b * w

theorem sq_mem {t : ℝ} (ht : t ∈ Ioo (0 : ℝ) 1) : t ^ 2 ∈ Ioo (0 : ℝ) 1 :=
  ⟨pow_pos ht.1 2, by nlinarith [ht.1, ht.2]⟩

/-- **Row 3, Gauss's form.** For y = x w(x²) on 0 < x < 1, the operator of the reduction is 4x³ times Gauss's
operator at z = x², with α = (1+s)/2, β = (2+s)/2, κ = (n+1)/2. -/
theorem Lop_gauss (n : ℕ) (s : ℂ) (w w1 w2 : ℝ → ℂ) (hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w (w1 z) z)
    (hw1 : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w1 (w2 z) z) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => (t : ℂ) * w (t ^ 2)) x = 4 * (x : ℂ) ^ 3 *
      gaussOp ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) (w (x ^ 2)) (w1 (x ^ 2))
        (w2 (x ^ 2)) := by
  have hX := hasDerivAt_ofReal
  have hW : ∀ t ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => w (t ^ 2)) (((2 * t : ℝ) : ℂ) * w1 (t ^ 2)) t := by
    intro t ht
    have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) t (hw _ (sq_mem ht)) h2
    rw [Complex.real_smul] at this
    exact this
  have hW1 : ∀ t ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => w1 (t ^ 2)) (((2 * t : ℝ) : ℂ) * w2 (t ^ 2)) t := by
    intro t ht
    have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * t) t := by simpa using hasDerivAt_pow 2 t
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) t (hw1 _ (sq_mem ht)) h2
    rw [Complex.real_smul] at this
    exact this
  have hy : ∀ t ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun t : ℝ => (t : ℂ) * w (t ^ 2))
      (w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2)) t := by
    intro t ht
    convert (hX t).mul (hW t ht) using 1; push_cast; ring
  have hev : deriv (fun t : ℝ => (t : ℂ) * w (t ^ 2)) =ᶠ[𝓝 x]
      fun t => w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2) := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht using (hy t ht).deriv
  have hd2 : HasDerivAt (fun t : ℝ => w (t ^ 2) + 2 * (t : ℂ) ^ 2 * w1 (t ^ 2))
      (6 * (x : ℂ) * w1 (x ^ 2) + 4 * (x : ℂ) ^ 3 * w2 (x ^ 2)) x := by
    convert (hW x hx).add ((((hX x).pow 2).const_mul 2).mul (hW1 x hx)) using 1
    simp only [Pi.pow_apply]; push_cast; ring
  unfold Lop gaussOp
  rw [(hd2.congr_of_eventuallyEq hev).deriv, (hy x hx).deriv]
  push_cast; ring

/-- Control for `Cns_ne_zero`: without the hypotheses on s the claim fails; C(2, −1) = 0, since α = 0 is a pole
of Γ in the denominator. -/
theorem Cns_ne_zero_control : ¬ ∀ s : ℂ, Cns 2 s ≠ 0 := by
  intro h; apply h (-1); norm_num [Cns, Complex.Gamma_zero]

/-- Control for `reduction`: with n − 1 for n − 2 in the coefficient of y', the conclusion fails for the exact
solution p = x/2, m = −x/2 at n = 2, s = −1, x = 1/2. -/
theorem reduction_control : ¬ ∀ (n : ℕ) (s : ℂ) (p m p' m' : ℝ → ℂ),
    (∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt p (p' x) x) → (∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt m (m' x) x) →
    (∀ x ∈ Ioo (0 : ℝ) 1, ((n : ℂ) - 1) * (p x + m x) =
      (x : ℂ) ^ 2 * (p' x - m' x) - x * (p' x + m' x) + s * x * (p x - m x)) →
    (∀ x ∈ Ioo (0 : ℝ) 1, (x : ℂ) * (p' x - m' x) - (p x - m x) =
      (x : ℂ) ^ 2 * (p' x + m' x) + s * x * (p x + m x)) → ∀ x ∈ Ioo (0 : ℝ) 1,
    (x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2) * deriv (deriv fun t => p t - m t) x +
      (x : ℂ) * (n - 1 - 2 * (s + 1) * (x : ℂ) ^ 2) * deriv (fun t => p t - m t) x -
      (n - 2 + s * (s + 1) * (x : ℂ) ^ 2) * (p x - m x) = 0 := by
  intro h
  have := h 2 (-1) (fun t => (t : ℂ) / 2) (fun t => -(t : ℂ) / 2) (fun _ => 1 / 2) (fun _ => -1 / 2)
    (fun x _ => (hasDerivAt_ofReal x).div_const 2) (fun x _ => (hasDerivAt_ofReal x).neg.div_const 2)
    (fun x _ => by ring) (fun x _ => by ring) (1 / 2) ⟨by norm_num, by norm_num⟩
  have hf : (fun t : ℝ => (t : ℂ) / 2 - -(t : ℂ) / 2) = fun t : ℝ => (t : ℂ) := by funext t; ring
  have hd : deriv (fun t : ℝ => (t : ℂ)) = fun _ => 1 := funext fun t => (hasDerivAt_ofReal t).deriv
  rw [hf, hd, deriv_const] at this
  norm_num at this

/-- Control for `Lop_gauss`: with κ = n/2 for (n+1)/2 the identity fails at n = 2, s = 0, w(z) = z, x = 1/2. -/
theorem Lop_gauss_control : ¬ ∀ (n : ℕ) (s : ℂ) (w w1 w2 : ℝ → ℂ),
    (∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w (w1 z) z) → (∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt w1 (w2 z) z) →
    ∀ x ∈ Ioo (0 : ℝ) 1, Lop n s (fun t => (t : ℂ) * w (t ^ 2)) x = 4 * (x : ℂ) ^ 3 *
      gaussOp ((1 + s) / 2) ((2 + s) / 2) ((n : ℂ) / 2) ((x : ℂ) ^ 2) (w (x ^ 2)) (w1 (x ^ 2)) (w2 (x ^ 2)) := by
  intro h
  have hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun z : ℝ => (z : ℂ)) ((fun _ => (1 : ℂ)) z) z :=
    fun z _ => hasDerivAt_ofReal z
  have hw1 : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun _ : ℝ => (1 : ℂ)) ((fun _ => (0 : ℂ)) z) z :=
    fun z _ => hasDerivAt_const z 1
  have hx : (1 / 2 : ℝ) ∈ Ioo (0 : ℝ) 1 := ⟨by norm_num, by norm_num⟩
  have h1 := h 2 0 _ _ _ hw hw1 (1 / 2) hx
  rw [Lop_gauss 2 0 _ _ _ hw hw1 (1 / 2) hx] at h1
  norm_num [gaussOp] at h1

/-- The coefficient (a)_k (b)_k / ((c)_k k!) of ₂F₁(a, b; c; z). -/
abbrev T (a b c : ℂ) (k : ℕ) : ℂ := ordinaryHypergeometricCoefficient a b c k

/-- No parameter is a non-positive integer: Mathlib's hypothesis for radius 1. -/
def ND (a b c : ℂ) : Prop := ∀ k : ℕ, (k : ℂ) ≠ -a ∧ (k : ℂ) ≠ -b ∧ (k : ℂ) ≠ -c

theorem ND.succ {a b c : ℂ} (h : ND a b c) : ND (a + 1) (b + 1) (c + 1) := by
  intro k
  obtain ⟨h1, h2, h3⟩ := h (k + 1)
  push_cast at h1 h2 h3
  refine ⟨fun e => h1 ?_, fun e => h2 ?_, fun e => h3 ?_⟩ <;> linear_combination e

theorem F_eq_tsum (a b c z : ℂ) : ₂F₁ a b c z = ∑' k, T a b c k * z ^ k := by
  rw [ordinaryHypergeometric, ordinaryHypergeometric_sum_eq]; rfl

theorem T_zero (a b c : ℂ) : T a b c 0 = 1 := by simp [T, ordinaryHypergeometricCoefficient]

/-- (k+1) T(a,b,c; k+1) = (ab/c) T(a+1,b+1,c+1; k), from (a)_(k+1) = a (a+1)_k. -/
theorem T_succ (a b c : ℂ) (k : ℕ) :
    ((k : ℂ) + 1) * T a b c (k + 1) = a * b / c * T (a + 1) (b + 1) (c + 1) k := by
  simp only [T, ordinaryHypergeometricCoefficient, ascPochhammer_succ_left, Polynomial.eval_mul,
    Polynomial.eval_X, Polynomial.eval_comp, Polynomial.eval_add, Polynomial.eval_one, Nat.factorial_succ]
  push_cast
  have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
  rw [mul_inv, mul_inv]
  field_simp

/-- (k+1)(c+k) T(k+1) = (a+k)(b+k) T(k), from (a)_(k+1) = (a)_k (a+k). -/
theorem T_rec (a b c : ℂ) (k : ℕ) (hc : c + k ≠ 0) :
    ((k : ℂ) + 1) * (c + k) * T a b c (k + 1) = (a + k) * (b + k) * T a b c k := by
  simp only [T, ordinaryHypergeometricCoefficient, ascPochhammer_succ_eval, Nat.factorial_succ]
  push_cast
  have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
  rw [mul_inv, mul_inv]
  field_simp

theorem summable_T {a b c : ℂ} (h : ND a b c) {r : ℝ} (hr0 : 0 ≤ r) (hr : r < 1) :
    Summable fun k => ‖T a b c k‖ * r ^ k := by
  have hrad := ordinaryHypergeometricSeries_radius_eq_one (𝔸 := ℂ) a b c h
  set q : NNReal := ⟨r, hr0⟩ with hq
  have hr' : (q : ENNReal) < (ordinaryHypergeometricSeries ℂ a b c).radius := by
    rw [hrad, ENNReal.coe_lt_one_iff, ← NNReal.coe_lt_coe]; exact hr
  have := (ordinaryHypergeometricSeries ℂ a b c).summable_norm_mul_pow hr'
  refine this.congr fun k => ?_
  rw [ordinaryHypergeometricSeries, FormalMultilinearSeries.ofScalars_norm]; rfl

/-- Termwise differentiation of a power series ∑ t_k w^k at ‖z‖ < 1, given that the differentiated coefficients
(k+1) t_(k+1) are summable against r^k for every r < 1. -/
theorem hasDerivAt_series (t : ℕ → ℂ)
    (ht : ∀ r : ℝ, 0 ≤ r → r < 1 → Summable fun k : ℕ => ‖((k : ℂ) + 1) * t (k + 1)‖ * r ^ k)
    {z : ℂ}
    (hz : ‖z‖ < 1) :
    HasDerivAt (fun w => ∑' k, t k * w ^ k) (∑' k : ℕ, ((k : ℂ) + 1) * t (k + 1) * z ^ k) z := by
  set r : ℝ := (‖z‖ + 1) / 2 with hr
  have hr0' : 0 < r := by positivity
  have hr0 : 0 ≤ r := hr0'.le
  have hr1 : r < 1 := by rw [hr]; linarith
  have hzr : ‖z‖ < r := by rw [hr]; linarith
  set u : ℕ → ℝ := fun n => ‖t n‖ * n * r ^ (n - 1) with hu
  have hus : Summable u := by
    refine (summable_nat_add_iff 1).1 ((ht r hr0 hr1).congr fun k => ?_)
    simp only [hu, norm_mul, Nat.add_sub_cancel]
    rw [show ((k : ℂ) + 1) = ((k + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast]
    ring
  have hg : ∀ n (y : ℂ), y ∈ Metric.ball (0 : ℂ) r →
      HasDerivAt (fun w => t n * w ^ n) (t n * (n * y ^ (n - 1))) y :=
    fun n y _ => (hasDerivAt_pow n y).const_mul (t n)
  have hg' : ∀ n (y : ℂ), y ∈ Metric.ball (0 : ℂ) r → ‖t n * (n * y ^ (n - 1))‖ ≤ u n := by
    intro n y hy
    rw [mem_ball_zero_iff] at hy
    simp only [hu, norm_mul, norm_pow, Complex.norm_natCast]
    rw [mul_assoc]
    gcongr
  have h0 : Summable fun n => t n * (0 : ℂ) ^ n := by
    refine summable_of_ne_finset_zero (s := range 1) fun n hn => ?_
    simp only [Finset.mem_range, Nat.lt_one_iff] at hn
    simp [zero_pow hn]
  have hD := hasDerivAt_tsum_of_isPreconnected hus Metric.isOpen_ball (convex_ball 0 r).isPreconnected
    hg hg' (Metric.mem_ball_self hr0') h0 (mem_ball_zero_iff.2 hzr)
  have hS : Summable fun n => t n * (n * z ^ (n - 1)) :=
    Summable.of_norm_bounded hus fun n => hg' n z (mem_ball_zero_iff.2 hzr)
  convert hD using 1
  rw [hS.tsum_eq_zero_add]
  simp only [Nat.cast_zero, zero_mul, mul_zero, zero_add, Nat.add_sub_cancel]
  push_cast
  congr 1; funext k; ring

/-- **Row 4, the derivative (DLMF 15.5.1).** d/dz ₂F₁(a, b; c; z) = (ab/c) ₂F₁(a+1, b+1; c+1; z)
for ‖z‖ < 1. -/
theorem hasDerivAt_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasDerivAt (₂F₁ a b c) (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z) z := by
  have hf : ₂F₁ a b c = fun w => ∑' k, T a b c k * w ^ k := funext (F_eq_tsum a b c)
  rw [hf]
  have hD := hasDerivAt_series (T a b c) (fun r hr0 hr1 => by
      refine ((summable_T h.succ hr0 hr1).mul_left ‖a * b / c‖).congr fun k => ?_
      rw [T_succ, norm_mul (a * b / c)]; ring) hz
  convert hD using 1
  rw [F_eq_tsum, ← tsum_mul_left]
  congr 1; funext k; rw [T_succ]; ring

theorem hasSum_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasSum (fun k => T a b c k * z ^ k) (₂F₁ a b c z) := by
  rw [F_eq_tsum]
  exact (Summable.of_norm_bounded (summable_T h (norm_nonneg z) hz)
    fun k => by rw [norm_mul, norm_pow]).hasSum

/-- The coefficients shifted up by one place: sh f 0 = 0, sh f (k+1) = f k. -/
def sh (f : ℕ → ℂ) : ℕ → ℂ
  | 0 => 0
  | k + 1 => f k

theorem hasSum_sh {f : ℕ → ℂ} {S z : ℂ} (h : HasSum (fun k => f k * z ^ k) S) :
    HasSum (fun k => sh f k * z ^ k) (z * S) := by
  rw [← hasSum_nat_add_iff' 1]
  simp only [Finset.range_one, Finset.sum_singleton, sh, zero_mul, sub_zero]
  convert h.mul_left z using 1
  funext k; ring

/-- **Row 4, Gauss's equation.** For ‖z‖ < 1, F = ₂F₁(a, b; c; z) satisfies
z(1−z)F'' + (c − (a+b+1)z)F' − abF = 0, with F' and F'' from `hasDerivAt_F`. -/
theorem gauss_F {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    gaussOp a b c z (₂F₁ a b c z) (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z)
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)) = 0 := by
  set F := ₂F₁ a b c z
  set F1 := a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z
  set F2 := a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)
  have hF := hasSum_F h hz
  have hF1 : HasSum (fun k : ℕ => ((k : ℂ) + 1) * T a b c (k + 1) * z ^ k) F1 := by
    convert (hasSum_F h.succ hz).mul_left (a * b / c) using 1
    funext k; rw [T_succ]; ring
  have hF2 : HasSum (fun k : ℕ => ((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1) * z ^ k) F2 := by
    convert ((hasSum_F h.succ.succ hz).mul_left ((a + 1) * (b + 1) / (c + 1))).mul_left (a * b / c) using 1
    funext k
    have e1 := T_succ a b c (k + 1)
    have e2 := T_succ (a + 1) (b + 1) (c + 1) k
    push_cast at e1
    linear_combination z ^ k * (((k : ℂ) + 1) * e1 + a * b / c * e2)
  set A : ℕ → ℂ := fun k => c * (((k : ℂ) + 1) * T a b c (k + 1)) - a * b * T a b c k
  set B : ℕ → ℂ := fun k => ((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1) -
    (a + b + 1) * (((k : ℂ) + 1) * T a b c (k + 1))
  set C : ℕ → ℂ := fun k => -(((k : ℂ) + 1) * ((k : ℂ) + 1 + 1) * T a b c (k + 1 + 1))
  have hA : HasSum (fun k => A k * z ^ k) (c * F1 - a * b * F) := by
    convert (hF1.mul_left c).sub (hF.mul_left (a * b)) using 1; funext k; simp only [A]; ring
  have hB : HasSum (fun k => B k * z ^ k) (F2 - (a + b + 1) * F1) := by
    convert hF2.sub (hF1.mul_left (a + b + 1)) using 1; funext k; simp only [B]; ring
  have hC : HasSum (fun k => C k * z ^ k) (-F2) := by
    convert hF2.neg using 1; funext k; simp only [C]; ring
  have hall := (hA.add (hasSum_sh hB)).add (hasSum_sh (hasSum_sh hC))
  have hz0 : ∀ k : ℕ, A k * z ^ k + sh B k * z ^ k + sh (sh C) k * z ^ k = 0 := by
    have hc : ∀ k : ℕ, c + k ≠ 0 := fun k e => (h k).2.2 (by linear_combination e)
    intro k
    rcases k with _ | _ | j
    · have e := T_rec a b c 0 (hc 0)
      simp only [sh, A, Nat.cast_zero] at e ⊢
      linear_combination z ^ 0 * e
    · have e := T_rec a b c 1 (hc 1)
      simp only [sh, A, B, Nat.cast_zero, Nat.cast_one] at e ⊢
      linear_combination z ^ (0 + 1) * e
    · have e := T_rec a b c (j + 2) (hc (j + 2))
      simp only [sh, A, B, C] at e ⊢
      push_cast at e ⊢
      linear_combination z ^ (j + 1 + 1) * e
  have hzero : c * F1 - a * b * F + z * (F2 - (a + b + 1) * F1) + z * (z * -F2) = 0 :=
    hall.unique (by simp [hz0])
  unfold gaussOp
  linear_combination hzero

/-- α, β, κ of eq:abk are not poles when Im s ≠ 0. -/
theorem ND_abk (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : ND ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) := by
  intro k
  refine ⟨fun e => hs ?_, fun e => hs ?_, fun e => ?_⟩
  · have := congrArg Complex.im e; simp at this; linarith
  · have := congrArg Complex.im e; simp at this; linarith
  · have := congrArg Complex.re e; simp at this
    linarith [(k.cast_nonneg : (0 : ℝ) ≤ k), (n.cast_nonneg : (0 : ℝ) ≤ n)]

/-- **Row 4, the solution.** For Im s ≠ 0 (s = iμω with ω ≠ 0, μ odd), y = x ₂F₁(α, β; κ; x²) solves the
reduction's second-order equation on 0 < x < 1. -/
theorem y_solves (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) (x : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) :
    Lop n s (fun t => (t : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((t : ℂ) ^ 2)) x = 0 := by
  set a := (1 + s) / 2
  set b := (2 + s) / 2
  set c := ((n : ℂ) + 1) / 2
  have h := ND_abk n hs
  have hn : ∀ z ∈ Ioo (0 : ℝ) 1, ‖(z : ℂ)‖ < 1 := fun z hz => by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hz.1]; exact hz.2
  have hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun z : ℝ => ₂F₁ a b c (z : ℂ))
      (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ)) z :=
    fun z hz => (hasDerivAt_F h (hn z hz)).comp_ofReal
  have hw1 : ∀ z ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun z : ℝ => a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ))
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) (z : ℂ))) z :=
    fun z hz => ((hasDerivAt_F h.succ (hn z hz)).const_mul (a * b / c)).comp_ofReal
  have hL := Lop_gauss n s _ _ _ hw hw1 x hx
  have hg := gauss_F h (hn _ (sq_mem hx))
  simp only [Complex.ofReal_pow] at hL hg
  rw [hL, hg, mul_zero]

theorem ND_one : ND 1 1 1 := by
  intro k
  have : (k : ℂ) ≠ -1 := fun e => by
    have := congrArg Complex.re e; simp at this; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]
  exact ⟨this, this, this⟩

/-- Control for `hasDerivAt_F`: with ab/(c+1) for ab/c the claim fails at a = b = c = 1, z = 0. -/
theorem hasDerivAt_F_control : ¬ ∀ a b c : ℂ, ND a b c → ∀ z : ℂ, ‖z‖ < 1 →
    HasDerivAt (₂F₁ a b c) (a * b / (c + 1) * ₂F₁ (a + 1) (b + 1) (c + 1) z) z := by
  intro h
  have e := (hasDerivAt_F ND_one (z := 0) (by simp)).unique (h 1 1 1 ND_one 0 (by simp))
  norm_num at e

/-- Control for `gauss_F`: with c + 1 for c in Gauss's operator the equation fails at a = b = c = 1, z = 0. -/
theorem gauss_F_control : ¬ ∀ a b c : ℂ, ND a b c → ∀ z : ℂ, ‖z‖ < 1 →
    gaussOp a b (c + 1) z (₂F₁ a b c z) (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z)
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)) = 0 := by
  intro h
  have e := h 1 1 1 ND_one 0 (by simp)
  norm_num [gaussOp] at e

/-- Control for `y_solves`: with κ = (n+2)/2 for (n+1)/2 the claim fails (at n = 0, s = i). The identity
`Lop_gauss` and Gauss's equation for κ' = 1 leave 4x³(κ − κ')(αβ/κ') ₂F₁(α+1, β+1; κ'+1; x²), whose ₂F₁
tends to 1 as x → 0⁺. -/
theorem y_solves_control : ¬ ∀ (n : ℕ) (s : ℂ), s.im ≠ 0 → ∀ x ∈ Ioo (0 : ℝ) 1,
    Lop n s (fun t => (t : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 2) / 2) ((t : ℂ) ^ 2)) x = 0 :=
    by
  intro hyp
  set a : ℂ := (1 + I) / 2
  set b : ℂ := (2 + I) / 2
  set c : ℂ := ((0 : ℕ) + 2) / 2
  have hs : I.im ≠ 0 := by simp
  have h : ND a b c := by
    have := ND_abk 1 hs; convert this using 2; push_cast; ring
  have hn : ∀ z ∈ Ioo (0 : ℝ) 1, ‖(z : ℂ)‖ < 1 := fun z hz => by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hz.1]; exact hz.2
  have hw : ∀ z ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun z : ℝ => ₂F₁ a b c (z : ℂ))
      (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ)) z :=
    fun z hz => (hasDerivAt_F h (hn z hz)).comp_ofReal
  have hw1 : ∀ z ∈ Ioo (0 : ℝ) 1,
      HasDerivAt (fun z : ℝ => a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) (z : ℂ))
      (a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) (z : ℂ))) z :=
    fun z hz => ((hasDerivAt_F h.succ (hn z hz)).const_mul (a * b / c)).comp_ofReal
  have hab : a * b / c ≠ 0 := by
    simp only [a, b, c]; norm_num
    refine ⟨fun e => ?_, fun e => ?_⟩ <;> have := congrArg Complex.im e <;> simp at this
  -- g(x) = ₂F₁(α+1, β+1; κ'+1; x²) vanishes on (0, 1)
  have hz : ∀ x ∈ Ioo (0 : ℝ) 1, ₂F₁ (a + 1) (b + 1) (c + 1) ((x : ℂ) ^ 2) = 0 := by
    intro x hx
    have hL := Lop_gauss 0 I _ _ _ hw hw1 x hx
    have hg := gauss_F h (hn _ (sq_mem hx))
    have hy := hyp 0 I hs x hx
    simp only [Complex.ofReal_pow] at hL hg
    rw [hL] at hy
    have hx3 : (4 : ℂ) * (x : ℂ) ^ 3 ≠ 0 := by
      have : (x : ℂ) ≠ 0 := by exact_mod_cast hx.1.ne'
      exact mul_ne_zero (by norm_num) (pow_ne_zero 3 this)
    have hd := mul_left_cancel₀ hx3 (hy.trans (mul_zero _).symm)
    unfold gaussOp at hd hg
    have hk : ((((0 : ℕ) : ℂ) + 1) / 2 - c) ≠ 0 := by simp only [c]; norm_num
    have e : ((((0 : ℕ) : ℂ) + 1) / 2 - c) * (a * b / c) * ₂F₁ (a + 1) (b + 1) (c + 1) ((x : ℂ) ^ 2) = 0 := by
      linear_combination hd - hg
    rcases mul_eq_zero.1 e with e | e
    · exact absurd e (mul_ne_zero hk hab)
    · exact e
  -- but g is continuous at 0 with g(0) = 1
  have hc : ContinuousAt (fun t : ℝ => ₂F₁ (a + 1) (b + 1) (c + 1) ((t : ℂ) ^ 2)) 0 :=
    ContinuousAt.comp_of_eq (hasDerivAt_F h.succ (z := 0) (by simp)).continuousAt
      (by fun_prop) (by simp)
  have hne : (𝓝[Ioo (0 : ℝ) 1] 0).NeBot := by
    rw [nhdsWithin_Ioo_eq_nhdsGT zero_lt_one]; infer_instance
  have h1 := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioo (0 : ℝ) 1))
  have h0 : Tendsto (fun t : ℝ => ₂F₁ (a + 1) (b + 1) (c + 1) ((t : ℂ) ^ 2))
      (𝓝[Ioo (0 : ℝ) 1] 0) (𝓝 0) :=
    tendsto_const_nhds.congr' (eventually_nhdsWithin_of_forall fun x hx => (hz x hx).symm)
  have := tendsto_nhds_unique h1 h0
  simp at this

end

end DSS.Proposition2
