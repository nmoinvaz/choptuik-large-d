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
   Im s ≠ 0, y = x ₂F₁(α, β; κ; x²) solves the reduction's equation on 0 < x < 1 (`y_solves`);
4. row 5, without the connection formula: with σ = a + b − c off the poles, the Abelian theorem
   (1 − t)^σ ₂F₁(a, b; c; t) → Γ(c)Γ(σ)/(Γ(a)Γ(b)) as t → 1⁻ for Re σ > 0 (`abel`, DLMF 15.4.23, from the
   binomial series and the ratio of the coefficients, `ratio_tendsto`), the m-th derivative
   (DLMF 15.5.2, `iteratedDeriv_F`) and so, for every m with Re σ + m > 0,
   (1 − t)^(σ+m) dᵐ/dtᵐ ₂F₁(a, b; c; t) → Γ(c)Γ(σ)/(Γ(a)Γ(b)) (σ)_m (`deriv_limit`). For α, β, κ this is
   C(n, s) (s + 1 − n/2)_m (`lightcone_coeff`): C(n, s) is the coefficient of the leading singular term
   (1 − t)^(n/2−1−s), t = x². Since it is non-zero, ₂F₁ is not analytic at t = 1 from the left
   (`not_analytic`), and nor is y at x = 1 (`y_not_analytic`). The same limit for any function of the
   connection formula's form h₁ + C' (1 − t)^(−σ) h₂, h₁ and h₂ analytic at 1 (`form_limit`), shows that the
   coefficient of that form is unique: if ₂F₁(α, β; κ; t) has the form with h₂(1) = 1, then C' = C(n, s)
   (`coeff_unique`, `lightcone_coeff_unique`). That ₂F₁ has this form, the connection formula (DLMF 15.8.4), is
   proved in `DSS/Proposition2Connection.lean`; its first coefficient (Gauss's sum) and the selection of the
   regular solution at x = 0 are not proved.

Controls, false statements proved false: `Cns_ne_zero_control` (C(2, s) = 0 at s = −1, where α = 0),
`reduction_control` (n − 1 for n − 2 in the y' coefficient fails at p = x/2, m = −x/2, s = −1),
`Lop_gauss_control` (κ = n/2 fails at w(z) = z), `hasDerivAt_F_control` (ab/(c+1) for ab/c), `gauss_F_control`
(c + 1 for c) and `y_solves_control` (κ = (n+2)/2 fails, by the limit x → 0⁺); for row 5, `binom_control`
(exponent σ + 1), `abel_control` (the Γ quotient inverted, at a = b = 2, c = 3), `iteratedDeriv_F_control`
(c + j + 1 for c + j), `deriv_limit_control` and `lightcone_coeff_control` (the factor (σ)_m dropped),
`not_analytic_control` (from the right of 1, where Mathlib's ₂F₁ is 0), `y_not_analytic_control` (at x = 1/2)
and `coeff_unique_control` (h₂(1) = 1 dropped, at a = b = c = 1).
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

/-! ### Row 5: the light-cone coefficient -/

theorem hasSum_F1 {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) :
    HasSum (fun k : ℕ => ((k : ℂ) + 1) * T a b c (k + 1) * z ^ k)
      (a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z) := by
  convert (hasSum_F h.succ hz).mul_left (a * b / c) using 1
  funext k; rw [T_succ]; ring

theorem ND_re {σ : ℂ} (hσ : 0 < σ.re) : ND σ 1 1 := by
  intro k
  have h1 : (k : ℂ) ≠ -1 := fun e => by
    have := congrArg Complex.re e; simp at this; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]
  refine ⟨fun e => ?_, h1, h1⟩
  have := congrArg Complex.re e; simp at this; linarith [(k.cast_nonneg : (0 : ℝ) ≤ k)]

/-- (k+1) e_(k+1) = (σ+k) e_k for e_k = (σ)_k/k! = T σ 1 1 k. -/
theorem E_succ {σ : ℂ} (h : ND σ 1 1) (k : ℕ) :
    ((k : ℂ) + 1) * T σ 1 1 (k + 1) = (σ + k) * T σ 1 1 k := by
  have hc : (1 : ℂ) + k ≠ 0 := fun e => (h k).2.2 (by linear_combination e)
  have e := T_rec σ 1 1 k hc
  apply mul_left_cancel₀ hc
  linear_combination e

/-- (1 − z) F' = σ F for F = ₂F₁(σ, 1; 1; z). -/
theorem binom_ode {σ : ℂ} (h : ND σ 1 1) {z : ℂ} (hz : ‖z‖ < 1) :
    (1 - z) * (σ * 1 / 1 * ₂F₁ (σ + 1) (1 + 1) (1 + 1) z) = σ * ₂F₁ σ 1 1 z := by
  have h1 := hasSum_F1 h hz
  have h0 := hasSum_F h hz
  have hall := (h1.sub (hasSum_sh (f := fun k : ℕ => ((k : ℂ) + 1) * T σ 1 1 (k + 1)) h1)).sub (h0.mul_left σ)
  have hc : ∀ k : ℕ, ((k : ℂ) + 1) * T σ 1 1 (k + 1) * z ^ k -
      sh (fun k : ℕ => ((k : ℂ) + 1) * T σ 1 1 (k + 1)) k * z ^ k - σ * (T σ 1 1 k * z ^ k) = 0 := by
    intro k
    rcases k with _ | j
    · have e := E_succ h 0
      simp only [sh, Nat.cast_zero] at e ⊢
      linear_combination z ^ 0 * e
    · have e := E_succ h (j + 1)
      simp only [sh] at e ⊢
      push_cast at e ⊢
      linear_combination z ^ (j + 1) * e
  have := hall.unique (by simp only [hc]; exact hasSum_zero)
  linear_combination this

/-- **Binomial series.** (1 − t)^σ ₂F₁(σ, 1; 1; t) = 1 for real −1 < t < 1, when σ is not a pole. -/
theorem binom {σ : ℂ} (h : ND σ 1 1) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) :
    (1 - (t : ℂ)) ^ σ * ₂F₁ σ 1 1 (t : ℂ) = 1 := by
  set g : ℝ → ℂ := fun u => (1 - (u : ℂ)) ^ σ * ₂F₁ σ 1 1 (u : ℂ)
  have hn : ∀ u ∈ Ioo (-1 : ℝ) 1, ‖(u : ℂ)‖ < 1 := fun u hu => by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; exact hu
  have hslit : ∀ u ∈ Ioo (-1 : ℝ) 1, 1 - (u : ℂ) ∈ slitPlane := fun u hu => by
    rw [show 1 - (u : ℂ) = ((1 - u : ℝ) : ℂ) by push_cast; ring]
    exact ofReal_mem_slitPlane.2 (by linarith [hu.2])
  have hd : ∀ u ∈ Ioo (-1 : ℝ) 1, HasDerivAt g 0 u := by
    intro u hu
    have h1 : HasDerivAt (fun z : ℂ => (1 - z) ^ σ) (σ * (1 - (u : ℂ)) ^ (σ - 1) * (-1)) (u : ℂ) :=
      ((hasDerivAt_id (u : ℂ)).const_sub 1).cpow_const (hslit u hu)
    have h2 := (h1.mul (hasDerivAt_F h (hn u hu))).comp_ofReal
    convert h2 using 1
    have hne : 1 - (u : ℂ) ≠ 0 := slitPlane_ne_zero (hslit u hu)
    have e := binom_ode h (hn u hu)
    have hp : (1 - (u : ℂ)) ^ σ = (1 - (u : ℂ)) ^ (σ - 1) * (1 - (u : ℂ)) := by
      conv_lhs => rw [show σ = (σ - 1) + 1 by ring]
      rw [cpow_add _ _ hne, cpow_one]
    rw [hp]
    linear_combination -(1 - (u : ℂ)) ^ (σ - 1) * e
  have hc := isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun u hu => (hd u hu).differentiableAt.differentiableWithinAt)
    (fun u hu => (hd u hu).deriv) ht (show (0 : ℝ) ∈ Ioo (-1 : ℝ) 1 by norm_num)
  simp only [g] at hc
  rw [hc]; simp [ordinaryHypergeometric_zero]

theorem poch_eq_prod (x : ℂ) (n : ℕ) : (ascPochhammer ℂ n).eval x = ∏ j ∈ range n, (x + j) := by
  induction n with
  | zero => simp
  | succ n ih => rw [ascPochhammer_succ_eval, ih, prod_range_succ]

theorem poch_ne_zero {x : ℂ} (hx : ∀ k : ℕ, (k : ℂ) ≠ -x) (n : ℕ) : (ascPochhammer ℂ n).eval x ≠ 0 := by
  rw [Ne, ascPochhammer_eval_eq_zero_iff]
  rintro ⟨k, -, hk⟩; exact hx k hk

theorem GammaSeq_eq (x : ℂ) (k : ℕ) :
    GammaSeq x k = (k : ℂ) ^ x * (k.factorial : ℂ) / (ascPochhammer ℂ (k + 1)).eval x := by
  rw [GammaSeq, poch_eq_prod]

/-- e_k(ρ) = (ρ)_k/k! is a positive real for real ρ > 0. -/
theorem E_real {ρ : ℝ} (hρ : 0 < ρ) (k : ℕ) : ∃ x : ℝ, 0 < x ∧ T (ρ : ℂ) 1 1 k = x := by
  induction k with
  | zero => exact ⟨1, one_pos, by simp⟩
  | succ k ih =>
    obtain ⟨x, hx, e⟩ := ih
    refine ⟨(ρ + k) / (k + 1) * x, by positivity, ?_⟩
    have h := E_succ (ND_re (σ := (ρ : ℂ)) (by simpa using hρ)) k
    have hk : (k : ℂ) + 1 ≠ 0 := by exact_mod_cast k.succ_ne_zero
    rw [e] at h
    push_cast
    field_simp
    linear_combination h

/-- **The coefficient ratio.** With σ = a + b − c, Re σ > 0 and L = Γ(c)Γ(σ)/(Γ(a)Γ(b)),
|T_k − L e_k(σ)| / e_k(Re σ) → 0, where T_k are the coefficients of ₂F₁(a, b; c; ·) and e_k(σ) = (σ)_k/k!.
The proof writes each Pochhammer symbol by Gauss's sequence `GammaSeq`, which tends to Γ. -/
theorem ratio_tendsto {a b c : ℂ} (h : ND a b c) (hσ : 0 < (a + b - c).re) :
    Tendsto (fun k : ℕ => ‖(T a b c k - Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) *
      T (a + b - c) 1 1 k) / T ((a + b - c).re : ℂ) 1 1 k‖) atTop (𝓝 0) := by
  set σ := a + b - c with hσdef
  set ρ : ℂ := (σ.re : ℂ) with hρdef
  set L := Gamma c * Gamma σ / (Gamma a * Gamma b) with hL
  have ha : ∀ k : ℕ, (k : ℂ) ≠ -a := fun k => (h k).1
  have hb : ∀ k : ℕ, (k : ℂ) ≠ -b := fun k => (h k).2.1
  have hc : ∀ k : ℕ, (k : ℂ) ≠ -c := fun k => (h k).2.2
  have hs : ∀ k : ℕ, (k : ℂ) ≠ -σ := fun k => (ND_re hσ k).1
  have hr : ∀ k : ℕ, (k : ℂ) ≠ -ρ := fun k => (ND_re (σ := ρ) (by simpa [hρdef] using hσ) k).1
  have h1 : ∀ k : ℕ, (k : ℂ) ≠ -1 := fun k => (ND_re hσ k).2.1
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have hGa := Gamma_ne_zero (pole ha)
  have hGb := Gamma_ne_zero (pole hb)
  have hGs := Gamma_ne_zero (pole hs)
  have hlim : Tendsto (fun k : ℕ => GammaSeq ρ k * (GammaSeq c k / (GammaSeq a k * GammaSeq b k) -
      L / GammaSeq σ k)) atTop (𝓝 (Gamma ρ * (Gamma c / (Gamma a * Gamma b) - L / Gamma σ))) :=
    (GammaSeq_tendsto_Gamma ρ).mul (((GammaSeq_tendsto_Gamma c).div ((GammaSeq_tendsto_Gamma a).mul
      (GammaSeq_tendsto_Gamma b)) (mul_ne_zero hGa hGb)).sub ((tendsto_const_nhds).div
      (GammaSeq_tendsto_Gamma σ) hGs))
  have h0 : Gamma ρ * (Gamma c / (Gamma a * Gamma b) - L / Gamma σ) = 0 := by
    rw [hL]; field_simp; ring
  rw [h0] at hlim
  have hlim' := hlim.norm
  rw [norm_zero] at hlim'
  rw [← tendsto_add_atTop_iff_nat 1]
  refine hlim'.congr' (eventually_atTop.2 ⟨1, fun k hk => ?_⟩)
  have hk0 : (k : ℂ) ≠ 0 := by exact_mod_cast (show k ≠ 0 by omega)
  have hkpos : 0 < k := by omega
  have hpow : (k : ℂ) ^ σ = (k : ℂ) ^ a * (k : ℂ) ^ b / (k : ℂ) ^ c := by
    rw [hσdef, cpow_sub _ _ hk0, cpow_add _ _ hk0]
  have hnorm : ‖(k : ℂ) ^ σ‖ = ‖(k : ℂ) ^ ρ‖ := by
    rw [norm_natCast_cpow_of_pos hkpos, norm_natCast_cpow_of_pos hkpos, hρdef, ofReal_re]
  have nk : ∀ x : ℂ, (k : ℂ) ^ x ≠ 0 := fun x e => hk0 ((cpow_eq_zero_iff _ _).1 e).1
  have hf : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have hf1 : ((k + 1).factorial : ℂ) ≠ 0 := by exact_mod_cast (k + 1).factorial_ne_zero
  have Pa := poch_ne_zero ha (k + 1)
  have Pb := poch_ne_zero hb (k + 1)
  have Pc := poch_ne_zero hc (k + 1)
  have Ps := poch_ne_zero hs (k + 1)
  have Pr := poch_ne_zero hr (k + 1)
  have P1 := poch_ne_zero h1 (k + 1)
  have key : (T a b c (k + 1) - L * T σ 1 1 (k + 1)) / T ρ 1 1 (k + 1) =
      ((k : ℂ) ^ σ / (k : ℂ) ^ ρ) * (GammaSeq ρ k * (GammaSeq c k / (GammaSeq a k * GammaSeq b k) -
        L / GammaSeq σ k)) := by
    simp only [T, ordinaryHypergeometricCoefficient, GammaSeq_eq]
    rw [hpow]
    have := nk a; have := nk b; have := nk c; have := nk ρ
    field_simp
  show _ = ‖(T a b c (k + 1) - L * T σ 1 1 (k + 1)) / T ρ 1 1 (k + 1)‖
  rw [key, norm_mul ((k : ℂ) ^ σ / (k : ℂ) ^ ρ), norm_div, hnorm, div_self (norm_ne_zero_iff.2 (nk ρ)), one_mul]

/-- Σ_k |(ρ)_k/k!| t^k = (1 − t)^(−ρ) for real ρ > 0 and 0 ≤ t < 1. -/
theorem hasSum_E_real {ρ : ℝ} (hρ : 0 < ρ) {t : ℝ} (ht : t ∈ Ico (0 : ℝ) 1) :
    HasSum (fun k : ℕ => ‖T (ρ : ℂ) 1 1 k‖ * t ^ k) ((1 - t) ^ (-ρ)) := by
  have hN : ND (ρ : ℂ) 1 1 := ND_re (by simpa using hρ)
  have hn : ‖(t : ℂ)‖ < 1 := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; constructor <;> linarith [ht.1, ht.2]
  have h1t : (0 : ℝ) < 1 - t := by linarith [ht.2]
  have hb := binom hN (t := t) ⟨by linarith [ht.1], ht.2⟩
  rw [show (1 - (t : ℂ)) ^ (ρ : ℂ) = (((1 - t) ^ ρ : ℝ) : ℂ) by
    rw [ofReal_cpow h1t.le]; push_cast; ring] at hb
  have hF : ₂F₁ (ρ : ℂ) 1 1 (t : ℂ) = (((1 - t) ^ (-ρ) : ℝ) : ℂ) := by
    rw [Real.rpow_neg h1t.le, ofReal_inv]; exact eq_inv_of_mul_eq_one_right hb
  have hs := hasSum_F hN hn
  rw [hF] at hs
  refine Complex.hasSum_ofReal.1 ?_
  convert hs using 1
  funext k
  obtain ⟨x, hx, e⟩ := E_real hρ k
  rw [e, Complex.norm_real, Real.norm_of_nonneg hx.le]; push_cast; ring

theorem tendsto_one_sub_rpow {p : ℝ} (hp : 0 < p) (A : ℝ) :
    Tendsto (fun t : ℝ => (1 - t) ^ p * A) (𝓝[<] 1) (𝓝 0) := by
  have hc : ContinuousAt (fun t : ℝ => (1 - t) ^ p * A) 1 :=
    ((continuousAt_const.sub continuousAt_id).rpow_const (Or.inr hp.le)).mul continuousAt_const
  have h0 : (fun t : ℝ => (1 - t) ^ p * A) 1 = 0 := by simp [Real.zero_rpow hp.ne']
  rw [← h0]; exact hc.tendsto.mono_left nhdsWithin_le_nhds

/-- **Abelian theorem at z = 1.** For Re(a + b − c) > 0 and parameters off the poles,
(1 − t)^(a+b−c) ₂F₁(a, b; c; t) → Γ(c)Γ(a+b−c)/(Γ(a)Γ(b)) as t → 1⁻ (DLMF 15.4.23). -/
theorem abel {a b c : ℂ} (h : ND a b c) (hσ : 0 < (a + b - c).re) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c) * ₂F₁ a b c (t : ℂ)) (𝓝[<] 1)
      (𝓝 (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b))) := by
  have hrat := ratio_tendsto h hσ
  set σ := a + b - c with hσdef
  set ρr := σ.re with hρr
  set L := Gamma c * Gamma σ / (Gamma a * Gamma b) with hL
  have hNs : ND σ 1 1 := ND_re hσ
  have hNr : ND (ρr : ℂ) 1 1 := ND_re (by simpa using hσ)
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨N, hN⟩ := eventually_atTop.1 (hrat.eventually (eventually_lt_nhds (half_pos hε)))
  set D : ℕ → ℂ := fun k => T a b c k - L * T σ 1 1 k with hD
  set A := ∑ k ∈ range N, ‖D k‖ with hA
  filter_upwards [(tendsto_one_sub_rpow hσ A).eventually (eventually_lt_nhds (half_pos hε)),
    Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht ht01
  have hn : ‖(t : ℂ)‖ < 1 := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; constructor <;> linarith [ht01.1, ht01.2]
  have h1t : (0 : ℝ) < 1 - t := by linarith [ht01.2]
  have hsD : HasSum (fun k : ℕ => D k * (t : ℂ) ^ k) (₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)) := by
    convert (hasSum_F h hn).sub ((hasSum_F hNs hn).mul_left L) using 1; funext k; simp only [hD]; ring
  have hb := binom hNs (t := t) ⟨by linarith [ht01.1], ht01.2⟩
  have heq : (1 - (t : ℂ)) ^ σ * ₂F₁ a b c (t : ℂ) - L =
      (1 - (t : ℂ)) ^ σ * (₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)) := by
    linear_combination L * hb
  have hnorm : ‖(1 - (t : ℂ)) ^ σ‖ = (1 - t) ^ ρr := by
    rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring, norm_cpow_eq_rpow_re_of_pos h1t]
  have hg := ((hasSum_E_real hσ ⟨ht01.1.le, ht01.2⟩).mul_left (ε / 2)).add
    (hasSum_sum_of_ne_finset_zero (s := range N) (f := fun k : ℕ => if k ∈ range N then ‖D k‖ * t ^ k else 0)
      (fun k hk => ite_eq_right hk))
  have hle := hsD.norm_le_of_bounded hg (fun k => by
    have htk : 0 ≤ t ^ k := pow_nonneg ht01.1.le k
    rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_of_nonneg ht01.1.le]
    by_cases hk : k ∈ range N
    · rw [ite_eq_left hk]
      have : 0 ≤ ε / 2 * (‖T (ρr : ℂ) 1 1 k‖ * t ^ k) := by positivity
      linarith
    · rw [ite_eq_right hk, add_zero]
      have hkN : N ≤ k := by simpa using hk
      have hr := hN k hkN
      have hT : T (ρr : ℂ) 1 1 k ≠ 0 := by
        obtain ⟨x, hx, e⟩ := E_real hσ k; rw [e]; exact_mod_cast hx.ne'
      rw [norm_div, div_lt_iff₀ (norm_pos_iff.2 hT)] at hr
      nlinarith)
  have hfin : ∑ k ∈ range N, (if k ∈ range N then ‖D k‖ * t ^ k else 0) ≤ A := by
    rw [hA]; refine sum_le_sum fun k hk => ?_
    rw [ite_eq_left hk]
    exact mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ ht01.1.le ht01.2.le)
  have hpow : (1 - t) ^ ρr * (1 - t) ^ (-ρr) = 1 := by
    rw [Real.rpow_neg h1t.le, mul_inv_cancel₀ (Real.rpow_pos_of_pos h1t _).ne']
  have hp0 : 0 ≤ (1 - t) ^ ρr := (Real.rpow_pos_of_pos h1t _).le
  rw [dist_eq_norm, heq, norm_mul, hnorm]
  calc (1 - t) ^ ρr * ‖₂F₁ a b c (t : ℂ) - L * ₂F₁ σ 1 1 (t : ℂ)‖
      ≤ (1 - t) ^ ρr * (ε / 2 * (1 - t) ^ (-ρr) + A) :=
        mul_le_mul_of_nonneg_left (hle.trans (by linarith)) hp0
    _ = ε / 2 + (1 - t) ^ ρr * A := by rw [mul_add, ← mul_assoc, mul_comm _ (ε / 2), mul_assoc, hpow, mul_one]
    _ < ε := by linarith

theorem ND.add_nat {a b c : ℂ} (h : ND a b c) (m : ℕ) : ND (a + m) (b + m) (c + m) := by
  induction m with
  | zero => simpa using h
  | succ m ih => convert ih.succ using 1 <;> push_cast <;> ring

/-- P_m = (a)_m (b)_m/(c)_m, the factor of the m-th derivative of ₂F₁(a, b; c; ·). -/
def Pm (a b c : ℂ) (m : ℕ) : ℂ := ∏ j ∈ range m, ((a + j) * (b + j) / (c + j))

theorem Pm_succ (a b c : ℂ) (m : ℕ) : Pm a b c (m + 1) = Pm a b c m * ((a + m) * (b + m) / (c + m)) :=
  prod_range_succ _ _

theorem Pm_eq (a b c : ℂ) (m : ℕ) :
    Pm a b c m = (ascPochhammer ℂ m).eval a * (ascPochhammer ℂ m).eval b / (ascPochhammer ℂ m).eval c := by
  simp only [Pm, poch_eq_prod, prod_div_distrib, prod_mul_distrib]

/-- dᵐ/dtᵐ ₂F₁(a, b; c; t) = P_m ₂F₁(a + m, b + m; c + m; t) on −1 < t < 1 (DLMF 15.5.2). -/
theorem iteratedDeriv_F {a b c : ℂ} (h : ND a b c) (m : ℕ) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) :
    iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t =
      Pm a b c m * ₂F₁ (a + m) (b + m) (c + m) (t : ℂ) := by
  induction m generalizing t with
  | zero => simp [Pm]
  | succ m ih =>
    have hn : ‖(t : ℂ)‖ < 1 := by
      rw [Complex.norm_real, Real.norm_eq_abs, abs_lt]; exact ht
    have hev : iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) =ᶠ[𝓝 t]
        fun u : ℝ => Pm a b c m * ₂F₁ (a + m) (b + m) (c + m) (u : ℂ) :=
      eventually_of_mem (isOpen_Ioo.mem_nhds ht) fun u hu => ih hu
    rw [iteratedDeriv_succ, hev.deriv_eq]
    have hd := ((hasDerivAt_F (h.add_nat m) hn).comp_ofReal).const_mul (Pm a b c m)
    rw [hd.deriv, Pm_succ]
    have e : ∀ x : ℂ, x + ((m + 1 : ℕ) : ℂ) = x + m + 1 := fun x => by push_cast; ring
    rw [e a, e b, e c]; ring

/-- **The light-cone limit of the m-th derivative.** With σ = a + b − c off the poles and Re σ + m > 0,
(1 − t)^(σ+m) dᵐ/dtᵐ ₂F₁(a, b; c; t) → Γ(c)Γ(σ)/(Γ(a)Γ(b)) · (σ)_m as t → 1⁻: the m-th derivative of
C(1 − t)^(−σ) with C = Γ(c)Γ(σ)/(Γ(a)Γ(b)) has this leading term. -/
theorem deriv_limit {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) (m : ℕ)
    (hm : 0 < (a + b - c).re + m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c + m) * iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * (ascPochhammer ℂ m).eval (a + b - c))) := by
  have e : (a + m) + (b + m) - (c + m) = a + b - c + m := by ring
  have hm' : 0 < ((a + m) + (b + m) - (c + m)).re := by rw [e]; simpa using hm
  have hab := (abel (h.add_nat m) hm').const_mul (Pm a b c m)
  rw [e] at hab
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have ha := pole fun k => (h k).1
  have hb := pole fun k => (h k).2.1
  have hc := pole fun k => (h k).2.2
  have q : ∀ x : ℂ, (∀ k : ℕ, x ≠ -k) → Gamma (x + m) = Gamma x * (ascPochhammer ℂ m).eval x := fun x hx => by
    rw [← Gamma_add_nat_div_Gamma_eq x hx]; field_simp [Gamma_ne_zero hx]
  have hval : Pm a b c m * (Gamma (c + m) * Gamma (a + b - c + m) / (Gamma (a + m) * Gamma (b + m))) =
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * (ascPochhammer ℂ m).eval (a + b - c) := by
    rw [Pm_eq, q a ha, q b hb, q c hc, q _ hσ]
    have := Gamma_ne_zero ha; have := Gamma_ne_zero hb
    have := poch_ne_zero (fun k => (h k).1) m; have := poch_ne_zero (fun k => (h k).2.1) m
    have := poch_ne_zero (fun k => (h k).2.2) m
    field_simp
  rw [hval] at hab
  refine hab.congr' ?_
  filter_upwards [Ioo_mem_nhdsLT (show (-1 : ℝ) < 1 by norm_num)] with t ht
  rw [iteratedDeriv_F h m ht]; ring

/-- ₂F₁(a, b; c; ·) is real-analytic on −1 < t < 1: its series has radius 1. -/
theorem analyticAt_F {a b c : ℂ} (h : ND a b c) {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) :
    AnalyticAt ℝ (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t := by
  have hr := ordinaryHypergeometricSeries_radius_eq_one ℂ a b c h
  have hb := (ordinaryHypergeometricSeries ℂ a b c).hasFPowerSeriesOnBall (by rw [hr]; exact one_pos)
  have hc : AnalyticAt ℂ (₂F₁ a b c) (t : ℂ) := by
    refine hb.analyticAt_of_mem ?_
    rw [hr, Metric.mem_eball, edist_dist, ENNReal.ofReal_lt_one, dist_zero_right, Complex.norm_real,
      Real.norm_eq_abs, abs_lt]
    exact ht
  exact hc.restrictScalars.comp (ofRealCLM.analyticAt t)

/-- **₂F₁ is not analytic at z = 1.** For parameters off the poles and σ = a + b − c ∉ {0, −1, −2, …}, no
function analytic at t = 1 agrees with ₂F₁(a, b; c; t) on some interval (1 − δ, 1). -/
theorem not_analytic {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1] fun u : ℝ => ₂F₁ a b c (u : ℂ) := by
  rintro ⟨g, hg, hgF⟩
  obtain ⟨m, hm⟩ : ∃ m : ℕ, 0 < (a + b - c).re + m := by
    obtain ⟨m, hm⟩ := exists_nat_gt (-(a + b - c).re); exact ⟨m, by linarith⟩
  have hlim := deriv_limit h hσ m hm
  have hcont : ContinuousAt (iteratedDeriv m g) 1 := by
    rw [iteratedDeriv_eq_iterate]; exact (hg.iterated_deriv m).continuousAt
  set B := ‖iteratedDeriv m g 1‖ + 1
  have hB : ∀ᶠ t in 𝓝 (1 : ℝ), ‖iteratedDeriv m g t‖ < B :=
    hcont.norm.eventually (eventually_lt_nhds (lt_add_one _))
  obtain ⟨u, hu, h1u, hsub⟩ := mem_nhdsWithin.1 hgF
  have hV : IsOpen (u ∩ Iio 1) := hu.inter isOpen_Iio
  have hzero : Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c + m) *
      iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t) (𝓝[<] 1) (𝓝 0) := by
    refine squeeze_zero_norm' ?_ (tendsto_one_sub_rpow hm B)
    filter_upwards [nhdsWithin_le_nhds hB, inter_mem_nhdsWithin (Iio 1) (hu.mem_nhds h1u)] with t htB htV
    have htV' : t ∈ u ∩ Iio 1 := ⟨htV.2, htV.1⟩
    have hev : g =ᶠ[𝓝 t] fun u : ℝ => ₂F₁ a b c (u : ℂ) :=
      eventually_of_mem (hV.mem_nhds htV') fun x hx => hsub hx
    have h1t : (0 : ℝ) < 1 - t := by linarith [show t < 1 from htV.1]
    rw [norm_mul, ← (hev.iteratedDeriv m).eq_of_nhds, show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring,
      norm_cpow_eq_rpow_re_of_pos h1t]
    simp only [add_re, natCast_re]
    exact mul_le_mul_of_nonneg_left htB.le (Real.rpow_nonneg h1t.le _)
  have h0 := tendsto_nhds_unique hlim hzero
  have pole : ∀ {x : ℂ}, (∀ k : ℕ, (k : ℂ) ≠ -x) → ∀ k : ℕ, x ≠ -k :=
    fun hx k e => hx k (by rw [e]; ring)
  have hP := poch_ne_zero (x := a + b - c) (fun k e => hσ k (by linear_combination e)) m
  exact mul_ne_zero (div_ne_zero (mul_ne_zero (Gamma_ne_zero (pole fun k => (h k).2.2)) (Gamma_ne_zero hσ))
    (mul_ne_zero (Gamma_ne_zero (pole fun k => (h k).1)) (Gamma_ne_zero (pole fun k => (h k).2.1)))) hP h0

/-- x φ(x²) is not analytic at x = 1 when φ(t) is not analytic at t = 1 (both from the left):
otherwise φ(t) = g(√t)/√t near 1⁻, with √t = exp(log t / 2) analytic at 1. -/
theorem not_analytic_sq {φ : ℂ → ℂ}
    (hφ : ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1] fun u : ℝ => φ (u : ℂ)) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1] fun x : ℝ => (x : ℂ) * φ ((x : ℂ) ^ 2) := by
  rintro ⟨g, hg, hgy⟩
  set r : ℝ → ℝ := fun t => Real.exp (Real.log t / 2) with hrdef
  have r1 : r 1 = 1 := by simp [hrdef]
  have hr : AnalyticAt ℝ r 1 := ((analyticAt_log one_pos).div_const (c := (2 : ℝ))).rexp'
  have hg' : AnalyticAt ℝ g (r 1) := by rw [r1]; exact hg
  refine hφ ⟨fun t => (r t)⁻¹ • g (r t), (hr.inv (by rw [r1]; exact one_ne_zero)).smul (hg'.comp hr), ?_⟩
  have hT : Tendsto r (𝓝[<] 1) (𝓝[<] 1) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have := hr.continuousAt.tendsto; rw [r1] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht
      show Real.exp (Real.log t / 2) < 1
      rw [Real.exp_lt_one_iff]; linarith [Real.log_neg ht.1 ht.2]
  filter_upwards [hgy.comp_tendsto hT, Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with t ht ht01
  simp only [Function.comp_apply] at ht
  have hrt : r t ^ 2 = t := by
    simp only [hrdef]
    rw [sq, ← Real.exp_add, show Real.log t / 2 + Real.log t / 2 = Real.log t by ring, Real.exp_log ht01.1]
  have hr0 : ((r t : ℝ) : ℂ) ≠ 0 := ofReal_ne_zero.2 (Real.exp_pos _).ne'
  show (r t)⁻¹ • g (r t) = φ (t : ℂ)
  rw [ht, ← ofReal_pow, hrt, Complex.real_smul, ofReal_inv, ← mul_assoc, inv_mul_cancel₀ hr0, one_mul]

theorem sigma_abk (n : ℕ) (s : ℂ) : (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 = s + 1 - n / 2 := by ring

theorem not_pole_abk (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ∀ k : ℕ, (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 ≠ -k := by
  rw [sigma_abk]; exact not_pole_of_im (by simpa using hs)

/-- **Row 5, the coefficient.** With α = (1 + s)/2, β = (2 + s)/2, κ = (n + 1)/2, Im s ≠ 0 and
m > n/2 − 1 − Re s, (1 − t)^(s+1−n/2+m) dᵐ/dtᵐ ₂F₁(α, β; κ; t) → C(n, s) (s + 1 − n/2)_m as t → 1⁻:
C(n, s) is the coefficient of the leading singular term (1 − t)^(n/2−1−s), t = x². -/
theorem lightcone_coeff (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) (m : ℕ) (hm : (n : ℝ) / 2 - 1 - s.re < m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (s + 1 - n / 2 + m) *
      iteratedDeriv m (fun u : ℝ => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Cns n s * (ascPochhammer ℂ m).eval (s + 1 - n / 2))) := by
  have hre : 0 < ((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2).re + m := by
    rw [sigma_abk]; simp; linarith
  have := deriv_limit (ND_abk n hs) (not_pole_abk n hs) m hre
  rw [sigma_abk] at this
  exact this

/-- **Row 5, non-analyticity.** y(x) = x ₂F₁(α, β; κ; x²) is not analytic at x = 1 for Im s ≠ 0. -/
theorem y_not_analytic (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[<] 1]
      fun x : ℝ => (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) :=
  not_analytic_sq (not_analytic (ND_abk n hs) (not_pole_abk n hs))

/-- A bounded factor times (1 − t)^p, Re p > 0, tends to 0 as t → 1⁻. -/
theorem tendsto_cpow_mul {p : ℂ} (hp : 0 < p.re) {φ : ℝ → ℂ} (hφ : ContinuousAt φ 1) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ p * φ t) (𝓝[<] 1) (𝓝 0) := by
  have hB : ∀ᶠ t in 𝓝 (1 : ℝ), ‖φ t‖ < ‖φ 1‖ + 1 :=
    hφ.norm.eventually (eventually_lt_nhds (lt_add_one _))
  refine squeeze_zero_norm' ?_ (tendsto_one_sub_rpow hp (‖φ 1‖ + 1))
  filter_upwards [nhdsWithin_le_nhds hB, self_mem_nhdsWithin] with t htB (ht : t < 1)
  have h1t : (0 : ℝ) < 1 - t := by linarith
  rw [norm_mul, show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring, norm_cpow_eq_rpow_re_of_pos h1t]
  exact mul_le_mul_of_nonneg_left htB.le (Real.rpow_nonneg h1t.le _)

/-- H₀ = h, H_(m+1) = (σ + m) H_m + (1 − t) H_m': dᵐ/dtᵐ [(1 − t)^(−σ) h] = (1 − t)^(−σ−m) H_m. -/
def Hs (σ : ℂ) (h : ℝ → ℂ) : ℕ → ℝ → ℂ
  | 0 => h
  | m + 1 => fun u => (σ + m) * Hs σ h m u + (1 - (u : ℂ)) * deriv (Hs σ h m) u

theorem Hs_analytic {σ : ℂ} {h : ℝ → ℂ} {S : Set ℝ} (hh : AnalyticOnNhd ℝ h S) (m : ℕ) :
    AnalyticOnNhd ℝ (Hs σ h m) S := by
  induction m with
  | zero => exact hh
  | succ m ih =>
    intro u hu
    simp only [Hs]
    exact (analyticAt_const.mul (ih u hu)).add
      ((analyticAt_const.sub (ofRealCLM.analyticAt u)).mul (ih.deriv u hu))

theorem Hs_one (σ : ℂ) (h : ℝ → ℂ) (m : ℕ) : Hs σ h m 1 = (ascPochhammer ℂ m).eval σ * h 1 := by
  induction m with
  | zero => simp [Hs]
  | succ m ih =>
    simp only [Hs, ofReal_one, sub_self, zero_mul, add_zero]
    rw [ih, ascPochhammer_succ_eval]; ring

/-- dᵐ/dtᵐ [h₁ + C' (1 − t)^(−σ) h₂] = h₁^(m) + C' (1 − t)^(−σ−m) H_m on S ∩ (−∞, 1), for h₁, h₂ analytic on
the open set S. -/
theorem iteratedDeriv_form {σ C' : ℂ} {h₁ h₂ : ℝ → ℂ} {S : Set ℝ} (hS : IsOpen S)
    (h1 : AnalyticOnNhd ℝ h₁ S) (h2 : AnalyticOnNhd ℝ h₂ S) (m : ℕ) {t : ℝ} (ht : t ∈ S ∩ Iio 1) :
    iteratedDeriv m (fun u : ℝ => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) t =
      deriv^[m] h₁ t + C' * ((1 - (t : ℂ)) ^ (-σ - m) * Hs σ h₂ m t) := by
  induction m generalizing t with
  | zero => simp [Hs]
  | succ m ih =>
    have hV : IsOpen (S ∩ Iio 1) := hS.inter isOpen_Iio
    have ev : iteratedDeriv m (fun u : ℝ => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) =ᶠ[𝓝 t]
        fun u => deriv^[m] h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ - m) * Hs σ h₂ m u) :=
      eventually_of_mem (hV.mem_nhds ht) fun u hu => ih hu
    rw [iteratedDeriv_succ, ev.deriv_eq]
    have hslit : 1 - (t : ℂ) ∈ slitPlane := by
      rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring]
      exact ofReal_mem_slitPlane.2 (by linarith [show t < 1 from ht.2])
    have hne : 1 - (t : ℂ) ≠ 0 := slitPlane_ne_zero hslit
    have d1 : HasDerivAt (deriv^[m] h₁) (deriv^[m + 1] h₁ t) t := by
      rw [Function.iterate_succ_apply']
      exact ((h1.iterated_deriv m) t ht.1).differentiableAt.hasDerivAt
    have dc : HasDerivAt (fun z : ℂ => (1 - z) ^ (-σ - m))
        ((-σ - m) * (1 - (t : ℂ)) ^ (-σ - m - 1) * (-1)) (t : ℂ) :=
      ((hasDerivAt_id (t : ℂ)).const_sub 1).cpow_const hslit
    have dH : HasDerivAt (Hs σ h₂ m) (deriv (Hs σ h₂ m) t) t :=
      ((Hs_analytic h2 m) t ht.1).differentiableAt.hasDerivAt
    refine (d1.add ((dc.comp_ofReal.mul dH).const_mul C')).deriv.trans ?_
    have e1 : -σ - (m : ℂ) - 1 = -σ - ((m + 1 : ℕ) : ℂ) := by push_cast; ring
    have e2 : (1 - (t : ℂ)) ^ (-σ - (m : ℂ)) = (1 - (t : ℂ)) ^ (-σ - ((m + 1 : ℕ) : ℂ)) * (1 - (t : ℂ)) := by
      rw [show -σ - (m : ℂ) = (-σ - ((m + 1 : ℕ) : ℂ)) + 1 by push_cast; ring, cpow_add _ _ hne, cpow_one]
    rw [e1, e2]
    simp only [Hs]
    push_cast
    ring

/-- **The limit of the connection formula's form.** If f(t) = h₁(t) + C' (1 − t)^(−σ) h₂(t) near t = 1⁻, with h₁
and h₂ analytic at 1, then (1 − t)^(σ+m) dᵐ/dtᵐ f(t) → C' (σ)_m h₂(1) for every m with Re σ + m > 0. -/
theorem form_limit {σ C' : ℂ} {h₁ h₂ f : ℝ → ℂ} (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1)
    (hf : f =ᶠ[𝓝[<] 1] fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u)) (m : ℕ) (hm : 0 < σ.re + m) :
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (σ + m) * iteratedDeriv m f t) (𝓝[<] 1)
      (𝓝 (C' * ((ascPochhammer ℂ m).eval σ * h₂ 1))) := by
  obtain ⟨S, hSa, hS, h1S⟩ := eventually_nhds_iff.1 (h1.eventually_analyticAt.and h2.eventually_analyticAt)
  obtain ⟨u, hu, h1u, hsub⟩ := mem_nhdsWithin.1 hf
  have hV : IsOpen (S ∩ u) := hS.inter hu
  have hA1 : AnalyticOnNhd ℝ h₁ (S ∩ u) := fun y hy => (hSa y hy.1).1
  have hA2 : AnalyticOnNhd ℝ h₂ (S ∩ u) := fun y hy => (hSa y hy.1).2
  have hc0 := tendsto_cpow_mul (p := σ + m) (by simpa using hm) ((h1.iterated_deriv m).continuousAt)
  have hc1 : Tendsto (fun t : ℝ => C' * Hs σ h₂ m t) (𝓝[<] 1) (𝓝 (C' * Hs σ h₂ m 1)) :=
    ((continuousAt_const.mul ((Hs_analytic hA2 m) 1 ⟨h1S, h1u⟩).continuousAt).tendsto).mono_left
      nhdsWithin_le_nhds
  rw [← Hs_one, ← zero_add (C' * Hs σ h₂ m 1)]
  refine (hc0.add hc1).congr' ?_
  filter_upwards [inter_mem_nhdsWithin (Iio 1) (hV.mem_nhds ⟨h1S, h1u⟩)] with t ht
  have htV : t ∈ (S ∩ u) ∩ Iio 1 := ⟨ht.2, ht.1⟩
  have hev : f =ᶠ[𝓝 t] fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-σ) * h₂ u) :=
    eventually_of_mem ((hV.inter isOpen_Iio).mem_nhds htV) fun x hx => hsub ⟨hx.1.2, hx.2⟩
  rw [(hev.iteratedDeriv m).eq_of_nhds, iteratedDeriv_form hV hA1 hA2 m htV]
  have hne : 1 - (t : ℂ) ≠ 0 := by
    rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring]
    exact ofReal_ne_zero.2 (by linarith [show t < 1 from ht.1])
  have e1 : (1 - (t : ℂ)) ^ (σ + m) * (1 - (t : ℂ)) ^ (-σ - m) = 1 := by
    rw [← cpow_add _ _ hne, show σ + (m : ℂ) + (-σ - m) = 0 by ring, cpow_zero]
  linear_combination (-(C' * Hs σ h₂ m t)) * e1

/-- **The singular coefficient is unique.** If near t = 1⁻
₂F₁(a, b; c; t) = h₁(t) + C' (1 − t)^(c−a−b) h₂(t) with h₁ and h₂ analytic at 1 and h₂(1) = 1, the form of the
connection formula (DLMF 15.8.4), then C' = Γ(c)Γ(a + b − c)/(Γ(a)Γ(b)). -/
theorem coeff_unique {a b c : ℂ} (h : ND a b c) (hσ : ∀ k : ℕ, a + b - c ≠ -k) {C' : ℂ} {h₁ h₂ : ℝ → ℂ}
    (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1) (h21 : h₂ 1 = 1)
    (hF : (fun u : ℝ => ₂F₁ a b c (u : ℂ)) =ᶠ[𝓝[<] 1]
      fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-(a + b - c)) * h₂ u)) :
    C' = Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) := by
  obtain ⟨m, hm⟩ : ∃ m : ℕ, 0 < (a + b - c).re + m := by
    obtain ⟨m, hm⟩ := exists_nat_gt (-(a + b - c).re); exact ⟨m, by linarith⟩
  have := tendsto_nhds_unique (form_limit h1 h2 hF m hm) (deriv_limit h hσ m hm)
  rw [h21, mul_one] at this
  exact mul_right_cancel₀ (poch_ne_zero (x := a + b - c) (fun k e => hσ k (by linear_combination e)) m) this

/-- **Row 5, the coefficient of the branch.** For Im s ≠ 0, if near t = 1⁻
₂F₁(α, β; κ; t) = h₁(t) + C' (1 − t)^(n/2−1−s) h₂(t) with h₁ and h₂ analytic at 1 and h₂(1) = 1, then
C' = C(n, s). -/
theorem lightcone_coeff_unique (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) {C' : ℂ} {h₁ h₂ : ℝ → ℂ}
    (h1 : AnalyticAt ℝ h₁ 1) (h2 : AnalyticAt ℝ h₂ 1) (h21 : h₂ 1 = 1)
    (hF : (fun u : ℝ => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (u : ℂ)) =ᶠ[𝓝[<] 1]
      fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ ((n : ℂ) / 2 - 1 - s) * h₂ u)) :
    C' = Cns n s := by
  have e : -((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2) = (n : ℂ) / 2 - 1 - s := by ring
  have := coeff_unique (ND_abk n hs) (not_pole_abk n hs) h1 h2 h21 (by rw [e]; exact hF)
  rw [sigma_abk] at this
  exact this

/-! ### Row 5 controls -/

theorem T_one (k : ℕ) : T 1 1 1 k = 1 := by
  simp only [T, ordinaryHypergeometricCoefficient, ascPochhammer_eval_one]
  have : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  field_simp

/-- Control for `binom`: with σ + 1 for σ in the exponent, the identity fails at σ = 1, t = 1/2. -/
theorem binom_control : ¬ ∀ σ : ℂ, ND σ 1 1 → ∀ t ∈ Ioo (-1 : ℝ) 1,
    (1 - (t : ℂ)) ^ (σ + 1) * ₂F₁ σ 1 1 (t : ℂ) = 1 := by
  intro h
  have ht : ((1 : ℝ) / 2) ∈ Ioo (-1 : ℝ) 1 := by norm_num
  have h1 := binom ND_one ht
  have h2 := h 1 ND_one _ ht
  rw [cpow_one] at h1
  rw [show (1 : ℂ) + 1 = ((2 : ℕ) : ℂ) by norm_num, cpow_natCast] at h2
  push_cast at h1 h2
  have e : ₂F₁ (1 : ℂ) 1 1 ((1 : ℂ) / 2) = 2 := by linear_combination 2 * h1
  rw [e] at h2; norm_num at h2

/-- Control for `abel`: with Γ(a)Γ(b) and Γ(c)Γ(a + b − c) swapped, the limit fails at a = b = 2, c = 3, where
the true limit is Γ(3)Γ(1)/(Γ(2)Γ(2)) = 2. -/
theorem abel_control : ¬ ∀ a b c : ℂ, ND a b c → 0 < (a + b - c).re →
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c) * ₂F₁ a b c (t : ℂ)) (𝓝[<] 1)
      (𝓝 (Gamma a * Gamma b / (Gamma c * Gamma (a + b - c)))) := by
  intro h
  have hN : ND 2 2 3 := by
    intro k
    have hk : (0 : ℝ) ≤ k := k.cast_nonneg
    refine ⟨fun e => ?_, fun e => ?_, fun e => ?_⟩
    all_goals have := congrArg Complex.re e; simp at this; linarith
  have hre : 0 < ((2 : ℂ) + 2 - 3).re := by norm_num
  have e := tendsto_nhds_unique (abel hN hre) (h 2 2 3 hN hre)
  have g2 : Gamma 2 = 1 := by
    rw [show (2 : ℂ) = ((1 : ℕ) : ℂ) + 1 by norm_num, Gamma_nat_eq_factorial]; simp
  have g3 : Gamma 3 = 2 := by
    rw [show (3 : ℂ) = ((2 : ℕ) : ℂ) + 1 by norm_num, Gamma_nat_eq_factorial]; simp [Nat.factorial]
  rw [show (2 : ℂ) + 2 - 3 = 1 by norm_num, g2, g3, Gamma_one] at e
  norm_num at e

/-- Control for `iteratedDeriv_F`: with c + j + 1 for c + j in P_m, the formula fails at a = b = c = 1, m = 1,
t = 0. -/
theorem iteratedDeriv_F_control : ¬ ∀ a b c : ℂ, ND a b c → ∀ m : ℕ, ∀ t ∈ Ioo (-1 : ℝ) 1,
    iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t =
      (∏ j ∈ range m, ((a + j) * (b + j) / (c + j + 1))) * ₂F₁ (a + m) (b + m) (c + m) (t : ℂ) := by
  intro h
  have h0 : (0 : ℝ) ∈ Ioo (-1 : ℝ) 1 := by norm_num
  have e := h 1 1 1 ND_one 1 0 h0
  rw [iteratedDeriv_F ND_one 1 h0] at e
  norm_num [Pm, ordinaryHypergeometric_zero] at e

/-- Control for `deriv_limit`: without the factor (σ)_m, the limit fails at a = b = c = 1, m = 2, where the
true limit is (1)_2 = 2. -/
theorem deriv_limit_control : ¬ ∀ a b c : ℂ, ND a b c → (∀ k : ℕ, a + b - c ≠ -k) → ∀ m : ℕ,
    0 < (a + b - c).re + m →
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (a + b - c + m) * iteratedDeriv m (fun u : ℝ => ₂F₁ a b c (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b))) := by
  intro h
  have hσ : ∀ k : ℕ, (1 : ℂ) + 1 - 1 ≠ -k := not_pole_of_re (by norm_num)
  have hm : 0 < ((1 : ℂ) + 1 - 1).re + (2 : ℕ) := by norm_num
  have e := tendsto_nhds_unique (deriv_limit ND_one hσ 2 hm) (h 1 1 1 ND_one hσ 2 hm)
  rw [show (1 : ℂ) + 1 - 1 = 1 by norm_num, Gamma_one, ascPochhammer_eval_one] at e
  norm_num [Nat.factorial] at e

/-- Control for `lightcone_coeff`: without the factor (s + 1 − n/2)_m, the limit fails at n = 0, s = i, m = 1. -/
theorem lightcone_coeff_control : ¬ ∀ (n : ℕ) (s : ℂ), s.im ≠ 0 → ∀ m : ℕ, (n : ℝ) / 2 - 1 - s.re < m →
    Tendsto (fun t : ℝ => (1 - (t : ℂ)) ^ (s + 1 - n / 2 + m) *
      iteratedDeriv m (fun u : ℝ => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (u : ℂ)) t)
      (𝓝[<] 1) (𝓝 (Cns n s)) := by
  intro h
  have hs : I.im ≠ 0 := by simp
  have hm : ((0 : ℕ) : ℝ) / 2 - 1 - I.re < (1 : ℕ) := by norm_num
  have e := tendsto_nhds_unique (lightcone_coeff 0 hs 1 hm) (h 0 I hs 1 hm)
  have hC : Cns 0 I ≠ 0 := by
    have := (Cns_ne_zero 0 1 one_ne_zero 1 odd_one).2.2.2.2
    simpa using this
  rw [ascPochhammer_one, Polynomial.eval_X] at e
  have e' : Cns 0 I * I = 0 := by push_cast at e; linear_combination e
  exact hC ((mul_eq_zero.1 e').resolve_right I_ne_zero)

/-- Control for `not_analytic`: from the right of 1 the statement fails at a = b = c = 1, as Mathlib's ₂F₁ is 0
off the disc of convergence (a divergent sum is 0 there), and 0 is analytic. -/
theorem not_analytic_control : ¬ ∀ a b c : ℂ, ND a b c → (∀ k : ℕ, a + b - c ≠ -k) →
    ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g 1 ∧ g =ᶠ[𝓝[>] 1] fun u : ℝ => ₂F₁ a b c (u : ℂ) := by
  intro h
  refine h 1 1 1 ND_one (not_pole_of_re (by norm_num)) ⟨fun _ => 0, analyticAt_const, ?_⟩
  filter_upwards [self_mem_nhdsWithin] with t (ht : 1 < t)
  show (0 : ℂ) = ₂F₁ 1 1 1 (t : ℂ)
  rw [F_eq_tsum, tsum_eq_zero_of_not_summable]
  simp only [T_one, one_mul]
  rw [summable_geometric_iff_norm_lt_one, Complex.norm_real, Real.norm_eq_abs, abs_lt]
  intro h'; linarith [h'.2]

/-- Control for `y_not_analytic`: at x = 1/2 in place of x = 1 the statement fails (n = 0, s = i), as y is
analytic there. -/
theorem y_not_analytic_control : ¬ ∀ (n : ℕ) (s : ℂ), s.im ≠ 0 → ¬ ∃ g : ℝ → ℂ, AnalyticAt ℝ g (1 / 2) ∧
    g =ᶠ[𝓝[<] (1 / 2)] fun x : ℝ => (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) := by
  intro h
  refine h 0 I (by simp) ⟨_, ?_, EventuallyEq.rfl⟩
  have hF := analyticAt_F (ND_abk 0 (s := I) (by simp)) (t := (1 / 2) ^ 2) (by norm_num)
  have hsq : AnalyticAt ℝ (fun x : ℝ => x ^ 2) (1 / 2) := by fun_prop
  have hc := hF.comp_of_eq hsq (by norm_num)
  refine AnalyticAt.mul (ofRealCLM.analyticAt _) ?_
  convert hc using 1
  funext x; simp [Function.comp_apply, ofReal_pow]

/-- Control for `coeff_unique`: without h₂(1) = 1 it fails at a = b = c = 1, where
₂F₁(1, 1; 1; t) = 1/(1 − t) = ½ (1 − t)^(−1) · 2 but Γ(1)Γ(1)/(Γ(1)Γ(1)) = 1. -/
theorem coeff_unique_control : ¬ ∀ a b c : ℂ, ND a b c → (∀ k : ℕ, a + b - c ≠ -k) → ∀ (C' : ℂ) (h₁ h₂ : ℝ → ℂ),
    AnalyticAt ℝ h₁ 1 → AnalyticAt ℝ h₂ 1 → (fun u : ℝ => ₂F₁ a b c (u : ℂ)) =ᶠ[𝓝[<] 1]
      (fun u => h₁ u + C' * ((1 - (u : ℂ)) ^ (-(a + b - c)) * h₂ u)) →
    C' = Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) := by
  intro h
  have e := h 1 1 1 ND_one (not_pole_of_re (by norm_num)) (1 / 2) (fun _ => 0) (fun _ => 2) analyticAt_const
    analyticAt_const (by
      filter_upwards [Ioo_mem_nhdsLT (show (-1 : ℝ) < 1 by norm_num)] with t ht
      have hb := binom ND_one ht
      have hne : 1 - (t : ℂ) ≠ 0 := by
        rw [show 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) by push_cast; ring]
        exact ofReal_ne_zero.2 (by linarith [ht.2])
      rw [cpow_one] at hb
      rw [show -((1 : ℂ) + 1 - 1) = -1 by norm_num, cpow_neg_one]
      field_simp
      linear_combination hb)
  rw [show (1 : ℂ) + 1 - 1 = 1 by norm_num, Gamma_one] at e
  norm_num at e

end

end DSS.Proposition2
