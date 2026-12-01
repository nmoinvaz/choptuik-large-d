import Mathlib

/-!
# Proposition 2 of the math paper: rows 2–5 of proof/FORMAL.md (#1135)

The leading-order problem (c = b = 1) for one harmonic e^{iμθ}, with s = iμω, α = (1+s)/2, β = (2+s)/2 and
κ = (n+1)/2 (paper/math, eq:abk and Proposition 2). This file proves:

1. row 2: for every n, real ω ≠ 0 and odd μ, no Γ argument of C(n, s) is a pole, and C(n, s) ≠ 0 (`Cns_ne_zero`);
2. row 3: the difference and sum equations of the proof give, for y = p − m on 0 < x < 1, the second-order equation
   `Lop n s y = 0` and the formula for p + m, assuming only first derivatives of p and m (`reduction`); with
   y = x w(x²) the operator is 4x³ times Gauss's operator at z = x² (`Lop_gauss`).

Controls, false statements proved false: `Cns_ne_zero_control` (C(2, s) = 0 at s = −1, where α = 0),
`reduction_control` (n − 1 for n − 2 in the y' coefficient fails at p = x/2, m = −x/2, s = −1) and
`Lop_gauss_control` (κ = n/2 fails at w(z) = z).
-/

namespace DSS.Proposition2

open Complex Set Filter Topology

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

end

end DSS.Proposition2
