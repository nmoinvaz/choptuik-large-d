import DSS.NKEval

/-!
# Lemma 1 of proof/A_all.md §2: a real zero of `F` solves the differential equations (proof/FORMAL.md row 63; #1329)

Let `0 ≤ e < 1`, `ω` real and nonzero, `Y ∈ 𝒜`, and `E` a fixed point of `Φ(·; Y, ω)` (`E = Efix`, by `Phi_unique`) with
`Y = A_e(ω)(cZ)` (the first component of `F = 0`), `c = exp(½∫E)`, `W = cY`, `Z = B(ω)W`. For `|u| < ρ` and every real `θ`,
with `y, z, w, c, E` the sums of the series at `(u, θ)` (`evT`), the functions are differentiable in `u`, `y` and `z` also
in `θ`, and

* (a) `2u ∂_u y + y + ω ∂_θ y = cz + e (2u ∂_u (cz) + cz)`          (`(2T+1+ω∂_θ)Y = (1+e(2T+1))(cZ)`),
* (b) `u (2u ∂_u z + 2z + ω ∂_θ z) = 2u ∂_u (cy)`                   (`u(2T+2+ω∂_θ)Z = 2T(cY)`),
* (c) `(1 + 2e₁) E + 2e₁ u ∂_u E = P + e₁ u E (P − E)`, `P = ½(y² + e u z²)`   (`(1+e₁(2T+2))E = P + e₁uE(P−E)`),
* (d) `2u ∂_u c = c u E`                                             (`c = exp(½∫E)`),
* all series are `2π`-periodic in `θ`, i.e. `2π/ω` in the logarithm of `ξ`, and `y(u, θ + π) = −y(u, θ)` for odd `Y`.

At `e = 0` these are the equations of §1 at D = ∞ (`E = Y²/2`). The functions are analytic in `u` for `|u| < ρ`
(`HasDerivAt` on the open disc). **Not proved here:** that `y` is smooth in `θ` (only the first derivative, which the
equations use, is shown; the note's bootstrap with the weights `(1+|μ|)^k` would need that `E` is regular in `θ`, which at
`e > 0` is the contraction of the field equation in each weighted algebra).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem summable_dj (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) :
    Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1)) := by
  have hρ := Fact.out (p := 0 < ρ)
  set ρ' := (‖u‖ + ρ) / 2 with hρ'
  have hρ'0 : 0 < ρ' := by positivity
  have hρ'ρ : ρ' < ρ := by rw [hρ']; linarith
  have huρ' : ‖u‖ ≤ ρ' := by rw [hρ']; linarith
  obtain ⟨K, hK0, hK⟩ := jpow_bound hρ'0 hρ'ρ
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((Alg.summable_coef f).mul_left K)
  simp only [wt_apply, pow_zero, mul_one]
  calc ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1)) ≤ ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) := by
        gcongr
    _ ≤ ‖Alg.coef p f‖ * (K * ρ ^ p.1) := mul_le_mul_of_nonneg_left (hK p.1) (norm_nonneg _)
    _ = K * (‖Alg.coef p f‖ * ρ ^ p.1) := by ring

theorem summable_j (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) :
    Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1) := by
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((summable_dj f hu).mul_left ‖u‖)
  obtain ⟨j, μ⟩ := p
  rcases j with _ | j
  · simp
  · simp only [Nat.add_sub_cancel, pow_succ]
    refine le_of_eq (by ring)

/-- `u · Σ f_p j u^{j−1} e^{iμθ} = Σ f_p j u^j e^{iμθ}`. -/
theorem u_mul_deriv (f : S ρ) (u : ℂ) (θ : ℝ) :
    u * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))) =
      ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) := by
  rw [← tsum_mul_left]
  refine tsum_congr fun p => ?_
  rcases hp : p.1 with _ | j
  · simp
  · simp only [chi, hp, Nat.add_sub_cancel, pow_succ]; ring

theorem tsum_lin (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ : ℂ) :
    ∑' p : Idx, ((a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p =
      a₁ * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p := by
  have h1 : Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p) :=
    Summable.of_norm_bounded (summable_j f hu) fun p => by
      rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast]
  have h0 := summable_chi hu.le θ f
  rw [← tsum_mul_left, ← tsum_mul_left, ← (h1.mul_left a₁).tsum_add (h0.mul_left a₂)]
  refine tsum_congr fun p => ?_
  ring

/-- **The series identity for a coefficient identity without `θ`**: if `(a₁ j + a₂) f_{j,μ} = (b₁ j + b₂) g_{j,μ}` for all
`(j, μ)`, then `a₁ u ∂_u f + a₂ f = b₁ u ∂_u g + b₂ g` at every `(u, θ)` with `|u| < ρ`. -/
theorem gen0 (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ : ℂ)
    (hid : ∀ p : Idx, (a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f = (b₁ * (p.1 : ℂ) + b₂) * Alg.coef p g) :
    ∃ fu gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      a₁ * (u * fu) + a₂ * evT u θ f = b₁ * (u * gu) + b₂ * evT u θ g := by
  refine ⟨_, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ a₁ a₂
  have h2 := tsum_lin g hu θ b₁ b₂
  simp only [evT]
  rw [← h1, ← h2]
  exact tsum_congr fun p => by rw [hid p]

theorem norm_den_ge (a : ℝ) (μ : ℤ) (ω : ℝ) : |(μ : ℝ)| * |ω| ≤ ‖((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ))‖ := by
  have := abs_mu_re_le a μ (ω : ℂ)
  simpa using this

/-- **The series identity with `ω ∂_θ`**: if `((a₁ j + a₂) + iμω) f_{j,μ} = (b₁ j + b₂) g_{j,μ}` for all `(j, μ)` (real
`a₁, a₂, b₁, b₂`, real nonzero `ω`), then `f` is differentiable in `θ` and
`a₁ u ∂_u f + a₂ f + ω ∂_θ f = b₁ u ∂_u g + b₂ g` at every `(u, θ)` with `|u| < ρ`. -/
theorem gen (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ ω : ℝ) (hω : ω ≠ 0)
    (hid : ∀ p : Idx, (((a₁ * (p.1 : ℝ) + a₂ : ℝ) : ℂ) + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f =
      ((b₁ * (p.1 : ℝ) + b₂ : ℝ) : ℂ) * Alg.coef p g) :
    ∃ fu fθ gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun t : ℝ => evT u t f) fθ θ ∧
      HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      (a₁ : ℂ) * (u * fu) + a₂ * evT u θ f + ω * fθ = b₁ * (u * gu) + b₂ * evT u θ g := by
  have hωpos : 0 < |ω| := abs_pos.2 hω
  -- summability of `|μ| |f_p| |u|^j`
  have hμ : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1) := by
    have hg1 := summable_j g hu
    have hg0 : Summable fun p : Idx => ‖Alg.coef p g‖ * ‖u‖ ^ p.1 :=
      Summable.of_nonneg_of_le (fun p => by positivity) (fun p => by
        have := norm_chi_le hu.le θ p
        rw [norm_chi] at this
        exact mul_le_mul_of_nonneg_left this (norm_nonneg _)) (Alg.summable_coef g)
    refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_)
      (((hg1.mul_left (|b₁| / |ω|)).add (hg0.mul_left (|b₂| / |ω|))))
    have h1 := norm_den_ge (a₁ * (p.1 : ℝ) + a₂) p.2 ω
    have h2 := congrArg norm (hid p)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs] at h2
    have h3 : |(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖ ≤ |b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖ := by
      rw [← h2]; exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
    have h4 : |b₁ * (p.1 : ℝ) + b₂| ≤ |b₁| * (p.1 : ℝ) + |b₂| := by
      calc _ ≤ |b₁ * (p.1 : ℝ)| + |b₂| := abs_add_le _ _
        _ = _ := by rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have hu0 : 0 ≤ ‖u‖ ^ p.1 := by positivity
    calc ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1)
        = (|(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖) * ‖u‖ ^ p.1 / |ω| := by field_simp
      _ ≤ (|b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ ≤ ((|b₁| * (p.1 : ℝ) + |b₂|) * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ = |b₁| / |ω| * (‖Alg.coef p g‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1)) + |b₂| / |ω| * (‖Alg.coef p g‖ * ‖u‖ ^ p.1) := by
          field_simp
  refine ⟨_, _, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_θ f hu.le θ hμ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ (a₁ : ℂ) (a₂ : ℂ)
  have h2 := tsum_lin g hu θ (b₁ : ℂ) (b₂ : ℂ)
  have hS2 : Summable fun p : Idx => Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
      Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) :=
    Summable.of_norm_bounded hμ fun p => by
      simp only [norm_mul, norm_pow, norm_exp_I, Complex.norm_I, Complex.norm_intCast, one_mul, mul_one]
      exact le_of_eq (by ring)
  have h3 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      (a₁ : ℂ) * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p +
        ω * ∑' p : Idx, Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
          Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) := by
    have e1 : ∀ p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
        (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p +
          (ω : ℂ) * (Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))))) := by
      intro p; simp only [chi]; ring
    rw [tsum_congr e1, Summable.tsum_add, tsum_mul_left, h1]
    · have : Summable fun p : Idx => (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p := by
        have := ((Summable.of_norm_bounded (summable_j f hu) fun p => by
          rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast] :
            Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p)).mul_left (a₁ : ℂ)).add
          ((summable_chi hu.le θ f).mul_left (a₂ : ℂ))
        exact this.congr fun p => by ring
      exact this
    · exact hS2.mul_left _
  simp only [evT]
  have h4 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      ∑' p : Idx, (((b₁ : ℂ) * (p.1 : ℂ) + b₂) * Alg.coef p g) * chi u θ p :=
    tsum_congr fun p => by
      have := hid p
      push_cast at this
      rw [this]
  rw [← h3, h4]
  exact h2


theorem tsum_shift (F : Idx → ℂ) (h0 : ∀ μ : ℤ, F (0, μ) = 0) :
    ∑' p : Idx, F (p.1 + 1, p.2) = ∑' p : Idx, F p := by
  refine Function.Injective.tsum_eq (g := fun p : Idx => (p.1 + 1, p.2)) ?_ ?_
  · intro p q h
    simp only [Prod.mk.injEq] at h
    exact Prod.ext (by omega) h.2
  · intro p hp
    obtain ⟨j, μ⟩ := p
    rcases j with _ | j
    · exact absurd (h0 μ) hp
    · exact ⟨(j, μ), rfl⟩

/-- `d/du` of the series of `∫₀^u E` is the series of `E`. -/
theorem hasDerivAt_ev_integ (E : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) :
    HasDerivAt (fun v : ℂ => evT v θ (integ ρ 0 E)) (evT u θ E) u := by
  have h := hasDerivAt_ev_u (integ ρ 0 E) hu θ
  convert h using 1
  have key := tsum_shift (fun p : Idx => Alg.coef p (integ ρ 0 E) *
    ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) (fun μ => by simp)
  rw [← key, evT]
  refine tsum_congr fun p => ?_
  obtain ⟨j, μ⟩ := p
  simp only [Nat.add_sub_cancel]
  rw [coef_integ]
  simp only [chi]
  have hj : ((j : ℂ) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero j
  push_cast
  field_simp

theorem evT_half_period {u : ℂ} (θ : ℝ) {f : S ρ} (hf : sigma ρ f = -f) : evT u (θ + Real.pi) f = -evT u θ f := by
  unfold evT
  rw [← tsum_neg]
  refine tsum_congr fun p => ?_
  have h1 := congrArg (Alg.coef p) hf
  rw [coef_sigma, map_neg] at h1
  have h2 : chi u (θ + Real.pi) p = chi u θ p * (-1 : ℂ) ^ p.2 := by
    unfold chi
    push_cast
    rw [mul_add, show Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (p.2 : ℂ) * (Real.pi : ℂ) =
      Complex.I * (p.2 : ℂ) * (θ : ℂ) + (p.2 : ℂ) * ((Real.pi : ℂ) * Complex.I) by ring, Complex.exp_add,
      Complex.exp_int_mul, Complex.exp_pi_mul_I]
    ring
  rw [h2]
  calc Alg.coef p f * (chi u θ p * (-1 : ℂ) ^ p.2) = chi u θ p * ((-1 : ℂ) ^ p.2 * Alg.coef p f) := by ring
    _ = -(Alg.coef p f * chi u θ p) := by rw [h1]; ring

theorem evT_period {u : ℂ} (θ : ℝ) (f : S ρ) : evT u (θ + 2 * Real.pi) f = evT u θ f := by
  unfold evT
  refine tsum_congr fun p => ?_
  unfold chi
  push_cast
  rw [mul_add, Complex.exp_add]
  have : Complex.exp (Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ))) = 1 := by
    rw [show Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ)) = (p.2 : ℂ) * (2 * Real.pi * Complex.I) by ring]
    exact Complex.exp_int_mul_two_pi_mul_I p.2
  rw [this]; ring


theorem den_ne {a : ℝ} (ha : 0 < a) (μ : ℤ) {ω : ℝ} (hω : ω ≠ 0) :
    ((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ)) ≠ 0 := fun h =>
  ha.ne' ((den_eq_zero_iff a ha.le μ (ω : ℂ) (by simpa using hω)).1 h).1

theorem evT_add' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : evT u θ (f + g) = evT u θ f + evT u θ g :=
  (evCLM hu θ).map_add f g

theorem evT_sub' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : evT u θ (f - g) = evT u θ f - evT u θ g :=
  (evCLM hu θ).map_sub f g

theorem evT_smul' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : ℂ) (f : S ρ) : evT u θ (a • f) = a * evT u θ f :=
  (evCLM hu θ).map_smul a f

/-- The conclusion of Lemma 1: see the file's docstring. The equation (b) is `u(2T+2+ω∂_θ)Z = 2T(cY)` written for
`ζ = uZ`, as `(2T + ω∂_θ)ζ = 2T(cY)` (they are the same operator identity, `u(2T+2) = 2T u`). -/
def Lemma1 (e ω : ℝ) (Y E : S ρ) (u : ℂ) (θ : ℝ) : Prop :=
    -- (a)
    (∃ yu yθ gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ Y) yu u ∧ HasDerivAt (fun t : ℝ => evT u t Y) yθ θ ∧
        HasDerivAt (fun v : ℂ => evT v θ (Gof ρ (ω : ℂ) Y E)) gu u ∧
        evT u θ (Gof ρ (ω : ℂ) Y E) = evT u θ (cOf ρ E) * evT u θ (Zof ρ (ω : ℂ) Y E) ∧
        2 * (u * yu) + evT u θ Y + ω * yθ =
          evT u θ (Gof ρ (ω : ℂ) Y E) + e * (2 * (u * gu) + evT u θ (Gof ρ (ω : ℂ) Y E))) ∧
    -- (b)
    (∃ ζu ζθ wu : ℂ, HasDerivAt (fun v : ℂ => evT v θ (uEl ρ * Zof ρ (ω : ℂ) Y E)) ζu u ∧
        HasDerivAt (fun t : ℝ => evT u t (uEl ρ * Zof ρ (ω : ℂ) Y E)) ζθ θ ∧
        HasDerivAt (fun v : ℂ => evT v θ (Wof ρ Y E)) wu u ∧
        evT u θ (uEl ρ * Zof ρ (ω : ℂ) Y E) = u * evT u θ (Zof ρ (ω : ℂ) Y E) ∧
        evT u θ (Wof ρ Y E) = evT u θ (cOf ρ E) * evT u θ Y ∧
        2 * (u * ζu) + ω * ζθ = 2 * (u * wu)) ∧
    -- (c)
    (∃ Eu : ℂ, HasDerivAt (fun v : ℂ => evT v θ E) Eu u ∧
        (1 + 2 * (e1 e : ℂ)) * evT u θ E + 2 * (e1 e : ℂ) * (u * Eu) =
          (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) +
          (e1 e : ℂ) * (u * (evT u θ E * ((1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) *
            evT u θ (Zof ρ (ω : ℂ) Y E)))) - evT u θ E)))) ∧
    -- (d)
    (∃ cu : ℂ, HasDerivAt (fun v : ℂ => evT v θ (cOf ρ E)) cu u ∧ 2 * (u * cu) = evT u θ (cOf ρ E) * (u * evT u θ E)) ∧
    -- periodic in θ
    (∀ f : S ρ, evT u (θ + 2 * Real.pi) f = evT u θ f)

/-- **Lemma 1** (proof/A_all.md §2, with the equations of §6): see the file's docstring. The equation (b) is
`u(2T+2+ω∂_θ)Z = 2T(cY)` written for `ζ = uZ`, as `(2T + ω∂_θ)ζ = 2T(cY)` (they are the same operator identity,
`u(2T+2) = 2T u`). -/
theorem lemma1 {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E)) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : Lemma1 e ω Y E u θ := by
  unfold Lemma1
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hue : ‖u‖ ≤ ρ := hu.le
  refine ⟨?_, ?_, ?_, ?_, fun f => evT_period θ f⟩
  · -- (a)
    obtain ⟨yu, yθ, gu, h1, h2, h3, h4⟩ := gen Y (Gof ρ (ω : ℂ) Y E) hu θ 2 1 (2 * e) (1 + e) ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hY
      rw [coef_Aop ρ 0 e (ω : ℂ) hωre] at h
      have hpos : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
      have hd := den_ne hpos μ hω
      push_cast at hd ⊢
      rw [h]
      field_simp
      ring)
    refine ⟨yu, yθ, gu, h1, h2, h3, ?_, ?_⟩
    · unfold Gof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (b)
    obtain ⟨zu, zθ, wu, h1, h2, h3, h4⟩ := gen (uEl ρ * Zof ρ (ω : ℂ) Y E) (Wof ρ Y E) hu θ 2 0 2 0 ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      rw [uEl_mul]
      rcases j with _ | j
      · simp [coef_uMul_zero]
      · rw [coef_uMul_succ]
        unfold Zof
        rw [coef_Bop ρ 0 (ω : ℂ) hωre]
        have hpos : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
        have hd := den_ne hpos μ hω
        push_cast at hd ⊢
        field_simp
        ring)
    refine ⟨zu, zθ, wu, h1, h2, h3, ?_, ?_, ?_⟩
    · rw [evT_mul hue θ, evT_U]
    · unfold Wof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (c)
    set Q := Pof ρ e (ω : ℂ) Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e (ω : ℂ) Y E - E))) with hQ
    have hEQ : E = Hop ρ 0 e Q := hE
    obtain ⟨Eu, Qu, h1, h3, h4⟩ := gen0 E Q hu θ (2 * (e1 e : ℂ)) (1 + 2 * (e1 e : ℂ)) 0 1 (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hEQ
      rw [coef_Hop ρ 0 e he] at h
      have h0 : (0 : ℝ) ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
      have hpos : (1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2)) ≠ 0 := by
        have : (1 + e1 e * (2 * (j : ℝ) + 2) : ℝ) ≠ 0 := by positivity
        exact_mod_cast this
      simp only
      have hD : (2 * (e1 e : ℂ) * (j : ℂ) + (1 + 2 * (e1 e : ℂ))) = 1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2) := by ring
      rw [h, hD, zero_mul, zero_add, one_mul, ← mul_assoc, mul_one_div_cancel hpos, one_mul])
    refine ⟨Eu, h1, ?_⟩
    have hv : evT u θ Q = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) *
        evT u θ (Zof ρ (ω : ℂ) Y E)))) + (e1 e : ℂ) * (u * (evT u θ E * ((1 / 2 : ℂ) * (evT u θ Y * evT u θ Y +
        e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) - evT u θ E))) := by
      have hP : evT u θ (Pof ρ e (ω : ℂ) Y E) = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u *
          (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) := by
        unfold Pof
        rw [evT_smul' hue, evT_add' hue, evT_smul' hue, evT_mul hue, evT_mul hue, evT_mul hue, evT_U]
      rw [hQ, evT_add' hue, evT_smul' hue, evT_mul hue, evT_U, evT_mul hue, evT_sub' hue, hP]
    rw [← hv]
    linear_combination h4
  · -- (d)
    have hI := hasDerivAt_ev_integ E hu θ
    have hexp := (hI.const_mul (1 / 2 : ℂ)).cexp
    have hn : ∀ᶠ v in 𝓝 u, ‖v‖ < ρ := (isOpen_lt continuous_norm continuous_const).mem_nhds hu
    have heq : (fun v : ℂ => evT v θ (cOf ρ E)) =ᶠ[𝓝 u] fun v : ℂ => Complex.exp ((1 / 2 : ℂ) * evT v θ (integ ρ 0 E)) := by
      filter_upwards [hn] with v hv
      unfold cOf
      rw [evT_exp hv.le, evT_smul' hv.le]
    refine ⟨_, hexp.congr_of_eventuallyEq heq, ?_⟩
    have hc : evT u θ (cOf ρ E) = Complex.exp ((1 / 2 : ℂ) * evT u θ (integ ρ 0 E)) := by
      unfold cOf; rw [evT_exp hue, evT_smul' hue]
    rw [hc]; ring


/-- **A real zero of `F` gives the hypotheses of Lemma 1**: if `E = Φ(E)` has a solution and the first component of
`F(Y, ω)` vanishes, then `E = Efix` and `Y = A_e(ω)(cZ)`. -/
theorem lemma1_of_zero {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E) (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) :
    Lemma1 e ω Y (Efix ρ e (ω : ℂ) Y) u θ :=
  lemma1 he hω (Efix_spec ρ e (ω : ℂ) Y (existsUnique_of_exists e (ω : ℂ) Y hex)) (sub_eq_zero.1 hz) hu θ

end DSS.NKAlgebra
