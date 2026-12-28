import DSS.HorizonResonant

/-!
# The antiperiodic solution of the forced equation (#1329; proof/FORMAL.md row 115)

In every echoing solution `φ` changes sign after half an echo. With `h = T/2`: `g(s + h) = g(s)` and `p(s + h) = −p(s)`
(`m` likewise). This file treats the forced equation

    m' = (1 − g − n/2) m − (n/2) p                                            (F)

under that symmetry, for EVERY real `n`, the resonant `n/2 − 1 + ḡ = 0` included.

With `a = 1 − g − n/2`, `E = exp (∫₀ˢ a)` (`Ea`, `E(0) = 1`), `f = −(n/2) p` and `J(s) = ∫₀ˢ f/E` (`Jint`):

* `Ea_shift`: `E(s + h) = E(s) E(h)`; the factor `λ = E(h) = exp ((1 − n/2 − ḡ) h)` is positive.
* `mA` is the explicit solution `E (c + J)` with `c = −λ J(h)/(1 + λ)`, so `mA 0 = −E_h J_h/(1 + E_h)`. The denominator is at least 1.
  `mA_anti`: `mA (s + h) = −mA s`. `mA_hasDerivAt`: it solves (F). `anti_unique`: it is the only such solution.
* `antiperiodic_solution` (item 1): exactly one antiperiodic solution, with `|m| ≤ |n| P h exp (2 Ag h)` where `P ≥ sup |p|`,
  `Ag ≥ sup |1 − g − n/2|`. The bound does not contain `ε`, so it does not grow as `ε → 0`.
* `anti_is_periodic_unique`: for `n/2 − 1 + ḡ ≠ 0` it is the `2h`-periodic solution of `HorizonExponent.periodic_unique`.
* `anti_forces_p`: the converse, for `n ≠ 0`: an antiperiodic solution exists only if `p` is antiperiodic.
* Item 2, `res_E_period_h` (`E` is `h`-periodic at `n/2 − 1 + ḡ = 0`), `res_int_zero` (`∫₀^{2h} p/E = 0`),
  `res_flip_periodic` (`resonant_periodic_iff` then gives a periodic solution), `res_flip_bounded` (every solution is bounded, so no
  logarithm: contrast `resonant_unbounded`, which needs `∫₀ᵀ p/E ≠ 0`).

Assumed, not proved: `n` real (the bound uses `|n|`); `g` continuous, `h`-periodic; `p` continuous with `p (s + h) = −p s`;
`Ag`, `P` bounds of `|1 − g − n/2|` and `|p|` on the whole line. The control "a `p` that is not antiperiodic has no antiperiodic
solution" is `anti_forces_p` and `review/check_leanhorizon3.py`.
-/

namespace DSS.HorizonFlip

open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonResonant

noncomputable section

/-- `∫₀ˢ (1 − g − n/2)`. -/
def Aint (n : ℝ) (g : ℝ → ℝ) (s : ℝ) : ℝ := ∫ t in (0 : ℝ)..s, (1 - g t - n / 2)

/-- `E(s) = exp (∫₀ˢ (1 − g − n/2))`, the free solution with `E(0) = 1`. -/
def Ea (n : ℝ) (g : ℝ → ℝ) (s : ℝ) : ℝ := Real.exp (Aint n g s)

/-- `J(s) = ∫₀ˢ (−(n/2) p)/E`. -/
def Jint (n : ℝ) (g p : ℝ → ℝ) (s : ℝ) : ℝ := ∫ t in (0 : ℝ)..s, -(n / 2) * p t / Ea n g t

/-- The antiperiodic solution `E (c + J)`, `c = −E_h J_h/(1 + E_h)`. -/
def mA (h n : ℝ) (g p : ℝ → ℝ) (s : ℝ) : ℝ :=
  Ea n g s * (-(Ea n g h * Jint n g p h) / (1 + Ea n g h) + Jint n g p s)

theorem Ea_pos (n : ℝ) (g : ℝ → ℝ) (s : ℝ) : 0 < Ea n g s := Real.exp_pos _

theorem Aint_hasDerivAt {n : ℝ} {g : ℝ → ℝ} (hg : Continuous g) (s : ℝ) :
    HasDerivAt (Aint n g) (1 - g s - n / 2) s :=
  ((by fun_prop : Continuous fun t => 1 - g t - n / 2).integral_hasStrictDerivAt 0 s).hasDerivAt

theorem Ea_hasDerivAt {n : ℝ} {g : ℝ → ℝ} (hg : Continuous g) (s : ℝ) :
    HasDerivAt (Ea n g) ((1 - g s - n / 2) * Ea n g s) s := by
  have := (Aint_hasDerivAt (n := n) hg s).exp
  unfold Ea
  convert this using 1
  ring

theorem Ea_continuous {n : ℝ} {g : ℝ → ℝ} (hg : Continuous g) : Continuous (Ea n g) :=
  continuous_iff_continuousAt.2 fun s => (Ea_hasDerivAt hg s).continuousAt

theorem Ea_zero (n : ℝ) (g : ℝ → ℝ) : Ea n g 0 = 1 := by simp [Ea, Aint]

/-- `E(s + h) = E(s) E(h)` when `g` is `h`-periodic. -/
theorem Ea_shift {h n : ℝ} {g : ℝ → ℝ} (hg : Continuous g) (hgp : Function.Periodic g h) (s : ℝ) :
    Ea n g (s + h) = Ea n g s * Ea n g h := by
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hap : Function.Periodic (fun t => 1 - g t - n / 2) h := fun t => by simp only [hgp t]
  have h1 : Aint n g (s + h) = Aint n g s + Aint n g h := by
    unfold Aint
    have h2 : ∫ t in s..s + h, (1 - g t - n / 2) = ∫ t in (0 : ℝ)..h, (1 - g t - n / 2) := by
      have := hap.intervalIntegral_add_eq s 0
      simpa using this
    rw [← h2, intervalIntegral.integral_add_adjacent_intervals (hac.intervalIntegrable _ _) (hac.intervalIntegrable _ _)]
  simp only [Ea, h1, Real.exp_add]

theorem Jint_hasDerivAt {n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g) (hpc : Continuous p) (s : ℝ) :
    HasDerivAt (Jint n g p) (-(n / 2) * p s / Ea n g s) s := by
  have hc : Continuous fun t => -(n / 2) * p t / Ea n g t :=
    (continuous_const.mul hpc).div (Ea_continuous hg) (fun t => (Ea_pos n g t).ne')
  exact (hc.integral_hasStrictDerivAt 0 s).hasDerivAt

theorem Jint_continuous {n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g) (hpc : Continuous p) :
    Continuous (Jint n g p) :=
  continuous_iff_continuousAt.2 fun s => (Jint_hasDerivAt (n := n) hg hpc s).continuousAt

/-- `J(s + h) = J(h) − J(s)/E(h)`, for `g` periodic and `p` antiperiodic. -/
theorem Jint_shift {h n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g) (hgp : Function.Periodic g h) (hpc : Continuous p)
    (hpa : ∀ s, p (s + h) = -p s) (s : ℝ) :
    Jint n g p (s + h) = Jint n g p h - Jint n g p s / Ea n g h := by
  have hc : Continuous fun t => -(n / 2) * p t / Ea n g t :=
    (continuous_const.mul hpc).div (Ea_continuous hg) (fun t => (Ea_pos n g t).ne')
  have h1 : Jint n g p (s + h) = Jint n g p h + ∫ t in h..s + h, -(n / 2) * p t / Ea n g t := by
    unfold Jint
    rw [add_comm s h, intervalIntegral.integral_add_adjacent_intervals (hc.intervalIntegrable _ _)
      (hc.intervalIntegrable _ _)]
  have h2 : ∫ t in h..s + h, -(n / 2) * p t / Ea n g t = -(Jint n g p s / Ea n g h) := by
    have := intervalIntegral.integral_comp_add_right (fun t => -(n / 2) * p t / Ea n g t) (a := 0) (b := s) h
    rw [zero_add] at this
    rw [← this]
    unfold Jint
    rw [← intervalIntegral.integral_div, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr (fun t _ => ?_)
    simp only [hpa t, Ea_shift hg hgp t]
    have := (Ea_pos n g t).ne'
    have := (Ea_pos n g h).ne'
    field_simp
  rw [h1, h2]; ring

theorem mA_hasDerivAt {h n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g) (hpc : Continuous p) (s : ℝ) :
    HasDerivAt (mA h n g p) ((1 - g s - n / 2) * mA h n g p s - n / 2 * p s) s := by
  have := (Ea_hasDerivAt (n := n) hg s).mul
    (((hasDerivAt_const s (-(Ea n g h * Jint n g p h) / (1 + Ea n g h))).add (Jint_hasDerivAt (n := n) hg hpc s)))
  refine HasDerivAt.congr_deriv this ?_
  have := (Ea_pos n g s).ne'
  simp only [mA, Pi.add_apply]
  field_simp
  ring

theorem mA_zero (h n : ℝ) (g p : ℝ → ℝ) :
    mA h n g p 0 = -(Ea n g h * Jint n g p h) / (1 + Ea n g h) := by
  simp [mA, Ea_zero, Jint]

/-- `mA (s + h) = −mA s`. -/
theorem mA_anti {h n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g) (hgp : Function.Periodic g h) (hpc : Continuous p)
    (hpa : ∀ s, p (s + h) = -p s) (s : ℝ) : mA h n g p (s + h) = -mA h n g p s := by
  have hE := Ea_pos n g h
  have h1 : 1 + Ea n g h ≠ 0 := by positivity
  simp only [mA, Ea_shift hg hgp s, Jint_shift hg hgp hpc hpa s]
  field_simp
  ring

/-- Uniqueness: two antiperiodic solutions of (F) are equal (for every `n`). -/
theorem anti_unique {h n : ℝ} {g p : ℝ → ℝ} (hg : Continuous g)
    {m m' : ℝ → ℝ} (hma : ∀ s, m (s + h) = -m s) (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s)
    (hma' : ∀ s, m' (s + h) = -m' s) (hm' : ∀ s, HasDerivAt m' ((1 - g s - n / 2) * m' s - n / 2 * p s) s) :
    m = m' := by
  have hd : ∀ s, HasDerivAt (fun s => m s - m' s) ((1 - g s - n / 2) * (m s - m' s)) s := by
    intro s
    have := (hm s).sub (hm' s)
    convert this using 1; ring
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hs := ode_full (a := fun t => 1 - g t - n / 2) hac hd
  have h1 : m h - m' h = (m 0 - m' 0) * Ea n g h := by simpa [Ea, Aint] using hs h
  have h2 : m h - m' h = -(m 0 - m' 0) := by
    have a1 := hma 0; have a2 := hma' 0
    simp only [zero_add] at a1 a2
    rw [a1, a2]; ring
  have hE := Ea_pos n g h
  have h3 : (m 0 - m' 0) * (Ea n g h + 1) = 0 := by linarith
  have h4 : m 0 - m' 0 = 0 := (mul_eq_zero.1 h3).resolve_right (by positivity)
  funext s
  have := hs s
  simp only [h4, zero_mul] at this
  linarith

theorem Aint_abs_le {n Ag : ℝ} {g : ℝ → ℝ} (hAg : ∀ s, |1 - g s - n / 2| ≤ Ag) {s : ℝ} (hs : 0 ≤ s) :
    |Aint n g s| ≤ Ag * s := by
  have := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := s) (f := fun t => 1 - g t - n / 2)
    (C := Ag) (fun t _ => by simpa using hAg t)
  simpa [Aint, abs_of_nonneg hs] using this

/-- On `[0, h]`: `|J| ≤ (|n|/2) P h exp (Ag h)`. -/
theorem Jint_abs_le {h n Ag P : ℝ} {g p : ℝ → ℝ} (hAg : ∀ s, |1 - g s - n / 2| ≤ Ag) (hP : ∀ s, |p s| ≤ P)
    {s : ℝ} (hs : 0 ≤ s) (hsh : s ≤ h) : |Jint n g p s| ≤ |n| / 2 * P * h * Real.exp (Ag * h) := by
  have hP0 : 0 ≤ P := (abs_nonneg _).trans (hP 0)
  have hAg0 : 0 ≤ Ag := (abs_nonneg _).trans (hAg 0)
  have hb : ∀ t ∈ Set.uIoc (0 : ℝ) s, ‖-(n / 2) * p t / Ea n g t‖ ≤ |n| / 2 * P * Real.exp (Ag * h) := by
    intro t ht
    rw [Set.uIoc_of_le hs] at ht
    obtain ⟨ht0, hth⟩ := ht
    have hA := abs_le.1 (Aint_abs_le (n := n) (g := g) hAg ht0.le)
    have hexp : 1 / Ea n g t ≤ Real.exp (Ag * h) := by
      unfold Ea
      rw [one_div, ← Real.exp_neg]
      exact Real.exp_le_exp.2 (by nlinarith [mul_le_mul_of_nonneg_left (hth.trans hsh) hAg0])
    rw [Real.norm_eq_abs, abs_div, abs_mul, abs_of_pos (Ea_pos n g t)]
    have hE := Ea_pos n g t
    have e1 : |-(n / 2)| * |p t| / Ea n g t = |n| / 2 * |p t| * (1 / Ea n g t) := by
      rw [abs_neg, abs_div, abs_two]; field_simp
    rw [e1]
    have := mul_le_mul (mul_le_mul_of_nonneg_left (hP t) (by positivity : (0:ℝ) ≤ |n| / 2)) hexp
      (by positivity) (by positivity)
    exact this
  have := intervalIntegral.norm_integral_le_of_norm_le_const hb
  have h2 : |n| / 2 * P * Real.exp (Ag * h) * |s - 0| ≤ |n| / 2 * P * Real.exp (Ag * h) * h := by
    rw [sub_zero, abs_of_nonneg hs]
    exact mul_le_mul_of_nonneg_left hsh (by positivity)
  unfold Jint
  rw [← Real.norm_eq_abs]
  calc ‖∫ t in (0 : ℝ)..s, -(n / 2) * p t / Ea n g t‖ ≤ _ := this
    _ ≤ _ := h2
    _ = |n| / 2 * P * h * Real.exp (Ag * h) := by ring

/-- The bound of item 1: `|mA| ≤ |n| P h exp (2 Ag h)` on the whole line. It has no `ε` in it. -/
theorem mA_bound {h n Ag P : ℝ} {g p : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g) (hgp : Function.Periodic g h)
    (hpc : Continuous p) (hpa : ∀ s, p (s + h) = -p s) (hAg : ∀ s, |1 - g s - n / 2| ≤ Ag)
    (hP : ∀ s, |p s| ≤ P) (s : ℝ) : |mA h n g p s| ≤ |n| * P * h * Real.exp (2 * Ag * h) := by
  have hP0 : 0 ≤ P := (abs_nonneg _).trans (hP 0)
  have hAg0 : 0 ≤ Ag := (abs_nonneg _).trans (hAg 0)
  have hper : Function.Periodic (fun s => |mA h n g p s|) h := fun s => by
    simp only [mA_anti hg hgp hpc hpa s, abs_neg]
  obtain ⟨y, hy, hys⟩ := hper.exists_mem_Ico₀ hh s
  rw [hys]
  obtain ⟨hy0, hyh⟩ := hy
  have hEh := Ea_pos n g h
  have hJh := Jint_abs_le (h := h) (n := n) (g := g) (p := p) hAg hP hh.le le_rfl
  have hJy := Jint_abs_le (h := h) (n := n) (g := g) (p := p) hAg hP hy0 hyh.le
  have hcb : |-(Ea n g h * Jint n g p h) / (1 + Ea n g h)| ≤ |Jint n g p h| := by
    rw [abs_div, abs_neg, abs_mul, abs_of_pos hEh, abs_of_pos (by positivity : 0 < 1 + Ea n g h),
      div_le_iff₀ (by positivity)]
    nlinarith [abs_nonneg (Jint n g p h)]
  have hEy : Ea n g y ≤ Real.exp (Ag * h) := by
    have := (abs_le.1 (Aint_abs_le (n := n) (g := g) hAg hy0)).2
    unfold Ea
    exact Real.exp_le_exp.2 (by nlinarith [mul_le_mul_of_nonneg_left hyh.le hAg0])
  unfold mA
  rw [abs_mul, abs_of_pos (Ea_pos n g y)]
  have hsum : |-(Ea n g h * Jint n g p h) / (1 + Ea n g h) + Jint n g p y| ≤ |n| * P * h * Real.exp (Ag * h) := by
    refine (abs_add_le _ _).trans ?_
    have := add_le_add (hcb.trans hJh) hJy
    have e : |n| / 2 * P * h * Real.exp (Ag * h) + |n| / 2 * P * h * Real.exp (Ag * h) =
        |n| * P * h * Real.exp (Ag * h) := by ring
    linarith
  have hnn : 0 ≤ |n| * P * h * Real.exp (Ag * h) := by positivity
  calc Ea n g y * |_| ≤ Real.exp (Ag * h) * (|n| * P * h * Real.exp (Ag * h)) :=
        mul_le_mul hEy hsum (abs_nonneg _) (Real.exp_pos _).le
    _ = |n| * P * h * Real.exp (2 * Ag * h) := by
        rw [show 2 * Ag * h = Ag * h + Ag * h by ring, Real.exp_add]; ring

/-- Item 1. For EVERY real `n` (the resonant `n/2 − 1 + ḡ = 0` included) the forced equation has exactly one antiperiodic
solution. It is `mA`, `m(0) = −E_h J_h/(1 + E_h)`, and `|m| ≤ |n| P h exp (2 Ag h)` on the whole line. -/
theorem antiperiodic_solution {h n Ag P : ℝ} {g p : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g)
    (hgp : Function.Periodic g h) (hpc : Continuous p) (hpa : ∀ s, p (s + h) = -p s)
    (hAg : ∀ s, |1 - g s - n / 2| ≤ Ag) (hP : ∀ s, |p s| ≤ P) :
    ∃ m : ℝ → ℝ, ((∀ s, m (s + h) = -m s) ∧ (∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) ∧
      m 0 = -(Ea n g h * Jint n g p h) / (1 + Ea n g h) ∧ ∀ s, |m s| ≤ |n| * P * h * Real.exp (2 * Ag * h)) ∧
      ∀ m' : ℝ → ℝ, (∀ s, m' (s + h) = -m' s) →
        (∀ s, HasDerivAt m' ((1 - g s - n / 2) * m' s - n / 2 * p s) s) → m' = m :=
  ⟨mA h n g p, ⟨mA_anti hg hgp hpc hpa, mA_hasDerivAt hg hpc, mA_zero h n g p, mA_bound hh hg hgp hpc hpa hAg hP⟩,
    fun _ hma' hm' => anti_unique hg hma' hm' (mA_anti hg hgp hpc hpa) (mA_hasDerivAt hg hpc)⟩

/-- For `n/2 − 1 + ḡ ≠ 0` the antiperiodic solution is the `2h`-periodic solution of `HorizonExponent.periodic_unique`. -/
theorem anti_is_periodic_unique {h n : ℝ} {g p : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g)
    (hgp : Function.Periodic g h) (hpc : Continuous p) (hpa : ∀ s, p (s + h) = -p s)
    (hlam : n / 2 - 1 + mean (2 * h) g ≠ 0) {m : ℝ → ℝ} (hma : ∀ s, m (s + h) = -m s)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) :
    Function.Periodic m (2 * h) ∧ ∀ m' : ℝ → ℝ, Function.Periodic m' (2 * h) →
      (∀ s, HasDerivAt m' ((1 - g s - n / 2) * m' s - n / 2 * p s) s) → m' = m := by
  have hper : Function.Periodic m (2 * h) := fun s => by
    have := hma (s + h)
    rw [hma s] at this
    rw [show s + 2 * h = s + h + h by ring, this]; ring
  have hg2 : Function.Periodic g (2 * h) := fun s => by
    rw [show s + 2 * h = s + h + h by ring, hgp, hgp]
  refine ⟨hper, fun m' hm'p hm' => ?_⟩
  have hp2 : Function.Periodic p (2 * h) := fun s => by
    rw [show s + 2 * h = s + h + h by ring, hpa, hpa]; ring
  obtain ⟨u, -, hu⟩ := periodic_unique (by positivity : 0 < 2 * h) hg hg2 hpc hp2 hlam
  rw [hu m' ⟨hm'p, hm'⟩, hu m ⟨hper, hm⟩]

/-- The converse, for `n ≠ 0`: if (F) has an antiperiodic solution (for an `h`-periodic `g`), then `p` is antiperiodic. -/
theorem anti_forces_p {h n : ℝ} {g p m : ℝ → ℝ} (hgp : Function.Periodic g h) (hn : n ≠ 0)
    (hma : ∀ s, m (s + h) = -m s) (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) (s : ℝ) :
    p (s + h) = -p s := by
  have h1 : HasDerivAt (fun s => m (s + h)) ((1 - g (s + h) - n / 2) * m (s + h) - n / 2 * p (s + h)) s :=
    (hm (s + h)).comp_add_const s h
  have h2 : HasDerivAt (fun s => m (s + h)) (-((1 - g s - n / 2) * m s - n / 2 * p s)) s := by
    have := (hm s).neg
    have e : (fun s => m (s + h)) = fun s => -m s := funext hma
    rw [e]; exact this
  have h3 := h1.unique h2
  rw [hgp s, hma s] at h3
  have h4 : n / 2 * (p (s + h) + p s) = 0 := by linarith
  have h5 := (mul_eq_zero.1 h4).resolve_left (by intro h0; apply hn; linarith)
  linarith

/-! ### Item 2: the resonance under the symmetry -/

/-- At `n/2 − 1 + ḡ = 0` (mean over `h`) the free solution is `h`-periodic. -/
theorem res_E_period_h {h n : ℝ} {g : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g) (hgp : Function.Periodic g h)
    (hres : n / 2 - 1 + mean h g = 0) : Function.Periodic (Ea n g) h := by
  intro s
  rw [Ea_shift hg hgp s]
  have : Aint n g h = 0 := by
    have := expA_period (n := n) hh hg
    simp only [Aint]
    rw [this]
    have h0 : 1 - n / 2 - mean h g = 0 := by linarith
    rw [h0, zero_mul]
  simp [Ea, this]

/-- `∫₀^{2h} p/E = 0` when `E` is `h`-periodic and `p` antiperiodic. -/
theorem res_int_zero {h : ℝ} {p E : ℝ → ℝ} (hpc : Continuous p) (hEc : Continuous E) (hEpos : ∀ s, 0 < E s)
    (hEp : Function.Periodic E h) (hpa : ∀ s, p (s + h) = -p s) :
    ∫ t in (0 : ℝ)..2 * h, p t / E t = 0 := by
  have hc : Continuous fun t => p t / E t := hpc.div hEc (fun t => (hEpos t).ne')
  have h1 := intervalIntegral.integral_add_adjacent_intervals (hc.intervalIntegrable (μ := volume) 0 h)
    (hc.intervalIntegrable (μ := volume) h (2 * h))
  have h2 : ∫ t in h..2 * h, p t / E t = -∫ t in (0 : ℝ)..h, p t / E t := by
    have := intervalIntegral.integral_comp_add_right (fun t => p t / E t) (a := 0) (b := h) h
    rw [zero_add, show h + h = 2 * h by ring] at this
    rw [← this, ← intervalIntegral.integral_neg]
    refine intervalIntegral.integral_congr (fun t _ => ?_)
    simp only [hpa t, hEp t, neg_div]
  rw [← h1, h2]; ring

/-- Item 2: at `n/2 − 1 + ḡ = 0` and `n ≠ 0`, the forced equation has a `2h`-periodic solution
(`resonant_periodic_iff` with `T = 2h`, its integral being `0` by `res_int_zero`). -/
theorem res_flip_periodic {h n : ℝ} {g p : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g) (hgp : Function.Periodic g h)
    (hpc : Continuous p) (hpa : ∀ s, p (s + h) = -p s) (hn : n ≠ 0) (hres : n / 2 - 1 + mean h g = 0) :
    ∃ m : ℝ → ℝ, Function.Periodic m (2 * h) ∧ ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s := by
  have hg2 : Function.Periodic g (2 * h) := fun s => by
    rw [show s + 2 * h = s + h + h by ring, hgp, hgp]
  have hp2 : Function.Periodic p (2 * h) := fun s => by
    rw [show s + 2 * h = s + h + h by ring, hpa, hpa]; ring
  have hmean : mean (2 * h) g = mean h g := by
    have h1 : ∫ t in (0 : ℝ)..2 * h, g t = 2 * ∫ t in (0 : ℝ)..h, g t := by
      have := intervalIntegral.integral_add_adjacent_intervals (hg.intervalIntegrable (μ := volume) 0 h)
        (hg.intervalIntegrable (μ := volume) h (2 * h))
      have h2 := hgp.intervalIntegral_add_eq h 0
      simp only [zero_add] at h2
      rw [show h + h = 2 * h by ring] at h2
      rw [← this, h2]; ring
    unfold mean; rw [h1]; field_simp
  have hE : ∀ s, HasDerivAt (Ea n g) ((1 - g s - n / 2) * Ea n g s) s := Ea_hasDerivAt hg
  have hres2 : n / 2 - 1 + mean (2 * h) g = 0 := by rw [hmean]; exact hres
  have hint := res_int_zero hpc (Ea_continuous hg) (Ea_pos n g) (res_E_period_h hh hg hgp hres) hpa
  exact (resonant_periodic_iff (by positivity : 0 < 2 * h) hg hg2 hpc hp2 hn hres2 hE (Ea_pos n g)).2 hint

/-- Item 2: at `n/2 − 1 + ḡ = 0` every solution of the forced equation is bounded: there is no logarithm. -/
theorem res_flip_bounded {h n Ag P : ℝ} {g p : ℝ → ℝ} (hh : 0 < h) (hg : Continuous g)
    (hgp : Function.Periodic g h) (hpc : Continuous p) (hpa : ∀ s, p (s + h) = -p s)
    (hAg : ∀ s, |1 - g s - n / 2| ≤ Ag) (hP : ∀ s, |p s| ≤ P) (hres : n / 2 - 1 + mean h g = 0)
    {m : ℝ → ℝ} (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) :
    ∃ C : ℝ, ∀ s, |m s| ≤ C := by
  have hEp := res_E_period_h hh hg hgp hres
  have hd : ∀ s, HasDerivAt (fun s => m s - mA h n g p s) ((1 - g s - n / 2) * (m s - mA h n g p s)) s := by
    intro s
    have := (hm s).sub (mA_hasDerivAt (h := h) (n := n) hg hpc s)
    convert this using 1; ring
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hs := ode_full (a := fun t => 1 - g t - n / 2) hac hd
  have hEb : ∀ s, Ea n g s ≤ Real.exp (Ag * h) := by
    intro s
    obtain ⟨y, hy, hys⟩ := hEp.exists_mem_Ico₀ hh s
    rw [hys]
    have := (abs_le.1 (Aint_abs_le (n := n) (g := g) hAg hy.1)).2
    have hAg0 : 0 ≤ Ag := (abs_nonneg _).trans (hAg 0)
    unfold Ea
    exact Real.exp_le_exp.2 (by nlinarith [mul_le_mul_of_nonneg_left hy.2.le hAg0])
  refine ⟨|n| * P * h * Real.exp (2 * Ag * h) + |m 0 - mA h n g p 0| * Real.exp (Ag * h), fun s => ?_⟩
  have h1 : m s = mA h n g p s + (m 0 - mA h n g p 0) * Ea n g s := by
    have := hs s
    simp only [Ea, Aint]
    linarith
  rw [h1]
  refine (abs_add_le _ _).trans (add_le_add (mA_bound hh hg hgp hpc hpa hAg hP s) ?_)
  rw [abs_mul, abs_of_pos (Ea_pos n g s)]
  exact mul_le_mul_of_nonneg_left (hEb s) (abs_nonneg _)

end

end DSS.HorizonFlip
