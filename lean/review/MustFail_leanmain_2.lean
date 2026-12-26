import DSS

/-!
#1329, the statement file `DSS/MainEchoFree.lean` and its lemmas (proof/FORMAL.md rows 104 and 105): 16 mutated statements of `DSS/MainEchoFreeLemmas.lean` (the chain rule and the algebra of the equations).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanmain_2.lean     -- exit 1, with 16 errors

It shows that the proof scripts of the true theorems do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one fragment of each
statement (a sign, a factor, an exponent, a conclusion). The count is Lean's.
-/

set_option autoImplicit false

namespace DSS.MainEchoFreeLemmas

open Set Filter Topology DSS.EchoFreeLiftGlue DSS.CssConstraint DSS.EchoFreeCenter DSS.CentreSeries
open scoped ContDiff
open PowerSeries
open scoped PowerSeries

noncomputable section

variable {n X k δ : ℝ} {b c p m F : ℝ → ℝ}

theorem wrong_pos_of_ode {u v : ℝ} {b h : ℝ → ℝ} (hb : ∀ x ∈ Ioo u v, HasDerivAt b (b x * h x) x)
    (hh : ContinuousOn h (Ioo u v)) {x₀ : ℝ} (hx₀ : x₀ ∈ Ioo u v) (hpos : 0 < b x₀) :
    ∀ x ∈ Ioo u v, b x < 0 := by
  set H : ℝ → ℝ := fun x => ∫ y in x₀..x, h y with hH
  have hHd : ∀ x ∈ Ioo u v, HasDerivAt H (h x) x := by
    intro x hx
    have hint : IntervalIntegrable h MeasureTheory.volume x₀ x :=
      (hh.mono (Set.OrdConnected.uIcc_subset (Set.ordConnected_Ioo) hx₀ hx)).intervalIntegrable
    exact intervalIntegral.integral_hasDerivAt_right hint
      (hh.stronglyMeasurableAtFilter isOpen_Ioo x hx) (hh.continuousAt (isOpen_Ioo.mem_nhds hx))
  have hg : ∀ x ∈ Ioo u v, HasDerivAt (fun x => b x * Real.exp (-H x)) 0 x := by
    intro x hx
    have h1 := (hb x hx).mul ((hHd x hx).neg.exp)
    convert h1 using 1
    ring
  have hdiff : DifferentiableOn ℝ (fun x => b x * Real.exp (-H x)) (Ioo u v) := fun x hx => (hg x hx).differentiableAt.differentiableWithinAt
  intro x hx
  have := isOpen_Ioo.is_const_of_deriv_eq_zero (isPreconnected_Ioo) hdiff
    (fun x hx => (hg x hx).deriv) hx hx₀
  simp only [hH, intervalIntegral.integral_same, neg_zero, Real.exp_zero, mul_one] at this
  have he := Real.exp_pos (-H x)
  by_contra hneg
  have hneg' := not_lt.mp hneg
  nlinarith [mul_nonpos_of_nonpos_of_nonneg hneg' he.le]

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_hamiltonian (hs : 0 < s) (hb : s ^ 2 = b) (hx : 0 < x) (hT : 0 < T) (hc : 0 < c)
    (hk : k ^ 2 = n / 2) (hn : 1 < n) (hr : r = x * T)
    (e2 : x * b' = b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)) :
    b' / (2 * s) / T = s * (-(n - 1) * (s ^ 2 - 1) / (2 * r) +
      r * ((k * (p + m) / r) ^ 2 + (s * (k * c * (p - m) / r) / (s * c)) ^ 2) / n) := by
  subst hb hr
  have hc0 : c ≠ 0 := hc.ne'
  have hn0 : n ≠ 0 := by linarith
  have hb' : b' = (s ^ 2 * (p ^ 2 + m ^ 2) - (n - 1) * s ^ 2 * (s ^ 2 - 1)) / x := by
    field_simp; linarith
  subst hb'
  have hPi : s * (k * c * (p - m) / (x * T)) / (s * c) = k * (p - m) / (x * T) := by field_simp
  rw [hPi]
  simp only [div_pow, mul_pow, hk]
  field_simp
  ring

end

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_slicing (hs : 0 < s) (hb : s ^ 2 = b) (hx : 0 < x) (hT : 0 < T) (hc : 0 < c)
    (hk : k ^ 2 = n / 2) (hn : 1 < n) (hr : r = x * T)
    (e1 : x * c' = (n - 1) * c * (b - 1))
    (e2 : x * b' = b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)) :
    (b' / (2 * s) * c + s * c') / T = s * c * (-(n - 1) * (s ^ 2 - 1) / (2 * r) +
      r * ((k * (p + m) / r) ^ 2 + (s * (k * c * (p - m) / r) / (s * c)) ^ 2) / (2 * n)) := by
  subst hb hr
  have hc0 : c ≠ 0 := hc.ne'
  have hn0 : n ≠ 0 := by linarith
  have hb' : b' = (s ^ 2 * (p ^ 2 + m ^ 2) - (n - 1) * s ^ 2 * (s ^ 2 - 1)) / x := by
    field_simp; linarith
  have hc' : c' = (n - 1) * c * (s ^ 2 - 1) / x := by field_simp; linarith
  subst hb' hc'
  have hPi : s * (k * c * (p - m) / (x * T)) / (s * c) = k * (p - m) / (x * T) := by field_simp
  rw [hPi]
  simp only [div_pow, mul_pow, hk]
  field_simp
  ring

end

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_momentum (hs : 0 < s) (hb : s ^ 2 = b) (hx : 0 < x) (hT : 0 < T) (hc : 0 < c)
    (hk : k ^ 2 = n / 2) (hn : 1 < n) (hr : r = x * T)
    (e2 : x * b' = b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1))
    (hM : (n - 1) * (b - 1) - p ^ 2 - m ^ 2 + c / x * (p ^ 2 - m ^ 2) = 0) :
    b' / (2 * s) * x / T = r * s * (k * c * (p - m) / r) * (k * (p + m) / r) / (2 * n) := by
  subst hb hr
  have hc0 : c ≠ 0 := hc.ne'
  have hn0 : n ≠ 0 := by linarith
  have hb' : b' = (s ^ 2 * (p ^ 2 + m ^ 2) - (n - 1) * s ^ 2 * (s ^ 2 - 1)) / x := by
    field_simp; linarith
  subst hb'
  have hk2 : k * k = n / 2 := by rw [← sq]; exact hk
  field_simp at hM ⊢
  have : k * k * (c * (p - m) * (p + m)) = n / 2 * (c * (p - m) * (p + m)) := by rw [hk2]
  nlinarith [hM, this]

end

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_dtphi {δ : ℝ} (hx : 0 < x) (hT : 0 < T) (hr : r = x * T)
    (hfirst : k * ((c - x) * p - (c + x) * m) = -δ * x) :
    δ * (1 / T) + k * (p + m) / x * x / T = k * c * (p - m) / r := by
  subst hr
  have : δ = -(k * ((c - x) * p - (c + x) * m)) / x := by field_simp; linarith
  subst this
  field_simp
  ring

end

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_wave (hx : 0 < x) (e1 : x * c' = (n - 1) * c * (b - 1))
    (e3 : x * (x - c) * p' = (n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m))
    (e4 : x * (x + c) * m' = -((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) :
    p' - m' = n * (c * (p + m)) / x ^ 2 + (c' * (p + m) + c * (p' + m')) / x := by
  field_simp
  linear_combination e3 - e4 - (p + m) * e1

end

section

variable {n k s x T r b c p m b' c' p' m' : ℝ}

theorem wrong_alg_wave2 {R : ℝ} (hx : 0 < x) (hT : 0 < T) (hR : 0 < R) (hr : r = x * T)
    (e1 : x * c' = (n - 1) * c * (b - 1))
    (e3 : x * (x - c) * p' = (n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m))
    (e4 : x * (x + c) * m' = -((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) :
    k * ((p' - m') * x / T) / r = R⁻¹ * ((n + 1) * (R / r) * (k * (c * (p + m)) / r) +
      R * ((k * ((c' * (p + m) + c * (p' + m')) / T) * r - k * (c * (p + m)) * 1) / r ^ 2)) := by
  have key : x ^ 2 * (p' - m') = (n - 1) * (c * (p + m)) + x * (c' * (p + m) + c * (p' + m')) := by
    linear_combination e3 - e4 - (p + m) * e1
  have e : k * ((p' - m') * x / T) / r - R⁻¹ * (n * (R / r) * (k * (c * (p + m)) / r) +
      R * ((k * ((c' * (p + m) + c * (p' + m')) / T) * r - k * (c * (p + m)) * 1) / r ^ 2)) =
      k / (x ^ 2 * T ^ 2) * (x ^ 2 * (p' - m') - ((n - 1) * (c * (p + m)) + x * (c' * (p + m) + c * (p' + m')))) := by
    subst hr
    field_simp
    ring
  have : k / (x ^ 2 * T ^ 2) * (x ^ 2 * (p' - m') - ((n - 1) * (c * (p + m)) + x * (c' * (p + m) + c * (p' + m')))) = 0 := by
    rw [key]; ring
  linarith

end

theorem wrong_hasDerivAt_prof_r {P : ℝ → ℝ} {P' t r : ℝ} (hP : HasDerivAt P P' (r / -t)) :
    HasDerivAt (fun ρ => P (ρ / -t)) (P' / t) r := by
  have h1 : HasDerivAt (fun ρ : ℝ => ρ / -t) (1 / -t) r := (hasDerivAt_id r).div_const _
  have := HasDerivAt.comp r hP h1
  exact this.congr_deriv (by ring)

theorem wrong_hasDerivAt_prof_t {P : ℝ → ℝ} {P' t r : ℝ} (ht : t < 0) (hP : HasDerivAt P P' (r / -t)) :
    HasDerivAt (fun s => P (r / -s)) (P' * (r / -t) / t) t := by
  have h1 : HasDerivAt (fun s : ℝ => r / -s) (r / (-t) / (-t)) t := by
    have := (hasDerivAt_const t r).div (hasDerivAt_neg t) (by linarith : -t ≠ 0)
    convert this using 1
    field_simp
    ring
  have := HasDerivAt.comp t hP h1
  exact this.congr_deriv (by ring)

theorem wrong_mem_prof {X t r : ℝ} (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) : r / -t ∈ Ioo 1 X :=
  ⟨div_pos hr (neg_pos.mpr ht), by rw [div_lt_iff₀ (neg_pos.mpr ht)]; exact hrX⟩

theorem wrong_dr_phi (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x) {t r : ℝ} (ht : t < 0) (hr : 0 < r)
    (hrX : r < X * -t) : dr (fphi δ F) t r = k * (p (r / -t) - m (r / -t)) / r := by
  have hx := mem_prof ht hr hrX
  have h := (hasDerivAt_prof_r (hF _ hx)).const_add (δ * Real.log (-t))
  show deriv (fun ρ => δ * Real.log (-t) + F (ρ / -t)) r = _
  rw [h.deriv]
  have hT : -t ≠ 0 := by linarith
  have ht0 : t ≠ 0 := ht.ne
  field_simp

theorem wrong_dt_phi (G : Good n X k δ b c p m) (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x) {t r : ℝ}
    (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) :
    dt (fphi δ F) t r = k * (c (r / -t)) * (p (r / -t) + m (r / -t)) / r := by
  have hx := mem_prof ht hr hrX
  have h1 : HasDerivAt (fun s : ℝ => δ * Real.log (-s)) (δ * (-1 / -t)) t :=
    ((hasDerivAt_neg t).log (by linarith : -t ≠ 0)).const_mul δ
  have h := h1.add (hasDerivAt_prof_t ht (hF _ hx))
  show deriv (fun s => δ * Real.log (-s) + F (r / -s)) t = _
  refine h.deriv.trans ?_
  have ht0 : t ≠ 0 := ht.ne
  have hfirst := G.first _ hx
  have hr' : r = (r / -t) * -t := (div_mul_cancel₀ r (neg_ne_zero.mpr ht.ne)).symm
  exact alg_dtphi hx.1 (neg_pos.mpr ht) hr' hfirst

theorem wrong_hamiltonian_eq (G : Good n X k δ b c p m) (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x)
    {t r : ℝ} (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) :
    dr (fa b) t r = fa b t r * ((n - 1) * (fa b t r ^ 2 - 1) / (2 * r) +
      r * (dr (fphi δ F) t r ^ 2 + (fa b t r * dt (fphi δ F) t r / fal b c t r) ^ 2) / (2 * n)) := by
  have hT : 0 < -t := neg_pos.mpr ht
  have hx := mem_prof ht hr hrX
  obtain ⟨b', c', p', m', hb, hc, hp, hm, E, hM⟩ := G.solves _ hx
  have hbpos := G.bpos _ hx
  have hsq : 0 < Real.sqrt (b (r / -t)) := Real.sqrt_pos.mpr hbpos
  have h1 : dr (fa b) t r = b' / (2 * Real.sqrt (b (r / -t))) / -t :=
    (hasDerivAt_prof_r (P := fun y => Real.sqrt (b y)) (hb.sqrt hbpos.ne')).deriv
  rw [h1, dr_phi hF ht hr hrX, dt_phi G hF ht hr hrX]
  have hr' : r = (r / -t) * -t := (div_mul_cancel₀ r (neg_ne_zero.mpr ht.ne)).symm
  exact alg_hamiltonian hsq (Real.sq_sqrt hbpos.le) hx.1 hT (G.cpos _ hx) G.hk G.hn hr' E.e2

theorem wrong_slicing_eq (G : Good n X k δ b c p m) (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x)
    {t r : ℝ} (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) :
    dr (fal b c) t r = fal b c t r * ((n + 1) * (fa b t r ^ 2 - 1) / (2 * r) +
      r * (dr (fphi δ F) t r ^ 2 + (fa b t r * dt (fphi δ F) t r / fal b c t r) ^ 2) / (2 * n)) := by
  have hT : 0 < -t := neg_pos.mpr ht
  have hx := mem_prof ht hr hrX
  obtain ⟨b', c', p', m', hb, hc, hp, hm, E, hM⟩ := G.solves _ hx
  have hbpos := G.bpos _ hx
  have hsq : 0 < Real.sqrt (b (r / -t)) := Real.sqrt_pos.mpr hbpos
  have h1 : dr (fal b c) t r = (b' / (2 * Real.sqrt (b (r / -t))) * c (r / -t) + Real.sqrt (b (r / -t)) * c') / -t :=
    (hasDerivAt_prof_r (P := fun y => Real.sqrt (b y) * c y) ((hb.sqrt hbpos.ne').mul hc)).deriv
  rw [h1, dr_phi hF ht hr hrX, dt_phi G hF ht hr hrX]
  have hr' : r = (r / -t) * -t := (div_mul_cancel₀ r (neg_ne_zero.mpr ht.ne)).symm
  exact alg_slicing hsq (Real.sq_sqrt hbpos.le) hx.1 hT (G.cpos _ hx) G.hk G.hn hr' E.e1 E.e2

theorem wrong_momentum_eq (G : Good n X k δ b c p m) (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x)
    {t r : ℝ} (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) :
    dt (fa b) t r = r * fa b t r * dt (fphi δ F) t r * dr (fphi δ F) t r / (n + 1) := by
  have hT : 0 < -t := neg_pos.mpr ht
  have hx := mem_prof ht hr hrX
  obtain ⟨b', c', p', m', hb, hc, hp, hm, E, hM⟩ := G.solves _ hx
  have hbpos := G.bpos _ hx
  have hsq : 0 < Real.sqrt (b (r / -t)) := Real.sqrt_pos.mpr hbpos
  have h1 : dt (fa b) t r = b' / (2 * Real.sqrt (b (r / -t))) * (r / -t) / -t :=
    (hasDerivAt_prof_t (P := fun y => Real.sqrt (b y)) ht (hb.sqrt hbpos.ne')).deriv
  rw [h1, dr_phi hF ht hr hrX, dt_phi G hF ht hr hrX]
  have hr' : r = (r / -t) * -t := (div_mul_cancel₀ r (neg_ne_zero.mpr ht.ne)).symm
  have := alg_momentum hsq (Real.sq_sqrt hbpos.le) hx.1 hT (G.cpos _ hx) G.hk G.hn hr' E.e2 hM
  show b' / (2 * Real.sqrt (b (r / -t))) * (r / -t) / -t = r * Real.sqrt (b (r / -t)) * _ * _ / n
  convert this using 2

theorem wrong_wave_eq (G : Good n X k δ b c p m) (hF : ∀ x ∈ Ioo 0 X, HasDerivAt F (k * (p x + m x) / x) x)
    {t r : ℝ} (ht : t < 0) (hr : 0 < r) (hrX : r < X * -t) :
    dt (fun t r => fa b t r * dt (fphi δ F) t r / fal b c t r) t r =
      (r ^ (n + 1))⁻¹ * dr (fun t r => r ^ n * fal b c t r * dr (fphi δ F) t r / fa b t r) t r := by
  have hT : 0 < -t := neg_pos.mpr ht
  have hx := mem_prof ht hr hrX
  obtain ⟨b', c', p', m', hb, hc, hp, hm, E, hM⟩ := G.solves _ hx
  have hr' : r = (r / -t) * -t := (div_mul_cancel₀ r (neg_ne_zero.mpr ht.ne)).symm
  -- the function whose t-derivative is taken, near t
  have hu : (fun s => fa b s r * dt (fphi δ F) s r / fal b c s r) =ᶠ[𝓝 t]
      fun s => k * (p (r / -s) - m (r / -s)) / r := by
    have h1 : ∀ᶠ s in 𝓝 t, s < 0 ∧ r < X * -s :=
      (eventually_lt_nhds ht).and (continuousAt_const.eventually_lt
        (continuous_const.mul continuous_neg).continuousAt hrX)
    filter_upwards [h1] with s hs
    have hxs := mem_prof hs.1 hr hs.2
    have h2 := Real.sqrt_pos.mpr (G.bpos _ hxs)
    have h3 := G.cpos _ hxs
    have hr0 := hr.ne'
    simp only [fa, fal]
    rw [dt_phi G hF hs.1 hr hs.2]
    generalize r / -s = y at *
    field_simp
  have hdu : HasDerivAt (fun s => k * (p (r / -s) - m (r / -s)) / r) (k * ((p' - m') * (r / -t) / -t) / r) t :=
    ((hasDerivAt_prof_t (P := fun y => p y - m y) ht (hp.sub hm)).const_mul k).div_const r
  have e1 : dt (fun t r => fa b t r * dt (fphi δ F) t r / fal b c t r) t r =
      k * ((p' - m') * (r / -t) / -t) / r := by
    show deriv (fun s => fa b s r * dt (fphi δ F) s r / fal b c s r) t = _
    rw [hu.deriv_eq]
    exact hdu.deriv
  -- the function whose r-derivative is taken, near r
  have hv : (fun ρ => ρ ^ n * fal b c t ρ * dr (fphi δ F) t ρ / fa b t ρ) =ᶠ[𝓝 r]
      fun ρ => ρ ^ n * (k * (c (ρ / -t) * (p (ρ / -t) + m (ρ / -t))) / ρ) := by
    have h1 : ∀ᶠ ρ in 𝓝 r, 0 < ρ ∧ ρ < X * -t :=
      (eventually_gt_nhds hr).and (eventually_lt_nhds hrX)
    filter_upwards [h1] with ρ hρ
    have hxs := mem_prof ht hρ.1 hρ.2
    have h2 := Real.sqrt_pos.mpr (G.bpos _ hxs)
    have hρ0 := hρ.1.ne'
    simp only [fa, fal]
    rw [dr_phi hF ht hρ.1 hρ.2]
    generalize ρ / -t = y at *
    field_simp
  have hW := hasDerivAt_prof_r (P := fun y => c y * (p y + m y)) (hc.mul (hp.add hm))
  have hq := (hW.const_mul k).div (hasDerivAt_id' r) hr.ne'
  have hpow : HasDerivAt (fun ρ : ℝ => ρ ^ n) (n * r ^ (n - 1)) r :=
    Real.hasDerivAt_rpow_const (Or.inl hr.ne')
  have hvd := hpow.mul hq
  have hvd' : HasDerivAt (fun ρ => ρ ^ n * (k * (c (ρ / -t) * (p (ρ / -t) + m (ρ / -t))) / ρ))
      (n * r ^ (n - 1) * (k * (c (r / -t) * (p (r / -t) + m (r / -t))) / r) + r ^ n *
        ((k * ((c' * (p (r / -t) + m (r / -t)) + c (r / -t) * (p' + m')) / -t) * r -
          k * (c (r / -t) * (p (r / -t) + m (r / -t))) * 1) / r ^ 2)) r := hvd
  have e2 : dr (fun t r => r ^ n * fal b c t r * dr (fphi δ F) t r / fa b t r) t r =
      n * r ^ (n - 1) * (k * (c (r / -t) * (p (r / -t) + m (r / -t))) / r) + r ^ n *
        ((k * ((c' * (p (r / -t) + m (r / -t)) + c (r / -t) * (p' + m')) / -t) * r -
          k * (c (r / -t) * (p (r / -t) + m (r / -t))) * 1) / r ^ 2) := by
    show deriv (fun ρ => ρ ^ n * fal b c t ρ * dr (fphi δ F) t ρ / fa b t ρ) r = _
    rw [hv.deriv_eq]
    exact hvd'.deriv
  rw [e1, e2]
  have hR : 0 < r ^ n := Real.rpow_pos_of_pos hr n
  rw [Real.rpow_sub_one hr.ne' n]
  exact alg_wave2 hx.1 hT hR hr' E.e1 E.e3 E.e4

end

end DSS.MainEchoFreeLemmas
