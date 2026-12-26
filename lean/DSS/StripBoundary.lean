import DSS.StripMap

/-!
# Step 0, boundary values: ω on the closed half plane (#1329, leanstrip)

`ω = omegaML M L` (see `DSS/StripMap.lean`) is continuous on the closed upper half plane without `0` and `−κ`
(`Hbar`), by the continuity of `Complex.log` inside `0 ≤ Im`.  On the real axis it takes the values

* `ζ < −κ`: `Im ω = Lπ` (the top line), `ζ ∈ (−κ, 0)`: `Im ω = −Mπ` (the bottom line),
* `ζ > 0`: `Im ω = 0` (the slit), `Re ω = Fre ζ ≥ 0`, `Fre 1 = 0`, `Fre` strictly decreasing on `(0, 1]` (the lower
  side of the slit) and strictly increasing on `[1, ∞)` (the upper side).

`omegaML_injOn_Dset`: `ω` is one to one on the upper half plane together with the three real pieces
and one side of the slit.  `omegaML_preimage_bound`: a bounded value of `ω` on `Hbar` bounds `ζ`, `ζ + κ` away from
`0` and `ζ` from `∞` (properness).  The inverse extends continuously (`StripBoundary2.lean`).
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Filter Topology

/-- The closed upper half plane without `0` and `−κ`, `κ = L/M`. -/
def Hbar (M L : ℝ) : Set ℂ := {ζ : ℂ | 0 ≤ ζ.im ∧ ζ ≠ 0 ∧ ζ + ((L / M : ℝ) : ℂ) ≠ 0}

/-- `Re ω` on the real axis. -/
noncomputable def Fre (M L x : ℝ) : ℝ :=
  (M + L) * Real.log (x + L / M) - M * Real.log x - (M + L) * Real.log (1 + L / M)

theorem log_continuousWithinAt (z : ℂ) (hz : z ≠ 0) :
    ContinuousWithinAt Complex.log {w : ℂ | 0 ≤ w.im} z := by
  by_cases hs : z ∈ Complex.slitPlane
  · exact (continuousAt_clog hs).continuousWithinAt
  · rw [Complex.mem_slitPlane_iff] at hs
    simp only [not_or, not_lt, ne_eq, not_not] at hs
    have hre : z.re < 0 := by
      refine lt_of_le_of_ne hs.1 ?_
      intro h
      apply hz
      apply Complex.ext <;> simp [h, hs.2]
    exact Complex.continuousWithinAt_log_of_re_neg_of_im_zero hre hs.2

theorem omegaML_continuousOn (M L : ℝ) : ContinuousOn (omegaML M L) (Hbar M L) := by
  intro ζ hζ
  obtain ⟨-, hz, hk⟩ := hζ
  have h1 : ContinuousWithinAt (fun w : ℂ => Complex.log w) (Hbar M L) ζ :=
    (log_continuousWithinAt ζ hz).mono (fun w hw => hw.1)
  have h2 : ContinuousWithinAt (fun w : ℂ => Complex.log (w + ((L / M : ℝ) : ℂ))) (Hbar M L) ζ := by
    have := log_continuousWithinAt (ζ + ((L / M : ℝ) : ℂ)) hk
    refine this.comp (f := fun w : ℂ => w + ((L / M : ℝ) : ℂ))
      ((continuous_id.add continuous_const).continuousWithinAt) ?_
    intro w hw
    simpa using hw.1
  unfold omegaML
  exact (continuousWithinAt_const.mul (h2.sub continuousWithinAt_const)).sub
    (continuousWithinAt_const.mul h1)

theorem omegaML_re_general (M L : ℝ) (ζ : ℂ) :
    (omegaML M L ζ).re = (M + L) * Real.log ‖ζ + ((L / M : ℝ) : ℂ)‖ - M * Real.log ‖ζ‖
      - (M + L) * Real.log (1 + L / M) := by
  simp only [omegaML, Complex.sub_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul,
    sub_zero, Complex.log_re]
  ring

theorem omegaML_re_real (M L x : ℝ) : (omegaML M L (x : ℂ)).re = Fre M L x := by
  have : (x : ℂ) + ((L / M : ℝ) : ℂ) = ((x + L / M : ℝ) : ℂ) := by push_cast; ring
  rw [omegaML_re_general, this]
  simp only [Fre, Complex.norm_real, Real.norm_eq_abs, Real.log_abs]

theorem omegaML_im_real (M L x : ℝ) :
    (omegaML M L (x : ℂ)).im
      = (M + L) * Complex.arg ((x + L / M : ℝ) : ℂ) - M * Complex.arg (x : ℂ) := by
  have : (x : ℂ) + ((L / M : ℝ) : ℂ) = ((x + L / M : ℝ) : ℂ) := by push_cast; ring
  simp [omegaML, Complex.log_im]

theorem omegaML_im_top (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : x < -(L / M)) :
    (omegaML M L (x : ℂ)).im = L * π := by
  have hk : 0 < L / M := div_pos hL hM
  rw [omegaML_im_real, Complex.arg_ofReal_of_neg (by linarith), Complex.arg_ofReal_of_neg (by linarith)]
  ring

theorem omegaML_im_bot (M L x : ℝ) (hx : -(L / M) < x) (hx0 : x < 0) :
    (omegaML M L (x : ℂ)).im = -(M * π) := by
  rw [omegaML_im_real, Complex.arg_ofReal_of_nonneg (by linarith), Complex.arg_ofReal_of_neg hx0]
  ring

theorem omegaML_im_slit (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : 0 ≤ x) :
    (omegaML M L (x : ℂ)).im = 0 := by
  have hk : 0 < L / M := div_pos hL hM
  rw [omegaML_im_real, Complex.arg_ofReal_of_nonneg (by linarith), Complex.arg_ofReal_of_nonneg hx]
  ring

theorem Fre_hasDerivAt (M L x : ℝ) (hM : 0 < M) (hx : x ≠ 0) (hxk : x + L / M ≠ 0) :
    HasDerivAt (Fre M L) (L * (x - 1) / (x * (x + L / M))) x := by
  have h1 := ((hasDerivAt_id' x).add_const (L / M)).log hxk
  have h2 := (hasDerivAt_id' x).log hx
  have h3 := ((h1.const_mul (M + L)).sub (h2.const_mul M)).sub_const ((M + L) * Real.log (1 + L / M))
  refine h3.congr_deriv ?_
  have hM' := hM.ne'
  have hxk' : M * x + L ≠ 0 := by
    intro h
    apply hxk
    have : x + L / M = (M * x + L) / M := by field_simp
    rw [this, h]; simp
  field_simp
  ring

theorem Fre_continuousAt (M L x : ℝ) (hM : 0 < M) (hx : x ≠ 0) (hxk : x + L / M ≠ 0) :
    ContinuousAt (Fre M L) x := (Fre_hasDerivAt M L x hM hx hxk).continuousAt

theorem Fre_one (M L : ℝ) : Fre M L 1 = 0 := by
  simp [Fre]

theorem Fre_strictMonoOn_Ici (M L : ℝ) (hM : 0 < M) (hL : 0 < L) : StrictMonoOn (Fre M L) (Ici 1) := by
  have hk : 0 < L / M := div_pos hL hM
  apply strictMonoOn_of_deriv_pos (convex_Ici 1)
  · intro x hx
    exact (Fre_continuousAt M L x hM (by linarith [hx.out]) (by linarith [hx.out])).continuousWithinAt
  · intro x hx
    rw [interior_Ici] at hx
    have hx1 : 1 < x := hx
    rw [(Fre_hasDerivAt M L x hM (by linarith) (by linarith)).deriv]
    have : 0 < x + L / M := by linarith
    positivity

theorem Fre_strictAntiOn_Ioc (M L : ℝ) (hM : 0 < M) (hL : 0 < L) : StrictAntiOn (Fre M L) (Ioc 0 1) := by
  have hk : 0 < L / M := div_pos hL hM
  apply strictAntiOn_of_deriv_neg (convex_Ioc 0 1)
  · intro x hx
    exact (Fre_continuousAt M L x hM hx.1.ne' (by linarith [hx.1])).continuousWithinAt
  · intro x hx
    rw [interior_Ioc] at hx
    rw [(Fre_hasDerivAt M L x hM hx.1.ne' (by linarith [hx.1])).deriv]
    have h1 : 0 < x * (x + L / M) := by have := hx.1; positivity
    have h2 : L * (x - 1) < 0 := mul_neg_of_pos_of_neg hL (by linarith [hx.2])
    exact div_neg_of_neg_of_pos h2 h1

theorem Fre_strictAntiOn_Iio (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    StrictAntiOn (Fre M L) (Iio (-(L / M))) := by
  have hk : 0 < L / M := div_pos hL hM
  apply strictAntiOn_of_deriv_neg (convex_Iio _)
  · intro x hx
    have hx' : x < -(L / M) := hx
    exact (Fre_continuousAt M L x hM (by linarith) (by linarith)).continuousWithinAt
  · intro x hx
    rw [interior_Iio] at hx
    have hx' : x < -(L / M) := hx
    rw [(Fre_hasDerivAt M L x hM (by linarith) (by linarith)).deriv]
    have h1 : 0 < x * (x + L / M) := mul_pos_of_neg_of_neg (by linarith) (by linarith)
    have h2 : L * (x - 1) < 0 := mul_neg_of_pos_of_neg hL (by linarith)
    exact div_neg_of_neg_of_pos h2 h1

theorem Fre_strictMonoOn_Ioo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    StrictMonoOn (Fre M L) (Ioo (-(L / M)) 0) := by
  have hk : 0 < L / M := div_pos hL hM
  apply strictMonoOn_of_deriv_pos (convex_Ioo _ _)
  · intro x hx
    exact (Fre_continuousAt M L x hM hx.2.ne (by linarith [hx.1])).continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    rw [(Fre_hasDerivAt M L x hM hx.2.ne (by linarith [hx.1])).deriv]
    have h1 : x * (x + L / M) < 0 := mul_neg_of_neg_of_pos hx.2 (by linarith [hx.1])
    have h2 : L * (x - 1) < 0 := mul_neg_of_pos_of_neg hL (by linarith [hx.2])
    exact div_pos_of_neg_of_neg h2 h1

theorem Fre_nonneg (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx : 0 < x) : 0 ≤ Fre M L x := by
  rw [← Fre_one M L]
  rcases le_total 1 x with h | h
  · exact (Fre_strictMonoOn_Ici M L hM hL).monotoneOn (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 h) h
  · exact (Fre_strictAntiOn_Ioc M L hM hL).antitoneOn ⟨hx, h⟩ ⟨one_pos, le_refl 1⟩ h

/-- The three real pieces of the boundary and one side `Q` of the slit. -/
def Dset (M L : ℝ) (Q : Set ℝ) : Set ℂ :=
  {ζ : ℂ | 0 < ζ.im} ∪ ((fun x : ℝ => (x : ℂ)) '' (Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q))

theorem real_value_not_in_strip (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0) {y : ℝ}
    (hy : y ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q) : omegaML M L (y : ℂ) ∉ stripSet M L := by
  rintro ⟨⟨h1, h2⟩, h3⟩
  rcases hy with (hy | hy) | hy
  · have := omegaML_im_top M L y hM hL hy
    rw [this] at h2
    exact lt_irrefl _ h2
  · have := omegaML_im_bot M L y hy.1 hy.2
    rw [this] at h1
    exact lt_irrefl _ h1
  · have h0 : 0 < y := hQ hy
    apply h3
    exact ⟨omegaML_im_slit M L y hM hL h0.le, by rw [omegaML_re_real]; exact Fre_nonneg M L y hM hL h0⟩

theorem real_inj (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) {x y : ℝ} (hx : x ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q)
    (hy : y ∈ Iio (-(L / M)) ∪ Ioo (-(L / M)) 0 ∪ Q)
    (h : omegaML M L (x : ℂ) = omegaML M L (y : ℂ)) : x = y := by
  have hk : 0 < L / M := div_pos hL hM
  have him := congrArg Complex.im h
  have hre := congrArg Complex.re h
  rw [omegaML_re_real, omegaML_re_real] at hre
  have hMπ : 0 < M * π := by positivity
  have hLπ : 0 < L * π := by positivity
  rcases hx with (hx | hx) | hx <;> rcases hy with (hy | hy) | hy
  · exact (Fre_strictAntiOn_Iio M L hM hL).injOn hx hy hre
  · rw [omegaML_im_top M L x hM hL hx, omegaML_im_bot M L y hy.1 hy.2] at him; linarith
  · have := hQ hy
    rw [omegaML_im_top M L x hM hL hx, omegaML_im_slit M L y hM hL this.le] at him; linarith
  · rw [omegaML_im_top M L y hM hL hy, omegaML_im_bot M L x hx.1 hx.2] at him; linarith
  · exact (Fre_strictMonoOn_Ioo M L hM hL).injOn hx hy hre
  · have := hQ hy
    rw [omegaML_im_bot M L x hx.1 hx.2, omegaML_im_slit M L y hM hL this.le] at him; linarith
  · have := hQ hx
    rw [omegaML_im_top M L y hM hL hy, omegaML_im_slit M L x hM hL this.le] at him; linarith
  · have := hQ hx
    rw [omegaML_im_bot M L y hy.1 hy.2, omegaML_im_slit M L x hM hL this.le] at him; linarith
  · exact hQi hx hy hre

theorem omegaML_injOn_Dset (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) : InjOn (omegaML M L) (Dset M L Q) := by
  have hinj := omegaML_injOn M L hM hL
  have himg := omegaML_image M L hM hL
  intro z1 h1 z2 h2 h
  rcases h1 with h1 | ⟨x, hx, rfl⟩ <;> rcases h2 with h2 | ⟨y, hy, rfl⟩
  · exact hinj h1 h2 h
  · exfalso
    have : omegaML M L z1 ∈ stripSet M L := by rw [← himg]; exact ⟨z1, h1, rfl⟩
    rw [h] at this
    exact real_value_not_in_strip M L hM hL Q hQ hy this
  · exfalso
    have : omegaML M L z2 ∈ stripSet M L := by rw [← himg]; exact ⟨z2, h2, rfl⟩
    rw [← h] at this
    exact real_value_not_in_strip M L hM hL Q hQ hx this
  · rw [real_inj M L hM hL Q hQ hQi hx hy h]

/-- Properness: a bounded value of `ω` keeps `ζ` and `ζ + κ` away from `0` and `ζ` bounded. -/
theorem omegaML_preimage_bound (M L R0 : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ ε R : ℝ, 0 < ε ∧ ε ≤ R ∧ ∀ ζ : ℂ, ζ ≠ 0 → ζ + ((L / M : ℝ) : ℂ) ≠ 0 →
      ‖omegaML M L ζ‖ ≤ R0 →
      ε ≤ ‖ζ‖ ∧ ε ≤ ‖ζ + ((L / M : ℝ) : ℂ)‖ ∧ ‖ζ‖ ≤ R := by
  have hk : 0 < L / M := div_pos hL hM
  have hNpos : 0 < M + L := by linarith
  have hk1 : 0 < 1 + L / M := by linarith
  set κ := L / M with hκ
  set N := M + L with hN
  set a1 := -R0 + N * Real.log (1 + κ) with ha1
  set a2 := R0 + N * Real.log (1 + κ) with ha2
  set T1 := Real.exp ((a2 + N * Real.log 2) / L) with hT1
  set T2 := Real.exp ((N * Real.log (κ / 2) - a2) / M) with hT2
  set T3 := Real.exp ((a1 + M * Real.log (κ / 2)) / N) with hT3
  have hε : 0 < min (κ / 2) (min T2 T3) :=
    lt_min (by positivity) (lt_min (Real.exp_pos _) (Real.exp_pos _))
  refine ⟨min (κ / 2) (min T2 T3), max (2 * κ) (max T1 (min (κ / 2) (min T2 T3))), hε,
    le_max_of_le_right (le_max_right _ _), ?_⟩
  intro ζ hz hzk hω
  have ht : 0 < ‖ζ‖ := norm_pos_iff.2 hz
  have hs : 0 < ‖ζ + (κ : ℂ)‖ := norm_pos_iff.2 hzk
  have hκn : ‖(κ : ℂ)‖ = κ := by simp [abs_of_pos hk]
  have htri1 : ‖ζ + (κ : ℂ)‖ ≤ ‖ζ‖ + κ := by
    have := norm_add_le ζ (κ : ℂ); rwa [hκn] at this
  have htri2 : ‖ζ‖ ≤ ‖ζ + (κ : ℂ)‖ + κ := by
    have := norm_sub_le (ζ + (κ : ℂ)) (κ : ℂ)
    rw [add_sub_cancel_right, hκn] at this; exact this
  have htri3 : κ ≤ ‖ζ + (κ : ℂ)‖ + ‖ζ‖ := by
    have := norm_sub_le (ζ + (κ : ℂ)) ζ
    rw [add_sub_cancel_left, hκn] at this; exact this
  have hre := (abs_le.1 ((Complex.abs_re_le_norm _).trans hω))
  rw [omegaML_re_general] at hre
  obtain ⟨hlo, hhi⟩ := hre
  set t := ‖ζ‖ with htdef
  set s := ‖ζ + (κ : ℂ)‖ with hsdef
  have hhi' : N * Real.log s - M * Real.log t ≤ a2 := by rw [ha2]; linarith
  have hlo' : a1 ≤ N * Real.log s - M * Real.log t := by rw [ha1]; linarith
  refine ⟨?_, ?_, ?_⟩
  · by_contra hcon
    rw [not_le] at hcon
    have h1 : t < κ / 2 := lt_of_lt_of_le hcon (min_le_left _ _)
    have h2 : t < T2 := lt_of_lt_of_le hcon ((min_le_right _ _).trans (min_le_left _ _))
    have hs2 : κ / 2 < s := by linarith
    have hls : Real.log (κ / 2) ≤ Real.log s := Real.log_le_log (by positivity) hs2.le
    have hlt : Real.log t < (N * Real.log (κ / 2) - a2) / M := (Real.log_lt_iff_lt_exp ht).2 h2
    have h3 := (lt_div_iff₀ hM).1 hlt
    nlinarith [mul_le_mul_of_nonneg_left hls hNpos.le]
  · by_contra hcon
    rw [not_le] at hcon
    have h1 : s < κ / 2 := lt_of_lt_of_le hcon (min_le_left _ _)
    have h2 : s < T3 := lt_of_lt_of_le hcon ((min_le_right _ _).trans (min_le_right _ _))
    have ht2 : κ / 2 < t := by linarith
    have hlt' : Real.log (κ / 2) ≤ Real.log t := Real.log_le_log (by positivity) ht2.le
    have hlt : Real.log s < (a1 + M * Real.log (κ / 2)) / N := (Real.log_lt_iff_lt_exp hs).2 h2
    rw [lt_div_iff₀ hNpos] at hlt
    nlinarith [mul_le_mul_of_nonneg_left hlt' hM.le]
  · by_contra hcon
    rw [not_le] at hcon
    have h1 : 2 * κ < t := lt_of_le_of_lt (le_max_left _ _) hcon
    have h2 : T1 < t := lt_of_le_of_lt ((le_max_left _ _).trans (le_max_right _ _)) hcon
    have hs2 : t / 2 ≤ s := by linarith
    have hls : Real.log (t / 2) ≤ Real.log s := Real.log_le_log (by positivity) hs2
    have hl2 : Real.log (t / 2) = Real.log t - Real.log 2 := by
      rw [Real.log_div ht.ne' (by norm_num)]
    have hlt : (a2 + N * Real.log 2) / L < Real.log t := (Real.lt_log_iff_exp_lt ht).2 h2
    rw [div_lt_iff₀ hL] at hlt
    have hNM : N = M + L := hN
    nlinarith [mul_le_mul_of_nonneg_left hls hNpos.le]

/-- Near a point `x > 0, x ≠ 1` of the real axis, `Im ω` has the sign of `x − 1` on the upper half plane. -/
theorem omegaML_im_sign (M L x : ℝ) (hM : 0 < M) (hL : 0 < L) (hx0 : 0 < x) (hx1 : x ≠ 1) :
    ∃ r : ℝ, 0 < r ∧ ∀ ζ : ℂ, 0 < ζ.im → ‖ζ - x‖ < r →
      ((x < 1 → (omegaML M L ζ).im < 0) ∧ (1 < x → 0 < (omegaML M L ζ).im)) := by
  have hk : 0 < L / M := div_pos hL hM
  set κ := L / M with hκ
  set dω : ℂ → ℂ := fun z => (L : ℂ) * (z - 1) / (z * (z + (κ : ℂ))) with hdω
  have hxk : 0 < x * (x + κ) := by positivity
  have hdωc : ContinuousAt dω (x : ℂ) := by
    refine ContinuousAt.div (by fun_prop) (by fun_prop) ?_
    have : (x : ℂ) * ((x : ℂ) + κ) = ((x * (x + κ) : ℝ) : ℂ) := by push_cast; ring
    rw [this]
    exact_mod_cast hxk.ne'
  have hreal : dω (x : ℂ) = ((L * (x - 1) / (x * (x + κ)) : ℝ) : ℂ) := by
    simp only [hdω]; push_cast; ring
  have hpos : 0 < (x - 1) * (dω (x : ℂ)).re := by
    rw [hreal, Complex.ofReal_re]
    have : 0 < (x - 1) ^ 2 := by
      have : x - 1 ≠ 0 := sub_ne_zero.2 hx1
      positivity
    have e : (x - 1) * (L * (x - 1) / (x * (x + κ))) = L * (x - 1) ^ 2 / (x * (x + κ)) := by ring
    rw [e]; positivity
  have hcont : ContinuousAt (fun z : ℂ => (x - 1) * (dω z).re) (x : ℂ) :=
    (Complex.continuous_re.continuousAt.comp hdωc).const_mul _
  obtain ⟨ε, hε, hεP⟩ := Metric.eventually_nhds_iff.1 (hcont.eventually (lt_mem_nhds hpos))
  refine ⟨min ε x, lt_min hε hx0, ?_⟩
  intro ζ hζ hdist
  have hdε : ‖ζ - x‖ < ε := lt_of_lt_of_le hdist (min_le_left _ _)
  have hdx : ‖ζ - x‖ < x := lt_of_lt_of_le hdist (min_le_right _ _)
  set a := ζ.re with ha
  set b := ζ.im with hb
  have hre : |a - x| < x := by
    have := Complex.abs_re_le_norm (ζ - x)
    simp only [Complex.sub_re, Complex.ofReal_re] at this
    linarith
  have ha0 : 0 < a := by have := (abs_lt.1 hre).1; linarith
  set c : ℝ → ℂ := fun t => (a : ℂ) + (t : ℂ) * Complex.I with hc
  have hcH : ∀ t : ℝ, 0 ≤ t → c t ∈ Hbar M L := by
    intro t ht
    refine ⟨by simp [hc, ht], ?_, ?_⟩
    · intro h
      have := congrArg Complex.re h
      simp [hc] at this
      linarith
    · intro h
      have := congrArg Complex.re h
      simp [hc] at this
      linarith
  set φ : ℝ → ℝ := fun t => (omegaML M L (c t)).im with hφ
  have hcc : Continuous c := by fun_prop
  have hφc : ContinuousOn φ (Icc 0 b) := by
    have h1 : ContinuousOn (fun t : ℝ => omegaML M L (c t)) (Icc 0 b) :=
      (omegaML_continuousOn M L).comp hcc.continuousOn (fun t ht => hcH t ht.1)
    exact Complex.continuous_im.comp_continuousOn h1
  have hφd : ∀ t ∈ Ioo 0 b, HasDerivAt φ ((dω (c t)).re) t := by
    intro t ht
    have hcd : HasDerivAt c Complex.I t := by
      have h1 : HasDerivAt (fun y : ℝ => ((y : ℝ) : ℂ)) 1 t := by
        simpa using (hasDerivAt_id t).ofReal_comp
      have h2 : HasDerivAt c (1 * Complex.I) t := (h1.mul_const Complex.I).const_add (a : ℂ)
      exact h2.congr_deriv (one_mul _)
    have hcim : 0 < (c t).im := by simpa [hc] using ht.1
    have h1 := (omegaML_hasDerivAt M L hM hL hcim).scomp t hcd
    have h2 := Complex.imCLM.hasFDerivAt.comp_hasDerivAt t h1
    have key : ∀ d : ℂ, Complex.imCLM (Complex.I • d) = d.re := by intro d; simp
    refine h2.congr_deriv ?_
    rw [key]
  have hb0 : 0 < b := hζ
  obtain ⟨τ, hτ, hτe⟩ := exists_hasDerivAt_eq_slope φ (fun t => (dω (c t)).re) hb0 hφc hφd
  have hφ0 : φ 0 = 0 := by
    simp only [hφ, hc]
    have : (a : ℂ) + ((0 : ℝ) : ℂ) * Complex.I = ((a : ℝ) : ℂ) := by simp
    rw [this]
    exact omegaML_im_slit M L a hM hL ha0.le
  have hφb : φ b = (omegaML M L ζ).im := by
    simp only [hφ, hc]
    congr 2
    apply Complex.ext <;> simp [ha, hb]
  have hnear : dist (c τ) (x : ℂ) < ε := by
    rw [dist_eq_norm]
    refine lt_of_le_of_lt ?_ hdε
    have e1 : (c τ - x).re = a - x := by simp [hc]
    have e2 : (c τ - x).im = τ := by simp [hc]
    have e3 : (ζ - x).re = a - x := by simp [ha]
    have e4 : (ζ - x).im = b := by simp [hb]
    have hτb : τ ≤ b := hτ.2.le
    have hτ0 : 0 ≤ τ := hτ.1.le
    rw [← sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)]
    rw [Complex.sq_norm, Complex.sq_norm, Complex.normSq_apply, Complex.normSq_apply, e1, e2, e3, e4]
    nlinarith
  have hsgn := hεP hnear
  have hder : (dω (c τ)).re = (φ b - φ 0) / (b - 0) := hτe
  rw [hφ0, sub_zero, sub_zero, hφb] at hder
  have hfin : (omegaML M L ζ).im = b * (dω (c τ)).re := by
    rw [hder]; field_simp
  constructor
  · intro hx
    have : (dω (c τ)).re < 0 := by
      by_contra hcon
      rw [not_lt] at hcon
      have := mul_nonpos_of_nonpos_of_nonneg (by linarith : x - 1 ≤ 0) hcon
      linarith
    rw [hfin]; exact mul_neg_of_pos_of_neg hb0 this
  · intro hx
    have : 0 < (dω (c τ)).re := by
      by_contra hcon
      rw [not_lt] at hcon
      have := mul_nonpos_of_nonneg_of_nonpos (by linarith : 0 ≤ x - 1) hcon
      linarith
    rw [hfin]; exact mul_pos hb0 this

end DSS.Strip
