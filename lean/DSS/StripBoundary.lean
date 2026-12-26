import DSS.StripMap

/-!
# Step 0, boundary values: ω on the closed half plane (#1329, leanstrip)

`ω = omegaML M L` (see `DSS/StripMap.lean`) is continuous on the closed upper half plane without `0` and `−κ`
(`Hbar`), by the continuity of `Complex.log` inside `0 ≤ Im`.  On the real axis it takes the values

* `ζ < −κ`: `Im ω = Lπ` (the top line), `ζ ∈ (−κ, 0)`: `Im ω = −Mπ` (the bottom line),
* `ζ > 0`: `Im ω = 0` (the slit), `Re ω = Fre ζ ≥ 0`, `Fre 1 = 0`, `Fre` strictly decreasing on `(0, 1]` (the lower
  side of the slit) and strictly increasing on `[1, ∞)` (the upper side).

`omegaML_injOn_Dset`: `ω` is one to one on the upper half plane together with the three real pieces and one side of the slit
(`Dset`).  `omegaML_preimage_bound`: a bounded value of `ω` on `Hbar` bounds `ζ` and `ζ + κ` away from `0` and `ζ` from `∞`
(properness).  `inv_continuousOn`: the inverse on such a set is continuous, by compactness.  `omegaML_im_sign`: near
`x ∈ (0, 1)` (`x > 1`) `Im ω` is negative (positive) in the upper half plane, so a limit of points above the slit is on its
upper side.  The extensions are `Zup` (on `Yup`, the closed upper channel without the tip: `ζ ≥ 1` on the upper side of the
slit), `Zlo` (on `Ylo`: `0 < ζ ≤ 1` on the lower side) and `Zst` (on `Yst`, the closed strip without the slit): each is
continuous, a right inverse of `ω`, holomorphic on the open strip, real exactly off the open strip (`Zup_package`,
`Zlo_package`, `Zst_package`), one to one (`Z_injOn`), with the boundary values in the intervals of the note
(`boundary_values`).  Nothing here is a hypothesis.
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

theorem upper_mem_Hbar (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) : ζ ∈ Hbar M L := by
  have hk : 0 < L / M := div_pos hL hM
  refine ⟨hζ.le, fun h => ?_, fun h => ?_⟩
  · rw [h] at hζ; simp at hζ
  · have := congrArg Complex.im h
    simp at this
    linarith

theorem omegaML_compact_preimage (M L R0 : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ A : Set ℂ, IsCompact A ∧ A ⊆ Hbar M L ∧
      ∀ ζ ∈ Hbar M L, ‖omegaML M L ζ‖ ≤ R0 → ζ ∈ A := by
  obtain ⟨ε, R, hε, hεR, hbd⟩ := omegaML_preimage_bound M L R0 hM hL
  set A : Set ℂ := {ζ | 0 ≤ ζ.im ∧ ε ≤ ‖ζ‖ ∧ ε ≤ ‖ζ + ((L / M : ℝ) : ℂ)‖ ∧ ‖ζ‖ ≤ R} with hA
  refine ⟨A, ?_, ?_, ?_⟩
  · refine Metric.isCompact_of_isClosed_isBounded ?_ ?_
    · have h1 : IsClosed {ζ : ℂ | 0 ≤ ζ.im} := isClosed_le continuous_const Complex.continuous_im
      have h2 : IsClosed {ζ : ℂ | ε ≤ ‖ζ‖} := isClosed_le continuous_const continuous_norm
      have h3 : IsClosed {ζ : ℂ | ε ≤ ‖ζ + ((L / M : ℝ) : ℂ)‖} :=
        isClosed_le continuous_const (continuous_norm.comp (continuous_id.add continuous_const))
      have h4 : IsClosed {ζ : ℂ | ‖ζ‖ ≤ R} := isClosed_le continuous_norm continuous_const
      exact h1.inter (h2.inter (h3.inter h4))
    · exact (Metric.isBounded_closedBall (x := (0 : ℂ)) (r := R)).subset
        (fun ζ hζ => by simpa using hζ.2.2.2)
  · intro ζ hζ
    exact ⟨hζ.1, norm_pos_iff.1 (lt_of_lt_of_le hε hζ.2.1), norm_pos_iff.1 (lt_of_lt_of_le hε hζ.2.2.1)⟩
  · intro ζ hζ hω
    obtain ⟨him, hz0, hzk⟩ := hζ
    obtain ⟨h1, h2, h3⟩ := hbd ζ hz0 hzk hω
    exact ⟨him, h1, h2, h3⟩

/-- The inverse of `ω` on a set `D` of the closed half plane is continuous on `Y` when `ω` is one to one on `D`,
every `w ∈ Y` has a preimage in `D`, and no preimage of a point of `Y` in `Hbar` is a limit of points of
`D` with values in `Y` unless it is in `D`. -/
theorem inv_continuousOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (D Y : Set ℂ) (hD : D ⊆ Hbar M L)
    (hinj : InjOn (omegaML M L) D) (hY : ∀ w ∈ Y, ∃ ζ ∈ D, omegaML M L ζ = w)
    (hcl : ∀ ζ ∈ Hbar M L, omegaML M L ζ ∈ Y → ζ ∈ closure (D ∩ omegaML M L ⁻¹' Y) → ζ ∈ D) :
    ContinuousOn (Function.invFunOn (omegaML M L) D) Y := by
  intro w0 hw0
  set Zd := Function.invFunOn (omegaML M L) D with hZd
  have hZmem : ∀ w ∈ Y, Zd w ∈ D := fun w hw => Function.invFunOn_mem (hY w hw)
  have hZeq : ∀ w ∈ Y, omegaML M L (Zd w) = w := fun w hw => Function.invFunOn_eq (hY w hw)
  obtain ⟨A, hAc, hAH, hA⟩ := omegaML_compact_preimage M L (‖w0‖ + 1) hM hL
  set S' : Set ℂ := Y ∩ Metric.closedBall w0 1 with hS'
  have hmem : ∀ᶠ w in 𝓝[S'] w0, Zd w ∈ A := by
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hwY : w ∈ Y := hw.1
    have hnorm : ‖omegaML M L (Zd w)‖ ≤ ‖w0‖ + 1 := by
      rw [hZeq w hwY]
      have h1 := hw.2
      rw [Metric.mem_closedBall, dist_eq_norm] at h1
      calc ‖w‖ = ‖w0 + (w - w0)‖ := by ring_nf
        _ ≤ ‖w0‖ + ‖w - w0‖ := norm_add_le _ _
        _ ≤ _ := by linarith
    exact hA _ (hD (hZmem w hwY)) hnorm
  have hmain : Tendsto Zd (𝓝[S'] w0) (𝓝 (Zd w0)) := by
    refine hAc.tendsto_nhds_of_unique_mapClusterPt hmem ?_
    intro ζs hζsA hcl'
    have hζsH : ζs ∈ Hbar M L := hAH hζsA
    have hωeq : omegaML M L ζs = w0 := by
      by_contra hne
      have hδ : 0 < ‖omegaML M L ζs - w0‖ := norm_pos_iff.2 (sub_ne_zero.2 hne)
      set δ := ‖omegaML M L ζs - w0‖ with hδdef
      have hct := (omegaML_continuousOn M L) ζs hζsH
      obtain ⟨ρ, hρ, hρP⟩ := Metric.continuousWithinAt_iff.1 hct (δ / 3) (by positivity)
      have hfreq := (mapClusterPt_iff_frequently.1 hcl') (Metric.ball ζs ρ) (Metric.ball_mem_nhds _ hρ)
      have hev : ∀ᶠ w in 𝓝[S'] w0, w ∈ Metric.ball w0 (δ / 3) ∧ w ∈ Y := by
        filter_upwards [nhdsWithin_le_nhds (Metric.ball_mem_nhds w0 (by positivity : 0 < δ / 3)),
          self_mem_nhdsWithin] with w h1 h2
        exact ⟨h1, h2.1⟩
      obtain ⟨w, hw1, hw2⟩ := (hfreq.and_eventually hev).exists
      have h1 := hρP (hD (hZmem w hw2.2)) hw1
      rw [hZeq w hw2.2] at h1
      have h2 := hw2.1
      rw [Metric.mem_ball] at h2
      have h3 : dist (omegaML M L ζs) w0 < δ := by
        calc dist (omegaML M L ζs) w0 ≤ dist (omegaML M L ζs) w + dist w w0 := dist_triangle _ _ _
          _ < δ / 3 + δ / 3 := by rw [dist_comm (omegaML M L ζs) w]; exact add_lt_add h1 h2
          _ < δ := by linarith
      rw [dist_eq_norm] at h3
      exact lt_irrefl _ h3
    have hclos : ζs ∈ closure (D ∩ omegaML M L ⁻¹' Y) := by
      rw [mem_closure_iff_nhds]
      intro V hV
      have hfreq := (mapClusterPt_iff_frequently.1 hcl') V hV
      obtain ⟨w, hwV, hwY⟩ := (hfreq.and_eventually
        (eventually_mem_nhdsWithin.mono fun w h => h.1)).exists
      refine ⟨Zd w, hwV, hZmem w hwY, ?_⟩
      show omegaML M L (Zd w) ∈ Y
      rw [hZeq w hwY]; exact hwY
    have hζD : ζs ∈ D := hcl ζs hζsH (by rw [hωeq]; exact hw0) hclos
    exact hinj hζD (hZmem w0 hw0) (by rw [hωeq, hZeq w0 hw0])
  have : ContinuousWithinAt Zd S' w0 := hmain
  exact (continuousWithinAt_inter (Metric.closedBall_mem_nhds w0 one_pos)).1 this

/-- A limit point of the preimages of a sequence in the slit strip: `ζ_k = Z(w_k)` has a subsequence tending to
a point `ζ*` of `Hbar` with `ω(ζ*) = lim w_k`. -/
theorem exists_boundary_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) (w : ℂ) (wk : ℕ → ℂ)
    (hwk : ∀ k, wk k ∈ stripSet M L) (hlim : Tendsto wk atTop (𝓝 w)) :
    ∃ ζs ∈ Hbar M L, omegaML M L ζs = w ∧ ∀ ρ : ℝ, 0 < ρ → ∃ k, ‖Z (wk k) - ζs‖ < ρ := by
  obtain ⟨A, hAc, hAH, hA⟩ := omegaML_compact_preimage M L (‖w‖ + 1) hM hL
  obtain ⟨N0, hN0⟩ : ∃ N0 : ℕ, ∀ k ≥ N0, ‖wk k‖ ≤ ‖w‖ + 1 := by
    obtain ⟨N0, hN0⟩ := eventually_atTop.1 (hlim.eventually (Metric.closedBall_mem_nhds w one_pos))
    refine ⟨N0, fun k hk => ?_⟩
    have h1 := hN0 k hk
    rw [dist_eq_norm] at h1
    calc ‖wk k‖ = ‖w + (wk k - w)‖ := by ring_nf
      _ ≤ ‖w‖ + ‖wk k - w‖ := norm_add_le _ _
      _ ≤ _ := by linarith
  have hmemA : ∀ n : ℕ, Z (wk (n + N0)) ∈ A := by
    intro n
    have hs := hZ _ (hwk (n + N0))
    exact hA _ (upper_mem_Hbar M L hM hL hs.1) (by rw [hs.2]; exact hN0 _ (by omega))
  obtain ⟨ζs, hζsA, φ, hφ, hlimφ⟩ := hAc.tendsto_subseq hmemA
  have hH : ∀ n : ℕ, Z (wk (φ n + N0)) ∈ Hbar M L := fun n =>
    upper_mem_Hbar M L hM hL (hZ _ (hwk _)).1
  refine ⟨ζs, hAH hζsA, ?_, ?_⟩
  · have h1 : Tendsto (fun n : ℕ => omegaML M L (Z (wk (φ n + N0)))) atTop (𝓝 (omegaML M L ζs)) :=
      ((omegaML_continuousOn M L) ζs (hAH hζsA)).tendsto.comp
        (tendsto_nhdsWithin_iff.2 ⟨hlimφ, Filter.Eventually.of_forall hH⟩)
    have h2 : Tendsto (fun n : ℕ => wk (φ n + N0)) atTop (𝓝 w) :=
      hlim.comp (tendsto_atTop_mono (fun n => Nat.le_add_right _ _) hφ.tendsto_atTop)
    have h3 : (fun n : ℕ => omegaML M L (Z (wk (φ n + N0)))) = fun n : ℕ => wk (φ n + N0) := by
      funext n; exact (hZ _ (hwk _)).2
    rw [h3] at h1
    exact tendsto_nhds_unique h1 h2
  · intro ρ hρ
    obtain ⟨n, hn⟩ := (hlimφ.eventually (Metric.ball_mem_nhds ζs hρ)).exists
    exact ⟨φ n + N0, by simpa [dist_eq_norm] using hn⟩

/-- The points `w + σ (C/(k+1)) i` approach `w` along a vertical line. -/
noncomputable def approach (w : ℂ) (σ C : ℝ) (k : ℕ) : ℂ :=
  w + ((σ * (C / ((k + 1 : ℕ) : ℝ)) : ℝ) : ℂ) * Complex.I

theorem approach_tendsto (w : ℂ) (σ C : ℝ) : Tendsto (approach w σ C) atTop (𝓝 w) := by
  have h : Tendsto (fun k : ℕ => C / ((k + 1 : ℕ) : ℝ)) atTop (𝓝 0) :=
    (tendsto_const_div_atTop_nhds_zero_nat C).comp (tendsto_add_atTop_nat 1)
  have h2 : Tendsto (fun k : ℕ => ((σ * (C / ((k + 1 : ℕ) : ℝ)) : ℝ) : ℂ) * Complex.I) atTop
      (𝓝 (((σ * 0 : ℝ) : ℂ) * Complex.I)) :=
    (((Complex.continuous_ofReal.tendsto _).comp (h.const_mul σ)).mul_const Complex.I)
  have h3 := (tendsto_const_nhds (x := w)).add h2
  have e : w + ((σ * 0 : ℝ) : ℂ) * Complex.I = w := by simp
  rw [e] at h3
  exact h3

theorem approach_im (w : ℂ) (σ C : ℝ) (k : ℕ) :
    (approach w σ C k).im = w.im + σ * (C / ((k + 1 : ℕ) : ℝ)) := by
  unfold approach
  simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re,
    Complex.I_im]
  ring

theorem approach_pos (C : ℝ) (hC : 0 < C) (k : ℕ) : 0 < C / ((k + 1 : ℕ) : ℝ) :=
  div_pos hC (by positivity)

theorem approach_le (C : ℝ) (hC : 0 < C) (k : ℕ) : C / ((k + 1 : ℕ) : ℝ) ≤ C := by
  rw [div_le_iff₀ (by positivity)]
  have : (1 : ℝ) ≤ ((k + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.succ_le_succ (Nat.zero_le k)
  nlinarith

theorem real_classify (M L : ℝ) {ζ : ℂ} (hζ : ζ ∈ Hbar M L) (him : ζ.im = 0) :
    ∃ x : ℝ, ζ = (x : ℂ) ∧ (x < -(L / M) ∨ (-(L / M) < x ∧ x < 0) ∨ 0 < x) := by
  obtain ⟨-, hz, hk⟩ := hζ
  refine ⟨ζ.re, Complex.ext (by simp) (by simp [him]), ?_⟩
  have hx0 : ζ.re ≠ 0 := by
    intro h; apply hz; apply Complex.ext <;> simp [h, him]
  have hxk : ζ.re + L / M ≠ 0 := by
    intro h; apply hk; apply Complex.ext <;> simp [h, him]
  rcases lt_trichotomy ζ.re 0 with h | h | h
  · rcases lt_or_gt_of_ne (show ζ.re ≠ -(L / M) by intro h'; apply hxk; linarith) with h' | h'
    · exact Or.inl h'
    · exact Or.inr (Or.inl ⟨h', h⟩)
  · exact absurd h hx0
  · exact Or.inr (Or.inr h)

theorem top_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = L * π) :
    ∃ x : ℝ, x < -(L / M) ∧ omegaML M L (x : ℂ) = w := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hmem : ∀ k, approach w (-1) (L * π / 2) k ∈ stripSet M L := by
    intro k
    have h1 := approach_pos (L * π / 2) (by positivity) k
    have h2 := approach_le (L * π / 2) (by positivity) k
    have him := approach_im w (-1) (L * π / 2) k
    refine ⟨⟨?_, ?_⟩, fun h => ?_⟩
    · rw [him]; linarith
    · rw [him]; linarith
    · have := h.1; rw [him] at this; linarith
  obtain ⟨ζs, hζH, hζw, -⟩ := exists_boundary_preimage M L hM hL Z hZ w _ hmem (approach_tendsto w (-1) _)
  by_cases hpos : 0 < ζs.im
  · exfalso
    have : omegaML M L ζs ∈ stripSet M L := by
      rw [← omegaML_image M L hM hL]; exact ⟨ζs, hpos, rfl⟩
    rw [hζw] at this
    have := this.1.2
    linarith
  · have him : ζs.im = 0 := le_antisymm (not_lt.1 hpos) hζH.1
    obtain ⟨x, rfl, hx⟩ := real_classify M L hζH him
    rcases hx with hx | hx | hx
    · exact ⟨x, hx, hζw⟩
    · exfalso
      have := omegaML_im_bot M L x hx.1 hx.2
      rw [hζw, hw] at this; linarith
    · exfalso
      have := omegaML_im_slit M L x hM hL hx.le
      rw [hζw, hw] at this; linarith

theorem bot_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = -(M * π)) :
    ∃ x : ℝ, -(L / M) < x ∧ x < 0 ∧ omegaML M L (x : ℂ) = w := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hmem : ∀ k, approach w 1 (M * π / 2) k ∈ stripSet M L := by
    intro k
    have h1 := approach_pos (M * π / 2) (by positivity) k
    have h2 := approach_le (M * π / 2) (by positivity) k
    have him := approach_im w 1 (M * π / 2) k
    refine ⟨⟨?_, ?_⟩, fun h => ?_⟩
    · rw [him]; linarith
    · rw [him]; linarith
    · have := h.1; rw [him] at this; linarith
  obtain ⟨ζs, hζH, hζw, -⟩ := exists_boundary_preimage M L hM hL Z hZ w _ hmem (approach_tendsto w 1 _)
  by_cases hpos : 0 < ζs.im
  · exfalso
    have : omegaML M L ζs ∈ stripSet M L := by
      rw [← omegaML_image M L hM hL]; exact ⟨ζs, hpos, rfl⟩
    rw [hζw] at this
    have := this.1.1
    linarith
  · have him : ζs.im = 0 := le_antisymm (not_lt.1 hpos) hζH.1
    obtain ⟨x, rfl, hx⟩ := real_classify M L hζH him
    rcases hx with hx | hx | hx
    · exfalso
      have := omegaML_im_top M L x hM hL hx
      rw [hζw, hw] at this; linarith
    · exact ⟨x, hx.1, hx.2, hζw⟩
    · exfalso
      have := omegaML_im_slit M L x hM hL hx.le
      rw [hζw, hw] at this; linarith

theorem slit_up_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = 0)
    (hx : 0 < w.re) : ∃ x : ℝ, 1 ≤ x ∧ omegaML M L (x : ℂ) = w := by
  have hLπ : 0 < L * π := by positivity
  have hMπ' : 0 < M * π := by positivity
  have hmem : ∀ k, approach w 1 (L * π / 2) k ∈ stripSet M L := by
    intro k
    have h1 := approach_pos (L * π / 2) (by positivity) k
    have h2 := approach_le (L * π / 2) (by positivity) k
    have him := approach_im w 1 (L * π / 2) k
    have hMπ : 0 < M * π := by positivity
    refine ⟨⟨?_, ?_⟩, fun h => ?_⟩
    · rw [him]; linarith
    · rw [him]; linarith
    · have := h.1; rw [him] at this; linarith
  obtain ⟨ζs, hζH, hζw, hnear⟩ :=
    exists_boundary_preimage M L hM hL Z hZ w _ hmem (approach_tendsto w 1 _)
  by_cases hpos : 0 < ζs.im
  · exfalso
    have : omegaML M L ζs ∈ stripSet M L := by
      rw [← omegaML_image M L hM hL]; exact ⟨ζs, hpos, rfl⟩
    rw [hζw] at this
    exact this.2 ⟨hw, hx.le⟩
  · have him : ζs.im = 0 := le_antisymm (not_lt.1 hpos) hζH.1
    obtain ⟨x, rfl, hxc⟩ := real_classify M L hζH him
    rcases hxc with hxc | hxc | hxc
    · exfalso
      have := omegaML_im_top M L x hM hL hxc
      rw [hζw, hw] at this; linarith
    · exfalso
      have := omegaML_im_bot M L x hxc.1 hxc.2
      rw [hζw, hw] at this; linarith
    · refine ⟨x, ?_, hζw⟩
      by_contra hlt
      rw [not_le] at hlt
      obtain ⟨r, hr, hrP⟩ := omegaML_im_sign M L x hM hL hxc hlt.ne
      obtain ⟨k, hk⟩ := hnear r hr
      have hs := hZ _ (hmem k)
      have h1 := (hrP _ hs.1 hk).1 hlt
      rw [hs.2, approach_im, hw] at h1
      have := approach_pos (L * π / 2) (by positivity) k
      linarith

theorem slit_down_preimage (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Z : ℂ → ℂ)
    (hZ : ∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) {w : ℂ} (hw : w.im = 0)
    (hx : 0 < w.re) : ∃ x : ℝ, 0 < x ∧ x ≤ 1 ∧ omegaML M L (x : ℂ) = w := by
  have hMπ : 0 < M * π := by positivity
  have hLπ' : 0 < L * π := by positivity
  have hmem : ∀ k, approach w (-1) (M * π / 2) k ∈ stripSet M L := by
    intro k
    have h1 := approach_pos (M * π / 2) (by positivity) k
    have h2 := approach_le (M * π / 2) (by positivity) k
    have him := approach_im w (-1) (M * π / 2) k
    have hLπ : 0 < L * π := by positivity
    refine ⟨⟨?_, ?_⟩, fun h => ?_⟩
    · rw [him]; linarith
    · rw [him]; linarith
    · have := h.1; rw [him] at this; linarith
  obtain ⟨ζs, hζH, hζw, hnear⟩ :=
    exists_boundary_preimage M L hM hL Z hZ w _ hmem (approach_tendsto w (-1) _)
  by_cases hpos : 0 < ζs.im
  · exfalso
    have : omegaML M L ζs ∈ stripSet M L := by
      rw [← omegaML_image M L hM hL]; exact ⟨ζs, hpos, rfl⟩
    rw [hζw] at this
    exact this.2 ⟨hw, hx.le⟩
  · have him : ζs.im = 0 := le_antisymm (not_lt.1 hpos) hζH.1
    obtain ⟨x, rfl, hxc⟩ := real_classify M L hζH him
    rcases hxc with hxc | hxc | hxc
    · exfalso
      have := omegaML_im_top M L x hM hL hxc
      rw [hζw, hw] at this; linarith
    · exfalso
      have := omegaML_im_bot M L x hxc.1 hxc.2
      rw [hζw, hw] at this; linarith
    · refine ⟨x, hxc, ?_, hζw⟩
      by_contra hlt
      rw [not_le] at hlt
      obtain ⟨r, hr, hrP⟩ := omegaML_im_sign M L x hM hL hxc hlt.ne'
      obtain ⟨k, hk⟩ := hnear r hr
      have hs := hZ _ (hmem k)
      have h1 := (hrP _ hs.1 hk).2 hlt
      rw [hs.2, approach_im, hw] at h1
      have := approach_pos (M * π / 2) (by positivity) k
      linarith

theorem Dset_subset_Hbar (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0) :
    Dset M L Q ⊆ Hbar M L := by
  have hk : 0 < L / M := div_pos hL hM
  rintro ζ (hζ | ⟨x, hx, rfl⟩)
  · exact upper_mem_Hbar M L hM hL hζ
  · show (x : ℂ) ∈ Hbar M L
    have h : x ≠ 0 ∧ x + L / M ≠ 0 := by
      rcases hx with (hx | hx) | hx
      · have hx' : x < -(L / M) := hx
        exact ⟨by linarith, by linarith⟩
      · exact ⟨by linarith [hx.2], by linarith [hx.1]⟩
      · have := hQ hx
        exact ⟨this.ne', by have : (0 : ℝ) < x := this; linarith⟩
    refine ⟨by simp, ?_, ?_⟩
    · exact_mod_cast h.1
    · have : ((x : ℂ) + ((L / M : ℝ) : ℂ)) = ((x + L / M : ℝ) : ℂ) := by push_cast; ring
      rw [this]; exact_mod_cast h.2

/-- The common package of the three inverses: continuity, values, the side of the real axis, holomorphy. -/
theorem inv_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (Q : Set ℝ) (hQ : Q ⊆ Ioi 0)
    (hQi : InjOn (Fre M L) Q) (Y : Set ℂ)
    (hY : ∀ w ∈ Y, ∃ ζ ∈ Dset M L Q, omegaML M L ζ = w)
    (hcl : ∀ ζ ∈ Hbar M L, omegaML M L ζ ∈ Y → ζ ∈ closure (Dset M L Q ∩ omegaML M L ⁻¹' Y) →
      ζ ∈ Dset M L Q) :
    ContinuousOn (Function.invFunOn (omegaML M L) (Dset M L Q)) Y ∧
    (∀ w ∈ Y, Function.invFunOn (omegaML M L) (Dset M L Q) w ∈ Hbar M L ∧
      omegaML M L (Function.invFunOn (omegaML M L) (Dset M L Q) w) = w ∧
      (w ∈ stripSet M L → 0 < (Function.invFunOn (omegaML M L) (Dset M L Q) w).im) ∧
      (w ∉ stripSet M L → (Function.invFunOn (omegaML M L) (Dset M L Q) w).im = 0) ∧
      Function.invFunOn (omegaML M L) (Dset M L Q) w ∈ Dset M L Q) ∧
    DifferentiableOn ℂ (Function.invFunOn (omegaML M L) (Dset M L Q)) (stripSet M L ∩ Y) := by
  have hDH := Dset_subset_Hbar M L hM hL Q hQ
  have hinj := omegaML_injOn_Dset M L hM hL Q hQ hQi
  set Zd := Function.invFunOn (omegaML M L) (Dset M L Q) with hZd
  have hZmem : ∀ w ∈ Y, Zd w ∈ Dset M L Q := fun w hw => Function.invFunOn_mem (hY w hw)
  have hZeq : ∀ w ∈ Y, omegaML M L (Zd w) = w := fun w hw => Function.invFunOn_eq (hY w hw)
  have hspec : ∀ w ∈ Y, Zd w ∈ Hbar M L ∧ omegaML M L (Zd w) = w ∧
      (w ∈ stripSet M L → 0 < (Zd w).im) ∧ (w ∉ stripSet M L → (Zd w).im = 0) ∧
      Zd w ∈ Dset M L Q := by
    intro w hw
    refine ⟨hDH (hZmem w hw), hZeq w hw, ?_, ?_, hZmem w hw⟩
    · intro hS
      rcases hZmem w hw with hpos | ⟨x, hx, hxe⟩
      · exact hpos
      · exfalso
        have h1 := real_value_not_in_strip M L hM hL Q hQ hx
        have h2 : omegaML M L (x : ℂ) = w := by
          have := hZeq w hw
          rw [← hxe] at this
          exact this
        exact h1 (by rw [h2]; exact hS)
    · intro hS
      by_contra hne
      have hpos : 0 < (Zd w).im := lt_of_le_of_ne (hDH (hZmem w hw)).1 (Ne.symm hne)
      apply hS
      rw [← hZeq w hw, ← omegaML_image M L hM hL]
      exact ⟨Zd w, hpos, rfl⟩
  refine ⟨(inv_continuousOn M L hM hL _ Y hDH hinj hY hcl), hspec, ?_⟩
  obtain ⟨Z, hZdiff, hZ, -, -⟩ := omegaML_inverse M L hM hL
  refine (hZdiff.mono inter_subset_left).congr (fun w hw => ?_)
  have h1 := hspec w hw.2
  have h2 := hZ w hw.1
  exact hinj (Or.inl (h1.2.2.1 hw.1)) (Or.inl h2.1) (by rw [h1.2.1, h2.2])

def Yup (L : ℝ) : Set ℂ := {w : ℂ | 0 ≤ w.im ∧ w.im ≤ L * π ∧ w ≠ 0}
def Ylo (M : ℝ) : Set ℂ := {w : ℂ | -(M * π) ≤ w.im ∧ w.im ≤ 0 ∧ w ≠ 0}
def Yst (M L : ℝ) : Set ℂ := {w : ℂ | -(M * π) ≤ w.im ∧ w.im ≤ L * π ∧ ¬(w.im = 0 ∧ 0 ≤ w.re)}

/-- The inverse, from above the slit (`ζ ≥ 1` on its upper side). -/
noncomputable def Zup (M L : ℝ) : ℂ → ℂ := Function.invFunOn (omegaML M L) (Dset M L (Ici 1))
/-- The inverse, from below the slit (`0 < ζ ≤ 1` on its lower side). -/
noncomputable def Zlo (M L : ℝ) : ℂ → ℂ := Function.invFunOn (omegaML M L) (Dset M L (Ioc 0 1))
/-- The inverse on the closed strip without the slit. -/
noncomputable def Zst (M L : ℝ) : ℂ → ℂ := Function.invFunOn (omegaML M L) (Dset M L ∅)

theorem not_mem_strip (M L : ℝ) {w : ℂ} (hw : w ∉ stripSet M L) :
    w.im ≤ -(M * π) ∨ L * π ≤ w.im ∨ (w.im = 0 ∧ 0 ≤ w.re) := by
  by_contra h
  push Not at h
  exact hw ⟨⟨h.1, h.2.1⟩, fun hh => absurd hh.2 (not_le.2 (h.2.2 hh.1))⟩

theorem Zup_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ContinuousOn (Zup M L) (Yup L) ∧
    (∀ w ∈ Yup L, Zup M L w ∈ Hbar M L ∧ omegaML M L (Zup M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zup M L w).im) ∧ (w ∉ stripSet M L → (Zup M L w).im = 0) ∧
      Zup M L w ∈ Dset M L (Ici 1)) ∧
    DifferentiableOn ℂ (Zup M L) (stripSet M L ∩ Yup L) := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  obtain ⟨Z, -, hZ, -, -⟩ := omegaML_inverse M L hM hL
  refine inv_package M L hM hL (Ici 1) (fun x (hx : x ∈ Ici (1 : ℝ)) => show (0 : ℝ) < x from lt_of_lt_of_le one_pos hx)
    (Fre_strictMonoOn_Ici M L hM hL).injOn (Yup L) ?_ ?_
  · rintro w ⟨h0, h1, hw0⟩
    by_cases hS : w ∈ stripSet M L
    · obtain ⟨ζ, hζ, hωζ⟩ : w ∈ omegaML M L '' {ζ : ℂ | 0 < ζ.im} := by
        rw [omegaML_image M L hM hL]; exact hS
      exact ⟨ζ, Or.inl hζ, hωζ⟩
    · rcases not_mem_strip M L hS with h | h | h
      · linarith
      · obtain ⟨x, hx, hxw⟩ := top_preimage M L hM hL Z hZ (le_antisymm h1 h)
        exact ⟨x, Or.inr ⟨x, Or.inl (Or.inl hx), rfl⟩, hxw⟩
      · have hre : 0 < w.re := by
          rcases lt_or_eq_of_le h.2 with h' | h'
          · exact h'
          · exfalso; apply hw0; apply Complex.ext <;> simp [h.1, ← h']
        obtain ⟨x, hx, hxw⟩ := slit_up_preimage M L hM hL Z hZ h.1 hre
        exact ⟨x, Or.inr ⟨x, Or.inr hx, rfl⟩, hxw⟩
  · intro ζ hζH hωY hcl
    by_cases him : 0 < ζ.im
    · exact Or.inl him
    · have him0 : ζ.im = 0 := le_antisymm (not_lt.1 him) hζH.1
      obtain ⟨x, rfl, hx⟩ := real_classify M L hζH him0
      rcases hx with hx | hx | hx
      · exact Or.inr ⟨x, Or.inl (Or.inl hx), rfl⟩
      · exact Or.inr ⟨x, Or.inl (Or.inr hx), rfl⟩
      · by_cases h1 : 1 ≤ x
        · exact Or.inr ⟨x, Or.inr h1, rfl⟩
        · exfalso
          rw [not_le] at h1
          obtain ⟨r, hr, hrP⟩ := omegaML_im_sign M L x hM hL hx h1.ne
          rw [mem_closure_iff_nhds] at hcl
          set m := min r (min x (1 - x)) with hm
          have hm0 : 0 < m := lt_min hr (lt_min hx (sub_pos.2 h1))
          have hmr : m ≤ r := min_le_left _ _
          have hmx : m ≤ x := (min_le_right _ _).trans (min_le_left _ _)
          have hm1 : m ≤ 1 - x := (min_le_right _ _).trans (min_le_right _ _)
          obtain ⟨ζ', hb, hD, hY⟩ := hcl _ (Metric.ball_mem_nhds (x : ℂ) hm0)
          rw [Metric.mem_ball, dist_eq_norm] at hb
          rcases hD with hpos | ⟨y, hy, rfl⟩
          · have h2 := (hrP ζ' hpos (lt_of_lt_of_le hb hmr)).1 h1
            have h3 : 0 ≤ (omegaML M L ζ').im := hY.1
            linarith
          · have habs : |y - x| < m := by
              have : ‖((y : ℂ) - x)‖ = |y - x| := by
                rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]
              rw [← this]; exact hb
            have hl := abs_lt.1 habs
            have hk : 0 < L / M := div_pos hL hM
            rcases hy with (hy | hy) | hy
            · have hy' : y < -(L / M) := hy
              linarith [hl.1]
            · linarith [hl.1, hy.2]
            · have : (1 : ℝ) ≤ y := hy
              linarith [hl.2]

theorem Zlo_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ContinuousOn (Zlo M L) (Ylo M) ∧
    (∀ w ∈ Ylo M, Zlo M L w ∈ Hbar M L ∧ omegaML M L (Zlo M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zlo M L w).im) ∧ (w ∉ stripSet M L → (Zlo M L w).im = 0) ∧
      Zlo M L w ∈ Dset M L (Ioc 0 1)) ∧
    DifferentiableOn ℂ (Zlo M L) (stripSet M L ∩ Ylo M) := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  obtain ⟨Z, -, hZ, -, -⟩ := omegaML_inverse M L hM hL
  refine inv_package M L hM hL (Ioc 0 1) (fun x (hx : x ∈ Ioc (0 : ℝ) 1) => hx.1)
    (Fre_strictAntiOn_Ioc M L hM hL).injOn (Ylo M) ?_ ?_
  · rintro w ⟨h0, h1, hw0⟩
    by_cases hS : w ∈ stripSet M L
    · obtain ⟨ζ, hζ, hωζ⟩ : w ∈ omegaML M L '' {ζ : ℂ | 0 < ζ.im} := by
        rw [omegaML_image M L hM hL]; exact hS
      exact ⟨ζ, Or.inl hζ, hωζ⟩
    · rcases not_mem_strip M L hS with h | h | h
      · obtain ⟨x, hx1, hx2, hxw⟩ := bot_preimage M L hM hL Z hZ (le_antisymm h h0)
        exact ⟨x, Or.inr ⟨x, Or.inl (Or.inr ⟨hx1, hx2⟩), rfl⟩, hxw⟩
      · linarith
      · have hre : 0 < w.re := by
          rcases lt_or_eq_of_le h.2 with h' | h'
          · exact h'
          · exfalso; apply hw0; apply Complex.ext <;> simp [h.1, ← h']
        obtain ⟨x, hx0, hx1, hxw⟩ := slit_down_preimage M L hM hL Z hZ h.1 hre
        exact ⟨x, Or.inr ⟨x, Or.inr ⟨hx0, hx1⟩, rfl⟩, hxw⟩
  · intro ζ hζH hωY hcl
    by_cases him : 0 < ζ.im
    · exact Or.inl him
    · have him0 : ζ.im = 0 := le_antisymm (not_lt.1 him) hζH.1
      obtain ⟨x, rfl, hx⟩ := real_classify M L hζH him0
      rcases hx with hx | hx | hx
      · exact Or.inr ⟨x, Or.inl (Or.inl hx), rfl⟩
      · exact Or.inr ⟨x, Or.inl (Or.inr hx), rfl⟩
      · by_cases h1 : x ≤ 1
        · exact Or.inr ⟨x, Or.inr ⟨hx, h1⟩, rfl⟩
        · exfalso
          rw [not_le] at h1
          obtain ⟨r, hr, hrP⟩ := omegaML_im_sign M L x hM hL hx h1.ne'
          rw [mem_closure_iff_nhds] at hcl
          set m := min r (x - 1) with hm
          have hm0 : 0 < m := lt_min hr (sub_pos.2 h1)
          have hmr : m ≤ r := min_le_left _ _
          have hm1 : m ≤ x - 1 := min_le_right _ _
          obtain ⟨ζ', hb, hD, hY⟩ := hcl _ (Metric.ball_mem_nhds (x : ℂ) hm0)
          rw [Metric.mem_ball, dist_eq_norm] at hb
          rcases hD with hpos | ⟨y, hy, rfl⟩
          · have h2 := (hrP ζ' hpos (lt_of_lt_of_le hb hmr)).2 h1
            have h3 : (omegaML M L ζ').im ≤ 0 := hY.2.1
            linarith
          · have habs : |y - x| < m := by
              have : ‖((y : ℂ) - x)‖ = |y - x| := by
                rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]
              rw [← this]; exact hb
            have hl := abs_lt.1 habs
            have hk : 0 < L / M := div_pos hL hM
            rcases hy with (hy | hy) | hy
            · have hy' : y < -(L / M) := hy
              linarith [hl.1]
            · linarith [hl.1, hy.2]
            · have : y ≤ 1 := hy.2
              linarith [hl.1]

theorem Zst_package (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ContinuousOn (Zst M L) (Yst M L) ∧
    (∀ w ∈ Yst M L, Zst M L w ∈ Hbar M L ∧ omegaML M L (Zst M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zst M L w).im) ∧ (w ∉ stripSet M L → (Zst M L w).im = 0) ∧
      Zst M L w ∈ Dset M L (∅)) ∧
    DifferentiableOn ℂ (Zst M L) (stripSet M L ∩ Yst M L) := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  obtain ⟨Z, -, hZ, -, -⟩ := omegaML_inverse M L hM hL
  refine inv_package M L hM hL ∅ (fun x (hx : x ∈ (∅ : Set ℝ)) => absurd hx (Set.notMem_empty x))
    (injOn_empty _) (Yst M L) ?_ ?_
  · rintro w ⟨h0, h1, hslit⟩
    by_cases hS : w ∈ stripSet M L
    · obtain ⟨ζ, hζ, hωζ⟩ : w ∈ omegaML M L '' {ζ : ℂ | 0 < ζ.im} := by
        rw [omegaML_image M L hM hL]; exact hS
      exact ⟨ζ, Or.inl hζ, hωζ⟩
    · rcases not_mem_strip M L hS with h | h | h
      · obtain ⟨x, hx1, hx2, hxw⟩ := bot_preimage M L hM hL Z hZ (le_antisymm h h0)
        exact ⟨x, Or.inr ⟨x, Or.inl (Or.inr ⟨hx1, hx2⟩), rfl⟩, hxw⟩
      · obtain ⟨x, hx, hxw⟩ := top_preimage M L hM hL Z hZ (le_antisymm h1 h)
        exact ⟨x, Or.inr ⟨x, Or.inl (Or.inl hx), rfl⟩, hxw⟩
      · exact absurd h hslit
  · intro ζ hζH hωY hcl
    by_cases him : 0 < ζ.im
    · exact Or.inl him
    · have him0 : ζ.im = 0 := le_antisymm (not_lt.1 him) hζH.1
      obtain ⟨x, rfl, hx⟩ := real_classify M L hζH him0
      rcases hx with hx | hx | hx
      · exact Or.inr ⟨x, Or.inl (Or.inl hx), rfl⟩
      · exact Or.inr ⟨x, Or.inl (Or.inr hx), rfl⟩
      · exfalso
        apply hωY.2.2
        exact ⟨omegaML_im_slit M L x hM hL hx.le, by rw [omegaML_re_real]; exact Fre_nonneg M L x hM hL hx⟩

/-- The extensions are one to one (they are right inverses of `ω`). -/
theorem Z_injOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    InjOn (Zup M L) (Yup L) ∧ InjOn (Zlo M L) (Ylo M) ∧ InjOn (Zst M L) (Yst M L) := by
  refine ⟨fun w1 h1 w2 h2 h => ?_, fun w1 h1 w2 h2 h => ?_, fun w1 h1 w2 h2 h => ?_⟩
  · have e1 := ((Zup_package M L hM hL).2.1 w1 h1).2.1
    have e2 := ((Zup_package M L hM hL).2.1 w2 h2).2.1
    rw [← e1, ← e2, h]
  · have e1 := ((Zlo_package M L hM hL).2.1 w1 h1).2.1
    have e2 := ((Zlo_package M L hM hL).2.1 w2 h2).2.1
    rw [← e1, ← e2, h]
  · have e1 := ((Zst_package M L hM hL).2.1 w1 h1).2.1
    have e2 := ((Zst_package M L hM hL).2.1 w2 h2).2.1
    rw [← e1, ← e2, h]

/-- The values on the four boundary lines are real and lie in the intervals of the note: `ζ < −κ` on the top line,
`−κ < ζ < 0` on the bottom line, `ζ ≥ 1` on the upper side of the slit, `0 < ζ ≤ 1` on its lower side. -/
theorem boundary_values (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    (∀ w ∈ Yst M L, w.im = L * π → ∃ x : ℝ, x < -(L / M) ∧ Zst M L w = (x : ℂ)) ∧
    (∀ w ∈ Yst M L, w.im = -(M * π) → ∃ x : ℝ, -(L / M) < x ∧ x < 0 ∧ Zst M L w = (x : ℂ)) ∧
    (∀ w ∈ Yup L, w.im = 0 → 0 ≤ w.re → ∃ x : ℝ, 1 ≤ x ∧ Zup M L w = (x : ℂ)) ∧
    (∀ w ∈ Ylo M, w.im = 0 → 0 ≤ w.re → ∃ x : ℝ, 0 < x ∧ x ≤ 1 ∧ Zlo M L w = (x : ℂ)) := by
  have hMπ : 0 < M * π := by positivity
  have hLπ : 0 < L * π := by positivity
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro w hw hl
    obtain ⟨-, he, -, him, hD⟩ := (Zst_package M L hM hL).2.1 w hw
    have hnS : w ∉ stripSet M L := fun hS => by linarith [hS.1.2]
    have hi := him hnS
    rcases hD with hpos | ⟨x, hx, hxe⟩
    · exact absurd hi (ne_of_gt (show 0 < _ from hpos))
    · rw [← hxe] at he
      rcases hx with (hx | hx) | hx
      · exact ⟨x, hx, hxe.symm⟩
      · have := omegaML_im_bot M L x hx.1 hx.2
        rw [he, hl] at this; linarith
      · exact absurd hx (Set.notMem_empty x)
  · intro w hw hl
    obtain ⟨-, he, -, him, hD⟩ := (Zst_package M L hM hL).2.1 w hw
    have hnS : w ∉ stripSet M L := fun hS => by linarith [hS.1.1]
    have hi := him hnS
    rcases hD with hpos | ⟨x, hx, hxe⟩
    · exact absurd hi (ne_of_gt (show 0 < _ from hpos))
    · rw [← hxe] at he
      rcases hx with (hx | hx) | hx
      · have := omegaML_im_top M L x hM hL hx
        rw [he, hl] at this; linarith
      · exact ⟨x, hx.1, hx.2, hxe.symm⟩
      · exact absurd hx (Set.notMem_empty x)
  · intro w hw hl hre
    obtain ⟨-, he, -, him, hD⟩ := (Zup_package M L hM hL).2.1 w hw
    have hnS : w ∉ stripSet M L := fun hS => hS.2 ⟨hl, hre⟩
    have hi := him hnS
    rcases hD with hpos | ⟨x, hx, hxe⟩
    · exact absurd hi (ne_of_gt (show 0 < _ from hpos))
    · rw [← hxe] at he
      rcases hx with (hx | hx) | hx
      · have := omegaML_im_top M L x hM hL hx
        rw [he, hl] at this; linarith
      · have := omegaML_im_bot M L x hx.1 hx.2
        rw [he, hl] at this; linarith
      · exact ⟨x, hx, hxe.symm⟩
  · intro w hw hl hre
    obtain ⟨-, he, -, him, hD⟩ := (Zlo_package M L hM hL).2.1 w hw
    have hnS : w ∉ stripSet M L := fun hS => hS.2 ⟨hl, hre⟩
    have hi := him hnS
    rcases hD with hpos | ⟨x, hx, hxe⟩
    · exact absurd hi (ne_of_gt (show 0 < _ from hpos))
    · rw [← hxe] at he
      rcases hx with (hx | hx) | hx
      · have := omegaML_im_top M L x hM hL hx
        rw [he, hl] at this; linarith
      · have := omegaML_im_bot M L x hx.1 hx.2
        rw [he, hl] at this; linarith
      · exact ⟨x, hx.1, hx.2, hxe.symm⟩

end DSS.Strip
