import DSS.StripDiagHolo

/-!
# The fixed point on Ω₁ is the only bounded solution (#1329, leandiag)

notes/NO_ECHO_LARGE_D.md, step 2: `e` is "the only one that is bounded as Re ω → +∞".  Here: a function `e'` that is continuous
on `OmD R m l`, bounded by `1/2` and solves `e' = e' + b(a, e')` in the open core `OiD` is the fixed point `e` of
`TopD` (`diag_unique`).

* Horizontal part `UhorD`: `ode_to_integral` of `StripStep2.lean` (the integral form along the rays to the right).
* Diagonal part `OcdD`: the fundamental theorem along the ray from `ω` to the line `Im = R` for `e^(−ω) e'(ω)`, and the
  value at the end point on the line, which is the limit of the values above it.
* The rest of `OmD` is in the closure of `OiD` (`OmD_subset_closure`).
-/

set_option autoImplicit false

namespace DSS.Strip

open MeasureTheory Set Filter Topology BoundedContinuousFunction
open DSS.EchoFreeContract
open scoped Interval

theorem OmD_subset_closure (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 < m) :
    OmD R m l ⊆ closure (OiD R m l) := by
  intro ω hω
  rw [Metric.mem_closure_iff]
  intro ε hε
  obtain ⟨h1, h2, h3⟩ := hω
  set δ : ℝ := min (ε / 5) (min ((l - R) / 4) ((l + m) / 4)) with hδ
  have hδ0 : 0 < δ := lt_min (by positivity) (lt_min (by linarith) (by linarith))
  have hδε : δ ≤ ε / 5 := min_le_left _ _
  have hδ1 : δ ≤ (l - R) / 4 := (min_le_right _ _).trans (min_le_left _ _)
  have hδ2 : δ ≤ (l + m) / 4 := (min_le_right _ _).trans (min_le_right _ _)
  obtain ⟨y', hy1, hy2, hy3, hy4, hy5⟩ : ∃ y' : ℝ, -m < y' ∧ y' < l ∧ |y' - ω.im| ≤ δ ∧ (R ≤ ω.im → R < y') ∧
      (ω.im < R → y' = ω.im + δ) := by
    by_cases hyl : ω.im + δ < l
    · refine ⟨ω.im + δ, by linarith, hyl, by rw [add_sub_cancel_left, abs_of_pos hδ0], fun _ => by linarith,
        fun _ => rfl⟩
    · push Not at hyl
      refine ⟨ω.im - δ, by linarith, by linarith, by rw [sub_sub_cancel_left, abs_neg, abs_of_pos hδ0],
        fun _ => by linarith, fun h => by linarith⟩
  have hmk : ∀ x' : ℝ, |x' - ω.re| ≤ 3 * δ → ((x' : ℂ) + (y' : ℂ) * Complex.I) ∈ OiD R m l →
      ∃ b ∈ OiD R m l, dist ω b < ε := by
    intro x' hx' hmem
    refine ⟨_, hmem, ?_⟩
    rw [dist_eq_norm]
    have := Complex.norm_le_abs_re_add_abs_im (ω - ((x' : ℂ) + (y' : ℂ) * Complex.I))
    simp only [Complex.sub_re, Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.ofReal_im,
      Complex.I_im, mul_zero, zero_mul, sub_zero, add_zero, Complex.sub_im, Complex.add_im, Complex.mul_im, mul_one,
      zero_add] at this
    have e1 : |ω.re - x'| ≤ 3 * δ := by rw [abs_sub_comm]; exact hx'
    have e2 : |ω.im - y'| ≤ δ := by rw [abs_sub_comm]; exact hy3
    linarith
  have hy3' := abs_le.1 hy3
  by_cases hD1 : R ≤ ω.im
  · refine hmk ω.re (by simp; linarith) ⟨by simpa using hy1, by simpa using hy2, Or.inl (by simpa using hy4 hD1)⟩
  · by_cases hD2 : ω.re - ω.im ≤ -2 * R
    · refine hmk (ω.re - 3 * δ) (by rw [sub_sub_cancel_left, abs_neg]; exact (abs_of_pos (by linarith : (0 : ℝ) < 3 * δ)).le)
        ⟨by simpa using hy1, by simpa using hy2, Or.inr (Or.inl ?_)⟩
      simp only [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.ofReal_im, Complex.I_im,
        mul_zero, zero_mul, sub_zero, add_zero, Complex.add_im, Complex.mul_im, mul_one, zero_add]
      linarith [hy3'.1, hy3'.2]
    · have hD3 : 0 ≤ ω.im ∧ R ≤ ω.re := by
        rcases h3 with h | h | h
        · exact absurd h hD1
        · exact absurd h hD2
        · exact h
      have hyR : ω.im < R := not_le.1 hD1
      have hy' := hy5 hyR
      refine hmk (ω.re + δ) (by rw [add_sub_cancel_left, abs_of_pos hδ0]; linarith)
        ⟨by simpa using hy1, by simpa using hy2, Or.inr (Or.inr ⟨?_, ?_⟩)⟩
      · simp only [Complex.add_im, Complex.ofReal_im, Complex.mul_im, Complex.ofReal_re, Complex.I_im, Complex.I_re,
          mul_one, mul_zero, zero_add, add_zero]
        rw [hy']; linarith [hD3.1]
      · simp only [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.ofReal_im, Complex.I_im,
          mul_zero, zero_mul, sub_zero, add_zero]
        linarith [hD3.2]

theorem tauR_line (R : ℝ) {ω : ℂ} (h : ω.im = R) : tauR R ω = 0 := by
  unfold tauR; rw [h, sub_self]; exact max_eq_left (min_le_left _ _)

theorem UhorD_inv (R l : ℝ) : ∀ z ∈ UhorD R l, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ UhorD R l := by
  rintro z ⟨h1', h2', h3' | h3'⟩ t ht
  · exact ⟨by simpa using h1', by simpa using h2', Or.inl (by simpa using h3')⟩
  · exact ⟨by simpa using h1', by simpa using h2', Or.inr (by simp; linarith)⟩

theorem ray_path (ω : ℂ) (t : ℝ) : ray (ω.re - ω.im) (ω.im + t) = ω + (t : ℂ) * cdir := by
  apply Complex.ext <;> simp [ray_re, ray_im, cdir] <;> ring

theorem diag_unique (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 < m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2) (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω)
    (e' : ℂ → ℂ) (hc' : ContinuousOn e' (OmD R m l)) (hb' : ∀ ω ∈ OmD R m l, ‖e' ω‖ ≤ 1 / 2)
    (hd' : ∀ ω ∈ OiD R m l, HasDerivAt e' (e' ω + bfun (a1 ω) (a2 ω) (a3 ω) (e' ω)) ω) :
    ∀ ω ∈ OmD R m l, e' ω = extW (OmD R m l) e ω := by
  have hUW : OiD R m l ⊆ (OmD R m l) := OiD_subset R m l
  set g : C((OmD R m l), ℂ) := ⟨fun ω => e' ω.1, continuousOn_iff_continuous_domRestrict.1 hc'⟩ with hg
  set ê : (OmD R m l) →ᵇ ℂ := BoundedContinuousFunction.mkOfBound g 1 (fun x y => by
    calc dist (g x) (g y) ≤ ‖g x‖ + ‖g y‖ := dist_le_norm_add_norm _ _
      _ ≤ 1 := by
        have hx := hb' x.1 x.2
        have hy := hb' y.1 y.2
        show ‖e' x.1‖ + ‖e' y.1‖ ≤ 1
        linarith) with hê
  have hbê : ∀ x, ‖(ê : (OmD R m l) → ℂ) x‖ ≤ 1 / 2 := fun x => hb' x.1 x.2
  have hnê : ‖ê‖ ≤ 1 / 2 := (BoundedContinuousFunction.norm_le (by norm_num)).2 hbê
  have hext : ∀ z ∈ (OmD R m l), extW (OmD R m l) ê z = e' z := fun z hz => by rw [extW_of_mem _ _ z hz]; rfl
  set Ψ := TopD R (OmD R m l) hW a1 a2 a3 ê with hΨ
  have hΨc : Continuous Ψ := TopD_continuous R (OmD R m l) hW a1 a2 a3 ê h1 h2 h3 ê.continuous hb1 hb2 hb3 hbê
  have hΨext : ContinuousOn (extW (OmD R m l) Ψ) (OmD R m l) := extW_continuousOn (OmD R m l) Ψ hΨc
  have hΨeq : ∀ z (hz : z ∈ (OmD R m l)), extW (OmD R m l) Ψ z = Ψ ⟨z, hz⟩ := fun z hz => by simp [extW, hz]
  -- the horizontal part
  have hhor : ∀ ω ∈ UhorD R l, e' ω = extW (OmD R m l) Ψ ω := by
    intro ω hω
    have hsub : UhorD R l ⊆ OiD R m l := UhorD_subset R m l hm.le
    have hsubW : UhorD R l ⊆ (OmD R m l) := hsub.trans hUW
    have hint := ode_to_integral (UhorD R l) (UhorD_inv R l) a1 a2 a3 (h1.mono hsubW) (h2.mono hsubW)
      (h3.mono hsubW) (fun z hz => hb1 z (hsubW hz)) (fun z hz => hb2 z (hsubW hz)) (fun z hz => hb3 z (hsubW hz))
      e' (hc'.mono hsubW) (fun z hz => hb' z (hsubW hz))
      (fun z hz => hd' z (hsub (interior_subset hz))) (by rw [(UhorD_isOpen R l).interior_eq]; exact hω)
    rw [hint, hΨeq ω (hsubW hω), hΨ, TopD_eq_horizontal R (OmD R m l) hW a1 a2 a3 ê ω (hsubW hω) (tauR_zero_of_hor R l hR hω)]
    congr 1
    refine setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
    have hzt : ω + (t : ℂ) ∈ (OmD R m l) := hsubW (UhorD_inv R l ω hω t (le_of_lt ht))
    rw [hext _ hzt]
  -- the line `Im = R` to the left of `−R`
  have hline : ∀ p : ℂ, p.im = R → p.re - p.im < -2 * R → e' p = extW (OmD R m l) Ψ p := by
    intro p hp1 hp2
    have hpO : p ∈ OiD R m l := ⟨by linarith, by linarith, Or.inr (Or.inl hp2)⟩
    set z : ℕ → ℂ := fun k => p + (((1 : ℝ) / ((k : ℝ) + 1) : ℝ) : ℂ) * Complex.I with hz
    have hzt : Tendsto z atTop (𝓝 p) := by
      have h0 : Tendsto (fun k : ℕ => (((1 : ℝ) / ((k : ℝ) + 1) : ℝ) : ℂ) * Complex.I) atTop (𝓝 0) := by
        have := (Complex.continuous_ofReal.tendsto 0).comp tendsto_one_div_add_atTop_nhds_zero_nat
        simpa using this.mul_const Complex.I
      have h1 := h0.const_add p
      rwa [add_zero] at h1
    have hev : ∀ᶠ k : ℕ in atTop, z k ∈ UhorD R l := by
      have := (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).eventually (gt_mem_nhds (sub_pos.2 hRl))
      filter_upwards [this] with k hk
      have hpos : (0 : ℝ) < 1 / ((k : ℝ) + 1) := by positivity
      have e1 : (z k).im = p.im + 1 / ((k : ℝ) + 1) := by simp only [hz]; exact shift_im _ _
      refine ⟨?_, ?_, Or.inl ?_⟩ <;> rw [e1] <;> linarith
    have hpW : p ∈ (OmD R m l) := hUW hpO
    have hcl : p ∈ closure (UhorD R l) := mem_closure_of_tendsto hzt hev
    have hEq : EqOn e' (extW (OmD R m l) Ψ) (insert p (UhorD R l)) := by
      refine EqOn.of_subset_closure (s := UhorD R l) (fun z hz => hhor z hz)
        (hc'.mono (insert_subset hpW (UhorD_subset R m l hm.le |>.trans hUW)))
        (hΨext.mono (insert_subset hpW (UhorD_subset R m l hm.le |>.trans hUW))) (subset_insert _ _) ?_
      intro q hq
      rcases hq with rfl | hq
      · exact hcl
      · exact subset_closure hq
    exact hEq (mem_insert _ _)
  -- the diagonal part
  have hGd : ContinuousOn (fun z : ℂ => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) ê z)) (OmD R m l) :=
    Bf_continuousOn R m l a1 a2 a3 h1 h2 h3 hb1 hb3 ê ê.continuous hbê
  have hdiag : ∀ ω ∈ OcdD R m, e' ω = extW (OmD R m l) Ψ ω := by
    intro ω hω
    have hωW : ω ∈ (OmD R m l) := hUW (OcdD_subset R m l hRl.le hω)
    obtain ⟨τ, hτdef⟩ : ∃ τ : ℝ, τ = R - ω.im := ⟨_, rfl⟩
    have hτ0 : 0 < τ := by rw [hτdef]; linarith [hω.2.1]
    set f : ℂ → ℂ := extW (OmD R m l) ê with hfdef
    set G : ℂ → ℂ := fun z => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (f z) with hGdef
    have hfd : ∀ z ∈ OiD R m l, HasDerivAt f (f z + bfun (a1 z) (a2 z) (a3 z) (f z)) z := by
      intro z hz
      have hev : f =ᶠ[𝓝 z] e' := by
        filter_upwards [(OiD_isOpen R m l).mem_nhds hz] with w hw
        exact hext w (hUW hw)
      have := (hd' z hz).congr_of_eventuallyEq hev
      rwa [← hext z (hUW hz)] at this
    have hray : ∀ t ∈ Icc 0 τ, ω + (t : ℂ) * cdir ∈ OiD R m l := by
      intro t ht
      obtain ⟨h1', h2', h3'⟩ := hω
      have him : (ω + (t : ℂ) * cdir).im = ω.im + t := by simp [cdir]
      have hre : (ω + (t : ℂ) * cdir).re = ω.re + t := by simp [cdir]
      refine ⟨by rw [him]; linarith [ht.1], by rw [him]; linarith [ht.2], Or.inr (Or.inl ?_)⟩
      rw [him, hre]; linarith
    have hpath : ∀ t : ℝ, HasDerivAt (fun t : ℝ => ω + (t : ℂ) * cdir) cdir t := fun t => by
      simpa using (((hasDerivAt_id t).ofReal_comp.mul_const cdir).const_add ω)
    have hφ : ∀ t ∈ Icc 0 τ, HasDerivAt (fun t : ℝ => Complex.exp (-(ω + (t : ℂ) * cdir)) * f (ω + (t : ℂ) * cdir))
        (cdir * G (ω + (t : ℂ) * cdir)) t := by
      intro t ht
      have hz := hray t ht
      have hF := (hfd _ hz).scomp t (hpath t)
      have hE := (Complex.hasDerivAt_exp (-(ω + (t : ℂ) * cdir))).scomp t (hpath t).neg
      refine (hE.mul hF).congr_deriv ?_
      simp only [hGdef, smul_eq_mul, Function.comp_apply, Pi.neg_apply]
      ring
    have hGc : ContinuousOn G (OmD R m l) := (Complex.continuous_exp.comp continuous_neg).continuousOn.mul hGd
    have hcontφ' : ContinuousOn (fun t : ℝ => cdir * G (ω + (t : ℂ) * cdir)) (uIcc 0 τ) := by
      refine continuousOn_const.mul (hGc.comp (by fun_prop) (fun t ht => ?_))
      rw [uIcc_of_le hτ0.le] at ht
      exact hUW (hray t ht)
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun t : ℝ => Complex.exp (-(ω + (t : ℂ) * cdir)) * f (ω + (t : ℂ) * cdir))
      (fun t ht => hφ t (by rwa [uIcc_of_le hτ0.le] at ht)) hcontφ'.intervalIntegrable
    have hJ : Jd G R ω = ∫ t in (0 : ℝ)..τ, cdir * G (ω + (t : ℂ) * cdir) := by
      have hsh := intervalIntegral.integral_comp_add_left (fun σ : ℝ => G (ray (ω.re - ω.im) σ) * cdir)
        (a := 0) (b := τ) ω.im
      have e1 : ω.im + τ = R := by rw [hτdef]; ring
      rw [add_zero, e1] at hsh
      unfold Jd
      rw [← hsh]
      refine intervalIntegral.integral_congr (fun t _ => ?_)
      simp only [ray_path]; ring
    set p : ℂ := ω + (τ : ℂ) * cdir with hpdef
    have hp1 : p.im = R := by simp [hpdef, cdir, hτdef]
    have hp2 : p.re - p.im < -2 * R := by
      have : p.re - p.im = ω.re - ω.im := by simp [hpdef, cdir]
      rw [this]; exact hω.2.2
    have hpW : p ∈ (OmD R m l) := hUW (hray τ ⟨hτ0.le, le_rfl⟩)
    have hfp : f p = Ψ ⟨p, hpW⟩ := by rw [hext p hpW, hline p hp1 hp2, hΨeq p hpW]
    have hΨp : Ψ ⟨p, hpW⟩ = -(Complex.exp p * Hd G R p) :=
      TopD_eq_Hd R (OmD R m l) hW a1 a2 a3 ê h1 h2 h3 ê.continuous hb1 hb2 hb3 hbê p hpW hp1.le
        (by rw [tauR_line R hp1, hp1]; ring)
    have hHdp : Hd G R p = Kd G R (ω.re - ω.im + R) := by
      unfold Hd Jd
      rw [hp1, intervalIntegral.integral_same, zero_add]
      have h3 : p.re - R = ω.re - ω.im := by
        have h4 : p.re = ω.re + τ := by simp [hpdef, cdir]
        rw [h4, hτdef]; ring
      rw [h3]
    have hΨω : Ψ ⟨ω, hωW⟩ = -(Complex.exp ω * Hd G R ω) :=
      TopD_eq_Hd R (OmD R m l) hW a1 a2 a3 ê h1 h2 h3 ê.continuous hb1 hb2 hb3 hbê ω hωW hω.2.1.le (tauR_Ocd R m hR hω)
    have hexp : Complex.exp ω * Complex.exp (-ω) = 1 := by rw [← Complex.exp_add]; simp
    have hexp' : Complex.exp p * Complex.exp (-p) = 1 := by rw [← Complex.exp_add]; simp
    have hφτ : Complex.exp (-(ω + (τ : ℂ) * cdir)) * f (ω + (τ : ℂ) * cdir) = -Kd G R (ω.re - ω.im + R) := by
      rw [← hpdef, hfp, hΨp, hHdp]
      linear_combination (-(Kd G R (ω.re - ω.im + R))) * hexp'
    have hφ0 : Complex.exp (-(ω + ((0 : ℝ) : ℂ) * cdir)) * f (ω + ((0 : ℝ) : ℂ) * cdir) =
        Complex.exp (-ω) * f ω := by simp
    rw [hφτ, hφ0, ← hJ] at hftc
    have : f ω = -(Complex.exp ω * Hd G R ω) := by
      unfold Hd
      linear_combination (Complex.exp ω) * hftc + (-(f ω)) * hexp
    rw [hΨeq ω hωW, hΨω, ← this]
    exact (hext ω hωW).symm
  have hall : ∀ ω ∈ OiD R m l, e' ω = extW (OmD R m l) Ψ ω := by
    intro ω hω
    rcases OiD_cases R m l hR hRl hω with h | h | h
    · exact hhor ω h
    · exact hdiag ω h
    · exact hline ω h.1 h.2
  have hEqW : EqOn e' (extW (OmD R m l) Ψ) (OmD R m l) :=
    EqOn.of_subset_closure hall hc' hΨext hUW (OmD_subset_closure R m l hR hRl hm)
  have hfix : ∀ ω : (OmD R m l), ê ω = Ψ ω := fun ω => by
    have := hEqW ω.2
    rw [hΨeq ω.1 ω.2] at this
    exact this
  obtain ⟨e0, -, -, huniq, -⟩ := diag_fixed R (OmD R m l) hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  have h1' : ê = e0 := huniq ê hnê hfix
  have h2' : e = e0 := huniq e hn hf
  intro ω hω
  rw [← hext ω hω, h1', ← h2']

end DSS.Strip
