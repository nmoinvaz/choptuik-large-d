import DSS.StripBoundary
import DSS.KoebeFinal

/-!
# Lemma 1 of notes/NO_ECHO_LARGE_D.md on the slit strip (#1329, leanstrip)

With `M = n/2`, `L = nκ/2` (`κ = L/M`), `ζ(ω)` the inverse of the Schwarz-Christoffel map of `DSS/StripMap.lean`, and
`B = B(ω, d)` a disc that does not contain the tip `0`: the extension of `ζ` to a boundary line by reflection is a one to
one holomorphic `F` on `B` that omits `0`, `−κ`, `1`, so Koebe's theorem (`DSS/KoebeFinal.lean`) gives
`‖F'(ω)/(F(ω) − c₀)‖ ≤ 4/d` for `c₀ = 1, 0, −κ`, the bounds `|a₁|, |a₂|, |a₃| ≤ 4/d` of the note.

* `lemma1_up`: `0 ≤ Im ω ≤ Lπ`, `d ≤ |ω|`, `2d ≤ Lπ`, `2d ≤ Mπ` (the note's `d = min(|ω|, πλ/4)` with `L, M ≥ λ/2`).  The
  slit is crossed when `B` meets it, then `ζ = Zup` (the value from above); otherwise `B` meets at most the top line.
* `lemma1_lo`: the same below the slit, `−Mπ ≤ Im ω ≤ 0`, with `Zlo` (the value from below).
* `lemma1_st`: `Re ω ≤ 0`, `d ≤ |ω|`, `2d ≤ (M + L)π` (the note's `d = min(|ω|, πN/2)`): `B` misses the slit and meets
  at most one of the top and bottom lines.

Nothing here is a hypothesis except the geometry stated in each theorem: step 0 and the boundary behavior are
`DSS/StripMap.lean`, `DSS/StripBoundary.lean`; Koebe is `DSS.Koebe.lemma1_ratio_thm`.
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Metric
open scoped ComplexConjugate

theorem omegaML_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) : omegaML M L 1 = 0 := by
  have hk : 0 ≤ 1 + L / M := by have := div_pos hL hM; linarith
  have e : (1 : ℂ) + ((L / M : ℝ) : ℂ) = ((1 + L / M : ℝ) : ℂ) := by push_cast; ring
  unfold omegaML
  rw [e, ← Complex.ofReal_log hk, Complex.log_one]
  ring

/-- Control: on the closed half plane `ω` is not one to one (two real points `0 < x < 1 < y` have the same value),
so the choice of one side of the slit in `Zup`, `Zlo` is needed. -/
theorem control_slit_two_sides (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ x y : ℝ, 0 < x ∧ x < 1 ∧ 1 < y ∧ omegaML M L (x : ℂ) = omegaML M L (y : ℂ) := by
  have hbv := boundary_values M L hM hL
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hw : ((1 : ℝ) : ℂ) ∈ Yup L := ⟨by simp, by simp; exact hLπ.le, by simp⟩
  have hw' : ((1 : ℝ) : ℂ) ∈ Ylo M := ⟨by simp; exact hMπ.le, by simp, by simp⟩
  obtain ⟨y, hy1, hye⟩ := hbv.2.2.1 _ hw (by simp) (by simp)
  obtain ⟨x, hx0, hx1, hxe⟩ := hbv.2.2.2 _ hw' (by simp) (by simp)
  have e1 := ((Zup_package M L hM hL).2.1 _ hw).2.1
  have e2 := ((Zlo_package M L hM hL).2.1 _ hw').2.1
  rw [hye] at e1
  rw [hxe] at e2
  have h1 := omegaML_one M L hM hL
  refine ⟨x, y, hx0, lt_of_le_of_ne hx1 (fun h => ?_), lt_of_le_of_ne hy1 (fun h => ?_), e2.trans e1.symm⟩
  · rw [h] at e2
    have : (1 : ℂ) = ((1 : ℝ) : ℂ) := by simp
    rw [Complex.ofReal_one, h1] at e2
    simp at e2
  · rw [← h] at e1
    rw [Complex.ofReal_one, h1] at e1
    simp at e1

theorem ball_no_zero {ω : ℂ} {d : ℝ} (h : d ≤ ‖ω‖) : (0 : ℂ) ∉ ball ω d := by
  intro hm
  rw [mem_ball, dist_eq_norm, zero_sub, norm_neg] at hm
  linarith

theorem ball_no_slit {ω w : ℂ} {d : ℝ} (hre : ω.re ≤ 0) (hd : d ≤ ‖ω‖) (hw : w ∈ ball ω d) :
    ¬(w.im = 0 ∧ 0 ≤ w.re) := by
  rintro ⟨h1, h2⟩
  rw [mem_ball, dist_eq_norm] at hw
  have h3 : ‖w - ω‖ < ‖ω‖ := lt_of_lt_of_le hw hd
  have h4 : ‖w - ω‖ ^ 2 < ‖ω‖ ^ 2 := pow_lt_pow_left₀ h3 (norm_nonneg _) two_ne_zero
  rw [Complex.sq_norm, Complex.sq_norm, Complex.normSq_apply, Complex.normSq_apply] at h4
  simp only [Complex.sub_re, Complex.sub_im, h1] at h4
  nlinarith [mul_nonneg h2 (neg_nonneg.2 hre), sq_nonneg w.re]

theorem ball_slit_side {ω s w : ℂ} {d : ℝ} (hd : d ≤ ‖ω‖) (hs : s ∈ ball ω d) (hw : w ∈ ball ω d)
    (hs0 : s.im = 0) (hs1 : 0 ≤ s.re) (hw0 : w.im = 0) : 0 ≤ w.re := by
  by_contra hneg
  rw [not_le] at hneg
  have hsne : 0 < s.re := by
    rcases lt_or_eq_of_le hs1 with h | h
    · exact h
    · exfalso
      apply ball_no_zero hd
      have : s = 0 := Complex.ext (by simp [← h]) (by simp [hs0])
      rw [← this]; exact hs
  have hden : 0 < s.re - w.re := by linarith
  have ha : 0 ≤ -w.re / (s.re - w.re) := div_nonneg (by linarith) hden.le
  have hb : 0 ≤ s.re / (s.re - w.re) := div_nonneg hsne.le hden.le
  have hab : -w.re / (s.re - w.re) + s.re / (s.re - w.re) = 1 := by field_simp; ring
  have hmem := convex_ball ω d hs hw ha hb hab
  have hre : (-w.re / (s.re - w.re)) * s.re + (s.re / (s.re - w.re)) * w.re = 0 := by
    field_simp; ring
  apply ball_no_zero hd
  have h0 : (-w.re / (s.re - w.re)) • s + (s.re / (s.re - w.re)) • w = 0 := by
    apply Complex.ext
    · simp only [Complex.add_re, Complex.real_smul, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
        zero_mul, sub_zero, Complex.zero_re]
      exact hre
    · simp only [Complex.add_im, Complex.real_smul, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
        zero_mul, add_zero, hs0, hw0, mul_zero, Complex.zero_im]
  rw [← h0]; exact hmem

theorem lemma1_pkg (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω a b : ℂ} {d : ℝ} (hd : 0 < d)
    (hb : ‖b‖ = 1) (hω : 0 ≤ ((ω - a) / b).im) (Z : ℂ → ℂ) (Y : Set ℂ)
    (hcont : ContinuousOn Z Y)
    (hspec : ∀ w ∈ Y, Z w ∈ Hbar M L ∧ omegaML M L (Z w) = w ∧
      (w ∈ stripSet M L → 0 < (Z w).im) ∧ (w ∉ stripSet M L → (Z w).im = 0))
    (hdiffY : DifferentiableOn ℂ Z (stripSet M L ∩ Y))
    (hside : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → w ∈ Y)
    (hline : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → w ∉ stripSet M L)
    (hopen : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → w ∈ stripSet M L)
    (h0 : (0 : ℂ) ∉ ball ω d) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = Z w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Z ω - c₀)‖ ≤ 4 / d := by
  have hhat : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im →
      Z w ∈ Hbar M L ∧ omegaML M L (Z w) = w := fun w hw hs => by
    have := hspec w (hside w hw hs)
    exact ⟨this.1, this.2.1⟩
  have hinj : InjOn Z (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}) := by
    intro w hw w' hw' h
    have h1 := (hhat w hw.1 hw.2).2
    have h2 := (hhat w' hw'.1 hw'.2).2
    rw [← h1, ← h2, h]
  obtain ⟨F, hF, hFe, hbound⟩ := DSS.Koebe.lemma1_ratio_thm hd hb hω
    (hcont.mono (fun w hw => hside w hw.1 hw.2))
    (hdiffY.mono (fun w hw => ⟨hopen w hw.1 hw.2, hside w hw.1 hw.2.le⟩))
    (fun w hw hl => (hspec w (hside w hw hl.ge)).2.2.2 (hline w hw hl))
    (fun w hw hp => (hspec w (hside w hw hp.le)).2.2.1 (hopen w hw hp))
    hinj
  refine ⟨F, hF, hFe, fun c₀ hc => ?_⟩
  have hk : 0 < L / M := div_pos hL hM
  refine hbound c₀ (fun w hw hs hzw => ?_)
  obtain ⟨hH, hω'⟩ := hhat w hw hs
  obtain ⟨-, hz, hzk⟩ := hH
  rcases hc with rfl | rfl | rfl
  · exact hz (by rw [hzw]; simp)
  · apply hzk; rw [hzw]; push_cast; ring
  · have : Z w = 1 := by rw [hzw]; simp
    rw [this, omegaML_one M L hM hL] at hω'
    exact h0 (by rw [hω']; exact hw)

theorem Zup_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Yup L) (h2 : w ∈ Yst M L) :
    Zup M L w = Zst M L w := by
  obtain ⟨-, e1, -, -, hD1⟩ := (Zup_package M L hM hL).2.1 w h1
  obtain ⟨-, e2, -, -, hD2⟩ := (Zst_package M L hM hL).2.1 w h2
  have hD2' : Zst M L w ∈ Dset M L (Ici 1) := by
    rcases hD2 with h | ⟨x, hx, hxe⟩
    · exact Or.inl h
    · exact Or.inr ⟨x, by rcases hx with h | h; exact Or.inl h; exact absurd h (Set.notMem_empty x), hxe⟩
  exact omegaML_injOn_Dset M L hM hL (Ici 1) (fun x (hx : x ∈ Ici (1 : ℝ)) =>
    show (0 : ℝ) < x from lt_of_lt_of_le one_pos hx)
    (Fre_strictMonoOn_Ici M L hM hL).injOn hD1 hD2' (e1.trans e2.symm)

theorem Zlo_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Ylo M) (h2 : w ∈ Yst M L) :
    Zlo M L w = Zst M L w := by
  obtain ⟨-, e1, -, -, hD1⟩ := (Zlo_package M L hM hL).2.1 w h1
  obtain ⟨-, e2, -, -, hD2⟩ := (Zst_package M L hM hL).2.1 w h2
  have hD2' : Zst M L w ∈ Dset M L (Ioc 0 1) := by
    rcases hD2 with h | ⟨x, hx, hxe⟩
    · exact Or.inl h
    · exact Or.inr ⟨x, by rcases hx with h | h; exact Or.inl h; exact absurd h (Set.notMem_empty x), hxe⟩
  exact omegaML_injOn_Dset M L hM hL (Ioc 0 1) (fun x (hx : x ∈ Ioc (0 : ℝ) 1) => hx.1)
    (Fre_strictAntiOn_Ioc M L hM hL).injOn hD1 hD2' (e1.trans e2.symm)

theorem lemma1_up (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : 0 ≤ ω.im) (h1 : ω.im ≤ L * π) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zup M L ω ∧
      (∀ w ∈ ball ω d, 0 < w.im → w.im < L * π → F w = Zup M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zup M L ω - c₀)‖ ≤ 4 / d := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hb0 := ball_no_zero hdω
  have himball : ∀ w ∈ ball ω d, |w.im - ω.im| < d := by
    intro w hw
    rw [mem_ball, dist_eq_norm] at hw
    have := Complex.abs_im_le_norm (w - ω)
    simp only [Complex.sub_im] at this
    linarith
  obtain ⟨hcu, hsu, hdu⟩ := Zup_package M L hM hL
  obtain ⟨hcs, hss, hds⟩ := Zst_package M L hM hL
  have hωYup : ω ∈ Yup L := ⟨h0, h1, fun h => hb0 (by rw [← h]; exact mem_ball_self hd)⟩
  by_cases hmeet : ∃ s ∈ ball ω d, s.im = 0 ∧ 0 ≤ s.re
  · obtain ⟨s, hs, hs0, hs1⟩ := hmeet
    have hωim : ω.im < d := by
      have := (abs_lt.1 (himball s hs)).1
      rw [hs0] at this; linarith
    have hl : ∀ w : ℂ, ((w - 0) / 1).im = w.im := fun w => by simp
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := 0) (b := 1) hd (by simp)
      (by rw [hl]; exact h0) (Zup M L) (Yup L) hcu (fun w hw => ⟨(hsu w hw).1, (hsu w hw).2.1,
        (hsu w hw).2.2.1, (hsu w hw).2.2.2.1⟩) hdu
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨hw0, by linarith [this.2], fun h => hb0 (by rw [← h]; exact hw)⟩)
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        exact hS.2 ⟨hw0, ball_slit_side hdω hs hw hs0 hs1 hw0⟩)
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨⟨by linarith, by linarith [this.2]⟩, fun h => by linarith [h.1]⟩) hb0
    refine ⟨F, hF, ?_, fun w hw hp hq => ?_, fun c₀ hc => ?_⟩
    · rw [hFe ω (mem_ball_self hd) (by rw [hl]; exact h0)]
    · exact hFe w hw (by rw [hl]; exact hp.le)
    · exact hbound c₀ hc
  · push Not at hmeet
    have hl : ∀ w : ℂ, ((w - ((L * π : ℝ) : ℂ) * Complex.I) / (-1)).im = L * π - w.im := fun w => by
      rw [div_neg, div_one, Complex.neg_im, Complex.sub_im, Complex.mul_I_im, Complex.ofReal_re]; ring
    have hside : ∀ w ∈ ball ω d, 0 ≤ ((w - ((L * π : ℝ) : ℂ) * Complex.I) / (-1)).im → w ∈ Yst M L := by
      intro w hw hw0
      rw [hl] at hw0
      have := abs_lt.1 (himball w hw)
      exact ⟨by linarith [this.1], by linarith, fun h => absurd h.2 (not_le.2 (hmeet w hw h.1))⟩
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := ((L * π : ℝ) : ℂ) * Complex.I) (b := -1) hd
      (by simp) (by rw [hl]; linarith) (Zst M L) (Yst M L) hcs (fun w hw => ⟨(hss w hw).1, (hss w hw).2.1,
        (hss w hw).2.2.1, (hss w hw).2.2.2.1⟩) hds hside
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        have := hS.1.2
        linarith)
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨⟨by linarith [this.1], by linarith⟩, fun h => absurd h.2 (not_le.2 (hmeet w hw h.1))⟩) hb0
    have hωst : ω ∈ Yst M L := hside ω (mem_ball_self hd) (by rw [hl]; linarith)
    have hFω : F ω = Zup M L ω := by
      rw [hFe ω (mem_ball_self hd) (by rw [hl]; linarith), Zup_eq_Zst M L hM hL hωYup hωst]
    refine ⟨F, hF, hFω, fun w hw hp hq => ?_, fun c₀ hc => ?_⟩
    · have hwst := hside w hw (by rw [hl]; linarith)
      have hwup : w ∈ Yup L := ⟨hp.le, hq.le, fun h => by rw [h] at hp; simp at hp⟩
      rw [hFe w hw (by rw [hl]; linarith), ← Zup_eq_Zst M L hM hL hwup hwst]
    · have := hbound c₀ hc
      rwa [← Zup_eq_Zst M L hM hL hωYup hωst] at this

theorem lemma1_lo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : -(M * π) ≤ ω.im) (h1 : ω.im ≤ 0) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zlo M L ω ∧
      (∀ w ∈ ball ω d, -(M * π) < w.im → w.im < 0 → F w = Zlo M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zlo M L ω - c₀)‖ ≤ 4 / d := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hb0 := ball_no_zero hdω
  have himball : ∀ w ∈ ball ω d, |w.im - ω.im| < d := by
    intro w hw
    rw [mem_ball, dist_eq_norm] at hw
    have := Complex.abs_im_le_norm (w - ω)
    simp only [Complex.sub_im] at this
    linarith
  obtain ⟨hcl, hsl, hdl⟩ := Zlo_package M L hM hL
  obtain ⟨hcs, hss, hds⟩ := Zst_package M L hM hL
  have hωYlo : ω ∈ Ylo M := ⟨h0, h1, fun h => hb0 (by rw [← h]; exact mem_ball_self hd)⟩
  by_cases hmeet : ∃ s ∈ ball ω d, s.im = 0 ∧ 0 ≤ s.re
  · obtain ⟨s, hs, hs0, hs1⟩ := hmeet
    have hωim : -d < ω.im := by
      have := (abs_lt.1 (himball s hs)).2
      rw [hs0] at this; linarith
    have hl : ∀ w : ℂ, ((w - 0) / (-1)).im = -w.im := fun w => by
      rw [sub_zero, div_neg, div_one, Complex.neg_im]
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := 0) (b := -1) hd (by simp)
      (by rw [hl]; linarith) (Zlo M L) (Ylo M) hcl (fun w hw => ⟨(hsl w hw).1, (hsl w hw).2.1,
        (hsl w hw).2.2.1, (hsl w hw).2.2.2.1⟩) hdl
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨by linarith [this.1], by linarith, fun h => hb0 (by rw [← h]; exact hw)⟩)
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        have hw2 : w.im = 0 := by linarith
        exact hS.2 ⟨hw2, ball_slit_side hdω hs hw hs0 hs1 hw2⟩)
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨⟨by linarith [this.1], by linarith⟩, fun h => by linarith [h.1]⟩) hb0
    refine ⟨F, hF, ?_, fun w hw hp hq => ?_, fun c₀ hc => ?_⟩
    · rw [hFe ω (mem_ball_self hd) (by rw [hl]; linarith)]
    · exact hFe w hw (by rw [hl]; linarith)
    · exact hbound c₀ hc
  · push Not at hmeet
    have hl : ∀ w : ℂ, ((w - ((-(M * π) : ℝ) : ℂ) * Complex.I) / 1).im = w.im + M * π := fun w => by
      rw [div_one, Complex.sub_im, Complex.mul_I_im, Complex.ofReal_re]; ring
    have hside : ∀ w ∈ ball ω d, 0 ≤ ((w - ((-(M * π) : ℝ) : ℂ) * Complex.I) / 1).im → w ∈ Yst M L := by
      intro w hw hw0
      rw [hl] at hw0
      have := abs_lt.1 (himball w hw)
      exact ⟨by linarith, by linarith [this.2], fun h => absurd h.2 (not_le.2 (hmeet w hw h.1))⟩
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := ((-(M * π) : ℝ) : ℂ) * Complex.I) (b := 1) hd
      (by simp) (by rw [hl]; linarith) (Zst M L) (Yst M L) hcs (fun w hw => ⟨(hss w hw).1, (hss w hw).2.1,
        (hss w hw).2.2.1, (hss w hw).2.2.2.1⟩) hds hside
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        have := hS.1.1
        linarith)
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨⟨by linarith, by linarith [this.2]⟩, fun h => absurd h.2 (not_le.2 (hmeet w hw h.1))⟩) hb0
    have hωst : ω ∈ Yst M L := hside ω (mem_ball_self hd) (by rw [hl]; linarith)
    have hFω : F ω = Zlo M L ω := by
      rw [hFe ω (mem_ball_self hd) (by rw [hl]; linarith), Zlo_eq_Zst M L hM hL hωYlo hωst]
    refine ⟨F, hF, hFω, fun w hw hp hq => ?_, fun c₀ hc => ?_⟩
    · have hwst := hside w hw (by rw [hl]; linarith)
      have hwlo : w ∈ Ylo M := ⟨hp.le, hq.le, fun h => by rw [h] at hq; simp at hq⟩
      rw [hFe w hw (by rw [hl]; linarith), ← Zlo_eq_Zst M L hM hL hwlo hwst]
    · have := hbound c₀ hc
      rwa [← Zlo_eq_Zst M L hM hL hωYlo hωst] at this

theorem lemma1_st (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdN : 2 * d ≤ (M + L) * π) (hre : ω.re ≤ 0) (h0 : -(M * π) ≤ ω.im) (h1 : ω.im ≤ L * π) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧ F ω = Zst M L ω ∧
      (∀ w ∈ ball ω d, -(M * π) < w.im → w.im < L * π → F w = Zst M L w) ∧
      ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) → ‖deriv F ω / (Zst M L ω - c₀)‖ ≤ 4 / d := by
  have hLπ : 0 < L * π := by positivity
  have hMπ : 0 < M * π := by positivity
  have hb0 := ball_no_zero hdω
  have himball : ∀ w ∈ ball ω d, |w.im - ω.im| < d := by
    intro w hw
    rw [mem_ball, dist_eq_norm] at hw
    have := Complex.abs_im_le_norm (w - ω)
    simp only [Complex.sub_im] at this
    linarith
  obtain ⟨hcs, hss, hds⟩ := Zst_package M L hM hL
  have hspec4 : ∀ w ∈ Yst M L, Zst M L w ∈ Hbar M L ∧ omegaML M L (Zst M L w) = w ∧
      (w ∈ stripSet M L → 0 < (Zst M L w).im) ∧ (w ∉ stripSet M L → (Zst M L w).im = 0) :=
    fun w hw => ⟨(hss w hw).1, (hss w hw).2.1, (hss w hw).2.2.1, (hss w hw).2.2.2.1⟩
  have hnoslit : ∀ w ∈ ball ω d, ¬(w.im = 0 ∧ 0 ≤ w.re) := fun w hw => ball_no_slit hre hdω hw
  have hNπ : (M + L) * π = M * π + L * π := by ring
  by_cases htop : ∃ t ∈ ball ω d, L * π ≤ t.im
  · obtain ⟨t, ht, htim⟩ := htop
    have hl : ∀ w : ℂ, ((w - ((L * π : ℝ) : ℂ) * Complex.I) / (-1)).im = L * π - w.im := fun w => by
      rw [div_neg, div_one, Complex.neg_im, Complex.sub_im, Complex.mul_I_im, Complex.ofReal_re]; ring
    have hωlow : L * π - d < ω.im := by
      have := (abs_lt.1 (himball t ht)).2
      linarith
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := ((L * π : ℝ) : ℂ) * Complex.I) (b := -1) hd
      (by simp) (by rw [hl]; linarith) (Zst M L) (Yst M L) hcs hspec4 hds
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨by linarith [this.1], by linarith, hnoslit w hw⟩)
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        have := hS.1.2
        linarith)
      (fun w hw hw0 => by
        rw [hl] at hw0
        have := abs_lt.1 (himball w hw)
        exact ⟨⟨by linarith [this.1], by linarith⟩, hnoslit w hw⟩) hb0
    refine ⟨F, hF, hFe ω (mem_ball_self hd) (by rw [hl]; linarith),
      fun w hw hp hq => hFe w hw (by rw [hl]; linarith), fun c₀ hc => ?_⟩
    exact hbound c₀ hc
  · push Not at htop
    have hl : ∀ w : ℂ, ((w - ((-(M * π) : ℝ) : ℂ) * Complex.I) / 1).im = w.im + M * π := fun w => by
      rw [div_one, Complex.sub_im, Complex.mul_I_im, Complex.ofReal_re]; ring
    obtain ⟨F, hF, hFe, hbound⟩ := lemma1_pkg M L hM hL (a := ((-(M * π) : ℝ) : ℂ) * Complex.I) (b := 1) hd
      (by simp) (by rw [hl]; linarith) (Zst M L) (Yst M L) hcs hspec4 hds
      (fun w hw hw0 => by
        rw [hl] at hw0
        exact ⟨by linarith, (htop w hw).le, hnoslit w hw⟩)
      (fun w hw hw0 hS => by
        rw [hl] at hw0
        have := hS.1.1
        linarith)
      (fun w hw hw0 => by
        rw [hl] at hw0
        exact ⟨⟨by linarith, htop w hw⟩, hnoslit w hw⟩) hb0
    refine ⟨F, hF, hFe ω (mem_ball_self hd) (by rw [hl]; linarith),
      fun w hw hp hq => hFe w hw (by rw [hl]; linarith), fun c₀ hc => ?_⟩
    exact hbound c₀ hc

end DSS.Strip
