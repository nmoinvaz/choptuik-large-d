import DSS.EchoFreeLiftSol

/-!
# Theorem 1, the lift to x, item 3: one solution from the center to the cone (proof/FORMAL.md row 97; #1329)

* `lift_core`: for a `ValidCenter` datum (a, x₁, χ) with g > 0 on the plane solution there are x_c > x₁, the inverse Y of x(y), and fields
  b, c, p, m that equal the center's series on (0, x₁], are the formula fields (`bw`, `cw`, `pw`, `mw` at (Y x − 1, 1 − χ (Y x))) on (x₁, x_c),
  solve E1–E4 and M = 0 on all of (0, x_c) (`Solves`), have c > x there and c − x → 0 at x_c.
* `exists_solution_to_cone`: the same for n > 1, N > n/2, with the datum of `center_data_exists`.
* `formula_tendsto`, `continuousAt_glue`: the continuity at x₁ of the glued fields (series on the left, formula fields on the right).

Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls: the mutated statements of `review/MustFail_leanlift.lean`.
-/

namespace DSS.EchoFreeLift

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX
  DSS.EchoFreeLiftSol DSS.EchoFreeCone DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.CentreSeries

noncomputable section

theorem formula_tendsto {n a w₁ ψ₁ : ℝ} {l : Filter ℝ} {W Ψ : ℝ → ℝ} (h0 : w₁ ≠ 0) (h2 : w₁ + 2 ≠ 0)
    (hW : Tendsto W l (𝓝 w₁)) (hΨ : Tendsto Ψ l (𝓝 ψ₁)) :
    Tendsto (fun x => bw n a (W x) (Ψ x)) l (𝓝 (bw n a w₁ ψ₁)) ∧
    Tendsto (fun x => pw a (W x) (Ψ x)) l (𝓝 (pw a w₁ ψ₁)) ∧
    Tendsto (fun x => mw a (W x) (Ψ x)) l (𝓝 (mw a w₁ ψ₁)) := by
  have hne : w₁ * (w₁ + 2) ≠ 0 := mul_ne_zero h0 h2
  have hq : Tendsto (fun x => qw a (W x) (Ψ x)) l (𝓝 (qw a w₁ ψ₁)) := by
    unfold qw
    exact (tendsto_const_nhds.mul ((((tendsto_const_nhds.mul hW).mul (tendsto_const_nhds.sub hΨ)).sub
      (hΨ.pow 2)))).div (hW.mul (hW.add_const 2)) hne
  refine ⟨?_, ?_, ?_⟩
  · unfold bw
    exact tendsto_const_nhds.add (hq.div_const _)
  · unfold pw
    exact (tendsto_const_nhds.mul hΨ).div hW h0
  · unfold mw
    exact ((tendsto_const_nhds.mul (tendsto_const_nhds.sub hΨ))).div (hW.add_const 2) h2

theorem continuousAt_glue {f g F : ℝ → ℝ} {x₁ xc : ℝ} (hxc : x₁ < xc) (hg : ContinuousAt g x₁)
    (hleft : ∀ y ≤ x₁, f y = g y) (hright : ∀ y ∈ Ioo x₁ xc, f y = F y)
    (hlim : Tendsto F (𝓝[>] x₁) (𝓝 (f x₁))) : ContinuousAt f x₁ := by
  have hL : ContinuousWithinAt f (Iic x₁) x₁ := (hg.continuousWithinAt).congr hleft (hleft x₁ le_rfl)
  have hR : ContinuousWithinAt f (Ici x₁) x₁ := by
    rw [← continuousWithinAt_Ioi_iff_Ici]
    have : Tendsto f (𝓝[>] x₁) (𝓝 (f x₁)) := by
      refine hlim.congr' ?_
      filter_upwards [Ioo_mem_nhdsGT hxc] with y hy
      exact (hright y hy).symm
    exact this
  exact continuousAt_iff_continuous_left_right.2 ⟨hL, hR⟩

/-- **Item 3: one solution from the center to the cone.** For a `ValidCenter` datum with g > 0 (n > 1, N > n/2), the
fields b, c, p, m equal the center's series on (0, x₁] and the plane curve's fields (`bw`, `cw`, `pw`, `mw` at
(w, ψ) = (Y x − 1, 1 − χ (Y x)), Y the inverse of x(y)) on (x₁, x_c); they solve E1–E4 and M = 0 on all of (0, x_c), with
c > x there, and c − x → 0 at x_c. -/
theorem lift_core {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y)) :
    ∃ xc : ℝ, ∃ Y : ℝ → ℝ, x₁ < xc ∧
      Tendsto (Xf a χ x₁ (yc n a x₁)) (𝓝[>] 1) (𝓝 xc) ∧
      (∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 (yc n a x₁) ∧ Xf a χ x₁ (yc n a x₁) (Y x) = x) ∧
      Tendsto Y (𝓝[<] xc) (𝓝 1) ∧
      ∃ b c p m : ℝ → ℝ,
        (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
        (∀ x ∈ Ioo x₁ xc, b x = bw n a (Y x - 1) (1 - χ (Y x)) ∧ c x = cw x (Y x - 1) ∧
          p x = pw a (Y x - 1) (1 - χ (Y x)) ∧ m x = mw a (Y x - 1) (1 - χ (Y x))) ∧
        Solves n b c p m (Ioo 0 xc) ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧
        Tendsto (fun x => c x - x) (𝓝[<] xc) (𝓝 0) := by
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst, hb₁, hd₁, hc₁⟩ := hv
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hpos : 0 < n / (2 * N) := by positivity
  have ha1 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  have hq1 : 1 - 2 * a ^ 2 = n / (2 * N) := by rw [h2a]; ring
  have hNe : n / (2 * (1 - 2 * a ^ 2)) = N := by rw [hq1]; field_simp
  have hκe : 2 * a ^ 2 / (1 - 2 * a ^ 2) = 2 * N / n - 1 := by
    rw [hq1, h2a]; field_simp
  have hxc1 := hst x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith [hxc1.1]
  have hχd : ∀ y ∈ Ioo 1 (yc n a x₁), HasDerivAt χ
      (fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y (χ y)) y := by
    intro y hy
    have := (hd₁ y (Ioo_subset_Ioc_self hy)).hasDerivAt (Ioc_mem_nhds hy.1 hy.2)
    rw [hNe, hκe]; exact this
  have hχcont : ContinuousOn χ (Ioc 1 (yc n a x₁)) := fun y hy => (hd₁ y hy).continuousWithinAt
  obtain ⟨xc, hXy₁, hXc, hXd, hneg, hanti, hXlt, hlim⟩ := x_along_curve ha ha1 hy1 hx₁0 hχcont hg
  obtain ⟨Y, hY, hYd, hYl, hYxc⟩ := inv_anti (X := Xf a χ x₁ (yc n a x₁))
    (X' := fun y => Xf a χ x₁ (yc n a x₁) y / (y * (hq a χ y - 1))) hy1 hXc hXd hanti
    (fun y hy => (hXlt y hy).2) hlim (fun y hy => (hneg y hy).ne)
  have hxc : x₁ < xc := by have := (hXlt _ ⟨hy1, le_rfl⟩).2; rwa [hXy₁] at this
  rw [hXy₁] at hY hYd hYl
  have hYI : ∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 (yc n a x₁) := fun x hx => (hYd x hx).1
  have hYX : ∀ x ∈ Ioo x₁ xc, Xf a χ x₁ (yc n a x₁) (Y x) = x := fun x hx => (hY x ⟨hx.1.le, hx.2⟩).2
  have hYd' : ∀ x ∈ Ioo x₁ xc, HasDerivAt Y (dwx a x (Y x - 1) (1 - χ (Y x))) x := by
    intro x hx
    refine (hYd x hx).2.congr_deriv ?_
    show (Xf a χ x₁ (yc n a x₁) (Y x) / (Y x * (hq a χ (Y x) - 1)))⁻¹ = _
    rw [hYX x hx, inv_div]
    unfold dwx hq
    ring
  have hsolF := formula_solves hn ha ha1 hx₁0 hYI hYd' hχd
  have hρ : ∀ x ∈ Ioc 0 x₁, |x| < rho0 n a := fun x hx => by rw [abs_of_pos hx.1]; linarith [hx.2, hρ₁]
  set bF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (bS n a) x else bw n a (Y x - 1) (1 - χ (Y x)) with hbF
  set cF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (cS n a) x else cw x (Y x - 1) with hcF
  set pF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (pS n a) x else pw a (Y x - 1) (1 - χ (Y x)) with hpF
  set mF : ℝ → ℝ := fun x => if x ≤ x₁ then ev (mS n a) x else mw a (Y x - 1) (1 - χ (Y x)) with hmF
  have hpoint : ∀ x ∈ Ioo 0 xc, x ≠ x₁ → SolvesAt n bF cF pF mF x := by
    intro x hx hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have hxρ := hρ x ⟨hx.1, hlt.le⟩
      obtain ⟨dB, dC, dP, dM⟩ := center_hasDerivAt (a := a) hn hxρ
      have hE := center_eqs (a := a) hn hxρ
      have hMc := center_M (a := a) hn hxρ hx.1.ne'
      have hev : ∀ᶠ y in 𝓝 x, y ≤ x₁ := by
        filter_upwards [Iio_mem_nhds hlt] with y hy using hy.le
      refine solvesAt_congr (b₀ := ev (bS n a)) (c₀ := ev (cS n a)) (p₀ := ev (pS n a)) (m₀ := ev (mS n a))
        ⟨_, _, _, _, dB, dC, dP, dM, hE, hMc⟩ ?_ ?_ ?_ ?_ <;>
      filter_upwards [hev] with y hy <;> simp [hbF, hcF, hpF, hmF, hy]
    · have hev : ∀ᶠ y in 𝓝 x, ¬ y ≤ x₁ := by
        filter_upwards [Ioi_mem_nhds hgt] with y hy using not_le.2 hy
      refine solvesAt_congr (hsolF x ⟨hgt, hx.2⟩) ?_ ?_ ?_ ?_ <;>
      filter_upwards [hev] with y hy <;> simp [hbF, hcF, hpF, hmF, hy]
  have hx₁ρ := hρ x₁ ⟨hx₁0, le_rfl⟩
  obtain ⟨sB, sC, sP, sM⟩ := center_hasDerivAt (a := a) hn hx₁ρ
  have hbF₁ : bF x₁ = ev (bS n a) x₁ := by simp [hbF]
  have hcF₁ : cF x₁ = ev (cS n a) x₁ := by simp [hcF]
  have hpF₁ : pF x₁ = ev (pS n a) x₁ := by simp [hpF]
  have hmF₁ : mF x₁ = ev (mS n a) x₁ := by simp [hmF]
  have hval := series_eq_formula (a := a) hn ha hx₁ρ hx₁0 hxc1.1
  have hchi : χ (yc n a x₁) = chic n a x₁ := hb₁
  have hYl' : Tendsto Y (𝓝[>] x₁) (𝓝 (yc n a x₁)) := hYl.mono_left (nhdsWithin_mono x₁ Ioi_subset_Ici_self)
  have hYmem : ∀ᶠ x in 𝓝[>] x₁, Y x ∈ Ioc 1 (yc n a x₁) := by
    filter_upwards [Ioo_mem_nhdsGT hxc] with x hx using Ioo_subset_Ioc_self (hYI x hx)
  have hYl'' : Tendsto Y (𝓝[>] x₁) (𝓝[Ioc 1 (yc n a x₁)] (yc n a x₁)) :=
    tendsto_nhdsWithin_iff.2 ⟨hYl', hYmem⟩
  have hχl : Tendsto (fun x => χ (Y x)) (𝓝[>] x₁) (𝓝 (χ (yc n a x₁))) :=
    (hχcont _ ⟨hy1, le_rfl⟩).tendsto.comp hYl''
  have hWl : Tendsto (fun x => Y x - 1) (𝓝[>] x₁) (𝓝 (yc n a x₁ - 1)) := hYl'.sub_const 1
  have hΨl : Tendsto (fun x => 1 - χ (Y x)) (𝓝[>] x₁) (𝓝 (1 - χ (yc n a x₁))) :=
    tendsto_const_nhds.sub hχl
  obtain ⟨tb, tp, tm⟩ := formula_tendsto (n := n) (a := a) (w₁ := yc n a x₁ - 1) (ψ₁ := 1 - χ (yc n a x₁))
    (by linarith) (by linarith) hWl hΨl
  have tc : Tendsto (fun x => cw x (Y x - 1)) (𝓝[>] x₁) (𝓝 (cw x₁ (yc n a x₁ - 1))) := by
    unfold cw
    exact ((continuousAt_id.tendsto).mono_left nhdsWithin_le_nhds).mul (hWl.const_add 1)
  have vb : bF x₁ = bw n a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hbF₁, hval.1, hchi]
  have vc : cF x₁ = cw x₁ (yc n a x₁ - 1) := by rw [hcF₁, hval.2.1]
  have vp : pF x₁ = pw a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hpF₁, hval.2.2.1, hchi]
  have vm : mF x₁ = mw a (yc n a x₁ - 1) (1 - χ (yc n a x₁)) := by rw [hmF₁, hval.2.2.2, hchi]
  have cb : ContinuousAt bF x₁ := continuousAt_glue (g := ev (bS n a)) (F := fun x => bw n a (Y x - 1) (1 - χ (Y x))) hxc
    sB.continuousAt (fun y hy => by simp [hbF, hy]) (fun y hy => by simp [hbF, not_le.2 hy.1]) (by rw [vb]; exact tb)
  have cc : ContinuousAt cF x₁ := continuousAt_glue (g := ev (cS n a)) (F := fun x => cw x (Y x - 1)) hxc
    sC.continuousAt (fun y hy => by simp [hcF, hy]) (fun y hy => by simp [hcF, not_le.2 hy.1]) (by rw [vc]; exact tc)
  have cp : ContinuousAt pF x₁ := continuousAt_glue (g := ev (pS n a)) (F := fun x => pw a (Y x - 1) (1 - χ (Y x))) hxc
    sP.continuousAt (fun y hy => by simp [hpF, hy]) (fun y hy => by simp [hpF, not_le.2 hy.1]) (by rw [vp]; exact tp)
  have cm : ContinuousAt mF x₁ := continuousAt_glue (g := ev (mS n a)) (F := fun x => mw a (Y x - 1) (1 - χ (Y x))) hxc
    sM.continuousAt (fun y hy => by simp [hmF, hy]) (fun y hy => by simp [hmF, not_le.2 hy.1]) (by rw [vm]; exact tm)
  have hδ : 0 < min x₁ (xc - x₁) := lt_min hx₁0 (by linarith)
  have hloc : ∀ y ∈ Ioo (x₁ - min x₁ (xc - x₁)) (x₁ + min x₁ (xc - x₁)), y ≠ x₁ →
      ∃ b' c' p' m' : ℝ, HasDerivAt bF b' y ∧ HasDerivAt cF c' y ∧ HasDerivAt pF p' y ∧ HasDerivAt mF m' y ∧
        Eqs n y (bF y) (cF y) (pF y) (mF y) b' c' p' m' := by
    intro y hy hne
    have hy' : y ∈ Ioo 0 xc := ⟨by linarith [hy.1, min_le_left x₁ (xc - x₁)],
      by linarith [hy.2, min_le_right x₁ (xc - x₁)]⟩
    obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hpoint y hy' hne
    exact ⟨b', c', p', m', h1, h2, h3, h4, h5⟩
  have h1 : x₁ - cF x₁ ≠ 0 := by rw [hcF₁]; linarith [hxc1.1]
  have h2 : x₁ + cF x₁ ≠ 0 := by rw [hcF₁]; linarith [hxc1.1]
  have hatx₁ : SolvesAt n bF cF pF mF x₁ := by
    obtain ⟨b', c', p', m', h1', h2', h3', h4', h5'⟩ :=
      glue_solves (n := n) hδ cb cc cp cm hx₁0.ne' h1 h2 hloc
    refine ⟨b', c', p', m', h1', h2', h3', h4', h5', ?_⟩
    rw [hbF₁, hcF₁, hpF₁, hmF₁]
    exact center_M (a := a) hn hx₁ρ hx₁0.ne'
  refine ⟨xc, Y, hxc, hlim, fun x hx => ⟨hYI x hx, hYX x hx⟩, hYxc, bF, cF, pF, mF, ?_, ?_, ?_, ?_, ?_⟩
  · intro x hx
    simp [hbF, hcF, hpF, hmF, hx.2]
  · intro x hx
    simp [hbF, hcF, hpF, hmF, not_le.2 hx.1]
  · intro x hx
    by_cases hx1 : x = x₁
    · subst hx1; exact hatx₁
    · exact hpoint x hx hx1
  · intro x hx
    by_cases hle : x ≤ x₁
    · have := (hst x ⟨hx.1, hle⟩).1
      simpa [hcF, hle] using this
    · have hY1 := (hYI x ⟨not_le.1 hle, hx.2⟩).1
      rw [show cF x = cw x (Y x - 1) by simp [hcF, hle]]
      unfold cw
      nlinarith [hx.1]
  · have hT : Tendsto (fun x => x * (Y x - 1)) (𝓝[<] xc) (𝓝 (xc * (1 - 1))) :=
      ((continuousAt_id.tendsto).mono_left nhdsWithin_le_nhds).mul (hYxc.sub_const 1)
    rw [sub_self, mul_zero] at hT
    refine hT.congr' ?_
    filter_upwards [Ioo_mem_nhdsLT hxc] with x hx
    rw [show cF x = cw x (Y x - 1) by simp [hcF, not_le.2 hx.1]]
    unfold cw
    ring

/-- **Row 97, item 3.** For n > 1 and N > n/2 there are a > 0 with 2a² = 1 − n/(2N), 0 < x₁ < x_c and fields b, c, p, m on
(0, x_c) that equal the center's series on (0, x₁], solve E1–E4 and M = 0 on all of (0, x_c), have c > x there and
c − x → 0 at x_c. -/
theorem exists_solution_to_cone {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ a x₁ xc : ℝ, ∃ b c p m : ℝ → ℝ, 0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ 0 < x₁ ∧ x₁ < xc ∧
      (∀ x ∈ Ioc 0 x₁, b x = ev (bS n a) x ∧ c x = ev (cS n a) x ∧ p x = ev (pS n a) x ∧ m x = ev (mS n a) x) ∧
      Solves n b c p m (Ioo 0 xc) ∧ (∀ x ∈ Ioo 0 xc, x < c x) ∧ Tendsto (fun x => c x - x) (𝓝[<] xc) (𝓝 0) := by
  obtain ⟨a, x₁, χ, hv, hg⟩ := center_data_exists hn hN
  obtain ⟨xc, Y, hxc, -, -, -, b, c, p, m, hser, -, hsol, hlt, hlim⟩ := lift_core hn hN hv hg
  exact ⟨a, x₁, xc, b, c, p, m, hv.1, hv.2.1, hv.2.2.1, hxc, hser, hsol, hlt, hlim⟩

end

end DSS.EchoFreeLift
