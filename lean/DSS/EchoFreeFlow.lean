import Mathlib
import DSS.EchoFreeCone

/-!
# Theorem 1, step 2: the plane flow depends continuously on N (proof/FORMAL.md row 85; #1329)

The plane system of `DSS/EchoFreeCone.lean`, dχ/dy = `fld κ N y χ` with κ = 2N/n − 1, for solutions that stay in the cone
0 < χ, y χ < 1 on [a, b], a > 1.

* `fld_lip_joint`: `fld` is Lipschitz in (κ, N, y, χ) on a box with y ≥ a > 1 and 0 ≤ χ ≤ 1/a (it is C¹ there, the bracket is positive).
* `flow_compare`: two cone solutions with parameters (κ, N), (κ', N') differ at y by at most
  `gronwallBound δ K (K (|κ − κ'| + |N − N'|)) (c − y)` when they differ by at most δ at c (Grönwall, run backward in y).
* `chi_lip`: a cone solution is Lipschitz in y with constant 2N/(a² − 1) (`fld_bound`).
* `flow_cont`: if the starts (Y N, X N) of solutions χ N on (1, Y N] are continuous at N₀, then N ↦ χ N y₀ is continuous at N₀ for
  every y₀ in (1, Y N₀). The two start points differ, so both solutions are compared at min (Y N) (Y N₀).

No hypothesis.
-/

namespace DSS.EchoFreeFlow

open Set Filter Topology DSS.EchoFreeCone

noncomputable section

/-- `fld` is Lipschitz in all four of its arguments on a box with y ≥ a > 1, 0 ≤ χ ≤ 1/a. -/
theorem fld_lip_joint {κhi Nlo Nhi a b : ℝ} (ha : 1 < a) :
    ∃ K : NNReal, LipschitzOnWith K (fun p : ℝ × ℝ × ℝ × ℝ => fld p.1 p.2.1 p.2.2.1 p.2.2.2)
      (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) := by
  have hcd : ContDiffOn ℝ 1 (fun p : ℝ × ℝ × ℝ × ℝ => fld p.1 p.2.1 p.2.2.1 p.2.2.2)
      (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) := by
    unfold fld br
    refine ContDiffOn.div ?_ ?_ ?_
    · fun_prop
    · fun_prop
    · intro p hp
      have := br_pos hp.1.1 (lt_of_lt_of_le ha hp.2.2.1.1) p.2.2.2
      unfold br at this
      exact this.ne'
  have hcvx : Convex ℝ (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) :=
    (convex_Icc _ _).prod ((convex_Icc _ _).prod ((convex_Icc _ _).prod (convex_Icc _ _)))
  have hcpt : IsCompact (Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a)) :=
    isCompact_Icc.prod (isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc))
  obtain ⟨K, hK⟩ := hcd.exists_lipschitzOnWith (by norm_num) hcvx hcpt
  exact ⟨K, hK⟩

/-- **Grönwall in the cone, backward in y.** Two solutions of the plane system with parameters (κ, N), (κ', N') on [a, b]
inside the cone differ at y by at most `gronwallBound δ K (K (|κ − κ'| + |N − N'|)) (b − y)` when they differ by at most δ at b. -/
theorem flow_compare {κhi Nlo Nhi a b : ℝ} (ha : 1 < a) :
    ∃ K : ℝ, 0 < K ∧ ∀ (c κ κ' N N' δ : ℝ) (χ χ' : ℝ → ℝ), a ≤ c → c ≤ b →
      0 ≤ κ → κ ≤ κhi → 0 ≤ κ' → κ' ≤ κhi → Nlo ≤ N → N ≤ Nhi → Nlo ≤ N' → N' ≤ Nhi →
      (∀ y ∈ Icc a c, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a c) y) →
      (∀ y ∈ Icc a c, 0 < χ y ∧ y * χ y < 1) →
      (∀ y ∈ Icc a c, HasDerivWithinAt χ' (fld κ' N' y (χ' y)) (Icc a c) y) →
      (∀ y ∈ Icc a c, 0 < χ' y ∧ y * χ' y < 1) →
      |χ c - χ' c| ≤ δ →
      ∀ y ∈ Icc a c, |χ y - χ' y| ≤ gronwallBound δ K (K * (|κ - κ'| + |N - N'|)) (c - y) := by
  obtain ⟨K0, hK0⟩ := fld_lip_joint (κhi := κhi) (Nlo := Nlo) (Nhi := Nhi) (a := a) (b := b) ha
  refine ⟨(K0 : ℝ) + 1, by positivity, ?_⟩
  intro c κ κ' N N' δ χ χ' hac hcb hκ0 hκ1 hκ0' hκ1' hN0 hN1 hN0' hN1' hχd hχc hχ'd hχ'c hδ
  have hy1 : ∀ y ∈ Icc a b, 1 < y := fun y hy => lt_of_lt_of_le ha hy.1
  have hsubc : Icc a c ⊆ Icc a b := Icc_subset_Icc le_rfl hcb
  have hmem : ∀ {y u : ℝ}, y ∈ Icc a b → 0 < u → y * u < 1 → u ∈ Icc 0 (1 / y) := by
    intro y u hy h0 h1
    have hyp : 0 < y := by linarith [hy1 y hy]
    exact ⟨h0.le, by rw [le_div_iff₀ hyp]; linarith⟩
  have hbox : ∀ {κ N y u : ℝ}, 0 ≤ κ → κ ≤ κhi → Nlo ≤ N → N ≤ Nhi → y ∈ Icc a b → u ∈ Icc 0 (1 / y) →
      (κ, N, y, u) ∈ Icc 0 κhi ×ˢ Icc Nlo Nhi ×ˢ Icc a b ×ˢ Icc 0 (1 / a) := by
    intro κ N y u h1 h2 h3 h4 hy hu
    refine ⟨⟨h1, h2⟩, ⟨h3, h4⟩, hy, hu.1, hu.2.trans ?_⟩
    exact one_div_le_one_div_of_le (by linarith) hy.1
  set K' : NNReal := K0 + 1 with hK'
  have hKc : ((K' : NNReal) : ℝ) = (K0 : ℝ) + 1 := by simp [hK']
  have hlip : ∀ y ∈ Icc a b, LipschitzOnWith K' (fun u => fld κ' N' y u) (Icc 0 (1 / y)) := by
    intro y hy
    refine LipschitzOnWith.of_dist_le_mul fun u hu v hv => ?_
    have := hK0.dist_le_mul _ (hbox hκ0' hκ1' hN0' hN1' hy hu) _ (hbox hκ0' hκ1' hN0' hN1' hy hv)
    have e : dist ((κ', N', y, u) : ℝ × ℝ × ℝ × ℝ) (κ', N', y, v) = dist u v := by
      simp [Prod.dist_eq]
    rw [e] at this
    refine this.trans ?_
    have : (K0 : ℝ) ≤ K' := by rw [hKc]; linarith
    exact mul_le_mul_of_nonneg_right this dist_nonneg
  set f : ℝ → ℝ := fun t => χ (-t) with hf
  set g : ℝ → ℝ := fun t => χ' (-t) with hg
  have hnh : ∀ t ∈ Ico (-c) (-a), Icc a c ∈ 𝓝[Iic (-t)] (-t) := fun t ht => by
    have hlt : a < -t := by linarith [ht.2]
    exact mem_nhdsLE_iff_exists_Icc_subset.2 ⟨a, hlt, Icc_subset_Icc le_rfl (by linarith [ht.1])⟩
  have hfd : ∀ {κ N : ℝ} {cc : ℝ → ℝ}, (∀ y ∈ Icc a c, HasDerivWithinAt cc (fld κ N y (cc y)) (Icc a c) y) →
      ∀ t ∈ Ico (-c) (-a), HasDerivWithinAt (fun t => cc (-t)) (-fld κ N (-t) (cc (-t))) (Ici t) t := by
    intro κ N cc hc t ht
    have hy : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have h1 := (hc (-t) hy).mono_of_mem_nhdsWithin (hnh t ht)
    have h2 : HasDerivWithinAt (fun t : ℝ => -t) (-1) (Ici t) t := (hasDerivWithinAt_id t (Ici t)).neg
    have hmaps : MapsTo (fun t : ℝ => -t) (Ici t) (Iic (-t)) := fun s hs => by
      simp only [mem_Iic, mem_Ici] at *; linarith
    have h3 := h1.scomp t h2 hmaps
    refine h3.congr_deriv ?_
    simp only [smul_eq_mul]; ring
  have hcont : ∀ {κ N : ℝ} {cc : ℝ → ℝ}, (∀ y ∈ Icc a c, HasDerivWithinAt cc (fld κ N y (cc y)) (Icc a c) y) →
      ContinuousOn (fun t => cc (-t)) (Icc (-c) (-a)) := by
    intro κ N cc hc
    have h1 : ContinuousOn cc (Icc a c) := fun y hy => (hc y hy).continuousWithinAt
    exact h1.comp continuousOn_neg (fun t ht => ⟨by linarith [ht.2], by linarith [ht.1]⟩)
  have key := dist_le_of_approx_trajectories_ODE_of_mem (v := fun t u => -fld κ' N' (-t) u)
    (s := fun t => Icc 0 (1 / (-t))) (K := K') (f := f) (g := g)
    (f' := fun t => -fld κ N (-t) (χ (-t))) (g' := fun t => -fld κ' N' (-t) (χ' (-t)))
    (a := -c) (b := -a) (εf := (K' : ℝ) * (|κ - κ'| + |N - N'|)) (εg := 0) (δ := δ) ?_ (hcont hχd) (hfd hχd) ?_ ?_
    (hcont hχ'd) (hfd hχ'd) ?_ ?_ ?_
  · intro y hy
    have := key (-y) ⟨by linarith [hy.2], by linarith [hy.1]⟩
    simp only [hf, hg, neg_neg, Real.dist_eq] at this
    have e : -y - -c = c - y := by ring
    rw [e, add_zero] at this
    rw [← hKc]
    exact this
  · intro t ht
    have hy : -t ∈ Icc a b := hsubc ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have h := hlip (-t) hy
    refine LipschitzOnWith.of_dist_le_mul fun u hu v hv => ?_
    have := h.dist_le_mul u hu v hv
    simp only [Real.dist_eq] at this ⊢
    rw [show -fld κ' N' (-t) u - -fld κ' N' (-t) v = -(fld κ' N' (-t) u - fld κ' N' (-t) v) by ring, abs_neg]
    exact this
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    have hy : -t ∈ Icc a b := hsubc hyc
    have hu := hmem hy (hχc (-t) hyc).1 (hχc (-t) hyc).2
    have := hK0.dist_le_mul _ (hbox hκ0 hκ1 hN0 hN1 hy hu) _ (hbox hκ0' hκ1' hN0' hN1' hy hu)
    have e : dist ((κ, N, -t, χ (-t)) : ℝ × ℝ × ℝ × ℝ) (κ', N', -t, χ (-t)) ≤ |κ - κ'| + |N - N'| := by
      simp only [Prod.dist_eq, Real.dist_eq, dist_self]
      refine max_le ?_ (max_le ?_ (by positivity))
      · linarith [abs_nonneg (N - N')]
      · linarith [abs_nonneg (κ - κ')]
    simp only [Real.dist_eq] at this ⊢
    rw [show -fld κ N (-t) (χ (-t)) - -fld κ' N' (-t) (χ (-t)) =
      -(fld κ N (-t) (χ (-t)) - fld κ' N' (-t) (χ (-t))) by ring, abs_neg]
    refine this.trans ?_
    have hK0K : (K0 : ℝ) ≤ K' := by rw [hKc]; linarith
    calc (K0 : ℝ) * dist ((κ, N, -t, χ (-t)) : ℝ × ℝ × ℝ × ℝ) (κ', N', -t, χ (-t)) ≤ K' * (|κ - κ'| + |N - N'|) := by
          exact mul_le_mul hK0K e dist_nonneg (by positivity)
      _ = _ := by ring
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    exact hmem (hsubc hyc) (hχc (-t) hyc).1 (hχc (-t) hyc).2
  · intro t ht
    simp [hg]
  · intro t ht
    have hyc : -t ∈ Icc a c := ⟨by linarith [ht.2], by linarith [ht.1]⟩
    exact hmem (hsubc hyc) (hχ'c (-t) hyc).1 (hχ'c (-t) hyc).2
  · simpa [hf, hg, Real.dist_eq] using hδ

/-- A solution in the cone is Lipschitz in y with constant 2N/(a² − 1). -/
theorem chi_lip {κ N a b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a)
    (hd : ∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y)
    (hc : ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1) {y y' : ℝ} (hy : y ∈ Icc a b) (hy' : y' ∈ Icc a b) :
    |χ y - χ y'| ≤ 2 * N / (a ^ 2 - 1) * |y - y'| := by
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := χ) (f' := fun y => fld κ N y (χ y))
    (s := Icc a b) (C := 2 * N / (a ^ 2 - 1)) hd (fun x hx => ?_) (convex_Icc a b) hy' hy
  · simpa [Real.norm_eq_abs] using this
  · have hxp : 0 < x := by linarith [hx.1]
    obtain ⟨h0, h1⟩ := hc x hx
    rw [Real.norm_eq_abs]
    exact fld_bound hκ hN ha hx h0.le (by rw [le_div_iff₀ hxp]; linarith)

/-- **Continuity of the plane flow in the parameter and the start.** If the starts (Y N, X N) are continuous at N₀ and the
solutions χ N of dχ/dy = `fld` with κ = 2N/n − 1 on (1, Y N] stay in the cone, then N ↦ χ N y₀ is continuous at N₀
for every y₀ in (1, Y N₀). -/
theorem flow_cont {n N0 y0 : ℝ} {Y X : ℝ → ℝ} {χ : ℝ → ℝ → ℝ} (hn : 1 < n) (hN0 : 0 < N0)
    (hY : ContinuousAt Y N0) (hX : ContinuousAt X N0) (hy0 : 1 < y0) (hy0Y : y0 < Y N0)
    (hsol : ∀ᶠ N in 𝓝 N0, n / 2 < N ∧ (∀ y ∈ Ioc 1 (Y N), HasDerivWithinAt (χ N) (fld (2 * N / n - 1) N y (χ N y)) (Ioc 1 (Y N)) y) ∧
      (∀ y ∈ Ioc 1 (Y N), 0 < χ N y ∧ y * χ N y < 1) ∧ χ N (Y N) = X N) :
    ContinuousAt (fun N => χ N y0) N0 := by
  have hn0 : 0 < n := by linarith
  obtain ⟨hnN0, -⟩ := hsol.self_of_nhds
  set κhi : ℝ := 2 * (2 * N0) / n - 1 with hκhi
  obtain ⟨K, hK, hcmp⟩ := flow_compare (κhi := κhi) (Nlo := N0 / 2) (Nhi := 2 * N0) (a := y0) (b := Y N0) hy0
  set M : ℝ := 2 * (2 * N0) / (y0 ^ 2 - 1) with hM
  have hy02 : 0 < y0 ^ 2 - 1 := by nlinarith
  have hM0 : 0 ≤ M := by positivity
  have hev : ∀ᶠ N in 𝓝 N0, N0 / 2 < N ∧ N < 2 * N0 ∧ y0 < Y N := by
    have h1 : ∀ᶠ N in 𝓝 N0, N0 / 2 < N := lt_mem_nhds (show N0 / 2 < N0 by linarith)
    have h2 : ∀ᶠ N in 𝓝 N0, N < 2 * N0 := gt_mem_nhds (show N0 < 2 * N0 by linarith)
    exact h1.and (h2.and (hY.eventually (lt_mem_nhds hy0Y)))
  set δf : ℝ → ℝ := fun N => |X N - X N0| + M * |Y N - Y N0| with hδf
  set εf : ℝ → ℝ := fun N => K * (|(2 * N / n - 1) - (2 * N0 / n - 1)| + |N - N0|) with hεf
  have hG : ContinuousAt (fun N => gronwallBound (δf N) K (εf N) (Y N0 - y0)) N0 := by
    have hform : ∀ N, gronwallBound (δf N) K (εf N) (Y N0 - y0) =
        δf N * Real.exp (K * (Y N0 - y0)) + εf N / K * (Real.exp (K * (Y N0 - y0)) - 1) := fun N => by
      rw [gronwallBound_of_K_ne_0 hK.ne']
    simp only [hform]
    have c1 : ContinuousAt δf N0 := by
      simp only [hδf]
      exact ((hX.sub continuousAt_const).abs).add (((hY.sub continuousAt_const).abs).const_mul M)
    have c2 : ContinuousAt εf N0 := by
      simp only [hεf]
      refine continuousAt_const.mul (ContinuousAt.add ?_ ?_)
      · exact (((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const |>.sub continuousAt_const).abs
      · exact (continuousAt_id.sub continuousAt_const).abs
    exact (c1.mul continuousAt_const).add ((c2.div_const K).mul continuousAt_const)
  have hG0 : gronwallBound (δf N0) K (εf N0) (Y N0 - y0) = 0 := by
    have h1 : δf N0 = 0 := by simp [hδf]
    have h2 : εf N0 = 0 := by simp [hεf]
    rw [h1, h2, gronwallBound_ε0_δ0]
  have hGt := hG.tendsto
  rw [hG0] at hGt
  show Tendsto (fun N => χ N y0) (𝓝 N0) (𝓝 (χ N0 y0))
  rw [tendsto_iff_dist_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ hGt
  obtain ⟨-, hd0, hc0, hinit0⟩ := hsol.self_of_nhds
  filter_upwards [hev, hsol] with N hN hsolN
  obtain ⟨hN1, hN2, hyN⟩ := hN
  obtain ⟨hnN, hdN, hcN, hinit⟩ := hsolN
  have hN0pos : 0 < N := by linarith
  have hc1 : y0 ≤ min (Y N) (Y N0) := le_min hyN.le hy0Y.le
  have hc2 : min (Y N) (Y N0) ≤ Y N0 := min_le_right _ _
  have hsubN : Icc y0 (min (Y N) (Y N0)) ⊆ Ioc 1 (Y N) := fun y hy => ⟨by linarith [hy.1], hy.2.trans (min_le_left _ _)⟩
  have hsub0 : Icc y0 (min (Y N) (Y N0)) ⊆ Ioc 1 (Y N0) := fun y hy => ⟨by linarith [hy.1], hy.2.trans (min_le_right _ _)⟩
  have hκN : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ0 : 0 ≤ 2 * N0 / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκN' : 2 * N / n - 1 ≤ κhi := by
    rw [hκhi]; have : 2 * N / n ≤ 2 * (2 * N0) / n := by gcongr
    linarith
  have hκ0' : 2 * N0 / n - 1 ≤ κhi := by
    rw [hκhi]; have : 2 * N0 / n ≤ 2 * (2 * N0) / n := by gcongr; linarith
    linarith
  have hinitd : |χ N (min (Y N) (Y N0)) - χ N0 (min (Y N) (Y N0))| ≤ δf N := by
    have hlN : ∀ {y y' : ℝ}, y ∈ Icc y0 (Y N) → y' ∈ Icc y0 (Y N) → |χ N y - χ N y'| ≤ 2 * N / (y0 ^ 2 - 1) * |y - y'| :=
      fun {y y'} hy hy' => chi_lip (κ := 2 * N / n - 1) (N := N) (a := y0) (b := Y N) hκN hN0pos hy0
        (fun y hy => (hdN y ⟨by linarith [hy.1], hy.2⟩).mono (fun z hz => ⟨by linarith [hz.1], hz.2⟩))
        (fun y hy => hcN y ⟨by linarith [hy.1], hy.2⟩) hy hy'
    have hl0 : ∀ {y y' : ℝ}, y ∈ Icc y0 (Y N0) → y' ∈ Icc y0 (Y N0) → |χ N0 y - χ N0 y'| ≤ 2 * N0 / (y0 ^ 2 - 1) * |y - y'| :=
      fun {y y'} hy hy' => chi_lip (κ := 2 * N0 / n - 1) (N := N0) (a := y0) (b := Y N0) hκ0 hN0 hy0
        (fun y hy => (hd0 y ⟨by linarith [hy.1], hy.2⟩).mono (fun z hz => ⟨by linarith [hz.1], hz.2⟩))
        (fun y hy => hc0 y ⟨by linarith [hy.1], hy.2⟩) hy hy'
    have hMN : 2 * N / (y0 ^ 2 - 1) ≤ M := by rw [hM]; gcongr
    have hMN0 : 2 * N0 / (y0 ^ 2 - 1) ≤ M := by rw [hM]; gcongr; linarith
    rcases le_total (Y N) (Y N0) with h | h
    · rw [min_eq_left h, hinit]
      have h1 := hl0 (y := Y N) (y' := Y N0) ⟨hyN.le, h⟩ ⟨hy0Y.le, le_rfl⟩
      rw [hinit0] at h1
      have h2 : |χ N0 (Y N) - X N0| ≤ M * |Y N - Y N0| :=
        h1.trans (mul_le_mul_of_nonneg_right hMN0 (abs_nonneg _))
      calc |X N - χ N0 (Y N)| ≤ |X N - X N0| + |X N0 - χ N0 (Y N)| := abs_sub_le _ _ _
        _ = |X N - X N0| + |χ N0 (Y N) - X N0| := by rw [abs_sub_comm (X N0)]
        _ ≤ δf N := by simp only [hδf]; linarith
    · rw [min_eq_right h, hinit0]
      have h1 := hlN (y := Y N0) (y' := Y N) ⟨hy0Y.le, h⟩ ⟨hyN.le, le_rfl⟩
      rw [hinit] at h1
      have h2 : |χ N (Y N0) - X N| ≤ M * |Y N0 - Y N| :=
        h1.trans (mul_le_mul_of_nonneg_right hMN (abs_nonneg _))
      calc |χ N (Y N0) - X N0| ≤ |χ N (Y N0) - X N| + |X N - X N0| := abs_sub_le _ _ _
        _ ≤ δf N := by simp only [hδf]; rw [abs_sub_comm (Y N0)] at h2; linarith
  have hmain := hcmp (min (Y N) (Y N0)) (2 * N / n - 1) (2 * N0 / n - 1) N N0 (δf N) (χ N) (χ N0) hc1 hc2 hκN hκN' hκ0 hκ0'
    hN1.le hN2.le (by linarith) (by linarith)
    (fun y hy => (hdN y (hsubN hy)).mono (fun z hz => hsubN hz))
    (fun y hy => hcN y (hsubN hy))
    (fun y hy => (hd0 y (hsub0 hy)).mono (fun z hz => hsub0 hz))
    (fun y hy => hc0 y (hsub0 hy)) hinitd y0 ⟨le_rfl, hc1⟩
  rw [Real.dist_eq]
  refine hmain.trans ?_
  have hδ0 : 0 ≤ δf N := by simp only [hδf]; positivity
  have hε0 : 0 ≤ K * (|(2 * N / n - 1) - (2 * N0 / n - 1)| + |N - N0|) := by positivity
  exact gronwallBound_mono hδ0 hε0 hK.le (by linarith [hc2])

end

end DSS.EchoFreeFlow
