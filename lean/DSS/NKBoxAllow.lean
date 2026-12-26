import DSS.NKBoxShift

/-!
# The program's allowance `d N 2⁻³⁰` for the rounded nodes follows (nk_box.py:134; proof/A_all.md §7; row 77; #1329)

`nk_box.py` lowers `cos(πd/(2N))` by `d N 2⁻³⁰` because its nodes are rounded to `2⁻³⁰`. This file proves that the allowance is
enough, by Bernstein's inequality in `θ` instead of Cauchy's estimate (`NKBoxShift`):

* `arccos_shift`: `|arccos y − θ_j| ≤ 1.01 N δ` when `|y − cos θ_j| ≤ δ = 2⁻³¹`, `N ≤ 1000` (`θ_j = (2j+1)π/(2N)` has
  `sin θ_j ≥ 1/N`, so `arccos` is `1.01 N`-Lipschitz on the interval).
* `cpoly_shift`: a polynomial `Σ_{k ≤ d} c_k T_k` bounded by `S` on `[−1, 1]` changes by at most `d S · 1.01 N δ` between the zero
  `cos θ_j` of `T_N` and a point `y` within `δ` of it.
* `ez_shift`: Ehlich–Zeller for the rounded nodes with the factor `cos(πd/(2N)) − d N 2⁻³⁰`.
* `box_bound_prog`: `‖f(x)‖ ≤ (m + ε)/c + ε` for `f` analytic on `Ell ϱ` with `‖f(rnode N j)‖ ≤ m` and
  `c + d N 2⁻³⁰ ≤ cos(πd/(2N))`: the formula of `nk_box.py`'s `join`, with no shift term.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBoxAllow

open Metric Set Finset DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith Polynomial.Chebyshev

/-- `δ = 2⁻³¹`, the half of the rounding step `2⁻³⁰`. -/
noncomputable def δr : ℝ := (2 : ℝ)⁻¹ / 2 ^ 30

theorem δr_pos : 0 < δr := by unfold δr; positivity

theorem δr_small : δr < 1 / 10 ^ 9 := by unfold δr; norm_num

theorem sin_half_ge {N : ℕ} (hN : 1 ≤ N) : 1 / (N : ℝ) ≤ Real.sin (Real.pi / (2 * N)) := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have := Real.mul_le_sin (by positivity : 0 ≤ Real.pi / (2 * N)) (by
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    have : (1 : ℝ) ≤ N := by exact_mod_cast hN
    nlinarith [Real.pi_pos])
  have e : 2 / Real.pi * (Real.pi / (2 * N)) = 1 / N := by field_simp
  rwa [e] at this

theorem arccos_shift {N j : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hj : j < N) {y : ℝ} (hy : |y - node N j| ≤ δr) :
    |Real.arccos y - (2 * j + 1) / (2 * N) * Real.pi| ≤ 1.01 * N * δr := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have hNr1 : (N : ℝ) ≤ 1000 := by exact_mod_cast hN1
  set θ : ℝ := (2 * j + 1) / (2 * N) * Real.pi with hθ
  set α : ℝ := Real.pi / (2 * N) with hα
  have hα0 : 0 < α := by positivity
  have hαpi : α ≤ Real.pi / 2 := by
    rw [hα, div_le_div_iff₀ (by positivity) (by norm_num)]
    have : (1 : ℝ) ≤ N := by exact_mod_cast hN
    nlinarith [Real.pi_pos]
  have hjr : (j : ℝ) + 1 ≤ N := by exact_mod_cast hj
  have hθ1 : α ≤ θ := by
    rw [hθ, hα, div_mul_eq_mul_div, div_le_div_iff_of_pos_right (by positivity : (0 : ℝ) < 2 * N)]
    have : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    nlinarith [Real.pi_pos]
  have hθ2 : θ ≤ Real.pi - α := by
    rw [hθ, hα]
    have : (2 * (j : ℝ) + 1) / (2 * N) * Real.pi + Real.pi / (2 * N) = (j + 1) / N * Real.pi := by field_simp; ring
    have h2 : (j + 1 : ℝ) / N * Real.pi ≤ Real.pi := by
      rw [div_mul_eq_mul_div, div_le_iff₀ hNr]; nlinarith [Real.pi_pos]
    linarith
  have hnode : node N j = Real.cos θ := rfl
  have hcosα : |Real.cos θ| ≤ Real.cos α := by
    rw [abs_le]
    constructor
    · have : Real.cos (Real.pi - α) ≤ Real.cos θ :=
        Real.cos_le_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]) hθ2
      rw [Real.cos_pi_sub] at this; linarith
    · exact Real.cos_le_cos_of_nonneg_of_le_pi hα0.le (by linarith [Real.pi_pos]) hθ1
  set c₁ : ℝ := Real.cos α + δr with hc₁
  have hsinα : 1 / (N : ℝ) ≤ Real.sin α := sin_half_ge hN
  have hcosα0 : 0 ≤ Real.cos α := Real.cos_nonneg_of_mem_Icc ⟨by linarith [Real.pi_pos], hαpi⟩
  have hcosα1 : Real.cos α ≤ 1 := Real.cos_le_one _
  have hsq : Real.cos α ^ 2 + Real.sin α ^ 2 = 1 := by rw [add_comm]; exact Real.sin_sq_add_cos_sq α
  have hδ := δr_small
  have hδ0 := δr_pos
  have hden : 1 / (1.01 * (N : ℝ)) ^ 2 ≤ 1 - c₁ ^ 2 := by
    have h1 : 1 / (N : ℝ) ^ 2 ≤ Real.sin α ^ 2 := by
      rw [← one_div_pow]; exact pow_le_pow_left₀ (by positivity) hsinα 2
    have h2 : c₁ ^ 2 ≤ Real.cos α ^ 2 + 3 * δr := by
      rw [hc₁]; nlinarith
    have h3 : 1 / (1.01 * (N : ℝ)) ^ 2 + 3 * δr ≤ 1 / (N : ℝ) ^ 2 := by
      have hu0 : 1 / (1000 : ℝ) ^ 2 ≤ 1 / (N : ℝ) ^ 2 :=
        one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hNr.le hNr1 2)
      have hu : (1 : ℝ) / 1000000 ≤ 1 / (N : ℝ) ^ 2 := by
        calc (1 : ℝ) / 1000000 = 1 / (1000 : ℝ) ^ 2 := by norm_num
          _ ≤ _ := hu0
      have he : 1 / (1.01 * (N : ℝ)) ^ 2 = (1 / (N : ℝ) ^ 2) * (10000 / 10201) := by
        field_simp; norm_num
      have hδ' : δr < (1 : ℝ) / 1000000000 := by have := hδ; norm_num at this ⊢; linarith
      rw [he]
      linarith
    nlinarith
  have hc₁1 : c₁ < 1 := by
    have : 0 < 1 / (1.01 * (N : ℝ)) ^ 2 := by positivity
    nlinarith
  have hy1 : |y| ≤ c₁ := by
    calc |y| = |(y - Real.cos θ) + Real.cos θ| := by ring_nf
      _ ≤ |y - Real.cos θ| + |Real.cos θ| := abs_add_le _ _
      _ ≤ δr + Real.cos α := add_le_add (hnode ▸ hy) hcosα
      _ = c₁ := by rw [hc₁]; ring
  have hc₁0 : 0 ≤ c₁ := by rw [hc₁]; linarith
  have hKpos : 0 < √(1 - c₁ ^ 2) := Real.sqrt_pos.2 (by nlinarith [show 0 < 1 / (1.01 * (N : ℝ)) ^ 2 by positivity])
  have hK : 1 / √(1 - c₁ ^ 2) ≤ 1.01 * N := by
    have h1 : 1 / (1.01 * (N : ℝ)) ≤ √(1 - c₁ ^ 2) := by
      refine (Real.le_sqrt (by positivity) (by nlinarith [show 0 < 1 / (1.01 * (N : ℝ)) ^ 2 by positivity])).2 ?_
      rw [one_div_pow] at *
      exact hden
    exact (one_div_le hKpos (by positivity)).2 h1
  have hmv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (f := Real.arccos)
    (f' := fun t => -(1 / √(1 - t ^ 2))) (s := Icc (-c₁) c₁) (C := 1 / √(1 - c₁ ^ 2))
    (fun t ht => (Real.hasDerivAt_arccos (by intro h; have := ht.1; linarith) (by intro h; have := ht.2; linarith)).hasDerivWithinAt)
    (fun t ht => by
      rw [norm_neg, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      refine one_div_le_one_div_of_le hKpos (Real.sqrt_le_sqrt ?_)
      have : t ^ 2 ≤ c₁ ^ 2 := by nlinarith [ht.1, ht.2]
      linarith) (convex_Icc _ _) (x := Real.cos θ) (y := y)
    ⟨by have := (abs_le.1 hcosα).1; rw [hc₁]; linarith [δr_pos], by have := (abs_le.1 hcosα).2; rw [hc₁]; linarith [δr_pos]⟩
    ⟨(abs_le.1 hy1).1, (abs_le.1 hy1).2⟩
  have hac : Real.arccos (Real.cos θ) = θ := Real.arccos_cos (by linarith) (by linarith [Real.pi_pos])
  rw [hac] at hmv
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at hmv
  have hy' : |y - Real.cos θ| ≤ δr := hnode ▸ hy
  calc |Real.arccos y - θ| ≤ 1 / √(1 - c₁ ^ 2) * |y - Real.cos θ| := hmv
    _ ≤ 1.01 * N * δr := mul_le_mul hK hy' (abs_nonneg _) (by positivity)

theorem cpoly_cont (d : ℕ) (cf : ℕ → ℝ) : Continuous (cpoly d cf) := by
  unfold cpoly
  exact continuous_finsetSum _ fun k _ => continuous_const.mul (Polynomial.continuous _)

theorem exists_max (d : ℕ) (cf : ℕ → ℝ) : ∃ S : ℝ, 0 ≤ S ∧ (∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| ≤ S) ∧
    ∃ x : ℝ, |x| ≤ 1 ∧ |cpoly d cf x| = S := by
  obtain ⟨x, hx, hmax⟩ := (isCompact_Icc (a := (-1 : ℝ)) (b := 1)).exists_isMaxOn ⟨0, by norm_num⟩
    (continuous_abs.comp (cpoly_cont d cf)).continuousOn
  refine ⟨|cpoly d cf x|, abs_nonneg _, fun y hy => hmax ⟨(abs_le.1 hy).1, (abs_le.1 hy).2⟩, x, abs_le.2 hx, rfl⟩

/-- **A polynomial changes by at most `d S · 1.01 N δ` between a zero of `T_N` and the rounded node** (`δ = 2⁻³¹`). -/
theorem cpoly_shift {N j d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hj : j < N) (hd : 1 ≤ d) (cf : ℕ → ℝ) {S : ℝ}
    (hS : ∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| ≤ S) :
    |cpoly d cf (rnode N j) - cpoly d cf (node N j)| ≤ d * S * (1.01 * N * δr) := by
  have : NeZero d := ⟨by omega⟩
  have hS' : ∀ θ : ℝ, |DSS.NKBern.tre d cf θ| ≤ S := fun θ => by
    rw [DSS.NKBern.tre_eq_cpoly]; exact hS _ (Real.abs_cos_le_one θ)
  have hy1 : |rnode N j| ≤ 1 := abs_rnode_le N j
  have hy : |rnode N j - node N j| ≤ δr := abs_rnode_sub_le N j
  have hsh := arccos_shift hN hN1 hj hy
  set θ : ℝ := (2 * j + 1) / (2 * N) * Real.pi with hθ
  have hnode : node N j = Real.cos θ := rfl
  have hmv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (𝕜 := ℝ) (f := DSS.NKBern.tre d cf)
    (f' := fun t => (DSS.NKBern.dtrig d (DSS.NKBern.coefOf cf) t).re) (s := Set.univ) (C := d * S)
    (fun t _ => (DSS.NKBern.hasDerivAt_tre d cf t).hasDerivWithinAt)
    (fun t _ => by rw [Real.norm_eq_abs]; exact DSS.NKBern.bernstein_cos d cf hS' t) convex_univ
    (x := θ) (y := Real.arccos (rnode N j)) trivial trivial
  rw [Real.norm_eq_abs, Real.norm_eq_abs, DSS.NKBern.tre_eq_cpoly, DSS.NKBern.tre_eq_cpoly,
    Real.cos_arccos (abs_le.1 hy1).1 (abs_le.1 hy1).2, ← hnode] at hmv
  calc |cpoly d cf (rnode N j) - cpoly d cf (node N j)| ≤ d * S * |Real.arccos (rnode N j) - θ| := hmv
    _ ≤ d * S * (1.01 * N * δr) := mul_le_mul_of_nonneg_left hsh (mul_nonneg (Nat.cast_nonneg d) ((abs_nonneg _).trans (hS 0 (by norm_num))))

/-- Ehlich–Zeller for the rounded nodes, with the factor `c`. -/
def EZShift (N d : ℕ) (c : ℝ) : Prop :=
  ∀ (cf : ℕ → ℝ) (M : ℝ), (∀ j < N, |cpoly d cf (rnode N j)| ≤ M) → ∀ x : ℝ, |x| ≤ 1 → |cpoly d cf x| * c ≤ M

/-- **The program's allowance follows**: for `1 ≤ d < N ≤ 1000` the rounded nodes give Ehlich–Zeller with the factor
`cos(πd/(2N)) − d N 2⁻³⁰` (nk_box.py:134 lowers the cosine by `d N 2⁻³⁰`; the proof loses only `1.01 d N 2⁻³¹`). -/
theorem ez_shift {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hd : d < N) (hd1 : 1 ≤ d) :
    EZShift N d (ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ)) := by
  intro cf M hM x hx
  obtain ⟨S, hS0, hS, x₁, hx₁, hx₁S⟩ := exists_max d cf
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hM 0 (by omega))
  have hnodes : ∀ j < N, |cpoly d cf (node N j)| ≤ M + d * S * (1.01 * N * δr) := fun j hj => by
    have h1 := cpoly_shift hN hN1 hj hd1 cf hS
    have h2 := hM j hj
    calc |cpoly d cf (node N j)| = |cpoly d cf (rnode N j) - (cpoly d cf (rnode N j) - cpoly d cf (node N j))| := by ring_nf
      _ ≤ |cpoly d cf (rnode N j)| + |cpoly d cf (rnode N j) - cpoly d cf (node N j)| := abs_sub _ _
      _ ≤ _ := add_le_add h2 h1
  have hez := DSS.NKSzego.ehlichZeller_sharp (by omega : 0 < N) hd cf _ hnodes x₁ hx₁
  rw [hx₁S] at hez
  have hδ : (1.01 : ℝ) * δr ≤ (2 : ℝ) ^ (-30 : ℤ) := by
    unfold δr; rw [zpow_neg, zpow_ofNat]; norm_num
  have hdN : (0 : ℝ) ≤ d * N := by positivity
  have hc : S * (ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ)) ≤ M := by
    have : S * (d * N * (2 : ℝ) ^ (-30 : ℤ)) ≥ S * (d * N * (1.01 * δr)) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hδ hdN) hS0
    have e : (d : ℝ) * S * (1.01 * N * δr) = S * (d * N * (1.01 * δr)) := by ring
    rw [e] at hez
    rw [mul_sub]
    have h5 := sub_le_sub hez this
    rw [add_sub_cancel_right] at h5
    exact h5
  by_cases hneg : ezFactor N d - d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ 0
  · nlinarith [abs_nonneg (cpoly d cf x)]
  · push Not at hneg
    exact (mul_le_mul_of_nonneg_right (hS x hx) hneg.le).trans hc


section Vector

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem ez_banach_shift {N d : ℕ} {c : ℝ} (hEZ : EZShift N d c) (a : ℕ → V) {M : ℝ}
    (hM : ∀ j < N, ‖vpoly d a (rnode N j)‖ ≤ M) {x : ℝ} (hx : |x| ≤ 1) : ‖vpoly d a x‖ * c ≤ M := by
  obtain ⟨g, hg1, hgx⟩ := exists_dual_vector'' ℝ (vpoly d a x)
  have hc : ∀ y, cpoly d (fun k => g (a k)) y = g (vpoly d a y) := fun y => by
    unfold cpoly vpoly
    rw [map_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [map_smul, smul_eq_mul, mul_comm]
  have h := hEZ (fun k => g (a k)) M (fun j hj => by
    rw [hc]
    exact ((g.le_opNorm _).trans (mul_le_of_le_one_left (norm_nonneg _) hg1)).trans (hM j hj) |>.trans' (by
      rw [Real.norm_eq_abs])) x hx
  rw [hc, hgx] at h
  simpa [abs_of_nonneg (norm_nonneg _)] using h

/-- **The rounded nodes bound the box** (`nodes_to_box` with `rnode` and `EZShift`). -/
theorem nodes_to_box_shift {N d : ℕ} {c : ℝ} (hEZ : EZShift N d c) (hpos : 0 < c) (f : ℝ → V) (a : ℕ → V) {ε m : ℝ}
    (happ : ∀ x : ℝ, |x| ≤ 1 → ‖f x - vpoly d a x‖ ≤ ε) (hnode : ∀ j < N, ‖f (rnode N j)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f x‖ ≤ (m + ε) / c + ε := by
  have hp : ‖vpoly d a x‖ ≤ (m + ε) / c := by
    rw [le_div_iff₀ hpos]
    exact ez_banach_shift hEZ a (M := m + ε) (fun j hj => by
      have h1 := happ (rnode N j) (abs_rnode_le N j)
      calc ‖vpoly d a (rnode N j)‖ ≤ ‖f (rnode N j)‖ + ‖f (rnode N j) - vpoly d a (rnode N j)‖ := by
            calc ‖vpoly d a (rnode N j)‖ = ‖f (rnode N j) - (f (rnode N j) - vpoly d a (rnode N j))‖ := by congr 1; abel
              _ ≤ _ := norm_sub_le _ _
        _ ≤ m + ε := add_le_add (hnode j hj) h1) hx
  calc ‖f x‖ ≤ ‖vpoly d a x‖ + ‖f x - vpoly d a x‖ := by
        calc ‖f x‖ = ‖vpoly d a x + (f x - vpoly d a x)‖ := by congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (m + ε) / c + ε := add_le_add hp (happ x hx)

end Vector

/-- **`box_bound` with the program's formula** (`nk_box.py`'s `join`, no shift term): for `f` analytic on `Ell ϱ`, `‖f‖ ≤ B` there,
`‖f(rnode N j)‖ ≤ m`, `1 ≤ d < N ≤ 1000`, `c + d N 2⁻³⁰ ≤ cos(πd/(2N))` and `ε ≥ 2Bϱ^{-d}/(ϱ − 1)`:
`‖f(x)‖ ≤ (m + ε)/c + ε` on `[−1, 1]`. -/
theorem box_bound_prog {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {N d : ℕ} (hN : 1 ≤ N)
    (hN1 : N ≤ 1000) (hd : d < N) (hd1 : 1 ≤ d) {f : ℂ → V} {ϱ B m c ε : ℝ} (hϱ : 1 < ϱ)
    (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (hnode : ∀ j < N, ‖f (rnode N j : ℂ)‖ ≤ m)
    (hc0 : 0 < c) (hc : c + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ‖f (x : ℂ)‖ ≤ (m + ε) / c + ε := by
  have hEZ : EZShift N d c := fun cf M hM y hy => by
    have := ez_shift hN hN1 hd hd1 cf M hM y hy
    refine le_trans (mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)) this
    linarith
  have hser := DSS.NKCheb.chebCoeffs_of_ellipse hϱ hf hB
  have happ : ∀ y : ℝ, |y| ≤ 1 → ‖f (y : ℂ) - vpoly d (DSS.NKCheb.acheb fun z => f ((z + z⁻¹) / 2)) y‖ ≤ ε :=
    fun y hy => (DSS.NKNodes.tail_bound hser hϱ d hy).trans hε
  exact nodes_to_box_shift hEZ hc0 (fun y : ℝ => f (y : ℂ)) _ happ hnode hx

end DSS.NKBoxAllow
