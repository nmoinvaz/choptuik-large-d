import DSS.NKHypGrow

/-!
# The bound `dE` of `(H′ − H) Q(E)` from numbers at one point (`nk_box.py:91` `change`; #1329, leancurv, row 100)

`NKHypGrow` takes the bound of `(H_{e′} − H_e) Q(E)` over a cell (`NodeOK`: `dE1`, `dEx`; `NodeSigOK`: `dEσ`; `EllData.dE`) as a named hypothesis. Here it is derived from the
program's numbers at one point: a field `E_mid` (the stored midpoint of the fixed point `E`) with the sums `row_j` of its powers `j ≤ N`, the radius `eps` of its
enclosure of `E`, and `out`, the mass of `Q(E_mid)` above the power `N`. Two parts:

* at the powers `j ≤ N`, `E = H Q(E)` gives `(H′ − H) Q(E) = (h′_j/h_j − 1) E`, `|h′_j/h_j − 1| ≤ η_j = m de/((1 − e)(1 + low (m − 1)))`, `m = 2j + 2`
  (`hc_ratio`), and `|E_j| ≤ |E_mid,j| + |E − E_mid|_j`, so this part is at most `Σ_j η_j row_j + η_max eps`;
* above `N`, `|h′_j − h_j| ≤ 1 + gH` and `|Q(E)| ≤ |Q(E_mid)| + |Q(E_mid) − Q(E)|`, so this part is at most `(1 + gH)(out + qe)`.

`dE_bound` is this for any weight. `qe` is `qmov`, the move of `Q` that `grow_pairs` gives when `E` moves by `eps` (the secant of the program's `maj`, from the norms of
the fields at `E`), not the program's `q` (the Lipschitz constant of `Q` on the ball, which the Lean does not have in a weight): `dE_node`/`dE_ell` ask `qmov ≤ 2 eps`,
a check on the numbers at the point. The program's `dE = (Σ η_j row_j)(1 + 1e-9) + (1 + gH)(1 + η_max)(out + 2 eps)` (`dEprog`) is then at least the proved bound.
`NodeOK2`, `NodeSigOK2`, `EllData2` are `NodeOK`, `NodeSigOK`, `EllData` with `dE1`, `dEx`, `dEσ`, `dE` replaced by these numbers; `nodeOK_of_ok2`, `nodeSigOK_of_ok2`,
`ellData_of_data2` give back the old ones.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypDE

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKHypGrow Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The weight `v` kept on the power `j` only. -/
def rowW (j : ℕ) (v : Idx → ℝ) : Idx → ℝ := fun p => if p.1 = j then v p else 0

/-- The weight `v` kept on the powers above `N` only. -/
def tailW (N : ℕ) (v : Idx → ℝ) : Idx → ℝ := fun p => if N < p.1 then v p else 0

theorem rowW_le {j : ℕ} {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (p : Idx) : rowW j v p ≤ v p := by
  unfold rowW; split_ifs <;> simp [hv p]

theorem rowW_nonneg {j : ℕ} {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (p : Idx) : 0 ≤ rowW j v p := by
  unfold rowW; split_ifs <;> simp [hv p]

theorem tailW_le {N : ℕ} {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (p : Idx) : tailW N v p ≤ v p := by
  unfold tailW; split_ifs <;> simp [hv p]

theorem tailW_nonneg {N : ℕ} {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (p : Idx) : 0 ≤ tailW N v p := by
  unfold tailW; split_ifs <;> simp [hv p]

/-- **The bound of `(H′ − H) Q` from numbers at one point** (`dE`, nk_box.py:91 `change`). `H`, `H′` are diagonal in the power
(multipliers `h`, `h′`), `E = H Q` is the fixed point, `Em` a field within `eps` of `E` whose rows (powers `j ≤ N`) have the
sums `row j`, `Qm` (the `Q` of `Em`) has at most `out` above `N`, and `Qm − Q` has at most `qe`. At the powers `j ≤ N`
`(H′ − H) Q = (h′/h − 1) E` and `|h′/h − 1| ≤ η j ≤ ηm`; above `N` `|h′ − h| ≤ 1 + gH`. -/
theorem dE_bound {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {N : ℕ} {Q E Em Qm : S ρ} {H H' : S ρ →L[ℂ] S ρ} {h h' : ℕ → ℂ}
    (hH : ∀ (p : Idx) (f : S ρ), Alg.coef p (H f) = h p.1 * Alg.coef p f)
    (hH' : ∀ (p : Idx) (f : S ρ), Alg.coef p (H' f) = h' p.1 * Alg.coef p f)
    (hfix : E = H Q) (hh1 : ∀ j, ‖h j‖ ≤ 1) (hh0 : ∀ j ≤ N, h j ≠ 0) {gH : ℝ} (hg : ∀ j, ‖h' j‖ ≤ gH)
    {η : ℕ → ℝ} {ηm : ℝ} (hη : ∀ j ≤ N, ‖h' j / h j - 1‖ ≤ η j) (hηm : ∀ j ≤ N, η j ≤ ηm) (hη0 : ∀ j ≤ N, 0 ≤ η j)
    {row : ℕ → ℝ} (hrow : ∀ j ≤ N, Bd (rowW j v) (row j) Em) {eps out qe : ℝ} (heps : Bd v eps (Em - E))
    (hout : Bd (tailW N v) out Qm) (hq : Bd v qe (Qm - Q)) :
    Bd v (∑ j ∈ Finset.range (N + 1), η j * row j + ηm * eps + (1 + gH) * (out + qe)) (H' Q - H Q) := by
  have hηm0 : 0 ≤ ηm := (hη0 0 (Nat.zero_le _)).trans (hηm 0 (Nat.zero_le _))
  have hgH0 : 0 ≤ gH := (norm_nonneg _).trans (hg 0)
  intro F
  have key : ∀ p ∈ F, ‖Alg.coef p (H' Q - H Q)‖ * v p ≤
      ∑ j ∈ Finset.range (N + 1), η j * (‖Alg.coef p Em‖ * rowW j v p) + ηm * (‖Alg.coef p (Em - E)‖ * v p) +
        (1 + gH) * (‖Alg.coef p Qm‖ * tailW N v p + ‖Alg.coef p (Qm - Q)‖ * v p) := by
    intro p _
    have hvp := hv p
    have e1 : 0 ≤ ηm * (‖Alg.coef p (Em - E)‖ * v p) := by positivity
    have e2 : 0 ≤ ‖Alg.coef p (Qm - Q)‖ * v p := by positivity
    have hcp : Alg.coef p (H' Q - H Q) = (h' p.1 - h p.1) * Alg.coef p Q := by
      rw [map_sub, hH', hH]; ring
    by_cases hj : p.1 ≤ N
    · have hE : Alg.coef p E = h p.1 * Alg.coef p Q := by rw [hfix, hH]
      have hne := hh0 _ hj
      have h1 : Alg.coef p (H' Q - H Q) = (h' p.1 / h p.1 - 1) * Alg.coef p E := by
        rw [hcp, hE]; field_simp
      have h2 : ‖Alg.coef p E‖ ≤ ‖Alg.coef p Em‖ + ‖Alg.coef p (Em - E)‖ := by
        have : Alg.coef p E = Alg.coef p Em - Alg.coef p (Em - E) := by rw [map_sub]; ring
        rw [this]; exact norm_sub_le _ _
      have h3 : ‖Alg.coef p (H' Q - H Q)‖ ≤ η p.1 * (‖Alg.coef p Em‖ + ‖Alg.coef p (Em - E)‖) := by
        rw [h1, norm_mul]
        exact mul_le_mul (hη _ hj) h2 (norm_nonneg _) ((hη0 _ hj))
      have hsum : ∑ j ∈ Finset.range (N + 1), η j * (‖Alg.coef p Em‖ * rowW j v p) = η p.1 * (‖Alg.coef p Em‖ * v p) := by
        rw [Finset.sum_eq_single p.1]
        · simp [rowW]
        · intro b _ hb; simp [rowW, Ne.symm hb]
        · intro hn; exact absurd (Finset.mem_range.2 (Nat.lt_succ_of_le hj)) hn
      rw [hsum]
      have e3 : 0 ≤ (1 + gH) * (‖Alg.coef p Qm‖ * tailW N v p + ‖Alg.coef p (Qm - Q)‖ * v p) := by
        have := tailW_nonneg (N := N) hv p; positivity
      calc ‖Alg.coef p (H' Q - H Q)‖ * v p ≤ η p.1 * (‖Alg.coef p Em‖ + ‖Alg.coef p (Em - E)‖) * v p :=
            mul_le_mul_of_nonneg_right h3 hvp
        _ = η p.1 * (‖Alg.coef p Em‖ * v p) + η p.1 * (‖Alg.coef p (Em - E)‖ * v p) := by ring
        _ ≤ η p.1 * (‖Alg.coef p Em‖ * v p) + ηm * (‖Alg.coef p (Em - E)‖ * v p) := by
            have : η p.1 ≤ ηm := hηm _ hj
            have := mul_le_mul_of_nonneg_right this (mul_nonneg (norm_nonneg (Alg.coef p (Em - E))) hvp)
            linarith
        _ ≤ _ := by linarith
    · have hj' : N < p.1 := by omega
      have hsum : ∑ j ∈ Finset.range (N + 1), η j * (‖Alg.coef p Em‖ * rowW j v p) = 0 := by
        refine Finset.sum_eq_zero fun j hjm => ?_
        have : p.1 ≠ j := by have := Finset.mem_range.1 hjm; omega
        simp [rowW, this]
      rw [hsum, zero_add]
      have h3 : ‖Alg.coef p (H' Q - H Q)‖ ≤ (1 + gH) * (‖Alg.coef p Qm‖ + ‖Alg.coef p (Qm - Q)‖) := by
        rw [hcp, norm_mul]
        have h4 : ‖h' p.1 - h p.1‖ ≤ 1 + gH := (norm_sub_le _ _).trans (by linarith [hg p.1, hh1 p.1])
        have h5 : ‖Alg.coef p Q‖ ≤ ‖Alg.coef p Qm‖ + ‖Alg.coef p (Qm - Q)‖ := by
          have : Alg.coef p Q = Alg.coef p Qm - Alg.coef p (Qm - Q) := by rw [map_sub]; ring
          rw [this]; exact norm_sub_le _ _
        exact mul_le_mul h4 h5 (norm_nonneg _) (by linarith)
      have htw : tailW N v p = v p := by simp [tailW, hj']
      rw [htw]
      calc ‖Alg.coef p (H' Q - H Q)‖ * v p ≤ (1 + gH) * (‖Alg.coef p Qm‖ + ‖Alg.coef p (Qm - Q)‖) * v p :=
            mul_le_mul_of_nonneg_right h3 hvp
        _ = (1 + gH) * (‖Alg.coef p Qm‖ * v p + ‖Alg.coef p (Qm - Q)‖ * v p) := by ring
        _ ≤ _ := by linarith
  refine (Finset.sum_le_sum key).trans ?_
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_comm]
  have a1 : ∑ j ∈ Finset.range (N + 1), ∑ p ∈ F, η j * (‖Alg.coef p Em‖ * rowW j v p) ≤ ∑ j ∈ Finset.range (N + 1), η j * row j := by
    refine Finset.sum_le_sum fun j hj => ?_
    rw [← Finset.mul_sum]
    exact mul_le_mul_of_nonneg_left (hrow j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj)) F) (hη0 j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj)))
  have a2 := mul_le_mul_of_nonneg_left (heps F) hηm0
  have a3 := hout F
  have a4 := hq F
  have a5 := mul_le_mul_of_nonneg_left (add_le_add a3 a4) (by linarith : (0 : ℝ) ≤ 1 + gH)
  linarith


/-- The program's `η_j = m de/((1 − e)(1 + low (m − 1)))`, `m = 2j + 2` (nk_box.py:91 `change`). -/
noncomputable def etaP (de low e : ℝ) (j : ℕ) : ℝ := (2 * j + 2) * de / ((1 - e) * (1 + low * (2 * j + 1)))

theorem hc_eq {e : ℂ} {m : ℕ} (h1 : 1 - e ≠ 0) (_h2 : 1 + e * (2 * (m : ℂ) + 1) ≠ 0) :
    hc e m = (1 - e) / (1 + e * (2 * (m : ℂ) + 1)) := by
  unfold hc
  rw [show (1 + e / (1 - e) * (2 * (m : ℂ) + 2)) = (1 + e * (2 * (m : ℂ) + 1)) / (1 - e) by field_simp; ring, one_div_div]

/-- **The change of the multiplier of `H`**: `|hc e' m / hc e m − 1| ≤ η_m` for `e′` within `de` of the real `e`, with real part at least `low`. -/
theorem hc_ratio {e de low : ℝ} (he0 : 0 ≤ e) (hb : e + de < 1) {e' : ℂ} (hde : ‖e' - (e : ℂ)‖ ≤ de) (hre : low ≤ e'.re) (m : ℕ)
    (hpos : 0 < 1 + low * (2 * m + 1)) : ‖hc e' m / hc (e : ℂ) m - 1‖ ≤ etaP de low e m := by
  have hde0 : 0 ≤ de := (norm_nonneg _).trans hde
  have hn1 : ‖e'‖ < 1 := by
    have : ‖e'‖ ≤ ‖(e : ℂ)‖ + ‖e' - (e : ℂ)‖ := by
      have := norm_add_le (e : ℂ) (e' - e); simpa using this
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he0] at this
    linarith
  have h1e' : (1 : ℂ) - e' ≠ 0 := by
    intro h
    have : e' = 1 := by linear_combination -h
    rw [this] at hn1; simp at hn1
  have he1 : e < 1 := by linarith
  have h1e : (1 : ℂ) - (e : ℂ) ≠ 0 := by
    intro h; have : (e : ℂ) = 1 := by linear_combination -h
    have := congrArg Complex.re this; simp at this; linarith
  have hden : 1 + low * (2 * (m : ℝ) + 1) ≤ ‖1 + e' * (2 * (m : ℂ) + 1)‖ := by
    have h1 := Complex.re_le_norm (1 + e' * (2 * (m : ℂ) + 1))
    have h2 : (1 + e' * (2 * (m : ℂ) + 1)).re = 1 + (2 * (m : ℝ) + 1) * e'.re := by simp [Complex.mul_re]; ring
    rw [h2] at h1
    have : low * (2 * (m : ℝ) + 1) ≤ (2 * (m : ℝ) + 1) * e'.re := by
      nlinarith [(by positivity : (0 : ℝ) ≤ 2 * (m : ℝ) + 1)]
    linarith
  have hne' : (1 + e' * (2 * (m : ℂ) + 1)) ≠ 0 := norm_pos_iff.1 (lt_of_lt_of_le hpos hden)
  have hne : (1 + (e : ℂ) * (2 * (m : ℂ) + 1)) ≠ 0 := by
    have : (1 + (e : ℂ) * (2 * (m : ℂ) + 1)) = ((1 + e * (2 * m + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this]; exact_mod_cast (by positivity : (1 + e * (2 * (m : ℝ) + 1)) ≠ 0)
  rw [hc_eq h1e' hne', hc_eq h1e hne]
  have hkey : (1 - e') / (1 + e' * (2 * (m : ℂ) + 1)) / ((1 - (e : ℂ)) / (1 + (e : ℂ) * (2 * (m : ℂ) + 1))) - 1 =
      (2 * (m : ℂ) + 2) * ((e : ℂ) - e') / ((1 - (e : ℂ)) * (1 + e' * (2 * (m : ℂ) + 1))) := by
    field_simp; ring
  rw [hkey, norm_div, norm_mul, norm_mul]
  have hm : ‖(2 * (m : ℂ) + 2)‖ = 2 * m + 2 := by
    have : (2 * (m : ℂ) + 2) = ((2 * m + 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  have hn1e : ‖(1 : ℂ) - (e : ℂ)‖ = 1 - e := by
    have : (1 : ℂ) - (e : ℂ) = ((1 - e : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by linarith)]
  rw [hm, hn1e, norm_sub_rev]
  unfold etaP
  have hd1 : 0 < 1 - e := by linarith
  have hlow : 0 < 1 + low * (2 * (m : ℝ) + 1) := hpos
  have hnum : (2 * (m : ℝ) + 2) * ‖e' - (e : ℂ)‖ ≤ (2 * (m : ℝ) + 2) * de :=
    mul_le_mul_of_nonneg_left hde (by positivity)
  exact div_le_div₀ (by positivity) hnum (by positivity) (mul_le_mul_of_nonneg_left hden hd1.le)



section Node

/-- The numbers of the program's `change` at one point and one weight: the power `N` of the midpoint field `E_mid`, the sums `row j` of its powers, `out` (the mass of
`Q(E_mid)` above `N`), `eps` (the radius of the enclosure of `E`) and `ηm = max_j η_j`. -/
structure DEnum where
  N : ℕ
  row : ℕ → ℝ
  out : ℝ
  eps : ℝ
  ηm : ℝ

/-- The program's `dE` (nk_box.py:91): `(Σ_j η_j row_j)(1 + 1e-9) + (1 + gH)(1 + η_max)(out + 2 eps)`. -/
noncomputable def dEprog (de low e gH : ℝ) (D : DEnum) : ℝ :=
  (∑ j ∈ Finset.range (D.N + 1), etaP de low e j * D.row j) * (1 + 1e-9) + (1 + gH) * (1 + D.ηm) * (D.out + 2 * D.eps)

/-- **The numbers at one point exist**: a field `E_mid` within `eps` of `E` (in the weight `v`) whose powers `j ≤ N` have the sums `row j`, and `Q(E_mid)` has at most
`out` above `N`; `Qf` is `E ↦ Q(E)` at the point. -/
def DEHyp (v : Idx → ℝ) (Qf : S ρ → S ρ) (E : S ρ) (D : DEnum) : Prop :=
  ∃ Em : S ρ, (∀ j ≤ D.N, Bd (rowW j v) (D.row j) Em) ∧ Bd v D.eps (Em - E) ∧ Bd (tailW D.N v) D.out (Qf Em)

/-- The move of `Q` when `E` moves by `eps` (`grow_pairs` with `y1 = 0`, `de = 0`, `k = 1`): the secant of the program's `maj`. -/
noncomputable def qmov (r e : ℝ) (n : GN) (eps : ℝ) : ℝ := maj r n.Y (Zd r 0 1 eps n) (n.E + eps) e - maj r n.Y n.Z n.E e

theorem qmov_bd {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} (he : 0 ≤ e) (he1 : e < 1) {n : GN} {ω : ℝ} (hω : ω ≠ 0) {Y E Em : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n) {eps : ℝ} (hd : Bd (uW r σ) eps (Em - E)) :
    Bd (uW r σ) (qmov r e n eps) (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y Em - Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) := by
  have := (grow_pairs hr hσ (de := 0) (y1 := 0) (k := 1) (d := eps) he le_rfl (by linarith) le_rfl hω (ω' := (ω : ℂ)) (ee' := (e : ℂ))
    (tt' := (tp e : ℂ)) (Y' := Y) hn (by simpa using Bd.zero (v := uW r σ) (le_refl (0 : ℝ))) hd (by simp) (by simp) (by intro g p; simp)).2.2
  simpa [qmov] using this

theorem dE_arith {gH : ℝ} (hgH : 0 ≤ gH) {D : DEnum} {S1 qe : ℝ} (hS : 0 ≤ S1) (hη : 0 ≤ D.ηm) (hout : 0 ≤ D.out) (heps : 0 ≤ D.eps)
    (hq : qe ≤ 2 * D.eps) :
    S1 + D.ηm * D.eps + (1 + gH) * (D.out + qe) ≤ S1 * (1 + 1e-9) + (1 + gH) * (1 + D.ηm) * (D.out + 2 * D.eps) := by
  have h1 : (1 + gH) * (D.out + qe) ≤ (1 + gH) * (D.out + 2 * D.eps) := mul_le_mul_of_nonneg_left (by linarith) (by linarith)
  have h2 : D.ηm * D.eps ≤ (1 + gH) * D.ηm * (D.out + 2 * D.eps) := by nlinarith [mul_nonneg hη hout, mul_nonneg hη heps, mul_nonneg hgH (mul_nonneg hη heps), mul_nonneg hgH (mul_nonneg hη hout)]
  nlinarith

theorem etaP_nonneg {de low e : ℝ} (hde : 0 ≤ de) (he : e < 1) {j : ℕ} (hpos : 0 < 1 + low * (2 * j + 1)) : 0 ≤ etaP de low e j := by
  unfold etaP
  have : 0 < 1 - e := by linarith
  positivity

theorem one_add_pos {low : ℝ} {N : ℕ} (h : 0 < 1 + low * (2 * N + 1)) {j : ℕ} (hj : j ≤ N) : 0 < 1 + low * (2 * j + 1) := by
  have hj' : (j : ℝ) ≤ N := by exact_mod_cast hj
  by_cases hl : 0 ≤ low
  · nlinarith [mul_nonneg hl (by positivity : (0 : ℝ) ≤ 2 * j + 1)]
  · push Not at hl
    nlinarith

theorem coef_Hop_hc (e : ℝ) (he : 0 ≤ e ∧ e < 1) (p : Idx) (f : S ρ) : Alg.coef p (Hop ρ 0 e f) = hc (e : ℂ) p.1 * Alg.coef p f := by
  obtain ⟨j, μ⟩ := p
  rw [coef_Hop ρ 0 e he f j μ]
  unfold hc e1
  push_cast
  rfl

theorem norm_hc_real_le {e : ℝ} (he : 0 ≤ e) (he1 : e < 1) (j : ℕ) : ‖hc (e : ℂ) j‖ ≤ 1 := by
  unfold hc
  have h0 : 0 ≤ e / (1 - e) := div_nonneg he (by linarith)
  have : (1 + (e : ℂ) / (1 - (e : ℂ)) * (2 * (j : ℂ) + 2)) = ((1 + e / (1 - e) * (2 * j + 2) : ℝ) : ℂ) := by push_cast; ring
  rw [this, one_div, norm_inv, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  have : 1 ≤ 1 + e / (1 - e) * (2 * (j : ℝ) + 2) := by nlinarith [mul_nonneg h0 (by positivity : (0 : ℝ) ≤ 2 * j + 2)]
  exact inv_le_one_of_one_le₀ this

theorem hc_real_ne {e : ℝ} (he : 0 ≤ e) (he1 : e < 1) (j : ℕ) : hc (e : ℂ) j ≠ 0 := by
  unfold hc
  have h0 : 0 ≤ e / (1 - e) := div_nonneg he (by linarith)
  have : (1 + (e : ℂ) / (1 - (e : ℂ)) * (2 * (j : ℂ) + 2)) = ((1 + e / (1 - e) * (2 * j + 2) : ℝ) : ℂ) := by push_cast; ring
  rw [this]
  have : (0 : ℝ) < 1 + e / (1 - e) * (2 * j + 2) := by positivity
  exact one_div_ne_zero (by exact_mod_cast this.ne')

/-- **`dE` at a node** (`nodeBd`'s `hdE` from numbers): for `e′` in the cell (`0 ≤ e′`, `low ≤ e′`, `|e′ − e| ≤ de`), `(H_{e′} − H_e) Q(E)` has the weighted norm
`dEprog` in the weight `(r, σ)`, from `E_mid`, `row`, `out`, `eps`, `ηm` at the point and `qmov ≤ 2 eps`. -/
theorem dE_node {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {ek de low : ℝ} (hek0 : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1) (hlow0 : 0 ≤ low)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} (hn : FieldNorms r σ (ek : ℂ) (tp ek : ℂ) (ω : ℂ) Y E n)
    (hfix : E = Phi ρ ek (ω : ℂ) Y E) {D : DEnum} (hD : DEHyp (uW r σ) (fun F => Qof ek (ω : ℂ) Y F) E D)
    (hq : qmov r ek n D.eps ≤ 2 * D.eps) (hηm : ∀ j ≤ D.N, etaP de low ek j ≤ D.ηm)
    {e' : ℝ} (he'0 : 0 ≤ e') (hle : low ≤ e') (hd : |e' - ek| ≤ de) :
    Bd (uW r σ) (dEprog de low ek 1 D) (Hop ρ 0 e' (Qof ek (ω : ℂ) Y E) - Hop ρ 0 ek (Qof ek (ω : ℂ) Y E)) := by
  have hv := uW_nonneg hr.le σ
  have hek1 : ek < 1 := by linarith
  have he'1 : e' < 1 := by have := (abs_le.1 hd).2; linarith
  obtain ⟨Em, hrow, heps, hout⟩ := hD
  have hqe := qmov_bd hr hσ hek0 hek1 hω hn heps
  have hρ := Bd.nonneg heps
  have hpos : ∀ j : ℕ, 0 < 1 + low * (2 * (j : ℝ) + 1) := fun j => by nlinarith [mul_nonneg hlow0 (by positivity : (0 : ℝ) ≤ 2 * j + 1)]
  have hη0 : ∀ j ≤ D.N, 0 ≤ etaP de low ek j := fun j _ => etaP_nonneg hde hek1 (hpos j)
  have hde' : ‖((e' : ℝ) : ℂ) - (ek : ℂ)‖ ≤ de := by
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact hd
  have hmain := dE_bound (ρ := ρ) hv (N := D.N) (Q := Qof ek (ω : ℂ) Y E) (E := E) (Em := Em) (Qm := Qof ek (ω : ℂ) Y Em)
    (H := Hop ρ 0 ek) (H' := Hop ρ 0 e') (h := fun j => hc (ek : ℂ) j) (h' := fun j => hc (e' : ℂ) j)
    (fun p f => coef_Hop_hc ek ⟨hek0, hek1⟩ p f) (fun p f => coef_Hop_hc e' ⟨he'0, he'1⟩ p f) hfix
    (fun j => norm_hc_real_le hek0 hek1 j) (fun j _ => hc_real_ne hek0 hek1 j) (gH := 1) (fun j => norm_hc_real_le he'0 he'1 j)
    (η := etaP de low ek) (ηm := D.ηm)
    (fun j _ => hc_ratio hek0 hb hde' (by simpa using hle) j (hpos j)) hηm hη0 hrow heps hout hqe
  refine hmain.mono_C ?_
  have hS : 0 ≤ ∑ j ∈ Finset.range (D.N + 1), etaP de low ek j * D.row j := Finset.sum_nonneg fun j hj => mul_nonneg (hη0 j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj)))
    (Bd.nonneg (hrow j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj))))
  have hηm0 : 0 ≤ D.ηm := (hη0 0 (Nat.zero_le _)).trans (hηm 0 (Nat.zero_le _))
  have := dE_arith (gH := 1) zero_le_one (D := D) hS hηm0 (Bd.nonneg hout) hρ hq
  unfold dEprog
  linarith

end Node

end DSS.NKHypDE
