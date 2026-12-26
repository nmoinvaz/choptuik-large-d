import DSS.NKHypGrow
import DSS.NKHypCheck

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

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKHypGrow DSS.NKBindContr Filter Topology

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
`dEprog` in the weight `(r, σ)`, from `E_mid`, `row`, `out`, `eps`, `ηm` at the point and `qmov ≤ 2 eps`. `gH ≥ 1` bounds the multipliers of `H_{e′}`. -/
theorem dE_node {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {ek de low : ℝ} (hek0 : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} (hn : FieldNorms r σ (ek : ℂ) (tp ek : ℂ) (ω : ℂ) Y E n)
    (hfix : E = Phi ρ ek (ω : ℂ) Y E) {D : DEnum} (hD : DEHyp (uW r σ) (fun F => Qof ek (ω : ℂ) Y F) E D)
    (hq : qmov r ek n D.eps ≤ 2 * D.eps) (hpos : ∀ j ≤ D.N, 0 < 1 + low * (2 * (j : ℝ) + 1)) (hηm : ∀ j ≤ D.N, etaP de low ek j ≤ D.ηm)
    {gH : ℝ} (hgH1 : 1 ≤ gH) {e' : ℝ} (he'0 : 0 ≤ e') (hle : low ≤ e') (hd : |e' - ek| ≤ de) :
    Bd (uW r σ) (dEprog de low ek gH D) (Hop ρ 0 e' (Qof ek (ω : ℂ) Y E) - Hop ρ 0 ek (Qof ek (ω : ℂ) Y E)) := by
  have hv := uW_nonneg hr.le σ
  have hek1 : ek < 1 := by linarith
  have he'1 : e' < 1 := by have := (abs_le.1 hd).2; linarith
  obtain ⟨Em, hrow, heps, hout⟩ := hD
  have hqe := qmov_bd hr hσ hek0 hek1 hω hn heps
  have hρ := Bd.nonneg heps
  have hη0 : ∀ j ≤ D.N, 0 ≤ etaP de low ek j := fun j hj => etaP_nonneg hde hek1 (hpos j hj)
  have hde' : ‖((e' : ℝ) : ℂ) - (ek : ℂ)‖ ≤ de := by
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact hd
  have hmain := dE_bound (ρ := ρ) hv (N := D.N) (Q := Qof ek (ω : ℂ) Y E) (E := E) (Em := Em) (Qm := Qof ek (ω : ℂ) Y Em)
    (H := Hop ρ 0 ek) (H' := Hop ρ 0 e') (h := fun j => hc (ek : ℂ) j) (h' := fun j => hc (e' : ℂ) j)
    (fun p f => coef_Hop_hc ek ⟨hek0, hek1⟩ p f) (fun p f => coef_Hop_hc e' ⟨he'0, he'1⟩ p f) hfix
    (fun j => norm_hc_real_le hek0 hek1 j) (fun j _ => hc_real_ne hek0 hek1 j) (gH := gH) (fun j => (norm_hc_real_le he'0 he'1 j).trans hgH1)
    (η := etaP de low ek) (ηm := D.ηm)
    (fun j hj => hc_ratio hek0 hb hde' (by simpa using hle) j (hpos j hj)) hηm hη0 hrow heps hout hqe
  refine hmain.mono_C ?_
  have hS : 0 ≤ ∑ j ∈ Finset.range (D.N + 1), etaP de low ek j * D.row j := Finset.sum_nonneg fun j hj => mul_nonneg (hη0 j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj)))
    (Bd.nonneg (hrow j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj))))
  have hηm0 : 0 ≤ D.ηm := (hη0 0 (Nat.zero_le _)).trans (hηm 0 (Nat.zero_le _))
  have := dE_arith (gH := gH) (by linarith) (D := D) hS hηm0 (Bd.nonneg hout) hρ hq
  unfold dEprog
  linarith

/-- `‖h_m(e)‖ ≤ (1 + |e|)/(1 − (2N₀+1) max(0, −Re e))` for `m ≤ N₀` (the multiplier bound inside `norm_HopT_le`). -/
theorem norm_hc_le {N₀ : ℕ} {e : ℂ} (hlast : 0 < 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re)) (he1 : ‖e‖ < 1) {m : ℕ} (hm : m ≤ N₀) :
    ‖hc e m‖ ≤ (1 + ‖e‖) / (1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re)) := by
  set last := 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re) with hl
  have h1e : (1 : ℂ) - e ≠ 0 := by
    intro h
    have : e = 1 := by linear_combination -h
    rw [this] at he1; simp at he1
  have hden : ‖1 + e * (2 * (m : ℂ) + 1)‖ ≥ last := by
    have h1 := Complex.re_le_norm (1 + e * (2 * (m : ℂ) + 1))
    have h2 : (1 + e * (2 * (m : ℂ) + 1)).re = 1 + (2 * (m : ℝ) + 1) * e.re := by simp [Complex.mul_re]; ring
    rw [h2] at h1
    have h3 : (2 * (N₀ : ℝ) + 1) * max 0 (-e.re) ≥ (2 * (m : ℝ) + 1) * max 0 (-e.re) := by
      have : (m : ℝ) ≤ N₀ := by exact_mod_cast hm
      exact mul_le_mul_of_nonneg_right (by linarith) (le_max_left _ _)
    have h4 : (2 * (m : ℝ) + 1) * max 0 (-e.re) ≥ -((2 * (m : ℝ) + 1) * e.re) := by
      have : max 0 (-e.re) ≥ -e.re := le_max_right _ _
      nlinarith [(by positivity : (0 : ℝ) ≤ 2 * (m : ℝ) + 1)]
    linarith
  have hdpos : 0 < ‖1 + e * (2 * (m : ℂ) + 1)‖ := lt_of_lt_of_le hlast hden
  have hne : (1 + e * (2 * (m : ℂ) + 1)) ≠ 0 := norm_pos_iff.1 hdpos
  rw [hc_eq h1e hne, norm_div]
  have hn1 : ‖(1 : ℂ) - e‖ ≤ 1 + ‖e‖ := by simpa using norm_sub_le (1 : ℂ) e
  exact (div_le_div₀ (by positivity) hn1 hlast hden)

section Ell

/-- **`dE` on the ellipse** (`EllData.hdE` from numbers): `H̃_e − H_c`, `e ∈ Ue ϱ c h`, applied to `Q(E)` at the middle node `e = c`, in the weight `ρ`. The power `N` of the
numbers is the frozen power `N₀` of `H̃`. -/
theorem dE_ell {N₀ : ℕ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hc0 : 0 ≤ c) (hb : c + h * ((ϱ + ϱ⁻¹) / 2) < 1)
    (hlow : -(1 / (2 * (N₀ : ℝ) + 1)) < c - h * ((ϱ + ϱ⁻¹) / 2))
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} (hn : FieldNorms ρ 0 (c : ℂ) (tp c : ℂ) (ω : ℂ) Y E n)
    (hfix : E = Phi ρ c (ω : ℂ) Y E) {D : DEnum} (hN : D.N = N₀) (hD : DEHyp (uW ρ 0) (fun F => Qof c (ω : ℂ) Y F) E D)
    (hq : qmov ρ c n D.eps ≤ 2 * D.eps) (hηm : ∀ j ≤ D.N, etaP (h * ((ϱ + ϱ⁻¹) / 2)) (c - h * ((ϱ + ϱ⁻¹) / 2)) c j ≤ D.ηm)
    {gH : ℝ} (hlast : 0 < 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-(c - h * ((ϱ + ϱ⁻¹) / 2))))
    (hgH : (1 + (c + h * ((ϱ + ϱ⁻¹) / 2))) / (1 - (2 * (N₀ : ℝ) + 1) * max 0 (-(c - h * ((ϱ + ϱ⁻¹) / 2)))) ≤ gH) :
    ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e (Qof c (ω : ℂ) Y E) - Hop ρ 0 c (Qof c (ω : ℂ) Y E)‖ ≤
      dEprog (h * ((ϱ + ϱ⁻¹) / 2)) (c - h * ((ϱ + ϱ⁻¹) / 2)) c gH D := by
  intro e he
  set a := h * ((ϱ + ϱ⁻¹) / 2) with ha
  have hr := (Fact.out : 0 < ρ)
  have hϱpos : 0 < (ϱ + ϱ⁻¹) / 2 := by positivity
  have ha0 : 0 ≤ a := by positivity
  have hc1 : c < 1 := by linarith
  have hv := uW_nonneg hr.le (0 : ℝ)
  obtain ⟨Em, hrow, heps, hout⟩ := hD
  have hqe := qmov_bd hr le_rfl hc0 hc1 hω hn heps
  have hρ := Bd.nonneg heps
  have hde : ‖e - (c : ℂ)‖ ≤ a := norm_sub_of_mem_Ue hϱ hh he
  have hre : c - a ≤ e.re := by
    have h1 : |(e - (c : ℂ)).re| ≤ ‖e - (c : ℂ)‖ := Complex.abs_re_le_norm _
    simp only [Complex.sub_re, Complex.ofReal_re] at h1
    have := (abs_le.1 h1).1
    linarith
  have hen : ‖e‖ ≤ c + a := by
    have : ‖e‖ ≤ ‖(c : ℂ)‖ + ‖e - (c : ℂ)‖ := by
      have := norm_add_le (c : ℂ) (e - c); simpa using this
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0] at this
    linarith
  have he1 : ‖e‖ < 1 := lt_of_le_of_lt hen hb
  have hlast_e : 0 < 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re) := by
    have : max 0 (-e.re) ≤ max 0 (-(c - a)) := max_le_max le_rfl (by linarith)
    have := mul_le_mul_of_nonneg_left this (by positivity : (0 : ℝ) ≤ 2 * (N₀ : ℝ) + 1)
    linarith
  have hposN : 0 < 1 + (c - a) * (2 * (N₀ : ℝ) + 1) := by
    have h2 : (0 : ℝ) < 2 * (N₀ : ℝ) + 1 := by positivity
    have := mul_lt_mul_of_pos_right hlow h2
    rw [neg_mul, div_mul_cancel₀ _ h2.ne'] at this
    linarith
  have hgm : ∀ m : ℕ, ‖hc e (min m N₀)‖ ≤ gH := by
    intro m
    refine (norm_hc_le hlast_e he1 (min_le_right _ _)).trans (le_trans ?_ hgH)
    have hm : max 0 (-e.re) ≤ max 0 (-(c - a)) := max_le_max le_rfl (by linarith)
    have hn1 : 0 < 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-(c - a)) := hlast
    exact div_le_div₀ (by linarith) (by linarith) hn1 (by
      have := mul_le_mul_of_nonneg_left hm (by positivity : (0 : ℝ) ≤ 2 * (N₀ : ℝ) + 1)
      linarith)
  have hη0 : ∀ j ≤ D.N, 0 ≤ etaP a (c - a) c j := fun j hj => etaP_nonneg ha0 hc1 (one_add_pos (N := N₀) hposN (hN ▸ hj))
  have hmain := dE_bound (ρ := ρ) hv (N := D.N) (Q := Qof c (ω : ℂ) Y E) (E := E) (Em := Em) (Qm := Qof c (ω : ℂ) Y Em)
    (H := Hop ρ 0 c) (H' := HopT ρ N₀ e) (h := fun j => hc (c : ℂ) j) (h' := fun j => hc e (min j N₀))
    (fun p f => coef_Hop_hc c ⟨hc0, hc1⟩ p f) (fun p f => coef_HopT ρ N₀ e f p.1 p.2) hfix
    (fun j => norm_hc_real_le hc0 hc1 j) (fun j _ => hc_real_ne hc0 hc1 j) (gH := gH) hgm
    (η := etaP a (c - a) c) (ηm := D.ηm)
    (fun j hj => by
      have hjN : j ≤ N₀ := hN ▸ hj
      have := hc_ratio (e := c) (de := a) (low := c - a) hc0 hb hde hre j (one_add_pos (N := N₀) hposN hjN)
      simpa [min_eq_left hjN] using this) hηm hη0 hrow heps hout hqe
  have hmain' := hmain.mono_C (by
    have hS : 0 ≤ ∑ j ∈ Finset.range (D.N + 1), etaP a (c - a) c j * D.row j := Finset.sum_nonneg fun j hj => mul_nonneg (hη0 j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj)))
      (Bd.nonneg (hrow j (Nat.lt_succ_iff.1 (Finset.mem_range.1 hj))))
    have hηm0 : 0 ≤ D.ηm := (hη0 0 (Nat.zero_le _)).trans (hηm 0 (Nat.zero_le _))
    have hgH0 : 0 ≤ gH := (norm_nonneg _).trans (hgm 0)
    have := dE_arith (gH := gH) hgH0 (D := D) hS hηm0 (Bd.nonneg hout) hρ hq
    exact this.trans (le_of_eq rfl))
  have hfin : Bd (uW ρ 0) (dEprog a (c - a) c gH D) (HopT ρ N₀ e (Qof c (ω : ℂ) Y E) - Hop ρ 0 c (Qof c (ω : ℂ) Y E)) := hmain'
  exact bd_iff_norm.1 hfin

end Ell

end Node

section Data2

/-- The program's `dE` on the ellipse (`nk_box.py:117-124`): `h α`, `low = c − h α`, `gH`. -/
noncomputable def dEell (n : BoxNumbers) (D : DEnum) : ℝ :=
  dEprog (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) n.c n.ell.gH D

/-- The cell's lower end: `low = max(a, e_k − de)` (nk_box.py:`sample`). -/
noncomputable def lowB (n : BoxNumbers) (i : ℕ) : ℝ := max (n.a : ℝ) (ekB n i - deB n i)

/-- **`EllData` with the numbers of `dE`** (`hdE` is derived: `dE_ell`). -/
structure EllData2 (ρ : ℝ) [Fact (0 < ρ)] (n : BoxNumbers) (cx : ℕ → EOdd ρ) (E₁ : S ρ) where
  ωc : ℝ
  hωc : ωc ≠ 0
  g : GN
  y1 : ℝ
  w1 : ℝ
  s : ℝ
  d : ℝ
  Wb : ℝ
  Zb : ℝ
  Pb : ℝ
  Eb : ℝ
  hxc2 : (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).2 = (ωc : ℂ)
  hn0 : FieldNorms ρ 0 (n.c : ℂ) (tp n.c : ℂ) (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁ g
  hfix : E₁ = Phi ρ n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁
  DE : DEnum
  hDEN : DE.N = n.N₀
  hDE : DEHyp (uW ρ 0) (fun F => Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 F) E₁ DE
  hqm : qmov ρ n.c g DE.eps ≤ 2 * DE.eps
  hηm : ∀ j ≤ DE.N, etaP (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) n.c j ≤ DE.ηm
  hb : n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) < 1
  hlow : -(1 / (2 * (n.N₀ : ℝ) + 1)) < n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)
  hs0 : 0 ≤ s
  hs : s < 1
  hK : 1 / (1 - s) ≤ n.ell.kB
  hε : 0 < (n.eps1 : ℝ)
  hq0 : 0 ≤ (n.fld.qt : ℝ)
  hy1 : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ y1
  hw1c : ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ w1
  hw1R : w1 + n.R' ≤ s * |ωc|
  hlast : 0 < 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))
  hgHn : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) /
      (1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))) ≤ n.ell.gH
  hWb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).W ≤ Wb
  hZb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).Z ≤ Zb
  hPb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).P ≤ Pb
  hEb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).E ≤ Eb
  hqb : qbT ρ n.ell.gH (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (tp (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) n.ell.kB Wb Zb Pb Eb n.eps1 ≤ n.fld.qt
  hres : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) (dEell n DE) n.ell.gH g 0 < (1 - n.fld.qt) * n.eps1
  hd0 : 0 ≤ d
  hstep : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) (dEell n DE) n.ell.gH g d ≤ d
  hcb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).c ≤ n.ell.cb
  hWb' : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).W ≤ n.ell.Wb
  hGb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).G ≤ n.ell.Gb
  hy1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Y1 ≤ n.ell.y1b
  hz1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z1 ≤ n.ell.z1b
  hr1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).R1 ≤ n.ell.r1b
  hA : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) ≤ n.ell.A
  hAd : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) * (1 / ((1 - s) * |ωc|)) ≤ n.ell.Ad
  hbW : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z * (1 / ((1 - s) * |ωc|)) ≤ n.ell.bW
  hYb : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2) ≤ n.ell.Yb

theorem dE_ell_of (n : BoxNumbers) (hn : n.CheckP ρ) {cx : ℕ → EOdd ρ} {E₁ : S ρ} (e2 : EllData2 ρ n cx E₁) :
    ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e (Qof n.c (e2.ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁) -
      Hop ρ 0 n.c (Qof n.c (e2.ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)‖ ≤ dEell n e2.DE := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hϱ : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hh : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hc0 : 0 ≤ n.c := by
    have : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
    unfold BoxNumbers.c; linarith
  exact dE_ell hϱ hh hc0 e2.hb e2.hlow (ω := e2.ωc) e2.hωc e2.hn0 e2.hfix e2.hDEN e2.hDE e2.hqm e2.hηm e2.hlast e2.hgHn

noncomputable def ellData_of_data2 (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) (E₁ : S ρ) (e2 : EllData2 ρ n cx E₁) : EllData ρ n cx E₁ :=
  { ωc := e2.ωc,
    hωc := e2.hωc,
    g := e2.g,
    y1 := e2.y1,
    w1 := e2.w1,
    s := e2.s,
    dE := dEell n e2.DE,
    d := e2.d,
    Wb := e2.Wb,
    Zb := e2.Zb,
    Pb := e2.Pb,
    Eb := e2.Eb,
    hxc2 := e2.hxc2,
    hn0 := e2.hn0,
    hfix := e2.hfix,
    hb := e2.hb,
    hlow := e2.hlow,
    hs0 := e2.hs0,
    hs := e2.hs,
    hK := e2.hK,
    hε := e2.hε,
    hq0 := e2.hq0,
    hy1 := e2.hy1,
    hw1c := e2.hw1c,
    hw1R := e2.hw1R,
    hdE := dE_ell_of n hn e2,
    hlast := e2.hlast,
    hgHn := e2.hgHn,
    hWb := e2.hWb,
    hZb := e2.hZb,
    hPb := e2.hPb,
    hEb := e2.hEb,
    hqb := e2.hqb,
    hres := e2.hres,
    hd0 := e2.hd0,
    hstep := e2.hstep,
    hcb := e2.hcb,
    hWb' := e2.hWb',
    hGb := e2.hGb,
    hy1b := e2.hy1b,
    hz1b := e2.hz1b,
    hr1b := e2.hr1b,
    hA := e2.hA,
    hAd := e2.hAd,
    hbW := e2.hbW,
    hYb := e2.hYb }


/-- `NodeD` with the numbers of `dE` in place of `dE1`, `dEx`. -/
structure NodeD2 where
  g1 : GN
  gx : GN
  y1x : ℝ
  de1 : DEnum
  dex : DEnum
  d1 : ℝ
  dx : ℝ

/-- `NodeS` with the numbers of `dE` in place of `dEσ`. -/
structure NodeS2 where
  g : GN
  y1σ : ℝ
  DEσ : DEnum
  dσ : ℝ

/-- The old `NodeD`: `dE1`, `dEx` are the program's `dE` of the numbers. -/
noncomputable def NodeD2.toD (n : BoxNumbers) (i : ℕ) (D : NodeD2) : NodeD :=
  ⟨D.g1, D.gx, D.y1x, dEprog (deB n i) (lowB n i) (ekB n i) 1 D.de1, dEprog (deB n i) (lowB n i) (ekB n i) 1 D.dex, D.d1, D.dx⟩

noncomputable def NodeS2.toS (n : BoxNumbers) (i : ℕ) (D : NodeS2) : NodeS :=
  ⟨D.g, D.y1σ, dEprog (deB n i) (lowB n i) (ekB n i) 1 D.DEσ, D.dσ⟩

/-- **What is true at node `i`**, with the numbers of `dE` (`NodeOK` with `hdE` replaced; `nodeOK_of_ok2`). -/
def NodeOK2 (n : BoxNumbers) (cx : ℕ → EOdd ρ) (D : NodeD2) (i : ℕ) : Prop :=
  let r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩
  let k : ℝ := 1 / (1 - (r.s : ℝ))
  let ek := ekB n i
  let de := deB n i
  let y1 : ℝ := (n.y1.getD i 0 : ℚ)
  ∃ (E : S ρ) (ω₀ : ℝ), ω₀ ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) ∧
    E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E ∧
    FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.g1 ∧
    FieldNorms (ρ * n.fld.x') 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.gx ∧
    (DEHyp (uW ρ 0) (fun F => Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 F) E D.de1 ∧ qmov ρ ek D.g1 D.de1.eps ≤ 2 * D.de1.eps ∧
      ∀ j ≤ D.de1.N, etaP de (lowB n i) ek j ≤ D.de1.ηm) ∧
    (DEHyp (uW (ρ * n.fld.x') 0) (fun F => Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 F) E D.dex ∧ qmov (ρ * n.fld.x') ek D.gx D.dex.eps ≤ 2 * D.dex.eps ∧
      ∀ j ≤ D.dex.N, etaP de (lowB n i) ek j ≤ D.dex.ηm) ∧
    (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).W ≤ r.Wb ∧ (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).Z ≤ r.Zb ∧
    (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).P ≤ r.Pb ∧ (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).E ≤ r.Eb ∧
    stepG ρ ek de y1 k (dEprog de (lowB n i) ek 1 D.de1) 1 D.g1 0 < (1 - (r.q : ℝ)) * r.eps1 ∧
    0 ≤ D.d1 ∧ stepG ρ ek de y1 k (dEprog de (lowB n i) ek 1 D.de1) 1 D.g1 D.d1 ≤ D.d1 ∧
    0 ≤ D.dx ∧ stepG (ρ * n.fld.x') ek de D.y1x k (dEprog de (lowB n i) ek 1 D.dex) 1 D.gx D.dx ≤ D.dx ∧
    FldCover n (growOut ρ ek de y1 k D.g1 D.d1) (growOut (ρ * n.fld.x') ek de D.y1x k D.gx D.dx)


/-- **What is true at node `i` in the weight `(ρ, σ)`**, with the numbers of `dE` (`NodeSigOK` with `hdE` replaced; `nodeSigOK_of_ok2`). -/
def NodeSigOK2 (n : BoxNumbers) (cx : ℕ → EOdd ρ) (σ : ℝ) (D : NodeS2) (i : ℕ) : Prop :=
  let r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩
  let k : ℝ := 1 / (1 - (r.s : ℝ))
  let ek := ekB n i
  ∃ (E : S ρ) (ω₀ : ℝ), ω₀ ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) ∧
    E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E ∧
    FieldNorms ρ σ (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.g ∧
    (DEHyp (uW ρ σ) (fun F => Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 F) E D.DEσ ∧ qmov ρ ek D.g D.DEσ.eps ≤ 2 * D.DEσ.eps ∧
      ∀ j ≤ D.DEσ.N, etaP (deB n i) (lowB n i) ek j ≤ D.DEσ.ηm) ∧
    0 ≤ D.dσ ∧ stepG ρ ek (deB n i) D.y1σ k (dEprog (deB n i) (lowB n i) ek 1 D.DEσ) 1 D.g D.dσ ≤ D.dσ


theorem node_facts (n : BoxNumbers) (hn : n.CheckP ρ) {i : ℕ} (hi : i < n.N) :
    0 ≤ ekB n i ∧ 0 ≤ deB n i ∧ ekB n i + deB n i < 1 ∧ 0 ≤ lowB n i ∧ (∀ e' ∈ Icc (n.a : ℝ) n.b, |e' - ekB n i| ≤ deB n i → lowB n i ≤ e' ∧ 0 ≤ e') := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  refine ⟨ha0.trans hekmem.1, hde0, hbkl, le_max_of_le_left ha0, fun e' he' hd => ⟨max_le he'.1 (by linarith [(abs_le.1 hd).1]), ha0.trans he'.1⟩⟩

theorem nodeOK_of_ok2 (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) (D : NodeD2) {i : ℕ} (hi : i < n.N) (h : NodeOK2 n cx D i) :
    NodeOK n cx (D.toD n i) i := by
  obtain ⟨hek0, hde0, hb, hlow0, hmem⟩ := node_facts n hn hi
  have hpos0 : ∀ j : ℕ, 0 < 1 + lowB n i * (2 * (j : ℝ) + 1) := fun j => by nlinarith [mul_nonneg hlow0 (by positivity : (0 : ℝ) ≤ 2 * j + 1)]
  have hr := (Fact.out : 0 < ρ)
  have hx' : (1 : ℝ) < n.fld.x' := by exact_mod_cast hn.hx'
  have hrx : 0 < ρ * n.fld.x' := by nlinarith
  dsimp only [NodeOK2] at h
  dsimp only [NodeOK, NodeD2.toD]
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, ⟨hD1, hq1, hη1⟩, ⟨hDx, hqx, hηx⟩, rest⟩ := h
  refine ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, ?_, ?_, rest⟩
  · intro e' he' hd
    obtain ⟨hl, h0⟩ := hmem e' he' hd
    exact bd_iff_norm.1 (dE_node hr le_rfl hek0 hde0 hb hω₀ hn1 hfix hD1 hq1 (fun j _ => hpos0 j) hη1 le_rfl h0 hl hd)
  · intro e' he' hd
    obtain ⟨hl, h0⟩ := hmem e' he' hd
    exact dE_node hrx le_rfl hek0 hde0 hb hω₀ hnx hfix hDx hqx (fun j _ => hpos0 j) hηx le_rfl h0 hl hd

theorem nodeSigOK_of_ok2 (n : BoxNumbers) (hn : n.CheckP ρ) (cx : ℕ → EOdd ρ) {σ : ℝ} (hσ : 0 ≤ σ) (D : NodeS2) {i : ℕ} (hi : i < n.N)
    (h : NodeSigOK2 n cx σ D i) : NodeSigOK n cx σ (D.toS n i) i := by
  obtain ⟨hek0, hde0, hb, hlow0, hmem⟩ := node_facts n hn hi
  have hpos0 : ∀ j : ℕ, 0 < 1 + lowB n i * (2 * (j : ℝ) + 1) := fun j => by nlinarith [mul_nonneg hlow0 (by positivity : (0 : ℝ) ≤ 2 * j + 1)]
  have hr := (Fact.out : 0 < ρ)
  dsimp only [NodeSigOK2] at h
  dsimp only [NodeSigOK, NodeS2.toS]
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, ⟨hD1, hq1, hη1⟩, rest⟩ := h
  refine ⟨E, ω₀, hω₀, hθ, hfix, hn1, ?_, rest⟩
  intro e' he' hd
  obtain ⟨hl, h0⟩ := hmem e' he' hd
  exact dE_node hr hσ hek0 hde0 hb hω₀ hn1 hfix hD1 hq1 (fun j _ => hpos0 j) hη1 le_rfl h0 hl hd


end Data2

section Ball

theorem tp_mono {a b : ℝ} (hab : a ≤ b) (hb : b < 1) : tp a ≤ tp b := by
  unfold tp
  have h1 : 0 < 1 - b := by linarith
  have h2 : 0 < 1 - a := by linarith
  rw [div_le_div_iff₀ h2 h1]
  nlinarith

/-- `qb` at a real `e ≤ b` is at most `qbT` with `gH ≥ 1` at `b` (the real `Φ` is contracted by the constant of `Φ̃`). -/
theorem qb_le_qbT {gH e b K Wb Zb Pb Eb ε : ℝ} (hρ : 0 ≤ ρ) (hg : 1 ≤ gH) (he : 0 ≤ e) (heb : e ≤ b) (hb : b < 1) (hK : 0 ≤ K) (hW : 0 ≤ Wb) (hZ : 0 ≤ Zb)
    (hP : 0 ≤ Pb) (hE : 0 ≤ Eb) :
    qb ρ e K Wb Zb Pb Eb ε ≤ qbT ρ gH b (tp b) K Wb Zb Pb Eb ε := by
  have ht : e1 e ≤ tp b := by
    have := tp_mono heb hb
    exact this
  have ht0 : 0 ≤ e1 e := by unfold e1; exact div_nonneg he (by linarith)
  have hex : 0 ≤ Real.exp (ρ * ε) := (Real.exp_pos _).le
  unfold qb qbT
  have h1 : (1 + e1 e * ρ * Eb) * (1 / 2 * e * ρ * K * Real.exp (ρ * ε) * Zb * Wb) + e1 e * ρ * (Pb + 2 * Eb) ≤
      (1 + tp b * ρ * Eb) * (1 / 2 * b * ρ * K * Real.exp (ρ * ε) * Zb * Wb) + tp b * ρ * (Pb + 2 * Eb) := by
    have a1 : 1 + e1 e * ρ * Eb ≤ 1 + tp b * ρ * Eb := by nlinarith [mul_nonneg hρ hE]
    have a2 : 1 / 2 * e * ρ * K * Real.exp (ρ * ε) * Zb * Wb ≤ 1 / 2 * b * ρ * K * Real.exp (ρ * ε) * Zb * Wb := by
      have : 0 ≤ ρ * K * Real.exp (ρ * ε) * Zb * Wb := by positivity
      nlinarith
    have a3 : e1 e * ρ * (Pb + 2 * Eb) ≤ tp b * ρ * (Pb + 2 * Eb) := by
      have : 0 ≤ ρ * (Pb + 2 * Eb) := by positivity
      nlinarith
    have b1 : 0 ≤ 1 / 2 * e * ρ * K * Real.exp (ρ * ε) * Zb * Wb := by positivity
    have b2 : 0 ≤ 1 + e1 e * ρ * Eb := by positivity
    nlinarith [mul_le_mul a1 a2 b1 (by linarith : 0 ≤ 1 + tp b * ρ * Eb)]
  have h2 : 0 ≤ (1 + tp b * ρ * Eb) * (1 / 2 * b * ρ * K * Real.exp (ρ * ε) * Zb * Wb) + tp b * ρ * (Pb + 2 * Eb) := by
    have : 0 ≤ tp b := le_trans ht0 ht
    have : 0 ≤ b := he.trans heb
    positivity
  nlinarith


/-- **`hEball` from the numbers of the ellipse**: at every real `e` of the box the fixed point of `Φ_e` lies in the ball `closedBall E₁ ε₁` of the ellipse. The real `Φ_e`
(not `Φ̃`) maps the ball into itself and is `q`-Lipschitz there (`lip_Phi`, `qb ≤ qbT`: the ball's `Wb, Zb, Pb, Eb` are `grow`'s output at `d = ε₁` with the moves of the
center over the ellipse, which contains the real segment), its residual at `E₁` is `step(0) < (1 − q) ε₁` with the real `dE` (`dE_node` with `gH = n.ell.gH`), and the
fixed point of `Φ_e` is unique (`Phi_unique`). -/
theorem hEball_of_data2 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hell : EllData2 ρ n cx E₁) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ E₀ : S ρ, E₀ = Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ → E₀ ∈ closedBall E₁ (n.eps1 : ℝ) := by
  intro e he E₀ hE₀
  have hρ : 0 < ρ := Fact.out
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hϱ : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hh : 0 < n.h := by unfold BoxNumbers.h; linarith
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have hc0 : 0 ≤ n.c := by unfold BoxNumbers.c; linarith
  have hcdef : n.c = ((n.a : ℝ) + n.b) / 2 := rfl
  have hhdef : n.h = ((n.b : ℝ) - n.a) / 2 := rfl
  set al := (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) with hal
  have hvr0 : (0 : ℝ) < n.vr := by linarith
  have hal1 : 1 ≤ al := by
    rw [hal, le_div_iff₀ (by norm_num)]
    have h1 : (n.vr : ℝ) * (n.vr : ℝ)⁻¹ = 1 := mul_inv_cancel₀ hvr0.ne'
    have h2 : (n.vr : ℝ) + (n.vr : ℝ)⁻¹ ≥ 2 := by
      have : (0 : ℝ) < (n.vr : ℝ)⁻¹ := inv_pos.2 hvr0
      nlinarith [sq_nonneg ((n.vr : ℝ) - (n.vr : ℝ)⁻¹)]
    linarith
  have hhal : n.h ≤ n.h * al := le_mul_of_one_le_right hh.le hal1
  have hal0 : 0 ≤ n.h * al := hh.le.trans hhal
  have hb := hell.hb
  have hs1 : 0 < 1 - hell.s := by linarith [hell.hs]
  have hk1 : 1 ≤ 1 / (1 - hell.s) := by rw [le_div_iff₀ hs1]; linarith [hell.hs0]
  have hωpos : 0 < |hell.ωc| := abs_pos.2 hell.hωc
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  have hx₀C : chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (e : ℂ) =
      thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ) := chebPolyC_real n.K cx n.a n.b e
  set Yc := (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 with hYc
  set Y := (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 with hY
  set ω' := (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 with hω'
  have hsx := abs_sOf_le hab' he
  have hceq : n.c + n.h * sOf (n.a : ℝ) n.b e = e := e_of_s hab' e
  have heU : (e : ℂ) ∈ Ue (n.vr : ℝ) n.c n.h := by
    have h1 := mem_Ue (c := n.c) hh (real_mem_Ell hϱ hsx)
    have h2 : ((n.c + n.h * sOf (n.a : ℝ) n.b e : ℝ) : ℂ) ∈ Ue (n.vr : ℝ) n.c n.h := by simpa using h1
    rwa [hceq] at h2
  have hmY : ‖Y - Yc‖ ≤ hell.y1 := by
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).1) hcdef hhdef heU
    have h2 : Y = (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (e : ℂ)).1 := by rw [hx₀C]
    rw [h2, hYc, chebPolyC_fst, chebPolyC_fst]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hell.hy1)
    exact mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (by positivity)
  have hmW : ‖ω' - (hell.ωc : ℂ)‖ ≤ hell.w1 := by
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).2) hcdef hhdef heU
    have h2 : ω' = (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (e : ℂ)).2 := by rw [hx₀C]
    rw [h2, ← hell.hxc2, chebPolyC_snd, chebPolyC_snd]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hell.hw1c)
    exact mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (by positivity)
  have hy' : ‖Y - Yc‖ ≤ hell.y1 + n.R' := by linarith
  have hω'near : ‖ω' - (hell.ωc : ℂ)‖ ≤ hell.s * |hell.ωc| := by linarith [hell.hw1R]
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (hell.ωc : ℂ) g)‖ ≤
      (1 / (1 - hell.s) - 1) * ‖Alg.coef p (Bop ρ 0 (hell.ωc : ℂ) g)‖ := fun g p => bop_mult_near hell.hωc hell.hs hω'near g p
  have hee : ‖(e : ℂ) - (n.c : ℂ)‖ ≤ n.h * al := by
    have h1 : e - n.c = n.h * sOf (n.a : ℝ) n.b e := by linarith
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs, h1, abs_mul, abs_of_pos hh]
    exact (mul_le_mul_of_nonneg_left hsx hh.le).trans (by linarith)
  have hee' : |e - n.c| ≤ n.h * al := by
    rwa [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs] at hee
  have htt : ‖((e1 e : ℝ) : ℂ) - (tp n.c : ℂ)‖ ≤ tp (n.c + n.h * al) - tp n.c := by
    have h1 := norm_tt_sub hal0 hb hee
    have : ((e1 e : ℝ) : ℂ) = (e : ℂ) / (1 - (e : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hball := ball_bounds (d₁ := 0) (ε₁ := n.eps1) hc0 hal0 hb hk1 hell.hωc (ω' := ω') (ee' := (e : ℂ)) (tt' := ((e1 e : ℝ) : ℂ))
    (Y' := Y) (E₁ := E₁) hell.hn0 hy' (by simp) hee htt hmult
  have hB : ‖Bop ρ 0 ω'‖ ≤ n.ell.kB / ρ := by
    have := norm_Bop_near (ρ := ρ) hell.hωc hell.hs hω'near
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - hell.s)) ≤ 1 / ρ * (n.ell.kB : ℝ) := mul_le_mul_of_nonneg_left hell.hK (by positivity)
      _ = (n.ell.kB : ℝ) / ρ := by ring
  have hε' : (0 : ℝ) < n.eps1 := hell.hε
  have hWb := fun E'' hE'' => (hball E'' hE'')
  simp only [add_zero] at hWb
  have hW : ∀ E'' ∈ closedBall E₁ (n.eps1 : ℝ), ‖Wof ρ Y E''‖ ≤ hell.Wb := fun E'' hE'' => (hWb E'' hE'').1.trans hell.hWb
  have hZ : ∀ E'' ∈ closedBall E₁ (n.eps1 : ℝ), ‖Zof ρ ω' Y E''‖ ≤ hell.Zb := fun E'' hE'' => (hWb E'' hE'').2.1.trans hell.hZb
  have hP : ∀ E'' ∈ closedBall E₁ (n.eps1 : ℝ), ‖Pof ρ e ω' Y E''‖ ≤ hell.Pb := fun E'' hE'' => (hWb E'' hE'').2.2.1.trans hell.hPb
  have hE : ∀ E'' ∈ closedBall E₁ (n.eps1 : ℝ), ‖E''‖ ≤ hell.Eb := fun E'' hE'' => (hWb E'' hE'').2.2.2.trans hell.hEb
  have hc : E₁ ∈ closedBall E₁ (n.eps1 : ℝ) := mem_closedBall_self hε'.le
  have hW0 : 0 ≤ hell.Wb := (norm_nonneg _).trans (hW _ hc)
  have hZ0 : 0 ≤ hell.Zb := (norm_nonneg _).trans (hZ _ hc)
  have hP0 : 0 ≤ hell.Pb := (norm_nonneg _).trans (hP _ hc)
  have hE0 : 0 ≤ hell.Eb := (norm_nonneg _).trans (hE _ hc)
  have hK0 : (0 : ℝ) ≤ n.ell.kB := by
    have := (norm_nonneg _).trans hB
    have h2 := mul_nonneg this hρ.le
    rwa [div_mul_cancel₀ _ hρ.ne'] at h2
  have he0 : 0 ≤ e := ha0.trans he.1
  have heb : e ≤ n.c + n.h * al := by
    have := (abs_le.1 hee').2; linarith
  have he1 : e < 1 := lt_of_le_of_lt heb hb
  -- gH ≥ 1
  have hlast := hell.hlast
  have hgH1 : (1 : ℝ) ≤ n.ell.gH := by
    refine le_trans ?_ hell.hgHn
    rw [le_div_iff₀ hlast]
    have : 0 ≤ (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * al)) := by positivity
    nlinarith
  have hgH0 : (0 : ℝ) ≤ n.ell.gH := by linarith
  -- the Lipschitz constant
  have hq0 : (0 : ℝ) ≤ n.fld.qt := hell.hq0
  have hq1 : (n.fld.qt : ℝ) < 1 := by exact_mod_cast hn.hqt
  have hqe : qb ρ e (n.ell.kB : ℝ) hell.Wb hell.Zb hell.Pb hell.Eb (n.eps1 : ℝ) ≤ (n.fld.qt : ℝ) :=
    (qb_le_qbT hρ.le hgH1 he0 heb hb hK0 hW0 hZ0 hP0 hE0).trans hell.hqb
  have hlip := lip_Phi (ρ := ρ) ⟨he0, he1⟩ hε'.le hB hW hZ hP hE
  have hlip' : ∀ E ∈ closedBall E₁ (n.eps1 : ℝ), ∀ E' ∈ closedBall E₁ (n.eps1 : ℝ),
      ‖Phi ρ e ω' Y E - Phi ρ e ω' Y E'‖ ≤ (n.fld.qt : ℝ) * ‖E - E'‖ := fun E hE E' hE' =>
    (hlip E hE E' hE').trans (mul_le_mul_of_nonneg_right hqe (norm_nonneg _))
  -- the residual
  have hpos : ∀ j ≤ hell.DE.N, 0 < 1 + (n.c - n.h * al) * (2 * (j : ℝ) + 1) := by
    intro j hj
    have h2 : (0 : ℝ) < 2 * (hell.DE.N : ℝ) + 1 := by positivity
    have hposN : 0 < 1 + (n.c - n.h * al) * (2 * (n.N₀ : ℝ) + 1) := by
      have h2 : (0 : ℝ) < 2 * (n.N₀ : ℝ) + 1 := by positivity
      have hlow' : -(1 / (2 * (n.N₀ : ℝ) + 1)) < n.c - n.h * al := hell.hlow
      have := mul_lt_mul_of_pos_right hlow' h2
      have h3 : (-(1 / (2 * (n.N₀ : ℝ) + 1))) * (2 * (n.N₀ : ℝ) + 1) = -1 := by field_simp
      linarith
    exact one_add_pos (N := n.N₀) hposN (hell.hDEN ▸ hj)
  have hdE : ‖Hop ρ 0 e (Qof n.c (hell.ωc : ℂ) Yc E₁) - Hop ρ 0 n.c (Qof n.c (hell.ωc : ℂ) Yc E₁)‖ ≤ dEell n hell.DE := by
    have := dE_node (r := ρ) (σ := 0) hρ le_rfl hc0 hal0 hb hell.hωc hell.hn0 hell.hfix (hell.hDE) hell.hqm hpos hell.hηm hgH1 he0
      (by linarith [(abs_le.1 hee').1, hh, hcdef, hhdef, he.1] : n.c - n.h * al ≤ e) hee'
    exact bd_iff_norm.1 this
  have hfixg : E₁ = Hop ρ 0 n.c (Qg (tp n.c : ℂ) (n.c : ℂ) (hell.ωc : ℂ) Yc E₁) := hell.hfix
  have hres := res_bound (d₁ := 0) (dE := dEell n hell.DE) (gH := n.ell.gH) hc0 hal0 hb hk1 hell.hωc (ω' := ω') (ee' := (e : ℂ))
    (tt' := ((e1 e : ℝ) : ℂ)) (Y' := Y) (E₁ := E₁) hell.hn0 hy' (by simp) hee htt hmult (H := Hop ρ 0 n.c) (H' := Hop ρ 0 e) hfixg hdE
    (fun f => ((Hop ρ 0 e).le_opNorm f).trans (mul_le_mul (le_trans (norm_Hop_le ρ 0 e) hgH1) le_rfl (norm_nonneg _) hgH0)) hgH0
  have hres' : ‖Phi ρ e ω' Y E₁ - E₁‖ < (1 - (n.fld.qt : ℝ)) * n.eps1 := lt_of_le_of_lt hres hell.hres
  have hmap : Set.MapsTo (Phi ρ e ω' Y) (closedBall E₁ (n.eps1 : ℝ)) (closedBall E₁ (n.eps1 : ℝ)) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip' E hE E₁ hc
    have h2 : ‖E - E₁‖ ≤ n.eps1 := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Phi ρ e ω' Y E - E₁‖ = ‖(Phi ρ e ω' Y E - Phi ρ e ω' Y E₁) + (Phi ρ e ω' Y E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
      _ ≤ n.fld.qt * n.eps1 + (1 - n.fld.qt) * n.eps1 := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0)) hres'.le
      _ = n.eps1 := by ring
  have hLip : LipschitzOnWith ((n.fld.qt : ℝ).toNNReal) (Phi ρ e ω' Y) (closedBall E₁ (n.eps1 : ℝ)) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0]
    exact hlip' E hE E' hE'
  have hqn : (((n.fld.qt : ℝ).toNNReal : NNReal) : ℝ) < 1 := by rwa [Real.coe_toNNReal _ hq0]
  obtain ⟨Es, hEs, hfixs⟩ := exists_fix_of_contr hqn hε' ω' Y hmap hLip
  have hEE : E₀ = Es := Phi_unique e ω' Y hE₀ hfixs
  rw [hEE]; exact hEs

end Ball

end DSS.NKHypDE
