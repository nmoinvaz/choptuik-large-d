import DSS.NKBoxLocal
import DSS.NKBoxArith

/-!
# The nodes' neighborhoods cover the box, and the center moves little inside one (proof/A_all.md §7; row 76; #1329)

* `abs_T_sub_le`: `|T_k(s) − T_k(s')| ≤ k² |s − s'|` on `[−1, 1]` (the note's `|T_k(s') − T_k(s)| ≤ min(2, k²|s' − s|)`):
  `cos kθ − cos kθ' = −2 sin(k a) sin(k b)` and `|sin(m φ)| ≤ m |sin φ|`.
* `norm_chebPoly_sub_le`: the center `Σ c_k T_k(s)` moves by at most `Σ ‖c_k‖ min(2, k² |s − s'|)` (nk_box.py:108, `k2`, `normY`).
* `rnode N i = round(cos((2i+1)π/(2N)) 2^30)/2^30` (nk_box.py:30); `gapAt` is the note's `gap` (nk_box.py:107, without the factor
  `1 + 10⁻⁹`, which is `η` here); `cover_lt`: every `s ∈ [−1, 1]` is within `gapAt i (1 + η)` of some node `i`, strictly;
  `rnode_strictAnti`: the rounded nodes decrease strictly for `2 ≤ N ≤ 1000`.
* `fieldNumsLoc_box`: the `NodeNums` of the `N` nodes of a box, with `y1`, `w1` at least the center's change over the node's
  neighborhood plus `R'`, give `FieldNumsLoc` at every `e` of the box.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBoxCover

open Metric Set Finset DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKReal DSS.NKCenters DSS.NKNodes DSS.NKBoxLocal Polynomial.Chebyshev

theorem abs_sin_nat_mul_le (m : ℕ) (φ : ℝ) : |Real.sin (m * φ)| ≤ m * |Real.sin φ| := by
  induction m with
  | zero => simp
  | succ m ih =>
    have h : Real.sin (((m + 1 : ℕ) : ℝ) * φ) = Real.sin (m * φ) * Real.cos φ + Real.cos (m * φ) * Real.sin φ := by
      rw [← Real.sin_add]; congr 1; push_cast; ring
    rw [h]
    have h1 : |Real.sin (m * φ) * Real.cos φ| ≤ |Real.sin (m * φ)| := by
      rw [abs_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)
    have h2 : |Real.cos (m * φ) * Real.sin φ| ≤ |Real.sin φ| := by
      rw [abs_mul]
      exact mul_le_of_le_one_left (abs_nonneg _) (Real.abs_cos_le_one _)
    calc _ ≤ |Real.sin (m * φ) * Real.cos φ| + |Real.cos (m * φ) * Real.sin φ| := abs_add_le _ _
      _ ≤ |Real.sin (m * φ)| + |Real.sin φ| := add_le_add h1 h2
      _ ≤ ((m + 1 : ℕ) : ℝ) * |Real.sin φ| := by push_cast; linarith

theorem abs_cos_nat_sub_le (k : ℕ) (θ θ' : ℝ) :
    |Real.cos (k * θ) - Real.cos (k * θ')| ≤ (k : ℝ) ^ 2 * |Real.cos θ - Real.cos θ'| := by
  rw [Real.cos_sub_cos, Real.cos_sub_cos]
  have e1 : (k * θ + k * θ') / 2 = k * ((θ + θ') / 2) := by ring
  have e2 : (k * θ - k * θ') / 2 = k * ((θ - θ') / 2) := by ring
  rw [e1, e2]
  have h1 := abs_sin_nat_mul_le k ((θ + θ') / 2)
  have h2 := abs_sin_nat_mul_le k ((θ - θ') / 2)
  rw [abs_mul, abs_mul, abs_mul, abs_mul]
  simp only [abs_neg, abs_two]
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  calc 2 * |Real.sin (k * ((θ + θ') / 2))| * |Real.sin (k * ((θ - θ') / 2))|
      ≤ 2 * (k * |Real.sin ((θ + θ') / 2)|) * (k * |Real.sin ((θ - θ') / 2)|) := by
        gcongr
    _ = (k : ℝ) ^ 2 * (2 * |Real.sin ((θ + θ') / 2)| * |Real.sin ((θ - θ') / 2)|) := by ring

theorem abs_T_sub_le (k : ℕ) {s s' : ℝ} (hs : |s| ≤ 1) (hs' : |s'| ≤ 1) :
    |(T ℝ (k : ℤ)).eval s - (T ℝ (k : ℤ)).eval s'| ≤ (k : ℝ) ^ 2 * |s - s'| := by
  obtain ⟨θ, hθ⟩ : ∃ θ, Real.cos θ = s := ⟨Real.arccos s, Real.cos_arccos (abs_le.1 hs).1 (abs_le.1 hs).2⟩
  obtain ⟨θ', hθ'⟩ : ∃ θ', Real.cos θ' = s' :=
    ⟨Real.arccos s', Real.cos_arccos (abs_le.1 hs').1 (abs_le.1 hs').2⟩
  subst hθ hθ'
  rw [T_real_cos, T_real_cos]
  simpa using abs_cos_nat_sub_le k θ θ'

theorem abs_T_sub_le_min (k : ℕ) {s s' : ℝ} (hs : |s| ≤ 1) (hs' : |s'| ≤ 1) :
    |(T ℝ (k : ℤ)).eval s - (T ℝ (k : ℤ)).eval s'| ≤ min 2 ((k : ℝ) ^ 2 * |s - s'|) := by
  refine le_min ?_ (abs_T_sub_le k hs hs')
  calc _ ≤ |(T ℝ (k : ℤ)).eval s| + |(T ℝ (k : ℤ)).eval s'| := abs_sub _ _
    _ ≤ 1 + 1 := add_le_add (abs_eval_T_real_le_one _ hs) (abs_eval_T_real_le_one _ hs')
    _ = 2 := by norm_num

section Poly

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W] [NormedSpace ℝ W]

theorem norm_chebPoly_sub_le (K : ℕ) (c : ℕ → V) (a b e e' : ℝ) (he : |sOf a b e| ≤ 1) (he' : |sOf a b e'| ≤ 1) :
    ‖chebPoly K c a b e - chebPoly K c a b e'‖ ≤
      ∑ k ∈ range K, ‖c k‖ * min 2 ((k : ℝ) ^ 2 * |sOf a b e - sOf a b e'|) := by
  unfold chebPoly
  rw [← Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [← sub_smul, norm_smul, Real.norm_eq_abs, mul_comm]
  exact mul_le_mul_of_nonneg_left (abs_T_sub_le_min k he he') (norm_nonneg _)

theorem chebPoly_map (f : V →ₗ[ℝ] W) (K : ℕ) (c : ℕ → V) (a b e : ℝ) :
    f (chebPoly K c a b e) = chebPoly K (fun k => f (c k)) a b e := by
  unfold chebPoly
  rw [map_sum]
  simp only [map_smul]

end Poly

section Cover

/-- Upper end of the cell of node `i`: the midpoint to the previous node, or `1`. -/
noncomputable def cellHi (x : ℕ → ℝ) (i : ℕ) : ℝ := if i = 0 then 1 else (x (i - 1) + x i) / 2

/-- Lower end of the cell of node `i` (of `N`): the midpoint to the next node, or `−1`. -/
noncomputable def cellLo (N : ℕ) (x : ℕ → ℝ) (i : ℕ) : ℝ := if i + 1 = N then -1 else (x i + x (i + 1)) / 2

/-- The note's `gap` (nk_box.py:107): `max(g[r+1] − x_r, x_r − g[r])` for the cell of node `r`. -/
noncomputable def gapAt (N : ℕ) (x : ℕ → ℝ) (i : ℕ) : ℝ := max (cellHi x i - x i) (x i - cellLo N x i)

theorem exists_cell {N : ℕ} (hN : 0 < N) (x : ℕ → ℝ) {s : ℝ} (hs : -1 ≤ s) (hs1 : s ≤ 1) :
    ∃ i < N, cellLo N x i ≤ s ∧ s ≤ cellHi x i := by
  have hex : ∃ i, i < N ∧ cellLo N x i ≤ s := ⟨N - 1, by omega, by simp [cellLo, Nat.sub_add_cancel hN, hs]⟩
  classical
  obtain ⟨f, hfN, hlo, hmin⟩ : ∃ f, f < N ∧ cellLo N x f ≤ s ∧ ∀ j < f, ¬(j < N ∧ cellLo N x j ≤ s) :=
    ⟨Nat.find hex, (Nat.find_spec hex).1, (Nat.find_spec hex).2, fun j hj => Nat.find_min hex hj⟩
  refine ⟨f, hfN, hlo, ?_⟩
  by_cases h0 : f = 0
  · simp [cellHi, h0, hs1]
  · have hlt : s < cellLo N x (f - 1) := by
      by_contra hc
      exact hmin (f - 1) (by omega) ⟨by omega, not_lt.1 hc⟩
    have hne : f - 1 + 1 ≠ N := by omega
    have e : f - 1 + 1 = f := by omega
    have key : cellLo N x (f - 1) = cellHi x f := by
      unfold cellLo cellHi
      simp only [hne, h0, ite_false]
      rw [e]
    rw [key] at hlt
    exact hlt.le

theorem cover {N : ℕ} (hN : 0 < N) (x : ℕ → ℝ) {s : ℝ} (hs : |s| ≤ 1) : ∃ i < N, |s - x i| ≤ gapAt N x i := by
  obtain ⟨i, hi, h1, h2⟩ := exists_cell hN x (abs_le.1 hs).1 (abs_le.1 hs).2
  refine ⟨i, hi, ?_⟩
  rw [abs_le]
  unfold gapAt
  constructor
  · have : x i - cellLo N x i ≤ max (cellHi x i - x i) (x i - cellLo N x i) := le_max_right _ _
    linarith
  · have : cellHi x i - x i ≤ max (cellHi x i - x i) (x i - cellLo N x i) := le_max_left _ _
    linarith

theorem gapAt_pos {N : ℕ} (hN : 2 ≤ N) {x : ℕ → ℝ} (hx : ∀ i, i + 1 < N → x (i + 1) < x i) {i : ℕ} (hi : i < N) :
    0 < gapAt N x i := by
  unfold gapAt
  by_cases h : i + 1 = N
  · have h1 : i ≠ 0 := by omega
    have := hx (i - 1) (by omega)
    have e : i - 1 + 1 = i := by omega
    rw [e] at this
    refine lt_max_of_lt_left ?_
    simp only [cellHi, h1, ite_false]
    linarith
  · have := hx i (by omega)
    refine lt_max_of_lt_right ?_
    simp only [cellLo, h, ite_false]
    linarith

theorem cover_lt {N : ℕ} (hN : 2 ≤ N) {x : ℕ → ℝ} (hx : ∀ i, i + 1 < N → x (i + 1) < x i) {η : ℝ} (hη : 0 < η) {s : ℝ}
    (hs : |s| ≤ 1) : ∃ i < N, |s - x i| < gapAt N x i * (1 + η) := by
  obtain ⟨i, hi, h⟩ := cover (N := N) (by omega) x hs
  refine ⟨i, hi, lt_of_le_of_lt h ?_⟩
  have := gapAt_pos hN hx hi
  nlinarith

end Cover

section Round

/-- The node of `nk_box.py` (line 30): `round(cos(π(2k+1)/(2K)) 2^30)/2^30`. -/
noncomputable def rnode (N i : ℕ) : ℝ := ((round (node N i * 2 ^ 30) : ℤ) : ℝ) / 2 ^ 30

theorem abs_rnode_sub_le (N i : ℕ) : |rnode N i - node N i| ≤ (2 : ℝ)⁻¹ / 2 ^ 30 := by
  unfold rnode
  have h := abs_sub_round (node N i * 2 ^ 30)
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have : ((round (node N i * 2 ^ 30) : ℤ) : ℝ) / 2 ^ 30 - node N i =
      (((round (node N i * 2 ^ 30) : ℤ) : ℝ) - node N i * 2 ^ 30) / 2 ^ 30 := by field_simp
  rw [this, abs_div, abs_of_pos h30, div_le_div_iff_of_pos_right h30, abs_sub_comm]
  linarith

theorem abs_node_le (N i : ℕ) : |node N i| ≤ 1 := by
  unfold node; exact Real.abs_cos_le_one _

theorem abs_rnode_le (N i : ℕ) : |rnode N i| ≤ 1 := by
  unfold rnode
  have h0 := abs_node_le N i
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have hb : |node N i * 2 ^ 30| ≤ 2 ^ 30 := by
    rw [abs_mul, abs_of_pos h30]
    calc |node N i| * 2 ^ 30 ≤ 1 * 2 ^ 30 := by gcongr
      _ = 2 ^ 30 := one_mul _
  rw [abs_le] at hb
  obtain ⟨hb1, hb2⟩ := hb
  have h3' : round (node N i * 2 ^ 30) ≤ 2 ^ 30 := by
    rw [round_eq]
    have : ⌊node N i * 2 ^ 30 + 1 / 2⌋ < 2 ^ 30 + 1 := by
      rw [Int.floor_lt]; push_cast; linarith
    omega
  have h4' : -(2 ^ 30 : ℤ) ≤ round (node N i * 2 ^ 30) := by
    rw [round_eq, Int.le_floor]; push_cast; linarith
  have h3 : ((round (node N i * 2 ^ 30) : ℤ) : ℝ) ≤ 2 ^ 30 := by exact_mod_cast h3'
  have h4 : -(2 ^ 30 : ℝ) ≤ ((round (node N i * 2 ^ 30) : ℤ) : ℝ) := by exact_mod_cast h4'
  rw [abs_div, abs_of_pos h30, div_le_one h30, abs_le]
  constructor <;> linarith

theorem sin_nat_mul_pi_div_ge {N m : ℕ} (hm : 1 ≤ m) (hmN : m + 1 ≤ N) :
    2 / (N : ℝ) ≤ Real.sin (m * Real.pi / N) := by
  have hN : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  by_cases h : 2 * m ≤ N
  · have hx : m * Real.pi / N ≤ Real.pi / 2 := by
      rw [div_le_div_iff₀ hN (by norm_num)]
      have : (2 * m : ℝ) ≤ N := by exact_mod_cast h
      nlinarith [Real.pi_pos]
    have := Real.mul_le_sin (by positivity : 0 ≤ (m : ℝ) * Real.pi / N) hx
    have e : 2 / Real.pi * (m * Real.pi / N) = 2 * m / N := by field_simp
    rw [e] at this
    refine le_trans ?_ this
    rw [div_le_div_iff_of_pos_right hN]
    have : (1 : ℝ) ≤ m := by exact_mod_cast hm
    linarith
  · have hm' : 1 ≤ N - m := by omega
    have hh : 2 * (N - m) ≤ N := by omega
    have hx : ((N - m : ℕ) : ℝ) * Real.pi / N ≤ Real.pi / 2 := by
      rw [div_le_div_iff₀ hN (by norm_num)]
      have : (2 * (N - m : ℕ) : ℝ) ≤ N := by exact_mod_cast hh
      nlinarith [Real.pi_pos]
    have := Real.mul_le_sin (by positivity : 0 ≤ ((N - m : ℕ) : ℝ) * Real.pi / N) hx
    have e : 2 / Real.pi * (((N - m : ℕ) : ℝ) * Real.pi / N) = 2 * ((N - m : ℕ) : ℝ) / N := by field_simp
    rw [e] at this
    have e2 : Real.sin (m * Real.pi / N) = Real.sin (((N - m : ℕ) : ℝ) * Real.pi / N) := by
      rw [← Real.sin_pi_sub]
      congr 1
      rw [Nat.cast_sub (by omega)]
      field_simp
    rw [e2]
    refine le_trans ?_ this
    rw [div_le_div_iff_of_pos_right hN]
    have : (1 : ℝ) ≤ ((N - m : ℕ) : ℝ) := by exact_mod_cast hm'
    linarith

/-- The exact nodes are `4/N²`-separated; the rounding is `2⁻³¹`. -/
theorem node_gap {N i : ℕ} (hN : 2 ≤ N) :
    node N i - node N (i + 1) = 2 * Real.sin ((i + 1) * Real.pi / N) * Real.sin (Real.pi / (2 * N)) := by
  unfold node
  have hN' : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  rw [Real.cos_sub_cos]
  have e1 : ((2 * (i : ℝ) + 1) / (2 * N) * Real.pi + (2 * ((i + 1 : ℕ) : ℝ) + 1) / (2 * N) * Real.pi) / 2 =
      ((i : ℝ) + 1) * Real.pi / N := by push_cast; field_simp; ring
  have e2 : ((2 * (i : ℝ) + 1) / (2 * N) * Real.pi - (2 * ((i + 1 : ℕ) : ℝ) + 1) / (2 * N) * Real.pi) / 2 =
      -(Real.pi / (2 * N)) := by push_cast; field_simp; ring
  push_cast at e1 e2 ⊢
  rw [e1, e2, Real.sin_neg]
  ring

theorem rnode_strictAnti {N : ℕ} (hN : 2 ≤ N) (hN1 : N ≤ 1000) {i : ℕ} (hi : i + 1 < N) : rnode N (i + 1) < rnode N i := by
  have hNr : (0 : ℝ) < N := by exact_mod_cast (by omega : 0 < N)
  have hNr1 : (N : ℝ) ≤ 1000 := by exact_mod_cast hN1
  have h1 := sin_nat_mul_pi_div_ge (N := N) (m := i + 1) (by omega) (by omega)
  have h2 : 1 / (N : ℝ) ≤ Real.sin (Real.pi / (2 * N)) := by
    have := Real.mul_le_sin (by positivity : 0 ≤ Real.pi / (2 * N)) (by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      have : (2 : ℝ) ≤ N := by exact_mod_cast hN
      nlinarith [Real.pi_pos])
    have e : 2 / Real.pi * (Real.pi / (2 * N)) = 1 / N := by field_simp
    rwa [e] at this
  have hg := node_gap (i := i) hN
  push_cast at h1
  have h3 : 2 / (N : ℝ) * (1 / N) ≤ Real.sin (((i : ℝ) + 1) * Real.pi / N) * Real.sin (Real.pi / (2 * N)) :=
    mul_le_mul h1 h2 (by positivity) (le_trans (by positivity) h1)
  have h4 : (2 : ℝ) / N * (1 / N) ≥ 2 / 1000 ^ 2 := by
    rw [ge_iff_le, show (2 : ℝ) / N * (1 / N) = 2 / (N * N) by field_simp]
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith
  have hr1 := abs_rnode_sub_le N i
  have hr2 := abs_rnode_sub_le N (i + 1)
  rw [abs_le] at hr1 hr2
  obtain ⟨hr1a, hr1b⟩ := hr1
  obtain ⟨hr2a, hr2b⟩ := hr2
  have h30 : (0 : ℝ) < 2 ^ 30 := by positivity
  have h5 : (2 : ℝ)⁻¹ / 2 ^ 30 < 1 / 1000000 := by
    norm_num
  linarith

end Round

section Assembly

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The `Y` coordinate of a point of `𝒜₁ × ℂ`, as a real-linear map. -/
noncomputable def yR : EOdd ρ →ₗ[ℝ] S ρ :=
  (((LinearMap.fst ℂ (S ρ) ℂ).comp ((thetaX ρ).toLinearEquiv.toLinearMap.comp (Xodd ρ).subtype)).restrictScalars ℝ)

theorem yR_apply (x : EOdd ρ) : yR x = (thetaX ρ (x : XP ρ)).1 := rfl

theorem abs_sOf_le {a b e : ℝ} (hab : a < b) (he : e ∈ Icc a b) : |sOf a b e| ≤ 1 := by
  unfold sOf
  rw [abs_div, abs_of_pos (show 0 < (b - a) / 2 by linarith), div_le_one (by linarith)]
  rw [abs_le]; constructor <;> linarith [he.1, he.2]

theorem sOf_node {a b : ℝ} (hab : a < b) (x : ℝ) : sOf a b ((a + b) / 2 + (b - a) / 2 * x) = x := by
  unfold sOf
  have : b - a ≠ 0 := by linarith
  field_simp
  ring

/-- **The nodes' neighborhoods cover the box.** For the `N` nodes `e_i = c + h · rnode N i` of the box `[a, b]` (`c, h` its middle
and half length), the neighborhoods `|e − e_i| < h · gap_i · (1 + η)` of `NodeNums` with `y1, w1` at least the change of the
center's `Y` and `ω` over the neighborhood, `Σ_k ‖c_k‖ min(2, k² gap_i (1+η))`, plus `R'`, give `FieldNumsLoc` at every `e` of the box. -/
theorem fieldNumsLoc_box {a b : ℝ} (hab : a < b) {N K : ℕ} (hN2 : 2 ≤ N) (hN : N ≤ 1000) {η : ℝ} (hη : 0 < η)
    (cx : ℕ → EOdd ρ) {r R' : ℝ} (hR : r < R') (y1 w1 : ℕ → ℝ)
    (hn : ∀ i < N, NodeNums (Icc a b) (chebPoly K cx a b) ((a + b) / 2 + (b - a) / 2 * rnode N i)
      ((b - a) / 2 * (gapAt N (rnode N) i * (1 + η))) (y1 i) (w1 i))
    (hy : ∀ i < N, ∑ k ∈ range K, ‖yR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ y1 i)
    (hw : ∀ i < N, ∑ k ∈ range K, ‖omegaR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ w1 i) :
    ∀ e ∈ Icc a b, FieldNumsLoc (Icc a b) e (chebPoly K cx a b e) r := by
  intro e he
  have hs := abs_sOf_le hab he
  obtain ⟨i, hi, hlt⟩ := cover_lt hN2 (fun i hi => rnode_strictAnti hN2 hN hi) hη hs
  set ek := (a + b) / 2 + (b - a) / 2 * rnode N i with hek
  have hh : 0 < (b - a) / 2 := by linarith
  have hsk : sOf a b ek = rnode N i := sOf_node hab _
  have hsk1 : |sOf a b ek| ≤ 1 := by rw [hsk]; exact abs_rnode_le N i
  have hee : e - ek = (b - a) / 2 * (sOf a b e - rnode N i) := by
    have hba : b - a ≠ 0 := by linarith
    unfold sOf; rw [hek]; field_simp; ring
  have hde : |e - ek| < (b - a) / 2 * (gapAt N (rnode N) i * (1 + η)) := by
    rw [hee, abs_mul, abs_of_pos hh]
    exact mul_lt_mul_of_pos_left hlt hh
  have hv : ∀ {V : Type _} [NormedAddCommGroup V] [NormedSpace ℝ V] (c : ℕ → V),
      ‖chebPoly K c a b e - chebPoly K c a b ek‖ ≤
        ∑ k ∈ range K, ‖c k‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) := by
    intro V _ _ c
    refine (norm_chebPoly_sub_le K c a b e ek hs hsk1).trans (Finset.sum_le_sum fun k _ => ?_)
    rw [hsk]
    exact mul_le_mul_of_nonneg_left (min_le_min_left _ (mul_le_mul_of_nonneg_left hlt.le (by positivity)))
      (norm_nonneg _)
  refine fieldNumsLoc_of_node (hn i hi) he hde hR ?_ ?_
  · have h1 := hv (fun k => yR (cx k))
    rw [← chebPoly_map (yR (ρ := ρ)) K cx a b e, ← chebPoly_map (yR (ρ := ρ)) K cx a b ek, ← map_sub] at h1
    have h2 : ‖(thetaX ρ ((chebPoly K cx a b e : EOdd ρ) : XP ρ)).1 - (thetaX ρ ((chebPoly K cx a b ek : EOdd ρ) : XP ρ)).1‖ =
        ‖yR (chebPoly K cx a b e - chebPoly K cx a b ek)‖ := by
      rw [map_sub, yR_apply, yR_apply]
    linarith [hy i hi]
  · have h1 := hv (fun k => omegaR (cx k))
    rw [← chebPoly_map (omegaR (ρ := ρ)) K cx a b e, ← chebPoly_map (omegaR (ρ := ρ)) K cx a b ek, ← map_sub] at h1
    have h2 : ‖(thetaX ρ ((chebPoly K cx a b e : EOdd ρ) : XP ρ)).2 - (thetaX ρ ((chebPoly K cx a b ek : EOdd ρ) : XP ρ)).2‖ =
        ‖omegaR (chebPoly K cx a b e - chebPoly K cx a b ek)‖ := by
      rw [map_sub, omegaR_apply, omegaR_apply]
    linarith [hw i hi]

/-- **`BoxHypL` for a box with polynomial centers, from the numbers at its nodes** (`fieldNumsLoc_box`): what is left of the
hypotheses of the box are the node numbers, the change of the center over each neighborhood (`hy`, `hw`, numbers of
`nk_box.py`'s `sample`) and the bounds `R, Z, C` and `idfin` of the inverse. -/
theorem boxHypL_of_nodes {a b : ℝ} (hab : a < b) (ha : 0 ≤ a) (hb : b < 1) {N K K' : ℕ} (hN2 : 2 ≤ N) (hN : N ≤ 1000)
    {η : ℝ} (hη : 0 < η) (cx : ℕ → EOdd ρ) (cX : ℕ → EOdd ρ →L[ℂ] EOdd ρ) {R Z C r R' : ℝ} (hR : r < R')
    (y1 w1 : ℕ → ℝ)
    (hn : ∀ i < N, NodeNums (Icc a b) (chebPoly K cx a b) ((a + b) / 2 + (b - a) / 2 * rnode N i)
      ((b - a) / 2 * (gapAt N (rnode N) i * (1 + η))) (y1 i) (w1 i))
    (hy : ∀ i < N, ∑ k ∈ range K, ‖yR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ y1 i)
    (hw : ∀ i < N, ∑ k ∈ range K, ‖omegaR (cx k)‖ * min 2 ((k : ℝ) ^ 2 * (gapAt N (rnode N) i * (1 + η))) + R' ≤ w1 i)
    (hid : ∀ e ∈ Icc a b, IdPlusFinRank (chebPoly K' cX a b e))
    (hres : ∀ e ∈ Icc a b, ‖chebPoly K' cX a b e (Fodd ρ e (parityPres e) (chebPoly K cx a b e))‖ ≤ R)
    (hcontr : ∀ e ∈ Icc a b, ‖ContinuousLinearMap.id ℂ (EOdd ρ) -
      chebPoly K' cX a b e ∘L dFodd (fun e => parityPres e) e (chebPoly K cx a b e)‖ ≤ Z)
    (hcurv : ∀ e ∈ Icc a b, ∀ x ∈ closedBall (chebPoly K cx a b e) r,
      ‖chebPoly K' cX a b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly K cx a b e))‖ ≤ C * ‖x - chebPoly K cx a b e‖) :
    BoxHypL (Icc a b) (chebPoly K cx a b) (chebPoly K' cX a b) R Z C r :=
  { sub := fun _ he => ⟨ha.trans he.1, lt_of_le_of_lt he.2 hb⟩
    nums := fieldNumsLoc_box hab hN2 hN hη cx hR y1 w1 hn hy hw
    idfin := hid
    res := hres
    contr := hcontr
    curv := hcurv }

end Assembly

end DSS.NKBoxCover
