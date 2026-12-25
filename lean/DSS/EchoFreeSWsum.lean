import DSS.EchoFreeSGeom

/-!
# The tail lemma: the sum of the weights (proof/FORMAL.md row 58; #1329, part 3)

`Wsum_le`: for every j ≥ j₁ the sum Σ_{(y,z) ∈ Rj j} W_j(y, z) is at most the same sum at j₁ plus 12 A(y₀) H, where
y₀ = ⌈(j₁ + 2)/3⌉. The pairs of `Rj j₁` do not grow with j (`W_anti`), and each new pair is bounded by the term it
had when it entered, which is 3 A(M) G_M(μ) with M the larger and μ the smaller of its two numbers.
-/

set_option autoImplicit false

namespace DSS.EchoFreeS

open Finset

/-- H = Σ_{μ=1}^{J−1} G_(y₀)(μ) + 4 G_(y₀)(J). -/
def Hq (n J y0 : ℕ) (e : ℕ → ℤ) : ℚ := ∑ μ ∈ Ico 1 J, Gq n e y0 μ + 4 * Gq n e y0 J

theorem Rj_mono {j j' : ℕ} (h : j ≤ j') : Rj j ⊆ Rj j' := by
  intro q hq
  rw [mem_Rj] at hq ⊢
  omega

theorem W_anti (n : ℕ) (e : ℕ → ℤ) (y z j0 : ℕ) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z) (he : 0 ≤ e y * e z)
    (h0 : (y, z) ∈ Rj j0) (hn : n < j0 + 2 - y - z) (j : ℕ) (hj : j0 ≤ j) :
    W n e j y z ≤ W n e j0 y z := by
  induction j, hj using Nat.le_induction with
  | base => exact le_rfl
  | succ j hj ih =>
    refine le_trans ?_ ih
    have hm := Rj_mono hj h0
    rw [mem_Rj] at hm
    obtain ⟨_, _, _, h1, h2⟩ := hm
    exact W_succ_le n e j y z hy1 hyz (by simp only at h1 h2; omega) (by simp only at h1 h2; omega)
      (by omega) he

theorem W_two_le (n : ℕ) (e : ℕ → ℤ) (j : ℕ) (y z : ℕ) (hz1 : 1 ≤ z) (hzy : z ≤ y) (he0 : ∀ k, 0 ≤ e k)
    (hyn : n < y) (hj : 2 * y + z - 1 ≤ j) (hy1 : 1 ≤ y) (hyz : 3 ≤ y + z) :
    W n e j y z ≤ 3 * Aq n e y * Gq n e y z := by
  have h0 : (y, z) ∈ Rj (2 * y + z - 1) := by
    rw [mem_Rj]; omega
  have hn : n < 2 * y + z - 1 + 2 - y - z := by omega
  have hanti := W_anti n e y z (2 * y + z - 1) hy1 hyz (mul_nonneg (he0 y) (he0 z)) h0 hn j hj
  refine le_trans hanti ?_
  unfold W Aq Gq
  have e1 : 2 * y + z - 1 + 2 - y - z = y + 1 := by omega
  rw [e1]
  have hsplit := PI_split n (y + 1) (2 * y) (2 * y + z - 1) (by omega) (by omega)
  have hP1 : 0 < PI n (y + 1) (2 * y) := PI_pos n _ _ (by omega)
  have hP2 : 0 < PI n (2 * y) (2 * y + z - 1) := PI_pos n _ _ (by omega)
  have hw : ((2 * y + z - 1 : ℕ) : ℚ) + 1 + y - z = 3 * y := by
    have : (2 * y + z - 1 : ℕ) + 1 = 2 * y + z := by omega
    have h2 : (((2 * y + z - 1 : ℕ) + 1 : ℕ) : ℚ) = ((2 * y + z : ℕ) : ℚ) := by rw [this]
    push_cast at h2
    linarith
  rw [hw, hsplit]
  apply le_of_eq
  field_simp

theorem W_two_le' (n : ℕ) (e : ℕ → ℤ) (j : ℕ) (y z : ℕ) (hy1 : 1 ≤ y) (hyz : y < z) (he0 : ∀ k, 0 ≤ e k)
    (hzn : n < z) (hj : y + 2 * z - 1 ≤ j) :
    W n e j y z ≤ 3 * Aq n e z * Gq n e z y := by
  have h0 : (y, z) ∈ Rj (y + 2 * z - 1) := by
    rw [mem_Rj]; omega
  have hn : n < y + 2 * z - 1 + 2 - y - z := by omega
  have hanti := W_anti n e y z (y + 2 * z - 1) hy1 (by omega) (mul_nonneg (he0 y) (he0 z)) h0 hn j hj
  refine le_trans hanti ?_
  unfold W Aq Gq
  have e1 : y + 2 * z - 1 + 2 - y - z = z + 1 := by omega
  rw [e1]
  have hsplit := PI_split n (z + 1) (2 * z) (y + 2 * z - 1) (by omega) (by omega)
  have hsplit' : 2 * z + y - 1 = y + 2 * z - 1 := by omega
  have hP1 : 0 < PI n (z + 1) (2 * z) := PI_pos n _ _ (by omega)
  have hP2 : 0 < PI n (2 * z) (y + 2 * z - 1) := PI_pos n _ _ (by omega)
  have hw : ((y + 2 * z - 1 : ℕ) : ℚ) + 1 + y - z = 2 * y + z := by
    have : (y + 2 * z - 1 : ℕ) + 1 = y + 2 * z := by omega
    have h2 : (((y + 2 * z - 1 : ℕ) + 1 : ℕ) : ℚ) = ((y + 2 * z : ℕ) : ℚ) := by rw [this]
    push_cast at h2
    linarith
  rw [hw, hsplit', hsplit]
  have hyz' : (y : ℚ) + 1 ≤ z := by exact_mod_cast hyz
  have hE : (0 : ℚ) ≤ (e y : ℚ) * e z := mul_nonneg (by exact_mod_cast he0 y) (by exact_mod_cast he0 z)
  have : (2 * (y : ℚ) + z) * ((e y : ℚ) * e z) ≤ 3 * z * ((e z : ℚ) * e y) := by
    nlinarith [mul_nonneg (sub_nonneg.2 hyz') hE]
  calc (2 * (y : ℚ) + z) * ((e y : ℚ) * e z) / (PI n (z + 1) (2 * z) * PI n (2 * z) (y + 2 * z - 1))
      ≤ 3 * z * ((e z : ℚ) * e y) / (PI n (z + 1) (2 * z) * PI n (2 * z) (y + 2 * z - 1)) := by
        gcongr
    _ = _ := by field_simp

theorem sum_le_via_mapQ {S T : Finset (ℕ × ℕ)} (φ : ℕ × ℕ → ℕ × ℕ)
    (hinj : ∀ x ∈ S, ∀ y ∈ S, φ x = φ y → x = y) (hmap : ∀ x ∈ S, φ x ∈ T)
    (G F : ℕ × ℕ → ℚ) (hGF : ∀ x ∈ S, G x ≤ F (φ x)) (hF : ∀ y ∈ T, 0 ≤ F y) :
    ∑ x ∈ S, G x ≤ ∑ y ∈ T, F y := by
  refine le_trans (Finset.sum_le_sum hGF) ?_
  rw [← Finset.sum_image hinj]
  refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun y hy _ => hF y hy
  intro y hy
  obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hy
  exact hmap x hx

theorem Wsum_le (n J j1 y0 : ℕ) (e : ℕ → ℤ) (hJ : 3 * n + 8 ≤ 2 * J) (hj1 : 3 * J + 2 ≤ j1)
    (hy0 : 3 * y0 ≤ j1 + 2) (hJy : J ≤ y0) (he0 : ∀ k, 0 ≤ e k)
    (hu : ∀ k, J ≤ k → (e (k + 1) : ℚ) ≤ uu n (k + 1) * (e k : ℚ)) (j : ℕ) (hj : j1 ≤ j) :
    ∑ y ∈ Rj j, W n e j y.1 y.2 ≤
      ∑ y ∈ Rj j1, W n e j1 y.1 y.2 + 12 * Aq n e y0 * Hq n J y0 e := by
  have hsub : Rj j1 ⊆ Rj j := Rj_mono hj
  rw [← Finset.sum_sdiff hsub]
  have hnJ : n < J := by omega
  have part1 : ∑ y ∈ Rj j1, W n e j y.1 y.2 ≤ ∑ y ∈ Rj j1, W n e j1 y.1 y.2 := by
    refine Finset.sum_le_sum fun y hy => ?_
    have hy' := hy
    rw [mem_Rj] at hy'
    refine W_anti n e y.1 y.2 j1 hy'.1 (by omega) (mul_nonneg (he0 _) (he0 _)) hy (by omega) j hj
  have hAnn : ∀ M, y0 ≤ M → 0 ≤ Aq n e M := fun M hM => by
    unfold Aq
    exact div_nonneg (mul_nonneg (by positivity) (by exact_mod_cast he0 M)) (PI_pos n _ _ (by omega)).le
  have hGnn : ∀ M μ, y0 ≤ M → 0 ≤ Gq n e M μ := fun M μ hM => by
    unfold Gq
    exact div_nonneg (by exact_mod_cast he0 μ) (PI_pos n _ _ (by omega)).le
  set Tgt : Finset (ℕ × ℕ) := ((Ico y0 (j + 1)) ×ˢ (Ico 1 (j + 1))).filter (fun q => q.2 ≤ q.1) with hTgt
  have hmemT : ∀ q : ℕ × ℕ, q ∈ Tgt ↔ q.1 ∈ Ico y0 (j + 1) ∧ q.2 ∈ Ico 1 (q.1 + 1) := by
    intro q
    simp only [hTgt, mem_filter, mem_product, mem_Ico]
    omega
  have hTnn : ∀ q ∈ Tgt, 0 ≤ 3 * Aq n e q.1 * Gq n e q.1 q.2 := by
    intro q hq
    have := ((hmemT q).1 hq).1
    rw [mem_Ico] at this
    exact mul_nonneg (mul_nonneg (by norm_num) (hAnn _ this.1)) (hGnn _ _ this.1)
  have hnested : ∑ q ∈ Tgt, 3 * Aq n e q.1 * Gq n e q.1 q.2 =
      ∑ M ∈ Ico y0 (j + 1), ∑ μ ∈ Ico 1 (M + 1), 3 * Aq n e M * Gq n e M μ :=
    Finset.sum_finset_product' Tgt (Ico y0 (j + 1)) (fun M => Ico 1 (M + 1)) hmemT
      (f := fun M μ => 3 * Aq n e M * Gq n e M μ)
  have hTsum := tgt_sum_le n J y0 j e hJ hJy he0 hu
  rw [← hnested] at hTsum
  have part2 : ∑ y ∈ Rj j \ Rj j1, W n e j y.1 y.2 ≤ 12 * Aq n e y0 * Hq n J y0 e := by
    set D := Rj j \ Rj j1 with hD
    have hmemD : ∀ q ∈ D, q ∈ Rj j ∧ ¬ (1 ≤ q.1 ∧ 1 ≤ q.2 ∧ 3 ≤ q.1 + q.2 ∧ 2 * q.1 + q.2 ≤ j1 + 1 ∧
        q.1 + 2 * q.2 ≤ j1 + 1) := by
      intro q hq
      rw [hD, mem_sdiff] at hq
      rw [← mem_Rj]
      exact hq
    rw [← Finset.sum_filter_add_sum_filter_not D (fun q : ℕ × ℕ => q.2 ≤ q.1)]
    have hD1 : ∑ q ∈ D.filter (fun q : ℕ × ℕ => q.2 ≤ q.1), W n e j q.1 q.2 ≤
        ∑ q ∈ Tgt, 3 * Aq n e q.1 * Gq n e q.1 q.2 := by
      refine sum_le_via_mapQ (fun q => q) (fun x _ y _ h => h) ?_ _ _ ?_ hTnn
      · intro q hq
        rw [mem_filter] at hq
        obtain ⟨hqD, hzy⟩ := hq
        obtain ⟨h1, h2⟩ := hmemD q hqD
        rw [mem_Rj] at h1
        rw [hmemT, mem_Ico, mem_Ico]
        omega
      · intro q hq
        rw [mem_filter] at hq
        obtain ⟨hqD, hzy⟩ := hq
        obtain ⟨h1, h2⟩ := hmemD q hqD
        rw [mem_Rj] at h1
        exact W_two_le n e j q.1 q.2 h1.2.1 hzy he0 (by omega) (by omega) h1.1 h1.2.2.1
    have hD2 : ∑ q ∈ D.filter (fun q : ℕ × ℕ => ¬ q.2 ≤ q.1), W n e j q.1 q.2 ≤
        ∑ q ∈ Tgt, 3 * Aq n e q.1 * Gq n e q.1 q.2 := by
      refine sum_le_via_mapQ (fun q => (q.2, q.1)) ?_ ?_ _ _ ?_ hTnn
      · intro x _ y _ h
        simp only [Prod.ext_iff] at h ⊢
        omega
      · intro q hq
        rw [mem_filter] at hq
        obtain ⟨hqD, hzy⟩ := hq
        obtain ⟨h1, h2⟩ := hmemD q hqD
        rw [mem_Rj] at h1
        rw [hmemT, mem_Ico, mem_Ico]
        simp only
        omega
      · intro q hq
        rw [mem_filter] at hq
        obtain ⟨hqD, hzy⟩ := hq
        obtain ⟨h1, h2⟩ := hmemD q hqD
        rw [mem_Rj] at h1
        exact W_two_le' n e j q.1 q.2 h1.1 (by omega) he0 (by omega) (by omega)
    unfold Hq
    linarith
  linarith

end DSS.EchoFreeS
