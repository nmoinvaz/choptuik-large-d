import DSS.StripDiagHolo
import DSS.StripStep2b

/-!
# The coefficients `a_i` on Ω_c, in the variable conjugated to Ω₁ (#1329, leandiag)

`OcD R M L` is the note's Ω_c in the closed slit strip `−Mπ ≤ Im ω ≤ Lπ`: `Im ω ≤ −R`, or `Re ω + Im ω ≤ −2R`, or
`−R ≤ Im ω ≤ 0` and `Re ω ≥ R`.  Complex conjugation maps it onto `OmD R (Lπ) (Mπ)` (`OmD_conj`), the Ω₁-shaped set of
`StripDiagHolo.lean`, with the strip's two heights exchanged.

The inverse of `ω` on Ω_c is `ZcR`: `Zst` for `Re ω ≤ −R` (the closed strip without the slit) and `Zlo` for `Re ω > −R`
(there `Im ω ≤ 0`, below the slit).  The two agree where both are defined (`Zlo_eq_Zst`).  The coefficients of the equation
for `E` on Ω_c are `a_i(ZcR ω)`; for the Ω₁-shaped problem they are `aC_i ω = conj (a_i(ZcR (conj ω)))`.

* `ZcR_continuousOn`, `ZcR_ne_one`: continuity of `ZcR` on Ω_c and `ζ ≠ 1`.
* `ZcR_ai_bound`: `|a_i| ≤ 1/32` on Ω_c (`Wlo_ai_bound` for `Re ω > −R`, Lemma 1 in the strip and an approach from
  inside for `Re ω ≤ −R`).
* `aC_*`: continuity, holomorphy in the interior and realness on the line `Im = Mπ` of the conjugated coefficients.
-/

set_option autoImplicit false

namespace DSS.Strip

open Set Filter Topology Metric
open scoped ComplexConjugate

/-- The note's Ω_c in the closed slit strip. -/
def OcD (R M L : ℝ) : Set ℂ :=
  {ω | -(M * π) ≤ ω.im ∧ ω.im ≤ L * π ∧ (ω.im ≤ -R ∨ ω.re + ω.im ≤ -2 * R ∨ (ω.im ≤ 0 ∧ R ≤ ω.re))}

/-- The open core of Ω_c. -/
def OiC (R M L : ℝ) : Set ℂ :=
  {ω | -(M * π) < ω.im ∧ ω.im < L * π ∧ (ω.im < -R ∨ ω.re + ω.im < -2 * R ∨ (ω.im < 0 ∧ R < ω.re))}

theorem OmD_conj (R M L : ℝ) (ω : ℂ) : ω ∈ OmD R (L * π) (M * π) ↔ conj ω ∈ OcD R M L := by
  simp only [OmD, OcD, mem_setOf_eq, Complex.conj_re, Complex.conj_im]
  constructor
  · rintro ⟨h1, h2, h3⟩
    refine ⟨by linarith, by linarith, ?_⟩
    rcases h3 with h | h | h
    · exact Or.inl (by linarith)
    · exact Or.inr (Or.inl (by linarith))
    · exact Or.inr (Or.inr ⟨by linarith [h.1], h.2⟩)
  · rintro ⟨h1, h2, h3⟩
    refine ⟨by linarith, by linarith, ?_⟩
    rcases h3 with h | h | h
    · exact Or.inl (by linarith)
    · exact Or.inr (Or.inl (by linarith))
    · exact Or.inr (Or.inr ⟨by linarith [h.1], h.2⟩)

theorem OiD_conj (R M L : ℝ) (ω : ℂ) : ω ∈ OiD R (L * π) (M * π) ↔ conj ω ∈ OiC R M L := by
  simp only [OiD, OiC, mem_setOf_eq, Complex.conj_re, Complex.conj_im]
  constructor
  · rintro ⟨h1, h2, h3⟩
    refine ⟨by linarith, by linarith, ?_⟩
    rcases h3 with h | h | h
    · exact Or.inl (by linarith)
    · exact Or.inr (Or.inl (by linarith))
    · exact Or.inr (Or.inr ⟨by linarith [h.1], h.2⟩)
  · rintro ⟨h1, h2, h3⟩
    refine ⟨by linarith, by linarith, ?_⟩
    rcases h3 with h | h | h
    · exact Or.inl (by linarith)
    · exact Or.inr (Or.inl (by linarith))
    · exact Or.inr (Or.inr ⟨by linarith [h.1], h.2⟩)

theorem OcD_isClosed (R M L : ℝ) : IsClosed (OcD R M L) := by
  unfold OcD
  simp only [setOf_and, setOf_or]
  refine (isClosed_le continuous_const Complex.continuous_im).inter
    ((isClosed_le Complex.continuous_im continuous_const).inter
      ((isClosed_le Complex.continuous_im continuous_const).union
        ((isClosed_le (Complex.continuous_re.add Complex.continuous_im) continuous_const).union
          ((isClosed_le Complex.continuous_im continuous_const).inter
            (isClosed_le continuous_const Complex.continuous_re)))))

/-- The inverse of `ω` on Ω_c. -/
noncomputable def ZcR (M L R : ℝ) (ω : ℂ) : ℂ := if ω.re ≤ -R then Zst M L ω else Zlo M L ω

theorem Dset_mono (M L : ℝ) {Q Q' : Set ℝ} (h : Q ⊆ Q') : Dset M L Q ⊆ Dset M L Q' := by
  unfold Dset
  exact union_subset_union_right _ (image_mono (union_subset_union_right _ h))

theorem Zlo_eq_Zst (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {w : ℂ} (h1 : w ∈ Ylo M) (h2 : w ∈ Yst M L) :
    Zlo M L w = Zst M L w := by
  have hinj := omegaML_injOn_Dset M L hM hL (Ioc 0 1) (fun x hx => hx.1)
    (Fre_strictAntiOn_Ioc M L hM hL).injOn
  have e1 := (Zlo_package M L hM hL).2.1 w h1
  have e2 := (Zst_package M L hM hL).2.1 w h2
  have hmem2 : Zst M L w ∈ Dset M L (Ioc 0 1) := Dset_mono M L (empty_subset _) e2.2.2.2.2
  exact hinj e1.2.2.2.2 hmem2 (by rw [e1.2.1, e2.2.1])

theorem OcD_re_le (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) (hre : ω.re ≤ -R) :
    ω ∈ Yst M L := by
  obtain ⟨h1, h2, -⟩ := hω
  exact ⟨h1, h2, fun h => by linarith [h.2]⟩

theorem OcD_re_ge (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) (hre : -R ≤ ω.re) :
    ω ∈ Ylo M := by
  obtain ⟨h1, h2, h3⟩ := hω
  have hy : ω.im ≤ 0 := by
    rcases h3 with h | h | h
    · linarith
    · linarith
    · exact h.1
  refine ⟨h1, hy, fun h => ?_⟩
  rcases h3 with h' | h' | h'
  · rw [h] at h'; simp at h'; linarith
  · rw [h] at h'; simp at h'; linarith
  · rw [h] at h'; simp at h'; linarith [h'.2]

theorem ZcR_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    ContinuousOn (ZcR M L R) (OcD R M L) := by
  have hcl := OcD_isClosed R M L
  have hs : IsClosed (OcD R M L ∩ {ω : ℂ | ω.re ≤ -R}) := hcl.inter (isClosed_le Complex.continuous_re continuous_const)
  have ht : IsClosed (OcD R M L ∩ {ω : ℂ | -R ≤ ω.re}) := hcl.inter (isClosed_le continuous_const Complex.continuous_re)
  have hU : OcD R M L = (OcD R M L ∩ {ω : ℂ | ω.re ≤ -R}) ∪ (OcD R M L ∩ {ω : ℂ | -R ≤ ω.re}) := by
    ext ω
    simp only [mem_union, mem_inter_iff, mem_setOf_eq]
    constructor
    · intro h; rcases le_total ω.re (-R) with h' | h'
      · exact Or.inl ⟨h, h'⟩
      · exact Or.inr ⟨h, h'⟩
    · rintro (h | h) <;> exact h.1
  rw [hU]
  refine ContinuousOn.union_of_isClosed ?_ ?_ hs ht
  · refine ((Zst_package M L hM hL).1.mono (fun ω hω => OcD_re_le R M L hR hω.1 hω.2)).congr (fun ω hω => ?_)
    simp [ZcR, hω.2]
  · refine ((Zlo_package M L hM hL).1.mono (fun ω hω => OcD_re_ge R M L hR hω.1 hω.2)).congr (fun ω hω => ?_)
    by_cases h : ω.re ≤ -R
    · have hre : ω.re = -R := le_antisymm h hω.2
      simp only [ZcR, if_pos h]
      exact (Zlo_eq_Zst M L hM hL (OcD_re_ge R M L hR hω.1 hω.2) (OcD_re_le R M L hR hω.1 h)).symm
    · simp [ZcR, h]

theorem Zst_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Yst M L) : Zst M L ω - 1 ≠ 0 := by
  intro h
  have h1 : Zst M L ω = 1 := sub_eq_zero.1 h
  have h2 := ((Zst_package M L hM hL).2.1 ω hω).2.1
  rw [h1, omegaML_one M L hM hL] at h2
  exact hω.2.2 ⟨by rw [← h2]; simp, by rw [← h2]; simp⟩

theorem ZcR_ne_one (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcD R M L) :
    ZcR M L R ω - 1 ≠ 0 := by
  by_cases h : ω.re ≤ -R
  · simp only [ZcR, if_pos h]
    exact Zst_ne_one M L hM hL (OcD_re_le R M L hR hω h)
  · simp only [ZcR, if_neg h]
    exact Zlo_ne_one M L hM hL (OcD_re_ge R M L hR hω (not_le.1 h).le)

theorem approach_re (w : ℂ) (σ C : ℝ) (k : ℕ) : (approach w σ C k).re = w.re := by
  unfold approach
  simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
  ring

/-- Lemma 1 in the strip on a set `S` of the closed strip with `Re ω < 0`: `|a_i| ≤ 4/d` with `d = min(−Re ω, Nπ/2)`,
inside the open strip by `ai_bound_st`, on the two boundary lines by the approach from inside (the real part, hence `d`,
does not change along it). -/
theorem st_ai_bound_d (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R)
    (hRM : R < M * π) (hRL : R < L * π) (S : Set ℂ) (hSY : ∀ ω ∈ S, ω ∈ Yst M L)
    (hSre : ∀ ω ∈ S, ω.re < 0)
    (hbot : ∀ ω ∈ S, ω.im = -(M * π) → ∀ k, approach ω 1 R k ∈ S)
    (htop : ∀ ω ∈ S, ω.im = L * π → ∀ k, approach ω (-1) R k ∈ S) :
    ∀ ω ∈ S, ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) := by
  have hMπ : 0 < M * π := by positivity
  have hLπ : 0 < L * π := by positivity
  have hcont := ai_continuousOn M L hL (Zst M L) S
    (((Zst_package M L hM hL).1).mono (fun ω hω => hSY ω hω)) (fun ω hω => Zst_ne_one M L hM hL (hSY ω hω))
  have hint : ∀ ω ∈ S, -(M * π) < ω.im → ω.im < L * π →
      ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) := by
    intro ω hω h0 h1
    have hS : ω ∈ stripSet M L := ⟨⟨h0, h1⟩, fun h => (hSY ω hω).2.2 h⟩
    have hre := hSre ω hω
    have hdpos : 0 < min (-ω.re) ((M + L) * π / 2) := lt_min (by linarith) (by positivity)
    have hdω : min (-ω.re) ((M + L) * π / 2) ≤ ‖ω‖ := by
      have := Complex.abs_re_le_norm ω
      rw [abs_of_neg hre] at this
      exact (min_le_left _ _).trans this
    exact ai_bound_st M L hM hL hdpos hdω
      (by have := min_le_right (-ω.re) ((M + L) * π / 2); linarith) hre.le hS
  intro ω hω
  by_cases hp : -(M * π) < ω.im ∧ ω.im < L * π
  · exact hint ω hω hp.1 hp.2
  · have hb : ω.im = -(M * π) ∨ ω.im = L * π := by
      by_contra hcon
      push Not at hcon
      exact hp ⟨lt_of_le_of_ne (hSY ω hω).1 (Ne.symm hcon.1), lt_of_le_of_ne (hSY ω hω).2.1 hcon.2⟩
    rcases hb with hb | hb
    · have hk := hbot ω hω hb
      have hint' : ∀ k, -(M * π) < (approach ω 1 R k).im ∧ (approach ω 1 R k).im < L * π := by
        intro k
        have hi := approach_im ω 1 R k
        have h1' := approach_pos R hR k
        have h2' := approach_le R hR k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      have hr : ∀ k, (approach ω 1 R k).re = ω.re := fun k => approach_re ω 1 R k
      refine ⟨norm_le_of_approach S _ hcont.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).1; rwa [hr k] at this),
        norm_le_of_approach S _ hcont.2.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).2.1; rwa [hr k] at this),
        norm_le_of_approach S _ hcont.2.2 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).2.2; rwa [hr k] at this)⟩
    · have hk := htop ω hω hb
      have hint' : ∀ k, -(M * π) < (approach ω (-1) R k).im ∧ (approach ω (-1) R k).im < L * π := by
        intro k
        have hi := approach_im ω (-1) R k
        have h1' := approach_pos R hR k
        have h2' := approach_le R hR k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      have hr : ∀ k, (approach ω (-1) R k).re = ω.re := fun k => approach_re ω (-1) R k
      refine ⟨norm_le_of_approach S _ hcont.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).1; rwa [hr k] at this),
        norm_le_of_approach S _ hcont.2.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).2.1; rwa [hr k] at this),
        norm_le_of_approach S _ hcont.2.2 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => by have := (hint _ (hk k) (hint' k).1 (hint' k).2).2.2; rwa [hr k] at this)⟩

theorem st_ai_bound_cone (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OcD R M L, ω.re ≤ -R → ‖aOne M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aTwo M L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / min (-ω.re) ((M + L) * π / 2) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  intro ω hω h
  have hS := st_ai_bound_d M L R hM hL hR0 (by linarith) (by linarith)
    (OcD R M L ∩ {ω : ℂ | ω.re ≤ -R}) (fun ω hω => OcD_re_le R M L hR0 hω.1 hω.2)
    (fun ω hω => by linarith [hω.2])
    (fun ω hω hb k => by
      have hi := approach_im ω 1 R k
      have hr := approach_re ω 1 R k
      have h1' := approach_pos R hR0 k
      have h2' := approach_le R hR0 k
      refine ⟨⟨?_, ?_, Or.inl ?_⟩, ?_⟩
      · rw [hi]; linarith [hb]
      · rw [hi]; linarith [hb]
      · rw [hi]; linarith [hb]
      · show (approach ω 1 R k).re ≤ -R
        rw [hr]; exact hω.2)
    (fun ω hω ht k => by
      have hi := approach_im ω (-1) R k
      have hr := approach_re ω (-1) R k
      have h1' := approach_pos R hR0 k
      have h2' := approach_le R hR0 k
      obtain ⟨⟨a1, a2, a3⟩, a4⟩ := hω
      have hd2 : ω.re + ω.im ≤ -2 * R := by
        rcases a3 with h' | h' | h'
        · exfalso; linarith [ht]
        · exact h'
        · exfalso; linarith [h'.1, ht]
      refine ⟨⟨?_, ?_, Or.inr (Or.inl ?_)⟩, ?_⟩
      · rw [hi]; linarith
      · rw [hi]; linarith
      · rw [hr, hi]; linarith
      · show (approach ω (-1) R k).re ≤ -R
        rw [hr]; exact a4)
    ω ⟨hω, h⟩
  exact hS

theorem ZcR_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OcD R M L, ‖aOne M L (ZcR M L R ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (ZcR M L R ω)‖ ≤ 1 / 32 ∧
      ‖aThree L (ZcR M L R ω)‖ ≤ 1 / 32 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  intro ω hω
  by_cases h : ω.re ≤ -R
  · simp only [ZcR, if_pos h]
    have hS := st_ai_bound_cone M L R hM hL hR hRL hRM ω hω h
    have hmin : (128 : ℝ) ≤ min (-ω.re) ((M + L) * π / 2) := le_min (by linarith) (by nlinarith)
    have h4 : 4 / min (-ω.re) ((M + L) * π / 2) ≤ 1 / 32 := by
      rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
    exact ⟨hS.1.trans h4, hS.2.1.trans h4, hS.2.2.trans h4⟩
  · simp only [ZcR, if_neg h]
    have hWlo : ω ∈ Wlo R M := by
      obtain ⟨h1, h2, h3⟩ := hω
      push Not at h
      rcases h3 with h' | h' | h'
      · exact Or.inl ⟨h1, h'⟩
      · exact Or.inl ⟨h1, by linarith⟩
      · by_cases hy : ω.im < -R
        · exact Or.inl ⟨h1, hy.le⟩
        · exact Or.inr ⟨by linarith, h'.1, h'.2⟩
    exact Wlo_ai_bound M L R hM hL hR hRL hRM ω hWlo

theorem OiC_isOpen (R M L : ℝ) : IsOpen (OiC R M L) := by
  unfold OiC
  simp only [setOf_and, setOf_or]
  refine (isOpen_lt continuous_const Complex.continuous_im).inter
    ((isOpen_lt Complex.continuous_im continuous_const).inter
      ((isOpen_lt Complex.continuous_im continuous_const).union
        ((isOpen_lt (Complex.continuous_re.add Complex.continuous_im) continuous_const).union
          ((isOpen_lt Complex.continuous_im continuous_const).inter
            (isOpen_lt continuous_const Complex.continuous_re)))))

theorem OiC_subset (R M L : ℝ) : OiC R M L ⊆ OcD R M L := by
  rintro ω ⟨h1, h2, h3 | h3 | h3⟩
  · exact ⟨h1.le, h2.le, Or.inl h3.le⟩
  · exact ⟨h1.le, h2.le, Or.inr (Or.inl h3.le)⟩
  · exact ⟨h1.le, h2.le, Or.inr (Or.inr ⟨h3.1.le, h3.2.le⟩)⟩

theorem OiC_strip (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) : ω ∈ stripSet M L := by
  obtain ⟨h1, h2, h3⟩ := hω
  refine ⟨⟨h1, h2⟩, fun h => ?_⟩
  rcases h3 with h' | h' | h'
  · linarith [h.1]
  · linarith [h.1, h.2]
  · linarith [h.1, h'.1]

theorem OiC_Yst (R M L : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) : ω ∈ Yst M L :=
  ⟨(OiC_strip R M L hR hω).1.1.le, (OiC_strip R M L hR hω).1.2.le, (OiC_strip R M L hR hω).2⟩

/-- The coefficients of the equation for the Ω₁-shaped problem. -/
noncomputable def aC1 (M L R : ℝ) (ω : ℂ) : ℂ := conj (aOne M L (ZcR M L R (conj ω)))
noncomputable def aC2 (M L R : ℝ) (ω : ℂ) : ℂ := conj (aTwo M L (ZcR M L R (conj ω)))
noncomputable def aC3 (M L R : ℝ) (ω : ℂ) : ℂ := conj (aThree L (ZcR M L R (conj ω)))

theorem aC_continuousOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    ContinuousOn (aC1 M L R) (OmD R (L * π) (M * π)) ∧ ContinuousOn (aC2 M L R) (OmD R (L * π) (M * π)) ∧
      ContinuousOn (aC3 M L R) (OmD R (L * π) (M * π)) := by
  have hc := ai_continuousOn M L hL (ZcR M L R) (OcD R M L) (ZcR_continuousOn M L R hM hL hR)
    (fun ω hω => ZcR_ne_one M L R hM hL hR hω)
  have hmaps : MapsTo conj (OmD R (L * π) (M * π)) (OcD R M L) := fun ω hω => (OmD_conj R M L ω).1 hω
  have hcj : ContinuousOn conj (OmD R (L * π) (M * π)) := Complex.continuous_conj.continuousOn
  exact ⟨Complex.continuous_conj.comp_continuousOn (hc.1.comp hcj hmaps),
    Complex.continuous_conj.comp_continuousOn (hc.2.1.comp hcj hmaps),
    Complex.continuous_conj.comp_continuousOn (hc.2.2.comp hcj hmaps)⟩

theorem aC_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ OmD R (L * π) (M * π), ‖aC1 M L R ω‖ ≤ 1 / 32 ∧ ‖aC2 M L R ω‖ ≤ 1 / 32 ∧ ‖aC3 M L R ω‖ ≤ 1 / 32 := by
  intro ω hω
  obtain ⟨a, b, c⟩ := ZcR_ai_bound M L R hM hL hR hRL hRM (conj ω) ((OmD_conj R M L ω).1 hω)
  exact ⟨by simpa [aC1] using a, by simpa [aC2] using b, by simpa [aC3] using c⟩

theorem ZcR_eq_Zst (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OiC R M L) :
    ZcR M L R ω = Zst M L ω := by
  by_cases h : ω.re ≤ -R
  · simp [ZcR, h]
  · simp only [ZcR, if_neg h]
    exact Zlo_eq_Zst M L hM hL (OcD_re_ge R M L hR (OiC_subset R M L hω) (not_le.1 h).le)
      (OiC_Yst R M L hR hω)

theorem aC_differentiableOn (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) :
    DifferentiableOn ℂ (aC1 M L R) (OiD R (L * π) (M * π)) ∧
      DifferentiableOn ℂ (aC2 M L R) (OiD R (L * π) (M * π)) ∧
      DifferentiableOn ℂ (aC3 M L R) (OiD R (L * π) (M * π)) := by
  have hZ : DifferentiableOn ℂ (Zst M L) (OiC R M L) :=
    ((Zst_package M L hM hL).2.2).mono (fun ω hω => ⟨OiC_strip R M L hR hω, OiC_Yst R M L hR hω⟩)
  have hne : ∀ ω ∈ OiC R M L, Zst M L ω - 1 ≠ 0 := fun ω hω =>
    Zst_ne_one M L hM hL (OiC_Yst R M L hR hω)
  have hd := ai_differentiableOn M L hL (Zst M L) (OiC R M L) hZ hne
  have hopen := OiC_isOpen R M L
  have key : ∀ {F : ℂ → ℂ}, DifferentiableOn ℂ F (OiC R M L) →
      DifferentiableOn ℂ (fun ω => conj (F (conj ω))) (OiD R (L * π) (M * π)) := by
    intro F hF ω hω
    have hcω : conj ω ∈ OiC R M L := (OiD_conj R M L ω).1 hω
    have hat : DifferentiableAt ℂ F (conj ω) := hF.differentiableAt (hopen.mem_nhds hcω)
    have h2 := hat.conj_conj
    rw [Complex.conj_conj] at h2
    exact h2.differentiableWithinAt
  have e : ∀ {G : ℂ → ℂ}, (∀ ω ∈ OiC R M L, G (ZcR M L R ω) = G (Zst M L ω)) →
      ∀ ω ∈ OiD R (L * π) (M * π), (conj (G (ZcR M L R (conj ω)))) = conj (G (Zst M L (conj ω))) := by
    intro G hG ω hω
    rw [hG _ ((OiD_conj R M L ω).1 hω)]
  refine ⟨(key hd.1).congr (fun ω hω => ?_), (key hd.2.1).congr (fun ω hω => ?_),
    (key hd.2.2).congr (fun ω hω => ?_)⟩
  · simp only [aC1, ZcR_eq_Zst M L R hM hL hR ((OiD_conj R M L ω).1 hω)]
  · simp only [aC2, ZcR_eq_Zst M L R hM hL hR ((OiD_conj R M L ω).1 hω)]
  · simp only [aC3, ZcR_eq_Zst M L R hM hL hR ((OiD_conj R M L ω).1 hω)]

theorem aC_real (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ OmD R (L * π) (M * π))
    (him : ω.im = M * π) :
    (aC1 M L R ω).im = 0 ∧ (aC2 M L R ω).im = 0 ∧ (aC3 M L R ω).im = 0 := by
  have hc : conj ω ∈ OcD R M L := (OmD_conj R M L ω).1 hω
  have hci : (conj ω).im = -(M * π) := by simp [him]
  have hreal : (ZcR M L R (conj ω)).im = 0 := by
    by_cases h : (conj ω).re ≤ -R
    · simp only [ZcR, if_pos h]
      obtain ⟨x, -, -, hx⟩ := (boundary_values M L hM hL).2.1 (conj ω) (OcD_re_le R M L hR hc h) hci
      rw [hx]; simp
    · simp only [ZcR, if_neg h]
      have hY := OcD_re_ge R M L hR hc (not_le.1 h).le
      refine ((Zlo_package M L hM hL).2.1 _ hY).2.2.2.1 ?_
      intro hS
      have := hS.1.1
      rw [hci] at this
      exact lt_irrefl _ this
  obtain ⟨r1, r2, r3⟩ := ai_real M L hreal
  refine ⟨?_, ?_, ?_⟩
  · simp [aC1, r1]
  · simp [aC2, r2]
  · simp [aC3, r3]

/-- The fixed point of the operator on the Ω₁-shaped set `OmD R (Lπ) (Mπ)` for the coefficients `aC_i`. -/
theorem cone_solution_data (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ (hW : DiagInv R (OmD R (L * π) (M * π))) (e : OmD R (L * π) (M * π) →ᵇ ℂ), ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = TopD R (OmD R (L * π) (M * π)) hW (aC1 M L R) (aC2 M L R) (aC3 M L R) e ω) ∧
      (∀ e' : OmD R (L * π) (M * π) →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = TopD R (OmD R (L * π) (M * π)) hW (aC1 M L R) (aC2 M L R) (aC3 M L R) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (OmD R (L * π) (M * π)) e) (OiD R (L * π) (M * π)) ∧
      (∀ ω ∈ OiD R (L * π) (M * π), HasDerivAt (extW (OmD R (L * π) (M * π)) e)
        (extW (OmD R (L * π) (M * π)) e ω + bfun (aC1 M L R ω) (aC2 M L R ω) (aC3 M L R ω)
          (extW (OmD R (L * π) (M * π)) e ω)) ω) ∧
      (∀ ω : OmD R (L * π) (M * π), ω.1.im = M * π → (e ω).im = 0) := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hW : DiagInv R (OmD R (L * π) (M * π)) := diagInv_OmD R (L * π) (M * π) hR0 (by linarith) (by positivity)
  obtain ⟨hc1, hc2, hc3⟩ := aC_continuousOn M L R hM hL hR0
  obtain ⟨hd1, hd2, hd3⟩ := aC_differentiableOn M L R hM hL hR0
  have hb : ∀ ω ∈ OmD R (L * π) (M * π), ‖aC1 M L R ω‖ ≤ 1 / 32 ∧ ‖aC2 M L R ω‖ ≤ 1 / 32 ∧
      ‖aC3 M L R ω‖ ≤ 1 / 32 := aC_bound M L R hM hL hR hRL hRM
  obtain ⟨e, hn, hf, hu, hdiff, hode⟩ := diag_main R (L * π) (M * π) hR0 (by linarith) (by positivity) hW
    (aC1 M L R) (aC2 M L R) (aC3 M L R) hc1 hc2 hc3 hd1 hd2 hd3 (fun ω hω => (hb ω hω).1)
    (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2)
  refine ⟨hW, e, hn, hf, hu, hdiff, hode, ?_⟩
  exact diag_real R (OmD R (L * π) (M * π)) hW (aC1 M L R) (aC2 M L R) (aC3 M L R) hc1 hc2 hc3
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) (M * π)
    (fun ω hω him => by
      unfold tauR
      refine max_eq_left ((min_le_left _ _).trans ?_)
      rw [him]; linarith)
    (fun ω hω him => (aC_real M L R hM hL hR0 hω him).1)
    (fun ω hω him => (aC_real M L R hM hL hR0 hω him).2.1)
    (fun ω hω him => (aC_real M L R hM hL hR0 hω him).2.2) e hn hf

end DSS.Strip
