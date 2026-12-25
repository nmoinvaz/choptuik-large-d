import DSS.NKCertificate
import Mathlib.Analysis.Complex.Basic

/-!
Review of #1329: the hypotheses of `DSS.NKCertificate.certificate` and `certificate_inf` can be met, so the theorems
are not vacuous. Run from `lean/`:

    lake env lean review/NonVacuous_leannk.lean

On `E = ℂ` over `𝕜 = ℂ`, `F e x = x`, with center `0`, inverse `1` and derivative `1`: `‖X F(x₀)‖ = 0`, `‖1 − X F′‖ = 0`
and `X (F′(x) − F′(x₀)) = 0`, so each enclosure holds with any nonnegative `R, Z, C` (the stored ones are, by the kernel),
the centers and inverses are constant (continuous), and the stored distances bound `dist 0 0 = 0`. The theorem is then
applied to this family. This shows that the hypotheses are consistent as stated, not that they hold for the
certificate's own `F` (that is the part that stays a hypothesis).
-/

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate

namespace DSS.NKCertificate.Review

/-- Any nonnegative `R, Z, C` enclose the identity map with center `0`. -/
theorem box_encl_id (P : Set ℝ) (n : Nums) (hR : 0 ≤ (n.R : ℝ)) (hZ : 0 ≤ (n.Z : ℝ)) (hC : 0 ≤ (n.C : ℝ)) :
    (⟨fun _ => 0, fun _ => ContinuousLinearMap.id ℂ ℂ, fun _ _ => ContinuousLinearMap.id ℂ ℂ⟩ : BoxData ℂ ℂ).Encl
      (fun _ x => x) P n := by
  intro e _
  refine ⟨?_, fun x _ => (hasFDerivAt_id x).hasFDerivWithinAt, ?_, ?_, fun x _ => ?_⟩
  · unfold IdPlusFinRank
    simp only
    infer_instance
  · simpa using hR
  · simpa using hZ
  · simpa using mul_nonneg hC (norm_nonneg x)

theorem nonneg_stored : (0 : ℚ) ≤ inf.R ∧ 0 ≤ inf.Z ∧ 0 ≤ inf.C ∧
    (0 : ℚ) ≤ box1.R ∧ 0 ≤ box1.Z ∧ 0 ≤ box1.C ∧ (0 : ℚ) ≤ box2.R ∧ 0 ≤ box2.Z ∧ 0 ≤ box2.C ∧
    (0 : ℚ) ≤ box3.R ∧ 0 ≤ box3.Z ∧ 0 ≤ box3.C ∧ (0 : ℚ) ≤ box4.R ∧ 0 ≤ box4.Z ∧ 0 ≤ box4.C ∧
    0 ≤ delta12 ∧ 0 ≤ delta23 ∧ 0 ≤ delta34 := by decide +kernel

/-- The identity family. -/
noncomputable def idData : BoxData ℂ ℂ := ⟨fun _ => 0, fun _ => ContinuousLinearMap.id ℂ ℂ, fun _ _ => ContinuousLinearMap.id ℂ ℂ⟩

/-- The hypotheses of `certificate` are met by the identity family, so its conclusion holds for it. -/
theorem certificate_nonvacuous :
    ∃ z : ℝ → ℂ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧ z 0 = 0 := by
  obtain ⟨-, -, -, a1, a2, a3, b1, b2, b3, c1, c2, c3, d1, d2, d3, j1, j2, j3⟩ := nonneg_stored
  have cast : ∀ q : ℚ, 0 ≤ q → (0 : ℝ) ≤ q := fun q h => Rat.cast_nonneg.2 h
  obtain ⟨z, hzc, hzp, -, -, -, -, h0, -⟩ := certificate (𝕜 := ℂ) (fun _ x => x) idData idData idData idData
    (box_encl_id _ box1 (cast _ a1) (cast _ a2) (cast _ a3)) (box_encl_id _ box2 (cast _ b1) (cast _ b2) (cast _ b3))
    (box_encl_id _ box3 (cast _ c1) (cast _ c2) (cast _ c3)) (box_encl_id _ box4 (cast _ d1) (cast _ d2) (cast _ d3))
    ⟨continuousOn_const, continuousOn_const⟩ ⟨continuousOn_const, continuousOn_const⟩
    ⟨continuousOn_const, continuousOn_const⟩ ⟨continuousOn_const, continuousOn_const⟩
    (fun _ => continuousOn_const)
    (by simpa [idData] using cast _ j1) (by simpa [idData] using cast _ j2) (by simpa [idData] using cast _ j3)
  exact ⟨z, hzc, hzp, by simpa using h0⟩

/-- `certificate_inf` for the same family at D = ∞. -/
theorem certificate_inf_nonvacuous : ∃ x : ℂ, x ∈ closedBall (0 : ℂ) (inf.r : ℝ) ∧ x = 0 := by
  obtain ⟨a1, a2, a3, -⟩ := nonneg_stored
  have cast : ∀ q : ℚ, 0 ≤ q → (0 : ℝ) ≤ q := fun q h => Rat.cast_nonneg.2 h
  obtain ⟨x, ⟨hx, hx0⟩, -⟩ := certificate_inf (𝕜 := ℂ) (F := fun x : ℂ => x)
    (F' := fun _ => ContinuousLinearMap.id ℂ ℂ) (X := ContinuousLinearMap.id ℂ ℂ) (x₀ := 0)
    (box_encl_id (Set.univ) inf (cast _ a1) (cast _ a2) (cast _ a3) 0 (mem_univ _))
  exact ⟨x, hx, hx0⟩

end DSS.NKCertificate.Review
