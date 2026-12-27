import DSS.NKFiveFinal
import DSS.NKCenterData
import DSS.NKStored
import DSS.NKBoxNumbers5

/-!
#1329 (leanbox5, proof/FORMAL.md rows 106 to 108): for every theorem of `DSS/NKFiveChain.lean`, `DSS/NKFiveNums.lean`, `DSS/NKFiveCert.lean`, `DSS/NKFiveFinal.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem; for the box 5 theorems of the generated files
`NKStored.lean`, `NKCenterData.lean` and `NKBoxNumbers5.lean`, a false statement. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbox5.lean     -- exit 1, with 31 errors

Made by `review/make_mustfail_leanbox5.py` from the sources.
-/

-- NKFiveChain
namespace DSS.NKFive
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
theorem wrong_chain_mono {n : ℕ} {a : ℕ → ℝ} (ha : ∀ i < n, a i ≤ a (i + 1)) : ¬ (∀ i j, i ≤ j → j ≤ n → a i ≤ a j) := by
  intro i j hij
  induction j, hij using Nat.le_induction with
  | base => intro _; exact le_rfl
  | succ j hij ih => intro hj; exact (ih (by omega)).trans (ha j (by omega))
theorem wrong_exists_box {n : ℕ} {a : ℕ → ℝ} (ha : ∀ i < n, a i ≤ a (i + 1)) (hn : 0 < n) : ¬ (∀ e ∈ Icc (a 0) (a n), ∃ i < n, e ∈ Icc (a i) (a (i + 1))) := by
  revert ha
  induction n, hn using Nat.le_induction with
  | base => intro _ e he; exact ⟨0, by omega, he⟩
  | succ n hn ih =>
    intro ha e he
    rcases le_or_gt e (a n) with h | h
    · obtain ⟨i, hi, hie⟩ := ih (fun i hi => ha i (by omega)) e ⟨he.1, h⟩
      exact ⟨i, by omega, hie⟩
    · exact ⟨n, by omega, h.le, he.2⟩
theorem wrong_chain_branch (F : ℝ → E → E) (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (d : ℕ → BoxData 𝕜 E) (δ : ℕ → ℚ)
    (ha : ∀ i < n, a i ≤ a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hE : ∀ i < n, (d i).Encl F (Icc (a i) (a (i + 1))) (nums i))
    (hC : ∀ i < n, (d i).Cont (Icc (a i) (a (i + 1))))
    (hF : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), ∀ x, UniqueZero (F e) ((d i).x₀ e) (nums i).r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (a i) (a (i + 1))) e)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (hD : ∀ i, i + 1 < n → dist ((d i).x₀ (a (i + 1))) ((d (i + 1)).x₀ (a (i + 1))) ≤ δ i) (hn : 0 < n) : ¬ (∃ z : ℝ → E, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      (∀ i < n, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r z) ∧
      ∀ e ∈ Icc (a 0) (a n), F e (z e) = 0) := by
  have hmono := chain_mono ha
  have hbox : ∀ i < n, ∃ w : ℝ → E, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r w ∧
      ContinuousOn w (Icc (a i) (a (i + 1))) := fun i hi =>
    box_branch' (hE i hi) ((Nums.check_iff _).1 (hchk i hi)) (hC i hi).1 (hC i hi).2 (hF i hi)
  have key : ∀ k, k + 1 ≤ n → ∃ z : ℝ → E, ContinuousOn z (Icc (a 0) (a (k + 1))) ∧
      ∀ i < k + 1, IsBranch F (Icc (a i) (a (i + 1))) (d i).x₀ (nums i).r z := by
    intro k
    induction k with
    | zero =>
      intro hk
      obtain ⟨w, hw, hwc⟩ := hbox 0 (by omega)
      refine ⟨w, hwc, fun i hi => ?_⟩
      obtain rfl : i = 0 := by omega
      exact hw
    | succ k ih =>
      intro hk
      obtain ⟨z, hzc, hz⟩ := ih (by omega)
      obtain ⟨w, hw, hwc⟩ := hbox (k + 1) (by omega)
      have hk1 : a (k + 1) ≤ a (k + 1 + 1) := ha (k + 1) (by omega)
      have hk0 : a 0 ≤ a (k + 1) := hmono 0 (k + 1) (by omega) (by omega)
      have hagree : z (a (k + 1)) = w (a (k + 1)) :=
        (hz k (by omega) (a (k + 1)) ⟨ha k (by omega), le_rfl⟩).eq_of_subset_or (hw (a (k + 1)) ⟨le_rfl, hk1⟩)
          (joined_nested (hJ k (by omega)) (hD k (by omega)))
      obtain ⟨y, hyc, hya, hyb⟩ := paste_Icc hk0 hk1 hzc hwc hagree
      refine ⟨y, hyc, fun i hi => ?_⟩
      rcases Nat.lt_succ_iff_lt_or_eq.1 hi with h | rfl
      · intro e he
        have hmem : e ∈ Icc (a 0) (a (k + 1)) :=
          ⟨(hmono 0 i (by omega) (by omega)).trans he.1, he.2.trans (hmono (i + 1) (k + 1) (by omega) (by omega))⟩
        rw [hya e hmem]; exact hz i h e he
      · intro e he
        rw [hyb e he]; exact hw e he
  obtain ⟨z, hzc, hz⟩ := key (n - 1) (by omega)
  have hn1 : n - 1 + 1 = n := by omega
  rw [hn1] at hzc hz
  refine ⟨z, hzc, isPreconnected_Icc.image z hzc, fun i hi => hz i hi, fun e he => ?_⟩
  obtain ⟨i, hi, hie⟩ := exists_box ha hn e he
  exact (hz i hi e hie).2.1
end DSS.NKFive

-- NKFiveNums
namespace DSS.NKFiveNums
open Set DSS.NKNumbers DSS.NKStored
theorem wrong_cover5 {D : ℝ} (hD : 175 ≤ D) : ¬ (1 / (D - 2) ∈ Icc (0 : ℝ) (1 / 173)) :=
  ⟨one_div_nonneg.2 (by linarith), one_div_le_one_div_of_le (by norm_num) (by linarith)⟩
theorem wrong_control_join45_radius_not : ¬ (¬ Joined box4.r ({ box5 with r := box4.r } : Nums).r delta45) := by
  decide +kernel
theorem wrong_control_join45_delta_not : ¬ (¬ Joined box4.r box5.r (1 / 1000000000000 : ℚ)) := by decide +kernel
theorem wrong_control_end174_not : ¬ (¬ (∀ D : ℝ, 175 ≤ D → 1 / (D - 2) ∈ Icc (0 : ℝ) (1 / 174))) := by
  intro h
  have := (h 175 le_rfl).2
  norm_num at this
end DSS.NKFiveNums

-- NKFiveCert
set_option linter.unusedSectionVars false
namespace DSS.NKFive
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_certificate_real_smooth_chain (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (δ : ℕ → ℚ)
    (x : ℕ → ℝ → EOdd ρ) (X : ℕ → ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (ha : ∀ i < n, a i ≤ a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (h : ∀ i < n, BoxHypN (Icc (a i) (a (i + 1))) (x i) (X i) ((nums i).R : ℝ) (nums i).Z (nums i).C (nums i).r)
    (c : ∀ i < n, ContinuousOn (x i) (Icc (a i) (a (i + 1))) ∧ ContinuousOn (X i) (Icc (a i) (a (i + 1))))
    (j : ∀ i, i + 1 < n → dist (x i (a (i + 1))) (x (i + 1) (a (i + 1))) ≤ δ i)
    (r : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), reflOdd (x i e) = x i e)
    (g : ∀ i < n, ∀ e ∈ Icc (a i) (a (i + 1)), ((nums i).r : ℝ) < |(thetaX ρ (x i e : XP ρ)).2.re|)
    (hn : 0 < n) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      UniqueZero (Fodd ρ (a 0) (parityPres (a 0))) (x 0 (a 0)) ((nums 0).r : ℝ) (z (a 0)) ∧
      ∀ e ∈ Icc (a 0) (a n), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  have hbh : ∀ i < n, BoxHyp (fun e => parityPres e) (Icc (a i) (a (i + 1))) (x i) (X i) ((nums i).R : ℝ) (nums i).Z
      (nums i).C (nums i).r := fun i hi => (h i hi).toBoxHyp (g i hi)
  obtain ⟨z, hzc, hpc, hz, -⟩ := chain_branch (𝕜 := ℂ) (E := EOdd ρ) (fun e => Fodd ρ e (parityPres e)) n a nums
    (fun i => ⟨x i, X i, dFodd (fun e => parityPres e)⟩) δ ha hchk (fun i hi => (hbh i hi).boxEncl)
    (fun i hi => c i hi) (fun i hi => (hbh i hi).local_cont) hJ j hn
  refine ⟨z, hzc, hpc, (hz 0 hn) (a 0) ⟨le_rfl, ha 0 hn⟩, fun e he => ?_⟩
  obtain ⟨i, hi, hie⟩ := exists_box ha hn e he
  exact boxHypN_smooth (h i hi) (hz i hi) (r i hi) (g i hi) e hie
theorem wrong_certificate_poly_numbers_smooth_chain (n : ℕ) (a : ℕ → ℝ) (nums : ℕ → Nums) (δ gap : ℕ → ℚ) (ωs : ℕ → List ℚ)
    (cx : ℕ → ℕ → EOdd ρ) (K : ℕ → ℕ) (cX : ℕ → ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (ha : ∀ i < n, a i < a (i + 1))
    (hchk : ∀ i < n, (nums i).check)
    (hJ : ∀ i, i + 1 < n → Joined (nums i).r (nums (i + 1)).r (δ i))
    (hr1 : ∀ i < n, (nums i).r < 1)
    (hfloor : ∀ i < n, 1 ≤ floor (ωs i))
    (hgap : ∀ i, i + 1 < n → -gap i ≤ atRight (ωs i) - atLeft (ωs (i + 1)) ∧
      atRight (ωs i) - atLeft (ωs (i + 1)) ≤ gap i)
    (hω : ∀ i < n, ∀ k < (ωs i).length, omegaR (cx i k) = (((ωs i).getD k 0 : ℚ) : ℂ))
    (hre : ∀ i < n, ∀ k, reflOdd (cx i k) = cx i k)
    (h : ∀ i < n, BoxHypN (Icc (a i) (a (i + 1))) (chebPoly (ωs i).length (cx i) (a i) (a (i + 1)))
      (chebPoly (K i) (cX i) (a i) (a (i + 1))) ((nums i).R : ℝ) (nums i).Z (nums i).C (nums i).r)
    (yGap : ∀ i, i + 1 < n →
      ‖(thetaX ρ ((chebPoly (ωs i).length (cx i) (a i) (a (i + 1)) (a (i + 1)) : EOdd ρ) : XP ρ)).1 -
        (thetaX ρ ((chebPoly (ωs (i + 1)).length (cx (i + 1)) (a (i + 1)) (a (i + 1 + 1)) (a (i + 1)) : EOdd ρ) : XP ρ)).1‖ ≤
        ((δ i - gap i : ℚ) : ℝ))
    (hn : 0 < n) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (a 0) (a n)) ∧ IsPreconnected (z '' Icc (a 0) (a n)) ∧
      UniqueZero (Fodd ρ (a 0) (parityPres (a 0))) (chebPoly (ωs 0).length (cx 0) (a 0) (a 1) (a 0)) ((nums 0).r : ℝ)
        (z (a 0)) ∧
      ∀ e ∈ Icc (a 0) (a n), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  refine certificate_real_smooth_chain n a nums δ (fun i => chebPoly (ωs i).length (cx i) (a i) (a (i + 1)))
    (fun i => chebPoly (K i) (cX i) (a i) (a (i + 1))) (fun i hi => (ha i hi).le) hchk hJ h
    (fun i _ => ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩) ?_
    (fun i hi e _ => reflOdd_chebPoly _ _ (hre i hi) _ _ _)
    (fun i hi => gap_of_floor (ωs i) (cx i) (hω i hi) (ha i hi) (hr1 i hi) (hfloor i hi)) hn
  intro i hi
  have := join_le _ _ (yGap i hi) (omega_join (ωs i) (ωs (i + 1)) (cx i) (cx (i + 1)) (hω i (by omega))
    (hω (i + 1) hi) (ha i (by omega)) (ha (i + 1) hi) (hgap i hi))
  have e : (((δ i - gap i : ℚ) : ℝ) + ((gap i : ℚ) : ℝ)) = (δ i : ℝ) := by push_cast; ring
  rwa [e] at this
end DSS.NKFive

-- NKFiveFinal
set_option linter.unusedSectionVars false
namespace DSS.NKFive
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_box_r_lt_one5 : ¬ (box1.r < 1 ∧ box2.r < 1 ∧ box3.r < 1 ∧ box4.r < 1 ∧ box5.r < 1) := by decide +kernel
theorem wrong_certificate5_poly_numbers_smooth
    (cx₁ cx₂ cx₃ cx₄ cx₅ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ K₅ : ℕ) (cX₁ cX₂ cX₃ cX₄ cX₅ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hω₅ : ∀ k < omega5.length, omegaR (cx₅ k) = ((omega5.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (hr₅ : ∀ k, reflOdd (cx₅ k) = cx₅ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (h₅ : BoxHypN (Icc (1 / 198) (1 / 173)) (chebPoly omega5.length cx₅ (1 / 198) (1 / 173))
      (chebPoly K₅ cX₅ (1 / 198) (1 / 173)) (box5.R : ℝ) box5.Z box5.C box5.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34)
    (yGap45 : ‖(thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (1 / 198) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega5.length cx₅ (1 / 198) (1 / 173) (1 / 198) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget45) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 173)) ∧ IsPreconnected (z '' Icc 0 (1 / 173)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 173), RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  obtain ⟨hb1, hb2, hb3, hb4, hb5⟩ := box_r_lt_one5
  exact certificate_poly_numbers_smooth_chain 5
    (fun i => ([0, 1 / 2000, 13 / 10000, 21 / 6250, 1 / 198, 1 / 173] : List ℝ).getD i 0)
    (fun i => [box1, box2, box3, box4, box5].getD i box1)
    (fun i => [delta12, delta23, delta34, delta45].getD i 0) (fun i => [gap12, gap23, gap34, gap45].getD i 0)
    (fun i => [omega1, omega2, omega3, omega4, omega5].getD i [])
    (fun i => [cx₁, cx₂, cx₃, cx₄, cx₅].getD i cx₁) (fun i => [K₁, K₂, K₃, K₄, K₅].getD i 0)
    (fun i => [cX₁, cX₂, cX₃, cX₄, cX₅].getD i cX₁)
    (fun i hi => by interval_cases i <;> norm_num)
    (fun i hi => by interval_cases i; exacts [box1_check, box2_check, box3_check, box4_check, box5_check])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [delta12_joined, delta23_joined, delta34_joined, delta45_joined])
    (fun i hi => by interval_cases i; exacts [hb1, hb2, hb3, hb4, hb5])
    (fun i hi => by interval_cases i; exacts [floor1, floor2, floor3, floor4, floor5])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [omega_gap12, omega_gap23, omega_gap34, omega_gap45])
    (fun i hi => by interval_cases i; exacts [hω₁, hω₂, hω₃, hω₄, hω₅])
    (fun i hi => by interval_cases i; exacts [hr₁, hr₂, hr₃, hr₄, hr₅])
    (fun i hi => by interval_cases i; exacts [h₁, h₂, h₃, h₄, h₅])
    (fun i hi => by
      have : i < 4 := by omega
      interval_cases i; exacts [yGap12, yGap23, yGap34, yGap45])
    (by norm_num)
theorem wrong_certificate5_poly_numbers_smooth_D
    (cx₁ cx₂ cx₃ cx₄ cx₅ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ K₅ : ℕ) (cX₁ cX₂ cX₃ cX₄ cX₅ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hω₅ : ∀ k < omega5.length, omegaR (cx₅ k) = ((omega5.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (hr₅ : ∀ k, reflOdd (cx₅ k) = cx₅ k)
    (h₁ : BoxHypN (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHypN (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHypN (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHypN (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (h₅ : BoxHypN (Icc (1 / 198) (1 / 173)) (chebPoly omega5.length cx₅ (1 / 198) (1 / 173))
      (chebPoly K₅ cX₅ (1 / 198) (1 / 173)) (box5.R : ℝ) box5.Z box5.C box5.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34)
    (yGap45 : ‖(thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (1 / 198) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega5.length cx₅ (1 / 198) (1 / 173) (1 / 198) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget45) : ¬ (∃ z : ℝ → EOdd ρ,
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      (RealSolution ρ 0 (z 0) ∧ SmoothSol ρ 0 (z 0)) ∧
      ∀ D : ℝ, 175 ≤ D → RealSolution ρ (1 / (D - 2)) (z (1 / (D - 2))) ∧ SmoothSol ρ (1 / (D - 2)) (z (1 / (D - 2)))) := by
  obtain ⟨z, -, -, hz0, hz⟩ := certificate5_poly_numbers_smooth cx₁ cx₂ cx₃ cx₄ cx₅ K₁ K₂ K₃ K₄ K₅ cX₁ cX₂ cX₃ cX₄ cX₅
    hω₁ hω₂ hω₃ hω₄ hω₅ hr₁ hr₂ hr₃ hr₄ hr₅ h₁ h₂ h₃ h₄ h₅ yGap12 yGap23 yGap34 yGap45
  exact ⟨z, hz0, hz 0 ⟨le_rfl, by norm_num⟩, fun D hD => hz _ (DSS.NKFiveNums.cover5 hD)⟩
end DSS.NKFive

-- DSS.NKStored (box 5)
namespace DSS.NKStored
open DSS.NKNumbers
theorem wrong_box5_check : ({ box5 with Z := 9965 / 10000 } : Nums).check := by decide +kernel
theorem wrong_delta45_joined : Joined box4.r box5.r (1 / 1000000000000 : ℚ) := by decide +kernel
theorem wrong_control_box5_center_not : control_box5_center.check := by decide +kernel
theorem wrong_control_box5_inverse0_not : control_box5_inverse0.check := by decide +kernel
theorem wrong_control_box5_Z_edge_not : control_box5_Z_edge.check := by decide +kernel
theorem wrong_control_box5_R_big_not : control_box5_R_big.check := by decide +kernel
theorem wrong_control_box5_r_big_not : control_box5_r_big.check := by decide +kernel
end DSS.NKStored

-- DSS.NKCenterData (box 5)
namespace DSS.NKCenterData
theorem wrong_floor5 : ¬ (1 ≤ floor omega5) := by decide +kernel
theorem wrong_omega_gap45 : ¬ (-gap45 ≤ atRight omega4 - atLeft omega5 ∧ atRight omega4 - atLeft omega5 ≤ gap45) := by decide +kernel
theorem wrong_control_gap45_not : ¬ (¬ (-(gap45 / 10) ≤ atRight omega4 - atLeft omega5 ∧ atRight omega4 - atLeft omega5 ≤ gap45 / 10)) := by decide +kernel
theorem wrong_yBudget45_pos : ¬ (0 < yBudget45) := by decide +kernel
end DSS.NKCenterData

-- DSS.NKBoxNumbers5 (box 5)
namespace DSS.NKBoxNumbers5
open DSS.NKStored
theorem wrong_b5_Zm_lt : ¬ (b5_Zm < box5.Z) := by decide +kernel
theorem wrong_b5_high_le : ¬ (b5_high ≤ box5.Z) := by decide +kernel
theorem wrong_b5_wide_le : ¬ (b5_wide ≤ box5.Z) := by decide +kernel
theorem wrong_b5_R_room : ¬ ((9 / 5 : ℚ) * box5.R < b5_Rmax) := by decide +kernel
end DSS.NKBoxNumbers5

