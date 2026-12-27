import DSS.NKBoxNumbers

open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums

/-!
#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leansmoothnum_4.lean     -- exit 1, with 22 errors

Made by `tools/gen_nk_box_numbers.py --review`.
-/

namespace DSS.NKBoxNumbers

theorem wrong_b5_Z_cos : ¬ (CosCheck b5_N b5_Z_d 6 b5_Z_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b5_N b5_Z_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b5_Z_val_le : ¬ (b5_Z_val ≤ box5.Z) := by decide +kernel
theorem wrong_b5_Z_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b5_Z_rho : ℝ))) (hB : ∀ w ∈ Ell (b5_Z_rho : ℝ), ‖f w‖ ≤ (b5_Z_B : ℝ))
    (hnode : ∀ j < b5_N, ‖f (rnode b5_N j : ℂ)‖ ≤ ((b5_Z_m + b5_Z_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b5_Z_val - b5_Z_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b5_Z_rho : ℝ) := by norm_num [b5_Z_rho]
  have hc0 : (0 : ℝ) < (b5_Z_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b5_Z_c0 by decide +kernel)
  have hε : 2 * (b5_Z_B : ℝ) * ((b5_Z_rho : ℝ)⁻¹) ^ b5_Z_d / ((b5_Z_rho : ℝ) - 1) ≤ (b5_Z_eps : ℝ) := by
    refine le_of_eq ?_; unfold b5_Z_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b5_N]) (by norm_num [b5_N]) (by norm_num [b5_N, b5_Z_d]) (by norm_num [b5_Z_d])
    hr hf hB hnode hc0 (cos_of_check b5_Z_cos) hε hx
  have e : ((b5_Z_val - b5_Z_tau : ℚ) : ℝ) = (((b5_Z_m + b5_Z_tau : ℚ) : ℝ) + (b5_Z_eps : ℝ)) / (b5_Z_c0 : ℝ) + (b5_Z_eps : ℝ) := by
    unfold b5_Z_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b5_R_cos : ¬ (CosCheck b5_N b5_R_d 6 b5_R_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b5_N b5_R_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b5_R_val_le : ¬ (b5_R_val ≤ box5.R) := by decide +kernel
theorem wrong_b5_R_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b5_R_rho : ℝ))) (hB : ∀ w ∈ Ell (b5_R_rho : ℝ), ‖f w‖ ≤ (b5_R_B : ℝ))
    (hnode : ∀ j < b5_N, ‖f (rnode b5_N j : ℂ)‖ ≤ ((b5_R_m + b5_R_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b5_R_val - b5_R_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b5_R_rho : ℝ) := by norm_num [b5_R_rho]
  have hc0 : (0 : ℝ) < (b5_R_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b5_R_c0 by decide +kernel)
  have hε : 2 * (b5_R_B : ℝ) * ((b5_R_rho : ℝ)⁻¹) ^ b5_R_d / ((b5_R_rho : ℝ) - 1) ≤ (b5_R_eps : ℝ) := by
    refine le_of_eq ?_; unfold b5_R_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b5_N]) (by norm_num [b5_N]) (by norm_num [b5_N, b5_R_d]) (by norm_num [b5_R_d])
    hr hf hB hnode hc0 (cos_of_check b5_R_cos) hε hx
  have e : ((b5_R_val - b5_R_tau : ℚ) : ℝ) = (((b5_R_m + b5_R_tau : ℚ) : ℝ) + (b5_R_eps : ℝ)) / (b5_R_c0 : ℝ) + (b5_R_eps : ℝ) := by
    unfold b5_R_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b5_Z_m_lt : ¬ (b5_Z_m < box5.Z) := by decide +kernel
theorem wrong_b5_R_room : ¬ ((9 / 5 : ℚ) * box5.R < b5_Rmax) := by decide +kernel
theorem wrong_b5_high_le : ¬ (b5_high ≤ box5.Z) := by decide +kernel
theorem wrong_b5_wide_le : ¬ (b5_wide ≤ box5.Z) := by decide +kernel
theorem wrong_b5_q_lt : ¬ (b5_q < 1) := by decide +kernel
theorem wrong_b5_rho_eps : ¬ (b5_rhoQ * b5_eps1 < 1) := by decide +kernel
theorem wrong_b5_qb_le : ¬ (qbRat b5_rhoQ b5_eMax b5_K b5_Wb b5_Zb b5_Pb b5_Eb b5_eps1 ≤ b5_q) := by decide +kernel
theorem wrong_b5_res_lt : ¬ (b5_res < (1 - b5_q) * b5_eps1) := by decide +kernel
theorem wrong_b5_qb_box {ρ : ℝ} [Fact (0 < ρ)] (hρ : ρ = ((b5_rhoQ : ℚ) : ℝ)) {e' : ℝ} (h0 : 0 ≤ e') (h1 : e' ≤ ((b5_eMax : ℚ) : ℝ)) : ¬ (qb ρ e' (b5_K : ℝ) (b5_Wb : ℝ) (b5_Zb : ℝ) (b5_Pb : ℝ) (b5_Eb : ℝ) (b5_eps1 : ℝ) ≤ (b5_q : ℝ)) :=
  qb_le_box hρ (by norm_num [b5_eMax]) (by norm_num [b5_eMax]) (by norm_num [b5_K]) (by norm_num [b5_Wb]) (by norm_num [b5_Zb])
    (by norm_num [b5_Pb]) (by norm_num [b5_Eb]) (by norm_num [b5_eps1]) b5_rho_eps b5_qb_le h0 h1
theorem wrong_yDist12_le : ¬ (yDist12 ≤ yBudget12) := by decide +kernel
theorem wrong_yDist23_le : ¬ (yDist23 ≤ yBudget23) := by decide +kernel
theorem wrong_yDist34_le : ¬ (yDist34 ≤ yBudget34) := by decide +kernel
theorem wrong_yDist45_le : ¬ (yDist45 ≤ yBudget45) := by decide +kernel
theorem wrong_recDist_le : ¬ (recDist ≤ box1.r - inf.r) := by decide +kernel

end DSS.NKBoxNumbers
