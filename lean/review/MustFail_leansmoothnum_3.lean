import DSS.NKBoxNumbers

open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums

/-!
#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leansmoothnum_3.lean     -- exit 1, with 20 errors

Made by `tools/gen_nk_box_numbers.py --review`.
-/

namespace DSS.NKBoxNumbers

theorem wrong_b3_qb_le : ¬ (qbRat b3_rhoQ b3_eMax b3_K b3_Wb b3_Zb b3_Pb b3_Eb b3_eps1 ≤ b3_q) := by decide +kernel
theorem wrong_b3_res_lt : ¬ (b3_res < (1 - b3_q) * b3_eps1) := by decide +kernel
theorem wrong_b3_qb_box {ρ : ℝ} [Fact (0 < ρ)] (hρ : ρ = ((b3_rhoQ : ℚ) : ℝ)) {e' : ℝ} (h0 : 0 ≤ e') (h1 : e' ≤ ((b3_eMax : ℚ) : ℝ)) : ¬ (qb ρ e' (b3_K : ℝ) (b3_Wb : ℝ) (b3_Zb : ℝ) (b3_Pb : ℝ) (b3_Eb : ℝ) (b3_eps1 : ℝ) ≤ (b3_q : ℝ)) :=
  qb_le_box hρ (by norm_num [b3_eMax]) (by norm_num [b3_eMax]) (by norm_num [b3_K]) (by norm_num [b3_Wb]) (by norm_num [b3_Zb])
    (by norm_num [b3_Pb]) (by norm_num [b3_Eb]) (by norm_num [b3_eps1]) b3_rho_eps b3_qb_le h0 h1
theorem wrong_b4_Z_cos : ¬ (CosCheck b4_N b4_Z_d 6 b4_Z_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b4_N b4_Z_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b4_Z_val_le : ¬ (b4_Z_val ≤ box4.Z) := by decide +kernel
theorem wrong_b4_Z_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b4_Z_rho : ℝ))) (hB : ∀ w ∈ Ell (b4_Z_rho : ℝ), ‖f w‖ ≤ (b4_Z_B : ℝ))
    (hnode : ∀ j < b4_N, ‖f (rnode b4_N j : ℂ)‖ ≤ ((b4_Z_m + b4_Z_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b4_Z_val - b4_Z_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b4_Z_rho : ℝ) := by norm_num [b4_Z_rho]
  have hc0 : (0 : ℝ) < (b4_Z_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b4_Z_c0 by decide +kernel)
  have hε : 2 * (b4_Z_B : ℝ) * ((b4_Z_rho : ℝ)⁻¹) ^ b4_Z_d / ((b4_Z_rho : ℝ) - 1) ≤ (b4_Z_eps : ℝ) := by
    refine le_of_eq ?_; unfold b4_Z_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b4_N]) (by norm_num [b4_N]) (by norm_num [b4_N, b4_Z_d]) (by norm_num [b4_Z_d])
    hr hf hB hnode hc0 (cos_of_check b4_Z_cos) hε hx
  have e : ((b4_Z_val - b4_Z_tau : ℚ) : ℝ) = (((b4_Z_m + b4_Z_tau : ℚ) : ℝ) + (b4_Z_eps : ℝ)) / (b4_Z_c0 : ℝ) + (b4_Z_eps : ℝ) := by
    unfold b4_Z_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b4_R_cos : ¬ (CosCheck b4_N b4_R_d 6 b4_R_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b4_N b4_R_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b4_R_val_le : ¬ (b4_R_val ≤ b4_Rbar) := by decide +kernel
theorem wrong_b4_control_program_R : ¬ (¬ b4_R_val ≤ box4.R) := by decide +kernel
theorem wrong_b4_R_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b4_R_rho : ℝ))) (hB : ∀ w ∈ Ell (b4_R_rho : ℝ), ‖f w‖ ≤ (b4_R_B : ℝ))
    (hnode : ∀ j < b4_N, ‖f (rnode b4_N j : ℂ)‖ ≤ ((b4_R_m + b4_R_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b4_R_val - b4_R_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b4_R_rho : ℝ) := by norm_num [b4_R_rho]
  have hc0 : (0 : ℝ) < (b4_R_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b4_R_c0 by decide +kernel)
  have hε : 2 * (b4_R_B : ℝ) * ((b4_R_rho : ℝ)⁻¹) ^ b4_R_d / ((b4_R_rho : ℝ) - 1) ≤ (b4_R_eps : ℝ) := by
    refine le_of_eq ?_; unfold b4_R_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b4_N]) (by norm_num [b4_N]) (by norm_num [b4_N, b4_R_d]) (by norm_num [b4_R_d])
    hr hf hB hnode hc0 (cos_of_check b4_R_cos) hε hx
  have e : ((b4_R_val - b4_R_tau : ℚ) : ℝ) = (((b4_R_m + b4_R_tau : ℚ) : ℝ) + (b4_R_eps : ℝ)) / (b4_R_c0 : ℝ) + (b4_R_eps : ℝ) := by
    unfold b4_R_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b4_close : ¬ (b4_nums.check) := by decide +kernel
theorem wrong_b4_high_le : ¬ (b4_high ≤ box4.Z) := by decide +kernel
theorem wrong_b4_wide_le : ¬ (b4_wide ≤ box4.Z) := by decide +kernel
theorem wrong_b4_q_lt : ¬ (b4_q < 1) := by decide +kernel
theorem wrong_b4_rho_eps : ¬ (b4_rhoQ * b4_eps1 < 1) := by decide +kernel
theorem wrong_b4_qb_le : ¬ (qbRat b4_rhoQ b4_eMax b4_K b4_Wb b4_Zb b4_Pb b4_Eb b4_eps1 ≤ b4_q) := by decide +kernel
theorem wrong_b4_res_lt : ¬ (b4_res < (1 - b4_q) * b4_eps1) := by decide +kernel
theorem wrong_b4_qb_box {ρ : ℝ} [Fact (0 < ρ)] (hρ : ρ = ((b4_rhoQ : ℚ) : ℝ)) {e' : ℝ} (h0 : 0 ≤ e') (h1 : e' ≤ ((b4_eMax : ℚ) : ℝ)) : ¬ (qb ρ e' (b4_K : ℝ) (b4_Wb : ℝ) (b4_Zb : ℝ) (b4_Pb : ℝ) (b4_Eb : ℝ) (b4_eps1 : ℝ) ≤ (b4_q : ℝ)) :=
  qb_le_box hρ (by norm_num [b4_eMax]) (by norm_num [b4_eMax]) (by norm_num [b4_K]) (by norm_num [b4_Wb]) (by norm_num [b4_Zb])
    (by norm_num [b4_Pb]) (by norm_num [b4_Eb]) (by norm_num [b4_eps1]) b4_rho_eps b4_qb_le h0 h1
theorem wrong_yDist12_le : ¬ (yDist12 ≤ yBudget12) := by decide +kernel
theorem wrong_yDist23_le : ¬ (yDist23 ≤ yBudget23) := by decide +kernel

end DSS.NKBoxNumbers
