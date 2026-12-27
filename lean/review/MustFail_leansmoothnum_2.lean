import DSS.NKBoxNumbers

open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums

/-!
#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leansmoothnum_2.lean     -- exit 1, with 22 errors

Made by `tools/gen_nk_box_numbers.py --review`.
-/

namespace DSS.NKBoxNumbers

theorem wrong_b2_R_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b2_R_rho : ℝ))) (hB : ∀ w ∈ Ell (b2_R_rho : ℝ), ‖f w‖ ≤ (b2_R_B : ℝ))
    (hnode : ∀ j < b2_N, ‖f (rnode b2_N j : ℂ)‖ ≤ ((b2_R_m + b2_R_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b2_R_val - b2_R_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b2_R_rho : ℝ) := by norm_num [b2_R_rho]
  have hc0 : (0 : ℝ) < (b2_R_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b2_R_c0 by decide +kernel)
  have hε : 2 * (b2_R_B : ℝ) * ((b2_R_rho : ℝ)⁻¹) ^ b2_R_d / ((b2_R_rho : ℝ) - 1) ≤ (b2_R_eps : ℝ) := by
    refine le_of_eq ?_; unfold b2_R_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b2_N]) (by norm_num [b2_N]) (by norm_num [b2_N, b2_R_d]) (by norm_num [b2_R_d])
    hr hf hB hnode hc0 (cos_of_check b2_R_cos) hε hx
  have e : ((b2_R_val - b2_R_tau : ℚ) : ℝ) = (((b2_R_m + b2_R_tau : ℚ) : ℝ) + (b2_R_eps : ℝ)) / (b2_R_c0 : ℝ) + (b2_R_eps : ℝ) := by
    unfold b2_R_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b2_Z_m_lt : ¬ (b2_Z_m < box2.Z) := by decide +kernel
theorem wrong_b2_R_room : ¬ ((9 / 5 : ℚ) * box2.R < b2_Rmax) := by decide +kernel
theorem wrong_b2_high_le : ¬ (b2_high ≤ box2.Z) := by decide +kernel
theorem wrong_b2_wide_le : ¬ (b2_wide ≤ box2.Z) := by decide +kernel
theorem wrong_b2_q_lt : ¬ (b2_q < 1) := by decide +kernel
theorem wrong_b2_rho_eps : ¬ (b2_rhoQ * b2_eps1 < 1) := by decide +kernel
theorem wrong_b2_qb_le : ¬ (qbRat b2_rhoQ b2_eMax b2_K b2_Wb b2_Zb b2_Pb b2_Eb b2_eps1 ≤ b2_q) := by decide +kernel
theorem wrong_b2_res_lt : ¬ (b2_res < (1 - b2_q) * b2_eps1) := by decide +kernel
theorem wrong_b2_qb_box {ρ : ℝ} [Fact (0 < ρ)] (hρ : ρ = ((b2_rhoQ : ℚ) : ℝ)) {e' : ℝ} (h0 : 0 ≤ e') (h1 : e' ≤ ((b2_eMax : ℚ) : ℝ)) : ¬ (qb ρ e' (b2_K : ℝ) (b2_Wb : ℝ) (b2_Zb : ℝ) (b2_Pb : ℝ) (b2_Eb : ℝ) (b2_eps1 : ℝ) ≤ (b2_q : ℝ)) :=
  qb_le_box hρ (by norm_num [b2_eMax]) (by norm_num [b2_eMax]) (by norm_num [b2_K]) (by norm_num [b2_Wb]) (by norm_num [b2_Zb])
    (by norm_num [b2_Pb]) (by norm_num [b2_Eb]) (by norm_num [b2_eps1]) b2_rho_eps b2_qb_le h0 h1
theorem wrong_b3_Z_cos : ¬ (CosCheck b3_N b3_Z_d 6 b3_Z_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b3_N b3_Z_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b3_Z_val_le : ¬ (b3_Z_val ≤ box3.Z) := by decide +kernel
theorem wrong_b3_Z_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b3_Z_rho : ℝ))) (hB : ∀ w ∈ Ell (b3_Z_rho : ℝ), ‖f w‖ ≤ (b3_Z_B : ℝ))
    (hnode : ∀ j < b3_N, ‖f (rnode b3_N j : ℂ)‖ ≤ ((b3_Z_m + b3_Z_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b3_Z_val - b3_Z_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b3_Z_rho : ℝ) := by norm_num [b3_Z_rho]
  have hc0 : (0 : ℝ) < (b3_Z_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b3_Z_c0 by decide +kernel)
  have hε : 2 * (b3_Z_B : ℝ) * ((b3_Z_rho : ℝ)⁻¹) ^ b3_Z_d / ((b3_Z_rho : ℝ) - 1) ≤ (b3_Z_eps : ℝ) := by
    refine le_of_eq ?_; unfold b3_Z_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b3_N]) (by norm_num [b3_N]) (by norm_num [b3_N, b3_Z_d]) (by norm_num [b3_Z_d])
    hr hf hB hnode hc0 (cos_of_check b3_Z_cos) hε hx
  have e : ((b3_Z_val - b3_Z_tau : ℚ) : ℝ) = (((b3_Z_m + b3_Z_tau : ℚ) : ℝ) + (b3_Z_eps : ℝ)) / (b3_Z_c0 : ℝ) + (b3_Z_eps : ℝ) := by
    unfold b3_Z_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b3_R_cos : ¬ (CosCheck b3_N b3_R_d 6 b3_R_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b3_N b3_R_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b3_R_val_le : ¬ (b3_R_val ≤ box3.R) := by decide +kernel
theorem wrong_b3_R_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b3_R_rho : ℝ))) (hB : ∀ w ∈ Ell (b3_R_rho : ℝ), ‖f w‖ ≤ (b3_R_B : ℝ))
    (hnode : ∀ j < b3_N, ‖f (rnode b3_N j : ℂ)‖ ≤ ((b3_R_m + b3_R_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b3_R_val - b3_R_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b3_R_rho : ℝ) := by norm_num [b3_R_rho]
  have hc0 : (0 : ℝ) < (b3_R_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b3_R_c0 by decide +kernel)
  have hε : 2 * (b3_R_B : ℝ) * ((b3_R_rho : ℝ)⁻¹) ^ b3_R_d / ((b3_R_rho : ℝ) - 1) ≤ (b3_R_eps : ℝ) := by
    refine le_of_eq ?_; unfold b3_R_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b3_N]) (by norm_num [b3_N]) (by norm_num [b3_N, b3_R_d]) (by norm_num [b3_R_d])
    hr hf hB hnode hc0 (cos_of_check b3_R_cos) hε hx
  have e : ((b3_R_val - b3_R_tau : ℚ) : ℝ) = (((b3_R_m + b3_R_tau : ℚ) : ℝ) + (b3_R_eps : ℝ)) / (b3_R_c0 : ℝ) + (b3_R_eps : ℝ) := by
    unfold b3_R_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b3_Z_m_lt : ¬ (b3_Z_m < box3.Z) := by decide +kernel
theorem wrong_b3_R_room : ¬ ((9 / 5 : ℚ) * box3.R < b3_Rmax) := by decide +kernel
theorem wrong_b3_high_le : ¬ (b3_high ≤ box3.Z) := by decide +kernel
theorem wrong_b3_wide_le : ¬ (b3_wide ≤ box3.Z) := by decide +kernel

end DSS.NKBoxNumbers
