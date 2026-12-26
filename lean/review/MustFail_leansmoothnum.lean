import DSS.NKBoxNumbers

open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums

/-!
#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leansmoothnum.lean     -- exit 1, with 24 errors

Made by `tools/gen_nk_box_numbers.py --review`.
-/

namespace DSS.NKBoxNumbers

theorem wrong_b1_Z_cos : ¬ (CosCheck b1_N b1_Z_d 6 b1_Z_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b1_N b1_Z_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b1_Z_val_le : ¬ (b1_Z_val ≤ box1.Z) := by decide +kernel
theorem wrong_b1_Z_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b1_Z_rho : ℝ))) (hB : ∀ w ∈ Ell (b1_Z_rho : ℝ), ‖f w‖ ≤ (b1_Z_B : ℝ))
    (hnode : ∀ j < b1_N, ‖f (rnode b1_N j : ℂ)‖ ≤ ((b1_Z_m + b1_Z_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b1_Z_val - b1_Z_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b1_Z_rho : ℝ) := by norm_num [b1_Z_rho]
  have hc0 : (0 : ℝ) < (b1_Z_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b1_Z_c0 by decide +kernel)
  have hε : 2 * (b1_Z_B : ℝ) * ((b1_Z_rho : ℝ)⁻¹) ^ b1_Z_d / ((b1_Z_rho : ℝ) - 1) ≤ (b1_Z_eps : ℝ) := by
    refine le_of_eq ?_; unfold b1_Z_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b1_N]) (by norm_num [b1_N]) (by norm_num [b1_N, b1_Z_d]) (by norm_num [b1_Z_d])
    hr hf hB hnode hc0 (cos_of_check b1_Z_cos) hε hx
  have e : ((b1_Z_val - b1_Z_tau : ℚ) : ℝ) = (((b1_Z_m + b1_Z_tau : ℚ) : ℝ) + (b1_Z_eps : ℝ)) / (b1_Z_c0 : ℝ) + (b1_Z_eps : ℝ) := by
    unfold b1_Z_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b1_R_cos : ¬ (CosCheck b1_N b1_R_d 6 b1_R_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b1_N b1_R_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b1_R_val_le : ¬ (b1_R_val ≤ box1.R) := by decide +kernel
theorem wrong_b1_R_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b1_R_rho : ℝ))) (hB : ∀ w ∈ Ell (b1_R_rho : ℝ), ‖f w‖ ≤ (b1_R_B : ℝ))
    (hnode : ∀ j < b1_N, ‖f (rnode b1_N j : ℂ)‖ ≤ ((b1_R_m + b1_R_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b1_R_val - b1_R_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b1_R_rho : ℝ) := by norm_num [b1_R_rho]
  have hc0 : (0 : ℝ) < (b1_R_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b1_R_c0 by decide +kernel)
  have hε : 2 * (b1_R_B : ℝ) * ((b1_R_rho : ℝ)⁻¹) ^ b1_R_d / ((b1_R_rho : ℝ) - 1) ≤ (b1_R_eps : ℝ) := by
    refine le_of_eq ?_; unfold b1_R_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b1_N]) (by norm_num [b1_N]) (by norm_num [b1_N, b1_R_d]) (by norm_num [b1_R_d])
    hr hf hB hnode hc0 (cos_of_check b1_R_cos) hε hx
  have e : ((b1_R_val - b1_R_tau : ℚ) : ℝ) = (((b1_R_m + b1_R_tau : ℚ) : ℝ) + (b1_R_eps : ℝ)) / (b1_R_c0 : ℝ) + (b1_R_eps : ℝ) := by
    unfold b1_R_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b1_high_le : ¬ (b1_high ≤ box1.Z) := by decide +kernel
theorem wrong_b1_wide_le : ¬ (b1_wide ≤ box1.Z) := by decide +kernel
theorem wrong_b1_q_lt : ¬ (b1_q < 1) := by decide +kernel
theorem wrong_b1_rho_eps : ¬ (b1_rhoQ * b1_eps1 < 1) := by decide +kernel
theorem wrong_b1_qb_le : ¬ (qbRat b1_rhoQ b1_eMax b1_K b1_Wb b1_Zb b1_Pb b1_Eb b1_eps1 ≤ b1_q) := by decide +kernel
theorem wrong_b1_res_lt : ¬ (b1_res < (1 - b1_q) * b1_eps1) := by decide +kernel
theorem wrong_b1_qb_box {ρ : ℝ} [Fact (0 < ρ)] (hρ : ρ = ((b1_rhoQ : ℚ) : ℝ)) {e' : ℝ} (h0 : 0 ≤ e') (h1 : e' ≤ ((b1_eMax : ℚ) : ℝ)) : ¬ (qb ρ e' (b1_K : ℝ) (b1_Wb : ℝ) (b1_Zb : ℝ) (b1_Pb : ℝ) (b1_Eb : ℝ) (b1_eps1 : ℝ) ≤ (b1_q : ℝ)) :=
  qb_le_box hρ (by norm_num [b1_eMax]) (by norm_num [b1_eMax]) (by norm_num [b1_K]) (by norm_num [b1_Wb]) (by norm_num [b1_Zb])
    (by norm_num [b1_Pb]) (by norm_num [b1_Eb]) (by norm_num [b1_eps1]) b1_rho_eps b1_qb_le h0 h1
theorem wrong_b2_Z_cos : ¬ (CosCheck b2_N b2_Z_d 6 b2_Z_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b2_N b2_Z_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b2_Z_val_le : ¬ (b2_Z_val ≤ box2.Z) := by decide +kernel
theorem wrong_b2_Z_bound {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {f : ℂ → V}
    (hf : DifferentiableOn ℂ f (Ell (b2_Z_rho : ℝ))) (hB : ∀ w ∈ Ell (b2_Z_rho : ℝ), ‖f w‖ ≤ (b2_Z_B : ℝ))
    (hnode : ∀ j < b2_N, ‖f (rnode b2_N j : ℂ)‖ ≤ ((b2_Z_m + b2_Z_tau : ℚ) : ℝ)) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖f (x : ℂ)‖ ≤ ((b2_Z_val - b2_Z_tau : ℚ) : ℝ)) := by
  have hr : (1 : ℝ) < (b2_Z_rho : ℝ) := by norm_num [b2_Z_rho]
  have hc0 : (0 : ℝ) < (b2_Z_c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < b2_Z_c0 by decide +kernel)
  have hε : 2 * (b2_Z_B : ℝ) * ((b2_Z_rho : ℝ)⁻¹) ^ b2_Z_d / ((b2_Z_rho : ℝ) - 1) ≤ (b2_Z_eps : ℝ) := by
    refine le_of_eq ?_; unfold b2_Z_eps; push_cast; ring
  have h := box_bound_prog (by norm_num [b2_N]) (by norm_num [b2_N]) (by norm_num [b2_N, b2_Z_d]) (by norm_num [b2_Z_d])
    hr hf hB hnode hc0 (cos_of_check b2_Z_cos) hε hx
  have e : ((b2_Z_val - b2_Z_tau : ℚ) : ℝ) = (((b2_Z_m + b2_Z_tau : ℚ) : ℝ) + (b2_Z_eps : ℝ)) / (b2_Z_c0 : ℝ) + (b2_Z_eps : ℝ) := by
    unfold b2_Z_val; push_cast; ring
  rw [e]; exact h
theorem wrong_b2_R_cos : ¬ (CosCheck b2_N b2_R_d 6 b2_R_c0) := by
  unfold CosCheck
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩
  · exact (show ∀ j < 7, 0 ≤ cosLow (thetaOf b2_N b2_R_d 6) j by decide +kernel) j (Nat.lt_succ_of_le hj)
  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel
theorem wrong_b2_R_val_le : ¬ (b2_R_val ≤ box2.R) := by decide +kernel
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
theorem wrong_b2_high_le : ¬ (b2_high ≤ box2.Z) := by decide +kernel

end DSS.NKBoxNumbers
