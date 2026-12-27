import DSS.NKFiveFinal
import DSS.NKCenterData
import DSS.NKStored
import DSS.NKBoxNumbers5

/-!
Axioms of the theorems of `DSS/NKFiveChain.lean`, `DSS/NKFiveNums.lean`, `DSS/NKFiveCert.lean`, `DSS/NKFiveFinal.lean` and of the box 5 theorems of `NKStored.lean`, `NKCenterData.lean` and `NKBoxNumbers5.lean` (#1329, leanbox5, proof/FORMAL.md rows 106 to 108).
Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanbox5.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanbox5.py` from the sources.
-/

-- NKFiveChain
namespace DSS.NKFive
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
#print axioms chain_mono
#print axioms exists_box
#print axioms chain_branch
end DSS.NKFive

-- NKFiveNums
namespace DSS.NKFiveNums
open Set DSS.NKNumbers DSS.NKStored
#print axioms cover5
#print axioms control_join45_radius_not
#print axioms control_join45_delta_not
#print axioms control_end174_not
end DSS.NKFiveNums

-- NKFiveCert
set_option linter.unusedSectionVars false
namespace DSS.NKFive
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms certificate_real_smooth_chain
#print axioms certificate_poly_numbers_smooth_chain
end DSS.NKFive

-- NKFiveFinal
set_option linter.unusedSectionVars false
namespace DSS.NKFive
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_r_lt_one5
#print axioms certificate5_poly_numbers_smooth
#print axioms certificate5_poly_numbers_smooth_D
end DSS.NKFive

-- DSS.NKStored (box 5)
namespace DSS.NKStored
open DSS.NKNumbers
#print axioms DSS.NKStored.box5_check
#print axioms DSS.NKStored.delta45_joined
#print axioms DSS.NKStored.control_box5_center_not
#print axioms DSS.NKStored.control_box5_inverse0_not
#print axioms DSS.NKStored.control_box5_Z_edge_not
#print axioms DSS.NKStored.control_box5_R_big_not
#print axioms DSS.NKStored.control_box5_r_big_not
end DSS.NKStored

-- DSS.NKCenterData (box 5)
namespace DSS.NKCenterData
#print axioms DSS.NKCenterData.floor5
#print axioms DSS.NKCenterData.omega_gap45
#print axioms DSS.NKCenterData.control_gap45_not
#print axioms DSS.NKCenterData.yBudget45_pos
end DSS.NKCenterData

-- DSS.NKBoxNumbers5 (box 5)
namespace DSS.NKBoxNumbers5
open DSS.NKStored
#print axioms DSS.NKBoxNumbers5.b5_Zm_lt
#print axioms DSS.NKBoxNumbers5.b5_high_le
#print axioms DSS.NKBoxNumbers5.b5_wide_le
#print axioms DSS.NKBoxNumbers5.b5_R_room
end DSS.NKBoxNumbers5

