import DSS.NKBoxLocal
import DSS.NKBoxCover
import DSS.NKBoxShift
import DSS.NKBoxAllow
import DSS.NKHoloFix
import DSS.NKComplexE
import DSS.NKComplexCol
import DSS.NKColumnBound
import DSS.NKColumnProg
import DSS.NKContrNumbers
import DSS.NKHigh
import DSS.NKLipT

/-!
Axioms of the theorems of `DSS/NKBoxLocal.lean`, `DSS/NKBoxCover.lean`, `DSS/NKBoxShift.lean`, `DSS/NKBoxAllow.lean`, `DSS/NKHoloFix.lean`, `DSS/NKComplexE.lean`, `DSS/NKComplexCol.lean`, `DSS/NKColumnBound.lean`, `DSS/NKColumnProg.lean`, `DSS/NKContrNumbers.lean`, `DSS/NKHigh.lean`, `DSS/NKLipT.lean` (#1329, leanbox, proof/FORMAL.md rows 76 to 78). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanbox.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanbox.py` from the sources.
-/

-- NKBoxLocal
set_option linter.unusedSectionVars false
namespace DSS.NKBoxLocal
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms fieldNumsAt_mono
#print axioms fieldNumsLoc_of_at
#print axioms fieldWF_of_loc
#print axioms fieldNumsLoc_of_node
#print axioms BoxHypL.toBoxHyp
#print axioms BoxHypN.toLoc
#print axioms boxHypL_smooth
#print axioms certificate_real_smooth_loc
#print axioms certificate_poly_numbers_loc_smooth
end DSS.NKBoxLocal

-- NKBoxCover
set_option linter.unusedSectionVars false
namespace DSS.NKBoxCover
open Metric Set Finset DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKReal DSS.NKCenters DSS.NKNodes DSS.NKBoxLocal Polynomial.Chebyshev
#print axioms abs_sin_nat_mul_le
#print axioms abs_cos_nat_sub_le
#print axioms abs_T_sub_le
#print axioms abs_T_sub_le_min
section Poly
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [NormedAddCommGroup W] [NormedSpace ℝ W]
#print axioms norm_chebPoly_sub_le
#print axioms chebPoly_map
end Poly
section Cover
#print axioms exists_cell
#print axioms cover
#print axioms gapAt_pos
#print axioms cover_lt
end Cover
section Round
#print axioms abs_rnode_sub_le
#print axioms abs_node_le
#print axioms abs_rnode_le
#print axioms sin_nat_mul_pi_div_ge
#print axioms node_gap
#print axioms rnode_strictAnti
end Round
section Assembly
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms yR_apply
#print axioms abs_sOf_le
#print axioms sOf_node
#print axioms fieldNumsLoc_box
#print axioms boxHypL_of_nodes
end Assembly
end DSS.NKBoxCover

-- NKBoxShift
set_option linter.unusedSectionVars false
namespace DSS.NKBoxShift
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith
#print axioms mem_Ell_of_foci
#print axioms closedBall_subset_Ell
section Cauchy
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms norm_deriv_ell
variable [CompleteSpace V]
#print axioms a_sub_one_pos
#print axioms cauchy_shift
#print axioms box_bound_shift
end Cauchy
end DSS.NKBoxShift

-- NKBoxAllow
set_option linter.unusedSectionVars false
namespace DSS.NKBoxAllow
open Metric Set Finset DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxArith Polynomial.Chebyshev
#print axioms δr_pos
#print axioms δr_small
#print axioms sin_half_ge
#print axioms arccos_shift
#print axioms cpoly_cont
#print axioms exists_max
#print axioms cpoly_shift
#print axioms ez_shift
section Vector
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
#print axioms ez_banach_shift
#print axioms nodes_to_box_shift
end Vector
#print axioms box_bound_prog
end DSS.NKBoxAllow

-- NKHoloFix
namespace DSS.NKHoloFix
open Metric Set Filter Topology
set_option linter.unusedSectionVars false
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]
#print axioms iterate_dist_le
#print axioms holo_fixedPoint
#print axioms holo_inverse_apply
end DSS.NKHoloFix

-- NKComplexE
set_option linter.unusedSectionVars false
namespace DSS.NKComplexE
open Filter Topology Metric Set DSS.NKAlgebra
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable (ρ : ℝ) [Fact (0 < ρ)]
#print axioms nuBC_real
#print axioms AopC_real
#print axioms coef_HopT
#print axioms PofC_real
#print axioms FgenC_real
section Smooth
variable {ρ}
#print axioms isOpen_re_ne
#print axioms isBLM_diag
#print axioms contDiff_diag
#print axioms differentiableAt_Bop
#print axioms contDiffAt_Bop
#print axioms contDiffAt_rrA
#print axioms nuBC_eq
#print axioms contDiff_nuBC
#print axioms contDiffAt_AopC
#print axioms contDiff_hc
#print axioms contDiffAt_HopT
end Smooth
section Fields
variable {ρ}
#print axioms contDiffAt_ZP
#print axioms contDiffAt_PhiT
#print axioms contDiffAt_FgenC_fst
#print axioms contDiffAt_FgenC_snd
#print axioms contDiffAt_FgenC
end Fields
#print axioms good_of_re
section HopReal
#print axioms coef_Hop_sub_HopT
#print axioms Hop_eq_HopT_low
end HopReal
end DSS.NKComplexE

-- NKComplexCol
set_option linter.unusedSectionVars false
namespace DSS.NKComplexCol
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKComplexE DSS.NKHoloFix
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable {ρ : ℝ} [Fact (0 < ρ)]
section Fix
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms maps_ball
#print axioms exists_fix
#print axioms fix_unique
#print axioms EfT_spec
#print axioms EfT_eq
end Fix
section Smooth2
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms contDiffAt_PsiJ
#print axioms contDiffAt_FJ
#print axioms differentiableAt_curve
#print axioms holo_E
set_option maxHeartbeats 800000 in
#print axioms hasFDerivAt_EfT
end Smooth2
section Col
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms differentiableOn_gam
#print axioms fderiv_PhiE
#print axioms holo_fderiv_PsiJ
#print axioms holo_fderiv_FJ
#print axioms norm_Aop'_lt
#print axioms holo_dT
#print axioms FgenC_comp
#print axioms L_eq_dT
#print axioms colT_eq
#print axioms holo_colT
end Col
end DSS.NKComplexCol

-- NKColumnBound
set_option linter.unusedSectionVars false
namespace DSS.NKColumnBound
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxShift DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol Polynomial.Chebyshev
#print axioms foci_sum
#print axioms Ell_eq_foci
#print axioms isOpen_Ell
#print axioms chebPolyC_differentiable
section Column
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms isOpen_Ue
#print axioms mem_Ue
#print axioms column_holo
#print axioms column_bound_box
#print axioms column_bound_box_real
end Column
section CenterC
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms chebPolyC_diff
#print axioms chebPolyC_real
end CenterC
end DSS.NKColumnBound

-- NKColumnProg
set_option linter.unusedSectionVars false
namespace DSS.NKColumnProg
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms column_bound_prog_real
end DSS.NKColumnProg

-- NKContrNumbers
set_option linter.unusedSectionVars false
namespace DSS.NKContrNumbers
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms unit_col_bound
#print axioms contr_of_numbers
#print axioms contr_of_near_high_wide
end DSS.NKContrNumbers

-- NKHigh
set_option linter.unusedSectionVars false
namespace DSS.NKHigh
open DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms Van.Phi_subY
section Deriv
open Filter Topology Metric
#print axioms deriv_mem_of_diff
end Deriv
section DE
open Filter Topology Metric
#print axioms neumann_mem
#print axioms dE_van
end DE
section Tail
open Complex
#print axioms norm_le_of_coef_le
#print axioms norm_Aop_van
#print axioms norm_integ_van
end Tail
section Core
#print axioms deltaG_van
#print axioms high_core
end Core
section Column
open DSS.NKConcrete
#print axioms coe_dFodd
#print axioms dFgen_eq
#print axioms van_Aop
#print axioms high_column
end Column
section DPhi
#print axioms hasDerivAt_Phi_Y
#print axioms norm_dEPhi_le
#print axioms D_zero_k
#print axioms dE_norm
end DPhi
section Final
open DSS.NKConcrete
#print axioms high_column_nums
end Final
end DSS.NKHigh

-- NKLipT
set_option linter.unusedSectionVars false
namespace DSS.NKLipT
open Metric Set DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms PofC_sub
#print axioms PhiT_inner_sub
#print axioms lip_PhiT
#print axioms cnums_of_numbers
#print axioms good_of_numbers
end DSS.NKLipT

