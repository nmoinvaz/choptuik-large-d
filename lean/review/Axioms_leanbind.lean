import DSS.NKBindOne
import DSS.NKBindForm
import DSS.NKBindNorm
import DSS.NKBindNums
import DSS.NKBindCol
import DSS.NKBindContr
import DSS.NKBindRes
import DSS.NKBindBox
import DSS.NKBindJoin

/-!
Axioms of the theorems of `DSS/NKBindOne.lean`, `DSS/NKBindForm.lean`, `DSS/NKBindNorm.lean`, `DSS/NKBindNums.lean`, `DSS/NKBindCol.lean`, `DSS/NKBindContr.lean`, `DSS/NKBindRes.lean`, `DSS/NKBindBox.lean`, `DSS/NKBindJoin.lean` (#1329, leanbind, proof/FORMAL.md rows 88 to 90). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanbind.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanbind.py` from the sources.
-/

-- NKBindOne
set_option linter.unusedSectionVars false
namespace DSS.NKBindOne
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal
  DSS.NKFinalSmooth DSS.NKBoxLocal DSS.NKCertificate
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms boxHypL_branch_smooth
end DSS.NKBindOne

-- NKBindForm
set_option linter.unusedSectionVars false
namespace DSS.NKBindForm
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKCenters DSS.NKIdFin DSS.NKCert Polynomial.Chebyshev
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms coordL_some
#print axioms coordL_none
#print axioms thetaX_unitV_some
#print axioms coordL_unitV
#print axioms norm_unitV
#print axioms blockOp_apply
#print axioms rowF_apply
#print axioms coordL_blockOp
#print axioms blockOp_of_zero
#print axioms idfin_XPoly
#print axioms chebPoly_apply_op
#print axioms XPoly_out
#print axioms reflCo_reflCo
#print axioms reflCo_inj
#print axioms oddCo_refl
#print axioms coordL_refl
#print axioms reflOdd_colW
#print axioms reflOdd_unitV
#print axioms rowF_refl
#print axioms blockOp_refl
#print axioms XPoly_refl
#print axioms mem_blockCo
#print axioms blockCo_odd
#print axioms blockCo_refl
#print axioms hXout_of_form
#print axioms coordX_coe
#print axioms blockOpX_apply
#print axioms blockOpX_coe
#print axioms XhPoly_differentiable
#print axioms XhPoly_real
end DSS.NKBindForm

-- NKBindNorm
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNorm
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKBindForm
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms opNorm_le_columns_XP
#print axioms blockOp_unit
#print axioms norm_blockOp_unit_le
#print axioms XhPoly_unit_le
#print axioms blockOpX_of_zero
#print axioms XhPoly_out
#print axioms norm_uXP
#print axioms XhPoly_norm_le
#print axioms XhPoly_unit_eq
#print axioms XhPoly_diag_le
#print axioms norm_a_le_one_add
#print axioms hXA_of_cols
#print axioms mult_A
#print axioms hXAd_of_cols
end DSS.NKBindNorm

-- NKBindNums
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNums
open Metric Set DSS.NKAlgebra DSS.NKFieldWF DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn
#print axioms cos_of_check
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms nodeNums_of_bd
end DSS.NKBindNums

-- NKBindCol
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindCol
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTau5
  DSS.NKWideTauNum DSS.NKWideOm DSS.NKFieldWF
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms real_mem_Ell
#print axioms near_col
#print axioms omega_col
end DSS.NKBindCol

-- NKBindContr
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindContr
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTauNum DSS.NKWideOm
  DSS.NKFieldWF DSS.NKWideContr DSS.NKBindCol DSS.NKCenters
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms e_of_s
#print axioms contr_box
end DSS.NKBindContr

-- NKBindRes
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindRes
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKWide DSS.NKWideTau2 DSS.NKWideTau5 DSS.NKWideTau DSS.NKFieldWF
  DSS.NKBindCol
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {U : Set ℂ}
#print axioms holo_FJ
#print axioms fres_holo
#print axioms B_F
#print axioms G_gap
#print axioms tau_F
#print axioms bound_prog_gen
#print axioms res_col
end DSS.NKBindRes

-- NKBindBox
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKBindBox
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData DSS.NKBoxLocal DSS.NKBoxCover DSS.NKBindForm
  DSS.NKBindOne DSS.NKNodes DSS.NKCheb DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound DSS.NKWideB DSS.NKWideColumn DSS.NKWideOm
  DSS.NKWideContr DSS.NKContrNumbers DSS.NKBindCol DSS.NKBindRes DSS.NKBindNums DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindNorm
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_certificate
end DSS.NKBindBox

-- NKBindJoin
set_option linter.unusedSectionVars false
namespace DSS.NKBindJoin
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKBindNums DSS.NKBindBox
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_join
end DSS.NKBindJoin

