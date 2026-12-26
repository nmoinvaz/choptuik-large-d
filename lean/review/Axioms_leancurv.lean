import DSS.NKHypCheck
import DSS.NKHypDE
import DSS.NKHypParity
import DSS.NKHypCurv
import DSS.NKHypNodes2

/-!
Axioms of the theorems of `DSS/NKHypCheck.lean`, `DSS/NKHypDE.lean`, `DSS/NKHypParity.lean`, `DSS/NKHypCurv.lean`, `DSS/NKHypNodes2.lean` (#1329, leancurv, proof/FORMAL.md rows 100 to 103). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancurv.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancurv.py` from the sources.
-/

-- NKHypCheck
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNums
open Metric Set DSS.NKAlgebra DSS.NKFieldWF DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn
#print axioms BoxNumbers.Check.toCheckP
end DSS.NKBindNums

-- NKHypDE
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypDE
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKHypGrow DSS.NKBindContr Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms rowW_le
#print axioms rowW_nonneg
#print axioms tailW_le
#print axioms tailW_nonneg
#print axioms dE_bound
#print axioms hc_eq
#print axioms hc_ratio
section Node
#print axioms qmov_bd
#print axioms dE_arith
#print axioms etaP_nonneg
#print axioms one_add_pos
#print axioms coef_Hop_hc
#print axioms norm_hc_real_le
#print axioms hc_real_ne
#print axioms dE_node
#print axioms norm_hc_le
section Ell
#print axioms dE_ell
end Ell
end Node
section Data2
#print axioms dE_ell_of
#print axioms node_facts
#print axioms nodeOK_of_ok2
#print axioms nodeSigOK_of_ok2
end Data2
section Ball
#print axioms tp_mono
#print axioms qb_le_qbT
#print axioms hEball_of_data2
end Ball
end DSS.NKHypDE

-- NKHypParity
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypParity
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Podd
#print axioms coef_Podd
#print axioms norm_sigma_le
#print axioms norm_Podd_le
#print axioms Podd_of_odd
#print axioms thetaX_Ppi
#print axioms norm_Ppi_le
#print axioms Ppi_eodd
#print axioms XhP_differentiable
#print axioms XhP_real
#print axioms XhP_norm_le
#print axioms Ppi_symm
#print axioms q_odd
#print axioms q_even
#print axioms hXA_odd
#print axioms hXAd_odd
end Podd
section Copies

-- BEGIN GENERATED (review/make_nkhypparity.py)
#print axioms cell_keyP
#print axioms flds_of_nodesP
#print axioms hF_of_nodesP
#print axioms hXAcol_of_nodesP
#print axioms hC_hnum_of_numbersP
#print axioms hC_hnum_of_dataP
#print axioms cell_sigma_atP
#print axioms hW_of_nodesP
#print axioms nodeBd_of_okP
#print axioms box_certificate2
end Copies
end DSS.NKHypParity

-- NKHypCurv
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv
open Metric Set
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]
#print axioms unit_smul
#print axioms second_diff_cauchy
section Odd
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_a_near_c
#print axioms hXA_odd_c
end Odd
section Reach
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms cell_norms1
#print axioms reach_at
#print axioms hmemBox
#print axioms Fmap_eq
#print axioms hcurv_of_nodes
end Reach
end DSS.NKHypCurv

-- NKHypNodes2
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypNodes2
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypDE DSS.NKHypParity DSS.NKHypCurv DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_certificate_nodes2
end DSS.NKHypNodes2

