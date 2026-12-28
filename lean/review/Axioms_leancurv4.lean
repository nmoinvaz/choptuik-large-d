import DSS.NKHypCurv5
import DSS.NKHypCurv6

/-!
Axioms of the theorems of `DSS/NKHypCurv5.lean`, `DSS/NKHypCurv6.lean` (#1329, leancurv4, proof/FORMAL.md rows 137 to 145). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancurv4.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancurv4.py` from the sources.
-/

-- NKHypCurv5
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv5
section Abstract
open Metric Set
variable {A : Type*} [NormedAddCommGroup A]
#print axioms fix_dist_le
#print axioms recenter
#print axioms recenter_ball
end Abstract
section Node
open Metric Set DSS.NKHypCurv3
open DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms res_at_node
#print axioms node_at_center
#print axioms fields_at_center
#print axioms hXA_of_nodes
end Node
section Final
open Metric Set DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope DSS.NKHypCurv4
open DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
open scoped NNReal
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hcurv_of_nodes5
end Final
end DSS.NKHypCurv5

-- NKHypCurv6
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv6
open Finset DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKAlgebra DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope DSS.NKHypCurv4
open scoped ENNReal NNReal
section Fix
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms fixed_point_majorant_c
end Fix
section Field
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms fieldD_fix_c
#print axioms field_majorant_c
#print axioms fix_of_ballContrC
end Field
section Main
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
#print axioms hasMaj_gK_c
end Main
section Final
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hcurv_of_nodes3_c
#print axioms hcurv_of_nodes4_c
#print axioms ballContrC_of_nodes
#print axioms hcurv_of_nodes6
end Final
end DSS.NKHypCurv6

