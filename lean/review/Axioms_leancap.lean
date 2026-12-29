import DSS.NKHypNodes3

/-!
Axioms of the theorems of `DSS/NKHypNodes3.lean` (#1329, leancap, proof/FORMAL.md rows 146 ff.). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancap.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancap.py` from the sources.
-/

-- NKHypNodes3
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypNodes3
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypDE DSS.NKHypParity DSS.NKHypCurv DSS.NKHypCurv3 DSS.NKMajorantGrow DSS.NKMajorantSlope DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
open scoped ENNReal NNReal
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_certificate_nodes3
section Point
open DSS.NKHigh DSS.NKMajorant DSS.NKStored
#print axioms hcur_inf_of_majorant
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms ballContrC_zero
#print axioms hcur_inf_of_tests
#print axioms certificate_point_tests
#print axioms certificate_inf_tests
end Point
section Row123
open DSS.NKMajorant DSS.NKMajorantFix
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms fixed_point_majorant_of_c
end Row123
end DSS.NKHypNodes3

