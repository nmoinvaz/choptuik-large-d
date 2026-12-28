import DSS.NKMajorant
import DSS.NKHypCurv2

/-!
Axioms of the theorems of `DSS/NKMajorant.lean`, `DSS/NKHypCurv2.lean` (#1329, leancurv2, proof/FORMAL.md rows 118 to 122). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancurv2.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancurv2.py` from the sources.
-/

-- NKMajorant
set_option linter.unusedSectionVars false
namespace DSS.NKMajorant
open Finset
#print axioms two_mul_choose_two
#print axioms term_le
#print axioms sec_summable
#print axioms curv_scalar
#print axioms curv_scalar_bound
section Series
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]
#print axioms diagDeriv_apply
#print axioms hasFDerivAt_diag
#print axioms norm_diagDeriv_apply_le
#print axioms diagDeriv_zero_apply
#print axioms diagDeriv_sub_zero_le
#print axioms summable_deriv_majorant
variable [CompleteSpace W]
#print axioms hasSum_fderiv_series
#print axioms second_diff_series
#print axioms second_diff_C
#print axioms second_diff_power_series
end Series
#print axioms curv_scalar_factor_sharp
section Polarization
#print axioms one_direction_not_enough
end Polarization
section Prod
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A]
#print axioms mulMap_apply
#print axioms norm_mulMap_le
#print axioms mulTerm_diag
#print axioms norm_mulTerm_le
#print axioms mulSeries_diag
#print axioms norm_mulSeries_le
end Prod
section Maj
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms norm_diag_le
#print axioms hasMaj_add
#print axioms hasMaj_const
#print axioms cauchy_nonneg
#print axioms cauchy_mul_pow
#print axioms hasSum_cauchy
#print axioms hasMaj_mul
#print axioms hasMaj_tsum
#print axioms hasMaj_smul
#print axioms hasMaj_mono
#print axioms cpow_nonneg
#print axioms hasSum_cpow
#print axioms hasMaj_pow
#print axioms expMaj_summable
#print axioms hasSum_expMaj
#print axioms hasMaj_exp
#print axioms second_diff_maj
end Maj
section Inv
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms hasMaj_inv_affine
end Inv
section Lift
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms hasMaj_algebraMap
end Lift
section Implicit
open scoped ENNReal
#print axioms wE_sh
#print axioms wE_one
#print axioms wE_cE
#print axioms wE_cp
#print axioms wE_TE
#print axioms cE_mono
#print axioms cpE_mono
#print axioms shE_mono
#print axioms TE_mono
#print axioms iSup_mul_iSup_mono
#print axioms tsum_iSup_mono
#print axioms cE_supS
#print axioms cpE_supS
#print axioms TE_supS
#print axioms iterE_mono
#print axioms wE_zero
#print axioms wE_supS_le
#print axioms implicit_series
end Implicit
end DSS.NKMajorant

-- NKHypCurv2
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv2
open Metric Set DSS.NKHypCurv
section Reach
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hcurv_of_majorant
end Reach
end DSS.NKHypCurv2

