import DSS.NKMajorantFix
import DSS.NKMajorantGrow
import DSS.NKHypCurv3
import DSS.NKMajorantCalc
import DSS.NKMajorantSlope
import DSS.NKHypCurv4

/-!
Axioms of the theorems of `DSS/NKMajorantFix.lean`, `DSS/NKMajorantGrow.lean`, `DSS/NKHypCurv3.lean`, `DSS/NKMajorantCalc.lean`, `DSS/NKMajorantSlope.lean`, `DSS/NKHypCurv4.lean` (#1329, leancurv3, proof/FORMAL.md rows 123 to 136). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leancurv3.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leancurv3.py` from the sources.
-/

-- NKMajorantFix
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantFix
open Finset DSS.NKMajorant
open scoped ENNReal
section Main
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms fmaj_id
#print axioms fmaj_const
#print axioms re_summable
#print axioms norm_le_of_hasMaj
#print axioms fixed_point_majorant
end Main
end DSS.NKMajorantFix

-- NKMajorantGrow
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantGrow
open DSS.NKMajorant PowerSeries
open scoped ENNReal NNReal
section Ev
variable {R : Type*} [CommSemiring R]
end Ev
#print axioms ev2_eq
#print axioms ev2_cs
#print axioms ev2_tV
#print axioms ev2_dV
#print axioms ev2_geom
#print axioms ev2_xm
#print axioms stepPoly_map
#print axioms w_inv_mul_lt
#print axioms growStep_real
#print axioms growStep_eq
#print axioms grow_step_series
#print axioms grow_test_hyp
#print axioms grow_least_solution
end DSS.NKMajorantGrow

-- NKHypCurv3
set_option linter.unusedSectionVars false
namespace DSS.NKHypCurv3
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKAlgebra Finset
open scoped ENNReal NNReal
section Rules
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms hasMaj_clm
#print axioms hasMaj_clm_self
#print axioms hasMaj_tight0
#print axioms hasMaj_linear
#print axioms cpow_delta
#print axioms cauchy_delta
#print axioms hasMaj_opfam
end Rules
section Ops
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_Tk_le
#print axioms hasSum_Tfam
#print axioms coef_Tfam
#print axioms re_add_ne
#print axioms den_ne
#print axioms Aop_split
#print axioms Bop_split
end Ops
section Series
variable {e : ℕ → ℝ} {t : ℝ}
#print axioms cSer_sum
#print axioms cSer_zero_ge
#print axioms ySer_sum
#print axioms vSer_sum
#print axioms zSer_sum
#print axioms gSer_sum
#print axioms kSer_sum
end Series
section Chain
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms hasMaj_Tfam
#print axioms cOf_add
#print axioms hasMaj_cfun
#print axioms hasMaj_congr
#print axioms hasMaj_yfun
#print axioms hasMaj_zfun
#print axioms hasMaj_gfun
#print axioms hasMaj_kfun
end Chain
section Field
variable {ρ : ℝ} [Fact (0 < ρ)] {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms fieldD_fix
#print axioms field_majorant
end Field
section Arith
#print axioms cauchy_zero
#print axioms curvSer_zero
#print axioms curvSer_sum_le
end Arith
section Assembly
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
#print axioms norm_omegaL_le
#print axioms norm_yL_le
end Assembly
section Main
variable {ρ : ℝ} [Fact (0 < ρ)]
open DSS.NKHypCurv
#print axioms hasMaj_gK
end Main
section Final
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hcurv_of_nodes3
end Final
end DSS.NKHypCurv3

-- NKMajorantCalc
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantCalc
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKAlgebra PowerSeries Finset Filter Topology
open scoped ENNReal NNReal
section Basics
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms cauchy_coeff
#print axioms OkP.add
#print axioms OkP.mul
end Basics
section Rules
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms HasMajP.nonneg
#print axioms hmP_mono
#print axioms hmP_congr
#print axioms hmP_add
#print axioms hmP_mul
#print axioms hmP_const
#print axioms hmP_clm
#print axioms OkP.C
#print axioms OkP.sub_le
end Rules
section Blocks
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]
#print axioms okP_sub_of_hm
#print axioms blk_const
#print axioms blk_lin
#print axioms blk_id
#print axioms blk_add
#print axioms blk_clm
end Blocks
section Mul
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms blk_mul
end Mul
section Op
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hasMaj_drop0
end Op
section Op2
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms Tfam_zero
#print axioms okP_kone
#print axioms blk_op
end Op2
section Exp
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms cpow_coeff
#print axioms OkP.pow
#print axioms hmP_pow_sub
end Exp
section Exp2
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms exp_sub_one_hasSum
#print axioms xm_row
#print axioms xm_double
end Exp2
section Exp3
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms xm_col
#print axioms coeff_xmP
#print axioms okP_xmP
#print axioms hmP_exp_sub
end Exp3
section BlkExp
variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]
#print axioms xmP_zero
#print axioms blk_exp
end BlkExp
section Field
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms uMulC_apply
#print axioms norm_uMulC_le
#print axioms norm_Ldop_le
end Field
section Tree
#print axioms norm_smul_id_le
#print axioms blk_congr
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms blk_Ffun
end Tree
section Sums
#print axioms sumHom_apply
end Sums
section Atoms
#print axioms okP_C_mem
#print axioms sum_C
#print axioms okP_X
#print axioms sum_X
#print axioms sum_kone
#print axioms sum_xmP
end Atoms
section SumTgt
variable {ρ : ℝ}
#print axioms sum_tgt
end SumTgt
section Unique
open FormalMultilinearSeries
#print axioms ps_ball
#print axioms ps_unique
end Unique
section Bridge
#print axioms wE_mono_t
end Bridge
section Bridge2
variable {ρ : ℝ}
#print axioms re_TE_sum
end Bridge2
section Bridge3
#print axioms re_TE_eq
end Bridge3
section Final
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms Phi_eq_Ffun
end Final
section FMajField
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_P0_le
#print axioms fmaj_field
end FMajField
end DSS.NKMajorantCalc

-- NKMajorantSlope
set_option linter.unusedSectionVars false
namespace DSS.NKMajorantSlope
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 PowerSeries Finset
open scoped ENNReal NNReal
section Images
#print axioms lowH_cs
#print axioms lowH_tV
#print axioms lowH_dV
#print axioms lowH_geom
#print axioms lowH_xm
end Images
section Low
#print axioms stepSeries_low
#print axioms stepPhi_10
#print axioms stepPhi_01
#print axioms stepPhi_10_eq
#print axioms stepPhi_01_eq
end Low
section Lower
#print axioms supS_iterE_fix
#print axioms fix_one_ge
end Lower
section Curv1
#print axioms cauchy_one
#print axioms cSer_one_ge
end Curv1
section Curv2
#print axioms curvSer_one_ge
end Curv2
section Slope
#print axioms stepPhi_10_real
#print axioms stepPhi_01_real
end Slope
section SlopeLe
#print axioms wE_supS_bound
#print axioms slope_le
end SlopeLe
end DSS.NKMajorantSlope

-- NKHypCurv4
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv4
section Final
open DSS.NKMajorant DSS.NKMajorantFix DSS.NKMajorantGrow DSS.NKHypCurv3 DSS.NKMajorantCalc DSS.NKMajorantSlope
open Metric Set DSS.NKHypCurv DSS.NKHypCurv2
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
open scoped NNReal
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms fix_of_ballContr
#print axioms hcurv_of_nodes4
end Final
end DSS.NKHypCurv4

#print axioms DSS.NKHypCurv3.instNormOneS
