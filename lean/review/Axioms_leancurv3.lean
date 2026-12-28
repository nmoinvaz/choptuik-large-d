import DSS.NKMajorantFix
import DSS.NKMajorantGrow
import DSS.NKHypCurv3

/-!
Axioms of the theorems of `DSS/NKMajorantFix.lean`, `DSS/NKMajorantGrow.lean`, `DSS/NKHypCurv3.lean` (#1329, leancurv3, proof/FORMAL.md rows 123 to 130). Run from `lean/` after `lake build`:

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

