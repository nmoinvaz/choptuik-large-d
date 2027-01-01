import DSS.NKReal
import DSS.NKFieldWF
import DSS.NKCenterData
import DSS.NKCenters
import DSS.NKNodes
import DSS.NKSmooth
import DSS.NKCheb
import DSS.NKBern
import DSS.NKSzego
import DSS.NKBoxStep
import DSS.NKFinalReal

/-!
Axioms of the theorems of `DSS/NKReal.lean`, `NKFieldWF.lean`, `NKCenterData.lean`, `NKCenters.lean`, `NKNodes.lean`, `NKSmooth.lean`, `NKCheb.lean`, `NKBern.lean`, `NKSzego.lean`, `NKBoxStep.lean`, `NKFinalReal.lean`
(#1329, leanreal, proof/FORMAL.md rows 64 to 66). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanreal.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanreal.py` from the sources.
-/

-- NKReal
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex UniformSpace
#print axioms rf_rf
#print axioms rf_add
#print axioms rf_zero
variable {ρ : ℝ} [Fact (0 < ρ)]
namespace Fin1
#print axioms cf_refl
#print axioms refl_single
#print axioms refl_add
#print axioms refl_smul
#print axioms refl_zero
#print axioms refl_one
#print axioms refl_mul
#print axioms norm_refl
end Fin1
#print axioms continuous_reflRH
#print axioms tau_coe
#print axioms continuous_tau
#print axioms coef_tau
#print axioms tau_tau
#print axioms tau_smul
#print axioms norm_tau
#print axioms tau_diagA
#print axioms tau_integ
#print axioms tau_shiftDown
#print axioms tau_uEl
#print axioms tau_rr
#print axioms tau_nuB
#print axioms tau_hBdd
#print axioms aA_rf
#print axioms aB_rf
#print axioms tau_Aop
#print axioms tau_Bop
#print axioms tau_Hop
#print axioms tau_smul_real
#print axioms tau_half
#print axioms tau_exp
#print axioms tau_cOf
#print axioms tau_Wof
#print axioms tau_Zof
#print axioms tau_Gof
#print axioms tau_Pof
#print axioms tau_Phi
#print axioms exists_unique_refl
#print axioms tau_Efix
#print axioms reflP_reflP
#print axioms Fmap_reflP
#print axioms thetaX_reflX
#print axioms norm_reflX
#print axioms Fx_reflX
#print axioms reflX_mem_Xodd
#print axioms norm_reflOdd
#print axioms Fodd_reflOdd
#print axioms conj_chi
#print axioms conj_evT
#print axioms evT_real
#print axioms realSolution_of_fixed
end DSS.NKAlgebra
namespace DSS.NKReal
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms re_ne_zero_of_mem_ball
#print axioms boxHyp_realSolution
#print axioms certificate_real
end DSS.NKReal
namespace DSS.NKReal
open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete DSS.NKFinal
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms certificate_inf_real
end DSS.NKReal

-- NKFieldWF
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Metric Set Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_one_S
#print axioms norm_exp_le
#print axioms norm_exp_sub_one_le
#print axioms norm_exp_sub_exp_le
#print axioms norm_uEl_le
#print axioms norm_uEl_mul_le
#print axioms norm_real_smul
#print axioms e1_nonneg
#print axioms cOf_sub
#print axioms Wof_sub
#print axioms norm_Wof_sub_le
#print axioms Pof_sub
#print axioms Phi_inner_sub
#print axioms lip_Phi
#print axioms continuousAt_Phi_y
#print axioms fieldContrE_of_lip
end DSS.NKAlgebra
namespace DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_Bop_near
end DSS.NKAlgebra
namespace DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms e1_mono
#print axioms qb_mono
#print axioms norm_Wof_le
#print axioms norm_Zof_le
#print axioms norm_Pof_le
end DSS.NKAlgebra
namespace DSS.NKFieldWF
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKReal
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms fieldWF_of_numbers
end DSS.NKFieldWF

-- NKCenterData
namespace DSS.NKCenterData
open DSS.NKStored
#print axioms floor1
#print axioms floor2
#print axioms floor3
#print axioms floor4
#print axioms floor5
#print axioms omega_gap12
#print axioms control_gap12_not
#print axioms yBudget12_pos
#print axioms omega_gap23
#print axioms control_gap23_not
#print axioms yBudget23_pos
#print axioms omega_gap34
#print axioms control_gap34_not
#print axioms yBudget34_pos
#print axioms omega_gap45
#print axioms control_gap45_not
#print axioms yBudget45_pos
end DSS.NKCenterData

-- NKCenters
set_option linter.unusedSectionVars false
namespace DSS.NKCenters
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate Polynomial.Chebyshev
section Poly
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
#print axioms sOf_right
#print axioms sOf_left
#print axioms continuous_chebPoly
#print axioms chebPoly_right
#print axioms chebPoly_left
end Poly
section Parts
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms omegaR_apply
#print axioms omegaR_chebPoly
#print axioms dist_eq_parts
#print axioms omegaR_right
#print axioms omegaR_left
#print axioms omega_join
#print axioms floor_le
end Parts
end DSS.NKCenters
namespace DSS.NKCenters
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal Polynomial.Chebyshev
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms reflOdd_real_smul
#print axioms reflOdd_chebPoly
#print axioms join_le
#print axioms inf_zero_eq_branch
end DSS.NKCenters
namespace DSS.NKCenters
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal Polynomial.Chebyshev
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms box_r_lt_one
#print axioms gap_of_floor
#print axioms certificate_poly
end DSS.NKCenters

-- NKNodes
set_option linter.unusedSectionVars false
namespace DSS.NKNodes
open Polynomial.Chebyshev Finset
section Banach
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
#print axioms ez_banach
#print axioms nodes_to_box
#print axioms tail_bound
#print axioms nodes_to_box_series
end Banach
end DSS.NKNodes

-- NKSmooth
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
section Emb
variable {w w' : Idx → ℝ} [Weight w] [Weight w']
#print axioms Fin1.cf_idRH
#print axioms Fin1.norm_idRH_le
#print axioms Fin1.continuous_idRH
#print axioms Alg.emb_coe
#print axioms Alg.continuous_emb
#print axioms Alg.coef_emb
#print axioms Alg.norm_emb_le
end Emb
section OfCoeff
variable {w : Idx → ℝ} [Weight w]
#print axioms Alg.exists_ofCoeff
end OfCoeff
section Reg
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms wt_le
#print axioms coef_embK
#print axioms embK_smul
#print axioms embK_integ
#print axioms embK_Bop
#print axioms embK_exp
#print axioms embK_cK
#print axioms gain_bound
#print axioms reg_succ
#print axioms regAll_of_zero
#print axioms contDiff_ofReal'
#print axioms contDiff_cexp_real
#print axioms iteratedDeriv_cexp_real
#print axioms norm_cexp_I_mul
#print axioms contDiff_evT_theta
#print axioms fields_emb
#print axioms regAll_fields
#print axioms smooth_of_zero_inf
#print axioms smooth_of_realSolution_inf
end Reg
end DSS.NKAlgebra

-- NKCheb
set_option linter.unusedSectionVars false
namespace DSS.NKCheb
open Complex Metric Set MeasureTheory intervalIntegral
open scoped Real
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]
#print axioms ann_open
#print axioms ccoef_bound
#print axioms ccoef_bound_neg
#print axioms circleMap_zero_one
#print axioms psi_ccoef
#print axioms hasSum_fourier_scalar
#print axioms summable_geom_int
#print axioms unit_mem_ann
#print axioms exp_two_pi_I_mul
#print axioms psi_ccoef_neg
#print axioms ccoef_bound_int
#print axioms continuous_F_circle
#print axioms cheb_scalar
#print axioms acheb_bound
#print axioms summable_acheb
#print axioms chebCoeffs_of_analytic
#print axioms chebCoeffs_of_ellipse
#print axioms nodes_to_box_ellipse
end DSS.NKCheb

-- NKBern
set_option linter.unusedSectionVars false
namespace DSS.NKBern
open Complex Finset
open scoped Real
section Roots
variable (N : ℕ) [NeZero N]
#print axioms zeta_pow_N
#print axioms zeta_ne_zero
#print axioms omega_pow_N
#print axioms sum_omega_pow_of_not_dvd
#print axioms sum_omega_pow_N
#print axioms sum_omega_pow_two_N
#print axioms sum_omega_pow
end Roots
section Poly
#print axioms sum_mul_geom
#print axioms inv_sq_poly
end Poly
section Tj
variable (N : ℕ) [NeZero N]
#print axioms omega_inv_sq
#print axioms sum_T
end Tj
section Riesz
variable (d : ℕ) [NeZero d]
#print axioms neZero_two_mul
#print axioms omega_eq_exp
#print axioms sin_psi_pos
#print axioms one_sub_exp_sq
#print axioms wgt_eq
#print axioms zeta_pow_d
#print axioms omega_pow_d
#print axioms riesz_mono
#print axioms sum_wgt
#print axioms hasDerivAt_trig
#print axioms riesz_formula
#print axioms wgt_nonneg
#print axioms bernstein
#print axioms trig_coefOf
#print axioms trig_re
#print axioms hasDerivAt_tre
#print axioms bernstein_cos
end Riesz
section EZ
open DSS.NKNodes Polynomial.Chebyshev
#print axioms tre_eq_cpoly
#print axioms exists_node
#print axioms ehlichZellerWith_weak
end EZ
end DSS.NKBern

-- NKSzego
set_option linter.unusedSectionVars false
namespace DSS.NKSzego
open Complex Finset DSS.NKBern
open scoped Real
section Gen
variable (d : ℕ) [NeZero d]
#print axioms eta_pow_N
#print axioms eta_eq
#print axioms sum_eta_pow_of_not_dvd
#print axioms sum_eta_pow_N
#print axioms sum_eta_pow_two_N
#print axioms sum_eta_pow
end Gen
section Poly
#print axioms inv_sq_poly_gen
end Poly
section Tj
variable (d : ℕ) [NeZero d]
#print axioms eta_inv_sq
#print axioms sum_T_gen
end Tj
section Weights
variable (d : ℕ) [NeZero d]
#print axioms sin_half_pos
#print axioms gwt_nonneg
#print axioms lam_ne_one
#print axioms gwt_eq
#print axioms eta_pow_d
#print axioms riesz_szego_mono
#print axioms sum_gwt
#print axioms riesz_szego_formula
#print axioms szego_real
#print axioms szego_ineq
#print axioms arccos_lip
#print axioms ez_core
end Weights
section EZsharp
open DSS.NKNodes
#print axioms continuous_cpoly
#print axioms tre_neg
#print axioms ehlichZeller_sharp
end EZsharp
end DSS.NKSzego

-- NKBoxStep
namespace DSS.NKBoxStep
open DSS.NKNodes DSS.NKCheb
#print axioms nodes_to_box_weak
#print axioms nodes_to_box_sharp
end DSS.NKBoxStep

-- NKFinalReal
namespace DSS.NKFinalReal
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal DSS.NKCenters DSS.NKFieldWF
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms BoxHypN.toBoxHyp
#print axioms certificate_poly_numbers
end DSS.NKFinalReal

