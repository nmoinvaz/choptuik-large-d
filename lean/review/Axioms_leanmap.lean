import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
Axioms of the map `F` of the certificate for every D ≥ 200 (proof/FORMAL.md rows 61 to 63; #1329):
`DSS/NKAlgebra.lean`, `NKOps.lean`, `NKMult.lean`, `NKMap.lean`, `NKVolterra.lean`, `NKFixed.lean`,
`NKField.lean`, `NKSpace.lean`, `NKCertLocal.lean`, `NKConcrete.lean`, `NKParity.lean`, `NKFinal.lean`,
`NKEval.lean`, `NKLemma1.lean`.
Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanmap.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanmap.py` from the sources.
-/

-- NKAlgebra
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open AddMonoidAlgebra UniformSpace
namespace Fin1
variable {w : Idx → ℝ}
#print axioms cf_mk
#print axioms mk_cf
#print axioms cf_single
#print axioms cf_injective
#print axioms ext
#print axioms cf_zero
#print axioms cf_add
#print axioms cf_neg
#print axioms cf_sub
#print axioms cf_smul
#print axioms single_mul_single
#print axioms one_eq
#print axioms cf_sum
#print axioms cf_mul
#print axioms single_add_index
#print axioms induction_linear
variable [Weight w]
#print axioms norm_def
#print axioms norm_eq_sum
#print axioms norm_nonneg'
#print axioms norm_single
#print axioms norm_add_le'
#print axioms norm_neg'
#print axioms eq_zero_of_norm
#print axioms norm_eq
#print axioms norm_smul'
#print axioms norm_mul_le'
#print axioms norm_one'
#print axioms coef_mul_le
#print axioms sum_le_norm
#print axioms coefF_apply
end Fin1
namespace Alg
variable {w : Idx → ℝ} [Weight w]
#print axioms ofFin_apply
#print axioms norm_ofFin
#print axioms denseRange_ofFin
#print axioms coef_coe
#print axioms induction_on
#print axioms sum_le_norm
#print axioms summable_coef
#print axioms tsum_le_norm
#print axioms norm_eq_tsum
#print axioms ext_coef
#print axioms coef_eq_zero_of_norm_eq_zero
end Alg
#print axioms wt_apply
end DSS.NKAlgebra

-- NKOps
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
variable {w : Idx → ℝ}
namespace Fin1
#print axioms single_zero'
#print axioms smul_single'
#print axioms opL_apply
#print axioms opL_single
#print axioms cf_opL
variable [Weight w]
#print axioms norm_opL_le
end Fin1
namespace Alg
variable [Weight w]
#print axioms opA_coe
#print axioms norm_opA_le
#print axioms opNorm_opA_le
#print axioms coef_opA_of_unique
#print axioms coef_opA_of_zero
#print axioms opA_add_t
#print axioms opA_smul_t
end Alg
section Diag
variable [Weight w]
#print axioms coef_diagA
#print axioms norm_diagA_le
#print axioms diagA_add
#print axioms diagA_smul
#print axioms diagCLM_apply
end Diag
end DSS.NKAlgebra

-- NKMult
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Asymptotics
open scoped Classical
#print axioms Kc_ge_two
#print axioms den_re
#print axioms den_re_dummy
#print axioms den_im
#print axioms abs_mu_re_le
#print axioms le_Kc_mul_norm
#print axioms norm_rrf_le
#print axioms norm_ggf_le
#print axioms rr_apply
#print axioms gg_apply
#print axioms norm_rr_le
#print axioms norm_gg_le
#print axioms den_eq_zero_iff
#print axioms rrf_sub
#print axioms continuousAt_Kc
#print axioms hasDerivAt_rr
end DSS.NKAlgebra

-- NKMap
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Asymptotics
section Ops
variable (ρ : ℝ) (k : ℕ) [Fact (0 < ρ)]
#print axioms wt_succ
#print axioms wt_pred
#print axioms tI_bound
#print axioms tS_bound
#print axioms coef_integ
#print axioms coef_integ_zero
#print axioms coef_shiftDown
#print axioms aA_nonneg
#print axioms aB_nonneg
#print axioms nuB_apply
#print axioms coef_Aop
#print axioms coef_Bop
#print axioms coef_Hop
#print axioms norm_Hop_le
#print axioms norm_integ_le
#print axioms norm_shiftDown_le
#print axioms norm_rrf_le_one
#print axioms norm_rr_le_one
#print axioms norm_nuB_le
#print axioms norm_Aop_real_le
#print axioms norm_Bop_real_le
#print axioms hasDerivAt_Aop
#print axioms hasDerivAt_Bop
end Ops
section Field
variable (ρ : ℝ) [Fact (0 < ρ)]
#print axioms Efix_eq_choose
#print axioms Efix_spec
#print axioms Efix_eq
#print axioms Hop_zero
#print axioms Phi_zero
#print axioms existsUnique_zero
#print axioms Efix_zero
#print axioms hasFDerivAt_Fgen
#print axioms Fmap_zero
#print axioms hasFDerivAt_Fmap_zero
end Field
end DSS.NKAlgebra

-- NKVolterra
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms Van.zero_order
#print axioms Van.add
#print axioms Van.sub
#print axioms Van.smul
#print axioms Van.mono
#print axioms van_closed
#print axioms tU_bound
#print axioms uEl_mul
#print axioms coef_uMul_succ
#print axioms coef_uMul_zero
#print axioms Van.uMul
#print axioms Van.shiftDown
#print axioms Van.integ
#print axioms Van.diagA
#print axioms Van.Bop
#print axioms Van.eq_mul
#print axioms van_pow_mul
#print axioms Van.mul
#print axioms Van.uEl_mul
#print axioms van_all
#print axioms Van.exp_sub
#print axioms Van.Phi_sub
#print axioms Phi_unique
#print axioms existsUnique_of_exists
end DSS.NKAlgebra

-- NKFixed
namespace DSS.NKFixed
open Filter Topology Metric Asymptotics
variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℂ P]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
#print axioms hasFDerivAt_fixedPoint
end DSS.NKFixed

-- NKField
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms differentiableAt_PhiJ
#print axioms exists_fix_of_contr
#print axioms Efix_mem
#print axioms Efix_at
#print axioms hasFDerivAt_Efix
#print axioms hBdd_apply
#print axioms continuousOn_e1
#print axioms continuousOn_hBdd
#print axioms norm_hBdd_le
#print axioms continuousOn_Hop
#print axioms continuousOn_Hop_comp
#print axioms continuousOn_Phi
#print axioms continuous_nuB
#print axioms continuous_Aop
#print axioms continuous_cOf
#print axioms continuous_Gof
#print axioms continuousWithinAt_Efix_e
#print axioms hasFDerivAt_Fmap
#print axioms continuousWithinAt_Fmap_e
end DSS.NKAlgebra

-- NKSpace
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
section Sub
variable {𝕜 : Type*} [NontriviallyNormedField 𝕜] {X : Type*} [NormedAddCommGroup X] [NormedSpace 𝕜 X]
#print axioms fderiv_mem_of_maps
#print axioms hasFDerivAt_subtype
end Sub
variable (ρ : ℝ) [Fact (0 < ρ)]
#print axioms norm_XP
#print axioms hasFDerivAt_Fx
#print axioms isClosed_Xodd
end DSS.NKAlgebra

-- NKCertLocal
namespace DSS.NKCertificate
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored
section Box'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
variable {α : Type*} [TopologicalSpace α]
variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}
#print axioms box_branch'
end Box'
section Cert'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
#print axioms certificate'
end Cert'
end DSS.NKCertificate

-- NKConcrete
namespace DSS.NKConcrete
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hasFDerivAt_Fodd
#print axioms continuousWithinAt_Fodd
#print axioms BoxHyp.boxEncl
#print axioms BoxHyp.local_cont
#print axioms certificate_concrete
end DSS.NKConcrete

-- NKParity
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms sgnB_apply
#print axioms sgn_add
#print axioms coef_sigma
#print axioms sigma_sigma
#print axioms sigma_coe
#print axioms opL_sgn_mul
#print axioms sigma_mul
#print axioms sigma_one
#print axioms sigma_exp
#print axioms sigma_diagA
#print axioms sigma_integ
#print axioms sigma_shiftDown
#print axioms sigma_Bop
#print axioms sigma_Aop
#print axioms sigma_Hop
#print axioms sigma_uEl
#print axioms sigma_cOf
#print axioms sigma_Wof
#print axioms sigma_Zof
#print axioms sigma_Pof
#print axioms sigma_Phi
#print axioms Phi_neg
#print axioms sigma_Efix
#print axioms odd_of_sigma
#print axioms sigma_of_odd
#print axioms parityPres
end DSS.NKAlgebra

-- NKFinal
namespace DSS.NKFinal
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
  DSS.NKConcrete
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms certificate_final
#print axioms hasFDerivAt_Fodd_zero
#print axioms certificate_inf_final
end DSS.NKFinal

-- NKEval
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms chi_add
#print axioms chi_zero
#print axioms norm_exp_I
#print axioms norm_chi
#print axioms norm_chi_le
#print axioms summable_chi
#print axioms summable_norm_chi
#print axioms norm_evT_le
#print axioms evCLM_apply
#print axioms EvF_add
#print axioms EvF_single
#print axioms EvF_mul
#print axioms evT_coe
#print axioms evT_mul
#print axioms evT_one
#print axioms evT_exp
#print axioms evT_U
#print axioms jpow_bound
#print axioms hasDerivAt_ev_u
#print axioms hasDerivAt_ev_θ
end DSS.NKAlgebra

-- NKLemma1
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms summable_dj
#print axioms summable_j
#print axioms u_mul_deriv
#print axioms tsum_lin
#print axioms gen0
#print axioms norm_den_ge
#print axioms gen
#print axioms tsum_shift
#print axioms hasDerivAt_ev_integ
#print axioms evT_half_period
#print axioms evT_period
#print axioms den_ne
#print axioms evT_add'
#print axioms evT_sub'
#print axioms evT_smul'
#print axioms lemma1
#print axioms lemma1_of_zero
end DSS.NKAlgebra

-- instances and the generated ext_iff
#print axioms DSS.NKAlgebra.Fin1.ext_iff
#print axioms DSS.NKAlgebra.Fin1.instNormOneClass
#print axioms DSS.NKAlgebra.instCompleteSpaceEOdd
#print axioms DSS.NKAlgebra.weight_wt
