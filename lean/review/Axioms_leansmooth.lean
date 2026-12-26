import DSS.NKSmoothFin
import DSS.NKSmoothJoint
import DSS.NKBoxArith
import DSS.NKColumns
import DSS.NKIdFin
import DSS.NKRot
import DSS.NKEfixIFT
import DSS.NKFinalSmooth

/-!
Axioms of the theorems of `DSS/NKSmoothFin.lean`, `DSS/NKSmoothJoint.lean`, `DSS/NKBoxArith.lean`, `DSS/NKColumns.lean`, `DSS/NKIdFin.lean`, `DSS/NKRot.lean`, `DSS/NKEfixIFT.lean`, `DSS/NKFinalSmooth.lean` (#1329, leansmooth, proof/FORMAL.md rows 73 to 75). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leansmooth.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leansmooth.py` from the sources.
-/

-- NKSmoothFin
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
section Radius
variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]
#print axioms wt_radius_le
#print axioms coef_embR
#print axioms embR_smul
#print axioms embR_integ
#print axioms embR_Bop
#print axioms embR_exp
#print axioms embR_cOf
end Radius
section WFin
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms wfin_mono
#print axioms wfin_zero_of_le
#print axioms wfin_iff
variable {s : ℝ} [Fact (0 < s)]
#print axioms wfin_fields
end WFin
section Gain
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms exists_geom_bound
#print axioms wfin_gain
end Gain
section Zero
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms midpoint_lt
#print axioms wfin_one
#print axioms regFin_of_zero
#print axioms regFields_of_zero
#print axioms efixReg_zero
#print axioms regFin_of_zero_inf
end Zero
end DSS.NKAlgebra

-- NKSmoothJoint
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology UniformSpace Metric
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
section Lam
variable {s : ℝ} [Fact (0 < s)]
#print axioms wt_s_apply
#print axioms summable_mu
#print axioms tsum_mu_norm_le
#print axioms lamR_apply
#print axioms norm_lamR_le
end Lam
section Generic
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]
#print axioms contDiffOn_powerSeries
end Generic
section Eval
variable {s : ℝ} [Fact (0 < s)]
#print axioms norm_lamR_mul_le
#print axioms contDiffOn_dual
#print axioms dual_series_apply
end Eval
section Curve
variable {s : ℝ} [Fact (0 < s)]
#print axioms norm_delta
#print axioms coef_delta
#print axioms norm_rotC
#print axioms summable_curve
#print axioms coef_curveG
#print axioms contDiff_rotC
#print axioms norm_iteratedFDeriv_rotC
#print axioms contDiff_curveG_N
#print axioms contDiff_curveG
end Curve
section Final
variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]
#print axioms contDiffOn_series
#print axioms contDiffOn_evT
#print axioms contDiffOn_evT_re
end Final
section Solution
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms smooth_realSolution
#print axioms smooth_realSolution_inf
end Solution
end DSS.NKAlgebra

-- NKBoxArith
set_option linter.unusedSectionVars false
namespace DSS.NKBoxArith
open DSS.NKNodes DSS.NKCheb DSS.NKAlgebra
#print axioms cosSeed_le
#print axioms cosLow_le
#print axioms ezFactor_ge
#print axioms box_bound
#print axioms exp_le_inv
#print axioms qb_le_rat
#print axioms qb_le_box
end DSS.NKBoxArith

-- NKColumns
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology UniformSpace
section Columns
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hasSum_single_coef
#print axioms single_eq_smul
#print axioms norm_colY
#print axioms norm_colW
#print axioms symm_single
#print axioms coe_colY'
#print axioms opNorm_le_columns
#print axioms opNorm_le_columns_scaled
#print axioms contr_of_columns
end Columns
end DSS.NKAlgebra

-- NKIdFin
set_option linter.unusedSectionVars false
namespace DSS.NKIdFin
open DSS.NKCert DSS.NKCenters Polynomial.Chebyshev
section Rank
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
#print axioms finRank_zero
#print axioms finRank_add
#print axioms finRank_neg
#print axioms finRank_sum
#print axioms real_smul_apply
#print axioms finRank_real_smul
#print axioms finRank_of_form
#print axioms idPlusFinRank_chebPoly
#print axioms idPlusFinRank_of_lists
end Rank
end DSS.NKIdFin

-- NKRot
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology UniformSpace
section Rot
variable {s : ℝ} [Fact (0 < s)]
#print axioms chr_add
#print axioms chr_zero
#print axioms norm_chr
#print axioms chr_ne_zero
#print axioms chr_succ
namespace Fin1
#print axioms cf_rot
#print axioms rot_single
#print axioms rot_add
#print axioms rot_zero
#print axioms rot_one
#print axioms rot_mul
#print axioms norm_rot
end Fin1
#print axioms continuous_rotRH
#print axioms rotS_coe
#print axioms continuous_rotS
#print axioms coef_rotS
#print axioms rotS_zero
#print axioms rotS_add
#print axioms norm_rotS
#print axioms rotS_smul
#print axioms rotS_integ
#print axioms rotS_Bop
#print axioms rotS_Hop
#print axioms rotS_exp
#print axioms rotS_uEl
#print axioms rotS_cOf
#print axioms rotS_Wof
#print axioms rotS_Zof
#print axioms rotS_Pof
#print axioms rotS_Phi
end Rot
section Curve
variable {s : ℝ} [Fact (0 < s)]
#print axioms rotS_eq_curveG
#print axioms contDiff_rotS_curve
#print axioms continuous_rotS_curve
#print axioms moment_of_contDiffAt
#print axioms one_add_pow_le
#print axioms wfin_of_moment
end Curve
end DSS.NKAlgebra

-- NKEfixIFT
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Filter Topology
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
section Abstract
variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [CompleteSpace X]
#print axioms fixedpoint_graph
end Abstract
section Phi
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms contDiff_exp_S
#print axioms contDiff_Phi
#print axioms norm_fderiv_Phi_le
end Phi
section Transfer
variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]
#print axioms embR_uEl
#print axioms embR_Hop
#print axioms embR_Wof
#print axioms embR_Zof
#print axioms embR_Pof
#print axioms embR_Phi
#print axioms norm_embR_le
#print axioms qb_zero_mono
#print axioms wfin_mono_k
#print axioms wfin_embR
#print axioms efixReg_of_contraction
#print axioms qb_point_lt_one
end Transfer
section Final
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms regFin_of_zero_q
#print axioms smooth_realSolution_q
#print axioms zero_q_of_numbers
end Final
end DSS.NKAlgebra

-- NKFinalSmooth
set_option linter.unusedSectionVars false
namespace DSS.NKFinalSmooth
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKCenters DSS.NKCenterData
local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms one_div_le_norm_Bop
#print axioms boxHypN_smooth
#print axioms certificate_real_smooth
#print axioms certificate_poly_numbers_smooth
end DSS.NKFinalSmooth

