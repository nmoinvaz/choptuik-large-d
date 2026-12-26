import DSS.NKWideWeights
import DSS.NKWideColumn
import DSS.NKWideDelta
import DSS.NKWideBound
import DSS.NKWideRefl
import DSS.NKWideContr
import DSS.NKWideTau
import DSS.NKWideTau2
import DSS.NKWideTau3
import DSS.NKWideTau4
import DSS.NKWideTau5
import DSS.NKWideTau6
import DSS.NKWideB
import DSS.NKWideOm
import DSS.NKWideTauOm
import DSS.NKWideTauNum

/-!
Axioms of the theorems of `DSS/NKWideWeights.lean`, `DSS/NKWideColumn.lean`, `DSS/NKWideDelta.lean`, `DSS/NKWideBound.lean`, `DSS/NKWideRefl.lean`, `DSS/NKWideContr.lean`, `DSS/NKWideTau.lean`, `DSS/NKWideTau2.lean`, `DSS/NKWideTau3.lean`, `DSS/NKWideTau4.lean`, `DSS/NKWideTau5.lean`, `DSS/NKWideTau6.lean`, `DSS/NKWideB.lean`, `DSS/NKWideOm.lean`, `DSS/NKWideTauOm.lean`, `DSS/NKWideTauNum.lean` (#1329, leanwide, proof/FORMAL.md rows 82 to 84). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanwide.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanwide.py` from the sources.
-/

-- NKWideWeights
set_option linter.unusedSectionVars false
namespace DSS.NKWide
open DSS.NKAlgebra Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Basic
variable {v v' : Idx → ℝ} {C C' : ℝ} {f g : S ρ}
#print axioms Bd.mono_C
#print axioms Bd.mono_v
#print axioms Bd.nonneg
#print axioms Bd.zero
#print axioms Bd.add
#print axioms Bd.neg
#print axioms Bd.sub
#print axioms Bd.smul
#print axioms Bd.of_tendsto
#print axioms bd_wt_iff
#print axioms Bd.of_le
#print axioms Bd.add_w
#print axioms Bd.sum_w
end Basic
section Weights
#print axioms uW_nonneg
#print axioms vW_nonneg
#print axioms uW_eq_vW
#print axioms vW_add
#print axioms uW_add
end Weights
section Mul
variable {u1 u2 v v1 v2 : Idx → ℝ}
#print axioms tendsto_trunc
#print axioms coef_trunc
#print axioms coef_trunc_mul
#print axioms sum_conv_le
#print axioms Bd.mul
end Mul
section Ops
variable {v v' : Idx → ℝ} {C : ℝ} {g : S ρ}
#print axioms Bd.of_inj
#print axioms Bd.diag
#print axioms Bd.integ
#print axioms B_coeff_le_real
#print axioms Bd.Bop_gen
#print axioms Bd.Bop
#print axioms Bd.zero_weight
#print axioms Bd.mul1
#print axioms Bd.scale
end Ops
section Centred
variable {r σ : ℝ} {m : ℤ} {C : ℝ} {g : S ρ}
#print axioms vW_succ
#print axioms Bd.integ_vW
#print axioms Bd.Bop_vW
#print axioms Bd.diag_vW
#print axioms Bd.tail
end Centred
end DSS.NKWide

-- NKWideColumn
set_option linter.unusedSectionVars false
namespace DSS.NKWideColumn
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hasDerivAt_cOf
#print axioms hasDerivAt_Phi_E
#print axioms D_E_apply
#print axioms bd_neumann
section Bounds
variable {r σ : ℝ} {μ₀ : ℤ}
#print axioms bd_half
#print axioms hBdd_le
#print axioms bd_Hop
#print axioms bd_dPhiE
#print axioms bd_dPhiY
#print axioms dE_bd
end Bounds
end DSS.NKWideColumn

-- NKWideDelta
set_option linter.unusedSectionVars false
namespace DSS.NKWideDelta
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms dn_pos
#print axioms dnB_pos
#print axioms norm_den
#print axioms norm_denB
#print axioms norm_a
#print axioms norm_b
#print axioms dn_ge_a
#print axioms dnB_ge_a
#print axioms dn_mono_j
#print axioms ab_le
section Delta
variable {r σ : ℝ} {μ₀ : ℤ}
#print axioms deltaG_eq
#print axioms bd_Id
#print axioms bd_T1
#print axioms bd_M
#print axioms bd_T2
#print axioms delta_bd
end Delta
end DSS.NKWideDelta

-- NKWideBound
set_option linter.unusedSectionVars false
namespace DSS.NKWideBound
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms mem_blockF
#print axioms omegaXw_nonneg
#print axioms normX_le
section Column
open DSS.NKConcrete
#print axioms column_eq
end Column
section Pointwise
open scoped Classical
#print axioms N0w_nonneg
#print axioms Newe_nonneg
#print axioms Few_nonneg
#print axioms Lw_nonneg
#print axioms near_abs
#print axioms dn_ge_xx
#print axioms Afc_nonneg
#print axioms norm_a_le_Af
#print axioms weight_decomp
#print axioms vW_zero
#print axioms N0w_le
#print axioms Few_le
#print axioms Lw_le
end Pointwise
section T2
#print axioms uW_zero
open scoped Classical in
#print axioms mid1_nonneg
#print axioms v_le_Af
#print axioms second_ge
#print axioms pathwise
#print axioms mid1_B
#print axioms bd_T2_near
#print axioms bd_T1_near
#print axioms bd_L
section Eterm
#print axioms two_j_le_dn
#print axioms le_rpow_div
#print axioms Newe_le_1
#print axioms Newe_le_2
#print axioms bd_Newe
end Eterm
end T2
section ColY
#print axioms bd_colY
end ColY
section Consts
#print axioms const_near
#print axioms const_sum
#print axioms const_e
#print axioms opB_nonneg
end Consts
section Main
open DSS.NKConcrete in
#print axioms wide_column
end Main
end DSS.NKWideBound

-- NKWideRefl
set_option linter.unusedSectionVars false
namespace DSS.NKWideRefl
open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideBound Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms reflR_apply
#print axioms dFodd_refl
#print axioms reflOdd_colY'
#print axioms reflOdd_colY
end DSS.NKWideRefl

-- NKWideContr
set_option linter.unusedSectionVars false
namespace DSS.NKWideContr
open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta DSS.NKWideBound DSS.NKWideRefl
  DSS.NKContrNumbers DSS.NKComplexE DSS.NKFinalSmooth
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms colV_refl
#print axioms norm_colV_neg
#print axioms wide_of_WideAt
#print axioms contr_of_near_high_wide_pos
end DSS.NKWideContr

-- NKWideTau
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKComplexE Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hc_real
#print axioms h_mem
#print axioms norm_coef_Dh
#print axioms norm_Dh_le
#print axioms Phi_eq_Q
#print axioms PhiT_real_eq
#print axioms bd_uEl
#print axioms bd_Q
#print axioms delta_E
end DSS.NKWideTau

-- NKWideTau2
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau2
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideTau DSS.NKComplexE
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms c_diff
#print axioms W_diff
#print axioms Z_diff
#print axioms G_diff
#print axioms P_diff
#print axioms norm_e1_smul_uEl_mul
#print axioms norm_one_add_le
#print axioms Y1_diff
#print axioms Z1_diff
#print axioms R1_diff
end DSS.NKWideTau2

-- NKWideTau3
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau3
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2 DSS.NKComplexE
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms norm_Id'_le
#print axioms norm_Bop_apply_le
#print axioms Id'_sub
#print axioms S_lin
#print axioms S_diff
#print axioms norm_HopT_le
#print axioms delta_d
#print axioms delta_diff
end DSS.NKWideTau3

-- NKWideTau4
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau4
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKComplexE DSS.NKComplexCol Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hasDerivAt_Q_E
#print axioms hasDerivAt_Q_Y
#print axioms PhiE_E_apply
#print axioms PhiE_Y_apply
#print axioms Sof_eq_add
#print axioms real_d_eq
section Tilde
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms differentiableAt_PhiE
#print axioms tilde_d
end Tilde
end DSS.NKWideTau4

-- NKWideTau5
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau5
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKComplexE DSS.NKComplexCol
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms bd_Sof
#print axioms tau_G
end DSS.NKWideTau5

-- NKWideTau6
set_option linter.unusedSectionVars false
namespace DSS.NKWideTau6
open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound DSS.NKContrNumbers Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms tau_col
end DSS.NKWideTau6

-- NKWideB
set_option linter.unusedSectionVars false
namespace DSS.NKWideB
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKComplexE DSS.NKComplexCol Filter Topology Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms PhiT_eq_Qc
#print axioms hasDerivAt_Qc_E
#print axioms hasDerivAt_Qc_Y
#print axioms PhiE_E_applyC
#print axioms PhiE_Y_applyC
#print axioms Sc_eq_add
#print axioms hasDerivAt_Gof
#print axioms fderiv_FJ_apply
section TildeC
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms tilde_d_c
#print axioms norm_coef_pair_le
#print axioms colT_bound
end TildeC
section Fcol
open DSS.NKColumnBound DSS.NKCheb
variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms fcol_bound
end Fcol
section Xh
open DSS.NKCheb Polynomial.Chebyshev
#print axioms T_joukowski
#print axioms pow_add_inv_le
#print axioms norm_T_le_ell
#print axioms norm_chebsum_le
end Xh
section ColY
open DSS.NKColumnBound DSS.NKCheb
variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms B_colY
end ColY
end DSS.NKWideB

-- NKWideOm
set_option linter.unusedSectionVars false
namespace DSS.NKWideOm
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideB DSS.NKComplexE DSS.NKComplexCol Filter Topology Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms coef_Bder
#print axioms norm_Bder_le
#print axioms hasDerivAt_Zof_om
#print axioms hasDerivAt_Qc_om
#print axioms AderC_real
#print axioms hasDerivAt_AopC
#print axioms hasDerivAt_Gof_om
section Real
#print axioms e_div_real
#print axioms Z1c_real
#print axioms R1c_real
#print axioms Y1c_real
#print axioms Qc_real
#print axioms Som_eq_add
#print axioms real_d_om
end Real
#print axioms fderiv_FJ_om
#print axioms PhiE_om_applyC
section TildeOm
variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms tilde_d_om
#print axioms lin_part_bound
#print axioms colTom_bound
end TildeOm
section FcolOm
open DSS.NKColumnBound DSS.NKCheb
variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}
#print axioms fcol_bound_om
end FcolOm
end DSS.NKWideOm

-- NKWideTauOm
set_option linter.unusedSectionVars false
namespace DSS.NKWideTauOm
open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideB DSS.NKWideOm DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound
  DSS.NKContrNumbers Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms delta_d_gen
#print axioms norm_coef_Bder_le
#print axioms bd_Bder
#print axioms D_om_apply
#print axioms dE_bd_om
#print axioms Som_real
#print axioms SomR_lin
#print axioms SomR_diff
#print axioms tau_Gom
#print axioms dFgen_om
#print axioms tau_colom
end DSS.NKWideTauOm

-- NKWideTauNum
set_option linter.unusedSectionVars false
namespace DSS.NKWideTauNum
open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideTau6 DSS.NKWideB DSS.NKWideOm DSS.NKWideTauOm DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKContrNumbers Metric Set
variable {ρ : ℝ} [Fact (0 < ρ)]
#print axioms hdn_colY
#print axioms norm_Bd_uW0
#print axioms tau_colY
#print axioms bd_SomR
#print axioms hdn_colW
#print axioms tau_colW
end DSS.NKWideTauNum

