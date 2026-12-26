import DSS.NKHypGrow

/-!
Axioms of the theorems of `DSS/NKHypGrow.lean` (#1329, leanhyp, proof/FORMAL.md rows 94 to 96). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanhyp.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
Made by `review/make_mustfail_leanhyp.py` from the sources.
-/

-- NKHypGrow
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypGrow
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Pair
variable {r σ : ℝ}
#print axioms bd_one
#print axioms Pair.upper
#print axioms Pair.of_bd
#print axioms Pair.mono
#print axioms Pair.refl
#print axioms Pair.add
#print axioms Pair.sub
#print axioms Pair.mul
#print axioms Pair.smul
#print axioms Bd.sum_range
#print axioms Bd.sum_mem
#print axioms bd_pow
#print axioms bd_exp_sub_one
end Pair
section Fields
variable {r σ : ℝ}
#print axioms Qg_real
#print axioms Z1g_real
#print axioms R1g_real
#print axioms Y1g_real
#print axioms pair_Id
#print axioms pair_c
#print axioms pair_W
#print axioms pair_Z
end Fields
section Program
end Program
section Step
variable {r σ : ℝ}
#print axioms norm_ofReal_le_self
#print axioms tp_nonneg
#print axioms grow_pairs
#print axioms grow_step
#print axioms grow_bounds
#print axioms tendsto_iterate_of_lip
#print axioms norm_tt_sub
#print axioms grow_real
#print axioms bop_mult_near
#print axioms bd_iff_norm
#print axioms FieldNorms.base
#print axioms ball_bounds
#print axioms res_bound
end Step
section Node
#print axioms nodeBd_of_numbers
#print axioms nodeBd_fixed
#print axioms nodeNums_of_node
#print axioms fieldContrE_of_lip'
#print axioms fieldContrE_node
end Node
section Tau
variable {r σ : ℝ}
#print axioms FieldNorms.toFieldBd
#print axioms tauFields_of_norms
#print axioms tauFieldsW_of_norms
end Tau
section Center
variable {r σ : ℝ}
#print axioms bd_yR_chebPoly_sub
#print axioms center_move_Y
#print axioms center_move_ω
#print axioms center_omega_real
end Center
section Cell
#print axioms cell_norms
end Cell
section Flds
#print axioms cell_key
#print axioms flds_of_nodes
#print axioms hF_of_nodes
end Flds
section Ellipse
#print axioms norm_Ell_lt
#print axioms norm_sub_of_mem_Ue
#print axioms cnums_ellipse
#print axioms ellipse_fields
#print axioms norm_rr_near
#print axioms norm_nuBC_le
#print axioms norm_AopC_near
#print axioms abs_re_ge_near
#print axioms norm_AderC_near
#print axioms norm_Bder_le_C
end Ellipse
section CenterC
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
#print axioms chebPolyC_fst
#print axioms chebPolyC_snd
#print axioms norm_chebPolyC_le
#print axioms norm_T_zero_le
#print axioms norm_chebPolyC_sub_le
#print axioms chebPolyC_gauge
end CenterC
section HopTSec
#print axioms norm_HopT_le
end HopTSec
section Hnum
#print axioms hnum_ellipse
end Hnum
section XACell
open DSS.NKWideDelta in
#print axioms norm_a_le_odd
#print axioms norm_a_cell
#print axioms xa_cell
end XACell
section XAColumns
#print axioms T_eval_ofReal
#print axioms colsum_move
end XAColumns
section XAnodes
#print axioms hXAcol_of_nodes
end XAnodes
section EllBox
#print axioms hC_hnum_of_numbers
#print axioms hC_hnum_of_data
end EllBox
section WX
#print axioms norm_XPoly_colY_le
end WX
section Sigma
#print axioms cell_sigma_at
end Sigma
section HW
#print axioms hW_of_nodes
end HW
section Capstone
#print axioms nodeBd_of_ok
#print axioms box_certificate_nodes
end Capstone
end DSS.NKHypGrow

