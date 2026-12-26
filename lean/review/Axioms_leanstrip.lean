import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone
import DSS.StripStep2

/-!
Axioms of the #1329 leanstrip library (proof/FORMAL.md rows 79 to 81: `DSS/StripMap.lean`, `DSS/StripBoundary.lean`, `DSS/StripLemma1.lean`, `DSS/StripStep2.lean`, `DSS/StripStep2b.lean`, `DSS/StripCone.lean`),
every theorem and lemma (131). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanstrip.lean

Every theorem must print only propext, Classical.choice, Quot.sound (no native_decide, no new axiom).
-/

#print axioms DSS.Strip.Dset_subset_Hbar
#print axioms DSS.Strip.Fre_continuousAt
#print axioms DSS.Strip.Fre_hasDerivAt
#print axioms DSS.Strip.Fre_nonneg
#print axioms DSS.Strip.Fre_one
#print axioms DSS.Strip.Fre_strictAntiOn_Iio
#print axioms DSS.Strip.Fre_strictAntiOn_Ioc
#print axioms DSS.Strip.Fre_strictMonoOn_Ici
#print axioms DSS.Strip.Fre_strictMonoOn_Ioo
#print axioms DSS.Strip.Ic_pos
#print axioms DSS.Strip.TB_coe
#print axioms DSS.Strip.Top_bound
#print axioms DSS.Strip.Top_continuous
#print axioms DSS.Strip.Top_eq_integral
#print axioms DSS.Strip.Top_holo
#print axioms DSS.Strip.Top_integrable
#print axioms DSS.Strip.Top_integrand_continuous
#print axioms DSS.Strip.Top_lip
#print axioms DSS.Strip.Ufun_continuousOn
#print axioms DSS.Strip.Ufun_deriv
#print axioms DSS.Strip.Ufun_range
#print axioms DSS.Strip.Ufun_strictAnti
#print axioms DSS.Strip.Ufun_tendsto_left
#print axioms DSS.Strip.Ufun_tendsto_pi
#print axioms DSS.Strip.Ufun_tendsto_right
#print axioms DSS.Strip.Ufun_tendsto_zero
#print axioms DSS.Strip.Ufun_zero_neg
#print axioms DSS.Strip.Wlo_ai_bound
#print axioms DSS.Strip.Wlo_dense
#print axioms DSS.Strip.Wlo_interior
#print axioms DSS.Strip.Wlo_invariant
#print axioms DSS.Strip.Wlo_mem
#print axioms DSS.Strip.Wup_ai_bound
#print axioms DSS.Strip.Wup_dense
#print axioms DSS.Strip.Wup_interior
#print axioms DSS.Strip.Wup_invariant
#print axioms DSS.Strip.Wup_mem
#print axioms DSS.Strip.Z_injOn
#print axioms DSS.Strip.Zlo_eq_Zst
#print axioms DSS.Strip.Zlo_hasDerivAt
#print axioms DSS.Strip.Zlo_ne_one
#print axioms DSS.Strip.Zlo_package
#print axioms DSS.Strip.Zst_hasDerivAt
#print axioms DSS.Strip.Zst_package
#print axioms DSS.Strip.Zup_eq_Zst
#print axioms DSS.Strip.Zup_hasDerivAt
#print axioms DSS.Strip.Zup_ne_one
#print axioms DSS.Strip.Zup_package
#print axioms DSS.Strip.ai_bound_lo
#print axioms DSS.Strip.ai_bound_st
#print axioms DSS.Strip.ai_bound_up
#print axioms DSS.Strip.ai_continuousOn
#print axioms DSS.Strip.ai_differentiableOn
#print axioms DSS.Strip.ai_of_bound
#print axioms DSS.Strip.ai_real
#print axioms DSS.Strip.approach_im
#print axioms DSS.Strip.approach_le
#print axioms DSS.Strip.approach_pos
#print axioms DSS.Strip.approach_tendsto
#print axioms DSS.Strip.ball_no_slit
#print axioms DSS.Strip.ball_no_zero
#print axioms DSS.Strip.ball_slit_side
#print axioms DSS.Strip.bfun_conj
#print axioms DSS.Strip.bfun_continuous
#print axioms DSS.Strip.bfun_differentiableOn
#print axioms DSS.Strip.bot_preimage
#print axioms DSS.Strip.boundary_values
#print axioms DSS.Strip.coneRadius_pos
#print axioms DSS.Strip.cone_re_le
#print axioms DSS.Strip.cone_transport
#print axioms DSS.Strip.cot_key
#print axioms DSS.Strip.exists_boundary_preimage
#print axioms DSS.Strip.geom
#print axioms DSS.Strip.geom_inv
#print axioms DSS.Strip.interior_invariant
#print axioms DSS.Strip.inv_continuousOn
#print axioms DSS.Strip.inv_package
#print axioms DSS.Strip.kappa_eq
#print axioms DSS.Strip.lemma1_lo
#print axioms DSS.Strip.lemma1_pkg
#print axioms DSS.Strip.lemma1_st
#print axioms DSS.Strip.lemma1_up
#print axioms DSS.Strip.log_continuousWithinAt
#print axioms DSS.Strip.norm_le_of_approach
#print axioms DSS.Strip.not_mem_strip
#print axioms DSS.Strip.ode_to_integral
#print axioms DSS.Strip.omegaML_compact_preimage
#print axioms DSS.Strip.omegaML_continuousOn
#print axioms DSS.Strip.omegaML_deriv_ne
#print axioms DSS.Strip.omegaML_hasDerivAt
#print axioms DSS.Strip.omegaML_im
#print axioms DSS.Strip.omegaML_im_bot
#print axioms DSS.Strip.omegaML_im_real
#print axioms DSS.Strip.omegaML_im_sign
#print axioms DSS.Strip.omegaML_im_slit
#print axioms DSS.Strip.omegaML_im_top
#print axioms DSS.Strip.omegaML_image
#print axioms DSS.Strip.omegaML_injOn
#print axioms DSS.Strip.omegaML_injOn_Dset
#print axioms DSS.Strip.omegaML_inverse
#print axioms DSS.Strip.omegaML_one
#print axioms DSS.Strip.omegaML_preimage_bound
#print axioms DSS.Strip.omegaML_re
#print axioms DSS.Strip.omegaML_re_general
#print axioms DSS.Strip.omegaML_re_real
#print axioms DSS.Strip.omega_eq_note
#print axioms DSS.Strip.omega_hasDerivAt
#print axioms DSS.Strip.omega_image
#print axioms DSS.Strip.omega_injOn
#print axioms DSS.Strip.omega_inverse
#print axioms DSS.Strip.param_integral_differentiableOn
#print axioms DSS.Strip.param_integral_hasDerivAt
#print axioms DSS.Strip.param_integral_ode
#print axioms DSS.Strip.real_classify
#print axioms DSS.Strip.real_inj
#print axioms DSS.Strip.real_value_not_in_strip
#print axioms DSS.Strip.shW_continuous_t
#print axioms DSS.Strip.shW_continuous_ω
#print axioms DSS.Strip.slit_down_preimage
#print axioms DSS.Strip.slit_up_preimage
#print axioms DSS.Strip.step2_fixed
#print axioms DSS.Strip.step2_holomorphic
#print axioms DSS.Strip.step2_lower
#print axioms DSS.Strip.step2_ode
#print axioms DSS.Strip.step2_ode_unique
#print axioms DSS.Strip.step2_real
#print axioms DSS.Strip.step2_upper
#print axioms DSS.Strip.step3_link
#print axioms DSS.Strip.stripSet_isOpen
#print axioms DSS.Strip.top_preimage
#print axioms DSS.Strip.upper_mem_Hbar
