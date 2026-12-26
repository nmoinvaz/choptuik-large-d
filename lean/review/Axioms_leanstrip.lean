import DSS.StripLemma1

/-!
Axioms of the #1329 leanstrip library (proof/FORMAL.md rows 79 to 81: `DSS/StripMap.lean`, `DSS/StripBoundary.lean`, `DSS/StripLemma1.lean`),
every theorem and lemma (77). Run from `lean/` after `lake build`:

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
#print axioms DSS.Strip.Ufun_continuousOn
#print axioms DSS.Strip.Ufun_deriv
#print axioms DSS.Strip.Ufun_range
#print axioms DSS.Strip.Ufun_strictAnti
#print axioms DSS.Strip.Ufun_tendsto_left
#print axioms DSS.Strip.Ufun_tendsto_pi
#print axioms DSS.Strip.Ufun_tendsto_right
#print axioms DSS.Strip.Ufun_tendsto_zero
#print axioms DSS.Strip.Ufun_zero_neg
#print axioms DSS.Strip.Zlo_eq_Zst
#print axioms DSS.Strip.Zlo_package
#print axioms DSS.Strip.Zst_package
#print axioms DSS.Strip.Zup_eq_Zst
#print axioms DSS.Strip.Zup_package
#print axioms DSS.Strip.approach_im
#print axioms DSS.Strip.approach_le
#print axioms DSS.Strip.approach_pos
#print axioms DSS.Strip.approach_tendsto
#print axioms DSS.Strip.ball_no_slit
#print axioms DSS.Strip.ball_no_zero
#print axioms DSS.Strip.ball_slit_side
#print axioms DSS.Strip.bot_preimage
#print axioms DSS.Strip.cot_key
#print axioms DSS.Strip.exists_boundary_preimage
#print axioms DSS.Strip.geom
#print axioms DSS.Strip.geom_inv
#print axioms DSS.Strip.inv_continuousOn
#print axioms DSS.Strip.inv_package
#print axioms DSS.Strip.kappa_eq
#print axioms DSS.Strip.lemma1_lo
#print axioms DSS.Strip.lemma1_pkg
#print axioms DSS.Strip.lemma1_st
#print axioms DSS.Strip.lemma1_up
#print axioms DSS.Strip.log_continuousWithinAt
#print axioms DSS.Strip.not_mem_strip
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
#print axioms DSS.Strip.real_classify
#print axioms DSS.Strip.real_inj
#print axioms DSS.Strip.real_value_not_in_strip
#print axioms DSS.Strip.slit_down_preimage
#print axioms DSS.Strip.slit_up_preimage
#print axioms DSS.Strip.stripSet_isOpen
#print axioms DSS.Strip.top_preimage
#print axioms DSS.Strip.upper_mem_Hbar
