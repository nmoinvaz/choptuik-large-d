import DSS.KoebeFinal
import DSS.KoebeStep3
import DSS.KoebeSharp

/-!
Axioms of the #1329 leankoebe library (proof/FORMAL.md rows 70 to 72: `DSS/ReflectionPrinciple.lean`,
`KoebeSqrt.lean`, `Koebe.lean`, `KoebeTopology.lean`, `KoebeFourier.lean`, `KoebeAreaPolar.lean`, `KoebeAreaVol.lean`,
`KoebeEllipse.lean`, `KoebeArea.lean`, `KoebeLemma1.lean`, `KoebeFinal.lean`, `KoebeStep3.lean`, `KoebeSharp.lean`),
every theorem and lemma (86). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leankoebe.lean

Every theorem must print only propext, Classical.choice, Quot.sound (no native_decide, no new axiom).
-/

#print axioms DSS.Koebe.Acf_continuousOn
#print axioms DSS.Koebe.Bcf_continuousOn
#print axioms DSS.Koebe.G_asymp
#print axioms DSS.Koebe.G_image_subset
#print axioms DSS.Koebe.G_lower
#print axioms DSS.Koebe.Gfun_hasDerivAt
#print axioms DSS.Koebe.Qc_continuousOn
#print axioms DSS.Koebe.Qc_eq
#print axioms DSS.Koebe.Qc_integral
#print axioms DSS.Koebe.Qc_re_le
#print axioms DSS.Koebe.Vset_norm
#print axioms DSS.Koebe.Vset_preconnected
#print axioms DSS.Koebe.annulus_image_disjoint
#print axioms DSS.Koebe.annulus_integral_Q
#print axioms DSS.Koebe.areaThm
#print axioms DSS.Koebe.area_ineq
#print axioms DSS.Koebe.area_limit_R
#print axioms DSS.Koebe.bieberbach_a2
#print axioms DSS.Koebe.bieberbach_a2_thm
#print axioms DSS.Koebe.circle_bound
#print axioms DSS.Koebe.circle_vanish_neg
#print axioms DSS.Koebe.circle_vanish_pos
#print axioms DSS.Koebe.cone_smooth_iff
#print axioms DSS.Koebe.cone_smooth_iff_ode
#print axioms DSS.Koebe.cone_smooth_of_real
#print axioms DSS.Koebe.control_area_attained
#print axioms DSS.Koebe.control_joukowski_injOn
#print axioms DSS.Koebe.control_koebe_sharp
#print axioms DSS.Koebe.control_lemma1_example
#print axioms DSS.Koebe.control_reflection_needs_real
#print axioms DSS.Koebe.det_mul_real
#print axioms DSS.Koebe.ellL_apply
#print axioms DSS.Koebe.ellL_det
#print axioms DSS.Koebe.ell_mfun
#print axioms DSS.Koebe.ellipse_volume
#print axioms DSS.Koebe.exists_sqrt
#print axioms DSS.Koebe.exp_int_integral
#print axioms DSS.Koebe.isClosed_image_of_proper
#print axioms DSS.Koebe.isOpen_image_of_injOn
#print axioms DSS.Koebe.kap_diff
#print axioms DSS.Koebe.koebe_distortion
#print axioms DSS.Koebe.koebe_distortion_dist_thm
#print axioms DSS.Koebe.koebe_distortion_thm
#print axioms DSS.Koebe.koebe_image_ball_thm
#print axioms DSS.Koebe.koebe_quarter
#print axioms DSS.Koebe.koebe_quarter_thm
#print axioms DSS.Koebe.lemma1_line
#print axioms DSS.Koebe.lemma1_line_thm
#print axioms DSS.Koebe.lemma1_open_side
#print axioms DSS.Koebe.lemma1_open_side_thm
#print axioms DSS.Koebe.lemma1_ratio_thm
#print axioms DSS.Koebe.mem_Vset
#print axioms DSS.Koebe.mfun_add
#print axioms DSS.Koebe.mfun_denom
#print axioms DSS.Koebe.mfun_ell
#print axioms DSS.Koebe.norm_le_mfun
#print axioms DSS.Koebe.norm_mfun_le
#print axioms DSS.Koebe.omission
#print axioms DSS.Koebe.outside_facts
#print axioms DSS.Koebe.phi_setup
#print axioms DSS.Koebe.polar_inner
#print axioms DSS.Koebe.polar_reduce
#print axioms DSS.Koebe.polar_symm_eq
#print axioms DSS.Koebe.preconnected_subset_image
#print axioms DSS.Koebe.radial_integral
#print axioms DSS.Koebe.real_mem_closure_upper
#print axioms DSS.Koebe.real_of_cone_smooth
#print axioms DSS.Koebe.real_of_ode
#print axioms DSS.Koebe.reflect_dist_le
#print axioms DSS.Koebe.taylor2
#print axioms DSS.Koebe.vol_image_eq
#print axioms DSS.Reflection.bd_lower
#print axioms DSS.Reflection.bd_split
#print axioms DSS.Reflection.bd_upper
#print axioms DSS.Reflection.ext_conservative
#print axioms DSS.Reflection.ext_continuousOn
#print axioms DSS.Reflection.ext_differentiableAt_lower
#print axioms DSS.Reflection.ext_differentiableAt_upper
#print axioms DSS.Reflection.ext_of_im_nonpos
#print axioms DSS.Reflection.rect_subset_of_mem
#print axioms DSS.Reflection.reflect_horizontal_down
#print axioms DSS.Reflection.reflect_horizontal_up
#print axioms DSS.Reflection.reflect_vertical_left
#print axioms DSS.Reflection.reflect_vertical_right
#print axioms DSS.Reflection.reflection_core
#print axioms DSS.Reflection.reflection_line
