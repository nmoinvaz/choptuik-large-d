import DSS

/-!
Axioms of the #1135 lemmas for row 14 of proof/FORMAL.md (Lemmas B8.1–B8.2 of proof/C_selection.md §11: Re Φ is
non-decreasing along the progressive paths P_x, the anti-Stokes curve and the Stokes line x > 1 on Σ⁺) and their
controls: every theorem and lemma of `DSS/LemmaB8.lean`. Run from `lean/` after `lake build`:

    lake env lean review/Axioms1135o.lean
-/

#print axioms DSS.LemmaB8.pol_re
#print axioms DSS.LemmaB8.pol_im
#print axioms DSS.LemmaB8.norm_pol
#print axioms DSS.LemmaB8.arg_pol
#print axioms DSS.LemmaB8.pol_norm_arg
#print axioms DSS.LemmaB8.Q_eq
#print axioms DSS.LemmaB8.re_Phi
#print axioms DSS.LemmaB8.re_Phi_pol
#print axioms DSS.LemmaB8.re_Phi_conj
#print axioms DSS.LemmaB8.Q_pos
#print axioms DSS.LemmaB8.one_le_Q
#print axioms DSS.LemmaB8.ray_mono
#print axioms DSS.LemmaB8.arc_anti
#print axioms DSS.LemmaB8.alpha_gt
#print axioms DSS.LemmaB8.alpha_lt
#print axioms DSS.LemmaB8.cos_two_alpha
#print axioms DSS.LemmaB8.sin_sq_alpha
#print axioms DSS.LemmaB8.norm_pol_sub_one_sq
#print axioms DSS.LemmaB8.Sig_ne_one
#print axioms DSS.LemmaB8.Sig_ne_neg_one
#print axioms DSS.LemmaB8.Sig_ne_zero
#print axioms DSS.LemmaB8.Q_pos_of_mem
#print axioms DSS.LemmaB8.ray_mem
#print axioms DSS.LemmaB8.arc_mem
#print axioms DSS.LemmaB8.Ppath_zero
#print axioms DSS.LemmaB8.Ppath_end
#print axioms DSS.LemmaB8.Ppath_continuous
#print axioms DSS.LemmaB8.Ppath_mem
#print axioms DSS.LemmaB8.lemmaB81
#print axioms DSS.LemmaB8.lemmaB81_log
#print axioms DSS.LemmaB8.kernel_le_one
#print axioms DSS.LemmaB8.bkernel_le_one
#print axioms DSS.LemmaB8.normSq_one_sub
#print axioms DSS.LemmaB8.re_Phi_log_ratio
#print axioms DSS.LemmaB8.re_Phi_eq_zero_iff
#print axioms DSS.LemmaB8.re_Phi_neg_iff
#print axioms DSS.LemmaB8.re_sq_pol
#print axioms DSS.LemmaB8.antiStokes_polar
#print axioms DSS.LemmaB8.antiStokes_Sig
#print axioms DSS.LemmaB8.curve_start
#print axioms DSS.LemmaB8.curve_nonneg
#print axioms DSS.LemmaB8.curve_lt
#print axioms DSS.LemmaB8.two_sq_ge
#print axioms DSS.LemmaB8.curve_strictMonoOn
#print axioms DSS.LemmaB8.curve_continuousOn
#print axioms DSS.LemmaB8.curve_tendsto
#print axioms DSS.LemmaB8.norm_sub_one_sq_of_re
#print axioms DSS.LemmaB8.curve_mem
#print axioms DSS.LemmaB8.one_le_two_sq_iff
#print axioms DSS.LemmaB8.lemmaB82_antiStokes
#print axioms DSS.LemmaB8.re_pos_of_Sig
#print axioms DSS.LemmaB8.im_wC
#print axioms DSS.LemmaB8.chi_upper
#print axioms DSS.LemmaB8.chi_seg
#print axioms DSS.LemmaB8.chi_edge
#print axioms DSS.LemmaB8.chi_continuousOn
#print axioms DSS.LemmaB8.w_pos
#print axioms DSS.LemmaB8.lemmaB82_stokes
#print axioms DSS.LemmaB8.lemmaB82_stokes_pos
#print axioms DSS.LemmaB8.wC_I
#print axioms DSS.LemmaB8.real_mem
#print axioms DSS.LemmaB8.pol_sq
#print axioms DSS.LemmaB8.udir_mem
#print axioms DSS.LemmaB8.control_ray_below
#print axioms DSS.LemmaB8.control_arc_ccw
#print axioms DSS.LemmaB8.control_antiStokes_diag
#print axioms DSS.LemmaB8.control_stokes_imag
