import DSS.NKCert
import DSS.NKBox
import DSS.NKNumbers
import DSS.NKStored
import DSS.NKCertificate
import DSS.NKWeighted

/-!
Axioms of the #1329 certificate (proof/FORMAL.md rows 52 to 54: Lemma 2 of proof/A_all.md §3 in a Banach space, a box of
parameters and gluing, the stored numbers, the weighted ℓ¹ operator facts: `DSS/NKCert.lean`, `NKBox.lean`,
`NKNumbers.lean`, `NKStored.lean`, `NKCertificate.lean`, `NKWeighted.lean`). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leannk.lean

Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).
-/

#print axioms DSS.NKCert.injective_of_surjective
#print axioms DSS.NKCert.surjective_of_norm_lt
#print axioms DSS.NKCert.injective_of_close
#print axioms DSS.NKCert.Encl.Z_nonneg
#print axioms DSS.NKCert.Encl.R_nonneg
#print axioms DSS.NKCert.Encl.hasFDerivWithinAt_newton
#print axioms DSS.NKCert.Encl.norm_newton'
#print axioms DSS.NKCert.Encl.lipschitz
#print axioms DSS.NKCert.Encl.newton_self
#print axioms DSS.NKCert.Encl.maps
#print axioms DSS.NKCert.Encl.fixed_unique
#print axioms DSS.NKCert.Encl.exists_fixed
#print axioms DSS.NKCert.Encl.injective
#print axioms DSS.NKCert.Encl.fixed_iff_zero
#print axioms DSS.NKCert.lemma2
#print axioms DSS.NKCert.lemma2_real
#print axioms DSS.NKCert.curv_of_second
#print axioms DSS.NKCert.lemma2_second
#print axioms DSS.NKBox.margin_pos
#print axioms DSS.NKBox.R_lt
#print axioms DSS.NKCert.Encl.zero_norm_le
#print axioms DSS.NKCert.Encl.dist_le
#print axioms DSS.NKCert.Encl.existsUnique
#print axioms DSS.NKBox.UniqueZero.eq
#print axioms DSS.NKBox.UniqueZero.fixed_of_sym
#print axioms DSS.NKBox.box_existsUnique
#print axioms DSS.NKBox.box_branch
#print axioms DSS.NKBox.box_branch_of_jointly_continuous
#print axioms DSS.NKBox.box_branch_connected
#print axioms DSS.NKBox.IsBranch.fixed_of_sym
#print axioms DSS.NKBox.paste
#print axioms DSS.NKBox.paste_Icc
#print axioms DSS.NKBox.subset_of_dist
#print axioms DSS.NKBox.UniqueZero.eq_of_subset
#print axioms DSS.NKBox.UniqueZero.eq_of_subset_or
#print axioms DSS.NKBox.box_glue
#print axioms DSS.NKNumbers.Nums.check_iff
#print axioms DSS.NKStored.inf_check
#print axioms DSS.NKStored.box1_check
#print axioms DSS.NKStored.box2_check
#print axioms DSS.NKStored.box3_check
#print axioms DSS.NKStored.box4_check
#print axioms DSS.NKStored.delta12_joined
#print axioms DSS.NKStored.delta23_joined
#print axioms DSS.NKStored.delta34_joined
#print axioms DSS.NKStored.control_box1_center_not
#print axioms DSS.NKStored.control_box1_inverse0_not
#print axioms DSS.NKStored.control_box2_center_not
#print axioms DSS.NKStored.control_box2_inverse0_not
#print axioms DSS.NKStored.control_box3_center_not
#print axioms DSS.NKStored.control_box3_inverse0_not
#print axioms DSS.NKStored.control_box4_center_not
#print axioms DSS.NKStored.control_box4_inverse0_not
#print axioms DSS.NKStored.control_box4_Z_edge_not
#print axioms DSS.NKStored.control_box4_R_big_not
#print axioms DSS.NKStored.control_box4_r_big_not
#print axioms DSS.NKStored.control_inf_Z_big_not
#print axioms DSS.NKCertificate.joined_nested
#print axioms DSS.NKCertificate.certificate
#print axioms DSS.NKCertificate.certificate_inf
#print axioms DSS.NKWeighted.norm_den_ge
#print axioms DSS.NKWeighted.A_coeff_le
#print axioms DSS.NKWeighted.B_coeff_le
#print axioms DSS.NKWeighted.Aop_norm_le
#print axioms DSS.NKWeighted.Bop_norm_le
#print axioms DSS.NKWeighted.norm_column_le
#print axioms DSS.NKWeighted.opNorm_le_iff_columns
#print axioms DSS.NKWeighted.opNorm_eq_sup_columns
