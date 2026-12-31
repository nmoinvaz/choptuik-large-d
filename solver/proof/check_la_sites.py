#!/usr/bin/env python3
"""No call site of a function that la.py replaces is left in the code that makes or checks a certificate (#1159, step 3,
criterion L6; #1158, discovery).

Scans every Python module under solver/proof (all depths, found by walking the directory), every script that a command of
step5_inventory.py runs (wherever it lives), and the modules those import, for every call or reference to a function whose
result depends on the platform: LAPACK, BLAS and numpy ufuncs (`np.linalg.*`, `np.dot`, `np.exp`, ...), libm (`math.exp`, ...),
FLINT's transcendentals of a ball (`.sin()`, `.cos()`, `.exp()`, `.log()`, `.gamma()`, `.hypgeom_u()`, ...), the `@` operator, a
float `**` (libm pow), a ball `**` with a non-literal exponent, and the ways to reach a function without writing its name (an
import alias, `from numpy.linalg import qr`, `getattr`, a bare reference `f = x.exp`). The lists of numpy and math names that
are allowed fail closed: a name not on them is a site. Every site outside EXEMPT is an error (exit 1). A series `exp` whose
constant term is the literal 0 is allowed (its result does not call a transcendental of a ball). `la.py` and `detla.py` hold
the replacements and are not scanned. A new file is scanned the day it is written: no list names the files, and an EXEMPT
key names one file or function, never a directory.

The claim of #1159 (the same bits on every platform that runs the same FLINT) is for the certificates run by the ENTRIES, whose
import closure `claim()` returns. The output counts the exempt sites inside and outside it. An exemption outside it that feeds a
certificate output says so (NOT bit-identical, #1164). A file exempt as a whole by a reason that says no ENTRY or step 5
command runs it (REVIEW, WEIGHT) must be run or imported by neither (#1304); `false_premise()` lists those that are.

A `**` whose exponent is not proved an int (a literal, len, int(), a range or enumerate index, shape[i], sums of those) is a site:
an arb ** arb or ** float calls exp and log (arb_pow) or libm pow, and looks like an int exponent. A parameter, a dict key and a
name bound twice are never proved. The exemptions of this kind say what the exponent is.

The scripts of QUOTED_FITS (hp/gamma_compare.py and three more, whose fits the README quotes) are scanned as files too.

What it cannot see: the builtin abs of a Python complex
(libm hypot; its four uses in the closure are tolerance checks: certify_M.py crosscheck, certify_M_sys.py and lemma6_usys_M.py
selftests, fixed_point_M.py check_series), a ball method called through a name it does not know (a wrapper), and a script that
is neither under solver/proof nor named by a step 5 command.

    python3 check_la_sites.py              exit 0 if no site is left, 1 with the sites listed
    python3 check_la_sites.py --selftest   a planted site of every kind is found, a planted exemption is accepted, a float64
                                           inverse planted in a new unlisted file (new top-level file, new subdirectory, a step 5
                                           script outside solver/proof) is found, and every exemption still matches a real site
                                           (a stale exemption fails)
"""
import ast
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ENTRIES = ["certify_M2.py", "certify_M2_fd.py", "certify_M.py", "lemma6b1_cover_M.py", "lemma6_jump_M.py", "lemma6_sector_M.py", "start_cover_M2.py",
           "theorem_A_sets_M.py", "fixed_point_M.py", "lemma6b1_cover.py", "krawczyk.py"]
SKIP_FILES = {"la.py", "detla.py"}
# Scripts outside solver/proof whose fits are quoted (README, GAMMA.md, the papers) and now go through la's double-double path (#1167, part 4).
# They are scanned as files, not by their imports, and must stay free of raw numpy fits (lstsq, polyfit, SVD, inv) without an exemption.
# Paths from solver/proof.
QUOTED_FITS = ["../../hp/gamma_compare.py", "../../hp/values_table.py", "../../hp/lowD_max.py", "../../hp/dd_fits.py",
               "../matter/css_fit.py", "../../hp/near_amp.py", "../inner_amp/pade_twin_peak.py", "../final_fit.py",
               "../../hp/singularity_type.py", "../../hp/lam_fold_fit.py", "../../hp/plot_walk_cost.py",
               "../inner_amp/planted_plants.py", "../inner_amp/planted_post.py", "../inner_amp/planted_k14.py", "../inner_amp/planted_k15.py",
               "../inner_amp/planted_k16.py", "../inner_amp/planted_k17.py", "../inner_amp/planted_k18.py", "../inner_amp/planted_k19.py",
               "../inner_amp/planted_k20.py", "../inner_amp/planted_k21.py", "../inner_amp/planted_k22.py", "../inner_amp/planted_estimators.py",
               "../plot_selection.py", "entire_cert.py", "../harmony/dss_explosions/shape_limit.py",
               "../eeg_profile/finiteD_ratios_full.py", "../lowD_beta_forms.py", "../lowD_beta_resolved.py"]
FIT_CALLS = {"lstsq", "inv", "solve", "svd", "eig", "eigh", "eigvals", "eigvalsh", "pinv", "qr", "cholesky", "polyfit", "least_squares", "curve_fit",
             "fit"}         # fit: numpy.polynomial's Polynomial.fit, Chebyshev.fit and the other classes
FIT_MODULES = {"linalg", "optimize", "polynomial"}


def is_fit(kind):
    """a site kind that is a numpy or scipy fit: a call (np.linalg.lstsq, nl.lstsq through an alias), a name imported from numpy or scipy
    (from numpy.linalg import lstsq as ls; from numpy import polyfit), or a module that holds fits (from numpy import linalg; import
    scipy.optimize as so), whatever the name it is bound to"""
    if kind.startswith("from "):
        mod, _, name = kind[5:].partition(" import ")
        return mod.split(".")[0] in ("numpy", "scipy") and (name in FIT_CALLS or name in FIT_MODULES or mod.split(".")[-1] in FIT_MODULES)
    if kind.startswith("import "):
        parts = kind[7:].split(".")
        return parts[0] in ("numpy", "scipy") and any(p in FIT_MODULES for p in parts)
    return kind.split(".")[-1] in FIT_CALLS and kind.startswith(("np.", "numpy.", "scipy"))
# Why a site stays as it is. A key is (file, function, kind), (file, function) or (file, None) for a whole file; the narrowest
# key that fits is used. Each reason says what the site feeds and, where the claim of #1159 does not reach it, says so.
FPMB = ("the second implementation of the start-value lemma proper, independent of the first by design (AGENTS.md): it shares "
        "no code with it, la.py and detla.py included. Run by fixed_point_M_b_check.py, which no ENTRY runs; its balls are NOT "
        "bit-checked. start_cover_lemmas_M.py takes only stored_set from this file (a JSON reader with ball sums and products, "
        "which has no site and stays scanned)")
CUT = ("the lateral values D+ and D- of the Borel sums, from U on the two sides of its cut (the integral representation behind "
       "detla.hypgeom_u does not reach the cut): printed by certify_M1.py (J / ref, 20 digits) and by validated_int.py linear "
       "(the overlap with a validated D_1); no stored certificate output. NOT bit-identical across platforms for a wide ball "
       "(flint_probe.py --tiny), which no stored output depends on (#1164)")
EXEMPT = {
    # prints only
    # plan prints the block structure of Dg (numerics, not rigorous; writes no file). Its products and inverses go through la.py:
    # float64 ones are reported. What stays is exact (|x|, a concatenation) or a float64 SVD that is printed to 3-4 digits
    ("certify_M.py", "plan", "np.abs"): "|x| of a float64 array: exact; the largest entry, printed to 3 digits",
    ("certify_M.py", "plan", "np.block"): "the block-triangular matrix, a concatenation: exact",
    ("certify_M.py", "plan", "np.linalg.svd"): "singular values printed to 3-4 digits: those of S and Dg_HH, from float64 matrices "
                                              "that are well conditioned for it (S 2 x 2, cond 2; Dg_HH to 3e-9 relative), and the "
                                              "largest of Dg, of the tilted Dg T and of their la.py inverses (relative 1e-16)",
    ("certify_M2.py", "diag1"): "prints the radii of Y Dgt(X) of a first-order run; writes no file",
    ("certify_M2_fd.py", "combine", "np.abs"): "|x| of a real float64 array (tonp returns floats), which is exact; the error estimate that d2check reads",
    ("certify_M2_fd.py", "combine", "np.nanmax"): "the largest error estimate, printed to 3 digits: a maximum is exact",
    ("krawczyk.py", "budget"): "the double-precision dry run (not rigorous): prints only",
    ("krawczyk.py", "mock"): "the double-precision mock Krawczyk test (not rigorous): prints only",
    ("pm_dryrun.py", None): "the double-precision dry run of the path: prints only; read by krawczyk.py (budget, mock) and by "
                            "certify_M1.py (its dry-run command)",
    ("lemma6b1_estimate_M.py", None): "a double-precision estimate of the 6b1 geometry: prints only; read lazily by "
                                      "lemma6b1_cover_M.py in c1_values (c1check's points) and probe",
    ("lemma6b1_cover_M.py", "c1_values"): "the points of c1check, a planted-truth control in double precision, NOT rigorous (its docstring): "
                                          "c1check prints its verdict, with the inflation c1_tol(h) of 1e-14 or more, 50 ulp of the values",
    ("lemma6b1_cover_M.py", "probe"): "NOT rigorous (its docstring): prints how discs of the design certify, to choose radii and "
                                      "orders; the stored design table is what the certificate uses",
    ("lemma6_jump_M.py", "pilot_start", "np.exp"): "the --pilot start state in la numpy mode, the control of flint mode (det_ivp): "
                                                    "double precision, labelled PILOT (not rigorous) in its output",
    ("det_ivp.py", "<module>", "from scipy.integrate._ivp import dop853_coefficients"): "the DOP853 tables, decimal constants "
                                                                                          "that are the same on every platform",
    ("fixed_point_M.py", "r0_inner_np"): "the double-precision solver's start radius, formatted to 4 digits (:.4f) in the table "
                                         "rows before it is used; an ulp of the platform changes the string only on a rounding "
                                         "boundary",
    ("lemma6_sweep.py", "sweep"): "an exploratory tube sweep that does not finish (its docstring says so): writes no certificate; "
                                  "lemma6b1_cover.py takes only start_box from this file, which has no site",
    ("lemma6_usys.py", "selftest"): "a self-test with random points: prints its verdict",
    # random test points of self-checks and the mutation branch of a control
    ("certify_M2_lohner.py", "check_secondvar", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M2_lohner.py", "check_H_series", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M2_lohner.py", "check_W_step", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M_sys.py", "selftest", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("m9_sys_check.py", "main", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M.py", "krawczyk_test", "np.linalg.svd"): "sets the width of the `widen` mutation control only (a control that must "
                                                        "fail, not a result)",
    ("certify_M2.py", "krawczyk2_test", "np.linalg.svd"): "sets the width of the `widen` mutation control only (a control that "
                                                          "must fail, not a result)",
    # NOT covered by the claim of #1159: they reach certificate output, but only from scripts that no ENTRY runs
    ("fixed_point_M_b.py", "__init__"): FPMB,
    ("fixed_point_M_b.py", "eta_radius"): FPMB,
    ("fixed_point_M_b.py", "start_set"): FPMB,
    ("fixed_point_M_b.py", "start_data"): FPMB,
    ("fixed_point_M_b.py", "kernel_integral"): FPMB,
    ("fixed_point_M_b.py", "planted"): FPMB,
    ("fixed_point_M_b.py", "two_truncations"): FPMB,
    ("lin_check.py", "U_upper"): CUT,
    ("lin_check.py", "U_lower"): CUT,
    ("lin_check.py", "cut_values", "ball ** x"): CUT,
    ("lin_check.py", "cut_values", ".exp"): CUT,
}


BALL_FNS = ("sin", "cos", "exp", "log")
GROUP_B = ("b5_bounds.py", "b5_jump.py", "b5_label.py", "b7_adjoint.py", "b7_ift.py", "b8_bounds.py", "b8m_bounds.py",
           "b8m_h8.py", "b8m_lc.py", "entire_cert_omega.py", "entire_cert_rig.py", "route3_bound.py", "route3_head.py",
           "family_amps.py")


def _ball(feeds):
    return (f"{feeds}: a transcendental of a ball in a script that is outside the closure of ENTRIES. NOT bit-identical across "
            "platforms (#1164): the enclosure is valid on each, its last digits are not the same (flint_probe.py --tiny)")


def _same(feeds, why):
    """a ball function that la.py does not route, whose probe lines agree on the three platforms (#1159): `why` gives the argument's
    measured radius at the site (choptuik-large-d-raw: I1164-dh170/fixes/call_audit.txt) and the function's probe lines
    (choptuik-large-d-raw: I1159-dh370/flint_probe_all_dh370.txt, I1159-mac/flint_probe_all_mac.txt, I1159-win2/flint_probe_all_win2.txt)"""
    return f"{feeds}: {why}"


def _funcs(file, reason, funcs):
    """one reason for the sites of the given kinds in each function of a file: funcs is {function: [kinds]}"""
    EXEMPT.update({(file, fn, k): reason for fn, kinds in funcs.items() for k in kinds})


# Discovery (#1158) found these sites in files outside the closure of ENTRIES. A file that prints a double-precision estimate
# is exempt as a whole; a script that writes a stored certificate output is exempt by function and kind, so that a new kind of
# call in it is still reported, and a function that is routed through la.py has no function-wide key.
DD = "double-precision numerics, a check or an estimate and not a certificate: prints, and writes no file"
EXEMPT.update({(f, None): DD for f in (
    "b3_crosscheck_M.py", "b3_crosscheck_m1.py", "b3_double_noise.py", "b3_old_check_controls.py", "b5_numeric.py", "b5_path.py",
    "b8_numcheck.py", "b8m_lc_numcheck.py", "feasibility.py", "lemma6b1_estimate.py", "lightcone_exponents.py", "outer_borel.py",
    "fit_audit.py", "b1_ustar_M_second_numeric.py")})
E4CHK = ("the second reader's numbers for chain E4 (#366, proof/B1_ustar_E4_review.md): mpmath at 50 digits and float64 in closed form on stored records, "
         "compared with the records' ball bounds; numerical evidence, certifies nothing, prints, and writes JSON of its own numbers only with --out")
EXEMPT[("b1_ustar_E4_check.py", None)] = E4CHK
E4LEV = ("a lever of chain E4 (#366, proof/B1_ustar_E4_review.md 5): float64 only decides which cells a panel's polar box meets (conservative, 1e-9 slack, "
         "audited against b5_bounds.run on the panel's own enclosure); every constant that enters F' is an arb from b5_bounds; exec() runs the source text "
         "of two repository functions with one replaced line and refuses when the line is absent")
EXEMPT[("b1_ustar_E4_levers.py", None)] = E4LEV
E7CHK = ("the second reader's checks of chain E7 (#366, proof/B1_ustar_E7_review.md): python-flint balls used as a check of stored enclosures, own majorant code "
         "for lemma S (its enclosures are valid on each platform, their last digits are not claimed), float64 only for the Perron weights and for the "
         "conservative panel-meets-cell rule (1e-9 slack, tested against a ball-arithmetic covering); exec() runs the source text of one repository "
         "function with one replaced line and refuses when the line is absent")
EXEMPT[("b1_ustar_E7_check.py", None)] = E7CHK
DD364 = ("double-precision numerics of #364 (B7's margin at M harmonics): scipy integrates a Jacobian and an adjoint and numpy gives "
         "singular values and a 4 x 4 inverse of condition at most 1e8; numerical evidence, certifies nothing, and writes only a JSON of its "
         "own numbers into the raw-data repository")
EXEMPT[("n0_margin.py", None)] = DD364
DD364H = ("double-precision numerics of #364 (B8's data and the majorant f1 at M harmonics): numpy solves a 14 x 14 nonnegative system "
          "through la.solve and samples sectors with mpmath and numpy; numerical evidence, certifies nothing, and writes only a JSON of "
          "its own numbers into the raw-data repository")
EXEMPT[("n0_held.py", None)] = DD364H
DD364F = ("double-precision numerics of #364 (the exact-flow bound on W at M harmonics): numpy matrix products and absolute values of a "
          "propagator of at most 19 x 19, scipy's expm for a planted 3 x 3 check, and a finite-difference Jacobian; numerical evidence, "
          "certifies nothing, and writes a CSV of its own numbers into solver/proof/data and JSON into the raw-data repository")
EXEMPT[("n0_flow.py", None)] = DD364F
EXEMPT[("n0_flow_forward.py", None)] = DD364F
DD364J = ("double-precision numerics of #364 (the review of J1_lemma.md and H2 at M harmonics): numpy eigenvalues, products and absolute "
          "values of matrices of at most 14 x 14, libm exponentials, and finite-difference Jacobians of the model; numerical evidence, "
          "certifies nothing, and writes only JSON of its own numbers into the raw-data repository")
EXEMPT[("j1_h2_M3.py", None)] = DD364J
EXEMPT[("j1_review_M1.py", None)] = DD364J
EXEMPT[("j1_flow_M3.py", None)] = DD364J
DD364S = ("ball arithmetic of #364 (H2 at M = 3, second implementation): matrix products of acb object arrays and arb powers and "
          "matrix exponentials are enclosures; the entrywise upper bounds pass through float64 rounded outward by 2^-45, and the checks "
          "use numpy and scipy's DOP853 in double precision against b5_system and n0_inner; no ENTRY or step 5 command runs it, "
          "so it is NOT bit-identical across platforms (#1164); it writes only JSON of its own numbers")
EXEMPT[("j1_h2_second.py", None)] = DD364S
DD364P = ("j1_close_M3.py `peak` reruns j1_h2_path_M3.volterra with one added line that records the largest x met on the path: the "
          "source of that function is read with inspect and executed, so the recursion is the one of j1_h2_path_M3.py; it writes only a "
          "JSON of the peaks into the raw-data repository and the arithmetic is the function's own")
EXEMPT[("j1_close_M3.py", "patch_peak", "exec()")] = DD364P
EXEMPT[("j1_close_M3.py", "patch_peak", "compile()")] = DD364P
DD364G = ("double-precision numerics of #364 (B8's bootstrap and its kernel gain at M harmonics): numpy evaluates exact polynomials and "
          "their norms at sample points, a 4 x 4 eigenvalue problem and a 6 x 6 determinant check; scipy's Nelder-Mead searches weights; "
          "numerical evidence, certifies nothing, and writes CSVs of its own numbers into solver/proof/data")
EXEMPT[("b8_gain.py", None)] = DD364G
DD364R = ("double-precision numerics of the review of #364 (proof/B8_M3_review.md): scipy's Radau integrates the original ODEs, numpy and math "
          "evaluate a few sample points and a 4 x 4 solve, mpmath powers a 50-digit value; numerical evidence, certifies nothing, "
          "prints and writes only a CSV of its own ratios into solver/proof/data")
EXEMPT.update({(f, None): DD364R for f in ("b8m3_review_direct.py", "b8m3_review_ode.py", "b8m3_review_eta.py", "b8m3_review_kernel.py")})
DD364L = ("double-precision numerics of the review of Lemma LC(3) (#364, proof/LC3_review.md): scipy's Radau integrates the linearised "
          "remainder equation, numpy and math evaluate sample points on L and in the band table, one 5 x 5 solve fixes the gauge; "
          "the series and its residuals are python-flint balls; numerical evidence, certifies nothing, prints only")
EXEMPT[("lc3_review.py", None)] = DD364L
DD364X = ("double-precision numerics of the second reading of B7_M3_complex.md (#364, proof/B7_M3_complex_review.md): scipy's DOP853 integrates "
          "the label flow from acb values of the secant matrix at point parameters, numpy eigenvalues, products and absolute values of matrices "
          "of at most 13 x 13, libm exponentials and trigonometric values of phases; numerical evidence at points, certifies nothing, and "
          "writes only JSON of its own numbers into the raw-data repository")
EXEMPT[("b7_M3_complex_check.py", None)] = DD364X
DD364V = ("review of J1_close_M3.md (#364, proof/J1_close_M3_review.md), j1_close_M3_rev.py: libm values that only print or compare with a wide margin: "
          "`chain` the ln of ratios of boundary values to the half ball (the margins are e^-17 and more), `domain` a double-precision scan of the ratio "
          "U0 rho / (cos + sin) against the stored balls (to 4 digits), `Gball` and `Gz` the centers of the K boxes that cover the circle |tau| = 0.01 "
          "(the boxes' radius is 10^13 times libm's error); the enclosures themselves are python-flint balls")
EXEMPT.update({("j1_close_M3_rev.py", "cmd_chain", k): DD364V for k in ("math.exp", "math.log")})
EXEMPT.update({("j1_close_M3_rev.py", "cmd_domain", k): DD364V for k in ("math.exp", "math.cos", "math.sin")})
EXEMPT.update({("j1_close_M3_rev.py", f, k): DD364V for f in ("cmd_Gball", "cmd_Gz") for k in ("math.cos", "math.sin")})
B7M3 = ("b7_M3.py (#364, proof/B7_M3.md): `_step` is certify_M_lohner.LohnerM._step with the adjoint block, its `hh ** (N + 1)` and `hh ** (NJ + 1)` raise an exact "
        "step ball to the integer orders N + 1, NJ + 1 (the lines are those of certify_M_lohner and validated_int); `check` is the double-precision comparison "
        "with n0_margin.py's scipy adjoint (numerical evidence, a control that prints and gates at 1e-6 relative; sqrt(u*) and |x| as floats)")
EXEMPT.update({("b7_M3.py", "_step", "** with an exponent not proved int"): B7M3, ("b7_M3.py", "check", "** with a float exponent"): B7M3,
               ("b7_M3.py", "check", "np.abs"): B7M3})
NUMREAD = ("b7_M3_check.py (#364, proof/B7_M3_review.md): the second reader's program. Its numbers are double-precision scalars and ball midpoints taken from "
           "another program's records and its own forward solve, each stated as a numerical check in the review; A(3)'s intervals are arb at 256 bits. It certifies nothing")
EXEMPT.update({("b7_M3_check.py", None): NUMREAD})
B3ROOM = ("b3_chain_room.py (#364, proof/B3_chain.md 5): reads the records of Theorem B(3)'s chain and prints the terms of ln n0 and the improvement each would "
          "need, in double precision; every number is printed from a record, none is an input of a certificate")
EXEMPT[("b3_chain_room.py", None)] = B3ROOM
B3HYPS = ("b3_hyps_check.py (#364, proof/B3_hyps.md): the checks of the named hypotheses of Theorem B(3). Its float64 parts (a 4 x 4 eigenframe, the true norm of a "
          "real-linear map by a theta grid, brute-force searches, a random-jump algebra test, the variational flow of a planted-amplification control, the logs of ln n0) "
          "are controls and printed readings of stored records; every bound it relies on (sigma in balls, the Groenwall sums, the conversion factor) is in arb")
EXEMPT[("b3_hyps_check.py", None)] = B3HYPS
B3HYPSREV = ("b3_hyps_review.py (#364, proof/B3_hyps_review.md): the review of the named hypotheses of Theorem B(3). Its float64 parts (the true norm of a "
             "real-linear map by a theta grid, a brute-force search with Nelder-Mead, an eigenframe, a matrix exponential at a real and a complex z, the logs of ln n0) are "
             "controls and printed readings of stored records; the bound it adds on sigma_min is python-flint balls")
EXEMPT[("b3_hyps_review.py", None)] = B3HYPSREV
AUDIT = ("the float64 audit (#1175): it calls and wraps raw float64 routines to compare each with an exact or la.py's double-double route, "
         "so that every quoted number's float64 error is measured; it certifies nothing and its output is a table of errors")
EXEMPT.update({(f, None): AUDIT for f in ("float64_audit.py", "float64_audit_table.py", "float64_audit_stages.py")})
EXEMPT.update({
    ("capd_flow/jump.py", "rd", "** with an exponent not proved int"): "exact rationals: 2 ** (BITS - e) with integer BITS and e, rounding an interval end outward",
    ("capd_flow/jump.py", "abs_up", "math.isqrt"): "integer square root of an integer, rounded up by one unit when it is not exact: an exact upper bound of |z|",
    ("capd_flow/jump.py", "inv_enclosure", "np.linalg.inv"): "the approximate inverse R of G_slow only: the enclosure then bounds the norm of I - R G_slow in exact "
        "rationals and refuses unless it is below 1, so any R is valid and no number comes from R itself (jump.py invtest, with its dropE control)",
    ("capd_flow/jump.py", "rho", "** with an exponent not proved int"): "exact rationals: Z ** (k_j - k) with integer orders k_j and k",
    ("capd_flow/jump_second.py", "upper_exact", "** with an exponent not proved int"): "2 ** e on the integer exponent of an arb midpoint: exact",
    ("capd_flow/jump_second.py", "decimal_up", "** with an exponent not proved int"): "10 ** digits, an int argument: exact",
    ("capd_flow/jump_second.py", "neumann_inverse", "** with an exponent not proved int"): "delta ** m with the int m = 4 and delta an arb upper bound: the tail bound delta^m/(1 - delta)",
    ("capd_flow/jump_second.py", "lipschitz", "** with an exponent not proved int"): "Z ** n with n the integer weight exponent k or k + 1 minus k: powers of an exact arb",
})
EXEMPT.update({
    ("../eeg_profile/finiteD_ratios_full.py", "<module>", "import scipy.optimize"): "the import of the crosscheck's least_squares, in paper_fit_scipy (below)",
    ("../eeg_profile/finiteD_ratios_full.py", "paper_fit_scipy", "scipy.optimize.least_squares"): "the crosscheck (--crosscheck only): each D's paper fit again by scipy, compared with the Gauss-Newton fit on la.lstsq that gives every quoted number; no quoted number comes from it",
    ("../../hp/near_amp.py", "<module>", "from scipy.optimize import minimize_scalar"): "the one-dimensional search over the fold's D* of the "
        "residual of fits that go through la.lstsq (cmd_posthoc): it chooses D* and is not a fit",
    ("../../hp/lam_fold_fit.py", "<module>", "from scipy.optimize import minimize"): "the Nelder-Mead over the nonlinear parameters of each form "
        "(D*, beta, omega): it chooses them and is not a fit; each form's quoted fit is la.lstsq at its optimum (lin, final=True)",
    ("../../hp/lam_fold_fit.py", "lin", "np.linalg.lstsq"): "the search's objective (final=False): it ranks values of the nonlinear parameters and no "
        "quoted number comes from it. The same search with la.lstsq in its place ends at quoted digits that agree with it on all 34 rows of the "
        "checks lam_fold and lam_fold_planted (#1181)",
    ("../inner_amp/pade_twin_peak.py", "numpy_noise", "np.linalg.lstsq"): "the selftest's control: numpy's lstsq with its result moved by 4e-16, "
        "to show that the problem's data do not pass through it (the data fingerprints must not change); no result comes from it",
    ("../inner_amp/pade_twin_peak.py", "numpy_noise", "np.polyfit"): "the same control for numpy's polyfit (and log10, which is no fit): moved by 4e-16, "
        "the data fingerprints must not change",
    ("../inner_amp/planted_k14.py", "<module>", "from scipy.optimize import minimize"): "Nelder-Mead on the scalar objective of entire_cert's kbar (the "
        "last two terms of G_K at X0, evaluated in mpmath at 60 digits and rounded once to float64): no linear algebra, and the minimum is set by the "
        "tolerances given (xatol 1e-7, fatol 1e-15), which float64_audit.py records as a tolerance row, not by float64 conditioning (#1185)",
    # entire_cert.py (fits only, QUOTED_FITS): measure_entire.py of choptuik-large-d-raw I1191-dh370/k5/ gives the float64 effects below
    ("entire_cert.py", "<module>", "from scipy.optimize import minimize"): "Nelder-Mead on the scalar objective of kbar (best_kbar; the last two terms "
        "of G_K at X0 in mpmath, rounded once to float64): kbar is free, since G has the zeros of S_1 for any kbar, and the minimum is set by xatol "
        "1e-7. A shift of kbar by 1e-7 moves the printed zero's A0 by 1e-13 and its w/w_inf by 8e-14 (K 22, scan45J1250; the print has 6 and 5 digits)",
    ("entire_cert.py", "ratio_law", "np.linalg.lstsq"): "the 2-parameter complex fit of sigma_k/sigma_{k+1} over k = 6..K-1 (the ratio law's kappa_*, beta), "
        "printed to 4 and 3 digits. Against the same fit in 60 digits: relative 6e-16 at most (K 22, scan45J1250, three w/w_inf)",
    ("entire_cert.py", "ratio_fit", "np.linalg.lstsq"): "the same fit, whose kappa_*, beta calibrate the type bound (C, and the ratio of the tail it predicts); "
        "printed to 4, 2, 1 and 3 digits. Against the same fit in 60 digits: relative 6e-16 at most (K 22, scan45J1250, three w/w_inf)",
    ("entire_cert.py", "zeros_and_margins", "np.linalg.svd"): "the singular values of the 2 x 2 Jacobian of (Re G, Im G), printed to 3 digits and scaled "
        "into a box radius's error budget; against mpmath's svd: relative 1.4e-16 (K 22, scan45J1250)",
    ("b3_gevrey_certificate.py", "main", "math.log"): "the line printed after the certified verdict: the interval where |2 Phi(x)| < "
        "t1, scanned in float64 steps of 1e-5 and printed to 5 digits; the certificate (Phi(t1, V) <= V, balls) has no site",
    ("b3_gevrey_certificate.py", "main", "importlib.util.module_from_spec"): "loads b3_outer_m1.py for the check against the "
        "actual coefficients (balls)",
    ("b3_gevrey_certificate.py", "main", "importlib.util.spec_from_file_location"): "loads b3_outer_m1.py for the check against "
        "the actual coefficients (balls)",
    ("b3_gevrey_certificate.py", "<module>", "import importlib.util"): "loads b3_outer_m1.py for the check against the actual "
        "coefficients (balls)",
    ("b5_threshold.py", None): "prints numbers derived from the stored b5_bounds JSON; its docstring marks the threshold of the "
        "chain an ESTIMATE, not certified (float64 libm cos, exp, log of constants and a bisection); the sums of upper bounds "
        "(arb) have no site",
    ("b8_formal.py", "crosscheck"): "a double-precision FFT cross-check against solver/largeD_late_orders.py: prints the worst "
        "difference; the formal series itself is in balls (no site)",
    ("b8m_numcheck.py", None): "double precision, NOT rigorous: prints, and saves b8m_numcheck_n*.npz, which nothing in "
        "solver/proof reads (only its own --load)",
})
EXEMPT.update({
    ("trunc_seq_M7.py", "amp", "float ** x"): "2.7196 ** 2 is the x of a printed ratio: prints only",
    ("graph_1155.py", "pow10"): "tick positions of an SVG plot (10 ** e, log10)",
    ("graph_d2_range.py", "pow10"): "tick positions of an SVG plot (10 ** e, log10)",
    ("lohner_guard_check.py", None): "seeded random points of the control of a guard: prints its verdict",
    ("gslow_svd.py", None): "a DIAGNOSTIC, NOT A CERTIFICATE (its docstring): the singular values of a midpoint matrix, "
        "computed in mpmath; its float64 sites are the seeded random fixtures of its planted controls, a norm of a Weyl bound that "
        "it prints, and a log2 and a power of 2 that scale a ball matrix before the inverse (exact in balls)",
    ("detla_audit.py", None): "the audit instrument (#1159): it wraps every numpy and ball function to record the calls whose "
        "bits depend on the platform, so getattr, importlib and the ufunc names are its subject; writes its own TSV",
    ("flint_probe.py", None): "the probe of FLINT's transcendentals across platforms (#1159, #1164): the calls are its subject, "
        "its output is not a certificate",
    ("prec_trace.py", None): "a tracer that runs a script at two precisions (compile, exec, getattr) to list the numbers read "
        "before the precision is set (#879); writes its own JSON, no certificate",
    ("step5_run.py", "fp_sha"): "hashlib through __import__: the sha256 prefix of fixed_point_M.py in the run's header",
    ("fixed_point_M_b_check.py", "cert"): "the mutation and planted checks of fixed_point_M_b.py (see FPMB): its balls are NOT "
        "bit-checked",
    ("fixed_point_M_b_check.py", "m1"): "the mutation and planted checks of fixed_point_M_b.py (see FPMB): its balls are NOT "
        "bit-checked",
})
EXEMPT.update({
    ("b5_bounds.py", "point_checks"): "self-check at seeded random points in double precision: prints its verdict",
    ("b7_adjoint.py", "check", "@"): "the solve_ivp check in double precision: prints its error",
    ("b7_adjoint.py", "<module>", "from scipy.integrate import solve_ivp"): "the solve_ivp check in double precision: prints "
        "its error",
    ("b5_label.py", "numeric_label_variation"): "a double-precision control of the label variation, called by check_main: prints "
        "4 digits, feeds no stored output",
    ("b5_label.py", "rhs"): "right-hand side of the double-precision control numeric_label_variation",
    ("b5_label.py", "<module>", "from scipy.integrate import solve_ivp"): "imports of the double-precision control "
        "numeric_label_variation",
    ("b5_label.py", "<module>", "from scipy.linalg import eig"): "imports of the double-precision control numeric_label_variation",
    ("b5_label.py", "<module>", "from scipy.linalg import expm"): "imports of the double-precision control numeric_label_variation",
    ("b5_labelflow.py", "numeric_transport"): "the double-precision flow that check() compares the certified transport with: prints "
        "its differences, feeds no stored output",
    ("b5_labelflow.py", "rhs"): "right-hand side of the double-precision flow numeric_transport",
    ("b5_labelflow.py", "check"): "the comparison of the certified label matrix with the double-precision flow: prints its verdict",
    ("b5_labelflow.py", "<module>", "from scipy.integrate import solve_ivp"): "imports of the double-precision flow numeric_transport",
    ("b5_labelflow.py", "<module>", "from scipy.linalg import expm"): "imports of the double-precision flow numeric_transport",
    ("j1_labelflow_M3.py", "control"): "the comparison of the M = 1 run with the stored record of b5_labelflow.py in double precision: prints "
        "its verdict, feeds no stored output",
    ("j1_labelflow_M3.py", "compare"): "the comparison of the certified label matrix and kernel balls with the double-precision adjoint "
        "of j1_flow_M3.py: prints its verdict, feeds no stored output",
    ("b5_flow.py", "pertcheck"): "the planted check of the perturbation factor: a double-precision integration of a planted system "
        "against the ball bound; prints its verdict, feeds no stored output",
    ("b5_flow.py", "rhs"): "right-hand side of the planted system of pertcheck",
    ("b5_flow.py", "<module>", "from scipy.integrate import solve_ivp"): "import of the planted check pertcheck",
})
# stored certificate output from a script that no ENTRY runs
# .sin, .cos, .exp and .log of a ball in these scripts are routed through la.py (#1164); what is exempt is what la.py has no
# replacement for
_funcs("b5_bounds.py", _ball("b5_bounds_k0.3_Z0.0085.json (B5(1))"), {"run": ["ball ** x"]})
ASIN = ("one arb.asin of delta / 2 at 256 bits, radius 5.4e-80; arb.asin gave the same bits on dh370, mac and win2 in 90 of 90 probe "
        "lines (256 and 320 bits, radii 0 to 1e-1)")
_funcs("b8_bounds.py", _same("the B8 constants", ASIN + "; the same line, not run here (the script exits 1 on main)"), {"__init__": [".asin"]})
_funcs("b8m_bounds.py", _same("the B8 constants of the M = 1 model", ASIN), {"__init__": [".asin"]})
_funcs("b8m_lc.py", _same("b8m_lc_K4.log and .out (LC)", ASIN), {"__init__": [".asin"]})
GAMMA = ("arb.gamma at 300 bits, {rad}; arb.gamma gave the same bits on dh370, mac and win2 in 90 of 90 probe lines (256 and 320 "
         "bits, radii 0 to 1e-1). acb.gamma differs on mac from radius 1e-5 up, and no site here calls it")
_funcs("entire_cert_omega.py", _same("entire_cert_omega_real.json", GAMMA.format(rad="argument radius at most 2.6e-88")),
       {"ht_rule": [".gamma"], "ht_test": [".gamma"], "sensitivity": [".gamma"], "tail": [".gamma"], "run": [".gamma"]})
_funcs("entire_cert_rig.py", _same("the Rouche certificate of one zero (conditional, P5_scope.md)", GAMMA.format(rad="exact arguments, radius 0")),
       {"gcoef": [".gamma"], "planted": [".gamma"], "tail_bound": [".gamma"]})
_funcs("entire_cert_omega_probe.py", _same("the probes Q1 to Q4 of the review of #353 (printed)", GAMMA.format(rad="argument radius at most 1.7e-89")),
       {"q4": [".gamma"]})
_funcs("exact_sigma.py", _same("sigma_1 at D = infinity (printed)",
                               "acb.digamma at 256 bits, argument radius at most 3.4e-77; acb.digamma gave the same bits on dh370, mac and "
                               "win2 in 90 of 90 probe lines (256 and 320 bits, radii 0 to 1e-1)"), {"R_at": [".digamma"], "sum_F": [".digamma"]})
_funcs("exact_sigma.py", _same("sigma_1 at D = infinity (printed)",
                               "Hurwitz zeta, not probed and not reached: the partial fractions of F have simple poles only (five terms, "
                               "all of order 1), so sum_F takes the digamma branch"), {"sum_F": [".zeta"]})
_funcs("family_amps.py", _same("family_amps_K11_J500.json (a late-order refit, not an enclosure)",
                               "acb.lgamma at 1920 bits (3 x 640, above the probe's 256 and 320), where the file keeps only midpoints, so a "
                               "last-bit difference moves a fit and no bound; acb.lgamma gave the same bits on dh370, mac and win2 in 90 of "
                               "90 probe lines"), {"fit_coeffs": [".lgamma"]})
SINH = ("arb.sinh at {prec} bits, argument radius at most {rad}; arb.sinh gave the same bits on dh370, mac and win2 in 90 of 90 "
        "probe lines (256 and 320 bits, radii 0 to 1e-1){note}")
_funcs("route3_head.py", _same("the route 3 head sum, --scope and --check (printed, no file)", SINH.format(prec=256, rad="1.3e-73", note="")),
       {"P": [".sinh"], "majorants": [".sinh"]})
_funcs("route3_bound.py", _same("the closed form of P at three nu in --lemmas (printed)",
                                SINH.format(prec=128, rad="5.3e-36 (nu 21)", note="; 128 bits is below the probe's 256, and the call takes "
                                            "only a 30-digit midpoint, compared with mpmath at the tolerance 1e-25")),
       {"P_closed": [".sinh"]})
# sympy's Pow.exp, the exponent of a power: an attribute, not a call
SYMEXP = "sympy's Pow.exp (the exponent of a power): an attribute read, not a call of exp"
_funcs("exact_sigma.py", SYMEXP, {"ev": [".exp"]})
_funcs("route3_cancel.py", SYMEXP, {"ser": [".exp"]})
SQ = "a ball or an mpmath value squared (exact): the scanner reads the float literal in the base as the base's type"
_funcs("exact_sigma.py", SQ, {"remainder_sup": ["float ** x"]})
_funcs("route3_bound.py", SQ, {"r_m": ["float ** x"], "rho_pm": ["float ** x"], "lemmas": ["float ** x"]})
_funcs("route3_head.py", SQ, {"r": ["float ** x"]})
_funcs("entire_cert_omega.py", "mpmath mpf ** an integer (pure Python): the scanner reads float() in the base as a float",
       {"run": ["float ** x"]})
_funcs("entire_cert_omega.py", "python-flint's version string for the header", {"run": ["__import__()"]})
_funcs("entire_cert_omega_probe.py", "python-flint's version string for the header", {"main": ["__import__()"]})
_funcs("route3_tuned.py", "os.path through __import__ to set sys.path", {"<module>": ["__import__()"]})
# route3_late.py (#361): float64 majorants of a proved inequality chain, not a certificate. Every bound carries the factor 1 + 1e-9 and its
# weights t_l t_{n-l} / t_n come from cumulative logs (relative error below 1e-12), so a platform's ulp moves no verdict; the exact lapse,
# rest and increments it compares with are acb balls
EXEMPT[("route3_late.py", None)] = ("float64 majorants (numpy, math) of an inequality chain checked against acb balls: every bound carries the factor "
    "1 + 1e-9 and the weights come from cumulative logs with relative error below 1e-12, so a platform's ulp moves no verdict; no ENTRY or step 5 "
    "command runs it, and it is not a certificate")
# route3_open.py (#361): the same kind of float64 majorants as route3_late.py (every bound carries the factor 1 + 1e-9, the weights come from cumulative
# logs); the slope of ln c on nu goes through la.polyfit, and the planted per-step factors are exact powers of a float
EXEMPT[("route3_open.py", None)] = ("float64 majorants (numpy, math) of an inequality chain checked against acb balls: every bound carries the factor "
    "1 + 1e-9 and the weights come from cumulative logs with relative error below 1e-12, so a platform's ulp moves no verdict; the slope of ln c on nu "
    "(a quoted fit) goes through la.polyfit; no ENTRY or step 5 command runs it, and it is not a certificate")
# route3_abs.py (#361): a forecast, not a certificate. The recursion is float64 (numpy, math) with sups on a grid; its soundness gates compare every bound with
# acb tables at the factor 1 + 1e-9; the slopes, the rate readers and the pole fit go through la.polyfit and la.lstsq; the planted series are exact powers of a float
EXEMPT[("route3_abs.py", None)] = ("float64 recursion of absolute-value bounds (numpy, math), a forecast checked against acb tables at the factor 1 + 1e-9; "
    "every quoted fit goes through la.polyfit or la.lstsq; the planted series are exact powers of a float; no ENTRY or step 5 command runs it, and it is not a certificate")
# route3_signed.py (#361): float64 majorants (numpy, math) of the plain recursion of the tuned tables, compared with the dump's tables at the factor 1 - 1e-12
# and 1 - 1e-9; a platform's ulp moves no verdict (the per-step ratios are 3.7 to 4.3 times below the bar). The numbers that are quoted as certified come from
# --self_arb (acb and arb balls). The series reader's fit goes through la.lstsq; the planted series are exact powers of a float
EXEMPT[("route3_signed.py", None)] = ("float64 majorants (numpy, math) of an inequality chain checked against acb tables at the factors 1 - 1e-12 and 1 - 1e-9, "
    "so a platform's ulp moves no verdict; the certified numbers come from the arb mode (--self_arb); the reader's fit goes through la.lstsq; the planted series "
    "are exact powers of a float; no ENTRY or step 5 command runs it, and it is not a certificate")
# route3_super.py (#361): the arb modes (--table, --template, --tailconst) raise exact positive balls (arb(m), 1/50, sqrt of them) to integer powers, never a ball
# that contains 0; the float64 modes (--referee c, --h1scan, --l0drift, --peak) use numpy products and errstate for diagnostics against the dump, and carry no certificate
EXEMPT[("route3_super.py", None)] = ("arb modes raise exact positive balls to integer powers (the python-flint 0.9.0 pitfall needs a ball containing 0); the float64 modes "
    "are diagnostics against the dump, checked with margins of many orders; no ENTRY or step 5 command runs it, and it is not a certificate for a fit")
# route3_lemmaz_check.py (#361): mpmath at 400 digits (eps and r0 are mpf), and one arb power, of the exact positive ball rho = 6/5
EXEMPT[("route3_lemmaz_check.py", None)] = ("powers of mpf numbers by integers, and one arb power of the positive ball 6/5, which does not contain 0; "
                                             "no matrix and no 80-bit float")
# route3_lemmaz_rev.py (#361): a review script, a second implementation of route3_super.py's Lemma Z modes by design; arb powers of exact positive balls by integers or by
# a half-integer order (q^(m/2)), the series exp and inverse of a ball polynomial with constant term 1, the exp/log/lgamma of positive balls in the B2 kernel sum, np.convolve
# and np.abs on float64 composition sums in --weights (a ratio gated at 1 with a margin of 3, and an equality gate of 1e-12); values at midpoints, nothing it prints is
# a certificate, and no ENTRY or step 5 command runs it
EXEMPT[("route3_lemmaz_rev.py", None)] = ("a review script (independent second implementation, #361): arb powers of exact positive balls, series exp and inverse, exp, log and "
    "lgamma of positive balls for a sum of values; float64 np.convolve and np.abs for a gated ratio in --weights; midpoint values, not a certificate, and no ENTRY or step 5 "
    "command runs it")
# route3_cut_group.py (#361): the proof of the cut-tail group bound. Logs, exps, lgammas and exact positive balls to integer or half-integer powers in arb (the enclosures
# are used as bounds with margins of 40 nats and more; the exponent inequality is a branch and bound whose boxes avoid the log singularities); float64 np/math logs of the
# direct group sums and a random Stirling test, gated with margins of many orders; nothing it prints is a fit, and no ENTRY or step 5 command runs it
EXEMPT[("route3_cut_group.py", None)] = ("a proof script (#361): arb log, exp and lgamma of positive balls and powers of exact positive balls, used as bounds with margins of tens of nats; "
    "float64 logs of the direct group sums, checked with a tolerance of 1e-9 against the proof's own bound; not a certificate, and no ENTRY or step 5 command runs it")
# route3_super_interval.py (#361): route3_super.py's steps with omega a ball. arb log and lgamma of positive balls in the level gate (margin of 9.65 decades, read with the ball's
# lower end), powers of exact positive balls by integers (eps ** r), a getattr that forwards to flint.arb, and math.log of float64 ratios in the finite-difference reading
# (--fd_table, "not a bound", gated by nothing); nothing is a fit, and no ENTRY or step 5 command runs it
EXEMPT[("route3_super_interval.py", None)] = ("a proof driver (#361): arb log and lgamma of positive balls for a gate read at its lower end, integer powers of exact positive balls, "
    "a forwarding getattr; float64 math.log in a finite-difference reading that is not a bound; not a certificate for a fit, and no ENTRY or step 5 command runs it")
# route3_interval_check.py (#361): a second reader's point-value check of route 3 on an interval of omega. Sums of nonnegative terms in 80-bit np.longdouble (np.convolve, sqrt, log,
# exp of positive numbers; arrays carry a factor S^l, which commutes with the convolution), gated against literal arb sums at 300 bits (1e-15) and against the stored true tables
# (a lower bound by 1.07); math.log, lgamma and expm1 in the scalar inequality (F) of lemmaZ_cut_group.md with margins of nats; no fit, no matrix, and no ENTRY or step 5 command runs it
EXEMPT[("route3_interval_check.py", None)] = ("a review script (#361): longdouble sums of nonnegative terms rescaled by S^l, gated against arb literal sums and stored tables; "
    "math log/lgamma in the scalar inequality (F), margins of nats; not a fit, not a certificate, and no ENTRY or step 5 command runs it")
# lemmaz_group_second.py (#361): the second test of the cut-tail group bound, by a different route (arb_poly products of nonnegative coefficients, a branch and bound on
# Lemma E by interval boxes, the scalar inequality (F) of the proof); arb log, exp and lgamma of positive balls and exact positive balls to integer powers; float64 math and
# numpy logs in --consts (a random Stirling test against exact lgamma) and --l2 (the proof's bound D_S against the true cut part, tolerance 1e-9), printed as midpoints
EXEMPT[("lemmaz_group_second.py", None)] = ("a review script (#361, second implementation): arb log, exp and lgamma of positive balls and powers of exact positive balls, used as bounds "
    "with margins of tens of nats; float64 math and numpy logs in --consts and --l2, gated with margins of nats or the tolerance 1e-9; not a fit, and no ENTRY or step 5 command runs it")
# lemmau_second.py (#361): the second implementation for the review of Lemma U and L1 to L5; arb zeta and log of positive exact balls and exact positive balls to integer powers
# (pair-sum bounds, with margins of 0.01 and more); float64 numpy/math logs and exps of the sums of 10.10.2 and of the head weights, a float64 fixed-point iteration, and
# sympy polynomial identities; every printed ratio is a comparison with a margin of 1e-5 or more or a midpoint; not a fit, and no ENTRY or step 5 command runs it
EXEMPT[("lemmau_second.py", None)] = ("a review script (#361, second implementation): arb zeta and log of positive balls and powers of exact positive balls (pair sums, margins of 0.01 and more); "
    "float64 numpy and math logs and exps in the sums of 10.10.2 and the head weights, compared with the tolerance 1e-5 or printed as midpoints; not a fit, and no ENTRY or step 5 command runs it")
_funcs("route3_head.py", "a table and a slope fit in double precision, and a check with the tolerance 1e-12 (far above the "
       "ulp noise of the platform): prints", {"scope": ["math.exp", "math.log"], "lemmas": ["math.log"]})
# the (H_T) and (H_omega) rules of entire_cert_omega.py are float64 fits whose constants are rounded outward to 3 to 4 digits
# (up, down: a margin of 1e-12) before use and are then tested in balls (ht_test, T2 to T4); a platform ulp changes a stored
# constant only when the raw value lies within 1e-12 of a rounding boundary (not measured)
RULE = ("a float64 fit or sample whose result is rounded outward to 3 to 4 digits before use (up, down: a margin of 1e-12) and "
        "is then tested in balls (ht_test, T2 to T4): an ulp of the platform changes a stored constant only when the raw "
        "value lies within 1e-12 of a rounding boundary (not measured). NOT bit-identical (#1164), outside the closure of ENTRIES")
_funcs("entire_cert_omega.py", RULE, {"ratio_fit_w": ["np.linalg.lstsq"], "hw_rule": ["np.abs", "np.exp", "np.polyval"]})
# review scripts: independent implementations by design (AGENTS.md), shared code with nothing in the ENTRIES, run by hand
MPIV = ("a review script on mpmath.iv (pure Python, outward rounding: no FLINT, no libm); the scanner cannot tell its method calls "
        "(.exp, .log, .sin, .cos, .matmul) from a ball's, and no ENTRY or step 5 command runs it")
EXEMPT.update({(f, None): MPIV for f in (
    "entire_cert_omega_check.py", "review_p2/p2_b7.py", "review_p2/p2_b8.py", "review_p2/p2_common.py", "review_p2b/p2b_alg.py",
    "review_p2c/p2c_b5.py", "review_p2c/p2c_cover.py", "review_p6/constants.py", "review_p6/head.py", "review_p6/interior.py",
    "review_366/arc_p2b8.py")})
# float64 sites in review scripts that otherwise run on mpmath: each only picks a candidate, a count or a step, or formats a number
EXEMPT.update({
    ("review_p2c/p2c_cover.py", "g4_cells", k): "float64 cell centres only order the discs tried first (the six nearest); each cell "
        "is then proved inside a disc in intervals (cell_in_disc), so a platform changes at most the number of bisections"
    for k in ("math.cos", "math.sin", "float ** x")})
EXEMPT.update({
    ("review_39/check_6b1.py", "design", k): "design() chooses the disc rows and the count K of rays in float64; the rows are then "
        "proved by the disc lemma in mpmath intervals, so a platform changes at most which valid design is built"
    for k in ("float ** x", "math.acos")})
EXEMPT.update({
    ("review_39/ray_hp.py", "main", "** with a float exponent"): "a high-precision control, NOT rigorous (its docstring): the step "
        "length is estimated from the coefficients in float64 and the endpoint is compared with the stored box",
    ("review_p6/model.py", "literal", ".rgamma"): "C is mpmath's mp or iv context (pure Python)",
    ("review_p6/model.py", "_decimal", "math.log10"): "the decimal exponent of a Fraction for printing; the while loops after it "
        "correct it exactly",
})
WEIGHT = ("a review script: a float64 eigenvalue, solve or power iteration only proposes a positive weight (or a candidate h), "
          "and the bound that follows is evaluated in exact rational arithmetic or in balls from the weight as given, so its "
          "verdict does not depend on the platform's bits; no ENTRY or step 5 command runs it")
EXEMPT.update({(f, None): WEIGHT for f in (
    "review_p2/p2_lc.py", "review_p2/p2_perron.py", "review_p2b/p2b_lc.py", "review_p2b/p2b_lcj.py", "review_p2c/p2c_theta0.py",
    "review_p2c/p2c_b8_boot.py")})
EXEMPT[("m7_wind.py", None)] = (
    "numerics, not a certificate (its docstring; #1272): float64 phases of the tuned outer residual r1 count its winding on an "
    "(A, w) grid, and a count is reported only when every phase step is below the run's max_step bar in degrees (UNDECIDED "
    "above it), so one ulp of a phase moves no count; math.degrees only prints or compares with that bar; no ENTRY or step 5 "
    "command runs it")
REVIEW = ("a review script, an independent implementation by design (AGENTS.md): it shares no code with la.py or the ENTRIES, no "
          "ENTRY or step 5 command runs it, and its balls and double-precision cross-checks are NOT bit-checked; its verdict is "
          "the pass of its own bound")
EXEMPT.update({(f, None): REVIEW for f in (
    "review/rv_jump_xi1.py", "review/rv_krawczyk_recheck.py", "review/rv_residual_modp.py", "review_1079/perturb_box.py",
    "review_1079/sets_check.py", "review_189/stored.py", "review_39/b_float.py", "review_39/controls.py",
    "review_39/lohner_float.py", "review_867/rv_system.py", "review_M2_misc.py", "review_M2_remainder.py",
    "review_a3/rv3_lohner_step.py", "review_p2c/p2c_b5_compare.py",
    "review_p2c/p2c_b8_alg.py", "review_p2c/p2c_disc.py", "review_p2c/p2c_disc_11_1_growth.py", "review_p2c/p2c_h8.py",
    "review_366/arc_p2c.py", "b5_flow_review.py", "b5_path_review.py")})
# b8_alg_check.py, b8_lc_probe.py, b8_lc_second.py (#364, proof/B8_algebra_review.md): review probes of the B8 bound algebra and of Lemma LC's closure; the
# comparators are mpmath at 40 to 110 digits, python-flint balls for the inputs; each exits non-zero when its own planted or independent value disagrees
REV364 = ("a review probe of the B8 bound algebra and Lemma LC's closure (#364, proof/B8_algebra_review.md): mpmath at 40 to 110 digits compares the "
          "certificate's bound with a truth the probe plants or computes on its own, and python-flint balls only carry the certificate's inputs; the "
          "verdict is the probe's own exit code, with a --mutate control that exits 1; no ENTRY or step 5 command runs it")
EXEMPT.update({(f, None): REV364 for f in ("b8_alg_check.py", "b8_ell_check.py", "b8_lc_probe.py", "b8_lc_second.py")})
# b1_ustar_M_rev.py, b1_ustar_M_rev_exact.py (#366, proof/B1_ustar_M_review.md): the bound e^G of (S1) is python-flint balls; the functions below are
# double-precision controls of it (the inner variational system integrated with scipy, its rates differentiated by central differences, one 2 x 2
# solve) that print and gate the exit code, and the exact-system test is mpmath; numerical evidence, no ENTRY or step 5 command runs them
B1MR = ("double-precision controls of the review of (M) (#366, proof/B1_ustar_M_review.md): scipy integrates the inner variational system and numpy "
        "differentiates its rates by central differences and solves a 2 x 2 system, to compare with the ball bound e^G; they print, gate an exit code "
        "and write a JSON of their own numbers; numerical evidence, no ENTRY or step 5 command runs them")
_funcs("b1_ustar_M_rev.py", B1MR, {"np_rates0": ["np.linalg.solve"], "np_state": ["np.polyval"], "inner_residual": ["np.exp", "np.abs"], "jacobian_sampled": ["np.random.default_rng", "np.exp"],
       "planted_amplification": ["np.exp"], "rhs": ["@"], "chain_G": ["math.log", "math.exp"], "<module>": ["from scipy.integrate import solve_ivp"]})
EXEMPT[("b1_ustar_M_rev_exact.py", None)] = B1MR
EXEMPT[("review_366/arc_numbers.py", None)] = (
    "a review script that prints numbers derived from stored scan records (n0^0.3, P_S by region, margins) for the #366 note; "
    "no ENTRY or step 5 command runs it, and its printed values are not bit-checked")
# review_M2_d2mid.py, which step 5 runs for the M = 5 w0 and chart controls, imports review_M2_indep.py and calls its jump_rows,
# lohner_apply and assemble. Those have no site, so this file is exempt by function, and a site added to them is reported
_funcs("review_M2_indep.py", REVIEW.replace("no ENTRY or step 5 command runs it", "no ENTRY or step 5 command runs this function"),
       {"leg_xi": [".exp"], "start": [".exp"], "integrate": ["float ** x", "** with a float exponent"],
        "compare": ["** with an exponent not proved int"], "cn": ["** with an exponent not proved int"],
        "main": ["** with an exponent not proved int"]})
EXEMPT[("review_p2/p2_lc_fix.py", None)] = ("a P2 REVIEW COPY of b8m_lc.py, NOT an independent implementation (its docstring): "
    "contraction_check keeps the numpy eigenvalue and solve that b8m_lc.py had before #1158 routed them through la.py; run by "
    "hand for proof/P2_review.md, no ENTRY or step 5 command runs it")
CONE_BOUNDS = ("float64 sample tests of the bounds of proof/EXISTENCE_CONE.md (#1335): numpy samples on random analytic data, compared "
               "with the bounds; numerical evidence, certifies nothing, and writes only a small JSON of its own numbers")
EXEMPT[("cone_cert_bounds.py", None)] = CONE_BOUNDS
CONE_ENCL = ("ball enclosures of the cone route (#1335): cosh, sinh, cos, sin, exp and non-integer powers of balls, valid on each platform "
             "and not bit-identical (their last digits are not claimed, #1164); the float64 parts (numpy, @) only compare the enclosure "
             "with the float64 flow and decide nothing; nothing here is in the claim of #1159")
EXEMPT[("cone_cert_window.py", None)] = CONE_ENCL
EXEMPT[("cone_cert_series.py", None)] = CONE_ENCL
CONE_F64 = ("float64 numerics of the cone route's orbit, linear pass and closing test (#1335): numpy solves the chord step and forms the "
            "monodromy products with an entrywise rounding bound (cone_cert_linear.py blas checks the bound against exact products), and the "
            "closing test takes S and K2 as inputs; numerical evidence, not the claim of #1159, and the status of each number is in "
            "proof/EXISTENCE_CONE.md section 6.4")
for _f in ("cone_cert_orbit.py", "cone_cert_linear.py", "cone_cert_majorant.py", "cone_cert_close.py"):
    EXEMPT[(_f, None)] = CONE_F64
RINGPF = ("the closed-ray certificate of #1335 (proof/RING_END_PROOF.md): FLINT balls at 160 bits, whose cos, sin, acos and sqrt are rigorous "
          "enclosures on every platform but whose endpoints are NOT checked bit for bit across platforms (not in the claim of #1159); "
          "no ENTRY or step 5 command runs it")
EXEMPT[("ring_end_cert.py", None)] = RINGPF
EXEMPT[("ring_end_twist_float.py", None)] = (
    "float64 RK4 orbits of the half-echo map, an independent numerical check of the twist coefficient of ring_end_cert.py (#1335 claim 5, "
    "numerical evidence, its docstring): numpy solves, angles and means that print; no ENTRY or step 5 command runs it")
# `**` with an exponent not proved int (#1164). A ball to an int power is arb_pow_ui, repeated multiplication in FLINT with no
# transcendental; a ball to a ball or float power calls exp and log (arb_pow) and is routed through la.pow_arb. The base is a
# ball unless the reason says otherwise
POWK = "** with an exponent not proved int"


def _pow(reason, files):
    """files is {file: [function, ...]}: the sites of the kind POWK in those functions"""
    for f, fns in files.items():
        _funcs(f, reason, {fn: [POWK] for fn in fns})


# implosion_r_enclose.py, the enclosure of r(3)(7/5): not independently reviewed, outside the closure of ENTRIES
_pow("a ball to an int power: NT is the series order (an int option) and a, b are the int exponents of a monomial of the "
     "field (keys of the series data), so FLINT multiplies (arb_pow_ui); 10 ** d is an int to an int digit count, for "
     "printing the interval outward", {"implosion_r_enclose.py": ["compute_bounds", "chk_tail_honesty", "outward"]})
_funcs("implosion_r_enclose.py", "a selftest cross-check, not part of the proof: loads shoot_mp.py by path and steps its "
       "orbit in mpmath", {"<module>": ["import importlib.util"],
                           "load_shoot": ["importlib.util.spec_from_file_location", "importlib.util.module_from_spec"],
                           "chk_orbit": [POWK]})

_pow("a ball to an int power: the exponent is a series degree, an order or a count (a loop index, a key of the series data, an "
     "int option), so FLINT multiplies (arb_pow_ui) and calls no transcendental. pow_audit.py (choptuik-large-d-raw: I1164-dh170/fixes/f1/pow_audit.py), a hook on every ** run over "
     "chains A to G of la_chain_hashes.py, saw only ints at the sites those chains reach; the sites they do not reach were "
     "read, not run", {
         "b5_bounds.py": ["cell_inner"], "b5_label.py": ["cell_data"], "b7_adjoint.py": ["eta_bounds", "step"],
         "b8_alg.py": ["_merge", "_theta_far", "mk", "term_sup"], "b8_atoms.py": ["wval"],
         "b8_bounds.py": ["kernel_consts", "mk", "msup"], "b8_formal.py": ["bx"], "b8m_atoms.py": ["wv"],
         "b8m_bounds.py": ["kernel_consts"], "b8m_formal.py": ["pmulx"], "b8m_h8.py": ["tm_cinv"],
         "b8m_lc.py": ["evaluate", "kernel_lc", "supLn"], "certify_M2_lohner.py": ["_step"], "certify_M_lohner.py": ["_step"],
         "entire_cert_omega.py": ["gk", "ht_test", "run"], "exact_sigma.py": ["ev"],
         "fixed_point.py": ["__add__", "eta_bounds", "intbound", "start_values", "tail_maj"], "fixed_point_M.py": ["eta_bounds"],
         "lemma6_jump.py": ["main"], "lemma6_jump_M.py": ["main"], "lemma6_sector.py": ["intbound_strict"],
         "lemma6_sweep.py": ["start_box"], "lemma6b1_cover_M.py": ["ebs", "start_box"],
         "lemma6b1_disc.py": ["certify"], "lemma6b1_disc_M.py": ["certify"],
         "validated_int.py": ["step"]})
_pow("a power with a range index as its exponent (k in range(4, 25) with m in range(k + 1); k in range(nu, K + 1, 2)) in a printing "
     "script that no ENTRY runs, where the same name is also a comprehension variable over data (a printed row, a key split into "
     "ints), so the int prover reads the name as bound twice", {
         "entire_cert_omega_probe.py": ["q4"], "tail_harmonics.py": ["<module>"]})
_pow("a ball to an int power in a script that no ENTRY runs and that writes no certificate output (FPMB, a second implementation "
     "by design): the exponent is a loop index, an order or a count; read, not run", {
         "fixed_point_M_b.py": ["_forcing", "absup", "fast_norm", "kernel_check", "slow_norm"]})
_pow("an mpmath mpf or mpc to a power (pure Python integer arithmetic: no libm, the same bits on every platform); "
     "prints, or writes a file that is not a certificate", {
         "b3_borel_scan.py": ["clean", "scan"], "b3_pair_fit.py": ["series"], "b3_pole_stability.py": ["<module>"],
         "b3_strip_check.py": ["poles"], "homega_interp.py": ["interp_coeffs"]})
_pow("a sympy expression to a power (exact symbolic arithmetic: no float, no ball)", {
         "b3_taylor_rational.py": ["<module>"], "inner_corrections.py": ["<module>", "series"],
         "exact_sigma.py": ["sum_F", "sup_in_x"]})
_pow("a Fraction or an int to an int power (exact): formats a decimal string", {
         "outward.py": ["_sig"], "review_a3/rv3_krawczyk_exact.py": ["round_fr"], "review_p6/model.py": ["_decimal"]})
_pow("a review script (see REVIEW): a power of an mpmath, sympy or Fraction value, or an int power of a ball (a degree, an order "
     "or a count); no ENTRY or step 5 command runs it", {
         "review/rv_fixed_point_audit.py": ["<module>"], "review/rv_kernel_bounds.py": ["intbound_spot", "op_bounds"],
         "review/rv_taylor_step.py": ["lohner_parts"], "review_867/rv_kernel.py": ["I_n", "main", "offbyone"],
         "review_867/rv_lipschitz.py": ["fast_value", "slow_value"], "review_p2/p2_formal.py": ["peval", "run"],
         "review_p2/p2_identities.py": ["ev"], "review_p2b/p2b_atoms_cmp.py": ["ev"], "review_p2b/p2b_series.py": ["ev"],
         "review_p2c/p2c_b8_series.py": ["peval", "ptheta"],
         "review_p6/explicit.py": ["check_numeric", "coeff_iv", "combine", "complex_eval"]})
_pow("a float power whose result is rounded to an int sample point: (hi / lo) ** (k / 8) over J = 200 to 2000 (16 pairs) and "
     "J / 4 * 4 ** (k / 127) at J = 600 and 1600 give the same points as mpmath at 60 digits, and the nearest value to a "
     "half-integer is 1.3e-4 away, over 1e8 ulps, so a libm ulp moves none (choptuik-large-d-raw: I1164-dh170/fixes/pow_samples.txt)",
     {"route3_cancel.py": ["wmax"], "route3_growth.py": ["measure"]})
_pow("the double-precision lateral solver of precond (its docstring: not rigorous, any matrix is allowed, libm and BLAS are not "
     "routed)", {"validated_int.py": ["G"]})
# the M = 3 reviews of #354 (notes/P2_remaining.md 8-10): run by hand, no ENTRY or step 5 command runs them
IVPOW = ("an mpmath.iv ball (pure Python, outward rounding: no FLINT, no libm) to a power whose exponent is an int built from "
         "degrees and loop indices that the scanner cannot prove")
EXEMPT.update({(f, None): MPIV for f in ("review_354/compare.py", "review_354/discs_m3/cover_m3.py")})
_funcs("review_354/discs_m3/cover_m3.py", "a copy of review_p2c/p2c_cover.py's g4_cells: float64 cell centres only order the discs "
       "tried first (the six nearest); each cell is then proved inside a disc in intervals (cell_in_disc), so a platform changes "
       "at most the number of bisections", {"g4_cells": ["math.cos", "math.sin", "float ** x"]})
EXEMPT.update({
    ("review_354/discs_m3/disc_m3.py", "lemma_d"): "a second implementation of lemma D in balls: r ** k, r ** (k - n) and "
        "r ** (n + 1) raise an arb to a Python int (k from range, n an int argument), which FLINT does by multiplication with no "
        "transcendental; top ** (-1 / n) is the float root test, returned as root and printed, deciding nothing",
    ("review_354/discs_m3/disc_m3.py", "centre"): "the disc centre rho e^{-3 pi i (1 - t) / 4} of a stored row, an acb exp in "
        "FLINT; lemma D is then proved in balls around the centre as computed, so the verdict holds for those discs. Its "
        "--checkeq mode imports lemma6_usys_M only to compare right-hand sides; the review's balls are NOT bit-checked",
    ("review_354/sector_m3/audit.py", None): "(P5) the term audit and (P5b) group check in double precision, a test and not a "
        "proof (its docstring): sampled values of each group's operator against its majorant entry, with a bar",
    ("review_354/sector_m3/compare.py", "main", "np.linalg.eigvals"): "the spectral radii of the certificate's and this "
        "review's Lipschitz matrices, printed and saved beside the weighted norms; no test reads them",
    ("review_354/sector_m3/geom.py", "check"): "(P4): the radii and g0 in mpmath.iv (iv.sin; pure Python, no FLINT, no libm), "
        "then a float64 test of the polar form against the definition at 20000 random points outside a 1e-12 margin, which can "
        "only report a mismatch",
    ("review_354/sector_m3/maj.py", "perron_weights"): WEIGHT,
    ("review_354/sector_m3/maj.py", "kern_ray"): MPIV,
    ("review_354/sector_m3/review.py", "main"): "the float64 sample points z of the (P5) audit and the (P5b) group check "
        "(audit.py, double precision, a test)",
})
_funcs("review_354/sector_m3/series.py", "(P0) float64 cross-checks of this review's right-hand side and truncated series "
       "against solver/inner_stokes/inner_np.py at random and fixed points: relative differences against a bar, a test and "
       "not a proof", {"check_system": ["np.random.default_rng", "np.exp", "np.abs"], "check_series": ["np.exp", "np.abs"]})
_pow(IVPOW, {"review_354/sector_m3/maj.py": ["inv_bound", "prove"],
             "review_354/sector_m3/compare.py": ["vec", "lipschitz_collapsed"]})
_pow("a stopping tolerance or difference step 10^-(dps - c) in mpmath's mp (pure Python; mp.dps is an int): it only decides "
     "when the iteration that builds a candidate V or Perron vector stops; the certificate check runs on exact Fractions",
     {"review_354/phi_prime.py": ["fixed_point", "jacobian", "perron"]})
_funcs("jarc_check.py", "the sampled second implementation of Gamma (proof/J_arc.md 4): n = e^L0 and the x grid are sample points and an input at "
       "800 bits, not bounds; the check compares its sampled values with the certificate's bounds and derives no bound from them",
       {"main": [".exp", "** with an exponent not proved int", "math.exp", "math.log"]})
# What the scan reports. A numpy, math, cmath or scipy attribute outside the lists of exact operations is a site (the lists
# fail closed: an operation not named is reported). The names below are operations whose result is the same on every
# platform for every argument type: constants, shape and indexing operations, comparisons, rounding to an integer (round
# works on the parts of a complex number separately, with rint and IEEE multiplication), fabs (real arrays only: it raises
# TypeError on a complex one, which is why it is on the list and abs is not). Not on the list: abs, absolute, sign and sqrt,
# since on a complex array numpy calls libm (hypot, csqrt); isclose and allclose, which use abs; sums, products and dot
# products over an array (their order of evaluation is a platform choice); and the transcendentals. math.sqrt is on its list
# because it takes real arguments only (TypeError otherwise) and IEEE 754 requires it correctly rounded.
NP_OK = {"array", "asarray", "zeros", "ones", "eye", "arange", "empty", "full", "copy", "pi", "e", "inf", "nan", "isnan", "isfinite",
         "isinf", "fabs", "conj", "conjugate", "real", "imag", "round", "around", "floor", "ceil",
         "max", "min", "maximum", "minimum", "argmax", "argmin", "ix_", "where", "concatenate", "hstack", "vstack", "stack",
         "float64", "complex128", "uint64", "int64", "intp", "iscomplexobj", "isrealobj", "set_printoptions", "nan_to_num", "ndarray",
         "diag", "sort", "reshape", "transpose", "shape", "ndim", "size", "any", "all", "logical_and", "logical_or", "nonzero",
         "flatnonzero", "take", "ones_like", "zeros_like"}
MATH_OK = {"pi", "e", "tau", "inf", "nan", "ceil", "floor", "fabs", "isfinite", "isnan", "isinf", "copysign", "ldexp", "frexp",
           "trunc", "isclose", "gcd", "comb", "factorial", "fsum", "sqrt", "nextafter"}
# a ball (arb, acb, series), mpmath-free method whose result depends on FLINT's evaluation of a transcendental of a ball
TRANSC = {"sin", "cos", "tan", "cot", "sec", "csc", "sin_pi", "cos_pi", "tan_pi", "cot_pi", "sin_cos", "sinc", "exp", "expm1",
          "exp_pi_i", "log", "log1p", "log_gamma", "atan", "asin", "acos", "atan2", "sinh", "cosh", "tanh", "coth", "asinh", "acosh",
          "atanh", "gamma", "lgamma", "rgamma", "digamma", "zeta", "polylog", "erf", "erfc", "erfi", "ei", "ci", "si", "li",
          "hypgeom", "hypgeom_u", "hypgeom_1f1", "hypgeom_2f1", "hypgeom_0f1", "bessel_j", "bessel_y", "bessel_i", "bessel_k",
          "airy", "legendre_p", "legendre_q", "pow", "root", "agm", "elliptic_k", "elliptic_e", "lambertw", "dot", "matmul",
          "einsum", "tensordot", "inner", "vdot"}
# modules whose functions are the replacements or are deterministic by construction
SAFE_ROOTS = {"la", "detla", "mp", "mpmath", "sympy", "sp"}
NP_ROOTS, MATH_ROOTS, OTHER_ROOTS = {"numpy"}, {"math"}, {"cmath", "scipy"}


def rel(f, root=HERE):
    """the key of a file in EXEMPT and in the output: its path from solver/proof, with / as separator"""
    return os.path.relpath(f, root).replace(os.sep, "/")


def imported(tree):
    """the top-level module names that a module imports (absolute imports only)"""
    out = []
    for nd in ast.walk(tree):
        out += ([a.name for a in nd.names] if isinstance(nd, ast.Import) else
                [nd.module] if isinstance(nd, ast.ImportFrom) and nd.module and nd.level == 0 else [])
    return [m.split(".")[0] for m in out]


def load(paths, root=HERE):
    """{path: tree} of the given files and of the modules they import, found beside the importing file or in root (the places
    python looks for a script's own modules: its directory, and the directory the step 5 commands run from)"""
    files, todo = {}, list(paths)
    while todo:
        f = todo.pop()
        if f in files or rel(f, root) in SKIP_FILES:
            continue
        with open(f, encoding="utf-8") as fh:
            files[f] = ast.parse(fh.read(), f)
        for m in imported(files[f]):
            for d in (os.path.dirname(f), root):
                c = os.path.join(d, m + ".py")
                if os.path.exists(c):
                    todo.append(c)
                    break
    return files


def step5_scripts(root=HERE, cmds=None):
    """the scripts named in the commands of step5_inventory.STEPS, which run from root"""
    if cmds is None:
        sys.path.insert(0, HERE)
        import step5_inventory
        cmds = [st["cmd"] for st in step5_inventory.STEPS]
    return sorted({os.path.normpath(os.path.join(root, m)) for c in cmds for m in re.findall(r"[\w./-]+\.py\b", c)})


def discover(root=HERE, cmds=None):
    """{path: tree} of every module that is scanned: all *.py under root, the scripts of the step 5 commands (a missing one is an
    error) and what they import"""
    paths = [os.path.join(d, f) for d, dirs, fs in os.walk(root) for f in fs if f.endswith(".py") and "__pycache__" not in d]
    named = step5_scripts(root, cmds)
    missing = [f for f in named if not os.path.exists(f)]
    if missing:
        raise SystemExit(f"check_la_sites: step5_inventory names scripts that do not exist: {missing}")
    files = load(paths + named, root)
    for q in QUOTED_FITS:                                   # only where the tree is the repository's (the selftest's temporary trees have none)
        f = os.path.normpath(os.path.join(root, q))
        if os.path.exists(f):
            with open(f, encoding="utf-8") as fh:
                files[f] = ast.parse(fh.read(), f)
        elif root == HERE:
            raise SystemExit(f"check_la_sites: QUOTED_FITS names a script that does not exist: {q}")
    return files


def claim():
    """the files of the claim of #1159: the import closure of the ENTRIES"""
    return load([os.path.join(HERE, e) for e in ENTRIES])


def false_premise(exempt=None):
    """the files exempt as a whole by a reason that says no ENTRY or step 5 command runs them (REVIEW, WEIGHT) that the ENTRIES
    or a step 5 command do run or import: there the blanket key hides sites whose output is checked or quoted"""
    run = {rel(f) for f in claim()} | {rel(f) for f in load(step5_scripts())}
    return sorted(k[0] for k, v in (EXEMPT if exempt is None else exempt).items()
                  if k[1] is None and v in (REVIEW, WEIGHT) and k[0] in run)


def aliases(tree):
    """(alias -> module root of every `import X [as Y]`, the import statements that are sites in themselves)"""
    amap, bad = {}, []
    roots = NP_ROOTS | MATH_ROOTS | OTHER_ROOTS | {"operator", "importlib"}
    for nd in ast.walk(tree):
        if isinstance(nd, ast.Import):
            for al in nd.names:
                root = al.name.split(".")[0]
                amap[al.asname or root] = root
                if root in roots and (("." in al.name) or root in ("operator", "importlib")):
                    bad.append((nd.lineno, "import " + al.name))
        elif isinstance(nd, ast.ImportFrom) and nd.module and nd.level == 0 and nd.module.split(".")[0] in roots:
            root = nd.module.split(".")[0]
            for al in nd.names:
                ok = (nd.module == "numpy" and al.name in NP_OK) or (nd.module == "math" and al.name in MATH_OK)
                if not ok:
                    bad.append((nd.lineno, f"from {nd.module} import {al.name}"))
    return amap, bad


def chain(node):
    """(root name, [attributes]) of a.b.c, or None when the chain does not end in a plain name"""
    attrs = []
    while isinstance(node, ast.Attribute):
        attrs.append(node.attr)
        node = node.value
    return (node.id, attrs[::-1]) if isinstance(node, ast.Name) and attrs else None


def float_evident(node):
    """a float literal or a float() call in the expression, outside a Fraction(...) (exact): a hint that a Python float, not a
    ball or a rational, is raised"""
    if isinstance(node, ast.Constant):
        return isinstance(node.value, float)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == "Fraction":
            return False
        if node.func.id == "float":
            return True
    return any(float_evident(c) for c in ast.iter_child_nodes(node))


def int_prover(scope):
    """a function e -> bool that is true for an expression that is a Python int by syntax: an int literal, `int(...)`, `len(...)`,
    `x.shape[i]`, arithmetic of those, and a name that `scope` (a function or the module) binds only to such an expression or as the
    target of a `for` over `range` (or the index of `enumerate`). A parameter is not proved, whatever its name, and neither is a name
    bound by `:=`, `with ... as`, `except ... as`, `import ... as`, a def or a class, or as a loop target over anything else, anywhere
    in the scope. A nested function, lambda or class is a scope of its own: only its name is bound here. A comprehension is read as
    part of the scope, so a name that it binds and the scope binds otherwise is bound twice"""
    good, bad = set(), set()

    def names(t):
        return {n.id for n in ast.walk(t) if isinstance(n, ast.Name)}

    def own(node):
        for ch in ast.iter_child_nodes(node):
            yield ch
            if not isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda, ast.ClassDef)):
                yield from own(ch)

    def is_int(e):
        if isinstance(e, ast.Constant):
            return isinstance(e.value, int) and not isinstance(e.value, bool)
        if isinstance(e, ast.Name):
            return e.id in good
        if isinstance(e, ast.UnaryOp):
            return isinstance(e.op, (ast.USub, ast.UAdd)) and is_int(e.operand)
        if isinstance(e, ast.BinOp):
            return isinstance(e.op, (ast.Add, ast.Sub, ast.Mult, ast.FloorDiv, ast.Mod)) and is_int(e.left) and is_int(e.right)
        if isinstance(e, ast.IfExp):
            return is_int(e.body) and is_int(e.orelse)
        if isinstance(e, ast.Subscript):
            return isinstance(e.value, ast.Attribute) and e.value.attr == "shape"
        if isinstance(e, ast.Call) and isinstance(e.func, ast.Name):
            if e.func.id in ("int", "len"):
                return True
            return e.func.id in ("max", "min", "abs") and bool(e.args) and all(is_int(a) for a in e.args)
        return False

    for _ in range(3):
        for nd in own(scope):
            if isinstance(nd, (ast.For, ast.AsyncFor, ast.comprehension)):
                it, tg = nd.iter, nd.target
                fn = it.func.id if isinstance(it, ast.Call) and isinstance(it.func, ast.Name) else None
                if fn == "range" and isinstance(tg, ast.Name):
                    good.add(tg.id)
                elif fn == "enumerate" and isinstance(tg, ast.Tuple) and isinstance(tg.elts[0], ast.Name):
                    good.add(tg.elts[0].id)
                    bad.update(*map(names, tg.elts[1:]))
                else:
                    bad.update(names(tg))
            elif isinstance(nd, ast.arguments):
                bad.update(a.arg for a in nd.posonlyargs + nd.args + nd.kwonlyargs + [nd.vararg, nd.kwarg] if a)
            elif isinstance(nd, ast.NamedExpr):
                bad.add(nd.target.id)
            elif isinstance(nd, ast.withitem) and nd.optional_vars is not None:
                bad.update(names(nd.optional_vars))
            elif isinstance(nd, ast.ExceptHandler) and nd.name:
                bad.add(nd.name)
            elif isinstance(nd, (ast.Import, ast.ImportFrom)):
                bad.update((a.asname or a.name).split(".")[0] for a in nd.names)
            elif isinstance(nd, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                bad.add(nd.name)
            elif isinstance(nd, (ast.Global, ast.Nonlocal)):
                bad.update(nd.names)
            elif isinstance(nd, ast.Assign):
                for t in nd.targets:
                    for n in (ast.walk(t) if not isinstance(t, ast.Name) else [t]):
                        if isinstance(n, ast.Name):
                            (good if isinstance(t, ast.Name) and len(nd.targets) == 1 and is_int(nd.value) else bad).add(n.id)
            elif isinstance(nd, (ast.AugAssign, ast.AnnAssign)) and isinstance(nd.target, ast.Name):
                if nd.value is None or not is_int(nd.value):
                    bad.add(nd.target.id)
        good -= bad
    return is_int


def pow_kind(base, exp, is_int=lambda e: False):
    """the kind of a `**` that can call a platform's pow or a transcendental of a ball, or None. `is_int` proves an exponent to be a
    Python int (int_prover): an `arb ** int` is repeated multiplication, which no platform changes. Every other exponent is a
    site, because the type of a name is not visible here: a ball exponent (arb_pow, which calls exp and log) and a float one
    (libm pow) look the same as an int one"""
    if isinstance(base, ast.Constant) and not isinstance(base.value, bool) and (
            base.value in (-1, 2, 4, 8, 0.5, 0.25) or base.value in (2.0, 4.0, 8.0)) and not float_evident(exp) and is_int(exp):
        return None                                       # a power of two or -1 to an integer power is exact
    if float_evident(exp):
        return "** with a float exponent"
    if float_evident(base):
        return "float ** x"
    if isinstance(base, ast.Call) and getattr(base.func, "id", "") in ("acb", "arb") and not is_int(exp):
        return "ball ** x"
    if not is_int(exp):
        return "** with an exponent not proved int"
    return None


def sites(tree):
    """(line, function, kind, snippet) of every site in a module: a call or a reference to a function that la.py replaces or
    whose result is not the same on every platform"""
    amap, bad_imports = aliases(tree)
    out = [(ln, "<module>", k, k) for ln, k in bad_imports]

    def series0(v):
        return (isinstance(v, ast.Call) and getattr(v.func, "id", "") == "acb_series" and v.args
                and isinstance(v.args[0], ast.List) and v.args[0].elts and isinstance(v.args[0].elts[0], ast.Constant)
                and v.args[0].elts[0].value == 0)

    def classify_chain(root, attrs):
        mod = amap.get(root)
        if mod in NP_ROOTS:
            return ("np." + ".".join(attrs)) if attrs[0] not in NP_OK and attrs != ["linalg", "LinAlgError"] else None
        if mod in MATH_ROOTS:
            return ("math." + ".".join(attrs)) if attrs[0] not in MATH_OK else None
        if mod in OTHER_ROOTS or mod in ("operator", "importlib"):
            return mod + "." + ".".join(attrs)
        if root in SAFE_ROOTS:
            return None
        if attrs[-1] in TRANSC:
            return "." + attrs[-1]
        return None

    provers = {}

    def prover(scope):
        if id(scope) not in provers:
            provers[id(scope)] = int_prover(scope)
        return provers[id(scope)]

    def walk(node, func, scope):
        for ch in ast.iter_child_nodes(node):
            isfn = isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef))
            f = ch.name if isfn else func
            sc = ch if isfn or isinstance(ch, ast.Lambda) else scope
            kind, descend = None, True
            if isinstance(ch, ast.Attribute) and isinstance(ch.ctx, ast.Load):
                c = chain(ch)
                if c:
                    kind, descend = classify_chain(*c), False
                elif ch.attr in TRANSC and not series0(ch.value):
                    kind = "." + ch.attr
            elif isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.MatMult):
                kind = "@"
            elif isinstance(ch, ast.AugAssign) and isinstance(ch.op, ast.MatMult):
                kind = "@="
            elif isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.Pow):
                kind = pow_kind(ch.left, ch.right, prover(scope))
            elif isinstance(ch, ast.AugAssign) and isinstance(ch.op, ast.Pow):
                kind = pow_kind(ch.target, ch.value, prover(scope))
            elif isinstance(ch, ast.Call) and isinstance(ch.func, ast.Name):
                n = ch.func.id
                if n in ("eval", "exec", "__import__", "compile", "pow"):
                    kind = n + "()"
                elif n in ("getattr", "hasattr") and len(ch.args) >= 2:
                    a1 = ch.args[1]
                    if not (isinstance(a1, ast.Constant) and isinstance(a1.value, str)):
                        kind = n + " with a computed name"
                    elif a1.value in TRANSC:
                        kind = f'{n} of "{a1.value}"'
            if kind:
                out.append((ch.lineno, func or "<module>", kind, ast.unparse(ch)[:70]))
            if descend:
                walk(ch, f, sc)

    walk(tree, None, tree)
    return out


_SITES = {}


def sites_once(tree):
    """sites(tree), found once per tree object: the selftest's controls share every tree but the ones they replace"""
    hit = _SITES.get(id(tree))
    if hit is None or hit[0] is not tree:
        hit = _SITES[id(tree)] = (tree, sites(tree))     # the tree is kept, so its id is not reused
    return hit[1]


def scan(files, root=HERE):
    hits = []
    quoted = {os.path.normpath(os.path.join(root, q)) for q in QUOTED_FITS}
    for f, tree in sorted(files.items()):
        name = rel(f, root)
        for line, func, kind, snip in sites_once(tree):
            if os.path.normpath(f) in quoted and not is_fit(kind):
                continue                                    # a quoted fit script is held to its fits, not to every numpy call
            hits.append((name, line, func, kind, snip))
    return hits


def classify(hits):
    """(sites outside EXEMPT, the EXEMPT keys that were used); the narrowest key that fits is used"""
    bad, exempt_used = [], set()
    for name, line, func, kind, snip in hits:
        key = next((k for k in ((name, func, kind), (name, func), (name, None)) if k in EXEMPT), None)
        if key:
            exempt_used.add(key)
        else:
            bad.append((name, line, func, kind, snip))
    return bad, exempt_used


def main():
    files = discover()
    outside = sorted(rel(f) for f in files if rel(f).startswith("../"))
    hits = scan(files)
    bad, used = classify(hits)
    stale = set(EXEMPT) - used
    for b in bad:
        print("SITE LEFT: %s:%d in %s: %s  %s" % b)
    for k in sorted(stale, key=str):
        print(f"STALE EXEMPTION: {k} matches no site")
    wrong = false_premise()
    for f in wrong:
        print(f"FALSE PREMISE: {f} is exempt as a whole as a script that no ENTRY or step 5 command runs, but one does")
    inside = {rel(f) for f in claim()}
    exempt_in = sum(1 for h in hits if h[0] in inside) - sum(1 for b in bad if b[0] in inside)
    print(f"check_la_sites: {len(files)} files ({len(files) - len(outside)} under solver/proof, {len(outside)} outside it), "
          f"{len(hits)} sites, {len(hits) - len(bad)} exempt ({exempt_in} in the {len(inside)} files of the claim of #1159, "
          f"{len(hits) - len(bad) - exempt_in} outside it), {len(bad)} left, {len(stale)} stale exemptions, "
          f"{len(wrong)} false premises")
    return 1 if (bad or stale or wrong) else 0


# one planted violation per kind: (group, label, source). Every one must be found. The groups are those of the independent
# review of 8656b9ab (comment 7374707002) and a few more.
PLANTS = [
    ("1 ball sin, cos, exp", "x.sin()", "def f(x):\n    return x.sin()\n"),
    ("1 ball sin, cos, exp", "x.cos()", "def f(x):\n    return x.cos()\n"),
    ("1 ball sin, cos, exp", "x.exp()", "def f(x):\n    return x.exp()\n"),
    ("2 an alias of numpy or scipy", "import numpy as xp; xp.linalg.inv(A)", "import numpy as xp\ndef f(A):\n    return xp.linalg.inv(A)\n"),
    ("2 an alias of numpy or scipy", "from numpy.linalg import qr", "from numpy.linalg import qr\n"),
    ("2 an alias of numpy or scipy", "import numpy.linalg as nl", "import numpy.linalg as nl\ndef f(A):\n    return nl.qr(A)\n"),
    ("2 an alias of numpy or scipy", "from numpy import linalg", "from numpy import linalg\ndef f(A):\n    return linalg.qr(A)\n"),
    ("2 an alias of numpy or scipy", "import scipy.linalg as sl", "import scipy.linalg as sl\ndef f(A):\n    return sl.lu_factor(A)\n"),
    ("2 an alias of numpy or scipy", "from math import exp", "from math import exp\ndef f(x):\n    return exp(x)\n"),
] + [("3 numpy.linalg", f"np.linalg.{n}", f"import numpy as np\ndef f(A):\n    return np.linalg.{n}(A)\n")
     for n in ("qr", "norm", "inv", "solve", "eig", "svd", "eigvals", "eigh", "cond", "det", "pinv", "lstsq")] + [
    ("4 a product", "np.dot", "import numpy as np\ndef f(A):\n    return np.dot(A, A)\n"),
    ("4 a product", "np.matmul", "import numpy as np\ndef f(A):\n    return np.matmul(A, A)\n"),
    ("4 a product", "np.einsum", "import numpy as np\ndef f(A):\n    return np.einsum('ij,jk', A, A)\n"),
    ("4 a product", "A.dot(A)", "def f(A):\n    return A.dot(A)\n"),
    ("4 a product", "A @ A", "def f(A):\n    return A @ A\n"),
    ("4 a product", "A @= A", "def f(A):\n    A @= A\n"),
    ("5 a numpy ufunc", "np.exp", "import numpy as np\ndef f(A):\n    return np.exp(A)\n"),
    ("5 a numpy ufunc", "np.sin", "import numpy as np\ndef f(A):\n    return np.sin(A)\n"),
    ("5 a numpy ufunc", "np.power", "import numpy as np\ndef f(A):\n    return np.power(A, 3)\n"),
    ("5 a numpy ufunc", "np.sum", "import numpy as np\ndef f(A):\n    return np.sum(A)\n"),
    ("5 a numpy ufunc", "np.abs (hypot on a complex array)", "import numpy as np\ndef f(A):\n    return np.abs(A)\n"),
    ("5 a numpy ufunc", "np.sqrt (csqrt on a complex array)", "import numpy as np\ndef f(A):\n    return np.sqrt(A)\n"),
    ("5 a numpy ufunc", "np.sign (z / |z| on a complex array)", "import numpy as np\ndef f(A):\n    return np.sign(A)\n"),
    ("5 a numpy ufunc", "np.absolute", "import numpy as np\ndef f(A):\n    return np.absolute(A)\n"),
    ("6 libm", "math.exp", "import math\ndef f(x):\n    return math.exp(x)\n"),
    ("6 libm", "math.log", "import math\ndef f(x):\n    return math.log(x)\n"),
    ("6 libm", "math.acos", "import math\ndef f(x):\n    return math.acos(x)\n"),
    ("6 libm", "math.pow", "import math\ndef f(x):\n    return math.pow(x, 0.37)\n"),
    ("7 a float power", "A ** 0.37", "def f(A):\n    return A ** 0.37\n"),
    ("7 a float power", "(0.92 * r) ** 2", "def f(r):\n    return (0.92 * r) ** 2\n"),
    ("7 a float power", "float(x) ** 2", "def f(x):\n    return float(x) ** 2\n"),
    ("7 a float power", "x **= 0.5", "def f(x):\n    x **= 0.5\n"),
    ("7 a float power", "pow(a, b)", "def f(a, b):\n    return pow(a, b)\n"),
    ("8 getattr", 'getattr(x, "cos")()', 'def f(x):\n    return getattr(x, "cos")()\n'),
    ("8 getattr", "getattr(x, name)()", "def f(x, name):\n    return getattr(x, name)()\n"),
    ("9 a bare reference", "f = x.exp", "def g(x):\n    f = x.exp\n    return f()\n"),
    ("9 a bare reference", "f = np.linalg.qr", "import numpy as np\ndef g():\n    f = np.linalg.qr\n    return f\n"),
    ("9 a bare reference", "f = math.exp", "import math\ndef g():\n    f = math.exp\n    return f\n"),
    ("10 another ball function", "z.log()", "def f(z):\n    return z.log()\n"),
    ("10 another ball function", "z.gamma()", "def f(z):\n    return z.gamma()\n"),
    ("10 another ball function", "x.atan()", "def f(x):\n    return x.atan()\n"),
    ("10 another ball function", "z.hypgeom_u(a, b)", "def f(z, a, b):\n    return z.hypgeom_u(a, b)\n"),
    ("11 a ball power", "acb(x) ** acb(y)", "def f(x, y):\n    return acb(x) ** acb(y)\n"),
    ("11 a ball power", "acb(2) ** (-s)", "def f(s):\n    return acb(2) ** (-s)\n"),
    ("12 an exponent not proved int", "u ** (1 - mu) with mu a ball", "def f(u):\n    mu = arb('0.3') + arb('1e-12')\n    return u ** (1 - mu)\n"),
    ("12 an exponent not proved int", "(arb(Z) / R0) ** (arb(i) / n)", "def f(Z, R0, n):\n    return [(arb(Z) / R0) ** (arb(i) / n) for i in range(n)]\n"),
    ("12 an exponent not proved int", "R ** j, j a parameter", "def f(R, j):\n    return R ** j\n"),
    ("12 an exponent not proved int", "z ** z", "def f(z):\n    return z ** z\n"),
    ("12 an exponent not proved int", "x ** k with k reassigned to a ball", "def f(x):\n    k = 2\n    k = arb('0.5')\n    return x ** k\n"),
    ("12 an exponent not proved int", "x ** y with y read from a dict", "def f(x, d):\n    return x ** d['y']\n"),
    ("12 an exponent not proved int", "x **= j, j a parameter", "def f(x, j):\n    x **= j\n"),
    ("12 an exponent not proved int", "2.0 ** (k / 8)", "def f():\n    return [2.0 ** (k / 8) for k in range(9)]\n"),
    ("13 a name the int prover must not trust", "n = 2, then (n := y)", "def f(x, y):\n    n = 2\n    (n := y)\n    return x ** n\n"),
    ("13 a name the int prover must not trust", "n = 2, then with c as n",
     "def f(x, c):\n    n = 2\n    with c as n:\n        pass\n    return x ** n\n"),
    ("13 a name the int prover must not trust", "a parameter k shadowed by a comprehension over range",
     "def f(x, k):\n    [k for k in range(3)]\n    return x ** k\n"),
    ("13 a name the int prover must not trust", "for k in range, then for k in a list of balls",
     "def f(x, ball):\n    for k in range(3):\n        pass\n    for k in [ball]:\n        pass\n    return x ** k\n"),
    ("13 a name the int prover must not trust", "a parameter k of the outer function, a range loop in a nested one",
     "def f(x, k):\n    def g():\n        for k in range(3):\n            pass\n    return x ** k\n"),
]
# what must not be reported: the replacements, exact operations, constants, and the documented limit
NOT_PLANTS = [
    ("la.cexp(z)", "def f(z):\n    return la.cexp(z)\n"),
    ("mp.exp(x) (mpmath is pure Python)", "def f(x):\n    return mp.exp(x)\n"),
    ("np.array, np.pi, np.fabs, np.round", "import numpy as np\ndef f(x):\n    return np.fabs(np.round(np.array([x]) * np.pi))\n"),
    ("math.sqrt (real arguments only, correctly rounded)", "import math\ndef f(x):\n    return math.sqrt(x)\n"),
    ("a series exp with constant term 0", "def f(c):\n    return acb_series([0, c], prec=3).exp()\n"),
    ("Fraction(0.9) ** k: exact rational arithmetic", "def f(n):\n    return [float(Fraction(0.9) ** k) for k in range(n)]\n"),
    ("2.0 ** (-30), (-1) ** i for an index i: exact", "def f(n):\n    return [2.0 ** (-30) + (-1) ** i + 2.0 ** (-i) for i in range(n)]\n"),
    ("a power with an exponent proved int: a literal, len, int(), range index, enumerate index, sums of those, shape[i]",
     "def f(x, a, n):\n    m = 2 * len(a) + 1\n    out = x ** 3 + x ** (-2) + x ** len(a) + x ** int(n) + x ** m + x ** a.shape[0]\n"
     "    for k, v in enumerate(a):\n        out += x ** (k + 1)\n    return out + sum(x ** (j - 1) for j in range(n))\n"),
    ("a name bound twice to ints", "def f(x, a):\n    k = 2\n    k = 3 * len(a) if a else 4\n    return x ** k\n"),
    ("getattr(self, 'hmax', 1.0): a plain attribute", "def f(self):\n    return getattr(self, 'hmax', 1.0)\n"),
    ("a method named like a replacement in la: la.sin(x)", "def f(x):\n    return la.sin(x)\n"),
    ("np.linalg.LinAlgError (an exception class)", "import numpy as np\ndef f(A):\n    try:\n        return A\n"
                                                    "    except np.linalg.LinAlgError:\n        return None\n"),
    ("np.ones_like, math.nextafter (exact)", "import numpy as np\nimport math\ndef f(A):\n    return np.ones_like(A), math.nextafter(1.0, 2.0)\n"),
]


def selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    groups = {}
    for grp, label, src in PLANTS:
        groups.setdefault(grp, []).append((label, bool(sites(ast.parse(src)))))
    for grp, items in groups.items():
        missed = [lab for lab, found in items if not found]
        check(f"planted group {grp}: all {len(items)} found" + (f" (missed: {missed})" if missed else ""), not missed)
    check(f"{len(groups)} groups, {len(PLANTS)} planted violations, all found", all(found for it in groups.values() for _, found in it))
    wrongly = [lab for lab, src in NOT_PLANTS if sites(ast.parse(src))]
    check(f"{len(NOT_PLANTS)} things that are not sites are not reported" + (f" (reported: {wrongly})" if wrongly else ""), not wrongly)
    check("a planted site in a certified function is an error, in an exempt one it is not, and a kind-specific exemption holds only "
          "for its kind",
          classify([("validated_int.py", 1, "f", ".exp", "x")])[0] and classify([("certify_M.py", 1, "plan", "@", "x")])[0]
          and not classify([("certify_M.py", 1, "plan", "np.linalg.svd", "x")])[0]
          and not classify([("certify_M.py", 1, "krawczyk_test", "np.linalg.svd", "x")])[0]
          and classify([("certify_M.py", 1, "krawczyk_test", "np.linalg.qr", "x")])[0])
    files = discover()
    bad, used = classify(scan(files))
    check("the repository has no site left outside the exemptions", not bad)
    check("every exemption matches a real site", not (set(EXEMPT) - used))
    # #1304: a whole-file review exemption hid the BLAS products of review_M2_d2mid.py, which step 5 runs
    check("no file exempt as a whole as unrun by the ENTRIES and step 5 is run or imported by them", not false_premise())
    check("control: review_M2_d2mid.py and review_M2_indep.py exempt as whole review files again are reported",
          false_premise({**EXEMPT, ("review_M2_d2mid.py", None): REVIEW, ("review_M2_indep.py", None): REVIEW})
          == ["review_M2_d2mid.py", "review_M2_indep.py"])
    for fname, plant in (("review_M2_d2mid.py", "\ndef exact_matvec(A, x):\n    return A @ x\n"),
                         ("review_M2_indep.py", "\ndef assemble(bx):\n    return bx.exp()\n")):
        path, mutated = os.path.join(HERE, fname), dict(files)
        mutated[path] = ast.parse(open(path, encoding="utf-8").read() + plant)
        check(f"control: {plant.split('return ')[1].strip()} planted in {fname}'s step 5 path is reported",
              any(b[0] == fname for b in classify(scan(mutated))[0]))
    p = os.path.join(HERE, "validated_int.py")
    for what, code in (("a ball exp", "z.exp()"), ("np.linalg.svd", "np.linalg.svd(z)"), ("a float power", "z ** 0.37"), ("getattr", "getattr(z, 'cos')()")):
        mutated = dict(files)
        mutated[p] = ast.parse(open(p, encoding="utf-8").read() + f"\ndef planted(z):\n    return {code}\n")
        check(f"control: {what} added to a certified module is reported", classify(scan(mutated))[0])
    q = os.path.join(HERE, "fixed_point_M_b.py")
    mutated = dict(files)
    mutated[q] = ast.parse(open(q, encoding="utf-8").read() + "\ndef stored_set(z):\n    return z.exp()\n")
    check("control: a site added to stored_set (the one function of fixed_point_M_b.py that the start cover reads) is reported",
          any(b[0] == "fixed_point_M_b.py" and b[2] == "stored_set" for b in classify(scan(mutated))[0]))
    # the structure block of certify_M2_fd.py (A_M2 6.4): each call that was routed through la.py, put back as it was
    fd = os.path.join(HERE, "certify_M2_fd.py")
    src = open(fd, encoding="utf-8").read()
    for what, new, old in (("the inverse", "la.inv(D1, rtol=1.0)", "np.linalg.inv(D1)"), ("the product Dg T", "la.matmul(Dg, T)", "Dg @ T"),
                           ("the contraction", "la.matmul(Y, D2.reshape(m, m * m)).reshape(m, m, m)",
                            'np.einsum("ia,ajk->ijk", Y, D2)')):
        assert src.count(new) == 1, f"{new} is not in certify_M2_fd.py once: update this control with the code"
        mutated = dict(files)
        mutated[fd] = ast.parse(src.replace(new, old))
        check(f"control: {old} put back in place of {what} in certify_M2_fd.py structure is reported",
              any(b[0] == "certify_M2_fd.py" and b[2] == "structure" for b in classify(scan(mutated))[0]))
    # the block structure that plan prints (the Schur complement of #1158): each call routed through la.py, put back as it was
    cm = os.path.join(HERE, "certify_M.py")
    src = open(cm, encoding="utf-8").read()
    for what, new, old in (("the leakage L", "la.matmul(DoH, la.inv(DHH, rtol=RT))", "DoH @ np.linalg.inv(DHH)"),
                           ("the Schur complement S", "la.inv(la.inv(D, rtol=RT)[np.ix_(o, o)], rtol=RT)", "Doo - L @ DHo"),
                           ("the tilt C", "-la.solve(DHH, DHo, rtol=RT)", "-np.linalg.solve(DHH, DHo)"),
                           ("the condition of Dg", "svmax(D) * svmax(la.inv(D, rtol=RT))", "np.linalg.cond(D)")):
        assert src.count(new) == 1, f"{new} is not in certify_M.py once: update this control with the code"
        mutated = dict(files)
        mutated[cm] = ast.parse(src.replace(new, old))
        check(f"control: {old} put back in place of {what} in certify_M.py plan is reported",
              any(b[0] == "certify_M.py" and b[2] == "plan" for b in classify(scan(mutated))[0]))
    # the stored certificate scripts whose float64 calls were routed through la.py (#1158): each call put back as it was is reported
    for fname, func, cases in (
            ("b5_bounds.py", "perron", (("the eigenvector", "la.perron_vector(Lf)", "np.linalg.eig(Lf)[1][:, 0].real"),)),
            ("b5_bounds.py", "run", (("the solve", "la.solve(np.eye(len(COMPS)) - Lf, bf * (1 + 1e-3) + 1e-3 * bmax)",
                                      "np.linalg.solve(np.eye(len(COMPS)) - Lf, bf * (1 + 1e-3) + 1e-3 * bmax)"),)),
            ("b7_ift.py", "krawczyk", (("the inverse", "la.inv(Jm)", "np.linalg.inv(Jm)"),)),
            ("b8m_lc.py", "contraction_check", (("the radius", "la.spectral_radius(A)", "float(max(abs(np.linalg.eigvals(A))))"),
                                                ("the solve", "la.solve(np.eye(n) - A / lam, np.ones(n))",
                                                 "np.linalg.solve(np.eye(n) - A / lam, np.ones(n))")))):
        path = os.path.join(HERE, fname)
        src = open(path, encoding="utf-8").read()
        check(f"{fname} {func} is routed: no function-wide exemption and none for a numpy.linalg call", not any(
            k in EXEMPT for k in ((fname, func), (fname, None)) + tuple((fname, func, kd) for kd in ("np.linalg.inv", "np.linalg.solve",
                                                                                                    "np.linalg.eig", "np.linalg.eigvals"))))
        for what, new, old in cases:
            assert src.count(new) == 1, f"{new} is not in {fname} once: update this control with the code"
            mutated = dict(files)
            mutated[path] = ast.parse(src.replace(new, old))
            check(f"control: {old.split('(')[0]} put back in place of {what} in {fname} {func} is reported",
                  any(b[0] == fname and b[2] == func for b in classify(scan(mutated))[0]))
    # the powers and exponentials of the normalization ref, routed through la.py (#1164): each put back as it was is reported
    for fname, func, cases in (
            ("lin_check.py", "ref_exact", (("gamma of a", "la.gamma(a)", "a.gamma()"), ("gamma of b", "la.gamma(b)", "b.gamma()"),
                                           ("U", "la.hypgeom_u(a2, 1 + a2 - b2, Y, c_exact=arb(3) / 2)", "Y.hypgeom_u(a2, 1 + a2 - b2)"),
                                           ("the power of 2", "la.pow_pos(2, -s - acb(0.5))", "acb(2) ** (-s - acb(0.5))"),
                                           ("the power of xi1", "la.pow_pos(xi1, -2 * s)", "acb(xi1) ** (-2 * s)"),
                                           ("the power of Y", "la.pow_pos(Y, a2)", "acb(Y) ** a2"),
                                           ("the exponential", "la.cexp(-acb(X))", "(-acb(X)).exp()"))),
            ("krawczyk.py", "normalization", (("gamma of a", "la.gamma(a)", "a.gamma()"), ("gamma of b", "la.gamma(b)", "b.gamma()"),
                                              ("U", "la.hypgeom_u(a2, 1 + a2 - b2, acb(X), c_exact=arb(3) / 2)", "acb(X).hypgeom_u(a2, 1 + a2 - b2)"),
                                              ("the power of 2", "la.pow_pos(2, -s - acb(0.5))", "acb(2) ** (-s - acb(0.5))"),
                                              ("the power of x1", "la.pow_pos(x1, -2 * s)", "acb(x1) ** (-2 * s)"),
                                              ("the power of X", "la.pow_pos(X, a2)", "acb(X) ** a2"),
                                              ("the exponential", "la.cexp(-acb(X))", "(-acb(X)).exp()"),
                                              ("xi1 ** -A^2", "la.pow_pos(x1, -(A * A))", "acb(x1) ** (-(A * A))"))),
            ("validated_int.py", "kappa", (("r1 ** -A^2", "la.pow_pos(arb(r1), -(A * A)) / ref", "acb(arb(r1)) ** (-(A * A)) / ref"),)),
            ("validated_int.py", "jump_ball", (("r1 ** -A^2", "R1 * la.pow_pos(arb(r1), -(A * A))", "R1 * acb(arb(r1)) ** (-(A * A))"),))):
        path = os.path.join(HERE, fname)
        src = open(path, encoding="utf-8").read()
        check(f"{fname} {func} is routed: no exemption for a ball power, exp, gamma or U", not any(
            k in EXEMPT for k in ((fname, func), (fname, None)) + tuple((fname, func, kd) for kd in ("ball ** x", ".exp", ".gamma", ".hypgeom_u"))))
        for what, new, old in cases:
            assert src.count(new) == 1, f"{new} is not in {fname} once: update this control with the code"
            mutated = dict(files)
            mutated[path] = ast.parse(src.replace(new, old))
            check(f"control: {old.split('(')[0]}... put back in place of {what} in {fname} {func} is reported",
                  any(b[0] == fname and b[2] == func for b in classify(scan(mutated))[0]))
    # the sin, cos, exp and log of a ball in the stored-output scripts, routed through la.py (#1164): each call, put back one at a
    # time as the ball method, is reported (found by scanning for `la.<fn>(x)`, so a call routed later is controlled too)
    class PutBack(ast.NodeTransformer):
        def __init__(self, nth):
            self.nth, self.i = nth, -1

        def visit_Call(self, node):
            self.generic_visit(node)
            f = node.func
            if (isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id == "la" and f.attr in BALL_FNS
                    and len(node.args) == 1 and not node.keywords):
                self.i += 1
                if self.i == self.nth:
                    return ast.copy_location(ast.Call(ast.Attribute(node.args[0], f.attr, ast.Load()), [], []), node)
            return node
    for fname in GROUP_B:
        path = os.path.join(HERE, fname)
        tree = ast.parse(open(path, encoding="utf-8").read())
        counter = PutBack(-1)
        counter.visit(ast.parse(ast.unparse(tree)))
        n = counter.i + 1
        silent = []
        for nth in range(n):
            mutated = PutBack(nth).visit(ast.parse(ast.unparse(tree)))
            if not any(b[3] in {"." + fn for fn in BALL_FNS} for b in classify(scan({path: ast.fix_missing_locations(mutated)}))[0]):
                silent.append(nth)
        check(f"control: each of the {n} la.sin/cos/exp/log calls of {fname}, put back as the ball method, is reported"
              + (f" (silent: {silent})" if silent else ""), n > 0 and not silent)
    # the ball powers with a ball exponent of the stored-output scripts, routed through la.pow_arb (#1164): each call, put back one at a
    # time as `x ** y`, is reported (found by scanning for `la.pow_arb(x, y)`, so a call routed later is controlled too)
    class PutBackPow(ast.NodeTransformer):
        def __init__(self, nth):
            self.nth, self.i = nth, -1

        def visit_Call(self, node):
            self.generic_visit(node)
            f = node.func
            if (isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id == "la" and f.attr == "pow_arb"
                    and len(node.args) == 2 and not node.keywords):
                self.i += 1
                if self.i == self.nth:
                    return ast.copy_location(ast.BinOp(node.args[0], ast.Pow(), node.args[1]), node)
            return node
    # a count that moves means a power was unrouted, or a routed one has no control
    ROUTED_POW = {"b5_bounds.py": 1, "b5_jump.py": 2, "b5_label.py": 5, "b7_ift.py": 2, "b8m_bounds.py": 2, "b8m_h8.py": 3}
    for fname, want in ROUTED_POW.items():
        path = os.path.join(HERE, fname)
        tree = ast.parse(open(path, encoding="utf-8").read())
        counter = PutBackPow(-1)
        counter.visit(ast.parse(ast.unparse(tree)))
        n = counter.i + 1
        silent = []
        for nth in range(n):
            mutated = PutBackPow(nth).visit(ast.parse(ast.unparse(tree)))
            if not any(b[3] == "** with an exponent not proved int" for b in classify(scan({path: ast.fix_missing_locations(mutated)}))[0]):
                silent.append(nth)
        check(f"control: each of the {n} la.pow_arb calls of {fname} ({want} routed), put back as `x ** y`, is reported"
              + (f" (silent: {silent})" if silent else "") + ("" if n == want else " (a power is unrouted or a new one is not listed)"),
              n == want and not silent)
    check(f"{sum(ROUTED_POW.values())} routed powers are controlled", sum(ROUTED_POW.values()) == 15)
    # the libm cos of kappa and log of C7 of the stored outputs, routed through la.fcos and la.flog (#1164): each put back is reported
    for fname, cases in (("b5_bounds.py", (("la.fcos(kappa)", "math.cos(kappa)"), ("la.fcos(kap)", "math.cos(kap)"))),
                         ("b7_ift.py", (("la.flog(C7)", "math.log(C7)"),))):
        path = os.path.join(HERE, fname)
        src = open(path, encoding="utf-8").read()
        check(f"{fname} has no exemption for a libm cos or log", not any(k[0] == fname and k[-1] in ("math.cos", "math.log") for k in EXEMPT))
        for new, old in cases:
            assert new in src, f"{new} is not in {fname}: update this control with the code"
            mutated = ast.parse("import math\n" + src.replace(new, old))
            check(f"control: {old.split('(')[0]} put back in place of {new.split('(')[0]} in {fname} is reported",
                  any(b[0] == fname and b[3] in ("math.cos", "math.log") for b in classify(scan({path: mutated}))[0]))
    # the quoted fit scripts (#1167, part 4): each is scanned, a raw numpy fit added to it is reported, and a numpy call that is no fit is not
    for q in QUOTED_FITS:
        path = os.path.normpath(os.path.join(HERE, q))
        src = open(path, encoding="utf-8").read()
        mutated = dict(files)
        mutated[path] = ast.parse(src + "\n\nimport numpy as np\n\n\ndef planted(a, b):\n    return np.linalg.lstsq(a, b, rcond=None)\n")
        check(f"control: a raw np.linalg.lstsq added to {os.path.basename(q)} is reported",
              path in files and any(b[0] == rel(path) for b in classify(scan(mutated))[0]))
        for what, plant in (("from numpy.linalg import lstsq as ls", "from numpy.linalg import lstsq as ls\n\n\ndef planted(a, b):\n    return ls(a, b)\n"),
                            ("from numpy import polyfit", "from numpy import polyfit\n\n\ndef planted(x, y):\n    return polyfit(x, y, 3)\n"),
                            ("from scipy.optimize import least_squares", "from scipy.optimize import least_squares\n\n\ndef planted(f, x):\n    return least_squares(f, x)\n"),
                            ("from numpy import linalg", "from numpy import linalg\n\n\ndef planted(a, b):\n    return linalg.lstsq(a, b)\n"),
                            ("import numpy.linalg as nl", "import numpy.linalg as nl\n\n\ndef planted(a, b):\n    return nl.lstsq(a, b)\n"),
                            ("np.polynomial.Polynomial.fit", "import numpy as np\n\n\ndef planted(x, y):\n    return np.polynomial.Polynomial.fit(x, y, 3)\n"),
                            ("from numpy.polynomial import Chebyshev", "from numpy.polynomial import Chebyshev\n\n\ndef planted(x, y):\n    return Chebyshev.fit(x, y, 3)\n")):
            mutated[path] = ast.parse(src + "\n\n" + plant)
            check(f"control: `{what}` added to {os.path.basename(q)} is reported",
                  any(b[0] == rel(path) for b in classify(scan(mutated))[0]))
        mutated[path] = ast.parse(src + "\n\nimport numpy as np\n\n\ndef planted(a):\n    return np.abs(a) + np.median(a)\n")
        check(f"a np.abs and np.median added to {os.path.basename(q)} are not reported: only its fits are", not any(b[0] == rel(path) for b in classify(scan(mutated))[0]))
    # discovery (#1158): a float64 inverse in a file that no list names is found wherever the file is
    on_disk ={os.path.join(d, f) for d, _, fs in os.walk(HERE) for f in fs if f.endswith(".py") and "__pycache__" not in d}
    check("every *.py under solver/proof is scanned, except la.py and detla.py", on_disk - set(files) == {os.path.join(HERE, n) for n in SKIP_FILES})
    inv = "import numpy as np\n\ndef f(a):\n    return np.linalg.inv(a)\n"
    with tempfile.TemporaryDirectory() as tmp:
        root = os.path.join(tmp, "proof")
        for d in ("proof/new_dir/deeper", "elsewhere"):
            os.makedirs(os.path.join(tmp, d))

        def left(cmds=("{PY} clean.py",)):
            return [b[0] for b in classify(scan(discover(root, list(cmds)), root))[0]]
        open(os.path.join(root, "clean.py"), "w").write("def f(a):\n    return a\n")
        check("a tree of one clean file has no site", left() == [])
        for what, rel_path, cmds in (("a new top-level file", "proof/new_unlisted.py", ("{PY} clean.py",)),
                                     ("a new file in a new subdirectory", "proof/new_dir/deeper/new_unlisted.py", ("{PY} clean.py",)),
                                     ("a step 5 script outside the root", "elsewhere/ext.py", ("{PY} clean.py", "{PY} ../elsewhere/ext.py x"))):
            path = os.path.join(tmp, rel_path)
            open(path, "w").write(inv)
            check(f"control: np.linalg.inv planted in {what} is reported", [os.path.basename(n) for n in left(cmds)] == [os.path.basename(rel_path)])
            os.remove(path)
        check("the tree is clean again once the plants are removed", left() == [])
        try:
            discover(root, ["{PY} missing.py"])
            check("control: a step 5 command that names a missing script is an error", False)
        except SystemExit:
            check("control: a step 5 command that names a missing script is an error", True)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(selftest() if "--selftest" in sys.argv else main())
