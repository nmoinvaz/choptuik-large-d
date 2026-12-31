#!/usr/bin/env python3
"""Step 5 of #1159: which stored certificate outputs are regenerated, by which documented command, in which stage.

Every step is a documented command line, run verbatim from solver/proof/ of a work copy (step5_run.py) that holds the commit
under test and none of the outputs it regenerates, so a step that reads an upstream output reads the regenerated one. The
outputs are collected under the repository's own relative paths (data/, lemmas_M_runs/, lemma6b1_runs*/, logs/), which makes
the comparison of two machines, and of a machine with the stored files, a file-by-file one, and step 7 a copy.

Tokens: {PY} the interpreter; {RAWREPO} a clone of choptuik-large-d-raw (inputs that live there);
{P:<json>} the "p" of a box file joined with commas, {PIN:<json>} the first "p_in" of a refine file, both read when the step starts.

    python3 step5_inventory.py tsv [STAGE]      print step5_inventory.tsv (all stages, or one)
    python3 step5_inventory.py check            S5-1: every stored JSON is an output of a step, or is not regenerated with a
                                                reason, or belongs to a stage whose steps are not written yet (listed)
    python3 step5_inventory.py selftest         `check` with an unlisted file planted must fail; every step id is unique and
                                                its `after` exists; no output is produced twice

Stages: 1 = M = 1 (with the B7 point run and adjoint, the lower-path point and box runs, lemma 6a and B7's IFT), the tables, the sectors, the cheap mutation set; 2 = M = 3 and
`mutations_M --all`; 3 = M = 5; 4 = the fast subset of the cross-platform test in CI (.github/workflows/bits.yml, #1167), which
`CI_SUBSET` names.
"""
import fnmatch
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = []


def step(stage, id, cmd, exp=0, est=None, after=(), out=(), doc="", note=""):
    """exp: the exit status the documents give (None: recorded, not asserted); est: minutes (the document's or measured)"""
    STEPS.append(dict(stage=stage, id=id, cmd=cmd, exp=exp, est=est, after=list(after), out=list(out), doc=doc, note=note))


# --------------------------------------------------------------------------------------------------------------------
# stage 1: the fixed_point_M checks and tables (I1155-dh370/run_fp.sh), the sectors, the mutation set
FP = "I1155-dh370/run_fp.sh; proof/A_lemmas_M.md section 10"
step(1, "fp_check_m1", "{PY} fixed_point_M.py --check-m1", est=0.5, doc=FP)
step(1, "fp_M3", "{PY} fixed_point_M.py --M=3", est=0.2, doc=FP)
step(1, "fp_M3_diag_cbox", "{PY} fixed_point_M.py --M=3 --diag --r0=0.0741 --arg=5pi/16 --cbox=1e-3", est=0.3, doc=FP)
step(1, "fp_M5_diag_cbox", "{PY} fixed_point_M.py --M=5 --diag --r0=0.0622 --arg=5pi/16 --cbox=1e-3", est=0.5, doc=FP)
step(1, "fp_check_series_M3", "{PY} fixed_point_M.py --M=3 --check-series", est=1, doc=FP)
step(1, "fp_table_M3", "{PY} fixed_point_M.py --table --Ms=3 --json=lemmas_M_runs/fixed_point_M_table_M3.json", est=3,
     out=["lemmas_M_runs/fixed_point_M_table_M3.json"], doc=FP)
step(1, "fp_table_M5", "{PY} fixed_point_M.py --table --Ms=5 --json=lemmas_M_runs/fixed_point_M_table_M5.json", est=6,
     out=["lemmas_M_runs/fixed_point_M_table_M5.json"], doc=FP)
step(1, "fp_data_table_M3", "{PY} fixed_point_M.py --data-table --Ms=3 --json=lemmas_M_runs/fixed_point_M_data_M3.json", est=3,
     out=["lemmas_M_runs/fixed_point_M_data_M3.json"], doc=FP)
step(1, "fp_data_table_M5", "{PY} fixed_point_M.py --data-table --Ms=5 --json=lemmas_M_runs/fixed_point_M_data_M5.json", est=6,
     out=["lemmas_M_runs/fixed_point_M_data_M5.json"], doc=FP)
step(1, "lemma6_usys_M", "{PY} lemma6_usys_M.py", est=0.3, doc="proof/A_lemmas_M.md section 10")
SEC = "proof/A_lemmas_M.md section 10"
step(1, "sector_M3", "{PY} lemma6_sector_M.py --M=3 --rp=0.1 --k=20 --box=1e-6 --Z=0.004489 "
     "--json=lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json", est=1, out=["lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json"], doc=SEC)
step(1, "sector_M5", "{PY} lemma6_sector_M.py --M=5 --rp=0.08 --k=20 --box=1e-6 --Z=0.004489 "
     "--json=lemmas_M_runs/lemma6_sector_M5_rp0.08_1e-6.json", est=2, out=["lemmas_M_runs/lemma6_sector_M5_rp0.08_1e-6.json"], doc=SEC)
step(1, "scan_M3", "{PY} lemma6_sector_M.py --M=3 --scan --json=lemmas_M_runs/lemmaS_scan_M3.json", est=10,
     out=["lemmas_M_runs/lemmaS_scan_M3.json"], doc=SEC)
step(1, "scan_M5", "{PY} lemma6_sector_M.py --M=5 --scan --json=lemmas_M_runs/lemmaS_scan_M5.json", est=None,
     out=["lemmas_M_runs/lemmaS_scan_M5.json"], doc=SEC,
     note="the documents give the scan for M = 3 only; the M = 5 command is by symmetry (its JSON is stored): the pilot confirms it")
ROOT_OUT = ("b7_box_point.json", "b7_adjoint_point.json", "lemma6_path_point.json", "lemma6_path_box_1e-9.json", "lemma6_jump_1e-9.json",
            "b7_ift.json", "b5_bounds_k0.3_Z0.0085.json", "b8m_lc_lip.json", "b8m_lc_K4.log")   # kept in solver/proof/ itself, not in a folder
B7 = "proof/B_chain.md section 11 (lemma P at the point, M = 1)"
step(1, "b7_box_point", "{PY} b7_adjoint.py point --out=b7_box_point.json", est=3, out=["b7_box_point.json"], doc=B7,
     note="the document gives about 6 min; 2.5 min on dh370. The state radius differs between machines (1.797e-16 stored, "
          "1.687e-16 on dh370; proof/A_certify.md, the note after the point table), so the file may not compare bit for bit")
step(1, "b7_adjoint_point", "{PY} b7_adjoint.py adjoint --box=b7_box_point.json --out=b7_adjoint_point.json", est=1,
     after=["b7_box_point"], out=["b7_adjoint_point.json"], doc=B7)
LP = "proof/A_certify.md section 11 (the lower path), Reproduce"
step(1, "lemma6_path_point", "{PY} lemma6_path.py point --out=lemma6_path_point.json", est=3, out=["lemma6_path_point.json"], doc=LP,
     note="the document gives about 5 min; 2.6 min on dh370. The state radius differs between machines (1.797e-16 on the machine "
          "that made the earlier file, 1.687e-16 on dh370; proof/A_certify.md, the note after the point table), so the file may not "
          "compare bit for bit")
step(1, "lemma6_path_box", "{PY} lemma6_path.py box --h=1e-9 --out=lemma6_path_box_1e-9.json", est=3,
     out=["lemma6_path_box_1e-9.json"], doc=LP,
     note="the document gives about 6 min; 2.7 min on dh370. Same platform difference as the point run (state radius 5.1992e-10 "
          "stored, 5.1991e-10 on dh370), so the file may not compare bit for bit")
step(1, "lemma6_krawczyk", "{PY} lemma6_path.py krawczyk --point=lemma6_path_point.json --box=lemma6_path_box_1e-9.json", est=0.1,
     after=["lemma6_path_point", "lemma6_path_box"], doc=LP, note="prints K(X) and the margins quoted in proof/A_certify.md section 11; "
     "its log is step_logs/lemma6_krawczyk.log")
LJ = "lemma6_jump.py --box=lemma6_path_box_1e-9.json"
step(1, "lemma6_jump", "{PY} " + LJ + " --json=lemma6_jump_1e-9.json", est=3, after=["lemma6_path_box"],
     out=["lemma6_jump_1e-9.json"], doc=LP, note="lemma 6a; the document gives 2-3 min")
step(1, "lemma6_jump_swap", "{PY} " + LJ + " --mutate=swap", exp=2, est=3, after=["lemma6_path_box"], doc=LP,
     note="exit 2: the control fails, as the document says it must")
step(1, "lemma6_jump_coords", "{PY} " + LJ + " --mutate=coords", exp=0, est=3, after=["lemma6_path_box"], doc=LP,
     note="exit 0: the control is not caught (rho_6a = 0.12 < 1), a recorded limitation of the harness (proof/A_certify.md 11.6)")
IFT = "proof/B_chain.md section 11 (B7's implicit function theorem); b8_chain_regen.sh"
IFTN = "reads this step's lemma6_path_point.json and lemma6_path_box_1e-9.json, and the stored b7_adjoint.json and b5_jump*.json; "
step(1, "b7_ift", "{PY} b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --json=b7_ift.json", est=0.1,
     after=["lemma6_path_point", "lemma6_path_box"], out=["b7_ift.json"], doc=IFT, note=IFTN + "its log is b7_ift.log (step_logs/b7_ift.log)")
step(1, "b7_ift_mutJD", "{PY} b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --mutate=JD", est=0.1,
     after=["lemma6_path_point", "lemma6_path_box"], doc=IFT, note="exit 0: the control is caught (b7_ift_mutJD.log ends 'MUTATION JD: the test must FAIL: caught')")
step(1, "b7_ift_d0_1e6", "{PY} b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e6.json", est=0.1, after=["lemma6_path_point", "lemma6_path_box"],
     doc=IFT, note="the stored b7_ift_d0_1e6.log has the exit status appended by b8_chain_regen.sh")
step(1, "b7_ift_d0_0", "{PY} b7_ift.py --adj=b7_adjoint.json --jump=b5_jump.json", est=0.1, after=["lemma6_path_point", "lemma6_path_box"],
     doc=IFT, note="the stored b7_ift_d0_0.log has the exit status appended by b8_chain_regen.sh")
B5B = "proof/B5_inner.md section 10 (Reproduce)"
step(1, "b5_bounds", "{PY} b5_bounds.py --kappa=0.3 --Z=0.0085 --json=b5_bounds_k0.3_Z0.0085.json", est=0.2,
     out=["b5_bounds_k0.3_Z0.0085.json"], doc=B5B, note="the document gives about 10 s; the stored b5_label.json and b5_jump*.json read this "
     "file and are not regenerated here")
step(1, "b5_path", "{PY} b5_path.py --n=1e8", est=0.3, after=["b5_bounds"], doc=B5B,
     note="reads this step's b5_bounds_k0.3_Z0.0085.json; the stored b5_path_n1e8.log is its output (step_logs/b5_path.log), about 10 s")
# the twelve commands of b5_mutations.log, one step each; a script exits 0 when its mutation is caught (b5_system.py: 1)
B5_MUT = [("stokes", "b5_path.py --n=1e8 --mutate=stokes", ["b5_bounds"]),
          ("system_epsCB", "b5_system.py --mutate=epsCB", []),
          ("system_theta", "b5_system.py --mutate=theta", []),
          ("system_t5", "b5_system.py --mutate=t5", []),
          ("formulas_res", "b5_formulas.py --mutate=res", []),
          ("numeric_offsol", "b5_numeric.py residual --mutate=offsol", []),
          ("bounds_check_res", "b5_bounds.py check --mutate=res", []),
          ("bounds_check_jacP", "b5_bounds.py check --mutate=jacP", []),
          ("bounds_jac", "b5_bounds.py --kappa=0.3 --Z=0.0085 --mutate=jac", []),
          ("bounds_series", "b5_bounds.py --kappa=0.3 --Z=0.0085 --mutate=series", []),
          ("data_gauge", "b5_data.py --mutate=gauge", []),
          ("threshold_sum", "b5_threshold.py --mutate=sum", ["b5_bounds"])]
for tag, args, after in B5_MUT:
    caught = 1 if tag.startswith("system_") else 0                 # b5_system.py exits 1 when its mutation is caught
    step(1, "b5_mut_" + tag, "{PY} " + args, exp=caught, est=0.1, after=after, doc=B5B,
         note=f"exit {caught}: the mutation is caught (its block of b5_mutations.log, step_logs/b5_mut_" + tag + ".log)")
LCS = "proof/B_chain.md section 11 (Reproduce): lemma LC"
step(1, "b8m_lc", "{PY} b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip --log=b8m_lc_K4.log", est=12,
     out=["b8m_lc_K4.log", "b8m_lc_lip.json"], doc=LCS, note="the document gives about 4 + 8 min; 3.2 min on dh370; "
     "reads the stored b8m_h8 and b8m_bounds logs. The stored b8m_lc_K4.log has two run times that differ")
step(1, "mutations_M", "{PY} mutations_M.py", est=0.5, out=[],
     doc="proof/A_lemmas_M.md section 10 (`mutations_M.py`): the 13 cheap entries, verdict only. The stored lemmas_M_runs/mutations_M.json "
         "has 21 entries (`--all`: it also needs the saved 6b1(3) rows), so its step is `mutations_M --all` in stage 2")

# M = 1, first order (the point and the box that A_M2_chart_M1 centres on)
step(1, "m1_c1", "{PY} certify_M.py m1", est=None, out=["data/A_M_point_M1.json", "data/A_M_box_M1_1e-9.json"],
     doc="proof/A_M.md section 8 (writes data/A_M_point_M1.json and data/A_M_box_M1_1e-9.json); the document says about 40 min",
     note="the work copy is why this command can run as written: it writes into its own data/")
step(1, "m1_c1_mut", "{PY} certify_M.py m1 --mutate=m1ref", exp=1, after=["m1_c1"], doc="proof/A_M.md section 8: must print NOT REPRODUCED",
     est=1, note="exit 1 on dh370, mm5 and win2 in the first stage 1 run")

# M = 1, second order
A2 = "proof/A_M2.md section 7"
step(1, "m1_chart", "{PY} certify_M2.py chart 1 --centre=data/A_M_point_M1.json --fd=data/A_M2_fd_M1.json "
     "--out=data/A_M2_chart_M1.json", after=["m1_c1"], est=1, out=["data/A_M2_chart_M1.json"], doc=A2 + " (the M = 1 chart: centre without --use_out)")


def c2_box(M, h, w, tag, mutate=None, est=2, after=("m1_chart",), chart="data/A_M2_chart_M1.json", extra_out=()):
    m = f" --mutate={mutate}" if mutate else ""
    name = f"A_M2_box_M{M}_{tag}"
    step(1, f"box_M{M}_{tag}", f"{{PY}} certify_M2.py box {M} --chart={chart} --h={h} --w={w}{m} --out=data/{name}.json "
         f"--log=logs/{name}.log", after=list(after), est=est, out=[f"data/{name}.json", f"logs/{name}.log"] + list(extra_out), doc=A2)
    return f"box_M{M}_{tag}", f"data/{name}.json"


b6, f6 = c2_box(1, "1e-6", "0", "1e-6")
step(1, "kr_M1_1e-6", f"{{PY}} certify_M2.py krawczyk --box={f6} --shrink --reference=thmA1", after=[b6], est=1, doc=A2 + ": REPRODUCED")
step(1, "kr_M1_1e-6_ref", f"{{PY}} certify_M2.py krawczyk --box={f6} --shrink --reference=thmA1 --mutate=ref", exp=1, after=[b6], est=1,
     doc=A2 + ": must not reproduce", note="exit 1 on dh370, mm5 and win2 in the first stage 1 run")
step(1, "ctl_M1_1e-6", f"{{PY}} certify_M2.py controls --box={f6}", after=[b6], est=2, doc=A2 + ": exit 0")
step(1, "rc_M1_1e-6", f"{{PY}} certify_M_recheck.py {f6}", after=[b6], est=1, doc=A2 + ": pass")
step(1, "rc_M1_1e-6_mut", f"{{PY}} certify_M_recheck.py {f6} --mutate", exp=1, after=[b6], est=1, doc=A2 + ": fail")
b4, f4 = c2_box(1, "1e-4", "0", "1e-4")
step(1, "kr_M1_1e-4", f"{{PY}} certify_M2.py krawczyk --box={f4} --best", after=[b4], est=1, doc=A2 + ": 2.06e-5")
for mut in ("lin2", "w0"):
    b, f = c2_box(1, "1e-6", "0", f"1e-6_mut_{mut}", mutate=mut)
for mut in ("none", "lin2", "w0"):
    b, f = c2_box(1, "1e-9", "0", f"1e-9_d2_{mut}", mutate=mut)
    step(1, f"d2_M1_1e-9_{mut}", f"{{PY}} certify_M2.py d2check --box={f} --fd=data/A_M2_fd_M1.json", exp=0 if mut == "none" else 1,
         after=[b], est=1, doc=A2 + (": pass" if mut == "none" else ": must fail"))

# M = 1, lemma 6b1 covering (lemma6b1_cover.py; its runs go to lemma6b1_runs/)
CV = "solver/proof/lemma6b1_cover.py usage block"
step(1, "cover_M1_ray", "{PY} lemma6b1_cover.py ray --h=1e-9", est=None, out=["lemma6b1_runs/ray.json"], doc=CV)
step(1, "cover_M1_rows", "{PY} lemma6b1_cover.py rows", est=None, after=["cover_M1_ray"],
     out=[f"lemma6b1_runs/row_{j:02d}.json" for j in range(12)], doc=CV + ": every row not yet saved (none is saved in the work copy)")
step(1, "cover_M1_check", "{PY} lemma6b1_cover.py check", est=0.1, after=["cover_M1_rows"], doc=CV)
step(1, "cover_M1_check_drop", "{PY} lemma6b1_cover.py check --drop=5,3", exp=3, est=0.1, after=["cover_M1_rows"], doc=CV + ": must fail",
     note="exit 3 on dh370, mm5 and win2 in the first stage 1 run, as at M = 5")
step(1, "cover_M1_control", "{PY} lemma6b1_cover.py control --json=lemma6b1_runs/control.json", exp=0, est=0.2, after=["cover_M1_ray"],
     out=["lemma6b1_runs/control.json"], doc=CV + " (`control` writes its JSON only with --json; the first inventory omitted it)")

# --------------------------------------------------------------------------------------------------------------------
# stage 2: M = 3. Measured on dh370 in the #1155 rerun: first-order box 563-674 s, C^2 box 1110-1369 s, 6b1(3) ray 238 s, row 11 284 s
A1 = "proof/A_M.md section 8; I1155-dh370/run_m3_first_order.sh"
P3 = ("2.7264758856311463335934955261561100705557331671411,1.0156030948577872100059533565790022881883333496973,"
      "0.14441947847010155933389143095194965903793037966287,0.011087425888116783540971263261694760868044985018780")
RF = "proof/A_M.md section 8 (refine); comparison only: the stored centre stays the input, the output goes to the tag s5<x>"


def refine_test(M, tag, iters, modes, mixed=False):
    m = " --mixed" if mixed else ""
    step(2 if M == 3 else 3, f"refine_M{M}_{tag}", f"{{PY}} certify_M.py refine {M} --iters={iters} --modes={modes}{m} --tag=s5{tag} "
         f"--p={{PIN:data/A_M_refine_M{M}_{tag}.json}}", est=None, out=[f"data/A_M_refine_M{M}_s5{tag}.json", f"logs/A_M_refine_M{M}_s5{tag}.log"],
         doc=RF, note=f"from the first p_in recorded in data/A_M_refine_M{M}_{tag}.json, with its recorded iterations and modes")


refine_test(3, "a", 3, "H,full,H")
refine_test(3, "b", 2, "full,full")
refine_test(3, "c", 3, "H,full,H")


def c1_box(M, h, w, name, st, est, after=(), refine=None):
    r = refine or ('c' if M == 3 else 'd')
    step(st, f"c1box_{name}", f"{{PY}} certify_M.py box {M} --centre=data/A_M_refine_M{M}_{r}.json --use_out --h={h} --w={w} "
         f"--out=data/A_M_box_M{M}_{name}.json --log=logs/A_M_box_M{M}_{name}.log", est=est, after=list(after),
         out=[f"data/A_M_box_M{M}_{name}.json", f"logs/A_M_box_M{M}_{name}.log"], doc=A1 if M == 3 else "proof/A_M.md section 6.3 (line 504)")
    return f"c1box_{name}", f"data/A_M_box_M{M}_{name}.json"


b10, f10 = c1_box(3, "1e-10", "4e-16", "1e-10", 2, 11)
step(2, "c1kr_M3", f"{{PY}} certify_M.py krawczyk --box={f10} --hier", after=[b10], est=1, doc=A1)
step(2, "c1kr_M3_mut", f"{{PY}} certify_M.py krawczyk --box={f10} --hier --mutate=hier", exp=1, after=[b10], est=1, doc=A1 + " (1 expected)")
step(2, "c1ctl_M3", f"{{PY}} certify_M.py controls --box={f10}", after=[b10], est=3, doc=A1)
step(2, "c1rc_M3", f"{{PY}} certify_M_recheck.py {f10}", after=[b10], est=1, doc=A1)
step(2, "c1rc_M3_mut", f"{{PY}} certify_M_recheck.py {f10} --mutate", exp=1, after=[b10], est=1, doc=A1 + " (1 expected)")
step(2, "c1exp_M3", f"{{PY}} certify_M.py export6a --box={f10} --out=data/A_M_6a_M3_1e-10.json", after=[b10], est=1,
     out=["data/A_M_6a_M3_1e-10.json"], doc=A1)
step(2, "c1in_M3", "{PY} -c \"import json; d = json.load(open('data/A_M_6a_M3_1e-10.json')); d['x'] = d['p']; "
     "json.dump(d, open('data/A_M_6a_M3_1e-10_in.json', 'w'))\"", after=["c1exp_M3"], est=0.1, out=["data/A_M_6a_M3_1e-10_in.json"],
     doc="the stored _in file is the export plus x = p (checked in step 0: 4 leaves differ, all /x)",
     note="written by json.dump: the leaves, not the text layout, equal the stored file's")
step(2, "sc_M3_stored", f"{{PY}} start_cover_M2.py --box={f10}", exp=1, after=[b10], est=0.5, doc=A1 + " (1 expected: not covered by a stored row)")
step(2, "sc_M3_rerun", f"{{PY}} start_cover_M2.py --box={f10} --rerun", after=[b10], est=1, doc=A1)
step(2, "sc_M3_rerun_overlap", f"{{PY}} start_cover_M2.py --box={f10} --rerun --mutate=overlap", exp=1, after=[b10], est=1, doc=A1 + " (1 expected)")
step(2, "sc_M3_selftest", f"{{PY}} start_cover_M2.py --box={f10} --selftest", after=[b10], est=2, doc=A1)
# centred at refine_a like the stored rows of lemma FP(3), so its series cuts at N = 94
b9, f9 = c1_box(3, "1e-9", "1e-16", "1e-9", 2, 10, refine="a")
step(2, "c1exp_M3_1e-9", f"{{PY}} certify_M.py export6a --box={f9} --out=data/A_M_6a_M3_1e-9.json", after=[b9], est=1, out=["data/A_M_6a_M3_1e-9.json"],
     doc="proof/A_M.md section 6.2: the first run (h = 1e-9, w = 1e-16); the export as for 1e-10")
# the sub-box is this box's largest passing outer half-width, which c1kr_M3_1e-9 prints; it is tuned to the centre, so it moves with it
SUB9 = "9.697737297875248e-12,1e-16"
A9 = "proof/A_M.md section 6.2 (lines 372-382)"
step(2, "c1kr_M3_1e-9", f"{{PY}} certify_M.py krawczyk --box={f9} --best --shrink", after=[b9], est=1, doc=A9,
     note="prints `largest passing outer half-width 9.697737297875248e-12`, the --sub of the next four; log: logs/A_M_krawczyk_M3_1e-9.log")
step(2, "c1ctl_M3_1e-9", f"{{PY}} certify_M.py controls --box={f9} --sub={SUB9}", exp=1, after=[b9], est=1,
     doc=A9 + " (1 expected: C6 UNEXPECTED, `CONTROLS SOME UNEXPECTED`)", note="log: logs/A_M_controls_M3_1e-9.log")
step(2, "c1hier_M3_1e-9", f"{{PY}} certify_M.py krawczyk --box={f9} --sub={SUB9} --hier", exp=1, after=[b9], est=1,
     doc=A9 + " (1 expected: K(X) True, hier check (a) False, (b) True)", note="log: logs/A_M_hier_M3_1e-9.log")
step(2, "c1hier_M3_1e-9_mut", f"{{PY}} certify_M.py krawczyk --box={f9} --sub={SUB9} --hier --mutate=hier", exp=1, after=[b9], est=1,
     doc=A9 + " (1 expected: the mutation is caught, (a) and (b) False)", note="log: logs/A_M_hier_M3_1e-9_mutate.log")
step(2, "c1rc_M3_1e-9", f"{{PY}} certify_M_recheck.py {f9} --sub={SUB9}", after=[b9], est=1, doc=A9,
     note="log: logs/A_M_recheck_M3_1e-9.log")
step(2, "sc_M3_1e-9_rerun", f"{{PY}} start_cover_M2.py --box={f9} --rerun", after=[b9], est=1,
     doc="proof/A_M.md section 6.2 (lines 409-412): N = 94, covered by the row about x_hat +- 1e-6, the rerun passes",
     note="log: logs/start_cover_M3_1e-9.log")

A2 = "proof/A_M2.md section 7"
step(2, "m3_chart", "{PY} certify_M2.py chart 3 --centre=data/A_M_refine_M3_c.json --use_out --fd=data/A_M2_fd_M3.json --out=data/A_M2_chart_M3.json",
     est=1, out=["data/A_M2_chart_M3.json"], doc=A2)


def c2_box3(h, w, tag, mutate=None, est=23):
    m = f" --mutate={mutate}" if mutate else ""
    name = f"A_M2_box_M3_{tag}"
    step(2, f"box_M3_{tag}", f"{{PY}} certify_M2.py box 3 --chart=data/A_M2_chart_M3.json --h={h} --w={w}{m} --out=data/{name}.json --log=logs/{name}.log",
         after=["m3_chart"], est=est, out=[f"data/{name}.json", f"logs/{name}.log"], doc=A2)
    return f"box_M3_{tag}", f"data/{name}.json"


b8, f8 = c2_box3("1e-8", "1e-13", "1e-8")
step(2, "kr_M3_1e-8", f"{{PY}} certify_M2.py krawczyk --box={f8} --shrink --reference=AM3", after=[b8], est=1, doc=A2 + ": REPRODUCED")
step(2, "ctl_M3_1e-8", f"{{PY}} certify_M2.py controls --box={f8}", after=[b8], est=3, doc=A2)
step(2, "d2_M3_1e-8", f"{{PY}} certify_M2.py d2check --box={f8} --fd=data/A_M2_fd_M3.json", after=[b8], est=1, doc=A2)
step(2, "rc_M3_1e-8", f"{{PY}} certify_M_recheck.py {f8}", after=[b8], est=1, doc=A2)
step(2, "rc_M3_1e-8_mut", f"{{PY}} certify_M_recheck.py {f8} --mutate", exp=1, after=[b8], est=1, doc=A2 + " (1 expected)")
b6_, f6_ = c2_box3("1e-6", "1e-11", "1e-6", est=10)
for mut in ("lin2", "chart"):
    b, f = c2_box3("1e-8", "1e-13", f"1e-8_mut_{mut}", mutate=mut)
    step(2, f"d2_M3_1e-8_{mut}", f"{{PY}} certify_M2.py d2check --box={f} --fd=data/A_M2_fd_M3.json", exp=1, after=[b], est=1, doc=A2 + ": must fail")

J3 = "proof/A_lemmas_M.md section 10; I1155-dh370/run_m1_m3_6a.sh"
step(2, "jump_M3", "{PY} lemma6_jump_M.py --M=3 --box=data/A_M_6a_M3_1e-10_in.json --save-B=lemmas_M_runs/lemma6a_M3_cert_B.json "
     "--json=lemmas_M_runs/lemma6a_M3_cert.json", after=["c1in_M3"], est=17, out=["lemmas_M_runs/lemma6a_M3_cert.json", "lemmas_M_runs/lemma6a_M3_cert_B.json"],
     doc=J3 + " (17 min)")
step(2, "jump_M3_partial", "{PY} lemma6_jump_M.py --M=3 --box=data/A_M_6a_M3_1e-10_in.json --load-B=lemmas_M_runs/lemma6a_M3_cert_B.json --mutate=partial",
     after=["jump_M3"], est=2, doc=J3 + " (exit 0: caught)")
step(2, "jump_M3_coords", "{PY} lemma6_jump_M.py --M=3 --box=data/A_M_6a_M3_1e-10_in.json --load-B=lemmas_M_runs/lemma6a_M3_cert_B.json --mutate=coords",
     exp=0, after=["jump_M3"], est=2, doc=J3 + " (exit 0, rho_6a 0.928: not caught since #413, as at M = 1 and on the pilot)")

C3 = f"--M=3 --h=1.1e-9 --tag=_cert --x={P3}"
CV3 = "proof/A_lemmas_M.md section 10; I1155-dh370/run_6b1_M3.sh and run_6b1_rows.sh"
step(2, "cover_M3_ray", f"{{PY}} lemma6b1_cover_M.py ray --c1 {C3}", est=4, out=["lemma6b1_runs_M3_cert/ray.json"], doc=CV,
     note="its stdout is lemmas_M_runs/cover_M3_cert_ray.log (regenerated at main 24430df0 in one uninterrupted run, #1158)")
for j in range(12):
    step(2, f"cover_M3_row{j}", f"{{PY}} lemma6b1_cover_M.py row {C3} --j={j}", est=5, after=["cover_M3_ray"], out=[f"lemma6b1_runs_M3_cert/row_{j:02d}.json"], doc=CV,
         note="its stdout is lemmas_M_runs/cover_M3_cert_row11.log" if j == 11 else "")
rows3 = [f"cover_M3_row{j}" for j in range(12)]
step(2, "cover_M3_check", f"{{PY}} lemma6b1_cover_M.py check {C3} --json=lemmas_M_runs/lemma6b1_check_M3_cert.json", after=rows3, est=0.1,
     out=["lemmas_M_runs/lemma6b1_check_M3_cert.json"], doc=CV)
step(2, "cover_M3_c1check", f"{{PY}} lemma6b1_cover_M.py c1check {C3}", after=rows3, est=5, doc=CV)
step(2, "cover_M3_c1check_nov", f"{{PY}} lemma6b1_cover_M.py c1check --mutate=nov {C3}", after=rows3, est=5, doc=CV + " (exit 0 at M = 3)")
# c1check at the half-widths of the excited zeros' boxes (1e-11) and below (1e-13), on the fundamental centre: its inflation scales
# with h, so the nov control fires there (#1081). At the excited centres it fires at 1e-11, not at 1e-13 (proof/A_lemmas_M.md).
# The fixed 1e-11 of before does not fire at h = 1e-11: exit 3
for e, hz in (("11", "1e-11"), ("13", "1e-13")):
    CH = f"--M=3 --h={hz} --tag=_c1h{e} --x={P3}"
    CH1081 = "#1081; proof/A_lemmas_M.md, controls for the C^1 mode"
    step(2, f"cover_M3_h{e}_ray", f"{{PY}} lemma6b1_cover_M.py ray --c1 {CH}", est=4, doc=CH1081,
         note="its ray.json is not stored: only the controls below read it")
    step(2, f"cover_M3_h{e}_c1check", f"{{PY}} lemma6b1_cover_M.py c1check {CH}", after=[f"cover_M3_h{e}_ray"], est=1, doc=CH1081)
    step(2, f"cover_M3_h{e}_c1check_nov", f"{{PY}} lemma6b1_cover_M.py c1check --mutate=nov {CH}", after=[f"cover_M3_h{e}_ray"], est=1,
         doc=CH1081 + f" (exit 0 at h = {hz})")
step(2, "cover_M3_h11_c1check_nov_fixed", f"{{PY}} lemma6b1_cover_M.py c1check --mutate=nov --c1tol=1e-11 --M=3 --h=1e-11 --tag=_c1h11 --x={P3}",
     exp=3, after=["cover_M3_h11_ray"], est=1, doc=CH1081 + " (3 expected: the fixed 1e-11 equals h, the control cannot fire)")
step(2, "sc_lemmas_M3", "{PY} start_cover_lemmas_M.py --M=3 --rerun", after=["jump_M3"], est=1, doc="I1155-dh370/run_fp.sh")
step(2, "sets_M3", "{PY} theorem_A_sets_M.py --M=3", after=[b10, "cover_M3_ray", "jump_M3"], est=1,
     doc="solver/proof/theorem_A_sets_M.py usage block (X_c and X_b at M = 3)",
     note="the exit status is not in the documents for this call: expected 0, to be confirmed by the first run")
step(2, "mutations_M_all", "{PY} mutations_M.py --all", after=rows3 + ["jump_M3"], est=62, out=["lemmas_M_runs/mutations_M.json"],
     doc="mutations_M.py usage block; the stored run has 21 entries (3741 s on the 2-core machine)")

# --------------------------------------------------------------------------------------------------------------------
# stage 3: M = 5. Measured on dh370 in the #1155 rerun: C^2 box 4820-6479 s, 6b1(5) ray 2436 s, rows 1559-2574 s each
refine_test(5, "a", 1, "H")
refine_test(5, "b", 1, "full")
refine_test(5, "c", 2, "full,full", mixed=True)
refine_test(5, "d", 1, "full", mixed=True)
c1_box(5, "1e-13", "1e-19,1e-23", "1e-13", 3, None)
A5 = "proof/A_M2.md sections 7 and 6.4"
step(3, "m5_chart", "{PY} certify_M2.py chart 5 --centre=data/A_M_refine_M5_d.json --use_out --fd=data/A_M2_fd_M5.json --out=data/A_M2_chart_M5.json",
     est=1, out=["data/A_M2_chart_M5.json"], doc=A5)


def c2_box5(h, w, tag, mutate=None, est=100):
    m = f" --mutate={mutate}" if mutate else ""
    name = f"A_M2_box_M5_{tag}"
    step(3, f"box_M5_{tag}", f"{{PY}} certify_M2.py box 5 --chart=data/A_M2_chart_M5.json --h={h} --w={w}{m} --out=data/{name}.json --log=logs/{name}.log",
         after=["m5_chart"], est=est, out=[f"data/{name}.json", f"logs/{name}.log"], doc=A5)
    return f"box_M5_{tag}", f"data/{name}.json"


b5, f5 = c2_box5("1e-10", "1e-18,1e-19", "1e-10")
step(3, "kr_M5", f"{{PY}} certify_M2.py krawczyk --box={f5} --shrink --hier", after=[b5], est=2, doc="I1155-dh370/run_m5.sh")
step(3, "kr_M5_mut", f"{{PY}} certify_M2.py krawczyk --box={f5} --hier --mutate=hier", exp=1, after=[b5], est=2, doc=A5 + ": must fail")
step(3, "ctl_M5", f"{{PY}} certify_M2.py controls --box={f5}", after=[b5], est=5, doc="I1155-dh370/run_m5.sh")
step(3, "d2_M5", f"{{PY}} certify_M2.py d2check --box={f5} --fd=data/A_M2_fd_M5.json", after=[b5], est=2, doc="I1155-dh370/run_m5.sh")
step(3, "rc_M5", f"{{PY}} certify_M_recheck.py {f5}", after=[b5], est=2, doc="I1155-dh370/run_m5.sh")
step(3, "rc_M5_mut", f"{{PY}} certify_M_recheck.py {f5} --mutate", exp=1, after=[b5], est=2, doc="I1155-dh370/run_m5.sh (1 expected)")
step(3, "exp6a_M5", f"{{PY}} certify_M2.py export6a --box={f5} --out=data/A_M2_6a_M5_1e-10.json", after=[b5], est=1, out=["data/A_M2_6a_M5_1e-10.json"], doc=A5)
b59, f59 = c2_box5("1e-9", "1e-17,1e-18", "1e-9")
step(3, "kr_M5_1e-9", f"{{PY}} certify_M2.py krawczyk --box={f59} --shrink", exp=1, after=[b59], est=2,
     doc="proof/A_M2.md section 6.5: this run fails its own test (K(X) is not inside int X), as documented")
b511, f511 = c2_box5("1e-11", "1e-19,1e-20", "1e-11")
step(3, "kr_M5_1e-11", f"{{PY}} certify_M2.py krawczyk --box={f511} --shrink", after=[b511], est=2,
     doc=A5 + ": passes; --hier is not used here: its check that the hier zero lies in the hull of the 1e-11 box cannot hold, the hull half-width "
     "1e-11 being below hier's spread 1.7e-11 (the first inventory had --hier and exited 1)")
b5m, f5m = c2_box5("1e-11", "1e-19,1e-20", "1e-11_mut_lin2", mutate="lin2")
step(3, "d2_M5_mut_lin2", f"{{PY}} certify_M2.py d2check --box={f5m} --fd=data/A_M2_fd_M5.json", exp=1, after=[b5m], est=2, doc=A5 + ": exit 1")
# D2's other two M = 5 controls (proof/A_M2.md section 5: the start data's second derivatives dropped, the chart term dropped): the box
# run about 46 min at below-normal priority on win2 (I1158-win2/long-regen, with 6 other jobs), then the three readers. The raw-data
# repository keeps these two boxes (I300-dh370/), so data/A_M2_box_M5_1e-10_mut_*.json is a new file here, not stored.
for mu in ("w0", "chart"):
    bm, fm = c2_box5("1e-10", "1e-18,1e-19", f"1e-10_mut_{mu}", mutate=mu, est=46)
    step(3, f"d2_M5_mut_{mu}", f"{{PY}} certify_M2.py d2check --box={fm} --fd=data/A_M2_fd_M5.json", exp=1, after=[bm], est=1,
         doc=A5 + ": exit 1", note=f"stdout: logs/A_M2_d2check_M5_1e-10_mut_{mu}.log")
    step(3, f"d2mid_M5_mut_{mu}", f"{{PY}} review_M2_d2mid.py {fm} data/A_M2_fd_M5.json", exp=1, after=[bm], est=1,
         doc=A5 + ": the midpoint form is far outside (exit 1)", note=f"stdout: logs/A_M2_d2mid_M5_1e-10_mut_{mu}.log")
    step(3, f"kr_M5_mut_{mu}", f"{{PY}} certify_M2.py krawczyk --box={fm}", after=[bm], est=1,
         doc=A5 + ": the Krawczyk test passes (the table of section 5)", note=f"stdout: logs/A_M2_krawczyk_M5_1e-10_mut_{mu}.log")
# lemma 6a(5): the stored result (raw I103-macm3, rho_6a 0.2310) used the sub-box export, start box radius 4.39e-12; the full export has 4.34e-4
J5 = "I103-macm3/*.cmd (the chain of the stored lemma 6a(5)); I1155-dh370/run_m1_m3_6a.sh for --x and the controls; proof/A_M2.md line 441"
SUB = "--sub=1e-18,1e-26,1e-27"
SBX = "data/A_M2_6a_M5_sub1e-18.json"
step(3, "kr_M5_sub", f"{{PY}} certify_M2.py krawczyk --box={f5} {SUB}", after=[b5], est=2, doc=J5)
step(3, "exp6a_M5_sub", f"{{PY}} certify_M2.py export6a --box={f5} {SUB} --out={SBX}", after=["kr_M5_sub"], est=1, out=[SBX], doc=J5,
     note="the start box of this export has radius 4.39e-12; the full export's (exp6a_M5) has 4.34e-4, with which lemma 6a(5) cannot be established")
X5 = f"--x={{P:{SBX}}}"
step(3, "jump_M5", f"{{PY}} lemma6_jump_M.py --M=5 --box={SBX} {X5} --rp=0.08 --k=20 --save-B=lemmas_M_runs/lemma6a_M5_cert_B.json "
     "--json=lemmas_M_runs/lemma6a_M5_cert.json", after=["exp6a_M5_sub"], est=25, out=["lemmas_M_runs/lemma6a_M5_cert.json", "lemmas_M_runs/lemma6a_M5_cert_B.json"],
     doc=J5, note="534 s on the Apple M3 of I103; 1372 s of integration on dh370 at F2")
for mu, code in (("partial", 0), ("coords", 2)):
    step(3, f"jump_M5_{mu}", f"{{PY}} lemma6_jump_M.py --M=5 --box={SBX} {X5} --rp=0.08 --k=20 --load-B=lemmas_M_runs/lemma6a_M5_cert_B.json --mutate={mu}",
         exp=code, after=["jump_M5"], est=1, doc=J5 + f" (exit {code})")
step(3, "jump_M5_swap", f"{{PY}} lemma6_jump_M.py --M=5 --box={SBX} {X5} --rp=0.08 --k=20 --mutate=swap", exp=0, after=["exp6a_M5_sub"], est=5,
     doc=J5 + " (exit 0: the failure is expected; 232 s in I103)")

C5 = "--M=5 --h=1e-18 --tag=_cert --x={P:data/A_M2_box_M5_1e-10.json}"
CV5 = "I1155-dh370/run_6b1_M5.sh; proof/A_lemmas_M.md section 10"
step(3, "cover_M5_ray", f"{{PY}} lemma6b1_cover_M.py ray --c1 {C5}", after=[b5], est=41, out=["lemma6b1_runs_M5_cert/ray.json"], doc=CV5)
step(3, "cover_M5_row17", f"{{PY}} lemma6b1_cover_M.py row {C5} --j=17", after=["cover_M5_ray"], est=26, out=["lemma6b1_runs_M5_cert/row_17.json"], doc=CV5 + " (the pilot row)")
for j in range(17):
    step(3, f"cover_M5_row{j}", f"{{PY}} lemma6b1_cover_M.py row {C5} --j={j}", after=["cover_M5_row17"], est=43, out=[f"lemma6b1_runs_M5_cert/row_{j:02d}.json"], doc=CV5)
rows5 = ["cover_M5_row17"] + [f"cover_M5_row{j}" for j in range(17)]
step(3, "cover_M5_check", f"{{PY}} lemma6b1_cover_M.py check {C5} --json=lemmas_M_runs/lemma6b1_check_M5_cert.json", after=rows5, est=0.1,
     out=["lemmas_M_runs/lemma6b1_check_M5_cert.json"], doc=CV5)
step(3, "cover_M5_drop", f"{{PY}} lemma6b1_cover_M.py check {C5} --drop=9,5", exp=3, after=rows5, est=0.1, doc=CV5 + " (3 expected)")
step(3, "cover_M5_g0", f"{{PY}} lemma6b1_cover_M.py check {C5} --mutate=g0", exp=3, after=rows5, est=0.1, doc=CV5 + " (3 expected)")
step(3, "cover_M5_droprow", f"{{PY}} lemma6b1_cover_M.py check {C5} --mutate=droprow:0", exp=3, after=rows5, est=0.1,
     doc=CV5 + " (3 expected: C8, b_1 = 392.76 < g0 = 402)")
step(3, "cover_M5_c1check", f"{{PY}} lemma6b1_cover_M.py c1check {C5}", after=rows5, est=10, doc=CV5)
step(3, "cover_M5_c1check_nov", f"{{PY}} lemma6b1_cover_M.py c1check --mutate=nov {C5}", exp=3, after=rows5, est=10,
     doc=CV5 + " (3 expected at h = 1e-18: the planted points equal x^ in doubles)")
step(3, "cover_M5_mutate", f"{{PY}} lemma6b1_cover_M.py mutate {C5} --j=0", exp=0, after=rows5, est=40, doc=CV5 + " (0 expected: no disc certifies)")
SC5 = "proof/A_lemmas_M.md section 10"
step(3, "sc_M5", "{PY} start_cover_M2.py", after=[b5], est=1, doc=SC5)
step(3, "sc_M5_rerun", "{PY} start_cover_M2.py --rerun", after=[b5], est=1, doc=SC5)
step(3, "sc_M5_selftest", "{PY} start_cover_M2.py --selftest", after=[b5], est=2, doc=SC5)
step(3, "sc_lemmas_M5", "{PY} start_cover_lemmas_M.py --M=5 --raw={RAWREPO} --rerun", after=["jump_M5"], est=1, doc=SC5,
     note="reads the stored raw inputs (folders named in the script), not the regenerated ones")
step(3, "sc_lemmas_M5_selftest", "{PY} start_cover_lemmas_M.py --M=5 --raw={RAWREPO} --selftest", est=2, doc=SC5, note="as above")
step(3, "sets_M5", "{PY} theorem_A_sets_M.py --M=5 --raw={RAWREPO}", est=1, doc=SC5, note="as above")
step(3, "sets_M5_selftest", "{PY} theorem_A_sets_M.py --M=5 --raw={RAWREPO} --selftest", est=2, doc=SC5, note="as above")

# --------------------------------------------------------------------------------------------------------------------
# stage 4: the fast subset that .github/workflows/bits.yml runs on Ubuntu, macOS and Windows and compares across them (#1167): about 5
# minutes on one runner. Its M = 1 box is m1_c1 (stage 1); the rest are below, with la.py's double-double path. A covering row needs its ray in the same run directory,
# so both use the tag _ci (the same commands as cover_M1_ray and row 11 of cover_M1_rows: their files equal those of stage 1). The two
# structure steps and the plan print only (step_logs/<id>.log); their inputs are stored files: the refinement centres, the finite
# differences and the chart.
step(4, "ci_cover_ray", "{PY} lemma6b1_cover.py ray --tag=_ci --h=1e-9", est=0.5, out=["lemma6b1_runs_ci/ray.json"], doc=CV,
     note="cover_M1_ray with the tag _ci: lemma6b1_runs_ci/ray.json has the leaves of lemma6b1_runs/ray.json")
step(4, "ci_cover_row11", "{PY} lemma6b1_cover.py row --tag=_ci --j=11 --h=1e-9", est=0.3, after=["ci_cover_ray"],
     out=["lemma6b1_runs_ci/row_11.json"], doc=CV, note="row 11 of cover_M1_rows with the tag _ci: lemma6b1_runs_ci/row_11.json has "
     "the leaves of lemma6b1_runs/row_11.json")
step(4, "ci_structure_M5", "{PY} certify_M2_fd.py structure 5 --centre=data/A_M_refine_M5_d.json --fd=data/A_M2_fd_M5.json", est=0.1,
     doc="proof/A_M2.md section 6.4 (line 517)", note="first-order chart; logs/A_M2_structure_M5.log is this output followed by the next step's")
step(4, "ci_structure_M5_chart", "{PY} certify_M2_fd.py structure 5 --centre=data/A_M_refine_M5_d.json --fd=data/A_M2_fd_M5.json "
     "--chart=data/A_M2_chart_M5.json", est=0.1, doc="proof/A_M2.md section 6.4 (line 517)", note="second-order chart")
step(4, "ci_plan_M5", "{PY} certify_M.py plan --centre=data/A_M_refine_M5_a.json", est=0.1, doc="proof/A_M.md section 8 (the plan logs)",
     note="its output is logs/A_M_plan_M5_it0.log")
step(4, "ci_la_dd", "{PY} la_dd_bits.py", est=0.1, doc="solver/proof/la_dd_bits.py (#1167, part 4)",
     note="la.py's double-double path (multidouble 6.7.0, requirements-dd.txt) on planted Hilbert, Vandermonde and eigenvalue problems: the sha256 "
          "of every result; its output is step_logs/ci_la_dd.log")
# (stage, id) of every step of the fast subset, in the order of the runs
CI_SUBSET = [(1, "m1_c1"), (4, "ci_cover_ray"), (4, "ci_cover_row11"), (4, "ci_structure_M5"), (4, "ci_structure_M5_chart"), (4, "ci_plan_M5"),
             (4, "ci_la_dd")]

# --------------------------------------------------------------------------------------------------------------------
# what is not regenerated, with the reason (a file or a glob relative to solver/proof)
NOT_REGEN = {
    "data/A_M2_fd_M*.json": "finite differences of the C^1 numerics: an input made by certify_M2_fd.py (`run` and `combine`: long runs, not a "
                            "step here); the runs read the same bytes on every machine",
    "data/A_M_pilot_M5.json": "a pilot (timing and a stopped run), not a certificate",
    "data/A_M_refine_M*_[abcd].json": "the centres p^ (a numerical choice: any centre is allowed, the test is what is rigorous): inputs, "
                                      "kept so that the quoted zero stays the same; the refine runs are comparison-only steps under "
                                      "another tag (stages 2 and 3)",
    "data/M7_zero_mp*.json": "the M = 7 zero and its check in multiprecision (m7_zero_mp.py, hours): an input, like the centres p^",
    "data/A_M2_chart_M7*.json": "the M = 7 chart from the stored finite differences (A_M2_fd_M7.json): an input, like the centres p^",
    "data/cone_cert_bounds.json": "float64 samples of the cone route's bounds (cone_cert_bounds.py): numerical evidence, no part of a certificate",
    "lemmas_M_runs/lemma6a_pilot_*.json": "NOT rigorous pilots (double-precision B1)",
    "lemmas_M_runs/estimate_M3.json": "planning (lemma6b1_estimate_M.py prints and stores estimates; exempt in the scan)",
    "lemmas_M_runs/zero_M*.json": "hier.py's double-precision zeros: inputs",
    "lemma6b1_runs_M3/*.json": "the hull method of 6b1, kept for the record (it fails on row 11)",
    "data/A_M_*_M3_e2*.json":
        "Theorem A(3) at the 2nd, 3rd and 4th echoing zeros (A_lemmas_M.md 7.2): not among the certificates of #1159; `excited_echo_zeros_M3.py --check` rebuilds their table",
    "data/A_M_*_M3_ez[12]*.json":
        "Theorem A(3) at the 2nd, 3rd and 4th echoing zeros (A_lemmas_M.md 7.2): not among the certificates of #1159; `excited_echo_zeros_M3.py --check` rebuilds their table",
    "lemmas_M_runs/echo_zeros_M3/*.json":
        "Theorem A(3) at the 2nd, 3rd and 4th echoing zeros (A_lemmas_M.md 7.2): not among the certificates of #1159; `excited_echo_zeros_M3.py --check` rebuilds their table",
    "data/A_M2_box_M5_s2b_*.json":
        "Theorem A(5) at the second echoing zero (A_lemmas_M.md 7.3): not among the certificates of #1159; `excited_echo_zeros_M3.py --M=5 --check` rebuilds its table",
    "data/A_M2_chart_M5_s2b.json":
        "Theorem A(5) at the second echoing zero (A_lemmas_M.md 7.3): not among the certificates of #1159; `excited_echo_zeros_M3.py --M=5 --check` rebuilds its table",
    "data/A_M_refine_M5_s2*.json":
        "Theorem A(5) at the second echoing zero (A_lemmas_M.md 7.3): the centres p^ (inputs, kept so that the quoted zero stays the same); not among the certificates of #1159",
}
# stored outputs of long units that are not steps: not certificate steps, or kept for the record, each run once by hand (I1158-win2/long-regen:
# below-normal, 6 at a time, main 24430df0). (id, minutes on win2, files, reason). The pilots are not platform-independent: at 43c8c104 the
# same unit gives different B and rho_6a balls on Linux and on Windows (I1158-win2/long-regen/ctl_43c8c104 against I1158-dh370/pilot_B_regen).
LONG = [
    ("A_M_box_M5_{3e-11,1e-12a,1e-12b}", 23, ["logs/A_M_box_M5_3e-11.log", "logs/A_M_box_M5_1e-12a.log", "logs/A_M_box_M5_1e-12b.log"],
     "the first-order M = 5 box runs of proof/A_M.md section 7: all fail (section 6.3); their JSON is not stored"),
    ("hull_M3_{h1e-9,h1e-8}", 4, ["lemma6b1_runs_M3/ray.json", "lemma6b1_runs_M3/ray_partial.json", "lemma6b1_runs_M3/ray_h1e-8.json",
                                  "lemma6b1_runs_M3/ray_partial_h1e-8.json", "lemmas_M_runs/cover_M3_row11.log",
                                  "lemmas_M_runs/cover_M3_row11_h1e-9_hullrestart.log", "lemmas_M_runs/cover_M3_row11_h1e-8_hullrestart.log"],
     "the hull method of 6b1 at M = 3, kept for the record: row 11 fails (NOT_REGEN)"),
    ("lemma6a_pilot_xi{0.2,0.3,0.3_phat}", 4, ["lemmas_M_runs/lemma6a_pilot_M3_xi0.2.json", "lemmas_M_runs/lemma6a_pilot_M3_xi0.2.log",
                                               "lemmas_M_runs/lemma6a_pilot_M3_B.json", "lemmas_M_runs/lemma6a_pilot_M3_xi0.3.log",
                                               "lemmas_M_runs/lemma6a_pilot_M3_xi0.3_phat.json", "lemmas_M_runs/lemma6a_pilot_M3_xi0.3_phat.log"],
     "NOT rigorous pilots (double-precision B1), platform-dependent (NOT_REGEN)"),
    ("trunc_hier_M5", 7, ["trunc_hier_M5.log", "trunc_hier_M5_cut.log", "trunc_hier_M5_K13_J500_w1.0000.json"],
     "the hierarchical truncation model (amp_trunc_hiermodel.py 5 13 500): a numerical estimate, not a certificate"),
    ("b3_outer_M3_K100", 2, ["b3_outer_M3_K100.json", "b3_outer_M3_K100.log"],
     "the B3 outer series (b3_outer_M.py 3 100 --prec=512; the default 400 gives other leaves): no certificate output"),
    ("lemma6b1_rows_M1", 5, ["lemma6b1_runs/rows.log"],
     "the M = 1 covering rows 0 to 10 one after the other with --tag=_repro (the stored log's form); cover_M1_rows is the one-command form"),
]


def long_problems(outs=None):
    """a LONG file that is not stored, or that a step also lists as an output"""
    outs = outputs() if outs is None else outs
    files = [f for _, _, fs, _ in LONG for f in fs]
    return [f for f in files if not os.path.exists(os.path.join(HERE, f))] + [f for f in files if f in outs]


# the stored files whose steps belong to a stage that is not written yet
PENDING = {}


def stored():
    out = []
    for pat in ("data/*.json", "lemmas_M_runs/*.json", "lemma6b1_runs*/*.json"):
        out += [os.path.relpath(f, HERE).replace(os.sep, "/") for f in glob.glob(os.path.join(HERE, pat))]
    return sorted(f for f in out if not os.path.basename(f).startswith("detla_"))       # detla's own test data are not certificate outputs


def outputs(stages=None):
    return {o: s["id"] for s in STEPS if stages is None or s["stage"] in stages for o in s["out"]}


def classify(files, outs=None):
    """(listed as an output, not regenerated, pending stage, unlisted) for a list of stored files"""
    outs = outputs() if outs is None else outs
    res = {"output": [], "not": [], "pending": {}, "unlisted": []}
    for f in files:
        if f in outs:
            res["output"].append(f)
        elif any(fnmatch.fnmatch(f, p) for p in NOT_REGEN):
            res["not"].append(f)
        else:
            st = next((s for s, ps in PENDING.items() if any(fnmatch.fnmatch(f, p) for p in ps)), None)
            (res["pending"].setdefault(st, []).append(f) if st else res["unlisted"].append(f))
    return res


def structure_problems():
    ids = [s["id"] for s in STEPS]
    bad = [i for i in set(ids) if ids.count(i) > 1]
    bad += [f"{s['id']} after {a}" for s in STEPS for a in s["after"] if a not in ids]
    st = {s["id"]: s["stage"] for s in STEPS}
    bad += [f"{s['id']} (stage {s['stage']}) after {a} (stage {st[a]})" for s in STEPS for a in s["after"] if a in st and st[a] != s["stage"]]
    outs = [o for s in STEPS for o in s["out"]]
    bad += [f"{o} produced twice" for o in set(outs) if outs.count(o) > 1]
    return bad


def check(verbose=True):
    res = classify(stored())
    for k in ("output", "not", "unlisted"):
        if verbose:
            print(f"{k:9s}: {len(res[k])}")
    for st, fs in sorted(res["pending"].items()):
        if verbose:
            print(f"pending stage {st}: {len(fs)} files")
    for f in res["unlisted"]:
        print("UNLISTED:", f)
    prob = structure_problems()
    for p in prob:
        print("PROBLEM:", p)
    missing = [o for o in outputs(None) if o.endswith(".json") and not os.path.exists(os.path.join(HERE, o)) and not o.startswith("logs/")]
    for o in missing:
        print("NOTE: output with no stored counterpart (a new file):", o)
    return 0 if not (res["unlisted"] or prob) else 1


def selftest():
    ok = True

    def c(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    c("the steps are well formed (unique ids, `after` exists, no output twice)", not structure_problems())
    files = stored()
    c("every stored JSON is an output, not regenerated, or pending: none is unlisted", not classify(files)["unlisted"])
    c("control: a stored JSON added to data/ that no step lists is found as unlisted",
      classify(files + ["data/A_M_planted_unlisted.json"])["unlisted"] == ["data/A_M_planted_unlisted.json"])
    c("control: a step whose `after` does not exist is a problem",
      (STEPS.append(dict(stage=1, id="planted", cmd="", exp=0, est=None, after=["nothing"], out=[], doc="", note="")), bool(structure_problems()),
       STEPS.pop())[1])
    outs = outputs()
    import json
    c("the centre P3 of the stage 2 covering is the one stored in lemma6b1_runs_M3_cert/ray.json",
      P3 == ",".join(json.load(open(os.path.join(HERE, "lemma6b1_runs_M3_cert", "ray.json")))["x"]))
    c("control: a step that waits for a step of another stage is a problem",
      (STEPS.append(dict(stage=1, id="planted2", cmd="", exp=0, est=None, after=["sc_M3_rerun"], out=[], doc="", note="")), bool(structure_problems()),
       STEPS.pop())[1])
    def path_ok(o):
        return o.split("/")[0] in ("data", "lemmas_M_runs", "logs") or o.startswith("lemma6b1_runs") or o in ROOT_OUT
    c("every output is a path relative to solver/proof under data/, lemmas_M_runs/, lemma6b1_runs*/ or logs/, or is in ROOT_OUT",
      all(path_ok(o) for o in outs))
    c("control: a file kept in solver/proof/ itself that ROOT_OUT does not list is refused", not path_ok("b7_adjoint_point_mutT.json"))
    c("every ROOT_OUT file is the output of a step and is stored", all(o in outs and os.path.exists(os.path.join(HERE, o)) for o in ROOT_OUT))
    c("stage 1 covers every stored file of its families: the M = 1 boxes, charts, point, the tables, the sectors, the M = 1 rows",
      all(f in outs for f in ("data/A_M2_box_M1_1e-6.json", "data/A_M2_chart_M1.json", "data/A_M_point_M1.json", "data/A_M_box_M1_1e-9.json",
                              "lemmas_M_runs/fixed_point_M_table_M5.json", "lemmas_M_runs/lemmaS_scan_M3.json", "lemma6b1_runs/row_11.json")))
    c("every file of LONG is stored and no step lists it as an output", not long_problems())
    c("control: a LONG file that a step also lists is found", bool(long_problems(dict(outs, **{"logs/A_M_box_M5_3e-11.log": "planted"}))))
    c("control: the M = 5 w0 and chart controls have a box step, d2check, d2mid and Krawczyk readers",
      all(i in {s["id"] for s in STEPS} for mu in ("w0", "chart") for i in (f"box_M5_1e-10_mut_{mu}", f"d2_M5_mut_{mu}", f"d2mid_M5_mut_{mu}", f"kr_M5_mut_{mu}")))
    c("every step of the CI subset exists in its stage, and its steps wait only for steps of the subset",
      all(any(s["id"] == i and s["stage"] == st for s in STEPS) for st, i in CI_SUBSET)
      and all(a in {i for _, i in CI_SUBSET} for s in STEPS if s["stage"] == 4 for a in s["after"]))
    c("control: a subset that names a step in the wrong stage is found",
      not all(any(s["id"] == i and s["stage"] == st for s in STEPS) for st, i in CI_SUBSET + [(2, "ci_plan_M5")]))
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def tsv(stage=None):
    print("stage\tid\texit\test_min\tafter\toutputs\tcommand\tdoc")
    for s in STEPS:
        if stage is None or s["stage"] == stage:
            print("\t".join([str(s["stage"]), s["id"], "-" if s["exp"] is None else str(s["exp"]), "-" if s["est"] is None else str(s["est"]),
                             ",".join(s["after"]) or "-", ",".join(s["out"]) or "-", s["cmd"], s["doc"] + (" | " + s["note"] if s["note"] else "")]))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["tsv"]:
        tsv(int(a[1]) if len(a) > 1 else None)
    elif a[:1] == ["check"]:
        sys.exit(check())
    elif a[:1] == ["selftest"]:
        sys.exit(selftest())
    else:
        print(__doc__)
