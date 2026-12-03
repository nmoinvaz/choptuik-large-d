#!/usr/bin/env python3
"""Step 5 of #1159: which stored certificate outputs are regenerated, by which documented command, in which stage.

Every step is a documented command line, run verbatim from solver/proof/ of a work copy (step5_run.py) that holds the commit
under test and none of the outputs it regenerates, so a step that reads an upstream output reads the regenerated one. The
outputs are collected under the repository's own relative paths (data/, lemmas_M_runs/, lemma6b1_runs*/, logs/), which makes
the comparison of two machines, and of a machine with the stored files, a file-by-file one, and step 7 a copy.

Tokens: {PY} the interpreter; {RAWREPO} a clone of choptuik-large-d-raw (inputs that live there);
{P:<json>} the "p" of a box file joined with commas, read when the step starts.

    python3 step5_inventory.py tsv [STAGE]      print step5_inventory.tsv (all stages, or one)
    python3 step5_inventory.py check            S5-1: every stored JSON is an output of a step, or is not regenerated with a
                                                reason, or belongs to a stage whose steps are not written yet (listed)
    python3 step5_inventory.py selftest         `check` with an unlisted file planted must fail; every step id is unique and
                                                its `after` exists; no output is produced twice

Stages: 1 = M = 1, the tables, the sectors, the mutation set; 2 = M = 3; 3 = M = 5 (stages 2 and 3 are written before they
start, and posted).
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
step(1, "mutations_M", "{PY} mutations_M.py", est=62, out=["lemmas_M_runs/mutations_M.json"],
     doc="proof/A_lemmas_M.md section 10 (`mutations_M.py`); the stored run recorded 3741 s for its 21 entries")

# M = 1, first order (the point and the box that A_M2_chart_M1 centres on)
step(1, "m1_c1", "{PY} certify_M.py m1", est=None, out=["data/A_M_point_M1.json", "data/A_M_box_M1_1e-9.json"],
     doc="proof/A_M.md section 8 (writes data/A_M_point_M1.json and data/A_M_box_M1_1e-9.json); the document says about 40 min",
     note="the work copy is why this command can run as written: it writes into its own data/")
step(1, "m1_c1_mut", "{PY} certify_M.py m1 --mutate=m1ref", exp=None, after=["m1_c1"], doc="proof/A_M.md section 8: must print NOT REPRODUCED",
     est=1)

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
step(1, "kr_M1_1e-6_ref", f"{{PY}} certify_M2.py krawczyk --box={f6} --shrink --reference=thmA1 --mutate=ref", exp=None, after=[b6], est=1,
     doc=A2 + ": must not reproduce")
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
step(1, "cover_M1_check_drop", "{PY} lemma6b1_cover.py check --drop=5,3", exp=None, est=0.1, after=["cover_M1_rows"], doc=CV + ": must fail")
step(1, "cover_M1_control", "{PY} lemma6b1_cover.py control", exp=None, est=None, after=["cover_M1_ray"],
     out=["lemma6b1_runs/control.json"], doc=CV)

# --------------------------------------------------------------------------------------------------------------------
# what is not regenerated, with the reason (a file or a glob relative to solver/proof)
NOT_REGEN = {
    "data/A_M2_fd_M*.json": "finite differences of the C^1 numerics: an input made by certify_M2_fd.py, outside the 10 scripts; the "
                            "runs read the same bytes on every machine",
    "data/A_M_pilot_M5.json": "a pilot (timing and a stopped run), not a certificate",
    "data/A_M_refine_M*_[abcd].json": "the centres p^ (a numerical choice: any centre is allowed, the test is what is rigorous): inputs, "
                                      "kept so that the quoted zero stays the same; the refine runs are comparison-only steps under "
                                      "another tag (stages 2 and 3)",
    "lemmas_M_runs/lemma6a_pilot_*.json": "NOT rigorous pilots (double-precision B1)",
    "lemmas_M_runs/estimate_M3.json": "planning (lemma6b1_estimate_M.py prints and stores estimates; exempt in the scan)",
    "lemmas_M_runs/zero_M*.json": "hier.py's double-precision zeros: inputs",
    "lemma6b1_runs_M3/*.json": "the hull method of 6b1, kept for the record (it fails on row 11)",
}
# the stored files whose steps belong to a stage that is not written yet
PENDING = {
    2: ["data/A_M_box_M3_*.json", "data/A_M_6a_M3_*.json", "data/A_M2_box_M3_*.json", "data/A_M2_chart_M3.json",
        "lemmas_M_runs/lemma6a_M3_cert.json", "lemmas_M_runs/lemma6b1_check_M3_cert.json", "lemma6b1_runs_M3_cert/*.json"],
    3: ["data/A_M_box_M5_*.json", "data/A_M2_box_M5_*.json", "data/A_M2_chart_M5.json", "data/A_M2_6a_M5_*.json"],
}


def stored():
    out = []
    for pat in ("data/*.json", "lemmas_M_runs/*.json", "lemma6b1_runs*/*.json"):
        out += [os.path.relpath(f, HERE).replace(os.sep, "/") for f in glob.glob(os.path.join(HERE, pat))]
    return sorted(f for f in out if "detla_vectors" not in f)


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
    c("every output is a path relative to solver/proof under data/, lemmas_M_runs/, lemma6b1_runs*/ or logs/",
      all(o.split("/")[0] in ("data", "lemmas_M_runs", "logs") or o.startswith("lemma6b1_runs") for o in outs))
    c("stage 1 covers every stored file of its families: the M = 1 boxes, charts, point, the tables, the sectors, the M = 1 rows",
      all(f in outs for f in ("data/A_M2_box_M1_1e-6.json", "data/A_M2_chart_M1.json", "data/A_M_point_M1.json", "data/A_M_box_M1_1e-9.json",
                              "lemmas_M_runs/fixed_point_M_table_M5.json", "lemmas_M_runs/lemmaS_scan_M3.json", "lemma6b1_runs/row_11.json")))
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
