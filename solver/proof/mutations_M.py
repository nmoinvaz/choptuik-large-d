#!/usr/bin/env python3
"""Mutation tests and controls for the M-harmonic lemmas (proof/A_lemmas_M.md section 8). Each entry runs one script
with one input broken on purpose (or a control) and compares the outcome with the verdict written down here before the
runs. Exit status 0 only if every verdict matches. Results: lemmas_M_runs/mutations_M.json.

    python3 mutations_M.py               the cheap ones (seconds to a few minutes each)
    python3 mutations_M.py --all         also those that need the saved runs (the 6b1 covering of M = 3 and the 6a
                                         pilot's saved backward enclosure)
    python3 mutations_M.py --only=name1,name2
    python3 mutations_M.py --raw=DIR    also lemma 6a(5)'s run and mutations on #381's exact B at p^, and lemma 6b1(5)'s
                                         check and its row-0 drop on the stored covering (DIR: a clone of
                                         choptuik-large-d-raw with I103-macm3/, I381-mac/ and I38-macm3/)
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

# (name, command, expected outcome, what is broken); "caught" means the script's exit status reports the check failing
# (each script exits 0 when its mutation is caught, see its docstring), "fails" that a control's lemma fails (exit 2/3),
# "passes" that a control passes (exit 0)
CHEAP = [
    ("fp_series_M3", ["fixed_point_M.py", "--M=3", "--mutate=series"], "caught",
     "step (i): one coefficient of the harmonic-3 D series off by a relative 1e-6"),
    ("fp_series_M5", ["fixed_point_M.py", "--M=5", "--mutate=series", "--r0=0.0622", "--arg=5pi/16", "--diag"], "caught",
     "step (i), M = 5 on inner_np's ray: one coefficient of the harmonic-5 D series off by 1e-6"),
    ("fp_cdrop_M3", ["fixed_point_M.py", "--M=3", "--mutate=cdrop"], "caught",
     "step (i): the series built without the c harmonics +-4 (an inconsistent harmonic set)"),
    ("fp_diagpath_M3", ["fixed_point_M.py", "--M=3", "--mutate=diagpath"], "caught",
     "guard, not a mutation: the diag splitting with a non-ray kernel bound (invalid there) must be refused"),
    ("fp_control_r0", ["fixed_point_M.py", "--M=3", "--r0=0.3", "--diag"], "fails",
     "control: start radius 0.3, the contraction must fail"),
    ("fp_m1", ["fixed_point_M.py", "--check-m1"], "passes",
     "control: M = 1 reproduces fixed_point.py (constants, start values, start data)"),
    ("usys_label", ["lemma6_usys_M.py", "--mutate=label"], "caught",
     "system: s_mu = i abs(mu) w in the u-form (the label sign lost); the comparisons with the xi-form and with "
     "fixed_point's encoding must fire"),
    ("usys_clean", ["lemma6_usys_M.py"], "passes", "control: the system self-tests at M = 3, 5"),
    ("S_series_M3", ["lemma6_sector_M.py", "--M=3", "--rp=0.1", "--k=20", "--mutate=series"], "caught",
     "lemma S: one coefficient of the harmonic-3 series off by 1e-6"),
    ("S_series_M3_box", ["lemma6_sector_M.py", "--M=3", "--rp=0.1", "--k=20", "--box=1e-6", "--mutate=series"],
     "caught", "lemma S over the certificate's box 1e-6: the same mutation, caught by the centre's identity checks"),
    ("S_series_M5_box", ["lemma6_sector_M.py", "--M=5", "--rp=0.08", "--k=20", "--box=1e-6", "--mutate=series"],
     "caught", "lemma S at M = 5 over the certificate's box 1e-6: the harmonic-5 series off by 1e-6"),
    ("S_control_rp", ["lemma6_sector_M.py", "--M=3", "--rp=0.13", "--k=10"], "fails",
     "control: lemma S at R+ = 0.13^2, beyond the contraction (0.83 at 0.1, label terms grow like R+)"),
    ("disc_m1", ["lemma6b1_disc_M.py"], "passes", "control: lemma D at M = 1 reproduces lemma6b1_disc.certify"),
    ("jump_reload", ["lemma6_jump_M.py", "--reload-selftest"], "passes",
     "control: planted balls saved by --save-B reload bit for bit, and the two older B formats load as enclosures"),
    ("jump_reload_radbit", ["lemma6_jump_M.py", "--reload-selftest", "--mutate=radbit"], "caught",
     "6a B round trip: one stored radius loses its lowest bit, so the reloaded ball no longer contains the original"),
    ("jump_reload_midulp", ["lemma6_jump_M.py", "--reload-selftest", "--mutate=midulp"], "caught",
     "6a B round trip: one stored midpoint moved by its lowest bit"),
    ("jump_reload_plain", ["lemma6_jump_M.py", "--reload-selftest", "--mutate=plain"], "caught",
     "6a B round trip through the bare constructor, which rounds 30-bit radii up: contained, not identical"),
    ("jump_reload_decimal", ["lemma6_jump_M.py", "--reload-selftest", "--mutate=decimal"], "caught",
     "6a B round trip: one radius of an exact file written as 25 digits, which load_B must refuse"),
    ("jump_reload_pilot", ["lemma6_jump_M.py", "--reload-check=lemmas_M_runs/lemma6a_pilot_M3_B.json"], "passes",
     "control: the stored pilot B (25-digit radii) loads, and its exact copy gives back every loaded ball"),
    ("jump_reload_pilot_plain", ["lemma6_jump_M.py", "--reload-check=lemmas_M_runs/lemma6a_pilot_M3_B.json",
                                 "--mutate=plain"], "caught",
     "the same through the bare constructor: the copy's radii come back larger"),
    ("jump_inv_planted", ["lemma6_jump_M.py", "--inv-selftest"], "passes",
     "control: the preconditioned enclosure of G_slow^-1 contains the exact inverse of a planted 13 x 13 matrix (a point, "
     "and a ball with four of its vertices) and overlaps acb_mat.inv's in every entry"),
    ("jump_inv_dropE", ["lemma6_jump_M.py", "--inv-selftest", "--mutate=dropE"], "caught",
     "6a G_slow^-1: the Neumann term dropped (the inverse taken as R): the planted inverses fall outside"),
    ("jump_inv_perturbR", ["lemma6_jump_M.py", "--inv-selftest", "--mutate=perturbR"], "caught",
     "6a G_slow^-1: one entry of R moved by 2^-20 of R's largest after ||I - R G|| is formed: the planted inverses fall "
     "outside"),
    ("jump_inv_noeps", ["lemma6_jump_M.py", "--inv-selftest", "--mutate=noeps"], "caught",
     "6a G_slow^-1: the tail's eps dropped (X_0 = I): with R cut to 24 bits the planted inverse falls outside"),
]
CERT = ["--M=3", "--h=1.1e-9", "--tag=_cert",
        "--x=2.7264758856311463335934955261561100705557331671411,1.0156030948577872100059533565790022881883333496973,"
        "0.14441947847010155933389143095194965903793037966287,0.011087425888116783540971263261694760868044985018780"]
SAVED = [
    ("cover_check_M3", ["lemma6b1_cover_M.py", "check"] + CERT, "passes",
     "control: the 6b1 gluing and covering check C1-C8 on the M = 3 runs (C^1 mode, certificate's box): PASS"),
    ("cover_drop_M3", ["lemma6b1_cover_M.py", "check", "--drop=5,6"] + CERT, "fails",
     "6b1 gluing check with tile (5, 6) left out: must print FAIL"),
    ("cover_droprow_M3", ["lemma6b1_cover_M.py", "check", "--mutate=droprow:0"] + CERT, "fails",
     "6b1 check with every tile of row 0 left out: C8 must fail, the bands reach b_1 = 249.76 < 260"),
    ("cover_sign_M3", ["lemma6b1_cover_M.py", "mutate", "--j=11"] + CERT, "caught",
     "6b1: every disc of the innermost row with the fast term of the wrong sign: none may be certified"),
    ("c1_truth_M3", ["lemma6b1_cover_M.py", "c1check"] + CERT, "passes",
     "control (double precision): y+ at x^ and x^ +- h e_i lies in the saved C^1 sets at rows 1, 6, 9, 11"),
    ("c1_nov_M3", ["lemma6b1_cover_M.py", "c1check", "--mutate=nov"] + CERT, "caught",
     "C^1 sets with the derivative columns dropped: the off-centre points must fall outside"),
    ("jump_partial_M3", ["lemma6_jump_M.py", "--M=3", "--pilot=1e-10", "--mutate=partial",
                         "--load-B=lemmas_M_runs/lemma6a_pilot_M3_B.json"], "caught",
     "6a: only J_D,1 = 0 assumed (J_D,3 dropped): G_slow is not square, 6a must not be established"),
    ("jump_swap_M3", ["lemma6_jump_M.py", "--M=3", "--pilot=1e-10", "--mutate=swap"], "caught",
     "6a: y- = conj(y+) without the reflection mu -> -mu: must fail"),
    ("jump_coords_M3", ["lemma6_jump_M.py", "--M=3", "--pilot=1e-10", "--mutate=coords",
                        "--load-B=lemmas_M_runs/lemma6a_pilot_M3_B.json"], "report",
     "6a: (1 - i mu w) in the change of variables at xi_a; at M = 1 not caught (second order); reported only"),
]


def raw_jobs(raw):
    """lemma 6b1(5)'s check and its row-0 drop on the stored covering (raw I38-macm3), and lemma 6a(5) at the
    certificate's p^ on #381's exact B (raw I381-mac, made from #103's sub-box 1e-18, raw I103-macm3), with --load-B;
    verdicts written before the runs of #413 (#39's review gives rho_6a 0.0790, coords 1.715 and Bscale 3.392 on I103's
    B with a preconditioned inverse)"""
    box = os.path.join(raw, "I103-macm3", "A_M2_6a_M5_sub1e-18.json")
    B = os.path.join(raw, "I381-mac", "B_M5_sub1e-18_phat.json")
    with open(box) as fh:
        p = ",".join(json.load(fh)["p"])
    base = ["lemma6_jump_M.py", "--M=5", f"--box={box}", f"--x={p}", "--rp=0.08", "--k=20", f"--load-B={B}"]
    # lemma 6b1(5)'s stored covering (raw I38-macm3), at the centre its ray.json records
    runs5 = os.path.join(raw, "I38-macm3", "lemma6b1_runs_M5_cert")
    with open(os.path.join(runs5, "ray.json")) as fh:
        x5 = ",".join(json.load(fh)["x"])
    cover = ["lemma6b1_cover_M.py", "check", "--M=5", "--h=1e-18", f"--x={x5}", f"--runsdir={runs5}"]
    return [
        ("cover_check_M5", cover, "passes", "control: the 6b1(5) check C1-C8 on the stored runs, A1 up to g0 = 402"),
        ("cover_droprow_M5", cover + ["--mutate=droprow:0"], "fails",
         "6b1(5) check with every tile of row 0 left out: C8 must fail, the bands reach b_1 = 392.76 < g0 = 402"),
        ("jump_M5", base, "passes", "control: lemma 6a(5) on #381's B at p^, rho_6a < 1"),
        ("jump_M5_partial", base + ["--mutate=partial"], "caught",
         "6a(5): only J_D,1 = 0 assumed: G_slow is 13 x 17, not square"),
        ("jump_M5_coords", base + ["--mutate=coords"], "fails", "6a(5): (1 - i mu w) at xi_a: rho_6a must reach 1"),
        ("jump_M5_Bscale", base + ["--mutate=Bscale"], "caught", "6a(5): the S rows of B times 5: rho_6a must reach 1"),
    ]


def run(name, cmd, expect, what):
    t0 = time.time()
    p = subprocess.run([PY, "-u"] + cmd, cwd=HERE, capture_output=True, text=True)
    tail = (p.stdout + p.stderr).strip().splitlines()[-3:]
    code = p.returncode
    outcome = {0: "caught" if expect == "caught" else "passes"}.get(code, "fails")
    if expect == "caught":
        ok = code == 0
    elif expect == "fails":
        ok = code != 0
    elif expect == "passes":
        ok = code == 0
    else:
        ok = True
    r = dict(name=name, cmd=" ".join(cmd), expected=expect, exit=code, matches=ok, what=what, tail=tail,
             sec=round(time.time() - t0, 1))
    print(f"{name:16s} expected {expect:7s} exit {code}: {'OK' if ok else 'MISMATCH'}   ({r['sec']} s)  "
          f"{tail[-1] if tail else ''}", flush=True)
    return r


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    raw = raw_jobs(opts["raw"]) if "raw" in opts else []
    todo = CHEAP + (SAVED if "all" in opts else []) + raw
    if "only" in opts:
        names = opts["only"].split(",")
        todo = [t for t in CHEAP + SAVED + raw if t[0] in names]
    path = os.path.join(HERE, "lemmas_M_runs", "mutations_M.json")
    old = {}
    if os.path.exists(path):
        old = {r["name"]: r for r in json.load(open(path))}
    res = []
    for t in todo:
        r = run(*t)
        res.append(r)
        old[r["name"]] = r
        with open(path, "w") as fh:
            json.dump(list(old.values()), fh, indent=1)
    allok = all(r["matches"] for r in res)
    print(f"ALL VERDICTS AS EXPECTED: {allok}")
    return 0 if allok else 3


if __name__ == "__main__":
    sys.exit(main())
