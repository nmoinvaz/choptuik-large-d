#!/usr/bin/env python3
"""review_mode_ball_faults.py: planted faults in copies of mode_cut_ball.py, run on its planted system (#361, P13; proof/A_all_modes_ball_review.md section 5).

    review_mode_ball_faults.py run [--beta=3.0] [--out=solver/inner_conv/data/review_mode_ball_faults.csv (the table of the review)] [--only=NAME,..] [--work=DIR]

A copy of mode_cut_ball.py is written to DIR (default a temporary folder) with one text substitution, and `planted --L=24 --J=12 --K=64 --m=24 --beta=B --expect=close` of that copy is run
(about 50 s each; the program's own planted system, whose count is compared with float64 DOP853).  The unmutated copy must exit 0; a fault is *caught* when its copy exits non-zero.
--mutate=badbase of this script runs the unmutated copy with the program's own --mutate=nosuper (which exits 1), so the script must exit 1.
The substitutions (each must match exactly once or the runner stops):
  signb     the true system's entry k_J <- h_(J+1) gets the opposite sign (the program's bound uses |b|)
  lastcell  the last cell of s (the one at pi) is left out of the assembly sums
  crossT11  after the Schur form one multiplier of T11 is moved inside the circle
  crossSort the Schur ordering puts only the eigenvalues above 40 r first, so the multipliers outside the circle sit in T22
  nodelta   every factor 1/(1 - delta) of the verified Schur form and of the Hermitian bound is dropped
  omega     the steps' head is built with omega (1 + 1e-6), the profile and the truth keep omega
Exit 0 when the unmutated run exits 0 (the table says which faults were caught)."""
import csv
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
SUBS = {
    "signb": [("Mf = mc.exact_monodromy(mc.A_of(C, D, om), n)", "C2 = C.copy(); C2[:, L + J, J + 1] *= -1; Mf = mc.exact_monodromy(mc.A_of(C2, D, om), n)")],
    "lastcell": [("    for k in range(K - 1, -1, -1):\n        c = (cb[k] @ Wm) * SAFE", "    for k in range(K - 2, -1, -1):\n        c = (cb[k] @ Wm) * SAFE")],
    "crossT11": [("s.T11, s.T12, s.T22 = T11, T12, T22;", "T11 = T11 * acb_mat(sd, sd, [acb(0.9) if i // sd == i % sd == sd - 1 else acb(1) for i in range(sd * sd)]) if sd else T11; s.T11, s.T12, s.T22 = T11, T12, T22;")],
    "crossSort": [("sort=lambda x: abs(x) > rf)", "sort=lambda x: abs(x) > 40 * rf)")],
    "nodelta": [("nQi = nQ / (1 - delta)", "nQi = nQ"), ("* (eB + delta * nT) / (1 - delta) * SAFE", "* (eB + delta * nT) * SAFE"), ("up = l / (1 - delta) if l > 0 else l / (1 + delta)", "up = l"),
                ("s.Rnorm * (s.delta / (1 - s.delta))", "s.Rnorm * s.delta")],
    "omega": [("Hh = Head.from_arrays(C, D, om, nus, J, L)", "Hh = Head.from_arrays(C, D, om * (1 + 1e-6), nus, J, L)")],
}


def mutated_copy(name, work):
    src = open(os.path.join(HERE, "mode_cut_ball.py")).read()
    for old, new in SUBS.get(name, []):
        if src.count(old) != 1: print(f"substitution of {name} matches {src.count(old)} times: {old[:60]!r}"); sys.exit(2)
        src = src.replace(old, new)
    path = os.path.join(work, f"mcb_{name}.py"); open(path, "w").write(src.replace("HERE = os.path.dirname(os.path.abspath(__file__))", f"HERE = {HERE!r}")); return path


def run_one(name, work, beta):
    path = mutated_copy(name, work); t0 = time.time(); d = os.path.join(work, f"d_{name}")
    r = subprocess.run([sys.executable, path, "planted", "--L=24", "--J=12", "--K=64", "--m=24", f"--beta={beta}", "--expect=close", f"--dir={d}", f"--label=fault_{name}"] + (["--mutate=nosuper"] if name == "none" and KW.get("mutate") == "badbase" else []), capture_output=True, text=True)
    lines = [x for x in (r.stdout + r.stderr).strip().splitlines() if x.strip()]; key = [x for x in lines if x.startswith(("PASS", "FAIL", "head outside", "true sup", "RuntimeError", "AssertionError"))] or lines[-1:]
    return r.returncode, " | ".join(k[:150] for k in key[-3:]), time.time() - t0


def main():
    if not sys.argv[1:] or sys.argv[1] != "run": print(__doc__); return 2
    work = KW.get("work") or tempfile.mkdtemp(prefix="mcb_faults_"); os.makedirs(work, exist_ok=True); beta = KW.get("beta", "3.0"); only = KW["only"].split(",") if "only" in KW else ["none"] + list(SUBS)
    if KW.get("mutate") == "badbase": only = ["none"]
    rows = []; base = None
    for name in only:
        rc, last, sec = run_one(name, work, beta); rows.append((name, rc, last, sec)); print(f"{name:10s} exit {rc}  ({sec:.0f} s)  {last}", flush=True)
        if name == "none": base = rc
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["fault", "beta", "exit", "caught", "decisive_line", "seconds"])
            for name, rc, last, sec in rows: w.writerow([name, beta, rc, int(name != "none" and rc != 0), last, f"{sec:.0f}"])
    return 0 if base == 0 else 1


if __name__ == "__main__": sys.exit(main())
