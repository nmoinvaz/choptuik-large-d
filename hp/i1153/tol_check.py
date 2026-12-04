#!/usr/bin/env python3
"""#1153: a converged state returns from pilot.py at once, with 0 steps and unchanged bits.

    python3 -I tol_check.py STATE.npz OUT_DIR [--threads 10] [--timeout 600] [--no_tol_check]

Runs pilot.py on STATE.npz (a converged tilted state, no --D) into the new folder OUT_DIR and checks, bars written before
the first run:
  - pilot.py exits 0 within --timeout seconds (the residual, the profile and the state's own plan take about 2 minutes at
    M 320; a Newton call on it runs a Jacobian, 1800 s and more);
  - the result has reason tol, 0 Newton steps and 0 Newton calls, and the log has no "Newton call N of at most M" line;
  - the saved state's hi and lo words and its D and M are the input's, bit for bit.
--no_tol_check runs the control, pilot.py's --no_tol_check (Newton is called first); the checks then fail, by the timeout
or by the Newton call, and this script exits 1. Exit 0 only when every check passes.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np  # noqa: E402

from hpkernel.driver import load  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out_dir")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--timeout", type=float, default=600)
    ap.add_argument("--no_tol_check", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out_dir) and os.listdir(a.out_dir):
        raise SystemExit(f"{a.out_dir} is not empty")
    cmd = [sys.executable, os.path.join(HERE, "pilot.py"), a.state, a.out_dir, "--threads", str(a.threads), "--allow_unraw"]
    if a.no_tol_check:
        cmd.append("--no_tol_check")
    t0 = time.time()
    try:
        rc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=a.timeout).returncode
    except subprocess.TimeoutExpired:
        rc = None
    wall = time.time() - t0
    files = os.listdir(a.out_dir) if os.path.isdir(a.out_dir) else []
    pick = lambda suf: next((os.path.join(a.out_dir, f) for f in files if f.endswith(suf) and "_ckpt" not in f), None)  # noqa: E731
    jf, lf, nf = pick(".json"), pick(".log"), pick(".npz")
    res = json.load(open(jf)) if jf else {}
    log = open(lf).read() if lf else ""
    calls = re.findall(r"^\S+ Newton call \d+ of at most", log, re.M)
    checks = [("exits 0 within the timeout", None if rc is None else rc, f"0 in {a.timeout:g} s ({wall:.0f} s)", rc == 0),
              ("reason", res.get("reason"), "tol", res.get("reason") == "tol"),
              ("Newton steps", res.get("steps_taken"), 0, res.get("steps_taken") == 0),
              ("Newton calls", res.get("newton_calls"), 0, res.get("newton_calls") == 0),
              ("log lines 'Newton call N of'", len(calls), 0, not calls)]
    same = False
    if nf:
        zh0, zl0, m0 = load(a.state)
        zh1, zl1, m1 = load(nf)
        same = (np.array_equal(np.asarray(zh0), np.asarray(zh1)) and np.array_equal(np.asarray(zl0), np.asarray(zl1))
                and float(m0["D"]) == float(m1["D"]) and int(m0["M"]) == int(m1["M"]))
    checks.append(("saved state's words, D and M are the input's", same, True, same))
    ok = all(c[3] for c in checks)
    for name, got, want, good in checks:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {got} (bar {want})")
    print("tol_check", "passed" if ok else "FAILED", f"(no_tol_check {a.no_tol_check})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
