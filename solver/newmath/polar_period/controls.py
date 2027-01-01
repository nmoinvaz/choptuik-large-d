#!/usr/bin/env python3
"""The controls of polar_period on solution 1 at D = 4 (M 96, S 32, map 0.1, 6 steps per piece).

    python3 controls.py --exe target/release/polar_period --flow s1_4_G3.txt --work DIR --set coefficient|kink [--mutate same]

coefficient: one coefficient of U_tau or of v_tau changed by 1e-4 must move the period and spoil the momentum equation.
--mutate same runs the two cases with the coefficient unchanged, and the check must then fail.

kink: the fields may be non-smooth on the light cone, either with one function (1 - q)^P in the basis (--enrich of
ops.py) or with a second polynomial past the cone that shares only the value there (--beyond). The control fails, as a
control should, if moved starts then give other periods. On solution 1 they do not, and the script exits 1.
"""
import argparse
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M, S, B = 96, 32, 0.1
TOL_SAME = 1e-7        # periods closer than this are the same solution; the grid error here is 1e-13
TOL_MOMENTUM = 1e-9


def sh(*cmd):
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout


def ops(work, name, *extra):
    path = os.path.join(work, name)
    sh(sys.executable, os.path.join(HERE, "ops.py"), "--M", str(M), "--stages", "5", "--map=%g" % B, *extra, path)
    return path


def solve(exe, work, opsfile, start, name, *extra):
    state = os.path.join(work, name + ".state")
    run = subprocess.run([exe, opsfile, start, state, "--steps", "6", "--threads", "1", "--tol", "1e-10",
                          "--maxit", "30", *extra], capture_output=True, text=True)
    last = run.stdout.strip().splitlines()[-1]
    got = re.match(r"converged period (\S+) .* momentum (\S+)", last)
    period, momentum = (float(got[1]), float(got[2])) if got else (float("nan"), float("nan"))
    print("%-22s period %.13f momentum %.1e" % (name, period, momentum), flush=True)
    return period, momentum, state


def beyond_state(state, opsfile, out):
    """a state on 0 <= y <= 1 moved to the nodes of a two-piece grid, continued past the cone with its low modes"""
    tok = open(state).read().split()
    half = tok[5:7]
    x = np.array(tok[7:], float).reshape(-1, 2).sum(1).reshape(S, 2, M + 1)
    o = open(opsfile).read().split()
    n = int(o[2])
    y = np.array(o[5:5 + 2 * n], float).reshape(-1, 2).sum(1)
    q = (1 + B) * y / (B + y)
    cheb = np.polynomial.chebyshev.chebvander
    old = cheb(-np.cos(np.pi * np.arange(M + 1) / M), M)
    inside, outside = cheb(2 * np.minimum(q, 1) - 1, M), cheb(2 * q - 1, 24)
    with open(out, "w") as f:
        f.write("polar 2\n%d %d %.17g\n%s %s\n" % (n - 1, S, B, *half))
        for k in range(S):
            for c in range(2):
                co = np.linalg.solve(old, x[k, c])
                f.write("".join("%.17g 0\n" % v for v in np.where(y <= 1, inside @ co, outside @ co[:25])))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--flow", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--set", required=True, choices=["coefficient", "kink"])
    ap.add_argument("--mutate", default="none", choices=["none", "same"])
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    plain = ops(a.work, "ops.txt")
    start = os.path.join(a.work, "start.txt")
    sh(sys.executable, os.path.join(HERE, "start.py"), a.flow, start, "--M", str(M), "--S", str(S), "--map=%g" % B)
    p0, m0, base = solve(a.exe, a.work, plain, start, "plain")
    failed = []
    if a.set == "coefficient":
        for name in ("ucoef", "vcoef"):
            p, m, _ = solve(a.exe, a.work, plain, base, name, *([] if a.mutate == "same" else ["--mutate", name]))
            if not (abs(p - p0) > TOL_SAME and m > TOL_MOMENTUM):
                failed.append(name)
    else:
        cases = [("enrich %s" % p, ops(a.work, "kink%s.txt" % p, "--enrich", p), base)
                 for p in ("1.5", "1.629", "1.70")]
        two = ops(a.work, "beyond.txt", "--beyond", "1.2,24")
        beyond_state(base, two, os.path.join(a.work, "beyond.start"))
        cases.append(("beyond 1.2,24", two, os.path.join(a.work, "beyond.start")))
        for name, opsfile, first in cases:
            ps = [solve(a.exe, a.work, opsfile, first, "%s %+g" % (name, s), "--move", str(s))[0]
                  for s in (0.001, -0.001, 0.02)]
            moved = max(abs(p - p0) for p in ps)
            print("%-22s largest distance from the smooth period %.1e" % (name, moved))
            if moved < TOL_SAME:
                failed.append(name)
    if failed:
        print("the control did not fire:", ", ".join(failed))
        sys.exit(1)
    print("the control fired in every case")


if __name__ == "__main__":
    main()
