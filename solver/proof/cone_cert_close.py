#!/usr/bin/env python3
"""The closing test 4 S^2 K2 eps <= 1 of proof/EXISTENCE_CONE.md section 4 with eps taken from the candidate, and the radius it gives.

eps = growth x max over groups of (the weighted l1 norm of the node residual R_i, sum |R_m| cosh(eta* m) over q and W, plus the
enclosed residual r_q + r_W of the group's two windows times w). S and K2 are INPUTS, not computed here: the float64 measurement of
notes/EXISTENCE_LOW_D.md (3.2e3, 7.5) and the constants of Hernanz's proof (7.84e5, 2.5e9). The growth factor of the tube lemma is an
input too (default 10), not enclosed. So the output is numerical evidence about the candidate's residual, not a certificate.

From solver/proof:
  python3 cone_cert_close.py --R=STATE.pkl.R --win=WINDIR [--eta=0.215 --growth=10 --sb=1.0 --out=CLOSE.json]   (--sb=1.05 at D = 3.46)
--S and --K2 replace the measured constants (D 3.46: 5.26e3 and 42.0). --R2=PART.R[,PART.R...] --win2=DIR[,DIR...] replace the groups of a `run --groups` pass (their residual and windows, at their own n and K) in R and the windows. Exit 1 when a test fails for the measured constants. --mutate=eps1e-6 replaces eps by 1e-6 (the test must fail, exit 1).
"""
import glob
import json
import math
import os
import pickle
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_cert_orbit import unpack  # noqa: E402
from cone_cert_window import arg, fail  # noqa: E402

CONSTANTS = {"measured": (3.2e3, 7.5), "hernanz": (7.84e5, 2.5e9)}


def main():
    eta = float(arg("eta", "0.215"))
    growth = float(arg("growth", "10"))
    with open(arg("R", ""), "rb") as f:
        R = pickle.load(f)
    wins = sorted(glob.glob(os.path.join(arg("win", ""), "win_*.pkl")))
    reps, T, n, K = {}, None, None, None
    for wf in wins:
        with open(wf, "rb") as f:
            w = pickle.load(f)
        reps[w["i"]] = w["rep"]
        T, n, K = float(w["T"]), w["n"], w["K"]
    G = len(R)
    part = arg("R2", None)
    if part:
        for pf in part.split(","):
            with open(pf, "rb") as f:
                for i, rr in pickle.load(f).items():
                    R[i] = rr
        for wd in arg("win2", "").split(","):
            for wf in sorted(glob.glob(os.path.join(wd, "win_*.pkl"))):
                with open(wf, "rb") as f:
                    w = pickle.load(f)
                reps[w["i"]] = w["rep"]
                print(f"window {w['i']} from {wd} (n {w['n']}, K {w['K']})")
    if len(wins) != 2 * G:
        fail("close", f"{len(wins)} windows for {G} groups")
    wl = T / 70
    nod = []
    for i, (rq, rW) in enumerate(R):
        c = np.cosh(eta * np.arange(len(rq)))
        a = np.array([abs(float(x)) for x in unpack(rq)])
        b = np.array([abs(float(x)) for x in unpack(rW)])
        nod.append(float((a * c).sum() + (b * c).sum()))
    win = [wl * sum(reps[2 * i + h]["r_q"] + reps[2 * i + h]["r_W"] for h in range(2)) for i in range(G)]
    tot = [a + b for a, b in zip(nod, win)]
    eps = growth * max(tot)
    if arg("mutate", None) == "eps1e-6":
        eps = 1e-6
    sa, sb = -0.25, float(arg("sb", "1.0"))
    h = (sb - sa) / 2
    d = h * (math.cosh(eta) - 1)
    out = dict(degree=n, K=K, eta_star=eta, growth=growth, node_residual_weighted_max=max(nod), window_residual_times_w_max=max(win),
               eps=eps, cauchy_distance_d=d, tests={})
    ok = True
    constants = dict(CONSTANTS, measured=(float(arg("S", "3.2e3")), float(arg("K2", "7.5"))))
    for name, (S, K2) in constants.items():
        q = 4 * S * S * K2 * eps
        r = 2 * S * eps
        out["tests"][name] = dict(S=S, K2=K2, test_4S2K2eps=q, passes=q <= 1, r=r, r_max=1 / (2 * S * K2),
                                  derivative_bounds=[math.factorial(j) * r / d ** j for j in range(4)])
        print(f"{name:9s} S {S:.3g} K2 {K2:.3g}: 4 S^2 K2 eps = {q:.3e} ({'passes' if q <= 1 else 'fails'}), r = 2 S eps = {r:.3e}, "
              f"r allowed up to {1 / (2 * S * K2):.3e}")
        if name == "measured" and q > 1:
            ok = False
    print(f"degree ({n}, {K}), eta* {eta}: node residual (weighted) {max(nod):.3e}, window residual x w {max(win):.3e}, "
          f"eps = {growth:g} x max = {eps:.3e}")
    print(f"Cauchy distance of [{sa}, {sb}] to the ellipse d = {d:.4e}; sup of j-th s-derivative of the correction <= j! r / d^j")
    for name in out["tests"]:
        print(f"  {name}: " + ", ".join(f"j={j}: {v:.2e}" for j, v in enumerate(out["tests"][name]["derivative_bounds"])))
    if arg("out", ""):
        with open(arg("out", ""), "w") as f:
            json.dump(out, f, indent=1)
    if not ok:
        fail("close", "the closing test 4 S^2 K2 eps <= 1 fails for the measured constants")


if __name__ == "__main__":
    main()
