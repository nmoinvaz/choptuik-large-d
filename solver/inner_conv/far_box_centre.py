#!/usr/bin/env python3
"""far_box_centre.py: the centre files of the box's nodes (#89, proof/A_far_box.md 5.13)

    far_box_centre.py nodes [--N=41 --box=1/173,1/98]                  the N Chebyshev nodes e_k of the box, k = 0 at the top (the largest e), the doubles of far_box_plan.cheb_nodes_in and as the exact fraction of that double
    far_box_centre.py chain START.npz --out=DIR [--ks=0:41 --down=1 --M=73 --J=90 --rho=0.05 --box= --N=]  conv.py Newton at each node's e from the state before it (the first from START, the next from the secant of the two before, as far_box_plan.Piece.run does), DIR/c<k>.npz (--down=1 runs k from the top of the range down, from START at a nearby e)
    far_box_centre.py plan DIR --out=PLAN.json [--prefix=c|r] --J= --M= --M2= --Lm= --N1= --J0=   PLAN.json of far_box_job.py merge for the nodes whose DIR/<prefix><k>.npz exist (prefix r for the refined files) (id n<k>, the sha256 of each file)
    far_box_centre.py check [--mutate=nodes|order]                      planted checks of the node list and the plan; exit 1 when one fails

Each file is conv.py's layout (M, J, rho, e, x) with e the float64 of the node, the layout far_weighted_cert.Center reads. Run from solver/inner_conv."""
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")


def box():
    a, b = (Fraction(v) for v in KW.get("box", "1/173,1/98").split(",")); return a, b


def nodes(N, a, b):
    """far_box_plan.cheb_nodes_in's e, (ea + eb)/2 + (eb - ea)/2 s with s the zeros of T_N, ascending, from the doubles of the box's ends; returned from the top (k = 0, largest e)"""
    s = np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N))[::-1]
    if MUTATE == "order": s = s[::-1]
    ea, eb = float(a), float(b)
    return [float(v) for v in ((ea + eb) / 2 + (eb - ea) / 2 * s)[::-1]]


def exact(e):
    return Fraction(float(e))


def chain():
    import conv
    N, (a, b) = int(KW.get("N", 41)), box(); es = nodes(N, a, b); lo, hi = (int(v) for v in KW.get("ks", f"0:{N}").split(":"))
    M, J, rho = int(KW.get("M", 73)), int(KW.get("J", 90)), float(KW.get("rho", 0.05)); out = KW["out"]; os.makedirs(out, exist_ok=True)
    cur = conv.load(POS[1]); hist = []
    for k in (range(hi - 1, lo - 1, -1) if KW.get("down") == "1" else range(lo, hi)):
        t0 = time.time(); e = es[k]; t = conv.Conv(M, J, rho, e)
        if len(hist) >= 2: (ea_, xa), (eb_, xb) = hist[-2], hist[-1]; x = xb + (e - eb_) * (xb - xa) / (eb_ - ea_)
        elif hist: x = hist[-1][1]
        else: x = t.lift(*cur)
        x, r, st = t.newton(x); hist.append((e, x))
        conv.save(os.path.join(out, f"t{k}.npz"), t, x); os.replace(os.path.join(out, f"t{k}.npz"), os.path.join(out, f"c{k}.npz")); cur = (t, x)
        print(f"k {k} e {e!r} D {2 + 1 / e:.9f} M {M} J {J}: |R| {r:.1e} step {st:.1e} Delta {2 * np.pi / x[t.n]:.13f} {time.time() - t0:.0f} s", flush=True)
    return 0


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def plan(d, N, a, b, fixed, prefix="c"):
    es = nodes(N, a, b); ids, e, cs = [], {}, {}
    for k in range(N):
        p = os.path.join(d, f"{prefix}{k}.npz")
        if not os.path.exists(p): continue
        z = np.load(p); assert float(z["e"]) == es[k], f"{p}: e {float(z['e'])!r} is not node {k}'s {es[k]!r}"
        ids.append(f"n{k}"); e[f"n{k}"] = str(exact(es[k])); cs[f"n{k}"] = sha(p)
    return dict(nodes=ids, e=e, centers=cs, fixed=fixed, box=[str(a), str(b)])


def check():
    bad = []
    def ok(name, c, v=""):
        print(("ok   " if c else "FAIL ") + name, v, flush=True)
        if not c: bad.append(name)
    a, b = Fraction(1, 173), Fraction(1, 98); es = nodes(41, a, b)
    import far_box_plan as bp
    ok("the nodes are far_box_plan.cheb_nodes_in's, bit for bit", list(bp.cheb_nodes_in(float(a), float(b), 41)[0][::-1]) == es)
    ok("41 nodes strictly decreasing from the top", all(x > y for x, y in zip(es, es[1:])), (es[0], es[-1]))
    ok("every node inside the box", all(float(a) < e < float(b) for e in es))
    ok("the top node is within 2e-6 of 1/98", 0 < float(b) - es[0] < 2e-6, float(b) - es[0])
    ok("the exact fraction of a node is its double", float(exact(es[7])) == es[7])
    ok("the Chebyshev nodes' mean is the box centre to 1e-18", abs(sum(es) / 41 - float(a + b) / 2) < 1e-17)
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    if cmd == "check": sys.exit(check())
    if cmd == "nodes":
        N, (a, b) = int(KW.get("N", 41)), box()
        for k, e in enumerate(nodes(N, a, b)): print(k, repr(e), f"{2 + 1 / e:.9f}", exact(e))
        sys.exit(0)
    if cmd == "chain": sys.exit(chain())
    if cmd == "plan":
        N, (a, b) = int(KW.get("N", 41)), box()
        fixed = dict(rho="1/25", J=int(KW["J"]), M=int(KW["M"]), M2=int(KW["M2"]), Lm=int(KW["Lm"]), N1=int(KW["N1"]), J0=int(KW["J0"]))
        p = plan(POS[1], N, a, b, fixed, KW.get("prefix", "c")); json.dump(p, open(KW["out"], "w"), indent=1); print(len(p["nodes"]), "nodes in", KW["out"]); sys.exit(0)
    print(__doc__); sys.exit(2)
