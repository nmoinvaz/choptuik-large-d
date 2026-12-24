#!/usr/bin/env python3
"""Does r1 depend on the integration path? (#1326) r1 at one tuned point of a record, computed on a path of choice: the
start ray from r0 at the angle phi (in units of pi/8; third_zero.py's is 0.0741 at 2.5 for M = 3), the arc at rho to the
real axis, the real leg to xi1. The solution is analytic in xi, so r1 at the same xi1 and the same start values must not
depend on rho, r0 or phi unless a singularity lies between two paths. The start series (optimal truncation at r0) is
the one approximation that depends on r0 and phi.

    python3 path_check.py r1 --rec=record.json [--r0=0.0741] [--phi=2.5] [--rho=0.12] [--xi1=0.12] [--M=3] [--prec=128]
                             [--num_tol=1e-22] [--num_n=20] [--num_rate=2] [--out=f.json] [--ccw=1]
        one evaluation at the record's p_tuned (the harmonics B3, C3 are re-tuned by one Newton step on the inner
        conditions, so that r1 = g_o + Dg_oH sH is the value on the tuned manifold, as in m7_wind.py tune). Prints one
        line: the path, r1, the step sH and the steps taken.
    python3 path_check.py compare A.json B.json [--bar=1e-10] [--mutate=shift]
        |r1_A - r1_B| / |r1_A| against --bar; exit 0 iff within it. --mutate=shift moves B's r1 by 1e-6 |r1|: exit 1.
    python3 path_check.py compare A.json B.json --differ=1e-3
        exit 0 iff the two differ by more than that (the control of a path on the wrong side of a singularity).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "proof")))
import m7_wind as W  # noqa: E402


def r1_run(o):
    MZ, CM, path = W.setup(o)
    from flint import arb, ctx
    CM.NUM_N = int(o.get("num_n", 20))
    CM.CL.NUM_RATE = float(o.get("num_rate", 2.0))
    M = MZ.M
    with open(o["rec"]) as fh:
        d = json.load(fh)
    pstr = list(d["p_tuned"])[:M + 1]
    pstr[0], pstr[1] = str(d["A"]), str(d["w"])
    r0 = o.get("r0", path[0])
    phi = float(o.get("phi", 2.5))
    rho, xi1 = str(o.get("rho", path[2])), str(o.get("xi1", path[3]))
    sgn = -1 if "ccw" in o else 1                 # --ccw=1: the start ray in the lower half plane, the arc counterclockwise

    def path_for(_M):
        ctx.prec = CM.PREC
        return (r0, arb(phi) * sgn * arb.pi() / 8, rho, xi1)
    CM.path_for = path_for
    t0 = time.time()
    e = MZ.evaluate(pstr, o.get("log"), False)
    g, Dg, sH = e["g"], e["Dg"], e["sH"]
    r1, _ = W.lin_parts(CM, g, Dg, sH, M)
    out = {"A": d["A"], "w": d["w"], "r0": str(r0), "phi": phi, "rho": rho, "xi1": xi1, "num_rate": CM.CL.NUM_RATE,
           "prec": CM.PREC, "num_tol": CM.NUM_TOL, "num_n": CM.NUM_N, "r1": [x.mid().str(25, radius=False) for x in r1],
           "H_step": MZ.amax(sH, 2), "steps": e["steps"], "sec": round(time.time() - t0, 1), "rec": o["rec"]}
    print(json.dumps(out), flush=True)
    if "out" in o:
        with open(o["out"], "w") as fh:
            json.dump(out, fh, indent=1)
    return 0


def compare(argv):
    o = W.opts_of(argv)
    f = [a for a in argv if not a.startswith("--")]
    import mpmath as mp
    mp.mp.dps = 40                                     # r1 is stored to 25 digits: not through a double
    z = []
    for name in f[:2]:
        with open(name) as fh:
            r = json.load(fh)["r1"]
        z.append(mp.mpc(mp.mpf(r[0]), mp.mpf(r[1])))
    if o.get("mutate") == "shift":
        z[1] += mp.mpf("1e-6") * abs(z[0])
    rel = float(abs(z[0] - z[1]) / abs(z[0]))
    if "differ" in o:
        ok = rel > float(o["differ"])
        print(f"|dr1|/|r1| {rel:.3e} must exceed {float(o['differ']):g}: {'PASS' if ok else 'FAIL'}")
    else:
        bar = float(o.get("bar", 1e-10))
        ok = rel <= bar
        print(f"|dr1|/|r1| {rel:.3e} at most {bar:g}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "r1":
        return r1_run(W.opts_of(sys.argv[2:]))
    if len(sys.argv) > 1 and sys.argv[1] == "compare":
        return compare(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
