"""PLAN_STORED.md amendment 1's check (#1154): B2's rows with path_tp's Taylor-series starts against path.run's own.

    python3 tp_check.py --start=START.json [--real=1] [--xi1=0.10] [--old=1] [--jac=0] [--ctl=1e-15] --out=F.json
    python3 tp_check.py --judge F.json ...       exit 0 when every case passes and every control fires

Per case: the rows with path.run (old, unless --old=0) and with path_tp.run (new) at the same X, and the rows with
path_tp at X with Delta (1 + ctl) (the control). --real=1 takes the stored start on the real problem (no source);
--real=0 T2's manufactured problem at its X*. The rows are written with 80 digits, with each run's path statistics and
CPU time. --jac=1 takes evaluate (rows and Jacobian, with the path's tangents) in place of rows, and the Jacobians
are compared too, relative to their largest entry.
"""
import json
import sys
import time

from flint import arb

import path as PA
import path_tp as TP
import t2_core as C

BAR = 1e-45
JBAR = 1e-20


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def rows(pb, X, new, jac):
    TP.use(new)
    t = time.process_time()
    if jac:
        F, J, st = pb.evaluate(X)
    else:
        F, st = pb.rows(X)
    keep = ("steps", "newton", "halvings", "unconverged", "floor", "leg1_tail", "series", "pred_order", "pred_order_min")
    out = dict(F=[v.str(80, radius=False) for v in F], cpu_s=round(time.process_time() - t, 1),
               stats={k: st[k] for k in keep if k in st})
    if jac:
        out["J"] = [[v.str(60, radius=False) for v in row] for row in J]
    return out


def run(o):
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    real = o.get("real", "1") == "1"
    pb = C.Problem(D, bits=282, xi1=o.get("xi1", "0.10"))
    if real:
        pb.S = None
        X = [arb(v) for v in st["X0"]]
    else:
        X = pb.star()
    ctl = o.get("ctl", "1e-15")
    Xc = list(X)
    Xc[2 * pb.M] = X[2 * pb.M] * (1 + arb(ctl))
    out = dict(D=D, real=real, xi1=o.get("xi1", "0.10"), ctl_size=ctl, start=o["start"] if real else "X*")
    for name, XX, new in (("new", X, True), ("ctl", Xc, True)) + ((("old", X, False),) if o.get("old", "1") == "1"
                                                                  else ()):
        out[name] = rows(pb, XX, new, o.get("jac", "0") == "1")
        print("D %d %s, %s: CPU %.0f s, %s" % (D, "real" if real else "X*", name, out[name]["cpu_s"],
                                               out[name]["stats"]))
        sys.stdout.flush()
        json.dump(out, open(o["out"], "w"), indent=1)


def dmax(a, b):
    return max(abs(float(arb(x) - arb(y))) for x, y in zip(a, b))


def jmax(a, b):
    """max |a - b| over the entries, relative to max |b|"""
    top = max(abs(float(arb(v))) for row in b for v in row)
    return max(abs(float(arb(x) - arb(y))) for ra, rb in zip(a, b) for x, y in zip(ra, rb)) / top


def judge(files):
    ok = True
    for f in files:
        r = json.load(open(f))
        M = len(r["new"]["F"]) // 2
        name = "D %d %s" % (r["D"], "real" if r["real"] else "X*")
        unc = r["new"]["stats"].get("unconverged")
        gauge = max(abs(float(arb(v))) for v in r["new"]["F"][M:2 * M])
        good = unc is None and gauge <= 1e-3
        print("%s, new: path %s, gauge rows max %.2e, Newton %d over %d steps, CPU %.0f s (%s)" % (
            name, "converges" if unc is None else "UNCONVERGED %.1e" % unc, gauge, r["new"]["stats"]["newton"],
            r["new"]["stats"]["steps"], r["new"]["cpu_s"], "passes" if good else "FAILS"))
        ok &= good
        c = dmax(r["new"]["F"], r["ctl"]["F"])
        fires = c > BAR
        print("%s, control (Delta (1 + %s)): rows move %.2e (%s; must exceed %.0e)" % (
            name, r.get("ctl_size", "1e-15"), c, "fires" if fires else "DOES NOT FIRE", BAR))
        ok &= fires
        if "J" in r["new"]:
            cj = jmax(r["ctl"]["J"], r["new"]["J"])
            print("%s, control on the Jacobian: it moves %.2e relative (%s; must exceed %.0e)" % (
                name, cj, "fires" if cj > JBAR else "DOES NOT FIRE", JBAR))
            ok &= cj > JBAR
        if "old" in r and "J" in r["new"]:
            dj = jmax(r["new"]["J"], r["old"]["J"])
            print("%s, Jacobian new against old: %.2e relative (%s; bar %.0e)" % (
                name, dj, "agree" if dj <= JBAR else "DISAGREE", JBAR))
            ok &= dj <= JBAR
        if "old" in r:
            d = dmax(r["new"]["F"], r["old"]["F"])
            agree = d <= BAR
            print("%s, new against old: rows differ by %.2e (%s; bar %.0e); old: Newton %d, CPU %.0f s, "
                  "unconverged %s" % (name, d, "agree" if agree else "DISAGREE", BAR, r["old"]["stats"]["newton"],
                                      r["old"]["cpu_s"], r["old"]["stats"].get("unconverged")))
            ok &= agree
    print("amendment 1's check: %s" % ("passes, controls fire" if ok else "FAILS"))
    return ok


def main():
    o = opts(sys.argv[1:])
    if "judge" in o:
        sys.exit(0 if judge([a for a in sys.argv[1:] if not a.startswith("--")]) else 1)
    run(o)


if __name__ == "__main__":
    main()
