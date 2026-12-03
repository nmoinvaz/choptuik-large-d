"""(2) of hp/trackb2/PLAN_XI.md (#1154): T2 planted at D 1000, M 8. A nested solve (t2_levels.py, 4 levels) at readout
radius xi1 0.10 from a start 4e-5 off, then a polish by plain Newton at xi1 0.2 from its final X, and the controls.

    python3 t2_xi.py --run=A --out=DIR [--bits=282]     stage A (18 h CPU cap), stage B and control C2 (10 evaluations
                                                        and 2 h CPU each); --pilot --maxeval=N: stage A alone, N
                                                        evaluations, written to t2xi_A_pilot.json
    python3 t2_xi.py --run=C1 --out=DIR                 control C1: the nested solve at xi1 0.2 from the same start,
                                                        40 evaluations
    python3 t2_xi.py --judge=DIR                        the verdict; exit 0 when C1 and C2 fail, as they must

Distances to X* are absolute, as T2's (i): |Delta - Delta*| and max_i |P_i - P*_i| (P* about 2.7).
"""
import json
import random
import sys
import time

import mpmath as mp

import t2_core as C
import t2_levels as L

D = 1000
CAP_A, CAP_B = 18 * 3600.0, 2 * 3600.0


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


class Capped(L.Levels):
    """t2_levels.Levels with a CPU cap and the last outer iterate kept"""

    def __init__(self, pb, cap_cpu, **kw):
        super().__init__(pb, **kw)
        self.cap_cpu, self.last_y = cap_cpu, None

    def ev(self, y):
        if self.cpu >= self.cap_cpu:
            raise L.Stop("CPU cap %.0f s" % self.cap_cpu)
        return super().ev(y)

    def record(self, y, G):
        self.last_y = y.copy()
        return super().record(y, G)


def stage(name, xi1, X0, nlev, maxeval, cap, bits):
    pb = C.Problem(D, bits=bits, xi1=xi1)
    lv = Capped(pb, cap, nlev=nlev, maxeval=maxeval, verbose=2)
    y = lv.Ei * mp.matrix(X0)
    hist, why = [], "converged or at the outer floor"
    t0 = time.time()
    print("%s: xi1 %s, %d level(s), cap %d evaluations and %.0f s CPU" % (name, xi1, nlev, maxeval, cap))
    sys.stdout.flush()
    try:
        hist.append(lv.record(y, lv.ev(y)[0]))  # the start, cached for the solve's first evaluation
        lv.solve(0, y, hist)
    except L.Stop as e:
        why = str(e)
    if lv.last_y is None:
        raise SystemExit("%s: stopped before its first evaluation (%s)" % (name, why))
    Xf = lv.E * lv.last_y
    last = hist[-1]
    out = dict(stage=name, xi1=xi1, levels=nlev, stop=why, nev=lv.nev, cpu_s=round(lv.cpu, 1),
               time_s=round(time.time() - t0, 1), floors={str(k): float(v) for k, v in lv.floor.items()},
               final=last, start=hist[0], min_dDelta=min(h["dDelta"] for h in hist),
               min_dP=min(h["dP"] for h in hist), hist=hist,
               X_final=[mp.nstr(Xf[k], lv.dig, strip_zeros=False) for k in range(pb.Nu)])
    print("%s: stop (%s); %d evaluations, %.0f s CPU; final |dDelta| %.2e, max|dP| %.2e, max|dc0| %.2e, max|G| %.2e" % (
        name, why, lv.nev, lv.cpu, last["dDelta"], last["dP"], last["dc0"], last["res"]))
    sys.stdout.flush()
    return out, [Xf[k] for k in range(pb.Nu)]


def run_A(o):
    bits, d = int(o.get("bits", "282")), o["out"]
    mp.mp.dps = int(bits * 0.30103) + 12
    pb = C.Problem(D, bits=bits, xi1="0.10")
    X0 = [mp.mpf(v.mid().str(mp.mp.dps, radius=False)) for v in pb.start("4e-5")]
    A, Xa = stage("A", "0.10", X0, 4, int(o.get("maxeval", "100000")), CAP_A, bits)
    A["pass"] = A["final"]["dDelta"] <= 1e-30 and A["final"]["dP"] <= 1e-30
    json.dump(A, open("%s/t2xi_A%s.json" % (d, "_pilot" if "pilot" in o else ""), "w"), indent=1)
    print("A: %s" % ("PASS" if A["pass"] else "FAIL"))
    if "pilot" in o:
        return
    B, _ = stage("B", "0.2", Xa, 1, 10, CAP_B, bits)
    B["pass"] = (B["final"]["dDelta"] <= 1e-45 and B["final"]["dP"] <= 1e-45 and
                 max(h["dDelta"] for h in B["hist"]) <= B["start"]["dDelta"])
    json.dump(B, open("%s/t2xi_B.json" % d, "w"), indent=1)
    print("B: %s" % ("PASS" if B["pass"] else "FAIL"))
    rnd = random.Random(1154)
    M = pb.M
    s = mp.mpf("1e-20")
    Xc = [x * (1 + mp.mpf(rnd.uniform(-1, 1)) * s) for x in Xa[:2 * M]] + [Xa[2 * M] + s]
    C2, _ = stage("C2", "0.2", Xc, 1, 10, CAP_B, bits)
    C2["fails"] = not (C2["final"]["dDelta"] <= 1e-45 and C2["final"]["dP"] <= 1e-45)
    json.dump(C2, open("%s/t2xi_C2.json" % d, "w"), indent=1)
    print("C2: %s (must fail)" % ("fails" if C2["fails"] else "DOES NOT FAIL"))


def run_C1(o):
    bits, d = int(o.get("bits", "282")), o["out"]
    mp.mp.dps = int(bits * 0.30103) + 12
    pb = C.Problem(D, bits=bits, xi1="0.2")
    X0 = [mp.mpf(v.mid().str(mp.mp.dps, radius=False)) for v in pb.start("4e-5")]
    C1, _ = stage("C1", "0.2", X0, 4, 40, CAP_A, bits)
    C1["fails"] = not (C1["min_dDelta"] <= 1e-30 and C1["min_dP"] <= 1e-30)
    json.dump(C1, open("%s/t2xi_C1.json" % d, "w"), indent=1)
    print("C1: %s (must fail)" % ("fails" if C1["fails"] else "DOES NOT FAIL"))


def judge(d):
    r = {k: json.load(open("%s/t2xi_%s.json" % (d, k))) for k in ("A", "B", "C2", "C1")}
    for k, v in r.items():
        print("%-2s xi1 %-4s %d level(s): %d evaluations, %.1f h CPU, stop (%s); final |dDelta| %.2e, max|dP| %.2e" % (
            k, v["xi1"], v["levels"], v["nev"], v["cpu_s"] / 3600, v["stop"], v["final"]["dDelta"],
            v["final"]["dP"]))
    ok = r["C1"]["fails"] and r["C2"]["fails"]
    print("(2): A %s, B %s; controls C1 %s, C2 %s" % ("PASS" if r["A"]["pass"] else "FAIL",
                                                       "PASS" if r["B"]["pass"] else "FAIL",
                                                       "fails" if r["C1"]["fails"] else "DOES NOT FAIL",
                                                       "fails" if r["C2"]["fails"] else "DOES NOT FAIL"))
    print("controls: %s" % ("as registered" if ok else "A CONTROL MISBEHAVES"))
    return 0 if ok else 1


def main():
    o = opts(sys.argv[1:])
    if "judge" in o:
        sys.exit(judge(o["judge"]))
    {"A": run_A, "C1": run_C1}[o["run"]](o)


if __name__ == "__main__":
    main()
