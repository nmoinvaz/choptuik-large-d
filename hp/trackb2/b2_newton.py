"""B2's real problem (no manufactured source) solved by plain Newton from a stored full solve resampled to M 8
(stored_start.py), #1154 step 0 (hp/trackb2/PLAN_STORED.md).

    python3 b2_newton.py --start=START.json --xi1=0.10 [--polish=0.2] [--bits=282] [--maxeval=30] [--cap=14400]
        --out=FILE.json [--pilot] [--predictor=taylor] [--levels=1] [--M=8] [--eta=0.15]
    python3 b2_newton.py --judge=DIR [--nested]   the verdict over DIR/b2n_*.json; exit 0 when the controls fire
                                                  (--nested: amendment 5 (b) of PLAN_XI.md, no radius control)

Plain Newton is t2_levels.py's one-level solve (every row and unknown in one level, full steps first, then halved
while |G| does not fall), with the problem's source removed (Problem.S = None). --levels=4 solves instead with
t2_levels.py's nested levels (harmonic 1 with the gauge rows and Delta outermost, then harmonics 3, 5, 7). Each record holds max|G|, Delta,
|Delta/Delta_ladder - 1| and the distance to the start. --polish runs a second plain Newton at that radius from the
first one's final X (10 evaluations, 2 h of CPU). --pilot: one evaluation, its path flags and the gauge rows.
Every path step starts its Newton from the Taylor series at its first point (path_tp.py, PLAN_STORED.md amendment 1);
--predictor=lagrange restores path.run's start. --M: the problem's lanes (8 by default; the start must have as many,
stored_start.py --M); with nested levels there is one level per odd harmonic up to M - 1. --eta: the path's step (the
ray's ratio and the arc's angle in radians).
"""
import glob
import json
import sys
import time

import mpmath as mp

import path_tp as TP
import t2_core as C
import t2_levels as L
import t2_xi as TX


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


class Real(TX.Capped):
    """plain Newton on B2's real rows; records against the ladder's Delta and the start"""

    def __init__(self, pb, cap, X0, Dlad, **kw):
        super().__init__(pb, cap, **kw)
        self.X0, self.Dlad = X0, Dlad

    def record(self, y, G):
        self.last_y = y.copy()
        X, M = self.E * y, self.M
        Pn = max(abs(self.X0[i]) for i in range(M))
        return dict(res=float(max(abs(v) for v in G)), Delta=mp.nstr(X[2 * M], 45),
                    dDelta_ladder=float(X[2 * M] / self.Dlad - 1),
                    dP_start=float(max(abs(X[i] - self.X0[i]) for i in range(M)) / Pn),
                    dc0_start=float(max(abs(X[M + i] - self.X0[M + i]) for i in range(M))),
                    nev=self.nev, cpu=round(self.cpu, 1))


def solve(D, xi1, X0, Xref, Dlad, maxeval, cap, bits, name, nlev=1, M=8, eta=0.15):
    pb = C.Problem(D, M=M, bits=bits, xi1=xi1, eta=eta)
    if len(X0) != pb.Nu:
        raise SystemExit("the start has %d unknowns; M %d needs %d" % (len(X0), M, pb.Nu))
    pb.S = None  # the real problem: no manufactured source
    lv = Real(pb, cap, Xref, Dlad, nlev=nlev, maxeval=maxeval, verbose=2)
    y = lv.Ei * mp.matrix(X0)
    hist, why, t0 = [], "", time.time()
    print("%s: D %d, xi1 %s, %s, cap %d evaluations and %.0f s CPU" % (
        name, D, xi1, "plain Newton" if nlev == 1 else "nested, %d levels" % len(lv.levels), maxeval, cap))
    sys.stdout.flush()
    try:
        G0, JG0, st0 = lv.ev(y)
        hist.append(lv.record(y, G0))
        print("%s start: max|G| %.3e, unconverged %s; gauge rows max %.2e; |Delta/Delta_ladder - 1| %.2e" % (
            name, hist[0]["res"], st0.get("unconverged"), float(max(abs(G0[i]) for i in range(pb.M, 2 * pb.M))),
            hist[0]["dDelta_ladder"]))
        sys.stdout.flush()
        lv.solve(0, y, hist)
        why = ("converged (max|G| at most the tolerance)" if hist[-1]["res"] <= float(lv.tol) else
               "stopped short: no damped step (lam down to 1/32) lowered |G|, or 40 iterations")
    except L.Stop as e:
        why = str(e)
    Xf = lv.E * lv.last_y
    f = hist[-1]
    out = dict(stage=name, D=D, xi1=xi1, levels=len(lv.levels), floors={str(k): float(v) for k, v in lv.floor.items()},
               stop=why, nev=lv.nev, cpu_s=round(lv.cpu, 1),
               time_s=round(time.time() - t0, 1),
               start=hist[0], final=f, hist=hist, X_final=[mp.nstr(Xf[k], lv.dig, strip_zeros=False) for k in
                                                               range(pb.Nu)], unconverged=st0.get("unconverged"))
    out["ratio"] = f["res"] / hist[0]["res"] if hist[0]["res"] > 0 else float("nan")
    print("%s: stop (%s); %d evaluations, %.0f s CPU; max|G| %.3e -> %.3e (ratio %.1e); Delta_8 %s, "
          "|Delta_8/Delta_ladder - 1| %.3e" % (name, why, lv.nev, lv.cpu, hist[0]["res"], f["res"], out["ratio"],
                                                 f["Delta"][:30], f["dDelta_ladder"]))
    sys.stdout.flush()
    return out, [Xf[k] for k in range(pb.Nu)]


def run(o):
    bits = int(o.get("bits", "282"))
    mp.mp.dps = int(bits * 0.30103) + 12
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    X0 = [mp.mpf(v) for v in st["X0"]]
    Dlad = mp.mpf(st["Delta_ladder"])
    maxeval = 1 if "pilot" in o else int(o.get("maxeval", "30"))
    pred = o.get("predictor", "taylor")
    TP.use(pred == "taylor")
    A, Xa = solve(D, o["xi1"], X0, X0, Dlad, maxeval, float(o.get("cap", "14400")), bits, "A",
                  int(o.get("levels", "1")), M=int(o.get("M", "8")), eta=float(o.get("eta", "0.15")))
    A.update(start_file=o["start"], Delta_ladder=st["Delta_ladder"], tail_p=st["tail_p"], tail_c=st["tail_c"])
    res = dict(A=A, predictor=pred)
    json.dump(res, open(o["out"], "w"), indent=1)  # A's record survives a failure in B
    if "polish" in o and "pilot" not in o:
        try:
            R, _ = solve(D, o["polish"], X0, X0, Dlad, 1, 7200.0, bits, "Bref")
            B, _ = solve(D, o["polish"], Xa, X0, Dlad, 10, 7200.0, bits, "B")
        except Exception as e:  # a path or a solve that fails at the polish radius: recorded, not fatal
            res["B_failed"] = "%s: %s" % (type(e).__name__, e)
            print("B failed: %s" % res["B_failed"])
            json.dump(res, open(o["out"], "w"), indent=1)
            return
        B["ref_res"] = R["start"]["res"]  # max|G| at the polish radius at the stored start
        B["ratio_ref"] = B["final"]["res"] / R["start"]["res"]
        B["dDelta_AB"] = float(mp.mpf(B["final"]["Delta"]) / mp.mpf(A["final"]["Delta"]) - 1)
        print("B: max|G| %.3e against %.3e at the stored start (ratio %.1e); Delta_8 at xi1 %s against xi1 %s: %.3e "
              "relative" % (B["final"]["res"], R["start"]["res"], B["ratio_ref"], o["polish"], o["xi1"],
                            B["dDelta_AB"]))
        res["B"] = B
    json.dump(res, open(o["out"], "w"), indent=1)


def judge(d, need_c=True):
    """the terms of PLAN_STORED.md; need_c=False for PLAN_XI.md amendment 5 (b), which has no radius control"""
    runs = {f.split("/")[-1][4:-5]: json.load(open(f)) for f in sorted(glob.glob(d + "/b2n_*.json"))}
    lad, ok, conv_all = {}, True, True
    for k, r in runs.items():
        if not k.startswith("C"):
            lad[r["A"]["D"]] = mp.mpf(r["A"]["Delta_ladder"])
    for k, r in sorted(runs.items()):
        if k.startswith("C"):
            continue
        A = r["A"]
        conv = A["ratio"] <= 1e-20
        conv_all &= conv
        dd = abs(A["final"]["dDelta_ladder"])
        print("D %d, A at xi1 %s (%d level(s)): %d evaluations, %.2f h CPU, max|G| %.2e, ratio %.1e (%s); "
              "Delta_8/Delta_ladder - 1 = %+.3e (%s; predicted band 1e-6..2e-4: %s)" % (
                  A["D"], A["xi1"], A.get("levels", 1), A["nev"], A["cpu_s"] / 3600, A["final"]["res"], A["ratio"],
                  "converges" if conv else "DOES NOT", A["final"]["dDelta_ladder"],
                  "agrees" if dd <= 2e-4 else "DISAGREES", "inside" if 1e-6 <= dd <= 2e-4 else "outside"))
        if A.get("floors"):
            print("    level floors (max|G| of each inner level's rows): %s; stop: %s" % (
                ", ".join("%s %.2e" % kv for kv in sorted(A["floors"].items())), A["stop"]))
        if "B" in r:
            B = r["B"]
            cb = B["ratio_ref"] <= 1e-20
            mv = abs(B["dDelta_AB"])
            print("D %d, B at xi1 %s: %d evaluations, %.2f h CPU, max|G| %.1e of the stored start's (%s); "
                  "Delta_8 moved %.1e relative from xi1 %s (%s)" % (
                      B["D"], B["xi1"], B["nev"], B["cpu_s"] / 3600, B["ratio_ref"], "converges" if cb else "DOES NOT",
                      mv, A["xi1"], "does not move" if mv <= 1e-10 else "moves" if mv >= 1e-3 else "inconclusive"))
    Ds = sorted(lad)
    if len(Ds) >= 2:
        r0 = [r for k, r in runs.items() if not k.startswith("C") and r["A"]["D"] == Ds[0]][0]
        mixed = abs(mp.mpf(r0["A"]["final"]["Delta"]) / lad[Ds[1]] - 1)
        fires = mixed > 2e-4
        print("control, Delta_8 at D %d against D %d's ladder Delta: %.2e (%s; must fire)" % (
            Ds[0], Ds[1], float(mixed), "fires" if fires else "DOES NOT FIRE"))
        ok &= fires
    else:
        ok = False
    cs = [r for k, r in runs.items() if k.startswith("C")]
    for r in cs:
        A = r["A"]
        fails = A["ratio"] > 1e-20
        print("control, plain Newton at xi1 %s from the stored start, D %d: %d evaluations, ratio %.1e "
              "(%s; must fail)" % (
            A["xi1"], A["D"], A["nev"], A["ratio"], "fails" if fails else "CONVERGES"))
        ok &= fails
    ok &= bool(cs) or not need_c
    if need_c:
        print("nested levels at xi1 0.10 from a stored state: %s" % ("not needed (plain Newton converges at every D)"
                                                                     if conv_all else "NEEDED"))
    else:
        print("solve at xi1 0.10 from the stored starts: %s" % ("converges at every D" if conv_all else
                                                                "DOES NOT converge at every D"))
    print("controls: %s" % ("as registered" if ok else "A CONTROL MISBEHAVES"))
    return ok


def main():
    o = opts(sys.argv[1:])
    if "judge" in o:
        sys.exit(0 if judge(o["judge"], need_c="nested" not in o) else 1)
    run(o)


if __name__ == "__main__":
    main()
