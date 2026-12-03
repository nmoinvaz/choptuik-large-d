"""(1) of hp/trackb2/PLAN_XI.md (#1154): does B2's M 8 solution move with the readout radius xi1? At T2's X*, the
planted solution's first-order response to the source scaled by 1 + eta, v = dX/deta = -J^-1 dF/deta, at each radius.

    python3 xi_move.py --xi1=0.10 [--D=1000] [--bits=282] --out=FILE.json      one radius: rows at eta 0, d, 2d; J
    python3 xi_move.py --judge REF.json OTHER.json ...                          the verdict, REF the xi1 0.10 run

The judge exits 0 when the controls behave as registered (validity holds, the mixed-radii control fires), whatever the
verdict; 1 otherwise.
"""
import json
import sys
import time

import mpmath as mp

import t2_core as C

DELTA = "1e-30"
SRC = ("R1", "R3", "R4", "R5")


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--") and "=" in a)


def scaled(S0, f):
    s = C.arb(1) + C.arb(f)
    out = dict(S0)
    for k in SRC:
        out[k] = (lambda g: lambda xx, t, nn: g(xx, t, nn) * s)(S0[k])
    return out


def run(o):
    D, bits, xi = int(o.get("D", "1000")), int(o.get("bits", "282")), o["xi1"]
    pb = C.Problem(D, bits=bits, xi1=xi)
    Xs = pb.star()
    t0 = time.time()
    F0, st0 = pb.rows(Xs)
    _, J, st = pb.evaluate(Xs)
    S0 = pb.S
    Fs = {}
    for name, f in (("d", DELTA), ("2d", "2e-30")):
        pb.S = scaled(S0, f)
        Fs[name], stx = pb.rows(Xs)
        print("xi1 %s: rows at eta %s done (unconverged %s)" % (xi, f, stx.get("unconverged")))
        sys.stdout.flush()
    pb.S = S0
    s = lambda v: v.str(75, radius=False)
    out = dict(D=D, bits=bits, xi1=xi, delta=DELTA, M=pb.M, F0=[s(v) for v in F0], Fd=[s(v) for v in Fs["d"]],
               F2d=[s(v) for v in Fs["2d"]], J=[[s(v) for v in row] for row in J], cost_cpu_s=st["cost_cpu_s"],
               unconverged=[st0.get("unconverged"), st.get("unconverged")], time_s=round(time.time() - t0, 1))
    json.dump(out, open(o["out"], "w"))
    print("xi1 %s: done in %.0f s (Jacobian %.0f s CPU)" % (xi, out["time_s"], st["cost_cpu_s"]))


def harm(M):
    """lanes -> odd-harmonic coefficients (a_1, b_1, ..., a_7, b_7), the inverse of the lanes' synthesis"""
    H = list(range(1, M, 2))
    th = [mp.pi * i / M for i in range(M)]
    T = mp.matrix(M, M)
    for j, h in enumerate(H):
        for i in range(M):
            T[i, 2 * j], T[i, 2 * j + 1] = mp.cos(h * th[i]), mp.sin(h * th[i])
    return mp.inverse(T), H


def load(f):
    r = json.load(open(f))
    v = lambda L: mp.matrix([mp.mpf(x) for x in L])
    r["F0m"], r["Fdm"], r["F2dm"] = v(r["F0"]), v(r["Fd"]), v(r["F2d"])
    r["Jm"] = mp.matrix([[mp.mpf(x) for x in row] for row in r["J"]])
    d = mp.mpf(r["delta"])
    r["g"] = (r["Fdm"] - r["F0m"]) / d
    r["g2"] = (r["F2dm"] - r["F0m"]) / (2 * d)
    return r


def groups(v, M, Ti, H):
    P = Ti * mp.matrix([v[i] for i in range(M)])
    out = {("P%d" % h): mp.matrix([P[2 * j], P[2 * j + 1]]) for j, h in enumerate(H)}
    out["c0"] = mp.matrix([v[M + i] for i in range(M)])
    out["Delta"] = mp.matrix([v[2 * M]])
    return out


def judge(files):
    mp.mp.dps = 90
    runs = [load(f) for f in files]
    M = runs[0]["M"]
    Ti, H = harm(M)
    sel, gau = list(range(M)), list(range(M, 2 * M))
    nrm = lambda v, ix: mp.sqrt(sum(v[i] ** 2 for i in ix))
    ok = True
    for r in runs:
        F0 = r["F0m"]
        fmax = max(abs(x) for x in F0)
        lin = {}
        for name, ix in (("selection", sel), ("gauge", gau)):
            a, b = r["Fdm"] - F0, r["F2dm"] - F0
            ratio = nrm(b, ix) / nrm(a, ix)
            sig = nrm(a, ix)
            lin[name] = (float(ratio), float(sig), 1.9 <= ratio <= 2.1 and sig >= mp.mpf(10) ** 10 * fmax)
        r["valid"] = all(x[2] for x in lin.values())
        ok &= r["valid"]
        r["v"] = -mp.lu_solve(r["Jm"], r["g"])
        r["v2"] = -mp.lu_solve(r["Jm"], r["g2"])
        r["G"] = groups(r["v"], M, Ti, H)
        G2 = groups(r["v2"], M, Ti, H)
        noise = max(mp.norm(r["G"][k] - G2[k]) / mp.norm(r["G"][k]) for k in r["G"])
        print("xi1 %s: F(2d)-F(0) over F(d)-F(0): selection %.4f, gauge %.4f; signal %.2e, %.2e against max|F*| %.2e "
              "(%s); v from d against 2d: %.1e; Jacobian %.0f s CPU" % (
                  r["xi1"], lin["selection"][0], lin["gauge"][0], lin["selection"][1], lin["gauge"][1], float(fmax),
                  "valid" if r["valid"] else "INVALID", float(noise), r["cost_cpu_s"]))
        r["noise"] = float(noise)
        r["lin"] = lin
    ref = runs[0]
    print("v = dX/deta at xi1 %s, by group (P_h in harmonic coefficients, units of X):" % ref["xi1"])
    print("  " + "  ".join("%s %.3e" % (k, float(mp.norm(x))) for k, x in ref["G"].items()))
    worst, rows = 0.0, []
    for r in runs[1:]:
        d = {k: float(mp.norm(r["G"][k] - ref["G"][k]) / mp.norm(ref["G"][k])) for k in ref["G"]}
        worst = max(worst, max(d.values()))
        rows.append((r["xi1"], d))
        print("xi1 %s against %s: " % (r["xi1"], ref["xi1"]) + "  ".join("%s %.1e" % kv for kv in d.items()))
    verdict = "DOES NOT MOVE" if worst <= 1e-10 else "MOVES" if worst >= 1e-3 else "INCONCLUSIVE"
    print("verdict (1): %s (largest d_G %.1e; bars 1e-10 and 1e-3)" % (verdict, worst))
    far = [r for r in runs if r["xi1"] in ("0.2", "0.20")]
    mixed = None
    if far:
        vm = -mp.lu_solve(ref["Jm"], far[0]["g"])
        Gm = groups(vm, M, Ti, H)
        mixed = max(float(mp.norm(Gm[k] - ref["G"][k]) / mp.norm(ref["G"][k])) for k in ref["G"])
        fires = mixed >= 1e-3
        print("control, mixed radii (J at %s, g at %s): largest d_G %.1e (%s; must fire)" % (
            ref["xi1"], far[0]["xi1"], mixed, "fires" if fires else "DOES NOT FIRE"))
        ok &= fires
    else:
        print("control, mixed radii: no xi1 0.2 run given")
        ok = False
    print("controls: %s" % ("as registered" if ok else "A CONTROL MISBEHAVES"))
    return ok, verdict, worst, rows, mixed, runs


def main():
    if "--judge" in sys.argv:
        files = [a for a in sys.argv[1:] if not a.startswith("--")]
        ok = judge(files)[0]
        sys.exit(0 if ok else 1)
    run(opts(sys.argv[1:]))


if __name__ == "__main__":
    main()
