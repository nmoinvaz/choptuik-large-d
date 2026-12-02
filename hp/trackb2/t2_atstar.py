"""T2 amendment 3 (hp/trackb2/PLAN.md, #1148): B2's stop-rule quantities at the manufactured solution X*, without Newton.

At X* (t2_core.Problem; r_c = 0.7 n/998 unless --rc):
  - the rows F* (max|F*| is the path's own error at the planted root) and the Jacobian J* (t2_core.evaluate);
  - kappa and kappa_raw (t2_core.kappas), and the CPU and wall seconds of that one residual plus Jacobian;
  - d Im u(x0)/dDelta by odd harmonic (t2_core.gains), with the Delta column checked against the forward difference of
    a whole path at X* + h e_Delta (h = 1e-24 relative); control: the column times 1.01 must miss by more than 1e-3;
  - the quadratic term q(s) = F(X* + d(s)) - F* - J* d(s), at the start offsets d(s) of t2_mms.py (seed 1148) for
    s = 1e-20 and 2e-20; q(2s)/q(s) is 4 for a quadratic term; control: without J* d the ratio must leave [3.6, 4.4];
  - the curvature c = 2|q(s)|/|d(s)|^2 (2-norms), and the basin estimate sigma_min(J*)/c (the radius at which the
    quadratic term, through J*^-1, is as large as the offset), against BEYOND_LIGHT_CONE 7's e^(-pi k omega) at the top
    harmonic k = M - 1.

    python3 t2_atstar.py --D=1000 [--bits=282] [--xi1=0.2] [--rc=R] [--only=cost] [--mutate=inside_series] [--out=DIR]
    python3 t2_atstar.py --D=1000 --check=TANGENT.json     t2_core at (a)'s start against t2a_jaccheck.py's output
    python3 t2_atstar.py --planted [--mutate=curv] [--out=DIR]   the basin estimator on a synthetic map (no path)

--only=cost stops after the residual and Jacobian. --mutate=inside reads the rows at the real x0' = 0.9 through the path
(invalid at D 10^3: the arc's steps near z = 1 do not converge), --mutate=inside_series from leg 1's centre series
(PLAN.md amendment 4), with its tail at x0' against 2^-(P - 40). Either control fires when sigma_min/sigma_max < 1e-40
(t2x_verdict.py adds its gain and basin against D 10^3's).

The planted test builds F(d) = A d + Q(d, d) on 17 unknowns, with A's singular values those of J at (a)'s start at
D 10^3 and Q's rows of norm about 10^17 (--seeds, 7,8,9). Along each of 10 random
directions d0 it runs Newton from s d0, for s up a grid of quarter decades until the first start that fails; the last
converging s is the basin along d0, and the smallest over the directions is the ball's radius (Newton's basin along one
direction varies over 5 decades, the estimate by less than 2x). It passes when every direction's estimate is within 10x
of the ball's radius. --mutate=curv gives the map 10^4 x the Q the estimate sees; that control fires when every
estimate leaves [1/10, 10].
Writes DIR/atstar_D<D>[_xi1<v>][_rc<v>][_<mutate>].json (or DIR/atstar_planted[_curv].json).
"""
import json
import math
import random
import sys
import time

import mpmath as mp
from flint import arb

import t2_core as C
import t2_source as T


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def mpv(v):
    return mp.mpf(v.str(60, radius=False))


def norm2(v):
    return mp.sqrt(sum(x * x for x in v))


def planted(mut, seed, ndir=10):
    """the basin estimator on F(d) = A d + Q(d, d), whose root is d = 0 (module docstring)"""
    mp.mp.dps = 120
    Nu = 17
    rnd = random.Random(seed)
    # A = U diag(sv) V^T, sv those of J at (a)'s start, D 10^3 (raw I1148-mac/t2a/jaccheck/newtonstep_D1000_b282.out)
    sv = [1.38e17, 1.28e17, 7.63e9, 7.61e9, 5.28e2, 5.10e2, 2.0, 1.0, 1.0, 1.0, 0.987, 0.963, 0.936, 0.848, 0.845,
          6.46e-5, 1.81e-6]

    def orth():
        Q, _ = mp.qr(mp.matrix([[rnd.gauss(0, 1) for _ in range(Nu)] for _ in range(Nu)]))
        return Q
    U, V = orth(), orth()
    A = U * mp.diag([mp.mpf(v) for v in sv]) * V.T
    B0 = [mp.matrix([[rnd.gauss(0, 1) for _ in range(Nu)] for _ in range(Nu)]) for _ in range(Nu)]
    B0 = [(b + b.T) * mp.mpf(1e17) / (2 * Nu) for b in B0]  # rows as strong as A's top singular value
    Bm = [b * (1e4 if mut == "curv" else 1) for b in B0]  # the map's Q; curv: 10^4 x the one the estimate sees

    def F(d, B):
        return A * d + mp.matrix([(d.T * B[i] * d)[0] for i in range(Nu)])

    def Jac(d):
        return A + mp.matrix([list((2 * Bm[i] * d).T) for i in range(Nu)])
    dirs = []
    for j in range(ndir):
        d0 = mp.matrix([rnd.uniform(-1, 1) for _ in range(Nu)])
        d0 = d0 / mp.norm(d0)
        s1 = mp.mpf("1e-30")  # the estimator, as on the real rows
        q1 = F(s1 * d0, B0) - A * (s1 * d0)
        est = mp.mpf(sv[-1]) / (2 * mp.norm(q1) / (s1 * s1))
        # Newton from s d0, s up a grid of quarter decades until the first start that fails (|d| < 1e-60 in 40 steps)
        good = None
        for e4 in range(-180, 1):
            d = mp.mpf(10) ** (mp.mpf(e4) / 4) * d0
            ok = False
            for _ in range(40):
                d = d - mp.lu_solve(Jac(d), F(d, Bm))
                if mp.norm(d) < mp.mpf(10) ** -60:
                    ok = True
                    break
                if mp.norm(d) > 1:
                    break
            if not ok:
                break
            good = mp.mpf(10) ** (mp.mpf(e4) / 4)
        dirs.append(dict(estimate=float(est), empirical=float(good) if good else 0.0))
    ball = min(d_["empirical"] for d_ in dirs)
    for d_ in dirs:
        d_["ratio"] = d_["estimate"] / ball if ball else float("inf")
    rs = [d_["ratio"] for d_ in dirs]
    print("  seed %d%s: Newton's basin along %d directions %.3e to %.3e (ball %.3e); estimates %.3e to %.3e, "
          "ratio to the ball %.3g to %.3g" % (
              seed, " (map Q x 10^4)" if mut == "curv" else "", ndir, ball, max(d_["empirical"] for d_ in dirs), ball,
              min(d_["estimate"] for d_ in dirs), max(d_["estimate"] for d_ in dirs), min(rs), max(rs)))
    return dict(seed=seed, ball=ball, dirs=dirs, ratio_min=min(rs), ratio_max=max(rs),
                within=all(0.1 <= r <= 10 for r in rs), outside=all(not 0.1 <= r <= 10 for r in rs))


def planted_all(mut, seeds):
    cases = [planted(mut, sd) for sd in seeds]
    if mut == "curv":
        fired = all(c["outside"] for c in cases)
        print("planted, control curv: %s" % ("FIRES (as required)" if fired else "DOES NOT FIRE"))
        return dict(planted=True, mutate=mut, cases=cases, control_fires=fired, ok=fired)
    ok = all(c["within"] for c in cases)
    print("planted: %s" % ("PASS (every estimate within 10x of the ball's radius)" if ok else "FAIL"))
    return dict(planted=True, mutate=mut, cases=cases, ok=ok)


def main():
    o = opts(sys.argv[1:])
    mut = o.get("mutate", "")
    if "planted" in o:
        out = planted_all(mut, [int(v) for v in o.get("seeds", "7,8,9").split(",")])
        if "out" in o:
            json.dump(out, open("%s/atstar_planted%s.json" % (o["out"], "_" + mut if mut else ""), "w"), indent=1)
        sys.exit(0 if out["ok"] else 1)
    D, bits = int(o["D"]), int(o.get("bits", "282"))
    pb = C.Problem(D, bits=bits, xi1=o.get("xi1", "0.2"), rc=float(o["rc"]) if "rc" in o else None, mutate=mut)
    M, Nu = pb.M, pb.Nu
    mp.mp.dps = 60
    if "check" in o:
        ref = json.load(open(o["check"]))
        X = [v.mid() for v in pb.start("1e-20")]
        F, J, st = pb.evaluate(X)
        dF = max(abs(mpv(F[i]) - mp.mpf(ref["F"][i])) for i in range(M)) / max(abs(mp.mpf(v)) for v in ref["F"])
        dJ = max(abs(mpv(J[i][u]) - mp.mpf(ref["J"][i][u])) / max(abs(mp.mpf(ref["J"][r][u])) for r in range(M))
                 for i in range(M) for u in range(Nu))
        ok = dF <= 1e-30 and dJ <= 1e-30
        print("check against %s: rel. diff F %.2e, J %.2e -> %s" % (o["check"], float(dF), float(dJ),
                                                                   "same" if ok else "DIFFERENT"))
        sys.exit(0 if ok else 1)
    t0 = time.time()
    Xs = pb.star()
    F, J, st = pb.evaluate(Xs)
    Fs = [mpv(v) for v in F]
    kap, kraw, sratio = pb.kappas(J, Xs)
    gain = pb.gains(J)
    Jm = mp.matrix([[mpv(v) for v in row] for row in J])
    sv = mp.svd_r(Jm, compute_uv=False)
    smin = sv[Nu - 1]
    rec = dict(D=D, M=M, bits=bits, digits=round(bits * 0.30103, 1), rc=pb.rc, xi1=o.get("xi1", "0.2"), mutate=mut,
               Delta_star=T.CONSTS["Delta"], F_star=float(max(abs(v) for v in Fs)), kappa=kap, kappa_raw=kraw,
               sigma_ratio=sratio, sv=[float(v) for v in sv], cost_cpu_s=st["cost_cpu_s"], cost_s=st["cost_s"],
               work=dict((q, st[q]) for q in ("steps", "series", "newton")), halvings=st.get("halvings", 0),
               unconverged=st.get("unconverged"), leg1_tail=st.get("leg1_tail"), gain_Delta_harm=gain)
    print("D %d: max|F*| %.2e, kappa %.4g, kappa_raw %.4g, cost %.1f s CPU (%.1f s wall), gain_7 %.4e" % (
        D, rec["F_star"], kap, kraw, st["cost_cpu_s"], st["cost_s"], gain[str(M - 1)]))
    sys.stdout.flush()
    if o.get("only") != "cost":
        # the Delta column against a whole path's forward difference; control: the column off by 1%
        h = arb("1e-24") * abs(Xs[2 * M])
        Xh = list(Xs)
        Xh[2 * M] = (Xs[2 * M] + h).mid()
        Fh, _ = pb.rows(Xh)
        fd = [(mpv(a) - b) / mpv(h) for a, b in zip(Fh[:M], Fs[:M])]
        col = [Jm[i, 2 * M] for i in range(M)]
        big = max(abs(v) for v in fd)
        big = big if big > 0 else mp.mpf(1)  # rows that do not move (inside): absolute differences
        rel = max(abs(a - b) for a, b in zip(fd, col)) / big
        rel_mut = max(abs(a - b * mp.mpf("1.01")) for a, b in zip(fd, col)) / big
        rec.update(fd_Delta_rel=float(rel), fd_Delta_rel_control=float(rel_mut))
        print("  Delta column against forward differences: rel %.2e (control, column x 1.01: %.2e -> %s)" % (
            float(rel), float(rel_mut), "fires" if rel_mut > 1e-3 else "DOES NOT FIRE"))
        # the quadratic term along t2_mms.py's start offsets; control: without the linear term J d
        qs = {}
        for s in ("1e-20", "2e-20"):
            X = [v.mid() for v in pb.start(s)]
            d = mp.matrix([mpv(a) - mpv(b) for a, b in zip(X, Xs)])
            Fx, stx = pb.rows(X)
            r = mp.matrix([mpv(v) for v in Fx]) - mp.matrix(Fs)
            qs[s] = (norm2(r - Jm * d), norm2(d), norm2(r), stx.get("unconverged"))
        qr = qs["2e-20"][0] / qs["1e-20"][0]
        qr_mut = qs["2e-20"][2] / qs["1e-20"][2]
        curv = 2 * qs["1e-20"][0] / qs["1e-20"][1] ** 2
        basin = smin / curv if curv > 0 else mp.inf
        om = 2 * math.pi / float(pb.Dst.mid())
        pred = math.exp(-math.pi * (M - 1) * om)
        rec.update(q=float(qs["1e-20"][0]), d=float(qs["1e-20"][1]), quad_ratio=float(qr),
                   quad_ratio_control=float(qr_mut), curvature=float(curv), sigma_min=float(smin), basin=float(basin),
                   basin_pred=pred, basin_over_pred=float(basin) / pred, probe_unconverged=[qs[s][3] for s in qs])
        print("  quadratic term %.3e at |d| %.3e, q(2s)/q(s) %.3f (control, without J d: %.3f -> %s)" % (
            float(qs["1e-20"][0]), float(qs["1e-20"][1]), float(qr), float(qr_mut),
            "fires" if not 3.6 <= qr_mut <= 4.4 else "DOES NOT FIRE"))
        print("  curvature %.3e, sigma_min %.3e, basin %.3e; e^(-pi %d omega) %.3e, ratio %.3g" % (
            float(curv), float(smin), float(basin), M - 1, pred, float(basin) / pred))
    rec["time_s"] = round(time.time() - t0, 1)
    if mut in ("inside", "inside_series"):
        rec["control_fires"] = sratio < 1e-40
        print("%s: sigma_min/sigma_max %.3e -> %s" % (mut, sratio, "FIRES" if sratio < 1e-40 else "DOES NOT FIRE"))
    if mut == "inside_series":
        rec["x0_tail_ok"] = rec["leg1_tail"] <= 2.0 ** (-(bits - 40))  # the series' tail at x0' against its bar
        print("  centre series' tail at x0' %.2e against 2^-(P-40) = %.2e -> %s" % (
            rec["leg1_tail"], 2.0 ** (-(bits - 40)), "below" if rec["x0_tail_ok"] else "ABOVE (read not valid)"))
    if "out" in o:
        tag = "".join("_%s%s" % (q, o[q]) for q in ("xi1", "rc") if q in o) + ("_" + mut if mut else "")
        json.dump(rec, open("%s/atstar_D%d%s.json" % (o["out"], D, tag), "w"), indent=1)
    sys.exit(0 if (mut not in ("inside", "inside_series") or rec["control_fires"]) else 1)


if __name__ == "__main__":
    main()
