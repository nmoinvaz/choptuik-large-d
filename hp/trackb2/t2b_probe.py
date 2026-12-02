"""Design data for T2's harmonic levels (b) (hp/trackb2/PLAN.md, #1148): at the manufactured solution X*, the
Jacobian J* in harmonic coordinates and the quadratic term of an offset in one group of unknowns at a time.

Unknowns: P's odd harmonics h = 1, 3, 5, 7 (a_h cos h theta + b_h sin h theta on the lanes), c0 (lanes) and Delta. Rows:
the selection rows' odd harmonics (the lanes' DFT, without de-mixing), the gauge rows and the phase row. For each group
G, an offset d = s u_G (u_G a unit vector of seed 1148 within G, in units of |X*| for P and c0) gives
q = F(X* + d) - F* - J* d; the script prints |q| on each row level, and the level's "own" basin sigma_min(J*_GG)/c_GG
with c_GG = 2|q on G's rows|/|d|^2 (for P_h: rows h; Delta: rows 1; c0: the gauge rows).

    python3 t2b_probe.py --D=1000 [--bits=282] [--xi1=0.2] [--s=1e-20] [--noretry] [--out=FILE.json]

Each group's q is measured at s and 2s; the basin is valid when q(2s)/q(s) is in [3.6, 4.4], and otherwise it is
measured once more at s = 1e-14 (not with --noretry). Control: q without J*d must leave [3.6, 4.4]. "resolvable": the
own rows' signal of a basin-sized offset, sigma_own basin |X_group|, is at least 1e10 max|F*| (hp/trackb2/PLAN_START.md,
gate 2).
"""
import json
import random
import sys

import mpmath as mp

import t2_core as C


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def mpv(v):
    return mp.mpf(v.str(60, radius=False))


def main():
    o = opts(sys.argv[1:])
    D, bits = int(o["D"]), int(o.get("bits", "282"))
    s = mp.mpf(o.get("s", "1e-20"))
    pb = C.Problem(D, bits=bits, xi1=o.get("xi1", "0.2"))
    M, Nu = pb.M, pb.Nu
    mp.mp.dps = 60
    H = list(range(1, M, 2))
    th = [mp.pi * i / M for i in range(M)]
    # T: lanes of P from harmonic coefficients (a_1, b_1, a_3, b_3, ...); its inverse is the lanes' DFT
    T = mp.matrix(M, M)
    for j, h in enumerate(H):
        for i in range(M):
            T[i, 2 * j], T[i, 2 * j + 1] = mp.cos(h * th[i]), mp.sin(h * th[i])
    Ti = mp.inverse(T)
    # unknown basis change: X = X* + E y, y = (harmonic coefficients of P, c0 lanes, Delta)
    E = mp.matrix(Nu, Nu)
    for i in range(M):
        for j in range(M):
            E[i, j] = T[i, j]
        E[M + i, M + i] = 1
    E[2 * M, 2 * M] = 1
    # row basis change: selection rows to harmonics by the same DFT
    Wr = mp.matrix(Nu, Nu)
    for i in range(M):
        for j in range(M):
            Wr[i, j] = Ti[i, j]
        Wr[M + i, M + i] = 1
    Wr[2 * M, 2 * M] = 1
    Xs = pb.star()
    F, J, st = pb.evaluate(Xs)
    Fs = mp.matrix([mpv(v) for v in F])
    Jm = mp.matrix([[mpv(v) for v in row] for row in J])
    Jh = Wr * Jm * E
    lev = {("P%d" % h): [2 * j, 2 * j + 1] for j, h in enumerate(H)}
    lev["c0"] = list(range(M, 2 * M))
    lev["Delta"] = [2 * M]
    rows = {("h%d" % h): [2 * j, 2 * j + 1] for j, h in enumerate(H)}
    rows["gauge"] = list(range(M, 2 * M))
    rows["phase"] = [2 * M]
    blocks = {}
    print("D %d: |J*| in harmonic coordinates, max over each block (rows by columns)" % D)
    print("%8s" % "" + "".join("%11s" % g for g in lev))
    for rn, ri in rows.items():
        line = []
        for g, ci in lev.items():
            v = max(abs(Jh[r, c]) for r in ri for c in ci)
            blocks["%s|%s" % (rn, g)] = float(v)
            line.append("%11.2e" % float(v))
        print("%8s" % rn + "".join(line))
    sys.stdout.flush()
    Pn = max(abs(mpv(v)) for v in Xs[:M])
    out = dict(D=D, bits=bits, xi1=o.get("xi1", "0.2"), s=float(s), blocks=blocks,
               F_star=float(max(abs(v) for v in Fs)), groups={},
               sv=[float(v) for v in mp.svd_r(Jm, compute_uv=False)])
    own = dict(P1="h1", P3="h3", P5="h5", P7="h7", c0="gauge", Delta="h1")
    Fmax = max(abs(v) for v in Fs)

    def measure(g, ci, sv_, scale):
        """q (harmonic rows) and q without J*d, for the offset sv_ scale u_G"""
        rnd = random.Random(1148)
        u = mp.matrix(Nu, 1)
        for c in ci:
            u[c] = rnd.uniform(-1, 1)
        u = u / mp.norm(u)
        dy = sv_ * scale * u
        dX = E * dy
        X = [(Xs[k] + C.arb(mp.nstr(dX[k], 70))).mid() if dX[k] != 0 else Xs[k] for k in range(Nu)]
        d = mp.matrix([mpv(X[k]) - mpv(Xs[k]) for k in range(Nu)])
        Fx, stx = pb.rows(X)
        r = mp.matrix([mpv(v) for v in Fx]) - Fs
        return Wr * (r - Jm * d), Wr * r, mp.norm(dy), stx.get("unconverged")

    for g, ci in lev.items():
        scale = Pn if g.startswith("P") else (mp.mpf(1) if g == "c0" else mpv(Xs[2 * M]))
        ri = rows[own[g]]
        sub = mp.matrix([[Jh[r, c] for c in ci] for r in ri]) if g != "Delta" else None
        if sub is not None:
            smin = mp.svd_r(sub, compute_uv=False)[min(len(ri), len(ci)) - 1]
        else:
            smin = max(abs(Jh[r, 2 * M]) for r in ri)
        nrm = lambda v: mp.sqrt(sum(v[r] ** 2 for r in ri))
        for s_ in ([s] if "noretry" in o else [s, mp.mpf("1e-14")]):
            q1, l1, dyn, unc1 = measure(g, ci, s_, scale)
            q2, l2, _, unc2 = measure(g, ci, 2 * s_, scale)
            ratio = nrm(q2) / nrm(q1) if nrm(q1) > 0 else mp.inf
            ratio_lin = nrm(l2) / nrm(l1) if nrm(l1) > 0 else mp.inf
            valid = 3.6 <= ratio <= 4.4
            if valid:
                break
        cg = 2 * nrm(q1) / dyn ** 2
        basin = smin / cg / scale if cg > 0 else mp.inf
        signal = smin * basin * scale
        qn = {rn: float(mp.sqrt(sum(q1[r] ** 2 for r in ri_))) for rn, ri_ in rows.items()}
        out["groups"][g] = dict(q=qn, sigma_own=float(smin), c_own=float(cg), basin_own_rel=float(basin),
                                s=float(s_), quad_ratio=float(ratio), quad_ratio_control=float(ratio_lin),
                                valid=bool(valid), signal=float(signal), resolvable=bool(signal >= 1e10 * Fmax),
                                unconverged=[unc1, unc2])
        print("offset in %-5s s %.0e: own rows %s: sigma %.2e, c %.2e, basin %.2e relative; q(2s)/q(s) %.3f (%s), "
              "control without J d %.3f (%s); signal %.2e against 1e10 max|F*| %.2e (%s)" % (
                  g, float(s_), own[g], float(smin), float(cg), float(basin), float(ratio),
                  "valid" if valid else "INVALID", float(ratio_lin),
                  "fires" if not 3.6 <= ratio_lin <= 4.4 else "DOES NOT FIRE", float(signal), float(1e10 * Fmax),
                  "resolvable" if signal >= 1e10 * Fmax else "NOT resolvable"))
        sys.stdout.flush()
    if "out" in o:
        json.dump(out, open(o["out"], "w"), indent=1)


if __name__ == "__main__":
    main()
