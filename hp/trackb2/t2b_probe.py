"""Design data for T2's harmonic levels (b) (hp/trackb2/PLAN.md, #1148): at the manufactured solution X*, the
Jacobian J* in harmonic coordinates and the quadratic term of an offset in one group of unknowns at a time.

Unknowns: P's odd harmonics h = 1, 3, 5, 7 (a_h cos h theta + b_h sin h theta on the lanes), c0 (lanes) and Delta. Rows:
the selection rows' odd harmonics (the lanes' DFT, without de-mixing), the gauge rows and the phase row. For each group
G, an offset d = s u_G (u_G a unit vector of seed 1148 within G, in units of |X*| for P and c0) gives
q = F(X* + d) - F* - J* d; the script prints |q| on each row level, and the level's "own" basin sigma_min(J*_GG)/c_GG
with c_GG = 2|q on G's rows|/|d|^2 (for P_h: rows h; Delta: rows 1; c0: the gauge rows).

    python3 t2b_probe.py --D=1000 [--bits=282] [--s=1e-20] [--out=FILE.json]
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
    pb = C.Problem(D, bits=bits)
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
    out = dict(D=D, bits=bits, s=float(s), blocks=blocks, F_star=float(max(abs(v) for v in Fs)), groups={},
               sv=[float(v) for v in mp.svd_r(Jm, compute_uv=False)])
    own = dict(P1="h1", P3="h3", P5="h5", P7="h7", c0="gauge", Delta="h1")
    for g, ci in lev.items():
        rnd = random.Random(1148)
        u = mp.matrix(Nu, 1)
        for c in ci:
            u[c] = rnd.uniform(-1, 1)
        u = u / mp.norm(u)
        scale = Pn if g.startswith("P") else (mp.mpf(1) if g == "c0" else mpv(Xs[2 * M]))
        dy = s * scale * u
        dX = E * dy
        X = [(Xs[k] + C.arb(str(dX[k]))).mid() if dX[k] != 0 else Xs[k] for k in range(Nu)]
        d = mp.matrix([mpv(X[k]) - mpv(Xs[k]) for k in range(Nu)])
        Fx, stx = pb.rows(X)
        q = Wr * (mp.matrix([mpv(v) for v in Fx]) - Fs - Jm * d)
        qn = {rn: float(mp.sqrt(sum(q[r] ** 2 for r in ri))) for rn, ri in rows.items()}
        ri = rows[own[g]]
        sub = mp.matrix([[Jh[r, c] for c in ci] for r in ri]) if g != "Delta" else None
        if sub is not None:
            smin = mp.svd_r(sub, compute_uv=False)[min(len(ri), len(ci)) - 1]
        else:
            smin = max(abs(Jh[r, 2 * M]) for r in ri)
        dyn = mp.norm(dy)
        cg = 2 * mp.sqrt(sum(q[r] ** 2 for r in ri)) / dyn ** 2
        basin = smin / cg / scale if cg > 0 else mp.inf
        out["groups"][g] = dict(q=qn, sigma_own=float(smin), c_own=float(cg), basin_own_rel=float(basin),
                                unconverged=stx.get("unconverged"))
        print("offset in %-5s |dy| %.2e: |q| " % (g, float(dyn)) + ", ".join("%s %.2e" % (k, v) for k, v in qn.items())
              + "; own rows %s: sigma %.2e, c %.2e, basin %.2e relative" % (own[g], float(smin), float(cg),
                                                                            float(basin)))
        sys.stdout.flush()
    if "out" in o:
        json.dump(out, open(o["out"], "w"), indent=1)


if __name__ == "__main__":
    main()
