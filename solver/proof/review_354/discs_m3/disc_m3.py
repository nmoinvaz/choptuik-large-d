#!/usr/bin/env python3
"""Lemma 6b1(3)'s disc certificates (lemma D, proof/A_certify.md 12.2, proof/A_lemmas_M.md 5.2), a second
implementation for M odd harmonics (issue #354 part 2b, notes/P2_remaining.md 10).

Written from the statements, not from lemma6b1_disc_M.py, lemma6b1_cover_M.py, lemma6b1_estimate_M.py,
lemma6b1_disc.py or lemma6b1_estimate.py (none opened before this review's numbers were committed). It extends the
M = 1 review's review_p2c/p2c_disc.py (P2_remaining.md 4), which was written independently of the certificate, to M
harmonics; that code is shared with the M = 1 review.

System (A_lemmas_M.md 1 in u = 1/z; A_certify.md 11.4): state Y = (P_mu, V_mu for odd mu = -M..M ascending,
kappa (C_nu - delta_nu0) for even nu = -M-1..M+1 ascending), kappa = 100, parameter w = omega (s_mu = i mu w), z = 1/u,
Q = V + (1 + s)P, W = V + [(C - 1)Q], E^ = [P P]/2, [.] the product projected on the result's harmonics:
    P_u = -z (V + [(C-1)Q]) / 2
    V_u = -(V + [(C-1)Q] + [(C-1)W]) / 2 - z (-(2 + s)Q - (1 + s)W + [[C E^] P]) / 2
    C_u = -z^2 [C E^] / 2

Lemma D (python-flint 0.9 acb balls at 192 bits):
  1. Taylor coefficients p_0..p_n at the centre ball c from the box Y0 and the w ball, by Picard iteration on series
     whose length grows by one each round (round i fixes coefficient i, which depends on coefficients < i only).
  2. The defect in cleared form, d~ = u^m (p' - F(u, p)), u = c + tau, m = 1 (P, V) or 2 (C): an exact polynomial in
     tau. Its coefficients below n must contain 0; then |d(tau)| <= |tau|^n D~/(|c| - r)^m, D~ = sum_{k>=n} |d~_k| r^(k-n).
  3. M0_j = sum_{1<=k<=n} |p_jk| r^k; the box B = Y0 + disc(M0 + b); the z-ball 1/c + disc(r/(|c|(|c| - r))); the
     Lipschitz matrix L_ij >= sup |dF_i/dY_j| over B x z-ball x w-ball by forward derivatives (series of length 2).
  4. Weights om_i = 1/v_i (v the right Perron vector of L), Lam = r/(n + 2) max_i sum_j om_i L_ij/om_j < 1,
     F0 = max_i om_i D_i/(n + 1), rho = 2 F0/(1 - Lam), b_j >= rho r^(n+1)/om_j (b raised and L recomputed until it
     holds). M_j = M0_j + b_j bounds |y_j - y0_j| on the disc.

Inputs. The 12 discs on the start ray (k = 0) take the stored row-start boxes of ray.json ('starts', 13 states, then
w and A) exactly. The arc discs (k >= 1) have no stored box. Their box is m_jk +- (INFL * box_rad_jk + 1e-15) on each
axis, with box_rad_jk the stored radius of the certificate's box (row_JJ.json) and m_jk this review's value of y+ at
the disc centre for the parameter centre p^: a non-rigorous Taylor integration at 192 bits from the stored centre
trajectory's set at s0 (ray.json sets['0']['c']) along the start ray to s_j, then along the arc |u| = rho_j.

    python3 disc_m3.py --checkeq [--mutate=coef]      own right-hand side against lemma6_usys_M.SysUM.rhs
    python3 disc_m3.py --checkm1 --out=DIR            M = 1 regression: discs (0, 0), (11, 0) of lemma6b1_runs
    python3 disc_m3.py --checkrecon --out=DIR         the reconstruction: ray against the stored centre sets, arcs
                                                      at two step sizes, the w ball against p^
    python3 disc_m3.py --discs=SPEC [--mutate=sign] [--radius=R] [--infl=I] [--tag=T] --out=DIR
        SPEC: ray (the 12 k = 0 discs), row11, all, or j:k,j:k,...; records to DIR/disc_m3_TAG.jsonl

--mutate=sign computes the defect with the fast term's sign flipped (V_u = +V/2 + ...) and the Taylor coefficients
with the true equation: every certificate must fail. --radius=R replaces the disc radius (the too-large-disc
control). --mutate=coef multiplies (2 + s) in -(2 + s)Q by 1.1: --checkeq must fail. Exit 0 only if every disc run
certifies and every check passes.
"""
import json
import math
import os
import random
import sys
import time

import flint
from flint import acb, arb, acb_series, acb_poly

flint.ctx.prec = 192
flint.ctx.cap = 512                 # series length cap (python-flint default 10)
HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.dirname(os.path.dirname(HERE))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
M = int(OPTS.get("M", "3"))
RUNS = OPTS.get("runs", os.path.join(PROOF, "lemma6b1_runs_M3_cert" if M == 3 else "lemma6b1_runs"))
INFL = float(OPTS.get("infl", "2"))   # arc boxes: INFL times the stored box radius, plus 1e-15 (protocol: 2)
EPS = 1e-15
ODD = tuple(range(-M, M + 1, 2))
EVEN = tuple(range(-M - 1, M + 2, 2))
NO, NE = len(ODD), len(EVEN)
ND = 2 * NO + NE
KAP = 100
IU = acb(0, 1)
HALF = acb(1) / 2
IKAP = acb(1) / KAP
P34 = 3 * arb.pi() / 4
ORD = 48                            # Taylor order of the reconstruction steps


def pr(X, Y, targets, zero):
    """[X Y] projected on targets"""
    out = {}
    for t in targets:
        s = zero
        for a in X:
            if t - a in Y:
                s = s + X[a] * Y[t - a]
        out[t] = s
    return out


def parts(Y, w, zero):
    P = {m: Y[i] for i, m in enumerate(ODD)}
    V = {m: Y[NO + i] for i, m in enumerate(ODD)}
    Cm1 = {k: Y[2 * NO + i] * IKAP for i, k in enumerate(EVEN)}
    C = dict(Cm1)
    C[0] = Cm1[0] + 1
    s = {m: IU * m * w for m in ODD}
    two = {m: (2 + s[m]) * (acb("1.1") if MUT == "coef" else 1) for m in ODD}
    Q = {m: V[m] + (1 + s[m]) * P[m] for m in ODD}
    CQ = pr(Cm1, Q, ODD, zero)
    W = {m: V[m] + CQ[m] for m in ODD}
    CW = pr(Cm1, W, ODD, zero)
    Eh = {k: v * HALF for k, v in pr(P, P, EVEN, zero).items()}
    CE = pr(C, Eh, EVEN, zero)
    CEP = pr(CE, P, ODD, zero)
    GP = {m: V[m] + CQ[m] for m in ODD}
    SV = {m: V[m] + CQ[m] + CW[m] for m in ODD}
    H = {m: -two[m] * Q[m] - (1 + s[m]) * W[m] + CEP[m] for m in ODD}
    return GP, SV, H, CE


def rhs(Y, z, w, zero):
    GP, SV, H, CE = parts(Y, w, zero)
    return ([-(z * GP[m]) * HALF for m in ODD] + [-(SV[m] + z * H[m]) * HALF for m in ODD]
            + [-(z * z * CE[k]) * (HALF * KAP) for k in EVEN])


def trunc(s, N):
    co = list(s.coeffs())[:N]
    return acb_series(co + [acb(0)] * (N - len(co)), prec=N)


def taylor(c, Y0, w, n):
    """p_0..p_n of the solution through (c, Y0): Picard rounds on series of growing length"""
    zf = acb_series([c, 1], prec=n + 1).inv()
    y = [acb_series([v], prec=1) for v in Y0]
    for i in range(1, n + 1):
        F = rhs(y, trunc(zf, i), w, acb_series([0], prec=i))
        y = [trunc(acb_series([Y0[q]], prec=i + 1) + F[q].integral(), i + 1) for q in range(ND)]
    out = []
    for q in range(ND):
        co = list(y[q].coeffs())
        out.append(co + [acb(0)] * (n + 1 - len(co)))
    return out


def defect(c, p, w, n):
    """d~ = u^m (p' - F(u, p)) as exact polynomials (m = 1 for P, V; 2 for C)"""
    P = [acb_poly(p[i][:n + 1]) for i in range(ND)]
    u = acb_poly([c, 1])
    GP, SV, H, CE = parts(P, w, acb_poly([0]))
    dP = [q.derivative() for q in P]
    d = [u * dP[i] + GP[m] * HALF for i, m in enumerate(ODD)]
    for i, m in enumerate(ODD):
        e = u * dP[NO + i] + u * SV[m] * HALF + H[m] * HALF
        if MUT == "sign":
            e = e - u * P[NO + i]                 # F_V + V: the fast term V_u = +V/2 + ...
        d.append(e)
    d += [u * u * dP[2 * NO + i] + CE[k] * (HALF * KAP) for i, k in enumerate(EVEN)]
    return d


def up_float(a):
    """a float >= the arb a's upper end"""
    v = float(a.upper().mid())
    return v * (1 + 1e-12) + 1e-300 if v >= 0 else v * (1 - 1e-12)


def inflate(x, e):
    """the box of x widened by e on each axis (contains x + disc(e))"""
    e = arb(e) if not isinstance(e, arb) else e
    return acb(arb(x.real.mid(), up_float(x.real.rad() + e)), arb(x.imag.mid(), up_float(x.imag.rad() + e)))


def lipschitz(B, zb, wb):
    L = [[arb(0)] * ND for _ in range(ND)]
    zero = acb_series([0], prec=2)
    for j in range(ND):
        Ys = [acb_series([B[i], 1 if i == j else 0], prec=2) for i in range(ND)]
        F = rhs(Ys, zb, wb, zero)
        for i in range(ND):
            co = list(F[i].coeffs())
            L[i][j] = abs(co[1]).upper() if len(co) > 1 else arb(0)
    return L


def perron(L):
    A = [[float(L[i][j].mid()) + float(L[i][j].rad()) for j in range(ND)] for i in range(ND)]
    v = [1.0] * ND
    for _ in range(400):
        nv = [sum(A[i][j] * v[j] for j in range(ND)) + 1e-300 for i in range(ND)]
        mx = max(nv)
        v = [max(a / mx, 1e-30) for a in nv]
    return v


def bmax(xs):
    """an upper bound of the largest of the balls xs: the largest upper end (exact points compare exactly)"""
    out = None
    for x in xs:
        u = x.upper()
        out = u if out is None or u > out else out
    return out


def maxrad(Y):
    return max(max(float(x.real.rad()), float(x.imag.rad())) for x in Y)


def lemma_d(c, Y0, wb, n, r):
    """lemma D on the disc |u - c| < r from (Y0, wb): dict(ok, why, Lam, F0, Mmax, ...)"""
    t0 = time.time()
    r = arb(r)
    absc = abs(c).lower()
    if not absc > r * 1.0001:
        return dict(ok=False, why="|c| <= r", sec=time.time() - t0)
    p = taylor(c, Y0, wb, n)
    d = defect(c, p, wb, n)
    D = []
    for i, de in enumerate(d):
        co = list(de.coeffs())
        bad = [k for k in range(min(n, len(co))) if not co[k].contains(acb(0))]
        if bad:
            return dict(ok=False, why=f"defect of component {i} does not vanish at order {bad[0]}",
                        sec=time.time() - t0)
        Dt = arb(0)
        for k in range(n, len(co)):
            Dt += abs(co[k]).upper() * r ** (k - n)
        m = 2 if i >= 2 * NO else 1
        D.append(Dt / (absc - r) ** m)
    M0 = []
    for i in range(ND):
        s = arb(0)
        for k in range(1, n + 1):
            s += abs(p[i][k]).upper() * r ** k
        M0.append(s)
    # z = 1/(c + tau), |tau| <= r: |z - 1/c| = |tau|/(|c||c + tau|) <= r/(|c|(|c| - r))
    zb = inflate(1 / c, (r / (absc * (absc - r))).upper())
    # root test on the top coefficients (diagnostic only): the radius the series suggests
    top = max(float(abs(p[i][n]).mid()) for i in range(ND))
    root = top ** (-1.0 / n) if top > 0 else float("inf")
    b = [arb(0)] * ND
    for it in range(12):
        B = [inflate(Y0[i], M0[i] + b[i]) for i in range(ND)]
        L = lipschitz(B, zb, wb)
        om = [1.0 / x for x in perron(L)]
        oma = [arb(x) for x in om]
        rows_ = [sum((oma[i] * L[i][j] / oma[j] for j in range(ND)), arb(0)) for i in range(ND)]
        Lam = (bmax(rows_) * r / (n + 2)).upper()
        if not Lam < 1:
            return dict(ok=False, why=f"Lambda {float(Lam.mid()):.4g} >= 1", Lam=float(Lam.mid()), it=it,
                        root=root, sec=time.time() - t0)
        F0 = bmax(oma[i] * D[i] for i in range(ND)) / (n + 1)
        rho = (2 * F0 / (1 - Lam)).upper()
        need = [(rho * r ** (n + 1) / oma[j]).upper() for j in range(ND)]
        if all(need[j] <= b[j] for j in range(ND)):
            Mj = [(M0[i] + b[i]).upper() for i in range(ND)]
            return dict(ok=True, why="", Lam=float(Lam.mid()), F0=float(F0.mid()),
                        Mmax=max(float(x.mid()) for x in Mj), M0max=max(float(x.mid()) for x in M0),
                        bmax=max(float(x.mid()) for x in b), it=it, root=root, sec=time.time() - t0)
        b = [max(b[j], 2 * need[j] + arb("1e-60"), key=lambda x: float(x.mid())) for j in range(ND)]
    return dict(ok=False, why="b did not close in 12 rounds", root=root, sec=time.time() - t0)


# ---------------------------------------------------------------------------------------------- inputs
def load(name):
    with open(os.path.join(RUNS, name)) as fh:
        return json.load(fh)


def rows():
    out = []
    for j in range(12):
        d = load(f"row_{j:02d}.json")
        out.append(dict(j=j, rho=repr(d["rho"]), r=d["r"], n=d["n"], h=d.get("h"), M=d.get("M"),
                        discs=[(x["k"], x["t"], x["box_rad"], x["ok"]) for x in d["discs"]]))
    return out


def ball(s):
    return acb(arb(s[0]), arb(s[1]))


def starts(ray):
    return {int(j): [ball(x) for x in v] for j, v in ray["starts"].items()}


def centre(rho, t):
    return arb(rho) * acb(0, -P34 * (1 - arb(t))).exp()


def mids(v):
    return [acb(x.mid()) for x in v]


def peval(p, h):
    out = []
    for i in range(ND):
        s = acb(0)
        for k in range(len(p[i]) - 1, -1, -1):
            s = s * h + p[i][k]
        out.append(acb(s.mid()))
    return out


def walk(pts, y, w, order=ORD):
    """y along the polygon pts (midpoint arithmetic, not rigorous): Taylor steps of the given order"""
    for u0, u1 in zip(pts[:-1], pts[1:]):
        y = peval(taylor(u0, y, w, order), u1 - u0)
    return y


def ray_points(rho0, rho1, hmax):
    n = max(1, int(math.ceil(abs(float(rho0) - float(rho1)) / hmax)))
    return [acb(centre(arb(rho0) + (arb(rho1) - arb(rho0)) * i / n, 0).mid()) for i in range(n + 1)]


def arc_points(rho, t0, t1, hmax):
    """from t0 to t1 on |u| = rho, chords <= hmax; the ends are the design's centres"""
    ang = float(P34.mid()) * (t1 - t0)
    n = max(1, int(math.ceil(ang * float(rho) / hmax)))
    return [acb(centre(rho, arb(t0) + (arb(t1) - arb(t0)) * i / n).mid()) for i in range(n + 1)]


def hmax_arc(r):
    return min(r / 4.0, 3.0)


def recon(R_, ray, hray=2.0, ordr=ORD, fac=1.0, want=None):
    """this review's y+(c_jk; p^): from the stored centre set at s0 along the ray, then along each arc"""
    c0 = [ball(x) for x in ray["sets"]["0"]["c"]]
    w = acb(c0[ND].mid())
    y = mids(c0[:ND])
    rayv = {0: y}
    vals = {}
    for j in range(1, 12):
        y = walk(ray_points(R_[j - 1]["rho"], R_[j]["rho"], hray * fac), y, w, ordr)
        rayv[j] = y
    for R in R_:
        j = R["j"]
        if want is not None and j not in want:
            continue
        y = rayv[j]
        vals[(j, 0)] = y
        for (k0, t0, _, _), (k1, t1, _, _) in zip(R["discs"][:-1], R["discs"][1:]):
            y = walk(arc_points(R["rho"], t0, t1, hmax_arc(R["r"]) * fac), y, w, ordr)
            vals[(j, k1)] = y
    return rayv, vals, w


def set_bound(S):
    """|Q q|_inf for the stored Lohner set (Q real 2N x 2N, q balls centred at 0)"""
    Q = [[float(arb(x).mid()) for x in row] for row in S["Q"]]
    qr = [float(arb(x).rad()) + abs(float(arb(x).mid())) for x in S["q"]]
    return max(sum(abs(Q[i][k]) * qr[k] for k in range(len(qr))) for i in range(len(Q)))


# ---------------------------------------------------------------------------------------------- checks
def checkeq():
    sys.path.insert(0, PROOF)
    import lemma6_usys_M as U
    S = U.SysUM(M)
    rnd = random.Random(354)
    worst = 0.0
    for _ in range(10):
        Y = [acb(rnd.uniform(-2, 2), rnd.uniform(-2, 2)) for _ in range(ND)]
        w = acb(rnd.uniform(1, 4), rnd.uniform(-0.1, 0.1))
        u = acb(rnd.uniform(-200, -20), rnd.uniform(-200, 20))
        z = 1 / u
        mine = rhs(Y, z, w, acb(0))
        ref = S.rhs(Y + [w, acb(2.5)], u, z, acb(0))[0][:ND]
        for a, b_ in zip(mine, ref):
            worst = max(worst, float(abs(a - b_).upper().mid()) / max(1e-300, float(abs(b_).mid())))
    ok = worst < 1e-40
    print(f"checkeq (M = {M}, mutate {MUT}): own right-hand side against lemma6_usys_M.SysUM.rhs at 10 random points: "
          f"worst relative difference {worst:.2e} (bar 1e-40): {'PASS' if ok else 'FAIL'}")
    return ok


def checkrecon(out):
    R_ = rows()
    ray = load("ray.json")
    st = starts(ray)
    ok = True
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)

    # the inputs: the w ball and p^
    x = ray["x"]
    winf = 2 * arb.pi() / arb("1.64389375")
    wX = winf * (arb(x[1]) + arb(0, arb(ray["h"]).upper()))     # w over p^_2 +- h, h the exact decimal
    c0 = [ball(v) for v in ray["sets"]["0"]["c"]]
    wdev = float(abs(c0[ND] - winf * arb(x[1])).upper().mid())
    wcont = all(st[j][ND].contains(acb(wX)) for j in range(12))
    log(f"inputs: w of the centre trajectory against w_inf p^_2 (w_inf = 2 pi/1.64389375): {wdev:.2e}; every row's w "
        f"ball contains w_inf (p^_2 +- {ray['h']}): {wcont}")
    ok &= wcont and wdev < 1e-40
    hs = {R["h"] for R in R_}
    nd = sum(len(R["discs"]) for R in R_)
    rr = all(abs(float(R["rho"]) - ray["rho"][R["j"]]) == 0 for R in R_)
    log(f"inputs: rows 12, discs {nd}, h {hs}, M {set(R['M'] for R in R_)}, row rho = ray rho: {rr}")
    ok &= nd == 183 and hs == {ray["h"]} and rr
    t0 = time.time()
    rayv, vals, w = recon(R_, ray)
    t1 = time.time()
    log(f"reconstruction (order {ORD}, ray chords <= 2, arc chords <= min(r/4, 3)): {t1 - t0:.0f} s")
    worst_ratio = 0.0
    for j in range(1, 12):
        S = ray["sets"][str(j)]
        cj = [ball(v) for v in S["c"]][:ND]
        bnd = set_bound(S)
        dev = max(max(abs(float((a - b_.mid()).real.mid())), abs(float((a - b_.mid()).imag.mid())))
                  for a, b_ in zip(rayv[j], cj))
        inbox = all(st[j][i].contains(rayv[j][i]) for i in range(ND))
        good = dev <= bnd + 1e-40 and inbox
        worst_ratio = max(worst_ratio, dev / (bnd + 1e-300))
        log(f"ray s_{j} (|u| {R_[j]['rho']}): own value against the stored centre set: deviation {dev:.2e}, set bound "
            f"|Q q| {bnd:.2e}: {'inside' if dev <= bnd + 1e-40 else 'OUTSIDE'}; inside the stored start box: {inbox}")
        ok &= good
    # the arcs at half the chord and order 40
    rayv2, vals2, _ = recon(R_, ray, ordr=40, fac=0.5)
    t2 = time.time()
    dmax = 0.0
    per_row = {}
    for key, v in vals.items():
        dd = max(float(abs(a - b_).mid()) for a, b_ in zip(v, vals2[key]))
        dmax = max(dmax, dd)
        per_row[key[0]] = max(per_row.get(key[0], 0.0), dd)
    good = dmax < 1e-30
    log(f"arcs at half the chord and order 40 ({t2 - t1:.0f} s): largest difference at a disc centre {dmax:.2e} "
        f"(bar 1e-30): {'PASS' if good else 'FAIL'}; per row " + ", ".join(f"{j}: {v:.1e}" for j, v in sorted(per_row.items())))
    ok &= good
    log(f"checkrecon: {'PASS' if ok else 'FAIL'}")
    rec = {f"{j}:{k}": [[a.real.mid().str(80, radius=False), a.imag.mid().str(80, radius=False)] for a in v]
           for (j, k), v in vals.items()}
    with open(os.path.join(out, "recon_m3.json"), "w") as fh:
        json.dump(dict(w=str(w.real.mid()), order=ORD, values=rec, arc_check=dmax), fh)
    with open(os.path.join(out, "checkrecon.log"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return ok


def select(spec, R_):
    allk = [(R["j"], k) for R in R_ for k, _, _, _ in R["discs"]]
    sets = {"ray": [(j, 0) for j in range(12)], "row11": [(11, k) for k, _, _, _ in R_[11]["discs"]], "all": allk}
    if spec in sets:
        return sets[spec]
    return [tuple(int(v) for v in x.split(":")) for x in spec.split(",")]


def run_discs(want, out, tag):
    R_ = rows()
    ray = load("ray.json")
    st = starts(ray)
    os.makedirs(out, exist_ok=True)
    outp = os.path.join(out, f"disc_m3_{tag}.jsonl")
    need_arcs = sorted({j for j, k in want if k > 0})
    vals = {}
    if need_arcs:
        rp = os.path.join(out, "recon_m3.json")
        if os.path.exists(rp):
            with open(rp) as fh:
                vals = {tuple(int(v) for v in key.split(":")): [acb(arb(a), arb(b)) for a, b in v]
                        for key, v in json.load(fh)["values"].items()}
            print(f"reconstructed values from {rp}", flush=True)
        else:
            t0 = time.time()
            _, vals, _ = recon(R_, ray, want=set(need_arcs))
            print(f"reconstruction of rows {need_arcs}: {time.time() - t0:.0f} s", flush=True)
    fh = open(outp, "w")
    nok = nall = 0
    t0 = time.time()
    for (j, k) in want:
        R = R_[j]
        kk, t, box_rad, stored_ok = R["discs"][k]
        r = float(OPTS["radius"]) if "radius" in OPTS else R["r"]
        c = centre(R["rho"], t)
        if k == 0:
            Y0, src = st[j][:ND], "stored"
        else:
            Y0, src = [inflate(v, arb(INFL * box_rad + EPS)) for v in vals[(j, k)]], f"reconstructed, {INFL:g} x box"
        wb = st[j][ND]
        res = lemma_d(c, Y0, wb, R["n"], r)
        res.update(j=j, k=k, t=t, n=R["n"], r=r, input=src, in_rad=maxrad(Y0), box_rad=box_rad, mutate=MUT)
        fh.write(json.dumps(res) + "\n")
        fh.flush()
        nall += 1
        nok += bool(res["ok"])
        print(f"disc ({j}, {k}) t {t:.6f} r {r} n {R['n']} input {src} radius {res['in_rad']:.3e}: "
              + (f"ok, Lambda {res['Lam']:.4f}, max M {res['Mmax']:.4g}, F0 {res['F0']:.3g}" if res["ok"]
                 else f"NOT certified: {res['why']}") + f" [root test {res.get('root', float('nan')):.3g}; "
              f"{res.get('sec', 0):.1f} s]", flush=True)
    fh.close()
    print(f"{nok} of {nall} discs certified ({time.time() - t0:.0f} s); records {outp}")
    return nok == nall


def checkm1(out):
    """the code at M = 1 on the M = 1 covering's discs (0, 0) and (11, 0), stored inputs: Lambda as p2c_disc's"""
    ok = run_discs([(0, 0), (11, 0)], out, "m1_regression")
    return ok


def main():
    out = OPTS.get("out", os.getcwd())
    os.makedirs(out, exist_ok=True)
    if "checkeq" in OPTS:
        return 0 if checkeq() else 1
    if "checkm1" in OPTS:
        if M != 1:
            print("--checkm1 needs --M=1")
            return 2
        return 0 if checkm1(out) else 1
    if "checkrecon" in OPTS:
        return 0 if checkrecon(out) else 1
    R_ = rows()
    spec = OPTS.get("discs", "ray")
    want = select(spec, R_)
    tag = OPTS.get("tag", spec + (f"_mut_{MUT}" if MUT else "") + (f"_r{OPTS['radius']}" if "radius" in OPTS else ""))
    tag = tag.replace(":", "-").replace(",", "_")
    return 0 if run_discs(want, out, tag) else 1


if __name__ == "__main__":
    sys.exit(main())
