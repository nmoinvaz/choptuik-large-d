#!/usr/bin/env python3
"""review_cone_range.py: a second implementation of the cone condition over a box of e (#89 review, proof/A_finite_D_cone_review.md).

    review_cone_range.py box   --box=NAME,LO,HI,POLY,JOINLOG [--sub=40] [--only=first,last|all|i,j] [--N=60] [--L=40] [--procs=4] [--csv=OUT.csv]
    review_cone_range.py float --box=NAME,LO,HI,POLY,JOINLOG --at=E [--rscale=1e6]     float64 fields at the centre and at perturbed points against the bounds
    review_cone_range.py compare --csv=OUT.csv --ref=data/cone_range.csv                 my numbers against cone_range.py's, box by box
    --mutate=NAME (each exits 1):  cone (m times 3), nochange (a := 0, caught by `float --rscale=1e6`), notail (power tails left out of d),
                                   wrongbox (the polynomial of another box: the selection defect), noreach (the radius r divided by 1e3: must NOT fail)

It imports neither cone_range.py nor c_change_89.py.  Written from my own derivation of the bounds (proof/A_finite_D_cone_review.md section 2), in
python-flint balls at 128 bits.  For the solutions x = (Y, w) with |dY| + |dw| <= r (|f| = sum |f(p, mu)| rho^p, w unscaled) and E free in a ball:
  c = exp(I E), I = (1/2) int, |I| <= rho/2;  Z = B(cY), B: u^(p+1) -> 2(p+1)/(2p+2+i mu w) u^p, |B| <= 1/rho (w real);
  P = (Y^2 + e u Z^2)/2;  E = Phi(E) = D[P + e1 u E (P - E)], D = 1/(1 + e1 (2p + 2)), e1 = e/(1 - e).
The change of the multiplier of B in w is bounded by min(|dw| |mu|/2, 2) per harmonic (not by a weighted norm of c): at most |dw| M0/2 on the
harmonics |mu| <= M0 and 2 above, so the weight needs no tail of c in harmonics but the norm of the part of cY outside |mu| <= M0.
Exit 0 only when every interval has e m^2 < rho, |Y(0, 1)| > 0 and E contracts on every ball.

Data files, from this folder, IN holding each box's poly.json and join log as for cone_range.py (the four BOX arguments are --box=NAME,LO,HI,POLY,JOINLOG):
  data/review_cone_range.csv:       review_cone_range.py box BOX1 BOX2 BOX3 BOX4 --sub=32 --only=first,last --N=80 --L=48 --csv=data/review_cone_range.csv
                                    (then the same with --N=60 --L=40 --append)
  data/review_cone_range_box4.csv:  review_cone_range.py box BOX4 --sub=40 --only=all --N=80 --L=48 --csv=data/review_cone_range_box4.csv
  data/review_cone_join.csv:        review_cone_join.py join BOX1 BOX2 BOX3 BOX4 --out=data/review_cone_join.csv
No 80-bit np.longdouble is used."""
import argparse
import csv
import json
import math
import os
import re
import sys
from fractions import Fraction

from flint import acb, acb_poly, arb, ctx, fmpq

MUT = ("cone", "nochange", "notail", "wrongbox", "noreach")
RHO = Fraction(41, 1024)  # read_poly takes the polynomial's


def fq(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def ub(x): return x.upper()


def norm(lst):
    s = arb(0)
    for z in lst: s += abs(z)
    return ub(s)


# ------------------------------------------------------------------ the centre polynomial
def read_poly(path):
    o = json.load(open(path))
    global RHO
    RHO = Fraction(o["rho"])
    w = [arb(v) for v in o["w"]]
    MY = max(abs(v[1]) for y in o["Y"] for v in y); JY = max(v[0] for y in o["Y"] for v in y)
    Y = []
    for y in o["Y"]:
        rows = [[acb(0)] * (2 * MY + 1) for _ in range(JY + 1)]
        for p, mu, re_, im_, rl, il in y: rows[p][mu + MY] = acb(arb(re_) + arb(rl), arb(im_) + arb(il))
        Y.append(rows)
    return dict(w=w, Y=Y, K=len(w), MY=MY, JY=JY)


def centre_at(P, lo, hi, e):
    """Y_p (lists over mu + MY) and w at the ball e, by Clenshaw's recurrence in s = (2 e - lo - hi)/(hi - lo)"""
    s = (2 * e - fq(lo) - fq(hi)) / (fq(hi) - fq(lo)); K = P["K"]
    def clen(cs):
        b1 = b2 = cs[0] * 0
        for k in range(K - 1, 0, -1): b1, b2 = cs[k] + 2 * s * b1 - b2, b1
        return cs[0] + s * b1 - b2
    w = clen(P["w"])
    Y = [[clen([P["Y"][k][p][i] for k in range(K)]) for i in range(2 * P["MY"] + 1)] for p in range(P["JY"] + 1)]
    return Y, w


# ------------------------------------------------------------------ fields power by power
def crop(poly, off, L):
    """coefficients of mu = -L..L of poly (index i is mu = i - off) as a list of 2 L + 1 acb, and the norm of the rest"""
    cl = poly.coeffs() if poly.degree() >= 0 else []
    out = [acb(0)] * (2 * L + 1); drop = arb(0)
    for i, z in enumerate(cl):
        mu = i - off
        if abs(mu) <= L: out[mu + L] = z
        else: drop += abs(z)
    return out, ub(drop)


def build(Y, w, e, N, L, rho, tail=True):
    """E0 (exact midpoints) and the held fields; the remainders are norms of everything not held, at each power"""
    e1 = e / (1 - e); MY = (len(Y[0]) - 1) // 2; JY = len(Y) - 1
    Yp = [acb_poly(r) for r in Y]; Yn = [norm(r) for r in Y]
    one = [acb(0)] * (2 * L + 1); one[L] = acb(1)
    E0, E0p, E0n = [], [], []
    c, cr, cn = [], [], []; Z, Zr, Zn = [], [], []; Pf, Pr, Pn = [], [], []; dres = []
    for p in range(N + 1):
        # c_p = rho/(2p) sum_a E0_a c_(p-1-a)
        if p == 0: c.append(one); cr.append(arb(0))
        else:
            S = acb_poly([]); rem = arb(0)
            for a in range(p):
                S += E0p[a] * acb_poly(c[p - 1 - a]); rem += E0n[a] * cr[p - 1 - a]
            arr, drop = crop(S, 2 * L, L); f = rho / (2 * p)
            c.append([z * f for z in arr]); cr.append(ub(f * (rem + drop)))
        cn.append(norm(c[p]))
        # (c Y)_p, then Z_(p-1)
        if p >= 1:
            S = acb_poly([]); rem = arb(0)
            for q in range(max(0, p - JY), p + 1):
                S += acb_poly(c[q]) * Yp[p - q]; rem += cr[q] * Yn[p - q]
            arr, drop = crop(S, L + MY, L)
            mult = [2 * p / (2 * p + acb(0, 1) * (i - L) * w) / rho for i in range(2 * L + 1)]
            Z.append([z * m for z, m in zip(arr, mult)]); Zr.append(ub((rem + drop) / rho)); Zn.append(norm(Z[-1]))
            S = acb_poly([]); rem = arb(0)
            for a in range(p):
                b = p - 1 - a; S += acb_poly(Z[a]) * acb_poly(Z[b])
                rem += Zr[a] * (Zn[b] + Zr[b]) + Zn[a] * Zr[b]
            zz, zd = crop(S, 2 * L, L); zzr = ub(rem + zd)
        # P_p = (Y^2 + e rho Z Z)/2
        S = acb_poly([])
        for q in range(max(0, p - JY), min(p, JY) + 1): S += Yp[q] * Yp[p - q]
        y2, y2d = crop(S, 2 * MY, L)
        if p >= 1: Pf.append([(a + e * rho * b) / 2 for a, b in zip(y2, zz)]); Pr.append(ub((y2d + e * rho * zzr) / 2))
        else: Pf.append([a / 2 for a in y2]); Pr.append(ub(y2d / 2))
        Pn.append(norm(Pf[p]))
        # E_p
        S = acb_poly([]); rem = arb(0)
        for a in range(p):
            b = p - 1 - a
            S += E0p[a] * acb_poly([x - y for x, y in zip(Pf[b], E0[b])]); rem += E0n[a] * Pr[b]
        arr, drop = crop(S, 2 * L, L)
        X = [x + e1 * rho * y for x, y in zip(Pf[p], arr)] if p else Pf[p]; Xr = ub(Pr[p] + e1 * rho * (rem + drop)) if p else Pr[p]
        D = 1 / (1 + e1 * (2 * p + 2)); ph = [z * D for z in X]; mid = [z.mid() for z in ph]
        E0.append(mid); E0p.append(acb_poly(mid)); E0n.append(norm(mid))
        dres.append(ub(norm([z - m for z, m in zip(ph, mid)]) + D * Xr))
    return dict(E0n=E0n, cn=cn, cr=cr, Zn=Zn, Zr=Zr, d=dres, Yn=Yn, c=c, Z=Z, E0=E0, Pn=Pn)


def tails(B, e, N, rho):
    """bounds of the norms of what the powers above the window hold: c(E0) beyond N, Z beyond N - 1, Phi(E0) beyond N; the least over a few radii x rho"""
    e1 = ub(e.upper() / (1 - e.upper())); eu = e.upper(); best = None
    for k in (21, 24, 27, 30, 33, 36):
        lam = fq(Fraction(k, 20)); R = lam * fq(rho)
        EL = sum((B["E0n"][p] * lam ** p for p in range(N + 1)), arb(0)); YL = sum((B["Yn"][p] * lam ** p for p in range(len(B["Yn"]))), arb(0))
        cL = (R * EL / 2).exp(); ZL = cL * YL / R; PL = (YL * YL + eu * R * ZL * ZL) / 2; FL = PL + e1 * R * EL * (PL + EL)
        t = (ub(lam ** -(N + 1) * cL), ub(lam ** -N * ZL), ub(lam ** -(N + 1) * FL))
        best = t if best is None else tuple(a if a < b else b for a, b in zip(best, t))
    return best


def lip(e, rho, nY, nZ, nc, nE):
    """sup of |Phi'(E)| over a ball whose fields have these norms: Phi' k = D[e u (1 + e1 u E) Z B(c Y I k) + e1 u (P - 2 E) k]"""
    eu = e.upper(); e1 = eu / (1 - eu); r = fq(rho); nP = (nY * nY + eu * r * nZ * nZ) / 2
    return ub(eu * r * nZ * nc * nY / 2 * (1 + e1 * r * nE) + e1 * r * (nP + 2 * nE))


def rows(v, r, n, M0, tailf, mut=None):
    """the four bounds at v = (a, z, p, v_e); n the centre's norms; the change of B in w by |dw| M0/2 on |mu| <= M0, by 2 above"""
    a, z, p, ve = v; e, rho, nY, nZ, nE, nc = n["e"], n["rho"], n["nY"], n["nZ"], n["nE"], n["nc"]; e1 = e / (1 - e); nP = (nY * nY + e * rho * nZ * nZ) / 2
    bw = (r * M0 / 2 * nc * nY + 2 * tailf) / rho
    z2 = (a * (nY + r) + nc * r) / rho + bw
    p2 = (r * (2 * nY + r) + e * rho * z * (2 * nZ + z)) / 2
    e2 = p * (1 + e1 * rho * nE) + e1 * rho * ve * (nP + p + 2 * nE) + e1 * rho * ve * ve
    a2 = nc * (rho * ve / 2).expm1()
    return a2, z2, p2, e2


def verify(r, n, M0, tailf):
    """v with every row strictly below it, or None"""
    v = tuple(arb(0) for _ in range(4))
    for _ in range(4000):
        t = tuple(ub(x) * (1 + arb(1e-9)) + arb(1e-300) for x in rows(v, r * (1 + arb(1e-6)), n, M0, tailf))
        if not all(x < 1e30 for x in t): return None
        done = all(t[i] <= v[i] * (1 + arb(1e-12)) for i in range(4)); v = t
        if done: break
    else: return None
    v = tuple(ub(x * (1 + arb(1e-6))) for x in v)
    t = rows(v, r, n, M0, tailf)
    return v if all(t[i] < v[i] for i in range(4)) else None


def interval(P, box, lo, hi, r, N, L, mut=None, want_reach=True):
    ctx.prec = 128; rho = fq(RHO)
    e = fq((Fraction(lo) + Fraction(hi)) / 2) + arb(0, float((Fraction(hi) - Fraction(lo)) / 2) * (1 + 1e-9)) if hi > lo else fq(lo)
    Y, w = centre_at(P, box[0], box[1], e)
    if mut == "wrongbox": pass
    B = build(Y, w, e, N, L, rho)
    tc, tz, tf = tails(B, e, N, RHO)
    if mut == "notail": tc = tz = tf = arb(0)
    nY = ub(sum(B["Yn"], arb(0)))
    cn = [ub(B["cn"][p] + B["cr"][p]) for p in range(N + 1)]; c0 = ub(sum(cn, arb(0)) + tc)
    zn = [ub(B["Zn"][p] + B["Zr"][p]) for p in range(N)]; z0 = ub(sum(zn, arb(0)) + tz); E0 = ub(sum(B["E0n"], arb(0)))
    d = ub(sum(B["d"], arb(0)) + tf); eps = 2 * d
    for _ in range(80):
        g = (rho * eps / 2).exp(); nc, nZ, nE = ub(c0 * g), ub(z0 + c0 * (g - 1) * nY / rho), ub(E0 + eps)
        q = lip(e, RHO, nY, nZ, nc, nE)
        if not q < fq(Fraction(9, 10)): return None
        new = ub(d / (1 - q) * (1 + arb(1e-6)))
        if new <= eps: break
        eps = new
    else: return None
    g = (rho * eps / 2).exp(); nc, nZ, nE = ub(c0 * g), ub(z0 + c0 * (g - 1) * nY / rho), ub(E0 + eps); q = lip(e, RHO, nY, nZ, nc, nE)
    assert q < 1 and d + q * eps <= eps
    # the part of c Y outside |mu| <= M0 = L - 1 harmonics of the window and above power N: bound for the |dw| term
    M0 = L
    Ytail = [ub(sum(B["Yn"][s:], arb(0))) for s in range(len(B["Yn"]) + 1)] + [arb(0)] * (N + 2)
    outside = ub(sum((B["Zr"][p] for p in range(N)), arb(0)) * rho)          # Z_(p-1) rem is (rem + drop)/rho: the part of (cY)_p outside the window and in the remainders
    over = ub(tc * nY + sum((cn[q_] * Ytail[N - q_ + 1] for q_ in range(N + 1)), arb(0)))      # (cY)_p, p > N
    tailf = ub(outside * (1 + arb(1e-9)) + over)
    n = dict(e=e.upper(), rho=rho, nY=nY, nZ=nZ, nE=nE, nc=nc)
    v = verify(r, n, M0, tailf)
    if v is None: return None
    a, z, p_, ve = v
    ball_q = lip(e, RHO, nY + r, nZ + z, nc + a, nE + ve)
    if mut == "nochange": a = arb(0)
    m = ub(nc + a)
    if mut == "cone": m = ub(3 * m)
    cone = ub(e.upper() * m * m)
    y01 = abs(Y[0][(len(Y[0]) - 1) // 2 + 1]).lower() - r
    reach = r
    if want_reach:
        lo_r, hi_r = r, arb(1)
        for _ in range(30):
            mid = ub((lo_r * hi_r).sqrt()); vv = verify(mid, n, M0, tailf); good = False
            if vv is not None:
                good = bool(lip(e, RHO, nY + mid, nZ + vv[1], nc + vv[0], nE + vv[3]) < 1 and e.upper() * ub(nc + vv[0]) ** 2 < rho)
            if good: lo_r = mid
            else: hi_r = mid
        reach = lo_r
    return dict(m=m, cone=cone, ratio=rho / cone, y01=y01, a=a, eps=eps, d=d, q=q, q_ball=ball_q, nc=nc, tailf=tailf, reach=reach, ve=ve,
                ok=bool(cone < rho and ball_q < 1 and y01 > 0), tails=(tc, tz, tf))


# ------------------------------------------------------------------ driver
def radius_of(log):
    m = re.search(r"^Z [-+.\de]+; \|X'F''\| <= [-+.\de]+; r ([-+.\de]+):", open(log).read(), re.M)
    assert m, log
    return Fraction(m.group(1)) * Fraction(101, 100)


G = {}


def job(j):
    name, path, box, lo, hi, r, N, L, mut, reach = j; ctx.prec = 128
    if name not in G: G[name] = read_poly(path)
    out = interval(G[name], box, lo, hi, fq(r), N, L, mut, reach)
    if out is None: return dict(lo=lo, hi=hi, ok=False, bad=True)
    f = lambda x, lower=False: float((x.lower() if lower else x.upper()))
    return dict(lo=lo, hi=hi, ok=out["ok"], bad=False, m=f(out["m"]), cone=f(out["cone"]), ratio=f(out["ratio"], True), y01=f(out["y01"], True), a=f(out["a"]), eps=f(out["eps"]),
                d=f(out["d"]), q=f(out["q"]), q_ball=f(out["q_ball"]), reach=f(out["reach"], True), tailf=f(out["tailf"]))


def parse_box(s):
    name, lo, hi, poly, log = s.split(",")[:5]
    return dict(name=name, lo=Fraction(lo), hi=Fraction(hi), poly=poly, log=log, r=radius_of(log))


def cmd_box(cfg):
    import multiprocessing as mp
    rows_, ok = [], True
    for bs in cfg.box:
        b = parse_box(bs); pts = [(b["lo"] + (b["hi"] - b["lo"]) * i / cfg.sub, b["lo"] + (b["hi"] - b["lo"]) * (i + 1) / cfg.sub) for i in range(cfg.sub)]
        idx = list(range(cfg.sub)) if cfg.only == "all" else [0, cfg.sub - 1] if cfg.only == "first,last" else [int(x) for x in cfg.only.split(",")]
        poly = b["poly"]
        if cfg.mutate == "wrongbox": poly = cfg.wrong or poly
        jobs = [(b["name"], poly, (b["lo"], b["hi"]), *pts[i], b["r"], cfg.N, cfg.L, cfg.mutate, not cfg.noreach) for i in idx]
        with mp.get_context("spawn").Pool(cfg.procs) as pool: res = pool.map(job, jobs, chunksize=1)
        mid = (pts[idx[0]][0] + pts[idx[0]][1]) / 2; ctx.prec = 128; dfx = fl_centre(read_poly(poly), (b["lo"], b["hi"]), mid, cfg.dP, cfg.dL)[3]
        print(f"box {b['name']}: float64 selection defect |Y - A(cZ)| of the polynomial at e = {float(mid):.6g}: {dfx:.2e} (must be < 1e-9)")
        if dfx >= 1e-9: print("DEFECT TOO LARGE: the polynomial does not solve the equations at this e (another box's?)")
        good = all(R["ok"] for R in res) and dfx < 1e-9; ok = ok and good
        for i, R in zip(idx, res):
            rows_.append(dict(box=b["name"], i=i, sub=cfg.sub, e_lo=R["lo"], e_hi=R["hi"], r=float(b["r"]), N=cfg.N, L=cfg.L, **{k: R.get(k, "") for k in ("m", "cone", "ratio", "y01", "a", "eps", "d", "q", "q_ball", "reach", "tailf")}, ok=int(R["ok"])))
            if R["bad"]: print(f"box {b['name']} interval {i}: does not close")
            else: print(f"box {b['name']} [{float(R['lo']):.6g}, {float(R['hi']):.6g}] i={i}/{cfg.sub}: m {R['m']:.10f} e m^2 {R['cone']:.7e} rho/(e m^2) {R['ratio']:.4f} |Y(0,1)| >= {R['y01']:.8f} a {R['a']:.2e} eps {R['eps']:.1e} q {R['q']:.3f} q_ball {R['q_ball']:.3f} reach {R['reach']:.2e}; {'ok' if R['ok'] else 'FAILS'}", flush=True)
        good_m = [R for R in res if not R["bad"]]
        if good_m: print(f"box {b['name']}: {len(res)} intervals, largest m {max(R['m'] for R in good_m):.10f}, largest e m^2 {max(R['cone'] for R in good_m):.7e}, least |Y(0,1)| {min(R['y01'] for R in good_m):.8f}; r = {float(b['r']):.3e}")
    if cfg.csv:
        with open(cfg.csv, "a" if cfg.append else "w", newline="") as f:
            w = csv.writer(f)
            if not cfg.append: w.writerow(["box", "i", "sub", "e_lo", "e_hi", "r", "N", "L", "m", "e_m2", "rho_over_e_m2", "Y01_lower", "dc", "eps", "d", "q", "q_ball", "reach", "tailf", "ok"])
            for R in rows_: w.writerow([R["box"], R["i"], R["sub"], R["e_lo"], R["e_hi"], f"{R['r']:.4e}", R["N"], R["L"], *[(f"{R[k]:.12g}" if R[k] != "" else "") for k in ("m", "cone", "ratio", "y01", "a", "eps", "d", "q", "q_ball", "reach", "tailf")], R["ok"]])
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


# ------------------------------------------------------------------ float64 fields: planted truth for the equations and for the bound of the change
def fl_fields(Yin, w, e, rho, N, L):
    """c, Z, P, E in float64 at a Y (array [p][mu + L], odd mu), by the recursion in the power; shares nothing with the ball code but the equations"""
    import numpy as np
    e1 = e / (1 - e); sh = np.zeros((N + 1, 2 * L + 1), complex); c = sh.copy(); Z = sh.copy(); P = sh.copy(); E = sh.copy(); mu = np.arange(-L, L + 1)
    cv = lambda a, b: np.convolve(a, b)[L:3 * L + 1]
    c[0, L] = 1
    for p in range(N + 1):
        if p >= 1: c[p] = rho / (2 * p) * sum(cv(E[a], c[p - 1 - a]) for a in range(p))
        if p >= 1: Z[p - 1] = 2 * p / (2 * p + 1j * mu * w) / rho * sum(cv(c[q], Yin[p - q]) for q in range(p + 1))
        P[p] = (sum(cv(Yin[q], Yin[p - q]) for q in range(p + 1)) + (e * rho * sum(cv(Z[a], Z[p - 1 - a]) for a in range(p)) if p else 0)) / 2
        E[p] = (P[p] + (e1 * rho * sum(cv(E[a], P[p - 1 - a] - E[p - 1 - a]) for a in range(p)) if p else 0)) / (1 + e1 * (2 * p + 2))
    return c, Z, P, E



def fl_centre(P, box, e, Pf=40, Lf=100):
    """float64 Y (array [p][mu + Lf]) and w of the centre polynomial at e, and the fields c, Z, P, E and the selection defect |Y - A(c Z)| over the powers < Pf - 4"""
    import numpy as np
    Yb, wb = centre_at(P, box[0], box[1], fq(e)); Y0 = np.zeros((Pf + 1, 2 * Lf + 1), complex)
    for p in range(min(Pf, len(Yb) - 1) + 1):
        for i, z in enumerate(Yb[p]):
            mu = i - P["MY"]
            if abs(mu) <= Lf: Y0[p, mu + Lf] = complex(float(z.real.mid()), float(z.imag.mid()))
    w0 = float(wb.mid()); ef = float(e); f0 = fl_fields(Y0, w0, ef, float(RHO), Pf, Lf); mu = np.arange(-Lf, Lf + 1); pw = np.arange(Pf + 1)[:, None]; cz = np.zeros_like(Y0)
    for p in range(Pf + 1): cz[p] = sum(np.convolve(f0[0][q], f0[1][p - q])[Lf:3 * Lf + 1] for q in range(p + 1))
    Aop = (1 + ef * (2 * pw + 1)) / (2 * pw + 1 + 1j * mu[None, :] * w0)
    return Y0, w0, f0, float(np.abs((Y0 - Aop * cz)[:Pf - 4]).sum())

def cmd_float(cfg):
    import numpy as np
    b = parse_box(cfg.box[0]); P = read_poly(b["poly"]); e = Fraction(cfg.at); ctx.prec = 128
    Pf, Lf = 40, 100
    Yb, wb = centre_at(P, b["lo"], b["hi"], fq(e)); MY = P["MY"]
    Y0 = np.zeros((Pf + 1, 2 * Lf + 1), complex)
    for p in range(min(Pf, len(Yb) - 1) + 1):
        for i, z in enumerate(Yb[p]):
            mu = i - MY
            if abs(mu) <= Lf: Y0[p, mu + Lf] = complex(float(z.real.mid()), float(z.imag.mid()))
    w0 = float(wb.mid()); rho = float(RHO); ef = float(e); N0 = cfg.N
    f0 = fl_fields(Y0, w0, ef, rho, Pf, Lf); nr = lambda a: float(np.abs(a).sum())
    # selection defect Y - A(c Z): zero for a solution of the whole system
    mu = np.arange(-Lf, Lf + 1); pw = np.arange(Pf + 1)[:, None]
    cz = np.zeros_like(Y0)
    for p in range(Pf + 1): cz[p] = sum(np.convolve(f0[0][q], f0[1][p - q])[Lf:3 * Lf + 1] for q in range(p + 1))
    Aop = (1 + ef * (2 * pw + 1)) / (2 * pw + 1 + 1j * mu[None, :] * w0); defect = nr((Y0 - Aop * cz)[:Pf - 4])
    print(f"e = {float(ef):.8g}: float |c| = {nr(f0[0]):.12f}, |E| = {nr(f0[3]):.9f}, selection defect |Y - A(cZ)| (powers < {Pf - 4}) = {defect:.2e}")
    R = interval(P, (b["lo"], b["hi"]), e, e, fq(b["r"] * Fraction(cfg.rscale)), N0, cfg.L, cfg.mutate, False)
    if R is None: print("does not close"); return 1
    m, a = float(R["m"].upper()), float(R["a"].upper())
    print(f"ball: m <= {m:.12f}, a <= {a:.3e} at r' = {float(b['r'] * Fraction(cfg.rscale)):.3e}")
    ok = nr(f0[0]) <= m * (1 + 1e-12) and defect < 1e-6
    Nt = 140; Yt = np.zeros((Nt + 1, 2 * 60 + 1), complex)
    for p in range(min(Nt, len(Yb) - 1) + 1):
        for i, z in enumerate(Yb[p]):
            if abs(i - MY) <= 60: Yt[p, i - MY + 60] = complex(float(z.real.mid()), float(z.imag.mid()))
    ct, Zt = fl_fields(Yt, w0, ef, rho, Nt, 60)[:2]; actc, actz = float(np.abs(ct[N0 + 1:]).sum()), float(np.abs(Zt[N0:139]).sum()); tc, tz = float(R["tails"][0].upper()), float(R["tails"][1].upper())
    print(f"tails above the window N = {N0}: bound of c {tc:.3e} against float {actc:.3e}; of Z {tz:.3e} against {actz:.3e}"); ok = ok and tc >= actc and tz >= actz
    rng = np.random.default_rng(7); odd = [k for k in range(-Lf, Lf + 1) if k % 2]; rp = float(b["r"] * Fraction(cfg.rscale))
    for tag in ("random", "low", "omega", "high"):
        y = np.zeros_like(Y0); dw = 0.0
        if tag == "random":
            for _ in range(300): y[rng.integers(0, 10), Lf + rng.choice(odd[len(odd) // 2 - 25:len(odd) // 2 + 25])] = rng.normal() + 1j * rng.normal()
        elif tag == "low": y[0, Lf + 1] = 1; y[0, Lf - 1] = 1j
        elif tag == "high": y[1, Lf + 3] = 1
        else: dw = 1.0
        s = rp / (nr(y) + abs(dw)); f1 = fl_fields(Y0 + y * s, w0 + dw * s, ef, rho, Pf, Lf)
        da = nr(f1[0] - f0[0]); mm = nr(f1[0])
        print(f"  {tag:6s}: |dc| = {da:.3e} (bound a {a:.3e}, ratio {da / a if a else math.inf:.4f}), |c'| = {mm:.9f} (m, ratio {mm / m:.9f})")
        ok = ok and (da <= a) and mm <= m
    print("float:", "ok" if ok else "FAILS"); return 0 if ok else 1


def cmd_compare(cfg):
    """my rows against cone_range.py's rows (box, lo/hi/all); their interval is the same one when sub = 32"""
    ref = {(r["box"], r["end"]): r for r in csv.DictReader(open(cfg.ref))}; mine = list(csv.DictReader(open(cfg.csv))); ok = True
    for r in mine:
        if int(r["sub"]) != 32 or int(r["i"]) not in (0, 31): continue
        t = ref[(r["box"], "lo" if int(r["i"]) == 0 else "hi")]
        dm = abs(float(r["m"]) - float(t["m_upper"])); dc = abs(float(r["e_m2"]) - float(t["e_m2_upper"])); dy = abs(float(r["Y01_lower"]) - float(t["Y01_lower"]))
        print(f"box {r['box']} {'lo' if int(r['i']) == 0 else 'hi'}: m mine {float(r['m']):.10f} theirs {float(t['m_upper']):.10f} (diff {dm:.1e}); e m^2 {float(r['e_m2']):.7e} vs {float(t['e_m2_upper']):.7e} (rel {dc / float(t['e_m2_upper']):.1e}); |Y(0,1)| {float(r['Y01_lower']):.8f} vs {float(t['Y01_lower']):.8f} ({dy:.1e})")
        ok = ok and dm < 1e-4 and dc / float(t["e_m2_upper"]) < 1e-3 and dy < 1e-4
    print("compare:", "ok" if ok else "FAILS"); return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("box", "float", "compare"))
    ap.add_argument("--box", action="append", default=[]); ap.add_argument("--sub", type=int, default=40); ap.add_argument("--only", default="first,last")
    ap.add_argument("--N", type=int, default=60); ap.add_argument("--L", type=int, default=40); ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--csv"); ap.add_argument("--ref"); ap.add_argument("--append", action="store_true"); ap.add_argument("--at"); ap.add_argument("--rscale", default="1")
    ap.add_argument("--dP", type=int, default=30, help="powers of the float64 defect"); ap.add_argument("--dL", type=int, default=60, help="its harmonics")
    ap.add_argument("--noreach", action="store_true"); ap.add_argument("--wrong"); ap.add_argument("--mutate", choices=MUT)
    cfg = ap.parse_args(); ctx.prec = 128
    return dict(box=cmd_box, float=cmd_float, compare=cmd_compare)[cfg.mode](cfg)


if __name__ == "__main__":
    sys.exit(main())
