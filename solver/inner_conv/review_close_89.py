#!/usr/bin/env python3
"""review_close_89.py: second implementation for the review of the close of the single-D gaps (#89).

    review_close_89.py bound  CENTRE.json.gz BOX_RECORD.json [--r=R] [--mutate=NAME]
    review_close_89.py planted CENTRE.json.gz BOX_RECORD.json [--r=R] [--mutate=NAME] [--author-a=A]
    review_close_89.py join   RUN D [--mutate=NAME]
    review_close_89.py selftest [--mutate=NAME]

Imports nothing of the reviewed code: it reads the centre (integers times 2^-S, scaled by rho^j), the box record and the
nk_point centre itself. Every number comes from a file.

bound: my own bound of the change of c = exp(I E), I = 1/2 int, when (Y, w) moves by r in |dY| + |dw| (|f| = sum |f_jmu|
rho^j) with dw real. It is not the author's: no |mu| weight and no column bound. B(w') - B(w) has the multiplier
2p mu dw / ((2p + i mu w')(2p + i mu w)) of modulus at most dw / (2 sqrt(w w')) (AM-GM on |2p + i mu w|^2 >= 4 p |mu| w). For the
change of E I use a ball: Phi(., Y', w') maps the ball of radius d about the centre's E into itself and contracts, when
delta0 + q(d) d < d with q(d) < 1 and delta0 the change of Phi at the centre's E. Banach gives one fixed point in the ball,
which is the formal solution, so the continuity along a segment that the author uses is not needed.
    delta0 = (1 + e1 rho nE) pi0,   pi0 = (r (2 nY + r) + e rho z0 (2 nZ + z0)) / 2,   z0 = (nc r + nc nY r / (2 (w - r))) / rho
    q(d)   = e rho (1 + e1 rho nu) zb m y1 / 2 + e1 rho (pb + 2 nu),   nu = nE + d, m = exp(rho nu / 2), y1 = nY + r,
             zb = m y1 / rho, pb = (y1^2 + e rho zb^2) / 2
    a = nc expm1(rho d / 2), m_c = nc + a, cone: e m_c^2 < rho.
nY, nZ, nE, nc are the norms of the stored arrays (arb upper ends) plus the record's tails.

planted: my own float64 field solver (forward sweep in the powers, products on a theta grid; nothing shared with the
author's FFT-in-both-variables solver) at the centre and at perturbed points of norm r, against my bound a. --mutate drops a
term of the bound (nozeta, noomega, noq, noexp, nopi), each of which must make the check exit 1.

join: the distance between the second program's centre and nk_point's saved centre in exact fractions, summed in 256-bit
balls with the sums rounded up, and the pack() slack added as the saved file defines it.

Exit 0 when every check holds, 1 otherwise."""
import argparse
import csv
import gzip
import json
import os
import re
import sys
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpq

MUT = ("nozeta", "noomega", "noq", "noexp", "nopi", "noe1", "noy1", "nodelta0")


def ex(x):
    return arb(fmpq(x.numerator, x.denominator)) if isinstance(x, Fraction) else (x if isinstance(x, arb) else arb(x))


def load_centre(path):
    d = json.loads(gzip.open(path, "rt").read())
    assert d["degree"] == 0 and len(d["w"]) == 1
    return d


def array(d, k):
    re_, im_ = d[k]
    return np.array(re_[0], dtype=object), np.array(im_[0], dtype=object)


def norm_of(d, k):
    """upper end of sum |f_{j mu}| over the stored array of the field k (already scaled by rho^j)"""
    re_, im_ = array(d, k)
    one = arb(2) ** d["S"]
    tot = arb(0)
    for xr, xi in zip(re_.flat, im_.flat):
        if xr or xi: tot += ((arb(int(xr)) / one) ** 2 + (arb(int(xi)) / one) ** 2).sqrt()
    return tot.upper()


def norms(d, rec):
    e = Fraction(rec["a"])
    assert Fraction(rec["b"]) == e == Fraction(d["amin"]) == Fraction(d["bmax"]), "centre and record are at different e"
    rho = Fraction(*d["rho"])
    assert Fraction(rec["rho"]) == rho
    eps = rec["eps_all"]
    n = dict(e=ex(e), rho=ex(rho), e1=ex(e / (1 - e)), om=arb(int(d["w"][0])) / arb(2) ** d["S"],
             nY=norm_of(d, "Y"), nc=norm_of(d, "c") + arb(eps["c"]), nE=norm_of(d, "E") + arb(eps["E"]),
             nZ=norm_of(d, "Z") + arb(eps["Z"]))
    return n


def q_of(n, r, dd, mut):
    """slope of Phi(., Y', w') on the ball of radius dd about the centre's E: the fields there differ from the centre's by
    c = c0 exp(I(E - E0)), so |c| <= nc exp(rho dd / 2) and |Z| <= nZ + |change of Z|"""
    e, rho, e1, nY, nE, nZ, nc, om = (n[k] for k in ("e", "rho", "e1", "nY", "nE", "nZ", "nc", "om"))
    nu = nE + dd
    ad = nc * (rho * dd / 2).expm1()
    m = nc + ad
    y1 = nY + (0 if mut == "noy1" else r)
    mult = arb(0) if mut == "noomega" else r / (2 * (om - r))
    zb = nZ + (ad * y1 + nc * r + nc * nY * mult) / rho
    pb = (y1 * y1 + e * rho * zb * zb) / 2
    z1 = e * rho * (1 + e1 * rho * nu) * zb
    q = (0 if mut == "noq" else z1 * m * y1 / 2) + e1 * rho * (pb + 2 * nu)
    return q


def delta0_of(n, r, mut):
    e, rho, e1, nY, nZ, nE, nc, om = (n[k] for k in ("e", "rho", "e1", "nY", "nZ", "nE", "nc", "om"))
    mult = arb(0) if mut == "noomega" else r / (2 * (om - r))
    z0 = ((0 if mut == "nozeta" else nc * r) + nc * nY * mult) / rho
    pi0 = (r * (2 * nY + r) + (0 if mut == "nopi" else e * rho * z0 * (2 * nZ + z0))) / 2
    return (1 + (arb(0) if mut == "noe1" else e1 * rho * nE)) * pi0 if mut != "nodelta0" else pi0


def my_bound(n, r, mut=None):
    """(d, a, m, cone, ok): d bounds |E' - E|, verified in balls: q(d) < 1 and delta0 < (1 - q(d)) d"""
    r = ex(r)
    d0 = delta0_of(n, r, mut)
    dd = d0 * 1
    for _ in range(200):                       # float proposal, the strict test below is the proof
        q = q_of(n, r, dd, mut).upper()
        if not q < 1: return None
        new = (d0 / (1 - q)).upper()
        if new <= dd: break
        dd = new
    for infl in (1e-12, 1e-9, 1e-6, 1e-3):
        v = dd * (1 + ex(infl))
        q = q_of(n, r, v, mut)
        if q < 1 and d0 < (1 - q) * v:
            a = n["nc"] * ((n["rho"] * v / 2).expm1() if mut != "noexp" else n["rho"] * v / 4)
            m = n["nc"] + a
            cone = n["e"] * m * m
            return dict(d=v.upper(), a=a.upper(), m=m.upper(), cone=cone.upper(), ok=bool(cone < n["rho"]), q=q.upper(),
                        delta0=d0.upper())
    return None


# ---- my float solver: forward sweep in the powers, products pointwise on a theta grid ---------------------------------

def sweep(Y, om, e, rho, P, N):
    """Y: (P+1, N) values on the theta grid of the scaled coefficients (u^j rho^j); returns the fields as grid values"""
    e1 = e / (1 - e)
    mu = np.fft.fftfreq(N, 1.0 / N)
    ft = lambda g: np.fft.fft(g, axis=-1)
    it = lambda g: np.fft.ifft(g, axis=-1)
    c = np.zeros((P + 1, N), complex); E = np.zeros_like(c); Z = np.zeros_like(c); Pf = np.zeros_like(c); W = np.zeros_like(c)
    c[0] = 1
    for j in range(P + 1):
        if j >= 1:
            c[j] = rho / (2 * j) * sum(E[i] * c[j - 1 - i] for i in range(j))
        W[j] = sum(c[i] * Y[j - i] for i in range(j + 1))
        if j >= 1:
            Z[j - 1] = it(2 * j / (2 * j + 1j * mu * om) * ft(W[j])) / rho
        yy = sum(Y[i] * Y[j - i] for i in range(j + 1))
        zz = sum(Z[i] * Z[j - 1 - i] for i in range(j)) if j >= 1 else 0
        Pf[j] = (yy + e * rho * zz) / 2
        cr = sum(E[i] * (Pf[j - 1 - i] - E[j - 1 - i]) for i in range(j)) if j >= 1 else 0
        E[j] = (Pf[j] + e1 * rho * cr) / (1 + e1 * (2 * j + 2))
    return dict(c=c, E=E, Z=Z, P=Pf)


def hnorm(g, Lcut):
    """sum |f_{j mu}| over powers and harmonics |mu| <= Lcut of grid values g[j, theta]"""
    f = np.fft.fft(g, axis=-1) / g.shape[-1]
    mu = np.abs(np.fft.fftfreq(g.shape[-1], 1.0 / g.shape[-1]))
    return float(np.abs(f[..., mu <= Lcut]).sum())


def grid_from_centre(d, P, N):
    re_, im_ = array(d, "Y")
    S = d["S"]
    n = re_.shape[1]
    mus = np.arange(-(n - 1), n, 2)
    Yh = np.zeros((P + 1, N), complex)
    for p in range(min(P + 1, re_.shape[0])):
        for i, m in enumerate(mus):
            Yh[p, m % N] = (int(re_[p, i]) + 1j * int(im_[p, i])) / 2.0 ** S
    return np.fft.ifft(Yh, axis=-1) * N, Yh      # values at theta_k: sum_mu f_mu e^{i mu theta_k}


def planted(d, rec, r_list, mut, author_a=None, full=False):
    N, P = 1024, 96
    ctx.prec = 256
    n = norms(d, rec)
    e = float(Fraction(rec["a"])); rho = float(Fraction(*d["rho"]))
    om = int(d["w"][0]) / 2.0 ** d["S"]
    Yg, Yh = grid_from_centre(d, P, N)
    f0 = sweep(Yg, om, e, rho, P, N)
    # centre check: F(x0) small, and my norms against the stored arrays (independent of the arrays' own c, E, Z)
    ok = True
    nrm = lambda g: hnorm(g, 400)
    print(f"my solver: |Y| {nrm(Yg):.6f} |c| {nrm(f0['c']):.6f} |E| {nrm(f0['E']):.5f} |Z| {nrm(f0['Z']):.5f}; stored: "
          f"|Y| {float(n['nY'].mid()):.6f} |c| {float(n['nc'].mid()):.6f} |E| {float(n['nE'].mid()):.5f} |Z| {float(n['nZ'].mid()):.5f}")
    cen_ok = abs(nrm(f0["c"]) - float(n["nc"].mid())) < 1e-9 and abs(nrm(f0["E"]) - float(n["nE"].mid())) < 1e-8
    print(f"  the stored fields agree with mine: {cen_ok} (|c| differs by {nrm(f0['c']) - float(n['nc'].mid()):.2e}, |E| by "
          f"{nrm(f0['E']) - float(n['nE'].mid()):.2e}, |Z| by {nrm(f0['Z']) - float(n['nZ'].mid()):.2e})")
    ok &= cen_ok
    rng = np.random.default_rng(89)
    mus = np.arange(-111, 112, 2)
    dirs = []
    if full:
        dirs += [(f"Y({j},{m})", j, m) for j in range(0, 10) for m in list(range(-111, 112, 2))]
    else:
        dirs += [(f"Y({j},{m})", j, m) for j in (0, 1, 2, 5, 12, 30, 60) for m in (-61, -1, 1, 3, 5, 11, 31, 61, 111)]
    dirs.append(("omega", None, None))
    dirs.append(("random", None, None))
    for r in r_list:
        b = my_bound(n, r, mut)
        if b is None:
            print(f"r {r:.2e}: my bound does not close"); return False
        a_bound = float(b["a"].upper())
        worst, worst_tag = 0.0, ""
        for tag, j, m in dirs:
            Y1h, om1 = Yh.copy(), om
            if tag == "omega": om1 = om + r
            elif tag == "random":
                sel = rng.choice(len(mus), 40, replace=False)
                v = rng.normal(size=40) + 1j * rng.normal(size=40); js = rng.integers(0, 40, 40)
                dY = np.zeros_like(Yh)
                for s_, vv, jj in zip(sel, v, js): dY[jj, mus[s_] % N] += vv
                Y1h = Yh + dY * (r / np.abs(dY).sum())
            else:
                Y1h[j, m % N] += r * (1 if j % 2 == 0 else 1j)
            Y1g = np.fft.ifft(Y1h, axis=-1) * N
            f1 = sweep(Y1g, om1, e, rho, P, N)
            act = nrm(f1["c"] - f0["c"])
            ratio = act / a_bound
            if ratio > worst: worst, worst_tag = ratio, tag
        line = f"r {r:.3e}: my bound |dc| <= {a_bound:.3e} (d {float(b['d'].upper()):.3e}); largest actual/bound {worst:.4f} at {worst_tag}"
        if author_a and abs(r - float(author_a[0])) < 1e-3 * r: line += f"; author's a {author_a[1]:.3e}: actual/author {worst * a_bound / author_a[1]:.4f}"
        print(line)
        ok &= worst <= 1.0
    return ok


# ---- join -------------------------------------------------------------------------------------------------------------

def centre_entries(d):
    """{(power, harmonic): (re, im)} as exact fractions, omega, rho"""
    S = d["S"]
    out = {}
    re_, im_ = array(d, "Y")
    n = re_.shape[1]
    mus = np.arange(-(n - 1), n, 2)
    for p in range(re_.shape[0]):
        for i, m in enumerate(mus):
            if re_[p, i] or im_[p, i]: out[(p, int(m))] = (Fraction(int(re_[p, i]), 2 ** S), Fraction(int(im_[p, i]), 2 ** S))
    return out, Fraction(int(d["w"][0]), 2 ** S), Fraction(*d["rho"])


def saved_entries(path):
    o = json.load(open(path))
    out = {}
    for v in o["Y"]:
        out[(v[0], v[1])] = tuple(Fraction(v[2 + k]) + Fraction(v[4 + k]) for k in (0, 1))
    return out, Fraction(o["omega"]), Fraction(o["rho"]), o


def dist(a, wa, b, wb, packed_slack=None, mut=None):
    """upper bound of sum |a - b| + |wa - wb| as an exact fraction; both at the same rho and scaled by rho^j"""
    tot = arb(0)
    zero = (Fraction(0), Fraction(0))
    for k in set(a) | set(b):
        x, y = a.get(k, zero), b.get(k, zero)
        dr, di = ex(x[0] - y[0]), ex(x[1] - y[1])
        tot += (dr * dr + di * di).sqrt()
    u = tot.upper()
    m, e2 = u.man_exp()
    out = Fraction(int(m)) * Fraction(2) ** int(e2) + (abs(wa) + abs(wb) if mut == "omegasign" else abs(wa - wb))
    return out + (packed_slack or 0)


def join(run, D, mut=None):
    ctx.prec = 256
    d = load_centre(os.path.join(run, "centre", f"e_{D}.json.gz"))
    rec = json.load(open(os.path.join(run, "box", str(D), "interval_0_of_1.json")))
    a, wa, rho = centre_entries(d)
    b, wb, rhob, o = saved_entries(os.path.join(run, "nkp", f"c_{D}.json"))
    assert rho == rhob
    wb = -wb if mut == "omegasign" else wb
    # slack of pack(): entries kept as two doubles (rest below 2^-106 relative to the entry, taken 2^-100), entries up to
    # 1e-40 in modulus dropped, omega printed with 50 digits. Dropped entries: every position of the saved centre's own
    # box, (Jc + 1) x (2 Mc + 1), that is absent from the file; Jc and Mc are read from the saved run's log.
    log = open(os.path.join(run, "logs", f"nkp_{D}.log")).read()
    Jc, Mc = map(int, re.search(r"centre (\d+), (\d+)", log).groups())
    positions = (Jc + 1) * (2 * Mc + 1)
    assert max(p for p, _ in b) <= Jc and max(abs(m) for _, m in b) <= Mc
    top = max(p for p, _ in (*a, *b)); mm = max(abs(m) for _, m in (*a, *b))
    theirs_count = (top + 1) * (mm + 1)
    size_b = sum(abs(complex(float(x), float(y))) for x, y in b.values())
    slack = (positions - len(b)) * Fraction(1, 10 ** 40) + Fraction(1, 2 ** 100) * Fraction(size_b).limit_denominator(10 ** 12) + Fraction(1, 10 ** 48)
    print(f"  absent positions: {positions - len(b)} in the saved box, {theirs_count - len(b)} counted by (top+1)(max|m|+1)")
    dd = dist(a, wa, b, wb, slack, mut)
    return dd, positions, len(b), slack, rec


def made_case(name, entries, e, rho, om, perts, rs, mut, P=14, N=256):
    """a made centre: float64 fields of my solver, norms as upper balls, my bound at each r against the actual change"""
    Yh = np.zeros((P + 1, N), complex)
    for (p, m), v in entries.items(): Yh[p, m % N] = v
    Yg = np.fft.ifft(Yh, axis=-1) * N
    f0 = sweep(Yg, om, e, rho, P, N)
    nrm = lambda g: hnorm(g, N // 2 - 1)
    up = lambda x: arb(x * (1 + 1e-9) + 1e-300)
    n = dict(e=ex(Fraction(e)), rho=ex(Fraction(rho)), e1=ex(Fraction(e) / (1 - Fraction(e))), om=arb(om),
             nY=up(nrm(Yg)), nc=up(nrm(f0["c"])), nE=up(nrm(f0["E"])), nZ=up(nrm(f0["Z"])))
    worst, ok = 0.0, True
    for r in rs:
        b = my_bound(n, r, mut)
        if b is None:
            print(f"  {name}: my bound does not close at r {r:g}"); return False
        ab = float(b["a"].upper())
        for tag, dy, dw in perts:
            sc = r / (np.abs(dy).sum() + abs(dw))
            Y1 = np.fft.ifft(Yh + dy * sc, axis=-1) * N
            f1 = sweep(Y1, om + dw * sc, e, rho, P, N)
            ratio = nrm(f1["c"] - f0["c"]) / ab
            worst = max(worst, ratio)
    print(f"  {name}: e {e:g} w {om:g}; largest actual/bound {worst:.4f}")
    return worst <= 1.0


def selftest(mut):
    """made centres with one term of the bound the largest, and my distance on made entries with a known answer"""
    ctx.prec = 256
    P, N = 14, 256
    def pert(p, m, dw=0.0):
        dy = np.zeros((P + 1, N), complex); dy[p, m % N] = 1.0
        return ("p%d_%d" % (p, m), dy, dw)
    zero = np.zeros((P + 1, N), complex)
    cases = [
        ("yc", {(0, 1): 0.03, (0, -1): 0.03}, 0.01, 0.04, 0.1, [pert(1, 1), pert(0, 1)], (1e-4, 1e-2)),
        ("loop", {(1, 1): 0.3}, 0.45, 0.04, 0.1, [pert(1, 1)], (1e-4, 1e-2)),
        ("exp", {(0, 1): 1.0}, 1e-3, 0.04, 0.1, [pert(0, 1)], (1e-4, 1e-2)),
        ("omega", {(1, 21): 0.3}, 0.01, 0.04, 0.01, [("omega", zero, 1.0)], (1e-4, 1e-3)),
        ("omega2", {(1, 21): 0.3}, 0.45, 0.04, 2 / 21, [("omega", zero, 1.0)], (1e-4, 1e-3)),
        ("small", {(0, 1): 0.001}, 0.2, 0.04, 0.5, [pert(0, 1), pert(1, 1)], (0.05, 0.2)),
        ("bigE", {(0, 1): 3.0}, 0.45, 0.04, 0.5, [pert(0, 1), pert(0, 3)], (1e-4, 1e-2)),
    ]
    ok = True
    for name, entries, e, rho, om, perts, rs in cases:
        ok = made_case(name, {k: v for k, v in entries.items()}, e, rho, om, perts, rs, mut) and ok
    F = Fraction
    a = {(0, 1): (F(3), F(0)), (2, 1): (F(0), F(4))}
    b = {(0, 1): (F(0), F(4)), (1, 3): (F(8), F(6))}
    dd = dist(a, F(7), b, F(2), None, mut)
    want = 5 + 4 + 10 + 5          # |3 - 4i|, |4i|, |8 + 6i| and |7 - 2|
    good = want <= dd < want + F(1, 10 ** 60)
    print(f"  distance {float(dd):.12f}, want {want}: {'ok' if good else 'FAILS'}")
    return ok and good


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("bound", "planted", "join", "selftest"))
    ap.add_argument("files", nargs="*")
    ap.add_argument("--r", type=float)
    ap.add_argument("--mutate", choices=(*MUT, "omegasign"))
    ap.add_argument("--author-a", type=float, nargs=2, metavar=("R", "A"))
    ap.add_argument("--csv")
    ap.add_argument("--full", action="store_true", help="planted: every column j <= 9 and every odd mu")
    cfg = ap.parse_args()
    ctx.prec = 256
    mut = cfg.mutate
    if cfg.cmd == "selftest":
        ok = selftest(mut)
        print("selftest:", "ok" if ok else "FAILS")
        return 0 if ok else 1
    if cfg.cmd in ("bound", "planted"):
        d = load_centre(cfg.files[0]); rec = json.load(open(cfg.files[1]))
        n = norms(d, rec)
        r = cfg.r or rec["rmax"]
        if cfg.cmd == "bound":
            b = my_bound(n, r, mut)
            if b is None:
                print("my bound does not close"); return 1
            f = lambda x: float(x.upper())
            print(f"e {float(n['e'].mid()):.9g}; norms |Y| {f(n['nY']):.6f} |c| {f(n['nc']):.9f} |E| {f(n['nE']):.6f} |Z| {f(n['nZ']):.6f}")
            print(f"r {r:.4e}: |dE| <= {f(b['d']):.4e}, q {f(b['q']):.4f}, delta0 {f(b['delta0']):.3e}, |dc| <= {f(b['a']):.4e}; "
                  f"m {f(b['m']):.9f}; e m^2 {f(b['cone']):.6e} against rho {float(n['rho'].mid()):.6f}: {'e m^2 < rho' if b['ok'] else 'FAILS'}")
            mm, ee2 = b["m"].upper().man_exp()
            mq = Fraction(int(mm)) * Fraction(2) ** int(ee2)
            exact_ok = Fraction(rec["a"]) * mq * mq < Fraction(*d["rho"])
            print(f"exact fractions: e m^2 < rho: {exact_ok}")
            cx = n["e"] * b["m"] * b["m"] * (n["nE"] + b["d"])
            print(f"c_x = e x c E <= e m^2 (|E| + d) = {f(cx):.4f} (below 1: the periodic ray is the only one, A_all_spacetime.md 3b)")
            return 0 if b["ok"] and exact_ok else 1
        rs = [cfg.r] if cfg.r else [1e-6, 1e-4, rec["rmax"]]
        return 0 if planted(d, rec, rs, mut, cfg.author_a, cfg.full) else 1
    run, D = cfg.files[0], cfg.files[1]
    dd, positions, nb, slack, rec = join(run, D, mut)
    print(f"D = {D}: centres {float(dd):.6e} apart (exact upper bound, slack of pack() {float(slack):.3e}, {positions} positions, {nb} saved)")
    r0, r1 = Fraction(rec["rmin"]), Fraction(rec["rmax"])
    tr = re.search(r"; r ([-+.\de]+): R \+", open(os.path.join(run, "logs", f"nkp_{D}.log")).read()).group(1)
    r_exist, r_unique = Fraction(tr) * Fraction(1006, 1000), Fraction(tr) / Fraction(1006, 1000)   # the log prints 3 digits
    a_in = dd + r_exist <= r1            # their zero is within r_exist of their centre; mine is unique within r_max
    b_in = dd + r0 <= r_unique           # my zero is within r_min of mine; theirs is unique within the printed r
    print(f"  mine: r_min {float(r0):.4e}, r_max {float(r1):.4e}; their r {tr}: theirs in mine {a_in}, mine in theirs {b_in}")
    return 0 if (a_in or b_in) else 1


if __name__ == "__main__":
    sys.exit(main())
