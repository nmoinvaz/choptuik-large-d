#!/usr/bin/env python3
"""q_ball.py: the contraction constant of E on its whole ball against the constant at its center (#361, proof/A_all_q_ball.md).

Fields of proof/A_all.md section 1 in float64, at a real e, written from the equations of nk_point.py's State alone. Norm of a field: the sum of
|f_(j,mu)| x^j exp(sigma|mu|) over the scaled coefficients, r = rho x. With t = e1 r, a = e r, X = |P - 2E|, Em = |E|, z = |Z|, m = |W|:
    q(E) = t X + (1 + t Em) a z m / 2                       what nk_point.py takes at the center E (times 1.02)
    Q(eps) = t (X + 2 eps + a (z1 - z)(z1 + z)/2) + (1 + t (Em + eps)) a z1 m g / 2,  g = exp(r eps/2),  z1 = z + m (g - 1)/r        (nk_point.py's s.q1)
    Lemma: q(E') <= Q(eps) for |E' - E| <= eps, and Q(eps)/q(E) <= 1 + max(2 eps/X, A),
           A = g (1 + phi) - 1 + t eps g (2 + 1.5 phi)/(1 + t Em),  phi = (m/z) eps g/2.

    q_ball.py check [--n=60] [--mutate=NAME]      random centers, weights and balls: the sampled rise never above the lemma's bound (exit 1 if it is)
    q_ball.py model POLY A B N I KEEP.json         the fields at node I of a box [A, B] with N nodes against the norms the program stored for it (validation)
    q_ball.py rows CENTERS OUT.csv BOXES [--procs=3 --sigma_max=0.25 --mutate=eps100]
                                                    the lemma's bound at the nodes, between them and at the two ends of the boxes 1, 1p, 2p, 3, at the 32 weights, with
                                                    float64 fields (noise-free for sigma <= 0.25); exit 1 if a bound is above 1.02. Writes data/q_ball_rows.csv:
                                                    q_ball.py rows CENTERS data/q_ball_rows.csv 1,1p,2p,3 --procs=3 --sigma_max=0.25
    q_ball.py arb CENTERS BOX NODES OUT.csv         the same at the given nodes with the fields of review_box4_fields.py (python-flint, 200 bits), all weights; writes
                                                    data/q_ball_arb_box1.csv (BOX 1, nodes 0,12), data/q_ball_arb_box1_24.csv (1, 24), data/q_ball_arb_box2p.csv (2p, 0,12),
                                                    data/q_ball_arb_box3.csv (3, 0,30,60) and data/q_ball_arb_box1p_24.csv (1p, 24): q_ball.py arb CENTERS 1 0,12 data/q_ball_arb_box1.csv ...
    q_ball.py centers CENTERS data/q_ball_centers.csv [--mutate=scale]   the distance of box1p, box3p from box1, box3 (exit 1 above 7e-17)
    q_ball.py stored KEEPDIR data/q_ball_stored.csv [--mutate=eps100]   the lemma from the norms the program stored at the 111 nodes of boxes 1 to 3 (raw I361-boxnum-mm5/keep): uses none of my fields
    q_ball.py program FOLDER BOX NODE --Jc=130 --Mc=71 --M2=101      nk_point.py's own State at one node (needs nk_box.py; about 3 minutes a weight)
CENTERS holds box1.poly.json (raw I361-modebox-mm5/first/poly_box1.json.xz), box1p, box2p, box3p (raw I89-cone-sprite/centers) and box3 (raw I361-box4-mm5/centers), unpacked.
No 80-bit longdouble is used.
mutations of check: noadd (the additive term of Z left out), eps10 (the sampled ball ten times larger than the bound's), zw (the bound of W used for Z)
"""
import csv
import json
import os
import sys
from fractions import Fraction

import numpy as np

RHO = 41 / 1024
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
SIGMAS = [round(v, 2) for v in np.arange(0.05, 0.9, 0.05)]
XS = [round(v, 2) for v in np.arange(1.05, 1.75, 0.05)]
WEIGHTS = [(0.0, 1.0)] + [(s, 1.0) for s in SIGMAS if s <= float(kw.get("sigma_max", 9))] + [(0.0, x) for x in XS]


class Ser:
    """series in u with coefficients in the harmonics |mu| <= L, scaled (a stored coefficient is f_j rho^j); products on a theta grid"""
    def __init__(s, N, L, rho=RHO):
        s.N, s.L, s.rho = N, L, rho; s.G = 1 << int(np.ceil(np.log2(4 * L + 4)))
        s.mu = np.arange(-L, L + 1); s.idx = s.mu % s.G

    def grid(s, F):
        a = np.zeros((F.shape[0], s.G), complex); a[:, s.idx] = F[:, :2 * s.L + 1]; return np.fft.ifft(a, axis=1) * s.G

    def coef(s, g):
        return np.fft.fft(g, axis=1)[:, s.idx] / s.G

    def mul(s, f, g):
        """Cauchy product in the power, the harmonics cut to L (the program's cut)"""
        a, b = s.grid(f), s.grid(g); h = np.zeros_like(a)
        for j in range(s.N + 1): h[j] = (a[:j + 1] * b[j::-1][:j + 1]).sum(0) if j else a[0] * b[0]
        return s.coef(h)

    def up(s, f):
        out = np.zeros_like(f); out[1:] = f[:-1] * s.rho; return out

    def expI(s, E):
        """c = exp(I E), I f = (1/2) int_0^u f: c_j = rho/(2j) sum_a E_a c_(j-1-a)"""
        a = s.grid(E); c = np.zeros_like(a); c[0] = 1.0
        for j in range(1, s.N + 1):
            c[j] = s.rho / (2 * j) * (a[:j] * c[j - 1::-1][:j]).sum(0); c[j] = s.grid(s.coef(c[j:j + 1]))[0]
        return s.coef(c)

    def B(s, W, w):
        j = np.arange(s.N + 1)[:, None]; b = 2 * (j + 1) / (2 * j + 2 + 1j * s.mu[None] * w) / s.rho; Z = np.zeros_like(W); Z[:-1] = b[:-1] * W[1:]; return Z

    def fields(s, Y, w, e, its=14):
        e1 = e / (1 - e); H = (1 / (1 + e1 * (2 * np.arange(s.N + 1) + 2)))[:, None]; YY = s.mul(Y, Y) / 2; E = YY.copy()
        for _ in range(its):
            c = s.expI(E); W = s.mul(c, Y); Z = s.B(W, w); P = YY + e / 2 * s.up(s.mul(Z, Z)); new = H * (P + e1 * s.up(s.mul(E, P - E)))
            if np.abs(new - E).sum() < 1e-15: E = new; break
            E = new
        c = s.expI(E); W = s.mul(c, Y); Z = s.B(W, w); P = YY + e / 2 * s.up(s.mul(Z, Z))
        return dict(Y=Y, c=c, W=W, Z=Z, G=s.mul(c, Z), E=E, P=P, e=e, e1=e1, w=w, defect=np.abs(H * (P + e1 * s.up(s.mul(E, P - E))) - E).sum())

    def norm(s, F, sigma=0.0, x=1.0, signed=True):
        """sum of |f_(j,mu)| x^j exp(sigma mu): the norm nk_point.py's State takes of the fields at the moved Y (signed), or exp(sigma |mu|) (the norm of Exact's table)"""
        w = (x ** np.arange(s.N + 1))[:, None] * np.exp(sigma * (s.mu if signed else np.abs(s.mu)))[None]; return float((np.abs(F) * w).sum())


def lemma(X, Em, z, m, t, a, r, eps, mut=None):
    """the bound of the lemma: Q(eps)/q at the center <= 1 + max(2 eps/X, A)"""
    g = np.exp(r * eps / 2); phi = m / z * eps * g / 2
    if mut == "zw": phi = (g - 1)                                    # Z grows by the factor of W
    A = g * (1 + phi) - 1 + t * eps * g * (2 + 1.5 * phi) / (1 + t * Em)
    if mut == "noadd": A = g - 1 + t * eps * g * 2 / (1 + t * Em)   # no additive term in Z
    return 1 + max(2 * eps / X, A)


def exactQ(X, Em, z, m, t, a, r, eps):
    """nk_point.py's s.q1 over the constant at the center, without the factors 1.02 and 1 + 1e-9"""
    g = np.exp(r * eps / 2); z1 = z + m * (g - 1) / r
    return (t * (X + 2 * eps + a * (z1 - z) * (z1 + z) / 2) + (1 + t * (Em + eps)) * a * z1 * m * g / 2) / (t * X + (1 + t * Em) * a * z * m / 2)


def cheb(s, K):
    t = [1.0, s]
    while len(t) < K: t.append(2 * s * t[-1] - t[-2])
    return t[:K]


class Center:
    """a stored center polynomial (rho, w, Y, Eh as Chebyshev series in s) on the box [a, b], as dense float64 arrays"""
    def __init__(s, path, a, b):
        o = json.load(open(path)); s.rho = float(Fraction(o["rho"])); s.a, s.b = Fraction(a), Fraction(b); s.w = [float(v) for v in o["w"]]
        s.Jc = max(v[0] for y in o["Y"] for v in y); s.Mc = max(abs(v[1]) for y in o["Y"] for v in y); s.N, s.L = s.Jc + 30, s.Mc + 44
        s.Y = np.zeros((len(o["Y"]), s.N + 1, 2 * s.L + 1), complex)
        for k, y in enumerate(o["Y"]):
            for v in y: s.Y[k, v[0], v[1] + s.L] = complex(v[2] + v[4], v[3] + v[5])
        s.K = len(s.w); s.ser = Ser(s.N, s.L, s.rho)

    def at(s, e):
        """(Y, w) at e"""
        c, h = (s.a + s.b) / 2, (s.b - s.a) / 2; x = float((Fraction(e) - c) / h); T = cheb(x, s.K)
        return np.tensordot(np.array(T), s.Y, 1), sum(t * v for t, v in zip(T, s.w)), x


def node(i, N):
    return Fraction(round(np.cos(np.pi * (2 * i + 1) / (2 * N)) * 2 ** 30), 2 ** 30)


def model(poly, a, b, N, i, keep):
    """the fields at node i against the norms the program stored for it"""
    C = Center(poly, a, b); e = (C.a + C.b) / 2 + (C.b - C.a) / 2 * node(i, N); Y, w, x = C.at(e); F = C.ser.fields(Y, w, float(e))
    n = json.load(open(keep))["row"]["n"]; sr = C.ser; out = []
    F["Y1"] = F["Y"] + F["e1"] * sr.up(sr.mul(F["E"], F["Y"])); F["Z1"] = F["e"] * sr.up(F["Z"] + F["e1"] * sr.up(sr.mul(F["E"], F["Z"]))); F["R1"] = F["e1"] * sr.up(F["P"] - 2 * F["E"])
    for k in ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"):
        mine, theirs = sr.norm(F[k]), float(n[k]); out.append((k, mine, theirs, mine / theirs - 1))
        print(f"{k:3s} mine {mine:.8g}  stored {theirs:.8g}  ratio-1 {mine / theirs - 1:+.2e}")
    print("defect of E", F["defect"], "e", float(e), "w", w); return out


if __name__ == "__main__" and sys.argv[1] == "model":
    a = [v for v in sys.argv[2:] if not v.startswith("--")]; model(a[0], a[1], a[2], int(a[3]), int(a[4]), a[5])


CACHE = {}


def eps_max(f, cap=1.02):
    """the largest eps with f(eps) <= cap (f increasing), by bisection on a log scale"""
    lo, hi = 1e-16, 1e3
    if f(hi) <= cap: return hi
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if f(mid) <= cap: lo = mid
        else: hi = mid
    return lo


def evaluate(D, E, Z, W, mu, e, rho, N):
    """the lemma at every weight of the program, from the arrays of P - 2E, E, Z, W (rows j, columns mu)"""
    e1 = e / (1 - e); out = []; nm = lambda F, sg, xx: float((np.abs(F) * ((xx ** np.arange(F.shape[0]))[:, None] * np.exp(sg * mu)[None])).sum())
    for sg, xx in WEIGHTS:
        X, Em, z, m = (nm(v, sg, xx) for v in (D, E, Z, W)); r = rho * xx; t = e1 * r; aa = e * r; q0 = t * X + (1 + t * Em) * aa * z * m / 2
        eps = 1e-9 if (sg, xx) == (0.0, 1.0) else 1e-2; eps = eps * (100 if mutate == "eps100" else 1)
        L = lemma(X, Em, z, m, t, aa, r, eps); Q = exactQ(X, Em, z, m, t, aa, r, eps)
        out.append(dict(sigma=sg, x=xx, X=X, Em=Em, z=z, m=m, q0=q0, eps=eps, lemma=L, exact=Q, eps_max=eps_max(lambda v: lemma(X, Em, z, m, t, aa, r, v)), eps_max_exact=eps_max(lambda v: exactQ(X, Em, z, m, t, aa, r, v)), theta=m / z))
    return out


def point(job):
    """one e: the fields once (float64, FFT: reliable for sigma up to 0.25), then the lemma at every weight"""
    poly, a, b, e, tag = job; C = CACHE.get((poly, a, b)) or CACHE.setdefault((poly, a, b), Center(poly, a, b)); Y, w, x = C.at(e); sr = C.ser; ef = float(e); F = sr.fields(Y, w, ef)
    return tag, ef, x, evaluate(F["P"] - 2 * F["E"], F["E"], F["Z"], F["W"], sr.mu, ef, C.rho, sr.N)


def point_arb(job):
    """the same from the fields of review_box4_fields.py (python-flint balls, 200 bits; written from the equations, shares no code with nk_point.py): no noise at large sigma"""
    import review_box4_fields as R
    from flint import ctx
    poly, a, b, e, tag, L, Nj = job; ctx.prec = 200; o = json.load(open(poly)); Y, w = R.center(o, a, b, e, Nj, L); fl = R.solve(Y, w, e, Fraction(41, 1024), Nj, L); ef = float(e); arr = {}
    for k in ("E", "Z", "W", "P"): arr[k], _ = R_cplx(fl[k], L, Nj)
    mu = np.arange(-L, L + 1); return tag, ef, float(w.mid()), evaluate(arr["P"] - 2 * arr["E"], arr["E"], arr["Z"], arr["W"], mu, ef, RHO, Nj)


def R_cplx(fld, L, Nj):
    out = np.zeros((Nj + 1, 2 * L + 1), complex); rad = 0.0
    for j, p in enumerate(fld[:Nj + 1]):
        for m, z in enumerate(p.coeffs()): out[j, m] = complex(float(z.real.mid()), float(z.imag.mid())); rad = max(rad, float(z.real.rad()), float(z.imag.rad()))
    return out, rad


BOXES = {"1": ("box1.poly.json", "0", "1/2000", 25), "1p": ("box1p.poly.json", "0", "1/2000", 25), "2p": ("box2p.poly.json", "1/2000", "13/10000", 25),
         "3": ("box3.poly.json", "13/10000", "21/6250", 61), "3p": ("box3p.poly.json", "13/10000", "21/6250", 61)}
HEAD = ["box", "kind", "i", "s", "e", "D", "accepted", "X_min", "theta_max", "ratio_node", "ratio_weights", "weight_of_max", "eps_max_min", "eps_max_node", "q0_max", "exact_max"]


def points(box):
    """the nodes of the box, the middle between neighbors, and the two ends, as (kind, i, s, e)"""
    name, a, b, N = BOXES[box]; a, b = Fraction(a), Fraction(b); c, h = (a + b) / 2, (b - a) / 2; xs = sorted((node(i, N), i) for i in range(N)); out = []
    for k, (x, i) in enumerate(xs):
        out.append(("node", i, x))
        if k + 1 < N: out.append(("mid", i, (x + xs[k + 1][0]) / 2))
    out += [("end", -1, Fraction(-1)), ("end", -2, Fraction(1))]
    return [(kind, i, float(x), c + h * x if (c + h * x) > 0 else Fraction(1, 10 ** 8)) for kind, i, x in out]


def summarize(box, kind, i, s, e, res):
    acc = [o for o in res if 1.02 * o["q0"] < 0.9]; n = [o for o in res if (o["sigma"], o["x"]) == (0.0, 1.0)][0]; wt = [o for o in acc if (o["sigma"], o["x"]) != (0.0, 1.0)] or acc
    top = max(wt, key=lambda o: o["lemma"]); return [box, kind, i, f"{s:.6f}", f"{float(e):.9e}", f"{2 + 1 / float(e):.2f}", len(acc), f"{min(o['X'] for o in acc):.6g}", f"{max(o['theta'] for o in acc):.5f}", f"{n['lemma']:.12f}",
            f"{top['lemma']:.9f}", f"({top['sigma']:g},{top['x']:g})", f"{min(o['eps_max'] for o in acc):.4g}", f"{n['eps_max']:.4g}", f"{max(o['q0'] for o in acc):.4g}", f"{max(o['exact'] for o in acc):.9f}"]


def run_rows(argv):
    import multiprocessing as mp
    a = [v for v in argv if not v.startswith("--")]; folder, out, boxes = a[0], a[1], a[2].split(","); jobs, meta = [], []
    for box in boxes:
        for kind, i, s, e in points(box): jobs.append((os.path.join(folder, BOXES[box][0]), BOXES[box][1], BOXES[box][2], e, (box, kind, i, s))); meta.append(box)
    rows = []
    with mp.get_context("spawn").Pool(int(kw.get("procs", 4))) as pool:
        for (box, kind, i, s), ef, x, res in pool.imap(point, jobs, chunksize=1):
            rows.append(summarize(box, kind, i, s, Fraction(ef), res)); print(rows[-1], flush=True)
    with open(out, "w", newline="") as f: w = csv.writer(f); w.writerow(HEAD); w.writerows(rows)
    worst = max(float(r[10]) for r in rows); worstn = max(float(r[9]) for r in rows); ok = worst <= 1.02 and worstn <= 1.02
    print(f"{'PASS' if ok else 'FAIL'}: {len(rows)} points; the lemma's bound is at most {worstn:.9f} at the nodes' own frame (eps 1e-9) and {worst:.9f} at the weights (eps 1e-2), 1.02 allowed"); return 0 if ok else 1


if __name__ == "__main__" and sys.argv[1] == "rows": sys.exit(run_rows([v for v in sys.argv[2:]]))


def run_program(argv):
    """the program's own State at one node of a box: the enclosed weights with E's radius, the constant on the ball and the constant used (needs nk_box.py, nk_point.py and python-flint)"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nk_box, nk_point
    a = [v for v in argv if not v.startswith("--")]; folder, name, i = a[0], a[1], int(a[2]); poly, lo, hi, N = BOXES[name]; s = nk_box.Box(Fraction(lo), Fraction(hi), int(kw.get("K", 12)), folder, 60, 31); x = nk_box.node(i, N); p = s.point(x); s.read(p)
    s.Xm = np.zeros((s.K, 1, 1)); nk_point.State.seen.clear(); s.at(p, x); p.st.derivative_fields(); ex = nk_point.Exact(p.st); rows = []
    for sg, xx in WEIGHTS:
        n0 = len(nk_point.State.seen); got = ex(sg, xx) is not None
        if got and len(nk_point.State.seen) > n0: eps, q1, q = nk_point.State.seen[-1]; rows.append((sg, xx, eps, q1 / q * 1.02, q / 1.02)); print(f"sigma {sg:g} x {xx:g}: enclosed, eps {eps:.3e}, q {q / 1.02:.5f}, rise {q1 / q * 1.02:.9f}", flush=True)
        else: print(f"sigma {sg:g} x {xx:g}: not enclosed", flush=True)
    print("largest eps", max(r[2] for r in rows), "largest rise", max(r[3] for r in rows)); return 0


if __name__ == "__main__" and sys.argv[1] == "program": sys.exit(run_program(sys.argv[2:]))


def instance(rng, N=5, L=3):
    """a random center: scaled series Y and E, e, omega, rho, and a weight, all generic (the lemma does not need E to solve anything)"""
    rho = rng.uniform(0.02, 0.09); sr = Ser(N, L, rho); dec = 0.6 ** np.arange(N + 1)[:, None] * 0.8 ** np.abs(sr.mu)[None]
    rnd = lambda: (rng.normal(size=(N + 1, 2 * L + 1)) + 1j * rng.normal(size=(N + 1, 2 * L + 1))) * dec
    Y = rnd() * rng.choice([0.5, 2.0, 8.0]); E = rnd() * rng.choice([0.2, 1.0, 5.0]); w = rng.uniform(1, 5); e = 10 ** rng.uniform(-3, -0.8)
    sg, x = [(0.0, 1.0), (0.3, 1.0), (0.0, 1.3), (0.6, 1.0), (0.0, 1.7)][rng.integers(5)]
    return sr, Y, E, w, e, sg, x


def qE(sr, Y, YY, E, w, e, sg, x):
    """the constant of nk_point.py at the field E: t |P - 2E| + (1 + t |E|) a |Z| |W| / 2, all in the weighted norm"""
    r = sr.rho * x; e1 = e / (1 - e); t, a = e1 * r, e * r; c = sr.expI(E); W = sr.mul(c, Y); Z = sr.B(W, w); P = YY + e / 2 * sr.up(sr.mul(Z, Z)); nm = lambda F: sr.norm(F, sg, x)
    X, Em, z, m = nm(P - 2 * E), nm(E), nm(Z), nm(W); return t * X + (1 + t * Em) * a * z * m / 2, (X, Em, z, m, t, a, r)


def sphere(sr, rng, eps, sg, x, shape):
    h = rng.normal(size=shape) + 1j * rng.normal(size=shape); h *= rng.exponential(size=shape) ** 2; return h * eps / sr.norm(h, sg, x)


def check(argv):
    """random centers and weights: the true rise of the constant on a sampled ball, never above the lemma's bound and nk_point.py's own bound"""
    rng = np.random.default_rng(361); worst = 0.0; tight = 0.0; bad = 0; above = 0; n = int(kw.get("n", 60)); big = 10.0 if mutate == "eps10" else 1.0
    for k in range(n):
        sr, Y, E, w, e, sg, x = instance(rng); tightcase = k % 5 == 4
        if tightcase: Y = Y * 1e-3; Y[0, sr.L] = rng.uniform(5, 12); E = E * 0                  # W almost constant, so Z is small and a change of E moves it by the whole additive term
        YY = sr.mul(Y, Y) / 2; q0, (X, Em, z, m, t, a, r) = qE(sr, Y, YY, E, w, e, sg, x)
        eps = (Em if Em > 0 else 1.0) * rng.choice([1e-3, 1e-2, 0.1, 0.5]); bound = lemma(X, Em, z, m, t, a, r, eps, mutate); sup = exactQ(X, Em, z, m, t, a, r, eps)
        h = [sphere(sr, rng, eps * big, sg, x, E.shape) for _ in range(150)]
        for ph in (1, -1, 1j, -1j):
            d = np.zeros(E.shape, complex); d[0, sr.L] = ph * eps * big; h.append(d)                 # the direction that moves Z by m eps/2
        best = max(h, key=lambda v: qE(sr, Y, YY, E + v, w, e, sg, x)[0]); bq = qE(sr, Y, YY, E + best, w, e, sg, x)[0]; step = 0.5
        for _ in range(150):
            cand = best + step * eps * big * sphere(sr, rng, 1.0, sg, x, E.shape); cand *= min(1.0, eps * big / sr.norm(cand, sg, x)); v = qE(sr, Y, YY, E + cand, w, e, sg, x)[0]
            if v > bq: best, bq = cand, v
            else: step = max(step * 0.97, 1e-3)
        rise = bq / q0; worst = max(worst, rise - 1); tight = max(tight, (rise - 1) / (bound - 1) if bound > 1 else 0)
        above += rise > bound * (1 + 1e-12)
        if rise > bound * (1 + 1e-12) or rise > sup * (1 + 1e-12) or bound < 1 or sup > bound * (1 + 1e-9): bad += 1; print(f"instance {k}: sampled rise {rise:.9f}, lemma {bound:.9f}, nk_point's {sup:.9f} (eps {eps:.3g}, theta {m / z:.2f}, sigma {sg} x {x})")
    print(f"{'PASS' if not bad else 'FAIL'}: {n} instances, {bad} with a bound violated ({above} by the sampled rise, the others by nk_point's own bound exceeding the lemma's); largest sampled rise {worst:.3e}; the sampled rise reaches {tight:.3f} of the lemma's at most"); return 0 if not bad else 1


if __name__ == "__main__" and sys.argv[1] == "check": sys.exit(check(sys.argv[2:]))


def run_arb(argv):
    """q_ball.py arb CENTERS BOX NODES OUT.csv [--L=115 --Nj=160 --procs=2]: the lemma at every weight of the program at the given nodes of a box, from the fields in python-flint balls"""
    import multiprocessing as mp
    a = [v for v in argv if not v.startswith("--")]; folder, box, nodes, out = a[0], a[1], [int(v) for v in a[2].split(",")], a[3]; name, lo, hi, N = BOXES[box]; lo, hi = Fraction(lo), Fraction(hi); c, h = (lo + hi) / 2, (hi - lo) / 2
    jobs = [(os.path.join(folder, name), lo, hi, c + h * node(i, N), (box, i), int(kw.get("L", 115)), int(kw.get("Nj", 160))) for i in nodes]; rows = []
    with mp.get_context("spawn").Pool(int(kw.get("procs", 2))) as pool:
        for (bx, i), ef, w, res in pool.imap(point_arb, jobs, chunksize=1):
            for o in res: rows.append([bx, i, f"{ef:.9e}", f"{o['sigma']:g}", f"{o['x']:g}", f"{o['X']:.6g}", f"{o['theta']:.5f}", f"{o['q0']:.5g}", f"{o['lemma']:.9f}", f"{o['exact']:.9f}", f"{o['eps_max']:.4g}"]); print(rows[-1], flush=True)
    with open(out, "w", newline="") as f: wr = csv.writer(f); wr.writerow(["box", "node", "e", "sigma", "x", "X", "theta", "q0", "lemma_at_eps", "nk_point_at_eps", "eps_max"]); wr.writerows(rows)
    return 0


if __name__ == "__main__" and sys.argv[1] == "arb": sys.exit(run_arb(sys.argv[2:]))


def run_centers(argv):
    """q_ball.py centers FOLDER OUT.csv: distance of the later centers box1p, box3p from the certified box1, box3: for every s in [-1, 1] at most the sum over the Chebyshev terms
    of the l1 distance of the scaled coefficients (the norm of A(rho)) plus that of omega"""
    a = [v for v in argv if not v.startswith("--")]; rows = []
    def load(p):
        o = json.load(open(p)); d = {}
        for k, y in enumerate(o["Y"]):
            for v in y: d[(k, v[0], v[1])] = complex(v[2] + v[4], v[3] + v[5])
        return o, d
    for x, y in (("box1", "box1p"), ("box3", "box3p")):
        ox, dx = load(os.path.join(a[0], x + ".poly.json")); oy, dy = load(os.path.join(a[0], y + ".poly.json")); keys = set(dx) | set(dy)
        dY = sum(abs(dx.get(k, 0) - dy.get(k, 0)) for k in keys) * (2.0 if mutate == "scale" else 1); dw = sum(abs(float(p) - float(q)) for p, q in zip(ox["w"], oy["w"]))
        rows.append([x, y, len(ox["w"]), len(keys), f"{dY:.3e}", f"{dw:.3e}", f"{dY + dw:.3e}", f"{max(abs(dx.get(k, 0) - dy.get(k, 0)) for k in keys):.3e}"])
        print(rows[-1])
    with open(a[1], "w", newline="") as f: w = csv.writer(f); w.writerow(["center", "other", "K", "entries", "sum_k_l1_dY", "sum_k_dw", "bound_on_sup", "max_coefficient_diff"]); w.writerows(rows)
    ok = all(float(r[6]) < 7e-17 for r in rows); print("PASS" if ok else "FAIL", "the bound on the distance of the two runs' centers over the whole box is below 7e-17 (the review's figure)"); return 0 if ok else 1


if __name__ == "__main__" and sys.argv[1] == "centers": sys.exit(run_centers(sys.argv[2:]))


def run_stored(argv):
    """q_ball.py stored KEEPDIR OUT.csv: the lemma at weight (0, 1) and eps = 1e-2 from the norms the program stored at every node of boxes 1, 2 and 3 (raw
    I361-boxnum-mm5/keep/box<b>_<i>.json, key n: raised to hold up to the neighbors): theta = |W|/|Z|, and X >= 2|E| - |P|. It uses none of my fields."""
    a = [v for v in argv if not v.startswith("--")]; rows = []; spec = {"1": ("1", 25), "2": ("2p", 25), "3": ("3", 61)}
    for b, (box, N) in spec.items():
        lo, hi = Fraction(BOXES[box][1]), Fraction(BOXES[box][2]); c, h = (lo + hi) / 2, (hi - lo) / 2
        for i in range(N):
            n = {k: float(v) for k, v in json.load(open(os.path.join(a[0], f"box{b}_{i}.json")))["row"]["n"].items()}; e = float(c + h * node(i, N)); e1 = e / (1 - e); r = RHO; t, aa = e1 * r, e * r
            X = 2 * n["E"] - n["P"]; eps = 1e-2 * (100 if mutate == "eps100" else 1); L = lemma(X, n["E"], n["Z"], n["W"], t, aa, r, eps); rows.append([b, i, f"{e:.9e}", f"{X:.5g}", f"{n['W'] / n['Z']:.5f}", f"{L:.9f}", f"{eps_max(lambda v: lemma(X, n['E'], n['Z'], n['W'], t, aa, r, v)):.4g}"])
    with open(a[1], "w", newline="") as f: w = csv.writer(f); w.writerow(["box", "node", "e", "X_lower", "theta", "lemma_at_1e-2", "eps_max"]); w.writerows(rows)
    worst = max(float(r[5]) for r in rows); ok = worst <= 1.02; print(f"{'PASS' if ok else 'FAIL'}: {len(rows)} nodes, the lemma's bound at eps 1e-2 is at most {worst:.9f}, 1.02 allowed; theta at most {max(float(r[4]) for r in rows):.4f}, the bound holds up to eps {min(float(r[6]) for r in rows):.4g}"); return 0 if ok else 1


if __name__ == "__main__" and sys.argv[1] == "stored": sys.exit(run_stored(sys.argv[2:]))
