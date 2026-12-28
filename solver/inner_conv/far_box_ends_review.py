#!/usr/bin/env python3
"""far_box_ends_review.py: a second implementation of the ends of the new box (#89, proof/A_far_box_ends_review.md)

    far_box_ends_review.py dist KINDA:PATHA[:A:B] KINDB:PATHB[:A:B] --e=1/98 --norm=l1|star --rho=1/25 [--J=90 --M=33 --J0=90 --lam=0.7999691981405367]
    far_box_ends_review.py unique                      the radii in which the zero of box 5 and of D 100 is unique (Lemma 2, uniqueness in a larger ball)
    far_box_ends_review.py kappa                       the conversions kappa between norms, tested on random and on extremal vectors
    far_box_ends_review.py sums                        S_B^2 and S_tot^2 of the l1 conversion, by Hurwitz zeta functions
    far_box_ends_review.py resid KINDA:PATHA[:A:B] --e=1/98 --rho=41/1024    |F| of a center in my own float64 solver of the map of A_all.md 6
    far_box_ends_review.py cone1 POLY.json --box=A,B --e=1/98 [--rho=41/1024]    e |c|_1^2 and e sup c^2 of the polynomial's center at one e, by plain evaluation (float64)
    far_box_ends_review.py cert POLY.json --box=A,B --points=1/98,1/123,1/173 [--rt=6e-13 --pieces=3|16 --plant=P:MU:VAL --tmp=DIR]
                                                       cone_range.py's certified e m^2 on the pieces of the author's run against my plain value at each point (code under test: cone_range.py)
    far_box_ends_review.py m33 --npz=c90_73r_90_100.npz     what the block M 33 in place of M 29 changes: kappa, the largest r_new at each end, the cone's r_t
    far_box_ends_review.py ball POLY.json --box=A,B --e=1/98 --rt=1e-6,1e-4,1e-3     my |c(x + d) - c(x)|_1 in some directions of the ball against the certificate's allowed change a
    far_box_ends_review.py check --data=DIR [--fast] [--poly=POLY.json --box=A,B] [--mutate=...]     planted checks; each mutation must exit 1 with a FAIL line

KIND is conv (conv.py's npz at the file's rho and e), nkpoly (nk_box.py's poly.json on the box A,B), nkjson (nk_point.py's saved center), as in A_far_box_ends.md 3. This
program imports nothing from far_box_ends.py, far_box_join.py or far_weighted_block_join.py. It reads data/far_weighted_join.csv, data/far_weighted_cert.csv and
data/nk_box5.json, and takes from far_weighted_cert.py only lemma9_g, lemma9_g01 and alpha_sup (the second-derivative majorant of the D 100 proof, not derived again here).
Distances are in mpmath at 60 digits (not directed rounding: the answer is repeated at 90 digits by `check`). The solver and the cone's single points are float64 numpy and scipy.
Mutations: shift, rho, kappa, weights, conj, unique, solver, cone. No 80-bit type is used (ARM Macs run it). Run from solver/inner_conv."""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
from decimal import Decimal
from fractions import Fraction

import numpy as np
from mpmath import mp, mpc, mpf

mp.dps = 60
MUT = [None]
HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def say(ok, msg):
    if not ok: FAILS.append(msg)
    print(("ok   " if ok else "FAIL ") + msg, flush=True)
    return ok


def Q(x): return mpf(x.numerator) / mpf(x.denominator)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ------------------------------------------------------------------------------------------------------------------ centers
class C:
    """Y: {(p, mu): mpc} coefficients Y_(p,mu) rho_c^p (both signs of mu), w: omega, rho_c: Fraction, the scale they are stored at"""
    def __init__(s, Y, w, rho_c): s.Y, s.w, s.rho_c = Y, w, rho_c

    def at(s, rho):
        q = Q(Fraction(rho) / s.rho_c)
        if MUT[0] == "rho": q = 1 / q
        return {k: v * q ** k[0] for k, v in s.Y.items()}


def cheb(sv, K):
    t = [Fraction(1), sv]
    while len(t) < K: t.append(2 * sv * t[-1] - t[-2])
    return [Q(x) for x in t[:K]]


def load(spec, e):
    kind, path, *box = spec.split(":"); path = os.path.expanduser(path); e = Fraction(e) if e is not None else None
    if kind == "conv":
        z = np.load(path); M, J = int(z["M"]), int(z["J"]); K = (M + 1) // 2; n = 2 * K * (J + 1); x = z["x"]; assert len(x) == n + 1
        if e is not None: assert abs(float(z["e"]) - float(e)) < 1e-15, f"{path} is at e {float(z['e'])}, not {float(e)}"
        zz = x[:n].reshape(J + 1, K, 2); Y = {}
        for p in range(J + 1):
            for i in range(K):
                a, b = float(zz[p, i, 0]), float(zz[p, i, 1]); mu = 2 * i + 1
                if MUT[0] == "conj": b = -b
                Y[p, mu] = mpc(a, b); Y[p, -mu] = mpc(a, -b)
        return C(Y, mpf(float(x[n])), Fraction(float(z["rho"])))
    o = json.load(open(path))
    if kind == "nkjson":
        Y = {(v[0], v[1]): mpc(mpf(v[2]) + mpf(v[4]), mpf(v[3]) + mpf(v[5])) for v in o["Y"]}
        return C(Y, mpf(o["omega"]), Fraction(o["rho"]))
    if kind == "nkpoly":
        a, b = Fraction(box[0]), Fraction(box[1]); assert a <= e <= b, f"e {e} outside [{a}, {b}]"
        T = cheb((2 * e - a - b) / (b - a), len(o["w"])); Y = {}
        for m, ys in enumerate(o["Y"]):
            for v in ys:
                k = (v[0], v[1]); Y[k] = Y.get(k, mpc(0)) + mpc(mpf(v[2]) + mpf(v[4]), mpf(v[3]) + mpf(v[5])) * T[m]
        return C(Y, sum((mpf(w) * T[m] for m, w in enumerate(o["w"])), mpf(0)), Fraction(o["rho"]))
    raise SystemExit(f"unknown kind {kind}")


def wt(p, mu, J0):
    e = 1 if MUT[0] == "weights" else 2
    return (1 + mpf(p + abs(mu)) / J0) ** e


def dist_l1(a, b, rho):
    A, B = a.at(rho), b.at(rho); z = mpc(0); s = sum((abs(A.get(k, z) - B.get(k, z)) for k in set(A) | set(B)), mpf(0))
    return s + abs(a.w - b.w + (mpf(10) ** -11 if MUT[0] == "shift" else 0))


def dist_star(a, b, rho, J, M, J0, lam):
    A, B = a.at(rho), b.at(rho); z = mpc(0); sb = (a.w - b.w + (mpf(10) ** -11 if MUT[0] == "shift" else 0)) ** 2; sf = mpf(0)
    for k in set(A) | set(B):
        t = abs(A.get(k, z) - B.get(k, z)) ** 2 * wt(*k, J0) ** 2
        if k[0] <= J and abs(k[1]) <= M: sb += t
        else: sf += t
    blk, rest = mp.sqrt(sb), mpf(lam) * mp.sqrt(sf)
    return max(blk, rest), blk, rest


# ------------------------------------------------------------------------------------------------------------------ the radii of uniqueness
def bisect(ok, lo, hi, n=200):
    """largest r in [lo, hi] with ok(r) (ok(lo) true, ok(hi) false), as an mpf rounded down"""
    assert ok(lo) and not ok(hi)
    for _ in range(n):
        mid = (lo + hi) / 2
        if ok(mid): lo = mid
        else: hi = mid
    return lo


def outward(s, up=True):
    """a printed decimal (nearest at its last digit) moved outward by half a unit of that digit"""
    d = Decimal(s); u = Decimal(1).scaleb(d.as_tuple().exponent); return Fraction(d + (u if up else -u) / 2)


def unique_box5(rec_path):
    """Lemma 2's uniqueness on a larger ball for box 5. C'(r') <= C (x0 - r)^2/(x0 - r')^2 for the least x0 = 0.02 of nk_point.curvature's search (derived in the review, 3)"""
    rec = json.load(open(rec_path)); Z, Cc, r = (outward(rec[k]) for k in ("Z", "C", "radius")); x0 = Fraction(2, 100)
    Zm, Cm, rm, x0m = Q(Z), Q(Cc), Q(r), Q(x0)
    if MUT[0] == "unique": return rm, rec
    return bisect(lambda rp: Zm + Cm * ((x0m - rm) / (x0m - rp)) ** 2 * rp < 1, rm, mpf("1e-9")), rec


def csvdict(path, col="quantity", val="value"):
    return {r[col]: r[val] for r in csv.DictReader(open(path))}


def G2of(lam):
    """the largest ((Y)_w + |omega|)^2 over |x|_* <= 1: max over y in [0, 1] of (sqrt(y^2 + lam^-2) + sqrt(1 - y^2))^2, by a fine grid and the two ends"""
    y = np.linspace(0, 1, 200001); return float(((np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y)) ** 2).max())


def unique_d100(data, npz):
    """Lemma 2's uniqueness for the D 100 proof, with K Z2~ at the larger ball (the majorant of far_weighted_cert, as far_weighted_block_join.quadratic uses it, written again)"""
    sys.path.insert(0, HERE); keep = sys.argv; sys.argv = sys.argv[:1]
    import far_weighted_cert as fc
    from flint import arb, ctx
    sys.argv = keep; ctx.prec = 200
    v = csvdict(os.path.join(data, "far_weighted_join.csv")); name = [r["center"] for r in csv.DictReader(open(os.path.join(data, "far_weighted_join.csv")))][0]
    cert = {(r["quantity"], r["sigma"]): r["certified_bound"] for r in csv.DictReader(open(os.path.join(data, "far_weighted_cert.csv"))) if r["center"] == name and r["J0"] == "90"}
    K = arb(cert["K_all", ""]); y0, c0, Z0, E0, P0 = (arb(cert[f"M_s({k};j=0)", "0.0"]) for k in "YcZEP")
    z = np.load(npz); n = int(z["x"].shape[0]) - 1; om = arb(float(z["x"][n]))
    assert sha(npz) == [r["center_sha256"] for r in csv.DictReader(open(os.path.join(data, "far_weighted_join.csv")))][0], "the center file is not the one of data/far_weighted_join.csv"
    r_, e, e1 = arb(1) / 25, arb(1) / 98, arb(1) / 97; ru = r_ * (1 + arb(1) / 90) ** 2; cc = (y0, c0, Z0, E0, P0, r_, e, e1, om, ru); a0 = fc.alpha_sup(e, om, 0, True); g0, g1 = fc.lemma9_g01(cc, a0)
    lam = float(v["lam"]); g2 = G2of(lam) * (1 + 1e-9); Z = float(v["Z"]) * (1 + 1e-15); ad = float(v["a_dag"]) * (1 + 1e-15)
    if MUT[0] == "unique": g2 = (1 + 1 / lam ** 2)

    def kz(rp):
        Kr = K * arb(math.sqrt(g2) * float(rp)) * (1 + arb(1e-12)); best = None
        for S in (1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 5e-3, 7e-3, 1e-2):
            S = arb(S)
            if not S > 1.05 * Kr: continue
            gS = fc.lemma9_g(S, cc, K, a0)
            if gS is None: continue
            t = K * 2 * (gS - g0 - g1 * S) / (S - Kr) ** 2; t = float(t.upper())
            best = t if best is None or t < best else best
        return best

    def ok(rp):
        k = kz(rp); return k is not None and Z + ad * k * g2 * float(rp) < 1
    r0 = float(v["radius"]); assert ok(r0), "Lemma 2's own radius does not satisfy the contraction"
    lo, hi = r0, 1e-9
    for _ in range(80):
        mid = (lo + hi) / 2
        if ok(mid): lo = mid
        else: hi = mid
    return dict(r_unique=lo, r=r0, Z=Z, lam=lam, G2=g2, KZ2_r=kz(r0), KZ2_ru=kz(lo), C_r=ad * kz(r0) * g2, C_ru=ad * kz(lo) * g2, a_dag=ad)


# ------------------------------------------------------------------------------------------------------------------ the conversions
def lattice(J, M, P=None, MU=None, sign=True):
    """the (p, mu) of the odd harmonics (both signs) with p <= P, |mu| <= MU"""
    return [(p, s * m) for p in range(P + 1) for m in range(1, MU + 1, 2) for s in ((1, -1) if sign else (1,))]


def norm_star(x, om, blk, lam, J0):
    """x: {(p, mu): complex} in the norm of the block blk = (J, M): max(sqrt(sum_B w^2 |x|^2 + om^2), lam sqrt(sum_F w^2 |x|^2)); weights as the proof's"""
    sb = om * om; sf = 0.0
    for (p, mu), v in x.items():
        t = abs(v) ** 2 * float(wt(p, mu, J0)) ** 2
        if p <= blk[0] and abs(mu) <= blk[1]: sb += t
        else: sf += t
    return max(math.sqrt(sb), lam * math.sqrt(sf))


def kappa_formula(sb_, lam_s, tb_, lam_t):
    """sup of |x|_t over |x|_s <= 1 at the same J0 and rho_t >= rho_s's: from the four cells of the lattice (in both blocks, in s only, in t only, in neither): block t holds the cells
    11, 01 and omega, far t the cells 10 and 00. cell 01 is empty iff B_t is in B_s, cell 10 iff B_s is in B_t"""
    t_in_s = tb_[0] <= sb_[0] and tb_[1] <= sb_[1]; s_in_t = sb_[0] <= tb_[0] and sb_[1] <= tb_[1]
    blk = 1 + (0 if t_in_s else 1 / lam_s ** 2); far = (0 if s_in_t else 1) + 1 / lam_s ** 2
    if MUT[0] == "kappa": return 1.0
    return max(math.sqrt(blk), lam_t * math.sqrt(far))


def extremal_star(sb_, lam_s, tb_, J0):
    """a vector with |x|_s = 1 whose |x|_t is the supremum: omega 1 in the block (no Y at all), plus Y on one coefficient of cell 01 with lam_s ||.||_w = 1 when cell 01 exists,
    and on one coefficient of cell 10 with ||.||_w = 1 together with one of cell 00 at 1/lam_s when cell 10 exists. Returns the list of the vectors to try (each with its omega)"""
    out = []
    in_s = lambda k: k[0] <= sb_[0] and abs(k[1]) <= sb_[1]; in_t = lambda k: k[0] <= tb_[0] and abs(k[1]) <= tb_[1]
    c01 = next((k for k in lattice(0, 0, 40, 41) if not in_s(k) and in_t(k)), None); c10 = next((k for k in lattice(0, 0, 40, 41) if in_s(k) and not in_t(k)), None)
    c00 = next(k for k in lattice(0, 0, 200, 201) if not in_s(k) and not in_t(k)); c11 = (0, 1)
    out.append(({c11: 0j}, 1.0))
    if c01: out.append(({c11: 0j, c01: 1 / lam_s / float(wt(*c01, J0))}, 1.0))
    if c10: out.append(({c10: 1 / float(wt(*c10, J0)), c00: 1 / lam_s / float(wt(*c00, J0))}, 0.0))
    out.append(({c00: 1 / lam_s / float(wt(*c00, J0))}, 0.0))
    return out


def l1_norm(x, om): return sum(abs(v) for v in x.values()) + abs(om)


def sums(J0, J, M, N0=4000000):
    """S_B^2 over the block and S_tot^2 over every odd harmonic of both signs, p >= 0: Sum (1 + (p + |mu|)/J0)^-4. The total by the pairs n = p + |mu|: 2 ceil(n/2) of them, and
    mpmath's Hurwitz zeta for the sum over k with n = 2k - 1 and n = 2k"""
    sb = sum((2 * (1 + mpf(p + m) / J0) ** -4 for p in range(J + 1) for m in range(1, M + 1, 2)), mpf(0))
    zeta = lambda s, q: mp.zeta(s, q)
    tot = mpf(0)
    # n = 2k - 1: 2k (J0/(J0 + 2k - 1))^4 = J0^4 2k (2k + J0 - 1)^-4; n = 2k: J0^4 2k (2k + J0)^-4; 2k (2k + b)^-4 = (2k + b)^-3 - b (2k + b)^-4
    for b in (J0 - 1, J0):
        tot += mpf(J0) ** 4 * ((zeta(3, 1 + mpf(b) / 2) / 8) - b * (zeta(4, 1 + mpf(b) / 2) / 16))
    return sb, tot


# ------------------------------------------------------------------------------------------------------------------ the map in float64
class Map:
    """A_all.md 6 at one e, on arrays f[p, mu + L] of the coefficients f_(p,mu) rho^p (so u = rho v): products by FFT, exp by a Taylor series of q/32 and five squarings"""
    def __init__(s, e, rho, NP, L, w):
        s.e, s.e1, s.rho, s.NP, s.L, s.w = e, e / (1 - e), rho, NP, L, w; s.p = np.arange(NP)[:, None]; s.mu = np.arange(-L, L + 1)[None, :]

    def mul(s, a, b):
        from scipy.signal import fftconvolve
        return fftconvolve(a, b)[:s.NP, s.L:3 * s.L + 1]

    def shift(s, f):
        g = np.zeros_like(f); g[1:] = f[:-1] * s.rho; return g

    def I(s, f):
        g = np.zeros_like(f); g[1:] = f[:-1] * s.rho / 2 / s.p[1:]; return g

    def B(s, f):
        g = np.zeros_like(f); j = s.p[:-1]; g[:-1] = f[1:] * 2 * (j + 1) / (2 * j + 2 + 1j * s.mu * s.w) / s.rho; return g

    def A(s, f): return f * (1 + s.e * (2 * s.p + 1)) / (2 * s.p + 1 + 1j * s.mu * s.w)

    def H(s, f): return f / (1 + s.e1 * (2 * s.p + 2))

    def exp(s, q):
        x = q / 32; one = np.zeros_like(q); one[0, s.L] = 1; r = one.copy(); term = one.copy()
        for k in range(1, 20): term = s.mul(term, x) / k; r = r + term
        for _ in range(5): r = s.mul(r, r)
        return r

    def fields(s, Y, iters=200, tol=1e-17):
        E = np.zeros_like(Y); Y2 = s.mul(Y, Y)
        for it in range(iters):
            c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W); P = (Y2 + s.e * s.shift(s.mul(Z, Z))) / 2
            En = s.H(P + s.e1 * s.shift(s.mul(E, P - E)))
            if np.abs(En - E).sum() < tol: E = En; break
            E = En
        c = s.exp(s.I(E)); W = s.mul(c, Y); Z = s.B(W); return dict(E=E, c=c, W=W, Z=Z)

    def residual(s, Y):
        f = s.fields(Y); G = s.mul(f["c"], f["Z"]); F = Y - s.A(G)
        if MUT[0] == "solver": F = Y - G
        return float(np.abs(F).sum()), float(abs(Y[0, s.L + 1] + Y[0, s.L - 1])), f


def to_array(c, rho, NP, L, e_unused=None):
    Y = np.zeros((NP, 2 * L + 1), complex)
    for (p, mu), v in c.at(rho).items():
        if p < NP and abs(mu) <= L: Y[p, mu + L] = complex(v)
        elif abs(complex(v)) > 1e-25: raise SystemExit(f"coefficient ({p}, {mu}) = {abs(complex(v)):.1e} is outside the solver's window {NP} x {L}")
    return Y


def cone_point(poly, box, e, rho=Fraction(41, 1024), NP=150, L=100):
    """e |c|_1^2 and e max c^2 at one e from the polynomial's center, plain evaluation. |c|_1 = sum |c_(p,mu)| rho^p; max c over u in [0, rho], theta on a grid"""
    o = json.load(open(poly)); a, b = Fraction(box[0]), Fraction(box[1]); e = Fraction(e); assert a <= e <= b
    T = [float(t) for t in cheb((2 * e - a - b) / (b - a), len(o["w"]))]
    Y = np.zeros((NP, 2 * L + 1), complex)
    for m, ys in enumerate(o["Y"]):
        for v in ys: Y[v[0], v[1] + L] += complex(v[2] + v[4], v[3] + v[5]) * T[m]
    w = sum(float(mpf(x)) * T[m] for m, x in enumerate(o["w"])); S = Map(float(e), float(rho), NP, L, w); res, ph, f = S.residual(Y)
    c = f["c"]; nc = float(np.abs(c).sum()); th = np.linspace(0, 2 * np.pi, 721)[:-1]; u = np.linspace(0, 1, 201)[:, None, None]
    if MUT[0] == "cone": nc *= 0.5
    mu = np.arange(-L, L + 1); sup = 0.0
    for uu in np.linspace(0, 1, 41):
        cp = (c * uu ** S.p[:NP]).sum(axis=0); sup = max(sup, float(np.real(np.exp(1j * np.outer(th, mu)) @ cp).max()))
    return dict(e=float(e), nc=nc, e_nc2=float(e) * nc * nc, sup_c=sup, e_sup2=float(e) * sup * sup, resid=res, phase=ph, omega=w, c0=abs(Y[0, L + 1]))


# ------------------------------------------------------------------------------------------------------------------ commands
def cmd_dist(a, b, e, norm, rho, J, M, J0, lam):
    ca, cb = load(a, e), load(b, e)
    d = dist_l1(ca, cb, rho) if norm == "l1" else dist_star(ca, cb, rho, J, M, J0, lam)
    print(f"distance in the {norm} norm at rho {rho}: {float(d[0] if isinstance(d, tuple) else d):.8e}" + (f" (block {float(d[1]):.4e}, rest {float(d[2]):.4e})" if isinstance(d, tuple) else ""))
    return d


def cmd_unique(data, npz, rec):
    r5, _ = unique_box5(rec)
    d = unique_d100(data, npz)
    print(f"box 5 (l1, rho 41/1024): unique in {float(r5):.5e}; D 100 (star): unique in {d['r_unique']:.5e}, C(r) {d['C_r']:.5e}, C(r') {d['C_ru']:.5e}, K Z2 {d['KZ2_r']:.4f} -> {d['KZ2_ru']:.4f}, G2 {d['G2']:.8f}")
    return r5, d


def cmd_kappa():
    rng = np.random.default_rng(3); J0 = 90; worst = 0.0
    cases = [("new M 29 -> old M 33", (90, 29), 0.8, (90, 33), 0.7999691981405367), ("new M 33 -> old M 33", (90, 33), 0.8, (90, 33), 0.7999691981405367), ("new M 33, lambda 0.79 -> old M 33", (90, 33), 0.79, (90, 33), 0.7999691981405367),
             ("new M 33 -> old M 29", (90, 33), 0.8, (90, 29), 0.8), ("new J 80 M 29 -> old J 90 M 33", (80, 29), 0.8, (90, 33), 0.8)]
    for name, sb_, ls, tb_, lt in cases:
        k = kappa_formula(sb_, ls, tb_, lt); best = 0.0
        for x, om in extremal_star(sb_, ls, tb_, J0):
            ns = norm_star(x, om, sb_, ls, J0); nt = norm_star(x, om, tb_, lt, J0); best = max(best, nt / ns)
        rnd = 0.0
        for _ in range(60):
            x = {k_: complex(*(rng.normal(size=2) / float(wt(*k_, J0)) * rng.random() ** 3)) for k_ in lattice(0, 0, 100, 61) if rng.random() < 0.3}; om = float(rng.normal())
            ns = norm_star(x, om, sb_, ls, J0); nt = norm_star(x, om, tb_, lt, J0); rnd = max(rnd, nt / ns)
        say(rnd <= k * (1 + 1e-12) and best >= 0.9999 * k and best <= k * (1 + 1e-12), f"kappa {name}: formula {k:.6f}, extremal vectors reach {best:.6f} ({best / k:.5f} of it), random vectors at most {rnd:.4f} ({rnd / k:.3f})")
    sb, tot = sums(J0, 90, 29); sb33, _ = sums(J0, 90, 33); P = 3000
    pp = np.arange(P + 1)[:, None]; mm = np.arange(1, P + 1, 2)[None, :]; w = (1 + (pp + mm) / J0) ** 2                      # one sign of mu, doubled below
    for M_, s_ in ((29, sb), (33, sb33)):
        lam = 0.8; inB = (pp <= 90) & (mm <= M_); k = math.sqrt(s_ + 1) + math.sqrt(tot - s_) / lam
        # the block's vector: Y_(p,mu) = w^-2 t, omega = t, t from |x_B| = 1; the far part: Y = w^-2 f with lam |Y_F|_w = 1; both signs of mu carry the same number
        sbl = float((2 * (w ** -2.0) ** 2 * w ** 2 * inB).sum()) + 1.0; sfl = float((2 * (w ** -2.0) ** 2 * w ** 2 * ~inB).sum())
        xl1 = float((2 * w ** -2.0 * inB).sum()) / math.sqrt(sbl) + 1 / math.sqrt(sbl) + float((2 * w ** -2.0 * ~inB).sum()) / (lam * math.sqrt(sfl))
        kt = math.sqrt(float((2 * w ** -2.0 * inB).sum()) + 1) + math.sqrt(float((2 * w ** -2.0 * ~inB).sum())) / lam
        say(abs(xl1 - kt) < 1e-9 * kt and xl1 <= k * (1 + 1e-12) and xl1 >= 0.99 * k, f"kappa to l1, block M {M_}, lambda {lam}: formula {k:.5f} (S_B^2 {float(s_):.4f}); the vector Y = w^-2 on both parts (to p, |mu| 3000) reaches {xl1:.5f} = {xl1 / k:.4f} of it")
    return 0


def cmd_sums():
    sb, tot = sums(90, 90, 33); sb29, _ = sums(90, 90, 29)
    print(f"S_B^2 (J 90, M 33) {float(sb):.6f}; S_B^2 (M 29) {float(sb29):.6f}; S_tot^2 {float(tot):.6f}")
    return sb, tot


def check(data, fast, poly=None, box=None):
    d = lambda n: os.path.join(os.path.expanduser(data), n)
    n73, n73r = d("c90_73_90_100.npz"), d("c90_73r_90_100.npz"); lam = 0.7999691981405367; rho = Fraction(1, 25)
    a = b = load("conv:" + n73r, "1/98")
    z = dist_star(a, b, rho, 90, 33, 90, lam)[0]; say(z == 0 and mp.mpf(z) == 0, f"c90_73r against itself in the star norm: {float(z):.1e}")
    ds = dist_star(load("conv:" + n73, "1/98"), b, rho, 90, 33, 90, lam); say(4.60e-13 < ds[0] < 4.67e-13, f"c90_73 against c90_73r, star norm of D 100: {float(ds[0]):.4e} (block {float(ds[1]):.3e}, rest {float(ds[2]):.3e}); the note says 4.636e-13")
    kk = kappa_formula((90, 29), 0.8, (90, 33), lam); say(abs(kk - 1.6008) < 5e-4, f"kappa new M 29 -> old M 33 {kk:.5f} (1.6008)")
    k33 = kappa_formula((90, 33), 0.8, (90, 33), lam); say(abs(k33 - 1.0) < 1e-12, f"kappa new M 33 -> old M 33 {k33:.6f} (1)")
    sb, tot = sums(90, 90, 33); say(abs(sb - 550.066) < 1e-3 and abs(tot - 1364.913) < 2e-3, f"S_B^2 {float(sb):.4f} (550.066), S_tot^2 {float(tot):.4f} (1364.913): an own sum by zeta functions")
    r5, rec = unique_box5(os.path.join(HERE, "data", "nk_box5.json"))
    say(abs(r5 / mpf("4.1431e-12") - 1) < 2e-4, f"box 5 unique in {float(r5):.5e} (the note: 4.1431e-12)")
    u = unique_d100(os.path.join(HERE, "data"), n73r); say(abs(u["r_unique"] / 7.6074e-14 - 1) < 2e-3, f"D 100 unique in {u['r_unique']:.5e} (the note: 7.6074e-14); C(r) {u['C_r']:.5e}, C(r') {u['C_ru']:.5e}")
    # the box 5 polynomial: its omega at the two ends is the record's Delta
    p5 = d("box5_poly.json")
    for e_, D_, want, tol in ("1/173", 175, 1.702296195606, 4.68e-13), ("1/198", 200, 1.695088752462, 4.72e-13):
        c = load(f"nkpoly:{p5}:1/198:1/173", e_); De = 2 * mp.pi / c.w; say(abs(De - want) < tol, f"box 5 polynomial at e = {e_} (D {D_}): Delta {mp.nstr(De, 15)}, the record {want} +- {tol}")
    c1, c0_ = load(f"nkpoly:{p5}:1/198:1/173", "1/173"), load(f"nkpoly:{p5}:1/198:1/173", "1/198")
    say(abs(c1.w - c0_.w) > 1e-3, "the two ends of box 5's polynomial differ (omega), so a reversed [-1, 1] would be seen")
    if not fast:
        c4 = load(f"nkpoly:{d('box4_poly.json')}:21/6250:1/198", "1/198"); c5 = load(f"nkpoly:{p5}:1/198:1/173", "1/198"); x = dist_l1(c4, c5, Fraction(41, 1024))
        say(4.0e-25 < x < 4.3e-25, f"box 4 against box 5 at e = 1/198, l1 at rho 41/1024: {float(x):.5e} (stored 4.12e-25)")
        c5.w += 1  # fault: omega one apart
        say(dist_l1(c4, c5, Fraction(41, 1024)) > 0.5, "the same with omega moved by 1 is seen")
    # the same map? my solver on the proof's own centers
    S = lambda c, e, rho_: Map(float(Fraction(e)), float(rho_), 150, 100, float(c.w))
    for lab, spec, e_, lim in (("c90_73r (D 100 proof's center)", "conv:" + n73r, "1/98", 5e-12), ("box 5 polynomial at 1/173", f"nkpoly:{p5}:1/198:1/173", "1/173", 5e-12)):
        c = load(spec, e_); Y = to_array(c, Fraction(41, 1024), 150, 100); res, ph, _ = S(c, e_, Fraction(41, 1024)).residual(Y)
        say(res < lim, f"|F(x)|_1 of {lab} in my solver at rho 41/1024: {res:.2e} (phase {ph:.1e}); the limit {lim:.0e}")
    c = load("conv:" + n73r, "1/98"); Y = to_array(c, Fraction(41, 1024), 150, 100); Sv = Map(1 / 98, 41 / 1024, 150, 100, float(c.w))
    bad = Map(1 / 98, 41 / 1024, 150, 100, float(c.w) * 1.0000001); r2 = bad.residual(Y)[0]; say(r2 > 1e-8, f"the same center with omega 1e-7 away: |F| {r2:.2e} (a wrong omega is seen)")
    bad = Map(1 / 100, 41 / 1024, 150, 100, float(c.w)); r3 = bad.residual(Y)[0]; say(r3 > 1e-6, f"the same center at e = 1/100 in place of 1/98: |F| {r3:.2e} (a wrong e is seen)")
    if poly:
        pl = cone_point(poly, box, "1/98"); ref = float(csvdict(os.path.join(HERE, "data", "far_weighted_join.csv"))["cone"])
        say(abs(pl["e_nc2"] / ref - 1) < 0.01, f"e |c|_1^2 at D 100 from the stand-in polynomial {pl['e_nc2']:.6f} (l1 at rho 41/1024) against the D 100 proof's own {ref:.6f} (l1 at 1/25, data/far_weighted_join.csv): within 1%")
        say(abs(pl["c0"] - 2.743) < 0.01 and pl["resid"] < 1e-9, f"|Y(0, 1)| {pl['c0']:.4f} (the note: 2.743 at D 100) and |F| of the polynomial's center {pl['resid']:.1e} in my solver")
    print("exit", 1 if FAILS else 0)
    return 1 if FAILS else 0


def cmd_ball(poly, box, e, radii, tmp):
    """the change of c inside the ball: my float64 solver's |c(x + d) - c(x)|_1 in four directions of |d|_1 + |d omega| = r against the certificate's allowed change a(r) (cone_range.certify_interval
    on the narrow piece [e (1 - 1/4096), e], the rows of A_finite_D_review.md 3; code under test: cone_range.py, c_change_89.py)"""
    import multiprocessing as mpmod
    keep = sys.argv; sys.argv = sys.argv[:1]; import cone_range as cr; sys.argv = keep
    o = json.load(open(poly)); lo, hi = (Fraction(v) for v in box); e = Fraction(e); NP, L = 150, 100
    T = [float(t) for t in cheb((2 * e - lo - hi) / (hi - lo), len(o["w"]))]; Y = np.zeros((NP, 2 * L + 1), complex)
    for m, ys in enumerate(o["Y"]):
        for v in ys: Y[v[0], v[1] + L] += complex(v[2] + v[4], v[3] + v[5]) * T[m]
    w = sum(float(mpf(x)) * T[m] for m, x in enumerate(o["w"])); S = Map(float(e), 41 / 1024, NP, L, w); c0 = S.fields(Y)["c"]; rng = np.random.default_rng(5)
    out = []
    for r in radii:
        a_cert = None
        with mpmod.get_context("spawn").Pool(1, initializer=cr.worker_init, initargs=({"c": poly},)) as pool:
            R = pool.apply(cr.interval_job, (("c", e * (1 - Fraction(1, 4096)), e, lo, hi, Fraction(r), 100, 64, None, False),))
        a_cert = float(R["a"]) if "a" in R else None; row = dict(r=r, a=a_cert)
        for name in ("Y(0,+-1) real", "omega", "Y(0,1) imaginary", "random, all coefficients to p 20", "one coefficient at p 3, mu 71"):
            dY = np.zeros_like(Y); dw = 0.0
            if name.startswith("Y(0,+-1)"): dY[0, L + 1] = r / 2; dY[0, L - 1] = r / 2
            elif name == "omega": dw = r
            elif name.startswith("Y(0,1) im"): dY[0, L + 1] = 1j * r / 2; dY[0, L - 1] = -1j * r / 2
            elif name.startswith("random"):
                for p in range(21):
                    for mu in range(-75, 76, 2): dY[p, L + mu] = complex(*rng.normal(size=2)) * (1 / (1 + p + abs(mu)))
                dY *= r / 2 / np.abs(dY).sum()
            else: dY[3, L + 71] = r / 2; dY[3, L - 71] = r / 2
            S2 = Map(float(e), 41 / 1024, NP, L, w + dw); c1 = S2.fields(Y + dY)["c"]; row[name] = float(np.abs(c1 - c0).sum())
        out.append(row)
        print(f"r_t {r:.1e}: certified allowed |dc|_1 a = {a_cert:.4e}; my |dc|_1: " + ", ".join(f"{k} {v:.3e}" for k, v in row.items() if k not in ("r", "a")), flush=True)
        say(a_cert is not None and all(v <= a_cert for k, v in row.items() if k not in ("r", "a")), f"r_t {r:.1e}: every direction's change of c is below the certified a (largest {max(v for k, v in row.items() if k not in ('r', 'a')):.3e} of {a_cert:.3e})")
    print("exit", 1 if FAILS else 0); return 1 if FAILS else 0


def cmd_m33(data, npz):
    """what the block M 33 in place of M 29 changes at the two ends and in the cone's r_t (J 90, J0 90): kappa of both joins, the largest r_new each end allows for a given distance, the cone's kappa_l1"""
    lam_o = 0.7999691981405367; d = unique_d100(data, npz); r5, _ = unique_box5(os.path.join(data, "nk_box5.json")); r5 = float(r5); sb29, tot = sums(90, 90, 29); sb33, _ = sums(90, 90, 33)
    print(f"D 100 end (star norm of D 100, unique in {d['r_unique']:.5e}), distance 0: block M, lambda_new -> kappa_new_to_old, largest r_new, rule (b) of A_far_box.md 5.6 (r_old/kappa, r_old {d['r']:.5e})")
    for M_ in (29, 33):
        for lam in (0.8, 0.79, 0.75):
            k = kappa_formula((90, M_), lam, (90, 33), lam_o); print(f"   M {M_}, lambda {lam}: kappa {k:.5f}, r_new <= {d['r_unique'] / k:.4e}, rule (b) {d['r'] / k:.4e}")
    print(f"1/173 end (l1 at 41/1024, box 5 unique in {r5:.5e}), distance 3.17e-14 (the test center): kappa_l1 and the largest r_new, and the cone's r_t = kappa_l1 r_new at r_new 2e-15 and 1e-14")
    for M_, s_ in ((29, sb29), (33, sb33)):
        k = math.sqrt(float(s_) + 1) + math.sqrt(float(tot - s_)) / 0.8; print(f"   M {M_}, lambda 0.8: kappa_l1 {k:.5f}, r_new <= {(r5 - 3.17e-14) / k:.4e}; r_t {k * 2e-15:.5e} and {k * 1e-14:.5e}")
    return 0


def cmd_ballscan(poly, box, e, r, pmax=4, mumax=11):
    """the largest |c(x + d) - c(x)|_1 / r over single coefficients d (Y_(p,+-mu) = r/2 in the real or the imaginary direction, p <= 4, odd mu <= 11) and over omega, at one e: the worst slope of c in the ball
    among those directions, against the certificate's a / r"""
    o = json.load(open(poly)); lo, hi = (Fraction(v) for v in box); e = Fraction(e); NP, L = 110, 80
    T = [float(t) for t in cheb((2 * e - lo - hi) / (hi - lo), len(o["w"]))]; Y = np.zeros((NP, 2 * L + 1), complex)
    for m, ys in enumerate(o["Y"]):
        for v in ys:
            if v[0] < NP and abs(v[1]) <= L: Y[v[0], v[1] + L] += complex(v[2] + v[4], v[3] + v[5]) * T[m]
    w = sum(float(mpf(x)) * T[m] for m, x in enumerate(o["w"])); S = Map(float(e), 41 / 1024, NP, L, w); c0 = S.fields(Y, tol=1e-13)["c"]; best = (0.0, None)
    for p in range(pmax + 1):
        for mu in range(1, mumax + 1, 2):
            for ph in (1, 1j):
                dY = np.zeros_like(Y); dY[p, L + mu] = ph * r / 2; dY[p, L - mu] = np.conj(ph) * r / 2
                v = float(np.abs(S.fields(Y + dY, tol=1e-13)["c"] - c0).sum()) / r
                if v > best[0]: best = (v, (p, mu, ph))
    print(f"largest slope |dc|_1 / r over single coefficients p <= {pmax}, odd mu <= {mumax}, both phases: {best[0]:.4f} at {best[1]} (r {r:.0e}); the certificate allows 4.7 (a = 4.72e-04 at r_t 1e-4)")
    return 0 if best[0] < 4.7 else 1


def pieces_of(lo, hi, n):
    """the pieces of the author's runs: n = 16 equal ones, or n = 3: the lower half and the upper half cut in two"""
    if n == 16: return [(lo + (hi - lo) * i / 16, lo + (hi - lo) * (i + 1) / 16) for i in range(16)]
    mid = (lo + hi) / 2; q = (mid + hi) / 2; return [(lo, mid), (mid, q), (q, hi)]


def plant_tail(poly, out, spec):
    """the polynomial with one more coefficient Y_(p, mu) rho^p = val (and its mirror -mu) in term 0: p, mu beyond the cone program's window when p > 100 or |mu| > 64 (a planted fault: not a center)"""
    p, mu, val = spec.split(":"); o = json.load(open(poly))
    assert not any(v[0] == int(p) and abs(v[1]) == abs(int(mu)) for y in o["Y"] for v in y), f"({p}, +-{mu}) is already in the polynomial: cone_range.read_poly keeps the last of two entries, my solver adds them"
    o["Y"][0] += [[int(p), int(mu), float(val), 0.0, 0.0, 0.0], [int(p), -int(mu), float(val), 0.0, 0.0, 0.0]]; json.dump(o, open(out, "w")); return out


def cmd_cert(poly, box, points, rt, n, N, L, procs, plant, tmp):
    import multiprocessing as mpmod
    keep = sys.argv; sys.argv = sys.argv[:1]; import cone_range as cr; sys.argv = keep
    if plant: poly = plant_tail(poly, os.path.join(tmp, "planted_poly.json"), plant)
    lo, hi = (Fraction(v) for v in box.split(","))
    with mpmod.get_context("spawn").Pool(procs, initializer=cr.worker_init, initargs=({"c": poly},)) as pool:
        res = pool.map(cr.interval_job, [("c", a, b, lo, hi, Fraction(rt), N, L, None, False) for a, b in pieces_of(lo, hi, n)], chunksize=1)
    bad = 0
    for R in res: print(f"piece [{float(R['lo']):.7f}, {float(R['hi']):.7f}]: " + (f"ok {R['ok']}, nc {float(R['nc']):.7f}, m {float(R['m']):.7f}, e m^2 {float(R['cone']):.7f}" if "cone" in R else f"does not close ({R.get('why')})"))
    for e in points.split(","):
        pl = cone_point(poly, (lo, hi), e, NP=300 if plant else 150, L=160 if plant else 100); hit = [R for R in res if R["lo"] <= Fraction(e) <= R["hi"] and "cone" in R]
        for R in hit:
            ok = pl["e_nc2"] <= float(R["cone"]) and pl["nc"] <= float(R["nc"]) * (1 + 1e-9)
            bad += not say(ok, f"e = {e} (D {float(2 + 1 / Fraction(e)):.2f}): plain e |c|_1^2 {pl['e_nc2']:.7f} (|c|_1 {pl['nc']:.7f}, max c {pl['sup_c']:.5f}) <= certified e m^2 {float(R['cone']):.7f} on [{float(R['lo']):.6f}, {float(R['hi']):.6f}] (nc {float(R['nc']):.7f}); ratio {float(R['cone']) / pl['e_nc2']:.4f}")
        if not hit: bad += not say(False, f"e = {e}: no piece closes there")
    print("exit", 1 if bad else 0); return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("args", nargs="*"); ap.add_argument("--e"); ap.add_argument("--norm", default="l1"); ap.add_argument("--rho", default="41/1024")
    ap.add_argument("--J", type=int, default=90); ap.add_argument("--M", type=int, default=33); ap.add_argument("--J0", type=int, default=90); ap.add_argument("--lam", type=float, default=0.7999691981405367)
    ap.add_argument("--box"); ap.add_argument("--data"); ap.add_argument("--fast", action="store_true"); ap.add_argument("--mutate"); ap.add_argument("--npz")
    ap.add_argument("--points", default="1/98,1/123,1/173"); ap.add_argument("--rt", default="6e-13"); ap.add_argument("--pieces", type=int, default=3); ap.add_argument("--plant"); ap.add_argument("--tmp", default="/tmp")
    ap.add_argument("--poly"); ap.add_argument("--pmax", type=int, default=4); ap.add_argument("--mumax", type=int, default=11); ap.add_argument("--N", type=int, default=100); ap.add_argument("--L", type=int, default=64); ap.add_argument("--procs", type=int, default=3); a = ap.parse_intermixed_args(); MUT[0] = a.mutate
    if a.mutate not in (None, "shift", "rho", "kappa", "weights", "conj", "unique", "solver", "cone"): print("unknown mutation", a.mutate); return 2
    dd = os.path.join(HERE, "data")
    if a.cmd == "dist": cmd_dist(a.args[0], a.args[1], a.e, a.norm, Fraction(a.rho), a.J, a.M, a.J0, a.lam); return 0
    if a.cmd == "unique": cmd_unique(dd, a.npz, os.path.join(dd, "nk_box5.json")); return 0
    if a.cmd == "kappa": cmd_kappa(); print("exit", 1 if FAILS else 0); return 1 if FAILS else 0
    if a.cmd == "sums": cmd_sums(); return 0
    if a.cmd == "resid":
        c = load(a.args[0], a.e); rho = Fraction(a.rho); Y = to_array(c, rho, 150, 100); res, ph, _ = Map(float(Fraction(a.e)), float(rho), 150, 100, float(c.w)).residual(Y); print(f"|F|_1 {res:.4e}, phase {ph:.2e}"); return 0
    if a.cmd == "cone1":
        r = cone_point(a.args[0], a.box.split(","), a.e, Fraction(a.rho)); print(json.dumps(r)); return 0
    if a.cmd == "cert": return cmd_cert(a.args[0], a.box, a.points, a.rt, a.pieces, a.N, a.L, a.procs, a.plant, a.tmp)
    if a.cmd == "m33": return cmd_m33(dd, a.npz)
    if a.cmd == "ballscan": return cmd_ballscan(a.args[0], a.box.split(","), a.e, float(a.rt), a.pmax, a.mumax)
    if a.cmd == "ball": return cmd_ball(a.args[0], a.box.split(","), a.e, [float(v) for v in a.rt.split(",")], a.tmp)
    if a.cmd == "check": return check(a.data, a.fast, a.poly, a.box.split(",") if a.box else None)
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
