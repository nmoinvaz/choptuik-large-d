#!/usr/bin/env python3
"""c_change_89.py: the change of the field c from the centre to the solution, and the cone condition e m^2 < rho (#89).

    c_change_89.py CENTRE.json.gz BOX_RECORD.json [NKPOINT_CENTRE.json] [--r=R] [--planted] [--mutate=NAME]
    c_change_89.py --selftest [--mutate=NAME]

The solution x = (Y, w) is real and lies within r of the centre x0 in the norm |dY| + |dw| (|f| = sum |f(p,mu)| rho^p).  With
the norms of the centre's fields (nY, nZ, nE, nP, nc, and mY = sum |mu||Y|) and the record's tails eps_all, the changes
z = |dZ|, p = |dP|, e = |dE|, a = |dc| within r of the centre satisfy, by the equations of proof/A_all_box_second.md section 1,
    Z = B(cY):             z <= (a (nY + r) + nc r)/rho + r/(2 rho) (mc nY + nc mY)
    P = (Y^2 + e u Z^2)/2: p <= (r (2 nY + r) + e rho z (2 nZ + z))/2
    E = D[P + e1 u E (P - E)], |D| <= 1:   e <= p (1 + e1 rho nE) + e1 rho e (nP + p + 2 nE) + e1 rho e^2
    c = exp(I E), I = (1/2) int:           a <= nc expm1(rho e/2)
|B| <= 1/rho for real w, and B - B0 has the multiplier |mu| |dw| / 2 at most.  mc = |mu c| is the norm of the derivative of c
along the shift of theta, the direction h = i mu Y of norm mY, so the column bound of that direction bounds it (the same
estimate as proof/A_all_box_second.md Lemma 3, redone here in the norms above); no tail of c in harmonics is needed.

A vector v = (a, z, p, e) is verified when every row evaluated at v is strictly below v, in python-flint balls.  The rows grow
with each argument, and the true changes along the segment from the centre to the solution are continuous and start at 0, so
at a first touching of a component of v the row for it would be strictly below v: they never touch, and the true changes
within r stay below v.  Then m = sup |c| <= nc + a, and the cone condition is e (nc + a)^2 < rho.  Floats only propose v.
The changes along the segment are finite and continuous because E exists for every point of the ball (the row "grow" of
nk_box_second.py).  The solution lies within the record's r_min of the centre and is the only one within r_max, so the
bound at r_max holds for it with room.

--selftest and --planted compare float64 fields (an FFT solver that shares nothing with the programs of the review) at made
centres and at perturbed points against the verified bounds, which must stay above the actual changes.  Each made centre is
built so that one term is the largest: the nc r term of dZ (yc), dZ in dP (loop), the exponential of dc (exp) and the
|mu| dw term of dZ (w).  Controls, each exiting 1: --mutate=noyc, noloop, noexp and now drop that term (noexp takes
a = nc rho e/4), small takes every bound 30 times smaller, r10 takes r 1e12 times larger and cone multiplies nc by 3 (these
two act on the certificate of the record).  Exit 0 when the cone holds and every check holds, 1 otherwise."""
import argparse
import gzip
import json
import math
import sys
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpq

FIELDS = ("Y", "c", "E", "Z")
MUTATIONS = ("r10", "cone", "small", "strict", "strict_r", "noyc", "noloop", "noexp", "now")


def exact(x):
    """an arb that holds x: a float, an int or a Fraction (to the working precision)"""
    if isinstance(x, Fraction): return arb(fmpq(x.numerator, x.denominator))
    return x if isinstance(x, arb) else arb(x)


def fl(x):
    return float(x.upper())


def centre_norms(path):
    """upper bounds (arb) of the norms of the stored integer arrays of a centre at one e, and of their |mu| weighted norms"""
    d = json.loads(gzip.open(path, "rt").read())
    assert len(d["w"]) == 1, "degree 0 centre only"
    one = arb(2) ** d["S"]
    out = {"rho": Fraction(*d["rho"]), "w": arb(int(d["w"][0])) / one}
    for k in FIELDS:
        re_, im_ = d[k]
        re_, im_ = np.array(re_[0], dtype=object), np.array(im_[0], dtype=object)
        n = re_.shape[1]
        mus = np.arange(-(n - 1), n, 2)
        tot, mu_tot = arb(0), arb(0)
        for i, (xr, xi) in enumerate(zip(re_.flat, im_.flat)):
            if not xr and not xi: continue
            v = ((arb(int(xr)) / one) ** 2 + (arb(int(xi)) / one) ** 2).sqrt()
            tot += v
            mu_tot += abs(int(mus[i % n])) * v
        out[k], out["mu" + k] = tot.upper(), mu_tot.upper()
    return out


def norms(e, rho, cn, eps):
    """the norms of the true fields at the centre: the stored arrays plus the record's tails (Lemma 1 of the box program)"""
    e, rho = exact(e), exact(rho)
    nY, nZ = cn["Y"], cn["Z"] + exact(eps["Z"])
    n = dict(e=e, rho=rho, e1=e / (1 - e), nY=nY, nZ=nZ, nE=cn["E"] + exact(eps["E"]), nc=cn["c"] + exact(eps["c"]),
             mY=cn["muY"])
    n["nP"] = (nY * nY + e * rho * nZ * nZ) / 2
    return n


def column_c(n, eta):
    """an upper bound of |dc| for a direction (h, 0) of norm eta: dP = Y h + e u Z dZ, dZ = B(dc Y + c h), dc = c I dE,
    dE = D[(1 + e1 u E) dP + e1 u (P - 2E) dE]"""
    e, rho, e1, nY, nZ, nE, nP, nc = (n[k] for k in ("e", "rho", "e1", "nY", "nZ", "nE", "nP", "nc"))
    k = 1 + e1 * rho * nE
    g = k * e * nZ * nc * nY * rho / 2 + e1 * rho * (nP + 2 * nE)
    if not g < 1: raise SystemExit(f"the column bound does not close: g = {g}")
    return rho / 2 * nc * (k * eta * (nY + e * nZ * nc) / (1 - g))


def rows(w, r, n, mc, mut=None):
    """the four bounds at w = (a, z, p, e)"""
    a, z, p, ee = w
    e, rho, e1, nY, nZ, nE, nP, nc, mY = (n[k] for k in ("e", "rho", "e1", "nY", "nZ", "nE", "nP", "nc", "mY"))
    wterm = arb(0) if mut == "now" else r / (2 * rho) * (mc * nY + nc * mY)
    z2 = (a * (nY + r) + (arb(0) if mut == "noyc" else nc * r)) / rho + wterm
    p2 = (r * (2 * nY + r) + (arb(0) if mut == "noloop" else e * rho * z * (2 * nZ + z))) / 2
    e2 = p * (1 + e1 * rho * nE) + e1 * rho * ee * (nP + p + 2 * nE) + e1 * rho * ee * ee
    a2 = nc * (ee * rho / 4 if mut == "noexp" else (rho * ee / 2).expm1())
    return a2, z2, p2, e2


def fixed(r, n, mc, mut=None):
    """the float-like iteration of the rows from 0 up to a fixed point at r, kept in balls (upper ends); None if it diverges"""
    w = tuple(arb(0) for _ in range(4))
    tol = 1 + exact(1e-13)
    for _ in range(2000):
        t = tuple(x.upper() for x in rows(w, r, n, mc, mut))
        if not all(x < 1e30 for x in t): return None
        done = all(t[i] <= w[i] * tol for i in range(4))
        w = t
        if done: return w
    return None


def strictly_below(v, r, n, mc, mut=None):
    """the rows at v if every one is strictly below v, else None"""
    t = rows(v, r / 100 if mut == "strict_r" else r, n, mc, mut)
    return t if mut == "strict" or all(t[i] < v[i] for i in range(4)) else None


def verified(r, n, mc, mut=None):
    """(v, largest row/v) with every row at v strictly below v, or None: v is a fixed point at a slightly larger radius, with
    a raised a and e (their rows have no radius in them); the strict check at the true r is the certificate"""
    r = exact(r)
    for dl in (1e-9, 1e-6, 1e-3, 1e-1):
        w = fixed(r * (1 + exact(dl)), n, mc, mut)
        if w is None: return None
        for eta in (dl * 1e-3, dl * 1e-2, dl * 1e-1):
            v = (w[0] * (1 + 2 * exact(eta)), w[1], w[2], w[3] * (1 + exact(eta)))
            t = strictly_below(v, r, n, mc, mut)
            if t is not None:
                return v, max(fl(t[i] / v[i]) for i in range(4))
    return None


def certify(e, rho, cn, eps, r, mut=None):
    """the verified bounds and the cone condition for a solution within r of the centre; None when nothing closes"""
    n = norms(e, rho, cn, eps)
    if mut == "cone": n["nc"] = n["nc"] * 3
    mc = column_c(n, n["mY"])
    res = verified(r, n, mc, mut)
    if res is None: return None
    (a, z, p, ee), margin = res
    if mut == "small": a, z, p, ee = (x * exact(0.03) for x in (a, z, p, ee))
    m = n["nc"] + a
    cone = n["e"] * m * m
    return dict(a=a, z=z, p=p, eps=ee, mc=mc, nc=n["nc"], m=m.upper(), cone=cone.upper(), rho=n["rho"], margin=margin,
                ok=bool(cone < n["rho"]), n=n)


def reach(e, rho, cn, eps, r, mut=None):
    """the largest radius, by bisection, at which the cone condition is still verified"""
    lo, hi = r, exact(1.0)
    for _ in range(60):
        mid = exact(math.sqrt(fl(lo) * fl(hi)))
        c = certify(e, rho, cn, eps, mid, mut)
        if c and c["ok"]: lo = mid
        else: hi = mid
    return lo


def make_fields(rho, e, P, L):
    """the fields of the equations of section 1 in float64, powers 0..P and harmonics -L..L, by FFT convolution"""
    e1 = e / (1 - e)
    pw = np.arange(P + 1)[:, None]
    mu = np.arange(-L, L + 1)[None, :]

    def conv(a, b):
        fs = (2 * P + 1, 4 * L + 1)
        r = np.fft.ifft2(np.fft.fft2(a, fs) * np.fft.fft2(b, fs))
        return r[:P + 1, L:3 * L + 1]

    def ushift(a): out = np.zeros_like(a); out[1:] = rho * a[:-1]; return out
    def ihalf(a): out = np.zeros_like(a); out[1:] = rho * a[:-1] / (2 * (pw[:-1] + 1)); return out
    def Dop(a): return a / (1 + e1 * (2 * pw + 2))
    def Bop(a, w): out = np.zeros_like(a); out[:-1] = 2 * (pw[:-1] + 1) / (2 * pw[:-1] + 2 + 1j * mu * w) * a[1:] / rho; return out
    def Aop(a, w): return (1 + e * (2 * pw + 1)) / (2 * pw + 1 + 1j * mu * w) * a

    def expo(q):
        out = np.zeros_like(q); out[0, L] = 1; term = out.copy()
        for k in range(1, 40): term = conv(term, q) / k; out = out + term
        return out

    def fields(Y, w):
        E = conv(Y, Y) / 2
        for _ in range(P + 20):
            c = expo(ihalf(E)); Z = Bop(conv(c, Y), w)
            Pf = (conv(Y, Y) + e * ushift(conv(Z, Z))) / 2
            En = Dop(Pf + e1 * ushift(conv(E, Pf - E)))
            dif = np.abs(En - E).sum(); E = En
            if dif < 1e-17: break
        c = expo(ihalf(E)); Z = Bop(conv(c, Y), w); Pf = (conv(Y, Y) + e * ushift(conv(Z, Z))) / 2
        return dict(c=c, E=E, Z=Z, P=Pf, res=np.abs(Y - Aop(conv(c, Z), w)).sum())
    return fields


def planted_case(name, Y0, w0, e, rho, perts, rs, L, mut):
    """float64 fields at a centre and at points within r of it (each pert is (tag, dY, dw), scaled to norm r), against the
    verified bounds at the norms of the float64 fields of the centre"""
    P = Y0.shape[0] - 1
    fields = make_fields(rho, e, P, L)
    f0 = fields(Y0, w0)
    nrm = lambda a: float(np.abs(a).sum())
    mu = np.abs(np.arange(-L, L + 1))[None, :]
    up = lambda x: exact(x * (1 + 1e-9))
    cn = dict(Y=up(nrm(Y0)), Z=up(nrm(f0["Z"])), E=up(nrm(f0["E"])), c=up(nrm(f0["c"])), muY=up(float((np.abs(Y0) * mu).sum())))
    n = norms(e, rho, cn, dict(Z=0.0, E=0.0, c=0.0))
    mc = column_c(n, n["mY"])
    mc_act = float((np.abs(f0["c"]) * mu).sum())
    print(f"planted {name}: e {e:g} rho {rho:g} w {w0:g}; |Y| {nrm(Y0):.5f} |c| {nrm(f0['c']):.5f} |E| {nrm(f0['E']):.5f}"
          f" |Z| {nrm(f0['Z']):.5f}; |mu c| {mc_act:.3e} against its column bound {fl(mc):.3e}")
    ok = mc_act <= fl(mc)
    worst = 0.0
    for r in rs:
        res = verified(r, n, mc, mut)
        if res is None:
            print("  the loop does not close")
            return False
        for i in range(4):
            half = tuple(x / 2 if k == i else x for k, x in enumerate(res[0]))
            if strictly_below(half, exact(r), n, mc, mut) is not None:
                print(f"  r {r:.0e}: the vector with entry {'azpe'[i]} halved is not refused")
                ok = False
        v = tuple(fl(x) * (0.03 if mut == "small" else 1.0) for x in res[0])
        for tag, y, dw in perts:
            s = r / max(nrm(y) + abs(dw), 1e-300)
            f1 = fields(Y0 + y * s, w0 + dw * s)
            act = [nrm(f1[k] - f0[k]) for k in ("c", "Z", "P", "E")]
            ratio = [act[0] / v[0], act[1] / v[1], act[2] / v[2], act[3] / v[3]]
            worst = max(worst, *ratio)
            print(f"  r {r:.0e} {tag:6s} actual/bound: c {ratio[0]:.4f}  Z {ratio[1]:.4f}  P {ratio[2]:.4f}  E {ratio[3]:.4f}")
            ok = ok and max(ratio) <= 1
    print(f"planted {name}: largest actual/bound {worst:.4f} (must be <= 1): {'ok' if ok else 'FAILS'}")
    return ok


def made(P, L, entries):
    Y = np.zeros((P + 1, 2 * L + 1), complex)
    for (p, m), v in entries.items(): Y[p, L + m] = v
    return Y


def selftest(mut):
    P, L = 12, 30
    rs = (1e-4, 1e-3)
    pert = lambda p, m: ("p%d" % p, made(P, L, {(p, m): 1.0}), 0.0)
    cases = [
        ("yc", 0.01, 0.04, 0.1, made(P, L, {(0, 1): 0.03, (0, -1): 0.03}), [pert(1, 1)]),
        ("loop", 0.45, 0.04, 0.1, made(P, L, {(1, 1): 0.3}), [pert(1, 1)]),
        ("exp", 1e-3, 0.04, 0.1, made(P, L, {(0, 1): 1.0}), [pert(0, 1)]),
        ("w", 0.01, 0.04, 0.01, made(P, L, {(1, 21): 0.3}), [("omega", made(P, L, {}), 1.0)]),
    ]
    ok = True
    for name, e, rho, w0, Y0, perts in cases:
        ok = planted_case(name, Y0, w0, e, rho, perts, rs, L, mut) and ok
    return ok


def planted(nkp, e, rho, r_list, mut):
    """the same at the nk_point centre of the record's D, at random, low, omega and high perturbations"""
    P, L = 40, 120
    d = json.load(open(nkp))
    g = float(rho / Fraction(d["rho"]))
    Y0 = np.zeros((P + 1, 2 * L + 1), complex)
    for v in d["Y"]:
        if v[0] <= P and abs(v[1]) <= L: Y0[v[0], v[1] + L] = complex(v[2] + v[4], v[3] + v[5]) * g ** v[0]
    rng = np.random.default_rng(89)
    odd = [m for m in range(-L, L + 1) if m % 2]
    perts = []
    for tag in ("random", "low", "omega", "high"):
        y = np.zeros_like(Y0); dw = 0.0
        if tag == "random":
            for _ in range(400): y[rng.integers(0, 12), L + rng.choice(odd[len(odd) // 2 - 30:len(odd) // 2 + 30])] = rng.normal() + 1j * rng.normal()
        elif tag == "low": y[0, L + 1] = 1; y[0, L - 1] = 1j
        elif tag == "high": y[1, L + 3] = 1
        else: dw = 1.0
        perts.append((tag, y, dw))
    return planted_case("the record's centre", Y0, float(d["omega"]), float(e), float(rho), perts, r_list, L, mut)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--r", type=float)
    ap.add_argument("--planted", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", choices=MUTATIONS)
    cfg = ap.parse_args()
    ctx.prec = 256
    mut = cfg.mutate
    if cfg.selftest:
        ok = selftest(mut)
        print("selftest:", "ok" if ok else "FAILS")
        return 0 if ok else 1
    cen_path, rec_path, *rest = cfg.files
    cn = centre_norms(cen_path)
    rec = json.load(open(rec_path))
    e, rho, eps = Fraction(rec["amin"]), Fraction(rec["rho"]), rec["eps_all"]
    assert Fraction(rec["bmax"]) == e and cn["rho"] == rho
    r = exact(cfg.r if cfg.r else rec["rmax"]) * (10 ** 12 if mut == "r10" else 1)
    c = certify(e, rho, cn, eps, r, mut)
    if c is None:
        print("the loop does not close at this r")
        return 1
    n = c["n"]
    print(f"e {float(e):.9g} rho {float(rho):.9g}; centre norms |Y| {fl(cn['Y']):.6f} |c| {fl(cn['c']):.6f} |Z| {fl(cn['Z']):.6f} "
          f"|E| {fl(cn['E']):.6f}; tails c {eps['c']:.2e} Z {eps['Z']:.2e} E {eps['E']:.2e}")
    print(f"r {fl(r):.3e} (the record's r_max {rec['rmax']:.3e}): a = |dc| <= {fl(c['a']):.3e}, |dZ| <= {fl(c['z']):.3e}, "
          f"|dP| <= {fl(c['p']):.3e}, |dE| <= {fl(c['eps']):.3e}; largest row/vector {c['margin']:.6f} (below 1: verified)")
    wpart = r / (2 * n["rho"]) * (c["mc"] * n["nY"] + n["nc"] * n["mY"])
    print(f"|mu c| <= {fl(c['mc']):.4f} (column bound along the theta shift); the mu-weighted part of dZ is {fl(wpart):.2e}")
    print(f"m <= |c| <= {fl(c['m']):.9f}; e m^2 <= {fl(c['cone']):.6e} against rho {float(rho):.6f}: "
          f"{'e m^2 < rho' if c['ok'] else 'FAILS'} (slack factor {float(rho) / fl(c['cone']):.2f})")
    rr = reach(e, rho, cn, eps, r, mut)
    print(f"the rows keep the cone condition up to r = {fl(rr):.3e} ({fl(rr) / fl(r):.1e} times the record's r_max, which is the only radius used)")
    ok = c["ok"]
    if cfg.planted:
        ok = planted(rest[0], e, rho, (1e-8, 1e-5, 1e-3), mut) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
