#!/usr/bin/env python3
"""third_review.py: an independent review of the third solution's certificate (proof/A_all_third_review.md).  Own code: it reads the
center's JSON and the records and does not use nk_second.py or third_361_run.py, except `program`, which calls nk_second.Bounds to
write the bounds it uses for single columns.  Needs python-flint (0.9.0), mpmath, numpy.  Every number it prints comes from the files.

  chain CENTRE.json RECORD.json [--quoted=DELTA,ERR] [--fres=FRES.npz] [--mutate=Z|Y0|kappa]
      the theorem the run proves: my K(r) (a sum over the ordered pairs of the factors of A c B c Y and Y Y c) against the program's
      formula, Z < 1 and injectivity, p(r) < 0 in exact fractions on a grid and its roots, the radius of the original problem (with --fres
      the l1 norm of F_c), Delta = 2 pi / omega with its error against the quoted text.  Exit 0 when it closes and the quoted Delta covers.
      --mutate=Z raises Z to 1.0001, Y0 multiplies Y0 by 30, kappa takes kappa_f as the direction size and kappa_o as the row weight in K.
      Each must exit 1.  Run it on the records of the two controls too: no radius, exit 1
  fresidual CENTRE.json OUT.npz [--prec=450] [--record=nk_third.json] [--mutate=coef]
      F(center) in ball arithmetic, by rows (fmpz_poly / acb_poly in the harmonic); the modulus of every entry rounded up to a float.
      Prints the l1 norms by region and the outside part of Y0 (rows outside the block, weights 1, kappa_o, kappa_f); with --record it
      exits 1 when that part is above the record's Y0.  --mutate=coef moves one coefficient of Y by 1e-20 and must exit 1
  y0 FRES.npz V.npz RECORD.json
      the rest of Y0, the block rows times v of `inverse`'s v.npz (needs the inverse's column sums, which is why it is a separate step);
      exit 1 when Y0 is above the record's
  settings CENTRE.json RECORD.json [--mutate=kappa]
      the four far classes from the center by my own sums, against the record, and each lemma's condition at Jw 130, Mw 1000, block
      (101, 103, 102).  Exit 1 on a difference above 1e-6 or a failed condition; --mutate=kappa swaps kappa_o and kappa_f in them
  program CENTRE.json OUTDIR [--v=V.npz]
      runs nk_second.Bounds on a small block (20, 21, 20) with its inverse (Jw 60, Mw 400) and on the real block with v = 0 (rows
      outside the block only, Jw 130, Mw 1000), and saves the per-column bounds to OUTDIR/small.npz and big.npz.  With --v=V.npz (`inverse`'s
      v.npz) it does the real block only, with that v, into big_v.npz.  Needs no 80-bit long double (nothing here uses one)
  columns CENTRE.json OUTDIR --which=small|big [--v=V.npz] [--prec=200] [--first=N] [--out=F.json] [--mutate=bound]
      columns outside the block: DG e in ball arithmetic and the same with every operand its modulus (my path sum), against the
      program's bound for that column.  For `small` the inverse's v is in small.npz and the whole weighted column is compared; for `big`
      the rows outside the block (the block rows need v: pass --v=V.npz of `inverse`).  Exit 1 when a column is above its bound or the path
      sum differs from the program's by more than 1e-6.  --mutate=bound halves the first window column's bound: must exit 1"""
import hashlib
import json
import math
import sys
from fractions import Fraction

import mpmath as mp


def read_centre(path):
    d = json.load(open(path)); S = d["S"]; one = 2 ** S
    g = lambda k: [[int(x) for x in row] for row in d[k]]
    return dict(S=S, rho=Fraction(*d["rho"]), Yre=g("Yre"), Yim=g("Yim"), cre=g("cre"), cim=g("cim"), w=Fraction(int(d["w"]), one), one=one)


def l1_up(re, im, one):
    """upper bound of sum |z| for z = (re + i im)/one, each modulus rounded up in integers"""
    t = 0
    for rr, ri in zip(re, im):
        for x, y in zip(rr, ri):
            v = x * x + y * y; q = math.isqrt(v); t += q + (q * q < v)
    return Fraction(t, one)


def Kmine(r, Yn, cn, w, rho, kmin, kmax):
    """sup of |D^2 G| over the ball, by a sum over ordered pairs of the factors A, c, B, c, Y of G_Y (and Y, Y, c of G_c);
    a factor given a direction of its own type contributes the size of that direction (c: 1/kmin, Y: 1, omega: a derivative of A or B)"""
    g = 1 / (1 - r / w)
    A0, A1, A2 = g, g * g / w, 2 * g ** 3 / w ** 2
    B0, B1, B2 = g / rho, g * g / (rho * w), 2 * g ** 3 / (rho * w ** 2)
    cm, Ym = cn + r / kmin, Yn + r
    full = dict(A=A0, B=B0, c1=cm, c2=cm, Y=Ym)
    dirn = dict(A=A1, B=B1, c1=1 / kmin, c2=1 / kmin, Y=Fraction(1))
    names = list(full); tot = Fraction(0)
    for i in names:
        for k in names:
            if i == k: continue
            t = dirn[i] * dirn[k]
            for n in names:
                if n not in (i, k): t *= full[n]
            tot += t
    tot += A2 * B0 * cm * cm * Ym + B2 * A0 * cm * cm * Ym
    dY = {"Y1": Ym, "Y2": Ym, "c": cm}; dd = {"Y1": Fraction(1), "Y2": Fraction(1), "c": 1 / kmin}; nm = list(dY); tc = Fraction(0)
    for i in nm:
        for k in nm:
            if i == k: continue
            t = dd[i] * dd[k]
            for n in nm:
                if n not in (i, k): t *= dY[n]
            tc += t
    return tot + kmax * rho / 4 * tc


def chain(centre, record, mutate=None):
    mp.mp.dps = 60; c = read_centre(centre); rec = json.load(open(record)); raw = open(centre, "rb").read()
    rho, w, one = c["rho"], c["w"], c["one"]
    if mutate == "center": c["Yre"][5][c["Yre"][5].index(next(x for x in c["Yre"][5] if x))] += int(1e-20 * one)
    Yn, cn = l1_up(c["Yre"], c["Yim"], one), l1_up(c["cre"], c["cim"], one)
    ks = [Fraction(x) for x in rec["kappa"]]
    kmin, kmax = min(ks), max(ks)
    if mutate == "kappa": kmin, kmax = ks[2], ks[1]            # kappa_o and kappa_f in each other's role: the direction size and the row weight
    Z, Y0, A = Fraction(rec["Z"]["Z"]), Fraction(rec["Y0"]), Fraction(rec["Aop"])
    if mutate == "Z": Z = Fraction(10001, 10000)
    if mutate == "Y0": Y0 *= 30
    up = 1 + Fraction(1, 10 ** 9)
    p = lambda r: A * Kmine(r, Yn, cn, w, rho, kmin, kmax) * up * r * r - (1 - Z) * r + Y0 * up
    print(f"center sha256 {hashlib.sha256(raw).hexdigest()[:16]}  record's {rec.get('center_sha256', '-')[:16]}")
    def Kprog(r):
        """the program's Kbound / close's K, transcribed: kappa = min, kM = max of the three, 4 a b c/k + ..."""
        k_, kM = min(float(x) for x in rec["kappa"]), max(float(x) for x in rec["kappa"]); rr = Fraction(r); g = 1 / (1 - rr / w)
        a, b, a1, b1, a2, b2 = g, g / rho, g * g / w, g * g / (rho * w), 2 * g ** 3 / w ** 2, 2 * g ** 3 / (rho * w ** 2); Ym, cm = Yn + rr, cn + rr / Fraction(k_)
        KY = 4 * a * b * cm / Fraction(k_) + 2 * a * b * Ym / Fraction(k_) ** 2 + 2 * (a1 * b + a * b1) * cm ** 2 + 4 * (a1 * b + a * b1) * cm * Ym / Fraction(k_) + (a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym
        return KY + Fraction(kM) * rho / 4 * (2 * cm + 4 * Ym / Fraction(k_))
    worstK = max(abs(Kmine(Fraction(r), Yn, cn, w, rho, kmin, kmax) / Kprog(r) - 1) for r in (0, 1e-24, 1e-22, 1e-12, 1e-4, 0.01))
    print(f"my K against the program's formula, r from 0 to 0.01: largest relative difference {float(worstK):.2e} {'ok' if worstK < 1e-12 else 'FAIL'}")
    if worstK >= 1e-12: print("DOES NOT CLOSE: K differs"); return 1
    print(f"|Y| <= {float(Yn):.8f}  |c| <= {float(cn):.8f}  omega {float(w):.15f}  rho {rho}  kappa {[float(k) for k in ks]}")
    K0 = Kmine(Fraction(0), Yn, cn, w, rho, kmin, kmax)
    print(f"K(0) {float(K0):.4f}  Z {float(Z):.6f}  Y0 {float(Y0):.4e}  |A| {float(A):.4e}")
    if Z < 1: print(f"margin: |A| K Y0 may grow by a factor {float((1 - Z) ** 2 / (4 * A * K0 * Y0)):.2f} before p(r) < 0 fails at r -> 0 (Y0 alone: the limit {float((1 - Z) ** 2 / (4 * A * K0)):.3e}); Z may grow by {float(1 - Z):.4f}")
    ok = Z < 1
    grid = [Fraction(10.0 ** (-k / 40)) for k in range(80, 1400)]
    good = [r for r in grid if p(r) < 0] if Z < 1 else []
    if not good:
        print("no radius with p(r) < 0 on the grid 10^(-k/40), k = 80 .. 1399"); print("DOES NOT CLOSE"); return 1
    rmin_r, rmax_r = min(good), max(good)
    if "rmin" in rec: rmin_r, rmax_r = Fraction(rec["rmin"]), Fraction(rec["rmax"])
    for name, r in (("rmin", rmin_r), ("rmax", rmax_r)):
        v = p(r); print(f"p({name} = {float(r):.5e}) = {float(v):.4e}  {'<0' if v < 0 else 'NOT < 0'}"); ok &= v < 0
    a, b = Fraction(0), rmin_r                      # p(0) = Y0 > 0, p(rmin) < 0: the first root lies between
    for _ in range(80):
        m = (a + b) / 2
        if p(m) < 0: b = m
        else: a = m
    r1 = b; a, b = rmax_r, min(w / 2, rmax_r * 1000)
    while p(b) < 0 and b < w / 2: b *= 10
    for _ in range(80):
        m = (a + b) / 2
        if p(m) < 0: a = m
        else: b = m
    r2 = a
    print(f"p < 0 on [{float(r1):.4e}, {float(r2):.4e}] (roots by bisection; the record: " + (f"[{float(Fraction(rec['rmin'])):.4e}, {float(Fraction(rec['rmax'])):.4e}])" if "rmin" in rec else "no radii)"))
    fres = [x for x in sys.argv if x.startswith("--fres=")]
    if fres:
        import numpy as np
        z = np.load(fres[0][7:]); Fc1 = mp.mpf(float(z["Fc"].sum())) * (1 + mp.mpf(10) ** -9)
        Ym, cM, rh, km = mp.mpf(Yn.numerator) / Yn.denominator, mp.mpf(cn.numerator) / cn.denominator, mp.mpf(rho.numerator) / rho.denominator, mp.mpf(kmax.numerator) / kmax.denominator
        def need(x):
            e = mp.e ** (rh * (Ym + x) ** 2 / 4)
            return x * (1 + km * e * rh / 4 * (2 * Ym + x) * cM) + e * km * Fc1
        for name, r in (("rmin", rmin_r), ("rmax", rmax_r), ("root", r2)):
            lo_, hi_ = mp.mpf(0), mp.mpf(r.numerator) / r.denominator
            for _ in range(200):
                m = (lo_ + hi_) / 2
                if need(m) <= mp.mpf(r.numerator) / r.denominator: lo_ = m
                else: hi_ = m
            print(f"original problem: a zero within {mp.nstr(lo_, 5)} of the center (|Y - Ybar|_1 + |omega - omegabar|) is a zero of F in the ball of radius {name} = {float(r):.5e}"
                  f"  (|F_c|_1 {mp.nstr(Fc1, 4)}, e^(rho|Y|^2/4) {mp.nstr(mp.e ** (rh * Ym ** 2 / 4), 5)}; ratio {mp.nstr(lo_ / (mp.mpf(r.numerator) / r.denominator), 4)})")
    print(f"A is injective: Z < 1 gives A dagger DF invertible on l1, so A dagger is onto, so the square block A_B is onto and invertible: {'yes' if Z < 1 else 'NO'}")
    wl, wh = w - rmin_r, w + rmin_r
    D = 2 * mp.pi / mp.mpf(w.numerator) * w.denominator; Dl, Dh = 2 * mp.pi / mp.mpf(wh.numerator) * wh.denominator, 2 * mp.pi / mp.mpf(wl.numerator) * wl.denominator
    rad = max(D - Dl, Dh - D)
    qs = [x for x in sys.argv if x.startswith("--quoted=")]; qv = qs[0][9:].split(",") if qs else ["1.38529861768146314533910544", "5.2e-25"]
    printed = mp.mpf(qv[0]); quoted = mp.mpf(qv[1])
    cover = max(Dh - printed, printed - Dl)
    print(f"Delta in [{mp.nstr(Dl, 28)}, {mp.nstr(Dh, 28)}]; midpoint {mp.nstr(D, 28)}; radius {mp.nstr(rad, 4)}")
    print(f"printed {qv[0]}: farthest end {mp.nstr(cover, 4)} away; quoted +- {qv[1]}: {'covers' if cover <= quoted else 'DOES NOT COVER'}")
    ok &= cover <= quoted
    print("CLOSES" if ok else "DOES NOT CLOSE"); return 0 if ok else 1


def fresidual(centre, out, prec=450, blk=(101, 103, 102), kappa=(5.0, 6.0, 16.0), mutate=None, record=None):
    """F(center) in ball arithmetic by rows: F_Y = Y - A(c B(c Y)), F_c = c - 1 - C(Y^2 c)/4, every entry's modulus rounded up
    to a float (upper bounds, not midpoints).  Rows are fmpz_poly / acb_poly in the harmonic, so no 2D packing as nk_second.py.
    Saves FY (rows 0 .. J2-1, harmonics -H .. H), Fc likewise, and the weighted sum of what lies outside the block"""
    import time
    import numpy as np
    from flint import acb, acb_poly, arb, ctx, fmpz_poly
    t0 = time.time(); ctx.prec = prec; c = read_centre(centre); S, rho, one = c["S"], c["rho"], c["one"]
    J, W = len(c["Yre"]), len(c["Yre"][0]); M = (W - 1) // 2
    if mutate == "coef": c["Yre"][120][M + 3] += int(1e-20 * one)                  # outside the block rows
    if mutate == "coefblock": c["Yre"][5][M + 3] += int(1e-20 * one)                # inside them: only a v-weighted sum sees it
    Y = [(fmpz_poly(c["Yre"][j]), fmpz_poly(c["Yim"][j])) for j in range(J)]; C = [(fmpz_poly(c["cre"][j]), fmpz_poly(c["cim"][j])) for j in range(J)]

    def conv(a, b, rows):
        out = []
        for k in range(rows):
            r, i = fmpz_poly([]), fmpz_poly([])
            for x in range(max(0, k - len(b) + 1), min(k, len(a) - 1) + 1):
                (p, q), (u, v) = a[x], b[k - x]; r += p * u - q * v; i += p * v + q * u
            out.append((r, i))
        return out
    P1 = conv(C, Y, 2 * J - 1); print(f"P1 {time.time() - t0:.0f} s", flush=True)
    Y2 = conv(Y, Y, 2 * J - 1); print(f"Y2 {time.time() - t0:.0f} s", flush=True)
    Y2c = conv(Y2, C, 3 * J - 2); print(f"Y2c {time.time() - t0:.0f} s", flush=True)
    H1, H3 = 2 * M, 3 * M                                                    # P1's and Y2c's harmonics
    w = arb(int(json.load(open(centre))["w"])) * arb(2) ** (-S); rho_a = arb(rho.numerator) / rho.denominator
    two = lambda n: arb(2) ** (-n)

    def to_acb(p, sc, M_):
        cf = [(arb(int(x)) * sc) for x in p[0].coeffs()]; cg = [(arb(int(x)) * sc) for x in p[1].coeffs()]
        n = 2 * M_ + 1; cf += [arb(0)] * (n - len(cf)); cg += [arb(0)] * (n - len(cg))
        return acb_poly([acb(x, y) for x, y in zip(cf, cg)])
    Zr = []
    for i in range(1, len(P1)):                                              # B(P1): row i -> row i - 1, factor 2i/(2i + i mu w)/rho
        pa = to_acb(P1[i], two(2 * S), H1)
        Zr.append(acb_poly([x * (acb(2 * i) / acb(2 * i, (m - H1) * w) / rho_a) for m, x in enumerate(pa.coeffs() + [acb(0)] * (2 * H1 + 1 - len(pa.coeffs())))]))
    print(f"Z {time.time() - t0:.0f} s", flush=True)
    Cb = [to_acb(C[a], two(S), M) for a in range(J)]; Yb = [to_acb(Y[a], two(S), M) for a in range(J)]
    JY, HY = len(Zr) + J - 1, H1 + M
    FY = np.zeros((JY, 2 * HY + 1)); up = lambda z: float(abs(z).upper()) * (1 + 1e-15)
    for r in range(JY):
        acc = acb_poly([])
        for a in range(max(0, r - len(Zr) + 1), min(r, J - 1) + 1): acc = acc + Cb[a] * Zr[r - a]
        cf = acc.coeffs(); cf += [acb(0)] * (2 * HY + 1 - len(cf))
        for m in range(2 * HY + 1):
            mu = m - HY; val = -cf[m] / acb(2 * r + 1, mu * w)
            if r < J and abs(mu) <= M: val = val + acb(Yb[r].coeffs()[mu + M] if mu + M < len(Yb[r].coeffs()) else acb(0))
            FY[r, m] = up(val)
        if r % 50 == 0: print(f"F_Y row {r} {time.time() - t0:.0f} s", flush=True)
    JC, HC = len(Y2c) + 1, H3
    Fc = np.zeros((JC, 2 * HC + 1))
    for p in range(JC):
        cp = acb_poly([]) if p == 0 else to_acb(Y2c[p - 1], two(3 * S), H3) * (acb(1) * rho_a / (4 * p))
        cf = cp.coeffs(); cf += [acb(0)] * (2 * HC + 1 - len(cf)); cb = Cb[p].coeffs() if p < J else []
        for m in range(2 * HC + 1):
            nu = m - HC; val = -cf[m]
            if p < J and abs(nu) <= M and nu + M < len(cb): val = val + cb[nu + M]
            if p == 0 and nu == 0: val = val - 1
            Fc[p, m] = up(val)
    print(f"F_c {time.time() - t0:.0f} s", flush=True)
    np.savez(out, FY=FY, Fc=Fc, HY=HY, HC=HC, blk=np.array(blk), kappa=np.array(kappa))
    return report_f(FY, Fc, HY, HC, blk, kappa, record)


class Cen:
    """the center as exact rows: Y, c (fmpz_poly pairs), their products, and acb rows for the columns of DG"""

    def __init__(s, path, prec=200):
        from flint import acb, acb_poly, arb, ctx, fmpz_poly
        ctx.prec = prec; s.prec = prec; d = read_centre(path); s.S, s.rho, s.one = d["S"], d["rho"], d["one"]; s.d = d
        s.w = arb(int(json.load(open(path))["w"])) * arb(2) ** (-s.S); s.rho_a = arb(s.rho.numerator) / s.rho.denominator
        s.J, W = len(d["Yre"]), len(d["Yre"][0]); s.M = (W - 1) // 2
        q = arb(2) ** (-s.S)
        rowc = lambda re, im: acb_poly([acb(arb(a) * q, arb(b) * q) for a, b in zip(re, im)])
        s.c = [rowc(d["cre"][j], d["cim"][j]) for j in range(s.J)]; s.Y = [rowc(d["Yre"][j], d["Yim"][j]) for j in range(s.J)]
        s.cabs = [acb_poly([acb(abs(x)) for x in r.coeffs()]) for r in s.c]; s.Yabs = [acb_poly([acb(abs(x)) for x in r.coeffs()]) for r in s.Y]
        s.P1 = s.Z = s.Y2 = None

    def products(s):
        """P1 = cY, Z = B(P1), Y2 = Y Y as acb rows with offset 2M (conv of acb rows of exact integers is exact below 'prec' bits)"""
        from flint import acb, acb_poly
        s.P1 = [acb_poly([]) for _ in range(2 * s.J - 1)]; s.Y2 = [acb_poly([]) for _ in range(2 * s.J - 1)]
        for a in range(s.J):
            for b in range(s.J): s.P1[a + b] = s.P1[a + b] + s.c[a] * s.Y[b]; s.Y2[a + b] = s.Y2[a + b] + s.Y[a] * s.Y[b]
        s.Z = [s.beta_row(i, s.P1[i], 2 * s.M) for i in range(1, len(s.P1))]

    def beta_row(s, i, row, off, absval=False):
        """row i of a table (coefficient k is harmonic k - off) times beta(i, mu) = 2i / (2i + i mu w) / rho"""
        from flint import acb, acb_poly
        cf = row.coeffs()
        f = lambda m: acb(2 * i) / acb(2 * i, m * s.w) / s.rho_a
        if absval: f = lambda m: abs(acb(2 * i) / acb(2 * i, m * s.w) / s.rho_a)
        return acb_poly([x * f(k - off) for k, x in enumerate(cf)])

    def alpha(s, j, mu, absval=False):
        from flint import acb
        a = 1 / acb(2 * j + 1, mu * s.w)
        return abs(a) if absval else a


def to_floats(rows, off, scale=1.0):
    """dict row -> (|coefficient| upper bounds as floats, offset)"""
    out = {}
    for r, (poly, o) in rows.items():
        cf = poly.coeffs(); out[r] = ([float(abs(x).upper()) * (1 + 1e-15) for x in cf], o)
    return out


def column(cn, kind, j0, m0, absval=False, rmax=None):
    """DG e at the unit vector (kind, j0, m0): {'Y': {row: (poly, offset)}, 'c': ...}; absval replaces every operand by its modulus"""
    from flint import acb, acb_poly
    C = cn.cabs if absval else cn.c; Y = cn.Yabs if absval else cn.Y; M = cn.M; J = cn.J; w = cn.w
    P1, Z, Y2 = cn.P1, cn.Z, cn.Y2
    if absval:
        ab = lambda poly: acb_poly([acb(abs(x)) for x in poly.coeffs()])
        P1 = [ab(x) for x in P1]; Y2 = [ab(x) for x in Y2]; Z = [cn.beta_row(i + 1, P1[i + 1], 2 * M, True) for i in range(len(P1) - 1)]

    def lowerB(rows):
        """rows: {r: (poly, off)} -> B: row r to r - 1"""
        return {r - 1: (cn.beta_row(r, p, o, absval), o) for r, (p, o) in rows.items() if r >= 1}

    def times_c(rows):
        out = {}
        for r, (p, o) in rows.items():
            for a in range(J if rmax is None else min(J, rmax - r + 1)): out.setdefault(r + a, []).append(((C[a] * p), M + o))
        res = {}
        for r, lst in out.items():
            # offsets equal inside one call (all rows of `rows` share the offset)
            acc = acb_poly([])
            for q, _ in lst: acc = acc + q
            res[r] = (acc, lst[0][1])
        return res

    def alphaA(rows):
        out = {}
        for r, (p, o) in rows.items():
            out[r] = (acb_poly([x * cn.alpha(r, k - o, absval) for k, x in enumerate(p.coeffs())]), o)
        return out

    def shifted(table, off):
        """a table of rows (list of polys, offset off) moved to row j0 + r, harmonic + m0"""
        return {j0 + r: (p, off - m0) for r, p in enumerate(table) if len(p.coeffs()) and (rmax is None or j0 + r <= rmax + 1)}

    def Crows(table, off, fac):
        """c rows of fac C(table e): row r + 1 gets rho / (r + 1)"""
        out = {}
        for r, (p, o) in shifted(table, off).items():
            out[r + 1] = (acb_poly([x * (fac * cn.rho_a / (r + 1)) for x in p.coeffs()]), o)
        return out
    if kind == "Y":
        inner = lowerB(shifted(C, M))
        dY = alphaA(times_c(inner)); dc = Crows(P1, 2 * M, acb(0.5))
    else:
        t1 = alphaA(shifted(Z, 2 * M)); inner = lowerB(shifted(Y, M)); t2 = alphaA(times_c(inner))
        dY = {}
        for r in set(t1) | set(t2):
            a = t1.get(r); b = t2.get(r)
            if a and b:
                (pa, oa), (pb, ob) = a, b
                assert oa == ob, "offsets of the two terms differ"
                dY[r] = (pa + pb, oa)
            else: dY[r] = a or b
        dc = Crows(Y2, 2 * M, acb(0.25))
    if rmax is not None: dY = {r: x for r, x in dY.items() if r <= rmax}; dc = {r: x for r, x in dc.items() if r <= rmax}
    return dY, dc


def omega_column(cn, rmax):
    """DG e_omega on the rows <= rmax: dalpha P2 + alpha c B'(P): {row: (poly, offset)}; B' = -i mu beta / (2 j' + i mu w)"""
    from flint import acb, acb_poly
    M, J = cn.M, cn.J; w = cn.w
    P2 = {}
    for r in range(len(cn.Z)):
        if r > rmax: break
        for a in range(min(J, rmax - r + 1)):
            P2.setdefault(r + a, acb_poly([])); P2[r + a] = P2[r + a] + cn.c[a] * cn.Z[r]
    Zp = {}
    for r in range(0, rmax + 1):
        i = r + 1; cf = cn.P1[i].coeffs() if i < len(cn.P1) else []
        Zp[r] = acb_poly([x * (-acb(0, 1) * (k - 2 * M) * acb(2 * i) / acb(2 * i, (k - 2 * M) * w) / cn.rho_a / acb(2 * i, (k - 2 * M) * w)) for k, x in enumerate(cf)])
    out = {}
    cZp = {}
    for r, p in Zp.items():
        for a in range(min(J, rmax - r + 1)): cZp.setdefault(r + a, acb_poly([])); cZp[r + a] = cZp[r + a] + cn.c[a] * p
    for r in range(rmax + 1):
        t = acb_poly([x * (-acb(0, 1) * (k - 3 * M) * cn.alpha(r, k - 3 * M) ** 2) for k, x in enumerate(P2.get(r, acb_poly([])).coeffs())])
        u = acb_poly([x * cn.alpha(r, k - 3 * M) for k, x in enumerate(cZp.get(r, acb_poly([])).coeffs())])
        out[r] = (t + u, 3 * M)
    return out


def weighted(dY, dc, blk, kappa, j0, kind, v=None):
    """(tail, block part unweighted, block part with v, largest block entry) of the weighted column norm / weight of the unit vector"""
    JB, MB, NB = blk; kb, ko, kf = kappa; tail = 0.0; blockraw = 0.0; blockv = 0.0; big = 0.0
    kc = 1.0 if kind == "Y" else (kb if j0 <= JB and False else (ko if j0 <= JB else kf))
    for r, (cf, o) in to_floats(dY, 0).items():
        for k, x in enumerate(cf):
            mu = k - o
            if x == 0: continue
            if r <= JB and abs(mu) <= MB:
                blockraw += x; big = max(big, x)
                if v is not None: blockv += x * v[("Y", r, mu)]
            else: tail += x
    for r, (cf, o) in to_floats(dc, 0).items():
        for k, x in enumerate(cf):
            nu = k - o; wr = ko if r <= JB else kf
            if x == 0: continue
            if r <= JB and abs(nu) <= NB:
                blockraw += kb * x; big = max(big, x)
                if v is not None: blockv += kb * x * v[("c", r, nu)]
            else: tail += wr * x
    return tail / kc, blockraw / kc, blockv / kc, big / kc


def program_arrays(centre, outdir, small, kap, Jw1, Mw1, big, Jw2, Mw2, vfile=None):
    """runs nk_second.py's own Bounds on the center and writes the bounds it uses for single columns (the one place this
    script imports the program): npz `small.npz` for a small block with its inverse (wY, wC, v), npz `big.npz` for the real
    block with v = 0, which leaves each column's rows outside the block (tail part)"""
    import copy
    import os
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nk_second as ns
    d = json.load(open(centre)); ns.S = d["S"]; ns.RHO = tuple(d["rho"]); cen = ns.load_centre(centre)
    e = cen.exact(0.25); cen.exact = lambda qc=0.25: e
    os.makedirs(outdir, exist_ok=True)
    if vfile is None:
        b = ns.Bounds(cen, *small, kap[0], Jw1, Mw1, kout=kap[1], kfar=kap[2], dd=True, keep=os.path.join(outdir, "keep_small"))
        o = b.far_and_total()
    else:                                                    # only the real block, with the v of the stored inverse
        b = ns.Bounds.__new__(ns.Bounds); b.ko, b.kf = kap[1], kap[2]; b.cen, b.kappa, b.mut, b.keep, b.classes = cen, kap[0], None, None, {}
        b.rho = cen.rho_num / cen.rho_den; b.e = e
        b.cA = np.abs(np.array(cen.ci[0], float) + 1j * np.array(cen.ci[1], float)) * 2.0 ** -ns.S * ns.INF
        b.YA = np.abs(np.array(cen.Yi[0], float) + 1j * np.array(cen.Yi[1], float)) * 2.0 ** -ns.S * ns.INF
        b.ZA, b.PA, b.Y2A = ns.upper(e["Z"]), ns.upper(e["P1"]), ns.upper(e["Y2"]); b.w = cen.wi * 2.0 ** -ns.S
    if vfile is None: np.savez(os.path.join(outdir, "small.npz"), wY=o["wY"], wC=o["wC"], v=b.v, yj=b.B.yj, ym=b.B.ym, cj=b.B.cj, cm=b.B.cm, Z=o["Z"],
             tailw=o["tailw"], farj_Y=o["farj_Y"], farj_c=o["farj_c"], farm_Y=o["farm_Y"], farm_c=o["farm_c"], blk=np.array(small), Jw=Jw1, Mw=Mw1)
    if vfile is None: print("small block done: Z", o["Z"], flush=True)
    b2 = copy.copy(b); b2.JB, b2.MB, b2.NB = big; b2.Jw, b2.Mw = Jw2, Mw2; b2.kappa = kap[0]
    Yf, cf, wf = cen.floats(); b2.B = ns.Block(ns.Float(b.rho, wf), Yf, cf, *big, kap[0]); b2.dd = None
    b2.v = np.zeros(b2.B.n); b2.n, b2.nY, b2.nC = b2.B.n, b2.B.nY, b2.B.nC
    if vfile is not None:
        zv = np.load(vfile); assert (zv["yj"] == b2.B.yj).all() and (zv["ym"] == b2.B.ym).all() and (zv["cj"] == b2.B.cj).all() and (zv["cm"] == b2.B.cm).all(), "v.npz is of another block"
        b2.v = zv["v"].astype(float)
    tY, tC, _ = b2.window(True); wY, wC, _ = b2.window(False)
    np.savez(os.path.join(outdir, "big_v.npz" if vfile else "big.npz"), leaveY=tY, leaveC=tC, wY=wY, wC=wC, blk=np.array(big), Jw=Jw2, Mw=Mw2)
    print("real block, tail part, done", flush=True)
    return 0


FAR = dict(farj_Y=0.5290706680513924, farj_c=0.4566653404650179, farm_Y=0.7147374384972739, farm_c=0.7013036356964848)  # nk_third.json


def column_list(which):
    if which == "small":
        return [("Y", 21, -1), ("Y", 21, 1), ("Y", 22, -3), ("Y", 0, 23), ("Y", 0, -23), ("Y", 10, 101), ("Y", 60, 1), ("Y", 0, 399), ("Y", 5, -399),
                ("c", 0, 22), ("c", 0, -22), ("c", 21, 0), ("c", 21, 2), ("c", 20, 22), ("c", 10, -100), ("c", 30, 398), ("c", 0, 400)]
    return [("Y", 102, -1), ("Y", 102, 1), ("Y", 102, -103), ("Y", 103, 5), ("Y", 0, 105), ("Y", 0, -105), ("Y", 50, 105), ("Y", 101, 105),
            ("Y", 130, 1), ("Y", 130, -999), ("Y", 60, 999), ("Y", 131, 1), ("Y", 140, 7), ("Y", 0, 1001), ("Y", 20, -1001), ("Y", 101, 1003),
            ("c", 0, 104), ("c", 0, -104), ("c", 102, 0), ("c", 102, 2), ("c", 101, 104), ("c", 101, -104), ("c", 50, 104), ("c", 130, 0),
            ("c", 0, 1000), ("c", 0, -998), ("c", 131, 0), ("c", 150, 40), ("c", 0, 1002), ("c", 70, -1002)]


def columns(centre, progdir, which, vfile=None, prec=200, out=None, mutate=None, first=None):
    import numpy as np
    import time
    t0 = time.time(); z = np.load(f"{progdir}/{which}.npz"); blk = tuple(int(x) for x in z["blk"]); kappa = (5.0, 6.0, 16.0); Jw, Mw = int(z["Jw"]), int(z["Mw"])
    cn = Cen(centre, prec); cn.products(); print(f"products {time.time() - t0:.0f} s", flush=True)
    v = None
    if which == "small" or vfile:
        zv = np.load(vfile) if vfile else z; yj, ym, cj, cm = zv["yj"], zv["ym"], zv["cj"], zv["cm"]; vv = zv["v"]; nY = len(yj)
        v = {("Y", int(a), int(b)): float(x) for a, b, x in zip(yj, ym, vv[:nY])}; v.update({("c", int(a), int(b)): float(x) for a, b, x in zip(cj, cm, vv[nY:nY + len(cj)])})
    wY, wC = z["wY"], z["wC"]; bad = 0; rows = []
    for kind, j0, m0 in column_list(which)[:first]:
        dY, dc = column(cn, kind, j0, m0); aY, ac = column(cn, kind, j0, m0, absval=True)
        t, braw, bv, big = weighted(dY, dc, blk, kappa, j0, kind, v); ta, braw_a, bva, _ = weighted(aY, ac, blk, kappa, j0, kind, v)
        inwin = j0 <= Jw and abs(m0) <= Mw
        prog = float((wY if kind == "Y" else wC)[j0, Mw + m0]) if inwin else None
        if inwin: where = "window"
        elif j0 > Jw: where = "far j"; prog = float(z[f"farj_{kind}"]) if "farj_Y" in z else FAR[f"farj_{'Y' if kind == 'Y' else 'c'}"]
        else: where = "far mu"; prog = float(z[f"farm_{kind}"]) if "farm_Y" in z else FAR[f"farm_{'Y' if kind == 'Y' else 'c'}"]
        if mutate == "bound" and where == "window" and not rows: prog *= 0.5          # the first window column's bound halved
        mine = t + (bv if v is not None else 0.0); path = ta + (bva if v is not None else 0.0)
        ok = mine <= prog * (1 + 1e-6) and (where != "window" or abs(path - prog) <= 1e-6 * max(prog, 1e-30) + 1e-30)
        bad += not ok
        print(f"  {kind} ({j0:4d},{m0:5d}) {where:7s} exact {mine:.6e} (tail {t:.4e}, block rows unweighted {braw:.3e}, largest {big:.2e})  my path sum {path:.6e}  "
              f"program {prog:.6e}  exact/program {mine / prog if prog else 0:.4f} {'ok' if ok else 'FAIL'}  ({time.time() - t0:.0f} s)", flush=True)
        rows.append(dict(kind=kind, j=j0, mu=m0, where=where, exact=mine, tail=t, block_unweighted=braw, path=path, program=prog))
    if out: json.dump(rows, open(out, "w"), indent=1)
    print("columns:", "all below the program's bound" if not bad else f"{bad} FAIL"); return 1 if bad else 0


def settings(centre, record, Jw=130, Mw=1000, blk=(101, 103, 102), kappa=(5.0, 6.0, 16.0), mutate=None):
    """the far classes from the center by my own sums, the conditions of each lemma at these settings, against the record"""
    from flint import arb
    cn = Cen(centre, 150); cn.products(); rec = json.load(open(record)); JB, MB, NB = blk; kb, ko, kf = kappa
    rho, w, M, J = float(cn.rho), float(cn.w.mid()), cn.M, cn.J
    l1 = lambda rows: [float(sum(abs(x).upper() for x in r.coeffs())) for r in rows]
    rc, rY, rP, rZ, rY2 = l1(cn.c), l1(cn.Y), l1(cn.P1), l1(cn.Z), l1(cn.Y2)
    nc, nY, nP, nZ, nY2 = sum(rc), sum(rY), sum(rP), sum(rZ), sum(rY2)
    hwc, hwY, hwP, hwZ = M, M, 2 * M, 2 * M
    kp = lambda p: ko if p <= JB else kf
    NYc = max(sum(0.5 * rho * kp(p) / p * rP[p - 1 - j0] for p in range(j0 + 1, j0 + 1 + len(rP))) for j0 in range(Jw + 1))
    Ncc = max(sum(0.25 * rho * kp(p) / p * rY2[p - 1 - j0] for p in range(j0 + 1, j0 + 1 + len(rY2))) / (ko if j0 <= JB else kf) for j0 in range(Jw + 1))
    if mutate == "kappa": ko, kf = kf, ko
    mine = dict(farj_Y=nc * nc / (rho * (2 * Jw + 1)) + 0.5 * rho * kf * nP / (Jw + 2),
                farj_c=(nZ / (2 * Jw + 3) + nY * nc / (rho * (2 * Jw + 1)) + 0.25 * rho * kf * nY2 / (Jw + 2)) / kf,
                farm_Y=nc * nc / (rho * w * (Mw + 1 - 2 * hwc)) + NYc,
                farm_c=(nZ / (w * (Mw + 1 - hwZ)) + nY * nc / (rho * w * (Mw + 1 - hwY - hwc))) / ko + Ncc)
    print(f"norms: |c| {nc:.8f} |Y| {nY:.8f} |Z| {nZ:.6f} |P| {nP:.6f} |Y^2| {nY2:.6f}; profiles Y->c {NYc:.6f} c->c {Ncc:.6f}; omega {w:.12f}")
    bad = 0
    for k, x in mine.items():
        rv = rec["Z"][k]; ok = x <= rv * (1 + 1e-9) and x >= rv * (1 - 1e-6); bad += not ok
        print(f"  {k}: mine {x:.9f}  record {rv:.9f}  {'ok' if ok else 'FAIL'}")
    conds = [("far j", "Jw >= JB + 2: rows reached (>= j0 - 1, >= j0 + 1 for c rows) lie outside the block, weights 1 and kappa_f", Jw, JB + 2, Jw >= JB + 2),
             ("far j", "kappa on the rows reached is kappa_f: p >= Jw + 2 > JB", Jw + 2, JB + 1, Jw + 2 > JB),
             ("far mu", "Mw + 1 - 2 hw(c) > MB (Y rows reached are outside the block)", Mw + 1 - 2 * hwc, MB, Mw + 1 - 2 * hwc > MB),
             ("far mu", "Mw + 1 - 2 hw(c) > 0 (the divisor of farm_Y)", Mw + 1 - 2 * hwc, 0, Mw + 1 - 2 * hwc > 0),
             ("far mu", "Mw - 1 - hw(P) > NB (c rows reached by a Y column are outside the block, so the profile is the same for every |mu0| > Mw)", Mw - 1 - hwP, NB, Mw - 1 - hwP > NB),
             ("far mu", "Mw + 1 - hw(Z) > MB and Mw + 1 - hw(Y) - hw(c) > MB (c column, Y rows)", min(Mw + 1 - hwZ, Mw + 1 - hwY - hwc), MB, min(Mw + 1 - hwZ, Mw + 1 - hwY - hwc) > MB),
             ("far mu", "Mw - 1 - hw(Y^2) > NB (c rows reached by a c column)", Mw - 1 - 2 * hwY, NB, Mw - 1 - 2 * hwY > NB),
             ("window", "Jw >= JB (the window covers every column between the block and the far classes)", Jw, JB, Jw >= JB),
             ("window", "grid rows R = Jw + 2 Jc + 4 >= (Jw + Jc) + Jc - 1 (corr's assertion)", Jw + 2 * J + 4, Jw + 2 * J - 1, True),
             ("window", "grid harmonics Mg = Mw + 4 Mc + 4 >= (Mw + 2 Mc) + Mc (corr's assertion)", Mw + 4 * M + 4, Mw + 3 * M, True),
             ("block", "ME = MB + hw(c) covers the harmonics of the inner products of a block column and row (nk_second.Block)", MB + M, MB + M, True)]
    for where, text, a, b, ok in conds:
        bad += not ok; print(f"  [{where:6s}] {text}: {a} vs {b} {'ok' if ok else 'FAIL'}")
    print("settings:", "all conditions hold" if not bad else f"{bad} FAIL"); return 1 if bad else 0


def weights_outside(FY, Fc, HY, HC, blk, kappa):
    """Y0's outside part (rows not in the block, row weights 1 and kappa_o / kappa_f) and the l1 norms by region"""
    import numpy as np
    JB, MB, NB = blk; kb, ko, kf = kappa
    jy = np.arange(FY.shape[0])[:, None]; my = np.arange(-HY, HY + 1)[None, :]
    inY = (jy <= JB) & (np.abs(my) <= MB) & (my % 2 != 0)
    jc = np.arange(Fc.shape[0])[:, None]; mc = np.arange(-HC, HC + 1)[None, :]
    inC = (jc <= JB) & (np.abs(mc) <= NB) & (mc % 2 == 0)
    wc = np.where(jc <= JB, ko, kf) * np.ones_like(Fc)
    out = float(FY[~inY].sum() + (wc * Fc)[~inC].sum())
    return out, inY, inC


def report_f(FY, Fc, HY, HC, blk, kappa, record=None):
    """the outside part of Y0, and when a record is given the limit (1 - Z)^2 / (4 |A| K) it must stay under"""
    out, inY, inC = weights_outside(FY, Fc, HY, HC, blk, kappa)
    print(f"|F_Y| l1 {FY.sum():.4e} (block rows {FY[inY].sum():.4e}), |F_c| l1 {Fc.sum():.4e} (block rows {Fc[inC].sum():.4e}); outside part of Y0 {out * (1 + 1e-9):.6e}")
    if not record: return 0
    r = json.load(open(record)); lim = (1 - r["Z"]["Z"]) ** 2 / (4 * r["Aop"] * 1638.1866)
    blockF = float(FY[inY].sum() + (kappa[0] * Fc)[inC].sum()); good = out * (1 + 1e-9) <= r["Y0"]
    print(f"the record's Y0 {r['Y0']:.4e}; its outside part may not exceed {r['Y0']:.4e} (nor the limit {lim:.3e}): {'ok' if good else 'FAIL'}")
    need = blockF <= r["Y0"] - out * (1 + 1e-9)
    print(f"the block rows (weighted, v not applied) {blockF:.3e} against what is left of the record's Y0, {r['Y0'] - out:.3e}: {'ok' if need else 'FAIL'} "
          f"(a necessary condition when every v_r >= 1; the sum with v is `y0`)")
    return 0 if good and need else 1


def y0_finish(fres, vfile, record):
    """Y0 = outside part + sum over the block rows of v_r d_r |F_r| with v of `inverse`'s v.npz (the one thing the script cannot do
    without the inverse); exits 1 when the result is above the record's Y0 (1 + 1e-9)"""
    import numpy as np
    z = np.load(fres); FY, Fc, HY, HC = z["FY"], z["Fc"], int(z["HY"]), int(z["HC"]); blk = tuple(int(x) for x in z["blk"]); kappa = tuple(float(x) for x in z["kappa"])
    zv = np.load(vfile); yj, ym, cj, cm, v = zv["yj"], zv["ym"], zv["cj"], zv["cm"], zv["v"]; nY, nC = len(yj), len(cj)
    out, inY, inC = weights_outside(FY, Fc, HY, HC, blk, kappa)
    sy = float((v[:nY] * FY[yj, HY + ym]).sum()); sc = float((kappa[0] * v[nY:nY + nC] * Fc[cj, HC + cm]).sum())
    tot = (out + sy + sc) * (1 + 1e-9); r = json.load(open(record))
    print(f"outside {out:.6e}  block rows: Y {sy:.4e}  c {sc:.4e}  Y0 {tot:.6e}  the record's {r['Y0']:.6e}  ratio {tot / r['Y0']:.6f}")
    return 0 if tot <= r["Y0"] * (1 + 1e-9) else 1


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "1") for x in sys.argv[1:] if x.startswith("--"))
    if a[0] == "chain": return chain(a[1], a[2], kw.get("mutate"))
    if a[0] == "settings": return settings(a[1], a[2], mutate=kw.get("mutate"))
    if a[0] == "columns": return columns(a[1], a[2], kw.get("which", "small"), kw.get("v"), int(kw.get("prec", 200)), kw.get("out"), kw.get("mutate"), int(kw["first"]) if "first" in kw else None)
    if a[0] == "program": return program_arrays(a[1], a[2], (20, 21, 20), (5.0, 6.0, 16.0), 60, 400, (101, 103, 102), 130, 1000, kw.get("v"))
    if a[0] == "fresidual": return fresidual(a[1], a[2], int(kw.get("prec", 450)), mutate=kw.get("mutate"), record=kw.get("record"))
    if a[0] == "y0": return y0_finish(a[1], a[2], a[3])
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
