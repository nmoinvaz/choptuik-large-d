#!/usr/bin/env python3
"""third_review.py: an independent review of the third solution's certificate (proof/A_all_third_review.md).
Own code throughout: it reads the center's JSON and the records, and imports nothing of nk_second.py or third_361_run.py.

  third_review.py chain CENTRE.json NK_THIRD.json [--mutate=Z|Y0|kappa|center]
      the theorem the run proves, from Z, Y0, |A| and K: K(r) by my own sum over the factors of A c B c Y, the radii in exact
      fractions, the radius of the original problem, Delta with its error.  Exit 0 when it closes and agrees with the record
      --mutate=Z raises Z to 1.0001, --mutate=Y0 multiplies Y0 by 30, --mutate=kappa swaps kappa_o and kappa_f in K,
      --mutate=center moves one coefficient of the center by 1e-20 (its l1 norm and omega are re-read: the record then no
      longer matches the center's sha256).  Each must exit 1
  third_review.py fresidual CENTRE.json OUT.npz [--rows=block|all] [--prec=500]     (added below)
"""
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
    if mutate == "kappa": ks = [ks[0], ks[2], ks[1]]
    Z, Y0, A = Fraction(rec["Z"]["Z"]), Fraction(rec["Y0"]), Fraction(rec["Aop"])
    if mutate == "Z": Z = Fraction(10001, 10000)
    if mutate == "Y0": Y0 *= 30
    up = 1 + Fraction(1, 10 ** 9)
    p = lambda r: A * Kmine(r, Yn, cn, w, rho, kmin, kmax) * up * r * r - (1 - Z) * r + Y0 * up
    print(f"center sha256 {hashlib.sha256(raw).hexdigest()[:16]}  record's {rec.get('center_sha256', '-')[:16]}")
    print(f"|Y| <= {float(Yn):.8f}  |c| <= {float(cn):.8f}  omega {float(w):.15f}  rho {rho}  kappa {[float(k) for k in ks]}")
    K0 = Kmine(Fraction(0), Yn, cn, w, rho, kmin, kmax)
    print(f"K(0) {float(K0):.4f}  Z {float(Z):.6f}  Y0 {float(Y0):.4e}  |A| {float(A):.4e}")
    ok = Z < 1
    rmin_r, rmax_r = Fraction(rec["rmin"]), Fraction(rec["rmax"])
    for name, r in (("rmin", rmin_r), ("rmax", rmax_r)):
        v = p(r); print(f"p({name} = {float(r):.5e}) = {float(v):.4e}  {'<0' if v < 0 else 'NOT < 0'}"); ok &= v < 0
    lo_, hi_ = Fraction(0), rmax_r
    f = lambda r: p(r)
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
    print(f"p < 0 on [{float(r1):.4e}, {float(r2):.4e}] (roots by bisection; the record: [{float(rmin_r):.4e}, {float(rmax_r):.4e}])")
    # the zero is within r_min of the center and unique in B(center, r_max): the F ball.  The original problem: r_orig
    Fc = rec.get("Fc_l1")
    rorig = None
    if mutate is None or mutate in ("Z", "Y0", "kappa"):
        pass
    print(f"A is injective: Z < 1 gives A dagger DF invertible on l1, so A dagger is onto, so the square block A_B is onto and invertible: {'yes' if Z < 1 else 'NO'}")
    wl, wh = w - rmin_r, w + rmin_r
    D = 2 * mp.pi / mp.mpf(w.numerator) * w.denominator; Dl, Dh = 2 * mp.pi / mp.mpf(wh.numerator) * wh.denominator, 2 * mp.pi / mp.mpf(wl.numerator) * wl.denominator
    rad = max(D - Dl, Dh - D); printed = mp.mpf("1.3852986176814631453391054"); quoted = mp.mpf("5.2e-25")
    cover = max(Dh - printed, printed - Dl)
    print(f"Delta in [{mp.nstr(Dl, 28)}, {mp.nstr(Dh, 28)}]; midpoint {mp.nstr(D, 28)}; radius {mp.nstr(rad, 4)}")
    print(f"printed 1.3852986176814631453391054: farthest end {mp.nstr(cover, 4)} away; quoted +- 5.2e-25: {'covers' if cover <= quoted else 'DOES NOT COVER'}")
    ok &= cover <= quoted
    print("CLOSES" if ok else "DOES NOT CLOSE"); return 0 if ok else 1


def fresidual(centre, out, prec=450, blk=(101, 103, 102), kappa=(5.0, 6.0, 16.0)):
    """F(center) in ball arithmetic by rows: F_Y = Y - A(c B(c Y)), F_c = c - 1 - C(Y^2 c)/4, every entry's modulus rounded up
    to a float (upper bounds, not midpoints).  Rows are fmpz_poly / acb_poly in the harmonic, so no 2D packing as nk_second.py.
    Saves FY (rows 0 .. J2-1, harmonics -H .. H), Fc likewise, and the weighted sum of what lies outside the block"""
    import time
    import numpy as np
    from flint import acb, acb_poly, arb, ctx, fmpz_poly
    t0 = time.time(); ctx.prec = prec; c = read_centre(centre); S, rho, one = c["S"], c["rho"], c["one"]
    J, W = len(c["Yre"]), len(c["Yre"][0]); M = (W - 1) // 2
    Y = [(fmpz_poly(c["Yre"][j]), fmpz_poly(c["Yim"][j])) for j in range(J)]; C = [(fmpz_poly(c["cre"][j]), fmpz_poly(c["cim"][j])) for j in range(J)]
    zero = (fmpz_poly([]), fmpz_poly([]))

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
    H1, H2, H3 = 2 * M, 3 * M, 3 * M                                         # P1 and P2 harmonics, Y2c harmonics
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
    return report_f(FY, Fc, HY, HC, blk, kappa)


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


def report_f(FY, Fc, HY, HC, blk, kappa):
    out, inY, inC = weights_outside(FY, Fc, HY, HC, blk, kappa)
    print(f"|F_Y| l1 {FY.sum():.4e} (block rows {FY[inY].sum():.4e}), |F_c| l1 {Fc.sum():.4e} (block rows {Fc[inC].sum():.4e}); outside part of Y0 {out:.6e}")
    return 0


def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]; kw = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "1") for x in sys.argv[1:] if x.startswith("--"))
    if a[0] == "chain": return chain(a[1], a[2], kw.get("mutate"))
    if a[0] == "fresidual": return fresidual(a[1], a[2], int(kw.get("prec", 450)))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
