#!/usr/bin/env python3
"""c_change_89.py CENTRE.json.gz BOX_RECORD.json NKPOINT_CENTRE.json [--r=R] [--mutate=NAME]

Review of #89: the change of the field c from the centre to the solution, and the cone condition e |c|^2 < rho.

The solution x = (Y, w) lies within r of the centre x0 in the norm |y| + |dw| (|f| = sum |f(p,mu)| rho^p).  With the
centre's fields in the norm (nY, nZ, nE, nP, nc, and mY = sum |mu||Y|, mc = sum |mu||c|), this bounds
    z = |dZ|, p = |dP|, eps = |dE|, a = |dc|, and then m = sup c <= |c| <= nc + a.
Derived from the equations (proof/A_all_box_second.md section 1), not from nk_box_second's code:
    Z = B(cY):   |dZ| <= (a (nY + r) + nc r)/rho + r/(2 rho) (mc nY + nc mY)          (|B| <= 1/rho; B - B0 has |mu| |dw| / (2 (p+1)))
    P = (Y^2 + e u Z^2)/2:   |dP| <= (r (2 nY + r) + e rho z (2 nZ + z))/2
    E = D[P + e1 u E (P - E)], |D| <= 1:   eps <= p (1 + e1 rho nE) + e1 rho eps (nP + p + 2 nE) + e1 rho eps^2   (smaller root)
    c = c0 exp(I dE), I = (1/2) int:   a <= nc (exp(rho eps / 2) - 1)
The four lines close on each other; the loop is iterated up from a = 0, which is the branch of the solution at r -> 0.
The centre's norms are those of nk_box_second's centre file plus the enclosure radii eps_all of the record (the tail beyond
the stored powers); the mu-weighted norms have no tail bound, which the output shows does not matter (the w term is
below 1e-9 of the slack).

Controls: --mutate=r10 takes r 1e12 times larger, --mutate=noyc drops the nc r term of dZ, --mutate=noloop drops dZ from dP,
--mutate=noexp takes dc = nc rho eps / 4 (a half of the exponential's rise), --mutate=cone multiplies nc by 3, --mutate=small takes every bound 30 times smaller (the planted check must fail).
Exit 0 when e (nc + a)^2 < rho and the planted check holds, 1 otherwise.  The planted check (--planted) solves the fields in
float64 at the centre and at perturbed points and requires the actual changes below the bounds."""
import gzip
import json
import math
import sys
from fractions import Fraction

import numpy as np

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
mutate = kw.get("mutate")


def centre_norms(path):
    d = json.loads(gzip.open(path, "rt").read())
    S = d["S"]
    one = 2.0 ** S
    rho = Fraction(*d["rho"])
    assert len(d["w"]) == 1, "degree 0 centre only"
    out = {"rho": float(rho), "w": int(d["w"][0]) / one}
    for k in ("Y", "c", "E", "Z"):
        re_, im_ = d[k]
        re_, im_ = np.array(re_[0], dtype=object), np.array(im_[0], dtype=object)
        n = re_.shape[1]
        mus = np.arange(-(n - 1), n, 2) if k in "YZ" else np.arange(-(n - 1), n, 2)
        total = sum(math.hypot(float(x) / one, float(y) / one) for x, y in zip(re_.flat, im_.flat))
        mu_tot = sum(abs(int(mus[i % n])) * math.hypot(float(x) / one, float(y) / one)
                     for i, (x, y) in enumerate(zip(re_.flat, im_.flat)))
        out[k], out["mu" + k] = total, mu_tot
    return out


def bound(r, e, cn, eps, mut=None):
    """the bounds (a, z, p, eps_E) on the change of the fields within r of the centre; None when the loop does not close"""
    rho, e1 = cn["rho"], e / (1 - e)
    nY = cn["Y"]; nc = cn["c"] + eps["c"]; nZ = cn["Z"] + eps["Z"]; nE = cn["E"] + eps["E"]
    nP = (nY * nY + e * rho * nZ * nZ) / 2 + eps["P"]
    mY = cn["muY"]; mc = cn["muc"]
    a = 0.0
    for _ in range(200):
        z = (a * (nY + r) + (0.0 if mut == "noyc" else nc * r)) / rho + r / (2 * rho) * (mc * nY + nc * mY)
        p = (r * (2 * nY + r) + (0.0 if mut == "noloop" else e * rho * z * (2 * nZ + z))) / 2
        A, B, C = e1 * rho, 1 - e1 * rho * (nP + p + 2 * nE), p * (1 + e1 * rho * nE)
        disc = B * B - 4 * A * C
        if B <= 0 or disc < 0: return None
        ee = 2 * C / (B + math.sqrt(disc))
        an = nc * (ee * rho / 4 if mut == "noexp" else math.expm1(rho * ee / 2))
        if abs(an - a) <= 1e-15 * max(an, 1e-300): a = an; break
        a = an
    f = 0.03 if mut == "small" else 1.0001
    return a * f, z * f, p * f, ee * f


# ---- planted check: the fields in float64, independent of every program of the review ----
def make_fields(rho, e, P, L):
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
        for _ in range(60):
            c = expo(ihalf(E)); Z = Bop(conv(c, Y), w)
            Pf = (conv(Y, Y) + e * ushift(conv(Z, Z))) / 2
            En = Dop(Pf + e1 * ushift(conv(E, Pf - E)))
            dif = np.abs(En - E).sum(); E = En
            if dif < 1e-17: break
        c = expo(ihalf(E)); Z = Bop(conv(c, Y), w); Pf = (conv(Y, Y) + e * ushift(conv(Z, Z))) / 2
        return dict(c=c, E=E, Z=Z, P=Pf, res=np.abs(Y - Aop(conv(c, Z), w)).sum())
    return fields


def load_nkp(path, P, L, rho):
    d = json.load(open(path)); g = rho / Fraction(d["rho"])
    Y = np.zeros((P + 1, 2 * L + 1), complex)
    for v in d["Y"]:
        if v[0] <= P and abs(v[1]) <= L:
            Y[v[0], v[1] + L] = complex(v[2] + v[4], v[3] + v[5]) * float(g) ** v[0]
    return Y, float(d["omega"])


def planted(nkp, e, rho, cn, eps, mut):
    P, L = 40, 120
    Y0, w0 = load_nkp(nkp, P, L, Fraction(rho).limit_denominator(10 ** 6))
    fields = make_fields(rho, e, P, L)
    f0 = fields(Y0, w0)
    n = lambda a: float(np.abs(a).sum())
    print(f"planted: float64 fields at the centre: residual of F1 {f0['res']:.1e}; |Y| {n(Y0):.6f} |c| {n(f0['c']):.6f} |E| {n(f0['E']):.6f} |Z| {n(f0['Z']):.6f}")
    print(f"         centre file norms:                       |Y| {cn['Y']:.6f} |c| {cn['c']:.6f} |E| {cn['E']:.6f} |Z| {cn['Z']:.6f}")
    rng = np.random.default_rng(89)
    worst = 0.0; ok = True
    odd = [m for m in range(-L, L + 1) if m % 2]
    for r in (1e-8, 1e-5, 1e-3):
        bd = bound(r, e, cn, eps, mut)
        for tag in ("random", "low", "omega", "high"):
            y = np.zeros_like(Y0)
            if tag == "random":
                for _ in range(400): y[rng.integers(0, 12), L + rng.choice(odd[len(odd) // 2 - 30:len(odd) // 2 + 30])] = rng.normal() + 1j * rng.normal()
            elif tag == "low": y[0, L + 1] = 1; y[0, L - 1] = 1j
            elif tag == "high": y[1, L + 3] = 1
            dw = r if tag == "omega" else r / 2
            y = y * (0 if tag == "omega" else (r / 2 / max(n(y), 1e-300)))
            if tag == "omega": dw = r
            f1 = fields(Y0 + y, w0 + dw)
            act = dict(c=n(f1["c"] - f0["c"]), Z=n(f1["Z"] - f0["Z"]), P=n(f1["P"] - f0["P"]), E=n(f1["E"] - f0["E"]))
            if bd is None: print("loop does not close"); return False, 0
            a, z, p, ee = bd
            ratios = dict(c=act["c"] / a, Z=act["Z"] / z, P=act["P"] / p, E=act["E"] / ee)
            worst = max(worst, max(ratios.values()))
            print(f"  r {r:.0e} {tag:6s} actual/bound: c {ratios['c']:.3f}  Z {ratios['Z']:.3f}  P {ratios['P']:.3f}  E {ratios['E']:.3f}")
            ok = ok and max(ratios.values()) <= 1
    print(f"planted: largest actual/bound {worst:.3f} (must be <= 1): {'ok' if ok else 'FAILS'}")
    return ok, worst


def main():
    cen_path, rec_path, nkp_path = args
    cn = centre_norms(cen_path)
    rec = json.load(open(rec_path))
    rho = cn["rho"]; e = float(Fraction(rec["amin"]))
    eps = rec["eps_all"]
    r = float(kw.get("r", rec["rmax"])) * (1e12 if mutate == "r10" else 1)
    if mutate == "cone": cn["c"] *= 3
    print(f"e {e:.9g} rho {rho:.9g} w {cn['w']:.12f}; centre norms |Y| {cn['Y']:.6f} |c| {cn['c']:.6f} |Z| {cn['Z']:.6f} |E| {cn['E']:.6f}"
          f"; mu-weighted |Y| {cn['muY']:.3f} |c| {cn['muc']:.3f}; eps_all c {eps['c']:.2e} Z {eps['Z']:.2e} E {eps['E']:.2e} P {eps['P']:.2e}")
    bd = bound(r, e, cn, eps, mutate)
    if bd is None:
        print("the loop does not close at this r"); return 1
    a, z, p, ee = bd
    nc = cn["c"] + eps["c"]; m = nc + a
    cone = e * m * m
    print(f"r {r:.3e} (the record's r_max {rec['rmax']:.3e}): a = |dc| <= {a:.3e}, |dZ| <= {z:.3e}, |dP| <= {p:.3e}, |dE| <= {ee:.3e}")
    print(f"m <= |c| <= {m:.9f}; e m^2 = {cone:.6f} against rho {rho:.6f}: {'e m^2 < rho' if cone < rho else 'FAILS'} (slack factor {rho / cone:.2f})")
    w_term = r / (2 * rho) * (cn["muc"] * cn["Y"] + nc * cn["muY"])
    print(f"the mu-weighted part of dZ: {w_term:.2e}; it would have to be {(math.sqrt(rho / e) - nc) * rho:.2e} to matter")
    lo, hi = r, 1.0
    for _ in range(80):
        mid = math.sqrt(lo * hi); b = bound(mid, e, cn, eps, mutate)
        if b is not None and e * (nc + b[0]) ** 2 < rho: lo = mid
        else: hi = mid
    print(f"the cone condition holds for every solution within {lo:.3e} of the centre by these bounds ({lo / r:.1e} times r)")
    ok = cone < rho
    if "planted" in kw:
        ok2, _ = planted(nkp_path, e, rho, cn, eps, mutate); ok = ok and ok2
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
