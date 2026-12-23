#!/usr/bin/env python3
"""Lemma 6a's backward flow along the real axis in capd_flow (#360), and its checks. Exact rational arithmetic (fractions)
for everything that reaches or leaves capd_flow; no code of lemma6_jump_M.py. python-flint is used only by `weights`.

    python3 jump.py start <box.json> <outdir> [--mutate=swap] [--synth=M --both]
        <outdir>/c1.txt: the hull of B1 and sigma(B1) at xi_1 (sigma: mu -> -mu with complex conjugation) as capd_flow's
        start set, in the variables (P, V, c, w), with one derivative column per complex column of u = (psi_S, psi_C).
        <outdir>/hull.json: the stored hull's centre and radii in (D, S, C, w), for the containment check.
        --synth=M --both: a planted start at M harmonics (no box file), both real directions of every column.
    python3 jump.py path <outdir> [--stops=0.14,0.13,...] [--xi1=0.15] [--xia=0.0625]
        <outdir>/path.txt: the real axis from xi_1 down to xi_a, in u = 1/xi^2, with a stop at each xi of --stops.
    python3 jump.py inside <outdir> [--mutate=shrink]
        random points of the stored hull, mapped to (P, V, c, w) in exact rationals, must lie in the start set (exit 0
        if they do; --mutate=shrink halves the set's radii: some point must fall out, exit 0 if it does)

Why one real direction per complex column. For a real path and a fixed real w, the field of lemma6_usys_M is holomorphic
in the complex state y (the labels mu and -mu are separate components, and the equations contain no conjugate). So the
flow map Phi is holomorphic in y, d Phi / d Re y_j = B_j and d Phi / d Im y_j = i B_j, and B_ij = J[2i][col j] + i
J[2i+1][col j] from the column of Re y_j alone. `--both` writes both directions, and `holo` checks the relation on a run.

The change of variables (box_start.py's convert): P = D / xi, V = S / xi^2 - (1 + i mu w) D / xi, c = C - delta_nu0, with
w a state component. The stored hull is a box in (D, S, C, w); the start set is x + C r0 + R, with r0 the hull's radii,
C the Jacobian of the change at the hull's centre, and R the product -i mu dw dD / xi, the only part of the change that is
not linear. So the set contains the image of the hull; it is wider than the image only by R, of order 1e-29 against the
hull's radii of 1e-15 and 1e-14 (the worst case is printed). Rational entries are rounded outward at 70 digits.
"""
import json
import math
import os
import random
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "review_189"))
import stored as S  # noqa: E402

W0_STR = "1.64389375"
PI_LO = Fraction("3.14159265358979323846264338327950288419716939937510")
PI = (PI_LO, PI_LO + Fraction(1, 10 ** 50))


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a == f"--{k}":
            return "1"
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def idiv(a, b):
    return S.imul(a, (1 / b[1], 1 / b[0]))


def pt(x):
    return (Fraction(x), Fraction(x))


def harmonics(M):
    return list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))


def sigma_index(M):
    odd, even = harmonics(M)
    no, ne = len(odd), len(even)
    return [no - 1 - i for i in range(no)] + [no + no - 1 - i for i in range(no)] \
        + [2 * no + ne - 1 - i for i in range(ne)]


def hull_of(y, M, swap=False):
    """y: nd complex components as (re, im) intervals in [D, S, C] order. The hull of y and sigma(y)"""
    sig = sigma_index(M)
    out = []
    for i, (re, im) in enumerate(y):
        r, m = y[i] if swap else y[sig[i]]
        out.append((S.ihull(re, r), S.ihull(im, (-m[1], -m[0]))))
    return out


def read_box(fn, swap):
    with open(fn) as fh:
        d = json.load(fh)
    M = int(d["M"])
    y = [(S.arb_str(re), S.arb_str(im)) for re, im in d["yX_xi1"]]
    w = S.imul(idiv((2 * PI[0], 2 * PI[1]), pt(Fraction(W0_STR))), (Fraction(d["p"][1]) - Fraction(d["h"]),
                                                                  Fraction(d["p"][1]) + Fraction(d["h"])))
    return M, Fraction(d["xi1"]), hull_of(y, M, swap), w, d


def synth(M, xi1):
    rng = random.Random(360)
    nd = 3 * M + 4
    y = []
    for i in range(nd):
        a = [Fraction(rng.randint(-10 ** 6, 10 ** 6), 10 ** 7) for _ in range(2)]
        y.append(tuple((v - Fraction(1, 10 ** 12), v + Fraction(1, 10 ** 12)) for v in a))
    w = (Fraction(1) - Fraction(1, 10 ** 13), Fraction(1) + Fraction(1, 10 ** 13))
    return M, xi1, y, w


def layout(M):
    """slots of (D, S, C) in the state of capd_flow: the first coordinate index of each complex slot, and mu or nu"""
    odd, even = harmonics(M)
    no, ne = len(odd), len(even)
    return odd, even, no, ne, 2 * (2 * no + ne) + 1


def start_set(M, xi, hull, w):
    """x (intervals), C (sparse real matrix as {(i, j): Fraction}), r0 (radii), the centre values; all in capd_flow's order"""
    odd, even, no, ne, dim = layout(M)
    nc = 2 * no + ne
    cen = [(S.mid(re), S.mid(im)) for re, im in hull]
    rad = [(S.rad(re), S.rad(im)) for re, im in hull]
    w0, rw = S.mid(w), S.rad(w)
    x = [None] * dim
    r0 = [None] * dim
    C = {}
    rem = [Fraction(0)] * dim
    for k in range(nc):
        a, b = cen[k]
        ra, rb = rad[k]
        i = 2 * k
        r0[i], r0[i + 1] = ra, rb
        if k < no:
            x[i], x[i + 1] = pt(a / xi), pt(b / xi)
            C[(i, i)] = 1 / xi
            C[(i + 1, i + 1)] = 1 / xi
        elif k < 2 * no:
            q = k - no
            mu = odd[q]
            ad, bd = cen[q]
            x[i] = pt(a / xi ** 2 - (ad - mu * w0 * bd) / xi)
            x[i + 1] = pt(b / xi ** 2 - (bd + mu * w0 * ad) / xi)
            C[(i, i)] = 1 / xi ** 2
            C[(i + 1, i + 1)] = 1 / xi ** 2
            ip = 2 * q
            C[(i, ip)] = -1 / xi
            C[(i + 1, ip)] = -mu * w0 / xi
            C[(i, ip + 1)] = mu * w0 / xi
            C[(i + 1, ip + 1)] = -1 / xi
            C[(i, dim - 1)] = mu * bd / xi
            C[(i + 1, dim - 1)] = -mu * ad / xi
            dd = max(rad[q])
            rem[i] = rem[i + 1] = abs(mu) * rw * dd / xi
        else:
            n = even[k - 2 * no]
            x[i], x[i + 1] = pt(a - (1 if n == 0 else 0)), pt(b)
            C[(i, i)] = 1
            C[(i + 1, i + 1)] = 1
    x[dim - 1] = pt(w0)
    r0[dim - 1] = rw
    C[(dim - 1, dim - 1)] = Fraction(1)
    for i in range(dim):
        x[i] = (x[i][0] - rem[i], x[i][1] + rem[i])
    return x, C, r0, cen, rad, w0, rw, max(rem)


def tmap(M, xi, y, w):
    """the exact change of variables (D, S, C, w) -> (P, V, c, w), y complex pairs (re, im) of Fractions"""
    odd, even, no, ne, dim = layout(M)
    out = []
    for k in range(no):
        out += [y[k][0] / xi, y[k][1] / xi]
    for q in range(no):
        mu = odd[q]
        ad, bd = y[q]
        out.append(y[no + q][0] / xi ** 2 - (ad - mu * w * bd) / xi)
        out.append(y[no + q][1] / xi ** 2 - (bd + mu * w * ad) / xi)
    for j, n in enumerate(even):
        a, b = y[2 * no + j]
        out += [a - (1 if n == 0 else 0), b]
    return out + [w]


def columns(M, xi, both):
    """derivative start columns {(i, j): value}: T_1 e for the real (and imaginary) direction of each complex column of
    u = (S_mu, C_nu), in the order S ascending then C ascending"""
    odd, even, no, ne, dim = layout(M)
    cols = {}
    j = 0
    for k in list(range(no, 2 * no)) + list(range(2 * no, 2 * no + ne)):
        v = 1 / xi ** 2 if k < 2 * no else Fraction(1)
        cols[(2 * k, j)] = v
        j += 1
        if both:
            cols[(2 * k + 1, j)] = v
            j += 1
    return cols, j


def line(a):
    return S.iv_line(a)


def write_start(outdir, M, xi, hull, w, both, shrink=1):
    x, C, r0, cen, rad, w0, rw, remmax = start_set(M, xi, hull, w)
    odd, even, no, ne, dim = layout(M)
    cols, m = columns(M, xi, both)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "c1.txt"), "w") as fh:
        fh.write(f"# lemma 6a at M = {M}, xi_1 = {xi}: hull of B1 and sigma(B1) in (P, V, c, w), {m} derivative columns\n")
        fh.write(f"dim {dim}\ncols {m}\n")
        for i in range(dim):
            fh.write(f"x {i} {line(x[i])}\n")
        for (i, j), v in sorted(C.items()):
            fh.write(f"C {i} {j} {line((v, v))}\n")
        for j in range(dim):
            r = r0[j] / shrink
            fh.write(f"r0 {j} {line((-r, r))}\n")
        for (i, j), v in sorted(cols.items()):
            fh.write(f"D {i} {j} {line((v, v))}\n")
    with open(os.path.join(outdir, "hull.json"), "w") as fh:
        json.dump(dict(M=M, xi1=str(xi), cen=[[str(a), str(b)] for a, b in cen], rad=[[str(a), str(b)] for a, b in rad],
                       w=[str(w0), str(rw)], rem=str(remmax), m=m, both=both), fh)
    big = max(max(r) for r in rad)
    print(f"start set: dim {dim}, {m} derivative columns, hull radius up to {float(big):.3e} (D, S, C), w {float(rw):.3e}; "
          f"nonlinear remainder {float(remmax):.3e} ({float(remmax / big):.1e} of the hull's radius)")
    return 0


def inside(outdir):
    with open(os.path.join(outdir, "hull.json")) as fh:
        h = json.load(fh)
    with open(os.path.join(outdir, "c1.txt")) as fh:
        rows = [ln.split() for ln in fh if ln[0] != "#"]
    M, xi = h["M"], Fraction(h["xi1"])
    dim = layout(M)[4]

    def num(s):
        return Fraction(s)
    x = {int(r[1]): (num(r[2]), num(r[3])) for r in rows if r[0] == "x"}
    shrink = opt("mutate") == "shrink"
    r0 = {int(r[1]): num(r[3]) / (2 if shrink else 1) for r in rows if r[0] == "r0"}
    C = {(int(r[1]), int(r[2])): (num(r[3]), num(r[4])) for r in rows if r[0] == "C"}
    rng = random.Random(1)
    bad = 0
    nd = len(h["cen"])
    cen = [(Fraction(a), Fraction(b)) for a, b in h["cen"]]
    rad = [(Fraction(a), Fraction(b)) for a, b in h["rad"]]
    w0, rw = Fraction(h["w"][0]), Fraction(h["w"][1])
    for trial in range(400):
        corner = trial < 100
        pick = (lambda: rng.choice((-1, 1))) if corner else (lambda: Fraction(rng.randint(-1000, 1000), 1000))
        y = [(c[0] + pick() * r[0], c[1] + pick() * r[1]) for c, r in zip(cen, rad)]
        w = w0 + pick() * rw
        img = tmap(M, xi, y, w)
        for i in range(dim):
            lo, hi = x[i]
            for j in range(dim):
                if (i, j) in C:
                    t = (S.imul(C[(i, j)], (-r0[j], r0[j])))
                    lo, hi = lo + t[0], hi + t[1]
            if not lo <= img[i] <= hi:
                bad += 1
                break
    print(f"{400 - bad} of 400 points of the stored hull (100 corners) lie in the start set; {bad} do not")
    if shrink:
        return 0 if bad else 3
    return 0 if not bad else 3


def path(outdir):
    xi1, xia = Fraction(opt("xi1", "0.15")), Fraction(opt("xia", "0.0625"))
    stops = [Fraction(s) for s in opt("stops", "0.14,0.13,0.11,0.09,0.075,0.0625").split(",")]
    xs = [xi1] + stops
    u = [1 / v ** 2 for v in xs]
    lines = ["phi 0 1", "# real axis, u = 1/xi^2, xi = " + ", ".join(str(v) for v in xs)]
    for a, b, v in zip(u, u[1:], stops):
        lines.append(f"real {a.numerator}/{a.denominator} {b.numerator}/{b.denominator} x{v}")
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "path.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args or args[0] not in ("start", "path", "inside"):
        print(__doc__)
        return 2
    if args[0] == "path":
        return path(args[1])
    if args[0] == "inside":
        return inside(args[1])
    if opt("synth"):
        M, xi, hull, w = synth(int(opt("synth")), Fraction("0.15"))
    else:
        M, xi, hull, w, _ = read_box(args[1], opt("mutate") == "swap")
    return write_start(args[-1], M, xi, hull, w, bool(opt("both")))


if __name__ == "__main__":
    sys.exit(main())
