#!/usr/bin/env python3
"""Start sets of capd_flow for the point certificate's path at M harmonics, and the certified state further along the
start ray that a run's first leg is compared with.

    python3 box_start.py start <box2.json> <outdir> --h=1e-20 [--w=1e-6,1e-7,1e-8] [--mutate=sign]
        X' = [-h, h]^2 x prod [-w_l h, w_l h]^2 around the stored centre p^, in the linear chart p^ + T x, T = the
        identity with the stored tilt C (its 50-digit decimals, taken as exact) in the inner rows:
        <outdir>/c1.txt     x = y(p^), C = D = dy/dx over X', r0 = X' (capd_flow c1)
        <outdir>/point.txt  x = y(p^) alone (capd_flow c0)
        <outdir>/chart.json p^, T and X' for box_test.py
    python3 box_start.py at <box2.json> <out.json> --r=0.056 --h=... [--w=...] [--mutate=sign]
        the same enclosures at |xi| = r on the same ray, from a contraction on |z| <= r^2 of its own
    python3 box_start.py path <box2.json> <outdir> [--via=0.056,...]
        path.txt: the start ray from r0 to rho with stops at |xi| in --via, the arc down to the real axis (stops arc1 ..
        arc8), and the real axis to xi_1 (tag end) if it is not rho

The start values and their derivatives are the enclosures of fixed_point_M_b.py, the second implementation of the
start-value lemma (proof/A_lemmas_M.md section 2.5): the certificate's box runs start from the first one,
fixed_point_M.py. What is taken from the stored run is p^, the tilt and the path.
"""
import json
import os
import re
import sys
from fractions import Fraction

from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, os.path.join(HERE, "..", "review_189"))
import fixed_point_M_b as B  # noqa: E402
import stored as S  # noqa: E402

PREC, DIG = 512, 60


def decimals(s, digits=50):
    """the midpoint of a stored ball's string, cut to `digits` decimals: an exact chart entry"""
    m = re.match(r"\[?\s*(-?)(\d+)\.(\d+)", s)
    return f"{m[1]}{m[2]}.{m[3][:digits]}" if m else s


def chart(bx, h, ws):
    M = bx["M"]
    m = M + 1
    T = [["1" if i == j else "0" for j in range(m)] for i in range(m)]
    for i, row in enumerate(bx["C"]):
        for j in range(2):
            T[2 + i][j] = decimals(row[j])
    X = [Fraction(h)] * 2 + [Fraction(ws[i // 2]) * Fraction(h) for i in range(M - 1)]
    return dict(M=M, p=bx["p"], T=T, X=[str(v) for v in X])


def fr(q):
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


def enclosures(ch, r0, arg, mutate):
    """y(p^) and dy/dx over X' at xi = r0 e^{i arg}, in capd_flow's variables (P, V, C - delta_nu0, w)"""
    ctx.prec = PREC
    M = ch["M"]
    m = M + 1
    p = [arb(v) for v in ch["p"]]
    T = [[arb(v) for v in r] for r in ch["T"]]
    X = [arb(0, fr(v)) for v in ch["X"]]
    hull = [p[i] + sum((T[i][j] * X[j] for j in range(m)), arb(0)) for i in range(m)]
    out = []
    kw = {}
    for name, pt in (("point", p), ("box", hull)):
        ok, xi0, vals, ders, info = B.start_data(pt, M, r0, arg, "1e-3", mutate=mutate, verbose=False, prec=PREC, **kw)
        assert ok, f"{name}: the start-value contraction fails at r0 = {r0}"
        kw = dict(N=info["N"], k=info["k"])
        print(f"  {name}: |xi| = {r0}, N = {info['N']}, k = {info['k']}, eta {info['eta']:.2e}, on the Cauchy box "
              f"{info['eta_cauchy']:.2e}", flush=True)
        out.append((vals, ders))
    ctx.prec = PREC
    (vp, _), (vb, db) = out
    odd, even = B.harmonics(M)
    no, winf = len(odd), 2 * arb.pi() / arb("1.64389375")
    dirs = [[sum((T[i][k] * db[i][q] for i in range(m)), acb(0)) for q in range(len(vb))] for k in range(m)]

    def convert(v, wv, dv=None, dw=None, base=None):
        """D = xi P, S = z Q, V = Q - (1 + s) P; with dv the derivative of the same map"""
        res, z0 = [], xi0 * xi0
        a = v if dv is None else dv
        P = [a[i] / xi0 for i in range(no)]
        res += P
        for i, mu in enumerate(odd):
            s = 1 + acb(0, mu) * wv
            t = a[no + i] / z0 - s * P[i]
            if dv is not None:
                t = t - acb(0, mu) * dw * (v[i] / xi0)
            res.append(t)
        for j, nu in enumerate(even):
            res.append(a[2 * no + j] - (1 if nu == 0 and dv is None else 0))
        return res
    wp, wb = winf * p[1], winf * hull[1]
    vals = convert(vp, wp)
    cols = [convert(vb, wb, dirs[k], winf * T[1][k]) for k in range(m)]
    return vals, wp, cols, [winf * T[1][k] for k in range(m)]


def iv(x):
    """an interval of rationals containing the real ball x"""
    lo, hi = x.lower().man_exp(), x.upper().man_exp()
    return tuple(Fraction(int(a)) * Fraction(2) ** int(e) for a, e in (lo, hi))


def real_rows(vals, w):
    return [f(v) for v in vals for f in (lambda t: iv(t.real), lambda t: iv(t.imag))] + [iv(w)]


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 3 or args[0] not in ("start", "at", "path"):
        print(__doc__)
        return 2
    with open(args[1]) as fh:
        bx = json.load(fh)
    r0, arg, rho, xi1 = bx["path"]
    if args[0] == "path":
        a, b = re.fullmatch(r"(\d+)pi/(\d+)", arg).groups()
        us = [(r0, "r0")] + [(v, f"ray{v}") for v in (opt("via").split(",") if opt("via") else [])] + [(rho, "ray")]
        lines = [f"phi {2 * int(a)} {b}", "# |u| = 1/r^2 at |xi| = " + ", ".join(v for v, _ in us)]
        uu = [Fraction(1) / Fraction(v) ** 2 for v, _ in us]
        num = [f"{v.numerator}/{v.denominator}" for v in uu]
        lines += [f"ray {num[i]} {num[i + 1]} {us[i + 1][1]}" for i in range(len(us) - 1)]
        lines.append(f"arc {num[-1]} 0 " + " ".join(f"{k / 8} arc{k}" for k in range(1, 9)))
        if xi1 != rho:
            v = Fraction(1) / Fraction(xi1) ** 2
            lines.append(f"real {num[-1]} {v.numerator}/{v.denominator} end")
        with open(os.path.join(args[2], "path.txt"), "w") as fh:
            fh.write("\n".join(lines) + "\n")
        print("\n".join(lines))
        return 0
    ws = opt("w", "1e-6,1e-7,1e-8").split(",")
    ch = chart(bx, opt("h", "1e-20"), ws)
    vals, w, cols, wcol = enclosures(ch, opt("r", r0) if args[0] == "at" else r0, arg, opt("mutate"))
    x = real_rows(vals, w)
    C = [real_rows(c, wc) for c, wc in zip(cols, wcol)]
    m = len(C)
    print(f"  y(p^) radius {max(float(S.rad(v)) for v in x):.2e}; columns: largest entries "
          + " ".join(f"{max(float(abs(S.mid(v))) for v in c):.2e}" for c in C)
          + f", largest radius {max(float(S.rad(v)) for c in C for v in c):.2e}")
    if args[0] == "at":
        with open(args[2], "w") as fh:
            json.dump(dict(ch, r=opt("r"), x=[[str(a) for a in v] for v in x],
                           V=[[[str(a) for a in v] for v in c] for c in C]), fh)
        return 0
    n = len(x)
    head = (f"# {os.path.basename(args[1])}: p^, X' h = {opt('h', '1e-20')}, w/h = {','.join(ws)}, "
            f"mutate {opt('mutate')}\n")
    with open(os.path.join(args[2], "point.txt"), "w") as fh:
        fh.write(head + f"dim {n}\n" + "".join(f"x {i} {S.iv_line(v)}\n" for i, v in enumerate(x)))
        fh.write("".join(f"C {i} {i} 1 1\nr0 {i} 0 0\n" for i in range(n)))
    with open(os.path.join(args[2], "c1.txt"), "w") as fh:
        fh.write(head + f"dim {n}\ncols {m}\n" + "".join(f"x {i} {S.iv_line(v)}\n" for i, v in enumerate(x)))
        for key in ("C", "D"):
            fh.write("".join(f"{key} {i} {j} {S.iv_line(C[j][i])}\n" for i in range(n) for j in range(m)))
        for j in range(m):
            v = Fraction(ch["X"][j])
            fh.write(f"r0 {j} {S.iv_line((-v, v))}\n")
    with open(os.path.join(args[2], "chart.json"), "w") as fh:
        json.dump(ch, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
