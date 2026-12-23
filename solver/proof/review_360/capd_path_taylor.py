#!/usr/bin/env python3
"""An independent integration of the box path of Theorem A(7) (#360, item 2): Taylor series in python-flint (acb_series,
384 bits), the coefficients by Picard iteration, the step from the last coefficients. It keeps midpoints only, so it is
a numerical check of capd_flow's boxes, not a proof. It imports nothing from capd_flow/, flow_io.py, box_test.py or
the certificate.

    run <point.txt> <path.txt> <out.json> [--M=7] [--order=56] [--tol=1e-75] [--legs=N]
        [--cols=<c1.txt> --col=K --sign=1|-1 --h=1e-12] [--mutate=eq|start]
    compare <out.json> <box_point.log>
        every component of the state at every stop in out.json against the log's BOX interval
    jac <plus.json> <minus.json> <box_c1.log> <K> <h>
        (y(+h) - y(-h)) / 2h at every stop against the log's JAC column K

The start is the midpoint of point.txt's x lines (y+ at p^, |xi| = 0.0545). With --cols the start is moved by
sign * h * (the midpoint of column K of c1.txt's C lines), the first-order start at p^ + sign h T e_K. The state is
(P by label, V by label, c by label, w), each a (Re, Im) pair as in capd_flow's logs. The path is box_start.py's
file: `phi p q`, `ray ra rb tag` (u = r e^{-i phi}, r from ra to rb), `arc rho s0 s1 tag1 s2 tag2 ...`
(u = rho e^{-i phi (1 - s)}). The equations are section 1's, in tau = log u:
    dP/dtau = -W/2,  dV/dtau = -(u (W + [c W]) + G)/2,  dc/dtau = -z [C E]/2,  w constant.
--mutate=eq writes the 2 of G as 2.000001 and --mutate=start moves Re P_1 at the start by 1e-30; compare must fail
on each (exit 3).
"""
import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
from flint import acb, acb_series, arb, ctx

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import la  # noqa: E402


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


def arbfr(f):
    return arb(f.numerator) / arb(f.denominator)


def tofr(s):
    m, _, e = s.partition("e")
    return Fraction(m) * Fraction(10) ** int(e or 0)


class Sys:
    def __init__(self, M, two=2):
        self.M, self.two = M, two
        self.O = list(range(-M, M + 1, 2))
        self.E = list(range(-M - 1, M + 2, 2))
        self.NO, self.NE = len(self.O), len(self.E)
        self.NC = 2 * self.NO + self.NE
        Oset, Eset = set(self.O), set(self.E)
        self.eo = {m: [(n, m - n) for n in self.E if (m - n) in Oset] for m in self.O}
        self.ee = {n: [(a, n - a) for a in self.E if (n - a) in Eset] for n in self.E}
        self.pp = {n: [(a, n - a) for a in self.O if (n - a) in Oset] for n in self.E}

    def dtau(self, z, w, u, zz):
        """d(P, V, c)/d tau, in the order P, V, c, from the series z"""
        NO, O, E = self.NO, self.O, self.E
        P, V, c = dict(zip(O, z[:NO])), dict(zip(O, z[NO:2 * NO])), dict(zip(E, z[2 * NO:]))
        zero = acb_series([0])
        s = {m: acb(0, 1) * m * w for m in O}
        Q = {m: V[m] + (1 + s[m]) * P[m] for m in O}

        def eo(X, Y):
            return {m: sum((X[n] * Y[k] for n, k in self.eo[m]), zero) for m in O}
        W = {m: V[m] + t for m, t in eo(c, Q).items()}
        cW = eo(c, W)
        C = {n: c[n] + (1 if n == 0 else 0) for n in E}
        Eh = {n: sum((P[a] * P[b] for a, b in self.pp[n]), zero) / 2 for n in E}
        CE = {n: sum((C[a] * Eh[b] for a, b in self.ee[n]), zero) for n in E}
        CEP = eo(CE, P)
        G = {m: -(self.two + s[m]) * Q[m] - (1 + s[m]) * W[m] + CEP[m] for m in O}
        return ([-W[m] / 2 for m in O] + [-(u * (W[m] + cW[m]) + G[m]) / 2 for m in O]
                + [-(zz * CE[n]) / 2 for n in E])


def horner(coeffs, h):
    r = coeffs[-1]
    for a in reversed(coeffs[:-1]):
        r = r * h + a
    return r


def size(v):
    return float(abs(v).upper())


def step_series(S, y, w, kind, p, n, phi):
    """the Taylor coefficients (lists of acb, one per component) of the solution from the point p of the leg"""
    ctx.cap = n + 1
    if kind == "ray":
        e = la.cexp(acb(0, -1) * phi)
        u = acb_series([arbfr(p) * e, e])
        f = acb_series([arbfr(p), 1]).inv()
    else:
        i_phi = acb(0, 1) * phi
        u0 = arbfr(S.rho) * la.cexp(-(i_phi * (1 - arbfr(p))))
        u = acb_series([0, i_phi]).exp() * u0
        f = acb_series([i_phi])
    zz = u.inv()
    ser = [acb_series([v]) for v in y]
    for j in range(n):
        ctx.cap = j + 2
        d = S.dtau(ser, w, u, zz)
        ser = [y[k] + (f * d[k]).integral() for k in range(S.NC)]
    ctx.cap = n + 1
    return [s.coeffs() + [acb(0)] * (n + 1 - len(s.coeffs())) for s in ser]


def integrate(S, y, w, legs, phi, order, tol, nlegs, log):
    stops, n = {}, order
    for li, (kind, a, b, tags) in enumerate(legs[:nlegs]):
        if kind == "ray":
            cur, goals = a, [(b, tags[0][1])]
        else:
            S.rho, cur, goals = a, b, tags
        steps = 0
        for target, name in goals:
            while cur != target:
                co = step_series(S, y, w, kind, cur, n, phi)
                scale = max(size(v) for v in y)
                h = None
                for k in (n, n - 1):
                    big = max(size(c[k]) for c in co)
                    if big > 0:
                        hk = la.fpow(tol * scale / big, 1.0 / k)
                        h = hk if h is None else min(h, hk)
                hh = Fraction(0.8 * h).limit_denominator(10 ** 15)
                d = target - cur
                step = d if abs(d) <= hh else (hh if d > 0 else -hh)
                t = arbfr(step)
                y = [horner(c, t) for c in co]
                y = [acb(v.real.mid(), v.imag.mid()) for v in y]
                cur += step
                steps += 1
            stops[name] = y
            log(f"leg {li + 1} ({kind}) stop {name}: {steps} steps so far in the leg")
    return stops


def dump(stops, w, M, fn):
    res = {t: [[v.real.str(70, radius=False), v.imag.str(70, radius=False)] for v in vec] for t, vec in stops.items()}
    res["w"] = w.real.str(70, radius=False)
    res["M"] = M
    with open(fn, "w") as fh:
        json.dump(res, fh)


def do_run(args):
    point, path, outfn = args
    M, order, tol = int(opt("M", "7")), int(opt("order", "56")), float(opt("tol", "1e-75"))
    mut = opt("mutate", "none")
    S = Sys(M, two=arb("2.000001") if mut == "eq" else 2)
    ctx.prec = 384
    x0 = {}
    for ln in open(point):
        t = ln.split()
        if t and t[0] == "x":
            x0[int(t[1])] = (tofr(t[2]) + tofr(t[3])) / 2
    if opt("cols"):
        K, sg, h = int(opt("col")), int(opt("sign")), tofr(opt("h", "1e-12"))
        for ln in open(opt("cols")):
            t = ln.split()
            if t and t[0] == "C" and int(t[2]) == K:
                x0[int(t[1])] += sg * h * (tofr(t[3]) + tofr(t[4])) / 2
    if mut == "start":
        x0[M + 1] += Fraction(1, 10 ** 30)
    y0 = [acb(arbfr(x0[2 * k]), arbfr(x0[2 * k + 1])) for k in range(S.NC)]
    w = acb(arbfr(x0[2 * S.NC]))
    legs, phi = [], None
    for ln in open(path):
        t = ln.split()
        if not t or t[0].startswith("#"):
            continue
        if t[0] == "phi":
            phi = arb.pi() * int(t[1]) / int(t[2])
        elif t[0] == "ray":
            legs.append(("ray", Fraction(t[1]), Fraction(t[2]), [(Fraction(t[2]), t[3])]))
        elif t[0] == "arc":
            tags = [(Fraction(t[i]), t[i + 1]) for i in range(3, len(t), 2)]
            legs.append(("arc", Fraction(t[1]), Fraction(t[2]), tags))
    t0 = time.time()

    def log(m):
        print(f"{time.time() - t0:8.1f}s {m}", flush=True)
    stops = integrate(S, y0, w, legs, phi, order, tol, int(opt("legs", "99")), log)
    dump(stops, w, M, outfn)
    return 0


def read_box(fn, kind):
    out = {}
    for ln in open(fn):
        t = ln.split()
        if kind == "BOX" and len(t) == 5 and t[0] == "BOX":
            out[t[1], int(t[2])] = (mp.mpf(t[3]), mp.mpf(t[4]))
        elif kind == "JAC" and len(t) == 6 and t[0] == "JAC":
            out[t[1], int(t[2]), int(t[3])] = (mp.mpf(t[4]), mp.mpf(t[5]))
    return out


def flat(vec):
    return [mp.mpf(x) for pair in vec for x in pair]


def do_compare(args):
    mp.mp.dps = 80
    mine = json.load(open(args[0]))
    box = read_box(args[1], "BOX")
    tags = [t for t in mine if t not in ("w", "M")]
    bad, worst, rows = 0, mp.mpf(0), []
    for t in tags:
        y = flat(mine[t]) + [mp.mpf(mine["w"])]
        out, depth = 0, mp.mpf(1)
        for i, v in enumerate(y):
            lo, hi = box[t, i]
            r = (hi - lo) / 2
            if not (lo <= v <= hi):
                out += 1
                worst = max(worst, (max(lo - v, v - hi)) / r)
            elif r > 0:
                depth = min(depth, min(v - lo, hi - v) / r)
        bad += out
        rows.append((t, len(y), out, depth))
        print(f"  {t:9s} {len(y)} components, outside the BOX: {out}, closest to an edge {mp.nstr(depth, 3)} radii "
              f"(1 = at the middle, 0 = on the edge)")
    print(f"PATH vs BOX: {len(tags)} stops, {bad} components outside"
          f"{'' if not bad else f', worst {mp.nstr(worst, 3)} radii beyond the edge'}: {'PASS' if not bad else 'FAIL'}")
    return 0 if not bad else 3


def do_jac(args):
    mp.mp.dps = 80
    pl, mi, log, K, h = json.load(open(args[0])), json.load(open(args[1])), args[2], int(args[3]), mp.mpf(args[4])
    jac = read_box(log, "JAC")
    tags = [t for t in pl if t not in ("w", "M")]
    bad = beside = 0
    for t in tags:
        a, b = flat(pl[t]) + [mp.mpf(pl["w"])], flat(mi[t]) + [mp.mpf(mi["w"])]
        n_out, far = 0, mp.mpf(0)
        for i in range(len(a)):
            v = (a[i] - b[i]) / (2 * h)
            lo, hi = jac[t, i, K]
            if not (lo <= v <= hi):
                n_out += 1
                far = max(far, max(lo - v, v - hi) / max((hi - lo) / 2, mp.mpf(10) ** -40))
        beside += n_out
        print(f"  {t:9s} column {K}: outside the JAC interval {n_out} of {len(a)}, farthest {mp.nstr(far, 3)} radii")
    print(f"CENTRAL DIFFERENCES vs JAC column {K} (h = {mp.nstr(h, 3)}): {beside} components outside: "
          f"{'PASS' if not beside else 'FAIL'}")
    return 0 if not beside else 3


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = {"run": (do_run, 3), "compare": (do_compare, 2), "jac": (do_jac, 5)}.get(args[0] if args else "")
    if not cmd or len(args) != cmd[1] + 1:
        print(__doc__)
        return 2
    return cmd[0](args[1:])


if __name__ == "__main__":
    sys.exit(main())
