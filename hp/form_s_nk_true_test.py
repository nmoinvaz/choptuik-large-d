#!/usr/bin/env python3
"""Planted truth for gcr_q's stop on the true residual (judge) and for its wiring in nk_solve (#1222, Amendment 4).

The system (form_s_nk_test.py's): A = U diag(sigma) V^T of size n at 160 digits, a bulk from 1 to 1e-3 and --weak
near-null values down to 10^-cond; the preconditioner the QDLu of A + E, E a rank-2 row change (the projector's two
rows) and a relative drift --drift. A finite difference's product has the error of its quadratic term: with u' = u / a,
a a power of two with max |u'| in [1/2, 1), F(z + h u') - F(z) over h is A u' + h q o u'^2 + ..., so the product is
A u + a h q o u'^2, q of order one. Relative to the weakest direction's product that is h / sigma_min, and the recurrence
r -= c w, which takes every product as exact, then drifts from b - A x by many times that: the recurred |r| passes its
stop while the true one sits far above (the D 10000 solve: 2.9e-32 against 1.75e-22).

Part 1 (gcr_q alone): the product is A u + a eps sigma_min q o u'^2, eps = --eps_g (eps_j for the judge), with the
exact A. The true residual is |b - A x| / |b| with the linear A.
  T1 the old stop (no judge, res_tol --bar): converged, exact rho >= 1e-26 and >= 1e6 x its rr (it stops early)
  T2 the new stop: converged, exact rho <= --bar, >= 2 judges, first judged rho within 10% of T1's exact rho, last
     judged within 2x of the exact one when that is >= 1e-44
  T3 eps = 0: the new stop returns the old stop's x bit for bit, the same products, 1 judge
  T4 judge with a floor (rounding-like noise of 1e-26 |b|, a function of its argument): not converged,
     true_stalled, 4 to 8 judges
  T5 --max 8: not converged, 8 products
Part 2 (nk_solve and the real difference Jvp): F(z0 + d) = F0 + J d + q d^2 + t d^3 (elementwise powers) with F0 = -J s*,
s* in the weak subspace at about 5e-16, the residual's rounding noise 2^-424 per entry, a function of the argument
(a hash of its parts), the solve's forward difference at h = 2^-(--solve_hexp), the judge's central difference at
2^-(--judge_hexp). The stub's weak values (down to 1e-30) are the part 1 system's: the stop is tested where the old one
can stop.
  T6a old stop: converged, exact rho >= 100 --bar and >= 1e3 x its rr
  T6b new stop: converged, exact rho <= --bar, >= 2 judges, first judged rho within 10% of T6a's exact rho
  T7 the solve's own operator the central difference at the judge's h: the new stop equals the old one bit for bit, 1
     judge, exact rho <= --bar
--mutate skip|noproj|judgeG (gcr_q's true_mutate; the whole script must exit 1).

    python3 form_s_nk_true_test.py [--n 40] [--cond 30] [--weak 4] [--drift 1e-8] [--bar 1e-30] [--eps_g 1e-24]
        [--solve_hexp 125] [--judge_hexp 80] [--part gcr|stub|all] [--mutate none|skip|noproj|judgeG]

Exit 1 when any check fails.
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import form_s_nk as fn  # noqa: E402
from form_s_nk_test import of_parts, opts, orth, to_parts  # noqa: E402
from form_s_trueres_test import Stub, parts_of, vec_of  # noqa: E402


def norm(v):
    return mp.sqrt(mp.fsum(x * x for x in v))


def same(x, y):
    return all(np.array_equal(np.asarray(a), np.asarray(b)) for a, b in zip(fn.parts_n(x, 8), fn.parts_n(y, 8)))


def build(o, seed, dps):
    """the system: (A as an mpmath matrix, V, sigma, the preconditioner callable, the generator)"""
    from multidouble import QDLu
    n, nw = int(o["n"]), int(o["weak"])
    cond, drift = float(o["cond"]), float(o["drift"])
    rng = np.random.default_rng(seed)
    mp.mp.dps = dps
    U, V = orth(n, rng), orth(n, rng)
    sig = [mp.mpf(10) ** (-3 * i / (n - nw - 1)) for i in range(n - nw)]
    sig += [mp.mpf(10) ** (-cond * (i + 1) / nw) for i in range(nw)]
    A = U * mp.diag(sig) * V.T
    E = mp.matrix(n, n)
    for r in (n - 2, n - 1):
        for j in range(n):
            E[r, j] = mp.mpf(float(rng.standard_normal())) * 1e-3
    for i in range(n):
        for j in range(n):
            E[i, j] += A[i, j] * mp.mpf(float(rng.uniform(-1, 1))) * drift
    lu = QDLu(*to_parts(A + E))

    def precond(r):
        return tuple(np.asarray(p) for p in lu.solve(*[np.ascontiguousarray(np.asarray(x)) for x in r]))
    return A, V, sig, precond, rng


class Op:
    """A u + a eps sigma_min q o u'^2, u' = u / a: the forward difference's truncation, eps relative to the weakest
    direction's product"""

    def __init__(self, A, q, eps, smin):
        self.A, self.q, self.eps, self.smin = A, q, eps, smin

    def __call__(self, uv):
        w = self.A * uv
        if self.eps:
            m = max(abs(x) for x in uv)
            a = mp.mpf(2) ** int(mp.ceil(mp.log(m, 2))) if m > 0 else mp.mpf(1)
            uh = uv / a
            w = w + a * self.eps * self.smin * mp.matrix([self.q[i] * uh[i] * uh[i] for i in range(len(uv))])
        return w


class FloorOp(Op):
    """Op plus noise of norm floor |b|, a function of the argument: a judge that cannot resolve below its floor"""

    def __init__(self, A, q, eps, smin, floor, nb):
        super().__init__(A, q, eps, smin)
        self.floor, self.nb = floor, nb

    def __call__(self, uv):
        w = super().__call__(uv)
        h = hashlib.sha1(repr([mp.nstr(x, 60) for x in uv]).encode())
        rng = np.random.default_rng(int.from_bytes(h.digest()[:8], "little"))
        c = self.floor * self.nb * mp.sqrt(mp.mpf(3) / len(uv))
        return w + mp.matrix([c * mp.mpf(float(x)) for x in rng.uniform(-1, 1, len(uv))])


class DetStub(Stub):
    """the trueres test's stub with the rounding noise a function of the argument (a hash of its parts)"""

    def residual_s(self, z):
        h = hashlib.sha1()
        for p in z:
            h.update(np.ascontiguousarray(p).tobytes())
        rng = np.random.default_rng(int.from_bytes(h.digest()[:8], "little"))
        d = vec_of(z) - self.z0
        F = self.F0 + self.J * d
        for i in range(len(F)):
            F[i] += self.q[i] * d[i] ** 2 + self.t[i] * d[i] ** 3 + mp.mpf(float(rng.uniform(-1, 1))) * mp.mpf(2) ** -424
        return parts_of(F)


class Checks:
    def __init__(self, out):
        self.out, self.ok = out, True

    def __call__(self, name, cond, text):
        self.ok = self.ok and bool(cond)
        self.out.append(f"  {name} {'PASS' if cond else 'FAIL'}: {text}")


def part_gcr(o, out):
    n, bar, eps = int(o["n"]), float(o["bar"]), float(o["eps_g"])
    mut = o["mutate"]
    A, V, sig, precond, rng = build(o, 1117, 120)
    Aq = to_parts(A)
    Aex = mp.matrix([[mp.fsum(mp.mpf(float(Aq[q][i, j])) for q in range(4)) for j in range(n)] for i in range(n)])
    q = mp.matrix([mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)])
    bq = to_parts(mp.matrix([mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)]))
    bv = of_parts(bq)
    nb = norm(bv)
    smin = sig[-1]

    def rho_ex(x):
        return float(norm(bv - Aex * of_parts(x)) / nb)

    def run(opG, opJ=None, mx=25):
        ap = lambda u: to_parts(opG(of_parts(u)))
        jd = None if opJ is None else (lambda x: to_parts(bv - opJ(of_parts(x))))
        return fn.gcr_q(ap, precond, bq, max_products=mx, res_tol=bar, step_tol=1e-12, judge=jd, true_mutate=mut)

    G, G0 = Op(Aex, q, eps, smin), Op(Aex, q, 0, smin)
    Jd = G if mut == "judgeG" else Op(Aex, q, float(o["eps_j"]), smin)
    check = Checks(out)
    x1, i1 = run(G)
    r1 = rho_ex(x1)
    check("T1", i1["converged"] and r1 >= 1e-26 and r1 >= 1e6 * i1["res"][-1],
          f"old stop: {i1['products']} products, converged {i1['converged']}, rr {i1['res'][-1]:.2e}, exact rho {r1:.2e}")
    x2, i2 = run(G, Jd)
    r2 = rho_ex(x2)
    js = [v["rho"] for v in i2["judges"]]
    check("T2", i2["converged"] and r2 <= bar and len(js) >= 2 and i2["products"] <= 25 and js and abs(js[0] / r1 - 1) <= 0.1
          and (r2 < 1e-44 or abs(js[-1] / r2 - 1) <= 1.0),
          f"new stop: {i2['products']} products, converged {i2['converged']}, judged rho {', '.join(f'{v:.2e}' for v in js)}, "
          f"exact rho {r2:.2e} (T1's {r1:.2e}, first judge {js[0] / r1 if js else float('nan'):.3f} of it)")
    x3, i3 = run(G0)
    x4, i4 = run(G0, Op(Aex, q, float(o["eps_j"]), smin))
    check("T3", same(x3, x4) and i3["products"] == i4["products"] and len(i4["judges"]) == 1,
          f"eps 0: old {i3['products']} products, new {i4['products']} products, {len(i4['judges'])} judges, "
          f"x bit for bit {same(x3, x4)}")
    x5, i5 = run(G, FloorOp(Aex, q, float(o["eps_j"]), smin, 1e-26, nb), mx=60)
    check("T4", not i5["converged"] and i5.get("true_stalled") and 4 <= len(i5["judges"]) <= 8,
          f"judge floor 1e-26: converged {i5['converged']}, true_stalled {bool(i5.get('true_stalled'))}, "
          f"{len(i5['judges'])} judges, judged rho {', '.join(f'{v['rho']:.1e}' for v in i5['judges'])}")
    x6, i6 = run(G, Jd, mx=8)
    check("T5", not i6["converged"] and i6["products"] == 8, f"--max 8: converged {i6['converged']}, {i6['products']} products")
    out.append(f"  part 1: n {n}, cond 1e{float(o['cond']):g}, eps {eps:g} (judge {float(o['eps_j']):g}) of sigma_min {float(smin):.1e}, "
               f"bar {bar:g}")
    return check.ok


def part_stub(o, out):
    n, nw, bar = int(o["n"]), int(o["weak"]), float(o["bar"])
    mut = o["mutate"]
    J, V, sig, pc, rng = build(o, 1222, 160)
    c = [mp.mpf(float(x)) for x in rng.uniform(0.5, 1.0, nw)]
    sstar = mp.matrix(n, 1)
    for k in range(nw):
        sstar += c[k] * mp.mpf("5e-16") * V[:, n - nw + k]
    F0 = -(J * sstar)
    z0 = mp.matrix([mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)])
    q = [mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)]
    t = [mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)]
    stub = DetStub(z0, F0, J, q, t, rng)
    z8 = parts_of(z0)
    F8 = fn._o8(fn.parts_n(stub.residual_s(z8), 8))
    nF = norm(F0)
    sh, jh = int(o["solve_hexp"]), int(o["judge_hexp"])

    def rho_ex(d):
        return float(norm(F0 + J * vec_of(d)) / nF)

    def run(true_tol=0.0, hexp=sh, central=False):
        return fn.nk_solve(stub, z8, F8, pc, res_tol=bar, step_tol=1e-12, max_products=25, hexp=hexp, central=central,
                           true_tol=true_tol, judge_hexp=jh, true_mutate=mut)
    check = Checks(out)
    d1, i1 = run()
    r1 = rho_ex(d1)
    check("T6a", i1["converged"] and r1 >= 100 * bar and r1 >= 1e3 * i1["res"][-1],
          f"old stop, forward 2^-{sh}: {i1['products']} products, converged {i1['converged']}, rr {i1['res'][-1]:.2e}, "
          f"exact rho {r1:.2e}")
    d2, i2 = run(true_tol=bar)
    r2 = rho_ex(d2)
    js = [v["rho"] for v in i2["judges"]]
    check("T6b", i2["converged"] and r2 <= bar and len(js) >= 2 and i2["products"] <= 25 and js and abs(js[0] / r1 - 1) <= 0.1,
          f"new stop: {i2['products']} products, converged {i2['converged']}, judged rho {', '.join(f'{v:.2e}' for v in js)}, "
          f"exact rho {r2:.2e} (T6a's {r1:.2e}, first judge {js[0] / r1 if js else float('nan'):.3f} of it)")
    d3, i3 = run(hexp=jh, central=True)
    d4, i4 = run(true_tol=bar, hexp=jh, central=True)
    r4 = rho_ex(d4)
    check("T7", same(d3, d4) and i3["products"] == i4["products"] and len(i4["judges"]) == 1 and r4 <= bar,
          f"central 2^-{jh} as the solve's operator: old {i3['products']} products, new {i4['products']} products, "
          f"{len(i4['judges'])} judges, d bit for bit {same(d3, d4)}, exact rho {r4:.2e}")
    out.append(f"  part 2: stub n {n}, weak {nw} (1e-{float(o['cond']):g} up), |F| {float(nF):.2e}, bar {bar:g}")
    return check.ok


def main():
    pos, o = opts(sys.argv[1:], dict(n="40", cond="30", weak="4", drift="1e-8", bar="1e-30", eps_g="1e-24", eps_j="1e-40",
                                    solve_hexp="125", judge_hexp="80", part="all", mutate="none"))
    out, ok = [], True
    if o["part"] in ("gcr", "all"):
        ok = part_gcr(o, out) and ok
    if o["part"] in ("stub", "all"):
        ok = part_stub(o, out) and ok
    print(f"gcr_q judge planted; mutate {o['mutate']}")
    print("\n".join(out))
    print(f"check {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
