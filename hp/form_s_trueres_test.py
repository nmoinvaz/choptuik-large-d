#!/usr/bin/env python3
"""Planted truth for form_s_nk's trueres (#1222, Amendment 3): the true residual |F + J s| / |F| of a stored step by the
central difference product at h = 2^-140, on a stub system with a known Jacobian.

The stub: F(z0 + d) = F0 + J d + q d^2 + t d^3 (elementwise powers), J = U diag(sigma) V^T of size n at 120 digits, sigma a
bulk from 1 to 1e-3 and --weak near-null values down to 1e-40, the exact step s* in the weak subspace with entries about
5e-16 and F0 = -J s* (about 1e-55, the size of the D 10000 residual), q and t of order one. F is evaluated at 160 digits
and rounded to eight parts, plus noise of 2^-424 per entry (the cancellation noise of a residual whose terms are order
one). The state z0 has eight parts.

Pass (each prints; exit 1 on any failure):
  P1 s*: central 2^-140 rho at most --bar (1e-30)
  P2 s* + a planted weak-direction error whose exact true residual is --plant (1e-28): rho within 10% of --plant
  P3 control s* x 1.001: rho within 1e-3 of 1e-3; s* x -1: rho within 1e-3 of 2
  P4 the forward difference at 2^-210 (the solves' product) on s*: rho at least 100 x P1's bar (its truncation
     (h/2) q s^2 is about 1e-24 of |F|), so the check sees an operator error
  P5 end to end: cmd_trueres on step files, items s*, s*@-1, s*@1.001, s*~(s* + e): the records match P1-P3, the
     difference's product is |J e| / |F| to 10%, and --also f210 gives P4's forward rho within a factor 2
  P6 a step saved at another state is refused
Control (--mutate fwd): P1 with the forward difference at 2^-210 must fail (exit 1).

    python3 form_s_trueres_test.py [--n 16] [--weak 3] [--bar 1e-30] [--plant 1e-28] [--mutate none|fwd]
"""
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import form_s_nk as fn  # noqa: E402
from form_s_nk_test import orth, opts  # noqa: E402


def split8(x):
    out = []
    for _ in range(8):
        f = float(x)
        out.append(f)
        x -= mp.mpf(f)
    return out


def parts_of(v):
    """an mpmath vector as eight float64 part arrays"""
    P = np.zeros((8, len(v)))
    for i in range(len(v)):
        P[:, i] = split8(v[i])
    return tuple(np.ascontiguousarray(P[q]) for q in range(8))


def vec_of(parts):
    return mp.matrix([mp.fsum(mp.mpf(float(p[i])) for p in parts) for i in range(len(parts[0]))])


class Stub:
    """the stub system: residual_s of eight parts"""

    def __init__(self, z0, F0, J, q, t, rng):
        self.z0, self.F0, self.J, self.q, self.t, self.rng = z0, F0, J, q, t, rng

    def residual_s(self, z):
        d = vec_of(z) - self.z0
        F = self.F0 + self.J * d
        for i in range(len(F)):
            F[i] += self.q[i] * d[i] ** 2 + self.t[i] * d[i] ** 3 + mp.mpf(float(self.rng.uniform(-1, 1))) * mp.mpf(2) ** -424
        return parts_of(F)


def main():
    pos, o = opts(sys.argv[1:], dict(n="16", weak="3", bar="1e-30", plant="1e-28", mutate="none"))
    n, nw = int(o["n"]), int(o["weak"])
    bar, plant = float(o["bar"]), float(o["plant"])
    rng = np.random.default_rng(1222)
    mp.mp.dps = 160
    U, V = orth(n, rng), orth(n, rng)
    sig = [mp.mpf(10) ** (-3 * i / (n - nw - 1)) for i in range(n - nw)]
    sig += [mp.mpf(10) ** (-40 + i * 0.5) for i in range(nw)]  # 1e-40 up
    J = U * mp.diag(sig) * V.T
    # s* in the weak subspace (the last nw columns of V), entries about 5e-16
    c = [mp.mpf(float(x)) for x in rng.uniform(0.5, 1.0, nw)]
    sstar = mp.matrix(n, 1)
    for k in range(nw):
        sstar += c[k] * mp.mpf("5e-16") * V[:, n - nw + k]
    F0 = -(J * sstar)
    z0 = mp.matrix([mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)])
    q = [mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)]
    t = [mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)]
    stub = Stub(z0, F0, J, q, t, rng)
    z8 = parts_of(z0)
    F8 = fn._o8(fn.parts_n(stub.residual_s(z8), 8))
    nF = float(mp.sqrt((F0.T * F0)[0]))
    ok = True
    out = []

    def check(name, cond, text):
        nonlocal ok
        ok = ok and bool(cond)
        out.append(f"  {name} {'PASS' if cond else 'FAIL'}: {text}")

    def rho_of(sv, hexp, central):
        jv = fn.Jvp(stub, z8, F8, hexp=hexp, central=central)
        return fn.rel_resid(F8, jv(parts_of(sv)))
    cen, hx = (o["mutate"] != "fwd"), (140 if o["mutate"] != "fwd" else 210)
    r1 = rho_of(sstar, hx, cen)
    check("P1", r1 <= bar, f"s*: rho {r1:.2e} at {'central 2^-140' if cen else 'forward 2^-210 (mutated)'}, bar {bar:g}")
    # P2: the error e = delta V_weak0 has J e = delta sigma_w v: delta from the exact true residual plant * |F|
    k0 = n - nw
    e = (plant * nF / sig[k0]) * V[:, k0]
    ex = float(mp.sqrt(((J * e).T * (J * e))[0])) / nF
    r2 = rho_of(sstar + e, hx, cen)
    check("P2", abs(r2 / ex - 1) <= 0.1, f"s* + planted weak-direction error: exact rho {ex:.3e}, measured {r2:.3e}")
    r3, r3f = rho_of(sstar * mp.mpf("1.001"), hx, cen), rho_of(-sstar, hx, cen)
    check("P3", abs(r3 - 1e-3) <= 1e-6 and abs(r3f - 2) <= 1e-3, f"controls: x1.001 rho {r3:.6e} (1e-3), x-1 rho {r3f:.6e} (2)")
    r4 = rho_of(sstar, 210, False)
    check("P4", r4 >= 100 * bar, f"the forward difference at 2^-210 on s*: rho {r4:.2e}, at least {100 * bar:g} (the operator's error)")
    # P5: cmd_trueres end to end on step files
    with tempfile.TemporaryDirectory() as td:
        st = fn.blob8(z8)
        e2 = (plant * nF / sig[k0]) * V[:, k0]
        for name, sv in (("s", sstar), ("s2", sstar + e2)):
            fn.save_step(os.path.join(td, name + ".npz"), parts_of(sv), j=1, state=st)
        orig = fn.systems
        fn.systems = lambda *a, **k: (z8, dict(D_str="stub"), None, stub)
        try:
            args = ["start.npz", td, "--allow_unraw", "--hexp", str(hx), "--central", "1" if cen else "0", "--also", "f210", "--items",
                    f"A={td}/s.npz,Aflip={td}/s.npz@-1,Ascale={td}/s.npz@1.001,Ad={td}/s2.npz~{td}/s.npz"]
            fn.cmd_trueres(args)
        finally:
            fn.systems = orig
        recs = {r["name"]: r for r in map(json.loads, open(os.path.join(td, "trueres.jsonl")))}
        pj = recs["Ad"]["jf"]
        rf = recs["A"]["rho_f210"]
        check("P5", recs["A"]["rho"] <= bar and abs(recs["Aflip"]["rho"] - 2) <= 1e-3 and abs(recs["Ascale"]["rho"] - 1e-3) <= 1e-6
              and abs(pj / ex - 1) <= 0.1 and 0.5 <= rf / r4 <= 2 and recs["A"]["kind"] == "resid" and recs["Ad"]["kind"] == "prod",
              f"cmd_trueres: rho {recs['A']['rho']:.2e}, flip {recs['Aflip']['rho']:.6f}, x1.001 {recs['Ascale']['rho']:.6e}, "
              f"|J e|/|F| {pj:.3e} (exact {ex:.3e}), --also f210 rho {rf:.2e} (P4's {r4:.2e})")
        # a step made at another state is refused
        fn.save_step(os.path.join(td, "bad.npz"), parts_of(sstar), j=1, state="0" * 40)
        fn.systems = lambda *a, **k: (z8, dict(D_str="stub"), None, stub)
        try:
            fn.cmd_trueres(["start.npz", td, "--allow_unraw", "--hexp", str(hx), "--items", f"B={td}/bad.npz"])
            refused = False
        except SystemExit:
            refused = True
        finally:
            fn.systems = orig
        check("P6", refused, "a step made at another state is refused")
    print(f"trueres planted: n {n}, weak {nw} (1e-40 up), |F| {nF:.2e}, |s*| 5e-16; mutate {o['mutate']}")
    print("\n".join(out))
    print(f"check {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
