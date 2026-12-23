#!/usr/bin/env python3
"""Checks of certify_M_sys.SysM(9) before the M = 9 multiprecision solve (#360), at 256 bits on random states.

1. Embedding: the equations of harmonics 1 to 7 (D, S with |mu| <= 7, C with |nu| <= 8) equal SysM(7)'s to 1e-60 on a
   state with harmonic 9 zero (D_9 = S_9 = C_10 = 0) that does not source it either. SysM(7) drops E_10, D_9' and
   (C E)_10, which the harmonics up to 7 feed, so the state has E_10 = (C E)_10 = (C S)_9 = 0 (solved for D_7, C_8, S_7,
   and the same at negative harmonics). Without that condition the two differ; the difference is printed.
2. rhs against inner_np.Inner.rhs at M = 9 (double precision, a second implementation).
3. lin against a central difference of rhs, and lin_unit against lin on every unit vector.

    python3 m9_sys_check.py                     exit 0 if all pass
    python3 m9_sys_check.py --mutate=coupling   one coupling sign of SysM(9) flipped: must exit 1
"""
import os
import sys

import numpy as np
from flint import acb, acb_series, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "inner_stokes"))
import certify_M_sys as CS  # noqa: E402
import inner_np as IN  # noqa: E402

XI = 0.15 + 0.07j
W = 3.8


def main():
    mutate = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")]
    if mutate not in ([], ["coupling"]):
        raise SystemExit("--mutate=coupling is the only mutation")
    ctx.prec = 256
    rng = np.random.default_rng(9)
    s7, s9 = CS.SysM(7), CS.SysM(9)
    xi, w, zero = acb(XI), acb(W), acb(0)

    def rnd():
        return acb(complex(*rng.normal(size=2)))

    def rhs9(Y):
        CS.MUTATE.update(mutate)
        try:
            return s9.rhs(Y, xi, 1 / xi, zero)
        finally:
            CS.MUTATE.clear()

    def embed(y7):
        D, S, C, _ = s7.unpack(y7)
        D9, S9, C9 = dict(D), dict(S), dict(C)
        D9.update({9: zero, -9: zero})
        S9.update({9: zero, -9: zero})
        C9.update({10: zero, -10: zero})
        return s9.pack(D9, S9, C9, y7[s7.nd])

    def diff(y7):
        F7, _ = s7.rhs(y7, xi, 1 / xi, zero)
        F9, _ = rhs9(embed(y7))
        return max(float(abs(F9[s9.idx[k]] - F7[s7.idx[k]]).upper()) for k in s7.keys)

    D = {m: rnd() for m in s7.ODD}
    S = {m: rnd() for m in s7.ODD}
    C = {v: rnd() for v in s7.EVEN}
    generic = diff(s7.pack(D, S, C, w))
    for g in (1, -1):
        D[7 * g] = (-D[5 * g] * D[5 * g] / (2 * D[3 * g])).mid()
    E = {k: v / 2 for k, v in CS.pr(D, D, s7.EVEN, zero).items()}
    for g in (1, -1):
        C[8 * g] = (-sum((C[a * g] * E[(10 - a) * g] for a in (2, 4, 6)), zero) / E[2 * g]).mid()
    for g in (1, -1):
        S[7 * g] = (-sum((C[a * g] * S[(9 - a) * g] for a in (4, 6, 8)), zero) / C[2 * g]).mid()
    e_emb = diff(s7.pack(D, S, C, w))
    ok = e_emb < 1e-60
    print(f"embedding: SysM(9) - SysM(7) on harmonics 1..7, harmonic 9 zero and unsourced: {e_emb:.1e} "
          f"{'ok' if ok else 'MISMATCH'}")
    print(f"  (the same on a generic state with harmonic 9 zero, where the truncations differ: {generic:.1e})")

    Fh = {mu: complex(*rng.normal(size=2)) for mu in s9.ODD}
    m = IN.Inner(9, W, Fh, True)
    Yc = rng.normal(size=s9.nd) + 1j * rng.normal(size=s9.nd)
    ref = m.rhs(XI, Yc)
    Y = [acb(complex(y)) for y in Yc] + [w]
    F, cache = rhs9(Y)
    e_np = max(abs(complex(F[i].mid()) - ref[i]) / (1 + abs(ref[i])) for i in range(s9.nd))
    good = e_np < 1e-13
    ok &= good
    print(f"SysM(9) vs inner_np.Inner.rhs (double): {e_np:.1e} {'ok' if good else 'MISMATCH'}")

    V = [rnd() for _ in range(s9.nd)] + [acb(0.3)]
    hh = arb("1e-30")
    CS.MUTATE.update(mutate)
    Lv = s9.lin(cache, V, xi, 1 / xi, zero)
    CS.MUTATE.clear()
    Fp, _ = rhs9([Y[i] + hh * V[i] for i in range(s9.n)])
    Fm, _ = rhs9([Y[i] - hh * V[i] for i in range(s9.n)])
    e_lin = max(float(abs((Fp[i] - Fm[i]) / (2 * hh) - Lv[i]).upper()) / (1 + float(abs(Lv[i]).upper()))
                for i in range(s9.nd))
    good = e_lin < 1e-40
    ok &= good
    print(f"lin vs central difference: {e_lin:.1e} {'ok' if good else 'MISMATCH'}")

    ctx.cap = 6
    Ys = [acb_series([rnd() for _ in range(6)], prec=6) for _ in range(s9.nd)] + [acb_series([w], prec=6)]
    xs, zs = acb_series([acb(XI), acb(0.01, 0.02)], prec=6), acb_series([0], prec=6)
    CS.MUTATE.update(mutate)
    _, cache = s9.rhs(Ys, xs, 1 / xs, zs)
    e_unit = 0.0
    for j in range(s9.n):
        a = s9.lin(cache, [acb_series([1 if i == j else 0], prec=6) for i in range(s9.n)], xs, 1 / xs, zs)
        b = s9.lin_unit(cache, j, xs, 1 / xs, zs)
        for i in range(s9.nd):
            e_unit = max([e_unit] + [float(abs(c).upper()) for c in (a[i] - b[i]).coeffs()])
    CS.MUTATE.clear()
    good = e_unit < 1e-60
    ok &= good
    print(f"lin_unit vs lin on all unit vectors (series): {e_unit:.1e} {'ok' if good else 'MISMATCH'}")
    print("M9_SYS_CHECK " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
