#!/usr/bin/env python3
"""#1153: the quadratic predictor of pilot.py --prev --prev2 (pilot.extrapolate_quad) is the parabola through three states.

    python3 -I quad_check.py STATE_DIR [--threads 2] [--mutate=Dswap|zswap]

Bars, written before the first run:
- planted: on a cubic family z(D) = a + b (D - 3) + c (D - 3)^2 + e (D - 3)^3 of double-double vectors the prediction from D1, D2,
  D3 at D is z(D) - e (D - D1)(D - D2)(D - D3) (the parabola's own error, e's term), to 1e-28 of the largest |z|, at steps of
  the run with weights that are not dyadic (D1, D2, D3 -> D: 3.04, 3.0425, 3.0430 -> 3.03875; 3.03875, 3.04, 3.0425 -> 3.0375;
  3.0375, 3.03875, 3.04 -> 3.035; 3.035, 3.0375, 3.03875 -> 3.0325);
- real data, a retrodiction on the stored M 320 states of STATE_DIR (pilot_D3.0430, pilot_D3.0425, pilot_D3.043150, p5sr_D3.0400):
  the states at 3.04315, 3.0430 and 3.0425 predict D 3.040 (Delta of the truth to 12 digits, as the series gives it), on the
  plan of the 3.040 state. Control: the stored 3.040 state has |F| below 1e-20 on its plan. Bars: the largest |z| error (Delta
  excluded) of the parabola is at most 1/2 of the secant's from 3.0430 and 3.0425 (the start the run had), and so is its |F|.
--mutate=Dswap gives the predictor its first and third D the wrong way round, zswap its first and third state, and each check
then fails. Exit 0 when every check passes.
"""
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import pilot  # noqa: E402
from hpkernel.driver import dd_add, load  # noqa: E402

getcontext().prec = 60


def pred(z1, D1, z2, D2, z3, D3, D, mutate):
    """pilot.extrapolate_quad, with its inputs wrong on purpose under a mutation"""
    if mutate == "Dswap":
        D1, D3 = D3, D1
    if mutate == "zswap":
        z1, z3 = z3, z1
    return pilot.extrapolate_quad(z1[0], z1[1], D1, z2[0], z2[1], D2, z3[0], z3[1], D3, D)


def planted(mutate):
    rng = np.random.default_rng(1153)
    n = 4000
    a, b, c, e = (rng.standard_normal(n) for _ in range(4))
    al = a * 1e-17 * rng.standard_normal(n)  # a double-double with a live low word
    out = []

    def family(D):
        d = Decimal(repr(D)) - 3
        return [Decimal(float(a[i])) + Decimal(float(al[i])) + Decimal(float(b[i])) * d + Decimal(float(c[i])) * d * d
                + Decimal(float(e[i])) * d ** 3 for i in range(n)]

    def split(vals):
        h = np.array([float(v) for v in vals])
        return h, np.array([float(v - Decimal(float(w))) for v, w in zip(vals, h)])
    for D1, D2, D3, D in ((3.04, 3.0425, 3.0430, 3.03875), (3.03875, 3.04, 3.0425, 3.0375), (3.0375, 3.03875, 3.04, 3.035),
                          (3.035, 3.0375, 3.03875, 3.0325)):
        z1, z2, z3 = split(family(D1)), split(family(D2)), split(family(D3))
        h, l, (wa, wb) = pred(z1, D1, z2, D2, z3, D3, D, mutate)
        P = (Decimal(repr(D)) - Decimal(repr(D1))) * (Decimal(repr(D)) - Decimal(repr(D2))) * (Decimal(repr(D)) - Decimal(repr(D3)))
        want = [v - Decimal(float(e[i])) * P for i, v in enumerate(family(D))]
        err = max(abs(Decimal(float(h[i])) + Decimal(float(l[i])) - want[i]) for i in range(n))
        scale = float(np.abs(h).max())
        out.append((f"planted: D {D1}, {D2}, {D3} -> {D}, a {wa:.6f} b {wb:.6f}: max error {float(err):.1e}", float(err),
                    1e-28 * scale, err <= Decimal(1e-28 * scale)))
    return out


def real(state_dir, threads, mutate):
    p = lambda n: os.path.join(state_dir, n)  # noqa: E731
    s1, s2, s3 = load(p("pilot_D3.043150_M320.npz")), load(p("pilot_D3.0430_M320.npz")), load(p("pilot_D3.0425_M320.npz"))
    true = load(p("p5sr_D3.0400_M320.npz"))
    D = 3.04
    tz = (np.asarray(true[0]), np.asarray(true[1]))
    Delta0 = f"{Decimal(float(tz[0][-1])) + Decimal(float(tz[1][-1])):.12f}"
    z = [(np.asarray(s[0]), np.asarray(s[1])) for s in (s1, s2, s3)]
    Ds = [float(s[2]["D"]) for s in (s1, s2, s3)]
    h, l, (wa, wb) = pred(z[0], Ds[0], z[1], Ds[1], z[2], Ds[2], D, mutate)
    quad = [h.copy(), l.copy()]
    sh, sl, r = pilot.extrapolate(z[1][0], z[1][1], Ds[1], z[2][0], z[2][1], Ds[2], D)  # the run's secant, from 3.0430 and 3.0425
    secant = [sh.copy(), sl.copy()]
    copy = [z[1][0].copy(), z[1][1].copy()]
    d = Decimal(Delta0)
    for v in (quad, secant, copy):
        v[0][-1], v[1][-1] = float(d), float(d - Decimal(float(d)))
    zh, zl, meta, segs_t, iv = pilot.start_state(*true, D, Delta0)
    t0 = time.time()
    ch = pilot.Chart(zh, zl, meta, threads, 1.45e-3, 5.5, 0, 1e-30, 0.05, segs_t, iv)

    def zerr(v):
        dh, dl = dd_add(v[0][:-1], v[1][:-1], -tz[0][:-1], -tz[1][:-1])
        return float(np.abs(np.asarray(dh) + np.asarray(dl)).max())
    Fc, Fs, Fq, Ft = ch.F(*copy), ch.F(*secant), ch.F(*quad), ch.F(*tz)
    es, eq = zerr(secant), zerr(quad)
    print(f"real: weights a {wa:.6f} b {wb:.6f}, secant r {r:g}, four residuals {time.time() - t0:.0f} s, |F| copy {Fc:.2e}")
    return [(f"real: control, the stored 3.040 state's |F| {Ft:.1e}", Ft, 1e-20, Ft < 1e-20),
            (f"real: z error secant {es:.2e}, parabola {eq:.2e} (ratio {eq / es:.1e})", eq, es / 2, eq <= es / 2),
            (f"real: |F| secant {Fs:.2e}, parabola {Fq:.2e} (ratio {Fq / Fs:.1e})", Fq, Fs / 2, Fq <= Fs / 2)]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
    threads = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else 2
    if "--threads" in sys.argv:
        args.remove(sys.argv[sys.argv.index("--threads") + 1])
    checks = planted(mutate) + real(args[0], threads, mutate)
    ok = True
    for name, got, bar, good in checks:
        ok &= bool(good)
        print(f"{'ok  ' if good else 'FAIL'} {name} (bar {bar:.2e})")
    print("quad_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
