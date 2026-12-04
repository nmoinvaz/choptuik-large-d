#!/usr/bin/env python3
"""#1153: the secant predictor of pilot.py --prev (pilot.extrapolate) gives the line through two states, and a better start.

    python3 -I secant_check.py STATE_DIR SERIES.csv [--threads 2] [--mutate=Dswap|zswap]

Bars, written before the first run:
- planted: on a quadratic family z(D) = a + b (D - 3) + c (D - 3)^2 of double-double vectors the prediction from D1 and D2 at
  D is the line through them, z(D) - c (D - D1)(D - D2) (the quadratic's own error), to 1e-28 of the largest |z|, at the steps
  of the run (D1, D2 -> D: 3.0425, 3.0430 -> 3.04; 3.04, 3.0425 -> 3.035; 3.035, 3.04 -> 3.03; 3.03, 3.035 -> 3.02; r = 5, 2,
  1, 2);
- real data, a retrodiction on the stored M 320 states of STATE_DIR (pilot_D3.0430, pilot_D3.0425, pilot_D3.043150): the
  states at 3.0430 and 3.0425 predict D 3.04315, Delta from SERIES.csv's M512 row. Control: the stored 3.04315 state has
  |F| below 1e-20 on the plan of the 3.0430 state. Bars: the largest |z| error (Delta excluded) of the prediction is at most
  1/5 of the copy's (the 3.0430 state as it is), and so is its |F|.
--mutate=Dswap gives extrapolate the two D's the wrong way round, zswap the two states, and each check then fails.
Exit 0 when every check passes.
"""
import csv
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


def pred(z1, D1, z2, D2, D, mutate):
    """pilot.extrapolate, with its inputs wrong on purpose under a mutation"""
    if mutate == "Dswap":
        D1, D2 = D2, D1
    if mutate == "zswap":
        z1, z2 = z2, z1
    h, l, r = pilot.extrapolate(z1[0], z1[1], D1, z2[0], z2[1], D2, D)
    return h, l, r


def planted(mutate):
    rng = np.random.default_rng(1153)
    n = 4000
    a, b, c = (rng.standard_normal(n) for _ in range(3))
    al = a * 1e-17 * rng.standard_normal(n)  # a double-double with a live low word
    out = []

    def family(D):
        d = Decimal(repr(D)) - 3
        return [Decimal(float(a[i])) + Decimal(float(al[i])) + Decimal(float(b[i])) * d + Decimal(float(c[i])) * d * d
                for i in range(n)]

    def split(vals):
        h = np.array([float(v) for v in vals])
        return h, np.array([float(v - Decimal(float(w))) for v, w in zip(vals, h)])
    for D1, D2, D in ((3.0425, 3.0430, 3.04), (3.04, 3.0425, 3.035), (3.035, 3.04, 3.03), (3.03, 3.035, 3.02)):
        z1, z2 = split(family(D1)), split(family(D2))
        h, l, r = pred(z1, D1, z2, D2, D, mutate)
        want = [v - Decimal(float(c[i])) * (Decimal(repr(D)) - Decimal(repr(D1))) * (Decimal(repr(D)) - Decimal(repr(D2)))
                for i, v in enumerate(family(D))]
        err = max(abs(Decimal(float(h[i])) + Decimal(float(l[i])) - want[i]) for i in range(n))
        scale = float(np.abs(h).max())
        out.append((f"planted: D {D1}, {D2} -> {D}, r {r:g}: max error {float(err):.1e}", float(err), 1e-28 * scale,
                    err <= Decimal(1e-28 * scale)))
    return out


def real(state_dir, series, threads, mutate):
    p = lambda n: os.path.join(state_dir, n)  # noqa: E731
    base, prev, true = load(p("pilot_D3.0430_M320.npz")), load(p("pilot_D3.0425_M320.npz")), load(p("pilot_D3.043150_M320.npz"))
    D = 3.04315
    Delta0 = next(r["Delta"] for r in csv.DictReader(open(series)) if r["series"] == "M512" and float(r["D"]) == D)
    z1 = (np.asarray(base[0]), np.asarray(base[1]))
    z2 = (np.asarray(prev[0]), np.asarray(prev[1]))
    D1, D2 = float(base[2]["D"]), float(prev[2]["D"])
    h, l, r = pred(z1, D1, z2, D2, D, mutate)
    secant = (h.copy(), l.copy())
    secant[0][-1], secant[1][-1] = [float(Decimal(Delta0)), float(Decimal(Delta0) - Decimal(float(Decimal(Delta0))))]
    copy = (z1[0].copy(), z1[1].copy())
    copy[0][-1], copy[1][-1] = secant[0][-1], secant[1][-1]
    tz = (np.asarray(true[0]), np.asarray(true[1]))
    zh, zl, meta, segs_t, iv = pilot.start_state(*base, D, Delta0)
    assert [list(g) for g in true[2]["segs"]] == segs_t, "the 3.04315 and 3.0430 states are on different plans"
    t0 = time.time()
    ch = pilot.Chart(zh, zl, meta, threads, 1.45e-3, 5.5, 0, 1e-30, 0.05, segs_t, iv)

    def zerr(z):
        dh, dl = dd_add(z[0][:-1], z[1][:-1], -tz[0][:-1], -tz[1][:-1])
        return float(np.abs(np.asarray(dh) + np.asarray(dl)).max())
    Fc, Fs, Ft = ch.F(*copy), ch.F(*secant), ch.F(*tz)
    ec, es = zerr(copy), zerr(secant)
    print(f"real: r {r:g}, three residuals {time.time() - t0:.0f} s")
    return [(f"real: control, the stored 3.04315 state's |F| {Ft:.1e}", Ft, 1e-20, Ft < 1e-20),
            (f"real: z error copy {ec:.2e}, secant {es:.2e} (ratio {es / ec:.1e})", es, ec / 5, es <= ec / 5),
            (f"real: |F| copy {Fc:.2e}, secant {Fs:.2e} (ratio {Fs / Fc:.1e})", Fs, Fc / 5, Fs <= Fc / 5)]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
    threads = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else 2
    if "--threads" in sys.argv:
        args.remove(sys.argv[sys.argv.index("--threads") + 1])
    state_dir, series = args[:2]
    checks = planted(mutate) + real(state_dir, series, threads, mutate)
    ok = True
    for name, got, bar, good in checks:
        ok &= bool(good)
        print(f"{'ok  ' if good else 'FAIL'} {name} (bar {bar:.2e})")
    print("secant_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
