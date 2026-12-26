#!/usr/bin/env python3
"""ladder_law.py: a law for the echoing solutions 1, 2, 3, ... at D = infinity, from the separable solution of the curve
flow (#1326).

phi is the scalar, F = dphi/d ln|t| on the center, s = r^2/(2n) the flow's time (notes/LADDER_LAW.md).  At large omega
one echo is locally a periodic curve moved by its curvature.  kappa^2 = a(s) - B cosh 2 phi solves that motion with B
constant and a = B coth 2B(s + s0).  k = B/a(0) is the shape.  At s = -s0 the curve is a null zigzag, and at
s1 = -s0 + i pi/(2B) the same zigzag again, half a period on.  C(s) is the length of a period over that at s = 0.  The
part of the formal series that does not converge has the exponent W = -int C^2/(4 s^2) ds, and the two zigzags can
cancel in its first harmonic only if, with Phi = W(s1) - W(-s0) on the path above s = 0,
    gR = Re Phi - omega (pi - arg s1)   and   gI = Im Phi - omega ln|s1/s0| - 2 pi n   stay O(ln n).

    centers DIR                   data/ladder_law_centers.csv from s1..s4.json and s5..s7.npz of DIR
    table                         the fit of the separable solution, k, gR and gI for n = 1 to 7
    forecast [--write]            solution 7 from those below it, then 8 and 9: data/ladder_law_forecast.csv
    far [--write]                 n = 12 to 40 from solutions 1 to 7 alone: gR and gI linear in ln omega and ln|s1/s0|,
        against plain polynomials: data/ladder_law_far_forecast.csv
    check [--mutate=action|shape|index]   exit 1 when a check fails; each mutation must fail
"""

import csv
import json
import os
import sys
from functools import lru_cache

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve
from scipy.special import ellipkm1

HERE = os.path.dirname(os.path.abspath(__file__))
CENTERS = os.path.join(HERE, "data", "ladder_law_centers.csv")
FORECAST = os.path.join(HERE, "data", "ladder_law_forecast.csv")
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate")


def period(a, B):
    return 4 * mp.ellipk((a - B) / (a + B)) / mp.sqrt(a + B)


def dperiod(a, B):
    """dL/ds = oint kappa^2 dl, from a_s = -2 (a^2 - B^2)"""
    m = (a - B) / (a + B)
    K, E = mp.ellipk(m), mp.ellipe(m)
    Km = (E - (1 - m) * K) / (2 * m * (1 - m))
    return -2 * (a * a - B * B) * (8 * Km * B / (a + B) ** mp.mpf(2.5) - 2 * K / (a + B) ** mp.mpf(1.5))


def closed(y, B):
    """C^2 at S = -S0 + y by the closed form, y > 0"""
    a = B / np.tanh(2 * B * y)
    return (4 * ellipkm1(2 * B / (a + B)) / np.sqrt(a + B) / (2 * np.pi)) ** 2


def shape(k):
    """a and B at s = 0 with the period 2 pi (omega = 1; in general both times omega^2)"""
    k = mp.mpf(k)
    q = (period(1, k) / (2 * mp.pi)) ** 2
    return q, k * q


def power(k):
    a, B = shape(k)
    return float(dperiod(a, B) / period(a, B) / 2)  # <F^2>/(2 omega^2)


@lru_cache(None)
def action(k):
    """Phi/omega^2, ln|s1/s0|, pi - arg s1"""
    a, B = shape(k)
    s0 = mp.atanh(B / a) / (2 * B)
    s1 = mp.mpc(-s0, mp.pi / (2 * B))
    y1 = mp.pi / (2 * B)
    if MUT == "shape":
        c2 = lambda s: 1 + s / s0
    else:
        c2 = lambda s: (period(B * mp.coth(2 * B * (s + s0)), B) / (2 * mp.pi)) ** 2
    f = lambda y: 1j * c2(mp.mpc(-s0, y)) / (4 * mp.mpc(-s0, y) ** 2)
    P = -mp.quad(f, [0, s0 / 4, s0, 4 * s0, y1 / 2, 0.9 * y1, y1])
    return complex(P), float(mp.log(abs(s1) / s0)), float(mp.pi - mp.arg(s1))


def conditions(k, w):
    P, lr, th = action(float(k))
    q = 0 if MUT == "action" else 1
    return np.array([w * w * P.real - q * w * th, w * w * P.imag - q * w * lr])


def harmonics(k, N=1024):
    """the amplitudes of cos(m theta), m = 1, 3, 5, of F for omega = 1"""
    a, B = map(float, shape(k))
    s = solve_ivp(
        lambda t, y: [y[1], -B * np.sinh(2 * y[0])],
        [0, 2 * np.pi],
        [0, np.sqrt(a - B)],
        rtol=1e-12,
        atol=1e-13,
        t_eval=np.arange(N) * 2 * np.pi / N,
    )
    return np.fft.rfft(s.y[1]).real[[1, 3, 5]] * 2 / N


def write_centers(d):
    from conv_v import ConvV

    rows = []
    for n in range(1, 8):
        if os.path.exists(f"{d}/s{n}.json"):
            q = json.load(open(f"{d}/s{n}.json"))
            w = float(q["omega"])
            Y = {r[1]: complex(r[2] + r[4], r[3] + r[5]) for r in q["Y"] if r[0] == 0 and r[1] > 0}
        else:
            z = np.load(f"{d}/s{n}.npz")
            s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"]))
            y, _, w = s.unpack(z["x"])
            Y = {m: y[0, s.L + m] for m in range(1, s.M + 1, 2)}
        rows += [
            [n, repr(float(w)), m, repr(float(v.real)), repr(float(v.imag))] for m, v in sorted(Y.items()) if m <= 21
        ]
    with open(CENTERS, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([["solution", "omega", "harmonic", "re_Y", "im_Y"]] + rows)
    print(f"{len(rows)} harmonics -> {CENTERS}")


def centers():
    D = {}
    for r in csv.DictReader(open(CENTERS)):
        d = D.setdefault(int(r["solution"]), dict(w=float(r["omega"]), Y={}))
        d["Y"][int(r["harmonic"])] = complex(float(r["re_Y"]), float(r["im_Y"]))
    for n, d in D.items():
        w, Y = d["w"], d["Y"]
        d["L"] = sum(abs(v) ** 2 for v in Y.values()) / 2
        d["A"] = abs(Y[1])
        d["h3"], d["h5"] = abs(Y[3] / Y[1]), abs(Y[5] / Y[1])
        d["k"] = brentq(lambda k: power(k) - d["L"] / w**2, 1e-3, 0.8)
        d["g"] = conditions(d["k"], w) - [0, 2 * np.pi * (n if MUT != "index" else 0.5 * n)]
        th = np.arange(1024) * 2 * np.pi / 1024
        F = sum(2 * (v * np.exp(1j * m * th)).real for m, v in Y.items()) / np.sqrt(2)
        p = sum(2 * (v * np.exp(1j * m * th) / (1j * m * w)).real for m, v in Y.items()) / np.sqrt(2)
        x = np.cosh(2 * p) - np.cosh(2 * p).mean()
        f = F**2 - (F**2).mean()
        b = (x @ f) / (x @ x)
        d["slope"] = -b / w**2
        d["fit"] = np.sqrt(np.mean((f - b * x) ** 2)) / np.ptp(F**2)
    return D


def table(D):
    print(
        " n      A         omega     <F^2>/2     k       fit of kappa^2    h3/A    (law)    h5/A    (law)     gR     "
        "  gI"
    )
    for n, d in D.items():
        h = harmonics(d["k"])
        print(
            f"{n:2d}  {d['A']:.6f}  {d['w']:.6f}  {d['L']:8.4f}  {d['k']:.5f}   {d['fit']:.2e}     {d['h3']:.5f}  "
            f"{-h[1] / h[0]:.5f}  {d['h5']:.5f}  {h[2] / h[0]:.5f}  {d['g'][0]:.4f}  {d['g'][1]:.4f}"
        )


def extend(ns, v, n):
    p = np.polyfit([1 / (m + 1) for m in ns], v, len(ns) - 1)
    return np.polyval(p, 1 / (n + 1))


def forecast(D, n, last, q):
    """solution n from the q solutions up to `last`: gR, gI and A^2/<F^2> as polynomials in 1/(n + 1), k and omega
    from the two conditions"""
    ns = range(last - q + 1, last + 1)
    g = np.array([extend(ns, [D[m]["g"][i] for m in ns], n) for i in (0, 1)])
    r = extend(ns, [D[m]["A"] ** 2 / D[m]["L"] for m in ns], n)
    tgt = g + [0, 2 * np.pi * (n if MUT != "index" else 0.5 * n)]
    s = D[last]
    z, _, ok, _ = fsolve(
        lambda z: conditions(z[0], float(z[1])) - tgt, [s["k"] * 0.95, s["w"] + 0.22 * (n - last)], full_output=True
    )
    k, w = map(float, z)
    return dict(
        k=k,
        w=w,
        A=np.sqrt(r * power(k)) * w,
        ok=ok == 1,
        A0=extend(ns, [D[m]["A"] for m in ns], n),
        w0=extend(ns, [D[m]["w"] for m in ns], n),
    )


NULLS = {
    "x in n": (lambda n: n, 1),
    "x^2 in n": (lambda n: n, 2),
    "x in sqrt(n+1)": (lambda n: (n + 1) ** 0.5, 1),
    "x^2 in sqrt(n+1)": (lambda n: (n + 1) ** 0.5, 2),
    "x in ln(n+1)": (lambda n: np.log(n + 1), 1),
    "x^2 in ln(n+1)": (lambda n: np.log(n + 1), 2),
    "x in 1/(n+1)": (lambda n: 1 / (n + 1), 1),
    "x^2 in 1/(n+1)": (lambda n: 1 / (n + 1), 2),
}


def far(D, targets, last=7):
    """omega and A of far solutions from solutions 1..last: the law, and the polynomials of degree 2 and 3 of NULLS"""
    ns = range(1, last + 1)
    U = np.array([[1, np.log(D[n]["w"]), action(D[n]["k"])[1]] for n in ns])
    g = np.array([D[n]["g"] for n in ns])
    C = np.linalg.lstsq(U, g, rcond=None)[0]
    r = np.polyfit(
        [D[n]["k"] for n in ns],
        [D[n]["A"] ** 2 / D[n]["L"] / (2 * harmonics(D[n]["k"])[0] ** 2 / power(D[n]["k"]) / 4) for n in ns],
        1,
    )
    out = []
    z = [D[last]["k"], D[last]["w"]]
    for n in range(last + 1, max(targets) + 1):

        def f(q):
            k, w = float(q[0]), float(q[1])
            return conditions(k, w) - [0, 2 * np.pi * n] - np.array([1, np.log(w), action(k)[1]]) @ C

        z, _, ok, _ = fsolve(f, [z[0] * 0.97, z[1] + 0.2], full_output=True)
        k, w = map(float, z)
        if ok != 1:
            raise SystemExit(f"the law's two conditions have no root near n = {n}")
        if n in targets:
            out.append((n, "law", w, np.sqrt(np.polyval(r, k) * harmonics(k)[0] ** 2 / 2) * w))
            for name, (x, p) in NULLS.items():
                for d in (2, 3):
                    out.append(
                        (
                            n,
                            f"{name}, degree {d}",
                            *(
                                np.polyval(np.polyfit([x(m) for m in ns], [D[m][q] ** p for m in ns], d), x(n))
                                ** (1 / p)
                                for q in "wA"
                            ),
                        )
                    )
    return out, C


if __name__ == "__main__":
    np.seterr(all="ignore")
    import warnings

    warnings.simplefilter("ignore")
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "centers":
        write_centers(sys.argv[2])
    elif cmd == "table":
        table(centers())
    elif cmd == "forecast":
        D = centers()
        out = []
        w1 = D[1]["w"]
        for n, last in ((7, 6), (8, 7), (9, 7)):
            for q in (3, 4, 5):
                f = forecast(D, n, last, q)
                out.append(
                    [
                        n,
                        f"{last - q + 1}-{last}",
                        f"{f['A']:.6f}",
                        f"{f['w']:.6f}",
                        f"{f['w'] / w1:.6f}",
                        f"{2 * np.pi / f['w']:.6f}",
                        f"{f['k']:.6f}",
                        f"{f['A0']:.6f}",
                        f"{f['w0']:.6f}",
                    ]
                )
                print(*out[-1], sep="  ", end="") or print(
                    f"   solved: A {D[n]['A']:.6f} omega {D[n]['w']:.6f}" if n in D else ""
                )
        if "write" in OPT:
            with open(FORECAST, "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(
                    [
                        [
                            "solution",
                            "from",
                            "A",
                            "omega",
                            "omega_over_omega1",
                            "Delta",
                            "k",
                            "A_polynomial_only",
                            "omega_polynomial_only",
                        ]
                    ]
                    + out
                )
    elif cmd == "far":
        out, C = far(centers(), (12, 20, 30, 40))
        print("gR, gI = c0 + c1 ln omega + c2 ln|s1/s0|:", C.round(4).tolist())
        for r in out:
            print(f"{r[0]:3d}  {r[1]:30s} omega {r[2]:.4f}  A {r[3]:.4f}")
        if "write" in OPT:
            with open(FORECAST.replace("forecast", "far_forecast"), "w", newline="") as f:
                csv.writer(f, lineterminator="\n").writerows(
                    [["solution", "from_solutions_1_to_7_by", "omega", "A"]]
                    + [[r[0], r[1], f"{r[2]:.6f}", f"{r[3]:.6f}"] for r in out]
                )
    elif cmd == "check":
        D = centers()
        bad = 0

        def ok(name, v, lim):
            global bad
            b = not v < lim
            bad += b
            print("FAIL" if b else "ok  ", f"{name}: {v:.3g} (limit {lim:g})")

        a, B = shape(0.1)
        s0 = mp.atanh(B / a) / (2 * B)
        ac = lambda s: B * mp.coth(2 * B * (s + s0))
        h = mp.mpf(10) ** -4
        ok(
            "dL/ds against a difference",
            float(abs((period(ac(h), B) - period(ac(-h), B)) / (2 * h) / dperiod(a, B) - 1)),
            1e-6,
        )
        ok("largest misfit of kappa^2 = a - B cosh 2 phi over its range", max(d["fit"] for d in D.values()), 1e-2)
        st = np.diff([d["g"][1] for d in D.values()])
        ok("largest step of gI", float(np.abs(st).max()), 0.2)
        f = forecast(D, 7, 6, 4)
        ok("solution 7 from 3 to 6, omega", abs(f["w"] / D[7]["w"] - 1), 3e-4)
        ok("solution 7 from 3 to 6, A", abs(f["A"] / D[7]["A"] - 1), 1e-4)
        print("PASS" if not bad else f"{bad} FAILED")
        sys.exit(bad > 0)
    else:
        print(__doc__)
