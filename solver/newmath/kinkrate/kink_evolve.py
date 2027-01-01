#!/usr/bin/env python3
"""kink_evolve.py: a kink |1 - X|^s planted on a solution and evolved with its linearized flow (#1326; notes/KINK_RATE.md).

    kink_evolve.py fit [--mut=basis|window]                       planted truth for the coefficient fit (exit 1 when it misses)
    kink_evolve.py run STATE --s=1.6 [--turns=2] [--outer=384] [--rtol=1e-11] [--width=0.2] [--out=FILE.csv] [--mut=advect]
    kink_evolve.py table FILE.csv ... [--mut=plus|drop|shift] [--bar=0.05]     the measured coefficient against e^(int (n/2 - s lambda_g) ds)

STATE is a solution of solver/newmath/flow_period (.txt, read by growth_low_d.Saved). The background H and the perturbation
delta H are integrated together with growth_low_d.Flow.rhs (Dormand and Prince order 8, the background's steps), on one grid whose
domain ends at the light cone X = 1. delta phi = (1 - X)^s exp(-((1 - X)/width)^2) is planted at the start of the half period as delta H = delta phi +
(2/n) X delta phi_X. Near the cone delta H = S(y) + c y^(s-1) T(y), y = 1 - X, S and T analytic: the coefficient c of the
non-integer power is read by a least-squares fit of whole powers and of y^(s-1+j) to delta H on the last domain, at times h/8
apart. The perturbation grows as c(s) = c(0) exp(int_0^s (n/2 - (1 + q) lambda_g) ds') with q = s - 1 and lambda_g = Flow.cone
of the background: the table compares the two. Times are the clock s = -ln R; the solution returns as -H after h."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mut")
_argv, sys.argv = sys.argv, [sys.argv[0]]
sys.path.insert(0, os.path.join(HERE, ".."))
import growth_low_d as G  # noqa: E402

sys.argv = _argv


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


def coefficient(g, d, q, Y=0.06, deg=6, m2=2, npts=120):
    """the coefficient of y^q in delta H: y^j (j <= deg) and y^(q+j) (j <= m2) fitted by least squares (QR) to the values of delta H
    at npts points of 0 < y <= Y, and the condition number of the fit"""
    y = Y * (1 - np.cos(np.linspace(0, np.pi, npts))) / 2
    v = g.interp(d, 1 - y)
    t = y / Y
    A = np.array([t ** j for j in range(deg + 1)] + [t ** (q + j) for j in range(m2 + 1)]).T
    Q, R = np.linalg.qr(A)
    return float(np.linalg.solve(R, Q.T @ v)[deg + 1] / Y ** q), float(np.linalg.cond(A))


def plant(g, s, width, n):
    """delta H of delta phi = y^s exp(-(y/width)^2), y = 1 - X, s > 1"""
    y = 1 - g.X
    e = np.exp(-(y / width) ** 2)
    ddy = e * (s * y ** (s - 1) - 2 * y ** (s + 1) / width ** 2)
    return y ** s * e - 2 / n * g.X * ddy


def pair(f, H, d, T, rtol, marks, record):
    """H and delta H after T, and the steps: Dormand and Prince's eighth order with one perturbation column, the step sizes
    controlled by the background alone (growth_low_d.evolve). record(t, H, d) is called at each time in marks, increasing."""
    A, B, E3, E5 = G.tableau()
    t, dt, y = 0.0, 0.01, np.c_[H, d]
    K = np.empty((13, f.M, 2))
    K[0] = f.rhs(y)
    todo = list(marks)
    record(0.0, y[:, 0], y[:, 1])
    for _ in range(200000):
        if t >= T * (1 - 1e-13):
            return y[:, 0], y[:, 1]
        nxt = min([T] + [m for m in todo if m > t + 1e-13])
        dt = min(float(dt), nxt - t, G.STEP)
        for i in range(1, 12):
            K[i] = f.rhs(y + dt * np.einsum("j,jmc->mc", A[i, :i], K[:i]))
        new = y + dt * np.einsum("j,jmc->mc", B, K[:12])
        K[12] = f.rhs(new)
        scale = rtol / 100 + rtol * np.maximum(np.abs(y[:, 0]), np.abs(new[:, 0]))
        a, b = (((E @ K[:, :, 0]) / scale) ** 2 for E in (E5, E3))
        err = dt * a.sum() / math.sqrt((a.sum() + 0.01 * b.sum()) * f.M) if a.any() or b.any() else 0.0
        if not np.isfinite(err):
            dt *= 0.2
            continue
        if err < 1:
            t += dt
            y = new
            K[0] = K[12]
            while todo and abs(t - todo[0]) < 1e-11:
                record(todo.pop(0), y[:, 0], y[:, 1])
        dt *= min(4, max(0.2, 0.9 * err ** (-1 / 8))) if err > 0 else 4
    raise RuntimeError("the pair stopped")


def grid(o, outer):
    """one grid for the whole half period: its inner domain ends at FINE times the smallest core of the pieces"""
    g0 = G.flow(float(o.n), 0.02, 24, 24)
    core = min(g0.core(o.piece(j, g0.X)) for j in range(len(o.seg)))
    return G.flow(float(o.n), core * G.FINE, 24, outer)


def run(path):
    s, outer, turns = float(KW["s"]), int(KW.get("outer", 384)), float(KW.get("turns", 2))
    rtol, width = float(KW.get("rtol", 1e-11)), float(KW.get("width", 0.2))
    o = G.Saved(path)
    n, h = float(o.n), float(o.h)
    g = grid(o, outer)
    if MUT == "advect":
        g.DX = g.DX * 1.02
        g.DXi = g.DXi * 1.02
    H0 = o.piece(0, g.X)
    d0 = plant(g, s, width, n)
    q, T = s - 1, turns * h
    rows = []
    marks = [j * h / 8 for j in range(1, int(round(8 * turns)) + 1)]
    fine = []
    kw = dict(Y=float(KW.get("Y", 0.06)), deg=int(KW.get("deg", 6)), m2=int(KW.get("m2", 2)))

    def record(t, H, d):
        c, cond = coefficient(g, d, q, **kw)
        rows.append((t, c, cond, float(np.abs(d).max())))

    pair(g, H0, d0, T, rtol, marks, record)
    pair(g, H0, 0 * d0, T, rtol, [j * h / 64 for j in range(1, int(round(64 * turns)) + 1)], lambda t, H, d: fine.append((t, g.cone(H))))
    fine = np.array(fine)
    out = []
    for (t, c, cond, size) in rows:
        m = fine[:, 0] <= t + 1e-9
        kappa = float(np.trapezoid(fine[m, 1], fine[m, 0])) if m.sum() > 1 else 0.0
        out.append(dict(state=os.path.basename(path), n=n, h=h, s=s, grid=g.M, outer=outer, rtol=rtol, t=t, c=c, cond=cond, size=size, kappa_run=kappa))
    print(f"{os.path.basename(path)} s {s} outer {outer} M {g.M} rtol {rtol:g}: c(0) {rows[0][1]:.6g}, c({T:.4f}) {rows[-1][1]:.6g}, max|d| {rows[-1][3]:.3g}", flush=True)
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, list(out[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    return 0


def table(files):
    """every row: ln|c(t)/c(0)| against n t / 2 - s int lambda_g; exit 1 when a row with t a multiple of h/2 misses by more than --bar"""
    bar, bad = float(KW.get("bar", 0.05)), 0
    print("state,s,outer,t/h,c/c0,ln|c/c0|,n t/2 - s kappa,difference")
    for fn in files:
        rows = list(csv.DictReader(open(fn)))
        c0 = float(rows[0]["c"])
        for r in rows[1:]:
            n, s, t, h, kappa = (float(r[k]) for k in ("n", "s", "t", "h", "kappa_run"))
            law = {"plus": n / 2 * t + s * kappa, "drop": -s * kappa, "shift": n / 2 * t - (s - 1) * kappa}.get(MUT, n / 2 * t - s * kappa)
            ln = math.log(abs(float(r["c"]) / c0))
            bad += abs(ln - law) > bar and abs(t / h - round(t / h)) < 1e-6
            print(f"{r['state']},{s},{r['outer']},{t / h:.3f},{float(r['c']) / c0:.6g},{ln:.5f},{law:.5f},{ln - law:+.2e}")
    print("table:", "FAILED" if bad else "passed", f"({bad} whole-period rows off by more than {bar})")
    return 1 if bad else 0


def fit():
    """planted truth: a smooth part and c y^q T(y) on the grid, the same interpolation and fit, several q"""
    rng = np.random.default_rng(1)
    g = G.flow(2.0, 0.0111, 24, int(KW.get("outer", 384)))
    ok = True
    y = 1 - g.X
    for q in (0.2, 0.6, 1.5, 2.5):
        c = -1.7
        d = 1 - 2 * y + 5 * y ** 2 - 30 * np.exp(-y) + 40 * y ** 3 - 100 * y ** 4 + c * y ** q * (1 + 0.5 * y - 2 * y * y) * np.exp(-(y / 0.2) ** 2)
        kw = dict(deg=1, m2=0) if MUT == "basis" else dict(Y=0.3) if MUT == "window" else {}
        got, cond = coefficient(g, d, q + (0.3 if MUT == "shift" else 0), **kw)
        ok &= verdict(abs(got - c) < 2e-2 * abs(c), f"q {q}: planted {c}, recovered {got:.5f} (condition {cond:.1e})")
    return 0 if ok else 1


def main():
    if ARGS[:1] == ["fit"]:
        return fit()
    if len(ARGS) == 2 and ARGS[0] == "run":
        return run(ARGS[1])
    if len(ARGS) >= 2 and ARGS[0] == "table":
        return table(ARGS[1:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
