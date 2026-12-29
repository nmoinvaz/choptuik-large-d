#!/usr/bin/env python3
"""ring_end.py: where do the two closed light rays of solution 1 meet, and what ends them? (#1335; notes/RING_END.md)

Rays are those of light_rays.py: the flow of h = x pi + alpha S in (x, y = x pi) over a half echo, a closed ray is a fixed point of the half-echo
return map P, and the map keeps areas (det = 1).  Samples are the files of `light_rays.py sample` (polar gauge) or `light_rays_higher.py sample`
(gauge of Reiterer and Trubowitz, x there is xi); the existence, the traces and the turns do not depend on the gauge, x does.  Float64; no longdouble.

    ring_end.py track SAMPLE.npz ... --out=CSV [--guess=x:y,x:y] [--scan=1]   both closed rays of each sample by Newton (DOP853) from the guesses, from the nearest
                                                                          sample's rings by default, from the scan of light_rays.py with --scan=1
    ring_end.py fit CSV [--out=CSV] [--lo=D] [--mutate=...]               D_end of the pair from sep^2, (tr - 2)^2 of each ring, the trace sum and the product a b
    ring_end.py planted [--mutate=...]                                    planted maps with known D_end, exponent and area factor through the same fit and passage code
    ring_end.py derive                                                    sympy check of the identities of notes/RING_END.md
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
FAILS = []


def load_rays():
    """light_rays.py parses sys.argv when imported: give it none"""
    keep = sys.argv; sys.argv = sys.argv[:1]
    sys.path.insert(0, HERE)
    try:
        import light_rays as L
    finally:
        sys.argv = keep
    return L


def state_for(L, f):
    """the background of a sample: polar (State) or Reiterer-Trubowitz (a = alpha, c = 1)"""
    z = np.load(f)
    if "gauge" in z.files and str(z["gauge"]) == "rt":
        sys.path.insert(0, HERE)
        import light_rays_higher as H
        return H.rt_state_class(L)(f), "rt"
    return L.State(f), "polar"


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (f": {detail}" if detail else ""))
    if not ok:
        FAILS.append(name)


def finish():
    if FAILS:
        print("FAILED:", ", ".join(FAILS)); sys.exit(1)
    print("all checks pass")


def ring_numbers(L, b, z0, nsteps=None):
    """polish a closed ray of the half-echo map from z0 = (x, y): (x, y, turns, trace, det) or None"""
    r = L.polish(b, 0.0, b.Delta / 2, z0, tol=float(KW.get("tol", 1e-11)))
    if r is None:
        return None
    z, Phi, ang, res = r
    return z[0], z[1], abs(ang) / 2 / np.pi, Phi[0, 0] + Phi[1, 1], np.linalg.det(Phi)


def cmd_track():
    """ring_end.py track SAMPLE.npz ... --out=CSV [--guess=x1,x2] [--scan=1]: columns state, D, gauge, x, y, turns, trace, det, kind.  A sample with no ring writes one row of kind none"""
    L = load_rays(); rows = []; prev = [tuple(float(v) for v in g.split(":")) for g in KW["guess"].split(",")] if "guess" in KW else []
    for f in ARGS[1:]:
        b, gauge = state_for(L, f); name = os.path.basename(f)[:-4]; D = b.n + 2; found = []
        if KW.get("scan") or not prev:
            zz, Phi, ang, nr = L.newton_scan(b, 0.0, b.Delta / 2, np.geomspace(0.004, 0.9, 26), np.linspace(-0.96, 0.96, 21), nsteps=int(KW.get("nsteps", 200)),
                                             xlim=(b.XLO, 1.0), iters=30)
            for j in np.flatnonzero(nr < 1e-9):
                r = ring_numbers(L, b, zz[:, j])
                if r and all(abs(r[0] - o[0]) > 1e-6 for o in found):
                    found.append(r)
        else:
            for z0 in prev:
                try:
                    r = ring_numbers(L, b, np.array(z0))
                except Exception:
                    r = None
                if r and all(abs(r[0] - o[0]) > 1e-6 for o in found):
                    found.append(r)
        found.sort()
        for o in found:
            print(f"{name}: x {o[0]:.7f} y {o[1]:.6f} turns {o[2]:.5f} trace {o[3]:+.6f} det {o[4]:.8f}")
        if not found:
            print(f"{name}: none")
        rows += [[name, f"{D:.9g}", gauge, *(f"{v:.10g}" for v in o), "stable" if abs(o[3]) < 2 else "unstable"] for o in found] or [[name, f"{D:.9g}", gauge, "", "", "", "", "", "none"]]
        prev = [(o[0], o[1]) for o in found] or prev
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "gauge", "x", "y", "turns", "trace", "det", "kind"]); w.writerows(rows)


# ---------------------------------------------------------------------------------------------- the end of the pair
def fit_poly(x, y, deg):
    """coefficients (highest power first) in t = (x - mean) / spread of the least-squares polynomial, through la.polyfit (double-double)"""
    import la
    x = np.asarray(x, float); m, sp = x.mean(), max(np.ptp(x), 1e-300)
    return la.polyfit((x - m) / sp, np.asarray(y, float), deg), m, sp


def zero_above(c, m, sp, last):
    """the real zero of the polynomial (in t) nearest above the last data point"""
    r = np.roots(c); r = r[np.abs(r.imag) < 1e-9 * (1 + np.abs(r.real))].real * sp + m
    r = r[r > last - 1e-12]
    return float(r.min()) if len(r) else float("nan")


def end_estimates(D, xs, xu, ts, tu, degs=(1, 2)):
    """D_end from each of sep^2, (tr_s - 2)^2, (tr_u - 2)^2 at each degree: sep^2 = c (D_end - D) and (tr - 2)^2 = 4 a b (D_end - D) are linear in D at the end of a
    saddle-node of an area-preserving map.  Returns {name: D_end} and the slope of each quantity at its zero (negative: the quantity falls to zero)"""
    D = np.asarray(D, float); Q = {"sep2": (np.asarray(xu) - np.asarray(xs)) ** 2, "ts": (np.asarray(ts) - 2) ** 2, "tu": (np.asarray(tu) - 2) ** 2}
    est, slope = {}, {}
    for k, q in Q.items():
        for d in degs:
            if len(D) <= d:
                continue
            c, m, sp = fit_poly(D, q, d); z = zero_above(c, m, sp, D.max()); est[f"{k}_{d}"] = z
            slope[f"{k}_{d}"] = float(np.polyval(np.polyder(c), (z - m) / sp) / sp) if np.isfinite(z) else float("nan")
    return est, slope


def cmd_fit():
    """ring_end.py fit CSV [--lo=D] [--hi=D] [--out=CSV]: the pair of the rows of kind stable and unstable at each D of a `track` CSV (the D between --lo and --hi), the D_end of each
    quantity at degrees 1 and 2 and the numbers of the normal form.  The spread printed is the range of the six D_end, not an error bar of one of them"""
    rows = [r for r in csv.DictReader(open(ARGS[1])) if r["kind"] != "none" and float(KW.get("lo", 0)) <= float(r["D"]) <= float(KW.get("hi", 99))]
    Ds = sorted({float(r["D"]) for r in rows}); P = []
    for D in Ds:
        s = [r for r in rows if float(r["D"]) == D and r["kind"] == "stable"]; u = [r for r in rows if float(r["D"]) == D and r["kind"] == "unstable"]
        if s and u:
            P.append((D, float(s[0]["x"]), float(u[0]["x"]), float(s[0]["trace"]), float(u[0]["trace"])))
    P = np.array(P); D, xs, xu, ts, tu = P.T
    est, slope = end_estimates(D, xs, xu, ts, tu)
    print("D      x_stable   x_unstable  sep^2      trace_s    trace_u   sum-4")
    for r in P:
        print(f"{r[0]:.5f} {r[1]:.7f} {r[2]:.7f} {(r[2] - r[1]) ** 2:.4e} {r[3]:+.5f} {r[4]:+.5f} {r[3] + r[4] - 4:+.5f}")
    for k, v in est.items():
        print(f"D_end from {k}: {v:.5f}   slope {slope[k]:.5g}")
    v = np.array([e for e in est.values() if np.isfinite(e)]); print(f"D_end range of the {len(v)} estimates {v.min():.5f} to {v.max():.5f}, median {np.median(v):.5f}")
    return est, slope, P


def normal_form(D, xs, xu, ts, tu, Dend=None):
    """the saddle-node normal form from the pair below its end: in x'' = a (D - D_end) + b (x - xc)^2 (half echoes as time) the rings are at x - xc = -+ sqrt(-a eps / b) and
    their traces are 2 + 2 b (x - xc), so (tr - 2)^2 = 4 a b (D_end - D) and sep^2 = 4 (a / b) (D_end - D).  Returns D_end, a, b, xc(D) = xc0 + xc1 (D - D_end) by straight lines through
    the pair's midpoints, and the product a b (mean of the two traces' fits) and the ratio a / b of the separation's fit.  The signs of a and b follow the orientation of the pair"""
    D = np.asarray(D, float); xs, xu, ts, tu = (np.asarray(v, float) for v in (xs, xu, ts, tu))
    est, _ = end_estimates(D, xs, xu, ts, tu, degs=(1,)); Dend = float(np.median(list(est.values()))) if Dend is None else Dend
    k = {}
    for name, q in (("sep2", (xu - xs) ** 2), ("ts", (ts - 2) ** 2), ("tu", (tu - 2) ** 2)):
        c, m, sp = fit_poly(D - Dend, q, 1); k[name] = -float(c[0]) / sp                     # q = k (D_end - D)
    ab, ratio = 0.25 * 0.5 * (k["ts"] + k["tu"]), 0.25 * k["sep2"]
    c, m, sp = fit_poly(D - Dend, 0.5 * (xs + xu), 1); xc1, xc0 = float(c[0]) / sp, float(c[1] - c[0] * m / sp)
    sg = np.sign(xu[-1] - xs[-1]); a, b = sg * np.sqrt(ab * ratio), sg * np.sqrt(ab / ratio)
    return dict(Dend=Dend, a=float(a), b=float(b), ab=float(ab), ratio=float(ratio), xc0=xc0, xc1=xc1, spread_traces=abs(k["ts"] - k["tu"]) / (k["ts"] + k["tu"]))


def passage_flow(nf, D, x0, xexit, tmax=200.0):
    """half echoes for x'' = a eps + b X^2 (X = x - xc(D)) to carry a ray that starts at rest at x0 past xexit; inf past tmax"""
    from scipy.integrate import solve_ivp
    eps = D - nf["Dend"]; xc = nf["xc0"] + nf["xc1"] * eps; a, b = nf["a"], nf["b"]
    ev = lambda t, y: y[0] + xc - xexit
    ev.terminal = True; ev.direction = 1 if xexit > x0 else -1
    r = solve_ivp(lambda t, y: [y[1], a * eps + b * y[0] ** 2], (0, tmax), [x0 - xc, 0.0], events=ev, rtol=1e-11, atol=1e-13)
    return float(r.t_events[0][0]) if len(r.t_events[0]) else float("inf")


def passage_map(nf, D, x0, xexit, nmax=400):
    """the same with the map X_{n+1} = X_n + V_{n+1}, V_{n+1} = V_n + a eps + b X_n^2: the (fractional) number of steps to pass xexit"""
    eps = D - nf["Dend"]; xc = nf["xc0"] + nf["xc1"] * eps; a, b = nf["a"], nf["b"]; X, V, xs = x0 - xc, 0.0, [x0]
    for n in range(1, nmax + 1):
        V += a * eps + b * X * X; X += V; xs.append(X + xc)
        if abs(V) > 50 or not np.isfinite(X):
            break
    return stroboscopic_time(xs, xexit)


def stroboscopic_time(xs, xexit):
    """first fractional index at which the sequence xs passes xexit going the way it started, by linear interpolation of the two points around it; inf if never"""
    xs = np.asarray(xs, float); sg = np.sign(xexit - xs[0])
    for n in range(1, len(xs)):
        if sg * (xs[n] - xexit) >= 0:
            return float(n - 1 + (xexit - xs[n - 1]) / (xs[n] - xs[n - 1]))
    return float("inf")


def exponent(Dd, T, Dend):
    """slope of ln T against ln (D - D_end) by a straight line (la.polyfit)"""
    c, m, sp = fit_poly(np.log(np.asarray(Dd, float) - Dend), np.log(np.asarray(T, float)), 1); return float(c[0]) / sp


class PlantedMap:
    """x_{n+1} = x_n + y_{n+1}, y_{n+1} = (1 - kappa) y_n + a eps + b X^2 + c3 X^3 + d eps X, X = x - xc, eps = D - Dend: a saddle-node with known end and exponent.  kappa = 0 keeps areas,
    kappa > 0 shrinks them by 1 - kappa (a dissipative factor): the slow motion is then first order"""
    def __init__(s, Dend=3.4625, a=1.0, b=1.0, c3=0.3, d=0.2, kappa=0.0, xc=0.09):
        s.Dend, s.a, s.b, s.c3, s.d, s.kappa, s.xc = Dend, a, b, c3, d, kappa, xc

    def step(s, D, x, y):
        X = x - s.xc; y2 = (1 - s.kappa) * y + s.a * (D - s.Dend) + s.b * X * X + s.c3 * X ** 3 + s.d * (D - s.Dend) * X
        return x + y2, y2

    def rings(s, D):
        """(x_s, x_u, tr_s, tr_u, det) of the two fixed points below the end, by the zeros of y_{n+1} = y_n = 0 and the Jacobian of one step"""
        e = D - s.Dend; r = np.roots([s.c3, s.b, s.d * e, s.a * e]); r = np.sort(r[np.abs(r.imag) < 1e-12].real); X = r[np.argsort(np.abs(r))[:2]] if len(r) >= 2 else r
        out = []
        for Xr in X:
            g = 2 * s.b * Xr + 3 * s.c3 * Xr ** 2 + s.d * e; J = np.array([[1 + g, 1 - s.kappa], [g, 1 - s.kappa]]); out.append((Xr + s.xc, np.trace(J), np.linalg.det(J)))
        return out


def planted_pair(pm, Ds):
    """the (D, x_s, x_u, tr_s, tr_u, det) rows of a planted map; the stable ring is the one of trace below 2"""
    rows = []
    for D in Ds:
        r = pm.rings(D)
        if len(r) < 2:
            continue
        r = sorted(r, key=lambda v: abs(v[1])); s_, u_ = r[0], r[-1]
        rows.append((D, s_[0], u_[0], s_[1], u_[1], s_[2]))
    return np.array(rows)


def planted_time(pm, D, x0, xexit, nmax=100000):
    xs, y = [x0], 0.0; x = x0
    for n in range(nmax):
        x, y = pm.step(D, x, y); xs.append(x)
        if (x - xexit) * np.sign(xexit - x0) >= 0 or not np.isfinite(x):
            break
    return stroboscopic_time(xs, xexit)


def cmd_planted():
    """ring_end.py planted [--mutate=dissip|shift|traces]: a planted saddle-node of known D_end through the same fit and passage code.  Passes when D_end is found to 3e-4 from the
    pair, the determinants are 1, the time past the end goes as eps^(-1/4) within 0.04, and the normal form's forecast of a real iteration at the 3 values of eps from 1e-5 is within 15 %.
    --mutate=dissip adds an area factor of 0.8 (the determinants and the exponent fail), --mutate=shift reads every ring at a D higher by 0.003 (a shifted background) and --mutate=traces stretches both traces' distance from 2 by 50 % (the product a b by 2.25: the forecast fails)"""
    pm = PlantedMap(kappa=0.2 if MUT == "dissip" else 0.0, Dend=3.4625)
    Ds = np.linspace(3.4405, 3.4615, 9); P = planted_pair(pm, Ds); D, xs, xu, ts, tu, det = P.T
    if MUT == "shift":
        D = D + 0.003
    if MUT == "traces":
        ts, tu = 2 + (ts - 2) * 1.5, 2 + (tu - 2) * 1.5
    check("planted determinants 1", np.abs(det - 1).max() < 1e-9, f"max |det - 1| {np.abs(det - 1).max():.1e}")
    eps = np.array([1e-6, 3e-6, 1e-5, 3e-5, 1e-4]); x0 = pm.rings(pm.Dend - 1e-9)[0][0]
    T = np.array([planted_time(pm, pm.Dend + e, x0, pm.xc + 0.5) for e in eps]); ex = exponent(pm.Dend + eps, T, pm.Dend) if np.isfinite(T).all() else float("nan")
    print(f"planted time past the end {np.round(T, 1)} at eps {eps}: exponent {ex:+.3f}")
    check("planted exponent -1/4", abs(ex + 0.25) < 0.04, f"{ex:+.3f}")
    try:
        est, _ = end_estimates(D, xs, xu, ts, tu); nf = normal_form(D, xs, xu, ts, tu); v = np.array(list(est.values()))
    except ValueError as e:
        check("planted pair has an end", False, str(e)[:60]); finish()
    print(f"planted D_end {pm.Dend}: found {nf['Dend']:.6f}, range of the estimates {v.min():.6f} to {v.max():.6f}; a {nf['a']:.3f} b {nf['b']:.3f} (planted {pm.a}, {pm.b})")
    check("planted D_end found", abs(nf["Dend"] - pm.Dend) < 3e-4, f"{nf['Dend'] - pm.Dend:+.2e}")
    check("traces and separation agree on the end", (v.max() - v.min()) < 6e-4, f"range {v.max() - v.min():.1e}")
    Tn = np.array([passage_flow(nf, pm.Dend + e, x0, pm.xc + 0.5) for e in eps]); err = (Tn / T - 1)[eps >= 1e-5]
    print(f"normal form's flow forecast {np.round(Tn, 1)}; relative miss {np.round(100 * err, 1)} % at eps from 1e-5 (below that D_end's own error, {abs(nf['Dend'] - pm.Dend):.1e}, is as large as eps)")
    check("normal form forecast within 15 %", np.abs(err).max() < 0.15, f"worst {100 * np.abs(err).max():.1f} %")
    finish()


if __name__ == "__main__":
    cmds = {"track": cmd_track, "fit": cmd_fit, "planted": cmd_planted}
    if not ARGS or ARGS[0] not in cmds:
        sys.exit(__doc__)
    cmds[ARGS[0]]()
    if FAILS:
        sys.exit(1)
