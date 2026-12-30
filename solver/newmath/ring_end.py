#!/usr/bin/env python3
"""ring_end.py: where do the two closed light rays of solution 1 meet, and what ends them? (#1335; notes/RING_END.md)

Rays are those of light_rays.py: the flow of h = x pi + alpha S in (x, y = x pi) over a half echo, a closed ray is a fixed point of the half-echo
return map P, and the map keeps areas (det = 1).  Samples are the files of `light_rays.py sample` (polar gauge) or `light_rays_higher.py sample`
(gauge of Reiterer and Trubowitz, x there is xi); the existence, the traces and the turns do not depend on the gauge, x does.  Float64; no longdouble.

    ring_end.py track SAMPLE.npz ... --out=CSV [--guess=x:y,x:y] [--scan=1]   both closed rays of each sample by Newton (DOP853) from the guesses, from the nearest
                                                                          sample's rings by default, from the scan of light_rays.py with --scan=1
    ring_end.py fit CSV [--out=CSV] [--lo=D] [--mutate=...]               D_end of the pair from sep^2, (tr - 2)^2 of each ring, the trace sum and the product a b
    ring_end.py planted [--mutate=...]                                    planted maps with known D_end, exponent and area factor through the same fit and passage code
    ring_end.py table TRACK.csv ... --out=ring_end_rings.csv              the `track` CSVs of several samplings in one table (a column `sampling` names the nodes and harmonics of each sample)
    ring_end.py score RAYS.csv ... --out=ring_end_rays.csv [--Dend=D] [--mutate=scale|exp]  the rays of several runs in one table, scored against the forecast of step 2 (bars fixed beforehand)
                                                                          and the exponent of the half echoes against D - D_end just above the end
    ring_end.py rays SAMPLE.npz ... --x0=X --y0=Y [--K=8] [--rk4=1600] [--own=SAMPLE.npz] [--out=CSV] [--mutate=start]
                                                                          one ray from (x0, y0) at phase 0, followed over K half echoes in each sample's background, and the
                                                                          fractional number of half echoes to a return farther than delta from x0 (delta 0.05, 0.1, 0.2)
    ring_end.py margin IDENTITY.csv SUPPLY.csv [--Dend=D] [--mutate=shift]  the need Balpha[alpha S] of the two rings against the supply at each D, and where the supply meets the need of the merged ring
    ring_end.py derive                                                    sympy check of the identities of notes/RING_END.md

Solution 2 (notes/RING_END.md 5): ring_end_rings_s2.csv is `table` of the `track` CSVs of its states at D 3.73125 to 3.75 (none at D 3.74525 and 3.75), ring_end_pairs_s2.csv is
`fit ring_end_rings_s2.csv --out=ring_end_pairs_s2.csv`; ring_end_rings_s2low.csv holds the rows of its lower pair at D 3.33438 and 3.3375 from rings_all.csv of the raw folder
I1335-ringsup-dh610 (solution 2, the traces below 10), fitted the same way.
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
    """polish a closed ray of the half-echo map from z0 = (x, y): (x, y, turns, trace, det) or None.  DOP853 by default; --rk4=N uses N steps of RK4 (about 50 times faster)"""
    tol = float(KW.get("tol", 1e-11))
    if "rk4" in KW:
        z = np.array(z0, float).reshape(2, 1)
        for _ in range(30):
            zT, Phi, ang, alive, _, _ = L.rk4(b, 0.0, b.Delta / 2, z, int(KW["rk4"]), xlim=(b.XLO, 1.0))
            r = (zT - z)[:, 0]; Pm = Phi[:, :, 0]
            if np.abs(r).max() < tol * max(1, np.abs(z).max()):
                return z[0, 0], z[1, 0], abs(ang[0]) / 2 / np.pi, Pm[0, 0] + Pm[1, 1], np.linalg.det(Pm)
            z = z - np.linalg.solve(Pm - np.eye(2), r).reshape(2, 1)
        return None
    r = L.polish(b, 0.0, b.Delta / 2, z0, tol=tol)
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


# ------------------------------------------------------------------------------------------------------ identities of a closed ray
def cmd_derive():
    """ring_end.py derive [--mutate=sign|coef]: sympy check of the identities of a closed ray, for h = x pi + alpha S, S = sqrt(pi^2/a^2 + 1/x^2), s = pi/(a S):
    x'/x = 1 + (alpha/a) s/x;  y' = alpha S (1 + x s^2 a_x/a - x alpha_x/alpha) for y = x pi;  h' = alpha_tau S - alpha pi^2 a_tau/(a^3 S);  and the two test cases
    (Schwarzschild r = 3M: x alpha_x/alpha = 1; flat space: 0)"""
    import sympy as sp
    t, x = sp.symbols("tau x", positive=True); pi = sp.symbols("pi", real=True)
    a = sp.Function("a")(t, x); al = sp.Function("alpha")(t, x)
    S = sp.sqrt(pi ** 2 / a ** 2 + 1 / x ** 2); h = x * pi + al * S
    X, P = sp.diff(h, pi), -sp.diff(h, x); sn = pi / (a * S)
    k = 2 if MUT == "coef" else 1
    claim_x = 1 + al / a * sn / x
    yd = sp.diff(x * pi, x) * X + sp.diff(x * pi, pi) * P
    sg = -1 if MUT == "sign" else 1
    claim_y = al * S * (1 + sg * k * x * sn ** 2 * sp.diff(a, x) / a - x * sp.diff(al, x) / al)
    claim_h = sp.diff(al, t) * S - al * pi ** 2 * sp.diff(a, t) / (a ** 3 * S)
    check("x'/x = 1 + c s / x", sp.simplify(X / x - claim_x) == 0)
    check("y' = alpha S (1 + x s^2 a_x/a - x alpha_x/alpha)", sp.simplify(yd - claim_y) == 0)
    check("h' = alpha_tau S - alpha pi^2 a_tau/(a^3 S)", sp.simplify(sp.diff(h, t) - claim_h) == 0)
    r, M = sp.symbols("r M", positive=True)
    alS = sp.sqrt(1 - 2 * M / r)
    check("Schwarzschild: x alpha_x/alpha = 1 at r = 3M", sp.simplify((r * sp.diff(alS, r) / alS).subs(r, 3 * M) - 1) == 0)
    check("flat space: x alpha_x/alpha = 0", sp.simplify(r * sp.diff(sp.Integer(1) + 0 * r, r)) == 0)
    finish()


def cmd_margin():
    """ring_end.py margin IDENTITY.csv SUPPLY.csv [--Dend=3.46266] [--mutate=shift]: a closed ray needs Balpha[alpha S] = 1 + Ba[alpha S] (columns of the identity table); the supply is the largest
    half-echo mean of x alpha_x/alpha at one x (uniform in tau).  Prints both at each D, the need of the pair at D_end (the mean of the two needs, a polynomial of degree 1 in D through the
    last three pairs, and of degree 2 through the last four, which must agree to 0.003) and the D above D_end at which the supply falls to that need"""
    import la
    Dend = float(KW.get("Dend", 3.46266)); I = list(csv.DictReader(open(ARGS[1]))); Sup = {round(float(r["D"]), 6): float(r["supply_uniform"]) for r in csv.DictReader(open(ARGS[2]))}
    Ds = sorted({round(float(r["D"]), 6) for r in I}); pair = {}
    print("D        need stable  need unstable  supply   margin stable  margin unstable")
    for D in Ds:
        n = {r["kind"]: float(r["Balpha[alpha S]"]) for r in I if round(float(r["D"]), 6) == D}
        pair[D] = 0.5 * (n["stable"] + n["unstable"])
        print(f"{D:.6f} {n['stable']:.5f}      {n['unstable']:.5f}        {Sup[D]:.5f}  {Sup[D] - n['stable']:+.5f}       {Sup[D] - n['unstable']:+.5f}")
    D = np.array(Ds); m = np.array([pair[d] for d in Ds]); sh = 0.02 if MUT == "shift" else 0.0
    need = {}
    for deg, k in ((1, 3), (2, 4)):
        c = la.polyfit(D[-k:] - Dend, m[-k:], deg); need[deg] = float(c[-1]) + (sh if k == 4 else 0.0)
    print(f"need of the merged ring at D_end {Dend}: {need[1]:.5f} (degree 1, last three pairs), {need[2]:.5f} (degree 2, last four)")
    check("the two extrapolations of the need agree to 0.003", abs(need[1] - need[2]) < 0.003, f"{abs(need[1] - need[2]):.5f}")
    above = sorted((d, v) for d, v in Sup.items() if d > Dend)
    cross = float("nan")
    for (d1, v1), (d2, v2) in zip(above, above[1:]):
        if v1 >= need[2] >= v2:
            cross = d1 + (v1 - need[2]) / (v1 - v2) * (d2 - d1); break
    nearest = min(Sup, key=lambda d: abs(d - Dend))
    print(f"supply at the last D below D_end {max(d for d in Sup if d < Dend):.6f}: {Sup[max(d for d in Sup if d < Dend)]:.5f}; first D above {above[0][0]:.6f}: {above[0][1]:.5f}")
    print(f"the supply (linear between samples) falls to the need of the merged ring at D {cross:.5f}, which is {cross - Dend:+.5f} above D_end")
    margin = Sup[max(d for d in Sup if d < Dend)] - need[2]
    print(f"margin (supply minus need) at the last D below D_end: {margin:+.5f}")
    finish()


def ring_path(L, b, z0, N=800):
    """x(tau), y(tau) of the ray from z0 over a half echo at N + 1 equal times (DOP853)"""
    from scipy.integrate import solve_ivp
    T = b.Delta / 2
    def f(tt, v):
        X, P, _, _ = L.field_y(b, tt, v[0:1], v[1:2]); return [X[0], P[0]]
    r = solve_ivp(f, (0.0, T), z0, method="DOP853", rtol=1e-12, atol=1e-13, t_eval=np.linspace(0, T, N + 1))
    return r.t, r.y


def pmean(t, f, w=None):
    """mean of f over a closed path with weight w (trapezoid)"""
    w = np.ones_like(f) if w is None else w
    return np.trapezoid(f * w, t) / np.trapezoid(w, t)


WEIGHTS = {"alpha S": lambda al, S, x: al * S, "1": lambda al, S, x: np.ones_like(x), "alpha": lambda al, S, x: al, "S": lambda al, S, x: S, "alpha/x": lambda al, S, x: al / x}


def ring_averages(L, b, z0, N=800):
    """the means along a closed ray: <c s / x> (uniform in tau; the identity says -1) and, for each weight, B = <w (x alpha_x/alpha - s^2 x a_x/a)>; for w = alpha S it must be 1"""
    t, z = ring_path(L, b, z0, N); x, y = z; pi = y / x
    a = np.empty_like(x); ax = np.empty_like(x); al = np.empty_like(x); alx = np.empty_like(x)
    for i in range(len(t)):
        e = b.eval(t[i], x[i:i + 1]); a[i], ax[i], al[i], alx[i] = e[0][0], e[1][0], e[3][0], e[4][0]
    S = np.sqrt(pi ** 2 / a ** 2 + 1 / x ** 2); s = pi / (a * S); c = al / a
    xa, xl = x * alx / al, s ** 2 * x * ax / a
    if MUT == "weight":
        al = al * np.exp(0.1 * t)
    out = {"cs_over_x": pmean(t, c * s / x), "closure": abs(x[-1] - x[0]) + abs(y[-1] - y[0])}
    for k, w in WEIGHTS.items():
        W = w(al, S, x); out[f"B[{k}]"] = pmean(t, xa - xl, W); out[f"Balpha[{k}]"] = pmean(t, xa, W); out[f"Ba[{k}]"] = pmean(t, xl, W)
    return out


def supply(L, b, xs, N=200):
    """the largest mean of x alpha_x/alpha at one x over a half echo, uniform and weighted by alpha/x (the weight alpha S of a ray at fixed x with s = 0), over xs"""
    t = np.linspace(0, b.Delta / 2, N + 1); res = {"uniform": [], "alpha/x": []}
    ev = [b.eval(tt, xs) for tt in t]
    xa = np.array([xs * e[4] / e[3] for e in ev]); al = np.array([e[3] for e in ev])
    res["uniform"] = np.trapezoid(xa, t, axis=0) / (t[-1] - t[0])
    wgt = al / xs[None, :]; res["alpha/x"] = np.trapezoid(xa * wgt, t, axis=0) / np.trapezoid(wgt, t, axis=0)
    return res


def cmd_identity():
    """ring_end.py identity RINGS.csv ... --dirs=DIR,DIR [--sampling=nq160] --out=ring_end_identity.csv [--mutate=weight]: for each ring row, the means of the identities along the ray (columns of ring_averages), and the
    supply: the largest mean of x alpha_x/alpha over x in 0.02 to 0.9 of the sample, uniform in tau and weighted by alpha / x"""
    L = load_rays(); dirs = KW["dirs"].split(","); out = []
    for f in ARGS[1:]:
        for r in csv.DictReader(open(f)):
            if r["kind"] not in ("stable", "unstable") or ("sampling" in r and r["sampling"] != KW.get("sampling", "nq160")):
                continue
            path = next(os.path.join(d, r["state"] + ".npz") for d in dirs if os.path.exists(os.path.join(d, r["state"] + ".npz")))
            b, _ = state_for(L, path); av = ring_averages(L, b, np.array([float(r["x"]), float(r["y"])]))
            sp = supply(L, b, np.linspace(0.02, 0.9, 441))
            xs = np.linspace(0.02, 0.9, 441)
            row = dict(state=r["state"], D=r["D"], kind=r["kind"], x=r["x"], **av, supply_uniform=sp["uniform"].max(), supply_x_uniform=xs[sp["uniform"].argmax()],
                       supply_weighted=sp["alpha/x"].max(), supply_x_weighted=xs[sp["alpha/x"].argmax()])
            out.append(row); print(r["state"], r["kind"], "  ".join(f"{k} {v:.6f}" for k, v in row.items() if k not in ("state", "kind", "D", "x")), flush=True)
    bad = [r for r in out if abs(r["B[alpha S]"] - 1) > 1e-6 or abs(r["cs_over_x"] + 1) > 1e-6]
    check("closed rays obey the two identities", out and not bad, f"worst |B - 1| {max(abs(r['B[alpha S]'] - 1) for r in out):.1e}, worst |<c s/x> + 1| {max(abs(r['cs_over_x'] + 1) for r in out):.1e} (bar 1e-6)")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(list(out[0])); w.writerows([[f"{v:.9g}" if isinstance(v, float) else v for v in r.values()] for r in out])
    finish()


def cmd_supply():
    """ring_end.py supply SAMPLE.npz ... --out=ring_end_supply.csv: for each sample the largest over x (0.02 to 0.9) of the half-echo mean of x alpha_x/alpha, uniform in tau and weighted by alpha / x,
    with the x of the largest, and the value at the x of the best weighted mean of the half-echo mean of s^2 x a_x/a for a ray with s = 1 at that x (the part the ray's own motion takes back)"""
    L = load_rays(); xs = np.linspace(0.02, 0.9, 441); rows = []
    for f in ARGS[1:]:
        b, gauge = state_for(L, f); sp = supply(L, b, xs); name = os.path.basename(f)[:-4]
        r = [name, f"{b.n + 2:.9g}", gauge, f"{sp['uniform'].max():.6f}", f"{xs[sp['uniform'].argmax()]:.4f}", f"{sp['alpha/x'].max():.6f}", f"{xs[sp['alpha/x'].argmax()]:.4f}"]
        rows.append(r); print(*r, flush=True)
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["state", "D", "gauge", "supply_uniform", "x_uniform", "supply_weighted", "x_weighted"]); w.writerows(rows)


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


def analytic_ends(D, xs, xu, ts, tu, degs=(1, 2)):
    """D_end from the combinations of the pair that are analytic in D across the end: sep^2 = (x_u - x_s)^2, ((tr_u - tr_s) / 2)^2 and (tr_s + tr_u) / 2 - 2 are polynomials in D_end - D
    (the single traces are not: they carry a (D_end - D)^(3/2) term).  Zero above the last D of the polynomial of each degree"""
    D = np.asarray(D, float); xs, xu, ts, tu = (np.asarray(v, float) for v in (xs, xu, ts, tu)); est = {}
    for k, q in (("sep2", (xu - xs) ** 2), ("tr_diff", ((tu - ts) / 2) ** 2), ("tr_sum", (ts + tu) / 2 - 2)):
        for d in degs:
            if len(D) > d:
                c, m, sp = fit_poly(D, q, d); est[f"{k}_{d}"] = zero_above(c, m, sp, D.max())
    return est


def cmd_fit():
    """ring_end.py fit CSV [--lo=D] [--hi=D] [--out=ring_end_pairs.csv]: the pair of the rows of kind stable and unstable at each D of a `track` CSV (the D between --lo and --hi), the D_end of each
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
        print(f"D_end from {k}" + ("" if k.startswith("sep2") else " (a single trace has a (D_end - D)^(3/2) term: not used)") + f": {v:.5f}   slope {slope[k]:.5g}")
    an = analytic_ends(D, xs, xu, ts, tu)
    for k, v in an.items():
        print(f"D_end from {k}: {v:.5f}")
    v = np.array([e for e in an.values() if np.isfinite(e)]); print(f"D_end range of the {len(v)} analytic estimates {v.min():.5f} to {v.max():.5f}, median {np.median(v):.5f} (a spread over the quantity and the degree, not an error bar)")
    nf = normal_form(D, xs, xu, ts, tu, Dend=float(np.median(v)))
    print(f"normal form at D_end {nf['Dend']:.5f}: a b {nf['ab']:.2f}, a / b {nf['ratio']:.5f}, a {nf['a']:.4f}, b {nf['b']:.3f}, centre xc0 {nf['xc0']:.5f} slope {nf['xc1']:.4f}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(["D", "x_stable", "x_unstable", "sep2", "trace_stable", "trace_unstable", "trace_sum_minus_4"])
            w.writerows([[f"{r[0]:.9g}", f"{r[1]:.10g}", f"{r[2]:.10g}", f"{(r[2] - r[1]) ** 2:.10g}", f"{r[3]:.10g}", f"{r[4]:.10g}", f"{r[3] + r[4] - 4:.10g}"] for r in P])
    return est, slope, P


def normal_form(D, xs, xu, ts, tu, Dend=None):
    """the saddle-node normal form from the pair below its end: in x'' = a (D - D_end) + b (x - xc)^2 (half echoes as time) the rings are at x - xc = -+ sqrt(-a eps / b) and
    their traces are 2 + 2 b (x - xc), so (tr - 2)^2 = 4 a b (D_end - D) and sep^2 = 4 (a / b) (D_end - D).  Returns D_end, a, b, xc(D) = xc0 + xc1 (D - D_end) by straight lines through
    the pair's midpoints, and the product a b (mean of the two traces' fits) and the ratio a / b of the separation's fit.  The signs of a and b follow the orientation of the pair"""
    D = np.asarray(D, float); xs, xu, ts, tu = (np.asarray(v, float) for v in (xs, xu, ts, tu))
    est, _ = end_estimates(D, xs, xu, ts, tu, degs=(1,)); Dend = float(np.median(list(est.values()))) if Dend is None else Dend
    k = {}
    for name, q in (("sep2", (xu - xs) ** 2), ("ts", (ts - 2) ** 2), ("tu", (tu - 2) ** 2), ("tdiff", ((tu - ts) / 2) ** 2)):
        c, m, sp = fit_poly(D - Dend, q, 1); k[name] = -float(c[0]) / sp                     # q = k (D_end - D)
    if len(D) > 3:                                           # the single traces carry a (D_end - D)^(3/2) term: the analytic ((tr_u - tr_s) / 2)^2 = 4 a b (D_end - D) + ... at degree 2
        for name, q in (("tdiff", ((tu - ts) / 2) ** 2), ("sep2", (xu - xs) ** 2)):
            c, m, sp = fit_poly(D - Dend, q, 2); k[name] = -float(np.polyval(np.polyder(c), (0.0 - m) / sp)) / sp
    ab, ratio = 0.25 * k["tdiff"], 0.25 * k["sep2"]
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


def cmd_table():
    """ring_end.py table TRACK.csv ... --out=ring_end_rings.csv: the rows of the `track` CSVs, each state once (a row repeated in two files is dropped), by D, the first sampling of a D first;
    the column `sampling` is the part of the state name after D (nq160: 160 nodes in x; nq240; h24_nq160: harmonics up to 24)"""
    rows, seen = [], set()
    for f in ARGS[1:]:
        for r in csv.DictReader(open(f)):
            key = (r["state"], r["kind"], r["x"][:9])
            if key in seen:
                continue
            seen.add(key); r["sampling"] = r["state"].split("_", 1)[1] if "_" in r["state"] else ""; rows.append(r)
    order = {"nq160": 0, "nq240": 1, "h24_nq160": 2, "nq40": 3}
    rows.sort(key=lambda r: (float(r["D"]), order.get(r["sampling"], 9), r["kind"] != "stable"))
    cols = ["state", "D", "gauge", "x", "y", "turns", "trace", "det", "kind", "sampling"]
    print(f"{len(rows)} rows, {len({r['D'] for r in rows})} D, samplings {sorted({r['sampling'] for r in rows})}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(cols); w.writerows([[r[c] for c in cols] for r in rows])


def ray_sequence(L, b, z0, K, N):
    """x, y of a ray at each return to phase 0 over K half echoes of the sample's background (the half-echo map applied K times), and the part of the half echo after the last return at which
    the ray left x in (XLO, 1) (nan if it did not); a ray that has left has x = y = nan at that return"""
    z = np.array(z0, float).reshape(2, 1); xs, ys = [z[0, 0]], [z[1, 0]]; frac = float("nan")
    for _ in range(K):
        zT, Phi, ang, alive, _, tl = L.rk4(b, 0.0, b.Delta / 2, z, N, xlim=(b.XLO, 1.0))
        if not alive[0]:
            xs.append(np.nan); ys.append(np.nan); frac = float(tl[0]) / (b.Delta / 2); break
        z = zT; xs.append(z[0, 0]); ys.append(z[1, 0])
    return xs, ys, frac


def half_echoes_to(xs, delta, frac=float("nan")):
    """(low, high) of the fractional number of half echoes until a return is farther than delta from the start: linear interpolation of |x_k - x_0| between the two returns around it
    (low = high).  A ray that leaves the region between two returns, before it was delta away at a return, has low = the last return and high = that return plus the part of the half
    echo at which it left; (inf, inf) if it stays through all the returns"""
    d = np.abs(np.asarray(xs, float) - xs[0])
    for k in range(1, len(d)):
        if np.isnan(d[k]):
            return float(k - 1), float(k - 1) + frac
        if d[k] >= delta:
            v = float(k - 1 + (delta - d[k - 1]) / (d[k] - d[k - 1])); return v, v
    return float("inf"), float("inf")


FORECAST = {3.475: (1.57, 2.04), 3.5: (0.93, 1.29), 3.55: (0.40, 0.88), 3.6: (0.25, 0.71)}    # delta 0.1: normal-form map, normal-form flow (forecast.md, written before any ray)
BAR_RAYS = 0.15


def cmd_score():
    """ring_end.py score RAYS.csv ... --out=ring_end_rays.csv [--Dend=D] [--mutate=scale|exp]: one row per D (delta 0.1) with the forecast of the normal-form map and flow and the signed
    difference; the bar (15 % of the count, at D 3.475 and 3.5, against the map, which was the forecast) and the local exponents d ln T / d ln (D - D_end) between neighbouring D with
    D - D_end below 0.005.  --mutate=scale multiplies the counts at D 3.5 by 1.3 (the bar against the flow, which the real counts meet, must then fail), --mutate=exp replaces the counts by (D - D_end)^(-1/2) (the exponent test must say -1/2)"""
    import la
    Dend = float(KW.get("Dend", 3.46266)); res = {}
    allrows = []
    for f in ARGS[1:]:
        for r in csv.DictReader(open(f)):
            allrows.append(r)
            if r["return"] == "0":
                res[round(float(r["D"]), 6)] = (float(r["half_echoes_0.1_low"]), float(r["half_echoes_0.1_high"]))
    Ds = sorted(res)
    if MUT == "scale":
        res[3.5] = tuple(1.3 * v for v in res[3.5])
    if MUT == "exp":
        res = {D: (0.2 * (D - Dend) ** -0.5,) * 2 for D in Ds}
    print("D         D-D_end    half echoes (delta 0.1)   forecast map, flow     (count - map)/map   (count - flow)/flow")
    for D in Ds:
        lo, hi = res[D]; fc = FORECAST.get(round(D, 3)); sd = ""
        if fc:
            sd = f"  {fc[0]:.2f} {fc[1]:.2f}   {(lo / fc[0] - 1) * 100:+.1f} %   {(lo / fc[1] - 1) * 100:+.1f} %"
        print(f"{D:.6f}  {D - Dend:.5f}   {lo:.3f}" + ("" if lo == hi else f"-{hi:.3f}") + sd)
    for D in (3.475, 3.5):
        lo = res[D][0]; err = lo / FORECAST[D][0] - 1
        check(f"bar: count at D {D} within {BAR_RAYS * 100:.0f} % of the map's forecast", abs(err) < BAR_RAYS, f"{err * 100:+.1f} % (against the flow {(lo / FORECAST[D][1] - 1) * 100:+.1f} %)")
        errf = lo / FORECAST[D][1] - 1
        check(f"same bar against the flow, the other end of the bracket, at D {D}", abs(errf) < BAR_RAYS, f"{errf * 100:+.1f} %")
    near = [D for D in Ds if 0 < D - Dend < 0.005 and np.isfinite(res[D][0])]
    u = np.array([D - Dend for D in near]); Tl = np.array([res[D][0] for D in near]); Th = np.array([res[D][1] for D in near])
    for i in range(len(near) - 1):
        print(f"local exponent between D {near[i]:.5f} and {near[i + 1]:.5f}: {np.log(Tl[i + 1] / Tl[i]) / np.log(u[i + 1] / u[i]):+.3f} (low ends) {np.log(Th[i + 1] / Th[i]) / np.log(u[i + 1] / u[i]):+.3f} (high ends)")
    fits = {}
    for lo_i in range(0, len(near) - 2):
        for hi_i in range(lo_i + 3, len(near) + 1):
            for nm, T in (("low", Tl), ("high", Th)):
                fits[(lo_i, hi_i, nm)] = la.polyfit(np.log(u[lo_i:hi_i]), np.log(T[lo_i:hi_i]), 1)[0]
    ex = np.array(list(fits.values()))
    print(f"exponent of the least-squares line of ln T on ln(D - D_end), {len(ex)} fits (windows of 3 or more of the {len(near)} D with D - D_end below 0.005, low and high ends of a ray that left between "
          f"returns): median {np.median(ex):+.3f}, range {ex.min():+.3f} to {ex.max():+.3f} (a spread over the windows and the ends, not an error bar)")
    check("the exponent is nearer -1/4 than -1/2 (area-preserving)", abs(np.median(ex) + 0.25) < abs(np.median(ex) + 0.5), f"median {np.median(ex):+.3f}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); cols = list(allrows[0]); w.writerow(cols); w.writerows([[r[c] for c in cols] for r in allrows])
    finish()


def cmd_rays():
    """ring_end.py rays SAMPLE.npz ... --x0=X --y0=Y [--K=8] [--rk4=1600] [--own=SAMPLE.npz] [--out=CSV] [--mutate=start]: the ray of the ring at D_own (x0, y0) in the backgrounds of the samples.
    --own= runs it first in its own background, where it must come back to 1e-6 at every return of the first 20 (--mutate=start moves x0 by 0.01 and must fail that)"""
    L = load_rays(); x0, y0 = float(KW["x0"]) + (0.01 if MUT == "start" else 0.0), float(KW["y0"]); K = int(KW.get("K", 8)); N = int(KW.get("rk4", 1600)); rows = []
    if "own" in KW:
        b, _ = state_for(L, KW["own"]); xs, ys, _ = ray_sequence(L, b, (x0, y0), 20, N)
        dev = float(np.nanmax(np.abs(np.asarray(xs) - x0)))
        check("the ring's own ray comes back to 1e-6 at 20 returns", dev < 1e-6, f"largest |x_k - x_0| {dev:.2e} at D {b.n + 2:.6f}")
    for f in ARGS[1:]:
        b, gauge = state_for(L, f); D = b.n + 2; xs, ys, frac = ray_sequence(L, b, (x0, y0), K, N)
        cnt = {dl: half_echoes_to(xs, dl, frac) for dl in (0.05, 0.1, 0.2)}
        show = lambda lh: f"{lh[0]:.3f}" if lh[0] == lh[1] else f"{lh[0]:.3f}-{lh[1]:.3f}"
        print(f"D {D:.6f}: x at the returns " + " ".join(f"{v:.4f}" for v in xs) + "  | half echoes to leave by 0.05, 0.1, 0.2: " + " ".join(show(cnt[d]) for d in (0.05, 0.1, 0.2)), flush=True)
        for k, (x, y) in enumerate(zip(xs, ys)):
            rows.append([os.path.basename(f)[:-4], f"{D:.8f}", gauge, k, f"{x:.8f}", f"{y:.8f}", *(f"{cnt[d][i]:.4f}" for d in (0.05, 0.1, 0.2) for i in (0, 1))])
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["state", "D", "gauge", "return", "x", "y", "half_echoes_0.05_low", "half_echoes_0.05_high", "half_echoes_0.1_low", "half_echoes_0.1_high", "half_echoes_0.2_low", "half_echoes_0.2_high"]); w.writerows(rows)
    finish()


if __name__ == "__main__":
    cmds = {"track": cmd_track, "fit": cmd_fit, "planted": cmd_planted, "derive": cmd_derive, "identity": cmd_identity, "supply": cmd_supply, "rays": cmd_rays, "table": cmd_table, "margin": cmd_margin, "score": cmd_score}
    if not ARGS or ARGS[0] not in cmds:
        sys.exit(__doc__)
    cmds[ARGS[0]]()
    if FAILS:
        sys.exit(1)
