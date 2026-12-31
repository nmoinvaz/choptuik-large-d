#!/usr/bin/env python3
"""at_ring_end.py: test waves of angular number l where the light rings of solution 1 end (#1335; notes/RINGS_MERGE_WAVES.md)

Near the end D_end the half-echo map of a ray is the time-1 flow of H = p^2/(2) + b q^3/3 + a eps q (eps = D - D_end) and a wave of angular
number l is that H with hbar = 1/L, L = l + (D - 3)/2.  a and b follow from the stored ring pair: tr_c - 2 = i sqrt(eps) Q with Q = 2 sqrt(a b) and
Im g = eps^(3/2) P with P = (2/3) a^(3/2) b^(-1/2).  Scaling q, p, H by hbar gives h = P^2/2 + X^3/3 + alpha X with
alpha = a b^(-3/5) L^(4/5) eps, and the loss of growth per half echo, n/2 - Re lambda = b^(2/5) L^(-1/5) |Im e_0(alpha)| / T_h, e_0 the lowest
resonance of h (complex scaling).

    at_ring_end.py forecast RINGS.csv --dirs=. --walk=CSV,CSV,... [--zeros=CSV] [--out=at_ring_end_forecast.csv] [--mutate=...]
        the forecast of notes/RINGS_MERGE_WAVES.md 1 from the stored rings (`ring_end_rings.csv`) and Delta(D) of the walk tables:
        a, b, T_h, the lowest resonances of h, the loss at the points to be solved, the collapse forms, and the ends of growth
        against the stored zeros (`wave_lobes_zeros.csv`).  Checks: resonances independent of basis and angle, large-alpha
        limit equal to the classical value plus the zero-point term.  --mutate=flip (sign of the zero-point term) must fail.

    at_ring_end.py rate SAMPLE.npz --l=L [--N=N] [--x_in=X] [--mass=1] [--out=RATES/D{D}_l{l}_N{N}.csv]
        the leading Floquet rate of the test field on a sample of a stored state (`waves_higher.py sample STATE.rts --Nq=320`), two resolutions per point
    at_ring_end.py table RATES_DIR --stored=wave_lobes_rates.csv --out=at_ring_end_rates.csv
        the two finest resolutions of every (l, D); resolved when they agree to 5e-3
    at_ring_end.py collapse ring_end_rings.csv --dirs=. --walk=WALKS --rates=at_ring_end_rates.csv --form=C --smin=-0.1 --out=at_ring_end_collapse.csv --curve=at_ring_end_curve.csv
        the points with l >= 16 on one curve of s = L^(2/3) eps within 5 %; form A is L^(1/6) loss, form B takes the classical term off first.
        --mutate=exp3 (exponent 1/3) and --mutate=dend (D_end + 0.005) must fail
    at_ring_end.py onsets ring_end_rings.csv --dirs=. --walk=WALKS --rates=at_ring_end_rates.csv --zeros=wave_lobes_zeros.csv --out=at_ring_end_onsets.csv
        the largest growing l against eps; --mutate=dend must fail
    at_ring_end.py wave SAMPLE.npz --l=L --N=N [--ring=SAMPLE.npz] --out=at_ring_end_wave.csv
        appends one row per run: where the leading wave sits in x over the half echo, against the closed rays of the ring sample

WALKS is walk_fine.csv,walk_up.csv,walk_fill.csv of the walk tables.  Needs scipy.
"""
import csv
import math
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (": " + detail if detail else ""))
    if not ok:
        FAILS.append(name)


def finish():
    if FAILS:
        print("FAIL:", "; ".join(FAILS))
        sys.exit(1)
    print("all checks passed")


# ---------------------------------------------------------------------------------------------------------------- the cubic oscillator
def resonances(alpha, phi=0.3, N=160, w=1.0):
    """eigenvalues of h = P^2/2 + X^3/3 + alpha X scaled by exp(i phi) in a harmonic basis (outgoing side X -> -infinity)"""
    n = np.arange(N)
    a = np.diag(np.sqrt(n[1:]), 1)
    X = (a + a.T) / np.sqrt(2 * w)
    P = 1j * (a.T - a) * np.sqrt(w / 2)
    Xr, Pr = np.exp(1j * phi) * X, np.exp(-1j * phi) * P
    return np.linalg.eigvals(Pr @ Pr / 2 + Xr @ Xr @ Xr / 3 + alpha * Xr)


def lowest(alpha):
    """lowest resonance: of the eigenvalues that two angles and basis sizes share to 1e-6, the one of least real part (the rest are
    the rotated continuum of the truncated basis, which moves with the angle)"""
    N = 160 if abs(alpha) <= 1.5 else 240 if abs(alpha) <= 4 else 400
    e1 = resonances(alpha, phi=0.3, N=N, w=max(1.0, abs(alpha) ** 0.25))
    e2 = resonances(alpha, phi=0.38, N=N + 40, w=1.4 * max(1.0, abs(alpha) ** 0.25))
    e1 = e1[np.abs(e1) < 40 + 2 * abs(alpha) ** 1.5]
    ok = [z for z in e1 if np.abs(e2 - z).min() < 1e-6]
    return min(ok, key=lambda z: z.real)


_GRID = {}


def im0(alpha, zp=1.0):
    """|Im e_0(alpha)|: spline of ln |Im| through the resonances on a grid of step 0.1 over [-3, 6], zero below -3 (tunneling under 1e-9),
    above 6 the classical value plus the zero-point term (the same to 1e-4 at 3)"""
    if alpha > 6:
        return 2 / 3 * alpha ** 1.5 + zp * 0.5 * alpha ** 0.25
    if alpha < -3:
        return 0.0
    if not _GRID:
        from scipy.interpolate import CubicSpline
        g = np.round(np.arange(-3.0, 6.0001, 0.1), 6)
        _GRID["s"] = CubicSpline(g, np.log([max(abs(lowest(x).imag), 1e-14) for x in g]))
    v = float(np.exp(_GRID["s"](alpha)))
    return v if zp == 1.0 else v - 2 * 0.5 * max(alpha, 0) ** 0.25


# ---------------------------------------------------------------------------------------------------------------- stored ring quantities
def stored(files, dirs, walks, lo=3.39, deg=(2, 2, 2), mdeg=2):
    import ring_end_waves as rew
    rows = [r for r in rew.read_rings(files, dirs) if r[0] >= lo]
    D, Ss, Su, ts, tu, De = (np.array([r[i] for r in rows]) for i in range(6))
    Dd, Dl = [D[np.isfinite(De)]], [De[np.isfinite(De)]]
    for f in walks:
        w = list(csv.DictReader(open(f)))
        Dd.append(np.array([float(r["D"]) for r in w]))
        Dl.append(np.array([float(r["Delta"]) for r in w]))
    Dd, Dl = np.concatenate(Dd), np.concatenate(Dl)
    Dfit = rew.pfit(Dd - 3.45, Dl, 2)
    mer = rew.merger_from(D, Ss, Su, ts, tu, mdeg)
    Dend = float(np.nanmean([mer["tr_diff"], mer["tr_sum"]]))
    use = D < Dend - 1e-4
    mod = rew.Model(D[use], Ss[use], Su[use], ts[use], tu[use], Dend, deg=deg)
    return mod, (lambda x: np.polyval(Dfit, np.asarray(x) - 3.45)), Dend


# ---------------------------------------------------------------------------------------------------------------------- the forecast
def constants(mod, Delta_fn, Dend):
    """a, b of H, T_h and n at D_end from the stored ring pair: Q = 2 sqrt(a b), P = (2/3) a^(3/2) b^(-1/2)"""
    P0, Q0, E0 = float(np.polyval(mod.P, 0.0)), float(np.polyval(mod.Q, 0.0)), float(np.polyval(mod.E1, 0.0))
    ab = (Q0 / 2) ** 2
    a4 = (1.5 * P0) ** 2 * ab
    a = a4 ** 0.25
    b = ab / a
    return dict(P0=P0, Q0=Q0, E0=E0, a=a, b=b, Th=float(Delta_fn(Dend)) / 2, n=Dend - 2)


def L_of(l, D):
    return l + (D - 3) / 2


def loss_uniform(C, l, D, mut=None):
    """n/2 - Re lambda from the cubic oscillator; positive when the wave grows less than the half the dimension minus two"""
    L = L_of(l, D)
    eps = D - C["Dend"]
    alpha = C["a"] * C["b"] ** -0.6 * L ** 0.8 * eps
    return C["b"] ** 0.4 * L ** -0.2 * im0(alpha, -1.0 if mut == "flip" else 1.0) / C["Th"]


def loss_classical(C, l, D, m=0):
    """the equation of notes/RING_END.md 3 to leading order at eps > 0: (L P eps^(3/2) + (m + 1/2) sqrt(Q/2) eps^(1/4)) / T_h"""
    L, eps = L_of(l, D), D - C["Dend"]
    return (L * C["P0"] * eps ** 1.5 + (m + 0.5) * (C["Q0"] / 2) ** 0.5 * eps ** 0.25) / C["Th"]


def end_of(C, l, fn):
    """first D above D_end where n/2 - loss crosses zero, by bisection on a scan"""
    from scipy.optimize import brentq
    g = lambda D: C["n"] / 2 + (D - C["Dend"]) / 2 - fn(C, l, D)
    Ds = C["Dend"] + np.geomspace(1e-5, 0.15, 120)
    v = np.array([g(d) for d in Ds])
    k = np.flatnonzero(v[:-1] * v[1:] < 0)
    return brentq(g, Ds[k[0]], Ds[k[0] + 1], xtol=1e-9) if len(k) else float("nan")


def cmd_forecast():
    mod, Delta_fn, Dend = stored(ARGS[1:], KW["dirs"].split(","), KW["walk"].split(","))
    C = constants(mod, Delta_fn, Dend)
    C["Dend"] = Dend
    print(f"D_end {Dend:.5f}  P(0) {C['P0']:.4f}  Q(0) {C['Q0']:.4f}  E1(0) {C['E0']:.3f}  a {C['a']:.4f}  b {C['b']:.4f}  T_h {C['Th']:.5f}  n/2 {C['n'] / 2:.5f}")
    print(f"alpha = {C['a'] * C['b'] ** -0.6:.4f} L^(4/5) eps; loss prefactor b^(2/5)/T_h = {C['b'] ** 0.4 / C['Th']:.4f}; e_0(0) = {lowest(0.0):.6f}")
    print("\nloss n/2 - Re lambda (uniform = cubic oscillator; classical = leading equation of RING_END 3, eps > 0 only)")
    print("   l       D     eps    L^(2/3) eps  alpha    uniform   classical  Re lambda")
    rows = []
    for D in (3.45, 3.4575, Dend, 3.466, 3.47, 3.475, 3.49, 3.50):
        for l in (4, 8, 16, 32, 64, 128, 256):
            eps = D - Dend
            L = L_of(l, D)
            u = loss_uniform(C, l, D, MUT)
            cl = loss_classical(C, l, D) if eps > 0 else float("nan")
            alpha = C["a"] * C["b"] ** -0.6 * L ** 0.8 * eps
            rows.append((l, D, eps, L ** (2 / 3) * eps, alpha, u, cl, (D - 2) / 2 - u))
    for r in rows:
        print("%4d %8.5f %8.5f %9.4f %8.3f %9.5f %9.5f %9.5f" % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]))
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["l", "D", "eps", "L23_eps", "alpha", "loss_uniform", "loss_classical", "re_lambda_uniform"])
            w.writerows([[r[0]] + [f"{v:.7g}" for v in r[1:]] for r in rows])
    ls = (8, 16, 32, 64, 128)
    ends = {l: end_of(C, l, loss_uniform) for l in ls}
    endc = {l: end_of(C, l, loss_classical) for l in ls}
    print("\ngrowth ends D_zero: uniform, classical, stored table")
    z = {int(r["l"]): float(r["D_end"]) for r in csv.DictReader(open(KW["zeros"]))} if "zeros" in KW else {}
    for l in ls:
        print(f"  l {l:4d}  {ends[l]:.5f} ({ends[l] - Dend:.5f})  {endc[l]:.5f} ({endc[l] - Dend:.5f})  {z.get(l, float('nan')):.5f} ({z.get(l, float('nan')) - Dend:.5f})")
    lg = np.log([L_of(l, ends[l]) for l in ls])
    print("  local exponent d ln eps / d ln L, uniform:", np.round(np.diff(np.log([ends[l] - Dend for l in ls])) / np.diff(lg), 3))
    print(f"  leading constant of L eps^(3/2) at the end: n T_h / (2 P) = {C['n'] * C['Th'] / 2 / C['P0']:.4f}")
    print("\ncollapse forms at fixed s = L^(2/3) eps, l = 16 ... 256: largest / smallest, as a percent above 1")
    print("      s    L^(1/6) loss   (loss - classical) L^(1/6)   loss")
    for sv in (0.0, 0.05, 0.1, 0.2, 0.4, 0.8):
        v = {k: [] for k in "ABC"}
        for l in (16, 32, 64, 128, 256):
            L = L_of(l, Dend)
            D = Dend + sv * L ** (-2 / 3)
            u = loss_uniform(C, l, D, MUT)
            v["A"].append(L ** (1 / 6) * u)
            v["B"].append(L ** (1 / 6) * (u - C["P0"] * sv ** 1.5 / C["Th"]))
            v["C"].append(u)
        print(f"  {sv:5.2f}   " + "   ".join(f"{100 * (max(v[k]) / min(v[k]) - 1) if min(v[k]) > 0 else float('nan'):10.1f} %" for k in "ABC"))
    ref = lowest(2.0)
    other = resonances(2.0, 0.45, 520, 1.7)
    sc = np.abs(other - ref).min()
    check("resonance at alpha 2 independent of basis and angle", sc < 1e-6, f"{sc:.1e}")
    cl3 = 2 / 3 * 3.0 ** 1.5 + (-1.0 if MUT == "flip" else 1.0) * 0.5 * 3.0 ** 0.25
    check("resonance at alpha 3 equals classical plus zero point to 1e-3", abs(abs(lowest(3.0).imag) - cl3) < 1e-3, f"{abs(lowest(3.0).imag):.5f} vs {cl3:.5f}")
    check("loss at D_end of l = 128 is positive and below n/2", 0 < loss_uniform(C, 128, Dend, MUT) < C["n"] / 2, f"{loss_uniform(C, 128, Dend, MUT):.5f}")
    finish()


# ------------------------------------------------------------------------------------------------------------------------- the rates
SETUP = {4: (0.002, 200, 400), 8: (0.004, 400, 800), 16: (0.012, 800, 1600), 32: (0.025, 1600, 3200), 64: (0.04, 3200, 6400),
         128: (0.035, 6400, 9600), 256: (0.035, 12800, 19200)}
RATE_HEAD = ["l", "D", "sample", "N", "x_in", "Nt", "re", "im_folded", "residual", "blocks", "seconds"]


def sampled(path):
    sys.argv, keep = [sys.argv[0]], sys.argv
    import waves_higher as WH
    sys.argv = keep
    return WH.Sampled(path)


def rate_of(path, l, N, x_in, mass=1.0):
    """leading eigenvalue of wave_lobes.py's half-echo map on the sample at its own D"""
    import time
    import wave_lobes as WL
    bg = sampled(path)
    t0 = time.time()
    g = WL.Grid(bg, l, bg.n, x_in, N, mass=mass)
    rows, blocks = WL.leading(g)
    return dict(l=l, D="%.8g" % bg.D, sample=os.path.basename(path), N=N, x_in="%g" % x_in, Nt=g.nt, re="%.6f" % rows[0][0],
                im_folded="%.6f" % rows[0][1], residual="%.1e" % rows[0][2], blocks=blocks, seconds="%.0f" % (time.time() - t0))


def cmd_rate():
    """at_ring_end.py rate SAMPLE.npz --l=L [--N=N] [--x_in=X] [--mass=1] [--out=CSV]: one rate, appended to CSV"""
    l = int(KW["l"])
    x_in, N1, N2 = SETUP[l]
    N = int(KW.get("N", N1))
    row = rate_of(ARGS[1], l, N, float(KW.get("x_in", x_in)), float(KW.get("mass", 1.0)))
    print(" ".join("%s=%s" % kv for kv in row.items()), flush=True)
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as fh:
            w = csv.DictWriter(fh, RATE_HEAD, lineterminator="\n")
            if new:
                w.writeheader()
            w.writerow(row)


TABLE_HEAD = ["l", "D", "source", "N_coarse", "N_fine", "re_coarse", "re_fine", "difference", "resolved", "im_folded", "residual"]
BAR_RES = 5e-3
STORED_D = (3.475, 3.49, 3.5)


def cmd_table():
    """at_ring_end.py table RATES_DIR --stored=wave_lobes_rates.csv --out=at_ring_end_rates.csv: one row per (l, D) with its two finest resolutions"""
    got = {}
    for name in sorted(os.listdir(ARGS[1])):
        for r in csv.DictReader(open(os.path.join(ARGS[1], name))):
            got.setdefault((int(r["l"]), round(float(r["D"]), 8), "new"), {})[int(r["N"])] = r
    for r in csv.DictReader(open(KW["stored"])):
        D = round(float(r["D"]), 8)
        if any(abs(D - d) < 1e-9 for d in STORED_D):
            got.setdefault((int(r["l"]), D, "stored"), {})[int(r["N"])] = r
    rows = []
    for (l, D, src), by in sorted(got.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
        if len(by) < 2:
            continue
        n1, n2 = sorted(by)[-2:]
        a, b = by[n1], by[n2]
        d = abs(float(a["re"]) - float(b["re"]))
        rows.append([l, "%.8g" % D, src, n1, n2, a["re"], b["re"], "%.1e" % d, "yes" if d <= BAR_RES else "no", b["im_folded"], b["residual"]])
        print("l %3d D %.8g %-6s N %5d %5d  re %+.6f %+.6f  diff %.1e %s" % (l, D, src, n1, n2, float(a["re"]), float(b["re"]), d, "" if d <= BAR_RES else "UNRESOLVED"))
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(TABLE_HEAD)
            w.writerows(rows)


def curve_spread(pts, form, exponent, Dend, lmin):
    """For each point: |value / m - 1| with m the median, over the other l, of that l's PCHIP curve in s = L^(2/3) eps at the point's s; only
    points inside the s range of at least two other l are tested"""
    from scipy.interpolate import PchipInterpolator
    use = [p for p in pts if p["l"] >= lmin]
    by = {}
    for p in use:
        by.setdefault(p["l"], []).append(p)
    curves = {}
    for l, ps in by.items():
        ps = sorted(ps, key=lambda p: p["s"])
        if len(ps) >= 3:
            curves[l] = (PchipInterpolator([p["s"] for p in ps], [p["v"] for p in ps]), ps[0]["s"], ps[-1]["s"])
    out = []
    for p in use:
        ref = [float(c(p["s"])) for l, (c, lo, hi) in curves.items() if l != p["l"] and lo <= p["s"] <= hi]
        if len(ref) >= 2:
            m = float(np.median(ref))
            out.append((p, m, abs(p["v"] / m - 1)))
    return out


def point_set(C, rows, exponent, Dend, form):
    pts = []
    for r in rows:
        if r["resolved"] != "yes":
            continue
        l, D = int(r["l"]), float(r["D"])
        L, eps = L_of(l, D), D - Dend
        loss = (D - 2) / 2 - float(r["re_fine"])
        s = L ** (0.8 if form == "C" else 2 / 3) * eps
        v = L ** exponent * loss
        if form == "B":
            v = L ** exponent * (loss - (C["P0"] * s ** 1.5 / C["Th"] if s > 0 else 0.0))
        pts.append(dict(l=l, D=D, s=s, loss=loss, v=v, src=r["source"]))
    return pts


def cmd_collapse():
    """at_ring_end.py collapse RINGS.csv --dirs=. --walk=CSV,.. --rates=at_ring_end_rates.csv [--form=A|B|C] [--lmin=16] [--smin=S] [--out=at_ring_end_collapse.csv]
    [--mutate=exp3|dend]: the points with l >= lmin on one curve of s = L^(2/3) eps?  A is L^(1/6) loss, B is L^(1/6) (loss - the classical term), C is L^(1/5) loss against L^(4/5) eps (the exponents of the oscillator).  --smin tests only points with s >= S."""
    mod, Delta_fn, Dend = stored(ARGS[1:], KW["dirs"].split(","), KW["walk"].split(","))
    C = constants(mod, Delta_fn, Dend)
    C["Dend"] = Dend
    rows = list(csv.DictReader(open(KW["rates"])))
    form, lmin = KW.get("form", "A"), int(KW.get("lmin", 16))
    exponent = 1 / 3 if MUT == "exp3" else (1 / 5 if form == "C" else 1 / 6)
    if MUT == "dend":
        Dend = Dend + 0.005
    pts = point_set(C, rows, exponent, Dend, form)
    res = [q for q in curve_spread(pts, form, exponent, Dend, lmin) if q[0]["s"] >= float(KW.get("smin", -1e9))]
    print("form %s, exponent %.4f, D_end %.5f: %d points with l >= %d, %d tested" % (form, exponent, Dend, sum(p["l"] >= lmin for p in pts), lmin, len(res)))
    print("   l        D        s       loss   value   curve    deviation   forecast loss")
    worst = 0.0
    for p, m, dev in sorted(res, key=lambda t: (t[0]["l"], t[0]["D"])):
        fc = loss_uniform(C, p["l"], p["D"])
        worst = max(worst, dev)
        print("%4d %9.5f %8.4f %9.5f %7.4f %7.4f %8.1f %%   %9.5f (%+.1f %%)" % (p["l"], p["D"], p["s"], p["loss"], p["v"], m, 100 * dev, fc, 100 * (p["loss"] / fc - 1)))
    if "out" in KW:
        dev = {(id(p)): d for p, m, d in res}
        cur = {(id(p)): m for p, m, d in res}
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["l", "D", "source", "L", "eps", "s", "loss", "leading", "value", "curve", "deviation", "loss_forecast", "form", "exponent"])
            for p in sorted(pts, key=lambda p: (p["l"], p["D"])):
                w.writerow([p["l"], "%.8g" % p["D"], p["src"], "%.6g" % L_of(p["l"], p["D"]), "%.6g" % (p["D"] - Dend), "%.6g" % p["s"], "%.6g" % p["loss"], "%.6g" % (C["P0"] * p["s"] ** 1.5 / C["Th"] if p["s"] > 0 else 0.0), "%.6g" % p["v"], "%.6g" % cur[id(p)] if id(p) in cur else "",
                            "%.4f" % dev[id(p)] if id(p) in dev else "", "%.6g" % loss_uniform(C, p["l"], p["D"]), form, "%.4f" % exponent])
    if "curve" in KW:
        with open(KW["curve"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["l", "s", "D", "L", "eps", "loss_uniform", "leading"])
            for l in (16, 64, 256):
                for sv in np.linspace(-0.6, 1.2, 73):
                    L = L_of(l, Dend)
                    D = Dend + sv * L ** (-2 / 3)
                    w.writerow([l, "%.4f" % sv, "%.8f" % D, "%.6g" % L, "%.6g" % (D - Dend), "%.6g" % loss_uniform(C, l, D), "%.6g" % (C["P0"] * sv ** 1.5 / C["Th"] if sv > 0 else 0.0)])
    check("all tested points within 5 %% of one curve (worst %.1f %%)" % (100 * worst), bool(res) and worst <= 0.05, "form %s %s" % (form, MUT or ""))
    finish()


def leading_vector(g, block=4, most=60, tol=1e-8):
    """wave_lobes.leading, returning the eigenvector of the leading eigenvalue (at the start of the half echo) with it: (re, vector (3, N), residual)"""
    Q = np.linalg.qr(g.start(block))[0]
    basis, H, last = Q, np.zeros((0, 0)), None
    for m in range(1, most + 1):
        Z = g.half_echo(basis[:, -block:])
        C = np.zeros((basis.shape[1], block))
        for _ in range(2):
            co = basis.T @ Z
            Z = Z - basis @ co
            C += co
        Q, R = np.linalg.qr(Z)
        size = m * block
        grown = np.zeros((size, size))
        grown[:H.shape[0], :H.shape[1]] = H
        grown[:, -block:] = C
        if m > 1:
            grown[-block:, -2 * block:-block] = last
        H, last = grown, R
        mu, V = np.linalg.eig(H)
        i = next(i for i in np.argsort(-np.abs(mu)) if mu[i].imag >= -1e-9 * abs(mu[i]) and mu[i] != 0)
        res = np.linalg.norm(R @ V[-block:, i]) / np.linalg.norm(V[:, i]) / abs(mu[i])
        if m >= 6 and res <= tol:
            vec = basis @ V[:, i]
            return float((np.log(mu[i]) / g.T).real), vec.reshape(3, g.N), float(res)
        basis = np.hstack([basis, Q])
    raise RuntimeError("no convergence")


def ring_track(path, phases):
    """the closed rays of the sample at its own D (light_rays.py's search, one half echo): {kind: x at the phases of the half echo}; empty above the end"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import light_rays as LR
    sys.argv = argv
    b = LR.State(path)
    z, Phi, ang, nr, _ = LR.closed_rays(b, np.geomspace(0.004, 0.9, 26), np.linspace(-0.96, 0.96, 21), 200, (b.XLO, 1.0))
    out = {}
    for j in np.flatnonzero(nr < 1e-9):
        tr = Phi[0, 0, j] + Phi[1, 1, j]
        _, _, _, _, (ts, rec), _ = LR.rk4(b, 0.0, b.Delta / 2, z[:, j:j + 1], 200, (b.XLO, 1.0), record=200)
        x = rec[:, 0, 0]
        out["stable" if abs(tr) < 2 else "unstable"] = np.interp(np.asarray(phases) * 200.0, np.arange(len(x)), x)
    return out


PHASES = (0.0, 0.25, 0.5, 0.75)


def cmd_wave():
    """at_ring_end.py wave SAMPLE.npz --l=L --N=N [--x_in=X] [--ring=SAMPLE.npz] [--out=at_ring_end_wave.csv]: where the leading wave sits in x.
    Its density per ln x is x (|r|^2 + |s|^2) (r, s = Pi +- W_x) of the eigenvector followed over the half echo: the peak at a quarter of the echo steps,
    and at the start the width of ln x and the interval where it exceeds 10 % of the peak.  The rings are the closed rays of --ring (default: the sample itself)
    at the same phases"""
    import wave_lobes as WL
    l, N, X = int(KW["l"]), int(KW["N"]), float(KW.get("x_in", SETUP[int(KW["l"])][0]))
    bg = sampled(ARGS[1])
    g = WL.Grid(bg, l, bg.n, X, N)
    re, vec, res = leading_vector(g)
    x, lx = g.x, np.log(g.x)
    dens = lambda Y: x * (np.abs(Y[1]) ** 2 + np.abs(Y[2]) ** 2)
    rho = dens(vec)
    w = rho * np.gradient(lx)
    w /= w.sum()
    mean = float((w * lx).sum())
    sig = float(np.sqrt((w * (lx - mean) ** 2).sum()))
    k = int(np.argmax(rho))
    above = np.flatnonzero(rho >= 0.1 * rho[k])
    Y = (vec / np.abs(vec).max())[:, None, :] * (1 + 0j)
    P = np.empty((1, g.N + 6), dtype=complex)
    dt = g.T / g.nt
    marks = {int(round(p * g.nt)): p for p in PHASES}
    peaks = {}
    for step in range(max(marks) + 1):
        if step in marks:
            peaks[marks[step]] = float(x[np.argmax(dens(Y[:, 0]))])
        t = step * dt
        k1 = g.rhs(t, Y, P)
        k2 = g.rhs(t + dt / 2, Y + dt / 2 * k1, P)
        k3 = g.rhs(t + dt / 2, Y + dt / 2 * k2, P)
        k4 = g.rhs(t + dt, Y + dt * k3, P)
        Y = Y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    ring_path = KW.get("ring", ARGS[1])
    rings = ring_track(ring_path, PHASES)
    head = ["l", "D", "N", "re", "sigma_lnx", "x_lo", "x_hi"] + ["wave_%g" % p for p in PHASES] + ["ring_sample"] + ["%s_%g" % (kind, p) for kind in ("stable", "unstable") for p in PHASES]
    row = [l, "%.8g" % bg.D, N, "%.6f" % re, "%.4f" % sig, "%.5f" % x[above[0]], "%.5f" % x[above[-1]]] + ["%.5f" % peaks[p] for p in PHASES] + [os.path.basename(ring_path)[:-4]]
    row += ["%.5f" % rings[kind][i] if kind in rings else "" for kind in ("stable", "unstable") for i in range(len(PHASES))]
    print(" ".join("%s=%s" % kv for kv in zip(head, row)), "residual %.1e" % res, flush=True)
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as fh:
            w_ = csv.writer(fh, lineterminator="\n")
            if new:
                w_.writerow(head)
            w_.writerow(row)


def cmd_onsets():
    """at_ring_end.py onsets RINGS.csv --dirs=. --walk=CSV,.. --rates=at_ring_end_rates.csv --zeros=wave_lobes_zeros.csv [--out=at_ring_end_onsets.csv] [--mutate=dend]:
    the largest growing l against eps = D - D_end.  Rows `onset`: the stored end of growth of each l (zeros), L eps^(3/2) against n T_h / (2 P) and the forecast ends.
    Rows `crossing`: where the measured Re lambda of the resolved rates falls through 0 (linear in ln l between the neighbors), against the forecast root in l.
    Rows `curve`: the forecast l_max(eps) from the cubic oscillator and from the classical term alone"""
    from scipy.optimize import brentq
    mod, Delta_fn, Dend = stored(ARGS[1:], KW["dirs"].split(","), KW["walk"].split(","))
    C = constants(mod, Delta_fn, Dend)
    C["Dend"] = Dend
    p = 1.5
    Dend0 = Dend
    if MUT == "dend":
        C["Dend"] = Dend + 0.005
    lead = C["n"] * C["Th"] / (2 * C["P0"])
    head = ["kind", "l", "D", "eps", "l_star", "L_eps_p", "forecast_l_star", "classical_l_star", "forecast_D", "classical_D"]
    out = []
    g = lambda fn, D: (lambda x: (D - 2) / 2 - fn(C, math.exp(x), D))
    root = lambda fn, D: math.exp(brentq(g(fn, D), math.log(1.0), math.log(1e6), xtol=1e-9)) if g(fn, D)(0.0) * g(fn, D)(math.log(1e6)) < 0 else float("nan")
    for r in csv.DictReader(open(KW["zeros"])):
        l, D = int(r["l"]), float(r["D_end"])
        eps = D - Dend0
        out.append(["onset", l, "%.5f" % D, "%.6f" % eps, "%d" % l, "%.4f" % (L_of(l, D) * eps ** p), "", "", "%.5f" % end_of(C, l, loss_uniform), "%.5f" % end_of(C, l, loss_classical)])
    rows = [r for r in csv.DictReader(open(KW["rates"])) if r["resolved"] == "yes"]
    for D in sorted({float(r["D"]) for r in rows}):
        pts = sorted((int(r["l"]), float(r["re_fine"])) for r in rows if float(r["D"]) == D)
        eps = D - Dend0
        pos = [q for q in pts if q[1] > 0]
        neg = [q for q in pts if q[1] <= 0 and q[0] > (pos[-1][0] if pos else 0)]
        if not pos or not neg:
            continue
        (l1, r1), (l2, r2) = pos[-1], neg[0]
        lstar = math.exp(math.log(l1) + (math.log(l2) - math.log(l1)) * r1 / (r1 - r2))
        lf, lc = root(loss_uniform, D), root(loss_classical, D)
        out.append(["crossing", "%d-%d" % (l1, l2), "%.5f" % D, "%.6f" % eps, "%.1f" % lstar, "%.4f" % ((lstar + (D - 3) / 2) * eps ** p), "%.1f" % lf, "%.1f" % lc, "", ""])
    for eps in np.geomspace(0.002, 0.05, 25):
        D = Dend0 + eps
        lf, lc = root(loss_uniform, D), root(loss_classical, D)
        out.append(["curve", "", "%.5f" % D, "%.6f" % eps, "", "", "%.1f" % lf, "%.1f" % lc, "", ""])
    print("leading constant n T_h / (2 P) = %.4f" % lead)
    for row in out:
        if row[0] != "curve":
            print(" ".join(str(v) for v in row))
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(out)
    on = [r for r in out if r[0] == "onset"]
    err = {int(r[1]): float(r[8]) - float(r[2]) for r in on}
    epsl = {int(r[1]): float(r[3]) for r in on}
    rel = {l: err[l] / epsl[l] for l in err}
    check("forecast end of growth within 10 % of eps at every stored onset with l >= 16", all(abs(rel[l]) < 0.1 for l in rel if l >= 16),
          "relative error of eps " + " ".join("%d:%+.1f%%" % (l, 100 * rel[l]) for l in sorted(rel)))
    ls = np.log([int(r[1]) for r in on])
    slope = lambda col: float(np.polyfit(ls, np.log([float(r[col]) - Dend0 for r in on]), 1)[0])
    sm, sf = slope(2), slope(8)
    check("local exponent d ln eps / d ln l of the forecast ends within 0.03 of the stored ones", abs(sm - sf) < 0.03, "stored %.3f, forecast %.3f; -2/3 would hold L eps^(3/2) constant" % (sm, sf))
    finish()


cmds = {"onsets": cmd_onsets, "forecast": cmd_forecast, "rate": cmd_rate, "table": cmd_table, "collapse": cmd_collapse, "wave": cmd_wave}

if __name__ == "__main__":
    if not ARGS or ARGS[0] not in cmds:
        print(__doc__)
        sys.exit(2)
    cmds[ARGS[0]]()
