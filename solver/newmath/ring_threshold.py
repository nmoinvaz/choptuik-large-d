#!/usr/bin/env python3
"""ring_threshold.py: does a black hole start to form when the first light ring appears? (#1335; notes/RING_THRESHOLD.md)

Run from the repository root.  Float64 only; no 80-bit longdouble.  Needs numpy, scipy, sympy.

    ring_threshold.py hod [--mutate=n]
        ring_threshold_hod.csv: the estimate of Hod (arXiv:2409.07517) for a spacetime of D dimensions, derived with sympy from the field relation
        r alpha'/alpha = r a'/a + (D - 3)(a^2 - 1), the ring condition r alpha'/alpha = 1 and its marginal case alpha'' = 0.  It must give 6/25 at D = 4.
    ring_threshold.py static [--mutate=exp|noring]
        controls of the held-still ring search: Schwarzschild in D dimensions against its exact photon sphere, a metric without a ring, and a metric
        with one at a known place
    ring_threshold.py held --bg=DIR[,DIR..] [--out=ring_threshold_held.csv] [--echo=ring_threshold_echo.csv]
        for every sample NAME_nqNN.npz of DIR (light_rays.py sample): at 384 moments of the half echo and three shifts s, whether a held-still ring exists, the
        largest of the ring indicator over the echo, and the largest compactness (1 - 1/a^2)/2, with Hod's value for that D beside it
    ring_threshold.py cross [--table=ring_threshold_held.csv] [--out=ring_threshold_cross.csv] [--mutate=level]
        the D at which the largest indicator of solution 1 falls through 1, from the two states that bracket it (linear) and the three nearest (quadratic); an
        interpolation, not a bracket of the D of a disappearing ring
    ring_threshold.py pstar|pring --family=gauss|shell|hollow --n=N --N=NODES --lo=P --hi=P [--tol=1e-10] --log=FILE.jsonl --bin=null_collapse --work=DIR
        bisection of the threshold p* (black hole against dispersal) or of the strength p_ring at which the largest M of the run first reaches 1;
        --extra="--cfl 0.25" passes flags to every run
    ring_threshold.py conv --cases=LABEL|N|EXTRA|LOG,.. [--out=ring_threshold_pstar_conv.csv] [--mutate=shift]
        the bracket of p* of one case from each log (run at other N or with other flags); the gap between each bracket and the first one must stay
        under the bar written before the runs (3e-6 for N 80, 1e-7 for the others), relative to p*
    ring_threshold.py scan --family=.. --n=.. --N=.. --ps=P,P,.. --log=.. --bin=.. --work=..    one run per p, to bracket the two
    ring_threshold.py angles --family=.. --n=.. --N=.. --pstar=P [--ks=1,..,9] [--nr=12 --npsi=120] --bin=.. --work=.. --log=.. [--out=ring_threshold_angles.csv]
        runs at p = p* (1 - 10^-k) with rays and writes the largest angle any ray turned before it left, in units of pi
    ring_threshold.py rays --schw=BIN [--cstep=..] [--mutate=n]    swept angle of the ray integrator against the exact integral in Schwarzschild
    ring_threshold.py pctl --nn=NULLCONE_WORKTREE --bin=.. --work=.. [--mutate=N]    the bracket of the null-cone note for solution 1 bump a at N 640
The collapse commands need a null_collapse build with --nr --npsi --stopm and the ray output; the solver is float64 Rust.

Held still.  The metric of a stored echo is ds^2 = e^(-2 tau) [-alpha^2 dtau^2 + a^2 (dx - x dtau)^2 + x^2 dOmega], x = r / (-t), tau = -ln(-t).  Freezing a, alpha
at one tau needs a choice of the time vector: the frozen metric -alpha^2 dtau^2 + a^2 (dx - s x dtau)^2 + x^2 dOmega has s = 0 for the static form of Hod and
Ianniccari et al. (slices of constant t, time vector orthogonal to them) and s = 1 for the form of light_trap.py (the self-similar frame, time vector tau).  Both have
the slices of constant tau; they differ in how the next slice is laid on them.  A ring is a circular null geodesic at a fixed x, a zero of
    Rf = -s pi - alpha_x S - alpha S_x,   S = sqrt(pi^2 / a^2 + 1/x^2),   pi fixed by x' = s x + alpha pi / (a^2 S) = 0   (it needs |s x a / alpha| < 1).
At s = 0 that is 1 - x alpha_x / alpha = 0.  The indicator is M_s = 1 - Rf x^2 / alpha, a ring exists where M_s = 1, and since M_s is 0 at the center a ring exists at that
moment exactly when the largest M_s over x reaches 1.

--mutate=n takes the exponent n = D - 2 of the compactness relation one too low in `hod` (it must exit 1), --mutate=exp the exponent D - 3 of Schwarzschild
one too high, and --mutate=noring puts a ring into the metric that must have none.
"""
import csv
import json
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
ARGV, sys.argv = sys.argv, sys.argv[:1]                    # light_rays.py reads sys.argv when imported
import light_rays as lr  # noqa: E402

sys.argv = ARGV
HOD_CSV = os.path.join(HERE, "ring_threshold_hod.csv")
HELD_CSV = os.path.join(HERE, "ring_threshold_held.csv")
ECHO_CSV = os.path.join(HERE, "ring_threshold_echo.csv")
SHIFTS = (0.0, 0.5, 1.0)
NMOM = (192, 384)                                          # moments in a half echo, the first for the check of the second
NX = (1500, 3000)                                          # x points, geometric from XLO to XHI
XLO, XHI = 0.012, 0.95
FAILS = []


def check(name, ok, detail=""):
    print(("pass " if ok else "FAIL ") + name + (": " + detail if detail else ""))
    if not ok:
        FAILS.append(name)


def finish():
    print("all checks passed" if not FAILS else "CHECK FAILED: " + ", ".join(FAILS))
    sys.exit(1 if FAILS else 0)


# ---------------------------------------------------------------------------------------------- Hod's estimate in D dimensions
def hod_symbolic(mutate=None):
    """C_max(n) with n = D - 2 and the intermediate values, by sympy.  C = (1 - a^-2)/2 (m/r at D = 4); the field relation r alpha'/alpha = r a'/a + (D - 3)(a^2 - 1)
    with the ring condition r alpha'/alpha = 1 and the marginal condition (the r-derivative of that relation's right side is zero) fixes C_c, r C'_c and r^2 C''_c
    through C(0) = 0 on the second-order Taylor polynomial about r_c; C_max is its maximum."""
    import sympy as sp
    r, n = sp.symbols("r n", positive=True)
    C = sp.Function("C")
    a = (1 - 2 * C(r)) ** sp.Rational(-1, 2)
    nn = n - 1 if mutate == "n" else n
    g = r * sp.diff(a, r) / a + (nn - 1) * (a ** 2 - 1)           # r alpha'/alpha
    c0, c1, c2 = sp.symbols("c0 c1 c2")                           # C_c, r C'_c, r^2 C''_c
    sub = {sp.Derivative(C(r), (r, 2)): c2 / r ** 2}
    sub1 = {sp.Derivative(C(r), r): c1 / r}

    def at(e):
        e = e.subs(sub).subs(sub1)
        return sp.simplify(e.subs(C(r), c0))

    ring = sp.simplify(at(g) - 1)
    marg = sp.simplify(at(sp.diff(g, r)))
    taylor = c0 - c1 + c2 / 2                                     # C(0) = 0 with r = r_c, C = c0 + c1 (r/rc - 1) + c2 (r/rc - 1)^2 / 2
    sol = sp.solve([ring, marg, taylor], [c0, c1, c2], dict=True)
    assert len(sol) == 1
    s = {k: sp.simplify(v) for k, v in sol[0].items()}
    cmax = sp.simplify(s[c0] - s[c1] ** 2 / (2 * s[c2]))
    return n, s[c0], s[c1], s[c2], cmax, sp.simplify(-s[c1] / s[c2])


def hod_value(D):
    return 2 * (D - 1) / (2 * D - 3) ** 2


def cmd_hod():
    n, c0, c1, c2, cmax, shift = hod_symbolic(MUT)
    import sympy as sp
    print("C_c =", c0, "  r C'_c =", c1, "  r^2 C''_c =", c2, "  C_max =", cmax, "  (r_p - r_c)/r_c =", shift)
    at4 = sp.nsimplify(cmax.subs(n, 2))
    check("D = 4 gives 6/25", at4 == sp.Rational(6, 25), str(at4))
    closed = 2 * (n + 1) / (2 * n + 1) ** 2
    check("C_max = 2 (n + 1) / (2 n + 1)^2 for all n", sp.simplify(cmax - closed) == 0, str(sp.simplify(cmax - closed)))
    check("r C'_c at D = 4 is 1 - 4 C_c (the ring condition 4 C + r C' = 1)", sp.simplify((c1 - (1 - 4 * c0)).subs(n, 2)) == 0)
    check("r^2 C''_c at D = 4 is 20 C_c - 5 (Hod's eq. 16)", sp.simplify((c2 - (20 * c0 - 5)).subs(n, 2)) == 0)
    rows = []
    for D in (3.0, 3.4, 3.5, 3.8, 4.0, 4.25, 5.0, 6.0, 8.0, 10.0, 20.0, 40.0, 67.7422):
        v = float(cmax.subs(n, D - 2))
        check("closed form at D = %g" % D, abs(v - hod_value(D)) < 1e-14, "%.12g" % v)
        rows.append((D, v, float(c0.subs(n, D - 2)), float(c1.subs(n, D - 2)), float(c2.subs(n, D - 2)), float(shift.subs(n, D - 2))))
    if not FAILS:
        with open(HOD_CSV, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["D", "C_max", "C_c", "rC1_c", "r2C2_c", "rp_over_rc_minus_1"])
            for r_ in rows:
                w.writerow(["%.6f" % r_[0]] + ["%.12g" % v for v in r_[1:]])
    finish()


# ---------------------------------------------------------------------------------------------- the held-still ring
def indicator(bg, tau, x, s):
    """(M_s, valid): the ring indicator at x (array) and whether |s x a / alpha| < 1; a ring is a zero of M_s - 1"""
    a, ax, _, al, alx, _ = bg.eval(tau, x)
    q = -s * x * a / al
    ok = np.abs(q) < 1
    q = np.where(ok, q, 0.0)
    S = 1 / (x * np.sqrt(1 - q * q))
    pi = q * a * S
    N = -(pi ** 2 * ax / a ** 3 + 1 / x ** 3)
    Rf = -s * pi - alx * S - al * N / S
    return 1 - Rf * x ** 2 / al, ok


def count_rings(bg, tau, s, x):
    """the number of sign changes of M_s - 1 between grid points of the valid stretch"""
    m, ok = indicator(bg, tau, x, s)
    f = m - 1
    return int(np.sum(ok[:-1] & ok[1:] & ((f[:-1] < 0) != (f[1:] < 0))))


def rings(bg, tau, s, x):
    """the x of every zero of M_s - 1 inside the valid stretch, by bisection between the grid points"""
    m, ok = indicator(bg, tau, x, s)
    f = m - 1
    idx = np.flatnonzero(ok[:-1] & ok[1:] & ((f[:-1] < 0) != (f[1:] < 0)))
    out = []
    for i in idx:
        lo, hi, flo = x[i], x[i + 1], f[i] < 0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if (indicator(bg, tau, np.array([mid]), s)[0][0] < 1) == flo:
                lo = mid
            else:
                hi = mid
        out.append(0.5 * (lo + hi))
    return out


class Metric(lr.Bg):
    """a function pair (a, alpha) given with their x-derivatives, constant in tau, static (sh = 0)"""
    sh = 0

    def __init__(self, f):
        self.f = f

    def eval(self, tau, x):
        return self.f(x)


def schwarzschild_d(D, mu=1.0, exp=None):
    """f = 1 - (mu / x)^(D - 3); a = f^(-1/2), alpha = f^(1/2) with exact derivatives"""
    p = (D - 3) if exp is None else exp

    def fn(x):
        f = 1 - (mu / x) ** p
        f1 = p * mu ** p / x ** (p + 1)
        f2 = -p * (p + 1) * mu ** p / x ** (p + 2)
        al = np.sqrt(f)
        alx = f1 / (2 * al)
        alxx = f2 / (2 * al) - f1 ** 2 / (4 * al ** 3)
        a = 1 / al
        ax = -alx / al ** 2
        axx = -alxx / al ** 2 + 2 * alx ** 2 / al ** 3
        return a, ax, axx, al, alx, alxx
    return Metric(fn)


def cmd_static():
    xs = np.geomspace(1.0001, 20.0, 40000)
    for D in (4, 5, 6, 10, 26):
        bg = schwarzschild_d(D)
        found = rings(bg, 0.0, 0.0, xs)
        expect = ((D - 1) / 2) ** (1 / (D - 3))
        wrong = ((D - 1) / 2) ** (1 / (D - 3 + (1 if MUT == "exp" else 0)))
        ok = len(found) == 1 and abs(found[0] - wrong) < 1e-9 * wrong
        check("Schwarzschild D = %d: one ring at r_ph = ((D - 1) mu / 2)^(1/(D - 3))" % D, ok,
              "found %s, formula %.12g" % (["%.12g" % v for v in found], wrong))
        check("Schwarzschild D = %d: indicator is 1 at the formula, to 1e-10" % D,
              abs(indicator(bg, 0.0, np.array([expect]), 0.0)[0][0] - 1) < 1e-10 if MUT != "exp" else False)
    k = 3 if MUT == "noring" else 1
    star = Metric(lambda x: (np.ones_like(x), 0 * x, 0 * x, 1 + x ** k, k * x ** (k - 1) + 0 * x, k * (k - 1) * x ** (k - 2) + 0 * x))
    xg = np.geomspace(0.01, 50, 20000)
    check("alpha = 1 + x has no ring (x alpha_x / alpha < 1)", len(rings(star, 0.0, 0.0, xg)) == 0)
    ring = Metric(lambda x: (np.ones_like(x), 0 * x, 0 * x, 1 + x ** 3, 3 * x ** 2, 6 * x))
    found = rings(ring, 0.0, 0.0, xg)
    check("alpha = 1 + x^3 has its ring at 2^(-1/3)", len(found) == 1 and abs(found[0] - 2 ** (-1 / 3)) < 1e-10, str(found))
    sh1 = Metric(lambda x: (np.ones_like(x), 0 * x, 0 * x, 1 + x ** 3, 3 * x ** 2, 6 * x))
    sh1.sh = 1
    xv = np.geomspace(0.01, 0.95, 20000)
    v_ext = []
    al = lambda x: 1 + x ** 3
    V = lambda x: (al(x) / x) ** 2 - 1
    d = np.gradient(V(xv), xv)
    v_ext = xv[np.flatnonzero((d[:-1] < 0) != (d[1:] < 0))]
    r1 = rings(sh1, 0.0, 1.0, xv)
    check("shift s = 1 puts the rings at the extrema of V = alpha^2/x^2 - a^2",
          len(r1) == len(v_ext) and all(abs(p - q) < 1e-3 for p, q in zip(r1, v_ext)), "%s against %s" % (r1, list(v_ext)))
    finish()


# ---------------------------------------------------------------------------------------------- the stored backgrounds
def name_D(path):
    return float(np.load(path)["n"]) + 2


def compactness(bg, tau, x):
    return (1 - 1 / bg.eval(tau, x)[0] ** 2) / 2


def scan_bg(path, nmom, nx):
    """per moment: for each s the largest indicator, its x and the rings; and the largest compactness, its x"""
    bg = lr.State(path)
    T = np.pi / bg.om
    x = np.geomspace(XLO, XHI, nx)
    rec = []
    for k in range(nmom):
        tau = T * k / nmom
        row = {"t": k / nmom}
        for s in SHIFTS:
            m, ok = indicator(bg, tau, x, s)
            m = np.where(ok, m, -np.inf)
            i = int(np.argmax(m))
            row[s] = (float(m[i]), float(x[i]), count_rings(bg, tau, s, x))
        c = compactness(bg, tau, x)
        j = int(np.argmax(c))
        row["C"] = (float(c[j]), float(x[j]))
        rec.append(row)
    return bg, rec


def summarize(path, nmom, nx):
    bg, rec = scan_bg(path, nmom, nx)
    D = float(bg.n) + 2
    out = {"D": D, "file": os.path.basename(path)}
    for s in SHIFTS:
        m = np.array([r[s][0] for r in rec])
        i = int(np.argmax(m))
        out[s] = dict(share=float(np.mean([r[s][2] > 0 for r in rec])), mmax=float(m[i]), t=rec[i]["t"], x=rec[i][s][1], c_at=rec[i]["C"][0])
    cm = np.array([r["C"][0] for r in rec])
    out["Cmax"] = float(cm.max())
    out["Cmin"] = float(cm.min())
    out["C_t"] = rec[int(np.argmax(cm))]["t"]
    out["C_x"] = rec[int(np.argmax(cm))]["C"][1]
    out["rec"] = rec
    return out


def field_relation_miss(path):
    """relative miss of x alpha_x / alpha against x a_x / a + (D - 3)(a^2 - 1) over the moments and x of the scan"""
    bg = lr.State(path)
    T = np.pi / bg.om
    x = np.geomspace(XLO, XHI, 400)
    worst = 0.0
    for k in range(24):
        a, ax, _, al, alx, _ = bg.eval(T * k / 24, x)
        lhs = x * alx / al
        rhs = x * ax / a + (bg.n - 1) * (a ** 2 - 1)
        worst = max(worst, float(np.max(np.abs(lhs - rhs) / (np.abs(rhs) + 1e-3))))
    return worst


def cmd_held():
    files = sorted([f for d in KW["bg"].split(",") for f in glob.glob(os.path.join(d, "*.npz"))], key=name_D)
    rows, echo = [], []
    for f in files:
        base = os.path.basename(f)
        o1 = summarize(f, NMOM[0], NX[0])
        o2 = summarize(f, NMOM[1], NX[1])
        miss = field_relation_miss(f)
        print("D %.6f %s" % (o1["D"], base))
        check("%s: field relation for alpha_x/alpha holds" % base, miss < 5e-3, "%.2e" % miss)
        for s in SHIFTS:
            d = abs(o1[s]["mmax"] - o2[s]["mmax"])
            check("%s s=%g: largest indicator agrees on the finer moments and x" % (base, s), d < 2e-3 * max(1, o2[s]["mmax"]), "%.2e" % d)
            rows.append([base, "%.6f" % o2["D"], "%g" % s, "%.5f" % o2[s]["share"], "%.5f" % o1[s]["share"], "%.8f" % o2[s]["mmax"], "%.6f" % o2[s]["t"],
                         "%.5f" % o2[s]["x"], "%.8f" % o2[s]["c_at"], "%.8f" % o2["Cmax"], "%.8f" % hod_value(o2["D"]), "%.6f" % o2["C_t"], "%.5f" % o2["C_x"]])
        for r in o2["rec"]:
            echo.append([base, "%.6f" % o2["D"], "%.6f" % r["t"]] + ["%.8f" % r[s][0] for s in SHIFTS] + ["%.5f" % r[0.0][1], "%.8f" % r["C"][0]])
    if MUT is None and not FAILS:
        with open(KW.get("out", HELD_CSV), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["file", "D", "s", "share_open", "share_open_coarse", "max_indicator", "t_over_T_at_max", "x_at_max", "C_at_that_moment", "C_max_echo", "C_hod", "t_over_T_Cmax", "x_Cmax"])
            w.writerows(rows)
        with open(KW["echo"] if "echo" in KW else ECHO_CSV, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["file", "D", "t_over_T"] + ["M_s%g" % s for s in SHIFTS] + ["x_at_max_s0", "C_max_x"])
            w.writerows(echo)
    finish()


# ---------------------------------------------------------------------------------------------- collapse on null cones
FAMILY = {"gauss": lambda r: np.exp(-r * r), "shell": lambda r: np.exp(-(r - 2.0) ** 2) + np.exp(-(r + 2.0) ** 2),
          "hollow": lambda r: r * r * np.exp(-r * r)}
NODES = np.linspace(0.0, 8.0, 4001)
RUN_FLAGS = ["--theta", "0.3", "--bh", "0.9", "--disp", "0.001", "--umax", "60", "--nzero", "1000000", "--every", "1000"]


def run_case(family, n, p, N, extra=(), work=None, log=None):
    """one collapse run of p * family on D = n + 2 at N nodes per e-fold; returns the parsed output and appends it to the log"""
    import json
    import subprocess
    import time
    work = work or KW.get("work", ".")
    key = {"family": family, "n": n, "N": N, "p": repr(float(p)), "extra": list(extra)}
    if log and os.path.exists(log):
        with open(log) as f:
            for line in f:
                d = json.loads(line)
                if all(d.get(k) == v for k, v in key.items()):
                    return d
    os.makedirs(work, exist_ok=True)
    data = os.path.join(work, "d_%s_%g_%s.txt" % (family, n, repr(float(p))))
    with open(data, "w") as f:
        f.write("# n %.17g\n" % n)
        for r, v in zip(NODES, float(p) * FAMILY[family](NODES)):
            f.write("%.17e %.17e\n" % (r, v))
    out = data[:-4] + ".csv"
    t0 = time.time()
    res = subprocess.run(["nice", "-n", "10", KW["bin"], data, out, "--adapt", str(N)] + RUN_FLAGS + list(extra), capture_output=True, text=True)
    d = dict(key)
    d["seconds"] = round(time.time() - t0, 1)
    for line in res.stdout.splitlines():
        w = line.split()
        if w and w[0] == "verdict":
            d["verdict"] = w[1]
        elif w and w[0] == "u":
            d["u"] = float(w[1])
        elif w and w[0] == "mbh":
            d["mbh"] = float(w[1])
        elif w and w[0] == "steps":
            d["steps"] = int(w[1])
        elif w and w[0] == "mring":
            d["mring"], d["uring"], d["rring"], d["u1"] = float(w[1]), float(w[3]), float(w[5]), float(w[7])
        elif w and w[0] == "hist":
            d["hist"] = [int(x) for x in w[1:]]
    if "verdict" not in d:
        raise RuntimeError("run failed: %s %s" % (res.stdout[-300:], res.stderr[-300:]))
    if os.path.exists(out + ".rays"):
        g = np.genfromtxt(out + ".rays", delimiter=",", names=True)
        g = np.atleast_1d(g)
        if g.size:
            i = int(np.argmax(g["max_angle"]))
            d["maxang"], d["maxang_group"], d["maxang_u0"], d["groups"] = float(g["max_angle"][i]), i, float(g["u0"][i]), int(g.size)
            d["alive"] = int(g["alive"].sum())
    if log:
        with open(log, "a") as f:
            f.write(json.dumps(d) + "\n")
    return d


def side(d):
    """+1 black hole, -1 dispersed"""
    if d["verdict"] == "black_hole":
        return 1
    if d["verdict"] == "dispersed":
        return -1
    raise RuntimeError("undecided run: %s" % d)


def bisect_pstar(family, n, N, lo, hi, tol, log, extra=()):
    """smallest p that forms a black hole, to a relative bracket tol: returns (largest dispersed p, smallest black-hole p, runs)"""
    runs = 0
    if side(run_case(family, n, lo, N, extra, log=log)) != -1 or side(run_case(family, n, hi, N, extra, log=log)) != 1:
        raise RuntimeError("bracket does not hold")
    while hi - lo > tol * hi:
        mid = 0.5 * (lo + hi)
        if side(run_case(family, n, mid, N, extra, log=log)) > 0:
            hi = mid
        else:
            lo = mid
        runs += 1
        print("p* in (%.15g, %.15g)" % (lo, hi), flush=True)
    return lo, hi, runs


def ring_state(d):
    return d["mring"] >= 1.0


def bisect_pring(family, n, N, lo, hi, tol, log, extra=()):
    """smallest p whose run reaches a held-still ring: lo must have none, hi must have one"""
    ex = list(extra) + ["--stopm", "1.0"]
    if ring_state(run_case(family, n, lo, N, ex, log=log)) or not ring_state(run_case(family, n, hi, N, ex, log=log)):
        raise RuntimeError("bracket does not hold")
    while hi - lo > tol * hi:
        mid = 0.5 * (lo + hi)
        if ring_state(run_case(family, n, mid, N, ex, log=log)):
            hi = mid
        else:
            lo = mid
        print("p_ring in (%.15g, %.15g)" % (lo, hi), flush=True)
    return lo, hi


def cmd_pstar():
    fam, n, N = KW["family"], float(KW["n"]), int(KW["N"])
    lo, hi, runs = bisect_pstar(fam, n, N, float(KW["lo"]), float(KW["hi"]), float(KW.get("tol", 1e-10)), KW["log"], KW.get("extra", "").split())
    print("pstar %s n=%g N=%d: %.15g %.15g (%d runs)" % (fam, n, N, lo, hi, runs))


def cmd_pring():
    fam, n, N = KW["family"], float(KW["n"]), int(KW["N"])
    lo, hi = bisect_pring(fam, n, N, float(KW["lo"]), float(KW["hi"]), float(KW.get("tol", 1e-10)), KW["log"], KW.get("extra", "").split())
    print("pring %s n=%g N=%d: %.15g %.15g" % (fam, n, N, lo, hi))


def cmd_scan():
    """runs at each p of --ps, to bracket p* and p_ring: prints verdict, largest indicator and where it first reaches 1"""
    fam, n, N = KW["family"], float(KW["n"]), int(KW["N"])
    for p in [float(v) for v in KW["ps"].split(",")]:
        d = run_case(fam, n, p, N, KW.get("extra", "").split(), log=KW["log"])
        print("p %.10g %s u %.4f mring %.4f u1 %.4f (%.0f s)" % (p, d["verdict"], d["u"], d["mring"], d["u1"], d["seconds"]), flush=True)


CROSS_CSV = os.path.join(HERE, "ring_threshold_cross.csv")


def cmd_cross():
    level = 1.1 if MUT == "level" else 1.0
    by = {}
    for r in csv.DictReader(open(KW.get("table", HELD_CSV))):
        nq = int(r["file"].rsplit("_nq", 1)[1].split(".")[0])
        k = (float(r["s"]), round(float(r["D"]), 4))
        if k not in by or nq > by[k][0]:
            by[k] = (nq, float(r["max_indicator"]))
    rows = []
    for sh in sorted({k[0] for k in by}):
        pts = sorted((D, v[1]) for (s_, D), v in by.items() if s_ == sh)
        j = next(i for i in range(1, len(pts)) if pts[i][1] < level <= pts[i - 1][1])
        (d0, m0), (d1, m1) = pts[j - 1], pts[j]
        lin = d0 + (m0 - level) / (m0 - m1) * (d1 - d0)
        near = sorted(pts, key=lambda q: abs(q[0] - 0.5 * (d0 + d1)))[:3]
        co = np.polyfit([q[0] for q in near], [q[1] - level for q in near], 2)
        roots = [r_.real for r_ in np.roots(co) if abs(r_.imag) < 1e-12 and d0 <= r_.real <= d1]
        quad = roots[0] if roots else float("nan")
        check("s=%g: the linear crossing has the level's value" % sh, abs(np.interp(lin, [d0, d1], [m0, m1]) - 1.0) < 1e-9, "%.3g" % abs(np.interp(lin, [d0, d1], [m0, m1]) - 1.0))
        check("s=%g: the quadratic crossing lies between the two states and has the level's value" % sh, bool(roots) and abs(np.polyval(co, quad) + level - 1.0) < 1e-9, "%.6f" % quad)
        rows.append(["%g" % sh, "%.4f" % d0, "%.4f" % d1, "%.6f" % m0, "%.6f" % m1, "%.4f" % lin, "%.4f" % quad, "%.4f,%.4f,%.4f" % tuple(sorted(q[0] for q in near))])
        print("s=%g: M falls through 1 between D %.4g and %.4g; linear %.4f, quadratic %.4f" % (sh, d0, d1, lin, quad))
    if MUT is None and not FAILS:
        with open(KW.get("out", CROSS_CSV), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["s", "D_last_with_ring", "D_first_without", "M_last", "M_first", "D_cross_linear", "D_cross_quadratic", "D_of_three_states"])
            w.writerows(rows)
    finish()


PSTAR_CSV = os.path.join(HERE, "ring_threshold_pstar.csv")


def records(path):
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


NOTE_PSTAR = {("gauss", "2", "160"): 1.1908283176707, ("gauss", "2", "320"): 1.1908283119}  # notes/NEAR_SECOND_NULL.md (a) on wip/i1331-nulledge, gauss D 4


def cmd_summary():
    """reads the run logs of pstar, scan and pring (jsonl) for each case and writes ring_threshold_pstar.csv: the bracket of p*, the bracket of p_ring,
    and 1 - p_ring/p*.  Each bracket must hold: no dispersed run above a black-hole run, no run with a ring below one without."""
    cases = [c.split(":") for c in KW["cases"].split(",")]
    rows = []
    for fam, n, N in cases:
        d = KW["dir"]
        ps = [r for r in records(os.path.join(d, "pstar_%s_%s_N%s.jsonl" % (fam, n, N))) if not r["extra"]]
        pr = [r for r in records(os.path.join(d, "pring_%s_%s_N%s.jsonl" % (fam, n, N))) if r["extra"] == ["--stopm", "1.0"]]
        if MUT == "flip":
            i = min(range(len(ps)), key=lambda j: float(ps[j]["p"]))
            ps[i] = dict(ps[i], verdict="black_hole")
        ps = [r for r in ps if r["verdict"] in ("dispersed", "black_hole")]
        lo = max(float(r["p"]) for r in ps if r["verdict"] == "dispersed")
        hi = min(float(r["p"]) for r in ps if r["verdict"] == "black_hole")
        check("%s n=%s: no dispersed run above a black-hole run" % (fam, n), lo < hi, "%.15g < %.15g" % (lo, hi))
        ref = NOTE_PSTAR.get((fam, n, N))
        if ref is not None:
            ref += 1e-6 if MUT == "ref" else 0.0
            check("%s n=%s N=%s: p* agrees with the null-cone note's %.13g" % (fam, n, N, ref), lo - 1e-9 <= ref <= hi + 1e-9, "bracket %.13g, %.13g" % (lo, hi))
        rlo = max(float(r["p"]) for r in pr if r["mring"] < 1)
        rhi = min(float(r["p"]) for r in pr if r["mring"] >= 1)
        check("%s n=%s: no ring-free run above one with a ring" % (fam, n), rlo < rhi, "%.15g < %.15g" % (rlo, rhi))
        at = [r for r in pr if float(r["p"]) == rhi][0]
        rows.append([fam, n, N, "%.15g" % lo, "%.15g" % hi, "%.15g" % rlo, "%.15g" % rhi, "%.4g" % (1 - rhi / lo), "%.4f" % at["uring"], "%.4f" % at["u1"],
                     len(ps), len(pr)])
    if MUT is None and not FAILS:
        with open(KW.get("out", PSTAR_CSV), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["family", "n", "N", "pstar_lo", "pstar_hi", "pring_lo", "pring_hi", "one_minus_pring_over_pstar", "u_of_max_at_pring_hi", "u_first_ring_at_pring_hi",
                        "runs_pstar_log", "runs_pring_log"])
            w.writerows(rows)
    finish()


CONV_CSV = os.path.join(HERE, "ring_threshold_pstar_conv.csv")
CONV_BAR = {"80": 3e-6}


def cmd_conv():
    """brackets of p* at other N or time step against the first case; --mutate=shift moves the later brackets by 1e-5 (relative) and must exit 1"""
    rows, ref = [], None
    for c in KW["cases"].split(","):
        label, N, extra, path = c.split("|")
        rs = [r for r in records(path) if " ".join(r["extra"]) == extra and r["verdict"] in ("dispersed", "black_hole")]
        lo = max(float(r["p"]) for r in rs if r["verdict"] == "dispersed")
        hi = min(float(r["p"]) for r in rs if r["verdict"] == "black_hole")
        check("%s: no dispersed run above a black-hole run" % label, lo < hi, "%.15g < %.15g" % (lo, hi))
        if MUT == "shift" and ref is not None:
            lo, hi = lo * (1 + 1e-5), hi * (1 + 1e-5)
        if ref is None:
            ref = (label, lo, hi)
        gap = max(0.0, lo - ref[2], ref[1] - hi) / hi
        bar = CONV_BAR.get(N, 1e-7)
        check("%s: bracket within %g of %s" % (label, bar, ref[0]), gap <= bar, "gap %.3g" % gap)
        rows.append([label, N, extra or "-", "%.15g" % lo, "%.15g" % hi, "%.3g" % ((hi - lo) / hi), "%.3g" % gap, "%g" % bar, len(rs)])
    if MUT is None and not FAILS:
        with open(KW.get("out", CONV_CSV), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["label", "N", "extra_flags", "pstar_lo", "pstar_hi", "relative_width", "relative_gap_to_reference", "bar", "runs"])
            w.writerows(rows)
    finish()


ANGLES_CSV = os.path.join(HERE, "ring_threshold_angles.csv")


def cmd_angles():
    """below p*: runs at p = p* (1 - 10^-k) with rays; the largest angle any ray turned before it left"""
    fam, n, N = KW["family"], float(KW["n"]), int(KW["N"])
    ps = float(KW["pstar"])
    extra = ["--nr", KW.get("nr", "12"), "--npsi", KW.get("npsi", "120")]
    rows = []
    for k in [int(v) for v in KW.get("ks", "1,2,3,4,5,6,7,8,9").split(",")]:
        p = ps * (1 - 10.0 ** -k)
        d = run_case(fam, n, p, N, extra, log=KW["log"])
        check("%s n=%g k=%d: the run disperses" % (fam, n, k), d["verdict"] == "dispersed", d["verdict"])
        print("k %d p %.15g u %.4f maxang/pi %.4f groups %d alive %d hist %s (%.0f s)" % (
            k, p, d["u"], d["maxang"] / math.pi, d["groups"], d["alive"], d["hist"], d["seconds"]), flush=True)
        rows.append([fam, "%g" % n, N, k, "%.15g" % p, d["verdict"], "%.6f" % d["u"], "%.6f" % (d["maxang"] / math.pi), d["groups"],
                     "%.6f" % d["maxang_u0"], d["alive"]] + d["hist"])
    out = KW.get("out", ANGLES_CSV)
    if MUT is None and not FAILS:
        with open(out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["family", "n", "N", "k", "p", "verdict", "u_end", "max_angle_over_pi", "spawn_groups", "u_spawn_of_max", "alive_at_end"] +
                       ["rays_ge_%dpi" % m for m in (1, 2, 3, 4, 6, 8)])
            w.writerows(rows)
    finish()


def schw_exact(n, r0, rexit, psi, dps=60):
    """angle swept by a ray of Schwarzschild g = 1 - r^(1-n) from r0 at psi from outward to the turning point and out to rexit"""
    import mpmath as mp
    mp.mp.dps = dps
    g = lambda r: 1 - r ** (1 - n)
    b = r0 * mp.sin(psi) / mp.sqrt(g(r0))
    f = lambda r: 1 / b ** 2 - g(r) / r ** 2
    xs = [1.0001 + (r0 - 1.0001) * i / 4000 for i in range(4001)]
    rt = None
    for x0, x1 in zip(xs[:-1], xs[1:]):
        if f(x0) * f(x1) < 0:
            rt = mp.findroot(f, (x0, x1), solver="anderson")
    if rt is None:
        return None
    leg = lambda ra: mp.quad(lambda t: 2 * t / (((rt + t * t) ** 2) * mp.sqrt(f(rt + t * t))), [mp.mpf(10) ** -25, mp.sqrt(ra - rt)])
    return float(leg(r0) + leg(rexit))


def cmd_rays():
    """the ray integrator of the null-cone program against the exact turning angle in Schwarzschild, D = 4 and 5 (control)"""
    import subprocess
    cstep = float(KW.get("cstep", "0.01"))
    for n, r0, rexit, psis in ((2.0, 3.0, 100.0, (1.7, 2.0, 2.3)), (3.0, 3.0, 100.0, (1.8, 2.1, 2.4))):
        res = subprocess.run([KW["schw"], str(n), str(r0), str(rexit), str(cstep)] + [str(v) for v in psis], capture_output=True, text=True)
        for line, psi in zip(res.stdout.splitlines(), psis):
            w = line.split()
            got = float(w[1])
            ex = schw_exact(n + 1 if MUT == "n" else n, r0, rexit, psi)
            ok = ex is not None and abs(got - ex) < 1e-5 * ex
            check("Schwarzschild n=%g psi=%g: swept angle against the exact integral" % (n, psi), ok, "%.9f vs %s" % (got, ex))
    finish()


def cmd_pctl():
    """control: the bracket of the threshold of solution 1 bump a (continuation 1) at N 640 of NEAR_SECOND_NULL.md: black hole at the first p,
    dispersed at the second, run with this build at the note's dispersal fraction 0.001; --mutate=N runs N 320, where the note puts the change elsewhere"""
    import importlib.util
    import subprocess
    sys.path.insert(0, os.path.join(KW["nn"], "solver", "matter"))
    spec = importlib.util.spec_from_file_location("near_null", os.path.join(KW["nn"], "solver", "matter", "near_null.py"))
    nn = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(nn)
    mk = nn.Maker("s1:a:1")
    N = 320 if MUT == "N" else 640
    os.makedirs(KW["work"], exist_ok=True)
    for p, want in ((0.23159883770858869, "black_hole"), (0.23160243168559874, "dispersed")):
        d = os.path.join(KW["work"], "ctl_%s.txt" % repr(p))
        mk.write(p, d)
        out = d[:-4] + ".csv"
        res = subprocess.run(["nice", "-n", "10", KW["bin"], d, out, "--adapt", str(N), "--theta", "0.3", "--bh", "0.9", "--disp", "0.001", "--umax", "30",
                              "--nzero", "60", "--every", "100"], capture_output=True, text=True)
        v = [ln.split()[1] for ln in res.stdout.splitlines() if ln.startswith("verdict")]
        check("N %d p %.17g: %s" % (N, p, want), v == [want], str(v))
    finish()


if __name__ == "__main__":
    cmds = {"hod": cmd_hod, "static": cmd_static, "held": cmd_held, "pstar": cmd_pstar, "pring": cmd_pring, "angles": cmd_angles, "scan": cmd_scan, "summary": cmd_summary, "cross": cmd_cross, "conv": cmd_conv, "rays": cmd_rays, "pctl": cmd_pctl}
    if not ARGS or ARGS[0] not in cmds:
        print(__doc__)
        sys.exit(2)
    cmds[ARGS[0]]()
