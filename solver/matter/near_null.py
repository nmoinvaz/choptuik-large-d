"""Massless scalar collapse on outgoing null cones in D = n + 2 (n real): equations, data and analysis for the Rust
program in null_collapse/.

    python3 near_null.py eqs [--mutate=NAME]       the equations against the covariant ones (sympy, about a minute)
    python3 near_null.py selftest [--mutate=NAME]  the period labels, outcome counts and gamma fit on planted data
    python3 near_null.py base s1|s2 CONT [K]       the unperturbed cone of a solution, cached in ~/Source/out-nullcone
    python3 near_null.py scan SPEC N LO HI NP OUT [PROCS]    NP runs on a uniform grid of p (OUT: absolute path, jsonl)
    python3 near_null.py tune SPEC N LO HI TOL OUT [PROCS]   k-section of p between two runs with different outcomes
    python3 near_null.py val OUT.jsonl             threshold, Delta of the runs next to it and gamma of one tuning
    python3 near_null.py score OUT.jsonl...        the p = 0 runs hold their Delta (exit 1 if not; --mutate=shift)
    python3 near_null.py cres NDIR 40 80 160 320 convergence order of the constraint residual (--mutate=same)
    python3 near_null.py dispcheck OUT SPEC N DISP P...  reruns strengths with another dispersal fraction
    NN_DISP=0.001 near_null.py scan|tune ...       dispersal fraction of scan and tune runs (default 0.1)
    python3 near_null.py summary RAW/*.jsonl       per scan: runs per verdict, changes of outcome and where
    python3 near_null.py table data/near_null.csv RAW/scans/*.jsonl RAW/tunes_r0/*.jsonl RAW/tunes_r4/*.jsonl RAW/dispcheck/*.jsonl
                                                   data/near_null.csv, one row per run (RAW is the raw-data folder
                                                   I1331-nullcone-dh370)

Metric (Garfinkle, PRD 51, 5558 (1995), after Goldwirth and Piran, PRD 36, 3575 (1987)), u = const the outgoing cones,
r the areal radius:
    ds^2 = -g e^{-2 d} du^2 - 2 e^{-d} du dr + r^2 dOmega_n^2,      d(u, 0) = 0,  g(u, 0) = 1,
so u is the proper time at the center. Einstein's equations G_ab = 2 n T_ab (the project's normalization), T_ab = d_a f
d_b f - 1/2 g_ab (d f)^2, are R_ab = 2 n d_a f d_b f. With w = g e^{-d} / 2 (the ingoing null rays are dr/du = -w) and
fdot = f_u - w f_r, the derivative along them:
    d_r     = -2 r f_r^2                                     (R_rr)
    g_r     = (n - 1)(1 - g) / r - 2 r g f_r^2               (R_thth)
    2 fdot_r + n fdot / r = n w f_r / r                      (the wave equation)
    g_u     = 4 r e^d (fdot^2 - w^2 f_r^2)                   (R_uu, given R_ur)
R_ur is then the wave equation times f_r. On a cone the first three are ordinary differential equations in r from the
center, with no boundary condition, so the cone's inner part does not depend on the data outside it.
"""
import os
import subprocess
import sys
import numpy as np
import sympy as sp
from struct_common import sphere, report

u, r = sp.symbols("u r", positive=True)
KAPPA = lambda n: 2 * n


def metric_functions():
    g = sp.Function("g")(u, r)
    d = sp.Function("d")(u, r)
    f = sp.Function("f")(u, r)
    return g, d, f


def brute_ricci(n, g, d):
    """R_rr, R_ur, R_uu and R_thth / h_1 of the null metric by brute force."""
    th, h, nv = sphere(n)
    X = [u, r] + list(th)
    D = n + 2
    G = sp.zeros(D, D)
    G[0, 0] = -g * sp.exp(-2 * d)
    G[0, 1] = G[1, 0] = -sp.exp(-d)
    for i in range(n):
        G[2 + i, 2 + i] = r ** 2 * h[i]
    Gi = G.inv()
    Gam = [[[sp.simplify(sum(Gi[a, e] * (sp.diff(G[e, b], X[c]) + sp.diff(G[e, c], X[b]) - sp.diff(G[b, c], X[e]))
                             for e in range(D)) / 2) for c in range(D)] for b in range(D)] for a in range(D)]

    def ric(b, c):
        s = 0
        for a in range(D):
            s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for e in range(D):
                s += Gam[a][a][e] * Gam[e][b][c] - Gam[a][c][e] * Gam[e][b][a]
        return sp.simplify(s)
    return ric(1, 1), ric(0, 1), ric(0, 0), ric(2, 2) / h[0]


def formulas(n, g, d, mutate=None):
    """The general-n Ricci components claimed above (R_ur and R_uu in terms of g_u, d_ru)."""
    dr, gr = sp.diff(d, r), sp.diff(g, r)
    sg = -1 if mutate == "ricci" else 1
    Rrr = -n * dr / r
    Rth = r * g * dr - r * gr - (n - 1) * (g - 1)
    N = (r * g * dr ** 2 - r * g * sp.diff(d, r, 2) + r * sp.exp(d) * sp.diff(d, r, u) - sp.Rational(3, 2) * r * dr * gr
         + r * sp.diff(g, r, 2) / 2 - sg * n * g * dr + n * gr / 2)
    Rur = sp.exp(-d) * N / r
    Ruu = g * sp.exp(-d) * Rur + n * sp.exp(-d) * sp.diff(g, u) / (2 * r)
    return Rrr, Rur, Ruu, Rth


def reduced(n, g, d, f, mutate=None):
    """The reduced equations as substitution rules for d_r, g_r and the derivatives that follow from them."""
    fr = sp.diff(f, r)
    sd = 1 if mutate == "dr" else -1
    dr = sd * 2 * r * fr ** 2
    gr = (n - 1) * (1 - g) / r - 2 * r * g * fr ** 2
    if mutate == "gr":
        gr = (n - 1) * (1 - g) / r + 2 * r * g * fr ** 2
    return dr, gr


def check_eqs(mutate=None):
    res = []

    def ck(label, expr, simp=sp.simplify):
        res.append(report(label, expr, simp))

    g, d, f = metric_functions()
    n = sp.Symbol("n", positive=True)

    print("1. Ricci tensor of the null metric: the general-n formulas against brute force")
    for nn in (2, 3, 4):
        bf = brute_ricci(nn, g, d)
        fm = formulas(nn, g, d, mutate)
        for name, a, b in zip(("R_rr", "R_ur", "R_uu", "R_thth/h"), bf, fm):
            ck(f"n = {nn}: {name}", a - b)

    print("2. The field equation: covariant box against the form used in the program")
    for nn in (2, 3):
        th, h, nv = sphere(nn)
        X = [u, r] + list(th)
        D = nn + 2
        G = sp.zeros(D, D)
        G[0, 0] = -g * sp.exp(-2 * d)
        G[0, 1] = G[1, 0] = -sp.exp(-d)
        for i in range(nn):
            G[2 + i, 2 + i] = r ** 2 * h[i]
        Gi = G.inv()
        sq = sp.exp(-d) * r ** nn * sp.sqrt(sp.prod(h))
        box = sum(sp.diff(sq * Gi[a, b] * sp.diff(f, X[b]), X[a]) for a in range(2) for b in range(2)) / sq
        w = g * sp.exp(-d) / 2
        fd = sp.diff(f, u) - w * sp.diff(f, r)
        sgn = -1 if mutate == "wave" else 1
        mine = sp.exp(d) * (-2 * sp.diff(f, u, r) - nn * sp.diff(f, u) / r
                            + r ** (-nn) * sp.diff(r ** nn * g * sp.exp(-d) * sp.diff(f, r), r))
        ck(f"n = {nn}: box f", box - mine)
        # 2 fdot_r + n fdot / r - n w f_r / r times -e^d is the box
        ode = 2 * sp.diff(fd, r) + nn * fd / r - sgn * nn * w * sp.diff(f, r) / r
        ck(f"n = {nn}: box f = -e^d (2 fdot_r + n fdot / r - n w f_r / r)", box + sp.exp(d) * ode)

    print("3. The reduced equations imply R_ur and R_uu")
    dr, gr = reduced(n, g, d, f, mutate)
    fr = sp.diff(f, r)
    kap = KAPPA(n)
    Rrr, Rur, Ruu, Rth = formulas(n, g, d)

    def sub(e):
        """Replace d_r, g_r and the derivatives of d_r and g_r that appear by the reduced equations."""
        grr = sp.diff(gr, r).subs(sp.Derivative(g, r), gr)
        drr = sp.diff(dr, r)
        dru = sp.diff(dr, u)
        e = e.subs(sp.Derivative(d, r, u), dru).subs(sp.Derivative(d, (r, 2)), drr)
        e = e.subs(sp.Derivative(g, (r, 2)), grr)
        e = e.subs(sp.Derivative(d, r), dr).subs(sp.Derivative(g, r), gr)
        return e

    ck("R_rr = 2 n f_r^2", sub(Rrr) - kap * fr ** 2)
    ck("R_thth / h = 0", sub(Rth))
    w = g * sp.exp(-d) / 2
    wave = (-2 * sp.diff(f, u, r) - n * sp.diff(f, u) / r
            + r ** (-n) * sp.diff(r ** n * g * sp.exp(-d) * fr, r))
    wave = sub(wave.doit())
    e_ur = sub(Rur) - kap * sp.diff(f, u) * fr
    ck("R_ur - 2 n f_u f_r = 2 r f_r (wave operator)", e_ur - 2 * r * fr * wave)
    gu = 4 * r * sp.exp(d) * ((sp.diff(f, u) - w * fr) ** 2 - w ** 2 * fr ** 2)
    e_uu = Ruu - kap * sp.diff(f, u) ** 2
    e_uu = sub(e_uu.subs(sp.Derivative(g, u), gu))
    ck("R_uu - 2 n f_u^2 = 2 w (R_ur - 2 n f_u f_r) once g_u is the program's", e_uu - 2 * w * e_ur)
    return all(res)


N_X = 256   # the stored profile's x spacing is 1 / N_X


class Profile:
    """p, m, a, c of a series state at any tau and x <= xmax: the half-period grid of near_start.SeriesProfile (M = 128
    points over Delta / 2, tau_j = j Delta / (2 M)), a trigonometric interpolant in tau over the full period (p and m
    change sign over a half period, a and c do not) and 8-point Lagrange in x"""

    def __init__(self, state, like, xmax=1.4, M=128, cache=None):
        self.M = M
        if cache and os.path.exists(cache):
            z = np.load(cache)
            self.delta, self.x, self.G = float(z["delta"]), z["x"], z["G"]
        else:
            import near_start as ns
            truth = ns.SeriesProfile(state, like, M)
            self.delta = float(truth.delta)
            self.x = np.arange(int(round(xmax * N_X)) + 1) / N_X
            F = sum(truth(self.x, range(M)))                 # (x, p m a c, tau)
            odd = np.concatenate([F[:, :2, :], -F[:, :2, :]], axis=2)
            even = np.concatenate([F[:, 2:, :], F[:, 2:, :]], axis=2)
            self.G = np.concatenate([np.fft.fft(odd, axis=2), np.fft.fft(even, axis=2)], axis=1) / (2 * M)
            if cache:
                np.savez(cache, delta=self.delta, x=self.x, G=self.G)
        self.k = np.fft.fftfreq(2 * M, 1.0 / (2 * M))
        self.G[:, 0:2, np.abs(self.k) % 2 == 0] = 0
        self.G[:, 2:4, np.abs(self.k) % 2 == 1] = 0

    def at(self, tau, x):
        """(p, m, a, c) at one tau and the points x (array)"""
        e = np.exp(1j * self.k * (2 * np.pi * tau / self.delta))
        x = np.atleast_1d(x)
        i0 = np.clip(np.floor(x * N_X).astype(int) - 3, 0, self.x.size - 8)
        out = np.zeros((4, x.size))
        for q in range(x.size):
            nodes = self.x[i0[q]:i0[q] + 8]
            w = np.ones(8)
            for a_ in range(8):
                for b_ in range(8):
                    if a_ != b_:
                        w[a_] *= (x[q] - nodes[b_]) / (nodes[a_] - nodes[b_])
            out[:, q] = (np.einsum("i,ijk,k->j", w, self.G[i0[q]:i0[q] + 8], e)).real
        return out


class ConeData:
    """The outgoing cone from the centre at tau0 of a Profile: tau(r) from dr/dtau = c e^{-(tau - tau0)} (so r = x
    e^{-(tau - tau0)} and the units are those of the slice at tau0, x = r there), and f_r = p / r on it"""

    def __init__(self, prof, tau0, sub=6):
        self.prof, self.tau0, self.sub = prof, tau0, sub

    def rhs(self, r, tau):
        s = np.exp(tau - self.tau0)
        return s / self.prof.at(tau, np.array([r * s]))[3, 0]

    def march(self, rs):
        """tau at the radii rs (increasing, rs[0] = 0), RK4 with self.sub steps per interval"""
        tau = np.zeros(rs.size)
        tau[0] = self.tau0
        for k in range(1, rs.size):
            h = (rs[k] - rs[k - 1]) / self.sub
            t, r = tau[k - 1], rs[k - 1]
            for _ in range(self.sub):
                k1 = self.rhs(r, t)
                k2 = self.rhs(r + h / 2, t + h / 2 * k1)
                k3 = self.rhs(r + h / 2, t + h / 2 * k2)
                k4 = self.rhs(r + h, t + h * k3)
                t += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                r += h
            tau[k] = t
        return tau

    def reach(self, xmax, step=0.01):
        """the radius at which the cone is at x = xmax"""
        r, t = 0.0, self.tau0
        while True:
            tau = self.march(np.array([0.0, step]))[1] if r == 0 else None
            if tau is not None:
                break
        rs = np.arange(0.0, 3.0, step)
        taus = self.march(rs)
        xs = rs * np.exp(taus - self.tau0)
        j = int(np.nonzero(xs >= xmax)[0][0])
        lo, hi = rs[j - 1], rs[j]
        for _ in range(60):
            mid = (lo + hi) / 2
            tm = self.march(np.array([0.0, mid]))[1]
            if mid * np.exp(tm - self.tau0) < xmax:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def fields(self, rs):
        """tau, x, p, m, a, c, f_r = p / r on the cone at rs (rs[0] = 0 allowed: p / r there is dp/dx)"""
        tau = self.march(rs)
        x = rs * np.exp(tau - self.tau0)
        pm = np.array([self.prof.at(tau[k], x[k:k + 1])[:, 0] for k in range(rs.size)])
        fr = np.zeros(rs.size)
        nz = rs > 0
        fr[nz] = pm[nz, 0] / rs[nz]
        h = 1.0 / N_X
        x6 = np.arange(8) * h
        d0 = np.array([self.prof.at(tau[0], np.array([xi]))[0, 0] for xi in x6])
        w = np.zeros(8)
        for a_ in range(8):
            num = np.poly1d([1.0])
            den = 1.0
            for b_ in range(8):
                if b_ != a_:
                    num = num * np.poly1d([1.0, -x6[b_]])
                    den *= x6[a_] - x6[b_]
            w[a_] = np.polyder(num)(0.0) / den
        fr[0] = float(w @ d0)
        return tau, x, pm, fr


def bump_even(x, c, w):
    return np.exp(-((x - c) / w) ** 2) + np.exp(-((x + c) / w) ** 2)


# (g, h) pairs of the earlier near-second-solution runs; the field gets S (E g(r / R1) + p h(r / R1))
BUMPS = {
    "a": (lambda x: bump_even(x, 0.4, 0.15), lambda x: np.exp(-(x / 0.3) ** 2)),
    "b": (lambda x: (x / 0.35) ** 2 * np.exp(-(x / 0.35) ** 2), lambda x: bump_even(x, 0.6, 0.2)),
}


def step_window(x, lo, hi):
    """C-infinity step, 1 at x <= lo and 0 at x >= hi"""
    s = np.clip((x - lo) / (hi - lo), 1e-300, 1 - 1e-16)
    f, g = np.exp(-1.0 / s), np.exp(-1.0 / (1.0 - s))
    return np.where(x <= lo, 1.0, np.where(x >= hi, 0.0, g / (f + g)))


def gl8():
    return np.polynomial.legendre.leggauss(8)


def cone_field(cone, K, xe, win=None):
    """r on K + 1 uniform nodes of [0, xe R1] and the field on the cone there (phi(0) = 0): the integral of f_r = p / r
    by 8-point Gauss-Legendre on each interval; the continuation past x = 1 is f_r times a step from lo to hi in x
    (win = (lo, hi)). Returns r, phi, R1 and the cone's x at the nodes"""
    R1 = cone.reach(1.0)
    r = np.linspace(0.0, xe * R1, K + 1)
    xg, wg = gl8()
    half = np.diff(r) / 2
    pts = (r[:-1, None] + half[:, None] * (1 + xg[None, :])).ravel()
    order = np.argsort(np.concatenate([r, pts]))
    allr = np.concatenate([r, pts])[order]
    tau, x, pm, fr = cone.fields(allr)
    if win:
        fr = fr * step_window(x, *win)
    inv = np.empty_like(order)
    inv[order] = np.arange(order.size)
    frn, frp = fr[inv[:K + 1]], fr[inv[K + 1:]].reshape(K, 8)
    phi = np.concatenate([[0.0], np.cumsum(half * (frp @ wg))])
    return r, phi, R1, x[inv[:K + 1]]


def write_data(path, n, r, phi, **meta):
    with open(path, "w") as f:
        f.write("# n %.17g\n" % n)
        for k, v in meta.items():
            f.write("# %s %s\n" % (k, v))
        for a_, b_ in zip(r, phi):
            f.write("%.17e %.17e\n" % (a_, b_))


def cone_main(args):
    """near_null.py cone s1|s2 OUT [--K 1000] [--xe 1.0] [--win lo,hi] [--E 0] [--p 0] [--bump a|b]"""
    opts = dict(K=1000, xe=1.0, win=None, E=0.0, p=0.0, bump="a")
    name, out = args[0], args[1]
    for a_, v in zip(args[2::2], args[3::2]):
        key = a_.lstrip("-")
        opts[key] = tuple(float(t) for t in v.split(",")) if key == "win" else (v if key == "bump" else float(v))
    st = os.path.expanduser("~/Source/out-nullcone/in/I1331-tuned-win2/st/")
    P = Profile(st + {"s1": "s1_D12_M25_J130_a0.07.npz", "s2": "s2_D12.npz"}[name], st + "like.npz",
                cache=os.path.expanduser("~/Source/out-nullcone/prof_%s.npz" % name))
    tau0 = 53 * P.delta / 256
    cone = ConeData(P, tau0, sub=2)
    K = int(opts["K"])
    r, phi, R1, x = cone_field(cone, K, opts["xe"], opts["win"])
    S = np.max(np.abs(phi[r <= R1]))
    g, h = BUMPS[opts["bump"]]
    phi = phi + S * (opts["E"] * g(r / R1) + opts["p"] * h(r / R1))
    write_data(out, 10.0, r, phi, source=name, R1=R1, S=S, delta=P.delta, tau0=tau0, K=K, xe=opts["xe"],
               win=opts["win"], E=opts["E"], p=opts["p"], bump=opts["bump"])
    print("R1 %.12g S %.12g edge %.12g" % (R1, S, r[-1]))


BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "null_collapse", "target", "release", "null_collapse")
SHORT = {"black_hole": "bh", "dispersed": "dis"}


def parse_out(text):
    """verdict, u, mbh, steps, regrids and the zeros from the program's stdout"""
    d = {"zeros": []}
    for line in text.splitlines():
        t = line.split()
        if not t:
            continue
        if t[0] == "verdict":
            d["verdict"] = t[1]
        elif t[0] in ("u", "mbh"):
            d[t[0]] = float(t[1])
        elif t[0] == "steps":
            d["steps"], d["regrids"] = int(t[1]), int(t[3])
        elif t[0] == "zeros":
            d["zeros"] = [float(x) for x in t[1:]]
    return d


def run_cone(data, tag, workdir, **flags):
    """runs the cone program on a data file, returns the parsed output; flags become --name value"""
    csv = os.path.join(workdir, tag + ".csv")
    cmd = [BIN, data, csv]
    for k, v in flags.items():
        cmd += ["--" + k, repr(v) if isinstance(v, float) else str(v)]
    res = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True, check=True)
    d = parse_out(res.stdout)
    d["csv"] = csv
    return d


CONTS = {0: (1.0, None), 1: (1.2, (1.0, 1.2)), 2: (1.4, (1.2, 1.4))}
STORE = os.path.expanduser("~/Source/out-nullcone")


def base_main(args):
    """near_null.py base s1|s2 CONT [K]: writes the unperturbed cone of solution s with the continuation CONT of CONTS
    (edge xe R1, step window) to the base cache"""
    name, cont = args[0], int(args[1])
    K = int(args[2]) if len(args) > 2 else 4000
    st = os.path.join(STORE, "in/I1331-tuned-win2/st/")
    P = Profile(st + {"s1": "s1_D12_M25_J130_a0.07.npz", "s2": "s2_D12.npz"}[name], st + "like.npz",
                cache=os.path.join(STORE, "prof_%s.npz" % name))
    tau0 = 53 * P.delta / 256
    xe, win = CONTS[cont]
    r, phi, R1, x = cone_field(ConeData(P, tau0, sub=2), K, xe, win)
    S = np.max(np.abs(phi[r <= R1]))
    np.savez(os.path.join(STORE, "base_%s_c%d_K%d.npz" % (name, cont, K)), r=r, phi=phi, R1=R1, S=S, delta=P.delta,
             tau0=tau0)
    print("base %s cont %d K %d R1 %.12g S %.12g edge %.12g" % (name, cont, K, R1, S, r[-1]))


class Maker:
    """cone data as a function of one strength p. Specs: gaussN (phi = p exp(-r^2) on [0, 8], n = N) and
    s1:BUMP:CONT, s2:BUMP:CONT (base cone of the solution plus S p h(r / R1), h of BUMPS[BUMP] and the continuation
    CONT of CONTS; BUMP c scales the whole cone, phi = (1 + p) base, which is not a bump)"""

    def __init__(self, spec, K=4000):
        self.spec = spec
        if spec.startswith("gauss"):
            self.n = float(spec[5:])
            self.r = np.linspace(0.0, 8.0, K + 1)
            return
        name, bump, cont = spec.split(":")
        z = np.load(os.path.join(STORE, "base_%s_c%d_K%d.npz" % (name, int(cont), K)))
        self.n, self.r, self.phi, self.R1, self.S = 10.0, z["r"], z["phi"], float(z["R1"]), float(z["S"])
        self.h = self.phi / self.S if bump == "c" else BUMPS[bump][1](self.r / self.R1)
        self.delta = float(z["delta"])

    def write(self, p, path):
        if self.spec.startswith("gauss"):
            write_data(path, self.n, self.r, p * np.exp(-self.r ** 2))
        else:
            write_data(path, self.n, self.r, self.phi + self.S * p * self.h, rcut=self.R1)


def half_periods(zeros):
    """Delta from consecutive zero intervals: Delta = 2 ln(interval_k / interval_k+1)"""
    z = np.asarray(zeros)
    iv = np.diff(z)
    return list(2.0 * np.log(iv[:-1] / iv[1:]))


def ksect(f, lo, hi, procs, tol, maxit, log=None):
    """f(p) -> 'bh' or 'dis' or None; f(lo) and f(hi) differ. Splits [lo, hi] into procs + 1 parts per round
    and keeps the part where the verdict changes. Returns the final bracket and the per-run records."""
    from concurrent.futures import ThreadPoolExecutor
    recs = []
    flo, fhi = f(lo), f(hi)
    recs += [(lo, flo), (hi, fhi)]
    assert flo != fhi and flo in ("bh", "dis") and fhi in ("bh", "dis"), (flo, fhi)
    for _ in range(maxit):
        if abs(hi - lo) <= tol * max(abs(lo), abs(hi)):
            break
        pts = [lo + (hi - lo) * k / (procs + 1) for k in range(1, procs + 1)]
        with ThreadPoolExecutor(procs) as ex:
            res = list(ex.map(f, pts))
        recs += list(zip(pts, res))
        seq = [(lo, flo)] + list(zip(pts, res)) + [(hi, fhi)]
        nxt = None
        for (p1, v1), (p2, v2) in zip(seq, seq[1:]):
            if v1 in ("bh", "dis") and v2 in ("bh", "dis") and v1 != v2:
                nxt = (p1, v1, p2, v2)
                break
        if nxt is None:
            break
        lo, flo, hi, fhi = nxt
        if log:
            log(lo, hi)
    return lo, hi, flo, fhi, recs


def load_records(path):
    import json
    return sorted((json.loads(l) for l in open(path)), key=lambda r: r["p"])


def threshold(recs):
    """(p_dis, p_bh): the closest pair of a dispersed run just below and a black hole run just above, in p order
    (the runs of other kinds are skipped); None when the verdicts are not ordered dispersed then black hole"""
    ok = [r for r in recs if r["verdict"] in ("dispersed", "black_hole")]
    best = None
    for a, b in zip(ok, ok[1:]):
        if a["verdict"] == "dispersed" and b["verdict"] == "black_hole":
            if best is None or b["p"] - a["p"] < best[1]["p"] - best[0]["p"]:
                best = (a, b)
    return best


def changes(recs):
    """number of changes of outcome along p among the runs with a verdict"""
    seq = [outcome(r) for r in recs if r["verdict"] in ("dispersed", "black_hole")]
    return sum(a != b for a, b in zip(seq, seq[1:]))


def gamma_fit(recs, pstar, lo=1e-8, hi=1e-3):
    """slope of ln mbh against ln (p - p*) over the black hole runs with lo <= (p - p*) / p* <= hi (a spread over this
    range of the fit, not an error bar: the slope has a periodic wiggle of the echoes) and the point count"""
    x, y = [], []
    for r in recs:
        d = (r["p"] - pstar) / pstar
        if r["verdict"] == "black_hole" and lo <= d <= hi and np.isfinite(r["mbh"]):
            x.append(np.log(r["p"] - pstar))
            y.append(np.log(r["mbh"]))
    if len(x) < 4:
        return float("nan"), len(x)
    return float(np.polyfit(x, y, 1)[0]), len(x)


def val_main(args):
    """near_null.py val FILE.jsonl: threshold, Delta from the zero intervals of the run nearest to it, gamma"""
    recs = load_records(args[0])
    th = threshold(recs)
    if th is None:
        print("no dispersed-then-black-hole pair")
        sys.exit(1)
    a, b = th
    pstar = 0.5 * (a["p"] + b["p"])
    print("p* %.15g bracket width %.3g" % (pstar, b["p"] - a["p"]))
    for r in (a, b):
        z = r["zeros"]
        print(r["verdict"], "zeros", len(z), "Delta per echo", ["%.4f" % d for d in half_periods(z)])
    g, n = gamma_fit(recs, pstar)
    print("gamma %.4f from %d black hole runs" % (g, n))
    print("changes of outcome", changes(recs))


D1, D2 = 2.3891885536409085, 2.90255922803807
PERIOD_TOL = 0.005


def label_periods(zeros, tol=PERIOD_TOL):
    """Delta of each pair of consecutive zero intervals, with the solution it is within tol of ('2' for solution 2, '1'
    for solution 1, '-' for neither)"""
    out = []
    for d in half_periods(zeros):
        tag = "2" if abs(d / D2 - 1) < tol else "1" if abs(d / D1 - 1) < tol else "-"
        out.append((d, tag))
    return out


def sequence_ok(zeros, need1=2):
    """the periods are solution 2 first and then need1 of solution 1: the labels, once the leading unlabeled ones are
    skipped, read 2+ then 1+ (a '-' may sit between), with at least need1 ones"""
    tags = "".join(t for _, t in label_periods(zeros))
    s = tags.lstrip("-")
    return s.startswith("2") and s.replace("-", "").count("1") >= need1 and "12" not in s.replace("-", "")


def planted_zeros(deltas, dt0=0.1):
    """zeros whose intervals shrink by exp(-Delta / 2) from one to the next, one Delta per consecutive pair"""
    iv = [dt0]
    for d in deltas:
        iv.append(iv[-1] * np.exp(-0.5 * d))
    return list(np.concatenate([[0.0], np.cumsum(iv)]))


def selftest(mutate=None):
    """planted truth for half_periods, label_periods, sequence_ok, changes, threshold and gamma_fit. The mutations break
    the planted input: period (Delta of solution 1 off by 1 %), order (solution 1 before solution 2), count (one more
    change of outcome), gamma (mass of the black hole runs with another exponent)"""
    ok = True

    def check(name, cond):
        nonlocal ok
        print("%-44s %s" % (name, "ok" if cond else "FAILED"))
        ok = ok and bool(cond)

    d1 = D1 * (1.01 if mutate == "period" else 1.0)
    seq = [D1, D1, D2, D2] if mutate == "order" else [D2, D2, d1, d1, d1]
    z = planted_zeros(seq)
    check("half_periods recovers the planted Delta", np.allclose(half_periods(z), seq, rtol=0, atol=1e-9))
    check("labels are 2 2 1 1 1", "".join(t for _, t in label_periods(z)) == "22111")
    check("sequence_ok: solution 2 then two of solution 1", sequence_ok(z))
    check("sequence_ok refuses solution 1 only", not sequence_ok(planted_zeros([D1, D1, D1])))
    pstar, gam = 0.8404, 0.374
    recs = []
    for k in range(-30, 31):
        p = pstar * (1 + 1e-3 * k / 30.0)
        if k <= 0:
            recs.append({"p": p, "verdict": "dispersed", "mbh": float("nan"), "zeros": z})
        else:
            e = gam * (0.5 if mutate == "gamma" else 1.0)
            recs.append({"p": p, "verdict": "black_hole", "mbh": (p - pstar) ** e, "zeros": z})
    if mutate == "count":
        recs[10]["verdict"] = "black_hole"
    check("one change of outcome", changes(recs) == 1)
    th = threshold(recs)
    check("threshold found at the planted pair", th is not None and th[0]["p"] <= pstar <= th[1]["p"])
    g, n = gamma_fit(recs, pstar, lo=1e-6, hi=1e-3)
    check("gamma_fit recovers the planted exponent", abs(g - gam) < 1e-6)
    return ok


def score_free(files, mutate=None):
    """forecasts (d) and (e): the p = 0 runs of solution 1 (at least 5 zeros) and solution 2 (at least 4) hold their Delta
    within PERIOD_TOL on every interval pair. The mutation shifts the target Delta by 1 %"""
    import json
    ok = True
    need = {"s1": (5, D1), "s2": (4, D2)}
    for path in files:
        for line in open(path):
            r = json.loads(line)
            if r["p"] != 0.0:
                continue
            nz, target = need[r["spec"][:2]]
            target *= 1.01 if mutate == "shift" else 1.0
            ds = half_periods(r["zeros"]) if len(r["zeros"]) >= 3 else []
            good = len(r["zeros"]) >= nz and all(abs(d / target - 1) < PERIOD_TOL for d in ds)
            print("%s N %d zeros %d Delta %s %s" % (r["spec"], r["N"], len(r["zeros"]), ["%.4f" % d for d in ds],
                                                    "ok" if good else "FAILED"))
            ok = ok and good
    return ok


def cres_main(args, mutate=None):
    """near_null.py cres NDIR N1 N2 ...: smooth D = 4 data (phi = 0.5 exp(-r^2) on [0, 8]) at each N; the median of cres
    over u in [0.25, 0.35] and the order log2(cres_N / cres_2N) between consecutive N; exits 1 when an order is below 2.
    The mutation 'same' runs the first N every time, so the orders are 0"""
    nd = args[0]
    os.makedirs(nd, exist_ok=True)
    mk = Maker("gauss2")
    vals = []
    Ns = [int(args[1])] * (len(args) - 1) if mutate == "same" else list(map(int, args[1:]))
    for N in Ns:
        d = os.path.join(nd, "c%d.txt" % N)
        mk.write(0.5, d)
        r = run_cone(d, "c%d" % N, nd, adapt=N, theta=0.3, bh=0.9, disp=0.1, umax=0.36, every=2)
        rows = np.loadtxt(r["csv"], delimiter=",", skiprows=1)
        sel = rows[(rows[:, 0] >= 0.25) & (rows[:, 0] <= 0.35)]
        vals.append((N, float(np.median(sel[:, 8])), int(round(np.median(sel[:, 6]))), len(sel)))
        print("N %d cres %.4e nodes %d rows %d" % vals[-1], flush=True)
    ok = True
    for a, b in zip(vals, vals[1:]):
        order = np.log2(a[1] / b[1])
        print("N %d -> %d order %.2f" % (a[0], b[0], order))
        ok = ok and order >= 2.0
    print("all checks passed" if ok else "CHECK FAILED")
    return ok


def runs_of(files):
    """the records of the jsonl files, grouped by (spec, N, file stem)"""
    import json
    groups = {}
    for path in files:
        stem = os.path.splitext(os.path.basename(path))[0]
        for line in open(path):
            r = json.loads(line)
            groups.setdefault((r["spec"], r["N"], stem), []).append(r)
    return {k: sorted(v, key=lambda r: r["p"]) for k, v in sorted(groups.items())}


def table_main(args):
    """near_null.py table solver/matter/data/near_null.csv RAWDIR/*.jsonl: one row per run (file, spec, N, p, disp, verdict, u,
    mbh, the zeros of f_r(0) joined by ';', and the label of each Delta: 2, 1 or -); disp is the dispersal fraction of the run"""
    out = args[0]
    with open(out, "w") as f:
        f.write("file,spec,N,p,disp,verdict,u,mbh,zeros,labels\n")
        for (spec, N, stem), recs in runs_of(args[1:]).items():
            for r in recs:
                lab = "".join(t for _, t in label_periods(r["zeros"])) if len(r["zeros"]) >= 3 else ""
                f.write("%s,%s,%d,%.17g,%g,%s,%.10g,%.6g,%s,%s\n" % (stem, spec, N, r["p"], r.get("disp", 0.1), r["verdict"], r["u"], r.get("mbh", float("nan")),
                                                           ";".join("%.10g" % z for z in r["zeros"]), lab))


def summary_main(args):
    """near_null.py summary RAWDIR/*.jsonl: per file the p range, the runs of each verdict, the changes of outcome and the
    p of each (the midpoint of the two runs), and whether a run has the period sequence 2 then 1 1 (sequence_ok)"""
    for (spec, N, stem), recs in runs_of(args).items():
        ok = [r for r in recs if r["verdict"] in ("dispersed", "black_hole")]
        kinds = {}
        for r in recs:
            kinds[r["verdict"]] = kinds.get(r["verdict"], 0) + 1
        at = ["%.6g" % (0.5 * (a["p"] + b["p"])) for a, b in zip(ok, ok[1:]) if a["verdict"] != b["verdict"]]
        seqs = [r["p"] for r in recs if len(r["zeros"]) >= 4 and sequence_ok(r["zeros"])]
        print("%s %s N %d p %.6g..%.6g runs %d %s changes %d at %s sequence_ok runs %d" % (
            stem, spec, N, recs[0]["p"], recs[-1]["p"], len(recs), kinds, changes(ok), at, len(seqs)))


def one_run(maker, p, N, out, workdir, umax=30.0, nzero=60, disp=None):
    """one cone run at strength p and N nodes per e-fold; appends its record to the jsonl file out"""
    import json
    disp = float(os.environ.get("NN_DISP", "0.1")) if disp is None else disp
    os.makedirs(workdir, exist_ok=True)
    tag = "%s_N%d_%.17g_d%g" % (maker.spec.replace(":", "_"), N, p, disp)
    d = os.path.join(workdir, tag + ".txt")
    maker.write(p, d)
    r = run_cone(d, tag, workdir, adapt=N, theta=0.3, bh=0.9, disp=disp, umax=umax, nzero=nzero, every=100)
    os.remove(d)
    os.remove(r.pop("csv"))
    rec = dict(spec=maker.spec, N=N, p=p, disp=disp, **r)
    with open(out, "a") as f:
        f.write(json.dumps(rec) + "\n")
    return rec


def outcome(rec):
    return SHORT.get(rec["verdict"], rec["verdict"])


def scan_main(args):
    """near_null.py scan SPEC N LO HI NP OUT [PROCS]: NP runs on a uniform p grid, PROCS at a time, then the changes of
    outcome"""
    from concurrent.futures import ThreadPoolExecutor
    spec, N, lo, hi, npts, out = args[0], int(args[1]), float(args[2]), float(args[3]), int(args[4]), args[5]
    procs = int(args[6]) if len(args) > 6 else 6
    mk = Maker(spec)
    ps = np.linspace(lo, hi, npts)
    with ThreadPoolExecutor(procs) as ex:
        recs = list(ex.map(lambda p: one_run(mk, float(p), N, out, os.path.dirname(out) + "/work"), ps))
    seq = [outcome(r) for r in recs]
    print(" ".join("%g:%s" % (r["p"], o) for r, o in zip(recs, seq)))
    print("changes", sum(a != b for a, b in zip(seq, seq[1:])))


def tune_main(args):
    """near_null.py tune SPEC N LO HI TOL OUT [PROCS]: k-section on p between two runs with different outcomes"""
    spec, N, lo, hi, tol, out = args[0], int(args[1]), float(args[2]), float(args[3]), float(args[4]), args[5]
    procs = int(args[6]) if len(args) > 6 else 6
    mk = Maker(spec)

    def f(p):
        rec = one_run(mk, p, N, out, os.path.dirname(out) + "/work")
        print("%.17g %s u=%.6f z=%d" % (p, rec["verdict"], rec["u"], len(rec["zeros"])), flush=True)
        return outcome(rec)

    r = ksect(f, lo, hi, procs, tol, 60, log=lambda a, b: print("bracket %.17g %.17g" % (a, b), flush=True))
    print("final %.17g %.17g" % (r[0], r[1]))


def dispcheck_main(args):
    """near_null.py dispcheck OUT.jsonl SPEC N DISP P...: reruns the strengths P with the dispersal fraction DISP (0.1 in every
    scan) and prints the verdict and the end u of each; a dispersal that is a lull before a later collapse shows as a black hole"""
    from concurrent.futures import ThreadPoolExecutor
    out, spec, N, disp = args[0], args[1], int(args[2]), float(args[3])
    mk = Maker(spec)
    ps = [float(a) for a in args[4:]]
    with ThreadPoolExecutor(3) as ex:
        for p, rec in zip(ps, ex.map(lambda q: one_run(mk, q, N, out, os.path.dirname(out) + "/work", disp=disp), ps)):
            print("%s N %d p %.12g disp %g: %s u=%.5f zeros %d" % (spec, N, p, disp, rec["verdict"], rec["u"], len(rec["zeros"])), flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    mut = None
    for a in list(args):
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
            args.remove(a)
    if args[:1] == ["eqs"]:
        ok = check_eqs(mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    if args[:1] == ["cone"]:
        cone_main(args[1:])
        sys.exit(0)
    if args[:1] == ["selftest"]:
        ok = selftest(mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    if args[:1] == ["score"]:
        ok = score_free(args[1:], mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    if args[:1] == ["cres"]:
        sys.exit(0 if cres_main(args[1:], mut) else 1)
    if args[:1] == ["dispcheck"]:
        dispcheck_main(args[1:])
        sys.exit(0)
    if args[:1] == ["table"]:
        table_main(args[1:])
        sys.exit(0)
    if args[:1] == ["summary"]:
        summary_main(args[1:])
        sys.exit(0)
    if args[:1] == ["val"]:
        val_main(args[1:])
        sys.exit(0)
    if args[:1] == ["scan"]:
        scan_main(args[1:])
        sys.exit(0)
    if args[:1] == ["tune"]:
        tune_main(args[1:])
        sys.exit(0)
    if args[:1] == ["base"]:
        base_main(args[1:])
        sys.exit(0)
    print(__doc__)
    sys.exit(2)
