"""one_strength.py: which echoing solution a collapse ends on when only one strength is tuned (#1331; notes/WHICH_SOLUTION.md).

    one_strength.py ray  BASE LO HI --in=DIR --out=DIR     (edge on the light ray from R1: bracket and the cone it leaves)
    one_strength.py fix  BASE LO HI --in=DIR --cone=FILE --out=DIR [--J=80 --c=.25 --d=.05 --floor=1]
                                                         (edge law fixed in advance: one bisection to the end)
    one_strength.py run  BASE P --in=DIR [--cone=FILE] ... (one run: its peaks and echo lengths)
    one_strength.py check [--mutate=floor|side|dt]         (exit 1 on a missed bar)

D = n + 2 = 12 (n = 10).  The collapse of a real massless scalar field on one polynomial grid x = r/s(u) in [0, 1]:
F(tau, x) = phi, F_tau = s phid + (w - b x) F_x, ds/du = -b, dtau = du/s, delta = -2 int r phi_r^2,
w = (n - 1)/2 int_0^1 t^(n - 2) e(x t) dt with e = exp(-delta), g = 2 w/e, s phid = (n/2) int_0^1 t^(n/2 - 1) (w F_x)(x t) dt.
The edge x = 1 is a characteristic when b >= w(1): nothing enters there and no condition is set (Hernanz 2026, sect. 2.2
for D = 4: the anchor is an ingoing null ray).  With --floor=1 the edge speed is b = max(law, w(1)), so that holds at every step.
BASE is a file of rows `r phi S h` with a first line `# R1 value`; the data are phi + p S h on r <= s.
A run's side is the first peak of 1 - g outside [low, high] after the swings the data's own solution fills: above +1, below -1;
a run that ends in between has side 0.  The cone is (u, ln r_c, u*): the past light cone of the end point, traced backward
along the history of a run, and the edge follows (1 + d) times it."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

N = 10
CFG = dict(J=80, c=.25, d=.05, low=.052, high=.1, floor=0, q=.30283, end=30)
INDIR = ["."]


def bary(x, w, t):
    D = t[:, None] - x[None, :]
    hit = np.abs(D) < 1e-300
    D[hit] = 1
    Q = w / D
    L = Q / Q.sum(1, keepdims=True)
    r = hit.any(1)
    L[r] = hit[r]
    return L


class Grid:
    def __init__(s, J, n=N):
        s.J, s.n = J, n
        k = np.arange(J + 1)
        s.x = X = np.sin(np.pi * k / (2 * J)) ** 2
        s.w = (-1.0) ** k
        s.w[[0, -1]] *= .5
        D = np.zeros((J + 1, J + 1))
        for i in range(J + 1):
            for j in range(J + 1):
                if i != j:
                    D[i, j] = s.w[j] / s.w[i] / np.sin(np.pi * (i - j) / (2 * J)) / np.sin(np.pi * (i + j) / (2 * J))
            D[i, i] = -D[i].sum()
        s.D = D
        t, p = np.polynomial.legendre.leggauss(J + 12)
        t, p = (t + 1) / 2, p / 2

        def mean(m):
            return np.array([(p * t ** m) @ bary(X, s.w, X[i] * t) for i in range(J + 1)])
        s.A1, s.Aw, s.Ap = mean(1), mean(n - 2), mean(n // 2 - 1)

    def eval(s, F):
        Fx = s.D @ F
        e = np.exp(2 * s.x ** 2 * (s.A1 @ Fx ** 2))
        w = (s.n - 1) / 2 * (s.Aw @ e)
        return Fx, w, 2 * w / e, s.n / 2 * (s.Ap @ (w * Fx))


_GRIDS, _BASES = {}, {}


def grid(J):
    if J not in _GRIDS:
        _GRIDS[J] = Grid(J)
    return _GRIDS[J]


def base(name):
    if name not in _BASES:
        path = os.path.join(INDIR[0], name)
        R1 = float(next(l for l in open(path) if l.startswith("# R1")).split()[2])
        _BASES[name] = (np.loadtxt(path, comments="#").T, R1)
    return _BASES[name]


def at(B, v, t):
    r = B[0]
    out = np.empty(len(t))
    for i, y in enumerate(t):
        a = min(max(np.searchsorted(r, y) - 6, 0), len(r) - 12)
        X = r[a:a + 12]
        L = np.array([np.prod([(y - X[m]) / (X[j] - X[m]) for m in range(12) if m != j]) for j in range(12)])
        out[i] = L @ v[a:a + 12]
    return out


def run(name, p, cfg=None, cone=None, keep=False):
    """one collapse; cone = (u, ln r_c, u*) or None (the edge is then the light ray from R1)"""
    cf = dict(CFG, **(cfg or {}))
    INDIR[0] = cf.get("in", INDIR[0])
    J, c, d, floor, end = cf["J"], cf["c"], cf["d"], cf["floor"], cf["end"]
    G = grid(J)
    B, R1 = base(name)
    m = 1 + d if cone is not None else 1.0
    s = R1 * m if cone is None else m * np.exp(cone[1][0])
    F = at(B, B[1], s * G.x) + p * at(B, B[2], s * G.x)
    row = bary(G.x, G.w, np.array([1 / m]))[0]
    inner = G.x <= 1 / m + 1e-9
    u = 0.0
    last = None
    zs, pk, peak, hist, slack = [], [], 0.0, [], 9.0
    n = 0
    dt = c * np.diff(G.x).min() * 4

    def target(u):
        return np.interp(u, cone[0], cone[1]) if u <= cone[0][-1] else cone[1][-1] + np.log((cone[2] - u) / (cone[2] - cone[0][-1]))

    def rhs(F, s, u):
        Fx, w, g, ph = G.eval(F)
        b = m * (row @ w) + (np.log(s / m) - target(u) if cone is not None else 0.0)
        if floor:
            b = max(b, w[-1])
        return ph + (w - b * G.x) * Fx, -b * s, w, g, b, Fx[0]

    with np.errstate(all="ignore"):
        while True:
            if cone is not None and u >= cone[2]:
                why = "past u*"
                break
            k1, s1, w, g, b, cen = rhs(F, s, u)
            o = (1 - g)[inner].max()
            cen = cen / s
            slack = min(slack, b - w[-1])
            if last and (cen < 0) != (last[1] < 0):
                zs.append(last[0] + (u - last[0]) * last[1] / (last[1] - cen))
                pk.append(peak)
                peak = 0.0
            peak = max(peak, o)
            last = (u, cen)
            if keep and n % 4 == 0:
                hist.append((u, s, w))
            if not o <= .4:
                pk.append(peak)
                why = "collapse" if o > .4 else "nan"
                break
            if len(zs) >= end:
                why = "end"
                break
            if len(zs) > 1 and pk[-1] < .02:
                why = "fade"
                break
            if n > 300000:
                why = "steps"
                break
            k2, s2, *_ = rhs(F + dt / 2 * k1, s + dt / 2 * s1, u)
            k3, s3, *_ = rhs(F + dt / 2 * k2, s + dt / 2 * s2, u)
            k4, s4, *_ = rhs(F + dt * k3, s + dt * s3, u)
            u += dt / 6 * (s + 4 * (s + dt / 2 * s1) + (s + dt * s3))
            F = F + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            s = s + dt / 6 * (s1 + 2 * s2 + 2 * s3 + s4)
            n += 1
    gaps = np.diff(zs)
    return dict(why=why, pk=pk[1:] if len(pk) > 1 else pk, per=[2 * np.log(x / y) for x, y in zip(gaps, gaps[1:])],
                zs=zs, slack=slack, hist=hist, n=n)


def trace(h, ulast, us, J):
    """the past light cone of (u*, 0) along the history h, from u = ulast back to 0"""
    G = grid(J)
    h = [x for x in h if x[0] <= ulast]
    U = np.array([x[0] for x in h])
    rc = np.empty(len(h))
    s = h[-1][1]
    r = min(.8 * s, (us - ulast) * float(np.interp(.8, G.x, h[-1][2])))
    rc[-1] = r

    def speed(i, r):
        return float(bary(G.x, G.w, np.array([min(r / h[i][1], 1.0)]))[0] @ h[i][2])
    for i in range(len(h) - 1, 0, -1):
        du = U[i] - U[i - 1]
        a = speed(i, r)
        r1 = r + du * a
        r = r + du / 2 * (a + speed(i - 1, r1))
        rc[i - 1] = r
    return U, np.log(rc), us


def side(r, cf=None):
    cf = dict(CFG, **(cf or {}))
    for x in r["pk"]:
        if not cf["low"] <= x <= cf["high"]:
            return 1 if x > cf["high"] else -1
    return 0


def say(r):
    return (f"{r['why']}, {len(r['pk'])} peaks, b - w(1) >= {r['slack']:.3f} | echo " + " ".join(f"{x:.4f}" for x in r["per"])
            + " | peaks " + " ".join(f"{x:.5f}" for x in r["pk"]))


def job(v):
    name, p, cfg, cone, keep = v
    return p, run(name, p, cfg, cone, keep)


def bisect(ex, name, lo, hi, sl, cfg, cone, tol, W):
    """4-section by W runs at a time until the bracket is tol wide or stops shrinking"""
    while hi - lo > tol:
        ps = [lo + (hi - lo) * (i + 1) / (W + 1) for i in range(W)]
        ss = [side(r, cfg) for _, r in ex.map(job, [(name, p, cfg, cone, False) for p in ps])]
        k = next((i for i, x in enumerate(ss) if x != sl), W)
        old = hi - lo
        lo, hi = (ps[k - 1] if k else lo), (ps[k] if k < W else hi)
        if hi - lo >= old:
            break
    return lo, hi


def pair(ex, name, a, b, cfg, cone):
    return [r for _, r in ex.map(job, [(name, a, cfg, cone, True), (name, b, cfg, cone, True)])]


def common(L, H, q):
    """crossings both ends share, and the end time aimed at from the last two"""
    z = [x for x, y in zip(L["zs"], H["zs"]) if abs(x - y) < 1e-3 * abs(x - L["zs"][0] + 1e-9)]
    return z, z[-1] + (z[-1] - z[-2]) * q / (1 - q)


def reopen(ex, name, mid, w, cfg, cone, limit=1e-2):
    """widen the bracket about mid by tens until its ends lie on different sides"""
    while True:
        L, H = pair(ex, name, mid - w, mid + w, cfg, cone)
        if side(L, cfg) * side(H, cfg) == -1:
            return mid - w, mid + w, L, H
        w *= 10
        if w > limit:
            return None


def save_cone(path, cone):
    json.dump(dict(u=list(map(float, cone[0])), lnr=list(map(float, cone[1])), us=float(cone[2])), open(path, "w"))


def load_cone(path):
    d = json.load(open(path))
    return np.array(d["u"]), np.array(d["lnr"]), d["us"]


def args(argv):
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--") and "=" in v)
    return kw, [v for v in argv if not v.startswith("--")]


def configure(kw):
    cfg = {}
    for k in ("J", "end", "floor"):
        if k in kw:
            cfg[k] = int(kw[k])
    for k in ("c", "d", "low", "high", "q"):
        if k in kw:
            cfg[k] = float(kw[k])
    if "in" in kw:
        INDIR[0] = cfg["in"] = kw["in"]
    return cfg


def main(argv):
    kw, A = args(argv)
    cfg = configure(kw)
    cmd, W = A[0], int(kw.get("procs", 3))
    cf = dict(CFG, **cfg)
    t0 = time.time()
    if cmd == "run":
        cone = load_cone(kw["cone"]) if "cone" in kw else None
        print(say(run(A[1], float(A[2]), cfg, cone)))
        return 0
    name, lo, hi = A[1], float(A[2]), float(A[3])
    if cmd == "ray":
        with ProcessPoolExecutor(W) as ex:
            L, H = pair(ex, name, lo, hi, cfg, None)
            if side(L, cfg) * side(H, cfg) != -1:
                print(f"no change of side: {say(L)}; {say(H)}")
                return 1
            lo, hi = bisect(ex, name, lo, hi, side(L, cfg), cfg, None, float(kw.get("tol", 1e-9)), W)
            L, H = pair(ex, name, lo, hi, cfg, None)
            z, us = common(L, H, cf["q"])
            cone = trace(H["hist"], z[-1], us, cf["J"])
            print(f"ray: p {lo!r} width {hi - lo:.1e} [{time.time() - t0:.0f} s]\n  lo {say(L)}\n  hi {say(H)}\n  cone aimed at u* {us:.9f}, "
                  f"r_c(0)/R1 {np.exp(cone[1][0]) / base(name)[1]:.6f}, {len(z)} common crossings", flush=True)
            os.makedirs(kw["out"], exist_ok=True)
            save_cone(os.path.join(kw["out"], f"cone_{name}"), cone)
        return 0
    if cmd == "fix":
        cone = load_cone(kw["cone"])
        with ProcessPoolExecutor(W) as ex:
            got = reopen(ex, name, (lo + hi) / 2, (hi - lo) / 2, cfg, cone)
            if got is None:
                print("fix: no change of side")
                return 1
            lo, hi, L, H = got
            lo, hi = bisect(ex, name, lo, hi, side(L, cfg), cfg, cone, float(kw.get("tol", 1e-18)), W)
            L, H = pair(ex, name, lo, hi, cfg, cone)
            print(f"fix J {cf['J']} c {cf['c']} d {cf['d']} floor {cf['floor']}: p {lo!r} width {hi - lo:.1e} [{time.time() - t0:.0f} s]\n"
                  f"  lo {say(L)}\n  hi {say(H)}", flush=True)
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
