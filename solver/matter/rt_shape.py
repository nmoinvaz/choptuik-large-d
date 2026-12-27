"""A mode of the RT shooting solver (solver/rt/shoot, `rtshoot modes`) as a perturbation of near_start.py's data.

    python3 rt_shape.py STATE.rts DATA.npz [VECTORS.bin] [--mode=0] [--out=SHAPE.npz] [--mutate=rate:L|sign|frame]
    python3 rt_shape.py measure CTRL.npz RUN.npz SHAPE.npz [OTHER.npz ...] [--angle=5] [--off=0.05]

    python3 rt_shape.py table DIR1 CTRL1 DIR2 --out=data/near_start_modes.csv
    python3 rt_shape.py check data/near_start_modes.csv [--mutate=control|expected|linear]

measure takes the image of one perturbed pass (RUN) less its control's, half a period later, and the shape at tau0, both
less their parts along the two symmetry directions, on x <= 1: F = <image, shape> / <shape, shape> against
-exp(lambda Delta / 2), the angle between the two, and the image's parts along the OTHER modes' shapes. It exits 1 when
the angle is --angle degrees or more, or F is off by more than --off.

In RT's null frame D^+- = +-d_t + mu (1 +- xi) d_xi the scalar fields of our form A are pointwise algebraic:
p = r D^+ phi / D^+ r = w4+ / (sqrt2 P), m = w4- / (sqrt2 M), P = mu / xi - w2+, M = mu / xi - w2-, and a polar slice
is the integral curve of grad r = P D^- + M D^+, along which d ln r = 2 P M dxi / (mu (P (1 - xi) + M (1 + xi))).
x = r / r(xi = 1) on it. The slice's time t at the centre is the one unknown, fitted to DATA's p and m (near_start.py
data: exact[0]). The mode adds e^(rate t) f(t, xi) to the state; its p and m at fixed x are the shape. Which slice and
which unit of length are chosen changes the shape by the two symmetry directions only, which the angle test takes out.
"""
import csv
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rt"))
from rt_shoot import fourier, read          # noqa: E402
from rt_shoot_check import Eqs, unpack_z    # noqa: E402

X_TOP, DEG, CUT = 1.25, 24, (1.1, 1.25)
XI_TOP = 1.3


class Mode(Eqs):
    """the equations linearised about y, every d/dt of the perturbation gaining + rate"""

    def __init__(self, D, mu, M, rate):
        super().__init__(D, mu, M)
        self.rate = rate

    def lin(self, x, y, dy):
        h = 1e-2
        a, b = self.rhs(x, (y + h * dy).ravel()), self.rhs(x, (y - h * dy).ravel())
        out = ((a - b) / (2 * h)).reshape(7, self.M)
        for i in (1, 3, 5):
            out[i] += self.rate * dy[i] / (self.mu * (1 - x))
            out[i + 1] -= self.rate * dy[i + 1] / (self.mu * (1 + x))
        return out

    def both(self, x, u):
        y, dy = u.reshape(2, 7, self.M)
        return np.concatenate([self.rhs(x, y.ravel()), self.lin(x, y, dy).ravel()])

    def linear_rows(self, f, df, end, k):
        """order k of the rows linearised about f, for perturbations df (same shape as f or broadcasting with it)"""
        h = 1e-2
        hi = np.array(self.series_rows(f + h * df, end))
        lo = np.array(self.series_rows(f - h * df, end))
        out = (hi - lo) / (2 * h)
        sh = lambda a: np.concatenate([np.zeros_like(a[:1]), a[:-1]])
        X = sh if end == 0 else (lambda a: a - sh(a))
        for n, i in enumerate((1, 3, 5)):
            out[1 + 2 * n] += self.rate * X(np.broadcast_to(df[i + 1], out.shape[1:]))
            out[2 + 2 * n] -= self.rate * X(np.broadcast_to(df[i], out.shape[1:]))
        return out[:, k]

    def centre_mode(self, d, dd, x1):
        """the background's and the mode's Taylor coefficients about xi = 0"""
        M = self.M
        _, f = self.centre(d, x1)
        K = f.shape[1] - 1
        df = np.zeros_like(f)
        for i in range(3):
            df[1 + 2 * i, 0, 0], df[2 + 2 * i, 0, 0] = dd[i] / 2, -dd[i] / 2
        for k in range(1, K + 1):
            fk, dk = f[:, :k + 1], df[:, :k + 1]
            base = self.linear_rows(fk, dk, 0, k)[:, 0]
            g = np.zeros((7, k + 1, 7, M))
            for j in range(7):
                g[j, k, j] = 1.0
            A = np.array(self.series_rows(g, 0))[:, k]
            df[:, k, 0] = np.linalg.solve(A.transpose(2, 0, 1), -base.T[..., None])[..., 0].T
        return f[:, :, 0], df[:, :, 0]

    def cone_mode(self, e, de, x1):
        """the same about xi = 1, in h = 1 - xi"""
        M = self.M
        _, f = self.cone(e, x1)
        K = f.shape[1] - 2
        df = np.zeros_like(f)
        df[1, 0, 0], df[2, 0, 0], df[4, 0, 0], df[6, 0, 0] = de

        def unknowns(k):
            return [(0 if k == 0 else 1, k), (3, k), (5, k), (0, k + 1), (2, k + 1), (4, k + 1), (6, k + 1)]

        def matrix(k):
            A = np.zeros((7 * M, 7 * M))
            for u, (j, o) in enumerate(unknowns(k)):
                g = np.zeros((7, k + 2, M, M))
                g[j, o] = np.eye(M)
                base = np.zeros((7, k + 2, M, M))
                base[:, 0] = f[:, 0]
                A[:, u * M:(u + 1) * M] = self.linear_rows(base, g, 1, k).transpose(0, 2, 1).reshape(7 * M, M)
            return A
        A1 = A2 = None
        for k in range(K + 1):
            fk, dk = f[:, :k + 2], df[:, :k + 2]
            base = self.linear_rows(fk, dk, 1, k)[:, 0]
            if k == 0:
                A = matrix(0)
            elif k == 1:
                A1, A2 = matrix(1), matrix(2)
                A = A1
            else:
                A = A1 + (k - 1) * (A2 - A1)
            dz = np.linalg.solve(A, -base.ravel()).reshape(7, M)
            for u, (j, o) in enumerate(unknowns(k)):
                df[j, o, 0] += dz[u]
        return f[:, :-1, 0], df[:, :-1, 0]


class Solution:
    """y(xi) and, with a vector, dy(xi): arrays (2, 7, M)"""

    def __init__(self, state, vectors=None, mode=0, mutate=None):
        h, parts = read(state)
        z = parts.sum(axis=0)
        self.D, self.M, self.nodes = h["D"], h["M"], list(h["nodes"])
        cen, st, cone, mu = unpack_z(h, parts)
        self.mu = float(mu)
        M = self.M
        self.delta = 4 * np.pi * self.mu + 2 * np.pi * z[M:2 * M].mean()
        v, rate = np.zeros(len(z) - 1), 0.0
        if vectors:
            k, n = np.fromfile(vectors, "<u8", 2)
            assert n == len(z) - 1, (n, len(z) - 1)
            w = np.fromfile(vectors, "<f8", offset=16).reshape(k, 2 + 2 * n)[mode]
            assert abs(w[1]) < 1e-12 and np.abs(w[2 + n:]).max() < 1e-9 * np.abs(w[2:2 + n]).max(), "a complex mode"
            rate, v = float(w[0]), w[2:2 + n].copy()
        self.rate, self.lam = rate, 4 * np.pi * rate / self.delta
        if mutate and mutate.startswith("rate:"):       # the shape of the right vector continued at a wrong rate
            rate = float(mutate[5:]) * self.delta / (4 * np.pi)
        q = Mode(self.D, self.mu, M, rate)
        dcen, dst, dcone, _ = unpack_z(h, np.r_[v, 0.0][None])
        self.centre = q.centre_mode(cen, dcen, self.nodes[0])
        self.cone = q.cone_mode(cone, dcone, self.nodes[-1])
        self.parts, self.jump = [], 0.0
        for i in range(len(self.nodes) - 1):
            a, b = self.nodes[i], self.nodes[i + 1]
            s = solve_ivp(q.both, (a, b), np.concatenate([st[i].ravel(), dst[i].ravel()]), method="DOP853",
                          rtol=1e-12, atol=1e-13, dense_output=True)
            assert s.success, s.message
            end = s.y[:, -1].reshape(2, 7, M)
            for j, want in enumerate((st[i + 1], dst[i + 1])):
                self.jump = max(self.jump, float(np.abs(end[j] - want).max() / max(1.0, np.abs(want).max())))
            self.parts.append(s.sol)
        # the series' ends against the nodes they reach
        for f, x, node in ((self.centre, self.nodes[0], 0), (self.cone, 1 - self.nodes[-1], -1)):
            for j, want in enumerate((st[node], dst[node])):
                got = np.polynomial.polynomial.polyval(x, f[j].transpose(1, 0, 2))
                self.jump = max(self.jump, float(np.abs(got - want).max() / max(1.0, np.abs(want).max())))

    def __call__(self, xi):
        if xi <= self.nodes[0]:
            return np.array([(f * xi ** np.arange(f.shape[1])[None, :, None]).sum(axis=1) for f in self.centre])
        if xi >= self.nodes[-1]:
            return np.array([(f * (1 - xi) ** np.arange(f.shape[1])[None, :, None]).sum(axis=1) for f in self.cone])
        i = int(np.searchsorted(self.nodes, xi, side="right")) - 1
        return self.parts[i](xi).reshape(2, 7, self.M)


def at(y, t, rate, t0):
    """(y, dy) rows at the time t: values (7,), the perturbation's (7,)"""
    out = np.empty((2, 7))
    for j in range(2):
        out[j, :5] = fourier(y[j, :5].T, [t], False)[0]
        out[j, 5:] = fourier(y[j, 5:].T, [t], True)[0]
    out[1] *= np.exp(rate * (t - t0))
    return out


def slice_(S, t_c, eps, xi_top=XI_TOP, mutate=None):
    """the polar slice from the centre at t_c of the state y + eps dy: xi, ln r, p, m"""
    mu, rate = S.mu, S.rate
    cache = {}

    def fields_(xi, t):
        key = (xi, t)
        if key not in cache:
            y = cache.get(("y", xi))
            if y is None:
                y = cache[("y", xi)] = S(xi)
            v = at(y, t, rate, t_c)
            cache[key] = v[0] + eps * v[1]
        return cache[key]

    def rhs(xi, u):
        t = u[0]
        v = fields_(xi, t)
        if xi == 0.0:
            return [0.0, -(v[1] + v[2]) / (2 * mu)]
        a, b = mu - xi * v[1], mu - xi * v[2]
        den = mu * (a * (1 - xi) + b * (1 + xi))
        return [(b - a) / den, (2 * a * b / den - 1) / xi]

    xs = np.concatenate([np.linspace(0, 0.1, 21), np.linspace(0.1, 1.0, 181)[1:], np.linspace(1.0, xi_top, 61)[1:]])
    s = solve_ivp(rhs, (0, xi_top), [t_c, 0.0], method="DOP853", rtol=1e-12, atol=1e-13, t_eval=xs)
    assert s.success, s.message
    t, g = s.y
    p, m = np.zeros(len(xs)), np.zeros(len(xs))
    for i, xi in enumerate(xs[1:], 1):
        v = fields_(float(xi), float(t[i]))
        w2 = (0.0, 0.0) if mutate == "frame" else (v[1], v[2])     # frame: D r / r taken as mu / xi
        p[i] = xi * v[5] / (np.sqrt(2) * (mu - xi * w2[0]))
        m[i] = xi * v[6] / (np.sqrt(2) * (mu - xi * w2[1]))
    lnr = np.full(len(xs), -np.inf)
    lnr[1:] = g[1:] + np.log(xs[1:])
    lnr -= lnr[np.argmin(np.abs(xs - 1.0))]
    return xs, np.exp(lnr), p, m


def on(x, xs, xr, p, m):
    """p and m at the x of the data, by a spline in x (p, m vanish at the centre)"""
    from scipy.interpolate import make_interp_spline
    assert np.all(np.diff(xr) > 0), "x is not monotonic along the slice"
    assert xr[-1] >= x[-1], f"the slice ends at x = {xr[-1]:.3f}"
    return [make_interp_spline(xr, v, k=5)(x) for v in (p, m)]


def fit_time(S, x, truth, mutate=None):
    """t_c at which the slice's p, m are the data's"""
    from scipy.optimize import least_squares
    near = x <= 1.0

    def res(a):
        xs, xr, p, m = slice_(S, float(a[0]), 0.0, mutate=mutate)
        P, Mm = on(x[near], xs, xr, p, m)
        return np.concatenate([P - truth[0][near], Mm - truth[1][near]])
    scan = np.linspace(0, 4 * np.pi, 33)[:-1]
    size = [float(np.abs(res([t])).max()) for t in scan]
    best = least_squares(res, [scan[int(np.argmin(size))]], xtol=1e-14, ftol=1e-14)
    return float(best.x[0]), float(np.abs(res(best.x)).max() / np.abs(np.concatenate(truth)).max())


def measure(pos, kw):
    import near_start as ns
    C, A = ns.load_run(np, pos[0]), ns.load_run(np, pos[1])
    x = np.arange(ns.N_X + 1) / ns.N_X1
    n = ns.N_X1 + 1
    shapes = [np.load(f) for f in pos[2:]]
    V = [ns.projected(np, ns.series(np, z, x), C["exact"][0])[:, :n].ravel() for z in shapes]
    d = ns.fields(np, (A["samples"][8] - C["samples"][8])[:2]) / A["meta"]["eps"]
    d = np.where(np.isfinite(d), d, 0.0)
    W = ns.projected(np, d, C["exact"][8])[:, :n].ravel()
    v = V[0]
    F = float(W @ v / (v @ v))
    cos = float(abs(W @ v) / np.sqrt((W @ W) * (v @ v)))
    angle = float(np.degrees(np.arccos(min(1.0, cos))))
    lam = json.loads(str(shapes[0]["meta"]))["lam"]
    want = -float(np.exp(lam * C["meta"]["delta"] / 2))
    off = F / want - 1
    # the image in all the given modes' shapes at once
    c = np.linalg.lstsq(np.array(V).T, W, rcond=None)[0]
    part = [float(abs(c[i]) * np.linalg.norm(V[i]) / np.linalg.norm(W)) for i in range(len(V))]
    rest = float(np.linalg.norm(W - np.array(V).T @ c) / np.linalg.norm(W))
    ok = angle < float(kw.get("angle", 5)) and abs(off) <= float(kw.get("off", 0.05))
    out = dict(run=os.path.basename(pos[1]), cells=C["meta"]["cells"], eps=A["meta"]["eps"], lam=lam, expected=want, F=F,
               off=off, angle_deg=angle, largest_image=float(np.abs(W).max()) * A["meta"]["eps"],
               shape_parts=part, rest=rest, passed=ok)
    return out


def image(path, ctrl):
    """(p, m) of a pass's image per unit amplitude, x <= 1"""
    import near_start as ns
    C, A = ns.load_run(np, ctrl), ns.load_run(np, path)
    return ns.fields(np, (A["samples"][8] - C["samples"][8])[:2])[:, :ns.N_X1 + 1] / A["meta"]["eps"]


# name, solution, mode, cells, the accept bar's |F - expected| / |expected|; the controls must fail
ROWS = [("m", 1, 1, c, 0.02) for c in (4096, 8192)] + [(f"m{k}", 2, k, c, 0.05) for k in (1, 2, 3) for c in (4096, 8192)]
CONTROLS = [("rate", 2, 2, 4096, 0.05), ("sign", 2, 2, 4096, 0.05)]


def table(pos, kw):
    """the CSV of all the passes: rt_shape.py table DIR1 CTRL1 DIR2 --out=CSV. DIR1 holds solution 1's passes m_N and
    m10_N and its shape.npz, CTRL1 its ctrlpw_N; DIR2 solution 2's, with shape_m1..3, shape_rate and shape_sign"""
    dir1, ctrl1, dir2 = pos
    head = ["run", "solution", "mode", "control", "cells", "lambda", "eps", "expected", "F", "off", "angle_deg",
            "part_m1", "part_m2", "part_m3", "rest", "largest_image", "linearity"]
    rows = []
    for name, sol, mode, cells, bar in ROWS + CONTROLS:
        folder = dir1 if sol == 1 else dir2
        ctrl = os.path.join(ctrl1 if sol == 1 else dir2, f"ctrlpw_{cells}.npz")
        run = os.path.join(folder, f"{name}_{cells}.npz")
        if sol == 1:
            shapes = [os.path.join(folder, "shape.npz")]
        else:
            mine = os.path.join(folder, f"shape_{name}.npz")
            shapes = [mine] + [os.path.join(folder, f"shape_m{k}.npz") for k in (1, 2, 3) if k != mode]
        o = measure([ctrl, run] + shapes, {})
        parts = dict(zip([mode] + [k for k in (1, 2, 3) if k != mode], o["shape_parts"])) if sol == 2 else {}
        big = os.path.join(folder, f"{name}10_{cells}.npz")
        lin = ""
        if os.path.exists(big):
            a, b = image(run, ctrl), image(big, ctrl)
            lin = float(np.abs(a - b).max() / np.abs(a).max())
        control = 0 if name.startswith("m") else 1
        rows.append([f"{name}_{cells}", sol, mode, control, cells, o["lam"], o["eps"], o["expected"], o["F"], o["off"],
                     o["angle_deg"], parts.get(1, ""), parts.get(2, ""), parts.get(3, ""), o["rest"],
                     o["largest_image"], lin])
    with open(kw["out"], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.10g}" if isinstance(v, float) else v for v in r] for r in rows])
    print(f"{len(rows)} rows in {kw['out']}")
    return 0


def check(pos, kw):
    """the accept bars on the CSV: every mode's angle under 5 degrees and F within its bar (2 % for the pilot, 5 % for
    solution 2), every control over 5 degrees, every linearity difference under 1e-5. --mutate=control holds a control to
    a mode's bar, mutate=expected takes F for another mode's, mutate=linear tightens the linearity bar to 1e-12; each
    must exit 1"""
    mutate = kw.get("mutate")
    bad = 0
    with open(pos[0], newline="") as f:
        rows = list(csv.DictReader(f))
    bars = {f"{n}_{c}": b for n, _, _, c, b in ROWS + CONTROLS}
    if sorted(bars) != sorted(r["run"] for r in rows):
        print("FAIL: the rows are not the runs expected")
        return 1
    for r in rows:
        control = r["control"] == "1" and not (mutate == "control" and r["run"] == "sign_4096")
        F, want, angle = float(r["F"]), float(r["expected"]), float(r["angle_deg"])
        if mutate == "expected" and r["run"] == "m2_4096":
            want *= 1.1
        if control:
            ok = angle >= 5.0
            print(f"{r['run']:10s} control: angle {angle:7.2f} deg, " + ("fails the angle test, as it must" if ok
                                                                       else "FAIL: it passes the angle test"))
        else:
            ok = angle < 5.0 and abs(F / want - 1) <= bars[r["run"]]
            print(f"{r['run']:10s} F {F:9.4f} of {want:9.4f} ({100 * (F / want - 1):+.2f} %), angle {angle:5.2f} deg "
                  + ("PASS" if ok else "FAIL"))
        if r["linearity"]:
            lin, top = float(r["linearity"]), 1e-12 if mutate == "linear" else 1e-5
            if lin > top:
                ok = False
                print(f"{r['run']:10s} FAIL: 10x the amplitude changes the image by {lin:.1e}, over {top:g}")
        bad += not ok
    print("passed" if not bad else f"FAIL: {bad} rows")
    return 1 if bad else 0


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if pos[:1] == ["measure"]:
        o = measure(pos[1:], kw)
        print(json.dumps(o))
        print(("PASS" if o["passed"] else "FAIL") + f": {o['run']}: F {o['F']:.4f} against {o['expected']:.4f} "
              f"({100 * o['off']:+.2f} %), angle {o['angle_deg']:.2f} deg")
        return 0 if o["passed"] else 1
    if pos[:1] == ["table"]:
        return table(pos[1:], kw)
    if pos[:1] == ["check"]:
        return check(pos[1:], kw)
    if len(pos) not in (2, 3):
        sys.exit(__doc__)
    mutate = kw.get("mutate")
    S = Solution(pos[0], pos[2] if len(pos) == 3 else None, int(kw.get("mode", 0)), mutate)
    Z = np.load(pos[1], allow_pickle=True)
    ex = Z["exact"][0, 0]
    from near_start import N_X, N_X1
    x = np.arange(N_X + 1) / N_X1
    truth = [ex[0], ex[1]]
    t_c, off = fit_time(S, x[x <= 1.0], [v[x <= 1.0] for v in truth], mutate)
    print(f"D {S.D:g} M {S.M} mu {S.mu:.12f} Delta {S.delta:.11f} rate {S.rate:.12f} lambda {S.lam:.10f}")
    print(f"  node mismatch of the state and mode {S.jump:.1e}; t at the centre {t_c:.10f}; p, m against the data {off:.1e}")
    if off > 1e-8:
        print("FAIL: the slice is not the data's")
        return 1
    if "out" not in kw:
        return 0
    eps = 1e-5 / max(1.0, float(np.abs(S(0.5)[1]).max()))
    d = []
    for sg in (1, -1):
        xs, xr, p, m = slice_(S, t_c, sg * eps)
        top = min(X_TOP, float(xr[-1]))
        d.append(np.array(on(x[x <= top], xs, xr, p, m)))
    dp, dm = (d[0] - d[1]) / (2 * eps)
    xx = x[:dp.size]
    Q, R = (dp + dm)[1:] / (2 * xx[1:] ** 2), (dp - dm)[1:] / (2 * xx[1:])
    if mutate == "sign":            # Pt's sign alone, so that the shape stays regular at the centre
        R = -R
    u = 2 * (xx[1:] / X_TOP) ** 2 - 1
    cheb = np.polynomial.chebyshev
    q, r = cheb.chebfit(u, Q, DEG), cheb.chebfit(u, R, DEG)
    res = [float(np.abs((cheb.chebval(u, c) - v) * xx[1:] ** k).max() / np.abs(v * xx[1:] ** k).max())
           for c, v, k in ((q, Q, 1), (r, R, 0))]
    norm = float(max(np.abs(dp[xx <= 1]).max(), np.abs(dm[xx <= 1]).max()))
    info = dict(x_max=X_TOP, cut=list(CUT), state=os.path.basename(pos[0]), lam=S.lam, t_c=t_c, data_off=off,
                jump=S.jump, fit_residual=res, x_reached=float(xx[-1]), mutate=mutate)
    np.savez(kw["out"], meta=json.dumps(info), q=q / norm, r=r / norm)
    print(f"  shape: fit residual {res[0]:.1e} {res[1]:.1e} to x = {xx[-1]:.3f}; written {kw['out']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
