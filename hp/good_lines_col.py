#!/usr/bin/env python3
"""The closed lines of hp/good_lines.py, found again by periodic collocation and Newton instead of marching and bisection (#1326).

    python3 good_lines_col.py planted OUT.npz                          a made field whose lines and lambda are known exactly
    python3 good_lines_col.py solve FIELD.npz [--against=LINES.npz]    FIELD.npz as good_lines.py's; LINES.npz from its check --lines
        [--exact] [--x0=N] [--points=N] [--bar=1e-3] [--mutate=sign|half|coarse]
    python3 good_lines_col.py field STATE.npz FIELD.npz                good_lines.py read on one thread; a form S state is converted (hp's kernel)
    python3 good_lines_col.py fine FIELD.npz OUT.npz                   the same field on a ten times finer x grid (cubic spline)
    python3 good_lines_col.py nyquist FIELD.npz [--bar=1e-12]          good_lines.py's theta refinement against c at its own angles, exit 1 if above the bar

A line is x(theta) of period pi (c's period) with omega x_theta = x - lam c(theta, x) and x(0) = x0; the unknowns are x at N
equal angles and lam. N is odd, so the Fourier derivative has no hidden mode. c is Fourier-interpolated in theta and
cubic-spline interpolated in x (good_lines.py: linear in x). The derivative in x0 of each solution gives y = dx/dx0, which
is positive everywhere exactly when neighboring lines do not touch. Exit 1 if a line fails, if y <= 0, or if a comparison
is above its bar.

planted: omega = 2, lines x = s h0(theta), h0 = 1 + 0.1 cos 2 theta + 0.01 cos 10 theta, lam(s) = s + 0.2 sin(2 pi s), not monotone in s. --exact compares
with these.

The runs of notes/GOOD_LINES_REVIEW.md, from hp/, with $R a clone of choptuik-large-d-raw; the number is the exit code of the
line's last command:

    python3 good_lines_col.py planted /tmp/planted.npz && python3 good_lines.py check /tmp/planted.npz --lines=/tmp/planted_lines.npz   # 0
    python3 good_lines_col.py solve /tmp/planted.npz --exact --against=/tmp/planted_lines.npz           # 0; with --mutate=coarse: 1
    python3 good_lines.py made /tmp/patch.npz && python3 good_lines.py check /tmp/patch.npz --lines=/tmp/patch_lines.npz               # 0
    python3 good_lines_col.py solve /tmp/patch.npz --against=/tmp/patch_lines.npz             # 0; with --mutate=half or --mutate=sign: 1
    python3 good_lines.py made /tmp/closed.npz --closed && python3 good_lines.py check /tmp/closed.npz --lines=/tmp/closed_lines.npz   # 1
    python3 good_lines_col.py solve /tmp/closed.npz --against=/tmp/closed_lines.npz                                                    # 1
    python3 good_lines_col.py field $R/I1326-dh370/scan/full/lift/M64_knone_D7.5_d5/jump_s_D7.5000.npz /tmp/second.npz                 # 0
    python3 good_lines_col.py field $R/I1231-macm3e/states/lift1231e_D7.5000_M96.npz /tmp/first.npz                                    # 0
    python3 good_lines_col.py fine /tmp/patch.npz /tmp/patch_fine.npz                                   # 0; then check and solve as above
    python3 good_lines_col.py nyquist /tmp/second.npz                                                                                  # 1
"""
import os
import sys
import tempfile

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
W = 2.0                                             # the planted field's omega


def plam(s): return s + 0.2 * np.sin(2 * np.pi * s)


def ph0(th): return 1 + 0.1 * np.cos(2 * th) + 0.01 * np.cos(10 * th)


def planted():
    M, xi = 64, np.linspace(0.02, 1, 300)
    th = np.pi * np.arange(M) / M
    s = xi[:, None] / ph0(th)
    c = s * (ph0(th) + W * (0.2 * np.sin(2 * th) + 0.1 * np.sin(10 * th))) / plam(s)
    np.savez(args[1], xi=xi, c=c, h=np.zeros(M), valley=[0, 0], omega=W, M=M, D="planted")
    return 0


def at_angles(a, th):
    """rows of a, sampled at pi n/M, at the angles th; the highest mode is taken as its cosine"""
    M = a.shape[1]
    f = np.fft.rfft(a, axis=1) / M
    f[:, 1:] *= 2
    if M % 2 == 0:
        f[:, -1] = f[:, -1].real / 2
    return (f @ np.exp(2j * np.outer(np.arange(f.shape[1]), th))).real


class Field:
    def __init__(self, path, th, shift=0.0):
        f = np.load(path)
        self.w, self.xi, self.D = float(f["omega"]), f["xi"], str(f["D"])
        (b0, b1), h = f["valley"], f["h"]
        s = np.clip((self.xi - b0) / (b1 - b0), 0, 1) if b1 > b0 else 0 * self.xi
        X = self.xi[:, None] + np.outer(16 * s ** 2 * (1 - s) ** 2, h)
        Xa, ca = at_angles(X, th + shift), at_angles(f["c"], th + shift)
        self.lo, self.hi = Xa[0].max(), Xa[-1].min()
        self.s = [CubicSpline(Xa[:, i], ca[:, i]) for i in range(len(th))]
        self.ds = [s.derivative() for s in self.s]

    def c(self, x): return np.array([s(v) for s, v in zip(self.s, x)])

    def cx(self, x): return np.array([s(v) for s, v in zip(self.ds, x)])


def diffmat(N):
    """d/dtheta on N (odd) equal angles of [0, pi)"""
    d = np.subtract.outer(np.arange(N), np.arange(N))
    with np.errstate(divide="ignore"):
        D = (-1.0) ** d / np.sin(np.pi * d / N)
    np.fill_diagonal(D, 0)
    return D


def newton(F, D, x0, x, lam, sign):
    """x and lam, y = dx/dx0, the residual"""
    N, w = len(x), F.w

    def res(x, lam): return np.r_[w * D @ x - x + sign * lam * F.c(x), x[0] - x0]

    def jac(x, lam):
        J = np.zeros((N + 1, N + 1))
        J[:N, :N] = w * D - np.eye(N) + np.diag(sign * lam * F.cx(x))
        J[:N, N] = sign * F.c(x)
        J[N, 0] = 1
        return J

    r = res(x, lam)
    for _ in range(60):
        if np.abs(r).max() < 1e-13:
            break
        d = np.linalg.solve(jac(x, lam), -r)
        for t in 0.5 ** np.arange(12):
            x1, lam1 = x + t * d[:N], lam + t * d[N]
            if F.lo < x1.min() and x1.max() < F.hi:
                r1 = res(x1, lam1)
                if np.abs(r1).max() < np.abs(r).max():
                    x, lam, r = x1, lam1, r1
                    break
        else:
            break
    y = np.linalg.solve(jac(x, lam), np.r_[np.zeros(N), 1.0])[:N]
    return x, lam, y, np.abs(r).max()


def ray(path, F0, x0, shift):
    """an ingoing ray's x after one period of c from x0, with scipy's integrator on the same spline"""
    cache = {}

    def g(t, x):
        if t not in cache:
            cache[t] = Field(path, np.array([t]), shift).s[0]
        return (x - cache[t](np.clip(x, F0.lo, F0.hi))) / F0.w

    def left(t, x): return x[0] - F0.lo
    left.terminal = True
    r = solve_ivp(g, (0, np.pi), [x0], rtol=1e-9, atol=1e-12, events=left)
    return 0.0 if r.status == 1 else r.y[0, -1]


def field():
    src, out = os.path.abspath(args[1]), os.path.abspath(args[2])
    sys.argv = ["tilt_span.py", "none", "--threads=1"]
    import tilt_span  # noqa: F401
    from form_s import s_to_a
    from hpkernel.driver import save
    from octo_corrector import load_o
    z8, m = load_o(src)
    with tempfile.TemporaryDirectory() as tmp:
        if m.get("form") == "S":                                     # form A by the pointwise map, no Newton
            M, nodes = int(m["M"]), [float(v) for v in m["nodes"]]
            z = s_to_a(np.asarray(z8[0], float) + np.asarray(z8[1], float), float(m["D_str"]), M, len(nodes), nodes)
            src = os.path.join(tmp, "a.npz")
            save(src, z, np.zeros_like(z), dict(D=float(m["D_str"]), D_str=m["D_str"], M=M, nodes=nodes, kt=36, kc=int(m["kc"]), ks=int(m["ks"])))
        sys.argv = ["good_lines.py", "read", src, out]
        import good_lines
        return good_lines.read()


def fine():
    f = dict(np.load(args[1]))
    xi = np.linspace(f["xi"][0], f["xi"][-1], 10 * (len(f["xi"]) - 1) + 1)
    f["c"], f["xi"] = CubicSpline(f["xi"], f["c"])(xi), xi
    np.savez(args[2], **f)
    return 0


def nyquist():
    f = np.load(args[1])
    M, c = int(f["M"]), f["c"]
    N, bar = 4 * M, float(kw.get("bar", 1e-12))
    worst = []
    for half in (False, True):
        a = np.fft.rfft(c, axis=1)
        if half:
            a[:, M // 2] /= 2
        got = np.fft.irfft(np.pad(a, ((0, 0), (0, N // 2 - M // 2))), N, axis=1) * N / M
        worst.append(np.abs(got[:, ::4] - c).max())
    print(f"D {f['D']}, M {M}: largest |refined - data| at the data angles {worst[0]:.2e} as good_lines.py has it, {worst[1]:.2e} with mode M/2 halved; "
          f"that mode's largest amplitude {np.abs(np.fft.rfft(c, axis=1)[:, M // 2]).max() / M:.2e}")
    return 0 if worst[0] <= bar else 1


def solve():
    mut = kw.get("mutate")
    path = args[1]
    M = int(np.load(path)["M"])
    N = 9 if mut == "coarse" else int(kw.get("points", 2 * M + 1))
    th = np.pi * np.arange(N) / N
    shift = np.pi / 2 if mut == "half" else 0.0
    F, D, sign = Field(path, th, shift), diffmat(N), -1.0 if mut == "sign" else 1.0
    ref = np.load(kw["against"]) if "against" in kw else None
    n = int(kw.get("x0", 24))
    if ref is None:
        x0s = np.linspace(1.35 * F.xi[0], 0.8 * F.xi[-1], n)
    else:
        pick = np.unique(np.linspace(0, ref["x"].shape[1] - 1, n).round().astype(int))
        x0s = ref["x"][0, pick]
    lams, ys, xs, res, x, lam = [], [], [], [], None, None
    for i, x0 in enumerate(x0s):
        guess = np.full(N, x0) if x is None else x * x0 / x[0]
        lg = x0 / F.c(np.full(N, x0)).mean() if lam is None else lam
        guess = np.clip(guess, F.lo * 1.001, F.hi * 0.999)
        x, lam, y, r = newton(F, D, x0, guess, lg, sign)
        xs.append(x); lams.append(lam); ys.append(y); res.append(r)
    xs, lams, ys = np.array(xs), np.array(lams), np.array(ys)
    fineth = np.pi * np.arange(8 * N) / (8 * N)
    xf, dxf = at_angles(xs, fineth), at_angles(xs @ D.T, fineth)
    Ff = Field(path, fineth, shift)
    cf = np.array([Ff.c(v) for v in xf])
    slow = (cf - xf + F.w * dxf) / cf
    inside = (lams > 0) & (lams < 1)
    rays = np.array([ray(path, Field(path, th[:1], shift), x0, shift) < x0 for x0 in x0s[:: max(1, len(x0s) // 6)]])
    print(f"D {F.D}: {len(x0s)} lines at {N} angles, x0 {x0s[0]:.3f} to {x0s[-1]:.3f}; largest residual {max(res):.1e}")
    print(f"lam {lams.min():.4f} to {lams.max():.4f}, {'rising' if (np.diff(lams) > 0).all() else 'NOT monotone'} in x0; least y = dx/dx0 {ys.min():.4f}")
    print(f"least (c - x + omega x_theta)/c between the angles {slow.min():.4f}; largest |it - (1 - lam)| {np.abs(slow - (1 - lams[:, None])).max():.1e}")
    print(f"ingoing ray falls after one period from {rays.sum()} of {len(rays)} starts tried; lam < 1 on {inside[:: max(1, len(x0s) // 6)].sum()}")
    ok = max(res) < 1e-10 and inside.all() and ys.min() > 0 and slow.min() > 0 and (rays == inside[:: max(1, len(x0s) // 6)]).all()
    if ref is not None:
        rth, rx, rl = ref["theta"], ref["x"][:, pick], ref["lam"][pick]
        mine = at_angles(xs, rth).T
        dl, dx = np.abs(lams - rl).max(), (np.abs(mine - rx) / rx[0]).max()
        bar = float(kw.get("bar", 1e-3))
        print(f"against {kw['against'].rsplit('/', 1)[-1]}: largest |lam difference| {dl:.2e}, largest |x difference|/x0 {dx:.2e} (bar {bar:g})")
        ok = ok and dl < bar and dx < bar
    if "exact" in kw:
        s = x0s / ph0(0.0)
        dl, dx = np.abs(lams - plam(s)).max(), (np.abs(xs - np.outer(s, ph0(th))) / x0s[:, None]).max()
        bar = float(kw.get("bar", 1e-6))
        print(f"against the planted lines: largest |lam error| {dl:.2e}, largest |x error|/x0 {dx:.2e} (bar {bar:g})")
        ok = ok and dl < bar and dx < bar
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(dict(planted=planted, solve=solve, field=field, fine=fine, nyquist=nyquist)[args[0]]())
