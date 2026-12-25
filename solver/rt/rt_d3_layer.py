"""The layer at the centre of the branch toward D = 3 (issues #1195, #1328): fields between the nodes of a state, the shape of the
layer against eps, the size of each term of each row in it, and the identity int (s2 - s3) dxi = 2 mu ln(H1 / mu).

    python3 solver/rt/rt_d3_layer.py land  STATE.rts [STATE.rts ...]     [--mutate=coef|series|tol|node] (integrator vs the stored nodes)
    python3 solver/rt/rt_d3_layer.py shape OUT.csv STATE.rts ...         (the shape table, one row per field and eps)

A state holds, on M points t_j = 2 pi j / M, d_i(t, 0) (i = 2, 3, 4), then at each node W = eps w, s_2, d_2, s_3, d_3, s_4, d_4, then
omega_2^+, omega_2^-, omega_3^-, omega_4^- at xi = 1, then mu (rt_shoot.py). A file in the old form (`D hi lo`, w in the first field)
is converted (W = eps w, eps = sqrt(D - 3)). The rows are those of solver/rt/shoot/src/eqs.rs in W and eps
(solver/rt/rt_shoot_weqs_check.py); here they are written again in numpy, with the t-derivative spectral (periodic fields:
integer wavenumbers, Nyquist mode dropped; omega_4 antiperiodic: half-integers) and a Runge-Kutta step in xi (scipy DOP853) or
the series at the centre.
"""
import csv
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_shoot as rs

mut = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NAMES = ["W", "s2", "d2", "s3", "d3", "s4", "d4"]
LAND_TOL = 1e-8  # fixed before any run: max |integrated - stored| over t, relative to the field's max |.| at that node


def load(path):
    """dict: eps, mu, M, nodes, d0 (3, M), nodes' fields F (K, 7, M), tail (4, M); converts the old form (w, D)"""
    h, z = rs.read(path, W=True)
    z = z.sum(axis=0)
    M, K = h["M"], len(h["nodes"])
    if h["wvars"]:
        eps = h["eps"]
    else:
        eps = float(np.sqrt(h["D"] - 3 + z[0] * 0))  # D = hi + lo is summed below
    return h, z, M, K


def state(path):
    with open(path) as f:
        f.readline()
        old = f.readline().split()
    h, zz = rs.read(path, W=True)
    M, K = h["M"], len(h["nodes"])
    z = zz.sum(axis=0) if zz.ndim > 1 else zz
    if h["wvars"]:
        eps = float(h["eps"])
    else:
        eps = float(np.sqrt((float(old[1]) + float(old[2])) - 3.0))
    F = z[3 * M:3 * M + 7 * M * K].reshape(K, 7, M).copy()
    if not h["wvars"]:
        F[:, 0, :] *= eps
    return dict(eps=eps, mu=float(z[-1]), M=M, nodes=list(h["nodes"]), d0=z[:3 * M].reshape(3, M), F=F, tail=z[3 * M + 7 * M * K:-1].reshape(4, M), path=path)


def dmats(M):
    """t-derivative matrices on t_j = 2 pi j / M: periodic (integer k, Nyquist dropped) and antiperiodic (half-integer k)"""
    t = 2 * np.pi * np.arange(M) / M
    k = np.fft.fftfreq(M, 1.0 / M)
    kp = k.copy()
    kp[M // 2] = 0.0
    E = np.eye(M)
    Dp = np.fft.ifft(1j * kp[:, None] * np.fft.fft(E, axis=0), axis=0).real
    g = E * np.exp(-0.5j * t)[:, None]
    Da = (np.exp(0.5j * t)[:, None] * np.fft.ifft(1j * (k + 0.5)[:, None] * np.fft.fft(g, axis=0), axis=0)).real
    return Dp, Da


class Rows:
    """the rows in W and eps; `m` is the mutation (a coefficient changed by 1e-3 in one row)"""

    def __init__(self, eps, mu, M, m=None):
        self.eps, self.mu, self.M, self.m = eps, mu, M, m
        self.Dp, self.Da = dmats(M)

    def dt(self, y):
        """t-derivative of the stack y (7, M) (fields in the order NAMES) or of a (n, M) stack of periodic / antiperiodic fields"""
        out = np.empty_like(y)
        out[:5] = y[:5] @ self.Dp.T
        out[5:] = y[5:] @ self.Da.T
        return out

    def quad(self, y):
        """R1t, R2, R3, R4 and the sources T2, T3, T4 without the factor xi R / (2 mu) in the xi-dependent part: (R1t, R2, R3, R4)"""
        eps, n2 = self.eps, 1 + self.eps**2
        W, s2, d2, s3, d3, s4, d4 = y
        R1 = 2 * eps * W**2 + 2 * eps**3 * d2**2 - 4 * n2 * W * s2 + 4 * s3 * W + 4 * eps * d3 * d2 - 2 * eps * (s4**2 + d4**2)
        R2 = W**2 - 2 * eps * W * s2 - s2**2 + n2 * d2**2
        R3 = eps * W * s2 - W**2 / 2 - eps**2 * d2**2 / 2 - (s4**2 - d4**2) / 2
        R4 = s4 * s2 - d4 * d2
        return R1, R2, R3, R4

    def terms(self, x, y):
        """every term of every row at xi = x: dict name -> array; the rows are
        xi (1-x^2) s_i' = x^2 Ls_i + x Ld_i - T_i;  d_i' = s_i + x s_i' + s_it/mu;  x W' = -n2 W - x R1t / (8 mu)"""
        eps, mu = self.eps, self.mu
        n2 = 1 + eps**2
        k4 = 1.001 if self.m == "coef" else 1.0
        yt = self.dt(y)
        W, s2, d2, s3, d3, s4, d4 = y
        R1, R2, R3, R4 = self.quad(y)
        T = {
            2: (2 * eps * W, 2 * s2, x * R2 / (2 * mu)),
            3: (-eps * n2 * W, 0 * W, n2 * x * R3 / (2 * mu)),
            4: (0 * W, k4 * n2 * s4, -n2 * x * R4 / (2 * mu)),
        }
        return yt, T, (R1, R2, R3, R4)

    def rhs(self, x, flat):
        eps, mu = self.eps, self.mu
        n2 = 1 + eps**2
        y = flat.reshape(7, self.M)
        yt, T, R = self.terms(x, y)
        out = np.empty_like(y)
        out[0] = (-n2 * y[0] - x * R[0] / (8 * mu)) / x
        for i, (s, d) in zip((2, 3, 4), ((1, 2), (3, 4), (5, 6))):
            Ls, Ld = y[s] + yt[s] / mu, y[d] + yt[d] / mu
            Ti = sum(T[i])
            out[s] = (x * x * Ls + x * Ld - Ti) / (x * (1 - x * x))
            out[d] = y[s] + x * out[s] + yt[s] / mu
        return out.ravel()


def series(st, rows, kc=80, mutate=None):
    """the series at xi = 0 from d_i(t, 0): coefficient arrays C[f][n] (n = 0..kc), f in NAMES' order"""
    eps, mu, M = st["eps"], st["mu"], st["M"]
    n2 = 1 + eps**2
    C = np.zeros((7, kc + 1, M))
    C[2, 0], C[4, 0], C[6, 0] = st["d0"]
    Dp, Da = rows.Dp, rows.Da
    dt = lambda a, anti: a @ (Da if anti else Dp).T
    anti = [False] * 5 + [True] * 2

    def quadsum(m):
        """the coefficient m of R1t, R2, R3, R4 (m even), from the series coefficients"""
        P = lambda a, b: sum(C[a, j] * C[b, m - j] for j in range(m + 1))
        W2, Ws2, s22, d22, s3W, d3d2 = P(0, 0), P(0, 1), P(1, 1), P(2, 2), P(3, 0), P(4, 2)
        s42, d42, s4s2, d4d2 = P(5, 5), P(6, 6), P(5, 1), P(6, 2)
        R1 = 2 * eps * W2 + 2 * eps**3 * d22 - 4 * n2 * Ws2 + 4 * s3W + 4 * eps * d3d2 - 2 * eps * (s42 + d42)
        R2 = W2 - 2 * eps * Ws2 - s22 + n2 * d22
        R3 = eps * Ws2 - W2 / 2 - eps**2 * d22 / 2 - (s42 - d42) / 2
        R4 = s4s2 - d4d2
        return R1, R2, R3, R4

    for n in range(1, kc + 1, 2):
        R1, R2, R3, R4 = quadsum(n - 1)
        Wn = -R1 / (8 * mu * (n + n2))
        C[0, n] = Wn
        Ld = lambda f: C[f, n - 1] + dt(C[f, n - 1], anti[f]) / mu
        Ls = lambda f: (C[f, n - 2] + dt(C[f, n - 2], anti[f]) / mu) if n >= 2 else 0.0
        pr = lambda f: (n - 2) * C[f, n - 2] if n >= 2 else 0.0
        C[1, n] = (pr(1) + Ls(1) + Ld(2) - 2 * eps * Wn - (1.001 if mut == "series" else 1.0) * R2 / (2 * mu)) / (n + 2)
        C[3, n] = (pr(3) + Ls(3) + Ld(4) + eps * n2 * Wn - n2 * R3 / (2 * mu)) / n
        C[5, n] = (pr(5) + Ls(5) + Ld(6) + n2 * R4 / (2 * mu)) / (n + n2)
        if n + 1 <= kc:
            for s, d in ((1, 2), (3, 4), (5, 6)):
                C[d, n + 1] = C[s, n] + dt(C[s, n], anti[s]) / ((n + 1) * mu)
    return C


def at(C, x):
    """the fields (7, M) at xi = x from the series C, and the size of the last two terms"""
    p = x ** np.arange(C.shape[1])
    return np.einsum("fnm,n->fm", C, p), np.abs(C[:, -2:, :]).max() * x ** (C.shape[1] - 2)


def integrate(rows, y0, xs, rtol=1e-13, atol=1e-15):
    """the fields at each xi of xs (increasing), from y0 at xs[0]"""
    sol = solve_ivp(rows.rhs, (xs[0], xs[-1]), y0.ravel(), method="DOP853", t_eval=xs, rtol=rtol, atol=atol)
    assert sol.success, sol.message
    return sol.y.T.reshape(len(xs), 7, rows.M)


XS = np.r_[np.linspace(0.0, 0.1, 41)[:-1], np.linspace(0.1, 0.925, 166)]  # the xi grid of the maps; series for xi <= XSER
XSER = 0.03


def fieldmap(st, kc=100, xs=XS, rtol=1e-12):
    """the seven fields on the grid xs (nx, 7, M): the series up to XSER, then Runge-Kutta from there. Also the series (for its radius)"""
    rows = Rows(st["eps"], st["mu"], st["M"])
    C = series(st, rows, kc)
    xa, xb = xs[xs <= XSER], xs[xs > XSER]
    A = np.array([at(C, x)[0] for x in xa])
    y0 = at(C, XSER)[0]
    B = integrate(rows, y0, np.r_[XSER, xb], rtol=rtol, atol=1e-14)[1:]
    return np.concatenate([A, B]), C


TF = 1024  # the t grid of the peak search


def fine(F):
    """the seven fields (nx, 7, M) on the fine t grid: (TF, nx, 7)"""
    tf = 2 * np.pi * np.arange(TF) / TF
    return np.stack([rs.fourier(F[:, i, :].T, tf, i >= 5) for i in range(7)], axis=-1)


def cross(x, g, j, level, step):
    """the coordinate x between j and the first place going in direction step where g falls below level (linear interpolation); None
    when g stays above it to the end of the array"""
    k = j
    while 0 <= k + step < len(g):
        if g[k + step] < level:
            a, b = g[k], g[k + step]
            return x[k] + (x[k + step] - x[k]) * (a - level) / (a - b)
        k += step
    return None


def width_t(g):
    """full width at half height of the periodic profile g (peak at its argmax, level max/2, no baseline); 2 pi if it never falls below"""
    j = int(np.argmax(g))
    r = np.roll(g, len(g) // 2 - j)
    x = 2 * np.pi * np.arange(len(g)) / len(g)
    lo, hi = cross(x, r, len(g) // 2, g[j] / 2, -1), cross(x, r, len(g) // 2, g[j] / 2, +1)
    return 2 * np.pi if lo is None or hi is None else hi - lo


def shape_state(path, xs=XS):
    """the state's Delta, the radius of its series, and for each field the peak of |f| over (t, xi) (xi on the grid xs): t_star, xi_star,
    height, hw_t (half the full width in t at xi*, at half height, no baseline) and hw_out, hw_in (the distances in xi from xi* to
    where f falls below half its peak along t = t*, outward and inward; None if it does not)"""
    st = state(path)
    F, C = fieldmap(st)
    G = fine(F)
    tf = 2 * np.pi * np.arange(TF) / TF
    delta = 4 * np.pi * st["mu"] + 2 * np.pi * st["d0"][1].mean()
    # the series' radius: the median over even orders 40..60 of (largest |coefficient|)^(-1/n)
    rho = float(np.median([np.abs(C[:, n, :]).max() ** (-1.0 / n) for n in range(40, 61, 2)]))
    out = []
    for i, nm in enumerate(NAMES):
        a = np.abs(G[:, :, i])
        jt, ix = np.unravel_index(a.argmax(), a.shape)
        sg = np.sign(G[jt, ix, i])
        gm, g0, gp = (sg * G[(jt + d) % TF, ix, i] for d in (-1, 0, 1))
        tst = tf[jt] + 0.5 * (gm - gp) / (gm - 2 * g0 + gp) * (2 * np.pi / TF)
        gx = sg * G[jt, :, i]
        up, dn = cross(xs, gx, ix, gx[ix] / 2, +1), cross(xs, gx, ix, gx[ix] / 2, -1)
        out.append(dict(field=nm, t_star=tst % (2 * np.pi), xi_star=xs[ix], height=sg * a[jt, ix], hw_t=width_t(sg * G[:, ix, i]) / 2,
                        hw_out=None if up is None else up - xs[ix], hw_in=None if dn is None else xs[ix] - dn))
    return st, delta, rho, out


def land(path, kc=80):
    """integrate from the series (the first node) and from each node to the next; the miss at each node"""
    st = state(path)
    eps, M, nodes = st["eps"], st["M"], st["nodes"]
    rows = Rows(eps, st["mu"], M, "coef" if mut == "coef" else None)
    C = series(st, rows, kc)
    y, tail = at(C, nodes[0])
    res = [("series->%.3g" % nodes[0], np.abs(y - st["F"][0]).max(axis=1) / np.abs(st["F"][0]).max(axis=1), tail)]
    for k in range(len(nodes) - 1):
        y0 = st["F"][k]
        out = integrate(rows, y0, np.array([nodes[k], nodes[k + 1]]))[-1]
        res.append(("%.3g->%.3g" % (nodes[k], nodes[k + 1]), np.abs(out - st["F"][k + 1]).max(axis=1) / np.abs(st["F"][k + 1]).max(axis=1), 0.0))
    return st, res


COLS = ["eps", "D_minus_3", "M", "Delta", "mu", "series_radius", "field", "t_star", "xi_star", "height", "hw_t", "hw_xi_out", "hw_xi_in", "source"]


def shape_table(files, out):
    rows = []
    for p in files:
        st, delta, rho, fl = shape_state(p)
        for o in fl:
            f = lambda v: "" if v is None else f"{v:.6g}"
            rows.append([repr(st["eps"]), f"{st['eps'] ** 2:.9g}", st["M"], repr(float(delta)), repr(st["mu"]), f"{rho:.5g}", o["field"], f"{o['t_star']:.5g}",
                         f"{o['xi_star']:.5g}", f"{o['height']:.6g}", f(o["hw_t"]), f(o["hw_out"]), f(o["hw_in"]), os.path.basename(p)])
    rows.sort(key=lambda r: (-float(r[0]), NAMES.index(r[6])))
    with open(out, "w", newline="") as o:
        w = csv.writer(o)
        w.writerow(COLS)
        w.writerows(rows)
    print(f"{len(rows)} rows to {out}")


def read_table(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    cmd = sys.argv[1]
    files = [a for a in sys.argv[2:] if not a.startswith("--")]
    if cmd == "shape":
        shape_table(files[1:], files[0])
    if cmd == "land":
        worst = 0.0
        for p in files:
            st, res = land(p)
            print(f"{os.path.basename(p)}  eps {st['eps']:.6g}  mu {st['mu']:.8f}")
            for lab, e, tail in res:
                print(f"  {lab:14s} " + " ".join(f"{v:.1e}" for v in e) + f"   series tail {tail:.1e}")
                worst = max(worst, e.max())
        print(f"worst relative miss {worst:.3e}  (tolerance {LAND_TOL:g})")
        sys.exit(0 if worst < (1e-15 if mut == "tol" else LAND_TOL) else 1)


if __name__ == "__main__":
    main()
