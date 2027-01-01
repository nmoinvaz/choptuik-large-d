"""Unit data of high degree through the linearized light-ray flow over half an echo, against the bound of cone_tail.py. Float64.

    python3 exrev_tail.py --k 401,450 [--n 520] [--dt 0.01] [--eta_star 0.215] [--out OUT.json] [--mutate=NAME]

The orbit x(t) is followed from the stored x0 (data/exist2_orbit.json) and the linearized solution v(t) of
    v' = d_s((1 - s) v) + DN(x(t)) v,   v(0) = (T_k, 0) / cosh(k eta_star)  and  (0, T_k) / cosh(k eta_star)
together, by Lawson-RK4 (own code): the transport d_s((1 - s) .) is applied exactly, S(t) f(s) = e^-t f(1 - e^-t (1 - s)), by a matrix
made here from Chebyshev interpolation. Only the right-hand side N of the flow and its directional derivative DN x v come from
cone_core.py (forward-mode derivative of its N, one direction), and exrev_flow.py compares that N with the ray-ODE version.
Printed: the closing error |x(T) - J x0| (J = diag(-1, 1)), and for each k the sup of |v(T)| on the ellipse eta = 0.22 (sampled, both
components) and the sum |c_n| cosh(0.22 n) of its Chebyshev coefficients (the bound's norm), against the bound of
data/exist2_tail.csv for m = 400 (k > 400), 350 and so on. Exits 1 if a value is above the bound of its m.
A check that cannot pass by accident: the smooth data (T_3, T_2) through the same stepper, against the difference of two runs of the
nonlinear flow (x0 and x0 + eps data, eps = 1e-8), must agree to --gate (1e-2) of their size (the unmutated run gives 1.7e-3 at dt 0.0051, the sign mutation 2e5). Mutations (each must exit 1): sign (the DN term of v with the
opposite sign), semi (the transport without its factor e^-t); both fail that check.
"""
import argparse
import csv
import inspect
import json
import os
import sys
import textwrap
import time

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_core  # noqa: E402

SA, SB = -0.25, 1.05
SC, H = (SA + SB) / 2, (SB - SA) / 2

src = textwrap.dedent(inspect.getsource(cone_core.Cone.cone_funcs))
src = src.replace("def cone_funcs(self, q, W, jac=False):", "def cone_funcs_dir(self, q, W, dq, dW):")
i, j = src.index("    if jac:\n        Jq"), src.index("    one = np.ones(n1)")
src = src[:i] + "    q, W = Tan(q, dq[:, None]), Tan(W, dW[:, None])\n" + src[j:]
src = src.replace("    if jac:\n", "    if True:\n")
ns = dict(cone_core.__dict__)
exec(textwrap.indent(src, ""), ns)
cone_funcs_dir = ns["cone_funcs_dir"]


def load(path):
    d = json.load(open(path))
    P = d["P"]
    return (np.array([int(x, 16) / 2.0 ** P for x in d["q"]]), np.array([int(x, 16) / 2.0 ** P for x in d["W"]]),
            float(int(d["T"], 16) / 2.0 ** P))


def jvp(cn, x, v):
    """N(x) and DN(x) v for x = (q, W), v = (dq, dW), all nodal, by one forward tangent."""
    n1 = cn.n1
    f = cone_funcs_dir(cn, x[:n1], x[n1:], v[:n1], v[n1:])
    k, s, Dm = cn.k, cn.s, cn.Dm
    Psi, c, chat, chi, beta, Z, Mh, Wt = f["Psi"], f["c"], f["chat"], f["chi"], f["beta"], f["Z"], f["M"], f["W"]
    Psip, Zp, bp = Psi.lin(Dm), Z.lin(Dm), beta.lin(Dm)
    cp = Wt * (1.0 + c) - (2.0 / k) * s * Psi * Psi - chat * (1.0 + c)
    Nq = (k / 2) * (bp * Psi + beta * Psip - cp * Z) + (1.0 - (k / 2) * (1.0 + c)) * Zp - Psip
    NW = -2.0 * Z * Psi + k * (k - 1.0) * chi * Mh
    return np.r_[Nq.v, NW.v], np.r_[Nq.j[:, 0], NW.j[:, 0]]


def transport(cn, t, semi):
    """Matrix of S(t) on nodal values: f -> e^-t f(1 - e^-t (1 - s))."""
    V = C.chebvander((cn.s - SC) / H, cn.n)
    Vm = C.chebvander((1 - np.exp(-t) * (1 - cn.s) - SC) / H, cn.n)
    return (1.0 if semi else np.exp(-t)) * Vm @ np.linalg.inv(V)


def ellipse_sup(coef, eta=0.22, m=4000):
    th = np.pi * (np.arange(m) + 0.5) / m
    z = np.cosh(eta + 1j * th)
    return np.abs(C.chebval(z, coef)).max()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", default="401,450")
    ap.add_argument("--n", type=int, default=520)
    ap.add_argument("--dt", type=float, default=0.01)
    ap.add_argument("--eta_star", type=float, default=0.215)
    ap.add_argument("--out")
    ap.add_argument("--eps", type=float, default=1e-8)
    ap.add_argument("--gate", type=float, default=1e-2)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    mut = a.mutate
    q0, W0, Tn = load(os.path.join(HERE, "data", "exist2_orbit.json"))
    cn = cone_core.Cone(4, a.n, SA, SB)
    n1 = cn.n1
    tt = (cn.s - SC) / H
    x0 = np.r_[C.chebval(tt, q0), C.chebval(tt, W0)]
    ks = [int(v) for v in a.k.split(",")]
    ns_ = int(np.ceil(Tn / a.dt))
    dt = Tn / ns_
    Eh, E1 = transport(cn, dt / 2, mut == "semi"), transport(cn, dt, mut == "semi")
    E2 = np.kron(np.eye(2), Eh)
    E3 = np.kron(np.eye(2), E1)
    vs = []
    for k in ks:
        for comp in (0, 1):
            v = np.zeros(2 * n1)
            v[comp * n1:(comp + 1) * n1] = C.chebval(tt, np.r_[np.zeros(k), 1.0]) / np.cosh(k * a.eta_star)
            vs.append((k, comp, v))
    dsg = -1.0 if mut == "sign" else 1.0
    f = lambda y, w: (lambda r: (r[0], dsg * r[1]))(jvp(cn, y, w))

    def rk(X, V):
        """One Lawson-RK4 step of the orbit X and of the linearized solutions V along it (the first right-hand side of V sets X)."""
        F1 = [f(X, w) for w in V]
        k1x = F1[0][0]
        y2 = E2 @ (X + dt / 2 * k1x)
        V2 = [E2 @ (w + dt / 2 * r[1]) for w, r in zip(V, F1)]
        F2 = [f(y2, w) for w in V2]
        k2x = F2[0][0]
        y3 = E2 @ X + dt / 2 * k2x
        V3 = [E2 @ w + dt / 2 * r[1] for w, r in zip(V, F2)]
        F3 = [f(y3, w) for w in V3]
        k3x = F3[0][0]
        y4 = E3 @ X + dt * (E2 @ k3x)
        V4 = [E3 @ w + dt * (E2 @ r[1]) for w, r in zip(V, F3)]
        F4 = [f(y4, w) for w in V4]
        k4x = F4[0][0]
        Vn = [E3 @ w + dt / 6 * (E3 @ r1[1] + 2 * E2 @ (r2[1] + r3[1]) + r4[1]) for w, r1, r2, r3, r4 in zip(V, F1, F2, F3, F4)]
        return E3 @ X + dt / 6 * (E3 @ k1x + 2 * E2 @ (k2x + k3x) + k4x), Vn

    X = x0.copy()
    lin = np.zeros(2 * n1)
    lin[:n1] = C.chebval(tt, [0.0, 0.0, 0.0, 1.0])
    lin[n1:] = C.chebval(tt, [0.0, 0.0, 1.0])
    V = [lin] + [v for _, _, v in vs]
    t0 = time.time()
    xs = []
    for step in range(ns_):
        xs.append(X)
        X, V = rk(X, V)
        if step % 20 == 0:
            print(f"step {step + 1}/{ns_}  {time.time() - t0:.0f} s", flush=True)
    lin_T, V = V[0], V[1:]
    eps = a.eps
    X2, zero = x0 + eps * lin, [np.zeros(2 * n1)]
    for step in range(ns_):
        X2, _ = rk(X2, zero)
    fd = (X2 - X) / eps
    lin_err = np.abs(fd - lin_T).max() / np.abs(lin_T).max()
    print(f"linearization check (smooth data, eps {eps:.0e}): |(x_eps(T) - x(T)) / eps - v(T)| / |v(T)| = {lin_err:.2e}")
    close = np.r_[-C.chebval(tt, q0), C.chebval(tt, W0)] - X
    print(f"closing |x(T) - J x0| = {np.abs(close).max():.2e} (scale {np.abs(x0).max():.2f}); T = {Tn:.10f}, {ns_} steps of {dt:.5f}")
    w0 = np.array([C.chebval((0.0 - SC) / H, C.chebfit(tt, x[n1:], a.n)) for x in xs + [X]])
    simp = dt / 3 * (w0[0] + w0[-1] + 4 * w0[1:-1:2].sum() + 2 * w0[2:-1:2].sum()) if ns_ % 2 == 0 else float("nan")
    print(f"int_0^T W(sigma, 0) dsigma = {simp:.8f}; T - int = {Tn - simp:.8f} (half the proper-time period if Delta/2 = T - int W)")
    bounds = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_tail.csv"))):
        if r["solution"] == "2" and r["kind"] == "certified":
            bounds[int(r["m"])] = float(r["bound"])
    res = []
    bad = not lin_err < a.gate
    for (k, comp, _), w in zip(vs, V):
        out = []
        for c in (0, 1):
            coef = C.chebfit(tt, w[c * n1:(c + 1) * n1], a.n)
            out.append((ellipse_sup(coef), float(np.sum(np.abs(coef) * np.cosh(0.22 * np.arange(a.n + 1))))))
        sup = max(o[0] for o in out)
        nrm = max(o[1] for o in out)
        allowed = [b for m, b in bounds.items() if k > m]
        lim = min(allowed) if allowed else float("inf")
        print(f"k {k} data in component {comp}: sup on E {sup:.3e}, coefficient norm {nrm:.3e}; bound (smallest over m < k) {lim:.3e}")
        res.append(dict(k=k, comp=comp, sup=sup, norm=nrm, bound=lim))
        if nrm > lim:
            bad = True
    if a.out:
        json.dump(dict(n=a.n, dt=dt, closing=float(np.abs(close).max()), res=res), open(a.out, "w"))
    print("FAIL" if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
