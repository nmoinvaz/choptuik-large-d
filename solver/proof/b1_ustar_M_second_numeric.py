#!/usr/bin/env python3
"""Double-precision control of b1_ustar_M_second.py (`--numeric`): the exact difference equation integrated along a ray.

The equation dW/drho = e^{i theta} [F_eps(Y_in + W) - F_0(Y_in)] with the field of b1_ustar_M_second.py in 192-bit balls, the state
W in complex doubles, data of the size B5(1) allows on the arc (x_j m_j / n at random phases), an implicit-multistep integrator
(LSODA, the vartheta row has the rate -(n + 1)/(2 z)). The largest |W_j| / (half-ball radius) over the ray is compared with the
bound of the ray's slab. Numerical evidence and a control, not a certificate: it prints and writes no file.
"""
import math
import random

import numpy as np
from scipy.integrate import solve_ivp
from flint import acb, arb

ODD, EVEN = (-1, 1), (-2, 0, 2)


def inner_mid(rep, z):
    """Y_in(z) at a point, at the centre of lemma S's parameter box (series only; eta is below 1e-7 of every component)"""
    w = rep["w"]
    wm = acb(w.real.mid(), w.imag.mid())
    I = acb(0, 1)
    mid = lambda x: acb(x.real.mid(), x.imag.mid())
    PN = {m: mid(rep["P"][m](z)) for m in ODD}
    QN = {m: mid(rep["Q"][m](z)) for m in ODD}
    CN = {k: mid(rep["C"][k](z)) for k in EVEN}
    CQ = {m: sum((CN[a_] * QN[m - a_] for a_ in EVEN if (m - a_) in QN), acb(0)) for m in ODD}
    Phi = {m: CQ[m] - (1 + I * m * wm) * PN[m] for m in ODD}
    return PN, Phi, CN, wm


def numeric_ray_check(S, ch, rep, theta, n, seed=3):
    """Integrate the exact difference equation dW/drho = e^{i theta}[F_eps(Y_in + W) - F_0(Y_in)] along the ray (theta) from
    the arc with data of the size B5(1) allows, W_j(arc) = x_j m_j / n e^{i phi_j} (random phases), at a given n, by an implicit
    method (the vartheta row has the rate -(n+1)/(2 z)). Returns the largest |W_j|/(half ball radius) over the ray, for
    comparison with the bound's value at the same n."""
    import numpy as np
    from scipy.integrate import solve_ivp
    par = S.chain_params(ch)
    rnd = random.Random(seed)
    s0, top = float(par["s0"].mid()), float((par["u"] * S.la.exp(-par["c"] * theta)).mid())
    th = float(theta)
    ph = complex(math.cos(th), math.sin(th))
    eps = acb(1) / acb(arb(n))
    w0 = None
    xb = {k: float(v.mid()) for k, v in par["xb"].items()}
    names = [c for c in S.COMPS]
    W0 = np.array([xb[c[0]] * (s0 if c[0] == "F" else 1.0) / n * complex(math.cos(2 * math.pi * rnd.random()), math.sin(2 * math.pi * rnd.random())) for c in names])

    def state(rho, Wv):
        z = acb(arb(rho) * arb(th).cos(), arb(rho) * arb(th).sin())
        P, Phi, C, wm = inner_mid(rep, z)
        st = [dict(P), dict(Phi), dict(C), {k: acb(0) for k in EVEN}]
        for i, c in enumerate(names):
            gi = {"P": 0, "F": 1, "C": 2, "v": 3}[c[0]]
            st[gi][c[1]] = st[gi][c[1]] + acb(float(Wv[i].real), float(Wv[i].imag))
        return z, P, Phi, C, st, wm

    def rates(out, z, wm_vt=None):
        z2 = z * z
        vals = [out[0][-1], out[0][1], out[1][-1], out[1][1], out[2][-2], out[2][0], out[2][2], out[3][-2], out[3][0], out[3][2]]
        return [v / z2 for v in vals]

    def rhs_c(rho, Wv):
        z, P, Phi, C, st, wm = state(rho, Wv)
        o1 = S.field(z, st[0], st[1], st[2], st[3], eps, wm, scaled=True)
        o0 = S.field(z, P, Phi, C, {k: acb(0) for k in EVEN}, acb(0), wm, scaled=True)
        r1, r0 = rates(o1, z), rates(o0, z)
        out = []
        for i, c in enumerate(names):
            v = r1[i] - r0[i]
            if c[0] == "v":
                v = r1[i] + (-(1 + eps) / (2 * eps * z)) * st[3][c[1]] - r0[i]
            out.append(complex(float(v.real.mid()), float(v.imag.mid())) * ph)
        return np.array(out)

    def jac_c(rho, Wv):
        z, P, Phi, C, st, wm = state(rho, Wv)
        val, K, Ke = S.jac_eval(z, st, eps, wm, False)
        z2 = z * z
        Jm = np.array([[complex(float((K[i][j] / z2).real.mid()), float((K[i][j] / z2).imag.mid())) for j in range(10)]
                       for i in range(10)]) * ph
        for i, c in enumerate(names):
            if c[0] == "v":
                d = (-(1 + eps) / (2 * eps * z))
                Jm[i, i] += complex(float(d.real.mid()), float(d.imag.mid())) * ph
        return Jm

    def f_real(rho, u):
        Wv = u[:10] + 1j * u[10:]
        r = rhs_c(rho, Wv)
        return np.concatenate([r.real, r.imag])

    def j_real(rho, u):
        Wv = u[:10] + 1j * u[10:]
        J = jac_c(rho, Wv)
        return np.block([[J.real, -J.imag], [J.imag, J.real]])
    scale = np.array([xb[c[0]] * (s0 if c[0] == "F" else 1.0) / n for c in names])
    u0 = np.concatenate([W0.real, W0.imag])
    sol = solve_ivp(f_real, (s0, top), u0, method="LSODA", jac=j_real, rtol=1e-6, atol=np.concatenate([scale, scale]) * 1e-7,
                    dense_output=False, t_eval=np.linspace(s0, top, 60))
    worst, worst_j = 0.0, None
    half = {k: float(v.mid()) for k, v in S.HALF.items()}
    if sol.status != 0 or len(sol.y) == 0:
        return float('inf'), sol.message, sol.status
    for kk in range(sol.y.shape[1]):
        Wv = sol.y[:10, kk] + 1j * sol.y[10:, kk]
        rho = sol.t[kk]
        for i, c in enumerate(names):
            rad = half[c[0]] * (rho if c[0] == "F" else 1.0)
            r_ = abs(Wv[i]) / rad
            if r_ > worst:
                worst, worst_j = r_, c
    return worst, worst_j, sol.status


