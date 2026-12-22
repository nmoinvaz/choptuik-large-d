#!/usr/bin/env python3
"""A second route to n0_flow.py's flow bound x at the end point u* (proof/B3_scope.md 13.3, #364). Numerical evidence, double precision.

n0_flow.sweep integrates the rows of Phi(z_end, s) backward, with the integrals as extra unknowns. Here the fundamental matrix of each of many short
panels is integrated forward (scipy's DOP853), Phi over a panel is X(b) X(s)^-1 at Gauss nodes, the panels are multiplied together, and the integral is
a composite Gauss sum. Shared: the model (Inner.A, the forcings, the data). Not shared: the integrator, its direction and the quadrature.
One X over the whole path cannot be inverted (condition number 5e17 at M = 1); a panel's stays below 1e10, which is asserted.

    python3 n0_flow_forward.py --M=1 --ustar=0.0081      exit 1 unless both sums of x_Phi/u* agree with data/n0_flow.csv to 2e-5 (1 min; M = 3: about 15 min)
        --mutate=order (the panels multiplied in the wrong order): must exit 1
"""
import csv
import math
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

OPT = {a.split("=", 1)[0][2:]: a.split("=", 1)[1] for a in sys.argv[1:] if "=" in a}
UST, MUT = float(OPT.get("ustar", "0.0081")), OPT.get("mutate")
assert MUT in (None, "order"), MUT
sys.argv = [sys.argv[0], "--M=" + OPT.get("M", "1")]
import n0_flow as F  # noqa: E402

NY, NO, NE = F.NY, F.NO, F.NE


def panels(inn, T):
    """(a, b) in tau: steps equal in log|z| on the ray, split to at most 6 in tau = 1/|z| for the fast term, then in the angle on the arc"""
    nr, na = (60, 25) if F.M == 1 else (110, 40)
    e = inn.Ua - 1 / (inn.z0 * (inn.u / inn.z0) ** (np.arange(nr + 1) / nr))
    e[0], e[-1] = 0.0, inn.T1
    ray = np.concatenate([np.linspace(a, b, int((b - a) / 6) + 3)[:-1] for a, b in zip(e[:-1], e[1:])] + [[inn.T1]])
    arc = np.linspace(inn.T1, T, na + 1)
    arc[0] += 1e-11                 # Inner.zdz takes tau = T1 as the ray's end, whose dz/dtau is not the arc's
    return list(zip(ray[:-1], ray[1:])) + list(zip(arc[:-1], arc[1:]))


def forward(ustar):
    lead = F.NH.lead()
    fo = F.NH.sampled_forcing(F.NI.INNER, F.BN.omega(), ustar / math.cos(F.KAPPA), F.KAPPA)
    inn = F.Inner(ustar, F.Z0)
    ds, dt = F.data_vectors(inn, lead, fo)
    xth = 2 * fo["T_F"] + lead["delta_vt"]
    gx, gw = np.polynomial.legendre.leggauss(6)
    PT, xs, xt, cond = np.eye(NY, dtype=complex), np.zeros(NY), np.zeros(NY), 0.0
    for a, b in reversed(panels(inn, inn.T1 + inn.T2)):          # PT = Phi(z_end, z(b))
        t, w = (a + b) / 2 + (b - a) / 2 * gx, (b - a) / 2 * gw
        s = solve_ivp(lambda tau, y: ((inn.A(tau) @ y.reshape(NY, NY)) * inn.zdz(tau)[1]).ravel(), (a, b), np.eye(NY, dtype=complex).ravel(),
                      method="DOP853", t_eval=np.append(t, b), rtol=1e-10, atol=1e-14)
        assert s.success, s.message
        XB = s.y[:, -1].reshape(NY, NY)
        for i in range(len(t)):
            X = s.y[:, i].reshape(NY, NY)
            cond = max(cond, np.linalg.cond(X))
            z, dz = inn.zdz(t[i])
            P = np.abs(PT @ np.linalg.solve(X.T, XB.T).T)
            f = np.array([0.0] * NO + [fo["R_phi"] / abs(z)] * NO + [fo["R_C"]] * NE) + inn.Bv(t[i]).sum(axis=1) * xth
            xs += w[i] * abs(dz) * (P @ f)
            xt += w[i] * abs(dz) * (P @ inn.ftrue(t[i]))
        PT = XB @ PT if MUT == "order" else PT @ XB
    assert cond < 1e10, cond
    xs += np.abs(PT) @ ds
    xt += np.abs(PT) @ dt
    return {"sup": xs[NO:2 * NO].sum() / ustar, "true": xt[NO:2 * NO].sum() / ustar}, cond


if __name__ == "__main__":
    t0 = time.time()
    rows = {r["mode"]: float(r["x_sum"]) for r in csv.DictReader(open(os.path.join(F.HERE, "data", "n0_flow.csv")))
            if int(r["M"]) == F.M and float(r["ustar"]) == UST and float(r["rtol"]) == 1e-8 and r["mode"] in ("sup", "true")}
    assert len(rows) == 2, "no row of data/n0_flow.csv at this M and u*"
    got, cond = forward(UST)
    ok = True
    for md in ("sup", "true"):
        d = abs(got[md] / rows[md] - 1)
        ok &= d <= 2e-5
        print(f"M = {F.M}, u* = {UST}, {md}: sum x_Phi/u* forward {got[md]:.8g}, n0_flow.csv {rows[md]:.6g}, relative difference {d:.1e} (<= 2e-5): {d <= 2e-5}")
    print(f"largest condition number of a panel {cond:.1e}; {time.time() - t0:.0f} s; {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)
