#!/usr/bin/env python3
"""A saved Jacobian of the mixed problem (negn_qd.py solve --save_jac, #1107 notes/NEG_N.md 2.9) and the Newton step
it gives: for each strong-subspace cut tau (s >= tau s_max, rows and columns equilibrated or not), the step's size by
block (P1, c0, M_h, Delta, W) and max|F| along it at the fractions --lam, beside the linear model's (1 - lam) max|F|
(with --lin_only, only the linear model's residual max|J dz + F| and the step). max|F| that falls like the model for
small lam means the Jacobian is right along the step and the step too long; max|F| that does not fall at any lam means
the Jacobian is wrong along it. One JSON line per (tau, lam).
    python3 step_probe.py STATE JAC [--ks 320] [--tau 1e-14,1e-10,1e-6] [--lam 1e-1,1e-2,1e-3,1e-4,1e-6]
"""
import argparse
import json
import time

import mpmath as mp
import numpy as np

import negn_qd as NQ
from negn_march import load_state

Q = NQ.Q


def blocks(prob):
    nP, M = prob.nP, prob.M
    return dict(P1=slice(0, nP), c0=slice(nP, nP + M), Mh=slice(nP + M, nP + 2 * M), Delta=slice(prob.iD, prob.iD + 1),
                W=slice(prob.iD + 1, prob.nz))


def step(J, f, tau, equil):
    r = np.max(np.abs(J), axis=1) if equil in ("rows", "both") else np.ones(J.shape[0])
    c = np.max(np.abs(J / r[:, None]), axis=0) if equil == "both" else np.ones(J.shape[1])
    U, S, Vt = np.linalg.svd(J / r[:, None] / c[None, :], full_matrices=False)
    k = S >= tau * S[0]
    dz = -(Vt[k].T @ ((U[:, k].T @ (f / r)) / S[k])) / c
    return dz, int((~k).sum()), float(np.max(np.abs(J @ dz + f)))


def main():
    mp.mp.dps = NQ.DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("jac")
    NQ.geom_args(ap)
    ap.add_argument("--tau", default="1e-14,1e-10,1e-6")
    ap.add_argument("--lam", default="1e-1,1e-2,1e-3,1e-4,1e-6")
    ap.add_argument("--equil", default="none")
    ap.add_argument("--lin_only", action="store_true", help="the linear model's residual and step sizes per tau only")
    a = ap.parse_args()
    z, e, kr = load_state(a.state)
    prob = NQ.ProblemMix(**{k: getattr(a, k) for k in NQ.GEOM}, kr=kr)
    z = NQ.to_mix(prob, a.state, z, kr)
    with np.load(a.jac) as d:
        J = d["Jh"] + d["Jl"]
        zj = (d["zh"], d["zl"])
    dzj = float(np.max(np.abs((z[0] - zj[0]) + (z[1] - zj[1]))))
    F = prob.residual(z, e)
    f = F[0] + F[1]
    nF = float(np.max(np.abs(f)))
    bl = blocks(prob)
    print(json.dumps(dict(state=a.state, jac=a.jac, e=float(e[0]) + float(e[1]), F=nF, z_minus_jac_z=dzj,
                          z=({b: float(np.max(np.abs(z[0][s]))) for b, s in bl.items()}), code=NQ.code_id(),
                          equil=a.equil)))
    for tau in (float(t) for t in a.tau.split(",")):
        dz, held, lin = step(J, f, tau, a.equil)
        size = {b: float(np.max(np.abs(dz[s]))) for b, s in bl.items()}
        if a.lin_only:
            print(json.dumps(dict(tau=tau, held=held, lin_res=lin, dz=size)))
            continue
        for lam in (float(t) for t in a.lam.split(",")):
            t0 = time.time()
            z1 = Q.add(z, (lam * dz, np.zeros_like(dz)))
            with np.errstate(over="ignore", invalid="ignore"):
                try:
                    F1 = prob.residual(z1, e)
                    nF1 = float(np.max(np.abs(F1[0] + F1[1])))
                except (ValueError, FloatingPointError, ZeroDivisionError):
                    nF1 = float("inf")
            print(json.dumps(dict(tau=tau, held=held, lin_res=lin, dz=size, lam=lam, F1=nF1, model=(1 - lam) * nF,
                                  ratio=nF1 / nF, sec=round(time.time() - t0, 1))), flush=True)


if __name__ == "__main__":
    main()
