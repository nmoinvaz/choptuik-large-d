#!/usr/bin/env python3
"""indep_a1.py: a1 = d lam / d e at e = 0 of the growth rate near 2, from the time-domain residual of indep_core.py (#1326 review).

    indep_a1.py STATE OUT.json [--e=1e-4,5e-5,2.5e-5] [--mutate=dropW|noX1] [--NP=80] [--B=48] [--JAC=cache.npy]

STATE is a D = infinity file (first line M J a, second omega).  Two numbers come out, which share only the residual of indep_core.py:
  adjoint   a1 = -psi^T (dA/de) v / psi^T v at e = 0, with A the exact Jacobian dR/d(Y, Z) at fixed omega, v and psi its right and left eigenvectors for
            -2, and dA/de along the branch (X1 = dX/de, omega1 from the bordered linear solve; dA/de v by a central difference of one complex-step product);
  finite    for each e the echoing solution is continued by Newton steps with the exact Jacobian from the predictor X0 + e X1, and lam(e) is the eigenvalue
            of -A nearest 2; a1 is then the limit of (lam - 2)/e (fitted in indep_fit.py).
The known modes lam = 0 and 1 are recomputed at every e as controls (they stay exact at every e; --mutate=dropW removes the e terms of W and they move).
Raw output goes to the given path.  Needs no long double."""
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sl
import scipy.sparse.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_core import Prob, read_state

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
args = [v for v in sys.argv[1:] if not v.startswith("--")]


def eig_near(Jx, target, k=6, vecs=False):
    n = Jx.shape[0]; lu = sl.lu_factor(Jx + target * np.eye(n))                 # eigenvalues of A near -target
    op = sla.LinearOperator((n, n), matvec=lambda v: sl.lu_solve(lu, v), dtype=float)
    ev = sla.eigs(op, k=k, which="LM", return_eigenvectors=False, tol=1e-13)
    lam = -(-target + 1 / ev); lam = lam[np.argsort(abs(lam - target))]
    if not vecs: return lam
    mu = -lam[0].real - 1e-9 * 0; rng = np.random.default_rng(1); out = []
    lu2 = sl.lu_factor(Jx - mu * np.eye(n))                                        # inverse iteration at the found eigenvalue of A
    for trans in (0, 1):
        v = rng.normal(size=n)
        for _ in range(4): v = sl.lu_solve(lu2, v, trans=trans); v /= np.linalg.norm(v)
        out.append(v)
    return lam, out[0], out[1], mu


def main():
    M, J, a, w0, x = read_state(args[0]); p = Prob(M, J, a, NP=int(kw.get("NP", 80)), mutate=kw.get("mutate") if kw.get("mutate") != "noX1" else None)
    X0 = np.transpose(x, (1, 0, 2, 3)).copy(); B = int(kw.get("B", 48)); n = p.n; t0 = time.time(); say = lambda t: print(f"[{time.time() - t0:6.0f} s] {t}", flush=True)
    rc = lambda X, w, e: p.resid(X[None].astype(complex), w, e)[0].real.ravel()
    if "JAC" in kw and os.path.exists(kw["JAC"]): J0 = np.load(kw["JAC"])
    else:
        J0 = p.jac(X0, w0, 0.0, B=B)
        if "JAC" in kw: np.save(kw["JAC"], J0)
    say(f"Jacobian at e = 0, n {n}, |R| {np.abs(rc(X0, w0, 0.0)).max():.1e}")
    Aug = np.zeros((n + 1, n + 1)); Aug[:n, :n] = J0; Aug[:n, n] = p.dw(X0[None])[0].ravel(); Aug[n, 1] = 1
    h = 1e-30; dRe = p.resid(X0[None].astype(complex), w0, 1j * h)[0].imag.ravel() / h
    d = np.linalg.solve(Aug, -np.concatenate([dRe, [0]])); X1 = d[:n].reshape(X0.shape); w1 = d[n]
    lam, v, psi, mu = eig_near(J0, 2.0, vecs=True)
    say(f"lam near 2 at e = 0: {lam[0]}; |A v + 2 v| {np.linalg.norm(J0 @ v + 2 * v):.1e}, |psi^T A + 2 psi^T| {np.linalg.norm(psi @ J0 + 2 * psi):.1e}; omega1 {w1:.6f}")
    Xs, ws = (X1 * 0, 0.0) if kw.get("mutate") == "noX1" else (X1, w1)
    def Av(eps):
        Xb = (X0 + eps * Xs).astype(complex).reshape(-1); Xb = Xb + 1j * h * v
        return p.resid(Xb.reshape((1,) + X0.shape), w0 + eps * ws, eps)[0].imag.ravel() / h
    out = dict(state=os.path.basename(args[0]), M=M, J=J, a=a, NP=p.NP, mutate=kw.get("mutate"), omega=w0, omega1=float(w1), lam0=float(lam[0].real), rows=[], adjoint={})
    for eps in (1e-4, 5e-5, 2.5e-5):
        dA = (Av(eps) - Av(-eps)) / (2 * eps); out["adjoint"][str(eps)] = float(-(psi @ dA) / (psi @ v))
    a1s = list(out["adjoint"].values()); say(f"a1 adjoint (central difference in eps = 1e-4, 5e-5, 2.5e-5): {a1s}"); out["a1_adjoint"] = 4 / 3 * a1s[1] - a1s[0] / 3 if False else a1s[-1]
    json.dump(out, open(args[1], "w"), indent=1)
    X, w = X0.copy(), w0
    for e in [float(q) for q in kw.get("e", "").split(",") if q]:
        t1 = time.time(); X = X0 + e * X1; w = w0 + e * w1
        for it in range(8):
            f = np.concatenate([rc(X, w, e), [X[0, 0, 0, 1]]]); nr = np.abs(f).max()
            say(f"e {e:.3e} newton {it}: |R| {nr:.2e}")
            Jx = p.jac(X, w, e, B=B)
            if nr < 1e-12: break
            Au = np.zeros((n + 1, n + 1)); Au[:n, :n] = Jx; Au[:n, n] = p.dw(X[None])[0].ravel(); Au[n, 1] = 1
            dd = np.linalg.solve(Au, -f); X = X + dd[:n].reshape(X.shape); w = w + dd[n]
        rec = dict(e=e, w=w, R=nr)
        for tgt in (2.0, 0.0, 1.0):
            lm = eig_near(Jx, tgt); rec[f"lam{int(tgt)}"] = [[float(q.real), float(q.imag)] for q in lm[:4]]
        say(f"e {e:.3e}  Delta {2 * np.pi / w:.12f}  lam near 2 {rec['lam2'][0]}  (lam-2)/e {(rec['lam2'][0][0] - 2) / e:.8f}  near 0 {rec['lam0'][0][0]:.3e}  near 1 {rec['lam1'][0][0] - 1:.3e}  {time.time() - t1:.0f} s")
        out["rows"].append(rec); json.dump(out, open(args[1], "w"), indent=1)


main()
