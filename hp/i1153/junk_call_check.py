#!/usr/bin/env python3
"""Planted check of pilot.junk_call, the Newton call that leaves the near-null centre directions alone, on a stand-in
solver with a dense 40 x 40 Jacobian (no hp kernel needed). Planted: a pair of right singular directions with no Delta
component at sigma 1e-17 and 1e-16 (below the f64 rounding floor, as the M 384 pair), a weak direction with Delta
content at sigma 1e-6, the rest of order one; the residual F(z) = J (z - z*) + r + q(z), with r = 1e-12 along the
pair's first left vector (a part no step can remove) and q a quadratic term that punishes motion along the pair
(so the plain step is accepted only at a small line-search factor, as the walk's was).

Pass, written before the first run:
  1. keep (the control): the step and the state after the call equal newton_solve's one-iteration call bit for bit;
  2. plain: the first step's max|dz| is above 1e3 (the step along the pair, r / sigma);
  3. junk: the removed directions are the planted pair (each sigma below 1e-14), the Delta-carrying one at 1e-6 is
     kept and solved, the step's part along the pair is below 1e-14 of the full step's max|dz| (the removal cannot
     beat the rounding of the part it removes), and three calls bring |F| below 1e-11 (the floor r leaves) with
     Delta at z*'s to 1e-12. The start has no part along the pair, so freezing the pair keeps z* the solution.
--mutate=keep runs check 3 on the control's step, which keeps the pair: it must fail (exit 1).

    cd hp && python3 i1153/junk_call_check.py [--mutate=keep]
"""
import os
import sys

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

N = 40


class Plant:
    """F(z) = J (z - z*) + r + q(z), its f64 LU at the last newton_mixed call"""

    def __init__(self, seed=3):
        rng = np.random.default_rng(seed)
        U = np.linalg.qr(rng.standard_normal((N, N)))[0]
        X = np.linalg.qr(rng.standard_normal((N, N)))[0]
        X[-1, :2] = 0.0                                   # the pair: no Delta component
        X = np.linalg.qr(X)[0]
        X[:, :2] /= np.linalg.norm(X[:, :2], axis=0)
        sig = np.r_[1e-17, 1e-16, 1e-6, np.linspace(0.5, 3, N - 3)]
        self.J = U @ np.diag(sig) @ X.T
        self.X, self.U, self.sig = X, U, sig
        self.zs = rng.standard_normal(N)
        self.r = 1e-12 * U[:, 0]
        self.size = N
        self.m = 10 ** 6                                  # above DENSE_M_MAX: newton_solve's retry is the f64 one
        self.lu = None

    def F(self, z):
        e = z - self.zs
        a = self.X[:, :2].T @ e
        q = np.zeros(N)
        q[5] = 0.5e-8 * float(a @ a)                       # motion along the pair costs 5e-9 |a|^2 on a regular row
        return self.J @ e + self.r + q

    def residual(self, zh, zl):
        return self.F(np.asarray(zh) + np.asarray(zl)), np.zeros(N)

    def newton_mixed(self, zh, zl, **kw):
        z = np.asarray(zh) + np.asarray(zl)
        Fh = self.F(z)
        self.lu = sl.lu_factor(self.J)
        d = -sl.lu_solve(self.lu, Fh)
        p = np.abs(np.diag(self.lu[0]))
        return d, np.zeros(N), Fh, np.zeros(N), float(p.min()), float(p.max())

    def lu_solve(self, v, zl):
        return sl.lu_solve(self.lu, np.asarray(v)), np.zeros(N)

    def lu_solve_t(self, v, zl):
        return sl.lu_solve(self.lu, np.asarray(v), trans=1), np.zeros(N)


def main():
    mutate = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--mutate=")), "none")
    if mutate not in ("none", "keep"):
        sys.exit("--mutate takes keep")
    from hpkernel.driver import newton_solve
    from pilot import junk_call
    s = Plant()
    e0 = 1e-3 * np.random.default_rng(7).standard_normal(N)
    z0 = s.zs + e0 - s.X[:, :2] @ (s.X[:, :2].T @ e0)    # no part along the pair: freezing it keeps z* the solution
    zh, zl = z0.copy(), np.zeros(N)
    ok = True

    a1, b1, h1 = junk_call(s, zh, zl, 1e-28, 6, 1e-9, keep=True)
    a2, b2, h2 = newton_solve(s, zh, zl, tol=1e-28, it_max=1, verbose=False, jac="f64", engine="py")
    same = np.array_equal(a1, a2) and np.array_equal(b1, b2) and h1[-1].get("lam") == h2[-1].get("lam")
    print(f"1. keep against newton_solve: state {'identical' if same else 'DIFFERENT'}, lam {h1[-1].get('lam')} "
          f"and {h2[-1].get('lam')}")
    ok &= same

    full = h1[-1]["dz_full"]
    print(f"2. plain first step: max|dz| {full:.3e} (bar: above 1e3)")
    ok &= full > 1e3

    keep = mutate == "keep"
    Fs, steps = [], []
    for c in range(3):
        before = zh + zl
        zh, zl, h = junk_call(s, zh, zl, 1e-28, 6, 1e-9, keep=keep)
        rec = h[-1]
        steps.append((zh + zl) - before)
        Fs.append(float(np.abs(s.F(zh + zl)).max()))
        print(f"   call {c + 1}: removed {rec.get('junk')} (sigma {', '.join(f'{x:.1e}' for x in rec.get('junk_sigma', []))}), "
              f"Delta-carrying kept ({', '.join(f'{x:.1e}' for x in rec.get('weak_kept_sigma', []))}), "
              f"max|dz| {rec.get('dz_full', 0):.2e} -> {rec.get('dz', float('nan')):.2e}, lam {rec.get('lam')}, |F| {Fs[-1]:.2e}")
        if c == 0:
            jsig = rec.get("junk_sigma", [])
            kept = rec.get("weak_kept_sigma", [])
            along = float(np.abs(s.X[:, :2].T @ steps[0]).max() / rec["dz_full"])
            c3a = len(jsig) >= 2 and max(sorted(jsig)[:2]) < 1e-14 and any(abs(np.log10(x) + 6) < 0.5 for x in kept)
            c3b = along < 1e-14
            print(f"3a. pair removed, the 1e-6 direction kept: {'yes' if c3a else 'NO'}; 3b. step along the pair "
                  f"{along:.1e} of the full step (bar 1e-14): {'pass' if c3b else 'FAIL'}")
            ok &= c3a and c3b
    dD = abs(float((zh + zl)[-1] - s.zs[-1]))
    c3c = Fs[-1] < 1e-11 and dD < 1e-12
    print(f"3c. after 3 calls |F| {Fs[-1]:.2e} (bar 1e-11), |Delta - Delta*| {dD:.1e} (bar 1e-12): {'pass' if c3c else 'FAIL'}")
    ok &= c3c
    print("junk_call_check: " + ("PASS" if ok else "FAIL") + (f" (mutate={mutate})" if mutate != "none" else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
