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
  4. edge: with edge 4 the record holds junk_edge_sigma, w + 4 values from the same LU, and each value of the step's
     own window (junk_sigma and weak_kept_sigma) below 1e-2 times the wider window's w-th agrees with the wider
     window's value of the same rank to 1e-2 relative (Rayleigh-Ritz values near a window's top are not converged, and
     the wider window's are the better ones), and there is at least one such value;
  5. every field junk_call's record adds (junk, junk_sigma, weak_kept_sigma, junk_edge_sigma, dz_full, trials,
     junk_keep but the last) is one of pilot.STEP_KEYS, so the pilot's logged step keeps it, and trials holds one entry
     per line-search trial, its last at the accepted lam.
  6. sigma_floor: a second stand-in whose 1e-16 direction has Delta content (as a direction at the rounding floor
     can, its vector being rounding), with the part r of 1e-12 along both left vectors of the pair. With sigma_floor
     1e-12 both directions of the pair are removed and no direction below 1e-14 is kept, and after three calls |F| is
     at most 10 times the |F| that three calls reach with the exact planted pair removed in place of the computed one.
     That reference, not a fixed bar, is the limit here: the f64 LU's step at condition 1e17 stalls this stand-in near
     6e-10 even with the exact pair removed. The window's Ritz values above about 1e-9 are rounding (the 1e-6 one reads
     1e-8 or less), so they are not checked.
--mutate=keep runs check 3 on the control's step, which keeps the pair: it must fail (exit 1). --mutate=nocopy drops
junk_edge_sigma from the keys check 5 reads, --mutate=notrials drops trials from them, --mutate=edge scales the wider window's values by 1.1 before check 4,
and --mutate=nofloor runs check 6 with sigma_floor 0, which solves along the 1e-16 direction: each must fail (exit 1).

    cd hp && python3 i1153/junk_call_check.py [--mutate=keep|nocopy|notrials|edge|nofloor]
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

    def __init__(self, seed=3, noise_delta=False):
        rng = np.random.default_rng(seed)
        U = np.linalg.qr(rng.standard_normal((N, N)))[0]
        X = np.linalg.qr(rng.standard_normal((N, N)))[0]
        X[-1, :1 if noise_delta else 2] = 0.0             # the pair: no Delta component (noise_delta: the first only)
        X = np.linalg.qr(X)[0]
        X[:, :2] /= np.linalg.norm(X[:, :2], axis=0)
        sig = np.r_[1e-17, 1e-16, 1e-6, np.linspace(0.5, 3, N - 3)]
        self.J = U @ np.diag(sig) @ X.T
        self.X, self.U, self.sig = X, U, sig
        self.zs = rng.standard_normal(N)
        self.r = 1e-12 * (U[:, 0] + U[:, 1] if noise_delta else U[:, 0])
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
    if mutate not in ("none", "keep", "nocopy", "edge", "nofloor", "notrials"):
        sys.exit("--mutate takes keep, nocopy, edge, nofloor or notrials")
    from hpkernel.driver import newton_solve
    from pilot import STEP_KEYS, junk_call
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

    ze = s.zs + e0 - s.X[:, :2] @ (s.X[:, :2].T @ e0)
    _, _, he = junk_call(s, ze.copy(), np.zeros(N), 1e-28, 6, 1e-9, edge=4)
    re = he[-1]
    own = sorted(re.get("junk_sigma", []) + re.get("weak_kept_sigma", []))
    eg = [x * (1.1 if mutate == "edge" else 1.0) for x in re.get("junk_edge_sigma", [])]
    sep = [j for j, y in enumerate(own) if len(eg) >= len(own) and y < 1e-2 * eg[len(own) - 1]]
    agree = len(eg) == len(own) + 4 and len(sep) > 0 and all(abs(eg[j] - own[j]) <= 1e-2 * own[j] for j in sep)
    print(f"4. edge window: {len(eg)} values (want {len(own) + 4}); the {len(sep)} of the step's window below 1e-2 of "
          f"the wider window's {len(own)}th ({eg[len(own) - 1] if len(eg) >= len(own) else float('nan'):.2e}) against "
          f"it: {'agree' if agree else 'DIFFER'} to 1e-2")
    ok &= agree
    keys = tuple(k for k in STEP_KEYS if not (mutate == "nocopy" and k == "junk_edge_sigma")
                 and not (mutate == "notrials" and k == "trials"))
    added = [k for k in re if k in ("junk", "junk_sigma", "weak_kept_sigma", "junk_edge_sigma", "dz_full", "trials")]
    lost = [k for k in added if k not in keys]
    tr = re.get("trials", [])
    tr_ok = len(tr) >= 1 and tr[-1]["lam"] == re.get("lam") and all(t["F2"] > 0 for t in tr)
    print(f"5. junk_call's fields in the pilot's step keys: {'all' if not lost else 'MISSING ' + ', '.join(lost)}; "
          f"trials {len(tr)}, the last at lam {tr[-1]['lam'] if tr else None} (accepted {re.get('lam')}): {'ok' if tr_ok else 'BAD'}")
    ok &= len(added) == 6 and not lost and tr_ok

    s6 = Plant(noise_delta=True)
    print(f"6. stand-in with Delta content at sigma 1e-16: |Delta component| {abs(s6.X[-1, 1]):.2e}")
    z6 = s6.zs + e0 - s6.X[:, :2] @ (s6.X[:, :2].T @ e0)
    zh6, zl6 = z6.copy(), np.zeros(N)
    floor = 0.0 if mutate == "nofloor" else 1e-12
    for c in range(3):
        zh6, zl6, h6 = junk_call(s6, zh6, zl6, 1e-28, 6, 1e-9, sigma_floor=floor)
        r6 = h6[-1]
        if c == 0:
            jsig, kept = sorted(r6.get("junk_sigma", [])), r6.get("weak_kept_sigma", [])
        print(f"   call {c + 1}: removed {r6.get('junk')} (sigma {', '.join(f'{x:.1e}' for x in r6.get('junk_sigma', []))}), "
              f"kept ({', '.join(f'{x:.1e}' for x in r6.get('weak_kept_sigma', []))}), lam {r6.get('lam')}, "
              f"|F| {float(np.abs(s6.F(zh6 + zl6)).max()):.2e}")
    c6a = len(jsig) >= 2 and max(jsig[:2]) < 1e-14 and not any(x < 1e-14 for x in kept)
    F6 = float(np.abs(s6.F(zh6 + zl6)).max())
    import pilot
    T = np.linalg.qr(s6.X[:, :2])[0]
    computed = pilot.junk_subspace
    pilot.junk_subspace = lambda s_, w, dm, sigma_floor=0.0: (T, np.array([1e-17, 1e-16]), np.zeros(0))
    try:
        zhx, zlx = z6.copy(), np.zeros(N)
        for c in range(3):
            zhx, zlx, _ = junk_call(s6, zhx, zlx, 1e-28, 6, 1e-9)
    finally:
        pilot.junk_subspace = computed
    Fx = float(np.abs(s6.F(zhx + zlx)).max())
    c6b = F6 <= 10 * Fx
    print(f"6a. sigma_floor {floor:g}: the pair removed, nothing below 1e-14 kept: {'yes' if c6a else 'NO'}; 6b. after 3 calls "
          f"|F| {F6:.2e}, with the exact pair removed {Fx:.2e} (bar: at most 10 times it): {'pass' if c6b else 'FAIL'}")
    ok &= c6a and c6b
    print("junk_call_check: " + ("PASS" if ok else "FAIL") + (f" (mutate={mutate})" if mutate != "none" else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
