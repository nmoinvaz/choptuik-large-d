"""
Derivative check of dss_c.py against the cut formula's analytic derivative (planted truth).

Solve at D = Re + i eps from a converged real state and compare Im Delta / eps with dDelta_f/dD at Re (formula_cont.py,
mpmath, D from decimal strings). Delta(D + i eps) = Delta + i eps Delta' - eps^2 Delta'' / 2 - i eps^3 Delta''' / 6 + ...,
so Im Delta / eps = Delta' - eps^2 Delta''' / 6: the truncation shrinks with eps and the solve's noise in Im Delta
(rounding in the Jacobian and the floor of Newton) grows relative to it. The sweep shows both. Each row also gives
the same ratio of the formula's own Delta_f(D + i eps), which carries the same eps^2 term, so that column is free of it.

--mutate=conj replaces n by its conjugate in one term of the equations (analyticity is lost, the real axis is
unchanged); the check must exit 1 under it.

usage: python3 check_derivative.py STATE.npz [--eps 1e-6] [--sweep 1e-2,1e-3,1e-4,1e-5,1e-6] [--mutate conj]
                                   [--cut 1e-9] [--jeps 1e-5] [--jcentral 1] [--tol 1e-6]
Exit status 0 when the relative difference at --eps is below --tol, else 1.
"""
import argparse, os, sys, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC, Shifted, newton_floor     # noqa: E402
from real_baseline import NODES, KW           # noqa: E402
from formula_cont import DPS, Formula         # noqa: E402


def solve_at(z, N, D, eps_str, a, shifted):
    """Newton at D + i eps from the real state z. With `shifted`, the real state's residual (its floor) is removed
    from the equations. Returns the final state, the history and the status."""
    Dl = float(z[-1])
    S = DSSMultiC(NODES, complex(D - 2, float(eps_str)), N=N, Delta_ref=Dl, mutate=a.mutate, **KW)
    S.jac_eps, S.jac_central = a.jeps, bool(a.jcentral)
    if shifted:
        S0 = DSSMultiC(NODES, D - 2, N=N, Delta_ref=Dl, **KW)
        S = Shifted(S, S0.residual(z[None, :].astype(complex))[0])
    return newton_floor(S, z.astype(complex), maxit=a.maxit, verbose=False, floor_from=1e-8 if not shifted else 1e-11, cut=a.cut)


def real_fd(z, N, D, delta, a):
    """Central difference of the shifted real-axis solves at D +- delta: the solver's own dDelta/dD at this N."""
    out = []
    for sgn in (+1, -1):
        Dl = float(z[-1])
        S = DSSMultiC(NODES, D - 2 + sgn * delta, N=N, Delta_ref=Dl, mutate=a.mutate, **KW)
        S.jac_eps, S.jac_central = a.jeps, bool(a.jcentral)
        S0 = DSSMultiC(NODES, D - 2, N=N, Delta_ref=Dl, **KW)
        S = Shifted(S, S0.residual(z[None, :].astype(complex))[0])
        zz, h, st = newton_floor(S, z.astype(complex), maxit=a.maxit, verbose=False, floor_from=1e-11, cut=a.cut)
        out.append((zz[-1], h[-1][0], st))
    return (out[0][0] - out[1][0]).real / (2 * delta), out


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("--eps", default="1e-6", help="the check's eps (the issue's: 1e-6)")
    ap.add_argument("--sweep", default="1e-2,1e-3,1e-4,1e-5,1e-6")
    ap.add_argument("--realfd", default="1e-2,1e-3", help="deltas of the real-axis central differences")
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--jeps", type=float, default=1e-5)
    ap.add_argument("--jcentral", type=int, default=1)
    ap.add_argument("--maxit", type=int, default=14)
    ap.add_argument("--tol", type=float, default=1e-6)
    a = ap.parse_args()
    d = np.load(a.state)
    z, N, D = d["z"], int(d["N"]), float(str(d["D"]))
    f = Formula()
    D0 = f.D(repr(D))
    dform = f.deriv(D0)
    fl = np.max(np.abs(DSSMultiC(NODES, D - 2, N=N, Delta_ref=float(z[-1]), **KW).residual(z[None, :].astype(complex))[0]))
    print(f"state {os.path.basename(a.state)}  N {N}  D {D}  Delta {z[-1]!r}  floor {fl:.3e}")
    print(f"formula: Delta_f = {mp.nstr(f.value(D0), 17)}  dDelta_f/dD = {mp.nstr(dform, 17)}   mutate = {a.mutate}")
    print("plain: Newton on F (the floor rule ends it at the real state's floor); shifted: Newton on F - F(real state)")
    fd = {}
    for dl in a.realfd.split(","):
        t = time.time()
        r, out = real_fd(z, N, D, float(dl), a)
        fd[dl] = r
        print(f"real-axis shifted solves at D +- {dl}: dDelta/dD = {r:.15e}  rel diff vs formula {float(abs(r - dform.real) / abs(dform)):.3e}  "
              f"max|F| {out[0][1]:.1e} {out[1][1]:.1e}  {out[0][2]} {out[1][2]}   {time.time() - t:.0f} s", flush=True)
    rfd = fd[a.realfd.split(",")[-1]]
    print(f"{'eps':>8} {'mode':>8} {'Im Delta / eps':>22} {'rel vs formula':>15} {'rel vs real-axis':>17} {'rel vs Im Delta_f/eps':>22} "
          f"{'|Re Delta - Delta_f|':>21} {'status':>7} {'it':>3} {'max|F|':>9}")
    res = {}
    for e in a.sweep.split(",") + ([a.eps] if a.eps not in a.sweep.split(",") else []):
        for shifted in (False, True):
            t = time.time()
            zz, h, st = solve_at(z, N, D, e, a, shifted)
            Df = f.value(f.D(repr(D), e))
            r = zz[-1].imag / float(e)
            rel = float(abs(r - dform.real) / abs(dform))
            relr = abs(r - rfd) / abs(rfd)
            relf = float(abs(zz[-1].imag - Df.imag) / abs(Df.imag))
            dre = float(abs(zz[-1].real - Df.real))
            res[(e, shifted)] = (rel, relr)
            print(f"{e:>8} {'shifted' if shifted else 'plain':>8} {r:>22.15e} {rel:>15.3e} {relr:>17.3e} {relf:>22.3e} {dre:>21.3e} {st:>7} {len(h) - 1:>3} {h[-1][0]:>9.2e}   {time.time() - t:.0f} s", flush=True)
    rel, relr = res[(a.eps, True)]
    print(f"at eps = {a.eps} (shifted): relative difference vs the formula {rel:.3e}, vs the real-axis derivative at this N {relr:.3e}  (tol {a.tol:g})")
    print(f"  formula: {'PASS' if rel < a.tol else 'FAIL'}   real-axis: {'PASS' if relr < a.tol else 'FAIL'}")
    sys.exit(0 if rel < a.tol else 1)


if __name__ == "__main__":
    main()
