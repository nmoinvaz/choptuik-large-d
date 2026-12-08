"""
Cauchy-Riemann check of dss_c.py at a point D0 (#1232 Stage A, C4 of criteria.md A7): the derivative of Delta in D must not depend on
the direction it is taken in. Delta at D0 +- h and D0 +- i h by Newton from the tangent predictor of the state at D0, for h and h/2;
the central difference of each direction is Richardson-extrapolated, (4 d_{h/2} - d_h) / 3, which removes the h^2 term. The two
extrapolated derivatives agree within --tol |Delta'| for an analytic residual. The noise of a difference quotient is
the largest floor over the points divided by 2 h; it is printed.

--mutate conj replaces n by its conjugate in one coupling term (#1225): analyticity is lost, the residual at real n is unchanged,
and the imaginary-direction solves differ, so the check must exit 1 under it (the state at D0 is the unmutated solve, which
the mutated one reaches by a Newton solve first when --mutate is given).

usage: python3 check_cr.py STATE.npz OUTDIR --tag T [--h 0.02] [--tol 1e-4] [--mutate conj]
Exit status 0 when the check passes, 1 otherwise, 2 when a solve fails.
"""
import argparse, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from march_path import PathMarcher                   # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--h", type=float, default=0.02)
    ap.add_argument("--tol", type=float, default=1e-4)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--maxit", type=int, default=12)
    ap.add_argument("--solve_tol", type=float, default=1e-6)
    a = ap.parse_args()
    cfg = argparse.Namespace(shifted=0, tol_shifted=1e-8, grow_its=5, diag_im=0.0, tol=a.solve_tol, cut=a.cut, maxit=a.maxit)
    d = np.load(a.state)
    z0, N = d["z"].astype(complex), int(d["N"])
    D0 = complex(float(d["D_re"]), float(d["D_im"]))
    os.makedirs(a.outdir, exist_ok=True)
    M = PathMarcher(z0, N, D0.real, float(d["Delta_ref"]), cfg, a.outdir, a.tag, a.mutate)
    M.dref = M.Dl
    if a.mutate:
        zz, h, st, ok = M.solve(z0, D0)                  # the state is the unmutated solve: converge the mutated one first
        M.record(D0, zz, h, st, ok, 0.0, "base")
        if not ok:
            print("the mutated base solve did not converge", flush=True)
            sys.exit(2)
        z0 = zz
    t0 = time.time()
    tang = M.tangent(z0, D0, M.Dl)
    vals, floors = {}, [0.0]
    for hh in (a.h, a.h / 2):
        for lab, step in (("re", hh), ("im", 1j * hh)):
            for sg in (1, -1):
                D = D0 + sg * step
                zz, hist, st, ok = M.solve(z0 + (D - D0) * tang, D)
                M.record(D, zz, hist, st, ok, time.time() - t0, f"{lab}{sg:+d}h{hh:g}")
                if not ok:
                    print(f"solve failed at {D}", flush=True)
                    sys.exit(2)
                vals[(lab, sg, hh)] = zz[-1]
                floors.append(hist[-1][0])
    der = {}
    for lab, step in (("re", 1.0), ("im", 1j)):
        dq = {hh: (vals[(lab, 1, hh)] - vals[(lab, -1, hh)]) / (2 * hh * step) for hh in (a.h, a.h / 2)}
        der[lab] = (4 * dq[a.h / 2] - dq[a.h]) / 3
        print(f"d{lab} Delta: h {a.h:g} {dq[a.h]!r}  h/2 {dq[a.h / 2]!r}  Richardson {der[lab]!r}", flush=True)
    rel = abs(der["re"] - der["im"]) / abs(der["re"])
    noise = max(floors) / (2 * a.h / 2)
    print(f"|d_re - d_im| / |d_re| = {rel:.3e}  (tol {a.tol:g}; noise of a quotient {noise:.1e}; floors up to {max(floors):.1e})")
    out = dict(D0=[D0.real, D0.imag], N=N, h=a.h, mutate=a.mutate, d_re=[der["re"].real, der["re"].imag],
               d_im=[der["im"].real, der["im"].imag], rel=rel, tol=a.tol, noise=noise, passed=bool(rel <= a.tol))
    json.dump(out, open(os.path.join(a.outdir, f"cr_{a.tag}.json"), "w"), indent=1)
    print("PASS" if rel <= a.tol else "FAIL")
    sys.exit(0 if rel <= a.tol else 1)


if __name__ == "__main__":
    main()
