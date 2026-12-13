"""
March of dss_c along a polygon of waypoints in D, with complex unknowns throughout, ending where asked, on the cut at real D
included (#1232 Stage A, criteria.md A7 in I1232-dh370).

Each leg runs Marcher.advance (tangent predictor, sub-steps that grow by 1.5 after a solve of --grow_its iterations or fewer, halve
on failure, stop below 1/32 of the leg's largest step). A leg that changes Re D follows Re Delta in the RK counts (rounded to 0.01,
as march_cut.py does); a leg at fixed Re D holds the counts of the last solve. Success is the floor status with max|F| below --tol.

Every converged point is saved to OUTDIR/pts_<tag>/D<re>_<im>.npz with the Delta_ref its own solve used, and one line per solve goes
to OUTDIR/march_<tag>.jsonl. A point with Im D <= --diag_im also records the singular values of its Jacobian: the number below the
cut, the largest, and the smallest kept (their ratio is the conditioning of the step Newton takes there).

--conj_state 1 mirrors the state (z and D conjugated) so that a path in the lower half plane can start from an upper one.
--mutate conj puts conj(n) in one coupling term (#1225): a control for the analyticity checks.

usage: python3 march_path.py STATE.npz OUTDIR --tag T --path 5+2i,2.5+2i [--tol 1e-6] [--h_re 0.5] [--h_im 0.25] [--h0 0.25] [--maxit 24] [--grow_its 8] [--mutate conj]
Exit status 2 when a leg stops, with the converged points of the leg in the jsonl and the npz.
"""
import argparse, json, os, sys, time
import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from march_imD import DPS, Marcher                 # noqa: E402
from dss_c import DSSMultiC, newton_floor          # noqa: E402
from real_baseline import NODES, KW                # noqa: E402


class PathMarcher(Marcher):
    def __init__(self, z0, N, D0, Dl, a, outdir, tag, mutate=None):
        super().__init__(z0, N, D0, Dl, a, outdir, tag)
        self.mutate = mutate
        self.dref = Dl
        self.ptdir = os.path.join(outdir, f"pts_{tag}")
        os.makedirs(self.ptdir, exist_ok=True)

    def S(self, D, Dl):
        return DSSMultiC(NODES, D - 2, N=self.N, Delta_ref=Dl, mutate=self.mutate, **KW)

    def solve(self, z, D, track=False):
        Dl = self.dref = round(z[-1].real, 2) if track else self.Dl
        zz, h, st = newton_floor(self.S(D, Dl), z.astype(complex), maxit=self.a.maxit, verbose=False, floor_from=1e-8, cut=self.a.cut,
                                project=(lambda x: x.real.astype(complex)) if self.a.real else None)
        ok = st == "floor" and h[-1][0] < self.a.tol
        if ok:
            np.savez(os.path.join(self.ptdir, f"D{D.real:.6f}_{D.imag:+.6f}.npz"), z=zz, D_re=D.real, D_im=D.imag, N=self.N,
                     Delta_ref=Dl)
        return zz, h, st, ok

    def tangent(self, z, D, dref):
        _, J = self.S(D, dref).jacobian(z)
        dl = 1e-4
        Fp = self.S(D + dl, dref).residual(z[None, :])[0]
        Fm = self.S(D - dl, dref).residual(z[None, :])[0]
        return np.linalg.lstsq(J, -(Fp - Fm) / (2 * dl), rcond=self.a.cut)[0]

    def record(self, D, zz, h, st, ok, dt, kind):
        dl = zz[-1]
        rec = dict(tag=self.tag, kind=kind, N=self.N, mutate=self.mutate, Delta_ref=self.dref, D_re=D.real, D_im=D.imag, ok=bool(ok),
                   status=st, Delta_re=dl.real, Delta_im=dl.imag, iters=len(h) - 1, maxF=h[-1][0], seconds=dt,
                   hist=[[x[0], x[1].real, x[1].imag] for x in h])
        if ok and D.imag <= self.a.diag_im:
            s = np.linalg.svd(self.S(D, self.dref).jacobian(zz)[1], compute_uv=False)
            kept = s[s > self.a.cut * s[0]]
            rec.update(sv_max=float(s[0]), sv_kept_min=float(kept[-1]), n_below_cut=int(len(s) - len(kept)))
        self.log.write(json.dumps(rec) + "\n")
        self.log.flush()
        extra = f"  kept {rec['sv_kept_min'] / rec['sv_max']:.1e} below {rec['n_below_cut']}" if "sv_max" in rec else ""
        print(f"{kind:>6} D = {D.real:g}{D.imag:+g}i  {'ok  ' if ok else 'FAIL'} {st:>6} it {len(h) - 1:>2} max|F| {h[-1][0]:.2e}  "
              f"Delta = {dl.real:.12f}{dl.imag:+.12f}i  {dt:.0f} s{extra}", flush=True)
        return rec


def point(s):
    return complex(s.replace("i", "j"))


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--path", required=True, help="waypoints, e.g. 5+2i,2.5+2i,2.5+0i")
    ap.add_argument("--h_re", type=float, default=0.5)
    ap.add_argument("--h_im", type=float, default=0.25)
    ap.add_argument("--h0", type=float, default=0.25, help="the first sub-step of the march")
    ap.add_argument("--grow_its", type=int, default=8)
    ap.add_argument("--real", type=int, default=0, help="project every Newton iterate onto the real states (real D only)")
    ap.add_argument("--halve_its", type=int, default=None, help="the next sub-step halves after a converged solve of more iterations than this")
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--maxit", type=int, default=24)
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--diag_im", type=float, default=0.3)
    ap.add_argument("--conj_state", type=int, default=0)
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    a.shifted, a.tol_shifted = 0, 1e-8
    d = np.load(a.state)
    z, N = d["z"].astype(complex), int(d["N"])
    D0 = complex(float(d["D_re"]), float(d["D_im"]))
    if a.conj_state:
        z, D0 = z.conj(), D0.conjugate()
    os.makedirs(a.outdir, exist_ok=True)
    M = PathMarcher(z, N, D0.real, float(d["Delta_ref"]), a, a.outdir, a.tag, a.mutate)
    cur, h = [(D0, z)], a.h0
    for ws in a.path.split(","):
        D1 = point(ws)
        track = D1.real != cur[-1][0].real
        if not track:
            M.Dl = M.dref
        M.hmax = a.h_re if track else a.h_im
        h = min(h, M.hmax)
        cur, h = M.advance(cur, D1, "re" if track else "im", h, M.hmax / 32, track=track)
        if cur is None:
            print(f"STOPPED on the leg to {ws}; the converged points are in pts_{a.tag}", flush=True)
            sys.exit(2)
        print(f"REACHED {ws}  Delta = {cur[-1][1][-1]}", flush=True)
        cur = [cur[-1]]
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
