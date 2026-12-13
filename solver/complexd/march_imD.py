"""
March of the DSS solution into complex D with dss_c, seeded from a converged real state, and its difference from the
cut formula's continuation (formula_cont.py).

  Im march   at Re D = RE:  Im D = 0.25, 0.5, 1, 2, each seeded from the last (linear predictor from the last two points)
  Re marches at Im D = 1 from (RE, 1): Re D = 5 and 20 in steps of 1, each seeded from the last

A step is Newton (truncated pseudo-inverse, floor rule) for at most 12 iterations; it succeeds when it ends on the floor
rule below --tol. A failed step is halved once (the midpoint, then the target); a second failure stops that march and is
recorded with its D. --shifted 1 solves F - F(real state) = 0 instead of F = 0 (dss_c.Shifted), so that Newton is not
stopped by the real state's floor; it applies to the Im march only.

--adaptive 1 replaces the strict halve-once rule by sub-steps along the march: the seed of each is the tangent of the last
solution (z' = -J+ dF/dD, J at the last solution, dF/dD a central difference of the residual in D), the step grows by 1.5
after a solve of three iterations or fewer and halves after a failure, and the march stops when the step falls below
1/32 of its first value. The target points are visited exactly. The strict rule is the issue's; Newton from a seed
at the last solution fails at Im D = 0.25 and 0.125 (march_N48_plain.jsonl), so the sub-steps are an addition.

Each point is one line of the jsonl: D, Delta, the formula's Delta_f (mpmath, 25 digits), the difference, the Newton
history, the status. The solved states are saved as npz beside it.

usage: python3 march_imD.py STATE.npz OUTDIR [--shifted 0|1] [--which im,re5,re20] [--tol 1e-7] [--maxit 12] [--adaptive 1]
                           [--grow_its 3] [--start_state march_*.npz] [--tag T] [--real_to RE [--dref X]]

--real_to RE marches the same way along the real axis from the state's D to Re D = RE (sub-steps from the tangent, the RK
counts following Re Delta), then solves once more with the RK counts of --dref. The Delta there less the formula's is the
real-axis error of the discretization that a complex solve at that Re D carries (march_table.py's offset).
"""
import argparse, json, os, sys, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss_c import DSSMultiC, Shifted, newton_floor     # noqa: E402
from real_baseline import NODES, KW, resample          # noqa: E402
from refine_N import parities, odd_even                # noqa: E402
from formula_cont import DPS, Formula                  # noqa: E402


def resample_c(full, N):
    return resample(full.real, N) + 1j * resample(full.imag, N)


def resample_z(z, N, N2):
    H, H2 = N // 2, N2 // 2
    out = []
    for i, par in enumerate(parities(len(NODES))):
        out.append(resample_c(odd_even(z[i * H:(i + 1) * H], par), N2)[:H2])
    return np.concatenate(out + [[z[-1]]])


class Marcher:
    def __init__(self, z0, N, D0, Dl, a, outdir, tag):
        self.N, self.Dl, self.a, self.outdir, self.tag = N, Dl, a, outdir, tag
        self.f = Formula()
        self.shifted = bool(a.shifted)
        self.hmax = 1.0
        if self.shifted:
            self.F0 = DSSMultiC(NODES, D0 - 2, N=N, Delta_ref=Dl, **KW).residual(z0[None, :].astype(complex))[0]
        self.log = open(os.path.join(outdir, f"march_{tag}.jsonl"), "a")

    def solve(self, z, D, track=False):
        # RK counts follow Re Delta of the seed (rounded to 0.01) along the Re marches, where Delta moves by tens of
        # percent; at fixed Re D they stay those of the real state, which keeps F0 of the shifted solve valid
        Dl = self.dref = round(z[-1].real, 2) if track else self.Dl
        S = DSSMultiC(NODES, D - 2, N=self.N, Delta_ref=Dl, **KW)
        if self.shifted:
            S = Shifted(S, self.F0)
        ff = 1e-11 if self.shifted else 1e-8
        zz, h, st = newton_floor(S, z.astype(complex), maxit=self.a.maxit, verbose=False, floor_from=ff, cut=self.a.cut)
        ok = st == "floor" and h[-1][0] < (self.a.tol_shifted if self.shifted else self.a.tol)
        return zz, h, st, ok

    def record(self, D, zz, h, st, ok, dt, kind):
        Dm = self.f.D(repr(D.real), repr(D.imag))
        Df = self.f.value(Dm)
        dl = zz[-1]
        rec = dict(tag=self.tag, kind=kind, N=self.N, Delta_ref=self.dref, D_re=D.real, D_im=D.imag, ok=bool(ok), status=st,
                   Delta_re=dl.real, Delta_im=dl.imag, Delta_f_re=mp.nstr(Df.real, 25), Delta_f_im=mp.nstr(Df.imag, 25),
                   diff_re=float(dl.real - Df.real), diff_im=float(dl.imag - Df.imag), diff_abs=float(abs(dl - complex(Df))),
                   iters=len(h) - 1, maxF=h[-1][0], hist=[[x[0], x[1].real, x[1].imag] for x in h], seconds=dt)
        self.log.write(json.dumps(rec) + "\n")
        self.log.flush()
        print(f"{kind:>6} D = {D.real:g}{D.imag:+g}i  {'ok  ' if ok else 'FAIL'} {st:>6} it {len(h) - 1:>2} max|F| {h[-1][0]:.2e}  "
              f"Delta = {dl.real:.12f}{dl.imag:+.12f}i  Delta - Delta_f = {rec['diff_re']:+.3e}{rec['diff_im']:+.3e}i  {dt:.0f} s", flush=True)
        return rec

    def step(self, hist_pts, D_to, kind, track=False):
        """One march step from the last point of hist_pts [(s, z)] to D_to; halved once on failure. Returns the new
        list of points, or None when the second attempt fails (recorded)."""
        (D1, z1) = hist_pts[-1]
        pred = z1
        if len(hist_pts) > 1:
            (D0, z0) = hist_pts[-2]
            pred = z1 + (z1 - z0) * ((D_to - D1) / (D1 - D0))
        t = time.time()
        zz, h, st, ok = self.solve(pred, D_to, track)
        self.record(D_to, zz, h, st, ok, time.time() - t, kind)
        if ok:
            return hist_pts + [(D_to, zz)]
        mid = (D1 + D_to) / 2
        print(f"       step {D1} -> {D_to} failed, halved once", flush=True)
        pts = hist_pts
        for Dn in (mid, D_to):
            (Da, za) = pts[-1]
            pred = za
            if len(pts) > 1:
                (Db, zb) = pts[-2]
                pred = za + (za - zb) * ((Dn - Da) / (Da - Db))
            t = time.time()
            zz, h, st, ok = self.solve(pred, Dn, track)
            self.record(Dn, zz, h, st, ok, time.time() - t, kind + "/half")
            if not ok:
                print(f"       second failure at D = {Dn}: this march stops", flush=True)
                return None
            pts = pts + [(Dn, zz)]
        return pts

    def tangent(self, z, D, dref):
        """dz/dD at the solution z of D: -J+ dF/dD with the cut pseudo-inverse."""
        S = DSSMultiC(NODES, D - 2, N=self.N, Delta_ref=dref, **KW)
        _, J = S.jacobian(z)
        dl = 1e-4
        Fp = DSSMultiC(NODES, D - 2 + dl, N=self.N, Delta_ref=dref, **KW).residual(z[None, :])[0]
        Fm = DSSMultiC(NODES, D - 2 - dl, N=self.N, Delta_ref=dref, **KW).residual(z[None, :])[0]
        return np.linalg.lstsq(J, -(Fp - Fm) / (2 * dl), rcond=self.a.cut)[0]

    def advance(self, pts, D_to, kind, h, hmin, track=False):
        """Sub-steps of length at most h from the last point of pts to D_to along the straight line. Returns the new
        points and h, or (None, h) when the step falls below hmin."""
        while abs(pts[-1][0] - D_to) > 1e-12:
            (D1, z1) = pts[-1]
            dist = abs(D_to - D1)
            Dn = D_to if h >= dist - 1e-12 else D1 + h * (D_to - D1) / dist
            dref = round(z1[-1].real, 2) if track else self.Dl
            pred = z1 + (Dn - D1) * self.tangent(z1, D1, dref)
            t = time.time()
            zz, hh, st, ok = self.solve(pred, Dn, track)
            self.record(Dn, zz, hh, st, ok, time.time() - t, kind)
            if ok:
                pts = pts + [(Dn, zz)]
                if len(hh) - 1 <= self.a.grow_its:
                    h = min(h * 1.5, self.hmax)
                elif getattr(self.a, "halve_its", None) is not None and len(hh) - 1 > self.a.halve_its:
                    h /= 2
            else:
                h /= 2
                if h < hmin:
                    print(f"       step below {hmin:g} at D = {Dn}: this march stops", flush=True)
                    return None, h
        return pts, h

    def save(self, D, z):
        f = os.path.join(self.outdir, f"march_{self.tag}_D{D.real:g}_{D.imag:+g}.npz")
        np.savez(f, z=z, D_re=D.real, D_im=D.imag, N=self.N, Delta_ref=self.Dl)


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--shifted", type=int, default=0)
    ap.add_argument("--which", default="im,re5,re20")
    ap.add_argument("--cut", type=float, default=1e-9)
    ap.add_argument("--maxit", type=int, default=12)
    ap.add_argument("--tol", type=float, default=1e-7)
    ap.add_argument("--tol_shifted", type=float, default=1e-8)
    ap.add_argument("--im", default="0.25,0.5,1,2")
    ap.add_argument("--N", type=int, default=None, help="resample the state to this N first")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--adaptive", type=int, default=0)
    ap.add_argument("--grow_its", type=int, default=3, help="the sub-step grows after a solve of at most this many iterations")
    ap.add_argument("--start_state", default=None, help="a march_*.npz at (RE, 1) to start the Re marches from")
    ap.add_argument("--real_to", type=float, default=None, help="march along the real axis to this Re D instead (the offset)")
    ap.add_argument("--dref", type=float, default=None, help="with --real_to: Delta_ref of the last solve at the target")
    ap.add_argument("--h_im", type=float, default=0.25, help="first sub-step in Im D")
    ap.add_argument("--h_re", type=float, default=1.0, help="first sub-step in Re D")
    a = ap.parse_args()
    d = np.load(a.state)
    z, N = d["z"].astype(complex), int(d["N"])
    # a refine_c.py state (a re-solved real state at another N) carries its RK counts' Delta_ref and its D as D_re
    D = float(d["D_re"]) if "D_re" in d.files else float(str(d["D"]))
    Dl = float(d["Delta_ref"]) if "Delta_ref" in d.files else float(d["z"][-1])
    if a.N and a.N != N:
        z, N = resample_z(z, N, a.N), a.N
    os.makedirs(a.outdir, exist_ok=True)
    tag = a.tag or f"N{N}_{'shifted' if a.shifted else 'plain'}" + ("_adaptive" if a.adaptive else "")
    M = Marcher(z, N, D, Dl, a, a.outdir, tag)
    which = a.which.split(",")
    if a.real_to is not None:
        which = []
        pts, _ = M.advance([(complex(D, 0), z)], complex(a.real_to, 0), "real", a.h_re, a.h_re / 32, track=True)
        if pts is None:
            raise SystemExit("the real march stopped")
        Dt, zt = pts[-1]
        if a.dref is not None:
            # the discretization of the complex solve at this Re D
            M.Dl = a.dref
            zz, hh, st, ok = M.solve(zt, Dt)
            M.record(Dt, zz, hh, st, ok, 0.0, "realfinal")
            zt = zz
        M.save(Dt, zt)
    base = [(complex(D, 0), z)]
    at_im1 = None
    if "im" in which:
        pts, h = base, a.h_im
        M.hmax = a.h_im
        for y in [float(s) for s in a.im.split(",")]:
            if a.adaptive:
                nxt, h = M.advance(pts, complex(D, y), "im", h, a.h_im / 32)
            else:
                nxt = M.step(pts, complex(D, y), "im")
            if nxt is None:
                break
            pts = nxt
            M.save(*pts[-1])
            if y == 1.0:
                at_im1 = pts[-1]
    if a.start_state:
        m = np.load(a.start_state)
        at_im1 = (complex(float(m["D_re"]), float(m["D_im"])), m["z"].astype(complex))
    if at_im1 is None and ("re5" in which or "re20" in which):
        raise SystemExit("the Re marches start from (RE, 1): run the Im march first or give --which im,...")
    for name, target in (("re5", 5.0), ("re20", 20.0)):
        if name not in which or a.shifted:
            continue
        pts = [at_im1]
        if a.adaptive:
            M.hmax = a.h_re
            nxt, _ = M.advance(pts, complex(target, 1.0), name, a.h_re, a.h_re / 32, track=True)
            if nxt is not None:
                M.save(*nxt[-1])
            continue
        sgn = 1.0 if target > D else -1.0
        re = D
        while abs(re - target) > 1e-12:
            re += sgn * 1.0
            nxt = M.step(pts, complex(re, 1.0), name, track=True)
            if nxt is None:
                break
            pts = nxt
            M.save(*pts[-1])


if __name__ == "__main__":
    main()
