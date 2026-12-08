"""
Real-axis check of dss_c.py against solver/dss.py (unchanged) at the same N, Kc, Ks, nodes and RK step counts.

Code equivalence (every line must pass):
  (a) the RK step counts of dss.py at the state's Delta equal the frozen ones; dss.py's residual equals the frozen
      subclass's bit for bit
  (b) residual of dss_c at the same z (complex dtype) against dss.py's: max |F_c - F_r| < TOL_F
  (c) Jacobian of dss_c (forward differences, dss.py's step) against dss.py's. The two residuals differ by dF in
      rounding, so the columns differ by dF / h: the bound is 3 dF / h_min / max|J|, fixed before the run
  (d) one truncated-pseudo-inverse Newton step from the same start with the same J (dss.py's) applied to F_c and to F_r:
      the Delta of the two steps differ by (J+ (F_c - F_r))_Delta
  (e) controls: dss_c at n + 1e-6 must fail (b); at n + 1e-3 must fail (c); mutate="conj" at real n must pass (b), since
      it is the identity there
Solve agreement (the issue's criterion, |Delta_c - Delta_r| < 1e-12 and |Im Delta_c| < 1e-13):
  (f) Newton from the same perturbed start with each code's own Jacobian. Delta of a floor-limited solve is only as
      determined as the nearly singular directions of J allow, so the same solve of dss.py from other starts is
      the reference spread. The criterion is reported as met or not met against the issue's tolerances, not loosened.

usage: python3 check_real_axis.py STATE.npz [--shift 1e-5] [--cut 1e-9] [--seed 1] [--control]
Exit status 1 when a check fails, or the solve agreement is not met (with --control: when the control does not fire).
"""
import argparse, sys, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from dss import DSSMulti                        # noqa: E402
from dss_frozen import DSSMultiFrozen           # noqa: E402
from dss_c import DSSMultiC, newton_floor       # noqa: E402
from real_baseline import NODES, KW             # noqa: E402

TOL_F = 1e-13            # residual agreement, absolute
TOL_DELTA = 1e-12        # the issue's
TOL_IM = 1e-13           # the issue's


def start_from(z, shift, seed):
    rng = np.random.default_rng(seed)
    z0 = z + shift * rng.standard_normal(len(z)) * np.maximum(np.abs(z), 1e-2)
    z0[-1] = z[-1] + shift
    return z0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("--shift", type=float, default=1e-5, help="relative size of the start's perturbation")
    ap.add_argument("--cut", type=float, default=1e-9, help="Newton drops singular values below cut * the largest")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--control", action="store_true")
    a = ap.parse_args()
    d = np.load(a.state)
    z, N = np.real(d["z"]), int(d["N"])
    # a march state (real-axis solve of march_imD.py) carries D_re and the Delta_ref of its RK counts
    D = float(d["D_re"]) if "D_re" in d.files else float(str(d["D"]))
    Dl = float(d["Delta_ref"]) if "Delta_ref" in d.files else float(z[-1])
    print(f"state {os.path.basename(a.state)}: N {N}  D {D!r}  Delta {z[-1]!r}  Delta_ref {Dl!r}  max|Im z| {np.max(np.abs(np.imag(d['z']))):.3e}")
    Sr = DSSMulti(nodes=NODES, n=D - 2, N=N, **KW)
    Sf = DSSMultiFrozen(NODES, Dl, n=D - 2, N=N, **KW)
    Sc = DSSMultiC(NODES, D - 2, N=N, Delta_ref=Dl, **KW)
    ok = True

    # (a) step counts and the frozen subclass's residual
    om = np.array([2 * np.pi / float(z[-1])])
    cr = [Sr.nseg(NODES[i], NODES[i + 1], om) for i in range(len(NODES) - 1)]
    cf = [Sf.nseg(NODES[i], NODES[i + 1]) for i in range(len(NODES) - 1)]
    cc = [Sc.nseg(NODES[i], NODES[i + 1]) for i in range(len(NODES) - 1)]
    Fr = Sr.residual(z[None, :])[0]
    Ff = Sf.residual(z[None, :])[0]
    # the frozen subclass at Delta(state) has dss.py's own counts (nseg and the integrate_u steps), so it must reproduce
    # dss.py's residual bit for bit; the reference below is then dss.py's code at the counts of Delta_ref, which the
    # state's Delta can leave (the march fixes them by the seed)
    Fo = DSSMultiFrozen(NODES, float(z[-1]), n=D - 2, N=N, **KW).residual(z[None, :])[0]
    print(f"(a) nseg dss.py {cr}  frozen {cf}  dss_c {cc}  max|F_dss - F_frozen(Delta state)| = {np.max(np.abs(Fr - Fo)):.3e}  "
          f"max|F_dss - F_frozen(Delta_ref)| = {np.max(np.abs(Fr - Ff)):.3e}")
    ok_a = cf == cc and np.array_equal(Fr, Fo)
    if not np.array_equal(Fr, Ff):
        print("    dss.py's own counts at Delta(state) differ from those of Delta_ref; the reference below is dss.py at Delta_ref's counts")
    Fr = Ff
    print("    " + ("pass" if ok_a else "FAIL"))
    ok &= ok_a

    # (b) residual at the same z
    zc = z.astype(complex)
    Fc = Sc.residual(zc[None, :])[0]
    dF = float(np.max(np.abs(Fc - Fr)))
    print(f"(b) |F|max = {np.max(np.abs(Fr)):.3e}  max|F_c - F_r| = {dF:.3e} (tol {TOL_F:.0e})  max|Im F_c| = {np.max(np.abs(Fc.imag)):.3e}")
    ok_b = dF < TOL_F
    print("    " + ("pass" if ok_b else "FAIL"))
    ok &= ok_b

    # (c) Jacobian at the same z, same scheme as dss.py (forward, relative step 1e-7)
    _, Jr = Sf.jacobian(z)
    _, Jc = Sc.jacobian(zc, eps=1e-7, central=False)
    scale = float(np.max(np.abs(Jr)))
    dJ = float(np.max(np.abs(Jc - Jr))) / scale
    boundJ = 3 * dF / 1e-7 / scale
    print(f"(c) max|J_c - J_r| / max|J_r| = {dJ:.3e}  bound 3 dF / h / max|J| = {boundJ:.3e}  "
          f"max|Im J_c| / max|J_r| = {np.max(np.abs(Jc.imag)) / scale:.3e}")
    ok_c = dJ < boundJ
    print("    " + ("pass" if ok_c else "FAIL"))
    ok &= ok_c
    # the columns differ by (dF_j - dF) / h_j with dF_j the residual difference at the perturbed point, so a start whose
    # residual is at rounding level (dF ~ 1e-15) can have dF_j well above the dF the bound uses; measured, not a verdict
    hj = 1e-7 * np.maximum(1.0, np.abs(z))
    Zb = np.repeat(z[None, :], len(z), axis=0) + np.diag(hj)
    dFp = float(np.max(np.abs(Sc.residual(Zb.astype(complex)) - Sf.residual(Zb))))
    bound_p = (dFp + dF) / float(np.min(hj)) / scale
    print(f"    measured: max|F_c - F_r| over the Jacobian's perturbed points = {dFp:.3e}  (dF_j + dF) / h / max|J| = {bound_p:.3e}  "
          f"the J difference {dJ:.3e} is " + ("within" if dJ <= bound_p else "ABOVE") + " it")

    # (d) one step, same J
    z0 = start_from(z, a.shift, a.seed)
    F0r = Sf.residual(z0[None, :])[0]
    F0c = Sc.residual(z0.astype(complex)[None, :])[0]
    _, J0 = Sf.jacobian(z0)
    sr = np.linalg.lstsq(J0, -F0r, rcond=a.cut)[0]
    sc = np.linalg.lstsq(J0, -F0c, rcond=a.cut)[0]
    dstep = abs(sc[-1] - sr[-1])
    print(f"(d) same start, same J, one step: max|F_c - F_r| at the start {np.max(np.abs(F0c - F0r)):.3e}  "
          f"|step Delta_c - step Delta_r| = {dstep:.3e}  max|step_c - step_r| = {np.max(np.abs(sc - sr)):.3e}  (tol {TOL_DELTA:.0e})")
    ok_d = dstep < TOL_DELTA
    print("    " + ("pass" if ok_d else "FAIL"))
    ok &= ok_d

    # (e) controls
    Sw = DSSMultiC(NODES, D - 2 + 1e-6, N=N, Delta_ref=Dl, **KW)
    dFw = float(np.max(np.abs(Sw.residual(zc[None, :])[0] - Fr)))
    Sw3 = DSSMultiC(NODES, D - 2 + 1e-3, N=N, Delta_ref=Dl, **KW)
    _, Jw3 = Sw3.jacobian(zc, eps=1e-7, central=False)
    dJw = float(np.max(np.abs(Jw3 - Jr))) / scale
    Sm = DSSMultiC(NODES, D - 2, N=N, Delta_ref=Dl, mutate="conj", **KW)
    dFm = float(np.max(np.abs(Sm.residual(zc[None, :])[0] - Fr)))
    print(f"(e) control n + 1e-6: max|F_c - F_r| = {dFw:.3e} (must exceed {TOL_F:.0e});  "
          f"n + 1e-3: J difference {dJw:.3e} (must exceed {boundJ:.2e});  conj at real n: {dFm:.3e} (must be below {TOL_F:.0e})")
    fires = dFw > TOL_F and dJw > boundJ
    print("    " + ("controls fire" if fires else "CONTROL DID NOT FIRE"))
    if a.control:
        sys.exit(0 if fires else 1)
    ok &= fires and dFm < TOL_F

    # (f) solves from the same start; dss.py's own spread over other starts is the reference
    zr, hr, sr_ = newton_floor(Sf, z0, maxit=14, verbose=False, floor_from=1e-8, cut=a.cut)
    zcN, hc, sc_ = newton_floor(Sc, z0.astype(complex), maxit=14, verbose=False, floor_from=1e-8, cut=a.cut)
    print(f"(f) real:    {sr_} iters {len(hr) - 1} max|F| {hr[-1][0]:.3e}  Delta = {zr[-1]!r}")
    print(f"    complex: {sc_} iters {len(hc) - 1} max|F| {hc[-1][0]:.3e}  Delta = {zcN[-1]!r}")
    dd = abs(zcN[-1] - zr[-1])
    spread = []
    for seed in (a.seed + 1, a.seed + 2):
        zs, hs, _ = newton_floor(Sf, start_from(z, a.shift, seed), maxit=14, verbose=False, floor_from=1e-8, cut=a.cut)
        spread.append(zs[-1])
        print(f"    dss.py from seed {seed}: max|F| {hs[-1][0]:.3e}  Delta = {zs[-1]!r}")
    ref = max(abs(x - zr[-1]) for x in spread)
    print(f"    |Delta_c - Delta_r| = {dd:.3e}  |Im Delta_c| = {abs(zcN[-1].imag):.3e}   "
          f"dss.py's own spread over starts {ref:.3e}   |Delta_r(solve) - Delta(state)| = {abs(zr[-1] - z[-1]):.3e}")
    met = dd < TOL_DELTA and abs(zcN[-1].imag) < TOL_IM
    print(f"    the issue's tolerances (|dDelta| < {TOL_DELTA:.0e}, |Im Delta| < {TOL_IM:.0e}): " + ("met" if met else "NOT MET"))
    ok &= met
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
