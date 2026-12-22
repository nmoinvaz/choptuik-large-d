"""The tuning's residual r_{+-3}(F_3, F_-3; A) of complex_amp.demixed in mpmath (#363): inner_mp.InnerMP's Taylor stepper and series, with the
two lateral rays of complex_amp.CInner.jumps2 (the lower one from its own series data), independent harmonics (no conjugate, no
absolute value), the de-mixing phase with its imaginary part and <F^2> = sum_mu F_mu F_-mu. M = 3.

    python3 complex_amp_mp.py compare RAW STALL [--dps=34 --order=40]   the residual at the last record of a stalled path, here and in
                                                                        double precision (complex_amp.demixed)
"""
import os
import sys
import time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import inner_mp as IM   # noqa: E402

M = 3


class CInnerMP(IM.InnerMP):
    def jumps2(self, r1, r0, p=40):
        """J_k(r1) = y+_k - y-_k on the k grid (list), each side from its own series at r0 e^{+-i phi}"""
        tol = mp.mpf(10) ** (-mp.mp.dps)
        phi = (mp.pi / 2 + IM.DELTA()) / 2
        r0 = mp.mpf(r0)
        sides, info = {}, {}
        Jn = int(mp.mpf("1.2") / (2 * r0 * r0)) + 40
        for sgn in (1, -1):
            u = mp.expj(sgn * phi)
            Y, jt, terr = self.series_at(r0 * u, J=Jn)
            Y, n1, y1 = self.advance(r0 * u, r1 * u, Y, p, tol)
            nseg = max(1, int(mp.ceil(phi / IM.ARC_DT)))
            steps, ymax, t = n1, y1, sgn * phi
            for kseg in range(nseg):
                t1 = sgn * phi * (nseg - kseg - 1) / nseg
                Y, nk, yk = self.advance(r1 * mp.expj(t), r1 * mp.expj(t1) if kseg < nseg - 1 else mp.mpf(r1), Y, p, tol)
                steps, ymax, t = steps + nk, max(ymax, yk), t1
            sides[sgn] = Y[0]
            info[sgn] = dict(jt=jt, terr=terr, steps=steps, ymax=ymax)
        return [sides[1][i] - sides[-1][i] for i in range(self.n)], info


def demixed_mp(A, F3, Fm3, r1, wf=1, NTH=64, p=40, margin=12):
    """[r_3, r_-3, r_1] of complex_amp.demixed(Fh_make(A, {3: (F3, Fm3)}, 3), 3, wf, (r1,))[r1] at the working precision"""
    import complex_amp as C
    w = IM.W0() * wf
    A, F3, Fm3, r1 = mp.mpc(A), mp.mpc(F3), mp.mpc(Fm3), mp.mpf(r1)
    Fh = {1: A / mp.mpc(0, 2), -1: -A / mp.mpc(0, 2), 3: F3, -3: Fm3}
    F2 = sum(Fh[mu] * Fh[-mu] for mu in Fh)
    r0 = C.r0_adapt(M, float(w), complex(F2), margin)        # the start radius is a choice, not part of the problem: the double's
    m = CInnerMP(M, w, Fh)
    Jd, info = m.jumps2(r1, r0, p)
    th = [2 * mp.pi * j / NTH for j in range(NTH)]
    kk = [k if k < NTH // 2 else k - NTH for k in range(NTH)]
    Fth = [sum(v * mp.expj(mu * t) for mu, v in Fh.items()) for t in th]
    F2h = [sum(Fth[j] ** 2 * mp.expj(-2 * mp.pi * j * k / NTH) for j in range(NTH)) / NTH for k in range(NTH)]
    Pi = [sum((F2h[k] / mp.mpc(0, kk[k]) if kk[k] != 0 else 0) * mp.expj(2 * mp.pi * j * k / NTH) for k in range(NTH)) / w for j in range(NTH)]
    L = m.L
    Jth = [sum(Jd[k + L] * mp.expj(k * t) for k in range(-M, M + 1) if k % 2) for t in th]
    g = [Jth[j] * mp.exp(-Pi[j]) for j in range(NTH)]
    sc = mp.exp(1 / (2 * r1 * r1)) * r1 ** (-2 * F2)
    out = []
    for nu in (3, -3, 1):
        qn = sum(g[j] * mp.expj(-2 * mp.pi * j * (nu % NTH) / NTH) for j in range(NTH)) / NTH
        out.append(qn * r1 ** mp.mpc(0, 2 * nu * w) * sc / (2 * mp.pi * abs(IM.Kp(mp.mpc(0, nu * w)))))
    return out, info


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    mp.mp.dps = int(opts.get("dps", 34))
    import complex_amp as C
    import complex_amp_jac as J
    if args[0] == "compare":
        # the point of a record: x, A, F_3, F_-3, r1 from complex_amp_jac.rec_point; args[1] = RAW dir, args[2] = stall index
        name = list(J.STALLS)[int(args[2])]
        q = J.stall_state(args[1], name)[-1]
        x, A, F3, Fm3, r1 = J.rec_point(q)
        t0 = time.time()
        r, info = demixed_mp(A, F3, Fm3, r1, p=int(opts.get("order", 40)))
        tm = time.time() - t0
        rd = C.demixed(C.Fh_make(A, {3: (F3, Fm3)}, M), M, 1.0, (r1,))[r1]
        print(f"{name}: dps {mp.mp.dps} order {opts.get('order', 40)}: {tm:.0f} s; steps {info[1]['steps']} {info[-1]['steps']}; series jt {info[1]['jt']} {info[-1]['jt']}")
        for nm, a, b in (("r_3", r[0], rd[3]), ("r_-3", r[1], rd[-3]), ("r_1", r[2], rd[1])):
            print(f"  {nm}: mp {mp.nstr(a, 12)}  double {complex(b)!r}  |diff|/|double| {float(abs(a - b) / abs(b)):.2e}")
        # where the root of the mp residual is: one Newton step from the double root with the exact double Jacobian (the step is
        # dz = -(J diag|p|)^-1 F_mp, relative to |p|), as the distance of the double-precision root from the mp one
        p = np.array([F3, Fm3])
        Fd, Jd = J.jac_eval(A, F3, Fm3, r1)
        Fm = np.array([complex(r[0]), complex(r[1])])
        dz = -np.linalg.solve(Jd * np.abs(p)[None, :], Fm)
        dz_d = -np.linalg.solve(Jd * np.abs(p)[None, :], Fd)
        U, S, Vh = np.linalg.svd(Jd * np.abs(p)[None, :])
        print(f"  mp Newton step from the double root, relative: {np.abs(dz).max():.2e} (the double's own residual gives {np.abs(dz_d).max():.2e}); "
              f"sigma {S[0]:.2e} {S[1]:.2e}")
        csv = os.path.join(HERE, "data", "complex_amp_mp.csv")
        new = not os.path.exists(csv)
        with open(csv, "a") as f:
            if new:
                f.write("stall,dps,order,seconds,rel_diff_r3,rel_diff_rm3,mp_newton_step_rel,double_newton_step_rel,sigma_strong,sigma_weak\n")
            f.write(f"{name.replace(',', ';')},{mp.mp.dps},{opts.get('order', 40)},{tm:.0f},{float(abs(r[0] - rd[3]) / abs(rd[3]))},"
                    f"{float(abs(r[1] - rd[-3]) / abs(rd[-3]))},{np.abs(dz).max()},{np.abs(dz_d).max()},{S[0]},{S[1]}\n")


if __name__ == "__main__":
    main()
