#!/usr/bin/env python3
"""#1154 (d), option (1): where and why the Hermite-Obreshkov step's matrix turns singular on B2's path at M 16.

For y' = A y the step matrix is J = sum_j d_j h^j d y^(j)/d y = D(hA), with D(z) = sum d_j z^j the denominator of the
[k/(k+2)] Pade approximant of e^z (path.py). D has no zero in Re z <= 0, so J can turn singular only where h times an
eigenvalue of A reaches one of D's zeros in Re z > 0. Each diagnosed step (x_a -> x_b) prints, at its converged
point:

  - A = df/dy at x_b (the Jacobian of the order-1 Taylor coefficient) and its eigenvalues lambda; the three with the
    smallest |D(h lambda)|, with h lambda, the nearest zero of D and the leading field and harmonic of the eigenvector;
  - the check that J is D(hA) here: the eigenvalues mu of J against D(h lambda), the median over mu of the relative
    distance to the nearest D(h lambda); its control does the same with the numerator N in place of D. PASS when the
    median is below 0.1 and below a tenth of the control's;
  - the largest Re(h lambda) and the largest |h lambda|, with their eigenvectors' field and harmonic, the [k/(k+2)]
    approximant's error at the largest |h lambda| (its error constant times |z|^(2k+3), per unit amplitude), and the
    sum of the largest Re(h lambda) over the diagnosed steps in digits: how much the most growing mode amplifies an
    error carried into them;
  - with --svd=1, J's four smallest singular values (mpmath, 30 digits) and the weakest right vector's share in p, m
    and c and its two leading harmonics.

The path is path_tp.run's (Taylor-series starts, the same legs and points) with the arc's chords at --arc_eta (default
--eta) and, with --first_arc=F, the first arc chord F times as long. The run stops after the first unconverged step.

    python3 ho_sing.py --start=START.json [--xi1=0.10] [--eta=0.075] [--arc_eta=E] [--first_arc=F] [--k=20]
        [--svd=1] [--diag_from=3.0] [--trace_steps=N,N] [--out=FILE.json]

--trace_steps: before those steps, the step's Newton from ho_step's start with a fresh Jacobian at each iterate and full
steps, and the Jacobian's sensitivity to the difference step (trace_newton); the path then goes on with ho_step.
"""
import json
import math
import sys
import time

import mpmath as mp
import numpy as np
from flint import acb, acb_mat, arb

import path as PA
import path_tp as TP
import t2_core as C


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def fl(v):
    return float(abs(PA.mid(v)).mid())


def cplx(v):
    v = PA.mid(v)
    return complex(float(v.real.mid()), float(v.imag.mid()))


def harmonics(vec, M):
    """per field (p, m, c) of a lane vector: its norm share and amplitude per harmonic (|c_h| + |c_-h| on the 2M-point
    extension; p and m odd, c even)"""
    out = {}
    tot = math.sqrt(sum(abs(v) ** 2 for v in vec)) or 1.0
    for f, (lo, odd) in {"p": (0, True), "m": (M, True), "c": (2 * M, False)}.items():
        g = list(vec[lo:lo + M])
        full = g + [(-v if odd else v) for v in g]
        th = [math.pi * j / M for j in range(2 * M)]
        amp = {}
        for h in range(1 if odd else 0, M + 1, 2):
            cp = sum(full[j] * complex(math.cos(h * th[j]), -math.sin(h * th[j])) for j in range(2 * M)) / (2 * M)
            cm = sum(full[j] * complex(math.cos(h * th[j]), math.sin(h * th[j])) for j in range(2 * M)) / (2 * M)
            amp[h] = abs(cp) + (abs(cm) if h else 0.0)
        out[f] = (math.sqrt(sum(abs(v) ** 2 for v in g)) / tot, amp)
    return out


def lead(vec, M):
    """the field with the largest share, and its leading harmonic"""
    hs = harmonics(vec, M)
    f = max(hs, key=lambda k: hs[k][0])
    h = max(hs[f][1], key=lambda kk: hs[f][1][kk])
    return f, h, hs


def trace_newton(model, xa, Ta, xb, yp, k, its=6):
    """the step's Newton with a fresh Jacobian at every iterate and full steps, from the same start as ho_step:
    max|G|/scale after each; and at the start the forward-difference Jacobian at relative steps 2^-141 (series_jac's)
    against 2^-100, as the largest entry difference over the largest entry"""
    h = xb - xa
    nn, dd = PA.pade_exp(k)
    F_ = math.factorial
    wn = [nn[j] * F_(j) * h ** j for j in range(k + 1)]
    wd = [dd[j] * F_(j) * h ** j for j in range(k + 3)]
    rhs = PA.weighted(Ta, wn)
    scale = max(max(fl(v) for v in rhs), 1.0)

    def G(y):
        return [g - r for g, r in zip(PA.weighted(PA.taylor(model, xb, y, k + 2), wd), rhs)]
    st = dict(series=0)
    y, out = list(yp), []
    g = G(y)
    out.append(max(fl(v) for v in g) / scale)
    T0 = PA.taylor(model, xb, y, k + 2)
    n = len(y)
    jd = 0.0
    _, Jy, _ = PA.series_jac(model, xb, y, k + 2, st)
    J1 = PA.matmid(PA.wsum(wd, Jy))
    big = max(fl(J1[r_, c_]) for r_ in range(n) for c_ in range(n))
    for i in range(n):  # one column at a time at 2^-100
        e = arb(2) ** -100 * max(abs(PA.mid(y[i])).mid(), arb(1))
        yq = list(y)
        yq[i] = y[i] + e
        Tq = PA.taylor(model, xb, yq, k + 2)
        col = [sum((wd[j] * (PA.coef(a, j) - PA.coef(b, j)) for j in range(k + 3)), acb(0)) / e for a, b in zip(Tq, T0)]
        jd = max(jd, max(fl(col[r_] - J1[r_, i]) for r_ in range(n)))
    for it in range(its):
        if it > 0:
            _, Jy, _ = PA.series_jac(model, xb, y, k + 2, st)
            J1 = PA.matmid(PA.wsum(wd, Jy))
        x = J1.solve(acb_mat(n, 1, [PA.mid(-v) for v in g]))
        y = [PA.mid(a + x[r_, 0]) for r_, a in enumerate(y)]
        g = G(y)
        out.append(max(fl(v) for v in g) / scale)
        if out[-1] < 1e-78:
            break
    return out, jd / big


def main():
    o = opts(sys.argv[1:])
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    eta = float(o.get("eta", "0.075"))
    arc_eta = float(o.get("arc_eta", str(eta)))
    first_arc = float(o.get("first_arc", "1"))
    k = int(o.get("k", "20"))
    pb = C.Problem(D, M=int(st.get("M", 8)), bits=282, xi1=o.get("xi1", "0.10"), k=k, eta=eta)
    M = pb.M
    pb.S = None
    X = [arb(v) for v in st["X0"]]
    model = PA.FormS(pb.n, X[2 * M], M, X[:M], X[M:2 * M], src=None)
    nn, dd = PA.pade_exp(k)
    mp.mp.dps = 50
    dco = [mp.mpf(v.mid().str(45, radius=False)) for v in dd]
    nco = [mp.mpf(v.mid().str(45, radius=False)) for v in nn]
    zeros = mp.polyroots(dco[::-1], maxsteps=400, extraprec=200)
    zeros = sorted([complex(z) for z in zeros], key=abs)
    print("D %d, M %d, xi1 %s, x0 %.4f, eta %s, arc chords %s (first x%s), k %d" % (
        D, M, o.get("xi1", "0.10"), float(pb.x0.mid()), eta, arc_eta, first_arc, k))
    print("zeros of D (degree %d): smallest |zeta| %.3f; all in Re z > 0: %s; nearest the imaginary axis: %s" % (
        len(zeros), abs(zeros[0]), all(z.real > 0 for z in zeros),
        ", ".join("%.2f%+.2fi" % (z.real, z.imag) for z in sorted(zeros, key=lambda z: z.real)[:4])))

    def Dz(z, co=None):
        return complex(mp.polyval((dco if co is None else co)[::-1], mp.mpc(z)))

    # path_tp.run's legs, with the arc's chords at arc_eta
    phi0 = pb.phi0
    xc = acb(arb(pb.rc).sqrt()) * acb(0, arb(phi0) / 2).exp()
    Cs = model.centre(pb.K0)
    y = [PA.mid(v) for v in C.csum(Cs, xc)]
    pts, kinds = [], []
    ray = acb(0, arb(phi0) / 2).exp()
    r = abs(xc).mid()
    while r < pb.x0:
        r = min(r * (1 + arb(eta)), arb(pb.x0))
        pts.append(acb(r) * ray)
        kinds.append("ray")
    half = arb(phi0) / 2
    nseg = max(1, math.ceil(float(phi0.mid()) / 2 / arc_eta))
    c1 = half / nseg * arb(first_arc)  # path_tp's equal chords when first_arc is 1
    angs = [half - c1 - (half - c1) * arb(s_) / nseg for s_ in range(nseg + 1)] if first_arc != 1 else \
        [half * (1 - arb(s_) / nseg) for s_ in range(1, nseg + 1)]
    for j, a in enumerate(angs):
        pts.append(acb(arb(pb.x0)) * acb(0, a).exp() if j < len(angs) - 1 else acb(arb(pb.x0)))
        kinds.append("arc")
    print("%d ray steps, %d arc steps (first arc chord %.4f rad)" % (kinds.count("ray"), kinds.count("arc"),
                                                                    float((half - angs[0]).mid())))
    tol = arb(2) ** (-(282 - 20))
    stats = dict(series=0, newton=0, steps=0)
    dfrom = float(o.get("diag_from", "3.0"))
    rec, t0, xa, gsum = [], time.time(), xc, [0.0]
    for i, (xb, kind) in enumerate(zip(pts, kinds)):
        Ta = PA.taylor(model, xa, y, k + 2)
        _, yp = TP.taylor_pred(Ta, xb - xa)
        if str(i + 1) in o.get("trace_steps", "").split(","):
            tr, jd = trace_newton(model, xa, Ta, xb, yp, k)
            print("    trace of step %d, fresh Jacobian and full steps: max|G|/scale %s; Jacobian at 2^-141 against "
                  "2^-100: %.1e of its largest entry" % (i + 1, " ".join("%.1e" % v for v in tr), jd))
            sys.stdout.flush()
        n0, u0 = stats["newton"], stats.get("unconverged")
        try:
            y_new, (wn, wd), _ = PA.ho_step(model, xa, y, xb, k, tol, stats, ypred=yp, Ta=Ta)
            err = None
        except ZeroDivisionError as e:
            y_new, err = yp, "%s" % e
            h = xb - xa
            F_ = math.factorial
            wd = [dd[j] * F_(j) * h ** j for j in range(k + 3)]
        un = stats.get("unconverged") if stats.get("unconverged") != u0 else None
        line = dict(step=i + 1, kind=kind, x=[cplx(xb).real, cplx(xb).imag], newton=stats["newton"] - n0,
                    unconverged=un, error=err)
        print("step %3d (%s): x %.4f%+.4fi, Newton %d%s%s" % (i + 1, kind, line["x"][0], line["x"][1], line["newton"],
                                                              "" if un is None else ", unconverged %.2e" % un,
                                                              "" if err is None else ", FAILED: " + err))
        if fl(xb) >= dfrom - 1e-9 or err or un is not None:
            hz = cplx(xb - xa)
            _, Jy, _ = PA.series_jac(model, xb, y_new, k + 2, stats)
            A = np.array([[cplx(Jy[1][r_, c_]) for c_ in range(3 * M)] for r_ in range(3 * M)])
            lam, vec = np.linalg.eig(A)
            z = hz * lam
            Dv = np.array([Dz(zz) for zz in z])
            Nv = np.array([Dz(zz, nco) for zz in z])
            rel = np.abs(Dv)
            J = PA.matmid(PA.wsum(wd, Jy))
            Jn = np.array([[cplx(J[r_, c_]) for c_ in range(3 * M)] for r_ in range(3 * M)])
            mu = np.linalg.eigvals(Jn)
            mis = float(np.median([min(abs(m_ - d_) for d_ in Dv) / abs(m_) for m_ in mu]))
            ctl = float(np.median([min(abs(m_ - d_) for d_ in Nv) / abs(m_) for m_ in mu]))
            worst = []
            for j in np.argsort(rel)[:3]:
                zn = min(zeros, key=lambda q: abs(z[j] - q))
                f, hh, _ = lead(vec[:, j], M)
                worst.append(dict(lam=[lam[j].real, lam[j].imag], hlam=[z[j].real, z[j].imag], D_rel=float(rel[j]),
                                  zeta=[zn.real, zn.imag], dist=abs(z[j] - zn), field=f, harmonic=int(hh)))
            grow = [abs(zz) for zz in z if zz.real > 0]
            jr, ja = int(np.argmax(z.real)), int(np.argmax(np.abs(z)))
            fr, hr, _ = lead(vec[:, jr], M)
            fa, ha, _ = lead(vec[:, ja], M)
            gsum[0] += max(0.0, float(z[jr].real))
            # the [k/(k+2)] approximant's error: e^z - N/D ~ k! (k+2)! / ((2k+2)! (2k+3)!) z^(2k+3), per unit amplitude
            perr = math.exp(math.lgamma(k + 1) + math.lgamma(k + 3) - math.lgamma(2 * k + 3) - math.lgamma(2 * k + 4)
                            + (2 * k + 3) * math.log(abs(z[ja]))) if abs(z[ja]) > 0 else 0.0
            ok = mis < 0.1 and mis < ctl / 10
            line.update(h=[hz.real, hz.imag], max_abs_hlam=float(np.max(np.abs(z))),
                        max_abs_hlam_growing=float(max(grow)) if grow else 0.0, check_median=mis, control_median=ctl,
                        check="PASS" if ok else "FAIL", worst=worst, D_max=float(np.max(np.abs(Dv))),
                        max_re_hlam=float(z[jr].real), max_re_field=fr, max_re_harmonic=int(hr),
                        max_abs_field=fa, max_abs_harmonic=int(ha), growth_digits=gsum[0] / math.log(10),
                        pade_rel_err=perr)
            print("    |h| %.4f, arg h %.3f; max|h lambda| %.2f (Re > 0: %.2f; smallest |zeta| %.2f); check J = D(hA): "
                  "median |mu - D(h lambda)|/|mu| %.1e, control (N for D) %.1e: %s" % (
                      abs(hz), math.atan2(hz.imag, hz.real), line["max_abs_hlam"], line["max_abs_hlam_growing"],
                      abs(zeros[0]), mis, ctl, line["check"]))
            print("    largest Re(h lambda) %.2f (%s, h%d); largest |h lambda| %.2f (%s, h%d), Pade error "
                  "there %.1e; growth summed over the diagnosed steps %.1f digits" % (
                      z[jr].real, fr, hr, abs(z[ja]), fa, ha, perr, line["growth_digits"]))
            for w in worst:
                print("    small |D(h lambda)| %.2e (largest %.2e): h lambda %.3f%+.3fi, nearest zero %.3f%+.3fi "
                      "(%.3f away); eigenvector %s, harmonic %d; lambda %.2f%+.2fi" % (
                          w["D_rel"], line["D_max"], w["hlam"][0], w["hlam"][1], w["zeta"][0], w["zeta"][1],
                          w["dist"], w["field"], w["harmonic"], w["lam"][0], w["lam"][1]))
            if o.get("svd", "0") == "1":
                mp.mp.dps = 30
                Am = mp.matrix([[mp.mpc(J[r_, c_].real.mid().str(32, radius=False),
                                        J[r_, c_].imag.mid().str(32, radius=False)) for c_ in range(3 * M)]
                                for r_ in range(3 * M)])
                U, S, V = mp.svd_c(Am)
                sv = sorted(range(3 * M), key=lambda j: S[j])
                v = [complex(mp.conj(V[sv[0], c_])) for c_ in range(3 * M)]
                f, hh, hs = lead(v, M)
                amps = sorted(hs[f][1].items(), key=lambda kv: -kv[1])[:2]
                line.update(sv_small=[float(S[j]) for j in sv[:4]], sv_large=float(S[sv[-1]]), weak_field=f,
                            weak_shares={kk: hs[kk][0] for kk in hs}, weak_harmonics=[[a, b] for a, b in amps])
                print("    J: smallest singular values %s, largest %.2e; weakest vector p %.2f m %.2f c %.2f, %s "
                      "harmonics %s" % (" ".join("%.2e" % s for s in line["sv_small"]), line["sv_large"],
                                        hs["p"][0], hs["m"][0], hs["c"][0], f,
                                        ", ".join("h%d %.2f" % (a, b) for a, b in amps)))
                mp.mp.dps = 50
        rec.append(line)
        sys.stdout.flush()
        if err or un is not None:
            print("stopped after the first failed step (%.0f s)" % (time.time() - t0))
            break
        xa, y = xb, y_new
    else:
        print("path complete: %d steps, %d Newton iterations, %.0f s" % (len(pts), stats["newton"], time.time() - t0))
    if "out" in o:
        json.dump(dict(D=D, M=M, eta=eta, arc_eta=arc_eta, first_arc=first_arc, k=k,
                       zeros=[[z.real, z.imag] for z in zeros], steps=rec, time_s=round(time.time() - t0, 1)),
                  open(o["out"], "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
