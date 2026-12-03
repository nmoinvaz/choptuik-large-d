"""Where B2's path fails on the real problem (#1154 step 0's pilot): B2's rows (no tangents) at a stored start, with
every path step logged (its end point, the largest |y|, its Newton iterations) and the first failure caught.

    python3 path_diag.py --start=START.json [--xi1=0.10] [--real=1] [--K0=80] [--rc=R] [--eta=0.15] [--k=20]
        [--trace=1] [--go_on=1] [--tp=1] [--locate=K]

--tp=1 takes path_tp's Taylor-series starts (PLAN_STORED.md amendment 1) in place of path.run's.
--locate=K: at each converged point past |x| 2, the Taylor series to order K and the nearest singularity it implies,
from the ratios a_j/a_(j+1) = s (1 + (1 - alpha)/j) of the field whose order-K term is largest (Domb and Sykes, Proc.
R. Soc. A 240 (1957) 214): the offset s (so x + s is the singular point) and the exponent alpha (a pole of order 1 has
alpha 1), from the ratios at j = 3K/4 and K - 1. The run stops at the first unconverged step.

--real=0 runs T2's manufactured problem at its X* instead, the reference whose path is known to work.
"""
import json
import sys

from flint import acb, arb

import path as PA
import path_tp as TP
import t2_core as C


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def fl(v):
    return float(abs(PA.mid(v)).mid())


def trace(pb, model, Cs, npred=6):
    """path.run's first step (x_c to x_c (1 + eta)) taken apart: the HO residual G at the centre series' own value at
    x_b, which the step should reproduce, Newton's first iterations from run's predictor, and the step matrix's
    singular values"""
    import math

    import mpmath as mp
    M, k, eta = pb.M, pb.k, arb(pb.eta)
    xc = acb(arb(pb.rc).sqrt()) * acb(0, pb.phi0 / 2).exp()
    xb = xc * (1 + eta)

    def cs(x):
        return [PA.mid(v) for v in C.csum(Cs, x)]
    hx = [xc / (1 + eta) ** j for j in range(npred, -1, -1)]
    hy = [cs(x) for x in hx]
    ya = hy[-1]
    yp = PA.lagrange(hx, hy, xb)
    yt = cs(xb)
    print("x_a %s, x_b %s; centre series' last five terms at x_b %.2e" % (PA.mid(xc).str(6), PA.mid(xb).str(6),
                                                                         C.tail(Cs, xb)))
    tol = arb(2) ** (-(282 - 20))
    h = xb - xc
    nn, dd = PA.pade_exp(k)
    F = math.factorial
    wn = [nn[j] * F(j) * h ** j for j in range(k + 1)]
    wd = [dd[j] * F(j) * h ** j for j in range(k + 3)]
    Ta = PA.taylor(model, xc, ya, k + 2)
    Ta2 = PA.taylor(model, xc, ya, k + 8)
    print("Taylor series at x_a, orders 0..%d against a longer Picard run: largest relative difference %.2e" % (
        k + 2, max(fl(PA.coef(a, j) - PA.coef(b, j)) / max(fl(PA.coef(b, j)), 1e-300) for a, b in zip(Ta, Ta2)
                   for j in range(k + 3))))
    print("|h^j y^(j)/j!| at x_a, j = 0, 5, 10, 15, 20, 22: %s" % " ".join(
        "%.2e" % max(fl(PA.coef(s, j) * h ** j) for s in Ta) for j in (0, 5, 10, 15, 20, 22)))
    rhs = PA.weighted(Ta, wn)
    scale = max(max(fl(v) for v in rhs), 1.0)

    def G(y):
        return [g - r for g, r in zip(PA.weighted(PA.taylor(model, xb, y, k + 2), wd), rhs)]

    def nrm(g):
        return max(fl(v) for v in g)
    print("scale %.3e, tol*scale %.2e" % (scale, float(tol.mid()) * scale))
    gt, gp = G(yt), G(yp)
    print("max|G|/scale at the centre series' value %.3e; at run's predictor %.3e; |predictor - series| %.3e" % (
        nrm(gt) / scale, nrm(gp) / scale, max(fl(a - b) for a, b in zip(yp, yt))))
    jt, yT = taylor_pred(Ta, h)
    print("Taylor predictor (orders 0..%d at x_a, cut at the smallest term): |predictor - series| %.3e, max|G|/scale "
          "%.3e" % (jt, max(fl(a - b) for a, b in zip(yT, yt)), nrm(G(yT)) / scale))
    stats = dict(series=0)
    _, Jy, _ = PA.series_jac(model, xb, yt, k + 2, stats)
    J = PA.matmid(PA.wsum(wd, Jy))
    A = mp.matrix([[mp.mpc(float(J[i, j].real.mid()), float(J[i, j].imag.mid())) for j in range(J.ncols())]
                   for i in range(J.nrows())])
    svs = sorted(float(abs(v)) for v in mp.svd_c(A, compute_uv=False))
    print("step matrix at the series value: singular values %.2e .. %.2e (ratio %.2e)" % (svs[0], svs[-1],
                                                                                         svs[-1] / svs[0]))
    for name, y0 in (("Lagrange predictor", yp), ("Taylor predictor", yT), ("series value", yt)):
        y, out = list(y0), []
        for it in range(4):
            _, Jy, _ = PA.series_jac(model, xb, y, k + 2, stats)
            J = PA.matmid(PA.wsum(wd, Jy))
            g0 = G(y)
            x = J.solve(acb_mat_col(g0))
            y = [PA.mid(a - x[i, 0]) for i, a in enumerate(y)]
            out.append("%.1e/%.1e" % (nrm(G(y)) / scale, max(fl(a - b) for a, b in zip(y, yt))))
        print("  full Newton steps (fresh Jacobian) from the %s, max|G|/scale and |y - series| after each: %s" % (
            name, "  ".join(out)))
        sys.stdout.flush()


def taylor_pred(Ta, h, jmin=8):
    """the Taylor series at x_a summed at x_a + h up to its smallest term past order jmin: (order, values)"""
    K = min(len(s.coeffs()) for s in Ta) - 1
    terms = [max(fl(PA.coef(s, j) * h ** j) for s in Ta) for j in range(K + 1)]
    jt = min(range(jmin, K + 1), key=lambda j: terms[j])
    return jt, [PA.mid(sum((PA.coef(s, j) * h ** j for j in range(jt + 1)), acb(0))) for s in Ta]


def locate(model, x, y, K):
    """the nearest singularity of the solution through (x, y), from its Taylor series to order K (Domb-Sykes)"""
    T = PA.taylor(model, x, y, K)
    f = max(range(len(T)), key=lambda i: fl(PA.coef(T[i], K)))
    a = [PA.coef(T[f], j) for j in range(K + 1)]
    j1, j2 = (3 * K) // 4, K - 1
    r1, r2 = a[j1] / a[j1 + 1], a[j2] / a[j2 + 1]
    s = (j2 * r2 - j1 * r1) / (j2 - j1)  # r_j = s + s (1 - alpha)/j, extrapolated to 1/j = 0
    alpha = 1 - (r2 / s - 1) * j2
    R = (fl(a[j1]) / fl(a[K])) ** (1.0 / (K - j1))
    xs = PA.mid(x + s)
    print("    nearest singularity from x %s: field %d, radius %.3f (|a| decay), offset |s| %.3f, at x %s "
          "(|x| %.3f, arg x %.4f rad), alpha %s" % (PA.mid(x).str(5), f, R, fl(s), xs.str(5), fl(xs),
                                                     float(xs.arg().mid()), PA.mid(alpha).str(3)))
    sys.stdout.flush()


def acb_mat_col(g):
    from flint import acb_mat
    return acb_mat(len(g), 1, [PA.mid(v) for v in g])


def main():
    o = opts(sys.argv[1:])
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    rc = float(o["rc"]) if "rc" in o else None
    xi1 = o.get("xi1", "0.10")
    pb = C.Problem(D, M=int(st.get("M", 8)), bits=282, xi1=xi1, K0=int(o.get("K0", "80")), rc=rc,
                   k=int(o.get("k", "20")), eta=float(o.get("eta", "0.15")))
    M = pb.M
    real = o.get("real", "1") == "1"
    if real:
        pb.S = None
        X = [arb(v) for v in st["X0"]]
    else:
        X = pb.star()
    print("D %d, M %d, xi1 %s, %s; K0 %d, r_c %.3f, x0 %.4f, eta %s, k %d" % (
        D, M, xi1, "real rows at the stored start" if real else "manufactured rows at X*", pb.K0, pb.rc,
        float(pb.x0.mid()), pb.eta, pb.k))
    print("P %s" % " ".join("%.4f" % float(v.mid()) for v in X[:M]))
    print("c0 %s" % " ".join("%.4f" % float(v.mid()) for v in X[M:2 * M]))
    print("Delta %.12f" % float(X[2 * M].mid()))
    model = PA.FormS(pb.n, X[2 * M], M, X[:M], X[M:2 * M], src=pb.S)
    Cs = model.centre(pb.K0)
    one = acb(1)
    c1 = C.csum(Cs, one)
    print("centre series at x = 1: c - 1 on the lanes %s; last five terms' largest %.2e" % (
        " ".join("%.2e" % float((v.real - 1).mid()) for v in c1[2 * M:]), C.tail(Cs, one)))
    for r in (0.5, 0.9, 1.2, 1.5):
        print("centre series terms at |x| %.2f, the last five's largest: %.2e" % (r, C.tail(Cs, acb(r))))
    sys.stdout.flush()
    orig = PA.ho_step
    log = []

    def step(model, xa, y, xb, k, tol, stats, ypred=None, Ta=None):
        n0 = stats["newton"]
        try:
            out = orig(model, xa, y, xb, k, tol, stats, ypred=ypred, Ta=Ta)
        except Exception as e:
            print("FAILED in step %d, x %s -> %s: %s: %s" % (len(log) + 1, PA.mid(xa).str(6), PA.mid(xb).str(6),
                                                             type(e).__name__, e))
            print("  y at x_a: max|p| %.3e, max|m| %.3e, max|c| %.3e, min|c| %.3e; min |x_a - c| %.3e, "
                  "min |x_a + c| %.3e" % (max(fl(v) for v in y[:M]), max(fl(v) for v in y[M:2 * M]),
                                         max(fl(v) for v in y[2 * M:]), min(fl(v) for v in y[2 * M:]),
                                         min(fl(xa - v) for v in y[2 * M:]), min(fl(xa + v) for v in y[2 * M:])))
            if ypred is not None:
                print("  predictor at x_b: max|y| %.3e, min |x_b - c| %.3e" % (
                    max(fl(v) for v in ypred), min(fl(xb - v) for v in ypred[2 * M:])))
            Ta = PA.taylor(model, xa, y, k + 2)
            print("  Taylor series at x_a, |coefficient| of orders 0, 5, 10, 15, 20, 22 (largest over the fields): "
                  "%s" % " ".join("%.2e" % max(fl(PA.coef(s, j)) for s in Ta) for j in (0, 5, 10, 15, 20, 22)))
            sys.stdout.flush()
            raise
        yb = out[0]
        log.append(1)
        print("step %3d: x %s |x| %.4f, max|y| %.3e, min|c| %.3e, min |x - c| %.3e, Newton %d, halvings %d, "
              "unconverged %s" % (len(log), PA.mid(xb).str(5), fl(xb), max(fl(v) for v in yb),
                                  min(fl(v) for v in yb[2 * M:]), min(fl(xb - v) for v in yb[2 * M:]),
                                  stats["newton"] - n0, stats.get("halvings", 0), stats.get("unconverged")))
        sys.stdout.flush()
        if "locate" in o and fl(xb) > 2 and stats.get("unconverged") is None:
            locate(model, xb, yb, int(o["locate"]))
        if stats.get("unconverged") is not None and o.get("go_on", "0") != "1":
            print("stopped at the first unconverged step (--go_on=1 continues)")
            sys.exit(3)
        return out

    if o.get("trace", "0") == "1":
        trace(pb, model, Cs)
        return
    PA.ho_step = step
    TP.use(o.get("tp", "0") == "1")
    try:
        F, s = pb.rows(X)
    except Exception as e:
        print("rows failed: %s" % type(e).__name__)
        sys.exit(2)
    print("rows: selection %s; gauge max %.3e; phase %.3e; stats %s" % (
        " ".join("%.2e" % abs(float(v)) for v in F[:M]), max(abs(float(v)) for v in F[M:2 * M]), abs(float(F[-1])),
        {k: v for k, v in s.items() if k in ("steps", "newton", "unconverged", "leg1_tail", "floor", "halvings")}))


if __name__ == "__main__":
    main()
