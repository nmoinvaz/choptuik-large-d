"""path.run with each step's Newton started from the Taylor series at x_a (PLAN_STORED.md amendment 1, #1154).

path.run starts each Hermite-Obreshkov step's Newton from the Lagrange extrapolation through the last seven points.
On the real problem (no source) at D 4*10^3 that start lies 1.3e-10 from the step's solution, while the step matrix's
singular values span 0.4 to 1.2e15: Newton's basin is narrower than that, and path.run's Newton (a reused Jacobian,
halved steps) stalls at max|G| 5e-3 of its scale in the first step (path_diag.py --trace=1). The Taylor series at x_a,
which ho_step forms anyway, summed at x_b up to its smallest term past order 8, starts 1.4e-26 away, and two Newton
steps reach the step's floor. The cut matters: the solution has no stiff part, but the series at x_a carries one from
rounding, and its terms grow again past order ~16 as (h lam)^j/j! with |h lam| ~ 180.

Everything else is path.run's (legs, points, tangents, tolerances); ho_step receives the series it would otherwise
form, so the steps' equations are unchanged and only Newton's start differs. use() swaps path.run for this run in the
calling process, so that t2_core.Problem's rows and evaluate take it.
"""
import math

from flint import acb, arb, ctx

import path as PA

_orig_run = PA.run


def taylor_pred(Ta, h, jmin=8):
    """the series Ta at x_a, summed at x_a + h up to its smallest term past order jmin: (that order, values)"""
    K = min(len(s.coeffs()) for s in Ta) - 1
    hp = [h ** j for j in range(K + 1)]
    terms = [max(abs(PA.mid(PA.coef(s, j) * hp[j])).mid() for s in Ta) for j in range(K + 1)]
    jt = min(range(jmin, K + 1), key=lambda j: terms[j])
    return jt, [PA.mid(sum((PA.coef(s, j) * hp[j] for j in range(jt + 1)), acb(0))) for s in Ta]


def run(model, x0, phi0, sign=1, rc=0.7, eta=0.15, k=20, K0=400, tol=None, npred=6, tangent=None):
    """path.run (same arguments and returns) with Taylor-series starts; stats["pred_order"] is the largest cut order
    used and stats["pred_order_min"] the smallest"""
    tol = arb(2) ** (-(ctx.prec - 20)) if tol is None else tol
    stats = dict(series=0, newton=0, steps=0, K0=0)
    extra = {}
    xc = acb(arb(rc).sqrt()) * acb(0, sign * arb(phi0) / 2).exp()
    C = model.centre(K0)
    stats["K0"] = len(C[0]) - 1

    def csum(x):
        out = []
        for ser in C:
            v, xp = acb(0), acb(1)
            for kk in range(len(ser)):
                v += ser[kk] * xp
                xp *= x
            out.append(PA.mid(v))
        return out
    extra["centre"] = C
    tail = max(abs(PA.mid(C[f][kk] * xc ** kk)).mid() for f in range(len(C)) for kk in range(len(C[f]) - 5,
                                                                                           len(C[f])))
    stats["leg1_tail"] = float(tail)
    y = csum(xc)
    pts = []
    ray = acb(0, sign * arb(phi0) / 2).exp()
    r = abs(xc).mid()
    while r < x0:
        r = min(r * (1 + arb(eta)), arb(x0))
        pts.append(acb(r) * ray)
    nseg = max(1, math.ceil(float(phi0) / 2 / eta))
    for s in range(1, nseg + 1):
        a = arb(phi0) / 2 * (1 - arb(s) / nseg)
        pts.append(acb(arb(x0)) * acb(0, sign * a).exp() if s < nseg else acb(arb(x0)))
    if tangent is not None:
        C_t, mk = tangent
        dmod, iw, dw = mk(model)
        Tm = C_t(xc)
        _, Jya, Twa = PA.series_jac(model, xc, y, k + 2, stats, dmod)
    xa = xc
    for xb in pts:
        Ta = PA.taylor(model, xa, y, k + 2)
        stats["series"] += 1
        jt, yp = taylor_pred(Ta, xb - xa)
        stats["pred_order"] = max(stats.get("pred_order", 0), jt)
        stats["pred_order_min"] = min(stats.get("pred_order_min", k + 2), jt)
        y_new, (wn, wd), _ = PA.ho_step(model, xa, y, xb, k, tol, stats, ypred=yp, Ta=Ta)
        if tangent is not None:
            _, Jyb, Twb = PA.series_jac(model, xb, y_new, k + 2, stats, dmod)
            JD, JN = PA.matmid(PA.wsum(wd, Jyb)), PA.matmid(PA.wsum(wn, Jya[:k + 1]))
            rw = [sum((wn[j] * Twa[j][r] for j in range(k + 1)), acb(0)) - sum((wd[j] * Twb[j][r]
                  for j in range(k + 3)), acb(0)) for r in range(len(y))]
            R = JN * Tm
            for r_ in range(len(y)):
                R[r_, iw] = R[r_, iw] + rw[r_] / dw
            Tm = PA.matmid(JD.solve(PA.matmid(R)))
            Jya, Twa = Jyb, Twb
        stats["steps"] += 1
        xa, y = xb, y_new
    if tangent is not None:
        extra["tangent"] = Tm
    return y, stats, extra


def use(on=True):
    """make path.run this run (on) or path.py's own (off) in this process"""
    PA.run = run if on else _orig_run
