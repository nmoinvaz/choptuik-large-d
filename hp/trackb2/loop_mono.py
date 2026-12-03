"""Monodromy of the path's solution around a singularity (PLAN_XI.md amendment 1, #1154).

The solution is carried once around a circle through a point x_a, counterclockwise, by the path's Hermite-Obreshkov
steps with path_tp's Taylor-series starts, and compared with its value at x_a before the loop:

    m = max_i |y_i(after) - y_i(before)| / max_i |y_i(before)|.

Around a pole, or around no singularity, m sits at the steps' floor. Around a branch point it is of the order of the
branch's amplitude there.

    python3 loop_mono.py --model=free [--lam=0.3] [--n=3] --out=F.json
        T1's free model (path.Free): f = 2F1(lam/2, (lam+1)/2; (n+1)/2; x^2), whose exponent at x = 1 is n/2 - lam
        (1.2 here, so x = 1 is a branch point). Loop 1 is about x = 1 through x_a = 1/2; loop 2 about 1/2 + 3i/5 through
        x_a = 1/2 + i/10, which encloses no singular point (0 and 1 are 0.78 from its centre, beyond its radius 1/2).
    python3 loop_mono.py --start=START.json --ra=R --s=RE,IM [--rho=RHO] [--K=40] --out=F.json
        B2's real rows' solution at the stored start (form S, no source): the ray of path.run (arg x = 5 pi/16) up to
        its first point with |x| >= R, x_a. Loop 1 is about s (from path_diag.py --locate), loop 2 about the mirror
        point x_a + (x_a - s), which keeps s outside it. Both have radius |x_a - s|. With --rho, x_a first walks
        from the ray straight toward s (each step cutting the distance by 0.7) until it is RHO from it, and s is
        located again from each point on the way (domb_sykes), so that the loops enclose s alone.
    python3 loop_mono.py --judge F.json ...       the verdicts; exit 0 when the planted controls behave

Each loop has --nseg (48) equal chords; k = 20 as in t2_core.Problem; 282 bits. --half=1 (amendment 4) compares two
half loops in place of one full loop: x_a carried half way around counterclockwise and half way clockwise to the
antipode 2 centre - x_a. The two halves differ by the monodromy of what the circle encloses, and neither passes onto
another sheet before it ends.
"""
import json
import sys
import time

from flint import acb, arb, ctx

import path as PA
import path_tp as TP
import t2_core as C

FIRE, FLOOR = 1e-3, 1e-30  # planted branch point: m at least FIRE; any loop that encloses nothing: m at most FLOOR
BRANCH = 1e-20  # real problem: m at least this is a branch point, at most FLOOR none, inconclusive between


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def fl(v):
    return float(abs(PA.mid(v)).mid())


def step(model, xa, y, xb, k, tol, stats):
    Ta = PA.taylor(model, xa, y, k + 2)
    stats["series"] += 1
    _, yp = TP.taylor_pred(Ta, xb - xa)
    yb, _, _ = PA.ho_step(model, xa, y, xb, k, tol, stats, ypred=yp, Ta=Ta)
    return yb


def arc(model, xa, ya, centre, nsteps, dpsi, xend, k, tol, verbose=True):
    """(x_a, y_a) carried along the circle about centre through x_a, nsteps chords of angle dpsi (sign: direction),
    the last one ending exactly at xend: (y at the end or None, record)"""
    stats = dict(series=0, newton=0)
    rho, psi0 = abs(xa - centre), (xa - centre).arg()
    x, y, log, done = xa, ya, [], False
    t = time.process_time()
    for j in range(1, nsteps + 1):
        xb = xend if j == nsteps else centre + acb(rho) * acb(0, psi0 + dpsi * j).exp()
        n0 = stats["newton"]
        try:
            y = step(model, x, y, xb, k, tol, stats)
        except ZeroDivisionError as e:  # a singular step matrix: the arc stops there, recorded as unconverged
            stats["unconverged"] = float("inf")
            log.append(dict(j=j, x=PA.mid(xb).str(8), failed=str(e)))
            print("    step %d to x %s: %s" % (j, PA.mid(xb).str(6), e))
            sys.stdout.flush()
            break
        log.append(dict(j=j, x=PA.mid(xb).str(8), ymax=max(fl(v) for v in y), newton=stats["newton"] - n0,
                        unconverged=stats.get("unconverged")))
        if verbose:
            print("    step %2d: x %s, max|y| %.3e, Newton %d, unconverged %s" % (
                j, PA.mid(xb).str(6), log[-1]["ymax"], log[-1]["newton"], stats.get("unconverged")))
            sys.stdout.flush()
        x = xb
        done = j == nsteps
    st = {kk: stats[kk] for kk in ("series", "newton", "halvings", "unconverged", "floor") if kk in stats}
    return (y if done else None), dict(stats=st, log=log, cpu_s=round(time.process_time() - t, 1))


def loop(model, xa, ya, centre, nseg, k, tol, half=False):
    """full: (x_a, y_a) carried once counterclockwise around the circle about centre through x_a, against y_a.
    half: carried half way around counterclockwise and half way clockwise to the antipode x_a' = 2 centre - x_a, the two
    results against each other (they differ by the monodromy of what the circle encloses)"""
    scale = max(fl(v) for v in ya)
    rec = dict(centre=PA.mid(centre).str(10), radius=float(abs(xa - centre).mid()), x_a=PA.mid(xa).str(10),
               ymax_a=scale, half=half)
    dpsi = 2 * arb.pi() / nseg
    if not half:
        y, r = arc(model, xa, ya, centre, nseg, dpsi, xa, k, tol)
        rec.update(r)
        rec["m"] = max(fl(a - b) for a, b in zip(y, ya)) / scale if y is not None else float("nan")
        return rec
    anti = PA.mid(2 * centre - xa)
    y1, r1 = arc(model, xa, ya, centre, nseg // 2, dpsi, anti, k, tol)
    print("    counterclockwise half: %s" % ("done" if y1 is not None else "FAILED"))
    y2, r2 = arc(model, xa, ya, centre, nseg // 2, -dpsi, anti, k, tol)
    print("    clockwise half: %s" % ("done" if y2 is not None else "FAILED"))
    st = dict(newton=r1["stats"]["newton"] + r2["stats"]["newton"])
    unc = [r["stats"]["unconverged"] for r in (r1, r2) if "unconverged" in r["stats"]]
    if unc:
        st["unconverged"] = max(unc)
    ok = y1 is not None and y2 is not None
    rec.update(stats=st, ccw=r1, cw=r2, cpu_s=r1["cpu_s"] + r2["cpu_s"], x_anti=anti.str(10),
               m=max(fl(a - b) for a, b in zip(y1, y2)) / scale if ok else float("nan"))
    return rec


def domb_sykes(model, x, y, K):
    """the nearest singularity of the solution through (x, y), from its Taylor series to order K: (point, exponent
    alpha, radius from the coefficients' decay, field read), with the ratios a_j/a_(j+1) = s (1 + (1 - alpha)/j) of the field whose
    order-K term is largest (Domb and Sykes, Proc. R. Soc. A 240 (1957) 214) at j = 3K/4 and K - 1"""
    T = PA.taylor(model, x, y, K)
    f = max(range(len(T)), key=lambda i: fl(PA.coef(T[i], K)))
    sd, alpha, R = ds_coeffs([PA.coef(T[f], j) for j in range(K + 1)], K)
    return PA.mid(x + sd), alpha, R, f


def ds_coeffs(a, K):
    """domb_sykes on the coefficients a_0..a_K of one series: (offset of s from the series' centre, alpha, radius)"""
    j1, j2 = (3 * K) // 4, K - 1
    r1, r2 = a[j1] / a[j1 + 1], a[j2] / a[j2 + 1]
    sd = (j2 * r2 - j1 * r1) / (j2 - j1)
    alpha = 1 - (r2 / sd - 1) * j2
    return sd, alpha, (fl(a[j1]) / fl(a[K])) ** (1.0 / (K - j1))


def csum(Cs, x):
    return [PA.mid(v) for v in C.csum(Cs, x)]


def run_free(o):
    ctx.prec = 282
    lam, n = arb(o.get("lam", "0.3")), arb(o.get("n", "3"))
    model = PA.Free(lam, n)
    Cs = model.centre(int(o.get("K0", "240")))
    nseg, k, tol = int(o.get("nseg", "48")), 20, arb(2) ** (-(282 - 20))
    out = dict(model="free", lam=o.get("lam", "0.3"), n=o.get("n", "3"), exponent=float((n / 2 - lam).mid()))
    for name, xa, c in (("around_1", acb(arb("0.5")), acb(1)),
                         ("encloses_none", acb(arb("0.5"), arb("0.1")), acb(arb("0.5"), arb("0.6")))):
        ya = csum(Cs, xa)
        out[name] = loop(model, xa, ya, c, nseg, k, tol, half=o.get("half") == "1")
        out[name]["centre_tail"] = C.tail(Cs, xa)
        print("free model, loop %s: m %.3e, radius %.3f, %d Newton, CPU %.0f s" % (
            name, out[name]["m"], out[name]["radius"], out[name]["stats"]["newton"], out[name]["cpu_s"]))
        sys.stdout.flush()
    return out


def run_real(o):
    st = json.load(open(o["start"]))
    D = int(float(st["D_str"]))
    pb = C.Problem(D, bits=282, xi1="0.10")
    pb.S = None
    M = pb.M
    X = [arb(v) for v in st["X0"]]
    model = PA.FormS(pb.n, X[2 * M], M, X[:M], X[M:2 * M], src=None)
    k, eta, tol = pb.k, arb(pb.eta), arb(2) ** (-(282 - 20))
    xc = acb(arb(pb.rc).sqrt()) * acb(0, pb.phi0 / 2).exp()
    Cs = model.centre(pb.K0)
    y, x = csum(Cs, xc), xc
    ray = acb(0, pb.phi0 / 2).exp()
    r, R = abs(xc).mid(), arb(o["ra"])
    stats = dict(series=0, newton=0)
    while abs(x).mid() < R:
        r = r * (1 + eta)
        xb = acb(r) * ray
        y = step(model, x, y, xb, k, tol, stats)
        x = xb
    re, im = o["s"].split(",")
    s = acb(arb(re), arb(im))
    nseg = int(o.get("nseg", "48"))
    out = dict(model="form S, real rows", D=D, start=o["start"], ra=o["ra"], s=o["s"], ray_stats=dict(
        newton=stats["newton"], unconverged=stats.get("unconverged")), x_ray=PA.mid(x).str(10))
    print("D %d: ray to %s (|x| %.4f), %d Newton, unconverged %s; s %s at distance %.3f" % (
        D, PA.mid(x).str(6), fl(x), stats["newton"], stats.get("unconverged"), o["s"], fl(x - s)))
    sys.stdout.flush()
    if "rho" in o:  # approach s along the straight line, then locate it again from there
        rho, alpha = arb(o["rho"]), acb(0)
        while abs(x - s).mid() > rho * arb("1.001"):
            d = abs(x - s).mid()
            xb = s + (x - s) * (max(d * arb("0.7"), rho) / d)
            y = step(model, x, y, xb, k, tol, stats)
            x = xb
            s_new, alpha, R, _ = domb_sykes(model, x, y, int(o.get("K", "40")))
            print("  approach to %s: %.4f from s; located again at %s (alpha %s, radius %.4f)" % (
                PA.mid(x).str(6), fl(x - s), PA.mid(s_new).str(8), PA.mid(alpha).str(3), R))
            sys.stdout.flush()
            s = s_new
        out.update(s_final=PA.mid(s).str(12), alpha=PA.mid(alpha).str(5), approach_newton=stats["newton"],
                   approach_unconverged=stats.get("unconverged"))
    out["x_a"] = PA.mid(x).str(10)
    for name, c in (("around_s", s), ("encloses_none", x + (x - s))):
        out[name] = loop(model, x, y, c, nseg, k, tol, half=o.get("half") == "1")
        print("D %d, loop %s: m %.3e, radius %.3f, %d Newton, unconverged %s, CPU %.0f s" % (
            D, name, out[name]["m"], out[name]["radius"], out[name]["stats"]["newton"],
            out[name]["stats"].get("unconverged"), out[name]["cpu_s"]))
        sys.stdout.flush()
    return out


def judge(files):
    ok = True
    for f in files:
        r = json.load(open(f))
        a, b = (r["around_1"], r["encloses_none"]) if r["model"] == "free" else (r["around_s"], r["encloses_none"])
        clean = b["m"] <= FLOOR and "unconverged" not in b["stats"] and "unconverged" not in a["stats"]
        if r["model"] == "free":
            fires = a["m"] >= FIRE
            print("planted (free model, exponent %.2f at x = 1): around x = 1 m %.2e (%s; must be >= %.0e); "
                  "enclosing nothing m %.2e (%s; must be <= %.0e)" % (
                      r["exponent"], a["m"], "fires" if fires else "DOES NOT FIRE", FIRE, b["m"],
                      "clean" if b["m"] <= FLOOR else "NOT CLEAN", FLOOR))
            ok &= fires and clean
        else:
            v = ("branch point" if a["m"] >= BRANCH else "no monodromy (pole or regular point)" if a["m"] <= FLOOR
                 else "inconclusive")
            print("D %d, singularity near %s: around it m %.2e; enclosing nothing m %.2e; %s" % (
                r["D"], r["s"], a["m"], b["m"], v if clean else "INCONCLUSIVE (a loop did not stay clean)"))
    print("planted controls: %s" % ("as registered" if ok else "MISBEHAVE"))
    return ok


def main():
    o = opts(sys.argv[1:])
    if "judge" in o:
        sys.exit(0 if judge([a for a in sys.argv[1:] if not a.startswith("--")]) else 1)
    out = run_free(o) if o.get("model") == "free" else run_real(o)
    json.dump(out, open(o["out"], "w"), indent=1)


if __name__ == "__main__":
    main()
