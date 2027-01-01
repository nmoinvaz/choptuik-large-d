#!/usr/bin/env python3
"""cascade.py: where does a disturbed DSS solution 2 (or 3) go, and does solution 1 sit on the border? (#1331; notes/CASCADE.md)

All commands run from the repository's root as `python3 solver/newmath/cascade.py CMD ...`.  Each exits 1 when a bar is missed, and each --mutate must exit 1.
The evolution is the flow of H(X) inside the past light cone of the end point (the flow program: dsf.py, ext.py, ... of another task, not in this
repository).  Set CASCADE_FLOW to its folder, FLOW_REPO to this repository and FLOW_STATES to the folder of its solved states.  Float64 only; no np.longdouble.

  modes STATE [--csv=FILE] [--ref=R1,R2,.. --tol=1e-4] [--mutate=h]   rates ln|mult|/h of the half-period map of the solution, the growing ones and the extra ones;
                                                               with --ref, every listed rate of solver/rt/data/rt_modes.csv must be a rate of the map
  control STATE [--eps=1e-3] [--smax=8] [--mutate=sign]        solution 1 with +eps and -eps along its one growing mode: one must collapse and one disperse
  undisturbed STATE [--csv=FILE] [--smax=9] [--mutate=rate]   the stored solution evolved from its own values: the distance to it against s, and the slope of its log between the crossings of 1e-5 and 1e-2 after s 3.5,
                                                               which must be the fastest growing rate of the solution's half-period map
  circle STATE --csv=FILE [--eps=1e-3] [--n=24] [--smax=8]     the outcome for n angles a of STATE + eps (cos a v1 + sin a v2), v1, v2 the two fastest growing modes
  border STATE LO HI OUT.npz [--eps=1e-3] [--smax=24] [--amp] [--x2=X] [--b=0 --idx=K]  bisect the angle (or with --amp the amplitude along v1) between two ends of different outcome;
                                                               with --amp --x2 the start also holds X times the second growing mode; with --b the data also hold b times the mode K of the half-period map (the shift of u);
                                                               OUT.npz holds the records (s, u, tau, H0, g, core, M) of both ends
  readout OUT.npz [--csv=FILE] [--curve=FILE] [--mutate=drop]           the center's field against the center's proper time tau on the border: extrema, zero crossings, and the
                                                               half period from three extrema with the end time tau* fitted
  scan RUN.npz... [--csv=FILE]                                  where each border run ended, and the slope of H0 over the last 3 of s
  dwell LOG... [--csv=FILE]                                     the end clock after each bisection step, from the logs of border
  svg [--check] [--mutate=flip]                                cascade.svg from the tracked CSVs; --check exits 1 when the file is not what they give

The clock: s = -ln R, R the radius of the cone; u the time of the flow and tau the center's proper time, both summed along the run: du/ds = 2R/gb(1),
dtau/ds = G(0) R/gb(1) (lapse alpha = sqrt(gb G)/2 at the center, from the metric functions of the flow; not checked against another program).
The outcome is 'horizon' when min over X of |grad r|^2 = gb/G falls below 0.05, 'dispersal' when the structure has left the cone (core = 1 and
gb/G > 0.8 for 0.3 in s), 'open' when neither happens by smax.  A dispersal that is the structure leaving the cone of a fixed end point is not a proof
of dispersal (notes/CASCADE.md).

Files, all made by the commands above: cascade_modes_s1.csv, cascade_modes_s2.csv and cascade_modes_s3.csv (modes), cascade_undisturbed_s2.csv (undisturbed), cascade_circle_s2.csv and cascade_circle_s3.csv (circle), cascade_events_s1.csv and
cascade_events_s2.csv, cascade_curve_s1.csv and cascade_curve_s2.csv (readout), cascade_scan.csv (scan), cascade_dwell.csv (dwell), cascade.svg (svg)."""
import csv
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FLOW = os.environ.get("CASCADE_FLOW")
if not FLOW or not os.path.isdir(FLOW) or not os.environ.get("FLOW_REPO") or not os.environ.get("FLOW_STATES"):
    if len(sys.argv) > 1 and sys.argv[1] not in ("svg", "readout", "scan", "dwell"):
        sys.exit("set CASCADE_FLOW (the flow program's folder), FLOW_REPO (this repository) and FLOW_STATES (the solved states)")
else:
    sys.path.insert(0, FLOW)
    sys.argv, _a = sys.argv[:1], sys.argv[1:]
    from ext import *  # noqa: F401,F403  Sol, flow, imat, AA, BB, E5, E3, dc
    sys.argv += _a
    C_ = dc.C

H_RING = 1.7227262  # half period of solution 1 at D 4 (stored h, dsf_1_4.npz)


def rhs_aug(f, y, s, M):
    out0, p0, G, gb = f.rhs(y[:M], True)
    R = math.exp(-s)
    g1 = gb[-1]
    return np.r_[out0, 2 * R / g1, G[0] * R / g1]


def evolve_aug(f, H, s0, S, rtol=1e-9):
    """H after S more of the clock, with u and the center's proper time accumulated (DOP853, error control on H)"""
    M = f.M
    atol = rtol / 100
    y = np.r_[H, 0., 0.]
    t = 0.
    dt = min(S, .01)
    K = np.empty((13, M + 2))
    K[0] = rhs_aug(f, y, s0, M)
    tries = 0
    while t < S * (1 - 1e-13):
        dt = min(dt, S - t)
        sn = s0 + t
        for i in range(1, 12):
            K[i] = rhs_aug(f, y + dt * (AA[i, :i] @ K[:i]), sn + C_[i] * dt, M)
        yn = y + dt * (BB @ K[:12])
        K[12] = rhs_aug(f, yn, sn + dt, M)
        tries += 1
        if not (np.isfinite(yn).all() and np.isfinite(K[1:]).all()):
            dt *= .2
            if dt < 1e-12 or tries > 20000:
                raise RuntimeError("flow")
            continue
        sc = atol + rtol * np.maximum(abs(y), abs(yn))
        e5 = (E5 @ K)[:M] / sc[:M]
        e3 = (E3 @ K)[:M] / sc[:M]
        a, b = (e5 ** 2).sum(), (e3 ** 2).sum()
        er = dt * a / math.sqrt((a + .01 * b) * M) if a + b > 0 else 0.
        if tries > 20000 or (not np.isfinite(er) and dt < 1e-9):
            raise RuntimeError("flow")
        if not np.isfinite(er):
            dt *= .2
            continue
        if er < 1:
            t += dt
            y = yn
            K[0] = K[12]
            dt *= min(4, .9 * er ** (-1 / 8)) if er > 0 else 4
        else:
            dt *= max(.2, .9 * er ** (-1 / 8))
        if abs(y[:M]).max() > 1e3:
            raise RuntimeError("flow")
    return y[:M], y[M], y[M + 1]


def modes(b, hscale=1.):
    """half-period map at clock 0: eigenvalues and eigenvectors (sup norm 1), largest first"""
    S = b.S
    q = b.h * hscale / S
    Zs = []
    for j in range(S):
        f = b.f[j]
        y, st = f.evolve(b.H[j], q, 1e-9)
        Z = f.evolve(b.H[j], 0, steps=st, tangent=True)
        k = (j + 1) % S
        Zs.append(imat(f, b.f[k]) @ Z[:, 1:] * (1 if k else -1))
    M = np.eye(b.f[0].M)
    for Z in Zs:
        M = Z @ M
    w, V = np.linalg.eig(M)
    o = np.argsort(-abs(w))
    w, V = w[o], V[:, o]
    return w, V / np.abs(V).max(0)


class Evo:
    thr, fine, ratio, NN = .05, .45, 1.5, 16
    flip = False

    def __init__(e, n, f, H, rtol=1e-10):
        e.n, e.f, e.H, e.s, e.u, e.tau, e.rtol = n, f, H.copy(), 0., 0., 0., rtol
        e.rec, e.out, e.quiet = [], None, 0.
        e.log()

    def log(e):
        o, p, G, gb = e.f.rhs(e.H, True)
        e.g = (gb / G).min()
        e.rec.append((e.s, e.u, e.tau, e.H[0], e.g, min(e.f.core(e.H), 1.), e.f.M))

    def regrid(e):
        f2 = flow(e.n, min(e.f.core(e.H), 1.) * e.fine, e.ratio, e.NN)
        if f2 is not e.f:
            e.H = imat(e.f, f2) @ e.H
            e.f = f2

    def run(e, smax, ds=.02):
        try:
            while e.s < smax - 1e-12:
                e.regrid()
                e.H, du, dt = evolve_aug(e.f, e.H, e.s, ds, e.rtol)
                e.s += ds
                e.u += du
                e.tau += dt
                e.log()
                if (e.g > e.thr) if e.flip else (e.g < e.thr):
                    e.out = "horizon"
                    return e.out
                q = e.rec[-1]
                e.quiet = e.quiet + ds if q[5] >= 1. and q[4] > .8 else 0.
                if e.quiet > .3:
                    e.out = "dispersal"
                    return e.out
        except RuntimeError:
            e.out = "fail"
            return e.out
        e.out = "open"
        return e.out


def start(b, eps, a, V, shift=0.):
    f0, H0 = b.at(0.)
    return f0, H0 + eps * (math.cos(a) * V[:, 0].real + math.sin(a) * V[:, 1].real)


def opt(args, key, default=None, cast=str):
    for x in args:
        if x.startswith("--" + key + "="):
            return cast(x.split("=", 1)[1])
    return default


def pos(args):
    return [x for x in args if not x.startswith("--")]


def fmt_rate(w, b):
    return np.log(abs(w)) / b.h


def cmd_modes(args):
    b = Sol(pos(args)[0])
    mut = opt(args, "mutate")
    w, V = modes(b, 1.1 if mut == "h" else 1.)
    r = fmt_rate(w, b)
    rows = [(i, r[i], w[i].real, w[i].imag) for i in range(8)]
    with open(opt(args, "csv", "cascade_modes.csv"), "w", newline="") as fh:
        c = csv.writer(fh)
        c.writerow(["index", "rate", "mult_re", "mult_im"])
        c.writerows([(i, "%.6g" % x, "%.10g" % y, "%.3g" % z) for i, x, y, z in rows])
    print("h %.9f" % b.h, " rates", " ".join("%.4f" % x for x in r[:8]))
    ref, tol = opt(args, "ref"), opt(args, "tol", 1e-4, float)
    if ref is None:
        return 0
    miss = [x for x in map(float, ref.split(",")) if min(abs(r - x)) > tol * abs(x)]
    print("rates of rt_modes.csv without a flow rate within %g (relative): %s" % (tol, miss or "none"))
    return 1 if miss else 0


def cmd_control(args):
    b = Sol(pos(args)[0])
    eps = opt(args, "eps", 1e-3, float)
    smax = opt(args, "smax", 8., float)
    Evo.flip = opt(args, "mutate") == "sign"
    w, V = modes(b)
    f0, H0 = b.at(0.)
    outs = []
    for sg in (1, -1):
        e = Evo(b.n, f0, H0 + sg * eps * V[:, 0].real)
        outs.append(e.run(smax))
        print("eps %+g %s at s %.2f" % (sg * eps, e.out, e.s))
    ok = sorted(outs) == ["dispersal", "horizon"]
    print("control", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def cmd_undisturbed(args):
    b = Sol(pos(args)[0])
    smax = opt(args, "smax", 9., float)
    w, V = modes(b)
    rate = fmt_rate(w, b)[0] if opt(args, "mutate") != "rate" else 2.6741
    f0, H0 = b.at(0.)
    e = Evo(b.n, f0, H0)
    rows = [(0., 0.)]
    while e.s < smax - 1e-12:
        e.run(e.s + .02, .02)
        if e.out in ("horizon", "dispersal", "fail"):
            break
        f, Hr = b.at(e.s)
        rows.append((e.s, np.abs(imat(e.f, f) @ e.H - Hr).max()))
    t = np.array(rows)
    after = t[t[:, 0] > 3.5]
    t1, t2 = (after[after[:, 1] > x][0, 0] for x in (1e-5, 1e-2))
    slope = math.log(1e3) / (t2 - t1)
    s01 = t[t[:, 1] > .1][0, 0] if (t[:, 1] > .1).any() else float("nan")
    print("distance 0.1 at s %.2f (%.2f half periods); slope of ln distance between 1e-5 and 1e-2 %.4f, fastest rate %.4f" % (s01, s01 / b.h, slope, rate))
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["s", "distance"])
            c.writerows([("%.4f" % x, "%.6e" % y) for x, y in rows])
    ok = abs(slope - rate) < .03 * rate
    print("slope within 3% of the rate:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def cmd_circle(args):
    b = Sol(pos(args)[0])
    eps, n, smax = opt(args, "eps", 1e-3, float), opt(args, "n", 24, int), opt(args, "smax", 8., float)
    w, V = modes(b)
    rows = []
    for k in range(n):
        a = 2 * math.pi * k / n
        f0, H = start(b, eps, a, V)
        e = Evo(b.n, f0, H)
        t = time.time()
        e.run(smax)
        rows.append((a, e.out, e.s, min(x[4] for x in e.rec), e.tau, e.u))
        print("a %.3f %-9s s %.2f min g %.3f tau %.5f  %.1fs" % (rows[-1][0], rows[-1][1], rows[-1][2], rows[-1][3], rows[-1][4], time.time() - t), flush=True)
    with open(opt(args, "csv"), "w", newline="") as fh:
        c = csv.writer(fh)
        c.writerow(["angle", "outcome", "s_end", "min_g", "tau_end", "u_end"])
        c.writerows([("%.6f" % a, o, "%.3f" % s, "%.4f" % g, "%.6f" % t, "%.6f" % u) for a, o, s, g, t, u in rows])
    return 0


def cmd_border(args):
    p = pos(args)
    b = Sol(p[0])
    lo, hi, out = float(p[1]), float(p[2]), p[3]
    eps, smax = opt(args, "eps", 1e-3, float), opt(args, "smax", 24., float)
    amp = "--amp" in args
    sh, ish = opt(args, "b", 0., float), opt(args, "idx", 1, int)
    x2 = opt(args, "x2", 0., float)
    nit = int(os.environ.get("NIT", "60"))
    Evo.fine, Evo.ratio, Evo.NN = float(os.environ.get("FINE", ".45")), float(os.environ.get("RATIO", "1.5")), int(os.environ.get("NN", "16"))
    rt = float(os.environ.get("RTOL", "1e-10"))
    w, V = modes(b)
    f0, H0 = b.at(0.)

    def go(x):
        H = (H0 + x * V[:, 0].real + x2 * V[:, 1].real if amp else start(b, eps, x, V)[1]) + sh * V[:, ish].real
        e = Evo(b.n, f0, H, rtol=rt)
        e.run(smax)
        return e
    elo, ehi = go(lo), go(hi)
    print("ends", elo.out, ehi.out, flush=True)
    if elo.out == ehi.out or {elo.out, ehi.out} - {"horizon", "dispersal"}:
        print("the ends must be one horizon and one dispersal")
        return 1
    for i in range(nit):
        mid = .5 * (lo + hi)
        if mid in (lo, hi):
            break
        em = go(mid)
        if em.out == elo.out:
            lo, elo = mid, em
        elif em.out == ehi.out:
            hi, ehi = mid, em
        else:
            print("it", i, mid, em.out, "stop")
            break
        print("it %d %.17g %s s_lo %.2f s_hi %.2f" % (i, mid, em.out, elo.s, ehi.s), flush=True)
    np.savez(out, lo=lo, hi=hi, reclo=np.array(elo.rec), rechi=np.array(ehi.rec), outlo=elo.out, outhi=ehi.out)
    return 0


def events(r):
    """zero crossings (tau, s, core) and extrema (tau, H0, s, core, by a parabola through three records) of H0 along tau"""
    s, t, h, c = r[:, 0], r[:, 2], r[:, 3], r[:, 5]
    zc, ex = [], []
    for j in range(len(h) - 1):
        if h[j] * h[j + 1] < 0:
            zc.append((t[j] - h[j] * (t[j + 1] - t[j]) / (h[j + 1] - h[j]), s[j], c[j]))
    for j in range(1, len(h) - 1):
        if (h[j] - h[j - 1]) * (h[j + 1] - h[j]) < 0:
            a = np.polyfit(t[j - 1:j + 2] - t[j], h[j - 1:j + 2], 2)
            tx = -a[1] / (2 * a[0]) + t[j]
            ex.append((tx, np.polyval(a, tx - t[j]), s[j], c[j]))
    return np.array(zc).reshape(-1, 3), np.array(ex).reshape(-1, 4)


def half_periods(t):
    """from three successive event times: the end time tau* = (t0 t2 - t1^2)/(t0 + t2 - 2 t1) and ln((tau* - t0)/(tau* - t1))"""
    out = []
    for i in range(len(t) - 2):
        d = t[i] + t[i + 2] - 2 * t[i + 1]
        if d == 0:
            continue
        ts = (t[i] * t[i + 2] - t[i + 1] ** 2) / d
        if ts > t[i + 2]:
            out.append((ts, math.log((ts - t[i]) / (ts - t[i + 1]))))
    return out


def cmd_readout(args):
    z = np.load(pos(args)[0], allow_pickle=True)
    rows, best = [], []
    for side in ("lo", "hi"):
        r = z["rec" + side]
        zc, ex = events(r)
        ex = ex[ex[:, 3] > 1e-3]
        if opt(args, "mutate") == "drop":
            ex = ex[::2]
        hp = half_periods(ex[:, 0]) if len(ex) >= 3 else []
        best += hp
        print(side, z["out" + side], "s_end %.2f tau_end %.6f" % (r[-1, 0], r[-1, 2]), "zero crossings", len(zc), "extrema", len(ex))
        print("  extrema H0:", " ".join("%+.3f" % x for x in ex[:, 1]), " s spacing:", " ".join("%.3f" % x for x in np.diff(ex[:, 2])))
        print("  tau*, half period:", " ".join("(%.6f, %.3f)" % x for x in hp))
        for (tx, hx, sx, cx) in ex:
            rows.append((side, str(z["out" + side]), "extremum", "%.8f" % tx, "%.5f" % hx, "%.3f" % sx, "%.5f" % cx))
        for (tx, sx, cx) in zc:
            rows.append((side, str(z["out" + side]), "zero", "%.8f" % tx, "0", "%.3f" % sx, "%.5f" % cx))
    if opt(args, "curve"):
        r = z["reclo"]
        with open(opt(args, "curve"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["s", "tau", "H0", "min_g", "core"])
            c.writerows([("%.4f" % x[0], "%.8f" % x[2], "%.5f" % x[3], "%.4f" % x[4], "%.4f" % x[5]) for x in r[::2]])
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["side", "outcome", "kind", "tau", "H0", "s", "core"])
            c.writerows(rows)
    ok = any(abs(h - H_RING) < .03 * H_RING for _, h in best)
    print("a half period within 3%% of %.4f:" % H_RING, "yes" if ok else "no")
    return 0 if ok else 1


COLORS = {"horizon": "#c0392b", "dispersal": "#2471a3", "open": "#7f8c8d", "fail": "#7f8c8d"}


def cmd_scan(args):
    """one row per border run: where it ended, for how long, and the slope of H0 over the last 3 of s (a state that has left the solution drifts linearly)"""
    rows = []
    for f in pos(args):
        z = np.load(f, allow_pickle=True)
        row = [os.path.basename(f)[:-4]]
        for side in ("lo", "hi"):
            r = z["rec" + side]
            m = r[:, 0] > r[-1, 0] - 3.
            row += [str(z["out" + side]), "%.2f" % r[-1, 0], "%.4f" % np.polyfit(r[m, 0], r[m, 3], 1)[0]]
        row += ["%.17g" % z["lo"], "%.17g" % z["hi"]]
        rows.append(row)
        print(" ".join(row))
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["run", "out_lo", "s_end_lo", "h0_slope_lo", "out_hi", "s_end_hi", "h0_slope_hi", "lo", "hi"])
            c.writerows(rows)
    return 0


def cmd_dwell(args):
    """the end clock of the two sides after each bisection step, from the logs of `border`: for solution 1 it grows with every step, for solution 2 it stops"""
    rows = []
    for f in pos(args):
        for line in open(f):
            w = line.split()
            if len(w) >= 8 and w[0] == "it" and w[4] == "s_lo":
                rows.append((os.path.basename(f)[:-4], int(w[1]) + 1, w[3], w[5], w[7]))
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["run", "bit", "outcome_of_mid", "s_end_lo", "s_end_hi"])
            c.writerows(rows)
    for run in dict.fromkeys(r[0] for r in rows):
        m = [max(float(r[3]), float(r[4])) for r in rows if r[0] == run]
        print("%-16s bits %2d  longest end clock at bit 10 %.2f, at the last bit %.2f" % (run, len(m), m[min(9, len(m) - 1)], m[-1]))
    return 0


def read_rows(name):
    with open(os.path.join(HERE, name), newline="") as fh:
        return list(csv.DictReader(fh))


def end_time(name):
    """tau* of a border run: the median end time fitted from successive extrema of the lo side"""
    t = [float(r["tau"]) for r in read_rows(name) if r["side"] == "lo" and r["kind"] == "extremum" and float(r["core"]) > 1e-3]
    return float(np.median([x for x, _ in half_periods(t)]))


def svg_text(mutate=None):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G

    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Perturbed solutions 2 and 3: the outcome at each angle, and the field at the center on the threshold",
                  "Top: solution + 0.001 (cos a v1 + sin a v2), v1 and v2 the two fastest growing modes, a in radians. Bottom: the threshold of solution 1 (amplitude tuned) and of solution 2 (angle tuned), between horizon and dispersal.")
    col = {"horizon": G.SERIES[1], "dispersal": G.SERIES[0]}
    X, Yp = G.axes(svg, 100, y + 6, 840, 110, (0, 2 * math.pi), (0.5, 2.5), "angle a (rad)", "solution", xfmt=lambda v: "%.2f" % v, yfmt=lambda v: {1: "2", 2: "3"}.get(round(v), "") if abs(v - round(v)) < 1e-9 else "")
    for row, name in ((1, "cascade_circle_s2.csv"), (2, "cascade_circle_s3.csv")):
        for r in read_rows(name):
            o = r["outcome"]
            if mutate == "flip":
                o = {"horizon": "dispersal", "dispersal": "horizon"}.get(o, o)
            a = float(r["angle"])
            G.marker(svg, "circle" if o == "horizon" else "square", X(a), Yp(row), col.get(o, G.SERIES[-1]), "solution %d, a %.3f: %s at s %s" % (row + 1, a, o, r["s_end"]))
    G.legend(svg, 940, y - 4, [("horizon", col["horizon"]), ("dispersal", col["dispersal"])])
    y += 200
    sets = (("cascade_curve_s1.csv", "cascade_events_s1.csv", "solution 1, tuned amplitude", G.SERIES[0]),
            ("cascade_curve_s2.csv", "cascade_events_s2.csv", "solution 2, tuned angle", G.SERIES[1]))
    data = []
    for cv, ev, label, c in sets:
        ts = end_time(ev)
        rows = [(-math.log(ts - float(r["tau"])), float(r["H0"])) for r in read_rows(cv) if float(r["tau"]) < ts and float(r["core"]) > 1e-3]
        data.append((label, c, rows))
    xs = [a for _, _, rows in data for a, _ in rows]
    X, Yp = G.axes(svg, 100, y + 6, 840, 200, (math.floor(min(xs)), math.ceil(max(xs))), (-3.2, 3.2), "ln of 1 / (time left), time = center's proper time, end time fitted", "field at the center H(0)",
                   xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    for label, c, rows in data:
        svg.add('<polyline fill="none" stroke="%s" stroke-width="1.6" points="%s"><title>%s</title></polyline>' % (c, " ".join("%.1f,%.1f" % (X(a), Yp(b)) for a, b in rows), label))
    G.legend(svg, 940, y - 4, [(d[0], d[1]) for d in data])
    h = G.footnote(svg, ["cascade.py; the cascade_circle, cascade_curve and cascade_events CSVs of solver/newmath"],
                   None, ["frame of the cone of the solution's own end point; a dispersal is the structure leaving that cone"], y + 265, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def cmd_svg(args):
    text = svg_text(opt(args, "mutate"))
    path = os.path.join(HERE, "cascade.svg")
    if "--check" in args:
        same = os.path.exists(path) and open(path, encoding="utf-8").read() == text
        print("cascade.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    print("wrote", path)
    return 0


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    cmd, args = sys.argv[1], sys.argv[2:]
    f = globals().get("cmd_" + cmd)
    if f is None:
        print(__doc__)
        return 2
    return f(args)


if __name__ == "__main__":
    sys.exit(main())
