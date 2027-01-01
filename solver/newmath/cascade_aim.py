#!/usr/bin/env python3
"""cascade_aim.py: re-read the runs of cascade.py in the frame of their own end point (#1331, notes/CASCADE.md section 3.8).

A run of cascade.py is the flow inside the past light cone of the end point of the solution it starts from.  When its own end point T* is another time, the field
at the center is still the field at the center: against -ln(T* - tau), tau the center's proper time, a run that passes a DSS solution oscillates with that
solution's half period, whatever the frame's end point.  Set CASCADE_FLOW, FLOW_REPO and FLOW_STATES as for cascade.py.

  track STATE OUT.npz --a0=A --d=D1,D2,.. [--eps=1e-3] [--smax=12] [--b=0 --idx=K]   runs of STATE + eps (cos a v1 + sin a v2) at the angles a = a0 + d, the records of each
  reread OUT.npz.. --template=STATE1 [--csv=FILE] [--curve=FILE --curve_run=FILE:SIDE] [--from=S] [--mutate=period|none]
                       for every run of the `track` or `border` files, the events of the field at the center against tau and the fit of the
                       periodic field of solution 1 to it: F1(-ln(T* - tau) - phi), T* and phi free.  It prints the rms of the run's field minus the fit,
                       in units of the rms of the run's own field, over the records from s = --from (default 1.5) to the end with core > 1e-3.
                       With --mutate=period the template has the half period scaled by 1.3 (the control: the fit must get worse).
  clock OUT.npz.. [--csv=FILE] [--curve=FILE --curve_run=NAME:SIDE] [--h=3.8485] [--expect_hom] [--mutate=slope]
                       the own clock, the tuned strength, the extrema and the stretch on the homogeneous collapse of border files;
                       --expect_hom exits 1 when a run has no such stretch, and with --mutate=slope (slope 0.6 sought) it must
  search STATE OUTDIR --lo=X2 --hi=X2 [--rounds=10 --per=6 --b=0 --idx=3 --smax=32 --csv=FILE --mutate=slope]
                       bisects the strength x2 of the second growing mode between the classes N (a stretch on the homogeneous collapse) and
                       P (none), x1 tuned at each x2; exits 1 when the ends do not differ, and --mutate=slope must make it
  svg [--check] [--mutate=shift]            cascade_aim.svg from cascade_aim_curve_s1.csv, cascade_aim_curve_s2.csv, cascade_aim_plane.csv and
                                            cascade_aim_x2.csv; --check exits 1 when the file is not what they give
  check --template=STATE1 --control=BORDER_S1.npz --sol2=BORDER_S2.npz [--mutate=period|none]
                       the controls of the fit: a planted field returns its T* and phi; the sol 1 run with a wrong aim fits; the
                       sol 2 run in its fixed frame does not.  Exits 1 when one fails; --mutate=period scales the template's half period
                       by 1.3 and must make it exit 1.

CSVs written, each from the raw files named on the command line: `reread` writes --csv (cascade_aim_control.csv for the sol 1 runs,
cascade_aim_s2.csv and cascade_aim_s3.csv for the sol 2 and 3 runs, cascade_aim_x2_reread.csv for the runs with x2 = +-1e-4, cascade_aim_x2search_reread.csv for the runs of `search`) and --curve
(cascade_aim_curve_s1.csv); `clock` writes cascade_aim_plane.csv (x2 = 0), cascade_aim_x2.csv (x2 = -1e-4), cascade_aim_x2plus.csv (x2 = +1e-4) and cascade_aim_curve_s2.csv; `search` writes cascade_aim_x2search.csv; `clock` on its runs writes cascade_aim_x2search_clock.csv and, on the scan of x2 between -2.5e-5 and -1.5e-5, cascade_aim_x2scan.csv.

`reread` exits 0 when some run fits within 0.25 of its own rms, 1 otherwise.  `np.longdouble` is not used: float64 only.
"""
import csv
import math
import os
import sys

import numpy as np

import cascade as C
from cascade import Evo, events, half_periods, modes, opt, pos, start

Sol = getattr(C, "Sol", None)

FIT_OK = .25
FIT_SPAN = 2.


def template(b, scale=1.):
    """solution 1's field at the center against x = -ln(T* - tau) over one half period, T* from tau(h) = T* (1 - exp(-h))"""
    f0, H0 = b.at(0.)
    h = b.h
    e = Evo(b.n, f0, H0)
    n = 86
    e.run(h, h / n)
    r = np.array(e.rec)
    ts = r[-1, 2] / (1 - math.exp(-h))
    x = -np.log(ts - r[:, 2])
    hp = h * scale
    x = x[0] + (x - x[0]) * scale
    return x, r[:, 3], hp


def make_F(x, H, h):
    x0 = x[0]

    def F(z):
        k = np.floor((z - x0) / h)
        return np.interp(z - k * h, x, H) * np.where(k % 2 == 0, 1., -1.)
    return F


def fit(r, F, h, s_from, core=1e-3):
    """best T* and phi of F(-ln(T* - tau) - phi) to the field of the run r, and the rms ratio"""
    m = (r[:, 0] >= s_from) & (r[:, 5] > core)
    t, y = r[m, 2], r[m, 3]
    if len(t) < 10:
        return None
    te = r[-1, 2]
    rms0 = math.sqrt(np.mean(y ** 2))
    best = (1e9, 0., 0.)
    ph = np.linspace(0, 2 * h, 241)[:-1]
    for d in np.logspace(-7, -0.3, 160):
        x = -np.log(te + d - t)
        v = F(x[None, :] - ph[:, None]) - y[None, :]
        e = np.sqrt((v ** 2).mean(1))
        j = int(e.argmin())
        if e[j] < best[0]:
            best = (e[j], d, ph[j])
    for it in range(3):
        _, d0, p0 = best
        for d in d0 * np.exp(np.linspace(-.3, .3, 25) / (it + 1)):
            x = -np.log(te + d - t)
            for p in p0 + np.linspace(-.1, .1, 21) * h / (it + 1):
                e = math.sqrt(np.mean((F(x - p) - y) ** 2))
                if e < best[0]:
                    best = (e, d, p)
    return best[0] / rms0, te + best[1], best[2], int(m.sum()), (math.log(te + best[1] - t[0]) - math.log(te + best[1] - t[-1])) / h


def runs_of(z):
    if "reclo" in z.files:
        return [(side, str(z["out" + side]), z["rec" + side]) for side in ("lo", "hi")]
    out = []
    for i in range(int(z["n"])):
        out.append(("d=%s" % z["d%d" % i], str(z["out%d" % i]), z["rec%d" % i]))
    return out


def cmd_track(args):
    b = Sol(pos(args)[0])
    out = pos(args)[1]
    a0, eps, smax = opt(args, "a0", 0., float), opt(args, "eps", 1e-3, float), opt(args, "smax", 12., float)
    sh, ish = opt(args, "b", 0., float), opt(args, "idx", 3, int)
    ds = [float(x) for x in opt(args, "d").split(",")]
    w, V = modes(b)
    dat = {"n": len(ds)}
    for i, d in enumerate(ds):
        f0, H = start(b, eps, a0 + d, V)
        e = Evo(b.n, f0, H + sh * V[:, ish].real)
        e.run(smax)
        dat["d%d" % i], dat["out%d" % i], dat["rec%d" % i] = d, e.out, np.array(e.rec)
        print("d %+.3g %s s %.2f tau %.6f" % (d, e.out, e.s, e.tau), flush=True)
    np.savez(out, **dat)
    return 0


def cmd_reread(args):
    b1 = Sol(opt(args, "template"))
    mut = opt(args, "mutate", "none")
    x, H, h = template(b1, 1.3 if mut == "period" else 1.)
    F = make_F(x, H, h)
    s_from = opt(args, "from", 1.5, float)
    rows, ok = [], False
    for path in pos(args):
        z = np.load(path, allow_pickle=True)
        name = os.path.basename(path)[:-4]
        for side, out, r in runs_of(z):
            label = "%s:%s" % (name, side)
            zc, ex = events(r)
            ex = ex[ex[:, 3] > 1e-3]
            hp = half_periods(ex[:, 0]) if len(ex) >= 3 else []
            res = fit(r, F, h, s_from)
            print("%-28s %-9s s_end %.2f tau_end %.6f  extrema %s  half periods (extrema) %s" % (
                label, out, r[-1, 0], r[-1, 2], " ".join("%+.2f" % v for v in ex[:, 1]), " ".join("%.3f" % q for _, q in hp) or "-"))
            if res is None:
                continue
            rel, ts, ph, npt, span = res
            print("%28s solution-1 template: rms ratio %.3f  T* %.6f (tau_end + %.2e)  phi %.3f  on %d records, %.1f half periods long" % (
                "", rel, ts, ts - r[-1, 2], ph, npt, span))
            ok = ok or (rel < FIT_OK and span >= FIT_SPAN)
            rows.append((label, out, "%.4f" % r[-1, 0], "%.6f" % r[-1, 2], "%.4f" % rel, "%.8f" % ts, "%.4f" % ph, npt, "%.2f" % span, len(ex)))
            if opt(args, "curve") and label == opt(args, "curve_run"):
                with open(opt(args, "curve"), "w", newline="") as fh:
                    c = csv.writer(fh)
                    c.writerow(["s", "x", "H0", "fit", "core"])
                    for q in r[r[:, 2] < ts][::2]:
                        xx = -math.log(ts - q[2])
                        c.writerow(["%.4f" % q[0], "%.4f" % xx, "%.5f" % q[3], "%.5f" % F(np.array([xx - ph]))[0], "%.5f" % q[5]])
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["run", "outcome", "s_end", "tau_end", "rms_ratio", "T_star", "phi", "records", "span_half_periods", "extrema"])
            c.writerows(rows)
    print("a run fits the solution-1 template within %.2f of its rms over at least %g half periods:" % (FIT_OK, FIT_SPAN), "yes" if ok else "no")
    return 0 if ok else 1


HOM_SLOPE, HOM_G, HOM_TOL_SLOPE, HOM_TOL_G = 0.40825, 0.75, 0.012, 0.02


def homogeneous(r, slope0):
    """longest stretch of s on which the field at the center has slope -+slope0 over a window of 1, least |grad r|^2 within HOM_TOL_G of
    3/4 and the core beyond 0.5 (windows step by 0.5); returns (from, to, mean slope, mean g) or None"""
    s = r[:, 0]
    good = []
    for a in np.arange(s[0], s[-1] - 1. + 1e-9, .5):
        m = (s >= a) & (s <= a + 1.)
        if m.sum() < 5:
            continue
        sl = np.polyfit(s[m], r[m, 3], 1)[0]
        if abs(abs(sl) - slope0) < HOM_TOL_SLOPE and abs(r[m, 4].mean() - HOM_G) < HOM_TOL_G and r[m, 5].mean() > .5:
            good.append((a, a + 1., sl, r[m, 4].mean()))
    best, cur = [], []
    for w in good:
        cur = cur + [w] if cur and abs(w[0] - cur[-1][0] - .5) < 1e-9 else [w]
        best = max(best, cur, key=len)
    if not best:
        return None
    return best[0][0], best[-1][1], float(np.mean([w[2] for w in best])), float(np.mean([w[3] for w in best]))


def cmd_clock(args):
    """for each border file (the tuned strength x1 of the fastest mode, at the shift b of the file name): the run's own clock.
    T* is the end time of the solution's cycle from the first two extrema of the field at the center, t0 + (t1 - t0)/(1 - exp(-h)) with
    h the half period (--h=, default 3.8485, solution 2's), x = -ln(T* - tau); dwell_own_clock is x at the end of the run minus x at its
    first extremum, in half periods h (blank when T* is not after the end of the run).  dwell_s is the same span in the frame's s.  With --curve=FILE --curve_run=NAME:SIDE the field
    against x of that run is written
    and the tail slope is d(field at the center)/ds over the last 0.5 of s, the flat homogeneous collapse having 0.40825.  hom_from and
    hom_to bound the longest stretch on the homogeneous collapse (homogeneous above); --mutate=slope looks for a slope of 0.6 instead
    and finds none; --expect_hom makes the exit code 1 when some run has no such stretch"""
    hh = opt(args, "h", 3.8485, float)
    slope0 = 0.6 if opt(args, "mutate") == "slope" else HOM_SLOPE
    rows = []
    for path in pos(args):
        z = np.load(path, allow_pickle=True)
        for side, out, r in runs_of(z):
            zc, ex = events(r)
            ex = ex[ex[:, 3] > 1e-3]
            m = r[:, 0] >= r[-1, 0] - .5
            slope = np.polyfit(r[m, 0], r[m, 3], 1)[0]
            dwell, dwell_s = "", ""
            if len(ex) >= 1:
                dwell_s = "%.3f" % ((r[-1, 0] - ex[0, 2]) / hh)
            if len(ex) >= 2:
                t0, t1 = ex[:2, 0]
                ts = t0 + (t1 - t0) / (1 - math.exp(-hh))
                if ts > r[-1, 2]:
                    dwell = "%.3f" % ((math.log(ts - t0) - math.log(ts - r[-1, 2])) / hh)
                if opt(args, "curve") and "%s:%s" % (os.path.basename(path)[:-4], side) == opt(args, "curve_run"):
                    with open(opt(args, "curve"), "w", newline="") as fh:
                        c = csv.writer(fh)
                        c.writerow(["s", "x", "H0", "core"])
                        for q in r[r[:, 2] < ts][::2]:
                            c.writerow(["%.4f" % q[0], "%.4f" % -math.log(ts - q[2]), "%.5f" % q[3], "%.5f" % q[5]])
            hm = homogeneous(r, slope0)
            hom = ("%.1f" % hm[0], "%.1f" % hm[1], "%.4f" % hm[2], "%.3f" % hm[3]) if hm else ("", "", "", "")
            rows.append((os.path.basename(path)[:-4], side, out, "%.17g" % float(z[side]), "%.2f" % r[-1, 0], len(ex),
                         " ".join("%+.2f" % v for v in ex[:, 1]), dwell, dwell_s, "%.3f" % slope, "%.3f" % r[-1, 4]) + hom)
    print("run side outcome x1 s_end extrema  dwell_own_clock dwell_s tail_slope g_end hom_from hom_to hom_slope hom_g")
    for q in rows:
        print("%-12s %-3s %-9s %-24s %6s %2d  %-36s %7s %7s %7s %6s %5s %5s %8s %6s" % q)
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["run", "side", "outcome", "x1", "s_end", "n_extrema", "extrema", "dwell_own_clock_half_periods", "dwell_s_half_periods", "tail_slope", "g_end",
                        "hom_from", "hom_to", "hom_slope", "hom_g"])
            c.writerows(rows)
    return 1 if "--expect_hom" in args and any(not q[-4] for q in rows) else 0


def cmd_search(args):
    """search STATE OUTDIR --lo=X2 --hi=X2 [--b=0 --idx=3 --rounds=10 --per=6 --smax=32 --csv=FILE --mutate=slope]: bisect the strength x2 of the second growing
    mode between two ends of different class, with the strength x1 of the first tuned (cascade.py border --amp, bisected to float64) at every x2.  The class of a
    x2 is N when the horizon side of its run has a stretch on the homogeneous collapse and P when it has none.  Each round runs --per values of x2 at once
    (subprocesses of cascade.py border; set NIT as for it), keeps the first change of class and writes a row for every run.  Exits 1 when the two ends do
    not differ in class, and with --mutate=slope (slope 0.6 sought, so every run is P) it must"""
    import subprocess
    state, outdir = pos(args)[:2]
    lo, hi = opt(args, "lo", None, float), opt(args, "hi", None, float)
    rounds, per = opt(args, "rounds", 10, int), opt(args, "per", 6, int)
    b, idx, smax = opt(args, "b", "0"), opt(args, "idx", "3"), opt(args, "smax", "32")
    slope0 = 0.6 if opt(args, "mutate") == "slope" else HOM_SLOPE
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)
    rows = []

    def batch(tag, xs):
        procs = []
        for k, x2 in enumerate(xs):
            name = os.path.join(outdir, "x2s_%s_%d.npz" % (tag, k))
            cmd = [sys.executable, os.path.join(here, "cascade.py"), "border", state, "-3e-3", "3e-3", name, "--amp", "--x2=%.17g" % x2,
                   "--b=" + b, "--idx=" + idx, "--smax=" + smax]
            procs.append((subprocess.Popen(cmd, stdout=open(name[:-4] + ".log", "w"), stderr=subprocess.STDOUT), name, x2))
        cls = []
        for pr, name, x2 in procs:
            pr.wait()
            z = np.load(name, allow_pickle=True)
            out, r = str(z["outlo"]), z["reclo"]
            zc, ex = events(r)
            ex = ex[ex[:, 3] > 1e-3]
            hm = homogeneous(r, slope0)
            cls.append("N" if hm else "P")
            rows.append((tag, "%.17g" % x2, "%.17g" % float(z["lo"]), out, "%.2f" % r[-1, 0], len(ex), " ".join("%+.2f" % v for v in ex[:, 1]),
                         "%.1f" % hm[0] if hm else "", "%.1f" % hm[1] if hm else "", cls[-1], os.path.basename(name)))
            print(" ".join(str(v) for v in rows[-1][:10]), flush=True)
        return cls

    c0 = batch("end", [lo, hi])
    if c0 != ["N", "P"]:
        print("the ends are not N and P:", c0)
        return 1
    for rd in range(rounds):
        xs = [lo + (hi - lo) * (k + 1) / (per + 1) for k in range(per)]
        cs = ["N"] + batch("r%d" % rd, xs) + ["P"]
        ps = [lo] + xs + [hi]
        i = next(j for j in range(len(cs) - 1) if cs[j] == "N" and cs[j + 1] == "P")
        lo, hi = ps[i], ps[i + 1]
        print("round %d: bracket [%.17g, %.17g] width %.3g  classes %s" % (rd, lo, hi, hi - lo, "".join(cs)), flush=True)
    if opt(args, "csv"):
        with open(opt(args, "csv"), "w", newline="") as fh:
            c = csv.writer(fh)
            c.writerow(["round", "x2", "x1", "outcome", "s_end", "n_extrema", "extrema", "hom_from", "hom_to", "class", "file"])
            c.writerows(rows)
    return 0


def planted(x, H, h, scale):
    """records of a field F(-ln(T* - tau) - phi) with known T* and phi, fitted with the template whose half period is scaled"""
    F = make_F(x, H, h)
    ts, ph = 0.31, 0.7
    tau = ts * (1 - np.exp(-np.linspace(1.5, 9., 400)))
    y = F(-np.log(ts - tau) - ph)
    r = np.zeros((len(tau), 7))
    r[:, 0], r[:, 2], r[:, 3], r[:, 5] = np.linspace(1.5, 9., 400), tau, y, 1.
    Fs = make_F(*template_scaled(x, H, h, scale))
    res = fit(r, Fs, h * scale, 1.5)
    return res, ts, ph


def template_scaled(x, H, h, scale):
    return x[0] + (x - x[0]) * scale, H, h * scale


def cmd_check(args):
    """planted field: T* and phi come back (tolerance 1e-3 in T*, the fit 0.01 of the rms); sol 1 with a wrong aim fits; the scaled
    template does not fit it; the runs of sol 2 in its fixed frame do not fit"""
    b1 = Sol(opt(args, "template"))
    x, H, h = template(b1)
    mut = opt(args, "mutate", "none")
    sc = 1.3 if mut == "period" else 1.
    res, ts, ph = planted(x, H, h, sc)
    bad = []
    rel, tf, pf = res[:3]
    print("planted: rms ratio %.4f  T* %.6f (planted %.6f)  phi %.3f (planted %.3f)" % (rel, tf, ts, pf, ph))
    if not (rel < .01 and abs(tf - ts) < 1e-3 * ts):
        bad.append("planted field not recovered")
    for name, path, want in (("sol 1, b 1e-2", opt(args, "control"), True), ("sol 2, fixed frame", opt(args, "sol2"), False)):
        for side, out, r in runs_of(np.load(path, allow_pickle=True)):
            if side != "lo":
                continue
            q = fit(r, make_F(*template_scaled(x, H, h, sc)), h * sc, 1.5)
            print("%-20s %-9s rms ratio %.3f over %.1f half periods" % (name, out, q[0], q[4]))
            if (q[0] < FIT_OK and q[4] >= FIT_SPAN) != want:
                bad.append(name + (" does not fit" if want else " fits"))
    print("check:", "; ".join(bad) if bad else "all controls as expected")
    return 1 if bad else 0


def read_rows(name):
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), name), newline="") as fh:
        return list(csv.DictReader(fh))


def svg_text(mutate=None):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp"))
    import data_graphs as G

    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "The field at the center against the run's own clock, and the strength that tunes it against the aim",
                  "Top: solution 1 with its aim off by b = 0.01 (its fit) and solution 2 tuned on its threshold (b = -1e-4). Middle: the tuned strength of solution 2 minus its value at b = 0. Bottom: where the runs end with x2 = -1e-4.")
    sh = 1. if mutate == "shift" else 0.
    a, bb = read_rows("cascade_aim_curve_s1.csv"), read_rows("cascade_aim_curve_s2.csv")
    xs = [float(r["x"]) for r in a + bb]
    X, Yp = G.axes(svg, 100, y + 6, 840, 200, (math.floor(min(xs)), math.ceil(max(xs))), (-3.2, 3.2),
                   "-ln(T* - tau), tau the center's proper time, T* the run's end time", "field at the center H(0)", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    for rows, c, label in ((a, G.SERIES[0], "solution 1, b = 0.01"), (bb, G.SERIES[1], "solution 2, tuned, b = -1e-4")):
        svg.add('<polyline fill="none" stroke="%s" stroke-width="1.6" points="%s"><title>%s</title></polyline>' % (
            c, " ".join("%.1f,%.1f" % (X(float(r["x"]) + sh), Yp(float(r["H0"]))) for r in rows), label))
    svg.add('<polyline fill="none" stroke="%s" stroke-width="1.2" stroke-dasharray="4 3" points="%s"><title>fit of the solution-1 cycle</title></polyline>' % (
        G.SERIES[-1], " ".join("%.1f,%.1f" % (X(float(r["x"]) + sh), Yp(float(r["fit"]))) for r in a)))
    G.legend(svg, 940, y - 4, [("solution 1, b = 0.01", G.SERIES[0]), ("its fit", G.SERIES[-1]), ("solution 2, tuned", G.SERIES[1])])
    y += 270
    pl = {}
    for r in read_rows("cascade_aim_plane.csv"):
        if r["side"] == "lo":
            pl[float(r["run"][7:])] = float(r["x1"])
    x0 = pl[0.]
    pts = [(abs(b), v - x0, b) for b, v in sorted(pl.items()) if b != 0. and v - x0 > 0]
    X, Yp = G.axes(svg, 100, y + 6, 840, 200, (5e-6, 6e-3, "log"), (1e-10, 1e-4, "log"), "shift b of the end point", "strength x1 on the threshold minus its value at b = 0",
                   xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    svg.add('<polyline fill="none" stroke="%s" stroke-width="1.2" stroke-dasharray="4 3" points="%s"><title>1.77 b^2</title></polyline>' % (
        G.SERIES[-1], " ".join("%.1f,%.1f" % (X(q), Yp(1.77 * q * q)) for q in (1e-5, 3e-3))))
    for ab, d, b in pts:
        G.marker(svg, "circle" if b > 0 else "square", X(ab), Yp(d), G.SERIES[1] if b > 0 else G.SERIES[0], "b %g: %.4g" % (b, d))
    G.legend(svg, 940, y - 4, [("b > 0 (b < 0 lies beneath, equal to 5 digits)", G.SERIES[1]), ("1.77 b^2", G.SERIES[-1])])
    y += 270
    xr = read_rows("cascade_aim_x2.csv")
    bs = [float(r["run"][5:]) for r in xr]
    X, Yp = G.axes(svg, 100, y + 6, 840, 200, (-6.5e-3, 1.5e-3), (10, 32), "shift b of the end point, solution 2 with x2 = -1e-4 tuned in x1",
                   "s at the end of the run", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    for r, b in zip(xr, bs):
        G.marker(svg, "circle" if r["side"] == "lo" else "square", X(b), Yp(float(r["s_end"])), G.SERIES[0] if r["side"] == "lo" else G.SERIES[1],
                 "b %g, %s: s_end %s, homogeneous collapse from %s to %s" % (b, r["side"], r["s_end"], r["hom_from"] or "-", r["hom_to"] or "-"))
    G.legend(svg, 940, y - 4, [("horizon side", G.SERIES[0]), ("dispersal side", G.SERIES[1])])
    h = G.footnote(svg, ["cascade_aim.py and cascade.py; the cascade_aim CSVs of solver/newmath"], None,
                   ["strength bisected to the bracket of 1.7e-16, the limit of float64; the top curve of solution 2 ends on the horizon"],
                   y + 265, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def cmd_svg(args):
    text = svg_text(opt(args, "mutate"))
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cascade_aim.svg")
    if "--check" in args:
        same = os.path.exists(path) and open(path, encoding="utf-8").read() == text
        print("cascade_aim.svg", "is current" if same else "DIFFERS")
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
    return f(args) if f else (print(__doc__) or 2)


if __name__ == "__main__":
    sys.exit(main())
