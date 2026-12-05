#!/usr/bin/env python3
"""Error budget for Delta_inf: how the large-D limit of the double-double points moves with the fit choices.

    python3 dinf_budget.py                 (about 3-6 minutes; nothing is written)
    python3 dinf_budget.py --dsnap=61.03   the old window of the rows (the 1.5e-8 bar of before 2026-12-05)

Grid: model (series in 1/D, in 1/(D-2)) x degree (14, 16, 18, 20, 22) x lower end of the fit (D >= 10, 12, 15) x
upper end / data snapshot (D <= 45, 65.0, 67.767091; with --dsnap=61.03: 45, 60.1, 61.03) x cleaning (dd_fits_mp.clean on / off). Each fit is the same
least-squares Chebyshev fit as hp/dd_fits_mp.py (60 digits), solved through the normal equations of the degree-22
basis so one Gram matrix serves every degree of a group (the Chebyshev basis on the fitted range is well conditioned,
and at 60 digits the squared condition number costs nothing; checked against dd_fits_mp.fit below). The limit is
the value at 1/D = 0.

Which fits count: reaching the noise floor (largest residual within 2.5x of the group's best, marked *) is
necessary but not enough, because once the data are resolved every further degree only adds freedom at the
unconstrained end 1/D -> 0 (the limits of degrees 20-22 on narrow ranges wander by 1e-7 to 1e-6 at the same
residual). The budget therefore uses, in each group, the two lowest degrees that reach the floor (marked +).
"""
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dd_fits_mp as F  # noqa: E402

mp.mp.dps = 60
DEGS = (14, 16, 18, 20, 22)
DMAX = 22
DSNAP_OLD = 61.03      # the old window's end: the 857 rows the bar of 1.5e-8 was derived on (hp/planted_dinf.py)
DSNAP = 67.767091      # upper end of the data snapshot: no fit reads a row above it (the 1199 rows of the bar of 3.0e-9, #1189)
UPPERS = {DSNAP_OLD: (60.1, DSNAP_OLD), DSNAP: (65.0, DSNAP)}   # the two upper ends of the 48 fits, per snapshot


def load_snapshot(pts=None, dsnap=None):
    """(points, D list) of the data set behind the 48 fits: the table's rows up to D = DSNAP, which is every row a fit
    reads. Rows above it enter no fit, and planted_dinf.py draws its noise along this list, so a table that grows above
    DSNAP must not change it. main() here and the planted tests take their rows from this function. dsnap moves the end:
    planted_dinf.py passes DSNAP_OLD (its logged grid is the 857 rows of D <= 61.03), planted_dinf_w67.py and the default
    are the window to D 67.767091 (#1189)."""
    pts = F.load_points()[0] if pts is None else pts
    allD = sorted(d for d in pts if d <= (DSNAP if dsnap is None else dsnap))
    return {d: pts[d] for d in allD}, allD


def design(Ds, model):
    t = [F.MODELS[model](d) for d in Ds]
    a, b = min(t), max(t)
    return F.cheb_rows(t, a, b, DMAX), a, b


def fits_all_degrees(pts, Ds, model):
    """{deg: (limit, max residual)} for every degree in DEGS, from one Gram matrix."""
    X, a, b = design(Ds, model)
    y = [pts[d] for d in Ds]
    N, K = len(Ds), DMAX + 1
    G = [[mp.fsum(X[i, j] * X[i, k] for i in range(N)) for k in range(K)] for j in range(K)]
    r = [mp.fsum(X[i, j] * y[i] for i in range(N)) for j in range(K)]
    t0 = F.cheb_rows([mp.mpf(0)], a, b, DMAX)          # basis at 1/D = 0 (both models vanish as D -> infinity)
    out = {}
    for deg in DEGS:
        m = deg + 1
        c = mp.lu_solve(mp.matrix([row[:m] for row in G[:m]]), mp.matrix(r[:m]))
        res = max(abs(mp.fsum(X[i, j] * c[j] for j in range(m)) - y[i]) for i in range(N))
        lim = mp.fsum(t0[0, j] * c[j] for j in range(m))
        out[deg] = (lim, res)
    return out


def main():
    T0 = time.time()
    dsnap = float(next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--dsnap=")), DSNAP))
    if dsnap not in UPPERS:
        raise SystemExit(f"--dsnap must be one of {sorted(UPPERS)}")
    pts, allD = load_snapshot(dsnap=dsnap)
    # consistency check of the normal-equation solve against dd_fits_mp.fit (QR) on one case
    Ds = [d for d in allD if 10 <= d <= 45]
    ev, res, _ = F.fit(pts, Ds, "1/D", 16)
    chk = fits_all_degrees(pts, Ds, "1/D")[16]
    print(f"check vs dd_fits_mp.fit (1/D, degree 16, 10 <= D <= 45): limit differs by {mp.nstr(abs(chk[0] - F.limit(ev)), 2)}, "
          f"max residual {mp.nstr(chk[1], 3)} vs {mp.nstr(res, 3)}", flush=True)
    rows = grid(pts, allD, T0, dmaxes=(45,) + UPPERS[dsnap])
    report(rows, T0, dsnap)


def grid(pts, allD, T0=None, verbose=True, dmaxes=(45,) + UPPERS[DSNAP]):
    """The fit grid: one row (dmax, dmin, clean, model, deg, limit, max residual, used) per fit. Shared with
    planted_dinf.py, which runs synthetic data through exactly this path."""
    T0 = T0 or time.time()
    rows = []
    for dmax in dmaxes:
        for dmin in (10, 12, 15):
            base = [d for d in allD if dmin <= d <= dmax]
            for clean in (True, False):
                Ds = F.clean(pts, base, verbose=False) if clean else base
                for model in ("1/D", "1/n"):
                    r = fits_all_degrees(pts, Ds, model)
                    floor = min(v[1] for v in r.values())
                    at = [deg for deg in DEGS if r[deg][1] <= 2.5 * floor]
                    use = set(at[:2])
                    for deg, (lim, res) in r.items():
                        rows.append((dmax, dmin, clean, model, deg, lim, res, deg in use))
                    if not verbose:
                        continue
                    print(f"D {dmin:>2}..{dmax:<5}  {'clean' if clean else 'all  '}  {model:3s}  N {len(Ds):3d}  "
                          + "  ".join(f"{deg}:{mp.nstr(lim, 10)}{'+' if deg in use else ('*' if deg in at else ' ')}"
                                      for deg, (lim, res) in r.items())
                          + f"   floor {mp.nstr(floor, 2)}   ({time.time() - T0:.0f} s)", flush=True)
    return rows


def quoted(rows):
    """The selection behind the quoted bar (README): the used fits on the two upper ends of the snapshot, any cleaning,
    any Dmin."""
    L = [r[5] for r in rows if r[7] and r[0] > 50]
    return min(L), max(L), len(L)


def report(rows, T0, dsnap=DSNAP):
    u1, u2 = UPPERS[dsnap]
    print("\n* = reaches the noise floor (max residual within 2.5x of the group's best); "
          "+ = one of the two lowest such degrees, used below")
    print("\nSpread of the limits used (+):")
    for label, sel in (("all fits", lambda r: True),
                       ("D <= 45 (fit range of the held-out test)", lambda r: r[0] == 45),
                       (f"D <= {u1} snapshot", lambda r: r[0] == u1),
                       (f"D <= {u2} (all data)", lambda r: r[0] == u2),
                       (f"D <= {u2}, cleaned", lambda r: r[0] == u2 and r[2]),
                       (f"D <= {u2}, cleaned, D >= 10", lambda r: r[0] == u2 and r[2] and r[1] == 10),
                       (f"D <= {u1} and {u2}, any cleaning, any Dmin", lambda r: r[0] > 50),
                       ("  model 1/D only", lambda r: r[0] > 50 and r[3] == "1/D"),
                       ("  model 1/(D-2) only", lambda r: r[0] > 50 and r[3] == "1/n"),
                       ("  cleaning off only", lambda r: r[0] > 50 and not r[2]),
                       ("  D >= 15 only", lambda r: r[0] > 50 and r[1] == 15)):
        L = [r[5] for r in rows if r[7] and sel(r)]
        if L:
            print(f"  {label:42s} {len(L):3d} fits: {mp.nstr(min(L), 11, strip_zeros=False)} .. {mp.nstr(max(L), 11, strip_zeros=False)}   "
                  f"spread {mp.nstr(max(L) - min(L), 2)}, centre {mp.nstr((max(L) + min(L)) / 2, 11, strip_zeros=False)}")
    lo, hi, n = quoted(rows)
    centre = (lo + hi) / 2
    if dsnap == DSNAP:
        # the quoted value: the centre less the correction of the planted-truth test at this window (planted_dinf_w67.py)
        import json
        t = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "planted_dinf_w67.json")))
        o = mp.mpf(t["o"])
        print(f"\nQuoted: the centre of the {n} fits {mp.nstr(centre, 11, strip_zeros=False)} less the planted-truth correction "
              f"{mp.nstr(o, 4)} (hp/data/planted_dinf_w67.json) = {mp.nstr(centre - o, 11, strip_zeros=False)} +- {t['B']:.1e}")
    else:
        print(f"\nQuoted (the old bar): the centre {mp.nstr(centre, 10)} less 0.8e-8 = {mp.nstr(centre - mp.mpf('0.8e-8'), 10)} +- 1.5e-8")
    print(f"\n({time.time() - T0:.0f} s)")


if __name__ == "__main__":
    main()
