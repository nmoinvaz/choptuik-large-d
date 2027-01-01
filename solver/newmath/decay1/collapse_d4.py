#!/usr/bin/env python3
"""collapse_d4.py: a collapse tuned from ordinary data at D = 4, read at the center (#1331; notes/DECAY_SOLUTION1.md).

    collapse_d4.py run A [--dx=1e-4 --Lg=1e-3 --cdt=1e-4 --out=FILE.npz]       (one run: status, end time, extrema of phi at the center)
    collapse_d4.py bisect LO HI --out=DIR [--dx=1e-4 --Lg=1e-3 --cdt=1e-4 --rounds=20 --procs=2 --keep=2]
                                                                   (bracket shrinks by procs + 1 each round; DIR/bis_DX_LG.jsonl)
    collapse_d4.py extrema FILE.npz ...                             (the extrema of phi(0, t) in the files)
    collapse_d4.py approach FILE.npz ...                            (gaps between extrema and their ratios against exp(-Delta/2), the
                                                                   deviations and the ratio of successive deviations)
    collapse_d4.py check [--mutate=sign|gauge]                      (D 4 controls; exit 1 on a miss)

The equations and the grid are those of `solver/matter/ell_collapse.py` (polar-areal gauge, central proper time t, RK4, a grid
r = Lg sinh(x/Lg)) with l = 0, D = n + 2 = 4.  ell_collapse.py builds r^(2l-1) at r = 0 and so gives nan for l = 0; here that
entry is set to 0 (its factor is r^2 (X^2 + Pt^2) / r there).  Data: a Gaussian shell in phi, exp(-((r - 3)/1)^2) times A.
A run is a black hole when status is 1 or 2 (1 - 1/a^2 passes 0.9999 or the step collapses); status 0 is a dispersal.
The grid has spacing dx at the center (r < Lg) and steps of relative size dx/Lg beyond; it resolves the scale r about 20 dx.
`check` runs dx 1e-4 with Lg 5e-3 (Lg 1e-3 is too coarse at dx 1e-4: the gap ratio of the first four extrema came out 1.28) and tests: the bracket of A stays where the run's own fate changes, the critical data shows
the first four central extrema alternating in sign, and the last two gaps between them in the ratio exp(-Delta/2) of 3.4454524
within 10% (the bracket after 14 rounds is 1e-9 wide and each extremum multiplies an error of A by about 100, so later extrema
are off: the fifth gap ratio came out 0.90).  --mutate=sign flips every extremum's sign, --mutate=gauge takes the extrema over the wrong column."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "matter"))

DELTA = 3.4454524
N, L = 2, 0


def run(A, dx=1e-4, Lg=1e-3, rmax=30.0, t_end=30.0, central_dt=1e-4, r0=3.0, delta=1.0, cfl=0.3, eps=0.5, rdisp=6.0):
    import ell_collapse as E
    r = E.make_grid(dx, Lg, rmax)
    chi, X, Pt = E.initial_data(r, A, r0, delta)
    with np.errstate(all="ignore"):
        pw = np.stack([r ** (N - 1), r ** (2 * L - 1), r ** (N + 2 * L - 2), r ** (2 * L - 2), r ** (N + 2 * L), r ** (N + 2 * L + 1)])
    pw[1, 0] = 0.0
    pw[3, 0] = 0.0
    out = E.evolve(r, chi, X, Pt, float(N), L, 0.0, t_end, cfl, eps, 0.9999, central_dt, 7.0, 0.1, 1e9, 0.0, 1, pw, rdisp,
                   1e-3 * dx * cfl, int(t_end / central_dt) + 10, 0.0)
    return dict(status=int(out[0]), t=float(out[1]), peak=float(out[2]), central=out[3])


def extrema(central, column=2):
    """(time, value) of every extremum of the central field: the samples where the slope changes sign, each refined by the parabola
    through its two neighbors."""
    t, f = central[:, 0], central[:, column]
    d = np.diff(f)
    idx = [i for i in range(1, len(d)) if d[i - 1] * d[i] < 0]
    out = []
    for i in idx:
        a, b, c = f[i - 1], f[i], f[i + 1]
        den = a - 2 * b + c
        s = 0.5 * (a - c) / den if den != 0 else 0.0
        out.append((float(t[i] + s * (t[i + 1] - t[i])), float(b - 0.25 * (a - c) * s)))
    return out


def approach(central):
    """Rows (k, gap ratio, its deviation from exp(-DELTA/2), deviation over the previous deviation, |extremum|) of the central extrema."""
    ex = extrema(central)
    gaps = [ex[i + 1][0] - ex[i][0] for i in range(len(ex) - 1)]
    want = float(np.exp(-DELTA / 2))
    rows, prev = [], None
    for k in range(len(gaps) - 1):
        r = gaps[k + 1] / gaps[k]
        dev = r - want
        rows.append((k, r, dev, dev / prev if prev else float("nan"), abs(ex[k + 2][1])))
        prev = dev
    return want, gaps, rows


def kw_of(argv):
    return {a[2:].split("=", 1)[0]: a[2:].split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}


def one(args):
    A, dx, Lg, cdt = args
    t0 = time.time()
    o = run(A, dx=dx, Lg=Lg, central_dt=cdt)
    return A, o, time.time() - t0


def bisect(lo, hi, out, dx, Lg, rounds, procs, keep, cdt):
    os.makedirs(out, exist_ok=True)
    log = os.path.join(out, f"bis_{dx:g}_{Lg:g}.jsonl")
    last = {}
    with ProcessPoolExecutor(procs) as ex:
        for k in range(rounds):
            pts = [lo + (hi - lo) * (j + 1) / (procs + 1) for j in range(procs)]
            res = list(ex.map(one, [(p, dx, Lg, cdt) for p in pts]))
            for A, o, sec in res:
                bh = o["status"] > 0
                with open(log, "a") as fh:
                    fh.write(json.dumps(dict(round=k, A=A, status=o["status"], t=o["t"], seconds=round(sec, 1),
                                             extrema=len(extrema(o["central"])))) + "\n")
                last[A] = o
            nlo, nhi = lo, hi
            for A, o, _ in res:
                if o["status"] > 0:
                    nhi = min(nhi, A)
                else:
                    nlo = max(nlo, A)
            lo, hi = (nlo, nhi) if nlo < nhi else (lo, hi)
            print(f"round {k}: [{lo!r}, {hi!r}] {[(r[1]['status'], round(r[1]['t'], 5)) for r in res]}", flush=True)
            if k >= rounds - keep:
                for A, o, _ in res:
                    np.savez_compressed(os.path.join(out, f"run_{dx:g}_{Lg:g}_{A!r}.npz"), A=A, status=o["status"], central=o["central"])
    print(f"bracket [{lo!r}, {hi!r}]")


def check(mutate):
    dx, Lg = 1e-4, 5e-3
    fails = []
    for A, want in ((0.1, 0), (0.3, 1)):
        o = run(A, dx=dx, Lg=Lg)
        if (o["status"] > 0) != bool(want):
            fails.append(f"A {A}: status {o['status']}")
    lo, hi = 0.18536, 0.18538
    for _ in range(14):
        m = 0.5 * (lo + hi)
        o = run(m, dx=dx, Lg=Lg)
        lo, hi = (lo, m) if o["status"] > 0 else (m, hi)
    o = run(hi, dx=dx, Lg=Lg)
    ex = extrema(o["central"], 3 if mutate == "gauge" else 2)
    if mutate == "sign":
        ex = [(t, -v if i % 2 else v) for i, (t, v) in enumerate(ex)]
    ex = ex[:4]
    if len(ex) < 4:
        fails.append(f"{len(ex)} extrema, 4 needed")
    else:
        if any(ex[i][1] * ex[i + 1][1] >= 0 for i in range(len(ex) - 1)):
            fails.append("extrema do not alternate in sign")
        g = [ex[i + 1][0] - ex[i][0] for i in range(len(ex) - 1)]
        ratio = g[-1] / g[-2]
        want = float(np.exp(-DELTA / 2))
        if abs(ratio - want) > 0.1 * want:
            fails.append(f"last two gaps between the first four extrema ratio {ratio:.4f}, {want:.4f} wanted")
    for f in fails:
        print("FAIL", f)
    print("collapse_d4 check:", "FAILED" if fails else "passed", f"({len(ex)} extrema)")
    return 1 if fails else 0


def main(argv):
    kw = kw_of(argv)
    args = [a for a in argv if not a.startswith("--")]
    dx, Lg = float(kw.get("dx", 1e-4)), float(kw.get("Lg", 1e-3))
    if len(args) == 2 and args[0] == "run":
        o = run(float(args[1]), dx=dx, Lg=Lg, central_dt=float(kw.get("cdt", 1e-4)))
        print(o["status"], o["t"], o["peak"])
        for t, v in extrema(o["central"]):
            print(f"  {t:.6f} {v:.8f}")
        if "out" in kw:
            np.savez_compressed(kw["out"], A=float(args[1]), status=o["status"], central=o["central"])
    elif len(args) == 3 and args[0] == "bisect":
        bisect(float(args[1]), float(args[2]), kw["out"], dx, Lg, int(kw.get("rounds", 20)), int(kw.get("procs", 2)), int(kw.get("keep", 2)),
               float(kw.get("cdt", 1e-4)))
    elif len(args) >= 2 and args[0] == "extrema":
        for p in args[1:]:
            z = np.load(p)
            print(p, "A", float(z["A"]), "status", int(z["status"]))
            for t, v in extrema(z["central"]):
                print(f"  {t:.6f} {v:.8f}")
    elif len(args) >= 2 and args[0] == "approach":
        for p in args[1:]:
            z = np.load(p)
            want, gaps, rows = approach(z["central"])
            print(p, "A", float(z["A"]), f"exp(-Delta/2) {want:.6f}", "gaps", " ".join(f"{g:.6f}" for g in gaps))
            for k, r, dev, q, v in rows:
                print(f"  k {k}: gap ratio {r:.6f} deviation {dev:+.6f} deviation over previous {q:+.4f} |extremum| {v:.5f}")
    elif args == ["check"]:
        return check(kw.get("mutate", ""))
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
