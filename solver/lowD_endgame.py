#!/usr/bin/env python3
"""The D -> 3 behavior of the centre-slope spectrum (notes/LOW_D.md section 21): |F_1| and the decay rate beta of the
highest-M stored state at each D, and which of four forms describes |F_1| as e = D - 3 -> 0.

    python3 solver/lowD_endgame.py table OUT.csv SOURCES.csv SPECTRUM.jsonl [...] [--mutate=round6|unconverged]
    python3 solver/lowD_endgame.py fit [CSV] [--mutate=plant_P]

table: one row per D (the highest M wins) from lowD_spectrum.py's --json output, with each state's source from
SOURCES.csv (columns file, source, and optionally converged, from the record of each state's solve: a state whose
entry is not True is refused). D is written with six decimals, or in full where the state's D has more digits
(the 22-node walk, 3.125e-5 apart), and the table refuses to write a D that does not read back as its state's.
--mutate=round6 writes every D with six decimals and --mutate=unconverged marks one state unconverged: both must fail.
fit: the planted controls, then the forms on the real rows (default CSV
hp/data/f1_beta_lowD.csv). Exits 1 if a control fails. --mutate=plant_P plants a power law where the first control
expects the finite limit, and must fail.

Forms, fitted on e <= 0.05, 0.1 and 0.2 by la.lstsq: P power law ln|F_1| = a - q ln e; F finite limit
|F_1| = F0 - c e^p (p scanned 0.20-1.50); L logarithm |F_1| = a - b ln e; K ln|F_1| = a + s / sqrt(e). F is chosen
when its rms residual at e <= 0.1 is at least 5x below the others' and F0 holds to 1% over the windows; L when b holds
to 2% and F's p sits at its scan edge; P or K when 5x below every other form; else undecided.
"""
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(HERE, "proof"))
import la  # noqa: E402

CSV = os.path.join(ROOT, "hp", "data", "f1_beta_lowD.csv")
WINDOWS = (0.05, 0.1, 0.2)


def d_key(D, mutate=None):
    """the D a row is keyed and written by: six decimals for the D of the first table, the state's own double for a D
    with more digits (the 22-node walk's grid of 3.125e-5); --mutate=round6 rounds every D to six decimals"""
    return round(D, 6) if mutate == "round6" or round(D, 6) == D else D


def d_text(key):
    return f"{key:.6f}".rstrip("0") if round(key, 6) == key else repr(key)


def table(out, sources, spectra, mutate=None):
    with open(sources, newline="") as f:
        rows = list(csv.DictReader(f))
    src = {r["file"]: r["source"] for r in rows}
    # a converged entry (from the record each state's solve wrote) must be True; rows without one are #1273's
    conv = {r["file"]: r["converged"] for r in rows if r.get("converged")}
    if mutate == "unconverged" and conv:
        conv[next(iter(conv))] = "False"
    best = {}
    for p in spectra:
        for line in open(p):
            r = json.loads(line)
            name = os.path.basename(r["file"])
            key = d_key(r["D"], mutate)
            if name not in src:
                sys.exit(f"no source for {name}")
            if conv.get(name, "True") != "True":
                sys.exit(f"{name}: its record does not say converged ({conv[name]})")
            if key not in best or r["res"] > best[key]["res"]:
                best[key] = dict(r, file=name)
    # each written D must read back as the D its state was solved at
    lost = [(r["file"], d_text(k), r["D"]) for k, r in best.items() if float(d_text(k)) != r["D"]]
    if lost:
        sys.exit(f"{len(lost)} rows would not keep their state's D, e.g. {lost[0][0]}: {lost[0][1]} for {lost[0][2]!r}")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "M", "Delta", "F1", "F3_F1", "beta", "beta_over_sqrt_e", "fit_k", "source"])
        for key in sorted(best):
            r = best[key]
            w.writerow([d_text(key), r["res"], repr(r["Delta"]), repr(r["F1"]), f"{r['F3_F1']:.6f}",
                        f"{r['beta']:.6f}", f"{r['beta'] / math.sqrt(key - 3):.6f}", f"{r['fit'][0]}-{r['fit'][1]}",
                        src[r["file"]]])
    print(f"wrote {out}: {len(best)} rows, D {min(best)}-{max(best)}")


def load(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    e = np.array([float(r["D"]) - 3 for r in rows])
    return e, np.array([float(r["F1"]) for r in rows]), np.array([float(r["beta"]) for r in rows])


def lin(A, y):
    x = la.lstsq(A, y, cov=False).x
    return x, y - A @ x


def fits(e, F, emax):
    m = e <= emax
    e, F = e[m], F[m]
    one = np.ones_like(e)
    out = {}
    x, r = lin(np.c_[one, -np.log(e)], np.log(F))
    out["P"] = dict(x=x, r=F * r, text=f"q {x[1]:.4f}")
    x, r = lin(np.c_[one, -np.log(e)], F)
    out["L"] = dict(x=x, r=r, text=f"b {x[1]:.3f}")
    x, r = lin(np.c_[one, e ** -0.5], np.log(F))
    out["K"] = dict(x=x, r=F * r, text=f"s {x[1]:.4f}")
    best = None
    for p in np.round(np.arange(0.20, 1.5001, 0.01), 2):
        x, r = lin(np.c_[one, -(e ** p)], F)
        rms = math.sqrt(np.mean(r ** 2))
        if best is None or rms < best[0]:
            best = (rms, p, x, r)
    _, p, x, r = best
    edge = p in (0.20, 1.50)
    out["F"] = dict(x=x, r=r, p=p, edge=edge, text=f"F0 {x[0]:.2f} c {x[1]:.1f} p {p:.2f}" + (" EDGE" if edge else ""))
    for v in out.values():
        v["rms"] = math.sqrt(np.mean(v["r"] ** 2))
    return out


def choose(e, F, verbose=False, tag=""):
    res = {w: fits(e, F, w) for w in WINDOWS}
    if verbose:
        for w in WINDOWS:
            print(f"{tag}e <= {w}: " + "  ".join(f"{k} rms {res[w][k]['rms']:.2e} ({res[w][k]['text']})"
                                                for k in "PFLK"))
    mid = res[0.1]
    F0 = [res[w]["F"]["x"][0] for w in WINDOWS]
    edge = any(res[w]["F"]["edge"] for w in WINDOWS)
    if mid["F"]["rms"] * 5 <= min(mid[k]["rms"] for k in "PLK") and max(F0) / min(F0) - 1 <= 0.01 and not edge:
        return "F", F0
    b = [res[w]["L"]["x"][1] for w in WINDOWS]
    if max(b) / min(b) - 1 <= 0.02 and edge:
        return "L", b
    for k in "PK":
        if mid[k]["rms"] * 5 <= min(mid[j]["rms"] for j in "PFLK" if j != k):
            return k, None
    return "undecided", F0


def fit(path, mutate=None):
    e, F, beta = load(path)
    rng = np.random.default_rng(7)

    def noisy(y):
        return y * (1 + 1e-6 * rng.standard_normal(len(y)))

    plant_F = noisy(50 * e ** -0.9) if mutate == "plant_P" else noisy(300 - 600 * e ** 0.5)
    ok = True
    print("controls (planted at the real e points, relative noise 1e-6)")
    for name, want, y in (("C1 finite limit F0 300", "F", plant_F), ("C2 logarithm b 50", "L", noisy(40 - 50 * np.log(e))),
                          ("C3 power law q 0.9", "P", noisy(50 * e ** -0.9))):
        got, extra = choose(e, y)
        good = got == want and (want != "F" or all(abs(v / 300 - 1) <= 0.01 for v in extra))
        ok &= good
        print(f"  {name}: chose {got} {'' if extra is None else np.round(extra, 3)}  {'ok' if good else 'FAIL'}")
    keep = np.argsort(e)[4:]
    got, _ = choose(e[keep], noisy(300 - 600 * e[keep] ** 0.5))
    ok &= got == "F"
    print(f"  C4 finite limit without the four lowest e: chose {got}  {'ok' if got == 'F' else 'FAIL'}")
    if not ok:
        print("controls FAILED: no reading of the real data")
        return 1
    print(f"\n{len(e)} rows, D {3 + e.min():.5f}-{3 + e.max():.3f}")
    got, extra = choose(e, F, verbose=True, tag="  ")
    print(f"reading: {got} {'' if extra is None else np.round(extra, 3)}")
    print("local exponents between neighbours at least 0.001 apart (q = -dln|F1|/dln e):")
    last = 0
    for i in range(1, len(e)):
        if e[i] - e[last] < 0.0009:
            continue
        q = -math.log(F[i] / F[last]) / math.log(e[i] / e[last])
        if e[last] < 0.025 or e[i] > 0.55:
            print(f"  D {3 + (e[i] + e[last]) / 2:.5f}: q {q:.4f}")
        last = i
    m = e <= 0.1
    for name, extra in (("L + e", [e[m]]), ("L + e + e ln e", [e[m], e[m] * np.log(e[m])])):
        x, r = lin(np.c_[np.ones(m.sum()), -np.log(e[m]), *extra], F[m])
        print(f"  {name} on e <= 0.1: b {x[1]:.3f}, rms {math.sqrt(np.mean(r ** 2)):.2e}")
    x, r = lin(np.c_[np.ones(m.sum()), np.sqrt(e[m])], beta[m] / np.sqrt(e[m]))
    print(f"beta/sqrt(e) = {x[0]:.4f} {x[1]:+.4f} sqrt(e) on e <= 0.1 ({m.sum()} rows), rms {math.sqrt(np.mean(r ** 2)):.1e}")
    return 0


def main():
    a = [s for s in sys.argv[1:] if not s.startswith("--")]
    opts = dict(s[2:].split("=", 1) for s in sys.argv[1:] if s.startswith("--") and "=" in s)
    if a and a[0] == "table" and len(a) >= 4:
        table(a[1], a[2], a[3:], opts.get("mutate"))
    elif a and a[0] == "fit":
        sys.exit(fit(a[1] if len(a) > 1 else CSV, opts.get("mutate")))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
