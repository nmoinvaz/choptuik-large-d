#!/usr/bin/env python3
"""Is the gain of the loop one? C of notes/REST_LENGTH.md at many D and solutions, without and with the core's wave passing the later reversals (#1326).

Run from the repository's root as `python3 solver/newmath/rest_gain.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  list                                               the states read, one per line
  one  DIR K D PATH [--mutate=mass|quarter|period]   C of one state, both readings, one json line on stdout. PATH is relative to DIR
  table ROWS                                         rest_gain.csv from the rows of `all` (ROWS holds the .jsonl files of the normal run), the table and the decision
  check DIR ROWS [--mutate=plant]                    D 4 solution 4 against the stored values of rest_length.py, the planted case (plant: the scale not carried
                                                     into the slope), and the controls: ROWS also holds the runs with --mutate=mass, quarter and period

A: the steady self-similar core of the center's rate, read along ln(r/T) = 0.6 and 1.0 (rest_length.py `table`, for any D from the center's path of the state).
S: the solved leftover field along curves of depth 0.3, 0.4, 0.5 (rest_length.py `solved`). DIR is the directory of the second raw repository."""
import csv
import json
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
CSV = os.path.join(HERE, "rest_gain.csv")
FIELDS = ["D", "solution", "reading", "size", "turns", "spread", "h", "state"]

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import rest_length as rl  # noqa: E402
sys.argv = argv
import rest_length_review as rr  # noqa: E402
rw, pc = rl.rw, rl.pc
WINDOWS = ((0.1, 0.5), (0.05, 0.3), (0.2, 0.5), (0.3, 0.6), (0.1, 0.7))
FACTORS = {}


def core_factor(D, F, m2=None):
    """the review's factor (rest_length_review.core_factor), with m^2 = m2 for the control that takes another mass"""
    if m2 is None:
        return rr.core_factor(D, F)
    import mpmath as mp
    n, a = D - 2, rr.geometry(D)[1]
    m = mp.sqrt(m2)
    g = mp.polyroots([F * F - 1, n * F * F, 2 * n * F * F])
    for root in g:
        ch, sh = root / (mp.sqrt(n) * F) / m, (mp.mpf(n) / 2 + root) / mp.sqrt(n) / m
        q = mp.log(ch + sh)
        if mp.im(q) < 0:
            break
    out = mp.mpc(1)
    for i in range(60):
        k = m * mp.cosh(q + a + 2 * a * i)
        out /= mp.exp(mp.loggamma(1 + k) + mp.loggamma(k) - 2 * mp.loggamma(0.5 + k)) * (k - rr.LINE) / (k + rr.LINE)
        if abs(k) > 1e9:
            break
    return complex(out)


def factor_at(D, F, m2=None):
    """the factor at one F; the oscillating tail needs F^2 (8 - n) > 8, below it the factor is that at the edge"""
    n = D - 2
    lo = math.sqrt(8 / (8 - n)) + 0.005 if n < 8 else 1.0
    try:
        return core_factor(D, max(F, lo), m2)
    except SystemExit:
        return core_factor(D, lo + 0.05, m2)


def factor_grid(D, m2=None):
    """the factor on a grid of F for D, as a function of F for the integral (complex, interpolated in size and turns)"""
    key = (round(D, 6), m2)
    if key not in FACTORS:
        Fs = np.linspace(1.15, 3.2, 42)
        v = np.array([factor_at(D, F, m2) for F in Fs])
        FACTORS[key] = (Fs, np.log(np.abs(v)), np.unwrap(np.angle(v)))
    Fs, lg, ph = FACTORS[key]
    return lambda F: np.exp(np.interp(F, Fs, lg) + 1j * np.interp(F, Fs, ph))

S4LOW, LOW4, QUIET, HID, W2 = ("I1326-s4low-win2/walk/", "I1326-low4-mm5/s4walk/", "I1326-quiet-mm5/", "I1335-hidring-macm3/states/rt/", "I1335-waves2-surface/s3states/")
REPOS = {"raw": "choptuik-large-d-raw", "raw2": "choptuik-large-d-raw2", "raw3": "choptuik-large-d-raw3"}
LOWD, MODES = "raw:I1326-lowd-mm5/rt/rtwalk/", "raw:I1328-modes-"
STATES = [(4, 3.5, S4LOW + "M160/3.5.rts"), (4, 3.7, S4LOW + "M160/3.7.rts"), (4, 3.9, LOW4 + "fine128b/3.9.rts"), (4, 4.0, QUIET + "s4_D4_M192.rts"),
          (4, 4.1, LOW4 + "fine128b/4.1.rts"), (4, 4.3, LOW4 + "fine128b/4.3.rts"), (4, 4.5, LOW4 + "fine128b/4.5.rts"), (4, 4.7, LOW4 + "M128/4.7.rts"),
          (4, 5.0, LOW4 + "M128/5.rts"), (4, 5.0, "I1326-fourth-checks-mm5/s4/fine128/5.rts"),
          (3, 3.5, HID + "s3_3.5.rts"), (3, 3.5, LOWD + "M192_oldnodes/3.5.rts"), (3, 3.7, LOWD + "M192_oldnodes/3.7.rts"), (3, 3.9, HID + "s3_3.9.rts"),
          (3, 3.9, LOWD + "s3/M96/3.9.rts"), (3, 4.0, QUIET + "s3_D4_M128.rts"), (3, 4.1, W2 + "s3_D4.1.rts"), (3, 4.1, LOWD + "s3/fine96/4.1.rts"),
          (3, 4.5, W2 + "s3_D4.5.rts"), (3, 4.5, "I1326-third96-mm5/4.5.rts"), (3, 4.7, W2 + "s3_D4.7.rts"), (3, 4.7, "I1326-third96-mm5/s3/fine96/4.7.rts"),
          (3, 5.0, W2 + "s3_D5.rts"), (3, 5.0, "I1326-third96-mm5/s3/fine96/5.rts"),
          (2, 4.0, QUIET + "s2_D4_M96.rts"), (2, 5.0, "I1326-whole-d-dh170/at/s2_D5_M96.rts"),
          (1, 3.5, "I1326-split-mm5/in/3.5.rts"), (1, 3.7, MODES + "sprite3/highm15_D3.7000_M256_o96.rts"), (1, 3.9, HID + "D3.9.rts"),
          (1, 4.0, QUIET + "s1_D4_M48.rts"), (1, 4.0, MODES + "dh170/st/d4_M96.rts"), (1, 5.0, MODES + "sprite3/f_m64_D5.0000_o48.rts")]


def resolve(root, path, cache):
    """the path of a state relative to DIR (the folder that holds the clones): raw: is the first data repository, whose clone on this machine is old, so a
    file it lacks is read from its origin/main with git show into `cache`"""
    repo, _, rest = path.partition(":") if ":" in path else ("raw2", "", path)
    base = os.path.join(root, REPOS[repo])
    if os.path.exists(os.path.join(base, rest)):
        return os.path.join(base, rest)
    out = os.path.join(cache, rest.replace("/", "_"))
    if not os.path.exists(out):
        os.makedirs(cache, exist_ok=True)
        with open(out, "wb") as f:
            subprocess.run(["git", "-C", base, "show", "origin/main:" + rest], stdout=f, check=True)
    return out


def turns(v):
    return float(np.angle(v) / 2 / math.pi)


def pars(R):
    """mass (the control replaces m^2 by 2), and the index shift of phi (the control: a quarter of the turn of pi/w0)"""
    return (2.0 if MUT == "mass" else None), (0.25 if MUT == "quarter" else 0)


def path_of(R):
    """the center's rest as rest_length.center gives it: half period, size, field f, ln(time left) L, rate F"""
    f, L, F = R.path
    return dict(h=R.h * (1.05 if MUT == "period" else 1), A=float(f[-1]), f=f, L=L, F=F)


def steady(R, z):
    """left over right side for the steady core of the center's rate, at ln(r/T) = z, any D"""
    from scipy.interpolate import RectBivariateSpline
    n, s, h, D = R.n, R.s, path_of(R)["h"], R.D
    c = path_of(R)
    key = round(D, 6)
    if key not in TAILS:
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        TAILS[key] = RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a]))
    share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, 0.7, 160)
    L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
    rn = math.sqrt(n)
    X, T = rn * (L + z), rn * f + h * rn / 2 * s
    i = (X < 0) & (X * X > 1.02 * T * T + 1)
    y, y1 = TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z), TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z, dy=1)
    y, y1 = y * PLANT, y1 * (1 if MUT == 'plant' else PLANT)
    E = np.exp(rn * X[i] / 2)
    mass, q = pars(R)
    cum = rl.flux(D, h, X[i], T[i], y * E, (y1 / rn + y * rn / 2) * E, mass, q)
    tgt = rl.target(D, h)
    inside = np.sum(np.diff(np.r_[0, cum]) * factor_grid(D, 2.0 if MUT == "mass" else None)(F[i])) / tgt
    return cum[-1] / tgt, inside, c


def mean_rate(c, lo, hi):
    """the mean of F over the share lo to hi of the rest"""
    share = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1])
    x = np.linspace(lo, hi, 400)
    return float(np.mean(np.interp(x, share, c["F"])))


TAILS = {}
PLANT = 1.0


def solved(R):
    mass, q = pars(R)
    h, out = R.h * (1.05 if MUT == "period" else 1), []
    fac = 1 / rl.target(R.D, h)
    for depth in (0.3, 0.4, 0.5):
        near, t, got = [min(R.nodes, key=lambda v, p=p: abs(v - depth - p)) for p in (-0.02, 0, 0.02)], np.linspace(-2 * np.pi, 4 * np.pi, 6001), []
        for x in near:
            X, T, y, g = R.line(x, t)
            a, b = R.dist(X, T)
            i = (a > 1) & (b > 1) & (X < 0) & (X * X > T * T) & (np.gradient(g) > 0)
            got.append((X[i], T[i], R.left(y[i], a[i], b[i]) * np.exp(math.sqrt(R.n) * X[i] / 2)))
        T = np.linspace(max(g[1].min() for g in got) + 0.05, min(g[1].max() for g in got) - 0.05, 500)
        X, P = (np.array([np.interp(T, g[1], g[i]) for g in got]) for i in (0, 2))
        out.append(rl.flux(R.D, h, X[1], T, P[1], (P[2] - P[0]) / (X[2] - X[0]), mass, q)[-1] * fac)
    return out


def one(directory, k, D, full, path):
    R = rw.Rest(directory, (k, D), full)
    rows = []
    st = [steady(R, z) for z in (0.6, 1.0)]
    A, A2, c = [v[0] for v in st], [v[1] for v in st], st[0][2]
    S = solved(R)
    for name, v in (("A", A), ("A2", A2), ("S", S)):
        m = complex(np.mean(v))
        rows.append(dict(D=D, solution=k, reading=name, size=abs(m), turns=turns(m), spread=float(max(map(abs, v)) / min(map(abs, v)) - 1), h=R.h, state=path,
                         F={f"{a}-{b}": mean_rate(c, a, b) for a, b in WINDOWS}))
    return rows


CONTROLS = ("mass", "quarter", "period")


def read_rows(rows, mut=""):
    out = []
    for f in sorted(os.listdir(rows)):
        if f.endswith(".jsonl") and (f.endswith("_" + mut + ".jsonl") if mut else not any(f.endswith("_" + c + ".jsonl") for c in CONTROLS)):
            out += [json.loads(line) for line in open(os.path.join(rows, f)) if line.strip()]
    return out


def table(rows):
    R = sorted(read_rows(rows), key=lambda r: (r["D"], r["solution"], r["reading"], r["state"]))
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        for r in R:
            w.writerow({k: (f"{r[k]:.5g}" if isinstance(r[k], float) and k != "h" else r[k]) for k in FIELDS})
    print(f"{'D':>5} {'sol':>3} {'A size':>7} {'A turns':>8} {'A spread':>8} | {'S size':>7} {'S turns':>8} {'S spread':>8}  state")
    by = {}
    for r in R:
        by.setdefault((r["D"], r["solution"], r["state"]), {})[r["reading"]] = r
    for (D, k, st), v in by.items():
        a, b = v.get("A"), v.get("S")
        print(f"{D:5g} {k:3d} {a['size']:7.3f} {a['turns']:8.3f} {a['spread']:8.3f} | {b['size']:7.3f} {b['turns']:8.3f} {b['spread']:8.3f}  {st}")
    return by


def decide(by):
    """one column within 5 % of 1 over D 3.5 to 4.5? and ln|C| against D: the line through D 3.7 and 4.3, tested at the other D"""
    bad = 0
    for name in ("A", "S"):
        for k in (3, 4):
            pts = {}
            for (D, kk, _), v in by.items():
                if kk == k and name in v:
                    pts.setdefault(D, []).append(v[name]["size"])
            pts = {D: float(np.mean(v)) for D, v in pts.items()}
            inside = {D: x for D, x in pts.items() if 3.5 <= D <= 4.5}
            stay = all(abs(x - 1) < 0.05 for x in inside.values())
            print(f"{name}0 solution {k}: |C| " + " ".join(f"{D:g}:{x:.3f}" for D, x in sorted(pts.items())) + f"   within 5 % of 1 over 3.5 to 4.5: {stay}")
            if 3.7 in pts and 4.3 in pts:
                sl = (math.log(pts[4.3]) - math.log(pts[3.7])) / 0.6
                test = {D: math.exp(math.log(pts[3.7]) + sl * (D - 3.7)) / x - 1 for D, x in pts.items() if D not in (3.7, 4.3)}
                print("    line through 3.7 and 4.3 (ln|C| = a + b D, b = %.3f) against the others: " % sl + " ".join(f"{D:g}:{100 * e:+.1f}%" for D, e in sorted(test.items())))
            bad |= stay
    return bad


def check(directory, rows):
    bad = 0
    want = {("A", 4.0): (0.958, -0.239), ("S", 4.0): (1.21, -0.226)}
    R = {(r["solution"], r["D"], r["reading"], r["state"]): r for r in read_rows(rows)}
    r = R[(4, 4.0, "A", "I1326-quiet-mm5/s4_D4_M192.rts")]
    ok = abs(r["size"] / 0.958 - 1) < 0.02 and abs(r["turns"] + 0.239) < 0.01
    print(f"D 4 solution 4, steady tail: {r['size']:.3f} at {r['turns']:+.3f}, stored 0.958 at -0.239 (bars 2 % and 0.01): {'pass' if ok else 'FAIL'}")
    bad |= not ok
    global PLANT
    R4 = rw.Rest(directory, (4, 4.0), resolve(directory, STATES[3][2], "/tmp/rest_gain_states"))
    base = steady(R4, 0.6)[0]
    PLANT = 0.5 * np.exp(1j * math.pi / 5)
    got = steady(R4, 0.6)[0]
    PLANT = 1.0
    off = abs(got / (0.5 * np.exp(1j * math.pi / 5) * base) - 1)
    ok = off < 1e-9
    print(f"planted: C of a leftover scaled by 0.5 e^(i pi/5) is that scale times C, off by {off:.1e} (bar 1e-9): {'pass' if ok else 'FAIL'}")
    bad |= not ok
    for mut, text in (("mass", "size within 5 % of the normal one, phase moved"), ("quarter", "phase moved by 0.25 +- 0.05"), ("period", "size moved by more than 5 %")):
        C = {(r["solution"], r["D"], r["reading"]): r for r in read_rows(rows, mut)}
        N = {(r["solution"], r["D"], r["reading"]): r for r in read_rows(rows)}
        line = []
        for key in sorted(C):
            if key[1] in (3.5, 4.0, 4.5) and key[0] in (3, 4) and key in N:
                line.append((key, 100 * (C[key]["size"] / N[key]["size"] - 1), C[key]["turns"] - N[key]["turns"]))
        print(f"control {mut} ({text}): " + "; ".join(f"{k[2]}{k[0]} D{k[1]:g} {ds:+.1f}% {dt:+.3f}" for k, ds, dt in line))
        if not line:
            print("   no rows"); bad = 1; continue
        if mut == "mass":
            fires = all(abs(dt) > 0.05 for _, _, dt in line)
        elif mut == "quarter":
            fires = all(abs(abs(dt) - 0.25) < 0.05 for _, _, dt in line)
        else:
            fires = all(abs(ds) > 5 for _, ds, _ in line)
        print(f"   control fires as forecast: {fires}")
    return int(bad)


def main():
    if ARGS[0] == "list":
        for k, D, p in STATES:
            print(k, D, p)
        return 0
    if ARGS[0] == "one":
        directory, k, D, path = ARGS[1], int(ARGS[2]), float(ARGS[3]), ARGS[4]
        for r in one("/", k, D, resolve(directory, path, KW.get("cache", "/tmp/rest_gain_states")), path):
            print(json.dumps(r))
        return 0
    if ARGS[0] == "table":
        return int(decide(table(ARGS[1])) and False)
    if ARGS[0] == "check":
        return check(ARGS[1], ARGS[2])
    raise SystemExit("unknown command")


if __name__ == "__main__":
    sys.exit(main())
