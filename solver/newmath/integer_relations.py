#!/usr/bin/env python3
"""Integer-relation search for closed forms of the limits Delta_1..Delta_5 and of the echo-free beta (#1098).

Three kinds of relation, each over a fixed list of bases (BASES below, fixed before any search):
  linear          sum m_i F_i = 0 over {t, 1, constants}
  multiplicative  m_0 log t + sum m_i log c_i = 0 over {t, constants}: t = product of c_i^(-m_i/m_0)
  algebraic       sum m_j t^j = 0, a polynomial in t (powers listed in the basis)
Two independent programs search each basis: mpmath.pslq and an LLL reduction (python-flint fmpz_mat.lll). A relation
counts only if both return the same one, its height is at most Hmax/100 (Hmax: the largest H for which fewer than 0.001
relations are expected by chance, (2H)^k 10^-d < 0.001 for k integers and d digits), it holds within the stored digits
(|sum m_i F_i| <= u sum |m_i F_i'(t)|, u the unit of the last kept digit), and the same two programs return it again
with the last 4 digits dropped.

Commands (from solver/newmath, python3 with mpmath and python-flint 0.9.0; all under nice, at most 4 procs):

    python3 integer_relations.py bases
    python3 integer_relations.py targets
    python3 integer_relations.py calibrate --random=300             the chance formula against random numbers
    python3 integer_relations.py summary integer_relations.csv        the tables of notes/INTEGER_RELATIONS.md
    python3 integer_relations.py nearmiss integer_relations.csv       each algebraic near miss for a Delta_k against the last two sizes of solution k
    python3 integer_relations.py check [--procs 4]                  planted truths only; exit 1 on a failure
    python3 integer_relations.py check --mutate=lastdigit           exit 1: the planted numbers' last digit changed by 5
    python3 integer_relations.py check --mutate=cap                 exit 1: the search height cut to 1/20 of the planted
    python3 integer_relations.py run integer_relations.csv [--procs 4] [--random 200]
    python3 integer_relations.py run integer_relations.csv --restrict=NAME   only targets whose name contains NAME

`run` writes integer_relations.csv: a row per basis and target. It does the planted-truth checks and the random control
for every (basis, digits) it meets, with the controls first; it exits 1 if a planted truth is missed or the two programs
disagree on a control. No longfloat is needed (mpmath and Python integers only).
"""
import csv
import math
import os
import random
import sys
import time
from math import gcd
from multiprocessing import Pool

import flint
import mpmath
from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
LIMITS = os.path.join(HERE, "paper_review_phys_limits.csv")
BETA = os.path.join(HERE, "no_echo_beta.csv")
WORK_DPS = 110
CHANCE = 0.001
MARGIN = 100
PLANT_HEIGHTS = (10, 100, 1000)

# Constants. "pi2", "pi3", "ln2sq", "piln2" are products of the listed ones; 2, 3, 5, 7 are the primes.
CONSTS = ["pi", "e", "ln2", "sqrt2", "g14", "g13", "zeta3", "catalan", "j01", "j11", "pi2", "pi3", "ln2sq", "piln2"]

LIN = {
    "L01": ["pi"],
    "L02": ["pi", "pi2"],
    "L03": ["sqrt2"],
    "L04": ["ln2"],
    "L05": ["pi", "ln2"],
    "L06": ["pi", "sqrt2"],
    "L07": ["zeta3"],
    "L08": ["catalan"],
    "L09": ["e"],
    "L10": ["j01", "j11"],
    "L11": ["g14", "g13"],
    "L12": ["pi", "zeta3", "catalan"],
    "L13": ["pi", "ln2", "sqrt2", "zeta3"],
    "L14": ["pi", "pi2", "pi3"],
    "L15": ["pi", "ln2", "pi2", "piln2", "ln2sq"],
}
MUL = {
    "M01": ["2", "pi"],
    "M02": ["2", "3", "pi"],
    "M03": ["2", "3", "5", "7", "pi"],
    "M04": ["2", "3", "pi", "e"],
    "M05": ["2", "3", "pi", "ln2"],
    "M06": ["2", "3", "pi", "g14"],
    "M07": ["2", "3", "pi", "g13"],
    "M08": ["2", "3", "pi", "zeta3"],
    "M09": ["2", "3", "pi", "catalan"],
    "M10": ["2", "3", "pi", "j01"],
    "M11": ["2", "3", "pi", "j11"],
    "M12": ["2", "3", "pi", "j01", "j11"],
    "M13": ["2", "3", "pi", "g14", "g13"],
    "M14": ["2", "3", "5", "pi", "zeta3", "catalan"],
    "M15": ["2", "3", "pi", "e", "ln2", "zeta3"],
}
ALG = {
    "A2": [0, 1, 2],
    "A3": [0, 1, 2, 3],
    "A4": [0, 1, 2, 3, 4],
    "A5": [0, 1, 2, 3, 4, 5],
    "A6": [0, 1, 2, 3, 4, 5, 6],
    "A7": [0, 1, 2, 3, 4, 5, 6, 7],
    "A8": [0, 1, 2, 3, 4, 5, 6, 7, 8],
    "A6even": [0, 2, 4, 6],
    "A8even": [0, 2, 4, 6, 8],
}


def all_bases():
    out = []
    for name, c in LIN.items():
        out.append(("linear", name, c))
    for name, c in MUL.items():
        out.append(("multiplicative", name, c))
    for name, c in ALG.items():
        out.append(("algebraic", name, c))
    return out


_cc = {}


def const(name):
    if name not in _cc:
        mp.dps = WORK_DPS
        if name in ("2", "3", "5", "7"):
            v = mpf(int(name))
        elif name == "pi":
            v = mp.pi
        elif name == "e":
            v = mp.e
        elif name == "ln2":
            v = mp.log(2)
        elif name == "sqrt2":
            v = mp.sqrt(2)
        elif name == "g14":
            v = mp.gamma(mpf(1) / 4)
        elif name == "g13":
            v = mp.gamma(mpf(1) / 3)
        elif name == "zeta3":
            v = mp.zeta(3)
        elif name == "catalan":
            v = mp.catalan
        elif name == "j01":
            v = mp.besseljzero(0, 1)
        elif name == "j11":
            v = mp.besseljzero(1, 1)
        elif name == "pi2":
            v = mp.pi ** 2
        elif name == "pi3":
            v = mp.pi ** 3
        elif name == "ln2sq":
            v = mp.log(2) ** 2
        elif name == "piln2":
            v = mp.pi * mp.log(2)
        else:
            raise KeyError(name)
        _cc[name] = v
    return _cc[name]


def kcount(kind, spec):
    return len(spec) + (2 if kind == "linear" else 1 if kind == "multiplicative" else 0)


def vec(kind, spec, t):
    """F_i(t) and F_i'(t) at WORK_DPS."""
    mp.dps = WORK_DPS
    if kind == "linear":
        F = [t, mpf(1)] + [const(c) for c in spec]
        dF = [mpf(1)] + [mpf(0)] * (len(F) - 1)
    elif kind == "multiplicative":
        F = [mp.log(t)] + [mp.log(const(c)) for c in spec]
        dF = [1 / t] + [mpf(0)] * (len(F) - 1)
    else:
        F = [t ** j for j in spec]
        dF = [j * t ** (j - 1) if j else mpf(0) for j in spec]
    return F, dF


def hmax(d, k):
    return int(math.floor(0.5 * 10 ** ((d - math.log10(1 / CHANCE)) / k)))


def chance(h, d, k):
    return (2 * h) ** k * 10.0 ** (-d)


def to_val(N, ex):
    mp.dps = WORK_DPS
    return mpf(N) * mpf(10) ** ex


def cut(x, d):
    """x rounded to d significant digits as (N, ex): x = N 10^ex."""
    mp.dps = WORK_DPS
    E = int(mp.floor(mp.log10(abs(x))))
    ex = E - d + 1
    N = int(mp.nint(x / mpf(10) ** ex))
    return N, ex


def drop(N, ex, n):
    q = 10 ** n
    r = (abs(N) + q // 2) // q
    return (r if N >= 0 else -r), ex + n


def norm_rel(m):
    g = reduce_gcd(m)
    if g == 0:
        return None
    m = [x // g for x in m]
    for x in m:
        if x:
            if x < 0:
                m = [-y for y in m]
            break
    return tuple(m)


def reduce_gcd(m):
    g = 0
    for x in m:
        g = gcd(g, abs(x))
    return g


def valid(kind, spec, N, ex, m, H):
    if max(abs(x) for x in m) > H:
        return False
    t = to_val(N, ex)
    F, dF = vec(kind, spec, t)
    mp.dps = WORK_DPS
    res = abs(sum(mi * f for mi, f in zip(m, F)))
    bound = mpf(10) ** ex * sum(abs(mi) * abs(df) for mi, df in zip(m, dF))
    if kind != "algebraic" and m[0] == 0:
        return False
    return res <= bound


def run_pslq(kind, spec, N, ex, d, H):
    t = to_val(N, ex)
    F, dF = vec(kind, spec, t)
    mp.dps = WORK_DPS
    nrm = mp.sqrt(sum(f * f for f in F))
    tol = 2 * H * mpf(10) ** ex * sum(abs(x) for x in dF) / nrm
    floor = mpf(10) ** (-(d + 8))
    tol = max(tol, floor)
    mp.dps = d + 20
    out = None
    for _ in range(12):
        try:
            r = mpmath.pslq(F, tol=tol, maxcoeff=H + 1, maxsteps=200000)
        except ValueError:
            r = None
        if r is None:
            break
        m = norm_rel(r)
        mp.dps = WORK_DPS
        if m is not None and valid(kind, spec, N, ex, m, H):
            out = m
            break
        mp.dps = d + 20
        if tol <= floor:
            break
        tol = max(tol / 4, floor)
    mp.dps = WORK_DPS
    return out


def run_lll(kind, spec, N, ex, d, H):
    t = to_val(N, ex)
    F, dF = vec(kind, spec, t)
    mp.dps = WORK_DPS
    S = 1 / (mpf(10) ** ex * sum(abs(x) for x in dF))
    k = len(F)
    rows = []
    for i, f in enumerate(F):
        row = [0] * (k + 1)
        row[i] = 1
        row[k] = int(mp.nint(f * S))
        rows.append(row)
    R = flint.fmpz_mat(rows).lll()
    best = None
    for i in range(R.nrows()):
        m = [int(R[i, j]) for j in range(k)]
        if not any(m):
            continue
        m = norm_rel(m)
        if m is None or not valid(kind, spec, N, ex, list(m), H):
            continue
        key = (max(abs(x) for x in m), m)
        if best is None or key < best[0]:
            best = (key, m)
    return best[1] if best else None


def both(kind, spec, N, ex, d, H):
    return run_pslq(kind, spec, N, ex, d, H), run_lll(kind, spec, N, ex, d, H)


def height(m):
    return max(abs(x) for x in m)


def classify(kind, spec, N, ex, d):
    """status, relation, height, chance, stable for one number and basis."""
    k = kcount(kind, spec)
    Hm = hmax(d, k)
    Ha = Hm // MARGIN
    if Hm < 1:
        return dict(status="no_power", pslq=None, lll=None, h=0, k=k, Hmax=Hm, Hacc=Ha, chance=0.0, stable="")
    p, l = both(kind, spec, N, ex, d, Hm)
    out = dict(pslq=p, lll=l, k=k, Hmax=Hm, Hacc=Ha, h=0, chance=0.0, stable="")
    if p is None and l is None:
        out["status"] = "none"
        return out
    if p != l:
        out["status"] = "disagree"
        out["h"] = height(p or l)
        return out
    h = height(p)
    out["h"] = h
    out["chance"] = chance(h, d, k)
    if h > Ha:
        out["status"] = "near_miss"
        return out
    N4, ex4 = drop(N, ex, 4)
    p4, l4 = both(kind, spec, N4, ex4, d - 4, Hm)
    out["stable"] = "yes" if (p4 == p and l4 == p) else "no"
    out["status"] = "accepted" if out["stable"] == "yes" else "unstable"
    return out


def plant(kind, spec, h, d, rng):
    """A random relation of height h and a number cut to d digits that satisfies it."""
    mp.dps = WORK_DPS
    k = kcount(kind, spec)
    for _ in range(20000):
        m = [rng.randint(-h, h) for _ in range(k)]
        m[rng.randrange(k)] = rng.choice((-h, h))
        if reduce_gcd(m) != 1:
            continue
        if kind == "algebraic":
            if m[0] == 0 or m[-1] == 0:
                continue
            coef = [0] * (max(spec) + 1)
            for mi, j in zip(m, spec):
                coef[j] = mi
            p = flint.fmpz_poly(coef)
            fac = p.factor()[1]
            if len(fac) != 1 or fac[0][1] != 1:
                continue
            rts = mpmath.polyroots(list(reversed(coef)), maxsteps=500, extraprec=400)
            rr = [r.real for r in rts if abs(r.imag) < mpf(10) ** -60 and 0.3 < r.real < 20]
            if not rr:
                continue
            t = rr[0]
        else:
            if m[0] == 0:
                continue
            F, _ = vec(kind, spec, mpf(1))
            s = sum(mi * f for mi, f in zip(m[1:], F[1:]))
            if kind == "linear":
                t = -s / m[0]
            else:
                t = mp.exp(-s / m[0])
            if not 0.3 < t < 20:
                continue
        N, ex = cut(t, d)
        return norm_rel(m), N, ex
    raise RuntimeError("no planted relation")


def planted_check(kind, name, spec, d, seed, mutate):
    """For each planted height: both programs must return the planted relation."""
    k = kcount(kind, spec)
    Hm = hmax(d, k)
    heights = list(PLANT_HEIGHTS)
    top = Hm // 4
    if top > heights[-1]:
        heights.append(top)
    rng = random.Random(f"{name}-{d}-{seed}")
    results = {}
    for h in heights:
        if h > Hm:
            results[h] = "n/a"
            continue
        m, N, ex = plant(kind, spec, h, d, rng)
        if mutate == "lastdigit":
            N = N + (5 if N % 10 < 5 else -5)
        H = max(1, h // 20) if mutate == "cap" else Hm
        p, l = both(kind, spec, N, ex, d, H)
        ok = p == m and l == m
        results[h] = "ok" if ok else "FAIL"
    return results


def random_control(kind, name, spec, d, n, seed):
    rng = random.Random(f"rand-{d}-{seed}")
    acc = near = dis = 0
    for _ in range(n):
        mp.dps = WORK_DPS
        x = mpf(rng.randrange(10 ** 18, 7 * 10 ** 18)) / mpf(10) ** 18 + mpf(rng.randrange(10 ** 30)) / mpf(10) ** 48
        N, ex = cut(x, d)
        c = classify(kind, spec, N, ex, d)
        if c["status"] == "accepted":
            acc += 1
        elif c["status"] == "near_miss":
            near += 1
        elif c["status"] in ("disagree", "unstable"):
            dis += 1
    return acc, near, dis


def work_control(arg):
    kind, name, spec, d, nrand, mutate = arg
    t0 = time.time()
    pl = planted_check(kind, name, spec, d, 0, mutate)
    rc = random_control(kind, name, spec, d, nrand, 0) if nrand else (0, 0, 0)
    return (name, d, pl, rc, time.time() - t0)


def work_real(arg):
    kind, name, spec, tname, N, ex, d = arg
    c = classify(kind, spec, N, ex, d)
    return (name, tname, c)


def read_limits():
    rows = list(csv.DictReader(open(LIMITS)))
    out = {}
    for r in rows:
        s = int(r["solution"])
        if s <= 5:
            out[s] = r
    last = {}
    for s, r in out.items():
        last[s] = r
    return last


def targets():
    """List of (name, N, ex, d, note)."""
    mp.dps = WORK_DPS
    last = read_limits()
    D, err = {}, {}
    for s, r in last.items():
        D[s] = mpf(r["Delta"])
        err[s] = max(abs(mpf(r["change"] or 0)), abs(mpf(r["minus_ladder"])))
    out = []

    def digits(f, e):
        E = int(mp.floor(mp.log10(abs(f))))
        return int(mp.floor(E + 1 - mp.log10(2 * e)))

    def add(name, fn, args):
        v = fn(*[D[a] for a in args])
        e = sum(abs(fn(*[D[b] + (err[b] if i == j else 0) for j, b in enumerate(args)]) - v) for i in range(len(args)))
        d = digits(v, e)
        N, ex = cut(v, d)
        out.append((name, N, ex, d, e))

    for s in range(1, 6):
        add(f"Delta_{s}", lambda x: x, [s])
    for s in range(1, 6):
        add(f"omega_{s}", lambda x: 2 * mp.pi / x, [s])
    for s in range(1, 6):
        add(f"omega_{s}^2", lambda x: (2 * mp.pi / x) ** 2, [s])
    add("Delta_1/Delta_2", lambda x, y: x / y, [1, 2])
    add("Delta_2/Delta_3", lambda x, y: x / y, [2, 3])
    add("Delta_1/Delta_3", lambda x, y: x / y, [1, 3])
    for r in csv.DictReader(open(BETA)):
        if int(r["power"]) in (1, 3, 5):
            s = r["beta"].lstrip("-")
            ndec = len(s.split(".")[1])
            N = int(s.replace(".", ""))
            ex = -ndec
            out.append((f"beta_{r['power']}", N, ex, len(str(N)), 0.5 * 10.0 ** ex))
    return out


def fmt_rel(m):
    return " ".join(str(x) for x in m) if m else ""


def cmd_calibrate(a):
    """Fraction of random d-digit numbers with a relation of height <= H, against (2H)^k 10^-d (ctrl 0.3)."""
    print("basis,digits,k,H,formula,numbers_with_relation,numbers")
    for name, d in (("L01", 14), ("L05", 14), ("M02", 14), ("A3", 14), ("L01", 26), ("L12", 26), ("A3", 26), ("M02", 26)):
        kind, name, spec = next(b for b in all_bases() if b[1] == name)
        k = kcount(kind, spec)
        H = max(1, int(0.5 * (0.3 * 10 ** d) ** (1 / k)))
        rng = random.Random(1)
        hit = 0
        for _ in range(a["random"]):
            mp.dps = WORK_DPS
            x = mpf(rng.randrange(10 ** 18, 7 * 10 ** 18)) / mpf(10) ** 18 + mpf(rng.randrange(10 ** 30)) / mpf(10) ** 48
            N, ex = cut(x, d)
            p, l = both(kind, spec, N, ex, d, H)
            hit += bool(p or l)
        print(f"{name},{d},{k},{H},{chance(H, d, k):.3f},{hit},{a['random']}", flush=True)


def cmd_summary(path):
    rows = list(csv.DictReader(open(path)))
    from collections import Counter
    print("rows", len(rows), dict(Counter(r["status"] for r in rows)))
    print("rows with Hacc = 0 (nothing can be accepted):", sum(r["Hacc"] == "0" for r in rows))
    print("sum of the formula's chance at Hmax over rows:",
          f"{sum((2 * int(r['Hmax'])) ** int(r['k']) * 10.0 ** -int(r['digits']) for r in rows if int(r['Hmax']) >= 1):.2f}")
    ds = sorted({int(r["digits"]) for r in rows})
    print("\n| k | " + " | ".join(f"d={d}" for d in ds) + " |")
    print("|---|" + "---|" * len(ds))
    for k in sorted({int(r["k"]) for r in rows}):
        cells = []
        for d in ds:
            hm = hmax(d, k)
            cells.append(f"{hm} / {hm // MARGIN}")
        print(f"| {k} | " + " | ".join(cells) + " |")
    pairs = {}
    for r in rows:
        pairs[(r["basis"], r["digits"])] = r
    print("\nbasis-digit pairs", len(pairs),
          "random numbers", sum(int(r["random_n"]) for r in pairs.values()),
          "accepted", sum(int(r["random_accepted"]) for r in pairs.values()),
          "near misses", sum(int(r["random_near_miss"]) for r in pairs.values()),
          "disagreements", sum(int(r["random_disagree"]) for r in pairs.values()),
          "planted failures", sum(int(r["planted_fail"]) for r in pairs.values()))
    for kind in ("linear", "multiplicative", "algebraic"):
        sub = [r for r in pairs.values() if r["kind"] == kind]
        print(kind, "pairs", len(sub), "near misses", sum(int(r["random_near_miss"]) for r in sub),
              "disagreements", sum(int(r["random_disagree"]) for r in sub),
              "planted heights recovered up to (min over pairs with Hmax >= 1000)",
              min([int(r["planted_ok"]) for r in sub if int(r["Hmax"]) >= 1000] or [0]))
    for r in rows:
        if r["status"] not in ("none",):
            print("NOT NONE:", r["basis"], r["target"], r["status"], r["pslq"], "| lll", r["lll"], "h", r["height"],
                  "chance", r["chance"], "Hmax", r["Hmax"], "Hacc", r["Hacc"])


def cmd_bases():
    print("kind,basis,k,vector")
    for kind, name, spec in all_bases():
        k = kcount(kind, spec)
        if kind == "linear":
            v = "t, 1, " + ", ".join(spec)
        elif kind == "multiplicative":
            v = "log t, " + ", ".join("log " + c for c in spec)
        else:
            v = ", ".join("1" if j == 0 else "t" if j == 1 else f"t^{j}" for j in spec)
        print(f"{kind},{name},{k},{v}")


def cmd_targets():
    print("target,digits,value,error")
    for name, N, ex, d, e in targets():
        mp.dps = 60
        print(f"{name},{d},{mp.nstr(to_val(N, ex), d)},{float(e):.2e}")


def near_misses(path, mutate=""):
    """The distance from Delta_k to the root of each near miss's polynomial, beside the change of Delta_k between its last two sizes M. Exit 1 if one is not refuted by it.
    --mutate=root puts the root itself in the place of Delta_k and must exit 1"""
    limits = list(csv.DictReader(open(LIMITS, newline="")))
    open_ones = 0
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["status"] == "near_miss" and r["kind"] == "algebraic" and r["target"].startswith("Delta_") and "/" not in r["target"]]
    with mp.workdps(50):
        for r in rows:
            sizes = {int(q["M"]): mpf(q["Delta"]) for q in limits if q["solution"] == r["target"][6:]}
            t, before = (sizes[M] for M in sorted(sizes)[:-3:-1])
            m, powers = [int(v) for v in r["pslq"].split()], ALG[r["basis"]]
            if mutate == "root":
                t = mpmath.findroot(lambda x: sum(a * x**j for a, j in zip(m, powers)), t)
                before = t + mpf(10) ** -30
            slope = sum(a * j * t ** (j - 1) for a, j in zip(m, powers) if j)
            miss, moved = abs(sum(a * t**j for a, j in zip(m, powers)) / slope), abs(t - before)
            open_ones += not miss > 100 * moved
            print(f"{r['basis']} {r['target']} ({r['pslq']}): root {mpmath.nstr(miss, 3)} away, last change of {r['target']} {mpmath.nstr(moved, 3)}: {'refuted' if miss > 100 * moved else 'open'}")
    return 1 if open_ones else 0


def parse_args(argv):
    a = {"procs": 4, "random": 200, "mutate": "", "restrict": "", "pos": []}
    for x in argv:
        if x.startswith("--procs="):
            a["procs"] = int(x.split("=")[1])
        elif x.startswith("--random="):
            a["random"] = int(x.split("=")[1])
        elif x.startswith("--mutate="):
            a["mutate"] = x.split("=")[1]
        elif x.startswith("--restrict="):
            a["restrict"] = x.split("=")[1]
        elif x.startswith("--"):
            raise SystemExit("unknown option " + x)
        else:
            a["pos"].append(x)
    return a


def controls(tgts, a, nrand):
    bs = all_bases()
    ds = sorted({t[3] for t in tgts})
    items = [(kind, name, spec, d, nrand, a["mutate"]) for (kind, name, spec) in bs for d in ds]
    res = {}
    with Pool(a["procs"]) as pool:
        for name, d, pl, rc, sec in pool.imap_unordered(work_control, items):
            res[(name, d)] = (pl, rc)
            print(f"control {name} d={d} planted={pl} random(acc,near,dis)={rc} {sec:.0f}s", flush=True)
    return res


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cmd = argv[0]
    a = parse_args(argv[1:])
    if cmd == "bases":
        cmd_bases()
        return 0
    if cmd == "calibrate":
        cmd_calibrate(a)
        return 0
    if cmd == "nearmiss":
        return near_misses(a["pos"][0], a["mutate"])
    if cmd == "summary":
        cmd_summary(a["pos"][0])
        return 0
    if cmd == "targets":
        cmd_targets()
        return 0
    tg = targets()
    if a["restrict"]:
        tg = [t for t in tg if a["restrict"] in t[0]]
    if cmd == "check":
        res = controls(tg, a, 0)
        bad = [(k, v) for k, v in res.items() if "FAIL" in v[0].values()]
        print(f"planted failures: {len(bad)} of {len(res)} (basis, digits)")
        return 1 if bad else 0
    if cmd == "run":
        out = a["pos"][0]
        res = controls(tg, a, a["random"])
        bad = [(k, v) for k, v in res.items() if "FAIL" in v[0].values()]
        nrand_dis = sum(v[1][2] for v in res.values())
        bs = all_bases()
        items = [(kind, name, spec, t[0], t[1], t[2], t[3]) for (kind, name, spec) in bs for t in tg]
        rows = []
        with Pool(a["procs"]) as pool:
            for name, tname, c in pool.imap(work_real, items, chunksize=4):
                kind = next(b[0] for b in bs if b[1] == name)
                d = next(t[3] for t in tg if t[0] == tname)
                pl, rc = res[(name, d)]
                ok = [h for h, v in pl.items() if v == "ok"]
                rows.append(dict(kind=kind, basis=name, target=tname, digits=d, k=c["k"], Hmax=c["Hmax"],
                                 Hacc=c["Hacc"], status=c["status"], pslq=fmt_rel(c["pslq"]), lll=fmt_rel(c["lll"]),
                                 height=c["h"], chance=f"{c['chance']:.2e}", stable=c["stable"],
                                 planted_ok=max(ok) if ok else 0, planted_fail=sum(v == "FAIL" for v in pl.values()),
                                 random_n=a["random"], random_accepted=rc[0], random_near_miss=rc[1],
                                 random_disagree=rc[2]))
        order = {n: i for i, (_, n, _) in enumerate(bs)}
        tord = {t[0]: i for i, t in enumerate(tg)}
        rows.sort(key=lambda r: (order[r["basis"]], tord[r["target"]]))
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        from collections import Counter
        cnt = Counter(r["status"] for r in rows)
        print("rows", len(rows), dict(cnt))
        print(f"planted failures: {len(bad)} of {len(res)}; random disagreements {nrand_dis}")
        if cnt.get("accepted"):
            print("ACCEPTED RELATION: stop and test it (see notes/INTEGER_RELATIONS.md)")
            return 3
        return 1 if bad or cnt.get("disagree") or cnt.get("unstable") else 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
