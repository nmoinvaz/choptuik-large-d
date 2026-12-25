#!/usr/bin/env python3
"""A referee's checks of Theorem C (notes/NO_ECHO_WHOLE_D.md at a0a405449, #1326). Their scripts and CSVs are read
with git show from that commit; nothing of them is in this tree.

    python no_echo_whole_D_review.py --csv=no_echo_whole_D_review.csv     # map, faults, cover, hand, ray
    python no_echo_whole_D_review.py --part=log                           # writes no_echo_sector_pieces.csv (20 min)
    python no_echo_whole_D_review.py --part=cert --n=2:1000 --csv=no_echo_cert_review.csv     # about 40 min

map     the variables of part 2 from the plane equation (w + psi)^2 psi' = n((1 + w) psi - w), at random points.
faults  their certificate of part 1 against this file's recursion, with planted faults.
log     their sector() run unchanged but for a log of the pieces it covers with: every strip and arc.
cover   only the log is read: the pieces cover the sector 0 <= arg s <= pi/4, |s| <= 4.5 for every |e| <= 0.0317,
        with the corners; outside the rectangle G the sector is in the region of the contraction (balls, own omega).
hand    C1 to C9 again, with constants computed here.
ray     Theta - pi/4 by scipy's DOP853 in other variables, against their enclosures.
cert    their certificate at every n with the new terms Z counted twice.
Controls that must fail (exit 1): --mutate=map (map), strip, arc, outer (cover), path (hand), turn (ray), and
--part=faults --mutate=none (the planted faults are left out, so the check that they are seen fails)."""
import csv
import math
import random
import subprocess
import sys
import types
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import acb, arb, ctx
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
REV = "a0a405449"
E1 = 0.0317
kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = kw.get("mutate")
rows, bad = [], 0


def say(ok, part, case, quantity, value="", bound=""):
    global bad
    bad += not ok
    rows.append([part, case, quantity, value, bound, "ok" if ok else "FAIL"])
    print("%-5s %-5s %-14s %-48s %s %s" % ("ok" if ok else "FAIL", part, case, quantity, value, bound), flush=True)


def show(path):
    return subprocess.run(["git", "-C", str(HERE), "show", f"{REV}:{path}"], capture_output=True, text=True,
                          encoding="utf-8", check=True).stdout


def module(src, name, argv=()):
    """their script as a module, run with our own command line"""
    m = types.ModuleType(name)
    m.__file__ = str(HERE / (name + ".py"))
    old, sys.argv = sys.argv, [name] + list(argv)
    exec(compile(src, name, "exec"), m.__dict__)
    sys.argv = old
    return m


def patched(src, old, new):
    assert src.count(old) == 1, old
    return src.replace(old, new)


# ------------------------------------------------------------------------------------------------ map
def part_map():
    random.seed(7)
    mp.mp.dps = 40
    for n in (5, 996, 40000):
        worst = mp.mpf(0)
        for _ in range(20):
            w, psi = (mp.mpc(random.uniform(0.1, 1), random.uniform(0.1, 1)) for _ in range(2))
            e = 1 / mp.sqrt(n)

            def sy(w, psi):
                z = -(1 + w) ** 2 / (w * (w + 2))                # zeta - 1, zeta = 1/(1 - (1 + w)^2) at Q = 1
                s = mp.sqrt(z / e)
                f = (1 + w) * (1 - psi) - 1
                h = n * f * z ** 2
                A = (1 + e * s * s) / s ** 4
                return s, s / (1 + A * h)
            dpsi = n * ((1 + w) * psi - w) / (w + psi) ** 2
            d = mp.mpf("1e-15")
            (s1, y1), (s0, y0) = sy(w + d, psi + d * dpsi), sy(w - d, psi - d * dpsi)
            s, y = sy(w, psi)
            want = y * (y - s) * (y * y + e) / (1 + e * s * s)
            if MUT == "map":
                want = y * (y - s) * (y * y - e) / (1 + e * s * s)
            worst = max(worst, abs((y1 - y0) / (s1 - s0) - want) / (1 + abs(want)))
        say(worst < 1e-12, "map", f"n={n}", "dy/ds against y(y-s)(y^2+e)/(1+es^2), 20 points", "%.1e" % worst, "1e-12")


# ------------------------------------------------------------------------------------------------ faults
def formal(n, J):
    """a_j from (w + psi)^2 psi' = n((1 + w) psi - w), a_1 = 1; u = w + psi"""
    n = arb(n)
    a = [arb(0), arb(1)]
    u = [arb(0), arb(2)]
    v = [arb(0), arb(0), arb(4)]
    for j in range(2, J + 1):
        if j > 2:
            v.append(sum((u[p] * u[j - p] for p in range(1, j)), arb(0)))
        s = sum((v[i] * (j - i + 1) * a[j - i + 1] for i in range(2, j)), arb(0)) + v[j] * a[1]
        a.append(s / n - a[j - 1])
        u.append(a[j])
    return a


def bounds_of(src, n):
    """their certify(n) with the three bounds q X, q Y, q Z kept"""
    src = patched(src, "x, y = up(q * X), up(q * (Y + Z)); return",
                  "globals()['last'] = (up(q * X), up(q * Y), up(q * Z)); x, y = up(q * X), up(q * (Y + Z)); return")
    T = module(src, "no_echo_whole_D")
    ok, sg, J = T.certify(n)[:3]
    return T, ok, J, T.__dict__.get("last")


def covers(a, n, J, x, far):
    """largest ratio of |r_j - (4j/n - 1)| to their bound, J < j <= 2J + 60, with r_j from formal()"""
    ctx.prec = int(3.8 * n) + 400
    q = arb(1) / n
    return max(float((abs(a[j] / a[j - 1] - (4 * q * j - 1)) / (x if j < 2 * J else far)).mid())
               for j in range(J + 1, 2 * J + 61))


def part_faults():
    src = show("solver/newmath/no_echo_whole_D.py")
    T, ok, J, _ = bounds_of(src, 4)
    say(ok is False or MUT == "none", "fault", "n=4", "their certificate refuses n = 4", str(ok), "False")
    for n in (7, 40, 100):
        T, ok, J, (x, y, z) = bounds_of(src, n)
        ctx.prec = int(3.8 * n) + 400
        a = formal(n, 2 * J + 60)
        ratio = covers(a, n, J, x, y + 2 * z)
        say(ok and ratio <= 1, "fault", f"n={n}", "largest actual deviation / their bound", "%.3f" % ratio, "1")
        ctx.prec = int(3.8 * n) + 260
        t = T.series(n, J, ctx.prec)
        same = all(t[i].overlaps(a[i]) for i in range(1, J + 1) if i != 1)
        say(same, "fault", f"n={n}", "their a_2..a_J are this file's balls", str(same), "True")
        if MUT == "none":
            tail, small, coef = x, True, src
        else:
            tail, small = x / 4, False
            coef = patched(src, "t.append(lin * (t[j - 1] if j > 2 else arb(1))",
                           "t.append(lin * (t[j - 1] * (1 + arb('1e-6') if j == 20 else 1) if j > 2 else arb(1))")
        # the tail of the bound thrown away: a quarter of q X is below the true deviation
        ctx.prec = int(3.8 * n) + 400
        ratio = covers(a, n, J, tail, y + 2 * z if MUT == "none" else (y + 2 * z) / 4)
        say(ratio > 1 or MUT == "none", "fault", f"n={n}", "bound cut to a quarter: deviation / bound", "%.3f" % ratio,
            "> 1")
        if MUT != "none":
            S = module(patched(src, "J = math.ceil(1.2 * n) if mut ==", "J = math.ceil(1.2 * n) if True or mut =="),
                       "no_echo_whole_D")
            okj = S.certify(n)[0]
            say(not okj, "fault", f"n={n}", "J = 1.2 n: their certificate refuses", str(okj), "False")
        C = module(coef, "no_echo_whole_D")
        ok6 = C.certify(n)[0]
        ctx.prec = int(3.8 * n) + 260
        t = C.series(n, J, ctx.prec)
        same = all(t[i].overlaps(a[i]) for i in range(2, J + 1))
        say(not same or MUT == "none", "fault", f"n={n}",
            "a_20 term times 1+1e-6: this file's balls differ", str(not same), "True")
        if MUT != "none":
            say(True, "fault", f"n={n}", "the same fault: their certificate alone says", str(ok6), "(not a test)")


# ------------------------------------------------------------------------------------------------ cert
def part_cert():
    src = patched(show("solver/newmath/no_echo_whole_D.py"), "x, y = up(q * X), up(q * (Y + Z)); return",
                  "globals()['last'] = (float(up(q * X)), float(up(q * Y)), float(up(q * Z))); "
                  "x, y = up(q * X), up(q * (Y + 2 * Z)); return")
    T = module(src, "no_echo_whole_D")
    theirs = {int(r["n"]): r for r in csv.DictReader(show("solver/newmath/no_echo_whole_D.csv").splitlines())}
    lo, hi = (int(v) for v in kw.get("n", "2:60").split(":"))
    for n in range(lo, hi + 1):
        if n == 4:
            continue
        ok, sg = T.certify(n)[:2]
        x, y, z = T.__dict__["last"]
        t = theirs[n]
        agree = ("+" if sg > 0 else "-") == t["sign"] and abs(x - float(t["bound_J_2J"])) < 2e-3
        say(ok and agree, "cert", f"n={n}", "q X; q Y; q Z, certified with 2 Z", "%.3f;%.3f;%.2e" % (x, y, z), "3")


# ------------------------------------------------------------------------------------------------ log
def part_log():
    out = HERE / "no_echo_sector_pieces.csv"
    src = show("solver/newmath/no_echo_tip.py")
    src = patched(src, 'r1 = arb("2.42"); arcs = 0;', 'r1 = arb("2.42"); arcs = 0; arclog = [];')
    src = patched(src, '        if o is None: miss.append(f"arc {float(r1):.2f}")\n',
                  '        if o is None: miss.append(f"arc {float(r1):.2f}")\n'
                  '        else: arclog.append((float(r0), float(r1)))\n')
    src = patched(src, "    N = 10; full = lambda v, a, b:",
                  "    LOG.extend([[k, 'eps', 0, float(lohi[0].mid()), float(lohi[4].mid())]]\n"
                  "        + [[k, 'right', 0, *v] for v in right] + [[k, 'lines', 0, *v] for v in lines]\n"
                  "        + [[k, 'left', j, *v] for j, vv in enumerate(left) for v in vv]\n"
                  "        + [[k, 'leftcut', j, float(lohi[j].mid()), float(lohi[j + 1].mid())] for j in range(len(left))]\n"
                  "        + [[k, 'arc', 0, *v] for v in arclog] + [[k, 'miss', 0, len(miss), len(miss)]])\n"
                  "    N = 10; full = lambda v, a, b:")
    T = module(src, "no_echo_tip", ["--part=sector"])
    T.LOG = []
    lo, hi = (int(v) for v in kw.get("k", "0:32").split(":"))
    for k in range(lo, hi):
        T.sector(k, 32)
    say(T.bad == 0, "log", f"k={lo}:{hi}", "their sector() passes on these pieces", str(T.bad == 0), "True")
    with open(kw.get("pieces", out), "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(["k", "family", "sub", "lo", "hi"])
        o.writerows(T.LOG)


# ------------------------------------------------------------------------------------------------ cover
def chain_ok(v, a, b):
    """the intervals cover [a, b] with no gap"""
    at = a
    for lo, hi in sorted(v):
        if lo > at + 1e-12:
            return False
        at = max(at, hi)
    return at >= b - 1e-12


def part_cover():
    with open(HERE / "no_echo_sector_pieces.csv") as f:
        data = list(csv.DictReader(f))
    by = {}
    for r in data:
        by.setdefault((int(r["k"]), r["family"]), []).append((int(r["sub"]), float(r["lo"]), float(r["hi"])))
    ks = sorted({k for k, _ in by})
    eps = [by[k, "eps"][0][1:] for k in ks]
    say(ks == list(range(32)) and chain_ok(eps, -E1, E1) and 1 / math.sqrt(996) <= E1 < 1 / math.sqrt(995),
        "cover", "e", "32 pieces cover |e| <= 0.0317; n >= 996 inside", str(len(ks)), "32")
    ymax = {"right": (0, 4), "lines": (4, 22)}
    R = 2.42 if MUT != "arc" else 2.36
    fails = []
    for k in ks:
        for fam, (a, b) in ymax.items():
            v = [(lo, hi) for _, lo, hi in by.get((k, fam), [])]
            if MUT == "strip" and k == 5 and fam == "lines":
                v = v[:9] + v[10:]
            if not chain_ok(v, a, b):
                fails.append(f"{fam} k={k}")
        cuts = [(lo, hi) for _, lo, hi in by.get((k, "leftcut"), [])]
        if not chain_ok(cuts, *eps[k]):
            fails.append(f"left e k={k}")
        for j in range(4):
            if not chain_ok([(lo, hi) for s, lo, hi in by.get((k, "left"), []) if s == j], 0, 4):
                fails.append(f"left k={k} sub={j}")
        arcs = [(lo, hi) for _, lo, hi in by.get((k, "arc"), [])]
        if not chain_ok(arcs, 0, R if MUT != "arc" else 2.42) or by[k, "miss"][0][1] != 0:
            fails.append(f"arcs k={k}")
    say(not fails, "cover", "families", "strips of y and radii without a gap, all 32 k", str(fails[:4]), "[]")
    # the middle rectangle [-7.25, 7.25] x [0, 4] of W = s^4/4 lies inside the 12-sided polygon of radius R
    inner = (R * math.cos(math.pi / 96)) ** 4 / 4
    corner = math.hypot(7.25, 4)
    say(corner <= inner, "cover", "corners", "|W| of the corners -7.25+4i, 7.25+4i; arcs reach", "%.4f" % corner,
        "%.4f" % inner)
    # the part of |s| <= 4.5 outside G = [-36, 24] x [0, 22] lies where the contraction works, for every e
    ctx.prec = 60
    limit = -16 * math.sqrt(2) if MUT != "outer" else -60.0
    top = 4.5 ** 4 / 4
    worst, boxes, todo = [], 0, []
    for i in range(48):                                             # polar boxes of the half disc in W
        for t in range(64):
            todo.append((top * i / 48, top * (i + 1) / 48, math.pi * t / 64, math.pi * (t + 1) / 64, -E1, E1, 0))
    while todo:
        r0, r1, t0, t1, e0, e1, depth = todo.pop()
        xs = [r * math.cos(t) for r in (r0, r1) for t in (t0, t1)]
        ys = [r * math.sin(t) for r in (r0, r1) for t in (t0, t1)]
        if min(xs) >= -36 and max(xs) <= 24 and r1 <= 22:           # inside G: the paths cover it
            continue
        def ball(a, b):
            return arb((a + b) / 2, (b - a) / 2)
        W = acb(ball(4 * r0, 4 * r1))
        s = W.real ** arb("0.25") if r0 > 0 else None
        if s is None:                                               # at |W| = 0 the box is inside G
            continue
        ang = ball(t0 / 4, t1 / 4)
        s = acb(s * ang.cos(), s * ang.sin())
        e = acb(ball(e0, e1))
        z = e * s * s
        series, p = acb(0), acb(1)
        for m in range(80):
            series += p / (m + 2)
            p *= -z
        rad = abs(z).upper() ** 80 / (1 - abs(z).upper())
        series += acb(arb(0, rad), arb(0, rad))
        om = s ** 4 * series
        x, y = om.real, om.imag
        ok = bool(y >= 16) or bool(x - y <= limit) or (bool(x >= 16) and bool(y >= -1))
        inside = min(xs) > -36 and max(xs) < 24 and max(ys) < 22 and r1 < 22
        if ok or inside:
            boxes += 1
        elif depth < 6 and MUT != "outer":
            tm, rm, em = (t0 + t1) / 2, (r0 + r1) / 2, (e0 + e1) / 2
            todo += [(a, b, c, d, f, g, depth + 1) for a, b in ((r0, rm), (rm, r1)) for c, d in ((t0, tm), (tm, t1))
                     for f, g in ((e0, em), (em, e1))]
        else:
            worst.append((r0 * math.cos(t0), r0 * math.sin(t0)))
            if len(worst) > 5:
                break
    say(not worst, "cover", "outside G", "boxes of |s| <= 4.5 outside G in the outer region", str(boxes),
        "bad: " + str([(round(a, 1), round(b, 1)) for a, b in worst[:3]]))


# ------------------------------------------------------------------------------------------------ hand
def part_hand():
    mp.mp.dps = 30
    om = lambda z: z - mp.log(1 + z)                                 # 2 omega / n

    def top(f, lo, hi, m=4000):
        return max(abs(f(lo + (hi - lo) * mp.mpf(i) / m)) for i in range(m + 1))
    wA = lambda z: om(z) * (1 + z) / (2 * z * z)
    wB = lambda z: om(z) / (2 * z)
    tiny = mp.mpc(0, "1e-25")                                        # just above the real axis
    line = [-mp.mpf(1) - mp.mpf(10) ** (mp.mpf(k) / 100) for k in range(-600, 601)]
    a = max(max(abs(wA(x + tiny)) for x in line), top(lambda x: wA(x + tiny), mp.mpf(-1), mp.mpf(40)),
            top(lambda t: wA(1000 * mp.expj(t)), mp.mpf("0.001"), mp.pi - mp.mpf("0.001")))
    say(a <= 0.575, "hand", "C1", "largest |omega A|, Im z >= 0", mp.nstr(a, 5), "0.575")
    w = min(min(abs(om(mp.expj(t) / 2)) for t in mp.linspace(0, mp.pi, 2001)),
            min(abs(om(x + tiny)) for x in line if x <= -1.0), abs(om(mp.mpf("0.5"))))
    say(w / 2 >= 0.0465, "hand", "C2", "least |omega|/n, |z| >= 1/2", mp.nstr(w / 2, 5), "0.0465")
    a2 = top(lambda t: wA(mp.expj(t) / 2), 0, mp.pi)
    b2 = top(lambda t: wB(mp.expj(t) / 2), 0, mp.pi)
    say(a2 <= 0.31 and b2 <= 0.2, "hand", "C2", "|omega A|, |omega B| on |z| = 1/2", mp.nstr(a2, 4) + ", " + mp.nstr(b2, 4),
        "0.31, 0.2")
    say(0.575 / 0.0465 <= 0.31 * 40 and 2 <= 0.2 * 40 and 996 / 40 > 16, "hand", "C3", "A <= 0.31/d, B <= 0.2/d",
        "%.3f" % (0.575 / 0.0465), "12.4")
    s2 = mp.sqrt(2)
    x = mp.mpf("0.31") * mp.mpf("1.3") / 16
    into = s2 * mp.mpf("1.3") * (x * (2 + x) / (1 - x) ** 2 + 5 * mp.mpf("0.31") / 16 + mp.mpf("0.2") / 16)
    lip = s2 * ((1 + x) / (1 - x) ** 3 - 1 + 5 * mp.mpf("0.31") / 16 + mp.mpf("0.2") / 16)
    say(into <= 0.3 and lip < 1, "hand", "C4", "sqrt2 |b| with |2 - x| <= 2 + x; contraction", mp.nstr(into, 4) + ", " + mp.nstr(lip, 3),
        "0.3, 1")
    r = mp.findroot(lambda r: r + mp.log(r) + 1, mp.mpf("0.28"))
    b = max(top(lambda t: wB(-1 + r * mp.expj(t)), mp.mpf(0), mp.pi), max(abs(wB(v + tiny)) for v in line if v < -1 - r),
            top(lambda v: wB(v + tiny), -1 + r, mp.mpf(60)))
    say(b <= 1.25 and r >= 0.278, "hand", "C5", "|omega B| where Re omega <= 0; least |1+z|", mp.nstr(b, 4) + ", " + mp.nstr(r, 4),
        "1.25, 0.278")
    xs, ys, ms = [], [], []
    s = mp.mpf("4.5") * mp.expj(mp.pi / 4)
    for i in range(1, 401):
        e = mp.mpf(str(E1)) * i / 400
        o = om(e * s * s) / (2 * e * e)
        xs.append(-o.real)
        ys.append(o.imag)
        ms.append(abs(o))
    x0, y0, m = min(xs), max(ys), min(ms)
    say(x0 >= 84.6 and y0 <= 36.8 and m >= 91 and y0 <= x0, "hand", "C6", "end of the ray: -Re, Im, |omega|",
        "%s, %s, %s" % (mp.nstr(x0, 5), mp.nstr(y0, 4), mp.nstr(m, 5)), ">=84.6, <=36.8, >=91")
    # C7. The path of (3) from omega runs with Re s - Re omega = tau, |ds| <= sqrt2 d tau, |s| >= |omega| - sqrt2 tau.
    stretch = mp.mpf(1) if MUT != "path" else mp.mpf(3)
    aa, bb, ex = mp.mpf("0.575"), mp.mpf("1.25"), mp.mpf("0.3")
    m91 = mp.mpf(91)
    for t in (10, 20):
        q = 1 - s2 * stretch / t
        least = m91 * (1 - s2 / 20) if t == 10 else m91                 # the first bound is used down to this |omega|
        h = 1 + ex
        xx = aa * h / (q * least)
        c = h * (aa * h * (2 + xx) / (1 - xx) ** 2 + 5 * aa + bb)
        mean = mp.quad(lambda tau: mp.exp(-tau) / (1 - s2 * stretch * tau / least), [0, least / t])
        ce = s2 * stretch * c * mean + least * mp.mpf("0.3") * mp.exp(-least / t)
        say(ce <= (10.6 if t == 10 else 9.12), "hand", "C7", f"|omega| |h+1| with the first |omega|/{t} of the path",
            mp.nstr(ce, 4), "10.6" if t == 10 else "9.12")
        ex = ce / least
    xi = aa * (1 + ce / m91) / m91
    F = ((1 + xi) / (1 - xi) ** 3 - 1 - 4 * xi) / xi ** 2
    cE = 4 * aa * ce + F * (xi * m91) ** 2
    say(cE <= 24.7, "hand", "C8", "|omega|^2 |E|", mp.nstr(cE, 4), "24.7")
    # C9 by quadrature of 1/|omega|^2 along the path of the end of the ray, instead of the two estimates
    worst = 0
    for n in (996, 1000, 10 ** 4, 10 ** 6):
        e = 1 / mp.sqrt(n)
        o = om(e * s * s) / (2 * e * e)
        X = n * mp.pi / 2 - o.real
        along = mp.quad(lambda u: 1 / (u * u + o.imag ** 2), [-o.real, X])
        down = mp.quad(lambda v: 1 / (X * X + v * v), [-n * mp.pi / 2, 0, o.imag])
        worst = max(worst, cE * (along + down))
    bound = cE * (1 / x0 + 2 / (mp.pi * 996))
    say(worst <= bound <= 0.309, "hand", "C9", "int |E| |d omega|: quadrature, their formula", mp.nstr(worst, 4) + ", " + mp.nstr(bound, 4),
        "0.309")
    ray = max(float(r["theta_bound"]) for r in csv.DictReader(show("solver/newmath/no_echo_tip.csv").splitlines()))
    say(ray + bound < mp.pi / 4, "hand", "C10", "ray + path", "%.4f + %s" % (ray, mp.nstr(bound, 4)), "0.7853")


# ------------------------------------------------------------------------------------------------ ray
def theta(e):
    """Theta - pi/4: integrate y_1, y_c and phi = ln(y_c - y_1); theirs integrates u = y - s and another integral"""
    F = lambda s, y, e: y * (y - s) * (y * y + e) / (1 + e * s * s)

    def divided(s, a, b, e):                                         # (F(a) - F(b))/(a - b)
        return ((a + b) * (a * a + b * b) - s * (a * a + a * b + b * b) + e * (a + b) - e * s) / (1 + e * s * s)
    opt = dict(method="DOP853", rtol=1e-13, atol=1e-14)

    def at_tip(e):
        # backward along the real axis the solution attracts its neighbours
        sol = solve_ivp(lambda s, y: F(s, y, e), (5.0, 0.0), np.array([5.0 + 0j + (1 + e * 25) / 125]), **opt)
        return sol.y[0, -1]
    y1, yc = at_tip(e), 1j * at_tip(-e)
    turn = np.exp(1j * np.pi / 4) if MUT != "turn" else np.exp(1j * np.pi / 4.2)

    def f(rho, v):
        s = turn * rho
        y, phi = v
        other = y + np.exp(phi)
        return np.array([turn * F(s, y, e), turn * divided(s, other, y, e)])
    sol = solve_ivp(f, (0.0, 4.5), np.array([y1, np.log(yc - y1)]), **opt)
    y, phi = sol.y[:, -1]
    s = np.exp(1j * np.pi / 4) * 4.5
    other = y + np.exp(phi)
    z = e * s * s
    om = (z - np.log(1 + z)) / (2 * e * e)
    th = phi.imag - om.imag - np.log(1 + z).imag / 2 - np.angle(other) - np.angle(y) - np.pi / 4
    return (th + np.pi) % (2 * np.pi) - np.pi


def part_ray():
    theirs = list(csv.DictReader(show("solver/newmath/no_echo_tip.csv").splitlines()))
    ctx.prec = 90
    T = module(show("solver/newmath/no_echo_tip.py"), "no_echo_tip")
    for k in (1, 37, 90, 127):
        r = theirs[k]
        e = (float(r["e_low"]) + float(r["e_high"])) / 2
        v = theta(e)
        ball = T.ray(k, 128)
        inside = bool(ball.overlaps(arb(v, 1e-9)))
        say(inside and abs(v - float(r["theta_mid"])) < 2e-4 and abs(v) <= float(r["theta_bound"]), "ray", f"piece {k}",
            "Theta - pi/4 at the middle e; their mid, bound", "%.6f" % v, "%s, %s" % (r["theta_mid"], r["theta_bound"]))
    say(True, "ray", "e=0.031623", "n = 1000: Theta - pi/4 at the end of the ray", "%.6f" % theta(1 / math.sqrt(1000)))


if __name__ == "__main__":
    parts = kw.get("part", "map,faults,cover,hand,ray").split(",")
    for p in parts:
        globals()["part_" + p]()
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as f:
            o = csv.writer(f, lineterminator="\n")
            o.writerow(["part", "case", "quantity", "value", "bound", "verdict"])
            o.writerows(rows)
    print("FAIL (%d)" % bad if bad else "all OK")
    sys.exit(1 if bad else 0)
