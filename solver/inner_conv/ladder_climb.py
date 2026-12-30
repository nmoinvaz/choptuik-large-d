#!/usr/bin/env python3
"""ladder_climb.py: climb the list of echoing solutions at D = infinity, each one started from those below it (#1326).

A state is a series in v = u/(u + a), a = 4 r s0 with s0 of the separable solution, solved by the series solver
ladder/ (ladder_n.py says how to build it).  Nothing of the two conditions of ladder_law.py or ladder_law_tail.py
enters a start or a solve; leap numbers its result by one of them.  Commands that solve need --exe=FILE, the built
ladder, and take --threads=T and --tol=1e-20.  OUT is a folder of states.

    seed RAW OUT M J [n ...]      states OUT/nN.txt from s1..s4.json and s5..s7.npz of RAW (floating point, then solved)
    walk OUT n0 n1 M [--m=17] [--points=8] [--r=0.8] [--stay]
        n0..n1 in turn, each reached from the one below by held solves at --m harmonics, on the straight line in the
        plane of A and omega to the point that quadratics in sqrt(n + 1) give for A^2 and omega^2 (no condition of a
        law enters), then set free.  A root that is already in OUT, or far from the point, is refused.  --stay starts
        from the solution below itself and must be refused.
    jump OUT m n M [--points=] [--k=100]
        from solution m straight to n: held solves to the point that quadratics through 2 to 14 give, one free solve,
        the same guards
    leap OUT n M [--J=] [--off=] [--near=m1,m2,...]
        from the four nearest solved states below straight to n, one free solve: each number of the
        start is a cubic in 1/omega^2 through them; the point and the guards as in jump, with cubics through all states,
        and its number must come out of the turns of the phase between the two zigzags (gI of ladder_law.py);
        --near takes these states instead, on either side of n, and the polynomial through them for the point too;
        --off=1 starts one solution too high and must be refused
    numbers [--off=1]             the number of every solution from the five at spacing 5 below it, as in leap, from
        data/ladder_law_states.csv: data/ladder_law_numbers.csv; exit 1 when one is off by more than 0.1.  --off=1
        takes the state of the next solution instead and must fail for all.
    ladder OUT n M1,M2,... J      the solved state n at each M in turn, as OUT/nN_Mm.txt, the last one as OUT/nN.txt
    verify OUT n ... [--m=25]     the solved state n (or its rung at --m harmonics) at J + 30 and at J + 30 with 0.8 a,
        and its residual by conv_v.py: one row of OUT/verify.csv
    again OUT n M J TAG [--a=1.1] [--r=0.8]
        the solved state n once more at other M, J or a (times the old a, or r times 4 s0), as OUT/nN_TAG.txt
    J = 0 in ladder and again is the order that the function order() asks for; --more=K adds K powers to it.

    residual OUT                  each state in the equations of conv_v.py, which shares no code with ladder
        (its phase: Re Y_(0,1) = 0); exit 1 above 1e-10
    growth OUT n1,n2,.. M G1,G2,.. [--mutate=loss]
        ln|g| of held solves halfway to each n against the rule that sets J, rows added to data/ladder_law_growth.csv;
        exit 1 when it is off by more than 4 (a factor 55).  --mutate=loss uses the nominal size and must fail.
    count OUT n0 n1 M J [--width=3] [--points=10]
        the zeros of g(A, omega) in a loop around solutions n0..n1, by its winding number; adds a row to
        data/ladder_law_count.csv
    solutions OUT ... [--last=] [--open]
        data/ladder_law_solutions.csv, with the decimals that stand and a verdict: to 11 from the verify.csv of each
        OUT (a later OUT replaces the row of an earlier one), from 12 on from the tables of rungs; exit 1 and no table
        when a row is not good, such as one whose last step in M or J is not known.  --open lets those rows in as
        preliminary, with the decimals that the known steps leave; every other failure still refuses the table
    rungs OUT ...                 data/ladder_law_rungs.csv: omega and A of every state OUT/nN_Mm.txt and
        OUT/nN_Jup.txt, so that each step in M and J can be read; data/ladder_law_second_a.csv: the same for
        OUT/nN_a2.txt, solved in another map, with its change of omega
    jerror                        the change of Delta with more powers against ln|g|, from the tables in data/
    noise OUT n1,n2,..            what a small error in the equations does to a state: data/ladder_law_noise.csv
    words OUT n TAG EXE1 EXE2     the state OUT/nN_TAG.txt solved by builds with fewer and with more words, and what an
        error in the equations does to it: data/ladder_law_words.csv, made with ladder_newton.cpp of 645e0ec79
    polish DIR TAGS n ...         the states nN_TAG.txt (best: nN.txt) solved on until a step really taken is below tol,
        and how far each one moved: data/ladder_law_polish.csv
    times LOG ...                 seconds per Newton step from the chains' logs of ladder_newton.cpp of 645e0ec79:
        data/ladder_law_times.csv
    high OUT LOG ... [--mutate=number|M|J]
        data/ladder_inf_high.csv: the solutions above 100, from the states of OUT and the logs of chain_high.sh; exit 1
        when a row fails its tests.  LADDER_NUM=fixed and LADDER_WORDS=F,I in the environment choose the solver's words
    floor LOG ... [--mutate=words]
        data/ladder_inf_high_floor.csv: the rounding floor of the fixed point, from one Newton step at each size
    compare FILE1 FILE2           two states number by number; exit 1 when omega differs by more than 1e-15
    table OUT [--write=CSV]       omega, A, <F^2>/2, k, gR, gI of every state in OUT
"""

import cmath
import csv
import glob
import math
import os
import re
import shutil
import subprocess
import sys
import time
from decimal import Decimal

import numpy as np

import ladder_law as law
from conv_v import ConvV, revar

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = law.OPT
EXE = os.path.abspath(OPT["exe"]) if "exe" in OPT else None
os.environ.setdefault("LADDER_NUM", "od")  # fixed point keeps too few fraction words for the higher solutions


def write(p, M, J, a, w, Y, Z):
    x = np.stack([Y, Z], 1)
    x = np.stack([x.real, x.imag], -1).ravel()
    with open(p, "w") as f:
        f.write(f"{M} {J} {float(a)!r}\n{float(w)!r}\n" + "\n".join(map(repr, x.tolist())) + "\n")


def read(p):
    t = open(p).read().split()
    M, J, a = int(t[0]), int(t[1]), float(t[2])
    K = (M + 1) // 2
    x = np.array(t[4:], float).reshape(J + 1, 2, K, 2)
    return M, J, a, float(t[3]), x[:, 0, :, 0] + 1j * x[:, 0, :, 1], x[:, 1, :, 0] + 1j * x[:, 1, :, 1]


def quantities(w, y):
    L = float((np.abs(y) ** 2).sum() / 2)
    k = law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.8)
    a, B = law.shape(k)
    s0 = float(law.mp.atanh(B / a) / (2 * B)) / w**2
    return L, k, s0


def fit(F, M, J):
    P = np.zeros((J + 1, (M + 1) // 2), complex)
    j, k = min(J + 1, len(F)), min(P.shape[1], F.shape[1])
    P[:j, :k] = F[:j, :k]
    return P


def extend(F, J, drop=40, order=60, use=250):
    """F with powers up to J: the last ones, which feel the end of the series, dropped, and the rest continued by linear
    prediction, harmonic by harmonic"""
    n = len(F) - drop
    if J < len(F) or n < use + order:
        return F
    G = np.zeros((J + 1, F.shape[1]), complex)
    G[:n] = F[:n]
    for c in range(F.shape[1]):
        size = abs(F[n - use : n, c]).max()
        if not size:
            continue
        y = list(F[n - use : n, c] / size)
        x = np.linalg.lstsq(np.array([y[i - order : i] for i in range(order, use)]), np.array(y[order:]), rcond=1e-10)[
            0
        ]
        for k in range(n, J + 1):
            y.append(np.dot(y[-order:], x))
            if abs(y[-1]) > 3:
                break
            G[k, c] = y[-1] * size
    return G


RULE, HALF = (-15.573, 1.016, 0.2543), 4.0  # the measured ln|g| must lie within HALF of the rule


def nominal(a, w, J):
    return J * np.log(2 * a) + math.lgamma(J + 1) + np.pi * w / 2


def grown(a, w, J):
    """ln|g| halfway between two solutions: the nominal size less a loss c0 + c1 omega^2 + c2 ln|g|, fitted to
    `growth` at solutions 3 to 10, M 9 (data/ladder_law_growth.csv)"""
    return (nominal(a, w, J) - RULE[0] - RULE[1] * w * w) / (1 + RULE[2])


def order(a, w, G=None):
    """The condition Y_(J+1) = 0 selects a solution only where the growing part of Y_J is far above the bounded part.
    The smallest J whose growing part,
    halfway to the next solution, is e^G by the measured rule (--dom, 12 when not given)."""
    G = float(OPT.get("dom", 12)) if G is None else G
    return next(j for j in range(20, 100000) if grown(a, w, j) > G) + int(OPT.get("more", 0))


def growth(out, ns, M, Gs):
    """held solves halfway between solutions n - 1 and n in the map r = 0.8: ln|g| against the rule"""
    p = f"{HERE}/data/ladder_law_growth.csv"
    new = not os.path.exists(p)
    off = 0.0
    for n in ns:
        S = [read(f"{out}/n{m}.txt") for m in (n - 1, n)]
        _, _, a, w0, Y, Z = S[0]
        w1, A0, A1 = S[1][3], abs(Y[0, 0]), abs(S[1][4][0, 0])
        b = 3.2 * quantities(w0, Y[0])[2]
        w, A = (w0 + w1) / 2, (A0 + A1) / 2
        for G in Gs:
            J = order(b, w, G)
            q = A / A0
            write(f"{out}/g{n}.in", M, J, b, w, *(fit(revar(F, a, b, J), M, J) * q for F in (Y, Z)))
            t = subprocess.run(
                ["nice", "-n", "10", EXE, f"{out}/g{n}.in", f"{out}/g{n}.txt", "0", "1", "1", "40", "1e-20"],
                capture_output=True,
                text=True,
            )
            if t.returncode:
                sys.exit(f"the held solve at {n} failed")
            g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
            m, r = np.log(abs(g)), (nominal(b, w, J) if OPT.get("mutate") == "loss" else grown(b, w, J))
            off = max(off, abs(m - r))
            print(
                f"halfway to {n}: omega {w:.4f}  M {M}  J {J}  ln|g| {m:.2f}  the rule says {r:.2f}  off by "
                f"{m - r:+.2f}",
                flush=True,
            )
            if "mutate" not in OPT:
                with open(p, "a", newline="") as f:
                    csv.writer(f, lineterminator="\n").writerows(
                        ([["halfway_to", "omega", "A", "a", "M", "J", "nominal", "ln_abs_g", "loss"]] if new else [])
                        + [
                            [
                                n,
                                f"{w:.6f}",
                                f"{A:.6f}",
                                f"{b:.8f}",
                                M,
                                J,
                                f"{nominal(b, w, J):.2f}",
                                f"{m:.2f}",
                                f"{nominal(b, w, J) - m:.2f}",
                            ]
                        ]
                    )
                new = False
    print(f"largest miss of the rule {off:.2f}, allowed {HALF}")
    sys.exit(int(off > HALF))


def peak():
    """the largest memory of any solver this process has run; nothing where the system does not say"""
    try:
        import resource
    except ImportError:
        return ""
    size = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    return f", peak {size / 1e9:.2f} GB"


def solve(src, dst, hold=0):
    """the solver's lines go to DST.log as they come, so that a long solve can be read while it runs.  With
    LADDER_ITERATE=1 a solve that was stopped goes on from its last step, DST.part.it"""
    t = time.time()
    part, mode = dst + ".part", "w"
    head = lambda p: [float(x) for x in open(p).readline().split()[:3]]
    if os.environ.get("LADDER_ITERATE") == "1" and os.path.exists(part + ".it") and head(part + ".it") == head(src):
        print(f"   goes on from {part}.it", flush=True)
        src, mode = part + ".it", "a"
    with open(dst + ".log", mode) as log:
        r = subprocess.run(
            [
                "nice",
                "-n",
                "10",
                EXE,
                src,
                part,
                "0",
                str(hold),
                OPT.get("threads", "1"),
                "24",
                OPT.get("tol", "1e-20"),
            ],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    with open(dst + ".log") as log:
        out = log.read().strip().splitlines()
    print(
        "\n".join("   " + s for s in out[-4 if r.returncode == 0 else -14 :]),
        f"\n   {sum(x.startswith('it ') for x in out)} steps, {time.time() - t:.0f} s, exit {r.returncode}{peak()}",
        flush=True,
    )
    if r.returncode == 0:
        os.replace(part, dst)
        if os.path.exists(part + ".it"):
            os.remove(part + ".it")
    return r.returncode == 0


def seed(raw, out, M, J, ns):
    for n in ns:
        if n <= 4:
            sys.path.insert(0, os.path.join(HERE, "..", "newmath"))
            from center import Center

            c = Center(f"{raw}/s{n}.json", N=512, J=30)
            w = c.w
            Y0, Z0 = ((c.co(F) * c.rho ** -np.arange(c.J + 1.0)[:, None])[:26, 1 : c.N // 3 : 2] for F in (c.Y, c.Z))
            ao = np.inf
        else:
            z = np.load(f"{raw}/s{n}.npz")
            s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"]))
            Y, Z, w = s.unpack(z["x"])
            Y0, Z0, ao = Y[:, s.o[s.p]], Z[:, s.o[s.p]], s.a
        q = cmath.phase(Y0[0, 0])
        Y0, Z0 = (F * np.exp(-1j * q * (2 * np.arange(F.shape[1]) + 1)) for F in (Y0, Z0))
        a = 4 * float(OPT.get("a", 0.65)) * quantities(w, Y0[0])[2]
        Y, Z = (fit(revar(F, ao, a, 24 if n <= 4 else J), M, J) for F in (Y0, Z0))
        print(f"solution {n}: M {M} J {J} a {a:.6f}", flush=True)
        for j in (
            [40, 60, J] if n <= 4 else [J]
        ):  # a short series in u starts a short one in v, which is then lengthened
            write(f"{out}/start{n}.txt", M, j, a, w, fit(Y, M, j), fit(Z, M, j))
            if not solve(f"{out}/start{n}.txt", f"{out}/n{n}.txt"):
                sys.exit(1)
            _, _, a, w, Y, Z = read(f"{out}/n{n}.txt")


def listed(out, n, w, A, dw, dA):
    """the number of a solution of OUT within a tenth of a step of (omega, A), or None"""
    for p in glob.glob(f"{out}/n*.txt"):
        m = os.path.basename(p)[1:-4]
        if m.isdigit() and int(m) != n:
            o = read(p)
            if np.hypot((w - o[3]) / dw, (A - abs(o[4][0, 0])) / dA) < 0.1:
                return int(m)


def walk(out, n0, n1, M1):
    M, N, GT = int(OPT.get("m", M1)), int(OPT.get("points", 8)), float(OPT.get("g", 10))
    for n in range(n0, n1 + 1):
        ns = [n - 3, n - 2, n - 1]
        S = {m: read(f"{out}/n{m}.txt") for m in ns}
        P = [
            float(
                np.sqrt(
                    np.polyval(np.polyfit([np.sqrt(m + 1) for m in ns], [v(S[m]) ** 2 for m in ns], 2), np.sqrt(n + 1))
                )
            )
            for v in (lambda s: s[3], lambda s: abs(s[4][0, 0]))
        ]
        _, _, a, w0, Y, Z = S[n - 1]
        A0 = abs(Y[0, 0])
        d = np.array([P[0] - w0, P[1] - A0])
        b = 4 * float(OPT.get("r", 0.8)) * quantities(w0, Y[0])[2]
        J = order(b, w0, 8)
        cap = 1.05 * b
        Y, Z = (fit(revar(F, a, b, J), M, J) for F in (Y, Z))
        st = dict(a=b, Y=Y, Z=Z)
        print(
            f"solution {n} from {n - 1}: M {M} J {J} a {b:.6f}, omega {w0:.5f} -> {P[0]:.5f}, A {A0:.5f} -> {P[1]:.5f}",
            flush=True,
        )

        def held(x, y, scale=True):
            """g at omega = w0 + x (step), A = A0 + y (step), started from the last state"""
            w, A = w0 + d[0] * x, A0 + d[1] * y
            Y, Z, a = st["Y"] * (A / abs(st["Y"][0, 0])), st["Z"], st["a"]
            if scale and "g" in st:
                b = min(cap, a * float(np.clip((GT / abs(st["g"])) ** (1 / (J + 1)), 0.93, 1.07)))
                Y, Z = (fit(revar(F, a, b, J), M, J) for F in (Y, Z))
                a = b
            write(f"{out}/w{n}.in", M, J, a, w, Y, Z)
            t = subprocess.run(
                [
                    "nice",
                    "-n",
                    "10",
                    EXE,
                    f"{out}/w{n}.in",
                    f"{out}/w{n}.txt",
                    "0",
                    "1",
                    OPT.get("threads", "1"),
                    "40",
                    OPT.get("tol", "1e-20"),
                ],
                capture_output=True,
                text=True,
            )
            if t.returncode:
                print(t.stdout[-500:])
                sys.exit(f"solution {n}: a held solve failed at omega {w:.6f} A {A:.6f}")
            Y, Z = read(f"{out}/w{n}.txt")[4:]
            g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
            st.update(a=a, Y=Y, Z=Z, g=g)
            return np.array([g.real, g.imag])

        for i in range(1, N + 1):
            g = held(*(0, 0) if "stay" in OPT else (i / N, i / N))
        x = np.array([1.0, 1.0])
        h = 0.02
        if "stay" not in OPT:
            g = held(*x, False)
            B = np.array([(held(*(x + e), False) - g) / h for e in h * np.eye(2)]).T
        gs = [np.hypot(*g)]  # then the two numbers by Broyden's method at a fixed map
        for i in range(0 if "stay" in OPT else 12):
            e = -np.linalg.solve(B, g)
            e *= min(1, 0.25 / np.hypot(*e))
            g1 = held(*(x + e), False)
            B += np.outer(g1 - g - B @ e, e) / (e @ e)
            x, g = x + e, g1
            gs.append(np.hypot(*g))
            if np.hypot(*e) < 1e-6:
                break
        print("   |g| " + " ".join(f"{v:.0e}" for v in gs), flush=True)
        if not solve(f"{out}/w{n}.txt", f"{out}/free{n}.txt"):
            sys.exit(1)
        w, Y = (read(f"{out}/free{n}.txt")[i] for i in (3, 4))
        A = abs(Y[0, 0])
        same = listed(out, n, w, A, *d)
        if same:
            sys.exit(f"REFUSED: solution {n} came out as {same}, omega {w:.9f}")
        if np.hypot((w - P[0]) / d[0], (A - P[1]) / d[1]) > 0.2:
            sys.exit(f"REFUSED: solution {n}: omega {w:.6f} A {A:.6f} is not the root near {P[0]:.6f} {P[1]:.6f}")
        _, _, a, w, Y, Z = read(f"{out}/free{n}.txt")
        b = 4 * float(OPT.get("r", 0.8)) * quantities(w, Y[0])[2]
        J1 = order(b, w)
        w1, A1 = w, A
        write(f"{out}/start{n}.txt", M1, J1, b, w, *(fit(revar(F, a, b, J1), M1, J1) for F in (Y, Z)))
        if not solve(f"{out}/start{n}.txt", f"{out}/free{n}.txt"):
            sys.exit(1)
        w, Y = (read(f"{out}/free{n}.txt")[i] for i in (3, 4))
        A = abs(Y[0, 0])
        print(
            f"solution {n}  M {M} -> {M1}  J {J} -> {J1}  a {b:.6f}  omega {w:.12f} ({w - w1:+.1e})  A {A:.12f}  off "
            f"the quadratics by {(w - P[0]) / d[0]:+.4f} {(A - P[1]) / d[1]:+.4f} steps",
            flush=True,
        )
        if np.hypot((w - w1) / d[0], (A - A1) / d[1]) > 0.1:
            sys.exit(f"REFUSED: solution {n} moved with M and J")
        os.replace(f"{out}/free{n}.txt", f"{out}/n{n}.txt")


def jump(out, m, n, M):
    """From solution m to solution n: held solves on a straight line in (A, omega) to the point that quadratics in
    sqrt(n + 1) through 2 to 14 give (no condition of
    a law enters), the last one at the full J, then a free solve from there, which moves A and omega.  The guards below
    must hold"""
    F = {
        int(r[0]): (float(r[2]), float(r[3]))
        for r in csv.reader(open(f"{HERE}/data/ladder_law_forms_forecast_2_14.csv"))
        if r[1] == "plain 6"
    }
    _, _, a, w0, Y, Z = read(f"{out}/n{m}.txt")
    A0 = abs(Y[0, 0])
    (w1, A1), (wp, Ap) = F[n], F[n - 1] if n - 1 in F else (w0, A0)
    N = int(OPT.get("points", 2 * (n - m)))
    K = int(OPT.get("k", 100))
    f = f"{out}/j{n}"
    a0 = 3.2 * quantities(w0, Y[0])[2]
    Y, Z = (revar(F_, a, a0, len(F_) - 1) for F_ in (Y, Z))
    Y, Z = Y[: K + 1], Z[: K + 1]
    for i in range(1, N + 1):
        w, A = w0 + (w1 - w0) * i / N, A0 + (A1 - A0) * i / N
        y = Y[0] * (A / abs(Y[0, 0]))
        b = 3.2 * quantities(w, y)[2]
        J = order(b, w) if i == N else K
        q = A / abs(Y[0, 0])
        Y, Z = (fit(revar(F_, a0, b, J), M, J) * q for F_ in (Y, Z))
        a0 = b
        write(f + ".in", M, J, b, w, Y, Z)
        t = subprocess.run(
            [
                "nice",
                "-n",
                "10",
                EXE,
                f + ".in",
                f + ".txt",
                "0",
                "1",
                OPT.get("threads", "1"),
                "40",
                OPT.get("tol", "1e-20"),
            ],
            capture_output=True,
            text=True,
        )
        if t.returncode:
            print(t.stdout[-500:])
            sys.exit(f"solution {n}: the held solve {i} of {N} failed at omega {w:.6f} A {A:.6f}")
        Y, Z = read(f + ".txt")[4:]
        g = [complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1]
        print(
            f"solution {n}: held {i} of {N}  M {M} J {J} a {b:.6f}  omega {w:.6f} A {A:.6f}  |g| {abs(g):.1e}",
            flush=True,
        )
    if not solve(f + ".txt", f + "_free.txt"):
        sys.exit(1)
    w, Y = (read(f + "_free.txt")[i] for i in (3, 4))
    A = abs(Y[0, 0])
    d = (w1 - wp, A1 - Ap)
    same = listed(out, n, w, A, *d)
    print(
        f"solution {n} from {m}  M {M}  J {J}  a {b:.6f}  omega {w:.12f}  A {A:.12f}  off the start by "
        f"{(w - w1) / d[0]:+.4f} {(A - A1) / d[1]:+.4f} steps",
        flush=True,
    )
    if same:
        sys.exit(f"REFUSED: solution {n} came out as {same}, omega {w:.9f}")
    if np.hypot((w - w1) / d[0], (A - A1) / d[1]) > 0.2:
        sys.exit(f"REFUSED: solution {n}: omega {w:.6f} A {A:.6f} is not the root near {w1:.6f} {A1:.6f}")
    os.replace(f + "_free.txt", f"{out}/n{n}_M{M}.txt")
    shutil.copy(f"{out}/n{n}_M{M}.txt", f"{out}/n{n}.txt")


def leap(out, n, M):
    """From solved states straight to n.  The point is the one that cubics in sqrt(n + 1) through every solved state
    from 2 up give for A^2 and omega^2: no condition of a law enters.  Each number of the start is a cubic in 1/omega^2
    through the four nearest states below, all in the map r = 0.8.  One free solve, and the guards.
    --near=NUMBERS takes these states instead, for the point too, by the polynomial through them.
    --off=1 starts one solution too high and must be refused"""
    have = sorted(int(b) for b in (os.path.basename(p)[1:-4] for p in glob.glob(f"{out}/n*.txt")) if b.isdigit())
    given = [int(m) for m in OPT["near"].split(",")] if "near" in OPT else []
    S = {m: read(f"{out}/n{m}.txt") for m in have if (m in given if given else 2 <= m < n)}
    near = sorted(S) if given else sorted(S)[-4:]
    if given and near != sorted(given):
        sys.exit(f"not every state of {given} is there")
    x = [np.sqrt(m + 1.0) for m in S]
    fit2 = [
        np.polyfit(np.array(x) - x[-1], [f(q) ** 2 for q in S.values()], len(near) - 1 if given else 3)
        for f in (lambda q: q[3], lambda q: abs(q[4][0, 0]))
    ]
    at = lambda j: [np.sqrt(np.polyval(c, np.sqrt(j + 1.0) - x[-1])) for c in fit2]
    (w1, A1), (wp, Ap), (ws, As) = at(n), at(n - 1), at(n + float(OPT.get("off", 0)))
    t = {m: S[m][3] ** -2 for m in near}
    c = {m: np.prod([(ws**-2 - t[j]) / (t[m] - t[j]) for j in near if j != m]) for m in near}
    center = sum(c[m] * fit(S[m][4][:1], M, 0)[0] / S[m][3] for m in near) * ws
    b = 3.2 * quantities(ws, center)[2]
    J = int(OPT.get("J", 0)) or order(b, ws)
    Y, Z = (
        sum(
            c[m]
            * fit(revar(extend(S[m][i], J), S[m][2], 3.2 * quantities(S[m][3], S[m][4][0])[2], J), M, J)
            / S[m][3] ** (i - 3)
            for m in near
        )
        * ws ** (i - 3)
        for i in (4, 5)
    )
    f = f"{out}/start{n}.txt"
    write(f, M, J, b, ws, Y, Z)
    print(f"solution {n} from {near}: M {M} J {J} a {b:.6f}  start omega {ws:.6f} A {As:.6f}", flush=True)
    if not solve(f, f"{out}/x{n}.txt"):
        sys.exit(1)
    w, Y = (read(f"{out}/x{n}.txt")[i] for i in (3, 4))
    A = abs(Y[0, 0])
    d = (w1 - wp, A1 - Ap)
    off = (w - w1) / d[0], (A - A1) / d[1]
    same = listed(out, n, w, A, *d)
    print(f"solution {n}  M {M}  J {J}  omega {w:.12f}  A {A:.12f}  off the start by {off[0]:+.4f} {off[1]:+.4f} steps")
    turn = {
        m: law.conditions(quantities(o[3], o[4][0])[1], o[3])[1] / (2 * np.pi) - m
        for m, o in S.items()
        if given or m > n - 9
    }
    here = law.conditions(quantities(w, Y[0])[1], w)[1] / (2 * np.pi)
    want = np.polyval(np.polyfit(np.array(list(turn)) - n, list(turn.values()), 2), 0)
    print(f"solution {n}  turns {here:.5f}, less the remainder {want:.5f} of the others: number {here - want:.5f}")
    if same:
        sys.exit(f"REFUSED: solution {n} came out as {same}, omega {w:.9f}")
    if abs(here - want - n) > 0.1:
        sys.exit(f"REFUSED: its number by the turns of the phase is {here - want:.3f}, not {n}")
    if np.hypot(*off) > 0.2:
        sys.exit(f"REFUSED: solution {n}: omega {w:.6f} A {A:.6f} is not the root near {w1:.6f} {A1:.6f}")
    os.replace(f"{out}/x{n}.txt", f"{out}/n{n}_M{M}.txt")
    shutil.copy(f"{out}/n{n}_M{M}.txt", f"{out}/n{n}.txt")


def numbers():
    rows, off = csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv")), int(OPT.get("off", 0))
    turn = {int(r["solution"]): law.conditions(float(r["k"]), float(r["omega"]))[1] / (2 * np.pi) for r in rows}
    out = []
    for n in sorted(turn):
        near = [n - 5 * i for i in range(1, 6)]
        if near[-1] > 0 and all(m in turn for m in near) and n + off in turn:
            v = turn[n + off] - np.polyval(np.polyfit([m - n for m in near], [turn[m] - m for m in near], 2), 0)
            out.append([n, f"{v:.5f}"])
            print(*out[-1])
    bad = [n for n, v in out if abs(float(v) - n) > 0.1]
    if not off:
        with open(f"{HERE}/data/ladder_law_numbers.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([["solution", "number"]] + out)
    print(f"{len(bad)} of {len(out)} are off by more than 0.1")
    return len(bad)


def ladder(out, n, Ms, J):
    m, j, a, w, Y, Z = read(f"{out}/n{n}.txt")
    J = J or order(a, w)
    last = 2 * np.pi / w if j == J and str(m) != Ms.split(",")[0] else None
    for M in map(int, Ms.split(",")):
        p = f"{out}/n{n}_M{M}.txt"
        print(f"solution {n}: M {M} J {J} a {a:.6f}", flush=True)
        write(f"{out}/start{n}.txt", M, J, a, w, fit(Y, M, J), fit(Z, M, J))
        if not solve(f"{out}/start{n}.txt", p):
            sys.exit(1)
        _, _, a, w, Y, Z = read(p)
        D = 2 * np.pi / w
        ch = f"{D - last:+.2e}" if last else "not known"
        print(f"solution {n}  M {M}  J {J}  Delta {D:.15f}  A {Y[0, 0].real:.13f}  change {ch}", flush=True)
        last = D
    shutil.copy(p, f"{out}/n{n}.txt")


CERTIFIED = {1: "1.643893745125357513722869", 2: "1.49602278100773744865"}  # proof/A_all.md; proof/A_all_second_nk.md


def delta(p):
    mp = law.mp
    mp.mp.dps = 45
    w = mp.mpf(open(p).read(4000).split()[3])
    d = 2 * mp.pi / w
    mp.mp.dps = 15
    return d


def reside(p, s=1.0):
    M, J, a, w, Y, Z = read(p)
    c = ConvV(M, J, a, 0.0)
    q = 1j ** np.arange(1, M + 1, 2)
    return float(np.abs(c.res(c.pack(Y * q * s, Z * q, w))).max())


def with_digits(n, M, J, w):
    """the residual of the same equations with 250 bits, from data/ladder_law_residual.csv; infinite when not there"""
    path = f"{HERE}/data/ladder_law_residual.csv"
    for r in csv.DictReader(open(path)) if os.path.exists(path) else ():
        if (int(r["solution"]), int(r["M"]), int(r["J"])) == (n, M, J) and abs(float(r["omega"]) - w) < 1e-12:
            return float(r["residual"])
    return np.inf


def verify(out, n):
    p = f"{out}/n{n}.txt"
    f = f"{out}/n{n}_M{OPT['m']}.txt" if "m" in OPT else p
    M, J, a, w, Y, Z = read(f)
    d = delta(f)
    got = []
    mp = law.mp
    for tag, j, b in (("J", J + 30, a), ("a", J + 30, 0.8 * a)):
        Y1, Z1 = (fit(F if b == a else revar(F, a, b, j), M, j) for F in (Y, Z))
        q = f"{out}/v{n}_{tag}.txt"
        print(f"solution {n}: M {M} J {j} a {b:.6f}", flush=True)
        write(f"{out}/start{n}.txt", M, j, b, w, Y1, Z1)
        if not solve(f"{out}/start{n}.txt", q):
            sys.exit(1)
        got.append(delta(q) - d)
    M, J, a, w, Y, Z = read(p)
    d = delta(p)
    lad = sorted((read_M(f), f) for f in glob.glob(f"{out}/n{n}_M*.txt"))
    steps = [(m, delta(f)) for m, f in lad]
    mp.mp.dps = 30
    ch = " ".join(f"{m1}:{mp.nstr(d1 - d0, 3)}" for (m0, d0), (m1, d1) in zip(steps, steps[1:]))
    L, k, s0 = quantities(w, Y[0])
    row = [
        n,
        M,
        J,
        f"{a:.8f}",
        mp.nstr(d, 26),
        f"{Y[0, 0].real:.14f}",
        ch,
        mp.nstr(got[0], 3),
        mp.nstr(got[1], 3),
        f"{reside(p):.1e}",
        mp.nstr(d - mp.mpf(CERTIFIED[n]), 3) if n in CERTIFIED else "",
        f"{np.abs(Y[:, -1]).max() / np.abs(Y[0]).max():.1e}",
    ]
    mp.mp.dps = 15
    new = not os.path.exists(f"{out}/verify.csv")
    with open(f"{out}/verify.csv", "a", newline="") as f:
        c = csv.writer(f, lineterminator="\n")
        if new:
            c.writerow(
                [
                    "solution",
                    "M",
                    "J",
                    "a",
                    "Delta",
                    "A",
                    "Delta_change_at_each_M",
                    "change_J_plus_30",
                    "change_J_plus_30_a_times_0.8",
                    "residual_by_conv_v",
                    "minus_certified",
                    "last_harmonic_over_first",
                ]
            )
        c.writerow(row)
    print(*row, flush=True)


def row_of(p, r, least):
    n, M = int(r["solution"]), int(r["M"])
    w, Y = (read(p)[i] for i in (3, 4))
    L, k, _ = quantities(w, Y[0])
    ch = r["Delta_change_at_each_M"].split()
    second = r.get("change_J_plus_30_a_times_0.8", r.get("change_in_another_map"))
    steps = ch[-1].split(":")[1] if ch else "", r["change_J_plus_30"], second, r["residual_by_conv_v"]
    dM, dJ, da, rs = (float(q) if q else np.inf for q in steps)
    if second is None:
        da = dJ
    G = grown(float(r["a"]), float(w), int(r["J"]))
    few = np.exp(-G - 7.4) > 0.5 * 10.0**-least
    top = max(abs(dM), *(abs(d) for d in (dJ, da) if np.isfinite(d)), 1e-25, np.exp(-G - 7.4))
    dec = min(24, max(0, int(np.floor(-np.log10(2 * top))))) if np.isfinite(top) else 0
    near = 0.1 * max(abs(dJ), 1e-24) if least == 6 else 0.5 * 10.0**-least
    tests = (
        ("one M only", not np.isfinite(dM)),
        ("one J only", not np.isfinite(dJ)),
        (f"fewer than {least} decimals", dec < least),
        (f"growing part too small, ln|g| {G:.1f}", few),
        ("the other map disagrees", np.isfinite(dJ) and not abs(da - dJ) <= near),
        ("residual", not (rs < 1e-12 or with_digits(n, M, int(r["J"]), float(w)) < 1e-12)),
    )
    bad = [q for q, t in tests if t]
    rungs = [r["M_first"] if "M_first" in r else str(min(read_M(f) for f in glob.glob(p[:-4] + "_M*.txt")))]
    return [
        n,
        M,
        r["J"],
        r["a"],
        repr(float(w)),
        r["Delta"],
        r["A"],
        repr(float(L)),
        repr(float(k)),
        "/".join(rungs + [c.split(":")[0] for c in ch]),
        steps[0],
        steps[1],
        second or "",
        r["residual_by_conv_v"],
        r["minus_certified"],
        f"{G:.1f}",
        dec,
        verdict_of(bad),
    ]


def verdict_of(bad):
    """good; preliminary when only a step in M or in J has not been solved yet; else not good"""
    if not bad:
        return "good"
    open_steps = [q for q in bad if q in ("one M only", "one J only")]
    rest = [q for q in bad if q not in open_steps and not (open_steps and q.startswith("fewer than"))]
    return ("not good: " if rest else "preliminary: ") + "; ".join(rest or open_steps)


def from_rungs(n, dirs):
    """The row that `verify` would write, from the tables of `rungs`: the last step in M at one J, the step to a higher
    J at one M, and the change in another map where it was solved.  A step that was not solved stays empty."""
    P = {}
    for r in csv.DictReader(open(f"{HERE}/data/ladder_law_rungs.csv")):
        if int(r["solution"]) == n:
            P[int(r["M"]), int(r["J"])] = 2 * np.pi / float(r["omega"])
    p = next((f"{d}/n{n}.txt" for d in dirs if os.path.exists(f"{d}/n{n}.txt")), None)
    if not P or not p:
        return None
    _, J, a, w, Y, _ = read(p)
    M = read_M(p)
    if (M, J) not in P or M < max(m for m, _ in P):
        sys.exit(f"{p} is not the state of solution {n} with the most harmonics")
    Ms = sorted(m for m, j in P if j == J)
    up = max(((m, j) for m, j in P if j >= J + 10 and (m, J) in P), default=None)
    other = [r for r in csv.DictReader(open(f"{HERE}/data/ladder_law_second_a.csv")) if int(r["solution"]) == n]
    D, t = law.mp.nstr(delta(p), 26), f"{HERE}/data/ladder_law_solutions.csv"
    old = [
        r["residual_by_conv_v"]
        for r in (csv.DictReader(open(t)) if os.path.exists(t) else ())
        if (r["solution"], r["M"], r["J"], r["Delta"]) == (str(n), str(M), str(J), D)
    ]
    return p, dict(
        solution=n,
        M_first=str(Ms[0]),
        M=M,
        J=J,
        a=f"{a:.8f}",
        Delta=D,
        A=f"{Y[0, 0].real:.14f}",
        Delta_change_at_each_M=" ".join(f"{q}:{P[q, J] - P[m, J]:.3g}" for m, q in zip(Ms, Ms[1:])),
        change_J_plus_30=f"{P[up] - P[up[0], J]:.3g}" if up else "",
        change_in_another_map=f"{-2 * np.pi / w**2 * float(other[0]['omega_change']):.3g}" if other else None,
        residual_by_conv_v=old[0] if old else f"{reside(p):.1e}",
        minus_certified="",
    )


def solutions(dirs):
    """decimals: how many decimals of Delta three things leave alone: the last step in M, the change with J + 30, and
    what the size of the growing part allows.  Over solutions 2 to 16 the change with J + 30 was e^(-ln|g| - 7.4) at
    most, with ln|g| from the rule.  A row is good when 6 or more decimals stand (4 from solution 12 on, where J + 20 is
    solved and another a only at some n), the change in the other map agrees, and the residual in the other code's
    equations is below 1e-12, in double precision or with 250 bits (ladder_law_residual.py).  A row whose last step in
    M or in J was not solved is never good."""
    R = {}
    for n in range(12, int(OPT.get("last", 100)) + 1):
        if got := from_rungs(n, dirs):  # above 50 the solutions are not solved in order
            R[n] = row_of(*got, 4)
        elif n <= 50:
            sys.exit(f"solution {n} is not there: the table is not written")
    for d in dirs:
        if os.path.exists(f"{d}/verify.csv"):
            for r in csv.DictReader(open(f"{d}/verify.csv")):
                R[int(r["solution"])] = row_of(f"{d}/n{r['solution']}.txt", r, 6)
    out = [
        [
            "solution",
            "M",
            "J",
            "a",
            "omega",
            "Delta",
            "A",
            "half_mean_F2",
            "k",
            "M_solved",
            "Delta_change_at_last_M",
            "Delta_change_at_higher_J",
            "Delta_change_in_another_map",
            "residual_by_conv_v",
            "Delta_minus_certified",
            "ln_abs_g_by_rule",
            "decimals_that_stand",
            "verdict",
        ]
    ] + [R[n] for n in sorted(R)]
    for r in out:
        print(r[0], r[5], r[-2], r[-1], sep="  ")
    if any(r[-1] != "good" and not ("open" in OPT and r[-1].startswith("preliminary")) for r in out[1:]):
        sys.exit("a row is not good: the table is not written")
    with open(f"{HERE}/data/ladder_law_solutions.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(out)


def jerror():
    """the change of Delta with more powers against the growing part's size, from data/ladder_law_solutions.csv and
    data/ladder_law_rungs.csv"""
    P = [
        (
            int(r["solution"]),
            grown(float(r["a"]), float(r["omega"]), int(r["J"])),
            abs(float(r["Delta_change_at_higher_J"])),
        )
        for r in csv.DictReader(open(f"{HERE}/data/ladder_law_solutions.csv"))
    ]
    R = {}
    for r in csv.DictReader(open(f"{HERE}/data/ladder_law_rungs.csv")):
        R.setdefault((int(r["solution"]), int(r["M"])), []).append((int(r["J"]), float(r["a"]), float(r["omega"])))
    for (n, M), q in R.items():
        for (J, a, w), (_, _, w1) in zip(sorted(q), sorted(q)[1:]):
            P.append((n, grown(a, w, J), abs(2 * np.pi / w - 2 * np.pi / w1)))
    P = sorted(p for p in P if p[2])
    c = [G + np.log(e) for _, G, e in P]
    for (n, G, e), x in zip(P, c):
        print(f"{n:3d}  ln|g| {G:6.1f}  change of Delta {e:.1e}  ln of it plus ln|g| {x:+.1f}")
    print(
        f"mean {np.mean(c):+.1f}, from {min(c):+.1f} to {max(c):+.1f}, over "
        f"{np.log10(max(p[2] for p in P) / min(p[2] for p in P)):.0f} decades"
    )


def rungs(dirs):
    R, Q = {}, []
    for d in dirs:
        for p in sorted(glob.glob(f"{d}/n*_*.txt")):
            n, m = os.path.basename(p)[1:-4].split("_")
            if n.isdigit() and (m == "Jup" or m[1:].isdigit() and m[0] == "M"):
                M, J, a, w, Y, _ = read(p)
                R[int(n), J, M] = [int(n), M, J, f"{a:.8f}", repr(float(w)), repr(float(abs(Y[0, 0])))]
            elif n.isdigit() and m == "a2":
                M, J, a, w, Y, _ = read(p)
                Q.append([int(n), M, J, f"{a:.8f}", repr(float(w)), repr(float(abs(Y[0, 0])))])
    head = ["solution", "M", "J", "a", "omega", "A"]
    with open(f"{HERE}/data/ladder_law_rungs.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head] + [R[k] for k in sorted(R)])
    for q in Q:
        o = [r for r in R.values() if r[0] == q[0] and r[1] == q[1]]
        q.append(f"{float(q[4]) - float(max(o, key=lambda r: r[2])[4]):+.1e}" if o else "")
    with open(f"{HERE}/data/ladder_law_second_a.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head + ["omega_change"]] + sorted(Q))


def read_M(p):
    return int(open(p).readline().split()[0])


def again(out, n, M, J, tag):
    m, j, a, w, Y, Z = read(f"{out}/n{n}.txt")
    b = 4 * float(OPT["r"]) * quantities(w, Y[0])[2] if "r" in OPT else a * float(OPT.get("a", 1))
    J = J or order(b, w)
    Y, Z = (fit(F if b == a else revar(F, a, b, J), M, J) for F in (Y, Z))
    write(f"{out}/start{n}_{tag}.txt", M, J, b, w, Y, Z)
    print(f"solution {n}: M {m} -> {M}, J {j} -> {J}, a {a:.6f} -> {b:.6f}", flush=True)
    sys.exit(not solve(f"{out}/start{n}_{tag}.txt", f"{out}/n{n}_{tag}.txt"))


def noise(out, ns):
    """One Newton step from a solved state with and without a small random error in every equation: the step is what the
    error makes of the solution."""
    p = f"{HERE}/data/ladder_law_noise.csv"
    R = {r["solution"]: list(r.values()) for r in csv.DictReader(open(p))} if os.path.exists(p) else {}
    for n in ns.split(","):
        M, J = open(f"{out}/n{n}.txt").readline().split()[:2]
        big = []
        size = 1e-20 if int(n) < 20 else 1e-30
        for e in (0, size):
            r = subprocess.run(
                ["nice", "-n", "10", EXE, f"{out}/n{n}.txt", f"{out}/noise.txt", "0", "0", OPT.get("threads", "1"), "1", "1e-20"],
                capture_output=True,
                text=True,
                env={**os.environ, "LADDER_NOISE": str(e)},
            )
            big.append(float(re.search(r"step (\S+)", r.stdout)[1]))
        R[n] = [n, M, J, size, f"{big[0]:.1e}", f"{big[1]:.1e}", f"{big[1] / size:.1e}"]
        print(*R[n], flush=True)
        with open(p, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(
                [["solution", "M", "J", "error", "step_without", "step_with_error", "factor"]]
                + [R[k] for k in sorted(R, key=int)]
            )


def words(out, n, tag, A, B):
    """The state n_TAG, its omega moved by 1e-9, solved to a step of 1e-30 by the builds A and B, which keep a different
    number of words: how far apart they end is the rounding error of the one with fewer.  An error of 1e-60 in every
    equation gives the factor by which the solution magnifies errors."""
    P = open(f"{out}/n{n}_{tag}.txt").read().split()
    mp = law.mp
    mp.mp.dps = 120
    P[3] = mp.nstr(mp.mpf(P[3]) * (1 + mp.mpf(10) ** -9), 110)
    open(f"{out}/words{n}.txt", "w").write(" ".join(P[:4]) + "\n" + "\n".join(P[4:]) + "\n")
    run = lambda exe, src, dst, steps, noise: subprocess.run(
        ["nice", "-n", "10", exe, src, dst, "0", "0", OPT.get("threads", "1"), steps, "1e-30"],
        capture_output=True,
        text=True,
        env={**os.environ, "LADDER_NOISE": noise},
    )
    Q = []
    for i, exe in enumerate((A, B)):
        if run(exe, f"{out}/words{n}.txt", f"{out}/words{n}_{i}.txt", "12", "0").returncode:
            sys.exit(f"{exe} does not converge")
        Q.append([mp.mpf(x) for x in open(f"{out}/words{n}_{i}.txt").read().split()])
    step = float(
        re.search(r"step (\S+)", run(B, f"{out}/words{n}_1.txt", f"{out}/words{n}.txt", "1", "1e-60").stdout)[1]
    )
    path = f"{HERE}/data/ladder_law_words.csv"
    R = [r for r in csv.reader(open(path))][1:] if os.path.exists(path) else []
    row = [n, *P[:2], os.path.basename(A), os.path.basename(B), mp.nstr(abs(Q[0][3] - Q[1][3]), 3)]
    row += [mp.nstr(max(abs(x - y) for x, y in zip(*Q)), 3), f"{step / 1e-60:.1e}"]
    print(*row)
    head = (
        "solution M J build_with_fewer_words build_with_more omega_apart coefficient_apart factor_on_an_error".split()
    )
    with open(path, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            [head] + [r for r in R if r[:1] + r[3:5] != row[:1] + row[3:5]] + [row]
        )


def polish(out, tags, ns):
    """Every state n_TAG of the list again until a step really taken is below the solver's tol: how far omega and A of
    the stored state were from there, data/ladder_law_polish.csv.  Exit 1 when one was off by 1e-9 or more"""
    keep, rows, worst = f"{HERE}/data/ladder_law_polish.csv", [], 0
    if os.path.exists(keep):
        rows = [r for r in csv.reader(open(keep))][1:]
    done = {(r[0], r[1]) for r in rows}
    for n in ns:
        for tag in tags:
            p = f"{out}/n{n}{tag}.txt"
            if (str(n), tag.strip("_") or "best") in done:
                continue
            if not os.path.exists(p):
                print(f"no file {os.path.basename(p)}")
                continue
            dst = f"{out}/polished{n}{tag}.txt"
            if not solve(p, dst):
                sys.exit(1)
            a, b = (open(q).read(40000).split() for q in (p, dst))
            dw, dA = (float(Decimal(b[i]) - Decimal(a[i])) for i in (3, 4))
            rows.append([str(n), tag.strip("_") or "best", a[0], a[1], f"{dw:.1e}", f"{dA:.1e}"])
            worst = max(worst, abs(dw), abs(dA))
            os.replace(dst, p)
            with open(keep, "w", newline="") as f:
                head = "solution state M J omega_moved A_moved".split()
                csv.writer(f, lineterminator="\n").writerows([head] + sorted(rows, key=lambda r: (int(r[0]), r[1])))
            print(*rows[-1], flush=True)
    print(f"{len(rows) - len(done)} states solved on, largest move {worst:.1e}")
    sys.exit(worst >= 1e-9 or len(rows) == len(done))


def times(logs):
    """seconds per Newton step of each solve in the logs of the chains, 4 threads (3 from solution 55 on) on a machine
    shared with other jobs"""
    rows, now = [], None
    for p in logs:
        for x in open(p):
            if m := re.match(r"solution (\d+).*: M (?:\d+ -> )?(\d+),? J (?:\d+ -> )?(\d+)", x):
                now, part = m.groups(), None
            elif m := re.search(r"([\d.]+) s, of it ([\d.]+) in \d+ eliminations.* and ([\d.]+) in the sums", x):
                part = m[2], m[3]
            elif (m := re.search(r"(\d+) steps, (\d+) s, exit 0", x)) and now:
                e, b = part or ("", "")
                rows.append([*now, m[1], m[2], f"{int(m[2]) / int(m[1]):.1f}", e, b])
                now = None
    head = "solution M J steps seconds seconds_per_step of_it_eliminations of_it_sums_over_earlier_blocks".split()
    with open(f"{HERE}/data/ladder_law_times.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head] + rows)
    for r in rows:
        if int(r[0]) % 5 == 0:
            print(*r)


def high(out, logs):
    """data/ladder_inf_high.csv from the states nN_Mm.txt and nN_Jup.txt of OUT and the logs of chain_high.sh: a row
    for each solution whose steps are all done.  A line "## solution N has no step in J" in a log leaves that column of
    N empty.  A row must have its number by the turns of the phase within 0.1, the
    last step in M below 1e-5 and the step in J below 1e-6; exit 1 otherwise.  --mutate=number, M or J spoils one of
    the three in every row and must fail"""
    number, words, seconds, threads, no_J = {}, {}, {}, {}, set()
    for p in logs:
        key = None
        for x in open(p):
            if m := re.match(r"## solution (\d+) step (\S+) words (\S+) threads (\d+)", x):
                key = int(m[1]), m[2]
                words[key], threads[key] = m[3], m[4]
            elif m := re.match(r"## solution (\d+) has no step in J", x):
                no_J.add(int(m[1]))
            elif key and (m := re.search(r"number (-?[\d.]+)$", x)):
                number[key[0]] = float(m[1])
            elif key and (m := re.search(r"\d+ steps, (\d+) s, exit 0", x)):
                seconds[key] = int(m[1])
    rows, bad, mutate = [], [], OPT.get("mutate")
    for n in sorted(number):
        states = sorted((read_M(f), f) for f in glob.glob(f"{out}/n{n}_M*.txt"))
        up = f"{out}/n{n}_Jup.txt"
        if len(states) < 2 or not (n in no_J or os.path.exists(up)):
            continue
        (_, before), (M, last) = states[-2:]
        _, J, a, w, Y, _ = read(last)
        d = delta(last)
        in_M = d - delta(before) - (2e-5 if mutate == "M" else 0)
        in_J = None if n in no_J else delta(up) - delta(dict(states)[read_M(up)]) + (2e-6 if mutate == "J" else 0)
        num = number[n] + (mutate == "number")
        law.mp.mp.dps = 30
        done = [k for k in seconds if k[0] == n]
        used, on = ("+".join(dict.fromkeys(by[k] for k in done)) for by in (words, threads))
        row = [n, M, J, f"{a:.8f}", used, f"{w:.15f}", law.mp.nstr(d, 20), f"{abs(Y[0, 0]):.12f}"]
        row += [law.mp.nstr(in_M, 3), "" if in_J is None else law.mp.nstr(in_J, 3), f"{num:.5f}"]
        row += [sum(seconds[k] for k in done), on]
        law.mp.mp.dps = 15
        rows.append(row)
        for what, ok in (("number", abs(num - n) < 0.1), ("M", abs(in_M) < 1e-5), ("J", in_J is None or abs(in_J) < 1e-6)):
            if not ok:
                bad.append(f"{n}:{what}")
        print(*row)
    head = "solution M J a words omega Delta A Delta_step_in_M Delta_step_in_J number seconds threads".split()
    if rows and not mutate:
        with open(f"{HERE}/data/ladder_inf_high.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + rows)
    print(f"{len(rows)} rows, failing: {' '.join(bad) or 'none'}")
    return int(bool(bad) or not rows)


def floor(logs):
    """data/ladder_inf_high_floor.csv: the rounding floor from one Newton step at each size of fixed point.  A step
    measures the error of the state it starts from, or of its own sums if those keep fewer words, so the floor of W
    fraction words is 10^(d - 19.27 W) and d belongs to the solution.  LOG has lines `== n N words F,I from STATE` with
    the solver's lines below; STATE is sN_W.txt, solved with W words, or a state of the runs to 100 (4 words below 68,
    5 to 90, 6 above).  A solution with one step only is left out, since the step may be what Newton had left to do.
    Exit 1 when two values of d at one solution differ by more than a decade.  --mutate=words takes 18 decades a word
    and must fail"""
    rows, now, per = [], None, 18.0 if OPT.get("mutate") == "words" else 64 * math.log10(2)
    for p in logs:
        for x in open(p):
            if m := re.match(r"== n (\d+) words (\d+),(\d+) from (\S+)", x):
                now = int(m[1]), int(m[2]), int(m[3]), m[4]
            elif now and (m := re.match(r"it 0 .*step (\S+) .*?, ([\d.]+) s ", x)):
                n, F, I, src = now
                have = re.match(r"s\d+_(\d+)", src)
                have = int(have[1]) if have else 4 if n < 68 else 5 if n <= 90 else 6
                d = math.log10(float(m[1])) + per * min(F, have)
                rows.append([n, F, I, src, have, m[1], f"{d:.2f}", m[2]])
                now = None
    spread = {}
    for n in sorted({r[0] for r in rows}):
        d = [float(r[6]) for r in rows if r[0] == n]
        if len(d) < 2:
            print(f"solution {n}: one step only, left out")
            rows = [r for r in rows if r[0] != n]
            continue
        spread[n] = max(d) - min(d)
        print(f"solution {n}: d {min(d):.2f} to {max(d):.2f} from {len(d)} steps")
    if len(spread) > 1 and max(spread.values()) <= 1:
        low, top = sorted(spread)[-2:]
        d0, d1 = (float(np.mean([float(r[6]) for r in rows if r[0] == n])) for n in (low, top))
        slope = (d1 - d0) / (top - low)
        print(f"d {d0:.2f} at {low}, {d1:.2f} at {top}, {slope:.3f} a solution")
        for F in range(4, 13):
            print(f"  {F:2} words keep the floor below 1e-22 up to solution {top + math.floor((per * F - 22 - d1) / slope)}")
    if rows and "mutate" not in OPT:
        head = "solution F I from state_words step d seconds".split()
        with open(f"{HERE}/data/ladder_inf_high_floor.csv", "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([head] + sorted(rows, key=lambda r: r[:3]))
    return int(not rows or max(spread.values()) > 1)


def compare(p, q):
    """two states of the same M, J and a, number by number at 80 digits; exit 1 when omega differs by over 1e-15"""
    mp = law.mp
    mp.mp.dps = 80
    P, Q = ([mp.mpf(x) for x in open(f).read().split()] for f in (p, q))
    if P[:3] != Q[:3]:
        sys.exit("M, J or a differ")
    d = abs(P[3] - Q[3])
    print(f"omega off by {mp.nstr(d, 3)}, a coefficient by {mp.nstr(max(abs(x - y) for x, y in zip(P, Q)), 3)} at most")
    sys.exit(int(d > 1e-15))


def table(out):
    rows = []
    for p in sorted(glob.glob(f"{out}/n*.txt"), key=lambda p: (int(re.search(r"/n(\d+)", p)[1]), p)):
        n = int(re.search(r"/n(\d+)", p)[1])
        M, J, a, w, Y, Z = read(p)
        y = Y[0]
        L, k, s0 = quantities(w, y)
        g = law.conditions(k, w) - [0, 2 * np.pi * n]
        rows.append(
            [
                n,
                M,
                J,
                f"{a:.8f}",
                f"{w:.12f}",
                f"{2 * np.pi / w:.12f}",
                f"{y[0].real:.12f}",
                f"{L:.9f}",
                f"{abs(y[1] / y[0]):.8f}",
                f"{cmath.phase(y[1] / y[0]) % (2 * np.pi):.8f}",
                f"{abs(y[2] / y[0]):.8f}",
                f"{k:.8f}",
                f"{g[0]:.6f}",
                f"{g[1]:.6f}",
                f"{np.abs(Y[-1]).max() / np.abs(Y[0]).max():.1e}",
                f"{np.abs(Y[:, -1]).max() / np.abs(Y[0]).max():.1e}",
                os.path.basename(p),
            ]
        )
        print(*rows[-1])
    if "write" in OPT:
        with open(OPT["write"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(
                [
                    [
                        "solution",
                        "M",
                        "J",
                        "a",
                        "omega",
                        "Delta",
                        "A",
                        "mean_F2_half",
                        "h3_over_A",
                        "h3_phase",
                        "h5_over_A",
                        "k",
                        "gR",
                        "gI",
                        "tail_J",
                        "tail_M",
                        "state",
                    ]
                ]
                + rows
            )


def residual(out):
    bad = 0
    for p in sorted(glob.glob(f"{out}/n*.txt")):
        r = reside(p)
        bad += not r < 1e-10
        print(
            f"{os.path.basename(p):24s} largest residual by conv_v.py {r:.1e}   (with Y off by 1e-6: "
            f"{reside(p, 1 + 1e-6):.1e})",
            flush=True,
        )
    sys.exit(bad > 0)


def count(out, n0, n1, M, J):
    """The solutions are the zeros of g(A, omega).  The loop is a rectangle in the two conditions of ladder_law_tail.py,
    half a step of the
    phase beyond n0 and n1 and +-W in the size; g comes from held solves, each started from the last one."""
    from scipy.optimize import fsolve
    import ladder_law_tail as tail

    S = {n: read(f"{out}/n{n}.txt") for n in range(n0, n1 + 1)}
    q = {}
    for n, s in S.items():
        L, k, _ = quantities(s[3], s[4][0])
        q[n] = (k, s[3], tail.conditions(k, s[3]), abs(s[4][0, 0]) ** 2 / L)
    W, N, GT, low = float(OPT.get("width", 3)), int(OPT.get("points", 12)), float(OPT.get("g", 10)), np.inf
    lo, hi = q[n0][2][0] - 1, q[n1][2][0] + 1
    sz = lambda p: np.interp(p, [q[n][2][0] for n in q], [q[n][2][1] for n in q])
    ra = lambda p: np.interp(p, [q[n][2][0] for n in q], [q[n][3] for n in q])
    cs = [(lo, -W), (hi, -W), (hi, W), (lo, W), (lo, -W)]
    P = []
    for (p0, w0), (p1, w1) in zip(cs, cs[1:]):
        c = int(np.ceil(N * max(abs(p1 - p0) / 2, abs(w1 - w0) / 6)))
        P += [(p0 + (p1 - p0) * i / c, w0 + (w1 - w0) * i / c) for i in range(c)]
    P.append(P[0])
    _, _, a, _, Y, Z = S[n0]
    cur = dict(a=4 * float(OPT.get("r", 0.8)) * quantities(S[n0][3], Y[0])[2], g=None, z=np.array(q[n0][:2]))
    J = J or order(cur["a"], S[n0][3], 12)
    Y, Z = (fit(revar(F, a, cur["a"], J), M, J) for F in (Y, Z))
    cur.update(Y=Y, Z=Z)

    def at(p, r, a=None):
        """g at a point of the plane.  The map keeps |g| near --g (10), far above the bounded part of Y_J (1e-3),
        which changes g by a factor without zeros"""
        z = fsolve(lambda z: tail.conditions(*z) - [p, sz(p) + r], cur["z"])
        k, w = map(float, z)
        A = np.sqrt(ra(p) * law.power(k)) * w
        Y, Z = cur["Y"] * (A / abs(cur["Y"][0, 0])), cur["Z"]
        b = a or cur["a"] * (
            1 if cur["g"] is None else float(np.clip((GT / abs(cur["g"])) ** (1 / (J + 1)), 0.93, 1.07))
        )
        Y, Z = (fit(revar(F, cur["a"], b, J), M, J) for F in (Y, Z))
        f = f"{out}/loop{n0}"
        write(f + ".in", M, J, b, w, Y, Z)
        t = subprocess.run(
            [
                "nice",
                "-n",
                "10",
                EXE,
                f + ".in",
                f + ".out",
                "0",
                "1",
                OPT.get("threads", "1"),
                "40",
                OPT.get("tol", "1e-20"),
            ],
            capture_output=True,
            text=True,
        )
        if t.returncode:
            return None
        _, _, _, _, Y, Z = read(f + ".out")
        cur.update(
            a=b,
            Y=Y,
            Z=Z,
            z=z,
            g=[complex(*map(float, x.split()[1:])) for x in t.stdout.splitlines() if x.startswith("g ")][-1],
        )
        return cur["g"]

    for j in range(1, 9):
        at(q[n0][2][0] - min(j, 4) / 4, -W * min(j, 4) / 4)
    a0 = cur["a"]
    tot, big, last, todo, i = 0.0, 0.0, P[0], [(x, 0) for x in P[1:]], 0

    def turn(g1):
        return cmath.phase(g1 / cur["old"]) if g1 is not None else 9.0

    while todo:
        (p, r), depth = todo[0]
        keep = dict(cur)
        cur["old"] = keep["g"]
        d = turn(at(p, r))
        if abs(d) > 0.9 and depth < 5:
            cur.clear()
            cur.update(keep)
            todo[0] = ((p, r), depth + 1)
            todo.insert(0, (((last[0] + p) / 2, (last[1] + r) / 2), depth + 1))
            continue
        if abs(d) > 3:
            sys.exit("a held solve failed")
        todo.pop(0)
        tot += d
        big = max(big, abs(d))
        last = (p, r)
        i += 1
        low = min(low, abs(cur["g"]))
        print(
            f"  {i:3d}  phase {p:+.3f}  size {r:+.2f}  omega {cur['z'][1]:.5f}  |g| {abs(cur['g']):.3e}  step {d:+.3f}",
            flush=True,
        )
    while cur["a"] != a0:
        cur["old"] = cur["g"]
        d = turn(
            at(*last, a=cur["a"] * float(np.clip(a0 / cur["a"], 0.97, 1.03)) if abs(a0 / cur["a"] - 1) > 0.03 else a0)
        )
        tot += d
        big = max(big, abs(d))
    with open(f"{HERE}/data/ladder_law_count.csv", "a") as f:
        f.write(f"{n0},{n1},{M},{J},{tot / 2 / np.pi:.4f},{big:.2f},{low:.1e},{i}\n")
    print(
        f"solutions {n0} to {n1}: winding number of g {tot / 2 / np.pi:+.4f} (J {J}, largest step of the argument "
        f"{big:.2f}, smallest |g| {low:.1e}), {n1 - n0 + 1} known zeros inside"
    )
    if round(tot / 2 / np.pi) != n0 - n1 - 1:
        sys.exit("the count differs from the known solutions: at this M a zero may lie outside its cell")


if __name__ == "__main__":
    np.seterr(all="ignore")
    v = [a for a in sys.argv[1:] if not a.startswith("--")]
    if (
        v[:1]
        and v[0] in ("seed", "walk", "jump", "leap", "ladder", "verify", "again", "growth", "count", "noise")
        and not (EXE and os.path.exists(EXE))
    ):
        sys.exit("give the solver as --exe=FILE; ladder_n.py says how to build it")
    if v[:1] == ["seed"]:
        seed(v[1], v[2], int(v[3]), int(v[4]), [int(q) for q in v[5:]] or range(1, 8))
    elif v[:1] == ["again"]:
        again(v[1], int(v[2]), int(v[3]), int(v[4]), v[5])
    elif v[:1] == ["walk"]:
        walk(v[1], *map(int, v[2:5]))
    elif v[:1] == ["jump"]:
        jump(v[1], *map(int, v[2:5]))
    elif v[:1] == ["leap"]:
        leap(v[1], *map(int, v[2:4]))
    elif v == ["numbers"]:
        sys.exit(numbers() > 0)
    elif v[:1] == ["ladder"]:
        ladder(v[1], int(v[2]), v[3], int(v[4]))
    elif v[:1] == ["rungs"]:
        rungs(v[1:])
    elif v[:1] == ["jerror"]:
        jerror()
    elif v[:1] == ["growth"]:
        growth(v[1], list(map(int, v[2].split(","))), int(v[3]), list(map(float, v[4].split(","))))
    elif v[:1] == ["solutions"]:
        solutions(v[1:])
    elif v[:1] == ["verify"]:
        [verify(v[1], int(n)) for n in v[2:]]
    elif v[:1] == ["residual"]:
        residual(v[1])
    elif v[:1] == ["count"]:
        count(v[1], *map(int, v[2:6]))
    elif v[:1] == ["noise"]:
        noise(*v[1:3])
    elif v[:1] == ["words"]:
        words(v[1], v[2], v[3], os.path.abspath(v[4]), os.path.abspath(v[5]))
    elif v[:1] == ["polish"]:
        polish(v[1], ["_" + t if t != "best" else "" for t in v[2].split(",")], [int(x) for x in v[3:]])
    elif v[:1] == ["times"]:
        times(v[1:])
    elif v[:1] == ["floor"]:
        sys.exit(floor(v[1:]))
    elif v[:1] == ["high"]:
        sys.exit(high(v[1], v[2:]))
    elif v[:1] == ["compare"]:
        compare(*v[1:3])
    elif v[:1] == ["table"]:
        table(v[1])
    else:
        print(__doc__)
