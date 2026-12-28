"""How the wave misses at the light cone, over the two settings of the center, for the echoing solutions at D = infinity.

A solve at a fixed frequency and strength of the center leaves one complex number g, the first coefficient past the end of
the series; it is zero at a solution (notes/LADDER_LAW.md, the count).  The map's axes are the two conditions of
ladder_law_tail.py: the timing in solution numbers, and ln of the size against the solved solutions.

  miss_map.py STATES EXE OUT.csv [--top=5] [--M=13] [--J=44] [--procs=6] [--nx=96] [--ny=48]    the map, from states n1.txt, n2.txt, ...
  miss_map.py check MAP.csv [--mutate=conj|shift]   each solution is the one point its cell circles; exit 1 otherwise"""

import csv
import multiprocessing
import os
import subprocess
import sys
import tempfile

import numpy as np

OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
import ladder_climb as c  # noqa: E402
import ladder_law_tail as tail  # noqa: E402
from scipy.optimize import fsolve  # noqa: E402

TOP, M, J = (int(OPT.get(k, d)) for k, d in (("top", 5), ("M", 13), ("J", 44)))
GROWN = float(OPT.get("grown", 12))
NX, NY, WIDE = int(OPT.get("nx", 96)), int(OPT.get("ny", 48)), 2.4


def known(states):
    q = {}
    for n in range(1, TOP + 1):
        s = c.read(f"{states}/n{n}.txt")
        L, k, _ = c.quantities(s[3], s[4][0])
        q[n] = (k, s[3], tail.conditions(k, s[3]), abs(s[4][0, 0]) ** 2 / L, s)
    return q


def scale(w):
    """the map's a at which the rule of ladder_climb.py puts |g| near e^GROWN at frequency w: smooth over the plane, and large
    against the bounded part of the last coefficient"""
    return float(c.law.brentq(lambda a: c.nominal(a, w, J) - GROWN, 1e-3, 1.0))


def column(job):
    """g up and down one column of the map, each solve started from the last"""
    states, exe, x = job
    q = known(states)
    P = [q[n][2][0] for n in q]
    turn = np.interp(x, list(q), P) + 2 * (min(x - 1, 0) + max(x - TOP, 0))
    size, ratio = (np.interp(x, list(q), v) for v in ([q[n][2][1] for n in q], [q[n][3] for n in q]))
    near = min(q, key=lambda n: abs(n - x))
    _, _, a, w0, Y0, Z0 = q[near][4]
    out = []
    with tempfile.TemporaryDirectory() as d:
        for way in (1, -1):
            Y, Z, b, z = Y0, Z0, a, np.array(q[near][:2])
            b = scale(z[1])
            Y, Z = (c.fit(c.revar(c.extend(F, J), a, b, J), M, J) for F in (Y, Z))
            for i in range(NY // 2 + 1):
                if way < 0 and i == 0:
                    continue
                r = way * WIDE * i / (NY // 2)
                z = fsolve(lambda z: tail.conditions(*z) - [turn, size + r], z)
                k, w = map(float, z)
                A = np.sqrt(ratio * c.law.power(k)) * w
                Y, Z = (c.fit(c.revar(F, b, scale(w), J), M, J) for F in (Y, Z))
                b = scale(w)
                c.write(f"{d}/p.in", M, J, b, w, Y * (A / abs(Y[0, 0])), Z)
                for num in ("dd", "fixed"):
                    e = dict(os.environ, LADDER_NUM=num)
                    t = subprocess.run([exe, f"{d}/p.in", f"{d}/p.out", "0", "1", "1", "30", "1e-10"], capture_output=True, text=True, env=e)
                    if not t.returncode:
                        break
                if t.returncode:
                    out.append((x, r, w, A, float("nan"), float("nan")))
                    break
                _, _, _, _, Y, Z = c.read(f"{d}/p.out")
                g = [l.split()[1:] for l in t.stdout.splitlines() if l.startswith("g ")][-1]
                out.append((x, r, w, A, float(g[0]), float(g[1])))
    return out


def circled(path, bad=None):
    rows = [tuple(map(float, r.values())) for r in csv.DictReader(open(path))]
    xs, rs = (sorted({round(r[i], 6) for r in rows}) for i in (0, 1))
    G = {(round(r[0], 6), round(r[1], 6)): complex(r[4], -r[5] if bad == "conj" and r[0] > 2.5 else r[5]) for r in rows}
    found = []
    for x0, x1 in zip(xs, xs[1:]):
        for r0, r1 in zip(rs, rs[1:]):
            p = [G.get(k, complex("nan")) for k in ((x0, r0), (x1, r0), (x1, r1), (x0, r1), (x0, r0))]
            if any(v != v or v == 0 for v in p):
                continue
            n = sum(np.angle(b / a) for a, b in zip(p, p[1:])) / (2 * np.pi)
            if abs(n) > 0.5:
                found.append(((x0 + x1) / 2 + (0.5 if bad == "shift" else 0), (r0 + r1) / 2, round(n)))
    return xs, rs, G, found


if __name__ == "__main__":
    if ARGS[0] == "check":
        xs, rs, G, found = circled(ARGS[1], OPT.get("mutate"))
        for f in found:
            print("all timings meet near number %.2f, size %+.2f, turning %+d" % f)
        top = int(xs[-1])
        ok = len(found) == top and len({f[2] for f in found}) == 1
        ok = ok and all(abs(f[0] - n) < xs[1] - xs[0] and abs(f[1]) < 2 * (rs[1] - rs[0]) for n, f in zip(range(1, top + 1), sorted(found)))
        print(f"{'ok' if ok else 'FAIL'}: {len(found)} meeting points for solutions 1 to {top}, {sum(g != g for g in G.values())} solves failed of {len(G)}")
        sys.exit(int(not ok))
    states, exe, dst = ARGS
    X = [round(0.5 + TOP * i / NX, 6) for i in range(NX + 1)]
    with multiprocessing.get_context("fork").Pool(int(OPT.get("procs", 6))) as pool:
        rows = [r for col in pool.imap(column, [(states, exe, x) for x in X]) for r in col]
    with open(dst, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(["number", "ln_size", "omega", "A", "g_re", "g_im"])
        o.writerows([f"{x:.6f}", f"{r:.6f}", f"{w:.8f}", f"{A:.8f}", f"{g:.6e}", f"{h:.6e}"] for x, r, w, A, g, h in sorted(rows))
    print(f"{len(rows)} points, {sum(r[4] != r[4] for r in rows)} failed")
