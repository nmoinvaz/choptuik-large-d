#!/usr/bin/env python3
"""Which law does Delta follow as D goes to 3, and where does it end? (#1195, #1328)  notes/LOW_D_LIMIT.md 5.2

    python3 solver/rt/rt_near3.py fit [-o solver/rt/data/rt_near3.csv] [--above=1:3.00084] [--values=CSV] [--mutate=noise]
    python3 solver/rt/rt_near3.py forecast [--at=1:3.0005,2:3.0003]
    python3 solver/rt/rt_near3.py held --above=1:3.00084 [--mutate=shift]
    python3 solver/rt/rt_near3.py planted [--mutate=shift]
    python3 solver/rt/rt_near3.py plot [--out=solver/rt/rt_near3.svg]     Delta against D - 3 for both solutions, and the table it draws

With s = sqrt(D - 3), a law is a list of functions of s. For n = 5 to 10 its first n functions are put through n solved points and must
predict a point they do not contain: the lowest one, from the n points above it. The miss is the test, and no error of the points enters it
(they are good to 1e-13 and better). Then the law through the lowest n points gives Delta at s = 0.

A law's score is the geometric mean of its misses at n = 7, 8, 9, since a single miss can be small by a change of sign. A law is kept when
its score is within KEEP times the best one's. The range of the kept laws' limits at n = 7, 8, 9 is a spread over laws and points, not
an error bar.

The first solution's points below D 3.000009 are left out (LOWEST; --down_to=1:3 takes them in): with them every law misses by 7e-4 and
puts Delta at s = 0 beyond 1e10 in size. They are in notes/RT_LOW_END.md, and plot draws them.

fit --above leaves out a solution's points below a D. held puts the laws through the points above a D only, forecasts every solved point below it, and says which lie in the kept laws' range
widened by WIDE. It exits 1 when the nearest one does not (--mutate=shift moves the solved values by 1e-6 and must fail).

planted runs the same code on made values at the same D, with known limits, and exits 1 unless
  A  analytic in s:            the powers of s score best and every kept law's limit is right to 1e-3
  B  with terms s^k ln s:      a law with a logarithm scores best, the powers of s are not kept, the kept range widened by WIDE holds the truth
  C  in powers of s^0.62:      the powers of s are not kept, the kept range widened by WIDE holds the truth
--mutate=shift moves the truth's limit by 0.2 and must fail. fit runs planted first. --mutate=noise adds 1e-6 of alternating sign to the points
before the fit; fit must then exit 1, as it does when no law's score is below 1e-6 for either solution. A law's limit settles when it moves less from n = 8 to 9 than from 7 to 8; fit says how many kept laws do.
"""
import csv
import os
import sys

from mpmath import cos, exp, lu_solve, log, matrix, mp, mpf, sqrt

HERE = os.path.dirname(os.path.abspath(__file__))
KEEP, WIDE = 30, 3
NS = (5, 6, 7, 8, 9, 10)
LOWEST = {"1": "3.000009", "2": "3"}


def term(k, j=0):
    return lambda s: s ** k * log(s) ** j


def triangle(n):
    out, k = [(0, 0)], 1
    while len(out) < n:
        out += [(k, j) for j in range(k, -1, -1)]
        k += 1
    return [term(*p) for p in out[:n]]


def pairs(a):
    """1, s, s^a, s^2, s^(1+a), ..."""
    return lambda n: ([term(0)] + [f for k in range(1, n) for f in (term(k), term(k - 1 + mpf(a)))])[:n]


def powers(a):
    return lambda n: [term(mpf(a) * k) for k in range(n)]


LAWS = {
    "powers of D - 3": powers("2"),
    "powers of s": powers("1"),
    "powers of s^0.9": powers("0.9"),
    "powers of s^0.8": powers("0.8"),
    "powers of s^0.7": powers("0.7"),
    "powers of s^0.6": powers("0.6"),
    "powers of s^0.5": powers("0.5"),
    "s^k and s^(k + 1/4)": pairs("1.25"),
    "s^k and s^(k + 1/2)": pairs("1.5"),
    "powers of s, one s ln s": lambda n: [term(0), term(1, 1), term(1)] + [term(k) for k in range(2, n - 1)],
    "s^k and s^k ln s": lambda n: ([term(0)] + [f for k in range(1, n) for f in (term(k), term(k, 1))])[:n],
    "s^k (ln s)^j, j <= k": triangle,
}


def points(path, sol):
    best = {}
    for r in csv.DictReader(open(path, newline="")):
        if r["solution"] == sol:
            # by D and not by D_solved: solves of one point at two M can differ in D_solved's last digits
            D, v = r["D"], (int(r["M"]), mpf(r["Delta"]), mpf(r["D_solved"]))
            if D not in best or v[0] > best[D][0]:
                best[D] = v
    return sorted((sqrt(v[2] - 3), v[1]) for v in best.values())


def through(P, fs):
    """the coefficients of the law through the points, each function scaled to its size at the highest one"""
    top = P[-1][0]
    scale = [f(top) for f in fs]
    A = matrix(len(P), len(fs))
    for i, (s, _) in enumerate(P):
        for j, f in enumerate(fs):
            A[i, j] = f(s) / scale[j]
    c = lu_solve(A, matrix([d for _, d in P]))
    return lambda s: sum(c[j] * f(s) / scale[j] for j, f in enumerate(fs)), c[0]


def study(P):
    """{law: ([miss at each n], [limit at each n], score)}, and the laws kept"""
    out = {}
    for name, law in LAWS.items():
        miss, lim = [], []
        for n in NS:
            miss.append(through(P[1:n + 1], law(n))[0](P[0][0]) - P[0][1])
            lim.append(through(P[:n], law(n))[1])
        i = NS.index(7)
        out[name] = miss, lim, exp(sum(log(abs(m)) for m in miss[i:i + 3]) / 3)
    best = min(v[2] for v in out.values())
    return out, [k for k, v in out.items() if v[2] <= KEEP * best]


def limits(res, kept):
    i = NS.index(7)
    v = [x for k in kept for x in res[k][1][i:i + 3]]
    return min(v), max(v)


def planted(mutate, P):
    S = [s for s, _ in P]
    off = mpf("0.2") if mutate == "shift" else 0
    truths = [("A", mpf(2), lambda s: 2 + exp(-3 * s) - 1 + s / (1 + 4 * s)),
              ("B", mpf("2.3"), lambda s: mpf("2.3") + 3 * s * log(s) * exp(-2 * s) + 5 * s + 4 * s ** 2 * cos(3 * s)),
              ("C", mpf("2.4"), lambda s: mpf("2.4") - 3 * s ** mpf("0.62") + 9 * s ** mpf("1.24") - 4 * s ** mpf("1.86") * exp(-s))]
    ok = True
    for name, truth, f in truths:
        res, kept = study([(s, f(s)) for s in S])
        lo, hi = limits(res, kept)
        best = min(res, key=lambda k: res[k][2])
        half = (hi - lo) / 2
        inside = abs(truth + off - (lo + hi) / 2) <= WIDE * max(half, mpf("1e-3") if name == "A" else 0)
        good = inside and (best == "powers of s" if name == "A" else "powers of s" not in kept and (name == "C" or "ln" in best))
        ok &= good
        print(f"planted {name}: truth {mp.nstr(truth + off, 5)}, best law '{best}', kept {len(kept)}, limits {mp.nstr(lo, 7)} to {mp.nstr(hi, 7)}: {'ok' if good else 'FAIL'}")
    return ok


def plot(path, dest):
    """both solutions against D - 3 on a log axis, with the published values and the published fit Delta = 3.88 (D - 3)^0.15 of arXiv:2602.10185, Eq. (110)"""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker
    rows = {}
    for r in csv.DictReader(open(path, newline="")):
        k, M = (r["solution"], float(r["D_solved"]) - 3), int(r["M"])
        if M >= 48 and k[1] < 0.5 and M > rows.get(k, (0, 0))[0]:
            rows[k] = M, float(r["Delta"])
    sizes = [(192, "circle", SERIES[0]), (128, "square", SERIES[1]), (96, "diamond", SERIES[2]), (0, "triangle", SERIES[3])]
    svg, x0, w, h = Svg(860), 78, 700, 250
    y = caption(svg, 16, 26, "The echo period as D goes to 3", "Reiterer and Trubowitz's equations. The color says how many points in t the solve had.")
    legend(svg, x0 + w, y - 4, [(t, c) for t, (_, _, c) in zip(("192 or more", "128 points", "96 points", "48 or 64"), sizes)])
    y += 16
    for sol, name, lo, hi in (("1", "first solution", 1.8, 3.4), ("2", "second solution", 6.6, 9.4)):
        xm, ym = axes(svg, x0, y, w, h, (4e-6, 0.5, "log"), (lo, hi), "D - 3" if sol == "2" else f"D - 3 ({name})", f"echo period, {name}", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
        P = sorted((x, d, M) for (k, x), (M, d) in rows.items() if k == sol)
        svg.add(f'<path d="M{" L".join(f"{xm(x):.1f},{ym(d):.1f}" for x, d, _ in P)}" fill="none" stroke="{INK_SOFT}" stroke-width="1.2"/>')
        last = -99, 0
        for x, d, M in P:
            if abs(xm(x) - last[0]) + abs(ym(d) - last[1]) >= 6:
                shape, color = next((s, c) for m, s, c in sizes if M >= m)
                marker(svg, shape, xm(x), ym(d), color, f"D {3 + x:.10g}: {d:.10f}, {M} points")
                last = xm(x), ym(d)
        if sol == "1":
            low = min(P, key=lambda p: p[1])
            fit = [(10 ** (-2 + 0.05 * i), 3.88 * 10 ** (0.15 * (-2 + 0.05 * i))) for i in range(34)]
            fit = [(a, b) for a, b in fit if lo <= b <= hi and a <= 0.35]
            svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in fit)}" fill="none" stroke="{INK}" stroke-width="1.5" stroke-dasharray="5 4"/>')
            svg.text(xm(0.27), ym(3.2), "published fit, 3.88 (D - 3)^0.15", 11, INK, "end")
            X, Y = xm(0.02), ym(2.083)
            svg.line(X, ym(2.083 - 0.024), X, ym(2.083 + 0.024), INK, 1.5)
            svg.add(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="7" fill="none" stroke="{INK}" stroke-width="1.5"><title>Bland 2007, D 3.02: 2.083 +- 0.024</title></circle>')
            svg.text(X + 12, Y + 14, "Bland 2007", 11, INK, "start")
            callout(svg, xm(low[0]), ym(low[1]), f"lowest: {low[1]:.4f} at D {3 + low[0]:.6g}", -30, -46)
        y += h + 74
    out = footnote(svg, ["solver/rt/data/rt_values.csv"], host_specs(), ["below D 3.0007 the first solution has 128 points, checked at 192 where the color says so"], y - 20, "https://github.com/nmoinvaz/choptuik-large-d")
    with open(dest, "w") as f:
        f.write(svg.finish(out))
    for sol in "12":
        P = sorted((x, d, M) for (k, x), (M, d) in rows.items() if k == sol)
        print(f"solution {sol}: {len(P)} points, D {3 + P[0][0]:.10g} ({P[0][1]:.8f}, {P[0][2]} points) to {3 + P[-1][0]:.6g}; lowest Delta {min(p[1] for p in P):.6f}")
    return 0


def main(argv):
    mp.dps = 50
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--"))
    path = o.get("values", os.path.join(HERE, "data", "rt_values.csv"))
    if "down_to" in o:
        LOWEST.update([o["down_to"].split(":")])
    P = {k: [p for p in points(path, k) if 3 + p[0] ** 2 > mpf(LOWEST[k])] for k in "12"}
    cmd = next((a for a in argv if not a.startswith("-")), "")
    if cmd == "plot":
        return plot(path, o.get("out", os.path.join(HERE, "rt_near3.svg")))
    if cmd == "planted":
        return 0 if all([planted(o.get("mutate"), P[k]) for k in "12"]) else 1
    if cmd == "forecast":
        for item in o.get("at", "1:3.0005,2:3.0003").split(","):
            sol, D = item.split(":")
            res, kept = study(P[sol])
            v = sorted((through(P[sol][:9], LAWS[k](9))[0](sqrt(mpf(D) - 3)), k) for k in kept)
            print(f"solution {sol}, D {D}, from the 9 points down to D {mp.nstr(3 + P[sol][0][0] ** 2, 12)}: {mp.nstr(v[0][0], 12)} ({v[0][1]}) to {mp.nstr(v[-1][0], 12)} ({v[-1][1]})")
        return 0
    if cmd == "held":
        sol, cut = o["above"].split(":")
        high, low = [p for p in P[sol] if 3 + p[0] ** 2 > mpf(cut)], [p for p in P[sol] if 3 + p[0] ** 2 <= mpf(cut)]
        res, kept = study(high)
        held = []
        for s, d in reversed(low):
            d += mpf("1e-6") if o.get("mutate") == "shift" else 0
            v = sorted(through(high[:9], LAWS[k](9))[0](s) for k in kept)
            half = (v[-1] - v[0]) / 2
            held.append(abs(d - (v[0] + v[-1]) / 2) <= WIDE * half)
            print(f"D {mp.nstr(3 + s * s, 11)}: solved {mp.nstr(d, 13)}, forecast {mp.nstr(v[0], 13)} to {mp.nstr(v[-1], 13)}, "
                  f"solved - middle {mp.nstr((d - (v[0] + v[-1]) / 2) / half, 3)} half-widths")
        print(f"held: {sum(held)} of {len(held)} within {WIDE} half-widths, from {len(high)} points above D {cut}")
        return 0 if held and held[0] else 1
    if cmd != "fit":
        sys.exit(__doc__)
    if "above" in o:
        sol, cut = o["above"].split(":")
        P[sol] = [p for p in P[sol] if 3 + p[0] ** 2 > mpf(cut)]
    if not all([planted(None, P[k]) for k in "12"]):
        return 1
    rows, bad = [], 0
    for sol in "12":
        Q = [(s, d + (mpf("1e-6") * (-1) ** i if o.get("mutate") == "noise" else 0)) for i, (s, d) in enumerate(P[sol])]
        res, kept = study(Q)
        lo, hi = limits(res, kept)
        print(f"\nsolution {sol}: lowest points D {', '.join(mp.nstr(3 + s * s, 10) for s, _ in Q[:3])}; miss at n = 7, 8, 9, then the limits")
        for k, (miss, lim, score) in sorted(res.items(), key=lambda t: t[1][2]):
            i = NS.index(7)
            print(f"  {k:26s} {'kept' if k in kept else '    '}  " + "  ".join(f"{mp.nstr(m, 2):>8s}" for m in miss[i:i + 3]) + "   " + " ".join(f"{mp.nstr(v, 5):>7s}" for v in lim[i:i + 3]))
            rows += [dict(solution=sol, law=k, points=n, lowest_D=mp.nstr(3 + Q[0][0] ** 2, 13), miss=mp.nstr(m, 3), limit=mp.nstr(v, 8), kept=int(k in kept))
                     for n, m, v in zip(NS, miss, lim)]
        told = res["powers of s"][2] > KEEP * min(v[2] for v in res.values())
        bad += min(v[2] for v in res.values()) > mpf("1e-6")
        i = NS.index(7)
        settle = sum(abs(res[k][1][i + 2] - res[k][1][i + 1]) < abs(res[k][1][i + 1] - res[k][1][i]) for k in kept)
        print(f"  kept laws end at {mp.nstr(lo, 5)} to {mp.nstr(hi, 5)}, the limits of {settle} of {len(kept)} settle; powers of s {'ruled out as they stand' if told else 'not told apart from the best law'}")
    out = argv[argv.index("-o") + 1] if "-o" in argv else None
    if out and not o.get("mutate"):
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows in {out}")
    if bad == 2:
        print("fit: FAIL, no law follows either solution's points to 1e-6")
    return 1 if bad == 2 else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
