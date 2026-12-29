#!/usr/bin/env python3
"""pair_pull.py: how far the two lowest swinging growth rates of a solution are pulled toward each other at finite D (notes/PAIR_PULL.md).

Dots 2, 3, ... of a solution lie on a smooth chain.  The chain run down to dot 1 (a cubic through dots 2 to 6) puts it at the height h above the real axis; its mirror image lies at -h.  The solved pair is
c +- sqrt(-S), S = swing^2 (S < 0: two real rates).  The pull is P = h^2 - S.  The rule: P_k(h) = P_6(h) + t (P_6(h) - P_5(h)), t = (1/6 - 1/k)/(1/5 - 1/6), from the runs of solutions 5 and 6 alone.

    pair_pull.py rates DIR... --csv=pair_pull_rates.csv     the dots used, from the spectra of mode_finite.py (JSON) in the folders
    pair_pull.py knots                                      the rule's stored numbers against the runs of solutions 5 and 6; exit 1 when one is off by more than 5e-4
    pair_pull.py score [--csv=pair_pull.csv] [--mutate=M]    solutions 7 and up against the rule; exit 1 when a run of the test list misses the bar 0.008.
                                                            M = none (no pull), flat (solution 6's curve for all), back (t with the wrong sign),
                                                            number (t = k - 6, the second stored form)
    pair_pull.py meet                                       where h^2 = P_k(h), the D there from the runs' h, and the D where the solved swing^2 is zero
"""
import csv
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la  # noqa: E402

BAR = 0.008
H5 = [.1661, .2140, .2565, .2949, .4374, .5122, .6052, .8224, 1.1116]
P5 = [.0500, .0530, .0563, .0608, .0760, .0715, .0648, .0358, .0036]
H6 = [.1873, .2480, .2856, .3507, .4438, .4958, .5005, .6291, .7701, .8399, .9713, 1.0245, 1.0654, 1.1001]
P6 = [.0525, .0590, .0646, .0750, .0838, .0834, .0829, .0698, .0500, .0380, .0215, .0143, .0088, .0043]
LIST = {(k, D) for k in (7, 8) for D in (127.92, 314.917, 682.33)} | {(k, D) for k in (9, 10) for D in (96.5449, 127.92, 186.746, 314.917, 682.33)}


def interp(x, X, Y):
    if x <= X[0]:
        return Y[0]
    for a, b, p, q in zip(X, X[1:], Y, Y[1:]):
        if x <= b:
            return p + (q - p) * (x - a) / (b - a)
    return Y[-1]


def pull(k, h, mutate=""):
    a, b = interp(h, H5, P5), interp(h, H6, P6)
    t = k - 6 if mutate == "number" else {"flat": 0, "back": -1}.get(mutate, 1) * (1 / 6 - 1 / k) / (1 / 5 - 1 / 6)
    return 0.0 if mutate == "none" else b + t * (b - a)


def lowest(L):
    """the lowest pair (both members as listed), the steady rate, the dots above"""
    L = [z for z in L if z.real > 1.15]
    near = sorted((z for z in L if abs(z.imag) < .02), key=lambda z: -z.real)
    up = sorted((z for z in L if z.imag > .02), key=lambda z: z.real)
    lone = [z for z in up if z.real < 2.35 and z.imag < 1.3]
    if lone:
        p = min(lone, key=lambda z: z.imag)
        return [p, min(L, key=lambda z: abs(z - p.conjugate()))], near[-1].real if near else float("nan"), [z for z in up if z is not p]
    return near[:2], near[2].real, up


def unfold(k, w, up):
    """dots 2, 3, ...: each next one is the listed rate, up to its sign and 2 omega, nearest to where the steps so far, and their change, put it"""
    L = list(up)
    q = [L.pop(0)]
    step, change = L[0] - q[0], 0
    while len(q) < k - 2 and L:
        e, z, u = min(((abs(v - q[-1] - step - change), z, v) for z in L for s in (1, -1) for m in range(3) for v in [z.real + 1j * (s * z.imag + 2 * m * w)]), key=lambda t: t[0])
        if e > .15:
            break
        change = u - q[-1] - step if len(q) > 1 else 0
        step = u - q[-1]
        q.append(u)
        L.remove(z)
    return q


def rates(folders, out):
    rows = []
    for f in sorted(f for d in folders for f in glob.glob(os.path.join(d, "s[5-9]_D*.json"))):
        with open(f) as h:
            j = json.load(h)
        k = int(os.path.basename(f)[1])
        known = max(float(v) for v in j["known"].values())
        try:
            p, steady, up = lowest([complex(z[0], z[1]) for z in j["list"]])
            q = unfold(k, j["omega"], up)
        except IndexError:
            print(f"left out: solution {k}, D {j['D']:g}, ({j['J']}, {j['M']}): no pair and two dots above it, exact rates off by {known:.1e}")
            continue
        if known > .1 or len(q) < 3:
            print(f"left out: solution {k}, D {j['D']:g}, ({j['J']}, {j['M']}): exact rates off by {known:.1e}, {len(q)} dots above the pair")
            continue
        for name, z in [("1", p[0]), ("1'", p[1]), ("steady", complex(steady))] + [(str(i + 2), z) for i, z in enumerate(q[:5])]:
            rows.append([k, f"{j['D']:.10g}", j["J"], j["M"], f"{known:.1e}", name, f"{z.real:.6f}", f"{z.imag:.6f}"])
    rows.sort(key=lambda r: (r[0], -float(r[1]), r[2], r[3]))
    with open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow("solution D J M exact_rates_off dot Re Im".split())
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)")


def runs():
    R = {}
    with open(os.path.join(HERE, "pair_pull_rates.csv")) as h:
        for r in csv.DictReader(h):
            R.setdefault((int(r["solution"]), float(r["D"]), int(r["J"]), int(r["M"]), float(r["exact_rates_off"])), {})[r["dot"]] = complex(float(r["Re"]), float(r["Im"]))
    out = []
    for (k, D, J, M, off), d in sorted(R.items()):
        up = [d[str(i)] for i in range(2, 7) if str(i) in d]
        deg = min(len(up) - 1, 3)
        x = [float(i) for i in range(len(up))]
        c = [la.polyfit(x, part, deg) for part in ([z.real for z in up], [z.imag for z in up])]
        height = abs(sum(float(v) * (-1.0) ** (deg - i) for i, v in enumerate(c[1])))
        swing2 = -(((d["1"] - d["1'"]) / 2) ** 2).real
        out.append(dict(k=k, D=D, J=J, M=M, off=off, h=height, S=swing2, P=height * height - swing2))
    return out


def knots():
    bad = 0
    R = [r for r in runs() if r["k"] < 7]
    for k, H, P in ((5, H5, P5), (6, H6, P6)):
        for h, p in zip(H, P):
            near = [r for r in R if r["k"] == k and abs(r["h"] - h) < 2e-4]
            if not near:
                print(f"solution {k}, h {h:.4f}: from D = infinity, no run here")
                bad += h < 1.1
                continue
            r = min(near, key=lambda r: abs(r["P"] - p))
            miss = abs(r["P"] - p)
            bad += miss > 5e-4
            print(f"solution {k}, h {h:.4f}: stored {p:.4f}, D {r['D']:g} ({r['J']}, {r['M']}) {r['P']:.4f}{'' if miss <= 5e-4 else ' OFF'}")
    print("FAIL" if bad else "PASS")
    return bad


def score(out, mutate):
    rows, bad, n = [], 0, 0
    print("| solution | D | block | exact rates off by | h | pull | rule minus pull | |\n|---|---|---|---|---|---|---|---|")
    for r in runs():
        if r["k"] < 7:
            continue
        miss = pull(r["k"], r["h"], mutate) - r["P"]
        listed = any(r["k"] == k and abs(r["D"] - D) < .01 for k, D in LIST)
        counts = r["off"] <= BAR
        fail = listed and counts and abs(miss) > BAR
        n += listed and counts
        bad += fail
        word = ("test list" if listed else "not on the list") + ("" if counts else ", exact rates too far off") + (", MISS" if abs(miss) > BAR else "")
        print(f"| {r['k']} | {r['D']:g} | ({r['J']}, {r['M']}) | {r['off']:.0e} | {r['h']:.4f} | {r['P']:.4f} | {miss:+.4f} | {word} |")
        rows.append([r["k"], f"{r['D']:.10g}", r["J"], r["M"], f"{r['off']:.1e}", f"{r['h']:.4f}", f"{r['S']:.4f}", f"{r['P']:.4f}", f"{miss:+.4f}", int(listed), int(counts)])
    done = {(r[0], float(r[1])) for r in rows}
    print("on the list, no usable run:", ", ".join(f"{k} at D {D:g}" for k, D in sorted(LIST) if not any(k == a and abs(D - b) < .01 for a, b in done)))
    print(f"{n} runs of the test list, {bad} outside the bar {BAR}: {'FAIL' if bad or not n else 'PASS'}")
    if out:
        with open(out, "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow("solution D J M exact_rates_off h swing_squared pull rule_minus_pull on_test_list counts".split())
            w.writerows(rows)
    return bad or not n


def meet():
    print("| solution | h where h^2 = P | D there, parabola through the three nearest runs | D where the solved swing^2 is zero | nearest runs |\n|---|---|---|---|---|")
    for k in range(5, 9):
        lo, hi = .15, .6
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if mid * mid < (interp(mid, H5, P5) if k == 5 else pull(k, mid)) else (lo, mid)
        best = {}
        for r in runs():
            if r["k"] == k and r["off"] <= .03 and (r["D"] not in best or r["off"] < best[r["D"]]["off"]):
                best[r["D"]] = r
        def cross(key, x):
            near = sorted(best.values(), key=lambda r: abs(r[key] - x))[:3]
            v = [r[key] for r in near]
            D = sum(r["D"] * math.prod((x - s[key]) / (r[key] - s[key]) for s in near if s is not r) for r in near)
            return D, min(v) <= x <= max(v), sorted(near, key=lambda r: r["D"])
        D, inside, near = cross("h", lo)
        solved, bracket, _ = cross("S", 0.0)
        print(f"| {k} | {lo:.4f} | {D:.1f}{'' if inside else ' (extrapolated)'} | {format(solved, '.1f') if bracket else 'no run beyond it'} | " + ", ".join(f"D {r['D']:g} (h {r['h']:.4f})" for r in near) + " |")


def main(a):
    kw = dict(x[2:].split("=", 1) for x in a if x.startswith("--"))
    a = [x for x in a if not x.startswith("--")]
    if not a or a[0] not in ("rates", "knots", "score", "meet") or kw.get("mutate", "flat") not in ("none", "flat", "back", "number"):
        sys.exit(__doc__)
    if a[0] == "rates":
        return rates(a[1:], kw["csv"])
    if a[0] == "knots":
        return 1 if knots() else 0
    if a[0] == "meet":
        return meet()
    return 1 if score(kw.get("csv"), kw.get("mutate", "")) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
