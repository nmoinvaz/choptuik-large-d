#!/usr/bin/env python3
"""j_rate.py: how the J step of the center series falls with J, from the solves in OUT/walk.jsonl (#1326).

    j_rate.py OUT... [--Ds=12,11.5,11,10.5,10,9.5]     for each D and M with two or more J: the step of each J window, the step
                                                       per unit J at its middle, and the J of one e-fold between neighbouring windows
    j_rate.py --selftest [--mutate=sign]               planted data with a known e-fold length; the mutation flips one step's sign

Two windows of one (D, M) that share their sign give lam = (J2 - J1) / ln(r1 / r2), r = |step| / window width, J1 and J2 the middles.
A window whose step is below 1e-13 is at the rounding of Delta and is not used.  Windows of different M are not mixed.
"""
import json
import math
import sys


def windows(solves):
    """solves: {J: Delta} at one (D, M); returns [(mid, width, step)]"""
    js = sorted(solves)
    return [((a + b) / 2, b - a, solves[b] - solves[a]) for a, b in zip(js, js[1:])]


def efolds(ws):
    out = []
    for (m1, w1, s1), (m2, w2, s2) in zip(ws, ws[1:]):
        if s1 * s2 <= 0 or min(abs(s1), abs(s2)) < 1e-13: continue
        r1, r2 = abs(s1) / w1, abs(s2) / w2
        if r1 <= r2: continue
        out.append((m1, m2, (m2 - m1) / math.log(r1 / r2)))
    return out


def selftest(mutate):
    lam = 60.0
    solves = {J: 5.0 + 1e12 * math.exp(-J / lam) for J in (1800, 1812, 1824, 1836)}
    ws = windows(solves)
    if mutate == "sign": ws[1] = (ws[1][0], ws[1][1], -ws[1][2])
    ef = efolds(ws)
    ok = len(ef) == 2 and all(abs(e[2] - lam) < 1e-2 * lam for e in ef)
    print("selftest", "ok" if ok else "FAILED", [round(e[2], 6) for e in ef])
    return ok


def main(args):
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in args if a.startswith("--"))
    dirs = [a for a in args if not a.startswith("--")]
    if "selftest" in kw: sys.exit(0 if selftest(kw.get("mutate")) else 1)
    Ds = kw.get("Ds", "12,11.5,11,10.5,10,9.5").split(",")
    data = {}
    for d in dirs:
        with open(f"{d}/walk.jsonl") as f:
            for line in f:
                r = json.loads(line)
                for s in r.get("solves", []):
                    data.setdefault((r["D"], s["M"]), {})[s["J"]] = float(s["Delta"])
    for D in Ds:
        for (d, M), solves in sorted(data.items(), key=lambda kv: kv[0][1]):
            if d != D or len(solves) < 2: continue
            ws = windows(solves)
            print(f"D {D} M {M}: " + "  ".join(f"{int(m - w / 2)}-{int(m + w / 2)} {s:+.2e} ({abs(s) / w:.1e}/J)" for m, w, s in ws))
            for m1, m2, lam in efolds(ws): print(f"    e-fold J {lam:.0f} between middles {m1:.0f} and {m2:.0f}")


if __name__ == "__main__": main(sys.argv[1:])
