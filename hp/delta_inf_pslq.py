#!/usr/bin/env python3
"""#1208: integer-relation search (PSLQ) for a closed form of Delta_inf, the ladder fit's value (hp/data/ladder_fit_real.json,
README's Delta_inf = 1.643893745125357513722869 +- 5.9e-24), over a basis of standard constants.

For a target T known to d digits and a vector (T, 1, b_1, .., b_j) of m = j + 2 numbers, the (2H)^m integer vectors of
height H spread their sums over about m H |x|, so random reals admit a relation within the bar once (2H)^m exceeds 10^d: a
search is meaningful only below H = 10^(d / m) / 2. Each search runs mpmath.pslq at that vector with maxcoeff
H(m) = 10^(d / m) / 20 (one decade under the random level; the random control fixed this level, after a first run at
10^(d / (m - 1) - 1) gave a relation for 40 of 40 random targets) and accepts a relation only if its residual
|sum a_i x_i| is at most sum |a_i| |x_i| * E (E the target's bar). A search that returns nothing excludes, at those digits,
every relation over that vector with coefficients up to H(m): an exclusion at 24 digits, not a proof for the exact number.

Searches: each of the targets (Delta_inf, omega_inf = 2 pi / Delta_inf, Delta_inf^2, exp Delta_inf, ln Delta_inf) against 1
and every subset of one to three constants of the basis, and against the whole basis at once.
Controls (exit 1 if one does not behave):
  planted  three constants built from the basis with small integers, rounded to the target's digits with noise E, must each
           be found by the subset search that contains their constants;
  random   40 random reals with the same digits must yield no relation in the same searches (the false-positive rate is 0);
  moved    a relation found for a target must disappear when the target moves by 1e4 E.
    python3 hp/delta_inf_pslq.py [--json OUT]
"""
import itertools
import json
import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 60
J = json.load(open(os.path.join(HERE, "data", "ladder_fit_real.json")))
DINF, E = mp.mpf(J["Delta_inf"]), mp.mpf(J["E"])
DIG = float(-mp.log10(E / DINF))                       # digits of the target, about 23.4

BASIS = {"pi": mp.pi, "pi^2": mp.pi ** 2, "ln2": mp.log(2), "ln3": mp.log(3), "zeta3": mp.zeta(3), "euler": mp.euler,
         "Gamma(1/4)": mp.gamma(mp.mpf(1) / 4), "sqrt2": mp.sqrt(2), "sqrt3": mp.sqrt(3), "catalan": mp.catalan}


def targets(d):
    return {"Delta_inf": d, "omega_inf": 2 * mp.pi / d, "Delta_inf^2": d ** 2, "exp(Delta_inf)": mp.exp(d),
            "ln(Delta_inf)": mp.log(d)}


def rounded(x, e, rng):
    """x with a uniform error of at most e, then cut to the digits the bar leaves (as the real target is)"""
    y = x + e * (2 * mp.mpf(rng.random()) - 1)
    return mp.mpf(mp.nstr(y, int(DIG) + 2))


def search(t, e, names):
    """PSLQ on (t, 1, basis[names]); returns the accepted relation (dict) or None"""
    vec = [t, mp.mpf(1)] + [BASIS[n] for n in names]
    m = len(vec)
    hmax = int(10 ** (DIG / m) / 20)
    if hmax < 2:
        return None
    rel = mp.pslq(vec, tol=mp.mpf(10) ** (-DIG + 1), maxcoeff=hmax, maxsteps=10 ** 5)
    if rel is None or rel[0] == 0:
        return None
    res = abs(mp.fsum(a * x for a, x in zip(rel, vec)))
    allowed = mp.fsum(abs(a) * abs(x) for a, x in zip(rel, vec)) * e / abs(t)  # target's relative bar on every term
    if res > allowed + abs(rel[0]) * e:
        return None
    return {"rel": [int(a) for a in rel], "names": ["T", "1"] + list(names), "H": hmax, "residual": mp.nstr(res, 3)}


def subsets():
    keys = list(BASIS)
    for j in (1, 2, 3):
        yield from itertools.combinations(keys, j)
    yield tuple(keys)


def run(tv, e):
    """every search for one target value; the found relations"""
    return [dict(r, basis=s) for s in subsets() if (r := search(tv, e, s))]


def main():
    rng = random.Random(1208)
    out = {"Delta_inf": str(DINF), "E": float(E), "digits": DIG, "basis": list(BASIS), "targets": {}, "controls": {}}
    ok = True
    hs = {m: int(10 ** (DIG / m) / 20) for m in (3, 4, 5, len(BASIS) + 2)}
    print(f"Delta_inf {DINF} +- {mp.nstr(E, 3)}: {DIG:.2f} digits; H(m) by vector size m: {hs}")
    for name, tv in targets(DINF).items():
        found = run(tv, E * abs(tv) / DINF)
        out["targets"][name] = found
        print(f"{name:16} {'no relation' if not found else found}")
        for f in found:                                    # moved: a real relation must not survive a shift of 1e4 E
            moved = search(tv + 10 ** 4 * E * abs(tv) / DINF, E * abs(tv) / DINF, tuple(f["basis"]))
            out["controls"].setdefault("moved", []).append({"target": name, "basis": f["basis"], "survives": bool(moved)})
            if moved:
                ok = False
    plants = {"(3 pi - 2 ln2 + 1)/5": ((3 * mp.pi - 2 * mp.log(2) + 1) / 5, ("pi", "ln2")),
              "(7 zeta3 - 4)/3": ((7 * mp.zeta(3) - 4) / 3, ("zeta3",)),
              "(2 sqrt2 + sqrt3 - euler)/2": ((2 * mp.sqrt(2) + mp.sqrt(3) - mp.euler) / 2, ("sqrt2", "sqrt3", "euler"))}
    for name, (x, need) in plants.items():
        r = search(rounded(x, E, rng), E, need)
        out["controls"].setdefault("planted", []).append({"plant": name, "found": r})
        print(f"planted {name}: {'FOUND ' + str(r['rel']) if r else 'MISSED'}")
        ok &= r is not None
    hits = 0
    for i in range(40):
        x = rounded(mp.mpf(1) + mp.mpf(rng.random()), E, rng)
        hits += bool(run(x, E))
    out["controls"]["random_hits"] = hits
    print(f"random: {hits} of 40 random targets gave a relation (must be 0)")
    ok &= hits == 0
    print("controls:", "PASS" if ok else "FAIL")
    if "--json" in sys.argv:
        json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1, default=str)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
