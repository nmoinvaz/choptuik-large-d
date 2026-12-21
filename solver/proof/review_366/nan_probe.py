#!/usr/bin/env python3
"""Issue #366 review (proof/B8_arc_review.md): a probe for non-finite balls in one arc-mode closure test.

Every bound of b8m_bounds.py and b8_alg.py passes through their up() and lo(). This wraps both so that each call
counts its argument and records any non-finite ball (the python-flint 0.9.0 pitfall: arb(0, r)**k is NaN), then
runs known(), kernel_consts() and improve() at the h of a b8m_scan.py row. A NaN in a kernel cell would otherwise be
dropped without notice by the comparisons `g > gN[reg]`. Exit 1 if any non-finite ball was seen.

    python3 nan_probe.py --log=FILE --L0=14 [--outer=arc] [--mutate=nan]   (from solver/proof/review_366)
    mutation nan: the 1000th up()/lo() call inside kernel_consts (a radial cell of region N) returns NaN; the probe must
    report it (exit 1), and the printed gains show whether kernel_consts noticed.
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = sys.argv[:1]                    # b8m_bounds reads its options from argv: run it unmutated

from flint import arb  # noqa: E402
import b8_alg as E  # noqa: E402
import b8m_atoms as AT  # noqa: E402
import b8m_bounds as MB  # noqa: E402

COUNT = {"calls": 0, "bad": []}
_up, _lo = E.up, E.lo


def wrap(f, name):
    def g(x):
        COUNT["calls"] += 1
        v = arb(x)
        if COUNT.get("kernel"):
            COUNT["kcalls"] = COUNT.get("kcalls", 0) + 1
            if OPTS.get("mutate") == "nan" and COUNT["kcalls"] == 1000:
                v = arb("nan")
        if not v.is_finite():
            COUNT["bad"].append((name, str(v)))
        return f(v)
    return g


for mod in (E, MB):
    mod.up, mod.lo = wrap(_up, "up"), wrap(_lo, "lo")


def main():
    L = float(OPTS.get("L0", "14"))
    rec = None
    for line in open(OPTS["log"]):
        r = json.loads(line)
        if r.get("closes") and r["L0"] == L and r.get("outer") == OPTS.get("outer", "arc"):
            rec = r
    at = AT.atoms(4, "2e-6", "2e-6")
    g = MB.Geo(4, repr(L), atoms=at, outer=OPTS.get("outer", "arc"))
    k = MB.known(g)
    COUNT["kernel"] = True
    kc = MB.kernel_consts(g, k)
    COUNT["kernel"] = False
    print("kernel: " + ", ".join(f"{a} {float(v):.10g}" for a, v in kc.items()))
    h = {s: arb(repr(v)) for s, v in rec["hyp"].items()}
    P, _ = MB.improve(g, k, kc, h)
    ok = all(P[s] < h[s] for s in h)
    print(f"ln n0 = {L}, outer = {g.outer}: {COUNT['calls']} calls of up()/lo(), non-finite balls: {len(COUNT['bad'])}"
          + (f" (first: {COUNT['bad'][0]})" if COUNT["bad"] else "") + f"; P(h) < h at the logged h: {ok}")
    return 1 if COUNT["bad"] else 0


if __name__ == "__main__":
    sys.exit(main())
