#!/usr/bin/env python3
"""modecount_circle.circle on multisolver (engine "rust": circle_rust, hpkernel.winding_circle) against its Python scan
(engine "py"), on the planted det M of hp/modecount_circle_planted.py (the cases of hp/modecount_moment_planted.py's
synthetic determinant).

    cd hp && python3 circle_check.py [--n0=20] [--mutate=arg]

The check is sized, not bit for bit: the two place the samples with different sines and cosines (multisolver's from
double-double, rounded once; libm's here), and find the zeros with different root finders (Durand and Kerner's
iteration there, modecount_moment.newton_roots here). Both apply the same bisection, alias and verification rules. A
case passes when:
  - the windings differ by at most 1e-9 and both runs are resolved, or neither;
  - both have the same number of points;
  - where both give zeros, each rust zero is within est_py + est_rs of its py match (the n0 / 2 estimates);
  - rust meets modecount_circle_planted.py's criteria: the winding planted to 1e-6, and in the cases with positions
    every zero within its estimate of the planted one, within 1e-4 in one, phys, two, pair, four, five and six, and
    with an estimate below 1e-3 in one, phys, two, pair and four; the alias cases resolved.
The line of each case also gives the share of rust's evaluation points that are py's bit for bit (the det cache of
modecount_circle.py is keyed by them). The two share the planted det; the scans and root finders are each their own.
Control (--mutate=arg, must make the check fail): winding_circle's mutate 1 takes arg det with the opposite sign, which
turns every winding over.
"""
import argparse
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modecount_circle as C  # noqa: E402
import modecount_circle_planted as T  # noqa: E402
import modecount_moment_planted as P  # noqa: E402
from modecount_moment import match  # noqa: E402

POSITIONS = ("one", "phys", "two", "pair", "four", "five", "six")
TIGHT_EST = ("one", "phys", "two", "pair", "four")


def cases(n0):
    """(name, det, c, R, planted winding, planted zeros or None, alias case)"""
    f = P.det_for(list(T.ZEROS))
    out = [(name, f, c, R, w, z, False) for name, c, R, w, z in T.CASES]
    out += [(cm[0], P.det_for(list(T.ZEROS) + cm[5]), cm[1], cm[2], cm[3], cm[4], False) for cm in T.CASES_MANY]
    for side, name, want in ((-1, "in", 2), (1, "out", 0)):
        for fr in (0.3, 0.5, 0.7):
            g = P.det_for(list(T.ZEROS) + T.alias_pair(side, fr, n0))
            out.append((f"alias {name} {fr}", g, T.ALIAS_C, T.ALIAS_R, want, None, True))
    return out


def run(g, c, R, n0, engine, rmutate):
    seen = set()

    def det(lam):
        seen.add((lam.real, lam.imag))
        la, arg, _, _ = g(lam.real, lam.imag)
        return la, arg
    if engine == "py":
        rec = C.circle(det, c, R, math.pi / 4, n0, None, engine="py")
    else:
        rec = C.circle_rust(det, c, R, math.pi / 4, n0, rmutate=rmutate)
    return rec, seen


def judge(name, py, rs, want, zp, alias_case):
    out = []
    if not abs(py["winding"] - rs["winding"]) <= 1e-9:
        out.append(f"winding {py['winding']:+.9f} against {rs['winding']:+.9f}")
    if py["resolved"] != rs["resolved"]:
        out.append(f"resolved {py['resolved']} against {rs['resolved']}")
    if py["points"] != rs["points"]:
        out.append(f"points {py['points']} against {rs['points']}")
    if "zeros" in py and "zeros" in rs:
        zr = [complex(*x) for x in rs["zeros"]]
        zq = match(zr, [complex(*x) for x in py["zeros"]])
        eq = {complex(*x): e for x, e in zip(py["zeros"], py["zeros_est"])}
        for a, b, e in zip(zr, zq, rs["zeros_est"]):
            if not abs(a - b) <= e + eq[b]:
                out.append(f"zero {a:.8f} against {b:.8f}: {abs(a - b):.1e} above the estimates' sum {e + eq[b]:.1e}")
    if not abs(rs["winding"] - want) <= 1e-6:
        out.append(f"rust winding {rs['winding']:+.6f}, planted {want}")
    if alias_case and not rs["resolved"]:
        out.append("rust unresolved")
    if zp is not None:
        if "zeros" not in rs or len(rs["zeros"]) != len(zp):
            out.append("rust gives no positions")
        else:
            got = [complex(*x) for x in rs["zeros"]]
            for g, w, e in zip(got, match(got, zp), rs["zeros_est"]):
                err = abs(g - w)
                if err > max(e, 1e-12):
                    out.append(f"rust position error {err:.1e} above its estimate {e:.1e}")
                if name in POSITIONS and err > 1e-4:
                    out.append(f"rust position error {err:.1e} above 1e-4")
                if name in TIGHT_EST and e > 1e-3:
                    out.append(f"rust estimate {e:.1e} above 1e-3")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n0", type=int, default=T.N0)
    ap.add_argument("--mutate", default="", choices=["", "arg"])
    a = ap.parse_args()
    if C._rust_circle() is None:
        sys.exit("circle_check: this hpkernel has no winding_circle")
    T.N0 = a.n0
    bad = 0
    for name, g, c, R, want, zp, alias_case in cases(a.n0):
        py, sp = run(g, c, R, a.n0, "py", 0)
        rs, sr = run(g, c, R, a.n0, "rust", 1 if a.mutate == "arg" else 0)
        diff = judge(name, py, rs, want, zp, alias_case)
        zline = ""
        if "zeros" in rs and "zeros" in py:
            zr = [complex(*x) for x in rs["zeros"]]
            d = max(abs(x - y) for x, y in zip(zr, match(zr, [complex(*v) for v in py["zeros"]])))
            zline = f", zeros apart by {d:.1e} (estimates {max(rs['zeros_est']):.1e}, {max(py['zeros_est']):.1e})"
        print(f"{name:13s}: winding {py['winding']:+.9f}/{rs['winding']:+.9f}, points {py['points']}/{rs['points']}, "
              f"resolved {py['resolved']}/{rs['resolved']}, evaluations shared {len(sp & sr)}/{len(sr)}{zline}: "
              f"{'within the bounds' if not diff else 'DIFFERS'}", flush=True)
        for x in diff:
            print("    " + x)
        bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case within its bounds" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
