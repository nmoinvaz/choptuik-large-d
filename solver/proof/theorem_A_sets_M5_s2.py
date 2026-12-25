#!/usr/bin/env python3
"""theorem_A_sets_M.py's M = 5 check for the second echoing solution's zero (proof/A_lemmas_M.md 7.3).

The check, its four inclusions and its mutations are those of theorem_A_sets_M.py at M = 5; this file only names the
second zero's inputs: the box run data/A_M2_box_M5_s2b_1e-16.json (h = 1e-16, w = 1e-24, 1e-25), the covering's ray.json
(h = 1e-16, centre39) and lemma 6a's input, the state-box export of the Krawczyk sub-box (1e-24, 1e-30, 1e-31), both raw
output of I360-dh170/echo_zeros_M5. X_c is the decimal box p(X), X = +-(9e-25, 1e-30, 1e-31) in the chart around p^.

    python3 theorem_A_sets_M5_s2.py --raw=<choptuik-large-d-raw clone> [--mutate=decimal|wide|centre|kbox|six_a] [--selftest]
        decimal  X_b's radius replaced by the exact decimal 1e-16: a null mutation, the check must still HOLD
        wide     X_c's outer half-width 1e-16, the radius of X_b: (2) and (3) must fail
        centre   X_b's centre moved by twice its half-width in A: (2) must fail
        kbox     the decimal half-widths replaced by half of |K|'s upper bounds: (1) must fail
        six_a    X_c's outer half-width 2e-18, wider than the ball: (3) must fail
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import theorem_A_sets_M as T  # noqa: E402
import start_cover_lemmas_M as SL  # noqa: E402

RAWDIR = "RAW/I360-dh170/echo_zeros_M5"
XC_S2 = ("9e-25", "1e-30", "1e-31")
OUTER = {"wide": "1e-16"}


def setup():
    T.CERT[5] = "data/A_M2_box_M5_s2b_1e-16.json"
    SL.RUNS[5] = dict(SL.RUNS[5], ray=f"{RAWDIR}/cov/s3/ray.json", six_a_box=f"{RAWDIR}/h3/export6a_sub24.json")
    T.XC[5] = XC_S2


def verdict(raw, mutate=None, quiet=False):
    T.XC[5] = (OUTER[mutate],) + XC_S2[1:] if mutate in ("wide",) else XC_S2
    return T.verdict(5, raw, "decimal" if mutate == "wide" else mutate, quiet=quiet)


def selftest(raw):
    res = []
    for mut, want in ((None, True), ("decimal", True), ("wide", False), ("centre", False), ("kbox", False),
                      ("six_a", False)):
        ok = verdict(raw, mut, quiet=True)
        res.append(ok == want)
        print(f"  mutation {mut}: holds {ok} (must be {want}): {'ok' if ok == want else 'WRONG'}")
    print(f"SELFTEST (M = 5, second zero): {'PASS' if all(res) else 'FAIL'}")
    return all(res)


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    setup()
    raw = opts.get("raw")
    if "selftest" in opts:
        sys.exit(0 if selftest(raw) else 1)
    sys.exit(0 if verdict(raw, opts.get("mutate")) else 1)


if __name__ == "__main__":
    main()
