"""
Branch or spurious: the classifier of #1232 (criteria.md A19, I1232-dh370).

A converged state of the complexified system at N is on the branch of the real solution when its Delta changes by at most
1e-3 from N to N2, spurious when by 1e-2 or more, undecided between. A refinement that did not reach the floor rule
(max|F| < 1e-6) is unconverged and is not classified. The real branch moves by about 1e-4 from N 32 to 48 at D 5 (9.3e-5),
the roots the descents land on by 1e-2 and more (2.5e-2).

usage: classify.py REFINE.jsonl [--state NAME] [--mutate invert]    last matching record of a refine_c.jsonl (all if no --state)
       classify.py --selftest    the controls of A19 on the stored numbers, and the mutation (the test on 1/|change|) that must fail them
"""
import argparse, json, sys

BRANCH, SPURIOUS, TOL = 1e-3, 1e-2, 1e-6


def classify(change, maxF, status="floor", mutate=None):
    if status != "floor" or maxF >= TOL:
        return "unconverged"
    c = 1 / abs(change) if mutate == "invert" else abs(change)     # the control: the test on the reciprocal must fail
    if c <= BRANCH:
        return "branch"
    return "spurious" if c >= SPURIOUS else "undecided"


def of_record(r, mutate=None):
    ch = complex(r["change_re"], r["change_im"])
    return abs(ch), classify(ch, r["maxF"], r["status"], mutate)


def selftest():
    # the controls: real D 5 root (change 9.27e-5, floor) branch; landing root (2.50e-2) spurious; unconverged is not classified
    ctl = [("real D 5", 9.27e-5, 2.9e-15, "floor", "branch"), ("landing 1", 2.52e-2, 2.8e-15, "floor", "spurious"),
           ("between", 3e-3, 1e-12, "floor", "undecided"), ("maxit", 2.4e-2, 3.5e-3, "maxit", "unconverged")]
    bad = [f"{n}: {classify(c, f, s)} not {w}" for n, c, f, s, w in ctl if classify(c, f, s) != w]
    if all(classify(c, f, s, "invert") == w for n, c, f, s, w in ctl):
        bad.append("mutation invert passes every control")
    print("SELFTEST", "FAIL: " + "; ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jsonl", nargs="?")
    ap.add_argument("--state")
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    for line in open(a.jsonl):
        r = json.loads(line)
        if a.state and r["state"] != a.state:
            continue
        c, k = of_record(r, a.mutate)
        print(f"{r['state']}  D = {r['D_re']:g}{r['D_im']:+g}i  N {r['N']} -> {r['N2']}  {r['status']}  max|F| {r['maxF']:.2e}  "
              f"|change| {c:.3e}  Delta_N2 = {r['Delta_N2_re']:.9f}{r['Delta_N2_im']:+.9f}i  formula diff N2 {r['diff_N2_re']:+.2e}{r['diff_N2_im']:+.2e}i  N {r['Delta_N_re'] - float(r['Delta_f_re']):+.2e}{r['Delta_N_im'] - float(r['Delta_f_im']):+.2e}i  {k.upper()}")


if __name__ == "__main__":
    main()
