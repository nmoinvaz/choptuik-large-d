"""Check of export_lowD.tau_reject, the rule that admits a matched-determinant root as a value of gamma on the
tau-mapped grid (#1094), and of the link between each root and the state #1072 converged.

    python3 export_lowD_tau_check.py [--raw ROOT]                   every case and link as expected: exit 0
    python3 export_lowD_tau_check.py [--raw ROOT] --mutate=NAME     the rule without one of its tests, or the link read
                                                                    from the wrong state: a case fails, exit 1
NAME is nosign, nopass, noF, nopivot or nogamma (the rule's tests), link, or rootcheck.

The cases are the three stored root records and planted variants of them, one per test of the rule, and the M' 160 run's
root_check.txt as stored, with FAIL for PASS and missing (tau_records on a copy of the files; rootcheck leaves the PASS
in the planted copies). The link: the |F| a
root record (M' 96, 128) carries for its state equals the |F| of that state in #1072's own gamma record
(I1072-dh370/gamma_D3.0444.jsonl), which shows that the roots and #1072's Delta are of the same converged states.
Printed beside them, with no pass rule: #1072's gamma at those M' (the root of the unmatched determinant, whose sign
#1078 found unresolved at this D) against the matched roots, and the local exponent d ln(gamma) / d ln(D - 3) down the
table (uniform gamma at D 3.5 from data/delta_dd_lowD.csv and at D 3.15 from raw I1070-macm3) with either value at
D 3.044375."""
import csv
import json
import math
import os
import shutil
import sys
import tempfile

import export_lowD as E

HERE = os.path.dirname(os.path.abspath(__file__))
GAMMA_315 = ("I1070-macm3", "lowD_gamma_D3.15_M128_r2.jsonl")      # the uniform grid's gamma at D 3.15, M 128 (#1070)
UNMATCHED = ("I1072-dh370", "gamma_D3.0444.jsonl")                  # #1072's gamma (unmatched determinant) and |F|


def jsonl(raw, task, name):
    path = os.path.join(raw, task, name)
    if not os.path.isfile(path):
        sys.exit(f"export_lowD_tau_check: {task}/{name} is missing under {raw}")
    with open(path) as fh:
        return [json.loads(line) for line in fh if line.strip()]


def weakened(orig, skip):
    """orig with one of its tests made to pass (the control for that test's planted case)"""
    def rule(r):
        r = dict(r)
        if skip == "nosign":
            r["n_signchanges"] = 1
        if skip == "nopass":
            r["passed"], r["error"] = True, None
        if skip == "noF":
            r["F_out"] = 0.0
        if skip == "nopivot":
            r.pop("min_pivot_ratio", None)
        if skip == "nogamma":
            r["gamma"] = 1 / r["lam"]
        return orig(r)
    return rule


def root_check_cases(raw, plant):
    """(name, accepted) of tau_records on a copy of the RAW_TAU files whose root_check.txt is as stored, ends in FAIL
    and is missing; plant=False leaves the stored PASS in the last two (the control)"""
    task, name = E.RAW_TAU[-1]
    chk = os.path.join(os.path.dirname(name), "root_check.txt")
    out = []
    for label, how in (("as stored", "copy"), ("FAIL for PASS", "fail"), ("missing", "none")):
        with tempfile.TemporaryDirectory() as tmp:
            for t, n in E.RAW_TAU:
                os.makedirs(os.path.join(tmp, t, os.path.dirname(n)), exist_ok=True)
                shutil.copy(os.path.join(raw, t, n), os.path.join(tmp, t, n))
            dst = os.path.join(tmp, task, chk)
            if how == "copy" or not plant:
                shutil.copy(os.path.join(raw, task, chk), dst)
            elif how == "fail":
                with open(dst, "w") as fh:
                    fh.write("root check: lam 6.331729163701495, gamma 0.1579347401232502: FAIL\n")
            try:
                E.tau_records(tmp)
                out.append((label, True))
            except SystemExit:
                out.append((label, False))
    return out


def main():
    args = sys.argv[1:]
    raw = args[args.index("--raw") + 1] if "--raw" in args else E.RAW_ROOT
    mutate = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    # the stored records are read with the rule as it is; a control weakens it only for the planted cases
    recs = [r for r, _, _ in E.tau_records(raw)]
    rule = E.tau_reject
    if mutate in ("nosign", "nopass", "noF", "nopivot", "nogamma"):
        rule = weakened(rule, mutate)
    r96, r128, r160 = recs
    cases = [(f"stored M' {r['M']} record", r, False) for r in recs]
    cases += [("planted: no sign change", {**r128, "n_signchanges": 0}, True),
              ("planted: two sign changes", {**r128, "n_signchanges": 2}, True),
              ("planted: bracket not passed", {**r128, "passed": False}, True),
              ("planted: error set", {**r128, "error": "no bracket"}, True),
              ("planted: |F| 2e-27", {**r128, "F_out": 2e-27}, True),
              ("planted: no |F|", {**r128, "F_out": None}, True),
              ("planted: pivot ratio 1e-21", {**r128, "min_pivot_ratio": 1e-21}, True),
              ("planted: M' 160 record with pivot ratio 1e-21", {**r160, "min_pivot_ratio": 1e-21}, True),
              ("planted: gamma shifted by 1e-9", {**r160, "gamma": r160["gamma"] + 1e-9}, True),
              ("planted: lam shifted by 1e-9", {**r160, "lam": r160["lam"] + 1e-9}, True)]
    ok = True
    for name, r, want in cases:
        why = rule(r)
        good = (why is not None) == want
        ok &= good
        print(f"{name}: {'rejected: ' + why if why else 'accepted'} (want {'rejected' if want else 'accepted'}) "
              f"{'ok' if good else 'WRONG'}")
    for (label, accepted), want in zip(root_check_cases(raw, mutate != "rootcheck"), (True, False, False)):
        good = accepted == want
        ok &= good
        print(f"planted: root_check.txt {label}: {'accepted' if accepted else 'stopped'} "
              f"(want {'accepted' if want else 'stopped'}) {'ok' if good else 'WRONG'}")
    # the link
    unm = jsonl(raw, *UNMATCHED)
    f72 = {r["state"]: r["F"] for r in unm}
    for r, other in ((r96, r128), (r128, r96)):
        have = f72[(other if mutate == "link" else r)["state"]]
        good = r["F_out"] == have
        ok &= good
        print(f"link, M' {r['M']}: |F| of its state {r['F_out']!r} in the root record, {have!r} in #1072's gamma "
              f"record {'ok' if good else 'WRONG'}")
    # information
    g72 = {r["M"]: r["gamma"] for r in unm}
    for r in (r96, r128):
        print(f"information, M' {r['M']}: matched root gamma {r['gamma']!r}, #1072's unmatched root {g72[r['M']]!r}, "
              f"difference {g72[r['M']] - r['gamma']:+.4e}")
    g315 = jsonl(raw, *GAMMA_315)[0]["gamma"]
    with open(os.path.join(HERE, "data", "delta_dd_lowD.csv")) as fh:
        g35 = next(float(r["gamma"]) for r in csv.DictReader(fh) if r["D"] == "3.5" and r["M"] == "128" and r["gamma"])
    D0 = r160["D"]

    def slope(g1, D1, g2, D2):
        return math.log(g2 / g1) / math.log((D2 - 3) / (D1 - 3))
    print(f"information, local exponent d ln(gamma) / d ln(D - 3): D 3.5 to 3.15 (M 128 uniform) "
          f"{slope(g35, 3.5, g315, 3.15):.4f}; D 3.15 to {D0}: {slope(g315, 3.15, r160['gamma'], D0):.4f} with the "
          f"matched M' 160 root, {slope(g315, 3.15, g72[128], D0):.4f} with #1072's M' 128 value")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
