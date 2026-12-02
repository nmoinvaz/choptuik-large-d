#!/usr/bin/env python3
"""Run the Lean review files the way lean/README.md documents them, and judge each one (CI and local use).

From `lean/`, after `lake build`:

    python3 review/ci_review.py

- `review/Axioms*.lean` must compile, print at least one "depends on axioms" list, and every list may hold only
  propext, Classical.choice and Quot.sound (no sorryAx, no new axiom).
- `review/MustFail*.lean` must not compile, with exactly the number of errors its header states ("with five errors",
  "with 9 errors"), with no error that only says a name is unknown (a file that fails to find its targets would
  otherwise pass for the wrong reason), and without reaching Lean's error cap (past it the count is not the file's).
- `review/Mutations.lean` and `review/NonVacuous.lean` must compile.

Each check is then run once more against a mutated expectation (Quot.sound removed from the allowed axioms, each
must-fail count off by one, the unknown-name rule and the error cap each fed a planted line), and each mutation must be
caught, so the
checker itself can fail. Exit 0 only when every file passes and every mutation is caught.
"""
import glob
import os
import re
import subprocess
import sys

ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
WORDS = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6, "seven": 7, "eight": 8, "nine": 9,
         "ten": 10, "eleven": 11, "twelve": 12}
CAP = "maximum number of errors"
UNKNOWN = re.compile(r"unknown (identifier|constant|namespace)|Unknown (identifier|constant|namespace)")


def run(path):
    p = subprocess.run(["lake", "env", "lean", path], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def axiom_lists(out):
    flat = " ".join(out.split())
    return [set(a.strip() for a in m.split(",") if a.strip())
            for m in re.findall(r"depends on axioms: \[([^\]]*)\]", flat)]


def check_axioms(rc, out, allowed):
    lists = axiom_lists(out)
    bad = [sorted(s - allowed) for s in lists if not s <= allowed]
    if rc != 0:
        return "did not compile"
    if not lists and "does not depend on any axioms" not in out:
        return "printed no axioms"
    return "axioms outside the allowed set: %s" % bad[:3] if bad else None


def expected_errors(path):
    head = open(path, encoding="utf-8").read(2000)
    m = re.search(r"with (\d+|[a-z]+) errors", head)
    if not m:
        return None
    w = m.group(1)
    return int(w) if w.isdigit() else WORDS.get(w)


def error_lines(out):
    return [l for l in out.splitlines() if re.search(r":\d+:\d+: error", l)]


def check_mustfail(rc, out, want):
    errs = error_lines(out)
    if rc == 0:
        return "compiled, but must fail"
    if CAP in out:
        return "reached Lean's error cap, so the error count is not the file's"
    if want is None:
        return "header states no error count"
    if len(errs) != want:
        return "%d errors, header says %d" % (len(errs), want)
    unk = [l for l in errs if UNKNOWN.search(l)]
    return "fails for an unknown name: %s" % unk[0][:120] if unk else None


REQUIRED = ("review/Mutations.lean", "review/NonVacuous.lean")


def main():
    results, mutations = [], []
    if not os.path.exists("lakefile.toml"):
        print("FAIL: run from lean/ (no lakefile.toml in %s)" % os.getcwd())
        return 1
    axioms, mustfail = sorted(glob.glob("review/Axioms*.lean")), sorted(glob.glob("review/MustFail*.lean"))
    for name, files in (("review/Axioms*.lean", axioms), ("review/MustFail*.lean", mustfail)):
        if not files:
            results.append((name, "no file matches"))
    for f in axioms:
        rc, out = run(f)
        results.append((f, check_axioms(rc, out, ALLOWED)))
        mutations.append((f + " without Quot.sound allowed",
                          check_axioms(rc, out, ALLOWED - {"Quot.sound"}) is not None))
    for f in mustfail:
        rc, out = run(f)
        want = expected_errors(f)
        results.append((f, check_mustfail(rc, out, want)))
        if want is not None:
            mutations.append((f + " with the count + 1", check_mustfail(rc, out, want + 1) is not None))
        planted = out + "\n%s:1:1: error: Unknown constant `planted`" % f
        mutations.append((f + " with a planted unknown-name error",
                          check_mustfail(rc, planted, (want or 0) + 1) is not None))
        capped = out + "\n%s:1:1: error: maximum number of errors (100) reached" % f
        mutations.append((f + " with a planted error-cap line", check_mustfail(rc, capped, want) is not None))
    for f in REQUIRED:
        if not os.path.exists(f):
            results.append((f, "missing"))
            continue
        rc, out = run(f)
        results.append((f, None if rc == 0 else "did not compile (exit %d): %s" % (rc, " ".join(out.split())[:200])))
    ok = True
    for f, err in results:
        print("%-36s %s" % (f, "PASS" if err is None else "FAIL: " + err))
        ok &= err is None
    for name, caught in mutations:
        print("control: %-60s %s" % (name, "caught" if caught else "NOT CAUGHT"))
        ok &= caught
    print("all review files pass and every control is caught" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
