#!/usr/bin/env python3
"""Run the Lean review files the way lean/README.md documents them, and judge each one (CI and local use).

From `lean/`, after `lake build`:

    python3 review/ci_review.py

- `review/Axioms*.lean` must compile, print at least one "depends on axioms" list, and every list may hold only
  propext, Classical.choice and Quot.sound (no sorryAx, no new axiom).
- `review/MustFail*.lean` must not compile, with exactly the number of errors its header states ("with five errors",
  "with 9 errors"), with no error that only says a name is unknown (a file that fails to find its targets would
  otherwise pass for the wrong reason), and without reaching Lean's error cap (past it the count is not the file's).
- `review/Mutations.lean`, `review/NonVacuous.lean` and `review/ConstantsMain.lean` must compile.
- Coverage: every theorem that `review/Theorems.lean` lists (the library's, as Lean reports them) must be printed by an
  Axioms file and, unless it is a control, broken by a MustFail file, or else be listed in `review/coverage.txt` with
  its reason. A break `wrong_<x>` declared in namespace N breaks N.<x>; a break named otherwise needs a `target` line.
  A control is a theorem whose last name component has `control` as a word (`control_*`, `*_control`, `*_control_*`)
  or a `control` line, less the `notcontrol` lines. Every break must reach a theorem, every line of coverage.txt must
  name one, and a listed theorem that is covered fails, so the list only shrinks.

Each check is then run once more against a mutated expectation (Quot.sound removed from the allowed axioms, each
must-fail count off by one, the unknown-name rule and the error cap each fed a planted line, and for coverage a
printed name or a break dropped, a theorem, a break, a private theorem and lines of coverage.txt planted), and each
mutation must be caught, so the checker itself can fail. Exit 0 only when every file passes and every mutation is
caught.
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


def run(path, *options):
    p = subprocess.run(["lake", "env", "lean", *options, path], capture_output=True, text=True)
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


REQUIRED = ("review/Mutations.lean", "review/NonVacuous.lean", "review/ConstantsMain.lean")
THEOREMS, COVERAGE = "review/Theorems.lean", "review/coverage.txt"
PRINTED = re.compile(r"^'(.+?)' (?:depends on axioms|does not depend on any axioms)", re.M)
CONTROL = re.compile(r"(?:^|_)control(?:_|$)")
SCOPE = re.compile(r"\s*(?:noncomputable\s+)?(namespace|section|end)\b[ \t]*([^\s]*)")
DECL = re.compile(r"\s*(?:@\[[^\]]*\]\s*)*(?:(?:private|protected|noncomputable|nonrec)\s+)*(?:theorem|lemma)\s+"
                  r"([^\s({\[:]+)")
KINDS = ("target", "control", "notcontrol", "unprinted", "unbroken")


def printed_names(out):
    return {m.replace("«", "").replace("»", "") for m in PRINTED.findall(out)}


def strip_comments(src):
    """Lean source without its comments (nested /- -/ blocks, -- to the end of a line), strings and newlines kept."""
    out, i, depth = [], 0, 0
    while i < len(src):
        two = src[i:i + 2]
        if two == "/-":
            depth, i = depth + 1, i + 2
        elif depth and two == "-/":
            depth, i = depth - 1, i + 2
        elif depth:
            out.append("\n" if src[i] == "\n" else "")
            i += 1
        elif two == "--":
            j = src.find("\n", i)
            i = len(src) if j < 0 else j
        elif src[i] == '"':
            j = i + 1
            while j < len(src) and src[j] != '"':
                j += 2 if src[j] == "\\" else 1
            out.append(src[i:j + 1])
            i = j + 1
        else:
            out.append(src[i])
            i += 1
    return "".join(out)


def declared(src):
    """Full names of the theorems that a Lean source declares, with its namespaces applied. `namespace A.B` opens
    two scopes and `end A.B` closes two, as in Lean; a section opens one per name component, or one if unnamed."""
    stack, names = [], []
    for line in strip_comments(src).splitlines():
        m = SCOPE.match(line)
        if m:
            parts = m.group(2).split(".") if m.group(2) else [None]
            if m.group(1) == "end":
                del stack[max(len(stack) - len(parts), 0):]
            else:
                stack += parts if m.group(1) == "namespace" else [None] * len(parts)
            continue
        m = DECL.match(line)
        if m:
            names.append(".".join([s for s in stack if s] + [m.group(1).replace("«", "").replace("»", "")]))
    return names


def break_targets(files, targets):
    """(file, declared name, target) for each theorem of the MustFail files; the target is None when the name has no
    wrong_ component and no target line."""
    out = []
    for f in files:
        for n in declared(open(f, encoding="utf-8").read()):
            parts = n.split(".")
            k = [j for j, p in enumerate(parts) if p.startswith("wrong_")]
            if n in targets:
                out.append((f, n, targets[n]))
            elif k:
                parts[k[-1]] = parts[k[-1]][len("wrong_"):]
                out.append((f, n, ".".join(parts)))
            else:
                out.append((f, n, None))
    return out


def load_coverage(path):
    """coverage.txt by kind (target: break -> theorem; the others: theorem -> reason), and its malformed lines."""
    cov, bad = {k: {} for k in KINDS}, []
    for i, line in enumerate(open(path, encoding="utf-8"), 1):
        f = line.split(None, 2)
        if not f or f[0].startswith("#"):
            continue
        if f[0] not in KINDS or len(f) < 3 or f[1] in cov[f[0]]:
            bad.append("%s:%d: %s" % (path, i, line.strip()[:100]))
            continue
        cov[f[0]][f[1]] = f[2].split()[0] if f[0] == "target" else f[2].strip()
    return cov, bad


def controls(theorems, cov):
    named = {n for n in theorems if CONTROL.search(n.rsplit(".", 1)[-1])}
    return (named - set(cov["notcontrol"])) | set(cov["control"])


def coverage(theorems, printed, breaks, cov):
    """Failures of the coverage rule, as (name, why); theorems maps each name to `theorem` or `private`."""
    errs = [(n, "a private theorem, which no review file can name") for n, k in theorems.items() if k == "private"]
    for kind in KINDS[1:]:
        errs += [(n, "coverage.txt's %s line names no theorem" % kind) for n in cov[kind] if n not in theorems]
    errs += [(n, "coverage.txt's notcontrol line, but the name does not say control") for n in cov["notcontrol"]
             if not CONTROL.search(n.rsplit(".", 1)[-1])]
    decl = {d for _, d, _ in breaks}
    errs += [(b, "coverage.txt's target line, but no MustFail file declares it") for b in cov["target"]
             if b not in decl]
    broken = set()
    for f, d, t in breaks:
        if t is None:
            errs.append((d, "%s: not named wrong_<name> and no target line" % f))
        elif t not in theorems:
            errs.append((d, "%s: breaks %s, which is not a theorem of the library" % (f, t)))
        else:
            broken.add(t)
    ctl = controls(theorems, cov)
    for n in sorted(theorems):
        if (n in printed) == (n in cov["unprinted"]):
            errs.append((n, "printed by an Axioms file and listed unprinted" if n in printed else
                         "printed by no Axioms file"))
        if n in ctl:
            if n in cov["unbroken"]:
                errs.append((n, "a control, listed unbroken"))
        elif (n in broken) == (n in cov["unbroken"]):
            errs.append((n, "broken and listed unbroken" if n in broken else "broken by no MustFail file"))
    return errs


def coverage_controls(theorems, printed, breaks, cov):
    """Planted faults, each of which must give a failure that names it."""
    def caught(name, t=theorems, p=printed, b=breaks, c=cov):
        return any(n == name for n, _ in coverage(t, p, b, c))

    def plus(kind, name):
        return dict(cov, **{kind: dict(cov[kind], **{name: "planted"})})
    ctl, plant = controls(theorems, cov), "DSS.Planted.planted"
    p0 = min(n for n in printed if n in theorems and n not in cov["unprinted"])
    b0 = min(t for _, _, t in breaks if t in theorems and t not in ctl)
    return [("coverage without the printed name %s" % p0, caught(p0, p=printed - {p0})),
            ("coverage without the breaks of %s" % b0, caught(b0, b=[x for x in breaks if x[2] != b0])),
            ("coverage with a planted theorem", caught(plant, t=dict(theorems, **{plant: "theorem"}))),
            ("coverage with a planted private theorem", caught(plant, t=dict(theorems, **{plant: "private"}))),
            ("coverage with a planted break of no theorem",
             caught("DSS.Planted.wrong_x", b=breaks + [("planted", "DSS.Planted.wrong_x", "DSS.Planted.x")])),
            ("coverage with an unbroken line for no theorem", caught(plant, c=plus("unbroken", plant))),
            ("coverage with an unbroken line for %s, which is broken" % b0, caught(b0, c=plus("unbroken", b0))),
            ("coverage with an unprinted line for %s, which is printed" % p0, caught(p0, c=plus("unprinted", p0)))]


def main():
    results, mutations = [], []
    if not os.path.exists("lakefile.toml"):
        print("FAIL: run from lean/ (no lakefile.toml in %s)" % os.getcwd())
        return 1
    axioms, mustfail = sorted(glob.glob("review/Axioms*.lean")), sorted(glob.glob("review/MustFail*.lean"))
    for name, files in (("review/Axioms*.lean", axioms), ("review/MustFail*.lean", mustfail)):
        if not files:
            results.append((name, "no file matches"))
    printed = set()
    for f in axioms:
        rc, out = run(f)
        printed |= printed_names(out)
        results.append((f, check_axioms(rc, out, ALLOWED)))
        mutations.append((f + " without Quot.sound allowed",
                          check_axioms(rc, out, ALLOWED - {"Quot.sound"}) is not None))
    for f in mustfail:
        rc, out = run(f, "-DmaxErrors=3000")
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
    rc, out = run(THEOREMS)
    theorems = {m.group(2): m.group(1) for m in re.finditer(r"^(theorem|private) (\S+) \S+ \d+$", out, re.M)}
    results.append((THEOREMS, "did not compile (exit %d)" % rc if rc else None if theorems else "listed no theorem"))
    errs = []
    if not os.path.exists(COVERAGE):
        results.append((COVERAGE, "missing"))
    elif theorems:
        cov, bad = load_coverage(COVERAGE)
        results.append((COVERAGE, "malformed lines: %s" % bad[:3] if bad else None))
        breaks = break_targets(mustfail, cov["target"])
        errs = coverage(theorems, printed, breaks, cov)
        results.append(("coverage of %d theorems" % len(theorems), "%d failures" % len(errs) if errs else None))
        mutations += coverage_controls(theorems, printed, breaks, cov)
    for n, why in errs[:40]:
        print("coverage: %s: %s" % (n, why))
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
