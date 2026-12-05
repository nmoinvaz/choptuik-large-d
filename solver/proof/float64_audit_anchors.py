#!/usr/bin/env python3
"""Anchors for the float64 audit tables (#1185): a call site is cited by the function that makes it, `path:qualname`, not by a line number.

A line number moves with every edit of the file, and so does a table built on it. `path` is relative to the repository's root, `qualname` is
the dotted name of the innermost def or class around the call (`Cls.method`, a nested def as `outer.inner`) or `<module>` outside any. A lambda
or a generator expression belongs to the def around it.

    python3 float64_audit_anchors.py --resolve RUNDIR REGISTRY.json --tree=NAMES.txt:COMMIT ... [--default=COMMIT]
        writes data/float64_audit_anchors.json: for every site of the runs of RUNDIR (specs.txt, NAME.json) whose JSON has no `fn`, the anchor of
        its `file:line`, found in the file as it was in the commit that made the run (--tree: the runs named in NAMES.txt were made in COMMIT, the
        others in --default). A run's JSON written before the audit recorded `fn` has only the line, and the script has moved since.
        A site whose statement does not contain the name of the audited call (`polyfit` of `np.polyfit`), a file with no unique place (two files of
        one name: the run's script and then its directory decide) or a line in no commit's file stops it with exit 1 and nothing written.
    python3 float64_audit_anchors.py --selftest [--mutate=resolve|guard|stale]
        planted trees, runs and tables: the anchors found, the guard, a stale table found. With --mutate one rule is broken and the selftest must fail.

float64_audit_table.py takes each site's anchor from the site's `fn` (float64_audit.py records it at the call) or, for a run without it, from the
registry; check_numbers.py runs stale() on the committed tables at every run (the group float64_audit_fresh).
"""
import ast
import csv
import json
import os
import subprocess
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
MUTATE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
# a site whose call is written through a name the guard cannot see
GUARD_EXEMPT = {"data_graphs.py:302": "f = math.log10 if self.log else float, on the line before"}


def norm_qualname(q):
    """co_qualname without `<locals>` and without the lambda, generator expression or comprehension a call sits in"""
    parts = []
    for p in q.split("."):
        if p == "<locals>":
            continue
        if p.startswith("<") and p != "<module>":
            break
        parts.append(p)
    return ".".join(parts) or "<module>"


def anchor_of_code(code):
    """path:qualname of the code object that makes a call; the file's name alone when it is not under the repository"""
    p = os.path.abspath(code.co_filename)
    rel = os.path.relpath(p, ROOT).replace(os.sep, "/") if os.path.isfile(p) else ""
    return (rel if rel and not rel.startswith("..") else os.path.basename(code.co_filename)) + ":" + norm_qualname(code.co_qualname)


def scopes(tree):
    """(first line, last line, qualname) of every def and class of a module"""
    out = []

    def walk(n, pre):
        for c in ast.iter_child_nodes(n):
            if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                q = pre + c.name
                out.append((c.lineno, c.end_lineno, q))
                walk(c, q + ".")
            else:
                walk(c, pre)
    walk(tree, "")
    return out


def qual_at(tree, line):
    """the innermost def or class around a line: the last of `scopes` that holds it (a nested scope comes after its parent)"""
    q = "<module>"
    for a, e, name in scopes(tree):
        if a <= line <= e:
            q = name
    return q


def statement_at(src, tree, line):
    """the source of the innermost statement that holds a line"""
    best = None
    for n in ast.walk(tree):
        if isinstance(n, ast.stmt) and n.lineno <= line <= n.end_lineno and (best is None or n.end_lineno - n.lineno <= best.end_lineno - best.lineno):
            best = n
    return (ast.get_source_segment(src, best) or "") if best else ""


_defs = {}


def qualnames(path):
    """the qualnames defined in a file of the working tree, or None when the file is not there"""
    if path not in _defs:
        try:
            _defs[path] = {q for _, _, q in scopes(ast.parse(open(path, encoding="utf-8").read()))}
        except (OSError, SyntaxError):
            _defs[path] = None
    return _defs[path]


def resolves(anchor, root=ROOT):
    """True when the anchor's file is in the tree and, unless it is <module>, defines its function"""
    path, _, q = anchor.rpartition(":")
    q = q.strip()
    if MUTATE == "resolve":
        return True
    defs = qualnames(os.path.join(root, path)) if path and q else None
    return defs is not None and (q == "<module>" or q in defs)


def anchors_of(rows, col):
    """the anchors in a column of a table: `where`, `worst_where`, or the part of `tol_func` ("func at anchor", then maybe " (default)") after ` at `"""
    out = set()
    for r in rows:
        v = r.get(col) or ""
        if col == "tol_func":
            v = v.removesuffix(" (default)").partition(" at ")[2]
        if v:
            out.add(v)
    return out


def stale(seen, audit_rows, runs_rows, registry, root=ROOT):
    """what is stale in the committed tables against the tree: (the checks whose rows in the audit table differ in number from their items, each
    (check, rows, items); the unresolved anchors of the tables; the unresolved entries of the registry). seen: the check of every item of
    check_numbers.py, one entry per item, or None to leave the rows out. The labels are not compared: some carry a value that moves with the
    data (a file's size, a quoted string), and a table is no staler for it."""
    counts = []
    if seen is not None and MUTATE != "stale":
        have, want = Counter(r["check"] for r in audit_rows), Counter(seen)
        counts = [(c, have[c], want[c]) for c in sorted(have.keys() | want.keys()) if have[c] != want[c]]
    used = anchors_of(audit_rows, "where") | anchors_of(audit_rows, "tol_func") | anchors_of(runs_rows, "worst_where")
    return counts, sorted(a for a in used if not resolves(a, root)), sorted(a for a in registry.values() if not resolves(a, root))


class Tree:
    """the Python files of one commit (git), or of a dict {path: source} for the selftest"""
    def __init__(self, commit=None, files=None, root=ROOT):
        self.commit, self.files, self.repo = commit, files, root
        self.by_name = defaultdict(list)
        names = list(files) if files is not None else subprocess.run(["git", "-C", root, "ls-tree", "-r", "--name-only", commit], capture_output=True, text=True, check=True).stdout.split()
        for n in names:
            if n.endswith(".py"):
                self.by_name[os.path.basename(n)].append(n)
        self.cache = {}

    def read(self, path):
        if path not in self.cache:
            s = self.files[path] if self.files is not None else subprocess.run(["git", "-C", self.repo, "show", f"{self.commit}:{path}"], capture_output=True, text=True, check=True, encoding="utf-8").stdout
            self.cache[path] = (s, ast.parse(s))
        return self.cache[path]


def resolve_site(tree, where, func, script):
    """(anchor, '') of file:line in a tree, or ('', why): the file is the one of that name, else the run's script or the one beside it; the guard
    wants the audited call's name in the statement at the line"""
    base, _, line = where.rpartition(":")
    cand = tree.by_name.get(base, [])
    if len(cand) > 1:
        near = [c for c in cand if c == script] or [c for c in cand if os.path.dirname(c) == os.path.dirname(script)]
        if len(near) != 1:
            return "", f"{len(cand)} files named {base} ({', '.join(cand)}): the run's script {script} is not one of them and none is beside it"
        cand = near
    if not cand:
        return "", f"no file named {base}"
    src, t = tree.read(cand[0])
    line = int(line)
    if where not in GUARD_EXEMPT and MUTATE != "guard" and func.split(".")[-1] not in statement_at(src, t, line):
        return "", f"{func} is not in the statement at {cand[0]}:{line}"
    return f"{cand[0]}:{qual_at(t, line)}", ""


def resolve_runs(rundir, trees, default, load=Tree):
    """{where: anchor} of the sites without `fn` in the runs of rundir, and the problems; trees: [(set of run names, commit)]"""
    specs = {}
    for line in open(os.path.join(rundir, "specs.txt"), encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        n, _, _, script, _ = (line.rstrip("\n").split("|") + [""])[:5]
        specs[n] = script
    loaded, out, why, source = {}, {}, [], {}
    for n in sorted(specs):
        p = os.path.join(rundir, n + ".json")
        if not os.path.exists(p):
            continue
        try:
            j = json.load(open(p, encoding="utf-8"))
        except ValueError:
            continue
        commit = next((c for names, c in trees if n in names), default)
        for s in j.get("sites", []):
            if s.get("fn"):
                continue
            if commit not in loaded:
                loaded[commit] = load(commit)
            a, w = resolve_site(loaded[commit], s["where"], s["func"], specs[n])
            if w:
                why.append(f"{n}: {s['where']}: {w}")
            elif out.setdefault(s["where"], a) != a:
                why.append(f"{n}: {s['where']} is {a} here and {out[s['where']]} in {source[s['where']]}")
            source.setdefault(s["where"], n)
    return out, sorted(set(why))


def selftest():
    import tempfile
    bad = 0

    def check(name, ok, detail=""):
        nonlocal bad
        bad += not ok
        print(f"  {name}: {'ok' if ok else 'WRONG ' + str(detail)}")
    src = ("import numpy as np\nx = np.exp(1.0)\n\n\ndef f(a):\n    g = lambda v: np.exp(v)\n    return g(a)\n\n\nclass C:\n    def m(self, a):\n        def inner(b):\n"
           "            return np.polyfit(b, b, 1)\n        return inner(a)\n\n    k = np.exp(2.0)\n")
    t = ast.parse(src)
    for line, q in ((2, "<module>"), (6, "f"), (13, "C.m.inner"), (16, "C"), (14, "C.m")):
        check(f"line {line} is in {q}", qual_at(t, line) == q, qual_at(t, line))
    check("a lambda belongs to its def", norm_qualname("f.<locals>.<lambda>") == "f" and norm_qualname("C.m.<locals>.inner") == "C.m.inner" and norm_qualname("<lambda>") == "<module>")
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "hp"))
        open(os.path.join(d, "hp", "a.py"), "w").write(src)
        check("a defined function resolves", resolves("hp/a.py:C.m.inner", d))
        check("<module> resolves", resolves("hp/a.py:<module>", d))
        check("a function that is not there does not", not resolves("hp/a.py:gone", d))
        check("a file that is not there does not", not resolves("hp/b.py:f", d))
        check("a line number is not an anchor", not resolves("hp/a.py:13", d))
        audit = [dict(check="c1", label="v", where="hp/a.py:f", tol_func="", worst_where=""), dict(check="c2", label="w", where="", tol_func="np.polyfit at hp/a.py:C.m.inner (default)", worst_where="")]
        runs = [dict(worst_where="hp/a.py:<module>")]
        seen = ["c1", "c2"]
        check("a table whose rows are the items and whose anchors resolve is fresh", stale(seen, audit, runs, {"x.py:1": "hp/a.py:f"}, d) == ([], [], []), stale(seen, audit, runs, {}, d))
        r = stale(seen + ["c3"], audit, runs, {}, d)
        check("a check with an item and no row is found", r[0] == [("c3", 0, 1)], r)
        r = stale(seen[:1], audit, runs, {}, d)
        check("a check with a row and no item is found", r[0] == [("c2", 1, 0)], r)
        r = stale(seen, audit + audit[:1], runs, {}, d)
        check("a check with a row too many is found", r[0] == [("c1", 2, 1)], r)
        r = stale(seen, [dict(audit[0], label="v (12 bytes)")] + audit[1:], runs, {}, d)
        check("a label that moved with the data is not staleness", r[0] == [], r)
        r = stale(seen, [dict(audit[0], where="hp/a.py:renamed")] + audit[1:], runs, {}, d)
        check("a renamed function is found in `where`", r[1] == ["hp/a.py:renamed"], r)
        r = stale(seen, audit[:1] + [dict(audit[1], tol_func="np.polyfit at hp/a.py:renamed")], runs, {}, d)
        check("a renamed function is found in `tol_func`", r[1] == ["hp/a.py:renamed"], r)
        r = stale(seen, audit, [dict(worst_where="hp/gone.py:f")], {}, d)
        check("a missing file is found in the runs table", r[1] == ["hp/gone.py:f"], r)
        r = stale(seen, audit, runs, {"a.py:5": "hp/a.py:renamed"}, d)
        check("a renamed function is found in the registry", r[2] == ["hp/a.py:renamed"], r)
        # runs made in two commits: `inner`'s np.polyfit is at line 16 of the old file and at line 13 of the new one
        old = src.replace("def f(a):", "def f(a):\n    pass\n    pass\n    pass")
        c = "import numpy as np\nnp.exp(1)\n"
        files = {"old": {"hp/a.py": old, "solver/b.py": c}, "new": {"hp/a.py": src, "solver/b.py": c, "hp/c.py": c, "solver/c.py": c}}
        rd = os.path.join(d, "runs")
        os.mkdir(rd)
        open(os.path.join(rd, "specs.txt"), "w").write("r_old|.|60|hp/a.py|\nr_new|.|60|hp/a.py|\nr_b|.|60|solver/b.py|\nr_amb|.|60|zz/z.py|\n")
        site = lambda func, where: dict(func=func, where=where, calls=1, audited=1)
        put = lambda n, sites: json.dump(dict(sites=sites), open(os.path.join(rd, n + ".json"), "w"))
        put("r_old", [site("np.polyfit", "a.py:16")])
        put("r_new", [site("np.polyfit", "a.py:13")])
        put("r_b", [site("np.exp", "b.py:2"), dict(site("np.exp", "a.py:2"), fn="hp/a.py:<module>")])
        ld = lambda c: Tree(files=files[c])
        out, why = resolve_runs(rd, [({"r_old"}, "old")], "new", ld)
        check("two runs of one script in two commits resolve to the function of each", not why and out.get("a.py:16") == out.get("a.py:13") == "hp/a.py:C.m.inner", (out, why))
        check("a site with `fn` is left to the table", "a.py:2" not in out, out)
        check("a file of the run's script's directory is found", out.get("b.py:2") == "solver/b.py:<module>", out)
        put("r_new", [site("np.polyfit", "a.py:2")])                                   # no polyfit at that line: the file has changed since the run
        out, why = resolve_runs(rd, [({"r_old"}, "old")], "new", ld)
        check("a line whose statement lacks the audited call stops the resolution", len(why) == 1 and "np.polyfit is not in the statement" in why[0], why)
        put("r_new", [site("np.polyfit", "a.py:13")])
        put("r_amb", [site("np.exp", "c.py:2")])                                       # two c.py, neither the script nor beside it
        out, why = resolve_runs(rd, [({"r_old"}, "old")], "new", ld)
        check("two files of one name, the script in neither, stop the resolution", len(why) == 1 and "2 files named c.py" in why[0], why)
    print("selftest:", "PASS" if not bad else f"FAIL ({bad})")
    return 1 if bad else 0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if args[:1] == ["--selftest"]:
        return selftest()
    if args[:1] == ["--resolve"] and len(args) >= 3:
        rundir, reg = args[1:3]
        trees, named = [], {}
        for a in args[3:]:
            if a.startswith("--tree="):
                names, _, c = a[7:].rpartition(":")
                trees.append((set(open(names, encoding="utf-8").read().split()), c))
                named[os.path.basename(names)] = c
        default = next((a.split("=", 1)[1] for a in args[3:] if a.startswith("--default=")), None)
        if not default:
            print("--resolve needs --default=COMMIT")
            return 2
        out, why = resolve_runs(rundir, trees, default)
        for w in why:
            print("float64_audit_anchors:", w, file=sys.stderr)
        if why:
            return 1
        with open(reg, "w", encoding="utf-8", newline="\n") as f:
            json.dump(dict(note="file:line of a run's site -> the anchor path:qualname of the function that held the line in the commit of the run; made by float64_audit_anchors.py --resolve",
                           trees={"default": default, **named}, anchors=out), f, indent=1, sort_keys=True)
            f.write("\n")
        print(len(out), "anchors")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
