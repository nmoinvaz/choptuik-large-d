#!/usr/bin/env python3
"""No call site of a function that la.py replaces is left in the certified code (#1159, step 3, criterion L6).

Scans the import closure of the certificate entry scripts for the calls that la.py dispatches: a ball's `.sin()`, `.cos()`,
`.exp()`; `np.linalg.qr`, `norm`, `inv`, `solve`, `eig`; `np.argsort`; `math.acos`; and the `@` operator. Every hit outside
EXEMPT is an error (exit 1). A series `exp` whose constant term is the literal 0 is allowed (its result does not call a
transcendental of a ball). `la.py` and `detla.py` hold the replacements and are not scanned.

    python3 check_la_sites.py              exit 0 if no site is left, 1 with the sites listed
    python3 check_la_sites.py --selftest   a planted site is found, a planted exemption is accepted, and every exemption still
                                           matches a real site (a stale exemption fails)
"""
import ast
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ENTRIES = ["certify_M2.py", "certify_M.py", "lemma6b1_cover_M.py", "lemma6_jump_M.py", "lemma6_sector_M.py", "start_cover_M2.py",
           "theorem_A_sets_M.py", "fixed_point_M.py", "lemma6b1_cover.py", "krawczyk.py"]
SKIP_FILES = {"la.py", "detla.py"}
# (file, function) -> why the site stays on numpy. A whole file: function None.
EXEMPT = {
    ("certify_M.py", "plan"): "prints the block structure of Dg (numerics, not rigorous); writes no file",
    ("certify_M2.py", "diag1"): "prints the radii of Y Dgt(X) of a first-order run; writes no file",
    ("krawczyk.py", "budget"): "the double-precision dry run (not rigorous): prints only",
    ("krawczyk.py", "mock"): "the double-precision mock Krawczyk test (not rigorous): prints only",
    ("pm_dryrun.py", None): "the double-precision dry run of the path: prints only",
    ("lemma6b1_estimate_M.py", None): "an estimate of the 6b1 geometry: prints only",
    ("fixed_point_M_b.py", None): "the second implementation of the start-value lemma: independent of the first by design "
                                  "(AGENTS.md), so it shares no code with it, la.py and detla.py included; it writes checks, "
                                  "not certificate data",
    ("lin_check.py", None): "the exact reference of a check (the linear Stokes normalization): arguments of radius 1e-77 at most; "
                            "an independent check",
    ("krawczyk.py", "normalization"): "the exact linear normalization used as the reference of a check; not a certificate output",
    ("lemma6_sweep.py", None): "an exploratory tube sweep that does not finish (its docstring says so): writes no certificate",
    ("lemma6_usys.py", "selftest"): "a self-test with random points: prints its verdict",
}
BALL = {"sin", "cos", "exp"}
NP_LINALG = {"qr", "norm", "inv", "solve", "eig"}
SAFE_BASES = {"la", "np", "numpy", "math", "cmath", "mp", "mpmath", "sp", "sympy", "scipy"}


def closure(entries):
    files, todo = {}, [os.path.join(HERE, e) for e in entries]
    while todo:
        f = todo.pop()
        if f in files or not os.path.exists(f):
            continue
        tree = ast.parse(open(f, encoding="utf-8").read())
        files[f] = tree
        for nd in ast.walk(tree):
            mods = [a.name for a in nd.names] if isinstance(nd, ast.Import) else (
                [nd.module] if isinstance(nd, ast.ImportFrom) and nd.module and nd.level == 0 else [])
            for m in mods:
                c = os.path.join(HERE, m.split(".")[0] + ".py")
                if os.path.exists(c) and os.path.basename(c) not in SKIP_FILES:
                    todo.append(c)
    return files


def sites(tree):
    """(line, function, kind, snippet) of every dispatched call in a module"""
    out = []

    def walk(node, func):
        for ch in ast.iter_child_nodes(node):
            f = ch.name if isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef)) else func
            kind = None
            if isinstance(ch, ast.Call) and isinstance(ch.func, ast.Attribute):
                a, v = ch.func.attr, ch.func.value
                base = v.id if isinstance(v, ast.Name) else (v.value.id if isinstance(v, ast.Attribute) and isinstance(v.value, ast.Name) else None)
                if a in BALL and base not in SAFE_BASES:
                    is_series0 = (isinstance(v, ast.Call) and getattr(v.func, "id", "") == "acb_series" and v.args
                                  and isinstance(v.args[0], ast.List) and v.args[0].elts
                                  and isinstance(v.args[0].elts[0], ast.Constant) and v.args[0].elts[0].value == 0)
                    if not is_series0:
                        kind = f".{a}()"
                elif a in NP_LINALG and isinstance(v, ast.Attribute) and v.attr == "linalg":
                    kind = f"np.linalg.{a}"
                elif a == "argsort" and base in ("np", "numpy"):
                    kind = "np.argsort"
                elif a == "acos" and base == "math":
                    kind = "math.acos"
            elif isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.MatMult):
                kind = "@"
            if kind:
                out.append((ch.lineno, func or "<module>", kind, ast.unparse(ch)[:70]))
            walk(ch, f)

    walk(tree, None)
    return out


def scan(files):
    hits = []
    for f, tree in sorted(files.items()):
        base = os.path.basename(f)
        for line, func, kind, snip in sites(tree):
            hits.append((base, line, func, kind, snip))
    return hits


def classify(hits):
    bad, exempt_used = [], set()
    for base, line, func, kind, snip in hits:
        key = (base, func) if (base, func) in EXEMPT else ((base, None) if (base, None) in EXEMPT else None)
        if key:
            exempt_used.add(key)
        else:
            bad.append((base, line, func, kind, snip))
    return bad, exempt_used


def main():
    files = closure(ENTRIES)
    hits = scan(files)
    bad, used = classify(hits)
    stale = set(EXEMPT) - used
    for b in bad:
        print("SITE LEFT: %s:%d in %s: %s  %s" % b)
    for k in sorted(stale, key=str):
        print(f"STALE EXEMPTION: {k} matches no site")
    print(f"check_la_sites: {len(files)} files, {len(hits)} dispatched calls, {len(hits) - len(bad)} exempt, "
          f"{len(bad)} left, {len(stale)} stale exemptions")
    return 1 if (bad or stale) else 0


def selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    src = "import numpy as np\ndef f(x, a):\n    y = x.exp()\n    q = np.linalg.qr(a)\n    return a @ a\n"
    kinds = sorted(k for _, _, k, _ in sites(ast.parse(src)))
    check("a planted ball exp, np.linalg.qr and @ are found", kinds == [".exp()", "@", "np.linalg.qr"])
    ok_src = "def f(x):\n    return acb_series([0, x], prec=3).exp() + la.cexp(x) + mp.exp(x)\n"
    check("a series exp with constant term 0, la.cexp and mpmath are not flagged", not sites(ast.parse(ok_src)))
    check("a planted site in a certified function is an error, in an exempt one it is not",
          classify([("validated_int.py", 1, "f", ".exp()", "x")])[0] and not classify([("certify_M.py", 1, "plan", "@", "x")])[0])
    files = closure(ENTRIES)
    bad, used = classify(scan(files))
    check("the repository has no site left outside the exemptions", not bad)
    check("every exemption matches a real site", not (set(EXEMPT) - used))
    mutated = dict(files)
    p = os.path.join(HERE, "validated_int.py")
    mutated[p] = ast.parse(open(p, encoding="utf-8").read() + "\ndef planted(z):\n    return z.exp()\n")
    check("control: a call added to a certified module is reported", classify(scan(mutated))[0])
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(selftest() if "--selftest" in sys.argv else main())
