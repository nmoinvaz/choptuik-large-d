#!/usr/bin/env python3
"""No call site of a function that la.py replaces is left in the certified code (#1159, step 3, criterion L6).

Scans the import closure of the certificate entry scripts (ENTRIES) for every call or reference to a function whose result
depends on the platform: LAPACK, BLAS and numpy ufuncs (`np.linalg.*`, `np.dot`, `np.exp`, ...), libm (`math.exp`, ...), FLINT's
transcendentals of a ball (`.sin()`, `.cos()`, `.exp()`, `.log()`, `.gamma()`, `.hypgeom_u()`, ...), the `@` operator, a float
`**` (libm pow), a ball `**` with a non-literal exponent, and the ways to reach a function without writing its name (an
import alias, `from numpy.linalg import qr`, `getattr`, a bare reference `f = x.exp`). The lists of numpy and math names that
are allowed fail closed: a name not on them is a site. Every site outside EXEMPT is an error (exit 1). A series `exp` whose
constant term is the literal 0 is allowed (its result does not call a transcendental of a ball). `la.py` and `detla.py` hold
the replacements and are not scanned.

What it cannot see: a `**` between two plain names (z ** z, R ** j) has no visible types, the builtin abs of a Python complex
(libm hypot; its four uses in the closure are tolerance checks: certify_M.py crosscheck, certify_M_sys.py and lemma6_usys_M.py
selftests, fixed_point_M.py check_series), and a ball method called through a name it does not know (a wrapper). A script outside the closure of ENTRIES is not scanned; the scripts with a main that are
outside it are listed in the output, and the claim of #1159 is for the certificates run by the ENTRIES only.

    python3 check_la_sites.py              exit 0 if no site is left, 1 with the sites listed
    python3 check_la_sites.py --selftest   a planted site of every kind is found, a planted exemption is accepted, and every
                                           exemption still matches a real site (a stale exemption fails)
"""
import ast
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ENTRIES = ["certify_M2.py", "certify_M2_fd.py", "certify_M.py", "lemma6b1_cover_M.py", "lemma6_jump_M.py", "lemma6_sector_M.py", "start_cover_M2.py",
           "theorem_A_sets_M.py", "fixed_point_M.py", "lemma6b1_cover.py", "krawczyk.py"]
SKIP_FILES = {"la.py", "detla.py"}
# Why a site stays as it is. A key is (file, function, kind), (file, function) or (file, None) for a whole file; the narrowest
# key that fits is used. Each reason says what the site feeds and, where the claim of #1159 does not reach it, says so.
FPMB = ("the second implementation of the start-value lemma proper, independent of the first by design (AGENTS.md): it shares "
        "no code with it, la.py and detla.py included. Run by fixed_point_M_b_check.py, which no ENTRY runs; its balls are NOT "
        "bit-checked. start_cover_lemmas_M.py takes only stored_set from this file (a JSON reader with ball sums and products, "
        "which has no site and stays scanned)")
EXEMPT = {
    # prints only
    # plan prints the block structure of Dg (numerics, not rigorous; writes no file). Its products and inverses go through la.py:
    # float64 ones are reported. What stays is exact (|x|, a concatenation) or a float64 SVD that is printed to 3-4 digits
    ("certify_M.py", "plan", "np.abs"): "|x| of a float64 array: exact; the largest entry, printed to 3 digits",
    ("certify_M.py", "plan", "np.block"): "the block-triangular matrix, a concatenation: exact",
    ("certify_M.py", "plan", "np.linalg.svd"): "singular values printed to 3-4 digits: those of S and Dg_HH, from float64 matrices "
                                              "that are well conditioned for it (S 2 x 2, cond 2; Dg_HH to 3e-9 relative), and the "
                                              "largest of Dg, of the tilted Dg T and of their la.py inverses (relative 1e-16)",
    ("certify_M2.py", "diag1"): "prints the radii of Y Dgt(X) of a first-order run; writes no file",
    ("certify_M2_fd.py", "combine", "np.abs"): "|x| of a real float64 array (tonp returns floats), which is exact; the error estimate that d2check reads",
    ("certify_M2_fd.py", "combine", "np.nanmax"): "the largest error estimate, printed to 3 digits: a maximum is exact",
    ("krawczyk.py", "budget"): "the double-precision dry run (not rigorous): prints only",
    ("krawczyk.py", "mock"): "the double-precision mock Krawczyk test (not rigorous): prints only",
    ("pm_dryrun.py", None): "the double-precision dry run of the path: prints only; read by krawczyk.py (budget, mock) and by "
                            "certify_M1.py (its dry-run command)",
    ("lemma6b1_estimate_M.py", None): "a double-precision estimate of the 6b1 geometry: prints only; read lazily by "
                                      "lemma6b1_cover_M.py in c1check and probe",
    ("lemma6b1_cover_M.py", "c1check"): "planted-truth control in double precision, NOT rigorous (its docstring): prints its verdict, "
                                        "with tol = 1e-11 far above the ulp noise of the platform",
    ("lemma6b1_cover_M.py", "probe"): "NOT rigorous (its docstring): prints how discs of the design certify, to choose radii and "
                                      "orders; the stored design table is what the certificate uses",
    ("lemma6_jump_M.py", "pilot_state", "np.exp"): "the --pilot option: a double-precision start state, labelled PILOT (not "
                                                    "rigorous) in its output",
    ("fixed_point_M.py", "r0_inner_np"): "the double-precision solver's start radius, formatted to 4 digits (:.4f) in the table "
                                         "rows before it is used; an ulp of the platform changes the string only on a rounding "
                                         "boundary",
    ("lemma6_sweep.py", "sweep"): "an exploratory tube sweep that does not finish (its docstring says so): writes no certificate; "
                                  "lemma6b1_cover.py takes only start_box from this file, which has no site",
    ("lemma6_usys.py", "selftest"): "a self-test with random points: prints its verdict",
    # random test points of self-checks and the mutation branch of a control
    ("certify_M2_lohner.py", "check_secondvar", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M2_lohner.py", "check_H_series", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M2_lohner.py", "check_W_step", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M_sys.py", "selftest", "np.random.default_rng"): "self-check at seeded random points: prints its verdict",
    ("certify_M.py", "krawczyk_test", "np.linalg.svd"): "sets the width of the `widen` mutation control only (a control that must "
                                                        "fail, not a result)",
    ("certify_M2.py", "krawczyk2_test", "np.linalg.svd"): "sets the width of the `widen` mutation control only (a control that "
                                                          "must fail, not a result)",
    # NOT covered by the claim of #1159: they reach certificate output, but only from scripts that no ENTRY runs
    ("fixed_point_M_b.py", "__init__"): FPMB,
    ("fixed_point_M_b.py", "eta_radius"): FPMB,
    ("fixed_point_M_b.py", "start_set"): FPMB,
    ("fixed_point_M_b.py", "start_data"): FPMB,
    ("fixed_point_M_b.py", "kernel_integral"): FPMB,
    ("fixed_point_M_b.py", "planted"): FPMB,
    ("fixed_point_M_b.py", "two_truncations"): FPMB,
    ("lin_check.py", None): "read by validated_int.py (kappa, jump_ball, H_enclosure) and certify_M1.py, with A and w as the Lohner "
                            "box of a state. flint_probe.py --tiny (I1159-mac, -dh370, -win2): its hypgeom_u, acb ** acb and "
                            "acb exp differ between arm64 and x86-64 from a ball radius of 1e-6 to 1e-5, so these paths are NOT "
                            "bit-identical across platforms (#1164). Their callers (krawczyk_assemble, lemma6_path.py, main_krawczyk) "
                            "are outside the closure of ENTRIES: no certificate run by an ENTRY passes here",
    ("krawczyk.py", "normalization"): "called at a point x^ (balls of radius 0 to 1e-96): flint_probe.py --tiny gives identical "
                                      "results for gamma, hypgeom_u, acb ** acb and exp on the Mac, dh370 and win2 at every "
                                      "radius up to 1e-10 (200 of 280 lines; the 10 that differ are at 1e-6 and 1e-5). "
                                      "Printed by krawczyk.py's main; also called by validated_int.krawczyk_assemble "
                                      "(lemma6_path.py, main_krawczyk: outside ENTRIES), which puts N into K and the verdict",
    ("validated_int.py", "kappa", "ball ** x"): "acb ** acb of the Lohner box in kappa: differs between arm64 and x86-64 from a "
                                                "radius of 1e-5 (flint_probe.py --tiny). Reached from krawczyk_assemble and "
                                                "H_enclosure, outside the closure of ENTRIES: NOT bit-identical (#1164)",
    ("validated_int.py", "jump_ball", "ball ** x"): "acb ** acb of the Lohner box in jump_ball (lemma6_path.py, main_krawczyk): "
                                                    "differs between arm64 and x86-64 from a radius of 1e-5 (flint_probe.py "
                                                    "--tiny). Outside the closure of ENTRIES: NOT bit-identical (#1164)",
}
# What the scan reports. A numpy, math, cmath or scipy attribute outside the lists of exact operations is a site (the lists
# fail closed: an operation not named is reported). The names below are operations whose result is the same on every
# platform for every argument type: constants, shape and indexing operations, comparisons, rounding to an integer (round
# works on the parts of a complex number separately, with rint and IEEE multiplication), fabs (real arrays only: it raises
# TypeError on a complex one, which is why it is on the list and abs is not). Not on the list: abs, absolute, sign and sqrt,
# since on a complex array numpy calls libm (hypot, csqrt); isclose and allclose, which use abs; sums, products and dot
# products over an array (their order of evaluation is a platform choice); and the transcendentals. math.sqrt is on its list
# because it takes real arguments only (TypeError otherwise) and IEEE 754 requires it correctly rounded.
NP_OK = {"array", "asarray", "zeros", "ones", "eye", "arange", "empty", "full", "copy", "pi", "e", "inf", "nan", "isnan", "isfinite",
         "isinf", "fabs", "conj", "conjugate", "real", "imag", "round", "around", "floor", "ceil",
         "max", "min", "maximum", "minimum", "argmax", "argmin", "ix_", "where", "concatenate", "hstack", "vstack", "stack",
         "float64", "complex128", "uint64", "int64", "intp", "iscomplexobj", "isrealobj", "set_printoptions", "nan_to_num", "ndarray",
         "diag", "sort", "reshape", "transpose", "shape", "ndim", "size", "any", "all", "logical_and", "logical_or", "nonzero",
         "flatnonzero", "take"}
MATH_OK = {"pi", "e", "tau", "inf", "nan", "ceil", "floor", "fabs", "isfinite", "isnan", "isinf", "copysign", "ldexp", "frexp",
           "trunc", "isclose", "gcd", "comb", "factorial", "fsum", "sqrt"}
# a ball (arb, acb, series), mpmath-free method whose result depends on FLINT's evaluation of a transcendental of a ball
TRANSC = {"sin", "cos", "tan", "cot", "sec", "csc", "sin_pi", "cos_pi", "tan_pi", "cot_pi", "sin_cos", "sinc", "exp", "expm1",
          "exp_pi_i", "log", "log1p", "log_gamma", "atan", "asin", "acos", "atan2", "sinh", "cosh", "tanh", "coth", "asinh", "acosh",
          "atanh", "gamma", "lgamma", "rgamma", "digamma", "zeta", "polylog", "erf", "erfc", "erfi", "ei", "ci", "si", "li",
          "hypgeom", "hypgeom_u", "hypgeom_1f1", "hypgeom_2f1", "hypgeom_0f1", "bessel_j", "bessel_y", "bessel_i", "bessel_k",
          "airy", "legendre_p", "legendre_q", "pow", "root", "agm", "elliptic_k", "elliptic_e", "lambertw", "dot", "matmul",
          "einsum", "tensordot", "inner", "vdot"}
# modules whose functions are the replacements or are deterministic by construction
SAFE_ROOTS = {"la", "detla", "mp", "mpmath", "sympy", "sp"}
NP_ROOTS, MATH_ROOTS, OTHER_ROOTS = {"numpy"}, {"math"}, {"cmath", "scipy"}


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


def aliases(tree):
    """(alias -> module root of every `import X [as Y]`, the import statements that are sites in themselves)"""
    amap, bad = {}, []
    roots = NP_ROOTS | MATH_ROOTS | OTHER_ROOTS | {"operator", "importlib"}
    for nd in ast.walk(tree):
        if isinstance(nd, ast.Import):
            for al in nd.names:
                root = al.name.split(".")[0]
                amap[al.asname or root] = root
                if root in roots and (("." in al.name) or root in ("operator", "importlib")):
                    bad.append((nd.lineno, "import " + al.name))
        elif isinstance(nd, ast.ImportFrom) and nd.module and nd.level == 0 and nd.module.split(".")[0] in roots:
            root = nd.module.split(".")[0]
            for al in nd.names:
                ok = (nd.module == "numpy" and al.name in NP_OK) or (nd.module == "math" and al.name in MATH_OK)
                if not ok:
                    bad.append((nd.lineno, f"from {nd.module} import {al.name}"))
    return amap, bad


def chain(node):
    """(root name, [attributes]) of a.b.c, or None when the chain does not end in a plain name"""
    attrs = []
    while isinstance(node, ast.Attribute):
        attrs.append(node.attr)
        node = node.value
    return (node.id, attrs[::-1]) if isinstance(node, ast.Name) and attrs else None


def float_evident(node):
    """a float literal or a float() call in the expression, outside a Fraction(...) (exact): a hint that a Python float, not a
    ball or a rational, is raised"""
    if isinstance(node, ast.Constant):
        return isinstance(node.value, float)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == "Fraction":
            return False
        if node.func.id == "float":
            return True
    return any(float_evident(c) for c in ast.iter_child_nodes(node))


def pow_kind(base, exp):
    """the kind of a `**` that can call a platform's pow or a transcendental of a ball, or None. Not decided by syntax: a `**`
    between two plain names (z ** z, R ** j), whose types are not visible."""
    if isinstance(base, ast.Constant) and not isinstance(base.value, bool) and (
            base.value in (-1, 2, 4, 8, 0.5, 0.25) or base.value in (2.0, 4.0, 8.0)) and not float_evident(exp):
        return None                                       # a power of two or -1 to an integer power is exact
    if float_evident(exp):
        return "** with a float exponent"
    if float_evident(base):
        return "float ** x"
    is_int = isinstance(exp, ast.Constant) and isinstance(exp.value, int) or (
        isinstance(exp, ast.UnaryOp) and isinstance(exp.operand, ast.Constant) and isinstance(exp.operand.value, int))
    if isinstance(base, ast.Call) and getattr(base.func, "id", "") in ("acb", "arb") and not is_int:
        return "ball ** x"
    return None


def sites(tree):
    """(line, function, kind, snippet) of every site in a module: a call or a reference to a function that la.py replaces or
    whose result is not the same on every platform"""
    amap, bad_imports = aliases(tree)
    out = [(ln, "<module>", k, k) for ln, k in bad_imports]

    def series0(v):
        return (isinstance(v, ast.Call) and getattr(v.func, "id", "") == "acb_series" and v.args
                and isinstance(v.args[0], ast.List) and v.args[0].elts and isinstance(v.args[0].elts[0], ast.Constant)
                and v.args[0].elts[0].value == 0)

    def classify_chain(root, attrs):
        mod = amap.get(root)
        if mod in NP_ROOTS:
            return ("np." + ".".join(attrs)) if attrs[0] not in NP_OK else None
        if mod in MATH_ROOTS:
            return ("math." + ".".join(attrs)) if attrs[0] not in MATH_OK else None
        if mod in OTHER_ROOTS or mod in ("operator", "importlib"):
            return mod + "." + ".".join(attrs)
        if root in SAFE_ROOTS:
            return None
        if attrs[-1] in TRANSC:
            return "." + attrs[-1]
        return None

    def walk(node, func):
        for ch in ast.iter_child_nodes(node):
            f = ch.name if isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef)) else func
            kind, descend = None, True
            if isinstance(ch, ast.Attribute) and isinstance(ch.ctx, ast.Load):
                c = chain(ch)
                if c:
                    kind, descend = classify_chain(*c), False
                elif ch.attr in TRANSC and not series0(ch.value):
                    kind = "." + ch.attr
            elif isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.MatMult):
                kind = "@"
            elif isinstance(ch, ast.AugAssign) and isinstance(ch.op, ast.MatMult):
                kind = "@="
            elif isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.Pow):
                kind = pow_kind(ch.left, ch.right)
            elif isinstance(ch, ast.AugAssign) and isinstance(ch.op, ast.Pow):
                kind = pow_kind(ch.target, ch.value)
            elif isinstance(ch, ast.Call) and isinstance(ch.func, ast.Name):
                n = ch.func.id
                if n in ("eval", "exec", "__import__", "compile", "pow"):
                    kind = n + "()"
                elif n in ("getattr", "hasattr") and len(ch.args) >= 2:
                    a1 = ch.args[1]
                    if not (isinstance(a1, ast.Constant) and isinstance(a1.value, str)):
                        kind = n + " with a computed name"
                    elif a1.value in TRANSC:
                        kind = f'{n} of "{a1.value}"'
            if kind:
                out.append((ch.lineno, func or "<module>", kind, ast.unparse(ch)[:70]))
            if descend:
                walk(ch, f)
            elif isinstance(ch, ast.Attribute):
                pass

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
    """(sites outside EXEMPT, the EXEMPT keys that were used); the narrowest key that fits is used"""
    bad, exempt_used = [], set()
    for base, line, func, kind, snip in hits:
        key = next((k for k in ((base, func, kind), (base, func), (base, None)) if k in EXEMPT), None)
        if key:
            exempt_used.add(key)
        else:
            bad.append((base, line, func, kind, snip))
    return bad, exempt_used


def unscanned(files):
    """the scripts with a main that are outside the closure of ENTRIES"""
    out = []
    for f in sorted(os.listdir(HERE)):
        if f.endswith(".py") and f not in SKIP_FILES and os.path.join(HERE, f) not in files:
            src = open(os.path.join(HERE, f), encoding="utf-8").read()
            if "__name__ == \"__main__\"" in src or "__name__ == '__main__'" in src:
                out.append(f)
    return out


def main():
    files = closure(ENTRIES)
    hits = scan(files)
    bad, used = classify(hits)
    stale = set(EXEMPT) - used
    for b in bad:
        print("SITE LEFT: %s:%d in %s: %s  %s" % b)
    for k in sorted(stale, key=str):
        print(f"STALE EXEMPTION: {k} matches no site")
    out = unscanned(files)
    print(f"check_la_sites: {len(files)} files, {len(hits)} sites, {len(hits) - len(bad)} exempt, {len(bad)} left, "
          f"{len(stale)} stale exemptions; {len(out)} scripts with a main are outside the scan (the claim does not cover them)")
    return 1 if (bad or stale) else 0


# one planted violation per kind: (group, label, source). Every one must be found. The groups are those of the independent
# review of 8656b9ab (comment 7374707002) and a few more.
PLANTS = [
    ("1 ball sin, cos, exp", "x.sin()", "def f(x):\n    return x.sin()\n"),
    ("1 ball sin, cos, exp", "x.cos()", "def f(x):\n    return x.cos()\n"),
    ("1 ball sin, cos, exp", "x.exp()", "def f(x):\n    return x.exp()\n"),
    ("2 an alias of numpy or scipy", "import numpy as xp; xp.linalg.inv(A)", "import numpy as xp\ndef f(A):\n    return xp.linalg.inv(A)\n"),
    ("2 an alias of numpy or scipy", "from numpy.linalg import qr", "from numpy.linalg import qr\n"),
    ("2 an alias of numpy or scipy", "import numpy.linalg as nl", "import numpy.linalg as nl\ndef f(A):\n    return nl.qr(A)\n"),
    ("2 an alias of numpy or scipy", "from numpy import linalg", "from numpy import linalg\ndef f(A):\n    return linalg.qr(A)\n"),
    ("2 an alias of numpy or scipy", "import scipy.linalg as sl", "import scipy.linalg as sl\ndef f(A):\n    return sl.lu_factor(A)\n"),
    ("2 an alias of numpy or scipy", "from math import exp", "from math import exp\ndef f(x):\n    return exp(x)\n"),
] + [("3 numpy.linalg", f"np.linalg.{n}", f"import numpy as np\ndef f(A):\n    return np.linalg.{n}(A)\n")
     for n in ("qr", "norm", "inv", "solve", "eig", "svd", "eigvals", "eigh", "cond", "det", "pinv", "lstsq")] + [
    ("4 a product", "np.dot", "import numpy as np\ndef f(A):\n    return np.dot(A, A)\n"),
    ("4 a product", "np.matmul", "import numpy as np\ndef f(A):\n    return np.matmul(A, A)\n"),
    ("4 a product", "np.einsum", "import numpy as np\ndef f(A):\n    return np.einsum('ij,jk', A, A)\n"),
    ("4 a product", "A.dot(A)", "def f(A):\n    return A.dot(A)\n"),
    ("4 a product", "A @ A", "def f(A):\n    return A @ A\n"),
    ("4 a product", "A @= A", "def f(A):\n    A @= A\n"),
    ("5 a numpy ufunc", "np.exp", "import numpy as np\ndef f(A):\n    return np.exp(A)\n"),
    ("5 a numpy ufunc", "np.sin", "import numpy as np\ndef f(A):\n    return np.sin(A)\n"),
    ("5 a numpy ufunc", "np.power", "import numpy as np\ndef f(A):\n    return np.power(A, 3)\n"),
    ("5 a numpy ufunc", "np.sum", "import numpy as np\ndef f(A):\n    return np.sum(A)\n"),
    ("5 a numpy ufunc", "np.abs (hypot on a complex array)", "import numpy as np\ndef f(A):\n    return np.abs(A)\n"),
    ("5 a numpy ufunc", "np.sqrt (csqrt on a complex array)", "import numpy as np\ndef f(A):\n    return np.sqrt(A)\n"),
    ("5 a numpy ufunc", "np.sign (z / |z| on a complex array)", "import numpy as np\ndef f(A):\n    return np.sign(A)\n"),
    ("5 a numpy ufunc", "np.absolute", "import numpy as np\ndef f(A):\n    return np.absolute(A)\n"),
    ("6 libm", "math.exp", "import math\ndef f(x):\n    return math.exp(x)\n"),
    ("6 libm", "math.log", "import math\ndef f(x):\n    return math.log(x)\n"),
    ("6 libm", "math.acos", "import math\ndef f(x):\n    return math.acos(x)\n"),
    ("6 libm", "math.pow", "import math\ndef f(x):\n    return math.pow(x, 0.37)\n"),
    ("7 a float power", "A ** 0.37", "def f(A):\n    return A ** 0.37\n"),
    ("7 a float power", "(0.92 * r) ** 2", "def f(r):\n    return (0.92 * r) ** 2\n"),
    ("7 a float power", "float(x) ** 2", "def f(x):\n    return float(x) ** 2\n"),
    ("7 a float power", "x **= 0.5", "def f(x):\n    x **= 0.5\n"),
    ("7 a float power", "pow(a, b)", "def f(a, b):\n    return pow(a, b)\n"),
    ("8 getattr", 'getattr(x, "cos")()', 'def f(x):\n    return getattr(x, "cos")()\n'),
    ("8 getattr", "getattr(x, name)()", "def f(x, name):\n    return getattr(x, name)()\n"),
    ("9 a bare reference", "f = x.exp", "def g(x):\n    f = x.exp\n    return f()\n"),
    ("9 a bare reference", "f = np.linalg.qr", "import numpy as np\ndef g():\n    f = np.linalg.qr\n    return f\n"),
    ("9 a bare reference", "f = math.exp", "import math\ndef g():\n    f = math.exp\n    return f\n"),
    ("10 another ball function", "z.log()", "def f(z):\n    return z.log()\n"),
    ("10 another ball function", "z.gamma()", "def f(z):\n    return z.gamma()\n"),
    ("10 another ball function", "x.atan()", "def f(x):\n    return x.atan()\n"),
    ("10 another ball function", "z.hypgeom_u(a, b)", "def f(z, a, b):\n    return z.hypgeom_u(a, b)\n"),
    ("11 a ball power", "acb(x) ** acb(y)", "def f(x, y):\n    return acb(x) ** acb(y)\n"),
    ("11 a ball power", "acb(2) ** (-s)", "def f(s):\n    return acb(2) ** (-s)\n"),
]
# what must not be reported: the replacements, exact operations, constants, and the documented limit
NOT_PLANTS = [
    ("la.cexp(z)", "def f(z):\n    return la.cexp(z)\n"),
    ("mp.exp(x) (mpmath is pure Python)", "def f(x):\n    return mp.exp(x)\n"),
    ("np.array, np.pi, np.fabs, np.round", "import numpy as np\ndef f(x):\n    return np.fabs(np.round(np.array([x]) * np.pi))\n"),
    ("math.sqrt (real arguments only, correctly rounded)", "import math\ndef f(x):\n    return math.sqrt(x)\n"),
    ("a series exp with constant term 0", "def f(c):\n    return acb_series([0, c], prec=3).exp()\n"),
    ("Fraction(0.9) ** k: exact rational arithmetic", "def f(k):\n    return float(Fraction(0.9) ** k)\n"),
    ("2.0 ** (-30), (-1) ** i: exact", "def f(i):\n    return 2.0 ** (-30) + (-1) ** i + 2.0 ** (-i)\n"),
    ("getattr(self, 'hmax', 1.0): a plain attribute", "def f(self):\n    return getattr(self, 'hmax', 1.0)\n"),
    ("R ** j and z ** z: no visible types (documented limit)", "def f(R, j, z):\n    return R ** j + z ** z\n"),
    ("a method named like a replacement in la: la.sin(x)", "def f(x):\n    return la.sin(x)\n"),
]


def selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    groups = {}
    for grp, label, src in PLANTS:
        groups.setdefault(grp, []).append((label, bool(sites(ast.parse(src)))))
    for grp, items in groups.items():
        missed = [lab for lab, found in items if not found]
        check(f"planted group {grp}: all {len(items)} found" + (f" (missed: {missed})" if missed else ""), not missed)
    check(f"{len(groups)} groups, {len(PLANTS)} planted violations, all found", all(found for it in groups.values() for _, found in it))
    wrongly = [lab for lab, src in NOT_PLANTS if sites(ast.parse(src))]
    check(f"{len(NOT_PLANTS)} things that are not sites are not reported" + (f" (reported: {wrongly})" if wrongly else ""), not wrongly)
    check("a planted site in a certified function is an error, in an exempt one it is not, and a kind-specific exemption holds only "
          "for its kind",
          classify([("validated_int.py", 1, "f", ".exp", "x")])[0] and classify([("certify_M.py", 1, "plan", "@", "x")])[0]
          and not classify([("certify_M.py", 1, "plan", "np.linalg.svd", "x")])[0]
          and not classify([("certify_M.py", 1, "krawczyk_test", "np.linalg.svd", "x")])[0]
          and classify([("certify_M.py", 1, "krawczyk_test", "np.linalg.qr", "x")])[0])
    files = closure(ENTRIES)
    bad, used = classify(scan(files))
    check("the repository has no site left outside the exemptions", not bad)
    check("every exemption matches a real site", not (set(EXEMPT) - used))
    p = os.path.join(HERE, "validated_int.py")
    for what, code in (("a ball exp", "z.exp()"), ("np.linalg.svd", "np.linalg.svd(z)"), ("a float power", "z ** 0.37"), ("getattr", "getattr(z, 'cos')()")):
        mutated = dict(files)
        mutated[p] = ast.parse(open(p, encoding="utf-8").read() + f"\ndef planted(z):\n    return {code}\n")
        check(f"control: {what} added to a certified module is reported", classify(scan(mutated))[0])
    q = os.path.join(HERE, "fixed_point_M_b.py")
    mutated = dict(files)
    mutated[q] = ast.parse(open(q, encoding="utf-8").read() + "\ndef stored_set(z):\n    return z.exp()\n")
    check("control: a site added to stored_set (the one function of fixed_point_M_b.py that the start cover reads) is reported",
          any(b[0] == "fixed_point_M_b.py" and b[2] == "stored_set" for b in classify(scan(mutated))[0]))
    # the structure block of certify_M2_fd.py (A_M2 6.4): each call that was routed through la.py, put back as it was
    fd = os.path.join(HERE, "certify_M2_fd.py")
    src = open(fd, encoding="utf-8").read()
    for what, new, old in (("the inverse", "la.inv(D1)", "np.linalg.inv(D1)"), ("the product Dg T", "la.matmul(Dg, T)", "Dg @ T"),
                           ("the contraction", "la.matmul(Y, D2.reshape(m, m * m)).reshape(m, m, m)",
                            'np.einsum("ia,ajk->ijk", Y, D2)')):
        assert src.count(new) == 1, f"{new} is not in certify_M2_fd.py once: update this control with the code"
        mutated = dict(files)
        mutated[fd] = ast.parse(src.replace(new, old))
        check(f"control: {old} put back in place of {what} in certify_M2_fd.py structure is reported",
              any(b[0] == "certify_M2_fd.py" and b[2] == "structure" for b in classify(scan(mutated))[0]))
    # the block structure that plan prints (the Schur complement of #1158): each call routed through la.py, put back as it was
    cm = os.path.join(HERE, "certify_M.py")
    src = open(cm, encoding="utf-8").read()
    for what, new, old in (("the leakage L", "la.matmul(DoH, la.inv(DHH))", "DoH @ np.linalg.inv(DHH)"),
                           ("the Schur complement S", "la.inv(la.inv(D)[np.ix_(o, o)])", "Doo - L @ DHo"),
                           ("the tilt C", "-la.solve(DHH, DHo)", "-np.linalg.solve(DHH, DHo)"),
                           ("the condition of Dg", "svmax(D) * svmax(la.inv(D))", "np.linalg.cond(D)")):
        assert src.count(new) == 1, f"{new} is not in certify_M.py once: update this control with the code"
        mutated = dict(files)
        mutated[cm] = ast.parse(src.replace(new, old))
        check(f"control: {old} put back in place of {what} in certify_M.py plan is reported",
              any(b[0] == "certify_M.py" and b[2] == "plan" for b in classify(scan(mutated))[0]))
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(selftest() if "--selftest" in sys.argv else main())
