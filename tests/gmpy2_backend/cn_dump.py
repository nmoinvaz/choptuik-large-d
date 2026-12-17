"""Run check_numbers.main() with the given arguments and log every value it evaluates.

    python cn_dump.py <repo root> <values log> <meta file> [check_numbers arguments...]

Each item that main() hands to evaluate() unshifted (the natural checks and the input mutations) and each item that
run_items() returns (the forced-precision runs of --order and --selftest) goes to the values log as one line, in the
order main() meets them. The meta file gets mpmath's backend and the package versions, kept apart so that the log
of one backend can be diffed against the other's. The exit status is main()'s.
"""
import os
import sys

root, out, meta, *args = sys.argv[1:]
sys.path.insert(0, root)
sys.argv = [os.path.join(root, "check_numbers.py")] + args

import mpmath  # noqa: E402
import mpmath.libmp  # noqa: E402

with open(meta, "w") as f:
    try:
        import gmpy2
        g = f"{gmpy2.version()} ({gmpy2.mp_version()})"
    except ImportError:
        g = "not importable"
    import flint
    import sympy
    from sympy.external.gmpy import GROUND_TYPES
    f.write(f"python {sys.version.split()[0]}\nexecutable {sys.executable}\nMPMATH_NOGMPY {os.environ.get('MPMATH_NOGMPY')!r}\n"
            f"mpmath {mpmath.__version__} backend {mpmath.libmp.BACKEND}\ngmpy2 {g}\n"
            f"python-flint {flint.__version__} FLINT {flint.__FLINT_VERSION__}\nsympy {sympy.__version__} ground types {GROUND_TYPES}\n"
            f"args {args}\n")

import check_numbers as cn  # noqa: E402

log = open(out, "w")
_evaluate, _run_items = cn.evaluate, cn.run_items


def evaluate(items, shift=False):
    if not shift:
        for label, val, q, unit, _txt in items:
            log.write(f"eval\t{label}\t{val!r}\t{q!r}\t{unit!r}\n")
    return _evaluate(items, shift)


def run_items(names=None, dps=None, fprec=None, no_own=()):
    got = _run_items(names, dps, fprec, no_own)
    for c, label, v in got:
        log.write(f"run\tdps={dps}\tfprec={fprec}\tno_own={sorted(no_own)}\t{c}\t{label}\t{v}\n")
    return got


cn.evaluate, cn.run_items = evaluate, run_items
try:
    cn.main()
    code = 0
except SystemExit as e:
    code = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    if not isinstance(e.code, int) and e.code is not None:
        print(e.code, file=sys.stderr)
finally:
    log.close()
sys.exit(code)
