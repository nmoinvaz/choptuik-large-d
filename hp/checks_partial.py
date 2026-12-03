#!/usr/bin/env python3
"""check_numbers.py's checks one by one, for a machine that cannot import every check's dependency (#1165).

    python3 hp/checks_partial.py [--selftest] [--root=DIR]

check_numbers.py stops at the first check whose import fails (hopf_law needs hpkernel, a Rust build). This runs every
check on its own: one that raises ImportError is "unavailable" (not a pass), one that raises anything else is an error,
the rest are evaluated by check_numbers.evaluate. With --selftest every available item must also reject a value shifted
by one unit. --root runs another tree's check_numbers.py, for example an export of the base commit. Exit 1 if an
available check fails, errors, or (selftest) a shift is not caught.
"""
import importlib
import os
import sys
import time

opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
root = os.path.abspath(opt.get("root", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")))
sys.path.insert(0, root)
os.chdir(root)
C = importlib.import_module("check_numbers")
assert os.path.samefile(os.path.dirname(os.path.abspath(C.__file__)), root), C.__file__

selftest = "--selftest" in sys.argv
n_ok = n_bad = n_unavail = n_err = n_items = caught = 0
for fn in C.CHECKS:
    t0 = time.time()
    try:
        items = fn()
    except ImportError as e:
        n_unavail += 1
        print(f"{fn.__name__:28s} unavailable: {type(e).__name__}: {str(e)[:60]}", flush=True)
        continue
    except Exception as e:                                           # noqa: BLE001
        n_err += 1
        print(f"{fn.__name__:28s} ERROR: {type(e).__name__}: {str(e)[:100]}", flush=True)
        continue
    bad = C.evaluate(items)
    n_items += len(items)
    n_bad += len(bad)
    n_ok += len(items) - len(bad)
    line = f"{fn.__name__:28s} {len(items) - len(bad)} of {len(items)} pass  ({time.time() - t0:.1f} s)"
    if selftest:
        miss = [it[0] for it in items if not C.evaluate([it], shift=True)]
        caught += len(items) - len(miss)
        line += f"; shift caught {len(items) - len(miss)} of {len(items)}"
        for m in miss:
            line += f"\n   selftest: a one-unit shift is NOT caught: {m}"
    print(line, flush=True)
    for label, v, q, unit, missing in bad:
        print(f"   FAIL {label}: computed {v!r}, quoted {q!r} (unit {unit:g})" + (f"; text missing: {missing}" if missing else ""))
print(f"{len(C.CHECKS)} checks: {len(C.CHECKS) - n_unavail - n_err} ran, {n_unavail} unavailable, {n_err} errors; "
      f"{n_ok} of {n_items} items pass" + (f"; selftest: {caught} of {n_items} shifts caught" if selftest else ""))
sys.exit(1 if (n_bad or n_err or (selftest and caught != n_items)) else 0)
