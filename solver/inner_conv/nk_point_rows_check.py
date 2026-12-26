#!/usr/bin/env python3
"""nk_point_rows_check.py CENTRE.json J M [--old=FILE.py] [options of nk_point.py]: Matrices.sweep leaves out the rows below a piece's first power (#361).

The matrices V, the chain on the moduli (weighted, for weights 1 and for random ones), its step count, what is left of E's derivative and every number of Point.bounds must have the same bits as those of the same
code on whole arrays (Whole), and with --old those of another nk_point.py, such as the one before the change. CENTRE is any saved center, at D = infinity or at a finite D. Exit 0 if every bit is equal.
--whole=0 leaves out the first comparison. --mutate=low leaves out one row more, the one that B fills, and must fail.
The chain on the moduli runs in real numbers here, in complex ones in b58842676. Its numbers can differ in the last bit then (2e-16 of an entry in V's cut case on OpenBLAS, errV with
Apple's Accelerate), and --old reports that as a difference. Times are CPU times."""
import importlib.util
import json
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb

import nk_point
from nk_point import Matrices, Point, kw


class Whole(Matrices):
    lo = property(lambda s: 0, lambda s, v: None)


def numbers(module, cls, f, J, M):
    D = json.load(open(f))["D"]
    e = 0 if D == "inf" else 1 / (Fraction(D) - 2)
    pt = module.Point(arb(0) if D == "inf" else arb(e.numerator) / e.denominator, Fraction(kw.get("rho", "41/1024")), J, M, lambda *v: None)
    full, w, Eh = pt.load(f)
    pt.defect(pt.real(full), w, Eh, True, 5)
    pt.st.derivative_fields()
    spent = []

    def timed(*v):
        t = time.process_time()
        out = cls(*v)
        spent.append(time.process_time() - t)
        return out

    keep, module.Matrices = module.Matrices, timed
    try:
        o = pt.bounds()
    finally:
        module.Matrices = keep
    mt = pt.mt
    t = time.process_time()
    wt = np.random.default_rng(7).random(len(mt.jr))
    out = dict(V=mt.V, moduli=mt.weighted(np.ones(len(wt))), moduli_random=mt.weighted(wt), steps=np.array(mt.m_it), rest=np.array(mt.rem), inverse=pt.X)
    out.update({f"bounds {k}": np.array(v) for k, v in o.items() if isinstance(v, (int, float, np.ndarray))})
    return D, out, spent[-1], (time.process_time() - t) / 2


def off(a, b):
    """the largest difference relative to the entry, or to the largest entry of a matrix"""
    if a.shape != b.shape: return np.inf
    size = np.abs(b).max() if b.ndim > 1 else np.where(b == 0, 1, np.abs(b))
    return float(np.max(np.abs(a - b) / size))


def main():
    f, J, M = [v for v in sys.argv[1:] if not v.startswith("--")][:3]
    runs = [("whole arrays", nk_point, Whole)] if kw.get("whole", "1") == "1" else []
    if "old" in kw:
        spec = importlib.util.spec_from_file_location("old_nk_point", kw["old"])
        old = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(old)
        runs.append((kw["old"], old, old.Matrices))
    D, new, form, weigh = numbers(nk_point, Matrices, f, int(J), int(M))
    ok = True
    for name, module, cls in runs:
        _, ref, form_ref, weigh_ref = numbers(module, cls, f, int(J), int(M))
        differ = [k for k in ref if k not in new or ref[k].shape != new[k].shape or not np.array_equal(ref[k], new[k], equal_nan=False)]
        ok &= not differ and set(ref) == set(new)
        print(f"D {D}, J {J}, M {M}, V {ref['V'].shape}, {int(ref['steps'])} steps: {len(ref)} arrays and numbers against {name}: {'every bit equal' if not differ else 'DIFFERENT: ' + ', '.join(f'{k} ({off(new[k], ref[k]):.0e})' for k in differ)}")
        print(f"    CPU time: V {form_ref:.2f} s, now {form:.2f} s ({100 * (form / form_ref - 1):+.0f} %); chain on the moduli {weigh_ref:.2f} s, now {weigh:.2f} s ({100 * (weigh / weigh_ref - 1):+.0f} %)")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
