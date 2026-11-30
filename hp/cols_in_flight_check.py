"""A build's check of form S's columns in flight (#1119): Solver.set_cols_in_flight(c) must not change a bit of the
Jacobian's columns, of the full Jacobian or of the Newton step, in double- and quad-double (and octo-double with one
tangent), with the relaxed horizon sums on; the control (mutate 58, the last chunk's last column left unplaced) must
change them.

    PYTHONPATH=<site> python3 cols_in_flight_check.py STATE [KS [THREADS]]      (from hp/; exit 1 on FAIL)
"""
import os
import sys

os.environ["HP_HORIZON_RELAXED"] = "1"

import numpy as np  # noqa: E402

import hpkernel  # noqa: E402
from form_s import make_solver_s  # noqa: E402
from octo_corrector import load_o  # noqa: E402
import mpmath as mp  # noqa: E402

print("hpkernel", hpkernel.__file__, flush=True)
z8, m = load_o(sys.argv[1])
ks = int(sys.argv[2]) if len(sys.argv) > 2 else 300
thr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
with mp.workdps(60):
    D = mp.mpf(m["D_str"])
M = int(m["M"])
s = make_solver_s(D, M, list(m["nodes"]), kfreeze=int(m.get("kfreeze", 3)), kt=int(m["kt"]), kc=int(m["kc"]), ks=ks,
                  threads=thr, segs=m["segs"], mob=float(m.get("hmob") or 0.0))
if not hasattr(s, "set_cols_in_flight"):
    sys.exit("FAIL: this hpkernel has no set_cols_in_flight")
n = s.size_s
heavy = list(range(n - 1 - M, n))  # m_h's M columns and Delta: the tasks that reach the horizon series
light = [0, 1, M, 3 * M + 5, n - 2 - M]
cols = light[:2] + heavy + light[2:]  # a light column on each side, so the placement is checked
rows = list(range(n))


def bits(a):
    return np.ascontiguousarray(a, dtype=np.float64).view(np.uint64)


def same(a, b):
    return len(a) == len(b) and all(np.array_equal(bits(x), bits(y)) for x, y in zip(a, b))


def zs(parts):
    return [np.ascontiguousarray(z8[q]) for q in range(parts)]


def run(parts, c, mut=0, tang=None):
    """(the columns, the full Jacobian, the Newton step's dz) at `parts` parts with c columns in flight"""
    s.set_cols_in_flight(c)
    z = zs(parts)
    sub = s.jacobian_sub_s(z, rows, cols, mut)
    J = s.jacobian_s(z, mut) if tang is None else s.jacobian_s(z, mut, tang)
    dz = s.newton_s(z, mut)[0] if parts < 8 and not mut else None  # the control's Jacobian is singular
    return sub, J, dz


ok = True
for parts, tang in ((2, None), (4, None), (8, 1)):
    ref = run(parts, 0, tang=tang)
    for c in (1, 2, 4, 8, len(heavy), len(heavy) + 1):
        got = run(parts, c, tang=tang)
        good = same(ref[0], got[0]) and same(ref[1], got[1]) and (ref[2] is None or same(ref[2], got[2]))
        ok &= good
        print(f"{parts} parts, {c:2d} columns in flight: columns, Jacobian{'' if ref[2] is None else ', Newton step'} "
              f"bitwise the unchunked ones: {'PASS' if good else 'FAIL'}", flush=True)
    bad = run(parts, 2, mut=58, tang=tang)
    differ = not same(ref[0], bad[0]) and not same(ref[1], bad[1])
    ok &= differ
    print(f"{parts} parts, control (mutate 58): columns and Jacobian differ: {'PASS' if differ else 'FAIL'}", flush=True)
# the octo-double Jacobian with two tangents forms its columns in pairs: it refuses columns in flight
s.set_cols_in_flight(2)
try:
    s.jacobian_s(zs(8), 0, 2)
    refused = False
except ValueError as e:
    refused = "octo_tangents 1" in str(e)
ok &= refused
print(f"8 parts, 2 tangents, 2 columns in flight refused: {'PASS' if refused else 'FAIL'}", flush=True)
s.set_cols_in_flight(0)
print(f"D {float(D):g} ks {ks} threads {thr}, {len(heavy)} horizon columns: {'PASS' if ok else 'FAIL'}", flush=True)
sys.exit(0 if ok else 1)
