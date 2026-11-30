"""A build's check of form S's Jacobian with several tangents per evaluation (#1119 step 4, cut 2):
Solver.jacobian_s(z, tangents=n) forms n columns of a block from one evaluation (multidouble's Dun<n> at 2 parts,
Qun<n> at 4, Oun<2> at 8) and must not change a bit of the Jacobian or of the Newton step against one tangent, with
the relaxed horizon sums on (the step against the generic multisolver step on one tangent per column). The control
(mutate 25, each evaluation's tangents read in reverse order) must change them. n tangents with columns in flight
(set_cols_in_flight) must be refused, and one tangent with them must still give the one-tangent bits.

    PYTHONPATH=<site> python3 tangents_check.py STATE [KS [THREADS]]      (from hp/; exit 1 on FAIL)

PARTS=2,4 runs only those precisions (the 8-part Jacobians take about an hour each at ks 120; use a smaller ks).
"""
import os
import sys
import time

os.environ["HP_HORIZON_RELAXED"] = "1"

import numpy as np  # noqa: E402

import hpkernel  # noqa: E402
from form_s import make_solver_s  # noqa: E402
from octo_corrector import load_o  # noqa: E402
import mpmath as mp  # noqa: E402

MUT_TANGENT_ORDER = 25

print("hpkernel", hpkernel.__file__, flush=True)
z8, m = load_o(sys.argv[1])
ks = int(sys.argv[2]) if len(sys.argv) > 2 else 300
thr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
with mp.workdps(60):
    D = mp.mpf(m["D_str"])
M = int(m["M"])
s = make_solver_s(D, M, list(m["nodes"]), kfreeze=int(m.get("kfreeze", 3)), kt=int(m["kt"]), kc=int(m["kc"]), ks=ks,
                  threads=thr, segs=m["segs"], mob=float(m.get("hmob") or 0.0))
n_s = s.size_s


def bits(a):
    return np.ascontiguousarray(a, dtype=np.float64).view(np.uint64)


def same(a, b):
    return len(a) == len(b) and all(np.array_equal(bits(x), bits(y)) for x, y in zip(a, b))


def zs(parts):
    return [np.ascontiguousarray(z8[q]) for q in range(parts)]


ok = True
only = {int(q) for q in os.environ.get("PARTS", "2,4,8").split(",")}
for parts, ns in ((2, (2, 4, 8)), (4, (2, 4, 8)), (8, (2,))):
    if parts not in only:
        continue
    z = zs(parts)
    t0 = time.time()
    ref = s.jacobian_s(z, 0, 1)
    secs = {1: time.time() - t0}
    if parts < 8:
        # the Newton step's reference is the generic multisolver step on one tangent per column, which is what the
        # tangent steps run on (multishoot's own step forms the Jacobian and its LU by another route)
        s.set_cols_in_flight(1)
        step_ref = s.newton_s(z, 0, 1)
        s.set_cols_in_flight(0)
    for n in ns:
        t0 = time.time()
        J = s.jacobian_s(z, 0, n)
        secs[n] = time.time() - t0
        good = same(ref, J)
        ok &= good
        print(f"{parts} parts, {n} tangents: Jacobian bitwise one tangent's: {'PASS' if good else 'FAIL'} "
              f"({secs[n]:.1f} s against {secs[1]:.1f} s)", flush=True)
        if parts < 8:
            st = s.newton_s(z, 0, n)
            dz = same(step_ref[0], st[0])
            fs = same(step_ref[1], st[1])
            pr = step_ref[2:] == st[2:]
            ok &= dz and fs and pr
            print(f"{parts} parts, {n} tangents: Newton step bitwise one tangent's: dz {'PASS' if dz else 'FAIL'}, "
                  f"F {'PASS' if fs else 'FAIL'}, pivots {'PASS' if pr else 'FAIL'}", flush=True)
    n = ns[-1] if parts < 8 else 2
    bad = s.jacobian_s(z, MUT_TANGENT_ORDER, n)
    differ = not same(ref, bad)
    ok &= differ
    print(f"{parts} parts, control (mutate {MUT_TANGENT_ORDER}, {n} tangents): the Jacobian differs: "
          f"{'PASS' if differ else 'FAIL'}", flush=True)
    # one tangent with columns in flight is the one-tangent Jacobian; several are refused
    s.set_cols_in_flight(2)
    one = same(ref, s.jacobian_s(z, 0, 1))
    try:
        s.jacobian_s(z, 0, 2)
        refused = False
    except ValueError as e:
        refused = "tangent per column" in str(e)
    s.set_cols_in_flight(0)
    ok &= one and refused
    print(f"{parts} parts, 2 columns in flight: one tangent bitwise {'PASS' if one else 'FAIL'}, "
          f"2 tangents refused {'PASS' if refused else 'FAIL'}", flush=True)
# a count the lanes do not have is refused
try:
    s.jacobian_s(zs(2), 0, 3)
    refused = False
except ValueError as e:
    refused = "1, 2, 4 or 8" in str(e)
ok &= refused
print(f"2 parts, 3 tangents refused: {'PASS' if refused else 'FAIL'}", flush=True)
print(f"D {float(D):g} ks {ks} threads {thr}, size {n_s}: {'PASS' if ok else 'FAIL'}", flush=True)
sys.exit(0 if ok else 1)
