"""Delta's gain sum |J^-T e_Delta| of a saved state's system (#1098's residual bound), with J the quad-double Jacobian
solved in quad-double (QDLu) and, for comparison, in double-double: the full system (kfreeze 13, or --kfreeze K)
without held values. With the octo-double residual, gain max |F| is Delta's first-order error bound.

    python3 hp/gainq.py STATE [--kfreeze 13] [--threads 2]

STATE is a form-S state (octo_corrector.load_o), e.g. I1098-mac-a/ladder_records/D300/release_ls_h31_D300.0000.npz of the
raw-data repository. The last line prints "gain_qd G F_od F" for scripts that read it. The gain of every ladder record's
err_resid (ladder_record.py --gain) comes from this script; hp/gainq_check.py reproduces one stored record's.

Provenance: I1098-mac-a/gainq.py of the raw-data repository, added in 7737ea2a1 (2026-11-26, git blob 2b7cf4c2), written on the
Mac for #1098 and run on the mm5 and dh610 machines for the records' gains. Two changes here: its sys.path line named a directory
of a Claude worktree on that Mac (.../agent-a3b9be47f38a490b5/hp) and is this file's folder now, and the last line prints 15
digits. The k* stage's copy, I1098-mac-a/tools/kstar_gain.py (default --kfreeze 15), is the same computation: on D 300's final
state at kfreeze 13 it prints the same gain and |F| as this file to the 7 digits it prints.

Reproduction. gainq_check.py runs it on D 300's final state at kfreeze 13 and 15 and compares with the stored record: 7.53e24 and
7.7459e27. On win2 (AVX2 hpkernel, multidouble 6.8.0) it gives 7.531293e24 and 7.745882e27, equal to those digits.

What can differ by build. The Jacobian's entries come from the form-S kernel (fastmul6 or fastmul7, SIMD width) and the
quad-double LU sums them in an order that a build may change: both can move the last bits of the gain. Measured: the thread count
does not (D 300, kfreeze 13: 7.531292793344176e24 at 1, 2 and 4 threads, 126, 66 and 36 s). Not measured: other kernels and
SIMD widths beyond the five digits the stored gains carry. The double-double solve printed beside is not a check of the
quad-double one: at D 300 it gives 4.07e25 and 5.33e23 against 7.53e24 and 7.75e27, so the records use the quad-double gain.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp  # noqa: E402
from multidouble import QDLu, dd_solve  # noqa: E402

from form_s import make_solver_s  # noqa: E402
from octo_corrector import load_o  # noqa: E402

args = sys.argv[1:]
path = args[0]
opt = dict(zip(args[1::2], args[2::2]))
kf, thr = int(opt.get("--kfreeze", "13")), int(opt.get("--threads", "2"))
z8, meta = load_o(path)
with mp.workdps(60):
    D = mp.mpf(meta["D_str"])
kw = dict(kt=int(meta.get("kt", 36)), kc=int(meta["kc"]), ks=int(meta["ks"]), threads=thr, segs=meta["segs"],
          mob=float(meta.get("hmob", 0.0) or 0.0))
s = make_solver_s(D, int(meta["M"]), list(meta["nodes"]), kfreeze=kf, **kw)
t0 = time.time()
F = s.residual_s([np.ascontiguousarray(z8[q]) for q in range(8)])
nF = float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())
J = s.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(4)])
L = s.size_s
eD = np.zeros(L)
eD[-1] = 1.0
gq = QDLu(*[np.ascontiguousarray(np.asarray(J[q]).T) for q in range(4)]).solve(eD, np.zeros(L), np.zeros(L), np.zeros(L))
g = np.asarray(gq[0]) + np.asarray(gq[1])
gd = np.asarray(dd_solve(np.ascontiguousarray(np.asarray(J[0]).T), np.ascontiguousarray(np.asarray(J[1]).T), eD, np.zeros(L))[0])
print(f"D {float(D):g} (kfreeze {kf}): od max |F| {nF:.3e}; Delta's gain {np.abs(g).sum():.4e} (qd solve), "
      f"{np.abs(gd).sum():.4e} (dd solve); first-order bound {np.abs(g).sum() * nF:.2e}; largest |g| entries at rows "
      f"{list(np.argsort(-np.abs(g))[:5])} ({time.time() - t0:.0f} s)", flush=True)
print(f"gain_qd {np.abs(g).sum():.15e} F_od {nF:.15e}", flush=True)
