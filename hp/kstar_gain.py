"""Delta's gain sum |J^-T e_Delta| of a saved state's system at kfreeze K (#1098's residual bound at k*), with J the
quad-double Jacobian solved in quad-double (multidouble's QDLu) and, for comparison, in double-double; the system is
form S at kfreeze K without held values (the target system of release_ls at kmax K). With the octo-double residual,
gain x max |F| is Delta's first-order error bound.

    python3 hp/kstar_gain.py STATE [--kfreeze 15] [--threads 2]

The last line reads "gain_qd G F_od F" for the scripts that call it: the k* stage (kstar_stage.sh of I1098-mac-a/tools in the
raw-data repository) takes err_resid's gain from it at the tail's final state, and writes it to the stage's kstar.json, which
ladder_record.py --kstar_json reads. hp/kstar_gain_check.py reproduces one stored kstar.json's gain.

It is hp/gainq.py's computation, line for line: the same system, the same quad-double solve, the same gain. They differ in the
default kfreeze (15 here, 13 there) and in the last line's digits (6 here, 15 there). kstar_gain_check.py runs both on one state.

Provenance: I1098-mac-a/tools/kstar_gain.py of the raw-data repository, added in b53380d34 (2026-11-26, git blob e74b4fc7), with
the k* stage. One change here: the folder of this file is put on sys.path, where the original relied on PYTHONPATH (SITE:HP) for
form_s and hpkernel.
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
kf, thr = int(opt.get("--kfreeze", "15")), int(opt.get("--threads", "2"))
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
gd = np.asarray(dd_solve(np.ascontiguousarray(np.asarray(J[0]).T), np.ascontiguousarray(np.asarray(J[1]).T), eD,
                         np.zeros(L))[0])
G = float(np.abs(g).sum())
print(f"D {float(D):g} (kfreeze {kf}): od max |F| {nF:.3e}; Delta's gain {G:.4e} (qd solve), {np.abs(gd).sum():.4e} "
      f"(dd solve); first-order bound {G * nF:.2e} ({time.time() - t0:.0f} s)", flush=True)
print(f"gain_qd {G:.6e} F_od {nF:.6e}", flush=True)
