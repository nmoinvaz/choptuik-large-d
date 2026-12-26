#!/usr/bin/env python3
"""mode_size.py CENTER.json J M TJ [MODES] [--out=FILE]: the three exact modes alone in mode_dd.py's double-double block (J, M), to size the block (#361).
The chord Newton iteration of mode_dd.refine is started at z = i from the closed-form eigenvector of mode_second.py, not from a float64 eigenvalue.  Prints for
each mode the residual of the exact vector in the block and the block's eigenvalue reached, with its distance from i.  A measurement: no count, no verdict."""
import json
import sys
import time

import numpy as np

import mode_dd as D
import mode_second as S

args = [a for a in sys.argv[1:] if not a.startswith("--")]
kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
path, J, M, tj = args[0], int(args[1]), int(args[2]), float(args[3])
modes = [int(x) for x in (args[4] if len(args) > 4 else "0,1,2").split(",")]

C = D.Center(path, "")
B = D.Block(C, J, M, tj, "")
B64 = B.floats()
t = time.time()
S.kw["direct"] = "1"
F = S.fld(path)
cf = S.closed_forms(F)
print(f"float64 fields and closed forms in {time.time() - t:.0f} s", flush=True)
mu = np.arange(-M, M + 1, 2)
jr = np.repeat(np.arange(J + 1), len(mu))
s = np.sqrt(2 * (jr + 1) / F["rho"])
d = tj ** jr.astype(float)
real_start = D.start
out = []
for i in modes:
    h, k = cf[i]
    hv = h[:J + 1, S.MF + mu].ravel() / d
    kv = k[:J + 1, S.MF + mu].ravel() / s / d
    n = np.linalg.norm(np.concatenate([hv, kv]))
    hv, kv = hv / n, kv / n
    A, Cc, Q, _, d2 = B64
    r = np.concatenate([A @ hv + Cc @ kv - i * hv, Q @ hv - (d2 + i) * kv])
    D.start = lambda B_, B64_, z0, hv=hv, kv=kv: (hv.copy(), kv.copy(), float("nan"))
    t = time.time()
    z, hh, kk, info = D.refine(B, B64, complex(i))
    lam = complex(info["re"], info["im"])
    err = abs(complex((info["re"] - i) + info["re_lo"], info["im"] + info["im_lo"]))
    # how much of the converged vector is the exact one (1 = the same direction)
    v = np.concatenate([D.ctop(hh), D.ctop(kk)])
    overlap = float(abs(np.vdot(np.concatenate([hv, kv]), v)) / np.linalg.norm(v))
    rec = dict(J=J, M=M, tj=tj, mode=i, residual_exact=float(np.linalg.norm(r)), re=lam.real, im=lam.imag, error=err, overlap=overlap,
               step=info["step"], converged=info["converged"], factorizations=info["factorizations"])
    out.append(rec)
    print(f"mode {i}: residual of the exact vector in the block {rec['residual_exact']:.2e}; block eigenvalue {lam.real:+.12f}{lam.imag:+.6e}i, error {err:.3e}, "
          f"overlap {overlap:.6f}, step {info['step']:.1e}, {info['factorizations']} LU, {time.time() - t:.0f} s{'' if info['converged'] else '  NOT CONVERGED'}", flush=True)
    if "out" in kw:
        json.dump(dict(center_sha256=C.sha, rows=out), open(kw["out"], "w"), indent=1)
