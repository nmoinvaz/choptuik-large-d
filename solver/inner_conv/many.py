"""many.py RHO J M1,M2,... KIND: KIND first | second. Start from the stored zero (first) or its A, w, F3 (second); each M starts from the M before"""
import sys, time
import numpy as np
from conv_series import Sys, newton, report, W0
ST = {"first": (2.71923774123696, 1.00002556319904, [(0.148980081765815, 0.0147709109019162), (0.00842441670924801, 0.00151122567855478), (0.000474221876922253, 0.000121684325435764)]),
      "second": (3.7705945, 1.1285925, None)}
KN = {("first", 1): (2.5421480475, 0.7769940136), ("first", 3): (2.7264758856, 1.0156030948), ("first", 5): (2.7185791892, 0.9992284032), ("first", 7): (2.7192377412, 1.0000255632),
      ("second", 3): (3.7705945531, 1.1285924974), ("second", 5): (3.6619102406, 1.1029741827), ("second", 7): (3.6685430927, 1.0977175184), ("second", 9): (3.6686070589, 1.0989768110)}
rho, J, Ms, kind = float(sys.argv[1]), int(sys.argv[2]), [int(v) for v in sys.argv[3].split(",")], sys.argv[4]
A, w, H = ST[kind]; x = s = None
for M in Ms:
    t = Sys(M, J, rho)
    if x is None:
        f = [(c - 1j * b) / 2 for b, c in H]; x = t.forward(A, w * W0, f)
    else:
        P = np.zeros((J + 1, len(t.pos)), complex); P[:, :len(s.pos)] = s.unpack(x)[0][:-1, s.pos]; y = np.zeros(t.n + 1); y[:t.n:2] = P.real.ravel(); y[1:t.n:2] = P.imag.ravel(); y[t.n] = x[s.n]; x = y
    s = t; t0 = time.time(); r0 = np.linalg.norm(s.res(x)); x, r = newton(s, x, it=16, show=False); A, w, R = report(s, x); D, _ = s.unpack(x); L = s.L; k = KN.get((kind, M))
    h = [abs(D[0, L + m]) / abs(D[0, L + 1]) for m in range(3, min(M, 11) + 1, 2)]
    print(f"{kind} M {M:2d} J {J}: |R| {r0:.0e} -> {r:.0e}  A {A:.10f}  w/w0 {w/W0:.10f}  Delta {2*np.pi/w:.10f}  R_u {R:.3f}  F ratios {' '.join('%.1e' % v for v in h)}" + (f"  minus known {A-k[0]:+.0e} {w/W0-k[1]:+.0e}" if k else "") + f"  {time.time()-t0:.0f} s", flush=True)
    np.save(f"m_{kind}_{M}_{J}.npy", x)
    if r > 1e-8: break
