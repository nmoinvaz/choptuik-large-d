"""scan2.py A W ABSF3 NAME RHO J: a further solution from its A, w and |F3|, phases of F3 tried in turn, M 3 then 5, 7, 9"""
import sys, time
import numpy as np
from conv_series import Sys, newton, report, W0
from finite import lift
A0, w0, f3, name = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; rho, J = float(sys.argv[5]), int(sys.argv[6]); best = None
s = Sys(3, J, rho); s.grow = 1e9
for ph in np.arange(0, 2 * np.pi, np.pi / 12):
    x = s.forward(A0, w0 * W0, [f3 / 2 * np.exp(1j * ph)]); r = np.linalg.norm(s.res(x))
    if best is None or r < best[0]: best = (r, ph, x)
print(f"{name}: best phase {best[1]:.2f}, start |R| {best[0]:.1e}", flush=True); x = best[2]
for M in (3, 5, 7, 9):
    t = Sys(M, J, rho); x = lift(s, x, t); s = t; t0 = time.time(); x, r = newton(s, x, it=25, show=False); A, w, R = report(s, x); D, _ = s.unpack(x)
    print(f"{name} M {M} J {J} rho {rho}: |R| {r:.0e}  A {A:.9f}  w/w0 {w/W0:.9f}  Delta {2*np.pi/w:.9f}  R_u {R:.3f} F3/F1 {abs(D[0,s.L+3])/abs(D[0,s.L+1]):.4f}  {time.time()-t0:.0f} s", flush=True)
    np.save(f"z_{name}_{M}_{J}.npy", x)
    if r > 1e-8: break
