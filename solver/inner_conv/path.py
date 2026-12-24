"""path.py RHO START_NPY:M:J:RHO0 M:J,M:J,... TAG : continue a state through (M, J) steps"""
import sys, time
import numpy as np
from conv_series import Sys, newton, report, W0
rho = float(sys.argv[1]); f, M0, J0, r0 = sys.argv[2].split(":"); s = Sys(int(M0), int(J0), float(r0)); x = np.load(f); tag = sys.argv[4]
for step in sys.argv[3].split(","):
    M, J = (int(v) for v in step.split(":")); t = Sys(M, J, rho); D, w = s.unpack(x); P = np.zeros((J + 1, len(t.pos)), complex); a, b = min(J, s.J) + 1, min(len(s.pos), len(t.pos))
    P[:a, :b] = D[:a][:, s.pos[:b]] * ((rho / s.rho) ** np.arange(a))[:, None]; y = np.zeros(t.n + 1); y[:t.n:2] = P.real.ravel(); y[1:t.n:2] = P.imag.ravel(); y[t.n] = w
    s, t0 = t, time.time(); x, r = newton(s, y, it=8, show=False); A, w, R = report(s, x); D, _ = s.unpack(x)
    m = np.abs(D[:-1]).max(1); print(f"rho {rho} M {M:2d} J {J}: |R| {r:.0e}  A {A:.12f}  w/w0 {w/W0:.12f}  Delta {2*np.pi/w:.12f}  tail j {m[-1]/m[0]:.0e}  tail mu {np.abs(D[:, s.pos[-1]]).max()/m[0]:.0e}  {time.time()-t0:.0f} s", flush=True)
    np.save(f"p_{tag}_{M}_{J}.npy", x)
