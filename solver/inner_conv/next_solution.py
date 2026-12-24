#!/usr/bin/env python3
"""next_solution.py TARGET M:J N=STATE.npz[,N=STATE.npz...] [--law=sqrt|1/(n+1)|1/(n+2)|n] [--want=DELTA] [--out=FILE.npz] [--dry=1]: a start for one
solution of the ladder from the coefficients of others at the same D, then conv_v.py's Newton.

Each state is re-expanded in v = u/(u + a_N) with a_N as stored (a_N follows the solution's nearest singularity, so the coefficients of all solutions
fall at about the same rate). Every coefficient of Y and Z, scaled as Y sqrt(a) and Z a, log(a) and omega go through the polynomial in the law's
variable; the phase is the same for all (Re Y_(0,1) = 0). --want prints the difference from a full solve."""
import sys
import time

import numpy as np

from conv_v import ConvV, newton

a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); n = int(a[0]); M, J = (int(v) for v in a[1].split(":"))
known = {}
LAWS = {"n": lambda k: k, "1/(n+1)": lambda k: 1 / (k + 1), "1/(n+2)": lambda k: 1 / (k + 2), "sqrt": lambda k: k ** 0.5}
for v in a[2].split(","):
    k, path = v.split("=", 1); z = np.load(path); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s = ConvV(M, J, t.a, t.e); Y, Z, w = s.unpack(s.lift(t, z["x"])); known[int(k)] = (Y * t.a ** 0.5, Z * t.a, np.log(t.a), w, t.e)
ks = sorted(known); e = known[ks[0]][4]; assert all(known[k][4] == e for k in ks), "one D for all"


def start(law, A=None):
    var = LAWS[law]; wt = {k: np.prod([(var(n) - var(i)) / (var(k) - var(i)) for i in ks if i != k]) for k in ks}; Y, Z, la, w = (sum(wt[k] * known[k][i] for k in ks) for i in range(4)); A = A or AA or float(np.exp(la)); s = ConvV(M, J, A, e)
    return s, s.pack(Y[:, s.o[s.p]] / A ** 0.5, Z[:, s.o[s.p]] / A, w)


AA = float(kw["a"]) if "a" in kw else None; s, x = start(kw.get("law", "sqrt")); A = AA = s.a; say = lambda x: f"Delta {2 * np.pi / x[-1]:.10f}  A {abs(s.unpack(x)[0][0, s.L + 1]):.7f}" + (f"  minus the full solve {2 * np.pi / x[-1] - float(kw['want']):+.1e}" if "want" in kw else "")
print(f"solution {n} from {ks} in {kw.get('law', 'sqrt')}, a {A:.4f}: |R| {np.linalg.norm(s.res(x)):.1e}  {say(x)}", flush=True)
if "dry" in kw: sys.exit()
t0 = time.time(); x0 = x.copy(); other = [k for k in LAWS if k != kw.get("law", "sqrt") and k != "n"]      # each coefficient is held near its prediction, as tightly as the laws agree, while the equations' weight grows
spread = np.max([np.abs(start(k)[1] - x0) for k in other], 0); spread = np.maximum(float(kw.get("hold", 1)) * spread, 1e-6 * np.abs(x0).max()); f, Jm = s.res(x, True); g = np.linalg.norm(f)
for eps in [float(k) for k in kw.get("eps", "1,0.3,0.1,0.03,0.01,3e-3,1e-3,3e-4,1e-4,1e-5,1e-6,1e-7,1e-8").split(",")]:
    for k in range(int(kw.get("it", 3))):
        Q, R = np.linalg.qr(np.concatenate([Jm * spread / eps, np.eye(len(x))])); d = spread * np.linalg.solve(R, -(Q[:len(f)].T @ (f / eps) + Q[len(f):].T @ ((x - x0) / spread))); lam = 1.0
        cost = lambda y, r: np.hypot(np.linalg.norm(r / eps), np.linalg.norm((y - x0) / spread)); c0 = cost(x, f)
        while lam > 1e-3 and cost(x + lam * d, s.res(x + lam * d)) > c0: lam /= 2
        x = x + lam * d; f, Jm = s.res(x, True); g = np.linalg.norm(f)
        if np.abs(d / spread).max() < 0.1: break
    print(f"    equations to {eps:.0e}: |R| {g:.1e}, moved by {np.linalg.norm((x - x0) / spread) / len(x) ** 0.5:.2f} of the laws' spread, damping {lam:.2g}, {say(x)}", flush=True)
x, r, st = newton(s, x, it=30, show=True); print(f"   M {M} J {J}: |R| {r:.0e} step {st:.0e}  {say(x)}  {time.time() - t0:.0f} s", flush=True)
if "out" in kw: np.savez(kw["out"], M=M, J=J, a=A, e=e, x=x)
sys.exit(0 if r < 1e-9 else 1)
