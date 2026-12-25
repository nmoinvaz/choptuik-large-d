#!/usr/bin/env python3
"""next_solution.py TARGET M:J N=STATE.npz[,N=STATE.npz...] [--law=sqrt|1/(n+1)|1/(n+2)|n] [--want=DELTA] [--out=FILE.npz] [--dry=1] [--center=ROWS.json] [--deflate] [--rounds=N]: a start for one
solution of the ladder from the coefficients of others at the same D, then conv_v.py's Newton.

Each state is re-expanded in v = u/(u + a_N) with a_N as stored (a_N follows the solution's nearest singularity, so the coefficients of all solutions
fall at about the same rate). Every coefficient of Y and Z, scaled as Y sqrt(a) and Z a, log(a) and omega go through the polynomial in the law's
variable; the phase is the same for all (Re Y_(0,1) = 0). --want prints the difference from a full solve.

--center=ROWS.json writes the center row only (Y at v^0, which does not depend on a, and omega), one entry "n_law" per law, in the layout conv_seed.py
reads, and stops. --dry=1 with --out saves the blended start itself. conv_seed.py then makes the higher powers from the row, so no coefficient above the center is taken from the laws.

--deflate solves from the blend by deflated Newton instead [1]: Newton on eta F with eta = prod (1 + 1/|x - r|^2) over the known roots r (each given state, re-solved at
(M, J, a)), the distance taken in (Y at v^0, omega). The held solve and plain Newton from a blend often end on the solution below the one asked for. Each new root is
printed and deflated too, up to --rounds (default 1); --out gets the first, and the next ones end in _1, _2, ... --a must be given.

    next_solution.py check DIR [--mutate=nodeflate]
        DIR: raw-data folder I361-ladder-dh610. From solutions 1, 2 and 3 at D 46 (M 13, J 60, a 0.045) the finder must reach solution 4; exit 1 when it does not.
        --mutate=nodeflate: the same start with nothing deflated; plain Newton ends on solution 3, so the check must fail.

[1] P. E. Farrell, A. Birkisson, S. W. Funke, SIAM J. Sci. Comput. 37 (2015) A2026, doi:10.1137/140984798."""
import json
import sys
import time

import numpy as np

from conv_v import ConvV, newton


def center(s, x):
    """Y at v^0 and omega of a packed state of s: the coordinates deflation measures distance in"""
    return np.concatenate([x[:2 * s.K], x[s.n:]])


def eta(s, x, roots):
    """ln eta and its gradient in the center coordinates"""
    le, g = 0.0, np.zeros(2 * s.K + 1)
    for r in roots:
        d = center(s, x) - center(s, r); d2 = d @ d; le += np.log1p(1 / d2); g -= 2 * d / (d2 * (d2 + 1))
    return le, g


def deflated(s, x, roots, it=40):
    """deflated Newton from x, then plain Newton; the step is Newton's over 1 - grad(ln eta).step (Sherman-Morrison)"""
    f, Jm = s.res(x, True); le, g = eta(s, x, roots)
    for k in range(it):
        dn = np.linalg.solve(Jm, -f); d = dn / (1 - g @ center(s, dn)); c0 = le + np.log(np.linalg.norm(f)); lam = 1.0
        while True:
            y = x + lam * d; r = np.linalg.norm(s.res(y))
            if eta(s, y, roots)[0] + np.log(r) < c0 + np.log1p(-0.1 * lam) or lam < 1 / 64: break
            lam /= 2
        x = y
        if r < 1e-6 or not r < 1e9: break
        f, Jm = s.res(x, True); le, g = eta(s, x, roots)
    x = newton(s, x, it=10)[0]; return x, np.linalg.norm(s.res(x))


def load(path, M, J, a):
    """the stored state, re-solved at (M, J, a) at its own D"""
    z = np.load(path); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s = ConvV(M, J, a, t.e); return s, newton(s, s.lift(t, z["x"]), it=25)[0]


def check(folder, mutate=None):
    """the planted test: solution 4 from 1, 2 and 3"""
    M, J, a = 13, 60, 0.045; got = {}
    for k, name in ((1, "conv_first_D46_M13_J100.npz"), (2, "seed2_D45.npz"), (3, "states3/s3_D46_M17_J120.npz"), (4, "states4/s4_D46_M17_J100.npz")):
        path = f"{folder}/{name}"
        if k == 2: z = np.load(path); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s = ConvV(M, J, a, 1 / 44); x = newton(s, s.lift(t, z["x"]), it=25)[0]     # stored at D 45
        else: s, x = load(path, M, J, a)
        got[k] = x; print(f"solution {k}: |R| {np.linalg.norm(s.res(x)):.0e}  Delta {s.report(x)['Delta']:.10f}  A {s.report(x)['A']:.7f}", flush=True)
    x0 = sum(np.prod([(4 ** 0.5 - i ** 0.5) / (k ** 0.5 - i ** 0.5) for i in (1, 2, 3) if i != k]) * got[k] for k in (1, 2, 3))
    x, r = deflated(s, x0, [] if mutate == "nodeflate" else [got[k] for k in (1, 2, 3)])
    at = [k for k in got if np.linalg.norm(center(s, x) - center(s, got[k])) < 1e-6]; ok = r < 1e-8 and at == [4]
    print("ok  " if ok else "FAIL", f"from the sqrt-law blend of 1, 2, 3: |R| {r:.0e}  Delta {s.report(x)['Delta']:.10f}  A {s.report(x)['A']:.7f}, solution {at[0] if at else 'none of 1 to 4'} (wanted 4)")
    return 0 if ok else 1

a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
if a[0] == "check": bad = check(a[1], kw.get("mutate")); print("PASS" if not bad else "FAILED"); sys.exit(bad)
n = int(a[0]); M, J = (int(v) for v in a[1].split(":"))
known = {}; raw = {}
LAWS = {"n": lambda k: k, "1/(n+1)": lambda k: 1 / (k + 1), "1/(n+2)": lambda k: 1 / (k + 2), "sqrt": lambda k: k ** 0.5}
for v in a[2].split(","):
    k, path = v.split("=", 1); z = np.load(path); t = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); s = ConvV(M, J, t.a, t.e); Y, Z, w = s.unpack(s.lift(t, z["x"])); raw[int(k)] = path; known[int(k)] = (Y * t.a ** 0.5, Z * t.a, np.log(t.a), w, t.e)
ks = sorted(known); e = float(known[ks[0]][4]); assert all(known[k][4] == e for k in ks), "one D for all"


def weights(law):
    var = LAWS[law]; return {k: np.prod([(var(n) - var(i)) / (var(k) - var(i)) for i in ks if i != k]) for k in ks}


if "center" in kw:
    rows = {}; o = ConvV(M, J, 1.0, e).o; o = o[ConvV(M, J, 1.0, e).p]
    for law in LAWS:
        wt = weights(law); row = sum(wt[k] * known[k][0][0, o] * np.exp(-known[k][2] / 2) for k in ks); w = sum(wt[k] * known[k][3] for k in ks)
        rows[f"{n}_{law}"] = dict(D=f"{2 + 1 / e:.10g}", Delta=repr(float(2 * np.pi / w)), omega=repr(float(w)), harmonics=list(range(1, M + 1, 2)), coef=[[[repr(float(v.real)), repr(float(v.imag))] for v in row]])
        print(f"{n}_{law}: center row from {ks}: Delta {2 * np.pi / w:.10f}  A {abs(row[0]):.7f}  |Y_(0,3)|/A {abs(row[1] / row[0]):.5f}", flush=True)
    json.dump(rows, open(kw["center"], "w")); sys.exit()


def start(law, A=None):
    wt = weights(law); Y, Z, la, w = (sum(wt[k] * known[k][i] for k in ks) for i in range(4)); A = A or AA or float(np.exp(la)); s = ConvV(M, J, A, e)
    return s, s.pack(Y[:, s.o[s.p]] / A ** 0.5, Z[:, s.o[s.p]] / A, w)


AA = float(kw["a"]) if "a" in kw else None; s, x = start(kw.get("law", "sqrt")); A = AA = s.a; say = lambda x: f"Delta {2 * np.pi / x[-1]:.10f}  A {abs(s.unpack(x)[0][0, s.L + 1]):.7f}" + (f"  minus the full solve {2 * np.pi / x[-1] - float(kw['want']):+.1e}" if "want" in kw else "")
print(f"solution {n} from {ks} in {kw.get('law', 'sqrt')}, a {A:.4f}: |R| {np.linalg.norm(s.res(x)):.1e}  {say(x)}", flush=True)
if "deflate" in kw:
    assert AA, "--deflate needs --a: the roots are re-solved at it"
    roots = []
    for k in ks:
        r = load(raw[k], M, J, A)[1]; roots.append(r); print(f"    known {k} at M {M} J {J}: |R| {np.linalg.norm(s.res(r)):.0e}  {say(r)}", flush=True)
    for i in range(int(kw.get("rounds", 1))):
        t0 = time.time(); y, r = deflated(s, x, roots); h = s.unpack(y)[0][0, s.o[s.p]]
        print(f"root {i}: |R| {r:.1e}  {say(y)}  |Y_(0,3)|/A {abs(h[1] / h[0]):.5f}  radius {s.report(y)['radius']:.3f}  {time.time() - t0:.0f} s", flush=True)
        if not r < 1e-8: sys.exit(1 if i == 0 else 0)
        if "out" in kw: np.savez(kw["out"] if i == 0 else kw["out"].replace(".npz", f"_{i}.npz"), M=M, J=J, a=A, e=e, x=y)
        roots.append(y)
    sys.exit(0)
if "dry" in kw:
    if "out" in kw: np.savez(kw["out"], M=M, J=J, a=A, e=e, x=x)
    sys.exit()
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
