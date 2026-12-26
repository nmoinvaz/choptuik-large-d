"""The right sides of solver/rt/shoot/src/eqs.rs in double-double against the ones solved from Omega_i with sympy, at several D.

    python3 solver/rt/rt_shoot_rhs_check.py [--exe=PATH] [--Ds=4,3.2,11.5] [--M=32] [--bar=1e-28] [--w=1] [--mutate=o1|o2|o3|o4]
                  (exit 1 when a right side is off by more than --bar of the largest right side of its field, exit 2 when
                   rtshoot does not run, for example because it was built without --M)

For each D (a decimal, split into its two double parts) random trigonometric fields of low harmonics are put on the M points
t_j = 2 pi j / M (omega_4 on the odd harmonics, the rest on the integer ones), with their exact t-derivatives. `rtshoot eqrhs`
prints the first xi-derivatives of the seven fields from eqs.rs's Taylor recursion. Here the same derivatives come from
Omega_i^+- = 0 (i = 2, 3, 4) and the part of Omega_1^+- without w_t (rt_horizon.Omegas), solved for the xi-derivatives of
omega_1 and omega_i^+- with the t-derivatives and the fields as the data, evaluated in mpmath at 60 digits on the same double-double
numbers. Nothing of eqs.rs's own formulas is used here. --w=1 also runs each D in W = eps w and eps (eps = sqrt(D - 3)
rounded to double-double, D = 3 + eps^2 of that), where W' is the xi-derivative of eps w.
--mutate=oK adds 1e-3 mu w (1e-3 mu omega_4^+ for o4) to both Omega_K^+-, one coefficient changed on this side; each makes
the script exit 1.
"""
import os
import random
import subprocess
import sys
import tempfile

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_horizon as rh

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
exe = kw.get("exe", os.path.join(HERE, "shoot", "target", "release", "rtshoot"))
Ds = kw.get("Ds", "4,3.2,11.5").split(",")
M = int(kw.get("M", 32))
bar = float(kw.get("bar", 1e-28))
mut = kw.get("mutate")
mp.mp.dps = 60
X, mu, Dn = rh.X, rh.mu, sp.Symbol("D")

# the xi-derivatives from Omega: unknowns wx, p_ix, m_ix (omega_i^+-), data the fields and their t-derivatives
w = sp.Symbol("w")
p = {i: sp.Symbol(f"p{i}") for i in (2, 3, 4)}
m = {i: sp.Symbol(f"m{i}") for i in (2, 3, 4)}
fields = [w] + [x for i in (2, 3, 4) for x in (p[i], m[i])]
ft = {f: sp.Symbol(f"{f}_t") for f in fields}
fx = {f: sp.Symbol(f"{f}_x") for f in fields}


def Dop(sg, f):
    return sg * ft[f] + mu * (1 + sg * X) * fx[f]


Om = {sg: rh.Omegas(sg, w, {1: p[2], -1: m[2]}, {1: p[3], -1: m[3]}, {1: p[4], -1: m[4]}, Dop, Dn) for sg in (1, -1)}
if mut:
    k = int(mut[1])
    for sg in (1, -1):
        Om[sg][k - 1] += sp.Rational(1, 1000) * mu * (p[4] if k == 4 else w)
# Omega_1^+ and Omega_1^- differ by the constraint: the sum or the difference has no w_t
for comb in (Om[1][0] + Om[-1][0], Om[1][0] - Om[-1][0]):
    if sp.expand(sp.diff(comb, ft[w])) == 0:
        eqs = [comb] + [Om[sg][i - 1] for i in (2, 3, 4) for sg in (1, -1)]
        break
else:
    sys.exit("Omega_1^+ and Omega_1^- have no combination without w_t")
sol = sp.solve(eqs, [fx[f] for f in fields], dict=True)[0]
data = fields + [ft[f] for f in fields] + [Dn, mu, X]
dx = [sp.lambdify(data, sol[fx[f]], "mpmath") for f in fields]


def split(x):
    hi = float(x)
    return hi, float(x - mp.mpf(hi))


def make(M, dim, seed):
    """the fields (7 lists of M values, in eqs.rs's order w s2 d2 s3 d3 s4 d4) and their t-derivatives, as mp numbers"""
    rng = random.Random(seed)
    t = [2 * mp.pi * j / M for j in range(M)]
    F, Ft = [], []
    for i in range(7):
        odd = i >= 5
        ks = [h + (0.5 if odd else 0) for h in range(-3, 3 + (0 if odd else 1))]
        co = [(rng.uniform(-1, 1) * 0.3, rng.uniform(-1, 1) * 0.3) for _ in ks]
        F.append([sum(a * mp.cos(k * tj) + b * mp.sin(k * tj) for k, (a, b) in zip(ks, co)) for tj in t])
        Ft.append([sum(k * (-a * mp.sin(k * tj) + b * mp.cos(k * tj)) for k, (a, b) in zip(ks, co)) for tj in t])
    return F, Ft


def exact(vs):
    """mp numbers rounded to a pair of doubles, and the pair's exact sum"""
    pr = [split(v) for v in vs]
    return pr, [mp.mpf(a) + mp.mpf(b) for a, b in pr]


def run(label, param, name, D_exact, x0, mu_pair, F, Ft, wvar):
    """one comparison: the values the program reads are `F` (pairs); the t-derivatives are the exact ones of the rounded field"""
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"{name} {param[0]!r} {param[1]!r} {M} {x0!r} {mu_pair[0]!r} {mu_pair[1]!r}\n")
        for col in F:
            f.write(" ".join(f"{a!r} {b!r}" for a, b in col) + "\n")
        path = f.name
    r = subprocess.run([exe, "eqrhs", path], capture_output=True, text=True)
    os.unlink(path)
    if r.returncode:
        print(f"{label}: rtshoot eqrhs exited {r.returncode}: {r.stderr.strip()[:300]}", file=sys.stderr)
        sys.exit(2)
    got = {}
    for line in r.stdout.split("\n"):
        if line:
            fi, j, hi, lo = line.split()
            got[int(fi), int(j)] = mp.mpf(float(hi)) + mp.mpf(float(lo))
    muv, xv = mp.mpf(mu_pair[0]) + mp.mpf(mu_pair[1]), mp.mpf(x0)
    worst = 0
    scale = [mp.mpf(0)] * 7
    want = {}
    for j in range(M):
        v = [mp.mpf(F[i][j][0]) + mp.mpf(F[i][j][1]) for i in range(7)]
        vt = Ft[j]
        # omega_1 = w, omega_i^+- = (s_i +- d_i) / 2
        om = [v[0]] + [c for i in (1, 3, 5) for c in ((v[i] + v[i + 1]) / 2, (v[i] - v[i + 1]) / 2)]
        omt = [vt[0]] + [c for i in (1, 3, 5) for c in ((vt[i] + vt[i + 1]) / 2, (vt[i] - vt[i + 1]) / 2)]
        if wvar:
            e = D_exact
            om[0], omt[0] = om[0] / e, omt[0] / e
            Dval = 3 + e * e
        else:
            Dval = D_exact
        d = [fn(*om, *omt, Dval, muv, xv) for fn in dx]
        ds = [d[0] * (D_exact if wvar else 1)] + [c for q in (1, 3, 5) for c in (d[q] + d[q + 1], d[q] - d[q + 1])]
        for i in range(7):
            want[i, j] = ds[i]
            scale[i] = max(scale[i], abs(ds[i]))
    for (i, j), val in want.items():
        worst = max(worst, abs(got[i, j] - val) / scale[i])
    ok = worst < bar
    print(f"{'ok  ' if ok else 'FAIL'} {label}: largest relative difference {float(worst):.2e} (bar {bar:.0e}; right sides up to "
          f"{float(max(scale)):.2e})", flush=True)
    return ok


bad = 0
for si, s in enumerate(Ds):
    from decimal import Decimal
    D = mp.mpf(s)
    # D as the program gets it: a decimal's two double parts
    hi = float(s)
    lo = float(Decimal(s) - Decimal(hi))
    D_exact = mp.mpf(hi) + mp.mpf(lo)
    # the fields' t-derivatives are exact for the rounded values only to the rounding: take the fields as double-double
    # numbers, and the derivatives of the unrounded ones (the rounding is 1e-32 of the value, far below --bar)
    F, Ft = make(M, D, 17 + si)
    pr = [exact(col)[0] for col in F]
    Ftj = [[Ft[i][j] for i in range(7)] for j in range(M)]
    mu_pair = split(mp.mpf("0.37") + si / mp.mpf(7))
    x0 = 0.4
    bad += not run(f"D = {s}", (hi, lo), "D", D_exact, x0, mu_pair, pr, Ftj, False)
    if kw.get("w", "1") == "1":
        e = mp.sqrt(D_exact - 3)
        ep = split(e)
        e_exact = mp.mpf(ep[0]) + mp.mpf(ep[1])
        # W = eps w: the same fields are W's
        bad += not run(f"eps = sqrt(D - 3), D = {s}", ep, "eps", e_exact, x0, mu_pair, pr, Ftj, True)
sys.exit(1 if bad else 0)
