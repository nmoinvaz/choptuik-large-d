"""d1_general.py [--mutate=NAME]: general-n (n = D-2) version of RT eq. (11), derived by hand in the null frame (derivation in
step1_derivation.md), checked against the independent warped-product reduction of d1_check4.py: for several n (2, 3, 1.05, 4.7) the five
field equations E_k(n) of Ric = 2 dphi dphi, box phi = 0 must be a fixed linear combination of the Omega_n at random fields. Prints the
relative residual per n. --mutate=NAME replaces one coefficient of the derived equations (angular 'n-1', scalar 'n/2', '2/n' of the
Omega2# term) and the check must fail."""
import sympy as sp, numpy as np, sys, random
tau, xi, mu, n = sp.symbols('tau xi mu n', real=True)
Z, Qf, Ph = (sp.Function(s)(tau, xi) for s in ('Z', 'Q', 'P'))
X = [tau, xi]
mut = [a.split('=')[1] for a in sys.argv if a.startswith('--mutate=')]
mut = mut[0] if mut else ''
Dm = lambda s, f: s * sp.diff(f, tau) + mu * (1 + s * xi) * sp.diff(f, xi)
h = sp.Matrix([[-(1 - xi**2), -xi / mu], [-xi / mu, 1 / mu**2]]) * sp.exp(-2 * Z)
hi = h.inv()
def Gam(a, b, c): return sum(hi[a, d] * (sp.diff(h[d, b], X[c]) + sp.diff(h[d, c], X[b]) - sp.diff(h[b, c], X[d])) for d in range(2)) / 2
G = [[[sp.simplify(Gam(a, b, c)) for c in range(2)] for b in range(2)] for a in range(2)]
def Ric(b, c): return sum(sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(2)) for a in range(2))
R2 = sp.Matrix(2, 2, lambda b, c: Ric(b, c))
r = sp.exp(-Z) * xi / (mu + Qf * xi**2)
def hess(f): return sp.Matrix(2, 2, lambda a, b: sp.diff(f, X[a], X[b]) - sum(G[c][a][b] * sp.diff(f, X[c]) for c in range(2)))
def box(f): return sum(hi[a, b] * hess(f)[a, b] for a in range(2) for b in range(2))
def grad2(f, g): return sum(hi[a, b] * sp.diff(f, X[a]) * sp.diff(g, X[b]) for a in range(2) for b in range(2))
Hr = hess(r)
E = [R2[0, 0] - n / r * Hr[0, 0] - 2 * sp.diff(Ph, tau)**2,
     R2[0, 1] - n / r * Hr[0, 1] - 2 * sp.diff(Ph, tau) * sp.diff(Ph, xi),
     R2[1, 1] - n / r * Hr[1, 1] - 2 * sp.diff(Ph, xi)**2,
     ((n - 1) * (1 - grad2(r, r)) - r * box(r)) * (mu + Qf * xi**2)**2,
     box(Ph) + n / r * grad2(r, Ph)]
L = sp.log(mu + xi**2 * Qf)
w1 = 2 * xi * Qf + Dm(-1, Z + L) + Dm(1, Z + L)
w2 = {s: Dm(s, Z + L) - s * mu for s in (1, -1)}
w3 = {s: Dm(s, Z) - s * mu for s in (1, -1)}
w4 = {s: Dm(s, Ph) for s in (1, -1)}
nA = (n - 1) if mut != 'ang' else n          # angular
nS = n / 2 if mut != 'scal' else n           # scalar
n2 = 2 / n if mut != 'o2s' else 1            # Omega2#
s2 = w2[1] + w2[-1]
def Om(s):
    Q2s = xi * (Dm(s, w2[s]) + s * mu * w2[s]) + 2 * mu * (w2[s] - w3[s]) - xi * w2[s]**2 + 2 * xi * w3[s] * w2[s] - n2 * xi * w4[s]**2
    A = xi * (Dm(s, w2[-s]) + s * mu * w2[-s]) + mu * (nA * w1 + s2) + xi * (nA * (w1 - s2)**2 - 4 * n * w2[1] * w2[-1]) / 4
    B = xi * (Dm(s, w3[-s]) + s * mu * w3[-s]) - n * (n - 1) / 2 * (mu * w1 - xi * w2[1] * w2[-1] + xi * (w1 - s2)**2 / 4) - xi * w4[1] * w4[-1]
    C = xi * (Dm(s, w4[-s]) + s * mu * w4[-s]) + nS * mu * (w4[1] + w4[-1]) - nS * xi * (w4[1] * w2[-1] + w4[-1] * w2[1])
    Ee = mu + xi * (w1 - s2) / 2
    Xi = Dm(s, Ee) - (w2[s] - w3[s]) * Ee
    return [Q2s, A, B, C, Xi]
Op, Om_ = Om(1), Om(-1)
rng = random.Random(7)
mu0, xi0, tau0 = sp.Rational(7, 10), sp.Rational(3, 10), sp.Rational(1, 5)
def rpoly(c0):
    return c0 + sum(sp.Rational(rng.randint(-9, 9), 10) * tau**i * xi**j for i in range(4) for j in range(4) if 0 < i + j <= 3)
draws = []
for t in range(32):
    zz, qq, pp = rpoly(0), rpoly(sp.Rational(rng.randint(1, 9), 10)), rpoly(0)
    draws.append((zz - zz.subs({tau: tau0, xi: xi0}), qq, pp))
for nv in (sp.Integer(2), sp.Integer(3), sp.Rational(21, 20), sp.Rational(47, 10)):
    rE, rO = [], []
    for zz, qq, pp in draws:
        sub = lambda e: float(sp.N(e.subs({n: nv, Z: zz, Qf: qq, Ph: pp}).doit().subs({tau: tau0, xi: xi0, mu: mu0}), 30))
        rE.append([sub(e) for e in E]); rO.append([sub(e) for e in Op + Om_])
    rE, rO = np.array(rE), np.array(rO)
    sv = np.linalg.svd(rO, compute_uv=False)
    T = np.linalg.lstsq(rO, rE, rcond=None)[0]
    print('n', nv, 'rank(Omega_n,+/-) at tol 1e-9:', int((sv > 1e-9 * sv[0]).sum()), ' E in span of Omega_n: rel resid per column', np.array2string(np.linalg.norm(rO @ T - rE, axis=0) / np.linalg.norm(rE, axis=0), precision=2), flush=True)
