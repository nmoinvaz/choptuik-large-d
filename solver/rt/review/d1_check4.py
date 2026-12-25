"""d1_check4.py [--mutate]: my own warped-product reduction of Ric = 2 dphi dphi, box phi = 0 in the (tau, xi) gauge of Reiterer-Trubowitz (1203.3766),
n = D-2 sphere dimensions, against the paper's Omega^sigma_i of (11) (transcribed by me from the PDF text) at n = 2. Random polynomial fields zeta, Q, phi; at
fixed (tau0, xi0, mu) and zeta(tau0,xi0)=0 the five field equations E_k must be a fixed linear map T of the five independent Omegas.
Prints the rank test (E in the span of Omega over 40 field draws) and the identities Omega1-Omega2-Omega2# = 0, Omega2^+ = Omega2^-, Omega3^+ = Omega3^-, Omega4^+ = Omega4^-.
--mutate flips the sign of one term of Omega_3 in the transcription: the test must fail."""
import sympy as sp, numpy as np, sys, random
tau, xi, mu = sp.symbols('tau xi mu', real=True)
n = sp.Integer(2)
Z, Qf, Ph = (sp.Function(s)(tau, xi) for s in ('Z', 'Q', 'P'))
X = [tau, xi]
Dm = lambda s, f: s * sp.diff(f, tau) + mu * (1 + s * xi) * sp.diff(f, xi)
# 2D metric
h = sp.Matrix([[-(1 - xi**2), -xi / mu], [-xi / mu, 1 / mu**2]]) * sp.exp(-2 * Z)
hi = h.inv()
def Gam(a, b, c): return sum(hi[a, d] * (sp.diff(h[d, b], X[c]) + sp.diff(h[d, c], X[b]) - sp.diff(h[b, c], X[d])) for d in range(2)) / 2
G = [[[sp.simplify(Gam(a, b, c)) for c in range(2)] for b in range(2)] for a in range(2)]
def Ric(b, c):
    return sum(sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(2)) for a in range(2))
R2 = sp.Matrix(2, 2, lambda b, c: Ric(b, c))
r = sp.exp(-Z) * xi / (mu + Qf * xi**2)
def hess(f): return sp.Matrix(2, 2, lambda a, b: sp.diff(f, X[a], X[b]) - sum(G[c][a][b] * sp.diff(f, X[c]) for c in range(2)))
def box(f): return sum(hi[a, b] * hess(f)[a, b] for a in range(2) for b in range(2))
def grad2(f, g): return sum(hi[a, b] * sp.diff(f, X[a]) * sp.diff(g, X[b]) for a in range(2) for b in range(2))
Hr = hess(r)
E = [R2[0, 0] - n / r * Hr[0, 0] - 2 * sp.diff(Ph, tau)**2,
     R2[0, 1] - n / r * Hr[0, 1] - 2 * sp.diff(Ph, tau) * sp.diff(Ph, xi),
     R2[1, 1] - n / r * Hr[1, 1] - 2 * sp.diff(Ph, xi)**2,
     (n - 1) * (1 - grad2(r, r)) - r * box(r),
     box(Ph) + n / r * grad2(r, Ph)]
# paper side
L = sp.log(mu + xi**2 * Qf)
w1 = 2 * xi * Qf + Dm(-1, Z + L) + Dm(1, Z + L)
w2 = {s: Dm(s, Z + L) - s * mu for s in (1, -1)}
w3 = {s: Dm(s, Z) - s * mu for s in (1, -1)}
w4 = {s: Dm(s, Ph) for s in (1, -1)}
mut = '--mutate' in sys.argv
def Om(s):
    o1, a2, a2s, b2, b3, a3, b4, a4 = w1, w2[-s], w2[s], w2[s], w3[s], w3[-s], w4[s], w4[-s]
    m = {-1: w2[-1], 1: w2[1]}
    O1 = xi * (Dm(s, w1) + s * mu * w1) + mu * 2 * w1 + sp.Rational(1, 4) * xi * (w1 * w1 - 2 * w2[-s] * w1 - 6 * w2[s] * w1 + 4 * w3[s] * w1 + w2[-s] * w2[-s] - 2 * w2[s] * w2[-s] - 4 * w3[s] * w2[-s] + w2[s] * w2[s] + 4 * w3[s] * w2[s] - 4 * w4[s] * w4[s])
    O2 = xi * (Dm(s, w2[-s]) + s * mu * w2[-s]) + mu * (w1 + w2[-s] + w2[s]) + sp.Rational(1, 4) * xi * (w1 * w1 - 2 * w2[-1] * w1 - 2 * w2[1] * w1 + w2[-1] * w2[-1] - 6 * w2[1] * w2[-1] + w2[1] * w2[1])
    O2s = xi * (Dm(s, w2[s]) + s * mu * w2[s]) + mu * (2 * w2[s] - 2 * w3[s]) + sp.Rational(1, 4) * xi * (-4 * w2[s] * w2[s] + 8 * w3[s] * w2[s] - 4 * w4[s] * w4[s])
    sg = -1 if mut else 1
    O3 = xi * (Dm(s, w3[-s]) + s * mu * w3[-s]) + mu * (-w1) + sp.Rational(1, 4) * xi * (-w1 * w1 + 2 * w2[-1] * w1 + 2 * w2[1] * w1 - w2[-1] * w2[-1] + sg * 2 * w2[1] * w2[-1] - w2[1] * w2[1] - 4 * w4[1] * w4[-1])
    O4 = xi * (Dm(s, w4[-s]) + s * mu * w4[-s]) + mu * (w4[-s] + w4[s]) + sp.Rational(1, 4) * xi * (-4 * w4[1] * w2[-1] - 4 * w4[-1] * w2[1])
    return O1, O2, O2s, O3, O4
Op, Omn = Om(1), Om(-1)
names = ['O1+', 'O2+', 'O2s+', 'O3+', 'O4+', 'O1-', 'O2-', 'O2s-', 'O3-', 'O4-']
Oall = list(Op) + list(Omn)
mu0, xi0, tau0 = sp.Rational(7, 10), sp.Rational(3, 10), sp.Rational(1, 5)
rng = random.Random(1)
def rpoly(c0):
    return c0 + sum(sp.Rational(rng.randint(-9, 9), 10) * tau**i * xi**j for i in range(4) for j in range(4) if 0 < i + j <= 3)
rows_E, rows_O, qs = [], [], []
for t in range(40):
    zz, qq, pp = rpoly(0), rpoly(sp.Rational(rng.randint(1, 9), 10)) , rpoly(0)
    zz = zz - zz.subs({tau: tau0, xi: xi0})
    sub = lambda e: sp.N(e.subs({Z: zz, Qf: qq, Ph: pp}).doit().subs({tau: tau0, xi: xi0, mu: mu0}), 30)
    qs.append(float(qq.subs({tau: tau0, xi: xi0})));
    rows_E.append([float(sub(e)) for e in E]); rows_O.append([float(sub(e)) for e in Oall])
rows_E, rows_O, qs = np.array(rows_E), np.array(rows_O), np.array(qs)
for sgn in (+1, -1):
    for pw in (1, 2):
        R_ = rows_E.copy(); R_[:, 3] *= (float(mu0) + sgn * qs * float(xi0)**2)**pw
        B_ = rows_O[:, [0, 5, 1, 3, 4]]; T_ = np.linalg.lstsq(B_, R_, rcond=None)[0]
        print('E4 scaled by (mu %+d Q xi^2)^%d: rel resid of the angular column' % (sgn, pw), np.linalg.norm(B_ @ T_ - R_, axis=0)[3] / np.linalg.norm(R_, axis=0)[3])
sv = np.linalg.svd(rows_O, compute_uv=False); print('Omega singular values', np.array2string(sv, precision=3))
print('identity residuals (max over draws): O1-O2-O2s (+,-)', abs(rows_O[:, 0] - rows_O[:, 1] - rows_O[:, 2]).max(), abs(rows_O[:, 5] - rows_O[:, 6] - rows_O[:, 7]).max(), '| O2+ - O2-', abs(rows_O[:, 1] - rows_O[:, 6]).max(), '| O3+ - O3-', abs(rows_O[:, 3] - rows_O[:, 8]).max(), '| O4+ - O4-', abs(rows_O[:, 4] - rows_O[:, 9]).max())
B = rows_O[:, [0, 5, 1, 3, 4]]
T, res, rk, _ = np.linalg.lstsq(B, rows_E, rcond=None)
print('E = B T: relative residual', np.linalg.norm(B @ T - rows_E) / np.linalg.norm(rows_E), 'rank B', np.linalg.matrix_rank(B, tol=1e-9))
print('T (rows: O1+, O1-, O2, O3, O4; columns: Ett Ets Esxi Eang Ephi)\n', np.array2string(T, precision=4, suppress_small=True))
print('per-column relative residual (Ett Ets Esxi Eang Ephi):', np.array2string(np.linalg.norm(B @ T - rows_E, axis=0) / np.linalg.norm(rows_E, axis=0), precision=3))
# the angular equation's coefficient depends on the fields, so no constant T gives its column: d1_general.py tests it
worst = max(np.linalg.norm((B @ T - rows_E)[:, k]) / np.linalg.norm(rows_E[:, k]) for k in (0, 1, 2, 4))
print('PASS' if worst < 1e-12 else 'FAIL', 'largest residual of the four other columns %.1e' % worst)
sys.exit(0 if worst < 1e-12 else 1)
