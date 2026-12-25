"""d1_frob1.py: expansion at xi = 1 (eps = 1 - xi) of the eight equations Omega1,2,3,4^sigma_n and the constraint Omega2#^sigma, no parity.
Order eps^0 and eps^1 of each equation; shows which unknowns are free (omega_i^-, i = 2,3,4) and which obey tau-ODEs (omega1, omega_i^+)."""
import sympy as sp
exec(open('d1_frob0.py').read().split("tau, xi, mu, n = ")[0])
tau, xi, mu, n = sp.symbols('tau xi mu n', positive=True)
eps = sp.symbols('eps')
def ser(name, K=2): 
    return sum(sp.Function(f'{name}{k}')(tau) * eps**k for k in range(K + 1))
w1 = ser('a')
w = {i: {1: ser(f'p{i}_'), -1: ser(f'm{i}_')} for i in (2, 3, 4)}
def Dm(s, f): return s * sp.diff(f, tau) + mu * (1 + s * (1 - eps)) * (-sp.diff(f, eps))
X = 1 - eps
s2 = w[2][1] + w[2][-1]
Ee = mu + X * (w1 - s2) / 2
def Om(s):
    Q2s = X * (Dm(s, w[2][s]) + s * mu * w[2][s]) + 2 * mu * (w[2][s] - w[3][s]) - X * w[2][s]**2 + 2 * X * w[3][s] * w[2][s] - 2 / n * X * w[4][s]**2
    A = X * (Dm(s, w[2][-s]) + s * mu * w[2][-s]) + mu * ((n - 1) * w1 + s2) + X * ((n - 1) * (w1 - s2)**2 - 4 * n * w[2][1] * w[2][-1]) / 4
    B = X * (Dm(s, w[3][-s]) + s * mu * w[3][-s]) - n * (n - 1) / 2 * (mu * w1 - X * w[2][1] * w[2][-1] + X * (w1 - s2)**2 / 4) - X * w[4][1] * w[4][-1]
    C = X * (Dm(s, w[4][-s]) + s * mu * w[4][-s]) + n / 2 * mu * (w[4][1] + w[4][-1]) - n / 2 * X * (w[4][1] * w[2][-1] + w[4][-1] * w[2][1])
    Xi = Dm(s, Ee) - (w[2][s] - w[3][s]) * Ee
    return dict(O1=A + Q2s + 2 * Xi, O2=A, O3=B, O4=C, O2s=Q2s, Xi=Xi)
for order in (0, 1):
    print('--- order eps^%d' % order)
    for nm in ['O1', 'O2', 'O3', 'O4', 'O2s']:
        for s in (1, -1):
            print(f'{nm}^{"+" if s>0 else "-"}:', sp.simplify(sp.expand(Om(s)[nm]).coeff(eps, order)))
