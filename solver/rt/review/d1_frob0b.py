"""d1_frob0b.py: Frobenius at xi = 0 to order xi^5, solved order by order for symbolic n. Free: g = d2_0 = d3_0 and d4_0 (functions of tau).
At each order k the unknowns a_k, s_i_k (k odd) or d_i_k (k even) are solved from Omega1..4^+ and the leftover relations (Omega1^+ - Omega1^-, Omega2#^+-,
Omega2^+ - Omega2^-, ...) are printed: they must vanish if g and d4_0 are free."""
import sympy as sp
exec(open('d1_frob0.py').read().split("K = 4")[0])
K = 6
def ser(name, odd):
    cs = [sp.Function(f'{name}{k}')(tau) for k in range(K + 1)]
    return sum(c * xi**k for k, c in enumerate(cs) if k % 2 == (1 if odd else 0)), cs
w1, c1 = ser('a', True)
S, D, cS, cD = {}, {}, {}, {}
for i in (2, 3, 4):
    S[i], cS[i] = ser(f's{i}_', True); D[i], cD[i] = ser(f'd{i}_', False)
g, d40 = sp.Function('g')(tau), sp.Function('d4z')(tau)
w = {i: {1: (S[i] + D[i]) / 2, -1: (S[i] - D[i]) / 2} for i in (2, 3, 4)}
Dm = lambda s, f: s * sp.diff(f, tau) + mu * (1 + s * xi) * sp.diff(f, xi)
s2 = w[2][1] + w[2][-1]
Ee = mu + xi * (w1 - s2) / 2
def Om(s):
    Q2s = xi * (Dm(s, w[2][s]) + s * mu * w[2][s]) + 2 * mu * (w[2][s] - w[3][s]) - xi * w[2][s]**2 + 2 * xi * w[3][s] * w[2][s] - 2 / n * xi * w[4][s]**2
    A = xi * (Dm(s, w[2][-s]) + s * mu * w[2][-s]) + mu * ((n - 1) * w1 + s2) + xi * ((n - 1) * (w1 - s2)**2 - 4 * n * w[2][1] * w[2][-1]) / 4
    B = xi * (Dm(s, w[3][-s]) + s * mu * w[3][-s]) - n * (n - 1) / 2 * (mu * w1 - xi * w[2][1] * w[2][-1] + xi * (w1 - s2)**2 / 4) - xi * w[4][1] * w[4][-1]
    C = xi * (Dm(s, w[4][-s]) + s * mu * w[4][-s]) + n / 2 * mu * (w[4][1] + w[4][-1]) - n / 2 * xi * (w[4][1] * w[2][-1] + w[4][-1] * w[2][1])
    Xi = Dm(s, Ee) - (w[2][s] - w[3][s]) * Ee
    return dict(O1=A + Q2s + 2 * Xi, O2=A, O3=B, O4=C, O2s=Q2s)
Ep, Em = {k: sp.expand(v) for k, v in Om(1).items()}, {k: sp.expand(v) for k, v in Om(-1).items()}
known = {cD[2][0]: g, cD[3][0]: g, cD[4][0]: d40}
for k in range(1, K):
    unk = [c1[k]] + [cS[i][k] for i in (2, 3, 4)] if k % 2 else [cD[i][k] for i in (2, 3, 4)]
    eqs = [Ep[nm].coeff(xi, k).subs(known).doit() for nm in ('O1', 'O2', 'O3', 'O4')] if k % 2 else [Ep[nm].coeff(xi, k).subs(known).doit() for nm in ('O2', 'O3', 'O4')]
    sol = sp.solve(eqs, unk, dict=True)[0]
    sol = {a: sp.simplify(b) for a, b in sol.items()}
    known.update(sol)
    left = {}
    for nm in ('O1', 'O2', 'O3', 'O4', 'O2s'):
        for lab, E_ in (('+', Ep), ('-', Em)):
            r_ = sp.simplify(E_[nm].coeff(xi, k).subs(known).doit())
            if r_ != 0: left[nm + lab] = r_
    print('order', k, 'solved', [str(u) for u in unk], '| leftover nonzero relations:', {a: sp.factor(b) for a, b in left.items()} if left else 'none', flush=True)
