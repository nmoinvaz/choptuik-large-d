"""d1_frob0.py: Frobenius expansion at xi = 0 of the eight equations Omega1,2,3,4^sigma_n (and the constraint Omega2#^sigma) with the parity
omega_i^+(tau,xi) = -omega_i^-(tau,-xi): omega1, s_i odd and d_i even in xi. Prints the conditions order by order."""
import sympy as sp
tau, xi, mu, n = sp.symbols('tau xi mu n', positive=True)
K = 4
def ser(name, odd):
    cs = [sp.Function(f'{name}{k}')(tau) for k in range(K + 1)]
    return sum(c * xi**(k) for k, c in enumerate(cs) if (k % 2 == (1 if odd else 0))), cs
w1, c1 = ser('a', True)
S, D = {}, {}
for i in (2, 3, 4):
    S[i], _ = ser(f's{i}_', True); D[i], _ = ser(f'd{i}_', False)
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
    O1 = A + Q2s + 2 * Xi
    return dict(O1=O1, O2=A, O3=B, O4=C, O2s=Q2s, Xi=Xi)
names = ['O1', 'O2', 'O3', 'O4', 'O2s']
for order in range(0, 3):
    print('--- order xi^%d' % order)
    for nm in names:
        for s in (1, -1):
            e = sp.expand(Om(s)[nm]).coeff(xi, order)
            e = sp.simplify(e)
            print(f'{nm}^{"+" if s>0 else "-"}:', e)

print('=== solve order xi^1 of O1..O4, substitute in O2s')
g, d4 = sp.Function('g')(tau), sp.Function('d4_0')(tau)
sub0 = {sp.Function('d2_0')(tau): g, sp.Function('d3_0')(tau): g}
eqs = [sp.expand(Om(1)[nm]).coeff(xi, 1).subs(sub0).doit() for nm in names]
unk = [c1[1], sp.Function('s2_1')(tau), sp.Function('s3_1')(tau), sp.Function('s4_1')(tau)]
sol = sp.solve(eqs[:4], unk, dict=True)[0]
for k, v in sol.items(): print(k, '=', sp.simplify(v))
cons = sp.simplify(eqs[4].subs(sol).doit())
print('O2s order 1 after substitution:', sp.factor(cons))
# order 2
sub1 = {k: v for k, v in sol.items()}
d2s = [sp.Function('d2_2')(tau), sp.Function('d3_2')(tau), sp.Function('d4_2')(tau)]
e2 = {nm: sp.expand(Om(1)[nm]).coeff(xi, 2).subs(sub0).doit() for nm in names}
solD = sp.solve([e2['O2'], e2['O3'], e2['O4']], d2s, dict=True)[0]
print('d_i2 from O2,O3,O4:'); [print(' ', k, '=', sp.simplify(v.subs(sub1).doit())) for k, v in solD.items()]
r1 = sp.simplify(e2['O1'].subs(sub1).doit())
print('O1 order 2 after substitution (relation between g and d4):', sp.factor(r1))
r2 = sp.simplify(e2['O2s'].subs(solD).subs(sub1).doit())
print('O2s order 2 after substitution:', sp.factor(r2))
