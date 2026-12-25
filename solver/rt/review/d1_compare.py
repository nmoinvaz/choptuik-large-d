"""d1_compare.py: put the xi-derivatives of rt_shoot_eqs_check.py / eqs.rs (transcribed here from the formulas for T_i, R_i, der) into the
independently derived Omega_n of step1_derivation.md at random points; remainders must vanish. kk scales omega_4 -> kk * omega_4 in mine."""
import sympy as sp, random, sys
tau, X, mu, n = sp.symbols('tau X mu n')
names = ['w', 's2', 'd2', 's3', 'd3', 's4', 'd4']
F = {k: sp.Symbol(k) for k in names}; Ft = {k: sp.Symbol(k + 't') for k in names}; wx = sp.Symbol('wx')
kk = sp.Symbol('kk')
w, s2, d2, s3, d3, s4, d4 = (F[k] for k in names)
n2, n3 = n, n - 1
mut = sys.argv[1] if len(sys.argv) > 1 else None
c = lambda key: sp.Rational(1001, 1000) if mut == key else 1
R1 = c('R1')*(2*n3*(w**2 + d2**2) - 4*n2*w*s2 + 4*(s3*w + d3*d2) - 2*(s4**2 + d4**2))
R2 = c('R2')*(n3*(w**2 - 2*w*s2) - s2**2 + n2*d2**2)
R3 = c('R3')*(n3*(s2*w - w**2/2 - d2**2/2) - (s4**2 - d4**2)/2)
R4 = c('R4')*(s4*s2 - d4*d2)
T = {2: (2*n3*w + 2*s2) + X*R2/(2*mu), 3: -n3*n2*w + n2*X*R3/(2*mu), 4: n2*s4 - n2*X*R4/(2*mu)}
der = {w: (-n2*w - X*R1/(8*mu))/X}
for i in (2, 3, 4):
    s, d = F[f's{i}'], F[f'd{i}']
    Ls, Ld = s + Ft[f's{i}']/mu, d + Ft[f'd{i}']/mu
    der[s] = (X**2*Ls + X*Ld - T[i])/(X*(1 - X**2))
    der[d] = s + X*der[s] + Ft[f's{i}']/mu
dx = {k: (wx if k == 'w' else der[F[k]]) for k in names}
def Dop(sg, e):
    return sum(sp.diff(e, F[k])*(sg*Ft[k] + mu*(1 + sg*X)*dx[k]) for k in names)
om = {(i, sg): (F[f's{i}'] + sg*F[f'd{i}'])/2 for i in (2, 3, 4) for sg in (1, -1)}
o2, o3, o4 = ({sg: om[i, sg] for sg in (1, -1)} for i in (2, 3, 4))
o4 = {sg: kk*v for sg, v in o4.items()}
S2 = s2
E = mu + X*(w - S2)/2
def DopE(sg):   # E depends on w, s2 and X
    return sg*sp.Symbol('Et') + mu*(1 + sg*X)*sp.Symbol('Ex')
Et = (X*(Ft['w'] - Ft['s2'])/2)
Ex = (w - s2)/2 + X*(wx - dx['s2'])/2
out = {}
for sg in (1, -1):
    ms = -sg
    out[f'O2{sg}'] = X*(Dop(sg, o2[ms]) + sg*mu*o2[ms]) + mu*((n - 1)*w + S2) + X*((n - 1)*(w - S2)**2 - 4*n*o2[1]*o2[-1])/4
    out[f'O3{sg}'] = X*(Dop(sg, o3[ms]) + sg*mu*o3[ms]) - n*(n - 1)/2*(mu*w - X*o2[1]*o2[-1] + X*(w - S2)**2/4) - X*o4[1]*o4[-1]
    out[f'O4{sg}'] = X*(Dop(sg, o4[ms]) + sg*mu*o4[ms]) + n/2*mu*(o4[1] + o4[-1]) - n/2*X*(o4[1]*o2[-1] + o4[-1]*o2[1])
    out[f'S{sg}'] = X*(Dop(sg, o2[sg]) + sg*mu*o2[sg]) + 2*mu*(o2[sg] - o3[sg]) - X*o2[sg]**2 + 2*X*o3[sg]*o2[sg] - 2/n*X*o4[sg]**2
    out[f'Xi{sg}'] = sg*Et + mu*(1 + sg*X)*Ex - (o2[sg] - o3[sg])*E
    out[f'O1{sg}'] = out[f'O2{sg}'] + out[f'S{sg}'] + 2*out[f'Xi{sg}']
random.seed(5)
pt = {X: sp.Rational(random.randint(1, 9), 10), mu: sp.Rational(random.randint(5, 20), 10), n: sp.Rational(33, 10)}
for k in names: pt[F[k]] = sp.Rational(random.randint(-9, 9), 7); pt[Ft[k]] = sp.Rational(random.randint(-9, 9), 5)
pt[wx] = sp.Rational(3, 7)
for nm, e in out.items():
    ev = sp.expand(e.subs(pt)) if False else e.subs(pt)
    ev = sp.expand(ev)
    if ev.has(kk):
        print(nm, ' = ', sp.collect(ev, kk), '; kk^2 root(s):', sp.solve(ev.subs(kk, sp.sqrt(sp.Symbol('K'))), sp.Symbol('K')))
    else:
        print(nm, ' = ', sp.N(ev, 6))
print('--- omega_1 derivative: mine from O1+ + O1- (kk^2 = n/2), theirs der[w]')
K2 = pt[n]/2
sm = (out['O11'] + out['O1-1']).subs(kk, sp.sqrt(K2)).subs({k: v for k, v in pt.items() if k != wx})
sol = sp.solve(sm, wx)
th = der[w].subs({k: v for k, v in pt.items() if k != wx})
print('mine', sol, ' theirs', th)
df = (out['O11'] - out['O1-1']).subs(kk, sp.sqrt(K2)).subs({k: v for k, v in pt.items() if k != wx})
print('diff combination has wx coefficient', sp.diff(df, wx))
