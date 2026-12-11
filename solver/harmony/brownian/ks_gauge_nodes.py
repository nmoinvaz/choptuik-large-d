"""Sign changes of the gauge mode psi_g = 2 S0 + x S0' = (x^2 S0)'/x of a Keller-Segel profile (alpha = 2 of SC02 (97)).

psi_g solves the linearized equation at lam = 1 (time shift T -> T + delta; checked symbolically for the explicit
profile). If the linearized operator is self-adjoint in L^2(w), w = x^(D+1) exp(-int (1 - S0) x dx), the
eigenfunction of the n-th largest eigenvalue has n sign changes, so the number of eigenvalues above 1 is the number of
sign changes of psi_g on (0, inf). This is a Sturm cross-check of the winding count, not the count itself.

    python3 ks_gauge_nodes.py D PROFILE(1|2|3) [prec] [dx]
Profile 1 is the explicit S0 = 4/(D - 2 + x^2) (no sign change: psi_g = 8 (D-2)/(D-2+x^2)^2 > 0). Profiles 2, 3 are the
alpha = 2 crossings of sp_bvp2.z_of_alpha started from the D = 3 values continued by ks_profile2.py's start points
(the start z for D != 3 is given by --z=).  Midpoint arb arithmetic; the S0, S0' samples come from
sp_bvp2's Taylor integrator outward from the centre series (x <= xm) and inward from X (x >= xm).
"""
import sys
import flint
from flint import arb
import sp_bvp2 as B

args = [a for a in sys.argv[1:] if not a.startswith('--')]
Dstr, prof = args[0], args[1]
prec = int(args[2]) if len(args) > 2 else 110
dx = arb(args[3]) if len(args) > 3 else arb('0.05')
zarg = [a.split('=')[1] for a in sys.argv[1:] if a.startswith('--z=')]
flint.ctx.prec = prec
D = arb(Dstr)
X = '13' if prec <= 110 else '14'
xm = arb('2')
N = 26
tol = arb(2)**(-prec + 20)
sg = lambda v: 1 if v > 0 else -1


def nodes_of(xs, g):
    ch = [(xs[i], xs[i + 1]) for i in range(len(g) - 1) if sg(g[i]) != sg(g[i + 1])]
    return ch


if prof == '1':
    xs = [dx*(i + 1) for i in range(int(12/float(args[3] if len(args) > 3 else '0.05')))]
    g = [8*(D - 2)/(D - 2 + x*x)**2 for x in xs]
else:
    z0, A0 = {'2': ('2300', '1.6'), '3': ('150000', '1.3')}[prof]
    P3 = B.Prob(Dstr, X, '2', N)
    if zarg:
        z, A = B.z_of_alpha(P3, arb(2), arb('1.7'), arb(zarg[0]), tol)
    else:
        z, A = B.z_of_alpha(P3, arb(2), arb(A0), arb(z0), tol)
    print('profile', prof, 'D', Dstr, 'z =', z.str(20, radius=False), 'A =', A.str(10, radius=False), flush=True)
    P = B.Prob(Dstr, X, '2', N)
    S0 = 2*z/D
    c = B.centre(S0, arb(2), D, 4*N)
    x1 = B.mid(P.x1/S0.sqrt()) if S0 > 1 else P.x1
    S = sum((c[j]*x1**(2*j) for j in range(len(c))), arb(0))
    dS = sum((2*j*c[j]*x1**(2*j - 1) for j in range(1, len(c))), arb(0))
    S, dS = B.mid(S), B.mid(dS)
    x = x1
    xs, g = [x], [2*S + x*dS]
    k = 1
    while x < xm - arb('1e-9'):
        xn = B.mid(x*arb('1.03'))      # geometric: the core of a high-z profile is narrow (~ 1/sqrt(S0))
        if xn > xm:
            xn = xm
        S, dS, n = B.integrate(x, S, dS, xn, arb(2), D, N, P.tol)
        x = xn
        xs.append(x); g.append(2*S + x*dS)
    # inward from X
    Xv = arb(X)
    al = arb(2)
    c1 = al*(D - al)/2
    d1 = A*(al - D)/al
    xa = Xv**(-al)
    Si = A*xa*(1 + c1/Xv**2 + d1*xa)
    dSi = A*xa*(-al/Xv + c1*(-al - 2)/Xv**3 + d1*(-2*al)*xa/Xv)
    Si, dSi = B.mid(Si), B.mid(dSi)
    xi = Xv
    xin, gin = [xi], [2*Si + xi*dSi]
    k = 1
    while xi - dx > xm + arb('1e-9'):
        xn = B.mid(Xv - dx*k)
        Si, dSi, n = B.integrate(xi, Si, dSi, xn, al, D, N, P.tol)
        xi = xn
        k += 1
        xin.append(xi); gin.append(2*Si + xi*dSi)
    xs = xs + list(reversed(xin))
    g = g + list(reversed(gin))
ch = nodes_of(xs, g)
print('D', Dstr, 'profile', prof, 'grid points', len(xs), 'sign changes of psi_g:', len(ch),
      'at x in', [(a.str(4, radius=False), b.str(4, radius=False)) for a, b in ch])
