"""alpha_max(D) at complex D = e^{i theta} / r on the circle |1/D| = r, for the Taylor coefficients of
alpha_max - 2 = sum a_k u^k in u = 1/D by least squares over the points (radius.py `lsq`).
Limits found: the points to theta ~ 67 degrees (r = 0.05) and 90 degrees (r = 0.1) are consistent (planted
check, smooth in theta); beyond that the Newton step converges to other roots of the matching conditions
(the root changes with xmfac), so no point there is kept; and at D = -|D| the exact solution has a pole on
the real x axis (D = -10: x = 3.87), where the integration fails.

alpha_max(D) is analytic in D, so the same shooting (sp_bvp2.py, acb in place of arb for D, z, alpha, A;
x stays real) follows it along the circle by continuation in theta. alpha_max(conj D) = conj alpha_max(D),
so only theta in [0, pi] is run. Planted alpha = 2 check at each D (z = 2D/(D-2), analytic in D).

Usage: sweep_circle.py prec r M out j_lo:j_hi [N [nl [seed [xmfac]]]]   theta_j = 2 pi j / M, j = j_lo..j_hi (inclusive;
descending when j_lo > j_hi). Each point starts from the previous one's (z, A, alpha); the first from the
exact alpha = 2 solution at z = 2D/(D-2). The 8th argument is a jsonl whose record next to the first j
(same angle, if from another circle) seeds the chain. xmfac < 1 moves the match inward: off the real axis
the match at the turning point makes the Newton step wander onto other branches (D = 20 e^{i 13 pi/32}: 1.0 and
0.9 land on alpha = 1.93 and 1.59, 0.7 on the continuation).
Appends one JSON line per point to out.
"""
import sys, json, time, math
import flint
from flint import arb, acb
import sp_bvp2 as B


class ProbC(B.Prob):
    def __init__(self, D, X, xm, N, x1='0.5'):
        self.D, self.X, self.xm, self.N = D, arb(X), arb(xm), N
        self.x1 = arb(x1)
        self.nl = 1
        self.tol = arb(2)**(-flint.ctx.prec + 8)

    def out(self, z, alpha):
        S0 = 2*z/self.D
        c = B.centre(S0, alpha, self.D, 4*self.N)
        x1 = self.x1
        if abs(S0) > 1:
            x1 = B.mid(self.x1/abs(S0).sqrt())
        S = sum((c[j]*x1**(2*j) for j in range(len(c))), acb(0))
        dS = sum((2*j*c[j]*x1**(2*j - 1) for j in range(1, len(c))), acb(0))
        S, dS, n = B.integrate(x1, B.mid(S), B.mid(dS), self.xm, alpha, self.D, self.N, self.tol)
        return S, dS


def alpha_of_z_c(P, z, A0, al0, tol, itmax=40):
    """(A, alpha) at fixed z: Newton with a forward-difference Jacobian, steps capped and halved until
    |F| falls (the undamped step of sp_bvp2.solve2 leaves the branch off the real axis)."""
    h = arb(2)**(-flint.ctx.prec//2)
    u, v = acb(A0), acb(al0)
    f1, f2 = P.F(z, u, v)
    nf = abs(f1) + abs(f2)
    for it in range(itmax):
        a1, a2 = P.F(z, u + h, v)
        b1, b2 = P.F(z, u, v + h)
        J11, J21 = (a1 - f1)/h, (a2 - f2)/h
        J12, J22 = (b1 - f1)/h, (b2 - f2)/h
        det = J11*J22 - J12*J21
        du = -(J22*f1 - J12*f2)/det
        dv = -(-J21*f1 + J11*f2)/det
        cap = max(float((abs(du)/abs(u)/arb('0.2')).mid()), float((abs(dv)/arb('0.05')).mid()), 1.0)
        lam = arb(1)/cap
        for _ in range(12):
            un, vn = B.mid(u + lam*du), B.mid(v + lam*dv)
            g1, g2 = P.F(z, un, vn)
            ng = abs(g1) + abs(g2)
            if ng < nf or ng < tol:
                break
            lam = lam/2
        step = lam*(abs(du) + abs(dv))
        u, v, f1, f2, nf = un, vn, g1, g2, ng
        if step < tol:
            break
        if it > 2 and step < arb(2)**(-flint.ctx.prec//2) and nf < arb(2)**(-flint.ctx.prec//2):
            break
    return v, u


def alpha_max_c(P, z0, A0, al0, tol):
    """Stationary point of alpha over u = ln z (complex Newton on d alpha/du, central differences)."""
    du = arb(2)**(-flint.ctx.prec//4)
    u, A, al = acb(z0).log(), acb(A0), acb(al0)
    for it in range(24):
        am, _ = alpha_of_z_c(P, (u - du).exp(), A, al, tol)
        a0, A = alpha_of_z_c(P, u.exp(), A, al, tol)
        ap, _ = alpha_of_z_c(P, (u + du).exp(), A, al, tol)
        d1 = (ap - am)/(2*du)
        d2 = (ap - 2*a0 + am)/(du*du)
        step = B.mid(-d1/d2)
        if abs(step) > arb('0.3'):
            step = B.mid(step*arb('0.3')/abs(step))
        u = B.mid(u + step)
        al = a0
        if abs(step) < arb(2)**(-flint.ctx.prec//2 + 16):
            break
        if it > 3 and abs(step) < arb(2)**(-flint.ctx.prec//3):
            break
    a_fin, A = alpha_of_z_c(P, u.exp(), A, al, tol)
    return a_fin, u.exp(), A, d2


if __name__ == '__main__':
    prec = int(sys.argv[1]); flint.ctx.prec = prec
    r = arb(sys.argv[2]); M = int(sys.argv[3]); out = sys.argv[4]
    j_lo, j_hi = (int(t) for t in sys.argv[5].split(':'))
    N = int(sys.argv[6]) if len(sys.argv) > 6 else 28
    nl = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    seed = sys.argv[8] if len(sys.argv) > 8 and sys.argv[8] else None   # jsonl holding the neighbour of the first j
    xmfac = float(sys.argv[9]) if len(sys.argv) > 9 else 1.0   # match at xmfac sqrt|D|
    digits = prec*0.30103
    js = range(j_lo, j_hi + 1) if j_lo <= j_hi else range(j_lo, j_hi - 1, -1)
    prev = None   # (z, A, alpha) of the neighbouring point: the start of the next one
    seed_rec = None
    if seed:
        recs = [json.loads(l) for l in open(seed)]
        if recs[0]['r'] == sys.argv[2]:   # same circle: the neighbour of the first j
            want = j_lo - 1 if j_lo <= j_hi else j_lo + 1
        else:                             # another circle: the same angle
            want = j_lo
        seed_rec = next(r for r in recs if r['j'] == want)
    for j in js:
        t0 = time.time()
        theta = 2*arb.pi()*j/M
        D = acb(0, theta).exp()/r   # u = 1/D = r e^{-i theta}
        Dabs = float(abs(D).mid())
        xm = max(2.0, xmfac*math.sqrt(Dabs))
        f = lambda x: x*x/2 - (float(D.real.mid()) + 2 - 4.4)*math.log(x)
        X = xm + 1
        while f(X) - f(xm) < (digits + 6)*math.log(10):
            X += 0.25
        P = ProbC(D, '%.2f' % X, '%.4f' % xm, N)
        P.nl = nl
        tol = arb(2)**(-prec + 20)
        zc = 2*D/(D - 2)
        # alpha = 2 at z = zc is exact: A from a 1-D Newton on S(xm) at alpha = 2 (the 2-D Newton from the
        # outer-profile guess diverges off the real axis), then the walk in z to the maximum
        A0 = P.A_guess(zc, acb(2))
        hh = arb(2)**(-prec//2)
        So, _ = P.out(zc, acb(2))
        for _ in range(30):
            Si, _ = P.inn(A0, acb(2))
            Sj, _ = P.inn(A0 + hh, acb(2))
            dA = -(So - Si)/(-(Sj - Si)/hh)
            A0 = B.mid(A0 + dA)
            if abs(dA) < arb(2)**(-prec//2):
                break
        ap, Ap = alpha_of_z_c(P, zc, A0, acb(2), tol)
        rel = abs(ap - 2)
        if prev is None and seed_rec is not None:
            # A for the neighbour's (z, alpha) on this D: 1-D Newton on S(xm) at fixed z and alpha
            z0 = acb(arb(seed_rec['z_re']), arb(seed_rec['z_im'])); al0 = acb(arb(seed_rec['alpha_re']), arb(seed_rec['alpha_im']))
            A1 = P.A_guess(z0, al0)
            So1, _ = P.out(z0, al0)
            for _ in range(40):
                Si, _ = P.inn(A1, al0); Sj, _ = P.inn(A1 + hh, al0)
                dA = -(So1 - Si)/(-(Sj - Si)/hh)
                if abs(dA) > abs(A1)/5: dA = dA*abs(A1)/5/abs(dA)
                A1 = B.mid(A1 + dA)
                if abs(dA) < arb(2)**(-prec//2): break
            prev = (z0, A1, al0)
        am, zs, As, d2 = alpha_max_c(P, *(prev if prev else (zc, Ap, ap)), tol)
        prev = (zs, As, am)
        rec = dict(j=j, M=M, r=sys.argv[2], prec=prec, N=N, nl=nl, xmfac=xmfac, X='%.2f' % X, xm='%.4f' % xm,
                   D_re=D.real.str(40, radius=False), D_im=D.imag.str(40, radius=False),
                   alpha_re=am.real.str(50, radius=False), alpha_im=am.imag.str(50, radius=False),
                   z_re=zs.real.str(30, radius=False), z_im=zs.imag.str(30, radius=False),
                   A_re=As.real.str(20, radius=False), A_im=As.imag.str(20, radius=False),
                   planted_rel=rel.str(4, radius=False), secs=round(time.time() - t0, 1))
        print(json.dumps(rec), flush=True)
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
