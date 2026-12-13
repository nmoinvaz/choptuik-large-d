"""alpha_max at complex D (including D < 0) with the outward integration along a polyline in the complex x plane.

sweep_circle.py integrates outward on the real x axis. For D = |D| e^{i theta} and theta -> pi the pole of the outer
profile S ~ 2z/(D + (z-1)x^2) comes to the real axis, and at D < 0 it lies on it. S(x) is analytic in x, so the
outward solution can be continued above the pole; the inward solution (decaying, from X) is kept on the real axis
and matched with the outward one at x_m, S and S'. The polyline is  x1 -> 0.25 L -> (0.8 L, i h L) -> x_m,
L = sqrt|D|; h = 0 is the real path of sweep_circle.py.

Usage: sweep_path.py prec r M out j_lo:j_hi [N [h [xmfac [seed [sign]]]]]
  D = -(1/r) e^{... } is not used: D = e^{i theta}/r, theta_j = 2 pi j / M, j descending when j_lo > j_hi (as sweep_circle).
  h: lift of the path (default 0.5); xmfac: match at xmfac L, except that x_m is at least 1.3 |x_pole| where
  x_pole^2 = -D/(z-1) is the leading-order pole; sign = -1 puts the path below the axis (for theta > pi / checks).
  seed: jsonl whose record at the first j (same angle) seeds the chain (as sweep_circle).
Each point: planted alpha = 2 at z = 2D/(D-2) (exact), then the stationary point of alpha over ln z.
"""
import sys, json, time, math
import flint
from flint import arb, acb
import sp_bvp2 as B
from sweep_circle import alpha_of_z_c, alpha_max_c


def integrate_path(pts, S, dS, alpha, D, N, tol):
    """Taylor steps from pts[0] along the polyline to pts[-1] (acb points). Returns S, dS at the end."""
    x = pts[0]
    nst = 0
    for xb in pts[1:]:
        d = xb - x
        ln = abs(d).mid()
        d = B.mid(d/ln)
        done = arb(0)
        while ln - done > arb(2)**(-prec_bits() + 30):
            a = B.taylor(x, S, dS, alpha, D, N)
            r = min(abs(a[k]).mid()**(arb(-1)/k) for k in range(N - 4, N + 1) if a[k] != 0)
            h = min(r*arb('0.4'), ln - done)
            nst += 1
            if nst > MAXSTEPS:
                raise RuntimeError('integrate_path: more than %d steps, at x = %s, |S| = %s' % (MAXSTEPS, x.str(8, radius=False), abs(S).str(4, radius=False)))
            scale = abs(S) + abs(dS)*h
            while abs(a[N])*h**N > tol*scale:
                h = h*arb('0.7')
            h = B.mid(h)
            hc = d*h
            hp = [acb(1)]
            for k in range(N):
                hp.append(hp[-1]*hc)
            S, dS = (B.mid(sum((a[k]*hp[k] for k in range(N + 1)), acb(0))),
                     B.mid(sum((k*a[k]*hp[k - 1] for k in range(1, N + 1)), acb(0))))
            done = done + h
            x = B.mid(x + hc)
        x = xb   # snap onto the waypoint (the loop stops within 2^-(prec-30) of it)
    return S, dS


MAXSTEPS = 4000


def prec_bits():
    return flint.ctx.prec


class ProbP(B.Prob):
    def __init__(self, D, X, xm, N, h=0.5, x1='0.5', sign=1):
        self.D, self.X, self.xm, self.N = D, arb(X), arb(xm), N
        self.x1 = arb(x1)
        self.nl = 0
        self.h = h
        self.sign = sign
        self.tol = arb(2)**(-flint.ctx.prec + 8)

    def waypoints(self, x1):
        L = arb(abs(self.D).mid()).sqrt()
        xm = acb(self.xm)
        if self.h == 0:
            return [acb(x1), xm]
        pts = [acb(x1), acb(max(0.25*float(L.mid()), float(x1.mid()) + 0.1)),
               acb(0.8*L.mid(), self.sign*self.h*L.mid()), xm]
        return pts

    def out(self, z, alpha):
        S0 = 2*z/self.D
        c = B.centre(S0, alpha, self.D, int(1.3*flint.ctx.prec*0.30103) + 10)
        x1 = self.x1
        if abs(S0) > 1:
            x1 = B.mid(self.x1/abs(S0).sqrt())
        S = sum((c[j]*x1**(2*j) for j in range(len(c))), acb(0))
        dS = sum((2*j*c[j]*x1**(2*j - 1) for j in range(1, len(c))), acb(0))
        S, dS = integrate_path(self.waypoints(x1), B.mid(S), B.mid(dS), alpha, self.D, self.N, self.tol)
        return S, dS


def make_problem(D, prec, N, h, xmfac, digits, sign=1, zc=None, adaptive=False):
    """Problem for complex D: match at xm = max(xmfac L, 1.3 |x_pole|, 2), L = sqrt|D|; X so the inward error is below 10^-digits."""
    Dabs = float(abs(D).mid())
    L = math.sqrt(Dabs)
    xm = max(2.0, xmfac*L)
    if D.real.mid() < 0 and zc is not None:
        xp = math.sqrt(Dabs/max(float(zc.real.mid()) - 1, 0.3))
        xm = max(xm, 1.3*xp)
    ReD = float(D.real.mid())
    f = lambda x: x*x/2 - (ReD + 2 - 4.4)*math.log(x)
    X = xm + 1
    while f(X) - f(xm) < (digits + 6)*math.log(10):
        X += 0.25
    if adaptive:
        from pole_detour import ProbR
        return ProbR(D, '%.2f' % X, '%.4f' % xm, N, h=h, sign=sign), X, xm
    return ProbP(D, '%.2f' % X, '%.4f' % xm, N, h=h, sign=sign), X, xm


def planted_A(P, D, zc, prec):
    hh = arb(2)**(-prec//2)
    A0 = P.A_guess(zc, acb(2))
    So, _ = P.out(zc, acb(2))
    for _ in range(60):
        Si, _ = P.inn(A0, acb(2))
        Sj, _ = P.inn(A0 + hh, acb(2))
        dA = -(So - Si)/(-(Sj - Si)/hh)
        if abs(dA) > abs(A0)/3:
            dA = dA*abs(A0)/3/abs(dA)
        A0 = B.mid(A0 + dA)
        if abs(dA) < arb(2)**(-prec//2):
            break
    return A0


if __name__ == '__main__':
    prec = int(sys.argv[1]); flint.ctx.prec = prec
    r = arb(sys.argv[2]); M = int(sys.argv[3]); out = sys.argv[4]
    j_lo, j_hi = (int(t) for t in sys.argv[5].split(':'))
    N = int(sys.argv[6]) if len(sys.argv) > 6 else 28
    h = float(sys.argv[7]) if len(sys.argv) > 7 else 0.5
    xmfac = float(sys.argv[8]) if len(sys.argv) > 8 else 1.0
    seed = sys.argv[9] if len(sys.argv) > 9 and sys.argv[9] else None
    sign = int(sys.argv[10]) if len(sys.argv) > 10 else 1
    digits = prec*0.30103
    js = range(j_lo, j_hi + 1) if j_lo <= j_hi else range(j_lo, j_hi - 1, -1)
    prev = None
    seed_rec = None
    if seed:
        recs = [json.loads(l) for l in open(seed)]
        seed_rec = next(rr for rr in recs if rr['j'] == j_lo and rr['r'] == sys.argv[2]) if any(rr['j'] == j_lo and rr['r'] == sys.argv[2] for rr in recs) else next(rr for rr in recs if rr['j'] == j_lo)
    for j in js:
        t0 = time.time()
        theta = 2*arb.pi()*j/M
        D = acb(0, theta).exp()/r
        zc = 2*D/(D - 2)
        P, X, xm = make_problem(D, prec, N, h, xmfac, digits, sign, zc)
        tol = arb(2)**(-prec + 20)
        hh = arb(2)**(-prec//2)
        A0 = planted_A(P, D, zc, prec)
        ap, Ap = alpha_of_z_c(P, zc, A0, acb(2), tol)
        rel = abs(ap - 2)
        if prev is None:
            if seed_rec is not None:
                z0 = acb(arb(seed_rec['z_re']), arb(seed_rec['z_im'])); al0 = acb(arb(seed_rec['alpha_re']), arb(seed_rec['alpha_im']))
            else:
                # cold start from the leading 1/D terms: z ~ 4 + (41/2 - 6 ln 2)/D, alpha ~ 2 + 1/(2D) + 11/(16 D^2)
                z0 = 4 + (arb(41)/2 - 6*arb(2).log())/D; al0 = 2 + 1/(2*D) + arb(11)/(16*D*D)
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
        rec = dict(j=j, M=M, r=sys.argv[2], prec=prec, N=N, nl=0, path_h=h, path_sign=sign, xmfac=xmfac, X='%.2f' % X, xm='%.4f' % xm,
                   D_re=D.real.str(40, radius=False), D_im=D.imag.str(40, radius=False),
                   alpha_re=am.real.str(50, radius=False), alpha_im=am.imag.str(50, radius=False),
                   z_re=zs.real.str(30, radius=False), z_im=zs.imag.str(30, radius=False),
                   A_re=As.real.str(20, radius=False), A_im=As.imag.str(20, radius=False),
                   d2_re=d2.real.str(12, radius=False), d2_im=d2.imag.str(12, radius=False),
                   planted_rel=rel.str(4, radius=False), secs=round(time.time() - t0, 1))
        print(json.dumps(rec), flush=True)
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
