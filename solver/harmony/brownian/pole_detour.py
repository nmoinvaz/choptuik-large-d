"""Outward integration at D < 0 along the real axis, with a semicircular detour above each real pole of the solution.

For D < 0 the outward solution S(x; z, alpha) has a simple pole S ~ (2/x_p)/(x - x_p) on the real axis (the outer
profile 2z/(D + (z-1) x^2) has one at x^2 = -D/(z-1)), with a string of further poles leaving it into the complex
plane (0.7 apart near it). A step of the Taylor integrator along the real axis detects the pole from the ratio of the
last two series coefficients (p = x + a_{N-1}/a_N, exact for a simple pole at distance < radius), backs up to the last
state at least `back` before it, and continues along the polyline x_a -> p - R -> p + R e^{i 3pi/4} -> p + iR ->
p + R e^{i pi/4} -> p + R -> p + back (an upper semicircle of radius R), then along the axis again. Valid as the analytic
continuation from Im D > 0 (the pole is then below the axis).
"""
import flint
from flint import arb, acb
import sp_bvp2 as B
from sweep_path import ProbP, integrate_path


class ProbR(ProbP):
    R = 0.4
    back = 1.0
    trigger = 0.3

    def out(self, z, alpha):
        D = self.D
        S0 = 2*z/D
        c = B.centre(S0, alpha, D, int(1.3*flint.ctx.prec*0.30103) + 10)
        x1 = self.x1
        if abs(S0) > 1:
            x1 = B.mid(self.x1/abs(S0).sqrt())
        S = B.mid(sum((c[j]*x1**(2*j) for j in range(len(c))), acb(0)))
        dS = B.mid(sum((2*j*c[j]*x1**(2*j - 1) for j in range(1, len(c))), acb(0)))
        N, tol = self.N, self.tol
        x = acb(x1)
        xm = acb(self.xm)
        hist = []
        npoles = 0
        nst = 0
        while x.real.mid() < xm.real.mid() - arb(2)**(-flint.ctx.prec + 30):
            a = B.taylor(x, S, dS, alpha, D, N)
            r = min(abs(a[k]).mid()**(arb(-1)/k) for k in range(N - 4, N + 1) if a[k] != 0)
            nst += 1
            if nst > 20000:
                raise RuntimeError('pole_detour: too many steps at x = %s, |S| = %s, r = %s, npoles %d' % (x.real.str(6, radius=False), abs(S).str(4, radius=False), r.str(4, radius=False), npoles))
            if r < self.trigger and a[N] != 0 and npoles < 6:
                p = x + a[N - 1]/a[N]
                rel = p - x
                if getattr(self, 'verbose', False) and r < 0.01:
                    print('   dbg x', x.real.str(10, radius=False), 'r', r.str(3, radius=False), 'rel', rel.real.str(4, radius=False), rel.imag.str(4, radius=False), 'S', S.real.str(4, radius=False), S.imag.str(3, radius=False), flush=True)
                if abs(rel) < self.trigger and abs(rel.imag) < 0.3*abs(rel):
                    xp = p.real.mid()
                    if getattr(self, 'verbose', False):
                        print('   pole est at', p.real.str(8, radius=False), p.imag.str(3, radius=False), ' from x =', x.real.str(6, radius=False), ' |S| =', abs(S).str(4, radius=False), 'r', r.str(4, radius=False), flush=True)
                    # back up to the last stored state at least `back` before the pole
                    xa_state = None
                    for st in reversed(hist):
                        if (xp - st[0].real).mid() >= self.back:
                            xa_state = st
                            break
                    if xa_state is None and hist and (xp - hist[0][0].real).mid() >= 0.1:
                        xa_state = hist[0]
                    if xa_state is None:
                        raise RuntimeError('pole_detour: pole at %s within `back` of the previous detour' % xp.str(6, radius=False))
                    xa, Sa, dSa = xa_state
                    R = arb(self.R); s2 = arb(2).sqrt()/2
                    pts = [xa, acb(xp - R), acb(xp - R*s2, R*s2), acb(xp, R), acb(xp + R*s2, R*s2), acb(xp + R),
                           acb(xp + arb(self.back)*arb('0.618'))]
                    S, dS = integrate_path(pts, Sa, dSa, alpha, D, N, tol)
                    x = pts[-1]
                    hist = []
                    npoles += 1
                    self.last_pole = xp
                    continue
            h = min(r*arb('0.4'), xm.real - x.real)
            scale = abs(S) + abs(dS)*h
            while abs(a[N])*h**N > tol*scale:
                h = h*arb('0.7')
            h = B.mid(h)
            hist.append((x, S, dS))
            if len(hist) > 400:
                hist = hist[-400:]
            hp = [acb(1)]
            for k in range(N):
                hp.append(hp[-1]*h)
            S, dS = (B.mid(sum((a[k]*hp[k] for k in range(N + 1)), acb(0))),
                     B.mid(sum((k*a[k]*hp[k - 1] for k in range(1, N + 1)), acb(0))))
            x = B.mid(x + h)
        self.npoles = npoles
        # land exactly on xm (the loop stops within 2^-(prec-30))
        return S, dS
