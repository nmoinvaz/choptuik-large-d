"""Hernanz's outgoing-cone equations (arXiv-less technical report, 22 Dec 2026, Eqs. (11)-(15)) for real D, by sympy.

Numerical test, not a proof. With k = D - 2 the sphere dimension, g = -Omega^2 du dV + r^2 dw_k and Ric = 2 dphi dphi,
the script
  A. checks the warped-product Ricci formulas against the explicit metric at k = 2 and k = 3, then takes the field
     equations for real k from them;
  B. writes the similarity-variable cone functions as expressions in l(sigma), rho(sigma, s), G(sigma, s), phi(sigma, s)
     (r = l rho, Omega^2 = 4 l^2 e^(2 sigma) e^G, u = -e^(-sigma), V = u (1 - s)) and checks, modulo the field
     equations, that the claimed cone equations hold: the Riccati form of rho'', the beta, Z and mass equations with the
     averaging operators A_p f = s^(-p-1) int_0^s t^p f dt, p = k - 2, k/2 - 1, k, the evolution of W and of q, and the
     scale equation. Exact reduction of every second derivative by the field equations, then evaluation at random
     rational jets in 40-digit arithmetic; the largest residual is printed.
  C. at k = 2 repeats B with Hernanz's own formulas (11)-(12) written out literally.
  D. prints the averaging operators the real-D system needs, their norms 1/(p+1) on A(E_eta), and where they stop being
     bounded.
Status of the output: checked symbolically (A) and checked by random jets in 40-digit arithmetic (B, C).

--mutate=NAME changes one coefficient of the claimed equations (raych, beta, zeq, mass, nw, nq, scale) and must exit 1.
Run: python3 solver/rt/cone_realD_check.py [--mutate=NAME] [--csv=PATH]
The tracked table solver/rt/data/rt_nk_cone_operators.csv is made by --csv=solver/rt/data/rt_nk_cone_operators.csv.
"""
import csv
import random
import sys

import sympy as sp

PREC = 40
TOL = 1e-25

sig, s = sp.symbols('sigma s', real=True)
u_, V_ = sp.symbols('u V', real=True)


# ------------------------------------------------------------------ A. covariant equations
def ricci(g, X):
    n = len(X)
    ginv = g.inv()
    Gam = [[[sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    Ric = sp.zeros(n, n)
    for b in range(n):
        for c in range(n):
            Ric[b, c] = sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) +
                            sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(n))
                            for a in range(n))
    return Ric.applyfunc(sp.simplify)


def sphere_metric(k, ang):
    g = sp.zeros(k, k)
    f = 1
    for i in range(k):
        g[i, i] = f
        f = f * sp.sin(ang[i]) ** 2
    return g


def warped_check(k, mut=None):
    """R_ab and R_ij of -Om^2 du dV + r^2 dw_k against the warped-product formulas. Returns the largest difference."""
    Om = sp.Function('Om')(u_, V_)
    r = sp.Function('r')(u_, V_)
    ang = sp.symbols('a1:%d' % (k + 1))
    n = 2 + k
    g = sp.zeros(n, n)
    g[0, 1] = g[1, 0] = -Om ** 2 / 2
    gs = sphere_metric(k, ang)
    for i in range(k):
        for j in range(k):
            g[2 + i, 2 + j] = r ** 2 * gs[i, j]
    Ric = ricci(g, [u_, V_] + list(ang))
    L = sp.log(Om ** 2)
    nu, lam = sp.diff(r, u_), sp.diff(r, V_)
    kk = sp.Integer(k) if mut != 'warp' else sp.Integer(k) + 1
    Ruu = -(kk / r) * (sp.diff(r, u_, 2) - sp.diff(L, u_) * nu)
    RVV = -(kk / r) * (sp.diff(r, V_, 2) - sp.diff(L, V_) * lam)
    RuV = -sp.diff(L, u_, V_) - (kk / r) * sp.diff(r, u_, V_)
    rad = (k - 1) * (1 + 4 * nu * lam / Om ** 2) + 4 * r * sp.diff(r, u_, V_) / Om ** 2
    diffs = [Ric[0, 0] - Ruu, Ric[1, 1] - RVV, Ric[0, 1] - RuV]
    for i in range(k):
        diffs.append(Ric[2 + i, 2 + i] - rad * gs[i, i])
    return diffs


def warped_check_sym(k, mut=None):
    diffs = warped_check(k, mut)
    return all(sp.simplify(d) == 0 for d in diffs)


# ------------------------------------------------------------------ B. cone functions
class Cone:
    """Base functions l(sigma), rho, G, phi of (sigma, s) and the cone functions built from them for sphere dimension k."""

    def __init__(self, k, mut=None):
        self.k = k
        self.mut = mut
        k_ = k
        self.ell = sp.Function('ell')(sig)
        self.rho = sp.Function('rho')(sig, s)
        self.G = sp.Function('G')(sig, s)
        self.phi = sp.Function('phi')(sig, s)
        ell, rho, G, phi = self.ell, self.rho, self.G, self.phi
        Dv = lambda f: sp.exp(sig) * sp.diff(f, s)
        Du = lambda f: sp.exp(sig) * (sp.diff(f, sig) - (1 - s) * sp.diff(f, s))
        r = ell * rho
        L = sp.log(4) + 2 * sp.log(ell) + 2 * sig + G
        Om2 = sp.exp(L)
        nu, lam = Du(r), Dv(r)
        self.Dv, self.Du = Dv, Du
        # field equations (k real): residual expressions, each = 0
        self.F_VV = Dv(lam) - Dv(L) * lam + sp.Rational(2) / k_ * r * Dv(phi) ** 2
        self.F_uV = Du(lam) + (k_ - 1) * Om2 / (4 * r) + (k_ - 1) * nu * lam / r
        self.F_L = Du(Dv(L)) - (k_ * (k_ - 1) * (Om2 / 4 + nu * lam) / r ** 2 - 2 * Du(phi) * Dv(phi))
        self.F_phi = Du(Dv(phi)) + sp.Rational(k_) / 2 * (nu * Dv(phi) + lam * Du(phi)) / r
        # cone functions
        a = rho / s
        W = sp.diff(G, s)
        Psi = sp.diff(phi, s)
        chat = sp.diff(a, s) / a
        c = s * chat
        chi = sp.exp(G) / a ** 2
        nut = nu / (ell * sp.exp(sig))
        beta = -nut / a
        Z = sp.exp(-sig) * Du(phi)
        mu = 1 + 4 * nu * lam / Om2
        Mh = mu / s ** 2
        self.a, self.W, self.Psi, self.chat, self.c, self.chi, self.beta, self.Z, self.Mh, self.mu = (
            a, W, Psi, chat, c, chi, beta, Z, Mh, mu)
        self.q = sp.diff(s * phi, s, 2)
        self.rules = {}

    # reduction of second derivatives modulo the field equations
    def build_rules(self):
        ell, rho, G, phi = self.ell, self.rho, self.G, self.phi
        d = sp.Derivative
        rs, rss, rsig, rsigs = d(rho, s), d(rho, s, 2), d(rho, sig), d(rho, sig, s)
        Gs, Gsigs = d(G, s), d(G, sig, s)
        ps, psigs = d(phi, s), d(phi, sig, s)
        r_ss = sp.solve(self.F_VV, rss)[0]
        r_sigs = sp.solve(self.F_uV, rsigs)[0].subs(rss, r_ss)
        G_sigs = sp.solve(self.F_L, Gsigs)[0].subs({rsigs: r_sigs, rss: r_ss})
        p_sigs = sp.solve(self.F_phi, psigs)[0].subs({rsigs: r_sigs, rss: r_ss})
        self.rules = {'rho': {(0, 2): r_ss, (1, 1): r_sigs}, 'G': {(1, 1): G_sigs}, 'phi': {(1, 1): p_sigs}}
        self.fn = {'rho': rho, 'G': G, 'phi': phi}

    def reduce(self, expr, depth=0):
        """Replace every derivative of order >= 2 in (sigma, s) by its reduction through the rules."""
        for _ in range(12):
            changed = False
            for dv in list(expr.atoms(sp.Derivative)):
                f = dv.expr
                name = {self.rho: 'rho', self.G: 'G', self.phi: 'phi'}.get(f)
                if name is None:
                    continue
                ns = sum(c for v, c in dv.variable_count if v == s)
                nsg = sum(c for v, c in dv.variable_count if v == sig)
                rules = self.rules[name]
                new = None
                if (nsg, ns) in rules:
                    new = rules[(nsg, ns)]
                elif name == 'rho' and ns >= 2:
                    new = sp.diff(rules[(0, 2)], *([s] * (ns - 2) + [sig] * nsg))
                elif nsg >= 1 and ns >= 1:
                    new = sp.diff(rules[(1, 1)], *([s] * (ns - 1) + [sig] * (nsg - 1)))
                elif name != 'rho' and nsg >= 1 and ns == 0:
                    continue
                if new is not None:
                    expr = expr.xreplace({dv: new})
                    changed = True
            if not changed:
                break
        return expr

    def jets(self, expr, rng):
        """Evaluate the reduced expression at a random jet: every remaining function and derivative gets a random value."""
        sub = {}
        atoms = sorted(expr.atoms(sp.Derivative), key=lambda x: -len(x.variable_count))
        for dv in atoms:
            sub[dv] = sp.Float(rng.uniform(-0.8, 0.8), PREC)
        e = expr.xreplace(sub)
        for f in [self.ell, self.rho, self.G, self.phi]:
            e = e.xreplace({f: sp.Float(rng.uniform(0.3, 1.2), PREC)})
        e = e.subs({sig: sp.Float(rng.uniform(-0.5, 0.5), PREC), s: sp.Float(rng.uniform(0.2, 0.9), PREC)})
        return sp.N(e, PREC)


def claims(C, mut=None, literal=False):
    """Claimed cone equations of the real-D system as residual expressions (zero modulo the field equations)."""
    k = sp.Rational(C.k) if not literal else sp.Integer(2)
    W, Psi, chat, c, chi, beta, Z, Mh, a = C.W, C.Psi, C.chat, C.c, C.chi, C.beta, C.Z, C.Mh, C.a
    k2 = k / 2
    two_k = 2 / k
    if mut == 'raych':
        two_k = sp.Integer(1)
    kbeta = k / (k - 1) if mut != 'beta' else 1
    kz = k2 if mut != 'zeq' else 1
    km = (k - 1) if mut != 'mass' else 1
    knw = k * (k - 1) if mut != 'nw' else 2
    out = {}
    out['raych'] = sp.diff(C.rho, s, 2) - W * sp.diff(C.rho, s) + two_k * Psi ** 2 * C.rho
    out['riccati'] = sp.diff(c, s) - (W * (1 + c) - two_k * s * Psi ** 2 - chat * (1 + c))
    out['beta'] = s * sp.diff(beta, s) + (k - 1) * beta + (k - 1) * kbeta * c * beta - (k - 1) * chi
    out['zeq'] = s * sp.diff(Z, s) + kz * (1 + c) * Z - kz * beta * Psi
    out['mass'] = sp.diff(s ** (k + 1) * Mh, s) - s ** k * (two_k * Psi ** 2 * beta / chi - km * c * Mh)
    # evolution of W
    Wt = sp.diff(C.G, sig, s)
    NW = -2 * Z * Psi + knw * chi * Mh
    out['nw'] = Wt - sp.diff((1 - s) * W, s) - NW
    # evolution of q: beta' and c' from the cone equations, Z' = (k/2) G/s, Psi' = (q - 2 Psi)/s
    q = C.q
    betap = (k - 1) * (chi - beta) / s - k * chat * beta if False else ((k - 1) * (chi - beta) - k * c * beta) / s
    cp = W * (1 + c) - two_k * s * Psi ** 2 - chat * (1 + c)
    Gg = beta * Psi - (1 + c) * Z
    Zp = k2 * Gg / s
    Psip = (q - 2 * Psi) / s
    c3 = 1 - k2 * (1 + c) if mut != 'nq' else 1 - (1 + c)
    Nq = k2 * (betap * Psi + beta * Psip - cp * Z) + c3 * Zp - Psip
    out['nq'] = sp.diff(q, sig) - sp.diff((1 - s) * q, s) - Nq
    return out


def scale_check(k, mut=None):
    """d ln l / d sigma = -1 + W(sigma, 0) from the first-order Taylor coefficients at the centre; returns the residual."""
    ldot, b1, W0 = sp.symbols('ldot b1 W0')
    kk = sp.Rational(k)
    a2 = W0 / 2
    chi1 = W0 - 2 * a2
    kc = kk if mut != 'scale' else 2 * kk
    b1v = sp.solve(kk * b1 + kc * a2 - (kk - 1) * chi1, b1)[0]
    a = 1 + a2 * s
    rho = s * a
    nut = ldot * rho - (1 - s) * sp.diff(rho, s)
    cond = sp.expand(nut + (1 + b1v * s) * a).coeff(s, 1)
    return sp.simplify(sp.solve(cond, ldot)[0] - (-1 + W0))


def run_cone(k, mut, rng, nrep=3, literal=False):
    C = Cone(k)
    C.build_rules()
    cl = claims(C, mut, literal)
    worst = {}
    for name, ex in cl.items():
        red = C.reduce(ex)
        vals = []
        for _ in range(nrep):
            v = C.jets(red, rng)
            vals.append(abs(float(sp.re(v))) + abs(float(sp.im(v))))
        worst[name] = max(vals)
    return worst


def hernanz_literal(rng, mut=None, nrep=3):
    """Hernanz (11)-(12) at k = 2, written as in the report: N_q and N_W with hats."""
    C = Cone(2)
    C.build_rules()
    W, Psi, chat, c, chi, beta, Z, Mh = C.W, C.Psi, C.chat, C.c, C.chi, C.beta, C.Z, C.Mh
    q = C.q
    chihat = (chi - 1) / s
    betahat = (beta - 1) / s
    betap = chihat - betahat - 2 * beta * chat
    cp = W * (1 + c) - s * Psi ** 2 - chat * (1 + c)
    Nq = betap * Psi + betahat * (q - 2 * Psi) - cp * Z - chat * (beta * Psi - (1 + c) * Z)
    NW = -2 * Z * Psi + 2 * chi * Mh
    res = {'nq': sp.diff(q, sig) - sp.diff((1 - s) * q, s) - Nq, 'nw': sp.diff(C.G, sig, s) - sp.diff((1 - s) * W, s) - NW,
           'beta_prime': sp.diff(beta, s) - betap}
    if mut == 'nq':
        res['nq'] = res['nq'] + Psi * Z
    out = {}
    for name, ex in res.items():
        red = C.reduce(ex)
        out[name] = max(abs(complex(C.jets(red, rng))) for _ in range(nrep))
    return out


def operator_table():
    rows = []
    for D in [4.0, 3.9, 3.8, 3.7, 3.6, 3.5, 3.46, 3.3, 3.1]:
        k = D - 2
        rows.append({'D': D, 'k': k, 'p_beta': k - 2, 'norm_beta_raw': 1 / (k - 1), 'p_Z': k / 2 - 1, 'norm_Z_raw': 2 / k,
                     'p_M': k, 'norm_M_raw': 1 / (k + 1), 'coef_beta_cterm': k / (k - 1),
                     'coef_Z_cterm': 1.0, 'coef_Riccati_Psi2': 2 / k, 'coef_NW': k * (k - 1), 'coef_Mass': 2 / k})
    return rows


def main(argv):
    mut = None
    csvp = None
    for x in argv[1:]:
        if x.startswith('--mutate='):
            mut = x.split('=', 1)[1]
        elif x.startswith('--csv='):
            csvp = x.split('=', 1)[1]
    rng = random.Random(1335)
    fails = []
    # A
    for k in (2, 3):
        ok = warped_check_sym(k, 'warp' if mut == 'warp' else None)
        print('A  warped-product Ricci formulas vs explicit metric, k = %d: %s' % (k, 'ok' if ok else 'MISMATCH'))
        if not ok:
            fails.append('A k=%d' % k)
    # B
    for k in (sp.Rational(2), sp.Rational(3, 2), sp.Rational(23, 20), sp.Rational(7, 5), sp.Rational(9, 5), sp.Rational(3)):
        w = run_cone(k, mut, rng)
        m = max(w.values())
        print('B  k = %-5s (D = %-5s) max residual %.2e   %s' % (k, float(k) + 2, m, ' '.join('%s %.1e' % (n, v) for n, v in w.items())))
        if m > TOL:
            fails.append('B k=%s %s' % (k, [n for n, v in w.items() if v > TOL]))
    # scale
    for k in (2, 1.5, 1.2):
        r = scale_check(k, mut)
        print('B  scale equation, k = %s: residual %s' % (k, r))
        if r != 0:
            fails.append('scale k=%s' % k)
    # C
    w = hernanz_literal(rng, mut)
    print('C  Hernanz (11)-(12) literal at k = 2: ' + ' '.join('%s %.1e' % (n, v) for n, v in w.items()))
    if max(w.values()) > TOL:
        fails.append('C %s' % [n for n, v in w.items() if v > TOL])
    # D
    rows = operator_table()
    print('D  averaging operators needed, A_p f = s^(-p-1) int_0^s t^p f, norm 1/(p+1) on A(E_eta), needs p > -1:')
    print('   %-5s %-6s %-8s %-9s %-8s %-9s %-8s %-10s' % ('D', 'k', 'p_beta', '1/(p+1)', 'p_Z', '1/(p+1)', 'p_M', 'k/(k-1)'))
    for r in rows:
        print('   %-5.2f %-6.3f %-8.3f %-9.3f %-8.3f %-9.3f %-8.3f %-10.3f' % (
            r['D'], r['k'], r['p_beta'], r['norm_beta_raw'], r['p_Z'], r['norm_Z_raw'], r['p_M'], r['coef_beta_cterm']))
    if csvp and not fails:
        with open(csvp, 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)
    if fails:
        print('FAIL: ' + '; '.join(fails))
        return 1
    print('PASS: the real-D cone equations follow from the covariant ones (k = D - 2); Hernanz (11)-(12) recovered at k = 2')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
