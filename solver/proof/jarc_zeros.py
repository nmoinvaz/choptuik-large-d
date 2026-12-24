#!/usr/bin/env python3
"""Lemma F's structural zeros, enclosed by exact arithmetic (proof/J_arc_review.md 2; #364).

b8_gain.atoms_M (and b8m_atoms.atoms) drop from the series and from the residuals every coefficient that Lemma F says is exactly
zero: parity in x, the vanishing order at x = 0 and in eps (S, beta = O(x^2), the residuals' low orders in eps, ...). Over a parameter
box ball arithmetic cannot show them zero (dependency), so jarc_cert.py only tests them at 5 points. This script runs the recursion
of b8m_formal.py (proof/B8_constants.md 2) in exact polynomial arithmetic over Q with the parameters as symbols, forms the same
quantities as atoms_M, and lists every dropped (quantity, eps-order, x-power) with its exact coefficient. A coefficient that is
the zero polynomial in the parameters is zero for every complex p, which is what Lemma F states (an identity in the parameters).

Symbols: eps (e), x, the profile coefficients F_mu (mu odd, |mu| <= M) and w = i*omega (so Omega_mu = mu*w and every number is
rational). They are independent, which is more general than the box (F_{-mu} is tied to F_mu there). --sym=N or --symset=NAMES makes only N of the
parameters symbols and gives the others random rational values (a Schwartz-Zippel test, not an identity in those parameters);
the default makes all of them symbols.

    python3 jarc_zeros.py --M=1 [--K=4] [--sym=N or --symset=NAMES] [--seed=1] [--mutate=NAME] [--json=out.json]
        --crosscheck    also compare every coefficient of the exact series with b8m_formal.formal (balls, 256 bits) at that rational point
    mutations (each must exit 1):  Omega_sign (the Omega Delta term of S_k with the other sign), gauge (c_k(1) = 0 replaced by c_k(0) = 0);
        a dropped coefficient put back as a number is jarc_zeros_inject.py's control
Exit 0 only if every dropped coefficient is the zero polynomial. Needs python-flint 0.9.0; no 80-bit longdouble.
"""
import json
import random
import sys
import time
from fractions import Fraction

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")


def make_ring(M, nsym):
    O = [m for m in range(-M, M + 1) if m % 2]
    E = [k for k in range(-(M + 1), M + 2) if k % 2 == 0]
    names = ["x", "e"] + [f"F{m}".replace("-", "m") for m in O] + ["w"]
    ctx = fmpq_mpoly_ctx.get(tuple(names), "lex")
    return ctx, names, O, E


class Ring:
    def __init__(self, M, K, nsym, seed):
        self.M, self.K = M, K
        self.ctx, self.names, self.O, self.E = make_ring(M, nsym)
        g = dict(zip(self.names, self.ctx.gens()))
        self.x, self.e = g["x"], g["e"]
        self.one = self.ctx.from_dict({tuple([0] * len(self.names)): 1})
        self.zero = self.ctx.from_dict({})
        par = self.names[2:]
        rnd = random.Random(seed)
        self.val = {}                                   # parameter -> rational value (when it is not a symbol)
        sym = set(OPTS['symset'].split(',')) if 'symset' in OPTS else (set(par[:nsym]) if nsym < len(par) else set(par))
        self.par = {}
        for nm in par:
            if nm in sym:
                self.par[nm] = g[nm]
            else:
                v = (fmpq(rnd.randint(-30, 30), rnd.randint(1, 30)) if OPTS.get('small') else fmpq(rnd.randint(-10 ** 6, 10 ** 6), rnd.randint(1, 10 ** 3)))
                self.par[nm] = self.one * v
                self.val[nm] = v
        self.F = {m: self.par[f"F{m}".replace("-", "m")] for m in self.O}
        self.w = self.par["w"]
        self.xi = self.names.index("x")
        self.eidx = self.names.index("e")

    # polynomial helpers --------------------------------------------------------------------------
    def dx(self, p):
        return p.derivative(self.xi)

    def at_x(self, p, v):
        """p(x = v) for v = 0 or 1, as a polynomial of the same ring"""
        out = self.zero
        for exp, c in p.to_dict().items():
            if v == 0 and exp[self.xi] != 0:
                continue
            ex = list(exp)
            ex[self.xi] = 0
            out = out + self.ctx.from_dict({tuple(ex): c})
        return out

    def int_over_x(self, p):
        """sum_m p_m x^m / m, p_0 must be the zero polynomial (checked)"""
        out = {}
        for exp, c in p.to_dict().items():
            m = exp[self.xi]
            if m == 0:
                raise ValueError("int_over_x: constant term is not the zero polynomial")
            out[exp] = c / m
        return self.ctx.from_dict(out)


def hmul(R, A, B, keep):
    out = {k: R.zero for k in keep}
    for i, a in A.items():
        for j, b in B.items():
            if i + j in out:
                out[i + j] = out[i + j] + a * b
    return out


def hadd(R, *ds):
    out = {}
    for d in ds:
        for k, v in d.items():
            out[k] = out[k] + v if k in out else v
    return out


def hscale(d, s):
    return {k: v * s for k, v in d.items()}


def hser(R, a, k, keep, b):
    acc = {kk: R.zero for kk in keep}
    for i in range(k + 1):
        if i < len(a) and k - i < len(b):
            acc = hadd(R, acc, hmul(R, a[i], b[k - i], keep))
    return acc


def formal_exact(R, K):
    """b8m_formal.formal in exact arithmetic: lists per order of harmonic dicts of polynomials in (x, params)"""
    O, E, x = R.O, R.E, R.x
    Om = {m: R.w * m for m in O}
    omfac = -1 if MUT == "Omega_sign" else 1
    V = [{m: R.F[m] * 2 for m in O}]
    S = [{m: R.zero for m in O}]
    Dl = [{m: x * R.F[m] * 2 for m in O}]
    be = [{k: R.zero for k in E}]
    c = [{k: (R.one if k == 0 else R.zero) for k in E}]
    H = []
    for k in range(1, K + 1):
        t = {m: R.zero for m in O}
        for i in range(1, k + 1):
            if i < len(c) and k - i < len(S):
                t = hadd(R, t, hscale(hmul(R, c[i], S[k - i], O), -1))
        cS = hser(R, c, k - 1, O, S)
        cb = [hser(R, c, j, E, be) for j in range(k)]
        cbS = hser(R, cb, k - 1, O, S)
        Sx = [{m: R.dx(p) for m, p in s.items()} for s in S]
        cSx = hser(R, c, k - 1, O, Sx)
        Dlx = {m: R.dx(p) for m, p in Dl[k - 1].items()}
        Sk = hadd(R, t, cS, {m: x * x * Dlx[m] for m in O}, {m: x * Dl[k - 1][m] * Om[m] * omfac for m in O},
                  hscale(cbS, -1), {m: -(x * cSx[m]) for m in O})
        S.append(Sk)
        H.append({kk: (hser(R, S, k - 1, E, S)[kk] + hser(R, Dl, k - 1, E, Dl)[kk]) * fmpq(1, 2) for kk in E})
        bk = hadd(R, be[k - 1], {kk: -(x * R.dx(be[k - 1][kk])) for kk in E}, hscale(hser(R, be, k - 1, E, be), -1), H[k - 1])
        if k >= 2:
            bk = hadd(R, bk, hscale(H[k - 2], -1), hser(R, be, k - 2, E, H))
        be.append(bk)
        cbk = hser(R, c, k, E, be)
        ck = {}
        for kk in E:
            p = R.int_over_x(cbk[kk])
            ck[kk] = p - R.at_x(p, 0 if MUT == "gauge" else 1)
        c.append(ck)
        Vk = hadd(R, {m: R.int_over_x(Sk[m]) * Om[m] for m in O},
                  hmul(R, {kk: R.at_x(ck[kk], 0) for kk in E}, {m: R.F[m] * 2 for m in O}, O))
        V.append(Vk)
        Dk = {m: x * (Vk[m] + Sk[m]) for m in O}
        for i in range(1, k + 1):
            Dk = hadd(R, Dk, hscale(hmul(R, c[i], Dl[k - i], O), -1))
        Dl.append(Dk)
    return dict(V=V, S=S, Dl=Dl, be=be, c=c, O=O, E=E, Om=Om)


def total(R, series, comp, K):
    """sum_{k <= K} e^k Z_k[comp]"""
    out = R.zero
    for k in range(min(K + 1, len(series))):
        if comp in series[k]:
            out = out + series[k][comp] * R.e ** k
    return out


def tvec(R, series, comps, K):
    return {m: total(R, series, m, K) for m in comps}


def vmul(R, A, B, keep):
    out = {k: R.zero for k in keep}
    for i, a in A.items():
        for j, b in B.items():
            if i + j in out:
                out[i + j] = out[i + j] + a * b
    return out


def vadd(*vs):
    out = {}
    for v in vs:
        for k, p in v.items():
            out[k] = out[k] + p if k in out else p
    return out


def vsc(v, s):
    return {k: p * s for k, p in v.items()}


def vxd(R, v):
    return {k: R.x * R.dx(p) for k, p in v.items()}


def vdivx2(R, v):
    out = {}
    for k, p in v.items():
        d = {}
        for exp, c in p.to_dict().items():
            if exp[R.xi] < 2:
                raise ValueError("divide by x^2: not divisible (a coefficient below x^2 is not the zero polynomial)")
            ex = list(exp)
            ex[R.xi] -= 2
            d[tuple(ex)] = c
        out[k] = R.ctx.from_dict(d)
    return out


def bad_terms(R, p, jmin, m0, parity):
    """the exact nonzero terms of p that atoms' struct_vec would drop: eps-order < jmin, x-power < m0, or x-parity != parity"""
    bad = []
    for exp, c in p.to_dict().items():
        m, j = exp[R.xi], exp[R.eidx]
        drop = (jmin is not None and j < jmin) or m < m0 or (parity is not None and m % 2 != parity)
        if drop:
            bad.append((j, m, exp, c))
    return bad


def quantities(R, fs, K):
    """every quantity of b8_gain.atoms_M that goes through struct_vec, as (name, polynomial, jmin, m0, parity), built here from the
    exact series with the same formulas (b8m_atoms.atoms and b8_gain.atoms_M)"""
    O, E, x, e = R.O, R.E, R.x, R.e
    one = R.one
    V, S = tvec(R, fs["V"], O, K), tvec(R, fs["S"], O, K)
    Dl, be, c = tvec(R, fs["Dl"], O, K), tvec(R, fs["be"], E, K), tvec(R, fs["c"], E, K)
    Om = {m: R.w * m for m in O}
    out = []

    def put(name, vec, jmin, m0, par):
        for k, p in vec.items():
            out.append((f"{name}[{k}]", p, jmin, m0, par))
        for k, p in vxd(R, vec).items():
            out.append((f"x{name}'[{k}]", p, jmin, max(m0, 1) if m0 > 0 else 0, par))

    put("V", V, None, 0, 0)
    put("S", S, 1, 2, 0)
    put("S/x2", vdivx2(R, S), 1, 0, 0)
    put("beta", be, 1, 2, 0)
    put("beta/x2", vdivx2(R, be), 1, 0, 0)
    cm1 = dict(c)
    cm1[0] = c[0] - one
    put("c-1", cm1, 1, 0, 0)
    cb = vmul(R, c, be, E)
    put("cb", cb, 1, 2, 0)
    put("cb/x2", vdivx2(R, cb), 1, 0, 0)
    Y = vadd(V, S)
    put("Y", Y, None, 0, 0)
    put("Dl", Dl, None, 1, 1)
    # C, Gamma = (C^2 - I)/(x^2 - 1) (exact division), det C
    C = {(mu, nu): c[mu - nu] if (mu - nu) in c else R.zero for mu in O for nu in O}
    n_ = len(O)
    C2 = {(mu, nu): sum((C[(mu, k)] * C[(k, nu)] for k in O), R.zero) for mu in O for nu in O}
    q = x * x - one
    for (mu, nu), p in C2.items():
        pm = p - (one if mu == nu else R.zero)
        qq, r = divmod(pm, q)
        if not r.is_zero():
            out.append((f"Gamma[{mu},{nu}] remainder of the division by x^2-1", r, 10 ** 9, 0, None))
        out.append((f"Gamma[{mu},{nu}]", qq, 1, 0, 0))
    # det C by Laplace along the first row
    def det(rows, cols):
        if len(rows) == 1:
            return C[(rows[0], cols[0])]
        tot = R.zero
        for pos, cc in enumerate(cols):
            sub = det(rows[1:], cols[:pos] + cols[pos + 1:])
            tot = tot + C[(rows[0], cc)] * sub * (-1 if pos % 2 else 1)
        return tot
    dt = det(O, O)
    out.append(("det-1", dt - one, 1, 0, 0))
    # e * Neta = e*det*(n-1)*Gamma + e*det*C M_{cb/x^2} - e*det*(2 Om + I) - e*([C, Om] - M_cb) adj: parity only
    Gm = {(mu, nu): [p for (nm, p, *_r) in out if nm == f"Gamma[{mu},{nu}]"][0] for mu in O for nu in O}
    adj = {}
    for i, r_ in enumerate(O):
        for j2, c_ in enumerate(O):
            rows = [O[k] for k in range(n_) if k != j2]
            cols = [O[k] for k in range(n_) if k != i]
            adj[(r_, c_)] = (det(rows, cols) if n_ > 1 else one) * (-1 if (i + j2) % 2 else 1)
    cbx2 = vdivx2(R, vmul(R, c, be, E))
    cbv = vmul(R, c, be, E)
    Mcb = {(mu, nu): cbv[mu - nu] if (mu - nu) in cbv else R.zero for mu in O for nu in O}
    Mcbx2 = {(mu, nu): cbx2[mu - nu] if (mu - nu) in cbx2 else R.zero for mu in O for nu in O}
    def mm(A, B):
        return {(r_, c_): sum((A[(r_, k)] * B[(k, c_)] for k in O), R.zero) for r_ in O for c_ in O}
    comm = {(mu, nu): C[(mu, nu)] * Om[nu] - Om[mu] * C[(mu, nu)] for mu in O for nu in O}
    CM = mm(C, Mcbx2)
    t4 = mm({k: comm[k] - Mcb[k] for k in comm}, adj)
    for (mu, nu) in C:
        d_ = one if mu == nu else R.zero
        eN = (dt * (one - e) * Gm[(mu, nu)] + e * dt * CM[(mu, nu)] - e * dt * (Om[mu] * 2 * d_ + d_) - e * t4[(mu, nu)])
        out.append((f"Neta[{mu},{nu}] (times e)", eN, None, 0, 0))
    # residuals (as in atoms: tau_D, tau_v, tau_b, rho_4); (n - 1) = e^-1 - 1, so the e-multiplied residual is formed and the
    # eps-order read as order - 1
    Sx = {m: R.dx(S[m]) for m in O}
    cSx, cbS, cS = vmul(R, c, Sx, O), vmul(R, cb, S, O), vmul(R, c, S, O)
    Dlx = {m: R.dx(Dl[m]) for m in O}
    # e*tau_D = e*(x cS' - x^2 Dl' - x Om Dl + cbS) + (1 - e) cS
    etauD = vadd(vsc({m: x * cSx[m] - x * x * Dlx[m] - x * Om[m] * Dl[m] + cbS[m] for m in O}, e),
                 vsc(cS, one - e))
    for m, p in etauD.items():
        out.append((f"tauD[{m}] (times e)", p, K + 1, 2, 0))
    tauv = vadd(vmul(R, c, Dl, O), vsc(vsc(Y, x), -1))
    for m, p in tauv.items():
        out.append((f"tauv[{m}]", p, K + 1, 3, 1))
    H = vsc(vadd(vmul(R, S, S, E), vmul(R, Dl, Dl, E)), fmpq(1, 2))
    bH = vmul(R, be, H, E)
    betab = vmul(R, be, be, E)
    etaub = {k: e * (x * R.dx(be[k])) + (one - e) * be[k] + e * betab[k] - e * H[k] + e * e * H[k] - e * e * bH[k] for k in E}
    for k, p in etaub.items():
        out.append((f"taub[{k}] (times e)", p, K + 1, 2, 0))
    rho4 = vadd({k: x * R.dx(c[k]) for k in E}, vsc(cb, -1))
    for k, p in rho4.items():
        out.append((f"rho4[{k}]", p, K + 1, 2, 0))
    return out


def crosscheck(R, fs, K, M):
    """every coefficient of the exact series equals b8m_formal.formal's ball (256 bits) at the rational parameter point"""
    import flint
    from flint import acb, arb
    sys.path.insert(0, ".")
    import b8m_formal as MF
    flint.ctx.prec = 256
    if len(R.val) != len(R.par):
        raise ValueError("--crosscheck needs --sym=0 (all parameters numbers)")
    def q2a(q):
        return arb(int(q.p)) / arb(int(q.q))
    F = {m: acb(q2a(R.val[f"F{m}".replace("-", "m")])) for m in R.O}
    w = R.val["w"]
    om = acb(0, -q2a(w))                               # Omega_mu = i mu omega = mu w
    ref = MF.formal(K + 1, F, om, M)
    worst = arb(0)
    for name in ("V", "S", "Dl", "be", "c"):
        for k in range(K + 1):
            for comp, p in fs[name][k].items():
                rp = ref[name][k][comp]
                cs = rp.coeffs()
                ex = {}
                for exp, c in p.to_dict().items():
                    ex[exp[R.xi]] = ex.get(exp[R.xi], 0) + c
                for m in range(max(len(cs), (max(ex) + 1) if ex else 0)):
                    a = arb(int(ex[m].p)) / arb(int(ex[m].q)) if m in ex else arb(0)
                    b = cs[m] if m < len(cs) else acb(0)
                    d = abs(acb(a) - b)
                    scale = max(abs(a), arb(1))
                    worst = max(worst, arb((d / scale).upper()))
    return float(worst)


def main():
    t0 = time.time()
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    nsym = int(OPTS.get("sym", "99"))
    R = Ring(M, K, nsym, int(OPTS.get("seed", "1")))
    fs = formal_exact(R, K + 1)
    t1 = time.time()
    qs = quantities(R, fs, K)
    nterms = 0
    bad_all = []
    for name, p, jmin, m0, par in qs:
        nterms += len(p.to_dict())
        for j, m, exp, c in bad_terms(R, p, jmin, m0, par):
            bad_all.append((name, j, m, exp, str(c)))
    print(f"M = {M}, K = {K}: symbols {sum(1 for nm in R.par if nm not in R.val)} of {len(R.par)} parameters, "
          f"{len(qs)} quantities, {nterms} terms; formal {t1 - t0:.1f} s, atoms {time.time() - t1:.1f} s")
    kept = sum(1 for q in qs)
    print(f"dropped coefficients that are not the zero polynomial: {len(bad_all)}")
    for b in bad_all[:12]:
        print("   ", b[0], "eps^%d x^%d" % (b[1], b[2]), "coefficient", b[4][:60])
    cc = None
    if "crosscheck" in OPTS:
        cc = crosscheck(R, fs, K, M)
        print(f"exact series against b8m_formal.formal (balls, 256 bits) at the same rational point: worst relative difference {cc:.2e}")
    if "json" in OPTS:
        json.dump(dict(M=M, K=K, symbols=sum(1 for nm in R.par if nm not in R.val), quantities=len(qs), terms=nterms,
                       nonzero_dropped=len(bad_all), crosscheck=cc, mutate=MUT or None, seconds=round(time.time() - t0, 1)),
                  open(OPTS["json"], "w"), indent=1)
    ok = not bad_all and (cc is None or cc < 1e-60)
    print("ALL DROPPED COEFFICIENTS ARE EXACTLY ZERO" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
