"""Majorants, Lipschitz matrix, forcing and the contraction check of the M = 3 lemma S review (#354).

Norms (proof/A_certify.md 4.4): ||p_mu|| = sup r^-k |p_mu|, ||v_mu|| = sup r^-k |v_mu|, ||c_nu|| = sup r^-(k+1) |c_nu|
over the domain (D of lemma S, or the sector of rays), r = |z| <= R; the space norm max_i w_i ||eta_i||.

Every function is bounded on the domain by a polynomial in r with nonnegative coefficients (a majorant): the series
part sum_j |X_j| r^j (C1 = C - 1 without its order-0 term) plus the ball part (rho / w_i) r^{k_i}. Sums, products and
the projected convolutions of majorants are majorants (triangle inequality); a scalar enters by its modulus.

The Lipschitz entry L_ij bounds the norm of d(T eta)_i / d eta_j over the ball (mean value inequality on the convex
ball). For d eta_j with ||d eta_j|| = 1, |d eta_j(t)| <= r^{k_j}; each group of common.GROUPS then gives an integrand
majorant sum_m c_m r^m (its numerator over 2 t^a), and the inverse operator is bounded monomial by monomial:

    slow rows (p: k_i = k, c: k_i = k + 1), along [0, z]:  int_0^r q^m dq = r^{m+1} / (m + 1)  ->  R^{m+1-k_i} / (m+1),
        m >= k_i - 1, so that the weighted bound is nondecreasing in r and its sup is at r = R;
    fast rows of lemma S (v), along 1/t = 1/z + s e^{-3 i pi / 4}:
        int |e^{1/(2t) - 1/(2z)}| |t|^m |dt| <= |z|^{m+2} / (a - (m + 2) R/2), a = sqrt2/4, m >= -2,
        and with |t|^m <= R^{m-k+2} |t|^{k-2} (m >= k - 2, |t| <= R on D): R^{m+2-k} / a_eff, a_eff = sqrt2/4 - kR/2;
        no slow-type alternative (the path leaves the disc |t| <= |z|);
    fast rows on rays (old sector lemma, diag), kernel |e^{1/(2t) - 1/(2z)} (t/z)^{(3+2s)/2}| <= e^{-a (1/q - 1/r)}
        with a = -cos(arg z) / 2 >= a_min over the sector and real omega:
        int_0^r e^{-a(1/q - 1/r)} q^m dq <= min(r^{m+2} / a, r^{m+1} / (m + 1)), so
        R^{m+2-k} / a and R^{m+1-k} / (m + 1), the smaller, for m >= k - 1, and 1 / a for m = k - 2.

The forcing F_i bounds the norm of T(0)_i, the inverse operator applied to the residual rho_N (series.residual), whose
numerators vanish below their structural orders (dropped here; series.identity_check guards them).
"""

import numpy as np
from mpmath import iv

import common as cm

KB = {"p": 0, "v": 0, "c": 1}          # k_i = k + KB[kind]


def maj_state(P, V, C, N, k, e, w):
    """majorants of P, V, C, C1 over the parameter set and the ball e (list of 13 iv.mpf, or None), and derived"""
    alg = cm.Maj(w)

    def vec(L, space, kind, drop_one=False):
        out = {}
        for h in space:
            cs = [abs(L[j][h]) if h in L[j] else None for j in range(N)]
            if drop_one and h == 0:
                cs[0] = None
            poly = (0, cs) if any(c is not None for c in cs) else None
            if e is not None:
                poly = alg.add(poly, (k + KB[kind], [e[cm.IDX[(kind, h)]]]))
            if poly is not None:
                out[h] = poly
        return out
    st = {"P": vec(P, cm.ODD, "p"), "V": vec(V, cm.ODD, "v"), "C": vec(C, cm.EVEN, "c"),
          "C1": vec(C, cm.EVEN, "c", True)}
    cm.derived(alg, st)
    return alg, st


def inv_bound(poly, row, k, R, kern):
    """the weighted bound of the inverse operator of row 'p', 'v' or 'c' applied to the integrand majorant poly"""
    if poly is None:
        return iv.mpf(0)
    lo_, cs = poly
    tot = iv.mpf(0)
    for i, c in enumerate(cs):
        if c is None:
            continue
        m = lo_ + i
        if row in ("p", "c"):
            ki = k + KB[row]
            if m < ki - 1:
                raise ValueError(f"slow row {row}: exponent {m} < k_i - 1 = {ki - 1}")
            tot += c * R ** (m + 1 - ki) / (m + 1)
        else:
            if m < k - 2:
                raise ValueError(f"fast row: exponent {m} < k - 2 = {k - 2}")
            if kern["type"] == "S":
                tot += c * R ** (m + 2 - k) / kern["a"]
            else:
                a = kern["a"]
                if m == k - 2:
                    b = 1 / a
                else:
                    b1, b2 = R ** (m + 2 - k) / a, R ** (m + 1 - k) / iv.mpf(m + 1)
                    b = iv.mpf(min(cm.hi(b1), cm.hi(b2)))
                tot += c * b
    return tot


def lipschitz(alg, st, k, R, kern, splitting):
    """L (13 x 13 iv.mpf) and its parts per group"""
    groups = cm.groups_for(splitting)
    L = [[iv.mpf(0)] * cm.NC for _ in range(cm.NC)]
    Lg = {g[0]: [[iv.mpf(0)] * cm.NC for _ in range(cm.NC)] for g in groups}
    half = iv.mpf("0.5")
    for j, comp in enumerate(cm.COMPS):
        d = cm.unit_d(alg, comp, (k + KB[comp[0]], [iv.mpf(1)]))
        for name, row, a, fn in groups:
            if "drop" in cm.MUT and name == "v_cep":
                continue
            out = fn(alg, st, d)
            for h, poly in out.items():
                if poly is None:
                    continue
                i = cm.IDX[(row, h)]
                val = inv_bound(alg.shift(alg.scal(half, poly), -a), row, k, R, kern)
                Lg[name][i][j] = Lg[name][i][j] + val
                L[i][j] = L[i][j] + val
    return L, Lg


def forcing(num, N, k, R, kern):
    """F_i >= ||T(0)_i||: rho_p = num_p / (2z), rho_v = num_v / (2z^2), rho_c = num_c / 2"""
    order = {"p": N, "v": N, "c": N - 1}
    shift = {"p": -1, "v": -2, "c": 0}
    F = [iv.mpf(0)] * cm.NC
    for kind in ("p", "v", "c"):
        for h, cs in num[kind].items():
            co = [None] * len(cs)
            for n in range(order[kind], len(cs)):
                co[n] = abs(cs[n]) / 2
            poly = (shift[kind], co)
            F[cm.IDX[(kind, h)]] = inv_bound(poly, kind, k, R, kern)
    return F


def perron_weights(L):
    """w = 1 / x, x the Perron vector of L (upper ends), symmetrized: w_i = min(w_i, w_sigma(i))"""
    A = np.array([[float(cm.hi(x)) for x in row] for row in L])
    vals, vecs = np.linalg.eig(A)
    i = int(np.argmax(vals.real))
    x = np.abs(vecs[:, i].real)
    x = np.maximum(x, 1e-12 * x.max())
    w = 1 / x
    w = np.array([min(w[i], w[cm.SIGMA[i]]) for i in range(cm.NC)])
    return w / w.min()


def contraction_constant(L, w):
    wi = [iv.mpf(float(x)) for x in w]
    best = iv.mpf(0)
    rows = []
    for i in range(cm.NC):
        s = iv.mpf(0)
        for j in range(cm.NC):
            s += wi[i] * L[i][j] / wi[j]
        rows.append(s)
        best = iv.mpf(max(cm.hi(best), cm.hi(s)))
    return best, rows


def prove(P, V, C, num, N, k, R, kern, splitting, w_par, weights=None, rho_factor=2):
    """the contraction check: Lambda < 1 and F + Lambda rho < rho, with rho = rho_factor F / (1 - Lambda_0)"""
    alg, st0 = maj_state(P, V, C, N, k, None, w_par)
    L0, _ = lipschitz(alg, st0, k, R, kern, splitting)
    w = perron_weights(L0) if weights is None else np.array(weights)
    lam0, _ = contraction_constant(L0, w)
    Fi = forcing(num, N, k, R, kern)
    wi = [iv.mpf(float(x)) for x in w]
    F = iv.mpf(0)
    for i in range(cm.NC):
        F = iv.mpf(max(cm.hi(F), cm.hi(wi[i] * Fi[i])))
    if cm.hi(lam0) >= 1:
        return dict(ok=False, lam0=lam0, lam=lam0, F=F, rho=None, w=w, L=L0, Lg=None, Fi=Fi, why="Lambda_0 >= 1")
    rho = iv.mpf(cm.hi(rho_factor * F / (1 - lam0)))
    e = [rho / wi[j] for j in range(cm.NC)]
    alg, st = maj_state(P, V, C, N, k, e, w_par)
    L, Lg = lipschitz(alg, st, k, R, kern, splitting)
    lam, rows = contraction_constant(L, w)
    lhs = F + lam * rho
    ok = bool(cm.hi(lam) < 1 and cm.hi(lhs) < cm.lo(rho))
    eta = max(cm.hi(e[j] * R ** (k + KB[cm.COMPS[j][0]])) for j in range(cm.NC))
    return dict(ok=ok, lam0=lam0, lam=lam, F=F, rho=rho, lhs=lhs, w=w, L=L, Lg=Lg, Fi=Fi, rows=rows, eta=eta,
                why="" if ok else "no contraction or F + Lambda rho >= rho")


def kern_S(k, R):
    a = iv.sqrt(2) / 4 - k * R / 2
    if cm.lo(a) <= 0:
        raise ValueError("a_eff <= 0")
    return {"type": "S", "a": a}


def kern_ray(half_angle):
    """rays |arg xi - 3 pi / 8| <= half_angle: arg z in [3pi/4 - 2 d, 3pi/4 + 2 d], a = min of -cos(arg z) / 2"""
    d = iv.mpf(half_angle)
    th = iv.mpf([cm.lo(3 * iv.pi / 4 - 2 * d), cm.hi(3 * iv.pi / 4 + 2 * d)])
    a_int = -iv.cos(th) / 2
    a = iv.mpf(cm.lo(a_int))
    if a.a <= 0:
        raise ValueError(f"kernel rate a = {a} <= 0 on the sector: no bound")
    return {"type": "ray", "a": a, "a_int": a_int}


def largest_entries(L, n=6):
    out = []
    for i in range(cm.NC):
        for j in range(cm.NC):
            out.append((float(cm.hi(L[i][j])), i, j))
    out.sort(reverse=True)
    name = lambda i: f"{cm.COMPS[i][0]}{cm.COMPS[i][1]:+d}"     # noqa: E731
    return [(f"{name(i)}<-{name(j)}", v) for v, i, j in out[:n]]
