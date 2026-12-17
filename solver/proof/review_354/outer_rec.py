"""The outer 1/n series of the M = 1 model, a second implementation in mpmath (review of #354).

Written from the four equations in the docstring of solver/proof/b3_outer_m1.py, without its code:
    x c Delta' - c Delta = x^2 S' + i w x S - ((1-eps)/eps) c (b-1) Delta
    (1 - eps) c b S      = eps (x^2 Delta' - x c S' + i w x Delta)
    eps x c'             = (1 - eps) c (b - 1)
    eps x b'             = eps^2 b (S Sbar + Delta Dbar) - (1 - eps) b (b - 1)
with Delta = sum_{k>=0} eps^k D_k, S = sum_{k>=1} eps^k S_k, c = 1 - sum_{k>=1} eps^k G_k,
b = 1 + sum_{k>=2} eps^k B_k, D_0 = -i A x, and the gauge G_k(0) = 0 (centre) or G_k(1) = 0 (lc).

Order k >= 1, with U = c(b-1), CB = cb, Q = S Sbar + Delta Dbar (notes/P2_remaining.md 8.1):
    B_{k+1} = [bQ]_{k-1} + (1 - x d)B_k + [(b-1)^2]_k - [(b-1)^2]_{k+1}
    x G_k'  = U_k - U_{k+1}
    S_k     = x^2 D'_{k-1} + i w x D_{k-1} - x[c S']_{k-1} - sum_{i>=1} CB_i S_{k-i} + sum_{i>=0} CB_i S_{k-1-i}
    D_k     = x S_k + (x d - 1)^-1 [i w x S_k - [U Delta]_{k+1} + [U Delta]_k + sum_{i>=1} G_i (x d - 1) D_{k-i}]
Each new coefficient is built as the sum of named pieces (the names of phi_prime.py's terms), which the term audit
of review.py compares with Phi'. Polynomials in x are lists of mpmath numbers at mp.prec bits.

w is omega / omega_inf, omega_inf = 2 pi / 1.64389375, as in b3_outer_m1.py's --w.
--mutate=sign flips the sign of [U Delta]_k in the D equation (a control that must break the agreement).
"""

import mpmath as mp

# ---------------------------------------------------------------- polynomials in x (lists of coefficients)


def padd(*ps):
    n = max((len(p) for p in ps), default=0)
    out = [mp.mpc(0)] * n
    for p in ps:
        for j, c in enumerate(p):
            out[j] += c
    return out


def pscale(a, p):
    return [a * c for c in p]


def pneg(p):
    return [-c for c in p]


def pmul(p, r):
    if not p or not r:
        return []
    out = [mp.mpc(0)] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(r):
            out[i + j] += a * b
    return out


def pconj(p):
    return [mp.conj(c) for c in p]


def pxn(p, n=1):
    """x^n p."""
    return [mp.mpc(0)] * n + list(p) if p else []


def pder(p):
    return [j * p[j] for j in range(1, len(p))]


def pxd(p):
    """x d/dx p."""
    return [j * c for j, c in enumerate(p)]


def pxd_minus_1(p):
    return [(j - 1) * c for j, c in enumerate(p)]


def pinv_xd_minus_1(p):
    """(x d - 1)^-1 on polynomials with zero x^0 and x^1 coefficients."""
    for j in (0, 1):
        if j < len(p) and p[j] != 0:
            raise ArithmeticError(f"(x d - 1)^-1 applied to a polynomial with an x^{j} term")
    return [mp.mpc(0) if j < 2 else c / (j - 1) for j, c in enumerate(p)]


def pint_over_x(p):
    """int_0^x p(y)/y dy on polynomials with zero constant term."""
    if p and p[0] != 0:
        raise ArithmeticError("int p/x applied to a polynomial with a constant term")
    return [mp.mpc(0)] + [p[j] / j for j in range(1, len(p))]


def peval(p, x):
    acc = mp.mpc(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def pnorm(p, rho):
    rho = mp.mpf(rho) if not hasattr(rho, "denominator") else mp.mpf(rho.numerator) / rho.denominator
    return sum((abs(c) * rho**j for j, c in enumerate(p)), mp.mpf(0))


def conv(seqA, seqB, k, lo=0):
    """sum_{i=lo}^{k} A_i B_{k-i} for lists of polynomials (missing entries are zero)."""
    acc = []
    for i in range(lo, k + 1):
        if i < len(seqA) and 0 <= k - i < len(seqB) and seqA[i] and seqB[k - i]:
            acc = padd(acc, pmul(seqA[i], seqB[k - i]))
    return acc


# ---------------------------------------------------------------- the recursion


def run_series(K, gauge="centre", A="2.72", w=1, prec=320, mutate=""):
    """Solve orders 0..K. Returns a dict with D, S, G, B (to K+1), U (to K+1), CB, Q and pieces[row][k][name]."""
    if gauge not in ("centre", "lc"):
        raise ValueError(gauge)
    old = mp.mp.prec
    mp.mp.prec = prec
    try:
        A = mp.mpf(A)
        omega = mp.mpf(w) * 2 * mp.pi / mp.mpf("1.64389375")
        iw = mp.mpc(0, 1) * omega
        one = [mp.mpc(1)]
        D = [[mp.mpc(0), mp.mpc(0, -1) * A]]  # D_0 = 2 x F_1, F_1 = A/(2i)
        S = [[]]
        G = [[]]
        B = [[], []]  # B_0 = B_1 = 0 (b - 1 starts at eps^2)
        U = [[], []]  # U = c(b - 1)
        CB = [one]
        Q = [padd(pmul(S[0], pconj(S[0])), pmul(D[0], pconj(D[0])))]
        pieces = {r: {} for r in ("m", "s", "b", "mu", "g", "kap", "q")}
        pieces["m"][0] = {"m.D0": D[0]}
        pieces["kap"][0] = {"kap.1": one}
        pieces["q"][0] = {"q.SS": [], "q.DD": Q[0]}
        for k in range(1, K + 1):
            # B_{k+1} (b equation at order k+1)
            pb = {
                "b.Q": Q[k - 1],
                "b.BQ": conv(B, Q, k - 1, lo=1),
                "b.xB": padd(B[k], pneg(pxd(B[k]))),
                "b.BB1": pneg(conv(B, B, k + 1, lo=1)),
                "b.BB0": conv(B, B, k, lo=1),
            }
            B.append(padd(*pb.values()))
            pieces["b"][k] = pb
            # U_{k+1} = B_{k+1} - sum_{i>=1} G_i B_{k+1-i}
            pu = {"mu.B": B[k + 1], "mu.GB": pneg(conv(G, B, k + 1, lo=1))}
            U.append(padd(*pu.values()))
            pieces["mu"][k] = pu
            # G_k from x G_k' = U_k - U_{k+1}, each part with its own gauge constant
            pg = {}
            for name, f in (("g.U1", pneg(U[k + 1])), ("g.U0", U[k])):
                h = pint_over_x(f)
                if gauge == "lc":
                    h = padd(h, [-peval(h, 1)])
                pg[name] = h
            G.append(padd(*pg.values()))
            pieces["g"][k] = pg
            # CB_k = -G_k + B_k - sum G_i B_{k-i}
            pk = {"kap.G": pneg(G[k]), "kap.B": B[k], "kap.GB": pneg(conv(G, B, k, lo=1))}
            CB.append(padd(*pk.values()))
            pieces["kap"][k] = pk
            # S_k
            Sp = [pder(s) for s in S]
            # -x [c S']_{k-1} = -x S'_{k-1} + sum_{i>=1} x G_i S'_{k-1-i}
            ps = {
                "s.x2D": pxn(pder(D[k - 1]), 2),
                "s.iwxD": pscale(iw, pxn(D[k - 1])),
                "s.xS": pneg(pxn(Sp[k - 1])),
                "s.xGS": pxn(conv(G, Sp, k - 1, lo=1)),
                "s.CB1": pneg(conv(CB, S, k, lo=1)),
                "s.CB0": conv(CB, S, k - 1),
            }
            S.append(padd(*ps.values()))
            pieces["s"][k] = ps
            # D_k
            UD1 = conv(U, D, k + 1, lo=2)
            UD0 = conv(U, D, k, lo=2)
            GD = conv(G, [pxd_minus_1(d) for d in D], k, lo=1)
            sgn = -1 if mutate == "sign" else 1
            pm = {
                "m.xS": pxn(S[k]),
                "m.iwxS": pinv_xd_minus_1(pscale(iw, pxn(S[k]))),
                "m.UD1": pneg(pinv_xd_minus_1(UD1)) if UD1 else [],
                "m.UD0": pscale(sgn, pinv_xd_minus_1(UD0)) if UD0 else [],
                "m.GD": pinv_xd_minus_1(GD) if GD else [],
            }
            D.append(padd(*pm.values()))
            pieces["m"][k] = pm
            # Q_k
            pq = {
                "q.SS": conv(S, [pconj(s) for s in S], k),
                "q.DD": conv(D, [pconj(d) for d in D], k),
            }
            Q.append(padd(*pq.values()))
            pieces["q"][k] = pq
        return {
            "K": K, "gauge": gauge, "A": A, "omega": omega, "prec": prec, "mutate": mutate,
            "D": D, "S": S, "G": G, "B": B, "U": U, "CB": CB, "Q": Q, "pieces": pieces,
        }
    finally:
        mp.mp.prec = old


def structure_check(r):
    """Parity and degree of the computed series: D odd of degree 2k+1, S, G, B even. Returns the worst violation."""
    worst = mp.mpf(0)
    for name, seq, par, deg in (
        ("D", r["D"], 1, lambda k: 2 * k + 1),
        ("S", r["S"], 0, lambda k: 2 * k),
        ("G", r["G"], 0, lambda k: 2 * k),
        ("B", r["B"], 0, lambda k: 2 * k - 2),
    ):
        for k, p in enumerate(seq):
            scale = max([abs(c) for c in p] + [mp.mpf(0)])
            if scale == 0:
                continue
            for j, c in enumerate(p):
                if j % 2 != par or j > deg(k):
                    worst = max(worst, abs(c) / scale)
    return worst


if __name__ == "__main__":
    import sys

    K = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    r = run_series(K, gauge=sys.argv[2] if len(sys.argv) > 2 else "centre")
    for k in range(1, K + 1):
        print(k, mp.nstr(pnorm(r["D"][k], 0.75), 12), mp.nstr(pnorm(r["S"][k], 0.75), 12))
