"""#1129: band 1 of the factored horizon element, E_N A_1, from hp's Moebius horizon equations (form_s.rs horizon_mob),
checked with sympy. The split (notes/FACTORED_FORM_S.md 2): with E_N = ((1 + a) t/(1 - t))^N, N = n/2, a series Y in
t is Y = sum_j E_N^j A_j with deg A_j < N, one way only; A_0 is Y's truncation below order N.

hp's horizon system in t = (1 - z)/(1 + a z), z = x^2, h = (1 - t)(1 + a t)/(1 + a), e = (1 - t)^2/(1 + a), fields
U = p + m, V = (p - m)/x, X = B - 1, G = 2 z c_z (form_s.rs line 606):

  AB = 2h (c - 1) U_t + 2 (h c - e) V_t + omega (U + z V)_th - G (U + V) + z V - (n - 1) c U
  A  = -2h (U_t - c V_t) + omega U_th - G V
  C  = 2h c_t + G
  GX = G (1 + X) + (n - 1) c X
  XX = (omega d_th - (n - 1) - q) X - q,      q = (U^2 + z V^2)/2 - c U V

Checks, each printed with PASS/FAIL (exit status 1 on any FAIL):
  1. hp's system is form S's (derive_s.py's E1, E3, E4, E5 with p = (U + x V)/2, m = (U - x V)/2, B = 1 + X,
     x d/dx = -2h d/dt): A = (E3 + E4)/x, AB = A + E3 - E4, C = -E1, XX = E5, and
     GX = G B - (n - 1) c (1 - B), zero exactly when G = (n - 1) c (1/B - 1)
  2. d ln E_N/dt = N/(t (1 - t)) for every a
  3. the band-1 operator: at Y_0 + eps E Y_1 with E' = (N/(t (1 - t))) E (check 2), the eps^1 part of each equation is
     E times the linearization at Y_0 with d_t -> d_t + N/(t (1 - t)) on Y_1 (L_E), and the eps^k part is E^k times an
     E-free expression (k = 2..4)
  4. the split's map: the coefficients of E_N A_1 at orders N..2N - 1 are (1 + a)^N sum_i b_i C(N + j - i - 1, j - i),
     and b_j = (1 + a)^-N sum_(l <= j) (-1)^l C(N, l) y_(N + j - l) inverts it (N = 2..7)
  5. the band-1 equation, exact: theta-free (omega terms dropped), n = 12 (N = 6), a = 1, m_h = 1/3, rationals. The
     series to order 2N by hp's order-by-order solve (order k of AB, A, C, GX, XX fixes P_k, Q_(k+1), c_(k+1), G_k,
     X_k, each uniquely); the split's b_j of every field (check 4's inverse); R_0 = E(A_0) with A_0 every field below
     order N. Then L_E[A_1] = -R_0/E_N, which holds exactly where the E_N^2 terms do not reach (orders -1..N - 2 of
     AB, A, C and 0..N - 1 of GX, XX; AB, GX and XX have no order -1), is solved for A_1's 5N coefficients: PASS when
     R_0 has no order below N - 1, the solution leaves only b^P_(N-1) free (AB's order N - 1 meets E_N^2 c_1 U_1), and
     every other coefficient equals the split's.
     Corollaries, not separate checks: E_N L_E[f] = L[E_N f] and E_N = (1 + a)^N t^N (1 + O(t)), so L_E's diagonal at
     order i is the series' at order N + i (hp's per-order solves at k = N + i serve A_1); and A's order -1 reads
     b^Q_0 = Q_N/(1 + a)^N, so A_1's first coefficient is the series' order N, which needs every order below it.

Controls: --mutate=N breaks check N on purpose (that check must FAIL): 1 flips E4's (n/2) sign, 2 uses N/t for the
log-derivative (the Moebius factor 1/(1 - t) dropped), 3 conjugates with N/t while E' keeps N/(t (1 - t)), 4 uses
(1 + a)^(N - 1), 5 drops the conjugation term (lam = 0), 6 drops A_0's top order N - 1 from R_0.

Usage: python3 derive_band1.py [--mutate=N]
"""
import sys

import sympy as sp

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = int(opts.get("mutate", "0"))
results = []


def report(k, name, ok):
    results.append(ok)
    print("%d. %-92s %s" % (k, name, "PASS" if ok else "FAIL"), flush=True)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


t, th, a, n, om, Nn = sp.symbols("t theta a n omega N")
eps = sp.Symbol("epsilon")
h = (1 - t) * (1 + a * t) / (1 + a)
e = (1 - t) ** 2 / (1 + a)
zt = (1 - t) / (1 + a * t)


def hp_system(U, V, X, G, c, omega=om, nn=n):
    q = (U**2 + zt * V**2) / 2 - c * U * V
    AB = (2 * h * (c - 1) * sp.diff(U, t) + 2 * (h * c - e) * sp.diff(V, t) + omega * sp.diff(U + zt * V, th)
          - G * (U + V) + zt * V - (nn - 1) * c * U)
    A = -2 * h * (sp.diff(U, t) - c * sp.diff(V, t)) + omega * sp.diff(U, th) - G * V
    C = 2 * h * sp.diff(c, t) + G
    GX = G * (1 + X) + (nn - 1) * c * X
    XX = omega * sp.diff(X, th) - ((nn - 1) + q) * X - q
    return [AB, A, C, GX, XX]


# 1. hp's system against form S's
def check1():
    fU, fV, fX, fG, fc = [sp.Function(s)(t, th) for s in ("U", "V", "X", "G", "c")]
    x = sp.sqrt(zt)
    dxdt = sp.diff(x, t)

    def dx(f):
        return sp.diff(f, t) / dxdt
    p, m, B = (fU + x * fV) / 2, (fU - x * fV) / 2, 1 + fX
    half = -n / 2 if MUT == 1 else n / 2
    E1 = x * dx(fc) - fG
    E3 = x * (x - fc) * dx(p) + om * x * sp.diff(p, th) - fG * p + fc * p - (n / 2) * fc * (p + m)
    E4 = x * (x + fc) * dx(m) + om * x * sp.diff(m, th) + fG * m - fc * m + half * fc * (p + m)
    E5 = om * sp.diff(B, th) - ((n - 1) + ((x - fc) * p**2 + (x + fc) * m**2) / x) * B + (n - 1)
    AB, A, C, GX, XX = hp_system(fU, fV, fX, fG, fc)
    ok = zero(A - (E3 + E4) / x) and zero(AB - (A + E3 - E4)) and zero(C + E1) and zero(XX - E5)
    # G = (n - 1) c (1/B - 1)  <=>  G B - (n - 1) c (1 - B) = 0  <=>  GX = 0
    ok = ok and zero(GX - (fG * B - (n - 1) * fc * (1 - B)))
    report(1, "hp's horizon system is form S's: A = (E3+E4)/x, AB = A + E3 - E4, C = -E1, GX, XX = E5", ok)


# 2. the log-derivative of E_N
def check2():
    EN = ((1 + a) * t / (1 - t)) ** Nn
    lam = Nn / t if MUT == 2 else Nn / (t * (1 - t))
    report(2, "d ln E_N/dt = N/(t (1 - t)) for every a", zero(sp.diff(EN, t) / EN - lam))


# 3. the eps^k part is E_N^k times an E-free expression, and the eps^1 part is E_N L_E[Y_1]
def check3():
    Ef = sp.Function("E")(t)
    lam = Nn / (t * (1 - t))
    lam_rep = Nn / t if MUT == 3 else lam
    f0 = [sp.Function(s + "0")(t, th) for s in ("U", "V", "X", "G", "c")]
    f1 = [sp.Function(s + "1")(t, th) for s in ("U", "V", "X", "G", "c")]
    full = [sp.expand(E.subs(sp.Derivative(Ef, t), lam * Ef))
            for E in hp_system(*[u + eps * Ef * v for u, v in zip(f0, f1)])]
    lin = [sp.diff(E, eps).subs(eps, 0) for E in hp_system(*[u + eps * v for u, v in zip(f0, f1)])]
    rep = {sp.Derivative(v, t): sp.Derivative(v, t) + lam_rep * v for v in f1}
    ok = True
    for E, Lin in zip(full, lin):
        ok = ok and zero(E.coeff(eps, 1) - Ef * Lin.subs(rep))
        for k in range(2, 5):
            ek = sp.expand(sp.cancel(E.coeff(eps, k) / Ef**k))
            ok = ok and not ek.has(Ef)
    report(3, "eps^1 part at Y_0 + eps E_N Y_1 is E_N L_E[Y_1], L_E: d_t -> d_t + N/(t(1-t)); eps^k carries E_N^k", ok)


# 4. the split's map and its inverse
def check4():
    ok = True
    for N in range(2, 8):
        bs = sp.symbols("b0:%d" % N)
        A1 = sum(b * t**i for i, b in enumerate(bs))
        pw = N - 1 if MUT == 4 else N
        EN = ((1 + a) * t / (1 - t)) ** N
        ser = sp.series(EN * A1, t, 0, 2 * N).removeO()
        y = [sp.expand(ser.coeff(t, k)) for k in range(2 * N)]
        ok = ok and all(y[k] == 0 for k in range(N))
        for j in range(N):
            pred = (1 + a) ** pw * sum(bs[i] * sp.binomial(N + j - i - 1, j - i) for i in range(j + 1))
            ok = ok and zero(y[N + j] - pred)
            inv = sum((-1) ** l * sp.binomial(N, l) * y[N + j - l] for l in range(j + 1)) / (1 + a) ** pw
            ok = ok and zero(inv - bs[j])
    report(4, "E_N A_1's orders N..2N-1 = (1+a)^N sum b_i C(N+j-i-1, j-i); the alternating binomial sum inverts it", ok)


# 5. the band-1 equation, exact, theta-free (omega terms dropped), AB and XX times (1 + a t) to clear z's denominator
def eqs0(U, Ut, V, Vt, c, ct, X, G, nn, aa):
    w, hh, ee = 1 + aa * t, h.subs(a, aa), e.subs(a, aa)
    AB = w * (2 * hh * (c - 1) * Ut + 2 * (hh * c - ee) * Vt - G * (U + V) - (nn - 1) * c * U) + (1 - t) * V
    A = -2 * hh * (Ut - c * Vt) - G * V
    C = 2 * hh * ct + G
    GX = G * (1 + X) + (nn - 1) * c * X
    wq = (w * U**2 + (1 - t) * V**2) / 2 - w * c * U * V
    XX = -(nn - 1) * w * X - (1 + X) * wq
    return [AB, A, C, GX, XX]


def poly(cs):
    return sum(cf * t**k for k, cf in enumerate(cs))


def fields(P, Q, cc, X, G):
    """U, U', V, V', c, c', X, G as polynomials in t"""
    U = poly([(p + q) / 2 for p, q in zip(P, Q)])
    V = poly([(p - q) / 2 for p, q in zip(P, Q)])
    c = poly(cc)
    return U, sp.diff(U, t), V, sp.diff(V, t), c, sp.diff(c, t), poly(X), poly(G)


def series(N, nn, aa, mh, K):
    """the horizon-analytic series to order K: order k of AB, A, C, GX, XX fixes P_k, Q_(k+1), c_(k+1), G_k, X_k"""
    P, Q, cc, X, G = [], [2 * mh], [sp.Integer(1)], [], []
    for k in range(K + 1):
        sP, sQ, sc, sX, sG = sp.symbols("sP sQ sc sX sG")
        Pk, Qk, ck = P + [sP, 0], Q + [sQ], cc + [sc]
        E = eqs0(*fields(Pk, Qk, ck, X + [sX], G + [sG]), nn, aa)
        rows = [sp.expand(x).coeff(t, k) for x in E]
        # as hp: X_k from the XX row (q's P_k coefficient is 0 at t = 0), G_k from GX, then P_k, Q_(k+1), c_(k+1);
        # order 0 is bilinear in G_0 P_0 taken jointly, linear in this sequence
        (vX,) = sp.linsolve([rows[4]], [sX])
        rows = [sp.expand(r.subs(sX, vX[0])) for r in rows]
        (vG,) = sp.linsolve([rows[3]], [sG])
        rows = [sp.expand(r.subs(sG, vG[0])) for r in rows]
        (v,) = sp.linsolve(rows[:3], [sP, sQ, sc])
        v = tuple(v) + (vX[0], vG[0])
        assert all(x.is_Rational for x in v), "order %d not unique" % k
        P.append(v[0]), Q.append(v[1]), cc.append(v[2]), X.append(v[3]), G.append(v[4])
    U = [(p + q) / 2 for p, q in zip(P, Q)]
    V = [(p - q) / 2 for p, q in zip(P, Q)]
    return dict(P=P, Q=Q[:K + 1], U=U, V=V, c=cc[:K + 1], X=X, G=G)


def split_b(y, N, aa):
    return [sum((-1) ** l * sp.binomial(N, l) * y[N + j - l] for l in range(j + 1)) / (1 + aa) ** N for j in range(N)]


def check5():
    N, nn, aa, mh = 6, 12, sp.Integer(1), sp.Rational(1, 3)
    ser = series(N, nn, aa, mh, 2 * N)
    G0 = ser["G"][0]
    kap = [(k + 1) * (1 - G0) - sp.Rational(nn, 2) for k in range(2 * N + 1)]
    # the split's band 1, per field
    bsplit = {f: split_b(ser[f], N, aa) for f in ("P", "Q", "c", "X", "G")}
    # A_0: every field below order N; the forced equation from R_0 = E(A_0)
    top = N - 1 if MUT == 6 else N
    A0 = {f: list(ser[f][:top]) + [0] * (N - top) for f in ("P", "Q", "c", "X", "G")}
    R0 = [sp.expand(x) for x in eqs0(*fields(A0["P"], A0["Q"], A0["c"], A0["X"], A0["G"]), nn, aa)]
    bs = {f: list(sp.symbols("b%s0:%d" % (f, N))) for f in ("P", "Q", "c", "X", "G")}
    lam = 0 if MUT == 5 else sp.Rational(N) / (t * (1 - t))
    U0, U0t, V0, V0t, c0, c0t, X0, G0p = fields(A0["P"], A0["Q"], A0["c"], A0["X"], A0["G"])
    U1, _, V1, _, c1, _, X1, G1 = fields(bs["P"], bs["Q"], bs["c"], bs["X"], bs["G"])
    E1 = eqs0(U0 + eps * U1, U0t + eps * (sp.diff(U1, t) + lam * U1), V0 + eps * V1, V0t + eps * (sp.diff(V1, t) + lam * V1),
              c0 + eps * c1, c0t + eps * (sp.diff(c1, t) + lam * c1), X0 + eps * X1, G0p + eps * G1, nn, aa)
    ok = True
    rows = []
    for j, (Ej, Rj) in enumerate(zip(E1, R0)):
        L = sp.diff(Ej, eps).subs(eps, 0)
        # t^N (1 - t) (L_E[A_1] + R_0/E_N): a polynomial; order o of the bracket is t^(N + o)
        T = sp.expand(sp.cancel(t**N * (1 - t) * L) + Rj * (1 - t) ** (N + 1) / (1 + aa) ** N)
        ok = ok and all(T.coeff(t, k) == 0 for k in range(N - 1))    # nothing below order -1
        lo = 0 if j in (0, 3, 4) else -1                           # AB, GX, XX: no order -1 (c_0 = 1, no t-derivative)
        hi = N - 2 if j in (0, 1, 2) else N - 1                    # E_N^2 terms enter AB, A, C at order N - 1, GX, XX at N
        if lo == 0:
            ok = ok and T.coeff(t, N - 1) == 0
        rows += [T.coeff(t, N + o) for o in range(lo, hi + 1)]
    unk = [b for f in ("P", "Q", "c", "X", "G") for b in bs[f]]
    sol = sp.linsolve(rows, unk)
    if not sol:
        report(5, "band-1 equation from R_0 = E(A_0): no solution", False)
        return
    (v,) = sol
    free = set().union(*[x.free_symbols for x in v])
    ok = ok and free == {bs["P"][N - 1]}
    vals = dict(zip(unk, v))
    match = all(sp.simplify(vals[bs[f][i]] - bsplit[f][i]) == 0 for f in ("P", "Q", "c", "X", "G") for i in range(N)
                if not (f == "P" and i == N - 1))
    ok = ok and match
    print("   n %d, N %d, a 1, m_h 1/3: G_0 = %s, kappa_k = (k + 1)(1 - G_0) - N, none zero to 2N: %s; 5N - 1 = %d rows; "
          "free: %s; b_0 (P, Q, c) = %s" % (nn, N, G0, all(x != 0 for x in kap), len(rows), sorted(map(str, free)),
                                             [sp.nsimplify(bsplit[f][0]) for f in ("P", "Q", "c")]), flush=True)
    print("   b_0^Q (1 + a)^N = Q_N: %s" % (sp.simplify(bsplit["Q"][0] * (1 + aa) ** N - ser["Q"][N]) == 0), flush=True)
    report(5, "the split's A_1 solves L_E[A_1] = -R_0/E_N at orders -1..N-2 (AB, A, C) and 0..N-1 (GX, XX), "
              "exactly; only b^P_(N-1) is left free", ok)


if __name__ == "__main__":
    check1()
    check2()
    check3()
    check4()
    check5()
    print("ALL PASS" if all(results) else "SOME FAIL", flush=True)
    sys.exit(0 if all(results) else 1)
