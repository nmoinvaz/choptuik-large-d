#!/usr/bin/env python3
"""#1316: the centre solution built by `DSS/CentreExist.lean` against an order-by-order solve (proof/FORMAL.md row 43,
proof/B3_borel.md 2.3).

(A) `recursion`: the Lean definitions bval, cval, R3, R4, pval, mval (mid, sumd, the matrix mA, mB, mC, mD and its
    determinant dt) transcribed into exact sympy arithmetic over Q(n, a). It builds the coefficients b_j, c_j, p_j, m_j
    from the lower ones only, as `st` does in Lean.
(B) `solve`: the same series from `sp.solve` on the coefficient of x^j of E1-E4, as `sympy_1312d.py` does; it shares
    with (A) only the text of E1-E4.
Checks, through order J = 7:
 (a) the two series are equal coefficient by coefficient;
 (b) the residuals of E1-E4 on the series of (A) vanish through order J (existence, `centre_sol`);
 (c) the order-j linear system has the unique solution (dt != 0 as a rational function: dt = -(j-1)(n+j-1)), so any
     solution is the one built (`centre_unique`);
 (d) the order-0 and order-1 data: b0 = c0 = 1, p0 = m0 = 0, b1 = c1 = 0, p1 = a, m1 = -a;
 (e) n = -1 is the first n at which the recursion divides by zero: the coefficient at order 2 is the first to have a
     pole there (the hypothesis n + k != 0, k >= 1 of `centre_sol` is needed, not only n != 0, 1).
Run from lean/:   ~/venv/bin/python review/sympy_1316.py            exit 0
Mutations, each of which must exit 1:
    --mutate=sumd     R3, R4 without the sumd term (the part of X (c p') below the top coefficient)
    --mutate=detsign  dt = mA mD + mB mC
    --mutate=cdiv     cval divides by k + 1 instead of k + 2
    --mutate=ndiv     bval divides by n + k instead of n + k + 1
    --mutate=lowdata  p1 = a but m1 = a (order-1 datum with the wrong sign)
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
J = 7
n, a, x = sp.symbols("n a x")
ok = True


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name)
    ok &= bool(cond)


# ---------------------------------------------------------------- (A) the Lean recursion
def mul(f, g, up):
    """coefficients of f*g below order up"""
    return [sum(f[i] * g[t - i] for i in range(t + 1) if i < len(f) and t - i < len(g)) for t in range(up)]


def mid(k, f, g):
    return sum(f[q + 1] * g[k - q + 1] for q in range(k + 1))


def sumd(k, c, f):
    return sum(c[q + 1] * (f[k - q + 1] * (k - q + 1)) for q in range(k + 1))


def recursion():
    b = [sp.Integer(1), sp.Integer(0)]
    c = [sp.Integer(1), sp.Integer(0)]
    p = [sp.Integer(0), a]
    m = [sp.Integer(0), a if mut == "lowdata" else -a]
    for k in range(0, J - 1):
        up = k + 2
        one = [sp.Integer(1)] + [sp.Integer(0)] * (up - 1)
        bm1 = [b[i] - one[i] for i in range(up)]
        pm = [p[i] + m[i] for i in range(up)]
        s2 = [u + v for u, v in zip(mul(p, p, up), mul(m, m, up))]
        G = [(n - 1) * u for u in mul(c, bm1, up)]
        Zb = mid(k, p, p) + mid(k, m, m) + mid(k, b, s2) - (n - 1) * mid(k, b, bm1)
        bval = Zb / (n + k + (0 if mut == "ndiv" else 1))
        cval = ((n - 1) * (bval + mid(k, c, bm1))) / (k + (1 if mut == "cdiv" else 2))
        sd3 = 0 if mut == "sumd" else sumd(k, c, p)
        sd4 = 0 if mut == "sumd" else sumd(k, c, m)
        R3 = mid(k, G, p) - mid(k, c, p) + n / 2 * mid(k, c, pm) - p[k + 1] * (k + 1) + sd3
        R4 = -mid(k, G, m) + mid(k, c, m) - n / 2 * mid(k, c, pm) - m[k + 1] * (k + 1) - sd4
        mA = 1 - (k + 2) - n / 2
        mB = -n / 2
        mC = n / 2
        mD = (k + 2) - 1 + n / 2
        dt = mA * mD + mB * mC if mut == "detsign" else mA * mD - mB * mC
        pval = (mD * R3 - mB * R4) / dt
        mval = (mA * R4 - mC * R3) / dt
        b.append(sp.factor(sp.together(bval)))
        c.append(sp.factor(sp.together(cval)))
        p.append(sp.factor(sp.together(pval)))
        m.append(sp.factor(sp.together(mval)))
    return b, c, p, m


# ---------------------------------------------------------------- (B) the order-by-order solve
def poly(co):
    return sum(cc * x ** i for i, cc in enumerate(co))


def residuals(b, c, p, m):
    G = (n - 1) * c * (b - 1)
    s = b * (p ** 2 + m ** 2)
    return [x * sp.diff(c, x) - G,
            x * sp.diff(b, x) - (s - (n - 1) * b * (b - 1)),
            x * (x - c) * sp.diff(p, x) - (G * p - c * p + n / 2 * c * (p + m)),
            x * (x + c) * sp.diff(m, x) - (-G * m + c * m - n / 2 * c * (p + m))]


def solve():
    bs, cs, ps, ms = [sp.Integer(1)], [sp.Integer(1)], [sp.Integer(0)], [sp.Integer(0)]
    dets = {}
    for j in range(1, J + 1):
        B, C, P, M = sp.symbols("B C P M")
        b = poly(bs + [B]); c = poly(cs + [C]); p = poly(ps + [P]); m = poly(ms + [M])
        unknown = [B, C, M] if j == 1 else [B, C, P, M]
        if j == 1:
            p = poly(ps + [a])
        res = [sp.expand(r).coeff(x, j) for r in residuals(b, c, p, m)]
        sol = sp.solve(res, unknown, dict=True)
        if len(sol) != 1:
            return None, dets
        sol = sol[0]
        bs.append(sp.factor(sp.together(sol[B]))); cs.append(sp.factor(sp.together(sol[C])))
        ps.append(a if j == 1 else sp.factor(sp.together(sol[P]))); ms.append(sp.factor(sp.together(sol[M])))
        if j >= 2:
            jac = sp.Matrix([[sp.diff(res[2], P), sp.diff(res[2], M)], [sp.diff(res[3], P), sp.diff(res[3], M)]])
            dets[j] = sp.factor(jac.det())
    return (bs, cs, ps, ms), dets


built = recursion()
solved, dets = solve()
check("(B) the order-by-order solve has a unique solution at every order through %d" % J, solved is not None)
if solved is not None:
    same = all(sp.simplify(u - v) == 0 for A, Bq in zip(built, solved) for u, v in zip(A, Bq))
    check("(a) recursion = solve, coefficient by coefficient, b, c, p, m through order %d" % J, same)
    b, c, p, m = (poly(z) for z in built)
    rr = residuals(b, c, p, m)
    check("(b) residuals of E1-E4 vanish through order %d" % J,
          all(sp.simplify(sp.expand(r).coeff(x, i)) == 0 for r in rr for i in range(J + 1)))
    check("(c) the order-j system has determinant -(j-1)(n+j-1), j = 2..%d" % J,
          all(sp.simplify(dets[j] + (j - 1) * (n + j - 1)) == 0 for j in range(2, J + 1)))
    check("(d) orders 0, 1: b0 = c0 = 1, p0 = m0 = 0, b1 = c1 = 0, p1 = a, m1 = -a",
          [built[0][0], built[1][0], built[2][0], built[3][0]] == [1, 1, 0, 0]
          and built[0][1] == 0 and built[1][1] == 0 and built[2][1] == a and sp.simplify(built[3][1] + a) == 0)
    den2 = sp.denom(sp.together(built[0][2]))
    check("(e) order 2: b2 has the factor (n + 1) in its denominator, so n = -1 needs the hypothesis",
          sp.simplify(den2.subs(n, -1)) == 0)
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
