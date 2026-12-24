#!/usr/bin/env python3
"""Theorem A(M)'s Stokes derivative D_k = M(xi1)^-1 DJ in multiprecision (#1128).

At the zero y* of the jumps J = y+(xi1) - y-(xi1) the difference d(y+ - y-)/dp solves the linearization about y*
with no forcing, and is made of its fast solutions e^{-1/(2 z)} u(z), z = xi^2, which vanish at z = 0.  So
d(y+ - y-)/dp = sum_i (fast solution i)(xi1) dS_i/dp, and the rows dS_i/dp do not depend on xi1.

DJ comes from the variational equations along the certificate's path, and M(xi1) from the same Taylor integrator
(certify_M_lohner.numerics_run) on the real axis, at midpoints: high precision, not an enclosure.  The fast
solutions start at z0 from their asymptotic series.  Writing D = xi P, S = z Q, and Phi = [C Q] - (1 + s) P,
E = [P P]/2 for the formal series of y* (s = i mu w), a fast solution (e u_P xi, e u_Q z, e u_C), e = e^{-1/(2 z)},
u = z^lambda sum c_j z^j, obeys

    2 z^2 u_P' + u_P = z dPhi,            2 z^2 u_C' + u_C = z^2 dCE,
    2 z^2 u_Q' + u_Q = d[C Phi] + z (d[CE P] - (2 + s) u_Q),                       CE = [C E],

which is solved order by order; lambda and c_Q0 are an eigenpair of G = [F^2 .] - (3/2 + i mu w).  The inner
functions are certify_M_sys's.  None of join2_weak.py's linear algebra is used: `double` imports it only as the
thing compared.

The join's weak block (compare) is S = E n^-1 W n^-G K with n = D - 2, E = ((1 - x_l^2) / x_l^2)^(n / 2) and G
diagonal in D_k's modes, so Y = n S / E obeys Y(n1)^-1 Y(n2) = A^-1 (n1 / n2)^Lambda A with A the rows.  Three
estimators of a row, none of which reads D_k to form it:
  - the left eigenvectors of that transfer between two points, whose windows are chosen from the phases
    Im lambda ln n alone (error of order 1 / n);
  - for each mode, the p for which n^lambda p Y(n) over all points is closest to a + c / n + d / n^2: a is the row;
  - all modes at once, Y(n) = sum_j n^-lambda_j (F_j0 + F_j1 / n + ...): the row is F_j0's (printed, not tested).
The pass criterion of a pair is the second estimator within its bar and the first falling like 1 / n.  For a faster
pair compare also prints the sine of the rows' parts orthogonal to the slower pairs' rows ("modulo"), since a 1 / n
correction of W puts the slow mode, the largest part of Y, on top of a faster one.

    stokes_mp.py rows 3 5 [--mutate=coupling|second|series] [--csv]
                                                                 D_k's rows at xi1 = 0.2, 0.25, 0.3; exit 1 if the
                                                                 directions differ by more than 1e-10
    stokes_mp.py double --json=FOLDER [--mutate=second]          the M = 3 rows against join2_weak.py's double
                                                                 precision; exit 1 if the slow rows' sine is 3e-3
    stokes_mp.py compare M --blocks=DIR --json=FOLDER [--planted [--second=1] [--left=1] [--h=1e-4]]
                         [--mutate=second|lambda]
                                                                 D_k's rows (stokes_m<M>.json) against the rows of
                                                                 the join's S in join2_weak.py's block records, or
                                                                 the same code on a made-up S with that D_k;
                                                                 --second=1 adds 1 / n^2 terms to it, --left a
                                                                 1 / n correction of W, --h a ratio of the pairs'
                                                                 sizes; exit 1 if a pair misses
    stokes_mp.py rows M --at=second --json=FOLDER                D_k at the second zero, for compare --mutate=second
The controls must exit 1: coupling flips the sign of one coupling in the integrator's equations, so p is no longer a
zero (max |J| check), second takes DJ at the second zero (M = 3), series puts a relative error of 1e-6 into one
coefficient of each fast solution (residual check).  The integrator has no step limit, and a path that
blows up does not return: run the second zero and the controls under a time limit (gtimeout).
`stokes_mp.py rows 3 5 --csv` writes stokes_mp.csv.  --json=FOLDER also writes stokes_m<M>.json with D_k (strings),
which `double` and `compare` read.
"""
import itertools
import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.join(HERE, "..", "proof")
sys.path.insert(0, PROOF)
os.environ["CERTIFY_M_START"] = "placeholder"

from flint import acb, acb_mat, arb, arb_mat, ctx  # noqa: E402

import certify_M as CM  # noqa: E402
import certify_M_lohner as CL  # noqa: E402
import certify_M_sys as CS  # noqa: E402

PREC = 256
TOL = 1e-36                    # local tolerance of the Taylor steps
ORDER = 30
XI0 = "0.075"                  # where the fast solutions start, on the real axis
J_BG, J_FAST = 90, 90          # most terms of the background's and of the fast solutions' series
XI1 = ("0.2", "0.25", "0.3")
AGREE = 1e-10
FIT_BAR = 3e-3                 # sine of the fitted row to D_k's row that passes
PLANTED_BAR = 1e-3             # the same on planted S
NOT_ZERO = 1e-20               # a zero's jumps along the path stay below this
SECOND_XI1 = "0.12"            # the second zero's first Newton radius: from its 9 digits the path to 0.2 can blow up
RESIDUAL = 1e-25               # of the fast solutions' series in the integrator's equations, relative
BOX = {3: "A_M_box_M3_1e-10.json", 5: "A_M_box_M5_1e-13.json"}
SECOND = {3: ["3.770594553", "1.128592497", "0.280366544", "0.010353517"],
          5: ["3.661910241", "1.102974183", "0.280635197", "0.019459801", "0.022433980", "0.002798245"]}
I = acb(0, 1)


def mid(x):
    return acb(x.mid())


def stored_zero(M):
    with open(os.path.join(PROOF, "data", BOX[M])) as fh:
        return json.load(fh)["p"]


# ---------------------------------------------------------------- DJ

def jumps(M, p, xi1, tol=TOL):
    """J_mu = D_mu - conj D_-mu at xi1 (mu odd) and its derivative in the real parameters p"""
    ctx.prec = PREC
    s = CS.SysM(M)
    m = M + 1
    r0, phi0, rho, _ = CM.path_for(M)
    rho = min(rho, xi1, key=float)
    dirs = [[arb(1) if i == k else arb(0) for i in range(m)] for k in range(m)]
    vals, cols, wcol, _ = CM.start_data(M, p, dirs)
    ctx.prec = PREC
    cols = [list(cols[k]) + [acb(wcol[k])] for k in range(m)]
    y, W, steps = CL.numerics_run(s, vals, CS.W0() * p[1], cols, (r0, phi0, rho, xi1), N=ORDER, tol=tol)
    odd = s.ODD
    J = [mid(y[s.idx[("D", mu)]] - y[s.idx[("D", -mu)]].conjugate()) for mu in odd]
    DJ = acb_mat([[mid(W[s.idx[("D", mu)], k] - W[s.idx[("D", -mu)], k].conjugate()) for k in range(m)]
                  for mu in odd])
    return J, DJ, sum(steps)


def real_system(M, J, DJ):
    """g = (Re J_1, Im J_1, Re J_3, ...) and its real Jacobian"""
    ctx.prec = PREC
    m = M + 1
    g, Dg = [], []
    for nu in range(1, M + 1, 2):
        i = (nu + M) // 2
        g += [J[i].real, J[i].imag]
        Dg += [[DJ[i, k].real.mid() for k in range(m)], [DJ[i, k].imag.mid() for k in range(m)]]
    return g, arb_mat(Dg)


def refine(M, pstr, tol=TOL, until=1e-20, most=6, xi1=XI1[0]):
    """Newton steps from pstr until a step is below `until`, which leaves an error near its square. Returns (p, steps)"""
    ctx.prec = PREC
    p = [arb(v) for v in pstr]
    steps = []
    for _ in range(most):
        J, DJ, _ = jumps(M, p, xi1, tol)
        g, Dg = real_system(M, J, DJ)
        step = Dg.solve(arb_mat([[x.mid()] for x in g]), algorithm="approx")
        p = [(p[k] - step[k, 0]).mid() for k in range(M + 1)]
        steps.append(max(float(abs(step[k, 0]).mid()) for k in range(M + 1)))
        if steps[-1] < until:
            return p, steps
    raise SystemExit(f"stokes_mp: no convergence from {pstr}: steps {steps}")


# ---------------------------------------------------------------- the background and the fast solutions

def background(M, p):
    """the formal series of y* as coefficient dicts over harmonics: d (D/xi), s (S/xi^2), g (C), and Phi, E, CE"""
    ctx.prec = PREC
    sys_ = CS.SysM(M)
    w = CS.W0() * p[1]
    Fh = CS.profile([acb(x) for x in p], M, acb(1))
    d, sl, g = CS.series_generic_M(Fh, w, J_BG, M)
    d, sl, g = d[:J_BG], sl[:J_BG], g[:J_BG]
    odd, even = sys_.ODD, sys_.EVEN
    conv = lambda X, Y, keep: CS.pr(X, Y, keep, acb(0))  # noqa: E731
    E, CE, Phi = [], [], []
    for j in range(J_BG):
        E.append(add([conv(d[a], d[j - a], even) for a in range(j + 1)], even, 0.5))
        CE.append(add([conv(g[a], E[j - a], even) for a in range(j + 1)], even))
        CQ = add([conv(g[a], sl[j - a], odd) for a in range(j + 1)], odd)
        Phi.append({mu: CQ[mu] - (1 + I * mu * w) * d[j][mu] for mu in odd})
    return dict(M=M, w=w, odd=odd, even=even, d=d, s=sl, g=g, E=E, CE=CE, Phi=Phi)


def add(terms, keep, scale=None):
    out = {k: acb(0) for k in keep}
    for t in terms:
        for k in keep:
            out[k] = out[k] + t[k]
    return {k: v * scale for k, v in out.items()} if scale is not None else out


class Fast:
    """the coefficients c_P, c_Q, c_C of one fast solution with exponent lam, order by order"""

    def __init__(self, bg, lam, c0):
        self.bg, self.lam = bg, lam
        odd, even = bg["odd"], bg["even"]
        zo, ze = {k: acb(0) for k in odd}, {k: acb(0) for k in even}
        self.P, self.Q, self.C = [dict(zo)], [dict(c0)], [dict(ze)]
        self.dPhi, self.dE, self.dCE = [], [], []

    def conv(self, X, Y, keep, n):
        """sum_{a+b=n} of the projected products X_a Y_b"""
        return add([CS.pr(X[a], Y[n - a], keep, acb(0)) for a in range(n + 1)], keep)

    def close(self, m):
        """dPhi_m, dE_m, dCE_m once c_P, c_Q, c_C are known through order m"""
        bg, odd, even = self.bg, self.bg["odd"], self.bg["even"]
        a = self.conv(self.C, bg["s"], odd, m)
        b = self.conv(bg["g"], self.Q, odd, m)
        set_at(self.dPhi, m, {mu: a[mu] + b[mu] - (1 + I * mu * bg["w"]) * self.P[m][mu] for mu in odd})
        set_at(self.dE, m, self.conv(bg["d"], self.P, even, m))
        a = self.conv(self.C, bg["E"], even, m)
        b = self.conv(bg["g"], self.dE, even, m)
        set_at(self.dCE, m, {nu: a[nu] + b[nu] for nu in even})

    def lower(self, j):
        """c_P,j and c_C,j from the orders below j"""
        odd, even = self.bg["odd"], self.bg["even"]
        k = 2 * (self.lam + j - 1)
        set_at(self.P, j, {mu: self.dPhi[j - 1][mu] - k * self.P[j - 1][mu] for mu in odd})
        set_at(self.C, j, {nu: (self.dCE[j - 2][nu] if j >= 2 else acb(0)) - k * self.C[j - 1][nu] for nu in even})

    def equation(self, j):
        """the order-j residual of the Q equation; c_Q,j cancels out of it"""
        bg, odd = self.bg, self.bg["odd"]
        self.lower(j)
        set_at(self.Q, j, {mu: acb(0) for mu in odd})
        a = self.conv(self.C, bg["Phi"], odd, j)
        b = self.conv(bg["g"], self.dPhi + [self.phi_without(j)], odd, j)
        c = self.conv(self.dCE, bg["d"], odd, j - 1)
        e = self.conv(bg["CE"], self.P, odd, j - 1)
        k = 2 * (self.lam + j - 1)
        return [a[mu] + b[mu] + c[mu] + e[mu] - (2 + I * mu * bg["w"] + k) * self.Q[j - 1][mu] for mu in odd]

    def phi_without(self, j):
        """dPhi_j with c_Q,j = 0"""
        bg, odd = self.bg, self.bg["odd"]
        a = self.conv(self.C, bg["s"], odd, j)
        b = self.conv(bg["g"], self.Q, odd, j)
        return {mu: a[mu] + b[mu] - (1 + I * mu * bg["w"]) * self.P[j][mu] for mu in odd}


def set_at(lst, i, v):
    if i == len(lst):
        lst.append(v)
    else:
        lst[i] = v


def operator(bg):
    """G, read off the recursion itself: at j = 1 and lambda = 0 the Q equation on c_Q0 = e_i is 2 G e_i"""
    odd = bg["odd"]
    cols = []
    for k in odd:
        f = Fast(bg, acb(0), {mu: acb(1 if mu == k else 0) for mu in odd})
        f.close(0)
        cols.append(f.equation(1))
    n = len(odd)
    return acb_mat([[mid(cols[j][i]) / 2 for j in range(n)] for i in range(n)])


def modes(bg):
    """(lambda, v) of G, by growing |Im lambda|, the positive one of each pair first"""
    G = operator(bg)
    ev, R = G.eig(right=True, algorithm="approx")
    order = sorted(range(len(ev)), key=lambda i: (round(abs(float(ev[i].imag.mid())), 6),
                                                  -float(ev[i].imag.mid())))
    return G, [(mid(ev[i]), {mu: mid(R[k, i]) for k, mu in enumerate(bg["odd"])}) for i in order]


def series(bg, lam, v, z0):
    """one fast solution's coefficients up to the smallest term at z0, and that term's size against the first"""
    odd = bg["odd"]
    n = len(odd)
    f = Fast(bg, lam, v)
    f.close(0)
    G = operator(bg)
    size, best = [], None
    for m in range(min(J_FAST, J_BG - 1)):
        if m == 0:
            c = v
        else:
            set_at(f.Q, m, {mu: acb(0) for mu in odd})
            f.close(m)
            rhs = f.equation(m + 1)
            A = acb_mat([[2 * ((lam + m if i == j else 0) - G[i, j]) for j in range(n)] for i in range(n)])
            x = A.solve(acb_mat([[mid(r)] for r in rhs]), algorithm="approx")
            c = {mu: mid(x[i, 0]) for i, mu in enumerate(odd)}
        f.Q[m] = c
        f.close(m)
        f.lower(m + 1)
        t = max(max(float(abs(f.Q[m][mu]).mid()) for mu in odd),
                max(float(abs(f.P[m][mu]).mid()) for mu in odd)) * float(z0) ** m
        size.append(t)
        if best is None or t < size[best]:
            best = m
        if t < 1e-45 * size[0]:
            break
    return f, best + 1, size[best] / size[0]


def evaluate(f, n, xi):
    """(dD, dS, dC) and its xi-derivative of the truncated fast solution, without the factor e^{-1/(2 z0)}"""
    bg = f.bg
    xi = acb(xi)
    z = xi * xi
    zl = (f.lam * z.log()).exp()
    out, der = [], []
    for coeffs, keys, shift in ((f.P, bg["odd"], 1), (f.Q, bg["odd"], 2), (f.C, bg["even"], 0)):
        for k in keys:
            val, dv, zj = acb(0), acb(0), zl * xi ** shift
            for j in range(n):
                t = coeffs[j][k] * zj
                val += t
                dv += t * (2 * (f.lam + j) + shift) / xi + t / (xi * z)
                zj = zj * z
            out.append(mid(val))
            der.append(mid(dv))
    return out, der


def residual(bg, p, f, n, xi0):
    """|d/dxi u - A u| / |d/dxi u| of the truncated fast solution in the integrator's own linearized equations"""
    sys_ = CS.SysM(bg["M"])
    xi = acb(arb(xi0))
    y = CS.series_state(bg["d"], bg["s"], bg["g"], arb(xi0), J_BG, bg["M"])
    _, cache = sys_.rhs([mid(v) for v in y] + [acb(bg["w"])], xi, 1 / xi, acb(0))
    u, du = evaluate(f, n, arb(xi0))
    Au = sys_.lin(cache, u + [acb(0)], xi, 1 / xi, acb(0))
    top = max(float(abs(x).mid()) for x in du)
    return max(float(abs(du[i] - Au[i]).mid()) for i in range(sys_.nd)) / top


def fast_matrix(M, p, xi1s, tol=TOL, xi0=XI0, wrong=False):
    """the D-components at each xi1 of the fast solutions, one column per mode"""
    bg = background(M, p)
    _, md = modes(bg)
    sys_ = CS.SysM(M)
    ctx.prec = PREC
    z0 = arb(xi0) * arb(xi0)
    starts, info = [], []
    for lam, v in md:
        f, n, small = series(bg, lam, v, float(z0.mid()))
        if wrong:
            f.Q[1] = {mu: c * (1 + acb("1e-6")) for mu, c in f.Q[1].items()}
        u, _ = evaluate(f, n, arb(xi0))
        starts.append(u + [acb(0)])
        info.append(dict(terms=n, smallest=small, residual=residual(bg, p, f, n, xi0)))
    y0 = [mid(v) for v in CS.series_state(bg["d"], bg["s"], bg["g"], arb(xi0), J_BG, M)]
    scale = (-1 / (2 * z0)).exp()
    out = {}
    for xi1 in xi1s:
        _, W, _ = CL.numerics_run(sys_, y0, bg["w"], starts, (xi0, arb(0), xi1, xi1), N=ORDER, tol=tol)
        out[xi1] = acb_mat([[mid(W[sys_.idx[("D", mu)], k] * scale) for k in range(len(md))] for mu in sys_.ODD])
    return out, md, info


# ---------------------------------------------------------------- D_k

def column_map(p, M):
    """dp / d(the columns of join2_weak.py): (sqrt n p1 at 1c, Delta, then p1 at 3c, 3s, ...)"""
    d = [acb(1), acb(-(p[1] * p[1]) / arb("1.64389375"))]
    for nu in range(3, M + 1, 2):
        d += [acb((-1) ** ((nu - 1) // 2)), acb((-1) ** ((nu + 1) // 2))]
    m = M + 1
    return acb_mat([[d[i] if i == j else acb(0) for j in range(m)] for i in range(m)])


def solve(A, B):
    return A.solve(B, algorithm="approx")


def sine(a, b):
    """the sine of the angle between two complex rows"""
    ctx.prec = PREC
    na = sum((abs(x) ** 2 for x in a), arb(0))
    nb = sum((abs(x) ** 2 for x in b), arb(0))
    ab = sum((x.conjugate() * y for x, y in zip(a, b)), acb(0))
    r = 1 - abs(ab) ** 2 / (na * nb)
    return abs(float(r.mid())) ** 0.5


def rows_of(A):
    return [[A[i, j] for j in range(A.ncols())] for i in range(A.nrows())]


def stokes(M, p, xi1s=XI1, mutate=None, tol=TOL, xi0=XI0, say=print):
    """per xi1 the rows dS_i/d(columns), one per mode, and the data around them"""
    t0 = time.time()
    CS.MUTATE.discard("coupling")
    where = p
    if mutate == "second":
        where = [arb(v) for v in SECOND[M]]
    DJs = {}
    if mutate == "coupling":
        CS.MUTATE.add("coupling")
    for xi1 in xi1s:
        J, DJ, steps = jumps(M, where, xi1, tol)
        DJs[xi1] = DJ
        big = max(float(abs(x).mid()) for x in J)
        say(f"  DJ at xi1 {xi1}: max |J| {big:.2e}, {steps} steps [{time.time() - t0:.0f} s]", flush=True)
        if mutate != "second" and not big < NOT_ZERO:
            raise SystemExit(f"stokes_mp: max |J| {big:.1e} at xi1 {xi1}: p is not a zero of these equations")
    Ms, md, info = fast_matrix(M, p, xi1s, tol, xi0, mutate == "series")
    CS.MUTATE.discard("coupling")
    for (lam, _), x in zip(md, info):
        say(f"  mode {float(lam.real.mid()):.6f} {float(lam.imag.mid()):+.6f}i: {x['terms']} terms, smallest "
            f"{x['smallest']:.1e}, residual in the integrator's equations {x['residual']:.1e}", flush=True)
    C = column_map(p, M)
    out = {xi1: solve(Ms[xi1], DJs[xi1]) * C for xi1 in xi1s}
    say(f"  done in {time.time() - t0:.0f} s", flush=True)
    return out, md, info


def cmd_double(folder, mutate):
    """the M = 3 rows against join2_weak.py's double precision at its xi1 = 0.2, mode by mode. join2_weak is the
    object compared with; nothing else here uses it. mutate 'second': its D_k at xi1 0.2 is compared with the rows of
    the other mode of each pair"""
    import join2_weak as J2
    ctx.prec = PREC
    with open(os.path.join(folder, "stokes_m3.json")) as fh:
        rec = json.load(fh)
    n = 4
    V = acb_mat([[acb(arb(rec["V"][i][k][0]), arb(rec["V"][i][k][1])) for i in range(n)] for k in range(n)])
    mine = [[acb(arb(a), arb(b)) for a, b in r] for r in rec["xi1"]["0.2"]]
    p = J2.zero(3)
    K = J2.stokes(p, 3, J2.XI1) @ J2.column_map(p, 3)
    other = rows_of(solve(V, acb_mat([[acb(float(K[i, j].real), float(K[i, j].imag)) for j in range(n)]
                                      for i in range(n)])))
    if mutate == "second":
        other = [other[1], other[0], other[3], other[2]]
    worst = 0.0
    for k in range(n):
        im = float(arb(rec["lam"][k][1]).mid())
        x = sine(mine[k], other[k])
        size = [float(sum((abs(v) ** 2 for v in r[k]), arb(0)).sqrt().mid()) for r in (mine, other)]
        print(f"mode {im:+.3f}: sine against join2_weak {x:.2e}, row norms {size[0]:.4e} and {size[1]:.4e}")
        if k < 2:
            worst = max(worst, x)
    print(f"slow rows: largest sine {worst:.2e}; within 3e-3: {worst < 3e-3}")
    return int(not worst < 3e-3)


# ---------------------------------------------------------------- the join's weak block against D_k

SEP = 0.5                      # least phase distance between a pair's mode and every other one in a window, radians
GAP = 10                       # least split of the join's weak singular values for a point to count (section 17)
DMIN, TERMS = 80, 3            # the multi-point fit: its smallest D and its terms 1, 1/n, 1/n^2


def load_rows(folder, M, name=""):
    """lambda, the modes' vectors (unit norm, columns) and D_k's rows dS_i/d(columns) at xi1 = 0.2"""
    with open(os.path.join(folder, f"stokes_m{M}{name}.json")) as fh:
        rec = json.load(fh)
    num = lambda t: acb(arb(t[0]), arb(t[1]))  # noqa: E731
    lam = [mid(num(t)) for t in rec["lam"]]
    V, A = [], []
    for v, row in zip(rec["V"], rec["xi1"]["0.2"]):
        v = [num(t) for t in v]
        size = sum((abs(x) ** 2 for x in v), arb(0)).sqrt()
        V.append([mid(x / size) for x in v])
        A.append([mid(num(t) * size) for t in row])
    n = len(lam)
    return lam, acb_mat([[V[k][i] for k in range(n)] for i in range(n)]), acb_mat(A)


def load_blocks(folder, M):
    """(n = D - 2, Y = n S / E) of the theorem set's blocks by D, E = ((1 - x_l^2) / x_l^2)^(n / 2)"""
    out = []
    for name in sorted(os.listdir(folder)):
        if not name.endswith(".json"):
            continue
        with open(os.path.join(folder, name)) as fh:
            d = json.load(fh)
        if d.get("M") != M or d.get("set") != "theorem" or d.get("mutate"):
            continue
        n = arb(str(d["D"])) - 2
        xl = arb(str(d["xl"]))
        E = ((1 - xl * xl) / (xl * xl)) ** (n / 2)
        Y = acb_mat([[acb((n * arb(v) / E).mid()) for v in row] for row in d["S"]])
        out.append(dict(n=n.mid(), D=float(d["D"]), Y=Y, gap=d["gap"], file=name))
    return sorted(out, key=lambda t: t["D"])


def separation(lam, i, n1, n2):
    """the least distance mod 2 pi of (Im lambda_i - Im lambda_j) ln(n2 / n1) from 0 over j != i and over i's
    conjugate: the phases alone"""
    ln = float((n2 / n1).log().mid())
    ims = [float(x.imag.mid()) for x in lam]
    out = []
    for k in (i, i + 1):
        for j in range(len(lam)):
            if j != k:
                phase = ((ims[k] - ims[j]) * ln) % (2 * math.pi)
                out.append(min(phase, 2 * math.pi - phase))
    return min(out)


def windows(lam, data, pair):
    """per upper point n2 the nearest n1 below it that separates the pair's modes by SEP; none: no window"""
    out = []
    for b in range(1, len(data)):
        for a in range(b - 1, -1, -1):
            sep = separation(lam, 2 * pair, data[a]["n"], data[b]["n"])
            if sep >= SEP:
                out.append((a, b, sep))
                break
    return out


def transfer_rows(a, b, A):
    """the left eigenvectors of Y(n1)^-1 Y(n2), paired one to one with A's rows by the least sum of sines"""
    vals, R = solve(a["Y"], b["Y"]).eig(right=True, algorithm="approx")
    n = len(vals)
    L = solve(R, acb_mat([[acb(int(i == j)) for j in range(n)] for i in range(n)]))
    rows, want = rows_of(L), rows_of(A)
    sines = [[sine(want[j], row) for row in rows] for j in range(n)]
    best = min(itertools.permutations(range(n)), key=lambda q: sum(sines[j][k] for j, k in enumerate(q)))
    ratio = (a["n"] / b["n"]).log()
    exps = [mid(vals[k].log() / ratio) for k in best]
    return [rows[k] for k in best], [sines[j][k] for j, k in enumerate(best)], exps


def extrapolate(a, b):
    """two windows' rows (n, row) taken linearly in 1/n to 1/n = 0"""
    (na, ra), (nb, rb) = a, b
    k = max(range(len(rb)), key=lambda j: float(abs(rb[j]).mid()))
    return [mid((nb * (rb[j] / rb[k]) - na * (ra[j] / ra[k])) / (nb - na)) for j in range(len(rb))]


def fit_row(data, lam, terms=TERMS):
    """one mode's row from all the points, without D_k: the p for which n^lambda p Y(n) is closest to a polynomial in
    1/n relative to its constant term, which is the row. Returns (row, relative residual)"""
    ctx.prec = PREC
    N, m = len(data), data[0]["Y"].nrows()
    n0 = data[0]["n"]
    B = acb_mat([[acb((n0 / d["n"]) ** t) for t in range(terms)] for d in data])
    BH = B.transpose()
    Bplus = solve(BH * B, BH)
    proj = B * Bplus
    proj = acb_mat([[acb(int(i == j)) - proj[i, j] for j in range(N)] for i in range(N)])
    pw = [(lam * acb(d["n"]).log()).exp() for d in data]
    R = acb_mat(m, m)
    F = []
    for k in range(m):
        Gk = acb_mat([[pw[i] * data[i]["Y"][l, k] for l in range(m)] for i in range(N)])
        R += Gk.conjugate().transpose() * (proj * Gk)
        C = Bplus * Gk
        F.append([mid(C[0, l]) for l in range(m)])
    F = acb_mat(F)
    Q = F.conjugate().transpose() * F
    vals, vec = solve(Q, R).eig(right=True, algorithm="approx")
    i = min(range(m), key=lambda j: float(vals[j].real.mid()))
    a = F * acb_mat([[mid(vec[l, i])] for l in range(m)])
    return [a[k, 0] for k in range(m)], abs(float(vals[i].real.mid())) ** 0.5 / N ** 0.5


def fit_modes(data, lam, orders):
    """all modes at once: Y(n) = sum_j n^-lambda_j sum_{t < orders[pair of j]} F_jt n^-t with general matrices F,
    by least squares on n^sigma Y.  Returns per mode the row of F_j0 (its leading right singular vector), the ratio of
    its second singular value to the first (0 for the law), its size against the first mode's, and the fit's relative
    residual.  No D_k"""
    ctx.prec = PREC
    N, m = len(data), data[0]["Y"].nrows()
    n0 = data[0]["n"]
    sigma = sum((x.real for x in lam), arb(0)) / len(lam)
    keys = [(j, t) for j in range(len(lam)) for t in range(orders[j // 2])]
    if len(keys) > N:
        return None
    ln = [(d["n"] / n0).log() for d in data]
    B = acb_mat([[mid(((acb(sigma) - lam[j] - t) * acb(x)).exp()) for j, t in keys] for x in ln])
    scale = [(acb(sigma) * acb(x)).exp() for x in ln]
    y = acb_mat([[mid(scale[i] * data[i]["Y"][l, k]) for l in range(m) for k in range(m)] for i in range(N)])
    BH = B.conjugate().transpose()
    C = solve(BH * B, BH * y)
    r = B * C - y
    norm = lambda X: sum((abs(X[i, j]) ** 2 for i in range(X.nrows()) for j in range(X.ncols())), arb(0))  # noqa: E731
    resid = float((norm(r) / norm(y)).mid()) ** 0.5
    out = []
    for j in range(len(lam)):
        u = keys.index((j, 0))
        F = acb_mat([[mid(C[u, l * m + k]) for k in range(m)] for l in range(m)])
        vals, vec = (F.conjugate().transpose() * F).eig(right=True, algorithm="approx")
        order = sorted(range(m), key=lambda i: -float(vals[i].real.mid()))
        top = max(float(vals[order[0]].real.mid()), 0.0)
        out.append(dict(row=[mid(vec[l, order[0]].conjugate()) for l in range(m)],
                        rank=(max(float(vals[order[1]].real.mid()), 0.0) / top) ** 0.5, size=top ** 0.5))
    return out, resid


def modulo(row, slower):
    """the part of the row orthogonal to the slower rows"""
    ctx.prec = PREC
    dot = lambda a, b: sum((x.conjugate() * y for x, y in zip(a, b)), acb(0))  # noqa: E731
    basis = []
    for b in [*slower, row]:
        v = list(b)
        for u in basis:
            c = dot(u, v)
            v = [mid(x - c * y) for x, y in zip(v, u)]
        size = dot(v, v).real.sqrt()
        basis.append([mid(x / size) for x in v])
    return basis[-1]


def planted(data, lam, V, A, second, left=0.0, h=1.0, seed=1128):
    """S = E n^-1 Q (1 + left L / n) n^-G (1 + R / n + second (R2 / n^2 + R3 / n^3)) K at the points' D with a known
    K = V A: the form of section 17, plus the left correction L.  Q and L are seeded random real in cos and sin, R
    mixes the modes by amounts relative to each mode's row.  With left, each mode's row is scaled to norm 1 (the same
    directions): otherwise L would put the largest row, 1e6 times the slow one, on top of the slow mode.  h < 1 makes
    the parts of the pairs in Y differ in size by h per pair, the slow one largest, with L in the field basis"""
    ctx.prec = PREC
    rng = random.Random(seed)
    m = A.nrows()
    gauss = lambda c: acb_mat([[acb(c * rng.gauss(0, 1)) for _ in range(m)] for _ in range(m)])  # noqa: E731
    K = V * A
    K = acb_mat([[(K[i, j] - K[m - 1 - i, j].conjugate()) / 2 for j in range(m)] for i in range(m)])
    sym = max(float(abs(K[i, j] - (V * A)[i, j]).mid()) for i in range(m) for j in range(m))
    sym /= max(float(abs(K[i, j]).mid()) for i in range(m) for j in range(m))
    one = acb_mat([[acb(int(i == j)) for j in range(m)] for i in range(m)])
    Vi = solve(V, one)
    T = acb_mat(m, m)                      # harmonics e^(i mu theta), mu ascending, to cos and sin
    for j in range(m // 2):
        lo, hi = m // 2 - 1 - j, m // 2 + j
        T[2 * j, lo], T[2 * j, hi], T[2 * j + 1, lo], T[2 * j + 1, hi] = 1, 1, -I, I
    Ti = solve(T, one)
    A_ = Vi * (K * I)
    norms = [sum((abs(A_[i, j]) ** 2 for j in range(m)), arb(0)).sqrt() for i in range(m)]

    if left:
        A_ = acb_mat([[mid(A_[i, j] / norms[i]) for j in range(m)] for i in range(m)])
        norms = [arb(1)] * m

    def mixing(c):
        R0 = Vi * (Ti * gauss(c) * T) * V
        return acb_mat([[mid(R0[i, j] * norms[i] / norms[j]) for j in range(m)] for i in range(m)])
    Q, R1, R2, R3 = gauss(1), mixing(3), mixing(30), mixing(300)
    L = gauss(3)
    B = acb_mat([[acb(h ** (i // 2)) if i == j else acb(0) for j in range(m)] for i in range(m)])
    out = []
    for d in data:
        N = acb_mat([[(-lam[i] * acb(d["n"]).log()).exp() if i == j else acb(0) for j in range(m)] for i in range(m)])
        inner = one + R1 * (1 / acb(d["n"])) + (R2 + R3 * (1 / acb(d["n"]))) * (second / acb(d["n"]) ** 2)
        Y = (one + L * (left / acb(d["n"]))) * Q * T * V * B * N * inner * A_
        big = max(float(abs(Y[i, j]).mid()) for i in range(m) for j in range(m))
        assert all(abs(float(Y[i, j].imag.mid())) < 1e-30 * big for i in range(m) for j in range(m)), "not real"
        out.append(dict(d, Y=acb_mat([[acb(Y[i, j].real.mid()) for j in range(m)] for i in range(m)])))
    return out, sym


def cmd_compare(M, blocks, folder, mutate, use_planted, second, left=0.0, h=1.0, say=print):
    """D_k's rows against the rows of the join's S: per window of points from the two-point transfer, and from the fit
    over all points.  mutate: 'second' D_k of the second zero (stokes_m<M>_second.json), 'lambda' the slow pair's
    real part up by 0.5.  second (planted): the size of the 1/n^2 term"""
    ctx.prec = PREC
    lam, V, A = load_rows(folder, M)
    data = load_blocks(blocks, M)
    if use_planted:
        data, sym = planted(data, lam, V, A, second, left, h)
        say(f"M = {M}: planted S at {len(data)} points; D_k differs from i times a real function by {sym:.1e}")
    lam_t, A_t = list(lam), A
    if mutate == "second":
        _, _, A_t = load_rows(folder, M, "_second")
    if mutate == "lambda":
        lam_t[0], lam_t[1] = lam_t[0] + acb("0.5"), lam_t[1] + acb("0.5")
    want = rows_of(A_t)
    sep = [d for d in data if d["gap"] >= GAP]
    names = ["slow", "second", "third"]
    res = dict(M=M, mutate=mutate, planted=use_planted, second=second if use_planted else None, left=left, h=h,
               D=[d["D"] for d in sep], not_separated=[d["D"] for d in data if d["gap"] < GAP], pairs=[])
    failed = []
    npairs = len(lam) // 2
    joint = {}
    for dmin in (0, 50, 80):
        pts = [d for d in sep if d["D"] >= dmin]
        for orders in ([1] * npairs, [2] * npairs, [3] + [2] * (npairs - 1), [3] * npairs, [2] + [1] * (npairs - 1)):
            fit = fit_modes(pts, lam_t, orders)
            if fit is None:
                continue
            modes_, resid = fit
            key = f"D>={dmin} terms={','.join(map(str, orders))}"
            joint[key] = dict(points=len(pts), free=len(pts) - 2 * sum(orders), residual=resid,
                              sine=[sine(want[2 * k], modes_[2 * k]["row"]) for k in range(npairs)],
                              rank=[modes_[2 * k]["rank"] for k in range(npairs)],
                              size=[modes_[2 * k]["size"] / modes_[0]["size"] for k in range(npairs)])
    res["joint"] = joint
    say(f"M = {M}, all modes fitted at once (per pair: sine of F_0's row to D_k's, second/first singular value, size "
        "against the slow pair)")
    for key, v in joint.items():
        say(f"  {key}: {v['points']} points, {v['free']} more than unknowns, residual {v['residual']:.1e}; " +
            "; ".join(f"{names[k]} {v['sine'][k]:.2e} / {v['rank'][k]:.1e} / {v['size'][k]:.1e}" for k in range(npairs)))
    for pair in range(len(lam) // 2):
        i = 2 * pair
        out = dict(name=names[pair], im=float(lam[i].imag.mid()), windows=[])
        say(f"M = {M}, {names[pair]} pair (Im lambda {out['im']:.3f}): two-point transfer, windows with phase "
            f"separation at least {SEP}")
        before = None
        for a, b, s_ in windows(lam, sep, pair):
            rows, sines, exps = transfer_rows(sep[a], sep[b], A_t)
            nm = float((sep[a]["n"] * sep[b]["n"]).sqrt().mid())
            now = (mid(acb(sep[a]["n"] * sep[b]["n"]).sqrt().real), rows[i])
            ext = sine(want[i], extrapolate(before, now)) if before else None
            before = now
            x = max(sines[i], sines[i + 1])
            mod = sine(modulo(rows[i], want[:i]), modulo(want[i], want[:i])) if i else None
            out["windows"].append(dict(D1=sep[a]["D"], D2=sep[b]["D"], separation=s_, sine=x, sine_n=x * nm,
                                       modulo=mod, modulo_n=None if mod is None else mod * nm, extrapolated=ext,
                                       exponent=[float(exps[i].real.mid()), float(exps[i].imag.mid())]))
            say(f"  D {sep[a]['D']:g} -> {sep[b]['D']:g} (separation {s_:.2f}): row sine {x:.3e}, sine x n "
                f"{x * nm:.2f}, " + (f"modulo slower {mod:.3e} (x n {mod * nm:.2f}), " if i else "")
                + f"exponent {float(exps[i].real.mid()):.3f}{float(exps[i].imag.mid()):+.3f}i"
                + (f"; with the window before, to 1/n = 0: {ext:.3e}" if before and ext is not None else ""))
        fits = {}
        for dmin, terms in ((DMIN, TERMS), (50, TERMS), (120, TERMS), (DMIN, 2), (DMIN, 4)):
            pts = [d for d in sep if d["D"] >= dmin]
            if len(pts) <= len(lam) + terms - 2 or len(pts) < terms + 2:
                continue
            row, resid = fit_row(pts, lam_t[i], terms)
            fits[f"D>={dmin} terms={terms}"] = dict(sine=sine(want[i], row), residual=resid, points=len(pts))
        out["fits"] = fits
        for k, v in fits.items():
            say(f"  fit of the row over {v['points']} points, {k}: sine to D_k's row {v['sine']:.3e}, relative "
                f"residual {v['residual']:.1e}")
        main_ = fits[f"D>={DMIN} terms={TERMS}"]
        last = out["windows"][-4:]
        xn = [w["sine_n"] for w in last]
        decays = bool(last and last[-1]["sine"] < 0.05 and max(xn) < 2 * min(xn))
        bar = PLANTED_BAR if use_planted else FIT_BAR
        fit_ok = bool(main_["sine"] < bar)
        say(f"  {names[pair]} pair: fitted row within {bar:g}: {fit_ok}; sine x n of the last {len(last)} windows "
            + (f"{min(xn):.2f} to {max(xn):.2f}" if xn else "none") + f", like 1/n (ratio under 2): {decays}")
        out.update(fit_ok=fit_ok, decays=decays)
        if i and last:
            xm = [w["modulo_n"] for w in last]
            out["modulo_decays"] = bool(last[-1]["modulo"] < 0.05 and max(xm) < 2 * min(xm))
            say(f"  {names[pair]} pair modulo the slower: last window {last[-1]['modulo']:.3e}, sine x n of the last "
                f"{len(last)} windows {min(xm):.2f} to {max(xm):.2f}, like 1/n (ratio under 2): {out['modulo_decays']}")
        res["pairs"].append(out)
        if not (fit_ok and decays):
            failed.append(f"{names[pair]} pair")
    say(f"M = {M}: " + ("every pair passes" if not failed else "MISS " + ", ".join(failed)))
    tag = "planted" if use_planted else "compare"
    tag += f"_m{M}" + (f"_{mutate}" if mutate else "") + (f"_second{second:g}" if use_planted and second else "")
    tag += f"_left{left:g}" if use_planted and left else ""
    tag += f"_h{h:g}" if use_planted and h != 1 else ""
    with open(os.path.join(folder, tag + ".json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res, failed


def cmd_rows(Ms, mutate, csv, folder, at):
    bad = 0
    table = []
    for M in Ms:
        pstr = SECOND[M] if at == "second" else stored_zero(M)
        print(f"M = {M}{f' [at the second zero]' if at else ''}{f' [mutated: {mutate}]' if mutate else ''}", flush=True)
        if at == "second":
            pstr, _ = refine(M, pstr, xi1=SECOND_XI1)
        p, steps = refine(M, pstr)
        print(f"  Newton steps from the stored zero " + ", ".join(f"{x:.1e}" for x in steps), flush=True)
        rows, md, info = stokes(M, p, mutate=mutate)
        names = ["slow", "second", "third"]
        worst = 0.0
        for k, (lam, _) in enumerate(md):
            ref = rows_of(rows[XI1[0]])[k]
            sines = [sine(ref, rows_of(rows[x])[k]) for x in XI1[1:]]
            worst = max(worst, *sines)
            size = float(sum((abs(x) ** 2 for x in ref), arb(0)).sqrt().mid())
            print(f"  row {names[k // 2]} {float(lam.imag.mid()):+.3f}: |row| {size:.3e}, sine against xi1 {XI1[0]} "
                  + ", ".join(f"at {x} {s:.1e}" for x, s in zip(XI1[1:], sines)), flush=True)
            unit = [ref[j] for j in range(len(ref))]
            big = max(unit, key=lambda x: float(abs(x).mid()))
            table.append([M, f"{float(lam.real.mid()):.12f}", f"{float(lam.imag.mid()):.12f}", f"{size:.6e}"]
                         + [f"{s:.1e}" for s in sines]
                         + [f"{float((x / big).real.mid()):.12f} {float((x / big).imag.mid()):.12f}" for x in unit]
                         + [""] * (6 - len(unit)))
        res = max(x["residual"] for x in info)
        print(f"  largest sine between radii {worst:.1e}; agreement to {AGREE:.0e}: {worst < AGREE}; fast "
              f"solutions' residual {res:.1e}, limit {RESIDUAL:.0e}: {res < RESIDUAL}", flush=True)
        bad += not (worst < AGREE and res < RESIDUAL)
        if folder and not mutate:
            with open(os.path.join(folder, f"stokes_m{M}{'_second' if at else ''}.json"), "w") as fh:
                json.dump(dict(M=M, p=[x.str(60, radius=False) for x in p],
                               xi1={x: [[[c.real.str(50, radius=False), c.imag.str(50, radius=False)] for c in r]
                                        for r in rows_of(rows[x])] for x in XI1},
                               lam=[[l.real.str(50, radius=False), l.imag.str(50, radius=False)] for l, _ in md],
                               V=[[[v[mu].real.str(50, radius=False), v[mu].imag.str(50, radius=False)]
                                   for mu in sorted(v)] for _, v in md]), fh, indent=1)
    if csv and not mutate and not at:
        with open(os.path.join(HERE, "stokes_mp.csv"), "w") as fh:
            fh.write("M,re_lambda,im_lambda,row_norm,sine_xi1_0.25,sine_xi1_0.3,"
                     + ",".join(f"col{j}" for j in range(6)) + "\n")
            for r in table:
                fh.write(",".join(map(str, r)) + "\n")
    return int(bad > 0)


def main(argv):
    flags = dict(a[2:].split("=", 1) if "=" in a else (a[2:], True) for a in argv if a.startswith("--"))
    words = [a for a in argv if not a.startswith("--")]
    if words == ["double"] and "json" in flags:
        return cmd_double(flags["json"], flags.get("mutate"))
    if len(words) == 2 and words[0] == "compare" and "blocks" in flags and "json" in flags:
        _, failed = cmd_compare(int(words[1]), flags["blocks"], flags["json"], flags.get("mutate"),
                                "planted" in flags, float(flags.get("second", 0)), float(flags.get("left", 0)),
                                float(flags.get("h", 1)))
        return int(bool(failed))
    if not words or words[0] != "rows" or len(words) < 2:
        print(__doc__)
        return 2
    return cmd_rows([int(x) for x in words[1:]], flags.get("mutate"), "csv" in flags, flags.get("json"), flags.get("at"))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
