#!/usr/bin/env python3
"""Second reader of B7(3) (proof/B7_M3_review.md, #364): chi by a forward variational solve, and the implicit function step.

Shares with b7_M3.py nothing but python-flint and stored records (A(3)'s box record, the label-flow and H2 records of
j1_close_M3, B7's adjoint record for comparison). No validated_int, b7_adjoint, la or b7_M3. Scalars are float64 and A(3)'s
intervals arb: a numerical check, not a certificate. Needs python-flint 0.9.0; no 80-bit longdouble. Paths below are from solver/proof;
RAW is a task folder of the raw-data repository.

    chi     --box=data/A_M_box_M3_1e-10.json --M=3 --xil=0.0924662100445346467537528857218 --N=60 --tol=1e-85 --out=RAW/chi.json
            y+(0.3) from the box record's centre set, back to xi_L by a Picard-Taylor series method (acb_series, 300 bits, own right-hand
            side and tangent field), then Phi(xi_L -> 0.3) along y+ (variational equation forward): chi_nu^T = e_{D_nu}^T Phi. Error:
            the spread between two (N, tol); (40, 1e-40) is off by 3e-8, (40, 1e-60) by 1e-15
    corners --box=... --chirec=b7_M3_adj_M3_0.00855.json    chi at complex corners of Lemma P's polydisc against the record's balls
    ell/b7  b7 --M=3 --box=data/A_M_box_M3_1e-10.json --flow=j1_close_M3_flow_0.00855.json --eps=j1_close_M3_eps.json
               --vref=RAW/kframe_V_ref_M3.json --chi=RAW/chi.json --chirec=b7_M3_adj_M3_0.00855.json --path=b7_M3_path_far.json
               --rho=flow|tot|exact [--sigma=ball] [--notail] [--L=a,b] [--lnce=x] [--kappa=k] [--lo=60 --hi=140 --step=0.05] [--out=f.json]
            Krawczyk and degree tests of the step in R^4 (B7_M3_review.md 1). --rho=flow: the row sums of the flow-only R~ as B7_M3.py
            takes them; tot: with the Groenwall tail; exact: (1 - mu) sigma, sigma the inverse norm of (I + tM_f)_+ on antisymmetric labels
    planted M = 1 chain C: planted --point=lemma6_path_point.json --abox=lemma6_path_box_1e-9.json --adj=b1_ustar_C_b7_adjoint.json
               --label=b1_ustar_C_labelchain.json --jump=b1_ustar_C_jump_Kf.json --ce_deriv=b1_ustar_C_jump_box.json --ref=b1_ustar_C_ift.json
               --box=b7_box.json      the same assembly at M = 1 against b1_ustar_C_ift.json (ln n0 64.8)
    bridge  --box=... --M=3 --t0=0.0058 --path=j1_close_M3_path.json --ustar=0.00855     homogeneous label-frame growth from t0 to u*:
            a lower estimate of C_E of a chain whose last path target is t0
Mutations (exit 1 = caught; 3 = not caught): b7 --mutate=row3 (chi's last row := first), JD (A's centre shifted 5e-11), E (E~ x 1e6 at the
threshold), tail (eps_L x 10); planted --mutate=JD|E.
"""
import json
import math
import os
import sys
import time

from flint import acb, acb_mat, acb_series, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
PREC = 300
ctx.prec = PREC
I_ = acb(0, 1)
HALF = acb(arb(1) / 2)


def layout(M):
    odd = [m for m in range(-M, M + 1) if m % 2]
    even = list(range(-(M + 1), M + 2, 2))
    return odd, even


def parse_mid(s):
    """'[m +/- r]' or 'm' -> the midpoint as an arb with no radius"""
    s = s.strip().strip("[]")
    if "+/-" in s:
        s = s.split("+/-")[0]
    return arb(s.strip())


def parse_c(pair):
    return acb(parse_mid(pair[0]), parse_mid(pair[1]))


# ----------------------------------------------------------------------------------------------------------------------
# tangent-linear arithmetic on series: a value series and a sparse dict of derivative series (one per unknown)
# ----------------------------------------------------------------------------------------------------------------------
class Dl:
    __slots__ = ("a", "d")

    def __init__(self, a, d=None):
        self.a = a
        self.d = d if d is not None else {}

    def __add__(self, o):
        if isinstance(o, Dl):
            d = dict(self.d)
            for k, v in o.d.items():
                d[k] = d[k] + v if k in d else v
            return Dl(self.a + o.a, d)
        return Dl(self.a + o, dict(self.d))

    __radd__ = __add__

    def __neg__(self):
        return Dl(-self.a, {k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o if isinstance(o, Dl) else -o)

    def __mul__(self, o):
        if isinstance(o, Dl):
            d = {k: self.a * v for k, v in o.d.items()}
            for k, v in self.d.items():
                d[k] = d[k] + v * o.a if k in d else v * o.a
            return Dl(self.a * o.a, d)
        return Dl(self.a * o, {k: v * o for k, v in self.d.items()})

    __rmul__ = __mul__


def conv(X, Y, keep):
    out = {}
    for t in keep:
        acc = None
        for a, xa in X.items():
            b = t - a
            if b in Y:
                p = xa * Y[b]
                acc = p if acc is None else acc + p
        out[t] = acc
    return out


def field(yv, xi, ixi, ixi2, w, odd, even):
    """f(xi, y) with y = (D on odd, S on odd, C on even): the inner secant system, every product projected on its result's
    harmonics. Derived from the system of proof/A_certify.md section 2 as the M = 1 check of b7_adjoint.py writes it;
    the projection sets are the odd harmonics |m| <= M and the even ones |nu| <= M + 1."""
    no, ne = len(odd), len(even)
    D = {m: yv[i] for i, m in enumerate(odd)}
    S = {m: yv[no + i] for i, m in enumerate(odd)}
    C = {n: yv[2 * no + i] for i, n in enumerate(even)}
    CS = conv(C, S, odd)
    dD = {m: (CS[m] - (I_ * m * w) * xi * D[m]) * ixi2 for m in odd}
    E = {n: v * HALF for n, v in conv(D, D, even).items()}
    cE = conv(C, E, even)
    xdD = {m: xi * dD[m] for m in odd}
    a, b, c = conv(C, xdD, odd), conv(cE, D, odd), conv(C, D, odd)
    r2 = {m: a[m] + b[m] - c[m] for m in odd}
    dS = {m: (r2[m] - (I_ * m * w) * xi * S[m]) * ixi2 for m in odd}
    dC = {n: cE[n] * ixi for n in even}
    return [dD[m] for m in odd] + [dS[m] for m in odd] + [dC[n] for n in even]


def taylor(y0, xi0, h, w, odd, even, N, with_J=False):
    """Picard iteration for y(xi0 + tau) as an order-N series; returns (series list, J coefficients or None). The caller tests h"""
    n = len(y0)
    ctx.cap = N + 1
    xi = acb_series([xi0, 1])
    ixi = xi.inv()
    ixi2 = ixi * ixi
    ys = [acb_series([c]) for c in y0]
    for it in range(1, N + 1):
        ctx.cap = it + 1
        f = field(ys, xi, ixi, ixi2, w, odd, even)
        ys = [acb_series([y0[i]]) + f[i].integral() for i in range(n)]
    ctx.cap = N + 1
    J = None
    if with_J:
        yd = [Dl(ys[i], {i: acb_series([1])}) for i in range(n)]
        f = field(yd, xi, ixi, ixi2, w, odd, even)
        J = [[(f[i].d[j].coeffs() if j in f[i].d else []) for j in range(n)] for i in range(n)]
    return ys, J


def tail_size(ys, h, N, k=4):
    """relative size of the last k kept terms of the series at tau = h"""
    sc = max(float(abs(c[0]).mid()) for c in (s.coeffs() for s in ys) if c)
    sc = max(sc, 1.0)
    worst = 0.0
    ha = abs(h)
    for s in ys:
        cs = s.coeffs()
        for j in range(max(0, len(cs) - k), len(cs)):
            v = float(abs(cs[j]).mid()) * ha ** j
            worst = max(worst, v)
    return worst / sc


def eval_series(ys, h):
    return [sum((c * h ** j for j, c in enumerate(s.coeffs())), acb(0)) for s in ys]


def mid_acb(z):
    return acb(z.real.mid(), z.imag.mid())


def midvec(v):
    return [mid_acb(z) for z in v]


def solve_back(y03, w, odd, even, xi_from, xi_to, N, tol, hmax):
    """backward run; returns nodes [(xi_k, y_k, h_k)] with h_k < 0 the step from node k to k+1"""
    nodes = []
    xi, y = acb(xi_from), midvec(y03)
    h = -hmax
    target = acb(xi_to)
    while True:
        rem = target - xi
        if float(abs(rem).mid()) < 1e-70:
            break
        hh = h
        while True:
            hc = hh if abs(hh) < float(abs(rem).mid()) else float(rem.real.mid())
            ys, _ = taylor(y, xi, hc, w, odd, even, N)
            if tail_size(ys, hc, N) < tol:
                break
            hh = hh * 0.7
        nodes.append((xi, y, hc))
        y = midvec(eval_series(ys, acb(arb(hc))))
        xi = xi + acb(arb(hc))
        h = min(hc * 1.25, -1e-6) if hc < 0 else hc
        h = -min(abs(h), hmax)
        if abs(hc) >= float(abs(rem).mid()) - 1e-60:
            break
    nodes.append((xi, y, 0.0))
    return nodes


def forward_phi(nodes, w, odd, even, N):
    """Phi(xi_L -> 0.3): ordered product of the step transfer matrices of the variational equation along y+ (Taylor series
    about the left node of each step, steps taken forward)"""
    n = len(nodes[0][1])
    Phi = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    for k in range(len(nodes) - 2, -1, -1):
        xi_l, y_l = nodes[k + 1][0], nodes[k + 1][1]
        hk = -nodes[k][2]                                                  # positive step to node k
        ys, J = taylor(y_l, xi_l, hk, w, odd, even, N, with_J=True)
        Jk = []
        for kk in range(N + 1):
            Jk.append(acb_mat([[ (J[i][j][kk] if kk < len(J[i][j]) else acb(0)) for j in range(n)] for i in range(n)]))
        Pm = [acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])]
        for m in range(N):
            acc = Jk[0] * Pm[m]
            for kk in range(1, m + 1):
                acc = acc + Jk[kk] * Pm[m - kk]
            Pm.append(acc * (acb(1) / (m + 1)))
        hv = acb(arb(hk))
        step = Pm[N]
        for m in range(N - 1, -1, -1):
            step = step * hv + Pm[m]
        Phi = step * Phi
    return Phi


def cmd_chi():
    M = int(OPTS.get("M", "3"))
    odd, even = layout(M)
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    bx = json.load(open(OPTS["box"]))
    cset = bx["sets"]["c"] if "sets" in bx else bx["yX_xi1"]
    y03 = [parse_c(p) for p in cset[:nd]]
    if "sets" in bx:
        wf = arb(bx["p"][1])
    else:
        wf = arb(bx["wf"])
    W0 = 2 * arb.pi() / arb("1.64389375")
    w = acb(W0 * wf)
    xil = acb(arb(OPTS["xil"]))
    N = int(OPTS.get("N", "40"))
    tol = float(OPTS.get("tol", "1e-45"))
    t0 = time.time()
    nodes = solve_back(y03, w, odd, even, acb(arb("0.3")), xil, N, tol, 0.05)
    t1 = time.time()
    Phi = forward_phi(nodes, w, odd, even, N)
    rows = [odd.index(nu) for nu in range(1, M + 1, 2)]
    chi = [[Phi[r, j] for j in range(nd)] for r in rows]
    if MUT == "row3":
        chi[-1] = chi[0]
    res = dict(M=M, xil=OPTS["xil"], steps=len(nodes) - 1, N=N, tol=tol, sec_back=t1 - t0, sec_fwd=time.time() - t1,
               order=[f"D{m:+d}" for m in odd] + [f"S{m:+d}" for m in odd] + [f"C{n:+d}" for n in even],
               y_xiL=[[z.real.mid().str(40), z.imag.mid().str(40)] for z in nodes[-1][1]],
               chi=[[[z.real.mid().str(40), z.imag.mid().str(40)] for z in row] for row in chi], mutate=MUT)
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"), indent=1)
    print(f"M = {M}: {res['steps']} steps back, N = {N}, tol {tol:g}; back {res['sec_back']:.0f} s, forward {res['sec_fwd']:.0f} s")
    for i, row in enumerate(chi):
        big = max(range(nd), key=lambda j: float(abs(row[j]).mid()))
        print(f"   chi_{2 * i + 1}: largest entry {res['order'][big]} = {row[big].real.mid().str(12)} + i {row[big].imag.mid().str(12)}")
    return 0


# ----------------------------------------------------------------------------------------------------------------------
# the label frame: G = Ct0 - (3/2 + i a w), its eigenframe, l~0, and the k-frame matrix I + V R~ V^-1
# ----------------------------------------------------------------------------------------------------------------------
def profile(p, M, odd):
    """P0_m = 2 F^_m for F = A sin th + sum_{nu>=3} (B_nu sin nu th + C_nu cos nu th), the start values of D = xi P"""
    P0 = {1: I_ * (-1) * acb(arb(p[0])), -1: I_ * acb(arb(p[0]))}
    for i, nu in enumerate(range(3, M + 1, 2)):
        B, Cc = acb(arb(p[2 + 2 * i])), acb(arb(p[3 + 2 * i]))
        P0[nu] = -I_ * B + Cc
        P0[-nu] = I_ * B + Cc
    return P0


def generator(p, M, w):
    odd, even = layout(M)
    P0 = profile(p, M, odd)
    E = conv({a: x for a, x in P0.items()}, P0, even)
    Ct0 = {n: (E[n] / 4 if E[n] is not None else acb(0)) for n in even}
    no = len(odd)
    G = acb_mat(no, no)
    for i, a in enumerate(odd):
        for j, b in enumerate(odd):
            G[i, j] = Ct0.get(a - b, acb(0)) - ((acb(3) / 2 + I_ * a * w) if a == b else acb(0))
    return G


def eigenframe(G):
    no = G.nrows()
    E, R = G.eig(right=True, algorithm="rump")
    order = sorted(range(no), key=lambda j: -float(E[j].real.mid()))
    lam = [E[j] for j in order]
    cols = [[R[r, j] for r in range(no)] for j in order]
    sc = [1 / arb(sum((abs(c) ** 2 for c in col), arb(0))).sqrt() for col in cols]
    V = acb_mat([[cols[j][r] * sc[j] for j in range(no)] for r in range(no)])
    return lam, V


def absmat(Mx):
    return [[float(abs(Mx[i, j]).mid()) for j in range(Mx.ncols())] for i in range(Mx.nrows())]


def kframe(V, IRmid):
    """M = V R~ V^-1 from the stored mid of I + R~ (S~ frame) and V of the same column phases"""
    no = V.nrows()
    R = acb_mat([[acb(arb(IRmid[i][j][0]), arb(IRmid[i][j][1])) - (1 if i == j else 0) for j in range(no)] for i in range(no)])
    return V * R * V.inv()


def cmd_ell():
    M = int(OPTS.get("M", "3"))
    odd, even = layout(M)
    no = len(odd)
    bx = json.load(open(OPTS["box"]))
    p = bx["p"]
    chi = json.load(open(OPTS["chi"]))
    wf = arb(p[1])
    w = acb(2 * arb.pi() / arb("1.64389375") * wf)
    G = generator(p, M, w)
    lam, V = eigenframe(G)
    flow = json.load(open(OPTS["flow"]))
    ustar = arb(OPTS["ustar"])
    print("eigenvalues mine: " + ", ".join(f"{float(l.real.mid()):.7f}{float(l.imag.mid()):+.7f}i" for l in lam))
    print("eigenvalues flow record: " + ", ".join(f"{float(parse_mid(l[0])):.7f}{float(parse_mid(l[1])):+.7f}i" for l in flow["lam"]))
    nV = max(sum(float(abs(V[i, j]).mid()) for j in range(no)) for i in range(no))
    nVi = max(sum(float(abs(V.inv()[i, j]).mid()) for j in range(no)) for i in range(no))
    print(f"||V||_inf = {nV:.4f}, ||V^-1||_inf = {nVi:.4f} (record: 1.3991, 1.6602)")
    # the inner solution at xi_L: C_{a-b}
    y = [acb(arb(z[0].split("+/-")[0].strip("[ ")), arb(z[1].split("+/-")[0].strip("[ "))) for z in chi["y_xiL"]]
    Cn = {n: y[2 * no + i] for i, n in enumerate(even)}
    Cm = acb_mat([[Cn.get(a - b, acb(0)) for b in odd] for a in odd])
    Ci = Cm.inv()
    u = ustar
    ef = (-1 / (2 * u)).exp()
    upl = acb_mat([[(lam[j] * u.log()).exp() if i == j else acb(0) for j in range(no)] for i in range(no)])
    IR = flow["IR_mid"]
    Mk = kframe(V, IR)
    A = absmat(Mk)
    print("k-frame M = V R~ V^-1 (flow part): abs rows")
    for i, a in enumerate(odd):
        print(f"   row {a:+d}: " + "  ".join(f"{x:.4f}" for x in A[i]) + f"   sum {sum(A[i]):.4f}")
    sym = max(float(abs(Mk[no - 1 - i, no - 1 - j] - Mk[i, j].conjugate()).mid()) for i in range(no) for j in range(no))
    print(f"reality symmetry M[-a,-b] = conj M[a,b]: worst violation {sym:.2e} (entries up to {max(max(r) for r in A):.3f})")
    out = {}
    for r, nu in enumerate(range(1, M + 1, 2)):
        chiS = acb_mat([[acb(arb(chi["chi"][r][no + a][0].split("+/-")[0].strip("[ ")), arb(chi["chi"][r][no + a][1].split("+/-")[0].strip("[ ")))
                         for a in range(no)]])
        l0 = chiS * Ci * V * upl * acb(u * ef)
        n1 = sum(float(abs(l0[0, j]).mid()) for j in range(no))
        print(f"   nu = {nu}: |l~0|_1 = {n1:.4e}; entries " + ", ".join(f"{float(abs(l0[0, j]).mid()):.3e}" for j in range(no)))
        out[nu] = dict(l0_abs=[float(abs(l0[0, j]).mid()) for j in range(no)], l0_1=n1)
    if "out" in OPTS:
        json.dump(dict(lam=[[l.real.mid().str(15), l.imag.mid().str(15)] for l in lam], nV=nV, nVi=nVi, kframe_abs=A, sym=sym, ell0=out),
                  open(OPTS["out"], "w"), indent=1)
    return 0


# ----------------------------------------------------------------------------------------------------------------------
# the implicit function step: Krawczyk and degree, m = M + 1 real parameters, written from proof/B7_M3_review.md section 1
# ----------------------------------------------------------------------------------------------------------------------
from flint import arb_mat


def ball_of(s):
    """'[m +/- r]' -> arb(m, r) (the stored enclosure)"""
    s = s.strip().strip("[]")
    if "+/-" in s:
        m, r = s.split("+/-")
        m = m.strip()
        return arb(arb(m).mid(), arb(r.strip()).upper()) if m else arb(0, arb(r.strip()).upper())
    return arb(s)


def exact_hex(x):
    return arb(float.fromhex(x))


def theoremA_M3(path):
    """J_D(x^) (4 real) and the interval matrix dJ_D/dx over the run's box, and the tilt, from the A(3) box record: only the
    stored final Lohner sets are read (c + Q q, cV + QV qV) and the jump functionals J_nu = D_nu - conj D_-nu applied"""
    ctx.prec = 256
    bx = json.load(open(path))
    M = bx["M"]
    odd, even = layout(M)
    nd = 2 * len(odd) + len(even)
    n = nd + 1
    m = M + 1
    S = bx["sets"]
    z = [ball_of(v[0]) for v in S["c"]] + [ball_of(v[1]) for v in S["c"]]
    Q = arb_mat([[exact_hex(x) for x in row] for row in S["Q"]])
    q = arb_mat([[ball_of(x)] for x in S["q"]])
    cz = arb_mat([[x] for x in z])
    st = cz + Q * q                                           # the state over the box at the centre of p
    cV = arb_mat([[ball_of(S["cV"][i][j][0]) for j in range(m)] for i in range(n)] + [[ball_of(S["cV"][i][j][1]) for j in range(m)] for i in range(n)])
    QV = arb_mat([[exact_hex(x) for x in row] for row in S["QV"]])
    qV = arb_mat([[ball_of(x) for x in row] for row in S["qV"]])
    V = cV + QV * qV
    ell = arb_mat(2 * (m - 0) // 1 * 0 + m, 2 * n)
    ell = arb_mat(m, 2 * n)
    r = 0
    for nu in range(1, M + 1, 2):
        ip, im = odd.index(nu), odd.index(-nu)
        ell[r, ip], ell[r, im] = 1, -1                       # Re J_nu = Re D_nu - Re D_-nu
        ell[r + 1, n + ip], ell[r + 1, n + im] = 1, 1        # Im J_nu = Im D_nu + Im D_-nu
        r += 2
    # Y from the midpoints of ell cV, then Y ell is applied to the Lohner sets before the interval products (the leakage of the
    # inner block cancels in the point matrix; applying Y to an already enclosed matrix loses it)
    mid = arb_mat([[(ell * cV)[i, j].mid() for j in range(m)] for i in range(m)])
    Y = mid.inv()
    Yl = Y * ell
    YJD = Yl * cz + (Yl * Q) * q
    wv = [float(arb(bx["h"]).mid())] * 2 + [float(arb(bx["w"][(i // 2) % len(bx["w"])]).mid()) for i in range(M - 1)]
    YJ = Yl * cV + (Yl * QV) * qV
    # scaled coordinates xi = x / w: the preconditioner D^-1 Y, the matrix D^-1 (Y J) D, the vector D^-1 Y J_D
    YJs = arb_mat([[YJ[i, j] * wv[j] / wv[i] for j in range(m)] for i in range(m)])
    Y = arb_mat([[Y[i, j] / wv[i] for j in range(m)] for i in range(m)])
    YJD = arb_mat([[YJD[i, 0] / wv[i]] for i in range(m)])
    JD = ell * st
    JX = ell * V
    Cm = [[ball_of(x) for x in row] for row in bx["C"]]
    w = [float(arb(bx["h"]).mid())] * 2 + [float(arb(bx["w"][(i // 2) % len(bx["w"])]).mid()) for i in range(M - 1)]
    return dict(m=m, JD=[JD[i, 0] for i in range(m)], JX=JX, w=w, C=Cm, p=bx["p"], Y=Y, YJD=[YJD[i, 0] for i in range(m)], YJs=YJs)


def theoremA_M1(point, box):
    ctx.prec = 256
    pt, bx = json.load(open(point)), json.load(open(box))

    def cz(p):
        return acb(ball_of(p[0]), ball_of(p[1]))
    JD = cz(pt["Dp1"]) - cz(pt["Dm1"]).conjugate()
    dJ = [cz(bx["dDp1"][k]) - cz(bx["dDm1"][k]).conjugate() for k in range(2)]
    JX = arb_mat([[dJ[0].real, dJ[1].real], [dJ[0].imag, dJ[1].imag]])
    h = float(arb(bx["h"]).mid())
    JXs = arb_mat([[JX[i, j] * h for j in range(2)] for i in range(2)])
    Y = arb_mat([[JXs[i, j].mid() for j in range(2)] for i in range(2)]).inv()
    YJD = Y * arb_mat([[JD.real], [JD.imag]])
    return dict(m=2, JD=[JD.real, JD.imag], JX=JX, w=[h, h], C=[], p=[pt["A"], pt["wf"]], Y=Y, YJD=[YJD[0, 0], YJD[1, 0]], YJs=Y * JXs)


def mag(x):
    return arb(abs(x).upper())


def krawczyk(ta, Qb, dQs, shift=None):
    """K(B) in int B for F = J_D + Q on the unit box (scaled coordinates xi = x / w). Y is the preconditioner of the data; YJD = Y J_D(x^),
    YJs = Y dJ_D/d xi (interval matrices enclosed with the preconditioner applied first). Qb[i] bounds |Q_i| on B, dQs[i][j] bounds |dQ_i/d xi_j|
    on B. Row i: |YJD_i| + sum_k |Y_ik| Qb_k + sum_j (mag(delta_ij - YJs_ij) + sum_k |Y_ik| dQs_kj) < 1 gives K(B) in int B"""
    m = ta["m"]
    Y, YJD, YJs = ta["Y"], ta["YJD"], ta["YJs"]
    worst = None
    ok = True
    for i in range(m):
        yj = mag(YJD[i] + (sum((Y[i, k] * shift[k] for k in range(m)), arb(0)) if shift else 0))
        s = yj + sum((mag(Y[i, k]) * Qb[k] for k in range(m)), arb(0))
        for j in range(m):
            s = s + mag((1 if i == j else 0) - YJs[i, j]) + sum((mag(Y[i, k]) * dQs[k][j] for k in range(m)), arb(0))
        marg = 1 - s
        if not marg > 0:
            ok = False
        worst = marg if worst is None or marg < worst else worst
    return ok, float(worst.mid())


def inv_norm_inf(ta):
    """||M^-1||_inf <= ||Y||_inf / (1 - ||I - Y M||_inf) for every M in the interval matrix (scaled coordinates)"""
    m = ta["m"]
    Y, YJs = ta["Y"], ta["YJs"]
    nY = max(sum((mag(Y[i, k]) for k in range(m)), arb(0)) for i in range(m))
    E = max(sum((mag((1 if i == j else 0) - YJs[i, j]) for j in range(m)), arb(0)) for i in range(m))
    if not E < 1:
        return None, nY, E
    return nY / (1 - E), nY, E


def boundary_min(ta, shift=None):
    """lower bound of max_i |J_D,i| on the boundary of the unit box: on the face |xi_j| = 1 the j-th entry of Y J is at least
    1 - |(Y J(0))_j| - sum_k mag((Y JXs - I)_jk) =: v_j, and |J|_inf >= |(Y J)_j| / ||Y_j||_1 (row j of Y); the minimum over j"""
    m = ta["m"]
    Y, YJD, YJs = ta["Y"], ta["YJD"], ta["YJs"]
    best = None
    for j in range(m):
        yj = mag(YJD[j] + (sum((Y[j, k] * shift[k] for k in range(m)), arb(0)) if shift else 0))
        e = sum((mag((1 if j == k else 0) - YJs[j, k]) for k in range(m)), arb(0))
        v = (1 - yj - e) / sum((mag(Y[j, k]) for k in range(m)), arb(0))
        best = v if best is None or v < best else best
    return best, None, None


def boundary_min_sub(ta, nsub=40):
    """m = 2 only: lower bound of |J_D| (the complex modulus) on the boundary of the box, J_D(x) in J_D(x^) + J(X) x, each side cut in nsub
    segments; |J_D| >= sqrt(lower|Re|^2 + lower|Im|^2) on a segment"""
    h = arb(ta["w"][0])
    JD, JX = ta["JD"], ta["JX"]
    best = None
    for side in (0, 1):
        for sgn in (-1, 1):
            for k in range(nsub):
                t = -h + 2 * h * arb(k) / nsub
                seg = arb((t + h / nsub).mid(), (h / nsub).upper())
                dp = [None, None]
                dp[side] = sgn * h
                dp[1 - side] = seg
                re = JD[0] + JX[0, 0] * dp[0] + JX[0, 1] * dp[1]
                im = JD[1] + JX[1, 0] * dp[0] + JX[1, 1] * dp[1]
                v = arb((arb(abs(re).lower()) ** 2 + arb(abs(im).lower()) ** 2).sqrt().lower())
                best = v if best is None or v < best else best
    return best


def assemble(ta, lab, lnn, mut=None):
    """one ln n: (Krawczyk ok, its worst margin, degree ok, ratio lhs / rhs, m_bd). Constants of `lab`: L[nu] rows of the bound of l~ on the
    box, Lc[nu] on the label-free polydisc (Lemma P's), rP[j] its Cauchy radius in x_j, N = ||(I+R~)^-1||, eps = ||R~||, epsD, rC[j] the
    Cauchy radius of R~ and E~ in x_j, CE, CEd, rho_plus, nVp, nVi, kappa: the sup over the label polydisc over the real one"""
    m = ta["m"]
    w = ta["w"]
    En = lab["CE"] * math.exp(-lnn) * (1e6 if mut == "E" else 1.0)
    N, kap = lab["N"], lab["kappa"]
    Lr = [lab["L"][i // 2 if m > 2 else 0] for i in range(m)]
    Qb = [arb(L_ * N * En) for L_ in Lr]
    dQs = []
    for i in range(m):
        row = []
        for j in range(m):
            dl = lab["Lc"][i // 2 if m > 2 else 0] / lab["rP"][j]
            d = dl * N * En * kap + Lr[i] * N * N * (lab["epsD"] * kap / lab["rC"][j]) * En * kap + Lr[i] * N * (lab["CEd"] * math.exp(-lnn) * kap / lab["rC"][j])
            row.append(arb(d * w[j]))
        dQs.append(row)
    shift = [arb("5e-11")] * m if mut == "JD" else None
    ok, marg = krawczyk(ta, Qb, dQs, shift)
    mb, _, _ = boundary_min(ta, shift)
    mbd = float(mb.lower())
    if m == 2 and not shift:
        mbd = max(mbd, float(boundary_min_sub(ta).lower()))
    Lmax = max(lab["L"])
    lhs = (lab["deg_factor"] if "deg_factor" in lab else 1 - lab["rho_plus"]) * mbd / (Lmax * lab["nVi"])
    degok = bool(lhs > lab["nVp"] * En)
    return ok, marg, degok, (lhs / (lab["nVp"] * En) if En > 0 else 0.0), mbd


def scan(ta, lab, lo, hi, step, mut=None):
    first = None
    rows = []
    x = lo
    while x <= hi + 1e-9:
        ok, marg, degok, ratio, mbd = assemble(ta, lab, x, mut)
        rows.append((x, ok, marg, degok, ratio))
        if ok and degok and first is None:
            first = x
        x += step
    return first, rows


# ----------------------------------------------------------------------------------------------------------------------
# M = 3 label-side constants and the scan
# ----------------------------------------------------------------------------------------------------------------------
def load_vref(path, M):
    """the column phases of j1_labelflow_M3_rev.eigen_frame (the frame the stored I + R~ is in): my eigensolver returns the same
    columns up to a unit factor each; the frame is the one definition taken from there"""
    T = json.load(open(path))
    return acb_mat([[acb(arb(T["V"][i][j][0]), arb(T["V"][i][j][1])) for j in range(len(T["V"]))] for i in range(len(T["V"]))])


def label_frame(box_path, flow_path, eps_path, vref_path, M):
    bx = json.load(open(box_path))
    p = bx["p"]
    w = acb(2 * arb.pi() / arb("1.64389375") * arb(p[1]))
    G = generator(p, M, w)
    lam, V0 = eigenframe(G)
    Vr = load_vref(vref_path, M)
    no = V0.nrows()
    # per-column unit factor between my columns and the reference (checked to be a phase: modulus 1 to 1e-6)
    ph = []
    for j in range(no):
        k = max(range(no), key=lambda i: float(abs(V0[i, j]).mid()))
        ph.append(Vr[k, j] / V0[k, j])
    V = acb_mat([[V0[i, j] * ph[j] for j in range(no)] for i in range(no)])
    colfit = max(float(abs(V[i, j] - Vr[i, j]).mid()) for i in range(no) for j in range(no))
    flow = json.load(open(flow_path))
    ev = list(json.load(open(eps_path))["rows"].values())[0]
    IR = acb_mat([[acb(arb(flow["IR_mid"][i][j][0]), arb(flow["IR_mid"][i][j][1])) for j in range(no)] for i in range(no)])
    IRr = [[flow["IR_rad"][i][j] for j in range(no)] for i in range(no)]
    Vi = V.inv()
    R = IR - acb_mat([[1 if i == j else 0 for j in range(no)] for i in range(no)])
    Mf = V * R * Vi
    absV = [[float(abs(V[i, j]).mid()) for j in range(no)] for i in range(no)]
    absVi = [[float(abs(Vi[i, j]).mid()) for j in range(no)] for i in range(no)]
    eps_t = ev["epsL"]
    odd = layout(M)[0]
    plus = [i for i, a in enumerate(odd) if a > 0]
    IRV = V * IR                                              # rows u_nu = row_nu (V (I + R_flow))
    nVi = max(sum(absVi[i]) for i in range(no))
    rho_rows, rho_flow = {}, {}
    for i in plus:
        rf = sum(float(abs(Mf[i, j]).mid()) for j in range(no))
        # radius of the transformed flow matrix
        rr = sum(sum(absV[i][a] * IRr[a][b] * absVi[b][j] for a in range(no) for b in range(no)) for j in range(no))
        u1 = sum(float(abs(IRV[i, j]).mid()) for j in range(no))
        rho_flow[odd[i]] = rf + rr
        rho_rows[odd[i]] = rf + rr + u1 * eps_t * nVi
    return dict(lam=lam, V=V, Vi=Vi, IR=IR, IRr=IRr, absV=absV, absVi=absVi, nVi=nVi, nV=max(sum(r) for r in absV),
                nVp=max(sum(absV[i]) for i in plus), rho_flow=rho_flow, rho_tot=rho_rows, colfit=colfit,
                Rf=flow["norm_R"], invf=flow["norm_IR_inv"], eps=eps_t, flow=flow, ev=ev, w=w, p=p)


def ell_rows(lf, chi_rec, my_chi, M, ustar):
    """sup over the polydisc of ||l~_nu||_1: l~0 = u e^{-1/2u} chi_S^T C^-1 V u^Lambda with the record's balls for chi_S (|mid| + radius),
    times (I + R~) (the flow's matrix, then the tail), the remainder terms not included"""
    odd, even = layout(M)
    no = len(odd)
    u = arb(ustar)
    y = [acb(arb(z[0].split("+/-")[0].strip("[ ")), arb(z[1].split("+/-")[0].strip("[ "))) for z in my_chi["y_xiL"]]
    Cn = {n: y[2 * no + i] for i, n in enumerate(even)}
    Cm = acb_mat([[Cn.get(a - b, acb(0)) for b in odd] for a in odd])
    Ci = Cm.inv()
    upl = acb_mat([[(lf["lam"][j] * u.log()).exp() if i == j else acb(0) for j in range(no)] for i in range(no)])
    K = Ci * lf["V"] * upl * acb(u * (-1 / (2 * u)).exp())
    absK = [[float(abs(K[a, b]).mid()) * 1.0001 for b in range(no)] for a in range(no)]
    absIR = [[float(abs(lf["IR"][a, b]).mid()) + lf["IRr"][a][b] for b in range(no)] for a in range(no)]
    out = []
    for r in range(len(chi_rec["chi"])):
        bound = []
        for a in range(no):
            e = chi_rec["chi"][r][no + a]
            mr = max(float(abs(ball_of(e[0]).mid())), 0.0)
            rad = float(ball_of(e[0]).rad()) if False else float(arb(0, ball_of(e[0]).rad()).upper())
            ri = float(arb(0, ball_of(e[1]).rad()).upper())
            mc = abs(complex(float(ball_of(e[0]).mid()), float(ball_of(e[1]).mid())))
            bound.append(mc + math.hypot(rad, ri))
        l0 = [sum(bound[a] * absK[a][b] for a in range(no)) for b in range(no)]
        A = [sum(l0[b] * absIR[b][c] for b in range(no)) for c in range(no)]      # entrywise majorant of l~0 (I + R_flow)
        out.append(dict(l0_1=sum(l0), flow_1=sum(A), tot_1=sum(A) * (1 + lf["eps"])))
    return out


def compare_chi(mine, rec, mut=None):
    """my chi against the record's: every entry of mine inside the record's ball, and the entries agree to 1e-6 of the row's largest.
    mut = 'row3' replaces the record's last row by its first (the control)"""
    rows = list(rec["chi"])
    if mut == "row3":
        rows[-1] = rows[0]
    worst, inside = 0.0, True
    for r, row in enumerate(rows):
        big = max(abs(complex(float(ball_of(e[0]).mid()), float(ball_of(e[1]).mid()))) for e in row)
        for j, e in enumerate(row):
            m = complex(float(parse_mid(mine["chi"][r][j][0])), float(parse_mid(mine["chi"][r][j][1])))
            c = complex(float(ball_of(e[0]).mid()), float(ball_of(e[1]).mid()))
            rad = max(float(ball_of(e[0]).rad()), float(ball_of(e[1]).rad())) if False else max(float(arb(0, ball_of(e[0]).rad()).upper()), float(arb(0, ball_of(e[1]).rad()).upper()))
            worst = max(worst, abs(m - c) / big)
            if abs(m - c) > rad:
                inside = False
    return inside and worst < 1e-6, worst, inside


def sigma_exact(Mf, grid=101):
    """min over t in [0, 1] of the largest c with |[(I + t Mf) k]_+|_max >= c |k_+|_max for every antisymmetric k (k_-nu = - conj k_nu): the
    inverse of the norm of the real-linear map x -> [(I + t Mf) k]_+ (x = k_+, in C^2) in the norm max_j |x_j|: with x = A g + B conj g
    that norm is max_i sum_j (|A_ij| + |B_ij|). Mf: complex 4 x 4 in the order (-3, -1, +1, +3)"""
    import numpy as np
    n = Mf.shape[0] // 2
    out = 1.0
    for t in [i / (grid - 1) for i in range(grid)]:
        Bm = np.eye(2 * n) + t * Mf
        A = Bm[n:, n:].copy()
        Bc = np.zeros((n, n), complex)
        for j in range(n):                                  # k_{-nu_j} = - conj k_{nu_j}: column n-1-j of the minus block multiplies conj(x_j)
            Bc[:, j] = -Bm[n:, n - 1 - j]
        R = np.zeros((2 * n, 2 * n))
        for i in range(n):
            for j in range(n):
                a, b = A[i, j], Bc[i, j]
                R[2 * i, 2 * j] += a.real + b.real
                R[2 * i, 2 * j + 1] += -a.imag + b.imag
                R[2 * i + 1, 2 * j] += a.imag + b.imag
                R[2 * i + 1, 2 * j + 1] += a.real - b.real
        Ri = np.linalg.inv(R)
        nrm = 0.0
        for i in range(n):
            tot = 0.0
            for j in range(n):
                blk = Ri[2 * i:2 * i + 2, 2 * j:2 * j + 2]
                a = (blk[0, 0] + blk[1, 1]) / 2 + 1j * (blk[1, 0] - blk[0, 1]) / 2
                b = (blk[0, 0] - blk[1, 1]) / 2 + 1j * (blk[1, 0] + blk[0, 1]) / 2
                tot += abs(a) + abs(b)
            nrm = max(nrm, tot)
        out = min(out, 1 / nrm)
    return out


def sigma_ball(Mf, grid=100):
    """sigma_exact in ball arithmetic: lower bound of min over t in [0, 1] of 1 / ||L_t^-1|| for the real-linear map L_t: x -> [(I + t M) k]_+ on
    antisymmetric k, M an acb_mat (order -3, -1, +1, +3). On the grid by arb_mat.inv; between grid points ||L_t^-1|| <= n_k / (1 - n_k h rho)
    with rho the norm of x -> [M k]_+ (the Lipschitz constant of t -> L_t). The entries of M carry the radii of the stored I + R~"""
    n = Mf.nrows() // 2

    def pairs(Bm):
        """(A, Bc) of x -> [Bm k]_+ , x = k_+ : g = A x + Bc conj x, as acb matrices"""
        A = acb_mat([[Bm[n + i, n + j] for j in range(n)] for i in range(n)])
        Bc = acb_mat([[-Bm[n + i, n - 1 - j] for j in range(n)] for i in range(n)])
        return A, Bc

    def norm_of(A, Bc):
        return max(sum((abs(A[i, j]).upper() + abs(Bc[i, j]).upper() for j in range(n)), arb(0)) for i in range(n))

    def real_of(A, Bc):
        R = arb_mat(2 * n, 2 * n)
        for i in range(n):
            for j in range(n):
                a, b = A[i, j], Bc[i, j]
                R[2 * i, 2 * j] = a.real + b.real
                R[2 * i, 2 * j + 1] = -a.imag + b.imag
                R[2 * i + 1, 2 * j] = a.imag + b.imag
                R[2 * i + 1, 2 * j + 1] = a.real - b.real
        return R

    def inv_norm(R):
        Ri = R.inv()
        A = acb_mat(n, n)
        Bc = acb_mat(n, n)
        for i in range(n):
            for j in range(n):
                p00, p01, p10, p11 = Ri[2 * i, 2 * j], Ri[2 * i, 2 * j + 1], Ri[2 * i + 1, 2 * j], Ri[2 * i + 1, 2 * j + 1]
                A[i, j] = acb((p00 + p11) / 2, (p10 - p01) / 2)
                Bc[i, j] = acb((p00 - p11) / 2, (p10 + p01) / 2)
        return norm_of(A, Bc)

    A_M, B_M = pairs(Mf)
    rho = norm_of(A_M, B_M)
    one = acb_mat([[1 if i == j else 0 for j in range(2 * n)] for i in range(2 * n)])
    h = arb(1) / grid
    worst = arb(0)
    for k in range(grid + 1):
        t = arb(k) / grid
        A, Bc = pairs(one + Mf * acb(t))
        nk = inv_norm(real_of(A, Bc))
        up = nk / (1 - nk * h * rho) if (nk * h * rho) < 1 else arb("inf")
        worst = up if up > worst else worst
    return 1 / worst, rho


def cE_log(u, mu_hi, nVi_row, x):
    """ln C_E = 1/(2u) + (1 - mu_+) ln u + ln(||V^-1|| 2 x): |E~_i| <= e^{1/2u} u^{1 - mu_+} sum_j |V^-1_ij| (x_j + x_-j) / n"""
    u = float(u)
    return 1 / (2 * u) + (1 - mu_hi) * math.log(u) + math.log(nVi_row * 2 * x)


def cmd_b7():
    M = int(OPTS.get("M", "3"))
    ctx.prec = 256
    ta = theoremA_M3(OPTS["box"])
    lf = label_frame(OPTS["box"], OPTS["flow"], OPTS["eps"], OPTS["vref"], M)
    chi = json.load(open(OPTS["chirec"]))
    mine = json.load(open(OPTS["chi"]))
    ustar = OPTS.get("ustar", "0.00855")
    mut = OPTS.get("mutate")
    okc, worstc, inside = compare_chi(mine, chi, mut)
    print(f"chi (forward variational, mine) against the record: inside the record's balls {inside}, worst relative difference {worstc:.2e}")
    if not okc:
        print("FAIL: chi disagrees with the record" + (f"   [MUTATION {mut}: caught]" if mut else ""))
        return 1
    Lr = ell_rows(lf, chi, mine, M, ustar)
    path = json.load(open(OPTS["path"]))
    row = [r for r in path["rows"] if abs(r["t"] - float(ustar)) < 1e-12][0]
    lnCE = cE_log(ustar, float(lf["lam"][0].real.mid()), lf["nVi"], row["x_end"]["F"]) + float(OPTS.get("lnbridge", "0"))
    if "lnce" in OPTS:
        lnCE = float(OPTS["lnce"])
    et = 0.0 if OPTS.get("notail") else lf["eps"]                       # --notail: the flow only, as B7_M3.py takes R~
    if mut == "tail":                                                   # control: the tail ten times larger (mu > 1: no degree test)
        et *= 10
    Rt = lf["Rf"] + et * (1 + lf["Rf"])
    N = lf["invf"] / (1 - et)
    import numpy as np
    Mfn = np.array([[complex(float(z.real.mid()), float(z.imag.mid())) for z in row] for row in
                    [[(lf["V"] * (lf["IR"] - acb_mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])) * lf["Vi"])[i, j] for j in range(4)] for i in range(4)]])
    sig = sigma_exact(Mfn) - 1e-4                                      # float64 value with a generous allowance
    IRb = acb_mat([[acb(arb(lf["flow"]["IR_mid"][i][j][0], lf["flow"]["IR_rad"][i][j]), arb(lf["flow"]["IR_mid"][i][j][1], lf["flow"]["IR_rad"][i][j]))
                    for j in range(4)] for i in range(4)])
    Mball = lf["V"] * (IRb - acb_mat([[1 if i == j else 0 for j in range(4)] for i in range(4)])) * lf["Vi"]
    sig_ball, rho_ball = sigma_ball(Mball)
    print(f"sigma in balls (grid 100 and the Lipschitz step): {float(sig_ball.lower()):.6f}; rho of M_flow {float(rho_ball.upper()):.6f}")
    if OPTS.get("sigma") == "ball":
        sig = float(sig_ball.lower())
    mu_T = lf["nV"] * et * lf["nVi"]
    rho_sel = OPTS.get("rho", "flow")
    rho = {"flow": max(lf["rho_flow"].values()), "tot": max(lf["rho_tot"].values()), "exact": 1 - (1 - mu_T) * sig}[rho_sel]
    Lsel = OPTS.get("L", "mine")
    L = [x["tot_1"] for x in Lr] if Lsel == "mine" else [float(v) for v in Lsel.split(",")]
    wd = ta["w"]
    rpoly = [float(arb(x).mid()) for x in json.load(open(OPTS["chirec"]))["widths"]] if "widths" in json.load(open(OPTS["chirec"])) else None
    rP = [float(v) for v in OPTS.get("rP", "9e-10,9e-10,3.6e-15,3.6e-15").split(",")]
    kap = float(OPTS.get("kappa", "1"))
    lab = dict(L=L, Lc=L, rP=rP, rC=rP, N=N, eps=Rt, epsD=Rt, CE=math.exp(lnCE), CEd=math.exp(lnCE), rho_plus=rho, nVp=lf["nVp"], nVi=lf["nVi"], kappa=kap)
    print(f"degree factor: 1 - rho_plus = {1 - rho:.4f}  (sigma_exact of (I + t M_flow)_+ = {sig:.4f}, tail mu = ||V|| eps_L ||V^-1|| = {mu_T:.4f}, (1 - mu) sigma = {(1 - mu_T) * sig:.4f})")
    print(f"ln C_E = {lnCE:.3f} (x_F(u*) = {row['x_end']['F']:.4e}); L = {L}; N = {N:.4f}, R~ = {Rt:.4f}; rho_plus = {rho:.4f}; kappa = {kap}")
    first, rows = scan(ta, lab, float(OPTS.get("lo", "60")), float(OPTS.get("hi", "140")), float(OPTS.get("step", "0.05")), None if mut in (None, "E", "row3", "tail") else mut)
    if mut == "E":                                    # E~ times 1e6 at the threshold of the unmutated run
        if first is None:
            print("no threshold to test")
            return 1
        res = assemble(ta, lab, first, "E")
        print(f"[MUTATION E] at ln n = {first:.2f}: Krawczyk {res[0]}, degree {res[2]}")
        return 1 if not (res[0] and res[2]) else 3
    kr = [r for r in rows if r[1]]
    dg = [r for r in rows if r[3]]
    print(f"Krawczyk first passes at ln n = {kr[0][0] if kr else None}; degree first at {dg[0][0] if dg else None}; both: {first}")
    r_ = inv_norm_inf(ta)
    if first is not None:
        En = math.exp(lnCE - first)
        print(f"   |p_n - p*| <= ||J^-1|| L N C_E / n: scaled ||J^-1|| = {float(r_[0].upper()):.4e}")
    if mut in ("JD", "tail"):
        print(f"[MUTATION {mut}] first pass: {first}")
        return 1 if first is None else 3
    if "out" in OPTS:
        rr = inv_norm_inf(ta)
        w0 = ta["w"][0]
        json.dump(dict(M=M, ustar=ustar, lnCE=lnCE, L=L, N=N, Rtilde=Rt, rho_plus=rho, rho_flow=lf["rho_flow"], rho_tot=lf["rho_tot"], kappa=kap,
                       ln_n0_krawczyk=kr[0][0] if kr else None, ln_n0_degree=dg[0][0] if dg else None, ln_n0=first,
                       ln_C7=(lnCE + math.log(float(rr[0].upper()) * w0 * max(L) * N)) if first is not None else None,
                       inv_scaled=float(rr[0].upper()), colfit=lf["colfit"], chi_vs_record=dict(inside=inside, worst=worstc),
                       lnbridge=float(OPTS.get("lnbridge", "0")), rows=[[r[0], r[1], r[2], r[3], r[4]] for r in rows[::10]]),
                  open(OPTS["out"], "w"), indent=1)
    return 0 if first is not None else 1


def cmd_planted():
    """M = 1, chain C (u* = 0.012996): the whole of B7's M = 1 step from my chi's record-side companions, against b1_ustar_C_ift.json.
    l~ is rebuilt from the formulas of proof/B_chain.md 8.2 (l~0 and the four remainder terms) with V, Lambda from my generator and the
    inner solution at xi_L from the adjoint record's state (balls)"""
    ctx.prec = 192
    M = 1
    odd, even = layout(M)
    no = 2
    ta = theoremA_M1(OPTS["point"], OPTS["abox"])
    adj = json.load(open(OPTS["adj"]))
    lab = json.load(open(OPTS["label"]))
    jump = json.load(open(OPTS["jump"]))
    jbox = json.load(open(OPTS["ce_deriv"]))
    ref = json.load(open(OPTS["ref"]))
    box = json.load(open(OPTS["box"]))
    u = arb(jump["ustar"])
    xi = u.sqrt()
    p = [OPTS.get("A", "2.5421480475"), OPTS.get("wf", "0.7769940136")]
    w = acb(2 * arb.pi() / arb("1.64389375") * arb(p[1]))
    G = generator(p, M, w)
    lam, V = eigenframe(G)
    chi = [acb(ball_of(c[0]), ball_of(c[1])) for c in adj["chi"]]
    y = [acb(ball_of(c[0]), ball_of(c[1])) for c in adj["y_xiL"]]

    def up(z):
        return arb(abs(z).upper())
    chiD, chiS, chiC = chi[0:2], chi[2:4], chi[4:7]
    Cn = {n: y[2 * no + i] for i, n in enumerate(even)}
    Cm = acb_mat([[Cn.get(a - b, acb(0)) for b in odd] for a in odd])
    Ci = Cm.inv()
    Dg = acb_mat([[(1 + I_ * a * w) if a == b else acb(0) for b in odd] for a in odd])
    upl = acb_mat([[(lam[j] * u.log()).exp() if i == j else acb(0) for j in range(no)] for i in range(no)])
    ef = (-1 / (2 * u)).exp()
    rowS, rowD = acb_mat([chiS]), acb_mat([chiD])
    l0 = rowS * Ci * V * upl * acb(u * ef)
    pt, psC = ef * arb(lab["flow_pt"]), ef * arb(lab["flow_psC"])
    sQ = sum((up(y[no + i] / (u)) for i in range(no)), arb(0))                  # |Q_m| = |S_m| / z
    ra = lambda Mx: sum((up(Mx[0, j]) for j in range(Mx.ncols())), arb(0))
    t1 = xi * ra(rowD * V) * pt
    t2 = u * ra(rowS * Ci * Dg * V) * pt
    t3 = u * ra(rowS * Ci) * sQ * psC
    t4 = sum((up(c) for c in chiC), arb(0)) * psC
    epsL = arb(jump["epsL"])
    Lval = ra(l0) * (1 + epsL) + t1 + t2 + t3 + t4
    print(f"M = 1 chain C: |l~0|_1 = {float(ra(l0).upper()):.4e}, rest {float((t1 + t2 + t3 + t4).upper()):.2e}; l~ <= {float(Lval.upper()):.6e} (b7_ift: {ref['lnorm']:.6e})")
    rP = float((min(arb(adj_box := box["hr"]) - arb(ta["w"][0]), arb(box["hi"]))).lower())
    CEv = jump["CE"]
    CEd = jbox["CE"]
    Vn, Vin = lab["V_norm"], lab["Vinv_norm"]
    L = float(Lval.upper())
    lab3 = dict(L=[L], Lc=[L], rP=[rP, rP], rC=[jump["cauchy"]] * 2, N=1 / (1 - float(epsL.upper())), eps=float(epsL.upper()),
                epsD=jump.get("epsL_deriv", jump["epsL"]), CE=CEv, CEd=CEd, rho_plus=Vn * Vin * float(epsL.upper()), nVp=Vn, nVi=Vin, kappa=1.0)
    mut = OPTS.get("mutate")
    first, rows = scan(ta, lab3, 55.0, 110.0, 0.05, mut if mut == "JD" else None)
    kr = [r for r in rows if r[1]]
    dg = [r for r in rows if r[3]]
    print(f"Krawczyk first at {kr[0][0] if kr else None}, degree first at {dg[0][0] if dg else None}; both {first} (b7_ift: ln n0 = {ref['ln_n0']})")
    r_ = inv_norm_inf(ta)
    mbd = float(boundary_min(ta)[0].lower())
    Dp = ta["w"][0]
    C7 = float(r_[0].upper()) * Dp * L / (1 - float(epsL.upper())) * CEv
    mbd = max(mbd, float(boundary_min_sub(ta).lower()))
    print(f"min on the boundary {mbd:.4e} (b7_ift: {ref['minbd']:.4e}); ||J^-1|| in x units {float(r_[0].upper()) * Dp:.4f} (b7_ift {ref['invJ']:.4f}); C7 = e^{math.log(C7):.3f} (b7_ift e^{ref['lnC7']:.3f})")
    ok = first is not None and abs(first - ref["ln_n0"]) < 0.051
    if mut == "E":
        res = assemble(ta, lab3, ref["ln_n0"], "E")
        print(f"[MUTATION E] at ln n = {ref['ln_n0']}: Krawczyk {res[0]}, degree {res[2]}")
        return 1 if not (res[0] and res[2]) else 3
    if mut == "JD":
        print(f"[MUTATION JD] first pass: {first}")
        return 1 if first is None else 3
    print("planted: " + ("reproduced" if ok else "NOT reproduced"))
    return 0 if ok else 1


def tmap(y, xi, w, odd, even):
    """T: (W_D, W_S, W_C) -> (W_P, W_Phi, W_C) at the state y (D, S, C on odd, odd, even harmonics), z = xi^2:
    W_P = W_D / xi, Q = S / z, W_Phi = [C W_Q] + [W_C Q] - (1 + i a w) W_P  (the linearization of C Q = Phi + D P)"""
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    z = xi * xi
    Cn = {n: y[2 * no + i] for i, n in enumerate(even)}
    Q = {a: y[no + i] / z for i, a in enumerate(odd)}
    T = acb_mat(nd, nd)
    for i, a in enumerate(odd):
        T[i, i] = 1 / xi
        row = no + i
        for j, b in enumerate(odd):
            T[row, no + j] = Cn.get(a - b, acb(0)) / z
        T[row, i] = -(1 + I_ * a * w) / xi
        for k, n in enumerate(even):
            if (a - n) in Q:
                T[row, 2 * no + k] = Q[a - n]
    for k in range(ne):
        T[2 * no + k, 2 * no + k] = 1
    return T


def cmd_bridge():
    """a lower estimate of what the real-axis bridge of H2 must dominate: the homogeneous variational flow along y+ from t0 to u* in the
    label frame (a~ = e^{1/2z} z^-Lambda V^-1 W_Phi, e^{1/2z} W_P, e^{1/2z} W_C), applied to the worst case of the start majorant
    (|W_Phi| <= 2 x_F t0, |W_P| <= 2 x_P, |W_C| <= 2 x_C per unit eps): ln of max_j |a~_j(u*)|. Forcing and the nonlinear terms add to it"""
    M = int(OPTS.get("M", "3"))
    odd, even = layout(M)
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    bx = json.load(open(OPTS["box"]))
    y03 = [parse_c(p) for p in bx["sets"]["c"][:nd]]
    wf = arb(bx["p"][1])
    w = acb(2 * arb.pi() / arb("1.64389375") * wf)
    ustar = arb(OPTS.get("ustar", "0.00855"))
    t0 = arb(OPTS["t0"])
    N = int(OPTS.get("N", "40"))
    tol = float(OPTS.get("tol", "1e-60"))
    xb, xa = ustar.sqrt(), t0.sqrt()
    nb = solve_back(y03, w, odd, even, acb(arb("0.3")), acb(xb), N, tol, 0.05)
    na = solve_back(nb[-1][1], w, odd, even, acb(xb), acb(xa), N, tol, 0.05)
    Phi = forward_phi(na, w, odd, even, N)                     # xi_a -> xi_b in (D, S, C)
    yb, ya = na[0][1], na[-1][1]
    Tb, Ta = tmap(yb, acb(xb), w, odd, even), tmap(ya, acb(xa), w, odd, even)
    Gm = Tb * Phi * Ta.inv()
    G = generator(bx["p"], M, w)
    lam, V0 = eigenframe(G)
    Vi = V0.inv()

    def lab(z):
        Sm = acb_mat(nd, nd)
        e = (1 / (2 * z)).exp()
        for j in range(no):
            for k in range(no):
                Sm[j, no + k] = e * (-(lam[j] * z.log())).exp() * Vi[j, k]
        for i in range(no):
            Sm[no + i, i] = e
        for k in range(ne):
            Sm[2 * no + k, 2 * no + k] = e
        return Sm
    # the label-frame transfer: rows (a~, P, C) from columns (P, Phi, C): reorder so that the first block is a~
    def reorder(Sm):
        # Sm acts on (P, Phi, C) with a~ in rows 0..no-1 from Phi columns, P in rows no.. from P columns
        return Sm
    St, Su = lab(t0), lab(ustar)
    Lg = Su * Gm * St.inv()                                   # on (P,Phi,C) coordinates into (a~, P~, C~): the Phi columns of Su are mapped to rows 0..no-1
    path = json.load(open(OPTS["path"]))
    row = [r for r in path["rows"] if abs(r["t"] - float(OPTS["t0"])) < 1e-12][0]
    xP, xF, xC = row["x_end"]["P"], row["x_end"]["F"], row["x_end"]["C"]
    e0 = (1 / (2 * t0)).exp()
    # start vector in the label variables: [a~ (no), P~ (no), C~ (ne)]
    mu_hi = float(lam[0].real.mid())
    nVi = max(sum(float(abs(Vi[i, j]).mid()) for j in range(no)) for i in range(no))
    a0 = float((e0 * t0 ** (1 - mu_hi)).mid()) * nVi * 2 * xF
    p0 = float(e0.mid()) * 2 * xP
    c0 = float(e0.mid()) * 2 * xC
    start = [a0] * no + [p0] * no + [c0] * ne
    # Lg's column order is (P, Phi, C) but St.inv() maps (a~, P~, C~) -> (P, Phi, C): its columns are (a~, P~, C~) in the order of St's rows
    # St rows: 0..no-1 = a~ (from Phi columns), no..2no-1 = P~ (from P columns), then C~. Lg = Su Gm St^-1 has the same row/column order.
    out = []
    for j in range(no):
        out.append(sum(float(abs(Lg[j, k]).mid()) * start[k] for k in range(nd)))
    lin = max(out)
    CE_lin = lin * 1.0
    print(f"t0 = {t0.str(5)} -> u* = {ustar.str(5)}: x_F(t0) = {xF:.4g}, x_P {xP:.4g}, x_C {xC:.4g}")
    print(f"homogeneous label-frame response at u*: ln max_j |a~_j| = {math.log(lin):.3f} (per unit eps; = ln C_E without forcing)")
    print(f"   start a~ bound ln {math.log(a0):.3f}; growth of the a~ block ||G_aa||_inf {max(sum(float(abs(Lg[j, k]).mid()) for k in range(no)) for j in range(no)):.4g}; "
          f"P~ -> a~ {max(sum(float(abs(Lg[j, no + k]).mid()) for k in range(no)) for j in range(no)):.4g}; C~ -> a~ {max(sum(float(abs(Lg[j, 2 * no + k]).mid()) for k in range(ne)) for j in range(no)):.4g}")
    if "out" in OPTS:
        json.dump(dict(t0=OPTS["t0"], ustar=str(ustar), lnCE_linear=math.log(lin), start_ln=math.log(a0), xF=xF, xP=xP, xC=xC,
                       Gaa=max(sum(float(abs(Lg[j, k]).mid()) for k in range(no)) for j in range(no))), open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_corners():
    """chi at complex points of the polydisc of Lemma P (x = scale (1 + i) times a sign pattern in the outer coordinates, and the inner
    ones at 4e-6 of it), y+(0.3; p) = c + cV x to first order from A(3)'s record: how much chi moves across the polydisc against the radii of
    the record's balls (numerical, a sample of corners; the record's balls are the enclosure)"""
    M = int(OPTS.get("M", "3"))
    odd, even = layout(M)
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    m = M + 1
    bx = json.load(open(OPTS["box"]))
    S = bx["sets"]
    c = [parse_c(p) for p in S["c"]]
    cV = [[parse_c(S["cV"][i][j]) for j in range(m)] for i in range(len(c))]
    rec = json.load(open(OPTS["chirec"]))
    xil = acb(arb(OPTS.get("xil", "0.0924662100445346467537528857218")))
    N, tol = int(OPTS.get("N", "40")), float(OPTS.get("tol", "1e-60"))
    sc = arb(OPTS.get("scale", "1e-9"))
    base = None
    res = []
    for pat in ([0, 0, 0, 0], [1, 1, 0, 0], [1, -1, 0, 0], [-1, 1, 1, 1], [0, 0, 1, -1]):
        xv = [acb(sc * pat[j], sc * pat[j]) * (1 if j < 2 else arb("4e-6")) for j in range(m)]
        yy = [c[i] + sum((cV[i][j] * xv[j] for j in range(m)), acb(0)) for i in range(len(c))]
        nodes = solve_back(yy[:nd], yy[nd], odd, even, acb(arb("0.3")), xil, N, tol, 0.05)
        Phi = forward_phi(nodes, yy[nd], odd, even, N)
        chi = [[Phi[odd.index(nu), j] for j in range(nd)] for nu in range(1, M + 1, 2)]
        if base is None:
            base = chi
        big = [max(float(abs(z).mid()) for z in row) for row in base]
        dv = max(float(abs(chi[r][j] - base[r][j]).mid()) / big[r] for r in range(len(chi)) for j in range(nd))
        inside = True
        for r in range(len(chi)):
            for j in range(nd):
                e = rec["chi"][r][j]
                a, b = ball_of(e[0]), ball_of(e[1])
                dr = abs(float(chi[r][j].real.mid()) - float(a.mid())); di = abs(float(chi[r][j].imag.mid()) - float(b.mid()))
                if dr > float(a.rad()) or di > float(b.rad()):
                    inside = False
        res.append(dict(pattern=pat, max_change_over_row_max=dv, inside_record_balls=inside))
        print(f"corner {pat}: largest change of an entry, relative to the row's largest: {dv:.3e}; inside the record's balls: {inside}")
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"), indent=1)
    return 0 if all(r["inside_record_balls"] for r in res) else 1


if __name__ == "__main__":
    cmd = POS[0] if POS else "chi"
    sys.exit({"chi": cmd_chi, "ell": cmd_ell, "b7": cmd_b7, "planted": cmd_planted, "bridge": cmd_bridge, "corners": cmd_corners}[cmd]())
