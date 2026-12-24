#!/usr/bin/env python3
"""Second reader of the label side of B7(3) over complex p (#364): point values of the label flow at complex parameters.

Written before b7_M3_complex.py and proof/B7_M3_complex.md were opened. What it shares with the author's code: python-flint,
fixed_point_M.setup_M (the series Y_N at any acb x: holomorphic in x), j1_labelflow_M3_rev.vector_field / assemble_Z (the model
of the (P, Phi, C) system, checked there against A_certify 4.4), and the stored real records (j1_close_M3_flow_0.00855.json,
j1_close_M3_eps.json). Not shared: every panel, ball, tube and Cauchy estimate. Values are point values (no enclosure, no
rigor): the flow is integrated by DOP853 (rtol 1e-12) in float64 from the acb values of Z(U) = z^2 A at 128 bits.

The quantities (J1_flow_M3 1 and 6): rows Phi of w(U) = [dw/dU = w Z, w(1/u*) = (0, I, 0)], Z = z^2 A, U = 1/z;
N(z) = z^-Lam V^-1 with V Lam V^-1 = G the generator at z = 0 (columns of V of unit 2-norm); Theta(s) = N(u*) w_Phi(s) V s^Lam;
I + R~ = Theta(z1) + N(u*) w_P(z1) V z1^Lam z1 (fast start u_P = z1 u_Phi); Sigma = sup_s ||Theta(s)||, row-sum norm.
x = (A, w/w_inf, B3, C3) = the lemma S centre FPM.ZEROS[3] plus delta (four complex numbers).

    python3 b7_M3_complex_check.py run --set=base|small|big|worst --out=f.json [--procs=4] [--only=a,b] [--base=base.json] [--mutate=conj]
        base: centre, four forward differences (step 1e-6) and six points with |delta_j| = 2e-9 (4 phases + 2 square corners); small and
        big: the same points x 250 (5e-7) and x 1000 (2e-6); worst: square corners that maximize the first-order rise (from base.json)
    python3 b7_M3_complex_check.py analyze --in=base.json [--also=small.json,big.json,worst.json]      derivatives, holomorphy check (exit 1 on a fail)
    python3 b7_M3_complex_check.py compare --rec=flow_cx_2e-9_0.00855.json --pts=a.json,b.json [--only=p0,wR] [--mutate=rec1e-3]
        norms and the 4 x 4 matrix V(I+R~)V^-1 against the author's polydisc record, entry by entry
    python3 b7_M3_complex_check.py frame --rec=seg_cx_2e-9_0.00855.json [--set=base|small|big] [--mutate=rec1e-3]   ||V||, ||V^-1||, mu, delta
    python3 b7_M3_complex_check.py krawczyk [--lnn=102.5] [--kappa=1.0001] [--lnCE=87.457] [--mutate=E1e6]     B7's inequality by hand (step 4)
Controls (exit 1 wanted): run --mutate=conj then analyze; compare --mutate=rec1e-3; compare of the worst-phase points of `big` (2e-6) against the
2e-9 record; frame --set=big; krawczyk --kappa=100, --mutate=E1e6. Needs numpy, scipy; no 80-bit longdouble.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
CMD = POS[0] if POS else "analyze"
MUT = OPTS.get("mutate")
if MUT not in (None, "conj", "rec1e-3", "E1e6"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
_ARGV = sys.argv
sys.argv = [_ARGV[0], "--M=3"]                       # the sibling modules parse argv at import
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from flint import acb, arb, ctx  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
import j1_labelflow_M3_rev as RV  # noqa: E402
sys.argv = _ARGV

ODD, EVEN, NO, NE, NY = RV.ODD, RV.EVEN, RV.NO, RV.NE, RV.NY
IP, IF, IC = RV.IP, RV.IF, RV.IC
USTAR = "0.00855"
Z1 = OPTS.get("z1", "5.042898757493765e-4")            # --z1=1e-4: a deeper start of the label flow (the tail of lemma L in the flow)
RP_S = "0.110"
H_FD = 1e-6                                           # step of the forward differences in each parameter (real direction)


def build_series(delta, prec=320):
    """Y_N at x = x^ + delta (delta: 4 complex numbers (re, im) floats or acb), N fixed at the centre's"""
    ctx.prec = prec
    xs = [acb(v) for v in FPM.ZEROS[3]]
    x = [xs[i] + acb(arb(delta[i][0]), arb(delta[i][1])) for i in range(4)]
    return FPM.setup_M(x, 3, RP_S, prec=prec, N_in=FPM.setup_M(xs, 3, RP_S, prec=prec)[1])


_REF = []


def reference_frame():
    """the eigenvector columns of the centre's G (unit 2-norm, component 0 real and positive): every point's frame is rotated onto it, so
    that the matrices I + R~ of different points are in one frame and their differences are derivatives"""
    if not _REF:
        _REF.append(Model([(0, 0)] * 4, is_ref=True).V)
    return _REF[0]


class Model:
    def __init__(self, delta, is_ref=False):
        self.is_ref = is_ref
        sa, N, P, Q, C, _ = build_series(delta)
        ctx.prec = 128
        self.P, self.Q, self.C, self.N = P, Q, C, N
        self.w = sa.w
        self.wv = acb(self.w)                          # omega (complex when delta has an imaginary part)
        self.wvf = acb(self.w.real, -self.w.imag) if MUT == "conj" else self.w   # mutation: omega conjugated in the vector field
        self.generator()

    def generator(self):
        """G_ab = Ct(0)_(a-b) - (3/2 + i a omega) delta_ab on the odd harmonics (B_chain 2.1); its eigen frame in float64 (numpy)"""
        w = self.w
        Ct0 = {n: (self.C[n].coeffs()[1] if len(self.C[n].coeffs()) > 1 else acb(0)) for n in EVEN}
        G = np.zeros((NO, NO), dtype=complex)
        for i, a in enumerate(ODD):
            for j, b in enumerate(ODD):
                v = Ct0.get(a - b, acb(0))
                if a == b:
                    v = v - (acb(3) / 2 + RV.I_ * a * w)
                G[i, j] = cpx(v)
        ev, V = np.linalg.eig(G)
        order = sorted(range(NO), key=lambda j: (-round(float(ev[j].real), 3), -float(ev[j].imag)))   # a fixed order for pairs with equal real parts
        ev, V = ev[order], V[:, order]
        ref = None if self.is_ref else reference_frame()
        for j in range(NO):                            # unit 2-norm; a smooth phase: <reference column, column> real and positive
            col = V[:, j] / np.linalg.norm(V[:, j])
            v = col[0] if ref is None else np.vdot(ref[:, j], col)
            V[:, j] = col * (abs(v) / v)
        self.G, self.lam, self.V = G, ev, V
        self.Vi = np.linalg.inv(V)

    def state(self, z):
        w = self.wvf
        D = {m: 1 + RV.I_ * m * w for m in ODD}
        P = {m: self.P[m](z) for m in ODD}
        Qn = {m: self.Q[m](z) for m in ODD}
        V = {m: Qn[m] - P[m] * D[m] for m in ODD}
        Ct = {n: (self.C[n](z) - (1 if n == 0 else 0)) / z for n in EVEN}
        Phi = {}
        for t in ODD:
            acc = acb(0)
            for a in EVEN:
                if (t - a) in Qn:
                    acc = acc + Ct[a] * Qn[t - a]
            Phi[t] = V[t] + z * acc
        return P, Phi, Ct

    def Z(self, U):
        ctx.prec = 128
        z = acb(arb(1) / arb(U))
        zero, one = acb(0), acb(1)
        P, Phi, Ct = self.state(z)
        Pd = {m: RV.Du(P[m], {i: one}) for i, m in enumerate(ODD)}
        Fd = {m: RV.Du(Phi[m], {NO + i: one}) for i, m in enumerate(ODD)}
        Cd = {n: RV.Du(Ct[n], {2 * NO + i: one}) for i, n in enumerate(EVEN)}
        F, Crow = RV.vector_field(RV.Du(z), self.wvf, Pd, Fd, Cd, RV.Du(zero), RV.Du(one))
        Zm = RV.assemble_Z(z, F, Crow, zero)
        return np.array([[cpx(Zm[i][j]) for j in range(NY)] for i in range(NY)])


def cpx(a):
    return complex(float(a.real.mid()), float(a.imag.mid()))


def norm_inf(A):
    return float(np.max(np.sum(np.abs(A), axis=1)))


def flow_point(delta, verbose=False):
    t0 = time.time()
    m = Model(delta)
    us, z1 = float(arb(USTAR)), float(arb(Z1))
    Uu, U1 = 1.0 / us, 1.0 / z1
    y0 = np.zeros((NO, NY), dtype=complex)
    for i in range(NO):
        y0[i, NO + i] = 1.0
    ncall = [0]

    def rhs(U, y):
        ncall[0] += 1
        return (y.reshape(NO, NY) @ m.Z(U)).ravel()

    grid = np.concatenate([np.linspace(Uu, 300, 60), np.geomspace(300, U1, 400)[1:]])
    sol = solve_ivp(rhs, (Uu, U1), y0.ravel(), method="DOP853", rtol=1e-12, atol=1e-16, t_eval=grid, first_step=0.5, max_step=20.0)
    if not sol.success:
        raise RuntimeError(sol.message)
    lam, V, Vi = m.lam, m.V, m.Vi
    Nu = np.diag(us ** (-lam)) @ Vi

    def theta(k, s):
        Rk = sol.y[:, k].reshape(NO, NY)
        return Nu @ Rk[:, IF] @ V @ np.diag(s ** lam), Nu @ Rk[:, IP], Nu @ Rk[:, IC]
    sig, at = 0.0, None
    for k, U in enumerate(sol.t):
        Th, _, _ = theta(k, 1.0 / U)
        n = norm_inf(Th)
        if n > sig:
            sig, at = n, 1.0 / U
    Th1, wP, Xi = theta(len(sol.t) - 1, z1)
    IR = Th1 + wP @ V @ np.diag(z1 ** lam) * z1
    Id = np.eye(NO)
    out = dict(delta=[list(map(float, d)) for d in delta], normR=norm_inf(IR - Id), norminv=norm_inf(np.linalg.inv(IR)),
               Sigma=sig, Sigma_at=at, H1=norm_inf(Th1), mu_lo=float(lam.real.min()), mu_hi=float(lam.real.max()),
               lam=[[float(l.real), float(l.imag)] for l in lam], IR=[[[float(c.real), float(c.imag)] for c in r] for r in IR],
               raw=[[[float(c.real), float(c.imag)] for c in r] for r in (V @ IR @ Vi)], omega=[float(m.w.real.mid()), float(m.w.imag.mid())],
               nrhs=ncall[0], sec=round(time.time() - t0, 1), N=m.N)
    if verbose:
        print(out["normR"], out["norminv"], out["Sigma"], out["sec"], flush=True)
    return out


def point_sets(name):
    """the points: delta = four complex numbers [(re, im) x 4], in the units of the polydisc |delta_j| = b"""
    b = 2e-9
    s2 = math.sqrt(2) / 2
    ph = lambda deg: (math.cos(math.radians(deg)), math.sin(math.radians(deg)))
    pts = {"centre": [(0, 0)] * 4}
    for j in range(4):                                  # derivatives: one parameter, real step
        d = [(0, 0)] * 4
        d[j] = (H_FD, 0)
        pts[f"d{j}"] = d
    if name in ("base", "small", "big"):
        sc = {"base": 1.0, "small": 250.0, "big": 1000.0}[name]
        bb = b * sc
        # phases of my choice, not all equal; the last two of 'base' are corners of the square |Re|, |Im| <= b
        phases = [(0, 90, 180, 270), (45, 135, 225, 315), (10, 200, 80, 300), (170, 20, 260, 100)]
        for k, pp in enumerate(phases):
            pts[f"p{k}"] = [tuple(bb * c for c in ph(a)) for a in pp]
        pts["c0"] = [(bb, bb), (-bb, bb), (bb, -bb), (-bb, -bb)]
        pts["c1"] = [(bb, bb), (bb, bb), (-bb, -bb), (bb, -bb)]
    return pts


def worst_points(base):
    """corners of the square |Re|, |Im| <= b that maximize the first-order change of ||R~|| and of ||(I+R~)^-1|| (from the derivative
    matrices of `base`): delta_j = b (s_r + i s_i), s_r = sgn Re g_j, s_i = -sgn Im g_j, g_j the gradient of the row sum along p_j"""
    Ic, J, _ = derivatives(base)
    Id = np.eye(NO)
    A = np.linalg.inv(Ic)
    out = {}
    for nm in ("R", "inv"):
        if nm == "R":
            Mx = Ic - Id
            r = int(np.argmax(np.sum(np.abs(Mx), axis=1)))
            u = Mx[r] / np.abs(Mx[r])
            g = [np.sum(np.conj(u) * J[j][r]) for j in range(4)]
        else:
            r = int(np.argmax(np.sum(np.abs(A), axis=1)))
            u = A[r] / np.abs(A[r])
            g = [np.sum(np.conj(u) * (-(A @ J[j] @ A)[r])) for j in range(4)]
        for tag, b in (("", 2e-9), ("s", 5e-7), ("b", 2e-6)):
            d = [((b if g[j].real >= 0 else -b), (-b if g[j].imag >= 0 else b)) for j in range(4)]
            out[f"w{nm}{tag}"] = d
    return out


def cmd_run():
    from multiprocessing import Pool
    name = OPTS.get("set", "base")
    pts = worst_points(json.load(open(OPTS["base"]))) if name == "worst" else point_sets(name)
    if "only" in OPTS:
        pts = {k: v for k, v in pts.items() if k in OPTS["only"].split(",")}
    if name != "base" or "nocentre" in OPTS:
        pts = {k: v for k, v in pts.items() if k not in ("centre", "d0", "d1", "d2", "d3")}
    keys = list(pts)
    procs = int(OPTS.get("procs", "4"))
    t0 = time.time()
    with Pool(procs) as pool:
        res = pool.map(_one, [(k, pts[k]) for k in keys], chunksize=1)
    out = dict(zip(keys, res))
    out["_meta"] = dict(set=name, mutate=MUT, time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), sec=round(time.time() - t0, 1),
                        rtol=1e-12, z1=Z1, ustar=USTAR, hfd=H_FD)
    json.dump(out, open(OPTS["out"], "w"), indent=1)
    for k in keys:
        r = out[k]
        print(f"{k}: |R| {r['normR']:.10f} |(I+R)^-1| {r['norminv']:.10f} Sigma {r['Sigma']:.10f} mu {r['mu_lo']:.9f} {r['mu_hi']:.9f} ({r['sec']} s)", flush=True)
    return 0


def _one(a):
    k, d = a
    print("start", k, flush=True)
    return flow_point(d)


def mat(r):
    return np.array([[complex(*c) for c in row] for row in r["IR"]])


def deltas(r):
    return [complex(*d) for d in r["delta"]]


def derivatives(base):
    """J_j = d(I + R~)/dp_j from the forward differences (a real step in one parameter) and the derivatives of the four norms"""
    c = base["centre"]
    Ic = mat(c)
    J, dn = [], []
    for j in range(4):
        r = base[f"d{j}"]
        J.append((mat(r) - Ic) / H_FD)
        dn.append({k: (r[k] - c[k]) / H_FD for k in ("normR", "norminv", "Sigma", "mu_lo", "mu_hi")})
    return Ic, J, dn


def holomorphy(Ic, J, pts, tol_rel=1e-3, tol_abs=1e-11):
    """a point of the polydisc: I + R~(x^ + delta) against the first-order Taylor series from the real derivatives: the flow is holomorphic
    in p, so the residual is second order (|delta|^2 f'') and must be far below the first-order change"""
    out = {}
    for k, r in pts.items():
        d = deltas(r)
        lin = Ic + sum(J[j] * d[j] for j in range(4))
        res = norm_inf(mat(r) - lin)
        first = norm_inf(lin - Ic)
        out[k] = (res, first, res <= tol_rel * first + tol_abs)
    return out


def cmd_analyze():
    ok = True
    base = json.load(open(OPTS["in"]))
    Ic, J, dn = derivatives(base)
    print("derivatives of the label matrix I + R~ in the four parameters (A, w/w_inf, B3, C3), per unit of the parameter:")
    for j, nm in enumerate(("A", "wf", "B3", "C3")):
        print(f"  d/d{nm}: ||dIR|| {norm_inf(J[j]):9.4f}  d||R|| {dn[j]['normR']:+9.4f}  d||(I+R)^-1|| {dn[j]['norminv']:+9.4f}  "
              f"d Sigma {dn[j]['Sigma']:+9.4f}  d mu_lo {dn[j]['mu_lo']:+9.4f}  d mu_hi {dn[j]['mu_hi']:+9.4f}")
    pts = {k: v for k, v in base.items() if k[0] in "pc" and k != "centre"}
    for k, (res, first, good) in holomorphy(Ic, J, pts).items():
        print(f"holomorphy {k}: residual {res:.2e} against first-order change {first:.2e}: {'ok' if good else 'FAIL'}")
        ok &= good
    c = base["centre"]
    for key in ("normR", "norminv", "Sigma", "H1", "mu_lo", "mu_hi"):
        vals = [r[key] for k, r in base.items() if k in pts]
        print(f"{key}: centre {c[key]:.10f}, at {len(vals)} complex points min {min(vals):.10f} max {max(vals):.10f}, "
              f"largest rise {max(vals) - c[key]:+.3e}")
    for fn in [f for f in OPTS.get("also", "").split(",") if f]:
        more = json.load(open(fn))
        meta = more.pop("_meta", {})
        print(f"set {meta.get('set')} ({fn}):")
        for k, (res, first, good) in holomorphy(Ic, J, more, tol_rel=0.02, tol_abs=0.0).items():
            r = more[k]
            print(f"  {k}: |delta| {max(abs(d) for d in deltas(r)):.2e}  |R| {r['normR']:.9f} |(I+R)^-1| {r['norminv']:.9f} Sigma {r['Sigma']:.9f} "
                  f"mu {r['mu_lo']:.8f} {r['mu_hi']:.8f}; first-order change {first:.2e}, residual {res:.2e} (second order): {'ok' if good else 'FAIL'}")
            ok &= good
        for key in ("normR", "norminv", "Sigma", "mu_lo", "mu_hi"):
            print(f"  {key}: largest rise over the set {max(r[key] for r in more.values()) - c[key]:+.3e}")
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


def cmd_krawczyk():
    """step 4: Krawczyk's inequality for F = J_D + Q on A(3)'s box, by hand, with the tail (eps_L = 0.1005) kept. Shares the stored real
    records only: kdata of b7_M3.py (A(3)'s box run: Y, the products Y g(p^) and Y Dg(X)); the rest is written here.
    Inputs from B7_M3_review.md 3 (the tail kept): l~ rows 2.70e-6 (nu = 1), 6.91e-6 (nu = 3), ||(I+R~)^-1|| = 1.2365, ln C_E = 87.457
    (u* chain; 113.368 on the J1 chain). Row i of the test, for kappa = sup over the polydisc / the real bound of Q:
        |Y g|_i + sum_j mag(I - Y J)_ij w_j + sum_k |Y_ik| Q_k (1 + kappa sum_j w_j / r_j) < w_i,   Q_k = l~_k ||(I+R~)^-1|| C_E / n,
    r_j = R_j - w_j (Cauchy radii), R = 10 w. Exit 0 iff every row holds at --lnn (default 102.5) and --kappa (default 1.0001).
    Mutations: E1e6 (C_E x 10^6), --kappa=100 (a polydisc bound 10^2 times the real one): exit 1."""
    a0 = sys.argv
    sys.argv = [a0[0]]
    import b7_M3 as B7
    sys.argv = a0
    kd = B7.kdata(os.path.join(HERE, "data/A_M_box_M3_1e-10.json"))
    Y, YJ, Yg, w = kd["Y"], kd["YJ"], kd["Yg"], [float(x.upper()) for x in kd["widths"]]
    m = 4
    ab = lambda x: float(abs(x).upper())
    Ynorm = [sum(ab(Y[i, k]) for k in range(m)) for i in range(m)]
    c = [ab(Yg[i]) for i in range(m)]
    Esum = [sum(ab((1 if i == j else 0) - YJ[i][j]) * w[j] for j in range(m)) for i in range(m)]
    relmar = [1 - (c[i] + Esum[i]) / w[i] for i in range(m)]
    lnCE = float(OPTS.get("lnCE", "87.457")) + (math.log(1e6) if MUT == "E1e6" else 0.0)
    inv = float(OPTS.get("inv", "1.2365"))
    ell = [float(OPTS.get("ell1", "2.70e-6"))] * 2 + [float(OPTS.get("ell3", "6.91e-6"))] * 2
    R = [float(OPTS.get("Ro", "1e-9"))] * 2 + [float(OPTS.get("Ri", "4e-15"))] * 2
    dq = sum(w[j] / (R[j] - w[j]) for j in range(m))
    ln = float(OPTS.get("lnn", "102.5"))
    kap0 = float(OPTS.get("kappa", "1.0001"))

    def margins(lnx, kap, conservative=False):
        En = math.exp(lnCE - lnx)
        out = []
        for i in range(m):
            q = Ynorm[i] * max(ell) * inv * En if conservative else sum(ab(Y[i, k]) * ell[k] * inv * En for k in range(m))
            out.append((relmar[i], q / w[i], q * kap * dq / w[i], relmar[i] - q / w[i] * (1 + kap * dq)))
        return out
    print(f"A(3) box: w = {w}, ||Y_i||_1 = {['%.4g' % x for x in Ynorm]}, margins without Q {['%.4f' % x for x in relmar]}; sum_j w_j/r_j = {dq:.4f}")
    print(f"ln n = {ln}: E_n = e^{lnCE - ln:.3f} = {math.exp(lnCE - ln):.3e}; Q_nu = l~_nu {inv} E_n = {['%.3e' % (e * inv * math.exp(lnCE - ln)) for e in ell[::2]]}")
    for kap in (1.0, 1.0001, 1.0025, 10.0, 31.0, 100.0):
        mg = margins(ln, kap)
        print(f"  kappa {kap:g}: " + "; ".join(f"row {i}: {r[0]:.4f} - real {r[1]:.4f} - Cauchy {r[2]:.4f} = {r[3]:+.4f}" for i, r in enumerate(mg)))
    for i in range(m):
        r = margins(ln, 1.0)[i]
        print(f"  row {i}: kappa that exhausts it at ln n = {ln}: {(r[0] - r[1]) / (r[1] * dq):.4g}")
    for cons in (False, True):
        thr = {}
        for kap in (1.0, 1.0001, 1.0025, 10.0, 100.0):
            thr[kap] = next((90 + t * 0.005 for t in range(0, 14001) if all(r[3] > 0 for r in margins(90 + t * 0.005, kap, cons))), float('nan'))
        print(f"  smallest ln n of Krawczyk (K(B) in int B), {'every row with the largest l~ (b7_core)' if cons else 'componentwise Q'}: "
              + ", ".join(f"kappa {k:g}: {v:.3f}" for k, v in thr.items()))
    ok = all(r[3] > 0 for r in margins(ln, kap0))
    print(f"Krawczyk at ln n = {ln}, kappa = {kap0:g}: {'every row holds' if ok else 'a row FAILS'}")
    return 0 if ok else 1


def cmd_compare():
    """my point values against the author's polydisc record of the label flow (--rec=flow_cx_2e-9_0.00855.json, the file of b7_M3_complex.sh):
    ||R~||, ||(I+R~)^-1||, Sigma below the record's bounds, and the 4 x 4 matrix V (I + R~) V^-1 inside the record's ball entry by entry
    (distance <= sqrt 2 x the stored radius, as flowcmp: the record stores max(Re rad, Im rad)). --pts=a.json,b.json (the sets of `run`, not
    the centre or the derivative points). --mutate=rec1e-3 lowers every bound and radius of the record by 1e-3 of itself: exit 1."""
    rec = json.load(open(OPTS["rec"]))
    f = 1 - 1e-3 if MUT == "rec1e-3" else 1.0
    bad, worst, n = [], 0.0, 0
    for fn in OPTS["pts"].split(","):
        d = json.load(open(fn))
        d.pop("_meta", None)
        for k, r in d.items():
            if k in ("centre", "d0", "d1", "d2", "d3") or ("only" in OPTS and k not in OPTS["only"].split(",")):
                continue
            n += 1
            for key, rk in (("normR", "norm_R"), ("norminv", "norm_IR_inv"), ("Sigma", "Sigma")):
                if r[key] > rec[rk] * f:
                    bad.append((os.path.basename(fn), k, key, r[key], rec[rk] * f))
            mine = np.array([[complex(*c) for c in row] for row in r["raw"]])
            mid = np.array([[complex(*c) for c in row] for row in rec["raw_mid"]])
            rad = np.array(rec["raw_rad"]) * f * math.sqrt(2)
            ratio = float(np.max(np.abs(mine - mid) / rad))
            worst = max(worst, ratio)
            if ratio > 1:
                bad.append((os.path.basename(fn), k, "raw entry", ratio, 1.0))
    print(f"{n} points against {os.path.basename(OPTS['rec'])} (bounds x {f}): ||R|| <= {rec['norm_R'] * f:.9f}, ||(I+R)^-1|| <= {rec['norm_IR_inv'] * f:.9f}, "
          f"Sigma <= {rec['Sigma'] * f:.9f}; largest entry distance / (sqrt 2 radius) = {worst:.4g}; {len(bad)} violations"
          + (": " + "; ".join(f"{a}:{b} {c} {d_:.9g} > {e:.9g}" for a, b, c, d_, e in bad[:4]) if bad else ""))
    return 1 if bad else 0


def cmd_frame():
    """the frame of G at complex points (no flow: 0.3 s a point) against the polydisc record's `frame` (--rec=seg_cx_2e-9_0.00855.json): ||V||,
    ||V^-1|| (row sums), mu_hi, delta = mu_hi - mu_lo at or below the record's, mu_lo at or above. --set=base|small|big (the phases of `run`,
    scaled by --scale of 2e-9: 1, 250, 1000), --mutate=rec1e-3 (the record's numbers lowered / raised by 1e-3 of themselves): exit 1."""
    rec = json.load(open(OPTS["rec"]))["frame"]
    f = 1e-3 if MUT == "rec1e-3" else 0.0
    sc = {"base": 1.0, "small": 250.0, "big": 1000.0}[OPTS.get("set", "base")]
    bad, n = [], 0
    for k, d in point_sets("base").items():
        if k[0] not in "pc":
            continue
        dd = [(x * sc, y * sc) for x, y in d]
        m = Model(dd)
        nV, nVi = norm_inf(m.V), norm_inf(m.Vi)
        mu_hi, mu_lo = float(m.lam.real.max()), float(m.lam.real.min())
        n += 1
        for nm, v, bound, lo in (("nV", nV, rec["nV"], False), ("nVi", nVi, rec["nVi"], False), ("mu_hi", mu_hi, rec["mu_hi"], False),
                                 ("delta", mu_hi - mu_lo, rec["delta"], False), ("mu_lo", mu_lo, rec["mu_lo"], True)):
            lim = bound * (1 + f) if lo else bound * (1 - f)
            if (v < lim) if lo else (v > lim):
                bad.append((k, nm, v, lim))
    print(f"{n} points of the set {OPTS.get('set', 'base')} against {os.path.basename(OPTS['rec'])} frame (nV {rec['nV']:.9f}, nVi {rec['nVi']:.9f}, mu_hi "
          f"{rec['mu_hi']:.9f}, mu_lo {rec['mu_lo']:.9f}, delta {rec['delta']:.9f}); {len(bad)} violations"
          + (": " + "; ".join(f"{a} {b} {c:.9f} vs {d_:.9f}" for a, b, c, d_ in bad[:3]) if bad else ""))
    return 1 if bad else 0


def main():
    if CMD == "run":
        return cmd_run()
    if CMD == "frame":
        return cmd_frame()
    if CMD == "compare":
        return cmd_compare()
    if CMD == "krawczyk":
        return cmd_krawczyk()
    return cmd_analyze()


if __name__ == "__main__":
    sys.exit(main())
