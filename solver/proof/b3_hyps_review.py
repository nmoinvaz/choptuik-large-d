#!/usr/bin/env python3
"""Independent review of proof/B3_hyps.md (#364): my own programs for H10 (sigma), H8's integral lemma, the degree test at the new
constants, the descent of (M) over n, and the symmetry A1/A2. Written without opening b3_hyps_check.py's code for these parts.
  python3 b3_hyps_review.py sigma  [--run=DIR] [--nt=200] [--mutate=entry|gap|norm]
  python3 b3_hyps_review.py intlemma [--mutate=qlow]
  python3 b3_hyps_review.py n0     [--run=DIR] [--mutate=sigma|tail]
  python3 b3_hyps_review.py descent [--run=DIR] [--mutate=scale|n1]
  python3 b3_hyps_review.py sym    [--run=DIR] [--mutate=entry|tailsym]
--run=DIR is the chain's run folder (records of b3_chain.sh; default: this folder). `intlemma`, `n0` read DIR/author_ell.json (b3_hyps_check.py ell --json=...), `descent`
reads DIR/author_s1_96.json (b3_hyps_check.py s1 --nth=96 --nr=6 --json=...), or --ell=, --s1=. `n0` also prints the scans of b7_M3_check.py b7 --lo=99 --hi=104 --step=0.01
written as DIR/mine_rv3_{old,tail,flowonly}_fine.json when they exist. `b7new --L=a,b` (or --selftest) runs b7_M3.py's b7 with its l~ rows replaced; run it in DIR.
Needs python-flint 0.9.0, mpmath, numpy, scipy; no 80-bit longdouble. Exit 1 when a check fails (a mutation must give 1)."""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
MUT = OPTS.get("mutate")
RUN = OPTS.get("run", os.path.join(HERE, ""))
FAILS = []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        FAILS.append(msg)
    return ok


def jload(name):
    return json.load(open(os.path.join(RUN, name)))


# ---------------------------------------------------------------------------------------------------------------------
# the real-linear map L_t : x = k_+ in C^2 -> [(I + t M) k]_+ with k antisymmetric, k_{-nu} = -conj(k_nu); order (-3,-1,1,3)
# ---------------------------------------------------------------------------------------------------------------------
def real_rep_float(M, t):
    """4x4 real matrix of x -> [(I + tM)k(x)]_+ on (Re x1, Im x1, Re x2, Im x2), x = (k_1, k_3). Built by applying the map to basis vectors."""
    R = np.zeros((4, 4))
    for c in range(4):
        x = np.zeros(2, complex)
        x[c // 2] = 1 if c % 2 == 0 else 1j
        k = np.array([-np.conj(x[1]), -np.conj(x[0]), x[0], x[1]])
        y = ((np.eye(4) + t * M) @ k)[2:]
        R[:, c] = [y[0].real, y[0].imag, y[1].real, y[1].imag]
    return R


def inv_norm_float(R):
    """||R^-1|| for |x|_inf = max_j |x_j| (modulus), x in C^2, by the support function: max_i max_theta sum_j |A'_ij + e^{2 i theta} conj(B'_ij)|"""
    Ri = np.linalg.inv(R)
    return norm_from_real(Ri)


def norm_from_real(Ri, nth=3601):
    A = np.zeros((2, 2), complex)
    B = np.zeros((2, 2), complex)
    for i in range(2):
        for j in range(2):
            rr, ri, ir, ii = Ri[2 * i, 2 * j], Ri[2 * i, 2 * j + 1], Ri[2 * i + 1, 2 * j], Ri[2 * i + 1, 2 * j + 1]
            A[i, j] = (rr + ii) / 2 + 1j * (ir - ri) / 2
            B[i, j] = (rr - ii) / 2 + 1j * (ir + ri) / 2
    th = np.linspace(0, np.pi, nth)
    best = 0.0
    for i in range(2):
        s = np.zeros_like(th)
        for j in range(2):
            s += np.abs(A[i, j] + np.exp(2j * th) * np.conj(B[i, j]))
        best = max(best, s.max())
    return best


def load_M(M_mut=None):
    f = jload("j1_close_M3_flow_0.00855.json")
    mid = np.array([[complex(*f["raw_mid"][i][j]) for j in range(4)] for i in range(4)])
    rad = np.array(f["raw_rad"], float)
    return f, mid - np.eye(4), rad


def cmd_sigma():
    from flint import arb, acb, arb_mat, ctx, fmpq
    ctx.prec = 200
    f, Mm, rad = load_M()
    if MUT == "entry":
        Mm[3, 2] = -Mm[3, 2]
    nt = int(OPTS.get("nt", "200")) if MUT != "norm" else 20
    # 1. antisymmetry of the flow's matrix: M[-a,-b] = conj M[a,b], i.e. M = J conj(M) J with J the reversal
    J = np.eye(4)[::-1]
    asym = np.abs(Mm - J @ Mm.conj() @ J).max()
    check(asym < 1e-12, f"S1 stored M_f has M[-a,-b] = conj M[a,b]: {asym:.2e} (entry radii {rad.min():.1e} to {rad.max():.1e})")
    # 1b. planted: my supremum norm of the inverse equals a brute-force minimum of |Lx|/|x| on random real 4x4 maps
    rng = np.random.default_rng(5)
    gapn = 0.0
    for _ in range(4):
        R = rng.normal(size=(4, 4))
        xs = rng.normal(size=(40000, 4))
        z = xs[:, 0] + 1j * xs[:, 1], xs[:, 2] + 1j * xs[:, 3]
        sc = np.maximum(np.abs(z[0]), np.abs(z[1]))
        y = xs @ R.T
        yy = np.maximum(np.hypot(y[:, 0], y[:, 1]), np.hypot(y[:, 2], y[:, 3]))
        brute = (yy / sc).min()
        from scipy.optimize import minimize
        fr = lambda v: (lambda y_: max(np.hypot(y_[0], y_[1]), np.hypot(y_[2], y_[3])) / max(np.hypot(v[0], v[1]), np.hypot(v[2], v[3])))(R @ v)
        for i0 in np.argsort(yy / sc)[:12]:
            brute = min(brute, minimize(fr, xs[i0], method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000)).fun)
        exact = 1 / inv_norm_float(R)
        gapn = max(gapn, brute - exact)
        if MUT == "planted":
            exact *= 1.1
        gapn = max(gapn, exact - brute - 1e-9) if exact > brute + 1e-9 else gapn
    check(0 <= gapn < 5e-2 if MUT != "planted" else gapn < 1e-9, f"S0 planted: 1/||R^-1|| (support function) against a brute-force minimum of |Rx|/|x| on 4 random maps: gap {gapn:.1e}")
    # 2. my sigma_t in float64, true norm, 801 values of t
    ts = np.linspace(0, 1, 801)
    sg = [1 / inv_norm_float(real_rep_float(Mm, t)) for t in ts]
    smin_true = min(sg)
    print(f"   float64, true norm: sigma_t over 801 t: min {smin_true:.5f} at t = {ts[int(np.argmin(sg))]:.4f}; sigma_0 {sg[0]:.5f}, sigma_1 {sg[-1]:.5f}")
    check(abs(sg[0] - 1.0) < 1e-6, f"S2 sigma_0 = 1 (L_0 is the identity): {sg[0]:.8f}")
    # 3. rigorous: ball entries, t in nt exact closed intervals, Neumann step from the midpoint
    Mb = [[acb(arb(Mm[i, j].real, rad[i, j]), arb(Mm[i, j].imag, rad[i, j])) for j in range(4)] for i in range(4)]

    def ball_real_rep(t):
        """arb 4x4 of x -> [(I + t M) k(x)]_+ : t an arb (exact rational ball)"""
        Rm = arb_mat(4, 4)
        for c in range(4):
            xs = [acb(0), acb(0)]
            xs[c // 2] = acb(1 if c % 2 == 0 else 0, 0 if c % 2 == 0 else 1)
            k = [-xs[1].conjugate(), -xs[0].conjugate(), xs[0], xs[1]]
            for i in (2, 3):
                y = k[i] + t * sum((Mb[i][j] * k[j] for j in range(4)), acb(0))
                Rm[2 * (i - 2), c] = y.real
                Rm[2 * (i - 2) + 1, c] = y.imag
        return Rm

    def ball_norm(Ri):
        """upper bound of the sup-modulus operator norm of x -> A x + B conj x: max_i sum_j (|A_ij| + |B_ij|) (semi-axis sum)"""
        best = arb(0)
        for i in range(2):
            s = arb(0)
            for j in range(2):
                rr, ri, ir, ii = Ri[2 * i, 2 * j], Ri[2 * i, 2 * j + 1], Ri[2 * i + 1, 2 * j], Ri[2 * i + 1, 2 * j + 1]
                Aij = acb((rr + ii) / 2, (ir - ri) / 2)
                Bij = acb((rr - ii) / 2, (ir + ri) / 2)
                s += abs(Aij).upper() + abs(Bij).upper()
            best = s if s.upper() > best.upper() else best
        return best.upper()

    # operator norm of x -> [M k(x)]_+ (the derivative of L_t in t)
    Nrm = ball_norm_of_N = None
    Rn = arb_mat(4, 4)
    for c in range(4):
        xs = [acb(0), acb(0)]
        xs[c // 2] = acb(1 if c % 2 == 0 else 0, 0 if c % 2 == 0 else 1)
        k = [-xs[1].conjugate(), -xs[0].conjugate(), xs[0], xs[1]]
        for i in (2, 3):
            y = sum((Mb[i][j] * k[j] for j in range(4)), acb(0))
            Rn[2 * (i - 2), c] = y.real
            Rn[2 * (i - 2) + 1, c] = y.imag
    Nrm = ball_norm(Rn)
    print(f"   ||x -> [M_f k(x)]_+|| <= {float(Nrm):.4f} (balls, semi-axis sum)")
    h = fmpq(1, 2 * nt)
    worst = arb(0)
    cover_ok = True
    for k_ in range(nt):
        tc = arb(fmpq(2 * k_ + 1, 2 * nt))
        Ri = ball_real_rep(tc).inv()
        nI = ball_norm(Ri)
        hh = arb(h)
        den = 1 - nI * hh * Nrm
        up = nI / den if den > 0 else arb("inf")
        if MUT == "norm":
            up = nI
        worst = up if up.upper() > worst.upper() else worst
    smin = 1 / worst.upper()
    print(f"   rigorous sigma_min over [0,1], {nt} intervals, midpoint inverse + Neumann step: {float(smin.lower()):.5f}")
    check(float(smin.lower()) > 0.806 and float(smin.lower()) <= smin_true + 1e-9, f"S3 sigma_min (own, balls) {float(smin.lower()):.5f} > 0.806 and below the true float64 minimum {smin_true:.5f}")
    # 4. the author's intervals cover [0,1]: arb(mid, rad) with the doubles mid = (2k+1)/(2 nt), rad = 1/(2 nt)
    gaps = 0
    prev_hi = None
    for k_ in range(nt):
        if MUT == "gap" and k_ == 100:
            continue
        t = arb((2 * k_ + 1) / (2.0 * nt), 1 / (2.0 * nt))
        lo, hi = t.lower(), t.upper()
        if prev_hi is None:
            if not (lo <= 0):
                gaps += 1
        elif not (lo <= prev_hi):
            gaps += 1
        prev_hi = hi
    if not (prev_hi >= 1):
        gaps += 1
    check(gaps == 0, f"S4 the author's {nt} t-balls arb(mid, rad) from doubles cover [0, 1] with no gap (gaps found: {gaps})")
    # 5. mu, slow start, the degree constant
    f_ = f
    eps = list(jload("j1_close_M3_eps.json")["rows"].values())[0]
    print(f"   eps_L = {eps['epsL']:.6f} (= exp(int_0^z_s g) - 1, int_g = {eps['int_g']:.6f}: {math.exp(eps['int_g']) - 1:.6f})")
    check(abs(math.exp(eps["int_g"]) - 1 - eps["epsL"]) < 1e-9, "S5 eps_L = exp(int g) - 1 for the record's int g")
    return 1 if FAILS else 0


# ---------------------------------------------------------------------------------------------------------------------
# H8: the integral lemma, my own pt, pc, and the sum l~ = l0 (1 + R) + rest from the author's record
# ---------------------------------------------------------------------------------------------------------------------
def cmd_intlemma():
    import mpmath as mp
    mp.mp.dps = 40
    # 1. int_0^z e^{-1/2t} t^q dt <= 2 z^(q+2) e^{-1/2z}, exactly when q + 2 >= 0 (substitute s = 1/t: int_{1/z}^inf e^{-s/2} s^{-(q+2)} ds)
    qs = [-2, -1.5, -1, 0, 1, 1.2176, 1.237, 2, 5]
    zs = ["1e-4", "5.04e-4", "0.00855", "0.05", "0.5", "5"]
    if MUT == "qlow":
        qs = [-3, -2.5]
    worst = 0
    for q in qs:
        for zz in zs:
            z = mp.mpf(zz)
            I = mp.quad(lambda t: mp.exp(-1 / (2 * t)) * t ** q, [0, z / 4, z / 2, z])
            B = 2 * z ** (q + 2) * mp.exp(-1 / (2 * z))
            worst = max(worst, I / B)
    check(worst <= 1 + 1e-15, f"I1 int_0^z e^(-1/2t) t^q dt / (2 z^(q+2) e^(-1/2z)) <= 1 for q in {qs[0]}..{qs[-1]}, z in 1e-4..5: largest ratio {float(worst):.6f}")
    # 2. the exponents the chain uses: q = Re lambda_j - 1 (p~ has dt/(2t)) and q = mu_- + 1 (psi_C): both need q + 2 >= 0
    eps = list(jload("j1_close_M3_eps.json")["rows"].values())[0]
    flow = jload("j1_close_M3_flow_0.00855.json")
    re_lam = [float(mp.mpf(a.strip("[]").split("+/-")[0])) for a, b in flow["lam"]]
    qmin = min(re_lam) - 1
    check(qmin + 2 >= 0 and abs(min(re_lam) - eps["mu_lo"]) < 1e-6, f"I2 the lemma's range holds for the label exponents: min Re lambda = {min(re_lam):.7f}, q = Re lambda - 1 = {qmin:.4f}, q + 2 = {qmin + 2:.4f} >= 0 (record's mu_lo {eps['mu_lo']:.7f})")
    # 3. int_0^u* g, A, pt, pc from the record's sups, own V from the generator at the box centre
    seg = jload("j1_close_M3_seg_0.00855.json")
    sp, fr = seg["sups"], seg["frame"]
    u = mp.mpf("0.00855")
    d = mp.mpf(fr["delta"])
    intg = (mp.mpf(sp["gF"]) + mp.mpf(sp["gP"])) * u ** (1 - d) / (1 - d) + 2 * mp.mpf(sp["gC"]) * mp.mpf(sp["kP"]) * mp.exp(mp.mpf(sp["kC"]) * u) * u ** (3 - d) / (3 - d)
    A = mp.exp(intg)
    bx = jload("data/A_M_box_M3_1e-10.json")
    p = [float(mp.mpf(x)) for x in bx["p"]]
    w = 2 * np.pi / 1.64389375 * p[1]
    odd = [-3, -1, 1, 3]
    P0 = {1: -1j * p[0], -1: 1j * p[0], 3: -1j * p[2] + p[3], -3: 1j * p[2] + p[3]}
    E = {}
    for a in odd:
        for b in odd:
            E[a + b] = E.get(a + b, 0) + P0[a] * P0[b]
    G = np.array([[(E.get(a - b, 0) / 4 if abs(a - b) <= 4 else 0) - ((1.5 + 1j * a * w) if a == b else 0) for b in odd] for a in odd])
    ev, Vm = np.linalg.eig(G)
    Vm = Vm / np.linalg.norm(Vm, axis=0)
    lo_ = min(ev.real)
    pt = max(sum(abs(Vm[m, j]) * float(A) * np.exp(-1 / (2 * 0.00855)) * 0.00855 ** (ev[j].real + 1) for j in range(4)) for m in range(4))
    if MUT == "q":
        pt = max(sum(abs(Vm[m, j]) * float(A) * np.exp(-1 / (2 * 0.00855)) * 0.00855 ** (ev[j].real - 1) for j in range(4)) for m in range(4))
    pc = 2 * float(mp.exp(mp.mpf(sp["kC"]) * u)) * sp["kP"] * float(A) * 0.00855 ** (lo_ + 3) * np.exp(-1 / (2 * 0.00855))
    ref = json.load(open(OPTS.get("ell", os.path.join(RUN, "author_ell.json"))))
    print(f"   own: int_0^u* g = {float(intg):.4f}, A = {float(A):.4f}, |psi_P| <= {pt:.4e}, |psi_C| <= {pc:.4e} per unit label; author's {ref['A']:.4f}, {ref['pt']:.4e}, {ref['pc']:.4e}")
    check(abs(float(A) / ref["A"] - 1) < 1e-3 and abs(pt / ref["pt"] - 1) < 5e-3 and abs(pc / ref["pc"] - 1) < 5e-3,
          f"I3 my A, psi_P, psi_C bounds equal the author's to 0.5 %: ratios {float(A) / ref['A']:.5f}, {pt / ref['pt']:.5f}, {pc / ref['pc']:.5f}")
    # 4. the sum: l~ = l0 (1 + ||R||) + rest; the stored (flow, tail) values; effect on ln n0 of the tail row
    Rn = flow["norm_R"]
    Rt = Rn + eps["epsL"] * (1 + Rn)
    ok = True
    for r in ref["rows"]:
        lf = r["l0"] * (1 + Rn) + r["rest_direct"]
        lt = r["l0"] * (1 + Rt) + r["rest_direct"]
        ok &= abs(lf / r["ell_flow"] - 1) < 1e-9 and abs(lt / r["ell_tail"] - 1) < 1e-9
        print(f"   nu = {r['nu']}: l0 {r['l0']:.4e} rest {r['rest_direct']:.4e} (rest/l0 = {r['rest_direct'] / r['l0']:.3f}); l~ flow {lf:.4e}, with tail {lt:.4e}")
    check(ok, f"I4 l~ = l0 (1 + ||R~||) + rest with ||R~|| = {Rn:.4f} (flow), {Rt:.4f} (tail): the author's rows reproduce")
    return 1 if FAILS else 0


# ---------------------------------------------------------------------------------------------------------------------
# the degree test at the new constants
# ---------------------------------------------------------------------------------------------------------------------
def frame_norms():
    import mpmath as mp
    bx = jload("data/A_M_box_M3_1e-10.json")
    p = [float(mp.mpf(x)) for x in bx["p"]]
    w = 2 * np.pi / 1.64389375 * p[1]
    odd = [-3, -1, 1, 3]
    P0 = {1: -1j * p[0], -1: 1j * p[0], 3: -1j * p[2] + p[3], -3: 1j * p[2] + p[3]}
    E = {}
    for a in odd:
        for b in odd:
            E[a + b] = E.get(a + b, 0) + P0[a] * P0[b]
    G = np.array([[(E.get(a - b, 0) / 4 if abs(a - b) <= 4 else 0) - ((1.5 + 1j * a * w) if a == b else 0) for b in odd] for a in odd])
    ev, V = np.linalg.eig(G)
    V = V / np.linalg.norm(V, axis=0)
    Vi = np.linalg.inv(V)
    return np.abs(V).sum(1).max(), np.abs(Vi).sum(1).max(), np.abs(V[2:]).sum(1).max()


def cmd_n0():
    res = jload("b7_M3_result_Tustar.json")
    flow = jload("j1_close_M3_flow_0.00855.json")
    eps = list(jload("j1_close_M3_eps.json")["rows"].values())[0]
    nV, nVi, nVp = frame_norms()
    epsL = eps["epsL"] * (0.0 if MUT == "tail" else 1.0)
    mu = nV * epsL * nVi
    _, Mm, rad = load_M()
    sig_true = min(1 / inv_norm_float(real_rep_float(Mm, t)) for t in np.linspace(0, 1, 801))
    sig_own = float(OPTS.get("sigma", "0.81191"))                 # my rigorous value of `sigma`
    if MUT == "sigma":
        sig_own = 0.95
    dstart = flow["wP_at_z1"] * eps["sP"] + flow["Xi_at_z1"] * eps["sC"]
    delta = (flow["Sigma"] + epsL * (1 + flow["Sigma"])) * dstart * (1 + epsL) * nV * nVi
    lnCE, mbd = res["lnCE"], res["mbd"]
    ell = json.load(open(OPTS.get("ell", os.path.join(RUN, "author_ell.json"))))
    Lold = res["Nl"]
    Lflow = max(r["ell_flow"] for r in ell["rows"])
    Ltail = max(r["ell_tail"] for r in ell["rows"])
    f = lambda L, sg, dl: lnCE + math.log(nV) + math.log(L) + math.log(nVi) - math.log((1 - mu) * sg - dl) - math.log(mbd)
    print(f"   mine: ||V|| {nV:.9f}, ||V^-1|| {nVi:.9f}, mu {mu:.5f}, slow start {delta:.2e}; sigma own {sig_own:.5f}, true {sig_true:.5f}; ln C_E {lnCE:.4f}, m_d {mbd:.4e}")
    rows = [("B7 as coded (row sum, flow only)", lnCE + math.log(nV) + math.log(Lold) + math.log(nVi) - math.log(1 - res["rho_Rk"]) - math.log(mbd)),
            ("exact sigma (own), tail, L = stored flow-only", f(Lold, sig_own, delta)),
            ("exact sigma (own), tail, L = stored + tail 6.91e-6", f(6.91e-6, sig_own, delta)),
            ("exact sigma (own), tail, L = new flow-only", f(Lflow, sig_own, delta)),
            ("exact sigma (own), tail, L = new with tail", f(Ltail, sig_own, delta)),
            ("true norm (float64), tail, L = new with tail", f(Ltail, sig_true, delta))]
    for nm, v in rows:
        print(f"   ln n0 (degree) {v:8.3f}   {nm}")
    check(abs(rows[0][1] - res["ln_n0_degree"]) < 0.05, f"N1 B7 as coded: continuous {rows[0][1]:.3f} against the grid value {res['ln_n0_degree']} (grid step 0.05)")
    rv = [json.load(open(os.path.join(RUN, x))) for x in ("mine_rv3_old_fine.json", "mine_rv3_tail_fine.json", "mine_rv3_flowonly_fine.json") if os.path.exists(os.path.join(RUN, x))]
    if len(rv) == 3:
        for nm, r in zip(("RV3 stored L", "RV3 new L with tail", "RV3 new L flow-only"), rv):
            print(f"   {nm}: Krawczyk {r['ln_n0_krawczyk']:.2f}, degree {r['ln_n0_degree']:.2f}, ln C7 {r['ln_C7']:.3f}, sigma used 0.8059 (balls, grid 100)")
        check(abs(rv[1]["ln_n0_degree"] - rows[4][1]) < 0.12 and rv[1]["ln_n0_degree"] > rows[4][1] - 0.02,
              f"N2 the second reader's scan (sigma 0.8059) with the new L: {rv[1]['ln_n0_degree']:.2f}, my continuous value with sigma {sig_own:.5f}: {rows[4][1]:.3f} (the scan's sigma is lower, so it must not be below mine)")
    check(rows[4][1] < rows[1][1] and rows[4][1] > 101.0, f"N3 the new constants lower ln n0: {rows[1][1]:.3f} -> {rows[4][1]:.3f}")
    check(rows[4][1] > 100.0 + 0.5, f"N4 ln n0 stays above 100 + 0.5: the chain's records are certified from ln n = 100 (H2's chain, region), so ln n0 = max(100, degree, Krawczyk) = {max(100, rows[4][1]):.2f}")
    return 1 if FAILS else 0


def cmd_b7new():
    """B7 (b7_M3.py's own test: row sum, flow only) with its l~ replaced by the new values: --L=a,b"""
    argv = sys.argv
    sys.argv = [argv[0], "b7", "--M=3", "--adj=b7_M3_adj_M3_0.00855.json", "--lnmin=100", "--kappa=1.0001", "--chain=0.0033,0.0048,0.00855", "--chain_lnn=100",
                "--chain_anchor=0.0026", "--paths=b7_M3_path_far.json"]
    sys.path.insert(0, HERE)
    import b7_M3 as B
    from flint import arb
    sys.argv = argv
    if "selftest" in OPTS:
        Ls = [x * (10 if MUT == "L10" else 1) for x in json.load(open("b7_M3_result_Tustar.json"))["Nl_rows"]]
    else:
        Ls = [float(x) for x in OPTS["L"].split(",")]
    orig = B.ell_bound_M3

    def patched(*a, **k):
        ev = orig(*a, **k)
        ev["rows"] = [dict(r, tot=arb(Ls[i])) for i, r in enumerate(ev["rows"])]
        return ev
    B.ell_bound_M3 = patched
    B.OPTS.update({"chain": "0.0033,0.0048,0.00855", "chain_lnn": "100", "chain_anchor": "0.0026", "paths": "b7_M3_path_far.json"})
    res = B.cmd_b7("b7_M3_adj_M3_0.00855.json", os.path.join(HERE, "data/A_M_box_M3_1e-10.json"), "0.00855", 1.0001, 100.0)
    print(json.dumps({k: res[k] for k in ("Nl", "Nl_rows", "ln_n0_krawczyk", "ln_n0_degree", "ln_n0", "lnC7")}))
    if "selftest" in OPTS:
        check(res["ln_n0_degree"] == 102.5 and res["ln_n0_krawczyk"] == 100.7 and abs(res["lnC7"] - 77.5504) < 1e-3,
              f"B1 stored L reproduces the stored B7 (102.5, 100.7, 77.550): {res['ln_n0_degree']}, {res['ln_n0_krawczyk']}, {res['lnC7']:.4f}")
        return 1 if FAILS else 0
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"), indent=1)
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# the descent of (M) over n at the three stages
# ---------------------------------------------------------------------------------------------------------------------
def cmd_descent():
    s1 = json.load(open(OPTS.get("s1", os.path.join(RUN, "author_s1_96.json"))))["rows"]
    reg = jload("j1_close_M3_region_Tustar_L100.json")["stages"]
    h2 = jload("b7_M3_h2_chain_Tustar.json")
    row = next(r for r in h2["rows"] if abs(r["lnn"] - 100) < 1e-9 and r["closes"])
    L0 = 100.0
    print("   stage  t        c       ln n1(S1)  region@e^100: arc / spiral / real (ln boundary/half ball)   H2 need/pad@e^100")
    ok = True
    for st, rg, h in zip(s1, reg, row["stages"]):
        n1 = st["ln_n1"]
        # boundary pieces at ln n in [L0, max(L0, n1)]: arc and spiral scale as e^-(ln n - L0); the real piece is bounded by the pad, not smaller
        lns = np.linspace(L0, max(L0, n1), 400)
        if MUT == "scale":
            arc = rg["ln_arc"] + (lns - L0)
        else:
            arc = rg["ln_arc"] - (lns - L0)
        spi = rg["ln_path"] - (lns - L0)
        real = np.full_like(lns, rg["ln_real"])
        need = np.log(h["need_over_pad"]) - (lns - L0)
        good = max(arc.max(), spi.max(), real.max()) < 0 and need.max() < 0
        # (S1) at n1: ln(bound/ball) falls one for one with ln n
        s1_at = st["ln_bound_over_ball_at_L0"] - (n1 - L0)
        if MUT == "n1":
            s1_at = st["ln_bound_over_ball_at_L0"] - (127.3 - L0)
        ok &= good and s1_at <= 0.05
        print(f"   {st['t']:<8} {st['c']:<7.4f} {n1:8.2f}   {rg['ln_arc']:8.1f} / {rg['ln_path']:7.1f} / {rg['ln_real']:7.1f}   {h['need_over_pad']:.3f}   "
              f"S1 bound/ball at n1: e^{s1_at:+.2f}; descent range [e^{L0:g}, e^{max(L0, n1):.1f}]: boundary max e^{max(arc.max(), spi.max(), real.max()):.1f}")
    check(ok, "D1 each stage: (S1) closes at its n1 and the three boundary bounds stay below half the ball over [e^100, e^n1]")
    # n1 against the ln n at which the other links start: every link of the chain is certified from ln n = 100 (J4 to J11) or earlier
    check(all(r["lnn"] >= 100 for r in h2["rows"] if r["closes"]), "D2 the H2 chain's closing rows start at ln n >= 100")
    # stage ordering: stage i's bridge reads stage i - 1's value on [s0, t_{i-1}]; the regions are nested
    alpha = math.pi / 2 + 0.3
    g = lambda t, c, th: t * math.exp(-c * th)
    nested = all(g(s1[i]["t"], s1[i]["c"], th) >= g(s1[i - 1]["t"], s1[i - 1]["c"], th) - 1e-15 for i in (1, 2) for th in np.linspace(0, alpha, 400))
    check(nested, "D3 R_1 inside R_2 inside R_3 (g_i(theta) increases with i on [0, alpha])")
    # the corner ratio of the last stage against lemma S's edge, and the region record's own tiling (the sliver)
    edge = 0.110 ** 2 * math.sin(math.pi / 4)
    ratio = max(g(0.00855, s1[2]["c"], th) / (0.110 ** 2 * math.sin(th + math.pi / 4)) for th in np.linspace(0, alpha, 4001))
    print(f"   max g/D-edge of stage 3 over theta: {ratio:.4f} (record `region`: {reg[2]['domain_ratio']:.4f}; the s1 tiling: {s1[2]['ratio_D']:.4f})")
    check(abs(ratio - s1[2]["ratio_D"]) < 2e-3 and ratio < 1, f"D4 stage 3 lies in lemma S's domain with ratio {ratio:.4f} < 1 (the `region` record's cells stop at g(theta_2) and miss it: {reg[2]['domain_ratio']:.4f})")
    return 1 if FAILS else 0


# ---------------------------------------------------------------------------------------------------------------------
# H9: my own states, the second symmetry, and where the real axis matters
# ---------------------------------------------------------------------------------------------------------------------
def cmd_sym():
    import mpmath as mp
    import random
    sys.path.insert(0, HERE)
    import b5_system as BS
    BS.set_M(3)
    ODD, EVEN = BS.ODD, BS.EVEN
    mp.mp.dps = 40
    rnd = random.Random(2026)
    cr = lambda: mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1))
    sg = lambda X: {m: mp.conj(X[-m]) for m in X} if MUT != "noreflect" else {m: mp.conj(v) for m, v in X.items()}
    sgE = (lambda X: {m: -mp.conj(X[-m]) for m in X}) if MUT == "evensign" else sg
    neg = lambda X: {m: -v for m, v in X.items()}
    w1 = w2 = w3 = mp.mpf(0)
    for _ in range(8):
        z = mp.mpc(rnd.uniform(0.001, 0.02), rnd.uniform(-0.02, 0.02))
        om = mp.mpf(rnd.uniform(0.5, 5))
        P = {m: 2 * cr() for m in ODD}
        Phi = {m: z * cr() for m in ODD}
        C = {k: (1 if k == 0 else 0) + z * cr() for k in EVEN}
        vt = {k: cr() for k in EVEN}
        for eps in (0, mp.mpf(rnd.uniform(1e-6, 1e-3))):
            mdl = BS.Model(om, eps, mp)
            fn = (lambda *a: mdl.f_eps(*a)) if eps else (lambda *a: mdl.f_0(*a))
            a = fn(z, P, Phi, C, vt)
            b = fn(mp.conj(z), sg(P), sg(Phi), sgE(C), sgE(vt))
            nc = 4 if eps else 3
            for i in range(nc):
                w1 = max(w1, max(abs(b[i][m] - (sg if i < 2 else sgE)(a[i])[m]) for m in b[i]))
            c = fn(z, neg(P), neg(Phi), C, vt)
            for i in range(nc):
                w2 = max(w2, max(abs(c[i][m] - (neg(a[i]) if i < 2 else a[i])[m]) for m in c[i]))
    check(w1 < 1e-30, f"Y1 f(sigma Y, zbar) = sigma f(Y, z) at 8 new complex states, f_0 and f_eps: {float(w1):.1e}")
    check(w2 < 1e-30, f"Y2 the second symmetry (-P, -Phi, C, vt) is also a symmetry of f: {float(w2):.1e}, so the equations alone do not fix sigma")
    # where the real axis matters: sigma z^{-G} = zbar^{-G} sigma; a complex z breaks the commutation, a real one keeps it
    import scipy.linalg as sl
    bx = jload("data/A_M_box_M3_1e-10.json")
    p = [float(mp.mpf(x)) for x in bx["p"]]
    w = 2 * np.pi / 1.64389375 * p[1]
    odd = [-3, -1, 1, 3]
    P0 = {1: -1j * p[0], -1: 1j * p[0], 3: -1j * p[2] + p[3], -3: 1j * p[2] + p[3]}
    E = {}
    for a in odd:
        for b in odd:
            E[a + b] = E.get(a + b, 0) + P0[a] * P0[b]
    G = np.array([[(E.get(a - b, 0) / 4 if abs(a - b) <= 4 else 0) - ((1.5 + 1j * a * w) if a == b else 0) for b in odd] for a in odd])
    J = np.eye(4)[::-1]
    sgG = np.abs(G - J @ G.conj() @ J).max()
    if MUT == "entry":
        G[0, 1] += 1e-3
    # sigma as an antilinear map v -> J conj(v): commutes with exp(-G ln z) iff J conj(exp(-G ln z)) J = exp(-G ln z)
    def comm(z):
        Zg = sl.expm(-G * np.log(z))
        return np.abs(J @ Zg.conj() @ J - Zg).max()
    cr_, cc = comm(0.003), comm(0.003 * np.exp(0.5j))
    check(np.abs(G - J @ G.conj() @ J).max() < 1e-12 and cr_ < 1e-9 * max(1, np.abs(sl.expm(-G * np.log(0.003))).max()),
          f"Y3 sigma G = G sigma ({sgG:.1e}) and sigma commutes with z^-G for real z: {cr_:.1e}; for z = 0.003 e^(0.5i) it does not: {cc:.1e}")
    check(cc > 1e-3 * cr_ + 1e-6 or cc > 1e-6, f"Y4 control: at a complex z the commutation fails ({cc:.1e}), so the label needs the real axis (it lives there)")
    return 1 if FAILS else 0


def main():
    cmds = dict(sigma=cmd_sigma, intlemma=cmd_intlemma, n0=cmd_n0, b7new=cmd_b7new, descent=cmd_descent, sym=cmd_sym)
    if CMD not in cmds:
        print(__doc__)
        return 2
    r = cmds[CMD]()
    print(("FAILED " + str(len(FAILS))) if FAILS else "all checks passed")
    return 1 if FAILS else r


if __name__ == "__main__":
    sys.exit(main())
