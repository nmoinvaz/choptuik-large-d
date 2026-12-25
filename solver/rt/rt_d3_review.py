"""Independent review of the claim that the RT field equations have no root at D = 3 itself (issues #1195, #1328;
notes/LOW_D_AT_3_review.md). Two parts, each with its own exit status:

    python3 solver/rt/rt_d3_review.py derive  [--mutate=wsign|w2|hcone|hdef|sing]
    python3 solver/rt/rt_d3_review.py numbers [--mutate=shift|win]

derive (sympy, about 1-2 min, run under ulimit -v 4500000). From EEG's Eq. (5) (rt_horizon.Omegas; rt_eqs_check.py checks it against
the covariant equations) with omega_i^+- = (s_i +- d_i)/2 and omega_1 = w, it solves the four xi-rows itself, sets D = 3 + eps^2 and
w = W / eps, and checks:
  1  the W row has no pole in eps; at eps = 0 it is linear and homogeneous in W; its full form is the note's R1t
  2  the rows R2, R3, R4, T2, T3, T4 of the note (with the eps terms of the old rows) equal the derived rows; no pole in eps
  3  from the definitions of EEG's Eq. (4) (zeta, Q, phi): s2 - s3 = 2 mu H_x / H, H = mu + Q xi^2; so with the W row
     (xi W / H)' = eps G / H exactly, G polynomial, and at eps = 0  xi W = A(t) H
  4  the cone: Omega_2^- at xi = 1 is W^2 + 2 eps h W + c, h = 2 mu - s2(1), c as the note's
  5  the leading balance of the eps = 0 rows for W, s_i ~ b / xi at the centre, d_i smaller: its algebraic solutions
numbers (numpy only): the range of c in rt_d3_profile.csv and its trend; the note's turning-point windows (rt_d3_fit.fold_fit, the same
law and code) against the nine newer solves below. Needs no long double.

Controls (each must exit 1): --mutate=wsign (s3 -> -s3 in Omega_1, a sign in the W row), w2 (W^2 dropped from R2: the
(D-3) w^2 term of Omega_2), hcone (the 2 eps h W term of the cone dropped), hdef (H = mu + Q xi instead of mu + Q xi^2),
sing (the amplitude a^2 = 8 mu^2 of the singular balance changed to 4 mu^2); for numbers: shift (one new Delta moved by 1e-3: the
agreement with the walk's rows fails), win (the refutation criterion run on a window made to fit the new rows: it must not refute).
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
BAD = []

# the nine newer solves (D - 3, Delta), 192 points unless marked; from the task message of the coordinator (t5), 2026-12-25
NEWER = [(9.7485e-6, 2.18569676934665850788, 192), (7.2052e-6, 2.26543788791834607022, 192),
         (6.981515451e-6, 2.27984638582348675261, 192), (6.8867e-6, 2.28681539162783, 192),
         (6.745737e-6, 2.29837732544011956334, 192), (6.704245e-6, 2.30209793469250447992, 128),
         (6.662881e-6, 2.30597098757020479662, 128), (6.621645e-6, 2.31000811317484962864, 128),
         (6.549790e-6, 2.31750791773512054575, 128)]


def report(label, ok, extra=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {label}" + (f": {extra}" if extra else ""), flush=True)
    if not ok:
        BAD.append(label)


# ------------------------------------------------------------------------------------------------ derive
def derive():
    import sympy as sp
    import rt_horizon as rh

    X, mu, D, eps = rh.X, rh.mu, sp.Symbol("D"), sp.Symbol("eps", positive=True)
    names = ("w", "s2", "d2", "s3", "d3", "s4", "d4")
    F, Ft, Fx = {}, {}, {}
    for n in names:
        F[n], Ft[n], Fx[n] = sp.symbols(f"{n} {n}t {n}x")
    W, Wx = sp.symbols("W Wx")
    w, s2, d2, s3, d3, s4, d4 = (F[n] for n in names)

    def Dop(sg, e):
        out = 0
        for n in names:
            out += sp.diff(e, F[n]) * (sg * Ft[n] + mu * (1 + sg * X) * Fx[n])
        return out

    om = {(i, sg): (F[f"s{i}"] + sg * F[f"d{i}"]) / 2 for i in (2, 3, 4) for sg in (1, -1)}
    Om = {}
    for sg in (1, -1):
        O = rh.Omegas(sg, w, {1: om[2, 1], -1: om[2, -1]}, {1: om[3, 1], -1: om[3, -1]}, {1: om[4, 1], -1: om[4, -1]}, Dop, D)
        if MUT == "wsign":
            O[0] = O[0].subs(s3, -s3, simultaneous=True)
        if MUT == "w2":
            O[1] = O[1] - X / 4 * (D - 3) * w**2
        Om[sg] = [sp.expand(e) for e in O]
    sub_eps = {D: 3 + eps**2}
    n2 = 1 + eps**2

    # ---- 1. the W row: Omega_1^+ + Omega_1^- has no w_t; solve it for w_x
    print("1. the W row")
    e1 = sp.expand(Om[1][0] + Om[-1][0])
    report("Omega_1^+ + Omega_1^- has no w_t", sp.simplify(sp.diff(e1, Ft["w"])) == 0)
    wx = sp.solve(e1, Fx["w"])[0]
    Wrow = sp.cancel(sp.together((eps * wx.subs(w, W / eps)).subs(sub_eps)))      # W_x = eps w_x
    report("W_x has no pole in eps", not Wrow.denom.has(eps) if hasattr(Wrow, "denom") else not sp.denom(Wrow).has(eps))
    R1t = sp.expand(sp.cancel(-(8 * mu / X) * (X * Wrow + n2 * W)))               # X W_x = -n2 W - X R1t / (8 mu)
    note_R1t = 2 * eps * W**2 + 2 * eps**3 * d2**2 - 4 * n2 * W * s2 + 4 * s3 * W + 4 * eps * d3 * d2 - 2 * eps * (s4**2 + d4**2)
    diff1 = sp.expand(R1t - note_R1t)
    report("derived R1t equals the note's R1t, term by term", diff1 == 0, "" if diff1 == 0 else f"difference {diff1}")
    R10 = sp.expand(R1t.subs(eps, 0))
    report("at eps = 0: R1t = 4 W (s3 - s2)", sp.expand(R10 - 4 * W * (s3 - s2)) == 0, f"R1t(eps=0) = {R10}")
    free = sp.expand(R10.subs(W, 0))
    report("at eps = 0 the W row is homogeneous: no term without W, linear in W",
           free == 0 and sp.diff(R10, W, 2) == 0)

    # ---- 2. the other rows
    print("2. the rows of s_i, d_i against the note's (with the eps terms of the old rows)")
    n3 = eps**2
    R2n = W**2 - 2 * eps * W * s2 - s2**2 + n2 * d2**2
    R3n = eps * W * s2 - W**2 / 2 - eps**2 * d2**2 / 2 - (s4**2 - d4**2) / 2
    R4n = s4 * s2 - d4 * d2
    Tn = {2: 2 * eps * W + 2 * s2 + X * R2n / (2 * mu), 3: -eps * n2 * W + n2 * X * R3n / (2 * mu), 4: n2 * s4 - n2 * X * R4n / (2 * mu)}
    T0 = {}
    for i in (2, 3, 4):
        s, d = F[f"s{i}"], F[f"d{i}"]
        sol = sp.solve([Om[1][i - 1], Om[-1][i - 1]], [Fx[f"s{i}"], Fx[f"d{i}"]], dict=True)[0]
        sx, dx = sol[Fx[f"s{i}"]], sol[Fx[f"d{i}"]]
        report(f"d_{i}x = s_{i} + xi s_{i}x + s_{i}t / mu (parity of omega^+-)",
               sp.simplify(dx - (s + X * sx + Ft[f"s{i}"] / mu)) == 0)
        T = sp.cancel(sp.together((X**2 * (s + Ft[f"s{i}"] / mu) + X * (d + Ft[f"d{i}"] / mu) - X * (1 - X**2) * sx).subs(w, W / eps).subs(sub_eps)))
        report(f"T{i} has no pole in eps", not sp.denom(T).has(eps))
        dd = sp.expand(sp.cancel(T - Tn[i]))
        report(f"derived T{i} equals the note's", dd == 0, "" if dd == 0 else f"difference {sp.factor(dd)}")
        T0[i] = sp.expand(T.subs(eps, 0))
    R2_0 = sp.expand((T0[2] - 2 * s2) * 2 * mu / X)
    report("eps = 0: R2 = W^2 - s2^2 + d2^2", sp.expand(R2_0 - (W**2 - s2**2 + d2**2)) == 0)
    R3_0 = sp.expand(T0[3] * 2 * mu / X)
    report("eps = 0: T3 = xi R3 / (2 mu), R3 = -W^2/2 - (s4^2 - d4^2)/2 (W only through R3)",
           sp.expand(R3_0 - (-W**2 / 2 - (s4**2 - d4**2) / 2)) == 0)
    report("eps = 0: T4 has no W", not T0[4].has(W))

    # ---- 3. H and the integrated W row
    print("3. xi W / H from the definitions of omega_i")
    t = sp.Symbol("t")
    zeta, Q, H = sp.Function("zeta")(t, X), sp.Function("Q")(t, X), None
    H0 = mu + Q * X**2                                                           # the definitions use this H
    H = H0 if MUT != "hdef" else mu + Q * X                                      # the identity is tested for this one
    Dd = lambda sg, f: sg * sp.diff(f, t) + mu * (1 + sg * X) * sp.diff(f, X)
    w2 = {sg: Dd(sg, zeta + sp.log(H0)) - sg * mu for sg in (1, -1)}
    w3 = {sg: Dd(sg, zeta) - sg * mu for sg in (1, -1)}
    ident = sp.simplify((w2[1] + w2[-1]) - (w3[1] + w3[-1]) - 2 * mu * sp.diff(H, X) / H)
    report("s2 - s3 = 2 mu H_x / H, H = mu + Q xi^2 (the definitions, any zeta and Q)", ident == 0)
    Hs = sp.Symbol("H")
    num = sp.expand(W + X * Wrow - X * W * (s2 - s3) / (2 * mu))               # (xi W / H)' = num / H
    G = sp.cancel(num / eps)
    report("(xi W / H)' = eps G / H with G polynomial in the fields", not sp.denom(G).has(eps) and sp.expand(num.subs(eps, 0)) == 0)
    G_note = -eps * W * (1 - X * s2 / (2 * mu)) - X * (2 * W**2 + 2 * eps**2 * d2**2 + 4 * d3 * d2 - 2 * (s4**2 + d4**2)) / (8 * mu)
    report("G = -eps W (1 - xi s2 / (2 mu)) - xi (2 W^2 + 2 eps^2 d2^2 + 4 d3 d2 - 2 (s4^2 + d4^2)) / (8 mu)",
           sp.expand(G - G_note) == 0, f"G at eps = 0: {sp.factor(G.subs(eps, 0))}")

    # ---- 4. the cone
    print("4. the cone from Omega_2^- at xi = 1")
    p, m, pt = sp.symbols("p m pt")
    e2 = Om[-1][1].subs(X, 1)
    e2 = e2.subs({Fx["d2"]: 0, Fx["s2"]: 0})                                   # multiplied by (1 - xi) = 0
    e2 = e2.subs({Ft["s2"]: 2 * pt - Ft["d2"]}).subs(Ft["d2"], sp.Symbol("dtt"))
    report("Omega_2^- at xi = 1 depends on the t-derivative only through p_t", not e2.has(sp.Symbol("dtt")))
    e2 = e2.subs({s2: p + m, d2: p - m}).subs(w, W / eps).subs(sub_eps)
    h = 2 * mu - (p + m)
    if MUT == "hcone":
        cone = W**2 + 0 * eps * h * W
    else:
        cone = W**2 + 2 * eps * h * W
    c = 4 * (mu * m - pt) + n2 * (p - m) ** 2 - (p + m) ** 2
    dc = sp.expand(sp.cancel(4 * e2 - (cone + c)))
    report("4 Omega_2^-(1) = W^2 + 2 eps h W + c, h = 2 mu - s2(1), c = 4 (mu m - p_t) + n2 (p - m)^2 - (p + m)^2", dc == 0,
           "" if dc == 0 else f"difference {sp.factor(dc)}")
    report("eps = 0: the cone is W^2 + c = 0, c = 4 (mu m - p_t - p m)", sp.expand(c.subs(eps, 0) - 4 * (mu * m - pt - p * m)) == 0)

    # ---- 5. leading balance at the centre, eps = 0
    print("5. the eps = 0 rows with W, s_i = coefficient / xi, d_i of lower order, t-independent leading coefficients")
    a, b2, b3, b4 = sp.symbols("a b2 b3 b4")
    mup = sp.Symbol("mup", positive=True)
    rows = {}
    for i, b in ((2, b2), (3, b3), (4, b4)):
        sol = sp.solve([Om[1][i - 1], Om[-1][i - 1]], [Fx[f"s{i}"], Fx[f"d{i}"]], dict=True)[0]
        rows[i] = sol[Fx[f"s{i}"]]
    ans = {w: a / (eps * X), s2: b2 / X, s3: b3 / X, s4: b4 / X}
    zero = {d2: 0, d3: 0, d4: 0}
    zero.update({Ft[n]: 0 for n in names})
    eqs = []
    for i, b in ((2, b2), (3, b3), (4, b4)):
        r = rows[i].subs(sub_eps).subs(ans, simultaneous=True).subs(zero).subs(mu, mup)
        r = sp.cancel(sp.together(r.subs(eps, 0) if not sp.denom(sp.together(r)).has(eps) else sp.limit(r, eps, 0)))
        eqs.append(sp.expand(sp.cancel((r + b / X**2) * X**2)).subs(X, 0))
    # the W row: X W_x = -W - X R1t / (8 mu) at eps = 0, W = a / xi
    r1 = (-W / X - R10 / (8 * mu)).subs({W: a / X, s2: b2 / X, s3: b3 / X}).subs(mu, mup)
    eqs.append(sp.expand(sp.cancel((r1 + a / X**2) * X**2)).subs(X, 0))
    sols = sp.solve(eqs, [a, b2, b3, b4], dict=True)
    print("   equations:", [sp.factor(e) for e in eqs])
    amp = 8 if MUT != "sing" else 4
    found = [s for s in sols if s[a] != 0]
    ok = bool(found) and all(sp.simplify(s[a] ** 2 - amp * mup**2) == 0 and sp.simplify(s[b2] + 2 * mup) == 0 and sp.simplify(s[b3] + 2 * mup) == 0
                             and s[b4] == 0 for s in found)
    report(f"with a != 0 the balance forces a^2 = {amp} mu^2, s2 = s3 = -2 mu / xi, s4 = o(1/xi)", ok, f"solutions {sols}")
    reg = [s for s in sols if s[a] == 0]
    print(f"   solutions with a = 0 (W regular): {reg}")
    return not BAD


# ------------------------------------------------------------------------------------------------ numbers
def load_csv(path):
    return list(csv.DictReader(open(path)))


def numbers():
    import rt_d3_fit as fit

    data = os.path.join(HERE, "data")
    prof = load_csv(os.path.join(data, "rt_d3_profile.csv"))
    prof.sort(key=lambda r: -float(r["eps"]))
    print("6a. c and W at the light cone along the walk (rt_d3_profile.csv, every third state)")
    print(f"    {'eps':>9} {'M':>4} {'c_min':>9} {'c_max':>9} {'W1_min':>8} {'W1_max':>8} {'mu':>8}")
    for r in prof:
        print(f"    {float(r['eps']):9.5f} {r['M']:>4} {float(r['c_min']):9.5f} {float(r['c_max']):9.5f} {float(r['W1_min']):8.4f} "
              f"{float(r['W1_max']):8.4f} {float(r['mu']):8.5f}")
    eps = np.array([float(r["eps"]) for r in prof])
    cmax = np.array([float(r["c_max"]) for r in prof])
    cmin = np.array([float(r["c_min"]) for r in prof])
    w1 = np.array([float(r["W1_min"]) for r in prof])
    dl = np.array([float(r["Delta"]) - 4 * math.pi * float(r["mu"]) for r in prof])
    print(f"    Delta - 4 pi mu over the rows: {dl.min():.4f} to {dl.max():.4f} (at eps {eps[-1]:.5f}: {dl[-1]:.4f})")
    wn = np.array([float(r["wmax_node1"]) / float(r["node1"]) for r in prof])
    nd1 = np.array([float(r["node1"]) for r in prof])
    print(f"    largest |W| at the first node over that node: {wn[nd1 == 0.02].min():.3f} to {wn[nd1 == 0.02].max():.3f} at xi = 0.02, "
          f"{wn[nd1 == 0.05].min():.3f} to {wn[nd1 == 0.05].max():.3f} at xi = 0.05 (a regular centre gives W = W_1 xi; the outer balance gives 2 sqrt(2) mu / xi^2)")
    i0 = int(np.argmax(cmax))
    iL = int(np.argmin(cmax))
    report("c_max < 0 on every row (c_max at most -0.034)", cmax.max() < -0.034, f"max c_max {cmax.max():.6f} at eps {eps[i0]:.5f}")
    print(f"    c_max: closest to 0 at eps {eps[i0]:.5f} ({cmax[i0]:.5f}); lowest {cmax[iL]:.5f} at eps {eps[iL]:.5f}; last row {cmax[-1]:.5f} at eps {eps[-1]:.5f}")
    u = np.array([i for i in range(len(eps)) if i == len(eps) - 1 or eps[i + 1] != eps[i]])           # one row per eps (the higher M)
    lowc = u[eps[u] <= 0.04]
    print(f"    c_min: {cmin[0]:.4f} at eps {eps[0]:.4f}, {cmin[u].max():.4f} at its largest, {cmin[-1]:.4f} at eps {eps[-1]:.5f}; "
          f"falls monotonically as eps falls from 0.04: {bool(np.all(np.diff(cmin[lowc]) < 0))}")
    res = eps >= 0.003
    print(f"    resolved rows (eps >= 0.003, {int(res.sum())} of {len(eps)}): c_max in [{cmax[res].min():.4f}, {cmax[res].max():.4f}], "
          f"W1_min in [{w1[res].min():.4f}, {w1[res].max():.4f}]")
    sl = np.polyfit(eps[eps < 0.0035][:], cmax[eps < 0.0035], 1)[0]
    print(f"    slope of c_max against eps over the rows with eps < 0.0035 (a slope of the last {int((eps < 0.0035).sum())} rows, not a law): {sl:.1f}")
    report("c_max at the resolved end (eps 0.003) is farther from 0 than at eps 0.0252", cmax[res][-1] < cmax[np.argmin(np.abs(eps - 0.0252))],
           f"{cmax[res][-1]:.5f} against {cmax[np.argmin(np.abs(eps - 0.0252))]:.5f}")

    print("6e. what the identity xi W / H = eps int G / H asks of s2 - s3: int_0^1 (s2 - s3) dxi = 2 mu ln(H1 / mu), H1 = mu + (W1 / eps - s2(1)) / 2")
    print("    (H1 taken as W1 / (2 eps) + mu: s2(1) and the eps h term are not in the table, so these are values to a few percent in H1, not results)")
    print(f"    {'eps':>9} {'2 mu ln(H1/mu) at W1_min':>26} {'at W1_max':>10}")
    for r in prof[:: 5]:
        e_, m_ = float(r["eps"]), float(r["mu"])
        print(f"    {e_:9.5f} {2 * m_ * math.log((float(r['W1_min']) / (2 * e_) + m_) / m_):26.3f} {2 * m_ * math.log((float(r['W1_max']) / (2 * e_) + m_) / m_):10.3f}")
    walk = [r for r in load_csv(os.path.join(data, "rt_d3.csv")) if r["solved"] == "yes"]
    print("6b. the newer solves against the walk's rows at the same D (the walk's M 128 rows below eps 0.003 are called unresolved)")
    Dw = {round(float(r["D"]) - 3, 12): r for r in walk if int(r["M"]) == 128}
    new = [(d, dl, m) for d, dl, m in NEWER]
    if MUT == "shift":
        new[1] = (new[1][0], new[1][1] + 1e-3, new[1][2])
    print(f"    {'D-3':>14} {'eps':>10} {'pts':>4} {'Delta':>22} {'walk row Delta':>22} {'diff':>9}")
    agree = True
    for d, dl, m in new:
        key = round(d, 12)
        near = [k for k in Dw if abs(k - d) / d < 2e-5]                    # the D of four rows is given to 5 digits
        wrow = Dw[near[0]] if near else None
        wd = float(wrow["Delta"]) if wrow else float("nan")
        diff = dl - wd if wrow else float("nan")
        if wrow is not None and abs(diff) > 1e-8:
            agree = False
        print(f"    {d:14.9e} {math.sqrt(d):10.7f} {m:>4} {dl:22.15f} {wd:22.15f} {diff:9.1e}")
    report("every new row that has a walk row at the same D agrees with it to 1e-8", agree)
    ne = np.array([math.sqrt(d) for d, _, _ in new])
    nd = np.array([dl for _, dl, _ in new])
    order = np.argsort(-ne)
    ne, nd = ne[order], nd[order]
    print("    local d Delta / d eps between neighbouring new rows: " + ", ".join(f"{0.5*(ne[i]+ne[i+1]):.5f}: {(nd[i+1]-nd[i])/(ne[i+1]-ne[i]):.0f}" for i in range(len(ne) - 1)))
    report("Delta rises monotonically as eps falls through all nine new rows (no turning point reached)", bool(np.all(np.diff(nd) > 0)),
           f"lowest eps {ne[-1]:.7f}, Delta {nd[-1]:.6f}")

    # windows of the note's fold fit
    print("6c. the note's turning-point fit by window (rt_d3_fit.fold_fit: Delta = a + b sqrt(eps - e) + c (eps - e)), against the new rows")
    epsw, yw = fit.load(os.path.join(data, "rt_d3.csv"), 1.0, 128)
    # the resolved rows: eps >= 0.003 (the note's 'resolved rows'); windows by (emin, emax)
    wins = [(0.0047, 0.0097), (0.0030, 0.0097), (0.0030, 0.0060), (0.0030, 0.0040), (0.0035, 0.0070), (0.0040, 0.0080), (0.0047, 0.0120),
            (0.0030, 0.0130), (0.0060, 0.0130), (0.0026, 0.0040), (0.0026, 0.0035), (0.0026, 0.0030)]
    emin_new = float(ne.min())
    n_ref = 0
    print(f"    {'window':>17} {'rows':>4} {'best e_s':>9} {'e_s range (rms<3x)':>20} {'rms':>8} {'max miss at new rows':>21} verdict")
    for lo, hi in wins:
        sel = (epsw >= lo) & (epsw <= hi)
        if sel.sum() < 4:
            continue
        e_, y_ = epsw[sel], yw[sel]
        f = fit.fold_fit(e_, y_)
        best = f[0]
        near = [t_ for t_ in f if t_[-1] < 3 * best[-1] + 1e-12]
        es, a_, b_, c_, rms = best
        if es >= emin_new:
            miss, why = float("nan"), f"e_s {es:.5f} >= lowest new eps {emin_new:.5f}"
            refuted = True
        else:
            pred = a_ + b_ * np.sqrt(np.maximum(ne - es, 0)) + c_ * (ne - es)
            miss = float(np.max(np.abs(pred - nd)))
            refuted = miss > max(10 * rms, 1e-5)
            why = f"miss {miss:.1e} against max(10 rms, 1e-5) = {max(10*rms, 1e-5):.1e}"
        n_ref += refuted
        rng = f"{min(t_[0] for t_ in near):.5f}-{max(t_[0] for t_ in near):.5f}"
        print(f"    {lo:.4f}-{hi:.4f} {int(sel.sum()):>4} {es:9.5f} {rng:>20} {rms:8.1e} {miss:21.1e} {'REFUTED' if refuted else 'not refuted'} ({why})")
    report("the note's headline window (0.0047-0.0097, e_s about 0.0030) is refuted by the new rows",
           (lambda f_: f_[0][0] >= emin_new or float(np.max(np.abs(f_[0][1] + f_[0][2] * np.sqrt(np.maximum(ne - f_[0][0], 0)) + f_[0][3] * (ne - f_[0][0]) - nd))) > 1e-5)(
               fit.fold_fit(epsw[(epsw >= 0.0047) & (epsw <= 0.0097)], yw[(epsw >= 0.0047) & (epsw <= 0.0097)])))
    # control: a window fitted to rows that include the new data must not be refuted by them
    es_c = 0.0024
    ctrl = fit.fold_fit(ne, nd)[0]
    pred = ctrl[1] + ctrl[2] * np.sqrt(np.maximum(ne - ctrl[0], 0)) + ctrl[3] * (ne - ctrl[0])
    miss_c = float(np.max(np.abs(pred - nd)))
    if MUT == "win":
        miss_c += 1e-3
    report("control of the criterion: the fold law fitted to the new rows themselves is not refuted by them",
           miss_c <= max(10 * ctrl[-1], 1e-5) and ctrl[0] < emin_new,
           f"miss {miss_c:.1e}, 10 rms {10 * ctrl[-1]:.1e} (a fit to the rows it is tested on: it checks the criterion, it is not a result)")
    print("6d. the same windows for mu (the note: e_s 0.0028, 0.0026-0.0031); no new mu is given, so only e_s against the lowest new eps")
    emu, ymu = fit.load(os.path.join(data, "rt_d3.csv"), 1.0, 128, "mu")
    for lo, hi in wins[:9]:
        sel = (emu >= lo) & (emu <= hi)
        f = fit.fold_fit(emu[sel], ymu[sel])
        near = [t_ for t_ in f if t_[-1] < 3 * f[0][-1] + 1e-12]
        print(f"    {lo:.4f}-{hi:.4f}: best e_s {f[0][0]:.5f}, range {min(t_[0] for t_ in near):.5f}-{max(t_[0] for t_ in near):.5f}"
              + ("; above the lowest solved eps, refuted" if f[0][0] >= emin_new else ""))
    return not BAD


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    if cmd == "derive":
        derive()
    elif cmd == "numbers":
        numbers()
    else:
        print(__doc__)
        sys.exit(2)
    print("FAILED: " + "; ".join(BAD) if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
