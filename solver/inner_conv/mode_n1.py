#!/usr/bin/env python3
"""mode_n1.py: how large n must be for the count of growing modes at D = infinity to hold at n (#361, proof/A_all_modes_n1.md).

K_e(lam) is the operator of mode_pilot.py's docstring. Its change from e = 1/n = 0 is bounded on the contour of mode_cert.py,
and the first-order shift of the physical mode is compared with the fit of hp/data/gamma_form_s_fit.csv.

    mode_n1.py form [--mutate=lam|weight|slope|metric]        sympy: K_e(lam) from the equations of A_all.md 1, against the docstring
    mode_n1.py first STATES_DIR [--mutate=factor|dropd|omega]  lam'(0) = -<l, dK/de h>/<l, dK/dlam h> at D = infinity against the CSV's a1
    mode_n1.py pilot STATES_DIR --csv=FILE                   float64 theta, inverse and phase along the contour at n = 2000, 1e4, 1e5 and infinity
    mode_n1.py bound CENTER.json RECORDS.jsonl... [--e1=..]  the perturbation bound from mode_cert.py's piece records; exit 1 when e1 is too large

    mode_n1.py transport STATES_DIR                           what the exact right vectors of the zeros 0 and 1 buy in n |F_0^-1 dF|
    mode_n1.py boxdeg STATES_DIR                              the polynomial in e through the states bx_* (the 10 Chebyshev nodes of [0, 1/2000] and 6 tests)
    mode_n1.py drift STATES_DIR                               the drift of Y and w on [0, 1/2000]
    STATES_DIR: conv.py states, inf17.npz and st_17_46_<D>.npz (conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz; conv.py go inf17.npz 17:46:0.05:D,... --out=st),
    bx_17_46_<D>.npz and boxD.txt (the D of the 10 nodes and 6 tests), lo_17_46_<D>.npz; CENTER.json: nk_point.py inf17.npz inf 30 15 --Jc=60 --Mc=31 --centre=1 --save=inf_c60.json --rho=41/1024

data/mode_n1.csv (kind,where,value,note) is the concatenation of the files written by the commands with --csv=FILE, in the order first, drift, pilot (--ns=inf, 2000, 10000, 100000, and
--ns=500 and 200 with --only=winding), boxdeg, transport and bound (bound CENTER.json RECORDS.jsonl... --radius=1e-13 --Jc=60 --Mc=31 --rho=41/1024 --states=STATES_DIR --csv=FILE).
It needs no 80-bit np.longdouble.

Every number a command prints comes from a file it reads or writes. exit 1 when a check fails."""
import csv
import os
import sys

import numpy as np

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
HERE = os.path.dirname(os.path.abspath(__file__))
bad = 0


def check(name, ok):
    global bad
    bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}", flush=True)


def form():
    """The linearization of the three evolution equations and of the gauge about (Y, Z, E, c), with the time derivative of
    e^(lam tau) h(xi, theta) equal to (lam + w d_theta) h, against the equations that define K_e(lam):
        (2T + 1 + lam + w d_theta) h = (1 + e (2T + 1)) (dc Z + c dZ),     u (2T + 2 + lam + w d_theta) dZ = 2T (c h + dc Y),
        (1 + e1 (2T + 2)) d = Y1 h + Z1 dZ + R1 d,                          2T dc = dc u E + c u d,   so dc = c I d
    with 2T = xi d_xi, u = xi^2, Y1 = (1 + e1 u E) Y, Z1 = e u (1 + e1 u E) Z, R1 = e1 u (P - 2E), P = (Y^2 + e u Z^2)/2."""
    import sympy as sp
    x, th, w, e, lam, eps = sp.symbols("xi theta omega e lambda epsilon")
    e1, u = e / (1 - e), x ** 2
    Y, Z, E, c, hY, hZ, hE, hc = (sp.Function(f)(x, th) for f in ("Y", "Z", "E", "c", "hY", "hZ", "hE", "hc"))
    dx = lambda f: x * sp.diff(f, x)
    # the evolution operator on a total field F + eps f: w d_theta (F + eps f) + eps lam f, since d_tau e^(lam tau) f = e^(lam tau)(lam + w d_theta) f
    # mutate=lam leaves lam out of the Z equation, as the review's control `half` does for B
    sh = lambda F, f, on=True: w * sp.diff(F, th) + eps * (w * sp.diff(f, th) + (lam if on else 0) * f)
    Yt, Zt, Et, ct = Y + eps * hY, Z + eps * hZ, E + eps * hE, c + eps * hc
    k = 2 if mutate == "weight" else 1
    S = ct * Zt; Q = (Yt ** 2 + e * u * Zt ** 2) / 2
    eq = [u * (dx(Yt) + Yt + sh(Y, hY) - S - e * (dx(S) + k * S)),
          x * (u * (dx(Zt) + 2 * Zt + sh(Z, hZ, mutate != "lam")) - dx(ct * Yt)),
          u * (Et + e1 * (dx(Et) + (3 if mutate == "slope" else 2) * Et) - Q - e1 * u * Et * (Q - Et)),
          dx(ct) - ct * u * Et * (2 if mutate == "metric" else 1)]
    lin = [sp.expand(sp.diff(q, eps).subs(eps, 0)) for q in eq]
    # the same four equations from the docstring's K_e: the residuals of its differential form
    d, dZ, h, dc = hE, hZ, hY, hc
    Y1, Z1, R1 = (1 + e1 * u * E) * Y, e * u * (1 + e1 * u * E) * Z, e1 * u * (Y ** 2 / 2 + e * u * Z ** 2 / 2 - 2 * E)
    S1 = dc * Z + c * dZ
    mode = [u * ((dx(h) + h + w * sp.diff(h, th) + lam * h) - (S1 + e * (dx(S1) + S1))),
            x * (u * (dx(dZ) + 2 * dZ + w * sp.diff(dZ, th) + lam * dZ) - dx(c * h + dc * Y)),
            u * ((d + e1 * (dx(d) + 2 * d)) - (Y1 * h + Z1 * dZ + R1 * d)),
            dx(dc) - dc * u * E - c * u * d]
    names = ("h (the first equation)", "dZ", "d (E)", "dc (gauge)")
    gauge = lambda f: sp.expand(f).subs(sp.Derivative(c, x), c * u * E / x).doit()
    for nm, a, b in zip(names, lin, mode):
        r = sp.simplify(gauge(sp.expand(a - b)))
        # c's equation 2T c = c u E replaces dx(c) wherever it appears in the base equations
        check(f"{nm}: linearization minus the docstring's form = {r if r != 0 else 0}", r == 0)
    # the multipliers on u^j e^(i mu theta): A of K, B and H
    j, mu = sp.symbols("j mu", integer=True)
    m = u ** j * sp.exp(sp.I * mu * th)
    A = (1 + e * (2 * j + 1)) / (2 * j + 1 + lam + sp.I * mu * w)
    Bm = 2 * (j + 1) / (2 * j + 2 + lam + sp.I * mu * w)
    src = u * m                                                                           # u^(j+1) e^(i mu theta), what B maps
    Bf = Bm * m
    r1 = sp.simplify(u * (dx(Bf) + 2 * Bf + w * sp.diff(Bf, th) + lam * Bf) - dx(src))
    check(f"B: u (2T + 2 + lam + w d_theta) B f - 2T f = {r1}", r1 == 0)
    f2 = A * m; r2 = sp.simplify((dx(f2) + f2 + w * sp.diff(f2, th) + lam * f2) - (m + e * (dx(m) + m)))
    check(f"A: (2T + 1 + lam + w d_theta) A m - (1 + e(2T + 1)) m = {r2}", r2 == 0)
    H = 1 / (1 + e1 * (2 * j + 2)); r3 = sp.simplify(H * m + e1 * (dx(H * m) + 2 * H * m) - m)
    check(f"H: (1 + e1 (2T + 2)) H m - m = {r3}", r3 == 0)
    return bad


STATES = lambda d, n: os.path.join(d, "inf17.npz" if n is None else next(f for f in (f"st_17_46_{n + 2}.npz", f"lo_17_46_{n + 2}.npz") if os.path.exists(os.path.join(d, f))))


def modes_class():
    """mode_pilot.Modes with K_e(lam) rewritten so that a planted fault can enter: factor puts 1 + 2 e j in place of 1 + e (2 j + 1) in A, dropd leaves
    the feedback of E (Z1 and R1) out of d, omega takes the denominators' omega from the center series at e = 0 (the drift of omega left out)"""
    sys.path.insert(0, HERE)
    import mode_pilot as mp

    class KE(mp.Modes):
        def K(s, lam):
            e = s.e; w = s.w0 if mutate == "omega" and hasattr(s, "w0") else s.w
            if mutate == "dropd" and e: d = s.HY
            elif e: d = np.linalg.solve(np.eye(len(s.jv)) - s.HR - s.HZ @ s.B(lam, s.WI), s.HY + s.HZ @ s.B(lam, s.c_))
            else: d = s.HY
            dZ = s.B(lam, s.WI @ d + s.c_); a = (1 + e * (2 * s.jo + (0 if mutate == "factor" else 1))) / (2 * s.jo + 1 + lam + 1j * s.mo * w) * (1 + 1e5 * e if mutate == "extra" else 1)
            return (a[:, None] * (s.GI @ d + s.co @ dZ))[s.inn]
    return mp, KE


def first():
    """lam'(0) of the physical mode at D = infinity: with F = 1 - K_e(lam), F h = 0 and l F = 0 at lam = 2, e = 0,
        d lam / d e = - <l, K1 h> / <l, K_lam h>,   K1 = d/de of K_e(lam) along the zeros (Y_e, w_e) of the solver, K_lam = d/dlam K_0(lam).
    K1 is (8 D(e) - 6 D(2e) + D(4e))/3 with D(e) = (K_e - K_0)/e from the states at n = 1e5 (and 5e4, 2.5e4), which removes the terms of order e and e^2.
    K_lam is the Cauchy sum of K_0 on a circle of radius 0.05 round 2 with 16 points, exact for the polynomial part up to order 15."""
    mp, KE = modes_class(); d = a_[1]; rho = float(kw.get("rho", 0.045)); J, M = (int(v) for v in kw.get("box", "36:17").split(":"))
    m0 = KE(STATES(d, None), J, M, rho); ns = (100000, 50000, 25000); ms = [KE(STATES(d, n), J, M, rho) for n in ns]
    for m in ms: m.w0 = m0.w
    m0.w0 = m0.w; lam0 = 2.0
    U, sv, Vh = np.linalg.svd(m0.F(lam0)); h = Vh[-1].conj(); lrow = U[:, -1].conj()
    print(f"  F(2) at e = 0: smallest singular values {sv[-1]:.1e}, {sv[-2]:.1e}", flush=True)
    N = 16; r = 0.05; phi = 2 * np.pi * np.arange(N) / N; ring = [lam0 + r * np.exp(1j * f) for f in phi]
    Klam = sum(lrow @ m0.K(z) @ h * np.exp(-1j * f) for z, f in zip(ring, phi)) / (N * r)
    K0 = m0.K(lam0); Dn = [(m.K(lam0) - K0) / m.e for m in ms]; K1 = (8 * Dn[0] - 6 * Dn[1] + Dn[2]) / 3
    dl = -(lrow @ K1 @ h) / Klam
    ref = {r_["points"] + "/" + r_["constant"]: r_ for r_ in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "gamma_form_s_fit.csv")))}["all/free"]
    a1 = float(ref["a1"]); print(f"  <l, K_lam h> = {Klam:.6e}, <l, K1 h> = {(lrow @ K1 @ h):.6e}")
    print(f"  d lam/d e at D = infinity: {dl.real:.10f} {dl.imag:+.1e}i;  a1 of hp/data/gamma_form_s_fit.csv: {a1:.10f};  difference {dl.real - a1:+.2e} ({abs(dl.real / a1 - 1):.1e} relative)")
    # the zeros themselves, against the fit through a2 (n = D - 2); mode_pilot.zero is the secant search on 1/(a F^-1 b)
    rng = np.random.default_rng(361); a2, a3 = float(ref["a2"]), float(ref["a3"]); rows = []
    for n, m in zip(ns, ms):
        z = mp.zero(m, 2.0 + a1 / n, rng); fit = a1 / n + a2 / n ** 2 + a3 / n ** 3; rows.append((n, z.real - 2, fit))
        print(f"  n {n}: zero - 2 = {z.real - 2:.12e} {z.imag:+.0e}i, fit {fit:.12e}, difference {z.real - 2 - fit:+.1e}, (zero - 2) n = {(z.real - 2) * n:.9f}")
    check(f"d lam / d e within 1e-6 of a1 (relative {abs(dl.real / a1 - 1):.1e})", abs(dl.real / a1 - 1) < 1e-6)
    check("(zero - 2) n within 1e-8 of the fit through a3", all(abs(x - f) * n < 1e-8 for n, x, f in rows))
    csv_out(("first", "D = infinity", f"{dl.real:.10f}", f"d lam/d e from <l,K1 h>/<l,K_lam h>; a1 {a1:.10f}; block {J},{M}; mutate {mutate}"))


def contour_points(w, L):
    """about 40 points of the half contour of mode_cert.py: Re = -0.1 for Im 0 to w, Im = w for Re -0.1 to L (denser where the inverse is large), Re = L for Im 0 to w"""
    return ([complex(-0.1, w * k / 8) for k in range(9)] + [complex(r, w) for r in (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 8.0, L)] + [complex(L, w * k / 4) for k in range(4)]
            + [complex(-0.1, w * x) for x in (0.02, 0.05, 0.1, 0.9, 0.95)])


def pilot():
    """float64 pilot beside D = infinity at n = 2000, 1e4, 1e5: the winding of det(1 - K) (phase), the largest inverse, the number of arcs of the direct route
    (mode_pilot.arcs: one inverse per arc with |G^-1 (G(lam + step) - G(lam))| = 1/2, the 6 smallest singular directions as a border), the bordered inverse,
    and, for the route by perturbation, n times the largest column sum of F_0^-1 dK, of T dK and of s^-1 D at points of the contour (T the inverse without the border, s the border's block)"""
    mp, KE = modes_class(); d = a_[1]; rho = float(kw.get("rho", 0.045)); J, M = (int(v) for v in kw.get("box", "30:17").split(":")); k = int(kw.get("k", 6)); Lr = float(kw.get("right", 16))
    sel = [None if v == "inf" else int(v) for v in kw.get("ns", "inf,2000,10000,100000").split(",")]; m0 = KE(STATES(d, None), J, M, rho); ms = {n: (m0 if n is None else KE(STATES(d, n), J, M, rho)) for n in sel}; w = m0.w; pts = contour_points(w, Lr)
    print(f"  box {J}, {M} (rho {rho}): {len(m0.inn)} unknowns; right edge Re = {Lr:g}; norms alone: |K| < 1 from Re = %d (%.3f) at D = infinity" % mp.reach(m0), flush=True)
    for n, m in ms.items():
        rows = []; name = "infinity" if n is None else str(n)
        if kw.get("only") != "perturb":
            w1 = mp.winding(m, -0.1, Lr, -0.5 * m.w, 0.5 * m.w); w2 = mp.winding(m, -0.1, Lr, 0.5 * m.w, 1.5 * m.w); arcs, gmax, smin = mp.arcs(m, -0.1, Lr, k)
            print(f"  n {name}: winding {w1[0]:+.6f} (same), {w2[0]:+.6f} (other); largest |F^-1| {max(w1[3], w2[3]):.1e}, |F^-1 dF/dlam| {max(w1[4], w2[4]):.1e}; {arcs:.0f} arcs, bordered inverse {gmax:.1f}, smallest |det| of the corner {smin:.1e}", flush=True)
            rows += [("winding", f"n {name}", f"{w1[0]:.6f} {w2[0]:.6f}", f"same and other strip, Re -0.1 to {Lr:g}; box {J},{M}"), ("inverse", f"n {name}", f"{max(w1[3], w2[3]):.3e}", "largest column sum of F^-1 on the contour"),
                     ("arcs", f"n {name}", f"{arcs:.0f}", f"k = {k} border; bordered inverse {gmax:.2f}; corner det {smin:.1e}")]
        if n is None or kw.get("only") == "winding": csv_out(*rows); continue
        worst = np.zeros(4); at = [None] * 4
        for l in pts:
            F0 = m0.F(l); U, sv, Vh = np.linalg.svd(F0); dK = m.K(l) - m0.K(l); Uk = U[:, -k:]; Vk = Vh[-k:].conj().T
            Tm = (Vh[:-k].conj().T / sv[:-k]) @ U[:, :-k].conj().T; Rr = np.linalg.solve(np.eye(len(dK)) - Tm @ dK, Vk); X = np.linalg.inv(F0)
            v = n * np.array([np.abs(dK).sum(0).max(), np.abs(X @ dK).sum(0).max(), np.abs(Tm @ dK).sum(0).max(), np.abs((Uk.conj().T @ dK @ Rr) / sv[-k:][:, None]).sum(0).max()])
            for i in range(4):
                if v[i] > worst[i]: worst[i], at[i] = v[i], l
        print(f"  n {name}: n|dK| {worst[0]:.0f} at {at[0]:.2f}; n|F0^-1 dK| {worst[1]:.1e} at {at[1]:.2f}; n|T dK| {worst[2]:.0f} at {at[2]:.2f}; n|s^-1 D| {worst[3]:.1e} at {at[3]:.2f}", flush=True)
        rows += [("perturbation", f"n {name}", " ".join(f"{x:.4g}" for x in worst), "n times the largest column sum over the sampled contour of dK, F0^-1 dK, T dK, s^-1 D")]
        csv_out(*rows)


def field_norms(center, J, M):
    """the norms of the fields of the D = infinity center (mode_cert.Fields) with Z, E, P and the derivative fields of nk_point.grow at e = 0"""
    sys.path.insert(0, HERE)
    import mode_cert as mc
    from scipy.signal import fftconvolve
    F = mc.Fields(center, J, M); n = dict(F.n); n["Z"] = float(np.abs(F.f["Z"]).sum()) * (1 + 1e-12)
    YY = float(np.abs(fftconvolve(F.f["Y"], F.f["Y"])).sum()) / 2 * (1 + 1e-9)
    # |Y^2| is at most |Y|^2, and the convolution of the moduli is at most the product of the norms; E = P = Y^2/2, Y1 = Y, Z1 = R1 = 0 at e = 0
    n.update(E=min(YY, n["Y"] ** 2 / 2), P=min(YY, n["Y"] ** 2 / 2), Y1=n["Y"], Z1=0.0, R1=0.0)
    return F, n


def drift(d, rho, ns=(500, 1000, 2000, 4000, 10000, 100000)):
    """|Y_e - Y_0| / e and |w_e - w_0| / e from the conv.py states, in the norm of weight rho^j (float64: numerical evidence)"""
    mp, KE = modes_class(); m0 = KE(STATES(d, None), 10, 5, rho); out = []
    for n in ns:
        m = KE(STATES(d, n), 10, 5, rho); a, b = m.Y, m0.Y; N = min(len(a), len(b)); W = min(a.shape[1], b.shape[1]); ha, hb = a.shape[1] // 2, b.shape[1] // 2
        dY = float(np.abs(a[:N, ha - W // 2:ha + W // 2 + 1] - b[:N, hb - W // 2:hb + W // 2 + 1]).sum()) + float(np.abs(a[:N]).sum() - np.abs(a[:N, ha - W // 2:ha + W // 2 + 1]).sum())
        out.append((n, dY * n, abs(m.w - m0.w) * n))
    return out


RHO = 41 / 1024
Y_SLOPE, W_SLOPE = 100.0, 24.2        # |Y_e - Y_0| <= Y_SLOPE e, |w_e - w_0| <= W_SLOPE e on [0, e1]: drift() says 99.76 and 24.12 at n = 1e5, 97 and 23.6 at n = 500


def omega_poly(e):
    """w(e) - w(0) from the Chebyshev coefficients of data/nk_box1.json (the box [0, 1/2000] of A_all.md 7, center within the box's radius 6.14e-13)"""
    import json
    from mpmath import mp, mpf, chebyt
    mp.dps = 40; o = json.load(open(os.path.join(HERE, "data", "nk_box1.json"))); h = mpf(1) / 4000; f = lambda x: sum(mpf(c) * chebyt(k, (mpf(x) - h) / h) for k, c in enumerate(o["w"]))
    return float(f(e) - f(0))


def delta(n0, e1, sg, w, Jb, scale=1.0):
    """bounds, per unit |h| in the weighted l1 norm, for every 0 <= e <= e1 at one lam with Re lam >= sg:
    Sn = |S_e|, dS = |S_e - S_0| and the diagonal changes of A. K_e = A_e S_e, S = G I d + c dZ, with the field changes from the drift of (Y, w):
    |I(E_e - E_0)| <= rho e1 (|P| + ...) + rho/2 (|P_e - P_0| + ...), since |I (H - 1) f| <= rho e1 |f|; dc = |c| (exp |I dE| - 1)
    scale multiplies the drift (a planted error)"""
    from nk_point import grow
    r = RHO; dY = Y_SLOPE * e1 * scale; dw = W_SLOPE * e1 * scale; kap = max(1 / (1 + sg), 3 / (2 * w)); kB = 1 / w; kk = 1 / (1 - kB * dw) if kB * dw < 1 else np.inf
    ne = grow(n0, r, 0.0, de=e1, y1=dY, k=kk)
    if ne is None or not np.isfinite(kk): return None
    beta = max(1.0, 2 / (2 + sg)); c0, Y0, W0, G0, Z0 = (n0[k] for k in ("c", "Y", "W", "G", "Z")); c, Y, W, G, Z, E, P, Y1, Z1, R1 = (ne[k] for k in ("c", "Y", "W", "G", "Z", "E", "P", "Y1", "Z1", "R1"))
    q = beta * Z1 * W / 2 + R1
    if q >= 1: return None
    d0 = (Y1 + Z1 * beta * c / r) / (1 - q); dz0 = beta / r * (c + r / 2 * W * d0); Sn = G * r / 2 * d0 + c * dz0; rh = Y1 + Z1 * dz0 + R1 * d0
    e11 = e1 / (1 - e1); PE = P + E
    dP = dY * (2 * Y0 + dY) / 2 + e1 * r * Z ** 2 / 2; dE = r * e11 * (P + e11 * r * E * PE) + r / 2 * (dP + e11 * r * E * PE)
    if dE > 30: return None
    dc = c0 * np.expm1(dE); dW = dc * Y + c0 * dY; dZ = beta / r * (dW + kB * dw * kk * W0) ; dG = dc * Z + c0 * dZ
    io = r / 2 * d0; idl = r * e11 * rh + r / 2 * (dY + e11 * r * E * Y + Z1 * dz0 + R1 * d0)
    ddZ = kB * dw * kk * beta / r * (W * io + c) + beta / r * (dW * io + W0 * idl + dc)
    dS = dG * io + G0 * idl + dc * dz0 + c0 * ddZ
    Am = 1 / (1 + sg); dA = lambda j: (e1 * (2 * j + 1) * kk + kap * dw * kk * (1 + e1 * (2 * j + 1)))      # |A_e - A_0| / |A_0| on the rows up to j
    out = dict(Sn=Sn, dS=dS, Am=Am, epsJ=dA(Jb), d0=d0, kap=kap, kk=kk, dY=dY, dw=dw, dc=dc, ne=ne)
    out["A_out"] = e1 * Am + (Am + e1) * kap * dw * kk * 1.0                                                          # |A_e - A_0| on any row, |A_0| <= Am
    out["dK"] = out["A_out"] * Sn + (Am + e1) * dS                                                                     # |K_e - K_0| in the column sum norm, no X'
    return out


def piece_bound(rec, n0, e1, Op0, scale=1.0):
    """the three numbers near, high and wide of a record for every 0 <= e <= e1 (None when they cannot be bounded), and the terms of near"""
    l = (complex(*rec["start"]) + complex(*rec["end"])) / 2; sg = l.real - rec["r"]; w = float(n0["w"]); Jb = rec["J"]; dl = delta(n0, e1, sg, w, Jb, scale)
    if dl is None: return None
    ne = dl["ne"]; Op_e = dl["Sn"]; XA = rec["XA"]; blk = XA * (dl["epsJ"] * dl["Sn"] + dl["dS"]); outr = dl["A_out"] * dl["Sn"] + (dl["Am"] + e1) * dl["dS"]
    near = rec["near"] + blk + outr; high = rec["high"] * Op_e / Op0 + e1 * Op_e; wide = rec["wide"] * Op_e / Op0 + e1 * Op_e
    return dict(near=near, high=high, wide=wide, blk=blk, outr=outr, Op_e=Op_e, dS=dl["dS"], epsJ=dl["epsJ"])


def e1_max(rec, n0, Op0, scale=1.0, hi=5e-4):
    """the largest e1 for which near, high and wide of the record stay below 1 (bisection on log e1; the three are increasing in e1)"""
    ok = lambda e: (lambda b: b is not None and max(b["near"], b["high"], b["wide"]) < 1)(piece_bound(rec, n0, e, Op0, scale))
    if ok(hi): return hi
    lo, up = 1e-16, hi
    if not ok(lo): return 0.0
    for _ in range(60):
        mid = np.sqrt(lo * up); lo, up = (mid, up) if ok(mid) else (lo, mid)
    return lo


def verify(d, n0, w, ns=(2000, 10000)):
    """the bound |K_e - K_0| <= A_out Sn + (Am + e1) dS against the largest column sum of K_e - K_0 on the block (float64), at points of the contour and e = 1/n.
    The bound must not be below: a planted extra term in K_e (mutate=extra: A times 1 + 1e5 e) must break it"""
    mp, KE = modes_class(); J, M = 30, 17; m0 = KE(STATES(d, None), J, M, RHO); pts = contour_points(m0.w, 16.0); res = []
    for n in ns:
        m = KE(STATES(d, n), J, M, RHO); worst = 0.0; low = np.inf
        for l in pts:
            sg = min(l.real, 0.0) if False else l.real; dl = delta(n0, 1 / n, -0.1, w, J); act = np.abs(m.K(l) - m0.K(l)).sum(0).max()
            worst = max(worst, act); low = min(low, dl["dK"] / max(act, 1e-300)) if act > 0 else low
        dl = delta(n0, 1 / n, -0.1, w, J); res.append((n, worst, dl["dK"], low)); print(f"  n {n}: actual |K_e - K_0| on {len(pts)} points of the contour at most {worst:.4f}, bound {dl['dK']:.4f}, smallest bound/actual over the points {low:.2f}")
        check(f"n {n}: the bound covers the actual change at every point", low >= 1)
    csv_out(*[("verify", f"n {n}", f"{wo:.5f} {bo:.5f}", f"actual and bound of |K_e - K_0|; smallest ratio {lo:.2f}") for n, wo, bo, lo in res])


def right_edge(n0, e1, w, scale=1.0):
    """the least integer R >= 2 with |K_e(lam)| < 0.99 for Re lam >= R and every e <= e1: A_e = (1 + e(2j + 1))/(2j + 1 + lam + i mu w) is A_0's size plus at most e, so
    |K_e| <= (c^2/rho + d0 c W/2)/(4R - 3) + rho d0 G/(2(1 + R)) + e1 Sn  (the A B gain of A_all_modes.md 2 for the fields at e, d0 in place of |Y|)"""
    dl = delta(n0, e1, 2.0, w, 60, scale)
    if dl is None: return None
    ne = dl["ne"]; r = RHO; d0 = dl["d0"]; R = 2
    while ((ne["c"] ** 2 / r + d0 * ne["c"] * ne["W"] / 2) / (4 * R - 3) + r * d0 * ne["G"] / (2 * (1 + R)) + e1 * dl["Sn"]) >= 0.99:
        R += 1
        if R > 10 ** 5: return None
    return R


def bound():
    """e1 from piece records: all columns of 1 - X'(1 - K_e) stay below 1 for e <= e1 on the pieces, by |X'A| times the change of the rest (norms alone).
        mode_n1.py bound CENTER.json RECORDS.jsonl... --radius=R --Jc=60 --Mc=31 [--J= --M=] [--e1=E] [--scale=S] [--control=1]
    --e1 asks whether E is allowed (exit 1 when not); --control=1 requires e1_max to pass and 10 e1_max to fail; --scale multiplies the drift of (Y, w), a planted error"""
    import json
    names = a_[2:]; recs = [json.loads(l) for f in names for l in open(f)]; assert recs, "no records"; scale = float(kw.get("scale", 1.0))
    F, n0 = field_norms(a_[1], recs[0]["J"], recs[0]["M"]); n0["w"] = F.w; Op0 = n0["c"] ** 2 / RHO + n0["Y"] * (n0["c"] * n0["W"] + RHO * n0["G"]) / 2
    print(f"  fields at D = infinity: |Y| {n0['Y']:.3f} |c| {n0['c']:.4f} |W| {n0['W']:.3f} |Z| {n0['Z']:.3f} |G| {n0['G']:.3f} |E| {n0['E']:.3f}; Op_0 {Op0:.1f}; w {F.w:.9f}; drift |Y_e - Y_0| <= {Y_SLOPE:g} e, |w_e - w_0| <= {W_SLOPE:g} e", flush=True)
    rows = []; worst = np.inf
    for i, rec in enumerate(recs):
        e = e1_max(rec, n0, Op0, scale); b = piece_bound(rec, n0, max(e, 1e-16), Op0, scale); worst = min(worst, e)
        print(f"  piece {i}: {rec['start'][0]:+.3f}{rec['start'][1]:+.3f}i to {rec['end'][0]:+.3f}{rec['end'][1]:+.3f}i: near {rec['near']:.3f} high {rec['high']:.3f} wide {rec['wide']:.3f} X'A {rec['XA']:.2e}: e1 = {e:.3e} (n >= {1 / e if e else np.inf:.2e}); at e1: near {b['near']:.3f} = {rec['near']:.3f} + {b['blk']:.3f} (X'A part) + {b['outr']:.3f} (rows outside), high {b['high']:.3f}, wide {b['wide']:.3f}; eps_J {b['epsJ']:.2e} e1, |S_e| {b['Op_e']:.1f}, |S_e - S_0| {b['dS']:.2e} e1 -> {b['dS'] / max(e, 1e-300):.1f} per unit e")
        rows.append(("bound", f"piece {i} {rec['start'][0]:+.3f}{rec['start'][1]:+.3f}i", f"{e:.4e}", f"e1 by norms; near {rec['near']:.3f}; X'A {rec['XA']:.3e}; J {rec['J']} M {rec['M']}"))
    print(f"  smallest e1 {worst:.3e}: N1 = 1/e1 = {1 / worst if worst else np.inf:.3e} on these pieces", flush=True)
    for e_ in (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 5e-4):
        R = right_edge(n0, max(e_, 1e-30), F.w, scale); print(f"  to the right: |K_e(lam)| < 0.99 for Re lam >= {R} when e <= {e_:g}"); rows.append(("right", f"e {e_:g}", f"{R}", "least integer R with |K_e| < 0.99 for Re lam >= R, by norms"))
    if "states" in kw: verify(kw["states"], n0, F.w)
    if "e1" in kw: check(f"e1 = {float(kw['e1']):g} is allowed", float(kw["e1"]) <= worst)
    if "control" in kw: check(f"e1_max = {worst:.3e} is allowed", all(max(piece_bound(r_, n0, worst, Op0, scale)[k] for k in ("near", "high", "wide")) < 1 for r_ in recs)); check(f"10 e1_max is refused", any(piece_bound(r_, n0, 10 * worst, Op0, scale) is None or max(piece_bound(r_, n0, 10 * worst, Op0, scale)[k] for k in ("near", "high", "wide")) >= 1 for r_ in recs))
    csv_out(*rows)


def boxdeg():
    """How wide a box in e one expansion can take: F_e(lam) = 1 - K_e(lam) on the block at the 10 Chebyshev nodes of [0, 1/2000] (states bx_*), the polynomial of degree d through them
    (least squares for d < 9), and its error at 6 other e of the box, in the three measures of the pilot: |dF|, |T dF| (the inverse without the border, column sums) and |s^-1 U* dF V| (the border).
    The border measure is the one that needs the most orders: it must be below 1/2 for the expansion to serve the box.
        mode_n1.py boxdeg STATES_DIR"""
    mp, KE = modes_class(); d = a_[1]; rho = float(kw.get("rho", 0.045)); J, M = (int(v) for v in kw.get("box", "30:17").split(":")); k = 6
    Ds = open(os.path.join(d, "boxD.txt")).read().strip().split(","); Ds = [v.split(":")[-1] for v in Ds]; nodes, tests = Ds[:10], Ds[10:]
    load = lambda D: KE(os.path.join(d, f"bx_17_46_{D}.npz"), J, M, rho); mn = [load(D) for D in nodes]; mt = [load(D) for D in tests]; m0 = KE(STATES(d, None), J, M, rho)
    en = np.array([m.e for m in mn]); et = np.array([m.e for m in mt]); h = 2.5e-4; xs = (en - h) / h; xt = (et - h) / h; rows = []
    print(f"  nodes e from {en.min():.2e} to {en.max():.2e}; tests {et.min():.2e} to {et.max():.2e}", flush=True)
    pts = [complex(-0.1, 0.0), complex(-0.1, 0.5 * m0.w), complex(-0.1, m0.w), complex(0.5, 0.0), complex(1.5, 0.0), complex(1.5, m0.w), complex(3.0, 0.0), complex(0.5, m0.w)]
    for deg in range(1, 10):
        worst = np.zeros(3)
        for l in pts:
            F = np.array([m.F(l) for m in mn]); Ft = np.array([m.F(l) for m in mt]); sh = F.shape; V = np.polynomial.chebyshev.chebvander(xs, deg)
            coef = np.linalg.lstsq(V, F.reshape(len(xs), -1), rcond=None)[0]; P = (np.polynomial.chebyshev.chebvander(xt, deg) @ coef).reshape(Ft.shape)
            Fc = (F[np.argmin(abs(xs))] + F[np.argmax(xs)]) / 2; U, sv, Vh = np.linalg.svd(m0.F(l)); Uk = U[:, -k:]; Vk = Vh[-k:].conj().T; Tm = (Vh[:-k].conj().T / sv[:-k]) @ U[:, :-k].conj().T
            for E in P - Ft:
                v = np.array([np.abs(E).sum(0).max(), np.abs(Tm @ E).sum(0).max(), np.abs((Uk.conj().T @ E @ Vk) / sv[-k:][:, None]).sum(0).max()]); worst = np.maximum(worst, v)
        print(f"  degree {deg}: |dF| {worst[0]:.1e}, |T dF| {worst[1]:.1e}, |s^-1 U* dF V| {worst[2]:.1e}", flush=True); rows.append(("boxdeg", f"degree {deg}", " ".join(f"{x:.3e}" for x in worst), f"error of the polynomial in e on [0, 1/2000] at 6 test e; points {len(pts)}; box {J},{M}; measures dF, T dF, border")); csv_out(rows[-1])


def driftcmd():
    """the drift of the center on [0, 1/2000]: w from the certified polynomial of data/nk_box1.json, Y from the Chebyshev fit through the 10 states bx_*:
    |Y(e) - Y(0)| <= sum_k |Y_k| |T_k(s) - T_k(-1)|, s = (e - 1/4000) 4000, over a grid, divided by e, against Y_SLOPE; and w(e) - w(0) against W_SLOPE.
        mode_n1.py drift STATES_DIR"""
    mp, KE = modes_class(); d = a_[1]; Ds = [v.split(":")[-1] for v in open(os.path.join(d, "boxD.txt")).read().strip().split(",")][:10]
    ms = [KE(os.path.join(d, f"bx_17_46_{D}.npz"), 10, 5, RHO) for D in Ds]; m0 = KE(STATES(d, None), 10, 5, RHO); h = 2.5e-4; xs = np.array([(m.e - h) / h for m in ms])
    Ya = np.array([m.Y for m in ms]); V = np.polynomial.chebyshev.chebvander(xs, 9); co = np.linalg.solve(V, Ya.reshape(10, -1)).reshape(Ya.shape)
    nk = np.array([np.abs(c).sum() for c in co]); T = lambda k, x: np.cos(k * np.arccos(np.clip(x, -1, 1)))
    grid = np.linspace(1e-7, 5e-4, 200); worst = 0.0
    for e in grid:
        x = (e - h) / h; worst = max(worst, sum(nk[k] * abs(T(k, x) - T(k, -1.0)) for k in range(1, 10)) / e)
    ws = max(abs(omega_poly(e)) / e for e in grid)
    print(f"  |Y(e) - Y(0)| / e <= {worst:.3f} on (0, 1/2000] (sum of |Y_k| over k = {nk[0]:.3f}, {nk[1]:.2e}, {nk[2]:.2e}, ..., {nk[9]:.1e}); Y_SLOPE = {Y_SLOPE:g}")
    print(f"  |w(e) - w(0)| / e <= {ws:.4f} from nk_box1.json on (0, 1/2000]; W_SLOPE = {W_SLOPE:g}")
    check("Y_SLOPE covers the fit", worst <= Y_SLOPE); check("W_SLOPE covers the certified polynomial", ws <= W_SLOPE)
    csv_out(("drift", "|Y(e)-Y(0)|/e", f"{worst:.4f}", "Chebyshev fit through 10 float64 states, triangle inequality; not certified"), ("drift", "|w(e)-w(0)|/e", f"{ws:.5f}", "certified polynomial of nk_box1.json"))


def transport():
    """what the exact vectors buy: the similarity R_e = 1 + (h_e - h_0) phi with R_e h_0 = h_e for the shifts of theta and of t (h = Y_theta and (2T + 1 + w d_theta) Y at e), phi the
    pseudo-inverse of (h_0), applied to F_e: n |F_0^-1 (F_0 - R_e^-1 F_e R_e)| against n |F_0^-1 (F_0 - F_e)|, column sums, at points of the contour, n = 2000
        mode_n1.py transport STATES_DIR"""
    mp, KE = modes_class(); d = a_[1]; rho = float(kw.get("rho", 0.045)); J, M = (int(v) for v in kw.get("box", "30:17").split(":")); n = int(kw.get("n", 2000))
    m0 = KE(STATES(d, None), J, M, rho); me = KE(STATES(d, n), J, M, rho); H0 = np.stack([m0.vec("theta"), m0.vec("t")], 1); He = np.stack([me.vec("theta"), me.vec("t")], 1)
    R = np.eye(len(m0.inn)) + (He - H0) @ np.linalg.pinv(H0); Ri = np.linalg.inv(R); rows = []
    for l in (complex(-0.1, 0), complex(-0.1, 0.5 * m0.w), complex(-0.1, m0.w), complex(0.5, m0.w), complex(2.0, m0.w)):
        F0 = m0.F(l); Fe = me.F(l); X = np.linalg.inv(F0); a = n * np.abs(X @ (F0 - Fe)).sum(0).max(); b = n * np.abs(X @ (F0 - Ri @ Fe @ R)).sum(0).max()
        print(f"  lam {l:.3f}: n|F0^-1 dF| {a:.2e}, with the vectors transported {b:.2e} (gain {a / b:.1f})", flush=True); rows.append(("transport", f"n {n}; lam {l:.3f}", f"{a:.3e} {b:.3e}", f"n|F0^-1 dF| without and with the right vectors of 0 and 1 transported; box {J},{M}"))
    csv_out(*rows)


def csv_out(*rows):
    if "csv" not in kw: return
    new = not os.path.exists(kw["csv"])
    with open(kw["csv"], "a") as fh:
        fh.write("kind,where,value,note\n" if new else "")
        for r_ in rows: fh.write(",".join(str(v).replace(",", ";") for v in r_) + "\n")


COMMANDS = {"form": form, "first": first, "pilot": pilot, "bound": bound, "boxdeg": boxdeg, "transport": transport, "drift": driftcmd}


def main():
    global a_
    a_ = a = [v for v in sys.argv[1:] if not v.startswith("--")]
    assert a and a[0] in COMMANDS, __doc__
    COMMANDS[a[0]](); print("all ok" if not bad else f"{bad} checks failed"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
