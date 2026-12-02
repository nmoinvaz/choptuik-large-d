#!/usr/bin/env python3
"""The nearly static layer (static_layer.py) solved, and checked against the exact CSS equations at kappa = k sqrt(n).

Part A, the reduced layer. With d = b - 1, S = chi Y - sqrt2 k and d = k^2 + Y^2 (1 - chi^2)/2, the system
    chi' = chi d,    (1 - chi^2) Y' = chi [S (1 + d) + chi d Y]          (' = d/dxi, xi = n ln(beta x))
has a sonic point at chi = 1 (the outgoing characteristic at rest relative to the front). It is a saddle; the
regular solution passes it at Y_s = sqrt2 k (1 + k^2)/(1 + 2k^2) with a unique slope. All solutions approach the
outer asymptote Y = sqrt2 k/chi (= xi^{-1/2}) as chi -> infinity, so the outer region imposes no further
condition, and inward (chi -> 0, behind the front) Y -> Y_inf and d -> d_inf = k^2 + Y_inf^2/2. Reported per k:
Y_inf, d_inf, the compactness 1 - 1/b = d_inf/(1 + d_inf) behind the front, max d, and the distance in xi from
the sonic point to the front (S = -sqrt2 k/2). Planted truth: as k -> 0, d_inf/k -> Y1(-inf)^2/2 = 1.626860
(layer.py).

Part B, finite n. The exact CSS equations (hp/src/model.rs; E1, E3, E4 in l = ln x, with b from the momentum
constraint M = 0, (n-1)(b-1) = p^2 + m^2 - (c/x)(p^2 - m^2), which with E1, E3, E4 implies E2,
notes/SUPERCRITICAL.md 2.6) are integrated from the sonic point x = c = 1 (scale invariance x -> a x, c -> a c),
where regularity of E3 fixes p from m. Inward to the frozen region (c -> 0) and outward to the stationary
solution, where kappa = lim c/x. Brady's kappa_B = [c(p - m)/x - (p + m)]/(2 sqrt(2 pi)) is constant along CSS
solutions (brady_map.py, check 2), so kappa = -sqrt2 m at the sonic point; the outward integration checks it. The
frozen u_inf = (n-1)(b-1) is compared with n d_inf(k). E2's residual is monitored (chain rule, no differencing).

Criteria (posted on #359 before the run): A: d_inf/k at k = 1e-4 within 1e-3 of 1.626860. B: for k = 0.5, 1, 2,
|u_inf/(n d_inf(k)) - 1| falls with n (400, 1600, 6400) and is < 0.03 at n = 6400, and E2's relative residual
stays < 1e-6; control: the first layer's u_inf = 1.626860 k n is off by > 0.2 at k = 1 and 2. Exit 1 otherwise.

    python3 static_front.py
    python3 static_front.py --mutate=reg      # regular slope at the sonic point with the wrong sign
    python3 static_front.py --mutate=mom      # Part B with u = p^2 + m^2 (the constraint's c-term dropped): must FAIL
    python3 static_front.py --mutate=const    # Part A with S - chi Y = -2k instead of -sqrt2 k: must FAIL
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
R2 = np.sqrt(2.0)
UINF = 1.626860                       # layer.py: Y1(-inf)^2/2
ok = True


# ---------------- Part A: the reduced layer
AC = 2.0 if mut == "const" else R2   # the first integral S - chi Y = -AC k (the control: 2 instead of sqrt2)


def dfun(Y, chi, k):
    return AC * AC * k * k / 2 + Y * Y * (1 - chi * chi) / 2    # = (Y^2 + S^2)/2 - chi Y S


def red_rhs(k):
    def f(lnchi, Z):                  # independent variable ln chi; Z = (Y, xi)
        Y = Z[0]
        chi = np.exp(lnchi)
        d = dfun(Y, chi, k)
        S = chi * Y - AC * k
        N = chi * (S * (1 + d) + chi * d * Y)
        return [N / ((1 - chi * chi) * d), 1.0 / d]      # dY/dln chi = chi Y'/chi', dxi/dln chi = 1/d
    return f


def reduced(k):
    Ys = AC * k * (1 + AC * AC * k * k / 2) / (1 + AC * AC * k * k)
    # slope dY/dchi at the sonic point: L'Hopital on N/D, D = (1 - chi^2) d, D_Y = 0, D_chi = -2k^2
    h = 1e-7

    def N(Y, chi):
        d = dfun(Y, chi, k)
        return chi * ((chi * Y - AC * k) * (1 + d) + chi * d * Y)
    NY = (N(Ys + h, 1.0) - N(Ys - h, 1.0)) / (2 * h)
    Nc = (N(Ys, 1.0 + h) - N(Ys, 1.0 - h)) / (2 * h)
    sig = -Nc / (AC * AC * k * k + NY) * (-1 if mut == "reg" else 1)
    eps = 1e-6
    f = red_rhs(k)
    inn = solve_ivp(f, [np.log(1 - eps), np.log(1e-14)], [Ys - sig * eps, 0.0], method="LSODA", rtol=1e-11,
                    atol=1e-14, dense_output=True)
    out = solve_ivp(f, [np.log(1 + eps), np.log(30.0)], [Ys + sig * eps, 0.0], method="LSODA", rtol=1e-11,
                    atol=1e-14)
    Yinf = inn.y[0, -1]
    lc = inn.t
    Y = inn.y[0]
    chi = np.exp(lc)
    d = dfun(Y, chi, k)
    S = chi * Y - AC * k
    # front: S = -sqrt2 k/2
    i = np.argmax(S < -AC * k / 2)
    xf = np.interp(-AC * k / 2, [S[i], S[i - 1]], [inn.y[1, i], inn.y[1, i - 1]]) if i > 0 else np.nan
    asym = out.y[0, -1] * 30.0 / (AC * k)                # Y chi/(sqrt2 k) at chi = 30: -> 1 on the outer asymptote
    dinf = d[-1]
    return dict(k=k, Ys=Ys, Yinf=Yinf, dinf=dinf, comp=dinf / (1 + dinf), dmax=np.max(d), xi_front=xf, asym=asym,
                ok=inn.status == 0 and out.status == 0)


print("Part A: the reduced layer (k = kt/sqrt(n))")
print("      k        Y_s          Y_inf       d_inf      d_inf/k   1-1/b behind   max d     xi_front-xi_s  "
      "Y chi/(sqrt2 k) at chi=30")
tabA = {}
for k in (1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 10.0):
    r = reduced(k)
    tabA[k] = r
    ok &= bool(r["ok"])
    print(f"   {k:7.4g}  {r['Ys']:.6e}  {r['Yinf']:.6e}  {r['dinf']:.6e}  {r['dinf'] / k:.6f}  {r['comp']:.6f}"
          f"     {r['dmax']:.4e}  {r['xi_front']:+.4e}     {r['asym']:.6f}")
pA = abs(tabA[1e-4]["dinf"] / 1e-4 - UINF) < 1e-3
print(f"   A: d_inf/k at k = 1e-4 = {tabA[1e-4]['dinf'] / 1e-4:.6f} vs {UINF} -> {'pass' if pA else 'FAIL'}")
ok &= pA


# ---------------- Part B: exact CSS equations from the sonic point
def css_rhs(n):
    def f(l, Z):
        p, m, lc = Z
        x, c = np.exp(l), np.exp(lc)
        X = c / x
        u = p * p + m * m - (0 if mut == "mom" else X * (p * p - m * m))      # momentum constraint M = 0
        Rp = c * ((u - 1) * p + 0.5 * n * (p + m))
        Rm = c * (-(u - 1) * m - 0.5 * n * (p + m))
        return [Rp / (x - c), Rm / (x + c), u]
    return f


def sonic_start(n, m0, sgn, dl):
    """Regular first-order Taylor start at l = sgn dl from the sonic point x = c = 1."""
    u0 = 2 * m0 * m0
    p0 = -0.5 * n * m0 / (u0 - 1 + 0.5 * n)

    def parts(p, m, lc, l):
        x, c = np.exp(l), np.exp(lc)
        X = c / x
        u = p * p + m * m - (0 if mut == "mom" else X * (p * p - m * m))
        return c * ((u - 1) * p + 0.5 * n * (p + m)), c * (-(u - 1) * m - 0.5 * n * (p + m)), u
    Rp0, Rm0, _ = parts(p0, m0, 0.0, 0.0)
    m1, l1 = Rm0 / 2, u0
    hs = 1e-30
    dRp = [np.imag(parts(*(np.array([p0, m0, 0.0, 0.0], complex) + 1j * hs * np.eye(4)[i]))[0]) / hs
           for i in range(4)]
    p1 = (dRp[1] * m1 + dRp[2] * l1 + dRp[3]) / (1 - u0 - dRp[0])
    if mut == "reg":
        p1 = -p1
    l = sgn * dl
    return [p0 + p1 * l, m0 + m1 * l, l1 * l]


def css_solve(n, m0):
    dl = 1e-6 / n
    f = css_rhs(n)
    stop_c = lambda l, Z: Z[2] - np.log(1e-40)
    stop_c.terminal = True
    inn = solve_ivp(f, [-dl, -60.0 / n - 5.0 / np.sqrt(n)], sonic_start(n, m0, -1, dl), method="Radau", rtol=1e-10,
                    atol=1e-13, events=stop_c, dense_output=True)
    out = solve_ivp(f, [dl, 12.0], sonic_start(n, m0, +1, dl), method="Radau", rtol=1e-10, atol=1e-13)
    p, m, lc = inn.y[:, -1]
    x, c = np.exp(inn.t[-1]), np.exp(lc)
    uinf = p * p + m * m - (0 if mut == "mom" else c / x * (p * p - m * m))
    kap = np.exp(out.y[2, -1] - out.t[-1])
    # E2's residual along the inward solution, (ln b)_l - (P - u) with b from M = 0 and the l-derivative by the
    # chain rule along E1, E3, E4 (no differencing)
    e2 = 0.0
    for l_, Z_ in zip(inn.t, inn.y.T):
        p_, m_, lc_ = Z_
        dp, dm, dlc = f(l_, Z_)
        X_ = np.exp(lc_ - l_)
        P2, D2 = p_ * p_ + m_ * m_, p_ * p_ - m_ * m_
        U = P2 - (0 if mut == "mom" else X_ * D2)
        dU = 2 * p_ * dp + 2 * m_ * dm - (0 if mut == "mom" else X_ * (dlc - 1) * D2 + X_ * (2 * p_ * dp - 2 * m_ * dm))
        e2 = max(e2, abs(dU / (n - 1 + U) - (P2 - U)) / P2)
    return kap, uinf, e2, inn.status >= 0 and out.status == 0


print("Part B: the exact CSS equations at kappa = k sqrt(n), from the sonic point")
tabB = {}
for k in (0.5, 1.0, 2.0):
    dinf = reduced(k)["dinf"]
    for n in (400, 1600, 6400):
        m0 = -k * np.sqrt(n / 2)                          # kappa_B conserved: kappa = -sqrt2 m at the sonic point
        kap, uinf, e2, good = css_solve(n, m0)
        good &= abs(kap / (k * np.sqrt(n)) - 1) < 1e-8      # the outward integration reaches kappa = k sqrt(n)
        rel = uinf / (n * dinf) - 1
        rel1 = uinf / (UINF * k * n) - 1
        tabB[(k, n)] = (rel, rel1, e2)
        ok &= bool(good)
        print(f"   k = {k}, n = {n:5d}: m_s = {m0:+.6f}, kappa/sqrt(n) at the outer end {kap / np.sqrt(n):.10f}, "
              f"u_inf/n = {uinf / n:.6f} vs d_inf = {dinf:.6f}: rel {rel:+.3e};  first layer {UINF * k:.6f}: rel "
              f"{rel1:+.3e};  E2 residual {e2:.1e}")
for k in (0.5, 1.0, 2.0):
    rs = [abs(tabB[(k, n)][0]) for n in (400, 1600, 6400) if (k, n) in tabB]
    if len(rs) < 3:
        ok = False
        continue
    sl = np.polyfit(np.log([400, 1600, 6400]), np.log(rs), 1)[0]
    pB = sl < 0 and rs[-1] < 0.03 and all(tabB[(k, n)][2] < 1e-6 for n in (400, 1600, 6400))
    ctl = abs(tabB[(k, 6400)][1]) > 0.2 if k >= 1 else True
    print(f"   B k = {k}: |rel| falls like n^{sl:.3f}, {rs[-1]:.3e} at n = 6400 -> {'pass' if pB else 'FAIL'}"
          + (f";  control (first layer) off by {abs(tabB[(k, 6400)][1]):.3f} -> "
             f"{'fires' if ctl else 'DOES NOT FIRE'}" if k >= 1 else ""))
    ok &= pB and ctl
print("PASS" if ok else "FAIL", f"(mutation: {mut})" if mut else "")
sys.exit(0 if ok else 1)
