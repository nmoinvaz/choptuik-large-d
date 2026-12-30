#!/usr/bin/env python3
"""vector_waves.py: time-domain waves of vector type (the metric's own waves) on the echoing solution 1, D = 3.2 to 6 (#1335, notes/VECTOR_WAVES.md).

The vector type of proof/A_all_modes_vector.md section 1 is M[Omega] = 0, a wave equation with weight r^(-n) and potential (l - 1)(l + n) / r^2, n = D - 2, and F_a = r^(1-n) eps_ab D^b Omega.
In psi = Omega / r^n it is the test field's equation of ring_waves.py with one more term in the potential (`eqs` checks this):
    psi_tau = -psi_xi + c Pi,      Pi_tau = -Pi_xi - Pi + c e^(-2 xi) [psi_xi,xi + (n - 1) a^2 psi_xi - (a^2 Lam - n^2 (a^2 - 1)) psi],      Lam = l (l + n - 1), xi = ln x.
psi is regular like x^l, and e^(lam tau) in psi is the rate of F_a and of the perturbation of the metric in an orthonormal frame (`eqs`).  Growth is Re lam > 0.
This file imports ring_waves.py and replaces its potential.  --var=omega solves for Omega itself (weight r^(-n), potential (l - 1)(l + n), regular like x^(n+l)); its rate plus n is reported.  --type=test leaves
the test field unchanged.  Float64 only; no 80-bit longdouble.

    vector_waves.py eqs [--mutate=notwist|weight|shift|coord]              sympy: the reduced equations from section 1's M[Omega] with a manufactured solution, the rate relation, flat space, the exact mode l = n
    vector_waves.py mms [--var=psi|omega --mutate=notwist|weight]          the solver's own right-hand side on a manufactured background and field, against the source computed from M[Omega]
    vector_waves.py flat [--var=psi|omega --mutate=notwist|weight|shift]   planted: flat space's exact solutions of rate -l - k come back over one half echo
    vector_waves.py exact BG.npz .. [--var= --csv=CSV --mutate=notwist]    planted on the background: psi = x^l at l = n is an exact solution of rate -n (D = 4, l = 2 is the integer case)
    vector_waves.py stored BGDIR [--csv=CSV --mutate=notwist]              the stored vector rates of mode_wave_grid2.py at D = 6, 5, l = 2, 3, by evolving the pencil's eigenfunction
    vector_waves.py resid200 STATE [--csv=CSV --mutate=notwist]            the eigenvector of mode_vector.py at D = 200 put into the psi equation (STATE: first_200.npz)
    vector_waves.py rates BG.npz L [--type=vector|test --var= --nochecks --csv=CSV]      the leading rates with the three checks of ring_waves.py
    vector_waves.py scan BGDIR --Ds=.. --ls=.. --csv=CSV [--type= --var= --nochecks --set=m1|m2]
    vector_waves.py steps BGDIR --Ds=.. --ls=.. [--csv=CSV --mutate=notwist]    the rates of vector_waves_rates.csv again by the implicit step, as `steps` of ring_waves.py
    vector_waves.py second BG.npz L --at=RE,IM --grids=N:delta,.. [--csv=CSV --mutate=notwist]    the full monodromy on Chebyshev nodes in x
    vector_waves.py slope BGDIR .. --csv=CSV                              how far each sampled background breaks x c_x = (n - 1) c (a^2 - 1)
    vector_waves.py merge OUT.csv IN.csv ..                               one file, D from the top, l, rank
    vector_waves.py score [--mutate=shift]                                the tables of the note from the CSVs beside this file, their checks, and vector_waves_ends.csv
The files beside this script and the commands that write them (from the repository root; BG the folder of the sampled backgrounds, raw output of the run; set m1 and m2 are two harmonic counts of the state):
    vector_waves.py scan BG --set=m1 --Ds=.. --ls=.. --csv=OUT.csv; merge solver/newmath/vector_waves_rates.csv OUT*.csv
    vector_waves.py scan BG --set=m2 --nochecks --Ds=.. --ls=.. --csv=OUT.csv; merge solver/newmath/vector_waves_m2.csv OUT*.csv
    vector_waves.py scan BG --set=m1 --type=test --Ds=3.6,3.55 --ls=.. --csv=OUT.csv; merge solver/newmath/vector_waves_test.csv OUT*.csv
    vector_waves.py scan BG --set=m1 --var=omega --nochecks --Ds=.. --ls=.. --csv=OUT.csv; merge solver/newmath/vector_waves_omega.csv OUT*.csv
    vector_waves.py scan BG --set=m2 --type=test --nochecks --Ds=3.6,3.55 --ls=.. --csv=OUT.csv; merge solver/newmath/vector_waves_test_m2.csv OUT*.csv
    vector_waves.py rates BG/STATE.npz 64 --csv=OUT.csv; merge solver/newmath/vector_waves_l64.csv OUT*.csv    (D = 3.2, 3.3, 3.4)
    vector_waves.py rates BG/STATE.npz L --diss=0.5|2 --nochecks --csv=OUT.csv; merge solver/newmath/vector_waves_diss.csv OUT*.csv    (dissipation; the rows of diss 5 are in vector_waves_rates.csv)
    vector_waves.py score                                          writes solver/newmath/vector_waves_ends.csv
    vector_waves.py second BG/STATE.npz L --at=.. --grids=.. --csv=solver/newmath/vector_waves_second.csv
    vector_waves.py second BG/STATE.npz L --type=test --at=.. --grids=.. --csv=solver/newmath/vector_waves_second_test.csv
    vector_waves.py exact BG/*.npz --csv=solver/newmath/vector_waves_exact.csv
    vector_waves.py stored BG --csv=solver/newmath/vector_waves_stored.csv
    vector_waves.py resid200 STATES/first_200.npz --csv=solver/newmath/vector_waves_resid200.csv
    vector_waves.py slope BG --csv=solver/newmath/vector_waves_slope.csv
    vector_waves.py steps BG --Ds=D --ls=2,3,4,6,8,12,16 --csv=solver/newmath/vector_waves_steps.csv    (one run for each D of 3.2, 3.3, 3.4, 3.5, 3.8, 4, 5)
"""
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MUTANTS = (None, "notwist", "weight", "shift", "coord")
MUT = next((v[9:] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
assert MUT in MUTANTS, MUT
sys.argv = [v for v in sys.argv if not v.startswith("--mutate")]           # ring_waves.py and the modules below read sys.argv and know other mutants
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ring_waves as rw  # noqa: E402

kw, say = rw.kw, rw.say
TYPE, VAR = kw.get("type", "vector"), kw.get("var", "psi")
assert TYPE in ("vector", "test") and VAR in ("psi", "omega")

# the states of the two harmonic counts, by D: the names of the sampled backgrounds in BG (lift1231: raw I1231; d4hm, lowDhm, lowDvh: hp/data/lowD_states)
SETS = {"m1": {3.2: "lift1231_D3.2000_M256_nq400", 3.3: "lift1231_D3.3000_M192_nq400", 3.4: "lift1231_D3.4000_M192_nq400", 3.5: "lift1231_D3.5000_M192_nq240", 3.55: "lift1231_D3.5500_M256_nq240",
               3.6: "lift1231_D3.6000_M160_nq240", 3.8: "lift1231_D3.8000_M160_nq240", 4.0: "d4hm_D4.0000_M96_nq160", 5.0: "lift1231_D5.0000_M96_nq160", 6.0: "lift1231_D6.0000_M96_nq160"},
        "m2": {3.2: "lowDhm_x0.000625-0.95_D3.2000_M192_rn_nq400", 3.3: "lift1231_D3.3000_M256_nq400", 3.4: "lift1231_D3.4000_M256_nq400", 3.5: "lift1231_D3.5000_M256_nq240", 3.55: "lift1231_D3.5500_M192_nq240",
               3.6: "lowDvh_D3.6000_M128_nq240", 3.8: "lift1231_D3.8000_M128_nq240", 4.0: "d4hm_p1_D4.0000_M128_nq240", 5.0: "lift1231_D5.0000_M128_nq240"}}


def bg_file(bgdir, D, which="m1"):
    return os.path.join(bgdir, SETS[which][D] + ".npz")


def twist(a2, n):
    """the term n^2 (a^2 - 1) the vector type takes off the test field's potential a^2 Lam, in psi = Omega / r^n"""
    return 0.0 * a2 if MUT == "notwist" else n * n * (a2 - 1)


class VGrid(rw.Grid):
    """ring_waves.Grid with the potential of the vector type: in psi (var = psi) or in Omega itself (var = omega)"""
    var = VAR

    def __init__(s, bg, l, xmin=0.01, dxi=0.02, order=6, cfl=0.8, diss=50.0, xs=None, sig0=30.0):
        super().__init__(bg, l, xmin, dxi, order, cfl, diss, xs, sig0)
        s.shift = 0.0
        if s.var == "omega":                                            # Omega ~ x^(n + l) at the center
            s.shift = s.n + (1.0 if MUT == "shift" else 0.0)
            s.D1, s.D2 = s.stencils(order, s.m, l + s.n); s.Dd = s.dissipation(4, l + s.n) * (diss / 256.0)

    def coeffs(s, taus):
        c, E, E1, E2 = super().coeffs(taus)
        a2 = np.broadcast_to(s.bg.series(s.Hc, s.Ha, taus)[1], c.shape); n = s.n; l = s.l
        if s.var == "psi":
            E2 = E2 - E * twist(a2, n)
        else:
            friction = n if MUT == "weight" else -n                     # the weight r^(-n); r^(+n) is the test field's
            E1 = E * ((n - 1) * a2 + friction - n)
            E2 = E * a2 * (l - 1.0) * (l + n)
        return c, E, E1, E2


if TYPE == "vector":
    rw.Grid = VGrid
BaseGrid = VGrid.__mro__[1]


def rates(bg, l, *a, **k):
    """ring_waves.rates on the grid of the chosen type and variable; in Omega the rate of the metric perturbation is the rate of Omega plus n"""
    out, g, Q = rw_rates(bg, l, *a, **k)
    shift = getattr(g, "shift", 0.0)
    for r in out:
        r["re"] += shift
    return out, g, Q


rw_rates = rw.rates
rw.rates = rates


# ------------------------------------------------------------------------------------------------ 1. the equation
def eqs():
    """sympy, from section 1 of proof/A_all_modes_vector.md: M[Omega] = (alpha a)^-1 [d_r(alpha Omega_r / a) - d_t(a Omega_t / alpha)] - n Omega_r / (r a^2) - (l - 1)(l + n) Omega / r^2"""
    import sympy as sp
    bad = 0

    def check(label, ok, info=""):
        nonlocal bad
        bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {label} {info}", flush=True)

    t = sp.Symbol("t", negative=True)                              # the collapse is at t = 0
    r, x, tau = sp.symbols("r x tau", positive=True)
    n, l = sp.symbols("n l", positive=True)
    al, a = sp.Function("al")(t, r), sp.Function("a")(t, r)
    psi = sp.Function("psi")(t, r)
    lamV, lamT = (l - 1) * (l + n), l * (l + n - 1)

    def M(Om, al_, a_, nn, LamV, weight=1):
        return ((sp.diff(al_ * sp.diff(Om, r) / a_, r) - sp.diff(a_ * sp.diff(Om, t) / al_, t)) / (al_ * a_) - weight * nn * sp.diff(Om, r) / (r * a_ ** 2) - LamV * Om / r ** 2)

    print("1. psi = Omega / r^n: r^(-n) M[r^n psi] is the test operator with a^2 Lam_T replaced by a^2 Lam_T - n^2 (a^2 - 1), given the background's r c_r / c = (n - 1)(a^2 - 1), c = al / a; symbolic n, l, al, a")
    weight = -1 if MUT == "weight" else 1
    mine = M(r ** n * psi, al, a, n, lamV, weight) / r ** n
    pot = a ** 2 * lamT - (0 if MUT == "notwist" else n ** 2 * (a ** 2 - 1))
    reduced = (sp.diff(psi, r, 2) + (1 + (n - 1) * a ** 2) * sp.diff(psi, r) / r - pot * psi / r ** 2) / a ** 2 - sp.diff(a * sp.diff(psi, t) / al, t) / (al * a)
    diff = mine - reduced
    diff = diff.subs(sp.Derivative(al, r), al * (sp.diff(a, r) / a + (n - 1) * (a ** 2 - 1) / r))
    diff = sp.simplify(sp.expand(sp.powsimp(sp.expand(diff), force=True)))
    check("r^(-n) M[r^n psi] - reduced = 0", diff == 0, "" if diff == 0 else f"(residual {str(diff)[:90]})")

    print("2. manufactured solution: c = exp(x^2 (3/10 + cos(2 tau) / 10)), a^2 = 1 + x c_x / ((n - 1) c), n = 7/5, l = 3, psi = x^l (1 + x^2 sin(2 tau) / 2 + x^4 / 7) e^(3 tau / 10);")
    print("   M[r^n psi] from section 1 in (t, r) against the first-order system (psi, Pi) and (Omega, Pi) in (tau, x): al^2 (-t)^2 r^(-n) M = c S for psi, al^2 (-t)^2 M = c S_Om for Omega")
    nv, lv = sp.Rational(7, 5), 3
    cx_ = sp.exp(x ** 2 * (sp.Rational(3, 10) + sp.cos(2 * tau) / 10))
    a2x = 1 + x * sp.diff(cx_, x) / ((nv - 1) * cx_)
    px = x ** lv * (1 + x ** 2 * sp.sin(2 * tau) / 2 + x ** 4 / 7) * sp.exp(3 * tau / 10)
    sub = {tau: -sp.log(-t), x: r / (-t)}
    f = lambda e: e.subs(sub, simultaneous=True)
    c_, a_ = f(cx_), sp.sqrt(f(a2x))
    al_ = c_ * a_
    psi_ = f(px)
    D = lambda g: sp.diff(g, tau) + x * sp.diff(g, x)
    for var in ("psi", "omega"):
        if var == "psi":
            field, m = px, M(r ** nv * psi_, al_, a_, nv, (lv - 1) * (lv + nv), weight) / r ** nv
            k1 = 1 + (nv - 1) * a2x
            V = a2x * lv * (lv + nv - 1) - (0 if MUT == "notwist" else nv ** 2 * (a2x - 1))
        else:
            field = x ** nv * sp.exp(-nv * tau) * px
            m = M(r ** nv * psi_, al_, a_, nv, (lv - 1) * (lv + nv), weight)
            k1 = (nv - 1) * a2x - 2 * nv + 1
            V = a2x * (lv - 1) * (lv + nv)
        Pi = D(field) / cx_
        S = cx_ * (sp.diff(field, x, 2) + k1 * sp.diff(field, x) / x - V * field / x ** 2) - (D(Pi) + (2 if MUT == "coord" else 1) * Pi)
        worst = 0
        for tt, rr in ((sp.Rational(-7, 10), sp.Rational(2, 5)), (sp.Rational(-13, 10), sp.Rational(9, 10)), (sp.Rational(-1, 4), sp.Rational(1, 5))):
            pt = {t: tt, r: rr}
            lhs = sp.N((al_ ** 2 * (-t) ** 2 * m).subs(pt), 40)
            rhs = sp.N((f(cx_) * f(S)).subs(pt), 40)
            worst = max(worst, abs(lhs - rhs) / abs(lhs))
        check(f"{var}: the covariant form equals the first-order system at three points", worst < 1e-30, f"(largest relative difference {float(worst):.1e})")

    print("3. the rate: F_t = r^(1-n) c Omega_r, F_r = r^(1-n) Omega_t / c; with Omega = e^(k tau) w(x) (c = c(x)) both carry (-t)^-(k + n), and so does psi = Omega / r^n")
    k = sp.Symbol("k")
    w, cf = sp.Function("w"), sp.Function("cf")
    Om = (-t) ** (-k) * w(r / (-t))
    shift = n + (1 if MUT == "shift" else 0)
    for name, F in (("F_t / al", r ** (1 - n) * cf(r / (-t)) * sp.diff(Om, r)), ("F_r / a", r ** (1 - n) * sp.diff(Om, t) / cf(r / (-t))), ("psi", r ** (-n) * Om)):
        g = F * (-t) ** (k + shift)
        g = g.subs(r, x * (-t)).doit()
        z = sp.simplify(sp.diff(g, t))
        check(f"{name} times (-t)^(k + n) depends on x only", z == 0, "" if z == 0 else "(depends on t)")
    print("4. flat space, homogeneity: Omega = r^(n + l) solves M = 0 (l >= 2), so k = -(n + l) and the rate of the metric perturbation is k + n = -l; the regular solutions are polynomials, the rates -l - j")
    Om = r ** (n + l)
    z = sp.simplify(M(Om, sp.Integer(1), sp.Integer(1), n, lamV, weight))
    check("M[r^(n+l)] = 0 on flat space", z == 0, "" if z == 0 else f"(residual {str(z)[:60]})")
    print("5. the exact mode: psi = r^l solves the reduced equation on every background with r c_r / c = (n - 1)(a^2 - 1) when l = n")
    al2 = sp.Function("al")(t, r)
    e = M(r ** n * r ** l, al2, a, n, lamV, weight) / r ** n
    e = e.subs(sp.Derivative(al2, r), al2 * (sp.diff(a, r) / a + (n - 1) * (a ** 2 - 1) / r))
    e = sp.simplify(sp.powsimp(sp.expand(e), force=True))
    want = (l + n) * (n - l) * (a ** 2 - 1) / a ** 2 * r ** (l - 2)
    check("r^(-n) M[r^(n+l)] = (l + n)(n - l)(a^2 - 1) r^(l - 2) / a^2", sp.simplify(e - want) == 0, "")
    print("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


class MadeBg:
    """a manufactured background for `mms`: c = exp(x^2 (0.3 + 0.1 cos 2 tau)), a^2 = 1 + x c_x / ((n - 1) c); the interface of ring_waves.Bg"""
    flat = False

    def __init__(s, n=1.4):
        s.n, s.om, s.D, s.Delta = n, 2.0, n + 2, np.pi

    def at_nodes(s, x):
        return np.asarray(x), np.asarray(x)

    def series(s, Hc, Ha, taus):
        x = Hc[None, :]; q = 0.3 + 0.1 * np.cos(2 * np.asarray(taus))[:, None]
        return np.exp(x ** 2 * q), 1 + 2 * x ** 2 * q / (s.n - 1)


def mms():
    """the right-hand side that ring_waves.Grid.evolve takes with this file's coefficients, on a manufactured background and field, against d_tau of the field computed exactly with the source S of `eqs` 2: the error
    must fall at the order of the stencils.  One RK4 step forward and one back, with the dissipation off, give the right-hand side."""
    l, n = 3, 1.4
    bg = MadeBg(n); bad = 0

    def exact(x, tau):
        """psi, x d_x, x^2 d_x^2 and tau derivatives"""
        s, cs = np.sin(2 * tau), np.cos(2 * tau)
        P = 1 + x ** 2 * s / 2 + x ** 4 / 7; E = np.exp(0.3 * tau)
        xPx, x2Pxx = x ** 2 * s + 4 * x ** 4 / 7, x ** 2 * s + 12 * x ** 4 / 7
        Pt, Ptt = x ** 2 * cs, -2 * x ** 2 * s
        xPtx = 2 * x ** 2 * cs
        f = x ** l * E * P; fx = x ** l * E * (l * P + xPx); fxx = x ** l * E * (l * (l - 1) * P + 2 * l * xPx + x2Pxx)
        ft = x ** l * E * (0.3 * P + Pt); ftt = x ** l * E * (0.09 * P + 0.6 * Pt + Ptt); ftx = x ** l * E * (l * (0.3 * P + Pt) + 0.3 * xPx + xPtx)
        return f, fx, fxx, ft, ftt, ftx
    errs = []
    for dxi in (0.02, 0.01):
        cls = VGrid if TYPE == "vector" else BaseGrid
        g = cls(bg, l, 0.05, dxi, diss=0.0)
        x = g.x; tau = 0.4
        q, qt = 0.3 + 0.1 * np.cos(2 * tau), -0.2 * np.sin(2 * tau)
        c = np.exp(x ** 2 * q); cx_over_c = 2 * x * q; ct_over_c = x ** 2 * qt; a2 = 1 + 2 * x ** 2 * q / (n - 1)
        f, fx, fxx, ft, ftt, ftx = exact(x, tau)
        if VAR == "omega" and TYPE == "vector":                      # field = x^n e^(-n tau) psi
            k = x ** n * np.exp(-n * tau)
            f, fx, fxx, ft, ftt, ftx = (k * f, k * (n * f + fx), k * (n * (n - 1) * f + 2 * n * fx + fxx), k * (ft - n * f), k * (ftt - 2 * n * ft + n * n * f), k * (n * ft - n * n * f + ftx - n * fx))
        xPx_ = fx                                                     # x d_x of the field
        Df = ft + xPx_
        DDf = ftt + 2 * ftx + fxx + xPx_                              # (d_tau + x d_x)^2; x d_x (x d_x f) = x^2 f_xx + x f_x
        Pi = Df / c
        DPi = DDf / c - Df * (ct_over_c + x * cx_over_c) / c
        if VAR == "omega" and TYPE == "vector":
            k1, V = (n - 1) * a2 - 2 * n + 1, a2 * (l - 1) * (l + n)
        else:
            k1 = 1 + (n - 1) * a2
            V = a2 * l * (l + n - 1) - (n * n * (a2 - 1) if TYPE == "vector" else 0)
        S = c * (fxx + (k1 - 0) * fx - V * f) / x ** 2 - (DPi + Pi)  # fxx here is x^2 f_xx and fx is x f_x
        xPi_x = (ftx + fxx + fx) / c - Df / c * cx_over_c * x           # x d_x Pi
        want_P = DPi - xPi_x                                          # d_tau Pi of the manufactured field
        want_W = ft
        W0, P0 = f[:, None], Pi[:, None]
        step = {}
        for h in (1e-6, -1e-6):                                     # the central difference of one step forward and one back
            g.nsteps, g.dt = 1, h
            step[h > 0] = g.evolve(W0.copy(), P0.copy(), tau0=tau)
        dW, dP = [(step[True][i] - step[False][i])[:, 0] / 2e-6 for i in (0, 1)]
        rhs_want = want_P + S                                         # the solver's equation has no source: its d_tau Pi is the manufactured one plus S
        keep = (x < 0.95) & (np.arange(g.N) >= g.m)                  # not the points whose stencil uses the ghost points of the pure x^l
        eW = np.abs(dW - want_W)[keep].max() / np.abs(want_W)[keep].max(); eP = np.abs(dP - rhs_want)[keep].max() / np.abs(rhs_want)[keep].max()
        errs.append((eW, eP)); say(f"  dxi {dxi}: relative error of d_tau of the field {eW:.2e}, of Pi {eP:.2e} (source S has size {np.abs(S)[keep].max() / np.abs(rhs_want)[keep].max():.2f} of the rhs)")
    order = np.log2(errs[0][1] / errs[1][1]); ok = errs[1][1] < 1e-6 and order > 3
    bad += not ok
    say(f"  [{'ok' if ok else 'FAIL'}] {TYPE} in {VAR}: Pi's error falls with order {order:.1f} to {errs[1][1]:.1e} (bar: below 1e-6, order above 3)")
    say("PASS" if not bad else "FAILED"); return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 2. planted
def flat_eigfun(n, l, k, x, power):
    """flat space: e^(lam tau) w with lam = -l - k in psi: w = x^l sum_j c_j x^(2j) as ring_waves.flat_eigfun; in Omega the same times x^n (lam shifts by -n)"""
    w, xw = rw.flat_eigfun(n, l, k, x)
    if not power:
        return w, xw
    return x ** n * w, x ** n * (xw + n * w)


def flat():
    """planted truth, flat space (c = a = 1): the exact solutions of rate -l - k of the metric perturbation, over one half echo.  In psi the equation at a = 1 is the test field's; in Omega it is not, and the rate of
    Omega is -n - l - k.  Bar, as ring_waves.py flat: 1e-5 of the initial state."""
    bad = 0; xmin = float(kw.get("xmin", 0.01)); dxi = float(kw.get("dxi", 0.01)); diss = float(kw.get("diss", 0.5))
    for n in [float(v) for v in kw.get("n", "1.2,2,3").split(",")]:
        for l in (2, 3):
            bg = rw.Bg(n=n, om=2.0); g = VGrid(bg, l, xmin, dxi, diss=diss)
            for k in range(4):
                lam = -l - k; low = lam - (n if VAR == "omega" else 0)
                w, xw = flat_eigfun(n, l, k, g.x, VAR == "omega"); W0 = w[:, None]; P0 = (low * w + xw)[:, None]
                W1, P1 = g.echo(W0.copy(), P0.copy()); f = np.exp((lam - g.shift) * g.T if VAR == "omega" else lam * g.T)
                e0 = np.hypot(np.linalg.norm(W1 - f * W0), np.linalg.norm(P1 - f * P0)) / np.hypot(np.linalg.norm(W0), np.linalg.norm(P0)); ok = e0 <= 1e-5; bad += not ok
                say(f"  [{'ok' if ok else 'FAIL'}] flat {VAR} n {n} l {l} k {k}: rate {lam}: error {e0:.1e} of the initial state (bar 1e-5)")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


EXACT_HEAD = ["state", "D", "l", "var", "rate", "err", "pass", "mutate"]


def exact(paths):
    """psi = x^l, Pi = 0 at l = n solves the vector equation on every background: e^(-n tau) x^l is r^l.  One half echo of the solver must give e^(-n T) x^l and Pi = 0.  Bar 1e-4 of the final state.
    No dissipation term: on a solution this fast to decay its error exceeds the bar at D 5 and 6 (--diss=0.5 shows it)."""
    bad = 0; rows = []
    for f in paths:
        bg = rw.Bg(f); n = bg.n; l = n; g = VGrid(bg, l, float(kw.get("xmin", 0.01)), float(kw.get("dxi", 0.01)), diss=float(kw.get("diss", 0)))
        lam = -n; psi0 = g.x ** l; xpsi = l * psi0
        if VAR == "psi":
            W0 = psi0[:, None]; P0 = (lam * psi0 + xpsi)[:, None] / bg.series(g.Hc, g.Ha, [0.0])[0].T
        else:
            W0 = (g.x ** n * psi0)[:, None]; P0 = ((lam - n) * W0[:, 0] + (n + l) * W0[:, 0])[:, None] / bg.series(g.Hc, g.Ha, [0.0])[0].T
        W1, P1 = g.echo(W0.copy(), P0.copy()); fac = np.exp((lam - (n if VAR == "omega" else 0)) * g.T)
        e = float(np.hypot(np.linalg.norm(W1 - fac * W0), np.linalg.norm(P1 - fac * P0)) / np.linalg.norm(fac * W0)); ok = e <= 1e-4; bad += not ok
        rows.append([os.path.basename(f)[:-4], f"{bg.D:.4g}", f"{l:.4g}", VAR, f"{lam:.4g}", f"{e:.2e}", int(ok), MUT or ""])
        say(f"  [{'ok' if ok else 'FAIL'}] D {bg.D:.3f} {VAR}: psi = x^{l:.3g}, rate {lam:.3g}, T {g.T:.3f}: error {e:.1e} of the final state (bar 1e-4)")
    if "csv" in kw: rw.write_rows(rows, kw["csv"], EXACT_HEAD)
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


STORED = {(6, 2): (-1.145, 0.442), (6, 3): (-1.951, 0.989), (5, 2): (-1.042, 0.236), (5, 3): (-1.692, 1.844)}      # proof/A_all_modes_wave_grid.md section 3
STORED_HEAD = ["D", "l", "stored_re", "stored_im", "pencil_re", "pencil_im", "evolved_error", "fitted_re", "fitted_im", "difference", "pass", "var", "mutate"]


def stored(bgdir):
    """as ring_waves.stored for the tensor type: the eigenvalue of the pencil of mode_wave_grid2.py (class Wave, type vector) near the stored rate, and its eigenfunction (psi = Omega / r^n = e^(lam tau) x^l f) evolved
    one half echo: back as exp(lam T) times itself to 5e-3, and the fitted multiplier gives lam to 5e-3.  Shares with the stored rates the background samples and the equations."""
    sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    import mode_wave_grid2 as mw
    bad = 0; rows = []; Nx = int(kw.get("nx", 36)); M = int(kw.get("M", 24)); beta = float(kw.get("beta", 0.1))
    for D in (6, 5):
        bg = rw.Bg(bg_file(bgdir, float(D))); nd = mw.sg.Nodes(Nx, beta); B = rw.Nodal(bg, nd)
        for l in (2, 3):
            Wv = mw.Wave(B, "vector", l, M, "even"); re0, im0 = STORED[(D, l)]; ev, vec = Wv.eig_shift([complex(re0, im0)], nev=4); j = int(np.argmin(abs(ev - complex(re0, im0)))); lam = ev[j]
            if abs(lam.real - re0) > 0.05 or abs(lam.imag - im0) > 0.1: say(f"  [FAIL] D {D} l {l}: no eigenvalue of the pencil near the stored {re0} {im0}i (nearest {lam:.4f})"); bad += 1; continue
            f = vec[:, j].reshape(len(Wv.mu), Nx); bf = (1j * Wv.mu * B.bg_w)[:, None] * f + l * f + 2 * f @ nd.Th.T
            g = VGrid(bg, l, float(kw.get("xmin", 0.01)), float(kw.get("dxi", 0.02)), diss=float(kw.get("diss", 5.0)))
            z = g.x ** 2 / (g.x ** 2 + beta); d = z[:, None] - nd.z[None, :]; d[np.abs(d) < 1e-15] = 1e-15; L = nd.w[None, :] / d; L = L / L.sum(1, keepdims=True)
            c0 = bg.series(*bg.at_nodes(g.x), [0.0])[0][0]; W0 = g.x ** l * (L @ f.sum(0)); P0 = g.x ** l * (L @ (lam * f.sum(0) + bf.sum(0))) / c0; sc = np.abs(W0).max(); W0, P0 = W0 / sc, P0 / sc
            if VAR == "omega":                                         # Omega = r^n psi: Omega at tau = 0 is x^n psi, its rate lam - n
                W0 = g.x ** g.n * W0; P0 = g.x ** g.n * P0; lam_f = lam - g.n
            else:
                lam_f = lam
            X = np.stack([W0.real, W0.imag], 1); Y = np.stack([P0.real, P0.imag], 1); W1, P1 = g.echo(X.copy(), Y.copy()); W1 = W1[:, 0] + 1j * W1[:, 1]; P1 = P1[:, 0] + 1j * P1[:, 1]
            f1 = np.exp(lam_f * g.T); err = float(np.hypot(np.linalg.norm(W1 - f1 * W0), np.linalg.norm(P1 - f1 * P0)) / np.hypot(np.linalg.norm(f1 * W0), np.linalg.norm(f1 * P0)))
            mu = (np.vdot(W0, W1) + np.vdot(P0, P1)) / (np.vdot(W0, W0) + np.vdot(P0, P0)); fit = np.log(mu) / g.T; fit = fit - 2j * np.pi / g.T * np.round((fit - lam_f).imag / (2 * np.pi / g.T)); fit = fit + (lam - lam_f)
            ok = bool(err <= 5e-3 and abs(fit - lam) <= 5e-3); bad += not ok
            rows.append([D, l, re0, im0, f"{lam.real:.6f}", f"{lam.imag:.6f}", f"{err:.2e}", f"{fit.real:.6f}", f"{fit.imag:.6f}", f"{abs(fit - lam):.2e}", int(ok), VAR, MUT or ""])
            say(f"  [{'ok' if ok else 'FAIL'}] D {D} l {l}: stored {re0:+.3f} {im0:.3f}i, pencil {lam.real:+.5f} {lam.imag:+.5f}i; evolved one half echo: relative error {err:.1e} (bar 5e-3), "
                f"fitted rate {fit.real:+.5f} {fit.imag:+.5f}i, difference {abs(fit - lam):.1e} (bar 5e-3)")
    if "csv" in kw: rw.write_rows(rows, kw["csv"], STORED_HEAD)
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


RESID_HEAD = ["D", "l", "rate_re", "rate_im", "stored_re", "residual", "pass", "mutate"]


def resid200(state):
    """the eigenvector (chi, Q) of mode_vector.py at D = 200 is psi = e^(lam tau) x^l chi; put it into the psi equation of this file, c (psi_xx + (1 + (n-1) a^2) psi_x / x - (a^2 Lam - twist) psi / x^2) =
    (d_tau + x d_x + 1) Pi, with the background's own series of c, c_tau, c_x and a^2 = 1 + e1 u E.  lam is the rate of mode_vector.py (the rate of f_a) and must be the stored value.  Shares with mode_vector.py the
    state and its series; not its equations or its unknowns.  Bar: residual 1e-5 of the size of the terms."""
    rows = []; bad = 0
    argv = sys.argv; sys.argv = [argv[0]]
    sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
    import mode_vector as mv
    sys.argv = argv
    mt = mv.mt
    stored_l = {}
    for r in csv.DictReader(open(os.path.join(HERE, "..", "inner_conv", "data", "mode_vector.csv"))):
        if r["solution"] == "first" and r["D"] == "200" and r["class"] == "odd" and r["sign"] == "any":                  # the class whose rightmost rate is real
            stored_l[int(r["l"])] = float(r["lambda_re"])
    bg = mt.Bg(state); e, rho, w = bg.e, bg.rho, bg.w; n = bg.n; e1 = e / (1 - e)
    J, M = int(kw.get("J", 40)), int(kw.get("M", 15))
    jc, mc = np.meshgrid(np.arange(bg.J + 1), np.arange(-bg.H, bg.H + 1), indexing="ij"); cj = bg.cc / rho ** jc; Ej = bg.Ec / rho ** jc

    def ser(coef, jj, mm, p0, sig0, x, tau):
        """sum coef e^jj x^(p0 + 2 jj) e^((sig0 + i mm w) tau): value, d_tau, d_x, d_x^2, d_tau^2, d_tau d_x"""
        pw = p0 + 2 * jj; sg = sig0 + 1j * mm * w; base = coef * e ** jj * x ** (2 * jj + p0) * np.exp(sg * tau)
        return base.sum(), (sg * base).sum(), (pw * base).sum() / x, (pw * (pw - 1) * base).sum() / x ** 2, (sg ** 2 * base).sum(), (sg * pw * base).sum() / x
    for l in (2, 3):
        op = mv.VOp(bg, l, J, M, "odd"); ev, vec = mt.spectrum(op); c0 = mt.centre(op, vec)
        k = min((k for k in range(len(ev)) if abs(c0[k]) < 0.5), key=lambda k: abs(ev[k] - complex(stored_l[l])))
        lam = ev[k]; chi = vec[:op.N, k] / rho ** op.jj
        worst = 0.0; rng = np.random.default_rng(5)
        for _ in range(4):
            x = np.sqrt(rng.uniform(0.2, 0.5) * rho / e); tau = rng.uniform(0, 1)
            p, pt, px, pxx, ptt, ptx = ser(chi, op.jj, op.mm, l, lam, x, tau)
            cv, ct, cx, *_ = ser(cj.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau); Ev = ser(Ej.ravel(), jc.ravel(), mc.ravel(), 0, 0.0, x, tau)[0]
            u = e * x * x; a2 = 1 + e1 * u * Ev
            Dp = pt + x * px                                            # (d_tau + x d_x) psi
            DDp = ptt + 2 * x * ptx + x * x * pxx + x * px              # (d_tau + x d_x)^2 psi
            Pi = Dp / cv; DPi = DDp / cv - Dp * (ct + x * cx) / cv ** 2
            V = a2 * l * (l + n - 1) - twist(a2, n)
            R = cv * (pxx + (1 + (n - 1) * a2) * px / x - V * p / x ** 2) - (DPi + Pi)
            size = abs(cv * pxx) + abs(cv * (1 + (n - 1) * a2) * px / x) + abs(cv * V * p / x ** 2) + abs(DPi) + abs(Pi); worst = max(worst, abs(R) / size)
        ok = bool(worst < 1e-5 and abs(lam.real - stored_l[l]) < 1e-6); bad += not ok
        rows.append([200, l, f"{lam.real:.9f}", f"{lam.imag:.9f}", f"{stored_l[l]:.9f}", f"{worst:.2e}", int(ok), MUT or ""])
        say(f"  [{'ok' if ok else 'FAIL'}] D 200 l {l}: rate {lam.real:.9f} (stored {stored_l[l]:.9f}), residual of the psi equation at 4 points at most {worst:.1e} of its terms (bar 1e-5)")
    if "csv" in kw: rw.write_rows(rows, kw["csv"], RESID_HEAD)
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 3. the second method
def monodromy(bg, l, N, delta=0.0, cfl=2.0):
    """ring_waves.monodromy with the vector potential: psi_tau = -x psi_x + c Pi, Pi_tau = -x Pi_x - Pi + c (psi_xx + (1 + (n-1) a^2) psi_x / x - (a^2 Lam - n^2 (a^2 - 1)) psi / x^2), on the Chebyshev nodes of parity x^l"""
    x, D1, D2 = rw.cheb_parity(N, l)
    if delta > 0:
        k = np.arcsinh(1 / delta); d1 = delta * k * np.cosh(k * x); x = delta * np.sinh(k * x); D2 = D2 / d1[:, None] ** 2 - (k * k * x / d1 ** 3)[:, None] * D1; D1 = D1 / d1[:, None]
    Hc, Ha = bg.at_nodes(x); n = bg.n; T = np.pi / bg.om; Lam = l * (l + n - 1.0); adv = -x[:, None] * D1; Z = np.eye(N)

    def operator(c, a2):
        V = Lam * a2 - (twist(a2, n) if TYPE == "vector" else 0.0)
        return np.block([[adv, np.diag(c)], [c[:, None] * (D2 + ((1 + (n - 1) * a2) / x)[:, None] * D1 - np.diag(V / x ** 2)), adv - Z]])

    rho = max(np.abs(np.linalg.eigvals(operator(c, a2))).max() for c, a2 in zip(*bg.series(Hc, Ha, np.linspace(0, T, 9))))
    ns = int(np.ceil(T * rho / cfl)); h = T / ns; C, A2 = bg.series(Hc, Ha, 0.5 * h * np.arange(2 * ns + 1)); Y = np.eye(2 * N); left = operator(C[0], A2[0])
    for i in range(ns):
        mid, right = operator(C[2 * i + 1], A2[2 * i + 1]), operator(C[2 * i + 2], A2[2 * i + 2])
        k1 = left @ Y; k2 = mid @ (Y + 0.5 * h * k1); k3 = mid @ (Y + 0.5 * h * k2); k4 = right @ (Y + h * k3); Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); left = right
    mu = np.linalg.eigvals(Y); mu = mu[np.abs(mu) > 1e-12]
    return np.array([rw.fold(z, T) for z in np.log(mu.astype(complex)) / T]), ns


def second(path, l):
    """ring_waves.second with this monodromy: a grid passes if its nearest eigenvalue is within 0.01 of --at and no eigenvalue shared (0.02) with the grid before lies right of --at by more than 0.01"""
    rw.monodromy = monodromy
    rows, code = rw.second(path, l)
    if "csv" in kw: rw.write_rows(rows, kw["csv"], rw.SECOND_HEAD)
    return code


# ------------------------------------------------------------------------------------------------ 4. runs and files
def run(path, l):
    rows = rw.run_rates(path, l)
    for r in rows:
        r[-1] = MUT or ""
    return rows


def scan(bgdir):
    which = kw.get("set", "m1")
    done = {(r["D"], int(r["l"])) for r in csv.DictReader(open(kw["csv"]))} if os.path.exists(kw["csv"]) else set()
    for l in [int(v) for v in kw["ls"].split(",")]:
        for D in kw["Ds"].split(","):
            if (f"{float(D):.4g}", l) not in done:
                rw.write_rows(run(bg_file(bgdir, float(D), which), l), kw["csv"], rw.RATE_HEAD)


SLOPE_HEAD = ["state", "D", "slope_miss", "half_period_defect"]


def slope(paths):
    """the measure of light_rays.py rings: how far the interpolated c breaks x c_x = (n - 1) c (a^2 - 1), worst over x from 0.02 to 0.9 and 21 times; and max |F(tau) - F(tau + half)| of a and c"""
    import light_rays as lr
    rows = []
    for p in paths:
        for f in sorted(glob.glob(os.path.join(p, "*.npz")) if os.path.isdir(p) else [p]):
            b = lr.State(f)
            miss = max(b.spectral_cx_miss(t, np.array([0.02, 0.04, 0.06, 0.1, 0.2, 0.4, 0.7, 0.9])).max() for t in np.linspace(0, b.Delta / 2, 21))
            rows.append([os.path.basename(f)[:-4], f"{b.n + 2:.6g}", f"{miss:.1e}", f"{b.half:.1e}"]); say(f"  {rows[-1]}")
    if "csv" in kw: rw.write_rows(rows, kw["csv"], SLOPE_HEAD)
    return 0


def merge(out, files):
    rows = []
    for f in files:
        rows += list(csv.DictReader(open(f)))
    rows.sort(key=lambda r: (-float(r["D"]), int(r["l"]), int(r["rank"]), r["mutate"], r["xs"], r["dxi"], r["cfl"], r["diss"]))
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=rw.RATE_HEAD, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    say(f"wrote {out}: {len(rows)} rows")
    return 0


# ------------------------------------------------------------------------------------------------ 5. the tables of the note
ENDS_HEAD = ["type", "l", "D_last_growing", "rate_there", "D_first_decaying", "rate_next", "D_end_linear", "converged_both"]


def leading(files):
    """(D, l) -> the rank-1 row of the unmutated rows of the files"""
    out = {}
    for f in files:
        for r in csv.DictReader(open(os.path.join(HERE, f))):
            if r["rank"] == "1" and not r["mutate"]:
                out[(float(r["D"]), int(r["l"]))] = r
    return out


def tables():
    """the leading rows: vector and test field, first and second harmonic count"""
    test = leading(["ring_waves_rates.csv", "vector_waves_test.csv"])
    return dict(vector=leading(["vector_waves_rates.csv"]), test=test, vector2=leading(["vector_waves_m2.csv"]), test2=leading(["vector_waves_test_m2.csv"]), omega=leading(["vector_waves_omega.csv"]), l64=leading(["vector_waves_l64.csv"]))


def growth_end(rows, l):
    """the last D with a growing wave of angular number l and the first above it without: (D0, rate0, D1, rate1, D where the line between them crosses 0, both converged)"""
    Ds = sorted(D for D, ll in rows if ll == l); re = {D: float(rows[(D, l)]["re"]) for D in Ds}
    grow = [D for D in Ds if re[D] > 0]
    if not grow:
        return None
    D0 = max(grow); above = [D for D in Ds if D > D0]
    if not above:
        return (D0, re[D0], None, None, None, rows[(D0, l)]["converged"] == "1")
    D1 = min(above)
    return (D0, re[D0], D1, re[D1], D0 + (D1 - D0) * re[D0] / (re[D0] - re[D1]), rows[(D0, l)]["converged"] == "1" and rows[(D1, l)]["converged"] == "1")


PUBLISHED = {2: (-2.30, 1.9), 3: (-3.28, 1.4)}                    # l: (kappa Delta, omega Delta / 2 pi)


def score():
    """prints the markdown tables of notes/VECTOR_WAVES.md from the CSVs beside this file and writes vector_waves_ends.csv.  Checks, exit 1 if one fails:
    (a) every growing row is converged, and the second harmonic count of the background gives the same rate within 0.01 where the first grows;
    (b) at the states with a light ring (D = 3.2, 3.3, 3.4) the vector rate at l = 64 is within 0.01 of n / 2, the rate of a short wave on the ring;
    (c) the runs in Omega give the runs in psi within 0.01;
    (d) at D = 4 the rates are those of the odd perturbations of Martin-Garcia and Gundlach, PRD 59, 064031 (1999), Table I, 800 points: Re lambda Delta within 0.05, and
        Im lambda Delta / 2 pi within 0.1 of the table's value minus 1.
    --mutate=shift moves the vector rates by 1 and must fail (b) and (d)."""
    T = tables(); bad = 0
    if MUT == "shift":
        for r in list(T["vector"].values()) + list(T["l64"].values()):
            r["re"] = str(float(r["re"]) + 1.0)

    def table(rows, title):
        Ds = sorted({d for d, _ in rows}); ls = sorted({l for _, l in rows if l <= 24})
        print(f"\n{title}\n\n| l | " + " | ".join(f"D {d:g}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
        for l in ls:
            print(f"| {l} | " + " | ".join((f"{float(rows[(d, l)]['re']):+.3f}" + ("" if rows[(d, l)]["converged"] == "1" else " \\*") if (d, l) in rows else "") for d in Ds) + " |")
    table(T["vector"], "Vector type, leading Re lambda (rate of the metric perturbation)")
    table(T["test"], "Test field, leading Re lambda")

    ends = []
    print("\nWhere growth ends\n\n| l | vector: last growing D | vector: next D | vector: crossing | test: last growing D | test: next D | test: crossing |\n|---|---|---|---|---|---|---|")
    ls = sorted({l for _, l in T["vector"]})
    for l in ls:
        cells = [str(l)]
        for name in ("vector", "test"):
            e = growth_end(T[name], l)
            if e is None:
                cells += ["none", "", ""]; continue
            D0, r0, D1, r1, Dx, conv = e
            cells += [f"{D0:g} ({r0:+.3f})", "" if D1 is None else f"{D1:g} ({r1:+.3f})", "" if Dx is None else f"{Dx:.3f}" + ("" if conv else " \\*")]
            ends.append([name, l, f"{D0:g}", f"{r0:.6f}", "" if D1 is None else f"{D1:g}", "" if r1 is None else f"{r1:.6f}", "" if Dx is None else f"{Dx:.4f}", int(conv)])
        print("| " + " | ".join(cells) + " |")
    if not MUT:
        with open(os.path.join(HERE, "vector_waves_ends.csv"), "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n"); w.writerow(ENDS_HEAD); w.writerows(ends)

    print("\nChecks")
    for name, second_ in (("vector", "vector2"), ("test", "test2")):
        have = [k for k in T[second_] if k in T[name]]
        grow = [k for k in have if float(T[name][k]["re"]) > 0]
        worst = max((abs(float(T[name][k]["re"]) - float(T[second_][k]["re"])) for k in grow), default=0.0)
        rest = max((abs(float(T[name][k]["re"]) - float(T[second_][k]["re"])) for k in have if k not in grow), default=0.0)
        missing = [k for k in T[name] if float(T[name][k]["re"]) > 0 and k not in T[second_] and (name == "vector" or k[0] in (3.55, 3.6))]
        unconv = [k for k in T[name] if float(T[name][k]["re"]) > 0 and T[name][k]["converged"] != "1"]
        ok = worst <= 0.01 and not missing and not unconv; bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] {name}: second harmonic count on {len(have)} rows; growing rows differ by at most {worst:.4f} (bar 0.01), the others by at most {rest:.3f}; growing rows without it {missing}; growing rows not converged {unconv}")
    for D in (3.2, 3.3, 3.4):
        r = T["l64"].get((D, 64))
        if r is None:
            bad += 1; print(f"  [FAIL] D {D:g} l 64: no row in vector_waves_l64.csv"); continue
        d_ = float(r["re"]) - (D - 2) / 2
        ok = abs(d_) <= 0.01 and r["converged"] == "1"; bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] D {D:g} l 64: vector rate minus n / 2 = {d_:+.4f} (bar 0.01); at l = 24 it is {float(T['vector'][(D, 24)]['re']) - (D - 2) / 2:+.4f}")
    with open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv"), newline="") as h:
        Delta = next(float(r["Delta"]) for r in csv.DictReader(h) if float(r["D"]) == 4)
    for l, (kD, wD) in PUBLISHED.items():
        r = T["vector"][(4.0, l)]; re_ = float(r["re"]) * Delta; im = float(r["im_folded"]) * Delta / (2 * np.pi)
        d_ = abs((im - (wD - 1) + 1) % 2 - 1); d2 = abs((-im - (wD - 1) + 1) % 2 - 1)
        ok = abs(re_ - kD) <= 0.05 and min(d_, d2) <= 0.1 and r["converged"] == "1"; bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] D 4 l {l}: Re lambda Delta {re_:+.3f} against {kD:+.2f} (bar 0.05); Im lambda Delta / 2 pi {im:.3f} against {wD:.1f} - 1 = {wD - 1:.1f}, up to sign and 2: off by {min(d_, d2):.3f} (bar 0.1)")
    both = [k for k in T["omega"] if k in T["vector"]]
    worst = max((abs(float(T["omega"][k]["re"]) - float(T["vector"][k]["re"])) for k in both), default=float("inf"))
    grow = [k for k in both if float(T["vector"][k]["re"]) > 0]
    wg = max((abs(float(T["omega"][k]["re"]) - float(T["vector"][k]["re"])) for k in grow), default=float("inf"))
    ok = bool(grow) and wg <= 0.01; bad += not ok
    print(f"  [{'ok' if ok else 'FAIL'}] Omega against psi on {len(both)} rows: growing rows differ by at most {wg:.4f} (bar 0.01), all rows by at most {worst:.4f}")
    print("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    cmd = a[0]
    if cmd == "eqs": sys.exit(eqs())
    if cmd == "mms": sys.exit(mms())
    if cmd == "flat": sys.exit(flat())
    if cmd == "exact": sys.exit(exact(a[1:]))
    if cmd == "stored": sys.exit(stored(a[1]))
    if cmd == "resid200": sys.exit(resid200(a[1]))
    if cmd == "second": sys.exit(second(a[1], int(a[2])))
    if cmd == "rates":
        rows = run(a[1], int(a[2]))
        if "csv" in kw: rw.write_rows(rows, kw["csv"], rw.RATE_HEAD)
        sys.exit(0)
    if cmd == "scan": sys.exit(scan(a[1]) or 0)
    if cmd == "steps": sys.exit(rw.steps(a[1], "vector_waves_rates.csv", bg_file, MUT))
    if cmd == "slope": sys.exit(slope(a[1:]))
    if cmd == "merge": sys.exit(merge(a[1], a[2:]))
    if cmd == "score": sys.exit(score())
    raise SystemExit(f"unknown command {cmd}")
