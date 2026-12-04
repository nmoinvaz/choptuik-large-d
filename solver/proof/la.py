"""The linear-algebra and ball-function switch of the certificates (#1159, step 3).

`MODE` is "flint" (the default: every call goes to detla, the same bits on every platform that runs the same FLINT) or
"numpy" (the old path, kept as the control: each function here runs the expression that its call site had before). It is
set by the environment variable DETLA_LA, or by `--la=flint` / `--la=numpy` anywhere on the command line, which this module
removes from sys.argv when it is imported, so that the scripts' own option parsers never see it. The command line wins.

    python3 certify_M2.py box 1 ... --la=numpy      the old linear algebra, ball functions and libm pow of the step size in
                                                    numerics_run (platform-dependent)
    python3 certify_M2.py box 1 ...                 the platform-independent numbers (flint)

Numpy mode is not the code before #1159 at the float powers that d446e818 rewrote (products, math.sqrt, `Fraction(0.9) ** k`
in place of a libm pow): they are not behind this switch and apply in both modes. They equal the old value wherever libm pow
was correctly rounded, which is not always: x ** 2 differs from x * x for 1 double in 1200 on Linux, and on macOS 0.9 ** 112
differs from the exact power by one ulp. In the runs compared (the design tables of M = 1, 3, 5; the M = 1 box, its Krawczyk
step and row 11 in numpy mode before and after) no output changed.

Two knobs exist for the controls of the issue and for nothing else: DETLA_LA_OFF=cexp,sin (a list of the function names below)
sends those functions to the old path even in flint mode (the control that removing detla from a call site brings the
platform difference back), DETLA_LA_PERTURB_QR=N flips the last bit of Q[0, 0] of the N-th `qr` call (the control that one
ulp of one Q entry changes the output), and DETLA_LA_PERTURB_BALL=N moves the midpoint of every result of the old ball method
in numpy mode by 2^-(prec-8) of itself for N = 1, by 2^-N for N > 1, and moves the float results of fcos and flog by one ulp (a planted
platform switch of FLINT's and libm's transcendentals: a run in numpy mode changes, a run in flint mode does not). A family whose
output prints few digits needs N > 1 to show it.

Functions: qr, norms, argsort, perron_vector, spectral_radius, acos, inv, solve, matmul, fpow (float64 arrays and floats) and
sin, cos, exp, cexp, log, pow_pos, pow_arb, gamma, hypgeom_u (arb and acb balls), fcos and flog (floats). The reasons and the bounds are in detla.py.
"""
import math
import os
import sys

import numpy as np
from flint import acb, arb, ctx

import detla

MODE = os.environ.get("DETLA_LA", "flint")
for _a in list(sys.argv[1:]):
    if _a.startswith("--la="):
        MODE = _a[5:]
        sys.argv.remove(_a)
if MODE not in ("flint", "numpy"):
    raise SystemExit(f"la: --la / DETLA_LA must be flint or numpy, not {MODE!r}")


def set_mode(mode):
    """for tests: switch the mode of the running process"""
    global MODE
    if mode not in ("flint", "numpy"):
        raise ValueError(mode)
    MODE = mode


OFF = {x for x in os.environ.get("DETLA_LA_OFF", "").split(",") if x}
PERTURB_QR = int(os.environ.get("DETLA_LA_PERTURB_QR", "0"))
PERTURB_BALL = int(os.environ.get("DETLA_LA_PERTURB_BALL", "0"))
_NQR = 0


def _flint(name=None):
    return MODE == "flint" and name not in OFF


def qr(a):
    global _NQR
    if not _flint("qr"):
        return np.linalg.qr(a)
    Q, R = detla.qr_mid(a)
    _NQR += 1
    if PERTURB_QR and _NQR == PERTURB_QR:
        Q = Q.copy()
        Q.reshape(-1).view(np.uint64)[0] ^= 1                  # float64 and complex128: the real part
    return Q, R


def norms(a):
    return detla.norms_mid(a) if _flint("norms") else np.linalg.norm(a, axis=0)


def argsort(a):
    return detla.argsort_stable(a) if _flint("argsort") else np.argsort(a)


def perron_vector(a):
    """the absolute value of the real part of the eigenvector of the dominant eigenvalue of a positive matrix (unit 2-norm)"""
    if _flint("perron"):
        return detla.perron_mid(a)[1]
    ev, evec = np.linalg.eig(a)
    i = int(np.argmax(ev.real))
    return np.abs(evec[:, i].real)


def spectral_radius(a):
    """the dominant eigenvalue of a positive matrix: the largest |eigenvalue| in numpy mode (the old expression)"""
    if _flint("perron"):
        return detla.perron_mid(a)[0]
    return float(max(abs(np.linalg.eigvals(a))))


def acos(x):
    return detla.acos_mid(x) if _flint("acos") else math.acos(x)


def fcos(x):
    """cos of a float: libm in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.cos_mid(x) if _flint("fcos") else _bump_f(math.cos(x))


def flog(x):
    """log of a float x > 0: libm in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.log_mid(x) if _flint("flog") else _bump_f(math.log(x))


def fpow(x, y):
    """x ** y of two floats, x > 0: libm pow in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.pow_mid(x, y) if _flint("fpow") else x ** y


def inv(a):
    return detla.inv_mid(a) if _flint("inv") else np.linalg.inv(a)


def solve(a, b):
    return detla.solve_mid(a, b) if _flint("solve") else np.linalg.solve(a, b)


def matmul(a, b):
    return detla.matmul_mid(a, b) if _flint("matmul") else a @ b


def _bump(r):
    """the result of an old ball method, with the midpoint moved if DETLA_LA_PERTURB_BALL is set (the radius is kept)"""
    if not PERTURB_BALL:
        return r
    if isinstance(r, acb):
        return acb(_bump(r.real), _bump(r.imag))
    return arb((r.mid() * (1 + arb(2) ** (8 - ctx.prec if PERTURB_BALL == 1 else -PERTURB_BALL))).mid(), r.rad())


def _bump_f(v):
    """a float result of libm, one ulp up if DETLA_LA_PERTURB_BALL is set"""
    return math.nextafter(v, math.inf) if PERTURB_BALL else v


def sin(x):
    return detla.sin(x) if _flint("sin") else _bump(x.sin())


def cos(x):
    return detla.cos(x) if _flint("cos") else _bump(x.cos())


def exp(x):
    """exp of an arb ball (detla.exp), or of an acb ball (cexp)"""
    if isinstance(x, acb):
        return cexp(x)
    return detla.exp(x) if _flint("exp") else _bump(x.exp())


def cexp(z):
    return detla.cexp(z) if _flint("cexp") else _bump(z.exp())


def log(x):
    """log of a positive arb ball"""
    return detla.log(x) if _flint("log") else _bump(x.log())


def pow_pos(x, y):
    """x ** y of a positive real ball x (arb, acb with a zero imaginary part, int, float) and a ball or float exponent y, as an
    acb; `acb(x) ** y` in numpy mode (the old expression)"""
    return acb(detla.pow_pos(x, y)) if _flint("pow") else _bump(acb(x) ** y)


def pow_arb(x, y):
    """x ** y of a positive arb ball x and a real ball exponent y, as an arb; `x ** y` in numpy mode (the old expression)"""
    return detla.pow_pos(x, y) if _flint("pow") else _bump(x ** y)


def gamma(a):
    """Gamma of an acb ball (the real part of its midpoint above 1/4 in flint mode)"""
    return detla.gamma(a) if _flint("gamma") else _bump(a.gamma())


def hypgeom_u(a, c, z, c_exact=None):
    """U(a, c, z) of an acb ball a, a ball c and a positive real ball z, as `z.hypgeom_u(a, c)` (acb z) in numpy mode. Flint mode
    needs c exact: `c_exact` is the exact value that the ball c encloses by construction (1 + a2 - b2 = 3/2 for b - a = 1/2),
    which replaces c after a check that c contains it"""
    if not _flint("hypgeom_u"):
        return _bump((z if isinstance(z, acb) else acb(z)).hypgeom_u(a, c))
    if c_exact is not None:
        if not acb(c).contains(acb(c_exact)):
            raise ValueError("la.hypgeom_u: the ball c does not contain c_exact")
        c = c_exact
    return detla.hypgeom_u(a, c, z)


def _raises_value(f):
    try:
        f()
    except ValueError:
        return True
    return False


def selftest():
    """python3 la.py --selftest: the numpy branch is the old expression, the flint branch is detla, the knobs act"""
    import subprocess
    from flint import acb, arb
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    rng = np.random.default_rng(2)
    A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    P = np.abs(rng.normal(size=(6, 6))) + 1e-3
    z = acb(arb("0.3"), arb("1.7"))
    x = arb(arb("0.9").mid(), arb("1e-3"))
    old = MODE
    try:
        set_mode("numpy")
        q, r = qr(A)
        q0, r0 = np.linalg.qr(A)
        check("numpy mode: qr, norms, argsort, inv, matmul are the old numpy calls",
              (q == q0).all() and (norms(A) == np.linalg.norm(A, axis=0)).all() and (argsort(A[:, 0].real) == np.argsort(A[:, 0].real)).all()
              and (inv(A) == np.linalg.inv(A)).all() and (matmul(A, A) == A @ A).all() and acos(0.3) == math.acos(0.3))
        ev, evec = np.linalg.eig(P)
        check("numpy mode: perron_vector is |Re evec| of the dominant eigenvalue", (perron_vector(P) == np.abs(evec[:, int(np.argmax(ev.real))].real)).all())
        check("numpy mode: spectral_radius is the largest |eigenvalue|", spectral_radius(P) == float(max(abs(np.linalg.eigvals(P)))))
        check("numpy mode: sin, cos, exp, cexp are the ball methods", sin(x).str() == x.sin().str() and cexp(z).str() == z.exp().str())
        check("numpy mode: fpow is the float ** (the old expression)", fpow(0.1, 1.0 / 24) == 0.1 ** (1.0 / 24) and fpow(2.0, 0.5) == 2.0 ** 0.5)
        check("numpy mode: fcos and flog are libm's math.cos and math.log", fcos(0.3) == math.cos(0.3) and flog(2.8937e29) == math.log(2.8937e29))
        xp = arb(arb("0.7").mid(), arb("1e-9"))
        yc = acb(arb("0.5"), arb("-1.484888354"))
        check("numpy mode: log is the ball method and pow_pos is acb(x) ** y",
              log(xp).str() == xp.log().str() and pow_pos(xp, yc).str() == (acb(xp) ** yc).str()
              and pow_pos(2, -z - acb(0.5)).str() == (acb(2) ** (-z - acb(0.5))).str())
        yr = arb("0.37") - arb("1e-9") + arb(0, "1e-9")
        check("numpy mode: pow_arb is the ball power x ** y of arb balls", pow_arb(xp, yr).str() == (xp ** yr).str())
        ag = acb(arb("0.5"), arb("-1.484888354")) + acb(arb(0, "1e-9"), arb(0, "1e-9"))
        cg = 1 + (1 - ag) - (1 - (ag + acb(0.5)))                       # a ball around 3/2, wide because it ignores the correlation
        zg = acb(arb(arb("12.5").mid(), arb("1e-9")))
        check("numpy mode: gamma and hypgeom_u are the ball methods (c_exact is ignored)",
              gamma(ag).str() == ag.gamma().str() and hypgeom_u(ag, cg, zg, c_exact=arb(3) / 2).str() == zg.hypgeom_u(ag, cg).str())
        set_mode("flint")
        gf, uf = gamma(ag), hypgeom_u(ag, cg, zg, c_exact=arb(3) / 2)
        check("flint mode: gamma and hypgeom_u are detla's, overlap the ball methods, and c_exact replaces the wide ball c",
              gf.str() == detla.gamma(ag).str() and uf.str() == detla.hypgeom_u(ag, arb(3) / 2, zg).str() and gf.overlaps(ag.gamma())
              and uf.overlaps(zg.hypgeom_u(ag, cg)) and uf.real.rad() < 1e-3 * zg.hypgeom_u(ag, cg).real.rad() + 1e-6
              and _raises_value(lambda: hypgeom_u(ag, cg, zg, c_exact=arb(2))))
        set_mode("flint")
        check("flint mode: log and pow_pos are detla's, an acb with the value of a real power, and enclose the ball methods' values",
              log(xp).str() == detla.log(xp).str() and pow_pos(xp, yc).str() == acb(detla.pow_pos(xp, yc)).str()
              and log(xp).overlaps(xp.log()) and pow_pos(xp, yc).overlaps(acb(xp) ** yc)
              and pow_pos(2, -z - acb(0.5)).overlaps(acb(2) ** (-z - acb(0.5))))
        pf = pow_arb(xp, yr)
        check("flint mode: pow_arb is detla's pow_pos, an arb, and encloses the ball power's value",
              isinstance(pf, arb) and pf.str() == detla.pow_pos(xp, yr).str() and pf.overlaps(xp ** yr) and pf.rad() > 0
              and pow_arb(xp, arb(0)).str() == arb(1).str())
        check("flint mode: fcos and flog are detla's cos_mid and log_mid", fcos(0.3) == detla.cos_mid(0.3) and flog(2.8937e29) == detla.log_mid(2.8937e29))
        q, r = qr(A)
        qd, rd = detla.qr_mid(A)
        check("flint mode: the functions are detla's", (q == qd).all() and (norms(A) == detla.norms_mid(A)).all()
              and cexp(z).str() == detla.cexp(z).str() and acos(0.3) == detla.acos_mid(0.3)
              and fpow(0.1, 1.0 / 24) == detla.pow_mid(0.1, 1.0 / 24))
        check("flint mode: spectral_radius is detla's Perron value and agrees with numpy's to 1e-13",
              spectral_radius(P) == detla.perron_mid(P)[0] and abs(spectral_radius(P) / float(max(abs(np.linalg.eigvals(P)))) - 1) < 1e-13)
        check("flint mode differs from numpy mode where detla differs (qr: a different but valid Q)", not (q == q0).all()
              and abs(q @ r - A).max() < 1e-14)
    finally:
        set_mode(old)
    here = os.path.dirname(os.path.abspath(__file__))

    def child(extra_env, code):
        env = dict(os.environ, **extra_env)
        env.pop("DETLA_LA", None) if "DETLA_LA" not in extra_env else None
        return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=here, env=env).stdout.strip()

    set_mode("flint")
    big = rng.normal(size=(40, 40))
    qb, rb = qr(big)
    check("flint mode: la.qr of a 40 x 40 matrix (the size of the M = 5 Lohner basis) is orthogonal and reproduces it",
          abs(qb.T @ qb - np.eye(40)).max() < 1e-14 and abs(qb @ rb - big).max() < 1e-14)
    set_mode(old)
    check("--la=numpy on the command line selects numpy mode and is removed from argv",
          child({}, "import sys; sys.argv += ['--la=numpy', 'x']; import la; print(la.MODE, sys.argv[1:])") == "numpy ['x']")
    check("the command line wins over DETLA_LA", child({"DETLA_LA": "numpy"}, "import sys; sys.argv += ['--la=flint']; import la; print(la.MODE)") == "flint")
    check("DETLA_LA=numpy alone selects numpy mode", child({"DETLA_LA": "numpy"}, "import la; print(la.MODE)") == "numpy")
    check("an unknown mode is refused", "must be flint or numpy" in subprocess.run([sys.executable, "-c", "import sys; sys.argv += ['--la=gpu']; import la"],
          capture_output=True, text=True, cwd=here).stderr)
    offp = child({"DETLA_LA_OFF": "pow"}, "import la; from flint import acb, arb; x = arb(arb('0.7').mid(), arb('1e-9')); y = acb(arb('0.5'), arb('-1.484888354')); print(la.pow_pos(x, y).str() == (acb(x) ** y).str())")
    check("DETLA_LA_OFF=pow sends pow_pos to acb(x) ** y", offp == "True")
    offa = child({"DETLA_LA_OFF": "pow"}, "import la; from flint import arb; x = arb('0.7'); y = arb('0.37'); print(la.pow_arb(x, y).str(60) == (x ** y).str(60))")
    ona = child({}, "import la; from flint import arb; x = arb('0.7'); y = arb('0.37'); print(la.pow_arb(x, y).str(60) == (x ** y).str(60))")
    check("DETLA_LA_OFF=pow sends pow_arb to x ** y (and the default, flint mode, does not give the same string for this ball)",
          offa == "True" and ona == "False")
    off = child({"DETLA_LA_OFF": "cexp"}, "import la; from flint import acb, arb; z = acb(arb('0.3'), arb('1.7')); print(la.cexp(z).str() == z.exp().str())")
    on = child({}, "import la; from flint import acb, arb; z = acb(arb('0.3'), arb('1.7')); print(la.cexp(z).str() == z.exp().str())")
    check("DETLA_LA_OFF=cexp sends cexp to the ball method (and the default does not, for this ball)", off == "True" and on in ("True", "False"))
    pert = child({"DETLA_LA_PERTURB_QR": "1"}, "import la, numpy as np; A = np.eye(3) + 0.1; Q, R = la.qr(A); print(Q[0, 0].hex())")
    plain = child({}, "import la, numpy as np; A = np.eye(3) + 0.1; Q, R = la.qr(A); print(Q[0, 0].hex())")
    check("DETLA_LA_PERTURB_QR=1 changes Q[0, 0] by one ulp", pert != plain and abs(float.fromhex(pert) - float.fromhex(plain)) < 1e-15)
    calls = ("import la; from flint import acb, arb, ctx; ctx.prec = 256; x = arb(arb('0.7').mid(), arb('1e-30')); z = acb(arb('0.3'), arb('1.7')); "
             "a = acb(arb('0.5'), arb('-1.484888354')); c = arb(3) / 2; zz = arb(arb('12.5').mid(), arb('1e-30')); "
             "m = lambda v: acb(v).real.mid().str(90, radius=False) + acb(v).imag.mid().str(90, radius=False); "
             "print([m(la.sin(x)), m(la.cos(x)), m(la.exp(x)), m(la.exp(z)), m(la.cexp(z)), m(la.log(x)), m(la.pow_pos(x, a)), m(la.pow_arb(x, arb('0.37'))), m(la.gamma(a)), "
             "m(la.hypgeom_u(a, c, zz, c_exact=c)), la.fcos(0.3).hex(), la.flog(2.8937e29).hex()])")
    for mode, n in (("flint", "1"), ("numpy", "1"), ("flint", "40"), ("numpy", "40")):
        base = child({"DETLA_LA": mode}, calls)
        bump = child({"DETLA_LA": mode, "DETLA_LA_PERTURB_BALL": n}, calls)
        if mode == "flint":
            check(f"DETLA_LA_PERTURB_BALL={n} changes no result in flint mode (all twelve calls)", base == bump and base.startswith("["))
        else:
            check(f"DETLA_LA_PERTURB_BALL={n} changes every result in numpy mode (all twelve calls: the planted platform switch)",
                  base.startswith("[") and all(u != v for u, v in zip(eval(base), eval(bump))) and len(eval(base)) == 12)
    # N > 1 sets the size: the shift of a ball midpoint is 2^-N of it
    sz = child({"DETLA_LA": "numpy", "DETLA_LA_PERTURB_BALL": "40"},
               "import la; from flint import arb, ctx; ctx.prec = 256; x = arb('0.7'); print(float(((la.exp(x) - x.exp()) / x.exp()).mid()))")
    check("DETLA_LA_PERTURB_BALL=40 shifts a midpoint by 2^-40 of itself", abs(float(sz) / 2.0 ** -40 - 1) < 1e-9)
    # the two stored constants that were libm values: kappa1 / (Z cos kappa) of b5_bounds and log C7 of b7_ift
    import json
    with open(os.path.join(here, "b5_bounds_k0.3_Z0.0085.json")) as fh:
        bb = json.load(fh)[0]
    with open(os.path.join(here, "b7_ift.json")) as fh:
        ift = json.load(fh)
    set_mode("flint")
    n0, ln7 = 0.6 / (0.0085 * fcos(0.3)), flog(ift["C7"])
    check("flint mode: 0.6 / (0.0085 fcos 0.3) is the stored ln_n0_domain and n0exp of b5_bounds, flog(C7) is the stored lnC7 of b7_ift",
          n0 == bb["ln_n0_domain"] == bb["n0exp"] and ln7 == ift["lnC7"])
    check("control: one ulp off the stored constant is not equal to it (the stored check can fail)",
          n0 != math.nextafter(bb["ln_n0_domain"], math.inf) and ln7 != math.nextafter(ift["lnC7"], math.inf))
    set_mode(old)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__" and "--selftest" in sys.argv:
    sys.exit(selftest())
