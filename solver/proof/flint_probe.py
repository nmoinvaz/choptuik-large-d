#!/usr/bin/env python3
"""Do python-flint's ball functions return the same bits on every platform? (#1159)

Evaluates arb and acb functions at several precisions on fixed arguments and prints, for each result, the exact midpoint and
radius as integers (mantissa and exponent). Run it on two platforms and diff the outputs:
    python3 flint_probe.py > PLATFORM.txt          diff mac.txt linux.txt          (exit 0 only if the files are equal)
    python3 flint_probe.py --wide > PLATFORM.txt   the same for functions of wide balls (the case apriori uses)
    python3 flint_probe.py --all > PLATFORM.txt    every elementary and gamma-family function, exact, narrow and wide balls
    python3 flint_probe.py --exact > PLATFORM.txt  sin, cos, exp, atan, log of 20000 exact arguments at four precisions
    python3 flint_probe.py --matmul > PLATFORM.txt arb_mat products (detla.perron_mid squares matrices) at n = 3 to 40
    python3 flint_probe.py --tiny > PLATFORM.txt   the calls of krawczyk.normalization and lin_check.jump_exact (gamma,
                                                   hypgeom_u, acb ** acb, exp) with A and w balls of radius 0 to 1e-5
    python3 flint_probe.py --la > PLATFORM.txt     the same calls through la.py's flint mode (detla: exact-argument values plus
                                                   a derived bound), ref_exact and normalization, and gamma and U at 2 x 150
                                                   exact arguments. The lines must be equal on every platform
Arguments include those of the M = 1 certificate's path (the ray angle 3 pi / 8 and the arc's exp(i phi0 (1 - t)) on the
grid t = k 2^-30, which is where audit_1159_t.sh found the first difference). `--selftest` checks that a changed argument
changes the output, so a diff of equal files means something.
"""
import math
import os
import platform
import subprocess
import sys

from flint import acb, arb, ctx

I = acb(0, 1)


def _commit():
    """the short hash of the checkout this probe runs from, or unknown"""
    try:
        return subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, timeout=10).stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def bits(x):
    """mid and radius of an arb as exact integers"""
    m, e = x.mid().man_exp()
    r = x.rad()
    rm, re_ = r.mid().man_exp() if r != 0 else (0, 0)
    return f"{int(m)}*2^{int(e)} +- {int(rm)}*2^{int(re_)}"


def cbits(z):
    return bits(z.real) + " | " + bits(z.imag)


def probe():
    out = []
    ctx.prec = 53                                   # phi0 below is computed at the entry precision: fix it
    phi0 = arb(3) * arb.pi() / 8
    ts = [0.0, 2.0 ** -30, 0.25, 0.5 + 2.0 ** -30, 0.8991 - (0.8991 % 2.0 ** -30), 1.0 - 2.0 ** -30]
    for prec in (53, 128, 256, 320, 512, 1024):
        ctx.prec = prec
        out.append(f"prec {prec} pi {bits(arb.pi())}")
        out.append(f"prec {prec} phi0 {bits(phi0)}")
        for t in ts:
            z = I * phi0 * (1 - t)
            out.append(f"prec {prec} t {t.hex()} exp(I phi0 (1-t)) {cbits(z.exp())}")
            out.append(f"prec {prec} t {t.hex()} sin {bits(z.imag.sin())} cos {bits(z.imag.cos())}")
        for x in ("0.3", "1.7", "12.25", "-0.5"):
            a = arb(x)
            out.append(f"prec {prec} x {x} exp {bits(a.exp())}")
        for x in ("0.3", "1.7", "12.25"):
            a = arb(x)
            out.append(f"prec {prec} x {x} log {bits(a.log())} atan {bits(a.atan())} sqrt {bits(a.sqrt())} "
                       f"pow0.37 {bits(a ** arb('0.37'))}")
        w = acb("0.123", "0.456")
        out.append(f"prec {prec} acb exp {cbits(w.exp())} log {cbits(w.log())} sqrt {cbits(w.sqrt())}")
    return out


def probe_wide():
    """functions of WIDE balls, as in apriori: T = t0 + [0, h] on the 2^-30 grid, then the arc's xi = r1 exp(I phi0 (1 - T)),
    and exp, sin, cos, log, atan, sqrt, pow of balls of radius 1e-5 to 1e-1. One line per case: its index, a hash of the
    exact result and the arguments, so that a diff names the first argument that differs."""
    import hashlib
    q = 2.0 ** -30
    out = []
    n = 0

    def emit(label, z):
        nonlocal n
        txt = cbits(z) if isinstance(z, acb) else bits(z)
        out.append(f"{n} {hashlib.sha256(txt.encode()).hexdigest()[:10]} {label}")
        n += 1

    for prec in (256, 320):
        ctx.prec = prec
        phi0 = arb(3) * arb.pi() / 8
        r1 = arb("0.2")
        for k in range(0, 200):
            t0 = round(k / 200 / q) * q
            for h in (1.65e-3, 4.78e-3, 2.65e-2):
                hs = round(h / q) * q
                T = acb(t0) + acb(arb(hs / 2, hs / 2))
                emit(f"p{prec} arc xi t0={t0.hex()} h={hs.hex()}", acb(r1) * (I * phi0 * (1 - T)).exp())
    ctx.prec = 256
    for c in ("0.3", "1.7", "12.25", "0.9"):
        for rad in ("1e-5", "1e-4", "1e-3", "1e-2", "1e-1"):
            a = arb(arb(c).mid(), arb(rad))
            for nm in ("exp", "sin", "cos", "log", "atan", "sqrt"):
                emit(f"{nm} c={c} r={rad}", getattr(a, nm)())
            emit(f"pow0.37 c={c} r={rad}", a ** arb("0.37"))
            w = acb(arb("0.123"), arb(arb(rad).mid(), arb(rad))) * acb(arb(c), arb("0.456"))
            emit(f"acb exp c={c} r={rad}", w.exp())
            emit(f"acb log c={c} r={rad}", w.log())
            emit(f"acb sqrt c={c} r={rad}", w.sqrt())
    return out


ARB_FUNCS = ["acos", "acosh", "asin", "asinh", "atan", "atanh", "cos", "cos_pi", "cosh", "cot", "coth", "csc", "csch", "digamma",
             "erf", "erfc", "erfi", "exp", "expm1", "gamma", "lgamma", "log", "log1p", "rgamma", "sec", "sech", "sin", "sin_cos",
             "sin_pi", "sinc", "sinh", "sinh_cosh", "sqrt", "rsqrt", "tan", "tan_pi", "tanh", "ei", "si", "ci", "shi", "chi"]
ACB_FUNCS = ["acos", "acosh", "asin", "asinh", "atan", "atanh", "cos", "cosh", "cot", "exp", "expm1", "log", "log1p", "sin",
             "sinh", "sqrt", "rsqrt", "tan", "tanh", "gamma", "lgamma", "digamma", "exp_pi_i", "sin_pi", "cos_pi"]


def probe_all():
    """every elementary and gamma-family function of arb and acb, on exact, narrow and wide balls, at two precisions: one line
    per case with a hash of the exact result (or 'err'), so that a diff lists every function and argument that differs"""
    import hashlib
    out = []
    centers = ("-3.7", "-0.5", "0.001", "0.3", "0.9", "1.7", "3.14", "12.25", "100.3")
    radii = ("0", "1e-30", "1e-5", "1e-3", "1e-1")

    def res(v):
        if isinstance(v, tuple):
            return " ; ".join(res(x) for x in v)
        return cbits(v) if isinstance(v, acb) else bits(v)

    for prec in (256, 320):
        ctx.prec = prec
        for kind, funcs in (("arb", ARB_FUNCS), ("acb", ACB_FUNCS)):
            for f in funcs:
                for c in centers:
                    for r in radii:
                        x = arb(arb(c).mid(), arb(r)) if kind == "arb" else acb(arb(arb(c).mid(), arb(r)), arb(arb("0.456").mid(), arb(r)))
                        try:
                            txt = res(getattr(x, f)())
                        except Exception as e:                      # domain errors and the like
                            txt = "err " + type(e).__name__
                        out.append(f"{kind}.{f} p{prec} c={c} r={r} {hashlib.sha256(txt.encode()).hexdigest()[:8]}")
        a, b = arb(arb("0.9").mid(), arb("1e-3")), arb(arb("1.7").mid(), arb("1e-3"))
        for nm, fn in (("atan2", lambda: arb.atan2(a, b)), ("pow", lambda: a ** b), ("log_base", lambda: a.log_base(b)),
                       ("agm", lambda: a.agm(b))):
            try:
                txt = res(fn())
            except Exception as e:
                txt = "err " + type(e).__name__
            out.append(f"arb.{nm} p{prec} wide {hashlib.sha256(txt.encode()).hexdigest()[:8]}")
        w, z = acb(arb("0.9"), arb("0.3")), acb(arb(arb("1.7").mid(), arb("1e-3")), arb("0.1"))
        out.append(f"acb.pow p{prec} wide {hashlib.sha256(res(w ** z).encode()).hexdigest()[:8]}")
    return out


def probe_exact():
    """sin, cos, exp, log, atan of EXACT arguments (zero-radius balls): the primitive that a deterministic ball function would
    rest on. 20000 arguments per precision, half doubles of magnitude 1e-6 to 1e3 (built by exact scaling: an earlier
    version used 10.0 ** x, a libm pow that differs between glibc and Apple and so made the ARGUMENTS differ), half random
    256-bit numbers, at four
    precisions; one line per block of 500 arguments with a hash of all the results, so a diff names the block"""
    import hashlib
    import random
    from flint import fmpq
    out = []
    for prec in (128, 256, 320, 1024):
        ctx.prec = prec
        rng = random.Random(12345 + prec)
        args = []
        for i in range(10000):
            args.append(arb(math.ldexp(rng.choice((-1, 1)) * rng.random(), rng.randint(-20, 10))))     # ldexp is exact: no libm pow
        for i in range(10000):
            ctx.prec = 256
            a = arb(fmpq(rng.getrandbits(256), 2 ** rng.randint(240, 256)) * rng.choice((1, 3, 17, 100)))
            args.append(arb(a.mid()))
            ctx.prec = prec
        for nm in ("sin", "cos", "exp", "atan"):
            for b in range(0, len(args), 500):
                h = hashlib.sha256()
                for x in args[b:b + 500]:
                    h.update(bits(getattr(x, nm)()).encode())
                out.append(f"exact {nm} p{prec} block {b // 500} {h.hexdigest()[:12]}")
        for b in range(0, len(args), 500):
            h = hashlib.sha256()
            for x in args[b:b + 500]:
                h.update(bits(abs(x).log() if x != 0 else arb(0)).encode())
            out.append(f"exact log|x| p{prec} block {b // 500} {h.hexdigest()[:12]}")
    return out


def probe_matmul(inorder=False):
    """arb_mat products, as detla.perron_mid forms them: P * P three times in a row (each time keeping the midpoints and dividing
    by the largest entry), P * ones and P * v, for n = 3 to 40 at 212 and 256 bits, on positive matrices built from integer
    arithmetic alone (no libm), and for n = 7, 19 and 30 also graded: D B D^-1 with D = diag(2^-160, 1, 2^160, ...) repeated, so
    that the entries span about 96 decades (FLINT picks its arb_mat_mul algorithm partly from the exponent spread). One line per
    case with a hash of the exact midpoints and radii of every entry: arb_mat products are not exactly rounded, so the bits rest
    on the algorithm FLINT picks, which must not depend on the platform. inorder: every product from arb mul and add in order
    instead, the control of --selftest (its lines must differ from the default's)"""
    import hashlib
    from flint import arb_mat

    def mm(A, B):
        if not inorder:
            return A * B
        return arb_mat([[sum((A[i, k] * B[k, j] for k in range(A.ncols())), arb(0)) for j in range(B.ncols())] for i in range(A.nrows())])
    out = []
    for prec in (212, 256):
        ctx.prec = prec
        for n, graded in [(n, False) for n in (3, 5, 7, 12, 19, 25, 30, 40)] + [(n, True) for n in (7, 19, 30)]:
            st = 12345 + n
            rows = []
            for _ in range(n):
                row = []
                for _ in range(n):
                    st = (st * 6364136223846793005 + 1442695040888963407) % (1 << 64)
                    row.append((1 + (st >> 40)) / float(1 << 24))           # an exact division of integers: one IEEE rounding
                rows.append(row)
            if graded:                                                      # exact: ldexp scales by a power of two
                e = [160 * ((i % 3) - 1) for i in range(n)]
                rows = [[math.ldexp(rows[i][j], e[i] - e[j]) for j in range(n)] for i in range(n)]
            P = arb_mat([[arb(x) for x in r] for r in rows])
            ones = arb_mat([[arb(1)] for _ in range(n)])
            for step_ in range(3):
                P = mm(P, P)
                mx = max(P[i, j].mid() for i in range(n) for j in range(n))
                P = arb_mat([[(P[i, j] / mx).mid() for j in range(n)] for i in range(n)])
                txt = "".join(bits(P[i, j]) for i in range(n) for j in range(n))
                out.append(f"p{prec} n={n}{' graded' if graded else ''} square {step_} {hashlib.sha256(txt.encode()).hexdigest()[:12]}")
            w = mm(P, ones)
            txt = "".join(bits(w[i, 0]) for i in range(n))
            out.append(f"p{prec} n={n}{' graded' if graded else ''} P*ones {hashlib.sha256(txt.encode()).hexdigest()[:12]}")
            L = arb_mat([[arb(x) for x in r] for r in rows])
            Lw = mm(L, w)
            txt = "".join(bits(Lw[i, 0]) for i in range(n))
            out.append(f"p{prec} n={n}{' graded' if graded else ''} L*w {hashlib.sha256(txt.encode()).hexdigest()[:12]}")
    return out


def probe_tiny():
    """the calls of krawczyk.normalization and lin_check.jump_exact, with the parameters A and w as balls of radius r from 0 to
    1e-5 (the Lohner box of a state is of this size or wider): one line per call, radius and precision, with the first digits
    of the midpoint and a hash of the exact midpoint and radius, so that a diff lists every call that differs"""
    import hashlib
    out = []
    w0_ = lambda: 2 * arb.pi() / arb("1.64389375")
    for prec in (256, 320):
        ctx.prec = prec
        for A0, wf0 in (("2.54214804761656", "0.77699401361"), ("2.5", "0.8")):
            for r in ("0", "1e-96", "1e-77", "1e-30", "1e-10", "1e-6", "1e-5"):
                A = arb(arb(A0).mid(), arb(r))
                w = w0_() * arb(arb(wf0).mid(), arb(r))
                s = I * w
                a, b = (1 + s) / 2, (2 + s) / 2
                x1 = arb("0.2")
                X = 1 / (2 * x1 * x1)
                a2, b2 = 1 - a, 1 - b
                cases = (("gamma(a)", lambda: a.gamma()), ("gamma(b)", lambda: b.gamma()),
                         ("2^(-s-1/2)", lambda: acb(2) ** (-s - acb(0.5))), ("x1^(-2s)", lambda: acb(x1) ** (-2 * s)),
                         ("exp(-X)", lambda: (-acb(X)).exp()), ("X^a2", lambda: acb(X) ** a2),
                         ("U(a2, 1+a2-b2, X)", lambda: acb(X).hypgeom_u(a2, 1 + a2 - b2)),
                         ("r1^(-A^2)", lambda: acb(x1) ** (-(A * A))),
                         ("exp(I pi a)", lambda: (I * arb.pi() * a).exp()), ("exp(-I pi a)", lambda: (-I * arb.pi() * a).exp()))
                for name, fn in cases:
                    try:
                        z = fn()
                        txt = cbits(z)
                        head = z.real.mid().str(12, radius=False) + " " + z.imag.mid().str(12, radius=False)
                    except Exception as e:
                        txt, head = "err " + type(e).__name__, "-"
                    out.append(f"p{prec} A={A0} r={r} {name:18s} {hashlib.sha256(txt.encode()).hexdigest()[:10]} {head}")
    return out


def probe_la():
    """probe_tiny's calls through la.py in flint mode, then lin_check.ref_exact, krawczyk.normalization and detla's rgamma, gamma and
    hypgeom_u at exact arguments (U(1/2 + i y, 3/2, z)), as lines of the same form. Unlike probe_tiny's, these must not differ
    between platforms: the exact-argument FLINT values are the only platform input, and the bound is integer arithmetic"""
    import hashlib
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import detla
    import krawczyk
    import la
    import lin_check
    la.set_mode("flint")
    out = []

    def line(tag, z):
        try:
            if isinstance(z, tuple):
                txt = " ; ".join(cbits(v) if isinstance(v, acb) else bits(v) for v in z)
                zz = z[0]
            else:
                txt, zz = cbits(z), z
            head = zz.real.mid().str(12, radius=False) + " " + zz.imag.mid().str(12, radius=False)
        except Exception as e:
            txt, head = "err " + type(e).__name__, "-"
        out.append(f"{tag} {hashlib.sha256(txt.encode()).hexdigest()[:10]} {head}")

    w0_ = lambda: 2 * arb.pi() / arb("1.64389375")
    for prec in (256, 320):
        ctx.prec = prec
        for A0, wf0 in (("2.54214804761656", "0.77699401361"), ("2.5", "0.8")):
            for r in ("0", "1e-96", "1e-77", "1e-30", "1e-10", "1e-6", "1e-5"):
                A = arb(arb(A0).mid(), arb(r))
                w = w0_() * arb(arb(wf0).mid(), arb(r))
                s = I * w
                a, b = (1 + s) / 2, (2 + s) / 2
                x1 = arb("0.2")
                X = 1 / (2 * x1 * x1)
                a2, b2 = 1 - a, 1 - b
                tag = f"p{prec} A={A0} r={r}"
                cases = (("gamma(a)", lambda: la.gamma(a)), ("gamma(b)", lambda: la.gamma(b)),
                         ("2^(-s-1/2)", lambda: la.pow_pos(2, -s - acb(0.5))), ("x1^(-2s)", lambda: la.pow_pos(x1, -2 * s)),
                         ("exp(-X)", lambda: la.cexp(-acb(X))), ("X^a2", lambda: la.pow_pos(X, a2)),
                         ("U(a2, 1+a2-b2, X)", lambda: la.hypgeom_u(a2, 1 + a2 - b2, acb(X), c_exact=arb(3) / 2)),
                         ("r1^(-A^2)", lambda: la.pow_pos(x1, -(A * A))),
                         ("ref_exact", lambda: lin_check.ref_exact(w, x1)),
                         ("normalization", lambda: krawczyk.normalization((A, wf0 and arb(arb(wf0).mid(), arb(r))), 0.2, prec)))
                for name, fn in cases:
                    line(f"{tag} {name:18s}", fn())
    for prec in (256, 320):
        ctx.prec = prec
        for k in range(150):
            y = arb(k * 7 + 3) / 128 - 5                                # -4.98 to 5.5, exact (a power of 2 divides exactly)
            z = arb(11 + (k * 13) % 60) / 4                              # 2.75 to 17.75, exact
            a = acb(arb(1) / 2, y)
            assert a.real.rad() == 0 and a.imag.rad() == 0 and z.rad() == 0
            line(f"p{prec} exact k={k:3d} 1/Gamma,Gamma,U", (detla.rgamma(a), detla.gamma(a), detla.hypgeom_u(a, arb(3) / 2, z)))
    return out


def main():
    sys.stdout.reconfigure(newline="\n")            # LF on Windows too, so that outputs diff across platforms
    if "--exact" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, exact arguments")
        print("\n".join(probe_exact()))
        return 0
    if "--matmul" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, arb_mat products; machine {platform.machine()}, "
              f"system {platform.system()}, commit {_commit()} (compare the lines that do not start with #)")
        print("\n".join(probe_matmul()))
        return 0
    if "--tiny" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, normalization and jump_exact at small radii")
        print("\n".join(probe_tiny()))
        return 0
    if "--la" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, la.py flint mode at small radii, commit {_commit()} "
              f"(compare the lines that do not start with #)")
        print("\n".join(probe_la()))
        return 0
    if "--all" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, all functions")
        print("\n".join(probe_all()))
        return 0
    if "--wide" in sys.argv:
        import flint
        print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, wide balls")
        print("\n".join(probe_wide()))
        return 0
    if "--selftest" in sys.argv:
        a = "\n".join(probe())
        ctx.prec = 53
        import flint
        b = a.replace("exp(I phi0 (1-t))", "EXP")
        w1, w2 = probe_wide(), probe_wide()
        m1, m2 = probe_matmul(), probe_matmul()
        t1, t2 = probe_tiny(), probe_tiny()
        l1, l2 = probe_la(), probe_la()
        import detla
        detla._MUT = "no_delta"
        l3 = probe_la()
        detla._MUT = None
        diff = [i for i, (x, y) in enumerate(zip(l1, l3)) if x != y]
        # dropping the parameter term changes the lines of balls (pi's rounding radius is a ball already at r=0) and leaves the
        # sweep of exact arguments as it was
        la_ok = l1 == l2 and len(l1) == 280 + 300 and len(diff) > 100 and all(" exact k=" not in l1[i] for i in diff)
        print("la lines:", len(l1), "the planted no_delta changes", len(diff), "of them:", "PASS" if la_ok else "FAIL")
        print("selftest:", "PASS" if a != b and a == "\n".join(probe()) and w1 == w2 and len(w1) > 1000 and t1 == t2 and len(t1) == 280 and m1 == m2 and len(m1) == 110 and len(set(m1)) == 110
              and sum(x != y for x, y in zip(m1, probe_matmul(inorder=True))) > 0
              and len({ln for ln in t1 if "gamma(a)" in ln}) == 28 and la_ok else "FAIL")
        return 0
    ctx.prec = 53
    import flint
    print(f"# python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}")
    print("\n".join(probe()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
