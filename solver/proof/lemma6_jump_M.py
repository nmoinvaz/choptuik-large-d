#!/usr/bin/env python3
"""Lemma 6a for M harmonics (proof/A_lemmas_M.md section 4): if every D-component of the jump vanishes at xi1,
    J_{D,mu}(xi1) = D+_mu(xi1) - conj(D+_{-mu}(xi1)) = 0   for mu = 1, 3, .., M,
then the whole jump vanishes, psi = y+ - y- = 0, i.e. every Stokes multiplier S_1, .., S_M is zero. Rigorous (arb),
given a box B1 that contains y+(xi1; x) for every x in the parameter box X.

psi = y+ - sigma(y+) on the real axis (sigma: mu -> -mu with complex conjugation). If all J_{D,mu}(xi1) = 0 then
psi(xi1) = (0, u), u = (psi_S, psi_C) in C^{(M+1) + (M+2)}.
1. Backward flow: the C^1 Lohner integrator of validated_int.py (unchanged), on lemma6_usys_M.SysXiM, along the real
   axis from xi1 to xi_a, from the hull of B1 and sigma(B1), with the identity as variational columns: B encloses
   D Phi(y) for every y in the hull (convex, so it contains the segment from y- to y+), and psi(xi_a) in B psi(xi1).
2. Coordinates at xi_a: p = D/xi, v = S/xi^2 - (1 + i mu w) D/xi, c = C; G = T_a B on the u-columns, split into the
   2M + 3 slow rows (p, c) and the M + 1 fast rows (v). G_slow is square, (2M+3) x (2M+3).
3. The flat estimate (lemma6_sector_M.py, part R) at Z = xi_a^2: with beta = v_psi(Z),
       rho_6a = Lambda/(1 - Lambda) max_mu w_{v,mu} sum_j |H_{mu j}| Z^(k_j - k) / w_j,   H = G_fast G_slow^-1,
   and rho_6a < 1 forces beta = 0, then psi = 0 on (0, Z], so y+ = y-. G_slow^-1 is enclosed by preconditioning with
   an approximate inverse and a Neumann bound (inv_precond, #413); acb_mat.inv's enclosure, which overestimates (radius
   4.1 on entries of at most 1.54 on I103's B, #39), is kept as a check that the two overlap.
What changes with M: only the dimensions. On the real axis the fast modes of every label decay alike, |xi^{-2 s_mu}| = 1.
What does not carry over: the number of conditions. One complex D-component suffices at M = 1; at M harmonics all
M + 1 complex D-components (the J_{D,mu}, mu > 0) are needed, because u must have as many entries as the slow rows
(--mutate=partial drops J_{D,3} and must fail).

Input (from the point certificate's box run, the analogue of lemma6_path_box_1e-9.json):
    --box=f.json with keys "M", "h", "xi1", "yX_xi1" (the nd = 2(M+1) + (M+2) state components at xi1 as [re, im]
    arb strings, in lateral_np's order [D_mu ascending, S_mu, C_nu]) and the box centre, explicit: the file's "x"
    (decimal strings) or --x=A,wf,.. (which also moves the lemma's centre x^ there), never the stored hier.py zero. A
    file with neither is refused, and so is a centre that is not the file's "p" (the point certificate's p^, which
    certify_M2.py export6a writes; certify_M.py's exports have "x" alone). The parameter box is x +- h (the axis-aligned
    hull of a tilted box is fine); lemma S and the flat estimate are proved over x^ +- hbox (--hbox, default 1e-6),
    x^ the stored zero or --x, which must contain it.
PILOT (NOT rigorous): --pilot=1e-10 builds B1 from a double-precision y+(xi1) at the hier.py zero (lateral_np's path:
    the ray arg xi = 3pi/8 from 0.085 to rho, the arc |xi| = rho to the real axis, then the real axis to xi1),
    inflated by the given radius. It measures the cost and rho_6a; it proves nothing.

    python3 lemma6_jump_M.py --M=3 --box=f.json [--x=A,wf,..] [--xia=0.067] [--rp=0.1] [--k=20] [--json=out.json]
                             [--check-centre]
    python3 lemma6_jump_M.py --centre-selftest       the centre guard on the stored box files, with its controls
        --check-centre stops after the centre guard (exit 0: accepted, 1: refused)
    python3 lemma6_jump_M.py --M=3 --pilot=1e-10 [--xi1=0.2] [--rho=0.2] [--save-B=b.json | --load-B=b.json]
        --save-B stores the backward enclosure B (and the final state box) and the Lohner order; --load-B reuses it, for
        the mutations that change only the post-processing (partial, coords), and refuses a B that records no order.
        Since #381 every ball is stored exactly ("balls": "exact": the exact decimals of its midpoint and radius, both
        dyadic) and reloads bit for bit, which --save-B checks at once and --load-B reports; older files ([mid, rad]
        decimals with a 25-digit radius, or arb strings) still load, each radius rounded up (about 2e-9 relative, #110).
        --json writes rho_6a with all its digits ("rho6a") and exactly ("rho6a_ball")
    python3 lemma6_jump_M.py --reload-selftest [--mutate=radbit|midulp|plain|decimal]   the planted round trip (exit 0:
        exact and the older formats load, or the mutation caught)
    python3 lemma6_jump_M.py --reload-check=b.json [--mutate=plain]   a stored B in its own format, then its exact
        copy: the inflation of the format, and exit 0 if the copy gives back every loaded ball (or the mutation caught)
    python3 lemma6_jump_M.py --compare-rho6a=a.json,b.json   exit 0 if b's rho_6a ball contains a's (a: the in-memory
        run, b: the --load-B run), 1 if not, 2 if a 10-digit string leaves it undecided
    python3 lemma6_jump_M.py --inv-selftest [--mutate=dropE|perturbR|noeps]   planted truth for the enclosure of G_slow^-1
        (inv_selftest; exit 0: the exact inverses are inside, or the mutation caught)
    mutations: --mutate=swap    y- = conj(y+) without the reflection mu -> -mu: must fail
               --mutate=partial only J_{D,1} = 0 assumed (psi_{D,+-3} free): G_slow is not square, must fail
               --mutate=coords  (1 - i mu w) in the change of variables at xi_a: at M = 1 not caught (second order,
                                A_certify.md 11.6); reported
               --mutate=Bscale  the S rows of B times 5 (#39): exit 0 if rho_6a >= 1 (caught), 3 if not
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import validated_int as VI  # noqa: E402
import la  # noqa: E402
import lemma6_common  # noqa: E402
lemma6_common.install()            # a-priori inflation with a common floor (see lemma6_common.py)
import lemma6_sector_M as L6SM  # noqa: E402
import lemma6_usys_M as UM  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
from flint import arb, acb, acb_mat, ctx  # noqa: E402


MAG_BITS = 30           # the mantissa bits of an arb radius (FLINT's mag_t)
EXACT = "exact"         # the "balls" key of a --save-B file whose midpoints and radii are written exactly (#381)


def dyadic_dec(m, e):
    """m 2^e (a midpoint or a radius) as the decimal string of its exact value: m 2^e = m 5^-e 10^e has a finite decimal
    expansion, so the string holds every digit"""
    if e >= 0:
        return str(m << e)
    s = str(abs(m) * 5 ** int(-e))
    return f"{'-' if m < 0 else ''}{s[0]}.{s[1:] or '0'}e{len(s) - 1 + e}"


def dec_dyadic(s):
    """the (man, exp) of a decimal string whose value is a dyadic m 2^e, man odd (or 0, 0); None for any other value"""
    q = Fraction(s)
    d = q.denominator
    if d & (d - 1):
        return None
    return norm_me(q.numerator, -(d.bit_length() - 1))


def norm_me(m, e):
    if m == 0:
        return 0, 0
    z = (m & -m).bit_length() - 1
    return m >> z, e + z


def frac(me):
    """the exact value of a (man, exp) pair"""
    return Fraction(me[0]) * Fraction(2) ** int(me[1])


def ball_me(a):
    """an arb's midpoint and radius as exact (man, exp) pairs, man odd"""
    return norm_me(*(int(v) for v in a.mid().man_exp())), norm_me(*(int(v) for v in a.rad().man_exp()))


def exact_ball(mid, rad, plain=False):
    """the ball mid +- rad from exact (man, exp) pairs. The constructor rounds a radius up to a 30-bit mag, and it adds a
    unit to one of exactly 30 bits although that is a mag already (python-flint 0.9.0, FLINT 3.6.0); a decimal radius is
    rounded up too (#110). So with rad = R 2^E, R of exactly 30 bits, it gets rad - 2^(E-2): that needs 32 bits and lies
    above the 30-bit number below rad, so its upward rounding is rad. A radius of more than 30 bits (not a mag), or plain
    (the selftest's control), goes in as it is. The caller checks the result"""
    if rad[0] == 0:
        return arb(mid)
    if plain or rad[0].bit_length() > MAG_BITS:
        return arb(mid, rad)
    s = MAG_BITS - rad[0].bit_length()
    return arb(mid, (4 * (rad[0] << s) - 1, rad[1] - s - 2))


def enc_arb(a):
    """a ball as [midpoint, radius], the exact decimals of both (dyadic_dec): readers that take decimals get the ball
    itself, and load_B rebuilds it bit for bit"""
    mid, rad = ball_me(a)
    return [dyadic_dec(*mid), dyadic_dec(*rad)]


def enc(z):
    return [enc_arb(z.real), enc_arb(z.imag)]


def parse(p):
    """a stored complex ball: [[mid, rad], [mid, rad]], or the older arb short form, whose rounded midpoints widen it"""
    if isinstance(p[0], list):
        return acb(arb(*p[0]), arb(*p[1]))
    return acb(arb(p[0]), arb(p[1]))


def parse_exact(p, tally, plain=False):
    """a complex ball of an exact file ([[mid, rad], [mid, rad]], exact decimals), rebuilt with the stored midpoint and
    a radius at least the stored one; tally collects [balls, exact, largest relative inflation]. Refuses a decimal that
    is not a dyadic, and a rebuilt ball that does not contain the stored one"""
    parts = []
    for mid_s, rad_s in p:
        mid, rad = dec_dyadic(mid_s), dec_dyadic(rad_s)
        if mid is None or rad is None:
            raise ValueError(f"an exact B holds a decimal that is not a dyadic: {mid_s if mid is None else rad_s}")
        a = exact_ball(mid, rad, plain)
        gm, gr = ball_me(a)
        want, got = frac(rad), frac(gr)
        if gm != mid or got < want:
            raise ValueError(f"a reloaded ball does not contain the stored one: mid {mid_s}, rad {rad_s}")
        tally[0] += 1
        if got == want:
            tally[1] += 1
        else:
            tally[2] = max(tally[2], float(got / want - 1) if want else float("inf"))
        parts.append(a)
    return acb(parts[0], parts[1])


def box_centre(d, x_opt):
    """the parameter box's centre as decimal strings: the box file's "x", else --x (x_opt, a list or None). It is never
    the stored zero: lemma 6a(5) once ran at x^ = FPM.ZEROS[5] because a file with only "p" fell back to it (#39). The two
    sources must agree, and the file's "p" (the point certificate's p^), if present, must equal the centre to every
    digit. Returns (centre, None) or (None, the reason for refusing)."""
    from decimal import Decimal
    same = lambda a, b: len(a) == len(b) and all(Decimal(str(u)) == Decimal(str(v)) for u, v in zip(a, b))  # noqa: E731
    fx, fp = d.get("x"), d.get("p")
    if fx is None and x_opt is None:
        return None, ("the box file has no centre \"x\" and --x is not given: the centre would fall back to the stored zero "
                      "(pass --x=<the file's p>)")
    if fx is not None and x_opt is not None and not same(fx, x_opt):
        return None, "the box file's \"x\" and --x differ"
    xs = list(fx if fx is not None else x_opt)
    if fp is not None and not same(xs, fp):
        return None, "the centre is not the box file's \"p\" (the point certificate's p^)"
    return xs, None


def centre_selftest():
    """the guard on the stored box files, each with its verdict: refused without a centre, accepted at p (given as --x) or
    with x = p, refused for a centre one digit off (--x, or the file's x) or for two centres that disagree"""
    D = os.path.join(HERE, "data")
    m5 = json.load(open(os.path.join(D, "A_M2_6a_M5_1e-10.json")))
    m3 = json.load(open(os.path.join(D, "A_M_6a_M3_1e-10_in.json")))
    m3p = {k: v for k, v in m3.items() if k != "x"}
    off = lambda xs: xs[:-1] + [xs[-1][:-1] + str((int(xs[-1][-1]) + 1) % 10)]  # noqa: E731
    cases = [("M = 5 export, no x, no --x (the I103 file)", m5, None, False),
             ("M = 5 export, --x = its p", m5, list(m5["p"]), True),
             ("M = 5 export, --x one digit off its p", m5, off(list(m5["p"])), False),
             ("M = 3 file with x = p", m3, None, True),
             ("M = 3 file with x = p, --x the same", m3, list(m3["x"]), True),
             ("M = 3 file with x = p, --x one digit off", m3, off(list(m3["x"])), False),
             ("M = 3 file without x, no --x", m3p, None, False),
             ("M = 3 file, x one digit off its p", dict(m3, x=off(list(m3["x"]))), None, False)]
    allok = True
    for name, d, xo, want in cases:
        xs, why = box_centre(d, xo)
        ok = (xs is not None) == want
        allok &= ok
        print(f"   {name}: {'accepted' if xs is not None else 'refused (' + why + ')'}; expected "
              f"{'accepted' if want else 'refused'}  {'OK' if ok else 'UNEXPECTED'}")
    print("CENTRE GUARD " + ("ALL AS EXPECTED" if allok else "SOME UNEXPECTED"))
    return allok


def sigma_index(M):
    odd, even = UM.harmonics(M)
    no = len(odd)
    idx = []
    for m in odd:
        idx.append(odd.index(-m))
    for m in odd:
        idx.append(no + odd.index(-m))
    for n in even:
        idx.append(2 * no + even.index(-n))
    return idx


def start_box(M, y, w_box, A_box, mutate=None):
    """hull of y and sigma(y), plus w and A"""
    sig = sigma_index(M)
    nd = len(sig)
    ys = [y[sig[i]].conjugate() for i in range(nd)]
    if mutate == "swap":
        ys = [y[i].conjugate() for i in range(nd)]
    return [y[i].union(ys[i]) for i in range(nd)] + [acb(w_box), acb(A_box)]


def lohner_order():
    """the Taylor order of the backward flow: LOHNER_ORDER from the environment, default 24"""
    return int(os.environ.get("LOHNER_ORDER", "24"))


def backward(M, H, xi1, xia, verbose=False):
    s = UM.SysXiM(M)
    n, m = s.n, s.nd
    c = [acb(z.mid()) for z in H]
    q = [H[i] - c[i] for i in range(n)]
    Q = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    cV = acb_mat([[1 if i == j else 0 for j in range(m)] for i in range(n)])
    qV = acb_mat(n, m)
    lo = VI.Lohner(s, c, Q, q, lohner_order(), var=(cV, Q, qV))
    t0 = time.time()
    steps = lo.run(VI.Leg("real", xi1, xia), 1e-3, verbose)
    return lo.var_box(), lo.box(), steps, time.time() - t0


POST_PREC = 320     # the post-processing's precision (G = T_a B, G_slow^-1, H)


def load_B(path, stats=None, plain=False):
    """a stored backward enclosure (--save-B): (the file's dict, B as an acb_mat, the final state box). A file with
    "balls": "exact" (saved since #381) is rebuilt bit for bit (parse_exact; plain: through the bare constructor, the
    selftest's control). An older one, [mid, rad] decimals (7a36683) or arb strings (before), is parsed at the current
    ctx.prec (main loads it at VI.PREC), which rounds each radius up. stats, if a dict, gets the format, the number of
    real balls, how many radii reloaded unchanged and the largest relative inflation (for decimals: against the stored
    radius string)"""
    with open(path) as fh:
        sb = json.load(fh)
    nd = len(sb["B"])
    cells = [sb["B"][i][j] for i in range(nd) for j in range(nd)] + list(sb["X"])
    if sb.get("balls") == EXACT:
        t = [0, 0, 0.0]
        zs = [parse_exact(p, t, plain) for p in cells]
        info = dict(format=EXACT, balls=t[0], radii_unchanged=t[1], max_rel_inflation=t[2])
    else:
        zs = [parse(p) for p in cells]
        info = dict(format="decimal" if isinstance(cells[0][0], list) else "arb strings", balls=2 * len(cells))
        if info["format"] == "decimal":
            infl = [frac(ball_me(a)[1]) / Fraction(q[1]) - 1
                    for p, z in zip(cells, zs) for q, a in zip(p, (z.real, z.imag)) if Fraction(q[1]) > 0]
            info.update(radii_unchanged=sum(x == 0 for x in infl), max_rel_inflation=float(max(infl, default=0)))
    if stats is not None:
        stats.update(info)
    V = acb_mat([[zs[i * nd + j] for j in range(nd)] for i in range(nd)])
    return sb, V, zs[nd * nd:]


def save_B(path, head, X, V, nd):
    """write B (V's leading nd x nd block) and the final state box X[:nd] exactly (enc), with the header dict head"""
    with open(path, "w") as fh:
        json.dump(dict(head, balls=EXACT, X=[enc(z) for z in X[:nd]],
                       B=[[enc(V[i, j]) for j in range(nd)] for i in range(nd)]), fh)


def same_balls(orig, back):
    """compare complex balls orig with their reloads back: (real balls, midpoints identical, radii identical, radii
    smaller, largest relative radius inflation, all contained by arb's own test)"""
    n = same_mid = same_rad = smaller = 0
    worst, contained = 0.0, True
    for z, w in zip(orig, back):
        for a, b in ((z.real, w.real), (z.imag, w.imag)):
            n += 1
            (am, ar), (bm, br) = ball_me(a), ball_me(b)
            ra, rb = frac(ar), frac(br)
            same_mid += am == bm
            same_rad += ar == br
            smaller += rb < ra
            if ra > 0 and rb > ra:
                worst = max(worst, float(rb / ra - 1))
            contained &= bool(b.contains(a))
    return n, same_mid, same_rad, smaller, worst, contained


def reload_selftest(mutate=None):
    """planted round trip: B-shaped balls (seeded arithmetic at VI.PREC, and edge cases in X: radius 0, radii of 1 and
    of 30 bits, midpoints 0 and of a few bits, exponents beyond a double's range) are saved with save_B and reloaded
    with load_B. Passes if every midpoint and every radius is identical (so each ball contains the original, larger by
    at most 1e-8 relative, which is #381's bound), and the two older formats, written from the same balls (every radius
    > 0), reload to balls that contain them. Mutations, each of one stored ball, must be caught: radbit (the radius
    loses its lowest bit, so it shrinks), midulp (the midpoint moves by its lowest bit), plain (the bare constructor,
    whose rounding widens the radii: contained, not identical), decimal (the radius written as the 25 digits of
    7a36683: load_B must refuse the file). Exit 0: as expected (a mutation caught); 1: the clean test fails; 3: a
    mutation passes or fails for another reason"""
    import random
    import tempfile
    rng = random.Random(381)
    ctx.prec = VI.PREC
    nd = 19

    def draw():                 # a midpoint of VI.PREC bits; a radius from 1e-15 to 1e-3 of it, as in a real B
        x = arb(rng.randint(1, 10 ** 30)) / 10 ** 30
        x = (x.sqrt() * arb(rng.random()) + arb(1) / 7) * rng.choice([1, -1]) * arb(10) ** int(rng.randint(-60, 10))
        return x + arb(0, abs(x).mid() * arb(10) ** int(-rng.randint(3, 15)))
    V = acb_mat([[acb(draw(), draw()) for _ in range(nd)] for _ in range(nd)])
    edge = [arb(0), arb(-3), arb(0, 1), exact_ball((5, -3), (1, -100)), exact_ball((1, 0), (2 ** 29 + 1, -40)),
            exact_ball((1, 0), (2 ** 30 - 1, -40)), exact_ball((-7, 5), (3, 2000)), exact_ball((1, 0), (1, -5000))]
    X = [acb(edge[i % len(edge)], draw()) for i in range(nd)]
    orig = [V[i, j] for i in range(nd) for j in range(nd)] + X
    head = {"M": 5, "xi1": "planted", "xia": "0.067", "lohner_order": lohner_order(), "steps": 0, "sec": 0.0}
    fd, path = tempfile.mkstemp(suffix=".json", prefix="reload_selftest_")
    os.close(fd)
    try:
        save_B(path, head, X, V, nd)
        if mutate in ("radbit", "midulp", "decimal"):
            with open(path) as fh:
                d = json.load(fh)
            ball = d["B"][7][11][0]              # the real part of one entry
            (mm, me), (rm, re) = dec_dyadic(ball[0]), dec_dyadic(ball[1])
            if mutate == "radbit":
                ball[1] = dyadic_dec(rm - 1, re)  # rm is odd: its lowest bit
            elif mutate == "midulp":
                ball[0] = dyadic_dec(mm + 1, me)
            else:
                ball[1] = V[7, 11].real.rad().str(25, radius=False, more=True)
            with open(path, "w") as fh:
                json.dump(d, fh)
        st = {}
        try:
            _, Vb, Xb = load_B(path, st, plain=(mutate == "plain"))
        except ValueError as e:
            print(f"   load_B refuses the file ({e})")
            print("RELOAD ROUND TRIP FAILS" + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
            return 0 if mutate == "decimal" else (3 if mutate else 1)
        n, sm, sr, smaller, worst, cont = same_balls(orig, [Vb[i, j] for i in range(nd) for j in range(nd)] + Xb)
        print(f"   exact format ({st['balls']} real balls, {st['radii_unchanged']} radii unchanged by the loader): "
              f"midpoints identical {sm} of {n}; radii identical {sr}, smaller {smaller}; largest relative inflation "
              f"{worst:.3e}; all contained (arb's test): {cont}")
        ok = sm == n and sr == n and smaller == 0 and worst <= 1e-8 and cont
        old_ok = True
        if mutate is None:
            # the older formats, from V's balls (every radius > 0, as in a real B), with V's first row as X
            ref = orig[:nd * nd] + orig[:nd]
            n7 = int(ctx.prec * 0.302) + 10
            fmts = {"decimal (7a36683)": lambda a: [a.mid().str(n7, radius=False, more=True),
                                                   a.rad().str(25, radius=False, more=True)],
                    "arb strings (before 7a36683)": lambda a: a.str(80, radius=True)}
            for name, f in fmts.items():
                cell = lambda z: [f(z.real), f(z.imag)]  # noqa: E731
                d = dict(head, X=[cell(V[0, j]) for j in range(nd)],
                         B=[[cell(V[i, j]) for j in range(nd)] for i in range(nd)])
                with open(path, "w") as fh:
                    json.dump(d, fh)
                _, Vo, Xo = load_B(path)
                back = [Vo[i, j] for i in range(nd) for j in range(nd)] + Xo
                m2, _, _, smaller2, worst2, cont2 = same_balls(ref, back)
                print(f"   {name}: {m2} real balls reload, all contain the original: {cont2}; largest relative "
                      f"inflation {worst2:.3e}, radii smaller {smaller2}")
                old_ok &= cont2 and m2 == 2 * len(ref)
    finally:
        os.remove(path)
    if mutate is None:
        good = ok and old_ok
        print("RELOAD ROUND TRIP " + ("EXACT; OLDER FORMATS LOAD" if good else "FAILS"))
        return 0 if good else 1
    why = {"radbit": smaller > 0 and not cont, "midulp": sm < n and not cont, "decimal": False,
           "plain": cont and smaller == 0 and sr < n and 0 < worst <= 1e-8}[mutate]
    print(f"RELOAD ROUND TRIP {'PASSES' if ok else 'FAILS'}   [MUTATION {mutate}: failure expected"
          + ("" if why or ok else ", but not this one") + "]")
    return 0 if (not ok and why) else 3


def reload_check(path, mutate=None):
    """a stored B, loaded in its own format, written with save_B and reloaded: prints the stored format's inflation
    (against its radius strings, for decimals) and whether the exact copy gives back every loaded ball. Exit 0 if it
    does; --mutate=plain (the bare constructor) must make it fail: exit 0 if it does, 3 if not"""
    import tempfile
    ctx.prec = VI.PREC
    st = {}
    sb, V, X = load_B(path, st)
    nd = V.nrows()
    print(f"   {path}: format {st['format']}, {st['balls']} real balls"
          + (f", {st['radii_unchanged']} radii as stored, the others up to {st['max_rel_inflation']:.3e} larger "
             f"(relative)" if "radii_unchanged" in st else ""))
    fd, tmp = tempfile.mkstemp(suffix=".json", prefix="reload_check_")
    os.close(fd)
    try:
        save_B(tmp, {k: v for k, v in sb.items() if k not in ("X", "B", "balls")}, X, V, nd)
        _, Vb, Xb = load_B(tmp, plain=(mutate == "plain"))
    finally:
        os.remove(tmp)
    n, sm, sr, smaller, worst, cont = same_balls([V[i, j] for i in range(nd) for j in range(nd)] + X,
                                                 [Vb[i, j] for i in range(nd) for j in range(nd)] + Xb)
    ok = sm == n and sr == n
    print(f"   its exact copy: midpoints identical {sm} of {n}, radii identical {sr} (smaller {smaller}, largest "
          f"relative inflation {worst:.3e}), all contained: {cont}")
    print(f"EXACT COPY {'REPRODUCES' if ok else 'DOES NOT REPRODUCE'} THE LOADED B"
          + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
    if mutate:
        return 0 if (not ok and cont) else 3
    return 0 if ok else 1


def rho6a_ball(path):
    """a --json's rho_6a as an exact ball: its "rho6a_ball" (exact decimals, since #381), else its "rho6a" string
    parsed by arb (an outward decimal ball of 10 digits in older files). Returns (lo, hi, which)"""
    with open(path) as fh:
        d = json.load(fh)
    if "rho6a_ball" in d:
        m, r = (Fraction(s) for s in d["rho6a_ball"])
        return m - r, m + r, "rho6a_ball (exact)"
    (mm, me), (rm, re) = ball_me(arb(d["rho6a"]))
    m, r = frac((mm, me)), frac((rm, re))
    return m - r, m + r, f"rho6a string {d['rho6a']} (outward)"


def compare_rho6a(a_path, b_path):
    """does the rho_6a ball of b (a --load-B run) contain that of a (the in-memory run)? Exit 0 if it does, 1 if not.
    A 10-digit "rho6a" string is a decimal ball around the ball, which decides only disjointness: exit 1 if the two are
    disjoint, 2 if containment is not decided"""
    ctx.prec = POST_PREC
    (alo, ahi, aw), (blo, bhi, bw) = rho6a_ball(a_path), rho6a_ball(b_path)
    exact = "exact" in aw and "exact" in bw
    inside, apart = blo <= alo and ahi <= bhi, bhi < alo or ahi < blo
    ra, rb = (ahi - alo) / 2, (bhi - blo) / 2
    print(f"   a: {a_path}: {aw}")
    print(f"   b: {b_path}: {bw}")
    print(f"   radius b / a - 1 = {float(rb / ra - 1) if ra else float('inf'):.3e}; midpoint b - a = "
          f"{float((blo + bhi - alo - ahi) / 2):.3e}; upper end b - a = {float(bhi - ahi):.3e} (b's bound is "
          f"{'not ' if bhi < ahi else ''}on the safe side); equal balls: {(alo, ahi) == (blo, bhi)}")
    if exact or apart:
        print(f"b's rho_6a ball contains a's: {inside and not apart}"
              + ("" if exact else " (the decimal balls are disjoint)"))
        return 0 if inside and not apart else 1
    print("b's rho_6a ball contains a's: not decided (decimal balls that overlap)")
    return 2


def slow_fast(M, V, xia, w, mutate=None):
    """step 2 of the docstring: G = T_a B, and its u-columns split into G_slow (the slow rows p, c) and G_fast (the
    fast rows v), at the current ctx.prec (main uses POST_PREC). w enters only T's fast rows, so G_slow does not depend
    on it. V is backward()'s variational box (nd + 2 rows: the state, then w and A) or a reloaded B (nd rows); only its
    leading nd x nd block enters. Returns (G_slow, G_fast, ucols, slow_rows): ucols and slow_rows index the state
    [D_mu, S_mu, C_nu]"""
    odd, even = UM.harmonics(M)
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    xa = acb(arb(xia))
    I = acb(0, 1)
    T = acb_mat(nd, nd)
    for r, mu in enumerate(odd):
        sgn = -1 if mutate == "coords" else 1
        T[r, r] = 1 / xa
        T[no + r, no + r] = 1 / (xa * xa)
        T[no + r, r] = -(1 + sgn * I * mu * acb(w)) / xa
    for r in range(ne):
        T[2 * no + r, 2 * no + r] = acb(1)
    B = acb_mat([[V[i, j] for j in range(nd)] for i in range(nd)])
    if mutate == "Bscale":
        # the S rows of B (they enter only the fast rows v) times 5, as in #39's review (review_39/check_6a.py)
        for i in range(no, 2 * no):
            for j in range(nd):
                B[i, j] = 5 * B[i, j]
    G = T * B
    ucols = list(range(no, nd))
    if mutate == "partial":
        # only J_{D,+-1} = 0 assumed: psi_{D,mu}(xi1) with |mu| >= 3 is free and joins u
        ucols = [i for i, m in enumerate(odd) if abs(m) >= 3] + ucols
    slow_rows = list(range(no)) + list(range(2 * no, nd))
    fast_rows = list(range(no, 2 * no))
    Gs = acb_mat([[G[i, j] for j in ucols] for i in slow_rows])
    Gf = acb_mat([[G[i, j] for j in ucols] for i in fast_rows])
    return Gs, Gf, ucols, slow_rows


PRECOND_STEPS = 3       # the steps X <- I + E X of inv_precond


def inv_precond(G, mutate=None, rbits=None):
    """an enclosure of G'^-1 for every matrix G' in the square ball matrix G, preconditioned by an approximate inverse
    and bounded by a Neumann series (Krawczyk, Computing 4 (1969) 187-201; Rump, Acta Numerica 19 (2010) 287-449, section
    10, whose 10.1 shows why interval Gaussian elimination, the route of acb_mat.inv, overestimates):
    R = FLINT's floating-point inverse of mid(G), taken as a point matrix (any R is allowed: nothing rests on its
    accuracy), E = I - R G in ball arithmetic, and delta >= ||E||_inf from the upper bounds of E's row sums. If delta < 1,
    every G' in G is invertible, and X' = (R G')^-1 = I + E' X' has ||X' - I||_inf <= delta/(1 - delta) = eps, so X'
    lies in X_0 = I +- eps (each entry's real and imaginary parts) and in every X_(k+1) = I + E X_k. Then G'^-1 = X' R
    lies in X_k R. At the current ctx.prec. Returns (the enclosure, delta), or (None, delta) if delta < 1 is not proved
    (delta = +inf if FLINT finds mid(G) singular).
    rbits: R's mantissas cut to that many bits (inv_selftest's crude R, whose larger E makes the eps term matter).
    mutate, the controls of inv_selftest, which must fail on its planted inverse: dropE, the Neumann term dropped (G^-1
    taken as R); perturbR, one entry of R moved by 2^-20 of R's largest entry after delta is formed; noeps, X_0 = I (the
    tail's eps dropped)"""
    n = G.nrows()
    eye = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    try:
        R = G.mid().solve(eye, algorithm="approx").mid()
    except ZeroDivisionError:
        return None, arb(float("inf"))
    if rbits is not None:
        def cut(x):
            m, e = (int(v) for v in x.mid().man_exp())
            sh = max(0, abs(m).bit_length() - rbits)
            return arb(((abs(m) >> sh) * (1 if m >= 0 else -1), e + sh))
        R = acb_mat([[acb(cut(R[i, j].real), cut(R[i, j].imag)) for j in range(n)] for i in range(n)])
    E = eye - R * G
    sums = [sum((abs(E[i, j]).upper() for j in range(n)), arb(0)).upper() for i in range(n)]
    if not all(t.is_finite() for t in sums):            # max() over arbs would skip a NaN row
        return None, arb(float("inf"))
    delta = max(sums)
    if not bool(delta < 1):
        return None, delta
    if mutate == "dropE":
        return R, delta
    if mutate == "perturbR":
        big = max(max(abs(R[i, j].real).upper(), abs(R[i, j].imag).upper()) for i in range(n) for j in range(n))
        R[n // 2, n // 3] += acb(big * arb((1, -20)))
    eps = (delta / (1 - delta)).upper()
    X = eye if mutate == "noeps" else acb_mat([[(1 if i == j else 0) + acb(arb(0, eps), arb(0, eps))
                                                for j in range(n)] for i in range(n)])
    for _ in range(PRECOND_STEPS):
        X = eye + E * X
    return X * R, delta


def max_rad(A):
    """the largest radius of a ball matrix's entries (real or imaginary part)"""
    return max(VI.rad_of(A[i, j]) for i in range(A.nrows()) for j in range(A.ncols()))


def contains_exact(z, re, im):
    """does the complex ball z contain re + i im (Fractions)? Decided exactly from z's midpoints and radii"""
    for a, q in ((z.real, re), (z.imag, im)):
        m, r = (frac(t) for t in ball_me(a))
        if abs(q - m) > r:
            return False
    return True


def inv_selftest(mutate=None):
    """planted truth for inv_precond: a seeded 13 x 13 complex matrix A (G_slow's size at M = 5) with dyadic entries, so
    that it is a point matrix exactly, its first six rows scaled by 16 (as T scales the p rows by 1/xi_a) and its last
    row close to the one before (||A|| ||A^-1|| about 4e5). Its inverse is exact in rationals: fmpq_mat on the real form
    [[Re A, -Im A], [Im A, Re A]], whose inverse is [[Re, -Im], [Im, Re]] of A^-1. Case 1: G = A; the enclosure must
    contain A^-1. Case 2: G = A +- 2^-40 in every real and imaginary part; the enclosure must contain A^-1 and the exact
    inverses of four seeded vertices A + 2^-40 S (S of entries +-1 +- i). Case 3: G = A with R cut to 24 bits, so that the
    tail's eps matters; the enclosure must contain A^-1. In each, it must overlap acb_mat.inv's enclosure in every entry
    (both are valid); both radii are printed. --mutate=dropE, perturbR or noeps (inv_precond's controls): some
    true inverse must fall outside. Exit 0: as expected (a mutation caught); 1: the clean test fails; 3: a mutation is
    not caught"""
    import random
    from flint import fmpq, fmpq_mat
    rng = random.Random(413)
    ctx.prec = POST_PREC
    n = 13
    S = 2 ** 10

    def entry():
        return Fraction(rng.randint(-S, S), S), Fraction(rng.randint(-S, S), S)
    A = [[entry() for _ in range(n)] for _ in range(n)]
    for i in range(6):
        A[i] = [(16 * a, 16 * b) for a, b in A[i]]
    A[n - 1] = [(a + Fraction(rng.randint(-S, S), S * S), b + Fraction(rng.randint(-S, S), S * S)) for a, b in A[n - 2]]

    def exact_inv(P):
        q = lambda x: fmpq(x.numerator, x.denominator)  # noqa: E731
        big = [[None] * (2 * n) for _ in range(2 * n)]
        for i in range(n):
            for j in range(n):
                a, b = P[i][j]
                big[i][j], big[i][n + j], big[n + i][j], big[n + i][n + j] = q(a), q(-b), q(b), q(a)
        W = fmpq_mat(2 * n, 2 * n, [x for row in big for x in row]).inv()
        fr = lambda x: Fraction(int(x.p), int(x.q))  # noqa: E731
        return [[(fr(W[i, j]), fr(W[n + i, j])) for j in range(n)] for i in range(n)]

    def ball_mat(P, r):
        rr = arb(0) if r is None else arb(0, r)
        return acb_mat([[acb(arb(a.numerator) / a.denominator + rr, arb(b.numerator) / b.denominator + rr)
                         for a, b in row] for row in P])
    Ainv = exact_inv(A)
    norm = lambda P: max(sum(abs(float(a)) + abs(float(b)) for a, b in row) for row in P)  # noqa: E731
    print(f"   planted A: {n} x {n}, ||A|| ||A^-1|| (row sums of |Re| + |Im|) = {norm(A) * norm(Ainv):.3e}")
    r = Fraction(1, 1 << 40)
    signs = [[[(rng.choice((-1, 1)), rng.choice((-1, 1))) for _ in range(n)] for _ in range(n)] for _ in range(4)]
    vertices = [[[(a + sa * r, b + sb * r) for (a, b), (sa, sb) in zip(row, srow)] for row, srow in zip(A, s)]
                for s in signs]
    cases = [("point A", ball_mat(A, None), [("A^-1", Ainv)], None),
             ("A +- 2^-40", ball_mat(A, arb((1, -40))),
              [("A^-1", Ainv)] + [(f"vertex {k + 1}", exact_inv(V)) for k, V in enumerate(vertices)], None),
             ("point A, R of 24 bits", ball_mat(A, None), [("A^-1", Ainv)], 24)]
    ok = max_rad(cases[0][1]) == 0      # the point case is exact
    for name, G, truths, rbits in cases:
        X, delta = inv_precond(G, mutate, rbits)
        if X is None:
            print(f"   {name}: ||I - R G||_inf <= {float(delta):.3e} not below 1")
            ok = False
            continue
        old = G.inv()
        inside = {t: all(contains_exact(X[i, j], *Q[i][j]) for i in range(n) for j in range(n)) for t, Q in truths}
        old_in = all(contains_exact(old[i, j], *Ainv[i][j]) for i in range(n) for j in range(n))
        meet = all(bool(X[i, j].overlaps(old[i, j])) for i in range(n) for j in range(n))
        print(f"   {name}: ||I - R G||_inf <= {float(delta):.3e}; largest radius: preconditioned {max_rad(X):.3e}, "
              f"acb_mat.inv {max_rad(old):.3e}; the true inverses inside the preconditioned one: "
              + ", ".join(f"{t} {v}" for t, v in inside.items())
              + f"; A^-1 inside acb_mat.inv's: {old_in}; the two overlap in every entry: {meet}")
        ok &= all(inside.values()) and meet
    if mutate is None:
        print("PLANTED INVERSE " + ("CONTAINED" if ok else "NOT CONTAINED"))
        return 0 if ok else 1
    print(f"PLANTED INVERSE {'CONTAINED' if ok else 'NOT CONTAINED'}   [MUTATION {mutate}: failure expected]")
    return 0 if not ok else 3


def pilot_start(M, xi1, rho):
    """NOT rigorous: y+(xi1) at the hier.py zero in double precision (lateral_np), as a list of complex.
    la flint mode (the default): det_ivp's DOP853 on Python floats, the same bits on every platform; numpy mode: scipy's, whose
    bits depend on the OpenBLAS kernel and the numpy SIMD level (#1164)"""
    sys.path.insert(0, os.path.join(HERE, "..", "inner_stokes"))
    import lateral_np as LNP
    import inner_np
    x = np.array([float(v) for v in FPM.ZEROS[M]])
    Fh = inner_np.Fh_from(x, M)
    w = LNP.W0 * x[1]
    r0 = 0.085
    phi0 = 3 * np.pi / 8
    segs = [("ray", phi0, r0, rho), ("arc", rho, phi0, 0.0)]
    if xi1 > rho:
        segs.append(("real", rho, xi1))
    if la.MODE == "flint":
        import det_ivp
        c, s = det_ivp.cis(phi0)
        Y0, jt, err = LNP.series_data(Fh, w, M, complex(r0 * c, r0 * s))
        return [complex(*v) for v in det_ivp.path(M, w, Y0, segs, rtol=1e-13, atol=1e-16)]
    Y0, jt, err = LNP.series_data(Fh, w, M, r0 * np.exp(1j * phi0))
    return list(LNP.NP(M, w).path(Y0, segs, rtol=1e-13, atol=1e-16))


def pilot_state(M, xi1, rho, rad):
    """pilot_start inflated by rad"""
    return [acb(arb(v.real, rad), arb(v.imag, rad)) for v in pilot_start(M, xi1, rho)]


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if "centre-selftest" in opts:
        return 0 if centre_selftest() else 1
    if "reload-selftest" in opts:
        return reload_selftest(opts.get("mutate"))
    if "inv-selftest" in opts:
        return inv_selftest(opts.get("mutate"))
    if "compare-rho6a" in opts:
        return compare_rho6a(*opts["compare-rho6a"].split(","))
    if "reload-check" in opts:
        return reload_check(opts["reload-check"], opts.get("mutate"))
    M = int(opts.get("M", "3"))
    xia = opts.get("xia", "0.067")
    mutate = opts.get("mutate")
    rp, k = opts.get("rp", "0.1"), int(opts.get("k", "20"))
    ctx.prec = 320
    from decimal import Decimal
    Z = str(Decimal(xia) ** 2)
    pilot = "pilot" in opts
    if "x" in opts:
        # another centre (decimal strings), e.g. the point certificate's p^, which is closer to the zero than the stored
        # double-precision zero; lemma S and the flat estimate are then over that centre +- hbox
        FPM.ZEROS[M] = opts["x"].split(",")
    if pilot:
        xi1 = opts.get("xi1", "0.2")
        rho = float(opts.get("rho", "0.2"))
        y = pilot_state(M, float(xi1), rho, float(opts["pilot"]))
        box = opts.get("hbox", "1e-6")
        print(f"PILOT (not rigorous): B1 = double-precision y+({xi1}) at the hier.py zero (path: ray 3pi/8 to {rho}, "
              f"arc, real axis to {xi1}) inflated by {opts['pilot']}; lemma S and the flat estimate over x^ +- {box}")
        xs = FPM.ZEROS[M]
        hpar = box
    else:
        with open(opts["box"]) as fh:
            d = json.load(fh)
        assert int(d.get("M", M)) == M, "box file is for another M"
        y = [parse(p) for p in d["yX_xi1"]]
        xi1 = str(d.get("xi1", "0.3"))
        # the certificate's box: centre d["x"] or --x (never the stored zero) +- d["h"] in every parameter (the
        # axis-aligned hull of a tilted box is fine). Lemma S and the flat estimate are over x^ +- hbox (default 1e-6), x^
        # = FPM.ZEROS[M] (the stored zero, or --x), which must contain it.
        xs, why = box_centre(d, opts["x"].split(",") if "x" in opts else None)
        if xs is None:
            print(f"the box file's centre is refused: {why}")
            return 1
        hpar = d["h"]
        box = opts.get("hbox", "1e-6")
        ctx.prec = 320
        inside = all(bool(abs(arb(a) - arb(b)) + arb(hpar) <= arb(box)) for a, b in zip(xs, FPM.ZEROS[M]))
        print(f"box centre x = {','.join(xs)} (the file's {'x' if 'x' in d else 'p, given as --x'}); lemma centre x^ = "
              f"{','.join(FPM.ZEROS[M])}; half-width h = {hpar}")
        if not inside:
            print(f"the certificate's box is not inside x^ +- {box}: rerun with a larger --hbox")
            return 1
        if "check-centre" in opts:
            print("centre accepted")
            return 0
    S = L6SM.lemma_S_M(M, rp, k, box, verbose=False)
    R = L6SM.flat_estimate_M(S, Z, diag=False, verbose=False)
    if not (S["ok"] and R["ok"]):
        print("lemma S or the flat estimate failed")
        return 1
    lam, wts, comps = R["lam"], R["wts"], R["comps"]
    print(f"lemma S (M = {M}, rp = {rp}, k = {k}): contraction {float(S['lip'].upper()):.4f}; flat estimate on "
          f"0 < z <= Z = {Z}: Lambda = {float(lam.upper()):.4f}")
    ctx.prec = 320
    wf = arb(xs[1], arb(hpar)) if float(hpar) > 0 else arb(xs[1])
    w = FPM.W0() * wf
    A_box = arb(xs[0], arb(hpar)) if float(hpar) > 0 else arb(xs[0])
    ctx.prec = VI.PREC
    H = start_box(M, y, w, A_box, mutate)
    nd = len(y)
    print(f"start box at xi1 = {xi1} (y+ and sigma(y+)): radius {max(VI.rad_of(z) for z in H[:nd]):.2e}", flush=True)
    try:
        if "load-B" in opts:
            # the saved enclosure of a clean run with the same start box (the post-processing mutations reuse it)
            reload = {}
            sb, V, X = load_B(opts["load-B"], reload)
            assert sb["M"] == M and sb["xi1"] == xi1 and sb["xia"] == xia and mutate != "swap" and V.nrows() == nd
            # files saved since #1155 carry the order that made B: without it the output would go unlabeled, and an
            # LOHNER_ORDER that differs from it would label the output with an order that did not make B
            border = sb.get("lohner_order")
            if border is None:
                print("the saved B records no Lohner order (saved before #1155): refused; save it again with --save-B")
                return 1
            if "LOHNER_ORDER" in os.environ and lohner_order() != border:
                print(f"LOHNER_ORDER = {lohner_order()} differs from the order {border} that made the saved B: refused")
                return 1
            steps, sec = sb["steps"], 0.0
            print(f"loaded B ({reload['format']}): {reload['balls']} real balls"
                  + (f", {reload['radii_unchanged']} radii as stored, the others up to "
                     f"{reload['max_rel_inflation']:.2e} larger (relative)" if "radii_unchanged" in reload else ""))
        else:
            V, X, steps, sec = backward(M, H, xi1, xia, verbose="verbose" in opts)
            if "save-B" in opts:
                save_B(opts["save-B"], {"M": M, "xi1": xi1, "xia": xia, "lohner_order": lohner_order(), "steps": steps,
                                        "sec": sec}, X, V, nd)
                _, Vb, Xb = load_B(opts["save-B"])
                n, sm, sr, smaller, worst, cont = same_balls(
                    [V[i, j] for i in range(nd) for j in range(nd)] + list(X[:nd]),
                    [Vb[i, j] for i in range(nd) for j in range(nd)] + Xb)
                print(f"saved B reloads: {n} real balls, midpoints identical {sm}, radii identical {sr} (smaller "
                      f"{smaller}, largest relative inflation {worst:.2e}), all contain the computed ones: {cont}")
                if not cont:
                    print("the saved B does not reload to an enclosure of the computed one: refused")
                    return 1
    except VI.LohnerGuardError as e:                # a guard, not the failure that --mutate=swap expects
        print(f"a Lohner guard fired ({e}): lemma 6a NOT established"
              + (f"   [MUTATION {mutate}: not its expected failure]" if mutate else ""))
        return 2
    except RuntimeError as e:
        print(f"backward integration failed ({e}): lemma 6a NOT established"
              + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
        return 2 if not mutate else (0 if mutate == "swap" else 2)
    print(f"backward along the real axis {xi1} -> {xia}: {steps} steps, {sec:.0f} s; final state radius "
          f"{max(VI.rad_of(z) for z in X[:nd]):.2e}; max radius of B "
          f"{max(VI.rad_of(V[i, j]) for i in range(nd) for j in range(nd)):.2e}", flush=True)
    ctx.prec = POST_PREC
    odd, even = UM.harmonics(M)
    no = len(odd)
    Gs, Gf, _, _ = slow_fast(M, V, xia, w, mutate)
    if Gs.nrows() != Gs.ncols():
        print(f"G_slow is {Gs.nrows()} x {Gs.ncols()}: not square, beta is not determined by the slow data; lemma 6a "
              f"NOT established" + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
        return 0 if mutate == "partial" else 2
    # G_slow^-1 by preconditioning (inv_precond). acb_mat.inv's enclosure, the one used before #413, stays as a check:
    # both are valid, so they must overlap in every entry
    Gsi, delta = inv_precond(Gs)
    try:
        Gso = Gs.inv()
    except ZeroDivisionError:
        Gso = None
    if Gsi is None and Gso is None:
        print(f"G_slow: invertibility not proved (||I - R G_slow||_inf <= {float(delta):.3e}, and acb_mat.inv fails); "
              f"lemma 6a NOT established")
        return 2
    how = "precond" if Gsi is not None else "acb_mat.inv"
    if Gsi is None:
        print(f"G_slow^-1: ||I - R G_slow||_inf <= {float(delta):.3e} is not below 1; acb_mat.inv's enclosure is used")
        Gsi = Gso
    meet = None if Gso is None else all(bool(Gsi[i, j].overlaps(Gso[i, j]))
                                        for i in range(Gs.nrows()) for j in range(Gs.ncols()))
    rad_new, rad_old = max_rad(Gsi), (max_rad(Gso) if Gso is not None else None)
    print(f"G_slow^-1 ({how}): ||I - R G_slow||_inf <= {float(delta):.3e}; largest radius {rad_new:.3e}, against "
          + (f"{rad_old:.3e} for acb_mat.inv; the two overlap in every entry: {meet}" if Gso is not None
             else "acb_mat.inv: fails"))
    if meet is False:
        print("the two enclosures of G_slow^-1 are disjoint in an entry, so one of them is wrong: lemma 6a NOT established")
        return 1
    Hm = Gf * Gsi
    # weight exponents of the slow rows: p -> k, c -> k + 1; weights of the flat estimate
    cidx = {cp: i for i, cp in enumerate(comps)}
    slow_comps = [("p", m) for m in odd] + [("c", n) for n in even]
    kj = [k if t == "p" else k + 1 for (t, _) in slow_comps]
    ws = [wts[cidx[cp]] for cp in slow_comps]
    wv = [wts[cidx[("v", m)]] for m in odd]
    Za = arb(Z)
    rowv = []
    for r in range(no):
        acc = arb(0)
        for j in range(len(slow_comps)):
            acc = acc + abs(Hm[r, j]) * Za ** (kj[j] - k) / arb(ws[j])
        rowv.append(arb(wv[r]) * acc)
    rho6a = lam / (1 - lam) * arb(max(x.upper() for x in rowv))
    hmax = max(float(abs(Hm[r, j]).upper()) for r in range(no) for j in range(len(slow_comps)))
    gsi = max(float(abs(Gsi[i, j]).upper()) for i in range(Gsi.nrows()) for j in range(Gsi.ncols()))
    ok = bool(rho6a < 1)
    print(f"|H| = |G_fast G_slow^-1| entries <= {hmax:.2e}; G_slow^-1 entries <= {gsi:.2e}")
    print(f"rho_6a = {float(rho6a.upper()):.3e} < 1: {ok}  => all J_D,mu({xi1}) = 0 implies psi = 0 (whole jump): {ok}"
          + (f"   [MUTATION {mutate}]" if mutate else "") + ("   [PILOT: not rigorous]" if pilot else ""))
    # rho_6a with all its digits (arb's outward decimal ball), and exactly (enc_arb), so that two runs' balls can be
    # compared (--compare-rho6a)
    out = {"M": M, "xi1": xi1, "xia": xia, "Z": Z, "box": box, "pilot": opts.get("pilot"), "Lambda": lam.str(10),
           "x_box": list(xs), "lohner_order": border if "load-B" in opts else lohner_order(),
           "rho6a": rho6a.str(int(ctx.prec * 0.302) + 10, radius=True, more=True), "rho6a_ball": enc_arb(rho6a),
           "ok": ok, "steps": steps, "sec": sec, "H_max": hmax, "Gslow_inv_max": gsi, "Gslow_inv": how,
           "precond_delta": float(delta), "Gslow_inv_rad": rad_new, "Gslow_inv_rad_acb_mat_inv": rad_old,
           "Gslow_inv_overlap": meet, "mutate": mutate}
    if "load-B" in opts:
        out["B_reload"] = reload
    if "json" in opts:
        if "x" in opts:                             # the centre of a run at another zero (review of #1079, finding 20)
            out["x"] = list(FPM.ZEROS[M])
        with open(opts["json"], "w") as fh:
            json.dump(out, fh, indent=1)
    if mutate in ("swap", "Bscale"):
        return 0 if not ok else 3
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
