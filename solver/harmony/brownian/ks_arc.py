"""Continuation of a Keller-Segel profile (alpha = 2 of SC02 (97)) past the end of ks_continue.py's table, in u = ln z.

ks_continue.py steps D and solves (A, z) at fixed D from a linear predictor in (ln z, A). Profile 2's z rises without bound
as D approaches 10 (A -> 2, the singular solution S = 2/x^2, which solves the equation at alpha = 2 for every D), so the
Newton step at fixed D has no root to land on (it runs z up until the Jacobian is singular at working precision, a NaN
reaches sp_bvp2.integrate, and `min()` of an empty list raises). Here u = ln z is the parameter and (A, D) the unknowns:

    python3 ks_arc.py grid PROFILE KS_CONTINUATION.csv U1 U2 DU OUT.jsonl     grid in u from the table's last row (U1 is
                                                                              ignored; a non-empty OUT resumes from its last rows)
    python3 ks_arc.py atD  GRID.jsonl OUT.jsonl D [D ...]                     rows at the given D: (A, ln z) at fixed D, started
                                                                              from the grid (interpolated); D@U0[@BITS] starts at
                                                                              u = U0, past the grid's end, at the pair BITS/next
    python3 ks_arc.py csv  ATD.jsonl OUT.csv                                  data/ks_continuation.csv's columns

Precision ladder: a row is solved at two precisions p1 < p2 (bits) of LADDER. `grid` uses the outer radius X(p) =
ceil(sqrt(2 p ln 2 + 4) + 0.5), so that the e^{-(X^2 - xm^2)/2} damping of the inward start data's error is below 2^-p
(xm = 2); `atD` starts at ks_continue.py's pair (110 bits with X 13, 150 bits with X 14) and moves up the ladder with X(p) when
the two disagree in more than 1e-12 or Newton misses its residual test. The error of the matching grows with z because the
profile approaches the singular solution, so the agreement of a fixed pair falls with z (110/150 bits: 2e-23 at z 1.4e4, 4e-18
at 3e6, 2e-15 at 6e7, 2e-12 at 1e9). Each row records its pair. rel_diff is |z_p1 - z_p2| / z_p2 (D in the grid): an agreement of two numerical solves, not an enclosure.
"""
import sys, json, time, csv, math
import flint
from flint import arb
import sp_bvp2 as B

LADDER = [110, 150, 220, 300, 420, 560, 760]


COMPAT = False      # atD: X = 13 at 110 bits and 14 at 150 bits, as ks_continue.py, while that pair serves


def Xof(p):
    if COMPAT and p in (110, 150):
        return {110: '13', 150: '14'}[p]
    return str(int(math.ceil(math.sqrt(2*p*math.log(2) + 4) + 0.5)))


def F2(prec, z, A, D):
    P = B.Prob(D, Xof(prec), '2', 26)
    return P.F(z, A, arb(2))


def newton(f, a, b, prec, itmax=40):
    """solve2 plus a residual check; returns (a, b, ok, resid)."""
    tol = arb(2)**(-prec + 20)
    h = arb(2)**(-prec//2)
    try:
        a, b, it = B.solve2(f, a, b, h, itmax=itmax, tol=tol)
        f1, f2 = f(a, b)
    except (ValueError, ZeroDivisionError, ArithmeticError):
        return a, b, False, None
    res = max(abs(f1), abs(f2))
    ok = it < itmax - 1 and res < arb(2)**(-prec//2)
    return a, b, ok, res


def solve_AD(prec, u, A0, D0):
    """Unknowns (A, D) at z = e^u."""
    flint.ctx.prec = prec
    z = arb(u).exp()
    return newton(lambda A, D: F2(prec, z, A, D), arb(A0), arb(D0), prec)


def solve_Au(prec, D, A0, u0):
    """Unknowns (A, u = ln z) at fixed D."""
    flint.ctx.prec = prec
    D = arb(D)
    return newton(lambda A, u: F2(prec, u.exp(), A, D), arb(A0), arb(u0), prec)


def s(v, d=30):
    return v.str(d, radius=False)


def grid(prof, zacsv, U1, U2, DU, out):
    rows = [r for r in csv.DictReader(open(zacsv)) if r['profile'] == prof and r['A']]
    flint.ctx.prec = 200
    hist = [(arb(r['D']), arb(r['z']).log(), arb(r['A'])) for r in rows[-2:]]   # (D, u, A) of the stored 150-bit rows
    pair = 0
    try:                                  # resume from the output's last two rows
        recs = [json.loads(line) for line in open(out)]
        if len(recs) >= 2:
            hist = [(arb(r['D']), arb(r['u']), arb(r['A'])) for r in recs[-2:]]
            pair = LADDER.index(recs[-1]['precs'][0])
    except FileNotFoundError:
        pass
    u, du, U2 = float(hist[-1][1].str(20, radius=False)), float(DU), float(U2)   # U1 is ignored: the last row
    while u < U2 - 1e-9:
        t = time.time()
        un = round(u + du, 6)
        flint.ctx.prec = 200
        (D1, u1, A1), (D2, u2, A2) = hist[-2], hist[-1]
        w = (arb(un) - u2)/(u2 - u1)
        Dg, Ag = D2 + (D2 - D1)*w, A2 + (A2 - A1)*w
        p1, p2 = LADDER[pair], LADDER[pair + 1]
        r1 = solve_AD(p1, un, Ag, Dg)
        r2 = solve_AD(p2, un, r1[0], r1[1]) if r1[2] else r1
        if not (r1[2] and r2[2]) and pair + 2 < len(LADDER):        # Newton's floor is above its test: more bits first
            pair += 1
            print('  Newton failed at u = %g (%d/%d bits): next pair %d/%d' % (un, p1, p2, LADDER[pair], LADDER[pair + 1]), flush=True)
            continue
        if not (r1[2] and r2[2]):
            du /= 2
            print('  Newton failed at u = %g (%d/%d bits), du -> %g' % (un, p1, p2, du), flush=True)
            if du < 1e-4:
                sys.exit('step collapsed')
            continue
        flint.ctx.prec = 600
        dD = abs(r1[1] - r2[1])/r2[1]
        dA = abs(r1[0] - r2[0])/r2[0]
        if dD > arb('1e-12') and pair + 2 < len(LADDER):
            pair += 1
            print('  agreement %s at u = %g: next pair %d/%d' % (dD.str(3, radius=False), un, LADDER[pair], LADDER[pair + 1]), flush=True)
            continue
        flint.ctx.prec = 200
        D_, A_ = arb(s(r2[1], 40)), arb(s(r2[0], 40))
        rec = dict(profile=prof, u=un, z=s(arb(un).exp(), 12), D=s(r2[1], 40), A=s(r2[0], 40), precs=[p1, p2], X=[Xof(p1), Xof(p2)],
                   rel_diff_D=dD.str(3, radius=False), rel_diff_A=dA.str(3, radius=False), secs=round(time.time() - t, 1),
                   dDdu=s((D_ - D2)/(arb(un) - u2), 8))
        print(json.dumps(rec), flush=True)
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
        hist.append((D_, arb(un), A_))
        u = un


def load_grid(path):
    g = []
    for line in open(path):
        r = json.loads(line)
        g.append((float(r['u']), float(arb(r['D'])), float(arb(r['A']))))
    return g


def guess_at(g, D):
    """u and A at D from the grid: the two grid points bracketing D, linear in (D, u, A), extrapolated past the end."""
    for i in range(len(g) - 1):
        if g[i][1] <= D <= g[i + 1][1]:
            break
    else:
        i = len(g) - 2
    (u1, D1, A1), (u2, D2, A2) = g[i], g[i + 1]
    t = (D - D1)/(D2 - D1)
    return u1 + t*(u2 - u1), A1 + t*(A2 - A1)


def atD(gridfile, out, Ds):
    global COMPAT
    g = load_grid(gridfile)
    for Dstr in Ds:
        t = time.time()
        if '@' in Dstr:          # D@u0: start at u0 (past the grid's end), A from ln(2 - A) linear in u on the last two grid rows
            Dstr, u0, *pp = Dstr.split('@')           # D@u0[@bits of the lower precision]
            u0 = float(u0)
            start_bits = int(pp[0]) if pp else LADDER[0]
            flint.ctx.prec = 200
            rr = [json.loads(line) for line in open(gridfile)][-2:]
            (ua, la_), (ub, lb_) = [(float(r['u']), float((2 - arb(r['A'])).log())) for r in rr]
            A0 = arb(2) - (arb(lb_ + (lb_ - la_)*(u0 - ub)/(ub - ua))).exp()
        else:
            u0, A0 = guess_at(g, float(Dstr))
            start_bits = LADDER[0]
        pair = 0
        # start at the pair the grid ended on at this u
        for k, (uu, _, _) in enumerate(g):
            pass
        recs = [json.loads(line) for line in open(gridfile)]
        i = min(range(len(g)), key=lambda i: abs(g[i][0] - u0))
        p1, p2 = start_bits, LADDER[LADDER.index(start_bits) + 1]
        COMPAT = start_bits == LADDER[0]
        while True:
            flint.ctx.prec = 200
            r1 = solve_Au(p1, Dstr, A0, u0)
            r2 = solve_Au(p2, Dstr, r1[0], r1[1]) if r1[2] else r1
            if not (r1[2] and r2[2]) and p2 != LADDER[-1]:       # Newton's floor is above its test: more bits
                k = LADDER.index(p2)
                p1, p2 = LADDER[k], LADDER[k + 1]
                COMPAT = False
                continue
            if not (r1[2] and r2[2]):
                sys.exit('Newton failed at D = %s (%d/%d bits)' % (Dstr, p1, p2))
            flint.ctx.prec = 600
            z1, z2 = r1[1].exp(), r2[1].exp()
            rel = abs(z1 - z2)/z2
            if rel > arb('1e-12') and p2 != LADDER[-1]:
                k = LADDER.index(p2)
                p1, p2 = LADDER[k], LADDER[k + 1]
                COMPAT = False
                continue
            break
        flint.ctx.prec = 600
        rec = dict(profile='2', D=Dstr, z=s(z2, 25), A=s(r2[0], 15), rel_diff_p1_p2=rel.str(3, radius=False), precs=[p1, p2],
                   X=[Xof(p1), Xof(p2)], u=s(r2[1], 20), A_full=s(r2[0], 30), secs=round(time.time() - t, 1))
        print(json.dumps(rec), flush=True)
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
        # the solved point joins the guess table so the next D starts from it
        g.append((float(r2[1]), float(Dstr), float(r2[0])))
        g.sort(key=lambda r: r[0])


def to_csv(atdfile, out):
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['profile', 'D', 'z', 'A', 'rel_diff_110_150'])
        flint.ctx.prec = 200
        rows = sorted((json.loads(line) for line in open(atdfile)), key=lambda r: float(r['D']))
        for r in rows:          # A with 30 digits: A - 2 is below 1e-15 for D >= 9.97
            w.writerow([r['profile'], r['D'], r['z'], s(arb(r["A_full"]), 30), r["rel_diff_p1_p2"]])
    print('wrote', out)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'grid':
        grid(*sys.argv[2:8])
    elif cmd == 'atD':
        atD(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif cmd == 'csv':
        to_csv(sys.argv[2], sys.argv[3])
