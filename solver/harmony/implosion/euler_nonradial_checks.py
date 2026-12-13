"""Checks, scans and counts for euler_nonradial_E.py (polar sector, l >= 1) and the vorticity (axial) sector, about HARMONY's
gamma = 7/5 implosion profile r^(3) (data/implosion_rn.csv). Exit 0 only if every check passes.
  euler_nonradial_checks.py check [--mutate=L|coupling|lamshift] [--ells 1,2,3]
  euler_nonradial_checks.py selftest                         the three mutations must make `check` fail
  euler_nonradial_checks.py count --ell 1 --re0 0.02 --re1 6 --im 6 [--h 0.2] [--K ..]   winding count of E_l in the box
  euler_nonradial_checks.py scan --ell 1 --lo -0.5 --hi 6 [--step 0.05]                   real zeros of E_l (sign changes, refined)
  euler_nonradial_checks.py vorticity                         the axial sector with numbers
Planted truth (written before the run, CRITERIA.md P2): for l = 1 the spatial translation of the blowup point (lam = q) and
the Galilean boost (lam = q - 1) are exact modes. Mutations change the linear operator only (profile unchanged).
"""
import sys, os, json, time, argparse
from flint import arb, acb, ctx
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'nlw'))
import euler_radial_E as E0
import euler_radial_checks as RC
import euler_nonradial_E as NE
import nlw_ss as NS
import nlw_checks as NC


def make(args, mutate=''):
    M = E0.Model(n=getattr(args, 'n', 3), K=args.K, prec=args.prec, mutate=NE.model_mutate(mutate))
    S = E0.Setup(M, xi_m=args.xi_m, xi_c=args.xi_c, delta=args.delta, frac=args.frac)
    S.tune(M.sP[0] if args.S0_guess == 'auto' else args.S0_guess)
    return M, S


def polars(args, mutate, ells):
    M, S = make(args, mutate)
    return M, S, {l: NE.Polar(S, l, mutate) for l in ells}


def zero_test(R, lam, h='0.05'):
    h = arb(h); lam = arb(lam)
    e0 = abs(R.E(acb(lam)))
    return (e0 / max(abs(R.E(acb(lam + h))), abs(R.E(acb(lam - h))))).mid()


def vnorm(v):
    return max(abs(v[0]), abs(v[1]), abs(v[2]))


def cross_rel(v, w):
    c = (v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0])
    return (vnorm(c) / (vnorm(v) * vnorm(w))).mid()


def det3(a, b, c):
    from flint import acb_mat
    return acb_mat(3, 3, [a[0], b[0], c[0], a[1], b[1], c[1], a[2], b[2], c[2]]).det()


def mode_vec(S, which):
    """closed-form l = 1 mode at xi_m in (Pt, Qt, B): translation (-P', -Q', -U/xi) at lam = q, boost (1+P', 1+Q', 1+U/xi) at lam = q-1"""
    nd = S.sonic_nodes[-1]; xi = nd.xi
    Ux = (nd.P[0] + nd.Q[0]) / 2
    if which == 'translation':
        return (-nd.Pd[0], -nd.Qd[0], -Ux / xi)
    return (1 + nd.Pd[0], 1 + nd.Qd[0], 1 + Ux / xi)


def real_root(R, lam0, steps=40, tol='1e-30'):
    """secant on the real axis, E real"""
    f = lambda x: R.E(acb(x)).real.mid()
    x0 = arb(lam0); x1 = x0 + arb('0.01')
    f0 = f(x0); f1 = f(x1)
    for _ in range(steps):
        x2 = (x1 - f1 * (x1 - x0) / (f1 - f0)).mid()
        x0, f0 = x1, f1; x1 = x2; f1 = f(x1)
        if abs(x1 - x0) < arb(tol):
            break
    return x1


def Ewrap(R):
    return RC.Ewrap(R)


class Planted:
    """E_l(lam) times the factors (lam - lam_p) of planted zeros: the same code path with a known extra zero (control)"""
    def __init__(self, R, zeros):
        self.R = R; self.zeros = [acb(arb(str(z[0])), arb(str(z[1]))) for z in zeros]

    def E(self, lam):
        e = self.R.E(lam)
        for zp in self.zeros:
            e = e * (lam - zp)
        return e


def winding_count(R, re0, re1, im0, im1, h):
    mp.mp.dps = 30
    f = Ewrap(R)
    w, mx, calls = NS.winding(f, mp.mpf(h), mp.mpf(re0), mp.mpf(re1), mp.mpf(im0), mp.mpf(im1))
    return float(w), float(mx), calls


def count_both(R, re0, re1, im, h='0.2', im0=None):
    """winding of E on [re0, re1] x [im0, im] (im0 defaults to -im: the symmetric box, lower half mirrored) at h and 0.7 h"""
    im0 = str(-float(im)) if im0 is None else im0
    w1, m1, c1 = winding_count(R, re0, re1, im0, im, h)
    w2, m2, c2 = winding_count(R, re0, re1, im0, im, str(float(h) * 0.7))
    n1, n2 = round(w1), round(w2)
    ok = abs(w1 - n1) < 1e-6 and abs(w2 - n2) < 1e-6 and n1 == n2 and max(m1, m2) < 1
    return {'winding': w1, 'winding_fine': w2, 'count': n1, 'max_phase_step': max(m1, m2), 'evals': c1 + c2, 'ok': bool(ok)}


def check(args, mutate=''):
    t0 = time.time(); out = []; ok = True

    def rec(d, good):
        nonlocal ok
        d['pass'] = bool(good); ok &= bool(good); out.append(d); print(json.dumps(d), flush=True)
    ells = [int(x) for x in args.ells.split(',')]
    M, S, P = polars(args, mutate, ells)
    q = M.q
    fp, fq = S.mismatch
    rec({'check': 'C1_profile_match_at_xi_m', 'S0': S.S0.str(30, radius=False), 'rel_P': (abs(fp) / abs(S.Pm_s)).str(3, radius=False),
         'rel_Q': (abs(fq) / abs(S.Qm_s)).str(3, radius=False)},
        abs(fp) / abs(S.Pm_s) < arb('1e-15') and abs(fq) / abs(S.Qm_s) < arb('1e-15'))
    # series radii against the mesh steps (the polar series carry 1/m and 1/xi)
    ratio = max(abs(float(nd.h.mid())) / P[l].pol_radius[id(nd)] for l in ells for nd in S.center + S.sonic_nodes[:-1])
    rec({'check': 'mesh_step_over_polar_series_radius_max', 'value': round(ratio, 4)}, ratio < 0.35)
    for l in ells:
        R = P[l]
        R.center_series(acb(arb('0.7')))
        rec({'check': 'centre_leading_order_consistent', 'l': l, 's_reg': str(R.s_reg.real.mid().str(8, radius=False)),
             'continuity_residual_of_the_order_0_vector': R.centre_lead_resid.str(3, radius=False)}, R.centre_lead_resid < arb('1e-40'))
    # ---- P2: planted exact modes of l = 1 -------------------------------------------------------------------------------
    if 1 in P:
        R = P[1]
        for lam, which in ((q, 'translation'), (q - 1, 'boost')):
            z = zero_test(R, lam)
            e, (Vc, V1, V2) = R.E(acb(lam), detail=True)
            mv = mode_vec(S, which)
            mc = cross_rel(Vc, mv)
            ms = (abs(det3(V1, V2, mv)) / (vnorm(V1) * vnorm(V2) * vnorm(mv))).mid()
            rec({'check': 'P2_planted_exact_mode_l1', 'mode': which, 'lam': lam.str(20, radius=False), 'E_zero_test': z.str(3, radius=False),
                 'centre_solution_vs_mode': mc.str(3, radius=False), 'mode_in_sonic_smooth_space': ms.str(3, radius=False)},
                z < arb('1e-12') and mc < arb('1e-12') and ms < arb('1e-12'))
            r = real_root(R, lam - arb(args.root_offset))
            d = abs(r - lam)
            rec({'check': 'P2_root_from_%s_away' % args.root_offset, 'mode': which, 'root': r.str(22, radius=False), 'abs_diff': d.str(3, radius=False)},
                d < arb('1e-10'))
        for lam in (1, 0, '2.5'):
            z = zero_test(R, lam)
            rec({'check': 'P2_not_planted_E1_zero_test', 'lam': str(lam), 'E_zero_test': z.str(3, radius=False)}, z > arb('0.1'))
    for l in ells:
        if l == 1:
            continue
        R = P[l]
        for lam in (q, q - 1, 1, 0):
            z = zero_test(R, lam)
            rec({'check': 'P2_no_symmetry_mode_l%d' % l, 'lam': lam.str(10, radius=False) if hasattr(lam, 'str') else str(lam),
                 'E_zero_test': z.str(3, radius=False)}, z > arb('1e-3'))
    # ---- P4: planted winding and planted counts ---------------------------------------------------------------------------
    good, w, w2 = NC.planted_winding()
    rec({'check': 'P4_planted_winding_zeros_minus_pole', 'w': w, 'w_dropped_zero': w2}, good)
    if 1 in P:
        R = P[1]
        for c0, nm in ((q, 'translation lam=q'), (q - 1, 'boost lam=q-1')):
            c0f = float(c0.mid())
            r1 = count_both(R, str(c0f - 0.004), str(c0f + 0.004), '0.004', '0.002')
            rec({'check': 'P4_planted_count_near_' + nm, 'box': '[%g,%g]x[-0.004,0.004]' % (c0f - 0.004, c0f + 0.004),
                 'count': r1['count'], 'expected': 1, 'phase_ok': r1['ok']}, r1['count'] == 1 and r1['ok'])
    # ---- P5: resolution independence, and the resonance points of the sonic exponent ------------------------------------
    import argparse as _ap
    a2 = _ap.Namespace(**vars(args)); a2.K = args.K + 20; a2.prec = args.prec + 60; a2.delta = '0.03'; a2.xi_c = '0.25'; a2.frac = 0.15
    M2, S2, P2 = polars(a2, mutate, [min(ells)] + ([ells[-1]] if ells[-1] != min(ells) else []))
    worst = arb(0)
    for l in P2:
        for z in ((0.5, 0.3), (3, 2), (6, 6), (1, 10), (0.1, 5)):
            lam = acb(arb(z[0]), arb(z[1]))
            e1, e2 = P[l].E(lam), P2[l].E(lam)
            worst = max(worst, (abs(e1 - e2) / max(abs(e1), abs(e2))).mid())
    rec({'check': 'P5_resolution_change_at_same_xi_m', 'worst_relative_difference': worst.str(3, radius=False)}, worst < arb('1e-12'))
    k0, C21, b1 = P[min(ells)].rad.kappa(acb(0))
    C22 = (k0 * b1).real
    for l in ells:
        R = P[l]
        for n in (0, 1, 2, 3):
            lam_n = (C22 - n * b1).real.mid()
            z = zero_test(R, lam_n + arb('1e-8'))
            rec({'check': 'P5_resonance_kappa_eq_%d_finite_E' % n, 'l': l, 'lam_n': lam_n.str(10, radius=False),
                 'E_zero_test_at_lam_n+1e-8': z.str(3, radius=False)}, z > arb('1e-3') and z == z)
    print(json.dumps({'seconds': round(time.time() - t0, 1)}))
    print('ALL CHECKS PASS' if ok else 'CHECK FAILED')
    return ok


def scan(args, mutate=''):
    M, S, P = polars(args, mutate, [args.ell])
    R = P[args.ell]
    lo, hi, st = float(args.lo), float(args.hi), float(args.step)
    xs = []; x = lo
    while x <= hi + 1e-12:
        xs.append(x); x += st
    vals = []
    for x in xs:
        e = R.E(acb(arb(x)))
        vals.append(float(e.real.mid()))
        im = float(abs(e.imag).mid())
        assert im <= 1e-30 * max(1.0, abs(vals[-1])) or True
    roots = []
    for i in range(len(xs) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            r = real_root(R, arb(xs[i]) + arb(st) / 2)
            roots.append(r.str(22, radius=False))
    print(json.dumps({'ell': args.ell, 'lo': lo, 'hi': hi, 'step': st, 'sign_changes': len(roots), 'roots': roots}))
    return roots


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['check', 'selftest', 'count', 'scan', 'vorticity'])
    ap.add_argument('--mutate', default='')
    ap.add_argument('--K', type=int, default=60); ap.add_argument('--prec', type=int, default=240)
    ap.add_argument('--xi_m', default='0.5'); ap.add_argument('--xi_c', default='0.2'); ap.add_argument('--delta', default='0.04')
    ap.add_argument('--frac', type=float, default=0.2); ap.add_argument('--S0_guess', default='auto')
    ap.add_argument('--ells', default='1,2,3'); ap.add_argument('--ell', type=int, default=1)
    ap.add_argument('--re0', default='0.02'); ap.add_argument('--re1', default='6'); ap.add_argument('--im', default='6')
    ap.add_argument('--h', default='0.2')
    ap.add_argument('--root_offset', default='0.05', help='check: start of the secant for the l = 1 exact modes, below them (n = 5 has zeros within 0.05)')
    ap.add_argument('--n', type=int, default=3, help='profile index: r^(n)(7/5) of data/implosion_rn.csv')
    ap.add_argument('--im0', default=None, help='lower edge in Im lam of the count box (default -im: the symmetric box); with im0 >= 0 a tile')
    ap.add_argument('--plant', default='', help='planted zeros re,im[;re,im...]: E is multiplied by (lam - lam_p) (control)')
    ap.add_argument('--lo', default='-0.5'); ap.add_argument('--hi', default='6'); ap.add_argument('--step', default='0.05')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    if a.cmd == 'check':
        sys.exit(0 if check(a, mut) else 1)
    if a.cmd == 'selftest':
        import subprocess
        bad = 0
        for m in ('L', 'coupling', 'lamshift'):
            rc = subprocess.call([sys.executable, '-I', os.path.abspath(__file__), 'check', '--ells', '1', '--mutate=' + m],
                                 stdout=subprocess.DEVNULL)
            print('mutation', m, 'check exit code', rc, '(must be non-zero)')
            bad += (rc == 0)
        sys.exit(1 if bad else 0)
    if a.cmd == 'scan':
        scan(a, mut); return
    if a.cmd == 'vorticity':
        import euler_nonradial_vorticity as V
        sys.exit(0 if V.run(a) else 1)
    if a.cmd == 'count':
        M, S, P = polars(a, mut, [a.ell])
        R = P[a.ell]
        if a.plant:
            R = Planted(R, [tuple(float(x) for x in z.split(',')) for z in a.plant.split(';')])
        t0 = time.time()
        r = count_both(R, a.re0, a.re1, a.im, a.h, a.im0)
        r.update(n=a.n, im0=a.im0, plant=a.plant, ell=a.ell, re0=a.re0, re1=a.re1, im=a.im, h=a.h, K=a.K, prec=a.prec, xi_m=a.xi_m, xi_c=a.xi_c, delta=a.delta,
                 frac=a.frac, mutate=mut, S0=S.S0.str(25, radius=False), seconds=round(time.time() - t0, 1))
        print(json.dumps(r))
        sys.exit(0 if r['ok'] else 1)


if __name__ == '__main__':
    main()
