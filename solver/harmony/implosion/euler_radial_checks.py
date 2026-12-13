"""Checks and counts for euler_radial_E.py: the radial sector of the linearised self-similar Euler equations about
HARMONY's gamma = 7/5 implosion profile r^(3) (data/implosion_rn.csv). Exit 0 only if every check passes.
  euler_radial_checks.py check [--mutate=coupling|lamshift|sign] [--K 60 --xi_m 0.5 ...]
  euler_radial_checks.py selftest                       the mutations must make `check` fail
  euler_radial_checks.py count --re0 0.02 --re1 6 --im 6 [--h 0.2] [--K ..]   winding count of E in the box
Mutations change the linear operator only (profile unchanged): coupling scales al (P Pt - Q Qt)/xi by 1.05; sign flips its
sign; lamshift replaces q-1 by q-1+0.01 in the linear operator.
Checks: C1 profile matched at xi_m (centre-regular profile with tuned S(0) against the sonic profile),
C2 zero tests at lam = 1 and 0 and a non-eigenvalue, C3 the centre solution and the sonic solution are proportional to
the closed-form modes, C4 planted winding and the planted counts near lam = 1 and 0, C5 a second resolution at the same
xi_m gives the same E, plus kappa(0) = the saddle ratio of shoot_mp (an independent computation).
--n picks the profile r^(n)(7/5) of data/implosion_rn.csv (default 3).
"""
import sys, os, json, time, argparse
from flint import arb, acb, ctx
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'nlw'))
import euler_radial_E as E
import nlw_ss as NS
import nlw_checks as NC


def make(args, mutate=''):
    M = E.Model(n=getattr(args, 'n', 3), K=args.K, prec=args.prec, mutate=mutate)
    S = E.Setup(M, xi_m=args.xi_m, xi_c=args.xi_c, delta=args.delta, frac=args.frac)
    g = args.S0_guess
    S.tune(M.sP[0] if g == 'auto' else g)
    return M, S, E.Radial(S)


def zero_test(R, lam, h='0.05'):
    h = arb(h); lam = arb(lam)
    e0 = abs(R.E(acb(lam)))
    return (e0 / max(abs(R.E(acb(lam + h))), abs(R.E(acb(lam - h))))).mid()


def exact_vec(S, lam):
    M = S.M; q = M.q; nd = S.sonic_nodes[-1]; xi = nd.xi
    if lam == 1:
        return ((q - 1) * nd.P[0] - q * xi * nd.Pd[0], (q - 1) * nd.Q[0] - q * xi * nd.Qd[0])
    if lam == 0:
        return (nd.P[0] - xi * nd.Pd[0], nd.Q[0] - xi * nd.Qd[0])


def mismatch(v, w):
    return (abs(v[0] * w[1] - v[1] * w[0]) / (abs(v[0] * w[1]) + abs(v[1] * w[0]))).mid()


def Ewrap(R):
    def f(z):
        e = R.E(acb(arb(float(z.real)), arb(float(z.imag))))
        u = e / abs(e)
        return mp.mpc(float(u.real.mid()), float(u.imag.mid()))
    return f


def winding_count(R, re0, re1, im, h):
    mp.mp.dps = 30
    f = Ewrap(R)
    w, mx, calls = NS.winding(f, mp.mpf(h), mp.mpf(re0), mp.mpf(re1), -mp.mpf(im), mp.mpf(im))
    return float(w), float(mx), calls


def count_both(R, re0, re1, im, h='0.2'):
    w1, m1, c1 = winding_count(R, re0, re1, im, h)
    w2, m2, c2 = winding_count(R, re0, re1, im, str(float(h) * 0.7))
    n1, n2 = round(w1), round(w2)
    ok = abs(w1 - n1) < 1e-6 and abs(w2 - n2) < 1e-6 and n1 == n2 and max(m1, m2) < 1
    return {'winding': w1, 'winding_fine': w2, 'count': n1, 'max_phase_step': max(m1, m2), 'evals': c1 + c2, 'ok': bool(ok)}


def check(args, mutate=''):
    t0 = time.time()
    out = []; ok = True

    def rec(d, good):
        nonlocal ok
        d['pass'] = bool(good); ok &= bool(good); out.append(d); print(json.dumps(d), flush=True)
    M, S, R = make(args, mutate)
    # B2: sonic point against shoot_mp.P_s at dps 50
    import shoot_mp
    mp.mp.dps = 50
    shoot_mp.configure('7/5', 50, 20, 24, set_precision=False)
    W0, Z0 = shoot_mp.P_s(mp.mpf(M.rstr))
    P0, Q0 = M.sonic_point(0)
    dW = abs(mp.mpf(str(float(0)))) + abs(mp.mpf((P0 / M.q).str(45, radius=False).replace('[', '').split(' ')[0]) - W0)
    dZ = abs(mp.mpf((Q0 / M.q).str(45, radius=False).replace('[', '').split(' ')[0]) - Z0)
    rec({'check': 'B2_sonic_point_equals_shoot_mp_Ps', 'dW': mp.nstr(dW, 3), 'dZ': mp.nstr(dZ, 3)}, dW < mp.mpf('1e-35') and dZ < mp.mpf('1e-35'))
    # slow-manifold slope: my root 0 against shoot_mp's slow eigenvector, and kappa(0) = the saddle ratio
    a, la, lb = shoot_mp.manifold(mp.mpf(M.rstr))
    kr = lb / la
    kap0 = R.kappa(acb(0))[0].real
    dk = abs(mp.mpf(kap0.str(40, radius=False).replace('[', '').split(' ')[0]) - kr)
    rec({'check': 'kappa0_equals_saddle_ratio', 'kappa0': kap0.str(15, radius=False), 'k_shoot': mp.nstr(kr, 15), 'diff': mp.nstr(dk, 3)}, dk < mp.mpf('1e-20'))
    dir_mine = ((M.sQ[1] - M.sQ[0]) / (M.sP[1] - M.sP[0])).mid().str(30, radius=False)
    dir_shoot = mp.nstr(a[1][1] / a[1][0], 30)
    rec({'check': 'slow_manifold_direction', 'dQ_dP_mine': dir_mine, 'dZ_dW_shoot': dir_shoot},
        abs(mp.mpf(dir_mine) - mp.mpf(dir_shoot)) < mp.mpf('1e-18'))
    # C1
    fp, fq = S.mismatch
    rec({'check': 'C1_profile_match_at_xi_m', 'S0': S.S0.str(30, radius=False), 'mismatch_P': fp.str(3, radius=False),
         'mismatch_Q': fq.str(3, radius=False), 'rel_P': (abs(fp) / abs(S.Pm_s)).str(3, radius=False),
         'sonic_series_tail': S.tail_s.str(2, radius=False)}, abs(fp) / abs(S.Pm_s) < arb('1e-15') and abs(fq) / abs(S.Qm_s) < arb('1e-15'))
    # C2
    for lam, kind in ((1, 'time translation'), (0, 'rescaling')):
        z = zero_test(R, lam)
        rec({'check': 'C2_zero_test', 'lam': lam, 'mode': kind, 'E_zero_test': z.str(3, radius=False)}, z < arb('1e-12'))
    z = zero_test(R, '2.5')
    rec({'check': 'C2_non_eigenvalue', 'lam': 2.5, 'E_zero_test': z.str(3, radius=False)}, z > arb('0.1'))
    # C3
    for lam in (1, 0):
        e, sc, vc, vs = R.E(acb(lam), detail=True)
        ex = exact_vec(S, lam)
        mc = mismatch(vc, ex); ms = mismatch(vs, ex)
        rec({'check': 'C3_modes_proportional_to_closed_form', 'lam': lam, 'centre_mismatch': mc.str(3, radius=False),
             'sonic_mismatch': ms.str(3, radius=False)}, mc < arb('1e-12') and ms < arb('1e-12'))
    # C4
    good, w, w2 = NC.planted_winding()
    rec({'check': 'C4_planted_winding_zeros_minus_pole', 'w': w, 'w_dropped_zero': w2}, good)
    for c0, nm in ((1, 'lam=1'), (0, 'lam=0')):
        r1 = count_both(R, str(c0 - 0.004), str(c0 + 0.004), '0.004', '0.002')
        rec({'check': 'C4_planted_count_near_' + nm, 'box': '[%g,%g]x[-0.004,0.004]' % (c0 - 0.004, c0 + 0.004),
             'count': r1['count'], 'expected': 1, 'phase_ok': r1['ok']}, r1['count'] == 1 and r1['ok'])
    # C5: a second resolution at the same xi_m (higher order, finer mesh, more bits) gives the same E, so the numbers
    # on the contours are converged; checked at points with large |Im lam|, where the series are hardest
    import argparse as _ap
    a2 = _ap.Namespace(**vars(args)); a2.K = args.K + 20; a2.prec = args.prec + 60; a2.delta = '0.03'; a2.xi_c = '0.25'
    a2.frac = 0.15
    M2, S2, R2 = make(a2, mutate)
    worst = arb(0)
    for z in ((0.5, 0.3), (3, 2), (6, 6), (1, 10), (9, 9), (0.1, 12)):
        lam = acb(arb(z[0]), arb(z[1]))
        e1, e2 = R.E(lam), R2.E(lam)
        worst = max(worst, (abs(e1 - e2) / max(abs(e1), abs(e2))).mid())
    rec({'check': 'C5_resolution_change_at_same_xi_m', 'worst_relative_difference': worst.str(3, radius=False)}, worst < arb('1e-12'))
    ok_all = ok
    print(json.dumps({'seconds': round(time.time() - t0, 1)}))
    print('ALL CHECKS PASS' if ok_all else 'CHECK FAILED')
    return ok_all


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['check', 'selftest', 'count'])
    ap.add_argument('--mutate', default='')
    ap.add_argument('--K', type=int, default=60); ap.add_argument('--prec', type=int, default=240)
    ap.add_argument('--xi_m', default='0.5'); ap.add_argument('--xi_c', default='0.2'); ap.add_argument('--delta', default='0.04')
    ap.add_argument('--frac', type=float, default=0.2); ap.add_argument('--S0_guess', default='auto')
    ap.add_argument('--n', type=int, default=3, help='profile index: r^(n)(7/5) from data/implosion_rn.csv')
    ap.add_argument('--re0', default='0.02'); ap.add_argument('--re1', default='6'); ap.add_argument('--im', default='6')
    ap.add_argument('--h', default='0.2')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    if a.cmd == 'check':
        sys.exit(0 if check(a, mut) else 1)
    if a.cmd == 'selftest':
        import subprocess
        bad = 0
        for m in ('coupling', 'lamshift', 'sign'):
            rc = subprocess.call([sys.executable, '-I', os.path.abspath(__file__), 'check', '--mutate=' + m],
                                 stdout=subprocess.DEVNULL)
            print('mutation', m, 'check exit code', rc, '(must be non-zero)')
            bad += (rc == 0)
        sys.exit(1 if bad else 0)
    if a.cmd == 'count':
        M, S, R = make(a, mut)
        t0 = time.time()
        r = count_both(R, a.re0, a.re1, a.im, a.h)
        r.update(n=a.n, re0=a.re0, re1=a.re1, im=a.im, h=a.h, K=a.K, prec=a.prec, xi_m=a.xi_m, xi_c=a.xi_c, delta=a.delta,
                 frac=a.frac, mutate=mut, S0=S.S0.str(25, radius=False), seconds=round(time.time() - t0, 1))
        print(json.dumps(r))
        sys.exit(0 if r['ok'] else 1)


if __name__ == '__main__':
    main()
