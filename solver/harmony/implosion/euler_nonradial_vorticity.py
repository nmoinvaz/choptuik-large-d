"""Vorticity (axial) sector of the linearised self-similar Euler equations about HARMONY's gamma = 7/5 profile r^(3).
Equation (derived and checked in euler_nonradial_derive.py): (lam + 1 - q) C + m C' + (U/xi) C = 0, m = q xi + U, a single
first-order equation (the axial part of the velocity, C(xi) rhat x gradS Y_l, decouples from density and the polar velocity).
Solution C = xi^-1 exp((2q-1-lam) tau(xi)), tau' = 1/m: r C is carried along the flow lines d xi/ds = m.
Numbers printed here (exit 0 only if every check passes):
  V1 m > 0 on 0 < xi < 1000 (so the axial equation has no singular point but xi = 0): min m / xi over the mesh, m at the sonic point;
  V2 the closed form against Taylor stepping of the equation (profile series nodes) at real and complex lam;
  V3 centre exponent e(lam) = -(lam + 1 - q + v0)/(q + v0), v0 = U/xi at 0 = (q-1)/(3 alpha), smooth iff e = l + 2k, and the
     eigenvalues lam_k(l) = q - 1 - v0 - (l + 2k)(q + v0), l = 1, 2, 3, k = 0, 1, 2;
  V4 the vorticity-family resonance of the polar system, e = l - 1 + 2k: E_1 finite and non-zero at its lam (l = 1, k = 0: lam = q - 1 - v0).
"""
import sys, os, json
from flint import arb, acb
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import euler_radial_E as E0
import euler_nonradial_E as NE
import euler_nonradial_checks as C


def run(a):
    M, S = C.make(a, '')
    al, q = M.al, M.q
    K = M.K
    ok = True

    def rec(d, good):
        nonlocal ok
        d['pass'] = bool(good); ok &= bool(good); print(json.dumps(d), flush=True)
    v0 = (q - 1) / (3 * al); m1 = q + v0
    rec({'check': 'V3_numbers', 'q': q.str(20, radius=False), 'alpha': al.str(5, radius=False), 'v0': v0.str(20, radius=False),
         'm1=q+v0': m1.str(20, radius=False), 'q-1-v0': (q - 1 - v0).str(20, radius=False)}, m1 > 0)
    # V1: m > 0 on the centre side, the sonic side, and the outer side
    d = S.delta
    Pp = E0.horner_at(M.sP[:K + 1], d).mid(); Qp = E0.horner_at(M.sQ[:K + 1], d).mid()
    outer = E0.build_mesh(M, 1 + d, Pp, Qp, arb(1000), 0.2)
    sec = {}
    for name, nodes in (('centre side 0.2..0.5', S.center), ('sonic side 0.5..1-delta', S.sonic_nodes), ('outer 1+delta..1000', outer)):
        mmin = None; smin = None
        for nd in nodes:
            for f in (0, 0.25, 0.5, 0.75):
                t = nd.h * f
                P = E0.horner_at(nd.P, t); Q = E0.horner_at(nd.Q, t); xi = nd.xi + t
                m = q * xi + (P + Q) / 2; Sv = (P - Q) / 2
                mr = float((m / xi).mid()); sr = float(Sv.mid())
                mmin = mr if mmin is None else min(mmin, mr); smin = sr if smin is None else min(smin, sr)
        sec[name] = (round(mmin, 4), round(smin, 4))
    # sonic neighbourhood from the series: m and S on [1 - delta, 1 + delta]
    mson = []
    for t in (-0.04, -0.02, 0, 0.02, 0.04):
        tt = arb(t); P = E0.horner_at(M.sP[:K + 1], tt); Q = E0.horner_at(M.sQ[:K + 1], tt)
        mson.append(float((q * (1 + tt) + (P + Q) / 2).mid()))
    m_at_sonic = float((q + (M.sP[0] + M.sQ[0]) / 2).mid()); S_at_sonic = float(((M.sP[0] - M.sQ[0]) / 2).mid())
    # centre (xi < 0.2): m / xi = q + U/xi from the centre series
    cP, cQ = M.center_profile(S.S0)
    cm = [float((q + E0.horner_at([(cP[k + 1] + cQ[k + 1]) / 2 for k in range(K)], arb(x))).mid()) for x in ('0', '0.05', '0.1', '0.2')]
    rec({'check': 'V1_m_positive', 'min_m_over_xi_and_min_S': sec, 'm/xi at xi=0,0.05,0.1,0.2': [round(x, 6) for x in cm],
         'm on the sonic series xi=0.96..1.04': [round(x, 6) for x in mson], 'm_at_sonic(xi=1)': round(m_at_sonic, 6),
         'alpha S at sonic (= m there)': round(float((al * S_at_sonic).mid()), 6)}, all(v[0] > 0 and v[1] > 0 for v in sec.values()) and min(mson) > 0 and min(cm) > 0)
    # V2: the closed form against Taylor stepping
    pol = NE.Polar(S, 1, '')
    nodes = S.center
    rmax = 0
    for lam in (acb(arb('0.3')), acb(arb('1.1')), acb(arb('0.5'), arb('2.0')), acb(arb('-0.4'), arb('5.0'))):
        V = acb(1)
        for nd in nodes[:-1]:
            n = nd.n; pl = pol.pol[id(nd)]
            Dd = [pl['M33'][j] - lam * pl['N3'][j] for j in range(n)]
            c = [V]
            for k in range(n - 1):
                s_ = sum((Dd[j] * c[k - j] for j in range(k + 1)), acb(0))
                c.append(s_ / (k + 1))
            V = E0.horner_at(c, nd.h).mid()
        x1 = float(S.xi_c.mid()); x2 = float(S.xi_m.mid())
        # closed form: C(x2)/C(x1) = (x1/x2) exp((2q-1-lam) int dxi/m)
        def mfun(x):
            for nd in nodes[:-1]:
                lo, hi = float(nd.xi.mid()), float((nd.xi + nd.h).mid())
                if lo - 1e-15 <= x <= hi + 1e-15:
                    t = arb(x) - nd.xi
                    return float((q * arb(x) + (E0.horner_at(nd.P, t) + E0.horner_at(nd.Q, t)) / 2).mid())
            raise ValueError(x)
        mp.mp.dps = 20
        tau = mp.quad(lambda x: 1 / mfun(float(x)), [x1, x2], maxdegree=8)
        lam_m = mp.mpc(float(lam.real.mid()), float(lam.imag.mid()))
        cf = (x1 / x2) * mp.exp((2 * float(q.mid()) - 1 - lam_m) * tau)
        got = mp.mpc(float(V.real.mid()), float(V.imag.mid()))
        rmax = max(rmax, float(abs(got - cf) / abs(cf)))
    rec({'check': 'V2_closed_form_vs_taylor_stepping_xi_0.2_to_0.5', 'worst_relative_difference': rmax,
         'note': 'the integral of 1/m is by float64 quadrature of the same series, so ~1e-10 is the limit of the comparison'}, rmax < 1e-8)
    # V3: eigenvalues
    rows = []
    for l in (1, 2, 3):
        for k in (0, 1, 2):
            lam = q - 1 - v0 - (l + 2 * k) * m1
            rows.append({'l': l, 'k': k, 'e': l + 2 * k, 'lam': lam.str(15, radius=False)})
    worst_top = max(float((q - 1 - v0 - (l + 2 * k) * m1).mid()) for l in (1, 2, 3) for k in (0, 1, 2))
    rec({'check': 'V3_axial_eigenvalues_smooth_at_centre', 'rows': rows, 'largest': worst_top,
         'statement': 'no axial mode with Re lam > 0: every smooth one has lam = q-1-v0-(l+2k)(q+v0) < 0'}, worst_top < 0)
    rec({'check': 'V3_strip', 'strip_edge_q-1-v0': float((q - 1 - v0).mid()),
         'note': 'for 0 < Re lam < q-1-v0 the solution C ~ xi^e, 0 < Re e < (q-1-v0)/(q+v0), is continuous at the centre but not smooth '
                 '(not counted); for Re lam > q-1-v0 it is unbounded at the centre'}, True)
    # V4: the vorticity family inside the polar system, e = l - 1 + 2k: lam_pol = q - 1 - v0 - (l - 1 + 2k)(q + v0)
    for l, k in ((1, 0), (2, 0)):
        lam_p = q - 1 - v0 - (l - 1 + 2 * k) * m1
        Pl = NE.Polar(S, l, '')
        for dl in ('0', '1e-9'):
            z = C.zero_test(Pl, lam_p + arb(dl))
            rec({'check': 'V4_polar_vorticity_family_resonance', 'l': l, 'k': k, 'lam': (lam_p + arb(dl)).str(12, radius=False),
                 'E_zero_test': z.str(3, radius=False)}, z > arb('1e-3') and z == z)
    print('ALL VORTICITY CHECKS PASS' if ok else 'VORTICITY CHECK FAILED')
    return ok
