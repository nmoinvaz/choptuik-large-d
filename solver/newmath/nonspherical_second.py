#!/usr/bin/env python3
r"""nonspherical_second.py: which nonspherical perturbations grow on the second solution near four dimensions (#1335; notes/NONSPHERICAL_SECOND.md).

`state` takes an .rts state (waves_higher.py's reading of it) to the polar state npz that cone_match_bg.Background reads: the
fields p, m, a, c at the nodes x on nt equal steps of tau_p over half an echo, the centre data p1 and c(0), the light-cone data m
and a at x = 1, and Delta.  The scalar's null derivatives come from the frame quantities of RT's gauge (notes/RT_FORMULATION.md 2):
with A^± c / x = ±(mu / xi - omega_2^±),  omega_4^+ = sqrt 2 A^+ c p / x,  omega_4^- = - sqrt 2 A^- c m / x,
    p = omega_4^+ / (sqrt 2 (mu / xi - omega_2^+)),   m = omega_4^- / (sqrt 2 (mu / xi - omega_2^-)),
read at the point of each slice of constant tau_p where x has its node value.

    nonspherical_second.py state STATE.rts --out=NPZ [--nt=160] [--nodes=x1,x2,...] [--NX=192] [--mutate=p|norm]
        writes NPZ in the layout of hp/data/lowD_states.  Exit 1 when its p, m, a, c do not satisfy the four background equations
        (seven-point polynomial derivatives in x and Fourier derivatives in tau) to the bar.  --mutate=p swaps p and m, --mutate=norm scales
        p and m by 1.01; both must fail.
    nonspherical_second.py road STATE.rts --l=L --guess=RE,IM --expect=RE,IM [--J=16,20] [--bar=1e-3] [--npz=NPZ] [--mutate=shift|coupling]
        the state's rate at l through round_edges.solve_chain against the stored rate of the same state (`expect`): exit 1 when
        either part misses by the bar or the solve does not converge.  --mutate=shift scales a and c by 1.01 before the solve,
        --mutate=coupling drops the coupling to the metric (round_edges' own control); both must fail.

The time-domain route, for solution 2, where c - x changes sign and round_edges / cone_match cannot be used:
    nonspherical_second.py sample STATE.rts [STATE.rts ...] --out=DIR [--nt=192] [--Nq=400] [--NX=192] [--mutate=p|norm]
        the background of scalar_waves.py (F of 5 x (Nq + 1) x 2 nt, written DIR/<name>[_<mutation>]_nq<Nq>.npz).  `scalar_waves.py bg` (or `sw bg`)
        checks it to 1e-5 and exits 1 on a failure; --mutate=p swaps p and m, --mutate=norm scales them by 1.01, both must fail.
    nonspherical_second.py shiftbg BG.npz --out=NPZ [--by=0.01]       a and c scaled by 1 + by: scalar_waves.py's rates must then miss the stored ones
    nonspherical_second.py sw ARGS [--xcone=0] [--wrongl=N]
        scalar_waves.py ARGS with its XCONE (the x up to which p_x comes from the field equation, which divides by x - c) set to --xcone; --wrongl=N
        puts l + N in the constraint check of the modes only (control: the check must then keep none)
    nonspherical_second.py score RATES.csv (--expect="RE,IM;RE,IM" | --table=scalar_waves_rates.csv --D=D --l=L [--set=lift1231]) [--bar=1e-3] [--extra=1]
        every stored rate must be matched by a kept row (full_kept: scalar_waves.py's M_t and M_r bar, and E_tr and G_tt at most 1e-2); exit 1 on a miss
    nonspherical_second.py collect OUT.csv TYPE:STATE:CSV ...         rates csvs (TYPE scalar, vector or test) into one table
    nonspherical_second.py verdict COLLECT.csv --out=CSV              the growing rows of a collect table, per (type, D, l)
    nonspherical_second.py count COLLECT.csv [--bar=1e-3] [--mutate=drop|longer]
        for the states D<D>_B<vectors>...: the rows with Re > 0 at the two block sizes must be the same and the first row below 0 resolved (read from
        D<D>_R<vectors>... where there is one); exit 1 otherwise.  --mutate=drop leaves the leading row out of the larger block and must fail
    nonspherical_second.py spectrum BG.npz L RATES.csv --type=vector|test --grids=N:delta,N:delta [--csv=OUT] [--mutate=notwist|drop]
        every eigenvalue with Re > 0 of the half-echo map on Chebyshev nodes (vector_waves.monodromy) that the two grids share, against the rows of RATES.csv;
        appends to OUT; exit 1 unless they match.  Both mutations must fail where the unchanged run passes

The tables of notes/NONSPHERICAL_SECOND.md are written by these three commands from solver/newmath, with R the folder r2 of the raw folder
I1335-sph2-dh170 of choptuik-large-d-raw2, R4 the folder r1 of its I1335-sph4-macm3 (the runs at D = 4) and BG the background that
`sample` writes with --nt=512 --Nq=800 from at/s2_D4_M96.rts of the folder I1326-whole-d-dh170 of choptuik-large-d-raw (nonspherical_second_rows.csv,
nonspherical_second_verdict.csv, nonspherical_second_ladder.csv, and nonspherical_second_spectrum.csv by the last command):

    nonspherical_second.py collect nonspherical_second_rows.csv \
      scalar:D3.93125:$R/s39/sc_l2_x0004.csv scalar:D3.93125:$R/s39/sc_l3_x0016_checks.csv scalar:D3.93125:$R/s39/sc_l4_x0016_checks.csv \
      scalar:D4.13125:$R/s2h/sc_l2_x0016_checks.csv scalar:D4.13125:$R/s2g/sc_l3_x0016_d020.csv scalar:D4.13125:$R/s2g/sc_l4_x0016_d020.csv \
      scalar:D4.53125:$R/s5/sc_D4.53_l2.csv scalar:D4.53125:$R/s5c/sc_D4.53_l3.csv scalar:D4.53125:$R/s5/sc_D4.53_l4.csv \
      scalar:D4.73125:$R/s5c/sc_D4.73_l2.csv scalar:D4.73125:$R/s5/sc_D4.73_l3.csv scalar:D4.73125:$R/s5/sc_D4.73_l4.csv \
      scalar:D4.93125:$R/s5c/sc_D4.93_l2.csv scalar:D4.93125:$R/s5/sc_D4.93_l3.csv scalar:D4.93125:$R/s5/sc_D4.93_l4.csv \
      scalar:D5.03125:$R/s5c/sc_D5.03_l2.csv scalar:D5.03125:$R/s5/sc_D5.03_l3.csv scalar:D5.03125:$R/s5/sc_D5.03_l4.csv \
      scalar:D5.43125:$R/s5/sc_D5.43_l2.csv scalar:D5.73125:$R/s5/sc_D5.73_l2.csv \
      scalar:D5.93125:$R/s5/sc_D5.93_l2.csv scalar:D5.93125:$R/s5/sc_D5.93_l3.csv scalar:D5.93125:$R/s5/sc_D5.93_l4.csv \
      vector:D4.13125:$R/s2/vec_D4.13_l2.csv vector:D4.13125:$R/s2/vec_D4.13_l3.csv vector:D4.13125:$R/s2/vec_D4.13_l4.csv \
      test:D4.13125:$R/s2/tes_D4.13_l2.csv test:D4.13125:$R/s2/tes_D4.13_l3.csv test:D4.13125:$R/s2/tes_D4.13_l4.csv \
      vector:D4.53125:$R/s_D4.531250000000008/vec_D4.53_l2.csv vector:D4.53125:$R/s_D4.531250000000008/vec_D4.53_l3.csv vector:D4.53125:$R/s_D4.531250000000008/vec_D4.53_l4.csv \
      test:D4.53125:$R/s_D4.531250000000008/tes_D4.53_l2.csv test:D4.53125:$R/s_D4.531250000000008/tes_D4.53_l3.csv test:D4.53125:$R/s_D4.531250000000008/tes_D4.53_l4.csv \
      vector:D4.73125:$R/s_D4.731250000000007/vec_D4.73_l2.csv vector:D4.73125:$R/s_D4.731250000000007/vec_D4.73_l3.csv \
      test:D4.73125:$R/s_D4.731250000000007/tes_D4.73_l2.csv test:D4.73125:$R/s_D4.731250000000007/tes_D4.73_l3.csv \
      vector:D5.03125:$R/s_D5.031250000000006/vec_D5.03_l2.csv vector:D5.03125:$R/s_D5.031250000000006/vec_D5.03_l3.csv vector:D5.03125:$R/s_D5.031250000000006/vec_D5.03_l4.csv \
      test:D5.03125:$R/s_D5.031250000000006/tes_D5.03_l2.csv test:D5.03125:$R/s_D5.031250000000006/tes_D5.03_l3.csv test:D5.03125:$R/s_D5.031250000000006/tes_D5.03_l4.csv \
      vector:D5.93125:$R/s_D5.931250000000003/vec_D5.93_l2.csv vector:D5.93125:$R/s_D5.931250000000003/vec_D5.93_l3.csv vector:D5.93125:$R/s_D5.931250000000003/vec_D5.93_l4.csv \
      test:D5.93125:$R/s_D5.931250000000003/tes_D5.93_l2.csv test:D5.93125:$R/s_D5.931250000000003/tes_D5.93_l3.csv test:D5.93125:$R/s_D5.931250000000003/tes_D5.93_l4.csv \
      scalar:D4.00000:$R4/s2_l2_B28_x12.csv scalar:D4.00000:$R4/s2_l{3,4}_B28.csv scalar:D4.00000:$R4/s2_l6_d014.csv \
      scalar:D4.00000:$R4/s2_l{8,9,10}_B28.csv \
      vector:D4.00000:$R4/vector_l{2,3,4,5,6,7,8,10,12}_B28.csv test:D4.00000:$R4/test_l{2,3,4,5,6,7,8,10,12}_B28.csv
    nonspherical_second.py verdict nonspherical_second_rows.csv --out=nonspherical_second_verdict.csv
    nonspherical_second.py collect nonspherical_second_ladder.csv \
      scalar:D4.13125_x0.01:$R/s2/sc_D4.13_l2.csv scalar:D4.13125_x0.004:$R/s2g/sc_l2_x004_d020.csv scalar:D4.13125_x0.0016:$R/s2h/sc_l2_x0016_checks.csv \
      scalar:D4.13125_x0.01:$R/s2/sc_D4.13_l3.csv scalar:D4.13125_x0.0016:$R/s2g/sc_l3_x0016_d020.csv \
      scalar:D4.13125_x0.01:$R/s2/sc_D4.13_l4.csv scalar:D4.13125_x0.0016:$R/s2g/sc_l4_x0016_d020.csv \
      scalar:D3.93125_x0.0016:$R/s39/sc_l2_x0016.csv scalar:D3.93125_x0.0008:$R/s39/sc_l2_x0008.csv scalar:D3.93125_x0.0004:$R/s39/sc_l2_x0004.csv \
      scalar:D3.93125_x0.0016:$R/s39/sc_l3_x0016.csv scalar:D3.93125_x0.0008:$R/s39/sc_l3_x0008.csv scalar:D3.93125_x0.0004:$R/s39/sc_l3_x0004.csv \
      scalar:D4.00000_x0.0016:$R4/s2_l2_B14.csv scalar:D4.00000_B14_x0.0012:$R4/s2_l2_B14_x12.csv scalar:D4.00000_B28_x0.0012:$R4/s2_l2_B28_x12.csv \
      scalar:D4.00000_B14_x0.0016:$R4/s2_l{3,4}_B14.csv scalar:D4.00000_B28_x0.0016:$R4/s2_l{3,4}_B28.csv \
      scalar:D4.00000_B14_x0.004:$R4/s2_l6_B14.csv scalar:D4.00000_B28_x0.0016:$R4/s2_l6_B28_x16.csv scalar:D4.00000_R28_x0.0016:$R4/s2_l6_B28_long.csv \
      scalar:D4.00000_x0.004_dxi0.014:$R4/s2_l6_dxi014.csv scalar:D4.00000_x0.004_dxi0.01:$R4/s2_l6_dxi010.csv \
      scalar:D4.00000_B14_x0.004:$R4/s2_l{8,9,10}_B14.csv scalar:D4.00000_B28_x0.004:$R4/s2_l{8,9,10}_B28.csv \
      vector:D4.00000_B14_x0.0025:$R4/vector_l{2,3,4,5,6,7,8,10,12}_B14.csv vector:D4.00000_B28_x0.0025:$R4/vector_l{2,3,4,5,6,7,8,10,12}_B28.csv \
      test:D4.00000_B14_x0.0025:$R4/test_l{2,3,4,5,6,7,8,10,12}_B14.csv test:D4.00000_B28_x0.0025:$R4/test_l{2,3,4,5,6,7,8,10,12}_B28.csv \
      test:D4.00000_waves_higher:$R4/wh_l{2,4,8}.csv
    nonspherical_second.py count nonspherical_second_ladder.csv
    for g in 100:0.04,120:0.04 200:0.04,240:0.1; do for l in 2 3 4 5 6 7 8 10; do for t in test vector; do nonspherical_second.py spectrum $BG $l $R4/${t}_l${l}_B28.csv --type=$t --grids=$g --csv=nonspherical_second_spectrum.csv; done; done; done

Needs numpy and scipy; float64 only, no 80-bit longdouble.
"""
import csv
import json
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.append(os.path.join(HERE, "..", "rt"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
_argv = sys.argv
sys.argv = sys.argv[:1]
import waves_higher as WH
sys.argv = _argv
from rt_shoot_check import Eqs, unpack
import cone_match_bg
cone_match_bg.Background.XC = 0.0      # the centre series is used only below the first node: its p1 is good to 1e-7, not to the digits the series needs further out

BAR_EQ = 1e-3                  # the four background equations on the sample, relative to the size of their terms
NODES = [0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
SQ2 = np.sqrt(2.0)
MSIGN = -1.0 if KW.get('msign') == '-1' else 1.0


def say(*v):
    print(*v, flush=True)


class Fields7(WH.Fields):
    """the seven rows of a state at any xi: Y(xi) of shape (7, M), from the centre series, the dense solution, or the cone series"""

    def __init__(self, path, NX=192):
        super().__init__(path, NX)
        D, mu, M, nodes, cen, st, cone = unpack(path)
        q = Eqs(D, mu, M)
        xc = max(nodes[-1], 0.95)
        yc, fc = q.centre(cen, nodes[0])
        ye, fe = q.cone(cone, xc)
        nodes, st = list(nodes), list(st)
        if xc > nodes[-1]:
            nodes.append(xc)
            st.append(None)
        sol, start = [], st[0]
        for k in range(len(nodes) - 1):
            s = solve_ivp(q.rhs, (nodes[k], nodes[k + 1]), (st[k] if st[k] is not None else start).ravel(), method="DOP853",
                          rtol=1e-13, atol=1e-13, dense_output=True)
            sol.append(s)
            start = s.y[:, -1].reshape(7, M)
        self.nodes, self.sol, self.fc, self.fe, self.xc = nodes, sol, fc, fe, xc
        self.freq = np.fft.fftfreq(M, 1.0 / M)
        self.freq[M // 2] = 0.0

    def Y(self, xi):
        pv = np.polynomial.polynomial.polyval
        if xi <= self.nodes[0]:
            return np.array([pv(xi, self.fc[j, :, 0]) for j in range(7)])
        if xi >= self.xc:
            return np.array([pv(1 - xi, self.fe[j, :-1, 0]) for j in range(7)])
        k = max(j for j in range(len(self.nodes) - 1) if self.nodes[j] <= xi)
        return self.sol[k].sol(xi).reshape(7, self.M)

    def at_t(self, Y, T):
        """the rows of Y (7, M samples of [0, 2 pi)) at the time T: periodic rows 0 to 4, antiperiodic rows 5 and 6 (half-integer frequencies)"""
        M = self.M
        t = 2 * np.pi * np.arange(M) / M
        out = np.zeros(7)
        for j in range(7):
            shift = 0.5 if j >= 5 else 0.0
            F = np.fft.fft(Y[j] * np.exp(-1j * shift * t)) / M
            F[M // 2] = 0.0
            out[j] = (F @ np.exp(1j * (self.freq + shift) * T)).real
        return out


class Slices7(WH.Slices):
    """waves_higher.Slices with the scalar's p and m at the same points"""

    def __init__(self, path, nt, NX=192):
        self.f = None
        super().__init__(path, nt, NX)
        f7 = self.f7 = Fields7(path, NX)
        self.mu = f7.mu

    def pm_at(self, xi, T):
        """p, m at the points (T[j], xi[j]) of each slice: from omega_4^± and omega_2^±"""
        f, mu = self.f7, self.f7.mu
        p, m = np.zeros(len(xi)), np.zeros(len(xi))
        for j in range(len(xi)):
            y = f.at_t(f.Y(float(xi[j])), float(T[j]))
            p[j] = y[5] / (SQ2 * (mu / xi[j] - y[1]))
            m[j] = MSIGN * y[6] / (SQ2 * (mu / xi[j] - y[2]))
        return p, m

    def at4(self, xs):
        """a, c, p, m at the points xs of (0, 1] on every slice: (len(xs), nt) each.  The xi of a point is the one WH.Slices.at converged to"""
        f, s, nt = self.f, self.s, self.nt
        a2, lnc = np.zeros((len(xs), nt)), np.zeros((len(xs), nt))
        P, M = np.zeros((len(xs), nt)), np.zeros((len(xs), nt))
        start = np.array([np.interp(xs, self.xg[:, j], self.xig) for j in range(nt)]).T
        for i, xn in enumerate(xs):
            if xn == 1.0:
                xi = np.ones(nt)
                y = s.sol(1.0)
                a2[i] = self.direct(1.0)[1]
                lnc[i] = 0.0
                P[i], M[i] = self.pm_at(xi, y[:nt])
                continue
            xi = start[i].copy()
            for _ in range(20):
                y = WH.dense_at(s, xi, nt)
                x, a2v, dlnx = WH.point(f, y, xi, self.rho1, self.Z1, f.mu)
                res = np.log(x / xn)
                if np.abs(res).max() < 1e-12:
                    break
                xi = np.clip(xi - res / dlnx, 1e-12, 1.0)
            assert np.abs(res).max() < 1e-10, "x(xi) is not inverted at x = %g: %.1e" % (xn, np.abs(res).max())
            a2[i] = a2v
            lnc[i] = -(f.n - 1) * (self.I1 - y[2 * nt:] + (a2v - 1) * res)
            P[i], M[i] = self.pm_at(xi, y[:nt])
        return np.sqrt(a2), np.exp(lnc), P, M


def centre_data(sl, xs=(2.5e-4, 5e-4, 1e-3)):
    """p1 = lim p / x = lim -m / x, c at the centre, and the miss of p1 against a quadratic through three small x.
    On slice j, x = xi rho(1) e^Z(1) / mu near the centre and p = omega_4^+ xi / (sqrt 2 mu), so p1 = omega_4^+(t_j, 0) / (sqrt 2 rho(1) e^Z(1))"""
    a, c, p, m = sl.at4(np.array(xs))
    V = np.vander(np.array(xs), 3, increasing=True)
    fit = lambda v: np.linalg.solve(V, v / np.array(xs)[:, None])[0]
    fitted = 0.5 * (fit(p) + fit(-m))
    f7, nt = sl.f7, sl.nt
    t = sl.s.sol(0.0)[:nt]
    Y0 = f7.Y(0.0)
    p1 = np.array([f7.at_t(Y0, t[j])[5] for j in range(nt)]) / (SQ2 * sl.rho1 * np.exp(sl.Z1))
    c0 = np.exp(-(sl.f.n - 1) * sl.I1)
    return p1, float(np.abs(p1 - fitted).max() / np.abs(p1).max()), c0


def lowpass(v, kcut, odd):
    """the half-echo samples v with the harmonics of the full echo above kcut removed (odd: antiperiodic over the half echo)"""
    nt = len(v)
    F = np.fft.rfft(np.concatenate([v, -v if odd else v]))
    F[kcut + 1:] = 0
    return np.fft.irfft(F, 2 * nt)[:nt]


def build(path, nt, nodes, NX=192, kcut=None):
    """the arrays of a polar state: z = [p1, c0, nodes x (p, m, a, c), mS, aS, Delta]"""
    sl = Slices7(path, nt, NX)
    a, c, p, m = sl.at4(np.array(nodes + [1.0]))
    p1, p1_miss, c0 = centre_data(sl)
    K = len(nodes)
    z = [p1, c0]
    for i in range(K):
        z += [p[i], m[i], a[i], c[i]]
    z += [m[K], a[K], np.array([2 * sl.D2])]
    z = np.concatenate(z)
    if kcut:
        K = len(nodes)
        odd = [True] + [False] + [True, True, False, False] * K + [True, False]
        for i, o in enumerate(odd):
            z[i * nt:(i + 1) * nt] = lowpass(z[i * nt:(i + 1) * nt], kcut, o)
    info = dict(D=sl.f.D, c0_miss=sl.c0_miss, p1_miss=p1_miss, mu=sl.f.mu, join=sl.f.join)
    return z, info, sl


def cmd_sample():
    """F of scalar_waves.Bg: p, m, a, c on the nodes x = sqrt((1 - cos(pi i / nq)) / 2) at nt steps of tau_p over half an echo, then the same
    with p and m changed in sign (they are odd under the half echo); the equations of that file are checked by `scalar_waves.py bg`"""
    nq, nt = int(KW.get("Nq", 400)), int(KW.get("nt", 192))
    os.makedirs(KW["out"], exist_ok=True)
    xn = np.sqrt((1 - np.cos(np.pi * np.arange(nq + 1) / nq)) / 2)
    for path in ARGS[1:]:
        sl = Slices7(path, nt, int(KW.get("NX", 192)))
        a, c = sl.at(xn)
        _, _, P, M = sl.at4(xn[1:])
        P, M = np.vstack([np.zeros((1, nt)), P]), np.vstack([np.zeros((1, nt)), M])
        if MUT == "p":
            P, M = M, P
        elif MUT == "norm":
            P, M = 1.01 * P, 1.01 * M
        F = np.zeros((5, nq + 1, 2 * nt))
        F[0], F[1] = np.hstack([P, -P]), np.hstack([M, -M])
        F[2], F[3] = np.tile(a, 2), np.tile(c, 2)
        om = np.pi / sl.D2
        name = os.path.basename(path)[:-4]
        out = os.path.join(KW["out"], "%s%s_nq%d.npz" % (name, "_" + MUT if MUT else "", nq))
        np.savez(out, F=F, om=om, n=sl.f.n, gauge="polar", D=sl.f.D, c0_miss=sl.c0_miss, source=name)
        say("wrote", out, "D %.6g Delta %.12f c0_miss %.1e, a and c between the nodes %.1e" % (
            sl.f.D, 2 * sl.D2, sl.c0_miss, WH.interpolant_miss(sl, a, c, nq, 1.0)))
    return 0


def cmd_shiftbg():
    """a sample with a - 1 and c scaled by 1 + --by (0.01), p and m unchanged"""
    by = float(KW.get("by", 0.01))
    z = dict(np.load(ARGS[1], allow_pickle=True))
    F = z["F"].copy()
    F[2] = 1 + (F[2] - 1) * (1 + by)
    F[3] = F[3] * (1 + by)
    z["F"] = F
    np.savez(KW["out"], **z)
    say("wrote", KW["out"], "a - 1 and c scaled by", 1 + by)
    return 0


BAR_ALSO = 1e-2            # E_tr and G_tt of a kept mode, the two constraints that carry l(l + n - 1): the check of a mode of the wrong l fires here, since M_t and M_r do not have it


def full_kept(r):
    """a scalar row that scalar_waves.py kept (M_t, M_r) and whose E_tr and G_tt are at most BAR_ALSO"""
    return r["physical"] == "1" and max(float(r["E_tr"]), float(r["G_tt"])) <= BAR_ALSO


def cmd_score():
    """the kept rows of a `rates` csv against stored rates (--expect=RE,IM[;RE,IM..] or the kept rows of --table=scalar_waves_rates.csv at --D= and --l=): every one must be matched by a kept row (full_kept)
    within --bar (1e-3) in the real part and in the folded imaginary part, and no kept row may be left over unless --extra=1.  Exit 1 on a miss"""
    bar = float(KW.get("bar", 1e-3))
    rows = list(csv.DictReader(open(ARGS[1])))
    kept = [(float(r["re"]), float(r["im_folded"])) for r in rows if full_kept(r)]
    if "table" in KW:
        want = [(float(r["re"]), float(r["im_folded"])) for r in csv.DictReader(open(KW["table"]))
                if r["physical"] == "1" and abs(float(r["D"]) - float(KW["D"])) < 1e-9 and int(r["l"]) == int(KW["l"]) and r["state"].split("_")[0] == KW.get("set", "lift1231")]
        assert want, "no kept row in the table"
    else:
        want = [tuple(float(v) for v in e.split(",")) for e in KW["expect"].split(";")]
    bad = 0
    for re_, im_ in want:
        best = min(kept, key=lambda k: abs(k[0] - re_) + abs(k[1] - im_), default=None)
        miss = max(abs(best[0] - re_), abs(best[1] - im_)) if best else np.inf
        ok = miss <= bar
        bad += not ok
        say("%s  expected %+.6f %+.6fi  nearest kept %s  miss %.1e" % ("ok  " if ok else "FAIL", re_, im_, "%+.6f %+.6fi" % best if best else "none", miss))
    if KW.get("extra") != "1":
        extra = [k for k in kept if min(abs(k[0] - w[0]) + abs(k[1] - w[1]) for w in want) > 2 * bar]
        for k in extra:
            say("FAIL  kept row not expected: %+.6f %+.6fi" % k)
        bad += len(extra)
    return int(bad > 0)


ROW_HEAD = ["type", "D", "l", "rank", "re", "im_folded", "residual", "kept", "converged", "M_t", "M_r", "E_tr", "G_tt", "dre_max", "state", "file"]


def dre_max(r):
    v = [r.get(k, "") for k in ("dre_grid", "dre_dt", "dre_xmin")]
    return "%.1e" % max(abs(float(x)) for x in v) if all(v) else ""


def cmd_collect():
    """the rows of `rates` csvs into one table: collect OUT.csv TYPE:STATE:CSV ..., TYPE scalar (scalar_waves.py), vector or test (vector_waves.py).  A scalar row is kept when it
    breaks neither M_t nor M_r by more than the bar of scalar_waves.py (its `physical` column) and neither E_tr nor G_tt by more than BAR_ALSO; a vector or test row has no constraints and is kept when it converged"""
    rows = []
    for spec in ARGS[2:]:
        typ, state, path = spec.split(":", 2)
        assert typ in ("scalar", "vector", "test"), typ
        D = float(state.split("D")[-1].split("_")[0].split(".rts")[0])
        for r in csv.DictReader(open(path)):
            sc = typ == "scalar"
            rows.append([typ, "%.5f" % D, r["l"], r["rank"], r["re"], r["im_folded"], r["residual"], int(full_kept(r)) if sc else r["converged"],
                         r["converged"], r.get("M_t", ""), r.get("M_r", ""), r.get("E_tr", ""), r.get("G_tt", ""), dre_max(r), state, os.path.basename(path)])
    with open(ARGS[1], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(ROW_HEAD)
        w.writerows(rows)
    say("wrote", ARGS[1], len(rows), "rows")
    return 0


def cmd_verdict():
    """one row per (type, D, l) of a collect table: the kept rows with Re > 0 (found), their rates, and how many rows with Re > 0 were dropped by the constraint filter"""
    groups = {}
    for r in csv.DictReader(open(ARGS[1])):
        groups.setdefault((r["type"], float(r["D"]), int(r["l"])), []).append(r)
    out = [["type", "D", "l", "growing_kept", "rates_kept", "growing_dropped", "rates_dropped", "leading_kept"]]
    for (typ, D, l), rs in sorted(groups.items(), key=lambda kv: (kv[0][1], kv[0][0], kv[0][2])):
        g = [r for r in rs if float(r["re"]) > 0 and float(r["residual"]) < 1e-4]
        kept = [r for r in g if r["kept"] == "1"]
        drop = [r for r in g if r["kept"] != "1"]
        fmt = lambda v: ";".join("%+.5f%+.4fi" % (float(r["re"]), float(r["im_folded"])) for r in v)
        top = max((r for r in rs if r["kept"] == "1"), key=lambda r: float(r["re"]), default=None)
        out.append([typ, "%.5f" % D, l, len(kept), fmt(kept), len(drop), fmt(drop), "%+.5f" % float(top["re"]) if top else ""])
    with open(KW["out"], "w", newline="") as h:
        csv.writer(h, lineterminator="\n").writerows(out)
    for row in out:
        say(*row)
    return 0


def cmd_count():
    """the count at one D from a collect table, for the states D<D>_B<vectors>...: for each (type, D, l) the rows with Re > 0 at the two block sizes must be the same rates
    (within --bar, 1e-3, each with a residual below 1e-4 and moved by no more than the bar on the second grid and time step), and the first row below 0 at the larger block
    must be resolved (residual below 1e-4).  A state D<D>_R<vectors>... is the larger block run for more iterations: its rows with Re > 0 must be that block's, and its first
    row below 0 is then the one to be resolved.  Exit 1 otherwise.  A complex pair is one row. 
    --mutate=drop leaves the leading row out of the larger block, --mutate=longer out of the longer run, and each must fail"""
    bar = float(KW.get("bar", 1e-3))
    groups, longer = {}, {}
    for r in csv.DictReader(open(ARGS[1])):
        if "_R" in r["state"]:
            longer.setdefault((r["type"], float(r["D"]), int(r["l"])), []).append(r)
        if "_B" in r["state"]:
            B = int(r["state"].split("_B")[1].split("_")[0])
            groups.setdefault((r["type"], float(r["D"]), int(r["l"])), {}).setdefault(B, []).append(r)
    bad = 0 if groups else 1
    rate = lambda r: complex(float(r["re"]), float(r["im_folded"]))
    say("type, D, l: rows above 0 at the two block sizes (kept by the filter marked k), largest difference, largest move on the second grid or step; first row below 0")
    for (typ, D, l), by_B in sorted(groups.items()):
        if len(by_B) != 2 or any(len({r["state"] for r in v}) > 1 for v in by_B.values()):
            say("FAIL", typ, D, l, "needs one state at each of two block sizes, has", sorted({r["state"] for v in by_B.values() for r in v}))
            bad += 1
            continue
        (b0, small), (b1, large) = sorted(by_B.items())
        if MUT == "drop":
            large = sorted(large, key=lambda r: -float(r["re"]))[1:]
        above = [sorted((r for r in v if float(r["re"]) > 0), key=lambda r: -float(r["re"])) for v in (small, large)]
        below = sorted((r for r in large if float(r["re"]) <= 0), key=lambda r: -float(r["re"]))
        same = len(above[0]) == len(above[1])
        diff = max((abs(rate(a) - rate(b)) for a, b in zip(*above)), default=0.0)
        move = max((float(r["dre_max"] or "inf") for v in above for r in v), default=0.0)
        res = max((float(r["residual"]) for v in above for r in v), default=0.0)
        again = True
        if (typ, D, l) in longer:
            rows = longer[(typ, D, l)]
            up = sorted((r for r in rows if float(r["re"]) > 0), key=lambda r: -float(r["re"]))[1 if MUT == "longer" else 0:]
            again = len(up) == len(above[1]) and all(abs(rate(a) - rate(b)) <= bar for a, b in zip(up, above[1]))
            below = sorted((r for r in rows if float(r["re"]) <= 0), key=lambda r: -float(r["re"]))
        resolved = bool(below) and float(below[0]["residual"]) < 1e-4
        ok = same and diff <= bar and move <= bar and res < 1e-4 and again and resolved
        bad += not ok
        say("%s  %s %g l %d: B%d %d, B%d %d: %s  diff %.1e move %.1e; next %s" % (
            "ok  " if ok else "FAIL", typ, D, l, b0, len(above[0]), b1, len(above[1]),
            " ".join("%+.5f%+.4fi%s" % (float(r["re"]), float(r["im_folded"]), "k" if r["kept"] == "1" else "") for r in above[1]) or "none",
            diff, move, "%+.5f%+.4fi residual %.0e" % (float(below[0]["re"]), float(below[0]["im_folded"]), float(below[0]["residual"])) if below else "none"))
    return int(bad > 0)


def shift_state(z, nt, K, f=1.01):
    z = z.copy()
    z[nt:2 * nt] *= f
    for i in range(K):
        o = 2 * nt + 4 * nt * i
        z[o + 2 * nt:o + 4 * nt] *= f
    z[2 * nt + 4 * nt * K + nt:2 * nt + 4 * nt * K + 2 * nt] *= f
    return z


def cmd_road():
    import round_edges as RE
    nt = int(KW.get("nt", 160))
    nodes = [float(v) for v in KW["nodes"].split(",")] if "nodes" in KW else NODES
    npz = KW.get("npz", "/dev/null")
    if "npz" not in KW or not os.path.exists(npz):
        z, info, _ = build(ARGS[1], nt, nodes, int(KW.get("NX", 192)), int(KW["kcut"]) if "kcut" in KW else None)
        npz = KW["npz"]
        np.savez(npz, zh=z, zl=np.zeros(1), meta=json.dumps(dict(D=info["D"], M=nt, nodes=nodes, kt=36, kc=60, ks=100)))
    if MUT == "shift":
        d = np.load(npz)
        z = shift_state(d["zh"], nt, len(nodes))
        npz = npz.replace(".npz", "_shift.npz")
        np.savez(npz, zh=z, zl=d["zl"], meta=str(d["meta"]))
    bg = RE.Bg(npz)
    guess = complex(*[float(v) for v in KW["guess"].split(",")])
    want = complex(*[float(v) for v in KW["expect"].split(",")])
    Js = [int(v) for v in KW.get("J", "16,20").split(",")]
    rows = RE.solve_chain(bg, int(KW["l"]), guess, Js, mutate="coupling" if MUT == "coupling" else None, say=say, form=RE.Stepped)
    r = rows[-1]
    miss = max(abs(r["re"] - want.real), abs(r["folded"] - want.imag))
    bar = float(KW.get("bar", 1e-3))
    ok = bool(r["ok"]) and miss < bar
    say("%s l %s: rate %+.6f %+.6fi against the stored %+.6f %+.6fi, largest miss %.1e (bar %.0e), converged %d" % (
        "ok  " if ok else "FAIL", KW["l"], r["re"], r["folded"], want.real, want.imag, miss, bar, r["ok"]))
    return 0 if ok else 1


def cmd_state():
    path = ARGS[1]
    nt = int(KW.get("nt", 160))
    nodes = [float(v) for v in KW["nodes"].split(",")] if "nodes" in KW else NODES
    z, info, sl = build(path, nt, nodes, int(KW.get("NX", 192)), int(KW["kcut"]) if "kcut" in KW else None)
    K = len(nodes)
    if MUT == "p":
        for i in range(K):
            o = 2 * nt + 4 * nt * i
            z[o:o + nt], z[o + nt:o + 2 * nt] = z[o + nt:o + 2 * nt].copy(), z[o:o + nt].copy()
    elif MUT == "norm":
        for i in range(K):
            o = 2 * nt + 4 * nt * i
            z[o:o + 2 * nt] *= 1.01
    meta = dict(D=info["D"], M=nt, nodes=nodes, kt=36, kc=60, ks=100)
    np.savez(KW["out"], zh=z, zl=np.zeros(1), meta=json.dumps(meta))
    say("wrote", KW["out"], "D %.6f nt %d nodes %d Delta %.12f" % (info["D"], nt, K, z[-1]), {k: "%.2e" % v for k, v in info.items() if k != "D"})
    return check_eqs(KW["out"])


def check_eqs(npz):
    """each node's fields against the four background equations integrated (RK4, step bg.h) from the node below, and Background.check"""
    from round_edges import Bg
    bg = Bg(npz)
    nodes, bad = bg.nodes, False
    worst = []
    for i in range(1, len(nodes)):
        x, y = nodes[i - 1], bg.states[i - 1].copy()
        steps = int(np.ceil((nodes[i] - x) / bg.h))
        h = (nodes[i] - x) / steps
        for _ in range(steps):
            k1 = bg.rhs(x, y)
            k2 = bg.rhs(x + h / 2, y + h / 2 * k1)
            k3 = bg.rhs(x + h / 2, y + h / 2 * k2)
            k4 = bg.rhs(x + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            x += h
        ref = bg.states[i]
        worst.append((max(float(np.abs(y[f] - ref[f]).max() / max(np.abs(ref[f]).max(), 1e-30)) for f in range(4)), nodes[i]))
    if "verbose" in KW:
        say("   node errors", " ".join("%.4g:%.1e" % (x, e) for e, x in worst))
    e, x = max(worst)
    ok = e < BAR_EQ
    bad |= not ok
    say("%s the nodes against the equations integrated from the node below: largest relative difference %.1e at x %.4g (bar %.0e)" % ("ok  " if ok else "FAIL", e, x, BAR_EQ))
    w = bg.check((0.03, 0.2, 0.45, 0.65, 0.72, 0.85, 0.89, 0.99))
    ok = max(w) < BAR_EQ
    bad |= not ok
    say("%s Background.check: momentum constraint %.1e, phi_tr %.1e (bar %.0e)" % ("ok  " if ok else "FAIL", w[0], w[1], BAR_EQ))
    return 1 if bad else 0


def run_scalar_waves(args):
    """scalar_waves.py with p_x read from the interpolant at every x (its XCONE): the field equation for p_x divides by x - c, which changes sign on solution 2"""
    path = os.path.join(HERE, "scalar_waves.py")
    src = open(path).read()
    new = src.replace("XCONE = 0.9 ", "XCONE = %r " % float(KW.get("xcone", 0.0)), 1)
    assert new != src or float(KW.get("xcone", 0.0)) == 0.9, "XCONE is not where it was"
    wrong = int(KW.get("wrongl", 0))
    if wrong:
        old = "g.co.ev(eq, x, g.n - 1, g.L,"
        assert new.count(old) == 1, "the constraint check is not where it was"
        new = new.replace(old, "g.co.ev(eq, x, g.n - 1, (g.l + %d) * (g.l + %d + g.n - 1),  " % (wrong, wrong))
    sys.argv = [path] + args
    exec(compile(new, path, "exec"), {"__name__": "__main__", "__file__": path})


def cmd_spectrum():
    """spectrum BG.npz L RATES.csv --type=vector|test --grids=N:delta,N:delta [--csv=OUT --bar=0.01]: all the eigenvalues of the half-echo map of the vector or test field on
    Chebyshev nodes in x (vector_waves.monodromy), on two grids.  Those with Re > 0 that the grids share within --bar are the count; they must be the rows of
    `vector_waves.py rates` (RATES.csv) with Re > 0, one to one and within --bar.  Exit 1 otherwise.  --mutate=notwist (the vector potential without its second term) and
    --mutate=drop (the leading row of RATES.csv left out) must fail"""
    keep, sys.argv = sys.argv, [v for v in sys.argv if not v.startswith("--mutate")]
    import vector_waves as vw
    sys.argv = keep
    vw.MUT = "notwist" if MUT == "notwist" else None
    bg, l, bar = vw.rw.Bg(ARGS[1]), int(ARGS[2]), float(KW.get("bar", 0.01))
    rates = [complex(float(r["re"]), abs(float(r["im_folded"]))) for r in csv.DictReader(open(ARGS[3])) if float(r["re"]) > 0]
    rates = sorted(set(rates), key=lambda z: -z.real)[1 if MUT == "drop" else 0:]
    evs = []
    for grid in KW["grids"].split(","):
        N, delta = int(grid.split(":")[0]), float(grid.split(":")[1])
        ev, ns = vw.monodromy(bg, l, N, delta)
        evs.append(ev)
        say(f"  N {N} delta {delta}, {ns} steps: {len(ev)} eigenvalues, {int((ev.real > 0).sum())} with Re > 0 before sharing")
    if len(evs) != 2:
        sys.exit("spectrum needs two grids")
    shared = []
    for z in sorted(evs[1][evs[1].real > 0], key=lambda u: -u.real):
        if np.abs(evs[0] - z).min() <= bar and all(abs(z - u) > 1e-6 for u in shared):
            shared.append(z)
    ok = len(shared) == len(rates) and all(abs(a - b) <= bar for a, b in zip(shared, rates))
    show = lambda v: " ".join(f"{z.real:+.5f}{z.imag:+.4f}i" for z in v) or "none"
    say(f"{'ok  ' if ok else 'FAIL'} D {bg.D:.5g} {vw.TYPE} l {l}: above 0 and shared {len(shared)}: {show(shared)}; time domain {len(rates)}: {show(rates)}")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if new:
                w.writerow(["D", "type", "l", "grids", "above_zero", "re", "im_folded", "re_time_domain", "im_time_domain", "pass", "mutate"])
            for i in range(max(len(shared), len(rates), 1)):
                z, t = (v[i] if i < len(v) else None for v in (shared, rates))
                cells = ["" if u is None else f"{f:.6f}" for u in (z, t) for f in ((0, 0) if u is None else (u.real, u.imag))]
                w.writerow([f"{bg.D:.5g}", vw.TYPE, l, KW["grids"].replace(",", " "), len(shared)] + cells + [int(ok), MUT or ""])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if not ARGS:
        sys.exit(__doc__)
    if ARGS[0] == "sw":
        run_scalar_waves([v for v in sys.argv[1:] if v != "sw" and not v.startswith(("--xcone", "--wrongl"))])
        sys.exit(0)
    sys.exit({"state": cmd_state, "road": cmd_road, "sample": cmd_sample, "shiftbg": cmd_shiftbg, "score": cmd_score, "collect": cmd_collect, "verdict": cmd_verdict, "count": cmd_count, "spectrum": cmd_spectrum}[ARGS[0]]())
