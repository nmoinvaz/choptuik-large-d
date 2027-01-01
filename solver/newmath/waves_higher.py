#!/usr/bin/env python3
"""waves_higher.py: test waves of angular number l on the echoing solutions 1, 2 and 3 from their .rts states (#1335; notes/WAVES_HIGHER.md).

An .rts state holds the metric (e^(-zeta) = rho r / xi, rho = mu + xi (omega_1 - omega_2^+ - omega_2^-) / 2)
    g = e^(-2 zeta) [d xi^2 / mu^2 - (2 xi / mu) d xi dt - (1 - xi^2) dt^2] + r^2 dOmega_n.
The rays need only rho (light_rays_higher.py sample: a = alpha = rho / mu in x = xi), since they do not see the factor r^2.  Waves do.  So `sample` takes a state to the
polar gauge of light_rays.py and ring_waves.py, ds^2 = -alpha^2 dt_p^2 + a^2 dr^2 + r^2 dOmega_n with x = r / (-t_p) and the light cone xi = 1 at x = 1:
    r = xi e^(-zeta) / rho,     a^-2 = (nabla r)^2 = [mu^2 Qx^2 - xi^2 (Qt + mu Qx)^2] / rho^2,     Qx = xi d ln r / d xi,  Qt = d ln r / d t,
and a slice t = T(xi) of constant t_p is a curve of nabla r, d T / d xi = -xi (Qt + mu Qx) / (mu [mu Qx - xi^2 (Qt + mu Qx)]), with
d zeta / d xi = (omega_3^+ + omega_3^-) / (2 mu),  d zeta / d t = mu + [(omega_3^+ - omega_3^-) - xi (omega_3^+ + omega_3^-)] / 2.
At xi = 1, x = 1 fixes -t_p = r, and along the slice x = r(xi) / r(1); c = alpha / a comes from x c_x = (n - 1) c (a^2 - 1) with c(1) = 1.
The sample has the format of `light_rays.py sample` (F (5, Nq + 1, N): rows 2 and 3 are a and c), so ring_waves.py and light_rays.py read it unchanged.

    waves_higher.py sample STATE.rts ... --out=DIR [--Nq=1600] [--Nt=512] [--NX=192] [--mutate=a|flat]
        writes DIR/NAME_nqNN.npz.  c is the integral of (n - 1) (a^2 - 1) d ln x along each slice.  Each sample is checked three times.  (i) The state: c at the center from
        that slicing equation against c at the center from the lapse of the time map, rho(1) e^Z(1) / (d tau_p / d t), to 1e-4; the two share the slices and not the
        Einstein equation, and a state that breaks the constraints fails it.  (ii) The sample: the Chebyshev series through its a and c, between the x nodes, against
        the slices themselves, to 1e-4.  (iii) The top eighth of the harmonics of a and c in tau below 1e-4 of the largest.  Exit 1 when one fails.  --mutate=flat drops r's factor (a = rho / mu, c = 1, x = xi: the rays' frame), --mutate=a scales
        a^2 - 1 by 1.01; both must fail.
    waves_higher.py shift SAMPLE.npz --out=DIR [--by=0.01]    the control background: a - 1 and c scaled by 1 + by
    waves_higher.py compare SAMPLE.npz STATE_NAME [--mutate=a]   a and c against wave_second.py's reading of the stored polar state STATE_NAME of hp/data/lowD_states
        (solution 1; the phase of tau is fitted), to 1e-6, and the half echo to 1e-5 (relative)
    waves_higher.py road RATES.csv ... [--out=CSV]     the leading rate of each file (of ring_waves.py on a sample of solution 1) against ring_waves_rates.csv, |difference|
        of the complex rates to 0.005.  Exit 1 when one is over it, as the runs on a `shift` sample, on a --mutate=flat sample and with ring_waves --mutate=noang are
    waves_higher.py echo STATE.rts ... --solution=K [--out=CSV] [--mutate=delta]    Delta of each state against the best row of hp/data/solutions_all_D.csv at its D, to 1e-5;
        a state at a D with no row is listed and not compared

    waves_higher.py own SAMPLE.npz ... [--diss=5] [--cfl=0.8] [--out=CSV] [--mutate=a1]    the field of the solution as its own l = 0 wave, and the constant, from all the
        eigenvalues of the half-echo map (cmd_own).  --mutate=a1 (a^2 = 1 in the equation's terms) must fail

    waves_higher.py forecast --out=CSV                 written before any wave on solutions 2 and 3: where growth ends for l = 2 to 32 (from solution 1's approach to its ring
        end, and from the stored rings alone), and the largest rate the rings of solution 2 give at D 3.43 and 3.53

    waves_higher.py rings4 DIR --out=CSV --work=DIR2 [--mutate=state]    the last pair of rings of solution 4 and the complex ring above it (cmd_rings4); DIR holds the
        window samples of light_rays_higher.py sample --Nq=200 and ring_map.py window --lo=0.06 --X=0.45
    waves_higher.py forecast4 RINGS4.csv --out=CSV     written before any wave on solution 4: where growth ends by the rings alone and by solution 3's distances from its ring end

    waves_higher.py collect RUN.csv ... --out=CSV [--bygrid] [--ranks=N] [--off-cone]    ranks 1 and 2 of ring_waves.py's runs on samples named sK_D<D>; --bygrid keeps one row for each grid,
        damping, inner edge, time step and --xs; --off-cone leaves out the modes whose |W| peaks at x > 0.5
    waves_higher.py known RUN.csv --value=RE,IM [--tol=1e-3] [--case=NAME] [--out=CSV]    the leading rate of a run of ring_waves.py against a known one; exit 1 when it is farther
    waves_higher.py ends RATES.csv --out=CSV [--limit=CSV] [--swap=RATES.csv]    the D where the leading rate of each l changes sign, and the limit of those D in l;
        --swap takes solution 2's rates from a second table where it has them
    waves_higher.py score ENDS.csv RATES.csv --out=CSV  the forecast against the ends and the rates

    waves_higher.py part SAMPLE.npz L --part=main|grid|dt|xmin --dir=DIR [--ntop=3]    one of the four runs of `ring_waves.py rates` at these settings, saved with its modes
        (--ntop=1 stops when the leading rate stands still, as every run at l = 64 does; --iters=N caps them; a part started again goes on from its saved block)
    waves_higher.py join SAMPLE.npz L --dir=DIR --csv=OUT [--nochecks] [--ranks=N]      the rows of `ring_waves.py rates` from those parts

    waves_higher.py spectrum SAMPLE.npz L --out=CSV [--kappa=6] [--degrees=]    all eigenvalues of the second program from the right, smooth or not
    waves_higher.py agree --spectra=A.csv,B.csv,C.csv --rings=R.csv,... --out=CSV [--smooth]    the second program's leading mode, converged in degree and step, against ring_waves.py's per grid
    waves_higher.py onsets AGREE.csv RATES.csv ... --out=CSV [--solution=K]    where growth ends on each grid of both programs
    waves_higher.py ends4 ONSETS.csv --out=CSV         one end per solution and l over the grids of ring_waves.py with damping 1000
    waves_higher.py limit4 ENDS.csv ENDS4.csv --out=CSV    the limit in l on solutions 3 and 4 by the fits of `ends`
    waves_higher.py gather OUT.csv IN.csv ...          the rows of several CSVs with one header in one table
    waves_higher.py resolve PART.npz --out=CSV [--kappa=6] [--degrees=]    where the mode of a `part` file sits, and how well the second program's basis holds it
    waves_higher.py residual SAMPLE.npz PART.npz --out=CSV [--mutate=l|speed]    that mode carried over half an echo by wave_second.py's operator

    waves_higher.py second SAMPLE.npz L --rates=RATES.csv [--out=CSV] [--kappa=6] [--degrees=96,128] [--nt=1600] [--mutate=speed]
        wave_second.py's leading smooth mode on the same sample against ring_waves.py's, to 5e-3.  --mutate=speed (its x derivative times 1.02) must fail

The CSV files and the commands that write them, from this folder (R = a folder of runs; the states of solutions 1 to 3 are raw inputs):
    waves_higher.py road R/road_l4.csv R/road_l8.csv --out=waves_higher_road.csv
    waves_higher.py forecast64 --out=waves_higher_forecast64.csv
    waves_higher.py forecast --out=waves_higher_forecast.csv     (as written before the runs: its rows at D 3.43125 came from a ring table since corrected)
    waves_higher.py collect R/s*/*.csv R3/join/*.csv --out=waves_higher_rates.csv     (the runs of `ring_waves.py rates`, one csv each, later runs after earlier ones; R is
        the raw folder I1335-waves2-surface, its list R/runs.txt, and R3 the folder I1335-waves3-surface, whose join/ holds the rows of the runs made in parts)
    waves_higher.py collect R3/rw/*.csv --bygrid --out=waves_higher_rates_grids.csv     (`ring_waves.py rates --xmin=0.001 --cfl=0.2 --dxi=... --nochecks` on solution 3 at l = 16 and 32 and
        one point of solution 2 at l = 64, some with --diss=100, two with half the time step or half the inner edge)
    waves_higher.py gather waves_higher_spectrum.csv R3/s1/spectrum*.csv R3/s1/[0-2]*.csv     (each file one `spectrum` run, its command in R3/logs)
    waves_higher.py gather waves_higher_resolve.csv R3/s1/resolve.csv
    waves_higher.py gather waves_higher_residual.csv R3/s1/residual*.csv
    waves_higher.py gather waves_higher_agree.csv R3/s1/agree_r2*.csv     (the `agree` runs, their spectra named in R3/README.md)
    waves_higher.py onsets waves_higher_agree.csv waves_higher_rates.csv waves_higher_rates_grids.csv --solution=3 --out=waves_higher_onsets.csv
    waves_higher.py collect R/d*/*.csv --out=waves_higher_rates_diss0.csv     (runs with ring_waves.py's damping off: --diss=0 --nochecks)
    waves_higher.py ends waves_higher_rates.csv --out=waves_higher_ends.csv --limit=waves_higher_limit.csv
    waves_higher.py score waves_higher_ends.csv waves_higher_rates.csv --out=waves_higher_score.csv
    waves_higher.py rings4 R4/ring/w --work=R4/ring/interp --out=waves_higher_rings4.csv     (R4 = the raw folder I1335-waves4-surface; the states of solution 4 at D 3.8 to 4.6
        are the files fine128b/D.rts of I1326-low4-mm5/s4walk, copied as st/s4_D<D>.rts)
    waves_higher.py forecast4 waves_higher_rings4.csv --out=waves_higher_forecast4.csv
    waves_higher.py ringrates4 waves_higher_rings4.csv --out=waves_higher_ringrates4.csv
    waves_higher.py echo R4/st/s4_*.rts --solution=4 --out=waves_higher_echo_s4.csv     (the stored states and R4/states/s4_*.rts, solved between them)
    waves_higher.py known R4/rw/s3_D4.1_l16_dxi0.0075.csv --value=0.1816,0.0501 "--case=solution 3, D 4.1, l 16" --out=waves_higher_known4.csv     (one line
        per case; the controls append theirs)
    waves_higher.py collect R4/rw/*.csv --bygrid --ranks=4 --out=waves_higher_rates4.csv     (solutions 3 and 4, most with --diss=1000)
    waves_higher.py collect R4/rw/*.csv --bygrid --off-cone --out=waves_higher_lead4.csv
    waves_higher.py gather waves_higher_spectrum4.csv R4/spec/*.csv
    waves_higher.py agree --spectra=A.csv,B.csv,C.csv --rings=waves_higher_lead4.csv --smooth --diss=1000 --out=waves_higher_agree4.csv     (one line per point; the spectra
        of each are in R4/README.md)
    waves_higher.py onsets waves_higher_agree4.csv waves_higher_lead4.csv --out=waves_higher_onsets4.csv
    waves_higher.py ends4 waves_higher_onsets4.csv --out=waves_higher_ends4.csv
    waves_higher.py limit4 waves_higher_ends.csv waves_higher_ends4.csv --out=waves_higher_limit4.csv
    waves_higher.py score waves_higher_ends4.csv waves_higher_lead4.csv --forecast=waves_higher_forecast4.csv --out=waves_higher_score4.csv
    waves_higher.py ends waves_higher_rates.csv --swap=waves_higher_rates_grids.csv --out=waves_higher_ends_diss100.csv --limit=waves_higher_limit_diss100.csv
        (solution 2 with its damping 100 runs in place of the damping 5 ones)
    waves_higher.py echo R/s2/*.rts R3/s2/*.rts --solution=2 --out=waves_higher_echo_s2.csv
    waves_higher.py echo R/s3/*.rts R3/s3/*.rts R4/states/s3_*.rts --solution=3 --out=waves_higher_echo_s3.csv
    waves_higher.py own R/SAMPLE.npz ... --diss=0 --out=waves_higher_own.csv     (again with --diss=5, and one line each with --mutate=a1)
    waves_higher.py second R/SAMPLE.npz L --rates=waves_higher_rates.csv --out=waves_higher_second.csv     (one line per point; --mutate=speed appends the control's)

Solutions 5 and 6 are solved by the flow program (flow_period), and their backgrounds come from flow_polar.py (F = the raw folder I1335-waves56-surface; T = a table of
`flow_rings.py table` on the states F/README.md lists):
    flow_polar.py rt T/*.npz --out=F/win        the ring samples; s6_4 and s6_4.1 with --nf=2048 --floor=3e-10 --X=0.3 --Nq=240, s6_4.2 with
        --nf=2048 --floor=3e-11, s6_4.35 with --floor=3e-11.  s5_4 ... s6_5.25 are solutions 5 and 6 at that D, s4_4 and s4_4.5 the known case.  s6_4.1 is left out
        of F/win: its ring's trace changes by a factor of 1.8 between 18 and 14 radial terms, and `rings` fails on it
    flow_polar.py rings F/win/*.npz --csv=waves_higher_rings56.csv
    waves_higher.py forecast56 waves_higher_rings56.csv --out=waves_higher_forecast56.csv
    waves_higher.py ringrates56 waves_higher_rings56.csv waves_higher_rings4.csv --out=waves_higher_ringrates56.csv
    waves_higher.py collect F/rw/s*_D*.csv F/diag/s*.csv --bygrid --off-cone --max-res=1e-4 --out=waves_higher_lead56.csv     (`rates` with --cfl=0.2 --nochecks --xmin=0.0002
        --iters=12; diag/ holds the runs with --diss=10000 and with --xs=0.8, and solution 4 at D 4.2 with --diss=10000)
    waves_higher.py rates SAMPLE.npz L --csv=CSV [ring_waves.py's options]      `ring_waves.py rates` at the same bits in about half the time (fast_ring)
    waves_higher.py same SAMPLE.npz L [--mutate=cache]      one half echo both ways, bit for bit
    waves_higher.py known F/rw/s4_4.2_nq3600_l16_dxi0.0075_diss1000.csv --value=0.354067,0.200865 "--case=solution 4, D 4.2, l 16, flow state" --out=waves_higher_known56.csv

Needs numpy and scipy; float64 only, no 80-bit longdouble.
"""
import csv
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.append(os.path.join(HERE, "..", "rt"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
BAR_C0 = 1e-4          # c at the center, the two ways: first 1e-6, which solution 2's states of M 64 miss by their own truncation (to 6e-5 at D 3.38)
BAR_X = 1e-4           # a and c of the sample between its x nodes
BAR_TAU = 1e-4         # the top eighth of the Fourier harmonics of a and c in tau, against the largest
BAR_DELTA = 1e-5       # the echo of a state of M 96 against a stored one, as light_rays_higher.py inputs takes it
BAR_ROAD = 0.005       # |lambda - lambda of ring_waves_rates.csv|, lambda complex


def say(*v):
    print(*v, flush=True)


# ---------------------------------------------------------------- the fields of a state at any (t, xi)
class Fields:
    """rho, omega_3^+ - omega_3^- and (omega_3^+ + omega_3^-) / xi of a state, even in xi, as Chebyshev series in u = 1 - 2 xi^2 and Fourier series in t"""

    def __init__(self, path, NX=192):
        from rt_shoot_check import Eqs, unpack
        D, mu, M, nodes, cen, st, cone = unpack(path)
        self.D, self.mu, self.M, self.n = float(D), float(mu), M, float(D) - 2.0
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
            s = solve_ivp(q.rhs, (nodes[k], nodes[k + 1]), (st[k] if st[k] is not None else start).ravel(), method="DOP853", rtol=1e-13, atol=1e-13, dense_output=True)
            sol.append(s)
            start = s.y[:, -1].reshape(7, M)
        self.join = float(np.abs(start - ye).max())
        xi = np.sqrt((1 - np.cos(np.pi * np.arange(NX + 1) / NX)) / 2)
        pv = np.polynomial.polynomial.polyval
        Y = np.zeros((NX + 1, 7, M))
        for i, x in enumerate(xi):
            if x <= nodes[0]:
                Y[i] = np.array([pv(x, fc[j, :, 0]) for j in range(7)])
            elif x >= xc:
                Y[i] = np.array([pv(1 - x, fe[j, :-1, 0]) for j in range(7)])
            else:
                k = max(j for j in range(len(nodes) - 1) if nodes[j] <= x)
                Y[i] = sol[k].sol(x).reshape(7, M)
        w1, p2, m2, p3, m3 = (Y[:, j] for j in range(5))
        rho = self.mu + xi[:, None] * (w1 - p2 - m2) / 2
        d3 = p3 - m3
        with np.errstate(divide="ignore", invalid="ignore"):
            s3x = (p3 + m3) / xi[:, None]
        s3x[0] = fc[3, 1, 0] + fc[4, 1, 0]                      # the limit at the center: the first Taylor coefficient
        V = C.chebvander(np.cos(np.pi * np.arange(NX + 1) / NX), NX)
        fields = np.stack([rho, d3, s3x])                          # (3, NX + 1, M)
        coef = np.linalg.solve(V, fields.transpose(1, 0, 2).reshape(NX + 1, -1)).reshape(NX + 1, 3, M).transpose(1, 0, 2)
        fk = np.fft.rfft(coef, axis=2) / M                          # (3, NX + 1, M / 2 + 1)
        w = np.full(M // 2 + 1, 2.0)
        w[0] = 1.0
        w[-1] = 1.0
        fk = fk * w
        fk[:, :, -1] = fk[:, :, -1].real
        ncoef = int(np.max(np.nonzero(np.abs(fk).max((0, 2)) > 1e-15)[0])) + 1
        nk = int(np.max(np.nonzero(np.abs(fk).max((0, 1)) > 1e-16)[0])) + 1
        self.fk = fk[:, :ncoef, :nk]
        self.dfk = [C.chebder(self.fk[i], axis=0) for i in range(3)]
        self.k = np.arange(nk)
        self.tail = float(np.abs(fk[:, -8:]).max() / np.abs(fk).max())

    def at(self, t, xi):
        """rho, rho_t, rho_xi, d3, s3 / xi at the points (t[i], xi): arrays of the shape of t (one xi for all of them)"""
        u = 1 - 2 * xi * xi
        E = np.exp(1j * np.outer(t, self.k))                       # (nt, nk)
        T = C.chebvander(u, self.fk.shape[1] - 1).reshape(-1)
        v = np.einsum("j,fjk->fk", T, self.fk)
        dv = C.chebval(u, self.dfk[0]) * (-4 * xi)
        rho, d3, s3x = [(E @ v[i]).real for i in range(3)]
        rho_t = (E @ (v[0] * 1j * self.k)).real
        rho_x = (E @ dv).real
        return rho, rho_t, rho_x, d3, s3x


class Polar:
    """the slices of constant polar time through the points (t0[i], xi = 0), integrated to the light cone xi = 1"""

    def __init__(self, f):
        self.f = f
        self.mu = f.mu

    def terms(self, t, xi):
        """Qx, Qt, rho, d zeta / d xi, d zeta / d t at (t, xi)"""
        mu = self.mu
        rho, rho_t, rho_x, d3, s3x = self.f.at(t, xi)
        s3 = s3x * xi
        zx = s3 / (2 * mu)
        zt = mu + (d3 - xi * s3) / 2
        Qx = 1 - xi * zx - xi * rho_x / rho
        Qt = -zt - rho_t / rho
        return Qx, Qt, rho, zx, zt

    def slices(self, t0, rtol=1e-12):
        """dense solution in xi of (T, Z = zeta(T(xi), xi) - zeta(t0, 0), I = int_0 (a^2 - 1) d ln x) for all t0 at once"""
        m = len(t0)
        mu = self.mu

        def rhs(xi, y):
            T = y[:m]
            rho, rho_t, rho_x, d3, s3x = self.f.at(T, xi)
            s3 = s3x * xi
            zx = s3 / (2 * mu)
            zt = mu + (d3 - xi * s3) / 2
            Qx = 1 - xi * zx - xi * rho_x / rho
            Qt = -zt - rho_t / rho
            den = mu * (mu * Qx - xi * xi * (Qt + mu * Qx))
            if not np.all(den > 0):
                raise RuntimeError("a slice of constant polar time turns over at xi = %g" % xi)
            dT = -xi * (Qt + mu * Qx) / den
            dI = 0 * T
            if xi > 0:
                a2 = rho ** 2 / (mu ** 2 * Qx ** 2 - xi ** 2 * (Qt + mu * Qx) ** 2)
                dI = (a2 - 1) * (1 / xi - (rho_x + rho_t * dT) / rho - (zx + zt * dT))
            return np.concatenate([dT, zx + zt * dT, dI])

        s = solve_ivp(rhs, (0.0, 1.0), np.concatenate([t0, np.zeros(2 * m)]), method="DOP853", rtol=rtol, atol=rtol, dense_output=True)
        assert s.status == 0, s.message
        return s


def fourier_fit(v):
    """rfft coefficients of periodic samples on [0, 2 pi), for `fourier_at`"""
    n = v.shape[-1]
    F = np.fft.rfft(v, axis=-1) / n
    w = np.full(F.shape[-1], 2.0)
    w[0] = 1.0
    if n % 2 == 0:
        w[-1] = 1.0
    return F * w


def fourier_at(F, t, deriv=0):
    k = np.arange(F.shape[-1])
    E = np.exp(1j * np.outer(t, k)) * (1j * k) ** deriv
    return (E @ F).real


def tau_of_t(P, n):
    """tau_p(t0) = zeta(t0, 0) + Z(1) + ln rho at (T(1), 1) on n points of t0, and its mean rate (zeta(t0, 0) = int of mu + d3(t, 0) / 2)"""
    mu = P.mu
    t0 = 2 * np.pi * np.arange(n) / n
    s = P.slices(t0)
    T1, Z1 = s.y[:n, -1], s.y[n:2 * n, -1]
    rho1 = P.f.at(T1, 1.0)[0]
    F = fourier_fit(P.f.at(t0, 0.0)[3] / 2)
    rate = mu + F[0].real
    G = np.zeros_like(F)
    G[1:] = F[1:] / (1j * np.arange(1, F.shape[0]))
    z0 = rate * t0 + fourier_at(G, t0) - fourier_at(G, np.array([0.0]))[0]
    return t0, Z1 + np.log(rho1) + z0, rate


def dense_at(s, xi, m):
    """(T_j, Z_j, I_j) of the dense solution at its own xi_j, one per slice"""
    ts = s.t
    idx = np.clip(np.searchsorted(ts, xi, side="right") - 1, 0, len(ts) - 2)
    y = np.zeros(3 * m)
    for i in np.unique(idx):
        sel = np.nonzero(idx == i)[0]
        v = s.sol.interpolants[i](xi[sel])          # (3 m, len(sel))
        for q in range(3):
            y[q * m + sel] = v[q * m + sel, np.arange(len(sel))]
    return y


def point(f, y, xi, rho1, Z1, mu):
    """x, a^2 and d ln x / d xi on slice j at its own xi_j"""
    m = len(xi)
    T, Z = y[:m], y[m:2 * m]
    V = C.chebvander(1 - 2 * xi * xi, f.fk.shape[1] - 1)          # (m, nx)
    E = np.exp(1j * np.outer(T, f.k))                             # (m, nk)
    rho, d3, s3x = [np.einsum("mj,jk,mk->m", V, f.fk[i], E, optimize=True).real for i in range(3)]
    rho_t = np.einsum("mj,jk,mk->m", V, f.fk[0] * 1j * f.k, E, optimize=True).real
    rho_x = np.einsum("mj,jk,mk->m", V[:, :f.dfk[0].shape[0]], f.dfk[0], E, optimize=True).real * (-4 * xi)
    s3 = s3x * xi
    zx = s3 / (2 * mu)
    zt = mu + (d3 - xi * s3) / 2
    Qx = 1 - xi * zx - xi * rho_x / rho
    Qt = -zt - rho_t / rho
    x = xi * rho1 / rho * np.exp(Z1 - Z)
    a2 = rho ** 2 / (mu ** 2 * Qx ** 2 - xi ** 2 * (Qt + mu * Qx) ** 2)
    dT = -xi * (Qt + mu * Qx) / (mu * (mu * Qx - xi * xi * (Qt + mu * Qx)))
    dlnx = 1 / xi - (rho_x + rho_t * dT) / rho - (zx + zt * dT)
    return x, a2, dlnx


class Slices:
    """the slices at the nt equal steps of tau_p over half an echo, and a and c on them at any x"""

    def __init__(self, path, nt, NX=192):
        f = self.f = Fields(path, NX)
        P = self.P = Polar(f)
        mu = f.mu
        self.nt = nt
        nfine = max(2 * nt, 384)
        t0, tau, rate = tau_of_t(P, nfine)
        self.D2 = 2 * np.pi * rate                                # the period of a and c in tau_p: half an echo
        G = fourier_fit(tau - rate * t0)                          # periodic
        taus = tau[0] + self.D2 * np.arange(nt) / nt
        tf = 2 * np.pi * np.arange(-64, 20064) / 20000             # tau_p(t) can be far from linear: Newton starts from a fine table
        tj = np.interp(taus, rate * tf + fourier_at(G, tf), tf)
        for _ in range(20):
            miss = rate * tj + fourier_at(G, tj) - taus
            tj = tj - miss / (rate + fourier_at(G, tj, 1))
            if np.abs(miss).max() < 1e-13:
                break
        assert np.abs(miss).max() < 1e-11, "the time map is not inverted"
        dtau = rate + fourier_at(G, tj, 1)
        assert dtau.min() > 0, "tau_p is not monotone in t"
        s = self.s = P.slices(tj)
        self.Z1, self.I1 = s.y[nt:2 * nt, -1], s.y[2 * nt:, -1]
        self.rho1 = f.at(s.y[:nt, -1], 1.0)[0]
        self.c0_time = self.rho1 * np.exp(self.Z1) / dtau
        self.c0_miss = float(np.abs(np.exp(-(f.n - 1) * self.I1) / self.c0_time - 1).max())
        # x(xi) on a grid of xi: the start of the Newton for the xi of a given x
        self.xig = np.sqrt((1 - np.cos(np.pi * np.arange(801) / 800)) / 2)
        xg = np.array([self.direct(xi)[0] for xi in self.xig])
        xg[0] = 0.0
        assert np.all(np.diff(xg, axis=0) > 0), "x is not monotone along a slice"
        self.xg = xg

    def direct(self, xi):
        """x and a^2 on every slice at one xi"""
        nt, mu = self.nt, self.f.mu
        y = self.s.sol(xi)
        T, Z = y[:nt], y[nt:2 * nt]
        Qx, Qt, rho, zx, zt = self.P.terms(T, xi)
        return xi * self.rho1 / rho * np.exp(self.Z1 - Z), rho ** 2 / (mu ** 2 * Qx ** 2 - xi ** 2 * (Qt + mu * Qx) ** 2)

    def at(self, xs):
        """a and c at the points xs of [0, 1] on every slice: (len(xs), nt) each"""
        f, s, nt = self.f, self.s, self.nt
        a2, lnc = np.zeros((len(xs), nt)), np.zeros((len(xs), nt))
        start = np.array([np.interp(xs, self.xg[:, j], self.xig) for j in range(nt)]).T
        for i, xn in enumerate(xs):
            if xn == 0.0 or xn == 1.0:
                a2[i] = self.direct(float(xn))[1]
                lnc[i] = -(f.n - 1) * (self.I1 - (self.I1 if xn == 1.0 else 0 * self.I1))
                continue
            xi = start[i].copy()
            for _ in range(20):
                y = dense_at(s, xi, nt)
                x, a2v, dlnx = point(f, y, xi, self.rho1, self.Z1, f.mu)
                res = np.log(x / xn)
                if np.abs(res).max() < 1e-12:
                    break
                xi = np.clip(xi - res / dlnx, 1e-12, 1.0)
            assert np.abs(res).max() < 1e-10, "x(xi) is not inverted at x = %g: %.1e" % (xn, np.abs(res).max())
            # the last Newton residual, taken out to first order
            a2[i] = a2v
            lnc[i] = -(f.n - 1) * (self.I1 - y[2 * nt:] + (a2v - 1) * res)
        return np.sqrt(a2), np.exp(lnc)


OFF = 37                  # points between the nodes where the sample's interpolant is compared with the slices themselves


def interpolant_miss(sl, a, c, nq, scale_a):
    """the largest difference, between the nodes, of the Chebyshev series in u = 1 - 2 x^2 through the sample's a and c (as ring_waves.py reads it) from the slices"""
    u = np.cos(np.pi * np.arange(nq + 1) / nq)
    xs = np.sin(np.pi * (np.arange(OFF) + 0.5) / (2 * OFF)) ** 2 * 0.98 + 0.001          # crowded toward the center
    xs[:8] = np.linspace(0.0015, 0.02, 8)
    a_d, c_d = sl.at(xs)
    V = C.chebvander(u, nq)
    W = C.chebvander(1 - 2 * xs ** 2, nq)
    return float(max(np.abs(W @ np.linalg.solve(V, a) - np.sqrt(1 + scale_a * (a_d ** 2 - 1))).max(), np.abs(W @ np.linalg.solve(V, c) - c_d).max()))


def make_sample(path, nq, nt, NX=192, flat=False, scale_a=1.0):
    """a and c on the nodes x = sqrt((1 - cos(pi i / nq)) / 2) and nt equal steps of tau_p over half an echo; the two misses"""
    xnodes = np.sqrt((1 - np.cos(np.pi * np.arange(nq + 1) / nq)) / 2)
    if flat:
        f = Fields(path, NX)
        t = 2 * np.pi * np.arange(nt) / nt
        a = np.array([f.at(t, xi)[0] for xi in xnodes]) / f.mu
        return f, a, np.ones_like(a), 2 * np.pi * f.mu, np.inf, np.inf
    sl = Slices(path, nt, NX)
    f = sl.f
    a, c = sl.at(xnodes)
    a = np.sqrt(1 + scale_a * (a ** 2 - 1))
    miss = sl.c0_miss
    if scale_a != 1.0:          # c again by the slicing equation from the scaled a: ln c is linear in a^2 - 1
        c = c ** scale_a
        miss = float(np.abs(c[0] / sl.c0_time - 1).max())
    return f, a, c, sl.D2, miss, interpolant_miss(sl, a, c, nq, scale_a) if scale_a == 1.0 else np.inf


def tau_tail(v):
    """the largest amplitude of the top eighth of the Fourier harmonics in tau, over the largest of all but the mean"""
    F = np.abs(np.fft.rfft(v, axis=1))[:, 1:]
    return float(F[:, -F.shape[1] // 8:].max() / F.max())


def cmd_sample():
    nq, nt = int(KW.get("Nq", 1600)), int(KW.get("Nt", 512))
    os.makedirs(KW["out"], exist_ok=True)
    bad = False
    for path in ARGS[1:]:
        f, a, c, D2, miss, imiss = make_sample(path, nq, nt, int(KW.get("NX", 192)), flat=MUT == "flat", scale_a=1.01 if MUT == "a" else 1.0)
        F = np.zeros((5, nq + 1, 2 * nt))
        F[2] = np.tile(a, 2)
        F[3] = np.tile(c, 2)
        om = np.pi / D2                                           # Delta = 2 D2 = 2 pi / om
        name = os.path.basename(path)[:-4]
        out = os.path.join(KW["out"], "%s%s_nq%d.npz" % (name, "_" + MUT if MUT else "", nq))
        np.savez(out, F=F, om=om, n=f.n, gauge="polar", D=f.D, c0_miss=miss, x_miss=imiss, source=name)
        tail = max(tau_tail(a[1:]), tau_tail(c))
        ok = miss < BAR_C0 and imiss < BAR_X and tail < BAR_TAU
        bad |= not ok
        say("%s %s D %.6g M %d: Delta %.12f, a in %.6f..%.6f, c(0) %.6f..%.6f, c(0) slicing against time map %.1e (bar %.0e), between the x nodes %.1e (bar %.0e), tau-series tail %.1e (bar %.0e), series join %.1e"
            % ("ok  " if ok else "FAIL", out, f.D, f.M, 2 * D2, a.min(), a.max(), c[0].min(), c[0].max(), miss, BAR_C0, imiss, BAR_X, tail, BAR_TAU, f.join))
    return 1 if bad else 0


def cmd_shift():
    os.makedirs(KW["out"], exist_ok=True)
    by = float(KW.get("by", 0.01))
    for path in ARGS[1:]:
        z = dict(np.load(path))
        F = z["F"].copy()
        F[2] = 1 + (1 + by) * (F[2] - 1)
        F[3] = (1 + by) * F[3]
        z["F"] = F
        out = os.path.join(KW["out"], os.path.basename(path)[:-4] + "_shift.npz")
        np.savez(out, **z)
        say("wrote", out)
    return 0


def cmd_compare():
    """a and c against wave_second.py's own reading of a stored polar state (another gauge map, another program)"""
    keep = sys.argv
    sys.argv = sys.argv[:1]
    sys.path.insert(0, HERE)
    import wave_second as W
    sys.argv = keep
    from scipy.optimize import minimize_scalar
    z = np.load(ARGS[1])
    F, om = z["F"], float(z["om"])
    bg = W.Background(ARGS[2])
    nq = F.shape[1] - 1
    xs = np.sqrt((1 - np.cos(np.pi * np.arange(nq + 1) / nq)) / 2)
    sel = np.arange(4, nq + 1, max(1, nq // 24))
    tab = bg.table(xs[sel])                                       # (len, 4, M) on the half grid theta_j = pi j / M of one echo
    M = tab.shape[2]
    T = np.pi / om                                                # half an echo of the sample
    say("half echo: sample %.12f, stored state %.12f, relative %.1e" % (T, bg.T, abs(T - bg.T) / bg.T))
    Fa = np.fft.rfft(F[2][sel], axis=1) / F.shape[2]
    Fc = np.fft.rfft(F[3][sel], axis=1) / F.shape[2]
    w = np.full(Fa.shape[1], 2.0)
    w[0] = w[-1] = 1.0
    k = np.arange(Fa.shape[1])
    a_st, c_st = tab[:, 2], tab[:, 3]
    scale = 1.01 if MUT == "a" else 1.0

    def miss(shift):
        th = 2 * np.pi * np.arange(M) / M
        E = np.exp(1j * np.outer(th / 2 + shift, k))
        a, c = ((Fa * w) @ E.T).real, ((Fc * w) @ E.T).real
        return float(max(np.abs(1 + scale * (a - 1) - a_st).max(), np.abs(c - c_st).max()))

    s0 = min(np.linspace(0, 2 * np.pi, 721), key=miss)
    r = minimize_scalar(miss, bounds=(s0 - 0.02, s0 + 0.02), method="bounded", options=dict(xatol=1e-12))
    err = miss(r.x)
    ok = err < 1e-6 and abs(T - bg.T) / bg.T < BAR_DELTA
    say("%s a and c at %d x against %s: largest difference %.1e (bar 1e-6) at phase shift %.6f" % ("ok  " if ok else "FAIL", len(sel), ARGS[2], err, r.x))
    return 0 if ok else 1


def cmd_road():
    """rates of ring_waves.py on a background made from an .rts state against the stored rates of ring_waves_rates.csv at the same D and l"""
    stored = {(r["D"], r["l"]): r for r in csv.DictReader(open(os.path.join(HERE, "ring_waves_rates.csv"))) if r["rank"] == "1" and not r["mutate"]}
    bad, out = False, []
    for path in ARGS[1:]:
        name = os.path.basename(path)[:-4]
        first = [r for r in csv.DictReader(open(path)) if r["rank"] == "1"]
        if not first:
            bad = True
            say("FAIL %s: no row of rank 1" % name)
        for r in first:
            s = stored[r["D"], r["l"]]
            dre, dim = float(r["re"]) - float(s["re"]), float(r["im_folded"]) - float(s["im_folded"])
            ok = abs(complex(dre, dim)) <= BAR_ROAD
            bad |= not ok
            say("%s %s D %s l %s: %+.6f %.6fi, stored %+.6f %.6fi, difference %+.1e %+.1ei"
                % ("ok  " if ok else "FAIL", name, r["D"], r["l"], float(r["re"]), float(r["im_folded"]), float(s["re"]), float(s["im_folded"]), dre, dim))
            out.append([name, r["D"], r["l"], r["re"], r["im_folded"], s["re"], s["im_folded"], "%.2e" % dre, "%.2e" % dim, "yes" if ok else "no"])
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["run", "D", "l", "re", "im_folded", "re_stored", "im_stored", "d_re", "d_im", "within_0.005"])
            w.writerows(out)
    return 1 if bad else 0


LS = (2, 4, 8, 16, 32)
RING_END = {1: 3.4627, 2: 3.7412, 3: 3.87042, 4: 3.92746}     # where the last pair of rings meets: RING_END.md (1, 2), RING_MAP.md section 5 (3), ring_resonance_blind.csv (4)


def table(name):
    return list(csv.DictReader(open(os.path.join(HERE, name))))


def half_echo_of(sol, D):
    """T = Delta / 2, linear in D between the stored best rows"""
    r = sorted((float(a["D"]), float(a["Delta"])) for a in table(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")) if a["solution"] == str(sol) and a["best"] == "1" and a["Delta"])
    return float(np.interp(D, [d for d, _ in r], [v for _, v in r])) / 2


def ring_rate(D, l, T, turns_im, trace):
    """the rate a closed ray gives a wave with l lobes (RING_MAP.md section 4): (D - 2) / 2 - (L |Im angle| + |Im w| / 2) / T, L = l + (D - 3) / 2, 2 cos w = trace"""
    w = np.arccos(complex(trace) / 2)
    return (D - 2) / 2 - ((l + (D - 3) / 2) * 2 * np.pi * abs(turns_im) + abs(w.imag) / 2) / T


def ring_rows(sol):
    """(D, pair, turns_im, trace) of every stored ray of this solution, real and complex"""
    out = []
    for name in ("ring_map_above.csv", "ring_map_above_lower.csv"):
        for r in table(name):
            if r["solution"] == str(sol) and r["radial_terms"] == "45":
                pair = r.get("pair") or "last"
                out.append((float(r["D"]), pair, float(r["turns_im"]), complex(float(r["trace_re"]), float(r["trace_im"]))))
    return out


def cmd_forecast():
    """written before any wave on solution 2 or 3: (A) where growth ends from the ring's end and solution 1's approach to its own, (B) from the rings alone, and the
    largest rate the rings give at D 3.43 and 3.53"""
    end1 = {int(r["l"]): float(r["D"]) for r in table("wave_second_zeros.csv") if r["quantity"] == "growth ends"}
    end1.update({int(r["l"]): float(r["D_end"]) for r in table("wave_lobes_zeros.csv") if int(r["l"]) == 32})
    out = []
    for sol in (2, 3):
        for l in LS:
            out.append([sol, "shift of solution 1", "growth ends at D", l, "", "%.4f" % (RING_END[sol] + end1[l] - RING_END[1])])
        rows = sorted([v for v in ring_rows(sol) if v[1] == "last" and v[0] >= RING_END[sol] - 0.001], key=lambda v: v[0])
        for l in LS:
            f = {D: ring_rate(D, l, half_echo_of(sol, D), ti, tr) for D, _, ti, tr in rows}
            Ds = sorted(f)
            k = next((i for i in range(1, len(Ds)) if f[Ds[i - 1]] > 0 >= f[Ds[i]]), None)
            how = "between two rings of the table"
            if k is None:
                k, how = len(Ds) - 1, "linear beyond the table's last D"
            a, b = Ds[k - 1], Ds[k]
            zero = a + f[a] * (b - a) / (f[a] - f[b])
            out.append([sol, "rings alone, " + how, "growth ends at D", l, "", "%.4f" % zero])
    for D in (3.43125, 3.53125):
        rays = [v for v in ring_rows(2) if abs(v[0] - D) < 1e-6]
        real = list(csv.DictReader(open(os.path.join(HERE, "ring_map_branches.csv"))))
        rays += [(float(r["D"]), "real " + r["ray"], 0.0, complex(float(r["trace"]), 0)) for r in real if r["solution"] == "2" and abs(float(r["D"]) - D) < 1e-3 and r["pair"] == "last"]
        for l in LS:
            out.append([2, "rings alone", "largest rate", l, "%.5f" % D, "%.4f" % max(ring_rate(D, l, half_echo_of(2, D), v[2], v[3]) for v in rays)])
    write_table(KW["out"], ["solution", "forecast", "quantity", "l", "D", "value"], out)
    for r in out:
        say(*r)
    return 0


# ---------------------------------------------------------------- solution 4: the forecast from the light rings alone
LS4 = (4, 8, 16, 32, 64)
ABOVE4 = (3.93, 3.932, 3.935, 3.94, 3.945, 3.95, 3.96, 3.97, 3.98, 4.0, 4.025, 4.05, 4.075, 4.1, 4.15, 4.2, 4.25, 4.3, 4.35, 4.4, 4.45, 4.5, 4.55, 4.6)
RING_HEAD = ["solution", "D", "kind", "sample", "radial_terms", "x_re", "x_im", "y_re", "y_im", "turns_re", "turns_im", "trace_re", "trace_im", "det_minus_1", "x_path_min", "x_path_max"]


def cmd_rings4():
    """the last pair of rings of solution 4 from D 3.8 up to its merger and the complex ring above it, on window samples (ring_map.py's Bg and newton):
    rings4 DIR --out=CSV --work=DIR2 [--mutate=state].  Checks, exit 1 when one fails: the traces at D 3.9 are those of ring_resonance_blind.csv to 1e-3 (relative),
    |det - 1| below 1e-5, the two cuts of the radial series (45 and 30 terms) agree in the trace to 0.01 (of its size, or absolutely below 1), and a real ray stays
    inside the window.  --mutate=state takes the sample of D 4.1 as that of D 3.9 and must fail"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import ring_map as M
    sys.argv = argv
    files = {}
    for name in os.listdir(ARGS[1]):
        if name.startswith("s4_D") and name.endswith("_nq200_lo0.06_X0.45.npz"):
            files[float(name[4:].split("_nq")[0])] = os.path.join(ARGS[1], name)
    if MUT == "state":
        files[3.9] = files[4.1]
    os.makedirs(KW["work"], exist_ok=True)
    rows, bad = [], []

    def sample(D):
        if D in files:
            return files[D], "state"
        near = sorted(files, key=lambda d: abs(d - D))[:3]
        path = os.path.join(KW["work"], "interp_s4_D%.5f.npz" % D)
        np.savez(path, **M.interpolate([files[d] for d in near], D))
        return path, "quadratic in D through " + " ".join("%g" % d for d in sorted(near))

    def solve(D, z, kind):
        path, how = sample(D)
        traces, out = [], None
        for terms in (45, 30):
            bg = M.Bg(path, terms=terms)
            r = M.newton(bg, z if out is None else out, 0.0, 200)
            if r is None:
                bad.append("D %g %s terms %d: no ring" % (D, kind, terms))
                return out
            if np.isrealobj(z) and not (bg.lo <= r["xmin"] and r["xmax"] <= bg.X):
                bad.append("D %g %s: the ray leaves the window" % (D, kind))
            if abs(r["det"] - 1) > 1e-5:
                bad.append("D %g %s: det - 1 = %.1e" % (D, kind, abs(r["det"] - 1)))
            traces.append(complex(r["trace"]))
            x, y, turns, tr = complex(r["x"]), complex(r["y"]), complex(r["turns"]), complex(r["trace"])
            rows.append([4, "%.8g" % D, kind, how, terms] + ["%.10g" % v for v in (x.real, x.imag, y.real, y.imag, abs(turns.real), turns.imag, tr.real, tr.imag)]
                        + ["%.1e" % abs(r["det"] - 1), "%.5f" % r["xmin"], "%.5f" % r["xmax"]])
            if out is None:
                out = np.array([r["x"], r["y"]])
        cut = abs(traces[0] - traces[1]) / max(1.0, abs(traces[0]))
        if cut > 0.01:
            bad.append("D %g %s: the two cuts differ by %.1e in the trace" % (D, kind, cut))
        say("D %-6g %-8s x %s trace %s, cuts differ %.1e" % (D, kind, np.round(out[0], 6), np.round(traces[0], 4), cut))
        return out

    stored = {r["side"]: r for r in table("ring_resonance_blind.csv") if r["kind"] == "ring" and abs(float(r["D"]) - 3.9) < 1e-9}
    pair = []
    for side, kind in (("period doubled", "lower"), ("unstable", "outer")):
        z = solve(3.9, np.array([float(stored[side]["x"]), float(stored[side]["y"])]), kind)
        if z is None:
            continue
        tr = float([r for r in rows if r[2] == kind][0][11])
        if abs(tr / float(stored[side]["trace"]) - 1) > 1e-3:
            bad.append("D 3.9 %s: trace %.4f against %s of ring_resonance_blind.csv" % (kind, tr, stored[side]["trace"]))
        pair.append(z)
    if bad:
        for b in bad:
            say("FAIL", b)
        return 1

    def real_side(Ds, start):
        done = [(3.9, start)]
        for D in Ds:
            if len(done) > 1:
                (Da, a), (Db, b) = done[-2:]
                guess = b + (b - a) * (D - Db) / (Db - Da)
            else:                                    # the first step: half the distance of the two rays falls as the root of the distance to the merger
                Db, b = done[-1]
                mid = b.mean(axis=0)
                guess = mid + (b - mid) * np.sqrt((RING_END[4] - D) / (RING_END[4] - Db))
            got = [solve(D, guess[i], ("lower", "outer")[i]) for i in (0, 1)]
            if any(g is None for g in got):
                break
            done.append((D, np.array([g.real for g in got])))
        return done

    start = np.array([p.real for p in pair])
    real_side((3.875, 3.85, 3.825, 3.8), start)
    up = real_side((3.91, 3.92), start)
    (Da, a), (Db, b) = up[-2:]
    qa, qb = ((a[1, 0] - a[0, 0]) / 2) ** 2, ((b[1, 0] - b[0, 0]) / 2) ** 2
    Dm = Db + qb * (Db - Da) / (qa - qb)
    say("the real pair ends at D %.5f (ring_resonance.py: %.5f)" % (Dm, RING_END[4]))
    if abs(Dm - RING_END[4]) > 2e-3:
        bad.append("the merger is at D %.5f" % Dm)
    sign = np.sign(b[1] - b[0])
    base, slope = b.mean(axis=0), (b.mean(axis=0) - a.mean(axis=0)) / (Db - Da)
    rate = (((a[1] - a[0]) / 2) ** 2 - ((b[1] - b[0]) / 2) ** 2) / (Db - Da)
    done = []
    for D in ABOVE4:
        sq = np.sqrt(D - Dm)
        if len(done) > 1:
            (s1, z1), (s2, z2) = done[-2:]
            z = z2 + (z2 - z1) * (sq - s2) / (s2 - s1)
        else:
            z = base + slope * (D - Db) - 1j * sign * np.sqrt(np.abs(rate)) * sq
        got = solve(D, z, "complex")
        if got is None:
            break
        done.append((sq, got))
    write_table(KW["out"], RING_HEAD, rows)
    for b_ in bad:
        say("FAIL", b_)
    say("wrote %s: %d rows, %d checks failed" % (KW["out"], len(rows), len(bad)))
    return 1 if bad else 0


def cmd_forecast4():
    """written before any wave on solution 4: where growth ends (A) by the ring formula of RING_MAP.md section 4 on waves_higher_rings4.csv alone, and (B) by solution 3's
    distances from its own ring end (waves_higher_ends.csv), moved to solution 4's: forecast4 RINGS4.csv --out=CSV.  Solution 3 has ends at l = 16 and 32 only; (B)
    at l = 4, 8 and 64 takes their ratio per doubling of l and is not scored.  Bars, those of the forecast of solutions 2 and 3: 0.05 in D for (A), 0.02 for (B)"""
    rings = {}
    for r in csv.DictReader(open(ARGS[1])):
        if r["radial_terms"] == "45" and r["kind"] == "complex":
            rings[float(r["D"])] = (float(r["turns_im"]), complex(float(r["trace_re"]), float(r["trace_im"])))
    Ds = sorted(rings)
    out = []
    for l in LS4 + (128,):
        f = [ring_rate(D, l, half_echo_of(4, D), *rings[D]) for D in Ds]
        k = next((i for i in range(1, len(Ds)) if f[i - 1] > 0 >= f[i]), None)
        how = "between two rings of the table"
        if k is None:
            assert f[-1] > 0 and f[-1] < f[-2], "l %d: the ring's rate neither crosses zero nor falls at the table's end" % l
            k, how = len(Ds) - 1, "linear beyond the table's last D"
        zero = Ds[k - 1] + f[k - 1] * (Ds[k] - Ds[k - 1]) / (f[k - 1] - f[k])
        out.append([4, "rings alone, " + how, "growth ends at D", l, "", "%.4f" % zero])
    end3 = {int(r["l"]): float(r["D_end"]) - RING_END[3] for r in table("waves_higher_ends.csv") if r["solution"] == "3" and r["D_end"]}
    ratio = end3[32] / end3[16]
    for l in LS4:
        dist = end3[l] if l in end3 else end3[16] * ratio ** (np.log2(l) - 4)
        out.append([4, "shift of solution 3" + ("" if l in end3 else ", extrapolated"), "growth ends at D", l, "", "%.4f" % (RING_END[4] + dist)])
    write_table(KW["out"], ["solution", "forecast", "quantity", "l", "D", "value"], out)
    for r in out:
        say(*r)
    return 0


def cmd_forecast56():
    """written before any wave on solutions 5 and 6: where growth ends at l = 8, 16 and 32, by the ring formula alone on the rank 0 ring (the smallest |Im turns|) at each D
    of waves_higher_rings56.csv, with the half echo of the flow solution, linear between the two D beside the crossing: forecast56 RINGS56.csv --out=CSV.  Bar 0.05 in D"""
    rings = {}
    for r in csv.DictReader(open(ARGS[1])):
        if r["rank"] == "0":
            rings[(int(r["solution"]), float(r["D"]))] = (float(r["half_echo"]), float(r["turns_im"]), complex(float(r["trace_re"]), float(r["trace_im"])))
    out = []
    for sol in (5, 6):                                      # the rows of solution 4 are the known case of `flow_polar.py rings`
        Ds = sorted(D for s, D in rings if s == sol)
        for l in (8, 12, 16, 32):
            f = [ring_rate(D, l, *rings[(sol, D)]) for D in Ds]
            k = next((i for i in range(1, len(Ds)) if f[i - 1] > 0 >= f[i]), None)
            assert k is not None and f[0] > 0, "solution %d, l %d: the ring's rate does not cross zero in the table" % (sol, l)
            zero = Ds[k - 1] + f[k - 1] * (Ds[k] - Ds[k - 1]) / (f[k - 1] - f[k])
            out.append([sol, "rings alone, between D %g and %g" % (Ds[k - 1], Ds[k]), "growth ends at D", l, "", "%.4f" % zero])
    write_table(KW["out"], ["solution", "forecast", "quantity", "l", "D", "value"], out)
    for r in out:
        say(*r)
    return 0


def ring_frequency(D, l, T, turns, trace):
    """the frequency beside ring_rate's rate: Re (L angle +- w / 2) / T, the sign for which the two imaginary parts add, folded into [0, pi / T]"""
    w = np.arccos(complex(trace) / 2)
    if w.imag * turns.imag < 0:
        w = -w
    z = (l + (D - 3) / 2) * 2 * np.pi * turns + w / 2
    import ring_waves as R
    return R.fold(1j * z.real / T, T).imag


def cmd_ringrates56():
    """the ring formula's rate and frequency on solutions 5 and 6 at each D of waves_higher_rings56.csv, beside the runs, and on solution 4 at D 4.2 from its stored ring as
    the control: ringrates56 RINGS56.csv RINGS4.csv --out=CSV"""
    rows = [r for r in csv.DictReader(open(ARGS[1])) if r["rank"] == "0" and r["solution"] in ("5", "6")]
    rows += [dict(r, solution="4", half_echo=half_echo_of(4, 4.2)) for r in csv.DictReader(open(ARGS[2])) if r["radial_terms"] == "45" and r["kind"] == "complex" and float(r["D"]) == 4.2]
    out = []
    for l in (8, 12, 16, 32):
        for r in rows:
            D, T = float(r["D"]), float(r["half_echo"])
            turns, trace = complex(float(r["turns_re"]), float(r["turns_im"])), complex(float(r["trace_re"]), float(r["trace_im"]))
            out.append([r["solution"], l, r["D"], "%+.4f" % ring_rate(D, l, T, turns.imag, trace), "%.4f" % ring_frequency(D, l, T, turns, trace)])
    write_table(KW["out"], ["solution", "l", "D", "re", "im_folded"], out)
    say("%d rates" % len(out))
    return 0 if out else 1


def cmd_ringrates4():
    """the ring formula's rate on solution 4 at each D of waves_higher_rings4.csv from 4.1 to 4.5, beside the runs: ringrates4 RINGS4.csv --out=CSV"""
    out = [[4, l, "%.8g" % D, "%+.4f" % ring_rate(D, l, half_echo_of(4, D), float(r["turns_im"]), complex(float(r["trace_re"]), float(r["trace_im"])))]
           for l in (16, 32) for r in csv.DictReader(open(ARGS[1])) if r["radial_terms"] == "45" and r["kind"] == "complex" for D in [float(r["D"])] if 4.1 - 1e-9 <= D <= 4.5 + 1e-9]
    write_table(KW["out"], ["solution", "l", "D", "re"], out)
    for r in out:
        say(*r)
    return 0 if out else 1


def write_table(path, head, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def cmd_echo():
    from rt_shoot import read
    rows = list(csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))))
    bad = False
    out = []
    sol = int(KW["solution"])
    for path in ARGS[1:]:
        h, z = read(path)
        s = z.sum(axis=0)
        M = h["M"]
        mu = float(s[-1])
        Delta = 4 * np.pi * mu + 2 * np.pi * s[M:2 * M].mean()
        if MUT == "delta":
            Delta *= 1 + 1e-4
        D = float(h["D"]) + float(h.get("D_lo", 0.0))
        m = [r for r in rows if r["solution"] == str(sol) and abs(float(r["D"]) - D) < 1e-9 and r["best"] == "1"]
        rel = abs(Delta - float(m[0]["Delta"])) / Delta if m else float("nan")
        ok = bool(m) and rel < BAR_DELTA
        bad |= bool(m) and not ok
        say("%s solution %d D %.10g %s: Delta %.12f, stored %s, relative %.1e" % ("ok  " if ok else "FAIL" if m else "none", sol, D, os.path.basename(path), Delta, m[0]["Delta"][:16] if m else "no row", rel))
        out.append([sol, "%.10g" % D, os.path.basename(path), M, "%.12f" % Delta, m[0]["Delta"][:18] if m else "", "%.1e" % rel if m else "", "yes" if ok else "no" if m else "no stored row"])
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            if new:
                w.writerow(["solution", "D", "state", "M", "Delta_state", "Delta_stored", "relative", "agrees"])
            w.writerows(out)
    if not any(r[5] for r in out):
        say("FAIL no state has a stored row")
    return 1 if bad or not any(r[5] for r in out) else 0


FITS = (("power, p = 1", (16, 32, 64), dict(p=1.0)), ("power, p = 0.5", (16, 32, 64), dict(p=0.5)), ("1 / ln L", (16, 32, 64), dict(log=True)), ("power, p fitted", (8, 16, 32), {}), ("power, p fitted", (4, 8, 16), {}), ("power, p fitted", (16, 32, 64), {}), ("power, p fitted", (32, 64, 128), {}),
        ("power, p = 1", (8, 16, 32), dict(p=1.0)), ("power, p = 0.5", (8, 16, 32), dict(p=0.5)), ("1 / ln L", (8, 16, 32), dict(log=True)))
RATE_COLS = ["re", "im_folded", "residual", "dre_grid", "dre_dt", "dre_xmin", "converged", "N", "dxi", "xmin", "steps_half_echo", "cfl"]


X_CONE = 0.5      # a mode whose |W| is largest beyond this x sits at the light cone, where a grid also holds states that are not smooth (RING_WAVES.md section 4)


def cmd_collect():
    """ranks 1 and 2 of ring_waves.py's runs, one row per (solution, D, l, rank); a later file replaces an earlier one.  D and the solution are read from the file's
    name, sK_D<D>..._lL.csv, since ring_waves.py writes D to four digits.  A run with --xs=X (W and Pi damped beyond x = X) is a grid of its own, in an `xs` column.  --ranks=N keeps N ranks and adds where each mode sits.  --off-cone leaves out the modes
    whose |W| peaks at x > 0.5 and numbers the rest again from 1 (rank_all keeps ring_waves.py's number).
    --max-res=R leaves out the values whose residual is above R, which had not converged, and numbers the rest the same way"""
    got = {}
    off, ranks = "off-cone" in KW, int(KW.get("ranks", 2))
    cut, maxres = off or "max-res" in KW, float(KW.get("max-res", "inf"))
    cols = RATE_COLS + (["diss"] if "bygrid" in KW else []) + (["x_peak_absW"] if off or "ranks" in KW else []) + (["rank_all"] if cut else [])
    if "bygrid" in KW and any(r.get("xs") for path in ARGS[1:] for r in csv.DictReader(open(path))):
        cols.append("xs")
    for path in ARGS[1:]:
        name = os.path.basename(path)
        sol, D = int(name[1]), round(float(name.split("_D")[1].split("_")[0].removesuffix(".csv")), 8)
        rows = [r for r in csv.DictReader(open(path)) if not r["mutate"]]
        if cut:
            kept = (r for r in rows if float(r["residual"]) <= maxres and (not off or float(r["x_peak_absW"]) <= X_CONE))
            rows = [dict(r, rank=str(i + 1), rank_all=r["rank"]) for i, r in enumerate(kept)]
        for r in rows:
            if int(r["rank"]) > ranks:
                continue
            grid = (float(r["dxi"]), float(r["diss"]), float(r["xmin"]), float(r["cfl"]), float(r.get("xs") or 0)) if "bygrid" in KW else ()
            got[(sol, int(r["l"]), D, int(r["rank"])) + grid] = [r[k] for k in cols]
    write_table(KW["out"], ["solution", "l", "D", "rank"] + cols, [[k[0], k[1], "%.8g" % k[2], k[3]] + got[k] for k in sorted(got)])
    say("wrote %s: %d rows" % (KW["out"], len(got)))
    return 0


def zero_between(D, v, i):
    """the zero of v between D[i] and D[i + 1], linear; and its distance from the zero of the parabola through a third point"""
    lin = D[i] - v[i] * (D[i + 1] - D[i]) / (v[i + 1] - v[i])
    spread = []
    for k in (i - 1, i + 2):
        if 0 <= k < len(D):
            z = np.roots(np.polyfit([D[i], D[i + 1], D[k]], [v[i], v[i + 1], v[k]], 2))
            z = [u.real for u in z if abs(u.imag) < 1e-12 and D[i] <= u.real <= D[i + 1]]
            spread += [abs(u - lin) for u in z]
    return lin, max(spread) if spread else D[i + 1] - D[i]


def cmd_forecast64():
    """written before any wave at l = 64: where growth ends on solution 2 by the rings alone and by each fit of the note through its stored ends"""
    ends = {int(r["l"]): float(r["D_end"]) for r in table("waves_higher_ends.csv") if r["solution"] == "2" and r["D_end"]}
    rows = sorted([v for v in ring_rows(2) if v[1] == "last" and v[0] >= RING_END[2] - 0.001], key=lambda v: v[0])
    f = {D: ring_rate(D, 64, half_echo_of(2, D), ti, tr) for D, _, ti, tr in rows}
    Ds = sorted(f)
    k = next(i for i in range(1, len(Ds)) if f[Ds[i - 1]] > 0 >= f[Ds[i]])
    out = [["rings alone", "64", "%.4f" % (Ds[k - 1] + f[Ds[k - 1]] * (Ds[k] - Ds[k - 1]) / (f[Ds[k - 1]] - f[Ds[k]]))]]
    shift = (RING_END[2] - 3) / 2
    for name, ls, kw in FITS:
        if max(ls) > 32 or not all(l in ends for l in ls):           # written before l = 64 had an end
            continue
        L, end = np.array([l + shift for l in ls]), np.array([ends[l] for l in ls])
        Dinf, p = limit_fit(L, end, **kw)
        g = 1 / np.log(L) if kw.get("log") else L ** -p
        A = np.linalg.lstsq(np.array([np.ones_like(g), g]).T, end, rcond=None)[0][1]
        at = 64 + shift
        out.append([name, " ".join(map(str, ls)), "%.4f" % (Dinf + A * (1 / np.log(at) if kw.get("log") else at ** -p))])
    write_table(KW["out"], ["forecast", "fit_ls", "D_end_l64"], out)
    for r in out:
        say(*r)
    return 0


def limit_fit(L, end, p=None, log=False):
    """D_end = Dinf + A L^-p (p fitted through three points when None), or Dinf + A / ln L; least squares.  Returns (Dinf, p)"""
    L, end = np.asarray(L, float), np.asarray(end, float)

    def two(basis):
        M = np.array([np.ones_like(basis), basis]).T
        c = np.linalg.lstsq(M, end, rcond=None)[0]
        return c[0], float(np.abs(M @ c - end).max())

    if log:
        return two(1 / np.log(L))[0], None
    if p is None:
        ps = np.linspace(0.02, 6, 29901)
        miss = [two(L ** -q)[1] for q in ps]
        k = int(np.argmin(miss))
        if miss[k] > 1e-5:
            return float("nan"), float("nan")          # no power law goes through the three points
        p = ps[k]
    return two(L ** -p)[0], p


def cmd_ends():
    """where the leading wave of each (solution, l) stops growing, and the limit of those D in l"""
    rows = [r for r in csv.DictReader(open(ARGS[1])) if r["rank"] == "1"]
    if "swap" in KW:                                    # solution 2's rates of another table in place of this one's at the same l and D
        other = {(int(r["l"]), float(r["D"])): r["re"] for r in csv.DictReader(open(KW["swap"])) if r["solution"] == "2" and r["rank"] == "1"}
        hits = [r for r in rows if r["solution"] == "2" and (int(r["l"]), float(r["D"])) in other]
        assert hits, "no row of the second table is at an l and D of the first"
        for r in hits:
            say("solution 2 l %s D %s: %s in place of %s" % (r["l"], r["D"], other[int(r["l"]), float(r["D"])], r["re"]))
            r["re"] = other[int(r["l"]), float(r["D"])]
    out, ends = [], {}
    for sol, l in sorted({(int(r["solution"]), int(r["l"])) for r in rows}):
        g = sorted((float(r["D"]), float(r["re"]), r["converged"]) for r in rows if int(r["solution"]) == sol and int(r["l"]) == l)
        D, v = [x[0] for x in g], [x[1] for x in g]
        down = [i for i in range(len(g) - 1) if v[i] > 0 >= v[i + 1]]
        changes = sum((v[i] > 0) != (v[i + 1] > 0) for i in range(len(g) - 1))
        if not down:
            out.append([sol, l, "", "", "", "", "", "", "", changes, "grows at every D run" if v[-1] > 0 else "grows at no D run"])
            continue
        i = down[-1]
        end, spread = zero_between(D, v, i)
        ends[sol, l] = end
        out.append([sol, l, "%.4f" % end, "%.4f" % spread, "%.8g" % D[i], "%.8g" % D[i + 1], "%+.5f" % v[i], "%+.5f" % v[i + 1], "%+.4f" % (end - RING_END[sol]), changes,
                    "both converged" if g[i][2] == g[i + 1][2] == "1" else "not converged: %s %s" % (g[i][2], g[i + 1][2])])
        say("solution %d l %2d: growth ends at D %.4f +- %.4f (spread of the interpolation), %+.4f from the ring end" % (sol, l, end, spread, end - RING_END[sol]))
    write_table(KW["out"], ["solution", "l", "D_end", "spread", "D_lo", "D_hi", "re_lo", "re_hi", "minus_ring_end", "sign_changes", "bracket"], out)
    if "limit" in KW:
        ends.update({(1, int(r["l"])): float(r["D"]) for r in table("wave_second_zeros.csv") if r["quantity"] == "growth ends"})       # the same rule on solution 1
        ends.update({(1, int(r["l"])): float(r["D_end"]) for r in table("wave_lobes_zeros.csv")})
        write_limits(ends, KW["limit"])
    return 0


def write_limits(ends, path):
    """every fit of FITS that has its l in ends {(solution, l): D}, one row each"""
    lim = []
    for sol in sorted({k[0] for k in ends}):
        for name, ls, kw in FITS:
            if not all((sol, l) in ends for l in ls):
                continue
            Dinf, p = limit_fit([l + (RING_END[sol] - 3) / 2 for l in ls], [ends[sol, l] for l in ls], **kw)
            lim.append([sol, name, " ".join(map(str, ls)), "%.4f" % Dinf, "" if p is None else "%.3f" % p, "%.4f" % RING_END[sol], "%+.4f" % (Dinf - RING_END[sol])])
            say("solution %d %s through l = %s: D_inf %.4f (%+.4f from the ring end)%s" % (sol, name, ls, Dinf, Dinf - RING_END[sol], "" if p is None else ", p %.3f" % p))
    write_table(path, ["solution", "fit", "ls", "D_inf", "p", "ring_end", "minus_ring_end"], lim)


def cmd_limit4():
    """the limit in l on solutions 3 and 4, by the fits of `ends`, from the ends of several tables: limit4 ENDS.csv ENDS4.csv --out=CSV.  A later table wins"""
    ends = {(int(r["solution"]), int(r["l"])): float(r["D_end"]) for path in ARGS[1:] for r in csv.DictReader(open(path)) if r["D_end"] and r["solution"] in ("3", "4")}
    write_limits(ends, KW["out"])
    return 0


def cmd_score():
    """the forecast of waves_higher_forecast.csv against the ends and the rates.  A passes within 0.02 in D, B within 0.05 (its extrapolated rows are not scored),
    a rate within 0.02"""
    end = {(int(r["solution"]), int(r["l"])): float(r["D_end"]) for r in csv.DictReader(open(ARGS[1])) if r["D_end"]}
    rate = {(int(r["solution"]), int(r["l"]), round(float(r["D"]), 5)): float(r["re"]) for r in csv.DictReader(open(ARGS[2])) if r["rank"] == "1"}
    out = []
    for r in table(KW.get("forecast", "waves_higher_forecast.csv")):
        sol, l = int(r["solution"]), int(r["l"])
        if r["quantity"] == "largest rate":
            got, bar = rate.get((sol, l, round(float(r["D"]), 5))), 0.02
        else:
            got, bar = end.get((sol, l)), None if "beyond" in r["forecast"] or "extrapolated" in r["forecast"] else 0.02 if r["forecast"].startswith("shift") else 0.05
        if got is None:
            continue
        miss = got - float(r["value"])
        out.append([sol, r["forecast"], r["quantity"], l, r["D"], r["value"], "%.4f" % got, "%+.4f" % miss, "not scored" if bar is None else "yes" if abs(miss) <= bar else "no"])
    write_table(KW["out"], ["solution", "forecast", "quantity", "l", "D", "value", "got", "miss", "passes"], out)
    for r in out:
        say(*r)
    return 0


BAR_SECOND = 5e-3      # |rate of wave_second.py - rate of ring_waves.py|, the bar wave_second.py's own comparison has


class Sampled:
    """a sample's a and c in the form wave_second.make_wave reads: table(x) (len(x), 4, nt) with rows 2 and 3 a and c, on nt equal steps of tau over half an echo"""

    def __init__(self, path):
        z = np.load(path)
        F, om = z["F"], float(z["om"])
        self.nq, self.nt = F.shape[1] - 1, F.shape[2] // 2
        u = np.cos(np.pi * np.arange(self.nq + 1) / self.nq)
        V = C.chebvander(u, self.nq)
        self.coef = [np.linalg.solve(V, F[i][:, :self.nt]) for i in (2, 3)]
        self.n, self.D, self.omega, self.T = float(z["n"]), float(z["D"]), om, np.pi / om
        self.name = os.path.basename(path)[:-4]

    def table(self, xs):
        W = C.chebvander(1 - 2 * np.asarray(xs, float) ** 2, self.nq)
        out = np.zeros((len(xs), 4, self.nt))
        out[:, 2], out[:, 3] = W @ self.coef[0], W @ self.coef[1]
        return out


def cmd_second():
    """the leading smooth mode of wave_second.py (Galerkin in x, its own projection and norms) on the same sample, against ring_waves.py's rank 1 of RATES.csv.
    Its points are x = sinh(kappa y) / sinh kappa: kappa = 6 here (3.5 for solution 1), since the rings of solutions 2 and 3 sit at x of 0.005"""
    import wave_second as W
    W.KAPPA = float(KW.get("kappa", 6))
    N1, N2 = (int(v) for v in KW.get("degrees", "96,128").split(","))
    nt = int(KW.get("nt", 1600))
    W.degrees = lambda l: (N1, N2)
    bg, l = Sampled(ARGS[1]), int(ARGS[2])
    D = round(float(os.path.basename(ARGS[1]).split("_D")[1].split("_")[0].removesuffix(".npz")), 8)
    other = [r for r in csv.DictReader(open(KW["rates"])) if r["rank"] == "1" and int(r["solution"]) == int(bg.name[1]) and int(r["l"]) == l and abs(float(r["D"]) - D) < 1e-6]
    speed = 1.02 if MUT == "speed" else 1.0
    got = W.modes_of(lambda N: W.make_wave(bg, l, N, speed=speed), l, nt, 2)
    if not got or not other:
        say("FAIL %s l %d: %s" % (bg.name, l, "no smooth mode found at both degrees" if other else "no rate of ring_waves.py at this D and l"))
        return 1
    re, im, _, tail, above, finer = got[0]
    half = W.partner((re, im), W.smooth_modes(W.make_wave(bg, l, N1, speed=speed), 2 * nt))[0][0]
    theirs = complex(float(other[0]["re"]), float(other[0]["im_folded"]))
    diff = abs(complex(re, im) - theirs)
    ok = diff <= BAR_SECOND
    say("%s %s l %d: %+.6f %.6fi (degree %d: %+.6f, half step: %+.6f), ring_waves %+.6f %.6fi, difference %.1e (bar %.0e)"
        % ("ok  " if ok else "FAIL", bg.name, l, re, im, N2, finer, half, theirs.real, theirs.imag, diff, BAR_SECOND))
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            if new:
                w.writerow(["solution", "D", "l", "re", "im_folded", "re_finer", "re_half_step", "re_ring_waves", "im_ring_waves", "difference", "within_0.005", "kappa", "N", "N_finer", "nt", "tail", "mutate"])
            w.writerow([bg.name[1], "%.8g" % D, l, "%.6f" % re, "%.6f" % im, "%.6f" % finer, "%.6f" % half, "%.6f" % theirs.real, "%.6f" % theirs.imag,
                        "%.2e" % diff, "yes" if ok else "no", "%g" % W.KAPPA, N1, N2, nt, "%.1e" % tail, MUT or ""])
    return 0 if ok else 1


def cmd_known():
    """rank 1 of a ring_waves.py run against a rate already known: known RUN.csv --value=RE,IM [--tol=1e-3] [--case=NAME] [--out=CSV].  Exit 1 with a FAIL line when the
    complex rates differ by more than tol.  The controls are this command on a run with ring_waves.py --mutate=noang (the angular term dropped) and on a run on the sample of
    another D"""
    r = [r for r in csv.DictReader(open(ARGS[1])) if r["rank"] == "1"][0]
    got, want = complex(float(r["re"]), float(r["im_folded"])), complex(*(float(v) for v in KW["value"].split(",")))
    tol = float(KW.get("tol", 1e-3))
    diff = abs(got - want)
    ok = diff <= tol
    case = KW.get("case", "")
    say("%s %s %s: l %s %+.6f %.6fi against %+.4f %.4fi, difference %.1e (bar %.0e)" % ("ok  " if ok else "FAIL", case, os.path.basename(ARGS[1]), r["l"], got.real, got.imag, want.real, want.imag, diff, tol))
    if "out" in KW:
        append(KW["out"], ["case", "run", "l", "re", "im_folded", "re_known", "im_known", "difference", "passes", "mutate"],
               [[case, os.path.basename(ARGS[1])[:-4], r["l"], r["re"], r["im_folded"], "%g" % want.real, "%g" % want.imag, "%.2e" % diff, "yes" if ok else "no", r["mutate"]]])
    return 0 if ok else 1


BAR_FIELD, BAR_CONST = 3e-3, 1e-4      # ring_waves.py own's bars


def cmd_own():
    """The l = 0 wave of the field itself has multiplier -1 over half an echo and the constant +1.  ring_waves.py's half-echo map is built as a dense matrix (l = 0, x_min =
    0.004, d ln x = 0.02) and all its eigenvalues are read, so that faster-growing waves cannot hide the two."""
    argv, sys.argv = sys.argv, ["ring_waves"]
    sys.path.insert(0, HERE)
    import ring_waves as R
    sys.argv = argv
    R.mutate = MUT
    diss, cfl = float(KW.get("diss", 5.0)), float(KW.get("cfl", 0.8))
    bad = False
    out = []
    for path in ARGS[1:]:
        bg = R.Bg(path)
        g = R.Grid(bg, 0, 0.004, 0.02, 6, cfl, diss)
        I = np.eye(2 * g.N)
        W, P = g.echo(I[:g.N].copy(), I[g.N:].copy())
        mu = np.linalg.eigvals(np.vstack([W, P])).astype(complex)
        field = float(abs(np.log(-mu[np.argmin(np.abs(mu + 1))])) / g.T)
        const = float(abs(np.log(mu[np.argmin(np.abs(mu - 1))])) / g.T)
        ok = field <= BAR_FIELD and const <= BAR_CONST
        bad |= not ok
        name = os.path.basename(path)[:-4]
        say("%s %s diss %g: the field itself off by %.1e (bar %.0e), the constant by %.1e (bar %.0e)" % ("ok  " if ok else "FAIL", name, diss, field, BAR_FIELD, const, BAR_CONST))
        out.append([name, "%g" % diss, "%g" % cfl, g.N, "%.2e" % field, "%.2e" % const, "yes" if ok else "no", MUT or ""])
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            if new:
                w.writerow(["sample", "diss", "cfl", "N", "field_off", "constant_off", "pass", "mutate"])
            w.writerows(out)
    return 1 if bad else 0


# ---------------------------------------------------------------- ring_waves.py's run in four parts, each saved as it ends
PARTS = ("main", "grid", "dt", "xmin")


def ring_module():
    argv, sys.argv = sys.argv, ["ring_waves"]
    sys.path.insert(0, HERE)
    import ring_waves as R
    sys.argv = argv
    return R


def fast_ring(R):
    """ring_waves.py's implicit steps at the same bits and about half the time: c and a at the three stage times of each step are kept from the first half echo to the
    next, and the band matrix of a step is assembled by bincount in place of add.at"""
    memo, series, dgbtrf = {}, R.Bg.series, None
    from scipy.linalg.lapack import dgbtrf

    def kept(bg, Hc, Ha, taus):
        if len(taus) != 3:
            return series(bg, Hc, Ha, taus)
        key = (id(Hc), np.asarray(taus).tobytes())
        if key not in memo:
            c, a = series(bg, Hc, Ha, taus)
            memo[key] = (Hc, c * (1 + 1e-12) if MUT == "cache" else c, a)
        return memo[key][1:]

    def factor(g, k):
        i = g.at[0]
        d1, d2, dd, one, sg = g.vals
        h = g.T / g.nmap
        c, E, E1, E2 = (v[:, i] for v in g.coeffs((k + R.RADAU_C) * h))
        own = -d1 - dd - sg
        A = {(0, 0): np.broadcast_to(own, c.shape), (0, 1): c * one, (1, 0): E * d2 + E1 * d1 - E2 * one, (1, 1): np.broadcast_to(own - one, c.shape)}
        v = np.concatenate([(a == b and p == q) * one - h * R.RADAU_A[a, b] * A[p, q][b] for a, b, p, q in g.sel])
        m = 2 * g.kl + g.ku + 1
        if getattr(g, "flat", None) is None:
            g.flat = g.kl + g.ku + g.row - g.col + m * g.col
        ab = np.bincount(g.flat, weights=v, minlength=m * 6 * g.N).reshape((m, 6 * g.N), order="F")
        lu, piv, info = dgbtrf(ab, g.kl, g.ku, overwrite_ab=1)
        assert info == 0, "step %d: singular stage equations (%d)" % (k, info)
        return lu, piv

    R.Bg.series, R.Grid.factor = kept, factor


def cmd_rates():
    """`ring_waves.py rates SAMPLE L` with its options, through fast_ring: rates SAMPLE.npz L --csv=OUT [--xmin= --dxi= --cfl= --diss= --iters= --nochecks] [--mutate=noang]"""
    R = ring_module()
    R.kw.update(KW)
    if MUT == "noang":
        R.mutate = "noang"
    fast_ring(R)
    rows = R.run_rates(ARGS[1], int(ARGS[2]))
    R.write_rows(rows, KW["csv"], R.RATE_HEAD)
    return 0


def cmd_same():
    """one half echo of ring_waves.py against two through fast_ring, bit for bit: same SAMPLE.npz L [--xmin= --dxi= --cfl= --diss=] [--mutate=cache], exit 1 on a difference"""
    R = ring_module()
    R.STEP = "implicit"
    bg = R.Bg(ARGS[1])
    l = int(ARGS[2])
    grid = lambda: R.Grid(bg, l, float(KW.get("xmin", 0.01)), float(KW.get("dxi", 0.03)), 6, float(KW.get("cfl", 0.2)), float(KW.get("diss", 1000)), None, 50.0)
    g = grid()
    assert g.implicit, "the explicit method is not touched"
    W, P = R.start_block(g, 4, np.random.default_rng(1))
    slow = g.echo(W.copy(), P.copy())
    fast_ring(R)
    g = grid()
    bad = 0
    for turn in ("first", "second, from the kept coefficients"):
        fast = g.echo(W.copy(), P.copy())
        d = max(float(np.abs(a - b).max() / np.abs(a).max()) for a, b in zip(slow, fast))
        ok = all(np.array_equal(a, b) for a, b in zip(slow, fast))
        bad += not ok
        say("%s %s l %d, %s half echo: %s (largest relative difference %.1e)" % ("ok  " if ok else "FAIL", os.path.basename(ARGS[1]), l, turn, "the same bits" if ok else "not the same", d))
    return 1 if bad else 0


def split_grid(R, bg, l, part):
    """ring_waves.run_rates' grid of this part, at the settings of every run here (x_min 0.001, cfl 0.2, damping 5)"""
    xmin, dxi, cfl = 0.001, min(0.02, 0.38 / l), 0.2
    xmin, dxi, cfl = {"main": (xmin, dxi, cfl), "grid": (xmin, 0.75 * dxi, cfl), "dt": (xmin, dxi, 0.5 * cfl), "xmin": (0.5 * xmin, dxi, cfl)}[part]
    return R.Grid(bg, l, xmin, dxi, 6, cfl, 5.0, None, 50.0), cfl


def split_tag(path, l):
    return "%s_l%d" % (os.path.basename(path)[:-4], l)


def cmd_part():
    """one of the four runs of `ring_waves.py rates` on SAMPLE at l: main, or a check started from main's saved subspace"""
    R = ring_module()
    path, l, part = ARGS[1], int(ARGS[2]), KW["part"]
    assert part in PARTS
    bg = R.Bg(path)
    g, cfl = split_grid(R, bg, l, part)
    opt = dict(order=6, B=16, iters=60, tol=1e-5, seed=1, diss=5.0, sig0=50.0, ntop=int(KW.get("ntop", 3)))     # ntop: how many leading rates must stand still
    base = os.path.join(KW["dir"], split_tag(path, l))
    os.makedirs(KW["dir"], exist_ok=True)
    opt["iters"] = int(KW.get("iters", 60))
    echo, saved = g.echo, base + "_%s_block.npz" % part

    def kept(W, P):                                # the block after each half echo, so that a stopped run goes on from there
        W, P = echo(W, P)
        np.savez(saved + ".tmp.npz", Z=np.vstack([W, P]))
        os.replace(saved + ".tmp.npz", saved)
        return W, P

    g.echo = kept
    more = dict(nkeep=4) if part == "main" else dict(minit=4, nkeep=16)
    if os.path.exists(saved):
        say("going on from", saved)
        more.update(start=np.load(saved)["Z"], minit=2)
    elif part != "main":
        z = np.load(base + "_main.npz")
        g0, _ = split_grid(R, bg, l, "main")
        more.update(start=R.regrid(z["Q"], g0, g))
    out, g, Q = R.rates(bg, l, g=g, **more, **opt)
    np.savez(base + "_%s.npz" % part, Q=Q, x=g.x, h=g.h, N=g.N, n=g.n, D=bg.D, T=g.T, l=l, cfl=cfl, steps=g.nmap if g.implicit else g.nsteps,
             lam=np.array([complex(r["re"], r["im"]) for r in out]), res=np.array([r["res"] for r in out]), vec=np.array([r["vec"] for r in out]),
             iters=out[0]["iters"], source=os.path.basename(path)[:-4])
    say("%s %s: leading %+.5f %.5fi" % (split_tag(path, l), part, out[0]["re"], out[0]["im"]))
    return 0


def cmd_join():
    """the rows of `ring_waves.py rates` from the parts of one (sample, l) in --dir: join SAMPLE L --dir=DIR --csv=OUT [--nochecks]"""
    R = ring_module()
    path, l = ARGS[1], int(ARGS[2])
    base = os.path.join(KW["dir"], split_tag(path, l))
    m = np.load(base + "_main.npz")
    checks = [np.load(base + "_%s.npz" % p)["lam"] if "nochecks" not in KW and os.path.exists(base + "_%s.npz" % p) else None for p in PARTS[1:]]      # a check not run leaves its column empty
    bg = R.Bg(path)
    g, _ = split_grid(R, bg, l, "main")
    rows = []
    for j, z in enumerate(m["lam"][:int(KW.get("ranks", 4))]):
        near = [None if c is None else c[np.argmin(np.abs(c - z))] for c in checks]
        dre = ["" if u is None else "%.2e" % (u.real - z.real) for u in near]
        ok = "" if any(u is None for u in near) else int(all(abs(u.real - z.real) <= R.BAR for u in near) and (j > 0 or all(c[0].real - z.real <= R.BAR for c in checks)))
        xp, xw = R.profile(g, m["vec"][j])
        rows.append(["%.4g" % bg.D, l, j + 1, "%.6f" % z.real, "%.6f" % z.imag, "%.1e" % m["res"][j], *dre, ok, "%.4f" % xp, "%.4f" % xw, int(m["iters"]), g.N, "%.5f" % g.h, "%.4f" % g.x[0],
                     int(m["steps"]), 5.0, "", 50.0, 6, 16, 1, 0.2, ""])
    R.write_rows(rows, KW["csv"], R.RATE_HEAD)
    say("wrote %s: %d rows, rank 1 %s%+.6fi, converged %s" % (KW["csv"], len(rows), rows[0][3], float(rows[0][4]), rows[0][9]))
    return 0


# ---------------------------------------------------------------- ring_waves.py's mode in the second program's basis and operator
BAR_RESIDUAL = 3e-2    # ||Y(T) - mu Y(0)|| / ||mu Y(0)|| of ring_waves.py's mode in wave_second.py's operator; written before the first run on solution 3


def second_module(kappa):
    import wave_second as W
    W.KAPPA = kappa
    return W


class Mode:
    """rank 1 of a `part` file: W = phi and Pi at tau = 0 on ring_waves.py's grid in ln x, taken to any x by quintic splines; below the grid's edge the regular solution x^l"""

    def __init__(self, path, rank=1):
        from scipy.interpolate import make_interp_spline
        z = np.load(path)
        self.name = str(z["source"])
        self.l, self.n, self.D, self.T, self.x, self.lam = int(z["l"]), float(z["n"]), float(z["D"]), float(z["T"]), z["x"], complex(z["lam"][rank - 1])
        v = z["vec"][rank - 1]
        self.xi = np.log(self.x)
        self.spl = [make_interp_spline(self.xi, F, k=5) for F in (v[:len(self.x)], v[len(self.x):])]

    def at(self, xs):
        """W, dW/dxi and Pi at the points xs"""
        xi = np.log(xs)
        inside = np.maximum(xi, self.xi[0])
        fall = np.exp(self.l * np.minimum(xi - self.xi[0], 0.0))
        W, P = (sp(inside) * fall for sp in self.spl)
        dW = np.where(xi < self.xi[0], self.l * W, self.spl[0](inside, 1) * fall)
        return W, dW, P


def project(Wm, basis, mode, l):
    """the coefficients of f = W / x^l (energy projection) and g = Pi / x^l (weighted L2), and their relative errors in those norms"""
    W, dW, P = mode.at(basis.x)
    xl = basis.x ** l
    f, fx, g = W / xl, (dW - l * W) / (basis.x * xl), P / xl
    w, xy = basis.w, basis.xy
    Fx = basis.Fy / xy[:, None]
    cf = basis.Fv.T @ (w * f) + Fx.T @ (w * fx)
    cg = basis.Gv.T @ (w * g)
    norm = lambda u: float(np.sqrt(np.sum(w * np.abs(u) ** 2)))
    ef = np.hypot(norm(f - basis.Fv @ cf), norm(fx - Fx @ cf)) / np.hypot(norm(f), norm(fx))
    eg = norm(g - basis.Gv @ cg) / norm(g)
    return np.concatenate([cf, cg]), float(ef), float(eg)


def smallest_zero(Wm, basis):
    """the smallest x where the last polynomial of g's basis changes sign, and how many of its changes lie below x = 0.1: what the basis can resolve near the center"""
    v = basis.Gv[:, -1]
    at = np.nonzero(np.signbit(v[1:]) != np.signbit(v[:-1]))[0]
    return float(basis.x[at[0]]), int(np.sum(basis.x[at] < 0.1))


def cmd_spectrum():
    """every eigenvalue of wave_second.py's half-echo matrix from the right, with the size of the last quarter of its coefficients (its smooth-mode test asks 1e-3):
    spectrum SAMPLE.npz L --out=CSV [--kappa=6] [--degrees=96,128] [--nt=1600] [--top=8]"""
    bg, l = Sampled(ARGS[1]), int(ARGS[2])
    Wm = second_module(float(KW.get("kappa", 6)))
    nt, top = int(KW.get("nt", 1600)), int(KW.get("top", 8))
    for N in (int(v) for v in KW.get("degrees", "96,128").split(",")):
        wave = Wm.make_wave(bg, l, N, speed=1.02 if MUT == "speed" else 1.0)
        mu, V = np.linalg.eig(Wm.evolve(wave, np.eye(wave.size), nt))
        m, q = wave.size // 2, 3 * (wave.size // 2 - 1) // 4
        out = []
        for i in np.argsort(-np.abs(mu)):
            if mu[i].imag < -1e-9 * abs(mu[i]) or mu[i] == 0:
                continue
            v, lam = V[:, i], np.log(mu[i]) / wave.T
            tf, tg = (float(np.linalg.norm(u[q:]) / np.linalg.norm(v)) for u in (v[:m], v[m:]))
            out.append([bg.name + ("+speed" if MUT == "speed" else ""), "%.8g" % round(bg.D, 8), l, "%g" % Wm.KAPPA, N, nt, len(out) + 1, "%.6f" % lam.real, "%.6f" % abs(lam.imag), "%.1e" % tf, "%.1e" % tg, "yes" if max(tf, tg) <= Wm.TAIL else "no"])
            say("N %3d %d: %+.6f %.6fi, last quarter f %.1e g %.1e%s" % (N, len(out), lam.real, abs(lam.imag), tf, tg, "" if max(tf, tg) <= Wm.TAIL else "  (rough)"))
            if len(out) == top:
                break
        append(KW["out"], ["sample", "D", "l", "kappa", "N", "nt", "rank", "re", "im_folded", "tail_f", "tail_g", "smooth"], out)        # each degree as it ends
    return 0


SAME_STEP = 1e-3       # |Re| + |Im| between two time steps, as wave_second.SAME between two degrees; written before the first run that uses it


def spectrum_rows(paths):
    """the rows of `spectrum` files by (degree, time steps), the modes by rank"""
    got = {}
    for path in paths:
        for r in csv.DictReader(open(path)):
            got.setdefault((int(r["N"]), int(r["nt"])), []).append(r)
    return got


def cmd_agree():
    """wave_second.py's leading mode from `spectrum` files against ring_waves.py's leading rate on one grid per row of RING.csv: agree --spectra=A.csv,B.csv,C.csv --rings=R.csv,... --out=CSV [--diss=G]
    (--diss: only the rate rows with that damping)  The spectra are one sample and l at degrees N1 < N2 and nt steps, and at N1 and 2 nt steps.  Passes when the leading eigenvalue at (N1, nt), smooth or not, is found again at N2 and at 2 nt
    within 1e-3, and lies within 5e-3 of ring_waves.py's"""
    got = spectrum_rows(KW["spectra"].split(","))
    N1, nt = min(got)
    N2 = max(N for N, t in got if t == nt)
    nt2 = max(t for N, t in got if N == N1)
    assert N2 > N1 and nt2 == 2 * nt, ("the spectra are not (N1, nt), (N2, nt), (N1, 2 nt)", sorted(got))
    base = got[N1, nt]
    assert len({(r["sample"], r["l"]) for rows in got.values() for r in rows}) == 1, "the spectra are of more than one sample or l"
    value = lambda r: complex(float(r["re"]), float(r["im_folded"]))
    dist = lambda a, b: abs(a.real - b.real) + abs(a.imag - b.imag)
    lead = next(r for r in base if r["smooth"] == "yes") if "smooth" in KW else base[0]      # rank 1, rough or not; --smooth: the first smooth one
    z = value(lead)
    finer = min((value(r) for r in got[N2, nt]), key=lambda u: dist(u, z))
    half = min((value(r) for r in got[N1, nt2]), key=lambda u: dist(u, z))
    converged = lead["smooth"] == "yes" and dist(finer, z) <= 1e-3 and dist(half, z) <= SAME_STEP
    sample, l = lead["sample"], int(lead["l"])
    name = sample.split("+")[0]
    bad = False
    rows = []
    for path in KW["rings"].split(","):
        for r in csv.DictReader(open(path)):
            if r["rank"] != "1" or int(r["l"]) != l or abs(float(r["D"]) - float(lead["D"])) > 6e-4 or r.get("solution", name[1]) != name[1]:
                continue
            if "diss" in KW and float(r.get("diss") or 5) != float(KW["diss"]):
                continue
            theirs = complex(float(r["re"]), float(r["im_folded"]))
            diff = abs(z - theirs)
            ok = converged and diff <= BAR_SECOND
            bad |= not ok
            rows.append([name[1], lead["D"], l, lead["kappa"], N1, nt, "%.6f" % z.real, "%.6f" % z.imag, lead["smooth"], N2, "%.6f" % finer.real, "%.6f" % finer.imag, nt2, "%.6f" % half.real,
                         "%.6f" % half.imag, "%.6f" % theirs.real, "%.6f" % theirs.imag, r["dxi"], "%.2e" % diff, "yes" if ok else "no", "speed" if "+speed" in sample else "", r.get("diss") or "5.0"])
            say("%s %s l %d: second program %+.6f %.6fi (degree %d: %+.6f %.6fi, %d steps: %+.6f %.6fi, %s), ring_waves dxi %s %+.6f %.6fi, difference %.1e (bar %.0e)"
                % ("ok  " if ok else "FAIL", sample, l, z.real, z.imag, N2, finer.real, finer.imag, nt2, half.real, half.imag, "smooth" if lead["smooth"] == "yes" else "rough",
                   r["dxi"], theirs.real, theirs.imag, diff, BAR_SECOND))
    if not rows:
        say("FAIL no rate of ring_waves.py for this D and l")
        return 1
    append(KW["out"], ["solution", "D", "l", "kappa", "N", "nt", "re", "im_folded", "smooth", "N_finer", "re_finer", "im_finer", "nt_half_step", "re_half_step", "im_half_step",
                       "re_ring_waves", "im_ring_waves", "dxi_ring_waves", "difference", "passes", "mutate", "diss_ring_waves"], rows)
    return 1 if bad else 0


XMIN_MAIN = {4: 0.0002}      # the inner edge of the runs, 0.001 where not named: solution 4's rays reach x = 0.001 at D 4 (waves_higher_rings4.csv)


def cmd_onsets():
    """where the leading rate changes sign on each grid of ring_waves.py and, from `agree` rows, for the second program: onsets AGREE.csv RINGS.csv ... --out=CSV
    RINGS are rate tables (waves_higher_rates.csv's columns, or ring_waves.py's); a row's grid is its dxi (and its damping where that is not 5), and its `dre_grid` adds the grid 0.75 as fine.  The zero is linear between the two
    D that bracket it, and the spread is the distance to the zero of a parabola through a third D, as in `ends`.  An `agree` row that failed still counts when its real part,
    which alone sets the zero, is the same to 1e-3 at both degrees and both steps; the `passes` column then says so."""
    short = set()                                                           # keys of the second program that hold a row `agree` failed
    values = {}                                                             # (solution, l, program, grid) -> {D: re}
    for path in ARGS[2:]:
        for r in csv.DictReader(open(path)):
            sol = int(r.get("solution") or os.path.basename(path)[1])
            xmin = XMIN_MAIN.get(sol, 0.001)
            if r["rank"] != "1" or r.get("mutate") or float(r.get("cfl") or 0.2) != 0.2 or float(r.get("xmin") or xmin) != xmin:    # half step or half edge: a check, not a grid
                continue
            D, l = round(float(r["D"]), 8), int(r["l"])
            diss = float(r.get("diss") or 5)
            grid = "dxi %.4f" % float(r["dxi"]) + ("" if diss == 5 else ", damping %g" % diss) + (", damped beyond x %s" % r["xs"] if r.get("xs") else "")
            values.setdefault((sol, l, "ring_waves", grid), {})[D] = float(r["re"])
            if r["dre_grid"]:
                values.setdefault((sol, l, "ring_waves", "dxi %.4f" % (0.75 * float(r["dxi"]))), {})[D] = float(r["re"]) + float(r["dre_grid"])
    for r in csv.DictReader(open(ARGS[1])):
        if r["mutate"] or r["passes"] != "yes" and max(abs(float(r[k]) - float(r["re"])) for k in ("re_finer", "re_half_step")) > 1e-3:
            continue
        key = (int(r["solution"]), int(r["l"]), "wave_second")
        D = round(float(r["D"]), 8)
        values.setdefault(key + ("degree %s, %s steps" % (r["N"], r["nt"]),), {})[D] = float(r["re"])
        values.setdefault(key + ("degree %s, %s steps" % (r["N_finer"], r["nt"]),), {})[D] = float(r["re_finer"])
        values.setdefault(key + ("degree %s, %s steps" % (r["N"], r["nt_half_step"]),), {})[D] = float(r["re_half_step"])
        if r["passes"] != "yes":
            short.update(key + ("degree %s, %s steps" % (r[n], r[t]),) for n, t in (("N", "nt"), ("N_finer", "nt"), ("N", "nt_half_step")))
    out = []
    for key in sorted(values):
        D = sorted(values[key])
        v = [values[key][d] for d in D]
        down = [i for i in range(len(D) - 1) if v[i] > 0 >= v[i + 1]]
        if not down or key[0] != int(KW.get("solution", key[0])):
            continue
        end, spread = zero_between(D, v, down[-1])
        i = down[-1]
        out.append(list(key) + ["%.4f" % end, "%.4f" % spread, "%.8g" % D[i], "%.8g" % D[i + 1], "%+.5f" % v[i], "%+.5f" % v[i + 1], "%+.4f" % (end - RING_END[key[0]]), "" if key[2] != "wave_second" else "real part only" if key in short else "yes"])
        say("solution %d l %d %s, %s: growth ends at D %.4f +- %.4f (spread of the interpolation), between %.4g and %.4g" % (key + (end, spread, D[i], D[i + 1])))
    write_table(KW["out"], ["solution", "l", "program", "grid", "D_end", "spread", "D_lo", "D_hi", "re_lo", "re_hi", "minus_ring_end", "passes"], out)
    return 0 if out else 1


END_DAMPING = {(3, 64): 100}          # the damping `ends4` reads, 1000 where not named: at l = 64 a damping of 1000 takes the wave itself down on these grids


def cmd_ends4():
    """one end per solution and l from an `onsets` table, over the grids of ring_waves.py with damping 1000 (END_DAMPING where named): ends4 ONSETS.csv --out=CSV.  D_end is the
    coarsest grid's; lo and hi are the range of the ends over all those grids, a spread over grids and not an error bar"""
    got = {}
    for r in csv.DictReader(open(ARGS[1])):
        if r["program"] == "ring_waves" and r["grid"].endswith("damping %d" % END_DAMPING.get((int(r["solution"]), int(r["l"])), 1000)):
            got.setdefault((int(r["solution"]), int(r["l"])), []).append((float(r["grid"].split()[1].rstrip(",")), float(r["D_end"])))
    out = []
    for (sol, l), v in sorted(got.items()):
        v.sort(reverse=True)
        ends = [d for _, d in v]
        out.append([sol, l, "%.4f" % ends[0], "%.4f" % v[0][0], len(v), "%.4f" % min(ends), "%.4f" % max(ends), "%+.4f" % (ends[0] - RING_END[sol]), "two or more grids" if len(v) > 1 else "one grid", END_DAMPING.get((sol, l), 1000)])
    write_table(KW["out"], ["solution", "l", "D_end", "dxi", "grids", "lo", "hi", "minus_ring_end", "bracket", "damping"], out)
    for r in out:
        say(*r)
    return 0 if out else 1


def cmd_gather():
    """the rows of several CSVs with one header in one file, sorted and each row once: gather OUT.csv IN.csv ..."""
    head, rows = None, []
    for path in ARGS[2:]:
        got = list(csv.reader(open(path)))
        assert head in (None, got[0]), ("another header in", path)
        head = got[0]
        rows += [r for r in got[1:] if r not in rows]

    def key(r):
        out = []
        for v in r:
            try:
                out.append((0, float(v), ""))
            except ValueError:
                out.append((1, 0.0, v))
        return out

    write_table(ARGS[1], head, sorted(rows, key=key))
    say("wrote %s: %d rows" % (ARGS[1], len(rows)))
    return 0


def cmd_resolve():
    """where ring_waves.py's mode sits, and how well x^l times polynomials of degree N in y^2 (x = sinh(kappa y) / sinh kappa) holds it: resolve PART.npz --out=CSV [--kappa=6] [--degrees=...]"""
    mode = Mode(ARGS[1])
    l = mode.l
    Wm = second_module(float(KW.get("kappa", 6)))
    xs = np.array([0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.06, 0.1, 0.2, 0.4, 0.7, 1.0])
    W, _, P = mode.at(xs)
    top = np.abs(mode.at(mode.x)[0]).max()
    say("mode of l = %d at D %.8g, rate %+.6f %.6fi; |W| is largest at x = %.4f" % (l, mode.D, mode.lam.real, abs(mode.lam.imag), mode.x[np.argmax(np.abs(mode.at(mode.x)[0]))]))
    say("x      " + " ".join("%8.3f" % x for x in xs))
    say("|W|    " + " ".join("%8.1e" % v for v in np.abs(W) / top))
    out = []
    for N in (int(v) for v in KW.get("degrees", "64,96,128,192,256").split(",")):
        basis = Wm.Basis(l, mode.n, N)
        _, ef, eg = project(Wm, basis, mode, l)
        x0, low = smallest_zero(Wm, basis)
        out.append([mode.name, "%.8g" % mode.D, l, "%g" % Wm.KAPPA, N, "%.4f" % x0, low, "%.2e" % ef, "%.2e" % eg])
        say("kappa %g N %3d: smallest zero of the last polynomial at x = %.4f (%d below 0.1); the mode's best fit misses by %.1e (f) and %.1e (g)" % (Wm.KAPPA, N, x0, low, ef, eg))
    append(KW["out"], ["sample", "D", "l", "kappa", "N", "smallest_zero_x", "zeros_below_0.1", "miss_f", "miss_g"], out)
    return 0


def append(path, head, rows):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if new:
            w.writerow(head)
        w.writerows(rows)


def cmd_residual():
    """ring_waves.py's mode, projected, carried over half an echo by wave_second.py's own operator: residual SAMPLE.npz PART.npz --out=CSV [--kappa=6] [--degrees=] [--nt=1600] [--mutate=l|speed]
    Passes when the state returns as exp(lambda T) times itself to BAR_RESIDUAL and the fitted rate is within 5e-3 of lambda.  --mutate=l takes the operator of angular number l + 1,
    --mutate=speed scales the x derivative by 1.02; both must fail"""
    bg, mode = Sampled(ARGS[1]), Mode(ARGS[2])
    Wm = second_module(float(KW.get("kappa", 6)))
    l = mode.l + 1 if MUT == "l" else mode.l
    nt = int(KW.get("nt", 1600))
    bad = False
    for N in (int(v) for v in KW.get("degrees", "96,128,192").split(",")):
        wave = Wm.make_wave(bg, l, N, speed=1.02 if MUT == "speed" else 1.0)
        c, ef, eg = project(Wm, wave.basis, mode, l)
        Y0 = np.stack([c.real, c.imag], 1)
        Y1 = Wm.evolve(wave, Y0, nt)
        Y1 = Y1[:, 0] + 1j * Y1[:, 1]
        fit = np.log(np.vdot(c, Y1) / np.vdot(c, c)) / wave.T
        lam = mode.lam if abs((fit - mode.lam).imag) <= abs((fit - mode.lam.conjugate()).imag) else mode.lam.conjugate()
        mu = np.exp(lam * wave.T)
        res = float(np.linalg.norm(Y1 - mu * c) / np.linalg.norm(mu * c))
        diff = abs(complex(fit.real - lam.real, abs(fit.imag) - abs(lam.imag)))
        ok = res <= BAR_RESIDUAL and diff <= BAR_SECOND
        bad |= not ok
        row = ([mode.name, "%.8g" % mode.D, mode.l, l, "%g" % Wm.KAPPA, N, nt, "%.2e" % ef, "%.2e" % eg, "%.6f" % lam.real, "%.6f" % abs(lam.imag), "%.6f" % fit.real, "%.6f" % abs(fit.imag),
                    "%.2e" % res, "yes" if ok else "no", MUT or ""])
        append(KW["out"], ["sample", "D", "l", "l_operator", "kappa", "N", "nt", "miss_f", "miss_g", "re_ring_waves", "im_ring_waves", "re_fitted", "im_fitted", "residual", "passes", "mutate"], [row])
        say("%s %s l %d%s N %d: projection misses %.1e %.1e; after half an echo residual %.2e (bar %.0e), fitted rate %+.6f %.6fi against %+.6f %.6fi (bar %.0e)"
            % ("ok  " if ok else "FAIL", mode.name, mode.l, " in the operator of l = %d" % l if l != mode.l else "", N, ef, eg, res, BAR_RESIDUAL, fit.real, abs(fit.imag), lam.real, abs(lam.imag), BAR_SECOND))
    return 1 if bad else 0


if __name__ == "__main__":
    if not ARGS:
        sys.exit(__doc__)
    sys.exit({"sample": cmd_sample, "rates": cmd_rates, "same": cmd_same, "shift": cmd_shift, "compare": cmd_compare, "road": cmd_road, "forecast": cmd_forecast, "forecast64": cmd_forecast64, "known": cmd_known, "rings4": cmd_rings4, "forecast4": cmd_forecast4, "forecast56": cmd_forecast56, "ringrates56": cmd_ringrates56, "ringrates4": cmd_ringrates4, "resolve": cmd_resolve, "agree": cmd_agree, "gather": cmd_gather, "onsets": cmd_onsets, "ends4": cmd_ends4, "limit4": cmd_limit4, "spectrum": cmd_spectrum, "residual": cmd_residual, "part": cmd_part, "join": cmd_join, "echo": cmd_echo, "collect": cmd_collect, "ends": cmd_ends, "score": cmd_score, "second": cmd_second, "own": cmd_own}.get(ARGS[0], lambda: sys.exit(__doc__))())
