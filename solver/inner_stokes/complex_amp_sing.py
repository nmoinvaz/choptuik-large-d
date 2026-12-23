"""Singularities of the lateral sums in the xi-plane, and the contours that avoid them (#363, proof/P5_scope.md 7.11).

A movable singularity of the inner system (xi^2 D' + i mu w xi D = [cS], xi^2 S' + ... = [c xi D'] + [cED] - [cD],
xi c' = [cE], E = D^2/2) at xi = xi_p has the leading balance, with t = xi - xi_p,
    D ~ a t^{-1/2},   S ~ b t^{-1},   c ~ g t^{-1/2}      (so Q = sum_k D_k D_{-k} ~ eps / t, a simple pole of Q).
From c' = cE/xi: c'/c = E/xi ~ -1/(2t); from D' = cS/xi^2 and S' ~ (c xi D' + cED)/xi^2 the powers close at -1/2, -1, -1/2.
So 1/Q has a simple zero at xi_p and Newton on it, xi <- xi + Q/Q', converges quadratically to xi_p. The exponents are
checked on every singularity found (`exponents`), not assumed.

The lateral sum is continued from its start ray to xi along a path: the ray to radius f r1 (never inside the series' start radius
r0 = 0.37 r1), the arc at that radius to the angle of xi, then out along the radial line (`Lateral`; with beta set, the arc stops at
beta and the path goes out along the radial leg at beta, then round the arc at |xi|). Two paths that differ by a singularity between
them give different values, so the path is part of the question. `sheets` lists the arc radii f whose values at xi = r1 agree.

    python3 complex_amp_sing.py planted [--mutate=exp]          planted y' = y^3 + a y: its pole found to 1e-6 (exit 0; mutated: 1)
    python3 complex_amp_sing.py map RECFILE K SGN --fa=0.7 [--csv=F] [--mutate=expo]
                                                                the poles of the sum SGN (+1 upper, -1 lower) at record K, with the
                                                                exponents of D, S, c and Q at each (exit 1 unless -1/2, -1, -1/2, -1)
    python3 complex_amp_sing.py sheets RECFILE K0 K1 STEP OUT   arc radii 0.45..1.3 r1 whose lateral sums agree, both sums
    python3 complex_amp_sing.py compare RECFILE K f1 b1 f2 b2 [--mutate=cross]
                                                                the root with the lower contour (f1, beta1) and (f2, beta2) (exit 0
                                                                when they agree to 1e-8; the control moves the leg across a pole: 1)
    python3 complex_amp_sing.py shift RECFILE OUT TAG D K... [--spec=b1,Rb,b2] [--mutate=through]
                                                                every piece of the contour moved by D (over r1): exit 0 when all
                                                                moved contours give the root to 1e-7 (no pole within D)
    python3 complex_amp_sing.py walkc RECFILE K OUT ARG_TO --f=0.7 --beta=-0.1 [--track=...] | --spec=b1,Rb,b2
                                                                continue the tuned family along |x| = const (arg increasing) with a
                                                                fixed contour (--spec: ray, arc at 0.7 r1 to b1, out to Rb, arc to b2,
                                                                in to r1, arc to 0) or, without --spec, a leg whose angle is chosen
                                                                from the poles the finder sees (it misses some: not reliable)
    python3 complex_amp_sing.py rows RECFILE OUT TAG K...       the class test of a contour at records K (--spec=b1,Rb,b2)
    python3 complex_amp_sing.py table OUT.csv FILE...           poles of both sums at arg x = -2.30 .. -1.90 from `walkc` (leg) records
    python3 complex_amp_sing.py collect --poles= --sheets= --walk=F|label,.. --ray=F    the data/complex_amp_sing_*.csv files
Mutations: exp (the finder assumes Q ~ t^-2: it misses the planted pole, exit 1); expo (map: expects D ~ t^-1/3, exit 1);
    cross (compare: the second contour passes the other side of a pole, exit 1); through (shift: the outer arc through the pole of the stall, exit 1)
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import inner_np as I   # noqa: E402
import complex_amp as C   # noqa: E402

MUT = set()
PHI = (np.pi / 2 + I.DELTA) / 2
TOL_INT = 1e-12


# ---------------- the lateral sum at one tuned point
class Lateral:
    """the sum SGN (+1: from above, ray arg xi = +3 pi/8; -1: from below) of the tuned point (A, F3, Fm3), at M = 3"""

    def __init__(self, A, F3, Fm3, r1, sgn, fa=0.3, wf=1.0, M=3, beta=None):
        self.sgn, self.r1, self.fa, self.beta = sgn, r1, fa, beta
        Fh = C.Fh_make(A, {3: (F3, Fm3)}, M)
        self.m = m = C.CInner(M, I.W0 * wf, Fh)
        self.r0 = C.r0_adapt(M, I.W0 * wf, C.f2mean_arr(m.F))
        self.Y0, self.jt, self.terr = m.series_at(self.r0 * np.exp(1j * sgn * PHI), J=int(1.2 / (2 * self.r0 ** 2)) + 40)
        self._ray = {}

    def ray(self, rho):
        if rho not in self._ray:
            self._ray[rho] = self.m.integrate(self.Y0, "ray", self.r0, rho, self.sgn * PHI, TOL_INT)
        return self._ray[rho]

    def state(self, xi, fa=None, rho_a=None):
        """the state at xi by the path: ray to rho_a (or |xi| if smaller), arc, radial. Returns Y"""
        fa = self.fa if fa is None else fa
        rho_a = fa * self.r1 if rho_a is None else rho_a
        rho_a = max(rho_a, self.r0)             # the series starts at r0: the arc is never inside it
        r, th = abs(xi), np.angle(xi)
        ra = min(rho_a, r)
        Y = self.ray(ra)
        if self.beta is not None and r > ra:
            # polar path of the deformed contour: arc at f r1 to the angle beta, radial at beta to |xi|, arc at |xi| to xi
            Y = self.m.integrate(Y, "arc", self.sgn * PHI, self.beta, ra, TOL_INT)
            Y = self.m.integrate(Y, "ray", ra, r, self.beta, TOL_INT)
            if th != self.beta:
                Y = self.m.integrate(Y, "arc", self.beta, th, r, TOL_INT)
            return Y
        Y = self.m.integrate(Y, "arc", self.sgn * PHI, th, ra, TOL_INT)
        if r > ra:
            Y = self.m.integrate(Y, "ray", ra, r, th, TOL_INT)
        return Y

    def arc_scan(self, rho, th_lo, th_hi, n=40):
        """(theta, |Q/Q'|, |Q|) along the arc of radius rho on the sheet of the polar path (beta set), theta from th_lo to th_hi, the
        base point at angle beta (clipped into the range): two integrations out from it"""
        b = min(max(self.beta, th_lo), th_hi)
        Yb = self.state(rho * np.exp(1j * b))
        out = []
        for th_end in (th_lo, th_hi):
            tt = np.linspace(b, th_end, max(3, int(n * abs(th_end - b) / (th_hi - th_lo)) + 2))
            if abs(th_end - b) < 1e-12:
                continue
            f = lambda t, Z: self.m.rhs(rho * np.exp(1j * t), Z) * 1j * rho * np.exp(1j * t)
            sol = solve_ivp(f, (b, th_end), Yb, method="DOP853", rtol=TOL_INT, atol=1e-16, t_eval=tt)
            for t, Z in zip(sol.t, sol.y.T):
                Q, dQ = self.Q_dQ(rho * np.exp(1j * t), Z)
                out.append((t, abs(Q / dQ), abs(Q)))
        return sorted(out)

    def Q_dQ(self, xi, Y):
        D, S, Cc = self.m.unpack(Y)
        dD = self.m.unpack(self.m.rhs(xi, Y))[0]
        return np.sum(D * D[::-1]), 2 * np.sum(D[::-1] * dD)

    def ev(self, xi, fa=None):
        Y = self.state(xi, fa)
        Q, dQ = self.Q_dQ(xi, Y)
        return Q, dQ, Y

    def radial_scan(self, th, rmax, n=80, fa=None):
        """|Q/Q'| along the radial line at angle th, from f_a r1 to rmax, by dense output (the path of `state`)"""
        fa = self.fa if fa is None else fa
        ra = max(fa * self.r1, self.r0)
        Y = self.m.integrate(self.ray(ra), "arc", self.sgn * PHI, th, ra, TOL_INT)
        u = np.exp(1j * th)
        f = lambda t, Z: self.m.rhs(t * u, Z) * u
        rr = np.linspace(ra, rmax, n)
        sol = solve_ivp(f, (ra, rmax), Y, method="DOP853", rtol=TOL_INT, atol=1e-16, t_eval=rr)
        out = []
        for r, Z in zip(sol.t, sol.y.T):
            Q, dQ = self.Q_dQ(r * u, Z)
            out.append((r, Q / dQ, abs(Q)))
        return out


# ---------------- finder (works on any ev(xi) -> (Q, dQ, Y))
def newton_pole(ev, xi, r1, maxit=40, cap=0.1, expo=1.0):
    """Newton on 1/Q (Q ~ t^-expo: step expo*Q/Q'); returns (xi, converged, |Q| at the end, last step)"""
    k = 2.0 if "exp" in MUT else expo
    step = np.inf
    Q = Q0 = 0.0
    for it in range(maxit):
        try:
            Q, dQ, _ = ev(xi)
        except Exception:
            return xi, False, abs(Q), step
        if it == 0:
            Q0 = abs(Q)
        if abs(Q) < 1e-2 * Q0:                 # heading for a zero of Q, not a pole
            return xi, False, abs(Q), step
        step = k * Q / dQ
        if abs(step) > cap * r1:
            step *= cap * r1 / abs(step)
        xi = xi + step
        if abs(step) < 1e-10 * r1:
            try:
                Q, dQ, _ = ev(xi)
            except Exception:
                return xi, True, np.inf, abs(step)       # the integrator cannot go closer: a pole
            return xi, abs(Q) > 1e4 / r1, abs(Q), abs(step)
    return xi, False, abs(Q), abs(step)


def dedupe(poles, r1, tol=1e-6):
    out = []
    for p in poles:
        if all(abs(p - q) > tol * r1 for q in out):
            out.append(p)
    return out


def exponents(ev, xi_p, r1, ts=(1e-3, 1e-4, 1e-5), ang=0.7):
    """slopes d log|Y_i| / d log t of the state's components, D (4), S (4), c (5), and of Q, from points xi_p + t e^{i ang}"""
    vals = []
    for t in ts:
        Q, dQ, Y = ev(xi_p + t * r1 * np.exp(1j * ang))
        vals.append((np.abs(Y), abs(Q)))
    lt = np.log(np.array(ts[1:])) - np.log(np.array(ts[:-1]))
    sl = []
    for i in range(len(vals) - 1):
        sl.append(np.append((np.log(vals[i + 1][0]) - np.log(vals[i][0])), np.log(vals[i + 1][1]) - np.log(vals[i][1])) / lt[i])
    return np.array(sl[-1])      # at the smallest t: components then Q


def find_poles_polar(lat, rho_f=(0.6, 1.4), nrho=17, th_range=(-0.9, 0.5), thr=0.12):
    """the same on the polar sheet of a deformed contour: seeds from scans along arcs of radius rho in rho_f r1"""
    r1 = lat.r1
    seeds = []
    for rf in np.linspace(rho_f[0], rho_f[1], nrho):
        sc = lat.arc_scan(rf * r1, th_range[0], th_range[1], n=60)
        v = np.array([t[1] for t in sc]) / r1
        big = 3 * np.median([t[2] for t in sc])
        for i in range(len(v)):
            if v[i] < thr and sc[i][2] > big and (i == 0 or v[i] <= v[i - 1]) and (i == len(v) - 1 or v[i] <= v[i + 1]):
                seeds.append(rf * r1 * np.exp(1j * sc[i][0]))
    found = []
    for s_ in seeds:
        p, ok, q, st = newton_pole(lat.ev, s_, r1)
        if ok:
            found.append(p)
    return dedupe(found, r1), len(seeds)


def find_poles(lat, rmax_f=1.5, thetas=None, thr=0.15, nr=60, log=None, rmin_f=0.5):
    """seeds: local minima of |Q/Q'| / r1 below thr along radial lines; Newton from each; the confirmed poles"""
    r1 = lat.r1
    if lat.beta is not None:
        return find_poles_polar(lat)
    thetas = thetas if thetas is not None else np.concatenate([lat.sgn * np.linspace(0.0, PHI, 17), -lat.sgn * np.array([0.05, 0.1, 0.2, 0.3, 0.45, 0.6]), np.array([-0.02, -0.01, -0.003, 0.003, 0.01, 0.02])])
    seeds = []
    for th in thetas:
        sc = [t for t in lat.radial_scan(th, rmax_f * r1, n=nr) if t[0] >= rmin_f * r1]
        v = np.array([abs(z) for _, z, _ in sc]) / r1
        big = 3 * np.median([a for _, _, a in sc])          # a zero of Q also has small |Q/Q'|: a pole has a large |Q|
        for i in range(len(v)):
            if v[i] < thr and sc[i][2] > big and (i == 0 or v[i] <= v[i - 1]) and (i == len(v) - 1 or v[i] <= v[i + 1]):
                seeds.append(sc[i][0] * np.exp(1j * th))
    found = []
    for s in seeds:
        p, ok, q, st = newton_pole(lat.ev, s, r1)
        if ok:
            found.append(p)
    found = dedupe(found, r1)
    return found, len(seeds)


# ---------------- planted control: y' = y^3 + a y, z = y^-2 obeys z' = -2 - 2 a z, so z = -1/a + K e^{-2 a xi}:
# poles where z = 0, xi_p = xi_0 + log(1 + a z_0 ... ) in closed form (principal one nearest below)
def planted(a=0.6 + 0.3j, y0=0.45 - 0.2j, xi0=0.0 + 0.0j):
    z0 = y0 ** -2
    # z(xi) = -1/a + (z0 + 1/a) e^{-2 a (xi - xi0)} = 0  ->  e^{-2 a (xi - xi0)} = (1/a) / (z0 + 1/a)
    w = (1 / a) / (z0 + 1 / a)
    base = -np.log(w) / (2 * a)
    period = 2j * np.pi / (2 * a)
    cands = [xi0 + base + k * period for k in range(-6, 7)]
    return a, y0, xi0, cands


def planted_check():
    a, y0, xi0, cands = planted()

    def ev(xi):
        sol = solve_ivp(lambda t, y: (y ** 3 + a * y) * (xi - xi0), (0, 1), np.array([y0], complex), method="DOP853", rtol=1e-13, atol=1e-16)
        y = sol.y[:, -1]
        Q = y[0] ** 2
        dQ = 2 * y[0] * (y[0] ** 3 + a * y[0])
        return Q, dQ, y

    # seed near the planted pole: 20 % off
    target = min(cands, key=lambda c: abs(c - xi0))
    ok_all = True
    for seed_off in (0.3 + 0.1j, -0.2 + 0.25j, 0.1 - 0.3j):
        p, ok, q, st = newton_pole(ev, target + seed_off * 0.5, 1.0, maxit=60)
        err = min(abs(p - c) for c in cands)
        print(f"planted: seed offset {seed_off:.2f}: converged {ok}, pole {p:.10f}, nearest exact {min(cands, key=lambda c: abs(c - p)):.10f}, error {err:.2e}")
        ok_all &= ok and err < 1e-6
    sl = exponents(ev, target, 1.0, ts=(1e-3, 1e-4, 1e-5))
    print(f"planted: exponents  y {sl[0]:.4f} (expected -0.5)  Q {sl[-1]:.4f} (expected -1)")
    ok_all &= abs(sl[0] + 0.5) < 0.01 and abs(sl[-1] + 1) < 0.01
    return ok_all


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    if pos[0] == "planted":
        sys.exit(0 if planted_check() else 1)


# ---------------- which arc radii give the same lateral sum at the matching point
FGRID = (0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 1.0, 1.025, 1.05, 1.1, 1.15, 1.2, 1.3)


def sheets(lat, fgrid=FGRID, bar=1e-6):
    """D at xi = r1 (real) by the contour 'arc at f r1, then out the real axis', for each f: the plateaus are the arc radii
    between which no singularity lies (a singularity between two arcs changes the value; arcs on a plateau agree to ~1e-10)"""
    Ds = []
    for f in fgrid:
        try:
            Y = lat.state(lat.r1 + 0j, fa=f)
            Ds.append(lat.m.unpack(Y)[0])
        except Exception:
            Ds.append(None)
    out, labels, lab = [], [], 0
    for i, D in enumerate(Ds):
        if D is None:
            labels.append(-1)
            continue
        if i > 0 and Ds[i - 1] is not None:
            d = np.abs(D - Ds[i - 1]).max() / max(np.abs(D).max(), np.abs(Ds[i - 1]).max())
            if d > bar:
                lab += 1
        elif i > 0:
            lab += 1
        labels.append(lab)
    return Ds, labels


def sheets_run(recfile, ks, out_csv, sgns=(-1, 1)):
    from complex_amp_jac import records, rec_point
    recs = [q for q in records(recfile) if q.get("stage") != "fail"]
    rows = []
    for k in ks:
        q = recs[k]
        x, A, F3, Fm3, r1 = rec_point(q)
        for sgn in sgns:
            lat = Lateral(A, F3, Fm3, r1, sgn)
            Ds, labels = sheets(lat)
            for f, D, lb in zip(FGRID, Ds, labels):
                rows.append((k, abs(x), float(np.angle(x)), sgn, f, lb, -1.0 if D is None else float(abs(D[lat.m.L + 3])), -1.0 if D is None else float(abs(D[lat.m.L + 1]))))
            plateaus = {}
            for f, lb in zip(FGRID, labels):
                plateaus.setdefault(lb, []).append(f)
            print(f"k {k} arg {np.angle(x):+.4f} sgn {sgn:+d}: " + "  ".join(f"[{v[0]}..{v[-1]}]" for v in plateaus.values()), flush=True)
    with open(out_csv, "a") as fo:
        for r in rows:
            fo.write(",".join(map(str, r)) + "\n")


if __name__ == "__main__" and pos[0] == "sheets":
    ks = list(range(int(pos[2]), int(pos[3]) + 1, int(pos[4])))
    sheets_run(pos[1], ks, pos[5])


def map_run(recfile, k, sgn, fa, out_csv=None, rmax_f=1.5, shift=None):
    """the singularities of the lateral sum SGN at record k (the state is that of the record, or of `shift` = (x, u3, um3) if given),
    on the sheet of the arc at fa r1; one line per pole with the exponents of D, S, c and Q there"""
    from complex_amp_jac import records, rec_point
    recs = [q for q in records(recfile) if q.get("stage") != "fail"]
    q = recs[k]
    x, A, F3, Fm3, r1 = rec_point(q)
    lat = Lateral(A, F3, Fm3, r1, sgn, fa=fa)
    t0 = time.time()
    P, ns = find_poles(lat, rmax_f=rmax_f)
    rows = []
    for p in sorted(P, key=lambda p: abs(p)):
        sl = exponents(lat.ev, p, r1)
        rows.append((os.path.basename(recfile), k, float(np.angle(x)), sgn, fa, float((p / r1).real), float((p / r1).imag), float(abs(p) / r1), float(np.angle(p)),
                     float(sl[:4].mean()), float(sl[4:8].mean()), float(sl[8:13].mean()), float(sl[-1])))
        print(f"  pole {abs(p)/r1:.4f} r1 at angle {np.angle(p):+.4f}: slopes D {sl[:4].mean():.3f} S {sl[4:8].mean():.3f} c {sl[8:13].mean():.3f} Q {sl[-1]:.3f}", flush=True)
    print(f"k {k} arg {np.angle(x):+.4f} sgn {sgn:+d} fa {fa}: {ns} seeds, {len(P)} poles, {time.time()-t0:.0f} s", flush=True)
    if out_csv:
        with open(out_csv, "a") as fo:
            for r in rows:
                fo.write(",".join(map(str, r)) + "\n")
    expect = (-1 / 3 if "expo" in MUT else -0.5, -1.0, -0.5, -1.0)         # D, S, c, Q
    bad = [r for r in rows if max(abs(r[9] - expect[0]), abs(r[10] - expect[1]), abs(r[11] - expect[2]), abs(r[12] - expect[3])) > 0.05]
    print(f"exponents D {expect[0]:.2f}, S {expect[1]:.0f}, c {expect[2]:.1f}, Q {expect[3]:.0f} within 0.05 at {len(rows) - len(bad)} of {len(rows)} poles")
    return rows, not bad and len(rows) > 0


if __name__ == "__main__" and pos[0] == "map":
    _, good = map_run(pos[1], int(pos[2]), int(pos[3]), float(opt.get("fa", 0.7)), opt.get("csv"), float(opt.get("rmax", 1.5)))
    sys.exit(0 if good else 1)


# ---------------- tuning with a deformed contour for the lower sum: jac_eval with the path block replaced
CONTOUR = dict(f=0.7, fu=0.7, beta=0.0)     # lower: arc at f r1 up to angle beta, radial to r1 at beta, arc at r1 down to 0


def contour_path(m, Z, nt, sgn, r0, r1, rtol):
    """the path of one lateral sum for the Jacobian code, to the matching point xi_m = r1 e^{i gam} (r1 here is its modulus):
    upper = ray, arc at fu r1 to gam, radial; lower = ray to f r1, arc to beta, radial at angle beta to r1, arc at r1 to gam
    (beta = gam = 0: complex_amp_jac's contour with ARC_FRAC = f)"""
    phi, ga = PHI, CONTOUR.get("gam", 0.0)
    if sgn == 1:
        ra = CONTOUR["fu"] * r1
        Z = m.integrate_aug(Z, nt, "ray", r0, ra, phi, rtol)
        Z = m.integrate_aug(Z, nt, "arc", phi, ga, ra, rtol)
        return m.integrate_aug(Z, nt, "ray", ra, r1, ga, rtol) if ra != r1 else Z
    if CONTOUR.get("spec"):
        # a polyline of rays and arcs for the lower sum, in units of r1: ("start", rho), then ("arc", rho, theta_end) and ("ray", rho_end)
        (_, rho0), rest = CONTOUR["spec"][0], CONTOUR["spec"][1:]
        Z = m.integrate_aug(Z, nt, "ray", r0, rho0 * r1, -phi, rtol)
        rho, th = rho0, -phi
        for seg in rest:
            if seg[0] == "arc":
                Z = m.integrate_aug(Z, nt, "arc", th, seg[2], rho * r1, rtol)
                th = seg[2]
            else:
                Z = m.integrate_aug(Z, nt, "ray", rho * r1, seg[1] * r1, th, rtol)
                rho = seg[1]
        return Z
    ra, be = CONTOUR["f"] * r1, CONTOUR["beta"]
    Z = m.integrate_aug(Z, nt, "ray", r0, ra, -phi, rtol)
    Z = m.integrate_aug(Z, nt, "arc", -phi, be, ra, rtol)
    if ra != r1:
        Z = m.integrate_aug(Z, nt, "ray", ra, r1, be, rtol)
    return m.integrate_aug(Z, nt, "arc", be, ga, r1, rtol) if be != ga else Z


PAR2 = False                    # `go --par2`: the two lateral sums of one evaluation on two processes


def two_sides(fn):
    """{+1: fn(+1), -1: fn(-1)}; with PAR2 the side -1 is computed in a forked child and returned through a pipe"""
    if not PAR2:
        return {1: fn(1), -1: fn(-1)}
    import os
    import pickle
    r, w = os.pipe()
    pid = os.fork()
    if pid == 0:
        try:
            os.close(r)
            with os.fdopen(w, "wb") as f:
                f.write(pickle.dumps(fn(-1)))
        finally:
            os._exit(0)
    os.close(w)
    up = fn(1)
    with os.fdopen(r, "rb") as f:
        data = f.read()
    os.waitpid(pid, 0)
    return {1: up, -1: pickle.loads(data)}


def make_jac_eval():
    """complex_amp_jac.jac_eval with its three-segment path replaced by contour_path (the same source otherwise)"""
    import inspect
    import complex_amp_jac as J
    src = inspect.getsource(J.jac_eval)
    old = '''        ra = ARC_FRAC * r1
        Z = m.integrate_aug(Z, nt, "ray", r0, ra, sgn * phi, rtol)
        Z = m.integrate_aug(Z, nt, "arc", sgn * phi, 0.0, ra, rtol)
        if ra != r1:
            Z = m.integrate_aug(Z, nt, "ray", ra, r1, 0.0, rtol)
'''
    assert old in src, "complex_amp_jac.jac_eval changed: the path block is not found"
    src = src.replace(old, "        Z = contour_path(m, Z, nt, sgn, r0, r1, rtol)\n").replace("def jac_eval(", "def jac_eval_c(")
    # the matching point xi_m = r1 e^{i gam}: the demixing's powers and exponential are taken there (the zero set does not change)
    for a, b in (("sc = np.exp(1 / (2 * r1 * r1)) * r1 ** (-2 * F2)", "XM = r1 * np.exp(1j * CONTOUR.get('gam', 0.0))\n    sc = np.exp(1 / (2 * XM * XM)) * XM ** (-2 * F2)"),
                 ("pref = lambda nu: r1 ** (2j * nu * w)", "pref = lambda nu: XM ** (2j * nu * w)"),
                 ("dsc = sc * (-2 * np.log(r1)) * dF2", "dsc = sc * (-2 * np.log(XM)) * dF2")):
        assert a in src, a
        src = src.replace(a, b)
    # the two lateral sums are independent: with PAR2 the lower one runs in a forked child (the same arithmetic, so the same bits)
    a = "    for sgn in (1, -1):\n"
    assert src.count(a) == 1 and "        sides[sgn] = [m.unpack(Z[i * n:(i + 1) * n])[0] for i in range(nt + 1)]\n" in src
    src = src.replace(a, "    def _side(sgn):\n").replace("        sides[sgn] = [m.unpack(Z[i * n:(i + 1) * n])[0] for i in range(nt + 1)]\n",
                                                      "        return [m.unpack(Z[i * n:(i + 1) * n])[0] for i in range(nt + 1)]\n    sides = two_sides(_side)\n")
    ns = dict(vars(J))
    ns["two_sides"] = two_sides
    ns["contour_path"] = contour_path
    ns["CONTOUR"] = CONTOUR
    exec(compile(src, "<jac_eval_c>", "exec"), ns)
    return ns["jac_eval_c"]


class ProbC:
    """complex_amp_jac.Prob with the contour above"""
    JE = None

    def __init__(self, x, r1):
        self.x, self.A, self.r1 = complex(x), np.sqrt(complex(x)), r1
        self.FA = None

    def fj(self, p):
        F, J_ = ProbC.JE(self.A, p[0], p[1], self.r1, full=True, withA=True)
        self.FA = J_[:2, 2] / (2 * self.A)
        return F[:2], J_[:2, :2]

    def f(self, p):
        return ProbC.JE(self.A, p[0], p[1], self.r1)[0]

    def to_p(self, u):
        return np.array(u) * self.A

    def du_dx(self, p, J_):
        import complex_amp_jac as J
        return J.du_dx(self, p, J_)


# ---------------- continuation with the contour chosen from the poles
def contour_points(f, beta, r1, n=240):
    """sample points of the lower contour: the ray, the arc at f r1 to beta, the radial leg, the arc at r1 to 0"""
    pts = [r * np.exp(-1j * PHI) for r in np.linspace(0.3 * r1, f * r1, n // 4)]
    pts += [f * r1 * np.exp(1j * t) for t in np.linspace(-PHI, beta, n)]
    pts += [r * np.exp(1j * beta) for r in np.linspace(f * r1, r1, n // 2)]
    pts += [r1 * np.exp(1j * t) for t in np.linspace(beta, 0.0, max(2, n // 8))]
    return np.array(pts)


def clearance(poles, f, beta, r1):
    """distance of the nearest pole from the contour, over r1"""
    if not len(poles):
        return 9.9
    pts = contour_points(f, beta, r1)
    return float(min(np.abs(pts - p).min() for p in poles) / r1)


def admissible(poles, f, b_old, b_new, r1):
    """no pole between the old and the new leg (angles between the two betas, radius between f r1 and r1)"""
    lo, hi = min(b_old, b_new), max(b_old, b_new)
    return not any(lo < np.angle(p) < hi and f * r1 < abs(p) < r1 for p in poles)


def choose_beta(poles, f, b_old, r1, grid=None):
    grid = np.arange(-0.6, 0.31, 0.025) if grid is None else grid
    best = None
    for b in grid:
        if not admissible(poles, f, b_old, b, r1):
            continue
        c = clearance(poles, f, b, r1)
        if best is None or c > best[0] + 1e-9 or (abs(c - best[0]) < 1e-9 and abs(b - b_old) < abs(best[1] - b_old)):
            best = (c, float(b))
    return best


def pole_map(x, u, r1, f, sgn=-1, extra=()):
    """the poles of the lower (sgn -1) or upper sum on the sheet of the arc at f r1: the finder's, plus Newton from `extra` (the poles of the
    previous point, which the finder's seeds can miss when a pole sits close to a scan line's dip)"""
    A = np.sqrt(complex(x))
    lat = Lateral(A, u[0] * A, u[1] * A, r1, sgn, fa=f)
    P, ns = find_poles(lat, rmax_f=1.3)
    for s_ in extra:
        p, ok, q, st = newton_pole(lat.ev, s_, r1)
        if ok and abs(p - s_) < 0.05 * r1:
            P.append(p)
    return dedupe(P, r1)


def walk_c(recfile, k0, out, arg_to, f=0.7, beta0=-0.1, dx0=0.02, dxmax=0.12, tmax=3000.0, log=print, tracked0=None, spec=None):
    """continue the lower-sum-contour family along |x| from record k0 of RECFILE (arg increasing) to arg_to, choosing beta from the
    poles of the last accepted point; one line per accepted point to OUT (jsonl)"""
    import complex_amp_jac as J
    ProbC.JE = make_jac_eval()
    recs = [q for q in J.records(recfile) if q.get("stage") != "fail"][: k0 + 1]
    hist = [(complex(*q["x"]), np.array([complex(*q["u"][0]), complex(*q["u"][1])]), None) for q in recs[-6:]]
    x1 = hist[-1][0]
    R = abs(x1)
    sg = 1.0 if np.angle(x1 / hist[-2][0]) > 0 else -1.0
    CONTOUR.update(f=f, fu=f, beta=beta0, spec=spec, gam=0.0)
    r1 = C.r1_of(x1)
    res = J.tune_point(x1, hist[-1][1], r1, cls=ProbC)
    log(f"start x {x1:.4f} arg {np.angle(x1):.4f} beta {beta0}: ok {res['ok']} ndz {res['ndz']:.1e}")
    if not res["ok"]:
        return None
    hist[-1] = (x1, res["u"], res["du"])
    beta, s, dx, halv, t0 = beta0, 0.0, dx0, 0, time.time()
    fo = open(out, "a")
    c2 = lambda z: [float(z.real), float(z.imag)]
    tracked = [] if tracked0 is None else list(tracked0)
    while time.time() - t0 < tmax:
        a_now = np.angle(x1 * np.exp(1j * sg * s / R))
        if (arg_to - a_now) * sg <= 1e-9:
            log("reached the target angle")
            break
        h = min(dx, abs(arg_to - a_now) * R)
        x = x1 * np.exp(1j * sg * (s + h) / R)
        guess = J.predictor(hist, x)
        t1 = time.time()
        try:
            res = J.tune_point(x, guess, r1, cls=ProbC)
            why = "" if res["ok"] else res["why"]
        except Exception as e_:                      # noqa: BLE001
            res, why = None, repr(e_)[:100]
        if res is not None and res["ok"]:
            jump = float(np.max(np.abs(res["u"] - guess) / np.abs(guess)))
            if jump > 3e-3 and len(hist) >= 3:
                why = f"F_3 jumped {jump:.1e} from the prediction"
        if why:
            halv += 1
            log(f"   halving at arg {np.angle(x):.4f}: {why} ({halv})")
            fo.write(json.dumps(dict(stage="fail", x=c2(x), why=why, beta=beta)) + "\n")
            fo.flush()
            dx = h / 2
            if halv > 8:
                log("STOP: more than 8 halvings")
                break
            continue
        halv = 0
        u = res["u"]
        if spec:
            A_ = np.sqrt(x)
            poles = []
            cl_now, where = scan_contour(Lateral(A_, u[0] * A_, u[1] * A_, r1, -1, fa=0.7), spec)
            new = beta
        else:
            poles = pole_map(x, u, r1, f, extra=tracked)
            tracked = [p for p in poles if abs(p) < 1.5 * r1]
            cl_now = clearance(poles, f, beta, r1)
            ch = choose_beta(poles, f, beta, r1)
            new = ch[1] if ch is not None and ch[0] > cl_now + 0.02 and cl_now < 0.04 else beta
        near = sorted((round(abs(p) / r1, 4), round(float(np.angle(p)), 4)) for p in poles if abs(p) < 1.15 * r1)[:3]
        fo.write(json.dumps(dict(stage="arc", x=c2(x), r1=r1, u=[c2(u[0]), c2(u[1])], du=[c2(res["du"][0]), c2(res["du"][1])], rho=res["rho"],
                                 ndz=res["ndz"], dx=h, beta=beta, f=f, clear=cl_now, near=near, guess_err=jump, sec=round(time.time() - t1, 1))) + "\n")
        fo.flush()
        log(f"   arg {np.angle(x):.4f} (|x| {abs(x):.3f}) dx {h:.3f} beta {beta:+.3f} clearance {cl_now:.3f} rho {res['rho']:.1e} jump {jump:.1e} near {near} {time.time()-t1:.0f} s")
        hist.append((x, u, res["du"]))
        hist = hist[-8:]
        s += h
        dx = min(dxmax, h * 1.5)
        if new != beta:
            # moving the leg must not move the root: the Newton step of the new contour at the accepted root is tiny when no pole lies between
            CONTOUR["beta"] = new
            Fn, Jn = ProbC.JE(np.sqrt(x), u[0] * np.sqrt(x), u[1] * np.sqrt(x), r1)
            stp = float(np.max(np.abs(np.linalg.solve(Jn, Fn) / (u * np.sqrt(x)))))
            if stp < 1e-7:
                log(f"   contour beta {beta:+.3f} -> {new:+.3f} (the root moves by {stp:.1e})")
                beta = new
            else:
                log(f"   contour beta {beta:+.3f} -> {new:+.3f} refused: the root would move by {stp:.1e} (a pole between the legs)")
            CONTOUR["beta"] = beta
    fo.close()
    return time.time() - t0


# ---------------- check: two contours give the same root
def root_at(rec, f, beta, fu=None, polish=3):
    """the root of the contour (f, beta) from the record's: Newton with the exact Jacobian, `polish` steps past the tuner's tolerance.
    Returns (p = (F_3, F_-3), the first Newton step's size relative to p, the last one's)"""
    import complex_amp_jac as J
    ProbC.JE = make_jac_eval()
    x, A, F3, Fm3, r1 = J.rec_point(rec)
    CONTOUR.update(f=f, fu=f if fu is None else fu, beta=beta)
    p = np.array([F3, Fm3])
    steps = []
    for _ in range(polish + 2):
        F, Jm = ProbC.JE(A, p[0], p[1], r1)
        d = np.linalg.solve(Jm, F)
        steps.append(float(np.max(np.abs(d / p))))
        p = p - d
    return p, steps[0], steps[-1]


def compare(recfile, k, c1, c2, bar=1e-8):
    """the root with the contour c1 = (f, beta) and with c2, from the same record: exit 0 when they agree within bar (both contours on one
    side of every singularity); a contour moved across a pole gives another root, or none (exit 1: the control)"""
    from complex_amp_jac import records
    recs = [q for q in records(recfile) if q.get("stage") != "fail"]
    rec = recs[k]
    if "cross" in MUT:                                  # the control: the second leg on the other side of the pole near the real axis
        c2 = (c2[0], 0.05)
    p1, a1, b1 = root_at(rec, *c1)
    p2, a2, b2 = root_at(rec, *c2)
    dd = float(np.max(np.abs(p1 - p2) / np.abs(p1)))
    print(f"record {k}: contour {c1}: first Newton step {a1:.1e}, last {b1:.1e}; contour {c2}: first {a2:.1e}, last {b2:.1e}; "
          f"roots differ by {dd:.2e} (bar {bar:.0e})")
    return dd <= bar and b1 < bar and b2 < bar, dd


if __name__ == "__main__" and pos[0] == "compare":
    # compare RECFILE K f1 beta1 f2 beta2
    ok, dd = compare(pos[1], int(pos[2]), (float(pos[3]), float(pos[4])), (float(pos[5]), float(pos[6])))
    sys.exit(0 if ok else 1)


# ---------------- the table of 7.11: poles and the contour's clearance at chosen angles of x
def clearance_upper(poles, f, r1):
    """the upper sum's contour: ray, arc at f r1 from +phi to 0, radial to r1 (the mirror of the lower one at beta = 0)"""
    if not len(poles):
        return 9.9
    pts = [r * np.exp(1j * PHI) for r in np.linspace(0.3 * r1, f * r1, 60)]
    pts += [f * r1 * np.exp(1j * t) for t in np.linspace(PHI, 0.0, 200)]
    pts += [r * np.exp(0j) for r in np.linspace(f * r1, r1, 80)]
    pts = np.array(pts)
    return float(min(np.abs(pts - p).min() for p in poles) / r1)


def table(files, targets, out_csv, tol=0.02):
    from complex_amp_jac import records
    recs = []
    for fn in files:
        recs += [q for q in records(fn) if q.get("stage") == "arc" and q.get("beta") is not None]
    rows = []
    for tg in targets:
        q = min(recs, key=lambda q: abs(np.angle(complex(*q["x"])) - tg))
        x = complex(*q["x"])
        if abs(np.angle(x) - tg) > tol:
            print(f"arg {tg:+.2f}: no record within {tol}")
            continue
        u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
        r1, f, beta = q["r1"], q["f"], q["beta"]
        PL = pole_map(x, u, r1, f, sgn=-1)
        PU = pole_map(x, u, r1, f, sgn=+1)
        cl, cu = clearance(PL, f, beta, r1), clearance_upper(PU, f, r1)
        nl = sorted((abs(p) / r1, float(np.angle(p))) for p in PL if abs(p) < 1.3 * r1)[:4]
        nu = sorted((abs(p) / r1, float(np.angle(p))) for p in PU if abs(p) < 1.3 * r1)[:4]
        rows.append((tg, float(np.angle(x)), f, beta, cl, cu, str(nl).replace(",", ";"), str(nu).replace(",", ";")))
        print(f"arg {np.angle(x):+.4f} f {f} beta {beta:+.3f}: lower clearance {cl:.3f} upper {cu:.3f}; lower poles {[(round(a, 3), round(b, 3)) for a, b in nl]}; "
              f"upper {[(round(a, 3), round(b, 3)) for a, b in nu]}", flush=True)
    with open(out_csv, "w") as fo:
        fo.write("target_arg,arg_x,f,beta,lower_clearance_over_r1,upper_clearance_over_r1,lower_poles_radius_angle,upper_poles_radius_angle\n")
        for r in rows:
            fo.write(",".join(map(str, r)) + "\n")


if __name__ == "__main__" and pos[0] == "table":
    # table OUT.csv FILE [FILE ...]  (angles -2.3 to -1.9 by 0.05)
    table(pos[2:], [round(a, 2) for a in np.arange(-2.30, -1.899, 0.05)], pos[1])


# ---------------- the CSVs of 7.11 from the raw outputs
def collect(opt):
    """data/complex_amp_sing_*.csv from the run files: --poles=F,.. (map --csv), --sheets=F,.. (sheets), --walk=F,.. (walkc jsonl),
    --ray=F (a ray walk's jsonl); each written next to this script's data folder"""
    d = os.path.join(HERE, "data")
    if "poles" in opt:
        with open(os.path.join(d, "complex_amp_sing_poles.csv"), "w") as fo:
            fo.write("file,record,arg_x,sum,arc_fraction,pole_re_over_r1,pole_im_over_r1,pole_modulus_over_r1,pole_angle,slope_D,slope_S,slope_c,slope_Q\n")
            seen = set()
            for fn in opt["poles"].split(","):
                for line in open(fn):
                    if line.strip() and line not in seen:
                        seen.add(line)
                        fo.write(line)
    if "sheets" in opt:
        with open(os.path.join(d, "complex_amp_sing_sheets.csv"), "w") as fo:
            fo.write("record,abs_x,arg_x,sum,arc_fraction,plateau_label,abs_D3_at_r1,abs_D1_at_r1\n")
            for fn in opt["sheets"].split(","):
                for line in open(fn):
                    if line.strip():
                        fo.write(line)
    if "walk" in opt:
        with open(os.path.join(d, "complex_amp_sing_walk.csv"), "w") as fo:
            fo.write("contour,arg_x,abs_x,leg_angle_beta,scan_estimate_or_finder_clearance_over_r1,rho,guess_err,sec,nearest_finder_poles_radius_angle\n")
            for item in opt["walk"].split(","):
                fn, _, label = item.partition("|")
                for q in (json.loads(l) for l in open(fn) if l.strip().endswith("}")):
                    if q.get("stage") == "arc":
                        x = complex(*q["x"])
                        be = 'spec' if label.startswith('bulge') else q['beta']
                        fo.write(f"{label or 'leg'},{np.angle(x)},{abs(x)},{be},{q.get('clear')},{q['rho']},{q['guess_err']},{q['sec']},"
                                 f"{str(q.get('near')).replace(',', ';')}\n")
    if "ray" in opt:
        with open(os.path.join(d, "complex_amp_sing_ray12.csv"), "w") as fo:
            fo.write("abs_x,arg_x,r1,abs_S1,fit_spread_over_abs_S1,rho\n")
            for q in (json.loads(l) for l in open(opt["ray"]) if l.strip().endswith("}")):
                if q.get("stage") not in ("fail", None):
                    x, S = complex(*q["x"]), complex(*q["S"])
                    fo.write(f"{abs(x)},{np.angle(x)},{q['r1']},{abs(S)},{q['spread'] / abs(S)},{q['rho']}\n")


if __name__ == "__main__" and pos[0] == "collect":
    collect(opt)



# ---------------- the clearance measured along the contour itself
GSPEC = [("start", 0.7), ("arc", 0.7, -0.25), ("ray", 1.08), ("arc", 1.08, -0.06), ("ray", 1.0), ("arc", 1.0, 0.0)]


def scan_contour(lat, spec, n=160):
    """integrate the lower sum along the polyline `spec` (in units of r1) with dense output; returns the nearest approach of a pole as
    min |Q/Q'| / r1 over points where |Q| is large (a zero of Q also has small |Q/Q'|; |Q/Q'| is the distance to a pole only when
    that is small, and otherwise an underestimate: the clearance is conservative) and where along the contour it is"""
    r1, m = lat.r1, lat.m
    rho, th = spec[0][1], -PHI
    Y = lat.ray(rho * r1)
    pts = []

    def seg(Y, kind, a, b, par):
        tt = np.linspace(a, b, n)
        if kind == "arc":
            fun = lambda t, Z: m.rhs(par * np.exp(1j * t), Z) * 1j * par * np.exp(1j * t)
            xi = lambda t: par * np.exp(1j * t)
        else:
            u = np.exp(1j * par)
            fun = lambda t, Z: m.rhs(t * u, Z) * u
            xi = lambda t: t * u
        sol = solve_ivp(fun, (a, b), Y, method="DOP853", rtol=TOL_INT, atol=1e-16, t_eval=tt)
        for t, Z in zip(sol.t, sol.y.T):
            Q, dQ = lat.Q_dQ(xi(t), Z)
            pts.append((abs(Q / dQ) / r1, abs(Q), xi(t) / r1))
        return sol.y[:, -1]
    for sg in spec[1:]:
        if sg[0] == "arc":
            Y = seg(Y, "arc", th, sg[2], rho * r1)
            th = sg[2]
        else:
            Y = seg(Y, "ray", rho * r1, sg[1] * r1, th)
            rho = sg[1]
    med = np.median([p[1] for p in pts])
    cands = [p for p in pts if p[1] > 0.3 * med]
    best = min(cands, key=lambda p: p[0]) if cands else (9.9, 0.0, 0j)
    return float(best[0]), complex(best[2])


def class_check(rec, spec, ref_contour=None):
    """Newton step of the contour `spec` from the record's root (the record is a root of its own contour): small when the two are
    the same class (no pole between them)"""
    import complex_amp_jac as J
    ProbC.JE = make_jac_eval()
    x, A, F3, Fm3, r1 = J.rec_point(rec)
    p = np.array([F3, Fm3])
    CONTOUR.update(f=0.7, fu=0.7, beta=0.0, gam=0.0, spec=spec)
    F, Jm = ProbC.JE(A, F3, Fm3, r1)
    return float(np.max(np.abs(np.linalg.solve(Jm, F) / p)))


def rows_run(recfile, ks, spec, out_csv, tag):
    """for records ks of RECFILE: the class check of `spec` against the record's root and the contour's clearance, to out_csv"""
    from complex_amp_jac import records
    recs = [q for q in records(recfile) if q.get("stage") != "fail"]
    with open(out_csv, "a") as fo:
        for k in ks:
            q = recs[k]
            x = complex(*q["x"])
            A = np.sqrt(x)
            u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
            r1 = C.r1_of(x)
            st = class_check(q, spec)
            lat = Lateral(A, u[0] * A, u[1] * A, r1, -1, fa=0.7)
            cl, where = scan_contour(lat, spec)
            up = Lateral(A, u[0] * A, u[1] * A, r1, +1, fa=0.7)
            clu = scan_contour_upper(up)
            print(f"{tag} k {k} arg {np.angle(x):+.4f}: Newton step of the contour from the record's root {st:.1e}; lower clearance {cl:.3f} r1 at {where:.3f}; "
                  f"upper (arc 0.7 then axis) {clu:.3f}", flush=True)
            fo.write(f"{tag},{k},{np.angle(x)},{abs(x)},{st},{cl},{where.real},{where.imag},{clu}\n")
            fo.flush()


def scan_contour_upper(lat, f=0.7, n=160):
    """the upper sum's contour (ray, arc at f r1 to 0, radial to r1): the nearest approach of a pole as in scan_contour"""
    r1, m = lat.r1, lat.m
    Y = lat.ray(f * r1)
    pts = []
    for kind, a, b, par in (("arc", PHI, 0.0, f * r1), ("ray", f * r1, r1, 0.0)):
        tt = np.linspace(a, b, n)
        if kind == "arc":
            fun = lambda t, Z: m.rhs(par * np.exp(1j * t), Z) * 1j * par * np.exp(1j * t)
            xi = lambda t: par * np.exp(1j * t)
        else:
            fun = lambda t, Z: m.rhs(t, Z)
            xi = lambda t: t
        sol = solve_ivp(fun, (a, b), Y, method="DOP853", rtol=TOL_INT, atol=1e-16, t_eval=tt)
        for t, Z in zip(sol.t, sol.y.T):
            Q, dQ = lat.Q_dQ(xi(t), Z)
            pts.append((abs(Q / dQ) / r1, abs(Q)))
        Y = sol.y[:, -1]
    med = np.median([p[1] for p in pts])
    c = [p[0] for p in pts if p[1] > 0.3 * med]
    return float(min(c)) if c else 9.9


if __name__ == "__main__" and pos[0] == "rows":
    # rows RECFILE OUT.csv TAG K [K ...]   (the generic bulge contour, or --spec=beta1,Rb,beta2)
    sp = GSPEC
    if "spec" in opt:
        b1, rb, b2 = map(float, opt["spec"].split(","))
        sp = [("start", 0.7), ("arc", 0.7, b1), ("ray", rb), ("arc", rb, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]
    rows_run(pos[1], [int(k) for k in pos[4:]], sp, pos[2], pos[3])


# ---------------- the clearance as a moved-contour test
def shifted_specs(spec, d):
    """the contour moved by d (over r1; angles by d rad) one piece at a time, to either side: the arc at the start radius, the first leg,
    the outer arc, the second leg, and the end arc (an arc at radius 1 +- d, then out or in along the real axis to 1)"""
    (_, r0), (_a1, ra, b1), (_r1, rb), (_a2, rb2, b2) = spec[0], spec[1], spec[2], spec[3]
    out = []
    for sgn in (+1, -1):
        e = sgn * d
        out.append(("start+arc%+.3f" % e, [("start", r0 + e), ("arc", r0 + e, b1), ("ray", rb), ("arc", rb, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]))
        out.append(("leg1%+.3f" % e, [("start", r0), ("arc", r0, b1 + e), ("ray", rb), ("arc", rb, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]))
        out.append(("outer%+.3f" % e, [("start", r0), ("arc", r0, b1), ("ray", rb + e), ("arc", rb + e, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]))
        out.append(("leg2%+.3f" % e, [("start", r0), ("arc", r0, b1), ("ray", rb), ("arc", rb, b2 + e), ("ray", 1.0), ("arc", 1.0, 0.0)]))
        out.append(("end%+.3f" % e, [("start", r0), ("arc", r0, b1), ("ray", rb), ("arc", rb, b2), ("ray", 1.0 + e), ("arc", 1.0 + e, 0.0), ("ray", 1.0)]))
    return out


def shift_test(recfile, ks, spec, d, out_csv, tag, bar=1e-7):
    """at records ks: the Newton step of the contour and of each piece moved by d, from the record's root (small for all: no pole
    within d of the contour on either side of any piece, and every moved contour has the same root)"""
    from complex_amp_jac import records
    recs = [q for q in records(recfile) if q.get("stage") != "fail"]
    with open(out_csv, "a") as fo:
        for k in ks:
            q = recs[k]
            x = complex(*q["x"])
            base = class_check(q, spec)
            bad = []
            for name, sp in shifted_specs(spec, d):
                st = class_check(q, sp)
                if not st < bar:
                    bad.append((name, st))
            print(f"{tag} k {k} arg {np.angle(x):+.4f}: contour step {base:.1e}; shifted by {d}: {'all pieces agree to ' + format(bar, '.0e') if not bad else 'moved across a pole at ' + str([(n, f'{v:.1e}') for n, v in bad])}",
                  flush=True)
            fo.write(f"{tag},{k},{np.angle(x)},{abs(x)},{d},{base},{len(bad)},{';'.join(n for n, _ in bad)}\n")
            fo.flush()
    return not bad


if __name__ == "__main__" and pos[0] == "shift":
    # shift RECFILE OUT.csv TAG D K [K ...] [--spec=b1,Rb,b2]
    sp = GSPEC
    if "spec" in opt:
        b1, rb, b2 = map(float, opt["spec"].split(","))
        sp = [("start", 0.7), ("arc", 0.7, b1), ("ray", rb), ("arc", rb, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]
    if "through" in MUT:                      # the control: the outer arc on the pole of the stall
        sp = [sp[0], sp[1], ("ray", 1.0), ("arc", 1.0, sp[3][2])] + sp[4:]
    ok = shift_test(pos[1], [int(k) for k in pos[5:]], sp, float(pos[4]), pos[2], pos[3])
    sys.exit(0 if ok else 1)


if __name__ == "__main__" and pos[0] == "walkc":
    r1_ = 0.2
    tr = [complex(a) * r1_ for a in opt["track"].split(";")] if "track" in opt else None       # poles over r1, as 're+imj;...'
    sp = None
    if "spec" in opt:
        b1, rb, b2 = map(float, opt["spec"].split(","))
        sp = [("start", 0.7), ("arc", 0.7, b1), ("ray", rb), ("arc", rb, b2), ("ray", 1.0), ("arc", 1.0, 0.0)]
    walk_c(pos[1], int(pos[2]), pos[3], float(pos[4]), f=float(opt.get("f", 0.7)), beta0=float(opt.get("beta", -0.1)), tmax=float(opt.get("tmax", 3000)),
           dxmax=float(opt.get("dxmax", 0.12)), tracked0=tr, spec=sp)
