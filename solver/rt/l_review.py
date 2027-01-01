"""A second enclosure of L for two groups of the existence proof of solution 2 at D = 4, in ball arithmetic, with none of the code of
l_cert.py, cone_tail.py or cone_ball.py (notes/SECOND_EXISTENCE_L_review.md). The inputs are the stored profiles of the 23 coefficient
functions (prof_a..e.npz of I1326-exist2), the float profile of 1/chi (ichi_float.npy of I1326-lcert-dh370) and, for `lower` and `chain`,
the float orbit s2_n80_h3.npz of I1326-exist2.

    l_review.py run   --exist2 DIR --ichi FILE --group 261 [--n 2000] [--per 80] [--out FILE.json] [--mutate=smallell|sign|sign2]
    l_review.py lower --orbit FILE.npz --group 261 [--starts 10] [--out FILE.json]
    l_review.py sets  --exist2 DIR --orbit FILE.npz --parts 0,100,270,522 [--mutate=prof99]
    l_review.py ball  --exist2 DIR --ichi FILE --orbit FILE.npz --group 261 --save rec.npz [--amp 1e4] [--mutate=coefscale]
    l_review.py chain --exist2 DIR --ichi FILE --orbit FILE.npz --group 261 [--mutate=sign|sign2|drop]
    l_review.py conv  --logs DIR --theirs DIR --group 261 [--per 80]
    l_review.py round --exist2 DIR --ichi FILE --group 261 [--per 80] [--every 40] [--mutate=half]

`run` carries a profile P(xi) = sup of |data| over xi E, on N uniform nodes that move with the transport (a node keeps its value and
goes from x to (x - a) / (phi - a), a = (1 - e^-h) g1(eta*), phi the least number with the image of E_(eta_k+1) under w = 1 + e^-h (z - 1)
inside phi E_(eta_k): one quadratic on the boundary, at 200 bits). By convexity of the gauge the read point of xi is at most a + (phi - a) xi.
The step is the second order step of the note with the 14 links of B-bar written from the tangent map of EXISTENCE_CONE section 5.1 and
Volterra integrals solved cell by cell with the upper end of the cell for the integrand and for the coefficient shell. A first flow with
the orbit's coefficient profiles records the differences of the cone functions of each step's enclosure (rec, at the 40 shells). A second
flow raises the coefficient profiles by 2 rec and requires its differences below 2 rec at every step, shell and function. L is the largest
profile of the second flow over rho. A failed ellipse check, a negative Volterra source or a difference not below 2 rec exits 1. The
1/chi profile is taken as given.

`lower` is a lower bound (a floating point value, not an enclosure): the linearized flow of the group as a matrix on Chebyshev
coefficients, and a p-norm ascent (p = 4 to 256, L-BFGS) over complex pairs of the ratio of the sup of the output on 1440 boundary points
of E_eta_m to the sup of the input on E_eta*. It uses cone_core.py for the flow, so it shares the equations with the proof's code.

`sets` compares the stored coefficient profiles with the float orbit's functions on the dilated ellipses E_eta, eta from 0.215 to 0.23.
`ball` (after `run --save`) compares B-bar with the raised coefficients with the true derivative at states x0 + delta, delta inside the
profile of the second run times amp, where the chain below is the one of `run`.

`chain` compares B-bar at the 200 shells with the true profile of DN v (DN of cone_core.py at the start state of the group, v a random pair
of degree 6) and requires B-bar not below it.

`round` is the one command that imports l_cert.py and cone_tail.py: it runs their B-bar and chain on float64 and on np.longdouble along the
steps of a group and requires the largest relative difference below (UP - 1) / 10 (mutation half: the longdouble side gets float32 inputs).

Mutations (each must exit 1): smallell (the ellipse does not grow between the two ends of a step; the sampled inclusion check fires), sign
(the sign of the g term of the link of dch), sign2 (the sign of the 2 chi dM term of the output for W), drop (the 2 sPsi dPsi term of the source of dch is dropped), prof99 (`sets`: the stored profiles times 0.99), coefscale (`ball`: the coefficient
profiles divided by 20)."""
import argparse
import json
import os
import sys
import time

import numpy as np
from flint import arb, ctx

SC, H = arb(2) / 5, arb(13) / 20
ETA_S, ETA_A = arb(43) / 200, arb(11) / 50
DM = {280: arb(6637) / 10 ** 7}
RHO = arb(1) / 10 ** 7
NAMES = ("Psi", "sPsi", "ch", "c", "c1", "skap", "kap", "chi", "beta", "sbeta", "Z", "sZ", "M", "sM", "bh", "bp", "cp", "q2P", "sWc",
         "bPcZ", "PboX", "P2oX", "P2boX2")
MUT = None


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def up(x):
    return x.upper()


def cosh_ellipse(eta):
    return SC + H * eta.cosh()


mul = lambda a, b: [x * y for x, y in zip(a, b)]
add = lambda a, b: [x + y for x, y in zip(a, b)]
sc = lambda a, k: [k * x for x in a]
nxt = lambda v: v[1:] + v[-1:]


class Grid:
    """The nodes of one step, at the positions the values have at its end, with the weights of the operators."""

    def __init__(self, y, sbar):
        self.n = len(y)
        X = self.X = y
        x1 = [arb(0)] + X[:-1]
        self.w = [[(xj ** (p + 1) - xi ** (p + 1)) / (p + 1) for xj, xi in zip(X, x1)] for p in range(3)]
        self.pre = [[1 / xj ** (p + 1) for xj in X] for p in range(3)]
        self.sbx = [sbar * xj for xj in X]
        self.sbar = sbar
        self.kidx = []
        for xj in X:
            k = max(1, min(40, int(float(xj.upper()) * 40)))
            while k < 40 and arb(k) / 40 < xj:
                k += 1
            while k > 1 and not arb(k - 1) / 40 < xj:
                k -= 1
            self.kidx.append(k - 1)

    def A(self, p, f):
        out, S, m = [], arb(0), arb(0)
        for wj, pj, fj in zip(self.w[p], self.pre[p], f):
            S = S + wj * fj
            v = up(pj * S)
            if v > m:
                m = v
            out.append(m)
        return out

    def V(self, p, f, g):
        """The least nondecreasing bound y with y_j <= pre_j sum_(i<=j) w_i (f_i + g_i y_i)."""
        out, S, m = [], arb(0), arb(0)
        for wj, pj, fj, gj in zip(self.w[p], self.pre[p], f, g):
            if not (fj >= 0 and gj >= 0):
                fail("a Volterra link has a negative source or coefficient")
            a = pj * wj * gj
            if not a < arb(1) / 2:
                fail("a cell is too wide for the Volterra bound")
            v = pj * (S + wj * fj + wj * gj * m)
            if not v <= m:
                m = max(m, up(pj * (S + wj * fj) / (1 - a)), key=lambda z: float(z.upper()))
                m = up(m)
            out.append(m)
            S = S + wj * (fj + gj * m)
        return out

    def I(self, f):
        out, S = [], arb(0)
        for wj, fj in zip(self.w[0], f):
            S = S + wj * fj
            out.append(up(self.sbar * S))
        return out

    def chain(self, c, q, W):
        A, V = self.A, self.V
        r = {}
        r["dPsi"] = dPsi = A(1, q)
        sg = -1 if MUT == "sign" else 1
        r["dch"] = dch = V(1, add(mul(c["c1"], W), sc(mul(c["sPsi"], dPsi), 0 if MUT == "drop" else 2)), sc(c["skap"], sg))
        t = add(W, sc(dch, 2))
        r["dchi"] = dchi = mul(c["chi"], self.I(t))
        r["db"] = db = V(0, add(dchi, sc(mul(c["sbeta"], dch), 2)), sc(c["c"], 2))
        r["y"] = y = add(add(mul(c["Psi"], db), mul(c["beta"], dPsi)), mul(c["sZ"], dch))
        r["dZ"] = dZ = V(0, y, c["c"])
        dF = add(add(sc(mul(c["PboX"], dPsi), 2), mul(c["P2oX"], db)), mul(c["P2boX2"], dchi))
        r["dM"] = dM = V(2, add(dF, mul(c["sM"], dch)), c["c"])
        r["dchih"] = dchih = A(0, add(mul(c["kap"], dchi), mul(c["chi"], t)))
        two = add(sc(mul(c["ch"], db), 2), sc(mul(c["beta"], dch), 2))
        r["dbh"] = dbh = A(1, add(dchih, two))
        r["dbp"] = dbp = add(add(dchih, dbh), two)
        r["dcp"] = dcp = add(add(mul(c["c1"], add(W, dch)), mul(c["sWc"], dch)), sc(mul(c["sPsi"], dPsi), 2))
        nq = mul(c["Psi"], dbp)
        for f in (mul(c["bp"], dPsi), mul(c["q2P"], dbh), mul(c["bh"], add(q, sc(dPsi, 2))), mul(c["Z"], dcp), mul(c["cp"], dZ),
                  mul(c["ch"], add(y, mul(c["c1"], dZ))), mul(c["bPcZ"], dch)):
            nq = add(nq, f)
        nw = add(add(sc(mul(c["Psi"], dZ), 2), sc(mul(c["Z"], dPsi), 2)), add(sc(mul(c["M"], dchi), 2), sc(mul(c["chi"], dM), -2 if MUT == "sign2" else 2)))
        r["nq"], r["nw"] = nq, nw
        return r

    def diffs(self, c, q, W, r):
        """The differences of the cone functions of the data (q, W): one entry per function of the 23 that has its own link."""
        sbx = self.sbx
        dch, dPsi, db, dZ = r["dch"], r["dPsi"], r["db"], r["dZ"]
        dc = mul(sbx, dch)
        kp = add(W, sc(dch, 2))
        return dict(Psi=dPsi, sPsi=mul(sbx, dPsi), ch=dch, c=dc, c1=dc, kap=kp, skap=mul(sbx, kp), chi=r["dchi"], beta=db,
                    sbeta=mul(sbx, db), Z=dZ, sZ=mul(sbx, dZ), M=r["dM"], sM=mul(sbx, r["dM"]), bh=r["dbh"], bp=r["dbp"], cp=r["dcp"],
                    q2P=add(q, sc(dPsi, 2)), sWc=mul(sbx, add(W, dch)),
                    bPcZ=add(add(mul(c["beta"], dPsi), mul(c["Psi"], db)), add(mul(c["c1"], dZ), mul(c["Z"], dc))), q=q, W=W)


def shells(X, v):
    """v at the first node on or above each of the 40 shells xi = k / 40 (the profile is nondecreasing)."""
    out, j = [], 0
    for k in range(1, 41):
        while j < len(X) - 1 and X[j] < arb(k) / 40:
            j += 1
        out.append(v[j])
    return out


def raised(C, rec, ic, f=2):
    """Coefficient profiles of x-bar + y when the differences of the functions are below f rec: the profile plus f rec, and for the three
    functions with 1/chi, plus the increment of a product of the factors, where 1/|chi + e| <= ic + 2 ic^2 e while ic e < 1/2."""
    out = {k: [x + f * d for x, d in zip(C[k], rec[k])] for k in NAMES if k in rec}
    a, b, e = sc(rec["Psi"], f), sc(rec["beta"], f), sc(rec["chi"], f)
    if not all(i * x < arb(1) / 2 for i, x in zip(ic, e)):
        fail("the inflation of 1/chi: 2 rec dchi sup|1/chi| is not below 1/2")
    di = [2 * i * i * x for i, x in zip(ic, e)]
    P, bn, i2 = C["Psi"], C["beta"], add(ic, di)
    out["PboX"] = [x + ((aa * (bb + bx)) + P_ * bx) * ii + P_ * bb * d for x, aa, bb, bx, P_, ii, d in zip(C["PboX"], a, bn, b, P, i2, di)]
    out["P2oX"] = [x + (2 * P_ * aa + aa * aa) * ii + P_ * P_ * d for x, aa, P_, ii, d in zip(C["P2oX"], a, P, i2, di)]
    out["P2boX2"] = [x + (2 * P_ * aa + aa * aa) * (bb + bx) * ii * ii + P_ * P_ * bx * ii * ii + P_ * P_ * bb * (2 * i * d + d * d)
                     for x, aa, bb, bx, P_, ii, d, i in zip(C["P2boX2"], a, bn, b, P, i2, di, ic)]
    return {k: [up(v) for v in vs] for k, vs in out.items()}


def image_in(e0, e1, lam, phi, same=False):
    """True when the image 1 + lam (z - 1) of every point z of the filled ellipse E_e1 lies in phi E_e0 (dilation about 0), at 200 bits.
    The boundary z = SC + H (cosh e1 cos th + i sinh e1 sin th) has image coordinates affine in x = cos th and y^2 = 1 - x^2, so the
    inside test is one quadratic f(x) <= 0 on [-1, 1]; the image of a convex set is convex, so the boundary decides."""
    p = ctx.prec
    ctx.prec = 200
    try:
        A, B = H * arb(e0).cosh(), H * arb(e0).sinh()
        A1, B1 = H * arb(e1).cosh(), H * arb(e1).sinh()
        phi = arb(phi)
        d = 1 - lam + lam * SC - phi * SC
        qa = arb(0) if same else lam * lam * (A1 * A1 / (A * A) - B1 * B1 / (B * B))
        qb = d * lam * A1 / (A * A)
        qc = d * d / (A * A) + lam * lam * B1 * B1 / (B * B) - phi * phi
        vals = [qa + 2 * qb + qc, qa - 2 * qb + qc]
        if qa < 0:
            if not abs(qb / qa) >= 1:
                vals.append(qc - qb * qb / qa)
        elif not qa >= 0:
            return False
        return all(v < 0 for v in vals)
    finally:
        ctx.prec = p


def least_phi(e0, e1, lam, same=False):
    """The least phi (to 1e-15, rounded up) with image_in(e0, e1, lam, phi)."""
    lo, hi = arb(8) / 10, arb(12) / 10
    if not image_in(e0, e1, lam, hi, same):
        fail("the transported ellipse is not inside 1.2 times the ellipse")
    for _ in range(50):
        mid = (lo + hi) / 2
        if image_in(e0, e1, lam, mid, same):
            hi = mid
        else:
            lo = mid
    return hi.upper()


def gauge_point(eta, x, y):
    A, B = H * eta.cosh(), H * eta.sinh()
    Q, b = x * x / (A * A) + y * y / (B * B), x * SC / (A * A)
    return (1 / ((b + (b * b + Q * (1 - SC * SC / (A * A))).sqrt()) / Q)).upper()


def inclusion(e_base, e1, lam, a, phi, xis=(1, 0.5, 0.1), M=400):
    """Direct check at M points of the boundary: the image 1 + lam (xi z - 1) of xi E_e1 under the transport lies in the set of gauge
    a + (phi - a) xi of E_e_base (the points are sampled; the run's rigorous bound is the mean value bound)."""
    bad = 0
    worst = arb(-1)
    for xi in xis:
        xi = arb(xi)
        for k in range(M + 1):
            th = arb(k) * arb.pi() / M
            zx, zy = SC + H * e1.cosh() * th.cos(), H * e1.sinh() * th.sin()
            px, py = 1 + lam * (xi * zx - 1), lam * xi * zy
            r = gauge_point(e_base, px, py) - (a + (phi - a) * xi)
            if r > worst:
                worst = r
            if not r <= 0:
                bad += 1
    return bad, worst


def coef_nodes(C, kidx):
    return {k: [C[k][i] for i in kidx] for k in C}


class Run:
    """The profile flow of one group on the nodes of its own transport, with the links of B-bar and the tube of Hernanz Lemma 21."""

    def __init__(self, exist2, ichi, group, N, per, dm=DM[280], groups=280):
        d = [np.load(os.path.join(exist2, f"prof_{c}.npz")) for c in "abcde"]
        self.names = [str(x) for x in d[0]["names"]]
        assert sorted(self.names) == sorted(NAMES), self.names
        self.prof = np.concatenate([x["prof"] for x in d])
        assert self.prof.shape == (560, 23, 40)
        self.T = float(d[0]["T"])
        self.ich = np.load(ichi)
        self.group, self.N, self.per, self.m = group, N, per, 560 // groups
        self.parts = range(group * self.m, (group + 1) * self.m)
        self.nstep = self.m * per
        self.h = arb(repr(self.T)) / 560 / per
        self.dm = dm
        self.eta_m = ETA_S + dm
        self.g1 = (1 / (SC + H * ETA_S.cosh())).upper()
        self.sbar = (SC + H * self.eta_m.cosh()).upper()
        self.lam = (-self.h).exp()
        self.delta = dm / self.nstep
        self.phi = [least_phi(ETA_S + self.delta * k, ETA_S + self.delta * (k + (MUT != "smallell")), self.lam, MUT == "smallell")
                    for k in range(self.nstep)]

    def coeffs(self, part, rec=None):
        infl = 1 + arb(1) / 10 ** 6
        C = {nm: [(arb(float(v)) * infl).upper() for v in self.prof[part, i]] for i, nm in enumerate(self.names)}
        ic = [(arb(float(v)) * arb(11) / 10 * infl).upper() for v in self.ich[part]]
        return C, ic

    def track(self, xs, P):
        grid = np.arange(1, 201) / 200
        x = np.array([float(t.upper()) for t in xs])
        v = np.array([float(max(a, b).upper()) for a, b in zip(*P)])
        idx = np.minimum(np.searchsorted(x, grid - 1e-12), len(x) - 1)
        self.pmax = np.maximum(self.pmax, v[idx])

    def run(self, rho, recs=None, verbose=False):
        ctx.prec = 80
        self.pmax = np.zeros(200)
        h, lam = self.h, (-self.h).exp()
        a = ((1 - lam) * self.g1).upper()
        if not all(p < 1 for p in self.phi):
            fail(f"the ellipse grows too fast: the read point of xi = 1 is {float(max(self.phi)):.12f}, not below 1")
        alpha, beta = (h * lam).upper(), ((1 - lam) - h * lam).upper()
        UPF = 1 + arb(1) / 10 ** 12
        N = self.N
        xs = [arb(j) / N for j in range(1, N + 1)]
        P = [[arb(rho)] * N, [arb(rho)] * N]
        top, out, worst, n, cache = arb(rho), [], arb(0), 0, {}
        for part in self.parts:
            C0, ic0 = self.coeffs(part)
            for _ in range(self.per):
                if recs is None:
                    C, ic = C0, ic0
                else:
                    C, ic = raised(C0, recs[n], ic0), ic0
                r = self.step(xs, P, C, lam, a, self.phi[n], alpha, beta, UPF, h)
                xs, P, diff, ok = r
                if recs is None:
                    out.append(diff)
                else:
                    for k in diff:
                        for v, w in zip(diff[k], recs[n][k]):
                            if not w > 0:
                                fail(f"the recorded difference of {k} is not positive")
                            q = v / (2 * w)
                            if q > worst:
                                worst = q
                n += 1
                self.track(xs, P)
                t = max(P[0][-1], P[1][-1])
                if t > top:
                    top = t
        return top, out, worst

    def step(self, xs, P, C, lam, a, top_read, alpha, beta, UPF, h):
        sig = top_read - a
        ctx.prec = 80
        n = len(xs)
        ys = [((x - a) / sig).upper() for x in xs]
        j0 = next(j for j, y in enumerate(ys) if y > 0)
        j1 = next(j for j, x in enumerate(xs) if not x < top_read)
        surv = list(range(j0, j1))
        X = [max(xs[j], ys[j]).upper() for j in surv] + [arb(1)]
        ynew = [ys[j] for j in surv] + [arb(1)]
        Xs = X
        if not all(Xs[i] < Xs[i + 1] for i in range(len(Xs) - 1)):
            fail("nodes not increasing")
        if not all(xs[j + 1] - X[i] > 3 * h for i, j in enumerate(surv)):
            fail("a node moves farther than a third of the distance to the next node")
        kidx = []
        for x in X:
            k = max(0, min(39, int(float(x) * 40 - 1e-9)))
            while k < 39 and not x <= arb(k + 1) / 40:
                k += 1
            while k > 0 and x <= arb(k) / 40:
                k -= 1
            kidx.append(k)
        cn = coef_nodes(C, kidx)
        g = Grid(X, self.sbar)
        read = surv + [n - 1]
        Pt = [[P[c][min(j + 1, n - 1)] for j in surv] + [P[c][n - 1]] for c in range(2)]
        Pold = [[P[c][j] for j in surv] + [P[c][n - 1]] for c in range(2)]
        Q = [[(x * (1 + arb(1) / 1000)).upper() for x in Pt[c]] for c in range(2)]
        for it in range(60):
            rq = g.chain(cn, Q[0], Q[1])
            GQ = (rq["nq"], rq["nw"])
            need = [[((x + h * y) * UPF).upper() for x, y in zip(Pt[c], GQ[c])] for c in range(2)]
            if all(all(q >= nd for q, nd in zip(Q[c], need[c])) for c in range(2)):
                break
            Q = [[max(q, (nd * (1 + arb(1) / 1000)).upper(), key=lambda z: float(z.upper())) for q, nd in zip(Q[c], need[c])]
                 for c in range(2)]
        else:
            fail("no enclosure of a step after 60 trials")
        rp = g.chain(cn, Pt[0], Pt[1])
        GD = g.chain(cn, GQ[0], GQ[1])
        Pn = []
        for c, key in enumerate(("nq", "nw")):
            v = [((lam * po + alpha * gp + beta * gd) * UPF).upper() for po, gp, gd in zip(Pold[c], rp[key], GD[key])]
            m, o = arb(0), []
            for x in v:
                if x > m:
                    m = x
                o.append(m)
            Pn.append(o)
        d = g.diffs(cn, Q[0], Q[1], rq)
        dsh = {k: [(x * UPF).upper() for x in shells(X, v)] for k, v in d.items() if k not in ("q", "W")}
        return ynew, Pn, dsh, True


def cmd_run(a):
    ctx.prec = 80
    R = Run(a.exist2, a.ichi, a.group, a.n, a.per)
    a0 = (1 - R.lam) * R.g1
    print(f"group {a.group}: parts {R.parts.start}..{R.parts.stop - 1}, {R.nstep} steps of h {float(R.h):.6e}, N {a.n}, eta_m {float(R.eta_m):.7f}, "
          f"g1 {float(R.g1):.9f}, read point of xi = 1 at most {float(max(R.phi)):.12f}, slope - 1 at most {float(max((p - a0) / R.lam for p in R.phi) - 1):.3e}, "
          f"room {float(1 - max(R.phi)):.3e}")
    d = R.delta
    bad, worst = 0, arb(-1)
    for k in (0, R.nstep // 2, R.nstep - 1):
        e0, e1 = ETA_S + d * k, ETA_S + d * (k + 1)
        b, w = inclusion(e0, e1, R.lam, a0, R.phi[k])
        bad += b
        worst = max(worst, w, key=lambda z: float(z.upper()))
    print(f"inclusion of the transported set at 3 steps, 3 dilations, 401 boundary points: {bad} points outside, largest excess "
          f"{float(worst.upper()):.3e}")
    if bad:
        fail("the transported ellipse is not inside the set read")
    t0 = time.time()
    top1, recs, _ = R.run(RHO)
    print(f"run 1: top {float(top1 / RHO):.6e}, {time.time() - t0:.0f} s", flush=True)
    top2, _, worst = R.run(RHO, recs)
    if a.save:
        recmax = {k: np.array([max(float(r[k][i].upper()) for r in recs) for i in range(40)]) for k in recs[0]}
        np.savez(a.save, pmax=R.pmax, **{"rec_" + k: v for k, v in recmax.items()})
    L = float(top2.upper() / RHO)
    print(f"run 2: L {L:.6e}, largest r2 / 2 rec {float(worst.upper()):.6f}, {time.time() - t0:.0f} s")
    if a.out:
        json.dump(dict(group=a.group, n=a.n, per=a.per, L=L, L1=float(top1 / RHO), ratio=float(worst.upper()), mutate=MUT,
                       room=float(1 - max(R.phi)), secs=round(time.time() - t0)), open(a.out, "w"))
    if not worst < 1:
        fail("the differences of run 2 are not below twice those of run 1")
    if a.floor and L < a.floor:
        fail(f"L {L:.4e} is below the lower bound {a.floor:.4e}")
    print("PASS run")


def cheb_setup(C):
    n1 = C.n1
    u = (C.s - (C.sa + C.sb) / 2) / ((C.sb - C.sa) / 2)
    V = np.polynomial.chebyshev.chebvander(u, n1 - 1)
    return u, V, np.linalg.inv(V)


def group_state(orbit, group, h):
    from cone_core import Cone
    d = np.load(orbit)
    C = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
    T, X = float(d["T"]), d["X"]
    t0 = group * T / 280
    j = int(t0 / (T / X.shape[0]))
    x = C.flow(X[j], t0 - j * T / X.shape[0], 0.003)
    return C, x, T


def cmd_lower(a):
    from scipy.optimize import minimize
    C, x, T = group_state(a.orbit, a.group, a.h)
    xe, U = C.flow_tan(x, T / 280, a.h)
    u, V, Vi = cheb_setup(C)
    n1 = C.n1
    Uc = np.block([[Vi @ U[:n1, :n1] @ V, Vi @ U[:n1, n1:] @ V], [Vi @ U[n1:, :n1] @ V, Vi @ U[n1:, n1:] @ V]])
    th = np.linspace(0, 2 * np.pi, 1441)[:-1]
    m = np.arange(n1)
    eta_s, eta_m = float(ETA_S), float(ETA_S + DM[280])
    Tin = np.cosh(m[None, :] * (eta_s + 1j * th[:, None]))
    Tout = np.cosh(m[None, :] * (eta_m + 1j * th[:, None]))
    Z = np.zeros_like(Tin)
    Bin = np.block([[Tin, Z], [Z, Tin]])
    Bout = np.block([[Tout, Z], [Z, Tout]]) @ Uc
    wt = np.r_[np.cosh(m * eta_s), np.cosh(m * eta_s)]
    Bin, Bout = Bin / wt[None, :], Bout / wt[None, :]

    def ratio(z):
        return np.abs(Bout @ z).max() / np.abs(Bin @ z).max()

    def obj(r, p):
        z = r[:2 * n1] + 1j * r[2 * n1:]
        out = []
        for B, sgn in ((Bout, 1), (Bin, -1)):
            y = B @ z
            ay = np.abs(y)
            mx = ay.max()
            wv = (ay / mx) ** (p - 2)
            S = np.sum((ay / mx) ** p)
            f = np.log(mx) + np.log(S) / p
            uu = wv * np.conj(y) / (mx ** 2 * S)
            g = uu @ B
            out.append((sgn * f, sgn * np.r_[g.real, -g.imag]))
        return -(out[0][0] + out[1][0]), -(out[0][1] + out[1][1])

    rng = np.random.default_rng(a.seed)
    best, bz = 0.0, None
    # the l1 unit vectors (single modes) and random starts
    starts = [np.r_[np.eye(2 * n1)[k], np.zeros(2 * n1)] for k in range(0, 2 * n1, 7)]
    starts += [rng.standard_normal(4 * n1) for _ in range(a.starts)]
    sc_ = [ratio(r[:2 * n1] + 1j * r[2 * n1:]) for r in starts]
    for k in np.argsort(sc_)[::-1][:a.starts]:
        r = starts[k]
        for p in (4, 16, 64, 256):
            r = minimize(obj, r, args=(p,), jac=True, method="L-BFGS-B", options=dict(maxiter=400)).x
        z = r[:2 * n1] + 1j * r[2 * n1:]
        val = ratio(z)
        if val > best:
            best, bz = val, z
    single = max(sc_)
    print(f"group {a.group}: sup ratio |U v| on E_eta_m over |v| on E_eta* (pair max norm, n = {C.n} modes, 1440 boundary samples): "
          f"best single mode {single:.4e}, best after the p-norm ascent {best:.6e}")
    if a.out:
        json.dump(dict(group=a.group, h=a.h, n=C.n, single_mode=single, ascent=best, samples=len(th)), open(a.out, "w"))


def cmd_chain(a):
    ctx.prec = 80
    from cone_core import Cone
    C, x, T = group_state(a.orbit, a.group, a.h)
    part = a.group * 2
    n1 = C.n1
    u, V, Vi = cheb_setup(C)
    J = C.DN(x)[1]
    rng = np.random.default_rng(a.seed)
    d = rng.standard_normal((2, 7)) + 1j * rng.standard_normal((2, 7))
    d = d / (1 + np.arange(7))
    deg = np.polynomial.chebyshev.chebvander(u, 6)
    v = np.r_[deg @ d[0], deg @ d[1]]
    Jv = J @ v
    co = [Vi @ Jv[:n1], Vi @ Jv[n1:]]
    cin = [np.r_[d[0], np.zeros(n1 - 7)], np.r_[d[1], np.zeros(n1 - 7)]]
    sc_, h_ = float((C.sa + C.sb) / 2), float((C.sb - C.sa) / 2)
    eta_m = float(ETA_S + DM[280])
    xi = np.arange(1, 201) / 200
    th = np.linspace(0, np.pi, 721)
    edge = sc_ + h_ * np.cosh(eta_m + 1j * th)

    def prof(cf):
        z = (xi[:, None] * edge[None, :] - sc_) / h_
        return np.maximum.accumulate(np.abs(np.polynomial.chebyshev.chebval(z, cf)).max(axis=1))

    tq, tw = prof(co[0]), prof(co[1])
    pq, pw = prof(cin[0]), prof(cin[1])
    R = Run(a.exist2, a.ichi, a.group, 200, 1)
    Cf, ic = R.coeffs(part)
    X = [arb(float(t)) for t in xi]
    kidx = [max(0, int(np.ceil(t * 40 - 1e-9)) - 1) for t in xi]
    cn = coef_nodes(Cf, kidx)
    g = Grid(X, (SC + H * arb(eta_m).cosh()).upper())
    r = g.chain(cn, [arb(float(t)) for t in pq], [arb(float(t)) for t in pw])
    bq, bw = np.array([float(t.mid()) for t in r["nq"]]), np.array([float(t.mid()) for t in r["nw"]])
    rq, rw = bq / tq, bw / tw
    print(f"part {part}: B-bar over the true profile of DN v: q in [{rq.min():.4f}, {rq.max():.4f}], W in [{rw.min():.4f}, {rw.max():.4f}]")
    F = C.cone_funcs(x[:n1], x[n1:], jac=True)
    vv = np.r_[np.polynomial.chebyshev.chebvander(u, 6) @ d[0], np.polynomial.chebyshev.chebvander(u, 6) @ d[1]]
    lk = dict(dPsi="Psi", dch="chat", dchi="chi", db="beta", dZ="Z", dM="M")
    bad = []
    for name, fn in lk.items():
        tr = prof(Vi @ (F[fn].j @ vv))
        got = np.array([float(t.mid()) for t in r[name]])
        rr = got / np.maximum(tr, 1e-300)
        print(f"  link {name:5s} over the true profile of d{fn}: min {rr.min():.4f} at xi {xi[rr.argmin()]:.3f}, median {np.median(rr):.3f}")
        if rr.min() < 1 - 1e-9:
            bad.append(name)
    if bad:
        fail(f"the links {bad} lie below the true derivatives of their functions")
    if min(rq.min(), rw.min()) < 1 - 1e-9:
        fail("the chain lies below the true profile of the derivative at some xi")
    print("PASS chain")


def cmd_ball(a):
    """B-bar with the raised coefficients against the true derivative of the flow at states of the tube x0 + delta, |delta| below the
    profile of the second run."""
    ctx.prec = 80
    C, x, T = group_state(a.orbit, a.group, a.h)
    part = a.group * 2 + a.part_in_group
    t0 = part * T / 560
    if part != a.group * 2:
        xs_, _ = C.flow_tan(x, T / 560, a.h)
        x = xs_
    n1 = C.n1
    u, V, Vi = cheb_setup(C)
    sv = np.load(a.save)
    R = Run(a.exist2, a.ichi, a.group, 200, 1)
    C0, ic = R.coeffs(part)
    rec = {k[4:]: [arb(float(v)) for v in sv[k]] for k in sv.files if k.startswith("rec_")}
    Cr = raised(C0, rec, ic) if a.amp_raise else C0
    if MUT == "coefscale":
        Cr = {k: [x / 20 for x in v] for k, v in Cr.items()}
    Q = sv["pmax"]
    sc_, h_ = float((C.sa + C.sb) / 2), float((C.sb - C.sa) / 2)
    eta_m = float(ETA_S + DM[280])
    xi = np.arange(1, 201) / 200
    th = np.linspace(0, 2 * np.pi, 721)[:-1]
    edge = sc_ + h_ * np.cosh(eta_m + 1j * th)
    z = (xi[:, None] * edge[None, :] - sc_) / h_

    def prof(cf):
        return np.maximum.accumulate(np.abs(np.polynomial.chebyshev.chebval(z, cf)).max(axis=1))

    rng = np.random.default_rng(a.seed)
    deg = np.polynomial.chebyshev.chebvander(u, 8)
    Xg = [arb(float(t)) for t in xi]
    kidx = [max(0, int(np.ceil(t * 40 - 1e-9)) - 1) for t in xi]
    cn = coef_nodes(Cr, kidx)
    g = Grid(Xg, (SC + H * arb(eta_m).cosh()).upper())
    worst = np.inf
    for trial in range(a.trials):
        dco = [rng.standard_normal(9) / (1 + np.arange(9)) ** 2 for _ in range(2)]
        dco[0][0] += rng.standard_normal()
        dco[1][0] += rng.standard_normal()
        pd = [prof(c) for c in dco]
        sc0 = min((Q / np.maximum(np.maximum(pd[0], pd[1]), 1e-300)).min(), 1e300)
        dl = np.r_[deg @ dco[0], deg @ dco[1]] * sc0 * a.amp
        J = C.DN(x + dl)[1]
        d = rng.standard_normal((2, 7)) / (1 + np.arange(7))
        vv = np.r_[np.polynomial.chebyshev.chebvander(u, 6) @ d[0], np.polynomial.chebyshev.chebvander(u, 6) @ d[1]]
        Jv = J @ vv
        co = [Vi @ Jv[:n1], Vi @ Jv[n1:]]
        tq, tw = prof(co[0]), prof(co[1])
        pq, pw = prof(np.r_[d[0], np.zeros(n1 - 7)]), prof(np.r_[d[1], np.zeros(n1 - 7)])
        r = g.chain(cn, [arb(float(t)) for t in pq], [arb(float(t)) for t in pw])
        bq, bw = np.array([float(t.mid()) for t in r["nq"]]), np.array([float(t.mid()) for t in r["nw"]])
        worst = min(worst, (bq / tq).min(), (bw / tw).min())
        if a.verbose:
            print(f"  trial {trial}: q min {(bq / tq).min():.3f} at xi {xi[(bq / tq).argmin()]:.3f}, W min {(bw / tw).min():.3f} at "
                  f"xi {xi[(bw / tw).argmin()]:.3f}")
    print(f"part {part}, amp {a.amp:g} (delta is amp times the largest multiple of a random series inside the tube), raise {a.amp_raise}: "
          f"min over {a.trials} trials and 200 shells of B-bar / true profile of DN(x0 + delta) v = {worst:.4f}")
    if worst < 1:
        fail("B-bar with the raised coefficients lies below the true derivative at a state of the ball")
    print("PASS ball")


def boundary_profile(C, u_fun_vals, xi, eta, nth=361):
    """Sup over xi E_eta of |f| for f given by its values at the Lobatto nodes of C, at the shells xi (nondecreasing in xi by the maximum
    principle, so the value on the boundary of each dilated ellipse is the sup)."""
    n1 = C.n1
    u, V, Vi = cheb_setup(C)
    cf = Vi @ u_fun_vals
    sc_, h_ = float((C.sa + C.sb) / 2), float((C.sb - C.sa) / 2)
    th = np.linspace(0, 2 * np.pi, nth)[:-1]
    edge = sc_ + h_ * np.cosh(eta + 1j * th)
    z = (np.asarray(xi)[:, None] * edge[None, :] - sc_) / h_
    return np.abs(np.polynomial.chebyshev.chebval(z, cf)).max(axis=1)


def cmd_sets(a):
    """Compares the stored coefficient profiles with the functions of the float orbit on the dilated ellipses of several eta."""
    from cone_core import Cone
    d = np.load(a.orbit)
    C = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
    T, X = float(d["T"]), d["X"]
    pr = [np.load(os.path.join(a.exist2, f"prof_{c}.npz")) for c in "abcde"]
    names = [str(t) for t in pr[0]["names"]]
    prof = np.concatenate([t["prof"] for t in pr]) * (0.99 if MUT == "prof99" else 1.0)
    xi = 0.025 * np.arange(1, 41)
    etas = [float(ETA_S), float(ETA_S + DM[280]), 0.22, 0.222, 0.225, 0.23]
    fn = ("Psi", "c", "chi", "beta", "Z", "M")
    n1 = C.n1
    bad = 0
    print("part  eta      " + "  ".join(f"{f:>9}" for f in fn) + "   (min over shells and 5 times of stored / float sup)")
    for part in a.parts:
        t_lo = part * T / 560
        rows = {e: {f: np.inf for f in fn} for e in etas}
        for f in (0, 1, 2, 3, 4):
            t = t_lo + f * T / 560 / 4
            j = int(t / (T / X.shape[0]))
            x = C.flow(X[j], t - j * T / X.shape[0], 0.003)
            F = C.cone_funcs(x[:n1], x[n1:])
            for e in etas:
                for nm in fn:
                    v = F[nm].v
                    pf = boundary_profile(C, v, xi, e)
                    r = prof[part, names.index(nm)] / np.maximum(pf, 1e-300)
                    rows[e][nm] = min(rows[e][nm], r.min())
        for e in etas:
            print(f"{part:4d}  {e:.6f}  " + "  ".join(f"{rows[e][nm]:9.5f}" for nm in fn))
            if e <= 0.22 and min(rows[e].values()) < 1 - 1e-9:
                bad += 1
    if bad:
        fail("a stored profile is below the float orbit's function on an ellipse not larger than eta_a = 0.22")
    print("PASS sets")


def richardson(v):
    """The last three values of a sequence that halves its steps: the differences, their ratio and v[-1] minus the geometric tail."""
    d = [v[i] - v[i + 1] for i in range(len(v) - 1)]
    r = d[-2] / d[-1]
    return d, r, v[-1] - d[-1] / (r - 1)


def cmd_conv(a):
    """The values of L of the logs of `run` against N at fixed per, and the table of l_cert at per = 10, 20, 40, 80 (read as given);
    each continuum value is the last value minus the geometric tail of the last two differences (an extrapolation, not an enclosure)."""
    g = a.group
    mine = []
    for n in (1000, 2000, 4000, 8000):
        f = os.path.join(a.logs, f"g{g}_n{n}_p{a.per}.json")
        if os.path.exists(f):
            mine.append((n, json.load(open(f))["L"]))
    theirs = []
    for p in (10, 20, 40, 80):
        for line in open(os.path.join(a.theirs, f"l280_per{p}_table.csv")).read().split()[1:]:
            k, L, _ = line.split(",")
            if int(k) == g:
                theirs.append((p, float(L)))
    for name, rows, x in (("mine, N", mine, "N"), ("theirs, per", theirs, "per")):
        v = [L for _, L in rows]
        d, r, lim = richardson(v)
        print(f"group {g} {name}: " + " ".join(f"{x}={k} L={L:.1f}" for k, L in rows))
        print(f"   differences {' '.join(f'{q:.1f}' for q in d)}, last ratio {r:.3f}, continuum value {lim:.1f}")
        if name.startswith("mine"):
            m = lim
        else:
            t = lim
    print(f"continuum values, mine over theirs - 1: {m / t - 1:+.4f}")


def cmd_round(a):
    """Rounding of l_cert's B-bar and chain: the same code run on float64 and on np.longdouble (u 2048 times smaller) along the
    steps of a group; the largest relative difference must stay below RTOL, a tenth of UP - 1 of l_cert. Uses l_cert.py and
    cone_tail.py, so it is the one command here that shares their code (it tests their arithmetic, not their algebra)."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import l_cert as lc
    from cone_tail import UP
    RTOL = (UP - 1) / 10
    prof, xi, T = lc.load_cert(a.exist2)
    prof = prof * (1 + lc.INFL)
    per, g, m = a.per, a.group, 2
    h = T / prof.shape[0] / per * (1 + 1e-14)
    dl0, fac = lc.grid_for(h, lc.ETA_STAR)
    LD = np.longdouble
    if np.finfo(LD).nmant < 63:
        sys.exit("round needs an 80-bit np.longdouble (x86-64 Linux); here it is float64, so the comparison would be empty")
    Bf = lc.Links(prof, xi, lc.sbar_up())
    Bl = lc.Links(prof, xi.astype(LD), LD(lc.sbar_up()))
    nx = lambda Q: np.concatenate([Q[:, 1:], Q[:, -1:]], axis=1)
    em = np.exp(-h) * (1 + 1e-14)
    dl = dl0.copy()
    P = np.full((2, len(dl), 1), 1e-7)
    worst, rows = {}, []
    step = 0
    for p in range(g * m, (g + 1) * m):
        for k in range(per):
            Bf.grid(dl)
            Bf.at(p)
            b0 = Bf(nx(P))
            Q = (P + h * b0) * (1 + 1e-3)
            for _ in range(60):
                bQ = Bf(nx(Q))
                need = (P + h * bQ) * UP
                if (Q >= need).all():
                    break
                Q = np.maximum(Q, need * (1 + 1e-3))
            else:
                fail("no enclosure of a step after 60 trials")
            if k % a.every == 0:
                cv = (lambda v: np.asarray(v, dtype=LD)) if MUT != "half" else (lambda v: np.asarray(v, dtype=np.float32).astype(np.float64))
                Bl.prof = cv(prof)
                Bl.grid(cv(dl))
                Bl.at(p)
                Pl, Ql = cv(P), cv(Q)
                pairs = {"B(P)": (b0, Bl(nx(Pl))), "B(Q)": (bQ, Bl(nx(Ql)))}
                rf = lc.chain(Bf, Bf.c, nx(Q)[0], nx(Q)[1])
                rl = lc.chain(Bl, Bl.c, nx(Ql)[0], nx(Ql)[1])
                for key in lc.LINKS:
                    pairs[key] = (rf[key], rl[key])
                for key, (x, y) in pairs.items():
                    x, y = np.asarray(x, dtype=LD), np.asarray(y, dtype=LD)
                    ok = y > 0
                    r = float(np.abs(x[ok] / y[ok] - 1).max()) if ok.any() else 0.0
                    worst[key] = max(worst.get(key, 0.0), r)
                rows.append(step)
            Pn = np.maximum.accumulate((em * P + h * b0 + 0.5 * h * h * Bf(nx(bQ))) * UP, axis=1)
            P = Pn
            dl = dl * fac
            keep = dl < 1 - 1e-6
            dl, P = dl[keep], P[:, keep]
            step += 1
    print(f"group {g}, per {per}, {len(rows)} sampled steps of {step}, cells {len(dl0)} at the start, RTOL {RTOL:.1e} (UP - 1 = {UP - 1:.1e})")
    for key, r in worst.items():
        print(f"  {key:6s} largest |float64 / longdouble - 1| {r:.3e}")
    top = max(worst.values())
    print(f"largest {top:.3e}, {RTOL / max(top, 1e-300):.3g} times below RTOL")
    if top >= RTOL:
        fail(f"rounding of l_cert's links {top:.3e} is not below {RTOL:.1e}")
    print("PASS round")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "lower", "chain", "sets", "ball", "conv", "round"])
    ap.add_argument("--exist2")
    ap.add_argument("--ichi")
    ap.add_argument("--logs")
    ap.add_argument("--theirs")
    ap.add_argument("--orbit")
    ap.add_argument("--group", type=int, default=261)
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--per", type=int, default=80)
    ap.add_argument("--h", type=float, default=2.5e-4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--starts", type=int, default=6)
    ap.add_argument("--floor", type=float, default=0.0)
    ap.add_argument("--parts", type=lambda t: [int(q) for q in t.split(",")], default=[522])
    ap.add_argument("--save")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--amp", type=float, default=1.0)
    ap.add_argument("--trials", type=int, default=5)
    ap.add_argument("--part-in-group", dest="part_in_group", type=int, default=0)
    ap.add_argument("--amp-raise", dest="amp_raise", type=int, default=1)
    ap.add_argument("--out")
    ap.add_argument("--every", type=int, default=40)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    {"run": cmd_run, "lower": cmd_lower, "chain": cmd_chain, "sets": cmd_sets, "ball": cmd_ball, "conv": cmd_conv, "round": cmd_round}[a.cmd](a)


if __name__ == "__main__":
    main()
