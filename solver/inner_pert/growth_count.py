#!/usr/bin/env python3
"""Count of the complex growth rates of the D = infinity inner problem with M harmonics, by the argument principle.

A perturbation e^{lam tau} (profile harmonics |nu| <= M) of the solution at the selection rule's zero is regular when the
2N x 2N map S(lam) from its profile to its Stokes jumps is singular (N = (M + 1)/2; first_order_run.pert_matrix at real
lam). At complex lam the profile is a vector v over the harmonics nu = +-1, ..., +-M, and the lower lateral solution
follows from the upper one by reflection:

    S(lam) v = D+[v, lam] - R conj(D+[R conj v, conj lam]),   (R u)_nu = u_-nu,

so one lam costs two lateral solves. The rows are divided by the leading jump of a mode with s = i nu omega + lam, which is
analytic and has no zero for Re lam > -1, so it adds no winding. S(conj lam) = R conj(S(lam)) R: half a contour is enough.

--parity=odd (the default) takes profiles with the solution's odd harmonics, |nu| <= M; --parity=even the opposite parity,
even harmonics |nu| <= M + 1 (c's perturbation odd, up to M + 2). A shift of lam by i omega exchanges the two, so the strips
|Im lam| <= omega/2 of both hold every rate once, up to the truncation, which does not keep the shift.

det S = det S_HH det Sch: S_HH the harmonics above the lowest (nested elimination), Sch the Schur complement on nu = +-1 (or
nu = 0) from directions deflated at lam (first_order_hier.sch_lam's method). Each factor's winding is counted by itself.

The jump is read at one radius xi1, where it also has nodes in xi: det S then vanishes at a lam that is no rate, near
lam xi1 = 2.3-2.5 in the even class (14.8, 11.9, 10.0 at xi1 0.17, 0.2, 0.23, M = 1). A rate does not move with xi1 (`root` at
two xi1), and a box must end below 2/xi1.

    python3 growth_count.py check M                  S against first_order_hier.sch_lam at real lam, the exact rates 0 and 1,
                                                     and det S analytic at complex lam (Cauchy's mean value)
    python3 growth_count.py count M [--box=a,b,h]    zeros with a < Re lam < b, |Im lam| < h (h in units of omega)
    python3 growth_count.py root M re,im             the zero of det S from there (Muller's method)
    python3 growth_count.py table OUT.csv FILE.json [...]   the counts and roots of those --out files, one row each
        [--parity=odd|even] [--xi1=0.2] [--n=24] [--dmax=0.7] [--procs=1] [--plant=x,y] [--mutate=coarse|reflect]
        [--x=A,w/w0,...] [--rtol=1e-12] [--margin=12] [--out=FILE]

--plant multiplies a row by (lam - p)(lam - conj p)/(1 + |lam - p|^2): the count must rise by 2. --mutate=coarse takes 3
points a side with no refinement and must fail the count's own test, that every step of the argument is below --dmax;
--mutate=reflect leaves out the reflection of lam (conj lam -> lam) and must fail `check`.
"""
import csv
import json
import os
import sys
import time
from contextlib import nullcontext
from multiprocessing import Pool

import numpy as np
from scipy.special import loggamma

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import first_order_hier as H  # noqa: E402
import first_order_run as R  # noqa: E402
from first_order_jet import W0, Dir, Fh_from, JetModel, Kp  # noqa: E402


def zero_x(M):
    """the stored selection zero with M harmonics (data/first_order_hier_M*_xi0.2.json)"""
    with open(os.path.join(HERE, "data", f"first_order_hier_M{M}_xi0.2.json")) as fh:
        return json.load(fh)["x"]


class LinearJet(JetModel):
    """JetModel with the value and first-order components only: the same sums, as two matrix products"""

    def mul(self, a, b, space):
        Ta, Tb = a[0][self.TIDX] * self.TVAL, b[0][self.TIDX] * self.TVAL
        out = b @ Ta.T
        out[1:] += a[1:] @ Tb.T
        return out * space

    def wmul(self, a):
        return self.w * (self.imu * a)

    def even_class(self, M):
        """the perturbations of the opposite parity: D and S even, |nu| <= M + 1, and c odd, |nu| <= M + 2"""
        k = np.abs(self.k)
        fe, co = (k <= M + 1) & (k % 2 == 0), k % 2 == 1
        self.odd = np.array([self.odd] + [fe] * (self.nc - 1))
        self.even = np.array([self.even] + [co] * (self.nc - 1))

    def pack(self, D, S, C):
        if self.odd.ndim == 1:
            return super().pack(D, S, C)
        return np.concatenate([D.ravel(), S.ravel(), C.ravel()])

    def unpack(self, Y):
        if self.odd.ndim == 1:
            return super().unpack(Y)
        return tuple(Y.reshape(3, self.nc, -1))


class Growth:
    def __init__(self, x, M, xi1=0.2, rtol=1e-12, margin=12.0, mutate="", plant=None, parity="odd"):
        self.x, self.M, self.xi1, self.rtol, self.margin = list(x), M, xi1, rtol, margin
        self.mutate, self.plant = mutate, plant
        self.w = W0 * x[1]
        self.parity = parity
        # +1, -1, +3, -3, ... or 0, +2, -2, ...
        self.nus = [s * nu for nu in range(1, M + 1, 2) for s in (1, -1)] if parity == "odd" else \
            [0] + [s * nu for nu in range(2, M + 2, 2) for s in (1, -1)]
        self.nb = len(self.nus)
        self.out = 2 if parity == "odd" else 1                                # the outer block's size
        self.flip = [self.nus.index(-nu) for nu in self.nus]
        self.solves = 0
        L = M + 2
        self.L = L
        th = 2 * np.pi * np.arange(64) / 64
        # the demixing of first_order_jet.demix_matrix as a matrix over the odd harmonics, without its row factors
        Fh = Fh_from(x, M)
        kk = np.fft.fftfreq(64, 1 / 64)
        F2 = np.fft.fft(sum(v * np.exp(1j * mu * th) for mu, v in Fh.items()).real ** 2) / 64
        Pi = np.real(np.fft.ifft(np.where(kk != 0, F2 / (1j * kk + (kk == 0)), 0)) * 64) / self.w
        self.lsc = 1 / (2 * xi1 * xi1) - 2 * sum(abs(v) ** 2 for v in Fh.values()) * np.log(xi1)
        E = np.fft.fft(np.exp(-Pi)) / 64
        self.mix = np.array([[E[(nu - k) % 64] for k in self.nus] for nu in self.nus])

    def lateral(self, lams, vecs):
        """D+ (over self.nus) at xi1 of the perturbations (lam, profile vector v): one integration for all"""
        dirs = [Dir(f"pert{i}", lam=complex(lam)) for i, lam in enumerate(lams)]
        masks = [0] + [1 << i for i in range(len(lams))]
        data = {1 << i: (dict(zip(self.nus, v)), {}) for i, v in enumerate(vecs)}
        jm = LinearJet(self.M, self.w, Fh_from(self.x, self.M), dirs, masks, data)
        if self.parity == "even":
            jm.even_class(self.M)
            for i, v in enumerate(vecs):
                jm.d0[i + 1] = 2 * jm._harm(dict(zip(self.nus, v)))
        sd = np.sin(np.pi / 8)
        r0 = float(np.sqrt(sd / (2 * ((self.M + 1) * self.w * (5 * np.pi / 8) + self.margin))))
        jm.jumps((self.xi1,), r0=r0, rtol=self.rtol)
        self.solves += len(lams)
        D = jm.ends[self.xi1][0][1:]
        return D[:, [nu + self.L for nu in self.nus]]

    def scale(self, lam):
        """the rows' factors at lam: first_order_jet.demix_matrix's with s = i nu omega + lam in place of i nu omega"""
        s = 1j * np.array(self.nus) * self.w + lam
        lK = -(s + 0.5) * np.log(2) - loggamma((1 + s) / 2) - loggamma((2 + s) / 2)
        return np.exp(self.lsc + 2 * s * np.log(self.xi1) - np.log(2 * np.pi) - lK)

    def jumps(self, lams, Vs):
        """S(lam) V for each lam and its matrix V (columns: profile vectors over self.nus)"""
        ll, vv = [], []
        for lam, V in zip(lams, Vs):
            for c in V.T:
                ll += [lam, lam if self.mutate == "reflect" else np.conj(lam)]
                vv += [c, np.conj(c[self.flip])]
        D = self.lateral(ll, vv)
        out, i = [], 0
        for lam, V in zip(lams, Vs):
            cols = []
            for _ in range(V.shape[1]):
                J = D[i] - np.conj(D[i + 1][self.flip])
                cols.append(self.scale(lam) * (self.mix @ J))
                i += 2
            Y = np.array(cols).T
            if self.plant is not None:
                p = complex(*self.plant)
                Y = Y.copy()
                Y[0] *= (lam - p) * (lam - np.conj(p)) / (1 + abs(lam - p) ** 2)
            out.append(Y)
        return out

    def factors(self, lams, passes=5):
        """per lam: (det Sch, det S_HH, Sch, |r_H| of the deflated directions relative to the pass-1 rows)"""
        n, nb, o = len(lams), self.nb, self.out
        S = self.jumps(lams, [np.eye(nb, dtype=complex)] * n)
        if nb == o:
            return [(np.linalg.det(s), 1.0 + 0j, s, 0.0) for s in S]

        def nested(K):
            d, K = 1.0 + 0j, K.copy()
            while K.shape[0] > 2:
                B = K[-2:, -2:]
                d *= np.linalg.det(B)
                K = K[:-2, :-2] - K[:-2, -2:] @ np.linalg.solve(B, K[-2:, :-2])
            return d * np.linalg.det(K)
        HH = [s[o:, o:] for s in S]
        C = [-np.linalg.solve(h, s[o:, :o]) for h, s in zip(HH, S)]
        best = [None] * n
        for it in range(passes):
            Y = self.jumps(lams, [np.vstack([np.eye(o), c]) for c in C])
            last = max(b[3] for b in best) if it else np.inf
            for i in range(n):
                rH = np.abs(Y[i][o:]).max()
                dC = np.linalg.solve(HH[i], Y[i][o:])
                Sch = Y[i][:o] - S[i][:o, o:] @ dC
                if best[i] is None or rH < best[i][3]:
                    best[i] = (np.linalg.det(Sch), nested(HH[i]), Sch, rH)
                C[i] = C[i] - dC
            if max(np.abs(y[o:]).max() for y in Y) > 0.1 * last:
                break
        return best


def winding(g, pts, dmax, coarse=False, batch=6, pool=None):
    """the change of arg of each factor along the path pts (complex), points added until every step is below dmax"""
    val = {}

    def fill(zs):
        zs = [z for z in zs if z not in val]
        parts = [zs[i:i + batch] for i in range(0, len(zs), batch)]
        for part, fs in zip(parts, (pool.map if pool else map)(g.factors, parts)):
            for z, f in zip(part, fs):
                val[z] = (f[0], f[1], f[3])
    pts = list(pts)
    fill(pts)
    for level in range(12):
        new, worst = [pts[0]], 0.0
        for a, b in zip(pts, pts[1:]):
            st = max(abs(np.angle(val[b][k] / val[a][k])) for k in (0, 1))
            worst = max(worst, st)
            if st > dmax and not coarse:
                new.append((a + b) / 2)
            new.append(b)
        if len(new) == len(pts) or coarse:
            break
        fill(new)
        pts = new
    tot = [sum(np.angle(val[b][k] / val[a][k]) for a, b in zip(pts, pts[1:])) for k in (0, 1)]
    return tot, worst, pts, val


def muller(g, z, tol=1e-9, it_max=20, h=0.02):
    """the zero of det S near z: (lam, |last step|, |det S| there / at the start)"""
    f = lambda v: [a[0] * a[1] for a in g.factors(v)]
    zs = [z - h, z + 1j * h, z]
    fs = f(zs)
    f0 = max(abs(v) for v in fs)
    for _ in range(it_max):
        (a, b, c), (fa, fb, fc) = zs[-3:], (v / f0 for v in fs[-3:])
        d1, d2 = (fc - fb) / (c - b), (fb - fa) / (b - a)
        q2 = (d1 - d2) / (c - a)
        q1 = d1 + q2 * (c - b)
        r = np.sqrt(q1 * q1 - 4 * fc * q2)
        dz = -2 * fc / max(q1 + r, q1 - r, key=abs)
        dz *= min(1.0, 0.3 / max(abs(dz), 1e-300))
        zs.append(c + dz)
        fs += f([c + dz])
        if abs(dz) < tol or fs[-1] == 0:
            break
    return zs[-1], abs(dz), abs(fs[-1]) / f0


def opt(name, default=None):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


COLS = ("what M parity xi1 rtol re_lo re_hi im_max plant zeros zeros_Sch zeros_SHH points max_step lam_re lam_im last_step ok "
        "source").split()


def table(out, files):
    """one row per --out file: a count (its box and zeros) or a root (its lam)"""
    rows = []
    for f in files:
        with open(f) as fh:
            d = json.load(fh)
        r = dict(M=d["M"], parity=d["parity"], xi1=d["xi1"], ok=int(d["ok"]), source=os.path.basename(f))
        if "box" in d:
            r.update(what="count", rtol=d["rtol"], re_lo=d["box"][0], re_hi=d["box"][1], im_max=repr(d["box"][2]),
                     plant="" if not d["plant"] else "{}+-{}i".format(*d["plant"]), zeros=round(d["zeros"]),
                     zeros_Sch=round(d["zeros_Sch"]), zeros_SHH=round(d["zeros_SHH"]), points=d["points"],
                     max_step=f"{d['max_step']:.3f}")
        else:
            r.update(what="root", lam_re=f"{d['lam'][0]:.10f}", lam_im=f"{abs(d['lam'][1]):.10f}", last_step=f"{d['last_step']:.1e}")
        rows.append(r)
    rows.sort(key=lambda r: (r["what"], r["M"], r["parity"] == "even", r["xi1"], r.get("plant", ""), r["source"]))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, restval="", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")
    return 0


def main():
    if len(sys.argv) > 3 and sys.argv[1] == "table":
        return table(sys.argv[2], sys.argv[3:])
    if len(sys.argv) < 3 or sys.argv[1] not in ("check", "count", "root"):
        sys.exit(__doc__)
    cmd, M = sys.argv[1], int(sys.argv[2])
    x = [float(v) for v in opt("x").split(",")] if opt("x") else zero_x(M)
    xi1, mutate = float(opt("xi1", "0.2")), opt("mutate", "")
    plant = tuple(float(v) for v in opt("plant").split(",")) if opt("plant") else None
    g = Growth(x, M, xi1, mutate=mutate, plant=plant, margin=float(opt("margin", "12")), rtol=float(opt("rtol", "1e-12")),
               parity=opt("parity", "odd"))
    t0 = time.time()
    if cmd == "root":
        z, dz, r = muller(g, complex(*(float(v) for v in sys.argv[3].split(","))))
        print(f"M {M} xi1 {xi1} {g.parity}: lam {z.real:.10f} {z.imag:+.10f}i ({z.imag / g.w:+.6f} omega), last step {dz:.1e}, "
              f"|det S| {r:.1e} of its size at the start [{time.time() - t0:.0f} s]")
        if opt("out"):
            with open(opt("out"), "w") as fh:
                json.dump(dict(M=M, parity=g.parity, xi1=xi1, omega=g.w, lam=[z.real, z.imag], last_step=dz, det_ratio=r,
                               ok=bool(dz < 1e-6)), fh)
        return 0 if dz < 1e-6 else 1
    if cmd == "check":
        # sch_lam's real basis (sin, cos) to e^{+-i theta}, with its rows' |Kp| scaling, so compare det / |scales|
        bad = 0
        lams = [0.6, 2.5]
        T = np.array([[1 / 2j, 0.5], [-1 / 2j, 0.5]])
        for lam, f in zip(lams, g.factors(lams)):
            ref = H.sch_lam(x, M, xi1, lam)[0]
            rs = np.exp(g.lsc) / (2 * np.pi) * np.array(
                [np.exp(2j * nu * g.w * np.log(xi1)) / abs(Kp(1j * nu * g.w)) for nu in (1, -1)])
            Y = (rs / g.scale(lam)[:2])[:, None] * f[2] @ T
            got = np.array([Y[0].real, Y[0].imag])
            e = np.abs(got - ref).max() / np.abs(ref).max()
            bad += e > 1e-4
            print(f"lam {lam}: Sch against sch_lam, relative difference {e:.1e} ({'ok' if e <= 1e-4 else 'BAD'})", flush=True)
        lams = [0.0, 1.0, 0.5, 1.5, 0.5 + 0.5j]
        F = [f[0] for f in g.factors(lams)]
        ref = min(abs(v) for v in F[2:])
        print(f"|det Sch| at the exact rates {abs(F[0]):.3e}, {abs(F[1]):.3e}; between them at least {ref:.3e}")
        for lam, v in zip(lams[:2], F):
            e = abs(v) / ref
            bad += e > 1e-4
            print(f"lam {lam}: |det Sch| / its size between the exact rates {e:.1e} ({'ok' if e <= 1e-4 else 'BAD'})")
        # Cauchy's mean value: 8 points of a circle average to the centre's value, to the 8th Taylor term
        z, rad = 0.7 + 0.9j, 0.2
        v = [f[0] * f[1] for f in g.factors([z] + [z + rad * np.exp(2j * np.pi * k / 8) for k in range(8)])]
        e = abs(np.mean(v[1:]) / v[0] - 1)
        bad += e > 1e-4
        print(f"lam {z}: the mean of det S on a circle of radius {rad} is off its centre's value by {e:.1e} "
              f"({'ok' if e <= 1e-4 else 'BAD'})")
        print(f"check M {M} xi1 {xi1}: {'pass' if not bad else 'FAIL'} [{time.time() - t0:.0f} s]")
        return 1 if bad else 0
    a, b, h = (float(v) for v in opt("box", "-0.5,8,1").split(","))
    n = int(opt("n", "24"))
    if mutate == "coarse":
        n = 3
    H1 = h * g.w
    per = [n, max(3, n // 2), n]
    path = np.concatenate([b + 1j * np.linspace(0, H1, per[1]), np.linspace(b, a, per[0])[1:] + 1j * H1,
                           a + 1j * np.linspace(H1, 0, per[2])[1:]])
    dmax = float(opt("dmax", "0.7"))
    procs = int(opt("procs", "1"))
    with (Pool(procs) if procs > 1 else nullcontext()) as pool:
        tot, worst, pts, val = winding(g, path, dmax, coarse=mutate == "coarse", pool=pool)
    nz = [2 * t / (2 * np.pi) for t in tot]
    rH = max(v[2] for v in val.values())
    N = nz[0] + nz[1]
    if b * xi1 > 2.05:
        print(f"note: the box reaches Re lam {b} > 2/xi1 = {2 / xi1:.1f}, where the jump's nodes count as zeros")
    ok = worst <= dmax and all(abs(v - round(v)) < 1e-3 for v in nz)
    rec = dict(M=M, parity=g.parity, x=x, xi1=xi1, box=[a, b, H1], omega=g.w, rtol=g.rtol, margin=g.margin, zeros=N, zeros_Sch=nz[0], zeros_SHH=nz[1], points=len(pts),
               max_step=worst, dmax=dmax, max_rH=rH, solves=g.solves, plant=plant, mutate=mutate, ok=bool(ok),
               seconds=round(time.time() - t0, 1))
    print(f"M {M} xi1 {xi1} {g.parity}: {a} < Re lam < {b}, |Im lam| < {H1:.4f} ({h} omega): {N:+.6f} zeros (Sch {nz[0]:+.6f}, S_HH "
          f"{nz[1]:+.6f}); {len(pts)} points, largest step {worst:.2f} rad, deflated |r_H| <= {rH:.1e} "
          f"{'ok' if ok else 'NOT RESOLVED'} [{rec['seconds']} s]")
    if opt("out"):
        rec["path"] = [[z.real, z.imag, *(float(t) for v in val[z][:2] for t in (v.real, v.imag))] for z in map(complex, pts)]
        with open(opt("out"), "w") as fh:
            json.dump(rec, fh)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
