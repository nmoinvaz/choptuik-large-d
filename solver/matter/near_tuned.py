"""near_tuned.py: which echoing solution a collapse reaches when one parameter is tuned (#1331; notes/NEAR_SECOND.md 10).

    near_tuned.py data --state=SERIES.npz [--like=S.npz] [--K=512] --out=base.npz     (needs multidouble)
    near_tuned.py run --data=base.npz --p=P --out=run.npz [--pair=a|b] [--E=1e-3] [--zeros=16] [--no-regrid]     (needs numba)
                      [--mutate=two|stretch|shallow] [--bh=0.5] [--chunk=16] [--poke=1] [--at=T1,T2]
                      [--x0=1.15] [--speed=1.02] [--margin=8] [--fill]     (the end; scan and bisect take these too)
                      [--cap=S] [--until=T]   (a run stops itself after S seconds or at the clock time T)
                      [--cfl=0.3]     (the step over the fastest cell's crossing time)
    near_tuned.py bisect --data=base.npz --lo=P --hi=P --dir=OUT [--pair=a|b] [--E=1e-3] [--procs=11] [--tol=1e-14]
                         [--x0=1.15]
    near_tuned.py scan --data=base.npz --lo=P --hi=P --dir=OUT [--n=17] [--E=1e-3] [--procs=11]
    near_tuned.py scan --data=base.npz --like=DIR --dir=OUT   (every p of DIR's runs; or --ps=P1,P2,.. added to OUT)
    near_tuned.py mend --ref=R.npz --floor=F.npz TEST.npz ... [--mutate=shift]   (the bar for a mended end; runs
                      made with --at; exit 1 on a missed time)
    near_tuned.py ab --a=DIR [--b=DIR] [--mutate=ab]   (the conditions on the last two runs; exit 1 on a miss)
    near_tuned.py ends DIR --out=FILE.csv            (how each stored run of DIR ended, sorted by p)
    near_tuned.py relabel DIR ... [--mutate=bh]      (the stored runs labelled again; exit 1 if a label differs)
    near_tuned.py analyze DIR [OFF.npz ...]          (writes DIR/analysis.json; OFF: runs with p off p*)
    near_tuned.py table RAW [--out=data/near_tuned.csv]    (RAW: the raw folder with regrid/ and bis/)
    near_tuned.py check [--csv=data/near_tuned.csv] [--part=control|step]
                      [--mutate=two|stretch|off|label|target|race|shallow|second|rounding|step]
                      (exit 1 on a missed bar; --part=control leaves out solution 2's tuned runs and the test at step
                      0.15; --part=step is that test alone)
    near_tuned.py dist --s1=SERIES.npz --s2=SERIES.npz [--like=S.npz] run.npz ...        (needs multidouble, scipy)

The data are near_start.py's slice of a series state (j0 = 53, D = 12) with S (E g + p h) added to Pt, S the largest of
|X|, |Pt| on r <= 1 and g, h the two even bumps of a pair (BUMPS). The evolution is ell_collapse_dd.py's, double-double,
on the grid r = L sinh(x / L), x = i h, with L = 1 and h = 1/K at the start. The arrays end at r = 1.15 at first, and
that end moves inward at 1.02 times the run's own light speed, so that nothing enters through it. The scale is s = M0 / M,
M the largest of sqrt(X^2 + Pt^2) on r <= 4 s: each time it has fallen by 2 since the last change, L and h are halved
and the fields go onto the new grid by 8-point Lagrange interpolation in double-double (parity at r = 0).

The test. Only cells up to the end can end a run: 8 cells of margin lie beyond it, which the exact equations cannot
feel inside, and nothing they hold counts. A run is a black hole when 2m/r^(D-3) reaches 0.5 at a cell at least
32 cells inside the end (the last 16 follow the margin). It has dispersed when M, taken up to the end, is under 1/10 of
its largest, or when the end reaches the centre with no horizon. It has "no deep collapse" when it disperses, or when
the arrays halt (a non-finite value or a trapped surface) with the halt starting within 32 cells of the end or beyond and
under 0.5 everywhere 32 or more inside; where a halt starts is found by taking its last 16 steps again one at a time.
A shallow crossing, 0.5 reached only closer to the end than
32 cells, ends nothing: the run goes on. It is "undecided" when a halt starts 32 cells or more inside the end, or when a
run with a shallow crossing stops at the zero or scale limit, or when the clock stops: t gains under 1e-9 in 500 looks.
The step is set by every cell, the margin too, and a horizon forming there stops the clock of the whole run. The
bisection stops at such a run. Looks are taken every 16 steps. It also stops after --zeros
zeros of Pt(0), or when the scale has fallen to 1e-9 ("long"): the bisection stops at that too.

Threshold or race, judged on the runs farther than 1e-13 from p*, the bracket's and the scan's; labels closer than that
are at rounding level, are listed with their distances and decide nothing. A threshold has exactly one change of label
along p. And it takes the smallest scale on both sides to zero as p closes on p*, where a race between two finite times
keeps it finite: on each side the median scale of the ten runs closest to p* must be under a tenth of that of the ten
runs nearest 1e4 times farther from it. The scale is the one seen 32 or more cells inside the end (smin_deep).
--mutate=rounding lets the runs closer than 1e-13 decide too.
A full echo is one period, read from three zeros: 2 ln((z2 - z1) / (z3 - z2)) (half_period in the table); full_period is
the value from five zeros, which spans two.
Saved: Pt(0) at every step, its zeros, the fields just after each, and how it ended.
--mutate=two interpolates with 2 points; --mutate=stretch puts the fields on radii 1% off the ones it evolves on;
--mutate=shallow ends a run at a shallow crossing, as the test did before.
"""
import contextlib
import glob
import io
import json
import math
import os
import re
import sys
import time
from decimal import Decimal

os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
try:
    from numba import njit              # noqa: E402
    import ell_collapse_dd as ec        # noqa: E402
except ImportError:                     # data needs neither
    ec = None

    def njit(f):
        return f

D, J0, CUT, R_MAX = 12, 53, (1.2, 1.4), 1.5
FACTOR = 2.0            # the scale's fall that halves L and h
BH_MU, FALL = 0.5, 10.0
BH_DEPTH = 32           # the cells next to the end that may not decide a black hole (they follow the margin)
X0, SPEED, MARGIN, GHOSTS = 1.15, 1.02, 8, 2   # the end: from r = X0 at SPEED times the ingoing light, margin, ghosts
NPTS = 8
CHUNK = 16              # steps between looks at the run
S_FLOOR, T_MAX = 1e-9, 4.0
_PROFILE = {}


def even(x, c, w):
    return np.exp(-((x - c) / w) ** 2) + np.exp(-((x + c) / w) ** 2)


# the pairs (g, h) added to Pt, fixed before any run
BUMPS = {"a": (lambda x: even(x, 0.4, 0.15), lambda x: np.exp(-(x / 0.3) ** 2)),
         "b": (lambda x: (x / 0.35) ** 2 * np.exp(-(x / 0.35) ** 2), lambda x: even(x, 0.6, 0.2))}


def grid(L, h):
    n = int(math.floor(L / h * math.asinh(R_MAX / L)))
    return np.array([L * math.sinh(i * h / L) for i in range(n + 1)])


def slice_data(state, like, r):
    """(6, N): chi = 0, X and Pt of the state's slice on the radii r, as near_start.py data, and the field's size"""
    from multidouble import dd_add
    import near_start as ns
    truth = ns.SeriesProfile(state, like, 128)
    s = np.zeros((6, r.size))
    inside = r < CUT[1]
    rin = r[inside]
    fh, fl = truth(rin, [J0])
    ph, pl, mh, ml = fh[:, 0, 0], fl[:, 0, 0], fh[:, 1, 0], fl[:, 1, 0]
    nz = np.arange(1, rin.size)
    for sign, row in ((1.0, 2), (-1.0, 4)):
        h, l = dd_add(ph[nz], pl[nz], sign * mh[nz], sign * ml[nz])
        s[row, nz], s[row + 1, nz] = ns.dd_over(h, l, 2 * rin[nz])
    s[4, 0], s[5, 0] = truth.zh[J0], truth.zl[J0]
    for i in np.nonzero((r > CUT[0]) & inside)[0]:
        wh, wl = ns.window(float(r[i]), *CUT)
        for row in (2, 4):
            s[row, i], s[row + 1, i] = ns.dd_mul(s[row, i], s[row + 1, i], wh, wl)
    size = float(np.abs(s[[2, 4]][:, r <= 1.0]).max())
    return s, size


@njit
def interpolate(ro, so, rn, npts):
    """the fields so (6, len ro) at the radii rn, by npts-point Lagrange in r, reflected at 0 with X odd"""
    sn = np.zeros((6, rn.size))
    xs = np.zeros(npts)
    ks = np.zeros(npts, np.int64)
    for i in range(rn.size):
        x = rn[i]
        lo = np.searchsorted(ro, x) - npts // 2
        if lo + npts > ro.size:
            lo = ro.size - npts
        for a in range(npts):
            k = lo + a
            ks[a] = abs(k)
            xs[a] = ro[k] if k >= 0 else -ro[-k]
        h0 = h1 = h2 = l0 = l1 = l2 = 0.0
        for a in range(npts):
            wh, wl = 1.0, 0.0
            for b in range(npts):
                if b != a:
                    nh, nl = ec.two_sum(x, -xs[b])
                    dh, dl = ec.two_sum(xs[a], -xs[b])
                    qh, ql = ec.div(nh, nl, dh, dl)
                    wh, wl = ec.mul(wh, wl, qh, ql)
            k = ks[a]
            par = -1.0 if lo + a < 0 else 1.0
            h, l = ec.mul(wh, wl, so[0, k], so[1, k])
            h0, l0 = ec.add(h0, l0, h, l)
            h, l = ec.mul(wh, wl, par * so[2, k], par * so[3, k])
            h1, l1 = ec.add(h1, l1, h, l)
            h, l = ec.mul(wh, wl, so[4, k], so[5, k])
            h2, l2 = ec.add(h2, l2, h, l)
        sn[0, i], sn[1, i] = h0, l0
        sn[2, i], sn[3, i] = h1, l1
        sn[4, i], sn[5, i] = h2, l2
    sn[2, 0] = 0.0
    sn[3, 0] = 0.0
    return sn


class Engine:
    """ell_collapse_dd's stepper on the radii r; the arrays end margin cells beyond the end at the radius edge, which
    moves inward at speed times the run's own light speed. fill: after every step the margin's fields are not the
    evolved ones but the cubic through the last four cells up to the end"""

    def __init__(self, r, s, nd, edge, speed=SPEED, margin=MARGIN, fill=False, cfl=0.3):
        self.speed, self.margin, self.fill, self.cfl = speed, margin, fill, cfl
        arr, self.consts = ec.coeffs_from([Decimal(float(v)) for v in r], nd, 0.5)
        self.ar = np.ascontiguousarray(np.concatenate([arr["cX"], arr["cPp"], arr["cPm"], arr["sc"]]))
        self.grid = arr["r"], arr["h"], arr["p0"], arr["rp0"], arr["qc"]
        self.n_hl = ec.dd(nd)
        self.r, self.s, self.edge = r, np.ascontiguousarray(s), edge
        N = r.size
        self.n = min(N, int(np.searchsorted(r, edge, side="right")) + margin)
        a, b, alpha, lnal = (np.zeros((2, N)) for _ in range(4))
        a[0] = b[0] = alpha[0] = 1.0
        self.mu = np.zeros(N)
        self.metric = (a, b, alpha, self.mu, lnal, np.zeros((10, N)))
        self.work = (np.zeros((2, N)), np.zeros((2, N))) + tuple(np.zeros_like(self.s) for _ in range(5))
        ec._solve_inside(self.s[:, :self.n], *self.metric, *self.grid, self.n - 1)

    def keep(self):
        a, b, alpha, mu, lnal = self.metric[:5]
        return self.n, self.edge, [v[..., :self.n].copy() for v in (self.s, a, b, alpha, mu, lnal)]

    def first_bad(self, kept, th, tl, steps):
        """the chunk that started at the kept state, taken again one step at a time, to its first non-finite value or
        trapped surface: (the number of cells by which that cell lies inside the end, its radius over the end's);
        negative: in the margin. None, None if neither appears"""
        self.n, self.edge = kept[0], kept[1]
        for v, w in zip((self.s,) + self.metric[:5], kept[2]):
            v[..., :self.n] = w
        for _ in range(steps + 1):
            edge = self.edge
            th, tl, _rows, status = self.advance(th, tl, 1)
            if not 0 <= self.edge <= edge:              # the blow-up took the end with it
                self.edge = edge
            bad = np.nonzero(~np.isfinite(self.s[:, :self.n]).all(axis=0))[0]
            if status == 1:
                bad = np.nonzero(self.mu[:self.n] >= 0.999999)[0]
            if bad.size:
                return self.inside() - 1 - int(bad[0]), float(self.r[bad[0]]) / self.edge
        return None, None

    def inside(self):
        """the number of cells up to the end; the rest are the margin"""
        return int(np.searchsorted(self.r[:self.n], self.edge, side="right"))

    def advance(self, th, tl, chunk, stop=1e30):
        """up to chunk steps from t = th + tl towards t = stop: t, the rows (t hi, lo, Pt(0) hi, lo, ...), the status
        (0 stop reached, 1 trapped inside the end, 3 not finite, 4 the end is at the centre)"""
        rec = np.zeros((chunk, 8))
        m, status = 0, 2
        for i in range(chunk if self.fill else 1):
            part = rec[:i + 1] if self.fill else rec
            th, tl, m, status, self.edge, self.n = ec._advance(
                self.s, th, tl, stop, 0.0, self.cfl, part, m, self.edge, self.n, self.margin, *self.n_hl, *self.metric,
                *self.work, *self.grid, self.consts.copy(), self.ar, GHOSTS, self.speed, 2, np.zeros((0, 3)))
            if self.fill:
                self.fill_margin()
            if status != 2:
                break
        return th, tl, rec[:m], status

    def fill_margin(self):
        """the margin's fields from the cubic in r through the last four cells up to the end, and the metric again"""
        i = self.inside()
        if i < 4 or i >= self.n:
            return
        r0 = self.r[i - 4:i]
        for k in range(i, self.n):
            w = [np.prod([(self.r[k] - r0[b]) / (r0[a] - r0[b]) for b in range(4) if b != a]) for a in range(4)]
            for j in (0, 2, 4):
                hi = sum(w[a] * self.s[j, i - 4 + a] for a in range(4))
                lo = sum(w[a] * self.s[j + 1, i - 4 + a] for a in range(4))
                self.s[j, k], self.s[j + 1, k] = ec.two_sum(hi, lo)
        ec._solve_inside(self.s[:, :self.n], *self.metric, *self.grid, self.n - 1)


def norm(s, r, reach):
    j = max(int(np.searchsorted(r, reach)), 16)
    return float(np.sqrt((s[2, :j] ** 2 + s[4, :j] ** 2).max()))


def add_dd(h, l, v):
    """(h, l) + v, by two-sum"""
    s = h + v
    b = s - h
    e = (h - (s - b)) + (v - b) + l
    hi = s + e
    return hi, e - (hi - s)


def data(state, like, K, out):
    r = grid(1.0, 1.0 / K)
    s, size = slice_data(state, like, r)
    np.savez(out, s=s, meta=json.dumps(dict(state=os.path.basename(state), K=K, D=D, j0=J0, cut=CUT, size=size,
                                             cells=r.size)))
    print(json.dumps(dict(out=os.path.basename(out), cells=r.size, size=size)))


STALL_T, STALL_LOOKS = 1e-9, 500   # a run whose t gains less than STALL_T in STALL_LOOKS looks is stopped


def evolve(base, p, pair="a", E=1e-3, zeros=16, regrid=True, mutate="", log=None, bh=BH_MU, chunk=CHUNK, poke=1.0,
           at=(), x0=X0, speed=SPEED, margin=MARGIN, fill=False,
           cfl=0.3, cap=0.0, until=0.0):
    """one run. Only the cells up to the end can end it. bh: the 2m/r^(D-3) that ends it as a black hole. poke: the
    margin's fields are multiplied by this after every chunk (a test). at: times at which the fields up to the end are
    kept, the run stepping onto each. cap: seconds, and until: the clock time, after which it stops as undecided"""
    t0 = time.time()
    d = np.load(base)
    info = json.loads(str(d["meta"]))
    K, size = info["K"], info["size"]
    L, h = 1.0, 1.0 / K
    r = grid(L, h)
    s = d["s"].copy()
    g, hb = BUMPS[pair]
    s[4], s[5] = add_dd(s[4], s[5], size * E * g(r) + size * p * hb(r))
    nd = Decimal(D - 2)
    end = dict(speed=speed, margin=margin, fill=fill, cfl=cfl)
    en = Engine(r, s, nd, x0, **end)
    M0 = norm(en.s, r, x0)
    peak, smin, stage = M0, 1.0, 1.0
    sdeep = 1.0             # the smallest scale seen BH_DEPTH or more inside the end; smin, which steps the grid, sees all
    th = tl = 0.0
    t_last, pt_last = 0.0, float(en.s[4, 0])
    zs, snaps = [], [(0.0, 1.0, en.r[:en.inside()].copy(), en.s[2, :en.inside()].copy(), en.s[4, :en.inside()].copy())]
    outcome, steps, mumax, mumax_at, endmu, endmu_at, regrids = "", 0, 0.0, 0.0, 0.0, 0.0, 0
    crossed, back, halt, why, shallow, shallow_t = None, None, None, "", None, None
    deep, deep_at, peak_depth, crossed_depth, halt_depth = 0.0, 0.0, None, None, None
    at, fixed = sorted(at), []
    hist, centre = [], [(0.0, pt_last)]
    while not outcome:
        stop = at[len(fixed)] if len(fixed) < len(at) else 1e30
        kept, was = en.keep(), (th, tl)
        th, tl, rows, status = en.advance(th, tl, chunk, stop)
        steps += len(rows)
        gone = not 0 <= en.edge <= kept[1]              # a blow-up in the chunk took the end with it: look at the last one
        if gone:
            en.edge = kept[1]
        found = False
        for row in rows:
            t, pt = row[0] + row[1], row[2] + row[3]
            if pt * pt_last < 0:
                zs.append(t_last + (t - t_last) * pt_last / (pt_last - pt))
                found = True
            t_last, pt_last = t, pt
            centre.append((t, pt))
        inside = en.inside()
        j = int(en.mu[:inside].argmax())
        muin, rmu = float(en.mu[j]), float(en.r[j])
        far = max(inside - BH_DEPTH, 1)                 # the cells at least BH_DEPTH inside the end are the first far
        jd = int(en.mu[:far].argmax())
        mudeep = float(en.mu[jd])
        if mudeep > deep:
            deep, deep_at = mudeep, float(en.r[jd]) / en.edge
        # for a reader to check the label: the largest 2m/r and its radius as a fraction of the end's
        if muin > mumax:
            mumax, mumax_at = muin, rmu / en.edge
        if crossed is None and muin >= 0.5:
            crossed, crossed_depth = th, inside - 1 - j
        elif crossed is not None:
            back = muin if back is None else min(back, muin)
        k = int(en.mu[:en.n].argmax())
        endmu, endmu_at = float(en.mu[k]), float(en.r[k]) / en.edge
        bad = np.nonzero(~np.isfinite(en.s[:, :en.n]).all(axis=0))[0]
        M = norm(en.s[:, :inside], en.r[:inside], min(4 * smin, en.edge))
        if np.isfinite(M):
            if M > peak:
                reach = max(int(np.searchsorted(en.r[:inside], min(4 * smin, en.edge))), 16)
                peak_depth = inside - 1 - int((en.s[2, :inside][:reach] ** 2 + en.s[4, :inside][:reach] ** 2).argmax())
            peak = max(peak, M)
            smin = min(smin, M0 / M)
        Md = norm(en.s[:, :far], en.r[:far], min(4 * sdeep, en.edge))
        if np.isfinite(Md):
            sdeep = min(sdeep, M0 / Md)
        hist.append((th, M, muin, rmu, en.edge, smin, peak))
        halted = bool(bad.size) or status in (1, 3) or not np.isfinite(th) or (gone and status != 4)
        if mudeep >= bh:
            outcome = "bh"
        else:
            if muin >= bh and shallow is None:          # recorded; the run goes on
                shallow = inside - 1 - int(np.nonzero(en.mu[:inside] >= bh)[0][0])
                shallow_t = th
            if halted:                                  # where it starts decides what it means; this replaces en.mu
                halt_depth, at_end = en.first_bad(kept, *was, len(rows))
                halt = (th, at_end)
            if halted and halt_depth is not None and halt_depth < BH_DEPTH:
                outcome, why = "no deep collapse", "halted"
            elif muin >= bh and mutate == "shallow":
                outcome, why = "undecided", "shallow"
            elif halted:
                outcome, why = "undecided", "halt inside"
            elif status == 4:
                outcome, why = "no deep collapse", "dispersed"
        if not outcome and len(hist) > STALL_LOOKS and th - hist[-1 - STALL_LOOKS][0] < STALL_T:
            outcome, why = "undecided", "clock stopped by the margin"      # its lapse sets the step for every cell
        if not outcome and (cap and time.time() - t0 > cap or until and time.time() > until):
            outcome, why = "undecided", "time cap"
        if outcome:
            break
        if len(fixed) < len(at) and status == 0:
            fixed.append((th, en.r[:inside].copy(), en.s[:, :inside].copy(),          # then every cell, margin included
                          en.r[:en.n].copy(), en.s[:, :en.n].copy(), en.mu[:en.n].copy()))
        if found:
            n = min(int(np.searchsorted(en.r, 8 * smin)) + 1, far)
            snaps.append((t_last, smin, en.r[:n].copy(), en.s[2, :n].copy(), en.s[4, :n].copy()))
        if M < peak / FALL:
            outcome, why = "no deep collapse", "dispersed"
        elif len(zs) >= zeros or smin < S_FLOOR or (at and len(fixed) == len(at)):
            outcome = "long"
        elif th > T_MAX:
            outcome = "time"
        elif regrid and smin < stage / FACTOR:
            L, h, stage, regrids = L / FACTOR, h / FACTOR, stage / FACTOR, regrids + 1
            old, m = en.r[:en.n], en.n
            new = grid(L, h)
            new = new[new <= old[-1]]
            on = new / 1.01 if mutate == "stretch" else new
            fields_ = interpolate(old, np.ascontiguousarray(en.s[:, :m]), on, 2 if mutate == "two" else NPTS)
            en = Engine(new, fields_, nd, en.edge, **end)
            if log:
                log(f"regrid {regrids}: s {smin:.3e} t {th:.9f} cells {en.n} end {en.edge:.4f}")
        if poke != 1.0:
            en.s[:, en.inside():en.n] *= poke
    if shallow is not None and outcome in ("long", "time"):
        outcome, why = "undecided", "shallow"
    meta = dict(state=info["state"], p=p, K=K, pair=pair, E=E, size=size, regrid=regrid, mutate=mutate, bh=bh,
                poke=poke, x0=x0, speed=speed, margin=margin, fill=fill, cfl=cfl, cap=cap, until=until,
                halt_depth=halt_depth, outcome=outcome, t_end=th, steps=steps, regrids=regrids, cells_end=int(en.n), smin=smin,
                smin_deep=sdeep,
                M0=M0, max_mu=mumax, max_mu_at=mumax_at, deep_mu=deep, deep_mu_at=deep_at, end_mu=endmu,
                end_mu_at=endmu_at, peak_depth=peak_depth, why=why, shallow=shallow,
                shallow_t=shallow_t, crossed=crossed, crossed_depth=crossed_depth,
                back=back,
                halt=halt, zeros=len(zs), end=en.edge, wall=round(time.time() - t0, 1))
    return meta, np.array(zs), snaps, np.array(hist), np.array(centre), fixed


def save(path, meta, zs, snaps, hist, centre, fixed=()):
    keys = {}
    for i, (t, r, f, all_r, all_s, all_mu) in enumerate(fixed):
        keys[f"at{i}_t"], keys[f"at{i}_r"], keys[f"at{i}_s"] = t, r, f
        keys[f"at{i}_all_r"], keys[f"at{i}_all_s"], keys[f"at{i}_all_mu"] = all_r, all_s, all_mu
    for i, (t, smin, r, X, Pt) in enumerate(snaps):
        keys[f"snap{i}"] = np.stack([r, X, Pt])
    np.savez_compressed(path, meta=json.dumps(meta), zeros=zs, hist=hist, centre=centre, snap_t=np.array([v[0] for v in snaps]),
                        snap_s=np.array([v[1] for v in snaps]), **keys)


def half_periods(zs):
    """Delta from each three zeros in a row, half a period apart"""
    d = np.diff(zs)
    return 2 * np.log(d[:-1] / d[1:])


# ------------------------------------------------------------------ one parameter

RUN = ("p", "outcome", "zeros", "t_end", "max_mu", "max_mu_at", "deep_mu", "deep_mu_at", "end_mu", "end_mu_at",
       "peak_depth", "why", "smin", "halt_depth", "smin_deep", "shallow")


def one(job):
    """one run of the bisection, in a worker: saved as DIR/<name>.npz; returns RUN's values"""
    base, p, path, kw = job
    meta, zs, snaps, hist, centre, fixed = evolve(base, p, **kw)
    save(path, meta, zs, snaps, hist, centre, fixed)
    return tuple(meta[k] for k in RUN)


def scanned(folder):
    """the scan's runs in folder, [] without one"""
    f = os.path.join(folder, "scan.json")
    if not os.path.exists(f):
        return []
    with open(f) as g:
        return json.load(g)["runs"]


def scan(base, lo, hi, n, folder, procs, kw, like="", at=()):
    """runs at n values of p from lo to hi, at every p of the runs in the folder like, or at the values at, into
    folder, and folder/scan.json, which keeps the runs it already lists; prints where the label changes among these"""
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(folder, exist_ok=True)
    t0 = time.time()
    if at:
        ps = sorted(at)
    elif like:
        ps = sorted({float(os.path.basename(f)[4:-4]) for f in glob.glob(os.path.join(like, "run_*.npz"))})
    else:
        ps = [lo + (hi - lo) * k / (n - 1) for k in range(n)]
    with ProcessPoolExecutor(max_workers=procs) as pool:
        got = list(pool.map(one, [(base, p, os.path.join(folder, f"run_{p!r}.npz"), kw) for p in ps]))
    runs = sorted({v[0]: v for v in scanned(folder) + [list(v) for v in got]}.values())
    with open(os.path.join(folder, "scan.json"), "w", newline="\n") as f:
        json.dump(dict(base=os.path.basename(base), settings=kw, runs=runs, seconds=round(time.time() - t0)), f, indent=1)
    for v in got:
        print(f"  p {v[0]!r}: {v[1]} {v[11]}, t {v[3]:.6f}, {v[2]} zeros, deep 2m/r {v[6]:.4f}")
    turns = [(a[0], b[0]) for a, b in zip(got, got[1:]) if side_of(a[1]) != side_of(b[1])]
    print(f"{len(turns)} changes of label among {len(ps)} values, between " + ", ".join(f"{a!r} and {b!r}" for a, b in turns))
    return 0


def relabel(folder, mutate=""):
    """the bracket's runs in folder labelled again under the present rule, from their records alone; returns the number
    that differ from bisect.json or whose record cannot settle it. --mutate=bh takes a black hole at 0.6"""
    with open(os.path.join(folder, "bisect.json")) as f:
        B = json.load(f)
    at = 0.6 if mutate == "bh" else BH_MU
    other, unsettled, counts = 0, 0, {}
    for p, old, *_ in B["runs"]:
        with np.load(os.path.join(folder, f"run_{p!r}.npz")) as d:
            m, h = json.loads(str(d["meta"])), d["hist"]
        M, muin, edge, peak = h[:, 1], h[:, 2], h[:, 4], h[:, 6]
        # a run would now go on differently only past an earlier shallow crossing or a thrown end
        same = not (muin[:-1] >= BH_MU).any() and bool(np.all(edge >= 0) and np.all(np.diff(edge) <= 0))
        if m["deep_mu"] >= at:
            new = "bh"
        elif m.get("halt") is not None:
            depth = m.get("halt_depth")
            new = "no deep collapse" if depth is not None and depth < BH_DEPTH else "undecided"
        elif M[-1] < peak[-1] / FALL:
            new = "no deep collapse"
        else:
            new = "long"                                    # the zero or scale limit
        if not same:
            unsettled += 1
        elif new != side_of(old):
            other += 1
        counts[new] = counts.get(new, 0) + 1
    print(f"{os.path.basename(folder)}: {len(B['runs'])} runs relabelled ("
          + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
          + f"): {other} labels differ, {unsettled} not settled by the record")
    return other + unsettled


def bisect(base, lo, hi, folder, procs, tol, kw, rounds=40):
    """multisection: procs points between lo and hi at a time, keeping the first neighbours whose outcomes differ,
    until hi - lo < tol, or until a run is undecided: then the interval is the last lo side before the first such p and
    the first hi side after it. Writes folder/bisect.json after every round, keeping the runs an earlier bisection with
    the same settings listed there"""
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(folder, exist_ok=True)
    t0, log, name = time.time(), [], lambda p: os.path.join(folder, f"run_{p!r}.npz")

    earlier = os.path.join(folder, "bisect.json")
    if os.path.exists(earlier):
        with open(earlier) as f:
            E = json.load(f)
        same = lambda v: {k: w for k, w in v.items() if k not in ("cap", "until")}
        if same(E["settings"]) == same(kw) and E["base"] == os.path.basename(base):
            log = E["runs"]

    def write(side, undecided=()):
        with open(os.path.join(folder, "bisect.json"), "w", newline="\n") as f:
            json.dump(dict(base=os.path.basename(base), lo=lo, hi=hi, lo_outcome=side[0], hi_outcome=side[1],
                           undecided=list(undecided), settings=kw, runs=list({v[0]: v for v in log}.values()), seconds=round(time.time() - t0)), f,
                      indent=1)

    with ProcessPoolExecutor(max_workers=procs) as pool:
        ends = list(pool.map(one, [(base, p, name(p), kw) for p in (lo, hi)]))
        log += ends
        side = [ends[0][1], ends[1][1]]
        if side[0] == side[1] or set(side) - {"bh", "no deep collapse"}:
            print(f"no bracket: {lo} is {side[0]}, {hi} is {side[1]}", flush=True)
            return 1
        write(side)
        for r in range(rounds):
            if abs(hi - lo) < tol or (kw.get("until") and time.time() > kw["until"]):
                break
            was_lo, was_hi = lo, hi
            ps = [lo + (hi - lo) * k / (procs + 1) for k in range(1, procs + 1)]
            ps = sorted(set(ps) - {lo, hi}, reverse=hi < lo)
            if not ps:
                break
            got = list(pool.map(one, [(base, p, name(p), kw) for p in ps]))
            log += got
            odd = [v[0] for v in got if v[1] == "undecided"]
            seen = False
            for p, outcome, *_ in got:
                if outcome == side[1]:
                    hi = p
                    break
                if outcome == "undecided":
                    seen = True
                elif outcome != side[0]:
                    odd.append(p)
                    seen = True
                elif not seen:
                    lo = p
            write(side, odd)
            if (lo, hi) == (was_lo, was_hi):                    # no progress: the same points would come again
                print("no progress; stopped", flush=True)
                break
            print(f"round {r}: lo {lo!r} ({side[0]}) hi {hi!r} ({side[1]}) zeros {[g[2] for g in got]} "
                  f"{time.time() - t0:.0f} s", flush=True)
            if odd:
                print(f"neither a black hole nor dispersed at p = {', '.join(repr(p) for p in odd)}; stopped", flush=True)
                return 2
    return 0


# ------------------------------------------------------------------ distances (needs multidouble and scipy)

class Solution:
    """a series state's p, m on x = j / 256 <= 1 at any phase u (u -> u + pi is half a period and turns their sign),
    and the phase where Pt(0) vanishes"""

    def __init__(self, state, like):
        import near_start as ns
        truth = ns.SeriesProfile(state, like, 128)
        self.x = np.arange(257) / 256.0
        F = sum(truth(self.x, range(128)))
        self.u0, self.delta = float(truth.tp[0]), truth.delta
        self.f = np.moveaxis(F[:, :2, :], 2, 0)                     # (phase, x, p or m)
        k = np.fft.fftfreq(256, 1.0 / 256)
        full = np.concatenate([self.f, -self.f])
        G = np.fft.fft(full, axis=0) / 256
        odd = np.abs(k) % 2 == 1
        self.k, self.G = k[odd], G[odd].reshape(int(odd.sum()), -1)
        us = self.u0 + np.pi * np.arange(257) / 256
        p1 = truth.center(us)[0]
        i = int(np.nonzero(np.sign(p1[1:]) != np.sign(p1[:-1]))[0][0])
        self.uz = float(us[i] - p1[i] * (us[i + 1] - us[i]) / (p1[i + 1] - p1[i]))

    def at(self, u):
        v = (np.exp(1j * self.k * (u - self.u0)) @ self.G).real
        return v.reshape(257, 2)


def distance(S, r, X, Pt, scale, u_start=None):
    """the smallest rms of (p, m)(lambda x) -+ the solution's (p, m)(u, x) over its own rms, x <= 1, over lambda, the
    phase u near a zero of Pt(0) (or u_start) and the sign; and that lambda and u"""
    from scipy.interpolate import CubicSpline
    from scipy.optimize import least_squares
    p, m = r * (X + Pt), r * (X - Pt)
    # X is odd and Pt even in r, so p(-r) = m(r)
    both = CubicSpline(np.r_[-r[3:0:-1], r], np.r_[np.stack([m, p], axis=1)[3:0:-1], np.stack([p, m], axis=1)])
    u_guess = S.uz if u_start is None else u_start

    def res(v):
        lam, u = math.exp(v[0]), v[1]
        want = S.at(u)
        have = both(lam * S.x)
        # the sign is the better of the two
        d = [(have - sg * want).ravel() / np.linalg.norm(want) for sg in (1.0, -1.0)]
        return min(d, key=np.linalg.norm)
    starts = [(math.log(c), u_guess + du) for c in scale * 2.0 ** np.arange(-3, 4.1, 0.5) for du in (-0.15, 0.0, 0.15)
              if c <= r[-1]]
    best = min(starts, key=lambda v: np.linalg.norm(res(v)))
    fit = least_squares(res, best, bounds=([math.log(scale / 16), u_guess - 0.4], [math.log(min(r[-1], 32 * scale)),
                                                                                   u_guess + 0.4]))
    return float(np.linalg.norm(fit.fun)), math.exp(fit.x[0]), float(fit.x[1])


def dist(run, s1, s2, like, out):
    d = np.load(run)
    solutions = [Solution(s1, like), Solution(s2, like)]
    rows = []
    for i, (t, scale) in enumerate(zip(d["snap_t"], d["snap_s"])):
        r, X, Pt = d[f"snap{i}"]
        row = dict(t=float(t), s=float(scale))
        for j, S in enumerate(solutions, 1):
            start = S.u0 + math.pi * J0 / 128 if t == 0 else None
            row[f"d{j}"], row[f"lam{j}"], row[f"u{j}"] = distance(S, r, X, Pt, scale if t else 1.0, start)
        rows.append(row)
    with open(out, "w", newline="\n") as f:
        json.dump(dict(run=os.path.basename(run), meta=json.loads(str(d["meta"])), rows=rows,
                       zeros=d["zeros"].tolist()), f, indent=1)
    return rows


# ------------------------------------------------------------------ what a bisection shows

DELTA = {1: 2.389189, 2: 2.902559}      # the two solutions' periods at D = 12
GAMMA1 = 0.4614056                      # solution 1's critical exponent at D = 12
DEPART = 0.05                           # |Pt0 - reference| (T* - t) at which a run has left
CLEAN = 1e-3                            # a zero counts while the two sides agree to this much of its spacing


def load(path):
    d = np.load(path)
    return dict(meta=json.loads(str(d["meta"])), zeros=d["zeros"], centre=d["centre"])


def common(a, b):
    """the zeros the two runs share"""
    n = 0
    while n < min(len(a), len(b)) and abs(a[n] - b[n]) < CLEAN * (a[n] - (a[n - 1] if n else 0.0)):
        n += 1
    return n


def full_periods(z):
    """Delta from each two full echoes in a row: ln((z[k+2] - z[k]) / (z[k+4] - z[k+2])), k even"""
    return [float(math.log((z[k + 2] - z[k]) / (z[k + 4] - z[k + 2]))) for k in range(0, len(z) - 4, 2)]


def accumulation(z, delta):
    """T* from the last two zeros, the next spacing being smaller by e^(-delta/2)"""
    return float(z[-1] + (z[-1] - z[-2]) / (math.exp(delta / 2) - 1))


def departure(run, ref, tstar):
    """the time at which the run has left the reference, as -ln(T* - t)"""
    t, v = run["centre"].T
    keep = (t < tstar) & (t <= ref["centre"][-1, 0])
    off = np.abs(v[keep] - np.interp(t[keep], *ref["centre"].T)) * (tstar - t[keep])
    i = np.nonzero(off > DEPART)[0]
    return float(-math.log(tstar - t[keep][i[0]])) if i.size else None


RACE_FAR, RACE_FALL = 1e4, 10.0
ROUNDING = 1e-13        # labels closer to p* than this are at rounding level and decide nothing


def side_of(outcome):
    """"disperse" is the earlier name of a no deep collapse that dispersed"""
    return "no deep collapse" if outcome == "disperse" else outcome


def changes(runs, pstar):
    """every change of label along p among runs (p, outcome, ..): (distance from p*, p below, p above), nearest first"""
    v = sorted({w[0]: side_of(w[1]) for w in runs}.items())
    return sorted((abs(0.5 * (p + q) - pstar), p, q) for (p, a), (q, b) in zip(v, v[1:]) if a != b)


def verdict(runs, pstar, rounding=ROUNDING):
    """threshold or not, from runs (p, outcome, smin), the bracket's and the scan's. Only the runs farther than rounding
    from p* decide. A threshold has exactly one change of label along p among them. And for each side, the median
    smallest scale of the ten of them closest to p* is under 1/RACE_FALL of that of the ten nearest RACE_FAR times
    farther: a threshold takes the scale to zero, a race between two finite times keeps it. Returns (verdict,
    {side: fall}, the changes among those runs, the changes within rounding of p*)"""
    far_runs = [w for w in runs if abs(w[0] - pstar) > rounding]
    fall = {}
    for side in ("bh", "no deep collapse"):
        v = sorted((abs(p - pstar), smin) for p, outcome, smin in far_runs if side_of(outcome) == side and smin is not None)
        if len(v) >= 20:
            near = v[:10]
            at = math.log(RACE_FAR * float(np.median([d for d, _ in near])))
            far = sorted(v[10:], key=lambda w: abs(math.log(w[0]) - at))[:10]
            fall[side] = float(np.median([w for _, w in far]) / np.median([w for _, w in near]))
    decide = changes(far_runs, pstar)
    every = changes(runs, pstar)    # no more of them than among the far runs: the same changes, seen closer
    within = [w for w in every if len(every) > len(decide) and w[0] <= rounding and w not in decide]
    if len(decide) > 1:
        call = "not a threshold"
    elif not decide or len(fall) < 2:
        call = "too few runs"
    else:
        call = "threshold" if min(fall.values()) >= RACE_FALL else "race"
    return call, fall, decide, within


def said(decide, within):
    """the changes of label, in words"""
    far = f"{len(decide)} change{'s' if len(decide) != 1 else ''} of label among the runs farther than {ROUNDING:.0e} from p*"
    if len(decide) > 1:
        far += f" (at distances {decide[0][0]:.1e} to {decide[-1][0]:.1e})"
    if not within:
        return far + ", none closer"
    shown = ", ".join(f"{d:.1e}" for d, _, _ in within)
    return far + f", {len(within)} closer, at {shown}"


def analyze(folder, controls=()):
    with open(os.path.join(folder, "bisect.json")) as f:
        B = json.load(f)
    path = lambda p: os.path.join(folder, f"run_{p!r}.npz")
    lo, hi = load(path(B["lo"])), load(path(B["hi"]))
    pstar, width = 0.5 * (B["lo"] + B["hi"]), abs(B["hi"] - B["lo"])
    n = common(lo["zeros"], hi["zeros"])
    z = lo["zeros"][:n]
    half = [float(v) for v in half_periods(z)]
    tstar = accumulation(z, float(np.mean(half[-4:]))) if half else float("nan")
    points = []
    for p, outcome, *_ in B["runs"]:
        d = abs(p - pstar)
        if d < 30 * width or p in (B["lo"], B["hi"]):
            continue
        td = departure(load(path(p)), lo, tstar)
        if td is not None:
            points.append((p, d, outcome, td))
    fit = [(math.log(1 / d), td) for _, d, _, td in points if d < 3e-5]
    slope, const = np.polyfit(*np.array(fit).T, 1) if len(fit) > 3 else (float("nan"), float("nan"))
    spread = float(np.std([td - slope * a - const for a, td in fit])) if len(fit) > 3 else float("nan")
    metas = [load(path(v[0]))["meta"] for v in B["runs"]]
    metas += [load(path(v[0]))["meta"] for v in scanned(folder) if v[0] not in {w[0] for w in B["runs"]}]
    call, fall, decide, within = verdict([(m["p"], m["outcome"], m.get("smin_deep", m["smin"])) for m in metas], pstar)
    last = {side: [[m["p"], m["t_end"], m.get("smin_deep", m["smin"]), m["deep_mu"], m.get("why", "")] for m in
                   sorted((m for m in metas if side_of(m["outcome"]) == side), key=lambda m: abs(m["p"] - pstar))[:10]]
            for side in ("bh", "no deep collapse")}
    off = []
    for c in controls:
        run = load(c)
        periods = full_periods(run["zeros"])
        off.append(dict(p=run["meta"]["p"], outcome=run["meta"]["outcome"], zeros=len(run["zeros"]),
                        shared_zeros=common(run["zeros"], z), full_periods=periods))
    odd = []
    for p in B.get("undecided", []):
        m = load(path(p))["meta"]
        odd.append({k: m[k] for k in ("p", "outcome", "why", "t_end", "halt", "shallow", "max_mu", "deep_mu", "zeros")})
    out = dict(verdict=call, scale_fall=fall, changes=decide, changes_within_rounding=within, runs=len(metas), last=last, undecided=odd, lo=B["lo"], hi=B["hi"], folder=os.path.basename(folder), K=lo["meta"]["K"], pair=lo["meta"]["pair"], state=lo["meta"]["state"],
               E=lo["meta"]["E"], size=lo["meta"]["size"], pstar=pstar, width=width, zeros=z.tolist(), tstar=tstar,
               half_periods=half, full_periods=full_periods(z), departure=points, gamma_fit=float(slope),
               gamma_points=len(fit), gamma_spread=spread, controls=off)
    with open(os.path.join(folder, "analysis.json"), "w", newline="\n") as f:
        json.dump(out, f, indent=1)
    return out


# ------------------------------------------------------------------ the table and the bars

COLUMNS = ("row", "sol", "K", "pair", "E", "planted", "mode", "p", "outcome", "index", "zero", "half_period", "full_period", "d1",
           "d2", "zeros", "t_end", "max_mu", "max_mu_at", "deep_mu", "deep_mu_at", "end_mu", "end_mu_at", "peak_depth",
           "why", "halt_depth", "smin", "smin_deep", "shallow", "x0", "label_before", "label_prev", "depth", "least_after", "change", "width", "tstar", "factor_per_echo",
           "cfl", "speed", "margin", "fill", "t", "floor", "field", "mu_rel")
BINS = ((1, 8), (9, 16), (17, 32), (33, 0))         # cells counted from the last one up to the end; 0: all the rest


def meta_of(path):
    with np.load(path) as d:
        return json.loads(str(d["meta"]))


def run_row(m, **head):
    """a run's ending, as its record states it"""
    row = dict(head, p=repr(m["p"]), outcome=m["outcome"], zeros=m["zeros"], t_end=f"{m['t_end']:.6f}",
               max_mu=f"{m['max_mu']:.4f}")
    for k in ("max_mu_at", "deep_mu", "deep_mu_at", "end_mu", "end_mu_at"):
        if k in m:
            row[k] = f"{m[k]:.4f}"
    for k in ("peak_depth", "why", "halt_depth", "shallow", "x0"):
        if k in m:
            row[k] = m[k]
    row["smin"] = f"{m['smin']:.4e}"
    if "smin_deep" in m or (m.get("peak_depth") or 0) >= BH_DEPTH:      # else s may be set next to the end
        row["smin_deep"] = f"{m.get('smin_deep', m['smin']):.4e}"
    return row


END_COLUMNS = ("p", "outcome", "why", "t_end", "deep_mu", "mu_last", "mu_last_at", "end_mu", "end_mu_at", "m_left",
               "smin_deep")


def ending(path):
    """how a run ended, from its record. deep_mu: the largest 2m/r of the run 32 or more cells inside the end; mu_last and
    mu_last_at: the largest up to the end at the last look and its radius over the end's; end_mu and end_mu_at: the same
    over every cell, margin included; m_left: the last M over the largest; smin_deep: the smallest scale deep inside"""
    with np.load(path) as d:
        m, h = json.loads(str(d["meta"])), d["hist"]
    last = h[np.isfinite(h[:, 2]) & np.isfinite(h[:, 1])][-1]
    return dict(p=m["p"], outcome=side_of(m["outcome"]), why=m.get("why", ""), t_end=m["t_end"], deep_mu=m["deep_mu"],
                mu_last=float(last[2]), mu_last_at=float(last[3] / last[4]), end_mu=m["end_mu"], end_mu_at=m["end_mu_at"],
                m_left=float(last[1] / last[6]), smin_deep=m.get("smin_deep", m["smin"]))


def endings(folder, out):
    """every run stored in folder, sorted by p: a CSV in out, and printed"""
    import csv
    import glob
    rows = sorted((ending(f) for f in glob.glob(os.path.join(folder, "run_*.npz"))), key=lambda v: v["p"])
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, END_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{'p':>24s} {'label':16s} {'t_end':>10s} {'deep':>8s} {'last':>8s} {'at':>6s} {'all':>8s} {'at':>6s} "
          f"{'M/max':>6s} {'s':>9s}")
    for v in rows:
        print(f"{v['p']!r:>24s} {v['outcome']:16s} {v['t_end']:10.7f} {v['deep_mu']:8.6f} {v['mu_last']:8.6f} "
              f"{v['mu_last_at']:6.3f} {v['end_mu']:8.6f} {v['end_mu_at']:6.3f} {v['m_left']:6.3f} {v['smin_deep']:9.3e}")
    print(len(rows), "runs ->", out)
    return 0


END_DEPTH, FLOOR_DEPTH, MU_REL = 32, 64, 0.01


def kept(path):
    """the fields a run kept with --at, every cell: {time: (r, s, 2m/r, cells up to the end)}"""
    d = np.load(path)
    out, i = {}, 0
    while f"at{i}_all_r" in d.files:
        out[round(float(d[f"at{i}_t"]), 9)] = (d[f"at{i}_all_r"], d[f"at{i}_all_s"], d[f"at{i}_all_mu"], len(d[f"at{i}_r"]))
        i += 1
    return out


def against(ref, test):
    """the test at its own radii against the reference, at cells END_DEPTH or more inside the REFERENCE's end: each
    cell's number from the test's own end (negative: its margin), its radius, the difference of X and Pt over the field's
    size, and the two 2m/r. The reference is interpolated where the two grids differ"""
    rr, sr, mr, ir = ref
    rt, st, mt, it = test
    n = int(np.searchsorted(rt, rr[ir - 1 - END_DEPTH], side="right"))
    if n <= len(rr) and np.array_equal(rr[:n], rt[:n]):
        sa, ma = sr[:, :n], mr[:n]
    else:
        sa = interpolate(rr, np.ascontiguousarray(sr), rt[:n], NPTS)
        even = np.zeros((6, len(rr)))
        even[2] = mr                                        # a row with even parity at the centre
        ma = interpolate(rr, even, rt[:n], NPTS)[2]
    size = max(np.abs(sr[2, :it]).max(), np.abs(sr[4, :it]).max())
    field = np.maximum(*(np.abs((st[j, :n] - sa[j]) + (st[j + 1, :n] - sa[j + 1])) for j in (2, 4))) / size
    return it - 1 - np.arange(n), rt[:n], field, mt[:n], ma


def mend(ref, floor, tests, mutate="", grades=None):
    """the bar for a mended end: at each time of the reference, X and Pt within 10 times the floor at every cell
    END_DEPTH or more inside the test's end, and 2m/r within 1 % of the reference's in the last END_DEPTH cells and the
    margin. The floor is the difference between ref and floor, the same domain with other looks, at cells FLOOR_DEPTH or
    more inside; where they agree exactly, the next time's. Returns the number of times missed.
    --mutate=shift sets each test cell against the reference one cell out. grades: a list that takes the rows"""
    R, F = kept(ref), kept(floor)
    low = {}
    for t in sorted(R):
        depth, _, field, _, _ = against(R[t], F[t])
        low[t] = float(field[depth >= FLOOR_DEPTH].max())
    for t in sorted(low, reverse=True):
        if not low[t]:
            low[t] = low[min(v for v in low if v > t)]
    missed = 0
    for path in tests:
        T = kept(path)
        print(os.path.basename(path))
        print(f"   {'t':>6s} {'floor':>8s} {'X, Pt 32 in':>11s} {'from end':>8s} {'2m/r end':>9s} {'end r':>8s}")
        for t in sorted(R):
            if t not in T:
                print(f"   {t:6.3f} {low[t]:8.1e}   not reached")
                missed += 1
                continue
            if mutate == "shift":
                rt, st, mt, it = T[t]
                T[t] = (rt, np.roll(st, -1, axis=1), np.roll(mt, -1), it)
            depth, r, field, mt, ma = against(R[t], T[t])
            inner = np.where(depth >= END_DEPTH, field, -1.0)
            at = int(np.nanargmax(inner))
            worst = float(inner[at]) if inner[at] >= 0 else float("nan")
            near = depth < END_DEPTH                            # none for the reference's own end: nothing to compare
            rel = np.abs(mt[near] - ma[near]) / np.abs(ma[near])
            rel = float(rel.max()) if near.any() else 0.0
            if not (np.isfinite(rel) and np.isfinite(field).all()):
                rel = float("inf")
            ok = worst <= 10 * low[t] and rel <= MU_REL
            if grades is not None:
                grades.append(dict(row="grade", mode=os.path.basename(path)[:-4], outcome="PASS" if ok else "FAIL",
                                   t=f"{t:g}", floor=f"{low[t]:.2e}", field=f"{worst:.2e}", mu_rel=f"{rel:.2e}"))
            missed += not ok
            print(f"   {t:6.3f} {low[t]:8.1e} {worst:11.2e} {depth[at]:8d} {rel:9.2e} {T[t][0][T[t][3] - 1]:8.5f} "
                  + ("PASS" if ok else "FAIL"))
    print(f"{missed} times missed" + (f" (mutated: {mutate})" if mutate else ""))
    return missed


def mend_rows(folder):
    """the runs with a mended end or another step, and their grades against the run from 1.15"""
    rows, graded = [], []
    for f in sorted(glob.glob(os.path.join(folder, "*.npz"))):
        name = os.path.basename(f)[:-4]
        with np.load(f) as d:
            if "meta" not in d.files or name.startswith("same_"):
                continue
        m = meta_of(f)
        rows.append(run_row(m, row="mend", sol=2, K=m["K"], pair=m["pair"], E=f"{m['E']:g}", mode=name,
                            cfl=m.get("cfl", 0.3), speed=m.get("speed", SPEED), margin=m.get("margin", MARGIN),
                            fill=int(m.get("fill", False))))
        if kept(f) and name != "ref":
            graded.append(f)
    with contextlib.redirect_stdout(io.StringIO()):
        mend(os.path.join(folder, "ref.npz"), os.path.join(folder, "floor.npz"), graded, grades=rows)
    return rows


def margin_change(off, on):
    """at each kept time, the largest change of X and Pt in each of BINS cells from the end, over the field's size"""
    a, b = np.load(off), np.load(on)
    i = 0
    while f"at{i}_t" in a.files and f"at{i}_t" in b.files:
        sa, sb = a[f"at{i}_s"], b[f"at{i}_s"]
        n = min(sa.shape[1], sb.shape[1])
        size = max(np.abs(sa[2, :n]).max(), np.abs(sa[4, :n]).max())
        d = np.maximum(*(np.abs((sb[j, :n] - sa[j, :n]) + (sb[j + 1, :n] - sa[j + 1, :n])) for j in (2, 4))) / size
        yield float(a[f"at{i}_t"]), [float(d[max(n - hi, 0) if hi else 0:n - lo + 1].max()) for lo, hi in BINS]
        i += 1


def measure_rows(raw):
    """the measurements behind the test: 2m/r of the free solutions, black holes continued to 0.8, the margin changed
    on purpose, and the runs with the outer region kept"""
    import glob
    rows = []
    path = lambda *v: os.path.join(raw, *v)
    for sol in (1, 2):
        for K in (512, 1024):
            f = path("measure", f"free_s{sol}_K{K}.npz")
            run = load(f)
            rows.append(run_row(run["meta"], row="free", sol=sol, K=K, pair="-"))
            rows += zero_rows(run, run["zeros"], f[:-4] + ".dist.json", sol=sol, K=K, pair="-", mode="free")
    for f in sorted(glob.glob(path("measure", "bh_s[12]_?.npz"))):
        m = meta_of(f)
        rows.append(dict(run_row(m, row="continued", sol=int(os.path.basename(f)[4]), K=m["K"], pair=m["pair"]),
                         depth=m["crossed_depth"], least_after=f"{m['back']:.4f}"))
    for t, worst in margin_change(path("measure", "poke_off_K512.npz"), path("measure", "poke_on_K512.npz")):
        for (lo, hi), v in zip(BINS, worst):
            rows.append(dict(row="margin", sol=2, K=512, pair="-", mode="times 1.01", t_end=f"{t:.3f}",
                             depth=f"{lo}-{hi}" if hi else f"{lo}-", change=f"{v:.1e}"))
    for t, v in margin_grid(path("measure", "poke_off_K512.npz"), path("measure", "poke_off_K1024.npz")):
        rows.append(dict(row="margin", sol=2, K=512, pair="-", mode="h halved", t_end=f"{t:.3f}", change=f"{v:.1e}"))
    for f in sorted(glob.glob(path("outer_kept", "e0_*.npz"))):
        m = meta_of(f)
        rows.append(run_row(m, row="outer kept", sol=1, K=m["K"], pair="-"))
    return rows


def margin_grid(coarse, fine):
    """at each kept time, the largest change of X and Pt up to the end when h is halved, over the field's size"""
    a, b = np.load(coarse), np.load(fine)
    i = 0
    while f"at{i}_t" in a.files and f"at{i}_t" in b.files:
        sa, sb = a[f"at{i}_s"], b[f"at{i}_s"][:, ::2]
        n = min(sa.shape[1], sb.shape[1])
        size = max(np.abs(sa[2, :n]).max(), np.abs(sa[4, :n]).max())
        d = max(np.abs((sb[j, :n] - sa[j, :n]) + (sb[j + 1, :n] - sa[j + 1, :n])).max() for j in (2, 4))
        yield float(a[f"at{i}_t"]), float(d / size)
        i += 1


def zero_rows(run, zeros, dist_file=None, **head):
    """one row per zero (and one for t = 0): the periods that start there, and the distances just after it"""
    near = []
    if dist_file and os.path.exists(dist_file):
        with open(dist_file) as f:
            near = json.load(f)["rows"]
    half = half_periods(zeros) if len(zeros) > 2 else []
    full = full_periods(zeros)
    out = []
    for k in range(len(zeros) + 1):
        row = dict(head, row="zero", index=k, p=run["meta"]["p"], outcome=run["meta"]["outcome"])
        if k:
            row["zero"] = repr(float(zeros[k - 1]))
            if k <= len(half):
                row["half_period"] = f"{half[k - 1]:.6f}"
            if k % 2 and (k - 1) // 2 < len(full):
                row["full_period"] = f"{full[(k - 1) // 2]:.6f}"
        after = [v for v in near if v["t"] >= (zeros[k - 1] if k else 0.0)]
        if after:
            row["d1"], row["d2"] = f"{after[0]['d1']:.4f}", f"{after[0]['d2']:.4f}"
        out.append(row)
    return out


def folder_rows(folder):
    """the table's rows from one folder of a bisection or a scan, [] if it is not one"""
    rows = []
    name = re.fullmatch(r"s([12])_K(\d+)_([ab])(?:_E(0|1e-5))?(_race)?(?:_cfl(0\.15|0\.1))?",
                        os.path.basename(folder))
    if not name or not os.path.isdir(folder):     # logs, and runs set aside (_oldtest, _stopped)
        return rows
    head = dict(sol=int(name[1]), K=int(name[2]), pair=name[3], E=name[4] or "1e-3",
                planted="race" if name[5] else "", cfl=name[6] or "0.3")
    scan = scanned(folder)
    if not os.path.exists(os.path.join(folder, "bisect.json")) and scan:        # scanned, not yet bracketed
        rows += [run_row(meta_of(os.path.join(folder, f"run_{v[0]!r}.npz")), row="run", mode="scan", **head)
                 for v in scan]
        return rows
    if not os.path.exists(os.path.join(folder, "bisect.json")):     # its two ends did not bracket
        for f in sorted(glob.glob(os.path.join(folder, "run_*.npz"))):
            run = load(f)
            rows.append(run_row(run["meta"], row="end", mode="no bracket", **head))
            rows += zero_rows(run, run["zeros"], f[:-4] + ".dist.json", mode=f"end p={run['meta']['p']!r}", **head)
        return rows
    with open(os.path.join(folder, "bisect.json")) as f:
        B = json.load(f)
    with open(os.path.join(folder, "analysis.json")) as f:
        A = json.load(f)
    before = []                                 # the labels under the first test and under the one before this
    for other in ("_oldtest", "_prevlabel"):
        f = os.path.join(folder + other, "bisect.json")
        if os.path.exists(f):
            with open(f) as g:
                before.append({v[0]: v[1] for v in json.load(g)["runs"]})
        else:
            before.append({})
    factor = math.exp(DELTA[1] / A["gamma_fit"]) if A["gamma_fit"] > 0 else float("nan")
    rows.append(dict(head, row="bisection", mode="tuned", p=repr(A["pstar"]), width=f"{A['width']:.2e}",
                     tstar=repr(A["tstar"]), zeros=len(A["zeros"]), factor_per_echo=f"{factor:.2f}"))
    lo = os.path.join(folder, f"run_{B['lo']!r}")
    rows += zero_rows(load(lo + ".npz"), np.array(A["zeros"]), lo + ".dist.json", mode="tuned", **head)
    for mode, file in (("off+", "off_plus"), ("off-", "off_minus")):
        if os.path.exists(os.path.join(folder, file + ".npz")):     # the planted race has none
            run = load(os.path.join(folder, file + ".npz"))
            rows += zero_rows(run, run["zeros"], mode=mode, **head)
    for p, *_ in B["runs"]:
        m = meta_of(os.path.join(folder, f"run_{p!r}.npz"))
        rows.append(dict(run_row(m, row="run", mode="bisection", **head),
                         **{k: old.get(p, "-") if old else "" for k, old in zip(("label_before", "label_prev"), before)}))
    rows += [run_row(meta_of(os.path.join(folder, f"run_{v[0]!r}.npz")), row="run", mode="scan", **head)
             for v in scan if v[0] not in {w[0] for w in B["runs"]}]
    if head["sol"] == 2 and head["cfl"] != "0.3":       # each of the two runs next to p*, on its own zeros
        for end in ("lo", "hi"):
            file = os.path.join(folder, f"run_{B[end]!r}")
            run = load(file + ".npz")
            rows += zero_rows(run, run["zeros"], file + ".dist.json", mode="path_" + end, **head)
    return rows


def ab_grade(rows, mutate=""):
    """the conditions fixed before the last two runs, A at step 0.1 and B on h = 1/2048, from the table's rows: {batch:
    the conditions it misses}, for the batches the rows hold. --mutate=ab breaks what each condition looks at"""
    rows = [{k: str(v.get(k, "")) for k in COLUMNS} for v in rows]

    def pick(**want):
        return [v for v in rows if all(v[k] == str(w) for k, w in want.items())]

    out, broken = {}, mutate == "ab"
    ref = AB_P + (3 * AB_SHIFT if broken else 0.0)
    later_delta = DELTA[2] if broken else DELTA[1]
    for batch, K, cfl in (("A", 1024, "0.1"), ("B", 2048, "0.15")):
        head = dict(sol=2, K=K, pair="a", E="1e-5", planted="", cfl=cfl)
        tuned = pick(row="bisection", **head)
        if not tuned:
            continue
        missed = out[batch] = []

        def bar(n, ok, text):
            print("PASS" if ok else "FAIL", f"{batch}{n}: {text}")
            if not ok:
                missed.append(n)

        pstar = float(tuned[0]["p"])
        runs = {float(v["p"]): dict(v) for v in pick(row="run", **head)}
        if broken:
            far = max(runs, key=lambda p: abs(p - pstar))
            runs[far]["outcome"] = "bh" if side_of(runs[far]["outcome"]) != "bh" else "no deep collapse"
            for v in runs.values():
                v["smin_deep"] = str(1000 * float(v["smin_deep"])) if v["smin_deep"] else ""
        ended = {p: v for p, v in runs.items() if side_of(v["outcome"]) in ("bh", "no deep collapse")}
        turns = changes([(p, v["outcome"]) for p, v in ended.items()], pstar)
        bar(1, len(turns) == 1, f"{len(turns)} changes of label among the {len(ended)} runs that ended "
            f"({len(runs) - len(ended)} did not), p* = {pstar!r} +- {0.5 * float(tuned[0]['width']):.1e}")
        if batch == "A":
            bar(2, abs(pstar - ref) <= AB_SHIFT, f"p* is {abs(pstar - ref):.2e} from step 0.15's (at most {AB_SHIFT})")
        else:
            print(f"     B: p* moves by {pstar - AB_P:+.2e} from h = 1/1024")
        small = {k: min((float(v["smin_deep"]) for v in ended.values() if side_of(v["outcome"]) == k and v["smin_deep"]),
                        default=float("inf")) for k in ("bh", "no deep collapse")}
        bar(3, max(small.values()) < AB_S,
            "smallest s " + ", ".join(f"{v:.2e} ({k})" for k, v in small.items()) + f", under {AB_S}")
        fine = True
        for end in ("path_lo", "path_hi"):
            z = [v for v in pick(row="zero", mode=end, **head) if v["index"] != "0"]
            half, d1, d2 = ([float(v[k]) if v[k] else float("nan") for v in z] for k in ("half_period", "d1", "d2"))
            first = bool(half) and abs(half[0] / DELTA[2] - 1) <= 0.01 and all(v <= AB_D for v in d2[:3])
            later = [(k + 1, half[k]) for k in range(1, len(z) - 2)
                     if abs(half[k] / later_delta - 1) <= 0.01 and all(v <= AB_D for v in d1[k:k + 3])]
            print(f"     {batch} {end[5:]}: first echo {half[:1]} with distance to solution 2 up to "
                  f"{max(d2[:3], default=float('nan')):.4f}; later periods within 1 % at distance to solution 1 <= "
                  f"{AB_D}: " + (", ".join(f"{v:.4f} from zero {k}" for k, v in later) or "none"))
            fine = fine and first and len(later) >= 2
        bar(4, fine, "both runs next to p* go from solution 2's echo to two periods of solution 1's")
    if out.get("A") == [] and out.get("B") == []:
        print("RESULT: numerical evidence, two grids and two steps: one parameter tuned near solution 2 leads to "
              "solution 1, and the change of label is a threshold")
    elif out.get("A"):
        print("RESULT: not decided, step 0.15 is not converged")
    elif out.get("B"):
        print(f"RESULT: A passes; B fails condition {out['B']}")
    else:
        print("RESULT: A passes; B not graded")
    return out


def table(raw, out):
    import csv
    import glob
    rows = []
    for name in ("on_K512", "on_K1024", "off_K512", "off_K1024", "two", "stretch"):
        path = os.path.join(raw, "regrid", name + ".npz")
        run = load(path)
        mode = {"off": "fixed", "on": "regrid"}.get(name.split("_")[0], name)
        rows += zero_rows(run, run["zeros"], path[:-4] + ".dist.json", sol=1, K=run["meta"]["K"], pair="-", mode=mode)
    for folder in sorted(glob.glob(os.path.join(raw, "bis", "s[12]_K*"))):
        rows += folder_rows(folder)
    for f in sorted(glob.glob(os.path.join(raw, "labels", "*.npz"))):        # the controls of the shallow crossing
        mode = os.path.basename(f).split("_")[0]
        m = meta_of(f)
        rows.append(run_row(m, row="label", sol=1, K=m["K"], pair=m["pair"], E=f"{m['E']:g}", mode=mode))
    rows += measure_rows(raw)
    rows += mend_rows(os.path.join(raw, "mend"))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows ->", out)


MUTATIONS = ("two", "stretch", "off", "label", "target", "race", "shallow", "second", "rounding", "step", "ab")
# the test at step 0.15: how far p* may move, how near it the runs must come, the smallest s, and p*
STEP_SHIFT, STEP_CLOSE, STEP_S, STEP_AT = 1e-5, 1e-8, 4.10e-4, 0.00018611
STEP_AROUND = 1e-6      # at least 8 runs on each side within this of p*
# the last two runs: p* at step 0.15, how far A's may be from it, s on both sides, the distance that counts as near
AB_P, AB_SHIFT, AB_S, AB_D = 0.00018749296588274633, 1.4e-6, 4.1e-5, 0.01


def check(path, mutate="", part=""):
    """the bars, from the table alone; returns the number missed. part "control": without solution 2's tuned runs and
    the test at step 0.15; part "step": that test alone"""
    import csv
    assert mutate in ("",) + MUTATIONS, mutate
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    delta = {1: DELTA[2], 2: DELTA[1]} if mutate == "target" else DELTA
    missed = []

    def bar(ok, text):
        print("PASS" if ok else "FAIL", text)
        if not ok:
            missed.append(text)

    def pick(**want):
        return [v for v in rows if all(v[k] == str(w) for k, w in want.items())]

    def values(sel, key):
        return [float(v[key]) for v in sel if v[key]]

    # the grid that follows the echo, on solution 1 with nothing added
    for K in (512, 1024):
        mode = mutate if mutate in ("two", "stretch") else "regrid"
        sel = pick(row="zero", mode=mode, sol=1, **({} if mode != "regrid" else {"K": K}))
        half, d1 = values(sel, "half_period"), values(sel, "d1")
        bar(len(half) >= 2 and all(abs(v / delta[1] - 1) < 1e-3 for v in half) and max(d1) <= 0.01,
            f"regrid test, K = {K}: {len(half)} half periods within 0.1 % of solution 1's {half}, d1 <= {max(d1)}")
    for sol in (1, 2):
        for K in (512, 1024):
            half = values(pick(row="zero", mode="free", sol=sol, K=K), "half_period")
            bar(bool(half) and abs(half[0] / delta[sol] - 1) < 0.01,
                f"free solution {sol}, K = {K}: first full echo {half[:1]} within 1 % of {delta[sol]}")
            mu = values(pick(row="free", sol=sol, K=K), "max_mu")
            bar(bool(mu) and mu[0] < 0.4, f"free solution {sol}, K = {K}: largest 2m/r {mu} under 0.4")
    sets = sorted({(int(v["sol"]), int(v["K"]), v["pair"], v["E"])
                   for v in pick(row="bisection", planted="", cfl="0.3")
                   if not (part == "control" and v["sol"] == "2")})

    def judged(**head):
        """threshold or race for one bisection's runs"""
        sel = pick(row="run", **head)
        pstar = float(pick(row="bisection", **head)[0]["p"])
        if mutate == "second" and not head["planted"]:
            v = max(sel, key=lambda w: abs(float(w["p"]) - pstar))     # one far run takes the other label
            sel = [dict(w, outcome="bh" if side_of(w["outcome"]) != "bh" else "no deep collapse") if w is v else w
                   for w in sel]
            sel.append(dict(v, p=repr(float(v["p"]) + (1e-6 if float(v["p"]) > pstar else -1e-6))))
        runs = [(float(v["p"]), v["outcome"], float(v["smin_deep"]) if v["smin_deep"] else None) for v in sel]
        call, fall, decide, within = verdict(runs, pstar, -1.0 if mutate == "rounding" else ROUNDING)   # -1: the run at p* too
        return call, f"{said(decide, within)}; the smallest scale falls towards p* by " + ", ".join(
            f"{v:.3g} ({k})" for k, v in fall.items())

    # a shallow crossing does not end a run. deep, on: runs under the test; deepoff, off: the same with that switched off
    mutated = mutate == "shallow"
    deep, on = (pick(row="label", mode=m) for m in (("deepoff", "off") if mutated else ("deep", "on")))
    deepoff, off = (pick(row="label", mode=m) for m in ("deepoff", "off"))
    bar(bool(deep) and all(v["outcome"] == "bh" and v["shallow"] != "" and int(v["shallow"]) < BH_DEPTH
                           and float(v["deep_mu"]) >= BH_MU for v in deep),
        "a shallow crossing that goes on to a deep one is a black hole: "
        + str([(v["p"], v["x0"], v["outcome"], v["shallow"]) for v in deep]))
    bar(bool(deepoff) and all(v["outcome"] == "undecided" and v["why"] == "shallow" for v in deepoff),
        f"with the change switched off the same runs are undecided: {[v['outcome'] for v in deepoff]}")
    bar(len(off) == 4 and all(v["outcome"] == "undecided" and v["why"] == "shallow" for v in off),
        f"with the change switched off the planted race's four runs are undecided: {[v['outcome'] for v in off]}")
    bar(len(on) == 4 and {v["p"] for v in off} == {v["p"] for v in on}
        and all(v["outcome"] == "no deep collapse" and v["why"] == "halted" and v["shallow"] != ""
                and int(v["halt_depth"]) < BH_DEPTH and float(v["deep_mu"]) < BH_MU for v in on),
        f"with it they halt at the end with under 0.5 deep: {[v['outcome'] for v in on]}")
    planted = pick(row="bisection", planted="race")
    for v in planted:
        call, why = judged(sol=v["sol"], K=v["K"], pair=v["pair"], E=v["E"], planted="race")
        bar(call in ("race", "not a threshold"),
            f"planted race (end from r = {pick(row='run', planted='race')[0]['x0']}): {call}: {why}")
    bar(bool(planted), "a planted race was run")
    for sol, K, pair, E in sets:
        head = dict(sol=sol, K=K, pair=pair, E=E, planted="", cfl="0.3")
        name = f"solution {sol}, K = {K}, pair {pair}, E = {E}"
        tuned = pick(row="zero", mode="off+" if mutate == "off" else "tuned", **head)
        full = values(tuned, "full_period")
        if sol == 1:
            good = sum(abs(v / delta[1] - 1) < 0.01 for v in full)
            bar(good >= 3 and good == len(full), f"{name}: {good} of {len(full)} full echoes within 1 % of {delta[1]}")
            factor = float(pick(row="bisection", **head)[0]["factor_per_echo"])
            want = math.exp(DELTA[1] / GAMMA1)
            bar(abs(factor / want - 1) < 0.2, f"{name}: one echo per factor {factor} in |p - p*| ({want:.1f} +- 20 %)")
        elif E != "1e-3":                               # the second test of solution 2
            z = [v for v in tuned if v["index"] != "0"]
            half = [float(v["half_period"]) if v["half_period"] else float("nan") for v in z]
            d1, d2 = ([float(v[k]) if v[k] else float("nan") for v in z] for k in ("d1", "d2"))
            bar(bool(half) and abs(half[0] / delta[2] - 1) < 0.02,
                f"{name}: first full echo {half[:1]} within 2 % of {delta[2]}")
            left = next((k for k, v in enumerate(d2) if v > 0.1), len(z))
            two = [(half[k], half[k + 2]) for k in range(left, len(z) - 4)
                   if all(abs(half[j] / delta[1] - 1) < 0.01 for j in (k, k + 2)) and max(d1[k:k + 5]) < 0.02]
            bar(bool(two), f"{name}: after leaving solution 2 (zero {left + 1}), two full echoes within 1 % of {delta[1]} "
                f"with the distance to solution 1 under 0.02: {two[:1]}")
        else:
            bar(len(full) >= 3 and abs(full[0] / delta[2] - 1) < 0.05,
                f"{name}: first full echo {full[:1]} within 5 % of {delta[2]}")
            bar(len(full) >= 3 and all(abs(v / delta[1] - 1) < 0.01 for v in full[-2:]),
                f"{name}: last two full echoes {full[-2:]} within 1 % of {delta[1]}")
        for mode in ("off+", "off-"):
            h = [float(v["half_period"]) if v["half_period"] else 0.0
                 for v in pick(row="zero", mode=mode, **head) if v["index"] != "0"]
            two = [(h[k], h[k + 2]) for k in range(len(h) - 2)
                   if all(abs(h[j] / DELTA[1] - 1) < 0.01 for j in (k, k + 2))]
            bar(len(h) >= 3 and not two, f"{name}: p off by 1e-3 ({mode}), periods {[v for v in h if v]}: no two echoes "
                f"within 1 % of {DELTA[1]}")
        runs = pick(row="run", **head)
        if mutate == "label":
            pstar = float(pick(row="bisection", **head)[0]["p"])
            near = min(runs, key=lambda v: abs(float(v["p"]) - pstar))
            near["outcome"] = "bh" if side_of(near["outcome"]) != "bh" else "no deep collapse"
        quiet = [v for v in runs if side_of(v["outcome"]) == "no deep collapse"]
        halted = [v for v in quiet if v["why"] == "halted"]
        wrong = ([v["p"] for v in runs if (v["outcome"] == "bh") != (float(v["deep_mu"]) >= BH_MU)]
                 + [v["p"] for v in quiet if v not in halted and float(v["max_mu"]) >= BH_MU]
                 + [v["p"] for v in halted if not int(v["halt_depth"]) < BH_DEPTH])
        odd = sum(v["outcome"] == "undecided" for v in runs)
        shallow = sum(v["peak_depth"] != "" and int(v["peak_depth"]) < BH_DEPTH for v in quiet if v not in halted)
        bar(not odd, f"{name}: {odd} undecided runs")
        bar(not shallow, f"{name}: {shallow} dispersals judged against a peak of M next to the end")
        changed = "".join(
            f"; {sum(side_of(v[k]) != side_of(v['outcome']) for v in runs if v[k] not in ('', '-'))} labels changed from {what}"
            for k, what in (("label_before", "the first test"), ("label_prev", "the test before this"))
            if any(v[k] for v in runs))
        bar(not wrong, f"{name}: {len(runs)} labels ({len(halted)} halted) agree with the stored 2m/r ({len(wrong)} do not)"
            + changed)
        swapped = mutate == "race" and sol == 1 and pick(row="bisection", planted="race", K=K, pair=pair)
        call, why = judged(**(dict(head, planted="race") if swapped else head))
        bar(call == "threshold", f"{name}: {call}: {why}")
    def step_test():
        """is the change of label at step 0.3 also there, the same, at step 0.15"""
        one = pick(row="bisection", planted="", cfl="0.15", sol=1)
        old = pick(row="bisection", planted="", cfl="0.3", sol=1, K=512, pair="a")
        if not (one and old):
            return bar(False, "step 0.15: solution 1's bisection was made")
        call, why = judged(sol=1, K=512, pair="a", E=one[0]["E"], planted="", cfl="0.15")
        shift = abs(float(one[0]["p"]) - float(old[0]["p"])) + (2 * STEP_SHIFT if mutate == "step" else 0.0)
        bar(call == "threshold" and shift <= STEP_SHIFT,
            f"step 0.15, solution 1: {call}, p* moves by {shift:.1e} (at most {STEP_SHIFT:.0e}): {why}")
        head = dict(sol=2, K=1024, pair="a", E="1e-5", planted="", cfl="0.15")
        tuned = pick(row="bisection", **head)
        old = pick(row="bisection", **dict(head, cfl="0.3"))
        if not (tuned and old):
            return bar(False, "step 0.15: solution 2's bisection was made")
        pstar, before = float(tuned[0]["p"]), float(old[0]["p"])
        runs = {float(v["p"]): dict(v) for v in pick(row="run", **head)}
        side = {k: sorted((p for p, v in runs.items() if side_of(v["outcome"]) == k), key=lambda p: abs(p - pstar))
                for k in ("bh", "no deep collapse")}
        if mutate == "step":                    # one of each thing the bars look for
            before += 2 * STEP_SHIFT
            far = max(runs, key=lambda p: abs(p - pstar))
            runs[far]["outcome"] = "bh" if side_of(runs[far]["outcome"]) != "bh" else "no deep collapse"
            near = side["no deep collapse"][2]
            runs[near]["deep_mu"] = str(float(runs[near]["deep_mu"]) - 0.2)
            runs[near]["smin_deep"] = str(2 * float(runs[near]["smin_deep"]))
            for k in side:
                side[k] = [p for p in side[k] if abs(p - pstar) > STEP_CLOSE or p == near]
        counts = [sum(abs(p - pstar) <= STEP_AROUND for p in v) for v in side.values()]
        nearest = [abs(v[0] - pstar) if v else float("inf") for v in side.values()]
        bar(min(counts) >= 8 and max(nearest) <= STEP_CLOSE,
            f"step 0.15, solution 2: {counts} runs within {STEP_AROUND:.0e} of p* on the two sides, the nearest of each "
            f"within {max(nearest):.1e}")
        points = [(p, v["outcome"], float(v["smin_deep"]) if v["smin_deep"] else None) for p, v in runs.items()]
        _, _, decide, within = verdict(points, pstar)
        turns = decide + within
        bar(len(decide) == 1, f"step 0.15, solution 2: {said(decide, within)}")
        bar(abs(pstar - before) <= STEP_SHIFT,
            f"step 0.15, solution 2: p* = {pstar!r}, {abs(pstar - before):.1e} from the one at step 0.3 "
            f"(at most {STEP_SHIFT:.0e})")
        ten = [p for v in side.values() for p in v[:10]]
        small = [float(runs[p]["smin_deep"]) for p in ten]
        small_ok = bool(small) and all(abs(v / STEP_S - 1) <= 0.2 for v in small)
        bar(small_ok, f"step 0.15, solution 2: smallest deep s of the ten closest on each side {min(small):.3e} to "
            f"{max(small):.3e} (within 20 % of {STEP_S:.2e})")
        deep = [float(runs[p]["deep_mu"]) for p in sorted(ten)]
        jump = max(abs(b - a) for a, b in zip(deep, deep[1:]))
        jump_ok = jump <= 0.1 and min(deep) <= BH_MU <= max(deep)
        bar(jump_ok, f"step 0.15, solution 2: deep 2m/r from {min(deep):.4f} to {max(deep):.4f} across them, largest "
            f"step between neighbours {jump:.4f} (at most 0.1)")
        # the pass conditions in the order's words, which have no test of the distance to solution 2
        z = [v for v in pick(row="zero", mode="tuned", **head) if v["index"] != "0"]
        half = [float(v["half_period"]) if v["half_period"] else float("nan") for v in z]
        d1 = [float(v["d1"]) if v["d1"] else float("nan") for v in z]
        d2 = [float(v["d2"]) if v["d2"] else float("nan") for v in z]
        want = delta[2] if mutate == "step" else delta[1]
        two = [(half[k], half[k + 2]) for k in range(1, len(z) - 4)
               if all(abs(half[j] / want - 1) < 0.01 for j in (k, k + 2)) and max(d1[k:k + 5]) < 0.02]
        bar(bool(half) and abs(half[0] / delta[2] - 1) < 0.02 and bool(two),
            f"step 0.15, solution 2: first full echo {half[:1]} within 2 % of {delta[2]}, then two within 1 % of {want} "
            f"with the distance to solution 1 under 0.02: {two[:1]}")
        print(f"     the test for having left solution 2 (distance to it over 0.1) is first met at zero "
              f"{next((k + 1 for k, v in enumerate(d2) if v > 0.1), None)}; distances to it: "
              + " ".join(f"{v:.3f}" for v in d2))
        call, why = judged(**head)
        spread = max((max(abs(p - STEP_AT), abs(q - STEP_AT)) for _, p, q in turns), default=float("nan"))
        print(f"     not the ruling, the 04:34 wording: the label rule says {call} (step 0.3: "
              f"{judged(**dict(head, cfl='0.3'))[0]}); changes: {len(turns)}, within {spread:.1e} of {STEP_AT}; "
              f"s {'passes' if small_ok else 'fails'}; 2m/r {'passes' if jump_ok else 'fails'}")

    if part == "ab":
        out = ab_grade(rows, mutate)
        n = sum(len(v) for v in out.values()) + 2 - len(out)
        print(f"{n} conditions missed or batches absent" + (f" (mutated: {mutate})" if mutate else ""))
        return n
    if part == "step":
        missed.clear()
        step_test()
        print(f"{len(missed)} bars of the step test missed" + (f" (mutated: {mutate})" if mutate else ""))
        return len(missed)
    if part != "control":
        step_test()
        missed += [f"{k}{n}" for k, v in ab_grade(rows, mutate).items() for n in v]
        for v in pick(row="end", sol=2):
            if v["outcome"] == "undecided":
                bar(False, f"solution 2, K = {v['K']}, pair {v['pair']}: no bisection, the end p = {v['p']} is undecided "
                    f"({v['why']}, t = {v['t_end']})")
        grids = sorted({K for s_, K, pair, E in sets if s_ == 2 and pair == "a" and E == "1e-3"})
        bar(len(grids) >= 2, f"solution 2, pair a, E = 1e-3 on two grids: {grids}")
        for E in ("1e-5", "0"):
            bar(any(s_ == 2 and e == E for s_, _, _, e in sets), f"solution 2, E = {E}: a bisection was made")
    print(f"{len(missed)} bars missed" + (f" (mutated: {mutate})" if mutate else ""))
    return len(missed)


def end_kw(kw):
    """the end's settings from the command line"""
    return dict(x0=float(kw.get("x0", X0)), speed=float(kw.get("speed", SPEED)), margin=int(kw.get("margin", MARGIN)),
                fill="fill" in kw, cfl=float(kw.get("cfl", 0.3)),
                cap=float(kw.get("cap", 0)), until=float(kw.get("until", 0)))


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    if pos[:1] == ["data"]:
        data(kw["state"], kw.get("like"), int(kw.get("K", 512)), kw["out"])
        return 0
    if pos[:1] == ["run"]:
        meta, zs, snaps, hist, centre, fixed = evolve(
            kw["data"], float(kw["p"]), kw.get("pair", "a"), float(kw.get("E", 1e-3)), int(kw.get("zeros", 16)),
            "no-regrid" not in kw, kw.get("mutate", ""), log=lambda m: print(m, flush=True),
            bh=float(kw.get("bh", BH_MU)), chunk=int(kw.get("chunk", CHUNK)), poke=float(kw.get("poke", 1.0)),
            **end_kw(kw),
            at=[float(v) for v in kw["at"].split(",")] if "at" in kw else ())
        save(kw["out"], meta, zs, snaps, hist, centre, fixed)
        print(json.dumps(meta))
        print("zeros", " ".join(f"{z:.10f}" for z in zs))
        if len(zs) > 2:
            print("Delta", " ".join(f"{v:.5f}" for v in half_periods(zs)))
        return 0
    if pos[:1] == ["bisect"]:
        more = dict(pair=kw.get("pair", "a"), E=float(kw.get("E", 1e-3)), zeros=int(kw.get("zeros", 40)),
                    **end_kw(kw))
        return bisect(kw["data"], float(kw["lo"]), float(kw["hi"]), kw["dir"], int(kw.get("procs", 11)),
                      float(kw.get("tol", 1e-14)), more)
    if pos[:1] == ["scan"]:
        more = dict(pair=kw.get("pair", "a"), E=float(kw.get("E", 1e-3)), zeros=int(kw.get("zeros", 40)),
                    **end_kw(kw))
        return scan(kw["data"], float(kw.get("lo", 0)), float(kw.get("hi", 0)), int(kw.get("n", 17)), kw["dir"],
                    int(kw.get("procs", 11)), more, kw.get("like", ""),
                    [float(v) for v in kw["ps"].split(",")] if "ps" in kw else ())
    if pos[:1] == ["ab"]:
        rows = folder_rows(kw["a"]) + (folder_rows(kw["b"]) if "b" in kw else [])
        out = ab_grade(rows, kw.get("mutate", ""))
        return 1 if not out or any(out.values()) else 0
    if pos[:1] == ["mend"]:
        return 1 if mend(kw["ref"], kw["floor"], pos[1:], kw.get("mutate", "")) else 0
    if pos[:1] == ["ends"]:
        return endings(pos[1], kw["out"])
    if pos[:1] == ["relabel"]:
        return 1 if sum(relabel(d, kw.get("mutate", "")) for d in pos[1:]) else 0
    if pos[:1] == ["analyze"]:
        o = analyze(pos[1], pos[2:])
        print(f"{o['folder']}: p* {o['pstar']!r} +- {o['width'] / 2:.1e}, {len(o['zeros'])} shared zeros, T* {o['tstar']:.10f}")
        print("  half-echo periods", " ".join(f"{v:.5f}" for v in o["half_periods"]))
        print("  full-echo periods", " ".join(f"{v:.5f}" for v in o["full_periods"]))
        print(f"  departure: -ln(T* - t) = c + {o['gamma_fit']:.4f} ln(1/|p - p*|), {o['gamma_points']} runs, "
              f"rms {o['gamma_spread']:.3f}")
        for u in o["undecided"]:
            print(f"  stopped at p = {u['p']!r} ({u['outcome']} {u['why']}), t = {u['t_end']:.8f}, {u['zeros']} zeros, "
                  f"2m/r {u['max_mu']:.4f}; "
                  f"reached lo {o['lo']!r} hi {o['hi']!r}")
        print(f"  {o['verdict']}: {said(o['changes'], o['changes_within_rounding'])}, {o['runs']} runs; the smallest scale of the ten closest "
              f"runs is under that {RACE_FAR:.0e} times farther by "
              + ", ".join(f"{v:.3g} ({k})" for k, v in o["scale_fall"].items()))
        for side, rows in o["last"].items():
            print(f"  {side}: p, time, smallest scale, deep 2m/r")
            for p, t, smin, mu, why in rows:
                print(f"    {p!r:24s} {t:.10f} {smin:.3e} {mu:.4f} {why}")
        for c in o["controls"]:
            print(f"  off by {c['p'] - o['pstar']:+.1e}: {c['outcome']}, {c['zeros']} zeros, {c['shared_zeros']} shared, periods "
                  + " ".join(f"{v:.4f}" for v in c["full_periods"]))
        return 0
    if pos[:1] == ["table"]:
        table(pos[1], kw.get("out", os.path.join(HERE, "data", "near_tuned.csv")))
        return 0
    if pos[:1] == ["check"]:
        return 1 if check(kw.get("csv") or os.path.join(HERE, "data", "near_tuned.csv"), kw.get("mutate", ""),
                          kw.get("part", "")) else 0
    if pos[:1] == ["dist"]:
        for p in pos[1:]:
            rows = dist(p, kw["s1"], kw["s2"], kw.get("like"), p[:-4] + ".dist.json")
            print(os.path.basename(p), " ".join(f"{r['d1']:.3f}/{r['d2']:.3f}" for r in rows))
        return 0
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
