#!/usr/bin/env python3
"""Count the zeros of the M = 3 selection multiplier on one continuous sheet of S_3's roots (#1076).

At fixed (A, wf) the inner condition S_3 = 0 can have two roots F_3, so R_1 on the solution surface is two-valued
there, and argcount's nearest-stored-root seed rule jumps between the roots along a boundary. This driver keeps
argcount.py unchanged and follows one sheet by continuation: the seed of a point is the F_3 of its neighbours on the
same sheet, a piece of an edge is bisected while F_3 changes by more than DELTA between its ends, and a solved point
that did not stay on the sheet is stored without value (design: raw-data repository, I1021-dh610/fu022mp_sheet_design).

    python3 sheetcount.py diag --out=DIR [--rows=0.23154321,0.24404321] [--procs=2] [--allow_unraw]
        det J_3, its smallest singular value and max |Y| along the L root of A = 3.7873456 to both ends
    python3 sheetcount.py repeat --raw=RAW --out=DIR [--allow_unraw] [--mutate=swap]
        both roots of A = 3.7873456 at the map's six two-root points, each by its own sheet's walk
    python3 sheetcount.py chain --raw=RAW --out=DIR [--allow_unraw]
        the sheet continuous with the known zero, followed to the box's north-west corner
    python3 sheetcount.py box --raw=RAW --out=DIR --sheet=L,R --quarter=NW,SW,SE [--anchors_extra=JSON] [--procs=N]
        one cell on one sheet: winding of R around the lifted boundary, leaf sum, zeros, or the broken edge and its cause
    python3 sheetcount.py csv --out=DIR --csv=solver/inner_stokes/sheetcount_box.csv
        sheetcount_box.csv from the box_*.json files of DIR (one row per cell and sheet)
    python3 sheetcount.py --selftest [--mutate=nearest|nocontinuity|noaccept|sheetmix|norefine]
RAW is the folder holding fu022mp_jump_map, fu022mp_jump_width and fu022mp_corner_r249 of the raw-data repository.
DIR is a task folder of the raw-data repository, or --allow_unraw. The code needs float64 only.
"""
import argparse
import contextlib
import io
import json
import math
import os
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import argcount as AC                                                     # noqa: E402

R1 = 0.249                                  # xi1 of the continuation's end (start 0.25, one step of 0.001; #1076)
BOUNDS = dict(rhs=2.4e6, wall=3600.0, noise3=1e7)
A0 = 3.7873456                              # the edge where S_3 has two roots (the map, #1076)
KNOWN_ZERO = (2.726475886, 1.015603095)
KNOWN_F3 = 0.0055437129 - 0.0722097392j      # at xi1 0.2, points_M3_r0.2.jsonl of fu022mp_corner_r249


# ------------------------------------------------------------------------------------------- the sheet
DELTA = 0.01        # a piece of an edge is bisected while F_3 differs by more than this between its ends (the two
                    # roots differ by 0.034 to 0.077 along the shared edge, a sheet's own steps by 0.0005 to 0.03 per 0.0125)
TOL0 = 1e-3         # slack of the acceptance of a bisection midpoint
WALK_DF3 = 0.01    # a step of a refining walk lands within this of its prediction
REFINE_REACH = 0.1  # a refining walk starts at a valued point at most this far away
TOL_MAX = 0.02      # a point farther than this from its hint is refined, not accepted (the smallest gap between two
                    # roots of S_3 found so far is 0.034)


def accept_tol(jump):
    """how far a midpoint's F_3 may lie from the mean of its two ends and still be on their sheet: the curvature of the
    sheet over a piece makes the midpoint miss the mean by a fraction of the jump"""
    return min(TOL_MAX, 0.75 * jump + 3 * TOL0)
SMUT = set()        # selftest mutations: nearest, nocontinuity, noaccept, sheetmix, norefine


def f3_of(r):
    return complex(r["F3re"], r["F3im"])


class SheetMultiplier(AC.Multiplier):
    """argcount's Multiplier with the sheet's seed rule and acceptance: the seed of a point is its hint (the mean F_3
    of the ends of the piece it bisects, or the previous point of a walk) if it has one, else the F_3 of the nearest
    valued point of this pass's own cache or of the pass's anchors; a point solved from a hint whose F_3 lands farther
    than the hint's tolerance from it did not stay on the sheet, and is stored without value (the rejection is kept
    in CACHE.rej, so a reload keeps it)"""

    def __init__(self, M, cache, procs, anchors=None, mix=None, **kw):
        self.hint, self.anchor, self.mix, self.rejected = {}, {}, mix, {}
        self.walking, self.refined = False, set()
        for (A, wf), v in (anchors or {}).items():
            self.anchor[self.key((A, wf))] = (A, wf, v)
        self.rejfile = cache + ".rej" if cache else None
        self.accfile = cache + ".acc" if cache else None
        super().__init__(M, cache, procs, **kw)
        if self.rejfile and os.path.exists(self.rejfile):
            for line in open(self.rejfile):
                r = json.loads(line)
                k = self.key((r["A"], r["wf"]))
                if self.extra.get(k, {}).get("F3re") == r["F3re"]:
                    self._reject(k, r)

    def _reject(self, k, info):
        self.rejected[k] = info
        self.vals[k] = complex(float("nan"), float("nan"))
        self.extra[k] = dict(self.extra.get(k, {}), info="sheet reject", fix=None)

    def store(self, k, r):
        super().store(k, r)
        h = self.hint.get(k)
        if h is None or "noaccept" in SMUT or not AC.Multiplier.valued3(r) or not math.isfinite(r["F3re"]):
            return
        d = abs(f3_of(r) - complex(*h[0]))
        if d > h[1]:
            info = dict(A=k[0], wf=k[1], seed=list(h[0]), tol=h[1], dist=d, F3re=r["F3re"], F3im=r["F3im"])
            self._reject(k, info)
            if self.rejfile:
                with open(self.rejfile, "a") as fh:
                    fh.write(json.dumps(info) + "\n")
        elif self.accfile:
            with open(self.accfile, "a") as fh:
                fh.write(json.dumps(dict(A=k[0], wf=k[1], dist=d, tol=h[1], jump=h[2])) + "\n")

    def raw(self, pts):
        super().raw(pts)
        if self.walking or "norefine" in SMUT:
            return
        for p in pts:
            k = self.key(p)
            if k in self.rejected and k not in self.refined:
                self.refined.add(k)
                self.refine(p)

    def refine(self, p):
        """a point that landed beyond its tolerance is reached again by a walk from the nearest valued point, whose
        steps are halved until each lands within WALK_DF3 of its prediction; if the walk does not reach it the
        point stays rejected"""
        k, info = self.key(p), self.rejected[self.key(p)]
        cand = sorted((math.hypot(a - p[0], w - p[1]), (a, w)) for a, w, _ in self.seeders()
                      if self.f3((a, w)) is not None and (a, w) != tuple(p))
        if not cand or cand[0][0] > REFINE_REACH:
            return
        self.walking = True
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                reached, why, _ = walk(self, cand[0][1], p, h0=0.5 * cand[0][0] if cand[0][0] < 0.0125 else 0.0125,
                                       hmax=0.03, hmin=2e-4, dF3=WALK_DF3)
        finally:
            self.walking = False
        if self.f3(p) is None:
            self._reject(k, info)
        else:
            self.rejected.pop(k, None)

    def seeders(self):
        """(A, wf, F_3) of the points that may seed: this pass's valued points and anchors (not another pass's,
        unless a mutation mixes them in)"""
        pts = list(self.mix) if self.mix is not None and "sheetmix" in SMUT else []
        pts += [(k[0], k[1], f3_of(r)) for k, r in self.extra.items()
                if "F3re" in r and math.isfinite(r["F3re"]) and AC.Multiplier.valued3(r)]
        return pts + list(self.anchor.values())

    def seed(self, p):
        """the hint if the point has one; else the mean F_3 of the valued points within 1.5 times the nearest distance
        (a cell's centre gets the mean of its four corners), checked afterwards against TOL_MAX (one point alone
        is not checked)"""
        k = self.key(p)
        if k in self.hint and "nearest" not in SMUT:
            return self.hint[k][0]
        pts = self.seeders()
        if not pts:
            raise RuntimeError(f"no anchor or valued point to seed {p}")
        d = np.array([math.hypot(a - p[0], w - p[1]) for a, w, _ in pts])
        if "nearest" in SMUT:
            v = pts[int(np.argmin(d))][2]
            return (v.real, v.imag)
        use = [i for i in range(len(pts)) if d[i] <= 1.5 * d.min() + 1e-12]
        wt = np.array([1.0 / (d[i] + 1e-12) for i in use])
        v = complex(sum(w * pts[i][2] for w, i in zip(wt, use)) / wt.sum())
        spread = max((abs(pts[i][2] - pts[j][2]) for i in use for j in use), default=0.0)
        self.hint[k] = ((v.real, v.imag), TOL_MAX if len(use) > 1 else float("inf"), spread)
        return (v.real, v.imag)

    def f3(self, p):
        """F_3 at a point with a value on this sheet, else None"""
        k = self.key(p)
        if k not in self.vals or not np.isfinite(self.vals[k]):
            return None
        return f3_of(self.extra[k])

    def seeded(self, p, F3, tol, jump=0.0):
        self.hint[self.key(p)] = ((F3.real, F3.imag), tol, jump)


LAST = []             # the counters made by count(), for the reports


class SheetCounter(AC.Counter):
    """argcount's Counter with the continuity rule: a piece of an edge is bisected also while the F_3 of its ends differ
    by more than DELTA, down to hmin (a piece that stays above DELTA there is a sheet break: the edge is unresolved),
    and the midpoint is seeded with the mean of F_3 of the ends. why[edge] says why an unresolved edge is"""

    def __init__(self, F, dphi, hmin):
        super().__init__(F, dphi, hmin)
        self.delta = float("inf") if "nocontinuity" in SMUT else DELTA
        self.why, self.jumps = {}, {}
        LAST.append(self)

    def prefetch(self, pairs):
        F = self.F
        act = {}
        for p, q in pairs:
            key = (F.key(p), F.key(q))
            rkey = (key[1], key[0])
            if not (key in self.edges or rkey in self.edges or key in act or rkey in act):
                act[key] = [[p, q], True, None]
        while act:
            F.raw([x for pts, _, _ in act.values() for x in pts])
            for key in list(act):
                pts, ok, why = act[key]
                vals = [F(x) for x in pts]
                f3s = [F.f3(x) for x in pts]
                new, bad = [pts[0]], False
                for i in range(len(pts) - 1):
                    a, b = vals[i], vals[i + 1]
                    step = AC.wrap(math.atan2(b.imag, b.real) - math.atan2(a.imag, a.real)) if (
                        np.isfinite(a) and np.isfinite(b)) else float("nan")
                    L = math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1])
                    jump = abs(f3s[i + 1] - f3s[i]) if (f3s[i] is not None and f3s[i + 1] is not None) else float("nan")
                    if not math.isfinite(step):
                        ok = False
                        if why is None:
                            j = i if not np.isfinite(a) else i + 1
                            why = f"no value at A {pts[j][0]:.7f} wf {pts[j][1]:.8f}: " + F.note(F.extra[F.key(pts[j])])
                    elif not (abs(step) < self.dphi) or jump > self.delta:
                        if L > self.hmin:
                            mid = ((pts[i][0] + pts[i + 1][0]) / 2, (pts[i][1] + pts[i + 1][1]) / 2)
                            if math.isfinite(jump):
                                F.seeded(mid, (f3s[i] + f3s[i + 1]) / 2, accept_tol(jump), jump)
                            new.append(mid)
                            bad = True
                        else:
                            ok = False
                            if why is None:
                                why = (f"sheet break at A {pts[i][0]:.7f} wf {pts[i][1]:.8f}: F_3 steps by {jump:.4f} over "
                                       f"{L:.1e}" if jump > self.delta else
                                       f"phase step {step:.3f} over {L:.1e} at A {pts[i][0]:.7f} wf {pts[i][1]:.8f}")
                    new.append(pts[i + 1])
                if bad:
                    act[key] = [new, ok, why]
                    continue
                steps = [AC.wrap(math.atan2(b.imag, b.real) - math.atan2(a.imag, a.real)) for a, b in zip(vals[:-1], vals[1:])]
                fin = [abs(v) for v in vals if np.isfinite(v)]
                self.jumps[key] = max([abs(f3s[i + 1] - f3s[i]) for i in range(len(pts) - 1)
                                       if f3s[i] is not None and f3s[i + 1] is not None], default=float("nan"))
                self.edges[key] = (sum(steps), sum(abs(s) for s in steps), min(fin) if fin else float("nan"),
                                   ok and all(map(np.isfinite, vals)))
                if not self.edges[key][3]:
                    self.why[key] = why or "no value"
                del act[key]

    def why_of(self, p, q):
        k = (self.F.key(p), self.F.key(q))
        return self.why.get(k) or self.why.get((k[1], k[0]))


def walk(F, a, b, h0=0.0125, hmax=0.03, hmin=2e-4, dF3=DELTA, log=print):
    """follow the sheet along the straight line from a (a point with a value) to b: each new point is seeded with F_3
    of the previous one, extrapolated by the last step's slope, and accepted when it lands within dF3 of that seed
    (a point farther is stored without value and the step halved); returns (reached, cause, points)"""
    L = math.hypot(b[0] - a[0], b[1] - a[1])
    u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L) if L > 0 else (0.0, 0.0)
    s, h, prev, slope, pts = 0.0, min(h0, L), F.f3(a), 0j, []
    if prev is None and F.key(a) in F.anchor:
        F.seeded(a, F.anchor[F.key(a)][2], dF3)
        F.raw([a])
        prev = F.f3(a)
    if prev is None:
        return False, f"no value at the start A {a[0]:.7f} wf {a[1]:.8f}", pts
    while s < L - 1e-12:
        step = min(h, L - s)
        t = s + step
        p = b if L - t < 1e-12 else (round(a[0] + u[0] * t, 9), round(a[1] + u[1] * t, 9))
        k = F.key(p)
        if F.f3(p) is not None:
            g = F.f3(p)
            ok = g is not None and abs(g - (prev + slope * step)) <= dF3 + TOL0
        else:
            for d in (F.vals, F.extra, F.rejected):
                d.pop(k, None)
            guess = prev + slope * step
            F.seeded(p, guess, dF3)
            F.raw([p])
            g = F.f3(p)
            ok = g is not None
        if ok:
            slope = (g - prev) / step
            s, prev = t, g
            pts.append(p)
            h = min(hmax, 2 * step)
            continue
        log(f"  walk: step {step:.5f} to A {p[0]:.7f} wf {p[1]:.8f} failed: "
            + (F.note(F.extra[k]) if F.extra[k].get("info") != "sheet reject" else f"left the sheet (F_3 {F.rejected[k]['dist']:.4f} from its seed)"))
        h = step / 2
        if h < hmin:
            return False, f"no step above {hmin:g} from A {a[0] + u[0] * s:.7f} wf {a[1] + u[1] * s:.8f}", pts
    return True, None, pts


# ------------------------------------------------------------------------------------------- diagnostic
def solve(A, wf, seed, r1=R1, bounds=BOUNDS):
    """argcount's f_M3 at one point from a given F_3 seed, as a cache record (or None without a value)"""
    r = AC.f_M3(((A, wf), tuple(seed), r1, True, bounds))
    rec = dict(A=A, wf=wf, re=r[0], im=r[1], info=r[2], r1=r1, F3re=r[3], F3im=r[4], ymax=r[5], sig=r[6])
    if len(r) > 7:
        rec["fix"] = r[7]
    return rec


def jac3(A, wf, F3, r1=R1, hrel=1e-4):
    """J_3 = d r_3 / d v at v = (-2 Im F_3, 2 Re F_3) by central differences at the step hrel |v| (the step of
    argcount's _refine3), the 2 x 2 block of the residual's last two rows; max |Y| of the path of the residual at v"""
    I = AC._probe_inner_np()
    v = np.array([-2 * F3.imag, 2 * F3.real])
    h = hrel * max(float(np.abs(v).max()), 1e-3)
    J = np.column_stack([(AC._res3(I, A, wf, v + h * e, r1) - AC._res3(I, A, wf, v - h * e, r1))[2:] / (2 * h)
                         for e in np.eye(2)])
    r = AC._res3(I, A, wf, v, r1)
    return J, float(np.abs(r[2:]).max()), float(AC._PATH.get("ymax", float("nan")))


def jac_stats(A, wf, F3, r1=R1):
    """det J_3, singular values of J_3 (at two difference steps, as a check of the noise), |r_3|, max |Y|"""
    J, r3, ym = jac3(A, wf, F3, r1)
    J2, _, _ = jac3(A, wf, F3, r1, hrel=1e-3)
    sv = np.linalg.svd(J, compute_uv=False)
    sv2 = np.linalg.svd(J2, compute_uv=False)
    return dict(det=float(np.linalg.det(J)), det_h1e3=float(np.linalg.det(J2)), smin=float(sv[1]), smax=float(sv[0]),
                smin_h1e3=float(sv2[1]), smax_h1e3=float(sv2[0]), r3=r3, ymax_path=ym)


def follow_row(A_start, wf, F3_start, direction, h0, hmin, amax, dF3, log, r1=R1):
    """follow the root of S_3 from (A_start, wf) in A (direction +-1): the step h is halved while the solve has no
    value or lands more than dF3 from the previous root; ends at the first step below hmin, or at amax from the start.
    Returns the list of points (valued, with jac_stats), and the end cause"""
    pts, A, F3, h = [], A_start, F3_start, h0
    while True:
        An = round(A + direction * h, 7)
        if abs(An - A_start) > amax + 1e-9:
            return pts, "amax"
        rec = solve(An, wf, (F3.real, F3.imag), r1)
        ok = AC.Multiplier.valued3(rec) and math.isfinite(rec["F3re"])
        F3n = complex(rec["F3re"], rec["F3im"]) if ok else None
        jump = abs(F3n - F3) if ok else float("nan")
        if ok and jump <= dF3:
            st = jac_stats(An, wf, F3n, r1)
            rec.update(st, step=h, jump=jump)
            pts.append(rec)
            log(f"  wf {wf:.8f} A {An:.7f}: F3 {F3n:.6f}, |dF3| {jump:.4f}, det J_3 {st['det']:.4g}, smin {st['smin']:.4g},"
                f" smax {st['smax']:.4g}, max|Y| {st['ymax_path']:.4g}, |r3| {st['r3']:.2g}")
            A, F3 = An, F3n
            h = min(h0, 2 * h)
            continue
        cause = "no value" if not ok else f"left the root by {jump:.4f}"
        log(f"  wf {wf:.8f} A {An:.7f}: {cause} (step {h:.5f}); " + AC.Multiplier(3, None, 1).note(rec))
        pts.append(dict(A=An, wf=wf, valued=False, cause=cause, step=h, rec=rec))
        h /= 2
        if h < hmin:
            return pts, cause


def edge_root(path, w, A=A0):
    rows = [json.loads(l) for l in open(path) if l.strip()]
    r = [x for x in rows if abs(x["A"] - A) < 1e-9 and abs(x["wf"] - w) < 1e-9][-1]
    assert AC.Multiplier.valued3(r), (path, w)
    return complex(r["F3re"], r["F3im"])


def diag_one(job):
    """one row, both directions, from the L root of the map at (A0, wf)"""
    wf, Lpath, h0, hmin, amax, dF3 = job
    out = []
    F3 = edge_root(Lpath, wf)
    t = time.time()
    msgs = []
    log = lambda s: (msgs.append(s), print(s, flush=True))
    st = jac_stats(A0, wf, F3)
    log(f"  wf {wf:.8f} A {A0:.7f}: start, F3 {F3:.6f}, det J_3 {st['det']:.4g}, smin {st['smin']:.4g}, max|Y| {st['ymax_path']:.4g}")
    out.append(dict(A=A0, wf=wf, F3re=F3.real, F3im=F3.imag, dir=0, **st))
    ends = {}
    for d in (-1, +1):
        pts, why = follow_row(A0, wf, F3, d, h0, hmin, amax, dF3, log)
        for p in pts:
            p["dir"] = d
            out.append(p)
        ends[d] = why
    return dict(wf=wf, points=out, ends=ends, cpu=time.time() - t)


def diag(a):
    from raw_out import require_raw
    out = os.path.join(a.out, "diag_detj3.jsonl")
    require_raw(out, allow=a.allow_unraw)
    os.makedirs(a.out, exist_ok=True)
    rows = [float(x) for x in a.rows.split(",")]
    jobs = [(w, os.path.join(a.maps, "m3", "points_M3_r0.249_L.jsonl"), a.h0, a.hmin, a.amax, a.dF3)
            for w in rows]
    if a.procs > 1:
        import multiprocessing as mp_
        with mp_.get_context("spawn").Pool(min(a.procs, len(jobs))) as pool:
            res = pool.map(diag_one, jobs)
    else:
        res = list(map(diag_one, jobs))
    with open(out, "w") as fh:
        for r in res:
            fh.write(json.dumps(r) + "\n")
    for r in res:
        print(f"row wf {r['wf']:.8f}: {len(r['points'])} points, ends {r['ends']}, {r['cpu']:.0f} s")
    return 0


# ------------------------------------------------------------------------------------------- real data
QUARTERS = dict(NW=((3.6623456, 3.7873456), (0.25654321, 0.30654321)), NE=((3.7873456, 3.9123456), (0.25654321, 0.30654321)),
                SW=((3.6623456, 3.7873456), (0.20654321, 0.25654321)), SE=((3.7873456, 3.9123456), (0.20654321, 0.25654321)))
GAP_L, GAP_R = 0.239868405312, 0.239874508828
SIX = [0.21904321, 0.23154321, GAP_L, GAP_R, 0.24404321, 0.25654321]       # the two-root points of A0 in the map
TOL_REPEAT = 1e-4
RAW_NAMES = ("fu022mp_jump_map", "fu022mp_jump_width", "fu022mp_corner_r249")


def read_rows(path):
    return [json.loads(l) for l in open(path) if l.strip()] if os.path.exists(path) else []


def valued_rows(path, sheet=None):
    """the valued M = 3 rows of a points file by key (the last row of a key wins); a map file holds the forced pass
    'L' or 'R', the corner file the recount's own (named by sheet None)"""
    out = {}
    for r in read_rows(path):
        if AC.Multiplier.valued3(r) and math.isfinite(r.get("F3re", float("nan"))) and r.get("r1") == R1:
            out[AC.Multiplier.key((r["A"], r["wf"]))] = r
    return out


def anchor_sources(raw, sheet, extra=None):
    """F_3 of this sheet at the points where the map's forced passes found it (the forced seed of the pass L or R),
    then the recount's own points at 0.249 (one root there, at the upper corners)"""
    src = {}
    for name, f in (("fu022mp_corner_r249", "points_M3_r0.249.jsonl"),
                    ("fu022mp_jump_map", f"points_M3_r0.249_{sheet}.jsonl"),
                    ("fu022mp_jump_width", f"points_M3_r0.249_{sheet}.jsonl")):
        src.update(valued_rows(os.path.join(raw, name, "m3", f)))
    out = {k: complex(r["F3re"], r["F3im"]) for k, r in src.items()}
    for A, wf, re_, im in (json.load(open(extra)) if extra else {}).get(sheet, []):
        out[AC.Multiplier.key((A, wf))] = complex(re_, im)
    return out


def find_raw(a):
    if not a.raw:
        raise SystemExit("--raw=DIR (the folder that holds fu022mp_jump_map, fu022mp_jump_width and fu022mp_corner_r249)")
    return a.raw


def new_pass(a, sheet, name, anchors, mix=None):
    from raw_out import require_raw
    os.makedirs(a.out, exist_ok=True)
    cache = os.path.join(a.out, f"points_M3_r{R1}_{name}.jsonl")
    require_raw(cache, allow=a.allow_unraw)
    return SheetMultiplier(3, cache, a.procs, r1=R1, ymax=1e2, m3fix=True, bounds=BOUNDS, anchors=anchors, mix=mix)


def repeat(a):
    """each sheet pass, from its own gap point, along A = A0 to the other five two-root points: F_3 within 1e-4 of the
    map's root of that sheet (--mutate=swap compares with the other sheet's)"""
    raw = find_raw(a)
    sheets = a.sheet.split(",")
    ok = True
    for sheet in sheets:
        maproot = {}
        for name in ("fu022mp_jump_map", "fu022mp_jump_width"):
            maproot.update(valued_rows(os.path.join(raw, name, "m3", f"points_M3_r0.249_{sheet}.jsonl")))
        start = AC.Multiplier.key((A0, GAP_L if sheet == "L" else GAP_R))
        want = lambda w: maproot[AC.Multiplier.key((A0, w))]
        if a.mutate == "swap":
            other = {"L": "R", "R": "L"}[sheet]
            mo = {}
            for name in ("fu022mp_jump_map", "fu022mp_jump_width"):
                mo.update(valued_rows(os.path.join(raw, name, "m3", f"points_M3_r0.249_{other}.jsonl")))
            want = lambda w, mo=mo: mo[AC.Multiplier.key((A0, w))]
        anc = {start: complex(maproot[start]["F3re"], maproot[start]["F3im"])}
        F = new_pass(a, sheet, f"repeat_{sheet}", anc)
        rows = []
        for leg in ([GAP_L, 0.24404321, 0.25654321], [GAP_L, 0.23154321, 0.21904321]):
            if sheet == "R":
                leg = [GAP_R] + leg[1:]
            for w0, w1 in zip(leg[:-1], leg[1:]):
                reached, why, _ = walk(F, (A0, w0), (A0, w1), h0=a.h0, hmax=a.h0, dF3=a.dF3)
                g = F.f3((A0, w1)) if reached else None
                r = want(w1)
                d = abs(g - complex(r["F3re"], r["F3im"])) if g is not None else float("nan")
                good = d < TOL_REPEAT
                ok &= good
                rows.append(dict(sheet=sheet, wf=w1, F3=None if g is None else [g.real, g.imag], map=[r["F3re"], r["F3im"]],
                                 diff=d, reached=reached, cause=why, ok=good))
                print(f"repeat sheet {sheet} A {A0} wf {w1:.8f}: F_3 {g}, map {complex(r['F3re'], r['F3im']):.6f}, "
                      f"|diff| {d:.2e}: {'PASS' if good else 'FAIL'}", flush=True)
        json.dump(rows, open(os.path.join(a.out, f"repeat_{sheet}.json"), "w"), indent=1)
    return 0 if ok else 1


def chain(a):
    """follow the sheet from the known zero's neighbourhood to the box by a polyline: the step is at most --h0, and a
    point that leaves the extrapolated F_3 by more than --dF3 gets no value and the step is halved"""
    raw = find_raw(a)
    zero = KNOWN_ZERO
    start = (round(zero[0] + a.start_offset[0], 7), round(zero[1] + a.start_offset[1], 7))
    z = KNOWN_F3 * start[0] / zero[0]
    F = new_pass(a, "chain", "chain", {start: z})
    F.raw([start])
    f0 = F.f3(start)
    print(f"chain start {start}: F_3 {f0}, seed {z:.6f}", flush=True)
    if f0 is None:
        print("chain: the start point has no value: " + F.note(F.extra[F.key(start)]))
        return 1
    way = [start] + [tuple(map(float, w.split(":"))) for w in a.waypoints.split(",")]
    labels = {sh: anchor_sources(raw, sh) for sh in ("L", "R")}
    rows, ok = [], True
    for p, q in zip(way[:-1], way[1:]):
        reached, why, pts = walk(F, p, q, h0=a.h0, hmax=a.h0, dF3=a.dF3)
        g = F.f3(q) if reached else None
        near = {}
        for sh, d in labels.items():
            v = d.get(F.key(q))
            near[sh] = None if (v is None or g is None) else abs(v - g)
        rows.append(dict(a=list(p), b=list(q), reached=reached, cause=why, points=len(pts), F3=None if g is None else [g.real, g.imag],
                         dist_to_map=near))
        print(f"chain leg {p} -> {q}: {'reached' if reached else 'STOPPED: ' + str(why)}, {len(pts)} points, F_3 {g}, "
              f"distance to the map's L {near['L']}, R {near['R']}", flush=True)
        ok &= reached
        if not reached:
            break
    json.dump(rows, open(os.path.join(a.out, "chain.json"), "w"), indent=1)
    return 0 if ok else 1


def accept_stats(F, ct):
    """the largest F_3 step between neighbours on the resolved edges, and over the points this run accepted from a hint:
    how many, the largest distance from the hint, and how many lie beyond the limit of 0.5 jump + 1e-3 that a hint
    had before the limit was loosened"""
    acc = [json.loads(line) for line in open(F.accfile)] if F.accfile and os.path.exists(F.accfile) else []
    steps = [v for k, v in ct.jumps.items() if k in ct.edges and ct.edges[k][3] and math.isfinite(v)]
    return dict(max_edge_step=max(steps, default=None), accepted_hinted=len(acc),
                max_hint_dist=max((r["dist"] for r in acc), default=None),
                beyond_old_limit=[r for r in acc if r["jump"] > 0 and r["dist"] > 0.5 * r["jump"] + 1e-3])


def box(a):
    raw = find_raw(a)
    sheets, quarters = a.sheet.split(","), a.quarter.split(",")
    anchors_all = {sh: anchor_sources(raw, sh, a.anchors_extra) for sh in sheets}
    pas = []
    for sheet in sheets:
        for qn in quarters:
            (x0, x1), (y0, y1) = QUARTERS[qn]
            cs = AC.Counter.corners(x0, x1, y0, y1)
            anc = {c: anchors_all[sheet][AC.Multiplier.key(c)] for c in cs if AC.Multiplier.key(c) in anchors_all[sheet]}
            missing = [c for c in cs if c not in anc]
            row = dict(cell=qn, sheet=sheet, anchors=len(anc), missing=missing)
            tag = f"{sheet}_{qn}"
            if missing and not a.force:
                row.update(status="unresolved", broken=f"corner {missing[0]} has no value on sheet {sheet}", winding=None, zeros=None)
                print(f"box {tag}: {row['broken']}", flush=True)
                json.dump(row, open(os.path.join(a.out, f"box_{tag}.json"), "w"), indent=1)
                continue
            F = new_pass(a, sheet, tag, anc)
            pas.append(F)
            AC.Counter = SheetCounter
            t = time.time()
            res = AC.count(F, ((x0, x1), (y0, y1)), 1, 1, off=(0.0, 0.0))
            ct = LAST[-1]
            why = []
            for L in res["unresolved"]:
                for e in ct.cell_edges(*L):
                    if not ct.edge(*e)[3]:
                        why.append(dict(cell=L, edge=[list(e[0]), list(e[1])], cause=ct.why_of(*e)))
            zeros = [dict(W=z["W"], A=z["located"]["A"], wf=z["located"]["wf"], F3=None if F.f3((z["located"]["A"], z["located"]["wf"])) is None
                          else [F.f3((z["located"]["A"], z["located"]["wf"])).real, F.f3((z["located"]["A"], z["located"]["wf"])).imag]) if z["located"]
                     else dict(W=z["W"], cell=z["cell"], located=None) for z in res["zeros"]]
            row.update(status="resolved" if not res["unresolved"] else "unresolved", broken=why, winding=res["boundary_winding"],
                       leaf_sum=res["leaf_sum"], zeros=zeros, nleaves=res["nleaves"], npoints=res["npoints"],
                       rejected=len(F.rejected), refined=len(F.refined), seconds=time.time() - t, **accept_stats(F, ct))
            json.dump(row, open(os.path.join(a.out, f"box_{tag}.json"), "w"), indent=1, default=str)
            print(f"box {tag}: {row['status']}, boundary winding {res['boundary_winding']}, leaf sum {res['leaf_sum']}, zeros "
                  f"{len(zeros)}, points {res['npoints']}, {time.time() - t:.0f} s", flush=True)
    for F in pas:
        F.close()
    return 0


CSV_FIELDS = ["cell", "sheet", "status", "broken_edge", "winding", "zeros"]


def write_csv(a):
    """sheetcount_box.csv from the box_*.json files of --out: one row per (cell, sheet)"""
    rows = []
    for f in sorted(os.listdir(a.out)):
        if not (f.startswith("box_") and f.endswith(".json")):
            continue
        r = json.load(open(os.path.join(a.out, f)))
        b = r["broken"]
        if isinstance(b, list):
            b = "; ".join(f"{e['cause']}" for e in b[:2]) if b else ""
        zs = r.get("zeros")
        done = r["status"] == "resolved"
        wind = r.get("winding")
        rows.append([r["cell"], r["sheet"], r["status"], b, f"{wind:.6g}" if done and wind is not None else "",
                     "" if not done else ";".join(f"({z['A']:.6f} {z['wf']:.8f} W{z['W']:+d})" if "A" in z
                                                  else f"(not located W{z['W']:+d})" for z in zs or []) or "none"])
    import csv
    with open(a.csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(CSV_FIELDS)
        w.writerows(rows)
    print(f"{len(rows)} rows to {a.csv}")
    return 0


# ------------------------------------------------------------------------------------------- selftest
GAP = 0.06 + 0.03j
_TMP = tempfile.TemporaryDirectory()


def _tmp():
    return os.path.join(_TMP.name, f"c{len(os.listdir(_TMP.name))}.jsonl")


class Planted:
    """a planted S_3: two roots at every point, rootL(A, wf) and rootL + GAP, each with its own multiplier R with known
    zeros; the solve returns the root nearest its seed (a Newton solve in that root's basin), as f_M3's record"""
    def __init__(self, zl, zr, bump=0.0):
        self.zs = dict(L=zl, R=zr)
        self.trap = None
        self.bump = bump

    def root_l(self, A, wf):
        return complex(-0.03 + 0.5 * (A - 0.2) + self.bump * math.exp(-((A - 0.2) / 0.04) ** 2), -0.5 + 0.3 * (wf - 0.2))

    def roots(self, A, wf):
        return dict(L=self.root_l(A, wf), R=self.root_l(A, wf) + GAP)

    def R(self, sheet, A, wf):
        v = complex(1.0, 0.3) * np.exp(complex(0.4 * A, 1.7 * wf))
        for a, w, sgn in self.zs[sheet]:
            d = complex(A - a, 2 * (wf - w))
            v *= d if sgn > 0 else d.conjugate()
        return v

    def __call__(self, args):
        (A, wf), seed = args[0], complex(*args[1])
        rt = self.roots(A, wf)
        sheet = min(rt, key=lambda n: abs(rt[n] - seed))
        if self.trap is not None and self.trap(A, wf):
            sheet = "R"
        v, F = self.R(sheet, A, wf), rt[sheet]
        return [v.real, v.imag, 1e-12, F.real, F.imag, 1.0, 1e-20, dict(ok=True, trail=[0.25])]


BOX = ((0.0, 0.4), (0.1, 0.3))
ZL, ZR = [(0.12, 0.17, +1)], [(0.27, 0.22, -1)]


def planted_pass(P, sheet, mix=None, anchors=True, multiplier=None):
    A0_, A1_ = BOX[0]
    W0_, W1_ = BOX[1]
    pts = [(a, w) for a in BOX[0] for w in BOX[1]]
    anc = {p: P.roots(*p)[sheet] for p in pts} if anchors else None
    F = multiplier or SheetMultiplier(3, _tmp(), 1, r1=R1, ymax=1e2, m3fix=True, anchors=anc, mix=mix)
    AC.Counter = SheetCounter
    res = count_quiet(F)
    return F, res


def count_quiet(F):
    with contextlib.redirect_stdout(io.StringIO()):
        return AC.count(F, BOX, 1, 1, off=(0.0, 0.0))


def zeros_of(res):
    return sorted((round(z["located"]["A"], 3), round(z["located"]["wf"], 3), z["W"]) for z in res["zeros"] if z["located"])


def selftest_two_sheets(mutate):
    P = Planted(ZL, ZR)
    AC.f_M3 = P
    SMUT.clear()
    if mutate:
        SMUT.add(mutate)
    ok = True
    FR, rr = planted_pass(P, "R")
    mix = [(k[0], k[1], f3_of(r)) for k, r in FR.extra.items() if "F3re" in r]
    FL, rl = planted_pass(P, "L", mix=mix)
    wantL, wantR = [(a, w, s) for a, w, s in ZL], [(a, w, s) for a, w, s in ZR]
    got = dict(L=(zeros_of(rl), rl), R=(zeros_of(rr), rr))
    for name, want in (("L", wantL), ("R", wantR)):
        z, r = got[name]
        good = z == sorted(want) and not r["unresolved"] and round(r["boundary_winding"]) == want[0][2]
        print(f"selftest sheet {name}: planted {sorted(want)}; found {z}; boundary winding {r['boundary_winding']:.3f}; "
              f"unresolved {len(r['unresolved'])}; points {r['npoints']}: {'PASS' if good else 'FAIL'}")
        ok &= good
    return ok


def selftest_old_rule():
    """argcount's own rule on the planted two sheets must NOT return one sheet's planted zeros: the artifact"""
    P = Planted(ZL, ZR)
    AC.f_M3 = P
    SMUT.clear()
    AC.Counter = _ORIG_COUNTER
    F = AC.Multiplier(3, _tmp(), 1, r1=R1, ymax=1e2, m3fix=True)
    res = count_quiet(F)
    z = zeros_of(res)
    shows = z not in (sorted(ZL), sorted(ZR)) or bool(res["unresolved"])
    print(f"selftest old seed rule: found {z}, unresolved {len(res['unresolved'])}; the artifact "
          f"{'shows' if shows else 'does not show'}: {'PASS' if shows else 'FAIL'}")
    return shows


def selftest_accept(mutate):
    P = Planted(ZL, ZR)
    AC.f_M3 = P
    SMUT.clear()
    if mutate:
        SMUT.add(mutate)
    near, far = (0.2, 0.2), (0.3, 0.2)
    F = SheetMultiplier(3, _tmp(), 1, r1=R1, ymax=1e2, m3fix=True, anchors={(0.0, 0.2): P.roots(0.0, 0.2)["L"]})
    F.walking = True                                         # the acceptance alone, without the refining walk
    F.seeded(near, P.roots(*near)["L"] + 0.002, 0.005)       # within its tolerance: valued
    F.seeded(far, P.roots(*far)["L"] + 0.02, 0.005)          # the solve lands 0.02 from its seed: rejected
    with contextlib.redirect_stdout(io.StringIO()):
        F.raw([near, far])
    good = np.isfinite(F.vals[F.key(near)]) and not np.isfinite(F.vals[F.key(far)])
    print(f"selftest acceptance: point within the tolerance valued {np.isfinite(F.vals[F.key(near)])}, point beyond it "
          f"valued {np.isfinite(F.vals[F.key(far)])}: {'PASS' if good else 'FAIL'}")
    return good


def selftest_branch(mutate):
    """roots c +- 0.1 sqrt(z - z0), z0 inside the box: the roots swap on a loop round z0, so a lifted loop does not close;
    the anchors follow the loop from corner 0 and the last edge returns on the other root"""
    z0 = complex(0.18, 0.2)

    def roots(A, wf):
        s = 0.1 * np.sqrt(complex(A - z0.real, 2 * (wf - z0.imag)))
        return complex(-0.03, -0.5) + s, complex(-0.03, -0.5) - s

    def f(args):
        (A, wf), seed = args[0], complex(*args[1])
        rt = roots(A, wf)
        F = min(rt, key=lambda x: abs(x - seed))
        v = complex(1.0, 0.3) * np.exp(complex(0.4 * A, 1.7 * wf)) * (1 + 0.2 * F)
        return [v.real, v.imag, 1e-12, F.real, F.imag, 1.0, 1e-20, dict(ok=True, trail=[0.25])]

    AC.f_M3 = f
    SMUT.clear()
    if mutate:
        SMUT.add(mutate)
    c = AC.Counter.corners(BOX[0][0], BOX[0][1], BOX[1][0], BOX[1][1])
    loop = [c[i] for i in range(4)] + [c[0]]
    anc, cur = {}, roots(*c[0])[0]
    for (a, b), (a2, b2) in zip(loop[:-1], loop[1:]):
        for t in np.linspace(0, 1, 401)[1:]:
            rt = roots(a + t * (a2 - a), b + t * (b2 - b))
            cur = min(rt, key=lambda x: abs(x - cur))
        anc.setdefault((a2, b2), cur)
    anc[c[0]] = roots(*c[0])[0]
    F = SheetMultiplier(3, _tmp(), 1, r1=R1, ymax=1e2, m3fix=True, anchors=anc)
    AC.Counter = SheetCounter
    res = count_quiet(F)
    ct = LAST[-1]
    bad = [(e, ct.why_of(*e)) for e in ct.cell_edges(BOX[0][0], BOX[0][1], BOX[1][0], BOX[1][1]) if not ct.edge(*e)[3]]
    good = len(res["unresolved"]) == 1 and len(bad) == 1
    print(f"selftest loop that does not close: unresolved cells {len(res['unresolved'])}, broken edges "
          f"{[(e, w) for e, w in bad]}: {'PASS' if good else 'FAIL'}")
    return good


def selftest_refine(mutate):
    """a local bump of 0.03 in the L root at the middle of the box's A edges: the mean of the ends misses it by more
    than the tolerance, the midpoint is stored without value, and the edge is refined and resolved; without the
    refinement (--mutate=norefine) the edges stay unresolved"""
    global REFINE_REACH
    P = Planted(ZL, ZR, bump=0.03)
    AC.f_M3 = P
    SMUT.clear()
    if mutate:
        SMUT.add(mutate)
    keep, REFINE_REACH = REFINE_REACH, 0.5
    try:
        F, res = planted_pass(P, "L")
    finally:
        REFINE_REACH = keep
    good = not res["unresolved"] and zeros_of(res) == sorted(ZL) and len(F.refined) > 0
    print(f"selftest refine: points walked {len(F.refined)}, unresolved {len(res['unresolved'])}, zeros "
          f"{zeros_of(res)}: {'PASS' if good else 'FAIL'}")
    return good


def selftest_walk(mutate):
    """a walk along the planted L sheet with a step too big for the first prediction: the first steps land on the
    other root and are stored without value, the step halves, and the walk ends on the L root"""
    P = Planted(ZL, ZR)
    AC.f_M3 = P
    SMUT.clear()
    if mutate:
        SMUT.add(mutate)
    a, b = (0.4, 0.2), (0.0, 0.2)
    F = SheetMultiplier(3, _tmp(), 1, r1=R1, ymax=1e2, m3fix=True, anchors={a: P.roots(*a)["L"]})
    with contextlib.redirect_stdout(io.StringIO()):
        F.raw([a])
        reached, why, pts = walk(F, a, b, h0=0.2, hmax=0.2, dF3=0.02, log=lambda *x: None)
    g = F.f3(b)
    good = reached and g is not None and abs(g - P.roots(*b)["L"]) < 1e-9
    print(f"selftest walk: reached {reached}, end F_3 {g}, L root {P.roots(*b)['L']}, points rejected {len(F.rejected)}: "
          f"{'PASS' if good else 'FAIL'}")
    return good


_ORIG_COUNTER = AC.Counter


def selftest(mutate=None):
    ok = True
    ok &= selftest_old_rule()
    ok &= selftest_two_sheets(mutate)
    ok &= selftest_accept(mutate)
    ok &= selftest_branch(mutate)
    ok &= selftest_walk(mutate)
    ok &= selftest_refine(mutate)
    print(f"selftest{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def main():
    sys.path.append(os.path.join(HERE, "..", "..", "hp"))
    from raw_out import FLAG, HELP
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["diag", "repeat", "chain", "box", "csv"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--maps", default=None, help="the jump_width folder (its m3/ holds the L and R roots at A0)")
    ap.add_argument("--rows", default="0.23154321,0.24404321")
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--h0", type=float, default=0.008)
    ap.add_argument("--hmin", type=float, default=2e-4)
    ap.add_argument("--amax", type=float, default=0.1)
    ap.add_argument("--dF3", type=float, default=0.02)
    ap.add_argument("--raw", default=None, help="the folder holding fu022mp_jump_map, fu022mp_jump_width, fu022mp_corner_r249")
    ap.add_argument("--sheet", default="L,R", help="L, R or both, comma separated")
    ap.add_argument("--quarter", default="NW,SW,SE")
    ap.add_argument("--force", action="store_true", help="count a quarter whose corners lack an anchor (their seeds are then the nearest)")
    ap.add_argument("--start_offset", type=lambda x: tuple(map(float, x.split(","))), default=(0.0, 0.0))
    ap.add_argument("--waypoints", default="3.6623456:0.30654321,3.7873456:0.30654321,3.7873456:0.25654321")
    ap.add_argument("--csv", default=os.path.join(HERE, "sheetcount_box.csv"))
    ap.add_argument("--anchors_extra", default=None, help="JSON {sheet: [[A, wf, Re F_3, Im F_3], ...]}: anchors that replace "
                    "the map's at those points (a root found by `walk`)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    ap.add_argument("--mutate", default=None, choices=["nearest", "nocontinuity", "noaccept", "sheetmix", "norefine", "swap"])
    a = ap.parse_args()
    if a.selftest:
        return selftest(a.mutate)
    if a.mode == "diag":
        return diag(a)
    if a.mode in ("repeat", "chain", "box", "csv"):
        if a.mode != "csv" and not a.out:
            ap.error("--out")
        if a.mode == "csv":
            return write_csv(a)
        if a.mutate in ("nearest", "nocontinuity", "noaccept", "sheetmix", "norefine"):
            SMUT.add(a.mutate)
        return dict(repeat=repeat, chain=chain, box=box)[a.mode](a)
    ap.error("a mode or --selftest")


if __name__ == "__main__":
    sys.exit(main())
