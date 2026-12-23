"""A sector of the circle |x| = R with the contour of the lower lateral sum chosen by cells (#363, proof/P5_scope.md 7.12).

Continues a sector's tuned family (exact Jacobian, Hermite predictor, S_1 guard: `complex_amp_jac.walk_path`'s steps) along its ray to
|x| = R and then along the arc to the angle of the next sector, with two lateral-sum contours kept clear of every singularity:

    after each accepted point the BAND (half-width BAND r1, 0.015) round the lower sum's contour is tiled with small polar rectangles and the
    state is carried round each (`complex_amp_cells.band_status`): clear when every rectangle returns the state (mismatch < 1e-6) with a winding
    of Q that is an integer <= 0; the upper sum's contour (the arc at r1) is checked the same way. If the lower band is not clear, the cells of
    the region round the contour are mapped, the contours of a family (`complex_amp_cells.candidates`) are ranked by their clearance from every
    cell that is not clear, and the first whose band is clear, with the accepted point's root (the Newton step of the new contour from the
    accepted root under 1e-7: a pole between the two contours would move it by O(1)), is taken. If no contour of the family qualifies, the
    path leaves the circle (a detour: out or in by 0.5 or 1, along the circle for 0.08 rad, back); if that fails too, or the upper band is
    not clear, the run stops with that message and exits 1 (exit 0 only when the sector's arc is done).

    python3 complex_amp_sector.py go R K J FILE [--tmax=1100] [--dxmax=0.15] [--band=0.015] [--seed=FILE [--seedray]] [--rev] [--dx0=0.1]
        FILE = the sector's file (complex_amp_rays.py's records, or this script's); the last good record starts the walk, which appends to it;
        --seed=OTHER (FILE must not exist) starts the sector from the last records of OTHER, a neighbouring sector's arc end: a chain;
        with --rev the arc is run backwards, towards this sector's angle, from the last records of the seed (the arc end of the sector
        above, run backwards too) or, with --seedray, from the end of the ray of the NEXT sector's file.
        --r1const=R: the matching radius is R at every x (with r1_of(x) the root also moves with r1, which the stored du/dx does not carry: on
        sector 13 the Hermite predictor is then off by 1e-3 at a step of 0.009 and the step stays under 0.01);
        --detourarc=A: a run resumed off the circle (a detour was under way) goes A rad further along it, default 0.15, before it returns radially;
        every resume starts the leg again, so a detour of a run that is resumed often does not end: --detourarc=0 returns at once;
        --par2: the two lateral sums of each evaluation on two processes (a forked child computes the lower one): the same bits, 1.7 times faster
        (an evaluation of F and its Jacobian 5.8 s against 10.4 s, of F 4.3 s against 7.1 s, at sector 12, arg -1.43; complex_amp_sing.two_sides);
        --cap=C: the cap of the Newton step along the weak direction (default 0.3). The step there is noise (F's component along it is 1e-5 to
        1e-4 at a root to 1e-8) and the iterations wander along it: on sector 12 at arg -1.46 C = 1e-5 gives the same root to 7e-11 in 5 iterations (90 s)
        against 14 (416 s) at 0.3;
        --endarg=A: the arc ends at the angle A of x (rad) instead of at the sector's angle: a backward run meets a forward one at the same point;
        --maxpoints=N limits a pilot to N new accepted points and logs Newton steps. An incomplete sector still exits 1.
    python3 complex_amp_sector.py join R K DIR [--sectors=8,..,15] [--out=DATA_PREFIX]
        junctions of neighbouring sectors (F_+-3 bar 1e-6, S_1 bar 1e-2), the points of the circle reached, sup |S_1| and sup |G| over the
        points whose fit spread is under 10 % of |S_1| (and over all of them), and the Cauchy bound on sigma_k from it (exit 1 on a miss);
        --wrap=FILE0 (sector 0's file) adds the closure: the last sector's arc end against sector 0's ray end; --mirror=N adds the upper half's points from S_-1 of the lower half's (N processes);
        writes data/complex_amp_sector_points.csv, data/complex_amp_sector_junctions.csv, data/complex_amp_sector_summary.csv (DATA_PREFIX = --out, default
        ../../data/complex_amp_sector)
Mutations (each exit 1): go --mutate=band (no band check, so no contour is ever chosen: it stalls where one is needed), join --mutate=swap (F_3 and
F_-3 exchanged at the end of the first sector), symm --mutate=noswap (the mirror without the swap), known --mutate=shift (the point moved by 1e-3).
    go options (7.13): --r1scale=F (the matching radius is F r1_of(x); 0.9 on sector 14), --goal=G (the predictor error the step aims at; a
        step follows (G / error)^(1/4) between 0.4 and 1.5 times the last), --dxmax. The contour is chosen in the order: the one in use, small
        moves of it (each parameter by one and two grid steps), 7.11's contour, the family with a non-negative cell clearance by distance, and
        when none has one, those down to -0.04 by clearance; each by its band (1 s), at most 400 s a choice. After a failed attempt the
        contour is chosen at the predicted point before the next one. Hermite predictor from the records' du.
        Mutations: go --mutate=oldrule (7.12's choice: the 24 best by cell clearance only), --mutate=tangent (the 7.12 predictor: the tangent
        at the last point only), --mutate=nopre, --mutate=nocontrol (no step control)
    python3 complex_amp_sector.py r1test FILE K1,K2 --scale=1.0,0.9 [--csv=data/complex_amp_r1test.csv]
        tunes records K at scale * r1 from the record's root: F_+-3 and S_1 against the record's (exit 1 on a miss; --mutate=other compares with
        another point's record). Written with `r1test RAW/I363-circle2-sprite/R12K16/sector_R12_K16_{8,9}.jsonl 50 --scale=1.0,0.9` and `... _15.jsonl 50,75 ...`
    python3 complex_amp_sector.py r1ramp FILE K R1 --out=OUT [--steps=8]
        record K of FILE at the matching radius R1 by a ramp of r1 at fixed x (Newton at each step), written to OUT as one record: the junction
        of two walks that used different radii (`known OUT OTHER X_RE X_IM` compares it with the other walk's record at the same x);
        exit 1 when the ramp stops or the bands are not clear (--mutate=nostep: one jump)
    python3 complex_amp_sector.py stall FILE ARG [--mutate=tangent] [--csv=data/complex_amp_stall.csv]
        the tuning at R e^{i ARG} from the last records of FILE and, at the iterate it ends on, the Jacobian's singular values, the residual's
        noise as a Newton step, the bands and the error of S_1 from the step not taken (exit 1 when Newton does not converge). Written with
        `stall RAW/I363-circle2-sprite/R12K16/sector_R12_K16_14.jsonl -0.5401` and the same with `--mutate=tangent`
    python3 complex_amp_sector.py meet FILE_A FILE_B [--csv=..] [--tag=T]   two runs at the same points of the circle: F_+-3 and S_1 (exit 1 on a miss; --mutate=swap)
    python3 complex_amp_sector.py twocont FILE K [--csv=data/complex_amp_twocont.csv] [--tag=T]
                                                                    at record K: a second contour B of another clearance, with a clear band, and its Newton step from A's root
    python3 complex_amp_sector.py known NEW OLD X_RE X_IM          the records of two runs at one point: F_+-3 and S_1 (exit 1 on a miss; --mutate=shift)
    python3 complex_amp_sector.py symm FILE K ..                    the mirror conj x of records K: a root, and S_1(conj x) = conj S_-1(x) (exit 0)
"""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp as C             # noqa: E402
import complex_amp_jac as J         # noqa: E402
import complex_amp_rays as R        # noqa: E402
import complex_amp_sing as SG       # noqa: E402
import complex_amp_cells as CE      # noqa: E402

MUT = set()
PLAIN = [("start", 1.0), ("arc", 1.0, 0.0)]
BAND = 0.015
GOAL = 2e-5                  # the predictor error the step size aims at (relative)
R1SCALE = 1.0                 # the matching radius is R1SCALE r1_of(x) (`go --r1scale=`; 1 = as before)


DETARC = 0.15                 # `go --detourarc=A`: a run resumed off the circle goes A rad further along it before it returns (0: returns at once)
CAP = 0.3                     # `go --cap=C`: the largest relative Newton step along the weak direction (J.newton's cap)
R1CONST = None                # `go --r1const=R`: one matching radius all along the sector (u then depends on x alone, so its stored du/dx is the whole slope)


def R1S(x):
    if R1CONST is not None:
        return R1CONST
    return round(R1SCALE * C.r1_of(x), 6)


def du_of(q):
    """the record's du/dx (the Hermite predictor needs it at two points); `--mutate=tangent`: none, as the runs of 7.12 had (the tangent of the last point only)"""
    if "tangent" in MUT or "du" not in q:
        return None
    return np.array([complex(*q["du"][0]), complex(*q["du"][1])])


def c2(z):
    return [float(z.real), float(z.imag)]


class Contours:
    """the contour of the lower sum (a list of pieces as complex_amp_sing's spec) and the plain one of the upper sum"""

    def __init__(self, params=(1.0, 0.0, 1.0, 0.0)):
        self.params = tuple(params)
        self.apply()

    def apply(self):
        sp = CE.spec_of(*self.params)
        SG.CONTOUR.update(f=0.7, fu=1.0, beta=0.0, gam=0.0, spec=sp)
        self.spec = sp


def point_state(x, u, r1):
    A = np.sqrt(complex(x))
    return A, u[0] * A, u[1] * A


def check_bands(x, u, r1, cn, d=BAND):
    """('clear' | 'lower' | 'upper', details): the band of each sum's contour"""
    A, F3, Fm3 = point_state(x, u, r1)
    lo = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    sl, Wl, ml = CE.band_status(lo, cn.spec, d, -1)
    up = SG.Lateral(A, F3, Fm3, r1, +1, fa=0.7)
    su, Wu, mu = CE.band_status(up, PLAIN, d, +1)
    info = dict(lower=sl, lower_mm=ml, lower_W=Wl, upper=su, upper_mm=mu, upper_W=Wu)
    if su != "clear":
        return "upper", info
    if sl != "clear":
        return "lower", info
    return "clear", info


def choose_old(x, u, r1, cn, log, d=BAND, ntry=24, wide=(0.025,)):
    """the rule of 7.12 (`--mutate=oldrule`): map the cells round the contour at the accepted point and take a contour of the family with a clear band and the accepted root:
    the candidates in order of clearance from the cells (ties: nearest to the present contour); the first whose band is clear at the widest
    half-width of `wide` and whose Newton step from the accepted root is under 1e-7, else the first clear at d. A wider band is a margin
    for the poles' drift over the next steps"""
    A, F3, Fm3 = point_state(x, u, r1)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    rk = CE.rank_candidates(cm, cn.params, cmin=99.0)
    rk = sorted(rk, key=lambda r: (-round(r[1], 3), CE.param_dist(r[0], cn.params)))
    log(f"   cells: {cm.counts()}, {len(cm.poles)} poles, {cm.nloops} loops, {cm.sec:.0f} s; {len(rk)} candidates; present clearance "
        f"{CE.clearance_cells(CE.pieces(cn.spec, -1), *cm.blocked(), [p / r1 for p in cm.poles]):.3f}")
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    found = {}
    for params, cl in rk[:ntry]:
        sp = CE.spec_of(*params)
        for dd in wide + (d,):
            if dd in found:
                continue
            st, W, mm = CE.band_status(lat, sp, dd, -1)
            if st != "clear":
                if dd == wide[0]:
                    log(f"   candidate {params} clearance {cl:.3f}: band {st} at {dd} (mm {mm:.1e}, W {W:+.2f})")
                continue
            SG.CONTOUR.update(spec=sp)
            F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
            step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
            if step < 1e-7:
                found[dd] = (params, cl, step)
                break
            log(f"   candidate {params} clearance {cl:.3f}: refused, the root would move by {step:.1e} (a pole between the contours)")
            break
        if wide[0] in found:
            break
    for dd in wide + (d,):
        if dd in found:
            params, cl, step = found[dd]
            log(f"   contour {cn.params} -> {params}: cell clearance {cl:.3f}, band clear at {dd}, the root moves by {step:.1e}")
            cn.params = tuple(params)
            cn.apply()
            return True, dict(cl=cl, step=step, band=dd, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles if abs(p) < 1.3 * r1][:6])
    cn.apply()
    return False, dict(cl=rk[0][1] if rk else None, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles][:8])


STEPS = (0.05, 0.05, 0.02, 0.02)         # the family's grid steps of (p0, b1, Rb, b2): `complex_amp_cells.candidates`
LO, HI = (0.5, -0.6, 1.0, -0.4), (1.0, 0.1, 1.4, 0.0)      # the family's ranges
HAND = (0.7, -0.25, 1.08, -0.06)         # 7.11's contour, picked by hand for the stall at -2.10
BUDGET = 400.0                           # seconds a choice may spend on bands (1 s each)


def candidate_order(cur, rows):
    """the order in which contours are tried: (1) the one in use, (2) small moves of it, each parameter by one and then two steps of the
    family's grid, both ways, (3) 7.11's contour, (4) the rest of the family, nearest to the contour in use first (the rows are
    (params, cell clearance), already limited to clearance >= 0). Returns [(params, label)]"""
    seen, out = set(), []

    def add(p, lab):
        p = tuple(round(float(v), 4) for v in p)
        if p not in seen:
            seen.add(p)
            out.append((p, lab))
    add(cur, "in use")
    for mult in (1, 2):
        for i in range(4):
            for sg in (-1, 1):
                q = list(cur)
                q[i] = q[i] + sg * mult * STEPS[i]
                if LO[i] - 1e-9 <= q[i] <= HI[i] + 1e-9:
                    add(q, f"move {mult}")
    add(HAND, "7.11")
    for p, cl in sorted(rows, key=lambda r: (CE.param_dist(r[0], cur), -r[1])):
        add(p, "family")
    return out


def choose(x, u, r1, cn, log, d=BAND, wide=0.025, budget=None, extra=40, check_root=True):
    """the rule of 7.13: map the cells round the contour at the accepted point and try, in the order of `candidate_order`, the contour in
    use, small moves of it, 7.11's contour and then every contour of the family whose cell clearance is not negative (not 24 of them),
    each by its band (1 s) at half-width d, then at `wide`, and by the Newton step of its tuning from the accepted root (under 1e-7:
    a pole between the contours would move it by O(1)). The first clear at `wide` is taken; failing that, after `extra` more candidates
    past the first that is clear at d, that one. The moves, 7.11's contour and the contour in use are tried whatever their clearance"""
    budget = BUDGET if budget is None else budget
    A, F3, Fm3 = point_state(x, u, r1)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    centres, halfs = cm.blocked()
    pl = [p / r1 for p in cm.poles]
    log(f"   cells: {cm.counts()}, {len(cm.poles)} poles, {cm.nloops} loops, {cm.sec:.0f} s; present clearance "
        f"{CE.clearance_cells(CE.pieces(cn.spec, -1), centres, halfs, pl):.3f}")
    allrows = CE.rank_candidates(cm, cn.params, cmin=99.0)
    rows = [r for r in allrows if r[1] >= 0.0]
    order = candidate_order(cn.params, rows)
    if not rows:                          # the cells are conservative (a whole cell of 0.05 is counted for one pole): when none is
        order += [(tuple(round(float(v), 4) for v in p), "family, clearance < 0")        # clear, try those within the cell size of it, best first
                  for p, c in sorted([r for r in allrows if r[1] >= -0.04], key=lambda r: (-round(r[1], 2), CE.param_dist(r[0], cn.params)))]
        log(f"   no contour of the family has a non-negative clearance; {len(order)} candidates with clearance >= -0.04")
    cl_of = {tuple(round(float(v), 4) for v in p): c for p, c in allrows}
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    t0, first, nt, nt_first, nclear = time.time(), None, 0, 0, 0
    chosen = None
    for params, lab in order:
        if time.time() - t0 > budget or (first is not None and nt - nt_first >= extra):
            break
        nt += 1
        sp = CE.spec_of(*params)
        st, W, mm = CE.band_status(lat, sp, d, -1)
        if st != "clear":
            continue
        SG.CONTOUR.update(spec=sp)
        if check_root:
            F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
            step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
        else:                                  # at a predicted point, which is not a root: the contour is judged by its band alone
            step = float("nan")
        if step >= 1e-7:
            log(f"   candidate {params} ({lab}): band clear but refused, the root would move by {step:.1e} (a pole between the contours)")
            continue
        nclear += 1
        stw, _, _ = CE.band_status(lat, sp, wide, -1)
        if stw == "clear":
            chosen = (params, lab, wide, step)
            break
        if first is None:
            first, nt_first = (params, lab, d, step), nt
    if chosen is None and first is not None:
        chosen = first
    cn.apply()
    if chosen is None:
        log(f"   no contour: {nt} of {len(order)} candidates tried in {time.time() - t0:.0f} s ({len(rows)} of the family with clearance >= 0)")
        return False, dict(cl=None, tried=nt, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles][:8])
    params, lab, bd, step = chosen
    log(f"   contour {cn.params} -> {params} ({lab}; cell clearance {cl_of.get(params, float('nan')):.3f}): band clear at {bd}, the root moves by "
        f"{step:.1e}; {nt} tried of {len(order)} in {time.time() - t0:.0f} s")
    cn.params = tuple(params)
    cn.apply()
    return True, dict(cl=cl_of.get(params), step=step, band=bd, tried=nt, how=lab, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles if abs(p) < 1.3 * r1][:6])


DELTAS = (0.5, -0.5, 1.0, -1.0)         # the radial offsets tried, in order
DET_ANG = 0.08                         # the angle the detour covers along the circle (rad)


def detour(xnow, Rr, k, dsign):
    """legs of a detour from the point xnow on the circle: radially to Rr + DELTAS[k], along that circle for DET_ANG in the sector's
    direction, back to Rr. The family is analytic in x, so any path between the same ends gives the same values unless a singularity
    of the family lies between two of them; a point of the tuning (a pole of a lateral sum passing the matching point) that stops the path
    on the circle is not one of the family's"""
    ang = np.angle(xnow) + dsign * DET_ANG
    return [("rad", Rr + DELTAS[k]), ("arc", np.exp(1j * ang)), ("rad", Rr)]


def go(Rr, K, j, fn, tmax=1100.0, dxmax=0.15, d=BAND, log=print, seed=None, rev=False, seedray=False, dx0=0.1, maxpoints=None, endarg=None):
    SG.ProbC.JE = SG.make_jac_eval()
    if seed and not os.path.exists(fn):
        # chain: the sector starts from the last records of another sector's file (its arc end is this sector's start); the records
        # are copied with the mark "seed" so that the junction check knows this one is not independent
        allr = [q for q in R.read_records(seed) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
        if seedray:                              # backwards: from the end of the NEXT sector's ray (its arc starts there)
            sr = [q for q in allr if q["stage"] == "ray"][-6:]
            if abs(abs(complex(*sr[-1]["x"])) - Rr) > 1e-9 * Rr:
                raise SystemExit("the seed's ray has not reached the circle")
        else:
            sr = allr[-6:]
        with open(fn, "w") as fo:
            for q in sr:
                fo.write(json.dumps(dict(q, seed=os.path.basename(seed))) + "\n")
        log(f"seeded from {seed}: {len(sr)} records, last x {complex(*sr[-1]['x']):.4f}")
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    last = recs[-1]
    hist = [(complex(*q["x"]), np.array([complex(*q["u"][0]), complex(*q["u"][1])]), du_of(q)) for q in recs[-6:]]
    x1 = hist[-1][0]
    cn = Contours(tuple(last["contour"]) if "contour" in last else (1.0, 0.0, 1.0, 0.0))
    phi0 = 2 * np.pi * j / K
    phi1 = 2 * np.pi * (j + 1) / K
    x_end = Rr * np.exp(1j * (phi0 if rev else phi1)) if endarg is None else Rr * np.exp(1j * endarg)
    e = np.exp(1j * phi0)
    on_ray = abs(x1) < Rr - 1e-9 * Rr
    if on_ray:
        direction = x1 / abs(x1) if abs(x1) > 1.5 else e
    prevS = [(complex(*q["x"]), complex(*q["S"]), q["spread"] < R.RESOLVED * abs(complex(*q["S"]))) for q in recs[-2:]]
    t0 = time.time()
    r1 = R1S(x1)
    res = J.tune_point(x1, hist[-1][1], r1, cls=SG.ProbC, cap=CAP)
    log(f"start x {x1:.4f} arg {np.angle(x1):+.4f}: ok {res['ok']} ndz {res['ndz']:.1e} contour {cn.params}")
    if not res["ok"]:
        raise SystemExit(f"STOP: the starting record is not a root of its contour: {res['why']}")
    hist[-1] = (x1, res["u"], res["du"])
    s, dx, halv, nsw = 0.0, dx0, 0, 0
    out = open(fn, "a")
    if "band" not in MUT:                     # the contour at the start record must be clear too
        which, info = check_bands(x1, res["u"], R1S(x1), cn, d)
        log(f"start bands: lower {info['lower']} (mm {info['lower_mm']:.1e}, W {info['lower_W']:+.2f}), upper {info['upper']} (mm {info['upper_mm']:.1e}, W {info['upper_W']:+.2f})")
        if which == "upper":
            raise SystemExit("STOP: the upper band at the start record is not clear")
        if which == "lower":
            ok, sw = (choose_old if "oldrule" in MUT else choose)(x1, res["u"], R1S(x1), cn, log, d)
            if not ok:
                raise SystemExit(f"STOP: no contour of the family at the start record: {sw}")
            nsw += 1
    xnow = x1
    accepted = 0
    done = False
    dsign = -1.0 if rev else 1.0
    legs, ndet, ndet_here = [], 0, 0           # a detour is a queue of legs: ("rad", radius) and ("arc", unit vector of the end angle)
    if not on_ray and abs(abs(x1) - Rr) > 1e-9 * Rr:
        # a resumed run that stopped on a detour goes on along the detour's circle for 0.15 rad before it returns
        legs = ([("arc", np.exp(1j * (np.angle(x1) + dsign * DETARC)))] if DETARC > 0 else []) + [("rad", Rr)]
        log(f"resumed off the circle (|x| {abs(x1):.4f}): {DETARC} rad further along it, then back to {Rr}")
    while time.time() - t0 < tmax:
        if legs:
            kind, tg = legs[0]
            if kind == "arc":
                rad = abs(xnow)
                ang = float(np.angle(tg / (xnow / rad)))
                rem = rad * abs(ang)
                if rem <= 1e-9:
                    legs.pop(0)
                    continue
                h = min(dx, rem)
                x = xnow * np.exp(1j * np.sign(ang) * h / rad) if h < rem - 1e-12 else rad * tg
            else:
                rem = abs(abs(xnow) - tg)
                if rem <= 1e-9:
                    legs.pop(0)
                    continue
                h = min(dx, rem)
                x = xnow / abs(xnow) * (abs(xnow) + np.sign(tg - abs(xnow)) * h) if h < rem - 1e-12 else xnow / abs(xnow) * tg
        elif on_ray:
            rem = Rr - abs(xnow)
            if rem <= 1e-9:
                on_ray, x1, s = False, xnow, 0.0
                log(f"ray done at {xnow:.4f}")
                continue
            h = min(dx, rem)
            x = xnow + direction * h
        else:
            rem = Rr * abs(np.angle(x_end / xnow))
            if rem <= 1e-9 * Rr:
                log(f"SECTOR {j} ARC DONE at {xnow:.5f}")
                done = True
                break
            h = min(dx, rem)
            x = xnow * np.exp((-1j if rev else 1j) * h / Rr)
            if h >= rem - 1e-12:
                x = x_end
        if maxpoints is not None and accepted >= maxpoints:
            log(f"pilot limit reached after {accepted} accepted points")
            break
        r1 = R1S(x)
        guess = J.predictor(hist, x)
        t1 = time.time()
        if "band" not in MUT and "nopre" not in MUT and halv > 0 and not (legs and legs[0][0] == "rad"):
            # after a failed attempt at this point, the bands at the predicted point: a pole about to cross the contour makes the root of the present contour jump away (Newton
            # stops at a step of 1e-3, every trial of it on the other side of the pole), so the contour is chosen before the tuning
            which, pinfo = check_bands(x, guess, r1, cn, d)
            if which == "lower":
                log(f"   predicted point x {x:.4f} (arg {np.angle(x):+.4f}): the lower band is {pinfo['lower']} (mm {pinfo['lower_mm']:.1e}, W {pinfo['lower_W']:+.2f}); choosing before the tuning")
                okp, swp = choose(x, guess, r1, cn, log, d, check_root=False)
                nsw += int(okp)
                t1 = time.time()
        why, res = "", None
        try:
            res = J.tune_point(x, guess, r1, cls=SG.ProbC, cap=CAP, log=log if maxpoints is not None else None)
            why = "" if res["ok"] else res["why"]
        except Exception as e_:                       # noqa: BLE001
            why = repr(e_)[:120]
        if not why:
            u = res["u"]
            jump = float(np.max(np.abs(u - guess) / np.abs(guess)))
            S, sp = J.read_S(x, u)
            if jump > 3e-3 and len(hist) >= 3:
                why = f"F_3 jumped {jump:.1e} from the prediction"
            elif len(prevS) >= 2 and np.isfinite(S) and sp < R.RESOLVED * abs(S) and all(g for _, _, g in prevS[-2:]):
                (xa, Sa, _), (xb, Sb, _) = prevS[-2:]
                pred = Sb + (Sb - Sa) * (x - xb) / (xb - xa)
                sj = abs(S - pred) / max(abs(Sb), abs(pred - Sb))
                if sj > J.SJUMP:
                    why = f"S_1 left its extrapolation by {sj:.2f}"
        if why:
            halv += 1
            log(f"   halving at x {x:.4f} (arg {np.angle(x):+.4f}): {why} ({halv}); {time.time() - t1:.0f} s")
            out.write(json.dumps(dict(stage="fail", x=c2(x), dx=h, r1=r1, why=why, contour=list(cn.params), sec=round(time.time() - t1, 1))) + "\n")
            out.flush()
            dx = h / 2
            if halv >= 3 and not legs and not on_ray and ndet_here < 4:
                legs = detour(xnow, Rr, ndet_here, dsign)
                log(f"   detour {ndet_here + 1} from x {xnow:.4f}: out/in by {DELTAS[ndet_here]:+.2f} over {DET_ANG} rad")
                ndet_here += 1
                ndet += 1
                halv, dx = 0, 0.1
                continue
            if halv > 8 or (halv >= 3 and legs):
                log(f"STOP: more than {'3' if legs else '8'} halvings in a row at x {x:.4f}: {why}" + (" (on a detour)" if legs else ""))
                break
            continue
        halv = 0
        # the bands of both contours at the accepted point
        info, sw = {}, None
        if "band" not in MUT:
            which, info = check_bands(x, u, r1, cn, d)
            if which == "upper":
                log(f"STOP: the band of the upper sum's contour is {info['upper']} at x {x:.4f} (mm {info['upper_mm']:.1e}, W {info['upper_W']:+.2f}); not handled")
                out.write(json.dumps(dict(stage="stop_upper", x=c2(x), info={k: str(v) for k, v in info.items()})) + "\n")
                break
            if which == "lower":
                ok, sw = (choose_old if "oldrule" in MUT else choose)(x, u, r1, cn, log, d)
                if not ok:
                    log(f"the lower band is {info['lower']} (mm {info['lower_mm']:.1e}, W {info['lower_W']:+.2f}) at x {x:.4f} and no contour of the family qualifies")
                    out.write(json.dumps(dict(stage="stop_lower", x=c2(x), info={k: str(v) for k, v in info.items()}, sw=str(sw))) + "\n")
                    out.flush()
                    if not legs and not on_ray and ndet_here < 4:
                        legs = detour(xnow, Rr, ndet_here, dsign)
                        log(f"   detour {ndet_here + 1} from x {xnow:.4f}: out/in by {DELTAS[ndet_here]:+.2f} over {DET_ANG} rad")
                        ndet_here += 1
                        ndet += 1
                        dx = 0.1
                        continue
                    log("STOP: no contour, and no detour left" if not legs else "STOP: no contour on a detour")
                    break
                nsw += 1
        stage = "ray" if on_ray else "arc c"
        out.write(json.dumps(dict(stage=stage, t=1.0, x=c2(x), r1=r1, u=[c2(u[0]), c2(u[1])], du=[c2(res["du"][0]), c2(res["du"][1])], S=c2(S),
                                  spread=float(sp), rho=res["rho"], ndz=res["ndz"], dx=h, contour=list(cn.params), band=info.get("lower_mm"),
                                  switched=bool(sw), guess_err=float(np.max(np.abs(u - guess) / np.abs(u))), sec=round(time.time() - t1, 1))) + "\n")
        out.flush()
        log(f"   x {x:.4f} arg {np.angle(x):+.4f} dx {h:.3f}: |S_1| {abs(S):.4g} spread {sp / abs(S):.2g} rho {res['rho']:.1e} contour {cn.params} "
            f"bands {info.get('lower', '-')}/{info.get('upper', '-')} {time.time() - t1:.0f} s")
        hist.append((x, u, res["du"]))
        hist = hist[-12:]
        prevS = (prevS + [(x, S, sp < R.RESOLVED * abs(S))])[-2:]
        xnow = x
        accepted += 1
        gerr = float(np.max(np.abs(u - guess) / np.abs(u)))                    # the predictor's error: it grows like h^4, so the step follows it
        dx = min(dxmax, h * float(np.clip((GOAL / max(gerr, 1e-12)) ** 0.25, 0.4, 1.5))) if "nocontrol" not in MUT else min(dxmax, h * 1.5)
    out.close()
    log(f"end at x {xnow:.4f} arg {np.angle(xnow):+.4f}, {nsw} contour switches, {time.time() - t0:.0f} s; sector {'done' if done else 'NOT done'}")
    return xnow, done


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    R1SCALE = float(opt.get("r1scale", 1.0))
    CAP = float(opt.get("cap", CAP))
    DETARC = float(opt.get("detourarc", DETARC))
    SG.PAR2 = "par2" in opt
    R1CONST = float(opt["r1const"]) if "r1const" in opt else None
    GOAL = float(opt.get("goal", GOAL))
    if pos[0] == "go":
        if R1SCALE != 1.0:
            print(f"matching radius {R1SCALE} r1_of(x)", flush=True)
        if R1CONST is not None:
            print(f"matching radius {R1CONST} at every x", flush=True)
        _, finished = go(float(pos[1]), int(pos[2]), int(pos[3]), pos[4], tmax=float(opt.get("tmax", 1100)), dxmax=float(opt.get("dxmax", 0.15)),
                         d=float(opt.get("band", BAND)), seed=opt.get("seed"), rev="rev" in opt, seedray="seedray" in opt, dx0=float(opt.get("dx0", 0.1)),
                         maxpoints=int(opt["maxpoints"]) if "maxpoints" in opt else None,
                         endarg=float(opt["endarg"]) if "endarg" in opt else None)
        sys.exit(0 if finished else 1)


# ---------------- the mirror: the upper half of the circle from the lower
def symm(fn, ks, log=print):
    """at records ks of the sector file FN (plain contours): the point x and its mirror conj x with F_{+-3}/A swapped and conjugated
    (u_3(conj x) = conj u_-3(x)): the mirror is a root of the tuning equations (Newton step, rho) and S_1(conj x) = conj S_-1(x)
    (the late-order read of each, the harmonic -1 of x on one side and the harmonic +1 of the mirror's own tuned solve on the other).
    Returns the worst (Newton step, relative difference of S_1)"""
    import complex_amp_late as L
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail"]
    worst = (0.0, 0.0)
    for k in ks:
        q = recs[k]
        x = complex(*q["x"])
        u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
        A = np.sqrt(x)
        Fh = C.Fh_make(A, {3: (u[0] * A, u[1] * A)}, 3)
        Sm, sm = L.S1_late(Fh, 3, 1.0, J=1500, sgn=-1)
        xb = np.conj(x)
        ub = np.conj(u) if "noswap" in MUT else np.array([np.conj(u[1]), np.conj(u[0])])       # noswap: the control (exit 1)
        r1 = C.r1_of(xb)
        res = J.tune_point(xb, ub, r1)
        Sb, sb = J.read_S(xb, res["u"])
        dS = abs(Sb - np.conj(Sm)) / abs(Sb)
        du = float(np.max(np.abs(res["u"] - ub) / np.abs(ub)))
        log(f"record {k} x {x:.4f}: mirror {xb:.4f}: converged {res['ok']}, first-step distance of the mirrored guess from the root {du:.1e}, rho {res['rho']:.1e}; "
            f"|S_1(mirror)| {abs(Sb):.4g}, |conj S_-1(x)| {abs(Sm):.4g}, relative difference {dS:.1e} (fit spreads {sb / abs(Sb):.1e}, {sm / abs(Sm):.1e})")
        worst = (max(worst[0], du), max(worst[1], dS))
    return worst


if __name__ == "__main__" and pos[0] == "symm":
    w = symm(pos[1], [int(k) for k in pos[2:]])
    bar_u, bar_S = 1e-6, 1e-2
    print(f"worst: mirrored guess off the root by {w[0]:.1e} (bar {bar_u:.0e}), S_1 differs by {w[1]:.1e} (bar {bar_S:.0e})")
    sys.exit(0 if w[0] < bar_u and w[1] < bar_S else 1)


# ---------------- the junctions, the points of the circle and the Cauchy bound
def sector_points(Rr, K, j, fn):
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop") and not q.get("seed")]     # not the copied seeds
    phi0 = 2 * np.pi * j / K
    x0 = Rr * np.exp(1j * phi0)
    out = []
    for q in recs:
        x = complex(*q["x"])
        if abs(abs(x) - Rr) > 1e-9 * Rr:
            continue
        phi = phi0 + float(np.angle(x / x0))
        out.append(dict(j=j, stage=q["stage"].split(" ")[0], phi=phi, x=x, u=np.array([complex(*q["u"][0]), complex(*q["u"][1])]),
                        S=complex(*q["S"]), spread=q["spread"], rho=q["rho"], contour=q.get("contour")))
    out.sort(key=lambda p: p["phi"])
    return out


def _sm1(args):
    """S_-1 and its fit spread at the tuned point (x, u): the upper half's S_1 at conj x is conj S_-1(x)"""
    import complex_amp_late as L
    x, u = args
    A = np.sqrt(complex(x))
    Fh = C.Fh_make(A, {3: (u[0] * A, u[1] * A)}, 3)
    return L.S1_late(Fh, 3, 1.0, J=1500, sgn=-1)


def mirror_points(allp, procs):
    """the points of the upper half (conj x) with S_1 = conj S_-1(x), G there, for the lower half's points `allp`"""
    import multiprocessing as mpc
    with mpc.get_context("spawn").Pool(procs) as pool:
        out = pool.map(_sm1, [(p["x"], p["u"]) for p in allp], chunksize=4)
    return [dict(p, x=np.conj(p["x"]), phi=2 * np.pi - p["phi"], S=np.conj(o[0]), spread=o[1], stage="mirror " + p["stage"]) for p, o in zip(allp, out)]


def join(Rr, K, d, js, prefix, bar_F=1e-6, bar_S=1e-2, resolved=0.1, mirror=0, wrap=None):
    import complex_amp_forecast as F
    pts = {j: sector_points(Rr, K, j, os.path.join(d, f"sector_R{Rr:g}_K{K}_{j}.jsonl")) for j in js}
    ok = True
    junc = []
    fnj = lambda j: os.path.join(d, f"sector_R{Rr:g}_K{K}_{j}.jsonl")
    seeds = {j: {q.get("seed") for q in R.read_records(fnj(j)) if q.get("seed")} for j in js}
    for j in js:
        if j + 1 not in pts:
            continue
        # a chain (sector j+1 started from the end of j) or a backward sector (j started from the ray end of j+1): the junction is by construction
        if os.path.basename(fnj(j)) in seeds[j + 1] or os.path.basename(fnj(j + 1)) in seeds[j]:
            junc.append((j, j + 1, None, None, None, "by construction (one sector was started from the other's end; not a check)"))
            continue
        a = [p for p in pts[j] if p["stage"].startswith("arc")]
        b = [p for p in pts[j + 1] if p["stage"] == "ray"] or [p for p in pts[j + 1] if p["stage"].startswith("arc")][:1]   # a backward sector has no ray: its arc end at its start angle
        if not a or not b:
            junc.append((j, j + 1, None, None, None, "missing"))
            ok = False
            continue
        pa, pb = a[-1], b[-1]
        if "swap" in MUT and j == js[0]:                   # the control: F_3 and F_-3 exchanged at the end of the first sector's arc
            pa = dict(pa, u=pa["u"][::-1])
        if abs(pa["x"] - pb["x"]) > 1e-9 * Rr:
            junc.append((j, j + 1, abs(pa["x"] - pb["x"]) / Rr, None, None, "arc end is not at the next sector's angle"))
            ok = False
            continue
        dF = float(np.max(np.abs(pa["u"] - pb["u"]) / np.abs(pb["u"])))
        dS = abs(pa["S"] - pb["S"]) / abs(pb["S"])
        good = dF < bar_F and dS < max(bar_S, pa["spread"] / abs(pb["S"]))
        ok &= good
        junc.append((j, j + 1, abs(pa["x"] - pb["x"]) / Rr, dF, dS, "ok" if good else "FAIL"))
    if wrap and (K - 1) in pts:                                 # the circle's closure: the last sector's arc end (arg 2 pi) against sector 0's ray end
        a = [p for p in pts[K - 1] if p["stage"].startswith("arc")]
        b = [p for p in sector_points(Rr, K, 0, wrap) if p["stage"] == "ray"]
        if a and b and abs(a[-1]["x"] - b[-1]["x"]) < 1e-9 * Rr:
            dF = float(np.max(np.abs(a[-1]["u"] - b[-1]["u"]) / np.abs(b[-1]["u"])))
            dS = abs(a[-1]["S"] - b[-1]["S"]) / abs(b[-1]["S"])
            good = dF < bar_F and dS < max(bar_S, a[-1]["spread"] / abs(b[-1]["S"]))
            ok &= good
            junc.append((K - 1, 0, abs(a[-1]["x"] - b[-1]["x"]) / Rr, dF, dS, "ok (the circle closes)" if good else "FAIL (the circle does not close)"))
        else:
            junc.append((K - 1, 0, None, None, None, "missing"))
            ok = False
    allp = [p for j in js for p in pts[j]]
    for j, jn, dx, dF, dS, st in junc:
        print(f"junction {j}|{jn}: |dx|/R {dx}, F_+-3 {dF}, S_1 {dS}: {st}")
    sig = F.load()
    G = lambda p: abs(p["S"] * np.exp(-F.KBAR * p["x"]))
    res = [p for p in allp if p["spread"] < resolved * abs(p["S"])]
    # the real-analytic relation at x = -R (the start of sector K/2 reached through the upper half): F_-3/A = conj(F_3/A)
    sm = {}
    if K // 2 in pts:
        r0_ = [p for p in pts[K // 2] if p["stage"] == "ray"]
        if r0_:
            sm["closure_F_at_pi"] = float(abs(r0_[-1]["u"][1] - np.conj(r0_[-1]["u"][0])) / abs(r0_[-1]["u"][0]))
    summ = dict(points=len(allp), **sm, resolved=len(res), sup_S_all=max(abs(p["S"]) for p in allp), sup_S_resolved=max(abs(p["S"]) for p in res) if res else float("nan"),
                arg_sup_S_resolved=float(np.angle(max(res, key=lambda p: abs(p["S"]))["x"])) if res else float("nan"),
                sup_G_all=max(G(p) for p in allp), sup_G_resolved=max(G(p) for p in res) if res else float("nan"),
                phi_min=min(p["phi"] for p in allp), phi_max=max(p["phi"] for p in allp))
    if mirror:
        mp_ = mirror_points(allp, mirror)
        allm = allp + mp_
        resm = [p for p in allm if p["spread"] < resolved * abs(p["S"])]
        summ.update(mirror_points=len(mp_), sup_S_all_with_mirror=max(abs(p["S"]) for p in allm), sup_S_resolved_with_mirror=max((abs(p["S"]) for p in resm), default=float("nan")),
                    arg_sup_S_resolved_with_mirror=float(np.angle(max(resm, key=lambda p: abs(p["S"]))["x"])) if resm else float("nan"),
                    sup_G_all_with_mirror=max(G(p) for p in allm), sup_G_resolved_with_mirror=max((G(p) for p in resm), default=float("nan")), resolved_with_mirror=len(resm))
        allp = allm
    gc = np.array(F.gco(sig[:23], F.KBAR), complex)
    ser = lambda p: abs(np.polyval(gc[::-1], p["x"]))        # the 22-term series of G = e^{-kbar x} S_1 at the point (the forecast's; S_1's own sum cancels at Re x < 0)
    ratios = {"resolved": [], "unresolved": []}
    for p in allp:
        ratios["resolved" if p["spread"] < resolved * abs(p["S"]) else "unresolved"].append(G(p) / ser(p))
    for k_, v in ratios.items():
        if v:
            q_ = np.percentile(v, [10, 50, 90])
            summ[f"ratio_G_to_series22_{k_}"] = f"n {len(v)}; 10/50/90 percent {q_[0]:.3g} {q_[1]:.3g} {q_[2]:.3g}"
    print(json.dumps(summ))
    with open(prefix + "_points.csv", "w") as f:
        f.write("sector,stage,phi,arg_x,abs_x,abs_S1,fit_spread_over_abs_S1,abs_G,abs_G_series22,rho,contour\n")
        for p in allp:
            f.write(f"{p['j']},{p['stage']},{p['phi']},{np.angle(p['x'])},{abs(p['x'])},{abs(p['S'])},{p['spread'] / abs(p['S'])},{G(p)},{ser(p)},{p['rho']},{';'.join(map(str, p['contour'])) if p['contour'] else ''}\n")
    with open(prefix + "_junctions.csv", "w") as f:
        f.write("sector_a,sector_b,abs_dx_over_R,dF3,dS1,status\n")
        for r in junc:
            f.write(",".join("" if v is None else str(v) for v in r) + "\n")
    with open(prefix + "_summary.csv", "w") as f:
        f.write("key,value\n")
        for k_, v in summ.items():
            f.write(f"{k_},{v}\n")
        # Cauchy: |sigma_k| <= sup|S_1| / R^k on the circle (a bound only if sup is over the whole circle: here over the points listed)
        for k in range(len(sig)):
            f.write(f"cauchy_bound_sigma_{k},{summ['sup_S_all'] / Rr ** k}\n")
            f.write(f"measured_abs_sigma_{k},{abs(sig[k])}\n")
    return ok


if __name__ == "__main__" and pos[0] == "join":
    js = [int(v) for v in opt["sectors"].split(",")] if "sectors" in opt else list(range(int(pos[2])))
    pre = opt.get("out", os.path.join(HERE, "..", "..", "data", "complex_amp_sector"))
    sys.exit(0 if join(float(pos[1]), int(pos[2]), pos[3], js, pre, mirror=int(opt.get("mirror", 0)), wrap=opt.get("wrap")) else 1)


# ---------------- two contours with different clearance give one root
def twocont(fn, k, d=BAND, out_csv=None, tag=""):
    """at record k of a sector file: the cell map, the clearance of the record's own contour A, and the contour B of the family with the
    most clearance among those whose band is clear and whose clearance differs from A's by at least 0.01; the Newton step of B from the record's root (under 1e-7: the
    same root). Exit 0 when such a B exists and the step passes. A and B are different contours of different clearance."""
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    q = recs[k]
    x, A, F3, Fm3, r1 = J.rec_point(q)
    r1 = q.get("r1", r1)                                       # the matching radius the record was tuned at
    pa = tuple(q["contour"]) if "contour" in q else (1.0, 0.0, 1.0, 0.0)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    cen, hlf = cm.blocked()
    pl = [p / r1 for p in cm.poles]
    ca = CE.clearance_cells(CE.pieces(CE.spec_of(*pa), -1), cen, hlf, pl)
    rk = CE.rank_candidates(cm, pa, cmin=99.0)               # none qualifies: sorted by clearance
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    rk = sorted([r for r in rk if r[0] != pa and abs(r[1] - ca) >= 0.01], key=lambda r: CE.param_dist(r[0], pa))     # nearest to A first: the same class
    refused = []                                              # contours with a clear band but another root: a pole lies between them and A
    for pb, cb in rk[:14]:
        sp = CE.spec_of(*pb)
        st, W, mm = CE.band_status(lat, sp, d, -1)
        if st != "clear":
            continue
        SG.CONTOUR.update(spec=sp, f=0.7, fu=1.0, beta=0.0, gam=0.0)
        F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
        step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
        if step >= 1e-7:
            refused.append((pb, step))
            continue
        print(f"{tag} record {k} arg {np.angle(x):+.4f}: contour A {pa} clearance {ca:.3f}; contour B {pb} clearance {cb:.3f}; Newton step of B from A's root {step:.1e} "
              f"({len(cm.poles)} poles, {cm.sec:.0f} s); {len(refused)} nearer contours with a clear band had another root (steps {[f'{r[1]:.0e}' for r in refused]})", flush=True)
        if out_csv:
            new = not os.path.exists(out_csv)
            with open(out_csv, "a") as fo:
                if new:
                    fo.write("tag,record,arg_x,contour_A,clearance_A,contour_B,clearance_B,newton_step_of_B\n")
                fo.write(f"{tag},{k},{np.angle(x)},{';'.join(map(str, pa))},{ca},{';'.join(map(str, pb))},{cb},{step}\n")
        return True
    print(f"{tag} record {k} arg {np.angle(x):+.4f}: no contour B of another clearance than A = {pa} ({ca:.3f}) with a clear band and the same root ({len(refused)} with a clear band and another root)")
    return False


if __name__ == "__main__" and pos[0] == "twocont":
    sys.exit(0 if twocont(pos[1], int(pos[2]), out_csv=opt.get("csv"), tag=opt.get("tag", "")) else 1)


# ---------------- a point known from before
def known(new_fn, old_fn, x, tol=1e-7, bar_F=1e-6, bar_S=1e-2):
    """the record of NEW_FN and the record of OLD_FN at the point x (|x - record| under tol R): F_+-3 and S_1 against each other.
    Exit 0 when F_+-3 agree to bar_F and S_1 to bar_S (S_1's read has a fit spread: the bar is the two spreads' larger, if more)"""
    def at(fn):
        recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
        q = min(recs, key=lambda q: abs(complex(*q["x"]) - x))
        return q if abs(complex(*q["x"]) - x) < tol * abs(x) else None
    a, b = at(new_fn), at(old_fn)
    if a is None or b is None:
        print(f"x {x:.4f}: no record at it ({'new' if a is None else 'old'})")
        return False
    ua = np.array([complex(*a["u"][0]), complex(*a["u"][1])])
    ub = np.array([complex(*b["u"][0]), complex(*b["u"][1])])
    dF = float(np.max(np.abs(ua - ub) / np.abs(ub)))
    Sa, Sb = complex(*a["S"]), complex(*b["S"])
    dS = abs(Sa - Sb) / abs(Sb)
    sp = max(a["spread"], b["spread"]) / abs(Sb)
    ok = dF < bar_F and dS < max(bar_S, sp)
    print(f"x {x:.4f} (arg {np.angle(x):+.4f}): F_+-3 differ by {dF:.1e} (bar {bar_F:.0e}); |S_1| new {abs(Sa):.5g} old {abs(Sb):.5g}, differ by {dS:.1e} "
          f"(fit spreads {a['spread'] / abs(Sa):.1e}, {b['spread'] / abs(Sb):.1e}): {'ok' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__" and pos[0] == "known":
    xx = complex(float(pos[3]), float(pos[4]))
    if "shift" in MUT:                                    # the control: the point 1e-3 R away
        xx = xx * (1 + 1e-3)
    sys.exit(0 if known(pos[1], pos[2], xx) else 1)


# ---------------- the matching radius is a choice: the same root and the same S_1 at 0.9 r1
def r1test(fn, ks, scales, bar_F=1e-6, bar_S=1e-2, log=print, csv=None):
    """at records ks of FN: tune at scale * r1 (r1 the matching radius of the record) from the record's root with the contour of the
    record, and compare F_+-3 (relative) and S_1 (relative; the bar is bar_S or the larger fit spread) with the record's, and with the
    root at the next larger scale of the list. Exit 0 when every one agrees with the record's. --mutate=other compares with the record 3 further on,
    a different point (exit 1)"""
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    ok = True
    rows = []
    for k in ks:
        q = recs[k]
        x = complex(*q["x"])
        u0 = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
        S0, sp0 = complex(*q["S"]), q["spread"]
        cn = Contours(tuple(q["contour"]) if "contour" in q else (1.0, 0.0, 1.0, 0.0))
        r1_0 = q.get("r1", C.r1_of(x))
        ref = recs[k + 3] if "other" in MUT else q
        u_ref, S_ref = np.array([complex(*ref["u"][0]), complex(*ref["u"][1])]), complex(*ref["S"])
        uprev = None
        for scale in sorted(scales, reverse=True):
            r1 = r1_0 * scale
            res = J.tune_point(x, u0, r1, cls=SG.ProbC)
            S, sp = J.read_S(x, res["u"])
            dF = float(np.max(np.abs(res["u"] - u_ref) / np.abs(u_ref)))
            dS = abs(S - S_ref) / abs(S_ref)
            dFn = float(np.max(np.abs(res["u"] - uprev) / np.abs(uprev))) if uprev is not None else float("nan")
            uprev = res["u"]
            which, info = check_bands(x, res["u"], r1, cn, BAND)
            good = res["ok"] and dF < bar_F and dS < max(bar_S, sp / abs(S), sp0 / abs(S_ref)) and which == "clear"
            if scale != 1.0:
                ok &= good
            rows.append((k, x, scale, r1, res["ok"], res["rho"], dF, dFn, abs(S), dS, sp / abs(S), which))
            log(f"record {k} x {x:.4f} (arg {np.angle(x):+.4f}) r1 {r1_0} -> {r1:.4f} ({scale}): converged {res['ok']} rho {res['rho']:.1e}; F_+-3 differ by {dF:.1e} from the record, "
                f"{dFn:.1e} from the next larger r1 (bar {bar_F:.0e}); |S_1| {abs(S):.5g} against {abs(S_ref):.5g}, differ by {dS:.1e} (fit spreads {sp / abs(S):.1e}, "
                f"{sp0 / abs(S_ref):.1e}); bands at the new r1: {which}: {'ok' if good else 'FAIL'}", flush=True)
    if csv:
        new = not os.path.exists(csv)
        with open(csv, "a") as fo:
            if new:
                fo.write("file,record,arg_x,abs_x,scale,r1,converged,rho,dF3_from_record,dF3_from_next_larger_r1,abs_S1,dS1_from_record,fit_spread_over_S1,lower_band\n")
            for k, x, sc, r1, okk, rho, dF, dFn, aS, dS, spr, wh in rows:
                fo.write(f"{os.path.basename(fn)},{k},{np.angle(x)},{abs(x)},{sc},{r1},{okk},{rho},{dF},{dFn},{aS},{dS},{spr},{wh}\n")
    return ok


if __name__ == "__main__" and pos[0] == "r1test":
    sys.exit(0 if r1test(pos[1], [int(v) for v in pos[2].split(",")], [float(v) for v in opt.get("scale", "0.9").split(",")], csv=opt.get("csv")) else 1)


# ---------------- a record at another matching radius, by a ramp of r1 at fixed x
def r1ramp(fn, k, target, out, steps=8, log=print):
    """the record K of FN (its x, its contour) tuned at the matching radius `target`: r1 is moved from the record's to the target in `steps` equal steps (halved
    when a step does not converge or moves F_+-3 by more than 10 %), each step by the exact-Jacobian Newton from the last root. The bands are checked at the
    end. Writes the record at the target radius, with the record's other fields, to OUT (compare with `known`); exit 0 when it converged with clear bands.
    --mutate=nostep: one jump to the target (it stalls where the radii differ by much)"""
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    q = recs[k]
    x = complex(*q["x"])
    u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
    cn = Contours(tuple(q["contour"]) if "contour" in q else (1.0, 0.0, 1.0, 0.0))
    r = q.get("r1", C.r1_of(x))
    d = (target - r) / (1 if "nostep" in MUT else steps)
    nstep = 0
    while abs(target - r) > 1e-12 and abs(d) > 1e-7:
        rt = target if abs(target - r) <= abs(d) * (1 + 1e-9) else r + d
        res = J.tune_point(x, u, rt, cls=SG.ProbC)
        move = float(np.max(np.abs(res["u"] - u) / np.abs(u))) if res["ok"] else float("inf")
        if res["ok"] and move < 0.1:
            log(f"   r1 {r:.6f} -> {rt:.6f}: F_+-3 move by {move:.2e}, rho {res['rho']:.1e}")
            r, u, last = rt, res["u"], res
            nstep += 1
        else:
            if "nostep" in MUT:
                log(f"   r1 {r:.6f} -> {rt:.6f}: one jump does not converge" if not res["ok"] else f"   r1 {r:.6f} -> {rt:.6f}: one jump moves F_+-3 by {move:.1e}")
                break
            d /= 2
            log(f"   r1 {r:.6f} -> {rt:.6f}: {'no convergence' if not res['ok'] else f'F_+-3 move by {move:.1e}'}; step halved to {d:.2e}")
    if abs(target - r) > 1e-9:
        log(f"STOP: the ramp stopped at r1 {r:.6f} of {target}")
        return False
    S, sp = J.read_S(x, u)
    which, info = check_bands(x, u, target, cn, BAND)
    u0 = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
    log(f"record {k} x {x:.4f} (arg {np.angle(x):+.4f}) r1 {q.get('r1')} -> {target} in {nstep} steps: F_+-3 differ by {float(np.max(np.abs(u - u0) / np.abs(u0))):.2e} from the record; "
        f"|S_1| {abs(S):.5g} (record {abs(complex(*q['S'])):.5g}); bands {which}")
    rec = dict(q, r1=target, u=[c2(u[0]), c2(u[1])], du=[c2(last["du"][0]), c2(last["du"][1])], S=c2(S), spread=float(sp), rho=last["rho"], ndz=last["ndz"], stage="arc c")
    with open(out, "w") as fo:
        fo.write(json.dumps(rec) + "\n")
    return which == "clear"


if __name__ == "__main__" and pos[0] == "r1ramp":
    sys.exit(0 if r1ramp(pos[1], int(pos[2]), float(pos[3]), opt["out"], steps=int(opt.get("steps", 8))) else 1)


# ---------------- a point where Newton stops at a step of 1e-3: what is it?
def stall(fn, arg, Rr, rev, out_csv=None, log=print):
    """the tuning at x = R e^{i arg} from the last good record of FN (the same predictor as `go`), then, at the iterate it ends on: the
    singular values of the 2 x 2 Jacobian (relative variables), the Newton step the residual's noise would cause (F at rtol 1e-12 against
    1e-13, through the Jacobian: the step is |J^-1 dF|), the bands of the two contours, and the error of S_1 from the step not taken
    (S_1 at the iterate and at the iterate plus its Newton step, against the fit spread). Prints which of the three is the cause"""
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    hist = [(complex(*q["x"]), np.array([complex(*q["u"][0]), complex(*q["u"][1])]), du_of(q)) for q in recs[-6:]]
    if "tangent" in MUT:                                       # the predictor of 7.12: the tangent at the last point only
        hist[-1] = (hist[-1][0], hist[-1][1], np.array([complex(*recs[-1]["du"][0]), complex(*recs[-1]["du"][1])]))
    cn = Contours(tuple(recs[-1]["contour"]) if "contour" in recs[-1] else (1.0, 0.0, 1.0, 0.0))
    x = Rr * np.exp(1j * arg)
    r1 = R1S(x)
    guess = J.predictor(hist, x)
    t0 = time.time()
    pr = SG.ProbC(x, r1)
    res = J.newton(pr.fj, pr.f, pr.to_p(guess), tol=J.TOL, cap=0.3, log=log)
    p, Jm = res["p"], res["J"]
    u = p / pr.A
    sc = np.abs(p)
    sv = np.linalg.svd(Jm * sc[None, :], compute_uv=False)
    F12, _ = SG.ProbC.JE(pr.A, p[0], p[1], r1)
    F13, _ = SG.ProbC.JE(pr.A, p[0], p[1], r1, rtol=1e-13)
    dF = np.abs(F13 - F12).max()
    noise_step = float(np.max(np.abs(np.linalg.solve(Jm * sc[None, :], F13 - F12))))
    newton_step = res["ndz"]
    S0, sp0 = J.read_S(x, u)
    pn = p - np.linalg.solve(Jm, F12)
    S1_, sp1 = J.read_S(x, pn / pr.A)
    which, info = check_bands(x, u, r1, cn, BAND)
    row = dict(predictor="tangent" if "tangent" in MUT else "hermite", arg=arg, x=x, ok=res["ok"], its=res["its"], rho=res["rho"], newton_step=newton_step, sv_strong=sv[0], sv_weak=sv[1], cond=sv[0] / sv[1],
               dF_rtol=float(dF), noise_step=noise_step, S=abs(S0), spread=sp0 / abs(S0), dS_step=abs(S1_ - S0) / abs(S0), bands=which,
               lower=info["lower"], upper=info["upper"], lower_mm=info["lower_mm"], sec=time.time() - t0, contour=";".join(map(str, cn.params)))
    log(f"x {x:.4f} (arg {arg:+.4f}): Newton {'converged' if res['ok'] else 'stopped'} after {res['its']} iterations, last Newton step {newton_step:.1e}, rho {res['rho']:.1e}; "
        f"Jacobian (relative variables) singular values {sv[0]:.2e}, {sv[1]:.2e}, condition {sv[0] / sv[1]:.1e}")
    log(f"  residual noise: F at rtol 1e-12 against 1e-13 differs by {dF:.1e}, a Newton step of {noise_step:.1e}; the step not taken moves S_1 by {row['dS_step']:.1e} of |S_1| "
        f"(fit spread {row['spread']:.1e}); bands lower {info['lower']} (mm {info['lower_mm']:.1e}), upper {info['upper']}")
    if noise_step > 0.3 * newton_step:
        why = "noise: the residual's own noise gives a step of the size Newton stops at"
    elif which != "clear":
        why = "band: a contour is not clear there"
    elif sv[0] / sv[1] > 1e8:
        why = "condition: the Jacobian is nearly singular"
    else:
        why = "none of the three"
    log(f"  cause: {why}")
    row["cause"] = why
    if out_csv:
        new = not os.path.exists(out_csv)
        with open(out_csv, "a") as fo:
            if new:
                fo.write(",".join(row) + "\n")
            fo.write(",".join(str(v) for v in row.values()) + "\n")
    return res["ok"], row


if __name__ == "__main__" and pos[0] == "stall":
    ok_, row_ = stall(pos[1], float(pos[2]), float(opt.get("R", 12.0)), "rev" in opt, out_csv=opt.get("csv"))
    sys.exit(0 if ok_ else 1)


# ---------------- one stretch of the circle reached from both sides
def meet(fa, fb, bar_F=1e-6, bar_S=1e-2, out_csv=None, tag=""):
    """the records of two runs on |x| = R at the same points (|x - x'| under 1e-7 R): F_+-3 (bar 1e-6) and S_1 (bar 1e-2 or the larger fit spread).
    Prints the worst over the common points and the one nearest each end; exit 0 when every common point agrees and there is at least one.
    --mutate=swap exchanges F_3 and F_-3 of the first file's records (exit 1)"""
    def load(fn):
        return [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    A, B = load(fa), load(fb)
    rows = []
    for qa in A:
        xa = complex(*qa["x"])
        qb = min(B, key=lambda q: abs(complex(*q["x"]) - xa))
        if abs(complex(*qb["x"]) - xa) > 1e-7 * abs(xa):
            continue
        ua = np.array([complex(*qa["u"][0]), complex(*qa["u"][1])])
        if "swap" in MUT:
            ua = ua[::-1]
        ub = np.array([complex(*qb["u"][0]), complex(*qb["u"][1])])
        dF = float(np.max(np.abs(ua - ub) / np.abs(ub)))
        Sa, Sb = complex(*qa["S"]), complex(*qb["S"])
        dS = abs(Sa - Sb) / abs(Sb)
        sp = max(qa["spread"] / abs(Sa), qb["spread"] / abs(Sb))
        rows.append((float(np.angle(xa)), dF, dS, sp, dF < bar_F and dS < max(bar_S, sp), qa.get("contour"), qb.get("contour")))
    rows.sort()
    for r in rows:
        print(f"{tag} arg {r[0]:+.4f}: F_+-3 differ by {r[1]:.1e}, S_1 by {r[2]:.1e} (fit spread {r[3]:.1e}): {'ok' if r[4] else 'FAIL'}; contours {r[5]} | {r[6]}")
    if not rows:
        print(f"{tag}: no common point")
        return False
    print(f"{tag}: {len(rows)} common points, worst F_+-3 {max(r[1] for r in rows):.1e}, worst S_1 {max(r[2] for r in rows):.1e}")
    if out_csv:
        new = not os.path.exists(out_csv)
        with open(out_csv, "a") as fo:
            if new:
                fo.write("tag,arg_x,dF3,dS1,fit_spread_over_S1,ok\n")
            for r in rows:
                fo.write(f"{tag},{r[0]},{r[1]},{r[2]},{r[3]},{r[4]}\n")
    return all(r[4] for r in rows)


if __name__ == "__main__" and pos[0] == "meet":
    sys.exit(0 if meet(pos[1], pos[2], out_csv=opt.get("csv"), tag=opt.get("tag", "")) else 1)
