"""A sector of the circle |x| = R with the contour of the lower lateral sum chosen by cells (#363, proof/P5_scope.md 7.12).

Continues a sector's tuned family (exact Jacobian, Hermite predictor, S_1 guard: `complex_amp_jac.walk_path`'s steps) along its ray to
|x| = R and then along the arc to the angle of the next sector, with two lateral-sum contours kept clear of every singularity:

    after each accepted point the BAND (half-width BAND r1, 0.015) round the lower sum's contour is carried round once with the argument
    principle (`complex_amp_cells.band_loop`): clear when the state returns (mismatch < 1e-6) and the winding of Q is 0, resolved;
    the upper sum's contour is checked the same way. If the lower band is not clear, the cells of the region round the contour are
    mapped, the contours of a family are ranked by their clearance from every cell that is not clear, and the nearest one to the present
    contour is taken whose band is clear and whose root is the accepted point's (the Newton step of the new contour from the accepted
    root is under 1e-7: a pole between the two contours would move it by O(1)). If no contour of the family qualifies, or the upper
    band is not clear, the run stops with that message.

    python3 complex_amp_sector.py go R K J FILE [--tmax=1100] [--dxmax=0.15] [--band=0.015] [--seed=FILE]
        FILE = the sector's file (complex_amp_rays.py's records, or this script's); the last good record starts the walk, which appends to it;
        --seed=OTHER (FILE must not exist) starts the sector from the last records of OTHER, a neighbouring sector's arc end: a chain
    python3 complex_amp_sector.py join R K DIR [--sectors=8,..,15] [--out=DATA_PREFIX]
        junctions of neighbouring sectors (F_+-3 bar 1e-6, S_1 bar 1e-2), the points of the circle reached, sup |S_1| and sup |G| over the
        points whose fit spread is under 10 % of |S_1| (and over all of them), and the Cauchy bound on sigma_k from it (exit 1 on a miss);
        writes DATA_PREFIX_points.csv, _junctions.csv, _summary.csv (default ../../data/complex_amp_sector)
Mutations: --mutate=band (go: the band check is skipped, so no contour is ever chosen; the run stalls where one is needed), --mutate=noswap (symm: the mirror without the swap of F_3 and F_-3, exit 1)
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


def choose(x, u, r1, cn, log, d=BAND, ntry=6):
    """map the cells round the contour at the accepted point and take the nearest clear contour of the family with the accepted root"""
    A, F3, Fm3 = point_state(x, u, r1)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    rk = CE.rank_candidates(cm, cn.params, cmin=1.5 * d)
    log(f"   cells: {cm.counts()}, {len(cm.poles)} poles, {cm.nloops} loops, {cm.sec:.0f} s; {len(rk)} candidates; present clearance "
        f"{CE.clearance_cells(CE.pieces(cn.spec, -1), *cm.blocked(), [p / r1 for p in cm.poles]):.3f}")
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    for params, cl in rk[:ntry]:
        sp = CE.spec_of(*params)
        st, W, mm = CE.band_status(lat, sp, d, -1)
        if st != "clear":
            log(f"   candidate {params} clearance {cl:.3f}: band {st} (mm {mm:.1e}, W {W:+.2f})")
            continue
        SG.CONTOUR.update(spec=sp)
        F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
        step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
        if step < 1e-7:
            log(f"   contour {cn.params} -> {params}: clearance {cl:.3f}, the root moves by {step:.1e}")
            cn.params = tuple(params)
            cn.apply()
            return True, dict(cl=cl, step=step, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles if abs(p) < 1.3 * r1][:6])
        log(f"   candidate {params} clearance {cl:.3f}: refused, the root would move by {step:.1e} (a pole between the contours)")
    cn.apply()
    return False, dict(cl=rk[0][1] if rk else None, poles=[(abs(p) / r1, float(np.angle(p))) for p in cm.poles][:8])


def go(Rr, K, j, fn, tmax=1100.0, dxmax=0.15, d=BAND, log=print, seed=None):
    SG.ProbC.JE = SG.make_jac_eval()
    if seed and not os.path.exists(fn):
        # chain: the sector starts from the last records of another sector's file (its arc end is this sector's start); the records
        # are copied with the mark "seed" so that the junction check knows this one is not independent
        sr = [q for q in R.read_records(seed) if q["stage"] != "fail" and not q["stage"].startswith("stop")][-6:]
        with open(fn, "w") as fo:
            for q in sr:
                fo.write(json.dumps(dict(q, seed=os.path.basename(seed))) + "\n")
        log(f"seeded from {seed}: {len(sr)} records, last x {complex(*sr[-1]['x']):.4f}")
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail"]
    last = recs[-1]
    hist = [(complex(*q["x"]), np.array([complex(*q["u"][0]), complex(*q["u"][1])]), None) for q in recs[-6:]]
    x1 = hist[-1][0]
    cn = Contours(tuple(last["contour"]) if "contour" in last else (1.0, 0.0, 1.0, 0.0))
    phi0 = 2 * np.pi * j / K
    phi1 = 2 * np.pi * (j + 1) / K
    x_end = Rr * np.exp(1j * phi1)
    e = np.exp(1j * phi0)
    on_ray = abs(x1) < Rr - 1e-9 * Rr
    if on_ray:
        direction = x1 / abs(x1) if abs(x1) > 1.5 else e
    prevS = [(complex(*q["x"]), complex(*q["S"]), q["spread"] < R.RESOLVED * abs(complex(*q["S"]))) for q in recs[-2:]]
    t0 = time.time()
    r1 = C.r1_of(x1)
    res = J.tune_point(x1, hist[-1][1], r1, cls=SG.ProbC)
    log(f"start x {x1:.4f} arg {np.angle(x1):+.4f}: ok {res['ok']} ndz {res['ndz']:.1e} contour {cn.params}")
    if not res["ok"]:
        raise SystemExit(f"STOP: the starting record is not a root of its contour: {res['why']}")
    hist[-1] = (x1, res["u"], res["du"])
    s, dx, halv, nsw = 0.0, 0.1, 0, 0
    out = open(fn, "a")
    if "band" not in MUT:                     # the contour at the start record must be clear too
        which, info = check_bands(x1, res["u"], C.r1_of(x1), cn, d)
        log(f"start bands: lower {info['lower']} (mm {info['lower_mm']:.1e}, W {info['lower_W']:+.2f}), upper {info['upper']} (mm {info['upper_mm']:.1e}, W {info['upper_W']:+.2f})")
        if which == "upper":
            raise SystemExit("STOP: the upper band at the start record is not clear")
        if which == "lower":
            ok, sw = choose(x1, res["u"], C.r1_of(x1), cn, log, d)
            if not ok:
                raise SystemExit(f"STOP: no contour of the family at the start record: {sw}")
            nsw += 1
    xnow = x1
    done = False
    while time.time() - t0 < tmax:
        if on_ray:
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
            x = xnow * np.exp(1j * h / Rr)
            if h >= rem - 1e-12:
                x = x_end
        r1 = C.r1_of(x)
        guess = J.predictor(hist, x)
        t1 = time.time()
        why, res = "", None
        try:
            res = J.tune_point(x, guess, r1, cls=SG.ProbC)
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
            if halv > 8:
                log(f"STOP: more than 8 halvings in a row at x {x:.4f}: {why}")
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
                ok, sw = choose(x, u, r1, cn, log, d)
                if not ok:
                    log(f"STOP: the lower band is {info['lower']} (mm {info['lower_mm']:.1e}, W {info['lower_W']:+.2f}) at x {x:.4f} and no contour of the family qualifies")
                    out.write(json.dumps(dict(stage="stop_lower", x=c2(x), info={k: str(v) for k, v in info.items()}, sw=str(sw))) + "\n")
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
        dx = min(dxmax, h * 1.5)
    out.close()
    log(f"end at x {xnow:.4f} arg {np.angle(xnow):+.4f}, {nsw} contour switches, {time.time() - t0:.0f} s; sector {'done' if done else 'NOT done'}")
    return xnow, done


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    if pos[0] == "go":
        _, finished = go(float(pos[1]), int(pos[2]), int(pos[3]), pos[4], tmax=float(opt.get("tmax", 1100)), dxmax=float(opt.get("dxmax", 0.15)),
                         d=float(opt.get("band", BAND)), seed=opt.get("seed"))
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
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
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


def join(Rr, K, d, js, prefix, bar_F=1e-6, bar_S=1e-2, resolved=0.1):
    import complex_amp_forecast as F
    pts = {j: sector_points(Rr, K, j, os.path.join(d, f"sector_R{Rr:g}_K{K}_{j}.jsonl")) for j in js}
    ok = True
    junc = []
    for j in js:
        if j + 1 not in pts:
            continue
        a = [p for p in pts[j] if p["stage"].startswith("arc")]
        b = [p for p in pts[j + 1] if p["stage"] == "ray"]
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
        good = dF < bar_F and dS < bar_S
        ok &= good
        junc.append((j, j + 1, abs(pa["x"] - pb["x"]) / Rr, dF, dS, "ok" if good else "FAIL"))
    allp = [p for j in js for p in pts[j]]
    seeded = {j: any(q.get("seed") for q in R.read_records(os.path.join(d, f"sector_R{Rr:g}_K{K}_{j}.jsonl"))) for j in js}
    for j, jn, dx, dF, dS, st in junc:
        if seeded.get(jn):
            st += " (not independent: sector %d was started from the end of sector %d)" % (jn, j)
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
    print(json.dumps(summ))
    with open(prefix + "_points.csv", "w") as f:
        f.write("sector,stage,phi,arg_x,abs_x,abs_S1,fit_spread_over_abs_S1,abs_G,rho,contour\n")
        for p in allp:
            f.write(f"{p['j']},{p['stage']},{p['phi']},{np.angle(p['x'])},{abs(p['x'])},{abs(p['S'])},{p['spread'] / abs(p['S'])},{G(p)},{p['rho']},{';'.join(map(str, p['contour'])) if p['contour'] else ''}\n")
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
    sys.exit(0 if join(float(pos[1]), int(pos[2]), pos[3], js, pre) else 1)


# ---------------- two contours with different clearance give one root
def twocont(fn, k, d=BAND, out_csv=None, tag=""):
    """at record k of a sector file: the cell map, the clearance of the record's own contour A, and the contour B of the family with the
    most clearance among those whose band is clear and that differ from A; the Newton step of B from the record's root (under 1e-7: the
    same root). Exit 0 when such a B exists and the step passes. A and B are different contours of different clearance."""
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    q = recs[k]
    x, A, F3, Fm3, r1 = J.rec_point(q)
    pa = tuple(q["contour"]) if "contour" in q else (1.0, 0.0, 1.0, 0.0)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    cen, hlf = cm.blocked()
    pl = [p / r1 for p in cm.poles]
    ca = CE.clearance_cells(CE.pieces(CE.spec_of(*pa), -1), cen, hlf, pl)
    rk = CE.rank_candidates(cm, pa, cmin=99.0)               # none qualifies: sorted by clearance
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    for pb, cb in rk[:12]:
        if pb == pa or cb < ca + 0.01:
            continue
        sp = CE.spec_of(*pb)
        st, W, mm = CE.band_status(lat, sp, d, -1)
        if st != "clear":
            continue
        SG.CONTOUR.update(spec=sp, f=0.7, fu=1.0, beta=0.0, gam=0.0)
        F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
        step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
        print(f"{tag} record {k} arg {np.angle(x):+.4f}: contour A {pa} clearance {ca:.3f}; contour B {pb} clearance {cb:.3f}; Newton step of B from A's root {step:.1e} "
              f"({len(cm.poles)} poles, {cm.sec:.0f} s)", flush=True)
        if out_csv:
            with open(out_csv, "a") as fo:
                fo.write(f"{tag},{k},{np.angle(x)},{';'.join(map(str, pa))},{ca},{';'.join(map(str, pb))},{cb},{step}\n")
        return step < 1e-7
    print(f"{tag} record {k} arg {np.angle(x):+.4f}: no contour B of more clearance than A = {pa} ({ca:.3f}) with a clear band")
    return False


if __name__ == "__main__" and pos[0] == "twocont":
    sys.exit(0 if twocont(pos[1], int(pos[2]), out_csv=opt.get("csv"), tag=opt.get("tag", "")) else 1)
