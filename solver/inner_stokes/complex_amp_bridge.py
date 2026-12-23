"""The gap of the circle |x| = 12 between sectors 12 and 13, bridged from both sides (#363, proof/P5_scope.md 7.15).

Numerical evidence only. The family of tuned roots u(x) = (F_3/A, F_-3/A)(x) is analytic in x. Written in t = -i log(x/R) (x = R e^{i t}; on the circle t is
the angle) each record is a node (t, u, du/dt = du/dx i x). Two interpolants of the nodes of both sides:
    herm  the Hermite polynomial through values and slopes (divided differences with doubled nodes, 50 digits), in t; `hermx` the same in x;
    aaa   the AAA rational function (Nakatsukasa, Sete, Trefethen 2018) through the values alone, its slope at the nodes checked against the stored du/dt.
Offsets: the records nearest to given distances (rad) from the edge of each side (g10 = 0 .. 0.15 clustered at the edge, u10 = 10 points over 0.1, g6, w10 over 0.3, h3 h4 h5 = 3 to 5 records
within 0.05).

Planted tests (exit 0 when the error is under --bar, 1 otherwise):
    hidden FILE --a=A --b=B [--kind=aaa|herm] [--offs=NAME|d1,d2,..] [--bar=1e-6] [--tag=T]     the records of FILE on the circle with a < t < b are hidden, the nodes are the records at
        the offsets from the last record below a and the first above b, the interpolant is compared with the hidden ones (largest relative error of u_3 and u_-3). --mutate=rot turns the
        upper side's u_-3 (and slope) by e^{0.01 i}: exit 1.
    grid DIR --csv=CSV        the stretches of 7.15 (sectors 11, 12, 13 of DIR) at widths 0.10 .. 0.01 and every method; gridsummary CSV prints the table
    extrap DIR --csv=CSV      one side's records only (a chain's own side): the error at the distance d from its last record
    edge IN12 IN13            the real gap's own test: the last w of a front hidden, predicted from both sides and from the front's own records
The real gap (all of the following write records like `complex_amp_sector.py go`'s, with du/dx, so that `twocont` and `complex_amp_winding.py path` read them):
    ramp FILE K R1 --out=FILE [--dr0=2e-4 --cap=1e-4 --goal=3e-6 --band=0.012 --resume]     record K at another matching radius by a ramp of r1 at fixed x (every state kept: stage ramp###);
        the bands are checked at every state and the contour changed with the root check; --mutate=nostep one jump (exit 1)
    solve FILES ARG (--r1=R | --path=TA,TB,RA,RB) --out=FILE [--kind=aaa|herm] [--cap=1e-5]     one point from the interpolant (`finish_point`)
    walk 12|13 --in12 --in13 --outA --outB --path=TA,TB,RA,RB     the two fronts walked into the gap, one-sided Hermite guesses, the matching radius along a quintic step from RA (up to TA) to RB (from TB)
    neighbor FILES NEW K HELD --r1=R      the point K of NEW is consistent when the fit that has it predicts a held-out record better (--mutate=turn: exit 1)
    interpfile FILES --kind=.. --offs=.. --n=19 --out=FILE     the gap read from an interpolant, as records for the winding (not a measurement); phases SPEC ... the phase of u_3, u_-3 round the lower half
Needs no 80-bit np.longdouble.
"""
import json
import os
import sys
import time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp_rays as R        # noqa: E402

MUT = set()
RAD = 12.0
mp.mp.dps = 50
ROT = np.exp(0.01j)


# ---------------------------------------------------------------- the nodes
def read_nodes(fns, circle=True, withdu=True):
    """the records of the files (not failed, not stops, not copied seeds) as nodes: t = angle - i log(|x|/R), u (2), slope du/dt (2), r1 and contour; on the circle only
    when circle is set; sorted by t.real, one node per t"""
    out = {}
    for fn in fns:
        for q in R.read_records(fn):
            if q["stage"] == "fail" or q["stage"].startswith("stop") or q.get("seed"):
                continue
            x = complex(*q["x"])
            if circle and abs(abs(x) - RAD) > 1e-9 * RAD:
                continue
            if withdu and "du" not in q:
                continue
            t = -1j * np.log(x / RAD)
            u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
            d = np.array([complex(*q["du"][0]), complex(*q["du"][1])]) * 1j * x if "du" in q else None
            out[round(t.real, 12)] = dict(t=t, x=x, u=u, d=d, r1=q.get("r1"), contour=q.get("contour"), q=q, file=os.path.basename(fn))
    return [out[k] for k in sorted(out)]


def nearest(cands, target, taken):
    return min((c for c in cands if all(c is not o for o in taken)), key=lambda c: abs(c["t"].real - target))


def pick_side(nodes, edge, sign, offs):
    """sign -1: nodes at or below the edge (the lower side of a gap), +1: at or above it; for each offset the unused node nearest to edge + sign * offset"""
    cands = [c for c in nodes if sign * (c["t"].real - edge) >= -1e-12]
    got = []
    for o in offs:
        got.append(nearest(cands, edge + sign * o, got))
    return got


# ---------------------------------------------------------------- the interpolants
def herm_fit(nodes, comp, inx=False):
    """divided differences of the Hermite interpolant of component comp through values and slopes of the nodes (50 digits), in t (the angle) or, with inx, in x
    (the slope du/dx = du/dt / (i x))"""
    z, n = [], len(nodes)
    for c in nodes:
        zc = c["x"] if inx else c["t"]
        z += [mp.mpc(zc.real, zc.imag)] * 2
    Q = [[mp.mpc(0)] * (2 * n) for _ in range(2 * n)]
    for i, c in enumerate(nodes):
        Q[2 * i][0] = Q[2 * i + 1][0] = mp.mpc(c["u"][comp])
        Q[2 * i + 1][1] = mp.mpc(c["d"][comp] / (1j * c["x"])) if inx else mp.mpc(c["d"][comp])
    for j in range(1, 2 * n):
        for i in range(j, 2 * n):
            if j == 1 and i % 2 == 1:
                continue
            Q[i][j] = (Q[i][j - 1] - Q[i - 1][j - 1]) / (z[i] - z[i - j])
    return z, [Q[i][i] for i in range(2 * n)]


def herm_eval(fit, tt):
    z, co = fit
    out = []
    for T in np.atleast_1d(tt):
        T = mp.mpc(complex(T).real, complex(T).imag)
        p = co[-1]
        for i in range(len(co) - 2, -1, -1):
            p = p * (T - z[i]) + co[i]
        out.append(complex(p))
    return np.array(out)


def aaa_fit(Z, F, tol=1e-12):
    """AAA: support points z, values f and weights w of the barycentric rational r = sum w f / (x - z) / sum w / (x - z) through (Z, F) to tol of max |F|"""
    Z, F = np.asarray(Z, complex), np.asarray(F, complex)
    M = len(Z)
    J, z, f, w = list(range(M)), [], [], None
    Rv = np.mean(F) * np.ones(M)
    for _ in range(M - 1):
        j = int(np.argmax(np.abs(F - Rv)[J]))
        jj = J[j]
        z.append(Z[jj])
        f.append(F[jj])
        J.remove(jj)
        if len(J) < len(z):
            z.pop()
            f.pop()
            break
        Cm = 1.0 / (Z[J][:, None] - np.array(z)[None, :])
        A = F[J][:, None] * Cm - Cm * np.array(f)[None, :]
        _, _, Vh = np.linalg.svd(A, full_matrices=True)
        w = Vh[-1].conj()
        Rv = F.copy()
        Rv[J] = (Cm @ (w * np.array(f))) / (Cm @ w)
        if np.max(np.abs(F[J] - Rv[J])) <= tol * np.max(np.abs(F)):
            break
    return np.array(z)[:len(w)], np.array(f)[:len(w)], w


def aaa_eval(fit, x):
    z, f, w = fit
    out = np.empty(len(np.atleast_1d(x)), complex)
    for i, xx in enumerate(np.atleast_1d(x)):
        d = xx - z
        k = np.where(d == 0)[0]
        if len(k):
            out[i] = f[k[0]]
        else:
            c = w / d
            out[i] = (c @ f) / c.sum()
    return out


def aaa_slope(fit, x):
    """r'(x) of the barycentric form; at a support point z_k: -(1/w_k) sum_{j != k} w_j (f_j - f_k) / (z_j - z_k)"""
    z, f, w = fit
    out = np.empty(len(np.atleast_1d(x)), complex)
    for i, xx in enumerate(np.atleast_1d(x)):
        d = xx - z
        k = np.where(d == 0)[0]
        if len(k):
            k = k[0]
            m = np.arange(len(z)) != k
            out[i] = -np.sum(w[m] * (f[m] - f[k]) / (z[m] - z[k])) / w[k]
        else:
            c = w / d
            N, D = c @ f, c.sum()
            out[i] = (-(w / d ** 2) @ f + (N / D) * (w / d ** 2).sum()) / D
    return out


class Interp:
    """the interpolant of a set of nodes (both components): kind herm or aaa"""

    def __init__(self, nodes, kind, tol=1e-12):
        self.kind, self.nodes = kind, nodes
        self.inx = kind == "hermx"
        self.fit = []
        for comp in (0, 1):
            if kind in ("herm", "hermx"):
                self.fit.append(herm_fit(nodes, comp, self.inx))
            else:
                self.fit.append(aaa_fit([c["t"] for c in nodes], [c["u"][comp] for c in nodes], tol))

    def __call__(self, tt):
        tt = np.atleast_1d(tt)
        if self.inx:
            tt = RAD * np.exp(1j * tt)
        ev = aaa_eval if self.kind == "aaa" else herm_eval
        return np.array([ev(self.fit[k], tt) for k in (0, 1)]).T

    def slope_error(self):
        """AAA only: the largest relative difference of r' from the stored du/dt over the nodes (the check on the slopes, not used in the fit)"""
        if self.kind != "aaa":
            return float("nan")
        tt = np.array([c["t"] for c in self.nodes])
        e = 0.0
        for k in (0, 1):
            e = max(e, float(np.max(np.abs(aaa_slope(self.fit[k], tt) - np.array([c["d"][k] for c in self.nodes])) / np.abs(np.array([c["d"][k] for c in self.nodes])))))
        return e


def relerr(pred, truth):
    return np.max(np.abs(pred - truth) / np.abs(truth), axis=1)


# ---------------------------------------------------------------- the planted test
OFFS_LOCAL = [0, .005, .01, .015]
OFFS = dict(g10=[0, .005, .01, .02, .03, .045, .06, .08, .11, .15], g6=[0, .01, .03, .06, .1, .15], u10=list(np.linspace(0, .1, 10)),
            w10=[0, .01, .02, .035, .05, .075, .1, .15, .2, .3], h4=[0, .017, .033, .05], h3=[0, .025, .05], h5=[0, .0125, .025, .0375, .05])


def hidden(nodes_all, a, b, offs, kind, rot=False, tol=1e-12, side=None):
    """hide the circle's records with a < t < b, build the interpolant from the nodes at the offsets from the two edges, compare. The edges are the last record
    at or below a and the first at or above b (the gap is as wide as that, not as b - a)"""
    below = [c for c in nodes_all if c["t"].real <= a]
    above = [c for c in nodes_all if c["t"].real >= b]
    hid = [c for c in nodes_all if a < c["t"].real < b]
    if not below or not above or not hid:
        raise ValueError("no records at one of the sides, or none to hide")
    ea, eb = below[-1]["t"].real, above[0]["t"].real
    spans = dict(lo=ea - below[0]["t"].real, hi=above[-1]["t"].real - eb)
    span = min(spans.values()) if side is None else spans[side]
    ofs = [o for o in offs if o <= span + 1e-9]           # the same number of nodes on each side: the offsets the shorter side can give
    if len(ofs) < (3 if kind == "aaa" else 2):
        raise ValueError("too few nodes")
    lo, hi = pick_side(below, ea, -1, ofs), pick_side(above, eb, +1, ofs)
    if rot:                                      # the control: the upper side's u_-3 turned by 0.01 rad
        hi = [dict(c, u=c["u"] * np.array([1, ROT]), d=c["d"] * np.array([1, ROT])) for c in hi]
    if side == "lo":                              # extrapolation from one side only
        hi = []
    elif side == "hi":
        lo = []
    nodes = sorted(lo + hi, key=lambda c: c["t"].real)
    ip = Interp(nodes, kind, tol)
    tt = np.array([c["t"] for c in hid])
    e = relerr(ip(tt), np.array([c["u"] for c in hid]))
    mid = int(np.argmin([abs(c["t"].real - (ea + eb) / 2) for c in hid]))
    return dict(kind=kind, gap=eb - ea, n_nodes=len(nodes), n_hidden=len(hid), err_max=float(e.max()), err_mid=float(e[mid]), err_med=float(np.median(e)),
                slope_err=ip.slope_error(), t_lo=ea, t_hi=eb, err_by_dist=[(float(abs(c["t"].real - (ea if side == "lo" else eb))), float(v)) for c, v in zip(hid, e)])


def cmd_hidden(pos, opt):
    nodes = read_nodes([pos[1]])
    offs = OFFS[opt["offs"]] if opt.get("offs") in OFFS else [float(v) for v in opt.get("offs", "0,.005,.01,.02,.03,.045,.06,.08,.11,.15").split(",")]
    r = hidden(nodes, float(opt["a"]), float(opt["b"]), offs, opt.get("kind", "aaa"), rot="rot" in MUT)
    bar = float(opt.get("bar", 1e-6))
    ok = r["err_max"] < bar
    print(f"{opt.get('tag', '')} {os.path.basename(pos[1])} hide ({opt['a']}, {opt['b']}) gap {r['gap']:.4f} rad, {r['kind']} from {r['n_nodes']} nodes: {r['n_hidden']} hidden records, "
          f"error max {r['err_max']:.2e} mid {r['err_mid']:.2e} median {r['err_med']:.2e} (bar {bar:.0e}); slope check {r['slope_err']:.1e}: {'ok' if ok else 'FAIL'}")
    return ok


STRETCHES = [("s13_-0.90", 13, -0.90), ("s13_-1.00", 13, -1.00), ("s13_-1.15", 13, -1.15), ("s12_-1.50", 12, -1.50), ("s12_-1.52", 12, -1.52), ("s11_-1.75", 11, -1.75)]
METHODS = [("aaa", "g10"), ("aaa", "g6"), ("aaa", "u10"), ("aaa", "w10"), ("herm", "h3"), ("herm", "h4"), ("herm", "h5"), ("hermx", "h4")]
WIDTHS = (0.10, 0.07, 0.05, 0.03, 0.02, 0.01)


def cmd_grid(pos, opt):
    """the planted tests of 7.15: each stretch (a sector's file, a centre) at each width, each method; one CSV row each. The stretch s13_-1.15 is the one of
    the task (-1.20 to -1.10): the records of the circle below it start at -1.2514, so its gap is wider than its width"""
    d = pos[1]
    rows = []
    for name, sec, cen in STRETCHES:
        nodes = read_nodes([os.path.join(d, f"sector_R12_K16_{sec}.jsonl")])
        for w in WIDTHS:
            for kind, on in METHODS:
                try:
                    r = hidden(nodes, cen - w / 2, cen + w / 2, OFFS[on], kind)
                except (ValueError, IndexError):
                    continue
                rows.append((name, w, kind, on, r))
                print(f"{name} width {w}: gap {r['gap']:.4f} {kind} {on} ({r['n_nodes']} nodes): max {r['err_max']:.1e} mid {r['err_mid']:.1e} median {r['err_med']:.1e} slope {r['slope_err']:.0e}", flush=True)
    if opt.get("csv"):
        with open(opt["csv"], "w") as fo:
            fo.write("stretch,width,kind,offsets,gap,n_nodes,n_hidden,err_max,err_mid,err_median,aaa_slope_err\n")
            for name, w, kind, on, r in rows:
                fo.write(f"{name},{w},{kind},{on},{r['gap']:.6f},{r['n_nodes']},{r['n_hidden']},{r['err_max']:.4e},{r['err_mid']:.4e},{r['err_med']:.4e},{r['slope_err']:.3e}\n")
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] in ("hidden", "grid"):
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pp = [a for a in argv if not a.startswith("--")]
    oo = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    sys.exit(0 if (cmd_hidden if pp[0] == "hidden" else cmd_grid)(pp, oo) else 1)


# ---------------------------------------------------------------- the matching radius along the gap
PATH = None            # (t_a, t_b, r_a, r_b): r1 along the circle is r_a up to t_a, r_b from t_b, and a smooth step between (the quintic 10 z^3 - 15 z^4 + 6 z^5: no slope and no curvature at either end)


def r1_path(t):
    ta, tb, ra, rb = PATH
    z = min(1.0, max(0.0, (t - ta) / (tb - ta)))
    return ra + (rb - ra) * (10 * z ** 3 - 15 * z ** 4 + 6 * z ** 5)


def dr1_dt(t):
    ta, tb, ra, rb = PATH
    z = (t - ta) / (tb - ta)
    return 0.0 if z <= 0 or z >= 1 else (rb - ra) * (30 * z ** 2 - 60 * z ** 3 + 30 * z ** 4) / (tb - ta)


def du_dr1(x, p, Jm, r, A):
    """du/dr1 of the root p at x (u = p / A): -J^-1 dF/dr1 / A, dF/dr1 by the central difference 1e-4 of F"""
    import complex_amp_sing as SG
    h = 1e-4
    dF = (SG.ProbC(x, r + h).f(p) - SG.ProbC(x, r - h).f(p)) / (2 * h)
    return -np.linalg.solve(Jm, dF) / A


# ---------------------------------------------------------------- a point of the gap, from the interpolant
def pool_nodes(files, r1, circle=True):
    """the nodes of the files at the matching radius r1 (the interpolant needs one radius)"""
    return [c for c in read_nodes(files, circle=circle) if c["r1"] is not None and abs(c["r1"] - r1) < 1e-9]


def side_nodes(pool, arg, offs, ext=()):
    """the nodes of the interpolant for a target at the angle arg: the pool's records nearest to the offsets from the nearest record below and above arg"""
    below = [c for c in pool if c["t"].real < arg - 1e-12]
    above = [c for c in pool if c["t"].real > arg + 1e-12]
    ea, eb = below[-1]["t"].real, above[0]["t"].real
    span = min(ea - below[0]["t"].real, above[-1]["t"].real - eb)
    ofs = [o for o in offs if o <= span + 1e-9]
    return sorted(pick_side(below, ea, -1, ofs) + pick_side(above, eb, +1, ofs), key=lambda c: c["t"].real), (ea, eb)


def choose_guess(x, u, r1, cn, log, d=0.012, wide=0.025, budget=400.0, extra=40, tol=3e-5):
    """`complex_amp_sector.choose` at a predicted point: the contours are tried in its order (the one in use, small moves of it, 7.11's, the family by distance), each by its band at d
    and at `wide`, and each by the Newton step of its tuning from the guess u: under tol (the guess's own error, 1e-6 to 1e-5) is the same root, a step of order 1 is another root, a
    pole between the contours. (`choose` itself refuses every step over 1e-7, which a guess is never under, so at a guess it was run without the root check and took a contour with another root.)"""
    import complex_amp_sector as S
    import complex_amp_cells as CE
    import complex_amp_sing as SG
    A, F3, Fm3 = S.point_state(x, u, r1)
    cm = CE.cell_map(A, F3, Fm3, r1, -1)
    centres, halfs = cm.blocked()
    pl = [p / r1 for p in cm.poles]
    log(f"   cells: {cm.counts()}, {len(cm.poles)} poles, {cm.sec:.0f} s; present clearance {CE.clearance_cells(CE.pieces(cn.spec, -1), centres, halfs, pl):.3f}")
    allrows = CE.rank_candidates(cm, cn.params, cmin=99.0)
    rows = [r for r in allrows if r[1] >= 0.0]
    order = S.candidate_order(cn.params, rows)
    if not rows:
        order += [(tuple(round(float(v), 4) for v in p), "family, clearance < 0") for p, c in sorted([r for r in allrows if r[1] >= -0.04], key=lambda r: (-round(r[1], 2), CE.param_dist(r[0], cn.params)))]
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    t0, first, nt, nt_first, chosen = time.time(), None, 0, 0, None
    for params, lab in order:
        if time.time() - t0 > budget or (first is not None and nt - nt_first >= extra):
            break
        nt += 1
        sp = CE.spec_of(*params)
        st, W, mm = CE.band_status(lat, sp, d, -1)
        if st != "clear":
            continue
        SG.CONTOUR.update(spec=sp)
        F, Jm = SG.ProbC.JE(A, F3, Fm3, r1)
        step = float(np.max(np.abs(np.linalg.solve(Jm, F) / np.array([F3, Fm3]))))
        if step >= tol:
            log(f"   candidate {params} ({lab}): band clear but its root is {step:.1e} from the guess (a pole between the contours)")
            continue
        stw, _, _ = CE.band_status(lat, sp, wide, -1)
        if stw == "clear":
            chosen = (params, lab, wide, step)
            break
        if first is None:
            first, nt_first = (params, lab, d, step), nt
    chosen = chosen or first
    cn.apply()
    if chosen is None:
        log(f"   no contour: {nt} of {len(order)} tried in {time.time() - t0:.0f} s")
        return False
    params, lab, bd, step = chosen
    log(f"   contour {cn.params} -> {params} ({lab}): band clear at {bd}, its root {step:.1e} from the guess; {nt} tried in {time.time() - t0:.0f} s")
    cn.params = tuple(params)
    cn.apply()
    return True


def finish_point(x, guess, r1, cn, out, cap=1e-5, band=0.015, log=print, extra=None, tag="", guess_is_root=False, r1dot=0.0, prechoose=True):
    """the tuned root at x from the guess: the band of the contour cn at the guess (the cells choose another contour when it is not clear: `complex_amp_sector.choose`
    without the root check, as `go` does after a failed attempt), the Newton step with the weak-direction cap, the bands at the root (another contour with the Newton step
    from the root under 1e-7 when not clear), S_1; the record, with du/dx so that it joins the next fit, is appended to `out`. Returns the record"""
    import complex_amp_sector as S
    import complex_amp_jac as J
    import complex_amp_sing as SG
    SG.ProbC.JE = SG.make_jac_eval()
    S.R1CONST = r1
    t0 = time.time()
    if prechoose:
        which, pinfo = S.check_bands(x, guess, r1, cn, band)
        log(f"{tag} x {x:.5f} arg {np.angle(x):+.5f}: bands at the guess: {which} (lower mm {pinfo['lower_mm']:.1e}, W {pinfo['lower_W']:+.2f}), contour {cn.params}")
    else:
        which = "clear"        # as `go`: the contour in use is tried first; the bands are judged at the root
    nsw = 0
    if which == "upper":
        raise SystemExit("STOP: the upper band at the guess is not clear")
    if which == "lower":
        ok = S.choose(x, guess, r1, cn, log, band, check_root=True)[0] if guess_is_root else choose_guess(x, guess, r1, cn, log, band)
        if not ok:
            raise SystemExit("STOP: no contour qualifies at the guess")
        nsw += 1
    t1 = time.time()
    res = J.tune_point(x, guess, r1, cls=SG.ProbC, cap=cap, log=log)
    if not res["ok"]:
        raise SystemExit(f"STOP: Newton did not converge: {res['why']}")
    u = res["u"]
    err = float(np.max(np.abs(u - guess) / np.abs(u)))
    which, info = S.check_bands(x, u, r1, cn, band)
    log(f"   root after {res['its']} iterations, {time.time() - t1:.0f} s: the guess is off by {err:.2e}; bands at the root: {which}")
    if which == "upper":
        raise SystemExit("STOP: the upper band at the root is not clear")
    if which == "lower":
        ok, sw = S.choose(x, u, r1, cn, log, band)
        if not ok:
            raise SystemExit(f"STOP: no contour of the family qualifies at the root: {sw}")
        nsw += 1
        res = J.tune_point(x, u, r1, cls=SG.ProbC, cap=cap, log=log)
        if not res["ok"]:
            raise SystemExit(f"STOP: Newton did not converge on the new contour: {res['why']}")
        u = res["u"]
        which, info = S.check_bands(x, u, r1, cn, band)
    Sv, sp = J.read_S(x, u)
    du = res["du"]
    if r1dot != 0.0:        # along a path with r1 changing: du/dt of u(x(t), r1(t)), as the du/dx that belongs to it
        pr_ = SG.ProbC(x, r1)
        pr_.fj(res["p"])
        du = du + du_dr1(x, res["p"], pr_.fj(res["p"])[1], r1, pr_.A) * r1dot / (1j * x)
    rec = dict(stage="arc c", t=1.0, x=S.c2(x), r1=r1, r1dot=r1dot, u=[S.c2(u[0]), S.c2(u[1])], du=[S.c2(du[0]), S.c2(du[1])], S=S.c2(Sv), spread=float(sp), rho=res["rho"],
               ndz=res["ndz"], contour=list(cn.params), band=info.get("lower_mm"), switched=bool(nsw), guess_err=err, sec=round(time.time() - t0, 1), bands=f"{info.get('lower')}/{info.get('upper')}")
    rec.update(extra or {})
    with open(out, "a") as fo:
        fo.write(json.dumps(rec) + "\n")
    log(f"   x {x:.5f} arg {np.angle(x):+.5f}: u_3 {u[0]:.8f} u_-3 {u[1]:.8f}, guess error {err:.2e}, rho {res['rho']:.1e}, contour {cn.params}, bands {info.get('lower')}/{info.get('upper')}, {time.time() - t0:.0f} s")
    return rec


def solve_point(files, arg, r1, out, kind="aaa", offs=None, cap=1e-5, band=0.015, log=print, exclude=(), tag="", prechoose=True, local=0):
    """the point at the angle arg from the interpolant of the pool (both sides' records at the matching radius r1, the gap's points among them), by `finish_point`;
    the contour is that of the nearest node"""
    import complex_amp_sector as S
    offs = OFFS["g10"] if offs is None else offs
    pool = [c for c in (read_nodes(files) if PATH else pool_nodes(files, r1)) if all(abs(c["t"] - e) > 1e-9 for e in exclude)]
    if PATH:
        r1 = r1_path(arg)
    nodes, (ea, eb) = side_nodes(pool, arg, offs)
    other = Interp(nodes, "aaa")(np.array([arg + 0j]))[0]          # the two-sided AAA, for its spread from the guess
    if local:                                                       # the front's own records only: Hermite through four nodes 0.005 apart (the error is under 1e-6 within 0.004 to 0.008)
        own = [c for c in pool if local * (c["t"].real - arg) > 0]
        edge = max(c["t"].real for c in own) if local < 0 else min(c["t"].real for c in own)
        nodes = sorted(pick_side(own, edge, local, OFFS_LOCAL), key=lambda c: c["t"].real)
        kind = "herm"
    guess = Interp(nodes, kind)(np.array([arg + 0j]))[0]
    near = min(nodes, key=lambda c: abs(c["t"].real - arg))
    log(f"{tag} arg {arg:+.5f}: {kind} from {len(nodes)} nodes between {ea:+.4f} and {eb:+.4f}; the other interpolant differs by {float(np.max(np.abs(other - guess) / np.abs(guess))):.1e}")
    return finish_point(RAD * np.exp(1j * arg), guess, r1, S.Contours(tuple(near["contour"])), out, cap, band, log, tag=tag, r1dot=dr1_dt(arg) if PATH else 0.0, prechoose=prechoose,
                        extra=dict(dx=float(eb - ea), predictor=kind, nodes=[round(c["t"].real, 6) for c in nodes], other=float(np.max(np.abs(other - guess) / np.abs(guess)))))


def cmd_solve(pos, opt):
    """solve FILES ARG (--r1=R | --path=TA,TB,RA,RB) --out=FILE [--kind=aaa|herm] [--offs=NAME|list] [--cap=1e-5] [--par2]: one point (solve_point); FILES comma-separated"""
    import complex_amp_sing as SG
    SG.PAR2 = "par2" in opt
    offs = OFFS[opt["offs"]] if opt.get("offs") in OFFS else ([float(v) for v in opt["offs"].split(",")] if "offs" in opt else None)
    global PATH
    if "path" in opt:
        PATH = tuple(float(v) for v in opt["path"].split(","))
    solve_point(pos[1].split(","), float(pos[2]), float(opt.get("r1", 0.0)), opt["out"], kind=opt.get("kind", "aaa"), offs=offs, cap=float(opt.get("cap", 1e-5)),
                band=float(opt.get("band", 0.015)), exclude=[float(v) for v in opt["exclude"].split(",")] if opt.get("exclude") else (), tag=opt.get("tag", ""))
    return True


def cmd_neighbor(pos, opt):
    """neighbor FILES NEW.jsonl K HELD --r1=R [--kind=..] [--offs=..]: the new point K of NEW (a record of the gap) is consistent with the family when the interpolant that has it
    predicts a held-out record better than the one without it. HELD is the angle of the pool's record that is left out of both fits and predicted; exit 0 when the error with
    the point is smaller than without it. --mutate=turn: the new point's u_-3 turned by e^{0.01 i} (exit 1)"""
    r1 = float(opt["r1"])
    pool = pool_nodes(pos[1].split(","), r1)
    new = read_nodes([pos[2]])
    k = int(pos[3])
    held = min(pool, key=lambda c: abs(c["t"].real - float(pos[4])))
    pool = [c for c in pool if c is not held]
    nw = new[k]
    if "turn" in MUT:
        nw = dict(nw, u=nw["u"] * np.array([1, ROT]), d=nw["d"] * np.array([1, ROT]))
    offs = OFFS[opt["offs"]] if opt.get("offs") in OFFS else ([float(v) for v in opt["offs"].split(",")] if "offs" in opt else OFFS["g10"])
    kind = opt.get("kind", "aaa")
    res = []
    for with_new in (False, True):
        pl = sorted(pool + ([nw] if with_new else []), key=lambda c: c["t"].real)
        nodes, _ = side_nodes(pl, held["t"].real, offs)
        e = float(np.max(np.abs(Interp(nodes, kind)(np.array([held["t"]]))[0] - held["u"]) / np.abs(held["u"])))
        res.append((e, len(nodes), any(c is nw for c in nodes)))
    ok = res[1][0] < res[0][0]
    print(f"{opt.get('tag', '')} held-out record at {held['t'].real:+.5f} predicted ({kind}) without the point at {nw['t'].real:+.5f}: error {res[0][0]:.2e} ({res[0][1]} nodes); with it: {res[1][0]:.2e} "
          f"({res[1][1]} nodes, point in the fit: {res[1][2]}): {'better' if ok else 'NOT better'}")
    return ok


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] in ("solve", "neighbor"):
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    pp = [a for a in argv if not a.startswith("--")]
    oo = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    sys.exit(0 if (cmd_solve if pp[0] == "solve" else cmd_neighbor)(pp, oo) else 1)


def cmd_extrap(pos, opt):
    """extrap DIR: the error of an interpolant that has only one side's records (a chain's own side) at the distance d from the last of them, on the stretches of 7.15: for the
    records of a sector's file beyond the 'edge' (the nodes are those at the offsets from the edge, the rest of the circle beyond it is hidden). One CSV row per
    stretch, side, method, distance bin"""
    d = pos[1]
    rows = []
    EDGES = [("s13_-0.90", 13, -0.90), ("s13_-1.00", 13, -1.00), ("s12_-1.50", 12, -1.50), ("s12_-1.55", 12, -1.55), ("s11_-1.75", 11, -1.75), ("s11_-1.85", 11, -1.85)]
    bins = (0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10)
    for name, sec, edge in EDGES:
        nodes = read_nodes([os.path.join(d, f"sector_R12_K16_{sec}.jsonl")])
        for side in ("lo", "hi"):
            for kind, on in (("aaa", "g10"), ("aaa", "u10"), ("herm", "h4"), ("herm", "h5")):
                a, b = (edge, edge + 0.101) if side == "lo" else (edge - 0.101, edge)
                try:
                    r = hidden(nodes, a, b, OFFS[on], kind, side=side)
                except (ValueError, IndexError):
                    continue
                out = []
                for bi in bins:
                    e = [v for dd, v in r["err_by_dist"] if dd <= bi + 1e-12]
                    out.append(max(e) if e else float("nan"))
                rows.append((name, side, kind, on, r["n_nodes"], out))
                print(f"{name} nodes {side} {kind} {on} ({r['n_nodes']}): max error within " + " ".join(f"{bi}:{v:.0e}" for bi, v in zip(bins, out)), flush=True)
    if opt.get("csv"):
        with open(opt["csv"], "w") as fo:
            fo.write("stretch,side,kind,offsets,n_nodes," + ",".join(f"err_within_{b}" for b in bins) + "\n")
            for name, side, kind, on, n, out in rows:
                fo.write(f"{name},{side},{kind},{on},{n}," + ",".join(f"{v:.4e}" for v in out) + "\n")
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "extrap":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_extrap([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


def cmd_rampfit(pos, opt):
    """rampfit SRC K --r1=R --anchors=FILE[,FILE..] --out=FILE [--cap=C] [--nanch=N]: record K of SRC at the matching radius R without a ramp: the shift
    du = u(R) - u(r1 of the record) is smooth along the circle, so it is interpolated (Hermite, from the N nearest anchors, records already ramped to R by
    `complex_amp_sector.py r1ramp`, with their source records in SRC) and added to the record's root; the tuning from that guess is `finish_point`'s"""
    import complex_amp_sector as S
    import complex_amp_sing as SG
    SG.PAR2 = "par2" in opt
    rt = float(opt["r1"])
    src = read_nodes([pos[1]])
    k = int(pos[2])
    allrec = [c for c in src]
    q0 = [q for q in R.read_records(pos[1]) if q["stage"] != "fail" and not q["stage"].startswith("stop")][k]
    x0 = complex(*q0["x"])
    me = min(allrec, key=lambda c: abs(c["x"] - x0))
    anch = []
    for a in read_nodes(opt["anchors"].split(",")):
        s_ = min(allrec, key=lambda c: abs(c["x"] - a["x"]))
        if abs(s_["x"] - a["x"]) < 1e-9 and abs(a["r1"] - rt) < 1e-9 and abs(s_["r1"] - me["r1"]) < 1e-9:
            anch.append(dict(t=a["t"], x=a["x"], u=a["u"] - s_["u"], d=a["d"] - s_["d"]))
    nn = int(opt.get("nanch", 3))
    anch = sorted(anch, key=lambda c: abs(c["t"] - me["t"]))[:nn]
    anch.sort(key=lambda c: c["t"].real)
    if not anch:
        raise SystemExit("no anchor")
    dsh = np.array([herm_eval(herm_fit(anch, comp), np.array([me["t"]]))[0] for comp in (0, 1)]) if len(anch) > 1 else anch[0]["u"]
    guess = me["u"] + dsh
    print(f"record {k} at arg {me['t'].real:+.5f} r1 {me['r1']} -> {rt}: shift from {len(anch)} anchors at {[round(c['t'].real, 4) for c in anch]}, |shift/u| {np.abs(dsh / me['u'])}")
    finish_point(x0, guess, rt, S.Contours(tuple(me["contour"])), opt["out"], cap=float(opt.get("cap", 1e-3)), band=float(opt.get("band", 0.015)), tag=opt.get("tag", ""),
                 extra=dict(ramped_from=me["r1"], anchors=[round(c["t"].real, 5) for c in anch], src_record=k))
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "rampfit":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_rampfit([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


# ---------------------------------------------------------------- a record at another matching radius, every state kept
def ramp_record(fn, k, target, out, dr0=2e-4, cap=1e-4, goal=3e-6, log=print, band=0.015, maxsec=7200.0, resume=False):
    """record K of FN at the matching radius `target` by a ramp of r1 at fixed x (the idea of `complex_amp_sector.r1ramp`, whose steps do not converge here: the root
    moves by about 20 per unit r1 along the weak direction, 1e-2 for 5e-4, and the basin of Newton is smaller than that). At each state the slope of the root in r1 is formed
    from the Jacobian and the central difference of F in r1 (1e-4); the next guess is the cubic Hermite extrapolation of the last two states in r1 (a tangent step for the first),
    and Newton's iterations take the small weak-direction cap `cap`. The step grows by 1.6 when the guess was off by under `goal` and halves on a failure. Every state is
    appended to OUT (stage "ramp", with r1, u, du/dx), so that the phase of F_+-3 along the ramp is known; the bands are checked at the end. Exit 0 when the ramp
    reached the target with clear bands"""
    import complex_amp_sector as S
    import complex_amp_jac as J
    import complex_amp_sing as SG
    SG.ProbC.JE = SG.make_jac_eval()
    recs = [q for q in R.read_records(fn) if q["stage"] != "fail" and not q["stage"].startswith("stop")]
    q = recs[k]
    x = complex(*q["x"])
    u = np.array([complex(*q["u"][0]), complex(*q["u"][1])])
    cn = S.Contours(tuple(q["contour"]))
    r0 = q["r1"]
    if resume and os.path.exists(out):              # go on from the last state of an earlier run (its radius, root and contour)
        old = [w for w in R.read_records(out) if w["stage"].startswith("ramp") and w.get("src_record") == k]
        if old:
            q = dict(old[-1])
            r0, u = q["r1"], np.array([complex(*q["u"][0]), complex(*q["u"][1])])
            cn = S.Contours(tuple(q["contour"]))
            log(f"resumed from the state at r1 {r0:.6f}, contour {cn.params}")
    S.R1CONST = r0
    sgn = 1.0 if target > r0 else -1.0
    t0 = time.time()

    def slope(pr, p, Jm, r):
        """du/dr1 at the root p (relative to u): -J^-1 dF/dr1 / A"""
        h = 1e-4
        dF = (SG.ProbC(x, r + h).f(p) - SG.ProbC(x, r - h).f(p)) / (2 * h)
        return -np.linalg.solve(Jm, dF) / pr.A

    pr = SG.ProbC(x, r0)
    res0 = J.tune_point(x, u, r0, cls=SG.ProbC, cap=cap)
    if not res0["ok"]:
        log(f"STOP: the record is not a root at its own radius: {res0['why']}")
        return False
    hist = [(r0, res0["u"], slope(pr, res0["p"], res0["J"], r0))]
    r, dr, nstep, tried_choose = r0, sgn * dr0, 0, False
    while abs(target - r) > 1e-12 and time.time() - t0 < maxsec:
        rt = target if abs(target - r) <= abs(dr) * (1 + 1e-9) else r + dr
        ra, ua, da = hist[-1]
        hh = rt - ra
        if len(hist) >= 2:
            rb, ub, db = hist[-2]
            h = ra - rb
            s_ = (rt - rb) / h
            h00, h10, h01, h11 = 2 * s_ ** 3 - 3 * s_ ** 2 + 1, s_ ** 3 - 2 * s_ ** 2 + s_, -2 * s_ ** 3 + 3 * s_ ** 2, s_ ** 3 - s_ ** 2
            guess = h00 * ub + h10 * h * db + h01 * ua + h11 * h * da
        else:
            guess = ua + hh * da
        prt = SG.ProbC(x, rt)
        t1 = time.time()
        b = J.newton(prt.fj, prt.f, prt.to_p(guess), tol=J.TOL, cap=cap, maxit=12)
        if b["ok"] and np.max(np.abs(b["p"] / prt.A - ua) / np.abs(ua)) < 0.1:
            un = b["p"] / prt.A
            gerr = float(np.max(np.abs(un - guess) / np.abs(un)))
            which, binfo = S.check_bands(x, un, rt, cn, band)        # the contour must stay clear of every pole: else another one with the same root
            nsw_here = 0
            if which == "upper":
                log(f"STOP: the upper band is not clear at r1 {rt:.6f}")
                return False
            if which == "lower":
                ok_, sw_ = S.choose(x, un, rt, cn, log, band)
                if not ok_:
                    log(f"STOP: blocked at r1 {rt:.6f}: no contour of the family with the same root and a clear band ({sw_})")
                    return False
                prt = SG.ProbC(x, rt)
                b = J.newton(prt.fj, prt.f, prt.to_p(un), tol=J.TOL, cap=cap, maxit=12)
                if not b["ok"]:
                    log(f"STOP: Newton on the new contour at r1 {rt:.6f}: {b['why'][:60]}")
                    return False
                un = b["p"] / prt.A
                nsw_here = 1
            r = rt
            hist.append((r, un, slope(prt, b["p"], b["J"], r)))
            nstep += 1
            du = prt.du_dx(b["p"], b["J"])
            log(f"   r1 {ra:.6f} -> {r:.6f}{' (contour switched to ' + str(cn.params) + ')' if nsw_here else ''}: F_+-3 move by {np.max(np.abs(un - ua) / np.abs(ua)):.2e}, guess off by {gerr:.1e}, {b['its']} iterations, {time.time() - t1:.0f} s")
            q = dict(q, contour=list(cn.params))
            with open(out, "a") as fo:
                fo.write(json.dumps(dict(q, stage=f"ramp{nstep:03d}", r1=r, u=[S.c2(un[0]), S.c2(un[1])], du=[S.c2(du[0]), S.c2(du[1])], rho=b["rho"], ndz=b["ndz"], src_record=k)) + "\n")
            tried_choose = False
            if gerr < goal:
                dr *= 1.6
        else:
            dr /= 2
            log(f"   r1 {ra:.6f} -> {rt:.6f}: {'no convergence' if not b['ok'] else 'F_+-3 move by more than 10 %'} ({b.get('why', '')[:70]}); step halved to {dr:.2e}")
            if abs(dr) < 2e-5 and not tried_choose:     # a pole crossing the contour makes the root jump: choose the contour by its band at the guess, as `go` does
                tried_choose = True
                rt2 = ra + dr
                gg = ua + (rt2 - ra) * da
                which, pinfo = S.check_bands(x, gg, rt2, cn, band)
                log(f"   bands at the guess at r1 {rt2:.6f}: {which} (lower mm {pinfo['lower_mm']:.1e})")
                if which == "lower":
                    ok_, sw_ = S.choose(x, gg, rt2, cn, log, band, check_root=False)
                    log(f"   contour chosen: {ok_}, now {cn.params}")
                    if ok_:
                        dr = sgn * 2e-5
                        hist = hist[-1:]
                        hist[-1] = (ra, ua, da)
                        continue
            if abs(dr) < 1e-7:
                break
    if abs(target - r) > 1e-9:
        log(f"STOP: the ramp stopped at r1 {r:.6f} of {target}")
        return False
    which, info = S.check_bands(x, hist[-1][1], target, cn, band)
    log(f"record {k} x {x:.4f} (arg {np.angle(x):+.4f}) r1 {r0} -> {target} in {nstep} steps, {time.time() - t0:.0f} s: F_+-3 differ by "
        f"{np.max(np.abs(hist[-1][1] - u) / np.abs(u)):.2e} from the record; bands {which}")
    return which == "clear"


def cmd_ramp(pos, opt):
    """ramp FILE K R1 --out=FILE [--dr0=2e-4] [--cap=1e-4] [--par2]: `ramp_record`; --mutate=nostep: one jump to the target (exit 1 where the radii differ by much)"""
    import complex_amp_sing as SG
    SG.PAR2 = "par2" in opt
    return ramp_record(pos[1], int(pos[2]), float(pos[3]), opt["out"], dr0=1.0 if "nostep" in MUT else float(opt.get("dr0", 2e-4)), cap=float(opt.get("cap", 1e-4)),
                       goal=float(opt.get("goal", 3e-6)), band=float(opt.get("band", 0.015)), resume="resume" in opt)


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "ramp":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    sys.exit(0 if cmd_ramp([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


def cmd_fixramp(pos, opt):
    """fixramp RAMPFILE K --out=FILE [--cap=1e-4]: the end of a ramp (the last state of source record K in RAMPFILE) as a record of the family at its new radius: the bands of the
    contour at that state, another contour by the cells when the lower band is not clear, the tuning, and the move of the root from the ramp's state (exit 1 when over 1e-5: a pole
    between the contours, so not the same root). The record carries the ramp's source record and the contour used"""
    import complex_amp_sector as S
    import complex_amp_sing as SG
    SG.PAR2 = "par2" in opt
    k = int(pos[2])
    st = [w for w in R.read_records(pos[1]) if w["stage"].startswith("ramp") and w.get("src_record") == k][-1]
    x = complex(*st["x"])
    u = np.array([complex(*st["u"][0]), complex(*st["u"][1])])
    rec = finish_point(x, u, st["r1"], S.Contours(tuple(st["contour"])), opt["out"], cap=float(opt.get("cap", 1e-4)), band=float(opt.get("band", 0.015)), tag=opt.get("tag", ""),
                       extra=dict(src_record=k, ramped_from=0.22041), guess_is_root=True)
    print(f"record {k}: the root moved by {rec['guess_err']:.1e} from the ramp's last state")
    return rec["guess_err"] < 1e-5


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "fixramp":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_fixramp([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


# ---------------------------------------------------------------- a front walked into the gap, the other side's records in the fit
def fronts(opt):
    """the fronts of the two walks: the largest angle of sector 12's records and walk A's points, the smallest of sector 13's and walk B's"""
    def tmax_(fns):
        return [c["t"].real for c in read_nodes([f for f in fns if os.path.exists(f)])]
    return max(tmax_([opt["in12"], opt["outA"]])), min(tmax_([opt["in13"], opt["outB"]]))


def cmd_walk(pos, opt):
    """walk SIDE --in12=FILE --in13=FILE --outA=FILE --outB=FILE --path=TA,TB,RA,RB [--h0=0.005] [--hmax=0.02] [--gapstop=0.02] [--cap=5e-5] [--tmax=SECONDS]
    SIDE 12 walks the front of sector 12 forward (angle rising, points to outA), SIDE 13 the front of sector 13 backward (points to outB). The interpolant (AAA from the records
    at the offsets g10 from the two fronts) has the records of both sectors, both walks' points (read afresh at every step). The matching radius is r1_path(angle): 0.2 at
    sector 12's front, 0.22041 at sector 13's, a smooth step between (every record of the circle is on that path, and a gap point's slope carries d r1 / d t). A step is at
    most 0.4 of the gap between the fronts, follows (1e-5 / the last guess error)^(1/4) and halves when the point fails (no contour, no convergence). Both walks stop when the
    fronts are within gapstop. Exit 0 when they have"""
    global PATH
    PATH = tuple(float(v) for v in opt["path"].split(","))
    side = int(pos[1])
    SG_ = __import__("complex_amp_sing")
    SG_.PAR2 = "par2" in opt
    h, hmax, gapstop = float(opt.get("h0", 0.005)), float(opt.get("hmax", 0.02)), float(opt.get("gapstop", 0.02))
    cap, tmax, t0 = float(opt.get("cap", 5e-5)), float(opt.get("tmax", 1e9)), time.time()
    out = opt["outA"] if side == 12 else opt["outB"]
    files = [opt["in12"], opt["in13"], opt["outA"], opt["outB"]]
    nacc = nfail = 0
    pre = False
    while time.time() - t0 < tmax:
        fa, fb = fronts(opt)
        gap = fb - fa
        if gap <= gapstop:
            print(f"the fronts are {gap:.4f} apart (A {fa:+.5f}, B {fb:+.5f}): done, {nacc} points, {nfail} failed steps", flush=True)
            return True
        step = min(h, (0.35 if side == 12 else 0.65) * gap, hmax)
        arg = fa + step if side == 12 else fb - step
        t1 = time.time()
        try:
            rec = solve_point([f for f in files if os.path.exists(f)], arg, 0.0, out, kind="aaa", cap=cap, band=float(opt.get("band", 0.012)), tag=f"[{side}] #{nacc}", prechoose=pre, local=-1 if side == 12 else +1)
        except SystemExit as e:
            nfail += 1
            pre = True            # after a failed attempt the contour is chosen at the guess first, as `go` does
            h = step / 2
            print(f"[{side}] failed step to {arg:+.5f} (step {step:.4f}, {time.time() - t1:.0f} s): {str(e)[:150]}; the step is now {h:.4f}", flush=True)
            if h < 5e-4:
                print("STOP: the step fell under 5e-4", flush=True)
                return False
            continue
        nacc += 1
        pre = False
        h = float(np.clip(step * (1e-5 / max(rec["guess_err"], 1e-9)) ** 0.25, 0.5 * step, 1.5 * step))
        print(f"[{side}] accepted {arg:+.5f}: guess error {rec['guess_err']:.1e} (the two interpolants differ by {rec['other']:.1e}), {time.time() - t1:.0f} s, next step {h:.4f}", flush=True)
    return False


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "walk":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_walk([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


# ---------------------------------------------------------------- the gap read from the interpolants (not a measurement)
def cmd_interpfile(pos, opt):
    """interpfile FILES --kind=aaa|herm [--offs=g10] --out=FILE [--n=11] [--ta=-1.41704 --tb=-1.31709]: the interpolant of the records of FILES (both sides) at n angles between
    ta and tb (ends excluded), written as records (stage "interp", no du) for `complex_amp_winding.py path`, and printed: the smallest |u_+-3|, the phase change of each over the
    gap (end to end, from the interpolant's own steps) and the largest step. These are readings of an interpolant over a gap that is not walked."""
    nodes = read_nodes(pos[1].split(","))
    ta, tb = float(opt.get("ta", -1.41704)), float(opt.get("tb", -1.31709))
    ns, _ = side_nodes(nodes, 0.5 * (ta + tb), OFFS[opt.get("offs", "g10")] if opt.get("offs", "g10") in OFFS else [float(v) for v in opt["offs"].split(",")])
    ip = Interp(ns, opt.get("kind", "aaa"))
    n = int(opt.get("n", 11))
    tt = np.linspace(ta, tb, n + 2)[1:-1]
    vals = ip(tt.astype(complex))
    ends = [min(nodes, key=lambda c: abs(c["t"].real - t)) for t in (ta, tb)]
    full = np.vstack([ends[0]["u"], vals, ends[1]["u"]])
    with open(opt["out"], "w") as fo:
        for t, v in zip(tt, vals):
            fo.write(json.dumps(dict(stage="interp", t=1.0, x=[float(RAD * np.cos(t)), float(RAD * np.sin(t))], u=[[v[0].real, v[0].imag], [v[1].real, v[1].imag]], r1=None)) + "\n")
    for k, name in enumerate(("u_3", "u_-3")):
        st = np.angle(full[1:, k] / full[:-1, k])
        print(f"{opt.get('kind', 'aaa')} {name}: |u| at the ends {abs(full[0, k]):.4f} {abs(full[-1, k]):.4f}, smallest over the gap {np.abs(full[:, k]).min():.4f}, phase change {st.sum():+.4f} rad, largest step {np.abs(st).max():.3f}")
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "interpfile":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_interpfile([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


# ---------------------------------------------------------------- where the turn of the winding comes from
def cmd_phases(pos, opt):
    """phases SPEC ... [--csv=FILE]: the lower half as `complex_amp_winding.py path` reads it (SPEC = FILE[:rev][:off][:sort]): the unwrapped phase of u_3 and u_-3 (u = F/A) against
    the angle phi (pi to 2 pi, x = R e^{i phi}) at every 0.25 rad, the smallest |u_+-3| and where, and the net turn of each over the half and over 0.5 rad windows (the
    largest). A winding of 1 of the whole circle is the net turn over the lower half over pi (the upper half is its mirror)"""
    import complex_amp_winding as W
    pts = W.path_points(RAD, pos[1:])
    phi = np.array([p["phi"] for p in pts])
    out = {}
    for k, name in enumerate(("u_3", "u_-3")):
        u = np.array([p["u"][k] for p in pts])
        ph = np.cumsum(np.concatenate([[np.angle(u[0])], np.angle(u[1:] / u[:-1])]))
        out[name] = (u, ph)
        i = int(np.argmin(np.abs(u)))
        net = ph[-1] - ph[0]
        w = [(ph[j] - ph[i0]) for i0 in range(0, len(ph), 5) for j in [int(np.searchsorted(phi, phi[i0] + 0.5))] if j < len(ph)]
        print(f"{name}: phase {ph[0]:+.3f} at phi {phi[0]:.3f} to {ph[-1]:+.3f} at phi {phi[-1]:.3f}: net turn {net:+.4f} rad over the lower half; smallest |u| {abs(u[i]):.4g} at phi {phi[i]:.3f} (x = R e^(i {phi[i] - 2 * np.pi:+.3f})); "
              f"largest turn over 0.5 rad {max(w, key=abs):+.3f}")
    rows = []
    for g in np.arange(np.pi, 2 * np.pi + 1e-9, 0.25):
        i = int(np.argmin(np.abs(phi - g)))
        rows.append((phi[i], out["u_3"][1][i], out["u_-3"][1][i], abs(out["u_3"][0][i]), abs(out["u_-3"][0][i])))
        print(f"   phi {phi[i]:.3f} (arg x {phi[i] - 2 * np.pi:+.3f}): phase u_3 {rows[-1][1]:+.3f} u_-3 {rows[-1][2]:+.3f}; |u_3| {rows[-1][3]:.4f} |u_-3| {rows[-1][4]:.4f}")
    if opt.get("csv"):
        with open(opt["csv"], "w") as fo:
            fo.write("phi,phase_u3,phase_um3,abs_u3,abs_um3\n")
            for i in range(0, len(phi)):
                fo.write(f"{phi[i]:.6f},{out['u_3'][1][i]:.6f},{out['u_-3'][1][i]:.6f},{abs(out['u_3'][0][i]):.6e},{abs(out['u_-3'][0][i]):.6e}\n")
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "phases":
    argv = sys.argv[1:]
    sys.exit(0 if cmd_phases([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)


def cmd_gridsummary(pos, opt):
    """gridsummary CSV: per width and method, the smallest, median and largest `err_max` of the CSV `grid` wrote, over the stretches whose gap is about the width (the stretch
    s13_-1.15 has no records of the circle between -1.1692 and -1.2514 and is listed apart)"""
    import csv
    rows = list(csv.DictReader(open(pos[1])))
    for w in sorted({r["width"] for r in rows}, key=float, reverse=True):
        for m in sorted({(r["kind"], r["offsets"]) for r in rows}):
            sel = [r for r in rows if r["width"] == w and (r["kind"], r["offsets"]) == m and r["stretch"] != "s13_-1.15"]
            sp = [r for r in rows if r["width"] == w and (r["kind"], r["offsets"]) == m and r["stretch"] == "s13_-1.15"]
            if not sel:
                continue
            v = np.array([float(r["err_max"]) for r in sel])
            print(f"width {w:>5} {m[0] + ':' + m[1]:9s} min {v.min():.0e} median {np.median(v):.0e} max {v.max():.0e} (n={len(v)}, gaps {min(float(r['gap']) for r in sel):.3f} to {max(float(r['gap']) for r in sel):.3f})"
                  + (f"; s13_-1.15 {float(sp[0]['err_max']):.0e} (gap {float(sp[0]['gap']):.3f})" if sp else ""))
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "gridsummary":
    sys.exit(0 if cmd_gridsummary([a for a in sys.argv[1:] if not a.startswith("--")], {}) else 1)


def cmd_edge(pos, opt):
    """edge IN12 IN13: the real gap's own test. The last w (0.005, 0.01, 0.02, 0.03 rad) of one front is hidden and its records are predicted (a) by the two-sided AAA / Hermite
    from the nodes of both sides (the way a point in the middle of the gap would be) and (b) by the Hermite through four of the front's own records 0.005 apart; the error at the distance d
    from the front that is left. The stretches of `grid` are inside one sector with its matching radius: the gap is not (u_-3 changes by a factor 2 across it)"""
    n12, n13 = read_nodes([pos[1]]), read_nodes([pos[2]])
    ea, eb = max(c["t"].real for c in n12), min(c["t"].real for c in n13)
    for name, front, sgn in (("12", ea, -1), ("13", eb, +1)):
        for w in (0.005, 0.01, 0.02, 0.03):
            if sgn < 0:
                hid, own, other = [c for c in n12 if c["t"].real > front - w], [c for c in n12 if c["t"].real <= front - w], n13
            else:
                hid, own, other = [c for c in n13 if c["t"].real < front + w], [c for c in n13 if c["t"].real >= front + w], n12
            keep = sorted(own + other, key=lambda c: c["t"].real)
            e0 = max(c["t"].real for c in own) if sgn < 0 else min(c["t"].real for c in own)
            for label in ("two-sided aaa g10", "own herm k4 0.005"):
                out = []
                for h in hid[::max(1, len(hid) // 5)]:
                    arg = h["t"].real
                    if label.startswith("two"):
                        ns, _ = side_nodes(keep, arg, OFFS["g10"])
                        v = Interp(ns, "aaa")(np.array([h["t"]]))[0]
                    else:
                        ns = sorted(pick_side(own, e0, sgn, OFFS_LOCAL), key=lambda c: c["t"].real)
                        v = Interp(ns, "herm")(np.array([h["t"]]))[0]
                    out.append((abs(arg - e0), float(np.max(np.abs(v - h["u"]) / np.abs(h["u"])))))
                print(f"front {name}, last {w} rad hidden, {label}: " + " ".join(f"d={d:.4f}:{e:.0e}" for d, e in sorted(out)))
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "edge":
    sys.exit(0 if cmd_edge([a for a in sys.argv[1:] if not a.startswith("--")], {}) else 1)


def cmd_junction(pos, opt):
    """junction FILE_A FILE_B [--bar=1e-6]: the records of the two chains at the same point of the circle (|x - x'| under 1e-7 R) and the matching radius: F_+-3 against each other.
    Exit 0 when there is such a point and every one agrees to the bar. --mutate=swap exchanges F_3 and F_-3 of the first file's records (exit 1 when the chains agree: the control)"""
    bar = float(opt.get("bar", 1e-6))
    A, B = read_nodes([pos[1]], withdu=False), read_nodes([pos[2]], withdu=False)
    rows = []
    for a in A:
        b = min(B, key=lambda c: abs(c["x"] - a["x"]))
        if abs(b["x"] - a["x"]) > 1e-7 * RAD or abs((a["r1"] or 0) - (b["r1"] or 0)) > 1e-9:
            continue
        ua = a["u"][::-1] if "swap" in MUT else a["u"]
        rows.append((a["t"].real, float(np.max(np.abs(ua - b["u"]) / np.abs(b["u"]))), a["r1"]))
    for t, e, r1 in rows:
        print(f"arg {t:+.5f} r1 {r1:.5f}: F_+-3 of the two chains differ by {e:.2e} (bar {bar:.0e}): {'ok' if e < bar else 'FAIL'}")
    if not rows:
        print("no point of the two chains in common at one matching radius")
        return False
    return all(e < bar for _, e, _ in rows)


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "junction":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    sys.exit(0 if cmd_junction([a for a in argv if not a.startswith("--")], {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}) else 1)
