"""The gap of the circle |x| = 12 between sectors 12 and 13, bridged from both sides (#363, proof/P5_scope.md 7.15).

Numerical evidence only. The family of tuned roots u(x) = (F_3/A, F_-3/A)(x) is analytic in x. Written in t = -i log(x/R) (x = R e^{i t}; on the circle t is
the angle) each record is a node (t, u, du/dt = du/dx i x). Two interpolants of the nodes of both sides:
    herm  the Hermite polynomial through values and slopes (divided differences with doubled nodes, 50 digits);
    aaa   the AAA rational function (Nakatsukasa, Sete, Trefethen 2018) through the values alone, its slope at the nodes checked against the stored du/dt.

    python3 complex_amp_bridge.py hidden FILE --a=A --b=B [--kind=aaa|herm] [--offs=0,0.01,..] [--bar=1e-6] [--csv=CSV] [--tag=T]
        a planted test: the records of FILE on the circle with a < t < b are hidden, the nodes are the records nearest to the offsets (rad) from the last record
        below a and from the first record above b, and the interpolant is compared with the hidden records (max over them of the larger relative error of
        u_3 and u_-3). Exit 0 when that is under --bar. --mutate=rot multiplies the upper side's u_-3 (and its slope) by e^{0.01 i}: exit 1.
    python3 complex_amp_bridge.py grid --csv=CSV: the tests of the tables of 7.15 (stretches of sectors 11, 12, 13, widths 0.10 to 0.01, the interpolants); exit 0 always
    python3 complex_amp_bridge.py predict LO_FILES HI_FILES ARG[,ARG..] [--kind=..] [--offs=..]
        the interpolant of the two sides' records at the angles ARG: u_+-3 by herm and aaa and how far they are from each other
    python3 complex_amp_bridge.py solve ... (see `solve` below)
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


def finish_point(x, guess, r1, cn, out, cap=1e-5, band=0.015, log=print, extra=None, tag=""):
    """the tuned root at x from the guess: the band of the contour cn at the guess (the cells choose another contour when it is not clear: `complex_amp_sector.choose`
    without the root check, as `go` does after a failed attempt), the Newton step with the weak-direction cap, the bands at the root (another contour with the Newton step
    from the root under 1e-7 when not clear), S_1; the record, with du/dx so that it joins the next fit, is appended to `out`. Returns the record"""
    import complex_amp_sector as S
    import complex_amp_jac as J
    import complex_amp_sing as SG
    SG.ProbC.JE = SG.make_jac_eval()
    S.R1CONST = r1
    t0 = time.time()
    which, pinfo = S.check_bands(x, guess, r1, cn, band)
    log(f"{tag} x {x:.5f} arg {np.angle(x):+.5f}: bands at the guess: {which} (lower mm {pinfo['lower_mm']:.1e}, W {pinfo['lower_W']:+.2f}), contour {cn.params}")
    nsw = 0
    if which == "upper":
        raise SystemExit("STOP: the upper band at the guess is not clear")
    if which == "lower":
        ok, sw = S.choose(x, guess, r1, cn, log, band, check_root=False)
        if not ok:
            raise SystemExit(f"STOP: no contour qualifies at the guess: {sw}")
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
    rec = dict(stage="arc c", t=1.0, x=S.c2(x), r1=r1, u=[S.c2(u[0]), S.c2(u[1])], du=[S.c2(res["du"][0]), S.c2(res["du"][1])], S=S.c2(Sv), spread=float(sp), rho=res["rho"],
               ndz=res["ndz"], contour=list(cn.params), band=info.get("lower_mm"), switched=bool(nsw), guess_err=err, sec=round(time.time() - t0, 1), bands=f"{info.get('lower')}/{info.get('upper')}")
    rec.update(extra or {})
    with open(out, "a") as fo:
        fo.write(json.dumps(rec) + "\n")
    log(f"   x {x:.5f} arg {np.angle(x):+.5f}: u_3 {u[0]:.8f} u_-3 {u[1]:.8f}, guess error {err:.2e}, rho {res['rho']:.1e}, contour {cn.params}, bands {info.get('lower')}/{info.get('upper')}, {time.time() - t0:.0f} s")
    return rec


def solve_point(files, arg, r1, out, kind="aaa", offs=None, cap=1e-5, band=0.015, log=print, exclude=(), tag=""):
    """the point at the angle arg from the interpolant of the pool (both sides' records at the matching radius r1, the gap's points among them), by `finish_point`;
    the contour is that of the nearest node"""
    import complex_amp_sector as S
    offs = OFFS["g10"] if offs is None else offs
    pool = [c for c in pool_nodes(files, r1) if all(abs(c["t"] - e) > 1e-9 for e in exclude)]
    nodes, (ea, eb) = side_nodes(pool, arg, offs)
    guess = Interp(nodes, kind)(np.array([arg + 0j]))[0]
    other = (Interp(side_nodes(pool, arg, OFFS["h4"])[0], "herm") if kind == "aaa" else Interp(nodes, "aaa"))(np.array([arg + 0j]))[0]     # the other interpolant, for its spread
    near = min(nodes, key=lambda c: abs(c["t"].real - arg))
    log(f"{tag} arg {arg:+.5f}: {kind} from {len(nodes)} nodes between {ea:+.4f} and {eb:+.4f}; the other interpolant differs by {float(np.max(np.abs(other - guess) / np.abs(guess))):.1e}")
    return finish_point(RAD * np.exp(1j * arg), guess, r1, S.Contours(tuple(near["contour"])), out, cap, band, log, tag=tag,
                        extra=dict(dx=float(eb - ea), predictor=kind, nodes=[round(c["t"].real, 6) for c in nodes], other=float(np.max(np.abs(other - guess) / np.abs(guess)))))


def cmd_solve(pos, opt):
    """solve FILES ARG --r1=R --out=FILE [--kind=aaa|herm] [--offs=NAME|list] [--cap=1e-5] [--par2]: one point (solve_point); FILES comma-separated"""
    import complex_amp_sing as SG
    SG.PAR2 = "par2" in opt
    offs = OFFS[opt["offs"]] if opt.get("offs") in OFFS else ([float(v) for v in opt["offs"].split(",")] if "offs" in opt else None)
    solve_point(pos[1].split(","), float(pos[2]), float(opt["r1"]), opt["out"], kind=opt.get("kind", "aaa"), offs=offs, cap=float(opt.get("cap", 1e-5)),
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
