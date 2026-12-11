"""Scan the sonic point for solutions that are analytic through it and regular at the centre (numerical evidence).

For each sonic parameter w_s on a grid and each real slope root of the sonic quadratic (yahil_core.slope_roots), take
the analytic series at the sonic point (yahil_core.sonic_series), Taylor-step inward (yahil_core.step_series) to
y_a, and measure the regularity defect there: d = y_a^3 (w - w_reg), w_reg the value at y_a of the regular
one-parameter family (origin_series) that has the same R at y_a (a fixed point on R0).  A regular solution has d = 0.
(y_a^3 (w - a/3), as scan_branch.py records it, is offset by c y_a^5 from 0 at a regular solution.)  Irregular ones
have w - a/3 ~ C y^-3, so d -> C, and often break down (a step below 1e-6 y) before y_a; their sign is sign(w - a/3) at
the last good point.  A candidate is a grid neighbour pair of one root with opposite sign; bisection on w_s refines it,
and it counts as a solution (ZERO) only if both ends reach y_a and |d| closes to <= 1e-6 (else JUMP, a boundary
between two failures).  Roots are labelled by continuity in w_s from the homogeneous solution (w_s = a/3, slope 0):
H is its root, O the other.  Method: Hunter 1977 / Guo-Hadzic-Jang 2021 shooting, as in lp_core / yahil_core.
  scan:    sonic_scan.py scan --gamma 1 --pS 1 --lo 0.4037 --hi 8 --step 0.01 --out points.jsonl [--part i/N]
  refine:  sonic_scan.py refine --points points.jsonl --out roots.jsonl [--bits 192 --n 28]
  export:  sonic_scan.py export points.jsonl... --csv out.csv   (flat CSV of jsonl files)
  solutions: sonic_scan.py solutions RAW --csv data/sonic_solutions.csv   (every solution found by the runs under RAW,
           the raw-data folder AC30-sprite2/raw)
Controls: sonic_scan_controls.py, sonic_scan_offline.py, sonic_scan_xcheck.py (mutations: --mutate slope|pS|bksign, --rootonly O).
"""
import sys, os, json, time, argparse, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
import yahil_core as yc
from yahil_core import P, mid, evalpoly, radius_est, step_series, sonic_point, slope_roots, sonic_series, origin_series

YA = '0.002'
NCP = 6


def fl(x):
    return float(x.mid())


def finite(*cs):
    return all(c.is_finite() for cl in cs for c in cl)


def make_p(gamma, pS, mutate):
    ps = arb(pS)
    d1 = 0
    if mutate == 'pS':
        ps = ps * (1 + arb('1e-6'))
    if mutate == 'slope':
        d1 = arb('1e-3')
    return P(arb(gamma), pS=ps, d1=d1)


def D1s(ws, p, Ls):
    """Derivative of D = pS S - y^2 w^2 along each slope root at the sonic point (yahil_continue.diagnostics)."""
    Rs, Ss, ys = sonic_point(ws, p)
    return [p.pS * (p.g - 1) * Ss * L - 2 * ys * ws * ws - 2 * ys * ys * ws * ((p.a - 3 * ws) / ys - ws * L) for L in Ls]


def defect(ya, Rt, wt, p, no):
    """d = ya^3 (w - w_reg(R0*)), R0* with R(ya; R0*) = Rt by the fixed point R0 <- R0 + Rt - R(ya; R0), kept within
    [Rt/4, 4 Rt] (outside it the origin series at ya is not valid).  Where it does not converge (the trajectory is far
    from the regular family, w - a/3 of order 1), d = ya^3 (w - a/3): same sign, since the regular offset c ya^2 is small there."""
    fallback = (ya ** 3 * (wt - p.a / 3), None, False)
    if not (Rt.is_finite() and wt.is_finite() and fl(Rt) > 0):
        return fallback
    R0, lo, hi = Rt, 0.25 * fl(Rt), 4 * fl(Rt)
    for _ in range(14):
        rc, sc, wc = origin_series(R0, no, p)
        if not finite(rc, sc, wc):
            return fallback
        dR = Rt - evalpoly(rc, ya)
        R0 = mid(R0 + dR)
        if not (R0.is_finite() and lo <= fl(R0) <= hi):
            return fallback
        if abs(fl(dR)) <= 1e-28 * abs(fl(R0)):
            rc, sc, wc = origin_series(R0, no, p)
            d = ya ** 3 * (wt - evalpoly(wc, ya))
            return (d, R0, True) if (d.is_finite() and finite(rc, sc, wc)) else fallback
    return fallback


def back(ws, Lroot, p, n, tol, no, maxsteps=1500, series=None):
    """Series at the sonic point on the slope root nearest Lroot (or the given series (r, s, w, ys, L)), inward to ya.
    Returns a dict."""
    ya = arb(YA).mid()
    out = dict(status='breakdown', d=None, sign=0, yb=None, R0=None, steps=0, rad=None)
    try:
        r, s, w, ys, Lv = series if series is not None else sonic_series(ws, n, p, Lroot)
    except (ValueError, ZeroDivisionError, ArithmeticError):
        out['status'] = 'noroot'
        return out
    if not finite(r, s, w):
        out['status'] = 'noseries'
        return out
    rad = radius_est([r, s, w], n)
    out['rad'] = rad
    out['L'] = Lv
    a3 = p.a / 3
    ds = arb(0.05 * min(rad, fl(ys))).mid()
    y = mid(ys - ds)
    R, S, W = mid(evalpoly(r, -ds)), mid(evalpoly(s, -ds)), mid(evalpoly(w, -ds))
    cps = [arb(YA).mid() / arb(10) ** k for k in range(NCP)]       # checkpoints ya, ya/10, ...: first one with a match wins
    cps = [mid(c) for c in cps]
    ic = 0
    yend = cps[0]
    for k in range(maxsteps):
        out['steps'] = k
        try:
            rc, sc, wc = step_series(y, R, S, W, n, p)
        except (ValueError, ZeroDivisionError, ArithmeticError):
            break
        if not finite(rc, sc, wc):
            break
        rd = radius_est([rc, sc, wc], n)
        h = rd * 10 ** (-tol / n) * 0.8
        if h < 1e-6 * fl(y):
            break
        out['yb'] = fl(y); out['wb'] = fl(W - a3)
        last = h >= fl(y - yend)
        hh = (yend - y) if last else arb(-h).mid()
        R, S, W = mid(evalpoly(rc, hh)), mid(evalpoly(sc, hh)), mid(evalpoly(wc, hh))
        y = yend if last else mid(y + hh)
        if not finite([R, S, W]):
            break
        if last:
            d, R0, conv = defect(yend, R, W, p, no)
            if conv:
                out.update(status='reached', d=fl(d), d_str=d.mid().str(20, radius=False), R0=R0.mid().str(30, radius=False),
                           fp=True, yb=fl(yend), wb=fl(W - a3), ya_used=fl(yend))
                out['sign'] = 1 if fl(d) >= 0 else -1
                return out
            ic += 1
            out['late'] = ic
            if ic >= len(cps):
                break
            yend = cps[ic]
    # a true breakdown (step below 1e-6 y, non-finite) has the sign of (w - a/3) at the last good point; running out of
    # steps or checkpoints without either is `capped`: the trajectory is still oscillating, its sign means nothing
    wb = out.get('wb')
    if out['steps'] >= maxsteps - 1 or out.get('late', 0) >= len(cps):
        out['status'] = 'capped'
        out['sign'] = 0
        return out
    out['sign'] = 0 if wb is None else (1 if wb >= 0 else -1)
    return out


def float_ys(ws, g, pS, gr=1.0):
    a = 4 - 3 * g
    Rs = a * (2 * ws * ws + (g - 1) * (ws + (2 - g))) / (2 * gr * ws)
    return math.sqrt(pS * g * Rs ** (g - 1)) / ws


def ws_from_ys(ys, g, pS):
    """Invert y_s(w_s) (decreasing in w_s on the window used) by bisection in floats."""
    lo, hi = 1e-4, 50.0
    for _ in range(200):
        m = math.sqrt(lo * hi)
        if float_ys(m, g, pS) > ys:
            lo = m
        else:
            hi = m
    return math.sqrt(lo * hi)


def make_grid(gamma, pS, lo, hi, step, ylist=None):
    ys = list(ylist) if ylist else [lo + i * step for i in range(int(round((hi - lo) / step)) + 1)]
    g, ps = float(gamma), float(pS)
    out = []
    for i, y in enumerate(ys):
        if abs(g - 1) < 1e-15:
            ws = mid(arb(pS).sqrt() / arb(repr(y)))
        else:
            ws = arb(ws_from_ys(y, g, ps)).mid()
        out.append((i, y, ws))
    return out


def track(ws_list, roots_list, seedw, seedL):
    """Label roots by continuity in w_s: returns, per point, (L_H, L_O) or None (no real roots)."""
    N = len(ws_list)
    lab = [None] * N
    ok = [i for i in range(N) if roots_list[i] is not None]
    if not ok:
        return lab
    i0 = min(ok, key=lambda i: abs(ws_list[i] - seedw))
    a, b = roots_list[i0]
    lab[i0] = (a, b) if abs(a - seedL) <= abs(b - seedL) else (b, a)
    for direction in (1, -1):
        prev = [i0]
        i = i0 + direction
        while 0 <= i < N:
            if roots_list[i] is None:
                i += direction
                continue
            h1 = lab[prev[-1]][0]
            if len(prev) >= 2:
                w2, w1, w0 = ws_list[i], ws_list[prev[-1]], ws_list[prev[-2]]
                pred = h1 + (h1 - lab[prev[-2]][0]) * (w2 - w1) / (w1 - w0)
            else:
                pred = h1
            a, b = roots_list[i]
            lab[i] = (a, b) if abs(a - pred) <= abs(b - pred) else (b, a)
            prev.append(i)
            i += direction
    return lab


def resonant(ratio, tol=1e-4):
    """Series of a root is resonant at order m when D1(other)/D1(this) = m, m >= 2 integer; its order-m coefficient
    grows like 1/|ratio - m|, so only a window of 1e-4 around m is dropped (nearres: 0.02 is recorded)."""
    if ratio is None or not math.isfinite(ratio) or ratio < 1.5:
        return 0
    m = round(ratio)
    return m if (m >= 2 and abs(ratio - m) < tol) else 0


def cmd_scan(a):
    global YA
    YA = a.ya
    ctx.prec = a.bits
    p = make_p(a.gamma, a.pS, a.mutate)
    ylist = [float(x) for x in open(a.ylist).read().replace(',', ' ').split()] if a.ylist else None
    grid = make_grid(a.gamma, a.pS, a.lo, a.hi, a.step, ylist)
    roots_list, info = [], []
    for (i, y, ws) in grid:
        rt, disc = slope_roots(ws, p)
        if rt is None:
            roots_list.append(None); info.append(None)
        else:
            Ls = [fl(rt[0]), fl(rt[1])]
            roots_list.append(Ls)
            info.append((rt, D1s(ws, p, rt), disc))
    seedw = float(a.seedws) if a.seedws else fl(p.a / 3)
    lab = track([fl(g[2]) for g in grid], roots_list, seedw, float(a.seedL))
    part = a.part.split('/') if a.part else ['0', '1']
    pi, pn = int(part[0]), int(part[1])
    mine = [k for k in range(len(grid)) if k % pn == pi]
    which = a.roots.split(',')
    t0 = time.time()
    with open(a.out, 'a') as f:
        for k in mine:
            i, y, ws = grid[k]
            Rs, Ss, ys = sonic_point(ws, p)
            if lab[k] is None:
                f.write(json.dumps(dict(gamma=a.gamma, pS=a.pS, i=i, ws=ws.mid().str(30, radius=False), ys=fl(ys), root='-', status='noroot', sign=0, sdisc=fl(info[k][2]) if info[k] else None)) + '\n')
                continue
            rt, d1, disc = info[k]
            for lbl, idx in (('H', 0), ('O', 1)):
                if lbl not in which:
                    continue
                Lr = rt[0] if abs(fl(rt[0]) - lab[k][idx]) <= abs(fl(rt[1]) - lab[k][idx]) else rt[1]
                this = 0 if Lr is rt[0] else 1
                d1this, d1other = fl(d1[this]), fl(d1[1 - this])
                ratio = d1other / d1this if d1this != 0 else float('nan')
                t1 = time.time()
                res = back(ws, mid(Lr), p, a.n, a.tol, a.no)
                if a.mutate == 'bksign' and res['status'] == 'breakdown':
                    res['sign'] = -res['sign']
                rec = dict(gamma=a.gamma, pS=a.pS, i=i, ws=ws.mid().str(30, radius=False), ys=fl(ys), root=lbl, L=fl(Lr),
                           ratio=ratio, kind='node' if ratio > 0 else 'saddle', resonant=resonant(ratio), nearres=resonant(ratio, 0.02), secs=round(time.time() - t1, 3))
                rec.update({k2: v for k2, v in res.items() if k2 not in ('L',)})
                f.write(json.dumps(rec) + '\n')
            f.flush()
    print('scan done: %d grid points of %d, %.0fs' % (len(mine), len(grid), time.time() - t0), flush=True)


def cls_of(r):
    """Class of a scan point: 'S' (capped: the trajectory runs on to the singular centre solution), else the sign (+1/-1)
    of d (matched) or of w - a/3 at its breakdown; 0 if unusable."""
    if r['status'] == 'capped':
        return 'S'
    if r['status'] == 'breakdown' and r.get('steps', 0) >= 1499:
        return 'S'
    return r['sign'] if r['status'] in ('reached', 'breakdown') else 0


def eval_point(wsv, Lguess, p, a, bits_n):
    ws = arb(wsv).mid()
    rt, disc = slope_roots(ws, p)
    if rt is None:
        return dict(status='noroot', sign=0), None
    Lr = rt[0] if abs(fl(rt[0]) - Lguess) <= abs(fl(rt[1]) - Lguess) else rt[1]
    return back(ws, mid(Lr), p, a.n, a.tol, a.no), fl(Lr)


def cmd_refine(a):
    global YA
    YA = a.ya
    ctx.prec = a.bits
    pts = [json.loads(l) for l in open(a.points)]
    p = make_p(pts[0]['gamma'], pts[0]['pS'], a.mutate)
    by = {}
    for r in pts:
        by.setdefault(r['root'], {})[r['i']] = r
    cands = []
    for lbl, d in by.items():
        if lbl == '-':
            continue
        idx = sorted(d)
        use = [i for i in idx if cls_of(d[i]) != 0 and not d[i]['resonant']]
        for u, v in zip(use, use[1:]):
            if cls_of(d[u]) != cls_of(d[v]):
                cands.append((lbl, d[u], d[v], v - u))
    print('candidates:', [(c[0], round(c[1]['ys'], 4), round(c[2]['ys'], 4)) for c in cands], flush=True)
    cands = [c for c in cands if c[1]['ys'] >= a.ymin]
    if a.only_s:
        cands = [c for c in cands if 'S' in (cls_of(c[1]), cls_of(c[2]))]
    done = set()
    for fn in (a.done or []):
        for l in open(fn):
            q = json.loads(l)
            done.add((q['root'], round(q['ys_lo'], 6), round(q['ys_hi'], 6)))
    cands = [c for c in cands if (c[0], round(c[1]['ys'], 6), round(c[2]['ys'], 6)) not in done]
    if a.skip_res:
        spans = lambda c: any(min(c[1]['ratio'], c[2]['ratio']) <= m <= max(c[1]['ratio'], c[2]['ratio']) for m in range(2, 60))
        sk = [c for c in cands if spans(c)]
        cands = [c for c in cands if not spans(c)]
        print('skipped (bracket spans a resonance of its root, handled by the res stage):', [(c[0], round(c[1]['ys'], 4), round(c[2]['ys'], 4)) for c in sk], flush=True)
    pi, pn = (int(x) for x in a.part.split('/')) if a.part else (0, 1)
    for ci, (lbl, lo, hi, gap) in enumerate(cands):
        if ci % pn != pi:
            continue
        t0 = time.time()
        wl, wh = arb(lo['ws']).mid(), arb(hi['ws']).mid()
        Ll, Lh = lo['L'], hi['L']
        sl = cls_of(lo)
        r_lo = r_hi = None
        ref = max([abs(x['d']) for x in (lo, hi) if x['status'] == 'reached'] + [0.0]) if (lo['status'] == 'reached' and hi['status'] == 'reached') else 1.0
        for it in range(a.iters):
            wm = mid((wl + wh) / 2)
            Lg = Ll + (Lh - Ll) * fl((wm - wl) / (wh - wl))
            res, Lm = eval_point(wm, Lg, p, a, None)
            if res['status'] == 'noroot':
                break
            cm = cls_of(res)
            if cm == 0:
                break
            if cm == sl:
                wl, Ll = wm, Lm; r_lo = res
            else:
                wh, Lh = wm, Lm; r_hi = res
            if abs(fl(wh - wl)) < 1e-27 * abs(fl(wh)):
                break
            if it + 1 == a.coarse:
                # early classification: a regular crossing has closed |d| by 1e-3 of the start (and to <= 1e-6) by now
                c1, _ = eval_point(wl, Ll, p, a, None); c2, _ = eval_point(wh, Lh, p, a, None)
                if not (c1['status'] == 'reached' and c2['status'] == 'reached' and max(abs(c1['d']), abs(c2['d'])) <= min(1e-6, 1e-3 * ref)):
                    break
        rl, _ = eval_point(wl, Ll, p, a, None)
        rh, _ = eval_point(wh, Lh, p, a, None)
        both = rl['status'] == 'reached' and rh['status'] == 'reached'
        dmax = max(abs(rl['d']), abs(rh['d'])) if both else None
        cls = 'ZERO' if (both and dmax <= min(1e-6, 1e-3 * ref)) else 'JUMP'
        ws_mid = mid((wl + wh) / 2)
        Rs, Ss, ys_m = sonic_point(ws_mid, p)
        _, _, ys_l = sonic_point(wl, p); _, _, ys_h = sonic_point(wh, p)
        rt, disc = slope_roots(ws_mid, p)
        d1 = D1s(ws_mid, p, rt) if rt is not None else None
        rec = dict(root=lbl, cls=cls, bits=a.bits, n=a.n, ys_lo=lo['ys'], ys_hi=hi['ys'], gap_pts=gap, iters=it + 1,
                   ys=ys_m.mid().str(40, radius=False), ys_halfwidth=fl(abs(ys_h - ys_l) / 2), ws=ws_mid.mid().str(40, radius=False),
                   status_lo=rl['status'], status_hi=rh['status'], d_lo=rl.get('d'), d_hi=rh.get('d'), dmax=dmax,
                   R0_lo=rl.get('R0'), R0_hi=rh.get('R0'), Rs=Rs.mid().str(25, radius=False), secs=round(time.time() - t0, 1),
                   ratio=(fl(d1[1] / d1[0]) if d1 else None), start_status=(lo['status'], hi['status']))
        print(json.dumps(rec), flush=True)
        with open(a.out, 'a') as f:
            f.write(json.dumps(rec) + '\n')



# ---- resonant sonic points: the order-m system is singular, a free coefficient t appears when it is compatible ----

def _mpm(x):
    import mpmath as mp
    return mp.mpf(x.mid().str(int(ctx.prec * 0.30103) - 2, radius=False))


def singular_solve(Mx, b0, t, scale=1.0):
    """Solve M x = -b0 for singular M (3x3 arb): x = x_p + t v, v the unit right null vector of the smallest singular
    value, x_p the minimum-norm solution of the other two.  Returns x (arb), compat = |u . b0| / |b0|, sigma ratio."""
    import mpmath as mp
    mp.mp.dps = int(ctx.prec * 0.30103) + 5
    M = mp.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            M[i, j] = _mpm(Mx[i][j])
    b = mp.matrix([_mpm(v) for v in b0])
    U, S, V = mp.svd_r(M)
    order = sorted(range(3), key=lambda i: -S[i])                    # descending singular values
    U = mp.matrix([[U[i, j] for j in order] for i in range(3)])
    V = mp.matrix([[V[j, i] for i in range(3)] for j in order])
    S = [S[j] for j in order]
    ub = U.T * b
    xp = mp.matrix(3, 1)
    for i in range(2):
        xp += V[i, :].T * (-ub[i] / S[i])
    v = V[2, :].T
    x = xp + t * v
    compat = abs(ub[2]) / (S[0] * max(1, scale))      # |u . b| against the size of the matrix and of the coefficients so far
    ratio = S[2] / S[0]
    return [arb(mp.nstr(x[i], mp.mp.dps - 3)) for i in range(3)], float(compat), float(ratio), float(S[1] / S[0])


def sonic_series_t(ws, n, p, Lref, m_res, t):
    """yahil_core.sonic_series, except that order m_res is solved as a singular system with the free coefficient t."""
    Rs, Ss, ys = sonic_point(ws, p)
    ws = arb(ws).mid()
    roots, disc = slope_roots(ws, p)
    Lv = mid(min(roots, key=lambda z: abs(fl(z) - Lref)))
    r = [Rs, mid(Rs * Lv)] + [arb(0)] * (n - 2)
    s = [Ss, mid((p.g - 1) * Ss * Lv)] + [arb(0)] * (n - 2)
    w = [ws, mid((p.a - 3 * ws) / ys - ws * Lv + p.d1)] + [arb(0)] * (n - 2)
    info = {}
    for m in range(2, n):
        def res(a1, b1, c1):
            return yc._resid(r[:m] + [a1], s[:m] + [b1], w[:m] + [c1], m, ys, p)
        z = arb(0)
        b0 = res(z, z, z)
        cols = [res(arb(1), z, z), res(z, arb(1), z), res(z, z, arb(1))]
        Mx = [[cols[j][i] - b0[i] for j in range(3)] for i in range(3)]
        if m == m_res:
            x, info['compat'], info['sig_min'], info['sig_mid'] = singular_solve(Mx, b0, t, max(abs(fl(c)) for c in r[:m] + s[:m] + w[:m]))
        else:
            x = yc._solve3(Mx, [-b0[i] for i in range(3)])
        r[m], s[m], w[m] = mid(x[0]), mid(x[1]), mid(x[2])
    return (r, s, w, ys, Lv), info


def ratio_at(ws, p, Lref):
    """(D1(other)/D1(this)) of the slope root nearest Lref, and that root."""
    rt, disc = slope_roots(ws, p)
    if rt is None:
        return None, None
    k = 0 if abs(fl(rt[0]) - Lref) <= abs(fl(rt[1]) - Lref) else 1
    d1 = D1s(ws, p, rt)
    return d1[1 - k] / d1[k], rt[k]


def find_resonances(p, gamma, pS, lo, hi, mmax, step=0.001):
    """Resonant sonic points of both roots in y_s in [lo, hi]: where D1(other)/D1(this) = m, 2 <= m <= mmax.
    Grid by floats, bisection by arb at the working precision.  Returns dicts (root, m, ws, ys, L)."""
    yseed = float_ys(fl(p.a / 3), float(gamma), float(pS))          # the labelling is anchored at the homogeneous solution
    glo, ghi = min(lo, yseed - 0.01), max(hi, yseed + 0.01)
    grid = make_grid(gamma, pS, glo, ghi, step)
    rl = []
    for (i, y, ws) in grid:
        rt, disc = slope_roots(ws, p)
        rl.append(None if rt is None else [fl(rt[0]), fl(rt[1])])
    lab = track([fl(g[2]) for g in grid], rl, fl(p.a / 3), 0.0)
    out = []
    for lbl, idx in (('H', 0), ('O', 1)):
        vals = []
        for k, (i, y, ws) in enumerate(grid):
            if lab[k] is None:
                vals.append(None)
            else:
                rr, _ = ratio_at(ws, p, lab[k][idx])
                vals.append(None if rr is None else fl(rr))
        for k in range(len(grid) - 1):
            a1, b1 = vals[k], vals[k + 1]
            if a1 is None or b1 is None or not (math.isfinite(a1) and math.isfinite(b1)) or abs(a1 - b1) > 3:
                continue
            for m in range(2, mmax + 1):
                if (a1 - m) * (b1 - m) <= 0 and a1 != b1:
                    wl, wh = grid[k][2], grid[k + 1][2]
                    Ll, Lh = lab[k][idx], lab[k + 1][idx]
                    fa = a1 - m
                    for _ in range(190):
                        wm = mid((wl + wh) / 2)
                        Lg = Ll + (Lh - Ll) * fl((wm - wl) / (wh - wl))
                        rr, _ = ratio_at(wm, p, Lg)
                        if fl(rr - m) * fa > 0:
                            wl, Ll = wm, Lg
                        else:
                            wh, Lh = wm, Lg
                    wm = mid((wl + wh) / 2)
                    Lg = Ll + (Lh - Ll) * 0.5
                    rr, rootL = ratio_at(wm, p, Lg)
                    Rs, Ss, ys = sonic_point(wm, p)
                    if lo - 1e-9 <= fl(ys) <= hi + 1e-9 and not any(o['root'] == lbl and o['m'] == m and abs(fl(o['ys'] - ys)) < 1e-9 for o in out):
                        out.append(dict(root=lbl, m=m, ws=wm, ys=ys, L=rootL, ratio=rr))
    return out


def cmd_res(a):
    global YA
    YA = a.ya
    ctx.prec = a.bits
    p = make_p(a.gamma, a.pS, a.mutate)
    roots = find_resonances(p, a.gamma, a.pS, a.lo, a.hi, a.mmax)
    if a.rootonly:
        roots = [r for r in roots if r['root'] == a.rootonly]
    print('resonant sonic points found:', [(r['root'], r['m'], round(fl(r['ys']), 6)) for r in roots], flush=True)
    tgrid = [-10.0 ** (k / 4) for k in range(16, -17, -1)] + [10.0 ** (k / 4) for k in range(-16, 17)]
    for R in roots:
        t0 = time.time()
        ws, m, Lr = R['ws'], R['m'], fl(R['L'])
        rec = dict(root=R['root'], m=m, ys=R['ys'].mid().str(40, radius=False), ws=ws.mid().str(40, radius=False),
                   ratio=fl(R['ratio']), gamma=a.gamma, pS=a.pS)
        ser0, info = sonic_series_t(ws, a.n, p, Lr, m, arb(0))
        rec.update(info)
        compat_ok = info['compat'] < a.compat_tol
        rec['compatible'] = bool(compat_ok)
        # limit of the nearby non-resonant series: x_m at ws*(1 +- 1e-8) projected on the null direction is not needed;
        # report the coefficients at order m on both sides
        for sgn in (+1, -1):
            wn = mid(ws * (1 + sgn * arb('1e-8')))
            try:
                sr = sonic_series(wn, a.n, p, mid(R['L']))
                rec['c_m_%s' % ('plus' if sgn > 0 else 'minus')] = [fl(sr[0][m]), fl(sr[1][m]), fl(sr[2][m])]
            except Exception as e:
                rec['c_m_%s' % ('plus' if sgn > 0 else 'minus')] = repr(e)[:60]
        zeros = []
        if compat_ok:
            ev = []
            for t in tgrid:
                ser, _ = sonic_series_t(ws, a.n, p, Lr, m, arb(repr(t)).mid())
                res = back(ws, None, p, a.n, a.tol, a.no, series=ser)
                ev.append((t, res))
            use = [(t, r_) for t, r_ in ev if r_['status'] in ('reached', 'breakdown') and r_['sign'] != 0]
            rec['n_t_points'] = len(use)
            cands = [(u, v) for u, v in zip(use, use[1:]) if u[1]['sign'] != v[1]['sign']]
            rec['t_sign_changes'] = [(c[0][0], c[1][0]) for c in cands]
            for (t1, r1), (t2, r2) in cands:
                tl, th, sl = arb(repr(t1)).mid(), arb(repr(t2)).mid(), r1['sign']
                for it in range(a.iters):
                    tm = mid((tl + th) / 2)
                    ser, _ = sonic_series_t(ws, a.n, p, Lr, m, tm)
                    rm = back(ws, None, p, a.n, a.tol, a.no, series=ser)
                    if rm['sign'] == 0:
                        break
                    if rm['sign'] == sl:
                        tl = tm
                    else:
                        th = tm
                    if abs(fl(th - tl)) < 1e-30 * max(abs(fl(th)), abs(fl(tl)), 1e-30):
                        break
                ends = []
                for tt in (tl, th):
                    ser, _ = sonic_series_t(ws, a.n, p, Lr, m, tt)
                    ends.append(back(ws, None, p, a.n, a.tol, a.no, series=ser))
                both = all(e['status'] == 'reached' for e in ends)
                dmax = max(abs(e['d']) for e in ends) if both else None
                zeros.append(dict(t=mid((tl + th) / 2).mid().str(30, radius=False), t_halfwidth=fl(abs(th - tl) / 2),
                                  cls='ZERO' if (both and dmax <= 1e-6) else 'JUMP', dmax=dmax, R0=ends[0].get('R0'),
                                  status=[e['status'] for e in ends], t_bracket_start=(t1, t2)))
        rec['zeros'] = zeros
        rec['secs'] = round(time.time() - t0, 1)
        print(json.dumps(rec), flush=True)
        with open(a.out, 'a') as f:
            f.write(json.dumps(rec) + '\n')



def fobj(res):
    """Depth objective: ln(breakdown y) for a breakdown (y_b ~ sqrt|C|), 1/2 ln|d| for a matched point (d ~ C); None if unusable."""
    if res['status'] == 'breakdown' and res.get('yb'):
        return math.log(res['yb'])
    if res['status'] == 'reached':
        return 0.5 * math.log(max(abs(res['d']), 1e-300))
    return None


def cmd_deep(a):
    """Local minima of the depth along each root (a zero of the defect, also a tangent one that never changes sign):
    golden-section on w_s, then the sign of d on both sides."""
    global YA
    YA = a.ya
    ctx.prec = a.bits
    pts = [json.loads(l) for l in open(a.points)]
    p = make_p(pts[0]['gamma'], pts[0]['pS'], a.mutate)
    by = {}
    for r in pts:
        if r['root'] in ('H', 'O') and r['status'] in ('reached', 'breakdown') and not r['resonant'] \
                and not (r['status'] == 'breakdown' and r.get('steps', 0) >= 1499):
            by.setdefault(r['root'], []).append(r)
    cands = []
    for lbl, d in by.items():
        d.sort(key=lambda r: r['i'])
        f = [fobj_pt(r) for r in d]
        for k in range(1, len(d) - 1):
            if f[k] is None or f[k - 1] is None or f[k + 1] is None or d[k + 1]['i'] - d[k - 1]['i'] != 2:
                continue
            da, db = f[k - 1] - f[k], f[k + 1] - f[k]
            if da >= 0 and db >= 0 and max(da, db) > a.margin and d[k]['ys'] >= a.ymin:        # a valley (its floor may lie between k and k+1)
                if cands and cands[-1][0] == lbl and cands[-1][2]['i'] == d[k]['i'] - 1:        # adjacent floors: keep the lower
                    if f[k] < fobj_pt(cands[-1][2]):
                        cands[-1] = (lbl, d[k - 1], d[k], d[k + 1])
                else:
                    cands.append((lbl, d[k - 1], d[k], d[k + 1]))
    if a.window:                                              # one explicit bracket: --window ROOT YLO YHI
        lbl, ylo, yhi = a.window[0], float(a.window[1]), float(a.window[2])
        gm = make_grid(pts[0]['gamma'], pts[0]['pS'], ylo, yhi, (yhi - ylo) / 2)
        seedL = 0.0 if lbl == 'H' else None
        pp = []
        for (i, y, ws) in gm:
            rt, disc = slope_roots(ws, p)
            Ls = sorted([fl(rt[0]), fl(rt[1])], key=lambda z: abs(z - float(a.window[3]))) if len(a.window) > 3 else [fl(rt[0]), fl(rt[1])]
            pp.append(dict(ws=ws.mid().str(40, radius=False), L=Ls[0], ys=y, i=i))
        cands = [(lbl, pp[0], pp[1], pp[2])]
    print('deep candidates:', [(c[0], round(c[2]['ys'], 4)) for c in cands], flush=True)
    pi, pn = (int(x) for x in a.part.split('/')) if a.part else (0, 1)
    for ci, (lbl, lo, mid_, hi) in enumerate(cands):
        if ci % pn != pi:
            continue
        t0 = time.time()
        wl, wh = arb(hi['ws']).mid(), arb(lo['ws']).mid()      # ys rises with i, ws falls: wl < wh
        Ll, Lh = hi['L'], lo['L']
        w0l, w0h = wl, wh                                       # the slope guess interpolates over the START bracket
        def ev(w):
            Lg = Ll + (Lh - Ll) * fl((w - w0l) / (w0h - w0l))
            res, Lm = eval_point(w, Lg, p, a, None)
            return res
        g = (math.sqrt(5) - 1) / 2
        x1, x2 = mid(wh - (wh - wl) * arb(g)), mid(wl + (wh - wl) * arb(g))
        r1, r2 = ev(x1), ev(x2)
        f1, f2 = fobj(r1), fobj(r2)
        it = 0
        while it < a.iters and f1 is not None and f2 is not None:
            it += 1
            if min(f1, f2) < a.floor or abs(fl(wh - wl)) < 1e-24 * abs(fl(wh)):
                break
            if f1 < f2:
                wh, x2, r2, f2 = x2, x1, r1, f1
                x1 = mid(wh - (wh - wl) * arb(g)); r1 = ev(x1); f1 = fobj(r1)
            else:
                wl, x1, r1, f1 = x1, x2, r2, f2
                x2 = mid(wl + (wh - wl) * arb(g)); r2 = ev(x2); f2 = fobj(r2)
        best = x1 if (f1 is not None and (f2 is None or f1 <= f2)) else x2
        rb = r1 if best is x1 else r2
        width = fl(wh - wl)
        # sign pattern of d on both sides of the minimum at 30 x the final width (matched points only)
        side = []
        for sgn in (-1, +1):
            wq = mid(best + sgn * arb(max(30 * abs(width), 1e-13)) * best)
            rq = ev(wq)
            side.append((rq['status'], rq.get('d'), rq.get('sign')))
        Rs, Ss, ys_b = sonic_point(best, p)
        resolved = abs(width) < 1e-9 * abs(fl(best))
        cls = 'ZERO' if (resolved and rb['status'] == 'reached' and abs(rb['d']) <= 1e-6 and side[0][2] and side[1][2] and side[0][2] != side[1][2]) else (
              'TANGENT' if (resolved and rb['status'] == 'reached' and abs(rb['d']) <= 1e-6 and side[0][1] is not None and side[1][1] is not None and side[0][2] == side[1][2]) else 'DEEP')
        rec = dict(root=lbl, cls=cls, ys=ys_b.mid().str(30, radius=False), ys_halfwidth=fl(abs(sonic_point(wh, p)[2] - sonic_point(wl, p)[2]) / 2), ws=best.mid().str(40, radius=False),
                   status=rb['status'], d=rb.get('d'), yb=rb.get('yb'), R0=rb.get('R0'), f_min=fobj(rb), side=side, iters=it,
                   ys_lo=lo['ys'], ys_hi=hi['ys'], bits=a.bits, n=a.n, secs=round(time.time() - t0, 1), method='golden section on ln(y_b) / 1/2 ln|d|')
        print(json.dumps(rec), flush=True)
        with open(a.out, 'a') as f_:
            f_.write(json.dumps(rec) + '\n')


def fobj_pt(r):
    if r['status'] == 'breakdown' and r.get('yb'):
        return math.log(r['yb'])
    if r['status'] == 'reached' and r.get('d') is not None:
        return 0.5 * math.log(max(abs(r['d']), 1e-300))
    return None


def cmd_export(a):
    rows = []
    for fn in a.files:
        rows += [json.loads(l) for l in open(fn)]
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(a.csv, 'w') as f:
        f.write(','.join(keys) + '\n')
        for r in rows:
            f.write(','.join('' if r.get(k) is None else str(r.get(k)).replace(',', ';') for k in keys) + '\n')
    print('wrote', a.csv, len(rows), 'rows')


# the runs of each kind whose solutions are tabulated: (pattern under RAW, gamma, pS)
SOL_BISECT = (('s1e/roots_?.jsonl', '1', '1'), ('s1f/roots_?.jsonl', '1', '1'), ('s1g/roots_?.jsonl', '1', '1'),
              ('c1/roots_?.jsonl', '1', '1'), ('p1/roots_?.jsonl', '1', '0.5625'), ('p2/roots_?.jsonl', '1', '1.96'))
SOL_DEEP = (('g125/deepB_?.jsonl', '1.25', '1'), ('g125/deepHP.jsonl', '1.25', '1'))
SOL_RES = ('r1d/res_?.jsonl', 'rp1/res.jsonl', 'rp2/res.jsonl')


def cmd_solutions(a):
    """Every solution (ZERO, TANGENT, resonant ZERO) of the runs above, one row each, sorted by gamma, pS and y_s."""
    import csv, glob
    R = a.raw

    def load(pat):
        out = []
        for fn in sorted(glob.glob(os.path.join(R, pat))):
            for l in open(fn):
                r = json.loads(l)
                r['_f'] = os.path.relpath(fn, R)
                out.append(r)
        return out

    rows, seen = [], set()

    def add(gamma, pS, root, cls, ys, pm, R0, ratio, how, f):
        key = (gamma, pS, root, cls, ys[:18])
        if key in seen:
            return
        seen.add(key)
        kind = '' if ratio is None else ('node' if ratio > 0 else 'saddle')
        rows.append(dict(gamma=gamma, pS=pS, root=root, cls=cls, y_s=ys, y_s_pm=pm, R0=R0, ratio_D1_other_over_this=ratio,
                         sonic_point=kind, found_by=how, file=f))

    for pat, g, ps in SOL_BISECT:
        for r in load(pat):
            if r['cls'] == 'ZERO':
                add(g, ps, r['root'], 'ZERO', r['ys'][:36], r['ys_halfwidth'], (r.get('R0_lo') or '')[:24], r.get('ratio'),
                    'bisection on sign change of d', r['_f'])
    for pat, g, ps in SOL_DEEP:
        for r in load(pat):
            if r['cls'] in ('ZERO', 'TANGENT'):
                add(g, ps, r['root'], r['cls'], r['ys'][:36], r['ys_halfwidth'], (r.get('R0') or '')[:24], None,
                    'golden section on depth', r['_f'])
    for pat in SOL_RES:
        for r in load(pat):
            for z in r['zeros']:
                if z['cls'] == 'ZERO':
                    add(r['gamma'], r['pS'], r['root'], 'ZERO(resonant, t=%s)' % z['t'][:10], r['ys'][:36], z['t_halfwidth'],
                        (z.get('R0') or '')[:24], 2.0, 'free coefficient t at a resonant sonic point', r['_f'])
    # the golden-section rows carry no slope ratio: take the nearest scan point's on the same root
    pts125 = [json.loads(l) for l in open(os.path.join(R, 'g125/points_all.jsonl'))]
    for r in rows:
        if r['gamma'] == '1.25' and r['ratio_D1_other_over_this'] is None:
            near = min((q for q in pts125 if q['root'] == r['root']), key=lambda q: abs(q['ys'] - float(r['y_s'])))
            r['ratio_D1_other_over_this'] = near['ratio']
            r['sonic_point'] = 'node' if near['ratio'] > 0 else 'saddle'
    rows.sort(key=lambda r: (r['gamma'], r['pS'], float(r['y_s'])))
    with open(a.csv, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print('wrote', len(rows), 'solutions to', a.csv)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('scan')
    s.add_argument('--gamma', default='1'); s.add_argument('--pS', default='1')
    s.add_argument('--lo', type=float, default=0.0); s.add_argument('--hi', type=float, default=0.0)
    s.add_argument('--step', type=float, default=1.0); s.add_argument('--out', required=True); s.add_argument('--ylist'); s.add_argument('--seedws'); s.add_argument('--seedL', default='0')
    s.add_argument('--part'); s.add_argument('--roots', default='H,O'); s.add_argument('--mutate', default='')
    s.add_argument('--bits', type=int, default=128); s.add_argument('--n', type=int, default=20)
    s.add_argument('--tol', type=float, default=20); s.add_argument('--no', type=int, default=24); s.add_argument('--ya', default='0.002')
    s.set_defaults(f=cmd_scan)
    r = sub.add_parser('refine')
    r.add_argument('--points', required=True); r.add_argument('--out', required=True)
    r.add_argument('--bits', type=int, default=192); r.add_argument('--n', type=int, default=28)
    r.add_argument('--tol', type=float, default=34); r.add_argument('--no', type=int, default=32); r.add_argument('--ya', default='0.002')
    r.add_argument('--iters', type=int, default=100); r.add_argument('--coarse', type=int, default=36); r.add_argument('--done', nargs='*'); r.add_argument('--skip_res', action='store_true'); r.add_argument('--ymin', type=float, default=0.0); r.add_argument('--only_s', action='store_true'); r.add_argument('--mutate', default=''); r.add_argument('--part')
    r.set_defaults(f=cmd_refine)
    q = sub.add_parser('res')
    q.add_argument('--gamma', default='1'); q.add_argument('--pS', default='1')
    q.add_argument('--lo', type=float, required=True); q.add_argument('--hi', type=float, required=True)
    q.add_argument('--out', required=True); q.add_argument('--mutate', default=''); q.add_argument('--mmax', type=int, default=12)
    q.add_argument('--bits', type=int, default=192); q.add_argument('--n', type=int, default=28)
    q.add_argument('--tol', type=float, default=34); q.add_argument('--no', type=int, default=32); q.add_argument('--ya', default='0.002')
    q.add_argument('--rootonly', default=''); q.add_argument('--iters', type=int, default=110); q.add_argument('--compat_tol', type=float, default=1e-12)
    q.set_defaults(f=cmd_res)
    dp = sub.add_parser('deep')
    dp.add_argument('--points', required=True); dp.add_argument('--out', required=True); dp.add_argument('--part')
    dp.add_argument('--bits', type=int, default=160); dp.add_argument('--n', type=int, default=24)
    dp.add_argument('--tol', type=float, default=28); dp.add_argument('--no', type=int, default=28); dp.add_argument('--ya', default='0.002')
    dp.add_argument('--iters', type=int, default=90); dp.add_argument('--margin', type=float, default=0.3)
    dp.add_argument('--window', nargs='+'); dp.add_argument('--floor', type=float, default=-24.0); dp.add_argument('--ymin', type=float, default=0.0); dp.add_argument('--mutate', default='')
    dp.set_defaults(f=cmd_deep)
    e = sub.add_parser('export')
    e.add_argument('files', nargs='+'); e.add_argument('--csv', required=True)
    e.set_defaults(f=cmd_export)
    so = sub.add_parser('solutions')
    so.add_argument('raw'); so.add_argument('--csv', required=True)
    so.set_defaults(f=cmd_solutions)
    a = ap.parse_args()
    a.f(a)


if __name__ == '__main__':
    main()
