"""A circle |x| = R of complex amplitude in independent sectors (#363, proof/P5_scope.md 7).

Sector j of K goes from x = 1 along |x| = 1 to angle phi_j = 2 pi j/K, out along that ray to R, then along |x| = R to phi_{j+1}.
Its end must be the start of sector j + 1: the K junctions together say that the tuned family and S_1 are single-valued on the circle.
Every accepted step passes complex_amp.continue_path's tests and one on S_1 itself (late-order read): |S_1 minus its linear
extrapolation| <= SJUMP max(|S_1|, |the extrapolated change|), since a move of F_3 by 1e-3 can already be another root of the tuning
equations at |x| ~ 10. The guard is relative to S_1 and its change, not to ln S_1: the real ray passes within 0.02 of the zero
x0 = 7.397, where a guard on the logarithm would reject every step.

    python3 complex_amp_rays.py run R K J DIR [--dx=0.12 --rdx=DX --resume --r1=R1 --fresh]  sector J -> DIR/sector_R<R>_K<K>_<J>.jsonl (--rdx: step of the ray beyond |x| = 5, default dx)
    python3 complex_amp_rays.py sens R K DIR [--every=8 --sectors=J,..]     kappa*rho and the fit spread at every 8th point -> data/complex_amp_rays_sens_R<R>_K<K>.csv
    python3 complex_amp_rays.py compare R DIR_A K_A J_A DIR_B K_B J_B  two sectors' shared arc points -> data/complex_amp_rays_compare_*.csv
    python3 complex_amp_rays.py compare R ... --ray                the same for the two runs' rays, by interpolation along |x| -> data/complex_amp_rays_ray_*.csv
    python3 complex_amp_rays.py wedge R K DIR J [--mutate=swap]    one junction (sector J's arc end with sector J+1's ray end); exit 1 on a miss
    python3 complex_amp_rays.py cover R K DIR                    what the sectors reached against the forecast -> data/complex_amp_rays_cover_R<R>_K<K>.csv
    python3 complex_amp_rays.py join R K DIR [--mutate=swap]    the junctions, sup |S_1|, sup |G|, the Cauchy coefficients -> data/complex_amp_rays*.csv; exit 1 on a miss
--mutate=swap exchanges F_3 and F_-3 at the end of sector 0, --mutate=xshift moves its end point by 1e-3 R: join must fail on each.
"""
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import complex_amp as C             # noqa: E402
import complex_amp_forecast as F    # noqa: E402
import complex_amp_late as L        # noqa: E402

M = 3
# the 2 x 2 Jacobian is curved over 1e-6 of F_3 at |Im x| > 9: forward differences at that step stall Newton at rho ~ 1e-6
C.FD_H, C.FD_CENTRAL = 1e-7, True
# a matching radius held fixed along the whole path (--r1=); C.r1_of moves it with Re x, rounded to 1e-4
RFIX = None
# tune each point with a Jacobian made at that point (--fresh); C.Tuner keeps the last one, and where the Jacobian changes over a step
# a stale one stalls Newton at rho ~ 1e-6, which the floor rule of C.solve_level then accepts
FRESH = False
SJUMP = 0.5
BAR_F, BAR_S = 1e-6, 1e-2
# the guard on S_1 applies only where the fit spread is under this fraction of |S_1|; beyond it the read is noise
RESOLVED = 0.3


def S_of(x, u):
    A = np.sqrt(complex(x))
    return L.S1_late(C.Fh_make(A, {3: (u[0] * A, u[1] * A)}, M), M, 1.0)


def extrapolate2(hist, x):
    """C.extrapolate with a quadratic through the newest point and two older ones, each at least 0.4 |x - newest| from the one
    before it (u is entire in x, so the path's direction does not matter); linear while the history is short"""
    if len(hist) < 3:
        return C.extrapolate(hist, x)
    x2, u2 = hist[-1]
    d = abs(x - x2)
    older = [h for h in reversed(hist[:-1])]
    x1, u1 = next(((xi, ui) for xi, ui in older if abs(xi - x2) >= 0.4 * d), hist[0])
    x0, u0 = next(((xi, ui) for xi, ui in older if abs(xi - x1) >= 0.4 * d and abs(xi - x2) > abs(x1 - x2)), hist[0])
    if len({x0, x1, x2}) < 3:
        return C.extrapolate(hist, x)
    l0 = (x - x1) * (x - x2) / ((x0 - x1) * (x0 - x2))
    l1 = (x - x0) * (x - x2) / ((x1 - x0) * (x1 - x2))
    l2 = (x - x0) * (x - x1) / ((x2 - x0) * (x2 - x1))
    return {nu: tuple(l0 * a + l1 * b + l2 * c for a, b, c in zip(u0[nu], u1[nu], u2[nu])) for nu in u2}


def walk(T, state, target_x, dx_max, log, out, stage):
    """from state's last point to target_x(1), t in [0, 1], in steps of at most dx_max in |x|, halved on a failed step"""
    t, h = 0.0, None
    length = abs(np.diff([complex(target_x(s)) for s in np.linspace(0, 1, 65)])).sum()
    halv = 0
    if state.get("hx"):                                      # start at the step the last piece ended on, not at the largest
        h = min(dx_max, 1.5 * state["hx"]) / length
    while t < 1 - 1e-12:
        h = min(h or dx_max / length, dx_max / length, 1 - t)
        cut = h >= 1 - t - 1e-15                             # a step cut short by the end of the piece says nothing on the step size
        x = complex(target_x(t + h))
        A = np.sqrt(x)
        guess = {nu: (p[0] * A, p[1] * A) for nu, p in extrapolate2(state["u"], x).items()}
        t0, n0 = time.time(), C.NEV[0]
        why = ""
        try:
            if FRESH:
                T.Jd.clear()
            v, r, bad = T.tune(A, guess, RFIX or C.r1_of(x))
            u = {nu: (p[0] / A, p[1] / A) for nu, p in v.items()}
            S, sp = S_of(x, u[3])
            jump = max(abs(v[3][c] - guess[3][c]) / abs(guess[3][c]) for c in (0, 1)) if len(state["u"]) >= 3 else 0.0
            sj = 0.0
            if len(state["S"]) >= 2 and np.isfinite(S) and S != 0 and sp < RESOLVED * abs(S) and all(g for _, _, g in state["S"][-2:]):
                (xa, Sa, _), (xb, Sb, _) = state["S"][-2:]
                pred = Sb + (Sb - Sa) * (x - xb) / (xb - xa)
                sj = abs(S - pred) / max(abs(Sb), abs(pred - Sb))
            why = (f"rho {bad:.1e}" if not bad < 1e-6 else "S_1 not finite" if not np.isfinite(S) or S == 0
                   else f"F_3 jumped {jump:.1e}" if jump > C.JUMP else f"S_1 left its extrapolation by {sj:.2f}" if sj > SJUMP else "")
        except Exception as e:                                       # noqa: BLE001
            why = repr(e)[:120]
        if why:
            halv += 1
            log(f"   halving at {stage} t {t + h:.5f} x {x:.4f}: {why} ({halv})")
            if halv > 8:
                raise SystemExit(f"FAIL: more than 8 halvings in a row at x {x:.5f} ({stage}): {why}")
            T.Jd.clear()
            h /= 2
            continue
        halv = 0
        t += h
        if not cut:
            state["hx"] = h * length
        h *= 1.5
        state["u"] = (state["u"] + [(x, u)])[-12:]
        state["S"] = (state["S"] + [(x, S, sp < RESOLVED * abs(S))])[-2:]
        c2 = lambda z: [float(z.real), float(z.imag)]
        out.write(json.dumps(dict(stage=stage, t=t, x=c2(x), u=[c2(u[3][0]), c2(u[3][1])], S=c2(S), spread=sp, rho=float(bad),
                                  evals=C.NEV[0] - n0, sec=round(time.time() - t0, 2))) + "\n")
        out.flush()
    return state


def read_records(fn):
    """the records of a sector file, skipping a line cut short by a kill and keeping the last of two records at one point
    (a resumed run can repeat the point the stopped one was on)"""
    out = {}
    for line in open(fn):
        try:
            q = json.loads(line)
        except ValueError:
            continue
        out[(q["stage"], round(q["x"][0], 9), round(q["x"][1], 9))] = q
    return list(out.values())


def segments(R, K, j, dx, rdx):
    """the sector's path in pieces (stage, x(t), step): the unit circle to the ray's angle, the ray in two parts, the arc's pieces"""
    phi0, phi1 = 2 * np.pi * j / K, 2 * np.pi * (j + 1) / K
    e = np.exp(1j * phi0)
    segs = [("unit", lambda t: np.exp(1j * phi0 * t), 0.25)] if j else []
    for a, b, h in ((1.0, min(5.0, R), 0.25), (5.0, R, rdx or dx)):
        if b > a:
            segs.append(("ray", lambda t, a=a, b=b: e * (a + (b - a) * t), h))
    n = max(1, int(np.ceil((phi1 - phi0) * R / dx)))
    n = 1 << int(np.ceil(np.log2(n)))                     # the arc's grid, the same power of two in every sector
    for k in range(n):
        p0, p1 = phi0 + (phi1 - phi0) * k / n, phi0 + (phi1 - phi0) * (k + 1) / n
        segs.append((f"arc {k + 1}/{n}", lambda t, p0=p0, p1=p1: R * np.exp(1j * (p0 + (p1 - p0) * t)), dx))
    return segs


def run(R, K, j, d, dx, rdx=None, resume=False):
    T = C.Tuner(M, 1.0)
    log = lambda s: print(s, flush=True)
    fn = os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl")
    segs, first, t_last = segments(R, K, j, dx, rdx), 0, 0.0
    if resume and os.path.exists(fn):
        recs = read_records(fn)
        last = recs[-1]
        state = {"u": [(complex(*q["x"]), {3: (complex(*q["u"][0]), complex(*q["u"][1]))}) for q in recs[-12:]],
                 "S": [(complex(*q["x"]), complex(*q["S"]), q["spread"] < RESOLVED * abs(complex(*q["S"]))) for q in recs[-2:]]}
        for i in range(max(0, len(state["u"]) - 6), len(state["u"])):        # records made with the coarse Jacobian: tune them again
            q = recs[len(recs) - len(state["u"]) + i]
            if q["rho"] > 1e-8:
                xq = complex(*q["x"])
                Aq = np.sqrt(xq)
                T.Jd.clear()
                v, _, bad = T.tune(Aq, {3: (state["u"][i][1][3][0] * Aq, state["u"][i][1][3][1] * Aq)}, RFIX or C.r1_of(xq))
                log(f"   polished record at x {xq:.4f}: rho {q['rho']:.1e} -> {bad:.1e}")
                if bad < 1e-8:
                    state["u"][i] = (xq, {3: (v[3][0] / Aq, v[3][1] / Aq)})
        T.Jd.clear()
        xl = complex(*last["x"])
        if last["stage"] == "ray":                       # two ray pieces: the first whose end is at or beyond the last point
            first = next(i for i, g in enumerate(segs) if g[0] == "ray" and abs(g[1](1.0)) >= abs(xl) - 1e-9 * R)
        else:
            first = next(i for i, g in enumerate(segs) if g[0] == last["stage"])
        if last["t"] > 1 - 1e-9:
            first, t_last = first + 1, 0.0
        else:                                            # t of a record is relative to its own run: find it again from x
            ts = np.linspace(0, 1, 20001)
            t_last = float(ts[np.argmin([abs(segs[first][1](t) - xl) for t in ts])])
        log(f"RESUME sector {j} at segment {first} ({segs[first][0] if first < len(segs) else 'end'}) t {t_last:.4f} after {len(recs)} records")
    else:
        v, r, bad = T.tune(1.0 + 0j, C.seed_v(1.0 + 0j, M), RFIX or C.R1)
        state = {"u": [(1.0 + 0j, dict(v))], "S": []}
    with open(fn, "a" if resume else "w") as out:
        for i in range(first, len(segs)):
            stage, xf, h = segs[i]
            if i == first and t_last:
                xf0, tl = xf, t_last
                xf = lambda t, xf0=xf0, tl=tl: xf0(tl + (1 - tl) * t)
            walk(T, state, xf, h, log, out, stage)
    log(f"SECTOR {j} DONE: {C.NEV[0]} residuals, {time.time() - C.T0:.0f} s")


CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "complex_amp_rays.csv")
PTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "complex_amp_rays_points_R{R:g}_K{K}.csv")


def load_sectors(R, K, d):
    recs = []
    for j in range(K):
        fn = os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl")
        if not os.path.exists(fn):
            raise SystemExit(f"FAIL: no file for sector {j} ({fn})")
        recs.append(read_records(fn))
    return recs


def sens(R, K, d, every=8, sectors=None):
    """the tuning's error (kappa rho) and the fit spread at every EVERY-th point (of the circle's grid, or of the records of the
    listed sectors when the circle is not complete), and at the maxima of |S_1| and |G|"""
    import complex_amp_sens as SN
    c = lambda z: complex(*z)
    if sectors is None:
        grid = build(load_sectors(R, K, d))[2]
    else:
        grid = [dict(q, sector=j) for j in sectors for q in read_records(os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl"))]
    x, S = np.array([c(q["x"]) for q in grid]), np.array([c(q["S"]) for q in grid])
    G = np.abs(S * np.exp(-F.KBAR * x))
    idx = sorted(set(range(0, len(grid), every)) | {int(np.abs(S).argmax()), int(G.argmax())})
    tag = "" if sectors is None else "_s" + "-".join(map(str, sectors))
    path = CSV.replace(".csv", f"_sens_R{R:g}_K{K}{tag}.csv")
    with open(path, "w") as f:
        f.write("m,sector,stage,x_re,x_im,rho,kappa,kappa_rho,abs_S,fit_spread_rel,abs_G\n")
        for m in idx:
            q, A = grid[m], np.sqrt(x[m])
            v = {3: (c(q["u"][0]) * A, c(q["u"][1]) * A)}
            k, S0, sp = SN.kappa(M, x[m], v)
            f.write(f"{m},{q['sector']},{q['stage'].split(' ')[0]},{x[m].real},{x[m].imag},{q['rho']},{k},{k * q['rho']},{abs(S0)},{sp / abs(S0)},{G[m]}\n")
            f.flush()
            print(f"m {m} x {x[m]:.3f} rho {q['rho']:.1e} kappa {k:.2e} kappa*rho {k * q['rho']:.1e} spread/|S| {sp / abs(S0):.1e} |G| {G[m]:.2f}", flush=True)


def compare(R, dA, KA, jA, dB, KB, jB):
    """sector jA of the run (dA, KA) against sector jB of the run (dB, KB): F_+-3 and S_1 at the arc points they share (a second
    path, or the same one at another step, to the same points of the circle)"""
    c = lambda z: complex(*z)
    fn = lambda d, K, j: os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl")
    arcs = lambda d, K, j: [q for q in read_records(fn(d, K, j)) if q["stage"].startswith("arc") and q["t"] > 1 - 1e-9]
    ptsA, ptsB = arcs(dA, KA, jA), arcs(dB, KB, jB)
    rows = []
    for a in ptsA:
        b = min(ptsB, key=lambda q: abs(c(q["x"]) - c(a["x"])))
        if abs(c(b["x"]) - c(a["x"])) < 1e-9 * R:
            dF = max(abs(c(p) - c(q)) / abs(c(q)) for p, q in zip(a["u"], b["u"]))
            rows.append((c(a["x"]), dF, abs(c(a["S"]) - c(b["S"])) / abs(c(b["S"])), a["rho"], b["rho"], a["spread"] / abs(c(a["S"]))))
    if not rows:
        raise SystemExit("FAIL: the two runs share no arc point")
    path = CSV.replace(".csv", f"_compare_R{R:g}_K{KA}_{jA}_K{KB}_{jB}.csv")
    with open(path, "w") as f:
        f.write("x_re,x_im,dF,dS,rho_A,rho_B,fit_spread_rel_A\n")
        for r in rows:
            f.write(f"{r[0].real},{r[0].imag},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]}\n")
    dFs, dSs = np.array([r[1] for r in rows]), np.array([r[2] for r in rows])
    print(f"K {KA} sector {jA} against K {KB} sector {jB}: {len(rows)} shared arc points; F_+-3 differ by median {np.median(dFs):.1e}, "
          f"max {dFs.max():.1e}; S_1 by median {np.median(dSs):.1e}, max {dSs.max():.1e} (fit spread of A, median "
          f"{np.median([r[5] for r in rows]):.1e})")
    return dFs.max(), dSs.max()


def compare_ray(R, dA, KA, jA, dB, KB, jB):
    """the ray of sector jA against the ray of sector jB (the same angle, runs that differ in r1 or in step): S_1 and F_+-3 of A's
    points against B's interpolated linearly in ln S_1 and in u along |x|; per bin of |x| the largest relative difference"""
    c = lambda z: complex(*z)
    fn = lambda d, K, j: os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl")
    ray = lambda d, K, j: sorted((q for q in read_records(fn(d, K, j)) if q["stage"] == "ray"), key=lambda q: abs(c(q["x"])))
    A, B = ray(dA, KA, jA), ray(dB, KB, jB)
    rB = np.array([abs(c(q["x"])) for q in B])
    lnS = np.array([np.log(c(q["S"])) for q in B])
    lnS = np.real(lnS) + 1j * np.unwrap(np.imag(lnS))
    u0 = np.array([c(q["u"][0]) for q in B])
    u1 = np.array([c(q["u"][1]) for q in B])
    ip = lambda r, y: np.interp(r, rB, y.real) + 1j * np.interp(r, rB, y.imag)
    rows = []
    for a in A:
        r = abs(c(a["x"]))
        if r < rB[0] or r > rB[-1] or r < 1.5:
            continue
        dS = abs(c(a["S"]) / np.exp(ip(r, lnS)) - 1)
        dF = max(abs(c(a["u"][0]) / ip(r, u0) - 1), abs(c(a["u"][1]) / ip(r, u1) - 1))
        rows.append((r, dF, dS, a["rho"], a["spread"] / abs(c(a["S"]))))
    path = CSV.replace(".csv", f"_ray_R{R:g}_K{KA}_{jA}_{os.path.basename(dA.rstrip('/'))}_vs_{os.path.basename(dB.rstrip('/'))}.csv")
    with open(path, "w") as f:
        f.write("abs_x,dF,dS,rho_A,fit_spread_rel_A\n")
        for r in rows:
            f.write(",".join(str(v) for v in r) + "\n")
    for lo, hi in ((1.5, 5), (5, 8), (8, 10), (10, 12.01)):
        sel = [r for r in rows if lo <= r[0] < hi]
        if sel:
            print(f"|x| {lo} to {hi}: {len(sel)} points, F_+-3 differ by median {np.median([r[1] for r in sel]):.1e} max {max(r[1] for r in sel):.1e}; "
                  f"S_1 by median {np.median([r[2] for r in sel]):.1e} max {max(r[2] for r in sel):.1e} (fit spread of A: median {np.median([r[4] for r in sel]):.1e})")


def wedge(R, K, d, j, mutate=""):
    """the junction of sector j (the end of its arc) with sector j + 1 (the end of its ray), two paths to one point of the circle:
    exit 1 on a miss. The K junctions of join, one at a time, for a run in which only some sectors are finished."""
    c = lambda z: complex(*z)
    jn = (j + 1) % K
    rj, rn = (read_records(os.path.join(d, f"sector_R{R:g}_K{K}_{t}.jsonl")) for t in (j, jn))
    arc = [q for q in rj if q["stage"].startswith("arc")]
    n = int(arc[0]["stage"].split("/")[1])
    on = [q for q in arc if q["t"] > 1 - 1e-9]
    if len(on) != n:
        raise SystemExit(f"FAIL: sector {j} has {len(on)} of its {n} arc points")
    a, b = on[-1], [q for q in rn if q["stage"] == "ray"][-1]
    ua = a["u"][::-1] if mutate == "swap" else a["u"]
    dx = abs(c(a["x"]) - c(b["x"])) / R
    dF = max(abs(c(p) - c(q)) / abs(c(q)) for p, q in zip(ua, b["u"]))
    dS = abs(c(a["S"]) - c(b["S"])) / abs(c(b["S"]))
    good = dF < BAR_F and dS < BAR_S and dx < 1e-9
    print(f"sector {j} (arc end) | sector {jn} (ray end): x {c(b['x']):.4f}  |dx|/R {dx:.0e}  F_+-3 {dF:.1e} (bar {BAR_F:.0e})  "
          f"S_1 {dS:.1e} (bar {BAR_S:.0e}); rho {a['rho']:.0e} and {b['rho']:.0e}; fit spread {a['spread'] / abs(c(a['S'])):.1e}  {'agree' if good else 'MISS'}")
    return good


def cover(R, K, d):
    """what the sectors reached, against the forecast S_1 = e^{kbar x} G_22(x) (G's 22-term Taylor sum, converged to the last-term
    size 0.03 at |x| = 12): per record |S_1|, the forecast, the ratio, the fit spread and rho; per sector the reach"""
    c = lambda z: complex(*z)
    g = F.gco(C.sigma_series()[:23], F.KBAR)
    rows = []
    for j in range(K):
        fn = os.path.join(d, f"sector_R{R:g}_K{K}_{j}.jsonl")
        for q in read_records(fn) if os.path.exists(fn) else []:
            x, S = c(q["x"]), c(q["S"])
            fore = np.exp(F.KBAR * x) * np.polyval(g[::-1], x)
            rows.append((j, q["stage"], x, S, fore, q["spread"] / abs(S), q["rho"]))
    path = CSV.replace(".csv", f"_cover_R{R:g}_K{K}.csv")
    with open(path, "w") as f:
        f.write("sector,stage,x_re,x_im,abs_S,abs_forecast,ratio,fit_spread_rel,rho\n")
        for j, st, x, S, fo, sp, rho in rows:
            f.write(f"{j},{st.split(' ')[0]},{x.real},{x.imag},{abs(S)},{abs(fo)},{abs(S) / abs(fo)},{sp},{rho}\n")
    for j in sorted({t[0] for t in rows}):
        r = [t for t in rows if t[0] == j]
        arcs = [t for t in r if t[1].startswith("arc")]
        far = [t for t in r if abs(t[2]) > 9.99 * R / 12]
        print(f"sector {j}: {len(r)} records, {len(arcs)} on the arc, last x {r[-1][2]:.3f} (|x| {abs(r[-1][2]):.2f}, arg {np.angle(r[-1][2]):.3f}), "
              f"max rho {max(t[6] for t in r):.1e}")
    for name, sel in (("|x| 1 to 5", lambda x: abs(x) <= 5), ("|x| 5 to 9", lambda x: 5 < abs(x) <= 9), ("|x| above 9", lambda x: abs(x) > 9)):
        for label, cond in (("fit spread < 30%", lambda t: t[5] < 0.3), ("fit spread >= 30%", lambda t: t[5] >= 0.3)):
            r = [t for t in rows if sel(t[2]) and cond(t)]
            if r:
                ra = np.array([abs(t[3]) / abs(t[4]) for t in r])
                print(f"{name}, {label}: {len(r)} records, |S_1|/forecast median {np.median(ra):.3f}, from {ra.min():.3f} to {ra.max():.3f}")
    good = [t for t in rows if abs(np.polyval(g[::-1], t[2])) > 0.5 and t[5] < 0.3]      # forecast good to ~5% where |G_22| > 0.5
    if good:
        ra = np.array([abs(t[3]) / abs(t[4]) for t in good])
        print(f"where the forecast is good (|G_22| > 0.5) and the fit spread < 30%: {len(good)} records, |S_1|/forecast median {np.median(ra):.3f}, "
              f"from {ra.min():.3f} to {ra.max():.3f}; at |x| > 9: {sum(abs(t[2]) > 9 for t in good)} of them")
    allG = [(abs(t[3] * np.exp(-F.KBAR * t[2])), t) for t in rows]
    Gm = [z for z in allG if z[1][5] < 0.3]
    gm, t = max(Gm, key=lambda z: z[0])
    ga, ta = max(allG, key=lambda z: z[0])
    sm = max(rows, key=lambda t: abs(t[3]))
    big = [z for z in allG if z[0] > 68]
    print(f"sup |S_1| over the reached points {abs(sm[3]):.4g} at x = {sm[2]:.3f}")
    print(f"sup |G| over the points with fit spread < 30% ({len(Gm)}): {gm:.3f} at x = {t[2]:.3f}; over all {len(allG)}: {ga:.4g} at x = {ta[2]:.3f} "
          f"(fit spread {ta[5]:.1f} of |S_1|); points with |G| > 68: {len(big)}, all with fit spread > 30%: {all(z[1][5] >= 0.3 for z in big)}")
    print(f"the reading's error in G is its fit spread times |G|: at the largest resolved |G| it is {t[5] * gm:.3g}")


def build(recs):
    """(ends, starts, grid, ns) of the sectors' records; exits on an unfinished sector"""
    ends, starts, grid, ns = [], [], [], []
    for j, r in enumerate(recs):
        arc = [q for q in r if q["stage"].startswith("arc")]
        ray = [q for q in r if q["stage"] == "ray"]
        if not arc or not ray:
            raise SystemExit(f"FAIL: sector {j} has no {'arc' if not arc else 'ray'} records (not finished)")
        n = int(arc[0]["stage"].split("/")[1])
        on = [q for q in arc if q["t"] > 1 - 1e-9]
        if len(on) != n:
            raise SystemExit(f"FAIL: sector {j} has {len(on)} of its {n} arc points")
        ns.append(n)
        starts.append(ray[-1])
        ends.append(on[-1])
        grid += [dict(q, sector=j) for q in [starts[-1]] + on[:-1]]
    if len(set(ns)) != 1:
        raise SystemExit(f"FAIL: the sectors' arc grids differ: {ns}")
    return ends, starts, grid, ns


def join(R, K, d, mutate=""):
    c = lambda z: complex(*z)
    ends, starts, grid, ns = build(load_sectors(R, K, d))
    ok = True
    jd = []
    for j in range(K):
        a, b = ends[j], starts[(j + 1) % K]
        ua = a["u"][::-1] if mutate == "swap" and j == 0 else a["u"]
        xa = c(a["x"]) * (1 + 1e-3 if mutate == "xshift" and j == 0 else 1)
        dx = abs(xa - c(b["x"])) / R
        dF = max(abs(c(p) - c(q)) / abs(c(q)) for p, q in zip(ua, b["u"]))
        dS = abs(c(a["S"]) - c(b["S"])) / abs(c(b["S"]))
        good = dF < BAR_F and dS < BAR_S and dx < 1e-9
        ok &= good
        jd.append((dF, dS))
        print(f"junction {j}: x {c(b['x']):.4f}  |dx|/R {dx:.0e}  F_+-3 {dF:.1e} (bar {BAR_F:.0e})  S_1 {dS:.1e} (bar {BAR_S:.0e})  "
              f"{'agree' if good else 'MISS'}")
    x, S = np.array([c(q["x"]) for q in grid]), np.array([c(q["S"]) for q in grid])
    N = len(x)
    if not np.allclose(x, R * np.exp(2j * np.pi * np.arange(N) / N), rtol=0, atol=1e-9 * R):
        print("FAIL: the grid is not R e^{2 pi i m/N}")
        ok = False
    sig = C.sigma_series()
    G = np.abs(S * np.exp(-F.KBAR * x))
    ck = np.fft.fft(S) / N
    dev = " ".join(f"{abs(ck[k] / R ** k - sig[k]) / abs(sig[k]):.1e}" for k in range(13))
    al = 2.6e-3 * (1 - F.X0 / R) / (F.X0 / R) ** 23 if R > F.X0 else float("nan")
    step = np.angle(np.roll(S, -1) / S)
    wind = float(step.sum() / (2 * np.pi))
    if abs(wind - round(wind)) > 1e-3 or np.abs(step).max() > np.pi / 2:
        print(f"FAIL: winding {wind:.4f} is not an integer or a step of arg S_1 exceeds pi/2 ({np.abs(step).max():.2f}): grid too coarse")
        ok = False
    out = dict(R=R, K=K, N=N, sup_S=float(np.abs(S).max()), arg_S=float(np.angle(x[np.abs(S).argmax()])), sup_G=float(G.max()),
               arg_G=float(np.angle(x[G.argmax()])), allowed_G_K22=al, winding=round(wind, 6), max_dargS=float(np.abs(step).max()),
               c_neg_max=float(max(abs(ck[-k]) for k in range(1, min(32, N // 2))) / np.abs(S).max()),
               rho_max=max(q["rho"] for q in grid), spread_max=float(max(q["spread"] / abs(c(q["S"])) for q in grid)),
               junction_F_max=max(a for a, _ in jd), junction_S_max=max(b for _, b in jd), closes=bool(ok))
    print(json.dumps(out))
    print("c_k against the stored sigma_k, k = 0..12:", dev)
    if not mutate:
        rows = []
        if os.path.exists(CSV):
            rows = [l for l in open(CSV).read().splitlines()[1:] if (float(l.split(",")[0]), int(l.split(",")[1])) != (R, K)]
        with open(CSV, "w") as f:
            f.write("R,K,N," + ",".join(k for k in out if k not in ("R", "K", "N")) + "\n")
            f.write("\n".join(rows + [",".join(str(v) for v in out.values())]) + "\n")
        with open(PTS.format(R=R, K=K), "w") as f:
            f.write("R,K,m,sector,x_re,x_im,S_re,S_im,abs_S,abs_G,rho,fit_spread\n")
            for m, q in enumerate(grid):
                f.write(f"{R:g},{K},{m},{q['sector']},{x[m].real},{x[m].imag},{S[m].real},{S[m].imag},{abs(S[m])},{G[m]},{q['rho']},{q['spread']}\n")
    print("CIRCLE CLOSES" if ok else "FAIL: a junction misses")
    return ok


if __name__ == "__main__":
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in sys.argv[1:] if a.startswith("--"))}
    if "r1" in opt:
        RFIX = float(opt["r1"])
    FRESH = "fresh" in opt
    if pos[0] == "compare" and "ray" in opt:
        compare_ray(float(pos[1]), pos[2], int(pos[3]), int(pos[4]), pos[5], int(pos[6]), int(pos[7]))
    elif pos[0] == "wedge":
        sys.exit(0 if wedge(float(pos[1]), int(pos[2]), pos[3], int(pos[4]), opt.get("mutate", "")) else 1)
    elif pos[0] == "cover":
        cover(float(pos[1]), int(pos[2]), pos[3])
    elif pos[0] == "compare":
        compare(float(pos[1]), pos[2], int(pos[3]), int(pos[4]), pos[5], int(pos[6]), int(pos[7]))
    elif pos[0] == "sens":
        sens(float(pos[1]), int(pos[2]), pos[3], int(opt.get("every", 8)), [int(t) for t in opt["sectors"].split(",")] if "sectors" in opt else None)
    elif pos[0] == "run":
        run(float(pos[1]), int(pos[2]), int(pos[3]), pos[4], float(opt.get("dx", 0.12)), float(opt["rdx"]) if "rdx" in opt else None, "resume" in opt)
    else:
        sys.exit(0 if join(float(pos[1]), int(pos[2]), pos[3], opt.get("mutate", "")) else 1)
