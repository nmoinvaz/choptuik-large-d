#!/usr/bin/env python3
"""#1153, #1302: a converged state of a designed tilted chart (renode.py, march_rn.py, pilot.py: its meta holds valley, h
and hp) put on another number of collocation angles M, as a start for pilot.py at that M, on the uniform grid or on
tau_map.py's stretched grid (meta map = [s0, L]: i1302/map_start.py's starts and pilot.py's solves of them).

    python3 resample_tilted.py STATE.npz OUT.npz --M 384 [--method exact|numpy] [--truth auto|all|J,J,...] [--delta0 DEC]
                               [--mutate parity|delta|chart|theta|map|hardcut] [--compare REF.npz] [--allow_unraw]
    python3 resample_tilted.py --selftest [--mutate parity|delta|chart|numpy|theta|map|hardcut]

Every field block (centre, nodes, horizon) is resampled by hpkernel.driver.resample_z (method exact since #1179: the exact
trigonometric interpolation of the hi words, rounded once to f64, from integer arithmetic, the same bits on every platform;
the lo words are dropped). h and h' (period pi on the half grid theta_j = pi j / M, an even block in resample_z's terms) are
resampled the same way, so the chart is the same band-limited h(theta) on the new grid. Delta keeps its double-double value
(or --delta0, a decimal string). The plan (meta segs), nodes, valley, series orders and the rest of the meta are kept; meta M,
state and resample change. This is I1153-dh610/rn384/build_seed_rn.py of the raw-data repository with resample_z's exact
path for h and h' as well (that script took them by numpy's FFT) and gates in place of its asserts.

A stretched state's unknowns are its fields at theta_j = g(s_j) on the uniform grid s_j = pi j / M, and g(s + pi) =
g(s) + pi, so each block keeps its parity as a function of s, and its h and h' are h(g(s)) and h'(g(s)), period pi in s
(tau_map.py). They are resampled in s by the same resample_z: the new values are the old ones' interpolant in s at the
points s'_j = pi j / M_new, whose angles g(s'_j) are the new grid's on the same map. The map [s0, L] is kept bit for bit.
meta map_planned is dropped: the plan is the old M's, and pilot.py plans every segment of a mapped start without it
(tau_map_gain.gate_plan), as it does map_start.py's starts. h(g(s)) is not band-limited in s, whatever the chart's band
in theta (the map spreads it), so on a stretched state R2's premise is the kernel's own check of the chart instead.

Gates (bars written before the first run; OUT.npz is written only when all pass, else OUT_fail.json, exit 1):
  R1  layout and kept parts: 4 (K + 1) M + 1 finite unknowns; Delta bit for bit the state's (or --delta0's split); the meta
      equal to the state's apart from M, h, hp, state and resample (and map_planned, on a stretched state); a stretched
      state's map [s0, L] bit for bit the state's
  R2  chart: on the uniform grid the state's h and h' have no content above the design's kmax (default 80) beyond 1e-12 of
      their largest harmonic; on a stretched grid set_tilt's measure (model::tilt_hp_mismatch: max |D h - h' g'| over
      max |h' g'|, D the spectral derivative in s without the Nyquist harmonic) is at most 1e-10, the kernel's bar, on the
      state's grid with its h, h' and g', and on the new grid with the new h, h' and the g' of the output's map at the new M
      (40 digits, the bits of pilot.map_gp); on both grids each new value is the correct rounding of the exact interpolation
      (resample_check.direct, mpmath: shares no code with resample_z) to 1/2 ulp; numpy's zero-padded FFT (build_seed_rn.py's
      method) agrees within 4e-15 max|h|; the way back to the state's M gives its h and h' within 8 ulp of max|h|, on a
      stretched grid for M up only (M down drops s-harmonics that h(g(s)) has, and the measure on the new grid judges them)
  R3  state: in the blocks of --truth (auto: the centre's two, the four of each node of the valley segment and the horizon's
      two; all: every block) each new value is the correct rounding of the exact interpolation to 1/2 ulp (judge's floor:
      values below 2^-80 of the block's largest are judged by size), as hp/resample_check.py judges
  R4  state, M up only: the way back to the state's M gives its hi words within 8 ulp of each block's largest |value|
  R5  stretched grid, M up only: every block, and h and h', against the state's function of theta at the output grid's
      angles (tau_map.interp_dd of the hi words from the state's map to the output's: each angle g(s'_j) formed at 60 digits
      and taken back through the state's g^-1, the interpolant summed in double-double; it shares no code with resample_z
      or resample_check) within 2 u_b, u_b = 2^-53 of the block's largest |value|. Not run for M down, where the new values
      are the s-harmonics up to the new M and not the interpolant
Controls, each must exit 1: --method numpy (R2 and R3: numpy's sums are off by more than 1/2 ulp in places), --mutate parity
(the blocks' parities swapped, driver._RS_MUT 4: R3, R4), delta (Delta's lo word dropped: R1), chart (h and h' resampled as
odd blocks: R2), on either grid (numpy, parity and chart fail R5 as well on a stretched state, M up); on a stretched
state only, theta (every block and h, h' taken at s = g(s'_j), the new grid's angles, as if the state were on the uniform
grid: tau_map's inverse control; R2, R3, R4, R5), map (the output's L moved by 2^-40, pilot.py --selftest_map's mapL: R1,
R5), hardcut (the state's h and h' each cut hard above s-harmonic M/8 before the resample, so that h' is not h's
derivative on the grid, as the walk's hard-cut chart is on a stretched grid: R2 by its premise alone, its other parts
holding). --selftest runs the gates on two planted states, each also through the file path: the uniform one (M 16 -> 24
and 16 -> 12) and a stretched one (s0 0.7, L 0.85; M 48 -> 64 and 48 -> 40; fields and chart trigonometric polynomials of
theta at the mapped angles, whose new values must also lie within 1e-14 of each block's largest |value| of the closed
forms at the new grid's angles). Unmutated every case must pass; with a control, every case it applies to (theta, map and
hardcut: the stretched ones) must fail, and the selftest exits 0 if any passes.
--compare REF.npz, information and not a gate: max |new - REF| (hi + lo) per block, of h and h', and Delta's difference,
into OUT.json, for REF a state of the new M on the same grid.
"""
import argparse
import hashlib
import json
import math
import os
import sys
import tempfile
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import numpy as np  # noqa: E402

import hpkernel.driver as drv  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from resample_check import direct, judge  # noqa: E402

getcontext().prec = 60
KEPT_OUT = ("M", "h", "hp", "state", "resample")  # the meta keys this script sets
ULP_TRIP = 8  # the round trip's bar in ulp of the block's largest value
HP_BAR = 1e-10  # set_tilt's bar on tilt_hp_mismatch
R5_UB = 2
MAP_MUT = ("theta", "map", "hardcut")  # the controls of a stretched state
L_SHIFT = 2.0 ** -40


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def parities(K):
    return ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]


def rs(z, M_old, M_new, K, method, mut=0):
    """resample_z on z (hi words) with driver._RS_MUT set to mut for this call only"""
    saved = drv._RS_MUT
    drv._RS_MUT = mut
    try:
        return np.asarray(drv.resample_z(np.asarray(z, float), M_old, M_new, K, method=method)[0])
    finally:
        drv._RS_MUT = saved


def chart_rs(h, hp, M_old, M_new, method, mut=0):
    zn = rs(chart_z(h, hp), M_old, M_new, 0, method, mut)
    return zn[M_new:2 * M_new], zn[3 * M_new:4 * M_new]


def trig(f, mn):
    """build_seed_rn.py's zero-padded FFT: f on M points of one period, the same function on mn points (|q| < M/2 kept)"""
    f = np.asarray(f, float)
    m = len(f)
    g = np.fft.fft(f)
    h = np.zeros(mn, complex)
    for k in range(-(m // 2) + 1, m // 2):
        if abs(k) < (mn + 1) // 2:
            h[k % mn] = g[k % m]
    return np.real(np.fft.ifft(h)) * (mn / m)


def band_tail(f, kmax):
    """content above |q| = kmax of the M-point FFT of f, relative to its largest harmonic"""
    g = np.fft.fft(np.asarray(f, float))
    q = np.abs(np.fft.fftfreq(len(f), d=1.0 / len(f)))
    big = np.abs(g).max()
    return float(np.abs(g[q > kmax]).max() / big) if big and (q > kmax).any() else 0.0


def truth_bad(new, src, M_old, M_new, odd, label, tally):
    return judge(label, new, direct(src, M_old, M_new, odd), tally)


def map_theta(M, grid):
    """theta_j = g(s_j) and g'(s_j) of the map grid = [s0, L] at s_j = pi j / M (map_start.mapped_theta, 40 digits)"""
    i1302 = os.path.join(HP, "i1302")
    if i1302 not in sys.path:
        sys.path.append(i1302)
    from map_start import mapped_theta
    return mapped_theta(M, float(grid[0]), float(grid[1]))


def tilt_mismatch(h, hp, gp):
    """model::tilt_hp_mismatch's ratio err / size, the measure set_tilt bars at 1e-10"""
    h = np.asarray(h, float)
    m = len(h)
    k = np.fft.rfftfreq(m, 1.0 / m)
    d = np.fft.irfft(np.fft.rfft(h) * (2j * k) * (k < m / 2), n=m)
    ds = np.asarray(hp, float) * np.asarray(gp, float)
    size = float(np.abs(ds).max())
    return float(np.abs(d - ds).max() / size) if size else float("inf")


def hard_cut(f, q):
    """f with its half-grid harmonics above q set to zero"""
    c = np.fft.rfft(np.asarray(f, float))
    c[q + 1:] = 0.0
    return np.fft.irfft(c, n=len(f))


def chart_z(h, hp):
    """h and h' as the two even blocks of a K = 0 layout (parities odd, even, odd, even)"""
    z0 = np.zeros(len(h))
    return np.concatenate([z0, h, z0, hp, [0.0]])


def theta_route(z, M_old, M_new, K, frm, to, inverse=False, T=None):
    """tau_map.interp_dd of the hi words z from the grid frm to the grid to: (hi, lo, T); inverse: the target angles taken
    as the source's s (interp_matrix's control)"""
    import tau_map
    T = T or tau_map.interp_matrix(M_old, M_new, frm, to, mutate="inverse" if inverse else None)
    oh, ol = tau_map.interp_dd(z, np.zeros_like(z), M_old, M_new, K, frm, to, T=T)
    return oh, ol, T


def ub_err(new, rh, rl):
    """max |new - (rh + rl)| in units of 2^-53 max|rh| (0 for an exact zero block, else inf there)"""
    e = float(np.abs((np.asarray(new) - rh) - rl).max())
    b = float(np.abs(rh).max())
    return e / math.ldexp(b, -53) if b else (0.0 if e == 0 else float("inf"))


def trip_ulps(back, src):
    """the largest |back - src| in ulp of max|src| (0 for a zero block)"""
    b = float(np.abs(src).max())
    return float(np.abs(np.asarray(back) - np.asarray(src)).max() / math.ulp(b)) if b else float(np.abs(back).max())


def truth_blocks(spec, K, b):
    """the block indices R3 judges: auto (centre, the valley's nodes b and b + 1, horizon), all, or a comma list"""
    n = 4 * (K + 1)
    if spec == "all":
        return list(range(n))
    if spec == "auto":
        js = [0, 1] + [2 + 4 * i + f for i in (b, b + 1) for f in range(4)] + [n - 2, n - 1]
        return sorted(set(js))
    js = sorted({int(x) for x in spec.split(",") if x != ""})
    if not js or min(js) < 0 or max(js) >= n:
        raise SystemExit(f"--truth {spec}: block indices must lie in 0..{n - 1}")
    return js


def build(zh, zl, meta, M_new, method="exact", truth="auto", delta0=None, mutate="", log=print):
    """the resampled state and its gate record: (zn, znl, meta_new, rec); rec['pass'] is True when every gate holds"""
    t0 = time.time()
    M_old, K = int(meta["M"]), len(meta["nodes"])
    if "h" not in meta or "hp" not in meta or "valley" not in meta:
        raise SystemExit("not a designed tilted chart (the meta has no valley, h and hp): an x-chart state's chart depends "
                         "on M through its valley angle iv, and is not resampled here")
    n_old = 4 * (K + 1) * M_old + 1
    if len(zh) != n_old or len(zl) != n_old:
        raise SystemExit(f"the state has {len(zh)} unknowns, not 4 (K + 1) M + 1 = {n_old} (K {K}, M {M_old})")
    nodes = list(meta["nodes"])
    valley = [float(v) for v in meta["valley"]]
    b = next(i for i in range(K - 1) if [nodes[i], nodes[i + 1]] == valley)
    grid = meta.get("map")
    if grid is not None:
        grid = [float(v) for v in grid]
        if len(grid) != 2 or not all(math.isfinite(v) for v in grid) or not grid[1] > 0:
            raise SystemExit(f"meta map {meta['map']} is not [s0, L] with L > 0")
    elif mutate in MAP_MUT:
        raise SystemExit(f"--mutate {mutate} is a control of a stretched state (meta map)")
    grid_out = None if grid is None else [grid[0], grid[1] + L_SHIFT] if mutate == "map" else list(grid)
    up = M_new > M_old
    mut_state = 4 if mutate == "parity" else 0
    zh = np.asarray(zh, float)
    h, hp = np.asarray(meta["h"], float), np.asarray(meta["hp"], float)
    if mutate == "hardcut":
        h, hp = hard_cut(h, M_old // 8), hard_cut(hp, M_old // 8)
    if mutate == "theta":
        zn, _, T_inv = theta_route(zh, M_old, M_new, K, grid, grid, inverse=True)
        zc = theta_route(chart_z(h, hp), M_old, M_new, 0, grid, grid, T=T_inv)[0]
        hn, hpn = zc[M_new:2 * M_new], zc[3 * M_new:4 * M_new]
    else:
        zn = rs(zh, M_old, M_new, K, method, mut_state)
        hn, hpn = chart_rs(h, hp, M_old, M_new, method, 4 if mutate == "chart" else 0)
    znl = np.zeros_like(zn)
    if delta0 is not None:
        d = Decimal(delta0)
        want = (float(d), float(d - Decimal(float(d))))
    else:
        want = (float(zh[-1]), float(zl[-1]))
    zn[-1], znl[-1] = want
    if mutate == "delta":
        znl[-1] = 0.0
    t_rs = time.time() - t0
    rec = dict(M_old=M_old, M_new=M_new, K=K, method=method, mutate=mutate or "none", truth=truth,
               delta0=delta0, valley_segment=b)
    if grid is not None:
        rec.update(map=grid, map_out=grid_out)
    gates = {}

    # R1
    ok_len = len(zn) == 4 * (K + 1) * M_new + 1 and bool(np.isfinite(zn).all()) and bool(np.isfinite(znl).all())
    ok_delta = (float(zn[-1]), float(znl[-1])) == want
    meta_new = dict(meta, M=M_new, h=[float(v) for v in hn], hp=[float(v) for v in hpn])
    kept_out = KEPT_OUT
    if grid is not None:
        meta_new.pop("map_planned", None)
        meta_new["map"] = grid_out
        kept_out += ("map_planned",)
    same = all(k in meta_new and meta_new[k] == meta[k] for k in meta if k not in kept_out)
    gates["R1"] = dict(ok=bool(ok_len and ok_delta and same), layout=bool(ok_len), delta=bool(ok_delta), meta=bool(same),
                       Delta=[float(zn[-1]), float(znl[-1])])
    if grid is not None:
        ok_map = [float(v).hex() for v in meta_new["map"]] == [float(v).hex() for v in meta["map"]]
        gates["R1"].update(ok=gates["R1"]["ok"] and ok_map, map=bool(ok_map), map_planned="map_planned" in meta_new)

    # R2
    kmax = int((meta.get("design") or {}).get("kmax") or 80)
    tails = [band_tail(h, kmax), band_tail(hp, kmax)]
    if grid is None:
        premise = max(tails) <= 1e-12
        r2 = dict(kmax=kmax, band_tail=max(tails))
    else:
        mis = [tilt_mismatch(h, hp, map_theta(M_old, grid)[1]), tilt_mismatch(hn, hpn, map_theta(M_new, grid_out)[1])]
        premise = max(mis) <= HP_BAR
        r2 = dict(hp_mismatch_old=mis[0], hp_mismatch_new=mis[1], hp_bar=HP_BAR, kmax=kmax, band_tail_info=max(tails))
    tally = []
    bad_h = truth_bad(hn, h, M_old, M_new, False, "h", tally) + truth_bad(hpn, hp, M_old, M_new, False, "hp", tally)
    hmax = max(float(np.abs(h).max()), float(np.abs(hp).max()))
    dfft = max(float(np.abs(trig(h, M_new) - hn).max()), float(np.abs(trig(hp, M_new) - hpn).max()))
    trip_h = None
    if grid is None or up:
        hb, hpb = chart_rs(hn, hpn, M_new, M_old, "exact")
        trip_h = max(trip_ulps(hb, h), trip_ulps(hpb, hp))
    gates["R2"] = dict(ok=bool(premise and bad_h == 0 and dfft <= 4e-15 * hmax and (trip_h is None or trip_h <= ULP_TRIP)),
                       **r2, truth_bad=int(bad_h), truth_max_ulp=max(t["max_ulp"] for t in tally),
                       fft_diff=dfft, fft_bar=4e-15 * hmax, trip_ulp=trip_h)

    # R3
    par = parities(K)
    js = truth_blocks(truth, K, b)
    t1 = time.time()
    tally = []
    bad_z = 0
    for j in js:
        src = zh[j * M_old:(j + 1) * M_old]
        bad_z += truth_bad(zn[j * M_new:(j + 1) * M_new], src, M_old, M_new, par[j] == "odd", f"block {j}", tally)
    gates["R3"] = dict(ok=bool(bad_z == 0), blocks=js, entries=sum(t["n"] for t in tally), truth_bad=int(bad_z),
                       truth_max_ulp=max(t["max_ulp"] for t in tally), seconds=round(time.time() - t1, 1))

    # R4
    if M_new > M_old:
        back = rs(zn, M_new, M_old, K, "exact")
        trip = max(trip_ulps(back[j * M_old:(j + 1) * M_old], zh[j * M_old:(j + 1) * M_old]) for j in range(4 * (K + 1)))
        gates["R4"] = dict(ok=bool(trip <= ULP_TRIP), trip_ulp=trip)
    else:
        gates["R4"] = dict(ok=True, trip_ulp=None, note="M down: harmonics above the new M are dropped, no round trip")

    # R5
    if grid is not None and up:
        t1 = time.time()
        rh, rl, T = theta_route(zh, M_old, M_new, K, grid, grid_out)
        errs = [ub_err(zn[j * M_new:(j + 1) * M_new], rh[j * M_new:(j + 1) * M_new], rl[j * M_new:(j + 1) * M_new])
                for j in range(4 * (K + 1))]
        ch, cl, _ = theta_route(chart_z(h, hp), M_old, M_new, 0, grid, grid_out, T=T)
        e_chart = max(ub_err(v, ch[o * M_new:(o + 1) * M_new], cl[o * M_new:(o + 1) * M_new]) for v, o in ((hn, 1), (hpn, 3)))
        worst = max(errs)
        gates["R5"] = dict(ok=bool(worst <= R5_UB and e_chart <= R5_UB), max_ub=worst, worst_block=int(np.argmax(errs)),
                           chart_max_ub=e_chart, bar_ub=R5_UB, seconds=round(time.time() - t1, 1))
    elif grid is not None:
        gates["R5"] = dict(ok=True, max_ub=None, note="M down: the new values are the s-harmonics up to the new M")
    rec.update(gates=gates, ok=all(g["ok"] for g in gates.values()), seconds=round(time.time() - t0, 1),
               resample_seconds=round(t_rs, 1))
    for k, g in gates.items():
        log(f"{k}: {'pass' if g['ok'] else 'FAIL'}: " + ", ".join(f"{a} {v}" for a, v in g.items() if a != "ok"))
    meta_new["resample"] = dict(M_old=M_old, method=method, mutate=mutate or "none", delta0=delta0)
    if grid is not None:
        meta_new["resample"]["map"] = grid
    return zn, znl, meta_new, rec


def block_names(K):
    """the field blocks of the layout, as tau_map.parities lists them"""
    return ["p1", "c0"] + [f"{f}[{i}]" for i in range(K) for f in ("p", "m", "a", "c")] + ["m_h", "a_h"]


def compare(zn, znl, meta_new, path):
    """information, not a gate: the new state against REF (path), a state of the new M on the same grid"""
    rh, rl, mr = drv.load(path)
    rh, rl = np.asarray(rh, float), np.asarray(rl, float)
    M, K = int(meta_new["M"]), len(meta_new["nodes"])
    if int(mr["M"]) != M or mr.get("map") != meta_new.get("map") or list(mr["nodes"]) != list(meta_new["nodes"]):
        raise SystemExit(f"--compare {path}: not a state of M {M} on the grid {meta_new.get('map')} with these nodes")
    rows = []
    for j, name in enumerate(block_names(K)):
        s = slice(j * M, (j + 1) * M)
        d = float(np.abs((zn[s] - rh[s]) + (znl[s] - rl[s])).max())
        big = float(np.abs(rh[s] + rl[s]).max())
        rows.append(dict(block=j, name=name, max_abs=d, rel=d / big if big else None))
    for name in ("h", "hp"):
        ref = np.asarray(mr[name], float)
        d = float(np.abs(np.asarray(meta_new[name], float) - ref).max())
        rows.append(dict(block=None, name=name, max_abs=d, rel=d / float(np.abs(ref).max())))
    dD = (Decimal(float(zn[-1])) + Decimal(float(znl[-1]))) - (Decimal(float(rh[-1])) + Decimal(float(rl[-1])))
    for r in rows:
        print(f"compare {r['name']:>5}: max|new - ref| {r['max_abs']:.3e}, {r['rel']:.3e} of the ref's largest")
    print(f"compare Delta: new - ref {float(dD):.6e}")
    return dict(ref=os.path.abspath(path), ref_sha256=sha(path), Delta_diff=float(dD), rows=rows)


def run(a):
    out = a.out
    require_raw(out, allow=a.allow_unraw)
    if not out.endswith(".npz"):
        raise SystemExit("OUT must end in .npz")
    d = np.load(a.state)
    zh, zl, meta = np.asarray(d["zh"]), np.asarray(d["zl"]), json.loads(str(d["meta"]))
    grid = f", map {meta['map']}" if meta.get("map") is not None else ""
    print(f"{a.state}: M {meta['M']} -> {a.M}, K {len(meta['nodes'])}, D {meta['D']}{grid}, method {a.method}, mutate "
          f"{a.mutate or 'none'}, truth {a.truth}", flush=True)
    zn, znl, meta_new, rec = build(zh, zl, meta, a.M, a.method, a.truth, a.delta0, a.mutate)
    meta_new["state"] = os.path.basename(out)
    meta_new["resample"]["source"] = os.path.basename(a.state)
    rec.update(source=os.path.abspath(a.state), source_sha256=sha(a.state), D=meta["D"],
               segs_steps=sum(len(g) - 1 for g in meta["segs"]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    if rec["ok"]:
        if getattr(a, "compare", None):
            rec["compare"] = compare(zn, znl, meta_new, a.compare)
        drv.save(out, zn, znl, meta_new)
        rec.update(out=os.path.abspath(out), out_sha256=sha(out))
        json.dump(rec, open(out[:-4] + ".json", "w"), indent=1)
        print(f"RESAMPLE yes {out} sha256 {rec['out_sha256'][:16]} ({rec['seconds']} s)")
        return 0
    json.dump(rec, open(out[:-4] + "_fail.json", "w"), indent=1)
    print(f"RESAMPLE no: {', '.join(k for k, g in rec['gates'].items() if not g['ok'])} failed; nothing written but "
          f"{out[:-4]}_fail.json")
    return 1


PLANTED_MAP = (0.7, 0.85)


def planted_chart(th):
    return (1.4e-3 * np.cos(2 * (th - 1.1)) + 2e-4 * np.cos(6 * (th - 0.4)),
            -2.8e-3 * np.sin(2 * (th - 1.1)) - 1.2e-3 * np.sin(6 * (th - 0.4)))


def planted(M, K=3, grid=None):
    """a planted designed-chart state: smooth blocks of both parities (a few harmonics), h band-limited to |q| <= 3; with
    grid = (s0, L), the same functions of theta at the stretched grid's angles. Returns (zh, zl, meta, forms), forms the
    blocks' (harmonics, coefficients)"""
    rng = np.random.default_rng(5)
    th = np.pi * np.arange(M) / M if grid is None else map_theta(M, grid)[0]
    par = parities(K)
    blocks, forms = [], []
    for p in par:
        ks = (1, 3, 5) if p == "odd" else (0, 2, 4)
        a = rng.standard_normal(3) * 10.0 ** rng.uniform(-2, 1, 3)
        blocks.append(sum(c * np.cos(k * th + 0.3 * k) for c, k in zip(a, ks)))
        forms.append((ks, a))
    zh = np.concatenate(blocks + [[2.0695591669015242]])
    zl = np.zeros_like(zh)
    zl[-1] = 1.568178220741153e-16
    h, hp = planted_chart(th)
    nodes = [0.0025, 0.005, 0.02, 0.5][:K]
    meta = dict(D=3.0103125, M=M, nodes=nodes, valley=[0.005, 0.02], h=[float(v) for v in h], hp=[float(v) for v in hp],
                segs=[[0.0025, 0.004, 0.005], [0.005, 0.01, 0.02]][:K - 1], kt=36, kc=100, ks=250, kfreeze=None,
                match_node=None, design=dict(kmax=3, eps0=5e-4))
    if grid is not None:
        meta.update(map=[float(v) for v in grid], map_planned=True)
    return zh, zl, meta, forms


def planted_err(zn, hn, hpn, forms, M_new, grid):
    """the largest |new - closed form| at the new grid's angles, over each block's (and h's, h''s) largest |closed form|"""
    th = map_theta(M_new, grid)[0]
    e = 0.0
    for j, (ks, a) in enumerate(forms):
        want = sum(c * np.cos(k * th + 0.3 * k) for c, k in zip(a, ks))
        e = max(e, float(np.abs(zn[j * M_new:(j + 1) * M_new] - want).max() / np.abs(want).max()))
    for got, want in zip((hn, hpn), planted_chart(th)):
        e = max(e, float(np.abs(np.asarray(got) - want).max() / np.abs(want).max()))
    return e


def selftest(mutate):
    """the gates on the planted states, up and down and through the file path: all pass unmutated; a control must fail
    every case it applies to"""
    method = "numpy" if mutate == "numpy" else "exact"
    mu = "" if mutate == "numpy" else mutate
    oks = []
    for grid in (None, PLANTED_MAP):
        if grid is None and mu in MAP_MUT:
            continue
        M0, Ms = (16, (24, 12)) if grid is None else (48, (64, 40))
        kind = "planted" if grid is None else f"planted stretched {list(grid)}"
        zh, zl, meta, forms = planted(M0, grid=grid)
        for M_new in Ms:
            zn, znl, mn, rec = build(zh, zl, meta, M_new, method, "all", None, mu, log=lambda s: print("  " + s))
            ok = rec["ok"]
            if grid is not None:
                e = planted_err(zn, mn["h"], mn["hp"], forms, M_new, grid)
                print(f"  closed forms at the new grid's angles: {e:.1e} of each block's largest (bar 1e-14)")
                ok = ok and e <= 1e-14
            failed = [k for k, g in rec["gates"].items() if not g["ok"]]
            oks.append(ok)
            print(f"{kind} {M0} -> {M_new}: {'pass' if ok else 'FAIL'}" + (f" ({', '.join(failed)})" if failed else ""))
        # the file path through run(): a temp folder, allowed
        with tempfile.TemporaryDirectory() as t:
            src = os.path.join(t, "src.npz")
            drv.save(src, zh, zl, meta)
            args = argparse.Namespace(state=src, out=os.path.join(t, "out.npz"), M=Ms[0], method=method, truth="auto",
                                      delta0="2.0695591713740210514011875230281032309104344640568", mutate=mu,
                                      allow_unraw=True, compare=None)
            rc = run(args)
            ok = False
            if rc == 0:
                z2 = np.load(os.path.join(t, "out.npz"))
                m2 = json.loads(str(z2["meta"]))
                d = Decimal(float(z2["zh"][-1])) + Decimal(float(z2["zl"][-1]))
                ok = (abs(d - Decimal(args.delta0)) < Decimal("1e-31") and m2["M"] == Ms[0] and len(m2["h"]) == Ms[0]
                      and m2["segs"] == meta["segs"])
                if grid is not None:
                    ok = ok and m2["map"] == meta["map"] and "map_planned" not in m2
            oks.append(ok)
            print(f"{kind} file path {M0} -> {Ms[0]}: {'pass' if ok else 'FAIL'}")
    # unmutated every case must pass; a control passes the selftest (exit 0) if it does not fire on some case
    ok = any(oks) if mutate else all(oks)
    print("selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state", nargs="?")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--M", type=int)
    ap.add_argument("--method", choices=("exact", "numpy"), default="exact")
    ap.add_argument("--truth", default="auto", help="blocks R3 judges: auto, all or a comma list of block indices")
    ap.add_argument("--delta0", help="Delta of the start, a decimal string (default: the state's)")
    ap.add_argument("--mutate", default="", choices=("", "parity", "delta", "chart", "numpy") + MAP_MUT)
    ap.add_argument("--compare", help="a state of the new M on the same grid: max |new - REF| per block (information)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest(a.mutate))
    if not (a.state and a.out and a.M):
        ap.error("STATE OUT --M are needed")
    if a.mutate == "numpy":
        ap.error("--mutate numpy is the selftest's; use --method numpy")
    sys.exit(run(a))


if __name__ == "__main__":
    main()
