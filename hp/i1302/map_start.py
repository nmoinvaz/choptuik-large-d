#!/usr/bin/env python3
"""#1302: a converged state of a designed tilted chart (meta valley, h, hp; i1153/renode.py, march_rn.py, pilot.py,
i1302/rechart.py) put on tau_map.py's stretched grid, theta = g(s) with g the arctan map of centre s0 and stretch L, at M'
points, as a start for i1153/pilot.py there (meta map = [s0, L]).

    python3 i1302/map_start.py STATE.npz OUT.npz --M 256 --L 0.42 --s0 1.94 [--threads 4] [--mutate theta|delta]
                               [--allow_unraw]
    python3 i1302/map_start.py --selftest [--mutate theta|delta]

Every field block goes through tau_map.interp_dd (the trigonometric interpolant of the double-double state, in double-
double, at the mapped angles). The chart's h and h' (period pi, even, on the half grid theta_j = pi j / M) are evaluated
at the mapped angles from h's own interpolant, h' as its derivative (chart_at), so the chart is the same function of theta
on both grids. Delta keeps its double-double value. The plan (meta segs) is kept; pilot.py plans every segment of a
mapped start itself. Meta M, map, h, hp, state and map_start change.

Gates (bars written before the first run; OUT.npz is written only when all pass, else OUT_fail.json, exit 1):
  S1  layout: 4 (K + 1) M' + 1 finite unknowns, Delta bit for bit, kfreeze None
  S2  chart: the kernel's set_tilt accepts h and h' on the mapped solver (its check: h' is h's spectral derivative over
      g' within 1e-10 of max|h'|); chart_at agrees with an mpmath evaluation of h's interpolant (chart_mp, a direct sum
      that shares no code with it) within 1e-14 of max|h| and max|h'| at 8 points
  S3  fields: interp_dd agrees with an mpmath evaluation of each block's interpolant within 1e-26 of the block's largest
      value, in the centre's p, the valley node's c and the horizon's a, at 4 points each
Controls, each must exit 1: --mutate theta (the chart evaluated at the uniform angles s_j: S2), delta (Delta's lo word
dropped: S1). --selftest runs the gates' comparisons on a planted state (M 16 -> 24, L 0.5, s0 0.7: fields and chart with
closed forms) and must pass; with --mutate theta it must fail.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import tau_map  # noqa: E402

PARITIES = None  # filled from tau_map.parities


def mapped_theta(M, s0, L, dps=40):
    """theta_j = g(s_j) and g'(s_j) at s_j = pi j / M, f64 rounded from dps digits (as i1274/tilt_det.angles)"""
    with mp.workdps(dps):
        tg = [tau_map.g_and_gp(mp.pi * j / M, mp.mpf(s0), mp.mpf(L)) for j in range(M)]
        return np.array([float(t) for t, _ in tg]), np.array([float(g) for _, g in tg])


def chart_coeffs(h, dps=30):
    """h's coefficients H_q of e^{2 i q theta}, q = 0 .. M/2 (numpy.fft.rfft(h) / M), summed in mpmath and rounded
    once: numpy's FFT leaves about 1e-16 max|h| in every harmonic, which h' multiplies by 2q, up to M"""
    with mp.workdps(dps):
        M = len(h)
        hv = [mp.mpf(float(v)) for v in h]
        cs = [mp.cos(2 * mp.pi * k / M) for k in range(M)]
        sn = [mp.sin(2 * mp.pi * k / M) for k in range(M)]
        return np.array([complex(float(mp.fsum(hv[j] * cs[q * j % M] for j in range(M)) / M),
                                 float(-mp.fsum(hv[j] * sn[q * j % M] for j in range(M)) / M)) for q in range(M // 2 + 1)])


def chart_at(h, theta):
    """h and dh/dtheta at theta from the even, period-pi trigonometric interpolant of h's M half-grid values"""
    h = np.asarray(h, float)
    M = len(h)
    H = chart_coeffs(h)             # e^{2 i q theta}, q = 0 .. M/2
    q = np.arange(len(H))
    w = np.where((q == 0) | (q == M // 2), 1.0, 2.0)
    E = np.exp(2j * np.outer(theta, q))
    return (E * (w * H)).real.sum(1), (E * (2j * q * w * H)).real.sum(1)


def chart_mp(h, th, dps=30):
    """chart_at's values at one angle th by a direct sum in mpmath (the check's independent path)"""
    with mp.workdps(dps):
        M = len(h)
        hv = [mp.mpf(float(v)) for v in h]
        val, der = mp.mpf(0), mp.mpf(0)
        for q in range(M // 2 + 1):
            c = sum(hv[j] * mp.cos(2 * q * mp.pi * j / M) for j in range(M)) / M
            s = sum(hv[j] * mp.sin(2 * q * mp.pi * j / M) for j in range(M)) / M
            w = 1 if q in (0, M // 2) else 2
            val += w * (c * mp.cos(2 * q * th) + s * mp.sin(2 * q * th))
            der += w * 2 * q * (-c * mp.sin(2 * q * th) + s * mp.cos(2 * q * th))
        return float(val), float(der)


def field_mp(fh, fl, odd, th, dps=40):
    """the trigonometric interpolant of one half-grid block (hi + lo, odd: f(t + pi) = -f(t)) at th, in mpmath"""
    with mp.workdps(dps):
        M = len(fh)
        f = [mp.mpf(float(a)) + mp.mpf(float(b)) for a, b in zip(fh, fl)]
        full = f + [(-v if odd else v) for v in f]
        N = 2 * M
        out = mp.mpf(0)
        for k in range(M + 1):
            c = sum(full[j] * mp.cos(k * mp.pi * j / M) for j in range(N)) / N
            s = sum(full[j] * mp.sin(k * mp.pi * j / M) for j in range(N)) / N
            w = 1 if k in (0, M) else 2
            out += w * (c * mp.cos(k * th) + s * mp.sin(k * th))
        return out


def gates(zh, zl, oh, ol, h, hp, hm, hpm, th, K, M, Mp, s0, L):
    """S1 (layout), S2's comparison and S3; [(name, ok, detail)]. S3 evaluates at the exact angle g(s_j) (60 digits), as
    interp_dd does: at the f64 angle th[j] the field's slope alone moves the value by about 1e-16"""
    out = []
    n_ok = len(oh) == 4 * (K + 1) * Mp + 1 and bool(np.all(np.isfinite(oh)) and np.all(np.isfinite(ol)))
    d_ok = (oh[-1], ol[-1]) == (zh[-1], zl[-1])
    out.append(("S1", n_ok and d_ok, f"{len(oh)} unknowns (want {4 * (K + 1) * Mp + 1}), finite {n_ok}, Delta bit for bit {d_ok}"))
    pts = list(range(0, Mp, max(1, Mp // 8)))[:8]
    e_h = max(abs(chart_mp(h, th[j])[0] - hm[j]) for j in pts) / max(np.abs(h).max(), 1e-300)
    e_hp = max(abs(chart_mp(h, th[j])[1] - hpm[j]) for j in pts) / max(np.abs(hp).max(), 1e-300)
    out.append(("S2 values", e_h <= 1e-14 and e_hp <= 1e-14, f"chart_at against mpmath at {len(pts)} points: h {e_h:.1e}, "
                f"h' {e_hp:.1e} of their largest (bar 1e-14)"))
    par = tau_map.parities(K)
    blocks = [0, 2 + 4 * 0 + 3, len(par) - 1]   # centre p, the first node's c, horizon a
    worst = 0.0
    for b in blocks:
        fh, fl = zh[b * M:(b + 1) * M], zl[b * M:(b + 1) * M]
        big = float(np.abs(fh).max())
        for j in range(0, Mp, max(1, Mp // 4))[:4]:
            with mp.workdps(60):
                # hi + lo formed at 60 digits: at mpmath's default 15 the sum drops the lo word
                tj = tau_map.g_and_gp(mp.pi * j / Mp, mp.mpf(s0), mp.mpf(L))[0]
                v = field_mp(fh, fl, par[b] == "odd", tj)
                got = mp.mpf(float(oh[b * Mp + j])) + mp.mpf(float(ol[b * Mp + j]))
                worst = max(worst, float(abs(got - v)) / big)
    out.append(("S3", worst <= 1e-26, f"interp_dd against mpmath in blocks {blocks} at 4 points each: {worst:.1e} of the "
                f"block's largest (bar 1e-26)"))
    return out


def build(zh, zl, meta, Mp, s0, L, mutate):
    M, K = int(meta["M"]), len(meta["nodes"])
    th, gp = mapped_theta(Mp, s0, L)
    oh, ol = tau_map.interp_dd(zh, zl, M, Mp, K, None, (s0, L))
    if mutate == "delta":
        ol[-1] = 0.0
    th_chart = np.pi * np.arange(Mp) / Mp if mutate == "theta" else th
    hm, hpm = chart_at(meta["h"], th_chart)
    return oh, ol, hm, hpm, th, gp


def selftest(mutate):
    """planted: M 16, K 2 nodes; every block a trigonometric polynomial of its parity (harmonics <= 7), the chart
    h = 1e-3 cos 2t + 2e-4 sin 6t; mapped to M' 24 at L 0.5, s0 0.7 and compared with the closed forms"""
    M, Mp, K, s0, L = 16, 24, 2, 0.7, 0.5
    par = tau_map.parities(K)
    t = np.pi * np.arange(M) / M
    zh = np.zeros(4 * (K + 1) * M + 1)
    forms = []
    for b, p in enumerate(par):
        ks = (1, 3, 5, 7) if p == "odd" else (0, 2, 4, 6)
        a = [0.3 + 0.1 * b, 0.05, -0.02 * (b % 3), 0.004]
        ph = 0.1 * b
        forms.append((ks, a, ph))
        zh[b * M:(b + 1) * M] = sum(ai * np.cos(k * t + ph) for k, ai in zip(ks, a))
    zh[-1] = 3.25
    zl = np.zeros_like(zh)
    zl[-1] = 1e-17
    h = 1e-3 * np.cos(2 * t) + 2e-4 * np.sin(6 * t)
    meta = dict(M=M, nodes=[0.1, 0.5], h=list(h), hp=list(-2e-3 * np.sin(2 * t) + 1.2e-3 * np.cos(6 * t)))
    oh, ol, hm, hpm, th, gp = build(zh, zl, meta, Mp, s0, L, mutate)
    ok = True
    e_f = max(abs(float(oh[b * Mp + j]) + float(ol[b * Mp + j]) - sum(ai * np.cos(k * th[j] + ph) for k, ai in zip(ks, a)))
              for b, (ks, a, ph) in enumerate(forms) for j in range(Mp))
    e_c = max(np.abs(hm - (1e-3 * np.cos(2 * th) + 2e-4 * np.sin(6 * th))).max() / 1.2e-3,
              np.abs(hpm - (-2e-3 * np.sin(2 * th) + 1.2e-3 * np.cos(6 * th))).max() / 3.2e-3)
    for name, good, detail in [("fields", e_f <= 1e-14, f"planted fields at the mapped angles: {e_f:.1e} (bar 1e-14)"),
                               ("chart", e_c <= 1e-14, f"planted chart at the mapped angles: {e_c:.1e} (bar 1e-14)")]:
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    for name, good, detail in gates(zh, zl, oh, ol, np.array(meta["h"]), np.array(meta["hp"]), hm, hpm, th, K, M, Mp, s0, L):
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state", nargs="?")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--M", type=int)
    ap.add_argument("--L", type=float)
    ap.add_argument("--s0", type=float)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "theta", "delta"])
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest(a.mutate))
    if not (a.state and a.out and a.M and a.L and a.s0 is not None):
        ap.error("STATE OUT --M --L --s0 are needed")
    require_raw(a.out, allow=a.allow_unraw)
    from hpkernel.driver import load, save
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh, float), np.asarray(zl, float)
    if "h" not in meta or meta.get("map") is not None:
        sys.exit("STATE must be a designed-chart state on the uniform grid")
    M, K, Mp = int(meta["M"]), len(meta["nodes"]), a.M
    oh, ol, hm, hpm, th, gp = build(zh, zl, meta, Mp, a.s0, a.L, a.mutate)
    res = gates(zh, zl, oh, ol, np.array(meta["h"]), np.array(meta["hp"]), hm, hpm, th, K, M, Mp, a.s0, a.L)
    res[0] = (res[0][0], res[0][1] and meta.get("kfreeze") is None, res[0][2] + f", kfreeze {meta.get('kfreeze')}")
    # S2: the kernel's own check of the chart on the mapped solver
    s = tau_map.make_solver_mapped(meta["D"], Mp, a.s0, a.L, nodes=list(meta["nodes"]), kt=int(meta.get("kt", 36)),
                                   kc=int(meta.get("kc", 60)), ks=int(meta.get("ks", 100)), threads=a.threads)
    xa, xb = (float(v) for v in meta["valley"])
    try:
        z0 = [0.0] * Mp
        s.set_tilt(xa, xb, list(hm), z0, list(hpm), z0, 0, list(gp))
        res.insert(1, ("S2 kernel", True, "set_tilt accepts h and h' on the mapped grid"))
    except ValueError as e:
        res.insert(1, ("S2 kernel", False, str(e)))
    for name, good, detail in res:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    rev = subprocess.run(["git", "-C", HP, "rev-parse", "--short=9", "HEAD"], capture_output=True, text=True).stdout.strip()
    rec = dict(state=os.path.basename(a.state), sha256=sha(a.state), M_from=M, M=Mp, s0=a.s0, L=a.L, mutate=a.mutate,
               rev=rev, gates=[dict(name=n, ok=bool(g), detail=d) for n, g, d in res])
    base = os.path.splitext(a.out)[0]
    if not all(g for _, g, _ in res):
        with open(base + "_fail.json", "w") as f:
            json.dump(rec, f, indent=1)
        print("map_start FAILED: no state written")
        sys.exit(1)
    out = dict(meta, M=Mp, map=[a.s0, a.L], h=[float(v) for v in hm], hp=[float(v) for v in hpm],
               state=os.path.basename(a.out), map_start=dict((k, rec[k]) for k in ("state", "sha256", "M_from", "s0", "L", "rev")))
    save(a.out, oh, ol, out)
    with open(base + ".json", "w") as f:
        json.dump(rec, f, indent=1)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
