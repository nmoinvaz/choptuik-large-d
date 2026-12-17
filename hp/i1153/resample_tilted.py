#!/usr/bin/env python3
"""#1153: a converged state of a designed tilted chart (renode.py, march_rn.py, pilot.py: its meta holds valley, h and hp)
put on another number of collocation angles M, as a start for pilot.py at that M.

    python3 resample_tilted.py STATE.npz OUT.npz --M 384 [--method exact|numpy] [--truth auto|all|J,J,...] [--delta0 DEC]
                               [--mutate parity|delta|chart] [--allow_unraw]
    python3 resample_tilted.py --selftest [--mutate parity|delta|chart|numpy]

Every field block (centre, nodes, horizon) is resampled by hpkernel.driver.resample_z (method exact since #1179: the exact
trigonometric interpolation of the hi words, rounded once to f64, from integer arithmetic, the same bits on every platform;
the lo words are dropped). h and h' (period pi on the half grid theta_j = pi j / M, an even block in resample_z's terms) are
resampled the same way, so the chart is the same band-limited h(theta) on the new grid. Delta keeps its double-double value
(or --delta0, a decimal string). The plan (meta segs), nodes, valley, series orders and the rest of the meta are kept; meta M,
state and resample change. This is I1153-dh610/rn384/build_seed_rn.py of the raw-data repository with resample_z's exact
path for h and h' as well (that script took them by numpy's FFT) and gates in place of its asserts.

Gates (bars written before the first run; OUT.npz is written only when all pass, else OUT_fail.json, exit 1):
  R1  layout and kept parts: 4 (K + 1) M + 1 finite unknowns; Delta bit for bit the state's (or --delta0's split); the meta
      equal to the state's apart from M, h, hp, state and resample
  R2  chart: the state's h and h' have no content above the design's kmax (default 80) beyond 1e-12 of their largest
      harmonic; each new value is the correct rounding of the exact interpolation (resample_check.direct, mpmath: shares no
      code with resample_z) to 1/2 ulp; numpy's zero-padded FFT (build_seed_rn.py's method) agrees within 4e-15 max|h|; the
      way back to the state's M gives its h and h' within 8 ulp of max|h|
  R3  state: in the blocks of --truth (auto: the centre's two, the four of each node of the valley segment and the horizon's
      two; all: every block) each new value is the correct rounding of the exact interpolation to 1/2 ulp (judge's floor:
      values below 2^-80 of the block's largest are judged by size), as hp/resample_check.py judges
  R4  state, M up only: the way back to the state's M gives its hi words within 8 ulp of each block's largest |value|
Controls, each must exit 1: --method numpy (R2 and R3: numpy's sums are off by more than 1/2 ulp in places), --mutate parity
(the blocks' parities swapped, driver._RS_MUT 4: R3, R4), delta (Delta's lo word dropped: R1), chart (h and h' resampled as
odd blocks: R2). --selftest runs the gates on a planted state (M 16 -> 24 and 16 -> 12) and each control on it.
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
    """h and h' as the two even blocks of a K = 0 layout (parities odd, even, odd, even)"""
    z0 = np.zeros(M_old)
    zn = rs(np.concatenate([z0, h, z0, hp, [0.0]]), M_old, M_new, 0, method, mut)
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
    mut_state = 4 if mutate == "parity" else 0
    zh = np.asarray(zh, float)
    zn = rs(zh, M_old, M_new, K, method, mut_state)
    znl = np.zeros_like(zn)
    if delta0 is not None:
        d = Decimal(delta0)
        want = (float(d), float(d - Decimal(float(d))))
    else:
        want = (float(zh[-1]), float(zl[-1]))
    zn[-1], znl[-1] = want
    if mutate == "delta":
        znl[-1] = 0.0
    h, hp = np.asarray(meta["h"], float), np.asarray(meta["hp"], float)
    hn, hpn = chart_rs(h, hp, M_old, M_new, method, 4 if mutate == "chart" else 0)
    t_rs = time.time() - t0
    rec = dict(M_old=M_old, M_new=M_new, K=K, method=method, mutate=mutate or "none", truth=truth,
               delta0=delta0, valley_segment=b)
    gates = {}

    # R1
    ok_len = len(zn) == 4 * (K + 1) * M_new + 1 and bool(np.isfinite(zn).all()) and bool(np.isfinite(znl).all())
    ok_delta = (float(zn[-1]), float(znl[-1])) == want
    meta_new = dict(meta, M=M_new, h=[float(v) for v in hn], hp=[float(v) for v in hpn])
    same = all(meta_new[k] == meta[k] for k in meta if k not in KEPT_OUT)
    gates["R1"] = dict(ok=bool(ok_len and ok_delta and same), layout=bool(ok_len), delta=bool(ok_delta), meta=bool(same),
                       Delta=[float(zn[-1]), float(znl[-1])])

    # R2
    kmax = int((meta.get("design") or {}).get("kmax") or 80)
    tails = [band_tail(h, kmax), band_tail(hp, kmax)]
    tally = []
    bad_h = truth_bad(hn, h, M_old, M_new, False, "h", tally) + truth_bad(hpn, hp, M_old, M_new, False, "hp", tally)
    hmax = max(float(np.abs(h).max()), float(np.abs(hp).max()))
    dfft = max(float(np.abs(trig(h, M_new) - hn).max()), float(np.abs(trig(hp, M_new) - hpn).max()))
    hb, hpb = chart_rs(hn, hpn, M_new, M_old, "exact")
    trip_h = max(trip_ulps(hb, h), trip_ulps(hpb, hp))
    gates["R2"] = dict(ok=bool(max(tails) <= 1e-12 and bad_h == 0 and dfft <= 4e-15 * hmax and trip_h <= ULP_TRIP),
                       kmax=kmax, band_tail=max(tails), truth_bad=int(bad_h), truth_max_ulp=max(t["max_ulp"] for t in tally),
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
    rec.update(gates=gates, ok=all(g["ok"] for g in gates.values()), seconds=round(time.time() - t0, 1),
               resample_seconds=round(t_rs, 1))
    for k, g in gates.items():
        log(f"{k}: {'pass' if g['ok'] else 'FAIL'}: " + ", ".join(f"{a} {v}" for a, v in g.items() if a != "ok"))
    meta_new["resample"] = dict(M_old=M_old, method=method, mutate=mutate or "none", delta0=delta0)
    return zn, znl, meta_new, rec


def run(a):
    out = a.out
    require_raw(out, allow=a.allow_unraw)
    if not out.endswith(".npz"):
        raise SystemExit("OUT must end in .npz")
    d = np.load(a.state)
    zh, zl, meta = np.asarray(d["zh"]), np.asarray(d["zl"]), json.loads(str(d["meta"]))
    print(f"{a.state}: M {meta['M']} -> {a.M}, K {len(meta['nodes'])}, D {meta['D']}, method {a.method}, mutate "
          f"{a.mutate or 'none'}, truth {a.truth}", flush=True)
    zn, znl, meta_new, rec = build(zh, zl, meta, a.M, a.method, a.truth, a.delta0, a.mutate)
    meta_new["state"] = os.path.basename(out)
    meta_new["resample"]["source"] = os.path.basename(a.state)
    rec.update(source=os.path.abspath(a.state), source_sha256=sha(a.state), D=meta["D"],
               segs_steps=sum(len(g) - 1 for g in meta["segs"]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    if rec["ok"]:
        drv.save(out, zn, znl, meta_new)
        rec.update(out=os.path.abspath(out), out_sha256=sha(out))
        json.dump(rec, open(out[:-4] + ".json", "w"), indent=1)
        print(f"RESAMPLE yes {out} sha256 {rec['out_sha256'][:16]} ({rec['seconds']} s)")
        return 0
    json.dump(rec, open(out[:-4] + "_fail.json", "w"), indent=1)
    print(f"RESAMPLE no: {', '.join(k for k, g in rec['gates'].items() if not g['ok'])} failed; nothing written but "
          f"{out[:-4]}_fail.json")
    return 1


def planted(M, K=3):
    """a planted designed-chart state: smooth blocks of both parities (a few harmonics), h band-limited to |q| <= 3"""
    rng = np.random.default_rng(5)
    th = np.pi * np.arange(M) / M
    par = parities(K)
    blocks = []
    for p in par:
        ks = (1, 3, 5) if p == "odd" else (0, 2, 4)
        a = rng.standard_normal(3) * 10.0 ** rng.uniform(-2, 1, 3)
        blocks.append(sum(c * np.cos(k * th + 0.3 * k) for c, k in zip(a, ks)))
    zh = np.concatenate(blocks + [[2.0695591669015242]])
    zl = np.zeros_like(zh)
    zl[-1] = 1.568178220741153e-16
    h = 1.4e-3 * np.cos(2 * (th - 1.1)) + 2e-4 * np.cos(6 * (th - 0.4))
    hp = -2.8e-3 * np.sin(2 * (th - 1.1)) - 1.2e-3 * np.sin(6 * (th - 0.4))
    nodes = [0.0025, 0.005, 0.02, 0.5][:K]
    meta = dict(D=3.0103125, M=M, nodes=nodes, valley=[0.005, 0.02], h=[float(v) for v in h], hp=[float(v) for v in hp],
                segs=[[0.0025, 0.004, 0.005], [0.005, 0.01, 0.02]][:K - 1], kt=36, kc=100, ks=250, kfreeze=None,
                match_node=None, design=dict(kmax=3, eps0=5e-4))
    return zh, zl, meta


def selftest(mutate):
    """the gates on the planted state, up (16 -> 24) and down (16 -> 12): all pass unmutated; a control must fail one"""
    zh, zl, meta = planted(16)
    method = "numpy" if mutate == "numpy" else "exact"
    mu = "" if mutate == "numpy" else mutate
    oks = []
    for M_new in (24, 12):
        zn, znl, mn, rec = build(zh, zl, meta, M_new, method, "all", None, mu, log=lambda s: print("  " + s))
        oks.append(rec["ok"])
        print(f"planted 16 -> {M_new}: {'pass' if rec['ok'] else 'FAIL'}")
    # the file path through run(): a temp folder, allowed
    with tempfile.TemporaryDirectory() as t:
        src = os.path.join(t, "src.npz")
        drv.save(src, zh, zl, meta)
        args = argparse.Namespace(state=src, out=os.path.join(t, "out.npz"), M=24, method=method, truth="auto",
                                  delta0="2.0695591713740210514011875230281032309104344640568", mutate=mu, allow_unraw=True)
        rc = run(args)
        if rc == 0:
            z2 = np.load(os.path.join(t, "out.npz"))
            m2 = json.loads(str(z2["meta"]))
            d = Decimal(float(z2["zh"][-1])) + Decimal(float(z2["zl"][-1]))
            oks.append(abs(d - Decimal(args.delta0)) < Decimal("1e-31") and m2["M"] == 24 and len(m2["h"]) == 24
                       and m2["segs"] == meta["segs"])
        else:
            oks.append(False)
    ok = all(oks)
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
    ap.add_argument("--mutate", default="", choices=("", "parity", "delta", "chart", "numpy"))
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
