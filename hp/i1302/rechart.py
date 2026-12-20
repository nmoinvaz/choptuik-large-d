#!/usr/bin/env python3
"""#1302: a converged state of a designed tilted chart given a new chart, smooth enough for tau_map.py's stretched grid.

    python3 i1302/rechart.py STATE.npz OUT.npz [--taper 10] [--kmax 80] [--eps0 E] [--grids 1.94:0.42:256,1.94:0.42:320]
                             [--threads 4] [--mutate sign|notaper|nogp] [--allow_unraw]
    python3 i1302/rechart.py STATE.npz - --identity [--mutate mapL]

The walk's charts (i1153/renode.py, march_rn.py) keep harmonics up to kmax 80 of h' and cut there. Such a chart is sharp
where the valley's c - x is near zero, and on a grid stretched around the centre's pulse those angles get fewer points,
so h' is no longer h's derivative there to the kernel's bar (set_tilt, 1e-10). The design is renode.Profile.designed on
the state's own profile (its march over the tilted segment in its own chart, as march_rn.py), with the harmonics
weighted by exp(-(q / taper)^2) (renode.lowpass). The unknowns are kept bit for bit: a node state does not depend on h,
and pilot.py replans the tilted segment of a fresh run. Meta h, hp, design and state change.

Gates (bars written before the first run; OUT.npz is written only when all pass, else OUT_fail.json, exit 1):
  R1  the model margin of the new chart on the profile is at least 0.8 eps0, and min x_xi at least 0.2 (march_rn's B1)
  R2  the kernel's set_tilt accepts the new chart on the uniform grid and on each --grids s0:L:M' (map_start.chart_at's
      values at the mapped angles, with g')
  R3  the unknowns are the state's, bit for bit
Controls, each must exit 1: --mutate sign (the new chart's -h: R1), notaper (taper 0, the walk's kind of design: R2 on
the first grid). The JSON record holds the old chart's model numbers beside the new one's and the h' error of both on
every grid.

A state on a stretched grid (meta map = [s0, L], #1302 stage 4) gets its new chart on its own grid: the profile's columns
are at the grid's angles theta_j = g(s_j), the design is band-limited in s (renode.Profile with g'), and h, h' are
stored at the grid points, as the walk's states hold them. R2 then checks the state's own grid and each --grids M' on
the same map (default: M' 256 and 384), with the chart resampled in s there (resample_tilted.chart_rs). Its control
--mutate nogp designs as if the samples were uniform in theta (h' is then dh/ds) and must fail R2 on the own grid.
--identity is the stretched path's planted check: a uniform designed state is designed twice, as it is and with meta map
[1.94, 1] (the identity map, g' = 1), and the two charts, their raise f and model numbers must be equal bit for bit;
--mutate mapL (L = 1 - 2^-40) must exit 1.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, os.path.join(HP, "i1153"))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import pilot  # noqa: E402
import renode  # noqa: E402
import tau_map  # noqa: E402
from map_start import chart_at, mapped_theta  # noqa: E402
from resample_tilted import chart_rs  # noqa: E402


def hp_error_at(hm, hpm, gp):
    """the kernel's measure of a chart on a grid (model::tilt_hp_mismatch): max |h's spectral derivative / g' - h'| over
    max|h'|, with h and h' at the grid points"""
    Mp = len(hm)
    k = np.fft.rfftfreq(Mp, 1.0 / Mp)
    dhs = np.fft.irfft(np.fft.rfft(hm) * (2j * k) * (k < Mp / 2), n=Mp)
    return float(np.abs(dhs / gp - hpm).max() / np.abs(hpm).max())


def hp_error(h, th, gp):
    """hp_error_at with h and h' from chart_at at the grid's angles"""
    hm, hpm = chart_at(h, th)
    return hp_error_at(hm, hpm, gp), hm, hpm


def design(zh, zl, meta, eps0, kmax, taper, threads, nogp=False):
    """the state's chart and profile, the old chart's model numbers, and the new chart (h, h', raise f, model numbers)"""
    ch0 = pilot.Chart(zh, zl, meta, threads, 0.0, 0.0, 0, 1e-30, 0.05, [list(g) for g in meta["segs"]], None, print)
    xi, X, C = renode.columns(ch0, zh, zl, [ch0.b])
    omega = 2 * np.pi / float(zh[-1] + zl[-1])
    gp = None if ch0.gp is None or nogp else ch0.gp
    prof = renode.Profile(xi, X, C, ch0.xa, ch0.xb, omega, gp=gp)
    old = prof.evaluate(ch0.h, ch0.hp)
    h, hp, f, ev = prof.designed(eps0, kmax, taper=taper)
    return ch0, prof, old, h, hp, f, ev, len(xi)


def identity(a, zh, zl, meta):
    """--identity: the stretched path on the identity map gives the uniform design bit for bit"""
    if meta.get("map") is not None:
        sys.exit("--identity needs a designed-chart state on the uniform grid")
    eps0 = a.eps0 if a.eps0 is not None else float(meta["design"]["eps0"])
    L = 1.0 - 2.0 ** -40 if a.mutate == "mapL" else 1.0
    got = []
    for m in (meta, dict(meta, map=[1.94, L], map_planned=True)):
        _, _, old, h, hp, f, ev, n = design(zh, zl, m, eps0, a.kmax, a.taper, a.threads)
        got.append((h, hp, f, ev, old))
        print(f"map {m.get('map')}: {n} profile points, raise f {f:.6e}, model margin {ev['margin']:.10e}")
    (h1, hp1, f1, ev1, o1), (h2, hp2, f2, ev2, o2) = got
    same = bool(np.array_equal(h1, h2) and np.array_equal(hp1, hp2) and f1 == f2 and ev1 == ev2 and o1 == o2)
    print(f"{'ok  ' if same else 'FAIL'} map [1.94, {L!r}] against the uniform grid: chart, raise and model numbers bit for "
          f"bit {same} (max|dh| {float(np.abs(h1 - h2).max()):.1e})")
    print("identity", "passed" if same else "FAILED", f"(mutate {a.mutate or 'none'})")
    return 0 if same else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--taper", type=float, default=10.0)
    ap.add_argument("--kmax", type=int, default=80)
    ap.add_argument("--eps0", type=float, default=None, help="default: the state's design eps0")
    ap.add_argument("--grids", default=None, help="default 1.94:0.42:256,1.94:0.42:320; stretched: the map at 256, 384")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "sign", "notaper", "nogp", "mapL"])
    ap.add_argument("--identity", action="store_true")
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    from hpkernel.driver import load, save
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh, float), np.asarray(zl, float)
    if "h" not in meta:
        sys.exit("STATE must be a designed-chart state")
    if a.identity:
        return identity(a, zh, zl, meta)
    if a.mutate == "mapL":
        sys.exit("--mutate mapL is --identity's control")
    require_raw(a.out, allow=a.allow_unraw)
    M = int(meta["M"])
    grid = meta.get("map")
    if a.mutate == "nogp" and grid is None:
        sys.exit("--mutate nogp is a control of a stretched state")
    if a.grids is None:
        a.grids = "1.94:0.42:256,1.94:0.42:320" if grid is None else f"{grid[0]}:{grid[1]}:256,{grid[0]}:{grid[1]}:384"
    eps0 = a.eps0 if a.eps0 is not None else float(meta["design"]["eps0"])
    taper = 0.0 if a.mutate == "notaper" else a.taper
    t0 = time.time()
    ch0, prof, old, h, hp, f, ev, npts = design(zh, zl, meta, eps0, a.kmax, taper, a.threads, nogp=a.mutate == "nogp")
    if a.mutate == "sign":
        h, hp = -h, -hp
        ev = prof.evaluate(h, hp)
    print(f"profile over [{ch0.xa}, {ch0.xb}]: {npts} points ({time.time() - t0:.0f} s)"
          + ("" if grid is None else f", on the state's grid arctan s0 {grid[0]:g} L {grid[1]:g} M' {M}"))
    print(f"old chart: model margin {old['margin']:.4e} ({old['margin'] / eps0:.2f} eps0), min x_xi {old['min_xxi']:.3f}, "
          f"max|h| {old['h_max']:.3e}")
    print(f"new chart (kmax {a.kmax}, taper {taper:g}): raise f {f:.3e}, model margin {ev['margin']:.4e} "
          f"({ev['margin'] / eps0:.2f} eps0), min(c - x) {ev['gap']:.4e}, min x_xi {ev['min_xxi']:.3f}, max|h| {ev['h_max']:.3e}, "
          f"omega max|h'| {ev['omega_hp_peak']:.3e}")
    res = [("R1", ev["margin"] >= 0.8 * eps0 and ev["min_xxi"] >= 0.2,
            f"model margin {ev['margin']:.4e} (bar {0.8 * eps0:.4e}), min x_xi {ev['min_xxi']:.3f} (bar 0.2)")]
    # R2: the kernel's own check, uniform grid first
    grids = [None] + [tuple(float(v) for v in g.split(":")) for g in a.grids.split(",") if g]
    if grid is not None and any(g[:2] != (float(grid[0]), float(grid[1])) for g in grids[1:]):
        sys.exit(f"--grids of a stretched state must be on its map {grid}")
    table = []
    ok2, why = True, []
    for g in grids:
        if g is None and grid is None:
            th, gp, Mp, s = np.pi * np.arange(M) / M, np.ones(M), M, ch0.s
            name = f"uniform {M}"
        elif g is None:
            gp, Mp, s = np.asarray(ch0.gp), M, ch0.s
            name = f"own: arctan s0 {grid[0]:g} L {grid[1]:g} M' {M}"
        else:
            s0, L, Mp = g[0], g[1], int(g[2])
            th, gp = mapped_theta(Mp, s0, L)
            s = tau_map.make_solver_mapped(meta["D"], Mp, s0, L, nodes=list(meta["nodes"]), kt=int(meta.get("kt", 36)),
                                           kc=int(meta.get("kc", 60)), ks=int(meta.get("ks", 100)), threads=a.threads)
            name = f"arctan s0 {s0:g} L {L:g} M' {Mp}"
        if grid is None:
            e_new, hm, hpm = hp_error(h, th, gp)
            e_old = hp_error(ch0.h, th, gp)[0]
        else:
            hm, hpm = (h, hp) if Mp == M else chart_rs(h, hp, M, Mp, "exact")
            e_new = hp_error_at(hm, hpm, gp)
            e_old = hp_error_at(*((ch0.h, ch0.hp) if Mp == M else chart_rs(ch0.h, ch0.hp, M, Mp, "exact")), gp)
        z0 = [0.0] * Mp
        try:
            if g is None and grid is None:
                s.set_tilt(ch0.xa, ch0.xb, list(hm), z0, list(hpm), z0, 0)
            else:
                s.set_tilt(ch0.xa, ch0.xb, list(hm), z0, list(hpm), z0, 0, list(gp))
            took = True
        except ValueError as e:
            took, ok2 = False, False
            why.append(f"{name}: {e}")
        table.append(dict(grid=name, hp_error_new=e_new, hp_error_old=e_old, kernel_accepts=took))
        print(f"  {name}: h' error new {e_new:.1e}, old {e_old:.1e}; kernel {'accepts' if took else 'refuses'}")
    res.append(("R2", ok2, "set_tilt accepts the new chart on every grid" if ok2 else "; ".join(why)))
    for name, good, detail in res:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    rev = subprocess.run(["git", "-C", HP, "rev-parse", "--short=9", "HEAD"], capture_output=True, text=True).stdout.strip()
    rec = dict(state=os.path.basename(a.state), eps0=eps0, kmax=a.kmax, taper=taper, f=f, mutate=a.mutate, rev=rev,
               old_model=old, new_model=ev, grids=table, gates=[dict(name=n, ok=bool(g), detail=d) for n, g, d in res])
    base = os.path.splitext(a.out)[0]
    if not all(g for _, g, _ in res):
        with open(base + "_fail.json", "w") as fh:
            json.dump(rec, fh, indent=1)
        print("rechart FAILED: no state written")
        sys.exit(1)
    out = dict(meta, h=[float(v) for v in h], hp=[float(v) for v in hp], state=os.path.basename(a.out),
               design=dict(eps0=eps0, f=f, kmax=a.kmax, taper=taper, model=ev, source=[os.path.basename(a.state)],
                           plan="rechart", previous=meta.get("design")))
    save(a.out, zh, zl, out)
    zh2, zl2, _ = load(a.out)
    r3 = bool(np.array_equal(np.asarray(zh2), zh) and np.array_equal(np.asarray(zl2), zl))
    print(f"{'ok  ' if r3 else 'FAIL'} R3: the written state's unknowns are the input's, bit for bit {r3}")
    rec["gates"].append(dict(name="R3", ok=r3, detail=f"bit for bit {r3}"))
    if not r3:
        os.replace(a.out, base + "_fail.npz")
        with open(base + "_fail.json", "w") as fh:
            json.dump(rec, fh, indent=1)
        sys.exit(1)
    with open(base + ".json", "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    sys.exit(main())
