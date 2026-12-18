#!/usr/bin/env python3
"""#1302: a converged state of a designed tilted chart given a new chart, smooth enough for tau_map.py's stretched grid.

    python3 i1302/rechart.py STATE.npz OUT.npz [--taper 10] [--kmax 80] [--eps0 E] [--grids 1.94:0.42:256,1.94:0.42:320]
                             [--threads 4] [--mutate sign|notaper] [--allow_unraw]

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


def hp_error(h, th, gp):
    """the kernel's measure of a chart on a grid (model::tilt_hp_mismatch): max |h's spectral derivative / g' - h'| over
    max|h'|, with h and h' from chart_at at the grid's angles"""
    hm, hpm = chart_at(h, th)
    Mp = len(th)
    k = np.fft.rfftfreq(Mp, 1.0 / Mp)
    dhs = np.fft.irfft(np.fft.rfft(hm) * (2j * k) * (k < Mp / 2), n=Mp)
    return float(np.abs(dhs / gp - hpm).max() / np.abs(hpm).max()), hm, hpm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--taper", type=float, default=10.0)
    ap.add_argument("--kmax", type=int, default=80)
    ap.add_argument("--eps0", type=float, default=None, help="default: the state's design eps0")
    ap.add_argument("--grids", default="1.94:0.42:256,1.94:0.42:320")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="", choices=["", "sign", "notaper"])
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    require_raw(a.out, allow=a.allow_unraw)
    from hpkernel.driver import load, save
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh, float), np.asarray(zl, float)
    if "h" not in meta or meta.get("map") is not None:
        sys.exit("STATE must be a designed-chart state on the uniform grid")
    M = int(meta["M"])
    eps0 = a.eps0 if a.eps0 is not None else float(meta["design"]["eps0"])
    taper = 0.0 if a.mutate == "notaper" else a.taper
    t0 = time.time()
    ch0 = pilot.Chart(zh, zl, meta, a.threads, 0.0, 0.0, 0, 1e-30, 0.05, [list(g) for g in meta["segs"]], None, print)
    xi, X, C = renode.columns(ch0, zh, zl, [ch0.b])
    omega = 2 * np.pi / float(zh[-1] + zl[-1])
    prof = renode.Profile(xi, X, C, ch0.xa, ch0.xb, omega)
    old = prof.evaluate(ch0.h, ch0.hp)
    h, hp, f, ev = prof.designed(eps0, a.kmax, taper=taper)
    if a.mutate == "sign":
        h, hp = -h, -hp
        ev = prof.evaluate(h, hp)
    print(f"profile over [{ch0.xa}, {ch0.xb}]: {len(xi)} points ({time.time() - t0:.0f} s)")
    print(f"old chart: model margin {old['margin']:.4e} ({old['margin'] / eps0:.2f} eps0), min x_xi {old['min_xxi']:.3f}, "
          f"max|h| {old['h_max']:.3e}")
    print(f"new chart (kmax {a.kmax}, taper {taper:g}): raise f {f:.3e}, model margin {ev['margin']:.4e} "
          f"({ev['margin'] / eps0:.2f} eps0), min(c - x) {ev['gap']:.4e}, min x_xi {ev['min_xxi']:.3f}, max|h| {ev['h_max']:.3e}, "
          f"omega max|h'| {ev['omega_hp_peak']:.3e}")
    res = [("R1", ev["margin"] >= 0.8 * eps0 and ev["min_xxi"] >= 0.2,
            f"model margin {ev['margin']:.4e} (bar {0.8 * eps0:.4e}), min x_xi {ev['min_xxi']:.3f} (bar 0.2)")]
    # R2: the kernel's own check, uniform grid first
    grids = [None] + [tuple(float(v) for v in g.split(":")) for g in a.grids.split(",") if g]
    table = []
    ok2, why = True, []
    for g in grids:
        if g is None:
            th, gp, Mp, s = np.pi * np.arange(M) / M, np.ones(M), M, ch0.s
            name = f"uniform {M}"
        else:
            s0, L, Mp = g[0], g[1], int(g[2])
            th, gp = mapped_theta(Mp, s0, L)
            s = tau_map.make_solver_mapped(meta["D"], Mp, s0, L, nodes=list(meta["nodes"]), kt=int(meta.get("kt", 36)),
                                           kc=int(meta.get("kc", 60)), ks=int(meta.get("ks", 100)), threads=a.threads)
            name = f"arctan s0 {s0:g} L {L:g} M' {Mp}"
        e_new, hm, hpm = hp_error(h, th, gp)
        e_old = hp_error(ch0.h, th, gp)[0]
        z0 = [0.0] * Mp
        try:
            if g is None:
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
    main()
