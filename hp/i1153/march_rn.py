#!/usr/bin/env python3
"""#1153: step down in D at one M on the re-noded chart, h designed again at each D (the M 320 re-node track).

    python3 march_rn.py OUT Z1.npz Z2.npz Z3.npz D [D ...] [--threads 10] [--tag mq] [--eps0 5e-4] [--kmax 80]
                        [--feeder_tol 1e-12] [--k3 1.2e6] [--margin_min 3e-4] [--refs DIR] [--dry] [--allow_unraw]
    python3 march_rn.py --build OUT Z1.npz Z2.npz Z3.npz D [--tag mq] [--mutate sign|zero] ...
    python3 march_rn.py --build OUT Z1.npz - - D1 --at_z1 [--keep_chart [--chart_from C.npz]] [--mutate sign|zero|keep] ...

OUT is a task folder of the raw-data repository. Z1 is a converged state of the re-noded chart (renode.py, pilot.py: its meta
holds valley, h, hp), the nearest D first; Z2 and Z3 are converged states of the same M at other D's, in the re-noded layout or
in the layout of the node x = 0.01 (that node's block is then dropped, as renode.py does: a node state does not depend on the
chart). Each D of the ladder, in order:

- the predicted state: the parabola through Z1, Z2, Z3 (pilot.start_state), Delta0 from the M 512 series (series_at.py, whose
  control must pass), or with --delta0 quad the parabola's own; its start |F| is predicted as K3 |(D - D1)(D - D2)(D - D3)|
  and written to OUT/<tag>_predictions.csv before the solve, with the measured one beside it afterwards;
- the build (--build, its own process): the predicted state marched along the merged segment in Z1's chart gives c(x, theta);
  h is designed on it (renode.Profile.designed, eps0 --eps0), the segment is planned on the new chart at the predicted state,
  and the state is written as OUT/<tag>s_D<D>_M<M>.npz with the new h, h' and plan. Checks, bars written before the first run: the
  model's margin is at least 0.8 eps0 and its min x_xi at least 0.2; the kernel's margin on the new chart is at least 0.7 eps0 and
  within 0.1 eps0 of the model's. --mutate sign designs with -h and --mutate zero with h = 0: each must fail the first check (exit 1)
  before any kernel call on the new chart. A plan that is not finite or has under half or over twice the steps of Z1's is
  replaced by Z1's plan (logged). --keep_chart writes the state with Z1's own h, h' and plan, not designed again (the check
  KEEP: bit for bit Z1's), and B1 and B2 then test Z1's chart at the predicted state; --mutate sign and zero flip or zero Z1's
  h there and must still fail B1, and --mutate keep moves Z1's h by one ulp and must fail KEEP. --at_z1 builds at Z1's own
  D from Z1 itself, with no prediction (Z2 and Z3 given as -, no --z4; Delta0 is Z1's): a converged state put on another
  chart, whose node unknowns do not depend on h. --chart_from C.npz, with --keep_chart, takes the kept h, h' and plan from C
  (a designed-chart state of Z1's M, nodes, valley and series orders) instead of Z1, and KEEP compares with C's;
- the solve: pilot.py on that file under the M 320 track's stop rules (--start_max 0.4, at most 3 calls to |F| < 1e-3, each
  cutting |F| by 2x, the floor_cut rule), --tol --feeder_tol (1e-12) on every D but the last, the last to 1e-28 and replanned once
  (tag <tag>r);
- the check of the converged state: its margin (the last row's) is at least --margin_min and, for the last D, its own plan is
  not longer than the steps used. The chain stops at the first D that fails (OUT/march_stopped.txt) and is restarted by the same
  command: a finished D is skipped, a built start file is kept and an interrupted solve resumes from its checkpoint.
--dry prints the commands and runs nothing.
"""
import argparse
import csv
import json
import os
import subprocess
import sys
import time
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

import lowD_dd  # noqa: E402
from hpkernel.driver import dd_axpy, load, save  # noqa: E402
from near_null import layout  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

import chain_q  # noqa: E402
import pilot  # noqa: E402
import renode  # noqa: E402


def log(msg):
    print(f"{time.strftime('%H:%M:%S', time.gmtime())} UTC {msg}", flush=True)


def in_layout(z, nodes):
    """the state z = (zh, zl, meta) in the layout of `nodes`: the node x = 0.01's block dropped when z has it"""
    zh, zl, meta = z
    if list(meta["nodes"]) == nodes:
        return zh, zl, meta
    if sorted(meta["nodes"]) == sorted(nodes + [renode.OLD[0]]):
        return renode.delete_node(zh, zl, meta, renode.OLD[0])[:3]
    raise SystemExit(f"nodes {meta['nodes']} are not those of Z1 {nodes} nor those with {renode.OLD[0]} added")


def p_hi(x, parity, kc):
    """the harmonics |k| >= kc of a block on the half grid theta_j = pi j / M (even blocks: FFT index n is k = 2n; odd blocks:
    FFT of x e^(-i theta) has k = 2n + 1)"""
    n = np.fft.fftfreq(len(x)) * len(x)
    ph = np.exp(-1j * np.pi * np.arange(len(x)) / len(x)) if parity else 1.0
    keep = np.abs(2 * n + parity) >= kc
    return np.real(np.fft.ifft(np.fft.fft(x * ph) * keep) * (np.conj(ph) if parity else 1.0))


def hold_high(zh, zl, z1h, z1l, M, K, kc, names=("m_h", "a_h")):
    """z with the harmonics |k| >= kc of the blocks `names` taken from Z1: they are noise-like in D, so the parabola's weights
    amplify them by sqrt(19). The difference is formed in double-double; every other unknown is untouched"""
    dh, dl = (np.asarray(v) for v in dd_axpy(-1.0, zh, zl, z1h, z1l))
    d = dh + dl
    corr = np.zeros_like(d)
    for name, start, parity in layout(M, K):
        if name in names:
            corr[start:start + M] = p_hi(d[start:start + M], parity, kc)
    return tuple(np.asarray(v) for v in dd_axpy(1.0, corr, np.zeros_like(corr), zh, zl)), corr


def fm0(f):
    return "-" if f is None else format(f, ".3e")


def build(a):
    """the start state of one D: predicted, planned on a chart designed on its own march (see the module docstring)"""
    require_raw(os.path.join(a.out, "x"), allow=a.allow_unraw)
    os.makedirs(a.out, exist_ok=True)
    zs = [load(p) for p in a.states]
    if "h" not in zs[0][2]:
        raise SystemExit("Z1 is not a state of a designed chart (its meta has no h)")
    nodes = list(zs[0][2]["nodes"])
    prev = [in_layout(z, nodes) for z in zs[1:]]
    prev3 = in_layout(load(a.z4), nodes) if a.z4 else None  # the cubic through four states
    D = float(a.D[0])
    M = int(zs[0][2]["M"])
    src = load(a.chart_from) if a.chart_from else None  # the kept chart's source (--chart_from), else Z1
    if src is not None:
        sm, zm = src[2], zs[0][2]
        if ("h" not in sm or int(sm["M"]) != M or list(sm["nodes"]) != nodes or list(sm["valley"]) != list(zm["valley"])
                or any(sm.get(k) != zm.get(k) for k in ("kt", "kc", "ks", "kfreeze", "match_node"))):
            raise SystemExit("--chart_from is not a designed-chart state of Z1's M, nodes, valley and series orders")
    if a.at_z1 and D != float(zs[0][2]["D"]):
        raise SystemExit(f"--at_z1: D {a.D[0]} is not Z1's D {zs[0][2]['D']!r}")
    base = f"{a.tag}s{'_' + a.mutate if a.mutate else ''}_D{lowD_dd.dname(D)}_M{M}"
    logf = open(os.path.join(a.out, base + ".log"), "a")

    def say(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0 = time.time()
    fails = []

    def check(name, ok, msg):
        say(f"{name}: {'pass' if ok else 'FAIL'}: {msg}")
        if not ok:
            fails.append(name)

    series = subprocess.run([sys.executable, "-I", os.path.join(HERE, "series_at.py"), os.path.join(a.refs, chain_q.SERIES),
                             os.path.join(a.refs, chain_q.PRED), a.D[0]], capture_output=True, text=True)
    if series.returncode:
        raise SystemExit(f"series_at control failed at D {a.D[0]}:\n{series.stdout}{series.stderr}")
    Delta0 = next(ln.split()[5] for ln in series.stdout.splitlines() if ln.startswith("D "))
    if a.at_z1:  # Z1 itself, its unknowns and Delta untouched
        zh, zl, meta, segs_t, _ = pilot.start_state(*zs[0])
        say(f"{base}: the start is Z1 itself at its own D (--at_z1), Delta {zh[-1] + zl[-1]!r}, the series' {Delta0}")
        Delta0 = str(Decimal(zh[-1]) + Decimal(zl[-1]))
    else:
        zh, zl, meta, segs_t, _ = pilot.start_state(*zs[0], D, Delta0 if a.delta0 == "series" else None, prev[0], prev[1],
                                                    prev3)
    if a.delta0 == "quad" and not a.at_z1:  # the parabola's own Delta, the series' logged beside it
        say(f"{base}: the parabola's Delta0 {zh[-1] + zl[-1]!r}, the series' {Delta0}")
        Delta0 = str(Decimal(zh[-1]) + Decimal(zl[-1]))
    how = "z1" if a.at_z1 else a.delta0
    say(f"{base}: D {a.D[0]}, Delta0 {Delta0} ({how}), from {[os.path.basename(p) for p in a.states]}, eps0 {a.eps0:g}, "
        f"kmax {a.kmax}, mutate {a.mutate or 'none'}, rev {pilot.git_rev()}"
        + (f", chart from {os.path.basename(a.chart_from)}" if src is not None else ""))
    hold = None
    if a.hold_k:  # --hold_k 0 is the plain parabola
        K = len(nodes)
        plain = (zh.copy(), zl.copy())
        (zh, zl), corr = hold_high(zh, zl, zs[0][0], zs[0][1], M, K, a.hold_k)
        zh, zl = np.asarray(zh), np.asarray(zl)
        changed = np.flatnonzero((zh != plain[0]) | (zl != plain[1]))
        allowed = {i for n, s0, _ in layout(M, K) if n in ("m_h", "a_h") for i in range(s0, s0 + M)}
        check("HOLD", (zh[-1], zl[-1]) == (plain[0][-1], plain[1][-1]) and set(changed) <= allowed,
              f"Delta0 bit for bit the plain parabola's {Decimal(plain[0][-1]) + Decimal(plain[1][-1])}; {len(changed)} unknowns "
              f"changed, all in m_h and a_h; max change {np.abs(corr).max():.3e}")
        hold = dict(k=a.hold_k, blocks=["m_h", "a_h"], max_change=float(np.abs(corr).max()))
    quad = meta.pop("quad", None)  # None only with --at_z1, which predicts nothing
    meta.pop("secant", None)
    ch0 = pilot.Chart(zh, zl, meta, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, segs_t, None, say)
    b, xa, xb = ch0.b, ch0.xa, ch0.xb
    t1 = time.time()
    xi, X, C = renode.columns(ch0, zh, zl, [b])
    say(f"the predicted state marched in Z1's chart over [{xa}, {xb}]: {len(xi)} plan points ({time.time() - t1:.0f} s)")
    omega = 2 * np.pi / float(zh[-1] + zl[-1])
    prof = renode.Profile(xi, X, C, xa, xb, omega)
    old = prof.evaluate(ch0.h, ch0.hp)
    if a.keep_chart and src is not None:  # C's h, h' and plan: the start goes onto C's chart
        h, hp, f = np.asarray(src[2]["h"], dtype=float), np.asarray(src[2]["hp"], dtype=float), None
        ev = prof.evaluate(h, hp)
    elif a.keep_chart:  # Z1's h, h' and plan, so the start stays on the chart of the states it came from
        h, hp, f, ev = np.asarray(ch0.h, dtype=float), np.asarray(ch0.hp, dtype=float), None, old
    else:
        h, hp, f, ev = prof.designed(a.eps0, a.kmax)
    say(f"Z1's chart on the predicted state: model margin {old['margin']:.4e}, min(c - x) {old['gap']:.4e}, min x_xi "
        f"{old['min_xxi']:.3f}")
    kept = "C" if src is not None else "Z1"
    if a.mutate == "sign":
        h, hp = -h, -hp
    elif a.mutate == "zero":
        h, hp = 0 * h, 0 * hp
    if a.mutate:
        ev = prof.evaluate(h, hp)
    say(f"{kept if a.keep_chart else 'design'} eps0 {a.eps0:g}: raise f {fm0(f)}, model margin {ev['margin']:.4e} ({ev['margin'] / a.eps0:.2f} eps0) at xi "
        f"{ev['margin_xi']:.5f} theta index {ev['margin_theta_index']}, min(c - x) {ev['gap']:.4e}, min x_xi {ev['min_xxi']:.3f}, "
        f"max|h| {ev['h_max']:.3e}, omega max|h'| {ev['omega_hp_peak']:.3e}")
    check("B1", ev["margin"] >= 0.8 * a.eps0 and ev["min_xxi"] >= 0.2,
          f"model margin {ev['margin']:.4e} (bar {0.8 * a.eps0:.4e}), min x_xi {ev['min_xxi']:.3f} (bar 0.2)")
    if fails:
        return 1
    meta2 = dict(meta, h=[float(v) for v in h], hp=[float(v) for v in hp])
    for k in ("Fs", "it", "start", "state", "prev", "prev2", "design"):  # Z1's solve, not this state's
        meta2.pop(k, None)
    n_old = len(ch0.segs[b]) - 1
    plan = "predicted state"
    t1 = time.time()
    if a.keep_chart and a.mutate == "keep":  # the control of KEEP: one ulp off in the kept h
        meta2["h"][0] = float(np.nextafter(meta2["h"][0], np.inf))
    if a.keep_chart:
        segs_k = src[2]["segs"] if src is not None else ch0.segs
        ch = pilot.Chart(zh, zl, meta2, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, [list(g) for g in segs_k], None, say)
        plan = f"{kept} (kept)"
        z1m = src[2] if src is not None else zs[0][2]  # the kept chart's own meta, as stored
        check("KEEP", [float(v) for v in meta2["h"]] == [float(v) for v in z1m["h"]]
              and [float(v) for v in meta2["hp"]] == [float(v) for v in z1m["hp"]]
              and [[float(v) for v in g] for g in ch.segs] == [[float(v) for v in g] for g in z1m["segs"]],
              f"h, h' and the plan bit for bit {kept}'s stored ones")
    try:
        if a.keep_chart:
            raise StopIteration
        ch = pilot.Chart(zh, zl, meta2, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, None, None, say)
        steps = len(ch.segs[b]) - 1
        ok = 0.5 * n_old <= steps <= 2 * n_old and np.isfinite(ch.F(zh, zl))
    except StopIteration:
        ok = True
    except Exception as e:  # a plan from a state off the solution can fail to return
        say(f"the plan at the predicted state raised {type(e).__name__}: {e}")
        ok = False
    if not ok:
        say(f"the plan at the predicted state is not usable (Z1's has {n_old} steps): Z1's plan is reused")
        ch = pilot.Chart(zh, zl, meta2, a.threads, 0.0, 0.0, 0, a.tol_step, a.hmax, [list(g) for g in ch0.segs], None, say)
        plan = "Z1"
    steps = len(ch.segs[b]) - 1
    F = ch.F(zh, zl)
    pr = ch.profile(zh, zl)
    fm = lambda v, fmt: "-" if v is None else format(v, fmt)  # noqa: E731
    say(f"kernel on the new chart: {steps} tilted steps (plan {plan}), |F| {F:.3e}, margin {fm(pr['margin_min'], '.4e')}, "
        f"min(c - x) {fm(pr['gap_min'], '.4e')}, <c-x> {fm(pr['mean_min'], '.4f')}, end rel {pr['end_rel']:.2e} "
        f"({time.time() - t1:.0f} s)")
    if pr["margin_min"] is None or not np.isfinite(F):
        check("B2", False, "the kernel's march on the new chart is not finite")
    else:
        check("B2", pr["margin_min"] >= 0.7 * a.eps0 and abs(pr["margin_min"] - ev["margin"]) <= 0.1 * a.eps0,
              f"kernel margin {pr['margin_min']:.4e} (bar {0.7 * a.eps0:.4e}), model {ev['margin']:.4e}, difference "
              f"{abs(pr['margin_min'] - ev['margin']):.2e} (bar {0.1 * a.eps0:.1e})")
    meta2["segs"] = ch.segs
    cf = os.path.basename(a.chart_from) if src is not None else None
    meta2["design"] = dict(eps0=a.eps0, f=f, kmax=a.kmax, model=ev, source=[os.path.basename(p) for p in a.states], plan=plan,
                           quad=quad, hold=hold, chart_from=cf)
    rec = dict(D=D, M=M, Delta0=Delta0, delta0=how, eps0=a.eps0, kmax=a.kmax, f=f, model=ev, z1_chart=old, plan=plan,
               plan_steps_z1=n_old, at_z1=a.at_z1, chart_from=cf,
               kernel=dict({k: v for k, v in pr.items() if k != "finite"}, F=F, steps=steps), unknowns=len(zh), quad=quad,
               hold=hold,
               mutate=a.mutate or "none", rev=pilot.git_rev(), wall_s=round(time.time() - t0, 1))
    json.dump(rec, open(os.path.join(a.out, base + ".json"), "w"), indent=1)
    if fails:
        return 1
    save(os.path.join(a.out, base + ".npz"), zh, zl, dict(meta2, Delta=float(zh[-1])))
    say(f"{base}: written, checks passed, {time.time() - t0:.0f} s")
    return 0


def stop(out, why, dry):
    log("STOP: " + why)
    if not dry:
        open(os.path.join(out, "march_stopped.txt"), "w").write(f"{why} ({time.strftime('%Y-%m-%d %H:%M', time.gmtime())} UTC)\n")
    return 1


def march(a):
    require_raw(os.path.join(a.out, "x"), allow=a.allow_unraw)
    py = sys.executable
    if not a.dry:
        os.makedirs(a.out, exist_ok=True)
    csv_path = os.path.join(a.out, f"{a.tag}_predictions.csv")
    states = [os.path.abspath(p) for p in a.states]
    Ds = [float(load(p)[2]["D"]) for p in states]
    M = int(load(states[0])[2]["M"])
    k3 = a.k3
    for n, Dl in enumerate(a.D):
        last = n == len(a.D) - 1
        dn = lowD_dd.dname(float(Dl))
        nodes = ";".join(f"{x:g}" for x in Ds[:3])
        P = chain_q.p3(float(Dl), Ds[:3])
        rows = chain_q.read_rows(csv_path)
        row = next((r for r in rows if r["D"] == Dl and r["nodes"] == nodes), None)
        if row is None:  # the prediction is on disk before the solve starts
            row = dict(D=Dl, nodes=nodes, K3=f"{k3:.3g}", P3=f"{P:.6e}", predicted_F=f"{k3 * P:.4g}", measured_F="",
                       note=f"written {time.strftime('%d %b %H:%M', time.gmtime())} UTC before the run")
            if not a.dry:
                chain_q.write_rows(csv_path, rows + [row])
        log(f"D {Dl} from {nodes}: P3 {P:.4e}, predicted start |F| {row['predicted_F']} (K3 {row['K3']})")
        start = os.path.join(a.out, f"{a.tag}s_D{dn}_M{M}.npz")
        done = os.path.join(a.out, f"{a.tag}_done_D{Dl}.txt")
        if not os.path.exists(done) and not os.path.exists(start):
            rc = chain_q.run([py, os.path.join(HERE, "march_rn.py"), "--build", a.out, *states, Dl, "--tag", a.tag, "--threads",
                              str(a.threads), "--eps0", str(a.eps0), "--kmax", str(a.kmax), "--refs", a.refs,
                              "--delta0", a.delta0]
                             + ([FLAG] if a.allow_unraw else []), a.dry)
            if rc:
                return stop(a.out, f"D {Dl}: the build ended rc {rc}", a.dry)
        cmd = [py, os.path.join(HERE, "pilot.py"), start, a.out, "--it_max", "12", "--tag", a.tag, "--threads", str(a.threads),
               "--start_max", "0.4", "--min_cut", "2", "--gate_calls", "3", "--gate_F", "1e-3"]
        if not last:
            cmd += ["--tol", a.feeder_tol]
        if not os.path.exists(done):
            rc = chain_q.run(cmd, a.dry)
        else:
            log(f"D {Dl} was finished ({done}), skipped")
            rc = 0
        base = os.path.join(a.out, f"{a.tag}_D{dn}_M{M}")
        res = {} if a.dry else json.load(open(base + ".json"))
        if rc or (not a.dry and not res.get("converged")):
            return stop(a.out, f"D {Dl}: pilot.py rc {rc}, reason {res.get('reason')}", a.dry)
        if not a.dry:
            mg = res["final"]["margin_min"]
            if mg is None or mg < a.margin_min:
                return stop(a.out, f"D {Dl}: the converged margin {mg} is below {a.margin_min:g}", a.dry)
            if not os.path.exists(done):
                F0 = res["F_start"]
                note = (f"measured {F0:.4g}, K3 {F0 / P:.3g} (predicted {row['predicted_F']}, ratio "
                        f"{F0 / float(row['predicted_F']):.2f}); {res['steps_tilted']} steps used, own plan "
                        f"{res['own_plan_steps']}, margin {mg:.4e}, {res['newton_calls']} calls")
                row.update(measured_F=f"{F0:.4g}", note=f"{row['note']}; {note}")
                chain_q.write_rows(csv_path, [r if not (r["D"] == Dl and r["nodes"] == nodes) else row
                                              for r in chain_q.read_rows(csv_path)])
                log(note)
                k3 = F0 / P
                open(done, "w").write(f"D {Dl} converged at M {res['M']}, reason {res['reason']}, Delta {res['Delta_str']}\n")
        new = base + ".npz"
        if last:
            rc = chain_q.run([py, os.path.join(HERE, "pilot.py"), new, a.out, "--replan", "--tag", a.tag + "r", "--threads",
                              str(a.threads)], a.dry)
            if rc:
                return stop(a.out, f"D {Dl}: the replan ended rc {rc}", a.dry)
            new = os.path.join(a.out, f"{a.tag}r_D{dn}_M{M}.npz")
        states, Ds = [new] + states[:2], [float(Dl)] + Ds[:2]
    log(f"ladder {' '.join(a.D)} converged")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="the build of one D only")
    ap.add_argument("out")
    ap.add_argument("z1")
    ap.add_argument("z2")
    ap.add_argument("z3")
    ap.add_argument("D", nargs="+")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--tag", default="mq")
    ap.add_argument("--eps0", type=float, default=5e-4)
    ap.add_argument("--kmax", type=int, default=80)
    ap.add_argument("--feeder_tol", default="1e-12")
    ap.add_argument("--k3", type=float, default=1.2e6)
    # the start's Delta: the M 512 series' (series_at.py) or the parabola's through Z1, Z2, Z3
    ap.add_argument("--delta0", default="series", choices=["series", "quad"])
    # the harmonics |k| >= hold_k of m_h and a_h are Z1's instead of the parabola's (0: the plain parabola)
    ap.add_argument("--hold_k", type=int, default=0)
    # a fourth converged state (the next D above Z3): the start is the cubic through Z1..Z4 (--build only)
    ap.add_argument("--z4", default="")
    ap.add_argument("--margin_min", type=float, default=3e-4)
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--mutate", default="", choices=["", "sign", "zero", "keep"])
    # with --build: keep Z1's h, h' and plan instead of designing them again (B1 and B2 then test Z1's chart)
    ap.add_argument("--keep_chart", action="store_true")
    # with --build: the start is Z1 itself at its own D, no prediction (Z2 and Z3 given as -)
    ap.add_argument("--at_z1", action="store_true")
    # with --build --keep_chart: the kept h, h' and plan are this state's instead of Z1's
    ap.add_argument("--chart_from", default="")
    ap.add_argument("--refs", default=os.path.expanduser("~/Source/choptuik-large-d-raw-push"))
    ap.add_argument("--dry", action="store_true")
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    if a.at_z1 and not (a.build and a.z2 == "-" and a.z3 == "-" and not a.z4):
        raise SystemExit("--at_z1 is for --build, with Z2 and Z3 given as - and no --z4: the start is Z1 itself")
    if a.chart_from and not (a.build and a.keep_chart):
        raise SystemExit("--chart_from is for --build --keep_chart")
    a.states = [os.path.abspath(p) for p in ((a.z1,) if a.at_z1 else (a.z1, a.z2, a.z3))]
    a.z4 = os.path.abspath(a.z4) if a.z4 else ""
    a.chart_from = os.path.abspath(a.chart_from) if a.chart_from else ""
    if a.z4 and not a.build:
        raise SystemExit("--z4 is for --build")
    a.refs = os.path.abspath(a.refs)
    if a.build:
        if len(a.D) != 1:
            raise SystemExit("--build takes one D")
        return build(a)
    if a.mutate:
        raise SystemExit("--mutate is a control of --build")
    return march(a)


if __name__ == "__main__":
    sys.exit(main())
