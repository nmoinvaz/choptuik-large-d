#!/usr/bin/env python3
"""Step outers saved at the far points by starting a tail stage from the 1/n extrapolation (#1161, step 3). Stored data
only, no solves.

Model. A stage's own shift in Delta is s = G_k |c_k| e, with |c_k| the harmonic's size in sqrt(n) units, e the relative
error of its start value and G_k a gain per unit of absolute error. A stage that starts with |s| + |carried| <= B
(B = 1e-25, #1146's --ddelta) is released at outer 0 with no step; otherwise it takes one step outer and the next stage
carries nothing (Newton: the dDelta of h13's outers falls 1e-14 -> 1e-21 -> 1e-37). A skipped stage's shift is carried
into the next one as a sum of magnitudes, an upper bound. k = 13 is outside the model (its shift does not follow e), and
k = 19 has no calibration.

    outers_saved.py inputs|run --shifts=far_shifts.csv --live=far_shifts_D50000.csv --moved=moved_flags.csv
        --csv=harmonics_vs_D_k23.csv --csv=harmonics_vs_D.csv --pred=extrap_predictions.csv --rls32=d32000_tail_rls.log
        --rls=D:rls.log ... [--out=table.csv] [--mutate]

`inputs` prints the stored inputs and the calibrated G. `run` adds the checks and the forward table; `--mutate` doubles
D 50000's patch error in the calibration, which must make the G_15 check fire (exit 1)."""
import csv
import math
import re
import sys

B = 1e-25
CAL_OK, CAL_WATCH = 0.20, 0.50


def args():
    kw, multi = {}, {}
    for a in sys.argv[2:]:
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            multi.setdefault(k, []).append(v)
            kw[k] = v
    return kw, multi


def load_shifts(path, live):
    out = {}
    for p in (path, live):
        for r in csv.DictReader(open(p)):
            if r["M"] == "48":
                out[(int(r["D"]), int(r["harm"]))] = {x: float(r[x]) for x in ("steps", "taken", "pending", "carried", "shift")}
    return out


def load_c(paths, pred):
    c = {}
    for p in paths:
        for r in csv.DictReader(open(p)):
            c.setdefault((int(float(r["D"])), int(r["k"])), float(r["abs_sqrt_n"]))
    for r in csv.DictReader(open(pred)):
        if r["kind"] == "far":
            c.setdefault((int(r["target_D"]), int(r["k"])), math.hypot(float(r["a_hat"]), float(r["b_hat"])))
    return c


def h13_outers_above_bar(rls32, shifts):
    """number of h13 outers with |dDelta_full| above B, per D"""
    n = {D: int(shifts[(D, 13)]["steps"]) for D in (10000, 20000, 50000)}
    dd = [abs(float(x)) for x in re.findall(r"^  h13 outer \d+:.*?dDelta ([-+0-9.e]+)", open(rls32).read(), re.M)]
    n[32000] = sum(1 for x in dd if x > B)
    return n


def step_seconds(path):
    """(k, outer) -> seconds of a finished step outer, from rls.log lines that carry the full step's dDelta"""
    return {(int(m.group(1)), int(m.group(2))): float(m.group(3)) for m in re.finditer(
        r"^  h(\d+) outer (\d+):.*full step's dDelta.*\(([\d.]+) s\)\s*$", open(path).read(), re.M)}


def price(secs, k):
    """seconds of harmonic k's outer 0 at that D when measured, else of the last h13 step outer"""
    if (k, 0) in secs:
        return secs[(k, 0)]
    h13 = [x for x in secs if x[0] == 13]
    return secs[max(h13)] if h13 else None


def main():
    mode = sys.argv[1]
    kw, multi = args()
    shifts = load_shifts(kw["shifts"], kw["live"])
    moved = {(int(r["D"]), int(r["k"])): r for r in csv.DictReader(open(kw["moved"]))}
    c = load_c(multi["csv"], kw["pred"])
    mutate = "--mutate" in sys.argv

    print("== stored inputs: stages that took a step, their patch error and own shift (M 48) ==")
    print(f"{'D':>6} {'k':>2} {'|c| (sqrt n)':>12} {'e_patch':>10} {'own shift':>11} {'carried in':>11} {'G = |s|/(|c| e)':>16}")
    G = {}
    for D, k in ((20000, 15), (50000, 15), (50000, 17)):
        e = float(moved[(D, k)]["patch_err_rel"]) * (2 if (mutate and D == 50000) else 1)
        s = abs(shifts[(D, k)]["shift"])
        g = s / (c[(D, k)] * e)
        G[(D, k)] = g
        print(f"{D:>6} {k:>2} {c[(D, k)]:12.4e} {e:10.3e} {s:11.3e} {abs(shifts[(D, k)]['carried']):11.3e} {g:16.4e}")
    g15, g17 = G[(20000, 15)], G[(50000, 17)]
    cal = abs(G[(20000, 15)] - G[(50000, 15)]) / min(G[(20000, 15)], G[(50000, 15)])
    verdict = "OK" if cal <= CAL_OK else "WATCH" if cal <= CAL_WATCH else "BAD"
    print(f"\nG_15 at D 20000 and D 50000 differ by {cal:.1%} against {CAL_OK:.0%}: {verdict}")

    print("\n== k = 13: step outers do not follow the start error ==")
    n13 = h13_outers_above_bar(kw["rls32"], shifts)
    print(f"{'D':>6} {'e_patch':>10} {'outer-0 shift':>14} {'outers above B':>15}")
    for D in (10000, 20000, 32000, 50000):
        s = shifts.get((D, 13))
        s0 = f"{abs(s['shift']):.3e}" if s else "n/a (log)"
        print(f"{D:>6} {float(moved[(D, 13)]['patch_err_rel']):10.3e} {s0:>14} {n13[D]!s:>15}")
    if mode == "inputs":
        return 0

    print("\n== C2, bookkeeping with G in-sample: |own| + |carried in| against B for the stages that stepped ==")
    for D, k in ((20000, 15), (50000, 15), (50000, 17)):
        s, cin = G[(D, k)] * c[(D, k)] * float(moved[(D, k)]["patch_err_rel"]), abs(shifts[(D, k)]["carried"])
        print(f"  D {D} h{k}: own {s:.2e} + carried {cin:.2e} = {s + cin:.2e} -> {'step' if s + cin > B else 'skip'} (observed: step); "
              f"own alone {'step' if s > B else 'skip'}")

    # chain h15 then h17 at each far D, patch start against extrapolated start at eps and at 3 eps
    pred = {(r["kind"], int(r["target_D"]), int(r["k"])): r for r in csv.DictReader(open(kw["pred"]))}
    secs = {int(x.split(":", 1)[0]): step_seconds(x.split(":", 1)[1]) for x in multi["rls"]}
    print("\n== chain h15 then h17: step or skip with the patch start and the extrapolated start (e = eps, and 3 eps) ==")
    print(f"{'D':>6} {'k':>2} {'e patch':>9} {'e ext':>9} {'kind':>11} {'s patch':>9} {'s ext':>9} {'patch':>6} {'ext':>6} {'ext 3eps':>9}")
    tot, hours, table = {}, {}, []
    for D in (32000, 50000, 100000):
        carry = dict.fromkeys(("patch", "ext", "ext3"), 0.0)
        for k in (15, 17):
            if D == 50000:
                ep, ee, kind = float(moved[(D, k)]["patch_err_rel"]), float(pred[("retro", D, k)]["truth_err"]), "retro error"
            else:
                r = pred[("far", D, k)]
                ep, ee, kind = float(r["patch_vs_hat"]), float(r["eps"]), "eps"
            g, out = (g15 if k == 15 else g17), {}
            for name, e in (("patch", ep), ("ext", ee), ("ext3", 3 * ee if D != 50000 else ee)):
                s = g * c[(D, k)] * e
                step = s + carry[name] > B
                carry[name] = 0.0 if step else carry[name] + s
                out[name] = (s, step)
                tot.setdefault(D, dict.fromkeys(("patch", "ext", "ext3"), 0))[name] += step
                if step:
                    p = price(secs[D], k)
                    hours.setdefault(D, dict.fromkeys(("patch", "ext", "ext3"), 0.0))[name] += p if p is not None else float("nan")
            f = lambda n: "step" if out[n][1] else "skip"
            table.append([D, k, ep, ee, kind, out["patch"][0], out["ext"][0], B / (g * c[(D, k)]), f("patch"), f("ext"), f("ext3")])
            print(f"{D:>6} {k:>2} {ep:9.2e} {ee:9.2e} {kind:>11} {out['patch'][0]:9.2e} {out['ext'][0]:9.2e} {f('patch'):>6} {f('ext'):>6} {f('ext3'):>9}")
    print("\nbreak-even start error B / (G |c|): a stage with nothing carried in and e below it takes no step")
    for D in (32000, 50000, 100000):
        print(f"  D {D}: k 15 {B / (g15 * c[(D, 15)]):.2e}, k 17 {B / (g17 * c[(D, 17)]):.2e}")
    print("\nstep outers and the hours they cost at the same D's measured step-outer seconds (no rebuild forecast):")
    print(f"{'D':>6} {'patch':>6} {'ext':>4} {'ext 3eps':>9} {'saved (ext)':>12} {'saved (3eps)':>13} {'hours saved (ext)':>18} {'(3eps)':>8}")
    for D, t in tot.items():
        h = hours.get(D, dict.fromkeys(("patch", "ext", "ext3"), 0.0))
        hs = lambda x: "unpriced" if x != x else f"{x / 3600:.1f}"
        print(f"{D:>6} {t['patch']:>6} {t['ext']:>4} {t['ext3']:>9} {t['patch'] - t['ext']:>12} {t['patch'] - t['ext3']:>13} "
              f"{hs(h['patch'] - h['ext']):>18} {hs(h['patch'] - h['ext3']):>8}")
    if "out" in kw and not mutate:
        with open(kw["out"], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["D", "k", "e_patch", "e_ext", "e_ext_kind", "s_patch", "s_ext", "break_even_e", "patch", "ext", "ext_3eps"])
            w.writerows(table)
    return 1 if verdict == "BAD" else 0


if __name__ == "__main__":
    sys.exit(main())
