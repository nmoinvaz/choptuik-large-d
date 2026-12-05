#!/usr/bin/env python3
"""#1163 stages B and C: the one-step records of far_eval.py's `step` command, side by side per D, and H1.

    python3 -I step_table.py STAGE_DIR OUT_PREFIX [--bar=0.01]

STAGE_DIR holds one folder per state (`T20000/step_T20000.jsonl`, `P20000/...`, `R20000/...`). Writes OUT_PREFIX_steps.csv (per
state: F, dh13, dDelta, products, refreshes, whether the preconditioner was formed at this state, seconds, B4's ratios,
the step's size per unknown block, absolute and against the block's largest scaled value, and p1's harmonics 1-13) and
prints markdown. H1 (P's h13 step within --bar of T's, dDelta of T's sign) is evaluated per D with three controls: R
against T must fail (R's step is ~0), T against itself must pass, and T against itself with T's dDelta sign flipped must
fail (the sign clause alone). Exit 1 if B4 or B5 fails for a state, 2 if a control gives the wrong answer, 0 otherwise.
"""
import csv
import glob
import json
import os
import re
import sys

ORDER = {"T": 0, "P": 1, "R": 2}


def load(d):
    out = {}
    for p in sorted(glob.glob(os.path.join(d, "*", "step_*.jsonl"))):
        recs = [json.loads(line) for line in open(p) if line.strip()]
        ev = {r["event"]: r for r in recs}
        n_step = sum(r["event"] == "step" for r in recs)
        if "step" not in ev or "F" not in ev:
            continue
        out[ev["step"]["tag"]] = dict(F=ev["F"], step=ev["step"], b4=ev.get("b4"), n_step=n_step)
    return out


def h1(p, t, bar, flip=False):
    """P's h13 step within `bar` of T's and its dDelta of T's sign"""
    dt = t["step"]["dDelta_full"] * (-1 if flip else 1)
    near = abs(p["step"]["dh"] / t["step"]["dh"] - 1) <= bar
    return near and p["step"]["dDelta_full"] * dt > 0


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    d, pre = sys.argv[1], sys.argv[2]
    bar = float(next((a.split("=")[1] for a in sys.argv[3:] if a.startswith("--bar=")), "0.01"))
    S = load(d)
    if not S:
        print("no step records")
        return 1
    tags = sorted(S, key=lambda t: (int(re.sub(r"\D", "", t)), ORDER[t[0]]))
    blocks = list(S[tags[0]]["step"]["blocks_step"])
    harms = sorted(S[tags[0]]["step"]["harmonics"], key=int)
    rc = 0
    with open(pre + "_steps.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["state", "D", "Fmax", "dh13", "dDelta", "products", "refreshes", "pc_state_is_this_state", "step_s",
                    "b4_real", "b4_control", "NK_step_calls", *[f"abs_{b}" for b in blocks], *[f"rel_{b}" for b in blocks],
                    *[f"h{k}" for k in harms]])
        for t in tags:
            r = S[t]
            s, b4 = r["step"], r["b4"]
            pc = s["pc"]
            w.writerow([t, s["D_str"], s["F"], s["dh"], s["dDelta_full"], pc["products"], pc["refreshes"],
                        pc.get("pc_final_state_is_this_state"), s["s"], b4["real"]["ratio"] if b4 else "",
                        b4["control_1e-6"]["ratio"] if b4 else "", r["n_step"], *[s["blocks_step"][b]["abs"] for b in blocks],
                        *[s["blocks_step"][b]["rel"] for b in blocks], *[s["harmonics"][k] for k in harms]])
            bad = r["n_step"] != 1 or b4 is None or b4["real"]["ratio"] > 1e-20 or b4["control_1e-6"]["ratio"] < 1e-8
            if bad:
                rc = 1
                print(f"!! {t}: B4/B5 not met (NK.step calls {r['n_step']}, b4 {b4 and (b4['real']['ratio'], b4['control_1e-6']['ratio'])})")
    print("| state | max F | dh13 | dDelta | products | refreshed | step s | B4 real | B4 control |")
    print("|---|---|---|---|---|---|---|---|---|")
    for t in tags:
        r = S[t]
        s, b4 = r["step"], r["b4"]
        print(f"| {t} | {s['F']:.4e} | {s['dh']:.4e} | {s['dDelta_full']:+.5e} | {s['pc']['products']} | "
              f"{'yes' if s['pc']['refreshes'] else 'no'} | {s['s']:.0f} | {b4['real']['ratio']:.1e} | {b4['control_1e-6']['ratio']:.1e} |")
    print()
    for D in sorted({int(re.sub(r"\D", "", t)) for t in tags}):
        T, P, R = (S.get(f"{x}{D}") for x in "TPR")
        if not (T and P):
            continue
        ok = h1(P, T, bar)
        cR = h1(R, T, bar) if R else None
        cS, cF = h1(T, T, bar), h1(T, T, bar, flip=True)
        print(f"D {D}: P/T dh13 = {P['step']['dh'] / T['step']['dh']:.6g}, dDelta P/T = {P['step']['dDelta_full'] / T['step']['dDelta_full']:.6g}; "
              f"H1 (within {bar:g}, T's sign): {ok}; controls: R vs T {cR} (must be False), T vs T {cS} (must be True), "
              f"T vs T with T's sign flipped {cF} (must be False)")
        if cR or cF or not cS:
            rc = 2
    return rc


if __name__ == "__main__":
    sys.exit(main())
