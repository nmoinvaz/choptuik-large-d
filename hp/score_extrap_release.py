#!/usr/bin/env python3
"""Score of the 1/n extrapolation against a released far-point harmonic, and the G test of the stage's shift (#1161, step 4).
Stored states and logs only, no solves.

The prediction is a row of extrap_predictions.csv (kind far); its error is |c_hat - c| / |c| over the (a, b) vector in sqrt(n)
units, c from the released state (harmonics_vs_D.py's sums, eight parts, 160 digits). HIT within eps, WATCH within 3 eps, else
MISS. The patch is moved_flags.py's cubic in 1/n through D 4628, 5555, 6666, 8000, the value the stage started from. The G test
(comment 7371398756, criterion 5) compares the stage's measured own shift (release_shifts.py: taken + pending - carried) with
G_15 |c| e_patch: OK within 30%, WATCH within 100%, else BAD. The second check reads the next stage's outer 0 from the rls.log:
|dDelta| within the same bands of its predicted own shift (outers_saved_table.csv, s_patch) and no accepted step.

    score_extrap_release.py --k=15 --D=32000 --state=release_ls_h15_D32000.0000.npz --step_state=release_ls_h15_D32000.0000_step.npz
        --held_state=release_ls_h13_D32000.0000.npz --ladder=harmonics_vs_D_k23.csv --csv=harmonics_vs_D_k23.csv
        --csv=data/harmonics_vs_D.csv --pred=extrap_predictions.csv --shifts=far_shifts_D32000.csv
        --cal_shifts=far_shifts.csv --cal_live=far_shifts_D50000_0203b.csv --moved=moved_flags.csv
        --stored_log=outers_saved.log --table=outers_saved_table.csv --rls=d32000_tail_rls.log [--next=17] [--out=score.csv]
        [--mutate=released|shift]
    score_extrap_release.py --selftest [--rls_ref=D50000's rls.log]

Exit 0: every check passes and every verdict is HIT/OK. Exit 2: the checks pass and a verdict is WATCH/MISS/BAD or the
next stage's outer 0 is not in the log yet. Exit 1: a check fails (or, under --selftest, a planted case is misjudged)."""
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import harmonics_vs_D as H  # noqa: E402
import moved_flags as MF  # noqa: E402
import outers_saved as O  # noqa: E402

mp.mp.dps = 160  # the dps of harmonics_vs_D.py; moved_flags lowers it to 60 on import
B = O.B
BAND_OK, BAND_WATCH = 0.30, 1.00
SAME = mp.mpf("1e-25")  # states and patch values that must agree: moved_flags.py's bar


def verdict_score(e, eps):
    return "HIT" if e <= eps else "WATCH" if e <= 3 * eps else "MISS"


def verdict_dev(meas, pred):
    """relative deviation of a measured shift from the model's, and its band"""
    d = abs(meas - pred) / pred
    return d, "OK" if d <= BAND_OK else "WATCH" if d <= BAND_WATCH else "BAD"


def parse_outer0(text, k):
    """(dDelta, took_step) of harmonic k's outer 0 decision line, or None while it is not in the log"""
    m = re.search(rf"^  h{k} outer 0: .*?dDelta ([-+0-9.e]+)", text, re.M)
    if not m:
        return None
    return float(m.group(1)), re.search(rf"^  h{k} outer 0: .*full step's dDelta", text, re.M) is not None


def verdict_next(parsed, s_pred):
    """the next stage's outer 0: its dDelta against the model's own shift, and no accepted step"""
    if parsed is None:
        return None, "NOT SCORED"
    dd, took = parsed
    d, band = verdict_dev(abs(dd), s_pred)
    return d, "BAD" if took or abs(dd) > B else band


def args():
    kw, multi = {}, {}
    for a in sys.argv[1:]:
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            multi.setdefault(k, []).append(v)
            kw[k] = v
    return kw, multi


def load_c(path, k):
    """(a_k, b_k) sqrt(n) of a state, and its meta"""
    parts, meta = H.load(path)
    n = mp.mpf(meta["D_str"]) - 2
    c = H.coeffs(parts, int(meta["M"]), [k])[k]
    return (c[0] * mp.sqrt(n), c[1] * mp.sqrt(n)), meta


def selftest(rls_ref):
    """planted values through the verdict functions and the log parser; a wrong verdict exits 1"""
    bad = 0

    def expect(name, got, want):
        nonlocal bad
        ok = got == want
        bad += not ok
        print(f"  {'ok  ' if ok else 'FAIL'} {name}: {got} (want {want})")

    eps = 2.5e-8
    print("== planted scores (eps 2.5e-8) ==")
    for f, want in ((0.5, "HIT"), (1.0, "HIT"), (1.0001, "WATCH"), (2.0, "WATCH"), (3.0, "WATCH"), (3.0001, "MISS"), (40.0, "MISS")):
        expect(f"error {f} eps", verdict_score(f * eps, eps), want)
    print("== planted G test (model 5.5e-25) ==")
    for f, want in ((1.0, "OK"), (1.2, "OK"), (0.75, "OK"), (1.6, "WATCH"), (0.5, "WATCH"), (2.5, "BAD"), (3.0, "BAD"), (0.05, "WATCH")):  # a shift below the model is at most WATCH
        expect(f"measured {f} x model", verdict_dev(f * 5.5e-25, 5.5e-25)[1], want)
    print("== planted next-stage logs (model 3.77e-26) ==")
    rel = "  h17 outer 0: target |F| 1.0e-60, harmonic-17 step 1.0e-19, the step's dDelta {}: released\n"
    stp = ("  h17 outer 0: target |F| 1.0e-60, harmonic-17 step 1.0e-19\n"
           "  h17 outer 0: target |F| 1.0e-60 is below --tol, but the step's dDelta {0} is above --ddelta 1e-25: the step is taken\n"
           "  h17 outer 0: target |F| 1.0e-60 -> 2.0e-62, harmonic-17 step 1.0e-19 (full step's dDelta {0}), lam 1, Delta 1.6 (9.0 s)\n")
    run = "    h17 outer 0 (qq Jacobian) starts 03:03:31 UTC, predicted end 18:20 UTC (55010 s)\n"
    for name, text, want in (("released, 3.8e-26", rel.format("-3.80e-26"), "OK"),
                             ("released, -2.9e-26", rel.format("-2.90e-26"), "OK"),
                             ("released, 6.0e-26", rel.format("+6.00e-26"), "WATCH"),
                             ("released, 9.0e-26 (below B, 140% off)", rel.format("+9.00e-26"), "BAD"),
                             ("step taken, 3.8e-26", stp.format("-3.80e-26"), "BAD"),
                             ("step taken, 2.5e-25", stp.format("-2.50e-25"), "BAD"),
                             ("outer 0 still running", run, "NOT SCORED")):
        expect(name, verdict_next(parse_outer0(text, 17), 3.77e-26)[1], want)
    expect("parse released", parse_outer0(rel.format("-3.80e-26"), 17), (-3.8e-26, False))
    expect("parse step", parse_outer0(stp.format("+1.20e-25"), 17), (1.2e-25, True))
    expect("another harmonic's line is not read", parse_outer0(rel.format("-3.80e-26"), 15), None)
    if rls_ref:
        print("== D 50000's real h17 outer 0 (stepped, taken -2.489687e-25 in far_shifts_D50000_0203b.csv) ==")
        p = parse_outer0(open(rls_ref).read(), 17)
        expect("took a step", None if p is None else p[1], True)
        expect("dDelta -2.49e-25", None if p is None else f"{p[0]:.2e}", "-2.49e-25")
    print(f"{bad} wrong verdict(s)")
    return 1 if bad else 0


def main():
    kw, multi = args()
    if "--selftest" in sys.argv:
        return selftest(kw.get("rls_ref"))
    k, D = int(kw["k"]), int(kw["D"])
    mutate = kw.get("mutate", "")
    fails, worst = [], []

    def check(name, ok, detail):
        print(f"  {'pass' if ok else 'FAIL'}  {name}: {detail}")
        if not ok:
            fails.append(name)

    # released value, the state the stage ended at, and the patch it started from
    rel_c, meta = load_c(kw["state"], k)
    if mutate == "released":
        rel_c = tuple(x * (1 + mp.mpf("1e-6")) for x in rel_c)
    step_c, _ = load_c(kw["step_state"], k)
    held_c, _ = load_c(kw["held_state"], k)
    rows = {}
    for r in csv.DictReader(open(kw["ladder"])):
        rows[(int(float(r["D"])), int(r["k"]))] = (mp.mpf(r["a_k_sqrt_n"]), mp.mpf(r["b_k_sqrt_n"]))
    patch = MF.cubic(rows, k, D)
    pr = next(r for r in csv.DictReader(open(kw["pred"])) if r["kind"] == "far" and int(r["target_D"]) == D and int(r["k"]) == k)
    hat = (mp.mpf(pr["a_hat"]), mp.mpf(pr["b_hat"]))
    eps = mp.mpf(pr["eps"])
    print(f"== checks: D {D} h{k}, state {os.path.basename(kw['state'])}, M {meta['M']}, D_str {meta['D_str']} ==")
    check("released state equals the last accepted step's state", MF.rel(rel_c, step_c) <= SAME, f"{mp.nstr(MF.rel(rel_c, step_c), 3)} against {mp.nstr(SAME, 2)}")
    check("held (patch) value of the previous stage's state equals the cubic", MF.rel(held_c, patch) <= SAME,
          f"{mp.nstr(MF.rel(held_c, patch), 3)} against {mp.nstr(SAME, 2)}")
    pp = (mp.mpf(pr["patch_a"]), mp.mpf(pr["patch_b"]))
    check("the patch of extrap_predictions.csv equals the cubic", MF.rel(pp, patch) <= SAME, f"{mp.nstr(MF.rel(pp, patch), 3)} against {mp.nstr(SAME, 2)}")
    check("stored patch_vs_hat equals the recomputed patch-to-prediction distance",
          abs(MF.rel(patch, hat) / mp.mpf(pr["patch_vs_hat"]) - 1) < 1e-5, f"{mp.nstr(MF.rel(patch, hat), 6)} against {pr['patch_vs_hat']}")

    # G of the step-3 calibration, recomputed from the same stored inputs
    shifts = O.load_shifts(kw["cal_shifts"], kw["cal_live"])
    moved = {(int(r["D"]), int(r["k"])): r for r in csv.DictReader(open(kw["moved"]))}
    c = O.load_c(multi["csv"], kw["pred"])
    G = {Dc: abs(shifts[(Dc, k)]["shift"]) / (c[(Dc, k)] * float(moved[(Dc, k)]["patch_err_rel"])) for Dc in (20000, 50000)}
    stored = {int(m.group(1)): m.group(2) for m in re.finditer(rf"^\s*(\d+)\s+{k}\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)\s*$", open(kw["stored_log"]).read(), re.M)}
    for Dc in (20000, 50000):
        check(f"G_{k} at D {Dc} equals the stored outers_saved.log", f"{G[Dc]:.4e}" == stored.get(Dc), f"{G[Dc]:.4e} against {stored.get(Dc)}")
    sh = next(r for r in csv.DictReader(open(kw["shifts"])) if int(r["D"]) == D and int(r["harm"]) == k and r["M"] == "48")
    taken, pending, carried, shift = (float(sh[x]) for x in ("taken", "pending", "carried", "shift"))
    check("shift = taken + pending - carried in far_shifts", abs(taken + pending - carried - shift) <= 1e-5 * abs(shift),
          f"{taken + pending - carried:.6e} against {shift:.6e}")
    if mutate == "shift":
        shift *= 3
    print(f"  {len(fails)} check failure(s)" if fails else "  all checks pass")

    # the score
    e_hat, e_patch = MF.rel(hat, rel_c), MF.rel(patch, rel_c)
    sc = verdict_score(e_hat, eps)
    cabs = float(mp.sqrt(rel_c[0] ** 2 + rel_c[1] ** 2))
    print(f"\n== score: D {D}, k = {k} ==")
    print(f"  released   a sqrt(n) {mp.nstr(rel_c[0], 15)}  b sqrt(n) {mp.nstr(rel_c[1], 15)}  |c| {cabs:.6e}")
    print(f"  prediction a sqrt(n) {mp.nstr(hat[0], 15)}  b sqrt(n) {mp.nstr(hat[1], 15)}  (d {pr['sel_d']}, m {pr['sel_m']})")
    print(f"  patch      a sqrt(n) {mp.nstr(patch[0], 15)}  b sqrt(n) {mp.nstr(patch[1], 15)}")
    print(f"  stated eps (held-out error combined with a spread over fit choices, not an enclosure) {mp.nstr(eps, 6)}")
    print(f"  prediction error {mp.nstr(e_hat, 6)} = {mp.nstr(e_hat / eps, 4)} eps  -> {sc}")
    print(f"  patch error      {mp.nstr(e_patch, 6)} = {mp.nstr(e_patch / eps, 4)} eps (the patch is {mp.nstr(e_patch / e_hat, 4)}x the prediction's error)")
    print(f"  (the step-2 proxy for the patch error, patch vs prediction: {pr['patch_vs_hat']})")

    # the G test
    print(f"\n== G test: the stage's measured own shift against G_{k} |c| e_patch (patch to released) ==")
    print(f"  taken {taken:.6e}  pending {pending:.6e}  carried {carried:.6e}  own shift {shift:.6e}  (outer 0's full step {float(sh['first_dd']):.6e})")
    gv = {}
    for Dc in (20000, 50000):
        pred_s = G[Dc] * cabs * float(e_patch)
        d, v = verdict_dev(abs(shift), pred_s)
        gv[Dc] = v
        print(f"  G_{k} (D {Dc}) {G[Dc]:.4e}: model {pred_s:.4e}, measured/model {abs(shift) / pred_s:.4f}, deviation {d:.1%}  -> {v}"
              f"{'   (used)' if Dc == 20000 else ''}")
    if gv[20000] != gv[50000]:
        print("  the two G give different verdicts")
    be = B / (G[20000] * cabs)
    print(f"  break-even start error B / (G |c|) = {be:.3e}: the extrapolation's error is {float(e_hat) / be:.2f}x it, the patch's {float(e_patch) / be:.2f}x")
    s_ext = G[20000] * cabs * float(e_hat)
    print(f"  model: a start from the prediction has own shift G |c| e_pred = {s_ext:.3e} = {s_ext / B:.3f} B, so it is released at outer 0 "
          f"with no step ({'yes' if s_ext + abs(carried) <= B else 'no'}, carried in {abs(carried):.2e}); the patch start took a step (model {G[20000] * cabs * float(e_patch):.3e} = "
          f"{G[20000] * cabs * float(e_patch) / B:.2f} B)")

    # the next stage's outer 0
    nxt = int(kw.get("next", 0))
    nv = None
    if nxt:
        table = [r for r in csv.DictReader(open(kw["table"])) if int(r["D"]) == D and int(r["k"]) == nxt]
        s_pred = float(table[0]["s_patch"])
        text = open(kw["rls"]).read()
        parsed = parse_outer0(text, nxt)
        d, nv = verdict_next(parsed, s_pred)
        print(f"\n== second check: h{nxt} outer 0, own shift {s_pred:.3e} (step 3's s_patch), carrying h{k}'s pending {pending:.3e} ==")
        if parsed is None:
            last = [x for x in text.splitlines() if x.strip()][-1].strip()
            print(f"  h{nxt} outer 0's decision line is not in this log. Last line: {last}")
        else:
            dd, took = parsed
            print(f"  outer 0 dDelta {dd:+.3e}, {'a step was taken' if took else 'no step taken'}; |dDelta| / model {abs(dd) / s_pred:.3f}, "
                  f"deviation {d:.1%}  -> {nv}")
            print(f"  with h{k}'s pending in the sum, the model's |dDelta| lies in {abs(s_pred - abs(pending)):.2e} to {s_pred + abs(pending):.2e}")
    print(f"\nverdicts: score {sc}, G test {gv[20000]}" + (f", h{nxt} outer 0 {nv}" if nxt else ""))

    if "out" in kw and not mutate:
        with open(kw["out"], "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["D", "k", "released_a", "released_b", "pred_a", "pred_b", "patch_a", "patch_b", "eps", "e_pred", "e_patch",
                        "score", "own_shift", "G_20000", "G_50000", "break_even", "verdict_G_20000", "verdict_G_50000", "s_model_ext_start"])
            w.writerow([D, k, mp.nstr(rel_c[0], 30), mp.nstr(rel_c[1], 30), mp.nstr(hat[0], 30), mp.nstr(hat[1], 30), mp.nstr(patch[0], 30),
                        mp.nstr(patch[1], 30), mp.nstr(eps, 8), mp.nstr(e_hat, 8), mp.nstr(e_patch, 8), sc, f"{shift:.6e}",
                        f"{G[20000]:.6e}", f"{G[50000]:.6e}", f"{be:.6e}", gv[20000], gv[50000], f"{s_ext:.6e}"])
    if fails:
        return 1
    ok = sc == "HIT" and gv[20000] == "OK" and (not nxt or nv == "OK")
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
