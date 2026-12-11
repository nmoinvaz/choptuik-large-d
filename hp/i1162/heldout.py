#!/usr/bin/env python3
"""#1162 step 3: predict D 50000's and D 32000's released blocks from smaller D by a fit in 1/n, against the solved ones.

    python3 -I heldout.py --raw=../../../choptuik-large-d-raw-i1162 [--out=heldout]

Criteria 1-4 are those posted on #1162 before the run (comment 7371099823). Targets: D 50000 (h17 state) and D 32000 (h13
state); input sets: the issue's D ('issue') and every D below the target ('ladder'); degrees 1 and 2, plus a reference
row, degree 0, that takes the nearest smaller D's block as it is. Writes <out>.csv (one row per target, set, degree and
block; p1 as one block over its harmonics) and <out>_p1.csv (one row per p1 harmonic). Exit 0 if checks 1 and 4 hold.
"""
import csv
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as cm  # noqa: E402
import fit  # noqa: E402

TARGETS = [dict(D_str="50000.0", h=17), dict(D_str="32000.0", h=13)]
SETS = [("issue", 1), ("issue", 2), ("ladder", 1), ("ladder", 2), ("ladder", 0)]
with mp.workdps(cm.DPS):
    AIM = mp.mpf(10) ** -8


def opt(name, default=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{name}="):
            return a.split("=", 1)[1]
    return default


def predictions(S, g, tgt, variant, deg, names):
    """name -> (pred, spread or None, input D list) or None where the inputs cannot fit the degree"""
    ut = 1 / tgt["n"]
    out = {}
    for name in names:
        ins = fit.inputs_for(S, name, tgt, variant)
        if deg == 0:
            out[name] = (fit.values(ins[-1], name, g), None, [ins[-1]["D_str"]]) if ins else None
            continue
        ns = [s["n"] for s in ins]
        V = [fit.values(s, name, g) for s in ins]
        res = fit.fit(ns, V, ut, deg) if ns else None
        out[name] = (res[0], res[1], [s["D_str"][:-2] for s in ins]) if res else None
    return out


def maxabs(v):
    return max(abs(x) for x in v)


def main():
    mp.mp.dps = cm.DPS
    raw = opt("raw")
    out = opt("out", "heldout")
    if raw is None:
        raise SystemExit(__doc__)
    S = [s for s in cm.read_all(raw) if s["M"] == 48]
    fit.add_harmonics(S)
    M, K = S[0]["M"], S[0]["K"]
    g = fit.block_slices(M, K)
    for t in TARGETS:
        t["n"] = mp.mpf(t["D_str"]) - 2
        t["state"] = next(s for s in S if s["D_str"] == t["D_str"] and s["h"] == t["h"])
    rows, hrows = [], []
    store = {}
    for tgt in TARGETS:
        names = fit.block_names(M, K, tgt["h"], with_x=True)
        hk = [n for n in names if n.startswith("p1_k")]
        for variant, deg in SETS:
            P = predictions(S, g, tgt, variant, deg, names)
            store[(tgt["D_str"], variant, deg)] = P
            base = dict(target=tgt["D_str"], set=variant, deg=deg)
            # p1: one row per harmonic, then the block over its harmonics
            per_k = []
            for name in hk:
                T = fit.values(tgt["state"], name, g)
                if P[name] is None:
                    hrows.append(dict(base, harmonic=int(name[4:]), note="inputs cannot fit the degree"))
                    continue
                pred, spr, ds = P[name]
                err = maxabs([p - t for p, t in zip(pred, T)])
                sp = maxabs(spr) if spr else None
                per_k.append((name, err, sp, maxabs(T)))
                hrows.append(dict(base, harmonic=int(name[4:]), inputs=" ".join(ds), err_abs=mp.nstr(err, 6),
                                  err_rel=mp.nstr(err / maxabs(T), 6), spread=mp.nstr(sp, 6) if sp is not None else "",
                                  miss=int(err > sp) if sp is not None else "",
                                  ratio=mp.nstr(err / sp, 6) if sp is not None else ""))
            if per_k:
                top = max(c[3] for c in per_k)
                err = max(c[1] for c in per_k)
                judged = [c for c in per_k if c[2] is not None]
                row = dict(base, block="p1", inputs=f"harmonics 1..{tgt['h']}", err_abs=mp.nstr(err, 6),
                           err_rel=mp.nstr(err / top, 6))
                if judged:
                    e2, s2 = max(c[1] for c in judged), max(c[2] for c in judged)
                    row.update(spread=mp.nstr(s2, 6), miss=int(e2 > s2), ratio=mp.nstr(e2 / s2, 6))
                    left = [c[0][4:] for c in per_k if c[2] is None]
                    if left:
                        row["note"] = "miss judged on the harmonics with a spread; none for k = " + ",".join(left)
                else:
                    row["note"] = "no stated spread: not judged"
                gone = [n[4:] for n in hk if P[n] is None]
                if gone:
                    row["note"] = (row.get("note", "") + "; " if row.get("note") else "") + \
                        "harmonics not predicted: " + ",".join(gone)
                rows.append(row)
            elif hk:
                rows.append(dict(base, block="p1", note="inputs cannot fit the degree"))
            for name in names:
                if name in hk:
                    continue
                T = fit.values(tgt["state"], name, g)
                if P[name] is None:
                    rows.append(dict(base, block=name, note="inputs cannot fit the degree"))
                    continue
                pred, spr, ds = P[name]
                err = maxabs([p - t for p, t in zip(pred, T)])
                sp = maxabs(spr) if spr else None
                r = dict(base, block=name, inputs=" ".join(ds), err_abs=mp.nstr(err, 6),
                         err_rel=mp.nstr(err / maxabs(T), 6))
                if sp is not None:
                    r.update(spread=mp.nstr(sp, 6), miss=int(err > sp), ratio=mp.nstr(err / sp, 6))
                else:
                    r["note"] = "no stated spread: not judged"
                rows.append(r)

    # check 4: the D 50000 predictions against D 32000's solved blocks
    wrong = next(t for t in TARGETS if t["D_str"] == "32000.0")["state"]
    ctrl = []
    for (D, variant, deg), P in store.items():
        if D != "50000.0" or deg == 0:
            continue
        for name, v in P.items():
            if v is None or name.startswith("p1_k") and int(name[4:]) > 13:
                continue
            tr = fit.values(next(t for t in TARGETS if t["D_str"] == D)["state"], name, g)
            tw = fit.values(wrong, name, g)
            e_real = maxabs([p - t for p, t in zip(v[0], tr)])
            e_wrong = maxabs([p - t for p, t in zip(v[0], tw)])
            ctrl.append((variant, deg, name, e_real, e_wrong, e_wrong >= 10 * e_real))

    cols = ["target", "set", "deg", "block", "inputs", "err_abs", "err_rel", "spread", "ratio", "miss", "note"]
    with open(f"{out}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        w.writerows([{c: r.get(c, "") for c in cols} for r in rows])
    hcols = ["target", "set", "deg", "harmonic", "inputs", "err_abs", "err_rel", "spread", "ratio", "miss", "note"]
    with open(f"{out}_p1.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, hcols)
        w.writeheader()
        w.writerows([{c: r.get(c, "") for c in hcols} for r in hrows])
    with open(f"{out}_control.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "deg", "block", "err_real", "err_vs_D32000", "ratio", "fired"])
        for v, d, nm, er, ew, ok in ctrl:
            w.writerow([v, d, nm, mp.nstr(er, 6), mp.nstr(ew, 6), mp.nstr(ew / er, 6) if er else "", int(ok)])

    print(f"{'target':>7s} {'set':>6s} {'deg':>3s}  {'worst block':>11s} {'rel err':>9s}  {'<=1e-8':>6s}  "
          f"{'misses':>6s} {'judged':>6s}  {'err/spread':>13s}  not predicted")
    for tgt in TARGETS:
        for variant, deg in SETS:
            rs = [r for r in rows if r["target"] == tgt["D_str"] and r["set"] == variant and r["deg"] == deg]
            have = [r for r in rs if r.get("err_rel")]
            if not have:
                print(f"{tgt['D_str'][:-2]:>7s} {variant:>6s} {deg:>3d}  no block predicted")
                continue
            worst = max(have, key=lambda r: mp.mpf(r["err_rel"]))
            wr = mp.mpf(worst["err_rel"])
            judged = [r for r in rs if r.get("miss") not in (None, "")]
            miss = [r for r in judged if r["miss"]]
            rat = [mp.mpf(r["ratio"]) for r in judged]
            none = [r["block"] for r in rs if not r.get("err_rel")]
            gone = [r["note"].split("harmonics not predicted: ")[1] for r in rs if "harmonics not predicted" in r.get("note", "")]
            lost = " ".join(none) + (f" p1 k{gone[0]}" if gone else "")
            rtxt = f"{mp.nstr(min(rat), 4)}-{mp.nstr(max(rat), 4)}" if rat else "-"
            print(f"{tgt['D_str'][:-2]:>7s} {variant:>6s} {deg:>3d}  {worst['block']:>11s} {mp.nstr(wr, 3):>9s}  "
                  f"{('yes' if not lost.strip() else 'yes*') if wr <= AIM else 'no':>6s}  {len(miss):>6d} {len(judged):>6d}  "
                  f"{rtxt:>13s}  {lost.strip()}")
    print("  yes*: every predicted block meets 1e-8; the blocks named under 'not predicted' have no prediction")
    bad = False
    nfire = sum(1 for c in ctrl if c[5])
    print(f"\ncheck 4: D 50000 predictions against D 32000's solved blocks: {nfire} of {len(ctrl)} block-predictions "
          f"have error >= 10 x the real one; smallest ratio {mp.nstr(min(c[4] / c[3] for c in ctrl), 3)}")
    if nfire != len(ctrl):
        bad = True
        for v, d, nm, er, ew, ok in ctrl:
            if not ok:
                print(f"  NOT FIRED: {v} deg {d} {nm}: real {mp.nstr(er, 3)} wrong {mp.nstr(ew, 3)}")
    nblocks = sum(len([n for n in fit.block_names(M, K, tg["h"], with_x=True) if not n.startswith("p1_k")]) + 1
                  for tg in TARGETS) * len(SETS)
    print(f"check 1: {len(rows)} block rows (expected {nblocks}), {len(hrows)} p1 harmonic rows")
    if len(rows) != nblocks:
        bad = True
    print("\nverdict:", "FAIL" if bad else "checks 1 and 4 hold; misses and the 1e-8 column are findings")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
