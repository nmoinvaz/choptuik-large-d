#!/usr/bin/env python3
"""Bars A1 and A2 of a blind check (blind_check.py's JSON), its shift control, and the rows' M error (#1201).

    python3 blind_bars.py BLIND.json SHIFT.json --fits FITS_DIR [--tilted CSV] [--out OUT.json] [--md OUT.md]
        [--mutate none|spread|sign]

BLIND.json and SHIFT.json are blind_check.py's output without and with --mutate shift. FITS_DIR holds the stored
real_C.json, whose `pred` values reproduce blind_check's prediction at any D they list (T3, to 1e-12).
Primary quantity: diff = F(model C, window 0.05) - measured. Bar: F's spread over the six stored fits (R, C, S x
windows 0.05, 0.1) at that D, a spread over fit choices.
    per D:  "within" if |diff| <= spread, else "miss"; "miss, inside the M error" if |diff| - spread <= e320_hi
    A1:     no miss at any row
    A2:     diff < 0 at >= n - 2 of n rows (raw I1201-sprite2/scripts/blind_bars.py's rule)
    C1:     the largest |diff/sigma_C| over rows and families is larger in SHIFT.json than in BLIND.json
The M error e320(D) is form F2 of hp/i1153/m_wall.py: its fit "nine" with beta extrapolated flat, and the range over
its four fits x two beta modes, as `m_wall.py wall` forms them; at D 3.00915625 and 3.008 it is compared with
hp/data/m_wall_lowD.csv (1e-6 relative, and as %.6g strings). Every stored M change of the tilted rows is negative,
so F2 puts the M 320 row above Delta(M -> infinity) by e320, and diff + e320 is the M-corrected reading (no bar).
--tilted gives each row's first commit in hp/data/delta_tilted_lowD.csv (git log -G) and whether the row was already
in main at BLIND_BASE, the fits' worktree (T4b).
Exit 1 if T3, A1, A2, C1 or the e320 reproduction fails. Controls: --mutate spread scales every spread by 1e-3 (A1
must fail), --mutate sign negates every diff (A2 must fail), --mutate pred adds 1e-9 to the stored pred values (T3 must
fail), --mutate beta runs F2 on m_wall.py's own beta control (the reproduction must fail), and BLIND.json given as
SHIFT.json must fail C1.
"""
import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "hp", "i1153"))

BLIND_BASE = "780432ea"            # main of raw I1201-sprite2's worktree (its CRITERIA.md)
M_LO = 320
REPRO_D = (3.00915625, 3.008)


def m_error(Ds, mutate=None):
    """{D: (e320, e320_lo, e320_hi)} from F2, as m_wall.wall() forms them, and the reproduction at REPRO_D"""
    import m_wall
    m_wall.MUTATE = mutate                       # "beta": each change fitted with the beta of the file's next row up
    S = m_wall.sets(m_wall.changes())
    fits = {k: m_wall.f2_fit(S[k]) for k in ("nine", "nine_pilot", "nine_pilot_dd384", "all256")}
    signs = {math.copysign(1, p["c"]) for p in m_wall.changes() if p["src"] == "tilted"}

    def e(D):
        e0 = abs(m_wall.f2_at(fits["nine"], D, M_LO, 10 ** 9, bfun=lambda d: m_wall.beta_ext(d, "flat")))
        es = [abs(m_wall.f2_at(f, D, M_LO, 10 ** 9, bfun=lambda d, m=m: m_wall.beta_ext(d, m))) for f in fits.values()
              for m in ("flat", "trend")]
        return e0, min(es), max(es)

    out = {D: e(D) for D in Ds}
    ref = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "m_wall_lowD.csv"))):
        ref[float(r["D"])] = (r["e320"], r["e320_lo"], r["e320_hi"])
    repro = []
    for D in REPRO_D:
        got = e(D)
        rel = max(abs(g - float(s)) / float(s) for g, s in zip(got, ref[D]))
        same = all(f"{g:.6g}" == s for g, s in zip(got, ref[D]))
        repro.append(dict(D=D, got=got, ref=[float(s) for s in ref[D]], max_rel=rel, rel_ok=rel <= 1e-6, str_ok=same))
    return out, repro, fits["nine"], signs


def entries(path, Ds):
    """{D string: (first commit adding its M 320 row, commit time, in main at BLIND_BASE)}"""
    old = subprocess.run(["git", "-C", ROOT, "show", f"{BLIND_BASE}:hp/data/delta_tilted_lowD.csv"],
                         capture_output=True, text=True, check=True).stdout
    old_D = {ln.split(",")[0] for ln in old.splitlines()[1:]}
    out = {}
    for s in Ds:
        pat = "^" + re.escape(s) + ",320,"
        r = subprocess.run(["git", "-C", ROOT, "log", "--reverse", "--format=%h %cI", "-G", pat, "--",
                            os.path.relpath(path, ROOT)], capture_output=True, text=True, check=True)
        first = r.stdout.split("\n")[0].split() if r.stdout.strip() else ["?", "?"]
        out[s] = (first[0], first[1], s in old_D)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("blind")
    ap.add_argument("shift")
    ap.add_argument("--fits", required=True)
    ap.add_argument("--tilted")
    ap.add_argument("--out")
    ap.add_argument("--md")
    ap.add_argument("--mutate", choices=["none", "spread", "sign", "pred", "beta"], default="none")
    a = ap.parse_args()
    o = json.load(open(a.blind))
    s = json.load(open(a.shift))
    n = len(o)

    # T3: the stored pred values reproduce blind_check's evaluation where they list a D of the rows
    stored = json.load(open(os.path.join(a.fits, "real_C.json")))["0.05"]["pred"]
    if a.mutate == "pred":
        stored = {fam: {k: v + 1e-9 for k, v in d.items()} for fam, d in stored.items()}
    t3 = []
    for r in o:
        key = repr(r["D"])
        for fam, f in r["fam"].items():
            if key in stored.get(fam, {}):
                t3.append((r["D"], fam, f["pred_C005"], stored[fam][key], abs(f["pred_C005"] - stored[fam][key])))
    t3_ok = bool(t3) and all(d <= 1e-12 for *_, d in t3)

    em, repro, nine, signs = m_error([r["D"] for r in o], "beta" if a.mutate == "beta" else None)
    repro_ok = all(rp["rel_ok"] and rp["str_ok"] for rp in repro)
    dstr = {}
    if a.tilted:
        for row in csv.DictReader(open(a.tilted)):
            if row["M"] == "320":
                dstr[float(row["D"])] = row["D"]
        ent = entries(a.tilted, [dstr[r["D"]] for r in o])

    rows = []
    for r in o:
        f = r["fam"]["F"]
        diff = -f["diff"] if a.mutate == "sign" else f["diff"]
        spread = f["spread"] * (1e-3 if a.mutate == "spread" else 1.0)
        e0, elo, ehi = em[r["D"]]
        if abs(diff) <= spread:
            word = "within"
        elif abs(diff) - spread <= ehi:
            word = "miss, inside the M error"
        else:
            word = "miss"
        rec = dict(D=r["D"], M=r["M"], Delta=r["Delta"], pred=f["pred_C005"], diff=diff, spread=spread,
                   z=diff / spread, word=word, inside_range=f["inside_spread"], sigma=r["sigma"],
                   diff_over_sigma=f["diff_over_sigma"], e320=e0, e320_lo=elo, e320_hi=ehi,
                   M_ge_bar=e0 >= spread, diff_Mcorr=diff + e0,
                   others={x: dict(diff=r["fam"][x]["diff"], z=r["fam"][x]["diff_over_spread"]) for x in "PQL"})
        if a.tilted:
            c, t, old = ent[dstr[r["D"]]]
            rec.update(entry_commit=c, entry_time=t, in_fits_base=old)
        rows.append(rec)

    miss = [x for x in rows if x["word"] != "within"]
    neg = sum(x["diff"] < 0 for x in rows)
    a1, a2 = not miss, neg >= n - 2
    z0 = max(abs(f["diff_over_sigma"]["C"]) for r in o for f in r["fam"].values())
    z1 = max(abs(f["diff_over_sigma"]["C"]) for r in s for f in r["fam"].values())
    c1 = z1 > z0

    print("D           M   measured     F(C,0.05)    diff        spread     z      e320      e320_hi   "
          "diff+e320   word")
    for x in rows:
        print(f"{x['D']:<11} {x['M']} {x['Delta']:.9f} {x['pred']:.9f} {x['diff']:+.3e} {x['spread']:.3e} "
              f"{x['z']:+.3f} {x['e320']:.2e} {x['e320_hi']:.2e} {x['diff_Mcorr']:+.3e} {x['word']}"
              + ("  M>=bar" if x["M_ge_bar"] else ""))
    print(f"rows {n}, D {rows[0]['D']} to {rows[-1]['D']}; M {sorted({x['M'] for x in rows})}; "
          f"sigma_R {sorted({x['sigma']['R'] for x in rows})}")
    print(f"T3 (stored pred = blind_check's, 1e-12): {len(t3)} values, worst {max(d for *_, d in t3) if t3 else None}"
          f" -> {'PASS' if t3_ok else 'FAIL'}")
    for D, fam, p, q, d in t3:
        print(f"   D {D} {fam}: blind_check {p!r}  stored {q!r}  |diff| {d:.1e}")
    for rp in repro:
        print(f"e320 reproduction at D {rp['D']}: got {', '.join(f'{g:.6g}' for g in rp['got'])}  file "
              f"{', '.join(f'{g:.6g}' for g in rp['ref'])}  max rel {rp['max_rel']:.1e}: 1e-6 rel "
              f"{'PASS' if rp['rel_ok'] else 'MISS'}, %.6g strings {'PASS' if rp['str_ok'] else 'MISS'}")
    print(f"F2 fit 'nine': A {nine['A']:.6g} kappa {nine['kappa']:.6g}; signs of the tilted M changes {sorted(signs)}")
    print(f"A1 (|diff| <= spread at all {n}): misses {len(miss)} "
          f"({sum(x['word'] == 'miss' for x in miss)} outside, {sum(x['word'] != 'miss' for x in miss)} inside the "
          f"M error) -> {'PASS' if a1 else 'FAIL'}")
    print(f"A2 (diff < 0 at >= {n - 2} of {n}): {neg} -> {'PASS' if a2 else 'FAIL'}")
    print(f"C1 (shift raises max |diff/sigma_C|): {z0:.4g} -> {z1:.4g} -> {'PASS' if c1 else 'FAIL'}")
    print(f"rows with e320 >= spread: {sum(x['M_ge_bar'] for x in rows)} of {n}; "
          f"largest |z| {max(abs(x['z']) for x in rows):.3f}; inside F's range {sum(x['inside_range'] for x in rows)}")
    if a.tilted:
        print(f"T4b rows already in main at {BLIND_BASE}: {sum(x['in_fits_base'] for x in rows)}; first entries "
              f"{min(x['entry_time'] for x in rows)} to {max(x['entry_time'] for x in rows)}")
    word = "pass" if a1 and a2 else "fail"
    print(f"overall: {word}")
    if a.out:
        json.dump(dict(rows=rows, A1=a1, A2=a2, C1=c1, T3=t3_ok, t3=t3, repro=repro, repro_ok=repro_ok, word=word,
                       n_neg=neg, zC=[z0, z1], mutate=a.mutate), open(a.out, "w"), indent=1)
    if a.md:
        with open(a.md, "w") as fh:
            fh.write("| D | M | measured Δ | F (C, 0.05) | F − meas | spread | ÷ spread | e320 (F2) "
                     "| F − meas + e320 | word |\n|---|---|---|---|---|---|---|---|---|---|\n")
            for x in rows:
                fh.write(f"| {dstr.get(x['D'], x['D'])} | {x['M']} | {x['Delta']:.9f} | {x['pred']:.9f} | "
                         f"{x['diff']:.3e} | {x['spread']:.3e} | {x['z']:.3f} | {x['e320']:.2e} | "
                         f"{x['diff_Mcorr']:.3e} | {x['word']} |\n")
    sys.exit(0 if (t3_ok and a1 and a2 and c1 and repro_ok) else 1)


if __name__ == "__main__":
    main()
