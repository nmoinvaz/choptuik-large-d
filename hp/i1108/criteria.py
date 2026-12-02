#!/usr/bin/env python3
"""#1108: the pass criteria of the prediction post (comment 7351982435's plan), evaluated on the runs.
python3 criteria.py ROOT [RECORD_DIR]     ROOT = the I1108-mac folder; RECORD_DIR = I1098-mac-a/fit20 (optional)
Criteria as posted, at the 20-seed runs (planted_X_s20, real20_F20). The same numbers are then printed for the 40-seed
calibration (planted_X_s40, real20_F40) and at equal F (E = bar / F), labeled post hoc. Exit 1 if a criterion as posted fails.
  1 regression  e's Delta_inf, h, s, central fit and K equal the record's
  2 map         rho.txt ends 'exit 0', rho_mutate_sign.txt ends 'exit 1'
  3 w alone     T1-T4: quoted >= 90%, cover(val) >= 90%
  4 control     median F*E of w >= 1.5 x e's on P@0.055 and P@0.1
  5 gain        w/e of the median F*E: T1 <= 0.6, B@0.055 <= 0.6, T3 <= 0.8, T2 within 0.7 to 1.5
  6 real        |Delta_w - Delta_e| <= e's bar; checks 1 and 2 <= 3.5 sigma; w's bar <= 0.6 x e's bar
  7 r scan      T1 and B@0.055 bar ratio w/e smallest at r in [0.04, 0.08] and larger on both sides
"""
import glob
import json
import os
import sys

from mpmath import mp, mpf

mp.dps = 40
ROOT = sys.argv[1]
REC = sys.argv[2] if len(sys.argv) > 2 else None
ok_all = True


def load(p):
    return json.load(open(os.path.join(ROOT, p)))


def rows(d, name, truth):
    v = d["ladders"][list(d["ladders"])[0]]
    return v, v["truths"][truth]["rows"][0]


def verdict(name, passed, text):
    global ok_all
    ok_all &= passed
    print(f"{name:12} {'OK' if passed else 'FAIL':4}  {text}")


def planted(dir_, run):
    return load(f"{dir_}/planted_{run}.json")


def bars(dir_):
    e, w = planted(dir_, "e"), planted(dir_, "w")
    out = {}
    for t in ("T1", "T2", "T3", "T4", "P@0.055", "P@0.1", "B@0.055"):
        ve, re_ = rows(e, "e", t)
        vw, rw = rows(w, "w", t)
        out[t] = (rw["E_med"] / re_["E_med"], (rw["E_med"] / vw["F"]) / (re_["E_med"] / ve["F"]), re_, rw, ve["F"], vw["F"])
    return out


# 1
r_e = load("real20_F20/real20_e.json")
if REC and os.path.exists(os.path.join(REC, "real20.json")):
    rec = json.load(open(os.path.join(REC, "real20.json")))
    same = all(rec[k] == r_e[k] for k in ("Delta_inf", "h", "s", "central", "D0"))
    verdict("1 regression", same, f"e: Delta_inf {r_e['Delta_inf']}, h {r_e['h']:.4e}, s {r_e['s']:.4e}, central {r_e['central']} "
            f"{'equal' if same else 'DIFFER'} to the record's; F {r_e['F']} (record {rec['F']:.4f})")
else:
    verdict("1 regression", False, "no record directory given")

# 2
t0 = open(os.path.join(ROOT, "predict/rho.txt")).read().strip().splitlines()[-1]
t1 = open(os.path.join(ROOT, "predict/rho_mutate_sign.txt")).read().strip().splitlines()[-1]
verdict("2 map", t0.endswith("exit 0") and t1.endswith("exit 1"), f"'{t0}'; mutation '{t1}'")

# 3
w20 = planted("planted_X_s20", "w")
w40 = planted("planted_X_s40", "w")
for lab, dd in (("20 seeds", w20), ("40 seeds", w40)):
    v = dd["ladders"]["X"]
    q = {t: (v["truths"][t]["rows"][0]["quoted"], v["truths"][t]["rows"][0]["cover_val"], v["truths"][t]["rows"][0]["sys_ok"])
         for t in ("T1", "T2", "T3", "T4")}
    p = all(a >= 0.9 and b >= 0.9 and c for a, b, c in q.values())
    txt = "; ".join(f"{t} quoted {a:.0%} cover {b:.0%} sys {'ok' if c else 'NO'}" for t, (a, b, c) in q.items())
    if lab == "20 seeds":
        verdict("3 w alone", p, f"{lab}: {txt}")
    else:
        print(f"{'':12} post hoc {lab}: {'OK' if p else 'FAIL'}  {txt}")

# 4, 5
b20, b40 = bars("planted_X_s20"), bars("planted_X_s40")
c4 = all(b20[t][0] >= 1.5 for t in ("P@0.055", "P@0.1"))
verdict("4 control", c4, "20 seeds, bar w/e: " + ", ".join(f"{t} {b20[t][0]:.2f}" for t in ("P@0.055", "P@0.1")) +
        f" (F_e {b20['T1'][4]:.2f}, F_w {b20['T1'][5]:.2f})")
print(f"{'':12} post hoc 40 seeds: bar w/e " + ", ".join(f"{t} {b40[t][0]:.2f}" for t in ("P@0.055", "P@0.1")) +
      f" (F_w {b40['T1'][5]:.2f}); at equal F (E w/e): 20 seeds " + ", ".join(f"{t} {b20[t][1]:.2f}" for t in ("P@0.055", "P@0.1")) +
      "; 40 seeds " + ", ".join(f"{t} {b40[t][1]:.2f}" for t in ("P@0.055", "P@0.1")))


def c5(b):
    return {"T1": b["T1"][0] <= 0.6, "B@0.055": b["B@0.055"][0] <= 0.6, "T3": b["T3"][0] <= 0.8, "T2": 0.7 <= b["T2"][0] <= 1.5}


def txt5(b, k):
    return ", ".join(f"{t} {b[t][k]:.2f}" for t in ("T1", "B@0.055", "T3", "T2"))


p5 = c5(b20)
verdict("5 gain", all(p5.values()), "20 seeds, bar w/e: " + txt5(b20, 0) + "; fails: " + (", ".join(t for t, v in p5.items() if not v) or "none"))
for lab, b in (("40 seeds", b40),):
    p = c5(b)
    print(f"{'':12} post hoc {lab}: bar w/e {txt5(b, 0)}; fails: {', '.join(t for t, v in p.items() if not v) or 'none'}")
print(f"{'':12} post hoc at equal F (E w/e): 20 seeds {txt5(b20, 1)}; 40 seeds {txt5(b40, 1)}")

# 6
def real(p):
    return load(p)


def rcheck(r):
    loo = r["check_loo"]
    lm = max(abs(x) for x in (loo.values() if isinstance(loo, dict) else loo))
    return r["check_max_resid"], lm


for lab, pe, pw in (("20 seeds' F", "real20_F20/real20_e.json", "real20_F20/real20_w.json"), ("40 seeds' F", "real20_F40/real_e40.json", "real20_F40/real_w40.json")):
    re_, rw = real(pe), real(pw)
    dd = abs(mpf(re_["Delta_inf"]) - mpf(rw["Delta_inf"]))
    c1, c2 = rcheck(rw)
    bound = re_["E"]
    p = dd <= bound and c1 <= 3.5 and c2 <= 3.5 and rw["E"] <= 0.6 * re_["E"]
    line = (f"{lab}: |Delta_w - Delta_e| {float(dd):.1e} (printed digits) vs e's bar {re_['E']:.3e}; checks {c1:.2f}, {c2:.2f} sigma; "
            f"w bar {rw['E']:.3e} (F {rw['F']:.3f}; h {rw['h']:.2e}, s {rw['s']:.2e}) = {rw['E'] / re_['E']:.2f} x e's; 0.6 x e's = {0.6 * re_['E']:.3e}")
    if lab.startswith("20"):
        verdict("6 real", p, line)
    else:
        print(f"{'':12} post hoc {'OK' if p else 'FAIL'}  {line}")

# 22 points (post hoc; D 10000 and 20000 landed after the prediction)
r22 = {k: real(f"real22_Fx22/real_{k}.json") for k in ("e", "w", "w_Fe", "ew")}
print(f"{'':12} post hoc 22 points: bars e {r22['e']['E']:.3e} (F {r22['e']['F']:.3f}), w {r22['w']['E']:.3e} (F {r22['w']['F']:.3f}) = "
      f"{r22['w']['E'] / r22['e']['E']:.2f} x e's; w at e's F {r22['w_Fe']['E']:.3e} = {r22['w_Fe']['E'] / r22['e']['E']:.2f} x; "
      f"e+w {r22['ew']['E']:.3e} (F {r22['ew']['F']:.3f}) = {r22['ew']['E'] / r22['e']['E']:.2f} x; s e {r22['e']['s']:.2e}, w {r22['w']['s']:.2e}; "
      f"h e {r22['e']['h']:.2e}, w {r22['w']['h']:.2e}; Delta_inf equal to printed digits: "
      f"{len({r['Delta_inf'] for r in r22.values()}) == 1}")

# 7
scan = []
for f in sorted(glob.glob(os.path.join(ROOT, "planted_X_s20/planted_w_r*.json"))):
    d = json.load(open(f))
    scan.append((d["r"], d["ladders"]["X"]))
scan.append((0.055, planted("planted_X_s20", "w")["ladders"]["X"]))
scan.sort()
e20 = planted("planted_X_s20", "e")["ladders"]["X"]
for t in ("T1", "B@0.055"):
    ratios = [(r, v["truths"][t]["rows"][0]["E_med"] / e20["truths"][t]["rows"][0]["E_med"]) for r, v in scan]
    rmin = min(ratios, key=lambda x: x[1])[0]
    p = 0.04 <= rmin <= 0.08 and ratios[0][1] > min(x[1] for x in ratios) and ratios[-1][1] > min(x[1] for x in ratios)
    verdict(f"7 r scan {t}", p, "bar w/e by r: " + ", ".join(f"{r:g} {x:.2f}" for r, x in ratios) + f"; minimum at r {rmin:g}")
print("\nall criteria as posted pass" if ok_all else "\nFAIL: a criterion as posted fails (see above)")
sys.exit(0 if ok_all else 1)
