#!/usr/bin/env python3
"""#1329 (leansmooth, row 75): writes lean/DSS/NKBoxNumbers.lean, the per-box and per-node numbers of nk_box.py that
`NKFinalReal.certificate_poly_numbers` and `NKBoxAllow.box_bound_prog` take, with every arithmetic step a kernel check.

    python3 lean/tools/gen_nk_box_numbers.py [--data DIR]          write the file (DIR: solver/inner_conv/data)
    ... --boxes=1,2,3                                              only these boxes (the file says so); with --check too
    python3 lean/tools/gen_nk_box_numbers.py --check               exit 1 if the file differs, or an inequality fails
    python3 lean/tools/gen_nk_box_numbers.py --selftest [--lean]   TEST DATA: invented numbers, written to a temp dir,
                                                                   never to the repository (see `invented`); --lean also
                                                                   compiles the output
    ... --mutate=NAME                                             break one number on purpose; every one exits 1
    python3 lean/tools/gen_nk_box_numbers.py --review [--errors=a,b,c] write lean/review/Axioms_leansmoothnum.lean and
                                                                   MustFail_leansmoothnum.lean for the theorems of NKBoxNumbers.lean
                                                                   (coverage rule of ci_review.py); a,b,c: error counts of the MustFail files

Input, written by nk_box.py (the table of lean-smooth REPORT.md names the line of each field):
  DIR/nk_box_numbers{1..4}.json
     {"format": 1, "box": i, "rho": "41/1024", "e": [a, b], "N": nodes,
      "nodes": [{"i", "own", "R", "tV", "tF", "high", "wide", "q", "k", "TE", "tE", "n": {Y c W Z G E P Y1 Z1 R1}} x N],
      "Z": {"rho", "d", "B"}, "R": {"rho", "d", "B"}}          floats are written with repr (the exact double)
  DIR/nk_box_extra.json
     {"format": 1, "ydist": {"12", "23", "34"}, "rec_vs_box1": x}

Every float is read exactly (a double is a rational) and rounded outward to 12 digits: up when it must be an upper
bound, down for lower bounds. The numbers of a box are the max over its nodes. The checks, in exact rationals:
  Z column  (m + tau + eps)/c0 + eps + tau <= box.Z   (and high, wide <= box.Z)          box_bound_prog (nk_box.py's join)
            c0 + d N 2^-30 <= cos(pi d/2N)                                               CosCheck, cos_of_check
  R column  the same against b{i}_Rbar: box.R where that holds, else the value rounded up at three digits (at most 1% above box.R);
            the program's R carries tau at the program's radius, the Lean theorem needs it at res/(1 - q)
  closing   Rbar + (Z - 1) r + C r^2/2 < 0 and Z + C r < 1 with the stored Z, C, r                Nums.check
  field     qbRat <= q < 1, res < (1 - q) eps1                                           qb_le_box, FieldNumsAt
            q is qbRat rounded up at four digits and eps1 = 1.01 res/(1 - q) rounded up, neither is the program's;
            tau is the largest node value of tV (tF) times max(1, (1 - q_node)/(1 - q)): a bound of the program's tau at the radius 1.01 TE_node/(1 - q)
  ydist     the Y parts of the center distances <= yBudgetIJ;  rec_vs_box1 <= box1.r - inf.r
"""
import importlib.util
import json
import math
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "lean" / "DSS" / "NKBoxNumbers.lean"
DATA = ROOT / "solver" / "inner_conv" / "data"
BOXES = {1: (Fraction(0), Fraction(1, 2000)), 2: (Fraction(1, 2000), Fraction(13, 10000)),
         3: (Fraction(13, 10000), Fraction(21, 6250)), 4: (Fraction(21, 6250), Fraction(1, 198))}
KEYS = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
COS_K = 6
OPENS = ("open Set DSS.NKStored DSS.NKCenterData DSS.NKBoxArith DSS.NKNumbers DSS.NKNodes DSS.NKCheb DSS.NKAlgebra "
         "DSS.NKBoxCover DSS.NKBoxAllow DSS.NKBindNums")
MUTATIONS = ("c0", "shift", "q", "eps1", "res", "ydist", "rec", "rho", "high", "progR", "close")
RAISE_MAX = Fraction(1, 100)


def fr(x):
    if isinstance(x, str):
        return Fraction(x)
    return Fraction(x)


def _scale(f, sig):
    e = Decimal(f.numerator).adjusted() - Decimal(f.denominator).adjusted()
    while True:
        s = Fraction(10) ** (sig - 1 - e)
        v = f * s
        if Fraction(10) ** (sig - 1) <= v < Fraction(10) ** sig:
            return s
        e += 1 if v >= Fraction(10) ** sig else -1


def up(x, sig=12):
    f = fr(x)
    if f == 0:
        return f
    s = _scale(abs(f), sig)
    return Fraction(math.ceil(f * s), 1) / s if f > 0 else -Fraction(math.floor(-f * s), 1) / s


def down(x, sig=12):
    f = fr(x)
    if f == 0:
        return f
    s = _scale(abs(f), sig)
    return Fraction(math.floor(f * s), 1) / s if f > 0 else -Fraction(math.ceil(-f * s), 1) / s


def lit(q):
    q = Fraction(q)
    return f"({q.numerator} : ℚ)" if q.denominator == 1 else f"({q.numerator} / {q.denominator} : ℚ)"


def cos_low(theta, k):
    c = 1 - theta ** 2 / 2 - 5 * theta ** 4 / 96
    chain = [c]
    for _ in range(k):
        c = 2 * c * c - 1
        chain.append(c)
    return chain


def invented(i):
    """TEST DATA: invented numbers shaped like box i, NOT from any run of nk_box.py. Used by --selftest only."""
    N = 61
    zs, rs = float(stored()[f"box{i}"]["Z"]), float(stored()[f"box{i}"]["R"])
    nodes = []
    for j in range(N):
        s = 1 + 0.001 * (j % 5)
        nodes.append({"i": j, "own": 0.60 * zs * s, "R": (0.873 if i == 2 else 0.5) * rs * s, "tV": 2.0e-9 * s, "tF": 1.0e-17 * s,
                      "high": 0.50 * zs * s, "wide": 0.10 * zs * s, "q": 0.001 * s, "k": 1.0 + 1e-4 * s, "TE": 3.0e-13 * s,
                      "tE": 1.01 * 3.0e-13 * s / (1 - 0.001 * s),
                      "n": dict(zip(KEYS, [12.0 * s, 1.5 * s, 18.0 * s, 100.0 * s, 150.0 * s, 70.0 * s, 80.0 * s, 15.0 * s,
                                           0.05 * s, 0.02 * s]))})
    return {"format": 1, "box": i, "rho": "41/1024", "e": [str(BOXES[i][0]), str(BOXES[i][1])], "N": N, "nodes": nodes,
            "Z": {"rho": 10.0, "d": 20, "B": 1e10 * zs}, "R": {"rho": 10.0, "d": 20, "B": 1e10 * rs}}


def invented_extra():
    return {"format": 1, "ydist": {"12": 1e-20, "23": 1e-20, "34": 1e-20}, "rec_vs_box1": 1e-14}


def load(data, ids=(1, 2, 3, 4)):
    boxes = {i: json.load(open(Path(data) / f"nk_box_numbers{i}.json")) for i in ids}
    extra = json.load(open(Path(data) / "nk_box_extra.json"))
    return boxes, extra


def stored():
    """box{i}.Z, .R, .r, inf.r and the yBudgets from the generated Lean files (read as text)."""
    import re
    t = (ROOT / "lean" / "DSS" / "NKStored.lean").read_text()
    out = {}
    for name in ("inf", "box1", "box2", "box3", "box4"):
        line = re.search(rf"def {name} : Nums := ⟨(.*)⟩", t).group(1)
        vals = [Fraction(int(a), int(b or 1)) for a, b in re.findall(r"\((\d+)(?: / (\d+))? : ℚ\)", line)]
        out[name] = dict(R=vals[0], Z=vals[1], C=vals[2], r=vals[3])
    c = (ROOT / "lean" / "DSS" / "NKCenterData.lean").read_text()
    s = (ROOT / "lean" / "DSS" / "NKStored.lean").read_text()
    for ab in ("12", "23", "34"):
        d = re.search(rf"def delta{ab} : ℚ := \((\d+)(?: / (\d+))? : ℚ\)", s)
        g = re.search(rf"def gap{ab} : ℚ := \((\d+)(?: / (\d+))? : ℚ\)", c)
        out["yBudget" + ab] = Fraction(int(d.group(1)), int(d.group(2) or 1)) - Fraction(int(g.group(1)), int(g.group(2) or 1))
    return out


class Fail(Exception):
    pass


def derive(boxes, extra, mutate=None):
    """the exact rationals of the Lean file, and the checks."""
    st = stored()
    rho = Fraction(41, 1024)
    res, fails = {}, []

    def need(name, ok):
        if not ok:
            fails.append(name)

    for i, b in boxes.items():
        assert b["format"] == 1 and b["box"] == i and Fraction(b["rho"]) == rho, f"box {i}: format"
        lo, hi = BOXES[i]
        assert [Fraction(v) for v in b["e"]] == [lo, hi], f"box {i}: e"
        nodes = b["nodes"]
        assert len(nodes) == b["N"], f"box {i}: node count"
        assert sorted(v["i"] for v in nodes) == list(range(b["N"])), f"box {i}: node indices"
        mx = lambda key: max(up(v[key]) for v in nodes)
        r = dict(N=b["N"], lo=lo, hi=hi)
        K = mx("k")
        rs = max(up(v["TE"]) for v in nodes)
        n0 = {k: max(up(v["n"][k]) for v in nodes) for k in KEYS}

        def field(eps1):
            a = rho * eps1
            fa = 1 + Fraction(101, 100) * a
            Wb = n0["W"] * fa if mutate != "ball" else n0["W"]
            Zb = n0["Z"] + K / rho * n0["W"] * Fraction(101, 100) * a if mutate != "ball" else n0["Z"]
            Pb = n0["P"] + Fraction(1, 2) * hi * rho * (Zb - n0["Z"]) * (Zb + n0["Z"])
            Eb = n0["E"] + 2 * eps1
            qbr = (1 + hi / (1 - hi) * rho * Eb) * (Fraction(1, 2) * hi * rho * K * (1 / (1 - rho * eps1)) * Zb * Wb) + hi / (1 - hi) * rho * (Pb + 2 * Eb)
            return dict(Wb=Wb, Zb=Zb, Pb=Pb, Eb=Eb, qb=qbr)

        eps1, f = Fraction(0), field(Fraction(0))
        q = up(f["qb"], 4)
        for _ in range(8):          # qb depends on eps1, weakly
            if not q < 1:
                break
            wanted = up(Fraction(101, 100) * rs / (1 - q), 6)
            if wanted == eps1:
                break
            eps1, f = wanted, field(wanted)
            q = up(f["qb"], 4)
        if mutate == "q":
            q = mx("q")
        if mutate == "eps1":
            eps1 = mx("tE")
            f = field(eps1)
        lam = {v["i"]: max(Fraction(1), (1 - down(v["q"])) / (1 - q)) if q < 1 else Fraction(1) for v in nodes}
        for kind, claim in (("Z", st[f"box{i}"]["Z"]), ("R", st[f"box{i}"]["R"])):
            ell = b[kind]
            vr, d, B = up(ell["rho"]), int(ell["d"]), up(ell["B"])
            m = mx("own") if kind == "Z" else mx("R")
            key = "tV" if kind == "Z" else "tF"
            tau = max(up(fr(v[key]) * lam[v["i"]]) for v in nodes)
            eps = 2 * B * (1 / vr) ** d / (vr - 1)
            theta = Fraction(31416, 10000) * d / (2 * b["N"]) / 2 ** COS_K
            chain = cos_low(theta, COS_K)
            allow = Fraction(d * b["N"], 2 ** 30)
            c = down(chain[-1] - allow)
            if mutate == "eps":
                eps = eps / 1000
            if mutate == "tau":
                tau = Fraction(0)
            if mutate == "cos":
                c = Fraction(1)
            if mutate == "c0":
                c = up(chain[-1])
            # NKBoxStep's node shift, which nk_box.py's allowance dN 2^-30 replaces
            shift = Fraction(1, 2 ** 31) * B / ((vr + 1 / vr) / 2 - 1) if mutate == "shift" else Fraction(0)
            need(f"box{i} {kind}: 0 < d < N <= 1000", 0 < d < b["N"] <= 1000)
            need(f"box{i} {kind}: angle", theta <= 1 and 2 ** COS_K * theta <= 3 and all(v >= 0 for v in chain))
            need(f"box{i} {kind}: c0 + dN 2^-30 <= cosLow", c + allow <= chain[-1] or mutate == "cos")
            need(f"box{i} {kind}: c0 + dN 2^-30 <= cos", float(c + allow) <= math.cos(math.pi * d / (2 * b["N"])) + 1e-15 or mutate == "cos")
            need(f"box{i} {kind}: 0 < c0", c > 0)
            val = (m + shift + tau + eps) / c + eps + tau if c > 0 else claim + 1
            bound, name = claim, "stored"
            if kind == "R":
                if val > claim and mutate != "progR":
                    bound, name = up(val, 3), "raised"
                    need(f"box{i} R: raise {float(val / claim - 1):+.2%} <= +{float(RAISE_MAX):.0%}", val <= (1 + RAISE_MAX) * claim)
                if mutate == "close":
                    bound, name = 100 * claim, "raised"
                n = st[f"box{i}"]
                margin = -(bound + (n["Z"] - 1) * n["r"] + n["C"] * n["r"] ** 2 / 2)
                need(f"box{i}: Rbar + (Z - 1) r + C r^2/2 < 0 (Rbar = {float(bound):.6g})", margin > 0)
                need(f"box{i}: Z + C r < 1", n["Z"] + n["C"] * n["r"] < 1)
                r["close"] = dict(Rbar=bound, raised=bound != claim, excess=val / claim - 1, margin=margin,
                                  zcr=n["Z"] + n["C"] * n["r"])
            need(f"box{i} {kind}: val {float(val):.6g} <= {name} {float(bound):.6g}", val <= bound)
            r[kind] = dict(rho=vr, d=d, B=B, m=m, tau=tau, eps=eps, c0=c, val=val, claim=claim)
        hi_, wi_ = mx("high"), mx("wide")
        if mutate == "high":
            hi_ = hi_ * 100
        need(f"box{i}: high {float(hi_):.6g} <= box.Z", hi_ <= st[f"box{i}"]["Z"])
        need(f"box{i}: wide {float(wi_):.6g} <= box.Z", wi_ <= st[f"box{i}"]["Z"])
        r["high"], r["wide"] = hi_, wi_
        if mutate == "res":
            rs = rs * 10 ** 6
        if mutate == "rho":
            eps1 = Fraction(1000, 1)
        need(f"box{i}: rho eps1 < 1", rho * eps1 < 1)
        need(f"box{i}: qb {float(f['qb']):.6g} <= q {float(q):.6g}", f["qb"] <= q)
        need(f"box{i}: q < 1", q < 1)
        need(f"box{i}: res < (1 - q) eps1", rs < (1 - q) * eps1)
        r["field"] = dict(K=K, eps1=eps1, q=q, res=rs, **f)
        res[i] = r
    yb = {}
    for ab in ("12", "23", "34"):
        y = up(extra["ydist"][ab])
        if mutate == "ydist":
            y = y * 10 ** 6
        need(f"ydist{ab} {float(y):.3g} <= yBudget{ab} {float(st['yBudget' + ab]):.3g}", y <= st["yBudget" + ab])
        yb[ab] = y
    rec = up(extra["rec_vs_box1"])
    if mutate == "rec":
        rec = rec * 10 ** 6
    need(f"rec_vs_box1 {float(rec):.3g} <= box1.r - inf.r {float(st['box1']['r'] - st['inf']['r']):.3g}",
         rec <= st["box1"]["r"] - st["inf"]["r"])
    res["ydist"], res["rec"] = yb, rec
    return res, fails


def render(res):
    ids = sorted(k for k in res if isinstance(k, int))
    o = []
    w = o.append
    w("import DSS.NKBindNums\nimport DSS.NKBoxAllow\nimport DSS.NKStored\nimport DSS.NKCenterData\n")
    names = "{1..4}" if ids == [1, 2, 3, 4] else "{" + ",".join(map(str, ids)) + "}"
    w(f"/-!\nGenerated by `lean/tools/gen_nk_box_numbers.py` from `solver/inner_conv/data/nk_box_numbers{names}.json` and `nk_box_extra.json`; do not edit.")
    if names != "{1..4}":
        w(f"**Only box{'es' if len(ids) > 1 else ''} {', '.join(map(str, ids))}**: the other numbers of the four boxes are not in this file.")
    w("Every number is the maximum over the nodes of a box (or the minimum for lower bounds), read exactly and rounded outward to 12 digits.")
    w("For each box and column kind (`Z`: the near columns of `1 − X′F′`, `R`: `X′F`) the kernel checks")
    w("`(m + τ + ε)/c₀ + ε + τ ≤ box.Z` (resp. `b{i}_Rbar`) with `c₀ + dN·2⁻³⁰ ≤ cos(πd/2N)` (`NKBindNums.CosCheck`), the formula of the")
    w("program's join (`NKBoxAllow.box_bound_prog`), with `ε = 2Bϱ^{-d}/(ϱ−1)`; for the field the numbers of `FieldNumsAt`: `qbRat ≤ q < 1` and")
    w("`res < (1 − q) ε₁`; and the Y parts of the center distances against the budgets of `NKCenterData`.")
    raised = [i for i in ids if res[i]["close"]["raised"]]
    if raised:
        pct = " and ".join(f"{float(100 * res[i]['close']['excess']):+.2f}%" for i in raised)
        w(f"`b{{i}}_Rbar` is above `box.R` in box{'es' if len(raised) > 1 else ''} {' and '.join(map(str, raised))}: the program's R carries τ at the program's radius, "
          f"the Lean theorem needs it at res/(1 − q), hence {pct}.")
    w("`b{i}_nums` holds `b{i}_Rbar` with the stored Z, C, r, and `b{i}_close` checks its closing inequalities.")
    w("What a theorem here does not say is in the docstring of its definition.\n-/\n")
    w(f"namespace DSS.NKBoxNumbers\n\n{OPENS}\n")
    for i in ids:
        r = res[i]
        p = f"b{i}_"
        w(f"/-! ### Box {i}: e in [{r['lo']}, {r['hi']}] -/\n")
        w(f"def {p}N : ℕ := {r['N']}\n")
        for kind in ("Z", "R"):
            k = r[kind]
            q = f"{p}{kind}_"
            what = "near columns of 1 − X′F′ (max over the nodes of `own`)" if kind == "Z" else "X′F (max over the nodes of `R`)"
            w(f"/-- Box {i}, {what}: degree `d`, ellipse parameter `ϱ`, bound `B` on it, node maximum `m`. -/")
            w(f"def {q}d : ℕ := {k['d']}\ndef {q}rho : ℚ := {lit(k['rho'])}\ndef {q}B : ℚ := {lit(k['B'])}\ndef {q}m : ℚ := {lit(k['m'])}")
            tname = "tV" if kind == "Z" else "tF"
            w(f"/-- The largest node value of `{tname}` times `max(1, (1 − q_node)/(1 − q))`: a bound of the program's `τ` at the radius `1.01 TE_node/(1 − q)`")
            w(f"(`τ` is affine in the radius with nonnegative coefficients; **not proved in Lean**). -/")
            w(f"def {q}tau : ℚ := {lit(k['tau'])}")
            w(f"def {q}eps : ℚ := 2 * {q}B * (1 / {q}rho) ^ {q}d / ({q}rho - 1)")
            w(f"/-- A lower bound of `cos(πd/2N) − dN·2⁻³⁰`. -/\ndef {q}c0 : ℚ := {lit(k['c0'])}\n")
            w(f"theorem {q}cos : CosCheck {p}N {q}d {COS_K} {q}c0 := by")
            w(f"  unfold CosCheck")
            w(f"  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, fun j hj => ?_, ?_⟩")
            w(f"  · exact (show ∀ j < {COS_K + 1}, 0 ≤ cosLow (thetaOf {p}N {q}d {COS_K}) j by decide +kernel) j (Nat.lt_succ_of_le hj)")
            w(f"  · rw [show ((2 : ℚ) ^ (-30 : ℤ)) = 1 / 2 ^ 30 by norm_num]; decide +kernel\n")
            w(f"/-- The value `(m + τ + ε)/c₀ + ε + τ` of the program's join (with `τ` the frozen-`H` gap at both ends). -/")
            w(f"def {q}val : ℚ := ({q}m + {q}tau + {q}eps) / {q}c0 + {q}eps + {q}tau\n")
            if kind == "Z":
                w(f"theorem {q}val_le : {q}val ≤ box{i}.Z := by decide +kernel\n")
            else:
                cl = r["close"]
                if cl["raised"]:
                    w(f"/-- The bound of `X′F` that the Lean theorem needs: the value above rounded up at three digits, {float(100 * cl['excess']):+.2f}% above `box{i}.R`. -/")
                    w(f"def {p}Rbar : ℚ := {lit(cl['Rbar'])}")
                else:
                    w(f"/-- The bound of `X′F` that the Lean theorem needs: the stored `box{i}.R` holds it. -/")
                    w(f"def {p}Rbar : ℚ := box{i}.R")
                w(f"theorem {q}val_le : {q}val ≤ {p}Rbar := by decide +kernel\n")
                if cl["raised"]:
                    w(f"/-- The program's R does not hold the value. -/")
                    w(f"theorem {p}control_program_R : ¬ {q}val ≤ box{i}.R := by decide +kernel\n")
            w(f"/-- The statement of the node step for a function `f` analytic on `Ell ϱ` with the bound `B` and the node values `m + τ`. -/")
            w(f"theorem {q}bound {{V : Type*}} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {{f : ℂ → V}}")
            w(f"    (hf : DifferentiableOn ℂ f (Ell ({q}rho : ℝ))) (hB : ∀ w ∈ Ell ({q}rho : ℝ), ‖f w‖ ≤ ({q}B : ℝ))")
            w(f"    (hnode : ∀ j < {p}N, ‖f (rnode {p}N j : ℂ)‖ ≤ (({q}m + {q}tau : ℚ) : ℝ)) {{x : ℝ}} (hx : |x| ≤ 1) :")
            w(f"    ‖f (x : ℂ)‖ ≤ (({q}val - {q}tau : ℚ) : ℝ) := by")
            w(f"  have hr : (1 : ℝ) < ({q}rho : ℝ) := by norm_num [{q}rho]")
            w(f"  have hc0 : (0 : ℝ) < ({q}c0 : ℝ) := by exact_mod_cast (show (0 : ℚ) < {q}c0 by decide +kernel)")
            w(f"  have hε : 2 * ({q}B : ℝ) * (({q}rho : ℝ)⁻¹) ^ {q}d / (({q}rho : ℝ) - 1) ≤ ({q}eps : ℝ) := by")
            w(f"    refine le_of_eq ?_; unfold {q}eps; push_cast; ring")
            w(f"  have h := box_bound_prog (by norm_num [{p}N]) (by norm_num [{p}N]) (by norm_num [{p}N, {q}d]) (by norm_num [{q}d])")
            w(f"    hr hf hB hnode hc0 (cos_of_check {q}cos) hε hx")
            w(f"  have e : (({q}val - {q}tau : ℚ) : ℝ) = ((({q}m + {q}tau : ℚ) : ℝ) + ({q}eps : ℝ)) / ({q}c0 : ℝ) + ({q}eps : ℝ) := by")
            w(f"    unfold {q}val; push_cast; ring")
            w(f"  rw [e]; exact h\n")
        cl = r["close"]
        w(f"/-- Box {i}'s certificate numbers with `{p}Rbar`; the stored Z, C, r. -/")
        w(f"def {p}nums : Nums := {{ box{i} with R := {p}Rbar }}")
        w(f"/-- The margin `−(Rbar + (Z − 1) r + C r²/2)` is {float(cl['margin']):.4g}, and `Z + C r` is {float(cl['zcr']):.6f}. -/")
        w(f"theorem {p}close : {p}nums.check := by decide +kernel\n")
        w(f"def {p}high : ℚ := {lit(r['high'])}\ndef {p}wide : ℚ := {lit(r['wide'])}")
        w(f"theorem {p}high_le : {p}high ≤ box{i}.Z := by decide +kernel\ntheorem {p}wide_le : {p}wide ≤ box{i}.Z := by decide +kernel\n")
        f = r["field"]
        w(f"/-- Box {i}, the numbers of `FieldNumsAt`: `K/ρ` bounds `‖B(ω)‖`, `ε₁` the radius of the ball of `E`, `res` bounds `‖Φ(E₁;x) − E₁‖` on the ball of `x`,")
        w(f"`Wb Zb Pb Eb` bound the fields on the ball of `E` (the program's norms enlarged by the radius: `W·(1 + 1.01ρε₁)` etc.; **the enlargement of")
        w(f"`Z` and `P` is not proved in Lean**). `q` is `qbRat` rounded up at four digits and `ε₁ = 1.01 res/(1 − q)` rounded up. -/")
        w(f"def {p}rhoQ : ℚ := (41 / 1024 : ℚ)\ndef {p}eMax : ℚ := {lit(r['hi'])}")
        for nm, key in (("K", "K"), ("eps1", "eps1"), ("q", "q"), ("res", "res"), ("Wb", "Wb"), ("Zb", "Zb"), ("Pb", "Pb"), ("Eb", "Eb")):
            w(f"def {p}{nm} : ℚ := {lit(f[key])}")
        w(f"\ntheorem {p}q_lt : {p}q < 1 := by decide +kernel")
        w(f"theorem {p}rho_eps : {p}rhoQ * {p}eps1 < 1 := by decide +kernel")
        w(f"theorem {p}qb_le : qbRat {p}rhoQ {p}eMax {p}K {p}Wb {p}Zb {p}Pb {p}Eb {p}eps1 ≤ {p}q := by decide +kernel")
        w(f"theorem {p}res_lt : {p}res < (1 - {p}q) * {p}eps1 := by decide +kernel\n")
        w(f"/-- The clause `∀ e' ∈ P, qb ρ e' K Wb Zb Pb Eb ε₁ ≤ q` of `FieldNumsAt` for `P = [{r['lo']}, {r['hi']}]`. -/")
        w(f"theorem {p}qb_box {{ρ : ℝ}} [Fact (0 < ρ)] (hρ : ρ = (({p}rhoQ : ℚ) : ℝ)) {{e' : ℝ}} (h0 : 0 ≤ e') (h1 : e' ≤ (({p}eMax : ℚ) : ℝ)) :")
        w(f"    qb ρ e' ({p}K : ℝ) ({p}Wb : ℝ) ({p}Zb : ℝ) ({p}Pb : ℝ) ({p}Eb : ℝ) ({p}eps1 : ℝ) ≤ ({p}q : ℝ) :=")
        w(f"  qb_le_box hρ (by norm_num [{p}eMax]) (by norm_num [{p}eMax]) (by norm_num [{p}K]) (by norm_num [{p}Wb]) (by norm_num [{p}Zb])")
        w(f"    (by norm_num [{p}Pb]) (by norm_num [{p}Eb]) (by norm_num [{p}eps1]) {p}rho_eps {p}qb_le h0 h1\n")
    w("/-! ### The Y parts of the center distances and the record against box 1 -/\n")
    for ab in ("12", "23", "34"):
        w(f"/-- A bound of `‖Y(box {ab[0]} at its right end) − Y(box {ab[1]} at its left end)‖` (weights `ρ^j`), the `yGap{ab}` of `certificate_poly_numbers`. -/")
        w(f"def yDist{ab} : ℚ := {lit(res['ydist'][ab])}\ntheorem yDist{ab}_le : yDist{ab} ≤ yBudget{ab} := by decide +kernel\n")
    w("/-- A bound of the distance of the D = ∞ record's center from box 1's center at e = 0. -/")
    w(f"def recDist : ℚ := {lit(res['rec'])}\ntheorem recDist_le : recDist ≤ box1.r - inf.r := by decide +kernel\n")
    w("end DSS.NKBoxNumbers")
    return "\n".join(o) + "\n"


CHUNK = 20


def review_files(text, errors):
    """Axioms file and MustFail files (CHUNK theorems each, below Lean's cap of 100 errors) for the theorems of the generated
    NKBoxNumbers.lean, same scheme as make_mustfail_leansmooth.py. `errors` lists the error count of each MustFail file."""
    spec = importlib.util.spec_from_file_location("mfm", ROOT / "lean" / "review" / "make_mustfail_leanmap.py")
    mfm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mfm)
    head = ["import DSS.NKBoxNumbers", "", OPENS, ""]
    ax = head + ["/-!", "Axioms of the theorems of `DSS/NKBoxNumbers.lean` (#1329, leansmooth, proof/FORMAL.md row 75). From `lean/`:", "",
                 "    lake env lean review/Axioms_leansmoothnum.lean", "", "Made by `tools/gen_nk_box_numbers.py --review`.", "-/", "", "namespace DSS.NKBoxNumbers", ""]
    wrongs = []
    for it in mfm.items(text):
        w = mfm.wrong(it)
        if w:
            ax.append(f"#print axioms {w[0]}")
            wrongs.append(w[1])
    ax += ["", "end DSS.NKBoxNumbers", ""]
    files = []
    parts = [wrongs[i:i + CHUNK] for i in range(0, len(wrongs), CHUNK)]
    for k, part in enumerate(parts):
        name = "MustFail_leansmoothnum" + ("" if k == 0 else f"_{k + 1}")
        err = errors[k] if k < len(errors) else "0"
        mf = head + ["/-!", "#1329 (leansmooth, row 75): for theorems of `DSS/NKBoxNumbers.lean` a copy `wrong_<name>` whose conclusion is replaced by `¬ P`.",
                     "This file must NOT compile. From `lean/`:", "", f"    lake env lean review/{name}.lean     -- exit 1, with {err} errors", "",
                     "Made by `tools/gen_nk_box_numbers.py --review`.", "-/", "", "namespace DSS.NKBoxNumbers", ""] + part + ["", "end DSS.NKBoxNumbers", ""]
        files.append((name, "\n".join(mf)))
    return "\n".join(ax), files, len(wrongs)


def run(data, mutate=None, ids=(1, 2, 3, 4)):
    boxes, extra = load(data, ids)
    res, fails = derive(boxes, extra, mutate)
    return render(res), fails


def selftest(lean=False):
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        for i in range(1, 5):
            json.dump(invented(i), open(Path(d) / f"nk_box_numbers{i}.json", "w"))
        json.dump(invented_extra(), open(Path(d) / "nk_box_extra.json", "w"))
        text, fails = run(d)
        print("selftest (INVENTED numbers):", "ok" if not fails else f"FAIL {fails}")
        bad += bool(fails)
        for m in MUTATIONS:
            _, f2 = run(d, m)
            print(f"  --mutate={m}: {'caught' if f2 else 'NOT CAUGHT'}")
            bad += not f2
        if lean:
            import subprocess
            p = Path("/tmp/NKBoxNumbers_TEST_invented.lean")
            p.write_text(text)
            r = subprocess.run(["lake", "env", "lean", str(p)], cwd=ROOT / "lean")
            print("lean exit", r.returncode)
            bad += r.returncode != 0
    return 1 if bad else 0


def main():
    a = sys.argv[1:]
    data = DATA
    for v in a:
        if v.startswith("--data"):
            data = Path(a[a.index(v) + 1]) if v == "--data" else Path(v.split("=", 1)[1])
    if "--selftest" in a:
        return selftest("--lean" in a)
    mutate = next((v.split("=", 1)[1] for v in a if v.startswith("--mutate=")), None)
    ids = next((sorted(int(i) for i in v.split("=", 1)[1].split(",")) for v in a if v.startswith("--boxes=")), [1, 2, 3, 4])
    assert set(ids) <= set(BOXES) and len(set(ids)) == len(ids), f"--boxes: {ids}"
    try:
        text, fails = run(data, mutate, ids)
    except FileNotFoundError as err:
        print(f"no data: {err} (nk_box.py has to write nk_box_numbers{{1..4}}.json and nk_box_extra.json)")
        return 2
    for f in fails:
        print("FAIL:", f)
    for i, r in derive(*load(data, ids), mutate)[0].items():
        if isinstance(i, int):
            cl = r["close"]
            print(f"box {i}: Rbar {float(cl['Rbar']):.6g} ({'raised' if cl['raised'] else 'stored'}), X'F value {float(100 * cl['excess']):+.2f}% "
                  f"against box.R, closing margin {float(cl['margin']):.4g}, Z + C r {float(cl['zcr']):.6f}")
    if "--review" in a:
        errors = next((v.split("=", 1)[1] for v in a if v.startswith("--errors=")), "0").split(",")
        ax, files, n = review_files(text, errors)
        (ROOT / "lean" / "review" / "Axioms_leansmoothnum.lean").write_text(ax)
        for name, mf in files:
            (ROOT / "lean" / "review" / f"{name}.lean").write_text(mf)
        print(f"wrote the review files for {n} theorems: Axioms_leansmoothnum and {len(files)} MustFail files")
        return 0
    if "--check" in a:
        ok = not fails and OUT.exists() and OUT.read_text() == text
        print("ok" if ok else "FAIL: differs or an inequality fails")
        return 0 if ok else 1
    if fails:
        return 1
    OUT.write_text(text)
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
