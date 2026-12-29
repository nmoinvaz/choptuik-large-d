#!/usr/bin/env python3
"""#1329 (leancap, row 146): a check of the statement of `lean/DSS/NKHypNodes3.lean` (`box_certificate_nodes3`) that shares only the statement with the Lean.
Pure Python (no numpy); `grow`, `slope`, `curvature` are the text of solver/inner_conv/nk_point.py run on scalars; the Lean's `growStep`, `growG`, `slopeG` and `harith` are written out
again below from their statements (NKMajorantGrow, NKHypCurv3, NKMajorantSlope, NKHypNodes3). Floats for `exp`; no fractions are needed, the controls are 1/1000 and the slack of the program is 1e-12.

    python3 review/check_leancap.py                  exit 0
    python3 review/check_leancap.py --mutate=NAME    exit 1, for each NAME in
                                                     C_low test_fail s0_big s1_big sup_small lean_sorry lean_old_curv lean_dup
    python3 review/check_leancap.py --box5=DIR       the same numbers on the stored samples s61_<i>.npz of box 5 (needs numpy: ~/venv/bin/python3); prints the finding of `nodes`, exit 0

  text    nk_point.py `curvature` is what the Lean says: `grow(n, rf, e0, y1 = r2, k = 1/(1 - r2/w0))`, `sup = XA k G`, `s0 = XA G (1 - 1e-12)`, `s1 = XA slope`, `C = 2 (sup - s0 - x s1)/(x - r)^2`, x > 2 r;
          the Lean's `harith` reads `2 * (Sup - s0 - t * s1) / (t - n.r) ^ 2 <= n.C`.
  tests   planted nodes (the numbers of box 5's node 0, scaled by up to 1% from node to node): the program's `grow` accepts each, and the Lean's `htest` (`growStep g t D <= D`, D = the program's d) holds for it.
          A node whose norms are 3 times too large is refused by `grow` and by `htest` (`--mutate=test_fail` takes it for accepted).
  harith  at one node with its own norms: the Lean's `Sup`, `s0`, `s1` of `hSup`, `hs0`, `hs1` are at most the program's (`sup`, `s0`, `s1`), so the Lean's threshold is at most the program's C; a C one part
          in 1000 below the program's is refused (`--mutate=C_low`: the threshold is compared with 0.999 C and the check that it holds fails; `s0_big`, `s1_big`, `sup_small` break `hs0`, `hs1`, `hSup`).
  nodes   the program's `join` takes C = max over the nodes of `curvature` at each node's own norms; `hcurv_of_nodes6` has ONE `g` (`hgY` ... `hgE`: g >= the box's `n.fld`, which are maxima over the nodes),
          `n.ell.XA`, `g.w = wlow` (a minimum), `hemax` (a maximum). On the planted nodes the Lean's threshold at the componentwise extremes is above the program's C: FINDING, printed, ratio checked > 1.
          Taking `join`'s C from `curvature` at those extremes (one call, in nk_box.py) makes the Lean's threshold at most it: checked.
  point   D = infinity (e = 0, tau = 0, one center): the program's `grow` accepts a planted center (Y = 12.3, E = Y^2/2, c = exp(rho E/2)), the Lean's `htest`, `hSup`, `hs0`, `hs1` hold with the program's d, the
          threshold of `harith` is at most the program's C, and 0.999 C is refused (`--mutate=C_low` also breaks this check).
  lean    no sorry, axiom, native_decide in NKHypNodes3.lean; the old `hcurv_of_nodes` and the nodes2 names `xa0`, `hnumXA`, `hnodeXAW`, `xaW` are not in it (`--mutate=lean_old_curv`, `lean_dup`).
"""
import math
import re
import sys
import textwrap
import types
from fractions import Fraction
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
BOX5 = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--box5=")), None)
ROOT = Path(__file__).resolve().parents[2]
fails = []
RHO = 41 / 1024


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


SRC = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text()


def load_program():
    ns = {"np": type("NP", (), {"exp": staticmethod(math.exp), "inf": math.inf, "geomspace": staticmethod(lambda a, b, n: [a * (b / a) ** (i / (n - 1)) for i in range(n)])}), "CUT": None, "mutate": None}
    exec(SRC[SRC.index("def grow("):SRC.index("\n\n\nclass Exact")], ns)
    cu = SRC[SRC.index("    def curvature(s, r, XA, n, w0, e0):"):SRC.index("\n\ndef main():")]
    exec(textwrap.dedent(cu), ns)
    return ns["grow"], ns["slope"], ns["curvature"], cu


grow, slope, curvature, CUTEXT = load_program()
S = types.SimpleNamespace(rf=RHO)


# ---- the Lean's statements, written out again
class G:
    """GrowNums"""
    def __init__(s, Y, c, Z, E, e, w, eta, dE=0.0, gH=1.0, r=RHO):
        s.Y, s.c, s.Z, s.E, s.e, s.w, s.eta, s.dE, s.gH, s.r = Y, c, Z, E, e, w, eta, dE, gH, r; s.tau = e / (1 - e)


def lean_step(g, t, d):
    y = g.Y + t; k = 1 / (1 - t / g.w); W = g.c * (math.exp(g.r * d / 2) * y - g.Y); Z = k * (g.Z + W / g.r)
    p = lambda y_, z_: (y_ * y_ + g.e * g.r * z_ * z_) / 2
    maj = lambda y_, z_, E_: p(y_, z_) + g.tau * g.r * E_ * (p(y_, z_) + E_)
    return g.dE + g.gH * (maj(y, Z, g.E + d) - maj(g.Y, g.Z, g.E)) + g.eta


def lean_growG(c0, Y0, Z0, G0, rho, th, t, D):
    return G0 + (c0 * math.exp(rho * D / 2)) * ((1 - th * t) ** -1 * (Z0 + (c0 * (math.exp(rho * D / 2) * (Y0 + t) - Y0)) / rho)) - c0 * Z0


def lean_slopeG(Y, c, Z, E, rho, e, tau, w, G):
    f = 1 + tau * rho * E; z = Z / w + c / rho; zE = c * Y / 2
    q = tau * rho * ((Y * Y + e * rho * Z * Z) / 2 + 2 * E) + f * e * rho * Z * zE
    return G / w + c * rho * (f * (Y + e * rho * Z * z) / (1 - q)) / 2 * Z + c * (z + zE * (f * (Y + e * rho * Z * z) / (1 - q))) if q < 1 else 0.0


def lean_threshold(g, Gn, t, D, XA, rt):
    """`Sup`, `s0`, `s1` at their least values allowed by hSup, hs0, hs1 and the threshold of `harith`; D with growStep <= D"""
    Sup = XA * ((1 - 1 / g.w * t) ** -1 * lean_growG(g.c, g.Y, g.Z, Gn, g.r, 1 / g.w, t, D)); s0 = XA * Gn; s1 = XA * lean_slopeG(g.Y, g.c, g.Z, g.E, g.r, g.e, g.tau, g.w, Gn)
    return 2 * (Sup - s0 - t * s1) / (t - rt) ** 2, Sup, s0, s1


NAMES = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
BASE = dict(zip(NAMES, [12.581797409211545, 1.5142737704718647, 12.792730719073429, 83.84539657882334, 86.92756442960723, 51.40101478246729, 53.08256496570123, 12.598576513735958, 0.01945046506777355, 0.011577165656259627]))
BXA, BW0, BE0 = 628802.7953054894, 3.690998006789617, 0.005780709529782019        # box 5, node 0 (nk_box.py sample)
RT = 1e-11


def node_numbers(u, big=1.0):
    """the planted node: base numbers scaled up by `u` (the nodes differ by up to 1%); `big` scales the norms of a node that grow refuses"""
    sc = (1 + 0.01 * u) * big
    n = {k: v * sc for k, v in BASE.items()}
    return dict(n=n, XA=BXA * (1 + 0.003 * u), w0=BW0 * (1 - 0.002 * u), e=BE0 * (1 + 0.02 * u))


def program_C(v, r=RT):
    return curvature(S, r, v["XA"], v["n"], v["w0"], v["e"])


def lean_side(v, C_prog_x, r=RT, ext=None):
    """the Lean's hypotheses at the argmin x of the program, with g = the node's own numbers (or the extremes `ext`)"""
    x = C_prog_x
    n = (ext or v)["n"]; e = (ext or v)["e"]; w0 = (ext or v)["w0"]; XA = (ext or v)["XA"]
    k = 1 / (1 - x / w0)
    out = grow(n, RHO, e, y1=x, k=k)
    if out is None: return None
    d = out["E"] / (1 + 1e-12) - n["E"]
    base_step = G(n["Y"], n["c"], n["Z"], n["E"], e, w0, 0.0); base_step.eta = 1e-12 * ((n["Y"] ** 2 + e * RHO * n["Z"] ** 2) / 2 + (e / (1 - e)) * RHO * n["E"] * ((n["Y"] ** 2 + e * RHO * n["Z"] ** 2) / 2 + n["E"]))
    g = base_step
    thr, Sup, s0, s1 = lean_threshold(g, n["G"], x, d, XA, r)
    return dict(g=g, d=d, thr=thr, Sup=Sup, s0=s0, s1=s1, test=lean_step(g, x, d) <= d * (1 + 1e-15), x=x, XA=XA)


# ---------------------------------------------------------------- text
def check_text():
    need = ['g = grow(n, s.rf, e0, y1=r2, k=k) if k < np.inf else None; return XA * k * g["G"] if g else np.inf', 's0, s1 = (0.0, 0.0) if CUT else (XA * n["G"] * (1 - 1e-12), XA * slope(n, s.rf, e0, w0) * (2 if mutate == "slope" else 1))',
            "f = (4 if CUT else 2) / (100 if mutate == \"C_low\" else 1)", "f * (sup(x) - s0 - x * s1) / (x - r) ** 2 if x > 2 * r else np.inf", "k = 1 / (1 - r2 / w0) if r2 < 0.99 * w0 else np.inf"]
    check("text: `curvature` is `sup = XA k G` of grow at y1 = r2, `s0 = XA G`, `s1 = XA slope`, `2 (sup - s0 - x s1)/(x - r)^2`", all(s in CUTEXT for s in need), "missing " + str([s for s in need if s not in CUTEXT]))
    nodes3 = (ROOT / "lean" / "DSS" / "NKHypNodes3.lean").read_text()
    body = re.sub(r"\s+", " ", nodes3)
    want = ["(harith : 2 * (Sup - s0 - t * s1) / (t - n.r) ^ 2 ≤ n.C)", "(hs0 : s0 ≤ (n.ell.XA : ℝ) * Gn)", "(hs1 : s1 ≤ (n.ell.XA : ℝ) * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)",
            "(hSup : (n.ell.XA : ℝ) * ((1 - 1 / g.w * (t : ℝ))⁻¹ * growG g.c g.Y g.Z Gn ρ (1 / g.w) t D) ≤ Sup)", "(htest : growStep g t D ≤ D)", "(hgH : (g.gH : ℝ) = 1)", "(hgr : (g.r : ℝ) = ρ)"]
    check("text: the Lean's harith, hs0, hs1, hSup, htest, hgH, hgr are the formulas used here", all(s in body for s in want), "missing " + str([s for s in want if s not in body]))


# ---------------------------------------------------------------- tests
def check_tests():
    ok = bad = 0
    for u in (0.0, 0.3, 0.6, 1.0):
        v = node_numbers(u); C, x = program_C(v); r = lean_side(v, x)
        if r and r["test"]: ok += 1
        else: bad += 1
    check("tests: grow accepts the planted nodes and the Lean's `htest` (growStep <= D at the program's d, t = argmin x) holds for each", ok == 4 and bad == 0, f"{ok} of 4")
    v = node_numbers(0.0, big=3.0); C, x = program_C(v)
    refused_prog = C == math.inf
    refused_lean = True
    if not refused_prog:
        r = lean_side(v, x); refused_lean = r is None or not r["test"]
    v2 = node_numbers(0.0); C2, x2 = program_C(v2)
    if mut("test_fail"): refused_prog = False; refused_lean = False
    check("tests: a node with 3 times the norms is refused (grow returns None, C = infinity)", refused_prog and refused_lean, f"C {C}")


# ---------------------------------------------------------------- harith
def check_harith():
    worst = 0.0; n_ = 0; badh = 0
    for u in (0.0, 0.5, 1.0):
        v = node_numbers(u); C, x = program_C(v); r = lean_side(v, x)
        sup_p = v["XA"] * (1 / (1 - x / v["w0"])) * grow(v["n"], RHO, v["e"], y1=x, k=1 / (1 - x / v["w0"]))["G"]
        s0_p = v["XA"] * v["n"]["G"] * (1 - 1e-12); s1_p = v["XA"] * slope(v["n"], RHO, v["e"], v["w0"])
        thr, Sup, s0, s1 = r["thr"], r["Sup"], r["s0"], r["s1"]
        if mut("s0_big"): s0 *= 1.001
        if mut("s1_big"): s1 *= 1.001
        Sup_min = v["XA"] * ((1 - x / v["w0"]) ** -1 * lean_growG(v["n"]["c"], v["n"]["Y"], v["n"]["Z"], v["n"]["G"], RHO, 1 / v["w0"], x, r["d"]))
        if mut("sup_small"): Sup *= 0.999
        if Sup < Sup_min * (1 - 1e-15): badh += 1
        n_ += 1
        if not (s0 <= v["XA"] * v["n"]["G"] * (1 + 1e-15) and s1 <= v["XA"] * slope(v["n"], RHO, v["e"], v["w0"]) / (1 - 1e-12) * (1 + 1e-15)): badh += 1
        thr = 2 * (Sup - s0 - x * s1) / (x - RT) ** 2
        Ccmp = C * 0.999 if mut("C_low") else C
        if not thr <= Ccmp: badh += 1
        worst = max(worst, thr / C)
        # the program's Sup, s0, s1 bound the Lean's (the Lean's Sup is XA k(t) G(t) of growG at the program's d: at most the program's, which has the factor 1 + 1e-12)
        if not (Sup <= sup_p * (1 + 1e-12) and s0_p >= 0): badh += 1
    check("harith: at each node the Lean's threshold with the node's own norms is at most the program's C, and hs0, hs1, hSup hold", badh == 0, f"{n_} nodes, threshold/C at most {worst:.12f}")
    refused = 0
    for u in (0.0, 0.5, 1.0):
        v = node_numbers(u); C, x = program_C(v); r = lean_side(v, x)
        if not r["thr"] <= C * 0.999: refused += 1
    check("harith: a C one part in 1000 below the program's is refused", refused == 3, f"{refused} of 3")


# ---------------------------------------------------------------- nodes
def extremes(vs):
    return dict(n={k: max(v["n"][k] for v in vs) for k in NAMES}, XA=max(v["XA"] for v in vs), w0=min(v["w0"] for v in vs), e=max(v["e"] for v in vs))


def check_nodes(vs, label):
    Cs = [program_C(v) for v in vs]; Cp = max(c[0] for c in Cs)
    ex = extremes(vs); Cx, xx = program_C(ex)
    r = lean_side(ex, xx, ext=ex)
    ratio = r["thr"] / Cp
    print(f"     {label}: program C = max_i C_i = {Cp:.6e}; Lean's threshold at the box-wide extremes {r['thr']:.6e}; ratio {ratio:.6f}")
    check(f"nodes ({label}): FINDING, the box-wide g of hcurv_of_nodes6 needs a C above the program's max over nodes of curvature at each node's norms", ratio > 1.0 + 1e-9, f"ratio {ratio:.6f}")
    check(f"nodes ({label}): with C = curvature at the extremes (join taking the extremes) the Lean's threshold is met, and 0.999 of it is refused", r["thr"] <= Cx and not r["thr"] <= Cx * 0.999, f"{r['thr'] / Cx:.12f}")
    return ratio


def check_nodes_planted():
    import random
    rnd = random.Random(1329146)
    vs = []
    for _ in range(8):
        u = lambda: rnd.random()
        vs.append(dict(n={k: val * (1 + 0.01 * u()) for k, val in BASE.items()}, XA=BXA * (1 + 0.003 * u()), w0=BW0 * (1 - 0.002 * u()), e=BE0 * (1 + 0.02 * u())))
    check_nodes(vs, "planted, 8 nodes")


def check_box5(dirname):
    import glob
    import numpy as np
    fs = [f for f in glob.glob(dirname + "/s61_*.npz") if f.split("_")[-1][:-4].isdigit()]
    vs = []
    for f in sorted(fs, key=lambda p: int(p.split("_")[-1][:-4])):
        d = np.load(f)
        if "n" in d.files: vs.append(dict(XA=float(d["XA"]), w0=float(d["w0"]), e=float(d["e"]), n=dict(zip(NAMES, map(float, d["n"])))))
    print(f"     box 5: {len(vs)} nodes from {dirname}")
    for r in (1e-11, 1e-8):
        global RT
        RT = r
        check_nodes(vs, f"box 5, r {r:g}")
    import json
    om = [Fraction(v) for v in json.load(open(ROOT / "solver" / "inner_conv" / "data" / "nk_box5.json"))["w"]]
    floor = float(abs(om[0]) - sum(abs(v) for v in om[1:]))
    wmin = min(v["w0"] for v in vs)
    ex = extremes(vs); Cx, xx = program_C(ex)
    ex_floor = dict(ex, w0=floor)
    r = lean_side(ex_floor, xx, ext=ex_floor)
    print(f"     box 5: floor om = {floor:.9f} (the Lean's wlow at most), min over the nodes of w0/k = {wmin:.9f}; at g.w = floor the threshold is {r['thr'] / Cx:.9f} of C at the extremes")
    check("nodes (box 5): the Lean's htest holds at g.w = floor om, below the nodes' w0/k", r is not None and r["test"] and floor <= wmin, f"floor {floor:.9f} <= {wmin:.9f}")


# ---------------------------------------------------------------- point
def check_point():
    Y = 12.3; E = Y * Y / 2; c = math.exp(RHO * E / 2); Z = 80.0
    n = dict(Y=Y, c=c, W=c * Y, Z=Z, G=c * Z, E=E, P=Y * Y / 2, Y1=Y, Z1=0.0, R1=0.0)
    v = dict(n=n, XA=3.0e5, w0=3.8, e=0.0)
    C, x = program_C(v, r=1e-18)
    r = lean_side(v, x, r=1e-18)
    ok = r is not None and r["test"]
    thr = r["thr"] if r else math.inf
    Cc = C * 0.999 if mut("C_low") else C
    check("point: at e = 0 the program's grow accepts the planted center and the Lean's htest holds at its d", ok, f"C {C:.6e}, t {x:.3f}")
    check("point: the Lean's threshold of harith (Sup, s0, s1 as in hSup, hs0, hs1) is at most the program's C at e = 0", ok and thr <= Cc, f"threshold/C {thr / C:.12f}")
    check("point: a C one part in 1000 below the program's is refused at e = 0", ok and not thr <= C * 0.999)


# ---------------------------------------------------------------- lean
def check_lean():
    text = (ROOT / "lean" / "DSS" / "NKHypNodes3.lean").read_text()
    if mut("lean_sorry"): text = text.replace("theorem box_certificate_nodes3", "theorem x_sorry : True := sorry\ntheorem box_certificate_nodes3", 1)
    if mut("lean_old_curv"): text = text.replace("hcurv_of_nodes6", "hcurv_of_nodes")
    if mut("lean_dup"): text += "\n-- (xa0 : ℕ → ℝ)\ntheorem y (hnodeXAW : True) : True := trivial\n"
    code = re.sub(r"--.*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))
    check("lean: no sorry, axiom, native_decide in NKHypNodes3.lean", not re.search(r"\b(sorry|axiom|native_decide)\b", code))
    check("lean: the curvature comes from hcurv_of_nodes6, not from the old hcurv_of_nodes", "hcurv_of_nodes6" in code and not re.search(r"hcurv_of_nodes(?!6)", code))
    need_pt = ["theorem certificate_point_tests", "theorem certificate_inf_tests", "theorem hcur_inf_of_tests", "theorem ballContrC_zero", "theorem fixed_point_majorant_of_c",
               "(hs1 : s1 ≤ XA * slopeG g.Y g.c g.Z g.E ρ g.e g.τ g.w Gn)", "(harith : 2 * (Sup - s0 - (t : ℝ) * s1) / ((t : ℝ) - m.r) ^ 2 ≤ m.C)"]
    check("lean: the point theorems are there, with hs1 on slopeG and harith on m.C", all(w in code for w in need_pt), "missing " + str([w for w in need_pt if w not in code]))
    check("lean: no hypothesis of nodes2 that nodes3 merged (xa0, hnumXA, hnodeXAW, xaW, hr₂w, harith of the old form)", not re.search(r"\b(xa0|hnumXA|hnodeXAW|xaW|hr₂w)\b", code) and "1 / (1 - r₂ / n.fld.wlow)" not in code)


def main():
    check_text(); check_tests(); check_harith(); check_nodes_planted(); check_point(); check_lean()
    if BOX5: check_box5(BOX5)
    if MUT and not fails:
        print("MUTATION NOT DETECTED:", MUT)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
