#!/usr/bin/env python3
"""#1329 (leancurv4, rows 137 to 140): a check of the statements of `lean/DSS/NKHypCurv5.lean` that shares only the statements with the Lean.
Pure Python (no numpy), exact fractions; floats only for `exp` in `grow`.

    python3 review/check_leancurv4.py                   exit 0
    python3 review/check_leancurv4.py --mutate=NAME     exit 1, for each NAME in
                                                        rad_weak d0_half reach_small cheb_bound norm_1000 shift_out lean_sorry hrad_text

  recenter      `recenter`, `fix_dist_le`: maps E -> E1 + s + a (E - E1) of the line with |a| <= q, |s| <= r (the residual `step(0)`), on the ball B(E1, eps1) of the node. E0 is the fixed point of one
                of them, d0 = r/(1 - q) its bound. If 2 d0 + r <= (1 - q) eps1 (`hrad`), every such map takes B(E0, eps1 - d0) into itself (the image of an interval is an interval: its ends are checked,
                exactly), and |E0 - E1| <= d0. `--mutate=rad_weak` takes the program's test r < (1 - q) eps1 for `hrad`; `--mutate=d0_half` takes d0 = r/(2(1 - q))
  need_rad      the program's test alone is not enough: an instance with r < (1 - q) eps1, `hrad` false, where an affine map takes the end of B(E0, eps1 - d0) out of it
  reach         the displacement of item 1: the node's `y1` is the move of the center plus `R'` (`hy`, `hw`), so every point at distance < t <= R' of the center is within `y1` of the node's center. The move is
                `|Sum_k (T_k(x) - T_k(x')) y_k|` and |T_k(x) - T_k(x')| <= min(2, k^2 |x - x'|) (`center_move_Y`), checked exactly for k <= 14. A node whose ball is too small (`y1` less than the move plus `t`)
                is refused (`--mutate=reach_small`); `--mutate=cheb_bound` takes k |x - x'| for the bound
  norms         item 2: in the positive scalar model of `grow` (the text of `grow` in nk_point.py, run on scalars), the center's E, Y, c, Z are at most what `grow` returns, and a norm 1/1000 too small is refused
                (`--mutate=norm_1000`)
  shift         `BallContrC` (NKHypCurv6, no `hrad`): maps of the line as in `recenter` with only the program's test r < (1 - q) eps1: the node's ball B(E1, eps1) is invariant, E0 lies in it, the iterates from E0
                stay in it and are at distance |a|^m |E0 - E_h| <= q^m |E0 - E_h| from the fixed point E_h (exactly). `--mutate=shift_out` puts E0 outside the ball: the iterates leave it
  lean          no `sorry`, `axiom` or `native_decide` in `NKHypCurv5.lean`, and `hrad` has the same text in `fields_at_center` and `hcurv_of_nodes5` (`--mutate=lean_sorry`, `--mutate=hrad_text`)
"""
import math
import random
import re
import sys
from fractions import Fraction as F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329137)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def mut(name): return MUT == name


def rnd(lo, hi, den=1000): return F(random.randint(int(lo * den), int(hi * den)), den)


# ---------------------------------------------------------------- recenter
def hrad_holds(q, r, eps1):
    if mut("rad_weak"): return r < (1 - q) * eps1
    d0 = r / (2 * (1 - q)) if mut("d0_half") else r / (1 - q)
    return 2 * d0 + r <= (1 - q) * eps1


def image_interval(a, s, E1, lo, hi):
    f = lambda E: E1 + s + a * (E - E1)
    return min(f(lo), f(hi)), max(f(lo), f(hi))


def check_recenter():
    bad_inv = bad_dist = n = 0
    for _ in range(4000):
        q = rnd(F(1, 20), F(19, 20)); eps1 = rnd(1, 10); E1 = rnd(-5, 5)
        r = rnd(0, 1) * (1 - q) * eps1 * F(random.randint(1, 100), 100)
        if not hrad_holds(q, r, eps1): continue
        n += 1
        d0 = r / (2 * (1 - q)) if mut("d0_half") else r / (1 - q)
        for a0, s0 in [(q, r), (-q, r), (q, -r), (-q, -r), (rnd(-q, q), rnd(-r, r))]:
            E0 = E1 + (s0 / (1 - a0))                    # fixed point of the map (a0, s0): E0 - E1 = s0 + a0 (E0 - E1)
            if abs(E0 - E1) > d0: bad_dist += 1
            eps = eps1 - d0
            for a, s in [(q, r), (-q, r), (q, -r), (-q, -r), (rnd(-q, q), rnd(-r, r)), (a0, s0)]:
                lo, hi = image_interval(a, s, E1, E0 - eps, E0 + eps)
                if lo < E0 - eps or hi > E0 + eps: bad_inv += 1
    check("recenter: B(E0, eps1 - d0) is invariant for every map of the node's data, and |E0 - E1| <= d0", bad_inv == 0 and bad_dist == 0 and n > 100, f"{n} instances, {bad_inv} escapes, {bad_dist} far")
    # the program's test alone is not enough
    q = F(1, 2); eps1 = F(4); r = F(3, 2)                 # r < (1 - q) eps1 = 2, but 2 d0 + r = 7.5 > 2
    d0 = r / (1 - q); E1 = F(0); E0 = E1 + d0; eps = eps1 - d0
    lo, hi = image_interval(-q, -r, E1, E0 - eps, E0 + eps)
    check("need_rad: the program's test r < (1 - q) eps1 holds, `hrad` fails, and B(E0, eps1 - d0) is not invariant",
          r < (1 - q) * eps1 and not (2 * d0 + r <= (1 - q) * eps1) and (eps <= 0 or lo < E0 - eps or hi > E0 + eps), f"d0 {d0}, eps {eps}")


# ---------------------------------------------------------------- reach
def cheb(k, x):
    a, b = F(1), x
    if k == 0: return a
    for _ in range(k - 1): a, b = b, 2 * x * b - a
    return b


def check_reach():
    bad = 0
    for _ in range(300):
        x = rnd(-1, 1); xp = rnd(-1, 1)
        for k in range(15):
            bound = min(2, (k if mut("cheb_bound") else k * k) * abs(x - xp))
            if abs(cheb(k, x) - cheb(k, xp)) > bound: bad += 1
    check("reach: |T_k(x) - T_k(x')| <= min(2, k^2 |x - x'|) for k <= 14", bad == 0, f"{bad} violations")
    # the node's reach covers the ball of radius t <= R' about the center
    ok = True
    for _ in range(300):
        move = rnd(0, 3); Rp = rnd(F(1, 10), 1); y1 = move + Rp - (F(1, 1000) if mut("reach_small") else 0)
        t = Rp
        far = move + t - F(1, 10 ** 9)                       # a point at |h| < t on the far side of the center
        ok &= far <= y1
    check("reach: a node whose y1 = move + R' covers every |h| < t <= R'; with y1 smaller by 1/1000 it is refused", ok)


# ---------------------------------------------------------------- shift
def check_shift():
    esc = n = 0
    for _ in range(1500):
        q = rnd(F(1, 20), F(19, 20)); eps1 = rnd(1, 10); E1 = rnd(-5, 5)
        r = rnd(0, 1) * (1 - q) * eps1 * F(random.randint(1, 99), 100)
        if not r < (1 - q) * eps1: continue
        n += 1
        d0 = r / (1 - q)
        a0, s0 = rnd(-q, q), rnd(-r, r)
        E0 = E1 + s0 / (1 - a0)                                 # the center's fixed point, in the node's ball
        if mut("shift_out"): E0 = E1 + eps1 * F(3, 2)
        for a, s in [(q, r), (-q, r), (q, -r), (-q, -r), (rnd(-q, q), rnd(-r, r))]:
            Eh = E1 + s / (1 - a)                               # the fixed point of Phi_h
            E = E0
            for m in range(1, 8):
                E = E1 + s + a * (E - E1)
                if abs(E - E1) > eps1: esc += 1
                if abs(E - Eh) != abs(a) ** m * abs(E0 - Eh): esc += 1
    check("shift: the iterates from E0 stay in the node's ball and converge geometrically, under the program's test alone", esc == 0 and n > 100, f"{n} instances, {esc} escapes")


# ---------------------------------------------------------------- norms
def load_grow():
    src = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text()
    i = src.index("def grow("); j = src.index("\n\n\ndef slope(")
    ns = {"np": type("NP", (), {"exp": staticmethod(math.exp), "inf": math.inf})}
    exec(src[i:j], ns)
    return ns["grow"], src[i:j]


def check_norms():
    grow, text = load_grow()
    check("norms: the formulas of `grow` read (step, Z(d), maj)", all(s in text for s in ["step = lambda d: dE + gH * (maj(y, Z(d), n[\"E\"] + d, b) - base)", "Z = lambda d: k * (n[\"Z\"] + W(d) / r)"]))
    maj = lambda r, e, y, z, E: (lambda p: p + e / (1 - e) * r * E * (p + E))((y * y + e * r * z * z) / 2)
    bad = bad_ctrl = n = 0
    for _ in range(300):
        r = random.uniform(0.02, 0.2); e = random.uniform(0.05, 0.3); Y = random.uniform(0.2, 1.0); Z = random.uniform(0.2, 1.0)
        E = 0.0
        for _ in range(200): E = maj(r, e, Y, Z, E)                       # the node's fixed point of the positive model
        c = math.exp(r * E / 2)
        nd = dict(Y=Y, c=c, W=c * Y, Z=Z, G=c * Z, E=E, P=(Y * Y + e * r * Z * Z) / 2, Y1=0.0, Z1=0.0, R1=0.0)
        de = random.uniform(0, 0.02); y1 = random.uniform(0, 0.05); k = 1 + random.uniform(0, 0.05)
        out = grow(nd, r, e, de, y1, k)
        if out is None: continue
        n += 1
        # the center's worst case: E' = maj(y, z(E'), E', b) with z, W as in `grow`, by iteration from E
        y = Y + y1; b = e + de; Ep = E
        for _ in range(2000):
            W = c * (math.exp(r * (Ep - E) / 2) * y - Y); z = k * (Z + W / r)
            Ep = maj(r, b, y, z, Ep)
        cp = c * math.exp(r * (Ep - E) / 2); W = c * (math.exp(r * (Ep - E) / 2) * y - Y); zp = k * (Z + W / r)
        vals = dict(Y=y, c=cp, Z=zp, E=Ep)
        scale = 0.999 if mut("norm_1000") else 1.0
        for key, v in vals.items():
            if v > out[key] * scale * (1 + 1e-9): bad += 1
        if vals["E"] <= out["E"] * 0.999: bad_ctrl += 1
    check("norms: the center's E, Y, c, Z in the positive model are at most `grow`'s", bad == 0 and n > 100, f"{n} nodes, {bad} above")
    check("norms: a norm 1/1000 too small is refused (the center's E exceeds 0.999 `grow`'s E)", bad_ctrl == 0, f"{bad_ctrl} nodes where 0.999 E suffices")


# ---------------------------------------------------------------- lean
def check_lean():
    text = (ROOT / "lean" / "DSS" / "NKHypCurv5.lean").read_text()
    t6 = (ROOT / "lean" / "DSS" / "NKHypCurv6.lean").read_text()
    b6 = re.sub(r"--.*", "", re.sub(r"/-.*?-/", "", t6, flags=re.S))
    check("lean: no sorry, axiom, native_decide in NKHypCurv6.lean, and no `hrad` in its theorems", not re.search(r"\b(sorry|axiom|native_decide)\b", b6) and "hrad" not in b6)
    if mut("lean_sorry"): text = text.replace("theorem res_at_node", "theorem res_at_node_x : True := sorry\ntheorem res_at_node", 1)
    body = re.sub(r"/-.*?-/", "", text, flags=re.S)
    body = re.sub(r"--.*", "", body)
    check("lean: no sorry, axiom, native_decide in NKHypCurv5.lean", not re.search(r"\b(sorry|axiom|native_decide)\b", body))
    hr = re.findall(r"\(hrad : (.*?)\)\n\s+(?:\{|\()", text, flags=re.S)
    if mut("hrad_text") and len(hr) > 1: hr[1] = hr[1].replace("2 * (stepG", "(stepG", 1)
    norm = lambda s: re.sub(r"\s+", " ", s)
    check("lean: `hrad` is the same in fields_at_center and hcurv_of_nodes5, and reads 2 step(0)/(1 - q) + step(0) <= (1 - q) eps1",
          len(hr) == 2 and norm(hr[0]) == norm(hr[1]) and norm(hr[0]).startswith("∀ i < n.N, 2 * (stepG") and "≤ (1 - ((n.rows" in norm(hr[0]), f"{len(hr)} found")


def main():
    check_recenter(); check_shift(); check_reach(); check_norms(); check_lean()
    if MUT and not fails:
        print("MUTATION NOT DETECTED:", MUT)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
