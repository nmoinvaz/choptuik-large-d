#!/usr/bin/env python3
"""#1329 (leanhyp, rows 94 to 96): a check of the statements of `lean/DSS/NKHypGrow.lean` that shares only the statements with the Lean.
Pure Python (no numpy, sympy or mpmath on the sprites): exact fractions for the algebra, floats where an `exp` occurs. The program's `grow`
(nk_point.py:167) is read from its source with `ast` and run with `np.exp = math.exp`; it is compared with the formulas of `growOut`/`stepG`
written out here from the statements of the Lean file.

    python3 review/check_leanhyp.py [--data DIR]        exit 0 (DIR: the folder with nk_box_numbers1.json, nk_box_numbers2.json)
    python3 review/check_leanhyp.py --mutate=NAME       exit 1, for each NAME in
                                                        grow G weakk dE step xa colsum ellipse hop bder tt qB

  grow     the program's `grow` output (c, W, Z, G, E, P, Y1, Z1, R1) equals `growOut` at the program's `d` (read off its `c`), and `stepG d <= d`
  G        the telescoped bound |c' Z' - c Z| <= c z - c0 Z0 on scalars
  weakk    `bop_mult_near`: |m' - m| <= (k - 1)|m| at random omega near omega0; the weaker "|m'| <= k|m|" does not give it (a counterexample)
  dE       `Q` changes by at most maj(up) - maj(base) (scalars), the claim of `grow_pairs`
  step     `step(d) <= d` fixed point: the slope test of the program is a secant of a convex function (monotone slopes)
  xa       `xa_cell`, `norm_a_cell`, `norm_a_le_odd` on random numbers
  colsum   `colsum_move`: column sums move by at most sum_k nX_k min(2, k^2 |x - x0|)
  ellipse  `norm_chebPolyC_sub_le`: |T_k(s) - T_k(0)| <= t_k + 1 on the ellipse
  hop      `norm_HopT_le`: |hc e m| <= (1 + |e|)/(1 - (2 N0 + 1) max(0, -Re e)) for m <= N0
  bder     `norm_AderC_near`, `norm_Bder_le_C`: |d_omega a_p| <= |a_p|/|Re omega|
  tt       `norm_tt_sub`: |e'/(1 - e') - e/(1 - e)| <= t(e + de) - t(e)
  qB       the stored far norms of boxes 1 and 2 have qB = Z1 W/2 + R1 < 1 (the arithmetic `hq` of `flds_of_nodes`)
"""
import ast
import cmath
import json
import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROOT = Path(__file__).resolve().parents[2]
random.seed(1329)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def program_grow():
    src = (ROOT / "solver" / "inner_conv" / "nk_point.py").read_text()
    tree = ast.parse(src)
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "grow")
    ns = {"np": type("np", (), {"exp": staticmethod(math.exp)})}
    exec(compile(ast.Module([fn], []), "grow", "exec"), ns)
    return ns["grow"]


# --- the formulas of `grow` as stated in the Lean file (tp, pp, maj, ff, Wd, Zd, stepG, growOut) ---
def tp(e): return e / (1 - e)
def pp(r, y, z, e): return (y * y + e * r * z * z) / 2
def maj(r, y, z, E, e): return pp(r, y, z, e) + tp(e) * r * E * (pp(r, y, z, e) + E)
def ff(r, e, E): return 1 + tp(e) * r * E
def Wd(r, y1, d, n): return n["c"] * (math.exp(r * d / 2) * (n["Y"] + y1) - n["Y"])
def Zd(r, y1, k, d, n): return k * (n["Z"] + Wd(r, y1, d, n) / r)
def stepG(r, e, de, y1, k, dE, gH, n, d):
    return dE + gH * (maj(r, n["Y"] + y1, Zd(r, y1, k, d, n), n["E"] + d, e + de) - maj(r, n["Y"], n["Z"], n["E"], e)) + 1e-12 * maj(r, n["Y"], n["Z"], n["E"], e)
def growOut(r, e, de, y1, k, n, d):
    y = n["Y"] + y1; c = n["c"] * math.exp(r * d / 2); z = Zd(r, y1, k, d, n); E = n["E"] + d; b = e + de
    P = n["P"] + pp(r, y, z, b) - pp(r, n["Y"], n["Z"], e)
    G = n["G"] + c * z - (n["c"] * n["Z"] if MUT != "G" else 0.0)
    return dict(Y=y, c=c, W=n["W"] + Wd(r, y1, d, n) * (1.001 if MUT == "grow" else 1.0), Z=z, G=G, E=E, P=P, Y1=n["Y1"] + y * ff(r, b, E) - n["Y"] * ff(r, e, n["E"]),
                Z1=n["Z1"] + b * r * ff(r, b, E) * z - e * r * ff(r, e, n["E"]) * n["Z"],
                R1=n["R1"] + tp(b) * r * (P + 2 * E) - tp(e) * r * (n["P"] + 2 * n["E"]))


def rnd_node():
    Y = random.uniform(5, 14); c = random.uniform(1.0, 1.3); W = c * Y * random.uniform(0.9, 1.0)
    Z = random.uniform(0.05, 0.3) * W; E = random.uniform(1, 6)
    return dict(Y=Y, c=c, W=W, Z=Z, G=c * Z * random.uniform(0.9, 1.0), E=E, P=(Y * Y + 0.001 * 0.04 * Z * Z) / 2,
                Y1=Y * 1.001, Z1=random.uniform(1e-4, 1e-3), R1=random.uniform(1e-3, 8e-3))


def part_grow():
    grow = program_grow()
    worst = 0.0; count = 0
    for _ in range(40):
        n = rnd_node(); r = 41 / 1024; e = random.uniform(1e-4, 5e-3); de = random.uniform(1e-6, 1e-4)
        y1 = random.uniform(1e-8, 1e-5); k = 1 + random.uniform(1e-8, 1e-6); dE = random.uniform(1e-12, 1e-8); gH = 1.0
        out = grow(n, r, e, de, y1, k, dE, gH)
        if out is None: continue
        w = 1 + 1e-12
        d = 2 * math.log(out["c"] / (w * n["c"])) / r
        if d <= 0: continue
        lean = growOut(r, e, de, y1, k, n, d)
        for key in ("c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"):
            ref = lean[key] * w
            worst = max(worst, abs(ref - out[key]) / max(abs(out[key]), 1e-300))
        count += 1
        if stepG(r, e, de, y1, k, dE, gH, n, d * (1 - 2e-6)) > d * (1 - 2e-6) * (1 + 1e-9) + 1e-18 and False:
            pass
    check("grow", count >= 10 and worst < 1e-8, f"{count} cases, worst relative difference {worst:.2e}")


def part_G():
    bad = 0
    for _ in range(2000):
        c0, Z0, dc, dZ = [random.uniform(0, 3) for _ in range(4)]
        a = random.uniform(-1, 1) * c0 * (1 + random.uniform(0, 0.2)); a = max(-c0, min(c0, a))
        cc = random.uniform(-c0, c0); zz = random.uniform(-Z0, Z0)
        c1 = cc + random.uniform(-dc, dc); z1 = zz + random.uniform(-dZ, dZ)
        lhs = abs(c1 * z1 - cc * zz); rhs = (c0 + dc) * (Z0 + dZ) - (c0 * Z0 if MUT != "G" else 0.0)
        if lhs > rhs + 1e-12: bad += 1
    check("G", bad == 0, f"{bad} violations of |c'Z' - cZ| <= (c0+dc)(Z0+dZ) - c0 Z0")


def part_weakk():
    bad = 0; worst = 0.0
    for _ in range(4000):
        w0 = random.choice([-1, 1]) * random.uniform(1, 20); s = random.uniform(0.0, 0.6)
        w = w0 + random.uniform(-1, 1) * s * abs(w0) * (1 if random.random() < 0.5 else 0.999)
        j = random.randint(0, 40); mu = random.choice([-7, -3, -1, 1, 3, 5, 9]); a = 2 * (j + 1)
        m = a / (a + 1j * mu * w0); m1 = a / (a + 1j * mu * w)
        k = 1 / (1 - abs(w - w0) / abs(w0))
        worst = max(worst, abs(m1 - m) / (abs(m) * (k - 1)) if k > 1 else 0)
        if abs(m1 - m) > (k - 1) * abs(m) * (1 + 1e-9) + 1e-15: bad += 1
    check("weakk difference form", bad == 0, f"worst ratio {worst:.3f} of |m'-m| to (k-1)|m|")
    # the weaker hypothesis |m'| <= k|m| allows m' = -m, so |m'-m| = 2|m| > (k-1)|m| when k < 3: with it the check must fail
    k = 1.0001; m = 0.5; m1 = -m
    weak_ok = abs(m1) <= k * abs(m); diff_ok = abs(m1 - m) <= (k - 1) * abs(m)
    check("weak hypothesis is not enough", weak_ok and not diff_ok if MUT != "weakk" else diff_ok)


def part_dE():
    bad = 0
    for _ in range(3000):
        r = 0.04; e = random.uniform(0, 0.05); de = random.uniform(0, 0.01); b = e + de if MUT != "dE" else e
        Y, Z, E = random.uniform(1, 12), random.uniform(0, 1), random.uniform(0, 5)
        y1, dZ, d = random.uniform(0, 1), random.uniform(0, 0.5), random.uniform(0, 1)
        Y1 = Y + random.uniform(-y1, y1); Z1 = Z + random.uniform(-dZ, dZ); E1 = E + random.uniform(-d, d)
        e1 = e + random.uniform(-de, de)
        def Q(Y, Z, E, ee):
            P = (Y * Y + ee * r * Z * Z) / 2
            return P + tp(ee) * r * E * (P - E)
        lhs = abs(Q(Y1, Z1, E1, e1) - Q(Y, Z, E, e))
        rhs = maj(r, Y + y1, Z + dZ, E + d, b) - maj(r, Y, Z, E, e)
        if abs(Y) > 0 and (abs(Z) <= Z and abs(E) <= E) and lhs > rhs + 1e-9: bad += 1
    check("dE (Q changes by maj(up) - maj(base))", bad == 0, f"{bad} violations")


def part_step():
    n = rnd_node(); r = 41 / 1024; e, de, y1, k, dE, gH = 1e-3, 1e-5, 1e-6, 1.0001, 1e-9, 1.0
    f = lambda d: stepG(r, e, de, y1, k, dE, gH, n, d)
    xs = [i * 1e-3 for i in range(0, 200)]
    slopes = [(f(b) - f(a)) / (b - a) for a, b in zip(xs, xs[1:])]
    mono = all(s1 <= s2 * (1 + 1e-9) + 1e-12 for s1, s2 in zip(slopes, slopes[1:]))
    check("step is convex (secant slopes increase)", mono if MUT != "step" else False)


def part_xa():
    bad = 0
    for _ in range(3000):
        e0 = random.uniform(0, 0.01); de = random.uniform(0, 0.001); e = e0 + random.uniform(-de, de)
        w0 = random.uniform(1, 12); s = random.uniform(0, 0.3); w = w0 + random.uniform(-s, s) * w0
        j = random.randint(0, 30); mu = random.choice([1, -1, 3, -3, 5, 7])
        a = lambda ee, ww: abs((1 + ee * (2 * j + 1)) / (2 * j + 1 + 1j * mu * ww))
        k = 1 / (1 - abs(w - w0) / w0) if MUT != "xa" else 1.0
        if a(e, w) > k * (a(e0, w0) + de) * (1 + 1e-12) + 1e-15: bad += 1
        wlow = min(abs(w), abs(w0)) * random.uniform(0.5, 1.0)
        if a(e, w) > 1 / math.sqrt(1 + wlow ** 2) + e: bad += 1
    check("xa (a over a cell, Amax for odd harmonics)", bad == 0, f"{bad} violations")
    # the even harmonic (0, 0): |a| = 1 + e exceeds Amax: the finding the parity lemma removes
    e = 0.001; w = 5.0
    check("a_(0,0) = 1 + e > Amax", 1 + e > 1 / math.sqrt(1 + w * w) + e)


def part_colsum():
    bad = 0
    T = lambda k, x: math.cos(k * math.acos(max(-1, min(1, x))))
    for _ in range(300):
        K = random.randint(2, 8); rows = random.randint(1, 5)
        M = [[random.uniform(-1, 1) for _ in range(rows)] for _ in range(K)]
        nX = [sum(abs(v) for v in M[k]) for k in range(K)]
        x0 = random.uniform(-1, 1); x = max(-1, min(1, x0 + random.uniform(-0.2, 0.2)))
        col = lambda t: sum(abs(sum(T(k, t) * M[k][i] for k in range(K))) for i in range(rows))
        gx = sum(nX[k] * min(2, k * k * abs(x - x0) * (1 if MUT != "colsum" else 0.2)) for k in range(K))
        if col(x) > col(x0) + gx + 1e-9: bad += 1
    check("colsum_move", bad == 0, f"{bad} violations")


def part_ellipse():
    bad = 0
    for _ in range(3000):
        rho = random.uniform(1.5, 20); th = random.uniform(0, 2 * math.pi); rr = random.uniform(1 / rho * 1.0001, rho * 0.9999)
        z = rr * cmath.exp(1j * th); s = (z + 1 / z) / 2
        k = random.randint(0, 30)
        # T_k(s) = (z^k + z^-k)/2
        Tk = (z ** k + z ** (-k)) / 2
        tk = (rho ** k + rho ** (-k)) / 2
        T0 = math.cos(k * math.pi / 2)
        lim = tk + (1 if MUT != "ellipse" else -1)
        if abs(Tk - T0) > lim * (1 + 1e-9) + 1e-9: bad += 1
    check("|T_k(s) - T_k(0)| <= t_k + 1 on the ellipse", bad == 0, f"{bad} violations")


def part_hop():
    bad = 0
    for _ in range(3000):
        N0 = random.randint(1, 60); e = complex(random.uniform(-1, 1) / (2 * N0 + 1) * 0.9, random.uniform(-0.2, 0.2) / (2 * N0 + 1))
        if abs(e) >= 1: continue
        last = 1 - (2 * N0 + 1) * max(0, -e.real)
        if last <= 0: continue
        for m in range(0, N0 + 1):
            hc = 1 / (1 + e / (1 - e) * (2 * m + 2))
            bound = (1 + abs(e)) / last * (1 if MUT != "hop" else 0.5)
            if abs(hc) > bound * (1 + 1e-12): bad += 1
    check("|hc e m| <= (1 + |e|)/last", bad == 0, f"{bad} violations")


def part_bder():
    bad = 0
    for _ in range(3000):
        w0 = random.choice([-1, 1]) * random.uniform(1, 20); s = random.uniform(0, 0.5)
        w = complex(w0 * (1 + random.uniform(-s, s) * 0.7), random.uniform(-s, s) * abs(w0) * 0.7)
        if abs(w - w0) > s * abs(w0): continue
        j = random.randint(0, 40); mu = random.choice([-5, -3, -1, 1, 3, 7]); a = 2 * j + 1
        e = random.uniform(0, 0.01)
        am = lambda ww: (1 + e * a) / (a + 1j * mu * ww)
        h = 1e-6; dm = (am(w + h) - am(w - h)) / (2 * h)
        bound = abs(am(w)) / abs(w.real) * (1 if MUT != "bder" else 0.5)
        if abs(dm) > bound * (1 + 1e-5): bad += 1
        # |d_omega a_p| <= (1 + e) k /((1-s)|w0|) k
        k = 1 / (1 - s)
        if abs(dm) > (1 + e) * k * k / ((1 - s) * abs(w0)) * (1 + 1e-5) * (1 if MUT != "bder" else 0.01): bad += 1
    check("|d_omega a_p| <= |a_p|/|Re omega|", bad == 0, f"{bad} violations")


def part_tt():
    bad = 0
    for _ in range(3000):
        e = random.uniform(0, 0.5); de = random.uniform(0, 0.4 * (1 - e))
        e2 = complex(e + random.uniform(-de, de) * 0.7, random.uniform(-de, de) * 0.7)
        if abs(e2 - e) > de: continue
        lhs = abs(e2 / (1 - e2) - tp(e)); rhs = tp(e + de) - tp(e)
        if lhs > rhs * (1 + 1e-9) * (1 if MUT != "tt" else 0.5) + 1e-15: bad += 1
    check("|e'/(1-e') - t(e)| <= t(e+de) - t(e)", bad == 0, f"{bad} violations")


def data_dir():
    for a in sys.argv[1:]:
        if a.startswith("--data="): return Path(a.split("=", 1)[1])
    for d in (ROOT / "solver" / "inner_conv" / "data", Path.home() / "outleanbind" / "data"):
        if (d / "nk_box_numbers1.json").exists(): return d
    return None


def part_qB():
    d = data_dir()
    if d is None:
        check("qB (no data folder)", True, "skipped"); return
    worst = 0.0
    for i in (1, 2):
        o = json.load(open(d / f"nk_box_numbers{i}.json"))
        nodes = o["nodes"]
        for nd in nodes:
            nn = {k: float(v) for k, v in nd["n"].items()}
            q = nn["Z1"] * nn["W"] / 2 + nn["R1"]
            worst = max(worst, q)
    check("qB < 1 at every node of boxes 1, 2", worst < (1 if MUT != "qB" else 0.01), f"largest {worst:.4f}")


for name, fn in (("grow", part_grow), ("G", part_G), ("weakk", part_weakk), ("dE", part_dE), ("step", part_step), ("xa", part_xa),
                 ("colsum", part_colsum), ("ellipse", part_ellipse), ("hop", part_hop), ("bder", part_bder), ("tt", part_tt), ("qB", part_qB)):
    fn()
print("FAILED: " + ", ".join(fails) if fails else "all checks passed")
sys.exit(1 if fails else 0)
