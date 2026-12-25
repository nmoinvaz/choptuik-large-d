"""The limit D -> 3 of the first solution in Reiterer and Trubowitz's variables (#1195, #1328); notes/LOW_D_LIMIT.md.

    python3 solver/rt/rt_limit.py eqs [--mutate=r2|split|wave|cone|constraint]        symbolic check of the D = 3 system
    python3 solver/rt/rt_limit.py fields STATES... [-o CSV]                            per-field scalings of the .rts states
    python3 solver/rt/rt_limit.py laws CSV [-o CSV] [--mutate=...]                     power laws fitted below D 3.04, held-out misses
    python3 solver/rt/rt_limit.py delta [-o CSV] [--mutate=...]                        expansions of Delta(D), planted first
    python3 solver/rt/rt_limit.py graph [-o SVG]                                       Delta and its slope against D

eqs. The system of rt_shoot_eqs_check.py (unknowns w, s_i, d_i, i = 2, 3, 4; n2 = D - 2, n3 = D - 3) with n3 = 0, n2 = 1 written
out by hand below, and checked against EEG's Omega_i^+- (rt_horizon.Omegas, itself checked against the covariant equations by
rt_eqs_check.py) at D = 3: the remainders must vanish identically. It also checks that the six (s, d) equations do not contain
w, that Omega_2^+- at D = 3 is the wave equation of the area radius R (so R = F(u+) + G(u-)), and the condition at the light
cone. Exit 1 when a remainder is not zero. The mutations break one entry each and must make it exit 1.
"""
import os
import sys
import csv
import math
import argparse
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NAMES = ["w", "s2", "d2", "s3", "d3", "s4", "d4"]


# ---------------------------------------------------------------------------------------------------- symbolic
def system(D, mut=None):
    """The right sides of the xi-system and the constraint, for D symbolic or a number: dict of expressions.

    D = 3 is written out by hand (the branch `hand`); the general one is rt_shoot_eqs_check.py's."""
    import rt_horizon as rh
    X, mu = rh.X, rh.mu
    f = {}
    for nm in NAMES:
        f[nm], f[nm + "t"], f[nm + "x"] = sp.symbols(f"{nm} {nm}t {nm}x")
    w, s2, d2, s3, d3, s4, d4 = (f[k] for k in NAMES)
    k = lambda name: sp.Rational(1001, 1000) if mut == name else 1
    if D == "hand":
        R1 = -4 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2) * k("r1")
        R2 = (d2**2 - s2**2) * k("r2")
        R3 = (d4**2 - s4**2) / 2
        R4 = s4 * s2 - d4 * d2
        T = {2: 2 * s2 + X * R2 / (2 * mu), 3: X * R3 / (2 * mu), 4: s4 - X * R4 / (2 * mu)}
        if mut == "split":
            T[3] = T[3] - w / 1000
        der = {w: (-w - X * R1 / (8 * mu)) / X}
        C = f["wt"] - X * R1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2 * k("constraint")
    else:
        n2, n3 = D - 2, D - 3
        R1 = 2 * n3 * (w**2 + d2**2) - 4 * n2 * w * s2 + 4 * (s3 * w + d3 * d2) - 2 * (s4**2 + d4**2)
        R2 = n3 * (w**2 - 2 * w * s2) - s2**2 + n2 * d2**2
        R3 = n3 * (s2 * w - w**2 / 2 - d2**2 / 2) - (s4**2 - d4**2) / 2
        R4 = s4 * s2 - d4 * d2
        T = {2: 2 * n3 * w + 2 * s2 + X * R2 / (2 * mu), 3: -n3 * n2 * w + n2 * X * R3 / (2 * mu), 4: n2 * s4 - n2 * X * R4 / (2 * mu)}
        der = {w: (-n2 * w - X * R1 / (8 * mu)) / X}
        C = f["wt"] + (w - n2 * w) * mu - X * R1 / 8 + (d3 * w + s3 * d2 - w * d2 - s4 * d4) / 2
    for i in (2, 3, 4):
        s, d = f[f"s{i}"], f[f"d{i}"]
        Ls, Ld = s + f[f"s{i}t"] / mu, d + f[f"d{i}t"] / mu
        der[s] = (X**2 * Ls + X * Ld - T[i]) / (X * (1 - X**2))
        der[d] = s + X * der[s] + f[f"s{i}t"] / mu
    return f, der, C


def run_eqs():
    import rt_horizon as rh
    X, mu, t = rh.X, rh.mu, rh.t
    bad = [0]

    def report(name, e, expect_zero=True):
        z = sp.simplify(sp.expand(sp.together(e)))
        ok = (z == 0) == expect_zero
        bad[0] += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {name}" + ("" if z == 0 else f": remainder {str(z)[:110]}"), flush=True)

    f, der, C = system("hand", MUT)
    fg, derg, Cg = system(sp.Symbol("D"))
    # 1. Omega_i^+- at D = 3 against the hand system
    om = {(i, sg): (f[f"s{i}"] + sg * f[f"d{i}"]) / 2 for i in (2, 3, 4) for sg in (1, -1)}
    wx = sp.Symbol("wx")

    def Dop(sg, e):
        out = 0
        for nm in NAMES:
            c = sp.diff(e, f[nm])
            out += c * (sg * f[nm + "t"] + mu * (1 + sg * X) * (wx if nm == "w" else der[f[nm]]))
        return out

    Om = {sg: rh.Omegas(sg, f["w"], {1: om[2, 1], -1: om[2, -1]}, {1: om[3, 1], -1: om[3, -1]}, {1: om[4, 1], -1: om[4, -1]}, Dop, 3)
          for sg in (1, -1)}
    for i in (2, 3, 4):
        for sg in (1, -1):
            report(f"Omega_{i}^{'+' if sg > 0 else '-'} at D = 3", Om[sg][i - 1])
    s_ = Om[1][0] + Om[-1][0]
    d_ = Om[1][0] - Om[-1][0]
    nowt, rest = (s_, d_) if sp.expand(sp.diff(s_, f["wt"])) == 0 else (d_, s_)
    report("Omega_1 without w_t at D = 3", sp.expand(nowt).subs(wx, der[f["w"]]))
    report("the constraint at D = 3, Omega_1's other part", sp.expand(rest).subs(wx, der[f["w"]]) - 2 * X * C)
    # 2. the hand system is the general one at D = 3
    for nm in ("s2", "d2", "s3", "d3", "s4", "d4", "w"):
        report(f"general d{nm}/dxi at D = 3 equals the hand system", sp.simplify(derg[fg[nm]].subs(sp.Symbol("D"), 3) - der[f[nm]]).subs({fg[k]: f[k] for k in fg}))
    report("general constraint at D = 3 equals the hand one", (Cg.subs(sp.Symbol("D"), 3) - C).subs({fg[k]: f[k] for k in fg}))
    # 3. the split: no w in the six equations at D = 3, and w in them at general D
    for nm in ("s2", "d2", "s3", "d3", "s4", "d4"):
        report(f"d(d{nm}/dxi)/dw = 0 at D = 3", sp.diff(der[f[nm]], f["w"]))
    report("d(ds2/dxi)/dw is not zero at general D (control of the split)", sp.diff(derg[fg["s2"]], fg["w"]), expect_zero=False)
    # 4. Omega_2^+- at D = 3 is the wave equation of the area radius R: R = F(u+) + G(u-)
    R = sp.Function("R")(t, X)
    Dp = lambda e: sp.diff(e, t) + mu * (1 + X) * sp.diff(e, X)
    Dm = lambda e: -sp.diff(e, t) + mu * (1 - X) * sp.diff(e, X)
    w2 = {1: mu / X - Dp(R) / R, -1: mu / X - Dm(R) / R}
    k = sp.Rational(1001, 1000) if MUT == "wave" else 1
    Pn = {1: lambda e: Dp(e), -1: lambda e: Dm(e)}
    zero = sp.Symbol("zero")
    for sg, nm in ((1, "+"), (-1, "-")):
        O = rh.Omegas(sg, zero, {1: w2[1], -1: w2[-1]}, {1: zero, -1: zero}, {1: zero, -1: zero},
                      lambda s, e: Pn[s](e), 3)[1]
        D1 = Dm(R) if sg == 1 else Dp(R)
        wv = (Dp(Dm(R)) if sg == 1 else Dm(Dp(R))) + sg * mu * D1
        report(f"Omega_2^{nm} at D = 3 equals -xi (D^{nm} D^{'-' if sg > 0 else '+'} R + {'' if sg > 0 else '-'}mu D^{'-' if sg > 0 else '+'} R)/R", O + X * wv * k / R)
    ep, em = -(1 + X) * sp.exp(-mu * t), -(1 - X) * sp.exp(-mu * t)
    e2 = sp.exp(-mu * t)
    kk = sp.Rational(1001, 1000) if MUT == "wave" else 1
    for nm, e, want in (("D+ u+ = 0", Dp(ep), 0), ("D- u- = 0", Dm(em), 0), ("D+ u- = 2 mu e^(-mu t)", Dp(em), 2 * mu * e2 * kk),
                        ("D- u+ = -2 mu e^(-mu t)", Dm(ep), -2 * mu * e2)):
        report(nm, e - want)
    Ff, Gf = sp.Function("F"), sp.Function("G")
    Rs = Ff(ep) + Gf(em)
    report("R = F(u+) + G(u-) solves D+ D- R + mu D- R = 0", (Dp(Dm(Rs)) + mu * Dm(Rs)).doit())
    report("control: R = F(u+) G(u-) does not", (Dp(Dm(Ff(ep) * Gf(em))) + mu * Dm(Ff(ep) * Gf(em))).doit(), expect_zero=False)
    # 5. the light cone, xi = 1: Omega_2^- has no xi-derivative there; at D = 3 it is p_t = m (mu - p)
    p, m, pt = sp.symbols("p m pt")
    Dc = lambda s, e: -pt if e == p else 0
    O2 = rh.Omegas(-1, zero, {1: p, -1: m}, {1: zero, -1: zero}, {1: zero, -1: zero}, Dc, 3)[1].subs(X, 1)
    kc = sp.Rational(1001, 1000) if MUT == "cone" else 1
    report("Omega_2^- at xi = 1, D = 3: -p_t + m (mu - p)", O2 - (-pt + m * (mu - p * kc)))
    print("exit", 1 if bad[0] else 0)
    return 1 if bad[0] else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["eqs", "fields", "laws", "delta", "graph"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("-o")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.cmd == "eqs":
        sys.exit(run_eqs())


if __name__ == "__main__":
    main()
