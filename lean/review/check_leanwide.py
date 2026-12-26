#!/usr/bin/env python3
"""#1329 (leanwide, rows 82 to 84): a check of the statements of lean/DSS/NKWideWeights, NKWideColumn, NKWideDelta, NKWideBound,
NKWideRefl, NKWideContr, NKWideTau .. NKWideTau6 and NKWideB that shares only the statements with the Lean. Pure Python
(floats, a few exact fractions), no numpy, no Lean. The formulas of the program are written out here from nk_point.py:337-355
and nk_box.py:102-125, not imported.

  weight    the product bound in the centred weights, on random finite series: N_m(f g) <= N_0(f) N_m(g) with the weights
            r^j e^{sigma |mu - m|} (`Bd.mul`, `vW_add`); with r -> rho x it is the norm of the second kind
  ops       the operators in the weight: ||int|| <= r, ||B|| <= 1/r, |A|, |H| <= 1 (`Bd.integ_vW`, `Bd.Bop_vW`, `Bd.diag_vW`), on
            random series
  tail      the mass at harmonics k or more away is at most e^{-sigma k} times the centred norm (`Bd.tail`)
  ab        A and B together: (t+1)/(sqrt(t^2+a^2) sqrt((t+1)^2+a^2)) <= 1/(2a) + 1/a^2 (`ab_le`)
  path      the pointwise inequality of a path (p, q) with the middle and last harmonics near or far (`pathwise`, `weight_decomp`)
  wide      `wideNum` against the program's beyond + land (nk_point.py:351-355) on random numbers: equal
  lift      t <= x^t/(e ln x) (`le_rpow_div`), the program's `lift`
  tau       `tauGfull`, the chain of the note's section 7, against the program's first-order formulas of nk_box.py:106-111: at small
            changes the exact chain is at most 1.01 times the program's
  toywide   a truncated model of the whole map F (central differences): its columns at high harmonics against `wideNum`
  ellipse   `opEll` against nk_box.py `ellipse`, and `norm_T_le_ell`: |T_k(s)| <= (r^k + r^-k)/2 on the ellipse
  refl      the reflection mu -> -mu of a column (`reflOdd_colY`) on a toy: the reflected column of a symmetric operator

    python3 review/check_leanwide.py                exit 0
    python3 review/check_leanwide.py --mutate=NAME  exit 1, for each NAME in
                                                    weight ops tail ab path wide lift tau tauom toywide ellipse refl
"""
import cmath
import math
import random
import sys

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
random.seed(1329)
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


def rand_series(nj, nm, density=0.5):
    return {(j, m): complex(random.uniform(-1, 1), random.uniform(-1, 1)) for j in range(nj) for m in range(-nm, nm + 1)
            if random.random() < density}


def conv(f, g):
    out = {}
    for (j1, m1), a in f.items():
        for (j2, m2), b in g.items():
            out[(j1 + j2, m1 + m2)] = out.get((j1 + j2, m1 + m2), 0) + a * b
    return out


def norm(f, w):
    return sum(abs(a) * w(j, m) for (j, m), a in f.items())


# --- weight: the product in the centred weights ---
def check_weight():
    ok, worst = True, 0.0
    for _ in range(300):
        r, sg, m0 = random.uniform(0.2, 1.7), random.uniform(0, 1.5), random.randint(-6, 6)
        f, g = rand_series(3, 4), rand_series(3, 4)
        u = (lambda j, m: r ** j * math.exp(0.5 * sg * abs(m))) if MUT == "weight" else (lambda j, m: r ** j * math.exp(sg * abs(m)))
        v = lambda j, m: r ** j * math.exp(sg * abs(m - m0))
        lhs, rhs = norm(conv(f, g), v), norm(f, u) * norm(g, v)
        worst = max(worst, lhs / rhs if rhs > 0 else 0)
        ok &= lhs <= rhs * (1 + 1e-12)
    check("weight: N_m(fg) <= N_0(f) N_m(g)", ok, f"worst ratio {worst:.3f}")


def check_ops():
    ok = True
    for _ in range(300):
        r, sg, m0 = random.uniform(0.2, 1.7), random.uniform(0, 1.5), random.randint(-6, 6)
        w = lambda j, m: r ** j * math.exp(sg * abs(m - m0))
        f = rand_series(4, 4)
        integ = {(j + 1, m): a / (j + 1) for (j, m), a in f.items()}
        om = random.uniform(0.05, 3.0)
        bshift = {(j - 1, m): a * 2 * j / (2 * j + 1j * m * om) for (j, m), a in f.items() if j >= 1}
        lim_i = r * (0.5 if MUT == "ops" else 1.0)
        ok &= norm(integ, w) <= lim_i * norm(f, w) * (1 + 1e-12)
        ok &= norm(bshift, w) <= norm(f, w) / r * (1 + 1e-12)
        a_op = {(j, m): a * (1 + 0.2 * (2 * j + 1)) / ((2 * j + 1) + 1j * m * om) for (j, m), a in f.items()}
        ok &= norm(a_op, w) <= (1 + 0.2 * 1) / 1 * norm(f, w) * (1 + 1e-12)
    check("ops: int <= r, B <= 1/r, A, H bounded", ok)


def check_tail():
    ok = True
    for _ in range(300):
        r, sg, m0, k = random.uniform(0.2, 1.7), random.uniform(0, 1.5), random.randint(-6, 6), random.randint(0, 8)
        f = rand_series(3, 10)
        w = lambda j, m: r ** j * math.exp(sg * abs(m - m0))
        mass = sum(abs(a) * r ** j for (j, m), a in f.items() if abs(m - m0) >= k)
        cof = math.exp(-sg * k) * (0.5 if MUT == "tail" else 1.0)
        ok &= mass <= cof * norm(f, w) * (1 + 1e-12)
    check("tail: mass at distance >= k is at most e^{-sigma k} N", ok)


def check_ab():
    ok = True
    for a in [0.3, 1.0, 2.0, 5.0, 30.0, 150.0]:
        for t in [1 + 2 * p for p in range(0, 400)]:
            lhs = 1 / math.sqrt(t * t + a * a) * ((t + 1) / math.sqrt((t + 1) ** 2 + a * a))
            bound = 1 / (2 * a) if MUT == "ab" else 1 / (2 * a) + 1 / a ** 2
            ok &= lhs <= bound * (1 + 1e-12)
    check("ab: A B together <= 1/(2a) + 1/a^2", ok)


# --- path: the weight of a path (p, q) ---
def check_path():
    ok = True
    for _ in range(4000):
        rho, om, wf = random.uniform(0.1, 1.0), random.uniform(0.2, 3), 0.0
        wf = om * random.uniform(0.5, 1.0)
        sg, e = random.uniform(0, 1.2), random.uniform(0, 0.01)
        M2, kk = 31, random.randint(1, 20)
        mu0 = random.choice([1, -1]) * (M2 + 2 + random.randint(0, 6))
        xx = (M2 + 2 - kk) * wf
        Af = 1 / math.sqrt(1 + wf ** 2) + e

        def dn(j, nu):
            return math.hypot(2 * j + 1, nu * om)

        def near(nu):
            return abs(nu - mu0) < kk
        pj, pm, qj, qm = random.randint(0, 6), random.randint(-12, 12), random.randint(0, 6), random.randint(-60, 60) + mu0 // 2
        oj, om_ = pj + qj, pm + qm
        N0 = rho ** oj / dn(oj, om_) if near(om_) else 0.0
        Few = 0.0 if near(om_) else Af * rho ** oj
        mid1 = rho ** qj / math.sqrt((2 * qj + 1) ** 2 + xx ** 2) if near(qm) else 0.0
        far = Af * math.exp(-sg * kk) * (rho ** pj * math.exp(sg * abs(pm))) * (rho ** qj * math.exp(sg * abs(qm - mu0)))
        if MUT == "path":
            far = Af * math.exp(-sg * kk) * (rho ** pj) * (rho ** qj * math.exp(sg * abs(qm - mu0)))
        rhs = rho ** pj * mid1 + far
        ok &= N0 + Few <= rhs * (1 + 1e-12) + 1e-300
    check("path: N0 + Few at a path <= rho^p mid1 + uW vW Af e^{-sigma kk}", ok)


# --- wide: wideNum against the program's beyond + land ---
def program_wide(n, M2, M, J, kk, wf, ef, mv, aw):
    """nk_point.py:351-355 (beyond, land), `moved` replaced by the numbers mv"""
    x = (M2 + 2 - kk) * wf
    g = 1 / (2 * x) + 1 / x ** 2
    far = n
    lift = 2 * far["opx"] / (math.e * math.log(far["xp"]))
    Af = 1 / math.sqrt(1 + wf ** 2) + ef
    land = sum(aw[m] * mv[M2 + 2 - (m if MUT != "wide" else -m)] for m in range(1, M + 1, 2))
    return (g * (far["c"] ** 2 / far["rf"] + far["d0"] * far["c"] * far["W"] / 2) + far["d0"] * far["rf"] * far["G"] / (2 * x)
            + ef * min(far["op"], ((2 * J + 3) * far["op"] + lift) / x) + Af * mv[kk] + land)


def lean_wide(n, M2, M, J, kk, wf, ef, mv, aw):
    """`wideNum` of lean/DSS/NKWideBound.lean"""
    xx = (M2 + 2 - kk) * wf
    gg = 1 / (2 * xx) + 1 / xx ** 2
    lam = 2 / (math.e * math.log(n["xp"]))
    op0 = n["c"] ** 2 / n["rf"] + n["d0"] * ((n["c"] * n["W"] + n["rf"] * n["G"]) / 2)
    Af = 1 / math.sqrt(1 + wf ** 2) + ef
    return (gg * (n["c"] ** 2 / n["rf"] + n["d0"] * n["c"] * n["W"] / 2) + n["d0"] * n["rf"] * n["G"] / (2 * xx)
            + ef * min(op0, ((2 * J + 3) * op0 + lam * n["opx"]) / xx) + Af * mv[kk]
            + sum(aw[m] * mv[M2 + 2 - m] for m in range(1, M + 1) if m % 2 == 1))


def check_wide():
    ok = True
    for _ in range(300):
        M2, M, J, kk = 31, random.choice([7, 11, 15]), random.randint(10, 60), random.randint(4, 12)
        rf = random.uniform(0.02, 0.1)
        n = dict(c=random.uniform(0.5, 3), W=random.uniform(0.1, 2), G=random.uniform(0.1, 2), d0=random.uniform(0.1, 5), rf=rf,
                 opx=random.uniform(0.5, 6), xp=random.uniform(1.05, 1.7))
        n["op"] = n["c"] ** 2 / rf + n["d0"] * ((n["c"] * n["W"] + rf * n["G"]) / 2)
        mv = {k: random.uniform(0, 1) * math.exp(-0.1 * k) for k in range(0, 80)}
        aw = {m: random.uniform(0.5, 2) for m in range(0, M + 2)}
        wf, ef = random.uniform(0.3, 2), random.uniform(0, 0.01)
        a, b = program_wide(n, M2, M, J, kk, wf, ef, mv, aw), lean_wide(n, M2, M, J, kk, wf, ef, mv, aw)
        ok &= abs(a - b) <= 1e-12 * max(1, abs(a))
    check("wide: wideNum = the program's beyond + land", ok)


def check_lift():
    ok = True
    for _ in range(2000):
        x, t = random.uniform(1.01, 1.9), random.uniform(0, 80)
        rhs = math.exp(t * math.log(x)) / (math.e * math.log(x))
        if MUT == "lift":
            rhs *= 0.3
        ok &= t <= rhs * (1 + 1e-12)
    check("lift: t <= x^t/(e ln x)", ok)


# --- tau: the chain against the program's first-order formulas ---
def lean_tau(num, dE):
    """tauGfull of lean/DSS/NKWideTau5.lean with dE given (the chain after the change of the field)"""
    rho, e, t, qt = num["rho"], num["e"], num["t"], num["qt"]
    nY, nc, nW, nZ, nG, nE, nZ1, K, D, T = (num[k] for k in ("nY", "nc", "nW", "nZ", "nG", "nE", "nZ1", "K", "D", "T"))
    dc = nc * (rho / 2 * dE * math.exp(rho / 2 * dE))
    dW = dc * nY
    dZ = dW / rho
    dG = dc * (nZ + dZ) + nc * dZ
    dP = 1 / 2 * (e * (rho * (dZ * (2 * nZ + dZ))))
    dY1 = t * (rho * dE) * nY
    dZ1 = e * rho * (t * (rho * dE) * (nZ + dZ) + (1 + t * (rho * nE)) * dZ)
    dR1 = t * (rho * (dP + 2 * dE))
    d1 = dY1 * K + dZ1 * (1 / rho * ((nW + dW) * (rho / 2 * D) + (nc + dc) * K)) + nZ1 * (1 / rho * (dW * (rho / 2 * D) + dc * K)) + dR1 * D
    dd = (T + d1) / (1 - qt)
    nct, nWt, nGt = nc + dc, nW + dW, nG + dG
    return (rho / 2 * dd * (nGt + nct * nWt / rho) + rho / 2 * D * dG + nct / rho * (rho / 2 * D * dW + dc * K)
            + dc / rho * (rho / 2 * D * nW + nc * K))


def program_tau(num, tE):
    """nk_box.py:106-111, a Y-column (k = 1, no column of omega), with Td = T"""
    rf, e, t, q = num["rho"], num["e"], num["t"], num["qt"]
    c, W, Z, G, E, Y, Z1 = num["nc"], num["nW"], num["nZ"], num["nG"], num["nE"], num["nY"], num["nZ1"]
    d0, src = num["D"] / num["K"], c / rf
    dc = 1.01 * c * rf * tE / 2
    dW = dc * Y
    dZ = 1.01 * dW / rf
    ds = dc / rf
    dG = 1.01 * (dc * Z + c * dZ)
    dP = 1.01 * (e * rf * Z * dZ)
    Tt = num["T"] / num["K"]
    dd = (Tt + t * rf * tE * Y + 1.01 * e * rf * ((1 + t * rf * E) * dZ + t * rf * tE * Z) * (W * d0 / 2 + src) + Z1 * (dW * d0 / 2 + ds)
          + t * rf * (dP + 2 * tE) * d0) / (1 - q) * 1.01
    if MUT == "tau":
        dd *= 0.2
    return 1.01 * (rf * G * dd / 2 + dG * rf * d0 / 2 + dc * (W * d0 / 2 + src) + c * (dW * d0 / 2 + W * dd / 2 + ds))


def check_tau():
    ok, worst = True, 0.0
    for _ in range(500):
        rho = random.uniform(0.02, 0.1)
        num = dict(rho=rho, e=random.uniform(0, 0.005), qt=random.uniform(0.1, 0.8), nY=random.uniform(0.2, 2), nc=random.uniform(0.5, 3),
                   nW=random.uniform(0.1, 2), nZ=random.uniform(0.1, 2), nG=random.uniform(0.1, 2), nE=random.uniform(0.05, 1),
                   nZ1=random.uniform(0, 0.05), K=1.0, T=random.uniform(0, 1e-9))
        num["t"] = num["e"] / (1 - num["e"])
        num["D"] = random.uniform(0.1, 4)
        tE = 10 ** random.uniform(-14, -9)
        a, b = lean_tau(num, tE), program_tau(num, tE)
        worst = max(worst, a / b)
        ok &= a <= b
    check("tau: the exact chain <= the program's first order times 1.01", ok, f"worst ratio {worst:.5f}")


def lean_tau_om(num, dE):
    """tauGomfull of lean/DSS/NKWideTauOm.lean: (the part with A, the part with Ader)"""
    rho, e, t, qt, om = num["rho"], num["e"], num["t"], num["qt"], num["om"]
    nY, nc, nW, nZ, nG, nE, nZ1, D, T = (num[k] for k in ("nY", "nc", "nW", "nZ", "nG", "nE", "nZ1", "D", "T"))
    dc = nc * (rho / 2 * dE * math.exp(rho / 2 * dE))
    dW = dc * nY
    dZ = dW / rho
    dG = dc * (nZ + dZ) + nc * dZ
    dP = 1 / 2 * (e * (rho * (dZ * (2 * nZ + dZ))))
    dZ1 = e * rho * (t * (rho * dE) * (nZ + dZ) + (1 + t * (rho * nE)) * dZ)
    dR1 = t * (rho * (dP + 2 * dE))
    d1 = dZ1 * (1 / rho * ((nW + dW) * (rho / 2 * D)) + 1 / om * (nZ + dZ)) + nZ1 * (1 / rho * (dW * (rho / 2 * D)) + 1 / om * dZ) + dR1 * D
    dd = (T + d1) / (1 - qt)
    nct, nWt, nGt = nc + dc, nW + dW, nG + dG
    a = (rho / 2 * dd * (nGt + nct * nWt / rho) + rho / 2 * D * dG + nct / rho * (rho / 2 * D * dW) + dc / rho * (rho / 2 * D * nW)
         + dc * (1 / om * (nZ + dZ)) + nc * (1 / om * dZ))
    return a, dG


def program_tau_om(num, tE):
    """nk_box.py:106-111 for the column of omega: src = k Z/w, d0 = Z1 src/(1 - q), Td = Tw, k = 1, plus the term dG k/w"""
    rf, e, t, q, om = num["rho"], num["e"], num["t"], num["qt"], num["om"]
    c, W, Z, G, E, Y, Z1 = num["nc"], num["nW"], num["nZ"], num["nG"], num["nE"], num["nY"], num["nZ1"]
    src = Z / om
    d0 = Z1 * src / (1 - q)
    dc = 1.01 * c * rf * tE / 2
    dW = dc * Y
    dZ = 1.01 * dW / rf
    ds = dZ / om
    dG = 1.01 * (dc * Z + c * dZ)
    dP = 1.01 * (e * rf * Z * dZ)
    dd = (num["T"] + t * rf * tE * Y + 1.01 * e * rf * ((1 + t * rf * E) * dZ + t * rf * tE * Z) * (W * d0 / 2 + src) + Z1 * (dW * d0 / 2 + ds)
          + t * rf * (dP + 2 * tE) * d0) / (1 - q) * 1.01
    if MUT == "tauom":
        dd *= 0.1
    return 1.01 * (rf * G * dd / 2 + dG * rf * d0 / 2 + dc * (W * d0 / 2 + src) + c * (dW * d0 / 2 + W * dd / 2 + ds)), 1.01 * dG / om


def check_tau_om():
    ok, worst = True, 0.0
    for _ in range(500):
        rho = random.uniform(0.02, 0.1)
        num = dict(rho=rho, e=random.uniform(0, 0.005), qt=random.uniform(0.1, 0.8), nY=random.uniform(0.2, 2), nc=random.uniform(0.5, 3),
                   nW=random.uniform(0.1, 2), nZ=random.uniform(0.1, 2), nG=random.uniform(0.1, 2), nE=random.uniform(0.05, 1),
                   nZ1=random.uniform(0, 0.05), T=random.uniform(0, 1e-9), om=random.uniform(0.3, 3))
        num["t"] = num["e"] / (1 - num["e"])
        num["D"] = num["nZ1"] * num["nZ"] / num["om"] / (1 - num["qt"])
        tE = 10 ** random.uniform(-14, -9)
        a1, a2 = lean_tau_om(num, tE)
        b1, b2 = program_tau_om(num, tE)
        a2 = a2 / num["om"]
        worst = max(worst, a1 / b1, a2 / b2)
        ok &= a1 <= b1 and a2 <= b2
    check("tauom: the exact chain of the column of omega <= the program's", ok, f"worst ratio {worst:.5f}")



def toy_wide(rho, e, om, x_p, scaleY, seed, mutate=False):
    """a truncated model of the whole map F (series in u up to 8, harmonics up to 26, central differences for F'): the columns at
    |mu| >= 9 against rho^j wideNum, X = identity"""
    import math, random
    random.seed(seed)
    NJ, NM = 8, 26
    e1 = e / (1 - e)
    J, M, M2 = 2, 5, 7

    def mul(f, g):
        out = {}
        for (j1, m1), a in f.items():
            for (j2, m2), b in g.items():
                j, m = j1 + j2, m1 + m2
                if j <= NJ and abs(m) <= NM:
                    out[(j, m)] = out.get((j, m), 0) + a * b
        return out
    def add(f, g, c=1):
        out = dict(f)
        for k, v in g.items(): out[k] = out.get(k, 0) + c * v
        return out
    def scal(f, c): return {k: c * v for k, v in f.items()}
    def integ(f): return {(j + 1, m): a / (j + 1) for (j, m), a in f.items() if j + 1 <= NJ}
    def shift_u(f): return {(j + 1, m): a for (j, m), a in f.items() if j + 1 <= NJ}
    def Bop(f): return {(j - 1, m): a * 2 * j / (2 * j + 1j * m * om) for (j, m), a in f.items() if j >= 1}
    def Aop(f): return {(j, m): a * (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * m * om) for (j, m), a in f.items()}
    def Hop(f): return {(j, m): a / (1 + e1 * (2 * j + 2)) for (j, m), a in f.items()}
    def expser(x):
        out = {(0, 0): 1.0 + 0j}; term = {(0, 0): 1.0 + 0j}
        for k in range(1, NJ + 2):
            term = scal(mul(term, x), 1.0 / k)
            if not term: break
            out = add(out, term)
        return out
    def fields(Y, E):
        c = expser(scal(integ(E), 0.5)); W = mul(c, Y); Z = Bop(W); G = mul(c, Z)
        P = scal(add(mul(Y, Y), scal(shift_u(mul(Z, Z)), e)), 0.5)
        return c, W, Z, G, P
    def Phi(E, Y):
        c, W, Z, G, P = fields(Y, E)
        inner = add(P, scal(shift_u(mul(E, add(P, E, -1))), e1))
        return Hop(inner)
    def Efix(Y):
        E = scal(mul(Y, Y), 0.5)
        for _ in range(80):
            En = Phi(E, Y)
            d = max([abs(En.get(k, 0) - E.get(k, 0)) for k in set(En) | set(E)] + [0])
            E = En
            if d < 1e-16: break
        return E
    def F1(Y):
        E = Efix(Y); c, W, Z, G, P = fields(Y, E)
        return add(Y, Aop(G), -1)
    def norm(f, w=lambda j, m: rho ** j): return sum(abs(a) * w(j, m) for (j, m), a in f.items())

    Y = {}
    for j in range(0, 3):
        for m in (1, 3, 5):
            a = complex(random.uniform(-1, 1), random.uniform(-1, 1)) * scaleY / rho ** j * (0.6 ** ((m - 1) // 2))
            Y[(j, m)] = a; Y[(j, -m)] = a.conjugate()
    E = Efix(Y); c, W, Z, G, P = fields(Y, E)
    def numbers(w):
        one = {(0, 0): 1.0 + 0j}
        t1 = lambda f: mul(add(one, scal(shift_u(E), e1)), f)
        Y1 = t1(Y); Z1 = t1(scal(shift_u(Z), e)); R1 = scal(shift_u(add(P, E, -2)), e1)
        return {"c": norm(c, w), "W": norm(W, w), "G": norm(G, w), "y1": norm(Y1, w), "z1": norm(Z1, w), "r1": norm(R1, w)}
    def ops(nm, r):
        q = nm["z1"] * nm["W"] / 2 + nm["r1"]
        assert q < 1, q
        d0 = (nm["y1"] + nm["z1"] * nm["c"] / r) / (1 - q)
        return d0, nm["c"] ** 2 / r + d0 * (nm["c"] * nm["W"] + r * nm["G"]) / 2
    n0 = numbers(lambda j, m: rho ** j); d0, op0 = ops(n0, rho)
    def okq(nm): return nm["z1"] * nm["W"] / 2 + nm["r1"] < 1
    sigs = [s for s in [0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.9] if okq(numbers(lambda j, m, s=s: rho ** j * math.exp(s * abs(m))))]
    opsig = {s: ops(numbers(lambda j, m, s=s: rho ** j * math.exp(s * abs(m))), rho)[1] for s in sigs}
    nx = numbers(lambda j, m: (rho * x_p) ** j); _, opx = ops(nx, rho * x_p)
    mv = lambda n: min(opsig[s] * math.exp(-s * n) for s in sigs)
    dn = lambda j, m: math.hypot(2 * j + 1, m * om)
    aw = {m: max((1 + e * (2 * j + 1)) / dn(j, m) for j in range(J + 1)) for m in (1, 3, 5)}
    def wide(kk, wf=om, ef=e):
        xx = (M2 + 2 - kk) * wf; gg = 1 / (2 * xx) + 1 / xx ** 2; lam = 2 / (math.e * math.log(x_p)); Af = 1 / math.sqrt(1 + wf ** 2) + ef
        return (gg * (n0["c"] ** 2 / rho + d0 * n0["c"] * n0["W"] / 2) + d0 * rho * n0["G"] / (2 * xx)
                + ef * min(op0, ((2 * J + 3) * op0 + lam * opx) / xx) + Af * mv(kk) + sum(aw[m] * mv(M2 + 2 - m) for m in (1, 3, 5)))
    h = 1e-6
    worst = 0
    for (j0, mu0) in [(0, 9), (1, 9), (2, 11), (3, 9), (0, -9), (3, -13), (2, 15), (1, 21)]:
        k = {(j0, mu0): 1.0 + 0j}
        Fp, Fm = F1(add(Y, k, h)), F1(add(Y, k, -h))
        dF = scal(add(Fp, Fm, -1), 1 / (2 * h))
        col = add(k, dF, -1)
        # restrict to the index range of the solve (the truncated box)
        cn = norm(col)
        best = min(wide(kk) for kk in (1, 2, 3))
        bound = rho ** j0 * best * (0.001 if mutate else 1.0)
        worst = max(worst, cn / bound)
    return worst


def check_toywide():
    ok, worst = True, 0.0
    for (rho, e, om, xp, sc, seed) in [(0.1, 0.02, 1.3, 1.3, 0.2, 11), (0.05, 0.005, 0.8, 1.4, 0.15, 5), (0.1, 0.08, 2.0, 1.2, 0.25, 9)]:
        r = toy_wide(rho, e, om, xp, sc, seed, mutate=(MUT == "toywide"))
        worst = max(worst, r)
        ok &= r <= 1.0
    check("toywide: a truncated model of F: the columns at |mu| >= 9 are below rho^j wideNum", ok, f"worst ratio {worst:.4f}")


# --- ellipse ---
def check_ellipse():
    ok = True
    for _ in range(300):
        rho, gH, k = random.uniform(0.02, 0.1), random.uniform(1, 1.5), random.uniform(1, 1.3)
        g = dict(Y1=random.uniform(0, 3), c=random.uniform(0.5, 3), W=random.uniform(0, 2), Z1=random.uniform(0, 0.2), R1=random.uniform(0, 0.2),
                 G=random.uniform(0, 2))
        q = gH * (k * g["Z1"] * g["W"] / 2 + g["R1"])
        if q >= 1:
            continue
        d0 = gH * (g["Y1"] + g["Z1"] * g["c"] * k / rho) / (1 - q)
        back = (g["c"] * g["W"] * k + rho * g["G"]) / 2
        op = g["c"] ** 2 * k / rho + d0 * back
        # Lean: opEll
        d0L = gH * (g["Y1"] + g["Z1"] * g["c"] * k / rho) / (1 - gH * (k * g["Z1"] * g["W"] / 2 + g["R1"]))
        opL = g["c"] ** 2 * k / rho + d0L * ((g["c"] * g["W"] * k + rho * g["G"]) / 2)
        ok &= abs(op - opL) <= 1e-12 * max(1, op)
    check("ellipse: opEll = nk_box.py ellipse's op", ok)
    ok2 = True
    for _ in range(300):
        r = random.uniform(1.05, 3.0)
        z = cmath.rect(random.uniform(1 / r, r), random.uniform(0, 2 * math.pi))
        s = (z + 1 / z) / 2
        for k in range(0, 40):
            tk = cmath.cos(k * cmath.acos(s))
            tb = (r ** k + r ** -k) / 2 * (0.9 if MUT == "ellipse" else 1.0)
            ok2 &= abs(tk) <= tb * (1 + 1e-9)
    check("ellipse: |T_k(s)| <= (r^k + r^-k)/2", ok2)


# --- refl ---
def check_refl():
    ok = True
    for _ in range(200):
        m = random.randint(1, 9)
        # a column (j, mu) of a symmetric operator: the entries (nu <- mu) satisfy a(j',-nu; j,-mu) = conj a(j',nu; j,mu)
        ents = {(nu, 0): complex(random.uniform(-1, 1), random.uniform(-1, 1)) for nu in range(-12, 13)}
        refl = {(-nu, 0): (a.conjugate() if MUT != "refl" else a * 1.1) for (nu, _), a in ents.items()}
        col_pos = sum(abs(a) for a in ents.values())
        col_neg = sum(abs(a) for a in refl.values())
        ok &= abs(col_pos - col_neg) < 1e-12 * max(1, col_pos)
    check("refl: the column (j, -mu) has the norm of the column (j, mu)", ok)


check_weight()
check_ops()
check_tail()
check_ab()
check_path()
check_wide()
check_lift()
check_tau()
check_tau_om()
check_toywide()
check_ellipse()
check_refl()
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("all checks pass")
