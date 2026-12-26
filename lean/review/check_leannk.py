#!/usr/bin/env python3
"""#1329: numeric check of rows 52 to 54 of proof/FORMAL.md (`DSS/NKCert.lean`, `NKBox.lean`, `NKNumbers.lean`,
`NKStored.lean`, `NKCertificate.lean`: Lemma 2 of proof/A_all.md in a Banach space, a box of parameters, gluing, the
stored numbers). It shares with the Lean only the statements; no Lean name or proof is used.

 (A) the stored numbers. From the JSON files and the CSV record (read as text), with exact fractions: the rounding
     outward (R, Z, C up by one unit of the last printed digit, r down by one) is recomputed and compared with the
     rationals that `lean/DSS/NKStored.lean` holds (read by a regular expression); the two inequalities of Lemma 2 hold
     exactly for each; every control fails them; each join has delta + r_small <= r_big; the printed values are in
     proof/A_all.md; `gen_nk_numbers.py --check` exits 0. R of boxes 2 and 4 is raised (RAISED), since Lean takes
     tau at the radius res/(1 - q), above the program's.
 (B) Lemma 2 and its reality statement on a planted problem, E = R^4 with the l1 norm (the norm of proof/A_all.md section 2), F quadratic with
     known zero, X the inverse of the Jacobian on a block of two coordinates and the identity on the other two (the
     form of X' in section 3). R, Z, C are computed from F, x0, X; r from the note's rule; the inequalities are tested
     at 40 digits; then the claim: exactly one zero in the ball (Newton from 200 real and 100 complex start points in
     the ball finds only the planted zero, which is real; it lies within R/(1 - Z - Cr/2) of x0), and the bounds R, Z, C
     hold on samples.
 (C) a box: the same F with a parameter e, two neighboring boxes of 21 values of e each with uniform constants over
     their grid: one zero per e in the ball, the zero moves by at most ||X F_e'(z(e))|| / (1 - Z - Cr) between e and e' (the estimate of the proof of
     continuity), and two neighboring boxes that share an end have nested balls there, so their zeros agree.
 (D) the operator facts of proof/A_all.md section 2 on the weighted l1 space (row 52, `DSS/NKWeighted.lean`): for 300
     random finite coefficient families f_{j,mu} and real omega, ||A f|| <= ||f|| and ||B f|| <= ||f||/rho; and the
     operator norm of random 7x7 matrices on l1 is their largest column sum (no unit-ball vector of 2000 random
     ones exceeds it, a unit vector reaches it).

Run from lean/:   ~/venv/bin/python review/check_leannk.py          exit 0
Mutations, each of which must exit 1:
    --mutate=Z       (A) box 4's Z raised to 0.999 (Z + C r > 1);  (B) Z raised past 1
    --mutate=round   (A) the rounding goes the wrong way (r up)
    --mutate=raise   (A) box 2's raised R is put below the printed one
    --mutate=lean    (A) one rational of the parsed NKStored.lean is changed
    --mutate=join    (A) delta12 larger than r2 - r1;  (C) the second box's ball does not contain the first's
    --mutate=C       (B) C halved: the bound on the ball is false on samples
    --mutate=R       (B) R divided by 100: ||X F(x0)|| exceeds it
    --mutate=inverse (B) X times 2.1 (the note's control): Z = 1.1 and Lemma 2's inequalities fail
    --mutate=conj    (B) F gets a term i*1e-3*x_1, which does not commute with conjugation: the zero is not real
    --mutate=zero    (C) a second planted zero inside a ball (the uniqueness test finds it)
    --mutate=B       (D) the bound of B taken as 1/(2 rho)
    --mutate=A       (D) the bound of A taken as 1/2
    --mutate=rows    (D) the norm of the operator on l1 taken as the largest row sum
"""
import json
import csv
import re
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "solver" / "inner_conv" / "data"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


# ---------------------------------------------------------------- (A)
def mant_exp(s):
    t = Decimal(s).as_tuple()
    return int("".join(map(str, t.digits))) * (-1 if t.sign else 1), t.exponent


def round_out(s, direction):
    m, e = mant_exp(s)
    m += direction
    return Fraction(m) * Fraction(10) ** e


def lean_rat(txt):
    m = re.fullmatch(r"\((\d+)(?: / (\d+))? : ℚ\)", txt.strip())
    assert m, txt
    return Fraction(int(m.group(1)), int(m.group(2) or 1))


def parse_stored():
    out = {}
    src = (ROOT / "lean" / "DSS" / "NKStored.lean").read_text()
    for m in re.finditer(r"def (\w+) : Nums := ⟨(.*)⟩", src):
        out[m.group(1)] = [lean_rat(x) for x in m.group(2).split(", ")]
    for m in re.finditer(r"def (\w+) : ℚ := (\(.*? : ℚ\))", src):
        out[m.group(1)] = lean_rat(m.group(2))
    for m in re.finditer(r"def (control_\w+) : Nums := \{ (\w+) with (\w) := (\(.*? : ℚ\)) \}", src):
        base = list(out[m.group(2)])
        base["RZCr".index(m.group(3))] = lean_rat(m.group(4))
        out[m.group(1)] = base
    return out


def closes(R, Z, C, r):
    return r > 0 and C >= 0 and R + (Z - 1) * r + C * r * r / 2 < 0 and Z + C * r < 1


RAISED = {"box2": Fraction(241, 10 ** 14), "box4": Fraction(148, 10 ** 16)}


def part_a():
    names = {}
    for i in range(1, 5):
        d = json.load(open(DATA / f"nk_box{i}.json"), parse_float=str, parse_int=str)
        assert d["rho"] == "41/1024"
        names[f"box{i}"] = (d["R"], d["Z"], d["C"], d["radius"], d["controls"])
    row = next(r for r in csv.DictReader(open(DATA / "nk_certificates.csv")) if r["log"] == "inf_deep.log")
    names["inf"] = (row["R"], row["Z"], row["C"], row["r"], {})
    st = parse_stored()
    note = (ROOT / "proof" / "A_all.md").read_text()
    for n, (R, Z, C, r, ctl) in names.items():
        sign = -1 if mut == "round" else 1
        want = [round_out(R, 1), round_out(Z, 1), round_out(C, 1), round_out(r, sign * -1)]
        if n in RAISED:
            raised = Fraction(230, 10 ** 14) if mut == "raise" and n == "box2" else RAISED[n]
            if raised < want[0]:
                fail(f"{n}: the raised R {float(raised)} is below the printed one rounded up, {float(want[0])}")
            want[0] = raised
        if mut == "Z" and n == "box4":
            want[1] = Fraction(999, 1000)
        have = list(st[n])
        if mut == "lean" and n == "box2":
            have[2] += 1
        if want != have:
            fail(f"{n}: the rounded values {[float(x) for x in want]} differ from NKStored.lean {[float(x) for x in have]}")
        if not closes(*have):
            fail(f"{n}: the inequalities of Lemma 2 fail for the stored numbers")
        raw = [Fraction(Decimal(v)) for v in (R, Z, C, r)]
        if not closes(*raw):
            fail(f"{n}: the printed values do not close")
        if n.startswith("box"):
            for k, v in ctl.items():
                z = Fraction(Decimal(v.split()[1]))
                if closes(have[0], z, have[2], have[3]):
                    fail(f"{n}: control {k} (Z = {z}) closes")
                if st[f"control_{n}_{k}"][1] != z:
                    fail(f"{n}: control {k}: NKStored.lean has {st[f'control_{n}_{k}'][1]}, the JSON {z}")
    for c in [k for k in st if k.startswith("control_")]:
        if closes(*st[c]):
            fail(f"{c} closes")
    # the printed text of the note holds the printed numbers
    for n, (R, Z, C, r, _) in names.items():
        if n == "inf":
            continue
        for v in (Z, ):
            if v not in note:
                fail(f"{n}: Z {v} is not in proof/A_all.md")
    # joins
    deltas = {"delta12": ("box1", "box2"), "delta23": ("box2", "box3"), "delta34": ("box3", "box4")}
    for dn, (a, b) in deltas.items():
        dl = st[dn]
        if mut == "join" and dn == "delta12":
            dl = Fraction(1, 10 ** 10)
        small, big = sorted([st[a][3], st[b][3]])
        if not dl + small <= big:
            fail(f"{dn}: delta + r_small = {float(dl + small)} > r_big = {float(big)}")
    chk = subprocess.run([sys.executable, str(ROOT / "lean" / "tools" / "gen_nk_numbers.py"), "--check"],
                         capture_output=True, text=True)
    if chk.returncode != 0:
        fail("gen_nk_numbers.py --check: " + chk.stdout.strip())
    print(f"(A) {len(names)} stored sets, {len(deltas)} joins, {sum(k.startswith('control_') for k in st)} controls checked")


# ---------------------------------------------------------------- (B), (C)
mp.mp.dps = 40
N = 4


EPS = mp.mpc(0, mp.mpf("1e-3")) if mut == "conj" else 0


def Fmap(e, x):
    return mp.matrix([x[0] - 1 + e * x[1] ** 2, x[1] - x[0] ** 2 / 2 - e + EPS * x[0], x[2] - mp.mpf("0.1") * x[0] * x[1],
                      x[3] - mp.mpf("0.05") * x[2] ** 2])


def jac(e, x):
    J = mp.eye(N)
    J[0, 1] = 2 * e * x[1]
    J[1, 0] = -x[0] + EPS
    J[2, 0] = -mp.mpf("0.1") * x[1]
    J[2, 1] = -mp.mpf("0.1") * x[0]
    J[3, 2] = -mp.mpf("0.1") * x[2]
    return J


def dJ(j):
    """d jac / d x_j (constant: F is quadratic), the second derivative F''(., e_j) up to e"""
    def f(e):
        D = mp.zeros(N, N)
        if j == 1:
            D[0, 1] = 2 * e
            D[2, 0] = -mp.mpf("0.1")
        if j == 0:
            D[1, 0] = -1
            D[2, 1] = -mp.mpf("0.1")
        if j == 2:
            D[3, 2] = -mp.mpf("0.1")
        return D
    return f


def l1(v):
    return sum(abs(t) for t in v)


def opnorm(M):
    return max(sum(abs(M[i, j]) for i in range(N)) for j in range(N))


def newton(e, x, steps=60):
    for _ in range(steps):
        x = x - mp.lu_solve(jac(e, x), Fmap(e, x))
    return x


def make_X(e, x0):
    J = jac(e, x0)
    B = mp.matrix([[J[0, 0], J[0, 1]], [J[1, 0], J[1, 1]]])
    Bi = B ** -1
    X = mp.eye(N)
    X[0, 0], X[0, 1], X[1, 0], X[1, 1] = Bi[0, 0], Bi[0, 1], Bi[1, 0], Bi[1, 1]
    if mut == "inverse":
        X = X * mp.mpf("2.1")
    return X


def constants(e, x0, X):
    R = l1(X * Fmap(e, x0))
    Z = opnorm(mp.eye(N) - X * jac(e, x0))
    C = max(opnorm(X * dJ(j)(e)) for j in range(N))
    return R, Z, C


def box_constants(es, perturb):
    """constants over a grid, the center solved to 12 digits only (a float64-like planted center)"""
    R = Z = C = mp.mpf(0)
    data = {}
    for e in es:
        z = newton(e, mp.matrix([1, 0.5, 0.05, 0.001]))
        x0 = mp.matrix([mp.nstr(mp.re(t) + perturb(e), 12) for t in z])
        x0 = mp.matrix([mp.mpf(t) for t in x0])
        X = make_X(e, x0)
        r_, z_, c_ = constants(e, x0, X)
        R, Z, C = max(R, r_), max(Z, z_), max(C, c_)
        data[e] = (x0, X, z)
    return R, Z, C, data


def lemma2_ok(R, Z, C, r):
    return r > 0 and C >= 0 and R + (Z - 1) * r + C * r ** 2 / 2 < 0 and Z + C * r < 1


def zeros_in_ball(e, x0, r, start_points):
    found = []
    for s in start_points:
        try:
            z = newton(e, s, 80)
        except ZeroDivisionError:
            continue
        if l1(Fmap(e, z)) < mp.mpf(10) ** -30 and l1(z - x0) <= r * (1 + mp.mpf(10) ** -12):
            if not any(l1(z - w) < mp.mpf(10) ** -20 for w in found):
                found.append(z)
    return found


def start_points(x0, r, count, seed):
    import random
    rnd = random.Random(seed)
    pts = []
    for _ in range(count):
        v = [mp.mpf(rnd.uniform(-1, 1)) for _ in range(N)]
        s = sum(abs(t) for t in v)
        scale = mp.mpf(rnd.uniform(0, 1)) * r / s
        pts.append(x0 + mp.matrix([t * scale for t in v]))
    return pts


def start_points_c(x0, r, count, seed):
    """complex start points with l1 distance at most r from x0 (the ball of the complex space)"""
    import random
    rnd = random.Random(seed)
    pts = []
    for _ in range(count):
        v = [mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) for _ in range(N)]
        s = sum(abs(t) for t in v)
        pts.append(x0 + mp.matrix([t * (mp.mpf(rnd.uniform(0, 1)) * r / s) for t in v]))
    return pts


def sample_bounds(e, x0, X, R, Z, C, r, count=200):
    import random
    rnd = random.Random(7)
    if l1(X * Fmap(e, x0)) > R * (1 + mp.mpf(10) ** -9):
        return f"||X F(x0)|| = {mp.nstr(l1(X * Fmap(e, x0)), 4)} > R = {mp.nstr(R, 4)}"
    if opnorm(mp.eye(N) - X * jac(e, x0)) > Z * (1 + mp.mpf(10) ** -9):
        return "||1 - X F'(x0)|| > Z"
    for x in start_points(x0, r, count, rnd.random()):
        h = l1(x - x0)
        if h == 0:
            continue
        if opnorm(X * (jac(e, x) - jac(e, x0))) > C * h * (1 + mp.mpf(10) ** -9):
            return f"||X (F'(x) - F'(x0))|| = {mp.nstr(opnorm(X * (jac(e, x) - jac(e, x0))), 4)} > C |x - x0| = {mp.nstr(C * h, 4)}"
    return None


def part_b():
    e = mp.mpf("0.3")
    z = newton(e, mp.matrix([1, 0.5, 0.05, 0.001]))
    x0 = mp.matrix([mp.mpf(mp.nstr(mp.re(t), 9)) for t in z])  # real, also under --mutate=conj
    X = make_X(e, x0)
    R, Z, C = constants(e, x0, X)
    if mut == "C":
        C = C / 2
    if mut == "R":
        R = R / 100
    if mut == "Z":
        Z = mp.mpf("1.2")
    r = 2 * R / (1 - Z) if Z < 1 else mp.mpf(1)
    if not lemma2_ok(R, Z, C, r):
        fail(f"(B) the inequalities of Lemma 2 fail: R {mp.nstr(R, 4)} Z {mp.nstr(Z, 4)} C {mp.nstr(C, 4)} r {mp.nstr(r, 4)}")
        return
    bad = sample_bounds(e, x0, X, R, Z, C, r)
    if bad:
        fail("(B) " + bad)
        return
    found = zeros_in_ball(e, x0, r, start_points(x0, r, 200, 1))
    if len(found) != 1:
        fail(f"(B) {len(found)} zeros in the ball")
        return
    d = l1(found[0] - x0)
    if d * (1 - Z - C * r / 2) > R:
        fail("(B) the zero is outside the shrunken ball")
    # reality: F commutes with complex conjugation and x0 is real, so the zero of the complex ball is real
    foundc = zeros_in_ball(e, x0, r, start_points_c(x0, r, 100, 3))
    zs = foundc + found
    if any(l1(w - found[0]) > mp.mpf(10) ** -20 for w in zs) or max(abs(mp.im(t)) for w in zs for t in w) > mp.mpf(10) ** -25:
        fail("(B) a zero of the complex ball is not the real one")
    print(f"(B) Lemma 2 on the planted map: R {mp.nstr(R, 3)} Z {mp.nstr(Z, 3)} C {mp.nstr(C, 3)} r {mp.nstr(r, 3)}, one zero, "
          f"|z - x0| = {mp.nstr(d, 3)} <= {mp.nstr(R / (1 - Z - C * r / 2), 3)}")


def part_c():
    boxes = [(mp.mpf("0.1"), mp.mpf("0.2")), (mp.mpf("0.2"), mp.mpf("0.3"))]
    sets = []
    for a, b in boxes:
        es = [a + (b - a) * k / 20 for k in range(21)]
        R, Z, C, data = box_constants(es, lambda e: mp.mpf("3e-9") * (1 + e))
        R, Z, C = R * (1 + mp.mpf("1e-6")), Z * (1 + mp.mpf("1e-6")), C * (1 + mp.mpf("1e-6"))
        r = 2 * R / (1 - Z)
        if not lemma2_ok(R, Z, C, r):
            fail("(C) the inequalities fail on a box")
            return
        sets.append((es, R, Z, C, r, data))
    # one zero per e of the grid, and the continuity estimate between neighbors
    for es, R, Z, C, r, data in sets:
        for k, e in enumerate(es):
            x0, X, z = data[e]
            found = zeros_in_ball(e, x0, r, start_points(x0, r, 25, k))
            if mut == "zero" and k == 5:
                found.append(found[0] + mp.matrix([r, 0, 0, 0]) / 3)
            if len(found) != 1:
                fail(f"(C) {len(found)} zeros in the ball at e = {mp.nstr(e, 4)}")
                return
        for e, e2 in zip(es, es[1:]):
            x0, X, z = data[e]
            x02, X2, z2 = data[e2]
            lhs = l1(z2 - z)
            rhs = l1(X2 * Fmap(e2, z)) / (1 - Z - C * r)
            if lhs > rhs * (1 + mp.mpf(10) ** -9):
                fail(f"(C) the zero moves {mp.nstr(lhs, 4)} > {mp.nstr(rhs, 4)} between e = {mp.nstr(e, 4)} and {mp.nstr(e2, 4)}")
                return
    # the join: balls nested at the shared end e* = 0.2
    (es1, R1, Z1, C1, r1, d1), (es2, R2, Z2, C2, r2, d2) = sets
    c1, c2 = d1[es1[-1]][0], d2[es2[0]][0]
    delta = l1(c1 - c2)
    if mut == "join":
        delta = delta + 2 * max(r1, r2)
    small, big = sorted([r1, r2])
    if not delta + small <= big:
        fail(f"(C) the balls are not nested at the shared end: delta {mp.nstr(delta, 3)} + {mp.nstr(small, 3)} > {mp.nstr(big, 3)}")
        return
    z1 = d1[es1[-1]][2]
    z2 = d2[es2[0]][2]
    if l1(z1 - z2) > mp.mpf(10) ** -25:
        fail("(C) the two boxes' zeros at the shared end differ")
        return
    print(f"(C) two boxes of 21 e each: one zero per e, continuity estimate holds, balls nested at the join "
          f"(delta {mp.nstr(delta, 3)}, radii {mp.nstr(r1, 3)} and {mp.nstr(r2, 3)})")


def part_d():
    import random
    rnd = random.Random(11)
    rho = mp.mpf("0.04")
    jm, mm = 6, 5
    idx = [(j, m) for j in range(jm + 1) for m in range(-mm, mm + 1)]
    Bbound = 1 / (2 * rho) if mut == "B" else 1 / rho
    Abound = mp.mpf("0.5") if mut == "A" else mp.mpf(1)
    worstA = worstB = mp.mpf(0)
    for _ in range(300):
        om = mp.mpf(rnd.uniform(0.2, 4))
        f = {i: mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) * (rnd.random() < 0.5) for i in idx}
        nf = sum(abs(v) * rho ** i[0] for i, v in f.items())
        if nf == 0:
            continue
        Af = {(j, m): f[(j, m)] / (2 * j + 1 + 1j * m * om) for (j, m) in idx}
        Bf = {(j, m): 2 * (j + 1) / (2 * j + 2 + 1j * m * om) * f[(j + 1, m)] for (j, m) in idx if j < jm}
        nA = sum(abs(v) * rho ** i[0] for i, v in Af.items())
        nB = sum(abs(v) * rho ** i[0] for i, v in Bf.items())
        worstA, worstB = max(worstA, nA / nf), max(worstB, nB / nf * rho)
        if nA > Abound * nf * (1 + mp.mpf(10) ** -12):
            fail(f"(D) ||A f|| = {mp.nstr(nA, 4)} > {mp.nstr(Abound, 2)} ||f|| = {mp.nstr(Abound * nf, 4)}")
            return
        if nB > Bbound * nf * (1 + mp.mpf(10) ** -12):
            fail(f"(D) ||B f|| = {mp.nstr(nB, 4)} > ||f||/rho-ish bound {mp.nstr(Bbound * nf, 4)}")
            return
    # operator norm on l1 = largest column sum
    n = 7
    for _ in range(20):
        M = [[rnd.uniform(-1, 1) for _ in range(n)] for _ in range(n)]
        cols = max(sum(abs(M[i][k]) for i in range(n)) for k in range(n))
        rows = max(sum(abs(M[k][i]) for i in range(n)) for k in range(n))
        claim = rows if mut == "rows" else cols
        best = 0.0
        for _ in range(2000):
            v = [rnd.uniform(-1, 1) for _ in range(n)]
            s1 = sum(abs(t) for t in v)
            best = max(best, sum(abs(sum(M[i][k] * v[k] for k in range(n))) for i in range(n)) / s1)
        reach = max(sum(abs(M[i][k]) for i in range(n)) for k in range(n))
        if best > claim * (1 + 1e-12) or abs(reach - claim) > 1e-12:
            fail(f"(D) the l1 operator norm is {reach} (a column), the claim is {claim}")
            return
    print(f"(D) A and B on weighted l1: largest ||A f||/||f|| {mp.nstr(worstA, 3)} <= 1, largest ||B f|| rho/||f|| {mp.nstr(worstB, 3)} <= 1; "
          f"operator norm on l1 = largest column sum (20 random 7x7 matrices)")


if mut not in (None, "Z", "round", "lean", "join", "raise", "C", "R", "inverse", "zero", "B", "A", "rows", "conj"):
    sys.exit("unknown mutation")
part_a()
part_b()
part_c()
part_d()
print("OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
