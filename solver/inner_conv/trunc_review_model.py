#!/usr/bin/env python3
"""trunc_review_model.py: review of proof/A_all_truncation.md point 1 (#361): is conv.py's system the model of proof/A_lemmas_M.md section 1?

Formal power series in z = u = xi^2 with symbolic coefficients (sympy), rho = 1 (conv.py's factors rho^j are the rescaling u -> rho u of every field and change nothing).
Harmonics at M = 3: odd mu, |mu| <= M for P, Q (= S/z), V; even nu, |nu| <= M + 1 for C and E. Both systems are built from the same free coefficients P_(j,mu).
  model (A_lemmas_M.md section 1; D = xi P, S = z Q, V = Q - (1 + s) P, s = i mu w, W = V + [(C-1) Q], E = [P^2/2]; [.] projects its product onto the result's harmonics):
        2 z P' = V + [(C-1) Q];   C' = [C E]/2;   V' = V/(2 z^2) + ([(C-1) Q] + [(C-1) W])/(2 z^2) + (-(2 + s) Q - (1 + s) W + [C E P])/(2 z).
  [C E P] is read as [[C E] P], the code of inner_np.py (r2 = mul(C, xi dD) + mul(cE, D) - mul(C, D) with cE = mul(C, E)); the other reading, one projection of the triple product, is the control 'triple'.
  conv   (conv.py at e = 0, read from its code): G_m = C_m / 2m, C_m = [sum_(l<m) G_l E_(m-1-l)], S_j = (2j + 1 + s) D_j - sum_(l<j) [G_(j-l) S_l],
         residual_j = (2j + 2 + s) S_j - sum_(l = 1..j+1) 2 l [D_l G_(j+1-l)] - sum_(l = 0..j) [C_(j+1-l) D_l].
The first equation of the model fixes Q_j, V_j from P and its C' equation fixes C, as conv.py's S and G. What is left is the V' equation: its coefficient of z^(j-1) must equal a fixed
multiple of conv's residual_j, for every j, every harmonic and every value of the P_(j,mu) and w (the ratio is printed; sympy simplifies it to a number).
    trunc_review_model.py [J=3] [--M=3] [--numeric=1] [--mutate=triple|ecut|nocut]      --numeric=1: the P_(j,mu) are random rationals and w = 37/10 (exact arithmetic, any J and M; the identity is then tested at one point)
         exit 0 when the ratio is one number at every order and the three controls give none; with --mutate=X only the mutated comparison runs and it must exit 1
--mutate=triple: the model's [C E P] as one projection of the triple product;  ecut: conv's side with E not projected (the model's with);  nocut: no projection at all, on both sides."""
import sys

import sympy as sp
from mpmath import mp, mpc, mpf

mp.dps = 60

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]
M = int(kw.get("M", 3)); NUM = "numeric" in kw; w = mpf(37) / 10 if NUM else sp.Symbol("w"); I = mpc(0, 1) if NUM else sp.I; EXPAND = (lambda x: x) if NUM else sp.expand; ONE = mpf(1) if NUM else sp.Integer(1); HALF = mpf(1) / 2 if NUM else sp.Rational(1, 2); ODD = [m for m in range(-M, M + 1) if m % 2]; EVEN = [m for m in range(-M - 1, M + 2) if m % 2 == 0]


def prod(a, b):
    r = {}
    for x, u in a.items():
        for y, v in b.items(): r[x + y] = r.get(x + y, 0) + u * v
    return r


def proj(d, keep): return {k: v for k, v in d.items() if keep is None or k in keep}
def plus(*ds):
    r = {}
    for d in ds:
        for k, v in d.items(): r[k] = r.get(k, 0) + v
    return r


def build(J, mut=None):
    N = J + 2; kO = None if mut == "nocut" else set(ODD); kE = None if mut == "nocut" else set(EVEN); kC = None if mut == "nocut" else set(EVEN); half = HALF
    import random
    rng = random.Random(7); sym = (lambda j, m: mpc(rng.randint(-9, 9), rng.randint(-9, 9)) / rng.randint(1, 9)) if NUM else (lambda j, m: sp.Symbol(f"P{j}_{'m' if m < 0 else 'p'}{abs(m)}"))
    P = [{m: sym(j, m) for m in ODD} for j in range(N)]
    E = [{k: half * v for k, v in proj(plus(*[prod(P[l], P[k - l]) for l in range(k + 1)]), kE).items()} for k in range(N)]
    C = [{0: ONE}]
    for m in range(1, N): C.append({k: v / (2 * m) for k, v in proj(plus(*[prod(C[l], E[m - 1 - l]) for l in range(m)]), kC).items()})
    cE = lambda m: {k: 2 * m * v for k, v in C[m].items()}                                                           # [C E] at z^(m-1)
    Q, V, W, CQ = [], [], [], []
    for j in range(N):
        cq = proj(plus(*[prod(C[j - l], Q[l]) for l in range(j)]), kO); CQ.append(cq); s = lambda m: I * m * w
        Q.append({m: (2 * j + 1 + s(m)) * P[j][m] - cq.get(m, 0) for m in ODD}); V.append({m: Q[j][m] - (1 + s(m)) * P[j][m] for m in ODD}); W.append(plus(V[j], cq))
    CW = [proj(plus(*[prod(C[j - l], W[l]) for l in range(j)]), kO) for j in range(N)]
    if mut == "triple": CEP = [proj(plus(*[prod(prod(C[a], E[b]), P[j - a - b]) for a in range(j + 1) for b in range(j + 1 - a)]), kO) for j in range(N - 1)]
    else: CEP = [proj(plus(*[prod(cE(m), P[j + 1 - m]) for m in range(1, j + 2)]), kO) for j in range(N - 1)]
    g = lambda a, k, m: a[k].get(m, 0) if 0 <= k < len(a) else 0
    model = {t: {m: EXPAND(half * (g(V, t + 2, m) + g(CQ, t + 2, m) + g(CW, t + 2, m)) + half * (-(2 + s(m)) * g(Q, t + 1, m) - (1 + s(m)) * g(W, t + 1, m) + g(CEP, t + 1, m)) - (t + 1) * g(V, t + 1, m)) for m in ODD} for t in range(-2, J - 1)}
    if mut == "ecut":                                                                                                   # conv.py's side with E not projected: its C differs from the model's
        E = [{k: half * v for k, v in plus(*[prod(P[l], P[k - l]) for l in range(k + 1)]).items()} for k in range(N)]; C = [{0: ONE}]
        for m in range(1, N): C.append({k: v / (2 * m) for k, v in proj(plus(*[prod(C[l], E[m - 1 - l]) for l in range(m)]), kC).items()})
        cE = lambda m: {k: 2 * m * v for k, v in C[m].items()}
    S = []
    for j in range(J + 1):
        a = proj(plus(*[prod(C[j - l], S[l]) for l in range(j)]), kO); S.append({m: (2 * j + 1 + I * m * w) * P[j][m] - a.get(m, 0) for m in ODD})
    conv = []
    for j in range(J):
        a = proj(plus(*[prod({k: 2 * l * v for k, v in P[l].items()}, C[j + 1 - l]) for l in range(1, j + 2)], *[prod(cE(j + 1 - l), P[l]) for l in range(j + 1)]), kO)
        conv.append({m: EXPAND((2 * j + 2 + I * m * w) * S[j][m] - a.get(m, 0)) for m in ODD})
    return model, conv


def ratios(J, mut=None):
    """symbolic: the ratio model / conv at one random rational point, then the identity model = ratio * conv as polynomials (sympy.expand); numeric: the ratio of the numbers (60 digits), which must be -1/2 to 1e-40.
    The set of ratios that hold identically (None where none does)"""
    import random
    model, conv = build(J, mut); out = set(); z2 = sum((abs(model[-2][m]) > 1e-40) if NUM else (model[-2][m] != 0) for m in ODD); rng = random.Random(5)
    for j in range(J):
        for m in ODD:
            a, b = model[j - 1][m], conv[j][m]
            if NUM:
                if abs(a) < 1e-40 and abs(b) < 1e-40: continue
                out.add(sp.Rational(-1, 2) if abs(a / b + HALF) < 1e-40 else (None if abs(b) < 1e-40 else sp.Float(0))); continue
            if a == 0 and b == 0: continue
            if b == 0: out.add(None); continue
            pt = {v: sp.Rational(rng.randint(1, 9), rng.randint(1, 9)) + I * sp.Rational(rng.randint(1, 9), rng.randint(1, 9)) for v in (a.free_symbols | b.free_symbols)}; k = sp.nsimplify(sp.simplify(a.subs(pt) / b.subs(pt)))
            out.add(k if sp.expand(a - k * b) == 0 else None)
    return out, z2


def main():
    J = int(args[0]) if args else 3; mut = kw.get("mutate"); r, z2 = ratios(J, mut); one = len(r) == 1 and None not in r and z2 == 0
    print(f"M {M}, orders j < {J}{' (numeric)' if NUM else ''}, mutate {mut}: ratio (V' equation at z^(j-1)) / (conv.py residual_j) = {r}; the z^-2 coefficient is 0 in every harmonic: {z2 == 0}")
    if mut: print("PASS" if one else "FAIL: no single ratio"); return 0 if one else 1
    ok = one
    for m in ("triple", "ecut", "nocut"):
        r2, z = ratios(J, m); bad = len(r2) == 1 and None not in r2 and z == 0; print(f"control {m}: {len(r2)} distinct ratios, a single number: {bad}"); ok = ok and not bad
    print("PASS" if ok else "FAILED"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
