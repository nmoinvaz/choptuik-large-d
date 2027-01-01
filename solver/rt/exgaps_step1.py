"""Symbolic checks of step 1 (backward direction) of notes/SECOND_EXISTENCE_PROOF_STEPS.md: a solution of the light-ray flow of
notes/SECOND_EXISTENCE_D4.md gives fields that solve the Einstein-scalar equations with a regular center.

    python3 exgaps_step1.py [--mutate=NAME]      NAME in mass, flow, dict, ric, e5, e4; exits 1 on a miss

A. Ray algebra (scale-free fields R, A, Omega, M, w, Psi, E along a ray, s the ray variable): the algebraic B = -Omega^2 N/(4A)
   has dB/ds = -Omega^2 M/(2R^2), this gives the field equation E2, and the defect C = R_sigma - B - R - (1-s)A of the
   constraint r_u = B obeys C_ss = 2E C_s - Psi^2 C when Psi and E follow the flow (jets of R_sigma, A_sigma as symbols).
B. In (u, v): with E1, E2, E5 the defect K = r_uu - 2 c_u r_u + r phi_u^2 of E4 has (rK)_v = 0.
C. Formal series about the center, in t = (u+v)/2 and delta = (v-u)/2 to order delta^3 of each equation: r = sum r_k delta^k, with
   phi, c series. Solving E1 to E5 order by order leaves phi_0(t), c_0(t) free and gives the parity (r even-index, phi and c odd-index
   coefficients vanish), with no residual.
D. The cone functions of section 2 of proof/EXISTENCE_CONE.md (k = 2) are the integrating-factor solutions of the ray ODEs:
   c_hat = A/R - 1/s, R = (Omega_c/2) s a0, chi = Omega^2/(Omega_c a0)^2, beta = -2B/(Omega_c a0), Z = w, M_hat = Omega_c^2 a0^2 M/(2R^3);
   each cone ODE, N_q and N_W are then identities of the ray jets.

Mutations (each must exit 1): mass (a factor 2 in M_s), flow (a sign of w Psi in the E flow), dict (a factor 2 in beta), ric (a sign in
the Riccati form of c_hat), e5 (a sign in E5), e4 (a sign in E4). Independent of the cone_*.py programs.
"""
import sys

import sympy as sp

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

bad = []


def check(name, expr):
    e = sp.cancel(sp.together(expr))
    ok = e == 0
    print(f"{'OK  ' if ok else 'FAIL'} {name}" + ("" if ok else f"  residual {sp.factor(e)}"))
    if not ok:
        bad.append(name)


# ---- A and D: jets along a ray
s, R, A, Om, M, w, Psi, E, Es, Psis, Rsig, Asig, Oc, q = sp.symbols("s R A Omega M w Psi E Es Psis Rsig Asig Omega_c q")
N = 1 - 2 * M / R
B = -Om**2 * N / (4 * A)
Bs_phys = -Om**2 * M / (2 * R**2)
ws = -(B * Psi + A * w) / R
rule = {R: A, A: 2 * E * A - R * Psi**2, Om: E * Om, M: R**2 * N * Psi**2 / (2 * A) * (2 if MUT == "mass" else 1), w: ws, Psi: Psis, E: Es, s: 1}
Psi_sig = -Psi + (1 - s) * Psis + ws
wPsi = -w * Psi if MUT == "flow" else w * Psi
E_sig = -E + (1 - s) * Es - Bs_phys / R - wPsi
rule[Rsig] = Asig
rule[Asig] = 2 * E_sig * A + 2 * E * Asig - Rsig * Psi**2 - 2 * R * Psi * Psi_sig


def D(e):
    return sum(sp.diff(e, k) * v for k, v in rule.items())


check("A1 dB/ds = -Omega^2 M/(2R^2)", D(B) - Bs_phys)
check("A2 E2: R B_s + B A + Omega^2/4 = 0", R * Bs_phys + B * A + Om**2 / 4)
C = Rsig - B - R - (1 - s) * A
check("A3 C_ss = 2E C_s - Psi^2 C", D(D(C)) - 2 * E * D(C) + Psi**2 * C)
Gam = Asig - Bs_phys - (1 - s) * rule[A]
check("A4 C_s = A_sigma - B_s - (1-s) A_s", D(C) - Gam)

# D: the cone functions
W = 2 * E
chat = A / R - 1 / s
sgn = -1 if MUT == "ric" else 1
check("D1 Riccati: (s^2 chat)' = s [W + s (W chat - Psi^2 - chat^2)]",
      D(s**2 * chat) - s * (W + sgn * s * (W * chat - Psi**2 - chat**2)))
a0 = 2 * R / (Oc * s)
check("D2 a0'/a0 = chat", D(a0) - chat * a0)
chi = Om**2 / (Oc * a0) ** 2
check("D3 chi' = (W - 2 chat) chi", D(chi) - (W - 2 * chat) * chi)
beta = -(1 if MUT == "dict" else 2) * B / (Oc * a0)
c = s * chat
check("D4 (s beta)' = chi - 2 c beta", D(s * beta) - chi + 2 * c * beta)
Z = w
check("D5 (s Z)' = beta Psi - c Z", D(s * Z) - (beta * Psi - c * Z))
Mh = Oc**2 * a0**2 * M / (2 * R**3)
check("D6 (s^3 Mhat)' = s^2 (Psi^2 beta/chi - c Mhat)", D(s**3 * Mh) - s**2 * (Psi**2 * beta / chi - c * Mh))
check("D7 N_W: -2 Z Psi + 2 chi Mhat = 2 (-B_s/R - w Psi)", -2 * Z * Psi + 2 * chi * Mh - 2 * (-Bs_phys / R - w * Psi))
c1 = 1 + c
cp = W * c1 - s * Psi**2 - chat * c1
check("D8 c' = W c1 - s Psi^2 - chat c1", D(c) - cp)
bh = (beta - 1) / s
chh = (chi - 1) / s
check("D9 beta' = chih - bh - 2 chat beta", D(beta) - (chh - bh - 2 * chat * beta))
G = beta * Psi - c1 * Z
F = ws
check("D10 F = G/s", F - G / s)
qq = 2 * Psi + s * Psis
Nq_cone = D(beta) * Psi + bh * (qq - 2 * Psi) - cp * Z - chat * G
Nq_ray = -Psis + 2 * F + s * D(F)
check("D11 N_q cone = -Psi_s + 2F + s F_s", Nq_cone - Nq_ray)

# ---- B: the u-constraint
u, v = sp.symbols("u v")
r, ph, cc = (sp.Function(n)(u, v) for n in ("r", "phi", "c"))
O2 = sp.exp(2 * cc)
rule_uv = {}
rule_uv[r] = -(r.diff(u) * r.diff(v) + O2 / 4) / r
rule_uv[ph] = -(r.diff(u) * ph.diff(v) + r.diff(v) * ph.diff(u)) / r
e5s = -1 if MUT == "e5" else 1
rule_uv[cc] = -rule_uv[r] / r - e5s * ph.diff(u) * ph.diff(v)


def red(e):
    while True:
        ds = [d for d in e.atoms(sp.Derivative) if dict(d.variable_count).get(u, 0) >= 1 and dict(d.variable_count).get(v, 0) >= 1]
        if not ds:
            return e
        d = ds[0]
        vc = dict(d.variable_count)
        f = rule_uv[d.expr]
        if vc[u] > 1:
            f = f.diff(u, vc[u] - 1)
        if vc[v] > 1:
            f = f.diff(v, vc[v] - 1)
        e = e.subs(d, f).doit()


e4s = -1 if MUT == "e4" else 1
K = r.diff(u, 2) - 2 * e4s * cc.diff(u) * r.diff(u) + r * ph.diff(u) ** 2
check("B1 (r K)_v = 0 with E1, E2, E5", red((r * K).diff(v)))

# ---- C: formal series about the center
t, d = sp.symbols("t delta")
KS, J = 6, 3
rc = [sp.Function(f"r{k}")(t) for k in range(KS + 1)]
pc = [sp.Function(f"p{k}")(t) for k in range(KS + 1)]
cf = [sp.Function(f"c{k}")(t) for k in range(KS + 1)]
Rr = sum(rc[k] * d**k for k in range(1, KS + 1))
Pp = sum(pc[k] * d**k for k in range(KS))
Cc = sum(cf[k] * d**k for k in range(KS))
Du = lambda f: (sp.diff(f, t) - sp.diff(f, d)) / 2
Dv = lambda f: (sp.diff(f, t) + sp.diff(f, d)) / 2
O2s = sp.exp(2 * cf[0]) * sp.series(sp.exp(2 * (Cc - cf[0])), d, 0, KS).removeO()
E1 = Rr * Dv(Du(Pp)) + Du(Rr) * Dv(Pp) + Dv(Rr) * Du(Pp)
E2 = Rr * Dv(Du(Rr)) + Du(Rr) * Dv(Rr) + O2s / 4
E3 = Dv(Dv(Rr)) - 2 * Dv(Cc) * Dv(Rr) + Rr * Dv(Pp) ** 2
E4 = Du(Du(Rr)) - 2 * e4s * Du(Cc) * Du(Rr) + Rr * Du(Pp) ** 2
E5 = Rr * Dv(Du(Cc)) + Dv(Du(Rr)) + e5s * Rr * Du(Pp) * Dv(Pp)
eqs = [(nm, j, sp.expand(E).coeff(d, j)) for nm, E in (("E1", E1), ("E2", E2), ("E3", E3), ("E4", E4), ("E5", E5)) for j in range(J + 2 if nm == "E2" else J + 1)]
EQ = {(nm, k): e for nm, k, e in eqs}
sol = {rc[1]: sp.exp(cf[0])}


def sub(e):
    for _ in range(3):
        for f, val in sol.items():
            e = e.subs(f, val)
        e = e.doit()
    return sp.simplify(e)


pivots = []
for j in range(J + 1):
    for names, keys in (((pc[j + 1],), (("E1", j),)), ((cf[j + 1], rc[j + 2]), (("E2", j + 1), ("E3", j)))):
        es = [sub(EQ[k]) for k in keys]
        for f in names:
            if any(e.has(sp.Derivative(f, (t, n))) for e in es for n in (1, 2)):
                sys.exit(f"C: {f} appears differentiated")
        Mx = sp.Matrix([[sp.diff(e, f) for f in names] for e in es])
        det = sp.simplify(Mx.det())
        pivots.append((names, det))
        if det == 0:
            sys.exit(f"C: zero pivot for {names}")
        rhs = sp.Matrix([-e.subs({f: 0 for f in names}) for e in es])
        for f, val in zip(names, Mx.LUsolve(rhs)):
            sol[f] = sp.simplify(val)
res = [(nm, j) for nm, j, e in eqs if sub(e) != 0]
print("C solved:", ", ".join(str(f.func) for f in sol), "| pivots:", "; ".join(f"{[str(f.func) for f in n]} {d}" for n, d in pivots))
par = all(sol[f] == 0 for f in (rc[2], rc[4], pc[1], pc[3], cf[1], cf[3]))
check("C1 no residual of E1-E5 through delta^3", sp.Integer(len(res)))
check("C2 parity: r2 = r4 = phi_1 = phi_3 = c_1 = c_3 = 0", sp.Integer(0 if par else 1))
print("C: r3 =", sol[rc[3]], "; phi_2 =", sol[pc[2]], "; c_2 =", sol[cf[2]])

print("PASS" if not bad else "FAIL: " + ", ".join(bad))
sys.exit(1 if bad else 0)
