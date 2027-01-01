"""Symbolic check that cone_tail.terms is the linearization of the cone map N at D = 4, and that its B-bar mode is the entrywise
absolute value of it. Lemma 3 of notes/SECOND_EXISTENCE_PROOF_STEPS.md, items A to C.

    python3 exgaps_bbar.py [--mutate=NAME]      NAME in sign, drop, skap, table, bar, ref, cd; exits 1 on a miss

A. The nonlinear definitions of section 2 of proof/EXISTENCE_CONE.md at k = 2 (reference, written below) are varied by sympy:
   each implicit or averaged function u = A_p[F(...)] gives the variation du = A_p[f + g du] with f, g = the partial derivatives of
   F. cone_tail.terms(sg = -1) is run with recording operators, and the argument (f, g) of each operator call and the two outputs
   are compared with the reference, after the 23 coefficient functions of PROFILE are replaced by their definitions.
B. terms(sg = +1) against terms(sg = -1), with the 23 coefficients and the operators' results as independent symbols: every
   monomial of each operator argument and of each output has the absolute value of its coefficient in the other.
C. The source lines of cone_defect.check_window that build N_q, N_W and the list `coef` of profiled functions are run on symbolic
   stand-ins for the enclosures and compared with the reference and with the table of definitions. The lines are taken from the
   source, so that a change to them is seen.

Mutations (each must exit 1): sign (a sign of terms changed), drop (a term of terms left out), skap (a wrong coefficient function
in terms), table (1 + c taken as c in the definitions), bar (a sign of the B-bar mode changed), ref (a sign of the reference N_q
changed), cd (a sign in cone_defect's cp). Independent of cone_core.py; the function named in the last line of part A is the only
shared code, and it is the one under test.
"""
import inspect
import os
import re
import sys
import textwrap

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_defect  # noqa: E402
import cone_tail  # noqa: E402

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

s, q, W, Psi, ch, chi, beta, Z, M, chih, bh = sp.symbols("s q W Psi ch chi beta Z M chih bh")
VALUES = [q, W, Psi, ch, chi, beta, Z, M, chih, bh]
dq, dW, dPsi, dch, dchi, dbeta, dZ, dM, dchih, dbh, Isym = sp.symbols("dq dW dPsi dch dchi dbeta dZ dM dchih dbh Isym")
D = dict(zip(VALUES, [dq, dW, dPsi, dch, dchi, dbeta, dZ, dM, dchih, dbh]))

c = s * ch
c1 = 1 + c
kap = W - 2 * ch
OPS = {Psi: (1, q), ch: (1, W * c1 - s * Psi ** 2 - s * ch ** 2), beta: (0, chi - 2 * c * beta), Z: (0, beta * Psi - c * Z),
       M: (2, Psi ** 2 * beta / chi - c * M), chih: (0, kap * chi), bh: (1, chih - 2 * ch * beta)}
bp = chih - bh - 2 * ch * beta
cp = W * c1 - s * Psi ** 2 - ch * c1
G = beta * Psi - c1 * Z
Nq = bp * Psi + bh * (q - 2 * Psi) - cp * Z - ch * G
NW = -2 * Z * Psi + 2 * chi * M
if MUT == "ref":
    Nq = bp * Psi - bh * (q - 2 * Psi) - cp * Z - ch * G

TABLE = dict(Psi=Psi, sPsi=s * Psi, ch=ch, c=c, c1=(c if MUT == "table" else c1), skap=s * kap, kap=kap, chi=chi, beta=beta,
             sbeta=s * beta, Z=Z, sZ=s * Z, M=M, sM=s * M, bh=bh, bp=bp, cp=cp, q2P=q - 2 * Psi, sWc=s * (W - ch), bPcZ=G,
             PboX=Psi * beta / chi, P2oX=Psi ** 2 / chi, P2boX2=Psi ** 2 * beta / chi ** 2)
assert tuple(TABLE) == cone_tail.PROFILE == cone_defect.PROFILE


def vary(e):
    return sum(sp.diff(e, v) * D[v] for v in VALUES)


def zero(e):
    return sp.simplify(sp.cancel(sp.together(e))) == 0


def mutated_terms():
    src = textwrap.dedent(inspect.getsource(cone_tail.terms))
    swaps = {"sign": ('sg * c["sZ"] * dch', 'c["sZ"] * dch'),
             "drop": (' + sg * c["bPcZ"] * dch', ''),
             "skap": ('dch = V(1, c["c1"] * W + sg * 2 * c["sPsi"] * dPsi, c["skap"])', 'dch = V(1, c["c1"] * W + sg * 2 * c["sPsi"] * dPsi, c["kap"])')}
    if MUT in swaps:
        old, new = swaps[MUT]
        assert old in src, MUT
        src = src.replace(old, new)
    ns = {}
    exec(src, ns)
    return ns["terms"]


def bar_terms():
    src = textwrap.dedent(inspect.getsource(cone_tail.terms))
    if MUT == "bar":
        old = "dZ = V(0, y, sg * c[\"c\"])"
        assert old in src
        src = src.replace(old, "dZ = V(0, y, -sg * c[\"c\"])")
    ns = {}
    exec(src, ns)
    return ns["terms"]


class Rec:
    """Recording stand-ins for the operators of terms(): each call returns a new symbol and keeps its arguments."""

    def __init__(self):
        self.calls = []

    def sym(self, kind, k, *args):
        r = sp.Symbol(f"{kind}{k}_{len(self.calls)}")
        self.calls.append((kind, k, r, args))
        return r

    def A(self, k, f):
        return self.sym("A", k, f)

    def V(self, k, f, g):
        return self.sym("V", k, f, g)

    def I(self, f):
        return self.sym("I", 0, f)


def run_terms(fn, coef, sg):
    r = Rec()
    nq, nw = fn(coef, dq, dW, r.A, r.V, r.I, sg)
    return r, nq, nw


def partA():
    r, nq, nw = run_terms(mutated_terms(), TABLE, -1)
    order = [dPsi, dch, dchi / chi, dbeta, dZ, dM, dchih, dbh]
    kinds = [("A", 1), ("V", 1), ("I", 0), ("V", 0), ("V", 0), ("V", 2), ("A", 0), ("A", 1)]
    names = [Psi, ch, None, beta, Z, M, chih, bh]
    if [(k, p) for k, p, _, _ in r.calls] != kinds:
        return [f"the operator calls are {[(k, p) for k, p, _, _ in r.calls]}, not {kinds}"]
    back = {call[2]: o for call, o in zip(r.calls, order)}
    fix = lambda e: sp.sympify(e).subs(back)
    bad = []
    for (kind, p, res, args), u in zip(r.calls, names):
        if u is None:
            want = dW - 2 * dch
            if not zero(fix(args[0]) - want):
                bad.append(f"the argument of the integral in dchi: {fix(args[0])} against {want}")
            continue
        pp, F = OPS[u]
        if pp != p:
            bad.append(f"{u}: exponent {p} against {pp}")
        g = sp.diff(F, u)
        f = sum(sp.diff(F, v) * D[v] for v in VALUES if v != u)
        if kind == "V":
            if not zero(fix(args[0]) - f.subs(D[u], 0)):
                bad.append(f"d{u}: f = {fix(args[0])} against {f}")
            if not zero(fix(args[1]) - g):
                bad.append(f"d{u}: g = {fix(args[1])} against {g}")
        else:
            if not zero(fix(args[0]) - f - g * D[u]):
                bad.append(f"d{u}: {fix(args[0])} against {f + g * D[u]}")
    dNq, dNW = vary(Nq), vary(NW)
    if not zero(fix(nq) - dNq):
        bad.append("output q differs from the variation of N_q")
    if not zero(fix(nw) - dNW):
        bad.append("output W differs from the variation of N_W")
    print(f"A. {len(r.calls)} operator calls and 2 outputs of terms(-1) against the variation of section 2 at k = 2: "
          f"{'no difference' if not bad else str(len(bad)) + ' differences'}")
    return bad


def polyabs(e, gens):
    p = sp.Poly(sp.expand(e), *gens)
    return sum((abs(cf) * sp.prod([g ** m for g, m in zip(gens, mon)]) for mon, cf in p.terms()), sp.Integer(0))


def partB():
    C = {k: sp.Symbol("C_" + k) for k in cone_tail.PROFILE}
    rm, nqm, nwm = run_terms(cone_tail.terms, C, -1) if False else run_terms(mutated_terms(), C, -1)
    rp, nqp, nwp = run_terms(bar_terms(), C, 1)
    bad = []
    gens = list(C.values()) + [dq, dW] + [call[2] for call in rm.calls]
    pairs = [(a[3][i], b[3][i], f"call {n} argument {i}") for n, (a, b) in enumerate(zip(rm.calls, rp.calls)) for i in range(len(a[3]))]
    pairs += [(nqm, nqp, "output q"), (nwm, nwp, "output W")]
    if [(x[0], x[1]) for x in rm.calls] != [(x[0], x[1]) for x in rp.calls]:
        bad.append("the operator calls differ between the modes")
    for m, p, what in pairs:
        if sp.expand(polyabs(m, gens) - sp.expand(p)) != 0:
            bad.append(f"{what}: B-bar is not the absolute value of DN")
        if any(cf < 0 for _, cf in sp.Poly(sp.expand(p), *gens).terms()):
            bad.append(f"{what}: a negative coefficient in B-bar")
    print(f"B. {len(pairs)} expressions (arguments of the operators, two outputs): "
          f"{'B-bar = |DN| monomial by monomial' if not bad else str(len(bad)) + ' differences'}")
    return bad


class E:
    """A symbolic stand-in for an enclosure of cone_defect: arithmetic, .s(), .scale(a) and .A(p)."""

    def __init__(self, e):
        self.e = sp.sympify(e)

    def _v(o):
        return o.e if isinstance(o, E) else sp.sympify(o)

    __add__ = lambda a, b: E(a.e + E._v(b))
    __radd__ = __add__
    __sub__ = lambda a, b: E(a.e - E._v(b))
    __rsub__ = lambda a, b: E(E._v(b) - a.e)
    __mul__ = lambda a, b: E(a.e * E._v(b))
    __rmul__ = __mul__
    s = lambda a: E(s * a.e)
    scale = lambda a, k: E(sp.sympify(k) * a.e)

    def A(a, p):
        hits = [u for u, (pp, F) in OPS.items() if pp == p and zero(F - a.e)]
        if len(hits) != 1:
            raise AssertionError(f"A_{p}[{a.e}] is not one of the reference operators")
        return E(hits[0])


def partC():
    src = inspect.getsource(cone_defect.check_window)
    if MUT == "cd":
        old = "cp = W - ch + (W * ch - ch * ch - P2).s()"
        assert old in src
        src = src.replace(old, "cp = W - ch + (W * ch + ch * ch - P2).s()")
    i, j = src.index("    chih = (kap * chi).A(0)"), src.index("    out = []")
    k, m = src.index("        sP = Psi.s()"), src.index("    return out, dict(")
    body = textwrap.dedent(src[i:j]) + textwrap.dedent(src[k:m]).replace("coef = [", "coef = [", 1)
    env = dict(q=E(q), W=E(W), Psi=E(Psi), ch=E(ch), chi=E(chi), ichi=E(1 / chi), beta=E(beta), Z=E(Z), M=E(M), c=E(c), kap=E(kap),
               one=E(1), P2=E(Psi ** 2), P2i=E(Psi ** 2 / chi), bP=E(beta * Psi), mut=None)
    exec(body, env)
    bad = []
    if not zero(env["Nq"].e - Nq):
        bad.append("cone_defect's N_q differs from the reference")
    if not zero(env["NW"].e - NW):
        bad.append("cone_defect's N_W differs from the reference")
    coef = env["coef"]
    if len(coef) != len(TABLE):
        bad.append(f"{len(coef)} profiled functions against {len(TABLE)}")
    for (name, want), got in zip(TABLE.items(), coef):
        if not zero(got.e - want):
            bad.append(f"profiled function {name}: {got.e} against {want}")
    print(f"C. cone_defect.check_window: N_q, N_W and {len(coef)} profiled functions against the reference: "
          f"{'no difference' if not bad else str(len(bad)) + ' differences'}")
    return bad


def main():
    bad = partA() + partB() + partC()
    for b in bad:
        print("  ", b)
    print("FAIL" if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
