#!/usr/bin/env python3
"""J-arc: the entries of Gamma on the light-cone band L, |x - 1| <= delta/2 = 0.025, from the bounded form (proof/J_arc_review.md 3; #364).

jarc_check.py covers Na, Nb and F only (D has a pole at x = 1 and its finite differences need x away from 1). This script covers L.
Written from proof/B_chain.md 13.3 and 14 and proof/B8_constants.md 1.2 and 4, with none of jarc_check.py's or build_dq's code and no
python-flint matrices: the field, the bounded form and the finite differences are mpmath (120 digits).

The field is B8_constants 1.2 (D = x^2 - C^2, N = A S - x^2 B V, x S' = D^-1 N, the beta- and c-equations). With U = (R_V, R_S, R^_b, R_c) and
the extra variable Q (the difference quotient of R_c at x, so that R_c = (x - 1) Q and delta D / (x - 1) = -(C^K Q + Q C^K + (x - 1) Q^2)
is bounded), at Z = Z^K + (R_V, R_S, R^_b + q R_S, R_c):
    D     = D^K - (x - 1)(C^K Q + Q C^K) - (x - 1)^2 Q^2          (Q the multiplication operator; R_c enters D only through Q)
    G     = (A^K)^-1 D^K (D^-1 N - x S^K') - R_S                  (= Lambda^-1 (x S' - x S^K') - R_S, Lambda = (D^K)^-1 A^K)
    g^    = (x beta' - x beta^K') - q (D^-1 N - x S^K') - x q' R_S + (n-1) R^_b       (x beta' from the beta-equation at Z)
    F_c   = [c beta] - x c^K'
    q     = l (I + e)^-1 D^K / ((n-1) x^2),  l f = (1-eps)[b^K([S^K f] + [Dt x C^K^-1 f])],  Dt = x C^K^-1 Y^K,  b^K = 1 + beta^K/(n-1),
            e = (C^K B^K_op / x^2 - Omega - B^K)/(n-1)
(B8_constants 4, I2 and I3.) The coefficients l_{G,j}, l_{g,j}, l_{Fc,j} (j = V, S, b, c) and l_{G,Q}, l_{g,Q} are the operator l1 norms (largest
column sum) of the Jacobian blocks at U = 0, Q = 0 by central differences, at x = 1 + r e^{i phi}, r from 1e-6 to 0.025, phi = 0 (the real
segment), pi/3, 2 pi/3 and pi, at the box's centre and at random points of its complex squares. Then, with the shapes s_S = 1, s_V = s_c =
rho, s_b = rho/n + rho^2, rho = (1 + |x|)^2/n, and cp_j = sup l_{Fc,j} s_j/|x| (the pseudo-component sup|v_c'|):
    Gamma_{S,j} = 2 sup (l_{G,j} s_j + l_{G,Q} cp_j)      (2 <= (1 + hH)/(1/2 - hH): the certificate's kb is not read)
    Gamma_{c,j} = 2 n/(n-1) sup l_{Fc,j} s_j,   Gamma_{b,j} = n/(n-1) sup (l_{g,j} s_j + l_{g,Q} cp_j)/(n s_b),   Gamma_{V,S} = 2 M|omega| n/(n-1)
Each must lie at or below the certificate's Gamma (its sup is over all bands, L included). A value above refutes the claim.
These are sampled values, so lower estimates of the suprema the certificate bounds (the Jacobians are taken at U = 0, not over K_h).

Shares with the certificate: python-flint only for b8m_formal.formal (the series Z^K, K = 4; checked here by the residual of MY field at it,
`resid`, which must fall like n^-(K+1), and cross-checked in exact arithmetic by jarc_zeros.py --crosscheck), the box (the centre
strings of b8_gain.CENTRES read from its text, the radii of b8m3_cert, parsed from its text) and the shapes rho of b8_alg.

    python3 jarc_band_check.py --M=1 --L0=45 --box=m1:2e-6 --cert=jarc_M1_L45_m1_2e-6.json [--npts=3] [--json=out.json] [--mutate=NAME]
    mutations (each exit 1): sign (Omega's sign in the field: the residual of the series fails), nobeta (q = 0: g^ keeps its O(n) part),
        lowcert (the certificate's Gamma lowered 1000 times), lowcert_L (its entries lowered to half of my value for each entry above 1e-30)
Exit 0 only if every entry is at or below the certificate's and the field's checks hold. Needs python-flint 0.9.0 and mpmath.
"""
import ast
import json
import os
import random
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]
import mpmath as mp                              # noqa: E402

mp.mp.dps = 120
K = 4
COMPS = ("V", "S", "b", "c")


def harm(M):
    return [m for m in range(-M, M + 1) if m % 2], [k for k in range(-(M + 1), M + 2) if k % 2 == 0]


def zeros(r, c=1):
    return mp.zeros(r, c)


class Field:
    """B8_constants 1.2 for the odd M: vectors are mp.matrix columns indexed by O (odd) or E (even)"""

    def __init__(self, M, om):
        self.M, self.om = M, om
        self.O, self.E = harm(M)
        self.nO, self.nE = len(self.O), len(self.E)
        self.iO = {m: i for i, m in enumerate(self.O)}
        self.iE = {m: i for i, m in enumerate(self.E)}
        sg = -1 if MUT == "sign" else 1
        self.Om = mp.diag([mp.mpc(0, 1) * sg * m * om for m in self.O])
        self.I = mp.eye(self.nO)

    def prodEE(self, a, b):
        out = zeros(self.nE)
        for i, ki in enumerate(self.E):
            for j, kj in enumerate(self.E):
                if ki + kj in self.iE:
                    out[self.iE[ki + kj]] += a[i] * b[j]
        return out

    def prodOO(self, a, b):
        out = zeros(self.nE)
        for i, ki in enumerate(self.O):
            for j, kj in enumerate(self.O):
                if ki + kj in self.iE:
                    out[self.iE[ki + kj]] += a[i] * b[j]
        return out

    def multO(self, g):
        """f -> [g f] on odd f, g even"""
        out = zeros(self.nO, self.nO)
        for i, mu in enumerate(self.O):
            for j, nu in enumerate(self.O):
                if mu - nu in self.iE:
                    out[i, j] = g[self.iE[mu - nu]]
        return out

    def multOtoE(self, g):
        """f -> [g f] for g odd, f odd, result even"""
        out = zeros(self.nE, self.nO)
        for i, k in enumerate(self.E):
            for j, nu in enumerate(self.O):
                if k - nu in self.iO:
                    out[i, j] = g[self.iO[k - nu]]
        return out

    def multE(self, g):
        """f -> [g f] for g even, f even"""
        out = zeros(self.nE, self.nE)
        for i, k in enumerate(self.E):
            for j, kk in enumerate(self.E):
                if k - kk in self.iE:
                    out[i, j] = g[self.iE[k - kk]]
        return out

    def parts(self, V, S, be, c, x, n):
        """C, C^-1, Bop = [[c be] .], B, A, N-part pieces at Z = (V, S, be, c)"""
        C = self.multO(c)
        Ci = C ** -1
        cb = self.prodEE(c, be)
        Bop = self.multO(cb)
        Bm = self.I - Bop * Ci + C * self.Om * Ci
        A = (n - 1) * C * C + C * Bop - x * x * self.Om - x * x * Bm
        return C, Ci, cb, Bop, Bm, A

    def rhs(self, V, S, be, c, x, n, Dmat=None):
        """(x S', x beta', x c') from the equations at Z (Dmat overrides D = x^2 - C^2)"""
        C, Ci, cb, Bop, Bm, A = self.parts(V, S, be, c, x, n)
        D = x * x * self.I - C * C if Dmat is None else Dmat
        N = A * S - x * x * Bm * V
        FS = mp.lu_solve(D, N)
        Dl = x * Ci * (V + S)
        H = (self.prodOO(S, S) + self.prodOO(Dl, Dl)) / 2
        eps = 1 / n
        Fb = -(n - 1) * be - self.prodEE(be, be) + (1 - eps) * H + eps * self.prodEE(be, H)
        return FS, Fb, cb


def series_at(fs, M, x, n):
    """Z^K, x Z^K' of b8m_formal.formal's orders 0..K at x, n, as mp vectors (V, S odd; be, c even), 120 digits"""
    O, E = harm(M)
    conv = lambda z: mp.mpc(mp.mpf(z.real.mid().str(100, radius=False)), mp.mpf(z.imag.mid().str(100, radius=False)))   # noqa: E731
    out = {}
    for nm, idx in (("V", O), ("S", O), ("be", E), ("c", E), ("Dl", O)):
        v, dv = [], []
        for m in idx:
            tot = mp.mpc(0)
            dtot = mp.mpc(0)
            for k in range(K + 1):
                cs = [conv(cc) for cc in fs[nm][k][m].coeffs()]
                tot += sum((cs[j] * x ** j for j in range(len(cs))), mp.mpc(0)) / mp.mpf(n) ** k
                dtot += sum((j * cs[j] * x ** j for j in range(1, len(cs))), mp.mpc(0)) / mp.mpf(n) ** k
            v.append(tot)
            dv.append(dtot)
        out[nm], out["x" + nm + "'"] = mp.matrix(v), mp.matrix(dv)
    return out


class Point:
    """everything at one (x, n, parameter point): the K-quantities, q, and the bounded-form maps G, g^, F_c"""

    def __init__(self, Fd, fs, x, n):
        self.f, self.x, self.n = Fd, x, n
        self.z = series_at(fs, Fd.M, x, n)
        self.fs = fs
        z = self.z
        f = Fd
        self.C, self.Ci, self.cb, self.Bop, self.Bm, self.A = f.parts(z["V"], z["S"], z["be"], z["c"], x, n)
        self.D = x * x * f.I - self.C * self.C
        self.q = self.q_at(x, z)
        self.q_prime = None

    def q_at(self, x, z):
        f, n = self.f, self.n
        C, Ci, cb, Bop, Bm, A = f.parts(z["V"], z["S"], z["be"], z["c"], x, n)
        D = x * x * f.I - C * C
        Y = z["V"] + z["S"]
        Dt = x * Ci * Y
        bK = zeros(f.nE)
        for i, k in enumerate(f.E):
            bK[i] = (1 if k == 0 else 0) + z["be"][i] / (n - 1)
        ell = (1 - 1 / mp.mpf(n)) * f.multE(bK) * (f.multOtoE(z["S"]) + f.multOtoE(Dt) * x * Ci)
        e = (C * Bop / (x * x) - f.Om - Bm) / (n - 1)
        q = ell * ((f.I + e) ** -1) * D / ((n - 1) * x * x)
        return zeros(f.nE, f.nO) if MUT == "nobeta" else q

    def qp(self, h=mp.mpf("1e-40")):
        if self.q_prime is None:
            x = self.x
            zp = series_at(self.fs, self.f.M, x + h, self.n)
            zm = series_at(self.fs, self.f.M, x - h, self.n)
            self.q_prime = (self.q_at(x + h, zp) - self.q_at(x - h, zm)) / (2 * h)
        return self.q_prime

    def maps(self, RV, RS, Rb, Rc, Q):
        """(G, g^, F_c) at U = (RV, RS, Rb, Rc) and Q"""
        f, x, n, z = self.f, self.x, self.n, self.z
        V, S = z["V"] + RV, z["S"] + RS
        be = z["be"] + Rb + self.q * RS
        c = z["c"] + Rc
        Qo = f.multO(Q)
        D = self.D - (x - 1) * (self.C * Qo + Qo * self.C) - (x - 1) ** 2 * Qo * Qo
        FS, Fb, cb = f.rhs(V, S, be, c, x, n, Dmat=D)
        # (A^K)^-1 D^K (FS - x S^K')
        dS = FS - z["xS'"]
        G = mp.lu_solve(self.A, self.D * dS) - RS
        gh = (Fb - z["xbe'"]) - self.q * dS - x * self.qp() * RS + (n - 1) * Rb
        Fc = cb - z["xc'"]
        return G, gh, Fc


def jac_norms(pt, h=mp.mpf("1e-40")):
    """l1 operator norms of the Jacobian blocks of (G, g^, F_c) wrt (V, S, b, c, Q) at U = 0, Q = 0"""
    f = pt.f
    dims = {"V": f.nO, "S": f.nO, "b": f.nE, "c": f.nE, "Q": f.nE}
    base = {k: zeros(d) for k, d in dims.items()}
    out = {}
    for var, d in dims.items():
        cols = []
        for t in range(d):
            vals = []
            for sgn in (1, -1):
                a = {k: v.copy() for k, v in base.items()}
                a[var][t] += sgn * h
                vals.append(pt.maps(a["V"], a["S"], a["b"], a["c"], a["Q"]))
            cols.append([(vals[0][r] - vals[1][r]) / (2 * h) for r in range(3)])
        for r, nm in enumerate(("G", "g", "Fc")):
            out[(nm, var)] = max(sum(abs(cols[t][r][i]) for i in range(len(cols[t][r]))) for t in range(d))
    return out


def centre_values(M):
    txt = open(os.path.join(HERE, "b8_gain.py")).read()
    m = re.search(r"^CENTRES = (\{.*?\})\s*$", txt, re.S | re.M)
    body = m.group(1)
    a, w = re.search(r'^A_STAR, WF_STAR = "([^"]+)", "([^"]+)"', txt, re.M).groups()
    return ast.literal_eval(body.replace("A_STAR", repr(a)).replace("WF_STAR", repr(w)))[M]


def uniq_radii():
    txt = open(os.path.join(HERE, "b8m3_cert.py")).read()
    return ast.literal_eval(re.search(r"^UNIQ = (\[.*?\])", txt, re.M).group(1))


def param_points(M, box, npts, seed=11):
    """(F, om) as flint acb points: the centre, then npts random points of the box's complex squares"""
    from flint import acb, arb
    import b8m_formal as MF
    rnd = random.Random(seed)
    cen = centre_values(M)
    if M == 1:
        rs = [box.split(":", 1)[1]] * 2
    else:
        rs = uniq_radii() if box == "uniq" else [box] * 4
    pts = []
    for t in range(npts + 1):
        vals = []
        for c, r in zip(cen, rs):
            m = arb(c).mid()
            rr = float(r)
            vals.append(acb(m, 0) if t == 0 else acb(m + arb(rnd.uniform(-1, 1) * rr), arb(rnd.uniform(-1, 1) * rr)))
        if M == 1:
            A, w = vals
            F = {1: A / 2, -1: A / 2}
        else:
            A, w, Bp, Cp = vals
            I, h = acb(0, 1), acb(1) / 2
            F = {1: A * h, -1: A * h, 3: (-Bp - I * Cp) * h, -3: (-Bp + I * Cp) * h}
        pts.append((F, acb(MF.W0()) * w))
    return pts


def to_mp(z):
    return mp.mpc(mp.mpf(z.real.mid().str(100, radius=False)), mp.mpf(z.imag.mid().str(100, radius=False)))


def main():
    from flint import ctx
    import b8m_formal as MF
    M = int(OPTS.get("M", "1"))
    L0 = float(OPTS.get("L0", "45"))
    box = OPTS.get("box", "m1:2e-6" if M == 1 else "uniq")
    npts = int(OPTS.get("npts", "2"))
    ctx.prec = 400
    n = mp.exp(mp.mpf(L0))
    cert = json.load(open(OPTS["cert"]))
    if cert["M"] != M or abs(float(cert["L0"]) - L0) > 1e-9:
        print("REFUSED: the certificate is for another M or ln n")
        return 1
    Gc = {i: {j: mp.mpf(cert["Gamma"][i][j]) for j in COMPS} for i in COMPS}
    if MUT == "lowcert":
        Gc = {i: {j: v / 1000 for j, v in r.items()} for i, r in Gc.items()}
    rs = [mp.mpf(s) for s in ("1e-6", "1e-5", "1e-4", "1e-3", "3e-3", "1e-2", "2e-2", "0.025")]
    phis = [0, mp.pi / 3, 2 * mp.pi / 3, mp.pi]
    best = {(r, c): mp.mpf(0) for r in ("G", "g", "Fc") for c in COMPS + ("Q",)}
    resid_worst = mp.mpf(0)
    samples = []
    pts = param_points(M, box, npts)
    for pi_, (F, om) in enumerate(pts):
        fs = MF.formal(K + 1, F, om, M)
        Fd = Field(M, to_mp(om))
        for r in rs:
            for ph in phis:
                x = 1 + r * mp.expjpi(ph / mp.pi)
                pt = Point(Fd, fs, x, n)
                # the series against my field: x S' - F_S(Z^K) etc. at U = 0 must be O(n^-K) of the terms
                z = pt.z
                FS, Fb, cb = Fd.rhs(z["V"], z["S"], z["be"], z["c"], x, n)
                scale = max(abs(a) for a in list(z["xS'"]) + [mp.mpf(1e-300)])
                res = max([abs(FS[i] - z["xS'"][i]) for i in range(Fd.nO)] + [abs(cb[i] - z["xc'"][i]) for i in range(Fd.nE)])
                resid_worst = max(resid_worst, res / max(scale, mp.mpf(1)))
                jn = jac_norms(pt)
                rho = (1 + abs(x)) ** 2 / n
                sig = {"S": mp.mpf(1), "V": rho, "c": rho, "b": rho / n + rho * rho}
                samples.append((x, jn, sig))
    # cp_j and the sups
    cp = {j: max(jn[("Fc", j)] * sig[j] / abs(x) for x, jn, sig in samples) for j in COMPS}
    ent = {i: {j: mp.mpf(0) for j in COMPS} for i in COMPS}
    nf = n / (n - 1)
    for x, jn, sig in samples:
        for j in COMPS:
            ent["S"][j] = max(ent["S"][j], 2 * (jn[("G", j)] * sig[j] + jn[("G", "Q")] * cp[j]))
            ent["c"][j] = max(ent["c"][j], 2 * nf * jn[("Fc", j)] * sig[j])
            ent["b"][j] = max(ent["b"][j], nf * (jn[("g", j)] * sig[j] + jn[("g", "Q")] * cp[j]) / (n * sig["b"]))
    ent["V"]["S"] = 2 * M * abs(to_mp(pts[0][1])) * nf
    fq = max(jn[("Fc", "Q")] for _, jn, _ in samples)
    print(f"M = {M}, ln n = {L0}, box {box}: {len(samples)} (x, parameter) samples on L; residual of the series under my field "
          f"(relative to |x S'|, 1 floor) {float(resid_worst):.2e} (n^-5 = {float(n ** -5):.1e}); |dF_c/dQ| = {float(fq):.1e}")
    bad = []
    if MUT == "lowcert_L":
        for i in COMPS:
            for j in COMPS:
                if ent[i][j] > mp.mpf("1e-30"):
                    Gc[i][j] = ent[i][j] / 2
    print("Gamma on L (mine) / certificate's / ratio:")
    for i in COMPS:
        print("  " + i + ": " + "  ".join(f"{j} {float(ent[i][j]):.3e}/{float(Gc[i][j]):.3e}"
                                          + (f"={float(ent[i][j] / Gc[i][j]):.2g}" if Gc[i][j] > 0 else "") for j in COMPS))
        for j in COMPS:
            if ent[i][j] > Gc[i][j] * (1 + mp.mpf("1e-9")) + mp.mpf("1e-45"):
                bad.append(f"Gamma_{i}{j}: mine on L {float(ent[i][j]):.4e} above the certificate's {float(Gc[i][j]):.4e}")
    if not resid_worst < mp.mpf(10) ** -30:
        bad.append(f"the series does not satisfy my field: residual {float(resid_worst):.2e}")
    if fq > mp.mpf("1e-30"):
        bad.append(f"F_c depends on Q: {float(fq):.2e}")
    for b in bad:
        print("FAILS:", b)
    if "json" in OPTS:
        json.dump(dict(M=M, L0=L0, box=box, samples=len(samples), npts=npts, resid=float(resid_worst), cp={j: float(v) for j, v in cp.items()},
                       mine={i: {j: float(ent[i][j]) for j in COMPS} for i in COMPS},
                       cert={i: {j: float(Gc[i][j]) for j in COMPS} for i in COMPS}, mutate=MUT or None, ok=not bad),
                  open(OPTS["json"], "w"), indent=1)
    print("=> Gamma on L is at or below the certificate's" if not bad else "=> NOT confirmed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
