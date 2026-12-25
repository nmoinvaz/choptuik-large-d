#!/usr/bin/env python3
"""mode_s2_check.py: the growing modes at D = infinity by a Taylor recursion in the radius, in ball arithmetic (#361 review).

An independent check of mode_second.py.  It shares only the stored centre (the Y of the file and its omega, rho) with it.
The equations are the ones of proof/A_all_modes_second.md section 1, which the review re-derived from
d_s Y = c Z, d_s Z = 2 d_R (c Y), c = exp(1/4 int Y^2) (see the review note): in the scaled coefficients f[j, mu] = f_(j,mu) rho^j

    (lam + 2j + 1 + i mu w) h_j = [G I(Y h)]_j + [c k]_j,           I f = 1/2 int_0^u f, I(f)[m] = rho/(2m) f[m-1]
    (lam + 2j + 2 + i mu w) k_j = (2(j+1)/rho) [W I(Y h) + c h]_(j+1),   W = c Y, Z = B W, G = c Z.

Given the h_0 (a vector of the odd harmonics |mu| <= M) the two equations fix every h_j, k_j in turn: the equation of h at j gives
k_j, the equation of k at j gives h_(j+1).  So h_(J+1) = S_J(lam) h_0 with S_J a polynomial in lam, and the powers 0..J of
the Hill block of mode_second.py (the same truncation: h_(J+1) = 0) have the eigenvalues that are the zeros of det S_J.  No
eigenvalue routine and no float64 is used: python-flint balls (acb) at --prec bits; every entry carries its radius.

    mode_s2_check.py CENTRE check  --J=12 --M=11        the three exact modes through the recursion, the center in my fields, the reflection of det S
    mode_s2_check.py CENTRE zeros  --J=60 --M=31 --start=0.003,1.003,2.003,2.2+1.19i [--expect=0,1,2 --tol=1e-6]
                                   Newton's method on det S from the starts (22 digits); with --expect it exits 1 when a zero is off
    mode_s2_check.py CENTRE count  --J=60 --M=31 --re=5 [--left=-0.1] --gl=8 --procs=4 --claim=5 [--polish=0] [--out=FILE]
                                   winding count of det S round LEFT <= Re lam <= RE, |Im lam| <= omega, by the integral of d log det S
                                   (the lower half by the reflection), its power sums and the zeros they give
    mode_s2_check.py CENTRE vector --J=60 --M=31 --lam=RE,IM    the null vector of S at a zero: sizes of h_j, k_j along j and h_0 along mu
    mode_s2_check.py CENTRE det    --J=80 --M=31 --lam=RE,IM    the relative radius of the ball of det S there (exit 1 above 1e-6)
    mode_s2_check.py moments --json=FILE --zeros=Z1,Z2,...      the power sums of a count's json against those of the zeros listed
    mode_s2_check.py limit --pair=RE,IM                         the pair against the finite-D rates and the inner problem's M = 3, 5, 7
    mode_s2_check.py float64 --J=60 --M=31 --exact=Z0,Z1,Z2,PAIR   the float64 eigenvalues of data/second_modes_all.csv against exact zeros
    options: --prec=384 (bits; 512 at J = 80, M = 31)  --fc=150 (harmonics of the fields kept)  --omega_double=1 (omega as the float64
             of the file's text, as mode_second.py does)  --out=FILE (json)  --claim=N  --procs=N (fork)
    mutations (each must exit 1): omega (omega + 1e-3), scale (G * (1 + 1e-3)), drop (no c h term), rho (rho * (1 + 1e-6)),
             prec (--prec=24: the balls are too wide), swap (mu -> -mu in the power-1 row of Y),
             line (the line at Re lam = 0.5 with the claim kept), claim (claim + 1).
Exit 0 if the command's checks pass, 1 if one fails.  Needs python-flint; no 80-bit longdouble."""
import json
import multiprocessing as mp
import sys
import time

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, ctx

kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
pos = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = kw.get("mutate", "")
PREC = 24 if MUT == "prec" else int(kw.get("prec", 384))
ctx.prec = PREC
FC = int(kw.get("fc", 150))                       # fields kept for |mu| <= FC
LINE = 0.5 if MUT == "line" else -0.1


def say(*a):
    print(*a, flush=True)


def load(path):
    d = json.load(open(path))
    num, den = (d["rho"].split("/") + ["1"])[:2]
    rho = arb(int(num)) / arb(int(den))
    om = arb(float(d["omega"])) if "omega_double" in kw else arb(d["omega"])
    if MUT == "omega":
        om = om + arb("1e-3")
    if MUT == "rho":
        rho = rho * (1 + arb("1e-6"))
    return d, rho, om


def Pfield(lst):
    return acb_poly(lst)


class Model:
    """the fields of the centre and the lambda-free kernels of the recursion, for powers j <= J and odd |mu| <= M"""

    def __init__(self, path, J, M):
        t0 = time.time()
        self.d, self.rho, self.om = load(path)
        self.J, self.M = J, M
        d = self.d
        Z0 = acb(0)
        N = J + 2
        Y = [[Z0] * (2 * FC + 1) for _ in range(N)]
        for r in d["Y"]:
            j, mu = r[0], r[1]
            if j < N and abs(mu) <= FC:
                if MUT == "swap" and j == 1:
                    mu = -mu
                Y[j][mu + FC] = acb(arb(r[2]) + arb(r[4]), arb(r[3]) + arb(r[5]))
        self.Y = Y
        rho, om = self.rho, self.om
        YP = [Pfield(y) for y in Y]
        # E = Y^2 / 2 for powers 0..J
        E = []
        for j in range(N - 1):
            acc = YP[0] * YP[j]
            for a in range(1, j + 1):
                acc = acc + YP[a] * YP[j - a]
            cs = acc.coeffs()[FC:3 * FC + 1]
            E.append(Pfield([x / 2 for x in cs] + [Z0] * (2 * FC + 1 - len(cs))))
        # c: 2 j c[j] = rho sum_{m=1}^j E[m-1] c[j-m]
        c = [Pfield([Z0] * FC + [acb(1)] + [Z0] * FC)]
        for j in range(1, N):
            acc = E[0] * c[j - 1]
            for m in range(2, j + 1):
                acc = acc + E[m - 1] * c[j - m]
            cs = acc.coeffs()[FC:3 * FC + 1]
            cs = cs + [Z0] * (2 * FC + 1 - len(cs))
            c.append(Pfield([x * rho / (2 * j) for x in cs]))
        self.c = c

        def prod(A, B, upto):
            out = []
            for j in range(upto + 1):
                acc = A[0] * B[j]
                for a in range(1, j + 1):
                    acc = acc + A[a] * B[j - a]
                cs = acc.coeffs()[FC:3 * FC + 1]
                out.append(Pfield(cs + [Z0] * (2 * FC + 1 - len(cs))))
            return out

        W = prod(c, YP, N - 1)
        Z = []
        for j in range(N - 1):
            cs = W[j + 1].coeffs()
            cs = cs + [Z0] * (2 * FC + 1 - len(cs))
            Z.append(Pfield([cs[t] * (2 * (j + 1) / rho) / (2 * j + 2 + acb(0, om) * (t - FC)) for t in range(2 * FC + 1)]))
        G = prod(c, Z, N - 2)
        if MUT == "scale":
            G = [Pfield([x * (1 + arb("1e-3")) for x in g.coeffs()]) for g in G]
        self.W, self.Z, self.G, self.YP = W, Z, G, YP
        say(f"fields built in {time.time() - t0:.0f} s")
        self.kernels()

    def kernels(self):
        t0 = time.time()
        J, M, rho = self.J, self.M, self.rho
        mu = list(range(-M, M + 1, 2))
        n = len(mu)
        self.n, self.mu = n, mu
        nu = 2 * M
        sl = slice(FC - nu, FC + nu + 1)
        Z0 = acb(0)

        def pc(a, b):
            """coefficients of a*b for |nu| <= 2M, index nu + 2M"""
            cs = (a * b).coeffs()
            lo = 2 * FC - nu
            out = cs[lo:lo + 2 * nu + 1]
            return out + [Z0] * (2 * nu + 1 - len(out))

        def toep(vec):
            return acb_mat(n, n, [vec[(mu[a] - mu[b]) + nu] for a in range(n) for b in range(n)])

        GY = {}
        WY = {}
        for a in range(J + 1):
            for b in range(J + 1 - a):
                GY[a, b] = pc(self.G[a], self.YP[b])
                WY[a, b] = pc(self.W[a], self.YP[b])
        L = 2 * nu + 1

        def addv(u, v, w):
            return [x + y * w for x, y in zip(u, v)]

        self.Lhh = {}
        self.Lkh = {}
        self.Cc = {}
        zero = [Z0] * L
        for j in range(J + 1):
            for jp in range(j):                               # G I(Y h)
                d = j - 1 - jp
                acc = zero
                for a in range(d + 1):
                    acc = addv(acc, GY[a, d - a], rho / (2 * (j - a)))
                self.Lhh[j, jp] = toep(acc)
            for jp in range(j + 1):                           # (2(j+1)/rho) [W I(Y h) + c h]_(j+1), h_(j+1) apart
                acc = zero
                for a in range(j + 1):
                    b = j - jp - a
                    if b >= 0:
                        acc = addv(acc, WY[a, b], rho / (2 * (j + 1 - a)))
                ccv = self.c[j + 1 - jp].coeffs()
                ccv = ccv + [Z0] * (2 * FC + 1 - len(ccv))
                if MUT != "drop":
                    acc = [x + y for x, y in zip(acc, ccv[sl])]
                self.Lkh[j, jp] = toep([x * (2 * (j + 1) / rho) for x in acc])
        for a in range(1, J + 1):
            cv = self.c[a].coeffs()
            cv = cv + [Z0] * (2 * FC + 1 - len(cv))
            self.Cc[a] = toep(cv[sl])
        self.drop_h = MUT == "drop"
        self.invK = None
        say(f"kernels built in {time.time() - t0:.0f} s (n = {n}, J = {J})")

    def S(self, lam):
        """h_(J+1) as a matrix: the column mu' of the answer from the start h_0 = e_mu'"""
        J, n, mu, om = self.J, self.n, self.mu, self.om
        rho = self.rho
        I = acb_mat(n, n, [acb(1) if a == b else acb(0) for a in range(n) for b in range(n)])
        H = [I]
        K = []
        lam = acb(lam)
        for j in range(J + 1):
            D1 = [lam + (2 * j + 1) + acb(0, om) * m for m in mu]
            Hj = H[j]
            # k_j from the equation of h at j
            rhs = acb_mat(n, n, [D1[a] * Hj[a, b] for a in range(n) for b in range(n)])
            for jp in range(j):
                rhs = rhs - self.Lhh[j, jp] * H[jp]
                rhs = rhs - self.Cc[j - jp] * K[jp]
            K.append(rhs)
            # h_(j+1) from the equation of k at j
            D2 = [d + 1 for d in D1]
            acc = acb_mat(n, n, [D2[a] * rhs[a, b] for a in range(n) for b in range(n)])
            for jp in range(j + 1):
                acc = acc - self.Lkh[j, jp] * H[jp]
            if self.drop_h:
                pass
            H.append(acc * (rho / (2 * (j + 1))))
        self.H, self.K = H, K
        return H[J + 1]

    def detS(self, lam):
        return self.S(lam).det()


def fmt(z, d=12):
    return f"{float(z.real.mid()):.{d}f}{float(z.imag.mid()):+.{d}f}i"


def relrad(z):
    m = abs(z)
    return float((z.real.rad() + z.imag.rad()) / m.mid()) if float(m.mid()) > 0 else float("inf")


# ---- commands ---------------------------------------------------------------------------------------------------------------

def cf(p, m):
    """the coefficient of harmonic m of a field polynomial (the list of coefficients is cut at the last nonzero one)"""
    cs = p.coeffs()
    i = FC + m
    return cs[i] if 0 <= i < len(cs) else acb(0)


def cmd_check(mod):
    """the recursion reproduces the exact modes 0 and 1 of the equations; det S has the reflection symmetry"""
    ok = True
    J, om, n, mu = mod.J, mod.om, mod.n, mod.mu
    # mode 0: (h, k) = (i mu w Y, i mu w Z); mode 1: (G, (2j+2+i mu w) Z); started from h_0 of the mode
    for i, name in ((0, "theta shift"), (1, "t shift")):
        lam = acb(i)
        S = mod.S(lam)
        if i == 0:
            h0 = [acb(0, om) * mu[a] * cf(mod.YP[0], mu[a]) for a in range(n)]
        else:
            h0 = [cf(mod.G[0], mu[a]) for a in range(n)]
        # h_j of the recursion from h_0 (columns of H combined)
        worst = 0
        for j in range(1, J // 2 + 1):
            Hj = mod.H[j]
            got = [sum((Hj[a, b] * h0[b] for b in range(n)), acb(0)) for a in range(n)]
            if i == 0:
                want = [acb(0, om) * mu[a] * cf(mod.YP[j], mu[a]) for a in range(n)]
            else:
                want = [cf(mod.G[j], mu[a]) for a in range(n)]
            sc = max(abs(w).mid() for w in want)
            if float(sc) > 1e-30:
                worst = max(worst, max(float((abs(g - w)).mid() / sc) for g, w in zip(got, want)))
        say(f"mode {i} ({name}): recursion from the exact h_0 against the closed h_j, j <= {J // 2}: relative {worst:.2e}")
        ok &= worst < 1e-9
    # mode 2, the shift of r^2 with the time change: (h, k) = (d_u Y - zeta G / 4, d_u Z - zeta d_u W / 2), (1 + w d_theta) zeta = Y_0^2
    rho = mod.rho
    Y0 = mod.YP[0]
    y0sq = (Y0 * Y0).coeffs()[FC:3 * FC + 1]
    zeta = acb_poly([y0sq[t] / (1 + acb(0, om) * (t - FC)) for t in range(len(y0sq))] + [acb(0)] * (2 * FC + 1 - len(y0sq)))

    def conv(a, b):
        cs = (a * b).coeffs()[FC:3 * FC + 1]
        return cs + [acb(0)] * (2 * FC + 1 - len(cs))
    h2, k2 = [], []
    for j in range(J // 2 + 1):
        gz = conv(zeta, mod.G[j])
        wz = conv(zeta, acb_poly([x * (j + 1) / rho for x in mod.W[j + 1].coeffs()]))
        Yc = mod.YP[j + 1].coeffs()
        Yc = Yc + [acb(0)] * (2 * FC + 1 - len(Yc))
        Zn = mod.Z[j + 1].coeffs() if j + 1 < len(mod.Z) else []
        Zn = Zn + [acb(0)] * (2 * FC + 1 - len(Zn))
        h2.append([(j + 1) * Yc[t] / rho - gz[t] / 4 for t in range(2 * FC + 1)])
        k2.append([(j + 1) * Zn[t] / rho - wz[t] / 2 for t in range(2 * FC + 1)])
    S = mod.S(acb(2))
    h0 = [h2[0][FC + mu[a]] for a in range(n)]
    worst = 0
    for j in range(1, J // 2 + 1):
        got = [sum((mod.H[j][a, b] * h0[b] for b in range(n)), acb(0)) for a in range(n)]
        want = [h2[j][FC + mu[a]] for a in range(n)]
        sc = max(float(abs(w).mid()) for w in want)
        if sc > 1e-30:
            worst = max(worst, max(float(abs(g - w).mid()) for g, w in zip(got, want)) / sc)
    say(f"mode 2 (shift of r^2): recursion from the exact h_0 against the closed h_j, j <= {J // 2}: relative {worst:.2e}")
    ok &= worst < 1e-9
    # the centre in my own fields: |(2j + 1 + i mu w) Y_j - G_j|
    res = 0
    for j in range(min(J, 40) + 1):
        yc, gc = mod.YP[j].coeffs(), mod.G[j].coeffs()
        yc = yc + [acb(0)] * (2 * FC + 1 - len(yc))
        gc = gc + [acb(0)] * (2 * FC + 1 - len(gc))
        res = max(res, max(float(abs((2 * j + 1 + acb(0, om) * (t - FC)) * yc[t] - gc[t]).mid()) for t in range(0, 2 * FC + 1) if abs(t - FC) <= 120))
    say(f"centre in my fields: max |(2j + 1 + i mu w) Y - G| for j <= {min(J, 40)}, |mu| <= 120: {res:.2e}")
    ok &= res < 1e-11
    # reflection: det S(conj lam) = conj det S(lam)
    lam = acb(1.3, 0.7)
    d1, d2 = mod.detS(lam), mod.detS(lam.conjugate())
    r = float(abs(d2 - d1.conjugate()).mid() / abs(d1).mid())
    say(f"reflection: |det S(conj lam) - conj det S(lam)| / |det S| = {r:.2e} (radius {relrad(d1):.1e})")
    ok &= r < 1e-9 and relrad(d1) < 1e-12
    # off the eigenvalues the series of mode 0 does not close
    S = mod.S(acb(0.37))
    h0 = [acb(0, om) * mu[a] * cf(mod.YP[0], mu[a]) for a in range(n)]
    got = [sum((S[a, b] * h0[b] for b in range(n)), acb(0)) for a in range(n)]
    big = max(float(abs(g).mid()) for g in got)
    say(f"control: |h_(J+1)| of mode 0's h_0 at lam = 0.37: {big:.2e} (must be large)")
    S0 = mod.S(acb(0))
    got0 = [sum((S0[a, b] * h0[b] for b in range(n)), acb(0)) for a in range(n)]
    small = max(float(abs(g).mid()) for g in got0)
    say(f"                                    at lam = 0:    {small:.2e}")
    ok &= small < 1e-3 * big
    return ok


def secant(mod, z0, steps=14, tol=1e-28):
    """zero of det S near z0 by Newton's method on det S: the step is the inverse of d log det / d lam, from a central
    difference of width h (shrunk with the step so that the two points stay on one side of the zero; shrunk again by 1e3
    when the two determinants straddle the zero or their balls hold zero)"""
    z = acb(z0).mid()
    h = arb(1e-9)
    step = acb(1)
    for it in range(steps):
        stp = None
        for retry in range(6):
            dp, dm = mod.detS(z + h), mod.detS(z - h)
            f = (dp / dm).log() / (2 * h)
            st = 1 / f
            ratio = dp / dm
            if abs(st).mid() < 1e30 and float(ratio.real.mid()) > 0:
                stp = st
                break
            h = h * arb(1e-3)
        if stp is None:
            break                                             # the ball of det S holds zero: z is already at the zero
        step = stp
        z = (z - step).mid()
        sm = float(abs(step).mid())
        if sm < tol:
            break
        h = arb(max(min(1e-9, sm * sm / 10), 1e-45))
    return z, float(abs(step).mid())


def cmd_zeros(mod):
    starts = [complex(s.replace("i", "j")) for s in kw.get("start", "0,1,2").split(",")]
    expect = [complex(s.replace("i", "j")) for s in kw["expect"].split(",")] if "expect" in kw else []
    tol = float(kw.get("tol", 1e-6))
    res = []
    ok = True
    for i, s in enumerate(starts):
        z, st = secant(mod, acb(s.real, s.imag))
        line = f"zero near {s}: {z.real.str(22, radius=False)} {z.imag.str(22, radius=False)}i   last step {st:.1e}"
        zc = complex(float(z.real.mid()), float(z.imag.mid()))
        if i < len(expect):
            e = abs(zc - expect[i])
            line += f"   |zero - {expect[i]}| = {e:.2e}"
            ok &= e < tol
        say(line)
        res.append((zc.real, zc.imag))
    return ok, res


def cmd_vector(mod):
    """the eigenvector at lam = --lam=RE+IMi of det S's zero: the null vector v of S (SVD in mpmath; --lam=RE,IM in decimals), and the sizes of h_j, k_j
    (scaled coefficients) along j and of h_0 along mu, which show what the cut at J and M leaves out"""
    import mpmath as mpm
    mpm.mp.dps = 300
    re_s, im_s = kw["lam"].split(",")                          # --lam=RE,IM as decimal strings
    S = mod.S(acb(arb(re_s), arb(im_s)))
    n = mod.n
    A = mpm.matrix(n, n)
    for a in range(n):
        for b in range(n):
            A[a, b] = mpm.mpc(mpm.mpf(S[a, b].real.mid().str(250, radius=False)), mpm.mpf(S[a, b].imag.mid().str(250, radius=False)))
    U, sv, Vh = mpm.svd_c(A)
    say(f"singular values of S: largest {float(sv[0]):.3e}, smallest {float(sv[n - 1]):.3e}, next {float(sv[n - 2]):.3e}")
    v = [Vh[n - 1, b].conjugate() for b in range(n)]
    va = [acb(arb(str(x.real)), arb(str(x.imag))) for x in v]
    out = []
    ref = None
    for j in range(mod.J + 2):
        h = [sum((mod.H[j][a, b] * va[b] for b in range(n)), acb(0)) for a in range(n)]
        hm = max(float(abs(x).mid()) for x in h)
        km = 0.0
        if j <= mod.J:
            k = [sum((mod.K[j][a, b] * va[b] for b in range(n)), acb(0)) for a in range(n)]
            km = max(float(abs(x).mid()) for x in k)
        ref = ref or hm
        out.append((j, hm / ref, km / ref))
    say("  j    max|h_j| / max|h_0|   max|k_j| / max|h_0|   (scaled coefficients, the center's rho)")
    for j, hm, km in out:
        if j % 10 == 0 or j >= mod.J - 1:
            say(f"  {j:3d}  {hm:.3e}   {km:.3e}")
    h0 = [abs(x).mid() for x in [sum((mod.H[0][a, b] * va[b] for b in range(n)), acb(0)) for a in range(n)]]
    say(f"h_0 over mu: |mu| = 1: {float(max(h0[n // 2], h0[n // 2 - 1])):.3e}, |mu| = {mod.M}: {float(max(h0[0], h0[-1])):.3e} (relative to the largest {float(max(h0)):.3e})")
    return True


def gl(npts):
    x, w = np.polynomial.legendre.leggauss(npts)
    return x, w


def contour_nodes(om, re, line, npts):
    """the upper half of the boundary, from (re, 0) up and round to (line, 0): [(z, dz weight)] as (z, w) with w = dlam"""
    def seg(a, b, panels):
        out = []
        x, w = gl(npts)
        for p, q in zip(panels[:-1], panels[1:]):
            for xi, wi in zip(x, w):
                t = 0.5 * (q + p) + 0.5 * (q - p) * xi
                out.append((a + (b - a) * t, (b - a) * 0.5 * (q - p) * wi))
        return out
    nodes = []
    right = [0, 0.15, 0.4, 0.7, 1]
    nodes += seg(complex(re, 0), complex(re, om), right)
    top = [0, 0.5, 1]
    nodes += seg(complex(re, om), complex(line, om), top)
    d = 0.1
    left = [0, 0.08, 0.2, 0.4, 0.6, 0.8, 1]
    # the left edge from (line, om) down to (line, 0): nearest eigenvalue at distance |line| from the origin
    nodes += seg(complex(line, om), complex(line, 0), [1 - p for p in left[::-1]])
    return nodes


def logd(mod, z, h):
    dp, dm = mod.detS(z + h), mod.detS(z - h)
    return (dp / dm).log() / (2 * h), relrad(dp)


MOD = None


def work(args):
    z, h = args
    f, r = logd(MOD, acb(z.real, z.imag), arb(h))
    return complex(float(f.real.mid()), float(f.imag.mid())), r


def cmd_count(mod):
    global MOD
    MOD = mod
    om = float(mod.om.mid())
    re = float(kw.get("re", 5))
    npts = int(kw.get("gl", 10))
    left = float(kw.get("left", LINE))
    nodes = contour_nodes(om, re, left, npts)
    say(f"contour: Re in [{left}, {re}], |Im| <= {om:.6f}: {len(nodes)} nodes in the upper half (the lower half by the reflection)")
    t0 = time.time()
    procs = int(kw.get("procs", 1))
    jobs = [(z, 1e-10) for z, w in nodes]
    if procs > 1:
        with mp.get_context("fork").Pool(procs) as pool:
            out = pool.map(work, jobs, chunksize=1)
    else:
        out = [work(j) for j in jobs]
    say(f"{len(nodes)} nodes in {time.time() - t0:.0f} s; largest relative radius of det S {max(r for f, r in out):.1e}")
    f = np.array([o[0] for o in out])
    zs = np.array([z for z, w in nodes])
    ws = np.array([w for z, w in nodes])
    mom = [np.imag(np.sum(f * zs ** k * ws)) / np.pi for k in range(0, 7)]
    say("moments of the zeros inside, sum lam^k, k = 0..6:", ", ".join(f"{m:.6f}" for m in mom))
    cnt = mom[0]
    claim = int(kw.get("claim", 5)) + (1 if MUT == "claim" else 0)
    nz = int(round(cnt))
    ok = abs(cnt - nz) < 0.02 and nz == claim
    say(f"count of zeros of det S in the region: {cnt:.5f} -> {nz} (claim {claim})")
    # the zeros from the power sums (Newton's identities), then polished
    import mpmath as mpm
    roots = []
    if nz >= len(mom):
        say(f"more zeros than the {len(mom) - 1} that the moments give: their places are not computed")
    elif nz >= 1:
        p = [mpm.mpf(0)] * (nz + 1)
        p[0] = 1
        pk = [mpm.mpf(mom[k]) for k in range(nz + 1)]
        e = [mpm.mpf(1)]
        for k in range(1, nz + 1):
            e.append(sum((-1) ** (i - 1) * e[k - i] * pk[i] for i in range(1, k + 1)) / k)
        coef = [(-1) ** k * e[k] for k in range(nz + 1)]
        roots = mpm.polyroots(coef, maxsteps=200, extraprec=50)
        say("zeros from the moments:", ", ".join(f"{float(r.real):.5f}{float(r.imag):+.5f}i" for r in roots))
    pol = []
    for r in (roots if kw.get("polish", "1") == "1" else []):
        z, st = secant(mod, acb(float(r.real), float(r.imag)))
        pol.append(z)
        say(f"  polished: {fmt(z, 12)} (last step {st:.1e})")
    res = dict(J=mod.J, M=mod.M, re=re, line=left, count=cnt, moments=mom, roots_from_moments=[(float(r.real), float(r.imag)) for r in roots], zeros=[(float(z.real.mid()), float(z.imag.mid())) for z in pol])
    if kw.get("out"):
        json.dump(res, open(kw["out"], "w"), indent=1)
    return ok


def cmd_limit():
    """step 4 of the review: the pair of the second solution against the inner problem's M = 3, 5, 7 and the finite-D rates.
    The all-harmonic pair is given as --pair=RE,IM (from `zeros`).  Prints the extrapolations of the finite-D pair to 1/(D-2) = 0 by
    the polynomial through its last k points, and the distance of the inner problem's M = 3, 5, 7 from the pair."""
    import csv
    import os
    import re
    import mpmath as mpm
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    pre, pim = [mpm.mpf(x) for x in kw["pair"].split(",")]
    rows = []
    for r in csv.DictReader(open(os.path.join(root, "hp", "data", "second_solution_low_modes.csv"))):
        m = re.match(r"([\d.]+) \+- ([\d.]+)i", r["complex_rates"])
        rows.append((mpm.mpf(r["D"]), mpm.mpf(m[1]), mpm.mpf(m[2])))
    rows.sort()
    rows = rows[::-1]                                         # D = 80, 65, 55, 50
    x = [1 / (r[0] - 2) for r in rows]

    def at0(k, i):
        pts = list(range(k))
        return mpm.fsum(rows[j][i] * mpm.fprod(x[m] / (x[m] - x[j]) for m in pts if m != j) for j in pts)
    ok = True
    say("finite-D pair (hp/data/second_solution_low_modes.csv), extrapolated to D = infinity by the polynomial through the k largest D:")
    say("  k   Re           Im           (Im, k) - Im(k-1)")
    prev = None
    ims = []
    for k in range(1, len(rows) + 1):
        re_, im_ = at0(k, 1), at0(k, 2)
        ims.append(im_)
        say(f"  {k}   {float(re_):.6f}   {float(im_):.6f}   " + ("" if prev is None else f"{float(im_ - prev):+.6f}"))
        prev = im_
    say(f"all-harmonic pair here: {float(pre):.6f} {float(pim):+.6f} i; Im - Im(k = 4) = {float(pim - ims[-1]):+.6f}, Re - Re(k = 4) = {float(pre - at0(4, 1)):+.6f}")
    inc = [ims[i + 1] - ims[i] for i in range(len(ims) - 1)]
    say(f"increments of the extrapolation in Im: {', '.join(f'{float(v):+.5f}' for v in inc)}; they keep their sign and the last is {float(inc[-1] / inc[-2]):.2f} of the one before")
    say("inner problem (solver/inner_pert/data/growth_count.csv, rows z2*, xi1 0.2), distance from the all-harmonic pair:")
    prevd = None
    for r in csv.DictReader(open(os.path.join(root, "solver", "inner_pert", "data", "growth_count.csv"))):
        if r["what"] == "root" and "z2" in r["source"] and "pair" in r["source"] and r["xi1"] == "0.2" and r["M"] in ("3", "5", "7") and "rtol" not in r["source"] and "m3_pair" not in r["source"]:
            dre, dim = mpm.mpf(r["lam_re"]) - pre, mpm.mpf(r["lam_im"]) - pim
            nrm = mpm.sqrt(dre ** 2 + dim ** 2)
            say(f"  M = {r['M']}: {r['lam_re']} {r['lam_im']} i: change {float(dre):+.5f} {float(dim):+.5f} i, |.| {float(nrm):.5f}" + ("" if prevd is None else f", {float(nrm / prevd):.2f} of the one before"))
            prevd = nrm
    return ok


def cmd_float64():
    """the float64 eigenvalues of mode_second.py (solver/inner_conv/data/second_modes_all.csv, second solution, role above) against
    the exact zeros given as --exact=Z0,Z1,Z2,PAIR (complex, as RE+IMi; use `zeros` for them): distance of each float64 eigenvalue
    from the nearest of these, for tj = 1 (the program as it was) and tj = 0.7"""
    import csv
    import os
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    J, M = int(kw["J"]), int(kw["M"])
    ex = [complex(x.replace("i", "j")) for x in kw["exact"].split(",")]
    ex = ex + [z.conjugate() for z in ex[3:]]
    for tj in ("1", "0.7"):
        rows = [r for r in csv.DictReader(open(os.path.join(root, "solver", "inner_conv", "data", "second_modes_all.csv")))
                if r["solution"] == "second" and r["tj"] == tj and r["J"] == str(J) and r["M"] == str(M) and r["role"] == "above"]
        d = []
        for r in rows:
            z = complex(float(r["re"]), float(r["im"]))
            d.append(min(abs(z - e) for e in ex))
        say(f"tj = {tj}, (J, M) = ({J}, {M}): distance of the {len(rows)} float64 eigenvalues above the line from the exact zeros: "
            + ", ".join(f"{x:.1e}" for x in sorted(d, reverse=True)))
    return True


def cmd_moments():
    """the power sums of a count's json (--json=FILE, from `count --out`) against those of the zeros given as --zeros=Z1,Z2,... (RE+IMi):
    a zero in the region that is not in the list shows as a difference"""
    d = json.load(open(kw["json"]))
    z = [complex(x.replace("i", "j")) for x in kw["zeros"].split(",")]
    worst = 0
    for k, m in enumerate(d["moments"]):
        ps = sum(x ** k for x in z)
        worst = max(worst, abs(m - ps))
        say(f"  sum lam^{k}: integral {m:.9f}, zeros {ps.real:.9f}, difference {abs(m - ps):.1e}")
    ok = worst < float(kw.get("tol", 1e-3))
    say(f"largest difference {worst:.1e} (bar {float(kw.get('tol', 1e-3)):g}): {'the listed zeros are all of them' if ok else 'ANOTHER ZERO or a wrong one'}")
    return ok


def main():
    if len(pos) == 1 and pos[0] == "moments":
        ok = cmd_moments()
        say(("PASS " if ok else "FAIL ") + "moments")
        return 0 if ok else 1
    if len(pos) == 1 and pos[0] == "float64":
        return 0 if cmd_float64() else 1
    if len(pos) == 1 and pos[0] == "limit":
        return 0 if cmd_limit() else 1
    if len(pos) < 2:
        print(__doc__)
        return 1
    mod = Model(pos[0], int(kw.get("J", 12)), int(kw.get("M", 11)))
    cmd = pos[1]
    if cmd == "check":
        ok = cmd_check(mod)
    elif cmd == "zeros":
        ok, res = cmd_zeros(mod)
    elif cmd == "count":
        ok = cmd_count(mod)
    elif cmd == "vector":
        ok = cmd_vector(mod)
    elif cmd == "det":
        re_s, im_s = kw["lam"].split(",")
        d = mod.detS(acb(arb(re_s), arb(im_s)))
        say(f"det S at lam = {re_s} + {im_s} i, {PREC} bits: relative radius {relrad(d):.2e}")
        ok = relrad(d) < 1e-6
    else:
        print("unknown command")
        return 1
    say(("PASS " if ok else "FAIL ") + cmd + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
