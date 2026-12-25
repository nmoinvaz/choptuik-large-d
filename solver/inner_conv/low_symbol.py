#!/usr/bin/env python3
"""low_symbol.py: the high-power part of 1 - A DF for the first solution at a finite D, in float64, for the ways of
building the space (#89, notes/A_FINITE_D_LOW.md). Nothing here is a bound. *numerical evidence*.

The map is Phi(Y) = A(c Z), Z = B(c Y), c = exp(I E), (1 + e1 (2T + 2)) E = P + e1 u E (P - E), P = (Y^2 + e u Z^2)/2
(proof/A_all_box_second.md section 1), in the variable u (T = u d/du, the powers p; Basis) or in v = u/(u + a)
(T = v (1 - v) d/dv; VBasis, conv_v.py's equations). A column of d Phi at a power q beyond the block is the same
recursion with a unit h at power q, harmonic nu (Far.K); its weighted norm sum |K(p, mu)| r^(p - q) has to stay below 1.
The symbol of the far operator is e c^2 / u (u), e (1 - v) c^2 / (a v) (v). The table gives its size, Op_eff = norm / r,
for the forms of the norm:
    way1   ||c||^2        the product of the norms (nk_point.py)
    way3a  ||c^2||        the norm of the product
    way3b  ||c^16||^(1/8) a power of the product (Gelfand), and sup |c|^2 on the torus |u| = r (the limit of any norm
                          built from the values of c; a floor, not a bound)
    way2   ||(1 - v) c^2|| / a in the disc |v| = r

    low_symbol.py table STATE_U.npz... [--v=STATE_V.npz,...] --out=FILE.csv   the table; the u states give D, the v states a
    (data/low_symbol.csv: five states u_13_90_<D>.npz of conv.py at D 200, 100, 60, 50, 40 and v_13_90_60, va0.08_13_90_60,
    va0.10_13_90_60 of conv_v.py, notes/A_FINITE_D_LOW.md section 6 gives the chain)
    low_symbol.py columns STATE_U.npz... --out=FILE.csv [--q=91 --N=151 --m=6]   (data/low_columns.csv: the u_13_90_<D>.npz
    of D 200, 100, 60 and 40, as above)   K^m h from a unit h at power q, harmonic 1: the
    weighted l1 norm (exact, and with every coefficient and operator in absolute value) and the weighted l2 norm, at two radii
    low_symbol.py check [--mutate=e|abs|denominator]     controls on D 200 (u) and D 60 (v) states; exit 1 when one fails"""
import sys

import numpy as np
from scipy.signal import fftconvolve

W0 = 2 * np.pi / 1.64389375


class Basis:
    """arrays F[k, mu + L] (power k of u in units of r, harmonic mu); ab=True gives the majorant operators (absolute values)"""
    def __init__(s, e, w, N, L, ab=False, mutate=None, r=1.0):
        s.r, s.e, s.w, s.N, s.L, s.ab = r, e, w, N, L, ab; s.mu = np.arange(-L, L + 1); s.k = np.arange(N)[:, None]
        if mutate == "e" and not ab: e = e * 1.01
        s.mutate = mutate; s.e, s.e1 = e, e / (1 - e)

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]

    def up(s, F):
        """u F"""
        g = s.z(); g[1:] = s.r * F[:-1]; return g

    def den(s, base, lam):
        d = base + lam * 1j * s.mu[None, :] * s.w
        return np.abs(d) if s.ab else d

    def Dop(s, F):
        """(1 + e1 (2T + 2))^-1"""
        return F / (1 + s.e1 * (2 * s.k + 2.0))

    def A(s, F):
        """(1 + e (2T + 1)) (2T + 1 + i mu w)^-1"""
        return (1 + s.e * (2 * s.k + 1.0)) * F / s.den(2 * s.k + (2.0 if s.mutate == 'denominator' else 1.0), 1)

    def B(s, F):
        """[u (2T + 2 + i mu w)]^-1 2T"""
        r = s.z(); r[:-1] = (2 * s.k * F)[1:] / s.r
        return r / s.den(2 * s.k + 2.0, 1)

    def I(s, F):
        """(1/2) int_0^u F du"""
        g = s.z(); g[1:] = s.r * F[:-1] / (2 * (s.k[:-1] + 1.0)); return g

    def exp(s, g):
        one = s.z(); one[0, s.L] = 1; c, t = one.copy(), one.copy()
        for n in range(1, s.N):
            t = s.mul(t, g) / n; c = c + t
            if np.abs(t).max() < 1e-19: break
        return c


class Far:
    """the columns of d Phi beyond the block, for fields (Y, Z, E, c, P) in a Basis"""
    def __init__(s, b, Y, Z, E, c, P):
        s.b = b; ab = b.ab; f = (lambda F: np.abs(F)) if ab else (lambda F: F)
        s.Y, s.Z, s.E, s.c, s.P = map(f, (Y, Z, E, c, P)); s.PE = (np.abs(P) + 2 * np.abs(E)) if ab else P - 2 * E; s.one = b.z(); s.one[0, b.L] = 1

    def K(s, h, its=None):
        """d Phi h; the causal system solved by iteration"""
        b = s.b; dE = b.z(); dZ = b.z(); cc = s.c; ch = b.mul(cc, h); out = None
        for _ in range(its or b.N + 5):
            dP = b.mul(s.Y, h) + b.e * b.up(b.mul(s.Z, dZ))
            dEn = b.Dop(dP + b.e1 * b.up(b.mul(s.E, dP)) + b.e1 * b.up(b.mul(s.PE, dE)))
            dc = b.mul(cc, b.I(dEn)); dZn = b.B(b.mul(dc, s.Y) + ch)
            new = b.A(b.mul(dc, s.Z) + b.mul(cc, dZn))
            if out is not None and np.abs(new - out).sum() < 1e-15 * max(np.abs(new).sum(), 1e-300): out = new; break
            dE, dZ, out = dEn, dZn, new
        return out

    def unit(s, q, nu):
        h = s.b.z(); h[q, s.b.L + nu] = 1; return h


def wnorm(F, r, q=0, lo=0):
    """sum |F(p, mu)| r^(p - q) over the powers p >= lo"""
    p = np.arange(F.shape[0]) - q; m = np.abs(F).sum(1) * r ** p.astype(float); return float(m[lo:].sum())


def phi(b, Y, its=200):
    """Phi(Y) = A(c Z) and the fields, Z = B(c Y) and E solved together by iteration"""
    P = b.mul(Y, Y) / 2; E = b.Dop(P); Z = b.z()
    for _ in range(its):
        c = b.exp(b.I(E)); Zn = b.B(b.mul(c, Y)); P = (b.mul(Y, Y) + b.e * b.up(b.mul(Zn, Zn))) / 2; En = b.Dop(P + b.e1 * b.up(b.mul(E, P - E)))
        d = max(np.abs(Zn - Z).max(), np.abs(En - E).max()); Z, E = Zn, En
        if d < 1e-17: break
    c = b.exp(b.I(E)); return b.A(b.mul(c, Z)), (E, c, Z, P)


def load_u(f, r, L=None):
    """a conv.py state: Y, Z with the coefficient of u^j times r^j (u = r x), omega, e, the Conv"""
    import conv
    s, x = conv.load(f); D, w = s.unpack(x); _, S = s.series_S(x); J = s.J; L = L or s.L; sc = (r / s.rho) ** np.arange(J + 1.0)
    Y = np.zeros((J + 1, 2 * L + 1), complex); Z = np.zeros_like(Y)
    Y[:, L - s.L:L + s.L + 1] = (D[:J + 1] * sc[:, None])[:, :2 * s.L + 1]; Z[:, L - s.L:L + s.L + 1] = (S[:J + 1] * sc[:, None])[:, :2 * s.L + 1]
    return Y, Z, w, s.e, s


def load_v(f):
    """a conv_v.py state: Y, Z (coefficient of v^j), omega, e, the ConvV"""
    import conv_v
    z = np.load(f); s = conv_v.ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); Y, Z, w = s.unpack(z["x"])
    return Y[:, :2 * s.L + 1], Z[:, :2 * s.L + 1], w, s.e, s


def high_u(b, Y, Z, E, c, P, r, J):
    """nk_point.py's bracket nc^2/rho + d0 back/(J + 3) of its high-power bound, and the bound (1/(2J+3) + e) times it"""
    n = lambda F: wnorm(F, 1.0); e, e1 = b.e, b.e1
    Y1 = Y + e1 * b.up(b.mul(E, Y)); Z1 = e * b.up(Z + e1 * b.up(b.mul(E, Z))); R1 = e1 * b.up(P - 2 * E)
    nc, nW, nG, nY1, nZ1, nR1 = n(c), n(b.mul(c, Y)), n(b.mul(c, Z)), n(Y1), n(Z1), n(R1); q = nZ1 * nW / 2 + nR1
    d0 = (nY1 + nZ1 * nc / r) / (1 - q) if q < 1 else np.inf; br = nc ** 2 / r + d0 * (nc * nW + r * nG) / 2 / (J + 3)
    return br, (1 / (2 * J + 3) + b.e) * br


def torus_sup(c, L):
    """sup |c| over |x| = 1 (the scaled u) and every phase theta"""
    Nx, Nt = 256, 256; A = np.zeros((Nx, Nt), complex)
    for k in range(c.shape[1]): A[:c.shape[0], (k - L) % Nt] += c[:, k]
    return float(np.abs(np.fft.ifft2(A) * Nx * Nt).max())


def u_row(f, r):
    """the u-forms of the symbol at radius r: fixed-point residual, the fields' e, then the four values"""
    Y, Z, w, e, s = load_u(f, r); b = Basis(e, w, Y.shape[0], s.L, r=r); Yn, (E, c, Zn, P) = phi(b, Y)
    c2 = b.mul(c, c); c4 = b.mul(c2, c2); c8 = b.mul(c4, c4); c16 = b.mul(c8, c8); n1 = wnorm(c, 1.0)
    res = float(np.abs(Yn - Y).max()); hi = high_u(b, Y, Z, E, c, P, r, 76)[0]
    return dict(e=e, res=res, way1=n1 ** 2 / r, way3a=wnorm(c2, 1.0) / r, way3b=wnorm(c16, 1.0) ** (1 / 8) / r, sup=torus_sup(c, s.L) ** 2 / r, nk_bracket76=hi)


def v_row(f, r):
    Y, Z, w, e, s = load_v(f); sc = (r ** np.arange(Y.shape[0]))[:, None]; b = VBasis(s.a, e, w, Y.shape[0], s.L, r=r)
    Yn, (E, c, Zn) = b.phi(Y * sc); one = b.z(); one[0, s.L] = 1; om = one.copy(); om[1, s.L] = -r
    return dict(e=e, a=s.a, res=float(np.abs(Yn - Y * sc).max()), way2=wnorm(b.mul(om, b.mul(c, c)), 1.0) / (s.a * r), way1v=wnorm(c, 1.0) ** 2 / (s.a * r))


U_R = [0.02, 0.03, 0.04, 41 / 1024, 0.05, 0.055, 0.06, 0.065]; V_R = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
HEAD = ["D", "form", "param", "r", "Op_eff", "high_J90", "high_J120", "e", "residual"]


def table(us, vs, out):
    """rows: form, the u radius r or the v pair (a, r), Op_eff = norm / r, and (1/(2J+3) + e) Op_eff at J 90 and 120"""
    import csv, re
    rows = []
    for f in us:
        D = re.search(r"_(\d+)\.npz$", f).group(1)
        for r in U_R:
            q = u_row(f, r)
            for form in ("way1", "way3a", "way3b", "sup"):
                rows.append([D, form, "r", r, q[form], *[(1 / (2 * J + 3) + q["e"]) * q[form] for J in (90, 120)], q["e"], q["res"]])
    for f in vs:
        D = re.search(r"_(\d+)\.npz$", f).group(1)
        for r in V_R:
            q = v_row(f, r)
            for form in ("way2", "way1v"):
                rows.append([D, form, f"a={q['a']:g}", r, q[form], *[(1 / (2 * J + 3) + q["e"]) * q[form] for J in (90, 120)], q["e"], q["res"]])
    with open(out, "w", newline="") as h:
        w = csv.writer(h); w.writerow(HEAD); w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in r] for r in rows])
    return rows




class VBasis:
    """the fields in v = u/(u + a) (conv_v.py's equations); arrays F[k, mu + L] hold the coefficient of v^k times r^k"""
    def __init__(s, a, e, w, N, L, r=1.0, mutate=None):
        s.a, s.w, s.N, s.L, s.r = a, w, N, L, r; s.mu = np.arange(-L, L + 1); s.k = np.arange(N)[:, None]
        if mutate == "e": e = e * 1.01
        s.e, s.e1 = e, e / (1 - e)

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]

    def up(s, F):
        """u F = a (v + v^2 + ...) F"""
        g = s.z(); acc = np.zeros(2 * s.L + 1, complex)
        for k in range(1, s.N): acc = s.r * (acc + F[k - 1]); g[k] = s.a * acc
        return g

    def dl(s, F):
        """delta F = v (1 - v) F_v"""
        g = s.k * F; g[1:] -= s.r * s.k[:-1] * F[:-1]; return g

    def sweep(s, R, d, c1):
        """G_k d_k = R_k + c1 (k - 1) r G_(k-1)"""
        G = s.z()
        for k in range(s.N): G[k] = (R[k] + (c1 * s.r * (k - 1) * G[k - 1] if k else 0)) / d[k]
        return G

    def step(s, Y, E, c, Z):
        """one pass of E, c, Z from the previous pass (each pass fixes one more power)"""
        Qh = (s.mul(Y, Y) + s.e * s.up(s.mul(Z, Z))) / 2
        En = s.sweep(Qh + s.e1 * s.up(s.mul(E, Qh - E)), 1 + 2 * s.e1 * (1 + s.k), 2 * s.e1)
        g = s.mul(c, En); S = s.z(); h = s.z(); a1 = np.zeros(2 * s.L + 1, complex); a2 = a1.copy()
        for k in range(s.N): a1 = s.r * a1 + g[k]; a2 = s.r * a2 + a1; S[k] = a2
        cn = s.z(); cn[0, s.L] = 1; cn[1:] = s.r * s.a * S[:-1] / (2 * s.k[1:])
        dY = s.z(); dY[:-1] = s.k[1:] * Y[1:] / s.r; d1 = dY.copy(); d1[1:] -= 2 * s.r * dY[:-1]; d1[2:] += s.r ** 2 * dY[:-2]
        Zn = s.sweep(s.mul(cn, 2 * d1 / s.a + s.mul(En, Y)), 2 + 2 * s.k + 1j * s.mu[None, :] * s.w, 2.0)
        return En, cn, Zn

    def fields(s, Y, its=None):
        E, c, Z = s.z(), s.z(), s.z()
        for _ in range(its or s.N + 20):
            En, cn, Zn = s.step(Y, E, c, Z); d = max(np.abs(En - E).max(), np.abs(cn - c).max(), np.abs(Zn - Z).max()); E, c, Z = En, cn, Zn
            if d < 1e-17: break
        return E, c, Z

    def phi(s, Y):
        """Phi(Y): (1 + 2 delta + i mu w) Phi = c (Z + e [(1 + 2 delta) Z + u E Z]), and the fields"""
        E, c, Z = s.fields(Y); R = s.mul(c, Z + s.e * (Z + 2 * s.dl(Z) + s.up(s.mul(E, Z))))
        return s.sweep(R, 1 + 2 * s.k + 1j * s.mu[None, :] * s.w, 2.0), (E, c, Z)


def l2norm(F):
    return float(np.sqrt((np.abs(F) ** 2).sum()))


def columns(us, out, q=91, N=151, mm=6, rs=(0.04, 0.055)):
    """rows D, r, q, m, exact l1, abs l1, l2 of K^m h; the l2 norm is of the coefficients of u^p r^p"""
    import csv, re
    rows = []
    for f in us:
        D = re.search(r"_(\d+)\.npz$", f).group(1)
        for r in rs:
            Y, Z, w, e, s = load_u(f, r); Y = np.vstack([Y, np.zeros((N - Y.shape[0], Y.shape[1]), complex)])
            b = Basis(e, w, N, s.L, r=r); Yn, (E, c, Zn, P) = phi(b, Y); ba = Basis(e, w, N, s.L, r=r, ab=True)
            F = Far(b, Y, Zn, E, c, P); Fa = Far(ba, Y, Zn, E, c, P); h = F.unit(q, 1); ha = Fa.unit(q, 1)
            for m in range(1, mm + 1):
                h = F.K(h); ha = Fa.K(ha); rows.append([D, r, q, m, wnorm(h, 1.0), wnorm(ha, 1.0), l2norm(h)])
            print(f"D {D} r {r:.3f} q {q}: exact l1 {rows[-mm][4]:.4f}, abs l1 {rows[-mm][5]:.4f}, l2 {rows[-mm][6]:.4f} (m = 1)", flush=True)
    with open(out, "w", newline="") as h:
        w = csv.writer(h); w.writerow(["D", "r", "q", "m", "exact_l1", "abs_l1", "l2"]); w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in r] for r in rows])


def fd_check(mutate, uf):
    """K h against the central difference of Phi (always the exact Basis) at the state, h a unit at power 20 and harmonic 1"""
    r = 0.04; Y, Z, w, e, s = load_u(uf, r); N = Y.shape[0]; b0 = Basis(e, w, N, s.L, r=r); Yn, (E, c, Zn, P) = phi(b0, Y)
    b = Basis(e, w, N, s.L, ab=mutate == "abs", mutate=mutate, r=r); F = Far(b, Y, Zn, E, c, P); h = F.unit(20, 1); K = F.K(h)
    ep = 1e-4; Fd = (phi(b0, Y + ep * h)[0] - phi(b0, Y - ep * h)[0]) / (2 * ep); err = float(np.abs(K - Fd).sum() / np.abs(Fd).sum())
    print(f"u D 200: |K h - (Phi(Y + eps h) - Phi(Y - eps h))/2eps|_1 / |.|_1 {err:.1e} (limit 1e-5)"); return err < 1e-5


def check(mutate, uf, vf):
    """fixed point of Phi, nk_point's bracket against its stored control (59.66 at D 200, rho 41/1024, J 76), v against u"""
    ok = True; r = 41 / 1024; Y, Z, w, e, s = load_u(uf, r); b = Basis(e, w, Y.shape[0], s.L, ab=mutate == "abs", mutate=mutate, r=r)
    Yn, (E, c, Zn, P) = phi(b, Y); res = float(np.abs(Yn - Y).max()); br = high_u(b, Y, Z, E, c, P, r, 76)[0]
    print(f"u D 200: |Y - Phi(Y)| {res:.1e} (limit 1e-6), bracket {br:.2f} (59.66 +- 2%)"); ok &= res < 1e-6 and abs(br / 59.66 - 1) < 0.02
    Y, Z, w, e, s = load_v(vf); sc = (0.5 ** np.arange(Y.shape[0]))[:, None]; b = VBasis(s.a, e, w, Y.shape[0], s.L, r=0.5, mutate=mutate)
    Yn, _ = b.phi(Y * sc); res = float(np.abs(Yn - Y * sc).max()); print(f"v D 60: |Y - Phi(Y)| {res:.1e} (limit 1e-6)"); ok &= res < 1e-6
    ok &= fd_check(mutate, uf)
    return 0 if ok else 1


def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "table":
        rows = table(pos[1:], [x for x in o.get("v", "").split(",") if x], o["out"])
        for D in sorted({r[0] for r in rows}, key=lambda d: -int(d)):
            for form in ("way1", "way3a", "way3b", "sup", "way2"):
                v = [(x[4], x[3], x[2]) for x in rows if x[0] == D and x[1] == form]
                if v: m = min(v); print(f"D {D:>4} {form:6} best Op_eff {m[0]:.2f} at r {m[1]:.3f} {m[2] if form == 'way2' else ''}")
        return 0
    if pos and pos[0] == "columns":
        columns(pos[1:], o["out"], int(o.get("q", 91)), int(o.get("N", 151)), int(o.get("m", 6))); return 0
    if pos and pos[0] == "check":
        base = "/home/nathan/Source/out-89low/states/"
        return check(o.get("mutate"), o.get("u", base + "u_13_90_200.npz"), o.get("v", base + "v_13_90_60.npz"))
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
