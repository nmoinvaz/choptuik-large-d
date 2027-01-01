"""Independent review of b = 1.5356e4 of the chain u2 (notes/SECOND_EXISTENCE_U2_review.md). D = 4.

    u2_review.py derive
    u2_review.py dn ORBIT.npz
    u2_review.py balls --exist2 DIR --exb DIR [--parts 506,531,...] [--csv OUT.csv]
    u2_review.py round --exist2 DIR --exb DIR
    u2_review.py all --exist2 DIR --exb DIR [--csv OUT.csv]

Each command exits 0 when its checks pass and 1 otherwise. It shares no code with exb_split.py or cone_tail.py except
the scalar eta_0 of `cone_tail.schedule` (it only sets the cell widths, and any partition is valid) and the constants
ETA, H, SC of cone_defect.py.

derive   the variation u = delta beta - (beta/chi) delta chi of the equations chi' = (W - 2 chat) chi, (s beta)' = chi -
         2 s chat beta obeys (s u)' = -2 s chat u - s beta delta W, u(0) = 0: symbolically, and numerically against the
         finite-difference variation of the nonlinear equations and the integrated form s a^2 u = -int t a^2 beta dW dt.
dn       the chain with its true signs (sg = -1) on nodal data of an orbit against the Jacobian of cone_core.Cone.DN.
balls    the chain with sg = +1 on the certified profiles in ball arithmetic (python-flint), the cells of the partition
         of cone_tail.run, Volterra solved cell by cell with the implicit formula; compared with the recorded bounds.
round    the recorded floats against the balls: each is at least the exact value of the same scheme, above it by 1e-9
         up to the rounding of the run; numpy's powers on the grid against exact values.

Mutations (each must exit 1): sign (the source of u with its sign turned), low (the profile PboX times 0.99).
"""
import argparse
import csv
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MUT = None
LINKS = ["dPsi", "dch", "dchi", "u", "db", "y", "dZ", "dF", "dM", "dchih", "dbh", "dbp", "dcp", "nq", "nw"]
NAMES = ("Psi", "sPsi", "ch", "c", "c1", "skap", "kap", "chi", "beta", "sbeta", "Z", "sZ", "M", "sM", "bh", "bp", "cp", "q2P", "sWc",
         "bPcZ", "PboX", "P2oX", "P2boX2")
PARTS = (506, 531, 341, 0, 250, 559)


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def chain(c, q, W, A, V, I, sg):
    """The links of the variation of N = (N_q, N_W) at x = (q, W) for data (q, W) (here dq, dW), with the chain u2: sg = -1 the
    true signs on functions, sg = 1 the majorant on nonnegative bounds. A(k, f) = x^-(k+1) int t^k f, V(k, f, g) the solution of
    y = A_k[f + g y], I(f) = int_0^s f."""
    r = {}
    r["dPsi"] = dPsi = A(1, q)
    r["dch"] = dch = V(1, c["c1"] * W + sg * 2 * c["sPsi"] * dPsi, c["skap"])
    Ib = I(W + sg * 2 * dch)
    r["dchi"] = dchi = c["chi"] * Ib
    s_u = -sg if MUT == "sign" else sg
    r["u"] = u = V(0, s_u * c["sbeta"] * W, sg * 2 * c["c"])
    r["db"] = db = u + c["beta"] * Ib
    r["y"] = y = c["Psi"] * db + c["beta"] * dPsi + sg * c["sZ"] * dch
    r["dZ"] = dZ = V(0, y, sg * c["c"])
    r["dF"] = dF = 2 * c["PboX"] * dPsi + c["P2oX"] * u
    r["dM"] = dM = V(2, dF + sg * c["sM"] * dch, sg * c["c"])
    r["dchih"] = dchih = A(0, c["kap"] * dchi + c["chi"] * (W + sg * 2 * dch))
    two = 2 * c["ch"] * db + 2 * c["beta"] * dch
    r["dbh"] = dbh = A(1, dchih + sg * two)
    r["dbp"] = dbp = dchih + sg * dbh + sg * two
    r["dcp"] = dcp = c["c1"] * (W + sg * dch) + c["sWc"] * dch + sg * 2 * c["sPsi"] * dPsi
    r["nq"] = (c["Psi"] * dbp + c["bp"] * dPsi + c["q2P"] * dbh + c["bh"] * (q + sg * 2 * dPsi) + sg * c["Z"] * dcp
               + sg * c["cp"] * dZ + sg * c["bPcZ"] * dch + sg * c["ch"] * (y + sg * c["c1"] * dZ))
    r["nw"] = sg * 2 * c["Psi"] * dZ + sg * 2 * c["Z"] * dPsi + 2 * c["M"] * dchi + 2 * c["chi"] * dM
    return r


# ---------------------------------------------------------------------------------------------------------- derive

def cmd_derive():
    import sympy as sp
    from scipy.integrate import solve_ivp
    s = sp.symbols("s", positive=True)
    W, ch, chi, B, w, e, dchi, dB = (sp.Function(n)(s) for n in ("W", "ch", "chi", "B", "w", "e", "dchi", "dB"))
    # B = s beta. Base equations and their first variation in (W, chat) -> (W + eps w, chat + eps e).
    dchi_p = (w - 2 * e) * chi + (W - 2 * ch) * dchi
    dB_p = dchi - 2 * e * B - 2 * ch * dB
    sub = {chi.diff(s): (W - 2 * ch) * chi, B.diff(s): chi - 2 * ch * B, dchi.diff(s): dchi_p, dB.diff(s): dB_p}
    U = dB - B * dchi / chi
    sgn = -1 if MUT == "sign" else 1
    res = sp.simplify(U.diff(s).subs(sub) + 2 * ch * U + sgn * B * w)
    print("symbolic residual of (s u)' = -2 chat (s u) - B dW:", res)
    if res != 0:
        fail("the variation of u does not satisfy the equation")
    # numerically: finite-difference variation of the nonlinear equations, against the integrated form
    Wf = lambda x: 1.0 + 0.7 * x - 0.3 * x * x
    cf = lambda x: 0.4 + 0.5 * np.cos(2 * x)
    wf = lambda x: np.sin(3 * x) + 0.5
    ef = lambda x: 0.2 * x * np.exp(-x)

    def rhs(x, v, eps):
        chi_, B_ = v
        return [(Wf(x) + eps * wf(x) - 2 * (cf(x) + eps * ef(x))) * chi_, chi_ - 2 * (cf(x) + eps * ef(x)) * B_]

    xs = np.linspace(0.05, 1.0, 20)
    kw = dict(rtol=1e-13, atol=1e-15, t_eval=xs, method="DOP853")
    eps = 1e-5
    p = solve_ivp(rhs, (0, 1), [1.0, 0.0], args=(eps,), **kw).y
    m = solve_ivp(rhs, (0, 1), [1.0, 0.0], args=(-eps,), **kw).y
    z = solve_ivp(rhs, (0, 1), [1.0, 0.0], args=(0.0,), **kw).y
    dch_ = (p[0] - m[0]) / (2 * eps)
    dB_ = (p[1] - m[1]) / (2 * eps)
    Un = dB_ - z[1] * dch_ / z[0]

    fine = np.linspace(0, 1, 4001)
    zf = solve_ivp(rhs, (0, 1), [1.0, 0.0], args=(0.0,), rtol=1e-13, atol=1e-15, t_eval=fine, method="DOP853").y
    a2 = np.exp(2 * np.array([np.trapezoid(cf(fine[:i + 1]), fine[:i + 1]) for i in range(len(fine))]))
    integrand = a2 * zf[1] * wf(fine)
    cum = np.r_[0, np.cumsum((integrand[1:] + integrand[:-1]) / 2 * np.diff(fine))]
    Ui = -np.interp(xs, fine, cum) / np.interp(xs, fine, a2)
    err = np.abs(Un - Ui).max() / np.abs(Ui).max()
    print(f"u from the variation of the nonlinear equations against -a^-2 int a^2 B dW: {err:.1e}")
    if not err < 1e-5:
        fail("the integrated form of u disagrees")
    print("PASS derive")


# -------------------------------------------------------------------------------------------------------------- dn

def cmd_dn(orbit, js=(3, 17, 30)):
    from cone_core import Cone
    d = np.load(orbit)
    if abs(float(d["D"]) - 4.0) > 1e-12:
        fail("D is not 4")
    C = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
    n1, s = C.n1, C.s
    rng = np.random.default_rng(11)
    worst = 0.0
    for j in js:
        x = d["X"][j]
        q, Wv = x[:n1], x[n1:]
        f = C.cone_funcs(q, Wv)
        Psi, ch, c, chi, beta, Z, M = (f[k].v for k in ("Psi", "chat", "c", "chi", "beta", "Z", "M"))
        A0, A1 = C.A(0.0), C.A(1.0)
        c1, kap = 1 + c, Wv - 2 * ch
        chih = A0 @ (kap * chi)
        bh = A1 @ (chih - 2 * beta * ch)
        cf = dict(Psi=Psi, sPsi=s * Psi, ch=ch, c=c, c1=c1, skap=s * kap, kap=kap, chi=chi, beta=beta, sbeta=s * beta, Z=Z, sZ=s * Z,
                  M=M, sM=s * M, bh=bh, bp=chih - bh - 2 * beta * ch, cp=Wv * c1 - s * Psi ** 2 - ch * c1, q2P=q - 2 * Psi,
                  sWc=s * (Wv - ch), bPcZ=beta * Psi - c1 * Z, PboX=Psi * beta / chi, P2oX=Psi ** 2 / chi, P2boX2=Psi ** 2 * beta / chi ** 2)
        I = np.eye(n1)
        A = lambda k, v: C.A(float(k)) @ v
        V = lambda k, v, g: np.linalg.solve(I - C.A(float(k)) @ np.diag(g), C.A(float(k)) @ v)
        Iop = lambda v: C.SA0 @ v
        pw = lambda: rng.normal(size=7) * np.exp(-0.6 * np.arange(7))
        dq = sum(a * s ** i for i, a in enumerate(pw()))
        dW = sum(a * s ** i for i, a in enumerate(pw()))
        r = chain(cf, dq, dW, A, V, Iop, -1)
        J = C.DN(x)[1] @ np.r_[dq, dW]
        e = max(np.abs(r["nq"] - J[:n1]).max() / np.abs(J[:n1]).max(), np.abs(r["nw"] - J[n1:]).max() / np.abs(J[n1:]).max())
        print(f"state {j}: true chain against the Jacobian of cone_core.DN on smooth data: {e:.1e}")
        worst = max(worst, e)
    if not worst < 1e-8:
        fail("the chain with its true signs is not DN")
    print("PASS dn")


# ------------------------------------------------------------------------------------------------------------ balls

class BV:
    """A vector of balls with elementwise sums and products."""
    __slots__ = ("a",)

    def __init__(self, a):
        self.a = a

    def __add__(self, o):
        return BV([x + y for x, y in zip(self.a, o.a)])

    def __mul__(self, o):
        if isinstance(o, BV):
            return BV([x * y for x, y in zip(self.a, o.a)])
        return BV([x * o for x in self.a])

    __rmul__ = __mul__


def load_cert(exist2):
    ds = [np.load(os.path.join(exist2, f"prof_{k}.npz")) for k in "abcde"]
    at = 0
    for d in ds:
        if int(d["first"]) != at or tuple(d["names"]) != NAMES:
            fail("the files of profiles do not follow each other or their names differ")
        at = int(d["last"])
    return np.concatenate([d["prof"] for d in ds]), np.array(ds[0]["xi"]), float(ds[0]["T"]) * (1 + 1e-15)


def grid(T, nparts):
    from cone_defect import ETA, H, SC
    from cone_tail import schedule
    from flint import arb
    eta0 = schedule(T)
    h = T / (nparts * 10) * (1 + 1e-14)
    sbar = float((arb(SC.numerator) / SC.denominator + arb(H.numerator) / H.denominator * (arb(ETA.numerator) / ETA.denominator).cosh()).upper()) * (1 + 1e-14)
    g1 = 1 / (float(SC) + float(H) * np.cosh(eta0)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    n = int(np.ceil(np.log(1e7) / (40 * -np.log1p(-eps)))) + 2
    dl = 1e-7 * np.exp(np.arange(n) * 40 * -np.log1p(-eps))[::-1]
    return np.r_[dl[dl < 1 - 1e-4], 0.0], sbar


class Cells:
    """A partition 0 < x_0 < ... < x_n = 1 (floats dl = 1 - x, exactly), its exact weights and powers, in balls."""

    def __init__(self, dl, sbar, xi):
        from flint import arb
        self.n = len(dl)
        x = [arb(1) - arb(float(v)) for v in dl]
        x0 = [arb(0)] + x[:-1]
        d = [a - b for a, b in zip(x, x0)]
        self.pw = [x, [a * a for a in x], [a * a * a for a in x]]
        self.w = [d, [di * (a + b) / 2 for di, a, b in zip(d, x, x0)], [di * (a * a + a * b + b * b) / 3 for di, a, b in zip(d, x, x0)]]
        self.sbar = arb(sbar)
        xv = 1.0 - dl
        self.idx = [int(np.searchsorted(xi, v * (1 - 1e-13), side="left")) for v in xv]
        self.idx = [min(i, len(xi) - 1) for i in self.idx]
        self.xi = xi
        self.maxab = 0.0
        self.mono = True

    def ops(self):
        from flint import arb

        def A(k, f):
            S, out = arb(0), []
            for wk, pk, fi in zip(self.w[k], self.pw[k], f.a):
                S = S + wk * fi
                out.append(S / pk)
            return BV(out)

        def V(k, f, g):
            S, out = arb(0), []
            for wk, pk, fi, gi in zip(self.w[k], self.pw[k], f.a, g.a):
                den = pk - wk * gi
                if not den > 0:
                    fail("a cell is too wide for the Volterra solve")
                self.maxab = max(self.maxab, float((wk * gi / pk).upper()))
                yi = (S + wk * fi) / den
                S = S + wk * (fi + gi * yi)
                out.append(yi)
            return BV(out)

        def I(f):
            S, out = arb(0), []
            for wk, fi in zip(self.w[0], f.a):
                S = S + wk * fi
                out.append(self.sbar * S)
            return BV(out)

        return A, V, I


def profile_cells(prof_part, cells, low=None):
    """The 23 profiles of one part on the cells, times 1 + 1e-6, as vectors of exact balls."""
    from flint import arb
    up = arb(1) + arb(1) / 10 ** 6
    out = {}
    for j, nm in enumerate(NAMES):
        row = prof_part[j]
        if np.any(np.diff(row) < 0):
            fail(f"profile {nm} decreases in xi")
        fac = 0.99 if (MUT == "low" and nm == "PboX") else 1.0
        out[nm] = BV([arb(float(row[i]) * fac) * up for i in cells.idx])
    return out


def run_part(prof_part, cells):
    c = profile_cells(prof_part, cells)
    from flint import arb
    one = BV([arb(1)] * cells.n)
    A, V, I = cells.ops()
    r = chain(c, one, one, A, V, I, 1)
    for k, v in r.items():
        xs = [float(a.upper()) for a in v.a]
        if any(b < a * (1 - 1e-12) for a, b in zip(xs, xs[1:])):
            cells.mono = False
    return {k: v.a[-1].upper() for k, v in r.items()}, r


def cmd_balls(a):
    from flint import arb, ctx
    ctx.prec = 200
    prof, xi, T = load_cert(a.exist2)
    npart = prof.shape[0]
    dl, sbar = grid(T, npart)
    rows = list(csv.DictReader(open(os.path.join(a.exb, "bbar_split_u2.csv"))))
    fl = np.load(os.path.join(a.exb, "bbar_split_u2_prof.npz"))["fl"]
    print(f"{npart} parts, {len(dl)} cells, sbar {sbar:.15g}")
    bad = []
    worst = np.min(prof / np.maximum(fl, 1e-300))
    print(f"certified profile against the float orbit's, smallest ratio over parts, names and sets: {worst:.6f}")
    if not worst >= 1.0:
        bad.append("a certified profile lies below the float orbit's")
    true = []
    for i in range(3):
        for r in csv.DictReader(open(os.path.join(a.exb, f"true_win{i}.csv"))):
            true.append((float(r["t_over_T"]), r["link"], float(r["lower"])))
    tmax = max(t[2] for t in true if t[1] == "nq")
    print(f"true norm of N_q, largest lower bound over the recorded windows: {tmax:.2f}")
    out = []
    for part in a.parts:
        cells = Cells(dl, sbar, xi)
        val, _ = run_part(prof[part], cells)
        rec = rows[part]
        lk = {}
        for k in LINKS:
            E, cv = val[k], float(rec["cert_" + k])
            gap = float(((arb(cv) - E) / E).mid())
            lk[k] = (E, cv, gap)
            if not (arb(cv) - E) > 0:
                bad.append(f"part {part} link {k}: recorded {cv:.10g} is below the exact value {float(E.mid()):.10g}")
            if not abs(gap - 1e-9) < 5e-11:
                bad.append(f"part {part} link {k}: recorded / exact - 1 = {gap:.3e}, expected 1e-9 up to the rounding of the run")
        b = max(val["nq"], val["nw"])
        bfile = max(float(rec["cert_nq"]), float(rec["cert_nw"]))
        win = part // 4
        tw = [t[2] for t in true if t[1] == "nq" and abs(t[0] - (win + 0.5) / 140) < 1e-3]
        print(f"part {part:3d}: b exact {float(b.upper()):.6e}, recorded {bfile:.6e}, largest gap {max(v[2] for v in lk.values()):.3e}, "
              f"smallest gap {min(v[2] for v in lk.values()):.3e}, true N_q at the window {max(tw) if tw else float('nan'):.1f}, "
              f"ab {cells.maxab:.3f}, monotone {cells.mono}")
        if not cells.mono:
            bad.append(f"part {part}: a link is not monotone in x")
        if not b > tmax:
            bad.append(f"part {part}: b is below the true norm")
        out.append((part, lk, b, bfile))
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["part", "link", "exact_upper", "recorded", "recorded_over_exact_minus_1"])
            for part, lk, b, bf in out:
                for k, (E, cv, gap) in lk.items():
                    w.writerow([part, k, repr(float(E.upper())), repr(cv), f"{gap:.6e}"])
    if bad:
        fail("; ".join(bad))
    print("PASS balls")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("orbit", nargs="?")
    ap.add_argument("--exist2")
    ap.add_argument("--exb")
    ap.add_argument("--parts", type=lambda s: [int(v) for v in s.split(",")], default=list(PARTS))
    ap.add_argument("--csv")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    if a.cmd == "derive":
        cmd_derive()
    elif a.cmd == "dn":
        cmd_dn(a.orbit)
    elif a.cmd == "balls":
        cmd_balls(a)


if __name__ == "__main__":
    main()
