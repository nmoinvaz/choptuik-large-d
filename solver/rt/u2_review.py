"""Independent review of b = 1.5356e4 of the chain u2 (notes/SECOND_EXISTENCE_U2_review.md). D = 4.

    u2_review.py derive
    u2_review.py dn ORBIT.npz
    u2_review.py balls --exist2 DIR --exb DIR [--parts 506,531,...|all] [--procs N] [--csv OUT.csv]
    u2_review.py round --exist2 DIR --exb DIR
    u2_review.py sens --exist2 DIR --exb DIR [--factor F] [--mutate=NAME]

The tracked table data/u2_review_six.csv is made by `balls --parts 506,531,341,0,250,559 --csv data/u2_review_six.csv`; the
560-part table stays in the raw-data repository.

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

sens     exgaps_round.py (the tracked relative error of one evaluation) with this file's chain, and its assumed errors of the
         cell weights and powers times F: passes at 1, fails at 1000.

Mutations (each must exit 1): sign (the source of u with its sign turned), low[:NAME] (the profile NAME, default PboX, times 0.99), pow (round: the error of x^3 raised by 50u).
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
    prof = np.concatenate([d["prof"] for d in ds])
    if MUT and MUT.startswith("low"):
        prof[:, NAMES.index(MUT.partition(":")[2] or "PboX")] *= 0.99
    return prof, np.array(ds[0]["xi"]), float(ds[0]["T"]) * (1 + 1e-15)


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
    """A partition 0 < x_0 < ... < x_n = 1 (balls, exact), its exact weights and powers, and for each cell the smallest set
    xi E, xi = k / 40, with xi >= its right end."""

    def __init__(self, x, sbar, xi):
        from flint import arb
        if not np.allclose(xi, np.arange(1, 41) / 40, rtol=0, atol=1e-15):
            fail("the sets are not k / 40")
        self.n = len(x)
        x0 = [arb(0)] + x[:-1]
        d = [a - b for a, b in zip(x, x0)]
        self.pw = [x, [a * a for a in x], [a * a * a for a in x]]
        self.w = [d, [di * (a + b) / 2 for di, a, b in zip(d, x, x0)], [di * (a * a + a * b + b * b) / 3 for di, a, b in zip(d, x, x0)]]
        self.sbar = arb(sbar)
        self.idx = []
        for v in x:
            k = min(max(int(np.ceil(float(v.upper()) * 40)), 1), 40)
            while k < 40 and not arb(k) / 40 >= v:
                k += 1
            while k > 1 and arb(k - 1) / 40 >= v:
                k -= 1
            self.idx.append(k - 1)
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
        out[nm] = BV([arb(float(row[i])) * up for i in cells.idx])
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


def partition(dl, how):
    """Exact right ends: the partition of the run (base), each cell in four (fine), every second cell (coarse)."""
    from flint import arb
    x = [arb(1) - arb(float(v)) for v in dl]
    if how == "base":
        return x
    if how == "coarse":
        return x[1::2] + x[-1:] if len(x) % 2 else x[1::2]
    x0 = [arb(0)] + x[:-1]
    return [a + (b - a) * k / 4 for a, b in zip(x0, x) for k in (1, 2, 3, 4)]


_W = {}


def _init(exist2, exb, mut=None):
    global MUT
    from flint import ctx
    MUT = mut
    ctx.prec = 200
    prof, xi, T = load_cert(exist2)
    dl, sbar = grid(T, prof.shape[0])
    _W.update(prof=prof, xi=xi, dl=dl, sbar=sbar)


def _values(args):
    part, how = args
    cells = Cells(partition(_W["dl"], how), _W["sbar"], _W["xi"])
    val, _ = run_part(_W["prof"][part], cells)
    return part, how, {k: float(v.upper()) for k, v in val.items()}, {k: repr(v.upper()) for k, v in val.items()}, cells.maxab, cells.mono


def cmd_balls(a):
    import multiprocessing as mp
    from flint import arb, ctx
    _init(a.exist2, a.exb, MUT)
    prof, xi, dl, sbar = _W["prof"], _W["xi"], _W["dl"], _W["sbar"]
    npart = prof.shape[0]
    parts = list(range(npart)) if a.parts == ["all"] else a.parts
    rows = list(csv.DictReader(open(os.path.join(a.exb, "bbar_split_u2.csv"))))
    fl = np.load(os.path.join(a.exb, "bbar_split_u2_prof.npz"))["fl"]
    print(f"{npart} parts, {len(dl)} cells, sbar {sbar:.15g}", flush=True)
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
    jobs = [(p, "base") for p in parts]
    if a.sandwich:
        jobs += [(p, h) for p in a.sandwich for h in ("fine", "coarse")]
    if a.procs > 1:
        with mp.get_context("spawn").Pool(a.procs, _init, (a.exist2, a.exb, MUT)) as pool:
            res = pool.map(_values, jobs, chunksize=1)
    else:
        res = [_values(j) for j in jobs]
    base = {p: v for p, h, v, r, ab, mo in res if h == "base"}
    out = []
    gaps = []
    for part, how, val, rep, ab, mono in res:
        if how != "base":
            lo_hi = base[part]["nq"], base[part]["nw"]
            b_ = max(val["nq"], val["nw"])
            b0 = max(lo_hi)
            print(f"part {part:3d}: {how:6s} partition b {b_:.6e} (base {b0:.6e}, {b_ / b0 - 1:+.3e})")
            ok = b_ <= b0 * (1 + 1e-12) if how == "fine" else b_ >= b0 * (1 - 1e-12)
            if not ok or not b_ > tmax:
                bad.append(f"part {part}: the {how} partition gives {b_:.6e} against {b0:.6e}")
            continue
        rec = rows[part]
        lk = {}
        for k in LINKS:
            cv = float(rec["cert_" + k])
            up = float(val[k])
            gap = cv / up - 1
            lk[k] = (up, cv, gap)
            gaps.append(gap)
            if not cv > up:
                bad.append(f"part {part} link {k}: recorded {cv:.10g} is not above the exact value {up:.10g}")
            if not abs(gap - 1e-9) < 5e-11:
                bad.append(f"part {part} link {k}: recorded / exact - 1 = {gap:.3e}, expected 1e-9 up to the rounding of the run")
        b = max(val["nq"], val["nw"])
        bfile = max(float(rec["cert_nq"]), float(rec["cert_nw"]))
        tw = [t[2] for t in true if t[1] == "nq" and abs(t[0] - (part // 4 + 0.5) / 140) < 1e-3]
        if len(parts) <= 12:
            print(f"part {part:3d}: b exact {b:.6e}, recorded {bfile:.6e}, gap of links {min(v[2] for v in lk.values()):.3e} to "
                  f"{max(v[2] for v in lk.values()):.3e}, true N_q at the window {max(tw) if tw else float('nan'):.1f}, "
                  f"ab {ab:.3f}, monotone {mono}")
        if not mono:
            bad.append(f"part {part}: a link is not monotone in x")
        if not b > tmax:
            bad.append(f"part {part}: b is below the true norm")
        out.append((part, lk, b, bfile))
    bs = [o[2] for o in out]
    g = np.array(gaps)
    print(f"{len(out)} parts x {len(LINKS)} links: recorded / exact - 1 from {g.min():.4e} to {g.max():.4e}; "
          f"largest exact b {max(bs):.6e} (part {out[int(np.argmax(bs))][0]}), recorded {max(o[3] for o in out):.6e}")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["part", "link", "exact_upper", "recorded", "recorded_over_exact_minus_1"])
            for part, lk, b, bf in out:
                for k, (E, cv, gap) in lk.items():
                    w.writerow([part, k, repr(E), repr(cv), f"{gap:.6e}"])
    if bad:
        fail("; ".join(bad[:8]) + (f" (and {len(bad) - 8} more)" if len(bad) > 8 else ""))
    print("PASS balls")


def ulps(approx, exact):
    """|approx - exact| / exact in units of u = 2^-53, the largest over the arrays (exact a list of balls)."""
    from flint import arb
    return max(float(((arb(float(a)) - e) / e).abs_upper()) for a, e in zip(approx, exact)) / 2.0 ** -53


def cmd_round(a):
    import re
    from flint import ctx
    ctx.prec = 200
    U = 2.0 ** -53
    bad = []
    rng = np.random.default_rng(5)
    v = rng.random(5000) + 0.5
    cs = np.cumsum(v)
    s, ref = 0.0, []
    for x in v:
        s += float(x)
        ref.append(s)
    cp = np.cumprod(1 + v * 1e-3)
    s, refp = 1.0, []
    for x in 1 + v * 1e-3:
        s *= float(x)
        refp.append(s)
    seq = np.array_equal(cs, np.array(ref)) and np.array_equal(cp, np.array(refp))
    print(f"np.cumsum and np.cumprod on 5000 terms equal a left-to-right loop bit for bit: {seq}")
    if not seq:
        bad.append("cumsum or cumprod is not sequential")
    prof, xi, T = load_cert(a.exist2)
    dl, sbar = grid(T, prof.shape[0])
    x = 1 - dl
    d = np.empty_like(dl)
    d[1:] = dl[:-1] - dl[1:]
    d[0] = x[0]
    x0 = np.r_[0.0, x[:-1]]
    xe = partition(dl, "base")
    xe0 = [__import__("flint").arb(0)] + xe[:-1]
    dex = [p - q for p, q in zip(xe, xe0)]
    w = [d, d * (x + x0) / 2, d * (x * x + x * x0 + x0 * x0) / 3]
    wex = [dex, [di * (p + q) / 2 for di, p, q in zip(dex, xe, xe0)], [di * (p * p + p * q + q * q) / 3 for di, p, q in zip(dex, xe, xe0)]]
    pw = [x, x * x, x ** 3]
    pex = [xe, [p * p for p in xe], [p * p * p for p in xe]]
    we = [ulps(wk, ek) for wk, ek in zip(w, wex)]
    pe = [ulps(pk, ek) for pk, ek in zip(pw, pex)]
    print(f"{len(dl)} cells of the run: weights k = 0, 1, 2 differ from exact by {we[0]:.1f}u {we[1]:.1f}u {we[2]:.1f}u (assumed 2u 5u 12u); "
          f"powers x, x^2, x^3 by {pe[0]:.1f}u {pe[1]:.1f}u {pe[2]:.1f}u (assumed 2u 4u 6u)")
    for got, lim, nm in list(zip(we, (2, 5, 12), ("w0", "w1", "w2"))) + list(zip(pe, (2, 4, 6), ("x", "x^2", "x^3"))):
        if MUT == "pow" and nm == "x^3":
            got = got + 50
        if not got <= lim:
            bad.append(f"{nm} error {got:.1f}u above the assumed {lim}u")
    r = rng.random(200000) * 0.999 + 1e-4
    from flint import arb
    e2 = ulps(r * r, [arb(float(z)) ** 2 for z in r[:20000]]) if False else max(float(((arb(float(z * z)) - arb(float(z)) ** 2) / arb(float(z)) ** 2).abs_upper()) for z in r[:50000]) / U
    e3 = max(float(((arb(float(z ** 3)) - arb(float(z)) ** 3) / arb(float(z)) ** 3).abs_upper()) for z in r[:50000]) / U
    print(f"x*x and x**3 on 50000 random x in (0, 1): relative error at most {e2:.2f}u and {e3:.2f}u (a correctly rounded square is 1u; "
          "x**3 is not a single operation)")
    if not (e2 <= 1.0 and e3 <= 2.0):
        bad.append("numpy's x*x or x**3 is less accurate than assumed")
    cfg = __import__("numpy").__config__.CONFIG
    print("numpy", np.__version__, "SIMD baseline", cfg["SIMD Extensions"]["baseline"], "found", cfg["SIMD Extensions"]["found"],
          "not found", cfg["SIMD Extensions"]["not found"])
    flags = set(re.findall(r"avx512\w*", open("/proc/cpuinfo").read())) if os.path.exists("/proc/cpuinfo") else None
    print("CPU avx512 flags:", sorted(flags) if flags is not None else "not readable here")
    here = os.path.dirname(os.path.abspath(__file__))
    for fn in ("cone_tail.py", "exb_split.py", "exgaps_round.py", "exb_round.py"):
        txt = open(os.path.join(here, fn)).read()
        hits = sorted(set(re.findall(r"multidouble|hpkernel|dd_op|dd_add|double.double|fma|mul_add|longdouble|float128", txt, flags=re.I)))
        print(f"{fn}: tokens of a double-double or fused product: {hits if hits else 'none'}")
    if bad:
        fail("; ".join(bad))
    print("PASS round")


def cmd_sens(a):
    """exgaps_round.py (the tracked-error argument of section 9) with this file's chain in place of cone_tail.terms and the assumed
    errors of the cell weights and powers times --factor."""
    import cone_tail as ct
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "exgaps_round.py")

    def terms_mine(c, q, W, A, V, I, sg):
        r = chain(c, q, W, A, V, I, sg)
        return r["nq"], r["nw"]

    ct.terms = terms_mine
    src = open(path).read()
    f = a.factor
    for old in ("W_ERR = [2 * U, 5 * U, 12 * U]", "P_ERR = [2 * U, 4 * U, 6 * U]"):
        if old not in src:
            fail("exgaps_round.py no longer has the assumed errors in the form this command patches")
    src = src.replace("W_ERR = [2 * U, 5 * U, 12 * U]", f"W_ERR = [{f} * 2 * U, {f} * 5 * U, {f} * 12 * U]")
    src = src.replace("P_ERR = [2 * U, 4 * U, 6 * U]", f"P_ERR = [{f} * 2 * U, {f} * 4 * U, {f} * 6 * U]")
    sys.argv = [path] + (["--mutate=" + a.mutate] if a.mutate else [])
    exec(compile(src, path, "exec"), {"__name__": "__main__", "__file__": path})


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("orbit", nargs="?")
    ap.add_argument("--exist2")
    ap.add_argument("--exb")
    ap.add_argument("--parts", type=lambda s: ["all"] if s == "all" else [int(v) for v in s.split(",")], default=list(PARTS))
    ap.add_argument("--sandwich", type=lambda s: [int(v) for v in s.split(",")], default=[])
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--factor", type=int, default=1)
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
    elif a.cmd == "sens":
        cmd_sens(a)
    elif a.cmd == "round":
        cmd_round(a)
    else:
        fail("unknown command")


if __name__ == "__main__":
    main()
