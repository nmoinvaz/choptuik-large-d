#!/usr/bin/env python3
"""Route 3 of #361 on an interval of omega: the steps of notes/P6_route3.md 10.16 to 10.20 with omega a ball (proof/route3_interval.md).

Imports route3_super (the steps), route3_cut_group (Lemma E and the cut group), route3_rest (Crude's constants), route3_const_interval (Lemma U on a ball).  None of
them is edited.  Where one of them fixes omega = 2 pi/1.64389375 in its own code (route3_rest.Consts, route3_super.FM, MajC through load_table, tk_facts, level_closed),
this file replaces the class or the function from outside, by a subclass or a copy that takes the ball.

THE TEMPLATE IS A SET OF NUMBERS, NOT A FUNCTION OF omega.  On a piece wb = [w_lo, w_hi] of omega the template T_m(l) = C q^((m - N0)/2) (N0/m)^2 u~ k0^l m^(2l) / l! uses
  k0 = mu w_hi^2 / 4 (a point, rounded down; w_hi the piece's upper end), C = the upper end of the exact table's X_99(0) over the piece (times q^(-N0/2)), u~ = 1.02, q, mu, rho, c as in 10.19.
Every X computed from omega-balls is then compared with a fixed T.  The margin D'_l = u_l [(1 - mu_eff) w^2/4 + (l + 1/2)^2/nu^2]/(l + 1), mu_eff = 4 k0/w_lo^2, is evaluated on the ball and its lower
end is used: that is the true margin w_lo^2/4 - k0 + (l + 1/2)^2/nu^2.  A bound on a piece holds for every omega in it because every operation is a ball operation on non-negative recursions
(Lemma M: beta is monotone in the X it takes) or an enclosure of a closed form.  At r = 0 (a point) every step reproduces the stored numbers.

MODES (python3 route3_super_interval.py MODE ...; run under nice -n 10; each exits 0 when the check passes, 1 when a gate fails)
  --piece LO HI WORK TAG [--steps abcdefuh] [--n1 551] [--ngrid 10] [--k0s S] [--base_crude C.pkl]
        one piece omega = w0 (1 + s), s in [LO, HI] (decimal strings).  Steps: a Crude's table to 351 on the piece, u Lemma U's closing at the piece's r (K = 4.2, the reviewed
        route3_const_interval), b the exact table (N0 = 99, l < 2910), c the direct range nu <= N1, d the level gate, e Lemma Z for 553 <= nu (the family on the grid up to 1435, l < L0)
        and the kernel bound past it (10.20), f Lemma E, the facts and (F) of the cut group, h H1 at the template level (level_closed redone).  Each finished step is kept in
        WORK/TAG.<parameters>.step_X.json (the parameters it depends on: w the piece, k --k0s, n --n1, g --ngrid) and reused on a rerun, the logs of c and e as well (delete
        them to recompute); files of the old name WORK/TAG.step_X.json are still read.  --k0s S takes kappa0 from omega = w0 (1 + S).
        Writes WORK/TAG.json.  A control run (--mutate=...) writes its logs and json with the mutation's name as a suffix.
  --collect OUT.csv TAG.json ...      one row per piece or point run (data/route3_interval.csv: python3 route3_super_interval.py --collect data/route3_interval.csv r0.json P1.json
                                      P2.json Q2b.json Q2c.json Q2a.json P3.json P4.json P5.json P6.json fd-1e-3.json fd3e-4.json fd1e-3.json; the pieces took 50 min each on 4 shared cores)
  --cover CSV REL [TARGET]            the pieces of the CSV with ok = 1 (and that target) cover [-REL, REL] with no gap: exit 1 on a gap
  --check_encl [REL]                  small run (N0 = 31, l < 403): the ball's table and kernels bound the point runs at both endpoints and the middle from above
  --fd_table OUT.csv BASE.json FD.json ...   finite differences in ln omega from point runs (--piece d d ...): a reading, not a bound
  --gate_room [LO HI]                 the least gate for which (F) of the cut group still closes at the piece's kappa0
Controls (exit 1): --cover ... --mutate=iv_drop (a piece dropped), --check_encl --mutate=iv_mid (omega's ball replaced by its midpoint in the table and kernels while the constants
keep the ball: the table is below the endpoint's), --piece ... --steps e --mutate=iv_q (q = 0.4: Lemma Z fails), --mutate=tk_kern (kSL x (1 + 1e-6): the kernel gate fails).
Needs no 80-bit np.longdouble (arb and float64 only), so it also runs on ARM Macs.
"""
import contextlib
import io
import json
import math
import os
import pickle
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np                                          # noqa: E402,F401
from flint import arb, arb_poly, ctx                        # noqa: E402

import route3_cut_group as RCG                              # noqa: E402
import route3_rest as RR                                    # noqa: E402
import route3_super as R3                                   # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
DEN = "1.64389375"
ST = {}                                                    # the current piece: wb (omega ball), k0 (point)


def w0():
    ctx.prec = 200
    return 2 * arb.pi() / arb(DEN)


def wball(lo, hi):
    """omega = w0 (1 + s), s in [lo, hi] (decimal strings or floats, exact binary or decimal numbers)"""
    ctx.prec = 200
    a = w0() * (1 + arb(lo))
    b = w0() * (1 + arb(hi))
    return a.union(b) if lo != hi else a


def fixed_k0(wb, mu="9/10"):
    """kappa0 = mu w_hi^2/4 as a point (rounded down), w_hi the upper end of the piece.  The template then rises with the piece's omega as fast as Crude's level does (the
    gate G of 10.19.3 falls with omega if kappa0 is held at the lower end: d log10 G / d s about -2 x 10^2, against a room of 2.6e-4), and the margin is evaluated at w_lo
    with mu_eff = 4 kappa0 / w_lo^2 (ParB), so it is the true margin w_lo^2/4 - kappa0"""
    m = R3.parse_q(mu)
    return arb((m * wb.upper() * wb.upper() / 4).lower())


# ------------------------------------------------------------------------------------------------------------------------ the replacements
_FM, _Par, _Consts, _load_table = R3.FM, R3.Par, RR.Consts, R3.load_table


class ConstsB(_Consts):
    """route3_rest.Consts with omega the current ball (its constants are arb balls: the upper ends bound every omega of the ball)"""

    def __init__(self, N=20100):
        ctx.prec = 128
        self.w = ST["wb"]
        w2 = self.w * self.w / 4
        self.r = [((arb(m) + arb(1) / 2) ** 2 + w2).sqrt() * ((arb(m) + 1) ** 2 + w2).sqrt() / (m + 1) for m in range(N + 2)]
        self.t = [arb(1)]
        for m in range(N + 1):
            self.t.append(self.t[-1] * self.r[m])
        self.t1 = self.t[1]
        self.tau = 2 + self.t1
        self.r1 = self.r[1]


class FMB(_FM):
    """route3_super.FM with the ball's omega; the lapses and S-hat are built from it by the parent's methods (they read self.w)"""

    def __init__(self, L0):
        ctx.prec = 200
        self.L0, self.N = L0, L0 + 3
        self.w = arb(ST["wb"].mid()) if MUT == "iv_mid" else ST["wb"]       # iv_mid: the ball replaced by its midpoint, the constants keep the ball
        t = [arb(1)]
        for l in range(self.N):
            t.append(t[-1] * self.amod(1, l))
        self.t = t
        self.X, self.Sh, self.gh, self.eh = {}, {}, {}, {}
        self.X[1] = arb_poly(t[:self.N])
        self.Sh[1] = arb_poly([((2 * l + 1) ** 2 + self.w * self.w).sqrt() * t[l] for l in range(self.N)])
        self.shell = {}


class ParB(_Par):
    """route3_super.Par with kappa0 a point (mu w_hi^2/4 on the piece, rounded down) and mu replaced by mu_eff = 4 kappa0 / w_lo^2: the template is a set of numbers"""

    def __init__(self, M, *a, **kw):
        super().__init__(M, *a, **kw)
        self.k0 = ST["k0"]
        wlo = ST["wb"].lower()
        self.mu = arb((4 * self.k0 / (wlo * wlo)).upper())    # D' = u [(1 - mu) w^2/4 + ...] is then at least u [w_lo^2/4 - kappa0 + ...] on the ball
        L = len(self.u) - 1
        self.u = [self.ut]
        for l in range(L):
            self.u.append(self.u[-1] * self.k0 / (l + 1))


def load_table_B(path, N0=None):
    """route3_super.load_table with omega the ball (the file's balls were made for the same piece)"""
    ctx.prec = 200
    d = pickle.load(open(path, "rb"))
    M = R3.MajC(d["Lmax"])
    M.w = arb(ST["wb"].mid()) if MUT == "iv_mid" else ST["wb"]
    M.w2 = (M.w / 2) ** 2
    t = [arb(1)]
    for l in range(M.N):
        t.append(t[-1] * M.amod(1, l))
    M.t = t
    for r, v in d["X"].items():
        if N0 is None or r <= N0:
            M.X[r] = [R3.t2a(x) for x in v]
    M.N0 = max(d["X"])
    return M


def use(wb, k0=None):
    """make the route3_* modules work on the ball wb; kappa0 from the piece's own upper end unless K0S (--k0s S) names another omega = w0 (1 + S) to take it from"""
    ST["wb"] = wb
    ST["k0"] = (fixed_k0(wball(K0S, K0S) if K0S is not None else wb)) if k0 is None else k0
    RR.Consts = ConstsB
    R3.FM, R3.Par, R3.load_table = FMB, ParB, load_table_B
    R3.tk_envelope = tk_envelope_B
    R3.tk_gate_kernels = tk_gate_kernels_B


@contextlib.contextmanager
def literal_omega():
    """for a function of route3_super that writes omega = 2 pi/1.64389375 in its own body (tk_facts): arb("1.64389375") is the ball w0 2 pi / wb"""
    real = R3.arb

    class P:
        def __call__(self, *a, **k):
            if a == (DEN,):
                return 2 * real.pi() / ST["wb"]
            return real(*a, **k)

        def __getattr__(self, n):
            return getattr(real, n)

        def __instancecheck__(self, o):
            return isinstance(o, real)
    R3.arb = P()
    try:
        yield
    finally:
        R3.arb = real


# route3_super.tk_envelope with one change: Y_r, the level of the exact table at l = Lmax, is Crude's number Q + C2/(Lmax - 1), not the quotient X_r(Lmax)/t_Lmax of two wide
# omega balls (the original asserts that quotient is at most Crude's value, which a ball cannot decide).  Everything else is the original, line for line.
def tk_envelope_B(d, crude_path, table_path, N=500, scale=None, quiet=False):
    """The envelope constants of H, Sb, E, G, R, Sa, Gb, GbSa, kSL, (G*H), (Gb*H + G) and bS (index-shifted ones as sequences in their own index), in the order of the
    dependence; returns (TK, dict of constants).  Every constant is an upper endpoint of an arb ball."""
    if MUT == "tk_env_small":
        scale = {"kSL": arb("0.1")}
    if MUT == "tk_h_small":
        scale = {"H": arb("0.1")}
    T = R3.TK(d, N=N, scale=scale)
    N, I0, L = T.N, T.I0, T.L
    K, t = T.K, T.t
    # H beyond the table: Crude's pointwise bound at l = 2910 is the sup for l >= 2910 (it falls like Q + C2/(l - 1) from j0 = 2 nu on)
    M = R3.load_table(table_path, d["N0"])
    Cd = R3.load_crude(crude_path)
    eps = R3.t2a(d["eps"])
    Lmax = M.L0
    HY = arb(0)
    Ys = {}
    for r in range(1, d["N0"] + 1, 2):
        # X_r(Lmax) = Y_r t_Lmax by construction (FM.step), Y_r = Crude's level at Lmax: the number itself, not the ball quotient X / t of a wide omega ball
        Yr = arb(1) if r == 1 else (Cd[r]["Q"] + Cd[r]["C2"] / (Lmax - 1)).upper()
        assert r == 1 or Cd[r]["j0"] <= Lmax
        Ys[r] = Yr
        HY += eps ** r * Yr
    HY = HY.upper()
    T.HY = HY
    worst, lstar = arb(0), 0
    for r, Yr in Ys.items():
        for l in range(Lmax, 0, -1):
            v = (M.X[r][l] / (M.t[l] * Yr)).upper()
            if v > 1 + arb("1e-12"):
                lstar = max(lstar, l + 1)
                break
        vs = [(M.X[r][l] / (M.t[l] * Yr)).upper() for l in range(N, Lmax + 1)]
        mx = max(vs)
        if mx > worst:
            worst, T.envY_at = mx, (r, N + vs.index(mx))
    T.envY = worst
    T.lstar = lstar
    Hh = T.put("H", K["H"], L - 1, HY / (Lmax + 1))
    Sbh = T.put("Sb", K["Sb"], L - 1, 2.13 * HY)
    Eh = T.put("E", K["E"], I0 + 1, arb(1) / 4 * T.conv_bound(Hh, K["H"], Hh, K["H"]))
    d_g = arb(1) / (2 * (I0 + 1))
    Gh = T.put("G", K["G"], I0 + 1, T.rec_bound(d_g, Eh, Eh, K["E"], None, K["G"]))
    Rh = T.put("R", K["R"], I0 + 1, T.rec_bound(arb(1), arb(0), Gh, K["G"], None, K["R"]))
    Sah = T.put("Sa", K["Sa"], I0 + 1, T.conv_bound(Rh, K["R"], Sbh, K["Sb"]))
    Ebh = Hh / 2
    GEb = T.conv_bound(Gh, K["G"], Ebh, K["Eb"])                       # (G * Eb) in the source of Gb
    Gbh = T.put("Gb", K["Gb"], I0 + 1, T.rec_bound(d_g, Ebh + GEb, Eh, K["E"], None, K["Gb"]))
    GbSah = T.put("GbSa", K["GbSa"], I0 + 1, T.conv_bound(Gbh, K["Gb"], Sah, K["Sa"]))
    kSLh = T.put("kSL", K["kSL"], I0 + 1, T.conv_bound(Rh, K["R"], GbSah, K["GbSa"]))
    bSh = T.put("bS", K["bS"], I0 + 1, T.conv_bound(Gh, K["G"], Sah, K["Sa"]))
    # index-shifted: kH_j = (Gb H)_{j+1} + G_{j+1}, bH_j = (G H)_{j+1}: as sequences in i = j + 1
    kHs = [arb(0)] + K["kH"]
    GH1 = [arb(0)] + K["bH"]
    kHh = T.put("kHs", kHs, I0 + 1, T.conv_bound(Gbh, K["Gb"], Hh, K["H"]) + Gh)
    bHh = T.put("bHs", GH1, I0 + 1, T.conv_bound(Gh, K["G"], Hh, K["H"]))
    if not quiet:
        for k, v in T.h.items():
            print(f"  {k:5s} env {float(v[0].mid()):.4e}   table max {float(v[1].mid()):.4e}   closed {float(v[2].mid()):.4e}", flush=True)
        print(f"  kC = {float(T.kC.mid()):.3e} (log10 {float(T.kC.log().mid()) / math.log(10):.1f}); contractions d (Lam1 + Ph kC) of the recursions G, R, Gb: " + ", ".join(f"{float(x.mid()):.3g}" for x in T.contr), flush=True)
    return T


def tk_gate_kernels_B(T, Z, nu=553, J=60):
    """route3_super.tk_gate_kernels on a ball.  It takes the midpoint of the quotient (kernel / lz_eval) of two wide balls, which arb does not keep at the quotient of the
    midpoints once the radii are 1e-2 or more (its a part gave 6.9e-2 on a ball of relative radius 3e-4, with midpoints equal to 12 digits).  The two evaluations are the same
    expression by two routes, so they are compared where a comparison means something: the midpoints, relative difference <= 1e-40, and, where the radius is above 1e-40 of the value, the radii, relative difference <= 1e-6.
    --mutate=tk_kern scales kSL by 1 + 1e-6 (fails the midpoints)."""
    M = Z.M
    M.L0 = J
    unit = [arb(1)] + [arb(0)] * (J + 3)
    ba = R3.lz_eval(M, unit, nu, Z.par.eps, arb(0), 99)
    bb = R3.lz_eval(M, unit, nu, Z.par.eps, arb(1), 99)
    K, w = T.K, Z.w
    wm = wr = 0.0
    for j in range(J):
        c = (2 * j + 2 + nu * w) / (4 * (j + 1))
        a = c * K["bS"][j] + K["bH"][j]
        ksl = K["kSL"][j] * (1 + arb("1e-6") if R3.MUT == "tk_kern" else 1)
        b = c * (ksl + ((1 + nu * w) * K["R"][j] if j >= 1 else arb(0))) + K["kH"][j]
        for x, y in ((a, ba[j].a), (b, bb[j].b)):
            wm = max(wm, abs(float(x.mid() / y.mid() - 1)))
            if y.rad() > 1e-40 * abs(y.mid()):                 # at a point (radius 1e-57) the radii are rounding noise: only wide radii are compared
                wr = max(wr, abs(float(x.rad() / y.rad() - 1)))
    print(f"  kernels against lz_eval at nu = {nu}, j < {J} (midpoints, radii): {wm:.2e}, {wr:.2e}")
    return wm < 1e-40 and wr < 1e-6


def quiet(f, *a, **k):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = f(*a, **k)
    return r, buf.getvalue()


def f_(v, d=6):
    return float(v.upper().mid().str(d, radius=False)) if hasattr(v, "upper") else float(v)


# ------------------------------------------------------------------------------------------------------------------------ the steps
def step_a(work, tag):
    """Crude's table to 351 on the piece, against the stored (omega0) table, and Lemma U's closing at the piece's r (K = 4.2)"""
    out = nm(work, tag, "crude.pkl", "w")
    if MUT or not os.path.exists(out):                       # a finished table of this piece is reused (the file is written last)
        quiet(R3.crude_cache, 351, out)
    d = R3.load_crude(out)
    base = R3.load_crude(BASE["crude"]) if BASE.get("crude") else None

    def sup(c, nu):
        P = c[nu]
        return max([x.upper() for x in P["Xl"]] + [(P["Q"] + P["C2"] / (P["j0"] - 1)).upper()], key=lambda v: float(v.mid()))

    ratio = {nu: f_(sup(d, nu) / sup(base, nu), 8) for nu in (3, 11, 51, 101, 151, 201, 251, 301, 351)} if base else {}
    worst = max(f_(sup(d, nu) / R3.u_bound(nu)) for nu in range(3, 352, 2))
    # ok: the table is built.  crude_over_lemmaU_max (this majorant over x_h K^nu/nu^2, x_h = 0.27018) is information: at r = 0 it is 0.999964 because 0.27018 is this base's own
    # maximum; on an interval it passes 1, and Lemma U's x_h comes from step u (the reviewed base, mine constants, x_h <= 0.27018), which bounds the true sup, not this majorant
    return dict(ok=True, crude=out, ratio_to_base=ratio, crude_over_lemmaU_max=worst)


BASE = {}
K0S = None
PAR = {}                                                    # the piece's parameters, set by run_piece: w (the piece), k (k0s), n (n1), g (ngrid)


def nm(work, tag, ext, *deps):
    """the file TAG.<parameters it depends on>.ext, so that two runs of one tag with other parameters keep their own files.  A file of the old name TAG.ext (made before
    the parameters were in the name, which did not record them) is read when the new name is not there; it is never written"""
    new = f"{work}/{tag}." + "".join(f"{d}{PAR[d]}." for d in deps if d in PAR) + ext
    old = f"{work}/{tag}.{ext}"
    if new != old and not os.path.exists(new) and os.path.exists(old):
        print(f"reading {old}, made before the parameters were in the file names", file=sys.stderr)
        return old
    return new


SFX = "." + MUT if MUT else ""                              # a control run writes its logs and json beside the real ones, never over them
QRAISED = "2/5"                                             # --mutate=iv_q: q raised from 0.035 until Lemma Z (B0 + B1 + B2 over D') fails


def step_u(rel):
    """Lemma U's closing step at K = 4.2 for the ball of relative radius rel (route3_const_interval, the reviewed program); x_h must stay below the XH = 0.27018 of u_bound"""
    import route3_const_interval as CI
    ok, y, C, base, wb = CI.close_at(rel, 4.2, split=1 if rel <= 1e-5 else (4 if rel <= 1e-4 else 8))
    xh = f_(y[0])
    return dict(ok=bool(ok and xh <= 0.27018), x_h=xh, v_h=f_(y[1]), e_h=f_(y[2]))


def step_b(work, tag, crude):
    out = nm(work, tag, "exf.pkl", "w")
    t0 = time.time()
    log = ""
    if MUT or not os.path.exists(out):
        _, log = quiet(R3.exact_fast, 99, 2910, crude, out)
    d = pickle.load(open(out, "rb"))
    X99 = R3.t2a(d["X"][99][0])
    wid = max(f_(R3.t2a(v[0]).rad() / R3.t2a(v[0]).mid() if R3.t2a(v[0]).mid() != 0 else arb(0), 4) for v in d["X"].values())
    sh = re.findall(r"level share ([0-9.e+-]+)", log)
    return dict(ok=True, exf=out, x99=str(X99.upper().str(12, radius=False)), x99_f=f_(X99), widest_rel_rad_X_nu_0=wid, level_share_last=sh[-1] if sh else "", secs=time.time() - t0)


def step_c(work, tag, crude, exf, n1):
    t0 = time.time()
    clog = nm(work, tag, f"direct{SFX}.log", "w", "k", "n")
    if os.path.exists(clog) and not MUT:                    # a finished direct run of this piece is reused (the log is written last)
        log = open(clog).read()
        ok = log.rstrip().endswith("closes")
        secs = float((re.findall(r"\[(\d+) s\]", log) or ["0"])[-1])
    else:
        ok, log = quiet(R3.level_run, 99, 1010, crude, n1, "9/10", "35/1000" if MUT != "iv_q" else QRAISED, "181/100", tab_in=exf)
        open(clog, "w").write(log)
        secs = time.time() - t0
    m = re.search(r"worst X_nu\(l\)/T_nu\(l\) over odd nu in \(99, (\d+)\]: ([0-9.e+-]+) \(nu = (\d+)\); smallest log10 \[level/bound\] ([0-9.+-]+)", log)
    r = dict(ok=bool(ok), secs=secs)
    if m:
        r.update(nu_last=int(m.group(1)), worst=float(m.group(2)), worst_nu=int(m.group(3)), level_log10=float(m.group(4)))
    return r


def gate_G(exf, crude, mu="9/10", q="35/1000", cl="181/100", mmax=6001):
    """step d: the level gate  min over odd m in [101, mmax] of log10 [T_m(L0(m)) / (t_L0 U_m)], U_m Crude (m <= 351) or Lemma U (above), as route3_cut_group.check_gate with
    the template of the piece (C from its exact table's X_99, k0 point) and t a ball (its upper end: t_L0 is the factor in the denominator)"""
    M = R3.load_table(exf, 99)
    par = R3.Par(M, mu_s=mu, q_s=q, rho_s="13/10", N0=99)
    Cd = R3.load_crude(crude)
    from math import ceil
    c = arb("1.81")
    L0max = int(ceil(1.81 * mmax))
    t = [arb(1)]
    for l in range(L0max + 3):
        t.append(t[-1] * M.amod(1, l))
    worst, arg = None, None
    for m in range(101, mmax + 1, 2):
        L0 = int(ceil(1.81 * m))
        if m <= 351:
            P = Cd[m]
            U = P["Q"] + P["C2"] / (max(L0, P["j0"]) - 1)
            for l in range(L0, P["j0"]):
                U = max(U, P["Xl"][l])
            U = U.upper()
        else:
            U = R3.u_bound(m).upper()
        lnT = par.C.log() + par.q.log() * m / 2 + 2 * (arb(99) / m).log() + par.ut.log() + L0 * par.k0.log() + 2 * L0 * arb(m).log() - arb(L0 + 1).lgamma()
        G = (lnT - t[L0].upper().log() - U.log()) / arb(10).log()
        g = G.lower()
        if worst is None or g < worst:
            worst, arg = g, m
    return float(worst.mid()), arg


def step_d(exf, crude):
    g, m = gate_G(exf, crude)
    need = 9.65
    return dict(ok=g >= need, gate_log10=g, gate_at_m=m, need=need)


def step_e(work, tag, exf, crude, ngrid=10):
    """Lemma Z for odd nu >= 553: the family on the grid nu_i = 553 1.1^i (l < L0(nu_(i+1))), then the kernels past it (10.20: tk_build, tk_all)"""
    t0 = time.time()
    r = {}
    flog = nm(work, tag, f"family{SFX}.log", "w", "k", "g")
    if os.path.exists(flog) and not MUT:                    # a finished family run of this piece is reused (the log is written last)
        log = open(flog).read()
        ok_f = "FAILS" not in log and "NOTCLOSED" not in log
    else:
        ok_f, log = quiet(R3.family, exf, 99, "9/10", "35/1000" if MUT != "iv_q" else QRAISED, "13/10", 1.81, 553, 1.1, ngrid)
        open(flog, "w").write(log)
    rows = [l for l in log.splitlines() if l.startswith("| ") and re.match(r"\| \d+ \|", l)]
    worst = 0.0
    for l in rows:
        c = [x.strip() for x in l.strip("|").split("|")]
        m = re.match(r"([0-9.e+-]+)", c[5])
        worst = max(worst, float(m.group(1)))
    r.update(family_ok=bool(ok_f), family_worst=worst, family_secs=time.time() - t0)
    kp = nm(work, tag, f"tk{SFX}.pkl", "w", "k")
    _, lg = quiet(R3.tk_build, exf, 99, 2890, kp, "13/10")
    with literal_omega():
        ok_t, lg = quiet(R3.tk_all, kp, crude, exf)
    open(nm(work, tag, f"tk{SFX}.log", "w", "k"), "w").write(lg)
    m = re.search(r"\(B0 \+ B1 \+ B2\)/D' <= ([0-9.e+-]+) for every odd nu >= 1437", lg)
    r.update(tk_ok=bool(ok_t), tk_total=float(m.group(1)) if m else None)
    r["ok"] = bool(ok_f and ok_t)
    return r


def facts_B(p):
    """route3_cut_group.check_facts on a ball: its third item compares t_(j+1)/t_j, a quotient of two wide balls, with j + 1, which a ball cannot decide (the correlation is
    lost); here r_j = |a^1_j| itself, a ball of its own, is compared with j + 1 for 8 <= j < 1499"""
    a = p.w * p.w / 4
    k = arb_poly([8, 1])
    pol = (k + 1) ** 2 * (k + arb(3) / 4) - a * (2 * k * k + 3 * k + arb(5) / 4) - a * a
    ok1 = all(bool(pol[i] > 0) for i in range(pol.degree() + 1))
    ok2 = bool(p.k0 > arb("1.81") ** 2)
    ok3 = all(bool((((arb(j) + arb(1) / 2) ** 2 + a) * ((arb(j) + 1) ** 2 + a)).sqrt() / (j + 1) <= j + 1) for j in range(8, 1499))
    print(f"facts: r_k <= k + 1 (polynomial) {ok1}; kappa0 = {p.k0.str(10, radius=False)} > c^2 {ok2}; r_j <= j + 1 on 8 <= j < 1499 {ok3}")
    return ok1 and ok2 and ok3


def step_h(nu0=551, nu1=3001):
    """H1 at the template level for every odd nu >= nu0 (route3_super.level_closed, which writes omega and kappa0 = mu w^2/4 itself, so it is redone here with the piece's omega ball and
    its fixed kappa0).  f(nu) = T_nu(L0)/(t_L0 U_nu) rises with nu if (2) the template over t rises in l up to L0(nu + 2): kappa0 (nu + 2)^2 >= |a^1_l| (l + 1) for L0(nu) <= l < L0(nu + 2),
    checked in arb for odd nu in [nu0, nu1] and above nu1 by (l + 1)^2 + w^2/4 >= |a^1_l|(l + 1), l + 1 <= c nu + 2 c + 1: (kappa0 - c^2) nu^2 >= 2 c (2 c + 1) nu + (2 c + 1)^2 + w^2/4 at nu1 + 2 and
    nu1 + 2 on (the quadratic's larger root is below nu1); (3) q h(nu0) >= K^2 (no omega).  f(nu0) >= 1 is the level of step c at nu = 551."""
    k0, w = ST["k0"], ST["wb"]
    c = arb("1.81")
    q = arb("0.035")
    bad = None
    for nu in range(nu0, nu1 + 1, 2):
        L0 = int(math.ceil(float((c * nu).mid())))
        L1 = int(math.ceil(float((c * (nu + 2)).mid())))
        for l in range(L0, L1):
            a1 = (((l + arb(1) / 2) ** 2 + w * w / 4) * ((l + 1) ** 2 + w * w / 4)).sqrt()
            if not (k0 * (nu + 2) ** 2 >= a1):
                bad = (nu, l)
                break
        if bad:
            break
    nuB = nu1 + 2
    b2 = 2 * c * (2 * c + 1)
    quad = (k0 - c * c) * nuB * nuB - b2 * nuB - (2 * c + 1) ** 2 - w.upper() * w.upper() / 4
    slope = 2 * (k0 - c * c) * nuB - b2                       # the quadratic is increasing from nuB on if its derivative there is positive
    hand = bool(quad > 0) and bool(slope > 0)
    h0 = (1 + arb(2) / nu0) ** (2 * c * nu0 - 2)
    gain = q * h0
    g3 = bool(gain >= arb("4.2") ** 2)
    return dict(ok=bool(bad is None and hand and g3), rise_ok=bad is None, hand_quad=f_(quad), gain=f_(gain), k0_minus_c2=f_(k0 - c * c, 6))


def step_f(exf, crude):
    """Lemma E, the facts (kappa0 > c^2, r_k <= k + 1) and the closed inequality of the cut group, with P the ball's omega and the fixed kappa0.  Lemma E and the closed
    inequality read kappa0 only (xi = c/sqrt(kappa0), q = sqrt(kappa0) nu); the facts read omega (the polynomial falls in omega: the ball's lower end is the value at w_hi)."""
    class P:
        pass
    p = P()
    p.w, p.k0 = ST["wb"], ST["k0"]
    RCG.STATE.clear()
    RCG.STATE["P"] = p
    ok = {}
    t0 = time.time()
    r, lg = quiet(facts_B, p)
    ok["facts"] = bool(r)
    r, lg2 = quiet(RCG.check_lemmaE)
    ok["lemmaE"] = bool(r)
    r, lg3 = quiet(RCG.check_closed)
    ok["closed"] = bool(r)
    m = re.findall(r"min margin ([0-9.-]+)", lg3)
    return dict(ok=all(ok.values()), parts=ok, xi=f_(arb("1.81") / p.k0.sqrt(), 8), kappa0=f_(p.k0, 10), closed_min_margin=min(float(x) for x in m) if m else None, secs=time.time() - t0)


# ------------------------------------------------------------------------------------------------------------------------ driver
def run_piece(lo, hi, work, tag, steps="abcdef", n1=551, ngrid=10):
    os.makedirs(work, exist_ok=True)
    wb = wball(lo, hi)
    use(wb)
    rel = max(abs(float(lo)), abs(float(hi)))
    out = dict(tag=tag, lo=str(lo), hi=str(hi), omega_lo=wb.lower().str(15, radius=False), omega_hi=wb.upper().str(15, radius=False), k0=str(ST["k0"].str(20, radius=False)), steps=steps, k0s=K0S,
               n1=n1, ngrid=ngrid)
    PAR.update(w=f"{lo}_{hi}", k=str(K0S or "w0"), n=str(n1), g=str(ngrid))
    t0 = time.time()
    crude = BASE.get("crude_own", nm(work, tag, "crude.pkl", "w"))
    exf = nm(work, tag, "exf.pkl", "w")
    res = {}
    DEPS = dict(a="w", u="w", b="w", c="wkn", d="wk", e="wkg", f="wk", h="wk")        # what each step's result depends on

    def run(step, f):
        fn = nm(work, tag, f"step_{step}.json", *DEPS[step])
        if os.path.exists(fn) and not MUT:
            res[step] = json.load(open(fn))
            return
        res[step] = f()
        if not MUT:
            json.dump(res[step], open(fn, "w"), indent=1)

    nonlocal_crude = [crude]
    if "a" in steps:
        run("a", lambda: step_a(work, tag))
        nonlocal_crude[0] = res["a"]["crude"]
    crude = nonlocal_crude[0]
    if "u" in steps:
        run("u", lambda: step_u(rel))
    if "b" in steps:
        run("b", lambda: step_b(work, tag, crude))
        exf = res["b"]["exf"]
    if "c" in steps:
        run("c", lambda: step_c(work, tag, crude, exf, n1))
    if "d" in steps:
        run("d", lambda: step_d(exf, crude))
    if "e" in steps:
        run("e", lambda: step_e(work, tag, exf, crude, ngrid=ngrid))
    if "f" in steps:
        run("f", lambda: step_f(exf, crude))
    if "h" in steps:
        run("h", lambda: step_h())
    out["res"] = res
    out["ok"] = all(v["ok"] for v in res.values())
    out["secs"] = time.time() - t0
    json.dump(out, open(f"{work}/{tag}{SFX}.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
    return out["ok"]


def read_pieces(path, target=None):
    import csv
    from fractions import Fraction
    with open(path, newline="") as f:
        return [(r["tag"], Fraction(r["lo"]), Fraction(r["hi"])) for r in csv.DictReader(f) if (target is None or r.get("target") == target) and r.get("ok", "1") == "1"]       # only pieces whose steps all closed count


def cover(path, rel, target=None):  # noqa: C901
    """the pieces of the CSV (columns tag, lo, hi: omega = w0 (1 + s), s in [lo, hi], exact decimals) cover [-rel, rel] with no gap; exit 1 otherwise"""
    from fractions import Fraction
    ps = sorted(read_pieces(path, target), key=lambda p: p[1])
    if MUT == "iv_drop" and ps:                              # control: one piece dropped (the middle one; the only one if there is one)
        ps = ps[:len(ps) // 2] + ps[len(ps) // 2 + 1:]
    r = Fraction(rel)
    if not ps:
        print("no pieces: NOT covered")
        return False
    ok = ps[0][1] <= -r
    top = ps[0][2] if ps else None
    for t, lo, hi in ps[1:]:
        if lo > top:
            print(f"gap in s between {float(top):.9g} and {float(lo):.9g} (before {t})")
            ok = False
        top = max(top, hi)
    ok = ok and top is not None and top >= r
    print(f"{len(ps)} pieces cover s in [{float(ps[0][1]):.9g}, {float(top):.9g}] against [{float(-r):.9g}, {float(r):.9g}]: {'covered' if ok else 'NOT covered'}")
    return ok


def check_encl(rel="1e-3", N0=31, Lmax=400):
    """the upper ends of the ball [-rel, rel]'s table and kernels are at least those of the point runs at the two endpoints and the midpoint (the point run has its own, lower, Crude level, so it need not lie above the ball's lower end); small sizes.  --mutate=iv_mid fails it"""
    import tempfile
    tmp = tempfile.mkdtemp()
    runs = {}
    for tag, lo, hi in (("ball", "-" + rel, rel), ("lo", "-" + rel, "-" + rel), ("hi", rel, rel), ("mid", "0", "0")):
        use(wball(lo, hi))
        cr = f"{tmp}/{tag}.crude.pkl"
        quiet(R3.crude_cache, 2 * N0 + 20, cr)
        ex = f"{tmp}/{tag}.exf.pkl"
        quiet(R3.exact_fast, N0, Lmax, cr, ex)
        kp = f"{tmp}/{tag}.tk.pkl"
        quiet(R3.tk_build, ex, N0, Lmax - 100, kp, "13/10")
        runs[tag] = (pickle.load(open(ex, "rb")), pickle.load(open(kp, "rb")))
    ok, bad, n = True, [], 0
    for tag in ("lo", "hi", "mid"):
        for nu, v in runs["ball"][0]["X"].items():
            for l, (a, b) in enumerate(zip(v, runs[tag][0]["X"][nu])):
                n += 1
                if not R3.t2a(b).mid() <= R3.t2a(a).upper():
                    ok = False
                    bad.append((tag, "X", nu, l))
        for k in R3.KSEQ:
            for l, (a, b) in enumerate(zip(runs["ball"][1][k], runs[tag][1][k])):
                if a is None:
                    continue
                n += 1
                if not R3.t2a(b).mid() <= R3.t2a(a).upper():
                    ok = False
                    bad.append((tag, k, l))
    print(f"the ball's table (odd nu <= {N0}, l < {Lmax + 3}) and kernels are at least the point runs at s = -{rel}, 0, {rel}: {n} entries, {len(bad)} misses {bad[:4]}: {'ok' if ok else 'FAILS'}")
    return ok


def gate_room(lo="-7.8e-4", hi="7.8e-4"):
    """the smallest gate G (decades) for which route3_cut_group's closed inequality (F) still has a positive margin at the piece's kappa0: (F) carries the gate as the factor
    10^(-G k) for k cut tails, so its margin is linear in G; found by bisection on check_closed (12 s each).  A reading of the code: that the proof of lemmaZ_cut_group.md
    uses the gate only through this factor (its (L1)) is read from the note, not checked here"""
    use(wball(lo, hi))

    class P:
        pass
    p = P()
    p.w, p.k0 = ST["wb"], ST["k0"]
    RCG.STATE.clear()
    RCG.STATE["P"] = p
    a, b = 0.0, 9.65
    for _ in range(9):
        g = (a + b) / 2
        RCG.EPS0 = -g * math.log(10)
        r, lg = quiet(RCG.check_closed)
        a, b = (a, g) if r else (g, b)
    print(f"gate_room: (F) closes for every gate G >= {b:.3f} decades (and fails at {a:.3f}), kappa0 = {ST['k0'].str(10, radius=False)}; the note's gate is 9.65")
    return True


TARGETS = {"r0": "base", "P1": "r1", "P2": "r2", "Q2a": "scout", "Q2b": "r2split", "Q2c": "r2split", "P3": "scout", "P4": "scout", "P5": "scout", "P6": "scout"}


def collect(out, files):
    import csv
    rows = []
    for fn in files:
        d = json.load(open(fn))
        r = d["res"]
        tgt = "fd" if d["tag"].startswith("fd") else TARGETS.get(d["tag"], "")
        row = dict(tag=d["tag"], target=tgt, lo=d["lo"], hi=d["hi"], omega_lo=d["omega_lo"], omega_hi=d["omega_hi"], ok="" if tgt == "fd" else int(d["ok"]), k0=d.get("k0", ""), k0s=d.get("k0s") or "", secs="%.0f" % d["secs"])
        for step, flat in (("a", ("crude_over_lemmaU_max",)), ("u", ("x_h",)), ("b", ("x99_f", "widest_rel_rad_X_nu_0")), ("c", ("worst", "worst_nu", "level_log10")),
                           ("d", ("gate_log10", "gate_at_m")), ("e", ("family_worst", "tk_total")), ("f", ("closed_min_margin", "xi")), ("h", ("gain", "k0_minus_c2"))):
            for k in flat:
                row[f"{step}_{k}"] = r.get(step, {}).get(k, "")
        for step in "abcdefuh":
            row[f"{step}_ok"] = "" if step not in r else int(r[step]["ok"])
        if "a" in r:
            for nu, v in r["a"].get("ratio_to_base", {}).items():
                row[f"a_ratio_{nu}"] = v
        rows.append(row)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {out}")
    return all(r["ok"] in ("", 1) for r in rows if r["target"] in ("base", "r1", "r2", "r2split"))


def fd_table(out, base_json, files):
    """finite differences in ln omega of the closing quantities from point runs (--piece d d ...): d ln Q / d ln omega = ln(Q(+)/Q(-)) / ln((1 + d+)/(1 + d-)), a reading
    at the omega of the runs, not a bound.  The base json is the run at s = 0; the pairs are the runs of opposite sign; the third column is the one-sided slope from s = 0."""
    import csv
    base = json.load(open(base_json))
    runs = sorted((json.load(open(f)) for f in files), key=lambda d: float(d["lo"]))
    rows = []

    def get(d, path):
        v = d["res"]
        for p in path:
            v = v.get(p) if isinstance(v, dict) else None
            if v is None:
                return None
        return v
    quantities = {"x99 = X_99(0)": ("b", "x99_f"), "direct worst X/T": ("c", "worst"), "gate log10": ("d", "gate_log10"), "Lemma Z worst (B0+B1+B2)/D' at nu = 553 grid point": ("e", "family_worst"),
                  "kernel bound (B0+B1+B2)/D' for nu >= 1437": ("e", "tk_total"), "Crude sup at 101 / base": ("a", "ratio_to_base", "101"), "Crude sup at 351 / base": ("a", "ratio_to_base", "351")}
    for name, path in quantities.items():
        b = get(base, path)
        for d in runs:
            v = get(d, path)
            s = float(d["lo"])
            if v is None or b is None or s == 0:
                continue
            is_ratio = path[0] == "a"
            if is_ratio:
                slope = math.log(v) / math.log(1 + s)
            elif "log10" in name:
                slope = (v - b) * math.log(10) / math.log(1 + s)          # d ln G / d ln omega with G = 10^gate is a log: report the drop of log10 per ln omega
            else:
                slope = math.log(v / b) / math.log(1 + s)
            rows.append(dict(quantity=name, s=s, value=v, base=b, slope_dlnQ_dlnomega=slope))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["quantity", "s", "value", "base", "slope_dlnQ_dlnomega"])
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['quantity']:55s} s = {r['s']:+.0e}  value {r['value']:.8g}  base {r['base']:.8g}  slope {r['slope_dlnQ_dlnomega']:+.4g}")
    return True


def main(argv):
    args = [a for a in argv if not a.startswith("--mutate=")]
    kw = {}
    for k in ("--steps", "--n1", "--base_crude", "--ngrid", "--k0s"):
        if k in args:
            i = args.index(k)
            kw[k] = args[i + 1]
            del args[i:i + 2]
    if kw.get("--k0s"):
        global K0S
        K0S = kw["--k0s"]
    if kw.get("--base_crude"):
        BASE["crude"] = kw["--base_crude"]
    if args[:1] == ["--cover"]:
        return cover(args[1], args[2], args[3] if len(args) > 3 else None)
    if args[:1] == ["--check_encl"]:
        return check_encl(*args[1:2])
    if args[:1] == ["--gate_room"]:
        return gate_room(*args[1:3])
    if args[:1] == ["--fd_table"]:
        return fd_table(args[1], args[2], args[3:])
    if args[:1] == ["--collect"]:
        return collect(args[1], args[2:])
    if args[:1] == ["--piece"]:
        return run_piece(args[1], args[2], args[3], args[4], kw.get("--steps", "abcdef"), int(kw.get("--n1", 551)), int(kw.get("--ngrid", 10)))
    print(__doc__)
    return True


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
