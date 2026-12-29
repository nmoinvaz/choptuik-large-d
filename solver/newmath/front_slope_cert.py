#!/usr/bin/env python3
"""front_slope_cert.py: an enclosure of a1 of solution 1 from its certified center at D = infinity (proof/FRONT_SLOPE.md section 4).

    front_slope_cert.py run CENTER.json --J=56 --M=41 --x=4/5 --k=2 [--csv=front_slope_cert.csv] [--out=FILE.json] [--radius=2.2e-15] [--mutate=r1|rE|g|gauge|border|columns]
    exit 0 when the enclosure of a1 contains the fit value 3.032452167583 of hp/data/gamma_form_s_fit.csv (a gate, not part of the enclosure) and lies right of 0; exit 1 otherwise; the planted faults rE, g and gauge must exit 1.
    The rows of solver/newmath/front_slope_cert.csv are written by this command with --csv=solver/newmath/front_slope_cert.csv.

CENTER.json is the center of nk_point.py's certificate (solution 1, D = infinity, rho = 41/1024), and --radius the radius of its verdict in ||(Y, omega)|| = ||Y||_rho + |omega|.
r' = x rho is the weight of the space X = A_1(r') of the y-part of the modes (the gap r' < rho gives the derivatives of Y). F = 1 - K(2, 0) is the operator of mode_cert.py.

The route (proof/FRONT_SLOPE.md 4): a1 = a / a', where (v, a) and (v', a') solve the bordered system B (v, a) = (-rt, 0) and B (v', a') = (-qt, 0), B = [[F, pbar], [lbar, 0]],
rt = (1 - K) y0 / e at e -> 0 and qt = K_lambda y0, y0 = Y_u - eta G the y-part of the shift mode. Everything is explicit in the fields of the center.
The block of B is inverted in float64 (mode_cert.py's bound for the rounding), the tails by the program's columns (near, high, wide) with the border but without the scalar s(t) of its zero count,
the right sides rt and qt in exact fixed-point arithmetic (fixedpoint.py) with the errors of the center's fields propagated in the norm of r'.
Trusted: mode_cert.py (Count, Fields, Tail, defect) as in proof/A_all_modes.md, python-flint, the verdict of the center's certificate. The code of this file has had no review."""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ARGV = sys.argv[1:]
POS = [a for a in ARGV if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in ARGV if a.startswith("--"))
MUT = OPT.get("mutate", "")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
X = Fraction(OPT.get("x", "4/5"))
RHO_BIG = Fraction(41, 1024)
RHO = RHO_BIG * X
if len(POS) < 2 or POS[0] != "run":
    sys.exit(__doc__)
sys.argv = ["x", f"--radius={OPT.get('radius', '2.2e-15')}", f"--rho={RHO}"]
import mode_cert as MC  # noqa: E402

import fixedpoint as fp  # noqa: E402

sys.argv = ["x"] + ARGV
CENTER = os.path.expanduser(POS[1])
J, M = int(OPT.get("J", 56)), int(OPT.get("M", 29))
RN, RD = RHO.numerator, RHO.denominator           # r' = RN / RD
U = 2.0 ** -53


def say(t):
    print(t, flush=True)


def dropped_mass(arr):
    """the norm of the entries of the center's array outside the box of fixedpoint.py (power above JT or harmonic above HT), summed directly"""
    tmp = np.abs(arr).copy()
    h = arr.shape[1] // 2
    nh = min(fp.HT, h)
    tmp[:fp.NJ, h - nh:h + nh + 1] = 0
    return float(tmp.sum()) * (1 + 1e-12)


class Ser:
    """a series (exact fixed point) and a bound of the norm (in r') of the true series minus it"""
    def __init__(self, s, err):
        assert err >= 0, "an error bound must not be negative"
        self.s, self.err = s, float(err)

    def nrm(self):
        return fp.norm(self.s)

    def __add__(self, o):
        return Ser(fp.add(self.s, o.s), self.err + o.err)

    def __sub__(self, o):
        return Ser(fp.sub(self.s, o.s), self.err + o.err)

    def __neg__(self):
        return Ser(fp.neg(self.s), self.err)

    def rat(self, num, den):
        return Ser(fp.rat(self.s, num, den), abs(num / den) * self.err + fp.NJ * fp.NM * 2.0 ** (1 - fp.P))

    def mul(self, o):
        s, dropped, slack = fp.mul(self.s, o.s)
        return Ser(s, self.err * (o.nrm() + o.err) + self.nrm() * o.err + dropped + slack)


def ints_like(a):
    return np.array([int(v) for v in a.ravel()], dtype=object).reshape(a.shape)


W_FR = Fraction(float(0))   # set below
J_IDX = np.arange(fp.NJ, dtype=object)[:, None]
MU = (np.arange(fp.NM, dtype=object) - fp.HT)[None, :]


def omega_parts(w):
    f = Fraction(float(w))
    return f.numerator, f.denominator


def divd(a, shift, wn, wd, lam=2):
    """a / (2j + shift + lam + i mu omega), omega = wn / wd exactly; floor per entry; the 1/|d| <= 1/(shift + lam) bound is in the callers"""
    dr = (2 * J_IDX + shift + lam) * wd + 0 * MU
    di = MU * wn + 0 * J_IDX
    den = dr * dr + di * di
    re = ((a[0] * dr + a[1] * di) * wd) // den
    im = ((a[1] * dr - a[0] * di) * wd) // den
    return re, im


def opA(s, wn, wd):
    """A at lam = 2: 1/(2j + 3 + i mu omega); norm of the multiplier at most 1/3"""
    return Ser(divd(s.s, 1, wn, wd), s.err / 3 + fp.NJ * fp.NM * 2.0 ** (1 - fp.P))


def opAprime(s, wn, wd):
    """d/dlam of A: -A^2; multiplier norm at most 1/9"""
    return Ser(fp.neg(divd(divd(s.s, 1, wn, wd), 1, wn, wd)), s.err / 9 + 2 * fp.NJ * fp.NM * 2.0 ** (1 - fp.P))


def shift_down_B(s, wn, wd, deriv=False):
    """B at lam = 2: out_j = 2 (j + 1) / (2j + 4 + i mu omega) in_(j+1) / r'. norm of the multiplier at most 1/r' (1/(4 r') for the derivative)"""
    t = (s.s[0][1:] * (2 * (J_IDX[:-1] + 1)) * RD // RN, s.s[1][1:] * (2 * (J_IDX[:-1] + 1)) * RD // RN)
    full = tuple(np.vstack([x, np.zeros((1, fp.NM), dtype=object) + 0]) for x in t)
    out = divd(full, 2, wn, wd)
    if deriv:
        out = fp.neg(divd(out, 2, wn, wd))
    fac = float(RD) / float(RN) * (0.25 if deriv else 1.0)
    return Ser(out, s.err * fac + fp.NJ * fp.NM * 2.0 ** (1 - fp.P) * (1 + float(RD) / float(RN)))


def opB(s, wn, wd):
    return shift_down_B(s, wn, wd, False)


def opBprime(s, wn, wd):
    return shift_down_B(s, wn, wd, True)


def opI(s):
    """I f = 1/2 int_0^u f in the scaled basis: out_(j+1) = in_j (r'/2) / (j + 1); norm at most r'/2"""
    re = np.vstack([np.zeros((1, fp.NM), dtype=object) + 0, (s.s[0][:-1] * RN) // (2 * RD * (J_IDX[:-1] + 1))])
    im = np.vstack([np.zeros((1, fp.NM), dtype=object) + 0, (s.s[1][:-1] * RN) // (2 * RD * (J_IDX[:-1] + 1))])
    lost = float(np.abs(fp.to_float((s.s[0][-1:], s.s[1][-1:]))).sum()) * float(RHO) / 2 / fp.NJ
    return Ser((re, im), s.err * float(RHO) / 2 + lost + fp.NJ * fp.NM * 2.0 ** (1 - fp.P))


def kappa(x):
    return max(m * x ** (m - 1) for m in range(1, 4000)) * (1 + 1e-12)


def opD(s, err_big, dropped=0.0):
    """d/du: out_j = (j + 1) in_(j+1) / r'. The error in the norm of r' is kappa(r'/rho) err_big / rho, err_big the error of the input in the norm of rho"""
    re = (s.s[0][1:] * (J_IDX[:-1] + 1) * RD) // RN
    im = (s.s[1][1:] * (J_IDX[:-1] + 1) * RD) // RN
    full = tuple(np.vstack([x, np.zeros((1, fp.NM), dtype=object) + 0]) for x in (re, im))
    lost = dropped * 200.0 / float(RHO)
    return Ser(full, kappa(float(X)) * err_big / float(RHO_BIG) + lost + fp.NJ * fp.NM * 2.0 ** (1 - fp.P) * float(RD) / float(RN) * fp.NJ)


def main():
    t0 = time.time()
    cnt = MC.Count(CENTER, J, M, say)
    old = MC.kw.get("rho")
    MC.kw["rho"] = str(RHO_BIG)
    big = MC.Fields(CENTER, J, M)
    MC.kw["rho"] = old
    w = cnt.w
    wn, wd = omega_parts(w)
    say(f"[{time.time() - t0:.0f} s] r' = {RHO} = {float(RHO):.6f}; block {cnt.n0}; Fields at rho {float(big.r):.6f}")
    # the center's fields at r', with errors in the norm of r', and the errors in the norm of rho
    def base(name, c, errs):
        s, _ = fp.from_float(c.f[name])
        return Ser(s, errs[name])

    def zerr(c):
        nZ = float(np.abs(c.f["Z"]).sum()) * (1 + 1e-12)
        return c.e["W"] / c.r + nZ * c.dw * c.kap + nZ * 2.0 ** -52 + 1e-300

    ec = dict(cnt.e)
    ec["Z"] = zerr(cnt)
    eb = dict(big.e)
    eb["Z"] = zerr(big)
    Y, Cc, Wf, Zf, Gf = (base(k, cnt, ec) for k in ("Y", "c", "W", "Z", "G"))
    for k, sr in (("Y", Y), ("c", Cc), ("W", Wf), ("Z", Zf), ("G", Gf)):
        # the part of the center's array beyond the box is part of the error
        sr.err += dropped_mass(cnt.f[k])
    say(f"fields at r': |Y| {Y.nrm():.4f} |c| {Cc.nrm():.4f} |W| {Wf.nrm():.4f} |Z| {Zf.nrm():.4f} |G| {Gf.nrm():.4f}; errors {Y.err:.1e} {Cc.err:.1e} {Wf.err:.1e} {Zf.err:.1e} {Gf.err:.1e}; "
        f"at rho {eb['Y']:.1e} {eb['c']:.1e} {eb['W']:.1e} {eb['Z']:.1e} {eb['G']:.1e}")
    # E = Y^2 / 2, derivatives
    drop = {}
    for k_, sr in (("Y", Y), ("Z", Zf), ("G", Gf)):
        drop[k_] = dropped_mass(cnt.f[k_])
    Yu = opD(Y, eb["Y"], drop["Y"])
    Zu = opD(Zf, eb["Z"], drop["Z"])
    Gu = opD(Gf, eb["G"], drop["G"])
    Yq = Y.mul(Y)
    E0row = Ser((np.vstack([Yq.s[0][:1] // 2, np.zeros((fp.NJ - 1, fp.NM), dtype=object) + 0]), np.vstack([Yq.s[1][:1] // 2, np.zeros((fp.NJ - 1, fp.NM), dtype=object) + 0])), Yq.err / 2 + 1e-60)
    # the gauge: eta (1 + i mu omega) = c_u(0) = E(0) / 2, E(0) = Y(0)^2 / 2: only j = 0, even harmonics
    k_s = E0row.rat(1, 2)
    # 1 / (1 + i mu omega) = wd / (wd + i mu wn) = wd (wd - i mu wn) / (wd^2 + mu^2 wn^2)
    dr = wd * wd + 0 * MU
    di = -MU * wn * wd
    nn = wd * wd + (MU * wn) ** 2
    re_e = (k_s.s[0][:1] * dr - k_s.s[1][:1] * di) // nn
    im_e = (k_s.s[0][:1] * di + k_s.s[1][:1] * dr) // nn
    zr = np.zeros((fp.NJ - 1, fp.NM), dtype=object) + 0
    eta_hat = Ser((np.vstack([re_e, zr]), np.vstack([im_e, zr])), k_s.err + fp.NM * 2.0 ** (1 - fp.P))
    if MUT == "gauge":
        eta_hat = Ser((eta_hat.s[0] * 0, eta_hat.s[1] * 0), eta_hat.err)
    h0 = Yu - eta_hat.mul(Gf)
    say(f"[{time.time() - t0:.0f} s] h0 = Y_u - eta G: |h0| {h0.nrm():.4f}, error {h0.err:.2e}")
    # right side rt = A [ r1 - g Z - c B(Y g) ], g = -c I(rE), rE = Z^2 / 2 - 2 Y Y_u, r1 = 2 G_u
    rE = Zf.mul(Zf).rat(1, 2) - Y.mul(Yu).rat(2, 1)
    if MUT == "rE":
        rE = rE.rat(0, 1)
    g = -(Cc.mul(opI(rE)))
    r1 = Gu.rat(2, 1)
    if MUT == "r1":
        r1 = r1.rat(0, 1)
    if MUT == "g":
        g = g.rat(0, 1)
    inner = r1 - g.mul(Zf) - Cc.mul(opB(Y.mul(g), wn, wd))
    rt = opA(inner, wn, wd)
    say(f"[{time.time() - t0:.0f} s] rt: |rt| {rt.nrm():.4f}, error {rt.err:.2e}")
    say(f"    errors: Y_u {Yu.err:.1e} Z_u {Zu.err:.1e} G_u {Gu.err:.1e} h0 {h0.err:.1e} r_E {rE.err:.1e} g {g.err:.1e} r1 {r1.err:.1e} inner {inner.err:.1e}")
    # qt = K_lambda h0: N h = G I(Y h) + c B(W I(Y h) + c h), K = A N, K_lambda h = A' N h + A c B'(W I(Y h) + c h)
    Iy = opI(Y.mul(h0))
    inner_b = Wf.mul(Iy) + Cc.mul(h0)
    Nh = Gf.mul(Iy) + Cc.mul(opB(inner_b, wn, wd))
    qt = opAprime(Nh, wn, wd) + opA(Cc.mul(opBprime(inner_b, wn, wd)), wn, wd)
    say(f"[{time.time() - t0:.0f} s] qt: |qt| {qt.nrm():.4f}, error {qt.err:.2e}")
    # the operator of the block, the border, the columns (mode_cert.py's piece at one point without the zero count)
    s = cnt
    n, k = s.n0, int(OPT.get('k', 2))
    inc, inr, farc = s.inc, s.inr, ~s.inc
    l = 2 + 0j
    sg = 2.0
    hat = 0.0
    g4 = MC.g4
    da, db = 2 * s.jr + 1 + l + 1j * s.mr * w, 2 * s.jr + 2 + l + 1j * s.mr * w
    a, b = 1 / da, 2 * (s.jr + 1) / db / s.r
    qa, qb = np.abs(1 / da), np.abs(1 / db)
    ain, aout = a[inr][:, None], a[~inr][:, None]
    jin, jout = s.jr[inr], s.jr[~inr]
    gg = g4(n + k)
    eta = s.round + gg
    Am, bB = 1 / (1 + sg), max(1.0, 2 / (2 + sg))
    K0 = ain * (s.R0in + s.times_c(s.Cin, jin, b))
    F0 = np.eye(n) - K0[:, inc]
    u_, sv, vh = np.linalg.svd(F0)
    say(f"[{time.time() - t0:.0f} s] svd of the block: smallest {sv[-1]:.1e}, next {sv[-2]:.1e}, then {sv[-3]:.1e}; border of {k}")
    Un = u_[:, -k:]
    V = vh[-k:].conj().T
    Bh = np.zeros((n + k, n + k), complex)
    Bh[:n, :n] = F0
    Bh[:n, n:] = Un * 50
    Bh[n:, :n] = V.conj().T * np.abs(V).sum(0)[:, None]
    if MUT == "border":
        Bh[n:, :n] = 0
    Xh = np.linalg.inv(Bh)
    col = np.abs(Xh).sum(0) * (1 + 1e-10)
    aB = np.abs(Bh)
    N0 = -(Xh @ Bh)
    N0[np.arange(n + k), np.arange(n + k)] += 1
    nb = np.abs(N0).sum(0) + gg * (col @ aB + 1)
    H = Xh[:, :n] @ K0[:, farc]
    v = np.abs(H)
    S = s.left(MC._put(inr, col[:n]), a, b, 1, qa, qb, 0.0)
    dlt = eta * S[0] * 1.01
    nb[:n] += dlt[inc]
    nu = float(nb.max()) * (1 + 1e-9)
    vs = v.sum(0) + dlt[farc]
    reg = vs + (nb @ v + nu * dlt[farc]) / (1 - nu)
    So = s.left(np.where(inr, 0.0, 1.0), a, b, 1, qa, qb, 0.0)
    Kc = aout * (s.R0out + s.times_c(s.Cout, jout, b))
    zo = (np.abs(Kc).sum(0) + eta * So[0] * 1.01) * (1 + 1e-9)
    f, rho = s.n, s.r
    XX = (col[:n] / (1 - nu)) * np.abs(a[inr]) * (1 + 1e-9)
    XA = max(Am, float(XX.max()))
    hm = np.arange(1, M + 1, 2)
    env = np.array([float(XX[abs(s.mr[inr]) >= m].max()) for m in hm])
    lev = env - np.append(env[1:], 0.0)
    land = lambda T, z: float(sum(v_ * T(z - m) for v_, m in zip(lev, hm)))
    mc = abs(s.mc)
    wL = (s.Lm + 1) * w - hat
    Lc, Lh, Lf = land(s.onec, s.Lm), land(s.home, s.Lm), land(s.far, s.M2 + 1)
    cut = np.array([bB * s.far(s.Lm - v_) / wL + bB * s.farj(s.N1 - j - 1) / (2 * s.N1 + 3 + sg) for j, v_ in zip(s.jc, mc)])
    into = np.array([s.first(s.Lm - v_) * bB / rho * Lc + rho / 2 * s.tY(s.Lm - v_) * Lh * bB for v_ in mc])
    back = into + np.array([s.first(s.Lm - v_) * bB / rho * f["c"] * Am + rho / 2 * s.tY(s.Lm - v_) * (f["c"] * f["W"] / rho * bB + f["G"]) * Am for v_ in mc])
    defect = s.defect(bB)
    err = XA * defect
    total = zo + cut + back + err
    total[farc] += reg * (1 + 1e-9)
    J_, rho_ = J, rho
    high = bB * f["c"] ** 2 / rho_ / (2 * J_ + 3 + sg) + rho_ / 2 * f["Y"] / (J_ + 3) * (bB * f["c"] * f["W"] / rho_ + f["G"]) / (2 * J_ + 5 + sg) + err

    def beyond(z):
        x = (s.M2 + 1 - z) * w - hat
        y = 1 / (2 * x) + (1 + max(0.0, -sg)) / x ** 2
        return y * (f["c"] ** 2 / rho_ + f["c"] * f["W"] * f["Y"] / 2) + rho_ / 2 * f["Y"] * f["G"] / x + s.far(z) * bB * Am + s.first(z) * bB * f["c"] / rho_ / x + bB * Lf

    wide = min(beyond(z) for z in range(4, s.M2 - M)) + err
    if MUT == "columns":
        total = total * 1.6
    near = float(total.max())
    theta = max(near, float(high), float(wide))
    cmax = max(float(col.max()) / (1 - nu), 1.0)
    say(f"[{time.time() - t0:.0f} s] near {near:.4f} high {float(high):.4f} wide {float(wide):.4f}; nu {nu:.1e}, |X| columns max {float(col.max()):.3e}, XA {XA:.3e}, defect {defect:.2e}")
    if theta >= 0.95 or nu >= 0.9:
        say("the columns do not close")
        sys.exit(1)
    say(f"columns of the inverse: max {cmax:.3e}")
    # the solves: B sol = target, target = -(rt, 0), -(qt, 0), and the unit vectors of the border rows (for the block S of the inverse)
    blk = [(j, m) for j in range(J + 1) for m in range(-M, M + 1) if m % 2]
    jj = np.array([x for x, _ in blk])
    mm = np.array([y for _, y in blk])
    assert len(blk) == n and (s.jc[inc] == jj).all() and (s.mc[inc] == mm).all()
    aK = np.abs(K0[:, inc])

    def solve(name, tb, tr, out_norm, rhs_err):
        """B sol = (tb, tr) with the target's block part tb, border part tr; out_norm the norm of the target's part outside the block, rhs_err the error of the target"""
        sol = Xh @ np.concatenate([tb, tr])
        vb, ab = sol[:n], sol[n:]
        r_blk = F0 @ vb + Bh[:n, n:] @ ab - tb
        r_row = Bh[n:, :n] @ vb - tr
        bound_blk = np.abs(r_blk) + gg * (np.abs(F0) @ np.abs(vb) + np.abs(Bh[:n, n:]) @ np.abs(ab) + np.abs(tb)) + eta * (aK @ np.abs(vb)) + 2.3e-16 * np.abs(tb)
        bound_row = np.abs(r_row) + gg * (np.abs(Bh[n:, :n]) @ np.abs(vb) + np.abs(tr))
        rho_blk = np.concatenate([bound_blk, bound_row])
        rho_out = out_norm + float(zo[inc] @ np.abs(vb))
        part1 = float(col @ rho_blk) / (1 - nu) + rho_out
        part2 = XA * defect * float(np.abs(vb).sum())
        part3 = cmax * rhs_err
        tot = (part1 + part2 + part3) / (1 - theta)
        say(f"[{time.time() - t0:.0f} s] {name}: border part {np.array2string(ab, precision=6)}, error {tot:.3e} (residual {part1:.2e}, operator {part2:.2e}, right side {part3:.2e}; block residual {np.abs(r_blk).sum():.1e}, outside {out_norm:.1e})")
        return ab, tot

    res = {}
    for name, ser in (("rt", rt), ("qt", qt)):
        z = fp.to_float(ser.s)
        rb = z[jj, mm + fp.HT]
        out_norm = float(np.abs(z).sum() - np.abs(rb).sum()) * (1 + 1e-12)
        res[name] = solve(name, -rb, np.zeros(k), out_norm, ser.err + 2.3e-16 * float(np.abs(rb).sum()))
    for i in range(k):
        e = np.zeros(k)
        e[i] = 1.0
        res[f"e{i}"] = solve(f"e{i}", np.zeros(n), e, 0.0, 0.0)
    # S = the block of the inverse on the border, S[i, j] = (B^-1)_(n+i, n+j): column j is the border part of the solution of the unit vector j
    Sc = np.array([res[f"e{j}"][0] for j in range(k)]).T
    Sr = np.array([res[f"e{j}"][1] for j in range(k)])
    say("S = " + np.array2string(Sc, precision=4) + f", radii {np.array2string(Sr, precision=2)}")
    # B is invertible, F has a one-dimensional kernel, so S has rank one and its left null vector pi = (l0(p_1), ..., l0(p_k)) satisfies pi . a = -l0(rt), pi . a' = -l0(qt)
    sv_s = np.linalg.svd(Sc, compute_uv=False)
    say(f"singular values of S: {np.array2string(sv_s, precision=3)}")
    if k != 2:
        sys.exit("the quotient is written for k = 2")
    Dc = lambda c, r: (complex(c), float(r))
    dadd = lambda x, y: (x[0] + y[0], x[1] + y[1])
    dmul = lambda x, y: (x[0] * y[0], abs(x[0]) * y[1] + abs(y[0]) * x[1] + x[1] * y[1])

    def ddiv(x, y):
        assert abs(y[0]) > y[1], "a denominator disc contains 0"
        c = x[0] / y[0]
        return c, (x[1] + abs(c) * y[1]) / (abs(y[0]) - y[1])

    # pi = (s, 1) with pi S = 0: border 0 is the direction of the second singular value, border 1 the zero; column 0 of S gives s = -S[1, 0] / S[0, 0]
    t = ddiv(Dc(-Sc[1, 0], Sr[0]), Dc(Sc[0, 0], Sr[0]))
    say(f"s = pi_0 / pi_1 = {t[0]:.3g} +- {t[1]:.2e} (|S[0, 0]| {abs(Sc[0, 0]):.2e} +- {Sr[0]:.1e})")
    num = dadd(dmul(t, Dc(res["rt"][0][0], res["rt"][1])), Dc(res["rt"][0][1], res["rt"][1]))
    den = dadd(dmul(t, Dc(res["qt"][0][0], res["qt"][1])), Dc(res["qt"][0][1], res["qt"][1]))
    a1d = ddiv(num, den)
    a1, width = a1d
    say(f"a1 = {a1.real:+.12f} {a1.imag:+.1e}i  +- {width:.3e}  (|a1 - 3.032452167583| = {abs(a1 - 3.032452167583):.1e}; theta {theta:.3f}, block {n}, border {k})")
    expect = float(OPT.get("expect", 3.032452167583))
    contains = abs(a1 - expect) <= width
    say(f"the enclosure {'contains' if contains else 'does NOT contain'} the fit value {expect}; a1 > 0 {'certified' if a1.real - width > 0 else 'not certified'}")
    out = dict(a1_re=a1.real, a1_im=a1.imag, width=width, theta=theta, near=near, high=float(high), wide=float(wide), nu=nu, J=J, M=M, x=str(X), rho=float(RHO), mutate=MUT,
               seconds=time.time() - t0, center=os.path.basename(CENTER))
    if "csv" in OPT:
        new = not os.path.exists(OPT["csv"])
        with open(OPT["csv"], "a") as h:
            if new:
                h.write("J,M,x,border,mutate,a1,half_width,lower,upper,theta,near,high,wide,nu,columns_max,contains_fit,seconds,center_sha256_16\n")
            import hashlib
            sha = hashlib.sha256(open(CENTER, "rb").read()).hexdigest()[:16]
            h.write(f"{J},{M},{X},{k},{MUT},{a1.real:.12f},{width:.3e},{a1.real - width:.6f},{a1.real + width:.6f},{theta:.4f},{near:.4f},{float(high):.4f},{float(wide):.4f},{nu:.2e},{cmax:.1f},{int(contains)},{time.time() - t0:.0f},{sha}\n")
    if "out" in OPT:
        with open(OPT["out"], "w") as h:
            json.dump(out, h, indent=1, default=str)
    sys.exit(0 if contains and a1.real - width > 0 else 1)


if __name__ == "__main__":
    main()
