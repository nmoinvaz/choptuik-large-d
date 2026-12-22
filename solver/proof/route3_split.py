#!/usr/bin/env python3
"""P6 route 3: split the increment of a tuned target into explicit, interior and outside parts, and read C_2 of (H2')
(notes/P6_route3.md section 10.8, #361). Numerical evidence, not a step of the proof.

The object is route3_tuned.py's DR_j / K_nu at the first tuned order (nu, nu), from the same expansion (amp_flint_par,
the phys fit at 640 bits past order 7). route3_tuned's functions are imported, not copied: Seq.R_seq (the total), the
window test, c_hat, the trend, kummer, the envelope.

THE SPLIT, AND WHAT THE NOTE DOES NOT FIX
At the first tuned order the forcing of harmonic nu is built from the top-degree tables x_m = d^(m)[m], s_m = s^(m)[m]
(m odd, m <= nu - 2), the top-degree lapses g_{k1} = g^(k1)[k1] and e_{k1} = e^(k1)[k1] (k1 even, k1 <= nu - 1), and
d1 = x_1, the background +1. No other harmonic reaches harmonic nu. There is no psi term at this order, and
    DR_j / K_nu = -(c_j Ss_j + Sd_j) / T_{j+1} + sum_m E_m (x_{m,j+1} / T_{j+1} - x_{m,j} / T_j),
    Ss_j = sum_{k1} sum_{i=1}^{j} g_{k1,i} s_{nu-k1,j-i},   Sd_j = sum_{k1} sum_{i=1}^{j+1} g_{k1,i} x_{nu-k1,j+1-i},
T = T^nu the Kummer sequence of label nu, c_j = (2j + 2 + i nu w) / (4 (j + 1)), E_m = E^(nu-m)[nu-m] of theta_series
(section 1 of the note with d_0 -> the tables).
Section 10 of the note (and Lean's Route3Split) fixes the split only for its one-step model: for every triple (p, q, r) of
inputs, with lapse g = (p*q) / (8 i) and z = r,
    near end : the terms i = 1, 2 of Ss_j and Sd_j,
    far end  : in Sd_j the i = j + 1 term's outer part, (p_0 q_j + p_j q_0) z_0 / (8 (j + 1)),
    interior : the rest (i = 3..j of both, and the inner terms 0 < l < j of g_{j+1}), which is r_j of section 10,
  and the de-mixing and psi terms of each input. "Explicit" = near end + far end + de-mixing; these are the terms
  sections 2 and 10 call explicit, whose O(1/j) parts cancel and whose j^-2 parts are the C_lambda of tail().
The note does not say which terms of the real expansion belong to the one-step class (section 10.4 says only "two
non-background factors, nested lapse terms" are outside it). This script takes this definition:
  class A   : the lapse g_2 = (d1 * d1) / (8 i) with z = the input X := x_{nu-2} (the triple (+1, +1, X));
  class B   : the lapse of the ordered pairs (d1, X) and (X, d1) (the pairs k' = 1 and nu - 2 of e_{nu-1}), with z = d1;
  class dem : E_{nu-2} x_{nu-2} (E^(2)[2], the partner of A) and E^cl_1 x_1, E^cl_1 = -2 F_1 f_{nu-2} / (i (nu-1) w),
              the pair part of E^(nu-1)[nu-1] (the partner of B).
  At nu = 3 the input X is d1 itself and A is the only triple (B would count it twice), with E_1 = E^(2)[2].
  Everything else is OUTSIDE: the channels k1 = 4..nu-3 whole (two non-background factors, x_{nu-k1} with a lapse of
  order k1), the non-class lapse of k1 = nu - 1 (the pairs k' = 3..nu-4 of e_{nu-1}, and its nested terms
  sum g_{k2} * e_{nu-1-k2}), and the remaining de-mixing terms (E^(nu-1)[nu-1] - E^cl_1) x_1 and E_m x_m, m = 3..nu-4.
  The class is the model's inputs (+1, -1, X) with exactly one X, so for X = p T^{nu-2} the explicit and interior parts
  are the model's. For the tuned X they are the same expressions with the real tables, s_l included, not (2l + 1 + ..) X_l.
  That choice, and where the line between class and outside is drawn, are this script's, not the note's. Another choice
  (for example class B alone, or the nested lapse put in the class) moves terms between the parts and so moves C_2.
The three parts are formed from the stored tables (the outside from the non-class pieces, the lapse of k1 = nu - 1 from
its own pairs and nested terms, not as a remainder), and must add up to route3_tuned's DR_j.

THE RULES (fixed before any run on real data; the K = 7..11 totals of section 10.7 had been seen)
 1. Sum identity (gating). At every j = 2..J-1 and every target (nu, nu), nu = 3..K, |explicit + interior + outside -
    total| <= 8 (radii of the parts + route3_tuned's error estimate at j and j-1) + 10^-(dps-6) (|R_j| + |R_{j+1}|) |1/K_nu|,
    the last term being route3_tuned's mp rounding (dps 60 by default; --dps=N raises it, and with N = 130 the bar is
    the ball radius). The lapse check |g_class + g_nonclass - g_stored| <= 8 radius + the same on g_{nu-1}, and
    |g_2 - (d1 * d1)/(8 i)| likewise, gate too.
 2. Windows. g^P_j = j^2 |P_j| / nu for P = explicit, interior, outside, total. M1, M2, M3 are its maxima over
    [J/8, J/4], [J/4, J/2], [J/2, J). The form C nu / j^2 holds for P if M2/M1 <= 1.25 and M3/M2 <= 1.25
    (section 10.7 rule 1; an O(1/j) part gives about 2). The total's form at every (nu, nu) is gating (it must
    reproduce section 10.7). The explicit part's form is a reading, not a gate: it may fail while the total holds, if
    an O(1/j) part cancels between the parts.
 3. C_2. C_2(nu) = max over j0 <= j < J of g^E_j / X-bar_{nu-2}, j0 = max(2 nu, 10), X-bar = route3_tuned's envelope
    (H1); and C_2^late(nu) = M3^E / X-bar^late_{nu-2}, the same over the late envelope max_{[J/2,J]} |X_l| / |T^mu_l|
    (the input's size where the explicit terms at j >= J/2 look). Both are defined only where the explicit form holds.
    Where it fails, the diagnostic a_nu = M3'^E / X-bar^late with M3' the maximum of j |expl_j| / nu over [J/2, J) is
    printed, and the windows of j |expl_j| / nu (flat, ratios in [0.8, 1.25], means a surviving O(1/j) part).
    The interior's constant Cr_eff(nu) and Cr^late_eff(nu) and the outside's, in the same way (max over j0 <= j < J of
    g^P / X-bar, and M3^P / X-bar^late). Under (H1) and B3 to B5 the interior is predicted to satisfy
    Cr_eff <= 27.885 (section 10.2, mu = nu - 2); a value above it is reported, and is a finding, not a gate.
    The outside's size is also given by f_out = max over [J/2, J) of |outside_j| / |total_j|.
 4. Bounded or growing. Over the tuned nu = 5..K (four values at K = 11, three at K = 9) s is the least-squares slope of
    ln v against ln nu (la.polyfit, through route3_tuned.trend), g = v at the last nu over the largest before. The values
    are "bounded" if s <= 0.25 and g <= 1.5, and "growing" otherwise (section 10.7 uses s <= 0.5; at 0.5 a C_2 growing
    like nu^(1/2) would read bounded, so the bar is halved). Falling values (s < -0.25) read bounded and are flagged
    "falling". What four points over nu = 5..11 (a factor 2.2) can tell: a constant from a nu^(1/2) growth; a falling
    value from both. What they cannot: a growth with exponent below about 0.25 (a log nu, a nu^0.1), anything beyond
    nu = 11, or whether a falling C_2 stops falling. v is C_2 and C_2^late, each with its own reading.
 5. Precision guard (gating): the radius of the three parts' sum at every j is at most 10^-6 of |total_j|.
 6. Planted truth (--planted): synthetic parts with an explicit part c nu (1 + 0.3 cos(2 w ln j)) / j^2 (+ a / j) and an
    outside part that cancels the a / j; C_2 fixed (c = 2) must read bounded with C_2 in [c, 1.3 c]; C_2 = 0.8 nu^(1/2)
    must read growing; a = 0.2 must fail the explicit form, undefine C_2 and leave the total's form holding. The sum
    identity holds in all three.
 7. Controls: --mutate=flip_explicit | flip_interior | flip_outside flips one part's sign in the sum of rule 1 (real run
    and planted): exit 1. --mutate=demix (E x 3/2 everywhere, route3_tuned's control) must fail the total's form at the
    first tuned orders, exit 1 (at nu = 11 only from J = 1600, section 10.7). --planted --mutate=nonu drops the 1/nu of g
    and must misread the fixed-C plant, exit 1.
 8. J = 800 for nu = 3..9 (K = 9), then K = 11 at J = 800 and at J = 1600.
 9. Added after the K = 9 run, before K = 11 (the explicit form failed at nu = 5, 7, 9 there, so rule 3 left C_2
    undefined): the script also prints C_2(J) = max over j0 <= j < J of g^E_j / X-bar and M3^E / X-bar^late without
    rule 3's condition. Where the explicit form fails it is a lower bound of any C_2 valid up to J, not a constant.
    Between J = 800 and 1600 at the same nu it doubles if an O(1/j) part survives (g^E ~ j) and stays if it does not.
    --dump=F writes the parts and the input X to JSON (raw output; keep it outside the repository). --mechanism=F reads
    such a file and prints R^P_j = j P_j / (X_j / T^nu_j) at three late j (exploratory; see mechanism()).

    python3 route3_split.py [K] [J] [--fit=phys] [--dps=N] [--dump=F]    default K = 7, J = 800
    python3 route3_split.py --planted
"""
import sys
import time

import mpmath as mp
from flint import acb, acb_poly, arb, ctx

import route3_tuned as RT                              # also puts inner_amp on sys.path

AF = RT.AF
MUT = RT.MUT
S_BAR, G_BAR = 0.25, 1.5
CR_MODEL = mp.mpf("27.885")
SUM_BAR = 8
GUARD = mp.mpf("1e-6")
PARTS = ("expl", "intr", "outs")


def flip(name):
    return -1 if f"flip_{name}" in MUT else 1


def to_seq(d, J):
    """a dict j -> DR_j (j = 2..J-1) as route3_tuned's sequence ys, so that its scaled_increments reads it back"""
    ys, acc = [mp.mpc(0)], mp.mpc(0)
    for j in range(2, J):
        acc += d[j]
        ys.append(acc)
    return ys


def verdict(vals):
    """(s, g, sigma, 'bounded' | 'growing', falling?) by rule 4, or None below three values"""
    t = RT.trend(vals)
    if t is None:
        return None
    s, g, sig, _ = t
    return s, g, sig, ("growing" if (s > S_BAR or g > G_BAR) else "bounded"), s < -S_BAR


def verdict_line(name, vals):
    t = verdict(vals)
    if t is None:
        return f"{name}: {len(vals)} value(s), too few for the trend rule (3 needed)"
    s, g, sig, v, fall = t
    return (f"{name} over nu = {', '.join(str(n) for n, _ in vals)}: s = {s:.4g}, g = {g:.4g}, sigma = {sig:.4g}: {v}"
            f"{' (falling)' if fall else ''}")


def window_flat(d, J):
    """the maxima of |d_j| over the three windows and their ratios (for the j |expl_j| / nu diagnostic)"""
    def win(lo, hi):
        return max(d[j] for j in range(lo, hi + 1))
    M1, M2, M3 = win(J // 8 + 1, J // 4), win(J // 4 + 1, J // 2), win(J // 2 + 1, J - 1)
    return M1, M2, M3, M2 / M1, M3 / M2


def analyse(P, tot, tol, nu, xbar, xlate, J):
    """the readings of rules 1 to 5 on one target. P: part -> {j: DR_j part}, tot: {j: total}, tol: {j: bar of rule 1}.
    Used by the real run and by the planted truth."""
    sgn = {p: flip(n) for p, n in zip(PARTS, ("explicit", "interior", "outside"))}
    diff = {j: abs(sum(sgn[p] * P[p][j] for p in PARTS) - tot[j]) for j in tot}
    sum_ok = all(diff[j] <= tol[j] for j in tot)
    r = {"sum_ok": sum_ok, "sum_worst": max(diff[j] / tol[j] for j in tot), "g": {}, "M": {}, "form": {}}
    for name, d in (("expl", P["expl"]), ("intr", P["intr"]), ("outs", P["outs"]), ("tot", tot)):
        g = RT.scaled_increments(to_seq(d, J), 1, nu)
        if max(g.values()) == 0:                            # the part is empty (the outside at nu = 3)
            r["g"][name], r["M"][name], r["form"][name] = g, (mp.mpf(0),) * 3, None
            continue
        M1, M2, M3, good = RT.window_test(g, J)
        r["g"][name], r["M"][name], r["form"][name] = g, (M1, M2, M3), good
        r.setdefault("c", {})[name] = RT.c_hat(g, nu, xbar, J)
        r.setdefault("clate", {})[name] = M3 / xlate
    d1 = {j: abs(P["expl"][j]) * j / nu for j in P["expl"]}
    r["flat"] = window_flat(d1, J)
    r["a_late"] = r["flat"][2] / xlate
    tt = {j: abs(tot[j]) for j in tot}
    r["f_out"] = max(abs(P["outs"][j]) / tt[j] for j in range(J // 2 + 1, J))
    return r


# ---------- the planted truth (--planted)

def planted():
    """synthetic parts through analyse (the same functions as the real run); each must read as planted"""
    mp.mp.dps = 60
    J, ok, nus = 800, True, [5, 7, 9, 11]
    xbar = {nu: mp.power(10, -3 * nu) for nu in nus}
    w = RT.OMEGA

    def osc(j, ph):
        return 1 + mp.mpf("0.3") * mp.cos(2 * w * mp.log(j) + ph)

    def build(nu, c, a):
        """explicit X-bar (c nu osc / j^2 + a / j) e^(i nu w ln j); interior X-bar 5 nu osc' / j^2 e^(i(.. + 1));
        outside -X-bar a / j e^(i nu w ln j) + X-bar 0.5 nu osc'' / j^2 e^(i(.. + 2)); total their sum"""
        P = {"expl": {}, "intr": {}, "outs": {}}
        for j in range(2, J):
            lj = mp.log(j)
            ph = mp.expj(nu * w * lj)
            P["expl"][j] = xbar[nu] * (c * nu * osc(j, 0) / j ** 2 + a / j) * ph
            P["intr"][j] = xbar[nu] * 5 * nu * osc(j, 1) / j ** 2 * ph * mp.expj(1)
            P["outs"][j] = xbar[nu] * (-a / j + mp.mpf("0.5") * nu * osc(j, 2) / j ** 2 * mp.expj(2)) * ph
        tot = {j: P["expl"][j] + P["intr"][j] + P["outs"][j] for j in P["expl"]}
        return P, tot

    print("planted parts, J = 800 (explicit c nu osc / j^2 + a / j, interior 5 nu osc / j^2, outside cancels a / j):")
    for name, cfun, a, want in (("a = 0.2 (O(1/j) cancelled by the outside)", lambda nu: 2, mp.mpf("0.2"), "fails"),
                                ("C_2 fixed (c = 2)", lambda nu: 2, 0, "bounded"),
                                ("C_2 = 0.8 nu^(1/2)", lambda nu: mp.mpf("0.8") * mp.sqrt(nu), 0, "growing")):
        v1, v2, read = [], [], []
        for nu in nus:
            P, tot = build(nu, cfun(nu), a)
            tol = {j: mp.mpf("1e-50") * abs(tot[j]) for j in tot}
            r = analyse(P, tot, tol, nu, xbar[nu], xbar[nu], J)
            ex = r["form"]["expl"]
            c1, jm = r["c"]["expl"]
            inside = all(cfun(nu) <= v <= mp.mpf("1.3") * cfun(nu) for v in (c1, r["clate"]["expl"]))
            ci = r["c"]["intr"][0]
            iok = 5 <= ci <= mp.mpf("6.5")
            if want == "fails":
                good = r["sum_ok"] and (not ex) and r["form"]["tot"] and iok
            else:
                good = r["sum_ok"] and ex and r["form"]["tot"] and inside and iok
                v1.append((nu, c1))
                v2.append((nu, r["clate"]["expl"]))
            read.append(good)
            print(f"  {name}, nu {nu}: sum {'ok' if r['sum_ok'] else 'FAILS'} (worst {mp.nstr(r['sum_worst'], 3)} of the bar), "
                  f"explicit form {'holds' if ex else 'fails'}, total form {'holds' if r['form']['tot'] else 'fails'}, "
                  f"C_2 {mp.nstr(c1, 5) + ' (planted ' + mp.nstr(cfun(nu), 4) + ') at j ' + str(jm) if ex else 'undefined'}, "
                  f"interior {mp.nstr(ci, 4)} (planted 5 to 6.5), a_nu {mp.nstr(r['a_late'], 4)}")
        if want == "fails":
            hit = all(read)
        else:
            t1, t2 = verdict(v1), verdict(v2)
            hit = all(read) and t1[3] == want and t2[3] == want
            print(f"  {verdict_line('C_2', v1)}")
            print(f"  {verdict_line('C_2 late', v2)}")
        print(f"  planted {want}: {'read as planted' if hit else 'MISREAD'}")
        ok &= hit
    return ok


# ---------- the parts of the real expansion

def cv(u, v, n):
    """(u * v)_m for m = 0..n"""
    c = (acb_poly(u[:n + 1]) * acb_poly(v[:n + 1])).coeffs()
    return c[:n + 1] + [acb(0)] * (n + 1 - len(c))


def bi(x):
    return AF.to_mp(x)


def gap(a, b, prec):
    """worst over i = 1.. of |a_i - b_i| over its bar: 8 (radius a_i + radius b_i) + 2^-(prec - 80) |a_i|; <= 1 means the
    two lists agree to their balls"""
    worst = mp.mpf(0)
    for x, y in zip(a[1:], b[1:]):
        bar = SUM_BAR * (RT.rad_mp(x) + RT.rad_mp(y)) + mp.ldexp(abs(bi(x)), -(prec - 80))
        worst = max(worst, abs(bi(x - y)) / bar)
    return worst


def real_parts(A, nu, J):
    """({part: {j: DR_j part}} as mpc, {part: {j: radius}}, checks) for the target (nu, nu), j = 2..J-1, from A's tables"""
    H, w = A.H, A.w
    T = RT.kummer(nu, w, J + 2)                                             # T_0 .. T_{J+1}
    xt = {m: [row[H + m] for row in A.d[m]] for m in range(1, nu - 1, 2)}   # x_m = d^(m)[m]
    st = {m: [row[H + m] for row in A.s[m]] for m in range(1, nu - 1, 2)}
    g = {k: [row[H + k] for row in A.g[k]] for k in range(2, nu, 2)}
    e = {k: [row[H + k] for row in A.e[k]] for k in range(2, nu, 2)}
    d1, X = xt[1], xt[nu - 2]
    cj = {j: (2 * j + 2 + acb(0, nu) * w) / (4 * (j + 1)) for j in range(2, J)}
    zero = {j: acb(0) for j in range(2, J)}
    near, far, intr, outs = dict(zero), dict(zero), dict(zero), dict(zero)
    comp = {"chan": dict(zero), "nc": dict(zero), "dem": dict(zero)}        # the outside by origin (for --dump)
    chk = {}

    def triple(u, v, sz, dz, mult):
        uv = cv(u, v, J)
        gg = [acb(0)] + [uv[i - 1] / (8 * i) for i in range(1, J + 1)]
        G3 = list(gg)
        G3[1] = G3[2] = acb(0)
        I3S, I3D = cv(G3, sz, J), cv(G3, dz, J)
        for j in range(2, J):
            outer = (u[0] * v[j] + u[j] * v[0]) / (8 * (j + 1))
            nS = gg[1] * sz[j - 1] + gg[2] * sz[j - 2]
            nD = gg[1] * dz[j] + gg[2] * dz[j - 1]
            near[j] += -mult * (cj[j] * nS + nD) / T[j + 1]
            far[j] += -mult * outer * dz[0] / T[j + 1]
            intr[j] += -mult * (cj[j] * I3S[j] + I3D[j + 1] - outer * dz[0]) / T[j + 1]
        return gg

    def whole(gg, sz, dz, tag):
        """-(c Ss + Sd) / T_{j+1} for the lapse list gg (gg_0 = 0), all of it, into outs"""
        SS, SD = cv(gg, sz, J), cv(gg, dz, J)
        for j in range(2, J):
            v = -(cj[j] * SS[j] + SD[j + 1]) / T[j + 1]
            outs[j] += v
            comp[tag][j] += v

    # class A: the lapse of (d1, d1) with z = X
    gA = triple(d1, d1, st[nu - 2], X, 1)
    chk["lapse g_2"] = gap(gA, g[2], A.prec)
    # the outside channels
    if nu >= 5:
        gB = triple(d1, X, st[1], d1, 2)                                    # class B, both orders of the pair
        for k1 in range(4, nu - 2, 2):                                      # channels k1 = 4..nu-3, whole
            whole(g[k1], st[nu - k1], xt[nu - k1], "chan")
        enc = [acb(0)] * (J + 1)                                            # the non-class lapse of k1 = nu - 1
        for kp in range(3, nu - 3, 2):
            c_ = cv(xt[kp], xt[nu - 1 - kp], J)
            for i in range(1, J + 1):
                enc[i] += c_[i - 1] / 4
        for k2 in range(2, nu - 2, 2):
            c_ = cv(g[k2], e[nu - 1 - k2], J)
            for i in range(1, J + 1):
                enc[i] += c_[i]
        gnc = [acb(0)] + [enc[i] / (2 * i) for i in range(1, J + 1)]
        chk["lapse g_(nu-1)"] = gap([2 * a + b for a, b in zip(gB, gnc)], g[nu - 1], A.prec)
        whole(gnc, st[1], d1, "nc")
    # de-mixing
    E, _ = A.theta_series(nu)
    Em = {m: E[nu - m][H + nu - m] * (acb(3) / 2 if "demix" in MUT else 1) for m in range(1, nu - 1, 2)}
    expl_dem, outs_dem = dict(zero), dict(zero)
    if nu == 3:
        cl = {1: Em[1]}
    else:
        f = A.F[nu - 2][H + nu - 2]
        ecl = -2 * A.F[1][H + 1] * f / (acb(0, nu - 1) * w) * (acb(3) / 2 if "demix" in MUT else 1)
        cl = {nu - 2: Em[nu - 2], 1: ecl}
        rest = {m: Em[m] for m in Em if m not in (nu - 2, 1)}
        rest[1] = Em[1] - ecl
        for m, v in rest.items():
            for j in range(2, J):
                outs_dem[j] += v * (xt[m][j + 1] / T[j + 1] - xt[m][j] / T[j])
                comp["dem"][j] += v * (xt[m][j + 1] / T[j + 1] - xt[m][j] / T[j])
    for m, v in cl.items():
        for j in range(2, J):
            expl_dem[j] += v * (xt[m][j + 1] / T[j + 1] - xt[m][j] / T[j])
    P, rad = {p: {} for p in PARTS}, {p: {} for p in PARTS}
    for j in range(2, J):
        parts = {"expl": near[j] + far[j] + expl_dem[j], "intr": intr[j], "outs": outs[j] + outs_dem[j]}
        for p in PARTS:
            P[p][j], rad[p][j] = bi(parts[p]), RT.rad_mp(parts[p])
    return P, rad, chk, comp


# ---------- the late increments against the input's late orders (exploratory, after the K = 9 run; --mechanism=F)

def mechanism(path):
    """From a --dump file: R^P_j = j P_j / (X_j / T^nu_j) for the explicit, interior, outside and total parts at the
    (nu, nu) targets, nu >= 5, X the input of label nu - 2. If the late orders of X follow one neighbour family kappa
    and the explicit part is the one-step pairing with the wrong partner (note section 5, item 1), the explicit part is
    (kappa - lambda)/8 times X_j / (j T^nu_j) for the class-A pairing, lambda = nu - 2: R^expl -> -1/4 for kappa = nu - 4,
    and the outside part cancels it, R^outs -> +1/4. The values at j = J/4, J/2 and J - 1 are printed."""
    import json
    mp.mp.dps = 40
    d = json.load(open(path))
    J = d["J"]
    w = acb(arb(mp.nstr(RT.OMEGA, 60)))
    ctx.prec = 320
    cx = lambda q: mp.mpc(mp.mpf(q[0]), mp.mpf(q[1]))
    print(f"late increments over the input's late orders, K = {d['K']}, J = {J}, fit {d['fit']}")
    names = ("expl", "intr", "outs", "tot", "o_chan", "o_nc", "o_dem")
    print("| ν | j | R expl | R intr | R outs | R tot | R outs: channels k1 = 4..ν−3 | R outs: non-class lapse | "
          "R outs: non-class de-mixing | \\|R expl\\| | arg R expl / π |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for nu in range(5, d["K"] + 1, 2):
        r = d[str(nu)]
        T = RT.kummer(nu, w, J + 2)
        for j in (J // 4, J // 2, J - 2):
            y = cx(r["X"][j]) / AF.to_mp(T[j])
            Rr = {p: j * cx(r[p][j - 2]) / y for p in names if p in r}
            print(f"| {nu} | {j} | " + " | ".join(mp.nstr(Rr[p], 4) if p in Rr else "—" for p in names)
                  + f" | {mp.nstr(abs(Rr['expl']), 4)} | {mp.nstr(mp.arg(Rr['expl']) / mp.pi, 4)} |")
    print()
    print("the family of the input's late orders: the change of X_l / T^kappa_l from l = J/2 to J, relative to its size at J "
          "(near 0 where kappa is the family that carries X's late orders; section 10.7's diagnostic, here for kappa = 1 and nu - 4)")
    print("| ν | μ = ν − 2 | κ = 1 | κ = ν − 4 | κ = ν − 2 |")
    print("|---|---|---|---|---|")
    for nu in range(5, d["K"] + 1, 2):
        r = d[str(nu)]
        out = []
        for kap in (1, nu - 4, nu - 2):
            Tk = RT.kummer(kap, w, J + 1)
            qa, qb = cx(r["X"][J // 2]) / AF.to_mp(Tk[J // 2]), cx(r["X"][J]) / AF.to_mp(Tk[J])
            out.append(mp.nstr(abs(qb - qa) / abs(qb), 3))
        print(f"| {nu} | {nu - 2} | " + " | ".join(out) + " |")
    print()
    print("the explicit and outside parts together, C_2'(nu) = max over j0 <= j < J of j^2 |expl_j + outs_j| / (nu X-bar), and "
          "its late form M3 / X-bar^late (the statement of section 10.8)")
    print("| ν | C_2' | at j | C_2' late | window ratios M2/M1, M3/M2 | form |")
    print("|---|---|---|---|---|---|")
    v1, v2 = [], []
    for nu in range(5, d["K"] + 1, 2):
        r = d[str(nu)]
        eo = {j: cx(r["expl"][j - 2]) + cx(r["outs"][j - 2]) for j in range(2, J)}
        g = RT.scaled_increments(to_seq(eo, J), 1, nu)
        M1, M2, M3, good = RT.window_test(g, J)
        ch, jm = RT.c_hat(g, nu, mp.mpf(r["xbar"]), J)
        late = M3 / mp.mpf(r["xlate"])
        print(f"| {nu} | {mp.nstr(ch, 4)} | {jm} | {mp.nstr(late, 4)} | {mp.nstr(M2 / M1, 3)}, {mp.nstr(M3 / M2, 3)} | "
              f"{'holds' if good else 'fails'} |")
        if good:
            v1.append((nu, ch))
            v2.append((nu, late))
    print(verdict_line("C_2'", v1))
    print(verdict_line("C_2' late", v2))
    return True


# ---------- the run

def main():
    if "--planted" in sys.argv:
        return planted()
    mech = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mechanism=")), None)
    if mech:
        return mechanism(mech)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    K = int(args[0]) if args else 7
    J = int(args[1]) if len(args) > 1 else 800
    dps = next((int(a.split("=", 1)[1]) for a in sys.argv if a.startswith("--dps=")), 60)
    dump = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--dump=")), None)
    rec = {"K": K, "J": J, "fit": RT.FIT, "dps": dps, "mutate": MUT}
    t0 = time.time()
    if RT.FIT == "phys" and RT.BASE is AF.Amp:
        raise SystemExit("--fit=phys needs amp_flint_par (drop --serial)")
    prec = 640 if RT.FIT == "phys" else 320
    A = RT.Seq(1.0, K, J, prec=prec, dps=dps, **({"fit": "phys"} if RT.FIT == "phys" else {}))
    A.run(verbose=False)
    print(f"amp_flint to order {K}, J = {J}, fit {RT.FIT}, dps {dps} [{time.time() - t0:.0f} s]", flush=True)
    ok = True
    xb, xl = {}, {}
    for mu in range(1, K - 1, 2):
        r, _ = A.envelope(mu)
        xb[mu], _, conv, xl[mu] = RT.envelope_stats(r, J)
    if abs(xb[1] - 1) > mp.mpf("1e-30"):
        print(f"X-bar_1 = {mp.nstr(xb[1], 20)} is not 1: the envelope code does not read the background")
        ok = False
    rows, trend_vals = {}, {"C2": [], "C2l": [], "Cr": [], "Crl": []}
    print("| ν | X-bar_{ν−2} | late env | worst sum/bar | worst lapse gap/bar | guard | total form | explicit form | "
          "M2/M1, M3/M2 (explicit) | C_2 | C_2 late | Cr_eff | Cr late | outside C | outside late | f_out | a_ν |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for nu in range(3, K + 1, 2):
        ys, invK, errs = A.R_seq(nu, nu)
        tot = {j: (ys[j - 1] - ys[j - 2]) * invK for j in range(2, J)}
        P, rad, chk, comp = real_parts(A, nu, J)
        tol, guard = {}, mp.mpf(0)
        floor = mp.mpf(10) ** (-(dps - 6))
        for j in range(2, J):
            rs = sum(rad[p][j] for p in PARTS)
            tol[j] = SUM_BAR * (rs + (errs[j - 1] + errs[j - 2]) * abs(invK) + floor * (abs(ys[j - 1]) + abs(ys[j - 2])) * abs(invK))
            guard = max(guard, rs / abs(tot[j]))
        r = analyse(P, tot, tol, nu, xb[nu - 2], xl[nu - 2], J)
        lap = max(chk.values())
        ok &= r["sum_ok"] and r["form"]["tot"] and guard <= GUARD and lap <= 1
        M = r["M"]["expl"]
        c2 = r["c"]["expl"][0] if r["form"]["expl"] else None
        c2l = r["clate"]["expl"] if r["form"]["expl"] else None
        cr, crl = r["c"]["intr"][0], r["clate"]["intr"]
        co = r["c"].get("outs", (None,))[0]
        col = r["clate"].get("outs")
        fmt = lambda x: "—" if x is None else mp.nstr(x, 4)
        print(f"| {nu} | {mp.nstr(xb[nu - 2], 4)} | {mp.nstr(xl[nu - 2], 4)} | {mp.nstr(r['sum_worst'], 3)} | {mp.nstr(lap, 3)} | "
              f"{mp.nstr(guard, 2)} | {'holds' if r['form']['tot'] else 'fails'} | "
              f"{'holds' if r['form']['expl'] else 'fails'} | {mp.nstr(M[1] / M[0], 3)}, {mp.nstr(M[2] / M[1], 3)} | "
              f"{fmt(c2)} | {fmt(c2l)} | {mp.nstr(cr, 4)} | {mp.nstr(crl, 4)} | {fmt(co)} | {fmt(col)} | "
              f"{mp.nstr(r['f_out'], 3)} | {mp.nstr(r['a_late'], 4)} |", flush=True)
        rows[nu] = r
        if dump:
            q = lambda z: [mp.nstr(z.real, 25), mp.nstr(z.imag, 25)]
            rec[str(nu)] = {"tot": [q(tot[j]) for j in range(2, J)], **{p: [q(P[p][j]) for j in range(2, J)] for p in PARTS},
                            **{"o_" + c: [q(AF.to_mp(comp[c][j])) for j in range(2, J)] for c in comp}, "xbar": mp.nstr(xb[nu - 2], 15), "xlate": mp.nstr(xl[nu - 2], 15),
                            "X": [q(AF.to_mp(row[A.H + nu - 2])) for row in A.d[nu - 2]]}
        if nu >= 5:
            if r["form"]["expl"]:
                trend_vals["C2"].append((nu, c2))
                trend_vals["C2l"].append((nu, c2l))
            trend_vals["Cr"].append((nu, cr))
            trend_vals["Crl"].append((nu, crl))
    print(f"[{time.time() - t0:.0f} s]")
    print()
    print("explicit part, window maxima of g = j^2 |expl_j| / nu and of j |expl_j| / nu (flat: an O(1/j) part survives);")
    print("C_2(J) and its late form are the same maxima as C_2 without the rule's condition (rule 9: a lower bound of any C_2")
    print("valid up to J, not a constant where the form fails)")
    print("| ν | M1 | M2 | M3 | flat M1' | M2' | M3' | M2'/M1', M3'/M2' | C_2(J) | C_2(J) late |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for nu, r in rows.items():
        M, F = r["M"]["expl"], r["flat"]
        print(f"| {nu} | {mp.nstr(M[0], 4)} | {mp.nstr(M[1], 4)} | {mp.nstr(M[2], 4)} | {mp.nstr(F[0], 4)} | {mp.nstr(F[1], 4)} | "
              f"{mp.nstr(F[2], 4)} | {mp.nstr(F[3], 3)}, {mp.nstr(F[4], 3)} | {mp.nstr(r['c']['expl'][0], 4)} | "
              f"{mp.nstr(r['clate']['expl'], 4)} |")
    print()
    print(verdict_line("C_2 (explicit, over X-bar)", trend_vals["C2"]))
    print(verdict_line("C_2 late (explicit, over the late envelope)", trend_vals["C2l"]))
    print(verdict_line("Cr_eff (interior, over X-bar)", trend_vals["Cr"]))
    print(verdict_line("Cr late (interior, over the late envelope)", trend_vals["Crl"]))
    worst = max((r["c"]["intr"][0] for nu, r in rows.items() if nu >= 5), default=0)
    print(f"largest Cr_eff over nu >= 5: {mp.nstr(worst, 4)} against the model's {CR_MODEL}: "
          f"{'within' if worst <= CR_MODEL else 'EXCEEDS'}")
    print(f"[{time.time() - t0:.0f} s]")
    if dump:
        import json
        with open(dump, "w") as fh:
            json.dump(rec, fh)
    return ok


if __name__ == "__main__":
    good = main()
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
