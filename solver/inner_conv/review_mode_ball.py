#!/usr/bin/env python3
"""review_mode_ball.py: an independent check of the head's ball arithmetic of proof/A_all_modes_cut.md section 9 (#361, P13), review in proof/A_all_modes_ball_review.md.

Own code. `planted`, `taylor` and `head` import none of mode_cut_ball.py, mode_cut.py, mode_tail.py, mode_second.py; `majorants` and `slack` import mode_cut and mode_tail (the float64 code under review, to take their sequences),
`omega` imports review_mode_tail.py. What it shares with them: the stored centre (a json file), python-flint 0.9.0 / FLINT 3.6.0, and the
equations of the head's entries (A_all.md section 1, A_all_modes_second.md section 1).  Where it differs from mode_cut_ball.py:
  matrices   own fields and entries in balls (c' = cY^2/4 in powers, Fourier products by acb_poly, window |nu| <= N), the same truncation of the fields to |mu| <= MF as the program under review
  steps      Taylor steps with a Cauchy remainder (|Phi(t)| <= exp(rho S(rho)) on the complex disc |t| <= rho, so |Phi_p| <= that / rho^p) instead of the majorant recursion exp(int alpha); another K and order
  product    the steps are multiplied in a balanced tree, not from left to right
  count      the characteristic polynomial of the ball monodromy (acb_mat.charpoly), the winding number of its midpoint along |z| = r (argument increments, a step is certified when the polynomial's
             variation over it is below its modulus, Bernstein), Rouche for the ball of coefficients; no Schur form
  resolvent  sup over |z| = r of |(z - M)^-1| = |adj(z - M)| / |p(z)| for the midpoint matrix: adj is a polynomial of degree n - 1 sampled at P points (balls), Bernstein between the samples;
             no Schur form, no Sylvester equation, no Neumann series
    review_mode_ball.py majorants CENTRE [--csv=FILE]            step 4: mode_tail's float64 series, entries and Gershgorin d against the same real expressions in balls
    review_mode_ball.py omega CENTRE --J=80 [--I0J=8.725 --delta=1.37e-20 --R=1.457e12]   step 5: the head's monodromy against omega (finite difference) and the bound of Lemma Omega
    review_mode_ball.py slack CENTRE --J=80 [--cache=IN.npz --out=OUT.npz --csv=FILE]   step 4: the data-slack matrix of H2 as the exact difference in balls, against the program's float64 one
Commands (--mutate=NAME makes the command's check exit 1):
    review_mode_ball.py planted [--n=10]                         planted truth for the count and the resolvent bound (a known matrix with 3 multipliers outside), exit 0
    review_mode_ball.py taylor CENTRE --J=8 --N=20 [--m=24]      the order-m step with the remainder against the order-(m+32) step (balls must overlap); mutation norem
    review_mode_ball.py head CENTRE --J=20 --N=41 --K=128 --m=44 --prec=160 [--theirs=DIR --theirsK=128] [--want=COUNT] [--load=M.txt] [--dump=M.txt] [--csv=FILE.csv] [--P=..]
                                                                 steps, monodromy, count, resolvent bound; against the step files of mode_cut_ball.py prop in DIR (parsed here, by file format only)
Tables written (solver/inner_conv/data/): review_mode_ball_head.csv (head --csv=...), review_mode_ball_majorants.csv (majorants --csv=...), review_mode_ball_omega.csv (omega --csv=...),
review_mode_ball_slack.csv (slack --csv=...), review_mode_ball_slack_runs.csv (mode_cut.py run, see slack), review_mode_ball_faults.csv (review_mode_ball_faults.py run --out=...).  The commands are in
proof/A_all_modes_ball_review.md section 8.  Needs python-flint; no 80-bit np.longdouble.  Run under nice, one process (OMP_NUM_THREADS=1).  Exit 0 when every check passes."""
import csv
import json
import math
import os
import sys
import time

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, ctx, fmpq, fmpz

KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
PREC = int(KW.get("prec", 160))
SAFE = 1 + 1e-9


def say(*a): print(*a, flush=True)


def fup(x):
    """float64 >= the arb x"""
    f = float(arb(x).upper()); return f * (1 + 2.3e-16) if f >= 0 else f * (1 - 2.3e-16)


def eye(n): return acb_mat(n, n, [acb(1) if i // n == i % n else acb(0) for i in range(n * n)])


def absmat(M):
    """float64 array of upper bounds of the moduli of the entries"""
    return np.array([fup(abs(x)) for x in M.entries()]).reshape(M.nrows(), M.ncols())


def fro(M): return math.sqrt(float((absmat(M) ** 2).sum())) * SAFE


def spec_up(M):
    A = absmat(M); return min(math.sqrt(float((A * A).sum())), math.sqrt(float(A.sum(0).max() * A.sum(1).max()))) * SAFE


# ---- the head from the equations -------------------------------------------------------------------------------------------------------------------------

class Fields:
    """Y, c, W, Z, G as lists over the power j of acb_poly in the harmonic (coefficient i is harmonic i - MF); products truncated to |mu| <= MF after every product, as the program under review does"""
    def __init__(s, path, JF, MF):
        d = json.load(open(path)); s.JF, s.MF, s.L = JF, MF, 2 * MF + 1; fr = d["rho"]; s.rho = arb(fmpq(*[int(x) for x in fr.split("/")])); s.om = arb(d["omega"]); rows = {}
        for r in d["Y"]:
            if r[0] <= JF: rows.setdefault(r[0], {})[r[1] + MF] = acb(r[2], r[3]) + acb(r[4], r[5])
        s.Y = [acb_poly([rows.get(j, {}).get(i, acb(0)) for i in range(s.L)]) for j in range(JF + 1)]
        Y2 = s.conv(s.Y, s.Y); c = [acb_poly([1]).left_shift(MF)]
        for j in range(1, JF + 1):
            acc = acb_poly()
            for a in range(j): acc = acc + s.mul(Y2[a], c[j - 1 - a])
            c.append(acc * (s.rho / (4 * j)))
        s.c = c; s.W = s.conv(c, s.Y); Z = []
        for j in range(JF):
            cf = s.W[j + 1].coeffs(); cf = cf + [acb(0)] * (s.L - len(cf))
            Z.append(acb_poly([cf[i] * (2 * (j + 1) / s.rho) / (acb(2 * j + 2) + acb(0, 1) * (i - MF) * s.om) for i in range(s.L)]))
        Z.append(acb_poly()); s.Z = Z; s.G = s.conv(c, Z)

    def mul(s, a, b): return (a * b).right_shift(s.MF).truncate(s.L)

    def conv(s, F, Gf):
        out = []
        for j in range(s.JF + 1):
            acc = acb_poly()
            for i in range(j + 1): acc = acc + s.mul(F[i], Gf[j - i])
            out.append(acc)
        return out


def head_entries(F, J, N):
    """the nonzero entries of the scaled head (rows h_0..h_J, k_0..k_J; k scaled by 1/s_j, s_j = sqrt(2(j+1)/rho)): dict (row, col) -> list of 2N+1 acb (harmonic nu = i - N)"""
    rho, MF, win = F.rho, F.MF, 2 * N + 1; n = J + 1; out = {}
    def window(p, sh=0): return p.right_shift(MF - N).truncate(win) if sh == 0 else p.right_shift(2 * MF - N).truncate(win)
    def coeffs(p): cf = p.coeffs(); return cf + [acb(0)] * (win - len(cf))
    sk = [(2 * (j + 1) / rho).sqrt() for j in range(n)]
    for j in range(n):
        for jp in range(j + 1):                                          # h_j <- k_jp : c_(j - jp)
            out[(j, n + jp)] = [x * sk[jp] for x in coeffs(window(F.c[j - jp]))]
        for jp in range(j):                                              # h_j <- h_jp : sum_a G_a Y_(d - a) rho / (2 (j - a)), d = j - 1 - jp
            d = j - 1 - jp; acc = acb_poly()
            for a in range(d + 1): acc = acc + window(F.G[a] * F.Y[d - a], 1) * (rho / (2 * (j - a)))
            out[(j, jp)] = coeffs(acc)
        for jp in range(min(j + 2, n)):                                  # k_j <- h_jp : (2 (j + 1) / rho) c_(j + 1 - jp) + sum_a W_a Y_b (j + 1) / (j + 1 - a), b = j - jp - a
            acc = window(F.c[j + 1 - jp]) * (2 * (j + 1) / rho)
            for a in range(j + 1):
                b = j - jp - a
                if b >= 0: acc = acc + window(F.W[a] * F.Y[b], 1) * (arb(j + 1) / (j + 1 - a))
            out[(n + j, jp)] = [x / sk[j] for x in coeffs(acc)]
    if MUT == "dropentry": out.pop((n + J - 1, J))
    return out


class Head:
    def __init__(s, path, J, N, MF=215):
        t0 = time.time(); s.F = F = Fields(path, J + 3, MF); s.J, s.N, s.n = J, N, 2 * (J + 1); s.D = [2 * j + 1 for j in range(J + 1)] + [2 * j + 2 for j in range(J + 1)]; ent = head_entries(F, J, N)
        keys = sorted(ent); cols = [q for q in range(2 * N + 1) if any(not (ent[k][q] == 0) for k in keys)]; s.nus = [q - N for q in cols]; s.keys = keys
        s.St = acb_mat(len(keys), len(cols), [ent[k][q] for k in keys for q in cols]); s.om = F.om; s.rho = F.rho
        say(f"head J={J} N={N} MF={MF}: n {s.n}, {len(keys)} entries, {len(cols)} harmonics, {time.time() - t0:.0f} s")

    def coefs(s, th0, m):
        """list of the matrices a_l, A(th0 + t) = sum_l a_l t^l"""
        I = acb(0, 1); rows = []
        for nu in s.nus:
            ph = (I * nu * th0).exp() / s.om; t = ph; r = []
            for l in range(m + 1): r.append(t); t = t * (I * nu) / (l + 1)
            rows.append(r)
        Wm = acb_mat(len(s.nus), m + 1, [x for r in rows for x in r]); P = s.St * Wm; n = s.n; res = []
        for l in range(m + 1):
            e = [acb(0)] * (n * n)
            for q, (i, k) in enumerate(s.keys): e[i * n + k] = P[q, l]
            if l == 0:
                for i in range(n): e[i * n + i] = e[i * n + i] - arb(s.D[i]) / s.om
            res.append(acb_mat(n, n, e))
        return res

    def harmonic_norms(s):
        A = absmat(s.St) ** 2; return [math.sqrt(float(A[:, q].sum())) * SAFE for q in range(A.shape[1])]


def cauchy_remainder(H, h, m, nrm):
    """sum_(p > m) |Phi_p| h^p <= M(rho) (h/rho)^(m+1) / (1 - h/rho), M(rho) = exp(rho S(rho)), S(rho) = (sum_nu |C_nu| e^(|nu| rho) + max D) / omega: on |t| <= rho the complex solution along each ray obeys
    |Phi(t)| <= exp(int |A|) (Gronwall), |A(th0 + t)| <= S(rho); Cauchy's estimate gives |Phi_p| <= M(rho) rho^-p.  Returns the least over rho = c h (c = 1.25 .. 40)"""
    best = None
    for cc in (1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40):
        rho = arb(h * cc); S = arb(0)
        for q, nu in enumerate(H.nus): S = S + arb(nrm[q]) * (abs(nu) * rho).exp()
        S = (S + max(H.D)) / H.om; M = (rho * S).exp(); rem = M * (arb(1) / cc) ** (m + 1) / (1 - arb(1) / cc); f = fup(rem)
        if best is None or f < best[0]: best = (f, cc)
    return best


def taylor_step(H, k, K, m, nrm=None, order_only=False):
    h = arb.pi() / K; th0 = arb.pi() * k / K; n = H.n; A = H.coefs(th0, m); nrm = nrm or H.harmonic_norms()
    eps = cauchy_remainder(H, float(h) * (1 + 1e-15), m, nrm)[0]
    if MUT == "norem": eps = 0.0
    Ph = [eye(n)]
    for p in range(m):
        S = A[0] * Ph[p]
        for l in range(1, p + 1): S = S + A[l] * Ph[p - l]
        Ph.append(S * (arb(1) / (p + 1)))
    T = Ph[0]; hp = arb(1)
    for p in range(1, m + 1): hp = hp * h; T = T + Ph[p] * hp
    if eps > 0: b = acb(arb(0, eps), arb(0, eps)); T = T + acb_mat(n, n, [b] * (n * n))
    return T, eps


def tree_product(steps):
    """steps[k] = Phi(s_(k+1), s_k); the product steps[K-1] ... steps[0] by a balanced tree"""
    if len(steps) == 1: return steps[0]
    mid = len(steps) // 2; return tree_product(steps[mid:]) * tree_product(steps[:mid])


def parse_mat(path):
    """a matrix file of mode_cut_ball.py dump_mat, parsed here: header 'r c prec', then per entry 're_mantissa re_exponent re_radius im_mantissa im_exponent im_radius'"""
    with open(path) as f:
        r, c, pr = [int(x) for x in f.readline().split()]; ents = []
        for line in f:
            t = line.split(); parts = []
            for i in (0, 3):
                y = arb((fmpz(t[i]), fmpz(t[i + 1])))
                if float(t[i + 2]) != 0: y = y + arb(0, float(t[i + 2]))
                parts.append(y)
            ents.append(acb(parts[0], parts[1]))
    return acb_mat(r, c, ents)


def dump_mat(M, path):
    with open(path + ".tmp", "w") as f:
        f.write(f"{M.nrows()} {M.ncols()} {ctx.prec}\n")
        for x in M.entries():
            t = []
            for y in (x.real, x.imag):
                m, e = y.mid().man_exp(); t += [str(m), str(e), repr(fup(y.rad()) if y.rad() != 0 else 0.0)]
            f.write(" ".join(t) + "\n")
    os.replace(path + ".tmp", path)


def max_radius(M):
    r = 0.0
    for x in M.entries(): r = max(r, fup(x.real.rad()), fup(x.imag.rad()))
    return r


def rad_fro(M):
    t = 0.0
    for x in M.entries(): a, b = fup(x.real.rad()), fup(x.imag.rad()); t += a * a + b * b
    return math.sqrt(t) * SAFE


# ---- the count: winding number of the characteristic polynomial ------------------------------------------------------------------------------------------------

def poly_eval_mid(coef, z):
    """Horner for the point polynomial (complex balls with zero radius coefficients), z an acb"""
    acc = acb(0)
    for c in reversed(coef): acc = acc * z + c
    return acc


def count_outside(Mb, r, Pf=None):
    """the number of eigenvalues, with multiplicity, of every matrix in the ball matrix Mb that lie outside |z| = r.  p_M'(z) = det(z - M') is a polynomial of degree n for each matrix M' in the ball;
    at P nodes z_k of the circle B_k = det(z_k - Mb) (acb_mat.det of the ball matrix) contains p_M'(z_k) for every M'.  Bernstein (|p'| <= n sup|p| on the circle, an analytic polynomial) gives sup|p_M'| <=
    S = max_k |B_k|upper / (1 - pi n / P), and over an arc of half-width pi r / P ... the variation of p_M' is at most (pi / P) n S.  If |B_k| lower > that variation at every node, no p_M' vanishes on the circle, and
    the path M'(t) = mid + t (M' - mid) inside the ball keeps the winding number: it is that of the midpoint matrix, from the argument increments of the node values (each arc's values stay in a disc round p(z_k) that
    excludes 0, so the increment is the principal argument of the quotient).  The count is n minus the winding number (the number of roots inside).  P doubles from --Pw until certified.  Returns (count, details) or (None, why)"""
    n = Mb.nrows(); I = eye(n); rk = arb(r) if not isinstance(r, arb) else r; two = 2 * arb.pi(); P = Pf or int(KW.get("Pw", max(1024, 32 * n))); Pmax = int(KW.get("Pmax", 64000)); why = ""
    while P <= Pmax:
        vals = []
        for k in range(P): vals.append((I * (acb(rk) * (acb(0, 1) * two * k / P).exp()) - Mb).det())
        lo = np.array([float(abs(v).lower()) for v in vals]); up = np.array([fup(abs(v)) for v in vals]); rad = np.array([fup(v.real.rad() + v.imag.rad()) for v in vals])
        if 1 - math.pi * n / P <= 0.5: P *= 2; continue
        S = up.max() / (1 - math.pi * n / P); var = math.pi / P * n * S * SAFE; why = f"P = {P}: variation {var:.3e}, smallest |det| lower {lo.min():.3e}, largest ball radius / modulus {(rad / np.maximum(lo, 1e-300)).max():.1e}"
        if (lo > var).all() and (rad < 1e-3 * lo).all():
            ang = np.array([complex(float(v.real.mid()), float(v.imag.mid())) for v in vals]); inc = np.angle(np.roll(ang, -1) / ang); w = float(inc.sum() / (2 * math.pi)); wind = round(w)
            if abs(w - wind) > 1e-6: return None, f"winding number not an integer: {w}"
            return n - wind, dict(winding=wind, P=P, min_det=float(lo.min()), sup_det=S, variation=var, max_rad_over_mod=float((rad / lo).max()))
        P *= 2
    return None, "increments not certified: " + why


# ---- the resolvent: adjugate sampled, Bernstein ------------------------------------------------------------------------------------------------------------

def exact_charpoly(M0, r):
    """the characteristic polynomial of the exact matrix M0 with coefficient balls whose radii (summed against r^k) are below 1e-25: the working precision doubles from 400 bits until then (the coefficients are of size 1e13 and the first steps lose digits)"""
    old = ctx.prec; pc = max(old, 400)
    while True:
        ctx.prec = pc; cf = M0.charpoly().coeffs(); tot = sum(float(arb(c.real.rad()) * r ** k) + float(arb(c.imag.rad()) * r ** k) for k, c in enumerate(cf))
        if tot < 1e-25 or pc > 6000: break
        pc *= 2
    ctx.prec = old; return cf


def resolvent_bound(M0, r, Pa=None, q=64):
    """upper bound of sup over |z| = r of |(z - M0)^-1|_2 for the exact matrix M0 (an acb_mat with zero radii).  adj(z - M0) = p(z) (z - M0)^-1 is a polynomial of degree n - 1: at P_a nodes it is computed
    in balls; on the arc of node k, |adj(z)| <= |adj_k| + (pi / P_a)(n - 1) S_adj (Bernstein: |d adj / d phi| <= (n - 1) sup |adj|, S_adj = max_k |adj_k| / (1 - pi (n - 1) / P_a)), and |p(z)| >= min over
    q P_a finer samples of the arc - (pi / (q P_a)) n S_p.  Returns (bound, the largest node value of |R|, the sampled lower reference)"""
    n = M0.nrows(); Pa = Pa or 24 * n; r_ = arb(r) if not isinstance(r, arb) else r; cf = exact_charpoly(M0, r_); I = eye(n); two = 2 * arb.pi(); adj = []; pk = []
    for k in range(Pa):
        z = acb(r_) * (acb(0, 1) * two * k / Pa).exp(); X = (I * z - M0).inv(); pz = poly_eval_mid(cf, z); pk.append(pz); adj.append(fro(X * pz))
    adj = np.array(adj); Sadj = adj.max() / (1 - math.pi * (n - 1) / Pa); eta_a = math.pi / Pa * (n - 1) * Sadj * SAFE
    Pf = Pa * q; fine = []
    for k in range(Pf):
        z = acb(r_) * (acb(0, 1) * two * k / Pf).exp(); fine.append(float(abs(poly_eval_mid(cf, z)).lower()))
    fine = np.array(fine); Sp = max(fup(abs(poly_eval_mid(cf, acb(r_) * (acb(0, 1) * two * k / Pa).exp()))) for k in range(Pa)) / (1 - math.pi * n / Pa); eta_p = math.pi / Pf * n * Sp * SAFE
    worst = 0.0
    for k in range(Pa):
        lo = fine[k * q:(k + 1) * q + 1] if k < Pa - 1 else np.concatenate([fine[k * q:], fine[:1]]); pm = lo.min() - eta_p
        if not pm > 0: return None, f"|p| is not bounded below on arc {k}: min {lo.min():.3e}, allowance {eta_p:.3e}", None
        worst = max(worst, (adj[k] + eta_a) / pm)
    return worst * SAFE, float(max(adj[k] / max(fine[k * q], 1e-300) for k in range(Pa))), Sp


# ---- commands ---------------------------------------------------------------------------------------------------------------------------------------------------

def cmd_head(path):
    J, N, K, m = int(KW["J"]), int(KW["N"]), int(KW["K"]), int(KW["m"]); ctx.prec = PREC; t0 = time.time(); ok = True
    if "load" in KW: M = parse_mat(KW["load"]); H = None; epss = [float("nan")]; om = arb(json.load(open(path))["omega"]); ctx.prec = PREC
    else:
        H = Head(path, J, N, int(KW.get("MF", 215))); nrm = H.harmonic_norms(); steps = []; epss = []
        for k in range(K): S, e = taylor_step(H, k, K, m, nrm); steps.append(S); epss.append(e)
        say(f"steps: K {K}, order {m}, Cauchy remainder per step {epss[0]:.2e}  ({time.time() - t0:.0f} s)"); M = tree_product(steps); om = H.om
        if "dump" in KW: dump_mat(M, KW["dump"])
    mr = max_radius(M); fr = rad_fro(M); A = absmat(M)
    say(f"monodromy |M|_F {np.linalg.norm(A):.4e}, max entry radius {mr:.2e}, Frobenius radius {fr:.2e}  ({time.time() - t0:.0f} s)"); r = (-arb("0.1") * arb.pi() / om).exp(); row = dict(J=J, N=N, K=K, m=m, prec=PREC, rem=epss[0], radius_max=mr, radius_fro=fr)
    if MUT == "circle":                                                                      # a circle just outside the smallest multiplier that is outside: the count drops by one or more
        w = np.abs(np.linalg.eigvals(np.array([complex(float(x.real.mid()), float(x.imag.mid())) for x in M.entries()]).reshape(M.nrows(), M.ncols()))); r = arb(1.01 * float(w[w > float(r.mid())].min()))
    cnt, det = count_outside(M, r); say(f"count outside |z| = {float(r.mid()):.5f}: {cnt}  {det}  ({time.time() - t0:.0f} s)"); row["count"] = cnt if cnt is not None else -1
    ok &= cnt is not None
    if "want" in KW: ok &= (cnt == int(KW["want"])); say(f"  wanted count {KW['want']}: {'ok' if cnt == int(KW['want']) else 'DIFFERS'}")
    M0 = M.mid(); Pa = int(KW["P"]) if "P" in KW else None; rb, ref, Sp = resolvent_bound(M0, r, Pa); say(f"sup |R| <= {rb}  (largest node value of adj/|p| {ref}; sup|p| {Sp})  ({time.time() - t0:.0f} s)")
    if MUT == "halveR" and rb: rb = rb / 2
    row["Rbound"] = rb if rb else -1; row["Rnode"] = ref if ref else -1; ok &= bool(rb) and rb >= ref * (1 - 1e-9)
    if "theirs" in KW:
        d = KW["theirs"]; KT = int(KW["theirsK"]); Th = [parse_mat(os.path.join(d, f"step_{k:04d}.txt")) for k in range(KT)]; ctx.prec = PREC + 64; Mt = tree_product(Th); ctx.prec = PREC
        ov = M.overlaps(Mt); dm = max(float(abs(a.real.mid() - b.real.mid()).upper()) for a, b in zip(M.entries(), Mt.entries())); rt = max_radius(Mt)
        say(f"theirs: {KT} steps from {d}; monodromy max entry radius {rt:.2e}; balls overlap: {ov}; largest midpoint difference (real parts) {dm:.2e}"); ok &= bool(ov); row.update(theirs_radius=rt, overlap=int(ov), mid_diff=dm)
        ct, dt = count_outside(Mt, r); say(f"count of their monodromy by the same code: {ct}"); row["count_theirs"] = ct if ct is not None else -1; ok &= (ct == cnt)
        if "float" in KW: pass
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(list(row.keys()))
            w.writerow([(f"{v:.6e}" if isinstance(v, float) else v) for v in row.values()])
    say(("PASS" if ok else "FAIL") + " head" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_taylor(path):
    J, N, m = int(KW.get("J", 8)), int(KW.get("N", 20)), int(KW.get("m", 24)); K = int(KW.get("K", 64)); ctx.prec = int(KW.get("prec", 160)); H = Head(path, J, N); nrm = H.harmonic_norms(); ok = True
    for k in (0, K // 2, K - 1):
        lo, e1 = taylor_step(H, k, K, m, nrm); mut = globals()["MUT"]; globals()["MUT"] = ""; hi, e2 = taylor_step(H, k, K, m + 32, nrm); globals()["MUT"] = mut
        good = lo.overlaps(hi); ok &= good; say(f"  step {k}: order {m} (remainder {e1:.1e}, radius {max_radius(lo):.1e}) against order {m + 32} (remainder {e2:.1e}): {'overlap' if good else 'DISJOINT'}")
    say(("PASS" if ok else "FAIL") + " taylor" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_planted():
    """a non-normal matrix with known eigenvalues (3 outside |z| = 0.9279, one of them 1.00 close to the circle, the rest inside) and a big off-diagonal coupling: count and resolvent bound against the truth (float64 eigenvalues;
    the sup of |R| sampled at 4000 points is a lower bound of the sup).  A second (triangular) matrix with one eigenvalue on the circle to 1e-16 must be refused"""
    n = int(KW.get("n", 10)); ctx.prec = 200; rng = np.random.default_rng(5); r = arb("0.9279"); ok = True
    ev = np.array([1.0, 2.0 + 1.1j, 2.0 - 1.1j] + list(rng.uniform(-0.45, 0.45, n - 3))); T = np.diag(ev).astype(complex)
    for i in range(n):
        for j in range(i + 1, n): T[i, j] = 300.0 * rng.standard_normal() * (0.3 ** (j - i))
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))); Mf = Q @ T @ Q.conj().T
    Mb = acb_mat(n, n, [acb(float(z.real), float(z.imag)) for z in Mf.ravel()]); cnt, det = count_outside(Mb, r, Pf=int(KW.get("Pw", 20000))); truth = int((np.abs(np.linalg.eigvals(Mf)) > 0.9279).sum())
    say(f"count outside: {cnt} (float64 eigenvalues: {truth})  {det}"); ok &= (cnt == truth == 3)
    rb, ref, Sp = resolvent_bound(Mb, r); zs = 0.9279 * np.exp(2j * np.pi * np.arange(4000) / 4000); lo = max(np.linalg.norm(np.linalg.inv(z * np.eye(n) - Mf), 2) for z in zs[::4])
    say(f"sup |R|: bound {rb:.4e}, sampled lower reference {lo:.4e}, ratio {rb / lo:.2f}"); ok &= (rb >= lo * 0.999 and rb <= 1e4 * lo)
    if MUT == "halveR": ok &= (rb / 2 >= lo * 0.999)
    ev2 = ev.copy(); ev2[3] = 0.9279 * np.exp(0.3j); T2 = T.copy(); T2[np.arange(n), np.arange(n)] = ev2; M2 = T2
    Mb2 = acb_mat(n, n, [acb(float(z.real), float(z.imag)) for z in M2.ravel()]); c2, d2 = count_outside(Mb2, r, Pf=int(KW.get("Pw", 20000))); say(f"eigenvalue on the circle: count {c2} ({d2 if c2 is None else ''}): {'refused' if c2 is None else 'ACCEPTED'}"); ok &= c2 is None
    say(("PASS" if ok else "FAIL") + " planted" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- the float64 majorants of mode_tail.py, recomputed in balls ----------------------------------------------------------------------------------------------

def _mt_modules(path):
    """mode_cut.py's import of mode_second and mode_tail with the settings of mode_cut_ball.sh (H2 radius 1.37e-20, H3 decay 0.8, tail times 2e4); only this command uses them (the float64 code under review)"""
    here = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["mode_cut.py", "--abs=1.37e-20", "--q=0.8", "--tailmult=2e4", "--kappa=1e-4", "--JM=128", "--NUc=90", "--nth=1280", "--sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6"]; sys.path.insert(0, here)
    import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1)); return mc, ms, mt, rho, om, F, MF, JF


def series_exact(Yp, rho):
    """series_maj of mode_tail without the factors 1 + 1e-12, in balls (rho the exact 1/36): the cancellation-free majorants of c, W, Z, G from the float64 sequence Yp taken as exact"""
    n = len(Yp); Y = [arb(float(v)) for v in Yp]; conv = lambda a, b: [sum((a[i] * b[k - i] for i in range(k + 1)), arb(0)) for k in range(n)]
    E = [x * arb(0.5) for x in conv(Y, Y)]; c = [arb(1)]
    for j in range(1, n): c.append(rho / (2 * j) * sum((E[i] * c[j - 1 - i] for i in range(j)), arb(0)))
    W = conv(c, Y); Z = [W[j + 1] / rho for j in range(n - 1)] + [arb(0)]; G = conv(c, Z); return dict(Y=Y, c=c, W=W, Z=Z, G=G)


def entries_exact(S, rho, nb):
    """mode_tail.entries without the factors 1 + 1e-12: the three nonnegative matrices B00, B01, B10 in balls (object arrays), S a dict of sequences (floats, taken as exact or arbs)"""
    cv = lambda k: [x if isinstance(x, arb) else arb(float(x)) for x in S[k][:nb + 2]]; Y, c, W, G = cv("Y"), cv("c"), cv("W"), cv("G"); s = [(arb(2 * (j + 1)) / rho).sqrt() for j in range(nb + 2)]
    B00 = np.full((nb + 1, nb + 1), arb(0), dtype=object); B01 = np.full((nb + 1, nb + 1), arb(0), dtype=object); B10 = np.full((nb + 1, nb + 2), arb(0), dtype=object)
    for j in range(nb + 1):
        for d in range(j):
            acc = arb(0)
            for a in range(d + 1): acc += rho / (2 * (j - a)) * G[a] * Y[d - a]
            B00[j, j - 1 - d] = acc
        for jp in range(j + 1):
            B01[j, jp] = c[j - jp] * s[jp]; acc = c[j + 1 - jp]
            for a in range(j - jp + 1): acc += rho / (2 * (j + 1 - a)) * W[a] * Y[j - jp - a]
            B10[j, jp] = s[j] * acc
        B10[j, j + 1] = s[j] * c[0]
    return B00, B01, B10

def tail_d_exact(S, rho, om, amax, adot, Jc, JM, ns):
    """mode_tail.tail_terms's d (the Gershgorin bound of the largest eigenvalue of the weighted tail block) as the real expression, in balls, from the float64 sequences taken as exact (no factors 1 + 1e-12)"""
    cv = lambda k: [arb(float(x)) for x in S[k]]; Ch, Wh, Yh, Gh = cv("c"), cv("W"), cv("Y"), cv("G"); ar = range(ns); Cl = sum(Ch, arb(0)); Yw = sum(Yh, arb(0)); Gw = sum(Gh, arb(0)); Ww = sum(Wh, arb(0))
    Cu = lambda jj: sum((Ch[a] * (1 + arb(a) / (2 * (jj + 1))) for a in ar), arb(0)); best = None; ewl = [(amax * (a + 1)).exp() for a in range(ns + 1)]
    for jj in range(JM + 1, ns):
        sl = (arb(2 * (jj + 1)) / rho).sqrt(); ga = sum((Gh[a] * ewl[a] / (jj - a) for a in range(jj)), arb(0)); wa = sum((Wh[a] / (jj + 1 - a) for a in range(jj + 1)), arb(0))
        Rh = (rho / 2 * Yw * ga + sl * Cl + sl * Cu(jj) + rho / 2 * Gw * Yw / (jj + 1) + sl * rho / (2 * (jj + 1)) * Ww * Yw * (1 + arb(1) / (jj + 1)) * 2) / 2; Rk = sl * (Cl + Cl + rho / 2 * Yw * wa) / 2
        f1 = -(2 * arb(jj) + 1) / om + adot * Jc + Rh / om; f2 = -(2 * arb(jj) + 2) / om + adot * Jc + Rk / om
        for f in (f1, f2):
            if best is None or float(f.upper()) > float(best.upper()): best = f
    return best


def cmd_majorants(path):
    """step 4: how far the float64 majorants of mode_tail.py are above the same real expressions evaluated in balls.  (1) series_maj at sigma 0 and 0.6: the smallest ratio float64 / exact over all powers (the program
    multiplies by 1 + 1e-12 per operation; a ratio below 1 would be a violation).  (2) entries at nb = 128 for the sigma-weighted totals: the same ratio.  (3) the matrix beyond |nu| = N (least over sigma of
    exp(-sigma (N + 1)) times the entries) and the data slack, float64 against balls: 2-norms and the entries below the exact one.  Needs the float64 modules of mode_cut/mode_tail (this command only)"""
    ctx.prec = 200; t0 = time.time(); mc, ms, mt, rho, om, F, MF, JF = _mt_modules(path); r_ = arb(fmpq(1, 36)); n = mt.JE + 1; ok = True; rows = []; N = int(KW.get("N", 101)); nb = int(KW.get("nb", 128)); INF = mt.INF
    def ratio(fl, ex):
        r = [float(f) / float(arb(e).lower()) for f, e in zip(fl, ex) if float(arb(e).lower()) > 1e-300]; return min(r) if r else float("nan")
    for sg in (0.0, 0.6):
        tot, Ym, sto = mt.sequences(F, MF, JF, rho, sg, n); ex = series_exact(Ym["Y"][:nb + 3], r_); lim = JF - 3
        for k in ("c", "W", "Z", "G"):
            rr = ratio(Ym[k][:lim], ex[k][:lim]); rows.append(dict(item=f"series_maj sigma {sg}", quantity=k, value=rr - 1)); ok &= rr >= 1
            say(f"  series_maj sigma {sg}: {k}: smallest float64 / exact - 1 = {rr - 1:+.2e} over powers 0..{lim - 1}")
    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; Ssig = {sg: mt.sequences(F, MF, JF, rho, sg, n)[0] for sg in mt.SIGMAS}; best = None; exB = {}
    for sg in (0.4, 0.6):
        fl = mt.entries(Ssig[sg], rho, nb); ex = entries_exact(Ssig[sg], r_, nb); lo = 1e9
        for a, b in zip(fl, ex):
            lo = min(lo, min(float(x) / float(arb(y).lower()) for x, y in zip(a.ravel(), b.ravel()) if float(arb(y).lower()) > 1e-300))
        rows.append(dict(item=f"entries sigma {sg}", quantity="min float64/exact - 1", value=lo - 1)); ok &= lo >= 1; say(f"  entries (nb = {nb}) with the sigma = {sg} totals: smallest float64 / exact - 1 = {lo - 1:+.2e}"); exB[sg] = ex

    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; om_lo = om * (1 - 1e-12) - mt.EPS; af = 0.2; Jc = 81; adot = af / math.pi; ns = len(tot["c"])
    d_float = mt.tail_terms(tot, rho, om_lo, 0.0, af, adot, Jc)[1]; d_ex = tail_d_exact(tot, r_, arb(om_lo), arb(af), arb(adot), Jc, mt.JM, ns); rows.append(dict(item="tail d (Gershgorin)", quantity="float64 - exact (a larger float64 d is safe)", value=d_float - float(d_ex.upper())))
    say(f"  Gershgorin d of the weighted tail block (a_f 0.2, Jc 81): float64 {d_float:.13f}, balls {d_ex.str(15)}; float64 minus the exact upper end {d_float - float(d_ex.upper()):+.2e} (the program adds no factor to d)"); ok &= abs(d_float - float(d_ex.mid())) < 1e-9
    say(f"  ({time.time() - t0:.0f} s)")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["item", "quantity", "value"])
            for r in rows: w.writerow([r["item"], r["quantity"], f"{r['value']:.6e}"])
    if MUT == "majorants": ok = False
    say(("PASS" if ok else "FAIL") + " majorants" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_omega(path):
    """step 5(a), Lemma Omega: with the fields fixed and omega' for the explicit factor 1/omega' in A = (C(theta) - D)/omega', the head's monodromy obeys dM/d(1/omega) = int Phi(pi, s) (C - D)(s) Phi(s, 0) ds, so
    |M(omega') - M(omega)| <= pi |1/omega' - 1/omega| (sum_nu |C_nu| + max D) e^(I0J), I0J = the head's integral of the log norm (|Phi(t, s)| <= exp(int_s^t mu)); a term |R| times this joins a_dat.  Here the derivative is
    measured by a finite difference of float64 Taylor monodromies (review_mode_tail.py's code, imported by this command only) at J = --J, N = 60 harmonics, and compared with the bound (I0J = --I0J, 8.725 from the
    profile of mode_cut_ball.py); the radius --delta of the certificate (1.37e-20) gives the term.  --mutate=scale divides the bound by 1e3 (the check must fail)"""
    here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sv = sys.argv; sys.argv = ["x", "--P=512"]; import review_mode_tail as r; sys.argv = sv
    J = int(KW.get("J", 40)); I0J = float(KW.get("I0J", 8.725)); delta = float(KW.get("delta", 1.37e-20)); Rn = float(KW.get("R", 1.457e12)); rho, om, Yc, MF = r.load_centre(path); Yv = np.zeros((131, r.P), complex); Yv[:131] = r.to_grid(Yc, MF).T
    Fx = r.series_fields(Yv.T.copy(), rho, om, MF); nb = J + 1; nus, Lam = r.head_system(Fx, rho, om, nb, 60); D = r.diagD(nb); eps = 1e-6; M0 = r.monodromy(Lam, nus, D, om, 64, K=26); M1 = r.monodromy(Lam, nus, D, om * (1 + eps), 64, K=26)
    dm = float(np.linalg.norm((M1 - M0) / (om * eps), 2)); S = float(sum(np.linalg.norm(L, 2) for L in Lam)) + float(D.max()); bnd = math.pi * S * math.exp(I0J) / om ** 2 * (1e-3 if MUT == "scale" else 1.0)
    say(f"J = {J}: measured |dM/d omega| {dm:.4e}; bound pi (sum |C_nu| + max D) e^I0J / omega^2 = {bnd:.4e} (sum {S:.1f}, I0J {I0J}); ratio {bnd / dm:.1f}")
    say(f"|M(omega + delta) - M(omega)| <= {bnd * delta:.3e} for delta = {delta:.3g} (measured {dm * delta:.2e}); times |R| = {Rn:.3e}: a_omega <= {bnd * delta * Rn:.3e} (measured {dm * delta * Rn:.2e})"); ok = bnd >= dm
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["J", "I0J", "measured_dM_domega", "bound_dM_domega", "delta", "R", "a_omega_bound", "a_omega_measured"])
            w.writerow([J, I0J, f"{dm:.6e}", f"{bnd:.6e}", f"{delta:.3g}", f"{Rn:.4e}", f"{bnd * delta * Rn:.6e}", f"{dm * delta * Rn:.6e}"])
    say(("PASS" if ok else "FAIL") + " omega" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def entries_delta(S, Dl, rho, nb, INF):
    """the proposed fix of F1: the change of mode_tail.entries when the sequences S (Y, c, W, G) get the slack Dl, made from nonnegative terms only (no subtraction): the entries are linear in c and bilinear in (G, Y) and (W, Y), so
    P(S + Dl) - P(S) = P(Dl; c) + (G dY + dG Y + dG dY) ...  Returns B00, B01, B10 as float64 arrays of the same shapes as mode_tail.entries"""
    Y, c, W, G = S["Y"], S["c"], S["W"], S["G"]; dY, dc, dW, dG = Dl["Y"], Dl["c"], Dl["W"], Dl["G"]; s = np.sqrt(2 * (np.arange(nb + 2) + 1) / rho)
    B00 = np.zeros((nb + 1, nb + 1)); B01 = np.zeros((nb + 1, nb + 1)); B10 = np.zeros((nb + 1, nb + 2))
    for j in range(nb + 1):
        w = rho / (2 * (j - np.arange(j))) if j else np.zeros(0)
        for d in range(j): B00[j, j - 1 - d] = np.dot(w[:d + 1] * (G[:d + 1] * dY[d::-1][:d + 1] + dG[:d + 1] * Y[d::-1][:d + 1] + dG[:d + 1] * dY[d::-1][:d + 1]), np.ones(d + 1))
        w2 = rho / (2 * (j + 1 - np.arange(j + 1)))
        for jp in range(j + 1):
            k = j - jp; B01[j, jp] = dc[j - jp] * s[jp]
            B10[j, jp] = s[j] * (dc[j + 1 - jp] + np.dot(w2[:k + 1], W[:k + 1] * dY[k::-1][:k + 1] + dW[:k + 1] * Y[k::-1][:k + 1] + dW[:k + 1] * dY[k::-1][:k + 1]))
    return B00 * INF, B01 * INF, B10 * INF


def cmd_slack(path):
    """step 4, the data slack: mode_cut_ball.py takes the slack matrix of H2 as max(entries(tot) - entries(sto), 0) in float64, tot = sto + slack series.  The slack series is 1.4e-20 per power and the stored sums at powers
    below about 60 are 1e-4 and more, so the float64 sum tot = out + dl leaves them unchanged and the matrix is zero where the slack acts at low powers (and ulp noise at high powers).  Here the matrix is the exact
    difference, in balls, of the entry majorants made from sto + dl and from sto (the factor 1 + 1e-12 of mode_tail kept).  Prints both 2-norms on the head J and writes (--cache=IN.npz --out=OUT.npz) a copy of the
    profile cache of mode_cut.py logprofile with sl_J and slk_J replaced, which `mode_cut.py run CENTRE OUT.npz --Ns=101 --Nmax=101 --K=400` turns into a_dat (float64 pipeline, J = 80: 2.2e-4 with the program's matrix,
    1.1e-3 with this one).  --mutate=nodl drops the slack series (the exact matrix is then 0 and the command exits 1).  The three a_dat rows (program's matrix, this one, zero) are in data/review_mode_ball_slack_runs.csv, written by `mode_cut.py run CENTRE CACHE.npz --Ns=101 --Nmax=101 --K=400 --label=NAME --out=data/review_mode_ball_slack_runs.csv` for the three caches"""
    ctx.prec = 200; t0 = time.time(); mc, ms, mt, rho, om, F, MF, JF = _mt_modules(path); r_ = arb(fmpq(1, 36)); n = mt.JE + 1; J = int(KW.get("J", 80)); nb = mt.JM + 1; om_lo = om * (1 - 1e-12) - mt.EPS; INF = mt.INF
    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; dl = mt.slack_series(sto["Y"], dict(c=sto["c"], Z=sto["Z"]), rho)
    if MUT == "nodl": dl = {k: np.zeros_like(v) for k, v in dl.items()}
    e1 = mt.entries(tot, rho, mt.JM); e0 = mt.entries(sto, rho, mt.JM); slk = mt.block_matrix(*[np.maximum(x - y, 0) for x, y in zip(e1, e0)], nb)
    S0 = {k: [arb(float(v)) for v in sto[k][:nb + 2]] for k in "YcWG"}; S1 = {k: [arb(float(sto[k][i])) + arb(float(dl[k][i])) for i in range(nb + 2)] for k in "YcWG"}
    b0 = entries_exact(S0, r_, mt.JM); b1 = entries_exact(S1, r_, mt.JM); ex = [np.array([[float((x - y).upper()) * INF for x, y in zip(a, b)] for a, b in zip(p, q)]) for p, q in zip(b1, b0)]; slx = mt.block_matrix(*ex, nb)
    ix = np.concatenate([np.arange(J + 1), nb + np.arange(J + 1)]); sp = slk[np.ix_(ix, ix)] / om_lo; si = slx[np.ix_(ix, ix)] / om_lo; npro, nint = float(np.linalg.norm(sp, 2)), float(np.linalg.norm(si, 2)); lowp = np.concatenate([np.arange(20), nb + np.arange(20)])
    dl_ = entries_delta(sto, dl, rho, mt.JM, INF); sf = mt.block_matrix(*dl_, nb); good = bool((sf >= slx * (1 - 1e-9) - 1e-50).all()); rat = float((sf[slx > 0] / slx[slx > 0]).max()); rmin = float((sf[slx > 0] / slx[slx > 0]).min()); nbad = int((sf < slx * (1 - 1e-9) - 1e-50).sum())
    say(f"proposed fix (entries_delta, nonnegative terms): at or above the exact matrix in every entry: {good}; largest ratio {rat:.6f}, smallest {rmin:.6f}, entries below {nbad}"); bad = np.argwhere(sf < slx * (1 - 1e-9) - 1e-50); say(f"  first bad entries {bad[:4].tolist()} exact {[float(slx[i, j]) for i, j in bad[:4]]} delta {[float(sf[i, j]) for i, j in bad[:4]]}")
    say(f"head J = {J}: 2-norm of the slack matrix / omega: program's (float64 difference) {npro:.3e}, exact difference in balls {nint:.3e}; entries zero in the program's and positive in the exact: {int(((sp == 0) & (si > 0)).sum())} of {int((si > 0).sum())}; layers below 20: largest program {slk[np.ix_(lowp, lowp)].max():.2e}, exact {slx[np.ix_(lowp, lowp)].max():.2e}  ({time.time() - t0:.0f} s)")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["J", "norm_program", "norm_exact", "entries_zero_in_program_positive_exact", "entries_positive_exact"])
            w.writerow([J, f"{npro:.6e}", f"{nint:.6e}", int(((sp == 0) & (si > 0)).sum()), int((si > 0).sum())])
    if "cache" in KW and "out" in KW:
        c = dict(np.load(KW["cache"])); sl = si; c[f"sl_{J}"] = sl * (1 + 1e-6); c[f"slk_{J}"] = np.array([float(np.linalg.norm(sl, 2)) * (1 + 1e-6)]); np.savez(KW["out"], **c); say(f"cache written to {KW['out']}")
    ok = nint > 1e-30 and good; say(("PASS" if ok else "FAIL") + " slack" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def main():
    if not ARGS: print(__doc__); return 2
    c = ARGS[0]
    if c == "planted": return cmd_planted()
    if c == "taylor": return cmd_taylor(ARGS[1])
    if c == "head": return cmd_head(ARGS[1])
    if c == "majorants": return cmd_majorants(ARGS[1])
    if c == "omega": return cmd_omega(ARGS[1])
    if c == "slack": return cmd_slack(ARGS[1])
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
