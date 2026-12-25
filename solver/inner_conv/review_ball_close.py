#!/usr/bin/env python3
"""review_ball_close.py: an independent check of the closing lemmas of proof/A_all_modes_cut.md (#361, P13), review of proof/A_all_modes_cut_review2.md.

Code written for the review; it shares with mode_cut.py only the centre file (centre_36_m131.json) and, in `tailw` and `lemmaE` (marked), read-only imports of mode_tail.py / mode_cut.py.
Python-flint (arb/acb) 0.9.0.

    review_ball_close.py fields CENTRE --out=FILE.json [--M=300 --JE=500 --prec=160]
        the centre's fields c, W, Z, G in balls to the power JE: per power the l1 norm of the harmonics (all harmonics up to M kept, the rest carried as an l1 remainder
        of every coefficient, no truncation without a bound), and the residual rows of Y - A G.  Cached for `h2x`.
    review_ball_close.py h2x CENTRE FILE.json --abs=1.37e-20 [--x=1.25 --J=110 --csv=data/review_ball_close_h2x.csv]
        Lemma H2x redone: the contraction constants theta_hh, theta_low of the map Theta on the rows >= J in the norm sum |f| x^j, in balls, from my own derivation
        (own.md), the smallest self-mapping radius s, the plain (x = 1) constants and J* where s x^-J* = r_t.  Exit 0 if theta_hh < 1 at x and at 1 and the ball maps to itself.
    review_ball_close.py tailw CENTRE ...   item 7: the Gershgorin d of mode_tail.tail_terms with and without the weight on the sequence index
    review_ball_close.py omega ...          item 4: dM/d(1/omega) against a finite difference, and a_Omega's constant
    review_ball_close.py lemmaE ...         item 5: the recursion of Lemma E against balls
Mutations (--mutate=NAME; each makes its command exit 1): h2x: nogain (the factor 1/(2J + 1) dropped), smalls (the radius s divided by 10: the self-map fails)."""
import csv
import json
import math
import os
import sys
import time

from flint import acb, acb_poly, arb, ctx, fmpq

KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = KW.get("mutate", "")
PREC = int(KW.get("prec", 160)); ctx.prec = PREC


def say(*a): print(*a, flush=True)


def up(a):
    """an upper bound of the arb a as an arb with no radius"""
    return arb(a.upper())


def l1(p):
    """the l1 norm of the coefficients of an acb_poly (an upper bound as an arb)"""
    s = arb(0)
    for c in p.coeffs(): s += abs(c)
    return up(s) if s.is_finite() else s


def load_centre(path):
    d = json.load(open(path)); fr = d["rho"]; rho = arb(fmpq(*[int(v) for v in fr.split("/")])) if "/" in fr else arb(fr); om = arb(d["omega"]); rows = {}
    for j, mu, a, b, c, e in d["Y"]: rows.setdefault(j, {})[mu] = acb(arb(a) + arb(c), arb(b) + arb(e))
    return rho, om, rows


def poly_of(row, M):
    """acb_poly over the harmonics -M..M: the coefficient of z^(mu + M)"""
    cs = [acb(0)] * (2 * M + 1)
    for mu, v in row.items(): cs[mu + M] = v
    return acb_poly(cs)


def crop(p, M, pad=0):
    """the product p (indices mu + 2M') cropped to |mu| <= M: returns (poly, l1 of what was dropped).  p has indices mu + shift with shift = len handled by the caller"""
    raise NotImplementedError


class Ser:
    """series in the power j whose coefficients are (acb_poly in z^(mu + M), l1 remainder arb) for the harmonics |mu| <= M, products cropped with the dropped l1 norm carried"""
    def __init__(s, M): s.M = M


def prod_sum(pairs, M):
    """sum of the products p q of acb_polys (index mu + M each) as (poly cropped to |mu| <= M, l1 of the dropped part); the product has index mu + 2M"""
    acc = None
    for p, q in pairs:
        r = p * q; acc = r if acc is None else acc + r
    if acc is None: return acb_poly([acb(0)] * (2 * M + 1)), arb(0)
    cs = acc.coeffs(); cs = cs + [acb(0)] * (4 * M + 1 - len(cs)); drop = arb(0)
    for i in list(range(0, M)) + list(range(3 * M + 1, 4 * M + 1)): drop += abs(cs[i])
    return acb_poly(cs[M:3 * M + 1]), up(drop)


def cmd_fields(path):
    rho, om, rows = load_centre(path); M = int(KW.get("M", 300)); JE = int(KW.get("JE", 500)); out = KW["out"]; JF = max(rows); t0 = time.time()
    Yp = [poly_of(rows.get(j, {}), M) for j in range(JF + 1)]; Yn = [l1(p) for p in Yp]
    one = acb_poly([acb(0)] * M + [acb(1)] + [acb(0)] * M)
    E = []; Ee = []                                           # E_a = Y^2 / 2, harmonics |mu| <= 262 computed exactly, then cropped to |mu| <= M with the dropped l1 norm carried
    ME = 2 * 131; YE = [poly_of(rows.get(j, {}), ME) for j in range(JF + 1)]; half = acb(arb(1) / 2); Mk = min(M, ME)
    for a in range(2 * JF + 1):
        acc = [(YE[b], YE[a - b]) for b in range(max(0, a - JF), min(a, JF) + 1)]; p, dr = prod_sum(acc, ME); assert dr.upper() < 1e-300 or dr == 0, dr
        cs = (p * half).coeffs(); cs = cs + [acb(0)] * (2 * ME + 1 - len(cs)); drop = arb(0)
        for i in list(range(0, ME - Mk)) + list(range(ME + Mk + 1, 2 * ME + 1)): drop += abs(cs[i])
        cs = cs[ME - Mk:ME + Mk + 1]; E.append(acb_poly([acb(0)] * (M - Mk) + cs + [acb(0)] * (M - Mk))); Ee.append(up(drop))
    En = [l1(p) for p in E]
    c = [one]; ce = [arb(0)]; cn = [arb(1)]
    for j in range(1, JE + 1):
        pairs = [(E[a], c[j - 1 - a]) for a in range(0, min(j - 1, 2 * JF) + 1)]; p, dr = prod_sum(pairs, M); fac = rho / (2 * j)
        e = fac * (dr + sum(((En[a] * ce[j - 1 - a] + Ee[a] * (cn[j - 1 - a] + ce[j - 1 - a])) for a in range(0, min(j - 1, 2 * JF) + 1)), arb(0)))
        p = p * acb(fac); c.append(p); ce.append(up(e)); cn.append(l1(p))
        if j % 50 == 0: say(f"c to {j}: l1 {cn[-1].str(5)} + {ce[-1].str(3, radius=False)}  ({time.time() - t0:.0f} s)")
    W = []; We = []
    for j in range(JE + 2):
        pairs = [(c[a], Yp[j - a]) for a in range(max(0, j - JF), min(j, JE) + 1)]; p, dr = prod_sum(pairs, M)
        e = dr + sum((ce[a] * Yn[j - a] for a in range(max(0, j - JF), min(j, JE) + 1)), arb(0)); W.append(p); We.append(up(e))
    mus = [mu for mu in range(-M, M + 1)]
    Z = []; Ze = []
    for j in range(JE + 1):
        w = W[j + 1].coeffs(); w = w + [acb(0)] * (2 * M + 1 - len(w)); f = arb(2 * (j + 1)) / rho
        Z.append(acb_poly([w[i] * (f / acb(arb(2 * (j + 1)), om * mus[i])) for i in range(2 * M + 1)])); Ze.append(up(We[j + 1] / rho))
    Zn = [l1(p) for p in Z]
    G = []; Ge = []
    for j in range(JE + 1):
        pairs = [(c[a], Z[j - a]) for a in range(0, j + 1)]; p, dr = prod_sum(pairs, M)
        e = dr + sum((ce[a] * Zn[j - a] + cn[a] * Ze[j - a] + ce[a] * Ze[j - a] for a in range(0, j + 1)), arb(0)); G.append(p); Ge.append(up(e))
        if j % 50 == 0: say(f"G to {j}: l1 {l1(p).str(5)} + {Ge[-1].str(3, radius=False)}  ({time.time() - t0:.0f} s)")
    res = []; Wn = [l1(p) for p in W]; Gn = [l1(p) for p in G]
    for j in range(JF + 1):
        g = G[j].coeffs(); g = g + [acb(0)] * (2 * M + 1 - len(g)); y = Yp[j].coeffs(); y = y + [acb(0)] * (2 * M + 1 - len(y)); r = arb(0)
        for i in range(2 * M + 1): r += abs(y[i] - g[i] / acb(arb(2 * j + 1), om * mus[i]))
        res.append(up(r))
    s = lambda v: [x.str(30, radius=True) for x in v]
    json.dump(dict(M=M, JE=JE, JF=JF, prec=PREC, Y=s(Yn), c=s(cn), ce=s(ce), W=s(Wn), We=s(We[:JE + 1]), Z=s(Zn), Ze=s(Ze), G=s(Gn), Ge=s(Ge), res=s(res)), open(out, "w"))
    say(f"fields done in {time.time() - t0:.0f} s: M {M}, JE {JE}; c_{JE} {cn[-1].str(3)}, G_{JE} {Gn[-1].str(3)}, remainders at JE: c {ce[-1].str(3, radius=False)}, G {Ge[-1].str(3, radius=False)}"); return 0


def A_(s): return arb(s)


def load_fields(path):
    d = json.load(open(path)); g = lambda k: [arb(v) for v in d[k]]
    return d, {k: g(k) for k in ("Y", "c", "ce", "W", "We", "Z", "Ze", "G", "Ge", "res")}


def wsum(vals, x, j0=0):
    """sum_{j >= j0} vals[j] x^j (upper bound, arb)"""
    s = arb(0)
    for j in range(j0, len(vals)): s += vals[j] * x ** j
    return up(s)


def maj_tail(d, F, rho, x, y):
    """the sums beyond power JE for weight x (x < y): (x/y)^(JE+1) times the cancellation-free majorants at y, per field: Cmaj(y) = exp(rho/4 int_0^y Ymaj^2), Wmaj = Cmaj Ymaj, Zmaj = Wmaj/(rho y), Gmaj = Cmaj Zmaj"""
    JE = d["JE"]; Y = F["Y"]; P = [arb(0)] * (2 * len(Y) - 1)
    for a, ya in enumerate(Y):
        for b, yb in enumerate(Y): P[a + b] += ya * yb
    Ym = sum((Y[j] * y ** j for j in range(len(Y))), arb(0)); I2 = sum((P[k] * y ** (k + 1) / (k + 1) for k in range(len(P))), arb(0)); Cm = (rho / 4 * I2).exp(); Wm = Cm * Ym; Zm = Wm / (rho * y); Gm = Cm * Zm
    f = (x / y) ** (JE + 1); return dict(c=up(f * Cm), W=up(f * Wm), Z=up(f * Zm), G=up(f * Gm), ratio=f)


def field_norms(d, F, rho, x, y_fac=1.12):
    """||f||_x for f = c, Z, G (all powers: balls to JE with their remainders, the majorant beyond) and the tails"""
    y = x * arb(y_fac); T = maj_tail(d, F, rho, x, y); out = {}
    for k, e in (("c", "ce"), ("Z", "Ze"), ("G", "Ge"), ("W", "We")):
        out[k] = up(wsum(F[k], x) + wsum(F[e], x) + T[k])
    out["tail"] = T; return out


def constants(d, F, rho, om, x, J, sb_high, R, mut=""):
    """the contraction constants of Theta on the rows >= J (my own derivation, own.md) for the ball radius sb_high on the high rows and s_l = x^(J-1) R on the low rows"""
    x = arb(x); N = field_norms(d, F, rho, x); yx = wsum(F["Y"], x); sl = x ** (J - 1) * R; sb = sb_high + sl
    Y = F["Y"]; P = [arb(0)] * (2 * len(Y) - 1)
    for a, ya in enumerate(Y):
        for b, yb in enumerate(Y): P[a + b] += ya * yb
    intY2 = sum((P[k] * x ** (k + 1) / (k + 1) for k in range(len(P))), arb(0)); intY = sum((Y[j] * x ** (j + 1) / (j + 1) for j in range(len(Y))), arb(0))
    Cm = (rho / 4 * (intY2 + 2 * sb * intY + sb * sb * x)).exp(); NY = yx + sb
    eps_c = arb(0) if mut == "noeps" else Cm * (rho * x / 4) * 2 * NY * Cm * sb
    Nc = N["c"] + eps_c; NZ = N["Z"] + (eps_c * NY + N["c"] * sb) / (rho * x); qL = rho * x * NY * NY / (4 * (J + 2))
    gain = arb(1) if mut == "nogain" else arb(1) / (2 * J + 1)
    kh = (1 / (1 - qL)) * (rho * x / (4 * (J + 1))) * 2 * NY * Nc; kl = Cm * (rho * x / 4) * 2 * NY * Nc
    th_hh = gain * (kh * NZ + Nc * (kh * NY + Nc) / (rho * x)); th_lo = gain * (kl * NZ + Nc * (kl * NY + Nc) / (rho * x))
    JF = d["JF"]; Fres = arb(0)
    for j in range(J, JF + 1): Fres += x ** j * (F["res"][j] + F["Ge"][j] / (2 * j + 1))
    Ftail = arb(0)
    for j in range(JF + 1, d["JE"] + 1): Ftail += x ** j * (F["G"][j] + F["Ge"][j]) / (2 * j + 1)
    Ftail += N["tail"]["G"] / (2 * d["JE"] + 3)
    Fw = (R / om) * gain * (2 * N["c"] * N["Z"] + 2 * N["c"] * N["c"] * yx / (rho * x))
    if mut == "nores": Fres = arb(0)
    return dict(x=x, J=J, sb=sb, sl=sl, NY=NY, Nc=Nc, NZ=NZ, Cm=Cm, qL=qL, th_hh=up(th_hh), th_lo=up(th_lo), Fres=up(Fres), Ftail=up(Ftail), Fw=up(Fw), N=N, yx=yx)


def selfmap(d, F, rho, om, x, J, s, R, mut=""):
    """the self-map inequality at the high-row radius s: theta_hh s + theta_low s_l + F <= s (all in balls).  Returns (holds, constants, the left side)"""
    c = constants(d, F, rho, om, x, J, s, R, mut); lhs = c["th_hh"] * s + c["th_lo"] * c["sl"] + c["Fres"] + c["Ftail"] + c["Fw"]
    return bool(c["th_hh"] < 1 and c["qL"] < 1 and lhs < s), c, lhs


def cmd_h2x(path, fpath):
    rho, om, rows = load_centre(path); d, F = load_fields(fpath); R = arb(KW.get("abs", "1.37e-20")); x = arb(KW.get("x", "1.25")); J = int(KW.get("J", 110)); om = om * (1 - arb("5e-16")); t0 = time.time()
    s = arb("1e-6")
    for _ in range(60):
        c = constants(d, F, rho, om, x, J, s, R, MUT); th = c["th_hh"].upper()
        if not (th < 1): say(f"theta_hh {th} >= 1 at s = {s.str(3)}: no ball"); break
        s2 = up((c["th_lo"] * c["sl"] + c["Fres"] + c["Ftail"] + c["Fw"]) / (1 - c["th_hh"])) * (1 + arb("1e-6"))
        if abs(float(s2.mid()) - float(s.mid())) < 1e-7 * float(s2.mid()): s = s2; break
        s = s2
    if MUT == "smalls": s = s / 10
    ok, c, lhs = selfmap(d, F, rho, om, x, J, s, R, MUT)
    one = arb(1); okp, cp, lhsp = selfmap(d, F, rho, om, one, J, s, R, MUT)
    Jstar = (s / R).log() / x.log()
    say(f"x {x.str(4, radius=False)} J {J}: theta_hh {c['th_hh'].str(5, radius=False)}  theta_low {c['th_lo'].str(5, radius=False)}  s_l {c['sl'].str(3, radius=False)}  N_Y {c['NY'].str(5, radius=False)}  N_c {c['Nc'].str(5, radius=False)}  N_Z {c['NZ'].str(5, radius=False)}  q_L {c['qL'].str(3, radius=False)}")
    say(f"  F: residual rows {J}..{d['JF']} {c['Fres'].str(3, radius=False)}, tail rows > {d['JF']} {c['Ftail'].str(3, radius=False)} (beyond JE {c['N']['tail']['G'].str(3, radius=False)}), omega {c['Fw'].str(3, radius=False)}")
    say(f"  self-map at s = {s.str(4, radius=False)}: left side {lhs.str(4, radius=False)} < s: {ok}.  s x^-j = r_t from J* = {Jstar.str(5, radius=False)}")
    say(f"  plain (x = 1) at the same s: theta_hh {cp['th_hh'].str(5, radius=False)}, q_L {cp['qL'].str(3, radius=False)}, constants valid (theta_hh < 1): {bool(cp['th_hh'] < 1 and cp['qL'] < 1)}")
    good = ok and bool(cp["th_hh"] < 1) and bool(cp["qL"] < 1) and x > arb(math.exp(0.2)) and bool(c["th_hh"] < 1)
    if "csv" in KW and not MUT:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["x", "J", "theta_hh", "theta_hh_x1", "theta_low", "s", "Jstar", "F_residual_rows", "F_tail_rows", "JE", "M", "prec", "self_map_holds"])
            w.writerow([x.str(4, radius=False), J, c["th_hh"].str(6, radius=False), cp["th_hh"].str(6, radius=False), c["th_lo"].str(6, radius=False), s.str(5, radius=False), Jstar.str(5, radius=False), c["Fres"].str(4, radius=False), c["Ftail"].str(4, radius=False), d["JE"], d["M"], d["prec"], ok])
    say(f"  ({time.time() - t0:.0f} s)"); say(("PASS" if good else "FAIL") + " h2x" + (f" (mutation {MUT})" if MUT else "")); return 0 if good else 1


def cmd_tailw(path):
    """item 7: the Gershgorin bound d of mode_tail.tail_terms (profile a: 0 -> a_f, J = 80, J_c = 81) with the weight e^(a_f (index + 1)) of `ga` as the author has it, and with that weight dropped, for the slack
    series (a) flat r_t at every power, (b) the lemma's envelope --h2env.  Read-only: the source of tail_terms is copied with one substitution.  Exit 0 when d without the weight is below d with it in every case and negative (so the weight is conservative);
    --mutate=keepweight compares the author's function with itself, so the flat case has d = 3e50 and the check fails"""
    import inspect, re
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.argv = ["mode_cut.py", "--q=0.8", "--abs=" + KW.get("abs", "1.37e-20"), "--JM=128"] + ([f"--h2env={KW['h2env']}"] if "h2env" in KW else [])
    import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); R0 = float(KW.get("abs", "1.37e-20")); om_lo, om_hi, dom = mc.om_interval(mt, om, R0); n = mt.JE + 1; af = float(KW.get("af", 0.2)); J = int(KW.get("J", 80))
    src = inspect.getsource(mt.tail_terms); a = "wl(np.arange(jj) + 1)"; assert a in src
    ns = dict(mt.__dict__); exec(src.replace(a, "np.ones(jj)").replace("def tail_terms", "def tail_terms_nw"), ns); tt_nw = mt.tail_terms if MUT == "keepweight" else ns["tail_terms_nw"]
    rows = []; ok = True
    for env in (None, "147:1:0.2231"):
        mc.KW.pop("h2env", None)
        if env: mc.KW["h2env"] = env
        mt2 = mt; mc.patch_hypotheses(mt2, np_abs_sum(F), om_lo); tot, Ym, sto = mt2.sequences(F, MF, JF, rho, 0.0, n)[0:3]
        d_w = mt2.tail_terms(tot, rho, om_lo, 0.0, af, af / math.pi, J + 1); d_n = tt_nw(tot, rho, om_lo, 0.0, af, af / math.pi, J + 1)
        say(f"envelope {env or 'none (flat r_t)'}: d with the weight {d_w[1]:.6g} (mono {d_w[2]}), without {d_n[1]:.6g} (mono {d_n[2]}); Delta sums {float(d_w[0].sum()):.6g} / {float(d_n[0].sum()):.6g}")
        ok = ok and d_n[1] <= d_w[1] and d_n[1] < 0 and d_n[2]
    say(("PASS" if ok else "FAIL") + " tailw" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_flatrun(path, outdir):
    """item 7, end to end in float64: mode_cut's logprofile and run at J = 80, N = 101 with the certificate's flat r_t at every power (no --h2env) and the weight of `ga` dropped (mode_tail.tail_terms replaced by a copy of its source with
    one substitution).  The numbers to compare: the author's 2.463e-3 (envelope 147, weight on).  Prints the left side and the count; exit 0 when the tail is sound, the count is 5 and the left side is below 1.  --mutate=keepweight keeps the weight (the tail is then not sound: exit 1)."""
    import inspect
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    common = ["--af=0.2", "--q=0.8", "--abs=1.37e-20", "--tailmult=2e4", "--kappa=1e-4", "--JM=128", "--nth=1200", "--sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6", "--Js=80", "--Ns=101", "--Nmax=101", "--K=400", "--h2=plain", "--h3=extend"]
    sys.argv = ["mode_cut.py"] + common
    import mode_cut as mc
    ms, mt = mc.import_modules(); os.makedirs(outdir, exist_ok=True)
    if MUT != "keepweight":
        src = inspect.getsource(mt.tail_terms); ns = dict(mt.__dict__); exec(src.replace("wl(np.arange(jj) + 1)", "np.ones(jj)"), ns); mt.tail_terms = ns["tail_terms"]
    mc.KW["out"] = os.path.join(outdir, "flat.npz"); r = mc.cmd_logprofile(path); mc.KW["out"] = os.path.join(outdir, "flat.csv"); mc.KW["label"] = "flat_noweight" + ("_keepweight" if MUT else "")
    r2 = mc.cmd_run(path, os.path.join(outdir, "flat.npz"))
    with open(mc.KW["out"]) as f: rows = list(csv.DictReader(f)); last = rows[-1]
    ok = last["tail_ok"] == "True" and int(last["sd"]) == 5 and float(last["lhs"]) < 1
    say(f"flat r_t, weight dropped: tail sound {last['tail_ok']}, count outside {last['sd']}, left side {float(last['lhs']):.4e}"); say(("PASS" if ok else "FAIL") + " flatrun" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok and not (r or r2) else 1


def cmd_omega(path, cache):
    """item 4: the bound a_Omega of mode_cut (cell sums of the matrix du (|C| + D) against the rows and column bounds) against the true sup over the circle of |(z - M)^-1 (M(u') - M(u))|, fields fixed and only the factor
    u = 1/omega of A = u (C - D) changed, at a head where float64 resolves it (J = --J, default 20; |R| about 2e7).  The program's a_Omega is for the radius dom = --abs (1.37e-20); both sides are linear in dom, so the true value is scaled
    to that radius.  CACHE is a profile made by `mode_cut.py logprofile CENTRE --Js=J --Ns=N ...` with the author's flags (made here if missing).  Exit 0 if the bound is at or above the true value.
    --mutate=tiny divides the bound by 1e6 (the check must fail)"""
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    J = int(KW.get("J", 20)); N = int(KW.get("N", 41)); K = int(KW.get("K", 128)); R0 = KW.get("abs", "1.37e-20")
    common = ["--af=0.2", "--q=0.8", f"--abs={R0}", "--tailmult=2e4", "--kappa=1e-4", "--JM=128", "--nth=1200", "--sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6", f"--Js={J}", f"--Ns={N}", f"--Nmax={N}", f"--K={K}", "--h2=plain", "--h3=extend", "--h2env=147:1:0.2231"]
    sys.argv = ["mode_cut.py"] + common
    import mode_cut as mc
    ms, mt = mc.import_modules()
    if not os.path.exists(cache): mc.KW["out"] = cache; mc.cmd_logprofile(path)
    F = ms.fld(path); prof = np.load(cache); om = F["om"]; r = math.exp(-0.1 * math.pi / om); Cm, Dm, _ = mc.head_matrices(ms, F, J, N)
    rows = mc.criterion(ms, F, Cm, Dm, J, N, J, prof, r, K=K, Ns=[N]); d = rows[-1]; aom = d["aom"] / (1e6 if MUT == "tiny" else 1.0); say(f"J {J} N {N}: program: a_Omega {d['aom']:.4e}, a_dat {d['adat']:.3e}, |R|sup {d['Rnorm']:.3e}, count outside {d['sd']}")
    C, D, M, P = mc.head_data(ms, F, Cm, Dm, J, N, J, N, K)
    zs = r * np.exp(1j * np.linspace(0, 2 * math.pi, 400, endpoint=False)); worst = []
    for eps in (1e-4, 1e-5):
        om2 = om * (1 + eps); M2 = mc.monodromy(mc.A_of(C, D, om2), K)[0]; E = M2 - M; domeq = eps * om
        sup = max(float(np.linalg.norm(np.linalg.solve(z * np.eye(len(M)) - M, E), 2)) for z in zs); worst.append(sup / domeq * float(R0))
        say(f"  true sup_z |R (M(omega (1 + {eps:g})) - M)| = {sup:.4e}, per unit of dom: {sup / domeq:.4e}; scaled to dom = {R0}: {worst[-1]:.4e}")
    ok = aom >= max(worst); say(f"bound {aom:.4e} vs true {max(worst):.4e} (ratio {aom / max(worst):.1f})"); say(("PASS" if ok else "FAIL") + " omega" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_lemmaE(path, fpath):
    """item 5: the sums per power of the centre's fields c, W, Z, G (sigma = 0) as mode_tail.sequences (the window, powers <= 128, with rounding and overflow allowances) and mode_cut.extend_tail (Lemma E, powers 129 to 800), against my ball
    sums of the actual fields (`fields`: all harmonics, remainders carried).  Each of the author's values must be at or above mine at every power my balls reach (the author's are upper bounds); prints the worst ratio mine/theirs per field
    and the values at the hand-over (powers 127 to 131).  --mutate=halveext scales the extension by 0.1 (the check must fail)"""
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.argv = ["mode_cut.py", "--q=0.8", "--abs=1.37e-20", "--JM=128"]
    import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); n = mt.JE + 1; lim = JF - 2
    tot, Ym, out = mt.sequences(F, MF, JF, rho, 0.0, n); ext = mc.extend_tail(out, rho, lim, JF, n, mt.INF)
    d, Fb = load_fields(fpath); JE = d["JE"]; ok = True
    if MUT == "halveext":
        for k in ext: ext[k] = ext[k].copy(); ext[k][lim + 1:] *= 0.1
    for k, e in (("c", "ce"), ("W", "We"), ("Z", "Ze"), ("G", "Ge")):
        mine = np.array([float((Fb[k][j] + Fb[e][j]).upper()) for j in range(JE + 1)]); theirs = ext[k][:JE + 1]; ratio = mine / np.maximum(theirs, 1e-300); jw = int(np.argmax(ratio)); ok = ok and bool(ratio.max() <= 1.0)
        say(f"{k}: worst mine/theirs {ratio.max():.4g} at power {jw} (window <= {lim}: {ratio[:lim + 1].max():.4g}; extension: {ratio[lim + 1:].max():.4g}); at 127..131 mine " + " ".join(f"{mine[j]:.3e}" for j in range(127, 132)) + " theirs " + " ".join(f"{theirs[j]:.3e}" for j in range(127, 132)))
    say(("PASS" if ok else "FAIL") + " lemmaE" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_dplant(path):
    """planted truth for Lemma D (proof/A_all_modes_cut.md, 10.2) and Lemma Omega: a Y' = Y + d with sum_(j,mu) |d| = r - domega (random, all rows and harmonics of the stored grid) and omega' = omega + --domega (r/2), so |Y' - Y| + |omega' - omega| = r, is a
    stand-in for the certificate's zero (Lemma D uses nothing of the equations, only |Y' - Y|_1 <= r and the algebra of the fields).  The head matrix of the fields of (Y', omega') (mode_second.fields, B_omega' in Z) against the centre's:
    for 7 values of theta and every entry, |A'(theta) - A(theta)| <= S/omega_lo + (B + D) dom/omega_lo^2, S = mode_cut.slack_matrices (entries_delta of the flat per-power slack r), B = mode_tail.entries of the centre, dom = r.  Prints the largest ratio of
    the true change to the bound over all entries (must be <= 1) and how many entries are within a factor 10 of it.  r = --r (1e-6).
    --offdiag=1 leaves the diagonal out of the comparison (the diagonal D (1/omega' - 1/omega) is the whole of the Omega term there).  --j0s=LIST the rows of the concentrated perturbations, --random=0 leaves out the random one.  Mutations: noomega (the Omega term left out), shrink (S divided by 100), noz (the factor of B_omega in dZ left out): each must exit 1"""
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    r = float(KW.get("r", 1e-6)); dom = float(KW.get("domega", r / 2)); J = int(KW.get("J", 30)); NU = int(KW.get("NU", 60)); seed = int(KW.get("seed", 1))
    sys.argv = ["mode_cut.py", "--q=0.8", f"--abs={r}", "--JM=128"] + (["--mutate=noomegaz"] if MUT == "noz" else [])
    import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); n = mt.JE + 1; om_lo = om * (1 - 5e-16)
    mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om_lo); sto = mt.sequences(F, MF, JF, rho, 0.0, n)[2]; nb = mt.JM + 1
    S = mc.slack_matrices(mt, sto, rho, nb); Bm = mt.block_matrix(*mt.entries(sto, rho, mt.JM), nb); Cn, D = mt.head_harmonics(F, mt.JM, NU)
    ix = np.concatenate([np.arange(J + 1), nb + np.arange(J + 1)]); Sj = S[np.ix_(ix, ix)] / om_lo / (100 if MUT == "shrink" else 1); Oj = (Bm + np.diag(np.concatenate([2.0 * np.arange(nb) + 1, 2.0 * np.arange(nb) + 2])))[np.ix_(ix, ix)] * (dom / om_lo ** 2) * (0 if MUT == "noomega" else 1)
    rng = np.random.default_rng(seed); Yg = F["Y"]; odd = np.arange(Yg.shape[1]) % 2 == 0; msk = np.zeros(Yg.shape, bool); msk[:JF + 1, odd] = True
    j0s = [int(v) for v in KW.get("j0s", "0,1,2,4,8,16,30").split(",")]; cases = ([("random", None)] if KW.get("random", "1") == "1" else []) + [(f"conc j={j0} mu={m0}", (j0, m0)) for j0 in j0s for m0 in (1,)]
    worst = 0.0; near = 0; cnt = 0; om2 = om + dom; nus = np.arange(-NU, NU + 1); C1 = Cn[:, ix][:, :, ix]; Dj = D[ix]
    for name, cc in cases:
        if cc is None: vals = (rng.standard_normal(Yg.shape) + 1j * rng.standard_normal(Yg.shape)) * msk; vals *= (r - dom) / np.abs(vals).sum(); d = vals
        else:
            d = np.zeros_like(Yg); d[cc[0], MF + cc[1]] = (r - dom)                    # all of the budget on one coefficient, real, positive
        F2 = ms.fields(rho, om2, Yg + d); C2, D2 = mt.head_harmonics(F2, mt.JM, NU); C2j = C2[:, ix][:, :, ix]; w = 0.0
        for th in np.linspace(0.1, 3.0, 7):
            e = np.exp(1j * nus * th); A1 = (np.tensordot(e, C1, axes=(0, 0)) - np.diag(Dj)) / om; A2 = (np.tensordot(e, C2j, axes=(0, 0)) - np.diag(Dj)) / om2; dA = np.abs(A2 - A1); bound = Sj + Oj
            with np.errstate(divide="ignore", invalid="ignore"): q = np.where(dA > 1e-300, dA / np.maximum(bound, 1e-300), 0.0)
            qo = q * (1 - np.eye(q.shape[0])) if KW.get("offdiag") else q; w = max(w, float(qo.max())); near += int((qo > 0.1).sum()); cnt += q.size
        worst = max(worst, w); say(f"  {name}: largest true/bound {w:.3g}")
    say(f"r {r:g}, J {J}, NU {NU}, domega {dom:g}: largest |A' - A| / bound over entries, theta and cases = {worst:.3f}; entries within a factor 10 of the bound: {near} of {cnt}")
    ok = worst <= 1.0; say(("PASS" if ok else "FAIL") + " dplant" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_trunc(path, fpath):
    """the crop of the head's fields at |mu| <= 215 (mode_cut_ball.Fields: every product cut, no remainder; covered in mode_cut.py by TRUNC = 1000 times the centre's cut bound at N = 215): that allowance (largest entry of
    TRUNC * mode_tail.cut_matrix(., J = 128, N = 215), the sigmas of the run) against the l1 remainders of my own fields cropped at M = 215 with the dropped parts carried (`fields --M=215`, FPATH), which bound the exact fields' distance to
    the cropped ones.  An entry of the head matrix changes by at most 100 times the largest remainder (the sums of Y and the layer scaling); exit 0 when the allowance is at least 100 times that bound.  --mutate=big multiplies the remainders by 1e10"""
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.argv = ["mode_cut.py", "--q=0.8", "--abs=1.37e-20", "--JM=128", "--sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6"]
    import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); n = mt.JE + 1; mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om * (1 - 5e-16))
    Ssig = {sg: mt.sequences(F, MF, JF, rho, sg, n)[2] for sg in mt.SIGMAS}; b = mt.block_matrix(*mt.cut_matrix(Ssig, rho, 128, MF), 129); allow = mc.TRUNC * float(b.max())
    d, Fb = load_fields(fpath); worst = {}
    for k in ("ce", "We", "Ze", "Ge"): worst[k] = max(float(Fb[k][j].upper()) for j in range(131)) * (1e10 if MUT == "big" else 1.0)
    w = max(worst.values()); say(f"M = {d['M']}: largest cut entry at N = {MF} {float(b.max()):.3e}, TRUNC x that {allow:.3e}; my l1 remainders over powers <= 130: " + ", ".join(f"{k} {v:.2e}" for k, v in worst.items()) + f"; 100 x the largest {100 * w:.2e}")
    ok = d["M"] == 215 and allow >= 100 * w; say(("PASS" if ok else "FAIL") + " trunc" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def np_abs_sum(F):
    import numpy as np
    return np.abs(F["Y"]).sum(1)


def main():
    if len(sys.argv) < 2: raise SystemExit(__doc__)
    cmd = sys.argv[1]; args = [a for a in sys.argv[2:] if not a.startswith("--")]
    return {"fields": cmd_fields, "h2x": cmd_h2x, "tailw": cmd_tailw, "flatrun": cmd_flatrun, "omega": cmd_omega, "lemmaE": cmd_lemmaE, "dplant": cmd_dplant, "trunc": cmd_trunc}[cmd](*args)


if __name__ == "__main__": sys.exit(main())
