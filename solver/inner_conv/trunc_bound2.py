#!/usr/bin/env python3
"""trunc_bound2.py: the constants of Theorem T' in proof/A_all_truncation2.md, for every odd M >= M0', from the D = infinity certificate's log (#361).

Theorem T' is Theorem T of proof/A_all_truncation.md with the majorant exponential: C^(sigma) = exp((rho/2) eps1), eps1 = sum_k |E_k|_sigma / (k + 1) (the integral of the series of norms)
in place of gamma = e^(rho |E|_sigma / 2). The changes are Lemmas E', V', N', D' of the note's sections 1 to 4; everything else (Lemmas R, Omega, C, the log's constants, X') is as in trunc_bound.py,
of which this file is a subclass.
Inputs: the log of nk_point.py at D = inf (raw-data repository, I361-modes/single_D/inf130.log); trunc_norms.py's output (norm0, omega); trunc_norms2.py's output (y, y1, e1 at each sigma, upper bounds
in python-flint balls). Every number printed in the log is raised by one unit of its last digit.
The search is in float64 with the factor 1 + 1e-9 on every step, as trunc_bound.py. The verdict at M0' and at M = infinity is then recomputed in python-flint balls (class Ball, every operation an
enclosure, inputs the same decimals and doubles) and the program stops with exit 1 unless the ball verdict closes.

    trunc_bound2.py LOG NORMS.json NORMS2.json OUT.csv [--Mmax=801] [--zcap=0.99] [--mutate=...]
    from solver/inner_conv, the raw-data repository cloned beside this one:
    trunc_bound2.py ../../../choptuik-large-d-raw/I361-modes/single_D/inf130.log data/trunc_norms.json data/trunc_norms2.json data/trunc_bounds2.csv --cut=data/trunc_cut.csv
--cut=CSV   compare the certified zeros of the runs of nk_point.py --cut=M (data/trunc_cut.csv) with the ball of Theorem T' (exit 1 if a run at M >= M0' does not meet it; --mutate=cutshift moves the ball: must fail)
--whatif=F  not a proof: Theta' divided by F, the M0' that would give (section 6 of the note)
Prints the least odd M at which some P = (sigma, tau, m0, sigma_d, shift) closes, the pieces at M0' and M0' - 2 (which row binds), the same P at every larger M (each term, and the maximum) and at infinity.
--mutate=   (each makes the program exit 1, or M0' not exist below Mmax; the first three are those of trunc_bound.py)
  XA        |X'A| times 10^9                                    nodouble  the block rows with the single cost e^(-sigma (M + 1 - m))
  noprop    D0 without its exponential                         notail    Lemma D without the shifted-chain terms
  halfint   eps1 halved (the integral of the series taken as half of itself)        oldexp    trunc_bound.py's constants back in (with this program's grid: M0 is the old one, about 255 to 261; the ball verdict then disagrees: exit 1)
  twoC      the second factor C back in a_c (Lemma V' with C^2 where it has one factor)
  noshift   Lemma N' at Y without the shift (the column's own contribution left out)
  cutshift  the ball of --cut moved by 1e-13 in Delta
  ballfake  the ball verdict told that Z is 1.05 times larger: must disagree with the float one
Exit 0 when M0' <= Mmax and the ball verdict closes at M0', M0' + 2, 2 M0' + 1, 10^4 + 1 and infinity."""
import csv
import itertools
import json
import math
import os
import sys

from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]; mutate = kw.get("mutate")
_argv = sys.argv; sys.argv = [sys.argv[0], "x", "y", "z"] + ([f"--mutate={mutate}"] if mutate in ("XA", "nodouble") else [])
import trunc_bound as T                                                                                                         # reads its own --mutate (XA, nodouble) from argv

sys.argv = _argv; UP = T.UP; SIG_STR = lambda s: repr(float(s))


class Bounds2(T.Bounds):
    def __init__(s, log, norms, norms2):
        super().__init__(log, norms); s.s2 = {float(k): v for k, v in norms2["sigma"].items()}; s.y = {k: v["y"] for k, v in s.s2.items()}; s.e1 = {k: v["e1"] for k, v in s.s2.items()}; s.y1 = {k: v["y1"] for k, v in s.s2.items()}
        s.e = {k: v["e"] for k, v in s.s2.items()}; s.sig = sorted(k for k in s.y if k > 0 and s.rho * (s.e if mutate == "oldexp" else s.e1)[k] / 2 < 200)

    def ee1(s, sg, tau=0.0):
        """eps1 of Y + t e, |t| ||e||_sigma = tau: eps1 + y1 tau + tau^2/2 (section 3); halved by the mutation halfint"""
        v = (s.e1[sg] + s.y1[sg] * tau + tau * tau / 2) * (0.5 if mutate == "halfint" else 1.0); return v

    def chat(s, sg, tau=0.0):
        """C^: the bound of |c_M|_sigma, exp((rho/2) eps1)  (Lemma E')"""
        return math.exp(s.rho * s.ee1(sg, tau) / 2)

    def theta(s, y, eps, sg=None, tau=0.0):
        """Lemma V': (before A) the psi-norm of the difference at Y with |Y|_sigma <= y and eps1(Y) <= eps1. Here called with the sigma and the shift tau; y = y_sigma + tau"""
        if mutate == "oldexp": return super().theta(y, eps)
        C = s.chat(sg, tau); e1 = s.ee1(sg, tau); a_c = s.rho * C * e1 * (C if mutate == "twoC" else 1.0); a_W = a_c * y + C * y
        return ((a_c * C * y + C * a_W) / s.rho + C * C * y / s.rho) * UP, C, a_c, a_W

    def rows(s, M, m, sg, tau=None):
        """e^(-sigma (M + 1 - m)) and the block rows' double cost, times Theta/tau (Lemma N', a column at harmonic m) or times Theta at the center (tau None: Lemma R)"""
        if mutate == "oldexp": return super().rows(M, m, sg, tau)
        t = 0.0 if tau is None else tau; th = s.theta(s.y[sg] + t, None, sg, t)[0]; T_ = th / (1 if tau is None else tau)
        if mutate == "noshift" and tau is not None: T_ = s.theta(s.y[sg], None, sg, 0.0)[0] / tau
        double = math.exp(-sg * (M + 1 - m)) if mutate == "nodouble" else math.exp(-sg * (2 * M + 2 - s.Mb - m))
        return (math.exp(-sg * (M + 1 - m)) + s.XA * double) * T_ * UP

    def d0(s):
        """D_0 of Lemma D': (rho/2) C^_0 |Y|_0, C^_0 = exp((rho/2) eps1_0)"""
        return (s.rho / 2) * (1 if mutate == "noprop" else s.chat(0.0)) * s.n0["Y"]

    def direct(s, M, m1, sg, sh):
        """Lemma D': the bound of every column of harmonic >= m1, with the shift budget sh and the weight sg"""
        if mutate == "oldexp": return super().direct(M, m1, sg, sh)
        r, w, n0 = s.rho, s.w, s.n0; y = s.y[sg]; th, C, a_c, a_W = s.theta(y, None, sg, 0.0); damp = math.exp(-sg * (M + 1)) if M < math.inf else 0.0
        nc = n0["c"] + damp * a_c; nZ = n0["Z"] + damp * a_W / r; a = (m1 - sh) * w; gg = 1 / (2 * a) + 1 / a ** 2
        D0 = s.d0(); Dsg = (r / 2) * C * y; Om = C * C / r + 2 * C * Dsg * y / r
        tail = 0.0 if mutate == "notail" else math.exp(-sg * sh) * Om + s.XA * math.exp(-sg * (m1 - s.Mb)) * Om
        return (gg * (nc * nc / r + nc * D0 * n0["Y"] / r) + D0 * nZ / a + tail) * UP

    def pieces(s, M, P):
        """the numbers the note quotes at (M, P): C^ at the center and at the shifted point, Theta', Delta(101), V_M, D0 and the four terms of Lemma D'"""
        sg, tau, m0, sd, sh = P; r, w, n0 = s.rho, s.w, s.n0; L = s.L; th0, C0s, a_c0, a_W0 = s.theta(s.y[sg], None, sg, 0.0); th1, C1, a_c1, _ = s.theta(s.y[sg] + tau, None, sg, tau); y = s.y[sd]; thd, C, a_c, a_W = s.theta(y, None, sd, 0.0)
        damp = math.exp(-sd * (M + 1)) if M < math.inf else 0.0; nc = n0["c"] + damp * a_c; nZ = n0["Z"] + damp * a_W / r; a = (m0 + 2 - sh) * w; gg = 1 / (2 * a) + 1 / a ** 2; D0 = s.d0(); Dsg = (r / 2) * C * y; Om = C * C / r + 2 * C * Dsg * y / r
        return dict(C_hat_center=C0s, C_hat_shifted=C1, theta_center=th0, theta_shifted_over_tau=th1 / tau, Delta_M2=s.rows(M, L["M2"], sg, tau), V_M=s.rows(M, 0, sg), C_hat_0=s.chat(0.0), D0=D0, gain=gg, a=a, N1=gg * nc * nc / r, N2=gg * nc * D0 * n0["Y"] / r, N3=D0 * nZ / a,
                    tail=math.exp(-sd * sh) * Om, landing=s.XA * math.exp(-sd * (m0 + 2 - s.Mb)) * Om)

    def grid_params(s, M):
        """candidate (tau, m0, sd, sh): the grids of trunc_bound.py, finer"""
        L = s.L; m0s = sorted({m for m in range(L["M2"], M, 4) if m % 2} | {M - 2 * k - 1 for k in range(0, 40) if (M - 2 * k - 1) % 2 and M - 2 * k - 1 >= L["M2"]}); return m0s

    TAUS = (0.05, 0.1, 0.15, 0.2, 0.25, 0.35, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0); SHIFTS = (10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 100, 130, 160, 200, 250)

    def search(s, M):
        """the P with the smallest Z_M at M. Z = max(near, high/wide, direct, omega): `direct` depends on (m0, sd, sh) alone, the rest on (sigma, tau, m0), so they are minimized apart"""
        best, L = None, s.L; wide = max(L["high"], L["wide"])
        for m0 in s.grid_params(M):
            dd = min((s.direct(M, m0 + 2, sd, sh), sd, sh) for sd in s.sig for sh in s.SHIFTS if m0 + 2 - sh > s.Mb + 8) if m0 + 2 - min(s.SHIFTS) > s.Mb + 8 else None
            if dd is None: continue
            for sg, tau in itertools.product(s.sig, s.TAUS):
                if s.rows(M, 0, sg) > L["R"]: continue                      # Lemma R's V_M above the certificate's R: the radius would grow with it
                dm, dn = s.rows(M, m0, sg, tau), s.rows(M, L["M2"], sg, tau); Z = max(L["near"] + dn, wide + dm, dd[0], L["omega"] + s.rows(M, 0, sg) / s.w)
                if best is None or Z < best[0]: best = (Z, (sg, tau, m0, dd[1], dd[2]))
        return best

    def terms(s, M, P):
        """the four rows of Z_M and their pieces, at P"""
        sg, tau, m0, sd, sh = P; L = s.L; fin = M < math.inf; z = (lambda m: s.rows(M, m, sg, tau)) if fin else (lambda m: 0.0)
        return dict(near=L["near"], near_cut=z(L["M2"]), hw=max(L["high"], L["wide"]), hw_cut=z(m0), direct=s.direct(M, m0 + 2, sd, sh), omega=L["omega"], omega_cut=(s.rows(M, 0, sg) / s.w if fin else 0.0))


class Ball:
    """the verdict at (M, P) again in python-flint balls: the same formulas as Bounds2 with every operation an enclosure; inputs the log's raised numbers, norms.json and norms2.json (exact doubles), sigma, tau as decimals.
    Returns the upper ends of the four rows of Z_M, of R_M and of C_M, and the closure test of Lemma 2 (A_all.md section 6) on them."""
    def __init__(s, log, norms, norms2, fault=1.0):
        ctx.prec = 200; s.L, s.n0, s.s2 = log, norms["norm0"], {float(k): v for k, v in norms2["sigma"].items()}; s.rho = arb(41) / 1024; s.w = arb(norms["omega"]) * arb("0.999999"); s.XA = arb(log["XA"]); s.Mb = log["Mb"]; s.fault = fault
        s.Z = lambda x: arb(float(x))

    def theta(s, sg, tau):
        """Lemma V' at sigma = sg (a decimal string) and the shift tau (a decimal string)"""
        d = s.s2[float(sg)]; t = arb(tau); y = s.Z(d["y"]) + t; e1 = s.Z(d["e1"]) + s.Z(d["y1"]) * t + t * t / 2; C = (s.rho * e1 / 2).exp(); a_c = s.rho * C * e1; a_W = a_c * y + C * y
        return (a_c * C * y + C * a_W) / s.rho + C * C * y / s.rho, C, a_c, a_W

    def rows(s, M, m, sg, tau=None):
        th = s.theta(sg, tau or "0")[0] / (arb(tau) if tau else 1); sgm = arb(sg)
        return ((-sgm * (M + 1 - m)).exp() + s.XA * (-sgm * (2 * M + 2 - s.Mb - m)).exp()) * th

    def direct(s, M, m1, sg, sh):
        r, n0 = s.rho, s.n0; sgm = arb(sg); d = s.s2[float(sg)]; y = s.Z(d["y"]); th, C, a_c, a_W = s.theta(sg, "0"); damp = (-sgm * (M + 1)).exp() if M != math.inf else arb(0)
        nc = s.Z(n0["c"]) + damp * a_c; nZ = s.Z(n0["Z"]) + damp * a_W / r; a = (m1 - sh) * s.w; gg = 1 / (2 * a) + 1 / (a * a); Y0 = s.Z(n0["Y"]); C0 = (r * s.Z(s.s2[0.0]["e1"]) / 2).exp(); D0 = (r / 2) * C0 * Y0
        Dsg = (r / 2) * C * y; Om = C * C / r + 2 * C * Dsg * y / r; tail = (-sgm * sh).exp() * Om + s.XA * (-sgm * (m1 - s.Mb)).exp() * Om
        return gg * (nc * nc / r + nc * D0 * Y0 / r) + D0 * nZ / a + tail

    def curvature(s, rb):
        """Lemma C, unchanged (the old Lemma E): the best of the r2 of trunc_bound.py"""
        r, n0, best = s.rho, s.n0, None
        for r2 in ("0.05", "0.1", "0.2", "0.4", "0.8", "1.0", "1.5", "2.0"):
            r2 = arb(r2)
            if r2 >= 0.99 * s.w or r2 <= 2 * rb: continue
            k = 1 / (1 - r2 / s.w); g2 = (r * (s.Z(n0["E"]) + s.Z(n0["Y"]) * r2 + r2 * r2 / 2) / 2).exp(); v = 4 * s.XA * k * k * g2 * g2 * (s.Z(n0["Y"]) + r2) / r / (r2 - rb) ** 2
            best = v if best is None or v < best else best
        return best

    def verdict(s, M, P):
        sg, tau, m0, sd, sh = P; L = s.L; fin = M != math.inf; sg, tau, sd = repr(sg), repr(tau), repr(sd); zero = arb(0)
        near = s.Z(L["near"]) + (s.rows(M, L["M2"], sg, tau) if fin else zero); hw = s.Z(max(L["high"], L["wide"])) + (s.rows(M, m0, sg, tau) if fin else zero); D = s.direct(M, m0 + 2, sd, sh)
        om = s.Z(L["omega"]) + (s.rows(M, 0, sg) / s.w if fin else zero); val = s.rows(M, 0, sg) if fin else zero; Zs = [near, hw, D, om]; Zm = max(float(z.abs_upper()) for z in Zs) * s.fault; Zm = arb(Zm)
        R = s.Z(L["R"]) + val; rb = arb("1e-6"); C = s.curvature(rb); one = arb(1)
        if not Zm < one: return dict(Z=Zm, R=R, C=C, closes=False)
        r = 2 * R / (one - Zm); c1 = R + (Zm - one) * r + C * r * r / 2 < 0; c2 = Zm + C * r < one; c3 = (one - Zm) / (2 * C) <= rb
        return dict(Z=Zm, rows=Zs, R=R, C=C, r=r, rbig=(one - Zm) / (2 * C), closes=bool(c1 and c2 and c3))


def compare_cut(path, B, P, M0, norms):
    """the certified zeros of data/trunc_cut.csv (nk_point.py --cut=M, one exact statement each) against the ball of Theorem T' for the M >= M0' among them: the run's enclosure of Delta = 2 pi / w must meet
    the image of |w - w_center| <= r_M (its radius is wider than the ball, so a meeting is necessary and not sufficient); the others (T' does not apply) are compared with the ball's width"""
    import csv as _csv
    ctx.prec = 200; wc = arb(norms["omega"]); Dc = 2 * arb.pi() / wc; ok = True; shift = arb("1e-13") if mutate == "cutshift" else arb(0)
    for r in _csv.DictReader(open(path)):
        M = int(r["M"]); 
        if M < 45 or not r["closes"] == "True": continue
        rad = B.evaluate(M, P)["r"] if M >= M0 else None; run = arb(r["Delta"], arb(r["Delta_err"])); d = abs(run - Dc - shift); dm = float(d.abs_upper())
        if rad is None: print(f"M {M}: |Delta_M - Delta_center| <= {dm:.2e} (the run's interval); T' does not apply (M < {M0})"); continue
        lo, hi = 2 * arb.pi() / (wc + rad), 2 * arb.pi() / (wc - rad); lo_run, hi_run = run - shift, run - shift; rlo, rhi = float((lo_run - run.rad()).mid()), 0; meets = not ((run - shift) + run.rad() < lo) and not ((run - shift) - run.rad() > hi)
        print(f"M {M}: ball of T' in Delta [{float(lo.mid()):.15f} +/- {float(hi - lo) / 2:.1e}], the run's [{float((run - shift).mid()):.15f} +/- {float(run.rad()):.1e}]: {'meet' if meets else 'DO NOT MEET'}"); ok = ok and meets
    return ok


def whatif(B, log, f, zcap, Mmax):
    """an estimate, not a proof: Theta' divided by f everywhere (what a change of the constants by that factor would give); prints M0'"""
    old = B.theta
    B.theta = lambda y, eps, sg=None, tau=0.0, old=old: tuple([old(y, eps, sg, tau)[0] / f] + list(old(y, eps, sg, tau)[1:]))
    for M in range(log["M2"] + 2, Mmax + 1, 2):
        b = B.search(M)
        if b is not None and b[0] <= zcap and B.evaluate(M, b[1])["closes"]: print(f"what if Theta' / {f:g}: M0' = {M}, P = {b[1]}, Z_M = {b[0]:.4f}"); return 0
    print(f"what if Theta' / {f:g}: no M up to {Mmax}"); return 0


def main():
    log = T.read_log(args[0]); B = Bounds2(log, json.load(open(args[1])), json.load(open(args[2]))); Mmax = int(kw.get("Mmax", 801)); zcap = float(kw.get("zcap", 0.99)); first = None; prev = None
    print("log:", log); norms, norms2 = json.load(open(args[1])), json.load(open(args[2]))
    for M in range(log["M2"] + 2, Mmax + 1, 2):
        b = B.search(M)
        if b is None or b[0] > zcap: prev = (M, b); continue
        o = B.evaluate(M, b[1])
        if o["closes"]: first = (M, b[1], o); break
        prev = (M, b)
    if first is None: print(f"no odd M up to {Mmax} closes with Z_M <= {zcap}"); return 1
    M0, P, o = first; print(f"M0' = {M0}, P = (sigma, tau, m0, sigma_d, shift) = {P}, Z_M = {o['Z_M']:.4f}")
    if prev: print(f"M = {prev[0]}: best Z_M = " + ("none" if prev[1] is None else f"{prev[1][0]:.4f} at P = {prev[1][1]}") + "  (no P closes at the cap)")
    rows = [B.evaluate(M, P) for M in [M0, M0 + 2, M0 + 20, M0 + 100, 2 * M0 + 1, 10 ** 3 + 1, 10 ** 4 + 1, 10 ** 6 + 1, math.inf]]
    for r in rows: print({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("terms at M0' (float):", {k: round(v, 5) for k, v in B.terms(M0, P).items()})
    print("pieces at M0':", {k: float(f"{v:.4g}") for k, v in B.pieces(M0, P).items()})
    for M in (M0 - 2, M0 - 4):
        b = B.search(M); print(f"M0' - {M0 - M}: best P {b[1]}, Z_M = {b[0]:.4f}; terms:", {k: round(v, 5) for k, v in B.terms(M, b[1]).items()})
    z = [r["Z_M"] for r in rows]; mono = all(a >= b - 1e-12 for a, b in zip(z, z[1:])); print("Z_M does not grow with M, all rows close (float):", mono and all(r["closes"] for r in rows))
    # every odd M from M0' to 2001 with the same P: each of the four rows must be non-increasing
    Ms = list(range(M0, 2002, 2)); T4 = [B.terms(M, P) for M in Ms]; mono_rows = all(all(a[k] >= b[k] - 1e-15 for a, b in zip(T4, T4[1:])) for k in T4[0]); allclose = all(B.evaluate(M, P)["closes"] for M in Ms[::10] + Ms[-1:])
    print(f"every odd M in [{M0}, 2001]: each row non-increasing: {mono_rows}; closes at every tenth: {allclose}")
    balls = Ball(log, norms, norms2, fault=1.05 if mutate == "ballfake" else 1.0); okb = True
    for M in [M0, M0 + 2, 2 * M0 + 1, 10 ** 4 + 1, math.inf]:
        v = balls.verdict(M, P); fl = B.evaluate(M, P); rel = abs(float(v["Z"].abs_upper()) / fl["Z_M"] - 1)
        print(f"ball verdict at M = {M}: Z <= {float(v['Z'].abs_upper()):.6f} (float {fl['Z_M']:.6f}, relative difference {rel:.1e}), closes {v['closes']}"); okb = okb and v["closes"] and rel < 1e-6
    okc = True
    if "cut" in kw: okc = compare_cut(kw["cut"], B, P, M0, norms)
    if "whatif" in kw: return whatif(B, log, float(kw["whatif"]), zcap, Mmax)
    with open(args[3], "w", newline="") as f: w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return 0 if okb and mono_rows and allclose and mono and okc else 1


if __name__ == "__main__": sys.exit(main())
