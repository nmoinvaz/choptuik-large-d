#!/usr/bin/env python3
"""trunc_bound.py: the constants of Theorem T in proof/A_all_truncation.md, for every odd M, from the D = infinity certificate's log (#361).

Inputs: the log of nk_point.py at D = inf, J 60, M 31, rho 41/1024 (raw-data repository, I361-modes/single_D/inf130.log), which gives R, |X'A| and the column bounds of the
five classes; and the output of trunc_norms.py (the center's weighted norms y_sigma = |Y|_sigma and e_sigma = |Y^2/2|_sigma, and its fields' norms at sigma = 0).
Every number printed in the log is raised by one unit of its last digit. The inequalities are those of the note's sections 3 and 4; with a fixed choice P of the free
parameters (sigma, tau, m0, sigma_d, s) every M-dependent term falls as M grows, so the verdict at M0 holds for every odd M >= M0.

    trunc_bound.py LOG NORMS.json OUT.csv [--Mmax=2001] [--zcap=0.95] [--mutate=XA|noprop|nodouble|notail]
    from solver/inner_conv, after cloning the raw-data repository beside this one (git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw):
    trunc_bound.py ../../../choptuik-large-d-raw/I361-modes/single_D/inf130.log data/trunc_norms.json data/trunc_bounds.csv   (writes data/trunc_bounds.csv, 2 s)
Searches the least odd M at which some P closes, prints P and the pieces, and writes OUT.csv: the rows at that M, at larger M and at M = infinity (the terms in e^(-sigma M) dropped), all with the same P.
--mutate=noprop   the linearized exponential bounded as if it were c times an integral (the propagator factor left out)
--mutate=nodouble the block rows weighted by X'A with the single cost e^(-sigma (M + 1 - m)) instead of the double one (a weaker bound: M0 grows)
--mutate=notail   the terms of the shifts beyond s left out of the direct bound
--mutate=XA       |X'A| times 10^9
noprop and notail make constants smaller than the proof allows and M0 falls (exit 0: these are not checks of the proof, trunc_check.py is); XA makes the theorem fail (exit 1).  Exit 0 when M0 <= Mmax."""
import csv
import itertools
import json
import math
import re
import sys

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]; mutate = kw.get("mutate")
UP = 1 + 1e-9


def up(s):
    """a printed number raised by one unit of its last digit"""
    m, _, e = s.partition("e"); d = len(m.split(".")[1]) if "." in m else 0; return (float(m) + 10.0 ** -d) * 10 ** int(e or 0)


def read_log(path):
    t = open(path).read(); g = lambda pat: up(re.search(pat, t).group(1)); jm = re.search(r" J (\d+) M (\d+), centre (\d+), (\d+):", t)
    return dict(R=g(r"; R ([0-9.e+-]+)"), XA=g(r"\|X'A\| ([0-9.e+-]+)"), block=g(r"block ([0-9.]+) at"), near=g(r"next to it ([0-9.]+) at"), high=g(r"j > \d+: ([0-9.]+)"), wide=g(r"\|mu\| > \d+: ([0-9.]+)"),
                omega=g(r"w: ([0-9.e+-]+)"), Z=g(r"Z = ([0-9.]+)"), C=g(r"<= ([0-9.e+]+) \(r2"), Op=g(r"Op ([0-9.]+);"), J=int(jm.group(1)), Mb=int(jm.group(2)), M2=int(re.search(r"\|mu\| > (\d+):", t).group(1)))


class Bounds:
    def __init__(s, log, norms):
        s.L, s.rho = log, 41 / 1024; s.w = float(norms["omega"]) * 0.999999; s.n0 = norms["norm0"]; s.XA = log["XA"] * (1e9 if mutate == "XA" else 1.0); s.Mb = log["Mb"]
        s.y = {float(k): v["y"] for k, v in norms["sigma"].items()}; s.e = {float(k): v["e"] for k, v in norms["sigma"].items()}; s.sig = sorted(k for k in s.y if k > 0 and s.rho * s.e[k] / 2 < 200)         # above that exp(rho e / 2) overflows and the bound is useless anyway

    def theta(s, y, eps):
        """Lemma V: the psi-norm of the difference of the two maps (before A) at a point with |Y|_sigma <= y and |Y^2/2|_sigma <= eps; gamma bounds |c|_sigma"""
        g = math.exp(s.rho * eps / 2); a_c = s.rho * g * g * eps; a_W = a_c * y + g * y
        return ((a_c * g * y + g * a_W) / s.rho + g * g * y / s.rho) * UP, g, a_c, a_W

    def rows(s, M, m, sg, tau=None):
        """e^(-sigma (M + 1 - m)) and the block rows' double cost, times theta/tau (a column at the harmonic m, tau > 0: Lemma N) or times theta at the center (tau None: Lemma R)"""
        y, eps = (s.y[sg], s.e[sg]) if tau is None else (s.y[sg] + tau, s.e[sg] + s.y[sg] * tau + tau * tau / 2); T = s.theta(y, eps)[0] / (1 if tau is None else tau)
        double = math.exp(-sg * (M + 1 - m)) if mutate == "nodouble" else math.exp(-sg * (2 * M + 2 - s.Mb - m))
        return (math.exp(-sg * (M + 1 - m)) + s.XA * double) * T * UP

    def direct(s, M, m1, sg, sh):
        """Lemma D: the bound of every column of harmonic >= m1 (any power), with the shift budget sh"""
        r, w, n0 = s.rho, s.w, s.n0; y, e = s.y[sg], s.e[sg]; th, g, a_c, a_W = s.theta(y, e); damp = math.exp(-sg * (M + 1)) if M < math.inf else 0.0
        nc = n0["c"] + damp * a_c; nZ = n0["Z"] + damp * a_W / r; a = (m1 - sh) * w; gg = 1 / (2 * a) + 1 / a ** 2
        D0 = (r / 2) * (1 if mutate == "noprop" else math.exp(r * n0["E"] / 2)) * nc * n0["Y"]; Dsg = (r / 2) * g * g * y; Om = g * g / r + 2 * g * Dsg * y / r
        tail = 0.0 if mutate == "notail" else math.exp(-sg * sh) * Om + s.XA * math.exp(-sg * (m1 - s.Mb)) * Om
        return (gg * (nc * nc / r + nc * D0 * n0["Y"] / r) + D0 * nZ / a + tail) * UP

    def curvature(s, rb):
        """C with |X'F_M''(x)(h, k)| <= C |h| |k| on |x - x0| <= rb (Lemma C): Cauchy in two variables on circles of radius (r2 - rb)/2, the majorants of the exponential"""
        r, n0, best = s.rho, s.n0, math.inf
        for r2 in (0.05, 0.1, 0.2, 0.4, 0.8, 1.0, 1.5, 2.0):
            if r2 >= 0.99 * s.w or r2 <= 2 * rb: continue
            k = 1 / (1 - r2 / s.w); g2 = math.exp(r * (n0["E"] + n0["Y"] * r2 + r2 * r2 / 2) / 2); best = min(best, 4 * s.XA * k * k * g2 * g2 * (n0["Y"] + r2) / r / (r2 - rb) ** 2)
        return best * UP

    def evaluate(s, M, P):
        """Z_M, R_M, C_M and the closure of Lemma 2 for the parameters P = (sigma, tau, m0, sigma_d, shift)"""
        sg, tau, m0, sd, sh = P; L = s.L; fin = M < math.inf; z = (lambda M, m, sg, tau: s.rows(M, m, sg, tau)) if fin else (lambda M, m, sg, tau: 0.0)
        dn, dm = z(M, L["M2"], sg, tau), z(M, m0, sg, tau); D = s.direct(M, m0 + 2, sd, sh); val = s.rows(M, 0, sg) if fin else 0.0
        parts = dict(near=L["near"] + dn, high_wide=max(L["high"], L["wide"]) + dm, direct=D, omega=L["omega"] + val / s.w); Z = max(parts.values()); R = L["R"] + val
        rb = 1e-6; C = s.curvature(rb); r = 2 * R / (1 - Z) if Z < 1 else math.inf; rbig = (1 - Z) / (2 * C) if Z < 1 else 0.0; kappa = Z + C * rbig
        ok = Z < 1 and R + (Z - 1) * r + C * r * r / 2 < 0 and Z + C * r < 1 and rbig <= rb
        return dict(M=M, sigma=sg, tau=tau, m0=m0, sigma_direct=sd, shift=sh, **{"Z_" + k: v for k, v in parts.items()}, Z_M=Z, R_M=R, C_M=C, r=r, r_big=rbig, kappa=kappa, closes=ok)

    def search(s, M):
        """the P with the smallest Z_M at M (a grid), None when no P has m0 + 2 - shift above the block"""
        best, L = None, s.L; m0s = sorted({m for m in range(L["M2"] + 2, M, 6) if m % 2} | {M - 2 * k - 1 for k in range(0, 30) if (M - 2 * k - 1) % 2 and M - 2 * k - 1 > L["M2"]})
        for sg, tau, m0 in itertools.product(s.sig, (0.1, 0.25, 0.5, 1.0, 2.0), m0s):
            dm, dn = s.rows(M, m0, sg, tau), s.rows(M, L["M2"], sg, tau)
            if max(L["high"], L["wide"]) + dm >= 0.97 or L["near"] + dn >= 0.97: continue
            for sd, sh in itertools.product(s.sig, (20, 30, 40, 50, 60, 70, 80, 100, 130, 160, 200, 250)):
                if m0 + 2 - sh <= s.Mb + 8: continue
                Z = max(L["near"] + dn, max(L["high"], L["wide"]) + dm, s.direct(M, m0 + 2, sd, sh), L["omega"] + s.rows(M, 0, sg) / s.w)
                if best is None or Z < best[0]: best = (Z, (sg, tau, m0, sd, sh))
        return best


def main():
    log = read_log(args[0]); B = Bounds(log, json.load(open(args[1]))); Mmax = int(kw.get("Mmax", 2001)); zcap = float(kw.get("zcap", 0.95)); first = None
    print("log:", {k: v for k, v in log.items()})
    for M in range(log["M2"] + 2, Mmax + 1, 2):
        b = B.search(M)
        if b is None or b[0] > zcap: continue
        o = B.evaluate(M, b[1])
        if o["closes"]: first = (M, b[1], o); break
    if first is None: print(f"no odd M up to {Mmax} closes with Z_M <= {zcap}"); return 1
    M0, P, o = first; print(f"M0 = {M0}, P = (sigma, tau, m0, sigma_d, shift) = {P}"); rows = [B.evaluate(M, P) for M in [M0, M0 + 2, M0 + 20, M0 + 100, 2 * M0 + 1, 10 ** 3 + 1, 10 ** 4 + 1, 10 ** 6 + 1, math.inf]]
    for r in rows: print({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    z = [r["Z_M"] for r in rows]; mono = all(a >= b - 1e-12 for a, b in zip(z, z[1:])); print("Z_M does not grow with M, all rows close:", mono and all(r["closes"] for r in rows))
    with open(args[2], "w", newline="") as f: w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    return 0


if __name__ == "__main__": sys.exit(main())
