#!/usr/bin/env python3
"""#1131: band 1's amplitude b_0 in the leading-order (Gauss) model, where it is Prop. 4's Stokes multiplier.

Model (math paper, Prop. 4): y = x 2F1(alpha, beta; kappa; x^2), alpha = (1+s)/2, beta = (2+s)/2, kappa = (n+1)/2,
N = n/2. At the light cone t0 = 1 - x^2 the solution regular there is F(alpha, beta; c; t0), c = 2+s-N (Gauss's
connection formula, DLMF 15.8.4), with Taylor coefficients h_k = (alpha)_k (beta)_k / ((c)_k k!). Its partner is
t0^sigma, sigma = 1-c = N-1-s. The factored form's horizon variable t (Mobius parameter a) has t0 = (1+a)t/(1+at),
E_N = ((1+a)t/(1-t))^N = e^(-n Phi), and band 1's amplitude is b_0(a) = [t^N] F / (1+a)^N (#1129, check 4).

Checks; each control must fail the check it targets and only that one:
  G1  h_N = C(n,s) R(N,s) exactly, with C = Gamma(kappa) Gamma(s+1-n/2) / (Gamma(alpha) Gamma(beta)), Prop. 4's
      light-cone coefficient, and R = -(N-1-s) Gamma(N+alpha) Gamma(N+beta) / (Gamma(N+1) Gamma(N+1/2) Gamma(2+s)).
      Control --mutate=C: Gamma(s-n/2) in place of Gamma(s+1-n/2).
  G2  b0_from_a1 (the transform used on #1129's stored a = 1 series) equals a Cauchy integral of mpmath's hyp2f1,
      which shares no recurrence with it. Control --mutate=binom: C(N, k-1) in place of C(N-1, k-1).
  G3  b_0(a) = h_N (1+a)^(sigma-N) [1 + (1/2+s)(1+s) a/N + O(1/N^2)]. Control --mutate=law: s(1+s) a/N.
  G4  R's 1/N expansion from ln Gamma(z+h) (DLMF 5.11.8) and the terms it needs for 25 digits at N = 499, 4999,
      49999, 499999 (D = 1e3 .. 1e6). Control --mutate=bern: the odd-k coefficients with their sign flipped.

    python3 gauss_b0.py [--mutate=C|binom|law|bern] [--out OUT.json]
    python3 gauss_b0.py --controls          # runs the four controls; exit 0 when each fails its own check only

Exit status 1 when a check fails (with --controls: when a control does not fire as required).

References: R. B. Dingle, Asymptotic Expansions: Their Derivation and Interpretation, Academic Press (1973);
G. Darboux, J. Math. Pures Appl. (3) 4 (1878) 5-56 and 377-416 (unverified); DLMF 5.11.8 and 15.8.4.
"""
import argparse
import json
import sys

import mpmath as mp

HALF = mp.mpf(1) / 2


def params(N, s):
    s = mp.mpmathify(s)
    return s, (1 + s) / 2, (2 + s) / 2, 2 + s - N


def h_coeffs(N, s, K):
    """h_0..h_K of F(alpha, beta; c; t0), the light-cone-regular solution in t0."""
    s, al, be, c = params(N, s)
    h = [mp.mpc(1)]
    for k in range(K):
        h.append(h[-1] * (al + k) * (be + k) / ((c + k) * (k + 1)))
    return h


def C_light(N, s, mutate=None):
    s, al, be, _ = params(N, s)
    g = s + 1 - N if mutate != "C" else s - N  # n/2 = N
    return mp.gamma(N + HALF) * mp.gamma(g) / (mp.gamma(al) * mp.gamma(be))


def lnG_ratio(N, s):
    """ln[Gamma(N+alpha) Gamma(N+beta) / (Gamma(N+1) Gamma(N+1/2))], exact."""
    _, al, be, _ = params(N, s)
    return mp.loggamma(N + al) + mp.loggamma(N + be) - mp.loggamma(N + 1) - mp.loggamma(N + HALF)


def R_exact(N, s):
    s = mp.mpmathify(s)
    return -(N - 1 - s) * mp.exp(lnG_ratio(N, s)) / mp.gamma(2 + s)


def R_coeffs(s, J, mutate=None):
    """c_k of ln R = ln[-(N-1-s) N^s / Gamma(2+s)] + sum_k c_k N^-k (DLMF 5.11.8, two Gamma ratios)."""
    _, al, be, _ = params(0, s)
    out = []
    for k in range(1, J + 1):
        d = mp.bernpoly(k + 1, al) - mp.bernpoly(k + 1, 1) + mp.bernpoly(k + 1, be) - mp.bernpoly(k + 1, HALF)
        ck = (-1) ** (k + 1) * d / (k * (k + 1))
        out.append(-ck if (mutate == "bern" and k % 2 == 1) else ck)
    return out


def R_asym(N, s, cks, J):
    s = mp.mpmathify(s)
    tot = mp.fsum(cks[k - 1] / mp.mpf(N) ** k for k in range(1, J + 1))
    return -(N - 1 - s) * mp.mpf(N) ** s * mp.exp(tot) / mp.gamma(2 + s)


def a1_series(h, K):
    """y1_k = [t^k] F(t0(t)) at a = 1, t0 = 2t/(1+t): y1_k = sum_m h_m 2^m (-1)^(k-m) C(k-1, m-1)."""
    y = [h[0]]
    for k in range(1, K + 1):
        y.append(mp.fsum(h[m] * mp.mpf(2) ** m * (-1) ** (k - m) * mp.binomial(k - 1, m - 1) for m in range(1, k + 1)))
    return y


def b0_weights(N, a, mutate=None):
    """w_k with b_0(a) = sum_{k=1}^N w_k y1_k, y1 the a = 1 series: w_k = 2^-N C(N-1, k-1) ((1-a)/(1+a))^(N-k)."""
    a = mp.mpf(a)
    r = (1 - a) / (1 + a)
    two = mp.mpf(2) ** (-N)
    w = [mp.mpf(0)]
    for k in range(1, N + 1):
        b = mp.binomial(N - 1, k - 1) if mutate != "binom" else mp.binomial(N, k - 1)
        w.append(two * b * r ** (N - k))
    return w


def b0_direct(h, N, a):
    """b_0(a) = sum_j C(N-1, j) h_(N-j) (-v)^j, v = a/(1+a), from the t0 series (exact)."""
    v = mp.mpf(a) / (1 + mp.mpf(a))
    out, b = [], mp.mpf(1)
    for j in range(N):
        out.append(b * h[N - j] * (-v) ** j)
        b = b * (N - 1 - j) / (j + 1)
    return mp.fsum(out)


def b0_cauchy(N, s, a, M=256):
    """[t^N] F(alpha, beta; c; t0(t)) / (1+a)^N on |t| = rho/3, rho = min(1, 1/a), by mpmath's hyp2f1."""
    _, al, be, c = params(N, s)
    a = mp.mpf(a)
    r = (1 if a <= 1 else 1 / a) / mp.mpf(3)
    acc = []
    for m in range(M):
        t = r * mp.expjpi(2 * mp.mpf(m) / M)
        acc.append(mp.hyp2f1(al, be, c, (1 + a) * t / (1 + a * t)) * t ** (-N))
    return mp.fsum(acc) / M / (1 + a) ** N


def lg(x):
    return float(mp.log10(abs(x))) if x != 0 else -999.0


def run(mutate=None, cache=None):
    cache = {} if cache is None else cache
    res, ok = {}, {}

    mp.mp.dps = 80
    rows = []
    for N, s in [(124, mp.mpc(0, '3.44')), (499, mp.mpc(0, '3.44')), (499, mp.mpc('0.3', '1.7')), (4999, mp.mpc('0.3', '1.7'))]:
        hN = h_coeffs(N, s, N)[N]
        dev = abs(hN / (C_light(N, s, mutate) * R_exact(N, s)) - 1)
        rows.append({"N": N, "s": mp.nstr(s, 4), "log10_hN": lg(hN), "dev": lg(dev)})
    res["G1"] = rows
    ok["G1"] = all(r["dev"] <= -50 for r in rows)

    mp.mp.dps = 100
    N, s = 40, mp.mpc('0.3', '1.7')
    h = h_coeffs(N, s, N)
    y1 = a1_series(h, N)
    rows = []
    for a in [0, 0.5, 2, 8]:
        key = (N, str(s), a)
        if key not in cache:
            cache[key] = b0_cauchy(N, s, a)
        bc = cache[key]
        w = b0_weights(N, a, mutate)
        bt = mp.fsum(w[k] * y1[k] for k in range(1, N + 1))
        bd = b0_direct(h, N, a)
        rows.append({"a": a, "log10_b0": lg(bc), "transform_vs_cauchy": lg(bt / bc - 1),
                     "direct_vs_cauchy": lg(bd / bc - 1)})
    res["G2"] = rows
    ok["G2"] = all(r["transform_vs_cauchy"] <= -30 for r in rows)

    mp.mp.dps = 60
    rows = []
    for s in [mp.mpc(0, '3.44'), mp.mpc('0.3', '1.7')]:
        hs = {N: h_coeffs(N, s, N) for N in (499, 4999)}
        for a in [0.5, 1, 2]:
            rr = {}
            for N in (499, 4999):
                hN = hs[N][N]
                law = (HALF + s) * (1 + s) if mutate != "law" else s * (1 + s)
                rr[N] = abs(b0_direct(hs[N], N, a) / (hN * (1 + mp.mpf(a)) ** (-1 - s)) - 1 - law * a / N)
            slope = (lg(rr[4999]) - lg(rr[499])) / (mp.log10(4999) - mp.log10(499))
            rows.append({"s": mp.nstr(s, 4), "a": a, "log10_r_499": lg(rr[499]), "log10_r_4999": lg(rr[4999]),
                         "slope": float(slope)})
    res["G3"] = rows
    ok["G3"] = all(-2.2 <= r["slope"] <= -1.8 for r in rows)

    mp.mp.dps = 80
    rows, g4 = [], True
    for s in [mp.mpc(0, '3.44'), mp.mpc('0.3', '1.7')]:
        cks = R_coeffs(s, 40, mutate)
        for N in (499, 4999, 49999, 499999):
            Rx = R_exact(N, s)
            J25, worst = None, 0.0
            for J in range(0, 40):
                err = abs(R_asym(N, s, cks, J) / Rx - 1)
                nxt = abs(cks[J] / mp.mpf(N) ** (J + 1))
                if J25 is None:
                    worst = max(worst, abs(lg(err) - lg(nxt)))
                if err <= mp.mpf(10) ** -25:
                    J25 = J
                    break
            rows.append({"s": mp.nstr(s, 4), "N": N, "D": 2 * N + 2, "J25": J25, "worst_err_vs_next": worst})
            g4 = g4 and J25 is not None and worst <= 1.0
    res["G4"] = rows
    ok["G4"] = g4
    return res, ok


def show(res, ok):
    for g in ("G1", "G2", "G3", "G4"):
        print(f"{g}: {'PASS' if ok[g] else 'FAIL'}")
        for r in res[g]:
            print("   ", "  ".join(f"{k} {v:.3f}" if isinstance(v, float) else f"{k} {v}" for k, v in r.items()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mutate", choices=["C", "binom", "law", "bern"])
    p.add_argument("--controls", action="store_true")
    p.add_argument("--out")
    o = p.parse_args()
    if o.controls:
        target = {"C": "G1", "binom": "G2", "law": "G3", "bern": "G4"}
        cache, good, rep = {}, True, {}
        for m, g in target.items():
            _, ok = run(m, cache)
            fired = (not ok[g]) and all(ok[x] for x in ok if x != g)
            rep[m] = {k: ("PASS" if v else "FAIL") for k, v in ok.items()}
            print(f"--mutate={m}: " + " ".join(f"{k} {v}" for k, v in rep[m].items())
                  + f"  -> {'fires on ' + g + ' only' if fired else 'DOES NOT FIRE AS REQUIRED'}")
            good = good and fired
        if o.out:
            with open(o.out, "w") as f:
                json.dump(rep, f, indent=1)
        sys.exit(0 if good else 1)
    res, ok = run(o.mutate)
    show(res, ok)
    if o.out:
        with open(o.out, "w") as f:
            json.dump({"mutate": o.mutate, "ok": ok, "res": res}, f, indent=1)
    sys.exit(0 if all(ok.values()) else 1)


if __name__ == "__main__":
    main()
