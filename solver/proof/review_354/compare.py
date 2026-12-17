"""Term-by-term comparison of b3_gevrey_certificate.py's Phi with this review's Phi' (issue #354, step 4).

Written after this review's Phi' and recursion were committed (66c23bf7) and its own results recorded (357be28d).
cert_terms() transcribes the certificate's Phi (b3_gevrey_certificate.py lines 46-56) into named groups of the
pieces of outer_rec.py, so that each of its terms can be evaluated beside Phi' and audited on the actual norms.

Checks (exit 1 if any fails):
    (T1) the certificate's own t1, replicated from its float bisection, and Phi(t1, V) <= V re-checked in exact
         rationals for V built as the certificate builds it, and at the printed (t1, V); also t0 of Phi' with the
         certificate's 3 t b in place of 2 t b (reported, no bar);
    (T2) each term of Phi against its term(s) of Phi' at the certificate's (t1, V): equal, or the certificate's
         larger, except where listed as a difference of form;
    (T3) the term audit of review.py with the certificate's terms, k <= 40;
    (T4) the printed interval around 1/sqrt 2 where |2 Phi(x)| < t1, checked at its endpoints in mpmath interval
         arithmetic (2 Phi = log(x^2 / (1 - x^2)) is increasing, so the endpoints decide).

    python3 compare.py [--config=all|centre0.75|centre1.05|lc1.05] [--K=40] [--mutate=widen]
--mutate=widen moves each printed endpoint outward by 1e-4: (T4) must fail.
"""

import math
import os
import re
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import outer_rec as orec  # noqa: E402
import phi_prime as pp  # noqa: E402
import review as rv  # noqa: E402

# the certificate's terms, as groups of outer_rec pieces (b3_gevrey_certificate.py lines 49-56)
GROUPS = {
    "m": [
        (("m.D0",), "m0", lambda t, V, P: P["m0"] + 0 * t),
        (("m.xS", "m.iwxS"), "rho (1 + w/2) s", lambda t, V, P: P["rho"] * (1 + P["omega"] * P["half"]) * V["s"]),
        (("m.UD1", "m.UD0"), "(1 + t) mu m / 2", lambda t, V, P: (1 + t) * V["mu"] * V["m"] * P["half"]),
        (("m.GD",), "g m", lambda t, V, P: V["g"] * V["m"]),
    ],
    "s": [
        (("s.x2D", "s.iwxD"), "(2 rho + w rho) t m", lambda t, V, P: (2 * P["rho"] + P["omega"] * P["rho"]) * t * V["m"]),
        (("s.xS", "s.xGS"), "2 t (1 + g) s", lambda t, V, P: 2 * t * (1 + V["g"]) * V["s"]),
        (("s.CB1",), "(g + t b + t g b) s", lambda t, V, P: (V["g"] + t * V["b"] + t * V["g"] * V["b"]) * V["s"]),
        (("s.CB0",), "t (1 + g)(1 + t b) s", lambda t, V, P: t * (1 + V["g"]) * (1 + t * V["b"]) * V["s"]),
    ],
    "b": [
        (("b.Q", "b.BQ"), "t (1 + t b) q", lambda t, V, P: t * (1 + t * V["b"]) * V["q"]),
        (("b.xB",), "2 t b + t b", lambda t, V, P: 2 * t * V["b"] + t * V["b"]),
        (("b.BB1",), "t b^2", lambda t, V, P: t * V["b"] * V["b"]),
        (("b.BB0",), "t^2 b^2", lambda t, V, P: t * t * V["b"] * V["b"]),
    ],
    "mu": [(("mu.B", "mu.GB"), "(1 + g) b", lambda t, V, P: (1 + V["g"]) * V["b"])],
    "g": [(("g.U1", "g.U0"), "(1 + t) mu GF", lambda t, V, P: (1 + t) * V["mu"] * P["gamma"])],
    "kap": [(("kap.1", "kap.G", "kap.B", "kap.GB"), "(1 + g)(1 + t b)", lambda t, V, P: (1 + V["g"]) * (1 + t * V["b"]))],
    "q": [(("q.SS", "q.DD"), "s^2 + m^2", lambda t, V, P: V["s"] * V["s"] + V["m"] * V["m"])],
}
# where the certificate's term is not pointwise >= Phi''s: the s row's last term substitutes the kappa row
FORM_DIFFERENCES = {"s.CB0"}


def cert_phi(t, V, P):
    out = {}
    for row, lst in GROUPS.items():
        acc = 0
        for _, _, f in lst:
            acc = acc + f(t, V, P)
        out[row] = acc
    return out


def cert_t1_and_V(gauge, rho_s, A="2.72", w="1.0"):
    """The certificate's t1 and V, replicated: its float bisection (same expressions, same order), then V rounded up
    to rationals and three steps of V <- Phi(t1, V) in exact rationals (the certificate rounds these up in arb)."""
    GF = 1.0 if gauge == "lc" else 0.5

    def Phi(t, V, rho, m0, om):  # b3_gevrey_certificate.py lines 46-56, floats
        m, s, be, mu, g, ka, q = V
        return [m0 + rho * (1 + om / 2) * s + (1 + t) * mu * m / 2 + g * m,
                (2 * rho + om * rho) * t * m + 2 * t * (1 + g) * s
                + (g + t * be + t * g * be) * s + t * (1 + g) * (1 + t * be) * s,
                t * (1 + t * be) * q + 2 * t * be + t * be * be + t * be + t * t * be * be,
                (1 + g) * be,
                (1 + t) * mu * GF,
                (1 + g) * (1 + t * be),
                s * s + m * m]

    def float_fixed(t, rho, m0, om, it=20000):
        V = [0.0] * 7
        for _ in range(it):
            W = Phi(t, V, rho, m0, om)
            if max(W) > 1e12:
                return None
            if max(abs(a - b) / (1 + abs(a)) for a, b in zip(V, W)) < 1e-14:
                return W
            V = W
        return None

    rho_f, A_f, w_f = float(rho_s), float(A), float(w)
    om_f = 2 * math.pi / 1.64389375 * w_f
    m0_f = A_f * rho_f
    lo, hi = 1e-6, 1.0
    for _ in range(45):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if float_fixed(mid, rho_f, m0_f, om_f) is not None else (lo, mid)
    tmax = lo
    t1_f = 0.97 * tmax
    Vf = float_fixed(0.5 * (t1_f + tmax), rho_f, m0_f, om_f)
    qr = lambda f, den: Fraction(f).limit_denominator(den)  # noqa: E731
    t1 = qr(t1_f, 10**9)
    Vl = [qr(v * (1 + 1e-9), 10**12) + Fraction(1, 10**12) for v in Vf]
    order = ("m", "s", "b", "mu", "g", "kap", "q")
    V = dict(zip(order, Vl))
    P = pp.params(gauge, Fraction(rho_s))
    for _ in range(3):
        V = cert_phi(t1, V, P)
    return tmax, t1, V


def t0_with_3tb(P):
    """t0 of Phi' with its b row's 2 t b replaced by the certificate's 3 t b (to locate the difference in t0)."""
    orig = pp.terms

    def terms3(t, V, P):
        T = orig(t, V, P)
        T["b"] = [(n, 3 * t * V["b"] if n == "b.xB" else x) for n, x in T["b"]]
        return T

    pp.terms = terms3
    try:
        lo, _ = pp.float_t0(P, rel=1e-8)
    finally:
        pp.terms = orig
    return lo


def endpoints_check(t1, lo_s, hi_s, widen=0):
    """|log(x^2/(1-x^2))| < t1 at both printed endpoints, in mpmath intervals."""
    iv = mp.iv
    iv.prec = 200
    t = iv.mpf([t1.numerator, t1.numerator]) / t1.denominator
    out = []
    for xs, sgn in ((lo_s, -1), (hi_s, 1)):
        x = iv.mpf(xs) + sgn * widen
        two_phi = iv.log(x * x / (1 - x * x))
        ok = abs(two_phi).b < t.a
        out.append((xs, two_phi, ok))
    return out


def main(argv):
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    names = list(rv.CONFIGS) if opts.get("config", "all") == "all" else [opts["config"]]
    K = int(opts.get("K", 40))
    widen = Fraction(1, 10**4) if opts.get("mutate") == "widen" else 0
    ok_all = True
    for name in names:
        gauge, rho_s, logname = rv.CONFIGS[name]
        P = pp.params(gauge, Fraction(rho_s))
        t1p, Vp, _ = rv.read_cert_log(logname)
        print(f"== {name}" + ("  [MUTATED: widen]" if widen else ""))

        # (T1)
        tmax, t1, Vc = cert_t1_and_V(gauge, rho_s)
        okc = all(v <= Vc[k] for k, v in cert_phi(t1, Vc, P).items())
        okp = all(v <= Vp[k] for k, v in cert_phi(t1p, Vp, P).items())
        print(f"(T1) replicated: t_max {tmax:.10g} (printed {re.search(r'bisection\): ([0-9.]+)', open(os.path.join(rv.PROOF, logname)).read()).group(1)}),"
              f" t1 = {t1} = {float(t1):.10g} (printed {t1p}; printed {'above' if t1p > t1 else 'at or below'} the certified t1)")
        print(f"     V as replicated: " + ", ".join(f"{k} {float(Vc[k]):.7g}" for k in pp.VARS))
        print(f"     Phi(t1, V) <= V exactly: replicated (t1, V) {'PASS' if okc else 'FAIL'}; printed (t1, V) {'PASS' if okp else 'FAIL'}")
        lo3 = t0_with_3tb(P)
        lo2, _ = pp.float_t0(P, rel=1e-8)
        print(f"     t0 of Phi' {lo2:.8f}; of Phi' with the certificate's 3 t b in the b row {lo3:.8f} "
              f"(the certificate's t_max {tmax:.8f})")
        printed_phi = {}
        for line in open(os.path.join(rv.PROOF, logname)).read().splitlines():
            mm = re.match(r"\s+(.+?)\s+V = [0-9.eE+-]+\s+Phi\(t1, V\) <= ([0-9.eE+-]+)", line)
            if mm:
                printed_phi[rv.LOG_LABELS[mm.group(1).strip()]] = float(mm.group(2))
        Fc = cert_phi(t1, Vc, P)
        dev = max(abs(float(Fc[k]) / printed_phi[k] - 1) for k in pp.VARS)
        print(f"     Phi(t1, V) at the replicated (t1, V) against the printed upper values: largest relative "
              f"difference {dev:.1e} (7 printed digits)")
        ok_all &= okc and okp

        # (T2) term by term at the printed (t1, V)
        mine = {n: x for row in pp.terms(t1p, Vp, P).values() for n, x in row}
        print("(T2) term | Phi (certificate) | Phi' (this review) | certificate / Phi'")
        okt = True
        for row, lst in GROUPS.items():
            for pieces, label, f in lst:
                c = f(t1p, Vp, P)
                m = sum(mine.get(p, 0) for p in pieces)
                rel = "equal" if c == m else ("certificate larger" if c > m else "certificate SMALLER")
                tag = ""
                if c < m:
                    if set(pieces) <= FORM_DIFFERENCES:
                        tag = " (form: t kappa s against t (1+g)(1+t b) s; valid, see notes 8.3)"
                    else:
                        okt = False
                print(f"     {row:3s} {label:22s} {float(c):.10g}  {float(m):.10g}  {float(c / m) if m else float('inf'):.10f} {rel}{tag}")
        print(f"     (T2): {'PASS' if okt else 'FAIL'}")
        ok_all &= okt

        # (T3) audit with the certificate's terms
        r = orec.run_series(K, gauge=gauge)
        old = mp.mp.prec
        mp.mp.prec = 340
        ns = rv.norm_series(r, mp.mpf(rho_s), K)
        V = {v: rv.TPS(ns[v]) for v in pp.VARS}
        t = rv.TPS([mp.mpf(0), mp.mpf(1)] + [mp.mpf(0)] * (K - 1))
        Pm = pp.to_mp(P, 100)
        f_ = [mp.factorial(k) for k in range(K + 1)]
        worst, where = mp.mpf(0), None
        for row, lst in GROUPS.items():
            for pieces, label, f in lst:
                b = f(t, V, Pm)
                for k in range(K + 1):
                    pk = r["pieces"][row].get(k, {})
                    poly = orec.padd(*[pk[p] for p in pieces if p in pk]) if any(p in pk for p in pieces) else []
                    a = orec.pnorm(poly, mp.mpf(rho_s)) / f_[k]
                    if a == 0:
                        continue
                    ratio = a / b.c[k] if b.c[k] > 0 else mp.inf
                    if ratio > worst:
                        worst, where = ratio, (label, k)
        oka = worst <= 1 + rv.AUDIT_TOL
        print(f"(T3) audit with the certificate's terms, k <= {K}: largest {mp.nstr(worst, 8)} at {where}: "
              f"{'PASS' if oka else 'FAIL'}")
        mp.mp.prec = old
        ok_all &= oka

        # (T4)
        txt = open(os.path.join(rv.PROOF, logname)).read()
        lo_s, hi_s = re.search(r"on \[([0-9.]+), ([0-9.]+)\]", txt).groups()
        res = endpoints_check(t1, lo_s, hi_s, widen=mp.mpf(widen.numerator) / widen.denominator if widen else 0)
        okx = all(o for _, _, o in res)
        for xs, tp, o in res:
            print(f"(T4) x = {xs}{' -/+ 1e-4' if widen else ''}: 2 Phi(x) in [{float(tp.a):.9f}, {float(tp.b):.9f}], "
                  f"|2 Phi| < t1 = {float(t1):.8g}: {'yes' if o else 'NO'}")
        iv = mp.iv
        iv.prec = 200
        for lab, tt in (("certificate's t1", t1), ("printed t1", t1p)):
            ti = iv.mpf([tt.numerator, tt.numerator]) / tt.denominator
            xlo = 1 / iv.sqrt(1 + iv.exp(ti))  # 2 Phi(x) = -t
            xhi = 1 / iv.sqrt(1 + iv.exp(-ti))  # 2 Phi(x) = +t
            lo5 = math.ceil(float(xlo.b) * 1e5) / 1e5
            hi5 = math.floor(float(xhi.a) * 1e5) / 1e5
            print(f"     |2 Phi(x)| < t1 exactly on ({float(xlo.b):.9f}, {float(xhi.a):.9f}) for the {lab}; "
                  f"rounded inward [{lo5:.5f}, {hi5:.5f}]")
        print(f"     (T4): {'PASS' if okx else 'FAIL'}")
        ok_all &= okx
    print("COMPARE PASS" if ok_all else "COMPARE FAIL")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
