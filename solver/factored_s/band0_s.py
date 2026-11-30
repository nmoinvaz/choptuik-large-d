"""Step 3 of #1126, band 0: the order the slow factor A_0 needs for --bar (1e-64) at form S's last node.

In the band split Y = sum_j E^j A_j with deg A_j < N = n/2 (derive_s.py check 12), A_0 is Y's first N coefficients,
so for K < N A_0's series is form S's own horizon series to order K. It is computed here by mobius_mp.py (the mpmath
reference of form_s.rs horizon_mob, through profile_s.profile) at any D and in any Moebius variable
t = (1 - z)/(1 + a z): the horizon data Q_0 = 2 m_h, c_0 = 1 and omega = 2 pi/Delta do not depend on a.

For each field (U, V, X, c) the tail T_k = |sum_(i=k)^K y_i t_l^i| (2-norm over theta) is formed, and k_0 is the first
order from which T_k <= bar |Y_K(t_l)| for every later k. The field's order is k_0; the state's is the largest.
The ratio rho = median of |y_(k+1)|/|y_k| t_l over the last half of the orders below k_0 is the decay per order.

Pass criteria, fixed before the runs:
  - k_0 is found with at least 20 orders to spare (k_0 <= K - 20), and the last term |y_K| t_l^K is at most bar 1e-3
    |Y_K(t_l)|, so that orders past K cannot move the tail above the bar while the decay holds. Otherwise the run
    reports "beyond K" and fails.
  - planted truth (--planted): y_k = rho^k t_l^(-k) on every theta point, whose tail is rho^k/(1 - rho) exactly, so
    k_0 = ceil(ln(bar (1 - rho))/ln rho) up to the ratio to |Y|; the measured k_0 must equal the exact one computed in
    mpmath for rho = 0.3, 0.5, 0.8. --mutate=term uses the last term instead of the tail and must FAIL.

The criterion across D (A_0's order grows at most 2x from D 10^3 to 10^5) is judged on the runs' --out files together.

--two_pi dd forms omega with hp's 2 pi and --dmat hp uses hp's d/dtheta matrices (profile_s.py), as a comparison
with a converged state's rows needs.

--dDelta X adds X to the state's Delta before the series is formed (horizon data off the converged state). The run
then reports, for K > N, the largest term of order >= N against |Y_K(t_l)|: the band E^1 A_1's size at the last node.

    python3 band0_s.py --planted [--mutate=term]
    python3 band0_s.py STATE.npz --mobius DIR --K K [--hmob A] [--two_pi exact|dd] [--dmat exact|hp] [--dps P]
        [--bar B] [--dDelta X]
        [--coef COEF.npz] [--out OUT.json]

DIR holds mobius_mp.py (git show origin/wip/large-d-inner:solver/inner_large_d/mobius_mp.py). Exit status 1 when a
check fails.
"""
import json
import math
import sys

import mpmath as mp
import numpy as np

from profile_s import opts, profile


def k0_of(terms, total, bar, mode="tail"):
    """terms[k] = y_k t_l^k (lists over theta) for k = 0..K, total = Y_K(t_l); the first k from which the tail (or, with
    mode "term", the term) stays at most bar |total|"""
    K = len(terms) - 1
    nt = mp.sqrt(mp.fsum(v * v for v in total))
    acc = [mp.mpf(0)] * len(total)
    tails = [None] * (K + 1)
    for k in range(K, -1, -1):
        acc = [acc[i] + terms[k][i] for i in range(len(total))]
        src = acc if mode == "tail" else terms[k]
        tails[k] = mp.sqrt(mp.fsum(v * v for v in src)) / nt
    k0 = None
    for k in range(K, -1, -1):
        if tails[k] > bar:
            k0 = k + 1
            break
    if k0 is None:
        k0 = 0
    return k0, [float(mp.log10(t)) if t > 0 else -1e9 for t in tails]


def planted(mutate):
    mp.mp.dps = 80
    bar, ok = mp.mpf("1e-64"), True
    for rho in ("0.3", "0.5", "0.8"):
        rho = mp.mpf(rho)
        K = int(math.ceil(80 / -math.log10(float(rho))))
        terms = [[rho ** k] * 3 for k in range(K + 1)]
        total = [mp.fsum(rho ** k for k in range(K + 1))] * 3
        k0, _ = k0_of(terms, total, bar, "term" if mutate else "tail")
        # exact: the tail from k to K over |Y_K| is (rho^k - rho^(K+1))/(1 - rho^(K+1))
        ex = next(k for k in range(K + 2) if all((rho ** j - rho ** (K + 1)) / (1 - rho ** (K + 1)) <= bar
                                                 for j in range(k, K + 1)))
        good = k0 == ex
        ok &= good
        print("planted rho %s K %d: k_0 %d, exact %d %s" % (mp.nstr(rho, 2), K, k0, ex, "PASS" if good else "FAIL"))
    print("planted:", "PASS" if ok else "FAIL")
    return ok


def main():
    o, pos = opts(sys.argv[1:])
    if "planted" in o:
        sys.exit(0 if planted(o.get("mutate") == "term") else 1)
    path = pos[0]
    K, dps = int(o["K"]), int(o.get("dps", "100"))
    bar = mp.mpf(o.get("bar", "1e-64"))
    hmob = float(o["hmob"]) if "hmob" in o else None
    tp, dm = o.get("two_pi", "exact"), o.get("dmat", "exact")
    mt, a, ln, sec, Dl, coef = profile(path, o["mobius"], K, dps, hmob, o.get("dDelta", "0"), tp, dm)
    if "coef" in o:
        np.savez_compressed(o["coef"], **coef, dps=dps, ks=K, Delta=str(Dl), a=a, two_pi=tp, dmat=dm)
    n = float(mt["D"]) - 2
    zl = mp.mpf(float(mt["nodes"][-1])) ** 2
    tl = (1 - zl) / (1 + mp.mpf(a) * zl)
    print("state %s D %g M %d a %g K %d dps %d t_l %.6f N %d: %.0f s" % (path, mt["D"], mt["M"], a, K, dps, float(tl),
                                                                       int(n // 2), sec), flush=True)
    res, ok = {}, True
    for nm in ("U", "V", "X", "c"):
        ys = [[mp.mpf(v) for v in row] for row in coef[nm]]
        terms = [[v * tl ** k for v in ys[k]] for k in range(K + 1)]
        total = [mp.fsum(terms[k][i] for k in range(K + 1)) for i in range(len(ys[0]))]
        k0, tails = k0_of(terms, total, bar)
        nt = mp.sqrt(mp.fsum(v * v for v in total))
        tn = [mp.sqrt(mp.fsum(v * v for v in terms[k])) for k in range(K + 1)]
        last = tn[K] / nt
        rr = [float(tn[k + 1] / tn[k]) for k in range(max(1, k0 // 2), max(2, min(k0, K))) if tn[k] > 0]
        rho = float(np.median(rr)) if rr else float("nan")
        good = k0 <= K - 20 and last <= bar * mp.mpf("1e-3")
        ok &= good
        nb = int(n // 2)
        top = max(tn[nb:]) / nt if K >= nb else None
        res[nm] = dict(k0=k0, rho=rho, last_term=float(mp.log10(last)) if last > 0 else -1e9, tail_log10=tails,
                       verdict="PASS" if good else "beyond K",
                       band1_top=float(mp.log10(top)) if top else None)
        print("  %-2s k_0 %4d  rho %.4f  last term 1e%.1f  %s%s" % (
            nm, k0, rho, res[nm]["last_term"], res[nm]["verdict"],
            "  largest term of order >= N 1e%.1f" % res[nm]["band1_top"] if top else ""), flush=True)
    k0s = max(r["k0"] for r in res.values())
    print("band 0: order %d of N %d (%s)" % (k0s, int(n // 2), "PASS" if ok else "FAIL"), flush=True)
    if "out" in o:
        with open(o["out"], "w") as f:
            json.dump(dict(state=path, D=mt["D"], M=mt["M"], a=a, n=n, K=K, dps=dps, bar=float(bar), t_l=float(tl),
                           dDelta=o.get("dDelta", "0"), two_pi=tp, dmat=dm,
                           Delta=Dl, seconds=sec, k0=k0s, fields=res, log_norm=ln, verdict="PASS" if ok else "FAIL"), f)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
