#!/usr/bin/env python3
"""The endpoint data of Lemma J at M harmonics from the formal series alone (proof/B3_scope.md 17.3). Numerical evidence.

Lemma J (b8m3_lcj.py) bounds three quantities of the light-cone-gauge solution at the end x* = (n u*)^(1/2) of the Stokes segment by
the bound algebra: ||Lambda^-1(x*)|| = ||(A^K)^-1 D^K||, |Phi^-(x*)| and sup ||H'||. This script evaluates the same three for the formal
series Z^K' (order K' = --K, default 6) at the box centre in mpmath (80 digits), through hj_probe.lemmaJ_data, which shares no bound
algebra with the certificate (it shares b8m_formal's series and b8m_model's matrices). The certified value must be at least the series
value (the certificate bounds the true solution over a box and a band; the series is its first terms at the centre), and not more
than --factor (default 4; 6 for |Phi^-|, whose bound is looser: ratio 0.35 at M = 1, 0.25 at M = 3) times it. M-specific parts it reads independently of b8m3_lcj.py: the 4 x 4 multiplication matrices of
c, [c beta] and Omega = diag(i mu w), the l^1 operator norms.

    python3 b8m3_lcj_probe.py --M=3 --json=b8m3_lcj_zb0.003495_L100.json [--K=6] [--ustar=U]     exit 0 if every ratio is in [1/factor, 1]
    --mutate=scale   the series value of ||Lambda^-1|| multiplied by 100: must fail (exit 1)
    --mutate=omega   Omega = i mu w replaced by i mu w / 3 on the series side: caught at M = 3 (exit 1), not at M = 1 (exit 0)
Needs mpmath and python-flint.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
import hj_probe as HP                  # noqa: E402  (parses argv)
sys.argv = [sys.argv[0]]
import mpmath as mp                    # noqa: E402
from flint import ctx                  # noqa: E402
import b8m_formal as MF                # noqa: E402
import b8m_atoms as AT                 # noqa: E402
import b8m3_cert as C3                 # noqa: E402


def series_setup(M, K):
    mp.mp.dps = 80
    ctx.prec = 400
    if M == 3:
        F, om, _ = C3.box_params("point")
    else:
        F, om = MF.params("0", "0", M=1)
    fs = MF.formal(K, F, om, M=M)
    to_mp = lambda z: mp.mpc(mp.mpf(z.real.mid().str(100, radius=False)), mp.mpf(z.imag.mid().str(100, radius=False)))
    co = {c: {k: {m: [to_mp(z) for z in fs[c][k][m].coeffs()] for m in (fs["O"] if c in ("V", "S", "Dl") else fs["E"])}
              for k in range(len(fs[c]))} for c in ("V", "S", "Dl", "be", "c")}
    w = to_mp(om)
    if MUT == "omega":
        w = w / 3
    return dict(co=co, w=w, O=fs["O"], E=fs["E"], K=K)


def main():
    M = int(OPTS.get("M", "3"))
    K = int(OPTS.get("K", "6"))
    cert = json.load(open(os.path.join(HERE, OPTS["json"]) if not os.path.isabs(OPTS["json"]) else OPTS["json"]))
    L0, ustar = float(cert["L0"]), float(OPTS.get("ustar", cert["ustar"]))
    fac = float(OPTS.get("factor", "4"))
    st = series_setup(M, K)
    n = mp.exp(mp.mpf(L0))
    x = mp.sqrt(n * mp.mpf(ustar))
    d = HP.lemmaJ_data(st, x, n)
    if MUT == "scale":
        d["Linv"] *= 100
    print(f"M = {M}, ln n = {L0}, u* = {ustar}, series order K = {K}, x* = {float(x):.4g}")
    ok = True
    for key, nm, f in (("Linv", "||Lambda^-1(x*)||", fac), ("Phim", "|Phi^-(x*)|", 1.5 * fac), ("hH", "||H'|| at x*", fac)):
        r = d[key] / cert[key]
        good = (1 / f) <= r <= 1.0
        ok &= good
        print(f"  {nm}: series {d[key]:.4e}, certified bound {cert[key]:.4e}, ratio {r:.3f}: {'ok' if good else 'FAILS'}")
    print("RESULT:", "ok" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
