#!/usr/bin/env python3
"""(H-J) below ln n0 = 73.89 (#366; proof/HJ_scope.md): numerical probe.  Numerical evidence, not a certificate.

Lemma J (proof/B_chain.md section 14, solver/proof/b8m_lcj.py) needs, on the Stokes segment (1, x*], x* = (n u*)^(1/2),
u* = 0.0081, the class K_h of Lemma LC (b8m_lc.py) in the bands L, Na, Nb, F. The arc-mode record of Lemma LC at ln n0
from 45 stops at |x| = n^0.3, and x*/n^0.3 = u*^(1/2) n^0.2. Subcommands:

  segment            the segment's geometry at ln n = 45, 50, 73.89 (analytic)
  route2 L0          Route 2 of HJ_scope.md: the unmodified b8m_lc.py closure (--lip) and b8m_lcj.py with the outer
                     radius pinned at Z_B = 0.0085 (kappa1 = 0.6 L0/73.89, so R_out(n0)^2/n0 = Z_B, Lemma D' of
                     B_chain.md section 1) instead of kappa1 = 0.6.  Only GeoLC's kappa1 argument is changed (by a
                     patch of the module attribute; b8m_lc.py's main has no option for it).
                     Writes ROUTE2_DIR/route2_L<L0>.log, _lip.json, _lcj.json, _lcj.out
  series L0          quantities Lemma J reads that come from the formal series alone, at x*, evaluated by mpmath from
                     b8m_formal's series with no bound algebra: ||Lambda^-1(x*)||, |Phi^-(x*)|, sup||H'|| ; and the
                     remainder proxy R_K' = Z^K' - Z^K along the segment against h w of a record
  b5                 B5(1)'s state bound on the segment: W = Z_out^K' - Z_in in B5's variables against x_j m_j / n
  check              the planted case and the controls (exit 0 only if every check passes and every mutation is caught)

    python3 hj_probe.py check [--mutate=NAME]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
USTAR = 0.0081
ZB_L0 = 73.89          # the certified run: kappa1 = 0.6 at ln n0 = 73.89, so Z_B = 0.6 / (cos(0.3) 73.89) = 0.0085


def segment(L):
    import math
    n03 = math.exp(0.3 * L)
    xs = math.sqrt(USTAR) * math.exp(L / 2)
    return dict(L=L, n03=n03, xstar=xs, ratio=xs / n03)


def cmd_segment():
    print("ln n    n^0.3        x*           x*/n^0.3")
    for L in (45, 50, 73.89):
        s = segment(L)
        print(f"{L:<7} {s['n03']:.3e}   {s['xstar']:.3e}   {s['ratio']:.3e}")


def cmd_route2():
    L0 = ARGS[1]
    out = os.path.expanduser(OPTS.get("dir", "~/out366j"))
    tag = f"route2_L{L0}"
    log, lip = os.path.join(out, tag + ".log"), os.path.join(out, tag + "_lip.json")
    sys.argv = ["b8m_lc.py", "4", L0, "--rA=2e-6", "--rW=2e-6", f"--log={log}", f"--lipout={lip}"] + \
        (["--lip"] if "nolip" not in OPTS else [])
    import b8m_lc as LC
    from flint import arb
    orig = LC.GeoLC
    k1 = arb("0.6") * arb(L0) / arb(str(ZB_L0))

    def pinned(*a, **kw):
        kw["kappa1"] = k1
        return orig(*a, **kw)
    LC.GeoLC = pinned
    rc = LC.main()
    print(f"b8m_lc closure exit {rc}", flush=True)
    if rc != 0:
        return rc
    sys.argv = ["b8m_lcj.py", f"--log={log}", f"--L0={L0}", f"--json={os.path.join(out, tag + '_lcj.json')}"]
    import b8m_lcj as J
    rc = J.main()
    print(f"b8m_lcj exit {rc}")
    return rc


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else "check"
    sys.exit({"segment": cmd_segment, "route2": cmd_route2}.get(cmd, lambda: 2)() or 0)
