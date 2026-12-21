#!/usr/bin/env python3
"""Issue #366 review (proof/B8_arc_review.md): B8's arc-mode closure by the second implementation of #1061
(review_p2c/p2c_b8_boot.py, written from B8_constants.md and not from b8_alg.py, b8m_bounds.py or b8m_scan.py), with
its domain cut at |x| = n^gamma: R'_n is replaced by n_0^gamma, gamma = 3/10 exactly, so rho_max = (1 + n_0^gamma)^2/n_0.
It finds its own h (no constant is taken from b8m_scan.py) and tests P(h) < h with its own closure test.

    python3 arc_p2c.py --L0=14,13.75 [--gamma=3/10] [--d0=0] [--json=FILE]      (from solver/proof/review_366)
"""
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "review_p2c"))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
sys.argv = sys.argv[:1]                    # p2c_b8_boot reads its options from argv: none of them apply here

from flint import arb  # noqa: E402
import p2c_b8_boot as BOOT  # noqa: E402

GAMMA = Fraction(OPTS.get("gamma", "3/10"))


class ArcSetting(BOOT.Setting):
    """p2c_b8_boot's setting with the outer radius n^gamma (arc mode); every other constant unchanged"""

    def __init__(self, L0, d0=0, domain="arc", kappa=BOOT.KAPPA, Hmax=None):
        super().__init__(L0, d0, "D", kappa, Hmax)
        self.Rp = (arb(GAMMA.numerator) / GAMMA.denominator * self.L0).exp()
        if not self.Rp > BOOT.XF:
            raise ValueError("n_0^gamma below x_F")
        self.rho_max = (1 + self.Rp) * (1 + self.Rp) / self.n0
        self.domain = "arc"


BOOT.Setting = ArcSetting


def main():
    t0 = time.time()
    at = BOOT.SER.atoms(BOOT.SER.params(False))
    ok_s, rep_s = BOOT.SER.check_structure(at, False)
    print(f"Lemma F's structural zeros (p2c_b8_series.check_structure): {'PASS' if ok_s else 'FAIL'}", flush=True)
    if not ok_s:
        return 1
    out = []
    for L in OPTS.get("L0", "14").split(","):
        r = BOOT.run_L0(repr(float(L)), OPTS.get("d0", "0"), "arc", at, quiet=True)
        r["gamma"] = str(GAMMA)
        out.append(r)
        keys = ("closed", "why", "h", "P", "ratio", "rho_max", "s_star", "K_F", "H_F", "N_F", "gamma_F", "S_at", "B_at")
        print(json.dumps({k: r[k] for k in ("L0",) + keys if k in r}), flush=True)
    if "json" in OPTS:
        with open(OPTS["json"], "w") as fh:
            json.dump(out, fh, indent=1, default=str)
    print(f"done ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
