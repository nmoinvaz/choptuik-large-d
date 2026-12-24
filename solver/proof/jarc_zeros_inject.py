#!/usr/bin/env python3
"""Control for Lemma F's structural zeros (proof/J_arc_review.md 2; #364): run jarc_cert.py with the dropped coefficients put back as a number.

atoms_M drops (sets to 0) every coefficient that Lemma F says is exactly zero. Here each dropped coefficient of the chosen kind is set to
SCALE times the size of the largest dropped coefficient at the 5 points of jarc_cert.structural_zeros (box centre and 4 random points;
rounding noise, about 1e-66 to 1e-60), and jarc_cert's main() is run on those atoms: the closure P(h) < h of Lemma LC, the Lipschitz
contraction and Gamma are then those of a series whose zeros are not exact. jarc_cert's own bar on the dropped values (1e-50) does not see
them, since they are below it: what fires is the closure, or the second implementation's comparison.

    python3 jarc_zeros_inject.py --M=1 --L0=45 --rec=lc.jsonl --check=chk.json [--which=all|resid|series|parity] [--scale=1e3] [--json=out.json]
The other options are jarc_cert.py's. `resid` = the residual atoms (tau_D, tau_v, tau_b, rho_4: dropped orders below K and K + 1 in eps), `series` =
every other atom (parities, vanishing orders at x = 0, the eps^0 terms of S, beta, c - 1, Gamma, det), `parity` = only the wrong-parity powers of x
of every atom whose order in eps and in x is otherwise allowed (the one kind the bound algebra does not refuse: the run then goes through and its
Gamma can be compared with the certificate's: `--json=` writes it).
Exit status is jarc_cert's: 1 means the certificate refuses (the control caught it). Needs python-flint 0.9.0; no 80-bit longdouble.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
WHICH = OPTS.pop("which", "all")
SCALE = float(OPTS.pop("scale", "1e3"))
sys.argv = [sys.argv[0]] + [f"--{k}={v}" for k, v in OPTS.items()]
import jarc_cert as JC                      # noqa: E402  (parses argv at import)
import b8m_atoms as AT                      # noqa: E402
from flint import acb, acb_poly, arb        # noqa: E402

orig = AT.struct_vec
SIZE = [None]


def struct_vec_inject(v, jmin=None, m0=0, parity=None):
    """b8m_atoms.struct_vec with each dropped coefficient set to SIZE * SCALE instead of 0 (kinds per WHICH)"""
    resid = jmin is not None and jmin >= 4
    use = WHICH == "all" or (WHICH == "resid" and resid) or (WHICH == "series" and not resid) or WHICH == "parity"
    out, rem = {}, arb(0)
    for k, p in v.items():
        q = {}
        for j, pp in p.items():
            cs = []
            for m, cf in enumerate(pp.coeffs()):
                drop = (jmin is not None and j < jmin) or m < m0 or (parity is not None and m % 2 != parity)
                if drop:
                    u = arb(abs(cf).upper())
                    rem = u if u > rem else rem
                    only_parity = (jmin is None or j >= jmin) and m >= m0                 # the wrong-parity powers of x alone
                    cs.append(acb(SIZE[0] * SCALE) if use and SIZE[0] and (WHICH != "parity" or only_parity) else acb(0))
                else:
                    cs.append(cf)
            qq = acb_poly(cs)
            if any(not (c == 0) for c in cs):
                q[j] = qq
        out[k] = q
    return out, rem


def main():
    M = int(JC.OPTS.get("M", "3"))
    box = JC.OPTS.get("box", "m1:2e-6" if M == 1 else "uniq")
    zer, npt = JC.structural_zeros(M, 4, box)          # the sizes at the five points, with the real struct_vec
    SIZE[0] = zer
    print(f"largest dropped coefficient at {npt} points: {zer:.3e}; injected: {zer * SCALE:.3e} into the '{WHICH}' atoms")
    AT.struct_vec = struct_vec_inject
    return JC.main()


if __name__ == "__main__":
    sys.exit(main())
