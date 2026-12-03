#!/usr/bin/env python3
"""#1154 (d): the harmonic decay of a #1098 ladder state (form S, M 48, eight parts) and the M-truncation offset of
Delta it predicts for B2 at M 16 from B2's offset at M 8.

Per field (p1, c0, each node's p, m, c, m_h) the amplitude of each harmonic (2|c_h|, from all parts at 50 digits)
relative to the field's largest |value|. The tail at M is, over every field, the largest amplitude among the harmonics
that M lanes drop (odd fields: h >= M + 1; even fields: h >= M + 2, with the Nyquist harmonic M kept). The prediction
takes the offset to scale with the tail: off(M) = off(8) tail(M) / tail(8), and alternatively with its square.

    python3 m_decay.py --state=LADDER.npz --off8=-6.4197e-5 [--Ms=8,12,16,24,32]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from hp8_delta import odd_group, opts  # noqa: E402


def spectra(z8, M, K, groups_s):
    out = {}
    with mp.workdps(50):
        tot = [mp.fsum(mp.mpf(float(np.asarray(p)[i])) for p in z8) for i in range(len(z8[0]))]
        th = [mp.pi * j / M for j in range(2 * M)]
        for nm, sl in groups_s(M, K).items():
            f = tot[sl.start:sl.stop]
            odd = odd_group(nm)
            full = f + [(-v if odd else v) for v in f]
            scale = max(abs(v) for v in f)
            amp = {}
            for h in range(1 if odd else 0, M + 1, 2):
                c = mp.fsum(full[j] * mp.expj(-h * th[j]) for j in range(2 * M)) / (2 * M)
                amp[h] = float((1 if h == 0 else 2) * abs(c) / scale)
            out[nm] = (odd, amp)
    return out


def tail(sp, M):
    worst, where = 0.0, None
    for nm, (odd, amp) in sp.items():
        first = M + 1 if odd else M + 2
        v = max((a for h, a in amp.items() if h >= first), default=0.0)
        if v > worst:
            worst, where = v, nm
    return worst, where


def main():
    import form_s as FS
    from octo_corrector import load_o
    o = opts(sys.argv[1:])
    z8, meta = load_o(o["state"])
    M0, K = int(meta["M"]), len(meta["nodes"])
    sp = spectra(z8, M0, K, FS.groups_s)
    print("D %s, %s (M %d): harmonic amplitudes relative to each field's largest value" % (
        meta["D_str"], os.path.basename(o["state"]), M0))
    for nm in ("p1", "c0", "n0p", "n2p", "n4p", "n4m", "n4c", "mh"):
        odd, amp = sp[nm]
        hs = [h for h in amp if h in (1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25)] if odd else \
             [h for h in amp if h in (0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24)]
        print("  %-4s %s" % (nm, " ".join("h%d %.1e" % (h, amp[h]) for h in hs)))
    off8 = float(o.get("off8", "-6.4197e-5"))
    t8, w8 = tail(sp, 8)
    print("tail(M): the largest dropped amplitude over all fields; off(M) = off(8) tail(M)/tail(8) [or (tail ratio)^2]")
    for M in [int(x) for x in o.get("Ms", "8,12,16,24,32").split(",")]:
        t, w = tail(sp, M)
        r = t / t8
        print("  M %2d: tail %.2e (%s); tail(M)/tail(8) %.2e; predicted off(M) %+.2e [%+.2e]; fall from M 8 %.0fx" % (
            M, t, w, r, off8 * r, off8 * r * r, 1 / r))
    return 0


if __name__ == "__main__":
    sys.exit(main())
