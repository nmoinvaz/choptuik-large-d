#!/usr/bin/env python3
"""Where the last pair of light rings of solution 4 ends, and the ring above it, with ring_map.py's code.

    ring_map_fourth.py known --rt=DIR --out=DIR [--mutate=window]    solution 3's last pair again: its D of merger, from the stored
                                                                    states, as ring_map.py above finds it; the table goes to
                                                                    OUT/known_s3.csv.  The mutation cuts the window (x from 0.25) into
                                                                    the rays and must exit 1
    ring_map_fourth.py pairs --rt=DIR --out=DIR --D=D1,D2,...        the closed rays of the stored states of solution 4 nearest the
                                                                    given D (net search of ring_map.py pairs), OUT/pairs_s4.csv

DIR holds the stored .rts states under the names ring_map.py asks for: s3_3.75.rts ... for solution 3 (the states of the folder
`I1335-hidring-macm3/states/rt` of choptuik-large-d-raw2), s4_D3.9.rts ... for solution 4.  The code that finds a pair and its
merger is ring_map.py's, called here without a change.  Needs only numpy and scipy; no 80-bit longdouble."""
import csv, os, sys
_keep, sys.argv = sys.argv, sys.argv[:1]          # ring_map.py reads sys.argv when imported
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ring_map as rm
sys.argv = _keep
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))


CUT = 0.25          # the last pair of solution 3 runs over x = 0.195 .. 0.33
STORED = 3.87042          # D_meet of solution 3, last pair, in ring_map_merger.csv
BAR = 1e-4


def real_pairs(path, cuts="45"):
    """D -> its two real rays [(x, turns, trace)] by x, from a table of cmd_above, at the radial cut `cuts`"""
    by = {}
    with open(path) as h:
        for r in csv.DictReader(h):
            if float(r["x_im"]) == 0 and r["radial_terms"] == cuts:
                by.setdefault(float(r["D"]), []).append((float(r["x_re"]), float(r["turns_re"]), float(r["trace_re"])))
    return {D: sorted(v) for D, v in sorted(by.items()) if len(v) == 2}


def meet(S, Da, Db):
    """D where the two real rays meet, from the states Da, Db: ((x2 - x1)/2)^2 linear in D"""
    q = lambda v: ((v[1][0] - v[0][0]) / 2) ** 2
    return Db + q(S[Db]) * (Db - Da) / (q(S[Da]) - q(S[Db]))


def cmd_known():
    """the last pair of solution 3, by the code and the start values of ring_map.py above, into OUT/known_s3.csv; D_meet must be 3.87042 within 1e-4"""
    mut = KW.get("mutate"); assert mut in (None, "window"), mut
    rm.KW.update(out=KW["out"], rt=KW["rt"])
    os.makedirs(KW["out"], exist_ok=True); path = os.path.abspath(os.path.join(KW["out"], "known_s3.csv"))
    H = dict(rm.HIGHER[3], window=(CUT, 0.6)) if mut else rm.HIGHER[3]          # ring_map.py's own cut (0.15) stays below these rays
    try:
        rm.cmd_above({(3, "last"): H}, path)
    except TypeError:
        sys.exit(f"FAIL: no ring is found inside the window x >= {H['window'][0]}")
    S = real_pairs(path); D = sorted(S); Dm = meet(S, D[-2], D[-1]); Dp = meet(S, D[-3], D[-2])
    ok = abs(Dm - STORED) < BAR
    print(f"solution 3 last pair: meets at D {Dm:.5f} (from the states below {Dp:.5f}), stored {STORED}, difference {Dm - STORED:+.1e}, bar {BAR:g}: {'ok' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    {"known": cmd_known}[ARGS[0]]()
