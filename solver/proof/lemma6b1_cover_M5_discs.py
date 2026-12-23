#!/usr/bin/env python3
"""lemma6b1_cover_M.py at M = 5 with the disc radius and order set by row (proof/A_lemmas_M.md 7.3).

At the second echoing solution's zero y+ has nearer singularities than at the fundamental zero, so the default discs of
`disc_params` may fail. --discs=lo:r:n,... (with colons; recheck's --discs=1,2 list is not touched) replaces the radius and order by row radius |u| (the first entry with
|u| >= lo is used, the last one has lo 0). Every other option and command goes through unchanged, and without --discs
this is lemma6b1_cover_M.py itself.

    python3 lemma6b1_cover_M5_discs.py --discs=115:24:70,85:12:60,... <command> --M=5 --x=<p^> --h=1e-12 --tag=_s2 ...
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lemma6b1_cover_M as C  # noqa: E402


def set_discs(spec):
    table = [tuple(int(v) for v in e.split(":")) for e in spec.split(",")]
    base = C.disc_params

    def disc_params(M, rho):
        if M != 5:
            return base(M, rho)
        for lo, r, n in table:
            if rho >= lo:
                return r, n
        return table[-1][1:]
    C.disc_params = disc_params


def main():
    table = [a for a in sys.argv[1:] if a.startswith("--discs=") and ":" in a]
    sys.argv = [a for a in sys.argv if a not in table]
    if table:
        spec = table[0].split("=", 1)[1]
        set_discs(spec)
        print(f"M = 5 discs by row radius: {spec}", flush=True)
    C.main()


if __name__ == "__main__":
    main()
