#!/usr/bin/env python3
"""Search for a third zero of the selection rule (#1326): m7_wind.py's tune, grid and read with the Taylor order of the
integrator and the precision under the caller's control, plus the count's bookkeeping (see the subcommands).

m7_wind's numerics default to 256 bits, Taylor order 30 and local tolerance 1e-32 (the M = 7 certificate's). At M = 3 the
raw jumps are 1e-11 to 1e-13 of the field, so far less is needed; the point of this wrapper is to set those at will
(--prec, --num_tol, --num_n) and to measure that r1 does not change.

    python3 third_zero.py tune|grid|read|noise ...      as m7_wind.py (same options), plus --num_n=N (Taylor order)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.join(HERE, "..", "proof")
sys.path.insert(0, os.path.normpath(PROOF))
import m7_wind as W  # noqa: E402


def main():
    argv = sys.argv[1:]
    o = W.opts_of(argv[1:]) if argv else {}
    if "num_n" in o:
        import certify_M as CM
        CM.NUM_N = int(o["num_n"])
    if argv and argv[0] == "grid":
        # the grid's workers are this script's tune, so that they get the same --num_n
        W.TUNE_KEYS = W.TUNE_KEYS + ("num_n",)
        W.__file__ = os.path.abspath(__file__)
    return W.main()


if __name__ == "__main__":
    sys.exit(main())
