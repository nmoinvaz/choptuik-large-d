#!/usr/bin/env python3
"""nk_box_49_lemma1.py ARGS...: nk_box_second.py (the one beside this file) stopped right after its disc step, where
Lemma 1 is applied on the complex disc (review of #361).  ARGS are those of `nk_box_second.py interval`.  Exit 0: the Lemma
closes (the line "disc: ..." is printed); exit 1: it does not (the program's message); nothing is written.  It shares
the program's code, so it measures how far the disc is from the Lemma's limit and checks nothing else.
    nk_box_49_lemma1.py interval 4 --cut=5 --J=66 --Jw=160 --L=151 --ratio=11/10 --rdisc=1/8000 --pd=11 \\
        --centre=centre_r5.json.gz --out=/tmp/none"""
import sys

import nk_box_second as nk


def stop(msg):
    print(msg, flush=True)
    if msg.startswith("disc:"): raise SystemExit(0)


nk.say = stop
sys.argv = ["nk_box_second.py"] + sys.argv[1:]
sys.exit(nk.main())
