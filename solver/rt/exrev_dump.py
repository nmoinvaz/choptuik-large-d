"""Writes the polynomial rows of chosen windows of the stored orbit (made by cone_defect.walk, the note's own code) to a JSON
file of hex integers, for exrev_defect.py, which does not import cone_defect.

    python3 exrev_dump.py data/exist2_orbit.json OUT.json 1,40,105,128,140
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_defect as cd

st = json.load(open(sys.argv[1]))
want = [int(v) for v in sys.argv[3].split(",")]
out = dict(P=st["P"], Nw=st["Nw"], T=st["T"], windows={})
for j, nd, K, _, Fq, FW in cd.walk(st, max(want)):
    if j + 1 in want:
        out["windows"][str(j + 1)] = dict(N=nd.N, K=K, q=[[hex(v) for v in r] for r in Fq], W=[[hex(v) for v in r] for r in FW])
        print("window", j + 1, "N", nd.N, "K", K, flush=True)
json.dump(out, open(sys.argv[2], "w"))
