"""trackb2_levels.csv (hp/trackb2/PLAN.md, #1148): each harmonic level's own Newton basin at X* (t2b_probe.py) and the
synthetic nested-level tests (t2b_synth.py), from raw I1148-mac/t2b.

    python3 levels_csv.py RAWDIR/I1148-mac > trackb2_levels.csv

Columns: D, test, group, sigma_own, c_own, basin_own_rel, s, levels, evaluations, final_err (the probe's rows leave the
last four empty, the synthetic rows the middle three).
"""
import json
import re
import sys

d = sys.argv[1]
print("D,test,group,sigma_own,c_own,basin_own_rel,s,levels,evaluations,final_err")
for D in (1000, 4000):
    p = json.load(open("%s/t2b/probe/probe_D%d.json" % (d, D)))
    for g, v in p["groups"].items():
        print("%d,T2b probe xi 0.2,%s,%.4g,%.4g,%.4g,,,," % (D, g, v["sigma_own"], v["c_own"], v["basin_own_rel"]))
for fn, tag in (("synth_q1.log", "T2b synthetic Q x 1"), ("synth_q1e-6.log", "T2b synthetic Q x 1e-6")):
    for line in open("%s/t2b/synth/%s" % (d, fn)):
        m = re.match(r"s (\S+), (\d) level\(s\): final \|e\| (\S+), .*?, (\d+) evaluations", line)
        if m:
            print("1000,%s,,,,,%s,%s,%s,%s" % (tag, m.group(1), m.group(2), m.group(4), m.group(3)))
