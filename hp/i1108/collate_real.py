#!/usr/bin/env python3
"""#1108: one table from the real fits. python3 collate_real.py DIR   (DIR holds real*_<name>.json from run_real.sh)
Per run: F, Delta_inf (as printed by ladder_fit.py, 1e-24 resolution), the spread over fit choices h, the propagated
data error s, the bar F*max(h, s), the central fit, D0, the residual and leave-one-out checks (max in sigma).
"""
import glob
import json
import os
import sys

print(f"{'run':14} {'n':>2} {'F':>5} {'Delta_inf':27} {'h':>9} {'s':>9} {'bar':>9} {'central':22} {'D0':>4} {'resid':>6} {'loo':>6} ok")
for f in sorted(glob.glob(os.path.join(sys.argv[1], "real*.json"))):
    d = json.load(open(f))
    loo = d["check_loo"]
    lm = max(abs(v) for v in loo.values()) if isinstance(loo, dict) else max(abs(v) for v in loo)
    c = d["central"]
    print(f"{os.path.basename(f)[5:-5]:14} {len(d['points']):2} {d['F']:5.2f} {d['Delta_inf']:27} {d['h']:9.2e} {d['s']:9.2e} "
          f"{d['E']:9.2e} {c[0] + '/' + str(c[1]) + '/' + str(c[2]):22} {d['D0']:4.0f} {d['check_max_resid']:6.2f} {lm:6.2f} {d['ok']}")
