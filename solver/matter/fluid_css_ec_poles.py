"""First three sonic-resonance poles kappa_m of the mode determinant for stored solutions.
    python3 fluid_css_ec_poles.py OUT.csv SOL.json ..."""
import os
import sys
import csv
import json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()

out = []
for sf in sys.argv[2:]:
    m, sol = fd.build_model(sf, 'R1', None, 3.0)
    p = m.poles(3)
    out.append(dict(k='%g' % float(sol['k'][:12]), kappa_pole_1=float(p[0]), kappa_pole_2=float(p[1]), kappa_pole_3=float(p[2])))
    print(out[-1], flush=True)
with open(sys.argv[1], 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader()
    w.writerows(out)
