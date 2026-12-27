#!/usr/bin/env python3
"""nk_box_same.py A.npz B.npz [--mutate=ulp]: do two samples of nk_box.py hold the same numbers, bit for bit? (#361)

Every array but `box` is compared by its bytes; `box` holds the settings and a hash of the programs, so of it only the settings are compared (a changed program changes
the hash). Exit 0 if all agree, 1 if not. --mutate=ulp raises one stored number of B by one unit in its last place and must exit 1."""
import sys

import numpy as np

a, b = (dict(np.load(f)) for f in [v for v in sys.argv[1:] if not v.startswith("--")])
if "--mutate=ulp" in sys.argv:
    b["z"] = b["z"].copy()
    b["z"][0] = np.nextafter(b["z"][0], np.inf)
bad = [k for k in sorted(a.keys() | b.keys()) if k != "box" and not (k in a and k in b and a[k].shape == b[k].shape and a[k].dtype == b[k].dtype and a[k].tobytes() == b[k].tobytes())]
if a["box"][:-1].tolist() != b["box"][:-1].tolist():
    bad.append("box settings")
print(f"{len(a) - 1} arrays ({', '.join(sorted(k for k in a if k != 'box'))}), {sum(a[k].size for k in a if k != 'box')} numbers: " + (f"DIFFER in {', '.join(bad)}" if bad else "bit for bit the same"))
sys.exit(int(bool(bad)))
