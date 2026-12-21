"""Real zeros of the determinant W~ in -0.3 < kappa < 3 and the sonic-resonance poles of W in the same range, for stored solutions
(resolution R1): follows the small real mode of Hunter B along the branch.
    python3 fluid_css_b_realzeros.py OUT.csv LABEL:K:FILE.json [LABEL:K:FILE.json ...]"""
import sys
import csv
import json
import numpy as np
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_count as cnt
from scipy.optimize import brentq
import os
from flint import ctx
ctx.prec = int(os.environ.get('FCS_PREC', ctx.prec))     # bits of the arb background (the 128-bit series fails near a slope resonance)

out = sys.argv[1]
for spec in sys.argv[2:]:
    label, k, f = spec.split(':')
    m, _ = fd.build_model(f, 'R1', None, 20.0)
    poles = m.poles(400)
    a, b = -0.3, 3.0
    box = cnt.Box(m, a, b, 1.0, poles, [], [])
    ks = np.linspace(a, b, 3301)
    u, l, _, _ = box.tilde(ks.astype(complex))
    lref = max(l)
    bad = np.abs(u.imag) > 1e-6 * np.abs(u.real).clip(1e-300)
    zs = []
    for i in range(len(ks) - 1):
        if not bad[i] and not bad[i + 1] and u.real[i] * u.real[i + 1] < 0:
            def g(x):
                uu, ll, _, _ = box.tilde(np.array([x + 0j]))
                return float(uu[0].real * np.exp(ll[0] - lref))
            zs.append(brentq(g, ks[i], ks[i + 1], xtol=1e-14, rtol=1e-14))
    row = dict(label=label, k=k, zeros=';'.join('%.10f' % z for z in zs), poles=';'.join('%.6f' % p for p in poles if a - 0.5 < p < b + 1))
    print(json.dumps(row), flush=True)
    wh = False
    try:
        open(out).close()
    except FileNotFoundError:
        wh = True
    with open(out, 'a', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(row.keys()))
        if wh:
            w.writeheader()
        w.writerow(row)
