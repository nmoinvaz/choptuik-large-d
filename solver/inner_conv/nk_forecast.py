#!/usr/bin/env python3
"""nk_forecast.py: the bounds of nk_point.py at a small M2, and what the high-harmonic bound would be at larger M2 (#361).

Runs nk_point.py's centre and bounds (same arguments, and --M2 small so the near matrices stay small), then prints for each M2 in --table=M2,M2,...
the bound `wide` (|mu| > M2) from `o["beyond"]`, which needs only the norms of the fields, and the other column bounds as they are.
--exact_rounding=1 sets the float64 unit roundoff of nk_cert.U to 2^-110 before the bounds are made: it shows which bounds fail for a reason other than
the rounding of the float64 matrices. It is NOT a certificate (the matrices stay float64); use it only to read the forecast.

    nk_forecast.py CENTER.json inf J M --rho=.. --Jc=.. --Mc=.. --M2=.. --dm=.. --d1=.. --dN=.. --dL=.. --table=61,91,121,151 [--exact_rounding=1]"""
import sys
import numpy as np

import nk_cert
if "--exact_rounding=1" in sys.argv: nk_cert.U = 2.0 ** -110
import nk_point as K
from nk_point import *   # noqa


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; J, M = int(a[2]), int(a[3]); fr = Fraction(kw.get("rho", "41/1024")); t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
    ef = Fraction(0) if a[1] == "inf" else 1 / (Fraction(a[1]) - 2); e = arb(ef.numerator) / ef.denominator; s = Point(e, fr, J, M, say); s.newton(*s.load(a[0]), float(kw.get("goal", 1e-14)), int(kw.get("its", 60)))
    s.defect(s.Ya, s.w, s.st.Eh, True); o = s.bounds(); mt, b0 = s.mt, o["b0"]; jj, mc = mt.cols; R = o["R"]
    z1, z2 = o["z"][s.inside], o["z"][~s.inside]
    say(f"J {J} M {M} M2 {s.M2} rho {s.rf:.6f}: |X'| {o['Xn']:.2e} |X'A| {o['XA']:.2e} Op {b0.op:.1f}; R {R:.2e}; err {o['err']:.2e}; block {z1.max():.4f}; next {z2.max():.4f} (cuts {o['cut']:.1e}); high {o['high']:.4f}; wide(M2 {s.M2}) {o['wide']:.4g}; w {o['zw']:.2e}")
    for m2 in (int(v) for v in kw.get("table", "").split(",") if v):
        say(f"  M2 {m2}: wide = {min(o['beyond'](k, m2) for k in range(4, m2 + 2 - M)) + o['err']:.4g} (without err {min(o['beyond'](k, m2) for k in range(4, m2 + 2 - M)):.4g})")
    return 0


if __name__ == "__main__": sys.exit(main())
