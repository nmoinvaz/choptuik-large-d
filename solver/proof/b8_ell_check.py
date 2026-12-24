#!/usr/bin/env python3
"""Sampled check of the band constants ell = sup X^2/|x^2 - 1| of b8m_lc.GeoLC (#364, proof/B8_algebra_review.md 7): a polar
grid of the band (off the light-cone disc for Na), the circle Ac and the ray, in float64. Each sampled sup must be at most the
certificate's constant (N0: (1 + r1)/(1 - r1), Na and Ac: lN, Nb: (1 + xa)/(xa - 1), F: 21/19, ray: 2 sqrt 2). Exit 1 if one is not.
Numerical evidence for a constant that every bound of the closure divides by."""
import sys
import numpy as np
d2=0.025; r1=0.05; xa=1.5; xF=20; kap=0.3; alpha=np.pi/4+kap/2
def sup(rmin,rmax,offdisc,n=4000):
    best=0
    r=np.concatenate([np.linspace(rmin,rmax,n), 1+np.linspace(-0.2,0.2,n)*1.0])
    r=r[(r>=rmin)&(r<=rmax)]
    phi=np.concatenate([np.linspace(0,alpha,n), np.linspace(0,0.2,n)])
    R,P=np.meshgrid(r,phi)
    x=R*np.exp(1j*P)
    ok=np.ones_like(R,bool)
    if offdisc: ok=np.abs(x-1)>=d2
    v=(1+R)**2/np.abs(x**2-1)
    v=np.where(ok,v,0)
    return v.max()
lN=max((2-d2)/d2,(2+d2)**2/(d2*np.sqrt(2*(1-d2)**2+2-d2**2)),(2+d2)/d2)
rows = [("Na", sup(r1, xa, True), lN)]
rows.append(("N0", sup(0, r1, False), (1 + r1) / (1 - r1)))
rows.append(("Nb", sup(xa, xF, False), (1 + xa) / (xa - 1)))
rows.append(("F", sup(xF, 2000, False), 21 / 19))
# the arc Ac: circle |x-1| = d2 within the sector
t=np.linspace(0,np.pi,200001); x=1+d2*np.exp(1j*t); x=x[(np.angle(x)>=0)&(np.angle(x)<=alpha)]
rows.append(("Ac", ((1 + abs(x)) ** 2 / abs(x ** 2 - 1)).max(), lN))
# the ray arg alpha: |x|<=xF
r=np.linspace(1e-6,xF,400001); x=r*np.exp(1j*alpha); rows.append(("ray", ((1 + r) ** 2 / abs(x ** 2 - 1)).max(), 2 * np.sqrt(2)))
if "--mutate=ell" in sys.argv:       # a control: the Na constant lowered to 70
    rows[0] = ("Na", rows[0][1], 70.0)
bad = 0
for nm, s, c in rows:
    ok = s <= c * (1 + 1e-12)
    bad += not ok
    print(f"{nm:4s} sampled sup {s:.6g}  certificate {c:.6g}  {'ok' if ok else 'ABOVE'}")
sys.exit(1 if bad else 0)
