#!/usr/bin/env python3
"""no_echo_beyond.py D,D,...: continues the solutions of no_echo_plane.py past the light cone in the polar slice until a^2 = 1 + q/(n-1)
blows up (an apparent horizon), and prints x/x_cone there."""
import sys; A=sys.argv; sys.argv=A[:1]
import numpy as np, no_echo_plane as pl
from scipy.integrate import solve_ivp
def cone_ser(n,N,K=60):
    ka=2*N/n-1; a,t,t2=[0.0,N/(N-1)],[0.0,1+N/(N-1)],[0.0,0.0,(1+N/(N-1))**2]
    for k in range(2,K):
        a.append(((k-1-2*N)*a[k-1]+ka*sum(t2[i]*(k-i+1)*a[k-i+1] for i in range(2,k+1)))/(2*(N-k))); t.append(a[k]); t2.append(sum(t[i]*t[k+1-i] for i in range(1,k+1)))
    return a
def beyond(n,N,verbose=False):
    a=cone_ser(n,N); rad=1/max(abs(a[k])**(1/k) for k in range(30,60)); w=-min(.02,.2*rad); psi=sum(v*w**i for i,v in enumerate(a)); Q=1-n/(2*N); b=np.sqrt(Q/2)
    y=1+w; p=b*psi/w; m=(w*p-2*b)/(w+2)
    # d/dlnx, q
    def f(l,v):
        y,p,m=v; q=(1-y)*p*p+(1+y)*m*m
        return [y*(q-1), y*(q*p-p+n/2*(p+m))/(1-y), y*(-q*m+m-n/2*(p+m))/(1+y)]
    e1=lambda l,v:(1-v[0])*v[1]**2+(1+v[0])*v[2]**2-1e6; e1.terminal=True
    s=solve_ivp(f,(0,60),[y,p,m],events=e1,rtol=1e-11,atol=1e-13,method='DOP853',max_step=.05)
    q=(1-s.y[0])*s.y[1]**2+(1+s.y[0])*s.y[2]**2
    return s.t[-1],s.y[:,-1],q
for D in map(float,(A[1] if len(A) > 1 else "4,5,7,12,16").split(',')):
    n=D-2
    for j,N in enumerate(pl.roots(n,3)):
        l,v,q=beyond(n,N); print(f"D {D:g} N {N:.5f} r {np.sqrt(n-n*n/2/N):.6f} stops at x/x_cone {np.exp(l):.4g} (c/x,p,m)={np.round(v,5)} qmax {q.max():.4g} a2max {1+q.max()/(n-1):.4g}",flush=True)
