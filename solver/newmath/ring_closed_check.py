#!/usr/bin/env python3
"""ring_closed_check.py STATE.rts x y ...: closed light rays of a state with an integrator of its own (scipy DOP853 on a spline of rho), started near the reported ring; shares only the state reader and the Hamiltonian x pi + sqrt(pi^2 + rho^2/(mu x)^2)"""
import sys,math; A=sys.argv; sys.argv=['x']; import os; H0=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H0,os.path.join(H0,'..','rt'),os.path.join(H0,'..','rt','shoot'),os.path.join(H0,'..','matter')]
import numpy as np, waves_higher as H
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
f=H.Fields(A[1]); mu=f.mu; nt=192; t=2*np.pi*np.arange(-8,nt+9)/nt; xg=np.concatenate([np.linspace(.004,.6,400),np.linspace(.6025,1,80)])
Q=np.array([[0.0]*len(t)]*len(xg)); tt=t%(2*np.pi)
for i,x in enumerate(xg): Q[i]=(np.asarray(f.at(tt,float(x))[0])/mu)**2
S=RectBivariateSpline(xg,t,Q,kx=5,ky=5)
def rhs(th,u):
    x,y,a=u; q=S.ev(x,th); qx=S.ev(x,th,dx=1); W=math.sqrt(y*y+q); return [mu*(x+y/W),mu*(W/x-qx/(2*W)),mu*q/(x*W)]
def P(x,y): r=solve_ivp(rhs,(0,2*np.pi),[x,y,0.],method='DOP853',rtol=1e-11,atol=1e-12); return r.y[:,-1]
print('D',f.D,'mu',round(mu,6))
for x0,y0 in zip(map(float,A[2::2]),map(float,A[3::2])):
    z=np.array([x0,y0])*np.array([1.01,.99]); 
    for _ in range(25):
        p=P(*z); hx,hy=1e-6,1e-5*max(1,abs(z[1])); J=np.column_stack([(P(z[0]+hx,z[1])-P(z[0]-hx,z[1]))[:2]/(2*hx),(P(z[0],z[1]+hy)-P(z[0],z[1]-hy))[:2]/(2*hy)]); d=np.linalg.solve(J-np.eye(2),p[:2]-z); d*=min(1,.05*z[0]/max(abs(d[0]),1e-30)); z=z-d
        if abs(d[0])<1e-9: break
    p=P(*z); print(f'start {x0:.5f} -> closed ray x {z[0]:.7f} y {z[1]:.6f}, misses its start by {np.abs(p[:2]-z).max():.1e}, turns {p[2]/2/math.pi:.6f}, trace {np.trace(J):.4f} ({"stable" if abs(np.trace(J))<2 else "unstable"})')
