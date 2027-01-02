# own derivation of the tails' part, before notes/REST_LENGTH.md was opened
import numpy as np, math
from scipy.special import loggamma, gamma
from scipy.integrate import solve_ivp
def geo(n):
    s=math.sqrt(n+1); a=math.atanh(1/s); return s,a,2*a
def T(k):  # forward factor of e^{k chi} in Psi=(-1)^j r^(n/2) dy : minus the factor of PERIOD_CLOSURE section 3 at -i Omega = k
    return math.exp(loggamma(1+k)+loggamma(k)-2*loggamma(.5+k))*(k-1.5)/(k+1.5)
def V(c):
    A=math.atan(math.sinh(c)); ch=math.cosh(c); sh=math.sinh(c)
    # (ln u)'' of u = sqrt(ch)(1+sh A)
    g=1+sh*A; g1=ch*A+sh/ch; g2=sh*A+1+1/ch**2
    return 1/(4*ch*ch)-2*(0.5/ch**2+g2/g-(g1/g)**2)
def Tnum(k,L=9.):
    # Psi = f(chi) e^{q theta}: f'' = k^2 f + V f with sign from Psi_TT=Psi_XX+[m2+V]Psi; start as e^{k chi} at -L
    f=solve_ivp(lambda c,y:[y[1],(k*k+V(c))*y[0]],[-L,L],[1,k],rtol=1e-11,atol=1e-13)
    y,yp=f.y[0,-1],f.y[1,-1]; return (y+yp/k)/2*math.exp(-2*k*L)
for D in (3.5,4,4.5,5,6):
    n=D-2; s,a,w0=geo(n); al=math.exp(-a)-math.sqrt(n)/4; be=math.exp(a)+math.sqrt(n)/4
    ks=[al*math.exp(-a*(2*m-1))+be*math.exp(a*(2*m-1)) for m in range(1,40)]
    Th=1
    for k in ks:
        if k<1e6: Th/=T(k)
    print("D",D,"w0 %.5f"%w0,"4 al be - m2 %.1e"%(4*al*be-(2-n/4)),"own-line k %.4f"%(al*math.exp(a)+be*math.exp(-a)),"k_m",np.round(ks[:4],3),"Theta %.4f"%Th)
for k in (4.5,3.0,2.0,6.0): print("transmission k",k,"closed %.6f  integrated %.6f"%(T(k),Tnum(k)))
# the sum over reversals against its non-smooth part: remove the smooth part by a high finite difference is hard; check by Mellin in mp
import mpmath as mp
mp.mp.dps=200
n=2;s,a,w0=geo(n);be=math.exp(a)+math.sqrt(n)/4
for h in (3.848154,5.662486,7.505760):
    d=n*h/2
    def S(v):   # two-sided sum = non-smooth part exactly when the terms k<0 are made smooth by subtracting their Taylor polynomial
        M=int(d/w0)+1; tot=mp.mpf(0)
        for k in range(-45,45):
            x=be*v*mp.e**(k*mp.mpf(w0)); tot+=(-1)**k*mp.e**(-k*mp.mpf(d))*(mp.e**(-x)-sum((-x)**i/mp.factorial(i) for i in range(M)))
        return tot
    def P(v): return sum(mp.re(2*mp.gamma(-(d+1j*mp.pi*(2*q+1))/w0)*(be*mp.mpf(v))**((d+1j*mp.pi*(2*q+1))/w0)) for q in range(0,12))/w0
    print("h",h,"N",d/w0,"sum",[mp.nstr(S(mp.mpf(v)),8) for v in (.05,.1)],"powers",[mp.nstr(P(v),8) for v in (.05,.1)],"2|Gamma(-lam0)|*4 Theta/w0 =",mp.nstr(8*2.377/w0*abs(mp.gamma(-(d+1j*mp.pi)/w0)),6))
