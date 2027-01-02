# order-one amplitude of a disturbance on the exact curve: -dln f/dS = w^2 v0 + w v1 + m2, m2 from the note's order 2 (formula of ladder_law_source.order), c in closed form
import numpy as np
from scipy.special import ellipk,ellipj
def Bx(x): return 2/np.pi**2*(1-x)*ellipk(x)**2
def cgrid(x,S,n):
    th=2*np.pi*np.arange(n)/n; sn,cn,dn,_=ellipj(2*ellipk(x)*th/np.pi,x); a=x*np.exp(-4*Bx(x)*np.asarray(S))[:,None]
    return np.sqrt((1-a)/(1-x))*dn/np.sqrt(1-a*sn**2)
def extra(x,S,n=1024,h=1e-3):
    """m2 + 1.5/S at each S, for the exact curve"""
    S=np.asarray(S,float); MU=np.fft.fftfreq(n,1/n); inv=np.where(MU==0,0,1/(1j*np.where(MU==0,1,MU))); I=lambda f:np.fft.ifft(inv*np.fft.fft(f,axis=1),axis=1)
    y=S+np.arctanh((1-x)/(1+x))/(2*Bx(x)); d=h*np.minimum(np.abs(S),y)
    def base(S):
        c=cgrid(x,S,n); C=c.mean(1); return c,C,C/(2*S),I(c-C[:,None]).real
    def tt(S):
        c,C,r,g=base(S); e=h*np.minimum(np.abs(S),S+(y-np.asarray(Sg))[0]*0+np.arctanh((1-x)/(1+x))/(2*Bx(x))); (cp,Cp,rp,gp),(cm,Cm,rm,gm)=base(S+e),base(S-e)
        m1=((c-C[:,None])*(gp-gm)/(2*e[:,None])).mean(1)/(2*S)-1j/S; v1=(rp[:,None]*gp-rm[:,None]*gm)/(2*e[:,None])+m1[:,None]; t=-v1/(2*r[:,None]); return c,C,t,I(c*t+2*S[:,None]*v1+1j)
    Sg=S; c,C,t,hh=tt(S); hp=tt(S+d)[3]; hm=tt(S-d)[3]
    return ((c*t*t).mean(1)/C+(c*(hp-hm)/(2*d[:,None])).mean(1)/C),C
if __name__=='__main__':
    gx,gw=np.polynomial.legendre.leggauss(60)
    print('alpha^2   -3 ln C_inf   Int(1/C_inf^2 + m2+1.5/S) 0..inf   ln F0 without the 1/w^2 change of the center | divided by alpha^2')
    for x in (1e-3,.01,.05,.1,.25,.5,.75,.9,.908,.93):
        B=Bx(x); u=(gx+1)/2; S=-np.log(1-u)/(4*B)*1.0+1e-9; w=gw/2/(1-u)/(4*B); m,C=extra(x,S); i2=np.sum(w*(m.real+2*B)) ; tot=1.5*np.log(2*B)+i2
        print(x,'%.5f %.5f %.5f | %.4f'%(1.5*np.log(2*B),i2,tot,tot/x),'imag %.1e'%abs(m.imag).max())
