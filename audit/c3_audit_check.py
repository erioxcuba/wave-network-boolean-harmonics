"""(Repo copy: sys.path adjusted so that `isonet` is found from audit/.)"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from scipy.optimize import brentq
w,T,rho=3.0,30.65,0.1
def kfun(a,eta):
    Tc=T+1j*w*rho*eta; k=np.sqrt((w**2-1j*w*a)*rho/Tc)
    if k.imag>0:k=-k
    return k,Tc
def rP(L,kr,ka):
    s2=np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr)
    num=np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr
    return -num/s2*2/2  # r=R/P with common factors cancelled
def r(L,kr,ka):
    return -(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)/(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr))*2*0.5*1.0
# normalise: P=0.5[..], R=-0.5[..] -> r=-[..]/[..]; check r* = -(-1)^m/cosh
def zeros(kr,ka,Lmax):
    L=np.linspace(1e-3,Lmax,200001); h=1e-6
    d=(r(L+h,kr,ka)-r(L-h,kr,ka))/(2*h)
    idx=np.where(np.sign(d[:-1])*np.sign(d[1:])<0)[0]
    return np.array([brentq(lambda x:(r(x+h,kr,ka)-r(x-h,kr,ka)),L[i],L[i+1]) for i in idx])
print("== variantes de disipacion (w=3) ==")
cases={"air a=.25,eta=0":(0.25,0.0),"orig a=.25,eta=25/16":(0.25,25/16),"KV only a=0":(0.0,None),"air only, matched kappa":(None,0.0)}
k0,_=kfun(0.25,25/16); kap0=-k0.imag
# KV only matched kappa
a_,e_=0.0,None
from scipy.optimize import brentq as bq
e_=bq(lambda e:-kfun(0,e)[0].imag-kap0,1e-3,200)
a_=bq(lambda a:-kfun(a,0)[0].imag-kap0,1e-4,5)
cases={"orig (aire+KV)":(0.25,25/16),"solo KV, kappa igual":(0.0,e_),"solo aire, kappa igual":(a_,0.0)}
for n,(a,e) in cases.items():
    k,Tc=kfun(a,e); Z0=Tc*k
    kr,ka=k.real,-k.imag; Lm=np.pi/kr
    z=zeros(kr,ka,10*Lm+1)
    m=np.arange(1,len(z)+1)
    dev=np.max(np.abs(z*kr/np.pi-np.round(z*kr/np.pi)))
    print(f"{n}: a={a:.4f} eta={e:.4f} k={k:.6f} lam/2={Lm:.4f} Q=kr/ka={kr/ka:.1f}  Z0=|{abs(Z0):.4f}| arg={np.degrees(np.angle(Z0)):+.2f}deg  zeros={len(z)} max|kr L/pi - int|={dev:.1e}")
    mm=np.round(z*kr/np.pi).astype(int)
    print("   r*(num) vs -(-1)^m/cosh:",np.max(np.abs(r(z,kr,ka)+(-1.0)**mm/np.cosh(ka*z))))
print("== barrido de q generico: ceros de r' vs k_r L=m pi ==")
bad=0
for ratio in [0.001,0.01,0.05,0.2,0.5,1,2,5]:
    kr=0.17;ka=ratio*kr
    z=zeros(kr,ka,12*np.pi/kr)
    mm=z*kr/np.pi
    print(f"kappa/kr={ratio}: n zeros={len(z)}, max dev from integer={np.max(np.abs(mm-np.round(mm))) if len(z) else None:.1e}, r*(m=1)={-(-1)/np.cosh(ka*np.pi/kr):.3f}, r''(m=1)/|k|^2={1/np.cosh(ka*np.pi/kr):.3f}")
