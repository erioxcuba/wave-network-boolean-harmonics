"""(Repo copy: sys.path adjusted so that `isonet` is found from audit/.)"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
"""C5 check: exact derivatives of P,R,r at harmonics (continuum, damped), V/lnV curvature, exchangeability, discrete offsets.
Forward evaluation only; no training. Run: python -X utf8 c5_audit_check.py"""
import numpy as np, sys
w,T,rho,a_air,eta=3.0,30.65,0.1,0.25,25/16
Tc=T+1j*w*rho*eta; k=np.sqrt((w**2-1j*w*a_air)*rho/Tc); k=-k if k.imag>0 else k
kr,ka=k.real,-k.imag; K2=abs(k)**2
def NP(L): return .5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr))
def NR(L): return .5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)
def D(L): return np.sin(kr*L)**2+np.sinh(ka*L)**2
P=lambda L: NP(L)/D(L)          # C0=1
R=lambda L: -NR(L)/D(L)
print("== A. continuo amortiguado: derivadas en k_r L=m pi (C0=1) ==")
print(" m   P'/P      R'/P      P''(num)      P''(formula)   R''(num)      R''(formula)   r''(num)  r''=nu|k|^2/cosh")
for m in [1,2,3,5,10]:
    Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m; h=1e-3
    d1=lambda f:(f(Ls+h)-f(Ls-h))/(2*h); d2=lambda f:(f(Ls+h)-2*f(Ls)+f(Ls-h))/h**2
    P2f=-K2*np.cosh(u)/(ka*np.sinh(u)**3); R2f=nu*K2*(np.sinh(u)**2+2)/(2*ka*np.sinh(u)**3)
    rr=lambda L:R(L)/P(L)
    print(f"{m:2d} {d1(P)/P(Ls):9.1e} {d1(R)/P(Ls):9.1e} {d2(P):13.5e} {P2f:13.5e} {d2(R):13.5e} {R2f:13.5e} {d2(rr):9.5f} {nu*K2/np.cosh(u):9.5f}")
print("\n== B. curvatura de V (extremos congelados) y de lnV; c_crit=2cosh u/(1+cosh^2 u) ; ganancias relativas ==")
for m in [1,2,3,5,10]:
    Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m
    ccrit=2*np.cosh(u)/(1+np.cosh(u)**2)
    P2overP=-2*K2/np.sinh(u)**2; r2=K2/np.cosh(u)
    print(f"m={m:2d} u={u:.3f}  nu*c>c_crit={ccrit:.6f} para V''>0 ;  |P''/P|={abs(P2overP):.4f}  |r''|={r2:.4f}  cociente={abs(P2overP)/r2:6.1f}")
print("\n== C. exchangeabilidad: media de A=(cm-cs)/((1+r cm)(1+r cs)) ==")
rng=np.random.default_rng(0); r=-0.9; n=4_000_000
def A(cm,cs): return (cm-cs)/((1+r*cm)*(1+r*cs))
c1=np.clip(rng.normal(.3,.2,n),-1,1); c2=np.clip(rng.normal(.3,.2,n),-1,1)
print(" (i) cm,cs iid (intercambiables):          <A> = %+.5f (SE %.5f)"%(A(c1,c2).mean(),A(c1,c2).std()/np.sqrt(n)))
cs=np.clip(rng.normal(.3,.2,n),-1,1); d=rng.normal(0,.2,n); cm=np.clip(cs+d,-1,1)
a=1+r*cs; pred=-r*np.mean((cm-cs)**2/a**3)
print(" (ii) cm=cs+Delta, Delta indep. de cs, media 0: <A> = %+.5f ; formula -r E[D^2/a^3] = %+.5f"%(A(cm,cs).mean(),pred))
cm2=np.clip(rng.normal(.3,.2,n),-1,1); cs2=np.clip(cm2+d,-1,1)
print(" (iii) cs=cm+Delta (base = taught):          <A> = %+.5f  (signo opuesto: la rectificacion depende de que estado es la base)"%A(cm2,cs2).mean())
cb=np.clip(rng.normal(.3,.2,n),-1,1); dd=rng.normal(0,.2,n)
print(" (iv) c_barra indep. de Delta simetrico:     <A> = %+.5f"%A(np.clip(cb+dd/2,-1,1),np.clip(cb-dd/2,-1,1)).mean())
print("\n== D. modelo discreto N=100: ceros de P', R', r' cerca de cada armonico ==")
try:
    from isonet import IsoNet,Params
    net=IsoNet(hidden=16,p=Params(omega=3.0,thickness=0.020,motor=0.5))
    Lg=net.L_grid; print(" grid: n=%d, dL=%.4f"%(len(Lg),np.median(np.diff(Lg))))
    Pg=net.P_grid; Rg=net.R_grid.real
    Lf=np.linspace(Lg[0],Lg[-1],600001)
    from scipy.interpolate import CubicSpline
    sP=CubicSpline(Lg,Pg); sR=CubicSpline(Lg,Rg); sr=CubicSpline(Lg,Rg/Pg)
    def zer(sp):
        y=sp(Lf,1); i=np.where(np.sign(y[:-1])*np.sign(y[1:])<0)[0]; return Lf[i]
    zP,zR,zr=zer(sP),zer(sR),zer(sr)
    for m in range(2,9):
        L0=m*net.lam/2
        f=lambda z:z[np.argmin(abs(z-L0))]
        print(f" m={m} L_P'={f(zP):8.3f} L_R'={f(zR):8.3f} L_r'={f(zr):8.3f}  (L_P-L_r)/lam={(f(zP)-f(zr))/net.lam:+.5f} (L_R-L_r)/lam={(f(zR)-f(zr))/net.lam:+.5f}")
except Exception as e: print(" discreto no evaluado:",e)
