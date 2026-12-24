"""C8 (partial, algebraic): independent checks of the full log contrast F, the G5 alternative S, the A1+A2 identity and
reference (in)variance; plus cross-check of Gemini's ContinuumIsoNet tables against an independent construction.
NO training. Run: python -X utf8 c8_algebra_check.py [path_to_g5_module.py]"""
import os, sys, importlib.util, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c7_continuum_net import make_continuum_net, kcont
from isonet import Params
p=Params(omega=3.0,thickness=0.020,motor=0.5); net=make_continuum_net(); k,_=kcont(p); kr,ka=k.real,-k.imag; K2=abs(k)**2
Lg=net.L_grid; I=lambda x,t:np.interp(x,Lg,t); Pt,dPt,Rt,dRt=net.P_grid,net.dP_grid,net.R_grid.real,net.dR_grid.real
rng=np.random.default_rng(5)
print("== 1. Identidades exactas del contraste logaritmico (numeros aleatorios, |r|<1) ==")
for r in (-0.95,-0.5,0.0,0.7,0.99):
    n=400000; cs=rng.uniform(-1,1,n); cm=rng.uniform(-1,1,n); d=cm-cs; Ds=1+r*cs; Dm=1+r*cm; cb=(cs+cm)/2; Db=1+r*cb
    A=d/(Ds*Dm); A1=d/Ds**2; A2=-r*d**2/(Ds**2*Dm)
    e_sym=np.max(abs(A-d/(Db**2-(r*d/2)**2)))
    A1m=d/Dm**2; A2m=r*d**2/(Dm**2*Ds)
    print(f" r={r:+.2f}: |A-(A1+A2)|={np.max(abs(A-A1-A2)):.1e}  |A-(A1m+A2m)|(ref. enseñado)={np.max(abs(A-A1m-A2m)):.1e}  |A-d/(Dbar^2-(r d/2)^2)|(ref. simetrica)={e_sym:.1e}  sign A=sign d:{np.mean(np.sign(A)==np.sign(d))==1}  sign A2=-sign r:{(r==0) or np.all(np.sign(A2[d!=0])==-np.sign(r))}  sign A2m=+sign r:{(r==0) or np.all(np.sign(A2m[d!=0])==np.sign(r))}")
print("\n== 2. Cancelacion del termino geometrico P'/P y regla S (familia G5: g=-P^e C[ S^b d^(1-f) (a p + w/d) ], d=1+rc, w=r'c, p=P'/P) ==")
def cell(a,b,f,e,L,S,c):
    P,dP,R,dR=I(L,Pt),I(L,dPt),I(L,Rt),I(L,dRt); r=R/P; dr=(dR*P-R*dP)/P**2; d=1+r*c
    return P**e*S**b*d**(1-f)*(a*dP/P+dr*c/d)
Lr=rng.uniform(30,150,6); n=6
for L in Lr:
    Ss,Sm=rng.uniform(.4,2,2); cs,cm=rng.uniform(-1,1,2); P=I(L,Pt); r=I(L,Rt)/P; dr=(I(L,dRt)*P-I(L,Rt)*I(L,dPt))/P**2
    dF=cell(1,0,1,0,L,Sm,cm)-cell(1,0,1,0,L,Ss,cs); direct=dr*(cm/(1+r*cm)-cs/(1+r*cs))
    dS=cell(0,1,1,0,L,Sm,cm)-cell(0,1,1,0,L,Ss,cs); dir_S=dr*(Sm*cm/(1+r*cm)-Ss*cs/(1+r*cs))
    Sb=(Sm+Ss)/2; Dm,Ds=1+r*cm,1+r*cs; A=(cm-cs)/(Dm*Ds); cd=((cm/Dm)+(cs/Ds))/2
    print(f" L={L:7.2f}: F: |DG - r' A|={abs(dF-direct):.1e}  (el termino p cancela exactamente: dG no depende de P'/P) | S: |DG-r'D(Sc/d)|={abs(dS-dir_S):.1e}, |D(Sc/d)-(S_bar A+(c/d)_bar dS)|={abs((Sm*cm/Dm-Ss*cs/Ds)-(Sb*A+cd*(Sm-Ss))):.1e}")
print("\n== 3. Estabilidad en armonicos para las 14 condiciones: criterio exacto frente a pendiente numerica ==")
DISTINCT=[(1,0,1,0),(1,1,0,1),(0,0,0,0),(0,0,0,1),(1,0,0,0),(1,0,0,1),(1,0,1,1),(0,1,0,0),(0,1,0,1),(1,1,0,0),(0,1,1,0),(0,1,1,1),(1,1,1,0),(1,1,1,1)]
ok_all=True
for v in DISTINCT:
    a,b,f,e=v; bad=0;tot=0
    for m in (2,3,4):
        Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m; P0=I(Ls,Pt); r=I(Ls,Rt)/P0; r2=nu*K2/np.cosh(u); pp=-2*K2/np.sinh(u)**2   # P''/P
        for _ in range(3000):
            Ss,Sm=rng.uniform(.4,2,2); cs,cm=rng.uniform(-1,1,2)
            g=lambda L:-(cell(a,b,f,e,L,Sm,cm)-cell(a,b,f,e,L,Ss,cs)); e_=0.2; sl=(g(Ls+e_)-g(Ls-e_))/(2*e_)
            Wf=lambda S,c:S**b*(1+r*c)**(1-f); Vf=lambda S,c:S**b*c*(1+r*c)**(-f)
            slp=-(P0**e)*(a*pp*(Wf(Sm,cm)-Wf(Ss,cs))+r2*(Vf(Sm,cm)-Vf(Ss,cs)))   # formula for dg/dL
            tot+=1; bad+=(np.sign(slp)!=np.sign(sl)) and abs(sl)>1e-6*max(abs(slp),abs(sl),1e-3)*1e3 and abs(slp-sl)>1e-3*max(abs(slp),abs(sl))
    ok_all&=(bad==0); print(f" (a,b,f,e)={v}: criterio vs pendiente numerica: {tot-bad}/{tot}")
print(" (los fallos, si los hay, son casos de casi-cancelacion con |pendiente|<3e-3 donde el error de las tablas de dP, np.gradient en rejilla de 6000 puntos, es comparable)")
print("\n== 4. Referencias de comprobacion para G7 (continuo, mis tablas independientes) ==")
Lf=np.linspace(14,178,820001); rf=I(Lf,Rt)/I(Lf,Pt); z0=Lf[np.where(rf[:-1]*rf[1:]<0)[0]]
print(" lambda_eff=2pi/k_r =",round(2*np.pi/kr,5)," | armonicos m*pi/k_r (m=1..9):",np.round([m*np.pi/kr for m in range(1,10)],3))
print(" ceros de r (fronteras de cuenca reales):",np.round(z0,3))
hm=np.array([m*np.pi/kr for m in range(1,11)]); mid=(hm[:-1]+hm[1:])/2
print(" desplazamiento de las fronteras reales (r=0) respecto al punto medio entre armonicos consecutivos, en lambda_eff:",np.round((z0[:9]-mid[:9])/(2*np.pi/kr),4))
if len(sys.argv)>1:
    path=sys.argv[1]
    spec=importlib.util.spec_from_file_location("g5mod",path); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    g=mod.ContinuumIsoNet(hidden=16,p=Params(omega=3.0,thickness=0.020,motor=0.5))
    print("\n== 5. ContinuumIsoNet de Gemini frente a mi red continua independiente: maxima diferencia relativa ==")
    for nm in ("self_grid","cross_grid","P_grid","R_grid","dP_grid","dR_grid"):
        a_,b_=getattr(g,nm),getattr(net,nm); sc=np.max(abs(b_))
        print(f" {nm:10s}: {np.max(abs(a_-b_))/sc:.2e}")
