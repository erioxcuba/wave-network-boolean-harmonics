"""C6: factorial family of contrast rules  G = P^pi * W * d_L ln V,  W = S^sigma * a^tau,  a = 1 + r c.
   V = (1,1,1) ; ln V = (0,0,0).  Forward evaluations only (NO training). Run: python -X utf8 c6_factorial_check.py
Part I  : exact algebra check (continuum closed forms, random (S,c) pairs).
Part II : forward measurement on the unmodified discrete isonet model at random lengths (one settle of the free and
          taught branches, as in the first training step; no length update is applied)."""
import itertools, os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
w,T,rho,a_air,eta=3.0,30.65,0.1,0.25,25/16
Tc=T+1j*w*rho*eta; k=np.sqrt((w**2-1j*w*a_air)*rho/Tc); k=-k if k.imag>0 else k
kr,ka=k.real,-k.imag; K2=abs(k)**2
NP=lambda L:.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr))
NR=lambda L:.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)
Dd=lambda L:np.sin(kr*L)**2+np.sinh(ka*L)**2
Pc=lambda L:NP(L)/Dd(L); Rc=lambda L:-NR(L)/Dd(L)
VARS=[(s,t,p) for s in (0,1) for t in (0,1) for p in (0,1)]
name=lambda v:f"W=S^{v[0]}a^{v[1]},P^{v[2]}"+("  [V]" if v==(1,1,1) else "  [lnV]" if v==(0,0,0) else "")
def G(v,L,S,c,P,R,dP,dR):
    r=R/P; dr=(dR*P-R*dP)/P**2; a=1+r*c
    return P**v[2]*(S**v[0])*(a**v[1])*(dP/P+dr*c/a)
print("== PART I: criterio exacto  nu*D(W c/a) > Gamma*D(W),  Gamma=2cosh u/sinh^2 u  (estable <=> pendiente de dG>0) ==")
rng=np.random.default_rng(1); h=1e-4; bad=0; tot=0
for m in [2,3,5]:
    Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m; Gam=2*np.cosh(u)/np.sinh(u)**2
    for _ in range(4000):
        cm,cs=rng.uniform(-1,1,2); Sm,Ss=rng.uniform(.5,2.5,2)
        for v in VARS:
            def dG(L):
                P=Pc(L);R=Rc(L);dP=(Pc(L+h)-Pc(L-h))/(2*h);dR=(Rc(L+h)-Rc(L-h))/(2*h)
                return G(v,L,Sm,cm,P,R,dP,dR)-G(v,L,Ss,cs,P,R,dP,dR)
            e=0.05; slope=(dG(Ls+e)-dG(Ls-e))/(2*e)
            r=-nu/np.cosh(u); am,as_=1+r*cm,1+r*cs
            W=lambda S,a:(S**v[0])*(a**v[1]); Wm,Ws=W(Sm,am),W(Ss,as_)
            crit=nu*(Wm*cm/am-Ws*cs/as_)-Gam*(Wm-Ws)     # >0 <=> slope>0 (times positive factor)
            tot+=1; bad+= (np.sign(crit)!=np.sign(slope)) and abs(slope)>1e-9
print(f" criterio vs pendiente numerica: {tot-bad}/{tot} signos coinciden (fallos={bad})")
print(" Gamma_m = 2cosh u/sinh^2 u :",{m:round(2*np.cosh(ka*m*np.pi/kr)/np.sinh(ka*m*np.pi/kr)**2,2) for m in (1,2,3,4,5,10)})
# P gain across L
Lg=np.linspace(30,80,200001); Pv=Pc(Lg); 
print(" razon P(max)/P(min) en 30..80 (cada semi-onda):", round(Pv.max()/Pv.min(),1), "| P(L*_2)/P(antiresonancia contigua) =", round(Pc(2*np.pi/kr)/Pc(2.5*np.pi/kr),1))
print("\n== PART I-b: rectificacion con c fluctuante (Delta indep. de c_s) para W=1 (C activo) frente a W=a (C inactivo) ==")
r=-0.9; n=2_000_000; cs=np.clip(rng.normal(.3,.2,n),-1,1); d=rng.normal(0,.2,n); cm=np.clip(cs+d,-1,1)
am,as_=1+r*cm,1+r*cs
print(f" <D(c/a)>  [W=1, lnV]       = {np.mean(cm/am-cs/as_):+.5f}  (media de Delta c = {np.mean(cm-cs):+.5f})")
print(f" <D(c)>    [W=a, sin denom.] = {np.mean(cm-cs):+.5f}  -> lineal: sin rectificacion")
print("\n== PART II: medida hacia adelante en isonet (discreto N=100, SIN entrenar) ==")
from isonet import IsoNet,Params,init_lengths
from isonet.network import TASKS,right
net=IsoNet(hidden=16,p=Params(omega=3.0,thickness=0.020,motor=0.5)); t=TASKS["XOR"]
rng=np.random.default_rng(7); B=24
L=init_lengths(net,rng,B,lo=36.0,hi=74.0); mist=0.05*rng.normal(size=(B,net.n)); M=net.matrix(L,mist)
base=net.settle(M,net.start(B,rng),140.0,tol=1e-4); ok=right(base[...,-1],t,degrees=35.0)
alone=net.settle(M,base,55.0,tol=0.0); taught=net.settle(M,base,55.0,t,np.where(ok,0.0,2.0),tol=0.0)
lk=net.links
def ends(u): 
    a,b=u[...,lk[:,0]],u[...,lk[:,1]]; S=abs(a)**2+abs(b)**2; return S,2*(a*b.conj()).real/S
Ss_,cs_=ends(alone); Sm_,cm_=ends(taught)
act=np.broadcast_to((~ok)[...,None],Ss_.shape)
print(f" fraccion de ejemplos con maestro activo: {(~ok).mean():.3f}")
dS=(Sm_-Ss_)[act]/Ss_[act]; dc=(cm_-cs_)[act]
print(f" cuerdas-ejemplo activas: n={act.sum()}  |dS/S|: mediana {np.median(abs(dS)):.4f}, p90 {np.percentile(abs(dS),90):.4f} | |dc|: mediana {np.median(abs(dc)):.4f}, p90 {np.percentile(abs(dc),90):.4f}")
dS_all=abs((Sm_-Ss_)/Ss_)[act]; 
# discrete tables
Lg_=net.L_grid; Pt,dPt,Rt,dRt=net.P_grid,net.dP_grid,net.R_grid.real,net.dR_grid.real
I=lambda x,tb:np.interp(x,Lg_,tb)
# harmonics = zeros of r' in the discrete model
Lf=np.linspace(30,160,260001); rr=I(Lf,Rt)/I(Lf,Pt); dd=np.gradient(rr,Lf); z=Lf[np.where(dd[:-1]*dd[1:]<0)[0]]
harm={m:z[np.argmin(abs(z-m*net.lam/2))] for m in (2,3,4)}
print(" armonicos discretos (extremos de r):",{m:round(float(x),3) for m,x in harm.items()})
def gvar(v,Lp):
    P,dP,R,dR=I(Lp,Pt),I(Lp,dPt),I(Lp,Rt),I(Lp,dRt)
    Gm=G(v,Lp,Sm_,cm_,P,R,dP,dR); Gs=G(v,Lp,Ss_,cs_,P,R,dP,dR)
    return -(Gm-Gs).mean(1)            # (B,K)  mean over the 4 examples (0 where gate is off)
dl=0.2; res={}
for m,Ls in harm.items():
    for v in VARS:
        g0=gvar(v,Ls); sl=(gvar(v,Ls+dl)-gvar(v,Ls-dl))/(2*dl)
        res[(m,v)]=(g0,sl)
print("\n fraccion de cuerdas con pendiente estable (dg/dL<0) en el armonico, y acuerdo de signo con lnV (cuerdas con maestro activo)")
actk=(~ok).any(1)[:,None]*np.ones((1,net.K),bool)
print(" variante                      | m=2 estable  acuerdo | m=3 estable  acuerdo | m=4 estable  acuerdo | max|g(L*)| (debe ser ~0)")
for v in VARS:
    row=f" {name(v):29s} |"
    for m in (2,3,4):
        g0,sl=res[(m,v)]; ref=res[(m,(0,0,0))][1]; sel=actk&(abs(ref)>1e-12)
        row+=f" {np.mean(sl[sel]<0):10.3f} {np.mean(np.sign(sl[sel])==np.sign(ref[sel])):8.3f} |"
    row+=f" {max(abs(res[(m,v)][0]).max() for m in (2,3,4)):.1e}"
    print(row)
print("\n tamano de paso lejos del armonico: |15*g| en L*+3 (cuerdas activas), mediana [paso maximo tanh=1.5]; distancia a recorrer ~lambda/4=9.2")
for v in VARS:
    row=f" {name(v):29s}"
    for m in (2,3):
        g=gvar(v,harm[m]+3.0); s=actk&(g!=0); row+=f" m={m}: mediana |15g|={np.median(abs(15*g[s])):.4f}, frac(|15g|>1.5)={np.mean(abs(15*g[s])>1.5):.3f} ;"
    print(row)
print("\n== PART II-b: acuerdo de signo con lnV segun el numero de ejemplos activos por cuerda (contradiccion de patrones) ==")
nact=(~ok).sum(1)[:,None]*np.ones((1,net.K),int)      # (B,K)
print(" variante                      |"+"".join(f" n_act={n} (N) |" for n in (1,2,3,4)))
for v in VARS:
    if v[2]==1 and v!=(1,1,1): continue
    row=f" {name(v):29s} |"
    for n in (1,2,3,4):
        accs=[];cnt=0
        for m in (2,3,4):
            sl=res[(m,v)][1]; ref=res[(m,(0,0,0))][1]; sel=(nact==n)&(abs(ref)>1e-12)
            accs.append(np.sign(sl[sel])==np.sign(ref[sel])); cnt+=sel.sum()
        row+=f" {np.concatenate(accs).mean() if cnt else float('nan'):6.3f} ({cnt:4d}) |"
    print(row)
print("\n== contaminacion por amplitud: Gamma_m*|dS/S| frente a |dc| (cuerdas-ejemplo activas) ==")
for m in (2,3,4):
    Gam=2*np.cosh(ka*m*np.pi/kr)/np.sinh(ka*m*np.pi/kr)**2
    rat=Gam*abs(dS)/np.maximum(abs(dc),1e-9)
    print(f" m={m}: Gamma={Gam:5.2f}  mediana(Gamma|dS/S|/|dc|)={np.median(rat):.2f}  fraccion con razon>1: {np.mean(rat>1):.3f}")
print("\n== PART II-c: acuerdo de signo POR EJEMPLO (un solo ejemplo activo; separa contaminacion de amplitud de ponderacion entre ejemplos) ==")
def gex(v,Lp):
    P,dP,R,dR=I(Lp,Pt),I(Lp,dPt),I(Lp,Rt),I(Lp,dRt)
    return -(G(v,Lp,Sm_,cm_,P,R,dP,dR)-G(v,Lp,Ss_,cs_,P,R,dP,dR))   # (B,4,K)
print(" variante                      | m=2    m=3    m=4   (fraccion de ejemplos activos con la misma pendiente que lnV)")
for v in VARS:
    if v[2]==1 and v!=(1,1,1): continue
    row=f" {name(v):29s} |"
    for m in (2,3,4):
        Ls=harm[m]; sl=(gex(v,Ls+dl)-gex(v,Ls-dl))/(2*dl); ref=(gex((0,0,0),Ls+dl)-gex((0,0,0),Ls-dl))/(2*dl)
        sel=act&(abs(ref)>1e-12); row+=f" {np.mean(np.sign(sl[sel])==np.sign(ref[sel])):6.3f}"
    print(row)
print("\n== PART II-d: alternancia de paridad (lnV): pendiente estable por cuerda en m vs m' (mismos estados congelados) ==")
sg={m:(res[(m,(0,0,0))][1]<0) for m in (2,3,4)}; sel=actk&(abs(res[(2,(0,0,0))][1])>1e-12)
for a_,b_ in [(2,3),(3,4),(2,4)]:
    print(f" P(estable en m={a_} y m={b_} coinciden) = {np.mean(sg[a_][sel]==sg[b_][sel]):.3f}   [paridad {'distinta' if (a_-b_)%2 else 'igual'}]")
