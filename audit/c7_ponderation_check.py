"""C7: A = A1 + A2 decomposition of the log-contrast, reference dependence, intensity/correlation split of the energy contrast.
Forward evaluations ONLY (no training, no length updates). Continuum-string model (c7_continuum_net.py). Run: python -X utf8 c7_ponderation_check.py"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c7_continuum_net import make_continuum_net, kcont
from isonet import Params, init_lengths, score
from isonet.network import TASKS, right
p=Params(omega=3.0,thickness=0.020,motor=0.5); net=make_continuum_net(); k,_=kcont(p); kr,ka=k.real,-k.imag; K2=abs(k)**2
Lg=net.L_grid; I=lambda x,t:np.interp(x,Lg,t)
Pt,dPt,Rt,dRt=net.P_grid,net.dP_grid,net.R_grid.real,net.dR_grid.real
rng=np.random.default_rng(3)
print("== PART I: algebra exacta (numeros aleatorios) ==")
for m in (2,3):
    u=ka*m*np.pi/kr; nu=(-1)**m; r=-nu/np.cosh(u); n=500000
    cs=rng.uniform(-1,1,n); cm=rng.uniform(-1,1,n); d=cm-cs; D=1+r*cs; am=1+r*cm
    A=d/(D*am); A1=d/D**2; A2=-r*d**2/(D**2*am)
    print(f" m={m} (nu={nu:+d}, r*={r:+.4f}): max|A-(A1+A2)|={np.max(abs(A-A1-A2)):.1e}; sign(A)=sign(delta) en {np.mean(np.sign(A)==np.sign(d)):.4f}; sign(A2)=nu en {np.mean(np.sign(A2[d!=0])==nu):.4f}")
# energy-contrast decomposition: exact algebra (no model)
for m in (1,2,3,5):
    u=ka*m*np.pi/kr; nu=(-1)**m; r=-nu/np.cosh(u); n=200000
    Ss_=rng.uniform(.3,2.5,n); Sm_=rng.uniform(.3,2.5,n); cs=rng.uniform(-1,1,n); cm=rng.uniform(-1,1,n)
    Sb=(Sm_+Ss_)/2; cb=(cm+cs)/2; dS=Sm_-Ss_; dd=cm-cs; ab=1+r*cb
    e1=np.max(abs((Sm_*(1+r*cm)-Ss_*(1+r*cs))-(ab*dS+r*Sb*dd))); e2=np.max(abs((Sm_*cm-Ss_*cs)-(cb*dS+Sb*dd)))
    pp=2*K2/np.sinh(u)**2; r2=nu*K2/np.cosh(u); lhs=-pp*(ab*dS+r*Sb*dd)+r2*(cb*dS+Sb*dd)
    Kf=K2*(np.cosh(u)**2+1)/(np.sinh(u)**2*np.cosh(u)); cc=2*np.cosh(u)/(1+np.cosh(u)**2); rhs=Kf*nu*(Sb*dd+(cb-nu*cc)*dS)
    print(f" m={m}: D(Sa)=a_bar dS + r S_bar d  err {e1:.1e}; D(Sc)=c_bar dS+S_bar d err {e2:.1e}; dG'/P = K nu [S_bar d+(c_bar-nu c_crit)dS] err {np.max(abs(lhs-rhs)):.1e};  Lambda_m=1+2/sinh^2u={1+2/np.sinh(u)**2:.2f}, K/|k|^2={Kf/K2:.2f}")
# global sign g2 = r r' Q  vs d(r^2)/dL at random L
L=rng.uniform(20,170,200000); r_=I(L,Rt)/I(L,Pt); dr_=(I(L,dRt)*I(L,Pt)-I(L,Rt)*I(L,dPt))/I(L,Pt)**2
cs=rng.uniform(-1,1,L.size); cm=np.clip(cs+rng.normal(0,.5,L.size),-1,1); d=cm-cs; D=1+r_*cs; am=1+r_*cm
g2=-dr_*(-r_*d**2/(D**2*am)); ok_=(d!=0)&(abs(dr_)>1e-12)&(abs(r_)>1e-9)
print(f" signo global de g2=-r'<A2> = signo de (r^2)' en {np.mean(np.sign(g2[ok_])==np.sign((r_*dr_)[ok_])):.4f} de {ok_.sum()} puntos (L aleatorio, estados aleatorios)")
# zeros of r (basin boundaries) and of r'
Lf=np.linspace(14,178,820001); rf=I(Lf,Rt)/I(Lf,Pt); z0=Lf[np.where(rf[:-1]*rf[1:]<0)[0]]; dr=np.gradient(rf,Lf); z1=Lf[np.where(dr[:-1]*dr[1:]<0)[0]]
print(" ceros de r (fronteras de cuenca de A2):",np.round(z0[:8],2)); print(" ceros de r' (armonicos, m*lam_eff/2):",np.round(z1[:8],2))
# reference dependence (MC): delta independent of c_s, symmetric zero mean
r=-0.9; n=3_000_000; cs=np.clip(rng.normal(.3,.2,n),-1,1); dl=rng.normal(0,.2,n); cm=np.clip(cs+dl,-1,1); d=cm-cs
Ds=1+r*cs; Dm=1+r*cm; Db=1+r*(cs+cm)/2; A=d/(Ds*Dm)
print("\n== referencia (MC, delta indep. de c_s, simetrica, r=-0.9): medias ==")
print(f" A total        = {A.mean():+.5f}")
print(f" ref. libre    : <A1>={np.mean(d/Ds**2):+.5f}  <A2>={np.mean(A-d/Ds**2):+.5f}")
print(f" ref. enseñado : <A1>={np.mean(d/Dm**2):+.5f}  <A2>={np.mean(A-d/Dm**2):+.5f}   (A2 cambia de signo)")
print(f" ref. simetrica: <A1>={np.mean(d/Db**2):+.5f}  <A2>={np.mean(A-d/Db**2):+.5f}   (A2 es impar en delta)")
cb=np.clip(rng.normal(.3,.2,n),-1,1); dd=rng.normal(0,.2,n); cs2=np.clip(cb-dd/2,-1,1); cm2=np.clip(cb+dd/2,-1,1)
print(f" c_barra indep. de delta (intercambiable): <A>={np.mean((cm2-cs2)/((1+r*cm2)*(1+r*cs2))):+.5f}")
print("\n== PARTE II: medida hacia adelante (continuo, SIN entrenar) ==")
t=TASKS["XOR"]; B=48; seed_rng=np.random.default_rng(7)
L0=init_lengths(net,seed_rng,B,lo=36.0,hi=74.0); M=net.matrix(L0,0.05*seed_rng.normal(size=(B,net.n)))
base=net.settle(M,net.start(B,seed_rng),140.0,tol=1e-4); ok=right(base[...,-1],t,degrees=35.0)
alone=net.settle(M,base,55.0,tol=0.0); taught=net.settle(M,base,55.0,t,np.where(ok,0.0,2.0),tol=0.0)
lk=net.links
def ends(u):
    a,b=u[...,lk[:,0]],u[...,lk[:,1]]; S=abs(a)**2+abs(b)**2; return S,2*(a*b.conj()).real/S
Ss,cs_=ends(alone); Sm,cm_=ends(taught); act=np.broadcast_to((~ok)[...,None],Ss.shape)
print(f" ejemplos con maestro activo: {(~ok).mean():.3f} | |dS/S| med {np.median(abs((Sm-Ss)/Ss)[act]):.3f} | |dc| med {np.median(abs(cm_-cs_)[act]):.3f}")
actk=((~ok).sum(1)[:,None]*np.ones((1,net.K),int))>0
for m in (2,3,4):
    Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m; r=I(Ls,Rt)/I(Ls,Pt); r2=nu*K2/np.cosh(u)
    d=cm_-cs_; Ds=1+r*cs_; Dm=1+r*cm_; Db=1+r*(cs_+cm_)/2
    A=d/(Ds*Dm); A1=d/Ds**2; A2=A-A1
    mA,mA1,mA2=A.mean(1),A1.mean(1),A2.mean(1)                # mean over the 4 examples (0 where gate off)
    lam,lam1,lam2=-r2*mA,-r2*mA1,-r2*mA2
    sel=actk&(abs(mA)>1e-12)
    wrong=sel&(lam1>0); resc=wrong&(lam<0); stab=sel&(lam<0); stab1=sel&(lam1<0)
    nact=(~ok).sum(1)[:,None]*np.ones((1,net.K),int)
    print(f"\n m={m} (L*={Ls:.2f}, nu={nu:+d}, r*={r:+.3f}, cosh u={np.cosh(u):.3f}): n cuerdas con maestro = {sel.sum()}")
    print(f"   estables: completa {stab[sel].mean():.3f} | solo A1 {stab1[sel].mean():.3f} | solo A2 {np.mean((lam2<0)[sel]):.3f} (A2 nunca desestabiliza: max lam2={lam2[sel].max():.1e})")
    print(f"   A1 inestable (paridad 'equivocada'): {wrong.sum()} cuerdas; A2 las rescata (lam<0): {resc.sum()} ({resc.sum()/max(wrong.sum(),1):.3f})")
    print(f"   mediana |<A2>|/|<A1>| = {np.median(abs(mA2[sel])/abs(mA1[sel])):.3f}; |<A1>|>|<A2>| en {np.mean(abs(mA1[sel])>abs(mA2[sel])):.3f}")
    for nn in (2,3,4):
        s2=sel&(nact==nn)
        if s2.sum(): print(f"   n_act={nn}: n={s2.sum():4d}  rescate={np.mean(resc[s2&(lam1>0)]) if (s2&(lam1>0)).sum() else float('nan'):.3f}  mediana|<A2>|/|<A1>|={np.median(abs(mA2[s2])/abs(mA1[s2])):.3f}")
    print(f"   mapa tanh (pendiente 15): 15|lam1|>2: {np.mean(15*abs(lam1[sel])>2):.3f} | 15|lam2|>1: {np.mean(15*abs(lam2[sel])>1):.3f}, >2: {np.mean(15*abs(lam2[sel])>2):.3f} | completa 1+15 lam fuera de (-1,1): {np.mean(abs(1+15*lam[sel])>1):.3f}")
    # reference dependence on real states
    Dm_=1+r*cm_; A2m=(r*d**2/(Dm_**2*Ds)).mean(1); A2s=(A-d/Db**2).mean(1)
    print(f"   MEDIANA <A2> ref. libre {np.median(mA2[sel]):+.4f} | ref. enseñado {np.median(A2m[sel]):+.4f} | ref. simetrica {np.median(A2s[sel]):+.4f} ; fraccion con <A2><0: libre {np.mean(mA2[sel]<0):.3f}, enseñado {np.mean(A2m[sel]<0):.3f}, simetrica {np.mean(A2s[sel]<0):.3f}")
    # ---- energy contrast: intensity vs correlation split (exact) and G5-like variants
    P0=I(Ls,Pt); dl=0.2
    def Gv(Lp,kind):
        P,dP,R,dR=I(Lp,Pt),I(Lp,dPt),I(Lp,Rt),I(Lp,dRt); rr=R/P; drr=(dR*P-R*dP)/P**2
        def one(S,c):
            a=1+rr*c
            if kind=='V':   return S*(dP*a+P*drr*c)
            if kind=='lnV': return dP/P+drr*c/a
            if kind=='Sgeo0': return S*drr*c/a          # keep S, drop P'/P, keep normalisation (G5-like)
            if kind=='lin': return drr*c               # linear correlation contrast (G5-like)
        return -(one(Sm,cm_)-one(Ss,cs_))
    sl=lambda kind:(Gv(Ls+dl,kind)-Gv(Ls-dl,kind))/(2*dl)   # per example slope (B,4,K)
    sV,sln,sG5,slin=sl('V'),sl('lnV'),sl('Sgeo0'),sl('lin')
    Sb=(Sm+Ss)/2; cb=(cm_+cs_)/2; dS=Sm-Ss; ccrit=2*np.cosh(u)/(1+np.cosh(u)**2)
    Kf=K2*(np.cosh(u)**2+1)/(np.sinh(u)**2*np.cosh(u))
    form=-(P0*Kf*nu*(Sb*d+(cb-nu*ccrit)*dS))                 # predicted dg/dL of V-contrast (g=-DeltaG)
    sel_e=act&(abs(sV)>1e-14)
    print(f"   [V] pendiente por ejemplo: formula exacta vs numerica: mediana err rel {np.median(abs(form-sV)[sel_e]/abs(sV)[sel_e]):.2e}; signos {np.mean(np.sign(form[sel_e])==np.sign(sV[sel_e])):.4f}")
    inten=abs((cb-nu*ccrit)*dS); corr=Sb*abs(d)
    print(f"   [V] parte intensidad |(c_barra-nu c_crit)dS| / parte correlacion S_barra|d|: mediana {np.median(inten[act]/corr[act]):.3f}, p90 {np.percentile(inten[act]/corr[act],90):.3f}, fraccion >1: {np.mean((inten/corr)[act]>1):.3f}")
    ref=sel_e&(abs(sln)>1e-14)
    print(f"   acuerdo de signo POR EJEMPLO con ln V: V {np.mean(np.sign(sV[ref])==np.sign(sln[ref])):.3f} | S-conserva,geom=0,norm {np.mean(np.sign(sG5[ref])==np.sign(sln[ref])):.3f} | lineal {np.mean(np.sign(slin[ref])==np.sign(sln[ref])):.3f}")
    # per string (mean over 4 examples)
    sm=lambda x:x.mean(1); R_=actk&(abs(sm(sln))>1e-14)
    print(f"   acuerdo de signo POR CUERDA con ln V: V {np.mean(np.sign(sm(sV))[R_]==np.sign(sm(sln))[R_]):.3f} | S-conserva {np.mean(np.sign(sm(sG5))[R_]==np.sign(sm(sln))[R_]):.3f} | lineal {np.mean(np.sign(sm(slin))[R_]==np.sign(sm(sln))[R_]):.3f} | solo A1 {np.mean(np.sign(-r2*mA1)[R_]==np.sign(-r2*mA)[R_]):.3f} | solo A2 {np.mean(np.sign(-r2*mA2)[R_]==np.sign(-r2*mA)[R_]):.3f}")
print("\n== PARTE II-b: paridad, consistencia y dominancia de ejemplos (estados iniciales, armonicos m=2,3,4) ==")
def per_m(m):
    Ls=m*np.pi/kr; u=ka*Ls; nu=(-1)**m; r=I(Ls,Rt)/I(Ls,Pt); r2=nu*K2/np.cosh(u)
    d=cm_-cs_; Ds=1+r*cs_; Dm=1+r*cm_; A=d/(Ds*Dm); A1=d/Ds**2
    return -r2*A.mean(1), -r2*A1.mean(1), A, d
res={m:per_m(m) for m in (2,3,4)}; selm=actk&(abs(res[2][0])>1e-12)&(abs(res[3][0])>1e-12)&(abs(res[4][0])>1e-12)
for nm,ix in (("completa",0),("solo A1",1)):
    c23=np.mean((res[2][ix]<0)[selm]==(res[3][ix]<0)[selm]); c24=np.mean((res[2][ix]<0)[selm]==(res[4][ix]<0)[selm])
    print(f" {nm:9s}: P(estable en m=2 y m=3 coinciden)={c23:.3f} (paridad distinta) | m=2 y m=4: {c24:.3f} (misma)")
A_=res[2][2]; d_=res[2][3]
sg=np.sign(d_); actm=(abs(d_)>0)
npos=((sg>0)&actm).sum(1); nneg=((sg<0)&actm).sum(1); consist=((npos==0)|(nneg==0))&((npos+nneg)>0)
print(f" cuerdas cuyos ejemplos activos tienen TODOS el mismo signo de delta (preferencia consistente): {np.mean(consist[actk]):.3f}")
w=abs(A_); dom=w.max(1)/np.maximum(w.sum(1),1e-30); w2=abs(d_); dom2=w2.max(1)/np.maximum(w2.sum(1),1e-30)
sA=np.sign(A_.sum(1)); sdom=np.sign(np.take_along_axis(A_,np.argmax(w,1)[:,None,:],1)[:,0,:])
print(f" dominancia (mayor |A_e|/suma|A_e|): mediana {np.median(dom[actk]):.3f}, p90 {np.percentile(dom[actk],90):.3f} | con pesos iguales (|delta|): mediana {np.median(dom2[actk]):.3f}")
print(f" signo de la suma de ln V = signo del ejemplo dominante en {np.mean((sA==sdom)[actk&(sA!=0)]):.3f} de las cuerdas; con suma lineal de delta: {np.mean((np.sign(d_.sum(1))==np.take_along_axis(np.sign(d_),np.argmax(w2,1)[:,None,:],1)[:,0,:])[actk&(d_.sum(1)!=0)]):.3f}")
print("\n== PARTE III: referencia nula sin entrenar para A2-solo (prediccion: L_final = armonico de su cuenca) ==")
Bn=120; rr_=np.random.default_rng(11); Lr=init_lengths(net,rr_,Bn,lo=36.0,hi=74.0)
Lf=np.linspace(14,178,820001); rf=I(Lf,Rt)/I(Lf,Pt); r2f=rf**2
def basin_harm(L):
    out=np.empty_like(L); hs=np.array([m*np.pi/kr for m in range(1,12)])
    zr=Lf[np.where(rf[:-1]*rf[1:]<0)[0]]                      # fronteras (r=0)
    for idx,x in np.ndenumerate(L):
        lo=zr[zr<x].max() if (zr<x).any() else Lf[0]; hi=zr[zr>x].min() if (zr>x).any() else Lf[-1]
        inb=hs[(hs>lo)&(hs<hi)]; out[idx]=inb[0] if len(inb) else hs[np.argmin(abs(hs-x))]
    return out
Lsnap=basin_harm(Lr); Lnear=np.round(Lr/(np.pi/kr))*(np.pi/kr)
print(f" desplazamiento medio al armonico de su cuenca {np.mean(abs(Lsnap-Lr))/net.lam:.3f} lambda; fraccion distinta del armonico mas cercano {np.mean(abs(Lsnap-Lnear)>1e-6):.3f}")
for nm,LL in [("aleatorias sin ajustar",Lr),("ajustadas a su armonico de cuenca",Lsnap),("ajustadas al armonico mas cercano",Lnear)]:
    sc=score(net,"XOR",LL,starts=16,degrees=45.0,seed=99); print(f" XOR perfecto (64/64 >0.99) {nm}: {(sc>0.99).sum()}/{Bn}  | exactitud media {sc.mean():.3f}")
