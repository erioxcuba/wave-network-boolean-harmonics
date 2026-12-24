"""C9: independent audit of G8 (branch experiment/g8-direction-size, final a51e9ad, frozen 5edcdd8). Read-only; no training.
Usage: python -X utf8 c9_g8_audit.py <path to experiments/g8_direction_size>"""
import os,sys,json,hashlib,numpy as np
from math import sqrt
from scipy import stats
from scipy.optimize import brentq
G=sys.argv[1]; RUNS=os.path.join(G,'runs'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from c8_stats import exact_mcnemar,newcombe_paired,holm
SEEDS=(73129,73139,73141,73156,73167); RULES=('LL','LF','FL','FF'); B=24
w,T,rho,air,eta_in,thick,motor,fric,amp=3.0,30.65,0.1,0.25,25/16,0.020,0.5,0.05,0.1
Tc=T+1j*w*rho*eta_in; k=np.sqrt((w**2-1j*w*air)*rho/Tc); k=-k if k.imag>0 else k; kr,ka=k.real,-k.imag; LAM=2*np.pi/kr
def load(s,r): return json.load(open(os.path.join(RUNS,f'{s}_{r}.json'))),np.load(os.path.join(RUNS,f'{s}_{r}.npz'),allow_pickle=False)
print("== A. Hashes ==")
ok=True
for line in open(os.path.join(G,'pre_run_SHA256SUMS')).read().replace('\r','').strip().split('\n'):
    h,f=line.split(None,1); d=open(os.path.join(G,f.strip()),'rb').read().replace(b'\r\n',b'\n'); ok&=(hashlib.sha256(d).hexdigest()==h)
print(" todos los hashes previos coinciden (CRLF->LF):",ok)
# tables
def r_fun(L):
    NP=.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr)); NR=.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr); return -NR/NP
xs=np.linspace(14,178,400001); rv=r_fun(xs); idx=np.where(rv[:-1]*rv[1:]<0)[0]
cuts=np.array([brentq(r_fun,xs[i],xs[i+1],xtol=1e-12) for i in idx]); harm=np.array([m*np.pi/kr for m in range(1,10)])
def PR(L):
    NPf=.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr)); NRf=.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)
    Dd=np.sin(kr*L)**2+np.sinh(ka*L)**2; C0=.25*T*amp**2*abs(k)**2; return C0*NPf/Dd,-C0*NRf/Dd
Lg=np.linspace(12,180,400001); Pg,Rg=PR(Lg); dPg=np.gradient(Pg,Lg); dRg=np.gradient(Rg,Lg); I=lambda x,t:np.interp(x,Lg,t)
links_=np.array([(i,3+kk) for i in range(3) for kk in range(16)]+[(3+kk,19) for kk in range(16)]+[(2,19)]); n=20
def donors(L,al,ta):
    P=I(L,Pg);dP=I(L,dPg);R=I(L,Rg);dR=I(L,dRg); r=R/P; dr=(dR*P-R*dP)/P**2
    def ends(u):
        a_=u[...,links_[:,0]];b_=u[...,links_[:,1]];S=abs(a_)**2+abs(b_)**2; return 2*(a_*b_.conj()).real/(S+1e-30)
    cs=ends(al);ct=ends(ta); r_=r[:,None,:]; D=1+r_*cs;Dt=1+r_*ct; dl=ct-cs
    return -dr*dl.mean(1), -dr*(dl/(D*Dt)).mean(1)   # g_L, g_F (own re-derivation)
print("\n== B. Emparejamiento, ramas inactivas, reconstruccion de los pasos hibridos ==")
same_L0=same_rng=step0=True; inact=0.0; err_step=0.0; err_dd=0; nsnap=0; sign_mis=0; mag_mis=0; zero_viol=0; nlinks=0
agree_g=[];sign_dis_own=[]
for s in SEEDS:
    ref=None;L0s=set();rs=set()
    for r in RULES:
        j,z=load(s,r); L0s.add(hashlib.sha256(np.ascontiguousarray(z['L0']).tobytes()).hexdigest()); rs.add(j['training_rng_sha'])
        cur=[z['pre_update_0_'+q] for q in ('L','base','alone','taught','active','gL','gF','dL','dF')]
        if ref is None: ref=cur
        else: step0&=all(np.array_equal(a,b) for a,b in zip(ref,cur))
        for it in (0,49,99,199,499):
            p=f'pre_update_{it}_'; act=z[p+'active']; al,ta=z[p+'alone'],z[p+'taught']
            if (~act).any(): inact=max(inact,float(abs(al[~act]-ta[~act]).max()))
            dL,dF,st=z[p+'dL'],z[p+'dF'],z[p+'step']
            want=dL if r=='LL' else dF if r=='FF' else (np.sign(dL)*abs(dF) if r=='LF' else np.sign(dF)*abs(dL))
            err_step=max(err_step,float(abs(want-st).max()))
            dd=z[p+'gL'];err_dd=max(err_dd,float(abs(1.5*np.tanh(10*z[p+'gL'])-dL).max()),float(abs(1.5*np.tanh(10*z[p+'gF'])-dF).max()))
            sd,md=(dL,dL) if r=='LL' else (dF,dF) if r=='FF' else ((dL,dF) if r=='LF' else (dF,dL))
            nzs=sd!=0; sign_mis+=int((np.sign(st[nzs&(md!=0)])!=np.sign(sd[nzs&(md!=0)])).sum()); mag_mis+=int((abs(st[nzs])!=abs(md[nzs])).sum()); zero_viol+=int(((sd==0)&(st!=0)).sum()+((md==0)&(st!=0)).sum()); nlinks+=st.size; nsnap+=1
            gL,gF=donors(z[p+'L'],al,ta); agree_g.append((np.corrcoef(gL.ravel(),z[p+'gL'].ravel())[0,1],np.corrcoef(gF.ravel(),z[p+'gF'].ravel())[0,1],float(np.mean(np.sign(gL)==np.sign(z[p+'gL'])),),float(np.mean(np.sign(gF)==np.sign(z[p+'gF'])))))
    same_L0&=len(L0s)==1; same_rng&=len(rs)==1
print(f" L0 igual entre las 4 celdas: {same_L0}; digesto RNG igual: {same_rng}; estados del paso 0 identicos entre celdas: {step0}")
print(f" ejemplos inactivos: max|libre-enseñado| = {inact}")
print(f" {nsnap} instantaneas ({nlinks} enlaces): paso guardado vs reconstruido de dL,dF: max err {err_step}; d vs 1.5 tanh(10 g): max err {err_dd:.1e}")
print(f"  signo del donante de signo no respetado: {sign_mis}; modulo != donante de tamaño: {mag_mis}; pasos != 0 con donante nulo: {zero_viol}")
ag=np.array(agree_g); print(f" mi propia g_L,g_F (tablas continuas, sin tocar su codigo) vs g guardados: corr min {ag[:,0].min():.6f} (L), {ag[:,1].min():.6f} (F); coincidencia de signo min {ag[:,2].min():.4f} (L), {ag[:,3].min():.4f} (F)")
print("\n== C. Cuencas, armonicos y distancia armonica ==")
cj=np.load(os.path.join(RUNS,'73129_FF.npz'))
print(f" cuts G8 vs mios: {np.max(abs(cj['cuts']-cuts)):.1e}; extremos vs m*pi/k_r: {np.max(abs(cj['extrema']-harm)):.1e}")
chg={r:0 for r in RULES};par=0;low=0;dmine={r:[] for r in RULES};dr_={r:[] for r in RULES};w01={r:[] for r in RULES};Rcr={}
for r in RULES:
    for s in SEEDS:
        j,z=load(s,r); b0=np.searchsorted(cuts,z['L0']);b1=np.searchsorted(cuts,z['L_final']);cr=z['crossings']
        chg[r]+=int((b0!=b1).sum()); par+=int(((b1-b0-cr)%2!=0).sum()); low+=int((cr<abs(b1-b0)).sum())
        L=z['L_final']; dd=abs(L-LAM*.5*np.rint(2*L/LAM))/LAM; dmine[r].append(dd.mean()); dr_[r].append(np.mean(j['per_net_damped_d'])); w01[r].append((dd<.01).mean())
print(f" cambios de cuenca (mis fronteras): {chg}   [G8: LL 2196, LF 1836, FL 1848, FF 1603]; violaciones de paridad {par}, cruces<|dcuenca| {low}")
print(" distancia armonica media (mia: lambda=2pi/k_r exacto | G8): "+"; ".join(f"{r} {np.mean(dmine[r]):.5f} | {np.mean(dr_[r]):.5f}" for r in RULES)+f"; dentro de 0.01 lambda: "+", ".join(f"{r} {100*np.mean(w01[r]):.1f}%" for r in RULES))
print("\n== D. Reevaluacion independiente de la semilla 73129 (mi integrador, impedancias en L exacto) ==")
EX=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],float); ans=np.array([-1,1,1,-1.])
def Mmat(L):
    s_=(-Tc*k/np.tan(k*L))*thick; x=(Tc*k/np.sin(k*L))*thick; M=np.zeros((L.shape[0],n,n),complex)
    for kk,(i,j) in enumerate(links_): M[:,i,i]+=s_[:,kk];M[:,j,j]+=s_[:,kk];M[:,i,j]+=x[:,kk];M[:,j,i]+=x[:,kk]
    return -1j/w*M
def evaluate(L):
    rng=np.random.default_rng(99);M=Mmat(L);out=[]
    for _ in range(16):
        u=np.zeros((L.shape[0],4,n),complex);u[...,2]=1.0;u[...,:2]=EX;u[...,3:]=np.exp(2j*np.pi*rng.random(u[...,3:].shape))*0.9
        for _ in range(int(round(240/0.18))):
            d=u@M+(motor*(1-abs(u)**2)-fric)*u;d[...,:3]=0;u=u+0.5*0.18*d
        z=u[...,-1];out.append((z*ans).real>np.cos(np.deg2rad(45))*abs(z))
    return np.concatenate(out,axis=1)
tot=0;mis=0
for r in RULES:
    j,z=load(73129,r);H=evaluate(z['L_final']);m=int((H!=z['hits']).sum());tot+=H.size;mis+=m
    print(f" {r}: perfectas mias {int((H.sum(1)==64).sum())}/24 | G8 {j['perfect']}/24 | ensayos distintos {m}/{H.size} | redes con puntuacion distinta {int((H.sum(1)!=z['hits'].sum(1)).sum())}")
print(f" total: {tot-mis}/{tot} ensayos identicos")
print("\n== E. Estadistica pareada (red = unidad; semilla = bloque) ==")
perf={r:np.array([np.array(load(s,r)[0]['scores_hits'])==64 for s in SEEDS]) for r in RULES}
print(" perfectas por semilla:",{r:perf[r].sum(1).tolist() for r in RULES},"totales:",{r:int(perf[r].sum()) for r in RULES})
acc={r:np.mean([load(s,r)[0]['mean_accuracy'] for s in SEEDS]) for r in RULES}; print(" precision media:",{r:round(float(v),4) for r,v in acc.items()})
con=[('FL','LL','direccion con tamaño L'),('FF','LF','direccion con tamaño F'),('LF','LL','tamaño con direccion L'),('FF','FL','tamaño con direccion F')]
rows=[]
for x,y,nm in con:
    a,b=perf[x],perf[y];B_=int((a&~b).sum());C_=int((~a&b).sum());d,lo,hi=newcombe_paired(a,b);rows.append((x,y,nm,B_,C_,exact_mcnemar(B_,C_),d,lo,hi,(a.sum(1)-b.sum(1))/24))
ph=holm([r_[5] for r_ in rows])
for r_,p in zip(rows,ph): print(f" {r_[0]}-{r_[1]} ({r_[2]}): {r_[3]}/{r_[4]}; p={r_[5]:.3e}; Holm(4)={p:.3e}; dif {100*r_[6]:+.2f} pts IC95 Newcombe ({100*r_[7]:+.1f},{100*r_[8]:+.1f}); por semilla {np.round(100*r_[9],1).tolist()}")
for x,y in (('FF','LL'),('LF','FL')):
    a,b=perf[x],perf[y];B_=int((a&~b).sum());C_=int((~a&b).sum());print(f" secundario {x}-{y}: {B_}/{C_}; p={exact_mcnemar(B_,C_):.3e}; dif {100*(a.mean()-b.mean()):+.2f} pts por semilla {np.round(100*(a.sum(1)-b.sum(1))/24,1).tolist()}")
m=lambda r:perf[r].mean(1)
dirm=.5*((m('FL')-m('LL'))+(m('FF')-m('LF')));sizm=.5*((m('LF')-m('LL'))+(m('FF')-m('FL')));inter=m('FF')-m('LF')-m('FL')+m('LL')
for nm,v in (('efecto principal direccion',dirm),('efecto principal tamaño',sizm),('interaccion FF-LF-FL+LL',inter)):
    print(f" {nm}: media {100*v.mean():+.2f} pts; por semilla {np.round(100*v,1).tolist()}; IC95 t(4) ({100*stats.t.interval(.95,4,loc=v.mean(),scale=v.std(ddof=1)/sqrt(5))[0]:+.1f},{100*stats.t.interval(.95,4,loc=v.mean(),scale=v.std(ddof=1)/sqrt(5))[1]:+.1f})")
# interaction at network level: Y = FF-LF-FL+LL in {-2..2}
Y=(perf['FF'].astype(int)-perf['LF']-perf['FL']+perf['LL']).ravel()
nz=Y[Y!=0]; print(f" interaccion por red: Y>0 {int((Y>0).sum())}, Y<0 {int((Y<0).sum())}, Y=0 {int((Y==0).sum())}; media {Y.mean():+.3f} (IC95 normal {Y.mean()-1.96*Y.std(ddof=1)/sqrt(Y.size):+.3f},{Y.mean()+1.96*Y.std(ddof=1)/sqrt(Y.size):+.3f}); prueba de signos exacta p={exact_mcnemar(int((Y>0).sum()),int((Y<0).sum())):.3e}")
# interaction in log-odds is weaker: saturating ceiling
print(" nota: la interaccion negativa en puntos porcentuales es en parte un techo (FF<=120, LF=107 ya casi satura); en escala logit no hay modelo con 4 celdas y 2 factores que la separe sin supuestos.")
for it in ('FF','LF'):pass
a,b=perf['FF'],perf['LF'];d,lo,hi=newcombe_paired(a,b)
print(f" FF vs LF: dif {100*d:+.2f} pts IC95 ({100*lo:+.1f},{100*hi:+.1f}); p={exact_mcnemar(int((a&~b).sum()),int((~a&b).sum())):.3f}. El IC incluye 0 pero tambien diferencias de hasta ~{100*hi:.0f} puntos a favor de FF o ~{-100*lo:.0f} a favor de LF: NO es equivalencia (sin margen prefijado).")
for x,y in (('LF','LL'),('FL','LL')):
    dd=(perf[x].sum(1)-perf[y].sum(1))/24; print(f" {x}-{y} por bloque: signo positivo {int((dd>0).sum())}/5; p sign-flip exacto bilateral minimo 0.0625")
print("\n== F. Magnitud y movimiento en los estados guardados (diagnostico, no causal) ==")
for r in RULES:
    ratios=[];dis=[]
    for s in SEEDS:
        _,z=load(s,r)
        for it in (0,49,99,199,499):
            p=f'pre_update_{it}_'; dL,dF=z[p+'dL'],z[p+'dF']; nzm=(dL!=0)&(dF!=0); ratios.append(abs(dF).mean()/abs(dL).mean()); dis.append(np.mean(np.sign(dL[nzm])!=np.sign(dF[nzm])))
    print(f" {r}: media |dF|/|dL| en sus propios estados {np.mean(ratios):.2f}; desacuerdo de signo {100*np.mean(dis):.1f}%")
print(" paso 0 (estado comun a las 4 celdas): ",end='')
dl=np.concatenate([load(s,'LL')[1]['pre_update_0_dL'].ravel() for s in SEEDS]);df=np.concatenate([load(s,'LL')[1]['pre_update_0_dF'].ravel() for s in SEEDS])
print(f"|dF|/|dL| {abs(df).mean()/abs(dl).mean():.2f}; desacuerdo {100*np.mean(np.sign(dl)!=np.sign(df)):.1f}%; corr(|dL|,|dF|)={np.corrcoef(abs(dl),abs(df))[0,1]:.2f}")
print(" Contrafactico exacto en el paso 0 (mismo estado): el paso medio realizado de LL y LF difiere solo por magnitud; el 'recorrido medio realizado' de toda la trayectoria no es una variable de intervencion.")
print("\n== G. ¿Es |dF| un multiplo constante de |dL|? (paso 0, estado comun, 7800 enlaces) ==")
ad,af=abs(dl),abs(df); c=(ad*af).sum()/(ad**2).sum(); res=1-((af-c*ad)**2).sum()/((af-af.mean())**2).sum()
print(f" mejor factor constante c={c:.2f}; R2 de |dF| ≈ c|dL| = {res:.3f}; corr(log|dL|,log|dF|)={np.corrcoef(np.log(ad),np.log(af))[0,1]:.3f}")
ratio=af/ad; print(f" cociente |dF|/|dL| por enlace: percentiles 5/25/50/75/95 = {np.round(np.percentile(ratio,[5,25,50,75,95]),2).tolist()}")
print(f" enlaces con |dL|<0.1 (regimen lineal de tanh): {np.mean(ad<.1):.2f}; cociente mediano alli {np.median(ratio[ad<.1]):.2f} frente a {np.median(ratio[ad>=.1]):.2f} en el resto")
