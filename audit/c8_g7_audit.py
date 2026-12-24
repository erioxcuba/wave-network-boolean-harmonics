"""C8: independent audit of the G7 bundle (experiments/g7_confirmation of branch experiment/g7-confirmation @4c43f6d).
Usage: python -X utf8 c8_g7_audit.py <path to experiments/g7_confirmation>
No training. Own re-evaluation of seed 60413 (own integrator, exact-L impedances), statistics, basin audit, weighting falsifier."""
import os, sys, json, hashlib, re, subprocess, numpy as np
from math import comb, erfc, sqrt
from scipy.optimize import brentq
G=sys.argv[1]; RUNS=os.path.join(G,'runs')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c8_stats import exact_mcnemar, newcombe_paired, holm
SEEDS=(60413,60427,60443,60457,60493); RULES=('L','P','R','F','S'); B=24
w,T,rho,air,eta_in,thick,motor,fric,amp=3.0,30.65,0.1,0.25,25/16,0.020,0.5,0.05,0.1
Tc=T+1j*w*rho*eta_in; k=np.sqrt((w**2-1j*w*air)*rho/Tc); k=-k if k.imag>0 else k; kr,ka=k.real,-k.imag
def load(seed,rule):
    j=json.load(open(os.path.join(RUNS,f'{seed}_{rule}.json'))); z=np.load(os.path.join(RUNS,f'{seed}_{rule}.npz'),allow_pickle=False); return j,z
print("== A. Hashes (la copia de trabajo tiene CRLF; se normaliza a LF como en el indice de git) ==")
ok=True
for line in open(os.path.join(G,'pre_run_SHA256SUMS')).read().replace('\r','').strip().split('\n'):
    h,f=line.split(None,1); d=open(os.path.join(G,f.strip()),'rb').read().replace(b'\r\n',b'\n'); ok&=(hashlib.sha256(d).hexdigest()==h)
print(" 10/10 hashes coinciden tras normalizar CRLF->LF:",ok)
print("\n== B. Emparejamiento, ramas y reglas ==")
src=open(os.path.join(G,'g7_run.py'),encoding='utf8').read()
print(" lineas de g7_run.py que contienen 'lam' (la regla de actualizacion no debe usarlas):",[l.strip()[:90] for l in src.split('\n') if re.search(r'\blam\b|\.lam',l)])
print(" ganancia/tope:",[l.strip() for l in src.split('\n') if 'tanh' in l or 'np.clip' in l])
same_L0=same_rng=True; step0_equal=True; inactive=0.0; off_json=0.0
for s in SEEDS:
    L0s=set(); rs=set(); ref=None
    for r in RULES:
        j,z=load(s,r); L0s.add(hashlib.sha256(np.ascontiguousarray(z['L0']).tobytes()).hexdigest()); rs.add(j['training_rng_sha']); off_json=max(off_json,j['max_off_difference'])
        st=tuple(z[f'pre_update_0_{n}'] for n in ('L','base','alone','taught','active'))
        if ref is None: ref=st
        else: step0_equal&=all(np.array_equal(a,b) for a,b in zip(ref,st))
        for it in (0,49,99,199,499):
            al,ta,ac=z[f'pre_update_{it}_alone'],z[f'pre_update_{it}_taught'],z[f'pre_update_{it}_active']
            if (~ac).any(): inactive=max(inactive,float(np.max(abs(al[~ac]-ta[~ac]))))
    same_L0&=(len(L0s)==1); same_rng&=(len(rs)==1)
print(f" L0 identico entre reglas dentro de cada semilla: {same_L0} | digesto del RNG de entrenamiento identico: {same_rng} | estados del paso 0 (L, base, libre, enseñado, activo) identicos entre las 5 reglas: {step0_equal}")
print(f" diferencia libre-enseñado en ejemplos inactivos (5 instantaneas x 25 corridas): {inactive}; maximo registrado por corrida (json): {off_json}")
print("\n== C. Fronteras de cuenca y armonicos: tablas de G7 frente a mis raices exactas ==")
def r_fun(L):
    NP=.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr)); NR=.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr); return -NR/NP
xs=np.linspace(14,178,400001); rv=r_fun(xs); idx=np.where(rv[:-1]*rv[1:]<0)[0]
my_cuts=np.array([brentq(r_fun,xs[i],xs[i+1],xtol=1e-12) for i in idx]); my_ext=np.array([m*np.pi/kr for m in range(1,10)])
_,z0=load(SEEDS[0],'F'); print(" cuts G7 :",np.round(z0['cuts'],3)); print(" cuts mias:",np.round(my_cuts,3)); print(f" max|dif| cuts {np.max(abs(z0['cuts']-my_cuts)):.2e} ; extremos G7 vs m*pi/k_r: {np.max(abs(z0['extrema']-my_ext)):.2e}")
cuts=my_cuts; tot_changed={r:0 for r in RULES}; par_bad=0; below=0; links=0; Rcross=0; bound_final={r:0 for r in RULES}
for s in SEEDS:
    for r in RULES:
        j,z=load(s,r); b0=np.searchsorted(cuts,z['L0']); b1=np.searchsorted(cuts,z['L_final']); cr=z['crossings']
        tot_changed[r]+=int((b0!=b1).sum()); par_bad+=int(((b1-b0-cr)%2!=0).sum()); below+=int((cr<abs(b1-b0)).sum()); links+=cr.size
        if r=='R': Rcross+=int(cr.sum())
        bound_final[r]+=int(((z['L_final']<=14)|(z['L_final']>=178)).sum())
print(" cuerdas con cuenca final != inicial (mis fronteras):",tot_changed," (G7 informa L 2200, P 3894, R 0, F 1625, S 1592 de 7800)")
print(f" consistencia de cruces acumulados con la variacion neta de cuenca: violaciones de paridad {par_bad}, cruces < |dcuenca| {below} de {links} cuerdas-corrida; cruces totales de R={Rcross}")
print(" cuerdas con L_final en un tope [14,178]:",bound_final)
print("\n== D. Reevaluacion independiente de la semilla 60413 (mi integrador, impedancias en L exacto, sin interpolacion) ==")
links_=np.array([(i,3+kk) for i in range(3) for kk in range(16)]+[(3+kk,19) for kk in range(16)]+[(2,19)]); n=20
EX=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],float); ans=np.array([-1,1,1,-1.])
def Mmat(L):
    s=(-Tc*k/np.tan(k*L))*thick; x=(Tc*k/np.sin(k*L))*thick; M=np.zeros((L.shape[0],n,n),complex)
    for kk,(i,j) in enumerate(links_):
        M[:,i,i]+=s[:,kk]; M[:,j,j]+=s[:,kk]; M[:,i,j]+=x[:,kk]; M[:,j,i]+=x[:,kk]
    return -1j/w*M
def evaluate(L,exact=True):
    rng=np.random.default_rng(99); M=Mmat(L); out=[]
    for _ in range(16):
        u=np.zeros((L.shape[0],4,n),complex); u[...,2]=1.0; u[...,:2]=EX; u[...,3:]=np.exp(2j*np.pi*rng.random(u[...,3:].shape))*0.9
        for _ in range(int(round(240/0.18))):
            d=u@M+(motor*(1-abs(u)**2)-fric)*u; d[...,:3]=0; u=u+0.5*0.18*d
        z=u[...,-1]; out.append((z*ans).real>np.cos(np.deg2rad(45))*abs(z))
    return np.concatenate(out,axis=1)
tot_trials=0; tot_mis=0; per_rule={}
for r in RULES:
    j,z=load(60413,r); H=evaluate(z['L_final']); mism=int((H!=z['hits']).sum()); per_rule[r]=(int((H.sum(1)==64).sum()),int(j['perfect']),mism,int((H.sum(1)!=z['hits'].sum(1)).sum()))
    tot_trials+=H.size; tot_mis+=mism
    print(f" {r}: perfectas mias {per_rule[r][0]}/24 | G7 {per_rule[r][1]}/24 | ensayos distintos {per_rule[r][2]}/{H.size} | redes con distinta puntuacion {per_rule[r][3]}")
print(f" total: {tot_trials-tot_mis}/{tot_trials} ensayos identicos")
print("\n== E. Estadistica pareada recomputada (red = unidad; semillas = bloques) ==")
perf={r:np.array([np.array(load(s,r)[0]['scores_hits'])==64 for s in SEEDS]) for r in RULES}
print(" perfectas por semilla:",{r:perf[r].sum(1).tolist() for r in RULES}," totales:",{r:int(perf[r].sum()) for r in RULES})
rows=[]
for x in ('L','P','R'):
    a,b=perf['F'],perf[x]; B_=int((a&~b).sum()); C_=int((~a&b).sum()); d,lo,hi=newcombe_paired(a,b); rows.append((x,B_,C_,exact_mcnemar(B_,C_),d,lo,hi,(a.sum(1)-b.sum(1))/24))
ph=holm([r_[3] for r_ in rows])
for r_,p in zip(rows,ph): print(f" F vs {r_[0]}: F-solo {r_[1]}, otro-solo {r_[2]}, McNemar exacto p={r_[3]:.3e}, Holm(3) p={p:.3e}; dif riesgo {r_[4]:+.4f} IC95 Newcombe (red como unidad) ({r_[5]:+.3f},{r_[6]:+.3f}); dif por semilla {np.round(r_[7],3).tolist()}")
a,b=perf['F'],perf['S']; B_=int((a&~b).sum()); C_=int((~a&b).sum()); d,lo,hi=newcombe_paired(a,b)
print(f" F vs S (secundaria): ({B_},{C_}) p={exact_mcnemar(B_,C_):.3f}; dif {d:+.4f} IC95 ({lo:+.3f},{hi:+.3f}); por semilla {((a.sum(1)-b.sum(1))/24).round(3).tolist()}")
for x in ('L','P','R'):
    dd=(perf['F'].sum(1)-perf[x].sum(1))/24; t=dd.mean()/(dd.std(ddof=1)/sqrt(5)) if dd.std(ddof=1)>0 else float('inf')
    from scipy import stats
    ci=stats.t.interval(0.95,4,loc=dd.mean(),scale=dd.std(ddof=1)/sqrt(5)) if dd.std(ddof=1)>0 else (dd.mean(),dd.mean())
    print(f" F-{x} a nivel de BLOQUE (5 semillas): media {dd.mean():+.3f}, IC95 t(4) ({ci[0]:+.3f},{ci[1]:+.3f}); signo a favor de F en {(dd>0).sum()}/5; p sign-flip exacto bilateral minimo = {2/2**5:.4f}")
for r in RULES:
    c=perf[r].sum(1); p=c.sum()/120; chi=((c-24*p)**2).sum()/(24*p*(1-p)) if 0<p<1 else 0.0
    print(f" homogeneidad entre semillas ({r}): chi2(4)={chi:.2f} p={stats.chi2.sf(chi,4):.3f}",end=';')
print("\n  (potencia muy baja con 5 bloques: no demuestra independencia entre redes)")
print("\n== F. Falsador de ponderacion: estados guardados (solo lectura) ==")
def comps(L,al,ta,seed=None):
    P=I(L,Pg); dP=I(L,dPg); R=I(L,Rg); dR=I(L,dRg); r=R/P; dr=(dR*P-R*dP)/P**2
    def ends(u):
        a_=u[...,links_[:,0]]; b_=u[...,links_[:,1]]; S=abs(a_)**2+abs(b_)**2; return S,2*(a_*b_.conj()).real/(S+1e-30)
    Ss,cs=ends(al); St,ct=ends(ta); r_=r[:,None,:]; D=1+r_*cs; Dt=1+r_*ct; dl=ct-cs; A=dl/(D*Dt)
    return dict(dr=dr,delta=dl,A=A,D=D,Dt=Dt,Ss=Ss,St=St,cs=cs,ct=ct,r=r_)
Lg=np.linspace(12,180,6000)
def tabs(L):
    NPf=.5*(np.sinh(2*ka*L)/(2*ka)+np.sin(2*kr*L)/(2*kr)); NRf=.5*(np.cos(kr*L)*np.sinh(ka*L)/ka+np.sin(kr*L)*np.cosh(ka*L)/kr)
    Dd=np.sin(kr*L)**2+np.sinh(ka*L)**2; C0=.25*T*amp**2*abs(k)**2; return C0*NPf/Dd,-C0*NRf/Dd
Pg,Rg=tabs(Lg); dPg=np.gradient(Pg,Lg); dRg=np.gradient(Rg,Lg); I=lambda x,t:np.interp(x,Lg,t)
Phi0=[];fail=[];dom_dis=[];gainratio=[]
for s in SEEDS:
    jL,zL=load(s,'L'); c=comps(zL['pre_update_0_L'],zL['pre_update_0_alone'],zL['pre_update_0_taught']); act=zL['pre_update_0_active']
    sd=c['delta'].sum(1); sA=c['A'].sum(1); has=(abs(sd)>0)&(abs(sA)>0)
    dis=np.where(has,np.sign(sd)!=np.sign(sA),False); nstr=np.maximum(has.sum(1),1); Phi0.extend((dis.sum(1)/nstr).tolist())
    fail.extend((np.array(jL['scores_hits'])!=64).tolist())
    w_=abs(c['A']); dom=np.take_along_axis(np.sign(c['delta']),np.argmax(w_,1)[:,None,:],1)[:,0,:]
    dom_dis.append(np.mean((np.sign(sd)!=dom)[has])); gl=np.abs(c['dr']*c['delta'].mean(1)); gf=np.abs(c['dr']*c['A'].mean(1)); m=(gl>0)&(gf>0); gainratio.append(np.median(gf[m]/gl[m]))
Phi0=np.array(Phi0); fail=np.array(fail)
from scipy.stats import mannwhitneyu
u,pv=mannwhitneyu(Phi0[fail],Phi0[~fail],alternative='greater'); auc=u/(fail.sum()*(~fail).sum())
print(f" paso 0 (mismos estados para las 5 reglas): fraccion Phi de cuerdas con sign(sum delta) != sign(sum A) por red: mediana {np.median(Phi0):.3f}, rango [{Phi0.min():.3f},{Phi0.max():.3f}]")
print(f" redes que L NO resuelve ({fail.sum()}/120) vs resuelve ({(~fail).sum()}/120): Phi mediana {np.median(Phi0[fail]):.3f} vs {np.median(Phi0[~fail]):.3f}; AUC (Phi predice fallo de L) = {auc:.3f}, Mann-Whitney unilateral p={pv:.3f}")
print(f" signo de la suma lineal != signo del ejemplo dominante (peso |A_e|) en {np.mean(dom_dis):.3f} de las cuerdas; mediana de |g_F|/|g_L| por semilla: {np.round(gainratio,2).tolist()}")
for it in (49,99,199,499):
    ph=[];fl=[]
    for s in SEEDS:
        jL,zL=load(s,'L'); c=comps(zL[f'pre_update_{it}_L'],zL[f'pre_update_{it}_alone'],zL[f'pre_update_{it}_taught']); sd=c['delta'].sum(1); sA=c['A'].sum(1); has=(abs(sd)>0)&(abs(sA)>0)
        dis=np.where(has,np.sign(sd)!=np.sign(sA),False); ph.extend((dis.sum(1)/np.maximum(has.sum(1),1)).tolist()); fl.extend((np.array(jL['scores_hits'])!=64).tolist())
    ph=np.array(ph); fl=np.array(fl)
    if fl.sum() and (~fl).sum():
        u,pv=mannwhitneyu(ph[fl],ph[~fl],alternative='greater'); print(f" iteracion {it:3d} (estados de L): Phi mediana fallos {np.median(ph[fl]):.3f} vs exitos {np.median(ph[~fl]):.3f}; AUC {u/(fl.sum()*(~fl).sum()):.3f}; p={pv:.3f}")
