"""Independent audit; no imports or modifications of isonet, no training.
Analytic continuous model at omega=3, frozen endpoints. Saved G7 states read only.
Run python check_stability.py --g7 ../g7_confirmation/runs
"""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
import mpmath as mp
from numpy.polynomial.legendre import leggauss
mp.mp.dps=65
T, rho, omega, air, kv, amp=30.65,.1,3.,.25,25/16,.1
q=np.sqrt(rho*(omega**2-1j*omega*air)/(T+1j*omega*rho*kv)); k=q.real; b=-q.imag; Q=abs(q)**2; lam=2*np.pi/k; C0=T*amp**2*Q/4
# Independently obtain P,R from integrals of endpoint transfer functions;
# closed-form integrals used for analytic and high precision checks.
nodes, weights=leggauss(128); t=(nodes+1)/2; wt=weights/2

def direct(L,c,S=1.):
    # Construct complex endpoints with |a|=|b|=sqrt(S/2) and cos(phase difference)=c.
    L,c,S=np.broadcast_arrays(np.asarray(L,float),c,S)
    a=np.sqrt(S/2); z=a*np.exp(1j*np.arccos(np.clip(c,-1,1)))
    grad=q*(-a[...,None]*np.cos(q*L[...,None]*(1-t))+z[...,None]*np.cos(q*L[...,None]*t))/np.sin(q*L[...,None])
    return T*amp**2/4*L*np.sum(abs(grad)**2*wt,axis=-1)

def at(m):
    H=m*np.pi/k; u=b*H; C=np.cosh(u); sh=np.sinh(u); nu=(-1.)**m
    P=C0*C/(2*b*sh); r=-nu/C; R=P*r
    P2=-2*Q*P/sh**2; r2=nu*Q/C; R2=P2*r+P*r2
    return H,P,r,P2,r2,R2,C,nu

def conditions(m,cs,ct,Ss,St):
    H,P,r,P2,r2,R2,C,nu=at(m)
    ds=1+r*cs; dt=1+r*ct
    Vs=P*Ss*ds; Vt=P*St*dt
    rv=Ss*(P2+R2*cs); tv=St*(P2+R2*ct)
    fv=P2/P+r2*cs/ds; ft=P2/P+r2*ct/dt
    dV=tv-rv; F=ft-fv; L=r2*(ct-cs)
    # exact contrast identities (not using numerical gradients)
    assert np.allclose(dV,P2/P*(Vt-Vs)+P*r2*(St*ct-Ss*cs),rtol=1e-10,atol=1e-12)
    assert np.allclose(F,r2*(ct-cs)/(ds*dt),rtol=1e-10,atol=1e-12)
    return rv,fv,dV,F,L,Vt-Vs, St*ct-Ss*cs

# Analytic derivatives checked by arbitrary precision differentiation of independently integrated closed form.
j=mp.j; pT=mp.mpf('30.65'); prho=mp.mpf('.1'); pw=mp.mpf(3); pa=mp.mpf('.25'); pkv=mp.mpf(25)/16; pA=mp.mpf('.1')
pq=mp.sqrt(prho*(pw**2-j*pw*pa)/(pT+j*pw*prho*pkv)); pk=mp.re(pq); pb=-mp.im(pq); pQ=abs(pq)**2; pC0=pT*pA**2*pQ/4

def mp_terms(x):
    D=mp.sin(pk*x)**2+mp.sinh(pb*x)**2
    I=mp.sinh(2*pb*x)/(4*pb)+mp.sin(2*pk*x)/(4*pk)
    J=mp.cos(pk*x)*mp.sinh(pb*x)/(2*pb)+mp.cosh(pb*x)*mp.sin(pk*x)/(2*pk)
    return pC0*I/D,-pC0*J/D

def high_precision():
    vals=[]; maxfirst=mp.mpf(0); maxerr=mp.mpf(0); analytic=[]
    for m in range(1,10):
        x=m*mp.pi/pk; C=mp.cosh(pb*x); sh=mp.sinh(pb*x); nu=(-1)**m
        P,R=mp_terms(x); rr=R/P
        p=lambda x:mp_terms(x)[0]; Rf=lambda x:mp_terms(x)[1]; rf=lambda x:mp_terms(x)[1]/mp_terms(x)[0]
        pp=-2*pQ*P/sh**2; r2=nu*pQ/C; R2=pp*rr+P*r2
        fs=[p,Rf,rf]; expected=[pp,R2,r2]
        maxfirst=max(maxfirst,*[abs(mp.diff(f,x)) for f in fs])
        maxerr=max(maxerr,*[abs(mp.diff(f,x,2)-y) for f,y in zip(fs,expected)])
        crit=2*C/(1+C*C)
        vals.append(dict(m=m,L=float(x),c_crit=float(crit),P=float(P),r=float(rr),P2=float(pp),R2=float(R2),r2=float(r2)))
    assert maxfirst<mp.mpf('1e-55') and maxerr<mp.mpf('1e-55')
    return {'max_abs_first':str(maxfirst),'max_abs_second_error':str(maxerr),'harmonics':vals}

# Double precision independent wave quadrature finite difference (fourth order).
def second(fn,H,h=.015):
    return (-fn(H+2*h)+16*fn(H+h)-30*fn(H)+16*fn(H-h)-fn(H-2*h))/(12*h*h)

def first(fn,H,h=.015):
    return (fn(H-2*h)-8*fn(H-h)+8*fn(H+h)-fn(H+2*h))/(12*h)

def quadrature():
    rng=np.random.default_rng(15617); n=1200; m=rng.integers(1,10,n); H=at(m)[0]
    cs=rng.uniform(-1,1,n); ct=rng.uniform(-1,1,n); Ss=rng.uniform(.2,3,n); St=rng.uniform(.2,3,n)
    V_s=lambda x:direct(x,cs,Ss); V_t=lambda x:direct(x,ct,St)
    expectations=conditions(m,cs,ct,Ss,St)[:4]
    obs=(V_s,lambda x:np.log(V_s(x)),lambda x:V_t(x)-V_s(x),lambda x:np.log(V_t(x))-np.log(V_s(x)))
    out={}
    for label,fn,want in zip(['relax_V','relax_logV','contrast_V','contrast_logV'],obs,expectations):
        a=second(fn,H); mask=np.abs(want)>1e-6
        out[label]={'n':n,'max_abs_first':float(np.max(abs(first(fn,H)))),'max_abs_curvature_error':float(np.max(abs(a-want))),'sign_agree_nonzero':float(np.mean(np.sign(a[mask])==np.sign(want[mask])))}
        assert out[label]['sign_agree_nonzero']==1.
    return out

# Explicit physical endpoint states: contrast rules can disagree in either direction.
# For m=2, equal endpoint amplitudes under each state. Correlation controls relative phase.
def examples():
    out=[]
    for name,cs,ct,Ss,St in [('both_restore',-.1,.5,1,1),('both_repel',.5,-.1,1,1),('V_repels_F_restores',-.1,.5,1,3),('V_restores_F_repels',.5,-.1,3,1),('V_F_neutral',.2,.2,1,1),('amplitude_only',.2,.2,1,2)]:
        _,_,v,f,lin,_,_=conditions(np.array(2),cs,ct,Ss,St)
        out.append(dict(name=name,cs=cs,ct=ct,Ss=Ss,St=St,kappa_V=float(v),kappa_F=float(f),kappa_L=float(lin)))
    # Same symmetric distribution of delta in all three scenarios. Means equal, no absolute sign universal.
    pairs=[('fixed_free',[0.,0.],[-.3,.3]),('fixed_taught',[-.3,.3],[0.,0.]),('exchangeable',[-.15,.15],[.15,-.15]),('larger_symmetric',[ -.3,.3],[.3,-.3])]
    fluctuations=[]
    for name,cs,ct in pairs:
        cs,ct=np.array(cs),np.array(ct); m=np.full(2,2)
        _,_,v,f,l,_,_=conditions(m,cs,ct,1.,1.)
        fluctuations.append(dict(case=name,delta_mean=float((ct-cs).mean()),delta2=float(((ct-cs)**2).mean()),kappa_V=float(v.mean()),kappa_F=float(f.mean()),kappa_L=float(l.mean())))
    return out,fluctuations

# Saved-state analysis. Restrict to links already within 0.01 damped wavelength at pre-step 499.
# Evaluate coefficients at corresponding *exact* harmonic keeping saved endpoints frozen.
# Report both all links and subset where at least one teacher-active example.
links=np.array([(i,3+h) for i in range(3) for h in range(16)]+[(3+h,19)for h in range(16)]+[(2,19)])

def get_sc(u):
    a,bb=u[...,links[:,0]],u[...,links[:,1]]; S=abs(a)**2+abs(bb)**2; c=2*(a*bb.conj()).real/S
    return S,c

def summary(z):
    z=np.asarray(z);tol=1e-12; a=15*z
    return {'n':int(z.size),'mean_kappa':float(z.mean()),'mean_15kappa':float(a.mean()),'mean_multiplier':float(1-a.mean()),'restoring_pct':float(100*np.mean(a>tol)),'stable_linear_map_pct':float(100*np.mean((a>tol)&(a<2-tol))),'neutral_pct':float(100*np.mean(abs(a)<=tol)),'overshoot_unstable_pct':float(100*np.mean(a>2+tol)),'repelling_pct':float(100*np.mean(a<-tol)),'median_15kappa':float(np.median(a)),'percentiles_15kappa':np.percentile(a,[1,5,25,50,75,95,99]).tolist()}

def archived(root):
    ans={}; hashes={}
    for ref in ('F','L','S','P','R'):
        vals=[]; info=[]; perseed={}
        for p in sorted(root.glob('*_'+ref+'.npz')):
            hashes[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
            z=np.load(p); L=z['pre_update_499_L']; al=z['pre_update_499_alone']; ta=z['pre_update_499_taught']; active=z['pre_update_499_active']; assert np.array_equal(al[~active],ta[~active]); Ss,cs=get_sc(al); St,ct=get_sc(ta)
            m=np.rint(2*L/lam).astype(int); H=at(m)[0]; near=abs(L-H)<.01*lam; act=np.broadcast_to(active.any(1)[:,None],L.shape)
            rv,rf,v,f,l,dv,dsc=conditions(m[:,None,:],cs,ct,Ss,St)
            # Compare exact V curvature common geometric term against remaining correlation term separately.
            _,P,_,P2,r2,_,_,_=at(m); z1=(P2/P)*dv.mean(1); z2=P*r2*dsc.mean(1)
            assert np.allclose(v.mean(1),z1+z2,atol=1e-12)
            x=np.stack([rv.mean(1),rf.mean(1),v.mean(1),f.mean(1),l.mean(1),z1,z2],axis=-1)
            vals.append(x.reshape(-1,7));info.append(np.stack([near,act],axis=-1).reshape(-1,2))
            if near.any(): perseed[p.stem.split('_')[0]]={'near':int(near.sum()),'near_and_active':int((near&act).sum()),'F':summary(x[...,3][near]),'V':summary(x[...,2][near]),'relax_V_individual_restoring_pct':float(100*np.mean(rv.transpose(0,2,1)[near]>1e-12))}
        if not vals:continue
        v=np.concatenate(vals); mask=np.concatenate(info); names=['relax_V','relax_lnV','V','F','L','V_geom','V_corr']; out={}
        for lab,select in [('all_projected',np.ones(len(v),bool)),('near',mask[:,0]),('near_active',mask.all(1))]:
            if select.any():
                data=v[select]; out[lab]={n:summary(data[:,i]) for i,n in enumerate(names)}
                out[lab]['geometric_dominance_mean_abs_ratio']=float(np.mean(abs(data[:,5]))/max(np.mean(abs(data[:,6])),1e-30))
                out[lab]['restoring_F_repel_V_pct']=float(100*np.mean((data[:,3]>1e-12)&(data[:,2]<-1e-12)))
                out[lab]['restoring_V_repel_F_pct']=float(100*np.mean((data[:,2]>1e-12)&(data[:,3]<-1e-12)))
        ans[ref]={'groups':out,'per_seed_near':perseed}
    return ans,hashes

# Genuine total derivative counterexample: fixed c=0, S=e^{a(L-H)}.
def total_counterexample():
    H,P,*_=at(2); a=.1
    frozen=lambda x:direct(x,0.,1.)
    total=lambda x:direct(x,0.,np.exp(a*(x-H)))
    return {'m':2,'S_prime':a,'partial_V':float(first(frozen,H)),'total_V':float(first(total,H)), 'expected_total_V':float(a*P),'partial_lnV':float(first(lambda x:np.log(frozen(x)),H)), 'total_lnV':float(first(lambda x:np.log(total(x)),H)),'003_density_partial_at_harmonic':float(-P/(T*H*H))}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--g7',type=Path,default=Path(__file__).resolve().parent.parent/'g7_confirmation/runs'); args=ap.parse_args()
    cases,fluc=examples(); diag,hashes=archived(args.g7)
    result={'parameters':dict(T=T,density=rho,omega=omega,air=air,kv=kv,amplitude=amp,q_real=k,q_imag=-b,lambda_damped=lam,Q=Q),'precision':high_precision(),'wave_quadrature':quadrature(),'examples':cases,'fluctuations':fluc,'total_counterexample':total_counterexample(),'G7_snapshot_diagnostics':diag,'source_sha256':hashes}
    (Path(__file__).resolve().parent/'stability_results.json').write_text(json.dumps(result,indent=2));
    print('Parameters',result['parameters']); print('high precision',result['precision']['max_abs_first'],result['precision']['max_abs_second_error']); print('Quadrature',result['wave_quadrature']);print('Examples',cases);print('Fluctuations',fluc);print('Total derivative',result['total_counterexample'])
    for rule,x in diag.items():
        for g in ['near','near_active']:
            print(rule,g,[(n,round(x['groups'][g][n]['mean_15kappa'],5),round(x['groups'][g][n]['restoring_pct'],2),round(x['groups'][g][n]['stable_linear_map_pct'],2),x['groups'][g][n]['n'])for n in ['relax_V','relax_lnV','V','F','L']])
