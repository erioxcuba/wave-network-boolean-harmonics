"""G12a: only frozen G11 endpoint snapshots; no simulation/training."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys,json,hashlib
from pathlib import Path
import numpy as np
from collections import defaultdict
ROOT=Path(__file__).resolve().parent
G11=ROOT.parent/'g11_harmonic_gain'
REF=ROOT.parent/'g7_confirmation'
if not G11.exists():G11=ROOT/'reference'/'g11'
if not REF.exists():REF=ROOT/'reference'/'model'
sys.path.insert(0,str(REF))
from g6_reference import ContinuumIsoNet,compute_g6_components
net=ContinuumIsoNet()
seeds=(60413,60427,60443,60457,60493)
rules=('L','C','H','F')
cal=json.load(open(G11/'calibration.json'))
files=[G11/'calibration.json',G11/'G11_results.json',REF/'g6_reference.py',*sorted((REF/'isonet').glob('*.py')),*[G11/'runs'/f'{s}_{r}.npz' for s in seeds for r in rules]]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
before={str(p):sha(p) for p in files}
def rval(L):return np.interp(L,net.L_grid,net.R_grid.real)/np.interp(L,net.L_grid,net.P_grid)
def move(L,g):return np.clip(L+1.5*np.tanh(10*g),14,178)-L
def prod(r):return np.prod(-r[:,:64].reshape(-1,4,16),axis=1)
def frac(a):return float(np.mean(a)) if a.size else None
def qtile(a):return np.quantile(a,[0,.05,.25,.5,.75,.95,1]).tolist() if a.size else None
def decompose(c,active):
    d=c['delta'];w=1/(c['D']*c['D_ta']);dr=c['dr'][:,0,:]
    n=active.sum(1,keepdims=True);safe=np.maximum(n,1)
    # primary: active conditional average times active fraction
    a=(w*active[...,None]).sum(1)/safe
    b=d.sum(1)/safe
    avg=(w*d).sum(1)/safe
    A=-dr*(n/4)*a*b
    B=-dr*(n/4)*(avg-a*b)
    F=-dr*(w*d).mean(1)
    Aall=-dr*w.mean(1)*d.mean(1)
    Ball=F-Aall
    return F,A,B,Aall,Ball,w
def match_budget(L,g,target):
    # monotone function of positive scaling, bounded by limits. All network budgets matched separately.
    lo=np.zeros(len(L));hi=np.ones(len(L))
    def size(scale):return abs(move(L,g*scale[:,None])).sum(1)
    for _ in range(60):
        need=size(hi)<target-1e-10
        if not need.any():break
        hi=np.where(need,hi*2,hi)
    feasible=size(hi)>=target-1e-8
    for _ in range(65):
        mid=(lo+hi)/2
        smaller=size(mid)<target
        lo=np.where(smaller,mid,lo);hi=np.where(smaller,hi,mid)
    a=(lo+hi)/2;a=np.where(target==0,0,a)
    dd=move(L,g*a[:,None]);err=abs(dd).sum(1)-target
    feasible &= abs(err)<1e-7
    return dd,feasible,a,err
def geometry(L,dd,oldr,mask):
    new=L+dd;nr=rval(new)
    dist=lambda x:abs(x-net.lam_damped*.5*np.rint(2*x/net.lam_damped))/net.lam_damped
    diff=(dist(new)-dist(L));pr=prod(oldr);pn=prod(nr);pd=pn-pr
    good=pr>0;bad=pr<0
    return {'n_networks':int(mask.sum()),'mean_abs_move':float(abs(dd[mask]).mean()) if mask.any() else None,
            'delta_distance_lambda':float(diff[mask].mean()) if mask.any() else None,
            'delta_abs_r':float((abs(nr)-abs(oldr))[mask].mean()) if mask.any() else None,
            'delta_Q_good':float(pd[mask&np.ones(len(L),bool)][good[mask]].mean()) if good[mask].any() else None,
            'delta_Q_bad':float(pd[mask][bad[mask]].mean()) if bad[mask].any() else None,
            'repairs':int((bad[mask]&(pn[mask]>0)).sum()),'breaks':int((good[mask]&(pn[mask]<0)).sum())}
def diag(F,A,B,mask,conflict):
    f=F[mask];a=A[mask];b=B[mask];active=(abs(f)>1e-12)|(abs(a)>1e-12)
    both=(abs(f)>1e-12)&(abs(a)>1e-12)
    reverse=both&(f*a<0)
    ratio=abs(b).sum()/max(abs(f).sum(),1e-30)
    return {'links':int(mask.sum()),'nonzero_either':int(active.sum()),'nonzero_both':int(both.sum()),
            'sum_abs_F':float(abs(f).sum()),'sum_abs_A':float(abs(a).sum()),'sum_abs_B':float(abs(b).sum()),'B_l1_over_F_l1':float(ratio),
            'F_A_cos':float(np.dot(f,a)/(np.linalg.norm(f)*np.linalg.norm(a))) if np.linalg.norm(f)*np.linalg.norm(a)>1e-30 else None,
            'reversals':int(reverse.sum()),'reversal_fraction_both':frac(reverse[both]),
            'fraction_F_mass_on_reversed':float(abs(f[reverse]).sum()/max(abs(f).sum(),1e-30)),
            'fraction_F_mass_where_A_zero':float(abs(f[(abs(a)<=1e-12)&(abs(f)>1e-12)]).sum()/max(abs(f).sum(),1e-30)),
            'conflict_links':int(conflict[mask].sum()),'reverse_without_conflict':int((reverse&~conflict[mask]).sum())}
def main():
    out=[]; detail={};err_native=0;err_sum=0;err_single=0;err_inactive=0
    for r0,step in [('common',0)]+[(r,s) for r in rules for s in (49,99,199)]:
        arr=[]
        for seed in seeds:
            z=np.load(G11/'runs'/f'{seed}_{"L" if r0=="common" else r0}.npz')
            a={k:z[f'pre_{step}_{k}'] for k in ('L','alone','taught','active','g','d')}
            if r0=='common':
                for r in rules:
                    q=np.load(G11/'runs'/f'{seed}_{r}.npz')
                    for k in ('L','alone','taught','active'):assert np.array_equal(a[k],q[f'pre_0_{k}'])
            arr.append(a)
        v={k:np.concatenate([a[k] for a in arr]) for k in arr[0]}
        L=v['L'];active=v['active'];c=compute_g6_components(net,v['alone'],v['taught'],L)
        F,A,B,Aall,Ball,w=decompose(c,active);n=active.sum(1);r=c['r'][:,0,:]
        Lg=c['G6-L'];H=Lg/(1-r*r);C=cal['alpha']*Lg
        native={'L':Lg,'F':F,'H':H,'C':C}['L' if r0=='common' else r0]
        err_native=max(err_native,float(abs(native-v['g']).max()),float(abs(move(L,native)-v['d']).max()))
        err_sum=max(err_sum,float(abs(F-A-B).max()),float(abs(F-c['G6-F']).max()))
        if np.any(n==1):err_single=max(err_single,float(abs(B[n==1]).max()))
        if np.any(n==0):err_inactive=max(err_inactive,float(abs(F[n==0]).max()),float(abs(A[n==0]).max()),float(abs(B[n==0]).max()))
        assert err_native<1e-10 and err_sum<1e-10 and err_inactive<1e-12 and err_single<1e-10
        # sign conflict exactly for nontrivial differences; tolerance for noise
        delta=c['delta'];conflict=(delta>1e-10).any(1)&(delta<-1e-10).any(1)
        mask=np.ones_like(F,bool)
        row={'trajectory':r0,'step':step,'n_counts':np.bincount(n,minlength=5).tolist(),
             'active_decomp':diag(F,A,B,mask,conflict),'full_decomp':diag(F,Aall,Ball,mask,conflict),
             'by_n':{str(j):diag(F,A,B,np.broadcast_to((n==j)[:,None],F.shape),conflict) for j in range(5)},
             'by_seed':{str(seed):diag(F,A,B,np.broadcast_to((np.arange(len(L))//24==i)[:,None],F.shape),conflict) for i,seed in enumerate(seeds)},
             'by_conflict':diag(F,A,B,conflict,conflict)}
        dd={k:move(L,g) for k,g in [('L',Lg),('H',H),('A',A),('Aall',Aall),('F',F)]}
        targ=abs(dd['F']).sum(1)
        da,fa,sa,ea=match_budget(L,A,targ)
        dh,fh,sh,eh=match_budget(L,H,targ)
        ok=fa&fh
        row['matching']={'A_feasible':int(fa.sum()),'H_feasible':int(fh.sum()),'both_feasible':int(ok.sum()),'A_scale_nonzero_target':qtile(sa[fa&(targ>0)]),'H_scale_nonzero_target':qtile(sh[fh&(targ>0)]),'max_budget_error_A':float(abs(ea[fa]).max()),'max_budget_error_H':float(abs(eh[fh]).max())}
        row['native_geom']={k:geometry(L,d,r,np.ones(len(L),bool)) for k,d in dd.items()}
        row['matched_geom']={k:geometry(L,d,r,ok) for k,d in [('A',da),('H',dh),('F',dd['F'])]}
        row['matched_per_seed']={str(seed):{k:geometry(L,d,r,ok&(np.arange(len(L))//24==i)) for k,d in [('A',da),('H',dh),('F',dd['F'])]} for i,seed in enumerate(seeds)}
        row['actual_step_cos_AF']=float(np.vdot(dd['A'],dd['F'])/(np.linalg.norm(dd['A'])*np.linalg.norm(dd['F'])))
        out.append(row)
        name=f'{r0}_{step}'
        for k,a in [('F',F),('A',A),('B',B),('Aall',Aall),('Ball',Ball),('H',H),('L',Lg),('Lpos',L),('n',n),('conflict',conflict),('dF',dd['F']),('dA',dd['A']),('dH',dd['H']),('dA_matched',da),('dH_matched',dh),('matched_mask',ok)]:detail[f'{name}_{k}']=a
        print(name,'active',row['n_counts'],'B/F L1',row['active_decomp']['B_l1_over_F_l1'],'cos',row['active_decomp']['F_A_cos'],'reverse',row['active_decomp']['reversal_fraction_both'],'geom',[(k,v['delta_distance_lambda']) for k,v in row['matched_geom'].items()],flush=True)
    assert before=={str(p):sha(p) for p in files}
    result={'checks':{'max_native_replay_error':err_native,'max_decomposition_error':err_sum,'max_B_one_active':err_single,'max_signal_zero_active':err_inactive},'rows':out,'source_hashes':{str(p.relative_to(G11)) if p.is_relative_to(G11) else 'model/'+str(p.relative_to(REF)):sha(p) for p in files}}
    (ROOT/'results.json').write_text(json.dumps(result,indent=2))
    np.savez_compressed(ROOT/'components.npz',**detail)
if __name__=='__main__':main()
