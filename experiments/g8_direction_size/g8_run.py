"""Standalone, paired direction/magnitude exchange G8. Original isonet is a byte-for-byte copy."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np, json, time, hashlib, pathlib, argparse, platform, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from g6_reference import ContinuumIsoNet, compute_g6_components
from isonet.network import EXAMPLES, TASKS, right
from isonet.params import Params
from isonet.train import init_lengths
from scipy.stats import binomtest
ROOT=pathlib.Path(__file__).resolve().parent
SEEDS=(73129,73139,73141,73156,73167)
RULES=('LL','LF','FL','FF')
B=24; STEPS=500; CHECK=(0,50,100,200,500)
def sha(a): return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def net_setup():
    net=ContinuumIsoNet(hidden=16,p=Params(omega=3.,thickness=.020,motor=.5))
    x=net.L_grid; P=net.P_grid; R=net.R_grid.real; DP=net.dP_grid; DR=net.dR_grid.real
    assert np.all(P>abs(R))
    ids=np.where(R[1:]*R[:-1]<0)[0]
    cuts=x[ids]-R[ids]*(x[ids+1]-x[ids])/(R[ids+1]-R[ids]); cuts=cuts[(cuts>=14)&(cuts<=178)]
    ex=[]
    for i in range(len(x)-1):
        if x[i+1]<14 or x[i]>178: continue
        dp,dr,dpd,drd=P[i+1]-P[i],R[i+1]-R[i],DP[i+1]-DP[i],DR[i+1]-DR[i]
        for t in np.roots([drd*dp-dr*dpd,DR[i]*dp+drd*P[i]-R[i]*dpd-dr*DP[i],DR[i]*P[i]-R[i]*DP[i]]):
            if abs(t.imag)<1e-12 and 0<=t.real<1 and 14<=x[i]+t.real*(x[i+1]-x[i])<=178:
                ex.append(x[i]+t.real*(x[i+1]-x[i]))
    ex=np.array(sorted(ex))
    assert len(cuts)==len(ex)==9
    return net,cuts,ex
def geom(net,L,ex):
    h=np.abs(L[...,None]-ex).min(-1)/net.lam
    d=np.abs(L-net.lam_damped*.5*np.rint(2*L/net.lam_damped))/net.lam
    return {'damped_d':float(d.mean()),'table_d':float(h.mean()),'within_001':float((d<.01).mean())}
def run(seed,rule):
    begin=time.perf_counter()
    net,cuts,ex=net_setup()
    rng=np.random.default_rng(seed); L0=init_lengths(net,rng,B,lo=36.,hi=74.); L=L0.copy()
    ans=TASKS['XOR']; basin0=np.searchsorted(cuts,L); prev=basin0.copy()
    cross=np.zeros_like(prev); sum_inter=0; off_max=0.; off_signal=0.; native_err=0.; sat=0; hit=0
    n_link_updates=0; dsumL=0.; dsumF=0.; dsum_proposed=0.; dsum_realized=0.; disagree=0; both_nz=0; zero_exception=0; clipped=0; mag_err=0.; sign_err=0; diag_steps=[]
    metrics=[]; snapshots={'L0':L0,'cuts':cuts,'extrema':ex}
    # RNG digest checks pairing of training randomness, without retaining long arrays.
    rng_hash=hashlib.sha256()
    for it in range(STEPS):
        mist=.05*rng.normal(size=(B,net.n)); M=net.matrix(L,mist)
        u0=net.start(B,rng,EXAMPLES)
        rng_hash.update(mist.tobytes());rng_hash.update(u0.tobytes())
        base=net.settle(M,u0,140.,tol=1e-4)
        active=~right(base[...,-1],ans,degrees=35.)
        pv=np.where(active,2.,0.)
        al=net.settle(M,base,55.,tol=0.)
        ta=net.settle(M,base,55.,ans,pv,tol=0.)
        if (~active).any(): off_max=max(off_max,float(np.max(np.abs(ta[~active]-al[~active]))))
        c=compute_g6_components(net,al,ta,L)
        gL=c['G6-L']; gF=c['G6-F']
        dL=1.5*np.tanh(10*gL); dF=1.5*np.tanh(10*gF)
        ddir=dL if rule[0]=='L' else dF
        dmag=dL if rule[1]=='L' else dF
        step=ddir.copy() if rule[0]==rule[1] else np.sign(ddir)*np.abs(dmag)
        n_link_updates+=step.size
        nz=(dL!=0)&(dF!=0); both_nz+=int(nz.sum())
        disagree+=int((nz&(np.sign(dL)!=np.sign(dF))).sum())
        zero_exception+=int(((ddir==0)&(dmag!=0)).sum())
        mag_err=max(mag_err,float(np.max(np.abs(abs(step)-np.where(ddir!=0,abs(dmag),0.)))))
        sign_err+=int(((dmag!=0)&(np.sign(step)!=np.sign(ddir))).sum())
        dsumL+=float(abs(dL).sum()); dsumF+=float(abs(dF).sum()); dsum_proposed+=float(abs(step).sum())
        if (~active).any():
            off_signal=max(off_signal,float(np.max(np.abs(c['delta'][~active]))))
        if it in (0,49,99,199,499):
            _,da=net.energy_and_grad(al,L); _,dt=net.energy_and_grad(ta,L)
            native_err=max(native_err,float(np.max(abs(gF+(dt-da).mean(1)))))
            assert native_err<1e-10
            label=it
            for name,a in [('L',L),('base',base),('alone',al),('taught',ta),('active',active),('gL',gL),('gF',gF),('dL',dL),('dF',dF),('step',step)]:
                snapshots[f'pre_update_{label}_{name}']=a.copy()
            diag_steps.append({'pre_update':it,'sign_disagree_both_nz':int((nz&(np.sign(dL)!=np.sign(dF))).sum()),'both_nz':int(nz.sum()),'mean_abs_dL':float(abs(dL).mean()),'mean_abs_dF':float(abs(dF).mean())})
        sum_inter+=int(active.sum())
        sat+=int((abs(step)>=1.425).sum())
        L_un=L+step; hit+=int(((L_un<=14)|(L_un>=178)).sum())
        Lnext=np.clip(L_un,14,178)
        clipped+=int(((L_un<14)|(L_un>178)).sum()); dsum_realized+=float(abs(Lnext-L).sum())
        L=Lnext
        assert np.isfinite(L).all() and np.isfinite(step).all() and np.max(np.abs(step))<=1.5
        assert mag_err==0 and sign_err==0
        now=np.searchsorted(cuts,L); cross+=(now!=prev); prev=now
        if it==0 or (it+1)%25==0:
            metrics.append({'updates':it+1,**geom(net,L,ex),'train_acc_pre_update':float(right(base[...,-1],ans).mean()),'teacher_fraction':float(active.mean())})
    # Exact evaluation using inherited same RNG and same integration as score().
    evrng=np.random.default_rng(99); M=net.matrix(L)
    hits=[]; angles=[]
    for _ in range(16):
        z=net.settle(M,net.start(B,evrng,EXAMPLES),240.,tol=0.)[...,-1]
        hits.append(right(z,ans,degrees=45.))
        angles.append(abs(np.rad2deg(np.angle(z*ans[None,:]))))
    hits=np.concatenate(hits,axis=1); angles=np.concatenate(angles,axis=1)
    scores=hits.sum(1); perfect=scores==64
    snapshots.update(L_final=L,hits=hits,angles=angles,crossings=cross)
    np.savez_compressed(ROOT/'runs'/f'{seed}_{rule}.npz',**snapshots)
    rec={'seed':seed,'rule':rule,'perfect':int(perfect.sum()),'mean_accuracy':float(scores.mean()/64),
         'scores_hits':scores.tolist(),'L0_sha':sha(L0),'training_rng_sha':rng_hash.hexdigest(),
         'geometry':geom(net,L,ex),'changed_basins':int((prev!=basin0).sum()),'total_crossings':int(cross.sum()),
         'per_network_changed_basins':(prev!=basin0).sum(1).tolist(),'max_angle_deg':angles.max(1).tolist(),
         'per_net_damped_d':(abs(L-net.lam_damped*.5*np.rint(2*L/net.lam_damped))/net.lam).mean(1).tolist(),
         'teacher_frac':sum_inter/(STEPS*B*4),'max_off_difference':off_max,'max_off_delta':off_signal,
         'native_F_err':native_err,'step_diagnostics':{'count':n_link_updates,'both_nonzero':both_nz,'disagree_both_nonzero':disagree,'zero_sign_nonzero_magnitude':zero_exception,'mean_abs_dL':dsumL/n_link_updates,'mean_abs_dF':dsumF/n_link_updates,'mean_abs_proposed':dsum_proposed/n_link_updates,'mean_abs_realized':dsum_realized/n_link_updates,'actual_clipped':clipped,'max_hybrid_magnitude_error':mag_err,'hybrid_sign_errors':sign_err,'snapshots':diag_steps},'saturated_fraction':sat/(STEPS*B*net.K),
         'bound_hits':hit,'curve':metrics,'elapsed_s':time.perf_counter()-begin}
    assert off_max==0 and off_signal==0
    (ROOT/'runs'/f'{seed}_{rule}.json').write_text(json.dumps(rec,indent=2))
    return rec
def aggregate():
    rows=[json.loads((ROOT/'runs'/f'{s}_{r}.json').read_text()) for s in SEEDS for r in RULES]
    for seed in SEEDS:
        part=[x for x in rows if x['seed']==seed]
        assert len({x['L0_sha'] for x in part})==len({x['training_rng_sha'] for x in part})==1
    summary={}
    for r in RULES:
        a=[x for x in rows if x['rule']==r]
        summary[r]={'perfect':sum(x['perfect'] for x in a),'n':120,'by_seed':[x['perfect'] for x in a],
                    'accuracy':float(np.mean([x['mean_accuracy'] for x in a])),
                    'damped_d':float(np.mean([x['geometry']['damped_d'] for x in a])),
                    'table_d':float(np.mean([x['geometry']['table_d'] for x in a])),
                    'within_001':float(np.mean([x['geometry']['within_001'] for x in a])),
                    'changed_basins':sum(x['changed_basins'] for x in a),'total_crossings':sum(x['total_crossings'] for x in a),
                    'teacher_frac':float(np.mean([x['teacher_frac'] for x in a])),
                    'saturated_fraction':float(np.mean([x['saturated_fraction'] for x in a]))}
    by={(x['seed'],x['rule']):np.array(x['scores_hits'])==64 for x in rows}
    paired={}; boot_rng=np.random.default_rng(814)
    boot=boot_rng.integers(0,len(SEEDS),size=(20000,len(SEEDS)))
    contrasts=[('FL','LL'),('FF','LF'),('LF','LL'),('FF','FL'),('FF','LL'),('LF','FL')]
    for first,second in contrasts:
        a=np.array([by[s,first] for s in SEEDS]); b=np.array([by[s,second] for s in SEEDS])
        only_a=int((a&~b).sum()); only_b=int((~a&b).sum()); dif=(a.astype(int)-b).mean(axis=1)
        paired[first+'-'+second]={'first_only':only_a,'second_only':only_b,'both':int((a&b).sum()),'neither':int((~a&~b).sum()),
          'p_exact':binomtest(only_a,only_a+only_b,.5).pvalue if only_a+only_b else 1.,
          'risk_difference':float(dif.mean()),'seed_differences':dif.tolist(),
          'descriptive_seed_bootstrap_95':np.quantile(dif[boot].mean(1),[.025,.975]).tolist()}
    prim=[a+'-'+b for a,b in contrasts[:4]]; prev=0
    for i,k in enumerate(sorted(prim,key=lambda k:paired[k]['p_exact'])):
        prev=min(1,max(prev,(4-i)*paired[k]['p_exact']));paired[k]['p_holm']=prev
    means={r:np.array([by[s,r].mean() for s in SEEDS]) for r in RULES}
    fact={'direction_main':.5*((means['FL']-means['LL'])+(means['FF']-means['LF'])),
          'size_main':.5*((means['LF']-means['LL'])+(means['FF']-means['FL'])),
          'interaction':means['FF']-means['LF']-means['FL']+means['LL']}
    factorial={k:{'by_seed':v.tolist(),'mean':float(v.mean()),'descriptive_seed_bootstrap_95':np.quantile(v[boot].mean(1),[.025,.975]).tolist()} for k,v in fact.items()}
    payload={'seeds':SEEDS,'rules':RULES,'steps':STEPS,'B':B,'python':platform.python_version(),'numpy':np.__version__,
             'summary':summary,'paired':paired,'factorial':factorial,'rows':rows}
    (ROOT/'G8_results.json').write_text(json.dumps(payload,indent=2))
    print(json.dumps({'summary':summary,'paired':paired,'factorial':factorial},indent=2),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);args=ap.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(run,s,r):(s,r) for s in SEEDS for r in RULES}
        for f in as_completed(jobs):
            x=f.result();print(f"{x['seed']} {x['rule']} {x['perfect']}/24 acc={x['mean_accuracy']:.5f} d={x['geometry']['damped_d']:.6f} basin={x['changed_basins']} time={x['elapsed_s']:.1f}s",flush=True)
    aggregate()
