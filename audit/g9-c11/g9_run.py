"""G9 frozen control policies; unchanged G8 model and native integration."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import argparse, pathlib, hashlib, json, time, platform, itertools
import numpy as np
from scipy.stats import binomtest, t as student
from concurrent.futures import ProcessPoolExecutor,as_completed
from g8_run import net_setup, geom, sha
from isonet.network import EXAMPLES,TASKS,right
from isonet.train import init_lengths
from g6_reference import compute_g6_components
ROOT=pathlib.Path(__file__).resolve().parent
SEEDS=(91009,91019,91033,91079,91081,91097,91099,91121,91127,91129)
RULES=('LL','LM','LS','LT','LF','LR','LSH','LI','T1','FF')
MATCHED=('LM','LS','LT','LR','LSH','LI')
B=24;STEPS=500;ANS=TASKS['XOR'];CHECK=(0,49,99,199,499)
EPS=1e-10
def matched_step(L,dL,dF,g):
    sign=np.sign(dL);ref=sign*abs(dF)
    goal=abs(np.clip(L+ref,14,178)-L).sum(1)
    A=10*abs(g);eligible=(sign!=0)&(A>0)
    cap=np.where(eligible,np.minimum(1.5,np.where(sign>0,178-L,L-14)),0.)
    A=np.where(eligible,A,0.)
    def sizes(k):return np.minimum(cap,1.5*np.tanh(k[:,None]*A))
    hi=np.full(len(L),1.e6);lo=np.zeros(len(L));capacity=sizes(hi).sum(1)
    infeasible=capacity<goal
    # 64 bisections across [0,1e6], adequate resolution and double precision.
    for _ in range(64):
        k=(hi+lo)*.5; low=sizes(k).sum(1)<goal
        lo=np.where(low,k,lo);hi=np.where(low,hi,k)
    k=np.where(goal==0,0.,np.where(infeasible,1.e6,(hi+lo)*.5))
    step=sign*sizes(k)
    actual=abs(np.clip(L+step,14,178)-L).sum(1)
    err=abs(actual-goal);tol=np.maximum(EPS,goal*1.e-9)
    assert np.all(err<=tol+np.maximum(goal-capacity,0)), (err.max(),goal.max())
    assert np.all(step[~eligible]==0)
    return step,k,goal,actual,np.maximum(goal-actual,0.),capacity,infeasible,eligible
def shuffled_weights(Dt,active,prng):
    # Independent RNG consumed uniformly per iteration; preserve active multiset for each link.
    init=1/Dt; w=init.copy()
    keys=prng.random(Dt.shape)
    for i in range(len(w)):
        ix=np.flatnonzero(active[i])
        if len(ix)>1:
            w[i,ix,:]=np.take_along_axis(init[i,ix,:],np.argsort(keys[i,ix,:],axis=0),axis=0)
    return w
def policy(rule,L,c,active,prng):
    gL,gF=c['G6-L'],c['G6-F']; dL=1.5*np.tanh(10*gL);dF=1.5*np.tanh(10*gF)
    ds,dt,dlt,dr=c['D'],c['D_ta'],c['delta'],c['dr'][:,0,:]
    w=None
    if rule in ('LL','LM'):g=gL
    elif rule in ('LF','FF'):g=gF
    else:
        if rule=='LS':w=1/ds
        elif rule in ('LT','T1'):w=1/dt
        elif rule=='LR':w=dt
        elif rule=='LSH':w=shuffled_weights(dt,active,prng)
        elif rule=='LI':w=(dt<ds).astype(float)
        else:raise ValueError(rule)
        g=-dr*(dlt*w).mean(1)
    ref=np.sign(dL)*abs(dF)
    goal=abs(np.clip(L+ref,14,178)-L).sum(1)
    if rule in MATCHED:
        step,k,goal,actual,deficit,capacity,infeasible,eligible=matched_step(L,dL,dF,g)
    else:
        step=dL.copy() if rule=='LL' else ref if rule=='LF' else dF.copy() if rule=='FF' else 1.5*np.tanh(10*g)
        actual=abs(np.clip(L+step,14,178)-L).sum(1);k=np.ones(len(L));deficit=np.zeros(len(L));capacity=np.zeros(len(L))
        infeasible=np.zeros(len(L),bool);eligible=(np.sign(dL)!=0)&(abs(g)>0)
    if rule=='LF':assert np.array_equal(actual,goal)
    return dict(step=step,k=k,goal=goal,actual=actual,deficit=deficit,capacity=capacity,infeasible=infeasible,
                eligible=eligible,g=g,gL=gL,gF=gF,dL=dL,dF=dF,w=w)
def selfcheck():
    # Synthetic exact mask/clip/deficit controls, including nonzero dF with zero dL.
    L=np.array([[177.7,50,50,14,14.2],[50,50,50,50,50],[50,50,50,50,50]],float)
    dL=np.array([[.2,0,.5,-.2,-.1],[.1,.1,.1,.1,.1],[.1,0,.1,0,.1]])
    dF=np.array([[1,1,1,1,1],[.4,.4,.4,.4,.4],[.5,.5,.5,.5,.5]])
    g=np.array([[.1,.1,.1,.1,.1],[.1,0,0,0,0],[0,0,0,0,0]])
    step,k,goal,actual,deficit,cap,inf,eligible=matched_step(L,dL,dF,g)
    assert abs(goal[0]-1.5)<1e-12 and abs(actual[0]-1.5)<1e-10
    assert inf[1] and abs(actual[1]-1.5)<1e-12 and abs(deficit[1]-.5)<1e-12
    assert inf[2] and actual[2]==0 and abs(deficit[2]-1.5)<1e-12
    rng=np.random.default_rng(34);Dt=rng.uniform(.1,2,(3,4,5));mask=np.array([[1,0,1,1],[0,1,0,0],[0,0,0,0]],bool)
    w=shuffled_weights(Dt,mask,rng)
    for i in range(3):
        assert np.array_equal(np.sort(w[i,mask[i]],axis=0),np.sort((1/Dt)[i,mask[i]],axis=0))
        assert np.array_equal(w[i,~mask[i]],(1/Dt)[i,~mask[i]])
    out={'synthetic_goals':goal.tolist(),'actual':actual.tolist(),'deficits':deficit.tolist(),'active_multisets_exact':True}
    (ROOT/'G9_precheck.json').write_text(json.dumps(out,indent=2));print('precheck',json.dumps(out),flush=True)
def run(seed,rule,reference=False):
    begin=time.perf_counter();net,cuts,ex=net_setup()
    rng=np.random.default_rng(seed);prng=np.random.default_rng(np.random.SeedSequence([seed,932147]))
    L0=init_lengths(net,rng,B,lo=36.,hi=74.);L=L0.copy();basin0=np.searchsorted(cuts,L);prev=basin0.copy();cross=np.zeros_like(prev)
    snaps={'L0':L0,'cuts':cuts,'extrema':ex};rnghash=hashlib.sha256();inter=0;off_max=0.;off_signal=0.;native_err=0.
    sat=0;bound=0;sign_err=0;zero_exception=0;total_inward=0;total_moved=0;curve=[]
    hist=np.empty((STEPS,B,10));# goal, actual, deficit, capacity, K, infeasible, eligible, intervention, inward, moved
    diagnostic_m=(net.links[:,0]<3)&(net.links[:,1]>=3)&(net.links[:,1]<net.n-1)
    for it in range(STEPS):
        mist=.05*rng.normal(size=(B,net.n));M=net.matrix(L,mist);u0=net.start(B,rng,EXAMPLES)
        rnghash.update(mist.tobytes());rnghash.update(u0.tobytes());base=net.settle(M,u0,140.,tol=1e-4)
        active=~right(base[...,-1],ANS,degrees=35.);pv=np.where(active,2.,0.)
        al=net.settle(M,base,55.,tol=0.);ta=net.settle(M,base,55.,ANS,pv,tol=0.)
        if (~active).any():off_max=max(off_max,float(abs(al[~active]-ta[~active]).max()))
        c=compute_g6_components(net,al,ta,L)
        if (~active).any():off_signal=max(off_signal,float(abs(c['delta'][~active]).max()))
        po=policy(rule,L,c,active,prng);step=po['step'];Lnext=np.clip(L+step,14,178)
        assert np.isfinite(step).all() and np.isfinite(Lnext).all() and abs(step).max()<=1.5
        if rule in MATCHED or rule=='LF':
            assert np.all(np.sign(step[step!=0])==np.sign(po['dL'][step!=0]))
            sign_err+=int(((step!=0)&(np.sign(step)!=np.sign(po['dL']))).sum())
        zero_exception+=int(((po['dL']==0)&(po['dF']!=0)).sum())
        if it in CHECK:
            _,da=net.energy_and_grad(al,L);_,dt=net.energy_and_grad(ta,L)
            native_err=max(native_err,float(abs(po['gF']+(dt-da).mean(1)).max()));assert native_err<1.e-10
            if rule=='LSH':
                for i in range(B):
                    assert np.array_equal(np.sort(po['w'][i,active[i]],axis=0),np.sort((1/c['D_ta'])[i,active[i]],axis=0))
                    assert np.array_equal(po['w'][i,~active[i]],(1/c['D_ta'])[i,~active[i]])
            vals=dict(L=L,base=base,alone=al,taught=ta,active=active,gL=po['gL'],gF=po['gF'],dL=po['dL'],dF=po['dF'],step=step,
                g_w=po['g'],K=po['k'],budget=po['goal'],realized=po['actual'],deficit=po['deficit'],infeasible=po['infeasible'])
            if rule=='LSH':vals['weights']=po['w']
            for name,a in vals.items():snaps[f'pre_update_{it}_{name}']=a.copy()
        sat+=int((abs(step)>=1.425).sum());bound+=int(((L+step<=14)|(L+step>=178)).sum());inter+=int(active.sum())
        # True r=0 basins; last accessible basin's harmonic m=10 lies beyond upper length bound.
        harmonics=net.lam_damped*.5*(prev+1)
        move=abs(Lnext-L)>0; inward=move&(abs(Lnext-harmonics)<abs(L-harmonics))
        total_inward+=int(inward.sum());total_moved+=int(move.sum())
        hist[it]=np.stack([po['goal'],po['actual'],po['deficit'],po['capacity'],po['k'],po['infeasible'],po['eligible'].sum(1),active.sum(1),inward.sum(1),move.sum(1)],axis=1)
        now=np.searchsorted(cuts,Lnext);cross+=now!=prev;prev=now;L=Lnext
        if it==0 or (it+1)%25==0:
            within_m2=(prev==1)&diagnostic_m[None,:]
            m2err=abs(L-net.lam_damped)/net.lam
            curve.append(dict(updates=it+1,**geom(net,L,ex),teacher_fraction=float(active.mean()),mean_abs_realized=float(po["actual"].sum()/(B*net.K)),
              m2_count=int(within_m2.sum()),m2_median_d=float(np.median(m2err[within_m2])) if within_m2.any() else None))
    assert off_max==0 and off_signal==0
    M=net.matrix(L);evrng=np.random.default_rng(99);hits=[];angles=[];outs=[]
    for _ in range(16):
        z=net.settle(M,net.start(B,evrng,EXAMPLES),240.,tol=0.)[...,-1];outs.append(z)
        hits.append(right(z,ANS,degrees=45.));angles.append(abs(np.rad2deg(np.angle(z*ANS[None,:]))))
    hits=np.concatenate(hits,axis=1);angles=np.concatenate(angles,axis=1);outputs=np.concatenate(outs,axis=1)
    scores=hits.sum(1);perfect=scores==64; m2=(prev==1)&diagnostic_m[None,:];md=abs(L-net.lam_damped)/net.lam
    per_med=[float(np.median(md[i,m2[i]])) if m2[i].any() else None for i in range(B)]
    snaps.update(L_final=L,hits=hits,angles=angles,outputs=outputs,crossings=cross,motion_history=hist)
    dirname=ROOT/('reference_replay' if reference else 'runs');dirname.mkdir(exist_ok=True)
    np.savez_compressed(dirname/f'{seed}_{rule}.npz',**snaps)
    h=hist;go=h[...,0];ac=h[...,1];defi=h[...,2];eligible=h[...,6]
    fail=(defi>np.maximum(EPS,go*1e-9)) if rule in MATCHED else np.zeros(go.shape,bool)
    rec=dict(seed=seed,rule=rule,perfect=int(perfect.sum()),mean_accuracy=float(hits.mean()),sign_accuracy=float((angles<90).mean()),
       scores_hits=scores.tolist(),max_angle_deg=angles.max(1).tolist(),L0_sha=sha(L0),training_rng_sha=rnghash.hexdigest(),geometry=geom(net,L,ex),
       changed_basins=int((prev!=basin0).sum()),total_crossings=int(cross.sum()),teacher_frac=inter/(STEPS*B*4),saturated_fraction=sat/(STEPS*B*net.K),bound_hits=bound,
       max_off_difference=off_max,max_off_delta=off_signal,native_F_err=native_err,curve=curve,elapsed_s=time.perf_counter()-begin,
       m2_medians=per_med,m2_counts=m2.sum(1).tolist(),m2_pooled_median=float(np.median(md[m2])) if m2.any() else None,
       inward_fraction=total_inward/max(total_moved,1),inward_count=total_inward,moved_count=total_moved,
       mean_abs_realized=float(ac.sum()/(STEPS*B*net.K)),mean_abs_LF_reference=float(go.sum()/(STEPS*B*net.K)),
       total_goal=float(go.sum()),total_realized=float(ac.sum()),total_deficit=float(defi.sum()),
       infeasible_count=int(h[...,5].sum()),nontrivial_deficit_count=int(fail.sum()),max_rel_deficit=float(np.max(defi/np.maximum(go,EPS))) if rule in MATCHED else 0.,
       max_abs_equalization_error=float(abs(go-ac)[~fail].max()) if rule in MATCHED and (~fail).any() else None,
       sign_exceptions=sign_err,zero_sign_nonzero_F=zero_exception,
       median_gain=float(np.median(h[...,4])),p99_gain=float(np.quantile(h[...,4],.99)),no_active_fraction=float((h[...,7]==0).mean()),
       multiple_active_fraction=float((h[...,7]>=2).mean()),mean_eligible=float(eligible.mean()))
    (dirname/f'{seed}_{rule}.json').write_text(json.dumps(rec,indent=2))
    return rec
def reference_check():
    selfcheck();(ROOT/'reference_replay').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        checks={}
        for f in as_completed([pool.submit(run,73129,r,True) for r in ('LL','LF')]):
            a=f.result();name=f"73129_{a['rule']}";old=ROOT/'reference'/f'{name}.npz';new=ROOT/'reference_replay'/f'{name}.npz'
            with np.load(old) as x,np.load(new) as y:
                compare={k:np.array_equal(x[k],y[k]) for k in ('L0','L_final','hits','angles')}
                diff=float(abs(x['L_final']-y['L_final']).max())
                checks[a['rule']]=dict(compare=compare,max_length_difference=diff,perfect=a['perfect'])
            assert compare['L_final'] and compare['hits'] and compare['L0'],checks
            print('REPLAY',a['rule'],checks[a['rule']],flush=True)
    (ROOT/'G9_reference_check.json').write_text(json.dumps(checks,indent=2))
def holm(paired,names,key,out):
    prev=0
    for i,k in enumerate(sorted(names,key=lambda k:paired[k][key])):
        prev=min(1.,max(prev,(len(names)-i)*paired[k][key]));paired[k][out]=prev
def aggregate():
    rows=[json.loads((ROOT/'runs'/f'{s}_{r}.json').read_text()) for s in SEEDS for r in RULES]
    for s in SEEDS:
        a=[r for r in rows if r['seed']==s]
        assert len({x['L0_sha'] for x in a})==len({x['training_rng_sha'] for x in a})==1
        with np.load(ROOT/'runs'/f'{s}_LL.npz') as old:
            for rule in RULES:
                with np.load(ROOT/'runs'/f'{s}_{rule}.npz') as new:
                    for key in ('L0','pre_update_0_base','pre_update_0_alone','pre_update_0_taught','pre_update_0_gL','pre_update_0_gF'):
                        assert np.array_equal(old[key],new[key]),(s,rule,key)
    summary={}
    for r in RULES:
        a=[x for x in rows if x['rule']==r]
        summary[r]=dict(perfect=sum(x['perfect'] for x in a),n=10*B,by_seed=[x['perfect'] for x in a],
             accuracy=float(np.mean([x['mean_accuracy'] for x in a])),sign_accuracy=float(np.mean([x['sign_accuracy'] for x in a])),
             damped_d=float(np.mean([x['geometry']['damped_d'] for x in a])),within_001=float(np.mean([x['geometry']['within_001'] for x in a])),
             m2_pooled_seed_medians=[x['m2_pooled_median'] for x in a],inward_fraction=sum(x['inward_count'] for x in a)/max(1,sum(x['moved_count'] for x in a)),
             crossings=sum(x['total_crossings'] for x in a),changed_basins=sum(x['changed_basins'] for x in a),
             teacher_fraction=float(np.mean([x['teacher_frac'] for x in a])),mean_abs_realized=float(np.mean([x['mean_abs_realized'] for x in a])),
             mean_abs_LF_reference=float(np.mean([x['mean_abs_LF_reference'] for x in a])),total_deficit=sum(x['total_deficit'] for x in a),
             total_goal=sum(x['total_goal'] for x in a),total_realized=sum(x['total_realized'] for x in a),
             nontrivial_deficit_count=sum(x['nontrivial_deficit_count'] for x in a),infeasible_count=sum(x['infeasible_count'] for x in a),
             bound_hits=sum(x['bound_hits'] for x in a),median_gain=float(np.median([x['median_gain'] for x in a])),
             saturation=float(np.mean([x['saturated_fraction'] for x in a])))
    by={(x['seed'],x['rule']):np.array(x['scores_hits'])==64 for x in rows}
    means={r:np.array([by[s,r].mean() for s in SEEDS]) for r in RULES}
    rng=np.random.default_rng(920401);boot=rng.integers(0,10,(100000,10));signs=np.array(list(itertools.product((-1,1),repeat=10)))
    def ci(d):
        m=d.mean();sem=d.std(ddof=1)/np.sqrt(10);dt=student.ppf(.975,9)*sem
        return [float(m-dt),float(m+dt)],np.quantile(d[boot].mean(1),[.025,.975]).tolist()
    prim=[('LT','LM'),('LF','LS'),('LS','LM'),('LF','LT')]
    sec=[('LT','LSH'),('LR','LM'),('LM','LL'),('T1','LL'),('FF','T1')]
    extra=[('LT','LF'),('T1','FF'),('LM','LF'),('LI','LT')]
    paired={}
    for a,b in prim+sec+extra:
        x=np.array([by[s,a] for s in SEEDS]);y=np.array([by[s,b] for s in SEEDS])
        n=int((x&~y).sum());m=int((~x&y).sum());diff=means[a]-means[b];tc,bc=ci(diff)
        pseed=float((abs((signs*diff).mean(1))>=abs(diff.mean())-1e-15).mean())
        paired[f'{a}-{b}']=dict(first_only=n,second_only=m,both=int((x&y).sum()),neither=int((~x&~y).sum()),difference=float(diff.mean()),
             seed_differences=diff.tolist(),p_exact_mcnemar=float(binomtest(n,n+m,.5).pvalue) if n+m else 1.,p_seed_signflip=pseed,
             seed_t95=tc,seed_boot95=bc,noninferior_minus10=bool(tc[0]>-.1 and bc[0]>-.1))
    for family in (prim,sec):
        names=[a+'-'+b for a,b in family];holm(paired,names,'p_exact_mcnemar','p_mcnemar_holm');holm(paired,names,'p_seed_signflip','p_seed_holm')
    vs=dict(taught_main=.5*((means['LT']-means['LM'])+(means['LF']-means['LS'])),
       free_main=.5*((means['LS']-means['LM'])+(means['LF']-means['LT'])),
       interaction=means['LF']-means['LS']-means['LT']+means['LM'])
    factorial={k:dict(by_seed=v.tolist(),mean=float(v.mean()),seed_t95=ci(v)[0],seed_boot95=ci(v)[1]) for k,v in vs.items()}
    out=dict(seeds=SEEDS,rules=RULES,B=B,steps=STEPS,python=platform.python_version(),numpy=np.__version__,summary=summary,paired=paired,factorial=factorial,rows=rows)
    (ROOT/'G9_results.json').write_text(json.dumps(out,indent=2));print('AGGREGATED',json.dumps(summary),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--phase',choices=('check','reference','all','aggregate'),default='all');ap.add_argument('--workers',type=int,default=8);arg=ap.parse_args()
    if arg.phase=='check':selfcheck()
    elif arg.phase=='reference':reference_check()
    elif arg.phase=='aggregate':aggregate()
    else:
        assert (ROOT/'G9_reference_check.json').exists()
        jobs=[(s,r) for s in SEEDS for r in RULES]
        # Resume completed, validated individual cases only; no stopping based on results.
        for s,r in jobs:
            jj=ROOT/'runs'/f'{s}_{r}.json';zz=ROOT/'runs'/f'{s}_{r}.npz'
            if jj.exists():assert zz.exists()
        jobs=[(s,r) for s,r in jobs if not (ROOT/'runs'/f'{s}_{r}.json').exists()]
        with ProcessPoolExecutor(max_workers=arg.workers) as pool:
            for f in as_completed([pool.submit(run,s,r) for s,r in jobs]):
                a=f.result();print('DONE',a['seed'],a['rule'],a['perfect'],f"acc={a['mean_accuracy']:.5f} d={a['geometry']['damped_d']:.6f} movement={a['mean_abs_realized']:.6f} deficit={a['nontrivial_deficit_count']} time={a['elapsed_s']:.1f}s",flush=True)
        aggregate()
