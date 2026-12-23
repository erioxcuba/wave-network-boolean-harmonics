"""Reproduce the published multi-seed XOR and observable ablation on continuum strings.
Run from repo root: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m experiments.continuum_controls --workers 5
Original code unchanged. CPU wall times in parallel are not benchmarks.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import time
import numpy as np
from isonet import Params, init_lengths, score
from isonet.network import EXAMPLES, TASKS, right
from experiments.frequency_jump_controls import train_logged
from experiments.observable_ablation import compute_g
from experiments.continuum_comparison import ContinuumIsoNet, stats

SEEDS = (10,20,30,42,99)
B = 24


def checked_result(net, L, rates=None):
    assert np.isfinite(L).all()
    result=stats(net,L,score(net,'XOR',L))
    result['lengths']=L.tolist()
    if rates is not None:
        result['intervention_rate']=float(np.mean(rates))
        result['rate_schedule']=np.asarray(rates).tolist()
    return result


def baseline(seed,steps=500):
    net=ContinuumIsoNet()
    rng=np.random.default_rng(seed)
    L0=init_lengths(net,rng,B)
    L,rates=train_logged(net,'XOR',L0,steps=steps,rng=rng)
    return checked_result(net,L,rates)


def rule_run(omega,L0,rule,steps,seed,mode='XOR',schedule=None):
    """Same RNG order, update and teacher logic as published observable_ablation.run_rule,
    additionally records the actual intervention rate and asserts quiet examples match.
    """
    net=ContinuumIsoNet(p=Params(omega=omega))
    rng=np.random.default_rng(seed)
    L=np.array(L0,float,copy=True)
    rates=[]
    target=TASKS['XOR']
    for it in range(steps):
        M=net.matrix(L,0.05*rng.normal(size=(len(L),net.n)))
        base=net.settle(M,net.start(len(L),rng,EXAMPLES),140.,tol=1e-4)
        if mode=='XOR':
            t=target
            intervene=~right(base[...,-1],t,degrees=35.)
        else:
            t=rng.choice([-1.,1.],size=(len(L),len(EXAMPLES)))
            intervene=rng.random((len(L),len(EXAMPLES))) < schedule[it]
        rates.append(intervene.mean())
        pv=np.where(intervene,2.,0.)
        alone=net.settle(M,base,55.,tol=0.)
        taught=net.settle(M,base,55.,t,pv,tol=0.)
        if it==0:
            # Exact no-teacher counterfactual equality for quiet examples.
            assert np.array_equal(alone[~intervene],taught[~intervene])
        g=compute_g(net,alone,taught,L,rule)
        L=np.clip(L+1.5*np.tanh(g*10.),net.L_min+2.,net.L_max-2.)
    return checked_result(net,L,rates)


def scratch(rule):
    net=ContinuumIsoNet()
    L0=init_lengths(net,np.random.default_rng(42),B)
    return rule_run(3.,L0,rule,500,42)


def post_jump(L):
    return checked_result(ContinuumIsoNet(p=Params(omega=3.75)),np.asarray(L))


def emit(label,r):
    print(label, {k:v for k,v in r.items() if k not in ('lengths','hits','rate_schedule')},flush=True)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=5)
    ap.add_argument('--output',default='continuum_controls_results.json')
    args=ap.parse_args()
    out={'protocol':{'seeds':list(SEEDS),'batch':B,'baseline_steps':500,
         'pretrain_and_jump_steps':450,'omega':3.,'jump_omega':3.75,
         'jump_seed':100,'scratch_rule_seed':42,
         'random_teacher':'shared Group A lnV probability schedule, same random draws for both observables',
         'source':'published final_verification.py and observable_ablation.py'},
         'baseline':{},'scratch':{},'jump':{}}
    def save():
        Path(args.output).write_text(json.dumps(out,indent=2))
    t0=time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs={pool.submit(baseline,s):('baseline',str(s)) for s in SEEDS}
        jobs[pool.submit(baseline,42,450)]=('jump','pre')
        for rule in ('lnV','V'):
            jobs[pool.submit(scratch,rule)]=('scratch',rule)
        # Incremental scheduling: jump A and V can run once pretrain finishes;
        # both randomized runs use A-lnV intervention schedule (as published).
        while jobs:
            fut=next(as_completed(jobs))
            group,key=jobs.pop(fut)
            r=fut.result()
            out[group][key]=r
            emit(f'{group} {key}',r)
            if (group,key)==('jump','pre'):
                L=r['lengths']
                out['jump']['post']=post_jump(L)
                emit('jump post',out['jump']['post'])
                for rule in ('lnV','V'):
                    jobs[pool.submit(rule_run,3.75,L,rule,450,100)]=('jump','A_'+rule)
            if (group,key)==('jump','A_lnV'):
                L=out['jump']['pre']['lengths']
                for rule in ('lnV','V'):
                    jobs[pool.submit(rule_run,3.75,L,rule,450,100,'rand',r['rate_schedule'])]=('jump','B1_'+rule)
            save()
    out['wall_s']=time.perf_counter()-t0
    save()
    print('DONE',out['wall_s'],flush=True)


if __name__=='__main__':
    main()
