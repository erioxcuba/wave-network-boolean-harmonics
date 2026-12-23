"""Complementary controls in continuum, reusing exact schedules and initial lengths
from continuum_controls.py. Run the latter first, then:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m experiments.continuum_mechanism_controls --input continuum_controls_results.json
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from isonet import Params, init_lengths
from isonet.theory import elastic_energy_terms, wavelength
from experiments.continuum_controls import rule_run, scratch
from experiments.continuum_comparison import ContinuumIsoNet, continuum_energy_terms


def extrema_diagnostic(p,L,continuous=True):
    lam=wavelength(p)
    fn=continuum_energy_terms if continuous else elastic_energy_terms
    w=np.asarray(L)/lam
    maxima=[]
    for m in range(1,int(2*w.max()+3)):
        def f(z):
            P,R=fn(p,z*lam)
            return float(((-1)**m * R.real/P)[0])
        res=minimize_scalar(f,bounds=(m/2-.12,m/2+.12),method='bounded',
                            options={'xatol':1e-11})
        maxima.append(res.x)
    d=np.min(abs(w[...,None]-np.array(maxima)),axis=-1)
    return {'mean_distance_r_extrema_lambda':float(d.mean()),
            'median_distance_r_extrema_lambda':float(np.median(d)),
            'mean_distance_nominal_lambda':float(np.mean(abs(w-np.round(2*w)/2))),
            'fraction_within_0_01_real':float(np.mean(d<.01)),
            'extrema_L_over_lambda':maxima}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',required=True)
    ap.add_argument('--output',default='continuum_mechanism_results.json')
    ap.add_argument('--workers',type=int,default=5)
    a=ap.parse_args()
    prev=json.loads(Path(a.input).read_text())
    out={'random_scratch':{},'p_const':{},'extrema':{}}
    for key,r in prev['baseline'].items():
        out['extrema']['baseline_'+key]=extrema_diagnostic(Params(),r['lengths'])
    for key,r in prev['jump'].items():
        out['extrema']['jump_'+key]=extrema_diagnostic(Params(omega=3. if key=='pre' else 3.75),r['lengths'])
    L0=init_lengths(ContinuumIsoNet(),np.random.default_rng(42),24)
    L1=prev['jump']['pre']['lengths']
    scratch_schedule=prev['scratch']['lnV']['rate_schedule']
    jump_schedule=prev['jump']['A_lnV']['rate_schedule']
    def save(): Path(a.output).write_text(json.dumps(out,indent=2))
    save()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        jobs={}
        for rule in ('lnV','V'):
            jobs[pool.submit(rule_run,3.,L0,rule,500,42,'rand',scratch_schedule)]=('random_scratch',rule)
        for rule in ('Pconst_S','Pconst_c'):
            jobs[pool.submit(scratch,rule)]=('p_const','scratch_'+rule)
            jobs[pool.submit(rule_run,3.75,L1,rule,450,100)]=('p_const','jump_A_'+rule)
            jobs[pool.submit(rule_run,3.75,L1,rule,450,100,'rand',jump_schedule)]=('p_const','jump_B1_'+rule)
        for fut in as_completed(jobs):
            group,key=jobs[fut]
            r=fut.result()
            out[group][key]=r
            print(group,key,{k:v for k,v in r.items() if k not in ('lengths','hits','rate_schedule')},flush=True)
            save()
    print('DONE',flush=True)

if __name__=='__main__':
    main()
