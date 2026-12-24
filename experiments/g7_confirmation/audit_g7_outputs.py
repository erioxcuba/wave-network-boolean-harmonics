"""Read-only check of the complete G7 outputs. With --re-evaluate, re-score
all five conditions of the prespecified seed 60413 from stored final lengths."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse, json, pathlib, numpy as np, hashlib, subprocess
from g7_run import net_setup, SEEDS, RULES, ROOT, B
from g6_reference import compute_g6_components
from isonet.train import score
from isonet.network import TASKS,right
ap=argparse.ArgumentParser();ap.add_argument('--re-evaluate',action='store_true');args=ap.parse_args()
subprocess.run(['sha256sum','-c','pre_run_SHA256SUMS'],cwd=ROOT,check=True)
net,cuts,ext=net_setup()
n=0; rechecked=0; err=0.; derr=0.; inactive=0.
for seed in SEEDS:
    paired0=[]; rngs=[]
    for rule in RULES:
        p=ROOT/'runs'/f'{seed}_{rule}'
        rec=json.loads(p.with_suffix('.json').read_text())
        with np.load(p.with_suffix('.npz'),allow_pickle=False) as z:
            assert np.array_equal(z['cuts'],cuts)
            assert np.array_equal(z['extrema'],ext)
            L=z['L_final']; L0=z['L0']
            paired0.append(hashlib.sha256(L0.tobytes()).hexdigest());rngs.append(rec['training_rng_sha'])
            assert paired0[-1]==rec['L0_sha']
            pL=z['pre_update_499_L']; al=z['pre_update_499_alone']; ta=z['pre_update_499_taught']
            c=compute_g6_components(net,al,ta,pL)
            gs=-c['dr'][:,0,:]*(c['S_ta']*c['c_ta']/c['D_ta']-c['S_al']*c['c_al']/c['D']).mean(1)
            g=c['G6-'+rule] if rule!='S' else gs
            e=float(np.max(abs(L-np.clip(pL+1.5*np.tanh(10*g),14,178))))
            err=max(err,e); assert e<1e-10
            hits=z['hits']; angles=z['angles']; assert np.array_equal(hits,angles<45.)
            assert np.array_equal(hits.sum(1),rec['scores_hits'])
            assert np.array_equal(angles.max(1),rec['max_angle_deg'])
            assert int(np.sum(np.searchsorted(cuts,L)!=np.searchsorted(cuts,L0)))==rec['changed_basins']
            assert z['crossings'].sum()==rec['total_crossings']
            if rule=='R':
                assert np.all(z['crossings']==0) and rec['changed_basins']==0
            for it in (0,49,99,199,499):
                al=z[f'pre_update_{it}_alone'];ta=z[f'pre_update_{it}_taught'];L1=z[f'pre_update_{it}_L'];base=z[f'pre_update_{it}_base']; act=z[f'pre_update_{it}_active']
                assert np.array_equal(act,~right(base[...,-1],TASKS['XOR'],35))
                if (~act).any():inactive=max(inactive,float(np.max(abs(al[~act]-ta[~act]))))
                _,da=net.energy_and_grad(al,L1);_,dt=net.energy_and_grad(ta,L1)
                F=compute_g6_components(net,al,ta,L1)['G6-F'];derr=max(derr,float(np.max(abs(F+(dt-da).mean(1)))))
            assert inactive==0 and derr<1e-10
            if args.re_evaluate and seed==SEEDS[0]:
                sc=score(net,'XOR',L,starts=16,degrees=45.,seed=99)
                assert np.array_equal(sc*64,hits.sum(1));rechecked+=B
            n+=B
    assert len(set(paired0))==len(set(rngs))==1
out={'networks_checked':n,'networks_independently_re_evaluated':rechecked,'max_final_geometry_reconstruction_error':err,'max_native_log_rule_error':derr,'max_inactive_state_difference':inactive}
print(json.dumps(out,indent=2))
(ROOT/'G7_audit.json').write_text(json.dumps(out,indent=2))
