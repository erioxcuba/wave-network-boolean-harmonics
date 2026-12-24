"""Read-only audit of stored G8 results. Optionally re-evaluate one seed."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,numpy as np,hashlib,subprocess
from g8_run import ROOT,net_setup,SEEDS,RULES,B
from g6_reference import compute_g6_components
from isonet.network import TASKS,right
from isonet.train import score
ap=argparse.ArgumentParser();ap.add_argument('--re-evaluate',action='store_true');args=ap.parse_args()
subprocess.run(['sha256sum','-c','pre_run_SHA256SUMS'],cwd=ROOT,check=True)
net,cuts,ext=net_setup()
n=0; rechecked=0; max_final_err=0.; max_g=0.; max_native=0.; max_quiet=0.; max_step=0.; initial_identical=True
for seed in SEEDS:
    paired0=[]; rngs=[]; first=None
    for rule in RULES:
        p=ROOT/'runs'/f'{seed}_{rule}'
        rec=json.loads(p.with_suffix('.json').read_text())
        with np.load(p.with_suffix('.npz'),allow_pickle=False) as z:
            assert np.array_equal(z['cuts'],cuts) and np.array_equal(z['extrema'],ext)
            L=z['L_final'];L0=z['L0']
            paired0.append(hashlib.sha256(L0.tobytes()).hexdigest())
            assert paired0[-1]==rec['L0_sha']
            rngs.append(rec['training_rng_sha'])
            current=[z['pre_update_0_'+n] for n in ('L','base','alone','taught','active','gL','gF','dL','dF')]
            if first is None:first=current
            else:assert all(np.array_equal(a,b) for a,b in zip(first,current))
            for it in (0,49,99,199,499):
                prefix=f'pre_update_{it}_'
                al=z[prefix+'alone'];ta=z[prefix+'taught'];L1=z[prefix+'L'];base=z[prefix+'base'];act=z[prefix+'active']
                assert np.array_equal(act,~right(base[...,-1],TASKS['XOR'],35))
                if (~act).any():max_quiet=max(max_quiet,float(np.max(abs(al[~act]-ta[~act]))))
                c=compute_g6_components(net,al,ta,L1)
                gL,gF=c['G6-L'],c['G6-F']
                _,da=net.energy_and_grad(al,L1);_,dt=net.energy_and_grad(ta,L1)
                max_native=max(max_native,float(np.max(abs(gF+(dt-da).mean(1)))))
                max_g=max(max_g,float(np.max(abs(gL-z[prefix+'gL']))),float(np.max(abs(gF-z[prefix+'gF']))))
                d={'L':1.5*np.tanh(10*gL),'F':1.5*np.tanh(10*gF)}
                assert np.array_equal(d['L'],z[prefix+'dL']) and np.array_equal(d['F'],z[prefix+'dF'])
                want=np.sign(d[rule[0]])*abs(d[rule[1]])
                max_step=max(max_step,float(np.max(abs(want-z[prefix+'step']))))
                assert np.all(want[~act.any(1)]==0)
                if it==499:
                    max_final_err=max(max_final_err,float(np.max(abs(L-np.clip(L1+want,14,178)))))
            assert max_native<1e-10 and max_g==0 and max_step==0 and max_final_err==0 and max_quiet==0
            hits=z['hits'];angles=z['angles'];assert np.array_equal(hits,angles<45.) and np.array_equal(hits.sum(1),rec['scores_hits'])
            assert int((np.searchsorted(cuts,L)!=np.searchsorted(cuts,L0)).sum())==rec['changed_basins']
            assert z['crossings'].sum()==rec['total_crossings']
            assert rec['step_diagnostics']['max_hybrid_magnitude_error']==0 and rec['step_diagnostics']['hybrid_sign_errors']==0
            if args.re_evaluate and seed==SEEDS[0]:
                sc=score(net,'XOR',L,starts=16,degrees=45.,seed=99)
                assert np.array_equal(sc*64,hits.sum(1));rechecked+=B
            n+=B
    assert len(set(paired0))==len(set(rngs))==1
out={'networks_checked':n,'networks_re_evaluated':rechecked,'max_reconstruction_error':max_final_err,'max_recomputed_g_error':max_g,'max_native_F_error':max_native,'max_step_error':max_step,'max_inactive_state_difference':max_quiet,'initial_snapshots_identical':initial_identical}
print(json.dumps(out,indent=2));(ROOT/'G8_audit.json').write_text(json.dumps(out,indent=2))
