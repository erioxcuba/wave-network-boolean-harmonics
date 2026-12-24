import pathlib,json
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent
SEEDS=(60413,60427,60443,60457,60493);STEPS=(0,49,99,199,499);R=('F','L','S')
def metrics(d,g):
    nd=np.linalg.norm(d,axis=1);ng=np.linalg.norm(g,axis=1);valid=(nd>1e-12)&(ng>1e-12)
    dot=np.sum(d*g,axis=1);cos=np.full(len(d),np.nan);cos[valid]=dot[valid]/(nd[valid]*ng[valid])
    nz=(abs(d)>1e-12)&(abs(g)>1e-12)
    signs=np.divide(((np.sign(d)==np.sign(g))&nz).sum(1),nz.sum(1),out=np.full(len(d),np.nan),where=nz.sum(1)>0)
    return np.stack([cos,signs,np.where(valid,dot>0,np.nan),nd,ng,valid.astype(float)],1)
def describe(a):
    # columns: cos, sign_match, positive derivative along descent, norms, valid
    return dict(n_valid=int(a[:,5].sum()),n=len(a),cos=float(np.nanmean(a[:,0])),cos_median=float(np.nanmedian(a[:,0])),sign=float(np.nanmean(a[:,1])),dot_positive=float(np.nanmean(a[:,2])),median_rule_norm=float(np.median(a[:,3])),median_grad_norm=float(np.median(a[:,4])))
def mdict(a):return {k:float(v) for k,v in a.items()}
def main():
    raw={};validation=[];diagnostics=[]
    for s in SEEDS:
      for src in R:
       with np.load(ROOT/'results'/f'{s}_{src}.npz') as d:
        for t in STEPS:
         p=f'{t}_';get=lambda k:d[p+k]
         active=get('active');loss=get('loss')[0].mean(1);vals={}
         for r in R:
          for mode in ('phase','mse'):
           allg=get('negative_'+mode)
           for target,grad in [('all',allg.mean(1)),('gated',(allg*active[...,None]).mean(1))]:
            vals['align_'+r+'_'+mode+'_'+target]=metrics(get('g_'+r),grad);vals['step_'+r+'_'+mode+'_'+target]=metrics(1.5*np.tanh(10*get('g_'+r)),grad)
          after=get('loss_after_'+r)[0].mean(1);move=get('move_'+r)
          vals['improve_'+r]=np.stack([loss-after,np.linalg.norm(move,axis=1),(loss-after>1e-12).astype(float)],1)
         after=get('loss_after_BPTT')[0].mean(1);vals['improve_BPTT']=np.stack([loss-after,np.linalg.norm(get('move_BPTT'),axis=1),(loss-after>1e-12).astype(float)],1)
         vals['asym']=get('J_asym');vals['residual']=get('residual');raw[s,src,t]=vals
       validation.extend([dict(seed=s,source=src,**x) for x in json.loads((ROOT/'results'/f'{s}_{src}.json').read_text())])
    out={'validation':validation,'summary':{},'per_seed':{}}
    for src in R:
     out['summary'][src]={}
     for t in STEPS:
      cat=lambda key:np.concatenate([raw[s,src,t][key] for s in SEEDS],axis=0)
      o={}
      for r in R:
       for kind in ('phase','mse'):
        for target in ('all','gated'):
         for form in ('align','step'):
          key=f'{form}_{r}_{kind}_{target}';o[key]=describe(cat(key))
      for r in ('BPTT',*R):
       a=cat('improve_'+r);o['improve_'+r]=dict(mean=float(a[:,0].mean()),median=float(np.median(a[:,0])),frac=float(a[:,2].mean()),median_move=float(np.median(a[:,1])),zero_move=int((a[:,1]<1e-12).sum()))
      o['jacobian']=dict(mean_asym=float(cat('asym').mean()),median_residual=float(np.median(cat('residual'))),stationary_fraction=float((cat('residual')<1e-4).mean()))
      out['summary'][src][str(t)]=o
    for s in SEEDS:
     out['per_seed'][str(s)]={str(t):{r:describe(raw[s,'F',t]['align_'+r+'_phase_all']) for r in R} for t in STEPS}
    (ROOT/'G10_results.json').write_text(json.dumps(out,indent=2))
    print('PRIMARY: F trajectory, phase gradient (all examples); raw cos/sign/positive dot')
    for t,o in out['summary']['F'].items():
     print(t, {r:tuple(round(o['align_'+r+'_phase_all'][k],4) for k in ['cos','sign','dot_positive']) for r in R}, 'improvement', {r:tuple(round(o['improve_'+r][k],5) for k in ['median','frac']) for r in ('BPTT',*R)}, 'J',o['jacobian'])
    fd=[(x['source'],x['step'],k,v) for x in validation for k,v in x['fd'].items()]
    print('FD median med rel',np.median([x[3]['median_rel'] for x in fd]),'max p95',max(x[3]['p95_rel'] for x in fd),'max abs',max(x[3]['max_abs'] for x in fd))
if __name__=='__main__':main()
