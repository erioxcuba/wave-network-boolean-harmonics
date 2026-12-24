from waves import *
from local import *
import json
g5=json.load(open('g5_extract.json'))
g6=json.load(open(Path(os.getenv('G6',ROOT.parent/'upload'))/'g6_results.json'))['experiments']
def verify_56():
 summ={}
 for group,v in g5.items():
  for cond,gain,scores,hits,acc,dist in v:
   a=np.rint(np.array(scores)*64)
   assert int((a==64).sum())==hits and np.isclose(a.mean()/64,acc)
 for group,rows in g6.items():
  for cond,x in rows.items():
   f=x['functional'];a=np.rint(np.array(f['scores'])*64)
   assert int((a==64).sum())==f['perfect'] and np.isclose(a.mean()/64,f['mean_acc'])
 assert g6['phase_b_calibrated']['G6-F']==g6['phase_b_natural']['G6-F']
 for path in [ROOT/'g5.npz',Path(os.getenv('G6',ROOT.parent/'upload'))/'g6_intermediate_states.npz']:
  z=np.load(path)
  for pre in sorted({key[:-len('500_L')] for key in z.files if key.endswith('500_L')}):
   if pre.startswith('a'):
    r='V' if pre.startswith('a1_b1') else 'F'
    saved=[v[2] for v in g5['phase_b_uncalibrated'] if v[0]==pre[:-5]][0]
   else:
    group,key=pre[:-5].split('_G6-')
    r=key
    saved=g6[group]['G6-'+r]['functional']['scores']
   for t in [0,50,100,200,500]:
    name=pre+str(t)
    l,u,v,active=[z[name+'_'+k] for k in ('L','u_alone','u_taught','intervene')]
    assert np.max(abs(u[~active]-v[~active]),initial=0.)==0
    g,steps,hh=calc(l,u,v)
    assert abs(g['F']-g['native']).max()<1e-10
   y=np.clip(l+steps[r],14,178)
   o=evaluate(y); p=evaluate(snap(y))
   hits=(abs(np.angle(o))<np.pi/4).sum(1)
   assert np.array_equal(hits,np.rint(np.array(saved)*64)),(pre,hits,saved)
   b=basin(y); prop=((-1.)**b[:,:64]).reshape(-1,4,16).prod(1)
   summ[pre]=[int((hits==64).sum()),round(float(hits.mean()/64),6),int((abs(np.angle(p))<np.pi/4).all(1).sum()),float((prop==1).mean())]
 return summ

def yn(o): return (o.real>abs(o.imag)).all(1)
def onoff(o,n):
 x,y=yn(o),yn(n);return dict(n=int(y.sum()),gain=int((y&~x).sum()),loss=int((x&~y).sum()),byseed=y.reshape(-1,24).sum(1).tolist(),accuracy=float((n.real>abs(n.imag)).mean()))
def stats():
 k,a=arrays()
 final=np.load('rescore.npz')
 x=a['L_final']; X=snap(x)
 assert np.array_equal((final['final'].real>abs(final['final'].imag)),a['hits'])
 print('total trials',a['hits'].size)
 print('max angle difference',np.max(abs(np.rad2deg(abs(np.angle(final['final'])))-a['angles'])))
 v=np.load('parity_final.npz');w=np.load('parity_project.npz')
 variants={**dict(final),**dict(np.load('offsets.npz'))}
 summ={}
 for i,r in enumerate(k[::5]):
  sel=slice(i*120,(i+1)*120)
  o,p=final['final'][sel],final['project'][sel]
  d={tag:onoff(o,z[sel]) for tag,z in variants.items() if len(z)>sel.start}
  d['readout_project_im']=onoff(o,o.real+1j*p.imag)
  d['readout_project_re']=onoff(o,p.real+1j*o.imag)
  d['signed_real_ok']=int((o.real>0).all(1).sum())
  d['geom']={'input_close':float((abs(x[sel,:48]-X[sel,:48])<.01*l0).mean()),'output_close':float((abs(x[sel,48:]-X[sel,48:])<.01*l0).mean())}
  d['parity']={'positive':int((v['parity'][sel]>0).sum()),'Nall':int((v['nplus'][sel]==16).sum()),'Nall_ok':int(((v['nplus'][sel]==16)&yn(o)).sum())}
  for dataset,tag in [(v,'actual'),(w,'rounded')]:
   d[tag+'_readout']={metric:float(dataset[metric][sel].mean()) for metric in ['proj_real','quad','pred_sign','majority','tri']}
  # margin accounting. Which term of the strict criterion fails?
  z1=o.real-abs(o.imag);z2=p.real-abs(p.imag); recover=(~yn(o))&yn(p)
  mask=(z1<=0)&(z2>0)
  d['margin']={'recovered_trials':int(mask.sum()),'resolved_by_im_only':int((mask&(o.real>abs(p.imag))).sum()),'resolved_by_re_only':int((mask&(p.real>abs(o.imag))).sum()),'mean_re':float((p.real-o.real)[mask].mean()) if mask.any() else None,'mean_abs_im_drop':float((abs(o.imag)-abs(p.imag))[mask].mean()) if mask.any() else None}
  summ[r]=d
 return summ
if __name__=='__main__':
 s=verify_56(); print(s)
 d=stats()
 for r,y in d.items():print(r,{k:v['n'] for k,v in y.items() if isinstance(v,dict) and 'n'in v},y['signed_real_ok'],y['margin'])
 with open('breakdown.json','w') as w:json.dump(dict(pilot=s,large=d),w,indent=2)
