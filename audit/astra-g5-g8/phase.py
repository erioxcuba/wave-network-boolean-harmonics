"""Absolute phase departure of the cross coefficient from its value in the harmonic basin."""
from decomp import *
import pandas as pd
def phase(x):
 return abs(np.rad2deg(np.angle(wave(x)[1]/wave(snap(x))[1])))
def diagnostic():
 q=dict(np.load('states.npz'))
 for arm in ['LL','L','FF','F','LF','FL']:
  sub=(q['rule']==arm)
  x=q['l'][sub]; ln=q['LL'][sub]; f=q['FF'][sub]; idx=q['it'][sub]
  seed=q['seed'][sub]
  mm=size_match(ln,f)
  k0=phase(x)
  gain=abs(f)/(abs(ln)+1e-20)
  d=abs(q['err'][sub])/l0
  steps={j:q[j][sub] for j in ['LL','LF','FL','FF','V','S','P','R']};steps.update(LM=np.sign(ln)*mm,FM=np.sign(f)*mm)
  for name,step in steps.items():
   y=np.clip(x+step,14,178)
   drop=k0-phase(y)
   h=d-abs(y-snap(y))/l0 # recomputed below with analytic harmonic for both states
   h=(abs(x-snap(x))-abs(y-snap(y)))/l0
   for st in [0,49,99,199,499,'after','all']:
    keep=(idx==st) if type(st)==int else ((idx!=0) if st=='after' else (idx>=0))
    for part in ['all','near','far','in','out','near_in']:
     b=np.broadcast_to(keep[:,None],x.shape).copy()
     if part.startswith('near'):b&=(d>=.001)&(d<.05)
     if part=='far':b&=d>=.05
     if part.endswith('in'):b[:,48:]=False
     if part=='out':b[:,:48]=False
     ss=[drop[b&(seed[:,None]==s)].mean() for s in np.unique(seed)]
     yield dict(source=arm,t=st,part=part,donor=name,n=int(b.sum()),base=k0[b].mean(),mean_phase_drop=drop[b].mean(),mean_distance_drop=h[b].mean(),mean_step=abs(step[b]).mean(),down=(drop[b]>0).mean(),**{f'seed{i+1}':v for i,v in enumerate(ss)})
if __name__=='__main__':
 df=pd.DataFrame(diagnostic());df.to_csv('phase.csv',index=False)
 print(df[df.source.isin(['LL','L'])&df['part'].isin(['all','near'])&df.t.isin(['after'])].round(4).to_string(index=False))
 labels,a=arrays()
 for r,l in zip(labels[::5],np.split(a['L_final'],9)):
  p=phase(l)
  print(r,*[round(f.mean(),3) for f in [p,p[:,:48],p[:,48:]]])
