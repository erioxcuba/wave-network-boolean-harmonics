"""Diagnostics of the size exchange at fixed linear trajectory states. No learning."""
from phase import *
def rows2():
 q=dict(np.load('states.npz'))
 for arm in ['LL','L']:
  sub=(q['rule']==arm)&(q['it']>0)
  x=q['l'][sub]; d=q['LL'][sub]; f=q['FF'][sub]
  a=np.sign(d)*size_match(d,f); b=np.sign(d)*abs(f)
  assert abs(abs(a).sum(1)-abs(b).sum(1)).max()<1e-8
  assert ((x+a>14)&(x+b>14)&(x+a<178)&(x+b<178)).all()
  v=np.sign(x-snap(x))*np.sign(d)
  ref=phase(x)
  w=q['d'][sub]*q['h'][sub]; delta=q['b'][sub]-q['c'][sub]
  # Weighted absolute contrast before cancellation between examples.
  w0=abs(delta).sum(axis=1)
  rate=(abs(delta)/w).sum(axis=1)/np.maximum(1e-30,w0)
  dist=abs(x-snap(x))/l0; near=(dist>=.001)&(dist<.05)
  for part,cond in [('all',np.ones_like(near)),('near',near),('far',dist>=.05),('center',dist<.001)]:
   for name,r0 in [('any',cond),('inward',cond&(v<0)),('outward',cond&(v>0))]:
    for step,s in [('LM',a),('LF',b),('LL',d),('FF',f)]:
     drop=ref-phase(x+s)
     real_move=np.abs(s)
     yield dict(source=arm,part=part,group=name,step=step,n=int(r0.sum()),
       weight_med=np.median(rate[r0&(w0>1e-9)]),motion=real_move[r0].sum()/len(x),drop_deg=drop[r0].sum()/x.size,
       phase_improved=(drop[r0]>0).mean(),
       crossings=(basin(x+s)[r0]!=basin(x)[r0]).sum(),overshoot=((s*(x-snap(x))<0)&(abs(s)>2*abs(x-snap(x)))&r0).sum())
if __name__=='__main__':
 df=pd.DataFrame(rows2());df.to_csv('mechanism.csv',index=False)
 print(df[df.step.isin(['LM','LF'])&((df.source=='LL')|(df['group']=='any'))].round(4).to_string(index=False))
