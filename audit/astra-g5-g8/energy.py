"""Exact additive split of raw elastic-energy signal at fixed endpoints. 
Positive orientation denotes an inward signal in length space (before tanh)."""
from local import *
import pandas as pd
def points():
 z=np.load('g5.npz')
 for pre in sorted({key[:-len('500_L')] for key in z.files if key.endswith('500_L')}):
  for t in [0,50,100,200,500]:
   n=pre+str(t)
   l,u,v=[z[n+'_'+k] for k in ('L','u_alone','u_taught')]
   yield ('V' if 'a1_b1' in n else 'F'),t,l,u,v
def energy_split():
 for rule,it,l,u,v in points():
  g,steps,hh=calc(l,u,v)
  s,c,t,b,d,h,r,rp,A=hh
  P,R,dP,dR,_,_=geom(l)
  a=-(dP[:,None,:]+dR[:,None,:]*(c+b)/2)*(t-s)
  b0=-dR[:,None,:]*(s+t)/2*(b-c)
  a=a.mean(1);b0=b0.mean(1)
  assert abs(a+b0-g['V']).max()<1e-12
  sign=-np.sign(l-snap(l))
  for label,sl in [('all',slice(0,65)),('in',slice(0,48)),('out',slice(48,65))]:
   num=lambda x: (sign*x)[:,sl].mean()
   yield dict(source=rule,checkpoint=it,part=label,amplitude=num(a),correlation=num(b0),total_V=num(g['V']),total_F=num(g['F']),realized_V=num(steps['V']),realized_F=num(steps['F']),distance=np.abs(l-snap(l))[:,sl].mean()/l0)
if __name__=='__main__':
 df=pd.DataFrame(energy_split())
 df.to_csv('energy.csv',index=False)
 print(df[df.part=='all'].to_string(index=False))
 nps={}
 for rule,t,l,u,v in points():
  if t==500:
   g,steps,h0=calc(l,u,v)
   y=np.clip(l+steps[rule],14,178)
   o=evaluate(y)
   nps[rule]=o
   print(rule,(o.real>0).all(1).sum(),(o.real>0).sum(),(o.real>abs(o.imag)).all(1).sum())
 np.savez_compressed('pilot_scores.npz',**nps)
