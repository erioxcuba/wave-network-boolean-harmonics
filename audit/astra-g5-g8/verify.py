"""Independent, portable verification using only NumPy. Run from this folder.
--integrate (optional) requires forward.so compiled from forward.cpp."""
from waves import *
from math import comb
import sys
a=dict(np.load(ROOT/'compact.npz'))
angles=lambda z:np.rad2deg(np.abs(np.angle(z)))
win=lambda z:(z.real>abs(z.imag)).all(1)
z=a['final'];print('Archive: maximum angle error [deg]',abs(angles(z)-a['archive_angles']).max())
assert np.array_equal(a['archive_angles']<45,z.real>abs(z.imag))
print('Arm: strict, sign networks, sign trials, median worst phase, mean x, mean |y|, projected, gained, lost, initial projected, new strict, new sign trials, positive product/1920')
passed={}
for arm in ['LL','LF','FL','FF','L','F','S','P','R']:
 ix=a['arm']==arm
 v=z[ix];o=win(v);passed[arm]=o
 p=win(a['project'][ix]); f=a['new_final'][ix]
 pol=((-1)**basin(a['final_lengths'][ix,:64])).reshape(-1,4,16).prod(axis=1)
 print(arm,o.sum(),(v.real>0).all(1).sum(),(v.real>0).sum(),round(np.median(angles(v).max(1)),3),round(v.real.mean(),5),round(abs(v.imag).mean(),5),p.sum(),(p&~o).sum(),(o&~p).sum(),win(a['initial_project'][ix]).sum(),win(f).sum(),(f.real>0).sum(),(pol==1).sum())
for grp in [[('FL','LL'),('FF','LF'),('LF','LL'),('FF','FL')],[('F','L'),('F','P'),('F','R')],[('F','S')]]:
 rows=[]
 for x,y in grp:
  b=int((passed[x]&~passed[y]).sum());c=int((passed[y]&~passed[x]).sum())
  pr=min(1.,2*sum(comb(b+c,k) for k in range(min(b,c)+1))/2**(b+c))
  rows.append((pr,x,y,b,c))
 holm=0.
 for j,(pr,x,y,b,c) in enumerate(sorted(rows)):
  holm=max(holm,min(1.,pr*(len(rows)-j)))
  print(x,y,'only first/second',b,c,'exact',pr,'Holm',holm)
for a0 in ('V','F'):
 v=a['pilot_'+a0]
 print('G5',a0,win(v).sum(),(v.real>0).all(1).sum(),(v.real>0).sum())
def phase(l):return angles(wave(l)[1]/wave(snap(l))[1])
for arm in ('LL','L'):
 l,d,f,seed,c,b=[a[arm+'_'+k] for k in ('l','LL','FF','seed','c','b')]
 p,_,_,_,r,rp=geom(l)
 D=(1+r[:,None,:]*c)*(1+r[:,None,:]*b)
 for given,weight in [(d,1.),(f,D)]:
  test=1.5*np.tanh(-10*rp*np.mean((b-c)/weight,axis=1))
  assert abs(given-test).max()<1e-10
 A=np.arctanh(abs(d)/1.5)
 goal=abs(f).sum(1)
 lo=np.zeros(len(l));hi=np.ones_like(lo)*1.e6
 for j in range(64):
  K=(hi+lo)/2; low=1.5*np.tanh(K[:,None]*A).sum(1)<goal
  lo[low]=K[low];hi[~low]=K[~low]
 matched=1.5*np.tanh(K[:,None]*A)*np.sign(d)
 swap=abs(f)*np.sign(d)
 assert abs(abs(matched).sum(1)-abs(swap).sum(1)).max()<1.e-9
 near=(abs(l-snap(l))>=.001*l0)&(abs(l-snap(l))<.05*l0)
 for method,step in [('LM',matched),('LF',swap),('FF',f)]:
  assert np.min(l+step)>14 and np.max(l+step)<178
  drop=phase(l)-phase(l+step)
  print(arm,method,'motion all, near share, mean phase drop, by seed:',round(abs(step).sum(1).mean(),4),round(abs(step[near]).sum()/abs(step).sum(),4),round(drop.mean(),4),[round(float(drop[seed==s].mean()),4) for s in np.unique(seed)])
if '--integrate' in sys.argv:
 from fresh import rescore
 init=.9*np.exp(2j*np.pi*np.random.default_rng(20261224).random((2,120,64,17)))
 ini=np.vstack([init[0]]*4+[init[1]]*5)
 for name,lengths in [('final',a['final_lengths']),('project',snap(a['final_lengths'])),('initial_project',snap(a['initial_lengths']))]:
  u=evaluate(lengths)
  print(name,'strict score differences',np.sum((angles(u)<45)!=(angles(a[name])<45)))
  if name!='initial_project':
   fresh=rescore(lengths,ini)
   print('new',name,'max angular discrepancy',np.max(abs(angles(fresh)-angles(a['new_'+name]))))
