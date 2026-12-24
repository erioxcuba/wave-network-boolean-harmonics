from local import *
def size_match(ref,scale): # solve for gain in tanh at equal sum of absolute sizes in each network
 a=np.arctanh(np.minimum(abs(ref)/1.5,1-1.e-15))
 want=abs(scale).sum(1,keepdims=True)/1.5
 lo=np.zeros((len(ref),1));hi=np.ones_like(lo)*1.e6
 assert (np.tanh(hi*a).sum(1,keepdims=True)>=want-1.e-11).all()
 for _ in range(64):
  m=(lo+hi)/2;low=(np.tanh(m*a).sum(1,keepdims=True)<want)
  lo=np.where(low,m,lo);hi=np.where(low,hi,m)
 out=np.tanh(m*a)*1.5
 assert (abs(abs(scale).sum(1)-out.sum(1))<1e-9).all()
 return out
def logterms(x,delta):
 z=delta/x; a=abs(z)
 neutral=-.5*np.log(abs(1-a*a))
 align=-.5*np.sign(z)*np.log(abs((1+a)/(1-a)))
 real=-np.log(abs(1+z))
 assert np.allclose(neutral+align,real)
 return real,neutral,align
def metrics(x,y):
 log,even,odd=logterms(x,y)
 return np.array([len(x),np.mean(1-abs(1+y/x)),np.mean(log),np.mean(even),np.mean(odd),np.mean(log>0),np.mean(abs(y/x)>np.sqrt(2)),np.mean(abs(y/x)),np.mean(abs(y/x)[y*x<0]) if (y*x<0).any() else 0,np.mean(abs(y/x)[y*x>0]) if (y*x>0).any() else 0])
def rows():
 q=dict(np.load('states.npz'))
 for r in ['LL','L','FF','LF','FL','F']:
  for stage in ('initial','after'):
   t=(q['rule']==r)&((q['it']==0) if stage=='initial' else (q['it']!=0))
   if r not in ('LL','L') and stage=='initial':continue
   err=q['err'][t];ln=q['LL'][t]; f=q['FF'][t]
   mm=size_match(ln,f)
   alt={'LM':np.sign(ln)*mm,'FM':np.sign(f)*mm}
   for k in ('LL','LF','FL','FF','V','P','R','S'):alt[k]=q[k][t]
   for block,ix in [('all',slice(None)),('in',slice(0,48)),('out',slice(48,None))]:
    xx=err[:,ix]
    for lo,hi in [(0.001,.05),(.05,.15),(.0001,.01),(.005,.1),(.001,.2),(1.e-6,.05)]:
     b=(abs(xx)>=lo*l0)&(abs(xx)<hi*l0)
     for name,yy in alt.items():
      out=metrics(xx[b],yy[:,ix][b])
      yield dict(source=r,stage=stage,group=block,lo=lo,hi=hi,step=name,**dict(zip(['n','frac','log','even','odd','closer','big','size','inward_size','outward_size'],out)))
if __name__=='__main__':
 import pandas as pd
 a=pd.DataFrame(rows());a.to_csv('contraction.csv',index=False)
 print(a[(a.group=='all')&(a.lo==.001)&(a.hi==.05)&(a.source.isin(['LL','L','FF','LF']))].round(4).to_string(index=False))
